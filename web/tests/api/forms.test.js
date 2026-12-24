// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the forms with the real MATLAB: preferences, new protocol, new subject, process without files. See web/README.md
import assert from 'node:assert/strict';
import { chmodSync, copyFileSync, existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession, toList } from './session.js';

const dbDir = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db');
const folder = mkdtempSync(path.join(tmpdir(), 'bst-forms-'));
let session;

before(async () => {
  session = await openSession();
  await session.call('session.info');
}, { timeout: 120000 });
after(() => session?.quit());

const messages = (events) => events.filter((e) => e.event === 'message' || e.event === 'error').map((e) => e.message).join('\n');
/** Field number k of the window in front. */
const field = (k) => {
  let n = 0;
  return (c) => c.kind === 'JTextField' && n++ === k;
};
const click = (text) => session.use('window', text);
/** Clicks on a button that asks questions. Returns the events. */
async function save(button = 'Save', answers = []) {
  session.take();
  session.answers.push(...answers);
  await click(button);
  assert.equal(session.answers.length, 0, 'All the questions were asked');
  return session.take();
}
/** Options of the window: text of the option => state, and the texts. */
const getOptions = () => {
  const controls = session.drawing.getControls(session.drawing.windows.at(-1));
  return {
    checks: Object.fromEntries(controls.filter((c) => c.kind === 'JCheckBox').map((c) => [c.text, c.selected ?? false])),
    texts: controls.filter((c) => c.kind === 'JTextField').map((c) => c.text ?? ''),
  };
};
const openPreferences = () => session.runItem('File', 'Edit preferences');
const GFP = 'Display GFP over time series';
const DOWNSAMPLE = 'Downsample recordings for faster display';

test('preferences: same options as on the desktop, except the ones without effect in a browser', async () => {
  await openPreferences();
  const names = Object.keys(getOptions().checks);
  for (const name of ['Automatic updates', DOWNSAMPLE, GFP, 'Force mat-files compression (slower)', 'Ignore memory warnings', 'Show process path as tooltip in Pipeline editor',
    'Use Signal Processing Toolbox (Matlab)', 'Try to use GPU with container engine']) assert.ok(names.includes(name), name);
  assert.ok(!names.some((name) => /smooth|Java/i.test(name)), String(names));
  assert.equal(session.getControl('window', (c) => c.kind === 'JRadioButton' || c.kind === 'JSlider'), undefined);
  for (const name of ['Reset', 'Empty', 'Cancel', 'Save']) assert.ok(session.getControl('window', name), name);
  await click('Cancel');
  assert.equal(session.drawing.windows.length, 0);
});

test('preferences: cancel, save, read again', async () => {
  await openPreferences();
  const first = getOptions();
  const change = async () => {
    await click(GFP);
    await click(DOWNSAMPLE);
  };
  await change();
  assert.notDeepEqual(getOptions(), first);
  await click('Cancel');
  await openPreferences();
  assert.deepEqual(getOptions(), first, 'Cancel: nothing was saved');
  await change();
  await session.use('window', field(3), 'blur', { value: '250' });
  await click('Save');
  await openPreferences();
  const second = getOptions();
  assert.deepEqual(second.checks, { ...first.checks, [GFP]: !first.checks[GFP], [DOWNSAMPLE]: !first.checks[DOWNSAMPLE] });
  assert.equal(second.texts[3], '250');
  await change();
  await session.use('window', field(3), 'blur', { value: first.texts[3] });
  await click('Save');
  await openPreferences();
  assert.deepEqual(getOptions(), first);
  await click('Cancel');
});

test('preferences: wrong values are not saved', async () => {
  await openPreferences();
  const old = getOptions();
  await session.use('window', field(0), 'blur', { value: dbDir });
  await session.use('window', field(1), 'blur', { value: folder });
  await session.use('window', field(3), 'blur', { value: '-1' });
  const text = messages(await save());
  for (const part of [/must be different/, /BrainSuite/]) assert.match(text, part);
  await openPreferences();
  assert.deepEqual(getOptions(), old);
  await click('Cancel');
});

test('preferences: the temporary files are deleted only after a confirmation', async () => {
  const temp = path.join(folder, 'temp');
  mkdirSync(temp);
  await openPreferences();
  const old = getOptions().texts[0];
  await session.use('window', field(0), 'blur', { value: temp });
  await click('Save');
  writeFileSync(path.join(temp, 'a.txt'), 'a');
  await openPreferences();
  assert.equal(getOptions().texts[0], temp);
  let question;
  await save('Empty', [(q) => {
    question = q;
    return 'No';
  }]);
  assert.match(question.message, /1 file\(s\)[\s\S]*a\.txt/);
  assert.ok(existsSync(path.join(temp, 'a.txt')));
  await save('Empty', ['Yes']);
  assert.ok(!existsSync(path.join(temp, 'a.txt')));
  await session.use('window', field(0), 'blur', { value: old });
  await click('Save');
});

test('new protocol: wrong names, then created and selected', async () => {
  await session.runItem('File', 'New protocol');
  const setName = (value) => session.use('window', field(0), 'typed', { value, character: value.slice(-1) || ' ' });
  await setName('');
  assert.match(messages(await save('Create')), /must specify a protocol name/);
  await setName('WebTest');
  assert.match(messages(await save('Create')), /not empty/);
  await setName('WebNew');
  assert.deepEqual(getOptions().texts.slice(1), ['anat', 'data'].map((name) => path.join(dbDir, 'WebNew', name)), 'The folders have the same name');
  await click("Yes, use protocol's default anatomy");
  await click('Create');
  assert.equal(session.drawing.windows.length, 0);
  const tree = await session.readTree();
  assert.ok(tree.protocols.includes('WebNew'));
  assert.equal(tree.protocols[tree.iProtocols.indexOf(tree.iProtocol)], 'WebNew');
  assert.ok(existsSync(path.join(dbDir, 'WebNew', 'anat', '@default_subject')));
});

test('new subject, and process without files', async () => {
  await session.runItem('File', 'New subject');
  await session.use('window', field(0), 'blur', { value: 'S1' });
  await click('Save');
  assert.equal(session.drawing.windows.length, 0);
  await session.call('tree.mode', { mode: 'Subjects' });
  assert.ok((await session.readTree()).names.includes('S1'));
  // The same name again
  await session.runItem('File', 'New subject');
  await session.use('window', field(0), 'blur', { value: 'S1' });
  assert.match(messages(await save()), /already/);
  assert.equal(session.drawing.windows.length, 0);

  await session.call('tree.mode', { mode: 'StudiesSubj' });
  await session.openPipeline([], 'Simulate', 'Simulate generic signals');
  const subject = session.getControl('window', (c) => c.kind === 'JComboBox' && toList(c.values).some((v) => v.text === 'S1'));
  assert.ok(subject, 'List of the subjects');
  await session.use('window', (c) => c.id === subject.id, 'change', { value: toList(subject.values).findIndex((v) => v.text === 'S1') });
  const events = await save('Run');
  assert.equal(messages(events), '');
  const tree = await session.readTree();
  assert.ok(tree.types.includes('matrix'), tree.names.join());
});

test('new name written in a list: the process receives it', async () => {
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  await session.openPipeline([], 'Simulate', 'Simulate generic signals');
  const subject = session.getControl('window', (c) => c.kind === 'JComboBox' && c.editable && toList(c.values).some((v) => v.text === 'S1'));
  await session.use('window', (c) => c.id === subject.id, 'change', { value: 'WrittenName' });
  assert.equal(messages(await save('Run')), '');
  const tree = await session.readTree();
  assert.ok(tree.names.includes('WrittenName'), tree.names.join());
});

test('protocol changed in another page: nothing is done in the new protocol', async () => {
  const find = (tree, type) => tree.ids[tree.types.indexOf(type)];
  const old = await session.readTree();
  const matrix = find(old, 'matrix');
  const file = old.files[old.types.indexOf('matrix')];
  const { items } = await session.call('menu.tree', { ids: [matrix] }, old.context);
  const rename = (await session.getItems(items)).find((i) => i.text === 'Rename' || i.text === 'Delete');
  assert.ok(rename, 'Item Rename or Delete');
  // Same subject and same file in the two protocols
  const copy = path.join(dbDir, 'WebTest', 'data', file);
  await session.call('protocol.select', { iProtocol: old.iProtocols[old.protocols.indexOf('WebTest')] });
  const tree = await session.readTree();
  assert.notEqual(tree.context, old.context);
  mkdirSync(path.dirname(copy), { recursive: true });
  copyFileSync(path.join(dbDir, 'WebNew', 'data', file), copy);
  const before = readFileSync(copy);
  const data = find(tree, 'data');
  for (const [command, params] of [
    ['tree.delete', { ids: [data] }], ['tree.rename', { id: data, name: 'x' }], ['tree.copy', { ids: [data] }], ['tree.open', { id: data }], ['menu.tree', { ids: [data] }],
  ]) await assert.rejects(session.call(command, params, old.context), { identifier: 'BstWeb:OtherProtocol' }, command);
  // The menu also: with the new number, but opened in the other protocol
  await assert.rejects(session.call('menu.run', { id: rename.id }, tree.context), { identifier: 'BstWeb:OldMenu' });
  assert.deepEqual(readFileSync(copy), before);
  assert.deepEqual((await session.readTree()).ids, tree.ids);
  rmSync(path.join(dbDir, 'WebTest', 'data', file.split('/')[0]), { recursive: true });
  // Commands without files, and the same protocol again
  await session.call('menu.main', { name: 'File' }, old.context);
  await session.call('tree.click', { id: data, time: 1 }, tree.context);
});

test('read-only protocol: no new subject', { skip: process.platform === 'win32' }, async () => {
  const protocol = path.join(dbDir, 'WebNew', 'data');
  const select = async (name) => {
    const tree = await session.readTree();
    await session.call('protocol.select', { iProtocol: tree.iProtocols[tree.protocols.indexOf(name)] });
    return session.readTree();
  };
  await select('WebTest');
  chmodSync(protocol, 0o555);
  assert.equal((await select('WebNew')).isReadOnly, true);
  const item = toList((await session.call('menu.main', { name: 'File' })).items).find((i) => i.text === 'New subject');
  assert.equal(item.enabled, false);
  await select('WebTest');
  chmodSync(protocol, 0o775);
  assert.equal((await select('WebNew')).isReadOnly, false);
});

test('reset: only after a confirmation, then Brainstorm closes without its preferences', async () => {
  const file = path.join(dbDir, '..', 'brainstorm.mat');
  await openPreferences();
  await save('Reset', ['No']);
  assert.equal(session.matlab.state, 'ready');
  assert.ok(existsSync(file));
  const stopped = new Promise((resolve) => session.matlab.once('stopped', resolve));
  session.answers.push('Yes');
  await click('Reset').catch(() => {});
  await stopped;
  assert.equal(session.matlab.state, 'stopped');
  assert.ok(!existsSync(file));
  assert.ok(existsSync(path.join(dbDir, 'WebTest', 'data', 'protocol.mat')), 'The protocols are not deleted');
});
