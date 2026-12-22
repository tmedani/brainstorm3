// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the forms with the real MATLAB: preferences, new protocol, new subject, import processes. See web/README.md
import assert from 'node:assert/strict';
import { existsSync, mkdirSync, mkdtempSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession } from './session.js';

const toList = (x) => (x === undefined || x === null ? [] : Array.isArray(x) ? x : [x]);
const dbDir = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db');
const folder = mkdtempSync(path.join(tmpdir(), 'bst-forms-'));
let session;

before(async () => {
  session = await openSession();
  await session.call('session.info');
}, { timeout: 120000 });
after(() => session?.quit());

/** Click on an item of the menu File, with answers to the questions. Returns the events. */
async function click(name, answers = []) {
  const item = toList((await session.call('menu.main', { name: 'File' })).items).find((i) => i.text === name);
  assert.ok(item, name);
  session.take();
  session.answers.push(...answers);
  await session.call('menu.run', { id: item.id });
  await session.waitEvents();
  assert.equal(session.answers.length, 0, 'All the questions were asked');
  return session.take();
}
const questions = (events) => events.filter((e) => e.event === 'question');
const messages = (events) => events.filter((e) => e.event === 'message' || e.event === 'error').map((e) => e.message).join('\n');
/** Values of a form, with some changes. */
const fill = (changes) => (q) => ({ ...getValues(q), ...changes });
const getValues = (q) => Object.fromEntries(toList(q.fields).filter((f) => f.kind !== 'section').map((f) => [f.name, f.value]));

test('preferences: cancel, save, read again', async () => {
  let first;
  await click('Edit preferences', [(q) => {
    first = getValues(q);
    return null;
  }]);
  const changes = { DisplayGFP: !first.DisplayGFP, ShowProcessTooltip: !first.ShowProcessTooltip, BlockSize: '250' };
  await click('Edit preferences', [(q) => {
    assert.deepEqual(getValues(q), first, 'Cancel: nothing was saved');
    return fill(changes)(q);
  }]);
  let second;
  await click('Edit preferences', [(q) => {
    second = getValues(q);
    return fill(first)(q);
  }]);
  assert.deepEqual(second, { ...first, ...changes });
});

test('preferences: wrong values are not saved', async () => {
  let old;
  const events = await click('Edit preferences', [(q) => {
    old = getValues(q);
    return fill({ BlockSize: 'abc', BrainstormTmpDir: dbDir, BrainSuiteDir: folder, PythonExe: path.join(folder, 'none') })(q);
  }]);
  const text = messages(events);
  for (const part of [/block size/, /must be different/, /BrainSuite/, /Python/]) assert.match(text, part);
  await click('Edit preferences', [(q) => {
    assert.deepEqual(getValues(q), old);
    return null;
  }]);
});

test('preferences: the temporary files are deleted only after a confirmation, never those of a new folder', async () => {
  const [one, two] = ['one', 'two'].map((name) => path.join(folder, name));
  mkdirSync(one);
  mkdirSync(two);
  let old;
  await click('Edit preferences', [(q) => {
    old = q.fields.find((f) => f.name === 'BrainstormTmpDir').value;
    return fill({ BrainstormTmpDir: one })(q);
  }]);
  writeFileSync(path.join(one, 'a.txt'), 'a');
  writeFileSync(path.join(two, 'keep.txt'), 'b');
  let events = await click('Edit preferences', [fill({ EmptyTempFolder: true }), 'No']);
  assert.match(questions(events)[1].message, /1 file\(s\)[\s\S]*a\.txt/);
  assert.ok(existsSync(path.join(one, 'a.txt')));
  events = await click('Edit preferences', [fill({ EmptyTempFolder: true, BrainstormTmpDir: two }), 'Yes']);
  assert.ok(!existsSync(path.join(one, 'a.txt')));
  assert.ok(existsSync(path.join(two, 'keep.txt')));
  await click('Edit preferences', [fill({ BrainstormTmpDir: old })]);
});

test('new protocol: wrong names, warning, then created and selected', async () => {
  const events = await click('New protocol', [
    fill({ name: 'WebTest' }), fill({ name: 'a/b c' }), fill({ name: '' }), fill({ name: 'WebNew', channel: 3 }), 'Cancel', fill({ name: 'WebNew', anatomy: 2, channel: 1 }),
  ]);
  const text = messages(events);
  assert.match(text, /already exists/);
  assert.match(text, /Use only letters/);
  assert.match(text, /must specify a protocol name/);
  assert.match(questions(events)[4].message, /do not recommend/);
  const tree = await session.call('tree.get');
  const protocols = toList(tree.protocols);
  assert.ok(protocols.includes('WebNew'));
  assert.equal(protocols[toList(tree.iProtocols).indexOf(tree.iProtocol)], 'WebNew');
  assert.ok(existsSync(path.join(dbDir, 'WebNew', 'anat', '@default_subject')));
});

test('new subject, and import processes without files', async () => {
  const events = await click('New subject', [fill({ name: 'S 1' }), fill({ name: 'S1' })]);
  assert.match(messages(events), /Use only letters/);
  await session.call('tree.mode', { mode: 'Subjects' });
  let tree = await session.call('tree.get');
  assert.ok(toList(tree.names).includes('S1'));
  await click('New subject', [fill({ name: 'S1' }), null]);

  const list = toList((await session.call('process.list', { files: [] })).processes);
  assert.ok(list.length > 20);
  const form = await session.call('process.form', { process: 'process_simulate_matrix', files: [] });
  const subject = toList(form.options).find((o) => o.name === 'subjectname');
  assert.equal(subject.kind, 'names');
  assert.ok(toList(subject.choices ?? subject.values).includes('S1'));
  const options = Object.fromEntries(toList(form.options).filter((o) => o.value !== undefined).map((o) => [o.name, o.value]));
  const result = await session.call('process.run', { process: 'process_simulate_matrix', files: [], options: { ...options, subjectname: 'S1', condition: 'Simulation' } });
  assert.deepEqual([result.nOutputs, toList(result.errors)], [1, []]);
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  for (let i = 0; i < 2; i++) {
    tree = await session.call('tree.get');
    for (const k of toList(tree.lazy)) await session.call('tree.expand', { id: toList(tree.ids)[k] });
  }
  tree = await session.call('tree.get');
  assert.ok(toList(tree.types).includes('matrix'), toList(tree.names).join());
});
