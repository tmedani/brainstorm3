// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the special values with the real MATLAB (protocol WebValues), and of the end of the session. See web/README.md
import assert from 'node:assert/strict';
import { existsSync } from 'node:fs';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession, toList } from './session.js';

const userDir = path.join(process.env.BST_TEST_HOME, '.brainstorm');
let session;
let tree;

const readTree = async () => (tree = await session.readTree());
const find = (type, name) => {
  const k = tree.types.findIndex((t, i) => t === type && (name === undefined || tree.names[i].includes(name)));
  assert.ok(k >= 0, `${type} ${name}: ${tree.names.join()}`);
  return tree.ids[k];
};
async function start() {
  session = await openSession();
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  tree = await session.call('tree.get');
  await session.call('protocol.select', { iProtocol: toList(tree.iProtocols)[toList(tree.protocols).indexOf('WebValues')] });
  await readTree();
}
/** Names in the tab Process1, after a drop of these nodes. */
async function getProcessFiles(ids) {
  const isList = (c) => c.kind === 'BstTree';
  session.take();
  await session.use('process', isList, 'mouse', { button: 3, clicks: 1, x: 5, y: 5 });
  await session.call('menu.run', { id: toList(session.take('popup').at(-1).items).find((i) => i.text === 'Clear list').id });
  await session.use('process', isList, 'drop', { ids });
  return toList(session.getControl('process', isList).nodes).map((n) => n.name);
}

before(start, { timeout: 120000 });
after(() => session?.quit());

test('recordings with NaN and Inf: the same values as on the desktop', async () => {
  const [figure] = await session.open(find('data', 'Not finite'));
  const lines = session.drawing.getObjects(figure.h, 'line').filter((l) => l.props.tag === 'DataLine').sort((a, b) => a.h - b.h);
  assert.equal(lines.length, 63);
  // The order of the lines is not the order of the channels
  const zeros = lines.map(({ props }) => [...props.ydata.values.keys()].filter((k) => props.ydata.values[k] === 0)).filter((list) => list.length > 0);
  assert.ok(lines.every(({ props }) => props.ydata.values.every(Number.isFinite)));
  assert.deepEqual(zeros.sort((a, b) => a[0] - b[0]), [Array.from({ length: 11 }, (_, k) => k + 9), [99], [100]]);
  await session.closeAll();
});

test('source maps with one value for each scout, with an overlap, and with latencies', async () => {
  for (const [name, unit] of [['Scouts', /pA/], ['Overlap', /pA/], ['Latency', /ms/]]) {
    session.take();
    const [figure] = await session.open(find('results', name));
    assert.deepEqual(session.take().filter((e) => e.event === 'error'), [], name);
    const { props } = session.drawing.getObjects(figure.h, 'patch').sort((a, b) => b.props.vertices.size[0] - a.props.vertices.size[0])[0];
    assert.equal(props.facevertexcdata.size[0], props.vertices.size[0]);
    assert.ok(props.facevertexcdata.values.every(Number.isFinite), name);
    const colorbar = session.drawing.getObjects(figure.h, 'axes').find((a) => a.props.tag === 'Colorbar');
    const texts = session.drawing.getObjects(colorbar.h, 'text').map((t) => String(t.props.string));
    assert.ok(texts.some((t) => unit.test(t)), `${name}: ${texts}`);
    await session.closeAll();
  }
});

test('processes: the bad trials are ignored', async () => {
  assert.equal(tree.types.filter((type, k) => type === 'data' && ['Good trial', 'Bad trial', 'Not finite'].includes(tree.names[k])).length, 3);
  assert.match((await getProcessFiles([find('condition', 'Values')])).join(), /Values.*\[2\]$/);
});

test('identifiers: a group of trials never gets the identifier of the group of another folder', async () => {
  // As in the page: only the first folder is read
  const getGroups = () => tree.ids.filter((id, k) => tree.types[k] === 'datalist');
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  await session.call('protocol.select', { iProtocol: toList(tree.iProtocols)[toList(tree.protocols).indexOf('WebTest')] });
  tree = await session.call('tree.get');
  await session.call('protocol.select', { iProtocol: toList(tree.iProtocols)[toList(tree.protocols).indexOf('WebValues')] });
  tree = await session.call('tree.get');
  await session.call('tree.expand', { id: find('condition', 'GroupA') });
  tree = await session.call('tree.get');
  const [first, ...others] = getGroups();
  assert.ok(first && others.length === 0);
  await readTree();
  assert.equal(getGroups().length, 2);
  assert.ok(getGroups().includes(first), 'Same identifier when the other folder is read');
  // Another page deletes the first folder
  session.answers.push('Yes');
  await session.call('tree.delete', { ids: [find('condition', 'GroupA')] });
  await assert.rejects(session.call('tree.delete', { ids: [first] }), { identifier: 'BstWeb:NoNode' });
  await readTree();
  assert.equal(getGroups().length, 1);
  assert.deepEqual(await getProcessFiles(getGroups()), ['Same name (8 files)       [8]']);
});

test('quit during a question: the changes of the database are saved', async () => {
  await session.call('tree.rename', { id: find('data', 'Good trial'), name: 'New name' });
  await readTree();
  const isItem = (items) => toList(items).flatMap((i) => [i, ...toList(i.items)]).find((i) => i.text === 'Set number of trials');
  const item = isItem((await session.call('menu.tree', { ids: [find('data', 'New name')] })).items);
  assert.ok(item);
  session.isSilent = true;
  session.take();
  const command = session.call('menu.run', { id: item.id }).then(() => null, (err) => err);
  while (session.matlab.question === null) await session.waitEvents();
  assert.ok(!session.matlab.isWorking());
  await session.quit();
  assert.ok(await command === null || (await command).identifier === 'BstWeb:Quit');
  assert.ok(!existsSync(path.join(userDir, 'is_started.txt')), 'Brainstorm was closed correctly');
  await start();
  find('data', 'New name');
});

test('quit with events that are not saved: cancel, then save', async () => {
  const addEvent = async () => {
    const [figure] = await session.open(find('data', 'New name'));
    // The events belong to a group
    const { items } = await session.call('panel.menu', { id: session.getControl('tools', (c) => c.kind === 'JMenu' && c.text === 'Events').id });
    session.answers.push(['WebEvent']);
    await session.call('menu.run', { id: toList(items).find((i) => i.text === 'Add group').id });
    await session.waitEvents();
    assert.equal(session.answers.length, 0);
    await session.press(figure, 'e', ['control']);
  };
  const isEvent = async () => /WebEvent/.test((await session.runItem([find('data', 'New name')], 'View file contents')).find((e) => e.event === 'text').text);
  assert.ok(!(await isEvent()));
  session.take();
  await addEvent();
  let question;
  session.answers.push((q) => {
    question = q;
    return 'Cancel';
  });
  assert.equal(await session.quit(), false);
  assert.match(question.message, /event|modif/i);
  assert.equal(session.matlab.state, 'ready');
  await readTree();
  assert.equal(session.drawing.figures.length, 1, 'The figure is still open');
  session.answers.push('Yes');
  await session.quit();
  assert.equal(session.matlab.state, 'stopped');
  await start();
  assert.ok(await isEvent());
});
