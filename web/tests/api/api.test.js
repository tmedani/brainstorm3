// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of all the commands with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { readdirSync, renameSync } from 'node:fs';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession, toList } from './session.js';

const NAME = 'Test <b>é</b> & "µ"';
const dataDir = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db', 'WebTest', 'data');
let session;
let tree;

before(async () => {
  session = await openSession();
}, { timeout: 120000 });
after(() => session?.quit());

const readTree = async () => (tree = await session.readTree());
const find = (type, name) => tree.ids.find((_, k) => tree.types[k] === type && (name === undefined || tree.names[k] === name));
/** Lines of the channels. */
const getLines = (figure) => session.drawing.getObjects(figure.h, 'line').filter((l) => l.props.tag === 'DataLine');
const count = (type) => tree.types.filter((t) => t === type).length;

test('tree: database of the tests', async () => {
  await session.call('session.info');
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  await readTree();
  assert.equal(toList(tree.protocols)[0], 'WebTest');
  assert.ok(find('data', 'Sim ERP'));
  assert.ok(find('link'));
  assert.equal(count('channel'), 1);
});

test('tree: rename a file and a folder', async () => {
  const id = find('data', 'Sim ERP');
  session.take();
  await session.call('tree.rename', { id, name: NAME });
  await session.waitEvents();
  // All the pages receive the node to show
  assert.deepEqual(session.take('tree').map((e) => e.reveal).filter(Boolean), [id]);
  await readTree();
  assert.equal(find('data', NAME), id);
  await session.call('tree.rename', { id, name: 'Sim ERP' });
  // The characters that are not possible in a folder are replaced
  await session.call('tree.rename', { id: find('condition', 'Sim'), name: 'A/b?' });
  await readTree();
  const name = tree.names[tree.types.indexOf('condition')];
  assert.match(name, /^A.b/);
  assert.ok(readdirSync(path.join(dataDir, 'Subject01')).includes(name));
  await session.call('tree.rename', { id: find('condition'), name: 'Sim' });
  await readTree();
  assert.ok(find('condition', 'Sim'));
});

test('tree: copy, paste and delete, with the confirmation', async () => {
  const n = count('data');
  await session.call('tree.copy', { ids: [find('data', 'Sim ERP')] });
  await session.call('tree.paste', { ids: [find('condition')] });
  await readTree();
  assert.equal(count('data'), n + 1);
  const copy = tree.ids.filter((_, k) => tree.types[k] === 'data').find((id) => /_02\.mat|copy/i.test(id)) ?? tree.ids.findLast((_, k) => tree.types[k] === 'data');
  session.take();
  session.answers.push('No');
  await session.call('tree.delete', { ids: [copy] });
  assert.equal(session.take('question').length, 1);
  await readTree();
  assert.equal(count('data'), n + 1);
  session.answers.push('Yes');
  await session.call('tree.delete', { ids: [copy] });
  await readTree();
  assert.equal(count('data'), n);
});

test('tree: move a file to another folder', async () => {
  // A second folder: "New folder" asks its name
  const { items } = await session.call('menu.tree', { ids: [find('studysubject')] });
  session.answers.push('Moved');
  await session.call('menu.run', { id: toList(items).find((i) => i.text === 'New folder').id });
  await readTree();
  const n = count('data');
  const inFolder = (folder) => tree.ids.filter((_, k) => tree.types[k] === 'data' && toList(tree.files)[k].split('/')[1] === folder).length;
  const id = tree.ids.find((_, k) => tree.types[k] === 'data' && tree.names[k].startsWith('Moyenne'));
  const name = tree.names[tree.ids.indexOf(id)];
  await session.call('tree.move', { ids: [id], id: find('condition', 'Moved') });
  await readTree();
  assert.deepEqual([count('data'), inFolder('Moved')], [n, 1]);
  // Back
  await session.call('tree.move', { ids: [find('data', name)], id: find('condition', 'Sim') });
  await readTree();
  assert.deepEqual([count('data'), inFolder('Moved')], [n, 0]);
  // Only files, and only to a folder
  await assert.rejects(session.call('tree.move', { ids: [find('condition', 'Moved')], id: find('condition', 'Sim') }));
  await assert.rejects(session.call('tree.move', { ids: [find('data', 'Sim ERP')], id: find('channel') }));
  // The other tests use the first folder of the list
  session.answers.push('Yes');
  await session.call('tree.delete', { ids: [find('condition', 'Moved')] });
  await readTree();
  assert.deepEqual([count('data'), find('condition', 'Moved')], [n, undefined]);
});

test('menus: every submenu of the files can be opened', async () => {
  for (const type of ['studydbsubj', 'studysubject', 'condition', 'channel', 'headmodel', 'data', 'results', 'link']) {
    const id = find(type);
    if (!id) continue;
    const items = await session.getItems((await session.call('menu.tree', { ids: [id] })).items);
    assert.ok(items.length > 3, type);
  }
  for (const name of ['File', 'Colormaps', 'Update', 'Plugins', 'Help']) {
    assert.ok(toList((await session.call('menu.main', { name })).items).length > 0, name);
  }
});

test('menus: view the content of a file, set the number of trials', async () => {
  const id = find('data', 'Sim ERP');
  const run = async (name) => {
    const item = (await session.getItems((await session.call('menu.tree', { ids: [id] })).items)).find((i) => i.text === name);
    assert.ok(item, name);
    session.take();
    await session.call('menu.run', { id: item.id });
    await session.waitEvents();
    return session.take();
  };
  const text = (await run('View file contents')).find((e) => e.event === 'text');
  assert.match(text.text, /ChannelFlag/);
  session.answers.push((q) => {
    assert.equal(q.type, 'input');
    assert.deepEqual(toList(q.values), ['1']);
    return ['12'];
  });
  await run('Set number of trials');
  const after12 = await run('View file contents');
  assert.match(after12.find((e) => e.event === 'text').text, /nAvg: *12/);
  session.answers.push(null);
  await run('Set number of trials');
});

test('menus: send to the process box, bad channels, special figures', async () => {
  const run = async (type, name, ...answers) => {
    const items = await session.getItems((await session.call('menu.tree', { ids: [find(type, type === 'data' ? 'Sim ERP' : undefined)] })).items);
    const item = items.find((i) => i.text === name);
    assert.ok(item, name);
    session.take();
    session.answers.push(...answers);
    await session.call('menu.run', { id: item.id });
    await session.waitEvents();
    assert.equal(session.answers.length, 0, 'All the questions were asked');
    const events = session.take();
    assert.deepEqual(events.filter((e) => e.event === 'error'), []);
    return events;
  };
  await run('data', 'Add to Process1');
  const isTree = (c) => c.kind === 'BstTree' && toList(c.nodes).length > 0;
  assert.deepEqual(toList(session.getControl('process', isTree).nodes).map((n) => n.name), ['Sim ERP [1]']);
  // Bad channels of all the files of a folder
  await run('condition', 'Mark some channels as bad...', ['Cz']);
  assert.match((await run('condition', 'View all bad channels')).find((e) => e.event === 'text').text, /Cz/);
  const [signals] = await session.open(find('data', 'Sim ERP'));
  const n = getLines(signals).length;
  await run('condition', 'Mark all channels as good', 'Yes');
  await session.closeAll();
  const [all] = await session.open(find('data', 'Sim ERP'));
  assert.equal(getLines(all).length, n + 1);
  // Bad trials: the page shows the new icon
  const trial = find('data', 'Sim ERP');
  const bad = (await run('data', 'Reject trial')).find((e) => e.event === 'tree.marked');
  assert.deepEqual(toList(bad.bad), [trial]);
  await readTree();
  assert.deepEqual(toList(tree.bad).map((k) => tree.ids[k]), [trial]);
  assert.deepEqual(toList((await run('data', 'Accept trial')).find((e) => e.event === 'tree.marked').bad), []);
  // The clipboard belongs to the page, not to MATLAB
  const file = toList(tree.files)[tree.ids.indexOf(trial)];
  const copied = (await run('data', 'Copy file path to clipboard')).filter((e) => e.event === 'clipboard');
  assert.equal(copied.length, 1);
  assert.ok(copied[0].text.replaceAll('\\', '/').endsWith(file), copied[0].text);
  const reference = (q) => toList(q.choices)[0];
  for (const [type, name, ...answers] of [
    ['link', 'Display on spheres/squares'], ['noisecov', 'Display as image'], ['headmodel', 'View EEG leadfield vectors', reference], ['headmodel', 'View EEG leadfield sensitivity'],
  ]) {
    await session.closeAll();
    await run(type, name, ...answers);
    assert.equal(session.drawing.figures.length, 1, name);
  }
  await session.closeAll();
});

test('tree: the three views', async () => {
  for (const [mode, type] of [['StudiesCond', 'condition'], ['Subjects', 'cortex'], ['StudiesSubj', 'condition']]) {
    await session.call('tree.mode', { mode });
    await readTree();
    await readTree();
    assert.equal(tree.mode, mode);
    assert.ok(count(type) > 0, mode);
    assert.equal(new Set(tree.ids).size, tree.ids.length);
    if (mode !== 'Subjects') continue;
    // Manual alignment of the surfaces
    const align = (await session.getItems((await session.call('menu.tree', { ids: [find('cortex')] })).items)).find((i) => i.text === 'innerskull');
    await session.call('menu.run', { id: align.id });
    await session.waitEvents();
    assert.equal(session.drawing.figures.length, 1);
    await session.closeAll();
  }
});

test('identifiers: they stay the same when the number of the folders changes', async () => {
  const before = toList(tree.ids);
  assert.equal(new Set(before).size, before.length);
  const copy = (await session.getItems((await session.call('menu.tree', { ids: [find('condition', 'Sim')] })).items)).find((i) => i.text === 'Duplicate folder');
  await session.call('menu.run', { id: copy.id });
  await readTree();
  assert.equal(count('condition'), before.filter((id) => id.startsWith('condition|')).length + 1);
  assert.deepEqual(before.filter((id) => !tree.ids.includes(id)), []);
  assert.equal(new Set(tree.ids).size, tree.ids.length);
  session.answers.push('Yes');
  await session.call('tree.delete', { ids: [find('condition', 'Sim_copy')] });
  await readTree();
  assert.deepEqual([...tree.ids].sort(), [...before].sort());
});

test('recordings: same values as in the file', async () => {
  const [figure] = await session.open(find('data', 'Sim ERP'));
  const lines = getLines(figure);
  assert.equal(lines.length, 63);
  const { xdata, ydata } = lines[0].props;
  assert.deepEqual([xdata.size[1], ydata.size[1]], [600, 600]);
  assert.ok(Math.abs(xdata.values[0] + 0.1) < 1e-6 && Math.abs(xdata.values[599] - 0.499) < 1e-6);
  const max = Math.max(...lines.map((l) => l.props.ydata.values.reduce((m, v) => Math.max(m, Math.abs(v)), 0)));
  assert.ok(max > 5 && max < 30, `Maximum: ${max} µV`);
  await session.act(figure, 'close');
  assert.equal(session.drawing.figures.length, 0);
});

test('sources: map, time, smooth surface', async () => {
  const [figure] = await session.open(find('link'));
  const getCortex = () => session.drawing.getObjects(figure.h, 'patch').sort((a, b) => b.props.vertices.size[0] - a.props.vertices.size[0])[0].props;
  const { vertices, faces, facevertexcdata: first } = getCortex();
  assert.equal(vertices.size[1], 3);
  assert.equal(first.size[0], vertices.size[0]);
  assert.ok(faces.values.every((i) => i >= 1 && i <= vertices.size[0]));
  await session.use('time', /Current time/, 'enter', { value: '100' });
  assert.notDeepEqual(getCortex().facevertexcdata.values, first.values);
  await session.use('tools', 'Smooth surface', 'change', { value: 50 });
  assert.notDeepEqual(getCortex().vertices.values.slice(0, 9), vertices.values.slice(0, 9));
  await session.use('tools', 'Smooth surface', 'change', { value: 0 });
  await session.closeAll();
});

test('recordings: several files selected', async () => {
  const ids = tree.ids.filter((_, k) => tree.types[k] === 'data').slice(0, 2);
  const items = await session.getItems((await session.call('menu.tree', { ids })).items);
  session.take();
  await session.call('menu.run', { id: items.find((i) => i.text === 'EEG').id });
  await session.waitEvents();
  assert.deepEqual(session.take('error'), []);
  assert.equal(session.drawing.figures.length, 2);
  await session.closeAll();
});

test('links: time and selected channels are the same in all the figures', async () => {
  const [signals] = await session.open(find('data', 'Sim ERP'));
  const [map] = await session.open(find('link'));
  const getCursor = () => {
    const { xdata } = session.drawing.getObjects(signals.h, 'line').find((l) => l.props.tag === 'Cursor').props;
    return Array.isArray(xdata) ? xdata[0] : xdata.values[0];
  };
  await session.use('time', /Current time/, 'enter', { value: '100' });
  assert.ok(Math.abs(getCursor() - 0.1) < 1e-6);
  await session.press(map, 'rightarrow');
  assert.ok(Math.abs(getCursor() - 0.101) < 1e-6);
  // Click on a line, then Enter: new figure with this channel
  const line = getLines(signals)[4];
  const { color } = line.props;
  for (const type of ['down', 'up']) await session.act(signals, type, { object: line.h });
  assert.notDeepEqual(line.props.color, color);
  await session.press(signals, 'return');
  assert.equal(session.drawing.figures.length, 3);
  assert.equal(getLines(session.drawing.figures.at(-1)).length, 1);
  await session.press(signals, 'escape');
  assert.deepEqual(line.props.color, color);
  await session.closeAll();
});

test('links: next and previous file, the same time', async () => {
  const [signals] = await session.open(find('data', 'Sim ERP'));
  await session.use('time', /Current time/, 'enter', { value: '200' });
  const { name } = signals.props;
  await session.press(signals, 'f3');
  assert.notEqual(signals.props.name, name);
  // The same signals as when this file is opened from the explorer
  const next = tree.ids.find((_, k) => tree.types[k] === 'data' && signals.props.name.endsWith(`/${tree.names[k]}`));
  const nLines = getLines(signals).length;
  assert.equal(session.getControl('time', /Current time/).text, '200.0');
  await session.press(signals, 'f3', ['shift']);
  assert.equal(signals.props.name, name);
  await session.closeAll();
  const [direct] = await session.open(next);
  assert.equal(getLines(direct).length, nLines);
  await session.closeAll();
});

test('process: pipeline editor, options, run', async () => {
  await session.openPipeline([find('data', 'Sim ERP')], 'Pre-process', 'Band-pass filter');
  await session.use('window', (c) => c.kind === 'JTextField' && c.text === '40.000', 'enter', { value: '30' });
  await readTree();
  const n = count('data');
  session.take();
  await session.use('window', 'Run');
  assert.ok(session.take('progress').length > 0);
  assert.match(session.getReport(), /0 errors and 1 warnings.*process_bandpass/s);
  await session.use('window', (c) => c.kind === 'JFrame', 'close');
  assert.equal(session.drawing.windows.length, 0);
  await readTree();
  assert.equal(count('data'), n + 1);
  const name = tree.names.find((text) => /low\(30Hz\)/.test(text));
  assert.ok(name, String(tree.names));
  session.answers.push('Yes');
  await session.call('tree.delete', { ids: [tree.ids[tree.names.indexOf(name)]] });
  await readTree();
  assert.equal(count('data'), n);
});

test('process: the errors of the report are displayed', async () => {
  await session.openPipeline([find('data', 'Sim ERP')], 'Pre-process', 'Band-pass filter');
  await session.use('window', (c) => c.kind === 'JTextField' && c.text === '30.000', 'enter', { value: '0' });
  await readTree();
  const n = count('data');
  session.take();
  await session.use('window', 'Run');
  // Only one file: a message instead of the window of the report
  const [message] = session.take().filter((e) => e.event === 'message' || e.event === 'error');
  assert.match(`${message.title} ${message.message}`, /Error report.*process_bandpass/s);
  assert.equal(session.drawing.windows.length, 0);
  await readTree();
  assert.equal(count('data'), n);
});

test('file removed from the disk: a message, and MATLAB still works', async () => {
  await session.closeAll();
  await readTree();
  const id = find('data', 'Sim ERP');
  const file = path.join(dataDir, id.split('|')[1]);
  renameSync(file, `${file}.old`);
  try {
    session.take();
    const error = await session.call('tree.open', { id }).then(() => null, (e) => e);
    await session.waitEvents();
    assert.ok(error || session.take().some((e) => ['error', 'message'].includes(e.event)));
  } finally {
    renameSync(`${file}.old`, file);
  }
  assert.equal((await session.open(id)).length, 1);
});

test('commands that are not valid', async () => {
  await assert.rejects(session.call('not.a.command'));
  await assert.rejects(session.call('tree.open', { id: 'data|../../none.mat|1' }));
  // Figure or window that was just closed: nothing happens
  await session.call('panel.event', { id: 999999, type: 'click' });
  await session.call('draw.event', { id: 999999, type: 'key' });
  await assert.rejects(session.call('menu.run', { id: 999999 }));
  assert.ok((await session.call('tree.get')).ids.length > 1);
});
