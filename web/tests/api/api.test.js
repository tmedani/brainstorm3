// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of all the commands with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { readdirSync, renameSync } from 'node:fs';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession } from './session.js';

const NAME = 'Test <b>é</b> & "µ"';
const toList = (x) => (x === undefined || x === null ? [] : Array.isArray(x) ? x : [x]);
const dataDir = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db', 'WebTest', 'data');
let session;
let tree;

before(async () => {
  session = await openSession();
}, { timeout: 120000 });
after(() => session?.quit());

/** Reads the tree again, with the content of all the folders. */
async function readTree() {
  tree = await session.call('tree.get');
  for (const k of toList(tree.lazy)) await session.call('tree.expand', { id: tree.ids[k] });
  tree = await session.call('tree.get');
  return tree;
}
const find = (type, name) => tree.ids.find((_, k) => tree.types[k] === type && (name === undefined || tree.names[k] === name));
const count = (type) => tree.types.filter((t) => t === type).length;

async function open(id) {
  session.take();
  await session.call('tree.open', { id });
  await session.waitEvents();
  return session.take('figure').map((e) => e.figure);
}

/** The items of a menu, with all its submenus. */
async function getItems(items) {
  const list = [];
  for (const item of toList(items)) {
    list.push(item);
    if (item.kind === 'menu') list.push(...(await getItems(item.items ?? (await session.call('menu.open', { id: item.id })).items)));
  }
  return list;
}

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
  await session.call('tree.rename', { id, name: NAME });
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

test('menus: every submenu of the files can be opened', async () => {
  for (const type of ['studydbsubj', 'studysubject', 'condition', 'channel', 'headmodel', 'data', 'results', 'link']) {
    const id = find(type);
    if (!id) continue;
    const items = await getItems((await session.call('menu.tree', { ids: [id] })).items);
    assert.ok(items.length > 3, type);
  }
  for (const name of ['File', 'Colormaps', 'Update', 'Plugins', 'Help']) {
    assert.ok(toList((await session.call('menu.main', { name })).items).length > 0, name);
  }
});

test('menus: view the content of a file, set the number of trials', async () => {
  const id = find('data', 'Sim ERP');
  const run = async (name) => {
    const item = (await getItems((await session.call('menu.tree', { ids: [id] })).items)).find((i) => i.text === name);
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

test('recordings: same values as in the file', async () => {
  const [figure] = await open(find('data', 'Sim ERP'));
  assert.equal(figure.kind, 'timeseries');
  const answer = await session.call('figure.timeseries', { id: figure.id });
  assert.deepEqual(answer.values.size, [toList(answer.channels).length, 600]);
  assert.ok(Math.abs(figure.timeStart + 0.1) < 1e-9 && Math.abs(figure.timeStop - 0.499) < 1e-9);
  const max = answer.values.values.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
  assert.ok(max > 5 && max < 30, `Maximum: ${max} µV`);
  await session.call('figure.close', { id: figure.id });
  await assert.rejects(session.call('figure.timeseries', { id: figure.id }));
});

test('sources: map, surface, smooth surface and colormap', async () => {
  const [figure] = await open(find('link'));
  assert.equal(figure.kind, 'surface');
  const all = await session.call('figure.map', { id: figure.id, first: 1, last: 600 });
  assert.deepEqual(all.values.size, [figure.nVertices, 600]);
  const one = await session.call('figure.map', { id: figure.id, first: 200, last: 200 });
  assert.deepEqual([...one.values.values.slice(0, 50)], [...all.values.values.slice(199 * figure.nVertices, 199 * figure.nVertices + 50)]);
  const max = all.values.values.reduce((m, v) => Math.max(m, v), -Infinity);
  assert.ok(Math.abs(max / figure.dataMinMax[1] - 1) < 1e-5);
  const surface = await session.call('surface.get', { file: figure.surfaceFile });
  assert.deepEqual(surface.vertices.size, [3, figure.nVertices]);
  assert.ok(surface.faces.values.every((i) => i < figure.nVertices));
  const smooth = await session.call('surface.smooth', { file: figure.surfaceFile, smooth: 0.5 });
  assert.notDeepEqual(smooth.vertices.values.slice(0, 9), surface.vertices.values.slice(0, 9));
  assert.equal((await session.call('colormap.get', { type: figure.colormapType })).colors.size[0], 3);
  // After the end of the file
  assert.equal((await session.call('figure.map', { id: figure.id, first: 599, last: 700 })).values.size[1], 2);
});

test('links: channels, time and options are the same for all the figures', async () => {
  const [figure] = await open(find('data', 'Sim ERP'));
  const names = toList((await session.call('figure.timeseries', { id: figure.id })).channels);
  await session.call('channels.select', { names: names.slice(0, 2) });
  await session.waitEvents();
  assert.deepEqual(session.take('sync').at(-1).channels, names.slice(0, 2));
  // The state is still there for a new page
  await session.call('time.set', { time: 0.1 });
  let info = await session.call('session.info');
  assert.deepEqual(toList(info.link.channels), names.slice(0, 2));
  assert.ok(Math.abs(info.link.time - 0.1) < 1e-6);
  await session.waitEvents();
  assert.ok(Math.abs(session.take('sync').at(-1).time - 0.1) < 1e-6);
  // Nothing new: no message
  await session.call('time.set', { time: 0.1 });
  await session.waitEvents();
  assert.equal(session.take('sync').length, 0);

  // Options of the figures: also the default ones of the next figures
  await session.call('figure.options', { id: figure.id, options: { isColumn: true, isFlipY: true, gain: 2 } });
  await session.call('figure.uniform', { isUniform: false });
  info = await session.call('session.info');
  assert.equal(toList(info.figures).find((f) => f.id === figure.id).view.gain, 2);
  assert.deepEqual([info.displayMode, info.isFlipY, info.isUniform], ['column', true, false]);
  await session.call('figure.options', { id: figure.id, options: { isColumn: false, isFlipY: false, gain: 1 } });
  await session.call('figure.uniform', { isUniform: true });
});

test('links: view the selected channels, bad channels', async () => {
  const [figure] = await open(find('data', 'Sim ERP'));
  const getNames = async (id) => toList((await session.call('figure.timeseries', { id })).channels);
  const names = await getNames(figure.id);
  await session.call('channels.view', { id: figure.id, names: names.slice(2, 4) });
  await session.waitEvents();
  const events = session.take();
  const part = events.find((e) => e.event === 'figure').figure;
  assert.notEqual(part.id, figure.id);
  assert.deepEqual(await getNames(part.id), names.slice(2, 4));
  assert.deepEqual(toList(events.findLast((e) => e.event === 'sync')?.channels), []);

  await session.call('channels.flag', { id: figure.id, names: names.slice(0, 2), mode: 'bad' });
  await session.waitEvents();
  assert.equal(session.take('data').length, 1);
  assert.deepEqual(await getNames(figure.id), names.slice(2));
  await session.call('channels.flag', { id: figure.id, names: names.slice(4, 7), mode: 'only' });
  assert.deepEqual(await getNames(figure.id), names.slice(4, 7));
  // Never all the channels
  await session.call('channels.flag', { id: figure.id, names: names.slice(4, 7), mode: 'bad' });
  assert.deepEqual(await getNames(figure.id), names.slice(4, 7));
  await session.call('channels.flag', { id: figure.id, names: [], mode: 'good' });
  assert.deepEqual(await getNames(figure.id), names);
  await session.call('figure.close', { id: part.id });
  await session.waitEvents();
  assert.deepEqual(session.take('figure.closed').map((e) => e.id), [part.id]);
  assert.deepEqual(await getNames(figure.id), names);
});

test('links: recordings, sources, next and previous file', async () => {
  await readTree();
  const n = count('data');
  assert.ok(n > 1);
  await session.call('memory.unload');
  const [signals] = await open(find('data', 'Sim ERP'));
  await session.call('figure.related', { id: signals.id, target: 'results' });
  await session.waitEvents();
  const [map] = session.take('figure').map((e) => e.figure);
  assert.equal(map.kind, 'surface');
  assert.equal(map.dataFile, signals.dataFile);
  await session.call('figure.related', { id: map.id, target: 'recordings' });
  await session.waitEvents();
  assert.equal(session.take('figure')[0].figure.id, signals.id);

  await session.call('time.set', { time: 0.2 });
  session.take();
  await session.call('figure.navigate', { id: signals.id, action: 'NextData' });
  await session.waitEvents();
  const events = session.take();
  const moved = events.filter((e) => e.event === 'figure');
  assert.deepEqual(moved.map((e) => e.figure.id).sort(), [signals.id, map.id].sort());
  assert.ok(moved.every((e) => !e.isFront && e.figure.dataFile !== signals.dataFile && e.figure.dataFile === moved[0].figure.dataFile));
  assert.notEqual(moved.find((e) => e.figure.kind === 'surface').figure.file, map.file);
  assert.ok(Math.abs((await session.call('session.info')).link.time - 0.2) < 1e-6, 'The time does not change');
  assert.equal((await session.call('figure.map', { id: map.id, first: 1, last: 1 })).values.size[0], map.nVertices);
  // Last file: nothing changes
  for (let i = 2; i < n; i++) await session.call('figure.navigate', { id: signals.id, action: 'NextData' });
  await session.waitEvents();
  assert.equal(session.take('figure').length, 2 * (n - 2));
  await session.call('figure.navigate', { id: signals.id, action: 'NextData' });
  await session.call('figure.navigate', { id: signals.id, action: 'NextSubject' });
  await session.waitEvents();
  assert.equal(session.take('figure').length, 0);
  for (let i = 1; i < n; i++) await session.call('figure.navigate', { id: map.id, action: 'PreviousData' });
  await session.waitEvents();
  assert.equal(session.take('figure').at(-1).figure.dataFile, signals.dataFile);

  // The files of a figure are not unloaded when another figure is closed
  await session.call('figure.close', { id: signals.id });
  assert.equal((await session.call('figure.map', { id: map.id, first: 5, last: 5 })).values.size[1], 1);
});

test('process: list, form, run and options that are not valid', async () => {
  const files = toList((await session.call('process.files', { ids: [find('data', 'Sim ERP')] })).data);
  assert.equal(files.length, 1);
  const list = (await session.call('process.list', { files })).processes;
  assert.equal(list.find((p) => p.name === 'process_bandpass').reason, '');
  const form = await session.call('process.form', { process: 'process_bandpass', files });
  const values = {};
  for (const o of toList(form.options)) {
    if (['label', 'separator', 'button', 'unsupported'].includes(o.kind)) continue;
    if (o.kind === 'range') values[o.name] = { isAll: o.isAll ?? false, start: toList(o.value)[0], stop: toList(o.value)[1] };
    else values[o.name] = o.kind === 'list' ? toList(o.value) : o.value;
  }
  Object.assign(values, { highpass: '1', lowpass: '30' });
  const n = count('data');
  session.take();
  const result = await session.call('process.run', { process: 'process_bandpass', files, options: values });
  assert.equal(result.nOutputs, 1);
  assert.deepEqual(toList(result.errors), []);
  assert.ok(session.take('progress').length > 0);
  await readTree();
  assert.equal(count('data'), n + 1);
  assert.ok(tree.names.some((name) => /band\(1-30Hz\)/.test(name)), tree.names.join());
  // Text in a field for a number
  const error = await session.call('process.run', { process: 'process_bandpass', files, options: { ...values, lowpass: 'abc' } }).then(() => null, (e) => e);
  assert.match(error.message, /number/i);
  assert.equal(count('data'), n + 1);
  // Remove the new file
  await session.call('tree.delete', { ids: [tree.ids[tree.names.findIndex((name) => /band\(1-30Hz\)/.test(name))]] });
});

test('file removed from the disk: a message, and MATLAB still works', async () => {
  await session.call('memory.unload');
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
  assert.equal((await open(id)).length, 1);
});

test('commands that are not valid', async () => {
  await assert.rejects(session.call('not.a.command'));
  await assert.rejects(session.call('tree.open', { id: 'data|../../none.mat|1' }));
  await assert.rejects(session.call('surface.get', { file: '../../../../etc/passwd' }));
  await assert.rejects(session.call('menu.run', { id: 999999 }));
  assert.ok((await session.call('tree.get')).ids.length > 1);
});
