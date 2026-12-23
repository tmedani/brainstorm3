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

test('menus: send to the process box, bad channels, and windows that are not available', async () => {
  const run = async (type, name, ...answers) => {
    const items = await getItems((await session.call('menu.tree', { ids: [find(type, type === 'data' ? 'Sim ERP' : undefined)] })).items);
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
  const added = (await run('data', 'Add to Process1')).find((e) => e.event === 'process.add');
  assert.deepEqual(toList(added.ids), [find('data', 'Sim ERP')]);
  const text = (events) => events.filter((e) => e.event === 'message').map((e) => e.message).join();
  assert.match(text(await run('data', 'Add to Process2(A)')), /"Process2" is not available/);
  assert.match(text(await run('condition', 'Compute head model')), /is not available/);
  // Bad channels of all the files of a folder
  const [figure] = await open(find('data', 'Sim ERP'));
  const channel = toList((await session.call('figure.timeseries', { id: figure.id })).channels)[0];
  await run('condition', 'Mark some channels as bad...', [channel]);
  assert.match((await run('condition', 'View all bad channels')).find((e) => e.event === 'text').text, new RegExp(channel));
  await run('condition', 'Mark all channels as good', 'Yes');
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
  // Figures that are not available: a message, and no figure without its content
  const isMissing = async (type, name) => {
    const events = await run(type, name);
    assert.match(text(events), /is not available in the browser/, name);
    assert.equal(events.filter((e) => e.event === 'figure').length, 0, name);
  };
  await isMissing('link', 'Display on spheres/squares');
  await isMissing('noisecov', 'Display as image');
  await isMissing('headmodel', 'View EEG leadfield vectors');
  await isMissing('headmodel', 'View EEG leadfield sensitivity');
  await session.call('memory.unload');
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
    // Window that is not available: an error, because some processes wait for the alignment
    const align = (await getItems((await session.call('menu.tree', { ids: [find('cortex')] })).items)).find((i) => i.text === 'innerskull');
    session.take();
    const reply = await session.call('menu.run', { id: align.id }).then(() => '', (err) => err.message);
    await session.waitEvents();
    const events = session.take();
    assert.match(reply + events.map((e) => e.message ?? '').join(), /manual alignment is not available in the browser/);
    assert.equal(events.filter((e) => e.event === 'figure').length, 0);
  }
});

test('identifiers: they stay the same when the number of the folders changes', async () => {
  const before = toList(tree.ids);
  assert.equal(new Set(before).size, before.length);
  const copy = (await getItems((await session.call('menu.tree', { ids: [find('condition', 'Sim')] })).items)).find((i) => i.text === 'Duplicate folder');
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

test('recordings: several files selected', async () => {
  const ids = tree.ids.filter((_, k) => tree.types[k] === 'data').slice(0, 2);
  const items = await getItems((await session.call('menu.tree', { ids })).items);
  session.take();
  await session.call('menu.run', { id: items.find((i) => i.text === 'EEG').id });
  await session.waitEvents();
  const events = session.take();
  assert.deepEqual(events.filter((e) => e.event === 'error'), []);
  const figures = events.filter((e) => e.event === 'figure').map((e) => e.figure);
  assert.deepEqual(figures.map((f) => `data|${f.file}`), ids);
  for (const { id } of figures) await session.call('figure.close', { id });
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

test('process: the list is right about the forms that are not available', async () => {
  for (const type of ['data', 'results']) {
    const files = toList((await session.call('process.files', { ids: [find('data', 'Sim ERP')] }))[type]).slice(0, 1);
    const { processes } = await session.call('process.list', { files });
    let n = 0;
    for (const { name, reason } of processes) {
      if (reason !== '' && reason !== 'Not available in the browser yet') continue;
      const { options } = await session.call('process.form', { process: name, files });
      assert.equal(toList(options).some((o) => o.kind === 'unsupported'), reason !== '', name);
      n++;
    }
    assert.ok(n > 20, `${n} forms`);
  }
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
