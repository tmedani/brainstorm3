// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the special values with the real MATLAB (protocol WebValues), and of the end of the session. See web/README.md
import assert from 'node:assert/strict';
import { existsSync } from 'node:fs';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession } from './session.js';

const toList = (x) => (x === undefined || x === null ? [] : Array.isArray(x) ? x : [x]);
const userDir = path.join(process.env.BST_TEST_HOME, '.brainstorm');
let session;
let tree;

async function readTree() {
  tree = await session.call('tree.get');
  for (let i = 0; i < 3; i++) {
    for (const k of toList(tree.lazy)) await session.call('tree.expand', { id: tree.ids[k] });
    tree = await session.call('tree.get');
  }
}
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
async function open(id) {
  session.take();
  await session.call('tree.open', { id });
  await session.waitEvents();
  return session.take('figure').at(-1).figure;
}
/** Extremes and column of a matrix sent by MATLAB. */
const getMinMax = (values) => [values.reduce((m, v) => Math.min(m, v), Infinity), values.reduce((m, v) => Math.max(m, v), -Infinity)];
const getColumn = ({ values, size }, k) => values.slice(k * size[0], (k + 1) * size[0]);
const isClose = (a, b) => assert.ok(Math.abs(a / b - 1) < 1e-5, `${a} is not ${b}`);

before(start, { timeout: 120000 });
after(() => session?.quit());

test('continuous file: the limits of the source map are the ones of the page', async () => {
  const figure = await open(find('link'));
  assert.ok(figure.isRaw);
  // Same rule as GetResultsMaximum in bst_memory.m: map at the maximum of the power of the sensors
  const check = async () => {
    const map = await session.call('figure.map', { id: figure.id, first: 1, last: figure.nTime });
    await session.call('figure.related', { id: figure.id, target: 'recordings' });
    await session.waitEvents();
    const signals = await session.call('figure.timeseries', { id: session.take('figure').at(-1).figure.id });
    const power = Array.from({ length: figure.nTime }, (_, k) => getColumn(signals.values, k).reduce((sum, v) => sum + v * v, 0));
    const [min, max] = getMinMax(getColumn(map.values, power.indexOf(Math.max(...power))));
    isClose(map.dataMinMax[0], min);
    isClose(map.dataMinMax[1], max);
    return map;
  };
  const first = await check();
  isClose(first.dataMinMax[1], figure.dataMinMax[1]);
  await session.call('figure.page', { id: figure.id, start: 8 });
  const second = await check();
  const ratio = second.dataMinMax[1] / first.dataMinMax[1];
  assert.ok(ratio > 5 && ratio < 20, `Ratio: ${ratio}`);
  await session.call('figure.page', { id: figure.id, start: 0 });
  assert.deepEqual((await check()).dataMinMax, first.dataMinMax);
  await session.call('memory.unload');
});

test('recordings with NaN and Inf: zero, as on the desktop', async () => {
  const figure = await open(find('data', 'Not finite'));
  const { values, channels } = await session.call('figure.timeseries', { id: figure.id });
  assert.ok(values.values.every(Number.isFinite));
  const get = (iRow, iTime) => values.values[iTime * values.size[0] + iRow];
  assert.equal(toList(channels).length, values.size[0]);
  assert.deepEqual([get(1, 9), get(1, 19), get(3, 99), get(4, 100)], [0, 0, 0, 0]);
  assert.ok([get(1, 8), get(1, 20), get(3, 98), get(4, 101)].every((v) => v !== 0));
  await session.call('memory.unload');
});

test('one value for each scout: the vertices out of the scouts have no value', async () => {
  const figure = await open(find('results', 'Scouts'));
  const { values, dataMinMax } = await session.call('figure.map', { id: figure.id, first: 1, last: 1 });
  assert.equal(values.size[0], figure.nVertices);
  const known = values.values.filter((v) => !Number.isNaN(v));
  assert.ok(known.length > 0 && known.length < figure.nVertices);
  const [min, max] = getMinMax(known);
  assert.ok(max < 0, 'No zero for the other vertices');
  isClose(dataMinMax[0], min);
  isClose(dataMinMax[1], max);
  await session.call('memory.unload');
});

test('scouts with an overlap: the values of all the scouts are sent, for the limits of the colormap', async () => {
  const figure = await open(find('results', 'Overlap'));
  const { values, scouts } = await session.call('figure.map', { id: figure.id, first: 11, last: 12 });
  assert.deepEqual(scouts.size, [3, 2]);
  [10, 2, 4, 10, 2, 4].forEach((v, k) => isClose(scouts.values[k], v * 1e-12));
  [2, 2, 4].forEach((v, k) => isClose(values.values[k], v * 1e-12));
  await session.call('memory.unload');
});

test('map of latencies: limits and units of the time', async () => {
  const figure = await open(find('results', 'Latency'));
  assert.equal(figure.colormapType, 'time');
  const map = await session.call('figure.map', { id: figure.id, first: 1, last: 1 });
  assert.deepEqual([map.units, map.factor], ['ms', 1000]);
  assert.ok(Math.abs(map.dataMinMax[0]) < 1e-9);
  isClose(map.dataMinMax[1], 0.299);
  await session.call('memory.unload');
});

test('processes: bad trials ignored, errors displayed', async () => {
  const files = toList((await session.call('process.files', { ids: [find('condition', 'Values')] })).data);
  assert.equal(files.length, 2);
  assert.equal(tree.types.filter((type, k) => type === 'data' && ['Good trial', 'Bad trial', 'Not finite'].includes(tree.names[k])).length, 3);
  const raw = toList((await session.call('process.files', { ids: [find('rawdata')] })).data);
  const form = await session.call('process.form', { process: 'process_import_data_event', files: raw });
  const options = Object.fromEntries(toList(form.options).filter((o) => !['label', 'separator', 'button', 'unsupported'].includes(o.kind)).map((o) =>
    [o.name, o.kind === 'range' ? { isAll: o.isAll ?? false, start: toList(o.value)[0], stop: toList(o.value)[1] } : o.kind === 'list' ? toList(o.value) : o.value]));
  const result = await session.call('process.run', { process: 'process_import_data_event', files: raw, options: { ...options, subjectname: 'Subject01', eventname: 'none' } });
  assert.equal(result.nOutputs, 0);
  assert.ok(toList(result.errors).length > 0, 'The errors of the report');
  assert.match(toList(result.errors).join(), /event/i);
  // Not the ones of the previous process
  const good = await session.call('process.form', { process: 'process_absolute', files: files.slice(0, 1) });
  assert.ok(good);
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
  assert.equal(toList((await session.call('process.files', { ids: getGroups() })).data).length, 8);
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
