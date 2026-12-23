// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { describe, expect, test } from 'vitest';
import { decodeAnswer, toList, type MatlabArray } from './api/decode';
import type { Colormap, Figure, TreeAnswer } from './api/types';
import { applyThreshold, computeVertexColors, getColorIndex, getColorLimits, getThresholdMarks, type Limits } from './figures/colors';
import { getFieldPower, getLimits, reduceSignal } from './figures/reduce';
import { formatTick, formatTime, getSampleIndex, getTicks, getTimeUnit, getTimeWindow, snapTime } from './figures/time';
import { parseLabel, plainText } from './text/parse_label';
import { buildTree, getAncestors, getNodeIcon, getNodeStyle, getRows, restrictSelection } from './tree/model';

function encode(answer: object, bytes: ArrayBufferView): ArrayBuffer {
  const json = new TextEncoder().encode(JSON.stringify(answer));
  const start = Math.ceil((4 + json.length) / 8) * 8;
  const all = new Uint8Array(start + bytes.byteLength);
  new DataView(all.buffer).setUint32(0, json.length, true);
  all.set(json, 4);
  all.set(new Uint8Array(bytes.buffer), start);
  return all.buffer;
}

describe('answers of MATLAB', () => {
  test('arrays, text and lists', () => {
    const values = new Float64Array([1, 2, 3, 4, 5, NaN]);
    const answer = decodeAnswer(encode({ ok: true, result: { name: 'été 😀', list: [{ v: { binary: { type: 'double', size: [2, 3], offset: 0 } } }] } }, values)) as
      { name: string; list: { v: MatlabArray }[] };
    expect(answer.name).toBe('été 😀');
    expect(answer.list[0]!.v).toMatchObject({ rows: 2, columns: 3 });
    expect([...answer.list[0]!.v.values]).toEqual([1, 2, 3, 4, 5, NaN]);
  });
  test('errors', () => {
    expect(() => decodeAnswer(encode({ ok: false, error: { message: 'No file', identifier: 'a:b' } }, new Uint8Array(0)))).toThrow('No file');
  });
  test('lists of zero or one element', () => {
    expect(toList(3)).toEqual([3]);
    expect(toList([])).toEqual([]);
    expect(toList(null)).toEqual([]);
  });
});

describe('labels', () => {
  test('known tags only, text is never lost', () => {
    expect(parseLabel('<HTML><B>Use</B> a &lt; b<BR><FONT color="#999999">2016</FONT>')).toEqual([
      [{ text: 'Use', bold: true }, { text: ' a < b' }],
      [{ text: '2016', color: '#999999' }],
    ]);
    expect(plainText('File <script>alert(1)</script> <img src=x onerror=y>')).toBe('File <script>alert(1)</script> <img src=x onerror=y>');
    expect(plainText('A & B < C')).toBe('A & B < C');
  });
  test('colors cannot contain anything else', () => {
    expect(parseLabel('<FONT color="red;background:url(x)">a</FONT>')[0]![0]!.color).toBe('red');
    // Numbers that are not characters: only text
    expect(plainText('&#233;&#xE9;&#XE9; &#1114112;&#55296;&#0;&#99999999999999999999;&#x110000;&#xD800;')).toBe('ééé &#1114112;&#55296;&#0;&#99999999999999999999;&#x110000;&#xD800;');
  });
});

const figure = (f: Partial<Figure>): Figure => ({
  id: 1, kind: 'timeseries', title: '', file: '', dataFile: '', surfaceFile: '', modality: 'EEG', isStatic: false, isRaw: false,
  nTime: 600, timeStart: -0.1, timeStop: 0.499, fullStart: -0.1, fullStop: 0.499, factor: 1, units: '', ...f,
});

describe('time', () => {
  test('window of all the figures', () => {
    expect(getTimeWindow([])).toBeNull();
    expect(getTimeWindow([figure({ isStatic: true, nTime: 2 })])).toBeNull();
    const w = getTimeWindow([figure({}), figure({ timeStart: -0.2, nTime: 700 })])!;
    expect(w.start).toBe(-0.2);
    expect(w.count).toBe(700);
  });
  test('closest sample', () => {
    const w = getTimeWindow([figure({})])!;
    expect(snapTime(0.10049, w)).toBeCloseTo(0.1, 10);
    expect(snapTime(9, w)).toBeCloseTo(0.499, 10);
    expect(getSampleIndex(figure({}), 0)).toBe(100);
    expect(getSampleIndex(figure({}), -5)).toBe(0);
  });
  test('units and digits of panel_time.m', () => {
    const unit = (f: Partial<Figure>) => getTimeUnit(getTimeWindow([figure(f)])!);
    expect(unit({})).toMatchObject({ unit: 'ms', precision: 0 });
    expect(unit({ nTime: 1199 })).toMatchObject({ unit: 'ms', precision: 1 });
    expect(unit({ timeStop: 4, nTime: 4101, fullStop: 4 })).toMatchObject({ unit: 's', precision: 3 });
    expect(unit({ isRaw: true, fullStop: 300 }).unit).toBe('s');
    expect(formatTime(-0.00001, unit({}))).toBe('0');
    expect(formatTime(0.0315, unit({ nTime: 1199 }))).toBe('31.5');
  });
  test('ticks', () => {
    expect(getTicks(-0.1, 0.4, 5)).toHaveLength(6);
    expect(getTicks(-0.1, 0.4, 5).map((t, _, all) => formatTick(t, all))).toEqual(['-0.1', '0.0', '0.1', '0.2', '0.3', '0.4']);
    expect(getTicks(1, 1, 5)).toEqual([]);
  });
});

describe('recordings', () => {
  test('the extremes of each pixel are kept', () => {
    const n = 5000;
    const values = new Float32Array(2 * n);
    for (let i = 0; i < n; i++) values[2 * i + 1] = Math.sin(i / 7);
    values[2 * 1234 + 1] = 50;
    values[2 * 1235 + 1] = -60;
    const out = new Uint32Array(n);
    const count = reduceSignal(values, 2, 1, 0, n - 1, 100, out);
    const kept = [...out.subarray(0, count)];
    expect(count).toBeLessThanOrEqual(200);
    expect(kept).toContain(1234);
    expect(kept).toContain(1235);
    expect(kept).toEqual([...kept].sort((a, b) => a - b));
  });
  test('few samples: all of them; NaN: no crash', () => {
    const out = new Uint32Array(5000);
    expect(reduceSignal(new Float32Array(10), 1, 0, 2, 9, 100, out)).toBe(8);
    expect(reduceSignal(new Float32Array(5000).fill(NaN), 1, 0, 0, 4999, 100, out)).toBe(100);
    expect(getLimits(new Float32Array([NaN, 2, -1]))).toEqual([-1, 2]);
    expect(getLimits(new Float32Array([NaN]))).toEqual([0, 0]);
  });
  test('global field power is std() of MATLAB', () => {
    expect([...getFieldPower(new Float32Array([1, 2, 3, 4, 2, 2, 2, 2]), 4)]).toEqual([Math.fround(1.2909944487358056), 0]);
  });
});

describe('colors of the maps', () => {
  const map = (m: Partial<Colormap>): Colormap => ({
    type: 'source', name: '', isAbsoluteValues: true, isRealMin: false, maxMode: 'global', minValue: null, maxValue: null, displayColorbar: true,
    colors: { rows: 3, columns: 5, values: new Float32Array(15).map((_, i) => Math.floor(i / 3) / 4) }, ...m,
  });
  const values = new Float32Array([-4, -1, 0, 2, 3]);
  test('limits: rules of bst_colormaps.m', () => {
    const limits = (m: Partial<Colormap>, minMax: Limits | null = [-10, 8]) => getColorLimits(map(m), values, minMax);
    expect(limits({})).toEqual([0, 10]);
    expect(limits({ isAbsoluteValues: false })).toEqual([-10, 10]);
    expect(limits({ isRealMin: true })).toEqual([0, 10]);
    expect(limits({ isRealMin: true, isAbsoluteValues: false })).toEqual([-10, 8]);
    expect(limits({ maxMode: 'local' })).toEqual([0, 4]);
    expect(limits({ maxMode: 'local', isAbsoluteValues: false })).toEqual([-4, 4]);
    expect(limits({ maxMode: 'local', isAbsoluteValues: false, isRealMin: true })).toEqual([-4, 3]);
    expect(limits({ maxMode: 'custom', minValue: 1, maxValue: 2 })).toEqual([1, 2]);
    expect(limits({ maxMode: 'custom', minValue: 1, maxValue: 2 }, null)).toEqual([0, 4]);
    // NaN: vertices that are not in a scout
    expect(getColorLimits(map({ maxMode: 'local', isAbsoluteValues: false, isRealMin: true }), new Float32Array([NaN, -3, NaN, -1]), [-3, -1])).toEqual([-3, -1]);
  });
  test('threshold: rules of figure_3d.m', () => {
    expect([-4, -1, 2, 3].map((v) => applyThreshold(v, [-4, 4], 0.5, false))).toEqual([-4, 0, 2, 3]);
    expect([0, 1, 2, 9].map((v) => applyThreshold(v, [0, 4], 0.5, true))).toEqual([0, 0, 2, 4]);
    expect([-4, -1, 1].map((v) => applyThreshold(v, [-4, -0.5], 0.5, false))).toEqual([-4, -1, 0]);
  });
  test('marks of the threshold on the colorbar: rules of figure_3d.m', () => {
    expect(getThresholdMarks([-4, 4], 0.5, false)).toEqual([2, -2]);
    expect(getThresholdMarks([0, 4], 0.25, true)).toEqual([1]);
    expect(getThresholdMarks([-4, -1], 0.5, false)).toEqual([-1]);
    expect(getThresholdMarks([0, 4], 0, true)).toEqual([]);
  });
  test('index in the colormap', () => {
    expect([-1, 0, 0.12, 0.13, 1, 2].map((v) => getColorIndex(v, [0, 1], 5))).toEqual([0, 0, 0, 1, 4, 4]);
  });
  test('vertices: anatomy under the threshold, map above', () => {
    const out = new Uint8Array(20);
    const anatomy = { colors: [[0.2, 0.2, 0.2], [0.6, 0.6, 0.6]] as [number[], number[]], sulci: new Uint8Array([1, 0, 0, 0, 0]) };
    const gray = () => [...out].filter((_, i) => i % 4 === 0);
    computeVertexColors(out, anatomy, values, map({}), [0, 4], 0.5, 0);
    expect(gray()).toEqual([255, 153, 153, 128, 191]);
    computeVertexColors(out, anatomy, values, map({}), [0, 4], 0.5, 1);
    expect(gray()).toEqual([51, 153, 153, 153, 153]);
    for (const limits of [[0, 0], [NaN, NaN], [0, Infinity]] as Limits[]) {
      computeVertexColors(out, anatomy, values, map({}), limits, 0, 0);
      expect(gray()).toEqual([51, 153, 153, 153, 153]);
    }
    computeVertexColors(out, anatomy, new Float32Array(5).fill(NaN), map({}), [0, 4], 0, 0);
    expect(gray()).toEqual([51, 153, 153, 153, 153]);
  });
});

describe('database explorer', () => {
  const answer: TreeAnswer = {
    revision: 1, context: 1, ids: ['r', 's', 'c', 'd1', 'd2', 'k', 'l'], parents: [-1, 0, 1, 2, 2, 2, 1],
    types: ['studydbsubj', 'studysubject', 'condition', 'data', 'data', 'link', 'condition'],
    names: ['P', 'S1', 'Stim', '<b>a</b>', 'b', 'MN', '(Common files)'], files: ['', '', '', 'a', 'b', 'k', ''],
    marked: [2, 3], bad: 4, lazy: [], selected: [], reveal: '', mode: 'StudiesSubj', protocols: 'P', iProtocols: 1, iProtocol: 1, isReadOnly: false,
  };
  const tree = buildTree(answer);
  const node = (id: string) => tree.nodes.get(id)!;
  test('rows', () => {
    expect(getRows(tree, new Set(['r'])).map((r) => r.node.id)).toEqual(['r', 's']);
    const rows = getRows(tree, new Set(['r', 's', 'c']));
    expect(rows.map((r) => r.node.id)).toEqual(['r', 's', 'c', 'd1', 'd2', 'k', 'l']);
    expect(rows[3]!.lines).toEqual([false, true]);
    expect(getAncestors(node('d1'))).toEqual(['c', 's', 'r']);
  });
  test('style', () => {
    expect(node('d2').isBad).toBe(true);
    expect(getNodeStyle(node('d1'))).toMatchObject({ text: '<b>a</b>', isGreen: true, isUnderlined: false });
    expect(getNodeStyle(node('c'))).toMatchObject({ isGreen: false, isUnderlined: true });
    expect(getNodeStyle(node('l'))).toMatchObject({ text: 'Common files', isItalic: true });
    expect(getNodeIcon(node('c'), true)).toBe('iconFolderOpen');
    expect(getNodeIcon({ ...node('d1'), type: 'timefreq', file: 'timefreq_connectn_1.mat' }, false)).toBe('iconConnectN');
  });
  test('selection of only one type', () => {
    expect(restrictSelection([node('d1'), node('d2')], node('d2'))).toHaveLength(2);
    expect(restrictSelection([node('d1'), node('k')], node('k'))).toEqual([node('k')]);
  });
});
