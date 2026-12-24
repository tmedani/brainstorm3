// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { describe, expect, test } from 'vitest';
import { decodeAnswer, EventReader, toList, type MatlabArray } from './api/decode';
import type { TreeAnswer } from './api/types';
import { getFileName } from './dialogs/file_name';
import { parseLabel, plainLines, plainText } from './text/parse_label';
import { buildTree, canMove, getAncestors, getNodeIcon, getNodeStyle, getRows, restrictSelection } from './tree/model';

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
  test('events cut anywhere by the network', () => {
    const one = new Uint8Array(encode({ event: 'draw', bytes: 16, v: { binary: { type: 'double', size: [1, 2], offset: 0 } } }, new Float64Array([1.5, 2.5])));
    const two = new Uint8Array(encode({ event: 'ping' }, new Uint8Array(0)));
    const all = new Uint8Array([...one, ...two, ...one]);
    for (const size of [1, 3, 7, 50, all.length]) {
      const events: { event: string; v?: MatlabArray }[] = [];
      const reader = new EventReader((event) => events.push(event as (typeof events)[number]));
      for (let i = 0; i < all.length; i += size) reader.push(all.slice(i, i + size));
      expect(events.map((e) => e.event)).toEqual(['draw', 'ping', 'draw']);
      expect([...events[2]!.v!.values]).toEqual([1.5, 2.5]);
    }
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
    expect(plainLines('<HTML><B>Create</B>:<BR><BLOCKQUOTE> - One<BR> - Two</BLOCKQUOTE><B>Add</B>')).toBe('Create:\n - One\n - Two\nAdd');
  });
  test('exponents', () => {
    expect(parseLabel('<HTML>U<SUP>2</SUP>/Hz')[0]).toEqual([{ text: 'U' }, { text: '2', shift: 'super' }, { text: '/Hz' }]);
    expect(plainText('Volume (cm<SUP>3</SUP>)')).toBe('Volume (cm^3)');
  });
  test('colors cannot contain anything else', () => {
    expect(parseLabel('<FONT color="red;background:url(x)">a</FONT>')[0]![0]!.color).toBe('red');
    // Numbers that are not characters: only text
    expect(plainText('&#233;&#xE9;&#XE9; &#1114112;&#55296;&#0;&#99999999999999999999;&#x110000;&#xD800;')).toBe('ééé &#1114112;&#55296;&#0;&#99999999999999999999;&#x110000;&#xD800;');
  });
});

describe('database explorer', () => {
  test('files moved with the mouse: only to another folder', () => {
    const { nodes } = buildTree({
      revision: 1, context: 1, ids: ['r', 's', 'c1', 'c2', 'd', 'g', 'e', 'k', 'l'], parents: [-1, 0, 1, 1, 2, 2, 5, 2, 2],
      types: ['studydbsubj', 'studysubject', 'condition', 'condition', 'data', 'datalist', 'data', 'channel', 'link'],
      names: ['P', 'S', 'A', 'B', 'x', 'trials', 'y', 'ch', 'MN'], files: ['', '', '', '', 'a', '', 'b', 'c', 'k'], marked: [], bad: [], lazy: [],
    } as unknown as TreeAnswer);
    const is = (sources: string, target: string) => canMove([...sources].map((id) => nodes.get(id)!), nodes.get(target)!);
    expect(['d', 'g', 'e', 'k'].map((id) => is(id, 'c2')), 'to another folder').toEqual([true, true, true, true]);
    expect(['d', 'g', 'e'].map((id) => is(id, 'c1')), 'same folder').toEqual([false, false, false]);
    expect([is('l', 'c1'), is('l', 'd'), is('d', 'k'), is('d', 'r'), canMove([], nodes.get('c2')!)]).toEqual([false, false, false, false, false]);
  });
  const answer: TreeAnswer = {
    revision: 1, context: 1, ids: ['r', 's', 'c', 'd1', 'd2', 'k', 'l'], parents: [-1, 0, 1, 2, 2, 2, 1],
    types: ['studydbsubj', 'studysubject', 'condition', 'data', 'data', 'link', 'condition'],
    names: ['P', 'S1', 'Stim', '<b>a</b>', 'b', 'MN', '(Common files)'], files: ['', '', '', 'a', 'b', 'k', ''],
    marked: [2, 3], bad: 4, lazy: [], selected: [], reveal: '', mode: 'StudiesSubj', protocols: 'P', iProtocols: 1, iProtocol: 1, isReadOnly: false,
    expand: '', searches: [], iSearch: 0,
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

describe('save window', () => {
  test('the name of the file follows the format, same as in java_getfile.m', () => {
    expect(getFileName('run.mrk', '.vmrk', 'BRAINAMP')).toBe('run.vmrk');
    expect(getFileName('run.mrk', '_events', 'BST')).toBe('events_run.mat');
    expect(getFileName('events_run.mat', '_events', 'BST')).toBe('events_run.mat');
    expect(getFileName('run.mrk', '_events.tsv', 'BIDS')).toBe('run_events.tsv');
    expect(getFileName('a.b.nii', '.mri', 'CTF')).toBe('a.b.mri');
    expect(getFileName('run.mrk', 'timestamps.npy', 'OEBIN')).toBe('timestamps.npy');
    expect(getFileName('run.mrk', '.folder', 'X')).toBe('run.mrk');
    expect(getFileName('', '.mri', 'CTF')).toBe('');
  });
});
