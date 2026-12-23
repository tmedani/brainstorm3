// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test, vi } from 'vitest';

vi.mock('./api/connection', () => ({ call: vi.fn() }));

import { getName } from './graphics/Controls';
import { getKey, getModifiers, type Component } from './swing/components';
import { getFieldNames } from './swing/field_names';
import { getRiverRows } from './swing/layout';
import { findText, getSelection } from './swing/ListBox';

test('lines of the panels: rules of RiverLayout', () => {
  const rows = getRiverRows(['', 'tab hfill', 'br', 'tab hfill', 'p center', 'br right', 'br', 'br left vfill'].map((position, id) => ({ id, position })));
  expect(rows.map((r) => r.segments.map((s) => s.ids))).toEqual([[[0], [1]], [[2], [3]], [[4]], [[5]], [[6]], [[7]]]);
  expect(rows.map((r) => r.align)).toEqual(['left', 'left', 'center', 'right', 'right', 'left']);
  expect(rows[0]!.segments[1]!.isFill).toBe(true);
  expect([rows[2]!.isParagraph, rows[5]!.isFill]).toEqual([true, true]);
});

test('names and units of the fields', () => {
  const get = (list: [string, string?][]) => getFieldNames(list.map((_, i) => i), (id) => ({ kind: list[id]![0], text: list[id]![1], children: [] }) as unknown as Component);
  expect(get([['JLabel', 'Low-pass:'], ['JTextField'], ['JLabel', 'Hz'], ['JLabel', 'Method: '], ['JComboBox']])).toEqual({
    fields: { 1: { name: 'Low-pass', unit: 2 }, 4: { name: 'Method' } }, labels: { 0: 1, 3: 4 },
  });
  // The text of a check box is its own label
  expect(get([['JCheckBox', 'High-pass:'], ['JTextField'], ['JLabel', 'Hz']])).toEqual({ fields: { 1: { name: 'High-pass', unit: 2 } }, labels: {} });
  // Same name for the two values of a range, and the unit for both
  expect(get([['JLabel', '<HTML>Time window:'], ['JTextField'], ['JLabel', ' - '], ['JTextField'], ['JLabel', '<HTML>ms'], ['JCheckBox', 'All file']])).toEqual({
    fields: { 1: { name: 'Time window (start)', unit: 4 }, 3: { name: 'Time window (end)', unit: 4 } }, labels: { 0: 1 },
  });
  expect(get([['JLabel', 'Files:'], ['JList']])).toEqual({ fields: { 1: { name: 'Files' } }, labels: {} });
  // Two labels, two fields; one label, two fields
  expect(get([['JLabel', 'X'], ['JLabel', 'Y'], ['JSpinner'], ['JSpinner']])).toEqual({ fields: { 2: { name: 'X' }, 3: { name: 'Y' } }, labels: { 0: 2, 1: 3 } });
  expect(get([['JLabel', 'Time window:'], ['JTextField'], ['JTextField'], ['JLabel', 'ms']])).toEqual({ fields: { 1: { name: 'Time window', unit: 3 }, 2: { name: 'Time window', unit: 3 } }, labels: { 0: 1 } });
  // Panel Record: the unit is after the last field, and the epoch has no unit
  expect(get([['JLabel', 'Epoch:'], ['JLabel', 'Start:'], ['JLabel', 'Duration:'], ['JSpinner'], ['JTextField'], ['JTextField'], ['JLabel', 's']]).fields).toEqual({
    3: { name: 'Epoch' }, 4: { name: 'Start', unit: 6 }, 5: { name: 'Duration', unit: 6 },
  });
});

test('names of the fields in a figure', () => {
  const box = (x: number, y: number) => ({ x, y, width: 40, height: 20 });
  const texts = [{ text: 'Sagittal:', box: box(0, 0) }, { text: 'Coronal:', box: box(0, 30) }, { text: '120', box: box(100, 0) }];
  expect(getName(texts, box(50, 2))).toBe('Sagittal');
  expect(getName(texts, box(50, 32))).toBe('Coronal');
  expect(getName(texts, box(50, 80))).toBeUndefined();
});

test('lists: click, Ctrl, Shift', () => {
  expect(getSelection([1, 2], 1, 4, false, false, true)).toEqual([4]);
  expect(getSelection([1], 1, 4, true, false, true)).toEqual([1, 4]);
  expect(getSelection([1, 4], 4, 4, true, false, true)).toEqual([1]);
  expect(getSelection([4], 4, 2, false, true, true)).toEqual([2, 3, 4]);
  expect(getSelection([7], 4, 2, true, true, true)).toEqual([2, 3, 4, 7]);
  // Only one item can be selected
  expect(getSelection([1], 1, 4, true, false, false)).toEqual([4]);
  expect(getSelection([1], 1, 4, false, true, false)).toEqual([4]);
});

test('lists: search with the first letters', () => {
  const texts = ['bankssts L', 'cuneus L', 'cuneus R', 'fusiform L', 'insula L'];
  expect(findText(texts, 'c', -1)).toBe(1);
  expect(findText(texts, 'c', 1)).toBe(2);
  expect(findText(texts, 'cc', 2)).toBe(1);
  expect(findText(texts, 'cu', 2)).toBe(2);
  expect(findText(texts, 'FU', 0)).toBe(3);
  expect(findText(texts, 'z', 0)).toBe(-1);
  expect(findText([], 'a', -1)).toBe(-1);
});

test('keyboard of Java', () => {
  const none = { shiftKey: false, ctrlKey: false, metaKey: false, altKey: false };
  expect(getKey({ ...none, key: 'Enter' })).toEqual({ keyCode: 10, character: '\n', modifiers: 0 });
  expect(getKey({ ...none, key: 'Delete' })).toMatchObject({ keyCode: 127 });
  expect(getKey({ ...none, key: 'a', ctrlKey: true })).toEqual({ keyCode: 65, character: 'a', modifiers: 2 });
  expect(getKey({ ...none, key: 'F2' })).toMatchObject({ keyCode: 113 });
  expect(getKey({ ...none, key: 'Shift' })).toBeNull();
  expect(getModifiers({ ...none, shiftKey: true, altKey: true })).toBe(9);
});
