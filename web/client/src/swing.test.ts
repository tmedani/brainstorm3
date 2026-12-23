// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test, vi } from 'vitest';

vi.mock('./api/connection', () => ({ call: vi.fn() }));

import { getKey, getModifiers } from './swing/components';
import { getRiverRows } from './swing/layout';
import { getSelection } from './swing/ListBox';

test('lines of the panels: rules of RiverLayout', () => {
  const rows = getRiverRows(['', 'tab hfill', 'br', 'tab hfill', 'p center', 'br right', 'br', 'br left vfill'].map((position, id) => ({ id, position })));
  expect(rows.map((r) => r.segments.map((s) => s.ids))).toEqual([[[0], [1]], [[2], [3]], [[4]], [[5]], [[6]], [[7]]]);
  expect(rows.map((r) => r.align)).toEqual(['left', 'left', 'center', 'right', 'right', 'left']);
  expect(rows[0]!.segments[1]!.isFill).toBe(true);
  expect([rows[2]!.isParagraph, rows[5]!.isFill]).toEqual([true, true]);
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

test('keyboard of Java', () => {
  const none = { shiftKey: false, ctrlKey: false, metaKey: false, altKey: false };
  expect(getKey({ ...none, key: 'Enter' })).toEqual({ keyCode: 10, character: '\n', modifiers: 0 });
  expect(getKey({ ...none, key: 'Delete' })).toMatchObject({ keyCode: 127 });
  expect(getKey({ ...none, key: 'a', ctrlKey: true })).toEqual({ keyCode: 65, character: 'a', modifiers: 2 });
  expect(getKey({ ...none, key: 'F2' })).toMatchObject({ keyCode: 113 });
  expect(getKey({ ...none, key: 'Shift' })).toBeNull();
  expect(getModifiers({ ...none, shiftKey: true, altKey: true })).toBe(9);
});
