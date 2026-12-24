// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { readDragText, toDragText } from './tree/model';
import { changeBox, fromMatlab, getNewBox, keepTitle, toMatlab } from './graphics/desk';

const desk = { width: 1000, height: 600 };
const box = { x: 100, y: 100, width: 400, height: 300 };

test('a figure is moved, its title stays in the page', () => {
  expect(changeBox(box, 'move', 50, -20, desk)).toEqual({ ...box, x: 150, y: 80 });
  expect(changeBox(box, 'move', -5000, -5000, desk)).toEqual({ ...box, x: -320, y: 0 });
  expect(changeBox(box, 'move', 5000, 5000, desk)).toEqual({ ...box, x: 920, y: 574 });
  // The page becomes smaller
  expect(keepTitle({ ...box, x: 900, y: 500 }, { width: 500, height: 300 })).toEqual({ ...box, x: 420, y: 274 });
});

test('size of a figure: the opposite side does not move', () => {
  expect(changeBox(box, 'se', 50, 40, desk)).toEqual({ x: 100, y: 100, width: 450, height: 340 });
  expect(changeBox(box, 'nw', 50, 40, desk)).toEqual({ x: 150, y: 140, width: 350, height: 260 });
  expect(changeBox(box, 'w', 5000, 40, desk)).toEqual({ x: 320, y: 100, width: 180, height: 300 });
  expect(changeBox(box, 'n', 0, -5000, desk)).toEqual({ x: 100, y: 0, width: 400, height: 400 });
  expect(changeBox(box, 's', 0, -5000, desk)).toEqual({ x: 100, y: 100, width: 400, height: 120 });
});

test('position of MATLAB: from the bottom, without the title', () => {
  const chrome = { width: 2, height: 29 };
  expect(toMatlab(box, 1080)).toEqual({ left: 101, bottom: 681 });
  expect(fromMatlab([101, 681, 398, 271], chrome, desk, 1080)).toEqual(box);
  // Setup saved on a larger screen
  const other = fromMatlab([1500, 900, 1400, 800], chrome, desk, 1080);
  expect(other.x >= 0 && other.y >= 0 && other.x + other.width <= 1000 && other.y + other.height <= 600).toBe(true);
});

test('new figures: visible, not exactly on the others', () => {
  const boxes = Array.from({ length: 30 }, (_, i) => getNewBox(i, desk));
  expect(new Set(boxes.slice(0, 8).map((b) => `${b.x} ${b.y}`)).size).toBe(8);
  for (const b of boxes) expect(b.x >= 0 && b.y >= 0 && b.x + b.width <= 1000 && b.y + b.height <= 600).toBe(true);
});

test('files dragged from another page are refused', () => {
  expect(readDragText(toDragText(['3', '5']))).toEqual(['3', '5']);
  for (const text of ['', '["3","5"]', '{"page":"0.other","ids":["3"]}', 'null']) expect(readDragText(text)).toBe(null);
});
