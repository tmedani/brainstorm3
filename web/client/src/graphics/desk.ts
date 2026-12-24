// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Box } from './layout';

export interface Size {
  width: number;
  height: number;
}
/** move: title. The others: borders and corners (north, south, east, west) */
export type Handle = 'move' | 'n' | 's' | 'e' | 'w' | 'ne' | 'nw' | 'se' | 'sw';
export const HANDLES: Handle[] = ['n', 's', 'e', 'w', 'ne', 'nw', 'se', 'sw'];

const MIN: Size = { width: 180, height: 120 };
/** Part of the title that stays visible */
const TITLE: Size = { width: 80, height: 26 };
const NEW: Size = { width: 562, height: 450 };
const STEP = 28;

const clamp = (value: number, min: number, max: number) => Math.max(min, Math.min(max, value));

export const keepTitle = (box: Box, desk: Size): Box => ({
  ...box,
  x: clamp(box.x, TITLE.width - box.width, Math.max(0, desk.width - TITLE.width)),
  y: clamp(box.y, 0, Math.max(0, desk.height - TITLE.height)),
});

/** Completely in the page: smaller if needed */
function fit(box: Box, desk: Size): Box {
  const width = Math.min(box.width, desk.width);
  const height = Math.min(box.height, desk.height);
  return { x: clamp(box.x, 0, desk.width - width), y: clamp(box.y, 0, desk.height - height), width, height };
}

/** The mouse moved by (dx, dy) since the figure had the position "box". */
export function changeBox(box: Box, handle: Handle, dx: number, dy: number, desk: Size): Box {
  if (handle === 'move') return keepTitle({ ...box, x: box.x + dx, y: box.y + dy }, desk);
  let { x, y, width, height } = box;
  const isIn = (side: string) => handle.includes(side);
  if (isIn('e')) width = Math.max(MIN.width, width + dx);
  if (isIn('s')) height = Math.max(MIN.height, height + dy);
  if (isIn('w')) {
    width = Math.max(MIN.width, width - dx);
    x = box.x + box.width - width;
  }
  if (isIn('n')) {
    // The title stays in the page
    height = clamp(height - dy, MIN.height, box.y + box.height);
    y = box.y + box.height - height;
  }
  return { x, y, width, height };
}

/** Property "Position" of the figure: the first pixel is 1, from the left and from the bottom of the screen */
export const toMatlab = (box: Box, screen: number) => ({ left: Math.round(box.x) + 1, bottom: Math.round(screen - box.y - box.height) + 1 });

/** chrome: borders, title and toolbar, that are not in the size of MATLAB */
export function fromMatlab([left, bottom, width, height]: number[], chrome: Size, desk: Size, screen: number): Box {
  const outer = { width: width! + chrome.width, height: height! + chrome.height };
  return fit({ ...outer, x: left! - 1, y: screen - (bottom! - 1) - outer.height }, desk);
}

/** New figure when the user places the figures: like the windows of a desktop */
export function getNewBox(index: number, desk: Size): Box {
  const size = fit({ x: 0, y: 0, ...NEW }, desk);
  const n = Math.max(1, Math.floor(Math.min(desk.width - size.width, desk.height - size.height) / STEP) + 1);
  // Small page: at least another position, with a smaller figure
  if (n < 8) {
    const shift = (index % 8) * STEP;
    return fit({ ...size, x: shift, y: shift, width: Math.min(size.width, desk.width - 8 * STEP), height: Math.min(size.height, desk.height - 8 * STEP) }, desk);
  }
  return { ...size, x: (index % n) * STEP, y: (index % n) * STEP };
}
