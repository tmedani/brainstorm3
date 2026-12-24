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
export function fromMatlab([left, bottom, width, height]: number[], chrome: Size, screen: number): Box {
  const outer = { width: width! + chrome.width, height: height! + chrome.height };
  return { ...outer, x: left! - 1, y: screen - (bottom! - 1) - outer.height };
}

/** Figures of a larger screen, or of several ones: all visible in the page, at the same place compared to the others */
export function fitAll(boxes: Record<number, Box>, desk: Size): Record<number, Box> {
  const list = Object.values(boxes);
  const getChange = (starts: number[], ends: number[], total: number) => {
    const [first, last] = [Math.min(...starts), Math.max(...ends)];
    const scale = Math.min(1, total / (last - first));
    return { scale, shift: scale < 1 ? -first * scale : clamp(first, 0, total - (last - first)) - first };
  };
  const h = getChange(list.map((b) => b.x), list.map((b) => b.x + b.width), desk.width);
  const v = getChange(list.map((b) => b.y), list.map((b) => b.y + b.height), desk.height);
  const used = new Set<string>();
  return Object.fromEntries(Object.entries(boxes).map(([id, b]) => {
    const box = { x: Math.round(b.x * h.scale + h.shift), y: Math.round(b.y * v.scale + v.shift), width: Math.round(b.width * h.scale), height: Math.round(b.height * v.scale) };
    // One exactly over another: the user would not see that there are two
    for (let i = 0; i < 20 && used.has(`${box.x} ${box.y}`); i++) {
      box.x += STEP;
      box.y += STEP;
    }
    used.add(`${box.x} ${box.y}`);
    return [id, keepTitle(box, desk)];
  }));
}

/** New figure when the user places the figures: like the windows of a desktop */
export function getNewBox(index: number, desk: Size): Box {
  const size = fit({ x: 0, y: 0, ...NEW }, desk);
  const n = Math.max(1, Math.floor(Math.min(desk.width - size.width, desk.height - size.height) / STEP) + 1);
  // Small page: at least another position, with a smaller figure
  if (n < 8) {
    const shift = (index % 8) * STEP;
    const reduce = (value: number, total: number, min: number) => Math.max(Math.min(value, min), Math.min(value, total - 8 * STEP));
    return fit({ x: shift, y: shift, width: reduce(size.width, desk.width, MIN.width), height: reduce(size.height, desk.height, MIN.height) }, desk);
  }
  return { ...size, x: (index % n) * STEP, y: (index % n) * STEP };
}
