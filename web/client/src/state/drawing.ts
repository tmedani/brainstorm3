// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useSyncExternalStore } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { DrawMessage, MenuItem } from '../api/types';
import { Graphics } from '../graphics/objects';
import { components } from '../swing/components';
import { arrange, refreshWeights } from './desk';
import { forgetInputs, sendInput, whenProcessed } from './input';
import { getState, setState } from './store';

/** Copy of the figures of MATLAB. */
export const graphics = new Graphics();

const versions = new Map<number, number>();
const listeners = new Map<number, Set<() => void>>();

/** Number that changes with the content of the figure */
export const getFigureVersion = (h: number): number => versions.get(h) ?? 0;
export const useFigureVersion = (h: number): number => useSyncExternalStore((listener) => {
  let set = listeners.get(h);
  if (!set) listeners.set(h, (set = new Set()));
  set.add(listener);
  return () => void set.delete(listener);
}, () => getFigureVersion(h));

function touch(figures: Iterable<number>): void {
  for (const h of figures) versions.set(h, (versions.get(h) ?? 0) + 1);
  for (const h of figures) listeners.get(h)?.forEach((listener) => listener());
}

/** Messages received before the end of the reading of the figures. Null: they are read already */
let waiting: DrawMessage[] | null = [];

export function receiveDrawing(message: DrawMessage): void {
  if (waiting) {
    waiting.push(message);
    return;
  }
  const changed = graphics.apply(message);
  if (!changed) return;
  applyPanels(message);
  updateFigures();
  touch(changed);
}

function applyPanels({ ui }: DrawMessage): void {
  if (!ui || Array.isArray(ui)) return;
  components.apply(ui);
  if (ui.roots) setState({ roots: ui.roots, windows: toList(ui.windows) });
}

function updateFigures(): void {
  const figures = graphics.figures.filter((h) => graphics.get(h)!.isVisible);
  const { figures: old, active, maximized, manager } = getState();
  const isSame = figures.length === old.length && figures.every((h, i) => h === old[i]);
  const current = figures.includes(graphics.current) ? graphics.current : null;
  if (isSame && active === current) return;
  // A new figure must be visible
  const isNew = figures.some((h) => !old.includes(h));
  const isFull = (maximized !== null || (manager === 'FullArea' && isNew)) && figures.length > 0;
  setState((s) => ({
    ...(isSame ? {} : arrange(s)), figures: isSame ? old : figures, active: current, front: [...s.front.filter((h) => figures.includes(h) && h !== current), ...(current === null ? [] : [current])],
    maximized: isFull ? (isNew || maximized === null || !figures.includes(maximized) ? (current ?? figures.at(-1)!) : maximized) : null,
  }));
  if (!isSame) void refreshWeights();
}

/** Everything: new page, or MATLAB started again. */
export async function readDrawings(): Promise<void> {
  const later: DrawMessage[] = [];
  waiting = later;
  try {
    const message = await call<DrawMessage>('draw.get');
    // MATLAB started again during this time: another reading is in progress
    if (waiting !== later) return;
    waiting = null;
    components.clear();
    graphics.load(message);
    applyPanels(message);
    updateFigures();
    touch(graphics.figures);
    later.forEach(receiveDrawing);
  } finally {
    if (waiting === later) waiting = null;
  }
}

export function forgetDrawings(): void {
  waiting = [];
  forgetInputs();
  graphics.clear();
  components.clear();
}

// ===== ACTIONS =====
export function sendFigureEvent(id: number, type: string, params: Record<string, unknown> = {}, key?: string): void {
  sendInput({ command: 'draw.event', params: { id, type, ...params }, key: key && `${key}-${id}` });
}

whenProcessed(({ command, params }, isRefused) => {
  // The view of the page is replaced by the one of MATLAB only when no movement is waiting
  // Text of a figure: the page displays the one of MATLAB after the answer
  if (command === 'draw.event' && (params.type === 'camera' || params.type === 'control')) touch([params.id as number]);
  if (command === 'panel.event' && isRefused) components.forget(params.id as number);
});

export const closeFigure = (h: number): void => sendFigureEvent(h, 'close');

export function toggleMaximized(h: number): void {
  setState((s) => ({ maximized: s.maximized === h ? null : h }));
}

// ===== POPUP MENUS =====
let pointer = { x: 0, y: 0, time: -Infinity };
/** Last position of the mouse: the menus are displayed there. */
export function watchPointer(): () => void {
  const update = (e: Event) => {
    if (e instanceof PointerEvent) pointer = { x: e.clientX, y: e.clientY, time: performance.now() };
    else pointer.time = performance.now();
  };
  const names = ['pointerdown', 'pointerup', 'keydown'];
  names.forEach((name) => addEventListener(name, update, true));
  return () => names.forEach((name) => removeEventListener(name, update, true));
}

export function openPopup(items: MenuItem[], component?: number): void {
  // Another page is open: the menu is only for the one that the user is using
  if (pointer.time === -Infinity || !document.hasFocus()) return;
  const box = component === undefined ? undefined : document.querySelector(`[data-ui="${component}"]`)?.getBoundingClientRect();
  setState({ popup: { items, place: box ? { x: box.left, y: box.bottom + 2 } : { x: pointer.x, y: pointer.y } } });
}
