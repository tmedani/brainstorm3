// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Places of the figures. Same choices as in the desktop version: tiled, weighted, full area, or placed by the user.
// The choice and the saved setups are in the preferences of Brainstorm, see web/graphics/gui_layout.m
import type { PointerEvent as ReactPointerEvent } from 'react';
import { call } from '../api/connection';
import type { LayoutAnswer } from '../api/types';
import { changeBox, fitAll, fromMatlab, toMatlab, type Handle, type Size } from '../graphics/desk';
import type { Box } from '../graphics/layout';
import { sendFigureEvent } from './drawing';
import { getState, setState, type State } from './store';

export type Places = Record<number, Box>;

/** Part of the page for the figures. Written by FigureDesk.tsx */
export const desk: Size & { element: HTMLElement | null; screen: number } = { width: 1000, height: 700, element: null, screen: 1080 };

export const isPlacedByUser = (manager: string): boolean => !['TileWindows', 'WeightWindows', 'FullArea'].includes(manager);

const getElement = (h: number) => desk.element?.querySelector<HTMLElement>(`[data-figure="${h}"]`) ?? null;

/** Where the figures are now: they do not move when the user starts to place them. */
function readPlaces(): Places {
  const places: Places = { ...getState().places };
  // One figure covered the others: they appear as separate windows, see getNewBox
  if (getState().maximized !== null) return places;
  for (const h of getState().figures) {
    const element = getElement(h);
    if (element && !element.hidden) places[h] = { x: element.offsetLeft, y: element.offsetTop, width: element.offsetWidth, height: element.offsetHeight };
  }
  return places;
}

/** Borders, title and toolbar */
function getChrome(h: number): Size {
  const element = getElement(h);
  const content = element?.querySelector<HTMLElement>('.figure-content');
  if (!element || !content || element.hidden) return { width: 2, height: 29 };
  return { width: element.offsetWidth - content.clientWidth, height: element.offsetHeight - content.clientHeight };
}

const toPlaces = (rows: number[][], convert: (h: number, box: number[]) => Box): Places =>
  Object.fromEntries(rows.map(([h, ...box]) => [h!, convert(h!, box)]));

/** The page opens. Figures that nobody placed have the same position in MATLAB: they are placed like new ones. */
function readStart(places: Places): Places {
  const all = Object.values(places).map((b) => `${b.x} ${b.y}`);
  return Object.fromEntries(Object.entries(places).filter(([, b]) => all.filter((s) => s === `${b.x} ${b.y}`).length === 1));
}

/** Selected in the menu, or read when the page opens */
export function applyLayout({ manager, isSetup, screen, boxes, weights }: LayoutAnswer, isStart = false): void {
  desk.screen = screen;
  const { active, figures } = getState();
  if (isPlacedByUser(manager)) {
    const read = () => toPlaces(boxes, (h, box) => fromMatlab(box, getChrome(h), desk.screen));
    const places = isSetup ? fitAll(read(), desk) : isStart ? readStart(read()) : readPlaces();
    setState({ manager, places, weights: null, maximized: null });
    // Also after a setup: MATLAB can have received other places while it was loading
    if (!isStart) sendPlaces();
    return;
  }
  setState({
    manager, places: null, maximized: manager === 'FullArea' ? (active ?? figures.at(-1) ?? null) : null,
    weights: manager === 'WeightWindows' && weights.length > 0 ? toPlaces(weights, (_, [x, y, width, height]) => ({ x: x!, y: y!, width: width!, height: height! })) : null,
  });
}

/** The weights depend on the recordings: computed by MATLAB */
export async function refreshWeights(): Promise<void> {
  if (getState().manager !== 'WeightWindows' || getState().figures.length === 0) return;
  const answer = await call<LayoutAnswer>('layout.get', { width: desk.width, height: desk.height }).catch(() => null);
  if (answer?.manager === 'WeightWindows' && getState().manager === 'WeightWindows' && getState().places === null) applyLayout(answer);
}

/** The figures changed: like on the desktop, they are arranged again, except if the user places them. */
export function arrange(state: State): Partial<State> {
  return isPlacedByUser(state.manager) ? {} : { places: null };
}

export const showAllFigures = (): void => setState((s) => ({ maximized: null, places: isPlacedByUser(s.manager) ? s.places : null }));

export function toFront(h: number): void {
  if (getState().front.at(-1) !== h) setState((s) => ({ front: [...s.front.filter((other) => other !== h), h] }));
}

function sendPlaces(): void {
  const { places, figures } = getState();
  for (const h of figures) if (places?.[h]) sendFigureEvent(h, 'place', toMatlab(places[h], desk.screen), 'place');
}

/** Mouse on the title or on a border of a figure */
export function startChange(e: ReactPointerEvent<HTMLElement>, h: number, handle: Handle): void {
  if (e.button !== 0 || (e.target as Element).closest('button') || getState().maximized !== null) return;
  toFront(h);
  const element = e.currentTarget;
  const { pointerId, clientX, clientY } = e;
  let box: Box | null = null;
  const move = (ev: PointerEvent) => {
    if (ev.pointerId !== pointerId) return;
    const [dx, dy] = [ev.clientX - clientX, ev.clientY - clientY];
    if (!box) {
      // Not a movement: maybe a double click
      if (Math.hypot(dx, dy) < 4) return;
      const places = readPlaces();
      box = places[h] ?? null;
      if (!box) return;
      setState({ places });
    }
    // Another figure was opened or closed: all of them were arranged again
    if (getState().places === null || !getState().figures.includes(h)) {
      box = null;
      end();
      return;
    }
    const next = changeBox(box, handle, dx, dy, desk);
    setState((s) => ({ places: { ...s.places, [h]: next } }));
  };
  const end = () => {
    for (const [type, listener] of listeners) element.removeEventListener(type, listener as EventListener);
  };
  const stop = (ev: PointerEvent) => {
    if (ev.pointerId !== pointerId) return;
    end();
    if (box && getState().places !== null) sendPlaces();
  };
  const listeners = [['pointermove', move], ['pointerup', stop], ['pointercancel', stop], ['lostpointercapture', stop]] as const;
  // Before the capture, a fast mouse can leave a thin border
  element.setPointerCapture(pointerId);
  for (const [type, listener] of listeners) element.addEventListener(type, listener as EventListener);
}
