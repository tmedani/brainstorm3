// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Links between the figures: same rules as the figures of the desktop (figure_timeseries.m, figure_3d.m, bst_figures.m).
// The page changes immediately, and MATLAB keeps the common state: selected channels, time, page.
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { Figure, LinkState } from '../api/types';
import { getTimeWindow } from '../figures/time';
import type { SurfaceScene } from '../figures/SurfaceScene';
import { toKey, setSignalOptions, setSurfaceOptions } from './figures';
import { run } from './messages';
import { getState, setState } from './store';
import { applyPage, applyTime } from './time';

/** 3D figures that are open. */
export const scenes = new Map<number, SurfaceScene>();

// ===== SELECTED CHANNELS =====
let nSent = 0;

export function selectChannels(names: string[]): void {
  const selectedChannels = names.map((n) => n.replaceAll(' ', '')).filter((n, i, all) => all.findIndex((m) => toKey(m) === toKey(n)) === i);
  if (selectedChannels.length === 0 && getState().selectedChannels.length === 0) return;
  setState({ selectedChannels });
  nSent++;
  call('channels.select', { names: selectedChannels }).catch(() => {}).finally(() => nSent--);
}

export function toggleChannel(name: string): void {
  const { selectedChannels } = getState();
  const others = selectedChannels.filter((n) => toKey(n) !== toKey(name));
  selectChannels(others.length < selectedChannels.length ? others : [...selectedChannels, name]);
}

/** Selected channels that are displayed in a figure. */
export function getSelected(channels: string[], selectedChannels: string[]): string[] {
  const selected = new Set(selectedChannels.map(toKey));
  return channels.filter((c) => selected.has(toKey(c)));
}

export async function viewChannels(id: number, names: string[]): Promise<void> {
  if (names.length === 0) return;
  setState({ selectedChannels: [] });
  await run(call('channels.view', { id, names }), 'View selected');
}

/** bad: the selected channels. only: all the others. good: no bad channel. */
export const flagChannels = (id: number, names: string[], mode: 'bad' | 'only' | 'good') =>
  run(call('channels.flag', { id, names, mode }), 'Bad channels');

// ===== STATE SENT BY MATLAB =====
export function applyLink({ channels, page, time }: LinkState): void {
  // Answer to an old selection: a new one is already on its way
  if (nSent === 0) {
    const names = toList(channels);
    if (names.join('|') !== getState().selectedChannels.join('|')) setState({ selectedChannels: names });
  }
  const [start, stop] = toList(page);
  if (start !== undefined && stop !== undefined) applyPage(start, stop);
  if (typeof time === 'number') applyTime(time);
}

// ===== TIME AXIS =====
/** All the recordings show the same part of the time. */
export function zoomTime(t1: number, t2: number): void {
  const window = getTimeWindow(getState().figures.filter((f) => f.kind === 'timeseries'));
  if (!window || t2 - t1 < 4 * window.step) return;
  const isAll = t1 <= window.start && t2 >= window.stop;
  setState({ timeZoom: isAll ? null : [Math.max(window.start, t1), Math.min(window.stop, t2)] });
}

export function zoomSelection(): void {
  const { timeSelection } = getState();
  if (!timeSelection) return;
  zoomTime(...timeSelection);
  setState({ timeSelection: null });
}

/** Initial view of all the recordings. */
export function resetView(): void {
  setState({ timeZoom: null });
  for (const f of getState().figures) if (f.kind === 'timeseries') setSignalOptions(f.id, { gain: 1 });
}

// ===== COPY THE VIEW =====
/** Same view for all the figures: "=" everything, "*" only the options of the surfaces. */
export function copyView(id: number, isCamera: boolean): void {
  const { figures, surfaceOptions, signalOptions } = getState();
  const source = figures.find((f) => f.id === id);
  if (!source) return;
  const others = figures.filter((f) => f.id !== id && f.kind === source.kind);
  if (source.kind === 'timeseries') {
    const { isColumn, isFlipY } = signalOptions[id]!;
    others.forEach((f) => setSignalOptions(f.id, { isColumn, isFlipY, ...(signalOptions[f.id]!.isColumn === isColumn ? {} : { gain: 1 }) }));
    return;
  }
  const camera = scenes.get(id)?.getCamera();
  const o = surfaceOptions[id]!;
  for (const f of others) {
    if (isCamera && camera) scenes.get(f.id)?.setCamera(camera);
    setSurfaceOptions(f.id, {
      alpha: o.alpha,
      dataAlpha: o.dataAlpha,
      ...(f.surfaceType === source.surfaceType ? { isSulci: o.isSulci, isEdges: o.isEdges, smooth: o.smooth, resect: o.resect, hemisphere: o.hemisphere } : {}),
      ...(isMap(f) && isMap(source) ? { threshold: o.threshold } : {}),
    });
  }
}

const isMap = (f: Figure) => f.dataMinMax?.length === 2;

// ===== OTHER FILES =====
export const viewRelated = (id: number, target: 'recordings' | 'results') =>
  run(call('figure.related', { id, target }), target === 'results' ? 'View sources' : 'View recordings');

const ACTIONS: Record<string, string> = { F1: 'Subject', F2: 'Condition', F3: 'Data' };
let isNavigating = false;

/** Next file, or previous file with Shift: all the figures of this file change. */
export async function navigate(id: number, key: string, isPrevious: boolean): Promise<void> {
  const action = ACTIONS[key];
  // The key is still pressed
  if (!action || isNavigating) return;
  isNavigating = true;
  await run(call('figure.navigate', { id, action: (isPrevious ? 'Previous' : 'Next') + action }), 'Database navigator');
  isNavigating = false;
}
