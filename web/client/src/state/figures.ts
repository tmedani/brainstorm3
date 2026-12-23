// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call } from '../api/connection';
import type { Colormap, Figure, SurfaceAnswer } from '../api/types';
import { getTimeWindow } from '../figures/time';
import { run } from './messages';
import { getState, setState, type Amplitude, type SignalOptions, type SurfaceOptions } from './store';
import { resetTime } from './time';

// ===== FIGURES =====
function getSurfaceOptions(figure: Figure): SurfaceOptions {
  return {
    alpha: figure.surfAlpha ?? 0,
    smooth: figure.smooth ?? 0,
    isSulci: figure.showSulci ?? false,
    isEdges: false,
    threshold: figure.dataThreshold ?? 0.5,
    dataAlpha: figure.dataAlpha ?? 0,
    resect: [0, 0, 0],
    hemisphere: 'none',
    // Options kept by MATLAB: the page was loaded again
    ...(figure.view as Partial<SurfaceOptions>),
  };
}

function getSignalOptions(figure: Figure): SignalOptions {
  const { info } = getState();
  return { isColumn: info?.displayMode === 'column', isFlipY: info?.isFlipY ?? false, gain: 1, ...(figure.view as Partial<SignalOptions>) };
}

/** New figure, or new content of a figure. The time is the one of Brainstorm. isFront: this figure becomes the active one. */
export function addFigure(figure: Figure, time: unknown, isFront = true): void {
  const { figures, surfaceOptions, signalOptions, maximized } = getState();
  const hadTime = getTimeWindow(figures) !== null;
  const isOpen = figures.some((f) => f.id === figure.id);
  const next = isOpen ? figures.map((f) => (f.id === figure.id ? figure : f)) : [...figures, figure];
  setState({
    figures: next,
    ...(isFront ? { active: figure.id, maximized: maximized === null ? null : figure.id, tab: figure.kind === 'surface' ? 'surface' : 'record' } : {}),
    surfaceOptions: figure.kind === 'surface' && !isOpen ? { ...surfaceOptions, [figure.id]: getSurfaceOptions(figure) } : surfaceOptions,
    signalOptions: figure.kind === 'timeseries' && !isOpen ? { ...signalOptions, [figure.id]: getSignalOptions(figure) } : signalOptions,
  });
  const window = getTimeWindow(next);
  if (!hadTime && window) {
    setState({ timeSelection: null, timeZoom: null });
    // 0 if there is a baseline, or the first sample
    resetTime(typeof time === 'number' ? time : window.start < 0 && window.stop > 0 ? 0 : window.start, window);
  }
}

function without<T>(values: Record<number, T>, id: number): Record<number, T> {
  const { [id]: removed, ...others } = values;
  return others;
}

/** The figure does not exist anymore in MATLAB. */
export function removeFigure(id: number): void {
  setState((s) => {
    const figures = s.figures.filter((f) => f.id !== id);
    return {
      figures,
      active: s.active === id ? (figures.at(-1)?.id ?? null) : s.active,
      maximized: s.maximized === id ? null : s.maximized,
      overview: s.overview?.figureId === id ? null : s.overview,
      surfaceOptions: without(s.surfaceOptions, id),
      signalOptions: without(s.signalOptions, id),
      amplitudes: without(s.amplitudes, id),
    };
  });
}

export function closeFigure(id: number): void {
  removeFigure(id);
  void call('figure.close', { id }).catch(() => {});
}

/** New values of a figure (units, number of samples). */
export function updateFigure(figure: Figure): void {
  setState((s) => ({ figures: s.figures.map((f) => (f.id === figure.id ? { ...f, ...figure } : f)) }));
}

export const unloadAll = () => run(call('memory.unload'), 'Close all figures');

// ===== OPTIONS =====
const timers = new Map<number, number>();

/** The options are saved by Brainstorm when they do not change anymore. */
function saveOptions(id: number): void {
  clearTimeout(timers.get(id));
  timers.set(id, window.setTimeout(() => {
    timers.delete(id);
    const { figures, surfaceOptions, signalOptions } = getState();
    if (!figures.some((f) => f.id === id)) return;
    void call('figure.options', { id, options: surfaceOptions[id] ?? signalOptions[id] }).catch(() => {});
  }, 500));
}

export function setSurfaceOptions(id: number, options: Partial<SurfaceOptions>): void {
  setState((s) => ({ surfaceOptions: { ...s.surfaceOptions, [id]: { ...s.surfaceOptions[id]!, ...options } } }));
  saveOptions(id);
}

export function setSignalOptions(id: number, options: Partial<SignalOptions>): void {
  setState((s) => {
    const next = { ...s.signalOptions[id]!, ...options };
    return {
      signalOptions: { ...s.signalOptions, [id]: next },
      // Default values of the next figures
      info: s.info && { ...s.info, displayMode: next.isColumn ? 'column' : 'butterfly', isFlipY: next.isFlipY },
    };
  });
  saveOptions(id);
}

export function setAmplitude({ id, modality, units }: Figure, max: number): void {
  setState((s) => ({ amplitudes: { ...s.amplitudes, [id]: { modality, units, max } } }));
}

/** Highest value of the figures that have the same type of sensors and the same units. */
export function getUniformMax(amplitudes: Record<number, Amplitude>, { modality, units }: Figure): number {
  return Math.max(0, ...Object.values(amplitudes).filter((a) => a.modality === modality && a.units === units).map((a) => a.max));
}

export function setUniform(isUniform: boolean): void {
  setState({ isUniform });
  void call('figure.uniform', { isUniform }).catch(() => {});
}

// ===== SURFACES AND COLORMAPS =====
const surfaces = new Map<string, Promise<SurfaceAnswer>>();
const colormaps = new Map<string, Promise<Colormap>>();

function getOnce<T>(cache: Map<string, Promise<T>>, name: string, load: () => Promise<T>): Promise<T> {
  let promise = cache.get(name);
  if (!promise) {
    promise = load();
    cache.set(name, promise);
    promise.catch(() => cache.delete(name));
  }
  return promise;
}

/** Two protocols can have surfaces with the same name. */
export const getSurface = (file: string, context?: number) =>
  getOnce(surfaces, `${context}|${file}`, () => call<SurfaceAnswer>('surface.get', { file }, context));
export const getColormap = (type: string) => getOnce(colormaps, type, () => call<Colormap>('colormap.get', { type }));

export function forgetColormaps(): void {
  colormaps.clear();
  setState((s) => ({ colormapRevision: s.colormapRevision + 1 }));
}

/** Files modified, or other session. The open figures keep their surface. */
export function forgetFiles(): void {
  surfaces.clear();
  colormaps.clear();
}

/** To compare two names: the spaces and the upper case letters are ignored, as in Brainstorm. */
export const toKey = (name: string) => name.replaceAll(' ', '').toLowerCase();
