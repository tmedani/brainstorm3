// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Figure } from '../api/types';

/** Time window shared by all the figures. */
export interface TimeWindow {
  start: number;
  stop: number;
  step: number;
  count: number;
  /** Whole continuous file */
  fullStart: number;
  fullStop: number;
  isRaw: boolean;
}

export function getTimeStep(figure: Figure): number {
  return figure.nTime > 1 ? (figure.timeStop - figure.timeStart) / (figure.nTime - 1) : 0;
}

/** Time of the figures that are open. The figures that do not change with time are ignored. */
export function getTimeWindow(figures: Figure[]): TimeWindow | null {
  const moving = figures.filter((f) => !f.isStatic && f.nTime > 2);
  if (moving.length === 0) return null;
  const start = Math.min(...moving.map((f) => f.timeStart));
  const stop = Math.max(...moving.map((f) => f.timeStop));
  const step = Math.min(...moving.map(getTimeStep));
  return {
    start,
    stop,
    step,
    count: Math.round((stop - start) / step) + 1,
    fullStart: Math.min(...moving.map((f) => f.fullStart)),
    fullStop: Math.max(...moving.map((f) => f.fullStop)),
    isRaw: moving.some((f) => f.isRaw),
  };
}

/** Closest sample of the time window. */
export function snapTime(time: number, window: TimeWindow): number {
  const i = Math.round((time - window.start) / window.step);
  return window.start + Math.max(0, Math.min(window.count - 1, i)) * window.step;
}

/** Index of the closest sample of a figure. */
export function getSampleIndex(figure: Figure, time: number): number {
  const step = getTimeStep(figure);
  if (step === 0) return 0;
  return Math.max(0, Math.min(figure.nTime - 1, Math.round((time - figure.timeStart) / step)));
}

export interface TimeUnit {
  unit: 's' | 'ms';
  factor: number;
  precision: number;
}

/** Same rules as GetTimeUnit in panel_time.m */
export function getTimeUnit(window: TimeWindow): TimeUnit {
  const last = window.isRaw ? window.fullStop : window.stop;
  const unit = Math.abs(last) > 2 ? 's' : 'ms';
  const factor = unit === 'ms' ? 1000 : 1;
  // The step is computed from the limits of the file: remove the rounding errors
  const step = Number((window.step * factor).toPrecision(9));
  const precision = step < 1 ? Math.ceil(-Math.log10(step)) : step === 1 ? 0 : 1;
  return { unit, factor, precision };
}

/** Same rules as FormatValue in panel_time.m */
export function formatTime(time: number, { factor, precision }: TimeUnit): string {
  const text = (time * factor).toFixed(precision);
  return Number(text) === 0 ? text.replace('-', '') : text;
}

/** Round numbers for an axis. */
export function getTicks(min: number, max: number, maxCount: number): number[] {
  if (!(max > min) || maxCount < 1) return [];
  const raw = (max - min) / maxCount;
  const power = 10 ** Math.floor(Math.log10(raw));
  const step = power * ([1, 2, 5, 10].find((m) => m * power >= raw * 0.999999) ?? 10);
  const ticks: number[] = [];
  for (let i = Math.ceil(min / step - 1e-9); i * step <= max + step * 1e-9; i++) ticks.push(i * step);
  return ticks;
}

/** Number of digits needed by the ticks. */
export function formatTick(value: number, ticks: number[]): string {
  const step = ticks.length > 1 ? ticks[1]! - ticks[0]! : 1;
  const text = value.toFixed(Math.max(0, Math.min(10, Math.ceil(-Math.log10(step) - 1e-9))));
  return Number(text) === 0 ? text.replace('-', '') : text;
}
