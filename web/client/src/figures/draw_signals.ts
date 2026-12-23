// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { SignalOptions } from '../state/store';
import { getFieldPower, getLimits, reduceSignal } from './reduce';
import { formatTick, getTicks } from './time';

/** Recordings of one figure, ready to draw. */
export interface Signals {
  channels: string[];
  values: Float32Array;
  nTime: number;
  timeStart: number;
  timeStop: number;
  units: string;
  power: Float32Array | null;
  powerMax: number;
  limits: [number, number];
}

export function makeSignals(
  channels: string[], values: Float32Array, nTime: number, timeStart: number, timeStop: number, units: string, isPower: boolean,
): Signals {
  const power = isPower ? getFieldPower(values, channels.length) : null;
  return {
    channels, values, nTime, timeStart, timeStop, units, power,
    powerMax: power ? getLimits(power)[1] : 0,
    limits: getLimits(values),
  };
}

export const getMaxAbs = (s: Signals): number => Math.max(...s.limits.map(Math.abs));

/** Position of the axes in the figure, in pixels. */
export interface Axes {
  left: number;
  top: number;
  width: number;
  height: number;
  /** Time at the left and at the right */
  t1: number;
  t2: number;
  /** Position of a value of one channel */
  getY: (value: number, channel: number) => number;
}

export interface PlotColors {
  background: string;
  axis: string;
  text: string;
  grid: string;
  line: string;
  selected: string;
  power: string;
}

const FONT = '12px "Source Sans 3 Variable", sans-serif';

export function getAxes(s: Signals, options: SignalOptions, zoom: [number, number] | null, width: number, height: number, maxAbs: number): Axes {
  const left = options.isColumn ? 64 : 58;
  const top = 26;
  const w = Math.max(10, width - left - 40);
  const h = Math.max(10, height - top - 38);
  const [t1, t2] = zoom ?? [s.timeStart, s.timeStop];
  const sign = options.isFlipY ? -1 : 1;
  let getY: Axes['getY'];
  if (options.isColumn) {
    // One line for each channel, the first one at the top
    const space = h / s.channels.length;
    const scale = (space / (maxAbs || 1)) * options.gain * sign;
    getY = (v, i) => top + (i + 0.5) * space - v * scale;
  } else {
    // Same limits as figure_timeseries.m
    const isPositive = s.limits[0] >= 0;
    const max = (1.05 * (maxAbs || 1)) / options.gain;
    const [yMin, yMax] = isPositive ? [0, max] : [-max, max];
    getY = options.isFlipY
      ? (v) => top + (h * (v - yMin)) / (yMax - yMin)
      : (v) => top + (h * (yMax - v)) / (yMax - yMin);
  }
  return { left, top, width: w, height: h, t1, t2, getY };
}

export function drawSignals(
  ctx: CanvasRenderingContext2D, s: Signals, options: SignalOptions, axes: Axes, colors: PlotColors, selected: ReadonlySet<number>,
  isZeroLine: boolean, size: [number, number], xOffset = 0,
): void {
  const { left, top, width, height, t1, t2, getY } = axes;
  const nRows = s.channels.length;
  ctx.clearRect(0, 0, ...size);
  ctx.fillStyle = colors.background;
  ctx.fillRect(left, top, width, height);
  ctx.font = FONT;
  ctx.lineWidth = 1;
  const getX = (t: number) => left + ((t - t1) / (t2 - t1)) * width;

  // ===== TIME AXIS =====
  const ticks = getTicks(t1, t2, Math.max(2, Math.floor(width / 90)));
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  ctx.strokeStyle = colors.grid;
  ctx.fillStyle = colors.text;
  ctx.beginPath();
  for (const t of ticks) {
    const x = Math.round(getX(t)) + 0.5;
    ctx.moveTo(x, top);
    ctx.lineTo(x, top + height);
    ctx.fillText(formatTick(t + xOffset, ticks), x, top + height + 6);
  }
  ctx.stroke();
  ctx.fillText('Time (s)', left + width / 2, top + height + 21);

  // ===== AMPLITUDE AXIS =====
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  if (options.isColumn) {
    const space = height / nRows;
    const step = Math.max(1, Math.ceil(12 / space));
    for (let i = 0; i < nRows; i += step) {
      ctx.fillStyle = selected.has(i) ? colors.selected : colors.text;
      ctx.fillText(s.channels[i]!, left - 7, top + (i + 0.5) * space, left - 10);
    }
  } else {
    const getValue = (y: number) => {
      const y0 = getY(0, 0);
      return (y - y0) / (getY(1, 0) - y0);
    };
    const [a, b] = [getValue(top), getValue(top + height)];
    const values = getTicks(Math.min(a, b), Math.max(a, b), Math.max(2, Math.floor(height / 50)));
    ctx.beginPath();
    for (const v of values) {
      const y = Math.round(getY(v, 0)) + 0.5;
      ctx.moveTo(left, y);
      ctx.lineTo(left + width, y);
      ctx.fillText(formatTick(v, values), left - 7, y);
    }
    ctx.stroke();
    ctx.save();
    ctx.translate(13, top + height / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center';
    ctx.fillText(`Amplitude (${s.units || 'No units'})`, 0, 0);
    ctx.restore();
  }

  // ===== SIGNALS =====
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, top, width, height);
  ctx.clip();
  // Beginning of the trial
  if (isZeroLine && t1 < 0 && t2 > 0) {
    ctx.strokeStyle = colors.axis;
    ctx.setLineDash([6, 4]);
    ctx.beginPath();
    ctx.moveTo(Math.round(getX(0)) + 0.5, top);
    ctx.lineTo(Math.round(getX(0)) + 0.5, top + height);
    ctx.stroke();
    ctx.setLineDash([]);
  }
  const step = s.nTime > 1 ? (s.timeStop - s.timeStart) / (s.nTime - 1) : 1;
  const first = Math.max(0, Math.floor((t1 - s.timeStart) / step));
  const last = Math.min(s.nTime - 1, Math.ceil((t2 - s.timeStart) / step));
  const points = new Uint32Array(Math.max(2 * Math.ceil(width) + 2, 4));
  const drawRow = (values: Float32Array, n: number, row: number, y: (v: number) => number) => {
    const count = reduceSignal(values, n, row, first, last, Math.ceil(width), points);
    let isDown = false;
    ctx.beginPath();
    for (let k = 0; k < count; k++) {
      const i = points[k]!;
      const v = values[i * n + row]!;
      if (v !== v) {
        isDown = false;
        continue;
      }
      const x = getX(s.timeStart + i * step);
      if (isDown) ctx.lineTo(x, y(v));
      else ctx.moveTo(x, y(v));
      isDown = true;
    }
    ctx.stroke();
  };
  ctx.lineJoin = 'round';
  ctx.strokeStyle = colors.line;
  ctx.globalAlpha = selected.size > 0 ? 0.35 : 1;
  for (let row = 0; row < nRows; row++) if (!selected.has(row)) drawRow(s.values, nRows, row, (v) => getY(v, row));
  ctx.globalAlpha = 1;
  ctx.strokeStyle = colors.selected;
  ctx.lineWidth = 1.8;
  for (const row of selected) drawRow(s.values, nRows, row, (v) => getY(v, row));
  // Global field power: at the bottom, 8 % of the height
  if (s.power && !options.isColumn) {
    const max = s.powerMax || 1;
    ctx.strokeStyle = colors.power;
    ctx.lineWidth = 1.3;
    drawRow(s.power, 1, 0, (v) => top + height - 6 - (v / max) * 0.08 * height);
  }
  ctx.restore();
  ctx.lineWidth = 1;
  ctx.strokeStyle = colors.axis;
  ctx.strokeRect(left + 0.5, top + 0.5, width - 1, height - 1);
}

/** Channel under the mouse: the closest line, at less than 5 pixels. */
export function findChannel(s: Signals, axes: Axes, x: number, y: number): number | null {
  const { left, width, t1, t2, getY } = axes;
  const step = s.nTime > 1 ? (s.timeStop - s.timeStart) / (s.nTime - 1) : 1;
  const time = t1 + ((x - left) / width) * (t2 - t1);
  const position = Math.max(0, Math.min(s.nTime - 1.000001, (time - s.timeStart) / step));
  const i = Math.floor(position);
  const ratio = position - i;
  const nRows = s.channels.length;
  // In pixels, the distance to the segment and not only to its height
  const dx = (step / (t2 - t1)) * width;
  let best: number | null = null;
  let min = 5;
  for (let row = 0; row < nRows; row++) {
    const y1 = getY(s.values[i * nRows + row]!, row);
    const y2 = s.nTime > 1 ? getY(s.values[(i + 1) * nRows + row]!, row) : y1;
    const distance = (Math.abs(y1 + ratio * (y2 - y1) - y) * dx) / Math.hypot(dx, y2 - y1);
    if (distance < min) {
      min = distance;
      best = row;
    }
  }
  return best;
}
