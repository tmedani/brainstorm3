// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MatlabArray } from '../api/decode';
import type { GraphicObject, Graphics } from './objects';

const byte = (v: number) => Math.max(0, Math.min(255, Math.round(255 * v)));

/** Color of MATLAB (0 to 1) for the browser */
export function css(rgb: ArrayLike<number>, alpha = 1): string {
  const color = `${byte(rgb[0]!)} ${byte(rgb[1]!)} ${byte(rgb[2]!)}`;
  return alpha < 1 ? `rgb(${color} / ${alpha})` : `rgb(${color})`;
}

/** Colors 0 to 255: one RGB after the other */
export interface Colormap {
  size: number;
  colors: Uint8Array;
}

const maps = new WeakMap<object, Colormap>();
let parula: Colormap | null = null;

function toColormap(table: MatlabArray): Colormap {
  let map = maps.get(table);
  if (!map) {
    const n = table.rows;
    const colors = new Uint8Array(3 * n);
    for (let i = 0; i < n; i++) for (let k = 0; k < 3; k++) colors[3 * i + k] = byte(table.values[k * n + i]!);
    map = { size: n, colors };
    maps.set(table, map);
  }
  return map;
}

/** Colormap of the axes, or of the figure. */
export function getColormap(graphics: Graphics, axes: GraphicObject): Colormap {
  const table = axes.array('colormap') ?? graphics.getParent(axes, 'figure')?.array('colormap');
  if (table && table.columns === 3) return toColormap(table);
  // Default of MATLAB: a few colors of "parula" are enough
  parula ??= interpolate([[53, 42, 135], [15, 92, 221], [18, 125, 216], [7, 156, 207], [21, 177, 180], [89, 189, 140], [165, 190, 107], [225, 185, 82], [252, 206, 46], [249, 251, 14]], 256);
  return parula;
}

function interpolate(list: number[][], size: number): Colormap {
  const colors = new Uint8Array(3 * size);
  for (let i = 0; i < size; i++) {
    const position = (i / (size - 1)) * (list.length - 1);
    const k = Math.min(list.length - 2, Math.floor(position));
    for (let c = 0; c < 3; c++) colors[3 * i + c] = Math.round(list[k]![c]! + (position - k) * (list[k + 1]![c]! - list[k]![c]!));
  }
  return { size, colors };
}

/** Index in the colormap, first = 0. */
export function getColorIndex(value: number, map: Colormap, clim: [number, number], isDirect: boolean, isInteger = false): number {
  const i = isDirect ? Math.floor(value) - (isInteger ? 0 : 1) : Math.floor(((value - clim[0]) / (clim[1] - clim[0] || 1)) * map.size);
  return Math.max(0, Math.min(map.size - 1, i));
}

/**
 * RGBA of the values of an image or of a surface.
 * Table with 3 pages (image) or 3 columns (one color for each vertex): RGB. Otherwise: index in the colormap.
 */
export function toRgba(data: MatlabArray, isRgb: boolean, map: Colormap, clim: [number, number], isDirect: boolean): Uint8ClampedArray<ArrayBuffer> {
  const { values } = data;
  const isInteger = !(values instanceof Float32Array || values instanceof Float64Array);
  const n = isRgb ? values.length / 3 : values.length;
  const out = new Uint8ClampedArray(4 * n);
  if (isRgb) {
    const scale = isInteger ? 1 : 255;
    for (let i = 0; i < n; i++) {
      const r = values[i]!;
      if (Number.isNaN(r)) continue;
      out[4 * i] = r * scale;
      out[4 * i + 1] = values[n + i]! * scale;
      out[4 * i + 2] = values[2 * n + i]! * scale;
      out[4 * i + 3] = 255;
    }
    return out;
  }
  for (let i = 0; i < n; i++) {
    const v = values[i]!;
    if (Number.isNaN(v)) continue;
    const k = 3 * getColorIndex(v, map, clim, isDirect, isInteger);
    out[4 * i] = map.colors[k]!;
    out[4 * i + 1] = map.colors[k + 1]!;
    out[4 * i + 2] = map.colors[k + 2]!;
    out[4 * i + 3] = 255;
  }
  return out;
}

/** Color of a line in a surface, a patch or a marker: RGB, or null when nothing must be drawn */
export function getEdgeColor(object: GraphicObject, name: string, automatic: number[] | null): number[] | null {
  const value = object.get(name);
  if (Array.isArray(value)) return value.length === 3 ? value : null;
  return value === 'auto' ? automatic : null;
}
