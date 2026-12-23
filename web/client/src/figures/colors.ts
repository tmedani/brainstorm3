// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Colormap } from '../api/types';

export type Limits = [number, number];

/** Colors of the surface under the map. */
export interface Anatomy {
  /** RGB of the sulci and of the gyri, from 0 to 1 */
  colors: [number[], number[]];
  /** 1 for the vertices in a sulcus */
  sulci: Uint8Array;
}

function getExtremes(values: Float32Array, isAbsolute: boolean): Limits {
  let min = Infinity;
  let max = -Infinity;
  for (const value of values) {
    const v = isAbsolute ? Math.abs(value) : value;
    if (v < min) min = v;
    if (v > max) max = v;
  }
  return [min, max];
}

/** Limits of the colormap: same rules as GetMinMax in bst_colormaps.m */
export function getColorLimits(map: Colormap, values: Float32Array, dataMinMax: Limits | null): Limits {
  const mode = dataMinMax ? map.maxMode.toLowerCase() : 'local';
  if (mode === 'custom') return [map.minValue ?? NaN, map.maxValue ?? NaN];
  if (mode === 'local') {
    if (map.isRealMin) return getExtremes(values, map.isAbsoluteValues);
    const max = getExtremes(values, true)[1];
    return [map.isAbsoluteValues ? 0 : -max, max];
  }
  const [dataMin, dataMax] = dataMinMax!;
  const amplitude = Math.max(Math.abs(dataMin), Math.abs(dataMax));
  if (map.isRealMin) return map.isAbsoluteValues ? [Math.max(0, dataMin), amplitude] : [dataMin, dataMax];
  return [map.isAbsoluteValues ? 0 : -amplitude, amplitude];
}

/** Values hidden by the amplitude threshold are replaced with zero: same rules as ThresholdSurfaceData in figure_3d.m */
export function applyThreshold(v: number, [min, max]: Limits, threshold: number, isAbsolute: boolean): number {
  if (!isAbsolute && min === -max) return Math.abs(v) < threshold * max ? 0 : v;
  if (max <= 0) {
    if (v < min + (max - min) * threshold) return min;
    return v > max ? 0 : v;
  }
  if (v < min + (max - min) * threshold) return 0;
  return v > max ? max : v;
}

/** Position of the threshold on the colorbar. */
export function getThresholdMarks([min, max]: Limits, threshold: number, isAbsolute: boolean): number[] {
  if (threshold === 0) return [];
  if (!isAbsolute && min === -max) return [threshold * max, -threshold * max];
  return max <= 0 ? [max] : [min + (max - min) * threshold];
}

/** Index of a value in a colormap: same rules as BlendAnatomyData in figure_3d.m */
export function getColorIndex(v: number, [min, max]: Limits, nColors: number): number {
  // Math.round is different from round() of MATLAB only for negative numbers, and they are all replaced with 0
  const i = Math.round(((nColors - 1) / (max - min)) * (v - min));
  return i < 0 ? 0 : i >= nColors ? nColors - 1 : i;
}

/**
 * Color of each vertex: anatomy, covered by the map where the value is not zero.
 *
 * @param out        RGBA, from 0 to 255
 * @param values     Map at the current time, null: only the anatomy
 * @param threshold  From 0 to 1
 * @param alpha      Transparency of the map, from 0 to 1
 */
export function computeVertexColors(
  out: Uint8Array, anatomy: Anatomy, values: Float32Array | null, map: Colormap | null, limits: Limits, threshold: number, alpha: number,
): void {
  const [sulcus, gyrus] = anatomy.colors;
  const isMap = values !== null && map !== null && limits[0] !== limits[1] && limits.every(Number.isFinite);
  const colors = map?.colors.values;
  const nColors = map?.colors.columns ?? 0;
  for (let i = 0, k = 0; i < anatomy.sulci.length; i++, k += 4) {
    const base = anatomy.sulci[i] ? sulcus : gyrus;
    let r = base[0]!;
    let g = base[1]!;
    let b = base[2]!;
    if (isMap) {
      let v = values[i]!;
      if (map.isAbsoluteValues) v = Math.abs(v);
      v = applyThreshold(v, limits, threshold, map.isAbsoluteValues);
      if (v !== 0 && v === v) {
        const c = 3 * getColorIndex(v, limits, nColors);
        r = alpha * r + (1 - alpha) * colors![c]!;
        g = alpha * g + (1 - alpha) * colors![c + 1]!;
        b = alpha * b + (1 - alpha) * colors![c + 2]!;
      }
    }
    out[k] = r * 255 + 0.5;
    out[k + 1] = g * 255 + 0.5;
    out[k + 2] = b * 255 + 0.5;
    out[k + 3] = 255;
  }
}

export function toCss(colors: Float32Array, i: number): string {
  return `rgb(${[0, 1, 2].map((c) => Math.round(255 * colors[3 * i + c]!)).join(' ')})`;
}

/** Picture of a colormap, from left to right. */
export function toGradient(map: Colormap, direction = 'to right'): string {
  const { values, columns } = map.colors;
  const n = Math.min(24, columns);
  const stops = Array.from({ length: n }, (_, i) => toCss(values, Math.round((i * (columns - 1)) / (n - 1))));
  return `linear-gradient(${direction}, ${stops.join(', ')})`;
}
