// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/**
 * Points to draw for one signal. When there are more samples than pixels, only the lowest and the
 * highest values of each column of pixels are kept, in the order of the time: no peak is lost.
 *
 * @param values  Values of all the channels, one column for each time sample
 * @param nRows   Number of channels
 * @param row     Channel to draw
 * @param first   First time sample
 * @param last    Last time sample
 * @param nPixels Width of the figure
 * @returns Indices of the time samples, written in `out`; the function returns their number
 */
export function reduceSignal(
  values: Float32Array, nRows: number, row: number, first: number, last: number, nPixels: number, out: Uint32Array,
): number {
  const count = last - first + 1;
  let n = 0;
  if (count <= 2 * nPixels) {
    for (let i = first; i <= last; i++) out[n++] = i;
    return n;
  }
  for (let p = 0; p < nPixels; p++) {
    const start = first + Math.floor((p * count) / nPixels);
    const stop = first + Math.floor(((p + 1) * count) / nPixels);
    let iMin = -1;
    let iMax = -1;
    let min = Infinity;
    let max = -Infinity;
    for (let i = start; i < stop; i++) {
      const v = values[i * nRows + row]!;
      if (v < min) { min = v; iMin = i; }
      if (v > max) { max = v; iMax = i; }
    }
    if (iMin < 0 || iMax < 0) {
      out[n++] = start;    // Only NaN
    } else if (iMin === iMax) {
      out[n++] = iMin;
    } else {
      out[n++] = Math.min(iMin, iMax);
      out[n++] = Math.max(iMin, iMax);
    }
  }
  return n;
}

/** Highest and lowest values, without NaN. */
export function getLimits(values: Float32Array): [number, number] {
  let min = Infinity;
  let max = -Infinity;
  for (const v of values) {
    if (v < min) min = v;
    if (v > max) max = v;
  }
  return min <= max ? [min, max] : [0, 0];
}

/** Global field power: standard deviation of all the channels, for each time sample. */
export function getFieldPower(values: Float32Array, nRows: number): Float32Array {
  const nColumns = values.length / nRows;
  const power = new Float32Array(nColumns);
  for (let i = 0; i < nColumns; i++) {
    let sum = 0;
    for (let row = 0; row < nRows; row++) sum += values[i * nRows + row]!;
    const mean = sum / nRows;
    let squares = 0;
    for (let row = 0; row < nRows; row++) squares += (values[i * nRows + row]! - mean) ** 2;
    power[i] = nRows > 1 ? Math.sqrt(squares / (nRows - 1)) : 0;
  }
  return power;
}
