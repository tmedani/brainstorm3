// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Table of values made by MATLAB: one column after the other. */
export interface MatlabArray<T extends TypedArray = TypedArray> {
  rows: number;
  columns: number;
  values: T;
}
export type TypedArray = Float32Array | Float64Array | Uint8Array | Uint32Array;

export class BrainstormError extends Error {
  readonly identifier: string;
  constructor(message: string, identifier = '') {
    super(message);
    this.name = 'BrainstormError';
    this.identifier = identifier;
  }
}

const ARRAY_TYPES = { single: Float32Array, double: Float64Array, uint8: Uint8Array, uint32: Uint32Array };

interface ArrayDescription {
  type: keyof typeof ARRAY_TYPES;
  size: [number, number];
  offset: number;
}

/**
 * Answer of the gateway: uint32 (length of the JSON), JSON, zeros up to a multiple of 8, binary data.
 * The arrays use the memory of the answer: nothing is copied.
 */
export function decodeAnswer(buffer: ArrayBuffer): unknown {
  const length = new DataView(buffer).getUint32(0, true);
  const answer = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, length)));
  if (!answer.ok) throw new BrainstormError(answer.error.message, answer.error.identifier);
  return readArrays(answer.result, buffer, Math.ceil((4 + length) / 8) * 8);
}

function readArrays(value: unknown, buffer: ArrayBuffer, start: number): unknown {
  if (Array.isArray(value)) return value.map((v) => readArrays(v, buffer, start));
  if (value === null || typeof value !== 'object') return value;
  if ('binary' in value) {
    const { type, size, offset } = value.binary as ArrayDescription;
    const ArrayType = ARRAY_TYPES[type];
    return { rows: size[0], columns: size[1], values: new ArrayType(buffer, start + offset, size[0] * size[1]) };
  }
  return Object.fromEntries(Object.entries(value).map(([name, v]) => [name, readArrays(v, buffer, start)]));
}

/** In MATLAB, a list with only one element is written as the element, and an empty list can be []. */
export function toList<T>(value: T | T[] | null | undefined): T[] {
  if (value === null || value === undefined) return [];
  return Array.isArray(value) ? value : [value];
}
