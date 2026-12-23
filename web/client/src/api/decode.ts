// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Table of values made by MATLAB: one column after the other. */
export interface MatlabArray<T extends TypedArray = TypedArray> {
  rows: number;
  columns: number;
  /** Third dimension: 3 for the RGB images */
  pages: number;
  values: T;
}
export type TypedArray = Float32Array | Float64Array | Uint8Array | Uint16Array | Uint32Array | Int8Array | Int16Array | Int32Array;

export class BrainstormError extends Error {
  readonly identifier: string;
  constructor(message: string, identifier = '') {
    super(message);
    this.name = 'BrainstormError';
    this.identifier = identifier;
  }
}

const ARRAY_TYPES = {
  single: Float32Array, double: Float64Array, uint8: Uint8Array, uint16: Uint16Array, uint32: Uint32Array,
  int8: Int8Array, int16: Int16Array, int32: Int32Array,
};

interface ArrayDescription {
  type: keyof typeof ARRAY_TYPES;
  size: number[];
  offset: number;
}

/** Position of the binary data: after uint32 (length of the JSON), JSON, zeros up to a multiple of 8. */
const getStart = (length: number) => Math.ceil((4 + length) / 8) * 8;

/**
 * Answer of the gateway: uint32 (length of the JSON), JSON, zeros up to a multiple of 8, binary data.
 * The arrays use the memory of the answer: nothing is copied.
 */
export function decodeAnswer(buffer: ArrayBuffer): unknown {
  const length = new DataView(buffer).getUint32(0, true);
  const answer = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, length)));
  if (!answer.ok) throw new BrainstormError(answer.error.message, answer.error.identifier);
  return readArrays(answer.result, buffer, getStart(length));
}

/** Events: same format as the answers, one after the other. The network can cut them anywhere. */
export class EventReader {
  private chunks: Uint8Array[] = [];
  private length = 0;
  private head: { bytes?: number } | null = null;
  private start = 0;

  constructor(private readonly onEvent: (event: unknown) => void) {}

  push(chunk: Uint8Array): void {
    this.chunks.push(chunk);
    this.length += chunk.length;
    for (;;) {
      if (this.head === null) {
        if (this.length < 4) return;
        const size = new DataView(this.peek(4).buffer).getUint32(0, true);
        if (this.length < getStart(size)) return;
        this.start = getStart(size);
        this.head = JSON.parse(new TextDecoder().decode(this.peek(this.start).subarray(4, 4 + size)));
      }
      const total = this.start + (this.head!.bytes ?? 0);
      if (this.length < total) return;
      const event = readArrays(this.head, this.peek(total).buffer, this.start);
      this.head = null;
      this.drop(total);
      this.onEvent(event);
    }
  }

  /** Copy of the first n bytes, aligned in the memory. */
  private peek(n: number): Uint8Array<ArrayBuffer> {
    const out = new Uint8Array(n);
    let position = 0;
    for (const chunk of this.chunks) {
      const part = chunk.subarray(0, n - position);
      out.set(part, position);
      position += part.length;
      if (position === n) break;
    }
    return out;
  }

  private drop(n: number): void {
    this.length -= n;
    while (n > 0) {
      const first = this.chunks[0]!;
      if (first.length > n) {
        this.chunks[0] = first.subarray(n);
        return;
      }
      n -= first.length;
      this.chunks.shift();
    }
  }
}

function readArrays(value: unknown, buffer: ArrayBuffer, start: number): unknown {
  if (Array.isArray(value)) return value.map((v) => readArrays(v, buffer, start));
  if (value === null || typeof value !== 'object') return value;
  if ('binary' in value) {
    const { type, size, offset } = value.binary as ArrayDescription;
    const count = size.reduce((a, b) => a * b, 1);
    const values = new ARRAY_TYPES[type](buffer, start + offset, count);
    return { rows: size[0]!, columns: size[1]!, pages: size.slice(2).reduce((a, b) => a * b, 1), values } satisfies MatlabArray;
  }
  const out: Record<string, unknown> = {};
  for (const name in value) out[name] = readArrays((value as Record<string, unknown>)[name], buffer, start);
  return out;
}

/** In MATLAB, a list with only one element is written as the element, and an empty list can be []. */
export function toList<T>(value: T | T[] | null | undefined): T[] {
  if (value === null || value === undefined) return [];
  return Array.isArray(value) ? value : [value];
}
