// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call } from '../api/connection';
import type { MapAnswer, MapScale } from '../api/types';

const BLOCK_VALUES = 4_000_000;     // 16 MB
const MEMORY_VALUES = 80_000_000;   // 320 MB for each figure

export interface SampleMap {
  /** One value for each vertex */
  values: Float32Array;
  /** Values for the limits of the colormap: the vertices, or all the scouts */
  forLimits: Float32Array;
}

/** Source maps around the current time. They are read in blocks, and the last blocks are kept. */
export class MapLoader {
  private readonly blockSize: number;
  private readonly blocks = new Map<number, MapAnswer>();
  private readonly pending = new Set<number>();
  private isClosed = false;
  /** Known with the first block */
  scale: MapScale | null = null;

  constructor(
    private readonly id: number, private readonly nVertices: number, private readonly nTime: number,
    private readonly onLoad: () => void, private readonly onError: (err: Error) => void,
  ) {
    this.blockSize = Math.max(4, Math.min(512, Math.floor(BLOCK_VALUES / nVertices)));
  }

  /** Map of one time sample. If it is not here yet: null, and onLoad() is called later. */
  get(index: number): SampleMap | null {
    const i = Math.floor(index / this.blockSize);
    const block = this.blocks.get(i);
    if (!block) {
      void this.load(i);
      return null;
    }
    // Last used at the end
    this.blocks.delete(i);
    this.blocks.set(i, block);
    // Next block, for the movies
    const next = (i + 1) * this.blockSize < this.nTime ? i + 1 : 0;
    if (index % this.blockSize > this.blockSize / 3 && !this.blocks.has(next) && this.pending.size === 0) void this.load(next);
    const getSample = ({ rows, values }: MapAnswer['values']) => {
      const start = (index - i * this.blockSize) * rows;
      return values.subarray(start, start + rows);
    };
    const values = getSample(block.values);
    return { values, forLimits: block.scouts ? getSample(block.scouts) : values };
  }

  private async load(i: number): Promise<void> {
    // Only one request at a time: when the cursor moves fast, the blocks in the middle are skipped
    if (this.pending.size > 0 || this.isClosed) return;
    this.pending.add(i);
    try {
      const first = i * this.blockSize + 1;
      const last = Math.min(this.nTime, first + this.blockSize - 1);
      const answer = await call<MapAnswer>('figure.map', { id: this.id, first, last });
      if (answer.values.rows !== this.nVertices || answer.values.columns !== last - first + 1) {
        throw new Error('The file changed: close this figure and open it again.');
      }
      if (this.isClosed) return;
      this.blocks.set(i, answer);
      this.scale = { dataMinMax: answer.dataMinMax, factor: answer.factor, units: answer.units };
      const maxBlocks = Math.max(2, Math.floor(MEMORY_VALUES / (this.blockSize * this.nVertices)));
      for (const old of this.blocks.keys()) {
        if (this.blocks.size <= maxBlocks) break;
        if (old !== i) this.blocks.delete(old);
      }
      this.pending.delete(i);
      this.onLoad();
    } catch (err) {
      this.pending.delete(i);
      if (!this.isClosed) {
        this.isClosed = true;
        this.onError(err as Error);
      }
    }
  }

  close(): void {
    this.isClosed = true;
    this.blocks.clear();
  }
}
