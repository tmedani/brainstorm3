// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MenuItem } from '../api/types';

/** The keyboard and the mouse can select this item. */
export const isActive = (item: MenuItem) => item.kind !== 'separator' && item.enabled !== false;

/** Next item (step 1) or previous item (step -1) that can be selected, -1 if there is none. current: -1 if nothing is selected yet. */
export function findNext(items: MenuItem[], current: number, step: 1 | -1): number {
  const n = items.length;
  const start = current < 0 && step < 0 ? 0 : current;
  for (let k = 1; k <= n; k++) {
    const i = (start + k * step + n * 2) % n;
    if (isActive(items[i]!)) return i;
  }
  return -1;
}
