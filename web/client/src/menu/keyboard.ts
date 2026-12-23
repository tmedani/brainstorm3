// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MenuItem } from '../api/types';
import { plainText } from '../text/parse_label';

/** The keyboard and the mouse can select this item. */
export const isActive = (item: MenuItem) => item.kind !== 'separator' && item.enabled !== false;

/** Number of actions of a menu, with its submenus. */
export const countActions = (items: MenuItem[]): number => items.reduce((n, item) => n + (item.kind === 'separator' ? 0 : item.items ? countActions(item.items) : 1), 0);

/** More results than this: only the first ones are displayed */
export const MAX_FOUND = 60;
/**
 * Actions of a menu and of its submenus that contain all the words of a text, the ones that can be used first.
 *
 * @returns Same items; the path of the submenus is in the shortcut. number: how many before the limit
 */
export function searchItems(items: MenuItem[], text: string): { items: MenuItem[]; number: number } {
  const words = text.toLowerCase().split(/\s+/).filter(Boolean);
  const found: MenuItem[] = [];
  const visit = (list: MenuItem[], path: string[], isEnabled: boolean) => {
    for (const item of list) {
      const name = plainText(item.text ?? '').trim();
      const enabled = isEnabled && item.enabled !== false;
      if (item.items) visit(item.items, [...path, name], enabled);
      else if (item.kind !== 'separator') {
        const all = [...path, name].join(' ').toLowerCase();
        if (words.every((word) => all.includes(word))) found.push({ ...item, enabled, shortcut: path.join(' > ') });
      }
    }
  };
  visit(items, [], true);
  // The words are in the name of the action, or only in the name of a submenu
  const rank = (item: MenuItem) => (item.enabled ? 0 : 2) + (words.every((word) => plainText(item.text ?? '').toLowerCase().includes(word)) ? 0 : 1);
  return { items: found.sort((a, b) => rank(a) - rank(b)).slice(0, MAX_FOUND), number: found.length };
}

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
