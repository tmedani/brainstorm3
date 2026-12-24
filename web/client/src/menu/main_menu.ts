// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call, isWorking } from '../api/connection';
import { toList } from '../api/decode';
import type { MenuItem } from '../api/types';
import { stopMatlab } from '../state/actions';
import { showAllFigures } from '../state/desk';
import { getState, setState } from '../state/store';

const openPage = (url: string) => () => window.open(url, '_blank', 'noopener');

/** Adds the items that do not need MATLAB. */
function addPageItems(name: string, items: MenuItem[]): MenuItem[] {
  if (name === 'File') {
    return [...items, { kind: 'separator' },
      { kind: 'item', text: 'Restart MATLAB', icon: 'iconReload', run: () => void stopMatlab(true) },
      { kind: 'item', text: 'Quit', icon: 'iconReset', run: () => void stopMatlab(false) }];
  }
  if (name === 'Layout') {
    return [...items, { kind: 'separator' },
      { kind: 'item', text: 'Show all figures', icon: 'iconLayoutShowAll', run: showAllFigures },
      { kind: 'separator' },
      { kind: 'item', text: 'Display and 3D graphics...', run: () => setState({ isDisplay: true }) }];
  }
  if (name === 'Help') {
    return [
      { kind: 'item', text: 'Brainstorm website', icon: 'iconExplorer', run: openPage('https://neuroimage.usc.edu/brainstorm/') },
      { kind: 'item', text: 'Brainstorm forum', icon: 'iconExplorer', run: openPage('https://neuroimage.usc.edu/forums/') },
      { kind: 'item', text: 'Messages of MATLAB', run: () => setState((s) => ({ isOutput: !s.isOutput })) },
      { kind: 'item', text: 'Display and 3D graphics...', run: () => setState({ isDisplay: true }) },
      { kind: 'separator' }, ...items];
  }
  return items;
}

/**
 * Items of a menu of the main menu bar. Restart, quit and the web pages do not need MATLAB: they are available
 * when MATLAB is stopped, or when it does something else for more than one second.
 * The items do not change after that: the user may be about to click on one of them.
 */
export async function loadMainMenu(name: string): Promise<MenuItem[]> {
  const isBusy = isWorking() || getState().isSlow;
  const answer = call<{ items: MenuItem[] }>('menu.main', { name }).then((r) => toList(r.items));
  if (addPageItems(name, []).length === 0) return answer;
  const items = answer.catch((): MenuItem[] => []);
  if (!isBusy) return addPageItems(name, await items);
  const working: MenuItem[] = [{ kind: 'item', text: 'MATLAB is working', enabled: false }];
  if (getState().isSlow) return addPageItems(name, working);
  const wait = new Promise<MenuItem[]>((resolve) => void setTimeout(() => resolve(working), 1000));
  return addPageItems(name, await Promise.race([items, wait]));
}
