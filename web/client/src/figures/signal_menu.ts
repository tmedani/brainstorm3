// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Figure, MenuItem } from '../api/types';
import { setSignalOptions } from '../state/figures';
import { copyView, flagChannels, navigate, resetView, selectChannels, viewChannels, viewRelated, zoomSelection } from '../state/links';
import type { SignalOptions } from '../state/store';

const separator: MenuItem = { kind: 'separator' };

/** Right-click on recordings: same names as DisplayFigurePopup in figure_timeseries.m */
export function getSignalMenu(figure: Figure, options: SignalOptions, channels: string[], selected: string[], isInterval: boolean): MenuItem[] {
  const { id } = figure;
  const isSome = selected.length > 0 && selected.length < channels.length;
  const item = (text: string, icon: string, shortcut: string, run: () => void, enabled = true): MenuItem => ({ kind: 'item', text, icon, shortcut, run, enabled });
  const move = (name: string, key: string, icon: string): MenuItem[] => [
    item(`Previous ${name}`, `iconPrevious${icon}`, `Shift+${key}`, () => void navigate(id, key, true)),
    item(`Next ${name}`, `iconNext${icon}`, key, () => void navigate(id, key, false)),
  ];
  return [
    item('View sources', 'iconResult', 'Ctrl+S', () => void viewRelated(id, 'results')),
    separator,
    {
      kind: 'menu', text: 'Channels', icon: 'iconChannel', items: [
        ...(selected.length > 0 ? [
          item('View selected', 'iconTSDisplay', 'Enter', () => void viewChannels(id, selected)),
          item('Mark selected as bad', 'iconBad', 'Del', () => void flagChannels(id, selected, 'bad'), isSome),
          item('Mark non-selected as bad', 'iconBad', 'Shift+Del', () => void flagChannels(id, selected, 'only'), isSome),
          item('Reset selection', 'iconSurface', 'Esc', () => selectChannels([])),
          separator,
        ] : []),
        item('Mark all channels as good', 'iconGood', 'Shift+Esc', () => void flagChannels(id, [], 'good')),
      ],
    },
    ...(figure.isRaw ? [] : [{
      kind: 'menu', text: 'Navigator', icon: 'iconNextSubject', items: [
        ...move('subject', 'F1', 'Subject'), separator, ...move('condition', 'F2', 'Condition'), separator, ...move('data file', 'F3', 'Data'),
      ],
    } as MenuItem]),
    ...(isInterval ? [item('Zoom into selection', 'iconZoomPlus', 'Shift+click', zoomSelection)] : []),
    separator,
    { kind: 'check', isRadio: true, checked: !options.isColumn, text: 'Display mode: Butterfly', run: () => setSignalOptions(id, { isColumn: false, gain: 1 }) },
    { kind: 'check', isRadio: true, checked: options.isColumn, text: 'Display mode: Column', run: () => setSignalOptions(id, { isColumn: true, gain: 1 }) },
    { kind: 'check', checked: options.isFlipY, text: 'Flip Y axis', run: () => setSignalOptions(id, { isFlipY: !options.isFlipY }) },
    separator,
    item('Reset view', 'iconReset', 'Double-click', resetView),
    item('Apply view to all figures', 'iconTSSynchro', '=', () => copyView(id, true)),
  ];
}
