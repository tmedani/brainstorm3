// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useRef, useState } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { MenuItem } from '../api/types';
import { editPreferences, stopMatlab } from '../state/actions';
import { unloadAll } from '../state/figures';
import { getState, setState, useStore } from '../state/store';
import { toggleTheme, useTheme } from '../state/theme';
import { Icon } from '../text/Icon';
import { Menu, type Place } from './Menu';

const MENUS = ['File', 'Colormaps', 'Update', 'Plugins', 'Help'];

const openPage = (url: string) => () => window.open(url, '_blank', 'noopener');

/** The items that do not need MATLAB. */
function addPageItems(name: string, items: MenuItem[]): MenuItem[] {
  if (name === 'File') {
    return [...items, { kind: 'separator' },
      { kind: 'item', text: 'Restart MATLAB', icon: 'iconReload', run: () => void stopMatlab(true) },
      { kind: 'item', text: 'Quit', icon: 'iconReset', run: () => void stopMatlab(false) }];
  }
  if (name === 'Help') {
    return [
      { kind: 'item', text: 'Brainstorm website', icon: 'iconExplorer', run: openPage('https://neuroimage.usc.edu/brainstorm/') },
      { kind: 'item', text: 'Brainstorm forum', icon: 'iconExplorer', run: openPage('https://neuroimage.usc.edu/forums/') },
      { kind: 'separator' }, ...items];
  }
  return items;
}

export function MenuBar() {
  const [open, setOpen] = useState<{ index: number; place: Place; items: Promise<MenuItem[]> } | null>(null);
  const bar = useRef<HTMLDivElement>(null);
  const isSlow = useStore((s) => s.isSlow);
  const theme = useTheme((s) => s.theme);
  const close = useCallback(() => setOpen(null), []);
  const context = useStore((s) => s.context);
  // The menus of another protocol cannot be used anymore
  useEffect(close, [context, close]);

  const show = (index: number) => {
    const i = (index + MENUS.length) % MENUS.length;
    const box = bar.current!.querySelectorAll('nav .menubar-button')[i]!.getBoundingClientRect();
    const items = call<{ items: MenuItem[] }>('menu.main', { name: MENUS[i] }).then((r) => toList(r.items), (err: Error) => {
      // Restart, quit and the web pages do not need MATLAB
      if (addPageItems(MENUS[i]!, []).length > 0) return [];
      throw err;
    }).then((list) => addPageItems(MENUS[i]!, list));
    setOpen({ index: i, place: { x: box.left, y: box.bottom + 2 }, items });
  };

  const showLayout = () => {
    const box = bar.current!.querySelector('.is-layout')!.getBoundingClientRect();
    const { active, maximized } = getState();
    const isFull = maximized !== null;
    setOpen(open?.index === -1 ? null : {
      index: -1,
      place: { x: box.left, y: box.bottom + 2 },
      items: Promise.resolve<MenuItem[]>([
        { kind: 'check', isRadio: true, text: 'Tiled', icon: 'iconLayoutTile', checked: !isFull, run: () => setState({ maximized: null }) },
        { kind: 'check', isRadio: true, text: 'Full area', icon: 'iconLayoutFullarea', checked: isFull, enabled: active !== null, run: () => setState({ maximized: active }) },
      ]),
    });
  };

  return (
    <header className="menubar" ref={bar}>
      <nav className="menubar-menus" role="menubar" aria-label="Main menu">
        {MENUS.map((name, i) => (
          <button
            key={name} type="button" role="menuitem" aria-haspopup="menu" aria-expanded={open?.index === i} className="menubar-button"
            // The keyboard is for the menu, not for this button
            onMouseDown={(e) => e.preventDefault()}
            onPointerDown={(e) => {
              if (e.button === 0) open?.index === i ? close() : show(i);
            }}
            onPointerEnter={() => open && open.index !== i && show(i)}
            onKeyDown={(e) => {
              if (['Enter', ' ', 'ArrowDown'].includes(e.key)) {
                e.preventDefault();
                show(i);
              }
            }}
          >
            {name}
          </button>
        ))}
      </nav>
      {isSlow && <div className="menubar-busy" role="status"><span className="spinner" />MATLAB is working</div>}
      <div className="toolbar">
        <button type="button" className="tool-button" onClick={() => void editPreferences()} title="Edit preferences" aria-label="Edit preferences"><Icon name="iconProperties" /></button>
        <button type="button" className="tool-button menubar-button is-layout" onClick={showLayout} title="Window layout options" aria-label="Window layout options" aria-haspopup="menu"><Icon name="iconLayoutSelect" /></button>
        <button type="button" className="tool-button" onClick={toggleTheme} title={theme === 'light' ? 'Dark theme' : 'Light theme'} aria-label={theme === 'light' ? 'Dark theme' : 'Light theme'}>
          <svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="5.5" fill="none" stroke="currentColor" strokeWidth="1.3" /><path d="M8 2.5a5.5 5.5 0 0 1 0 11z" fill="currentColor" /></svg>
        </button>
        <button type="button" className="tool-button" onClick={() => void unloadAll()} title="Close all figures and clear memory" aria-label="Close all figures and clear memory"><Icon name="iconDelete" /></button>
      </div>
      {open && <Menu key={open.index} items={open.items} place={open.place} onClose={close} onLeft={() => show(open.index - 1)} onRight={() => show(open.index + 1)} />}
    </header>
  );
}
