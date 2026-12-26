// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useId, useLayoutEffect, useMemo, useRef, useState, type CSSProperties, type KeyboardEvent, type ReactNode } from 'react';
import { createPortal } from 'react-dom';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { MenuItem } from '../api/types';
import { runMenu } from '../state/actions';
import { sendInput } from '../state/input';
import { showToast } from '../state/messages';
import { hasIcon, Icon } from '../text/Icon';
import { Text } from '../text/Label';
import { plainLines, plainText } from '../text/parse_label';
import { textColor } from '../text/text_color';
import { countActions, findNext, isActive, MAX_FOUND, searchItems } from './keyboard';
import { placeMenu, type Place } from './place';

interface MenuProps {
  items: MenuItem[] | Promise<MenuItem[]>;
  place: Place;
  onClose: () => void;
  /** Submenu: the mouse is over it */
  onEnter?: () => void;
  /** Left arrow in a submenu, or in the menu bar */
  onLeft?: () => void;
  onRight?: () => void;
  isSubmenu?: boolean;
}

/** Menus with more actions than this have a search field: list of the processes */
const MANY_ACTIONS = 60;

/** Popup menu: same items as in the desktop version, they are described by MATLAB. */
export function Menu({ items: source, place, onClose, onEnter, onLeft, onRight, isSubmenu = false }: MenuProps) {
  const [allItems, setItems] = useState<MenuItem[] | null>(Array.isArray(source) ? source : null);
  const [search, setSearch] = useState('');
  const isSearch = useMemo(() => !isSubmenu && allItems !== null && countActions(allItems) > MANY_ACTIONS, [allItems, isSubmenu]);
  const found = useMemo(() => (allItems && search.trim() ? searchItems(allItems, search) : null), [allItems, search]);
  const items = found?.items ?? allItems;
  const [error, setError] = useState('');
  const [current, setCurrent] = useState(-1);
  const [submenu, setSubmenu] = useState<{ index: number; place: Place; items: MenuItem[] | Promise<MenuItem[]> } | null>(null);
  const ref = useRef<HTMLDivElement>(null);
  const field = useRef<HTMLInputElement>(null);
  const timer = useRef(0);
  const isToLeft = useRef(false);
  const menuId = useId();
  const active = current >= 0 ? `${menuId}-${current}` : undefined;

  useEffect(() => {
    if (Array.isArray(source)) return;
    let isOpen = true;
    source.then((list) => isOpen && setItems(list), (err: Error) => isOpen && setError(err.message));
    return () => {
      isOpen = false;
    };
  }, [source]);

  // Keep the menu inside the page
  useLayoutEffect(() => {
    const element = ref.current!;
    const { x, y, isLeft } = placeMenu(place, element.offsetWidth, element.offsetHeight, innerWidth, innerHeight);
    isToLeft.current = isLeft;
    element.style.left = `${x}px`;
    element.style.top = `${y}px`;
  }, [place, items, error]);

  // When the menu is closed: the keyboard returns to the control that opened it
  useEffect(() => {
    const previous = document.activeElement;
    ref.current?.focus({ preventScroll: true });
    return () => {
      if (document.activeElement === document.body && previous instanceof HTMLElement) previous.focus({ preventScroll: true });
    };
  }, []);

  const focusMenu = () => (field.current ?? ref.current)?.focus({ preventScroll: true });
  useEffect(() => {
    if (isSearch) field.current?.focus({ preventScroll: true });
  }, [isSearch]);

  // Click outside of the menu, or window without focus
  useEffect(() => {
    if (isSubmenu) return;
    const close = (e: Event) => {
      if (!(e.target instanceof Element && e.target.closest('.menu, .menubar-button'))) onClose();
    };
    addEventListener('pointerdown', close, true);
    addEventListener('blur', onClose);
    addEventListener('resize', onClose);
    return () => {
      removeEventListener('pointerdown', close, true);
      removeEventListener('blur', onClose);
      removeEventListener('resize', onClose);
    };
  }, [isSubmenu, onClose]);
  useEffect(() => () => clearTimeout(timer.current), []);

  const openSubmenu = (index: number) => {
    const item = items![index]!;
    if (item.kind !== 'menu' || item.enabled === false || submenu?.index === index) return;
    const box = ref.current!.querySelectorAll<HTMLElement>('[data-index]')[index]!.getBoundingClientRect();
    const list = item.load?.() ?? item.items ?? call<{ items: MenuItem[] }>('menu.open', { id: item.id }).then((r) => toList(r.items));
    setSubmenu({ index, place: { x: box.right - 3, y: box.top - 5, xOther: box.left + 3, isLeft: isToLeft.current }, items: list });
  };

  // The submenu stays beside its item. Closed if this item is not visible anymore
  const followScroll = () => {
    if (!submenu) return;
    const row = ref.current!.querySelectorAll<HTMLElement>('[data-index]')[submenu.index]!.getBoundingClientRect();
    const menu = ref.current!.getBoundingClientRect();
    if (row.bottom < menu.top || row.top > menu.bottom) setSubmenu(null);
    else if (Math.abs(row.top - 5 - submenu.place.y) > 1) setSubmenu({ ...submenu, place: { ...submenu.place, y: row.top - 5 } });
  };

  const select = (index: number) => {
    const item = items![index];
    if (!item || !isActive(item)) return;
    if (item.kind === 'menu') {
      openSubmenu(index);
      return;
    }
    if (item.kind === 'spinner') return;
    onClose();
    if (item.run) item.run();
    else void runMenu(item.id!);
  };

  const hover = (index: number) => {
    setCurrent(index);
    clearTimeout(timer.current);
    timer.current = window.setTimeout(() => {
      if (items![index]?.kind === 'menu') openSubmenu(index);
      else setSubmenu(null);
      // The mouse goes over other items on its way to the submenu
    }, submenu ? 300 : 120);
  };

  const move = (step: 1 | -1) => {
    const next = findNext(items ?? [], current, step);
    if (next < 0) return;
    setCurrent(next);
    setSubmenu(null);
  };

  const onKeyDown = (e: KeyboardEvent) => {
    e.stopPropagation();
    const keys = e.target !== field.current ? ['Escape', 'Tab'] : ['Escape', 'Tab', 'Enter', 'ArrowDown', 'ArrowUp', ...(search ? [] : ['ArrowRight', 'ArrowLeft'])];
    if (e.target instanceof HTMLInputElement && !keys.includes(e.key)) return;
    switch (e.key) {
      case 'ArrowDown': move(1); break;
      case 'ArrowUp': move(-1); break;
      case 'Home': setCurrent(-1); queueMicrotask(() => setCurrent(items?.findIndex(isActive) ?? -1)); break;
      case 'ArrowRight':
        if (items?.[current]?.kind === 'menu') openSubmenu(current);
        else onRight?.();
        break;
      case 'ArrowLeft': onLeft?.(); break;
      case 'Enter':
      case ' ': if (current >= 0) select(current); else if (search && items) select(items.findIndex(isActive)); break;
      case 'Escape':
        if (isSubmenu) onLeft?.();
        else if (search) {
          setSearch('');
          setCurrent(-1);
        } else onClose();
        break;
      case 'Tab': onClose(); break;
      default: {
        // First letter of an item
        if (e.key.length !== 1 || e.ctrlKey || e.metaKey || !items) return;
        const isMatch = (item: MenuItem) => isActive(item) && plainText(item.text ?? '').toLowerCase().startsWith(e.key.toLowerCase());
        const next = [...items.keys()].map((k) => (current + 1 + k + items.length) % items.length).find((k) => isMatch(items[k]!));
        if (next !== undefined) setCurrent(next);
        break;
      }
    }
    e.preventDefault();
  };

  return createPortal(
    <>
      <div className={`menu${isSearch ? ' has-search' : ''}`} {...(isSearch ? { role: 'dialog', 'aria-label': 'Menu' } : { role: 'menu', 'aria-activedescendant': active })} tabIndex={-1} ref={ref} onKeyDown={onKeyDown} onPointerEnter={onEnter} onScrollCapture={followScroll} onContextMenu={(e) => e.preventDefault()}>
        {error && <div className="menu-note">{error}</div>}
        {!items && !error && <div className="menu-note"><span className="spinner" />Reading the menu…</div>}
        {isSearch && (
          <input
            ref={field} type="search" aria-controls={menuId} className="menu-search" placeholder="Search in this menu" aria-label="Search in this menu" spellCheck={false} value={search}
            aria-activedescendant={active}
            onChange={(e) => {
              setSearch(e.target.value);
              setCurrent(-1);
              setSubmenu(null);
            }}
          />
        )}
        {items?.length === 0 && !search && <div className="menu-note">No action for this selection</div>}
        <div className="menu-items" id={menuId} role={isSearch ? 'menu' : 'none'}>
          {items?.map((item, i) => (
            <MenuRow key={i} id={`${menuId}-${i}`} item={item} index={i} isCurrent={current === i || submenu?.index === i} onHover={() => hover(i)} onSelect={() => select(i)} onClose={onClose} />
          ))}
        </div>
        {isSearch && <div className={found && (found.number === 0 || found.number > MAX_FOUND) ? 'menu-note' : 'only-read'} role="status">
          {!found ? '' : found.number === 0 ? 'Nothing found' : found.number > MAX_FOUND ? `First ${MAX_FOUND} of ${found.number} results. Type more letters.` : `${found.number} results`}
        </div>}
      </div>
      {submenu && (
        <Menu
          key={submenu.index}
          items={submenu.items}
          place={submenu.place}
          onClose={onClose}
          onEnter={() => {
            clearTimeout(timer.current);
            onEnter?.();
          }}
          onLeft={() => {
            setSubmenu(null);
            focusMenu();
          }}
          isSubmenu
        />
      )}
    </>,
    document.body,
  );
}

interface RowProps {
  id: string;
  item: MenuItem;
  index: number;
  isCurrent: boolean;
  onHover: () => void;
  onSelect: () => void;
  onClose: () => void;
}

function MenuRow({ id, item, index, isCurrent, onHover, onSelect, onClose }: RowProps) {
  const ref = useRef<HTMLDivElement>(null);
  useEffect(() => {
    if (isCurrent) ref.current?.scrollIntoView({ block: 'nearest' });
  }, [isCurrent]);
  if (item.kind === 'separator') return <div className="menu-separator" role="separator" data-index={index} />;
  if (item.kind === 'spinner') return <SpinnerRow id={id} item={item} index={index} onClose={onClose} />;
  const isDisabled = item.enabled === false;
  let mark: ReactNode = null;
  if (item.kind === 'check') mark = <span className={`menu-check${item.isRadio ? ' is-radio' : ''}${item.checked ? ' is-checked' : ''}`} />;
  return (
    <div
      ref={ref}
      id={id}
      className={`menu-item${isCurrent ? ' is-current' : ''}`}
      role={item.kind === 'check' ? (item.isRadio ? 'menuitemradio' : 'menuitemcheckbox') : 'menuitem'}
      aria-checked={item.kind === 'check' ? item.checked : undefined}
      aria-haspopup={item.kind === 'menu' || undefined}
      aria-disabled={isDisabled || undefined}
      data-index={index}
      title={item.tooltip ? plainLines(item.tooltip) : undefined}
      onPointerEnter={onHover}
      onClick={onSelect}
    >
      <span className="menu-mark">{mark}</span>
      <span className="menu-icon">
        {item.icon && hasIcon(item.icon) ? <Icon name={item.icon} />
          : item.icon?.startsWith('iconColormap') ? <ColormapIcon name={item.icon} text={item.text ?? ''} /> : null}
      </span>
      <span className="menu-text" style={item.color ? { color: textColor(item.color) } : undefined}><Text text={item.text ?? ''} /></span>
      <span className="menu-end">{item.kind === 'menu' ? <span className="menu-arrow" /> : item.shortcut}</span>
    </div>
  );
}

/** Contrast and brightness of a colormap. */
function SpinnerRow({ id, item, index, onClose }: { id: string; item: MenuItem; index: number; onClose: () => void }) {
  const [value, setValue] = useState(String(item.value ?? 0));
  /** Last value sent to MATLAB */
  const last = useRef(item.value ?? 0);
  const { min = -Infinity, max = Infinity } = item;
  const isValid = (text: string) => text.trim() !== '' && Number(text) >= min && Number(text) <= max;
  const send = (text: string) => {
    const number = Number(text);
    if (!isValid(text) || number === last.current) return;
    last.current = number;
    sendInput({ command: 'menu.run', params: { id: item.id, value: number }, key: `menu-${item.id}` });
  };
  /** End of the edition: a wrong value is replaced by the last correct one, as in Java */
  const validate = () => {
    if (isValid(value)) return;
    if (value.trim() !== '') showToast(`This value must be between ${min} and ${max}.`);
    setValue(String(last.current));
  };
  return (
    <label id={id} className="menu-item menu-spinner" data-index={index}>
      <span className="menu-mark" />
      <span className="menu-icon" />
      <span className="menu-text">{item.text?.trim()}</span>
      <input
        type={item.isSlider ? 'range' : 'number'} min={item.min} max={item.max} step={item.step} value={value} disabled={item.enabled === false}
        style={item.isSlider ? ({ '--fill': `${((Number(value) - item.min!) / (item.max! - item.min!)) * 100}%` } as CSSProperties) : undefined}
        onChange={(e) => {
          setValue(e.target.value);
          send(e.target.value);
        }}
        onBlur={validate}
        onKeyDown={(e) => {
          if (e.key !== 'Enter') return;
          validate();
          onClose();
        }}
      />
      {item.isSlider && <span className="menu-value">{value}</span>}
    </label>
  );
}

// ===== COLORMAPS =====
// Main colors of the colormaps, from the lowest to the highest value: small pictures of the menus
const SWATCHES: Record<string, string> = {
  anatomy: '#000,#fff', recordings: '#00f,#0ff,#ff0,#f00', sources: '#000,#a00,#fa0,#ff8', stat: '#00f,#fff,#f00', time: '#000,#08f,#fff',
  hot: '#000,#e00,#fc0,#fff', hot2: '#000,#900,#e80,#ff9', bone: '#000,#557,#9bb,#fff', gray: '#000,#fff', grey: '#000,#fff', pink: '#311,#c88,#dc9,#fff',
  copper: '#000,#c85,#fc8', cool: '#0ff,#f0f', parula: '#352a87,#0f7,#f9fb0e', magma: '#000004,#721f81,#f1605d,#fcfdbf', viridis: '#440154,#21918c,#fde725',
  viridis2: '#440154,#21918c,#fde725', royal_gramma: '#0b0f9c,#b1f,#fa4,#ff8', royalgramma: '#0b0f9c,#b1f,#fa4,#ff8', nihfire: '#000,#408,#e30,#fd0,#fff',
  nih_fire: '#000,#408,#e30,#fd0,#fff', jet: '#008,#00f,#0ff,#ff0,#f00,#800', hsv: '#f00,#ff0,#0f0,#0ff,#00f,#f0f,#f00', rbw: '#00f,#fff,#f00',
  turbo: '#30123b,#28bbec,#a2fc3c,#fb8022,#7a0403', ge: '#000,#08a,#c0c,#fa0,#fff', tpac: '#00c,#0cc,#cc0,#c00', tbar: '#00c,#0cc,#cc0,#c00',
};

function ColormapIcon({ name, text }: { name: string; text: string }) {
  const key = name.slice('iconColormap'.length).toLowerCase();
  const colors = SWATCHES[key] ?? SWATCHES[text.toLowerCase()] ?? Object.entries(SWATCHES).find(([k]) => key.startsWith(k))?.[1] ?? '#888,#ddd';
  return <span className="menu-swatch" style={{ background: `linear-gradient(to right, ${colors})` }} />;
}
