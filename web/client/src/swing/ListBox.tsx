// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useRef, type KeyboardEvent, type MouseEvent } from 'react';
import { toList } from '../api/decode';
import { Label } from '../text/Label';
import { plainText } from '../text/parse_label';
import { css, textColor } from '../text/text_color';
import { components, getKey, getModifiers, sendEvent, type Component } from './components';

/** Selection after a click, as in the lists of Java. */
export function getSelection(selected: number[], anchor: number, index: number, isCtrl: boolean, isShift: boolean, isMultiple: boolean): number[] {
  if (isMultiple && isShift) {
    const [a, b] = [Math.min(anchor, index), Math.max(anchor, index)];
    const range = Array.from({ length: b - a + 1 }, (_, i) => a + i);
    return isCtrl ? [...new Set([...selected, ...range])].sort((x, y) => x - y) : range;
  }
  if (isCtrl) {
    if (selected.includes(index)) return selected.filter((i) => i !== index);
    return isMultiple ? [...selected, index].sort((x, y) => x - y) : [index];
  }
  return [index];
}

/** Item where the arrows start: MATLAB can also change the selection. */
export const getFocus = (selected: number[], focus: number): number => (selected.includes(focus) ? focus : (selected.at(-1) ?? -1));

/** Next item that starts with this text, as in Java. The same letter several times: the next item with this letter. */
export function findText(texts: string[], typed: string, focus: number): number {
  const isRepeated = typed.length > 1 && [...typed].every((c) => c === typed[0]);
  const search = (isRepeated ? typed[0]! : typed).toLowerCase();
  // A longer text can still be the same item
  const first = Math.max(0, search.length > 1 ? focus : focus + 1);
  for (let i = 0; i < texts.length; i++) {
    const k = (first + i) % texts.length;
    if (texts[k]!.trim().toLowerCase().startsWith(search)) return k;
  }
  return -1;
}

/** Item to show: only when it changes. */
export function useReveal(box: React.RefObject<HTMLElement | null>, reveal: number | undefined, index: number | undefined): void {
  useEffect(() => {
    const i = reveal !== undefined && reveal >= 0 ? reveal : index;
    if (i !== undefined && i >= 0) box.current?.querySelector(`[data-index="${i}"]`)?.scrollIntoView({ block: 'nearest' });
  }, [box, reveal, index]);
}

/** Width of the check box in the lists of Java, in pixels: ToggleCheck in panel_ssp_selection.m */
const CHECK_WIDTH = 17;

export function ListBox({ id, c, name }: { id: number; c: Component; name?: string }) {
  const values = toList(c.values);
  const selected = toList(c.index as number | number[]);
  const anchor = useRef(0);
  const focus = useRef(0);
  const box = useRef<HTMLUListElement>(null);
  const typed = useRef({ text: '', time: 0 });
  const isDisabled = c.enabled === false;
  const selection = new Set(selected);
  useReveal(box, c.reveal, selected[0]);

  const select = (next: number[], type: string, params: Record<string, unknown>) => {
    components.change(id, { index: next });
    sendEvent(id, type, { value: next, ...params });
  };
  const onMouse = (e: MouseEvent, button: number) => {
    if (isDisabled) return;
    const item = (e.target as Element).closest<HTMLElement>('[data-index]');
    const index = item ? Number(item.dataset.index) : -1;
    // List of check boxes: Brainstorm changes the status only when x is on the box, see ToggleCheck in panel_ssp_selection.m
    const isBox = (e.target as Element).closest('.ui-list-check') !== null;
    const x = isBox ? 0 : Math.max(CHECK_WIDTH + 1, Math.round(e.clientX - e.currentTarget.getBoundingClientRect().left));
    const params = { button, clicks: Math.max(1, e.detail), index, x, y: 0, modifiers: getModifiers(e) };
    // Right click: on the selection, or on another item
    if (index < 0 || (button === 3 && selected.includes(index)) || (e.detail > 1 && button === 1)) {
      sendEvent(id, 'mouse', params);
      return;
    }
    const isCtrl = button === 1 && (e.ctrlKey || e.metaKey);
    const isShift = button === 1 && e.shiftKey;
    if (!isShift) anchor.current = index;
    focus.current = index;
    select(getSelection(selected, anchor.current, index, isCtrl, isShift, c.isMultiple ?? false), 'mouse', params);
  };
  const onKeyDown = (e: KeyboardEvent) => {
    if (isDisabled) return;
    const step = { ArrowUp: -1, ArrowDown: 1, PageUp: -10, PageDown: 10, Home: -Infinity, End: Infinity }[e.key];
    if (step !== undefined) {
      const last = values.length - 1;
      const next = Math.max(0, Math.min(last, getFocus(selected, focus.current) + step));
      e.preventDefault();
      e.stopPropagation();
      if (last < 0) return;
      if (!e.shiftKey) anchor.current = next;
      focus.current = next;
      select(getSelection(selected, anchor.current, next, false, e.shiftKey, c.isMultiple ?? false), 'change', {});
      // As in Java, the panel receives the key too: the list of the events goes to the previous or next event
      if (toList(c.on).some((name) => name.startsWith('KeyPressed'))) sendEvent(id, 'key', getKey(e)!);
      return;
    }
    if (c.isMultiple && e.key === 'a' && (e.ctrlKey || e.metaKey)) {
      e.preventDefault();
      e.stopPropagation();
      select(values.map((_, i) => i), 'change', {});
      return;
    }
    // Long lists: write the first letters
    if (/^[\p{L}\p{N}_]$/u.test(e.key) && !e.ctrlKey && !e.metaKey && !e.altKey) {
      typed.current = { text: e.timeStamp - typed.current.time < 1000 ? typed.current.text + e.key : e.key, time: e.timeStamp };
      const next = findText(values.map((v) => plainText(v.text)), typed.current.text, getFocus(selected, focus.current));
      if (next >= 0) {
        e.preventDefault();
        e.stopPropagation();
        anchor.current = next;
        focus.current = next;
        if (selected.length !== 1 || selected[0] !== next) select([next], 'change', {});
      }
    }
    const key = getKey(e);
    if (!key || !toList(c.on).some((name) => name.startsWith('Key'))) return;
    e.preventDefault();
    e.stopPropagation();
    sendEvent(id, 'key', key);
  };

  return (
    <ul
      ref={box} className={`ui-list${c.isWrap ? ' is-wrap' : ''}${isDisabled ? ' is-disabled' : ''}`} role="listbox" aria-label={name} tabIndex={isDisabled ? -1 : 0} aria-multiselectable={c.isMultiple} aria-activedescendant={selected.length > 0 ? `item-${id}-${getFocus(selected, focus.current)}` : undefined} data-ui={id}
      onMouseDown={(e) => e.shiftKey && e.preventDefault()}
      onClick={(e) => onMouse(e, 1)}
      onContextMenu={(e) => {
        e.preventDefault();
        onMouse(e, 3);
      }}
      onKeyDown={onKeyDown}
    >
      {values.map((item, i) => {
        // The clusters and the events have a color, and the name of the hotkey
        const { color } = item;
        const isBadge = c.renderer === 'BstClusterListRenderer' || c.renderer === 'BstColorListRenderer';
        return (
          <li key={i} id={`item-${id}-${i}`} role="option" aria-selected={selection.has(i)} aria-checked={item.check === undefined ? undefined : item.check > 0} aria-disabled={item.check === 2 || undefined} data-index={i}>
            {item.check !== undefined && <span className={`ui-list-check${item.check === 2 ? ' is-forced' : ''}`} title={item.check === 2 ? 'Always selected' : undefined}><span className={`menu-check${item.check > 0 ? ' is-checked' : ''}`} /></span>}
            {color && isBadge && <span className="ui-badge" style={{ background: css(color) }} />}
            <span className="ui-list-text" style={!isBadge && color ? { color: textColor(color) } : undefined}>{/^\s*<html>/i.test(item.text) ? <Label text={item.text} /> : item.text}</span>
            {item.comment && <span className="ui-list-note">{item.comment}</span>}
          </li>
        );
      })}
    </ul>
  );
}
