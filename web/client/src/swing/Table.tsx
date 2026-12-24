// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useMemo, useRef, useState, type KeyboardEvent, type MouseEvent } from 'react';
import { toList } from '../api/decode';
import type { TableColumn } from '../api/types';
import { plainText } from '../text/parse_label';
import { components, getKey, getModifiers, sendEvent, type Component } from './components';
import { getFocus, getSelection } from './ListBox';

const ROW = 22;

/** Table that can be edited: channel file, for example. Only the visible rows are in the page. */
export function Table({ id, c }: { id: number; c: Component }) {
  const columns = useMemo(() => toList(c.columns as TableColumn | TableColumn[]), [c.columns]);
  const rows = useMemo(() => toList(c.rows as (string | boolean)[][]).map((row) => toList(row)), [c.rows]);
  const selected = toList(c.index as number | number[]);
  const [editing, setEditing] = useState<{ row: number; column: number } | null>(null);
  const [scroll, setScroll] = useState({ top: 0, height: 600 });
  const anchor = useRef(0);
  const focus = useRef(0);
  const [column, setColumn] = useState(0);
  const box = useRef<HTMLDivElement>(null);
  const isDisabled = c.enabled === false;
  const selection = new Set(selected);
  const first = Math.max(0, Math.floor(scroll.top / ROW) - 10);
  const last = Math.min(rows.length, Math.ceil((scroll.top + scroll.height) / ROW) + 10);

  // The current cell can be out of the page, or replaced by its editor
  const current = getFocus(selected, focus.current);
  const isCurrentShown = selected.length > 0 && current >= first && current < last && !(editing?.row === current && editing.column === column);

  const select = (next: number[], type: string, params: Record<string, unknown>) => {
    components.change(id, { index: next });
    sendEvent(id, type, { value: next, ...params });
  };
  const setCell = (row: number, column: number, value: string | boolean) => {
    components.change(id, { rows: rows.map((r, i) => (i === row ? r.map((v, k) => (k === column ? value : v)) : r)) });
    sendEvent(id, 'change', { value: { row, column, value } });
  };
  const getCell = (e: MouseEvent) => {
    const cell = (e.target as Element).closest<HTMLElement>('[data-row]');
    return cell ? { row: Number(cell.dataset.row), column: Number(cell.dataset.column) } : null;
  };
  const onMouse = (e: MouseEvent, button: number) => {
    const cell = getCell(e);
    if (!cell || isDisabled || (e.target as Element).closest('input, select')) return;
    const params = { button, clicks: Math.max(1, e.detail), index: cell.row, x: 0, y: 0, modifiers: getModifiers(e) };
    if (button === 3 && selection.has(cell.row)) {
      sendEvent(id, 'mouse', params);
      return;
    }
    if (e.detail > 1 && button === 1) return;
    if (!e.shiftKey) anchor.current = cell.row;
    focus.current = cell.row;
    setColumn(cell.column);
    select(getSelection(selected, anchor.current, cell.row, button === 1 && (e.ctrlKey || e.metaKey), button === 1 && e.shiftKey, true), 'mouse', params);
  };
  const show = (row: number) => {
    const element = box.current!;
    const top = row * ROW;
    if (top < element.scrollTop) element.scrollTop = top;
    else if (top + 2 * ROW > element.scrollTop + element.clientHeight) element.scrollTop = top + 2 * ROW - element.clientHeight;
  };
  useEffect(() => {
    if (c.reveal !== undefined && c.reveal >= 0) show(c.reveal);
  }, [c.reveal]);
  useEffect(() => {
    // The window can have another size later
    const element = box.current!;
    const observer = new ResizeObserver(() => element.clientHeight > 0 && setScroll({ top: element.scrollTop, height: element.clientHeight }));
    observer.observe(element);
    return () => observer.disconnect();
  }, []);
  const edit = (cell: { row: number; column: number }) => {
    const editor = columns[cell.column]?.editor;
    if (isDisabled || !editor || editor === 'none' || !rows[cell.row]) return;
    const value = rows[cell.row]![cell.column];
    if (editor === 'check') setCell(cell.row, cell.column, !(value === true || value === '1'));
    else setEditing(cell);
  };
  const onKeyDown = (e: KeyboardEvent) => {
    if (isDisabled || (e.target as Element).matches('input:not([type=checkbox]), select')) return;
    const from = getFocus(selected, focus.current);
    const step = { ArrowUp: -1, ArrowDown: 1, PageUp: -20, PageDown: 20, Home: -Infinity, End: Infinity }[e.key];
    if (step !== undefined && rows.length > 0) {
      const next = Math.max(0, Math.min(rows.length - 1, from + step));
      if (!e.shiftKey) anchor.current = next;
      focus.current = next;
      show(next);
      select(getSelection(selected, anchor.current, next, false, e.shiftKey, true), 'change', {});
    } else if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') {
      setColumn(Math.max(0, Math.min(columns.length - 1, column + (e.key === 'ArrowLeft' ? -1 : 1))));
    } else if (['Enter', 'F2'].includes(e.key) || (e.key === ' ' && columns[column]?.editor === 'check')) {
      edit({ row: from, column });
    } else if (e.key === 'a' && (e.ctrlKey || e.metaKey)) {
      select(rows.map((_, i) => i), 'change', {});
    } else {
      const key = getKey(e);
      if (!key || !toList(c.on).some((name) => name.startsWith('Key'))) return;
      sendEvent(id, 'key', key);
    }
    e.preventDefault();
    e.stopPropagation();
  };
  // The widths are proportional to the ones of Java, but the short values are always complete (names of the channels)
  const template = useMemo(() => {
    const getMinimum = (col: TableColumn, k: number) => {
      const length = rows.slice(0, 400).reduce((n, row) => Math.max(n, String(row[k] ?? '').length), plainText(col.title).length);
      const complete = 7.6 * length + 14;
      return Math.round(Math.max(28, Math.min(col.width, 220), complete <= 110 ? complete : 0));
    };
    const total = columns.reduce((sum, col) => sum + col.width, 0) || 1;
    return columns.map((col, k) => `minmax(${getMinimum(col, k)}px, ${(col.width / total).toFixed(3)}fr)`).join(' ');
  }, [columns, rows]);

  return (
    <div
      ref={box}
      className={`ui-table${isDisabled ? ' is-disabled' : ''}`} role="grid" tabIndex={isDisabled ? -1 : 0} aria-multiselectable aria-activedescendant={isCurrentShown ? `cell-${id}-${getFocus(selected, focus.current)}-${column}` : undefined} aria-rowcount={rows.length + 1} data-ui={id}
      style={{ '--columns': template } as React.CSSProperties}
      onScroll={(e) => {
        const { scrollTop: top, clientHeight: height } = e.currentTarget;
        // The cell that is edited leaves the page: keep its value first
        if (editing && (editing.row < Math.floor(top / ROW) - 10 || editing.row >= Math.ceil((top + height) / ROW) + 10)) (document.activeElement as HTMLElement | null)?.blur();
        setScroll({ top, height });
      }}
      onMouseDown={(e) => e.shiftKey && e.preventDefault()}
      onClick={(e) => onMouse(e, 1)}
      onDoubleClick={(e) => {
        const cell = getCell(e);
        if (cell && columns[cell.column]?.editor !== 'check') edit(cell);
      }}
      onContextMenu={(e) => {
        e.preventDefault();
        onMouse(e, 3);
      }}
      onKeyDown={onKeyDown}
    >
      <div className="ui-table-header" role="row" aria-rowindex={1}>{columns.map((col, k) => <span key={k} role="columnheader">{plainText(col.title)}</span>)}</div>
      <div style={{ height: first * ROW }} />
      {rows.slice(first, last).map((row, n) => {
        const i = first + n;
        return (
          <div key={i} className="ui-table-row" role="row" aria-rowindex={i + 2} aria-selected={selection.has(i)}>
            {columns.map((col, k) => {
              const value = row[k] ?? '';
              if (editing?.row === i && editing.column === k) {
                return (
                  <CellEditor
                    key={k} column={col} value={String(value)}
                    onClose={(next) => {
                      setEditing(null);
                      if (next !== null && next !== value) setCell(i, k, next);
                      box.current?.focus({ preventScroll: true });
                    }}
                  />
                );
              }
              return (
                <span key={k} role="gridcell" id={`cell-${id}-${i}-${k}`} className={k === column && selected.length > 0 && i === getFocus(selected, focus.current) ? 'is-current' : undefined} data-row={i} data-column={k} title={typeof value === 'string' && value.length > 12 ? value : undefined}>
                  {typeof value === 'boolean' || col.isCheck
                    ? <input type="checkbox" checked={value === true || value === '1'} tabIndex={-1} disabled={isDisabled || col.editor === 'none'} onChange={(e) => setCell(i, k, e.target.checked)} />
                    : value}
                </span>
              );
            })}
          </div>
        );
      })}
      <div style={{ height: (rows.length - last) * ROW }} />
    </div>
  );
}

function CellEditor({ column, value, onClose }: { column: TableColumn; value: string; onClose: (value: string | null) => void }) {
  const isClosed = useRef(false);
  const close = (next: string | null) => {
    if (isClosed.current) return;
    isClosed.current = true;
    onClose(next);
  };
  if (column.editor === 'list') {
    const values = toList(column.values);
    return (
      <select autoFocus defaultValue={value} onChange={(e) => close(e.target.value)} onBlur={() => close(null)} onKeyDown={(e) => e.key === 'Escape' && close(null)}>
        {!values.includes(value) && <option>{value}</option>}
        {values.map((v) => <option key={v}>{v}</option>)}
      </select>
    );
  }
  return (
    <input
      autoFocus type="text" defaultValue={value} spellCheck={false}
      onFocus={(e) => e.target.select()}
      onBlur={(e) => close(e.target.value)}
      onKeyDown={(e) => {
        if (e.key === 'Enter') close(e.currentTarget.value);
        else if (e.key === 'Escape') close(null);
        else return;
        e.preventDefault();
        e.stopPropagation();
      }}
    />
  );
}
