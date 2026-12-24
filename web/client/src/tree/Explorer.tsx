// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState, type DragEvent, type KeyboardEvent, type MouseEvent } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { ExplorerMode, MenuItem } from '../api/types';
import { Menu } from '../menu/Menu';
import type { Place } from '../menu/place';
import { openNode, renameNode, search, selectNodes, setMode, setNodeOpen, setProtocol } from '../state/actions';
import { run } from '../state/messages';
import { getState, setState, useStore } from '../state/store';
import { Icon } from '../text/Icon';
import { Text } from '../text/Label';
import { plainText } from '../text/parse_label';
import { canMove, canRename, DRAG_TYPE, getNodeIcon, getNodeStyle, getRows, readDragText, restrictSelection, toDragText, type TreeNode, type TreeRow } from './model';

export const ROW_HEIGHT = 22;

const MODES: { mode: ExplorerMode; icon: string; title: string }[] = [
  { mode: 'Subjects', icon: 'iconSubjectDB', title: 'Anatomy' },
  { mode: 'StudiesSubj', icon: 'iconStudyDBSubj', title: 'Functional data (sorted by subjects)' },
  { mode: 'StudiesCond', icon: 'iconStudyDBCond', title: 'Functional data (sorted by conditions)' },
];

export function Explorer() {
  const protocols = useStore((s) => s.protocols);
  const iProtocol = useStore((s) => s.iProtocol);
  const mode = useStore((s) => s.mode);
  const isReadOnly = useStore((s) => s.isReadOnly);
  return (
    <section className="explorer" aria-label="Database explorer">
      <select className="protocol-list" aria-label="Protocol" value={iProtocol} onChange={(e) => void setProtocol(Number(e.target.value))}>
        {protocols.length === 0 && <option value={0}>No protocol</option>}
        {protocols.map((p) => <option key={p.index} value={p.index}>{p.name}</option>)}
      </select>
      <div className="explorer-tools">
        {MODES.map((m) => (
          <button key={m.mode} type="button" className="tool-button is-toggle" aria-pressed={mode === m.mode} title={m.title} aria-label={m.title} onClick={() => void setMode(m.mode)}>
            <Icon name={m.icon} />
          </button>
        ))}
        <span className="spacer" />
        {isReadOnly && <span className="read-only" title="You do not have the right to write in the folder of this protocol">Read-only</span>}
        <button type="button" className="tool-button" title="Search database" aria-label="Search database" aria-haspopup="menu" onClick={() => void search('menu')}><Icon name="iconZoom" /></button>
      </div>
      <SearchTabs />
      <TreeView />
    </section>
  );
}

/** Same as in panel_protocols.m: one tab for each search, the first one shows all the files. */
function SearchTabs() {
  const searches = useStore((s) => s.searches);
  const iSearch = useStore((s) => s.iSearch);
  if (searches.length === 0) return null;
  return (
    <div className="tabs search-tabs" role="tablist" aria-label="Searches">
      {searches.map((name, i) => (
        <span
          key={i} role="tab" aria-selected={i === iSearch} tabIndex={0} onClick={() => void search('select', i)}
          onKeyDown={(e) => e.key === 'Enter' && e.target === e.currentTarget && void search('select', i)}
          onContextMenu={(e) => {
            e.preventDefault();
            if (i > 0) void search('tabmenu', i);
          }}
        >
          {name}
          {i > 0 && (
            <button type="button" aria-label={`Close the search ${name}`} title="Close search" onClick={(e) => {
              e.stopPropagation();
              void search('close', i);
            }}>×</button>
          )}
        </span>
      ))}
    </div>
  );
}

function TreeView() {
  const tree = useStore((s) => s.tree);
  const opened = useStore((s) => s.opened);
  const selection = useStore((s) => s.selection);
  const editing = useStore((s) => s.editing);
  const rows = useMemo(() => getRows(tree, opened), [tree, opened]);
  const selected = useMemo(() => new Set(selection), [selection]);
  const box = useRef<HTMLDivElement>(null);
  const anchor = useRef<string | null>(null);
  const [view, setView] = useState({ top: 0, height: 600 });
  const [menu, setMenu] = useState<{ place: Place; items: Promise<MenuItem[]> } | null>(null);
  const closeMenu = useCallback(() => {
    setMenu(null);
    box.current?.focus({ preventScroll: true });
  }, []);
  const context = useStore((s) => s.context);
  // The menus of another protocol cannot be used anymore
  useEffect(() => setMenu(null), [context]);
  const isReadOnly = useStore((s) => s.isReadOnly);
  const dragged = useRef<string[]>([]);
  const over = useRef<string | null>(null);
  const timer = useRef(0);
  const [target, setTarget] = useState<string | null>(null);
  useEffect(() => () => clearTimeout(timer.current), []);
  const cursor = selection.at(-1);
  const iCursor = rows.findIndex((r) => r.node.id === cursor);

  useLayoutEffect(() => {
    const element = box.current!;
    const observer = new ResizeObserver(() => setView({ top: element.scrollTop, height: element.clientHeight }));
    observer.observe(element);
    return () => observer.disconnect();
  }, []);

  // Keep the selected node visible
  useEffect(() => {
    const element = box.current!;
    if (iCursor < 0) return;
    const top = iCursor * ROW_HEIGHT;
    if (top < element.scrollTop) element.scrollTop = top;
    else if (top + ROW_HEIGHT > element.scrollTop + element.clientHeight) element.scrollTop = top + ROW_HEIGHT - element.clientHeight;
  }, [iCursor, cursor]);

  const click = (e: MouseEvent, node: TreeNode) => {
    box.current?.focus({ preventScroll: true });
    if (e.shiftKey && anchor.current) {
      const i1 = rows.findIndex((r) => r.node.id === anchor.current);
      const i2 = rows.findIndex((r) => r.node === node);
      const range = rows.slice(Math.min(i1, i2), Math.max(i1, i2) + 1).map((r) => r.node);
      // The cursor stays on the last node
      selectNodes(restrictSelection(i1 <= i2 ? range : range.reverse(), node).map((n) => n.id));
      return;
    }
    anchor.current = node.id;
    if (e.ctrlKey || e.metaKey) {
      const nodes = selection.filter((id) => id !== node.id).map((id) => tree.nodes.get(id)!);
      selectNodes(selected.has(node.id) ? nodes.map((n) => n.id) : restrictSelection([...nodes, node], node).map((n) => n.id));
      return;
    }
    // Already selected: nothing to do in MATLAB, but this is a new click
    selectNodes([node.id], selection.length !== 1 || cursor !== node.id);
  };

  const showMenu = (ids: string[], place: Place) =>
    setMenu({ place, items: call<{ items: MenuItem[] }>('menu.tree', { ids }).then((r) => toList(r.items)) });

  const openMenu = (e: MouseEvent, node: TreeNode) => {
    e.preventDefault();
    if (node.type === 'loading') return;
    let ids = selection;
    if (!selected.has(node.id)) {
      ids = [node.id];
      anchor.current = node.id;
    }
    selectNodes(ids, false);
    showMenu(ids, { x: e.clientX, y: e.clientY });
  };

  const moveCursor = (i: number) => {
    const row = rows[Math.max(0, Math.min(rows.length - 1, i))];
    if (!row) return;
    anchor.current = row.node.id;
    selectNodes([row.node.id]);
  };

  const onKeyDown = (e: KeyboardEvent) => {
    if (e.target !== box.current) return;
    const row = rows[iCursor];
    const isControl = e.ctrlKey || e.metaKey;
    const page = Math.max(1, Math.floor(view.height / ROW_HEIGHT) - 1);
    switch (isControl ? `Ctrl+${e.key.toLowerCase()}` : e.key) {
      case 'ArrowDown': moveCursor(iCursor + 1); break;
      case 'ArrowUp': moveCursor(iCursor < 0 ? 0 : iCursor - 1); break;
      case 'PageDown': moveCursor(iCursor + page); break;
      case 'PageUp': moveCursor(iCursor - page); break;
      case 'Home': moveCursor(0); break;
      case 'End': moveCursor(rows.length - 1); break;
      case 'ArrowRight':
        if (row?.hasChildren && !row.isOpen) setNodeOpen(row.node.id, true);
        else if (row?.isOpen) moveCursor(iCursor + 1);
        break;
      case 'ArrowLeft':
        if (row?.isOpen) setNodeOpen(row.node.id, false);
        else if (row?.node.parent) moveCursor(rows.findIndex((r) => r.node === row.node.parent));
        break;
      case 'Enter':
      case ' ': if (selection[0]) openNode(selection[0]); break;
      case 'F2': if (row && canRename(row.node)) setState({ editing: row.node.id }); break;
      case 'F5': void run(call('tree.refresh'), 'Database explorer'); break;
      case 'Delete':
      case 'Backspace': if (selection.length > 0) void run(call('tree.delete', { ids: selection }), 'Delete'); break;
      case 'Ctrl+c': if (selection.length > 0) void run(call('tree.copy', { ids: selection }), 'Copy'); break;
      case 'Ctrl+x': if (selection.length > 0) void run(call('tree.cut', { ids: selection }), 'Cut'); break;
      case 'Ctrl+v': if (selection.length > 0) void run(call('tree.paste', { ids: selection }), 'Paste'); break;
      case 'ContextMenu':
        if (row) {
          const { left, top } = box.current!.getBoundingClientRect();
          showMenu(selection, { x: left + 40, y: top + (iCursor + 1) * ROW_HEIGHT - view.top });
        }
        break;
      default: return;
    }
    e.preventDefault();
    e.stopPropagation();
  };

  const onDragStart = (e: DragEvent, node: TreeNode) => {
    const ids = selected.has(node.id) ? selection : [node.id];
    selectNodes(ids, false);
    e.dataTransfer.setData(DRAG_TYPE, toDragText(ids));
    e.dataTransfer.effectAllowed = 'copyMove';
    dragged.current = ids;
  };

  // Files dropped on another folder: moved. A closed folder opens after a short time.
  const stopDrag = () => {
    clearTimeout(timer.current);
    over.current = null;
    setTarget(null);
  };
  const getDragged = () => dragged.current.map((id) => tree.nodes.get(id)).filter((node) => node !== undefined);
  const isMove = (e: DragEvent, node: TreeNode) => !isReadOnly && e.dataTransfer.types.includes(DRAG_TYPE) && canMove(getDragged(), node);
  const onDragOver = (e: DragEvent, node: TreeNode) => {
    const isPossible = isMove(e, node);
    if (isPossible) {
      e.preventDefault();
      e.dataTransfer.dropEffect = 'move';
    }
    if (over.current === node.id) return;
    stopDrag();
    over.current = node.id;
    if (isPossible) setTarget(node.id);
    if (e.dataTransfer.types.includes(DRAG_TYPE) && (node.children.length > 0 || node.isLazy) && !opened.has(node.id)) timer.current = window.setTimeout(() => setNodeOpen(node.id, true), 800);
  };
  const onDrop = (e: DragEvent, node: TreeNode) => {
    e.preventDefault();
    stopDrag();
    const ids = readDragText(e.dataTransfer.getData(DRAG_TYPE));
    if (ids?.join() === dragged.current.join() && isMove(e, node)) void run(call('tree.move', { ids, id: node.id }), 'Move');
  };

  const first = Math.max(0, Math.floor(view.top / ROW_HEIGHT) - 10);
  const last = Math.min(rows.length, Math.ceil((view.top + view.height) / ROW_HEIGHT) + 10);
  return (
    <div
      className="tree" role="tree" aria-label="Files of the protocol" aria-multiselectable="true" tabIndex={0} ref={box}
      aria-activedescendant={iCursor >= first && iCursor < last ? `node-${iCursor}` : undefined}
      onKeyDown={onKeyDown}
      onDragLeave={(e) => !e.currentTarget.contains(e.relatedTarget as Node) && stopDrag()}
      onDragEnd={stopDrag}
      onScroll={(e) => setView({ top: e.currentTarget.scrollTop, height: e.currentTarget.clientHeight })}
      onContextMenu={(e) => e.preventDefault()}
    >
      {rows.length === 0 && <p className="tree-empty">This database is empty. Create a protocol with the menu File &gt; New protocol.</p>}
      <div style={{ height: rows.length * ROW_HEIGHT, position: 'relative' }}>
        {rows.slice(first, last).map((row, i) => (
          <Row
            key={row.node.id} row={row} index={first + i} isSelected={selected.has(row.node.id)} isEditing={editing === row.node.id}
            isTarget={target === row.node.id} onClick={click} onMenu={openMenu} onDragStart={onDragStart} onDragOver={onDragOver} onDrop={onDrop}
          />
        ))}
      </div>
      {menu && <Menu items={menu.items} place={menu.place} onClose={closeMenu} />}
    </div>
  );
}

interface RowProps {
  row: TreeRow;
  index: number;
  isSelected: boolean;
  isEditing: boolean;
  onClick: (e: MouseEvent, node: TreeNode) => void;
  onMenu: (e: MouseEvent, node: TreeNode) => void;
  onDragStart: (e: DragEvent, node: TreeNode) => void;
  onDragOver: (e: DragEvent, node: TreeNode) => void;
  onDrop: (e: DragEvent, node: TreeNode) => void;
  /** The files are moved to this folder */
  isTarget: boolean;
}

const INDENT = 20;

function Row({ row, index, isSelected, isEditing, isTarget, onClick, onMenu, onDragStart, onDragOver, onDrop }: RowProps) {
  const { node, depth, hasChildren, isOpen, isLast, lines } = row;
  const icon = getNodeIcon(node, isOpen);
  const style = getNodeStyle(node);
  const left = depth * INDENT;
  return (
    <div
      id={`node-${index}`} className={`tree-row${isSelected ? ' is-selected' : ''}${isTarget ? ' is-target' : ''}`} style={{ top: index * ROW_HEIGHT }}
      role="treeitem" aria-level={depth + 1} aria-selected={isSelected} aria-expanded={hasChildren ? isOpen : undefined}
      draggable={!isEditing && node.type !== 'loading'}
      onDragStart={(e) => onDragStart(e, node)}
      onDragOver={(e) => onDragOver(e, node)}
      onDrop={(e) => onDrop(e, node)}
      onClick={(e) => onClick(e, node)}
      onDoubleClick={() => !isEditing && openNode(node.id)}
      onContextMenu={(e) => onMenu(e, node)}
    >
      {lines.map((isLine, i) => isLine && <span key={i} className="tree-line" style={{ left: (i + 1) * INDENT - 9 }} />)}
      {depth > 0 && <span className={`tree-line is-branch${isLast ? ' is-last' : ''}`} style={{ left: left - 9 }} />}
      {hasChildren && depth > 0 && (
        <button
          type="button" className={`tree-arrow${isOpen ? ' is-open' : ''}`} style={{ left: left - 16 }} tabIndex={-1} aria-hidden="true"
          // The keyboard stays in the tree: without this, the key Delete does nothing after a click here
          onMouseDown={(e) => e.preventDefault()}
          onClick={(e) => {
            e.stopPropagation();
            e.currentTarget.closest<HTMLElement>('.tree')?.focus({ preventScroll: true });
            setNodeOpen(node.id, !isOpen);
          }}
          onDoubleClick={(e) => e.stopPropagation()}
        />
      )}
      <span className="tree-content" style={{ marginLeft: left + 4 }}>
        {icon && <span className="tree-icon"><Icon name={icon} />{node.isBad && <span className="tree-bad"><Icon name="iconModifBad" /></span>}</span>}
        {isEditing ? <NameEditor node={node} /> : (
          <span className={`tree-name${style.isItalic ? ' is-italic' : ''}${style.isUnderlined ? ' is-underlined' : ''}${style.isGreen ? ' is-green' : ''}`} title={plainText(style.text)}><Text text={style.text} /></span>
        )}
      </span>
    </div>
  );
}

function NameEditor({ node }: { node: TreeNode }) {
  // Without the tags of the search results
  const [name, setName] = useState(() => plainText(node.name));
  const isDone = useRef(false);
  const input = useRef<HTMLInputElement>(null);
  useEffect(() => {
    // Without any movement of the tree
    input.current!.focus({ preventScroll: true });
    input.current!.select();
  }, []);
  const finish = (isSaved: boolean) => {
    if (isDone.current) return;
    isDone.current = true;
    if (isSaved && name !== plainText(node.name)) void renameNode(node.id, name);
    else setState({ editing: null });
    if (getState().editing === null) document.querySelector<HTMLElement>('.tree')?.focus({ preventScroll: true });
  };
  return (
    <input
      className="tree-editor" value={name} ref={input} aria-label="New name"
      onChange={(e) => setName(e.target.value)}
      onBlur={() => finish(true)}
      onClick={(e) => e.stopPropagation()}
      onKeyDown={(e) => {
        e.stopPropagation();
        if (e.key === 'Enter') finish(true);
        else if (e.key === 'Escape') finish(false);
      }}
    />
  );
}
