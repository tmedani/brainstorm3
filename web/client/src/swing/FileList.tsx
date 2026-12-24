// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useRef, useState, type DragEvent, type KeyboardEvent, type MouseEvent } from 'react';
import { toList } from '../api/decode';
import { Icon } from '../text/Icon';
import { Text } from '../text/Label';
import { DRAG_TYPE, getNodeIcon, getNodeStyle, readDragText, type TreeNode } from '../tree/model';
import { components, getKey, getModifiers, sendEvent, type Component } from './components';
import { getSelection, useReveal } from './ListBox';

/** List of files to process: the files are dropped here from the database explorer. */
export function FileList({ id, c }: { id: number; c: Component }) {
  const [isOver, setIsOver] = useState(false);
  const anchor = useRef(0);
  const nodes = toList(c.nodes);
  const selected = toList(c.index as number | number[]);
  const isDisabled = c.enabled === false;
  const selection = new Set(selected);
  const box = useRef<HTMLUListElement>(null);
  useReveal(box, undefined, selected.at(-1));
  const select = (index: number[], type: string, params: Record<string, unknown>) => {
    components.change(id, { index });
    sendEvent(id, type, { value: index, ...params });
  };
  const onMouse = (e: MouseEvent, button: number) => {
    if (isDisabled) return;
    const item = (e.target as Element).closest<HTMLElement>('[data-index]');
    const params = { button, clicks: Math.max(1, e.detail), x: 0, y: 0, modifiers: getModifiers(e) };
    if (!item) {
      select([], 'mouse', params);
      return;
    }
    const index = Number(item.dataset.index);
    if (!e.shiftKey) anchor.current = index;
    if (button === 3 && selected.includes(index)) sendEvent(id, 'mouse', params);
    else select(getSelection(selected, anchor.current, index, button === 1 && (e.ctrlKey || e.metaKey), button === 1 && e.shiftKey, true), 'mouse', params);
  };
  const onKeyDown = (e: KeyboardEvent) => {
    if (isDisabled) return;
    const step = { ArrowUp: -1, ArrowDown: 1, PageUp: -10, PageDown: 10, Home: -Infinity, End: Infinity }[e.key];
    if (step && nodes.length > 0) {
      const next = Math.max(0, Math.min(nodes.length - 1, (selected.at(-1) ?? -1) + step));
      anchor.current = next;
      select([next], 'change', {});
    } else if (e.key === 'a' && (e.ctrlKey || e.metaKey)) {
      select(nodes.map((_, i) => i), 'change', {});
    } else if (e.key === 'Delete' || e.key === 'Backspace') {
      sendEvent(id, 'key', getKey(e)!);
    } else return;
    e.preventDefault();
    e.stopPropagation();
  };
  const onDrop = (e: DragEvent) => {
    e.preventDefault();
    setIsOver(false);
    if (isDisabled) return;
    const ids = readDragText(e.dataTransfer.getData(DRAG_TYPE));
    if (ids) sendEvent(id, 'drop', { ids });
  };
  return (
    <ul
      ref={box} aria-activedescendant={selected.length > 0 ? `file-${id}-${selected.at(-1)}` : undefined}
      className={`ui-list ui-files${isOver ? ' is-over' : ''}${isDisabled ? ' is-disabled' : ''}`} role="listbox" aria-label="Files to process" aria-multiselectable tabIndex={isDisabled ? -1 : 0} data-ui={id}
      onClick={(e) => onMouse(e, 1)}
      onContextMenu={(e) => {
        e.preventDefault();
        onMouse(e, 3);
      }}
      onKeyDown={onKeyDown}
      onDragOver={(e) => {
        if (isDisabled || !e.dataTransfer.types.includes(DRAG_TYPE)) return;
        e.preventDefault();
        e.dataTransfer.dropEffect = 'copy';
        setIsOver(true);
      }}
      onDragLeave={(e) => !e.currentTarget.contains(e.relatedTarget as Node) && setIsOver(false)}
      onDrop={onDrop}
    >
      {nodes.length === 0 && <li className="ui-files-empty" aria-hidden="true">Drag files or folders here from the database explorer.</li>}
      {nodes.map((n, i) => {
        const node: TreeNode = { ...n, id: '', parent: null, children: [], isMarked: false, isLazy: false };
        const icon = getNodeIcon(node, false);
        return (
          <li key={i} id={`file-${id}-${i}`} role="option" aria-selected={selection.has(i)} data-index={i}>
            {icon && <span className="tree-icon"><Icon name={icon} />{node.isBad && <span className="tree-bad"><Icon name="iconModifBad" /></span>}</span>}
            <span className="ui-list-text"><Text text={getNodeStyle(node).text} /></span>
          </li>
        );
      })}
    </ul>
  );
}
