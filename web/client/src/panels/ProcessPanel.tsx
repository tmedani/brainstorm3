// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useState, type DragEvent } from 'react';
import type { FileType } from '../api/types';
import { openProcessWindow, setProcessNodes } from '../state/actions';
import { setState, useStore } from '../state/store';
import { Icon } from '../text/Icon';
import { DRAG_TYPE } from '../tree/Explorer';
import { getNodeIcon, getNodeStyle } from '../tree/model';

const TYPES: { type: FileType; icon: string; title: string; name: string }[] = [
  { type: 'data', icon: 'iconEegList', title: 'Process recordings', name: 'Data' },
  { type: 'results', icon: 'iconResultList', title: 'Process sources', name: 'Sources' },
  { type: 'timefreq', icon: 'iconTimefreqList', title: 'Process time-frequency', name: 'Time-freq' },
  { type: 'matrix', icon: 'iconMatrixList', title: 'Process matrix', name: 'Matrix' },
];

export function ProcessPanel() {
  const ids = useStore((s) => s.processIds);
  const files = useStore((s) => s.processFiles);
  const type = useStore((s) => s.processType);
  const tree = useStore((s) => s.tree);
  const selection = useStore((s) => s.selection);
  const [isOver, setIsOver] = useState(false);

  const add = (list: string[]) => void setProcessNodes([...new Set([...ids, ...list])]);
  const onDrop = (e: DragEvent) => {
    e.preventDefault();
    setIsOver(false);
    const text = e.dataTransfer.getData(DRAG_TYPE);
    if (text) add(JSON.parse(text));
  };
  return (
    <section className="process-panel" aria-label="Processes">
      <div className="process-types" role="radiogroup" aria-label="Type of files">
        {TYPES.map((t) => (
          <button key={t.type} type="button" className="tool-button is-toggle" role="radio" aria-checked={type === t.type} aria-pressed={type === t.type} title={t.title} aria-label={t.title} onClick={() => setState({ processType: t.type })}>
            <Icon name={t.icon} />
          </button>
        ))}
        <span className="spacer" />
        <button type="button" className="run-button" onClick={() => void openProcessWindow()} title="Start: select the process to run on these files">RUN</button>
      </div>
      <fieldset
        className={`group process-files${isOver ? ' is-over' : ''}`}
        onDragOver={(e) => {
          if (!e.dataTransfer.types.includes(DRAG_TYPE)) return;
          e.preventDefault();
          e.dataTransfer.dropEffect = 'copy';
          setIsOver(true);
        }}
        onDragLeave={(e) => !e.currentTarget.contains(e.relatedTarget as Node) && setIsOver(false)}
        onDrop={onDrop}
      >
        <legend>Files to process: {TYPES.find((t) => t.type === type)!.name} [{files[type].length}]</legend>
        {ids.length === 0 && <p className="process-empty">Drag files or folders here from the database explorer.</p>}
        <ul>
          {ids.map((id) => {
            const node = tree.nodes.get(id);
            const icon = node && getNodeIcon(node, false);
            return (
              <li key={id}>
                {icon && <Icon name={icon} />}
                <span>{node ? getNodeStyle(node).text : 'This file was removed from the database'}</span>
                <button type="button" aria-label="Remove from the list" title="Remove from the list" onClick={() => void setProcessNodes(ids.filter((i) => i !== id))}>×</button>
              </li>
            );
          })}
        </ul>
        <div className="process-actions">
          <button type="button" className="link-button" disabled={selection.length === 0} onClick={() => add(selection)}>Add the selection</button>
          <button type="button" className="link-button" disabled={ids.length === 0} onClick={() => void setProcessNodes([])}>Clear list</button>
        </div>
      </fieldset>
      <div className="process-tabs">
        <div className="tabs" role="tablist">
          <button type="button" role="tab" aria-selected="true">Process1</button>
          <button type="button" role="tab" aria-selected="false" disabled title="Not available in the browser yet">Process2</button>
        </div>
      </div>
    </section>
  );
}
