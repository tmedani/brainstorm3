// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { CSSProperties, ReactNode } from 'react';
import type { UiPosition } from '../api/types';
import { components, type Component } from './components';

type Render = (id: number) => ReactNode;

const isShown = (id: number) => components.get(id)?.visible !== false;
const getWords = (position: UiPosition | undefined) => (typeof position === 'string' ? position.split(/\s+/) : []);

/** Places the children of a panel, as the layout of the same name in Java. */
export function renderChildren(panel: Component, render: Render): ReactNode {
  const children = panel.children.filter((id) => components.get(id));
  switch (panel.layout?.type) {
    case 'RiverLayout': return <River panel={panel} ids={children} render={render} />;
    case 'BorderLayout': return <Border panel={panel} ids={children} render={render} />;
    case 'GridBagLayout': return <GridBag ids={children.filter(isShown)} render={render} />;
    case 'GridLayout': return <Grid panel={panel} ids={children.filter(isShown)} render={render} />;
    case 'BoxLayout': return <div className={`ui-box${panel.layout.isVertical ? ' is-vertical' : ''}`}>{children.map(render)}</div>;
    case 'CardLayout': {
      const current = children.find((id) => components.get(id)!.position === panel.layout!.current) ?? children[0];
      return current === undefined ? null : <div className="ui-card">{render(current)}</div>;
    }
    default: return <div className="ui-flow">{children.map(render)}</div>;
  }
}

// ===== RIVER =====
export interface Segment {
  ids: number[];
  isFill: boolean;
}
export interface Row {
  segments: Segment[];
  align: 'left' | 'center' | 'right';
  isParagraph: boolean;
  isFill: boolean;
}

/** Lines of a RiverLayout: "br" new line, "p" new paragraph, "tab" next column, "hfill"/"vfill" use the available space. */
export function getRiverRows(items: { id: number; position: UiPosition | undefined }[]): Row[] {
  const rows: Row[] = [];
  let align: Row['align'] = 'left';
  for (const { id, position } of items) {
    const words = getWords(position);
    if (rows.length === 0 || words.includes('br') || words.includes('p')) {
      rows.push({ segments: [{ ids: [], isFill: false }], align: 'left', isParagraph: rows.length > 0 && words.includes('p'), isFill: false });
      // The alignment is kept until the next one
      if (words.includes('left')) align = 'left';
    }
    const row = rows.at(-1)!;
    for (const name of ['left', 'center', 'right'] as const) if (words.includes(name)) align = name;
    row.align = align;
    if (words.includes('tab')) row.segments.push({ ids: [], isFill: false });
    const segment = row.segments.at(-1)!;
    segment.ids.push(id);
    if (words.includes('hfill')) segment.isFill = true;
    if (words.includes('vfill')) row.isFill = true;
  }
  return rows;
}

function River({ panel, ids, render }: { panel: Component; ids: number[]; render: Render }) {
  // The hidden controls keep the line and the column of the next ones
  const rows = getRiverRows(ids.map((id) => ({ id, position: components.get(id)!.position }))).filter((row) => row.segments.some((s) => s.ids.some(isShown)));
  const nColumns = Math.max(1, ...rows.map((r) => r.segments.length));
  const [hgap = 10, vgap = 5] = panel.layout!.gaps ?? [];
  const insets = panel.layout!.insets;
  const columns = Array.from({ length: nColumns }, (_, i) => {
    if (i === nColumns - 1) return 'minmax(0, 1fr)';
    return rows.some((r) => r.segments.length > i + 1 && r.segments[i]!.isFill) ? 'minmax(0, 1fr)' : 'max-content';
  });
  const style: CSSProperties = {
    gridTemplateColumns: columns.join(' '),
    gridTemplateRows: rows.map((r) => (r.isFill ? 'minmax(0, 1fr)' : 'auto')).join(' '),
    columnGap: Math.max(hgap, 5), rowGap: Math.max(vgap, 2),
    padding: insets && insets.map((v) => `${Math.min(v, 12)}px`).join(' '),
  };
  return (
    <div className={`ui-river${rows.some((r) => r.isFill) ? ' is-filling' : ''}`} style={style}>
      {rows.map((row, i) => row.segments.map((segment, k) => {
        const isLast = k === row.segments.length - 1;
        return (
          <div
            key={`${i}-${k}`} className={`ui-segment is-${row.align}${row.isParagraph ? ' is-paragraph' : ''}${row.isFill ? ' is-filling' : ''}`}
            style={{ gridColumn: `${k + 1} / ${isLast ? -1 : k + 2}`, gridRow: i + 1, columnGap: Math.max(hgap, 2) }}
          >
            {segment.ids.map((id) => {
              const words = getWords(components.get(id)!.position);
              return words.includes('hfill') || words.includes('vfill')
                ? <div key={id} className={`ui-slot${words.includes('hfill') ? ' is-wide' : ''}${words.includes('vfill') ? ' is-high' : ''}`} hidden={!isShown(id)}>{render(id)}</div> : render(id);
            })}
          </div>
        );
      }))}
    </div>
  );
}

// ===== BORDER =====
const AREAS: Record<string, string> = { North: 'north', South: 'south', East: 'east', West: 'west', Center: 'center', First: 'north', Last: 'south', Before: 'west', After: 'east' };

function Border({ panel, ids, render }: { panel: Component; ids: number[]; render: Render }) {
  const [hgap = 0, vgap = 0] = panel.layout!.gaps ?? [];
  return (
    <div className="ui-border" style={{ columnGap: hgap, rowGap: vgap }}>
      {ids.map((id) => {
        const { position } = components.get(id)!;
        return <div key={id} className={`ui-area is-${(typeof position === 'string' && AREAS[position]) || 'center'}`} hidden={!isShown(id)}>{render(id)}</div>;
      })}
    </div>
  );
}

// ===== GRIDS =====
function Grid({ panel, ids, render }: { panel: Component; ids: number[]; render: Render }) {
  const { rows = 1, cols = 0 } = panel.layout!;
  const columns = rows > 0 ? Math.ceil(ids.length / rows) : cols;
  return <div className="ui-grid" style={{ gridTemplateColumns: `repeat(${Math.max(1, columns)}, minmax(0, 1fr))` }}>{ids.map(render)}</div>;
}

// Constants of java.awt.GridBagConstraints: position in the cell
const ANCHORS: Record<number, [string, string]> = {
  10: ['center', 'center'], 11: ['center', 'start'], 12: ['end', 'start'], 13: ['end', 'center'], 14: ['end', 'end'], 15: ['center', 'end'], 16: ['start', 'end'],
  17: ['start', 'center'], 18: ['start', 'start'],
};

function GridBag({ ids, render }: { ids: number[]; render: Render }) {
  const columns: number[] = [];
  const rows: number[] = [];
  let x = 0;
  let y = 0;
  const cells = ids.map((id) => {
    const p = components.get(id)!.position;
    if (!p || typeof p === 'string') return { id, style: {} };
    const column = p.x >= 0 ? p.x : x;
    const row = p.y >= 0 ? p.y : y;
    x = column + Math.max(1, p.width);
    y = row;
    // Large cells do not decide the size of a column
    if (p.width === 1) columns[column] = Math.max(columns[column] ?? 0, p.weightx);
    if (p.height === 1) rows[row] = Math.max(rows[row] ?? 0, p.weighty);
    const isWide = p.fill === 1 || p.fill === 2;
    const isHigh = p.fill === 1 || p.fill === 3;
    const [justify, align] = ANCHORS[p.anchor] ?? ANCHORS[10]!;
    const style: CSSProperties = {
      gridColumn: `${column + 1} / ${p.width < 1 ? -1 : `span ${p.width}`}`,
      gridRow: `${row + 1} / span ${Math.max(1, p.height)}`,
      justifySelf: isWide ? 'stretch' : justify,
      alignSelf: isHigh ? 'stretch' : align,
      padding: p.insets?.map((v) => `${v}px`).join(' '),
    };
    return { id, style };
  });
  // Without any weight, everything stays together in the center
  const template = (weights: number[]) => Array.from(weights, (w) => (w ? `minmax(min-content, ${w}fr)` : 'auto')).join(' ');
  return (
    <div className="ui-gridbag" style={{ gridTemplateColumns: template(columns), gridTemplateRows: template(rows), justifyContent: columns.some((w) => w) ? undefined : 'center' }}>
      {cells.map(({ id, style }) => <div key={id} className="ui-cell" style={style}>{render(id)}</div>)}
    </div>
  );
}
