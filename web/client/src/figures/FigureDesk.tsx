// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useLayoutEffect, useRef, useState } from 'react';
import type { Figure } from '../api/types';
import { closeFigure } from '../state/actions';
import { setState, useStore } from '../state/store';
import { Icon } from '../text/Icon';
import { SurfaceFigure } from './SurfaceFigure';
import { TimeLine } from './TimeLine';
import { TimeseriesFigure } from './TimeseriesFigure';

/** Number of columns that gives figures with a shape close to 4:3. */
function getColumns(n: number, width: number, height: number): number {
  let best = 1;
  let min = Infinity;
  for (let columns = 1; columns <= n; columns++) {
    const ratio = width / columns / (height / Math.ceil(n / columns));
    const empty = columns * Math.ceil(n / columns) - n;
    const cost = Math.abs(Math.log(ratio / 1.4)) + 0.15 * empty;
    if (cost < min) {
      min = cost;
      best = columns;
    }
  }
  return best;
}

export function FigureDesk() {
  const figures = useStore((s) => s.figures);
  const maximized = useStore((s) => s.maximized);
  const box = useRef<HTMLDivElement>(null);
  const [columns, setColumns] = useState(1);
  useLayoutEffect(() => {
    const element = box.current!;
    const update = () => setColumns(getColumns(Math.max(1, figures.length), element.clientWidth, element.clientHeight));
    const observer = new ResizeObserver(update);
    observer.observe(element);
    update();
    return () => observer.disconnect();
  }, [figures.length]);
  return (
    <main className="desk">
      <div className={`figures${maximized !== null ? ' is-maximized' : ''}`} ref={box} style={{ gridTemplateColumns: `repeat(${columns}, minmax(0, 1fr))` }}>
        {figures.length === 0 && (
          <div className="desk-empty">
            <p>No figure is open.</p>
            <p>Double-click on recordings or sources in the database explorer, or right-click for all the actions.</p>
          </div>
        )}
        {figures.map((f) => <FigureWindow key={f.id} figure={f} isHidden={maximized !== null && maximized !== f.id} />)}
      </div>
      <TimeLine />
    </main>
  );
}

function FigureWindow({ figure, isHidden }: { figure: Figure; isHidden: boolean }) {
  const isActive = useStore((s) => s.active === figure.id);
  const isMaximized = useStore((s) => s.maximized === figure.id);
  const box = useRef<HTMLElement>(null);
  const select = () => setState({ active: figure.id, tab: figure.kind === 'surface' ? 'surface' : 'record' });
  const maximize = () => setState({ maximized: isMaximized ? null : figure.id });
  return (
    <section
      ref={box} className={`figure${isActive ? ' is-active' : ''}`} hidden={isHidden} aria-label={figure.title} data-figure={figure.id}
      onPointerDownCapture={() => {
        if (!isActive) select();
        // The keyboard shortcuts of this figure
        box.current?.querySelector<HTMLElement>('.surface-figure, .timeseries-figure')?.focus({ preventScroll: true });
      }}
    >
      <header className="figure-title" onDoubleClick={maximize}>
        <Icon name={figure.kind === 'surface' ? (figure.surfaceType === 'Scalp' ? 'iconScalp' : 'iconCortex') : 'iconTSDisplay'} />
        <span title={figure.title}>{figure.title}</span>
        <button type="button" onClick={maximize} title={isMaximized ? 'Restore' : 'Maximize'} aria-label={isMaximized ? 'Restore' : 'Maximize'}>
          <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d={isMaximized ? 'M3.5 3.5V1.5h7v7h-2M1.5 3.5h7v7h-7z' : 'M1.5 1.5h9v9h-9z'} fill="none" stroke="currentColor" strokeWidth="1.2" /></svg>
        </button>
        <button type="button" onClick={() => closeFigure(figure.id)} title="Close" aria-label="Close">
          <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" fill="none" stroke="currentColor" strokeWidth="1.3" /></svg>
        </button>
      </header>
      <div className="figure-content">
        {figure.kind === 'surface' ? <SurfaceFigure figure={figure} /> : <TimeseriesFigure figure={figure} />}
      </div>
    </section>
  );
}
