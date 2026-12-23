// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useLayoutEffect, useRef, useState } from 'react';
import { useStore } from '../state/store';
import { FigureWindow } from './FigureWindow';

/** Number of columns that gives figures with a shape close to 4:3. */
export function getColumns(n: number, width: number, height: number): number {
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
            <p>Double-click on a file in the database explorer, or right-click for all the actions.</p>
          </div>
        )}
        {figures.map((h) => <FigureWindow key={h} h={h} isHidden={maximized !== null && maximized !== h} />)}
      </div>
    </main>
  );
}
