// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useLayoutEffect, useRef, useState, type CSSProperties } from 'react';
import { applyLayout, desk, isPlacedByUser, refreshWeights } from '../state/desk';
import { getState, useStore } from '../state/store';
import { getNewBox, keepTitle } from './desk';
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
  const manager = useStore((s) => s.manager);
  const places = useStore((s) => s.places);
  const weights = useStore((s) => s.weights);
  const front = useStore((s) => s.front);
  const box = useRef<HTMLDivElement>(null);
  const [size, setSize] = useState({ width: desk.width, height: desk.height });
  useLayoutEffect(() => {
    const element = box.current!;
    desk.element = element;
    const update = () => {
      desk.width = element.clientWidth;
      desk.height = element.clientHeight;
      setSize({ width: desk.width, height: desk.height });
      // Another shape of the page: other rows and columns
      clearTimeout(timer);
      timer = window.setTimeout(() => void refreshWeights(), 300);
    };
    let timer = 0;
    const observer = new ResizeObserver(update);
    observer.observe(element);
    update();
    // The page opens: MATLAB knows the selected layout, and the figures that are open. Here, their sizes can be measured
    const layout = getState().info?.layout;
    if (layout) applyLayout(layout, true);
    return () => {
      observer.disconnect();
      clearTimeout(timer);
    };
  }, []);
  const columns = getColumns(Math.max(1, figures.length), size.width, size.height);
  const isFree = places !== null || isPlacedByUser(manager);
  const isWeighted = !isFree && weights !== null && figures.some((h) => weights[h]);
  const getStyle = (h: number, i: number): CSSProperties | undefined => {
    if (maximized !== null) return undefined;
    // The figures of the scripts have no weight: over the others, as on the desktop
    if (isWeighted && weights[h]) {
      const { x, y, width, height } = weights[h]!;
      return { left: `${100 * x}%`, top: `${100 * y}%`, width: `calc(${100 * width}% - ${x + width < 0.999 ? 6 : 0}px)`, height: `calc(${100 * height}% - ${y + height < 0.999 ? 6 : 0}px)` };
    }
    if (!isFree && !isWeighted) return undefined;
    const { x, y, width, height } = keepTitle(places?.[h] ?? getNewBox(i, size), size);
    return { left: x, top: y, width, height, zIndex: 1 + front.indexOf(h) };
  };
  const type = maximized !== null ? ' is-maximized' : isFree || isWeighted ? ' is-free' : '';
  return (
    <main className="desk">
      <div className={`figures${type}`} ref={box} style={type === ' is-free' ? undefined : { gridTemplateColumns: `repeat(${columns}, minmax(0, 1fr))` }}>
        {figures.length === 0 && (
          <div className="desk-empty">
            <p>No figure is open.</p>
            <p>Double-click on a file in the database explorer, or right-click for all the actions.</p>
          </div>
        )}
        {figures.map((h, i) => <FigureWindow key={h} h={h} isHidden={maximized !== null && maximized !== h} style={getStyle(h, i)} />)}
      </div>
    </main>
  );
}
