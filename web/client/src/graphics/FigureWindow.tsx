// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState, type CSSProperties, type KeyboardEvent, type PointerEvent, type WheelEvent } from 'react';
import type { Camera } from '../api/types';
import { startChange, toFront } from '../state/desk';
import { closeFigure, graphics, sendFigureEvent, toggleMaximized, useFigureVersion } from '../state/drawing';
import { isWaiting } from '../state/input';
import { useStore } from '../state/store';
import { useDisplay } from '../state/display';
import { useTheme } from '../state/theme';
import { Icon } from '../text/Icon';
import { panCamera, rollCamera, rotateCamera, zoomCamera } from './camera';
import { getAxesView, type PlotTheme } from './canvas2d';
import { Controls, Toolbar } from './Controls';
import { HANDLES } from './desk';
import { ClickCounter, getMatlabKey, getModifierNames } from './keys';
import { getFigureSize } from './layout';
import type { GraphicObject } from './objects';
import { getBackground, Painter } from './painter';
import { findAxes, findObject } from './pick';
import { isWebGL, onGraphicsRestored } from './scene3d';

const CURSORS: Record<string, string> = {
  arrow: 'default', cross: 'crosshair', crosshair: 'crosshair', fullcross: 'crosshair', fullcrosshair: 'crosshair', hand: 'pointer', watch: 'progress', ibeam: 'text',
  top: 'ns-resize', bottom: 'ns-resize', left: 'ew-resize', right: 'ew-resize', fleur: 'move', custom: 'crosshair', topl: 'nwse-resize', botr: 'nwse-resize', topr: 'nesw-resize', botl: 'nesw-resize',
};

function readTheme(): PlotTheme {
  const style = getComputedStyle(document.documentElement);
  const get = (name: string) => style.getPropertyValue(`--plot-${name}`).trim();
  return { background: get('background'), empty: get('empty'), axis: get('axis'), text: get('text'), grid: get('grid'), line: get('line') };
}

const repaints = new Set<() => void>();
onGraphicsRestored(() => repaints.forEach((repaint) => repaint()));

/** Icon of the title bar */
function getIcon(figure: GraphicObject): string {
  const tag = figure.str('tag');
  const icons: Record<string, string> = {
    DataTimeSeries: 'iconTSDisplay', ResultsTimeSeries: 'iconTSDisplay', Topography: 'iconTopography', '3DViz': 'iconCortex', MriViewer: 'iconMri', Timefreq: 'iconTimefreq',
    Spectrum: 'iconSpectrum', Pac: 'iconPac', Connect: 'iconConnect1', Image: 'iconImage',
  };
  return icons[tag] ?? 'iconTSDisplay';
}

export function FigureWindow({ h, isHidden, style }: { h: number; isHidden: boolean; style: CSSProperties | undefined }) {
  const version = useFigureVersion(h);
  const isActive = useStore((s) => s.active === h);
  const isMaximized = useStore((s) => s.maximized === h);
  const figure = graphics.get(h);
  if (!figure) return null;
  const title = figure.str('name');
  return (
    <section className={`figure${isActive ? ' is-active' : ''}`} hidden={isHidden} aria-label={title} data-figure={h} style={style} onPointerDownCapture={() => toFront(h)}>
      <header className="figure-title" onPointerDown={(e) => startChange(e, h, 'move')} onDoubleClick={() => toggleMaximized(h)}>
        <Icon name={getIcon(figure)} />
        <span title={title}>{title}</span>
        <button type="button" onClick={() => toggleMaximized(h)} title={isMaximized ? 'Restore' : 'Maximize'} aria-label={isMaximized ? 'Restore' : 'Maximize'}>
          <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d={isMaximized ? 'M3.5 3.5V1.5h7v7h-2M1.5 3.5h7v7h-7z' : 'M1.5 1.5h9v9h-9z'} fill="none" stroke="currentColor" strokeWidth="1.2" /></svg>
        </button>
        <button type="button" onClick={() => closeFigure(h)} title="Close" aria-label="Close">
          <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" fill="none" stroke="currentColor" strokeWidth="1.3" /></svg>
        </button>
      </header>
      <Toolbar figure={figure} />
      <FigureContent figure={figure} version={version} isHidden={isHidden} />
      {!isMaximized && HANDLES.map((handle) => <div key={handle} className={`figure-border is-${handle}`} onPointerDown={(e) => startChange(e, h, handle)} />)}
    </section>
  );
}

interface Drag {
  pointerId: number;
  /** Position of the mouse, in the figure */
  x: number;
  y: number;
  startX: number;
  startY: number;
  button: number;
  axes: GraphicObject | undefined;
  /** 3D view moved by the page */
  move: 'rotate' | 'pan' | null;
  isMoved: boolean;
}

function FigureContent({ figure, version, isHidden }: { figure: GraphicObject; version: number; isHidden: boolean }) {
  const { h } = figure;
  const box = useRef<HTMLDivElement>(null);
  const canvas = useRef<HTMLCanvasElement>(null);
  const painter = useMemo(() => new Painter(graphics, h), [h]);
  const theme = useTheme((s) => s.theme);
  const plotTheme = useMemo(() => {
    void theme;
    return readTheme();
  }, [theme]);
  const [isComplete, setIsComplete] = useState(true);
  const [ratio, setRatio] = useState(devicePixelRatio);
  // The first size is the one of MATLAB: the figure appears with the size of the page
  const [isPlaced, setIsPlaced] = useState(false);
  const frame = useRef(0);
  const { width, height } = getFigureSize(figure);

  const paint = useCallback(() => {
    cancelAnimationFrame(frame.current);
    frame.current = requestAnimationFrame(() => {
      const element = canvas.current;
      const current = graphics.get(h);
      if (!element || !current) return;
      const size = getFigureSize(current);
      const w = Math.max(1, Math.round(size.width * ratio));
      const hh = Math.max(1, Math.round(size.height * ratio));
      if (element.width !== w) element.width = w;
      if (element.height !== hh) element.height = hh;
      element.style.width = `${size.width}px`;
      element.style.height = `${size.height}px`;
      painter.quality = useDisplay.getState().quality;
      setIsComplete(painter.draw(element.getContext('2d')!, plotTheme, ratio));
    });
  }, [h, painter, plotTheme, ratio]);

  const drag = useRef<Drag | null>(null);
  /** Cameras known by MATLAB when the page moved them */
  const oldCameras = useRef(new Map<number, Camera>());
  useLayoutEffect(() => {
    // MATLAB answered: its cameras are the right ones, except during a movement
    if (!drag.current?.move && !isWaiting(`camera-${h}`)) {
      for (const axes of painter.cameras.keys()) if (graphics.get(axes)?.axes?.camera !== oldCameras.current.get(axes)) painter.cameras.delete(axes);
    }
    if (!isHidden) paint();
  }, [version, paint, isHidden, h, painter]);
  useEffect(() => {
    repaints.add(paint);
    // The texts are drawn again with the font of the page
    void document.fonts.ready.then(paint);
    return () => {
      repaints.delete(paint);
      cancelAnimationFrame(frame.current);
    };
  }, [paint]);
  useEffect(() => () => painter.dispose(), [painter]);
  useEffect(() => {
    const media = matchMedia(`(resolution: ${ratio}dppx)`);
    const update = () => setRatio(devicePixelRatio);
    media.addEventListener('change', update);
    return () => media.removeEventListener('change', update);
  }, [ratio]);

  // Size of the figure
  useEffect(() => {
    if (isHidden) return;
    const element = box.current!;
    let last = '';
    let timer = 0;
    const send = () => {
      const size = { width: Math.floor(element.clientWidth), height: Math.floor(element.clientHeight) };
      const key = `${size.width} ${size.height}`;
      if (size.width < 20 || size.height < 20 || key === last) return;
      last = key;
      sendFigureEvent(h, 'resize', size, 'resize');
    };
    const observer = new ResizeObserver(() => {
      clearTimeout(timer);
      timer = window.setTimeout(send, last === '' ? 0 : 120);
    });
    observer.observe(element);
    // Two pages with different sizes: MATLAB uses the size of the page in front
    const onFocus = () => {
      const current = graphics.get(h);
      if (!current) return;
      const size = getFigureSize(current);
      if (Math.abs(element.clientWidth - size.width) > 1 || Math.abs(element.clientHeight - size.height) > 1) last = '';
      send();
    };
    addEventListener('focus', onFocus);
    return () => {
      removeEventListener('focus', onFocus);
      observer.disconnect();
      clearTimeout(timer);
    };
  }, [h, isHidden]);
  useEffect(() => {
    if (isPlaced) return;
    const element = box.current!;
    if (Math.abs(element.clientWidth - width) <= 1 && Math.abs(element.clientHeight - height) <= 1) setIsPlaced(true);
    // MATLAB is busy: better with the wrong size than nothing
    const timer = setTimeout(() => setIsPlaced(true), 1500);
    return () => clearTimeout(timer);
  }, [isPlaced, width, height]);

  // ===== MOUSE =====
  const getPoint = (e: { clientX: number; clientY: number }) => {
    const r = canvas.current!.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  };
  /** The first pixel of MATLAB is 1, from the left and from the bottom */
  const toMatlab = ({ x, y }: { x: number; y: number }) => ({ x: x + 1, y: getFigureSize(graphics.get(h) ?? figure).height - y });
  const getCamera = (axes: GraphicObject): Camera => painter.cameras.get(axes.h) ?? axes.axes!.camera!;
  const sendCamera = (axes: GraphicObject) => {
    const camera = painter.cameras.get(axes.h);
    if (camera) sendFigureEvent(h, 'camera', { axes: axes.h, camera }, 'camera');
  };
  const setCamera = (axes: GraphicObject, camera: Camera) => {
    if (axes.axes?.camera) oldCameras.current.set(axes.h, axes.axes.camera);
    painter.cameras.set(axes.h, camera);
    paint();
  };

  const counter = useRef(new ClickCounter());
  const onPointerDown = (e: PointerEvent) => {
    if (e.target !== canvas.current || drag.current) return;
    box.current!.focus({ preventScroll: true });
    e.currentTarget.setPointerCapture(e.pointerId);
    const point = getPoint(e);
    const clicks = counter.current.press(point.x, point.y, e.button, e.timeStamp);
    const axes = findAxes(graphics, figure, point.x, point.y);
    const mode = axes?.axes?.drag;
    const isPlain = e.button === 0 && !e.ctrlKey && !e.metaKey;
    // Middle button or Shift: move the view, same as in figure_3d.m
    const isPan = (e.button === 1 || (isPlain && e.shiftKey)) && mode !== 'matlab';
    const move = !axes?.axes?.is3D || !mode || mode === 'matlab' || clicks > 1 ? null : isPan ? 'pan' : isPlain && mode !== 'none' ? mode : null;
    drag.current = { ...point, pointerId: e.pointerId, startX: point.x, startY: point.y, button: e.button, axes, move, isMoved: false };
    let object = h;
    if (axes?.axes) {
      const view = getAxesView(graphics, axes, height, null);
      object = findObject(canvas.current!.getContext('2d')!, view, axes.axes.is3D ? getCamera(axes) : null, point.x, point.y).h;
    }
    sendFigureEvent(h, 'down', { ...toMatlab(point), button: e.button + 1, clicks, modifiers: getModifierNames(e), axes: axes?.h ?? [], object });
  };

  const onPointerMove = (e: PointerEvent) => {
    const d = drag.current;
    if (!d || d.pointerId !== e.pointerId) return;
    const point = getPoint(e);
    const dx = point.x - d.x;
    const dy = point.y - d.y;
    const isFar = (p: { x: number; y: number }) => Math.hypot(p.x - d.startX, p.y - d.startY) >= 2;
    if (!d.isMoved && !isFar(point)) return;
    if (!d.isMoved && !d.move) {
      // The first movement is never replaced by the next ones: the rectangles of selection start there
      const first = (e.nativeEvent.getCoalescedEvents?.() ?? []).map(getPoint).find(isFar) ?? point;
      sendFigureEvent(h, 'move', { ...toMatlab(first), modifiers: getModifierNames(e) });
    }
    d.isMoved = true;
    counter.current.reset();
    d.x = point.x;
    d.y = point.y;
    if (!d.move || !d.axes) {
      sendFigureEvent(h, 'move', { ...toMatlab(point), modifiers: getModifierNames(e) }, 'move');
      return;
    }
    const { axes } = d;
    let camera = getCamera(axes);
    if (d.move === 'pan') camera = panCamera(camera, dx, dy, getAxesView(graphics, axes, height, null).scale.box);
    else {
      // Five areas, same as FigureMouseMoveCallback in figure_3d.m
      const mx = 0.3 * dx;
      const my = -0.3 * dy;
      const fromBottom = 1 - point.y / height;
      const fromLeft = point.x / width;
      if (fromBottom < 0.25) camera = rotateCamera(rollCamera(camera, mx), 0, -my);
      else if (fromBottom > 0.75) camera = rotateCamera(rollCamera(camera, -mx), 0, -my);
      else if (fromLeft < 0.25) camera = rotateCamera(rollCamera(camera, -my), -mx, 0);
      else if (fromLeft > 0.75) camera = rotateCamera(rollCamera(camera, my), -mx, 0);
      else camera = rotateCamera(camera, -mx, -my);
    }
    setCamera(axes, camera);
  };

  const onPointerUp = (e: PointerEvent) => {
    const d = drag.current;
    if (!d || d.pointerId !== e.pointerId || d.button !== e.button) return;
    finishDrag(d, getPoint(e), getModifierNames(e));
  };
  /** The system took the mouse or the finger (change of window, zoom...): same as when the button is released at the last position */
  const onPointerLost = (e: PointerEvent) => {
    const d = drag.current;
    if (d && d.pointerId === e.pointerId) finishDrag(d, d, []);
  };
  const finishDrag = (d: Drag, position: { x: number; y: number }, modifiers: string[]) => {
    drag.current = null;
    const point = toMatlab(position);
    if (d.move && d.isMoved && d.axes) {
      // The view was moved by the page: MATLAB only needs to know that the mouse moved
      sendCamera(d.axes);
      sendFigureEvent(h, 'move', { ...toMatlab({ x: d.startX, y: d.startY }), modifiers });
    }
    sendFigureEvent(h, 'up', { ...point, button: d.button + 1, modifiers });
  };

  const wheel = useRef(0);
  const onWheel = (e: WheelEvent) => {
    if (e.target !== canvas.current) return;
    // The touch pads send many small movements
    wheel.current += e.deltaMode === 0 ? e.deltaY / 100 : e.deltaY / 3;
    const count = Math.trunc(Math.abs(e.deltaY) >= 40 && e.deltaMode === 0 ? Math.sign(wheel.current) * Math.max(1, Math.round(Math.abs(wheel.current))) : wheel.current);
    if (count === 0) return;
    wheel.current = 0;
    const point = getPoint(e);
    const axes = findAxes(graphics, figure, point.x, point.y);
    const isSpecial = e.shiftKey || e.ctrlKey || e.metaKey;
    if (axes?.axes?.isWheel && !isSpecial) {
      setCamera(axes, zoomCamera(getCamera(axes), count < 0 ? 1 - count / 20 : 1 / (1 + count / 20)));
      sendCamera(axes);
      return;
    }
    sendFigureEvent(h, 'wheel', { ...toMatlab(point), count, modifiers: getModifierNames(e), axes: axes?.h ?? [] }, 'wheel');
  };
  // React cannot prevent the zoom of the page
  useEffect(() => {
    const element = box.current!;
    const prevent = (e: Event) => e.target === canvas.current && e.preventDefault();
    element.addEventListener('wheel', prevent, { passive: false });
    return () => element.removeEventListener('wheel', prevent);
  }, []);

  const pointer = CURSORS[figure.str('pointer')] ?? 'default';
  return (
    <div
      ref={box} className="figure-content" tabIndex={0} style={{ background: getBackground(graphics, figure, plotTheme), cursor: pointer, visibility: isPlaced ? undefined : 'hidden' }}
      onPointerDown={onPointerDown} onPointerMove={onPointerMove} onPointerUp={onPointerUp} onWheel={onWheel}
      onPointerCancel={onPointerLost} onLostPointerCapture={onPointerLost}
      onContextMenu={(e) => e.preventDefault()}
      onMouseDown={(e) => e.button === 1 && e.preventDefault()}
      onKeyUp={(e) => sendKey(figure, e, 'keyup')}
    >
      <canvas ref={canvas} />
      <Controls figure={figure} />
      {!isComplete && (
        <div className="figure-note" role="alert">
          {isWebGL() ? (
            <>
              <p>The 3D graphics of the browser stopped. Trying again...</p>
              <p>If this message stays, reload this page: your figures and your data stay open in MATLAB.</p>
            </>
          ) : (
            <>
              <p>This browser has no 3D graphics (WebGL).</p>
              <p>Turn on “Use graphics acceleration when available” in the settings of the browser and reload this page, or open it with another browser.</p>
            </>
          )}
        </div>
      )}
    </div>
  );
}

// ===== KEYBOARD =====
type AnyKeyboardEvent = KeyboardEvent | globalThis.KeyboardEvent;

function sendKey(figure: GraphicObject, e: AnyKeyboardEvent, type: 'key' | 'keyup'): boolean {
  if (type === 'keyup' && !figure.get('keyreleasefcn') && !figure.get('windowkeyreleasefcn')) return false;
  const key = getMatlabKey(e);
  if (!key) return false;
  // Key that stays pressed: MATLAB does not receive more events than it can process
  sendFigureEvent(figure.h, type, { ...key, modifiers: getModifierNames(e) }, 'repeat' in e && e.repeat ? `key-${key.key}` : undefined);
  return true;
}

/** Shortcuts of the active figure: also when the mouse is in the panels, as on the desktop. */
export function onFigureKey(e: globalThis.KeyboardEvent, active: number | null): void {
  const target = e.target as Element;
  if (e.defaultPrevented || target.closest('input:not([type=range], [type=checkbox], [type=radio]), textarea, select, dialog, .menu, .tree, .ui-window')) return;
  const focused = target.closest<HTMLElement>('[data-figure]')?.dataset.figure;
  const figure = graphics.get(focused ? Number(focused) : (active ?? 0));
  if (!figure) return;
  // Keys of the controls of the page
  if (target.matches('button, input, [role=tab]') && [' ', 'Enter'].includes(e.key)) return;
  if (target.matches('input[type=range], [role=tab]') && e.key.startsWith('Arrow')) return;
  const isCopy = (e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'c' && String(getSelection()) !== '';
  if (isCopy || (e.ctrlKey && e.shiftKey && /^[a-z]$/i.test(e.key))) return;
  if (sendKey(figure, e, 'key')) e.preventDefault();
}
