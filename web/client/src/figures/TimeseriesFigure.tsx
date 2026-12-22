// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useMemo, useRef, useState, type KeyboardEvent, type PointerEvent as ReactPointerEvent } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { Figure, TimeseriesAnswer } from '../api/types';
import { Menu, type Place } from '../menu/Menu';
import { setSignalOptions, updateFigure } from '../state/figures';
import { copyView, flagChannels, getSelected, resetView, selectChannels, toggleChannel, viewChannels, viewRelated, zoomSelection, zoomTime } from '../state/links';
import { getState, setState, useStore, type SignalOptions } from '../state/store';
import { useTheme } from '../state/theme';
import { setTime, useTime } from '../state/time';
import { Icon } from '../text/Icon';
import { drawSignals, findChannel, getAxes, makeSignals, type Axes, type PlotColors, type Signals } from './draw_signals';
import { FigureError } from './FigureError';
import { getSignalMenu } from './signal_menu';
import { formatTime, getTimeUnit, getTimeWindow } from './time';
import { formatUnits } from './units';

function getColors(element: Element): PlotColors {
  const style = getComputedStyle(element);
  const get = (name: string) => style.getPropertyValue(`--plot-${name}`).trim();
  return {
    background: get('background'), axis: get('axis'), text: get('text'), grid: get('grid'), line: get('line'), selected: get('selected'), power: get('power'),
  };
}

/** Highest amplitude of the open figures, for the button "Uniform amplitude scale". */
const amplitudes = new Map<number, { modality: string; units: string; max: number }>();

function getAmplitude(figure: Figure, own: number, isUniform: boolean): number {
  if (!isUniform) return own;
  const open = new Set(getState().figures.map((f) => f.id));
  const others = [...amplitudes].filter(([id, a]) => open.has(id) && a.modality === figure.modality && a.units === figure.units);
  return Math.max(own, ...others.map(([, a]) => a.max));
}

export function TimeseriesFigure({ figure }: { figure: Figure }) {
  const options = useStore((s) => s.signalOptions[figure.id]!);
  const dataRevision = useStore((s) => s.dataRevision);
  const isUniform = useStore((s) => s.isUniform);
  const isZeroLine = useStore((s) => s.info?.isZeroLine ?? true);
  const isActive = useStore((s) => s.active === figure.id);
  const theme = useTheme((s) => s.theme);
  const box = useRef<HTMLDivElement>(null);
  const canvas = useRef<HTMLCanvasElement>(null);
  const cursor = useRef<HTMLDivElement>(null);
  const label = useRef<HTMLDivElement>(null);
  const [signals, setSignals] = useState<Signals | null>(null);
  const [error, setError] = useState('');
  const [size, setSize] = useState<[number, number]>([0, 0]);
  const [menu, setMenu] = useState<Place | null>(null);
  const closeMenu = useCallback(() => setMenu(null), []);
  // Shared by all the figures
  const zoom = useStore((s) => (figure.isStatic ? null : s.timeZoom));
  const interval = useStore((s) => (figure.isStatic ? null : s.timeSelection));
  const selectedChannels = useStore((s) => s.selectedChannels);
  const names = useMemo(() => (signals ? getSelected(signals.channels, selectedChannels) : []), [signals, selectedChannels]);

  // ===== DATA =====
  useEffect(() => {
    let isOpen = true;
    call<TimeseriesAnswer>('figure.timeseries', { id: figure.id }).then((answer) => {
      if (!isOpen) return;
      const channels = toList(answer.channels);
      const { figure: f, values } = answer;
      if (values.rows !== channels.length) throw new Error('The file changed: close this figure and open it again.');
      const next = makeSignals(channels, values.values, values.columns, f.timeStart, f.timeStop, formatUnits(f.units), answer.isGFP);
      amplitudes.set(f.id, { modality: f.modality, units: f.units, max: Math.max(...next.limits.map(Math.abs)) });
      setError('');
      setSignals(next);
      updateFigure({ ...f, timeStart: f.timeStart, timeStop: f.timeStop });
    }).catch((err: Error) => isOpen && setError(err.message));
    return () => {
      isOpen = false;
    };
  }, [figure.id, figure.file, figure.timeStart, figure.timeStop, dataRevision]);
  useEffect(() => () => void amplitudes.delete(figure.id), [figure.id]);

  // Field power for the time line
  useEffect(() => {
    const { overview } = getState();
    const isShown = isActive || overview === null || overview.figureId === figure.id;
    if (isShown && signals?.power && signals.nTime > 2) {
      setState({ overview: { figureId: figure.id, start: signals.timeStart, stop: signals.timeStop, power: signals.power } });
    }
  }, [isActive, signals, figure.id]);

  // ===== DRAW =====
  useEffect(() => {
    const observer = new ResizeObserver(([entry]) => setSize([Math.floor(entry!.contentRect.width), Math.floor(entry!.contentRect.height)]));
    observer.observe(box.current!);
    return () => observer.disconnect();
  }, []);

  const axes = useRef<Axes | null>(null);
  const placeCursor = useCallback(() => {
    const a = axes.current;
    if (!a || !cursor.current) return;
    const { time } = useTime.getState();
    const isVisible = time >= a.t1 - 1e-9 && time <= a.t2 + 1e-9 && !figure.isStatic;
    cursor.current.style.display = isVisible ? 'block' : 'none';
    cursor.current.style.top = `${a.top}px`;
    cursor.current.style.height = `${a.height}px`;
    cursor.current.style.transform = `translateX(${a.left + ((time - a.t1) / (a.t2 - a.t1)) * a.width}px)`;
    const window = getTimeWindow([figure]);
    if (label.current && window) {
      const unit = getTimeUnit(window);
      label.current.textContent = `${formatTime(time, unit)} ${unit.unit}`;
    }
  }, [figure]);

  useEffect(() => {
    if (!signals || size[0] === 0) return;
    const element = canvas.current!;
    const ratio = devicePixelRatio;
    element.width = Math.round(size[0] * ratio);
    element.height = Math.round(size[1] * ratio);
    const ctx = element.getContext('2d')!;
    ctx.scale(ratio, ratio);
    const max = getAmplitude(figure, Math.max(...signals.limits.map(Math.abs)), isUniform);
    axes.current = getAxes(signals, options, zoom, ...size, max);
    const selected = new Set(names.map((name) => signals.channels.indexOf(name)));
    drawSignals(ctx, signals, options, axes.current, getColors(element), selected, isZeroLine, size);
    placeCursor();
  }, [signals, size, options, zoom, names, isZeroLine, isUniform, theme, figure, placeCursor]);

  useEffect(() => useTime.subscribe(placeCursor), [placeCursor]);

  // ===== MOUSE =====
  const setOptions = (o: Partial<SignalOptions>) => setSignalOptions(figure.id, o);
  const getTime = (clientX: number) => {
    const a = axes.current!;
    const x = clientX - box.current!.getBoundingClientRect().left;
    return a.t1 + (Math.max(0, Math.min(1, (x - a.left) / a.width))) * (a.t2 - a.t1);
  };

  const onPointerDown = (e: ReactPointerEvent<HTMLDivElement>) => {
    const a = axes.current;
    if (!a || !signals || e.button !== 0 || (e.target as Element).closest('button')) return;
    const element = e.currentTarget;
    const rect = element.getBoundingClientRect();
    const [x, y] = [e.clientX - rect.left, e.clientY - rect.top];
    if (x < a.left || x > a.left + a.width || y < a.top || y > a.top + a.height) return;
    // Shift + click: zoom in the selection
    if (e.shiftKey && interval) {
      zoomSelection();
      return;
    }
    const xCursor = a.left + ((useTime.getState().time - a.t1) / (a.t2 - a.t1)) * a.width;
    const isCursor = Math.abs(x - xCursor) < 5;
    const tStart = getTime(e.clientX);
    let isMoved = false;
    element.setPointerCapture(e.pointerId);
    const move = (ev: PointerEvent) => {
      if (Math.abs(ev.clientX - e.clientX) > 3) isMoved = true;
      if (!isMoved) return;
      const t = getTime(ev.clientX);
      if (isCursor) setTime(t);
      else if (!figure.isStatic) setState({ timeSelection: [Math.min(tStart, t), Math.max(tStart, t)] });
    };
    element.addEventListener('pointermove', move);
    element.addEventListener('lostpointercapture', () => {
      element.removeEventListener('pointermove', move);
      if (isMoved) return;
      // Click: select a channel, and change the time
      const channel = findChannel(signals, a, x, y);
      if (channel !== null) toggleChannel(signals.channels[channel]!);
      setState({ timeSelection: null });
      setTime(tStart);
    }, { once: true });
  };

  const zoomRef = useRef<(e: WheelEvent) => void>(() => {});
  zoomRef.current = (e) => {
    const a = axes.current;
    if (!a || !signals) return;
    e.preventDefault();
    const n = Math.min(3, Math.abs(e.deltaMode === 0 ? e.deltaY / 50 : e.deltaY));
    const factor = e.deltaY < 0 ? 1 + n / 10 : 1 / (1 + n / 10);
    if (e.shiftKey || e.ctrlKey) {
      setOptions({ gain: options.gain * factor });
      return;
    }
    // The time under the mouse does not move
    const t = getTime(e.clientX);
    if (!figure.isStatic) zoomTime(t - (t - a.t1) / factor, t + (a.t2 - t) / factor);
  };
  useEffect(() => {
    const element = box.current!;
    const wheel = (e: WheelEvent) => zoomRef.current(e);
    element.addEventListener('wheel', wheel, { passive: false });
    return () => element.removeEventListener('wheel', wheel);
  }, []);

  // Same shortcuts as FigureKeyPressedCallback in figure_timeseries.m
  const isSome = names.length > 0 && names.length < (signals?.channels.length ?? 0);
  const onKeyDown = (e: KeyboardEvent) => {
    if (e.altKey || (e.target as Element).closest('.menu')) return;
    if (e.ctrlKey || e.metaKey) {
      if (e.key.toLowerCase() !== 's') return;
      void viewRelated(figure.id, 'results');
    } else if (e.key === '+') setOptions({ gain: options.gain * 1.1 });
    else if (e.key === '-') setOptions({ gain: options.gain / 1.1 });
    else if (e.key === '=' || e.key === '*') copyView(figure.id, e.key === '=');
    else if (e.key === 'Enter' && !(e.target as Element).closest('button')) {
      if (names.length > 0) void viewChannels(figure.id, names);
    } else if (e.key === 'Delete' || e.key === 'Backspace') {
      if (isSome) void flagChannels(figure.id, names, e.shiftKey ? 'only' : 'bad');
    } else if (e.key === 'Escape' && e.shiftKey) void flagChannels(figure.id, [], 'good');
    else if (e.key === 'Escape') {
      selectChannels([]);
      setState({ timeSelection: null });
    } else return;
    e.preventDefault();
    e.stopPropagation();
  };

  const a = axes.current;
  return (
    <div className="timeseries-figure" ref={box} tabIndex={-1} onPointerDown={onPointerDown} onKeyDown={onKeyDown}
      onDoubleClick={(e) => !(e.target as Element).closest('button') && resetView()}
      onContextMenu={(e) => {
        e.preventDefault();
        if (signals && !(e.target as Element).closest('button, .menu')) setMenu({ x: e.clientX, y: e.clientY });
      }}>
      <canvas ref={canvas} data-channels={signals?.channels.length} aria-label={`Recordings: ${figure.title}`} />
      <div className="figure-time" ref={label} />
      {names.length > 0 && <div className="figure-channels" title={names.join(', ')}>{names.join(', ')}</div>}
      {interval && a && <Interval interval={interval} axes={a} figure={figure} />}
      <div className="time-cursor" ref={cursor} />
      <div className="figure-buttons">
        <button type="button" title={options.isColumn ? 'Butterfly view' : 'Column view'} aria-label="Display mode" onClick={() => setOptions({ isColumn: !options.isColumn, gain: 1 })}><Icon name="iconTSDisplayMode" /></button>
        <button type="button" title="Flip the Y axis" aria-label="Flip the Y axis" aria-pressed={options.isFlipY} onClick={() => setOptions({ isFlipY: !options.isFlipY })}><Icon name="iconFlipY" /></button>
        <button type="button" title="Increase gain [+]" aria-label="Increase gain" onClick={() => setOptions({ gain: options.gain * 1.1 })}><Icon name="iconPlus" /></button>
        <button type="button" title="Decrease gain [-]" aria-label="Decrease gain" onClick={() => setOptions({ gain: options.gain / 1.1 })}><Icon name="iconMinus" /></button>
      </div>
      {!signals && !error && <div className="figure-wait"><span className="spinner" />Loading the recordings…</div>}
      {error && <FigureError message={error} />}
      {menu && signals && <Menu items={getSignalMenu(figure, options, signals.channels, names, interval !== null)} place={menu} onClose={closeMenu} />}
    </div>
  );
}

function Interval({ interval, axes, figure }: { interval: [number, number]; axes: Axes; figure: Figure }) {
  const getX = (t: number) => axes.left + ((Math.max(axes.t1, Math.min(axes.t2, t)) - axes.t1) / (axes.t2 - axes.t1)) * axes.width;
  const unit = getTimeUnit(getTimeWindow([figure])!);
  const [t1, t2] = interval;
  return (
    <div className="time-interval" style={{ left: getX(t1), width: getX(t2) - getX(t1), top: axes.top, height: axes.height }}>
      <span>{formatTime(t1, unit)} to {formatTime(t2, unit)} {unit.unit} ({formatTime(t2 - t1, unit)} {unit.unit})</span>
    </div>
  );
}
