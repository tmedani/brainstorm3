// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useMemo, useRef, useState, type PointerEvent as ReactPointerEvent } from 'react';
import { setPage } from '../state/actions';
import { useStore } from '../state/store';
import { getSpeed, setTime, SPEEDS, togglePlay, useTime } from '../state/time';
import { getLimits, reduceSignal } from './reduce';
import { formatTick, getTicks, getTimeWindow } from './time';

const HEIGHT = 30;

/** Time line shared by all the figures: field power of the recordings, cursor, movie. */
export function TimeLine() {
  const figures = useStore((s) => s.figures);
  const overview = useStore((s) => s.overview);
  const isPlaying = useTime((s) => s.isPlaying);
  useTime((s) => s.speed);
  const window = useMemo(() => getTimeWindow(figures), [figures]);
  const box = useRef<HTMLDivElement>(null);
  const cursor = useRef<HTMLDivElement>(null);
  const [width, setWidth] = useState(0);
  const [start, stop] = window ? (window.isRaw ? [window.fullStart, window.fullStop] : [window.start, window.stop]) : [0, 1];
  const isOpen = window !== null;

  useEffect(() => {
    if (!box.current) return;
    const observer = new ResizeObserver(([entry]) => setWidth(entry!.contentRect.width));
    observer.observe(box.current);
    return () => observer.disconnect();
  }, [isOpen]);

  useEffect(() => {
    const place = () => {
      if (cursor.current) cursor.current.style.transform = `translateX(${((useTime.getState().time - start) / (stop - start)) * width}px)`;
    };
    place();
    return useTime.subscribe(place);
  }, [start, stop, width]);

  // Field power of the active recordings
  const path = useMemo(() => {
    if (!overview || width < 10) return '';
    const { power } = overview;
    const x1 = ((overview.start - start) / (stop - start)) * width;
    const x2 = ((overview.stop - start) / (stop - start)) * width;
    const points = new Uint32Array(2 * Math.ceil(width) + 4);
    const n = reduceSignal(power, 1, 0, 0, power.length - 1, Math.max(1, Math.ceil(x2 - x1)), points);
    const max = getLimits(power)[1] || 1;
    const line = Array.from(points.subarray(0, n), (i) =>
      `${(x1 + (i / (power.length - 1)) * (x2 - x1)).toFixed(1)} ${(HEIGHT - (power[i]! / max) * (HEIGHT - 4)).toFixed(1)}`);
    return `M${x1} ${HEIGHT}L${line.join('L')}L${x2} ${HEIGHT}Z`;
  }, [overview, start, stop, width]);

  if (!window) return null;
  const ticks = getTicks(start, stop, Math.max(2, Math.floor(width / 80)));
  const page = window.isRaw ? [((window.start - start) / (stop - start)) * 100, ((window.stop - window.start) / (stop - start)) * 100] : null;

  const onPointerDown = (e: ReactPointerEvent<HTMLDivElement>) => {
    if (e.button !== 0) return;
    const element = e.currentTarget;
    const rect = element.getBoundingClientRect();
    const getTime = (x: number) => start + Math.max(0, Math.min(1, (x - rect.left) / rect.width)) * (stop - start);
    const t = getTime(e.clientX);
    if (window.isRaw && (t < window.start || t > window.stop)) {
      void setPage(t - (window.stop - window.start) / 2).then(() => setTime(t));
      return;
    }
    setTime(t);
    element.setPointerCapture(e.pointerId);
    const move = (ev: PointerEvent) => setTime(getTime(ev.clientX));
    element.addEventListener('pointermove', move);
    element.addEventListener('lostpointercapture', () => element.removeEventListener('pointermove', move), { once: true });
  };

  return (
    <div className="timeline">
      <button type="button" className="timeline-play" onClick={togglePlay} aria-label={isPlaying ? 'Pause' : 'Play'} title={isPlaying ? 'Pause' : 'Play the movie of all the figures'}>
        <svg width="14" height="14" viewBox="0 0 14 14" aria-hidden="true"><path d={isPlaying ? 'M3 2h3v10H3zM8 2h3v10H8z' : 'M3 1.5v11l9-5.5z'} fill="currentColor" /></svg>
      </button>
      <select className="timeline-speed" aria-label="Speed of the movie" title="Speed of the movie" value={getSpeed(window)} onChange={(e) => useTime.setState({ speed: Number(e.target.value) })}>
        {SPEEDS.map((s) => <option key={s} value={s}>{s === 1 ? 'Real time' : `1/${Math.round(1 / s)}`}</option>)}
      </select>
      <div className="timeline-axis" ref={box} onPointerDown={onPointerDown}>
        {page && <div className="timeline-page" style={{ left: `${page[0]}%`, width: `max(3px, ${page[1]}%)` }} />}
        <svg width={width} height={HEIGHT} aria-hidden="true"><path d={path} className="timeline-power" /></svg>
        {ticks.map((t) => <span key={t} className="timeline-tick" style={{ left: `${((t - start) / (stop - start)) * 100}%` }}>{formatTick(t, ticks)}</span>)}
        <span className="timeline-unit">s</span>
        <div className="timeline-cursor" ref={cursor} />
      </div>
    </div>
  );
}
