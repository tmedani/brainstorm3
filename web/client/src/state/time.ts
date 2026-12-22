// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';
import { call } from '../api/connection';
import { getTimeWindow, snapTime, type TimeWindow } from '../figures/time';
import { run } from './messages';
import { getState, setState } from './store';

/**
 * Current time, shared by all the figures.
 * It changes many times per second: the figures follow it without any new display of the rest of the page.
 */
export const useTime = create<{ time: number; isPlaying: boolean; speed: number | null }>(() => ({ time: 0, isPlaying: false, speed: null }));

let timer = 0;
let sentTime = NaN;
/** The cursor of this page is moving, or MATLAB did not receive its last position yet */
let isMoving = false;

/** The time is sent to MATLAB when the cursor stops: for the menus, and for the other pages. */
async function sendTime(): Promise<void> {
  timer = 0;
  const { time } = useTime.getState();
  if (time !== sentTime && getState().info !== null) {
    sentTime = time;
    await call('time.set', { time }).catch(() => {});
  }
  if (timer === 0) isMoving = false;
}

export function setTime(time: number): void {
  const window = getTimeWindow(getState().figures);
  if (!window || !Number.isFinite(time)) return;
  // Continuous file: go to the page that contains this time, same position as in panel_record.m
  const margin = window.step / 2;
  const isOutside = time < window.start - margin || time > window.stop + margin;
  if (window.isRaw && isOutside && time >= window.fullStart - margin && time <= window.fullStop + margin) {
    const length = window.stop - window.start;
    void setPage(time > window.stop ? time - 0.1 * length : time - 0.9 * length, time);
    return;
  }
  const snapped = snapTime(time, window);
  if (snapped === useTime.getState().time) return;
  useTime.setState({ time: snapped });
  isMoving = true;
  clearTimeout(timer);
  timer = globalThis.setTimeout(() => void sendTime(), 250) as unknown as number;
}

/** Time changed by MATLAB, or in another page. */
export function applyTime(time: number): void {
  const window = getTimeWindow(getState().figures);
  if (!window || isMoving || useTime.getState().isPlaying) return;
  const snapped = snapTime(time, window);
  if (Math.abs(snapped - useTime.getState().time) <= window.step / 2) return;
  sentTime = snapped;
  useTime.setState({ time: snapped });
}

/** First figure: the time of the previous files is not valid anymore. */
export function resetTime(time: number, window: TimeWindow): void {
  clearTimeout(timer);
  timer = 0;
  isMoving = false;
  sentTime = NaN;
  useTime.setState({ time: snapTime(time, window), isPlaying: false });
}

export function moveTime(nSamples: number): void {
  const window = getTimeWindow(getState().figures);
  if (window) setTime(useTime.getState().time + nSamples * window.step);
}

// ===== PAGES OF THE CONTINUOUS FILES =====
let isPaging = false;

/** All the figures of the file change together. */
function showPage(timeStart: number, timeStop: number): void {
  const isSame = (f: { isRaw: boolean; timeStart: number; timeStop: number }) =>
    !f.isRaw || (Math.abs(f.timeStart - timeStart) < 1e-6 && Math.abs(f.timeStop - timeStop) < 1e-6);
  if (getState().figures.every(isSame)) return;
  setState((s) => ({ figures: s.figures.map((f) => (isSame(f) ? f : { ...f, timeStart, timeStop })), timeZoom: null, timeSelection: null }));
}

/** Page changed by MATLAB, or in another page of the browser. */
export function applyPage(timeStart: number, timeStop: number): void {
  if (!isPaging) showPage(timeStart, timeStop);
}

/** Other page. The cursor stays at the same place in the page, or goes to a given time. */
export async function setPage(start: number, time?: number): Promise<void> {
  const figure = getState().figures.find((f) => f.isRaw);
  // The key is still pressed: one page at a time
  if (!figure || isPaging) return;
  isPaging = true;
  const offset = useTime.getState().time - figure.timeStart;
  const page = await run(call<{ timeStart: number; timeStop: number }>('figure.page', { id: figure.id, start }), 'Continuous file');
  isPaging = false;
  if (!page) return;
  showPage(page.timeStart, page.timeStop);
  setTime(Math.max(page.timeStart, Math.min(page.timeStop, time ?? page.timeStart + offset)));
}

/** Next and previous pages: 90 % of the page, as on the desktop. */
export function movePage(ratio: number): void {
  const window = getTimeWindow(getState().figures);
  if (window?.isRaw) void setPage(window.start + ratio * (window.stop - window.start));
}

// ===== PLAY =====
export const SPEEDS = [1, 1 / 2, 1 / 5, 1 / 10, 1 / 20, 1 / 50, 1 / 100];

/** Speed that shows the whole window in at least 4 seconds. */
export function getSpeed(window: TimeWindow): number {
  return useTime.getState().speed ?? SPEEDS.find((s) => (window.stop - window.start) / s >= 4) ?? SPEEDS.at(-1)!;
}

export function togglePlay(): void {
  const isPlaying = !useTime.getState().isPlaying;
  useTime.setState({ isPlaying });
  if (!isPlaying) return;
  let previous = performance.now();
  let time = useTime.getState().time;
  const step = (now: number) => {
    const window = getTimeWindow(getState().figures);
    if (!useTime.getState().isPlaying || !window) {
      useTime.setState({ isPlaying: false });
      return;
    }
    // The user moved the cursor
    if (Math.abs(useTime.getState().time - time) > window.step) time = useTime.getState().time;
    time += ((now - previous) / 1000) * getSpeed(window);
    previous = now;
    if (time > window.stop) time = window.start;
    setTime(time);
    requestAnimationFrame(step);
  };
  requestAnimationFrame(step);
}
