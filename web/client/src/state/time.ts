// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';
import { call } from '../api/connection';
import { getTimeWindow, snapTime, type TimeWindow } from '../figures/time';
import { getState } from './store';

/**
 * Current time, shared by all the figures.
 * It changes many times per second: the figures follow it without any new display of the rest of the page.
 */
export const useTime = create<{ time: number; isPlaying: boolean; speed: number | null }>(() => ({ time: 0, isPlaying: false, speed: null }));

let timer = 0;
let sentTime = NaN;

/** MATLAB needs the current time only for some menus: it is sent when the cursor stops. */
function sendTime() {
  const { time } = useTime.getState();
  if (time === sentTime || getState().info === null) return;
  sentTime = time;
  call('time.set', { time }).catch(() => {});
}

export function setTime(time: number): void {
  const window = getTimeWindow(getState().figures);
  if (!window || !Number.isFinite(time)) return;
  const snapped = snapTime(time, window);
  if (snapped === useTime.getState().time) return;
  useTime.setState({ time: snapped });
  clearTimeout(timer);
  timer = globalThis.setTimeout(sendTime, 250) as unknown as number;
}

/** Same time when the first figure is opened: 0 if there is a baseline, or the first sample. */
export function resetTime(window: TimeWindow): void {
  useTime.setState({ time: snapTime(window.start < 0 && window.stop > 0 ? 0 : window.start, window), isPlaying: false });
  sentTime = NaN;
}

export function moveTime(nSamples: number): void {
  const window = getTimeWindow(getState().figures);
  if (window) setTime(useTime.getState().time + nSamples * window.step);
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
