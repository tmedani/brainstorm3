// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Links between the figures, without MATLAB: the answers are simulated
import { beforeEach, describe, expect, test, vi } from 'vitest';
import type { Figure } from './api/types';

const call = vi.hoisted(() => vi.fn());
vi.mock('./api/connection', () => ({ call }));

import { addFigure, removeFigure, setSurfaceOptions } from './state/figures';
import { applyLink, copyView, getSelected, resetView, scenes, selectChannels, toggleChannel, zoomSelection, zoomTime } from './state/links';
import { getState, setState, useStore } from './state/store';
import { applyTime, movePage, moveTime, setTime, useTime } from './state/time';

const figure = (id: number, f: Partial<Figure> = {}): Figure => ({
  id, kind: 'timeseries', title: '', file: `f${id}`, dataFile: 'd1', surfaceFile: '', modality: 'EEG', isStatic: false, isRaw: false,
  nTime: 101, timeStart: 0, timeStop: 1, fullStart: 0, fullStop: 1, factor: 1, units: '', ...f,
});
const raw = (id: number) => figure(id, { isRaw: true, fullStop: 10 });
const map = (id: number, f: Partial<Figure> = {}) => figure(id, { kind: 'surface', surfaceType: 'Cortex', dataMinMax: [0, 1], ...f });
const time = () => useTime.getState().time;
const settle = () => vi.advanceTimersByTimeAsync(1000);
const commands = (name: string) => call.mock.calls.filter(([command]) => command === name).map(([, params]) => params);

beforeEach(async () => {
  vi.useFakeTimers();
  vi.stubGlobal('window', globalThis);
  await settle();
  setState(useStore.getInitialState(), true);
  setState({ info: {} as never });
  call.mockReset();
  call.mockImplementation(async (command: string, params: { start: number }) =>
    (command === 'figure.page' ? { timeStart: Math.max(0, Math.min(9, params.start)), timeStop: Math.max(0, Math.min(9, params.start)) + 1 } : undefined));
  scenes.clear();
});

describe('time', () => {
  test('first figure: time of MATLAB, or 0; the next ones keep it', () => {
    addFigure(figure(1), 0.3);
    expect(time()).toBeCloseTo(0.3);
    addFigure(figure(2), 0.8);
    expect(time()).toBeCloseTo(0.3);
    removeFigure(1);
    removeFigure(2);
    addFigure(figure(3, { timeStart: -0.5, nTime: 151 }), []);
    expect(time()).toBeCloseTo(0);
  });
  test('sent once when the cursor stops; the time of MATLAB is ignored while it moves', async () => {
    addFigure(figure(1), 0);
    for (let i = 0; i < 20; i++) moveTime(1);
    applyTime(0.9);
    expect(time()).toBeCloseTo(0.2);
    await settle();
    expect(commands('time.set')).toHaveLength(1);
    applyTime(0.9);
    expect(time()).toBeCloseTo(0.9);
    // It comes from MATLAB: not sent again
    await settle();
    expect(commands('time.set')).toHaveLength(1);
  });
});

describe('continuous files', () => {
  test('all the figures change page; zoom and selection are lost', async () => {
    addFigure(raw(1), 0.5);
    addFigure(raw(2), 0.5);
    setState({ timeZoom: [0.2, 0.4], timeSelection: [0.2, 0.3] });
    movePage(0.9);
    // The key is still pressed
    movePage(0.9);
    await settle();
    expect(commands('figure.page')).toHaveLength(1);
    expect(getState().figures.map((f) => [f.timeStart, f.timeStop])).toEqual([[0.9, 1.9], [0.9, 1.9]]);
    expect(getState()).toMatchObject({ timeZoom: null, timeSelection: null });
    expect(time()).toBeCloseTo(1.4);
  });
  test('the cursor goes out of the page: next or previous page, never out of the file', async () => {
    addFigure(raw(1), 1);
    moveTime(1);
    await settle();
    expect(getState().figures[0]!.timeStart).toBeCloseTo(0.91);
    expect(time()).toBeCloseTo(1.01);
    setTime(0.8);
    await settle();
    expect(getState().figures[0]!.timeStart).toBe(0);
    expect(time()).toBeCloseTo(0.8);
    setTime(-3);
    await settle();
    expect(commands('figure.page')).toHaveLength(2);
    expect(time()).toBeCloseTo(0);
  });
  test('page changed in another window', () => {
    addFigure(raw(1), 0);
    applyLink({ channels: [], page: [3, 4], time: 3.5 });
    expect(getState().figures[0]).toMatchObject({ timeStart: 3, timeStop: 4 });
    expect(time()).toBeCloseTo(3.5);
  });
});

describe('selected channels', () => {
  test('names without spaces, as in Brainstorm', () => {
    toggleChannel('EEG 001');
    toggleChannel('EEG 002');
    toggleChannel('EEG 001');
    expect(getState().selectedChannels).toEqual(['EEG002']);
    expect(getSelected(['EEG 001', 'EEG 002'], getState().selectedChannels)).toEqual(['EEG 002']);
    expect(commands('channels.select').at(-1)).toEqual({ names: ['EEG002'] });
    // The upper case letters are ignored
    expect(getSelected(['eeg 002'], getState().selectedChannels)).toEqual(['eeg 002']);
    toggleChannel('eeg002');
    expect(getState().selectedChannels).toEqual([]);
  });
  test('an old answer of MATLAB does not remove the last click', async () => {
    let answer = () => {};
    call.mockImplementation(() => new Promise<void>((resolve) => (answer = resolve)));
    toggleChannel('A');
    applyLink({ channels: [], page: [], time: [] });
    expect(getState().selectedChannels).toEqual(['A']);
    answer();
    await settle();
    applyLink({ channels: 'B', page: [], time: [] });
    expect(getState().selectedChannels).toEqual(['B']);
    selectChannels([]);
    expect(getState().selectedChannels).toEqual([]);
  });
});

describe('view', () => {
  test('zoom of the time axis', () => {
    addFigure(figure(1), 0);
    zoomTime(0.2, 0.21);
    expect(getState().timeZoom).toBeNull();
    setState({ timeSelection: [0.2, 0.5] });
    zoomSelection();
    expect(getState()).toMatchObject({ timeZoom: [0.2, 0.5], timeSelection: null });
    zoomTime(-3, 0.5);
    expect(getState().timeZoom).toEqual([0, 0.5]);
    zoomTime(-1, 2);
    expect(getState().timeZoom).toBeNull();
    zoomTime(0.1, 0.5);
    resetView();
    expect(getState().timeZoom).toBeNull();
  });
  test('"=" and "*" copy the view of a surface', () => {
    addFigure(map(1), 0);
    addFigure(map(2), 0);
    addFigure(map(3, { surfaceType: 'Scalp', dataMinMax: [] }), 0);
    addFigure(figure(4), 0);
    const cameras = new Map([1, 2, 3].map((id) => [id, { getCamera: vi.fn(() => `camera ${id}`), setCamera: vi.fn() }]));
    cameras.forEach((c, id) => scenes.set(id, c as never));
    setSurfaceOptions(1, { threshold: 0.2, smooth: 0.6, alpha: 0.3 });
    copyView(1, false);
    expect(getState().surfaceOptions[2]).toMatchObject({ threshold: 0.2, smooth: 0.6, alpha: 0.3 });
    expect(getState().surfaceOptions[3]).toMatchObject({ threshold: 0.5, smooth: 0, alpha: 0.3 });
    expect(cameras.get(2)!.setCamera).not.toHaveBeenCalled();
    copyView(1, true);
    expect(cameras.get(2)!.setCamera).toHaveBeenCalledWith('camera 1');
    expect(cameras.get(3)!.setCamera).toHaveBeenCalledWith('camera 1');
    expect(cameras.get(1)!.setCamera).not.toHaveBeenCalled();
  });
  test('the options are saved once, and read again after a reload', async () => {
    addFigure(map(1), 0);
    for (let i = 0; i < 10; i++) setSurfaceOptions(1, { threshold: i / 10 });
    await settle();
    expect(commands('figure.options')).toHaveLength(1);
    addFigure(map(2, { view: { threshold: 0.9, isEdges: true } }), 0);
    expect(getState().surfaceOptions[2]).toMatchObject({ threshold: 0.9, isEdges: true, smooth: 0 });
  });
  test('other content of a figure: the active one does not change', () => {
    addFigure(map(1), 0);
    addFigure(figure(2), 0);
    setSurfaceOptions(1, { smooth: 0.4 });
    addFigure(map(1, { file: 'next' }), 0, false);
    expect(getState()).toMatchObject({ active: 2, tab: 'record' });
    expect(getState().figures.map((f) => f.file)).toEqual(['next', 'f2']);
    expect(getState().surfaceOptions[1]!.smooth).toBe(0.4);
  });
});
