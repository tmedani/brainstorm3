// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Change of protocol and end of MATLAB, without MATLAB: the answers are simulated
import { beforeEach, expect, test, vi } from 'vitest';
import { BrainstormError } from './api/decode';
import type { Figure, MenuItem, ServerEvent, TreeAnswer } from './api/types';

const api = vi.hoisted(() => ({ call: vi.fn(), setContext: vi.fn(), quit: vi.fn(), restart: vi.fn(), listen: vi.fn(), readKey: vi.fn() }));
vi.mock('./api/connection', () => api);

import { findNext } from './menu/keyboard';
import { refreshTree, runProcess, start, stopMatlab } from './state/actions';
import { addFigure, getSurface, getUniformMax, setAmplitude } from './state/figures';
import { getState, setState, useStore } from './state/store';

const answer = (context: number): TreeAnswer => ({
  revision: 1, context, ids: ['r'], parents: [-1], types: ['studydbsubj'], names: ['P'], files: [''], marked: [], bad: [], lazy: [], selected: [],
  reveal: '', mode: 'StudiesSubj', protocols: ['A', 'B'], iProtocols: [1, 2], iProtocol: context, isReadOnly: false,
});
let context = 1;

beforeEach(() => {
  vi.stubGlobal('window', globalThis);
  setState(useStore.getInitialState(), true);
  Object.values(api).forEach((f) => f.mockReset());
  api.quit.mockResolvedValue(undefined);
  context = 1;
  api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? answer(context) : { command }));
});

const openWindow = () => setState({
  processFiles: { data: ['a.mat'], results: [], timefreq: [], matrix: [] }, processIds: ['x'],
  processWindow: { files: ['a.mat'], processes: [], form: { name: 'process_delete', comment: 'Delete' } as never },
});

test('other protocol: the process window is closed and the surfaces are read again', async () => {
  await refreshTree();
  openWindow();
  await getSurface('S1/tess.mat', 1);
  await refreshTree();
  expect(getState().processWindow).not.toBeNull();
  context = 2;
  await refreshTree();
  expect(api.setContext).toHaveBeenLastCalledWith(2);
  expect(getState()).toMatchObject({ processWindow: null, processIds: [], processFiles: { data: [] }, context: 2 });
  api.call.mockClear();
  await getSurface('S1/tess.mat', 2);
  await getSurface('S1/tess.mat', 2);
  expect(api.call.mock.calls).toEqual([['surface.get', { file: 'S1/tess.mat' }, 2]]);
});

test('process refused because of the other protocol: the window does not come back', async () => {
  for (const [identifier, isBack] of [['BstWeb:OtherProtocol', false], ['Bst:Any', true]] as const) {
    openWindow();
    api.call.mockRejectedValueOnce(new BrainstormError('no', identifier));
    await runProcess({ a: 1 });
    expect(getState().processWindow !== null).toBe(isBack);
  }
});

test('quit during a computation: confirmation', async () => {
  await stopMatlab(false);
  expect(api.quit).toHaveBeenLastCalledWith(false);
  api.quit.mockClear();
  setState({ session: 'busy' });
  await stopMatlab(false);
  expect(api.quit).not.toHaveBeenCalled();
  const { buttons } = getState().notices[0]!;
  expect(buttons!.map((b) => b.text)).toEqual(['Cancel', 'Stop now', 'Stop when it is finished']);
  buttons![0]!.run();
  expect(api.quit).not.toHaveBeenCalled();
  buttons![1]!.run();
  expect(api.quit).toHaveBeenLastCalledWith(true);
  buttons![2]!.run();
  expect(api.quit).toHaveBeenLastCalledWith(false);
});

test('other page: the folder to show arrives with the event, even if the tree is being read', async () => {
  let send: (event: ServerEvent) => void = () => {};
  api.readKey.mockResolvedValue(true);
  api.listen.mockImplementation((onEvent: typeof send) => {
    send = onEvent;
    return new Promise(() => {});
  });
  await start();
  const withFile: TreeAnswer = { ...answer(1), ids: ['r', 'f', 'd'], parents: [-1, 0, 1], types: ['studydbsubj', 'condition', 'data'], names: ['P', 'F', 'D'], files: ['', 'F', 'D'] };
  const answers = [answer(1), withFile, withFile];
  api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? answers.shift() : {}));
  // The first answer is older than the new file
  send({ event: 'tree', revision: 1, reveal: '' });
  send({ event: 'tree', revision: 2, reveal: 'd' });
  await vi.waitFor(() => expect([...getState().opened]).toEqual(['r', 'f']));
  expect(getState().selection).toEqual(['d']);
  // Only once: the user can close the folder
  setState({ opened: new Set(['r']) });
  await refreshTree();
  expect([...getState().opened]).toEqual(['r']);
});

test('figures: the options are forgotten when they are closed, uniform scale', () => {
  const make = (id: number, modality: string) => ({ id, kind: 'timeseries', modality, units: 'uV', timeStart: 0, timeStop: 1, nTime: 2, isStatic: false }) as unknown as Figure;
  const figures = [make(1, 'EEG'), make(2, 'EEG'), make(3, 'ECG')];
  figures.forEach((f, i) => {
    addFigure(f, 0);
    setAmplitude(f, [1, 100, 1000][i]!);
  });
  expect(getUniformMax(getState().amplitudes, figures[0]!)).toBe(100);
  let send: (event: ServerEvent) => void = () => {};
  api.listen.mockImplementation((onEvent: typeof send) => {
    send = onEvent;
    return new Promise(() => {});
  });
  api.readKey.mockResolvedValue(true);
  return start().then(() => {
    send({ event: 'figure.closed', id: 2 });
    expect(getUniformMax(getState().amplitudes, figures[0]!)).toBe(1);
    expect(Object.keys(getState().signalOptions)).toEqual(['1', '3']);
    send({ event: 'figures.closed' });
    expect(getState()).toMatchObject({ figures: [], signalOptions: {}, amplitudes: {} });
  });
});

test('menu: the keyboard goes over the items that cannot be used', () => {
  const items = (enabled: boolean[]): MenuItem[] => enabled.map((e) => ({ kind: 'item', text: 'a', enabled: e }));
  expect(findNext(items([true, false]), -1, -1)).toBe(0);
  expect(findNext(items([true, true, false]), -1, -1)).toBe(1);
  expect(findNext(items([true, true, false]), 1, 1)).toBe(0);
  expect(findNext(items([false, true]), -1, 1)).toBe(1);
  expect(findNext(items([false, true]), 1, 1)).toBe(1);
  expect(findNext(items([false, false]), -1, 1)).toBe(-1);
  expect(findNext([], -1, -1)).toBe(-1);
});
