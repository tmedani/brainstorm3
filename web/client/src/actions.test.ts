// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Change of protocol and end of MATLAB, without MATLAB: the answers are simulated
import { beforeEach, expect, test, vi } from 'vitest';
import { BrainstormError } from './api/decode';
import type { TreeAnswer } from './api/types';

const api = vi.hoisted(() => ({ call: vi.fn(), setContext: vi.fn(), quit: vi.fn(), restart: vi.fn(), listen: vi.fn(), readKey: vi.fn() }));
vi.mock('./api/connection', () => api);

import { refreshTree, runProcess, stopMatlab } from './state/actions';
import { getSurface } from './state/figures';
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
