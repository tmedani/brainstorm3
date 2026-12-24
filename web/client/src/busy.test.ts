// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Main menu while MATLAB is working. The answers are simulated.
import { beforeEach, describe, expect, test, vi } from 'vitest';
import type { MenuItem } from './api/types';

const call = vi.hoisted(() => vi.fn());
const isWorking = vi.hoisted(() => vi.fn());
vi.mock('./api/connection', () => ({ call, isWorking }));

import { loadMainMenu } from './menu/main_menu';
import { setState } from './state/store';

const texts = (items: MenuItem[]) => items.map((i) => i.text).filter(Boolean);
const item: MenuItem = { kind: 'item', text: 'New protocol', id: 1 };

beforeEach(() => {
  vi.useFakeTimers();
  call.mockReset();
  isWorking.mockReturnValue(false);
  setState({ isSlow: false });
});

describe('main menu', () => {
  test('items of MATLAB, then items of the page', async () => {
    call.mockResolvedValue({ items: [item] });
    expect(texts(await loadMainMenu('File'))).toEqual(['New protocol', 'Restart MATLAB', 'Quit']);
    expect(texts(await loadMainMenu('Colormaps'))).toEqual(['New protocol']);
  });
  test('MATLAB does a long computation: Restart and Quit do not wait', async () => {
    call.mockReturnValue(new Promise(() => {}));
    isWorking.mockReturnValue(true);
    setState({ isSlow: true });
    expect(texts(await loadMainMenu('File'))).toEqual(['MATLAB is working', 'Restart MATLAB', 'Quit']);
    expect(texts(await loadMainMenu('Help'))).toEqual(['Brainstorm website', 'Brainstorm forum', 'Messages of MATLAB', 'Display and 3D graphics...', 'MATLAB is working']);
  });
  test('a computation started just before: one second', async () => {
    call.mockReturnValue(new Promise(() => {}));
    isWorking.mockReturnValue(true);
    const menu = loadMainMenu('File');
    await vi.advanceTimersByTimeAsync(1000);
    expect(texts(await menu)).toEqual(['MATLAB is working', 'Restart MATLAB', 'Quit']);
  });
  test('slow computer, no other command: all the items', async () => {
    call.mockReturnValue(new Promise((resolve) => setTimeout(() => resolve({ items: [item] }), 5000)));
    const menu = loadMainMenu('File');
    await vi.advanceTimersByTimeAsync(5000);
    expect(texts(await menu)).toEqual(['New protocol', 'Restart MATLAB', 'Quit']);
  });
  test('MATLAB is stopped', async () => {
    call.mockRejectedValue(new Error('MATLAB is not running.'));
    expect(texts(await loadMainMenu('File'))).toEqual(['Restart MATLAB', 'Quit']);
    await expect(loadMainMenu('Plugins')).rejects.toThrow('MATLAB is not running.');
  });
});
