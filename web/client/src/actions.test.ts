// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Change of protocol and end of MATLAB, without MATLAB: the answers are simulated
import { beforeEach, describe, expect, test, vi } from 'vitest';
import type { DrawMessage, MenuItem, ServerEvent, TreeAnswer } from './api/types';

const api = vi.hoisted(() => {
  const call = vi.fn();
  let last: Promise<unknown> = Promise.resolve();
  let nCalls = 0;
  // One command at a time, see connection.ts
  const callLater = (command: string, getParams: () => object | null) => {
    nCalls++;
    const send = () => {
      const params = getParams();
      return Promise.resolve(params && call(command, params));
    };
    const request = isBusy ? last.then(send) : send();
    isBusy = true;
    const mine = (last = request.catch(() => {}).then(() => void (last === mine && (isBusy = false))));
    return request;
  };
  let isBusy = false;
  return { call, callLater, getNumberOfCalls: () => nCalls, setContext: vi.fn(), quit: vi.fn(), restart: vi.fn(), listen: vi.fn(), readKey: vi.fn() };
});
vi.mock('./api/connection', () => api);

import { countActions, findNext, searchItems } from './menu/keyboard';
import { refreshTree, selectNodes, start, stopMatlab } from './state/actions';
import { forgetDrawings, getFigureVersion, graphics, readDrawings, receiveDrawing, sendFigureEvent } from './state/drawing';
import { isWaiting } from './state/input';
import { getState, setState, useStore } from './state/store';
import { components, sendEvent } from './swing/components';

const answer = (context: number): TreeAnswer => ({
  revision: 1, context, ids: ['r'], parents: [-1], types: ['studydbsubj'], names: ['P'], files: [''], marked: [], bad: [], lazy: [], selected: [],
  reveal: '', mode: 'StudiesSubj', protocols: ['A', 'B'], iProtocols: [1, 2], iProtocol: context, isReadOnly: false, expand: '', searches: [], iSearch: 0,
});
const noDrawing: DrawMessage = { number: 1, objects: [], axes: [], deleted: [] };
let context = 1;

beforeEach(() => {
  vi.stubGlobal('window', globalThis);
  setState(useStore.getInitialState(), true);
  for (const f of Object.values(api)) if ('mockReset' in f) f.mockReset();
  api.quit.mockResolvedValue(undefined);
  context = 1;
  api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? answer(context) : command === 'draw.get' ? noDrawing : { command }));
  forgetDrawings();
});

/** Starts the page. @returns Function that simulates an event of MATLAB */
async function startPage(): Promise<(event: ServerEvent) => void> {
  let send: (event: ServerEvent) => void = () => {};
  api.readKey.mockResolvedValue(true);
  api.listen.mockImplementation((onEvent: typeof send) => {
    send = onEvent;
    return new Promise(() => {});
  });
  await start();
  return (event) => send(event);
}

test('other protocol: the next commands are for this one', async () => {
  await refreshTree();
  expect(api.setContext).toHaveBeenLastCalledWith(1);
  setState({ editing: 'r' });
  context = 2;
  await refreshTree();
  expect(api.setContext).toHaveBeenLastCalledWith(2);
  expect(getState()).toMatchObject({ context: 2, editing: null });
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
  const send = await startPage();
  const withFile: TreeAnswer = { ...answer(1), ids: ['r', 'f', 'd'], parents: [-1, 0, 1], types: ['studydbsubj', 'condition', 'data'], names: ['P', 'F', 'D'], files: ['', 'F', 'D'] };
  const answers = [answer(1), withFile, withFile];
  api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? answers.shift() : noDrawing));
  // The first answer is older than the new file
  send({ event: 'tree', revision: 1, reveal: '' });
  send({ event: 'tree', revision: 2, reveal: 'd' });
  await vi.waitFor(() => expect([...getState().opened]).toEqual(['r', 'f', 'd']));
  expect(getState().selection).toEqual(['d']);
  // Only once: the user can close the folder
  setState({ opened: new Set(['r']) });
  await refreshTree();
  expect([...getState().opened]).toEqual(['r']);
});

describe('the user clicks on a file while MATLAB selects another one', () => {
  const files: TreeAnswer = { ...answer(1), ids: ['r', 'f', 'a', 'b'], parents: [-1, 0, 1, 1], types: ['studydbsubj', 'condition', 'data', 'data'], names: ['P', 'F', 'A', 'B'], files: ['', 'F', 'A', 'B'] };
  const getClick = () => api.call.mock.calls.filter(([command]) => command === 'tree.click').at(-1)![1] as { id: string; time: number; page: string };
  const open = async (reveal: Partial<TreeAnswer> = {}) => {
    const send = await startPage();
    send({ event: 'state', state: 'starting', reason: '', log: '' } as ServerEvent);
    api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? { ...files, ...reveal } : command === 'draw.get' ? noDrawing : null));
    await refreshTree();
    return send;
  };

  test('an older selection of MATLAB never replaces the click: the key Delete would delete another file', async () => {
    const send = await open();
    selectNodes(['a']);
    const { time } = getClick();
    selectNodes(['b']);
    // MATLAB did not receive the second click when it sent this
    send({ event: 'tree', revision: 2, reveal: 'a', clickTime: time });
    await refreshTree();
    expect(getState().selection).toEqual(['b']);
    // Also the click with the right button, and several files
    selectNodes(['a', 'b'], false);
    expect(getClick()).toMatchObject({ id: '' });
    send({ event: 'tree', revision: 3, reveal: 'a', clickTime: time });
    await refreshTree();
    expect(getState().selection).toEqual(['a', 'b']);
  });

  test('two pages: a click in the other page does not confirm the click of this one', async () => {
    const send = await open();
    selectNodes(['b']);
    const { time, page } = getClick();
    send({ event: 'tree', revision: 2, reveal: 'a', clickTime: { pOther: time + 1000 } });
    await refreshTree();
    expect(getState().selection).toEqual(['b']);
    // MATLAB received this click, then selected another file
    send({ event: 'tree', revision: 3, reveal: 'a', clickTime: { pOther: time + 1000, [page]: time } });
    await refreshTree();
    expect(getState().selection).toEqual(['a']);
  });

  test('the same with the answer of tree.get', async () => {
    await open({ reveal: 'a', clickTime: 5 });
    selectNodes(['b']);
    await refreshTree();
    expect(getState().selection).toEqual(['b']);
    // The folder is opened
    expect([...getState().opened]).toEqual(['r', 'f', 'a']);
  });

  test('a selection of MATLAB after the click is displayed', async () => {
    const send = await open();
    selectNodes(['b']);
    send({ event: 'tree', revision: 2, reveal: 'a', clickTime: getClick().time });
    await vi.waitFor(() => expect(getState().selection).toEqual(['a']));
  });

  test('the click was refused: the next selections of MATLAB are displayed', async () => {
    const send = await open();
    api.call.mockImplementation((command: string) => (command === 'tree.click' ? Promise.reject(new Error('This item does not exist anymore')) : Promise.resolve(files)));
    selectNodes(['b']);
    await new Promise((resolve) => setTimeout(resolve, 5));
    send({ event: 'tree', revision: 2, reveal: 'a', clickTime: 0 });
    await vi.waitFor(() => expect(getState().selection).toEqual(['a']));
  });
});

test('search: all the folders are opened, or closed', async () => {
  const folders: TreeAnswer = { ...answer(1), ids: ['r', 'f', 'd'], parents: [-1, 0, 1], types: ['studydbsubj', 'condition', 'data'], names: ['P', 'F', 'D'], files: ['', 'F', 'D'] };
  let more: Partial<TreeAnswer> = { expand: 'all', searches: ['Database', 'Famous'], iSearch: 1 };
  api.call.mockImplementation(async () => ({ ...folders, ...more }));
  await refreshTree();
  expect([...getState().opened]).toEqual(['r', 'f']);
  expect(getState()).toMatchObject({ searches: ['Database', 'Famous'], iSearch: 1 });
  more = { expand: 'none' };
  await refreshTree();
  expect([...getState().opened]).toEqual(['r']);
});

test('files created during a long command: the tree of the event is displayed, and read again at the end', async () => {
  const send = await startPage();
  const state = (name: string) => send({ event: 'state', state: name, reason: '', log: '' } as ServerEvent);
  state('ready');
  await vi.waitFor(() => expect(getState().info).not.toBeNull());
  state('busy');
  api.call.mockClear();
  send({ event: 'tree', revision: 2, reveal: '', tree: { ...answer(1), revision: 2, ids: ['r', 'new'], parents: [-1, 0], types: ['studydbsubj', 'condition'], names: ['P', 'New'], files: ['', ''], lazy: 1 } } as unknown as ServerEvent);
  expect(getState().tree.nodes.has('new')).toBe(true);
  expect(api.call).not.toHaveBeenCalled();
  state('ready');
  await vi.waitFor(() => expect(api.call).toHaveBeenCalledWith('tree.get'));
});

test('MATLAB starts again before the end of the reading: the old answers are ignored', async () => {
  const send = await startPage();
  const answers: ((message: DrawMessage) => void)[] = [];
  api.call.mockImplementation((command: string) => (command === 'draw.get' ? new Promise((resolve) => answers.push(resolve)) : Promise.resolve(command === 'tree.get' ? answer(context) : { command })));
  const state = (name: string) => send({ event: 'state', state: name, reason: '', log: '' } as ServerEvent);
  state('ready');
  await vi.waitFor(() => expect(answers.length).toBe(1));
  state('starting');
  state('ready');
  await vi.waitFor(() => expect(answers.length).toBe(2));
  const figure = (h: number, number: number): DrawMessage => ({ ...noDrawing, number, objects: { h, type: 'figure', parent: 0, set: { visible: 'on' } }, current: h });
  answers[0]!(figure(1, 500));
  await new Promise((resolve) => setTimeout(resolve, 10));
  expect(getState()).toMatchObject({ info: null, figures: [] });
  answers[1]!(figure(2, 1));
  await vi.waitFor(() => expect(getState().info).not.toBeNull());
  receiveDrawing(figure(3, 2));
  expect(getState().figures).toEqual([2, 3]);
});

test('MATLAB starts again during the first request: the old reading does not continue', async () => {
  const send = await startPage();
  const infos: ((info: object) => void)[] = [];
  const drawings: ((message: DrawMessage) => void)[] = [];
  api.call.mockImplementation((command: string) => {
    if (command === 'tree.get') return Promise.resolve(answer(context));
    return new Promise<unknown>((resolve) => (command === 'draw.get' ? drawings : infos).push(resolve as (value: object) => void));
  });
  const state = (name: string) => send({ event: 'state', state: name, reason: '', log: '' } as ServerEvent);
  state('ready');
  state('starting');
  state('ready');
  await vi.waitFor(() => expect(infos.length).toBe(2));
  infos[1]!({ name: 'new' });
  await vi.waitFor(() => expect(drawings.length).toBe(1));
  infos[0]!({ name: 'old' });
  await new Promise((resolve) => setTimeout(resolve, 20));
  expect(drawings.length).toBe(1);
  drawings[0]!(noDrawing);
  await vi.waitFor(() => expect(getState().info).toEqual({ name: 'new' }));
});

test('the view is drawn again when MATLAB finished the movement', async () => {
  await readDrawings();
  let finish: () => void = () => {};
  api.call.mockImplementation(() => new Promise<void>((resolve) => (finish = resolve)));
  sendFigureEvent(7, 'camera', {}, 'camera');
  const before = getFigureVersion(7);
  finish();
  await vi.waitFor(() => expect(getFigureVersion(7)).toBe(before + 1));
});

test('the connection comes back, but the first reading fails: try again', async () => {
  const send = await startPage();
  const state = (name: string) => send({ event: 'state', state: name, reason: '', log: '' } as ServerEvent);
  state('ready');
  await vi.waitFor(() => expect(getState().info).not.toBeNull());
  api.listen.mock.calls[0]![1]('lost');
  vi.spyOn(console, 'error').mockImplementation(() => {});
  api.call.mockRejectedValueOnce(new Error('busy'));
  context = 2;
  state('ready');
  await vi.waitFor(() => expect(getState().context).toBe(2), 3000);
});

test('an action is waiting until the answer of MATLAB', async () => {
  let finish: () => void = () => {};
  api.call.mockImplementation(() => new Promise<void>((resolve) => (finish = resolve)));
  sendFigureEvent(7, 'camera', {}, 'camera');
  expect(isWaiting('camera-7')).toBe(true);
  expect(isWaiting('camera-8')).toBe(false);
  finish();
  await vi.waitFor(() => expect(isWaiting('camera-7')).toBe(false));
});

describe('figures', () => {
  const figure = (h: number, number: number, set: object = {}): DrawMessage => ({ ...noDrawing, number, objects: { h, type: 'figure', parent: 0, set: { visible: 'on', ...set } }, current: h });

  test('the messages received before the answer of draw.get are applied after it, the older ones are ignored', async () => {
    let answerDraw: (message: DrawMessage) => void = () => {};
    api.call.mockReturnValue(new Promise((resolve) => (answerDraw = resolve)));
    const reading = readDrawings();
    receiveDrawing(figure(1, 4, { name: 'old' }));
    receiveDrawing(figure(2, 6));
    answerDraw(figure(1, 5, { name: 'new' }));
    await reading;
    expect(getState()).toMatchObject({ figures: [1, 2], active: 2 });
    expect(graphics.get(1)!.str('name')).toBe('new');
  });

  test('closed, hidden, full size', async () => {
    await readDrawings();
    receiveDrawing(figure(1, 2));
    expect(getState()).toMatchObject({ figures: [1], active: 1, maximized: null });
    setState({ maximized: 1 });
    // A new figure replaces the one that uses all the space
    receiveDrawing(figure(2, 3));
    expect(getState()).toMatchObject({ figures: [1, 2], active: 2, maximized: 2 });
    receiveDrawing({ ...figure(2, 4, { visible: 'off' }), current: 1 });
    expect(getState()).toMatchObject({ figures: [1], active: 1, maximized: 1 });
    receiveDrawing({ ...noDrawing, number: 5, deleted: [1, 2], current: 0 });
    expect(getState()).toMatchObject({ figures: [], active: null, maximized: null });
  });

  test('panels: only the controls that changed', () => {
    components.clear();
    components.apply({ changed: [{ id: 1, kind: 'JPanel', children: [{ id: 2, kind: 'JButton', text: 'Run' }] }] as never });
    const panel = components.get(1);
    expect(components.get(2)!.text).toBe('Run');
    components.apply({ changed: { id: 2, kind: 'JButton', text: 'Stop' } as never });
    expect(components.get(2)!.text).toBe('Stop');
    expect(components.get(1)).toBe(panel);
    // The parent is drawn again: it hides the place of its children
    components.apply({ changed: { id: 2, kind: 'JButton', text: 'Stop', visible: false } as never });
    expect(components.get(1)).not.toBe(panel);
    expect(components.get(1)).toEqual(panel);
  });
});

test('actions of the user: one by one, only the last position of the mouse', async () => {
  const answers: (() => void)[] = [];
  api.call.mockImplementation(() => new Promise<void>((resolve) => answers.push(resolve)));
  sendFigureEvent(5, 'down', { x: 0 });
  sendFigureEvent(5, 'move', { x: 1 }, 'move');
  sendFigureEvent(5, 'move', { x: 2 }, 'move');
  sendFigureEvent(5, 'wheel', { count: 1 }, 'wheel');
  sendFigureEvent(5, 'wheel', { count: 2 }, 'wheel');
  sendEvent(7, 'click');
  sendFigureEvent(5, 'move', { x: 3 }, 'move');
  for (let i = 0; i < 5; i++) {
    expect(api.call).toHaveBeenCalledTimes(i + 1);
    answers[i]!();
    await vi.waitFor(() => expect(api.call).toHaveBeenCalledTimes(Math.min(5, i + 2)));
  }
  expect(api.call.mock.calls).toEqual([
    ['draw.event', { id: 5, type: 'down', x: 0 }], ['draw.event', { id: 5, type: 'move', x: 2 }], ['draw.event', { id: 5, type: 'wheel', count: 3 }],
    ['panel.event', { id: 7, type: 'click', time: expect.any(Number), page: expect.any(String) }], ['draw.event', { id: 5, type: 'move', x: 3 }],
  ]);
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

test('menu: search in all the submenus', () => {
  const items: MenuItem[] = [
    { kind: 'menu', text: 'Frequency', items: [{ kind: 'item', id: 1, text: 'Fourier transform (FFT)', enabled: false }, { kind: 'separator' }, { kind: 'item', id: 2, text: '<HTML><B>Power</B> spectrum density (Welch)' }] },
    { kind: 'menu', text: 'Test', enabled: false, items: [{ kind: 'item', id: 3, text: 'Power test' }] },
    { kind: 'menu', text: 'Power maps', items: [{ kind: 'menu', text: 'Other', items: [{ kind: 'item', id: 4, text: 'Average' }] }] },
  ];
  expect(countActions(items)).toBe(4);
  // First the actions with the words in their name, at the end the ones that cannot be used
  expect(searchItems(items, ' POWER ').items.map((item) => [item.id, item.shortcut, item.enabled])).toEqual([[2, 'Frequency', true], [4, 'Power maps > Other', true], [3, 'Test', false]]);
  expect(searchItems(items, 'frequency welch').items.map((item) => item.id)).toEqual([2]);
  expect(searchItems(items, 'zzz')).toEqual({ items: [], number: 0 });
  const many = Array.from({ length: 70 }, (_, id): MenuItem => ({ kind: 'item', id, text: `Process ${id}` }));
  expect(searchItems(many, 'process')).toMatchObject({ number: 70, items: { length: 60 } });
});

test('other protocol with a file of the same name: it is not selected, the key Delete would delete it', async () => {
  const file = (n: number): TreeAnswer => ({ ...answer(n), ids: ['r', 'a'], parents: [-1, 0], types: ['studydbsubj', 'data'], names: ['P', 'A'], files: ['', 'A'] });
  let tree = file(1);
  api.call.mockImplementation(async (command: string) => (command === 'tree.get' ? tree : null));
  await refreshTree();
  selectNodes(['a']);
  expect(getState().selection).toEqual(['a']);
  // Another page opens the other protocol
  tree = file(2);
  await refreshTree();
  expect(getState()).toMatchObject({ context: 2, selection: [] });
});
