// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Order of the actions of the user. The answers of MATLAB are simulated.
import { beforeEach, describe, expect, test, vi } from 'vitest';
import { call } from './api/connection';
import { forgetInputs, isWaiting, sendInput } from './state/input';
import './state/drawing';
import { PAGE, type ActionTime } from './api/page_time';
import { components, sendEvent } from './swing/components';

const sent: string[] = [];
let finish: () => void = () => {};

beforeEach(() => {
  sent.length = 0;
  vi.stubGlobal('fetch', async (_url: string, options: { body: string }) => {
    const body = JSON.parse(options.body);
    sent.push(body.params.label ?? body.command);
    if (sent.length === 1) await new Promise<void>((resolve) => (finish = resolve));
    const json = new TextEncoder().encode(JSON.stringify({ ok: true, result: null }));
    const bytes = new Uint8Array(Math.ceil((4 + json.length) / 8) * 8);
    new DataView(bytes.buffer).setUint32(0, json.length, true);
    bytes.set(json, 4);
    return new Response(bytes);
  });
});
const edit = (label: string, key?: string) => sendInput({ command: 'panel.event', params: { label }, key });

test('a command waits for the actions that were done before', async () => {
  edit('first');
  await vi.waitFor(() => expect(sent).toEqual(['first']));
  edit('time');
  const direct = call('tree.open');
  finish();
  await direct;
  expect(sent).toEqual(['first', 'time', 'tree.open']);
});

test('movements of the mouse: only the last one is sent, but never before an older command', async () => {
  edit('first');
  await vi.waitFor(() => expect(sent).toEqual(['first']));
  edit('move 1', 'move');
  edit('move 2', 'move');
  const direct = call('tree.open');
  edit('move 3', 'move');
  edit('move 4', 'move');
  expect(isWaiting('move')).toBe(true);
  finish();
  await direct;
  await vi.waitFor(() => expect(isWaiting('move')).toBe(false));
  expect(sent).toEqual(['first', 'move 2', 'tree.open', 'move 4']);
});

test('MATLAB was closed: the actions that wait are not sent', async () => {
  edit('first');
  await vi.waitFor(() => expect(sent).toEqual(['first']));
  edit('old');
  forgetInputs();
  finish();
  await call('session.info');
  expect(sent).toEqual(['first', 'session.info']);
});

describe('panels: MATLAB sends its state after each action', () => {
  const TABS = { id: 3, kind: 'JTabbedPane', titles: ['Record', 'Surface', 'Command'] };
  const answer = (values: object, time?: number) => components.apply({ changed: [{ ...TABS, ...values }], time } as never);
  const select = (index: number) => {
    components.change(3, { index });
    sendEvent(3, 'change', { value: index });
  };
  let times: number[];
  beforeEach(() => {
    components.clear();
    times = [];
    const { fetch } = globalThis;
    vi.stubGlobal('fetch', (url: string, options: { body: string }) => {
      times.push(JSON.parse(options.body).params.time);
      return fetch(url, options as RequestInit);
    });
    answer({ index: 0 });
  });

  test('the state after an old action does not replace a newer action of the user', async () => {
    select(1);
    await vi.waitFor(() => expect(times).toHaveLength(1));
    select(2);
    // MATLAB only knows the first click. Its other values are applied
    answer({ index: 1, titles: ['Record', 'Surface', 'Command', 'Display'] }, times[0]);
    expect(components.get(3)).toMatchObject({ index: 2, titles: ['Record', 'Surface', 'Command', 'Display'] });
    finish();
    await vi.waitFor(() => expect(times).toHaveLength(2));
    expect(times[1]).toBeGreaterThan(times[0]!);
    // The state can arrive after the answer of the command
    answer({ index: 1 }, times[0]);
    expect(components.get(3)!.index).toBe(2);
    // MATLAB received the second click, and Brainstorm selected another tab
    answer({ index: 0 }, times[1]);
    expect(components.get(3)!.index).toBe(0);
    answer({ index: 1 }, times[0]);
    expect(components.get(3)!.index).toBe(1);
  });

  test('an action without new value does not keep an old value', async () => {
    select(1);
    sendEvent(3, 'mouse');
    await vi.waitFor(() => expect(times).toHaveLength(1));
    answer({ index: 2 }, times[0]);
    expect(components.get(3)!.index).toBe(2);
    finish();
  });

  test('table: a cell corrected by MATLAB is displayed, also after a newer selection', async () => {
    const table = (values: object, time?: number) => components.apply({ changed: { id: 4, kind: 'JTable', ...values }, time } as never);
    table({ index: 0, rows: [['MEG']] });
    components.change(4, { rows: [['eeg']] });
    sendEvent(4, 'change', { value: { row: 0, column: 0, value: 'eeg' } });
    await vi.waitFor(() => expect(times).toHaveLength(1));
    components.change(4, { index: 1 });
    sendEvent(4, 'change', { value: 1 });
    table({ index: 0, rows: [['EEG']] }, times[0]);
    expect(components.get(4)).toMatchObject({ index: 1, rows: [['EEG']] });
    finish();
  });

  test('MATLAB refused the action: its values are displayed again', async () => {
    vi.stubGlobal('fetch', async () => new Response(JSON.stringify({ error: { message: 'Refused' } }), { status: 400 }));
    select(2);
    await vi.waitFor(() => {
      answer({ index: 0 }, 1);
      expect(components.get(3)!.index).toBe(0);
    });
  });
});

test('two pages: an action of the other page does not confirm the value written in this one', () => {
  components.clear();
  const field = (text: string, time: ActionTime) => components.apply({ changed: [{ id: 9, kind: 'JTextField', text }], time } as never);
  field('old', {});
  components.change(9, { text: 'mine' });
  components.setTime(9, 1000);
  // The other page acted later, but MATLAB received its action first
  field('other', { pOther: 1001 });
  expect(components.get(9)!.text).toBe('mine');
  field('mine', { pOther: 1001, [PAGE]: 1000 });
  field('other', { pOther: 1002, [PAGE]: 1000 });
  expect(components.get(9)!.text).toBe('other');
});
