// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Order of the actions of the user. The answers of MATLAB are simulated.
import { beforeEach, expect, test, vi } from 'vitest';
import { call } from './api/connection';
import { forgetInputs, isWaiting, sendInput } from './state/input';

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
