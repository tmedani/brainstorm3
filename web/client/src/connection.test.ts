// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test, vi } from 'vitest';
import { call, listen, sendAnswer } from './api/connection';

const encoder = new TextEncoder();
/** Format of the answers and of the events */
function encode(answer: object): Uint8Array<ArrayBuffer> {
  const json = encoder.encode(JSON.stringify(answer));
  const bytes = new Uint8Array(Math.ceil((4 + json.length) / 8) * 8);
  new DataView(bytes.buffer).setUint32(0, json.length, true);
  bytes.set(json, 4);
  return bytes;
}
const toAnswer = (answer: object) => new Response(encode(answer));

test('one command at a time; a question does not block its own answer', async () => {
  const sent: string[] = [];
  let sendEvent: (event: object) => void = () => {};
  let isQuestion = false;
  let endOfCommand = () => {};
  vi.stubGlobal('fetch', async (url: string, options: { body: string }) => {
    if (url === '/api/events') {
      return new Response(new ReadableStream({ start: (c) => void (sendEvent = (e) => c.enqueue(encode(e))) }));
    }
    const body = JSON.parse(options.body) as { command: string };
    sent.push(body.command ?? 'answer');
    if (url === '/api/answer') {
      isQuestion = false;
      sendEvent({ event: 'question.closed', id: 1 });
      endOfCommand();
      return new Response('{}');
    }
    if (isQuestion) return toAnswer({ ok: false, error: { message: '', identifier: 'BstWeb:Wait' } });
    if (body.command === 'slow') await new Promise<void>((resolve) => (endOfCommand = resolve));
    return toAnswer({ ok: true, result: body.command });
  });
  void listen(() => {}, () => {});
  const wait = (ms: number) => new Promise((resolve) => setTimeout(resolve, ms));

  const results = Promise.all([call('slow'), call('a'), call('b')]);
  await wait(20);
  expect(sent).toEqual(['slow']);
  endOfCommand();
  expect(await results).toEqual(['slow', 'a', 'b']);

  // Another page runs a command that asks a question
  sent.length = 0;
  isQuestion = true;
  sendEvent({ event: 'question', id: 1 });
  const later = call('c');
  await wait(200);
  expect(sent).toEqual(['c']);
  await sendAnswer(1, 'Yes');
  expect(await later).toBe('c');
  expect(sent).toEqual(['c', 'answer', 'c']);
});
