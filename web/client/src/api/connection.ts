// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { BrainstormError, decodeAnswer } from './decode';
import type { FolderAnswer, ServerEvent } from './types';

const STORAGE_KEY = 'brainstorm-key';
let key = '';

/**
 * Reads the key of this session. It is after "#" in the address: the browser never sends this part.
 * It is removed from the address, and kept only for this tab.
 */
export async function readKey(): Promise<boolean> {
  const hash = new URLSearchParams(location.hash.slice(1));
  const code = hash.get('open');
  if (location.hash) history.replaceState(null, '', location.pathname);
  if (hash.get('key')) key = hash.get('key')!;
  else if (code) {
    const res = await post('/api/open', { code });
    if (res.ok) key = (await res.json()).key;
  }
  if (key) sessionStorage.setItem(STORAGE_KEY, key);
  else key = sessionStorage.getItem(STORAGE_KEY) ?? '';
  return key !== '';
}

function post(url: string, body: object): Promise<Response> {
  return fetch(url, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json', 'X-Brainstorm-Key': key },
    body: JSON.stringify(body),
  }).catch(() => {
    throw new BrainstormError('The connection with Brainstorm is lost.', 'BstWeb:Lost');
  });
}

async function checkStatus(res: Response): Promise<Response> {
  if (!res.ok) {
    const answer = await res.json().catch(() => null);
    throw new BrainstormError(answer?.error?.message ?? `Error ${res.status}`, 'BstWeb:Refused');
  }
  return res;
}

/** Runs one of the commands of web/contract/commands.json in MATLAB. */
export async function call<T = void>(command: string, params: object = {}): Promise<T> {
  const res = await checkStatus(await post('/api/call', { command, params }));
  return decodeAnswer(await res.arrayBuffer()) as T;
}

export const sendAnswer = (id: number, answer: unknown) => post('/api/answer', { id, answer });
export const restart = async () => void (await checkStatus(await post('/api/restart', {})));
export const quit = async () => void (await checkStatus(await post('/api/quit', {})));
export const listFolder = async (path: string): Promise<FolderAnswer> => (await checkStatus(await post('/api/folder', { path }))).json();

/** Receives the events of MATLAB, until the page is closed. */
export async function listen(onEvent: (event: ServerEvent) => void, onLost: (isRefused: boolean) => void): Promise<never> {
  for (;;) {
    try {
      const res = await fetch('/api/events', { headers: { 'X-Brainstorm-Key': key } });
      if (res.status === 401) onLost(true);
      else if (res.ok) {
        const reader = res.body!.pipeThrough(new TextDecoderStream()).getReader();
        let text = '';
        for (;;) {
          const { done, value } = await reader.read();
          if (done) break;
          text += value;
          const lines = text.split('\n');
          text = lines.pop()!;
          for (const line of lines) if (line) onEvent(JSON.parse(line));
        }
        onLost(false);
      }
    } catch {
      onLost(false);
    }
    await new Promise((resolve) => setTimeout(resolve, 1500));
  }
}
