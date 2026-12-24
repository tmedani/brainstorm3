// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { BrainstormError, decodeAnswer, EventReader } from './decode';
import type { FolderAnswer, ServerEvent } from './types';

const STORAGE_KEY = 'brainstorm-key';
let key = '';

/**
 * Reads the key of this session. It is after "#" in the address: the browser never sends this part.
 * It is removed from the address, and kept only for this tab.
 */
export async function readKey(): Promise<boolean> {
  // The function web() of MATLAB writes "=" as "%3D"
  const hash = new URLSearchParams(location.hash.slice(1).replace(/%3D/i, '='));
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

// ===== COMMANDS =====
let last: Promise<unknown> = Promise.resolve();
let nCommands = 0;
let nCalls = 0;
/** Number of commands since the page is open */
export const getNumberOfCalls = (): number => nCalls;
/** One of the commands of this page is not finished. */
export const isWorking = (): boolean => nCommands > 0;
/** Number given by MATLAB to the current protocol, see bst_web_tree.m */
let context: number | undefined;
export const setContext = (n: number): void => void (context = n);
/** MATLAB waits for the answer of the user */
let isQuestion = false;
let onQuestionClosed: (() => void)[] = [];

function setQuestion(isOpen: boolean): void {
  isQuestion = isOpen;
  if (!isOpen) onQuestionClosed.splice(0).forEach((resume) => resume());
}

/**
 * Runs one of the commands of web/contract/commands.json in MATLAB.
 * MATLAB refuses it if the protocol is not the one that this page displays.
 * One at a time: a web browser accepts only 6 connections, one of them must stay free for the answers to the questions.
 */
export function call<T = void>(command: string, params: object = {}, commandContext = context): Promise<T> {
  return enqueue(() => send<T>(command, params, commandContext));
}

/** Same, but the parameters are read only when the command is sent. Null: the command is not sent. */
export function callLater(command: string, getParams: () => object | null): Promise<void> {
  return enqueue(async () => {
    const params = getParams();
    if (params) await send(command, params, context);
  });
}

function enqueue<T>(start: () => Promise<T>): Promise<T> {
  const request = last.then(start);
  nCommands++;
  nCalls++;
  last = request.catch(() => {}).finally(() => nCommands--);
  return request;
}

async function send<T>(command: string, params: object, commandContext: number | undefined): Promise<T> {
  for (;;) {
    const res = await checkStatus(await post('/api/call', { command, params, context: commandContext }));
    try {
      return decodeAnswer(await res.arrayBuffer()) as T;
    } catch (err) {
      if (!(err instanceof BrainstormError) || err.identifier !== 'BstWeb:Wait') throw err;
    }
    // Another command asks a question: try again after the answer
    await new Promise((resolve) => setTimeout(resolve, 50));
    if (isQuestion) await new Promise<void>((resolve) => onQuestionClosed.push(resolve));
  }
}

export const sendAnswer = async (id: number, answer: unknown) => void (await checkStatus(await post('/api/answer', { id, answer })));
/** isForced: does not wait for the end of the command that is running. */
export const restart = async (isForced = false) => void (await checkStatus(await post('/api/restart', { isForced })));
export const quit = async (isForced = false) => void (await checkStatus(await post('/api/quit', { isForced })));
/** newName: creates this folder in the folder path, and opens it. */
export const listFolder = async (path: string, newName?: string): Promise<FolderAnswer> => (await checkStatus(await post('/api/folder', { path, newName }))).json();

/** Receives the events of MATLAB, until the page is closed. */
export async function listen(onEvent: (event: ServerEvent) => void, onLost: (state: 'lost' | 'refused' | 'full') => void): Promise<never> {
  for (;;) {
    try {
      // no-store: with its cache, Firefox delays the second page until the end of the first request, which never ends
      const res = await fetch('/api/events', { headers: { 'X-Brainstorm-Key': key }, cache: 'no-store' });
      if (res.status === 401) onLost('refused');
      else if (res.status === 429) onLost('full');
      else if (res.ok) {
        const messages = new EventReader((value) => {
          const event = value as ServerEvent;
          if (event.event === 'question') setQuestion(true);
          else if (event.event === 'question.closed') setQuestion(false);
          onEvent(event);
        });
        const reader = res.body!.getReader();
        for (;;) {
          const { done, value } = await reader.read();
          if (done) break;
          messages.push(value);
        }
        setQuestion(false);
        onLost('lost');
      }
    } catch {
      setQuestion(false);
      onLost('lost');
    }
    await new Promise((resolve) => setTimeout(resolve, 1500));
  }
}
