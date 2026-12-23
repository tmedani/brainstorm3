// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call } from '../api/connection';
import { run } from './messages';

/** Action of the user in a figure or in a panel */
interface Input {
  command: 'draw.event' | 'panel.event' | 'menu.run';
  params: Record<string, unknown>;
  /** The next input with the same key replaces this one, if it was not sent yet (movement of the mouse) */
  key?: string;
}

const queue: Input[] = [];
let isSending = false;
/** The action that MATLAB is processing */
let sending: Input | null = null;

/**
 * Sends the actions of the user one by one, in the same order.
 * If MATLAB is slower than the mouse, only the last position is sent.
 */
export function sendInput(input: Input): void {
  const last = queue.at(-1);
  if (last && input.key !== undefined && last.key === input.key) {
    // The turns of the wheel are added
    if (typeof input.params.count === 'number') input.params.count += last.params.count as number;
    last.params = input.params;
  } else {
    queue.push(input);
  }
  if (!isSending) void flush();
}

async function flush(): Promise<void> {
  isSending = true;
  while (queue.length > 0) {
    const input = queue.shift()!;
    sending = input;
    await run(call(input.command, input.params));
    sending = null;
    onProcessed(input);
  }
  isSending = false;
}

let onProcessed: (input: Input) => void = () => {};
/** The drawings of an action can arrive before its answer. */
export function whenProcessed(listener: (input: Input) => void): void {
  onProcessed = listener;
}

/** MATLAB did not process all the actions with this key. */
export const isWaiting = (key: string): boolean => sending?.key === key || queue.some((input) => input.key === key);

/** MATLAB was closed */
export function forgetInputs(): void {
  queue.length = 0;
}
