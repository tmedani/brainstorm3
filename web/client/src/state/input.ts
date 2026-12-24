// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { callLater, getNumberOfCalls } from '../api/connection';
import { run } from './messages';

/** Action of the user in a figure or in a panel */
interface Input {
  command: 'draw.event' | 'panel.event' | 'menu.run';
  params: Record<string, unknown>;
  /** The next input with the same key replaces this one, if it was not sent yet (movement of the mouse) */
  key?: string;
}
/** Number: position among all the commands of the page */
interface QueuedInput extends Input {
  number: number;
}

const queue: QueuedInput[] = [];
/** The action that MATLAB is processing */
let sending: Input | null = null;

/**
 * Sends the actions of the user one by one, in the same order.
 * If MATLAB is slower than the mouse, only the last position is sent.
 * The other commands of the page are in the same queue: an action never passes a command that was sent before, or after.
 */
export function sendInput(input: Input): void {
  const last = queue.at(-1);
  if (last && input.key !== undefined && last.key === input.key && last.number === getNumberOfCalls()) {
    // The turns of the wheel are added
    if (typeof input.params.count === 'number') input.params.count += last.params.count as number;
    last.params = input.params;
    return;
  }
  const queued: QueuedInput = { ...input, number: 0 };
  let isSent = false;
  let isRefused = false;
  queue.push(queued);
  const request = callLater(input.command, () => {
    const i = queue.indexOf(queued);
    // MATLAB was closed
    if (i < 0) return null;
    queue.splice(i, 1);
    sending = queued;
    isSent = true;
    return queued.params;
  });
  queued.number = getNumberOfCalls();
  void run(request.catch((err) => {
    isRefused = true;
    throw err;
  })).then(() => {
    if (!isSent) return;
    if (sending === queued) sending = null;
    onProcessed(queued, isRefused);
  });
}

let onProcessed: (input: Input, isRefused: boolean) => void = () => {};
/** The drawings of an action can arrive before its answer. */
export function whenProcessed(listener: typeof onProcessed): void {
  onProcessed = listener;
}

/** MATLAB did not process all the actions with this key. */
export const isWaiting = (key: string): boolean => sending?.key === key || queue.some((input) => input.key === key);

/** MATLAB was closed */
export function forgetInputs(): void {
  queue.length = 0;
}
