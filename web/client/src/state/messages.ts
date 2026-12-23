// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { BrainstormError } from '../api/decode';
import { setState, type Notice } from './store';

let lastNotice = 0;

export function notify(level: Notice['level'], title: string, message: string, details = '', link?: string, buttons?: Notice['buttons']): void {
  setState((s) => ({ notices: [...s.notices, { id: ++lastNotice, level, title, message, details, link, buttons }] }));
}

export function closeNotice(id: number): void {
  setState((s) => ({ notices: s.notices.filter((n) => n.id !== id) }));
}

let toastTimer = 0;
export function showToast(toast: string): void {
  setState({ toast });
  clearTimeout(toastTimer);
  toastTimer = window.setTimeout(() => setState({ toast: '' }), 5000);
}

/** Runs a command, and displays its error. */
export async function run<T>(promise: Promise<T>, title = 'Brainstorm'): Promise<T | undefined> {
  try {
    return await promise;
  } catch (err) {
    // A page without connection has its own message
    if (!(err instanceof BrainstormError)) console.error(err);
    const id = err instanceof BrainstormError ? err.identifier : '';
    if (id !== 'BstWeb:Lost' && id !== 'BstWeb:Stopped') notify('error', title, (err as Error).message);
    return undefined;
  }
}
