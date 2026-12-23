// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useState } from 'react';
import logo from '../../../doc/logo_splash.gif';
import { restart } from './api/connection';
import { run } from './state/messages';
import { useStore } from './state/store';

const TEXTS: Record<string, string> = {
  connecting: 'Connection with Brainstorm…',
  starting: 'Starting Brainstorm…',
  ready: 'Reading the database…',
  busy: 'Reading the database…',
  lost: 'The connection with Brainstorm is lost. Waiting for it to come back…',
};

export const FULL_MESSAGE = 'Brainstorm is already open in 4 pages of the web browser. Close one of them: this page then opens by itself.';

/** First screen: same picture as in the desktop version (bst_splash.m). The electrodes light up one by one during the start. */
export function StartScreen() {
  const session = useStore((s) => s.session);
  const reason = useStore((s) => s.reason);
  const log = useStore((s) => s.log);
  const [seconds, setSeconds] = useState(0);
  const isWaiting = session in TEXTS;
  useEffect(() => {
    if (!isWaiting) return;
    setSeconds(0);
    const timer = setInterval(() => setSeconds((s) => s + 1), 1000);
    return () => clearInterval(timer);
  }, [isWaiting]);
  return (
    <main className="start">
      <h1><img src={logo} width="400" height="226" alt="Brainstorm" /></h1>
      {isWaiting && (
        <>
          <div className="start-wait" aria-hidden="true">{Array.from({ length: 9 }, (_, i) => <span key={i} style={{ animationDelay: `${i * 0.15}s` }} />)}</div>
          <p role="status">{session === 'starting' && reason ? reason : TEXTS[session]}{seconds > 2 && ` ${seconds} s`}</p>
          {session === 'starting' && !reason && <p className="start-note">This takes 10 to 30 seconds.</p>}
        </>
      )}
      {session === 'full' && <p role="alert">{FULL_MESSAGE}</p>}
      {session === 'refused' && (
        <>
          <p role="alert">This page is not connected to Brainstorm.</p>
          <p className="start-note">Type <code>brainstorm web</code> in MATLAB: it opens a new page.</p>
        </>
      )}
      {(session === 'failed' || session === 'stopped') && (
        <>
          <p role="alert">{session === 'failed' ? reason : 'Brainstorm is closed. You can close this page.'}</p>
          <button type="button" className="button" onClick={() => void run(restart(), 'Start')}>Start again</button>
          {log && <details><summary>Messages of MATLAB</summary><pre>{log}</pre></details>}
        </>
      )}
    </main>
  );
}
