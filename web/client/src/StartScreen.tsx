// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useState } from 'react';
import { restart } from './api/connection';
import { run } from './state/messages';
import { useStore } from './state/store';

// Electrodes of a 10-10 cap, seen from the top: rings around Cz
const ELECTRODES = [
  [0, 0],
  ...Array.from({ length: 6 }, (_, i) => [0.24, i * 60]),
  ...Array.from({ length: 12 }, (_, i) => [0.46, i * 30 + 15]),
  ...Array.from({ length: 18 }, (_, i) => [0.68, i * 20]),
  ...Array.from({ length: 22 }, (_, i) => [0.89, (i * 360) / 22 + 8]),
].map(([r, a]) => ({ x: 100 + 78 * r! * Math.sin((a! * Math.PI) / 180), y: 108 - 78 * r! * Math.cos((a! * Math.PI) / 180), angle: a! }));

const TEXTS: Record<string, string> = {
  connecting: 'Connection with Brainstorm…',
  starting: 'Starting MATLAB…',
  ready: 'Reading the database…',
  busy: 'Reading the database…',
  lost: 'The connection with Brainstorm is lost. Waiting for it to come back…',
};

export const FULL_MESSAGE = 'Brainstorm is already open in 4 pages of the web browser. Close one of them: this page then opens by itself.';

/** First screen: the electrodes light up one by one while MATLAB starts. */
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
      <svg className="start-head" viewBox="0 0 200 200" role="img" aria-label="Head with electrodes">
        <path d="M88 27L100 11l12 16M17 94c-9-3-12 4-10 14s5 18 11 16M183 94c9-3 12 4 10 14s-5 18-11 16" className="start-line" />
        <circle cx="100" cy="108" r="83" className="start-line" />
        {ELECTRODES.map((e, i) => (
          <rect
            key={i} x={e.x - 5} y={e.y - 5} width="10" height="10" rx="1.5" transform={`rotate(${e.angle} ${e.x} ${e.y})`}
            className={isWaiting ? 'electrode' : 'electrode is-off'} style={{ animationDelay: `${i * 0.28}s` }}
          />
        ))}
      </svg>
      <h1>Brainstorm</h1>
      {isWaiting && (
        <>
          <p role="status">{TEXTS[session]}{seconds > 2 && ` ${seconds} s`}</p>
          {session === 'starting' && <p className="start-note">MATLAB needs 10 to 30 seconds to start.</p>}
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
