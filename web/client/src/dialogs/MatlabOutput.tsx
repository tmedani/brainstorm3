// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useLayoutEffect, useRef } from 'react';
import { copyText } from '../state/actions';
import { setState, useStore } from '../state/store';

/** Everything that MATLAB displays: same text as in its Command Window. Only to read: the panel "Command" runs commands. */
export function MatlabOutput() {
  const isOutput = useStore((s) => s.isOutput);
  return isOutput && <Output />;
}

function Output() {
  const output = useStore((s) => s.output);
  const box = useRef<HTMLPreElement>(null);
  // Follows the last line, except if the user reads the previous ones
  const isEnd = useRef(true);
  useLayoutEffect(() => {
    if (isEnd.current) box.current!.scrollTop = box.current!.scrollHeight;
  }, [output]);
  return (
    <section className="output" aria-label="Messages of MATLAB">
      <header>
        <h2>Messages of MATLAB</h2>
        <span className="output-help">To run a command: button + of the tabs, then "Add: Command"</span>
        <button type="button" className="button" onClick={() => void copyText(output)}>Copy</button>
        <button type="button" className="button" onClick={() => setState({ output: '' })}>Clear</button>
        <button type="button" className="button" onClick={() => setState({ isOutput: false })}>Close</button>
      </header>
      <pre
        ref={box} role="log" tabIndex={0}
        onScroll={(e) => {
          const { scrollTop, scrollHeight, clientHeight } = e.currentTarget;
          isEnd.current = scrollHeight - scrollTop - clientHeight < 8;
        }}
        // The keys are not for the figures: Ctrl+C copies the text
        onKeyDown={(e) => e.stopPropagation()}
      >
        {output || 'No message yet.'}
      </pre>
    </section>
  );
}
