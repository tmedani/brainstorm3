// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useMemo, useState } from 'react';
import { formatTime, getTimeUnit, getTimeWindow } from '../figures/time';
import { movePage } from '../state/actions';
import { useStore } from '../state/store';
import { moveTime, setTime, useTime } from '../state/time';

/** Time box of the main window: same content as panel_time.m */
export function TimeBox() {
  const figures = useStore((s) => s.figures);
  const window = useMemo(() => getTimeWindow(figures), [figures]);
  const time = useTime((s) => s.time);
  const [text, setText] = useState<string | null>(null);
  const isOff = window === null;
  const unit = window && getTimeUnit(window);
  const current = window && unit ? formatTime(time, unit) : '';

  const validate = () => {
    if (text !== null && unit && text.trim() !== '' && Number.isFinite(Number(text))) setTime(Number(text) / unit.factor);
    setText(null);
  };
  const button = (label: string, title: string, onClick: () => void, isDisabled = isOff) => (
    <button type="button" onClick={onClick} disabled={isDisabled} title={title} aria-label={title}>{label}</button>
  );
  const pageNote = window && !window.isRaw ? 'Pages are only for continuous files' : 'page of the continuous file';
  return (
    <section className="time-box" aria-label="Time">
      {window && unit ? (
        <>
          <p>Time: <b>[{formatTime(window.start, unit)}, {formatTime(window.stop, unit)}]</b> {unit.unit}</p>
          <p>Sampling: {(1 / window.step).toFixed(2)} Hz<span>{window.count} samples</span></p>
        </>
      ) : <p className="is-empty">No data loaded.</p>}
      <div className="time-buttons">
        {button('<<<', window?.isRaw ? `Previous ${pageNote} [Ctrl+Left]` : pageNote, () => movePage(-0.9), !window?.isRaw)}
        {button('<<', 'Previous sample (x10) [Page Down]', () => moveTime(-10))}
        {button('<', 'Previous sample [Left]', () => moveTime(-1))}
        <input
          type="text" inputMode="decimal" aria-label={`Current time${unit ? ` in ${unit.unit}` : ''}`} title="Current time (editable)" disabled={isOff}
          value={text ?? current}
          onFocus={(e) => e.target.select()}
          onChange={(e) => setText(e.target.value)}
          onBlur={validate}
          onKeyDown={(e) => {
            if (e.key === 'Enter') validate();
            else if (e.key === 'Escape') setText(null);
          }}
        />
        {button('>', 'Next sample [Right]', () => moveTime(1))}
        {button('>>', 'Next sample (x10) [Page Up]', () => moveTime(10))}
        {button('>>>', window?.isRaw ? `Next ${pageNote} [Ctrl+Right]` : pageNote, () => movePage(0.9), !window?.isRaw)}
      </div>
    </section>
  );
}
