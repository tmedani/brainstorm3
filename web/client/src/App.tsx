// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useRef, useState, type CSSProperties, type PointerEvent as ReactPointerEvent } from 'react';
import { restart } from './api/connection';
import { Messages, ProgressBox } from './dialogs/Messages';
import { ProcessDialog } from './dialogs/ProcessDialog';
import { QuestionDialog } from './dialogs/QuestionDialog';
import { FigureDesk } from './figures/FigureDesk';
import { getTimeWindow } from './figures/time';
import { MenuBar } from './menu/MenuBar';
import { ProcessPanel } from './panels/ProcessPanel';
import { TimeBox } from './panels/TimeBox';
import { ToolTabs } from './panels/ToolTabs';
import { FULL_MESSAGE, StartScreen } from './StartScreen';
import { navigate } from './state/links';
import { run } from './state/messages';
import { getState, useStore } from './state/store';
import { movePage, moveTime, setTime, togglePlay } from './state/time';
import { Explorer } from './tree/Explorer';

export function App() {
  const isOpen = useStore((s) => s.info !== null);
  const session = useStore((s) => s.session);
  const iProtocol = useStore((s) => s.protocols.find((p) => p.index === s.iProtocol)?.name);
  useEffect(() => {
    document.title = isOpen && iProtocol ? `${iProtocol} - Brainstorm` : 'Brainstorm';
  }, [isOpen, iProtocol]);
  // MATLAB stopped: the figures stay visible, with a message
  const isLost = ['failed', 'stopped', 'lost', 'refused', 'full'].includes(session);
  return (
    <>
      {isOpen ? <MainWindow isLost={isLost} /> : <StartScreen />}
      <ProgressBox />
      <ProcessDialog />
      <QuestionDialog />
      <Messages />
    </>
  );
}

const SIZES_KEY = 'brainstorm-sizes';
interface Sizes {
  explorer: number;
  tools: number;
  process: number;
}

function readSizes(): Sizes {
  const defaults = { explorer: 290, tools: 236, process: 210 };
  try {
    return { ...defaults, ...JSON.parse(localStorage.getItem(SIZES_KEY) ?? '{}') };
  } catch {
    return defaults;
  }
}

function MainWindow({ isLost }: { isLost: boolean }) {
  const [sizes, setSizes] = useState(readSizes);
  const reason = useStore((s) => s.reason);
  const session = useStore((s) => s.session);
  useEffect(() => localStorage.setItem(SIZES_KEY, JSON.stringify(sizes)), [sizes]);
  useEffect(() => {
    addEventListener('keydown', onTimeKey);
    return () => removeEventListener('keydown', onTimeKey);
  }, []);
  const change = (name: keyof Sizes, min: number, max: number, sign = 1) => (delta: number) =>
    setSizes((s) => ({ ...s, [name]: Math.max(min, Math.min(max, s[name] + sign * delta)) }));
  return (
    <div className="window" style={{ '--explorer': `${sizes.explorer}px`, '--tools': `${sizes.tools}px`, '--process': `${sizes.process}px` } as CSSProperties}>
      <MenuBar />
      {isLost && (
        <div className="banner" role="alert">
          <span>{session === 'lost' ? 'The connection with Brainstorm is lost.' : session === 'full' ? FULL_MESSAGE : session === 'stopped' ? 'Brainstorm is closed.' : reason} The figures cannot change anymore.</span>
          {!['lost', 'refused', 'full'].includes(session) && <button type="button" className="button" onClick={() => void run(restart(), 'Start')}>Start again</button>}
        </div>
      )}
      <div className="window-content">
        <Explorer />
        <Splitter className="split-explorer" onMove={change('explorer', 180, 700)} label="Width of the database explorer" />
        <div className="tool-column"><TimeBox /><ToolTabs /></div>
        <Splitter className="split-process" isVertical onMove={change('process', 140, 500, -1)} label="Height of the process panel" />
        <ProcessPanel />
        <Splitter className="split-desk" onMove={change('tools', 220, 420)} label="Width of the tools" />
        <FigureDesk />
      </div>
    </div>
  );
}

function Splitter({ onMove, label, className, isVertical = false }: { onMove: (delta: number) => void; label: string; className: string; isVertical?: boolean }) {
  const last = useRef(0);
  const get = (e: ReactPointerEvent) => (isVertical ? e.clientY : e.clientX);
  return (
    <div
      className={`splitter ${className}${isVertical ? ' is-vertical' : ''}`} role="separator" aria-label={label} aria-orientation={isVertical ? 'horizontal' : 'vertical'} tabIndex={0}
      onPointerDown={(e) => {
        last.current = get(e);
        e.currentTarget.setPointerCapture(e.pointerId);
      }}
      onPointerMove={(e) => {
        if (!e.currentTarget.hasPointerCapture(e.pointerId)) return;
        onMove(get(e) - last.current);
        last.current = get(e);
      }}
      onKeyDown={(e) => {
        const step = { ArrowLeft: -10, ArrowRight: 10, ArrowUp: -10, ArrowDown: 10 }[e.key];
        if (!step || isVertical !== /Up|Down/.test(e.key)) return;
        e.preventDefault();
        e.stopPropagation();
        onMove(step);
      }}
    />
  );
}

/** Shortcuts of the time: same as TimeKeyCallback in panel_time.m */
function onTimeKey(e: KeyboardEvent): void {
  const target = e.target as Element;
  if (target.closest('input:not([type=range]), textarea, select, dialog, .menu, .tree') || e.altKey) return;
  const { active, figures } = getState();
  const window = getTimeWindow(figures);
  const figure = figures.find((f) => f.id === active);
  // Database navigator: not for the continuous files, same as on the desktop
  if (/^F[123]$/.test(e.key) && figure?.dataFile && !figure.isRaw && !window?.isRaw) {
    e.preventDefault();
    void navigate(figure.id, e.key, e.shiftKey);
    return;
  }
  if (!window) return;
  const isPage = e.ctrlKey || e.metaKey;
  // The arrows change the value of a slider that has the focus
  if (target.matches('input[type=range], [role=tab]') && e.key.startsWith('Arrow')) return;
  if (isPage && e.key === 'ArrowRight') movePage(0.9);
  else if (isPage && e.key === 'ArrowLeft') movePage(-0.9);
  else if (isPage && e.key === 'PageUp') movePage(10);
  else if (isPage && e.key === 'PageDown') movePage(-10);
  else if (isPage) return;
  // Continuous files, same as RawKeyCallback in panel_record.m
  else if (window.isRaw && e.shiftKey && (e.key === 'ArrowUp' || e.key === 'PageUp')) movePage(e.key === 'PageUp' ? 10 : 0.9);
  else if (window.isRaw && e.shiftKey && (e.key === 'ArrowDown' || e.key === 'PageDown')) movePage(e.key === 'PageDown' ? -10 : -0.9);
  else if (e.key === 'ArrowRight' || e.key === 'ArrowUp') moveTime(1);
  else if (e.key === 'ArrowLeft' || e.key === 'ArrowDown') moveTime(-1);
  else if (e.key === 'PageUp') moveTime(10);
  else if (e.key === 'PageDown') moveTime(-10);
  else if (e.key === 'Home') setTime(window.start);
  else if (e.key === 'End') setTime(window.stop);
  else if (window.isRaw && e.key === 'F3') movePage(e.shiftKey ? -0.9 : 0.9);
  else if (window.isRaw && e.key === 'F4') movePage(e.shiftKey ? -0.5 : 0.5);
  else if (window.isRaw && e.key === 'F6') movePage(e.shiftKey ? -1 : 1);
  else if (e.key === ' ' && !target.closest('button')) togglePlay();
  else return;
  e.preventDefault();
}
