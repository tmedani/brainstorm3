// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useRef, useState, type CSSProperties, type PointerEvent as ReactPointerEvent } from 'react';
import { restart } from './api/connection';
import { DisplayDialog } from './dialogs/DisplayDialog';
import { MatlabOutput } from './dialogs/MatlabOutput';
import { Messages, ProgressBox } from './dialogs/Messages';
import { QuestionDialog } from './dialogs/QuestionDialog';
import { FigureDesk } from './graphics/FigureDesk';
import { onFigureKey } from './graphics/FigureWindow';
import { Menu } from './menu/Menu';
import { MenuBar } from './menu/MenuBar';
import { StartScreen } from './StartScreen';
import { getLostText } from './state/lost';
import { watchPointer } from './state/drawing';
import { run } from './state/messages';
import { getState, setState, useStore } from './state/store';
import { ComponentView } from './swing/ComponentView';
import { Windows } from './swing/Windows';
import { Explorer } from './tree/Explorer';

export function App() {
  const isOpen = useStore((s) => s.info !== null);
  // Only a true/false value: the session changes to "busy" and "ready" for each command, and must not render the whole page
  const isLost = useStore((s) => LOST.includes(s.session));
  const iProtocol = useStore((s) => s.protocols.find((p) => p.index === s.iProtocol)?.name);
  useEffect(() => {
    document.title = isOpen && iProtocol ? `${iProtocol} - Brainstorm` : 'Brainstorm';
  }, [isOpen, iProtocol]);
  return (
    <>
      {isOpen ? <MainWindow isLost={isLost} /> : <StartScreen />}
      <ProgressBox />
      <DisplayDialog />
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
  const roots = useStore((s) => s.roots);
  useEffect(() => localStorage.setItem(SIZES_KEY, JSON.stringify(sizes)), [sizes]);
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => onFigureKey(e, getState().active);
    addEventListener('keydown', onKeyDown);
    const stop = watchPointer();
    return () => {
      removeEventListener('keydown', onKeyDown);
      stop();
    };
  }, []);
  const change = (name: keyof Sizes, min: number, max: number, sign = 1) => (delta: number) =>
    setSizes((s) => ({ ...s, [name]: Math.max(min, Math.min(max, s[name] + sign * delta)) }));
  return (
    <div className="window" style={{ '--explorer': `${sizes.explorer}px`, '--tools': `${sizes.tools}px`, '--process': `${sizes.process}px` } as CSSProperties}>
      <MenuBar />
      {isLost && <LostBanner />}
      <div className="window-content">
        <Explorer />
        <Splitter className="split-explorer" onMove={change('explorer', 180, 700)} label="Width of the database explorer" />
        <div className="tool-column">
          {['time', 'freq', 'tools'].map((name) => roots[name] !== undefined && <ComponentView key={name} id={roots[name]} />)}
        </div>
        <Splitter className="split-process" isVertical onMove={change('process', 140, 500, -1)} label="Height of the process panel" />
        <section className="process-panel" aria-label="Processes">{roots.process !== undefined && <ComponentView id={roots.process} />}</section>
        <Splitter className="split-desk" onMove={change('tools', 220, 420)} label="Width of the tools" />
        <FigureDesk />
      </div>
      <MatlabOutput />
      <Windows />
      <PopupMenu />
    </div>
  );
}

/** MATLAB stopped: the figures stay visible, with a message */
const LOST = ['failed', 'stopped', 'lost', 'refused', 'full'];

function LostBanner() {
  const reason = useStore((s) => s.reason);
  const session = useStore((s) => s.session);
  return (
    <div className="banner" role="alert">
      <span>{getLostText(session, reason)} The figures cannot change anymore.</span>
      {!['lost', 'refused', 'full'].includes(session) && <button type="button" className="button" onClick={() => void run(restart(), 'Start')}>Start again</button>}
    </div>
  );
}

/** Menu of a figure or of a panel */
function PopupMenu() {
  const popup = useStore((s) => s.popup);
  const close = useCallback(() => setState({ popup: null }), []);
  // A new menu at the same place is another menu
  const number = useRef({ popup, value: 0 });
  if (number.current.popup !== popup) number.current = { popup, value: number.current.value + 1 };
  return popup && <Menu key={number.current.value} items={popup.items} place={popup.place} onClose={close} />;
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
