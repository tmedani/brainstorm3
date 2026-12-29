// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useLayoutEffect, useRef, useState, type KeyboardEvent, type PointerEvent } from 'react';
import { useStore } from '../state/store';
import { plainText } from '../text/parse_label';
import { ComponentView } from './ComponentView';
import { sendEvent, useComponent } from './components';

/** Windows of Brainstorm: options, editors... The last one is in front. */
export function Windows() {
  const windows = useStore((s) => s.windows);
  return windows.map((id, i) => <Window key={id} id={id} order={i} />);
}

/** In a modal window, Tab goes from the last control to the first one. */
function keepFocus(e: KeyboardEvent<HTMLElement>): void {
  const list = [...e.currentTarget.querySelectorAll<HTMLElement>('button, input, select, textarea, a[href], [tabindex="0"]')]
    .filter((element) => !element.matches(':disabled, [tabindex="-1"]') && element.getClientRects().length > 0);
  const [first, last] = [list[0], list.at(-1)];
  if (!first || !last) return;
  const isOutside = !list.includes(document.activeElement as HTMLElement);
  if (e.shiftKey ? document.activeElement === first || isOutside : document.activeElement === last) {
    e.preventDefault();
    (e.shiftKey ? last : first).focus();
  }
}

/** Space between a window and the border of the page */
const MARGIN = 8;
/** Part of the title that can always be reached */
const VISIBLE = 60;

function Window({ id, order }: { id: number; order: number }) {
  const c = useComponent(id);
  const [shift, setShift] = useState<[number, number]>([0, 0]);
  const start = useRef<{ x: number; y: number; shift: [number, number] } | null>(null);
  const box = useRef<HTMLDivElement>(null);
  const opener = useRef<HTMLElement | null>(null);
  const isShown = c !== undefined && c.visible !== false;
  // A window that becomes larger stays inside the page: its buttons must be visible
  useLayoutEffect(() => {
    const window_ = box.current;
    if (!isShown || !window_) return;
    const observer = new ResizeObserver(() => {
      const { left, right, top, bottom } = window_.getBoundingClientRect();
      const dx = Math.max(Math.min(0, window.innerWidth - MARGIN - right), MARGIN - left);
      const dy = Math.max(Math.min(0, window.innerHeight - MARGIN - bottom), MARGIN - top);
      if ((right > window.innerWidth - MARGIN && dx < 0) || (bottom > window.innerHeight - MARGIN && dy < 0)) setShift(([x, y]) => [x + Math.min(0, dx), y + Math.min(0, dy)]);
    });
    observer.observe(window_);
    // The web browser becomes smaller: the title must stay in the page
    const onResize = () => {
      const { left, right, top } = window_.getBoundingClientRect();
      const dx = Math.max(Math.min(0, window.innerWidth - VISIBLE - left), VISIBLE - right);
      const dy = Math.max(Math.min(0, window.innerHeight - VISIBLE - top), -Math.min(0, top - MARGIN));
      const x = right < VISIBLE || left > window.innerWidth - VISIBLE ? dx : 0;
      const y = top < 0 || top > window.innerHeight - VISIBLE ? dy : 0;
      if (x !== 0 || y !== 0) setShift((old) => [old[0] + x, old[1] + y]);
    };
    window.addEventListener('resize', onResize);
    // The keyboard is for the new window: Escape closes it
    if (!window_.contains(document.activeElement)) opener.current = document.activeElement as HTMLElement | null;
    if (!window_.contains(document.activeElement)) window_.focus({ preventScroll: true });
    return () => {
      observer.disconnect();
      window.removeEventListener('resize', onResize);
    };
  }, [isShown]);
  // The window is closed (this runs after its removal): the keyboard returns to the control that opened it
  useEffect(() => {
    if (!isShown) return;
    const previous = opener.current;
    return () => {
      if (previous?.isConnected && (document.activeElement === document.body || document.activeElement === null)) previous.focus({ preventScroll: true });
    };
  }, [isShown]);
  if (!isShown) return null;
  const close = () => sendEvent(id, 'close');
  const move = (e: PointerEvent) => {
    if (!start.current) return;
    // The title must stay in the page
    const x = Math.min(window.innerWidth - MARGIN, Math.max(MARGIN, e.clientX));
    const y = Math.min(window.innerHeight - MARGIN, Math.max(MARGIN, e.clientY));
    setShift([start.current.shift[0] + x - start.current.x, start.current.shift[1] + y - start.current.y]);
  };
  const title = plainText(c.title ?? '');
  // Some windows give their size: large tables
  const [width, height] = c.size ?? [0, 0];
  return (
    <>
      {c.isModal && <div className="ui-backdrop" style={{ zIndex: 40 + 2 * order }} />}
      <div
        ref={box} tabIndex={-1} className="ui-window" role="dialog" aria-label={title} aria-modal={c.isModal} data-ui={id}
        style={{ zIndex: 41 + 2 * order, translate: `${shift[0]}px ${shift[1]}px`, width: width > 0 ? width : undefined, height: height > 0 ? height + 34 : undefined }}
        onKeyDown={(e) => {
          if (e.key === 'Escape') close();
          else if (e.key === 'Tab' && c.isModal) keepFocus(e);
          // The shortcuts of the figures are not for the windows
          e.stopPropagation();
        }}
      >
        <header
          onPointerDown={(e) => {
            if ((e.target as Element).closest('button')) return;
            start.current = { x: e.clientX, y: e.clientY, shift };
            e.currentTarget.setPointerCapture(e.pointerId);
          }}
          onPointerMove={move}
          onPointerUp={() => void (start.current = null)}
          // Alt+Tab or a touch interrupted during the move: the window must not follow the pointer anymore
          onPointerCancel={() => void (start.current = null)}
          onLostPointerCapture={() => void (start.current = null)}
        >
          <h2>{title}</h2>
          <button type="button" className="tool-button" aria-label="Close" title="Close" onClick={close}>
            <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" fill="none" stroke="currentColor" strokeWidth="1.3" /></svg>
          </button>
        </header>
        {c.menuBar !== undefined && <ComponentView id={c.menuBar} />}
        <div className="ui-window-content">{c.children.map((child) => <ComponentView key={child} id={child} />)}</div>
      </div>
    </>
  );
}
