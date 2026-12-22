// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useRef, type ReactNode } from 'react';

interface DialogProps {
  title: string;
  onClose: () => void;
  children: ReactNode;
  className?: string;
  footer?: ReactNode;
}

/** Window in front of the page. The browser keeps the keyboard inside. */
export function Dialog({ title, onClose, children, className = '', footer }: DialogProps) {
  const ref = useRef<HTMLDialogElement>(null);
  useEffect(() => {
    const element = ref.current!;
    if (!element.open) element.showModal();
    // The first field, or the main button: not the cross
    element.querySelector<HTMLElement>('.dialog-content :is(input, select):enabled, footer .is-primary:enabled')?.focus();
    return () => element.close();
  }, []);
  return (
    <dialog
      ref={ref} className={`dialog ${className}`} aria-label={title}
      onCancel={(e) => {
        e.preventDefault();
        onClose();
      }}
      onKeyDown={(e) => e.stopPropagation()}
    >
      <header>
        <h2>{title}</h2>
        <button type="button" className="tool-button" aria-label="Close" title="Close" onClick={onClose}>
          <svg width="12" height="12" viewBox="0 0 12 12" aria-hidden="true"><path d="M2 2l8 8M10 2l-8 8" fill="none" stroke="currentColor" strokeWidth="1.3" /></svg>
        </button>
      </header>
      <div className="dialog-content">{children}</div>
      {footer && <footer>{footer}</footer>}
    </dialog>
  );
}
