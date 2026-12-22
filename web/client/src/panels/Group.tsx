// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { ReactNode } from 'react';

/** Box with a title in its border, as in the desktop version. */
export function Group({ title, isDisabled, children, className = '' }: { title: string; isDisabled?: boolean; children: ReactNode; className?: string }) {
  return (
    <fieldset className={`group ${className}`} disabled={isDisabled}>
      <legend>{title}</legend>
      {children}
    </fieldset>
  );
}

interface SliderProps {
  label: string;
  value: number;
  min?: number;
  max?: number;
  text?: string;
  isDisabled?: boolean;
  title?: string;
  onChange: (value: number) => void;
}

/** Slider with its value on the right. */
export function Slider({ label, value, min = 0, max = 100, text, isDisabled, title, onChange }: SliderProps) {
  return (
    <label className={`slider${isDisabled ? ' is-disabled' : ''}`} title={title}>
      <span>{label}</span>
      <input type="range" min={min} max={max} value={value} disabled={isDisabled} onChange={(e) => onChange(Number(e.target.value))} style={{ '--fill': `${(100 * (value - min)) / (max - min)}%` } as React.CSSProperties} />
      <output>{text ?? `${value}%`}</output>
    </label>
  );
}
