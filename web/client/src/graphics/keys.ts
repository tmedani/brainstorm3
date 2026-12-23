// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Number of clicks at the same place: PointerEvent.detail is always 0 when a button is pressed. */
export class ClickCounter {
  private last = { x: 0, y: 0, button: -1, time: -Infinity, count: 0 };

  press(x: number, y: number, button: number, time: number): number {
    const { last } = this;
    const isSame = last.button === button && time - last.time < 500 && Math.hypot(x - last.x, y - last.y) < 5;
    // The third click is a new click, as in MATLAB
    const count = isSame && last.count === 1 ? 2 : 1;
    this.last = { x, y, button, time, count };
    return count;
  }

  /** The mouse moved with the button pressed: the next click is a new one */
  reset(): void {
    this.last.count = 0;
  }
}

const NAMES: Record<string, string> = {
  ArrowLeft: 'leftarrow', ArrowRight: 'rightarrow', ArrowUp: 'uparrow', ArrowDown: 'downarrow', PageUp: 'pageup', PageDown: 'pagedown', Home: 'home', End: 'end',
  Enter: 'return', Escape: 'escape', ' ': 'space', Backspace: 'backspace', Delete: 'delete', Insert: 'insert', Control: 'control', Shift: 'shift', Alt: 'alt', Meta: 'control',
  '-': 'hyphen', '=': 'equal', ',': 'comma', '.': 'period', '/': 'slash', '\\': 'backslash', '[': 'leftbracket', ']': 'rightbracket', "'": 'quote', ';': 'semicolon', '`': 'backquote',
};
const PAD: Record<string, string> = {
  NumpadAdd: 'add', NumpadSubtract: 'subtract', NumpadMultiply: 'multiply', NumpadDivide: 'divide', NumpadDecimal: 'decimal', NumpadEnter: 'return',
};
const SPECIAL: Record<string, number> = { ArrowLeft: 28, ArrowRight: 29, ArrowUp: 30, ArrowDown: 31, Enter: 13, Escape: 27, Backspace: 8, Delete: 127 };

export const getModifierNames = (e: { shiftKey: boolean; ctrlKey: boolean; metaKey: boolean; altKey: boolean }): string[] =>
  [e.shiftKey && 'shift', (e.ctrlKey || e.metaKey) && 'control', e.altKey && 'alt'].filter((name) => name !== false);

/** Properties Key and Character of the keyboard events of MATLAB. Null: this key is for the browser */
export function getMatlabKey(e: { key: string; code: string; shiftKey: boolean; ctrlKey: boolean; metaKey: boolean; altKey: boolean }): { key: string; character: string } | null {
  const { key, code } = e;
  if (['Tab', 'F5', 'F11', 'F12', 'Dead', 'Process', 'Unidentified', 'CapsLock', 'NumLock', 'ContextMenu', 'AltGraph'].includes(key)) return null;
  let name = PAD[code] ?? NAMES[key];
  if (!name && /^Numpad\d$/.test(code) && /^\d$/.test(key)) name = `numpad${key}`;
  if (!name && /^F\d+$/.test(key)) name = key.toLowerCase();
  if (!name && key.length === 1) {
    // With Shift, the name is the one of the key and not of the character: Shift+1 is "1"
    if (/^Digit\d$/.test(code)) name = code.slice(5);
    else name = { Equal: 'equal', Minus: 'hyphen', Comma: 'comma', Period: 'period', Slash: 'slash' }[code] ?? key.toLowerCase();
  }
  if (!name) return null;
  const isLetter = /^[a-z]$/i.test(key);
  const character = (e.ctrlKey || e.metaKey) && isLetter ? String.fromCharCode(key.toUpperCase().charCodeAt(0) - 64)
    : key.length === 1 ? key : SPECIAL[key] ? String.fromCharCode(SPECIAL[key]) : '';
  return { key: name, character };
}
