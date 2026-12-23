// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Part of a text with the same style */
interface TextRun {
  text: string;
  isBold: boolean;
  isItalic: boolean;
  /** Size relative to the font, and vertical shift in "em" (up: positive) */
  size: number;
  shift: number;
}

export interface TextStyle {
  /** In pixels */
  size: number;
  isBold: boolean;
  isItalic: boolean;
}

const SYMBOLS: Record<string, string> = {
  alpha: 'α', beta: 'β', gamma: 'γ', delta: 'δ', epsilon: 'ε', zeta: 'ζ', eta: 'η', theta: 'θ', iota: 'ι', kappa: 'κ', lambda: 'λ', mu: 'μ', nu: 'ν',
  xi: 'ξ', pi: 'π', rho: 'ρ', sigma: 'σ', tau: 'τ', upsilon: 'υ', phi: 'φ', chi: 'χ', psi: 'ψ', omega: 'ω', Gamma: 'Γ', Delta: 'Δ', Theta: 'Θ',
  Lambda: 'Λ', Xi: 'Ξ', Pi: 'Π', Sigma: 'Σ', Phi: 'Φ', Psi: 'Ψ', Omega: 'Ω', times: '×', cdot: '·', pm: '±', leq: '≤', geq: '≥', neq: '≠',
  approx: '≈', infty: '∞', circ: '°', leftarrow: '←', rightarrow: '→', uparrow: '↑', downarrow: '↓', partial: '∂', int: '∫', sum: 'Σ', bullet: '•',
  deg: '°', sqrt: '√', div: '÷', in: '∈',
};

/** Simple TeX syntax of MATLAB: \bf, \it, _{index}, ^{exponent}, Greek letters. */
export function parseTex(text: string, style: { isBold: boolean; isItalic: boolean }): TextRun[] {
  const runs: TextRun[] = [];
  let state = { ...style, size: 1, shift: 0 };
  const stack: (typeof state)[] = [];
  /** Style of the next character only: index or exponent without braces */
  let single: typeof state | null = null;
  const add = (c: string) => {
    const s = single ?? state;
    single = null;
    const last = runs.at(-1);
    if (last && last.isBold === s.isBold && last.isItalic === s.isItalic && last.size === s.size && last.shift === s.shift) last.text += c;
    else runs.push({ text: c, ...s });
  };
  for (let i = 0; i < text.length; i++) {
    const c = text[i]!;
    if (c === '\\') {
      const name = /^(bf|it|rm|sl|fontname\{[^}]*\}|fontsize\{[^}]*\}|color(\[rgb\])?\{[^}]*\}|[a-zA-Z]+)/.exec(text.slice(i + 1))?.[0];
      if (!name) {
        // Character after a backslash
        i++;
        if (i < text.length) add(text[i]!);
        continue;
      }
      i += name.length;
      if (name === 'bf') state = { ...state, isBold: true };
      else if (name === 'it' || name === 'sl') state = { ...state, isItalic: true };
      else if (name === 'rm') state = { ...state, isBold: false, isItalic: false };
      else if (!/\{/.test(name)) {
        // The name of the symbol can be followed by a text without space: \muV
        const symbol = Object.keys(SYMBOLS).filter((s) => name.startsWith(s)).sort((a, b) => b.length - a.length)[0];
        if (symbol) {
          i -= name.length - symbol.length;
          add(SYMBOLS[symbol]!);
          if (text[i + 1] === ' ') i++;
        } else {
          add(`\\${name}`);
        }
      }
    } else if (c === '_' || c === '^') {
      const next = { ...state, size: state.size * 0.72, shift: state.shift + (c === '_' ? -0.22 : 0.38) * state.size };
      if (text[i + 1] === '{') {
        stack.push(state);
        state = next;
        i++;
      } else {
        single = next;
      }
    } else if (c === '{') {
      stack.push(state);
    } else if (c === '}') {
      state = stack.pop() ?? state;
    } else {
      add(c);
    }
  }
  return runs;
}

export const FONT = "'Source Sans 3 Variable', 'Segoe UI', sans-serif";
/** Height of a line */
export const LINE = 1.22;

type Context = CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D;

/** Text with one or several lines, ready to be drawn. */
export interface TextBlock {
  width: number;
  height: number;
  lines: { runs: TextRun[]; width: number }[];
  style: TextStyle;
}

const setFont = (ctx: Context, run: TextRun, size: number) => void (ctx.font = `${run.isItalic ? 'italic ' : ''}${run.isBold ? 600 : 400} ${size * run.size}px ${FONT}`);

/** The text of MATLAB: one string, or one string for each line. */
export function toLines(value: unknown): string[] {
  const list = Array.isArray(value) ? value.map(String) : [typeof value === 'number' ? String(value) : ((value as string) ?? '')];
  return list.flatMap((s) => s.split('\n'));
}

export function layoutText(ctx: Context, lines: string[], style: TextStyle, isTex: boolean): TextBlock {
  let width = 0;
  const list = lines.map((line) => {
    const runs = isTex ? parseTex(line, style) : [{ text: line, isBold: style.isBold, isItalic: style.isItalic, size: 1, shift: 0 }];
    let w = 0;
    for (const run of runs) {
      setFont(ctx, run, style.size);
      w += ctx.measureText(run.text).width;
    }
    width = Math.max(width, w);
    return { runs, width: w };
  });
  return { width, height: list.length * LINE * style.size, lines: list, style };
}

/** (x, y): top-left corner of the text. The color must be set before. */
export function drawTextBlock(ctx: Context, block: TextBlock, x: number, y: number, align: string): void {
  const { size } = block.style;
  ctx.textAlign = 'left';
  ctx.textBaseline = 'alphabetic';
  block.lines.forEach((line, i) => {
    let left = x + (align === 'center' ? (block.width - line.width) / 2 : align === 'right' ? block.width - line.width : 0);
    const base = y + (i * LINE + 0.94) * size;
    for (const run of line.runs) {
      setFont(ctx, run, size);
      ctx.fillText(run.text, left, base - run.shift * size);
      left += ctx.measureText(run.text).width;
    }
  });
}

/** Top-left corner, relative to the position of the text. */
/** Rectangle of a text around its position, in pixels, with its rotation in radians. */
export function getTextBox(block: TextBlock, horizontal: string, vertical: string, angle: number): { left: number; top: number; width: number; height: number } {
  const [dx, dy] = getTextOffset(block, horizontal, vertical);
  if (!angle) return { left: dx, top: dy, width: block.width, height: block.height };
  const [c, s] = [Math.cos(angle), Math.sin(angle)];
  const corners = [[dx, dy], [dx + block.width, dy], [dx, dy + block.height], [dx + block.width, dy + block.height]] as const;
  const xs = corners.map(([x, y]) => x * c + y * s);
  const ys = corners.map(([x, y]) => -x * s + y * c);
  const [left, top] = [Math.min(...xs), Math.min(...ys)];
  return { left, top, width: Math.max(...xs) - left, height: Math.max(...ys) - top };
}

export function getTextOffset(block: TextBlock, horizontal: string, vertical: string): [number, number] {
  const { size } = block.style;
  const x = horizontal === 'center' ? -block.width / 2 : horizontal === 'right' ? -block.width : 0;
  const y = {
    top: 0, cap: -0.2 * size, middle: -block.height / 2, bottom: -block.height, baseline: -block.height + (LINE - 0.94) * size,
  }[vertical] ?? 0;
  return [x, y];
}
