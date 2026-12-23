// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

export interface TextPart {
  text: string;
  bold?: boolean;
  italic?: boolean;
  underline?: boolean;
  color?: string;
  /** Exponent or index */
  shift?: 'super' | 'sub';
}

const TAGS = /<(\/?)(html|b|i|u|br|p|font|li|ul|center|strong|em|a|h[1-6]|blockquote|pre|div|body|table|tbody|tr|td|th|sup|sub)(\s[^<>]*)?\/?>/gi;
const ENTITIES: Record<string, string> = { nbsp: ' ', lt: '<', gt: '>', amp: '&', quot: '"', deg: '°' };

/** Undefined if this number is not a character. */
const getCharacter = (code: number) =>
  (code > 0 && code <= 0x10ffff && (code < 0xd800 || code > 0xdfff) ? String.fromCodePoint(code) : undefined);

/**
 * The labels of Brainstorm use some HTML tags. They are never given to the browser as HTML:
 * this function keeps the style of a few known tags, and everything else stays as text.
 *
 * @returns One list of parts for each line
 */
export function parseLabel(label: string): TextPart[][] {
  const lines: TextPart[][] = [[]];
  const count = { bold: 0, italic: 0, underline: 0 };
  const colors: (string | undefined)[] = [];
  let shift: TextPart['shift'];
  const addText = (html: string) => {
    html.split('\n').forEach((line, i) => {
      if (i > 0) lines.push([]);
      const text = line.replace(/&(#\d+|#x[\da-f]+|\w+);/gi, (all, name: string) =>
        name[0] === '#' ? (getCharacter(Number(name.replace('#x', '0x').replace('#X', '0x').replace('#', ''))) ?? all) : (ENTITIES[name.toLowerCase()] ?? all));
      if (text === '') return;
      const part: TextPart = { text };
      if (count.bold > 0) part.bold = true;
      if (count.italic > 0) part.italic = true;
      if (count.underline > 0) part.underline = true;
      const color = colors.at(-1);
      if (color) part.color = color;
      if (shift) part.shift = shift;
      lines.at(-1)!.push(part);
    });
  };
  const change = (name: keyof typeof count, isEnd: boolean) => {
    count[name] = Math.max(0, count[name] + (isEnd ? -1 : 1));
  };
  let position = 0;
  for (const match of label.matchAll(TAGS)) {
    addText(label.slice(position, match.index));
    position = match.index + match[0].length;
    const isEnd = match[1] === '/';
    const tag = match[2]!.toLowerCase();
    if (tag === 'b' || tag === 'strong') change('bold', isEnd);
    else if (/^h\d$/.test(tag)) {
      change('bold', isEnd);
      if (isEnd) lines.push([]);
    } else if (tag === 'i' || tag === 'em') change('italic', isEnd);
    else if (tag === 'u') change('underline', isEnd);
    else if (tag === 'sup' || tag === 'sub') shift = isEnd ? undefined : tag === 'sup' ? 'super' : 'sub';
    else if (tag === 'font') {
      if (isEnd) colors.pop();
      else colors.push(/color\s*=\s*["']?(#[0-9a-f]{3,8}|[a-z]+)/i.exec(match[3] ?? '')?.[1]);
    } else if (tag === 'br' || ((tag === 'p' || tag === 'ul') && lines.at(-1)!.length > 0)) lines.push([]);
    else if (['tr', 'table', 'blockquote', 'div', 'pre'].includes(tag)) {
      if (lines.at(-1)!.length > 0) lines.push([]);
    } else if (tag === 'td' || tag === 'th') {
      // Cells of the same row: on the same line
      if (!isEnd && lines.at(-1)!.length > 0) addText('\u2003');
    } else if (tag === 'li' && !isEnd) {
      if (lines.at(-1)!.length > 0) lines.push([]);
      addText('• ');
    }
  }
  addText(label.slice(position));
  // No empty line at the beginning and at the end
  while (lines.length > 1 && lines[0]!.length === 0) lines.shift();
  while (lines.length > 1 && lines.at(-1)!.length === 0) lines.pop();
  return lines;
}

// Without any style: cm^3
const getLines = (label: string) => parseLabel(label).map((parts) => parts.map((p) => (p.shift === 'super' ? `^${p.text}` : p.text)).join(''));

/** Same text without any style, on one line. */
export const plainText = (label: string): string => getLines(label).join(' ').trim();

/** Tooltips: same text without any style, with its lines. */
export const plainLines = (label: string): string => getLines(label).join('\n').trim();
