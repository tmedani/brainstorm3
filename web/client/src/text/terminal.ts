// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Characters that are kept */
export const MAX_OUTPUT = 200000;

/** Adds what MATLAB displayed: same result as in its Command Window. */
export function addOutput(old: string, added: string): string {
  // Colors of the terminals, links of the Command Window
  const text = added.replaceAll('\r\n', '\n').replace(/\u001b\[[0-9;]*[A-Za-z]/g, '').replace(/<a href="matlab:[^"]*">(.*?)<\/a>/g, '$1').replace(/<\/?strong>/g, '');
  let out = old;
  // "\b" deletes the previous character, "\r" goes back to the start of the line: counters of some functions
  for (const part of text.split(/([\b]+|\r)/)) {
    if (part.startsWith('\b')) out = out.slice(0, Math.max(0, out.length - part.length));
    else if (part === '\r') out = out.slice(0, out.lastIndexOf('\n') + 1);
    else out += part;
  }
  if (out.length <= MAX_OUTPUT) return out;
  const start = out.length - MAX_OUTPUT;
  const end = out.indexOf('\n', start - 1);
  // Only one very long line: cut in the middle
  return out.slice(end < 0 ? start : end + 1);
}
