// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { addOutput, MAX_OUTPUT } from './text/terminal';

test('messages of MATLAB: same text as in the Command Window', () => {
  expect(addOutput('', 'BST> One\r\nBST> Two\n')).toBe('BST> One\nBST> Two\n');
  // Counters: the previous characters are deleted
  expect(addOutput('Block  1', '\b\b 2')).toBe('Block  2');
  expect(addOutput('ab', '\b\b\b\bc')).toBe('c');
  expect(addOutput('Reading: ', '10%\rReading: 20%')).toBe('Reading: 20%');
  // Colors and links
  expect(addOutput('', '\u001b[31mError\u001b[0m <a href="matlab:edit x">x at 3</a>')).toBe('Error x at 3');
});

test('messages of MATLAB: only the last ones are kept, from the start of a line', () => {
  const text = addOutput('', 'line of text\n'.repeat(40000));
  expect(text.length).toBeLessThanOrEqual(MAX_OUTPUT);
  expect(text.startsWith('line of text\n')).toBe(true);
  expect(text.length).toBeGreaterThan(MAX_OUTPUT - 100);
});

test('messages of MATLAB: a very long line is cut too', () => {
  expect(addOutput('', 'x'.repeat(2 * MAX_OUTPUT)).length).toBe(MAX_OUTPUT);
  expect(addOutput('first line\n', 'y'.repeat(2 * MAX_OUTPUT)).length).toBe(MAX_OUTPUT);
});
