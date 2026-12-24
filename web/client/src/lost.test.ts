// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { getLostText } from './state/lost';

test('the page says why the figures cannot change anymore', () => {
  // Page of an old session: Brainstorm started again on the same port, with another key
  expect(getLostText('refused', '')).toMatch(/old session.*brainstorm web/);
  expect(getLostText('lost', '')).toBe('The connection with Brainstorm is lost.');
  expect(getLostText('stopped', '')).toBe('Brainstorm is closed.');
  expect(getLostText('full', '')).toMatch(/4 pages/);
  expect(getLostText('failed', 'MATLAB stopped.')).toBe('MATLAB stopped.');
  expect(getLostText('failed', '')).not.toBe('');
});
