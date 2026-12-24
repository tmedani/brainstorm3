// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { hasIcon } from './text/Icon';

test('all the icons of Brainstorm have a picture', () => {
  const code = Object.values(import.meta.glob<string>('../../nojava/+org/+brainstorm/+icon/IconLoader.m', { eager: true, query: '?raw', import: 'default' })).join('');
  const names = [...code.matchAll(/icon\/(\w+)\.(gif|png|jpg)/g)].map((m) => m[1]!);
  expect(names.length).toBeGreaterThan(250);
  // The colormaps are drawn with their colors, the logo and the animation are not icons
  expect(names.filter((name) => !hasIcon(name) && !/^(iconColormap.*|bstico|iconLoading)$/.test(name))).toEqual([]);
});
