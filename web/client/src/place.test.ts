// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { placeMenu } from './menu/place';

test('menus stay in the page and do not cover the first menus', () => {
  // Menu at the right border
  expect(placeMenu({ x: 900, y: 100 }, 200, 300, 1000, 600)).toEqual({ x: 796, y: 100, isLeft: false });
  // Submenus: on the right if there is space, if not on the left
  expect(placeMenu({ x: 300, y: 500, xOther: 100 }, 200, 300, 1000, 600)).toEqual({ x: 300, y: 296, isLeft: false });
  expect(placeMenu({ x: 990, y: 100, xOther: 620 }, 190, 180, 1024, 640)).toEqual({ x: 430, y: 100, isLeft: true });
  // Submenu of a menu that opened to the left: also to the left, if there is space
  expect(placeMenu({ x: 617, y: 100, xOther: 440, isLeft: true }, 170, 180, 1024, 640)).toEqual({ x: 270, y: 100, isLeft: true });
  expect(placeMenu({ x: 317, y: 100, xOther: 140, isLeft: true }, 170, 180, 1024, 640)).toEqual({ x: 317, y: 100, isLeft: false });
});
