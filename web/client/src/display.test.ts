// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { expect, test } from 'vitest';
import { getAdvice, isSoftware, readSettings } from './state/display';

test('3D graphics: name of the graphics card, or drawing by the processor', () => {
  for (const name of ['Google SwiftShader', 'ANGLE (Google, Vulkan 1.3.0 (SwiftShader Device (Subzero)), SwiftShader driver)', 'llvmpipe (LLVM 15.0.7, 256 bits)', 'Microsoft Basic Render Driver', 'Apple Software Renderer']) {
    expect(isSoftware(name), name).toBe(true);
  }
  for (const name of ['ANGLE (NVIDIA, NVIDIA RTX A4000/PCIe/SSE2, OpenGL 4.5.0)', 'Apple M2', 'Mesa Intel(R) UHD Graphics 620', 'WebKit WebGL']) expect(isSoftware(name), name).toBe(false);
});

test('3D graphics: advice after the test', () => {
  const info = { name: 'Apple M2', isSoftware: false, version: 'WebGL 2.0', maxSize: 16384 };
  expect(getAdvice(null, null)).toMatch(/graphics acceleration/);
  expect(getAdvice(info, { isCorrect: false, rate: 60 })).toMatch(/not correct/);
  expect(getAdvice(info, { isCorrect: true, rate: 200 })).toMatch(/works/);
  expect(getAdvice(info, { isCorrect: true, rate: 4 })).toMatch(/Fast/);
  expect(getAdvice({ ...info, isSoftware: true }, { isCorrect: true, rate: 4 })).toMatch(/graphics card is not used/);
});

test('display settings: values that are not valid are replaced', () => {
  const defaults = { quality: 1, isSmooth: true, isLowPower: false };
  for (const text of [null, '', '{', 'null', '[]', '{"quality":7,"isSmooth":"no"}']) expect(readSettings(text), String(text)).toEqual(defaults);
  expect(readSettings('{"quality":0.5,"isSmooth":false,"isLowPower":true}')).toEqual({ quality: 0.5, isSmooth: false, isLowPower: true });
});
