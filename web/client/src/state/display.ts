// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';

/** Settings of the 3D drawing, for this web browser on this computer */
export interface DisplaySettings {
  /** Number of points computed for one point of the screen, in each direction: 0.5, 1 or 2 */
  quality: number;
  /** Smooth edges (antialiasing) */
  isSmooth: boolean;
  /** Computer with two graphics cards: ask for the one that uses less energy */
  isLowPower: boolean;
}
export interface GraphicsInfo {
  /** Graphics card, as the web browser describes it */
  name: string;
  isSoftware: boolean;
  version: string;
  maxSize: number;
}
export interface GraphicsTest {
  isCorrect: boolean;
  /** Images per second */
  rate: number;
}

export const QUALITIES = [0.5, 1, 2];
const STORAGE_KEY = 'brainstorm-display';

export function readSettings(text: string | null): DisplaySettings {
  let saved: Partial<DisplaySettings> | null = null;
  try {
    saved = JSON.parse(text ?? 'null');
  } catch { /* Default values */ }
  return {
    quality: QUALITIES.includes(saved?.quality as number) ? saved!.quality! : 1,
    isSmooth: typeof saved?.isSmooth === 'boolean' ? saved.isSmooth : true,
    isLowPower: saved?.isLowPower === true,
  };
}

export const useDisplay = create<DisplaySettings>(() => readSettings(globalThis.localStorage?.getItem(STORAGE_KEY) ?? null));
useDisplay.subscribe((settings) => globalThis.localStorage?.setItem(STORAGE_KEY, JSON.stringify(settings)));

export const isSoftware = (name: string): boolean => /swiftshader|llvmpipe|softpipe|software|basic render/i.test(name);

/** What the user can do, in simple words */
export function getAdvice(info: GraphicsInfo | null, test: GraphicsTest | null): string {
  if (!info) return 'This web browser has no 3D graphics (WebGL 2). Turn on "Use graphics acceleration when available" in its settings and start it again, or use another web browser.';
  if (test && !test.isCorrect) return 'The test picture is not correct. Update the web browser and the driver of the graphics card, or use another web browser.';
  const isSlow = test !== null && test.rate < 20;
  if (info.isSoftware) {
    return `The graphics card is not used: the processor draws the 3D figures${isSlow ? ', slowly' : ''}. Turn on "Use graphics acceleration when available" in the settings of the web browser. In a remote desktop, use the web browser of your own computer.${isSlow ? ' With "Fast", the figures move better.' : ''}`;
  }
  if (isSlow) return 'The 3D drawing is correct but slow. Select "Fast", or close other programs that use the graphics card.';
  return test ? 'The 3D drawing works.' : 'The graphics card is used. Click on "Test" to check the drawing and its speed.';
}
