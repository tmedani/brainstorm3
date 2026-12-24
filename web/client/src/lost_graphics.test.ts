// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// The graphics card stops. WebGL is simulated.
import { afterEach, beforeEach, expect, test, vi } from 'vitest';

const gpu = vi.hoisted(() => ({ lost: (() => {}) as () => void, dispose: vi.fn(), created: 0, isLost: false, lostInDrawing: false, isRefused: false }));
vi.mock('three', async (importOriginal) => ({
  ...(await importOriginal<typeof import('three')>()),
  WebGLRenderer: class {
    constructor() {
      if (gpu.isRefused) throw new Error('Web page caused context loss and was blocked');
      gpu.created++;
      gpu.isLost = false;
    }
    domElement = { width: 0, height: 0, addEventListener: (type: string, callback: () => void) => void (type === 'webglcontextlost' && (gpu.lost = callback)) };
    info = { programs: [] };
    capabilities = { maxTextureSize: 16384 };
    dispose = gpu.dispose;
    setPixelRatio() {}
    setSize() {}
    setViewport() {}
    setScissor() {}
    setScissorTest() {}
    setClearColor() {}
    clear() {}
    render() {
      if (gpu.lostInDrawing) gpu.isLost = true;
    }
    getContext() {
      return { isContextLost: () => gpu.isLost, readPixels: () => {} };
    }
  },
}));

import { Graphics } from './graphics/objects';
import { takePicture } from './graphics/picture';
import { isWebGL } from './graphics/scene3d';

const drawImage = vi.fn();
const graphics = new Graphics();
graphics.load({ number: 1, deleted: [], objects: [
  { h: 1, type: 'figure', parent: 0, set: {} },
  { h: 2, type: 'axes', parent: 1, set: {} },
  { h: 3, type: 'patch', parent: 2, set: {
    vertices: { rows: 3, columns: 3, pages: 1, values: Float64Array.of(0, 1, 0, 0, 0, 1, 0, 0, 0) },
    faces: { rows: 1, columns: 3, pages: 1, values: Float64Array.of(1, 2, 3) },
  } },
], axes: { h: 2, is3D: true, xlim: [0, 1], ylim: [0, 1], clim: [0, 1], camera: { position: [0, 0, 10], target: [0, 0, 0], up: [0, 1, 0], half: 1 } } });

beforeEach(() => {
  vi.useFakeTimers();
  drawImage.mockClear();
  gpu.dispose.mockClear();
  Object.assign(gpu, { isLost: false, lostInDrawing: false, isRefused: false });
  const ctx = { setTransform: vi.fn(), fillRect: vi.fn(), save: vi.fn(), restore: vi.fn(), drawImage };
  vi.stubGlobal('document', { fonts: { ready: Promise.resolve() }, createElement: () => ({ getContext: () => ctx, toDataURL: () => 'data:image/png;base64,picture' }) });
});
afterEach(() => vi.useRealTimers());

test('picture of a 3D figure', async () => {
  expect(await takePicture(graphics, 1, 1)).toBe('picture');
  expect(drawImage).toHaveBeenCalledTimes(1);
});

test('the picture waits until the graphics card works again', async () => {
  gpu.isLost = true;
  const picture = takePicture(graphics, 1, 1);
  await vi.advanceTimersByTimeAsync(1000);
  expect(drawImage).not.toHaveBeenCalled();
  gpu.isLost = false;
  await vi.advanceTimersByTimeAsync(1000);
  expect(await picture).toBe('picture');
  expect(drawImage).toHaveBeenCalledTimes(1);
});

test('no empty picture: error when the graphics card does not come back, or stops during the drawing', async () => {
  gpu.lostInDrawing = true;
  const picture = takePicture(graphics, 1, 1).catch((err: Error) => err.message);
  await vi.advanceTimersByTimeAsync(20000);
  expect(await picture).toMatch(/3D graphics/);
  expect(drawImage).not.toHaveBeenCalled();
});

test('no empty picture: the figure is closed during the wait', async () => {
  gpu.isLost = true;
  const other = new Graphics();
  other.load({ number: 1, deleted: [], objects: [{ h: 1, type: 'figure', parent: 0, set: {} }, { h: 2, type: 'axes', parent: 1, set: {} }],
    axes: { h: 2, is3D: true, xlim: [0, 1], ylim: [0, 1], clim: [0, 1], camera: { position: [0, 0, 10], target: [0, 0, 0], up: [0, 1, 0], half: 1 } } });
  const picture = takePicture(other, 1, 1).catch((err: Error) => err.message);
  await vi.advanceTimersByTimeAsync(300);
  other.load({ number: 2, deleted: [2, 1], objects: [], axes: [] });
  await vi.advanceTimersByTimeAsync(1000);
  expect(await picture).toMatch(/closed/);
});

test('a new canvas replaces the lost one: the old one is released', () => {
  isWebGL();
  const { created } = gpu;
  gpu.isLost = true;
  gpu.lost();
  vi.advanceTimersByTime(2000);
  isWebGL();
  expect(gpu.created).toBe(created + 1);
  expect(gpu.dispose).toHaveBeenCalledTimes(1);
});

test('the browser refuses a new canvas after a loss: the page tries again, and does not say that there are no 3D graphics', async () => {
  isWebGL();
  gpu.isLost = true;
  gpu.isRefused = true;
  gpu.lost();
  vi.advanceTimersByTime(2000);
  expect(isWebGL()).toBe(true);
  const refused = takePicture(graphics, 1, 1).catch((err: Error) => err.message);
  await vi.advanceTimersByTimeAsync(9000);
  expect(await refused).toMatch(/do not work now/);
  gpu.isRefused = false;
  await vi.advanceTimersByTimeAsync(11000);
  expect(await takePicture(graphics, 1, 1)).toBe('picture');
});
