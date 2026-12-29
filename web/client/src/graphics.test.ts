// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { describe, expect, test, vi } from 'vitest';
import type { MatlabArray } from './api/decode';
import type { AxesInfo, Camera, DrawMessage } from './api/types';
import { getProjection, panCamera, project, rollCamera, rotateCamera, zoomCamera } from './graphics/camera';
import { getColorIndex, toRgba } from './graphics/colors';
import { drawAxesBackground, drawObject, getAxesView, getPatchAlpha, scanTriangle, traceLine, type Context } from './graphics/canvas2d';
import { getMesh } from './graphics/geometry';
import { ClickCounter, getMatlabKey } from './graphics/keys';
import { getBox, getScale, type Scale } from './graphics/layout';
import { drawSample } from './graphics/legend';
import { Graphics } from './graphics/objects';
import { isBlended } from './graphics/painter';
import { findObject } from './graphics/pick';
import { getSphere, sortTriangles } from './graphics/scene3d';
import { getTextBox, parseTex, toLines, type TextBlock } from './graphics/text';

const empty: DrawMessage = { number: 1, objects: [], axes: [], deleted: [] };
const array = (rows: number, values: MatlabArray['values']): MatlabArray => ({ rows, columns: values.length / rows, pages: 1, values });
const round = (list: number[]) => list.map((v) => Math.round(v * 1e6) / 1e6 + 0);

describe('mouse', () => {
  test('double-click: same place, same button, short time', () => {
    const counter = new ClickCounter();
    expect(counter.press(10, 10, 0, 0)).toBe(1);
    expect(counter.press(11, 10, 0, 200)).toBe(2);
    expect(counter.press(11, 10, 0, 300)).toBe(1);
    expect(counter.press(11, 10, 0, 900)).toBe(1);
    expect(counter.press(40, 10, 0, 1000)).toBe(1);
    expect(counter.press(40, 10, 2, 1100)).toBe(1);
    counter.reset();
    expect(counter.press(40, 10, 2, 1200)).toBe(1);
    expect(counter.press(40, 10, 2, 1300)).toBe(2);
  });
});

describe('patches and surfaces', () => {
  const get = (set: Record<string, unknown>, type = 'patch') => {
    const graphics = new Graphics();
    graphics.apply({ ...empty, objects: [{ h: 1, type: 'figure', parent: 0, set: {} }, { h: 2, type: 'axes', parent: 1, set: {} }, { h: 3, type, parent: 2, set }] });
    return { graphics, object: graphics.objects.get(3)! };
  };

  test('opacity: one value, one per vertex, one per face', () => {
    const table = array(3, Float64Array.of(0.2, NaN, 0.8));
    expect(getPatchAlpha(get({ facealpha: 0.5 }).object, 'facealpha', 0, 0, 1)).toBe(0.5);
    expect(getPatchAlpha(get({ facealpha: 'flat' }).object, 'facealpha', 0, 0, 1)).toBe(1);
    const { object } = get({ facealpha: 'flat', edgealpha: 'interp', facevertexalphadata: table });
    expect(getPatchAlpha(object, 'facealpha', 0, 2, 1)).toBe(0.8);
    expect(getPatchAlpha(object, 'edgealpha', 0, 1, 1)).toBe(1);
    expect(getPatchAlpha(object, 'facealpha', 0, 2, 3)).toBe(0.2);
    expect(getPatchAlpha(get({ facealpha: 'interp', facevertexalphadata: array(3, new Float64Array([0.2, 0.4, 0.8])) }).object, 'facealpha', 0, 2, 3)).toBe(0.8);
  });

  test('the triangles are computed again only when it is necessary', () => {
    const { graphics, object } = get({ vertices: array(3, Float64Array.of(0, 1, 0, 0, 0, 1, 0, 0, 0)), faces: array(1, Float64Array.of(1, 2, 3)), edgecolor: 'none' });
    const mesh = getMesh(object);
    expect(mesh?.edges).toHaveLength(0);
    expect(getMesh(object)).toBe(mesh);
    graphics.apply({ ...empty, number: 2, objects: [{ h: 3, type: 'patch', parent: 2, set: { edgecolor: [0, 0, 0] } }] });
    expect(getMesh(graphics.objects.get(3)!)?.edges).toHaveLength(6);
  });

  test('surface: a new YData is visible', () => {
    const { graphics, object } = get({ xdata: array(1, Float64Array.of(0, 1)), ydata: array(2, Float64Array.of(0, 1)), zdata: array(2, Float64Array.of(0, 0, 0, 0)) }, 'surface');
    expect(getMesh(object)!.positions[4]).toBe(1);
    graphics.apply({ ...empty, number: 2, objects: [{ h: 3, type: 'surface', parent: 2, set: { ydata: array(2, Float64Array.of(0, 5)) } }] });
    expect(getMesh(graphics.objects.get(3)!)!.positions[4]).toBe(5);
  });
});

describe('objects of the figures', () => {
  const make = () => {
    const graphics = new Graphics();
    graphics.apply({ ...empty, objects: [
      { h: 1, type: 'figure', parent: 0, set: { position: [1, 1, 400, 300] } },
      { h: 2, type: 'axes', parent: 1, set: { units: 'normalized', position: [0.25, 0, 0.5, 1] } },
      { h: 3, type: 'line', parent: 2, set: { linewidth: 2 } },
      { h: 4, type: 'line', parent: 2, set: {} },
    ] });
    return graphics;
  };
  test('the last object is the first child, the order can change', () => {
    const graphics = make();
    expect(graphics.get(2)!.children).toEqual([4, 3]);
    expect([...graphics.apply({ ...empty, number: 2, objects: { h: 2, type: 'axes', parent: 1, set: {}, children: [3, 4] } })!]).toEqual([1]);
    expect(graphics.get(2)!.children).toEqual([3, 4]);
  });
  test('only the properties that changed', () => {
    const graphics = make();
    const { version } = graphics.get(3)!;
    graphics.apply({ ...empty, number: 2, objects: { h: 3, type: 'line', parent: 2, set: { color: [1, 0, 0] } } });
    expect(graphics.get(3)!.num('linewidth')).toBe(2);
    expect(graphics.get(3)!.rgb('color')).toEqual([1, 0, 0]);
    expect(graphics.get(3)!.version).toBeGreaterThan(version);
    // Older message
    expect(graphics.apply({ ...empty, number: 2, deleted: 1 })).toBeNull();
    expect(graphics.get(3)).toBeDefined();
  });
  test('the title and the labels follow the size of the texts of the axes', () => {
    const graphics = make();
    const info: AxesInfo = { h: 2, xlim: [0, 1], ylim: [0, 1], clim: [0, 1], is3D: false };
    graphics.apply({ ...empty, number: 2, axes: { ...info, fontsize: 8 }, objects: [
      { h: 2, type: 'axes', parent: 1, set: { title: 5, xlabel: 6 } },
      { h: 5, type: 'text', parent: 2, set: {} },
      { h: 6, type: 'text', parent: 2, set: { fontsize: 9, fontsizemode: 'manual' } },
    ] });
    const getSizes = () => [2, 5, 6, 4].map((h) => graphics.get(h)!.num('fontsize'));
    expect(round(getSizes().slice(0, 3))).toEqual([8, 8.8, 9]);
    graphics.apply({ ...empty, number: 3, axes: { ...info, fontsize: 10 } });
    expect(round(getSizes().slice(0, 3))).toEqual([10, 11, 9]);
    // Label created later
    graphics.apply({ ...empty, number: 4, objects: [{ h: 2, type: 'axes', parent: 1, set: { ylabel: 7 } }, { h: 7, type: 'text', parent: 2, set: {} }] });
    expect(graphics.get(7)!.num('fontsize')).toBe(11);
  });
  test('the content of a closed figure is deleted', () => {
    const graphics = make();
    graphics.apply({ ...empty, number: 2, deleted: [1] });
    expect(graphics.objects.size).toBe(0);
    expect(graphics.figures).toEqual([]);
  });
  test('position and scale: from the bottom in MATLAB, from the top in the browser', () => {
    const graphics = make();
    expect(getBox(graphics, graphics.get(2)!)).toEqual({ x: 100, y: 0, width: 200, height: 300 });
    graphics.apply({ ...empty, number: 2, axes: { h: 2, xlim: [0, 10], ylim: [-1, 1], clim: [0, 1], is3D: false } });
    const scale = getScale(graphics, graphics.get(2)!);
    expect(round([scale.x(0), scale.x(10), scale.y(-1), scale.y(1), scale.y(0)])).toEqual([100, 300, 300, 0, 150]);
    graphics.apply({ ...empty, number: 3, objects: { h: 2, type: 'axes', parent: 1, set: { ydir: 'reverse', xscale: 'log' } }, axes: { h: 2, xlim: [1, 100], ylim: [0, 1], clim: [0, 1], is3D: false } });
    const other = getScale(graphics, graphics.get(2)!);
    expect(round([other.x(10), other.y(0), other.y(1)])).toEqual([200, 0, 300]);
  });
});

describe('drawing', () => {
  /** Remembers the calls and the colors */
  const record = () => {
    const calls: string[] = [];
    const ctx = new Proxy({} as Record<string, unknown>, {
      get: (target, name: string) => target[name] ?? ((...args: unknown[]) => { calls.push(`${name}(${args.join(' ')})`); }),
      set: (target, name: string, value) => { target[name] = value; calls.push(`${name}=${value}`); return true; },
    });
    return { calls, ctx: ctx as unknown as Context };
  };
  const make = (set: Record<string, unknown>, color = [1, 1, 1]) => {
    const graphics = new Graphics();
    graphics.apply({ ...empty, objects: [
      { h: 1, type: 'figure', parent: 0, set: { position: [1, 1, 400, 300] } },
      { h: 2, type: 'axes', parent: 1, set: { units: 'normalized', position: [0, 0, 1, 1], color } },
      { h: 3, type: 'line', parent: 2, set },
    ], axes: { h: 2, xlim: [0, 1], ylim: [0, 1], clim: [0, 1], is3D: false } });
    return graphics;
  };
  test('legend: a marker without line, a line without marker, both', () => {
    const draw = (set: Record<string, unknown>) => {
      const { calls, ctx } = record();
      drawSample(ctx, make(set).get(3)!, 0, 5, 22);
      return calls.join(' ');
    };
    const marker = draw({ linestyle: 'none', marker: '^', markerfacecolor: [1, 0, 0] });
    expect(marker).not.toContain('moveTo(0 5)');
    expect(marker).toContain('closePath()');
    expect(marker).toContain('fill()');
    expect(draw({})).toContain('moveTo(0 5) lineTo(22 5) stroke()');
    expect(draw({})).not.toContain('closePath()');
    expect(draw({ marker: 's' })).toMatch(/moveTo\(0 5\).*rect\(/);
  });
  test('the gray of the empty cells of an image is not the one of the page', () => {
    const theme = { background: 'page', empty: 'empty', axis: 'axis', text: 'text', grid: 'grid', line: 'line' };
    const draw = (color: number[]) => {
      const { calls, ctx } = record();
      const graphics = make({}, color);
      drawAxesBackground(ctx, getAxesView(graphics, graphics.get(2)!, 300, theme));
      return calls[0];
    };
    expect(draw([1, 1, 1])).toBe('fillStyle=page');
    expect(draw([0.8, 0.8, 0.8])).toBe('fillStyle=page');
    expect(draw([0.9, 0.9, 0.9])).toBe('fillStyle=empty');
  });
  test('a gray line is darker than the grid', () => {
    const theme = { background: 'page', empty: 'empty', axis: 'axis', text: 'text', grid: 'grid', line: 'line' };
    const draw = (gray: number) => {
      const { calls, ctx } = record();
      const row = (...values: number[]): MatlabArray => ({ rows: 1, columns: values.length, pages: 1, values: new Float64Array(values) });
      const graphics = make({ color: [gray, gray, gray], xdata: row(0, 1), ydata: row(0, 1) });
      drawObject(ctx, getAxesView(graphics, graphics.get(2)!, 300, theme), graphics.get(3)!);
      return calls.find((c) => c.startsWith('strokeStyle='));
    };
    expect(draw(0)).toBe('strokeStyle=line');
    // Limits of 99% of the energy in the figure of a filter
    expect(draw(0.7)).toBe('strokeStyle=axis');
    expect(draw(0.8)).toBe('strokeStyle=grid');
  });
  test.each([1, -1])('long signal: the lines that cross the border of the axes stay visible (direction %s)', (direction) => {
    // 3000 points, but only two of them are close to the axes: one on each side
    const n = 3000;
    const x = Float64Array.from({ length: n }, (_, i) => (i < n / 2 ? -1 - (n / 2 - i) : 1 + (i - n / 2)));
    const y = Float64Array.from({ length: n }, (_, i) => (i < n / 2 ? 0 : 100));
    const { calls, ctx } = record();
    const box = { x: 0, y: 0, width: 200, height: 100 };
    // x from -0.5 to 0.5 in the axes
    traceLine(ctx, x, y, { linearX: [direction * 200, 100], linearY: [1, 0], box } as unknown as Scale);
    const points = calls.map((c) => c.match(/^(moveTo|lineTo)\((\S+) (\S+)\)$/)!).map((m) => [Number(m[2]), Number(m[3])] as const);
    expect(points.length).toBe(2);
    const [left, right] = [...points].sort((a, b) => a[0] - b[0]) as [readonly [number, number], readonly [number, number]];
    expect(left[0]).toBeLessThan(0);
    expect(right[0]).toBeGreaterThan(200);
    expect([left[1], right[1]].sort((a, b) => a - b)).toEqual([0, 100]);
  });
});

describe('object under the mouse', () => {
  // Measured in MATLAB with real clicks above and below the object: a line can be clicked when it crosses a square of
  // 7 x 7 pixels around the mouse, the radius of the marker is added. Figure of 400 x 300 pixels
  const row = (...values: number[]): MatlabArray => ({ rows: 1, columns: values.length, pages: 1, values: new Float64Array(values) });
  const reach = (set: Record<string, unknown>, is3D: boolean) => {
    const graphics = new Graphics();
    graphics.apply({ ...empty, objects: [
      { h: 1, type: 'figure', parent: 0, set: { position: [1, 1, 400, 300] } },
      { h: 2, type: 'axes', parent: 1, set: { units: 'normalized', position: [0, 0, 1, 1] } },
      { h: 3, type: 'line', parent: 2, set },
    ], axes: { h: 2, xlim: [0, 400], ylim: [0, 300], clim: [0, 1], is3D: false } });
    const view = getAxesView(graphics, graphics.get(2)!, 300, null);
    // Same view, with a camera above the figure
    const camera: Camera | null = is3D ? { position: [200, 150, 1000], target: [200, 150, 0], up: [0, 1, 0], half: 150 } : null;
    return Array.from({ length: 20 }, (_, d) => d).filter((d) => findObject({} as Context, view, camera, 200, 150 + d).h === 3).pop();
  };
  test.each([false, true])('distance to a line and to a marker (3D: %s)', (is3D) => {
    expect(reach({ xdata: row(0, 400), ydata: row(150, 150) }, is3D)).toBe(3);
    expect(reach({ xdata: row(0, 400), ydata: row(150, 150), linewidth: 5 }, is3D)).toBe(3);
    expect(reach({ xdata: row(50, 350), ydata: row(50, 250) }, is3D)).toBe(5);
    const marker = (size: number) => reach({ xdata: row(200), ydata: row(150), linestyle: 'none', marker: 'o', markersize: size }, is3D);
    expect([2, 4, 8].map(marker)).toEqual([4, 5, 8]);
  });
  test('mesh without faces: only its edges can be clicked', () => {
    const graphics = new Graphics();
    const column = (rows: number, ...values: number[]): MatlabArray => ({ rows, columns: values.length / rows, pages: 1, values: new Float64Array(values) });
    graphics.apply({ ...empty, objects: [
      { h: 1, type: 'figure', parent: 0, set: { position: [1, 1, 400, 300] } },
      { h: 2, type: 'axes', parent: 1, set: { units: 'normalized', position: [0, 0, 1, 1] } },
      { h: 3, type: 'patch', parent: 2, set: { vertices: column(3, 100, 300, 200, 100, 100, 250, 0, 0, 0), faces: column(1, 1, 2, 3), facecolor: 'none', edgecolor: [1, 0, 0] } },
    ], axes: { h: 2, xlim: [0, 400], ylim: [0, 300], clim: [0, 1], is3D: true } });
    const view = getAxesView(graphics, graphics.get(2)!, 300, null);
    const camera: Camera = { position: [200, 150, 1000], target: [200, 150, 0], up: [0, 1, 0], half: 150 };
    const click = (x: number, y: number) => findObject({} as Context, view, camera, x, y).h;
    // The line at the bottom (y is from the top in the page), the middle of the triangle
    expect(click(200, 200)).toBe(3);
    expect(click(200, 150)).toBe(2);
    // Edges completely transparent: nothing to click
    graphics.apply({ ...empty, number: empty.number + 1, objects: [{ h: 3, type: 'patch', parent: 2, set: { edgealpha: 0 } }] });
    expect(click(200, 200)).toBe(2);
  });
});

describe('colors', () => {
  const map = { size: 4, colors: new Uint8Array([0, 0, 0, 10, 10, 10, 20, 20, 20, 30, 30, 30]) };
  test('index in the colormap', () => {
    expect([-1, 0, 0.3, 0.5, 1, 5].map((v) => getColorIndex(v, map, [0, 1], false))).toEqual([0, 0, 1, 2, 3, 3]);
    // Direct: 1 is the first color, or 0 for the integers
    expect(getColorIndex(2, map, [0, 1], true)).toBe(1);
    expect(getColorIndex(2, map, [0, 1], true, true)).toBe(2);
  });
  test('values without color are transparent', () => {
    expect([...toRgba(array(1, new Float64Array([0, NaN, 1])), false, map, [0, 1], false)]).toEqual([0, 0, 0, 255, 0, 0, 0, 0, 30, 30, 30, 255]);
    expect([...toRgba(array(1, new Float64Array([1, 0.5, 0])), true, map, [0, 1], false)]).toEqual([255, 128, 0, 255]);
    expect([...toRgba(array(1, new Uint8Array([200, 100, 0])), true, map, [0, 1], false)]).toEqual([200, 100, 0, 255]);
  });
});

describe('camera', () => {
  const box = { x: 0, y: 0, width: 400, height: 200 };
  // View from the top: X to the right, Y up
  const camera: Camera = { position: [0, 0, 10], target: [0, 0, 0], up: [0, 1, 0], half: 1 };
  const see = (c: Camera, ...p: [number, number, number]) => round(project(getProjection(c, box), ...p));
  test('position of the points in the figure', () => {
    expect(see(camera, 0, 0, 0)).toEqual([200, 100, 0]);
    expect(see(camera, 1, 0, 0)).toEqual([300, 100, 0]);
    expect(see(camera, 0, 1, 2)).toEqual([200, 0, 2]);
    expect(see({ ...camera, stretch: [1, 1.5] }, 1, 1, 0)).toEqual([400, 33.333333, 0]);
  });
  test('movements', () => {
    // The mouse goes to the right: the content turns to the right
    const turned = rotateCamera(camera, -90, 0);
    expect(see(turned, 0, 0, 1)[0]).toBe(300);
    expect(round(turned.position)).toEqual([-10, 0, 0]);
    // Values of camorbit(hAxes, dx, dy, 'camera') in MATLAB R2024a
    for (const [dx, dy, position, up] of [[18, 7, [3.067, 1.219, 9.44], [-0.0377, 0.9925, -0.1159]], [-18, -7, [-3.067, -1.219, 9.44], [-0.0377, 0.9925, 0.1159]]] as const) {
      const next = rotateCamera(camera, dx, dy);
      next.position.forEach((v, i) => expect(v).toBeCloseTo(position[i]!, 2));
      next.up.forEach((v, i) => expect(v).toBeCloseTo(up[i]!, 3));
    }
    expect(see(panCamera(camera, 30, -20, box), 0, 0, 0)).toEqual([230, 80, 0]);
    expect(see(zoomCamera(camera, 2), 0.5, 0, 0)).toEqual([300, 100, 0]);
    expect(Math.hypot(...rollCamera(camera, 30).up)).toBeCloseTo(1);
  });
  test('transparent surfaces: triangles from the farthest to the closest', () => {
    const positions = [0, 0, 5, 1, 0, 5, 0, 1, 5, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 3, 1, 0, 3, 0, 1, 3];
    const out = new Uint32Array(9);
    sortTriangles(positions, [0, 1, 2, 3, 4, 5, 6, 7, 8], [0, 0, 1], out);
    expect([...out]).toEqual([3, 4, 5, 6, 7, 8, 0, 1, 2]);
    sortTriangles(positions, [0, 1, 2, 3, 4, 5, 6, 7, 8], [0, 0, -1], out);
    expect([...out]).toEqual([0, 1, 2, 6, 7, 8, 3, 4, 5]);
  });
});

describe('texts', () => {
  const parse = (text: string) => parseTex(text, { isBold: false, isItalic: false });
  test('TeX of MATLAB', () => {
    expect(parse('\\muV^2/Hz').map((r) => [r.text, r.shift > 0])).toEqual([['μV', false], ['2', true], ['/Hz', false]]);
    expect(parse('a_{12} \\bfb').map((r) => [r.text, r.shift < 0, r.isBold])).toEqual([['a', false, false], ['12', true, false], [' ', false, false], ['b', false, true]]);
    expect(parse('C:\\\\x \\unknown').map((r) => r.text).join('')).toBe('C:\\x \\unknown');
    expect(toLines(['a', 'b\nc'])).toEqual(['a', 'b', 'c']);
  });
  test('rectangle of a text with a rotation', () => {
    const block = { width: 100, height: 20, lines: [], style: { size: 16, isBold: false, isItalic: false } } as TextBlock;
    expect(getTextBox(block, 'left', 'middle', 0)).toEqual({ left: 0, top: -10, width: 100, height: 20 });
    const turned = getTextBox(block, 'left', 'middle', Math.PI / 2);
    expect(round([turned.left, turned.top, turned.width, turned.height])).toEqual([-10, -100, 20, 100]);
  });
});

test('keyboard: names of MATLAB, some keys stay with the browser', () => {
  const press = (key: string, code: string, more = {}) => getMatlabKey({ key, code, shiftKey: false, ctrlKey: false, metaKey: false, altKey: false, ...more });
  expect(press('ArrowLeft', 'ArrowLeft')).toEqual({ key: 'leftarrow', character: String.fromCharCode(28) });
  expect(press('A', 'KeyA', { shiftKey: true })).toEqual({ key: 'a', character: 'A' });
  expect(press('e', 'KeyE', { ctrlKey: true })).toEqual({ key: 'e', character: String.fromCharCode(5) });
  expect(press('!', 'Digit1', { shiftKey: true })).toEqual({ key: '1', character: '!' });
  expect(press('+', 'NumpadAdd')!.key).toBe('add');
  expect(press('F3', 'F3')!.key).toBe('f3');
  for (const key of ['Tab', 'F5', 'F11', 'F12']) expect(press(key, key)).toBeNull();
});

test('colors inside a triangle: between the values of the corners', () => {
  const values = new Map<number, number>();
  scanTriangle([[0, 0, 0], [10, 0, 1], [0, 10, 0]], 10, 10, (index, [v]) => values.set(index, v!));
  // Pixel (4, 0): center at 4.5
  expect(values.get(4)).toBeCloseTo(0.45);
  expect(values.get(30)).toBeCloseTo(0.05);
  expect(values.has(99)).toBe(false);
  // Out of the picture, or without any surface
  const count = vi.fn();
  scanTriangle([[-20, 0, 0], [-10, 0, 0], [-10, 9, 0]], 10, 10, count);
  scanTriangle([[0, 0, 0], [5, 5, 0], [9, 9, 0]], 10, 10, count);
  expect(count).not.toHaveBeenCalled();
});

test('labels with the color of the figure have the color of the page', () => {
  const load = (figureColor: number[], labelColor: number[], tag: string) => {
    const graphics = new Graphics();
    graphics.load({ number: 1, deleted: [], objects: [
      { h: 1, type: 'figure', parent: 0, set: { color: figureColor } },
      { h: 2, type: 'axes', parent: 1, set: { tag } },
      { h: 3, type: 'uicontrol', parent: 1, set: { style: 'text', backgroundcolor: labelColor } },
    ], axes: [] });
    return isBlended(graphics, graphics.get(1)!, graphics.get(3)!);
  };
  expect(load([0.8, 0.8, 0.8], [0.8, 0.8, 0.8], 'AxesGraph')).toBe(true);
  expect(load([0.8, 0.8, 0.8], [1, 0.5, 0], 'AxesGraph')).toBe(false);
  expect(load([0, 0, 0], [0, 0, 0], 'Axes3D')).toBe(false);
});

test('a complete reading after a lost connection changes the version of every object', () => {
  // The figures stay open: their pictures and 3D items are kept by handle and version, so the same version means "unchanged"
  const graphics = new Graphics();
  const message = (y: number[]): DrawMessage => ({ number: 1, deleted: [], objects: [
    { h: 1, type: 'figure', parent: 0, set: {} },
    { h: 2, type: 'axes', parent: 1, set: {} },
    { h: 3, type: 'line', parent: 2, set: { xdata: [1, 2], ydata: y } },
  ], axes: [] });
  graphics.load(message([0, 1]));
  const before = graphics.get(3)!.version;
  graphics.load(message([5, 6]));
  expect(graphics.get(3)!.version).not.toBe(before);
});

test('bounds of a 3D object: a vertex at +Inf or NaN is ignored', () => {
  // One bad vertex made the radius NaN, and the whole axes was not drawn
  const s = getSphere(new Float32Array([0, 0, 0, Infinity, 1, 1, 2, 2, 2, NaN, 0, 0]));
  expect(s.center.toArray()).toEqual([1, 1, 1]);
  expect(Number.isFinite(s.radius)).toBe(true);
  expect(getSphere(new Float32Array([Infinity, 0, 0])).radius).toBe(0);
});
