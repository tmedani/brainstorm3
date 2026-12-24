// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Camera } from '../api/types';
import { getProjection, project } from './camera';
import { getImageLimits, getSortedObjects, getTextBlock, getTextPosition, type AxesView, type Context } from './canvas2d';
import { getLinePoints, getMesh } from './geometry';
import { getBox, getContainers } from './layout';
import type { GraphicObject, Graphics } from './objects';
import { getTextOffset } from './text';

/** Same as in MATLAB: a line is under the mouse when it crosses a square of 7 x 7 pixels, the markers add their radius */
const NEAR = 3;
const getRadius = (object: GraphicObject) => NEAR + (object.str('marker') === 'none' ? 0 : (object.num('markersize') * 2) / 3);

/** Axes under the mouse, the one in front of the others. */
export function findAxes(graphics: Graphics, figure: GraphicObject, x: number, y: number): GraphicObject | undefined {
  let found: GraphicObject | undefined;
  for (const object of getContainers(graphics, figure)) {
    const box = getBox(graphics, object);
    // A panel hides the axes that are behind
    if (x >= box.x && x <= box.x + box.width && y >= box.y && y <= box.y + box.height) found = object.type === 'axes' ? object : undefined;
  }
  return found;
}

const canPick = (o: GraphicObject) => o.str('pickableparts') !== 'none';

/** The objects that ignore the mouse give the click to their parent. */
function getTarget(graphics: Graphics, object: GraphicObject | undefined, axes: GraphicObject): GraphicObject {
  let target = object;
  while (target && target !== axes && target.str('hittest') === 'off') target = graphics.get(target.parent);
  return target ?? axes;
}

/** Object under the mouse, same as the property CurrentObject of the figures of MATLAB. */
export function findObject(ctx: Context, view: AxesView, camera: Camera | null, x: number, y: number): GraphicObject {
  const { graphics, axes } = view;
  let found: GraphicObject | undefined;
  if (camera) found = find3D(view, camera, x, y);
  else {
    const list = getSortedObjects(graphics, axes);
    for (let i = list.length - 1; i >= 0 && !found; i--) if (canPick(list[i]!) && isUnder(ctx, view, list[i]!, x, y)) found = list[i];
  }
  return getTarget(graphics, found, axes);
}

/** Does the segment cross the square around the mouse? */
function isCrossing(x: number, y: number, x0: number, y0: number, x1: number, y1: number): boolean {
  let first = 0;
  let last = 1;
  for (const [start, delta] of [[x0 - x, x1 - x0], [y0 - y, y1 - y0]] as const) {
    if (delta === 0) {
      if (Math.abs(start) > NEAR) return false;
      continue;
    }
    const a = (-NEAR - start) / delta;
    const b = (NEAR - start) / delta;
    first = Math.max(first, Math.min(a, b));
    last = Math.min(last, Math.max(a, b));
  }
  return first <= last;
}

function isUnder(ctx: Context, view: AxesView, object: GraphicObject, x: number, y: number): boolean {
  const { scale } = view;
  switch (object.type) {
    case 'line': {
      const xs = object.array('xdata')?.values;
      const ys = object.array('ydata')?.values;
      if (!xs || !ys) return false;
      const isLine = object.str('linestyle') !== 'none';
      const isMarker = object.str('marker') !== 'none';
      const near = getRadius(object);
      let px = NaN;
      let py = NaN;
      for (let i = 0; i < Math.min(xs.length, ys.length); i++) {
        const nx = scale.x(xs[i]!);
        const ny = scale.y(ys[i]!);
        if (isMarker && Math.hypot(nx - x, ny - y) <= near) return true;
        // Only the parts of the line that are close to the mouse
        if (isLine && Math.max(px, nx) >= x - NEAR && Math.min(px, nx) <= x + NEAR && isCrossing(x, y, px, py, nx, ny)) return true;
        px = nx;
        py = ny;
      }
      return false;
    }
    case 'patch': {
      const vertices = object.array('vertices');
      const faces = object.array('faces');
      if (!vertices || !faces) return false;
      const isFilled = object.get('facecolor') !== 'none';
      const n = vertices.rows;
      const near = object.str('marker') !== 'none' ? getRadius(object) : 0;
      for (let f = 0; f < faces.rows; f++) {
        const points: [number, number][] = [];
        for (let k = 0; k < faces.columns; k++) {
          const v = faces.values[k * faces.rows + f]!;
          if (v > 0) points.push([scale.x(vertices.values[v - 1]!), scale.y(vertices.values[n + v - 1]!)]);
        }
        if (near > 0 && points.some((p) => Math.hypot(p[0] - x, p[1] - y) <= near)) return true;
        if (isFilled ? isInside(points, x, y) : points.some((p, i) => isCrossing(x, y, ...p, ...points[(i + 1) % points.length]!))) return true;
      }
      return false;
    }
    case 'image': {
      const data = object.array('cdata');
      if (!data) return false;
      const [x0, x1] = getImageLimits(object.array('xdata'), data.columns).map(scale.x) as [number, number];
      const [y0, y1] = getImageLimits(object.array('ydata'), data.rows).map(scale.y) as [number, number];
      return x >= Math.min(x0, x1) && x <= Math.max(x0, x1) && y >= Math.min(y0, y1) && y <= Math.max(y0, y1);
    }
    case 'surface': return true;
    case 'rectangle': {
      const [left, bottom, width, height] = object.list('position') as [number, number, number, number];
      const [x0, x1, y0, y1] = [scale.x(left), scale.x(left + width), scale.y(bottom), scale.y(bottom + height)];
      return x >= Math.min(x0, x1) && x <= Math.max(x0, x1) && y >= Math.min(y0, y1) && y <= Math.max(y0, y1);
    }
    case 'text': return isInText(ctx, view, object, x, y, getTextPosition(view, object));
    default: return false;
  }
}

function isInText(ctx: Context, view: AxesView, object: GraphicObject, x: number, y: number, [left, top]: [number, number]): boolean {
  const block = getTextBlock(ctx, object, view.figureHeight);
  if (block.width === 0) return false;
  const [dx, dy] = getTextOffset(block, object.str('horizontalalignment'), object.str('verticalalignment'));
  const angle = (object.num('rotation') * Math.PI) / 180;
  const u = (x - left) * Math.cos(angle) - (y - top) * Math.sin(angle);
  const v = (x - left) * Math.sin(angle) + (y - top) * Math.cos(angle);
  return u >= dx - 2 && u <= dx + block.width + 2 && v >= dy - 1 && v <= dy + block.height + 1;
}

function isInside(points: [number, number][], x: number, y: number): boolean {
  let isIn = false;
  for (let i = 0, j = points.length - 1; i < points.length; j = i++) {
    const [xi, yi] = points[i]!;
    const [xj, yj] = points[j]!;
    if (yi > y !== yj > y && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) isIn = !isIn;
  }
  return isIn;
}

/** The closest object to the camera. */
function find3D(view: AxesView, camera: Camera, x: number, y: number): GraphicObject | undefined {
  const p = getProjection(camera, view.scale.box);
  let best: GraphicObject | undefined;
  let bestDepth = -Infinity;
  const keep = (object: GraphicObject, depth: number) => {
    if (depth < bestDepth) return;
    best = object;
    bestDepth = depth;
  };
  // Depth that makes the lines and the points easier to select than the surface behind them
  const margin = 4 / Math.min(p.zoomX, p.zoomY);
  for (const object of view.graphics.walk(view.axes)) {
    if (!canPick(object)) continue;
    if (object.type === 'line') {
      const points = getLinePoints(object);
      const isMarker = object.str('marker') !== 'none';
      const near = getRadius(object);
      let last: [number, number, number] | null = null;
      for (let i = 0; i < points.length; i += 3) {
        const next = project(p, points[i]!, points[i + 1]!, points[i + 2]!);
        if (isMarker && Math.hypot(next[0] - x, next[1] - y) <= near) keep(object, next[2] + margin);
        else if (last && object.str('linestyle') !== 'none' && isCrossing(x, y, last[0], last[1], next[0], next[1])) keep(object, (last[2] + next[2]) / 2 + margin);
        last = next;
      }
    } else if (object.type === 'patch' || object.type === 'surface') {
      const mesh = getMesh(object);
      if (!mesh) continue;
      const n = mesh.positions.length / 3;
      const screen = new Float32Array(3 * n);
      for (let i = 0; i < n; i++) screen.set(project(p, mesh.positions[3 * i]!, mesh.positions[3 * i + 1]!, mesh.positions[3 * i + 2]!), 3 * i);
      if (object.str('marker') !== 'none') {
        const near = getRadius(object);
        for (let i = 0; i < n; i++) if (Math.hypot(screen[3 * i]! - x, screen[3 * i + 1]! - y) <= near) keep(object, screen[3 * i + 2]! + margin);
      }
      if (object.get('facecolor') === 'none' || object.get('facealpha') === 0) {
        // Only the edges are visible: fibers, for example
        if (object.get('edgecolor') === 'none' || object.get('edgealpha') === 0 || object.str('linestyle') === 'none') continue;
        const { edges } = mesh;
        for (let i = 0; i < edges.length; i += 2) {
          const a = 3 * edges[i]!;
          const b = 3 * edges[i + 1]!;
          if (isCrossing(x, y, screen[a]!, screen[a + 1]!, screen[b]!, screen[b + 1]!)) keep(object, (screen[a + 2]! + screen[b + 2]!) / 2 + margin);
        }
        continue;
      }
      const { triangles } = mesh;
      for (let t = 0; t < triangles.length; t += 3) {
        const depth = getTriangleDepth(screen, 3 * triangles[t]!, 3 * triangles[t + 1]!, 3 * triangles[t + 2]!, x, y);
        if (depth !== null) keep(object, depth);
      }
    }
  }
  return best;
}

function getTriangleDepth(s: Float32Array, a: number, b: number, c: number, x: number, y: number): number | null {
  const x0 = s[a]! - x;
  const y0 = s[a + 1]! - y;
  const x1 = s[b]! - x;
  const y1 = s[b + 1]! - y;
  const x2 = s[c]! - x;
  const y2 = s[c + 1]! - y;
  const u = x1 * y2 - x2 * y1;
  const v = x2 * y0 - x0 * y2;
  const w = x0 * y1 - x1 * y0;
  if ((u < 0 || v < 0 || w < 0) && (u > 0 || v > 0 || w > 0)) return null;
  const total = u + v + w;
  return total === 0 ? null : (u * s[a + 2]! + v * s[b + 2]! + w * s[c + 2]!) / total;
}
