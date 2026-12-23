// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Camera } from '../api/types';
import type { Box } from './layout';

type Vector = [number, number, number];

const dot = (a: ArrayLike<number>, b: ArrayLike<number>) => a[0]! * b[0]! + a[1]! * b[1]! + a[2]! * b[2]!;
const cross = (a: Vector, b: Vector): Vector => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const add = (a: Vector, b: Vector, s: number): Vector => [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];
const toVector = (a: number[]): Vector => [a[0]!, a[1]!, a[2]!];
function normalize(a: Vector): Vector {
  const length = Math.hypot(...a) || 1;
  return [a[0] / length, a[1] / length, a[2] / length];
}

/** Rotation around an axis, in degrees */
function turn(v: Vector, axis: Vector, angle: number): Vector {
  const c = Math.cos((angle * Math.PI) / 180);
  const s = Math.sin((angle * Math.PI) / 180);
  const w = cross(axis, v);
  const d = dot(axis, v) * (1 - c);
  return [v[0] * c + w[0] * s + axis[0] * d, v[1] * c + w[1] * s + axis[1] * d, v[2] * c + w[2] * s + axis[2] * d];
}

/** Axes of the screen, in the coordinates of the data */
export interface ScreenAxes {
  right: Vector;
  up: Vector;
  /** From the target to the camera */
  toCamera: Vector;
  target: Vector;
}

export function getScreenAxes(camera: Camera): ScreenAxes {
  const target = toVector(camera.target);
  const toCamera = normalize(add(toVector(camera.position), target, -1));
  const right = normalize(cross(toVector(camera.up), toCamera));
  return { right, up: cross(toCamera, right), toCamera, target };
}

/** From the data to the pixels of the figure. */
export interface Projection extends ScreenAxes {
  centerX: number;
  centerY: number;
  /** Pixels for one unit of the data. The two values are the same, except when the content uses all the space ("stretch to fill" of MATLAB) */
  zoomX: number;
  zoomY: number;
}

export function getProjection(camera: Camera, box: Box): Projection {
  const [sx, sy] = camera.stretch ?? [1, 1];
  const isSame = sx === 1 && sy === 1;
  const size = Math.min(box.width, box.height);
  return {
    ...getScreenAxes(camera), centerX: box.x + box.width / 2, centerY: box.y + box.height / 2,
    zoomX: (isSame ? size : box.width) / 2 / (camera.half * sx), zoomY: (isSame ? size : box.height) / 2 / (camera.half * sy),
  };
}

/** x, y in pixels from the top-left corner, and depth: larger = closer to the camera */
export function project(p: Projection, x: number, y: number, z: number): Vector {
  const d: Vector = [x - p.target[0], y - p.target[1], z - p.target[2]];
  return [p.centerX + dot(d, p.right) * p.zoomX, p.centerY - dot(d, p.up) * p.zoomY, dot(d, p.toCamera)];
}

// ===== MOVEMENTS =====
const getDistance = (camera: Camera) => Math.hypot(...camera.position.map((v, i) => v - camera.target[i]!));

/** Free rotation, in degrees: same as camorbit(hAxes, dx, dy, 'camera') */
export function rotateCamera(camera: Camera, dx: number, dy: number): Camera {
  const { right, up, toCamera, target } = getScreenAxes(camera);
  const direction = normalize(turn(turn(toCamera, right, -dy), up, -dx));
  const next = turn(turn(up, right, -dy), up, -dx);
  return { ...camera, position: add(target, direction, getDistance(camera)), up: normalize(add(next, direction, -dot(next, direction))) };
}

/** Rotation in the plane of the screen */
export function rollCamera(camera: Camera, angle: number): Camera {
  const { up, toCamera } = getScreenAxes(camera);
  return { ...camera, up: turn(up, toCamera, angle) };
}

/** The content follows the mouse, in pixels */
export function panCamera(camera: Camera, dx: number, dy: number, box: Box): Camera {
  const { right, up, zoomX, zoomY } = getProjection(camera, box);
  const move = add(add([0, 0, 0], right, -dx / zoomX), up, dy / zoomY);
  return { ...camera, position: camera.position.map((v, i) => v + move[i]!), target: camera.target.map((v, i) => v + move[i]!) };
}

export const zoomCamera = (camera: Camera, factor: number): Camera => ({ ...camera, half: camera.half / factor });
