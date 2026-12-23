// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MatlabArray } from '../api/decode';
import type { GraphicObject } from './objects';

/** Triangles of a patch or of a surface. Kept in memory while the vertices and the faces do not change. */
export interface Mesh {
  /** x, y, z of each vertex */
  positions: Float32Array;
  triangles: Uint32Array;
  /** Face of MATLAB for each triangle: a face can have more than 3 vertices */
  faceOf: Uint32Array;
  /** Pairs of vertices */
  edges: Uint32Array;
  /** Position in the grid, for the surfaces */
  uv: Float32Array | null;
}

/** One column after the other -> x, y, z of each vertex */
export function toPositions(vertices: MatlabArray): Float32Array {
  const n = vertices.rows;
  const out = new Float32Array(3 * n);
  for (let k = 0; k < Math.min(3, vertices.columns); k++) for (let i = 0; i < n; i++) out[3 * i + k] = vertices.values[k * n + i]!;
  return out;
}

const meshes = new WeakMap<object, { key: unknown; other: unknown; hasEdges: boolean; mesh: Mesh }>();

export function getMesh(object: GraphicObject): Mesh | null {
  return object.type === 'surface' ? getSurfaceMesh(object) : getPatchMesh(object);
}

function getPatchMesh(object: GraphicObject): Mesh | null {
  const vertices = object.array('vertices');
  const faces = object.array('faces');
  if (!vertices || !faces) return null;
  const saved = meshes.get(vertices);
  const isEdges = object.get('edgecolor') !== 'none' || faces.columns < 3;
  if (saved && saved.key === faces && (saved.hasEdges || !isEdges)) return saved.mesh;
  const { rows, columns, values } = faces;
  const triangles: number[] | Uint32Array = columns === 3 ? new Uint32Array(3 * rows) : [];
  const faceOf: number[] = [];
  const edges: number[] = [];
  const n = vertices.rows;
  // Each edge only once. The key fits in the numbers of Javascript.
  const known = new Set<number>();
  const addEdge = (a: number, b: number) => {
    const key = a < b ? a * n + b : b * n + a;
    if (known.has(key)) return;
    known.add(key);
    edges.push(a, b);
  };
  let count = 0;
  const polygon: number[] = [];
  for (let f = 0; f < rows; f++) {
    polygon.length = 0;
    for (let k = 0; k < columns; k++) {
      const v = values[k * rows + f]!;
      if (v > 0 && v <= n) polygon.push(v - 1);
    }
    for (let k = 1; k + 1 < polygon.length; k++) {
      triangles[count++] = polygon[0]!;
      triangles[count++] = polygon[k]!;
      triangles[count++] = polygon[k + 1]!;
      faceOf.push(f);
    }
    if (isEdges) for (let k = 0; k < polygon.length; k++) if (polygon.length > 2 || k === 0) addEdge(polygon[k]!, polygon[(k + 1) % polygon.length]!);
  }
  const mesh: Mesh = {
    positions: toPositions(vertices),
    triangles: triangles instanceof Uint32Array ? triangles.subarray(0, count) : Uint32Array.from(triangles),
    faceOf: Uint32Array.from(faceOf),
    edges: Uint32Array.from(edges),
    uv: null,
  };
  meshes.set(vertices, { key: faces, other: null, hasEdges: isEdges, mesh });
  return mesh;
}

function getSurfaceMesh(object: GraphicObject): Mesh | null {
  const x = object.array('xdata');
  const y = object.array('ydata');
  const z = object.array('zdata');
  if (!x || !y || !z) return null;
  const saved = meshes.get(z);
  if (saved && saved.key === x && saved.other === y) return saved.mesh;
  const { rows, columns } = z;
  const n = rows * columns;
  const positions = new Float32Array(3 * n);
  const uv = new Float32Array(2 * n);
  const isGrid = x.values.length === n;
  for (let c = 0; c < columns; c++) {
    for (let r = 0; r < rows; r++) {
      const i = c * rows + r;
      positions[3 * i] = isGrid ? x.values[i]! : x.values[c]!;
      positions[3 * i + 1] = y.values.length === n ? y.values[i]! : y.values[r]!;
      positions[3 * i + 2] = z.values[i]!;
      uv[2 * i] = c / Math.max(1, columns - 1);
      uv[2 * i + 1] = r / Math.max(1, rows - 1);
    }
  }
  const nCells = Math.max(0, (rows - 1) * (columns - 1));
  const triangles = new Uint32Array(6 * nCells);
  const faceOf = new Uint32Array(2 * nCells);
  const edges: number[] = [];
  let k = 0;
  for (let c = 0; c < columns; c++) {
    for (let r = 0; r < rows; r++) {
      const i = c * rows + r;
      if (r + 1 < rows) edges.push(i, i + 1);
      if (c + 1 < columns) edges.push(i, i + rows);
      if (r + 1 >= rows || c + 1 >= columns) continue;
      triangles.set([i, i + rows, i + rows + 1, i, i + rows + 1, i + 1], 3 * k);
      faceOf[k++] = i;
      faceOf[k++] = i;
    }
  }
  const mesh = { positions, triangles, faceOf, edges: Uint32Array.from(edges), uv };
  meshes.set(z, { key: x, other: y, hasEdges: true, mesh });
  return mesh;
}

/** Same as MATLAB: sum of the normals of the faces, all with the same weight. */
export function getNormals({ positions, triangles }: Mesh): Float32Array {
  const normals = new Float32Array(positions.length);
  for (let t = 0; t < triangles.length; t += 3) {
    const a = 3 * triangles[t]!;
    const b = 3 * triangles[t + 1]!;
    const c = 3 * triangles[t + 2]!;
    const ux = positions[b]! - positions[a]!;
    const uy = positions[b + 1]! - positions[a + 1]!;
    const uz = positions[b + 2]! - positions[a + 2]!;
    const vx = positions[c]! - positions[a]!;
    const vy = positions[c + 1]! - positions[a + 1]!;
    const vz = positions[c + 2]! - positions[a + 2]!;
    let nx = uy * vz - uz * vy;
    let ny = uz * vx - ux * vz;
    let nz = ux * vy - uy * vx;
    const length = Math.hypot(nx, ny, nz);
    if (!(length > 0)) continue;
    nx /= length;
    ny /= length;
    nz /= length;
    for (const i of [a, b, c]) {
      normals[i]! += nx;
      normals[i + 1]! += ny;
      normals[i + 2]! += nz;
    }
  }
  return normals;
}

/** Points of a line: x, y, z one after the other. */
export function getLinePoints(line: GraphicObject): Float32Array {
  const x = line.array('xdata')?.values;
  const y = line.array('ydata')?.values;
  if (!x || !y) return new Float32Array(0);
  const z = line.array('zdata')?.values;
  const n = Math.min(x.length, y.length);
  const out = new Float32Array(3 * n);
  for (let i = 0; i < n; i++) {
    out[3 * i] = x[i]!;
    out[3 * i + 1] = y[i]!;
    out[3 * i + 2] = z ? z[z.length === 1 ? 0 : i]! : 0;
  }
  return out;
}

/** Positive if the faces turn in the usual direction (their normals are outside). */
export function getVolume({ positions: p, triangles }: Mesh): number {
  let volume = 0;
  for (let t = 0; t < triangles.length; t += 3) {
    const a = 3 * triangles[t]!;
    const b = 3 * triangles[t + 1]!;
    const c = 3 * triangles[t + 2]!;
    volume += p[a]! * (p[b + 1]! * p[c + 2]! - p[b + 2]! * p[c + 1]!) - p[a + 1]! * (p[b]! * p[c + 2]! - p[b + 2]! * p[c]!) + p[a + 2]! * (p[b]! * p[c + 1]! - p[b + 1]! * p[c]!);
  }
  return volume;
}
