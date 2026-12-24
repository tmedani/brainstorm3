// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MatlabArray } from '../api/decode';
import { css, getColorIndex, getColormap, getEdgeColor, toRgba, type Colormap } from './colors';
import { getFontSize, getScale, type Box, type Scale } from './layout';
import type { GraphicObject, Graphics } from './objects';
import { drawTextBlock, getTextOffset, layoutText, toLines, type TextBlock } from './text';

export type Context = CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D;

/** Colors of the page, for the figures that have the default gray colors of MATLAB */
export interface PlotTheme {
  background: string;
  /** Cells of an image without any value */
  empty: string;
  axis: string;
  text: string;
  grid: string;
  line: string;
}

/** What is needed to draw the content of an axes. */
export interface AxesView {
  graphics: Graphics;
  axes: GraphicObject;
  scale: Scale;
  map: Colormap;
  clim: [number, number];
  figureHeight: number;
  /** Null: colors of MATLAB */
  theme: PlotTheme | null;
}

const isGray = (c: number[]) => Math.max(...c) - Math.min(...c) < 0.02;

/**
 * Color of a line or of a text. In the figures with a light background, the gray colors are replaced with
 * the ones of the page: they stay visible in the dark theme.
 */
function getColor(rgb: number[], theme: PlotTheme | null): string {
  if (!theme || !isGray(rgb)) return css(rgb);
  return rgb[0]! < 0.35 ? theme.line : rgb[0]! < 0.75 ? theme.axis : theme.grid;
}

export function getAxesView(graphics: Graphics, axes: GraphicObject, figureHeight: number, theme: PlotTheme | null): AxesView {
  return { graphics, axes, scale: getScale(graphics, axes), map: getColormap(graphics, axes), clim: axes.axes?.clim ?? [0, 1], figureHeight, theme };
}

/** Content of the axes, from the back to the front: height of the objects, and then their order. */
export function getSortedObjects(graphics: Graphics, axes: GraphicObject): GraphicObject[] {
  const labels = new Set(['title', 'xlabel', 'ylabel', 'zlabel'].map((name) => axes.props[name]));
  const list = [...graphics.walk(axes)].filter((o) => !labels.has(o.h));
  const heights = new Map(list.map((o) => [o, getHeight(o)]));
  return list.sort((a, b) => heights.get(a)! - heights.get(b)!);
}

function getHeight(object: GraphicObject): number {
  if (object.type === 'text') return object.str('units') === 'data' ? (object.list('position')[2] ?? 0) : 1e9;
  if (object.type === 'patch') {
    const vertices = object.array('vertices');
    return vertices && vertices.columns > 2 ? (vertices.values[2 * vertices.rows] ?? 0) : 0;
  }
  if (object.type !== 'line' && object.type !== 'surface') return 0;
  return object.array('zdata')?.values[0] || 0;
}

/** Number of points: the objects that do not change are kept as a picture when they are long to draw. */
export const getWeight = (object: GraphicObject): number =>
  (object.type === 'line' ? (object.array('xdata')?.values.length ?? 0) : object.type === 'patch' ? (object.array('faces')?.values.length ?? 0) : object.type === 'text' ? 20 : 500);

export function drawObject(ctx: Context, view: AxesView, object: GraphicObject): void {
  const isClipped = object.type !== 'text' && object.str('clipping') !== 'off';
  ctx.save();
  if (isClipped) {
    const { box } = view.scale;
    ctx.beginPath();
    // One more pixel: a line exactly on the border remains visible (time cursor)
    ctx.rect(box.x - 1, box.y - 1, box.width + 2, box.height + 2);
    ctx.clip();
  }
  switch (object.type) {
    case 'line': drawLine(ctx, view, object); break;
    case 'image': drawImage(ctx, view, object); break;
    case 'surface': drawSurface(ctx, view, object); break;
    case 'patch': drawPatch(ctx, view, object); break;
    case 'rectangle': drawRectangle(ctx, view, object); break;
    case 'text': drawText(ctx, view, object); break;
    default: break;
  }
  ctx.restore();
}

// ===== LINES =====
/** Width of the lines: in points, as in MATLAB. The thinnest lines have one pixel. */
export const getLineWidth = (object: GraphicObject): number => Math.max(1, (object.num('linewidth') * 96) / 72);

export function getDash(style: string, width: number): number[] {
  const unit = Math.max(1, width);
  switch (style) {
    case '--': return [6 * unit, 4 * unit];
    case ':': return [unit, 2.5 * unit];
    case '-.': return [6 * unit, 3 * unit, unit, 3 * unit];
    default: return [];
  }
}

function drawLine(ctx: Context, view: AxesView, line: GraphicObject): void {
  const x = line.array('xdata')?.values;
  const y = line.array('ydata')?.values;
  if (!x || !y) return;
  const { scale } = view;
  const rgb = line.rgb('color') ?? [0, 0, 0];
  const style = line.str('linestyle');
  if (style !== 'none' && line.get('color') !== 'none') {
    const width = getLineWidth(line);
    ctx.strokeStyle = getColor(rgb, view.theme);
    ctx.lineWidth = width;
    ctx.lineJoin = 'round';
    ctx.setLineDash(getDash(style, width));
    ctx.beginPath();
    traceLine(ctx, x, y, scale);
    ctx.stroke();
    ctx.setLineDash([]);
  }
  const marker = line.str('marker');
  if (marker !== '' && marker !== 'none') {
    const edge = getEdgeColor(line, 'markeredgecolor', rgb);
    const face = getEdgeColor(line, 'markerfacecolor', rgb);
    const size = (line.num('markersize') * 96) / 72;
    const width = getLineWidth(line);
    for (let i = 0; i < x.length; i++) {
      drawMarker(ctx, marker, scale.x(x[i]!), scale.y(y[i]!), size, edge && getColor(edge, view.theme), face && getColor(face, view.theme), width);
    }
  }
}

/** Adds the points of a line. If there are more points than pixels, only the extreme values of each column of pixels are kept. */
export function traceLine(ctx: Context, x: ArrayLike<number>, y: ArrayLike<number>, scale: Scale): void {
  const n = Math.min(x.length, y.length);
  const { linearX, linearY, box } = scale;
  if (linearX && linearY && n > 4 * box.width && n > 2000 && isIncreasing(x)) {
    traceReduced(ctx, x, y, n, linearX, linearY, box);
    return;
  }
  let isStart = true;
  for (let i = 0; i < n; i++) {
    const px = linearX ? linearX[0] * x[i]! + linearX[1] : scale.x(x[i]!);
    const py = linearY ? linearY[0] * y[i]! + linearY[1] : scale.y(y[i]!);
    // The browsers do not draw the lines with very large coordinates
    if (!Number.isFinite(px) || !Number.isFinite(py)) {
      isStart = true;
    } else if (isStart) {
      ctx.moveTo(limit(px), limit(py));
      isStart = false;
    } else {
      ctx.lineTo(limit(px), limit(py));
    }
  }
}

const limit = (v: number) => (v > 1e5 ? 1e5 : v < -1e5 ? -1e5 : v);

const increasing = new WeakMap<object, boolean>();
function isIncreasing(x: ArrayLike<number>): boolean {
  let res = increasing.get(x);
  if (res === undefined) {
    res = true;
    for (let i = 1; i < x.length && res; i++) if (!(x[i]! >= x[i - 1]!)) res = false;
    increasing.set(x, res);
  }
  return res;
}

/** First index for which the condition is true: false for all the previous ones, true for all the next ones. */
function findFirst(n: number, isTrue: (i: number) => boolean): number {
  let low = 0;
  let high = n;
  while (low < high) {
    const middle = (low + high) >> 1;
    if (isTrue(middle)) high = middle;
    else low = middle + 1;
  }
  return low;
}

function traceReduced(ctx: Context, x: ArrayLike<number>, y: ArrayLike<number>, n: number, [ax, bx]: [number, number], [ay, by]: [number, number], box: Box): void {
  let column = NaN;
  let min = 0;
  let max = 0;
  let first = 0;
  let last = 0;
  let isStart = true;
  const flush = () => {
    if (Number.isNaN(column)) return;
    const px = limit(column + 0.5);
    if (isStart) ctx.moveTo(px, limit(ay * first + by));
    else ctx.lineTo(px, limit(ay * first + by));
    isStart = false;
    if (min !== max) {
      ctx.lineTo(px, limit(ay * min + by));
      ctx.lineTo(px, limit(ay * max + by));
      ctx.lineTo(px, limit(ay * last + by));
    }
  };
  const left = box.x - 2;
  const right = box.x + box.width + 2;
  // x is increasing: only the points in the axes, and one more on each side for the lines that cross the border
  const at = (i: number) => ax * x[i]! + bx;
  const start = findFirst(n, (i) => (ax > 0 ? at(i) >= left : at(i) <= right));
  const stop = findFirst(n, (i) => (ax > 0 ? at(i) > right : at(i) < left));
  for (let i = Math.max(0, start - 1); i <= Math.min(n - 1, stop); i++) {
    const px = at(i);
    const v = y[i]!;
    if (Number.isNaN(v)) {
      flush();
      column = NaN;
      isStart = true;
      continue;
    }
    const c = Math.floor(px);
    if (c !== column) {
      flush();
      column = c;
      min = max = first = last = v;
    } else {
      if (v < min) min = v;
      if (v > max) max = v;
      last = v;
    }
  }
  flush();
}

/** Size: diameter in pixels */
export function drawMarker(ctx: Context, marker: string, x: number, y: number, size: number, edge: string | null, face: string | null, lineWidth: number): void {
  if (!Number.isFinite(x) || !Number.isFinite(y)) return;
  const r = size / 2;
  let isOpen = false;
  ctx.beginPath();
  switch (marker) {
    case '.':
      ctx.arc(x, y, Math.max(0.8, r / 3), 0, 2 * Math.PI);
      if (edge) {
        ctx.fillStyle = edge;
        ctx.fill();
      }
      return;
    case 's': case 'square':
      ctx.rect(x - r * 0.9, y - r * 0.9, 1.8 * r, 1.8 * r);
      break;
    case 'd': case 'diamond':
      ctx.moveTo(x, y - r); ctx.lineTo(x + r, y); ctx.lineTo(x, y + r); ctx.lineTo(x - r, y); ctx.closePath();
      break;
    case '^':
      ctx.moveTo(x, y - r); ctx.lineTo(x + r, y + 0.7 * r); ctx.lineTo(x - r, y + 0.7 * r); ctx.closePath();
      break;
    case 'v':
      ctx.moveTo(x, y + r); ctx.lineTo(x + r, y - 0.7 * r); ctx.lineTo(x - r, y - 0.7 * r); ctx.closePath();
      break;
    case '>':
      ctx.moveTo(x + r, y); ctx.lineTo(x - 0.7 * r, y + r); ctx.lineTo(x - 0.7 * r, y - r); ctx.closePath();
      break;
    case '<':
      ctx.moveTo(x - r, y); ctx.lineTo(x + 0.7 * r, y + r); ctx.lineTo(x + 0.7 * r, y - r); ctx.closePath();
      break;
    case '+': case '*': case 'x':
      isOpen = true;
      if (marker !== 'x') {
        ctx.moveTo(x - r, y); ctx.lineTo(x + r, y); ctx.moveTo(x, y - r); ctx.lineTo(x, y + r);
      }
      if (marker !== '+') {
        ctx.moveTo(x - 0.7 * r, y - 0.7 * r); ctx.lineTo(x + 0.7 * r, y + 0.7 * r); ctx.moveTo(x - 0.7 * r, y + 0.7 * r); ctx.lineTo(x + 0.7 * r, y - 0.7 * r);
      }
      break;
    default:
      ctx.arc(x, y, r, 0, 2 * Math.PI);
  }
  if (face && !isOpen) {
    ctx.fillStyle = face;
    ctx.fill();
  }
  if (edge) {
    ctx.strokeStyle = edge;
    ctx.lineWidth = lineWidth;
    ctx.stroke();
  }
}

// ===== IMAGES =====
interface Picture {
  key: string;
  canvas: OffscreenCanvas;
}
const pictures = new WeakMap<GraphicObject, Picture>();
let mapNumber = 0;
const mapNumbers = new WeakMap<object, number>();

/** Changes with the colors */
export function getMapKey({ map, clim }: AxesView): string {
  let number = mapNumbers.get(map);
  if (number === undefined) mapNumbers.set(map, (number = ++mapNumber));
  return `${number} ${clim[0]} ${clim[1]}`;
}

function getPicture(object: GraphicObject, key: string, width: number, height: number, fill: (image: ImageData) => void): OffscreenCanvas {
  let picture = pictures.get(object);
  if (picture?.key !== key) {
    const canvas = new OffscreenCanvas(width, height);
    const ctx = canvas.getContext('2d')!;
    const image = ctx.createImageData(width, height);
    fill(image);
    ctx.putImageData(image, 0, 0);
    picture = { key, canvas };
    pictures.set(object, picture);
  }
  return picture.canvas;
}

function drawImage(ctx: Context, view: AxesView, object: GraphicObject): void {
  const data = object.array('cdata');
  if (!data) return;
  const { rows, columns } = data;
  const isRgb = data.pages === 3;
  const alpha = object.array('alphadata');
  const canvas = getPicture(object, `${object.version} ${getMapKey(view)}`, columns, rows, (image) => {
    const colors = toRgba(data, isRgb, view.map, view.clim, object.str('cdatamapping') === 'direct');
    const isMap = alpha !== undefined && alpha.values.length === rows * columns && alpha.values.length > 1;
    for (let c = 0; c < columns; c++) {
      for (let r = 0; r < rows; r++) {
        const from = 4 * (c * rows + r);
        const to = 4 * (r * columns + c);
        image.data[to] = colors[from]!;
        image.data[to + 1] = colors[from + 1]!;
        image.data[to + 2] = colors[from + 2]!;
        image.data[to + 3] = isMap ? colors[from + 3]! * alpha.values[c * rows + r]! : colors[from + 3]!;
      }
    }
  });
  const [x0, x1] = getImageLimits(object.array('xdata'), columns);
  const [y0, y1] = getImageLimits(object.array('ydata'), rows);
  const { scale } = view;
  const left = scale.x(x0);
  const top = scale.y(y0);
  const width = scale.x(x1) - left;
  const height = scale.y(y1) - top;
  if (alpha?.values.length === 1) ctx.globalAlpha *= alpha.values[0]!;
  // The voxels are visible when they are large
  ctx.imageSmoothingEnabled = Math.min(Math.abs(width) / columns, Math.abs(height) / rows) < 3 && isRgb;
  ctx.imageSmoothingQuality = 'high';
  ctx.translate(left, top);
  ctx.scale(width < 0 ? -1 : 1, height < 0 ? -1 : 1);
  ctx.drawImage(canvas, 0, 0, Math.abs(width), Math.abs(height));
}

/** The first and the last pixels are centered on the limits. */
export function getImageLimits(data: MatlabArray | undefined, n: number): [number, number] {
  const first = data?.values[0] ?? 1;
  const last = data && data.values.length > 1 ? data.values[data.values.length - 1]! : first + n - 1;
  const half = n > 1 ? (last - first) / (n - 1) / 2 : 0.5;
  return [first - half, last + half];
}

/** Value of each column (or row) of a table, if all the rows are the same. */
function getEdges(data: MatlabArray, isColumn: boolean): ArrayLike<number> {
  const n = isColumn ? data.columns : data.rows;
  if (data.values.length === n) return data.values;
  return Float64Array.from({ length: n }, (_, i) => data.values[isColumn ? i * data.rows : i]!);
}

/** Maps with rectangular cells: time-frequency, colorbar. Computed for each pixel: the axes can be logarithmic. */
function drawSurface(ctx: Context, view: AxesView, object: GraphicObject): void {
  const data = object.array('cdata');
  const xdata = object.array('xdata');
  const ydata = object.array('ydata');
  if (!data || !xdata || !ydata) return;
  const { box } = view.scale;
  const ratio = Math.abs(ctx.getTransform().a) || 1;
  const width = Math.max(1, Math.round(box.width * ratio));
  const height = Math.max(1, Math.round(box.height * ratio));
  const isInterp = object.str('facecolor') === 'interp';
  const color = object.rgb('facecolor');
  const { xlim, ylim } = view.axes.axes!;
  const key = `${object.version} ${view.axes.version} ${getMapKey(view)} ${width} ${height} ${box.x} ${box.y} ${xlim} ${ylim}`;
  if (object.get('facecolor') !== 'none') {
    const canvas = getPicture(object, key, width, height, (image) => {
      const alpha = object.array('alphadata');
      const isAlpha = alpha !== undefined && alpha.values.length > 1 && object.get('facealpha') !== 1;
      const isAlphaInterp = object.get('facealpha') === 'interp';
      const x = getEdges(xdata, true);
      const y = getEdges(ydata, false);
      const xCells = findCells(x, width, (v) => (view.scale.x(v) - box.x) * ratio);
      const yCells = findCells(y, height, (v) => (view.scale.y(v) - box.y) * ratio);
      const isRgb = data.pages === 3;
      const isDirect = object.str('cdatamapping') === 'direct';
      const { rows, columns, values } = data;
      const colors = color ? null : toRgba(data, isRgb, view.map, view.clim, isDirect);
      const pixels = image.data;
      for (let j = 0; j < height; j++) {
        const py = yCells[j]!;
        if (py < 0) continue;
        const r = Math.min(rows - 1, Math.floor(py));
        for (let i = 0; i < width; i++) {
          const px = xCells[i]!;
          if (px < 0) continue;
          const c = Math.min(columns - 1, Math.floor(px));
          const to = 4 * (j * width + i);
          const from = c * rows + r;
          if (color) {
            for (let k = 0; k < 3; k++) pixels[to + k] = 255 * color[k]!;
            pixels[to + 3] = 255;
          } else if (isInterp && !isRgb) {
            const r1 = Math.min(rows - 1, r + 1);
            const c1 = Math.min(columns - 1, c + 1);
            const fr = Math.min(1, py - r);
            const fc = Math.min(1, px - c);
            const v = (values[from]! * (1 - fc) + values[c1 * rows + r]! * fc) * (1 - fr) + (values[c * rows + r1]! * (1 - fc) + values[c1 * rows + r1]! * fc) * fr;
            if (Number.isNaN(v)) continue;
            const k = 3 * getColorIndex(v, view.map, view.clim, isDirect);
            pixels[to] = view.map.colors[k]!;
            pixels[to + 1] = view.map.colors[k + 1]!;
            pixels[to + 2] = view.map.colors[k + 2]!;
            pixels[to + 3] = 255;
          } else {
            for (let k = 0; k < 4; k++) pixels[to + k] = colors![4 * from + k]!;
          }
          if (isAlpha) {
            const get = (index: number) => alpha.values[Math.min(index, alpha.values.length - 1)]!;
            let a = get(from);
            if (isAlphaInterp) {
              const r1 = Math.min(rows - 1, r + 1);
              const c1 = Math.min(columns - 1, c + 1);
              const fr = Math.min(1, py - r);
              const fc = Math.min(1, px - c);
              a = (a * (1 - fc) + get(c1 * rows + r) * fc) * (1 - fr) + (get(c * rows + r1) * (1 - fc) + get(c1 * rows + r1) * fc) * fr;
            }
            pixels[to + 3] = pixels[to + 3]! * Math.max(0, Math.min(1, a));
          }
        }
      }
    });
    if (typeof object.get('facealpha') === 'number') ctx.globalAlpha *= object.num('facealpha');
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(canvas, box.x, box.y, box.width, box.height);
  }
}

/** Position in the table for each pixel (0 = first value), -1: outside. */
function findCells(edges: ArrayLike<number>, size: number, toPixel: (value: number) => number): Float32Array {
  const out = new Float32Array(size).fill(-1);
  for (let i = 0; i + 1 < edges.length; i++) {
    let a = toPixel(edges[i]!);
    let b = toPixel(edges[i + 1]!);
    if (Number.isNaN(a) || Number.isNaN(b)) continue;
    const isReverse = b < a;
    if (isReverse) [a, b] = [b, a];
    const start = Math.max(0, Math.ceil(a - 0.5));
    const stop = Math.min(size - 1, Math.floor(b - 0.5));
    for (let p = start; p <= stop; p++) {
      const f = Math.max(0, Math.min(0.9999, (p + 0.5 - a) / (b - a || 1)));
      out[p] = i + (isReverse ? 0.9999 - f : f);
    }
  }
  return out;
}

// ===== PATCHES =====
/** Corner of a triangle: position in the picture, then the values to interpolate */
type Corner = readonly number[];

/** Pixels with their center in a triangle, with the values between the ones of the corners. */
export function scanTriangle(corners: readonly [Corner, Corner, Corner], width: number, height: number, onPixel: (index: number, values: number[]) => void): void {
  const [a, b, c] = corners;
  const [ax, ay, bx, by, cx, cy] = [a[0]!, a[1]!, b[0]!, b[1]!, c[0]!, c[1]!];
  const area = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);
  if (!area) return;
  const values: number[] = [];
  const [left, right] = [Math.max(0, Math.floor(Math.min(ax, bx, cx))), Math.min(width - 1, Math.ceil(Math.max(ax, bx, cx)))];
  const [top, bottom] = [Math.max(0, Math.floor(Math.min(ay, by, cy))), Math.min(height - 1, Math.ceil(Math.max(ay, by, cy)))];
  for (let j = top; j <= bottom; j++) {
    for (let i = left; i <= right; i++) {
      // Never exactly on the edge between two triangles: this pixel would be drawn two times
      const [px, py] = [i + 0.500001, j + 0.500003];
      const wb = ((px - ax) * (cy - ay) - (cx - ax) * (py - ay)) / area;
      const wc = ((bx - ax) * (py - ay) - (px - ax) * (by - ay)) / area;
      const wa = 1 - wb - wc;
      if (wa < 0 || wb < 0 || wc < 0) continue;
      for (let k = 2; k < a.length; k++) values[k - 2] = wa * a[k]! + wb * b[k]! + wc * c[k]!;
      onPixel(j * width + i, values);
    }
  }
}

/** Colors or opacity that change inside the faces: grids of contacts in the MRI viewer. */
function drawInterpolated(ctx: Context, view: AxesView, object: GraphicObject, x: ArrayLike<number>, y: ArrayLike<number>, faces: MatlabArray): void {
  const colors = object.array('facevertexcdata');
  const faceColor = object.rgb('facecolor');
  const isDirect = object.str('cdatamapping') === 'direct';
  const { box } = view.scale;
  const ratio = Math.abs(ctx.getTransform().a) || 1;
  const width = Math.max(1, Math.round(box.width * ratio));
  const height = Math.max(1, Math.round(box.height * ratio));
  const { xlim, ylim } = view.axes.axes!;
  const key = `${object.version} ${view.axes.version} ${getMapKey(view)} ${width} ${height} ${box.x} ${box.y} ${xlim} ${ylim}`;
  const canvas = getPicture(object, key, width, height, ({ data }) => {
    // One value: the color is taken from the colormap for each pixel, as in MATLAB
    const isValue = !faceColor && colors?.columns === 1;
    const getCorner = (face: number, v: number): Corner | null => {
      const rgb = faceColor ?? getPatchColor(colors, v, view, isDirect);
      if (!rgb) return null;
      const alpha = getPatchAlpha(object, 'facealpha', face, v, faces.rows);
      return [(x[v]! - box.x) * ratio, (y[v]! - box.y) * ratio, alpha, ...(isValue ? [colors.values[v]!] : rgb)];
    };
    for (let f = 0; f < faces.rows; f++) {
      const list = Array.from({ length: faces.columns }, (_, k) => faces.values[k * faces.rows + f]!).filter((v) => v > 0).map((v) => getCorner(f, v - 1));
      for (let k = 2; k < list.length; k++) {
        const [a, b, c] = [list[0], list[k - 1], list[k]];
        if (!a || !b || !c) continue;
        scanTriangle([a, b, c], width, height, (index, values) => {
          const alpha = Math.max(0, Math.min(1, values[0]!));
          const map = isValue ? 3 * getColorIndex(values[1]!, view.map, view.clim, isDirect) : 0;
          // Over the faces that are already there
          const old = data[4 * index + 3]! / 255;
          const total = alpha + old * (1 - alpha);
          if (total === 0) return;
          for (let i = 0; i < 3; i++) {
            const color = isValue ? view.map.colors[map + i]! : 255 * values[1 + i]!;
            data[4 * index + i] = (color * alpha + data[4 * index + i]! * old * (1 - alpha)) / total;
          }
          data[4 * index + 3] = 255 * total;
        });
      }
    }
  });
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(canvas, box.x, box.y, box.width, box.height);
}

/** RGB of one vertex or one face, from the table of colors of a patch. */
export function getPatchColor(data: MatlabArray | undefined, index: number, view: Pick<AxesView, 'map' | 'clim'>, isDirect: boolean): number[] | null {
  if (!data) return null;
  const i = data.rows === 1 ? 0 : index;
  if (i >= data.rows) return null;
  const isInteger = !(data.values instanceof Float32Array || data.values instanceof Float64Array);
  if (data.columns === 3) {
    const rgb = [0, 1, 2].map((k) => data.values[k * data.rows + i]! / (isInteger ? 255 : 1));
    return Number.isNaN(rgb[0]!) ? null : rgb;
  }
  const value = data.values[i]!;
  if (Number.isNaN(value)) return null;
  const k = 3 * getColorIndex(value, view.map, view.clim, isDirect, isInteger);
  return [0, 1, 2].map((c) => view.map.colors[k + c]! / 255);
}

/** Opacity of one face: one value, or from the table of the vertices ('flat', 'interp'). */
export function getPatchAlpha(object: Pick<GraphicObject, 'get' | 'array'>, name: 'facealpha' | 'edgealpha', face: number, vertex: number, nFaces: number): number {
  const alpha = object.get(name);
  if (typeof alpha === 'number') return alpha;
  const values = object.array('facevertexalphadata')?.values;
  if (!values || values.length === 0) return 1;
  const value = values.length === 1 ? values[0]! : values[alpha !== 'interp' && values.length === nFaces ? face : vertex];
  return value === undefined || Number.isNaN(value) ? 1 : Math.max(0, Math.min(1, value));
}

function drawPatch(ctx: Context, view: AxesView, object: GraphicObject): void {
  const vertices = object.array('vertices');
  const faces = object.array('faces');
  if (!vertices || !faces) return;
  const { scale } = view;
  const colors = object.array('facevertexcdata');
  const isDirect = object.str('cdatamapping') === 'direct';
  const n = vertices.rows;
  const x = Float64Array.from({ length: n }, (_, i) => scale.x(vertices.values[i]!));
  const y = Float64Array.from({ length: n }, (_, i) => scale.y(vertices.values[n + i]!));
  const faceColor = object.rgb('facecolor');
  const hasFace = object.get('facecolor') !== 'none';
  const edgeColor = object.rgb('edgecolor');
  const hasEdge = object.get('edgecolor') !== 'none' && object.str('linestyle') !== 'none';
  const isPerFace = colors !== undefined && colors.rows === faces.rows && colors.rows !== n;
  ctx.lineWidth = getLineWidth(object);
  ctx.lineJoin = 'round';
  ctx.setLineDash(getDash(object.str('linestyle'), ctx.lineWidth));
  const isOnlyLines = !hasFace && edgeColor !== null;
  const isInterp = hasFace && ((!faceColor && object.get('facecolor') === 'interp' && colors?.rows === n) || (object.get('facealpha') === 'interp' && object.array('facevertexalphadata')?.values.length === n));
  if (isInterp) drawInterpolated(ctx, view, object, x, y, faces);
  if (isOnlyLines) ctx.beginPath();
  for (let f = 0; f < faces.rows; f++) {
    const indices: number[] = [];
    for (let k = 0; k < faces.columns; k++) {
      const v = faces.values[k * faces.rows + f]!;
      if (v > 0) indices.push(v - 1);
    }
    if (indices.length === 0) continue;
    if (!isOnlyLines) ctx.beginPath();
    indices.forEach((v, k) => (k === 0 ? ctx.moveTo(limit(x[v]!), limit(y[v]!)) : ctx.lineTo(limit(x[v]!), limit(y[v]!))));
    ctx.closePath();
    if (isOnlyLines) continue;
    const own = getPatchColor(colors, isPerFace ? f : indices[0]!, view, isDirect);
    if (hasFace && !isInterp && (faceColor || own)) {
      ctx.globalAlpha = getPatchAlpha(object, 'facealpha', f, indices[0]!, faces.rows);
      ctx.fillStyle = faceColor ? getColor(faceColor, null) : css(own!);
      ctx.fill();
    }
    if (hasEdge && (edgeColor || own)) {
      ctx.globalAlpha = getPatchAlpha(object, 'edgealpha', f, indices[0]!, faces.rows);
      ctx.strokeStyle = edgeColor ? getColor(edgeColor, view.theme) : css(own!);
      ctx.stroke();
    }
  }
  if (isOnlyLines && hasEdge) {
    ctx.globalAlpha = getPatchAlpha(object, 'edgealpha', 0, 0, faces.rows);
    ctx.strokeStyle = getColor(edgeColor, view.theme);
    ctx.stroke();
  }
  ctx.setLineDash([]);
  const marker = object.str('marker');
  if (marker !== '' && marker !== 'none') {
    ctx.globalAlpha = 1;
    const size = (object.num('markersize') * 96) / 72;
    for (let i = 0; i < n; i++) {
      const own = getPatchColor(colors, i, view, isDirect);
      const pick = (name: string) => {
        const value = object.get(name);
        const rgb = Array.isArray(value) ? (value as number[]) : value === 'flat' ? own : value === 'auto' ? edgeColor : null;
        return rgb && css(rgb);
      };
      drawMarker(ctx, marker, x[i]!, y[i]!, size, pick('markeredgecolor'), pick('markerfacecolor'), getLineWidth(object));
    }
  }
}

function drawRectangle(ctx: Context, view: AxesView, object: GraphicObject): void {
  const [x, y, width, height] = object.list('position') as [number, number, number, number];
  const { scale } = view;
  const left = Math.min(scale.x(x), scale.x(x + width));
  const right = Math.max(scale.x(x), scale.x(x + width));
  const top = Math.min(scale.y(y), scale.y(y + height));
  const bottom = Math.max(scale.y(y), scale.y(y + height));
  const [cx = 0, cy = cx] = object.list('curvature');
  ctx.beginPath();
  if (cx >= 1 && cy >= 1) ctx.ellipse((left + right) / 2, (top + bottom) / 2, (right - left) / 2, (bottom - top) / 2, 0, 0, 2 * Math.PI);
  else ctx.roundRect(left, top, right - left, bottom - top, (Math.min(right - left, bottom - top) / 2) * Math.max(cx, cy));
  const face = object.rgb('facecolor');
  const edge = object.rgb('edgecolor');
  if (face) {
    ctx.fillStyle = css(face);
    ctx.fill();
  }
  if (edge) {
    ctx.lineWidth = getLineWidth(object);
    ctx.setLineDash(getDash(object.str('linestyle'), ctx.lineWidth));
    ctx.strokeStyle = getColor(edge, view.theme);
    ctx.stroke();
  }
}

// ===== TEXTS =====
export function getTextBlock(ctx: Context, object: GraphicObject, figureHeight: number): TextBlock {
  const style = { size: getFontSize(object, figureHeight), isBold: object.str('fontweight') === 'bold', isItalic: object.str('fontangle') === 'italic' };
  return layoutText(ctx, toLines(object.get('string')), style, object.str('interpreter') !== 'none');
}

/** Position of a text in the figure, in pixels */
export function getTextPosition(view: AxesView, object: GraphicObject): [number, number] {
  const [x = 0, y = 0] = object.list('position');
  const { box } = view.scale;
  switch (object.str('units')) {
    case 'pixels': return [box.x + x, box.y + box.height - y];
    case 'normalized': return [box.x + x * box.width, box.y + box.height - y * box.height];
    case 'points': return [box.x + (x * 96) / 72, box.y + box.height - (y * 96) / 72];
    default: return [view.scale.x(x), view.scale.y(y)];
  }
}

function drawText(ctx: Context, view: AxesView, object: GraphicObject): void {
  const block = getTextBlock(ctx, object, view.figureHeight);
  if (block.width === 0) return;
  const [x, y] = getTextPosition(view, object);
  if (!Number.isFinite(x) || !Number.isFinite(y)) return;
  drawTextAt(ctx, view, object, block, x, y, object.num('rotation'), object.str('horizontalalignment'), object.str('verticalalignment'));
}

function drawTextAt(ctx: Context, view: AxesView, object: GraphicObject, block: TextBlock, x: number, y: number, rotation: number, horizontal: string, vertical: string): void {
  ctx.save();
  ctx.translate(x, y);
  if (rotation) ctx.rotate((-rotation * Math.PI) / 180);
  let [left, top] = getTextOffset(block, horizontal, vertical);
  // Sharp characters
  if (!rotation) {
    left = Math.round(x + left) - x;
    top = Math.round(y + top) - y;
  }
  const background = object.rgb('backgroundcolor');
  const edge = object.rgb('edgecolor');
  if (background || edge) {
    const margin = object.num('margin');
    ctx.beginPath();
    ctx.rect(left - margin, top - margin, block.width + 2 * margin, block.height + 2 * margin);
    if (background) {
      ctx.fillStyle = css(background);
      ctx.fill();
    }
    if (edge) {
      ctx.strokeStyle = css(edge);
      ctx.lineWidth = 1;
      ctx.stroke();
    }
  }
  const color = object.rgb('color') ?? [0, 0, 0];
  ctx.fillStyle = view.theme && isGray(color) ? view.theme.text : css(color);
  drawTextBlock(ctx, block, left, top, horizontal);
  ctx.restore();
}

// ===== AXES =====
const isShown = (axes: GraphicObject) => axes.isVisible;

/** Background and grid. */
export function drawAxesBackground(ctx: Context, view: AxesView): void {
  const { axes, theme } = view;
  if (!isShown(axes)) return;
  const { box } = view.scale;
  const color = axes.rgb('color');
  if (color) {
    ctx.fillStyle = theme && isGray(color) && color[0]! > 0.7 ? (Math.abs(color[0]! - 0.9) < 0.02 ? theme.empty : theme.background) : css(color);
    ctx.fillRect(box.x, box.y, box.width, box.height);
  }
  const grid = axes.rgb('gridcolor') ?? [0.15, 0.15, 0.15];
  ctx.strokeStyle = theme ? theme.grid : css(grid, axes.num('gridalpha'));
  ctx.lineWidth = 1;
  ctx.beginPath();
  if (axes.str('xgrid') === 'on') {
    for (const v of toTicks(axes.axes?.xtick)) {
      const x = Math.round(view.scale.x(v)) + 0.5;
      ctx.moveTo(x, box.y);
      ctx.lineTo(x, box.y + box.height);
    }
  }
  if (axes.str('ygrid') === 'on') {
    for (const v of toTicks(axes.axes?.ytick)) {
      const y = Math.round(view.scale.y(v)) + 0.5;
      ctx.moveTo(box.x, y);
      ctx.lineTo(box.x + box.width, y);
    }
  }
  ctx.stroke();
}

const toTicks = (ticks: unknown): number[] => (Array.isArray(ticks) ? ticks.filter((v) => typeof v === 'number') : []);

/** x10^n: above the vertical axis, at the end of the horizontal axis */
function drawExponents(ctx: Context, { axes, theme, scale: { box }, figureHeight }: AxesView): void {
  const { xexponent, yexponent, xtick, ytick } = axes.axes!;
  const size = getFontSize(axes, figureHeight);
  const draw = (n: number | undefined, name: string, place: (width: number, height: number) => [number, number]) => {
    const color = axes.rgb(name);
    if (!n || !color) return;
    const block = layoutText(ctx, [`\\times10^{${n}}`], { size, isBold: false, isItalic: false }, true);
    ctx.fillStyle = theme ? theme.text : getColor(color, null);
    drawTextBlock(ctx, block, ...place(block.width, block.height), 'left');
  };
  const isRight = axes.str('yaxislocation') === 'right';
  if (toTicks(ytick).length) draw(yexponent, 'ycolor', (width, height) => [Math.round(isRight ? box.x + box.width - width : box.x), Math.round(box.y - height - 2)]);
  if (toTicks(xtick).length) draw(xexponent, 'xcolor', (width) => [Math.round(box.x + box.width - width), Math.round(box.y + box.height + 1.5 * size + 3)]);
}

/** Lines, ticks and labels around the axes. */
export function drawAxesFrame(ctx: Context, view: AxesView): void {
  const { axes, theme, graphics } = view;
  const { box } = view.scale;
  const info = axes.axes;
  const getObject = (name: string) => graphics.get(axes.num(name));
  let leftSpace = 0;
  let bottomSpace = 0;
  if (isShown(axes) && info) {
    const size = getFontSize(axes, view.figureHeight);
    const style = { size, isBold: axes.str('fontweight') === 'bold', isItalic: axes.str('fontangle') === 'italic' };
    const isTex = axes.str('ticklabelinterpreter') !== 'none';
    const isBox = axes.str('box') === 'on';
    const colorOf = (name: string) => {
      const rgb = axes.rgb(name);
      return rgb && getColor(rgb, theme && { ...theme, line: theme.axis });
    };
    const xColor = colorOf('xcolor');
    const yColor = colorOf('ycolor');
    const left = Math.round(box.x) + 0.5;
    const right = Math.round(box.x + box.width) - 0.5;
    const top = Math.round(box.y) + 0.5;
    const bottom = Math.round(box.y + box.height) - 0.5;
    const tick = Math.max(box.width, box.height) * (axes.list('ticklength')[0] ?? 0);
    const direction = axes.str('tickdir') === 'out' ? -1 : 1;
    const isTop = axes.str('xaxislocation') === 'top';
    const isRight = axes.str('yaxislocation') === 'right';
    const zeroY = axes.str('xaxislocation') === 'origin' ? Math.round(view.scale.y(0)) + 0.5 : null;
    ctx.lineWidth = Math.max(1, (axes.num('linewidth') * 96) / 72);
    if (xColor) {
      ctx.strokeStyle = xColor;
      ctx.beginPath();
      const base = zeroY ?? (isTop ? top : bottom);
      ctx.moveTo(left, base);
      ctx.lineTo(right, base);
      if (isBox) {
        ctx.moveTo(left, isTop ? bottom : top);
        ctx.lineTo(right, isTop ? bottom : top);
      }
      const labels = (info.xticklabel ?? []) as string[];
      const ticks = toTicks(info.xtick);
      ctx.fillStyle = theme ? theme.text : xColor;
      ticks.forEach((v, i) => {
        const x = view.scale.x(v);
        if (x < box.x - 1 || x > box.x + box.width + 1) return;
        const px = Math.min(right, Math.max(left, Math.round(x) + 0.5));
        ctx.moveTo(px, base);
        ctx.lineTo(px, base - (isTop ? -1 : 1) * direction * tick);
        if (labels.length === 0) return;
        const block = layoutText(ctx, toLines(labels[i % labels.length]), style, isTex);
        const rotation = axes.num('xticklabelrotation');
        if (rotation) {
          ctx.save();
          ctx.translate(x, base + 4);
          ctx.rotate((-rotation * Math.PI) / 180);
          drawTextBlock(ctx, block, rotation > 0 ? -block.width : 0, -block.height / 2, 'left');
          ctx.restore();
          bottomSpace = Math.max(bottomSpace, block.width * Math.abs(Math.sin((rotation * Math.PI) / 180)) + size);
        } else {
          drawTextBlock(ctx, block, Math.round(x - block.width / 2), isTop ? base - block.height - 3 : base + 3, 'center');
          bottomSpace = Math.max(bottomSpace, block.height + 3);
        }
      });
      ctx.stroke();
    }
    if (yColor) {
      ctx.strokeStyle = yColor;
      ctx.beginPath();
      const base = isRight ? right : left;
      ctx.moveTo(base, top);
      ctx.lineTo(base, bottom);
      if (isBox) {
        ctx.moveTo(isRight ? left : right, top);
        ctx.lineTo(isRight ? left : right, bottom);
      }
      const labels = (info.yticklabel ?? []) as string[];
      const ticks = toTicks(info.ytick);
      ctx.fillStyle = theme ? theme.text : yColor;
      ticks.forEach((v, i) => {
        const y = view.scale.y(v);
        if (y < box.y - 1 || y > box.y + box.height + 1) return;
        const py = Math.min(bottom, Math.max(top, Math.round(y) + 0.5));
        ctx.moveTo(base, py);
        ctx.lineTo(base + (isRight ? -1 : 1) * direction * tick, py);
        if (labels.length === 0) return;
        const block = layoutText(ctx, toLines(labels[i % labels.length]), style, isTex);
        drawTextBlock(ctx, block, isRight ? right + 5 : left - 5 - block.width, Math.round(y - block.height / 2), isRight ? 'left' : 'right');
        leftSpace = Math.max(leftSpace, block.width + 5);
      });
      ctx.stroke();
    }
  }
  drawExponents(ctx, view);
  // Title and labels: centered on the sides of the axes, except if their position was set
  const drawLabel = (name: string, x: number, y: number, rotation: number, vertical: string) => {
    const label = getObject(name);
    const isPlaced = label?.list('position').some((v) => v !== 0);
    if (!label?.isVisible || (name !== 'title' && !isShown(axes) && !isPlaced)) return;
    const block = getTextBlock(ctx, label, view.figureHeight);
    if (block.width === 0) return;
    if (isPlaced) drawTextAt(ctx, view, label, block, ...getTextPosition(view, label), label.num('rotation'), label.str('horizontalalignment'), label.props.verticalalignment === undefined ? vertical : label.str('verticalalignment'));
    else drawTextAt(ctx, view, label, block, x, y, label.num('rotation') || rotation, 'center', vertical);
  };
  drawLabel('title', box.x + box.width / 2, box.y - 5, 0, 'bottom');
  drawLabel('xlabel', box.x + box.width / 2, box.y + box.height + bottomSpace + 2, 0, 'top');
  const isRight = axes.str('yaxislocation') === 'right';
  drawLabel('ylabel', isRight ? box.x + box.width + leftSpace + 3 : box.x - leftSpace - 3, box.y + box.height / 2, 90, isRight ? 'top' : 'bottom');
}
