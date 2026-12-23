// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { GraphicObject, Graphics } from './objects';

/** In pixels, from the top-left corner of the figure */
export interface Box {
  x: number;
  y: number;
  width: number;
  height: number;
}

/** Font of MATLAB: height of "em" in pixels */
export function getFontSize(object: GraphicObject, figureHeight: number): number {
  const size = object.num('fontsize');
  switch (object.str('fontunits')) {
    case 'pixels': return size;
    case 'normalized': return size * figureHeight;
    case 'inches': return size * 96;
    case 'centimeters': return (size * 96) / 2.54;
    default: return (size * 96) / 72;
  }
}

/** Size known by MATLAB: the positions of the objects are computed for this size. */
export function getFigureSize(figure: GraphicObject): { width: number; height: number } {
  const [, , width, height] = figure.list('position');
  return { width: width!, height: height! };
}

/** Position of an axes, a control or a legend. Same as GetPixels in bst_web_axes.m, with the vertical axis from the top. */
export function getBox(graphics: Graphics, object: GraphicObject): Box {
  const parent = graphics.get(object.parent);
  let outer: Box;
  if (!parent || parent.type === 'figure') {
    const size = parent ? getFigureSize(parent) : { width: 1, height: 1 };
    outer = { x: 0, y: 0, ...size };
  } else {
    outer = getBox(graphics, parent);
  }
  const position = object.list('position');
  let [x, y, width, height] = [position[0] ?? 0, position[1] ?? 0, position[2] ?? 1, position[3] ?? 1];
  const units = object.str('units') || 'pixels';
  if (units === 'pixels') {
    // The first pixel is 1
    x -= 1;
    y -= 1;
  } else if (units === 'normalized') {
    x *= outer.width;
    y *= outer.height;
    width *= outer.width;
    height *= outer.height;
  } else {
    const font = object.num('fontsize') || 12;
    const sx = { points: 96 / 72, inches: 96, centimeters: 96 / 2.54, characters: font * 0.55 }[units] ?? 1;
    const sy = units === 'characters' ? font * 1.3 : sx;
    x *= sx;
    y *= sy;
    width *= sx;
    height *= sy;
  }
  return { x: outer.x + x, y: outer.y + outer.height - y - height, width, height };
}

/** From the values of the axes to the pixels of the figure. */
export interface Scale {
  box: Box;
  x: (value: number) => number;
  y: (value: number) => number;
  /** Linear axis: pixel = a * value + b. Null for a logarithmic axis */
  linearX: [number, number] | null;
  linearY: [number, number] | null;
}

/** Same as GetPlotBox and GetFraction in bst_web_axes.m */
export function getScale(graphics: Graphics, axes: GraphicObject): Scale {
  let box = getBox(graphics, axes);
  const xlim = axes.axes?.xlim ?? [0, 1];
  const ylim = axes.axes?.ylim ?? [0, 1];
  if (axes.str('dataaspectratiomode') === 'manual' && !axes.axes?.is3D) {
    const ratio = axes.list('dataaspectratio');
    const width = (xlim[1] - xlim[0]) / (ratio[0] || 1);
    const height = (ylim[1] - ylim[0]) / (ratio[1] || 1);
    const zoom = Math.min(box.width / width, box.height / height);
    box = { x: box.x + (box.width - width * zoom) / 2, y: box.y + (box.height - height * zoom) / 2, width: width * zoom, height: height * zoom };
  }
  const make = (limits: [number, number], isLog: boolean, isReverse: boolean, start: number, size: number) => {
    const convert = (v: number) => (isLog ? Math.log10(Math.max(v, 1e-300)) : v);
    const min = convert(limits[0]);
    let a = size / (convert(limits[1]) - min || 1);
    let b = start - a * min;
    if (isReverse) {
      a = -a;
      b = 2 * start + size - b;
    }
    return { map: (v: number) => a * (isLog ? Math.log10(v) : v) + b, linear: isLog ? null : ([a, b] as [number, number]) };
  };
  const x = make(xlim, axes.str('xscale') === 'log', axes.str('xdir') === 'reverse', box.x, box.width);
  const y = make(ylim, axes.str('yscale') === 'log', axes.str('ydir') === 'reverse', -(box.y + box.height), box.height);
  return {
    box,
    x: x.map,
    y: (v) => -y.map(v),
    linearX: x.linear,
    linearY: y.linear && [-y.linear[0], -y.linear[1]],
  };
}

/** Axes and panels, from the back to the front. */
export function* getContainers(graphics: Graphics, parent: GraphicObject): Generator<GraphicObject> {
  for (let i = parent.children.length - 1; i >= 0; i--) {
    const child = graphics.get(parent.children[i]!);
    if (child?.type === 'axes') yield child;
    else if (child?.type === 'uipanel' && child.isVisible) {
      yield child;
      yield* getContainers(graphics, child);
    }
  }
}
