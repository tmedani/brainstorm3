// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { Camera } from '../api/types';
import { css } from './colors';
import { drawAxesBackground, drawAxesFrame, drawObject, getAxesView, getMapKey, getSortedObjects, getWeight, type AxesView, type Context, type PlotTheme } from './canvas2d';
import { getBox, getContainers, getFigureSize } from './layout';
import type { GraphicObject, Graphics } from './objects';
import { isWebGL, Scene3D } from './scene3d';

/** Number of points from which the objects that do not change are kept as a picture. */
const HEAVY = 20000;

interface Layer {
  canvas: OffscreenCanvas;
  key: string;
  /** Objects in this picture */
  versions: string[];
}

/** Draws one figure in a canvas. */
export class Painter {
  private readonly scenes = new Map<number, Scene3D>();
  private readonly layers = new Map<number, Layer>();
  private readonly lastVersions = new Map<number, string[]>();
  /** Cameras moved with the mouse: MATLAB has not answered yet */
  readonly cameras = new Map<number, Camera>();

  /** 3D objects: number of points computed for one point of the canvas */
  quality = 1;

  constructor(private readonly graphics: Graphics, readonly h: number) {}

  /** @returns False if the 3D graphics are not available */
  draw(ctx: CanvasRenderingContext2D, theme: PlotTheme, ratio: number): boolean {
    const figure = this.graphics.get(this.h);
    if (!figure) return true;
    const { width, height } = getFigureSize(figure);
    const plotTheme = getPlotTheme(this.graphics, figure, theme);
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.fillStyle = getBackground(this.graphics, figure, theme);
    ctx.fillRect(0, 0, width, height);
    let isComplete = true;
    const axesList = new Set<number>();
    for (const object of getContainers(this.graphics, figure)) {
      if (object.type === 'uipanel') {
        const box = getBox(this.graphics, object);
        const color = object.rgb('backgroundcolor');
        if (color && object.isVisible) {
          ctx.fillStyle = css(color);
          ctx.fillRect(box.x, box.y, box.width, box.height);
        }
        continue;
      }
      if (!object.axes) continue;
      axesList.add(object.h);
      const view = getAxesView(this.graphics, object, height, plotTheme);
      if (view.scale.box.width < 1 || view.scale.box.height < 1) continue;
      if (object.axes.is3D && object.axes.camera) {
        if (!this.draw3D(ctx, view, this.cameras.get(object.h) ?? object.axes.camera, width, height, ratio)) isComplete = false;
      } else {
        this.draw2D(ctx, view, width, height, ratio);
      }
    }
    for (const h of [...this.scenes.keys(), ...this.lastVersions.keys()]) if (!axesList.has(h)) this.forget(h);
    return isComplete;
  }

  private draw3D(ctx: CanvasRenderingContext2D, view: AxesView, camera: Camera, width: number, height: number, ratio: number): boolean {
    let isDrawn = false;
    if (isWebGL()) {
      let scene = this.scenes.get(view.axes.h);
      if (!scene) this.scenes.set(view.axes.h, (scene = new Scene3D()));
      isDrawn = scene.draw(ctx, view, camera, width, height, ratio, this.quality);
    }
    // Texts at a position of the figure
    for (const object of this.graphics.walk(view.axes)) if (object.type === 'text' && object.str('units') !== 'data') drawObject(ctx, view, object);
    return isDrawn;
  }

  private draw2D(ctx: CanvasRenderingContext2D, view: AxesView, width: number, height: number, ratio: number): void {
    const { h } = view.axes;
    const objects = getSortedObjects(this.graphics, view.axes);
    const versions = objects.map((o) => `${o.h}.${o.version}`);
    const { box } = view.scale;
    const { clim, xlim, ylim } = view.axes.axes!;
    const key = [ratio, width, height, box.x, box.y, box.width, box.height, xlim, ylim, clim, view.theme?.background, ...['xdir', 'ydir', 'xscale', 'yscale', 'color', 'xgrid', 'ygrid', 'visible'].map((n) => view.axes.get(n)), view.axes.axes!.xtick, view.axes.axes!.ytick, getMapKey(view)].join(' ');
    // Objects that did not change since the last time
    const last = this.lastVersions.get(h) ?? [];
    let layer = this.layers.get(h);
    if (layer && (layer.key !== key || layer.versions.some((v, i) => v !== versions[i]))) layer = undefined;
    let common = 0;
    while (common < last.length && common < versions.length && last[common] === versions[common]) common++;
    const nLayer = layer?.versions.length ?? 0;
    const weight = objects.slice(nLayer, common).reduce((sum, o) => sum + getWeight(o), 0);
    if (weight > HEAVY && common < versions.length) {
      const canvas = new OffscreenCanvas(ctx.canvas.width, ctx.canvas.height);
      const offscreen = canvas.getContext('2d')!;
      if (layer) offscreen.drawImage(layer.canvas, 0, 0);
      offscreen.setTransform(ratio, 0, 0, ratio, 0, 0);
      if (!layer) drawAxesBackground(offscreen, view);
      for (const object of objects.slice(nLayer, common)) drawObject(offscreen, view, object);
      layer = { canvas, key, versions: versions.slice(0, common) };
    }
    if (layer) {
      this.layers.set(h, layer);
      ctx.save();
      ctx.setTransform(1, 0, 0, 1, 0, 0);
      ctx.drawImage(layer.canvas, 0, 0);
      ctx.restore();
    } else {
      this.layers.delete(h);
      drawAxesBackground(ctx, view);
    }
    for (const object of objects.slice(layer?.versions.length ?? 0)) drawObject(ctx as Context, view, object);
    drawAxesFrame(ctx, view);
    this.lastVersions.set(h, versions);
  }

  private forget(h: number): void {
    this.scenes.get(h)?.dispose();
    this.scenes.delete(h);
    this.layers.delete(h);
    this.lastVersions.delete(h);
    this.cameras.delete(h);
  }

  dispose(): void {
    for (const h of [...this.scenes.keys()]) this.forget(h);
  }
}

const isLightGray = (c: number[]) => Math.min(...c) > 0.7 && Math.max(...c) - Math.min(...c) < 0.03;

/** The 3D views have the colors of MATLAB, also in the dark theme. */
export function isThemed(graphics: Graphics, figure: GraphicObject): boolean {
  const color = figure.rgb('color');
  if (color && !isLightGray(color)) return false;
  for (const object of getContainers(graphics, figure)) if (object.str('tag') === 'Axes3D' || object.axes?.is3D) return false;
  return true;
}

/** Label with the color of the figure: it must also have the color of the page. Example: the time above the recordings */
export function isBlended(graphics: Graphics, figure: GraphicObject, control: GraphicObject): boolean {
  const color = figure.rgb('color');
  return isThemed(graphics, figure) && (control.rgb('backgroundcolor')?.every((v, i) => Math.abs(v - (color?.[i] ?? 0.94)) < 0.01) ?? true);
}

const getPlotTheme = (graphics: Graphics, figure: GraphicObject, theme: PlotTheme): PlotTheme | null => (isThemed(graphics, figure) ? theme : null);

export function getBackground(graphics: Graphics, figure: GraphicObject, theme: PlotTheme): string {
  return isThemed(graphics, figure) ? theme.background : css(figure.rgb('color') ?? [0.94, 0.94, 0.94]);
}
