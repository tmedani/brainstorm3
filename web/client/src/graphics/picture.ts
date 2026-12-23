// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { PlotTheme } from './canvas2d';
import { getDash, getLineWidth } from './canvas2d';
import { css } from './colors';
import { getBox, getFigureSize, getFontSize } from './layout';
import { getLegend } from './legend';
import type { GraphicObject, Graphics } from './objects';
import { isThemed, Painter } from './painter';
import { isWebGL } from './scene3d';
import { drawTextBlock, layoutText, toLines } from './text';

/** Same as the light theme of the page: the pictures are for the reports and the articles. */
const LIGHT: PlotTheme = { background: '#ffffff', axis: '#808896', text: '#374151', grid: '#e9ecf0', line: '#1f2937' };

/** The browser needs some seconds when the graphics card stops, see scene3d.ts */
const MAX_WAIT = 8000;
const WAIT = 250;

/** Picture of a figure for MATLAB (getframe.m), as a PNG file in base64. */
export async function takePicture(graphics: Graphics, h: number, ratio: number): Promise<string> {
  const figure = graphics.get(h);
  if (!figure) throw new Error('This figure does not exist.');
  await document.fonts.ready;
  const { width, height } = getFigureSize(figure);
  const canvas = document.createElement('canvas');
  canvas.width = Math.max(1, Math.round(width * ratio));
  canvas.height = Math.max(1, Math.round(height * ratio));
  const ctx = canvas.getContext('2d')!;
  const painter = new Painter(graphics, h);
  try {
    // Never an incomplete picture: it could be used in a report
    for (let time = 0; !painter.draw(ctx, LIGHT, ratio); time += WAIT) {
      if (!isWebGL()) throw new Error('This browser has no 3D graphics (WebGL).');
      if (time >= MAX_WAIT) throw new Error('The 3D graphics of the browser do not work now: the picture was not created. Try again, or reload the page.');
      await new Promise((resolve) => setTimeout(resolve, WAIT));
      if (graphics.get(h) !== figure) throw new Error('This figure was closed: the picture was not created.');
    }
  } finally {
    painter.dispose();
  }
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  drawControls(ctx, graphics, figure, figure);
  const url = canvas.toDataURL('image/png');
  return url.slice(url.indexOf(',') + 1);
}

/** Legends and texts, that are not in the canvas of the page. Same as in MATLAB: the buttons are not in the pictures. */
function drawControls(ctx: CanvasRenderingContext2D, graphics: Graphics, figure: GraphicObject, parent: GraphicObject): void {
  for (let i = parent.children.length - 1; i >= 0; i--) {
    const child = graphics.get(parent.children[i]!);
    if (!child?.isVisible) continue;
    if (child.type === 'uipanel') drawControls(ctx, graphics, figure, child);
    else if (child.type === 'legend') drawLegend(ctx, graphics, figure, child);
    else if (child.type === 'uicontrol' && child.str('style') === 'text') drawLabel(ctx, graphics, figure, child);
  }
}

function drawLabel(ctx: CanvasRenderingContext2D, graphics: Graphics, figure: GraphicObject, label: GraphicObject): void {
  const box = getBox(graphics, label);
  const size = getFontSize(label, getFigureSize(figure).height);
  const lines = toLines(label.get('string')).map((line) => line.replace(/<[^>]*>/g, ''));
  const block = layoutText(ctx, lines, { size, isBold: label.str('fontweight') === 'bold', isItalic: false }, false);
  const align = label.str('horizontalalignment');
  ctx.save();
  ctx.beginPath();
  ctx.rect(box.x, box.y, box.width, box.height);
  ctx.clip();
  const background = label.rgb('backgroundcolor');
  if (background && !isThemed(graphics, figure)) {
    ctx.fillStyle = css(background);
    ctx.fillRect(box.x, box.y, box.width, box.height);
  }
  ctx.fillStyle = css(label.rgb('foregroundcolor') ?? [0, 0, 0]);
  const free = box.width - block.width;
  drawTextBlock(ctx, block, box.x + (align === 'left' ? 0 : align === 'right' ? free : free / 2), box.y, align);
  ctx.restore();
}

function drawLegend(ctx: CanvasRenderingContext2D, graphics: Graphics, figure: GraphicObject, legend: GraphicObject): void {
  const place = getLegend(graphics, figure, legend);
  if (!place || place.items.length === 0) return;
  const size = getFigureSize(figure);
  const [paddingX, paddingY, sample, gap] = [8, 4, 28, 10];
  const blocks = place.items.map(({ name }) => layoutText(ctx, toLines(name), { size: place.fontSize, isBold: false, isItalic: false }, false));
  const widths = blocks.map((b) => sample + b.width);
  const heights = blocks.map((b) => b.height + 1);
  const rowHeight = Math.max(...heights);
  const width = 2 * paddingX + (place.isRow ? widths.reduce((sum, w) => sum + w + gap, -gap) : Math.max(...widths));
  const height = 2 * paddingY + (place.isRow ? rowHeight : Math.min(place.maxHeight, heights.reduce((sum, h) => sum + h, 0)));
  const left = place.right !== undefined ? size.width - place.right - width : place.left! - (place.isCentered ? width / 2 : 0);
  const top = place.bottom !== undefined ? size.height - place.bottom - height : place.top!;
  ctx.save();
  ctx.beginPath();
  ctx.roundRect(left, top, width, height, 4);
  if (legend.str('box') !== 'off') {
    ctx.fillStyle = 'rgba(255, 255, 255, 0.88)';
    ctx.fill();
    ctx.strokeStyle = LIGHT.grid;
    ctx.lineWidth = 1;
    ctx.stroke();
  }
  ctx.clip();
  let x = left + paddingX;
  let y = top + paddingY;
  place.items.forEach(({ plot }, i) => {
    const middle = y + (place.isRow ? rowHeight : heights[i]!) / 2;
    ctx.globalAlpha = plot && !plot.isVisible ? 0.4 : 1;
    if (plot?.type === 'line') {
      ctx.strokeStyle = css(plot.rgb('color') ?? [0, 0, 0]);
      ctx.lineWidth = Math.min(4, getLineWidth(plot));
      ctx.setLineDash(getDash(plot.str('linestyle'), ctx.lineWidth));
      ctx.beginPath();
      ctx.moveTo(x, middle);
      ctx.lineTo(x + sample - 6, middle);
      ctx.stroke();
    } else if (plot) {
      ctx.fillStyle = css(plot.rgb('facecolor') ?? [0.5, 0.5, 0.5]);
      ctx.fillRect(x, middle - 5, 14, 10);
    }
    ctx.fillStyle = LIGHT.text;
    drawTextBlock(ctx, blocks[i]!, x + sample, y, 'left');
    if (place.isRow) x += widths[i]! + gap;
    else y += heights[i]!;
  });
  ctx.restore();
}
