// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { toList } from '../api/decode';
import { getBox, getFigureSize, getFontSize } from './layout';
import type { GraphicObject, Graphics } from './objects';

export interface LegendPlace {
  /** Distances from the sides of the figure: only one horizontal and one vertical */
  left?: number;
  right?: number;
  top?: number;
  bottom?: number;
  /** "left" is the center of the legend */
  isCentered: boolean;
  isRow: boolean;
  maxHeight: number;
  fontSize: number;
  items: { name: string; plot: GraphicObject | undefined }[];
}

export function getLegend(graphics: Graphics, figure: GraphicObject, legend: GraphicObject): LegendPlace | null {
  const axes = (graphics.get(legend.parent) ?? figure).children.map((h) => graphics.get(h)).find((o) => o?.type === 'axes' && o.num('legend') === legend.h);
  if (!axes) return null;
  const box = getBox(graphics, axes);
  const size = getFigureSize(figure);
  const plots = toList(legend.get('plotchildren') as number | number[]);
  const where = legend.str('location').toLowerCase();
  const isOutside = where.endsWith('outside');
  const isSide = /east|west/.test(where);
  const margin = 8;
  const place: LegendPlace = {
    isCentered: false, isRow: legend.str('orientation') === 'horizontal', maxHeight: box.height, fontSize: getFontSize(legend, size.height),
    items: toList(legend.get('string') as string | string[]).map((name, i) => ({ name, plot: graphics.get(plots[i] ?? 0) })),
  };
  if (where === 'none') {
    const own = getBox(graphics, legend);
    return { ...place, left: own.x, top: own.y };
  }
  if (where.includes('west')) isOutside ? (place.right = size.width - box.x + margin) : (place.left = box.x + margin);
  else if (where.includes('east') || where === 'best') isOutside ? (place.left = box.x + box.width + margin) : (place.right = size.width - box.x - box.width + margin);
  else Object.assign(place, { left: box.x + box.width / 2, isCentered: true });
  if (where.startsWith('south')) isOutside && !isSide ? (place.top = box.y + box.height + 24) : (place.bottom = size.height - box.y - box.height + margin);
  else if (/^(east|west)/.test(where)) place.top = box.y + box.height / 3;
  else isOutside && !isSide ? (place.bottom = size.height - box.y + margin) : (place.top = box.y + margin);
  return place;
}
