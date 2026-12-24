// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

export interface Place {
  x: number;
  y: number;
  /** Submenu: other side of the parent, if there is no space on the right */
  xOther?: number;
  /** The parent opened to the left: continue in this direction, to not cover the first menus */
  isLeft?: boolean;
}

const MARGIN = 4;

/** Keeps the menu inside the page */
export function placeMenu({ x, y, xOther, isLeft = false }: Place, width: number, height: number, pageWidth: number, pageHeight: number): Required<Omit<Place, 'xOther'>> {
  const isRightFree = x + width <= pageWidth - MARGIN;
  let toLeft = false;
  if (xOther === undefined) {
    if (!isRightFree) x = Math.max(MARGIN, pageWidth - width - MARGIN);
  } else {
    toLeft = !isRightFree || (isLeft && xOther - width >= MARGIN);
    if (toLeft) x = Math.max(MARGIN, xOther - width);
  }
  if (y + height > pageHeight - MARGIN) y = Math.max(MARGIN, pageHeight - height - MARGIN);
  return { x, y, isLeft: toLeft };
}
