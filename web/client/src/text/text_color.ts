// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

export const getLight = (rgb: number[]) => 0.3 * rgb[0]! + 0.59 * rgb[1]! + 0.11 * rgb[2]!;
export const css = (rgb: number[]) => `rgb(${rgb.join(' ')})`;

/** Color for a text on the background of the page: lighter with the dark theme. */
export const textColor = (color: number[]) => (getLight(color) < 130 ? `light-dark(${css(color)}, color-mix(in srgb, ${css(color)} 35%, white))` : css(color));
