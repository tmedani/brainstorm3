// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Units written for MATLAB (TeX) => text. */
export function formatUnits(units: string): string {
  return units
    .replace(/\\mu/g, 'µ').replace(/\\Delta/gi, 'Δ').replace(/\\sigma/g, 'σ').replace(/\\cdot/g, '·')
    .replace(/\^\{?2\}?/g, '²').replace(/\^\{?-1\}?/g, '⁻¹').replace(/_\{(.*?)\}/g, '$1').replace(/[{}\\]/g, '');
}
