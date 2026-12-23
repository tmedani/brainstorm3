// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Name of the file after the selection of another format. Same rule as in java_getfile.m. */
export function getFileName(name: string, suffix: string, format: string): string {
  if (!name || !suffix || suffix === '.folder' || suffix.startsWith('*') || suffix.startsWith('.*')) return name;
  const base = name.replace(/\.[^.]*$/, '');
  if (suffix.startsWith('_') && !suffix.includes('.') && format.toUpperCase().startsWith('BST')) {
    // Files of Brainstorm: tag_name.mat
    const tag = suffix.slice(1);
    return `${tag}_${base.replaceAll(`_${tag}`, '').replaceAll(`${tag}_`, '')}.mat`;
  }
  // .ext or _name.ext
  if (suffix.startsWith('.') || suffix.startsWith('_')) return base + suffix;
  return suffix;
}
