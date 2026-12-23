// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Calls onIdle once, when isUsed() was false during all the delay (in ms). */
export function watchIdle({ isUsed, delay, onIdle, interval = 10000 }) {
  let lastUse = Date.now();
  const timer = setInterval(() => {
    if (isUsed()) lastUse = Date.now();
    else if (Date.now() - lastUse > delay) {
      // The user can come back and cancel
      lastUse = Date.now();
      onIdle();
    }
  }, interval);
  timer.unref();
}
