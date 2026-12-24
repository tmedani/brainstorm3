// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/**
 * Buttons, fields and texts that the user cannot see completely, and cannot reach with a scroll bar.
 * Runs in the page. @param {string} selector Part of the page to check
 */
export function findHidden(selector) {
  const TOLERANCE = 2;
  const found = [];
  const describe = (e) => `${e.tagName.toLowerCase()} "${(e.title || e.ariaLabel || e.textContent || e.className).trim().slice(0, 50)}"`;
  for (const root of document.querySelectorAll(selector)) {
    if (!root.checkVisibility()) continue;
    for (const e of root.querySelectorAll('button, input, select, textarea, label, legend, [role], .ui-label')) {
      if (!e.checkVisibility({ visibilityProperty: true }) || e.closest('[aria-hidden="true"]') || e.closest('.tree, svg')) continue;
      let r = e.getBoundingClientRect();
      if (r.width === 0 || r.height === 0) continue;
      let box = { left: r.left, right: r.right, top: r.top, bottom: r.bottom };
      for (let p = e.parentElement; p; p = p.parentElement) {
        const style = getComputedStyle(p);
        const b = p.getBoundingClientRect();
        const reachX = /auto|scroll/.test(style.overflowX);
        const reachY = /auto|scroll/.test(style.overflowY);
        const cutX = style.overflowX !== 'visible' && !reachX && (box.left < b.left - TOLERANCE || box.right > b.right + TOLERANCE);
        const cutY = style.overflowY !== 'visible' && !reachY && (box.top < b.top - TOLERANCE || box.bottom > b.bottom + TOLERANCE);
        // The rows of buttons of Brainstorm have no scroll bar to the side: the user does not see that there is more
        const isAside = reachX && !p.closest('.ui-list, .ui-table, table') && (box.right > b.right + TOLERANCE || box.left < b.left - TOLERANCE);
        if (isAside) {
          found.push(`${describe(e)} on the side of ${p.className || p.tagName}`);
          break;
        }
        if (cutX || cutY) {
          found.push(`${describe(e)} cut by ${p.className || p.tagName}`);
          break;
        }
        // In a list with a scroll bar: the list itself must be visible
        if (reachX) [box.left, box.right] = [Math.max(box.left, b.left), Math.min(box.right, b.right)];
        if (reachY) [box.top, box.bottom] = [Math.max(box.top, b.top), Math.min(box.bottom, b.bottom)];
        if (box.right < box.left || box.bottom < box.top) box = { left: b.left, right: b.right, top: b.top, bottom: b.bottom };
      }
      if (box.left < -TOLERANCE || box.top < -TOLERANCE || box.right > innerWidth + TOLERANCE || box.bottom > innerHeight + TOLERANCE) found.push(`${describe(e)} outside of the page`);
      else if (/^(BUTTON|LABEL|LEGEND)$/.test(e.tagName) && e.scrollWidth > e.clientWidth + TOLERANCE && getComputedStyle(e).overflowX !== 'visible' && !e.title) found.push(`${describe(e)} text cut`);
      else if (/^(BUTTON|INPUT|SELECT|TEXTAREA)$/.test(e.tagName)) {
        // Another element is over the middle of this one, and receives the click
        const [x, y] = [(Math.max(r.left, box.left) + Math.min(r.right, box.right)) / 2, (Math.max(r.top, box.top) + Math.min(r.bottom, box.bottom)) / 2];
        // Not at the limit of a list with a scroll bar
        const isShown = r.left >= box.left - 1 && r.right <= box.right + 1 && r.top >= box.top - 1 && r.bottom <= box.bottom + 1;
        const over = isShown ? document.elementFromPoint(x, y) : null;
        if (over && !e.contains(over) && !over.contains(e) && !over.closest('label')?.contains(e)) found.push(`${describe(e)} covered by ${describe(over)}`);
      }
    }
  }
  return [...new Set(found)];
}

// The last one: 1400 x 900 with a zoom of 200 %
export const SIZES = [[1920, 1080], [1400, 900], [1200, 700], [1024, 640], [700, 450]];
