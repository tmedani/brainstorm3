// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Actions of the mouse on all the types of figures, with the real MATLAB: see web/README.md
// The expected results were measured in the desktop version, with the same actions made by the robot of Java.
// mouse_desktop.json: values after each action (direction of the view, angle, limits, time).
// Not the vertical limits of the columns: here the mouse is on a signal, not at the point of the measurements.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { after, afterEach, before, test } from 'node:test';
import { openCommand } from './command.js';
import { openPage } from './open_page.js';

const ACTIONS = ['click', 'drag', 'shift+drag', 'middle drag', 'right drag', 'ctrl+drag', 'wheel', 'ctrl+wheel', 'shift+wheel', 'double click', 'right click'];
// turn, move, zoom: camera. x, y: limits of the axes. "~": also other changes, because of the previous actions
const VIEW_3D = ['', 'turn', 'move', 'move', '', '', 'zoom', 'zoom', 'zoom', '~turn zoom', 'menu'];
const VIEW_2D = ['', '', 'move', 'move', '~', '~', 'zoom', 'zoom', 'zoom', '~zoom', 'menu'];
const FIGURES = {
  butterfly: ['time', 'selection', 'selection', '', 'y', 'y', 'x', 'y', 'y', '~x y time selection', 'menu'],
  column: ['~selection', 'selection', 'selection', '', '', '', 'x', 'y', '', '~x y selection', 'menu'],
  sources: VIEW_3D,
  surface: VIEW_3D,
  mri3d: ['', 'turn', 'move', 'move', '', '~', 'zoom', 'zoom', 'zoom', '~turn zoom', '~'],
  mriviewer: ['cross', 'cross', '', '', '', '', 'cross', 'x y', 'cross', '~x y cross', 'menu'],
  topo3d: VIEW_3D,
  topo2d: VIEW_2D,
  topodisc: VIEW_2D,
  topospectrum: VIEW_2D,
  layout: ['~', 'move', 'move', 'move', '~', '', 'zoom', 'time', '', '~zoom', 'menu'],
  channels: VIEW_3D,
  timefreq: ['time freq', 'selection', '', '', '', '', 'x', 'y', 'x', '~y selection', 'menu'],
  spectrum: ['freq', 'selection', '', '', '', '', 'x', 'y', 'y', '~x selection', 'menu'],
  connect: null,
  connectimage: ['channels', '', '', '', '', '', 'x y', 'x y', 'x y', '~x y', 'menu'],
  pac: ['', '', '', '', '', '', 'x', 'y', 'x', '~y', 'menu'],
  erpimage: ['time channels', '', '', '', '', '', 'x', 'y', 'x', '~y', 'menu'],
  noisecov: ['', '', '', '', '', '', 'x y', 'x y', 'x y', '~x y', ''],
};

const DESKTOP = JSON.parse(readFileSync(new URL('mouse_desktop.json', import.meta.url), 'utf8'));

let session;
let page;
let matlab;

before(async () => {
  session = await openPage();
  ({ page } = session);
  // Same size of the figures as in the desktop version
  await page.setViewportSize({ width: 1400, height: 973 });
  ({ matlab } = await openCommand(session));
}, { timeout: 150000 });
after(() => session?.close());
afterEach((t) => session.save(`mouse_${t.name}`));

const getState = async () => JSON.parse(/STATE (\{.*\})/.exec(await matlab("test_figure('state')"))[1]);

/** What is different between two states of the figure */
function getChanges(a, b) {
  const isSame = (x, y) => [x].flat(3).every((v, i) => Math.abs((v ?? 0) - ([y].flat(3)[i] ?? 0)) <= 1e-4 * Math.max(1e-12, ...[x].flat(3).map(Math.abs)));
  const changes = ['time', 'freq', 'channels', 'selection', 'cross'].filter((name) => JSON.stringify(a[name]) !== JSON.stringify(b[name]));
  a.axes.forEach((axes, i) => {
    const is = (name) => !isSame(axes[name], b.axes[i][name]);
    if (axes.tag === 'Axes3D') changes.push(...[is('up') && 'turn', is('target') && 'move', is('angle') && 'zoom']);
    else if (!/EventsBar|Color/i.test(axes.tag)) changes.push(...[is('xlim') && 'x', is('ylim') && 'y']);
  });
  return [...new Set(changes.filter(Boolean))].sort();
}

/** Values that are not the ones of the desktop version: a movement in the wrong direction, for example */
function getErrors(expected, state) {
  const errors = [];
  const check = (name, a, b, scale) => a.some((v, i) => !(Math.abs(v - b[i]) <= 0.02 * scale)) && errors.push(`${name} [${b.map((v) => Number(v).toPrecision(3))}], desktop [${a}]`);
  const axes = state.axes.find((a) => a.tag === 'Axes3D');
  if (expected.view) {
    const delta = axes.position.map((v, i) => v - axes.target[i]);
    check('view', expected.view, [...delta.map((v) => v / Math.hypot(...delta)), ...axes.up], 1);
  }
  if (expected.angle) check('angle', expected.angle, [axes.angle], expected.angle[0]);
  if (expected.time) check('time', expected.time, [state.time], 0.25);
  const others = state.axes.filter((a) => !/Axes3D|olor|vents/.test(a.tag));
  (expected.limits ?? []).forEach((limits, i) => {
    const values = [...others[i].xlim, ...others[i].ylim];
    check('x', limits.slice(0, 2), values.slice(0, 2), limits[1] - limits[0]);
    check('y', limits.slice(2), values.slice(2), limits[3] - limits[2]);
  });
  return errors;
}

for (const [name, expected] of Object.entries(FIGURES)) {
  // After a time limit, the actions continue in the next figure: long limit, for a busy computer
  test(`figure ${name}`, { timeout: 240000 }, async () => {
    const { mouse, keyboard } = page;
    await matlab(`test_figure('open', '${name}')`);
    const box = await page.locator('.figure').last().locator('.figure-content').boundingBox();
    let [x, y] = name === 'mriviewer' ? [0.27, 0.3] : [0.45, 0.4];
    if (name === 'column') [x, y] = JSON.parse(/POINT (\[.*\])/.exec(await matlab("test_figure('point', 20)"))[1]);
    [x, y] = [Math.round(box.x + x * box.width), Math.round(box.y + y * box.height)];
    const withKey = async (key, fcn) => {
      if (key) await keyboard.down(key);
      await fcn();
      if (key) await keyboard.up(key);
    };
    const drag = (button, dx, dy, key) => withKey(key, async () => {
      await mouse.move(x, y);
      await mouse.down({ button });
      for (let n = 1; n <= 6; n++) {
        await mouse.move(x + Math.round((dx * n) / 6), y + Math.round((dy * n) / 6));
        // Movements that are grouped do not give the same scale, also in the desktop version
        await session.answered();
      }
      await mouse.up({ button });
    });
    const wheel = (delta, key) => withKey(key, async () => {
      await mouse.move(x, y);
      for (let n = 0; n < 2; n++) {
        await mouse.wheel(0, delta);
        await session.wait(80);
      }
    });
    const run = {
      click: () => mouse.click(x, y),
      drag: () => drag('left', 90, 25),
      'shift+drag': () => drag('left', 60, 40, 'Shift'),
      'middle drag': () => drag('middle', 60, 40),
      'right drag': () => drag('right', 50, 60),
      'ctrl+drag': () => drag('left', 50, 60, 'Control'),
      wheel: () => wheel(-120),
      'ctrl+wheel': () => wheel(-120, 'Control'),
      'shift+wheel': () => wheel(120, 'Shift'),
      'double click': () => mouse.dblclick(x, y),
      'right click': () => mouse.click(x, y, { button: 'right' }),
    };
    if (name === 'connect') {
      assert.match(await matlab("test_figure('link')"), /LINK ok/);
      return;
    }
    const wrong = [];
    let last = await getState();
    for (const [i, action] of ACTIONS.entries()) {
      await run[action]();
      await session.wait(250);
      await session.ready();
      const hasMenu = (await page.locator('.menu').count()) > 0;
      for (let n = 0; n < 3 && (await page.locator('.menu').count()); n++) await keyboard.press('Escape');
      const next = await getState();
      const changes = [...getChanges(last, next), ...(hasMenu ? ['menu'] : [])];
      last = next;
      const isMore = expected[i].startsWith('~');
      const wanted = expected[i].replace('~', '').split(' ').filter(Boolean).sort();
      const isOk = isMore ? wanted.every((v) => changes.includes(v)) : changes.join() === wanted.join();
      if (!isOk) wrong.push(`${action}: ${changes.join(' ') || 'nothing'}, expected ${expected[i] || 'nothing'}`);
      wrong.push(...getErrors(DESKTOP[name][action], next).map((text) => `${action}: ${text}`));
    }
    assert.deepEqual(wrong, []);
  });
}

// Same names as in the desktop version, with a figure of the same size
test('sensors inside a rectangle, also with a quick movement', { timeout: 60000 }, async () => {
  await matlab("test_figure('open', 'topo2d')");
  const box = await page.locator('.figure').last().locator('.figure-content').boundingBox();
  const [x, y] = [box.x + 0.45 * box.width, box.y + 0.4 * box.height];
  for (const [size, names] of [[[50, 60], 'FCz'], [[150, 150], 'C4,CP2,FC2,C2']]) {
    await page.mouse.move(x, y);
    await page.mouse.down({ button: 'right' });
    await page.mouse.move(x + size[0], y + size[1], { steps: 6 });
    await page.mouse.up({ button: 'right' });
    await session.ready();
    assert.equal((await getState()).names, names);
    await matlab("bst_figures('SetSelectedRows', {})");
  }
});

test('no error in the page', () => assert.deepEqual(session.problems, []));
