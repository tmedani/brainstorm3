// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the page in a real browser, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { after, afterEach, before, test } from 'node:test';
import { openPage } from './open_page.js';

let session;
let gateway;
let browser;
let page;
let address;
let problems;
let row;
let openRow;
let waitName;
let wait;
let ready;
let figure;
let picture;

const names = () => page.locator('.tree-row').allInnerTexts();
const dialog = () => page.locator('dialog[open]');
const popup = () => page.locator('.ui-window').last();
const time = () => page.getByTitle(/^Current time/).first();
async function setTime(value) {
  await time().fill(String(value));
  await time().press('Enter');
  await ready();
}
const nFigures = () => page.locator('.figure').count();
const waitFigures = (n) => page.waitForFunction((k) => document.querySelectorAll('.figure').length === k, n, { timeout: 30000 });
async function closeAll() {
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
}

before(async () => {
  session = await openPage();
  ({ gateway, browser, page, address, problems, row, openRow, waitName, wait, ready, figure, picture } = session);
});
after(() => session?.close());
afterEach((t) => session.save(t.name));

// Measured: 45 to 49 s on a Windows laptop
const START = process.platform === 'win32' ? 90 : 40;

test(`start screen, then the database, in less than ${START} s`, async () => {
  const start = Date.now();
  await page.goto(address);
  await page.locator('.start').waitFor();
  await page.locator('.tree-row').first().waitFor({ timeout: 100000 });
  const seconds = (Date.now() - start) / 1000;
  console.log(`Start: ${seconds.toFixed(1)} s`);
  assert.ok(seconds < START);
  // The key is not in the address of the page anymore
  assert.ok(!page.url().includes('key='));
});

test('a page without the key is refused', async () => {
  const other = await browser.newContext();
  const page2 = await other.newPage();
  await page2.goto(address.split('#')[0]);
  await page2.getByText('This page is not connected to Brainstorm.').waitFor();
  await other.close();
});

test('tree: functional view and folders', async () => {
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await waitName('(subjects)');
  await openRow('Subject01');
  await openRow('Sim');
  await waitName('Sim ERP');
});

test('menu: opens in less than 0.5 s, keyboard', async () => {
  await row('Sim ERP').click({ button: 'right' });
  await page.locator('.menu-item').first().waitFor();
  await page.keyboard.press('Escape');
  const start = Date.now();
  await row('Sim ERP').click({ button: 'right' });
  await page.locator('.menu-item').first().waitFor();
  const ms = Date.now() - start;
  console.log(`Menu: ${ms} ms`);
  assert.ok(ms < 500);
  await page.keyboard.press('ArrowDown');
  assert.equal(await page.locator('.menu-item.is-current').count(), 1);
  await page.keyboard.press('Escape');
  assert.equal(await page.locator('.menu').count(), 0);
});

test('recordings and sources follow the same time', async () => {
  await row('Sim ERP').dblclick();
  await waitFigures(1);
  // The file that was opened shows its content in the tree
  await page.locator('.tree-row[aria-level="5"]').first().dblclick();
  await waitFigures(2);
  await ready();
  const [signals, map] = [page.locator('.figure').nth(0), page.locator('.figure').nth(1)];
  const before = [await picture(signals), await picture(map)];
  await setTime(100);
  assert.ok(await picture(signals) !== before[0], 'Cursor of the recordings');
  assert.ok(await picture(map) !== before[1], 'Source map');
  // Arrow: next sample
  await signals.locator('.figure-content').press('ArrowRight');
  await ready();
  assert.equal(Number(await time().inputValue()), 101);
  // Click beside the signals (a click on a signal selects it)
  const box = await signals.locator('canvas').first().boundingBox();
  await page.mouse.click(box.x + box.width * 0.75, box.y + box.height * 0.2);
  await ready();
  assert.ok(Number(await time().inputValue()) > 200, await time().inputValue());
});

test('links: click on a signal, Enter, Escape', async () => {
  const signals = page.locator('.figure').first();
  await signals.locator('.figure-content').press('Escape');
  const box = await signals.locator('canvas').first().boundingBox();
  const start = await picture(signals);
  // The first signal under the mouse, near the peak
  await setTime(100);
  for (let y = 0.15; y < 0.8; y += 0.02) {
    await page.mouse.click(box.x + box.width * 0.37, box.y + box.height * y);
    await ready();
    await signals.locator('.figure-content').press('Enter');
    await ready();
    if ((await nFigures()) === 3) break;
  }
  assert.equal(await nFigures(), 3, 'New figure with the selected signal');
  await page.locator('.figure').last().getByRole('button', { name: 'Close' }).click();
  await waitFigures(2);
  await signals.locator('.figure-content').press('Escape');
  assert.ok(start.length > 0);
});

test('double-click in the recordings: the zoom is removed', async () => {
  const signals = page.locator('.figure').first();
  const box = await signals.locator('canvas').first().boundingBox();
  // The same clicks at the beginning and at the end: they also select a signal
  const reset = async () => {
    await page.mouse.dblclick(box.x + box.width / 2, box.y + box.height / 2);
    await ready();
    await signals.locator('.figure-content').press('Escape');
    await setTime(100);
  };
  await reset();
  const start = await picture(signals);
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  await page.mouse.wheel(0, -300);
  await ready();
  assert.ok(await picture(signals) !== start, 'Zoom');
  await reset();
  await session.same(start, await picture(signals), 'Without zoom');
});

test('links: next and previous file, with the same time', async () => {
  await row('Sim ERP').click();
  await page.keyboard.press('Control+c');
  await row(/^Sim$/).click();
  await page.keyboard.press('Control+v');
  await waitName('Sim ERP_02');
  await setTime(250);
  const titles = () => page.locator('.figure-title span').allInnerTexts();
  const before = await titles();
  await page.locator('.figure').first().locator('.figure-content').press('F3');
  await page.waitForFunction((old) => [...document.querySelectorAll('.figure-title span')].some((s, i) => s.textContent !== old[i]), before, { timeout: 20000 });
  await ready();
  assert.equal(Number(await time().inputValue()), 250);
  await page.locator('.figure').first().locator('.figure-content').press('Shift+F3');
  await page.waitForFunction((old) => [...document.querySelectorAll('.figure-title span')].every((s, i) => s.textContent === old[i]), before, { timeout: 20000 });
  await row('Sim ERP_02').click();
  await page.keyboard.press('Delete');
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await waitName('Sim ERP_02', false);
});

test('two pages show the same time and the same figures', async () => {
  const page2 = await page.context().newPage();
  await page2.goto(address);
  const n = await nFigures();
  await page2.waitForFunction((k) => document.querySelectorAll('.figure').length === k, n, { timeout: 20000 });
  await page2.waitForFunction(() => Number(document.querySelector('[title^="Current time"]:is(input)')?.value) === 250);
  // Two sizes: the figures have the size of the page in front
  const isFull = () => [...document.querySelectorAll('.figure-content')].every((e) => Math.abs(e.clientWidth - e.querySelector('canvas').clientWidth) <= 1);
  await page2.setViewportSize({ width: 1150, height: 760 });
  await page2.waitForFunction(isFull, null, { timeout: 10000 });
  await page.waitForFunction(() => [...document.querySelectorAll('.figure-content')].some((e) => Math.abs(e.clientWidth - e.querySelector('canvas').clientWidth) > 1), null, { timeout: 10000 });
  await page.evaluate(() => dispatchEvent(new Event('focus')));
  await page.waitForFunction(isFull, null, { timeout: 10000 });
  await page.bringToFront();
  await setTime(300);
  await page2.waitForFunction(() => Number(document.querySelector('[title^="Current time"]:is(input)').value) === 300, null, { timeout: 5000 });
  await page.locator('.figure').last().getByRole('button', { name: 'Close' }).click();
  await page2.waitForFunction((k) => document.querySelectorAll('.figure').length === k, n - 1, { timeout: 10000 });
  await page2.close();
  await page.bringToFront();
});

test('rename a file: the special characters are only text', async () => {
  const name = 'My <b>file</b> <img src=x onerror=alert(1)> & "é" µ';
  await row('Sim ERP').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill(name);
  await page.keyboard.press('Enter');
  await waitName(name);
  await ready();
  assert.ok((await names()).includes(name));
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Sim ERP');
  await page.keyboard.press('Enter');
  await waitName(name, false);
  await ready();
});

test('process: drag the file, pipeline editor, run', async () => {
  await row('Sim ERP').dragTo(page.locator('.process-panel .ui-files:visible').first());
  await page.locator('.process-panel', { hasText: 'Data [1]' }).waitFor();
  await page.getByTitle('Start').click();
  // This file is open in a figure
  await dialog().getByText('Close the file viewer now?').waitFor();
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await popup().waitFor();
  await popup().getByTitle(/Add process/i).click();
  for (const name of ['Pre-process', 'Band-pass filter']) await page.locator('.menu-item', { hasText: name }).first().click();
  await popup().getByText('Upper cutoff').first().waitFor();
  const cutoff = popup().locator('input[type="text"]');
  const values = await cutoff.evaluateAll((l) => l.map((e) => e.value));
  await cutoff.nth(values.indexOf('40.000')).fill('30');
  await cutoff.nth(values.indexOf('40.000')).press('Tab');
  await ready();
  await popup().getByRole('button', { name: 'Run' }).click();
  await waitName('low(30Hz)');
  // The warnings of the process: this file is short
  await popup().waitFor();
  await ready();
  await popup().getByRole('button', { name: 'Close' }).first().click();
  await page.waitForFunction(() => document.querySelectorAll('.ui-window').length === 0);
});

test('delete: the key works after a click on the arrow of a folder', async () => {
  await row('low(30Hz)').click();
  const arrow = page.locator('.tree-arrow').first();
  await arrow.click();
  await arrow.click();
  await row('low(30Hz)').waitFor();
  await page.keyboard.press('Delete');
  await dialog().getByText(/permanently deleted/).waitFor({ timeout: 10000 });
  await dialog().getByRole('button', { name: 'No' }).click();
  await dialog().waitFor({ state: 'detached' });
  await waitName('low(30Hz)');
});

test('delete: the question is still there after a reload of the page', async () => {
  await row('Sim ERP').dblclick();
  await waitFigures(1);
  await row('low(30Hz)').click();
  await page.keyboard.press('Delete');
  await dialog().getByText(/permanently deleted/).waitFor();
  await page.reload();
  await dialog().getByText(/permanently deleted/).waitFor({ timeout: 10000 });
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await page.locator('.tree-row').first().waitFor({ timeout: 20000 });
  await openRow('Subject01');
  await openRow('Sim');
  await waitName('Sim ERP');
  await waitName('low(30Hz)', false);
  // The figures are open again
  await waitFigures(1);
  await closeAll();
});

test('two pages: the tree of the second one follows the first one', async () => {
  const page2 = await page.context().newPage();
  await page2.goto(address);
  await page2.locator('.tree-row').first().waitFor();
  await page.bringToFront();
  await row('Sim ERP').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Shared');
  await page.keyboard.press('Enter');
  // The second page opens the folder of the renamed file
  await page2.locator('.tree-row', { hasText: 'Shared' }).waitFor({ timeout: 20000 });
  await page2.close();
  await row('Shared').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Sim ERP');
  await page.keyboard.press('Enter');
  await waitName('Sim ERP');
});

test('channels: 3D display, and the table of the channel editor', async () => {
  await row('10-10 (65)').dblclick();
  await waitFigures(1);
  await ready();
  assert.ok((await picture(page.locator('.figure').first())).length > 5000);
  await session.runItem(row('10-10 (65)'), 'Edit channel file');
  const table = page.locator('.ui-table').first();
  await table.waitFor({ timeout: 20000 });
  assert.equal(await table.getAttribute('aria-rowcount'), '66', '65 channels and the titles');
  // Only the visible rows are in the page: move in the table until this channel is there
  const channel = table.locator('[role="gridcell"]', { hasText: /^Cz$/ }).first();
  await table.locator('[role="gridcell"]').first().click();
  for (let i = 0; i < 10 && await channel.count() === 0; i++) await page.keyboard.press('PageDown');
  await channel.click();
  await ready();
  assert.ok(await table.locator('[aria-selected="true"]').count() > 0);
  await closeAll();
});

test('MRI viewer: click in a slice, wheel, keys', async () => {
  await page.getByTitle(/^Anatomy/).first().click();
  await row('Default anatomy').waitFor();
  await openRow('Default anatomy');
  await row('MRI').dblclick();
  await waitFigures(1);
  await ready();
  const viewer = page.locator('.figure').first();
  const start = await picture(viewer);
  const texts = () => viewer.innerText();
  const old = await texts();
  assert.match(old, /SCS:/);
  const box = await viewer.locator('canvas').first().boundingBox();
  await page.mouse.click(box.x + box.width * 0.2, box.y + box.height * 0.2);
  await ready();
  assert.notEqual(await texts(), old, 'Coordinates');
  const clicked = await picture(viewer);
  assert.ok(clicked !== start);
  await page.mouse.wheel(0, 100);
  await ready();
  assert.ok(await picture(viewer) !== clicked, 'Next slice');
  await closeAll();
});

test('preferences: the window of the desktop version', async () => {
  // With the keyboard: Safari does not give the focus to a button after a click
  await page.getByRole('button', { name: 'Edit preferences' }).focus();
  await page.keyboard.press('Enter');
  await popup().getByText('Display GFP over time series').waitFor();
  assert.equal(await popup().getByText('OpenGL rendering').count(), 0);
  // The keyboard stays in this window
  for (let i = 0; i < 30; i++) {
    await page.keyboard.press('Tab');
    assert.ok(await page.evaluate(() => document.activeElement.closest('.ui-window') !== null), `Tab ${i}`);
  }
  await popup().getByRole('button', { name: 'Cancel' }).click();
  await page.waitForFunction(() => document.querySelectorAll('.ui-window').length === 0);
  // Then it returns to the button
  await page.waitForFunction(() => document.activeElement.getAttribute('aria-label') === 'Edit preferences');
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
});

test('small screen: no horizontal scroll', async () => {
  await page.setViewportSize({ width: 400, height: 800 });
  await wait(400);
  const width = await page.evaluate(() => document.documentElement.scrollWidth - innerWidth);
  assert.ok(width <= 0, `${width} pixels too wide`);
  await page.setViewportSize({ width: 1400, height: 900 });
});

/** All the processes started by the gateway. */
function getMatlab() {
  const list = execFileSync('ps', ['-A', '-o', 'pid=,ppid='], { encoding: 'utf8' }).trim().split('\n').map((l) => l.trim().split(/\s+/).map(Number));
  const children = (pid) => list.filter(([, parent]) => parent === pid).flatMap(([child]) => [child, ...children(child)]);
  const pids = children(gateway.pid);
  assert.ok(pids.length > 0);
  return pids;
}

test('MATLAB does not answer: Restart and Quit are still in the menu', { skip: process.platform === 'win32' }, async () => {
  const pids = getMatlab();
  for (const pid of pids) process.kill(pid, 'SIGSTOP');
  try {
    await page.getByTitle('Anatomy', { exact: true }).click();
    await page.getByRole('menuitem', { name: 'File' }).click();
    for (const text of ['MATLAB is working', 'Restart MATLAB', 'Quit']) await page.locator('.menu-item', { hasText: text }).waitFor({ timeout: 4000 });
    await page.keyboard.press('Escape');
  } finally {
    for (const pid of pids) process.kill(pid, 'SIGCONT');
  }
  await page.locator('.menubar-busy').waitFor({ state: 'detached', timeout: 20000 });
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await ready();
});

test('MATLAB stops during the work: message, and new start', { skip: process.platform === 'win32' }, async () => {
  const pids = getMatlab();
  for (const pid of pids) process.kill(pid, 'SIGKILL');
  await page.locator('.banner').waitFor({ timeout: 15000 });
  // The items that do not need MATLAB are still in the menu
  await page.getByRole('menuitem', { name: 'File' }).click();
  await page.locator('.menu-item', { hasText: 'Restart MATLAB' }).waitFor({ timeout: 5000 });
  await page.keyboard.press('Escape');
  await page.locator('.banner button').click();
  // Brainstorm was not closed correctly: question of Brainstorm itself, reload the protocol
  await dialog().getByRole('button', { name: 'Yes' }).click({ timeout: 60000 });
  await page.locator('.banner').waitFor({ state: 'detached', timeout: 60000 });
  await page.locator('.tree-row').first().waitFor({ timeout: 60000 });
});

test('no error in the browser', () => {
  // Messages of the network when MATLAB was stopped, and of the page without the key
  assert.deepEqual(problems.filter((p) => !/Failed to load resource|can.t establish a connection|connection to .* was interrupted/.test(p)), []);
});

test('quit', async () => {
  await page.getByRole('menuitem', { name: 'File' }).click();
  await page.locator('.menu-item', { hasText: 'Quit' }).click();
  await new Promise((resolve) => (gateway.exitCode === null ? gateway.once('exit', resolve) : resolve()));
  assert.equal(gateway.exitCode, 0);
});
