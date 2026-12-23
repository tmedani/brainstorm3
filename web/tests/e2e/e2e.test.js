// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the page in a real browser, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { after, before, test } from 'node:test';
import { openPage } from './open_page.js';

let session;
let gateway;
let browser;
let page;
let address;
let problems;

const row = (name) => page.locator('.tree-row', { hasText: name }).first();
const names = () => page.locator('.tree-row').allInnerTexts();
const dialog = () => page.locator('dialog[open]');
const wait = (ms) => page.waitForTimeout(ms);

async function openRow(name) {
  if ((await row(name).getAttribute('aria-expanded')) !== 'false') return;
  await row(name).locator('.tree-arrow').click();
  await page.waitForFunction((n) => [...document.querySelectorAll('.tree-row')].some((r) => r.textContent.includes(n) && r.ariaExpanded === 'true'), name);
}
const waitName = (name, isThere = true) =>
  page.waitForFunction(([n, is]) => [...document.querySelectorAll('.tree-row')].some((r) => r.textContent.includes(n)) === is, [name, isThere], { timeout: 20000 });

before(async () => {
  session = await openPage();
  ({ gateway, browser, page, address, problems } = session);
});
after(() => session?.close());

test('start screen, then the database, in less than 30 s', async () => {
  const start = Date.now();
  await page.goto(address);
  await page.locator('.start h1').waitFor();
  await page.locator('.tree-row').first().waitFor({ timeout: 60000 });
  const seconds = (Date.now() - start) / 1000;
  console.log(`Start: ${seconds.toFixed(1)} s`);
  assert.ok(seconds < 30);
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
  await page.locator('.timeseries-figure').waitFor();
  await openRow('Sim ERP');
  await page.locator('.tree-row[aria-level="5"]').first().dblclick();
  const canvas = page.locator('canvas[data-sample]');
  await canvas.waitFor({ timeout: 60000 });
  const input = page.locator('.time-buttons input');
  await input.fill('100');
  await input.press('Enter');
  await page.waitForFunction(() => document.querySelector('canvas[data-sample]').dataset.sample === '200');
  assert.deepEqual(await page.locator('.figure-time').allInnerTexts(), ['100 ms', '100 ms']);
  // Arrow: next sample
  await page.locator('.timeseries-figure').press('ArrowRight');
  await page.waitForFunction(() => document.querySelector('canvas[data-sample]').dataset.sample === '201');
  assert.equal(await input.inputValue(), '101');
  // Click in the recordings
  const box = await page.locator('.timeseries-figure').boundingBox();
  await page.mouse.click(box.x + 58 + (box.width - 98) / 2, box.y + 30);
  await page.waitForFunction(() => ['299', '300'].includes(document.querySelector('canvas[data-sample]').dataset.sample));
});

test('images per second when the time changes', async () => {
  const result = await page.evaluate(async () => {
    const canvas = document.querySelector('canvas[data-sample]');
    const gl = document.createElement('canvas').getContext('webgl2');
    const info = gl.getExtension('WEBGL_debug_renderer_info');
    const seen = new Set();
    const press = (key) => document.body.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true }));
    press('Home');
    await new Promise((resolve) => setTimeout(resolve, 1000));
    const start = performance.now();
    let n = 0;
    while (performance.now() - start < 4000) {
      press(n % 1000 < 500 ? 'ArrowRight' : 'ArrowLeft');
      await new Promise(requestAnimationFrame);
      seen.add(`${n} ${canvas.dataset.sample}`);
      n++;
    }
    return { fps: n / 4, maps: seen.size, renderer: info ? gl.getParameter(info.UNMASKED_RENDERER_WEBGL) : '' };
  });
  console.log(`${result.fps} images per second, ${result.renderer}`);
  // Only with a graphics card
  if (!/llvmpipe|swiftshader/i.test(result.renderer)) assert.ok(result.fps >= 30);
});

// ===== LINKS BETWEEN THE FIGURES =====
const signals = (i) => page.locator('.timeseries-figure').nth(i);
const nChannels = (i) => signals(i).locator('canvas').getAttribute('data-channels').then(Number);
const waitCount = (selector, n) => page.waitForFunction(([s, k]) => document.querySelectorAll(s).length === k, [selector, n], { timeout: 20000 });
const waitChannels = (i, n) =>
  page.waitForFunction(([k, count]) => document.querySelectorAll('.timeseries-figure canvas')[k]?.dataset.channels === String(count), [i, n], { timeout: 20000 });

/** Click on the line of a channel, in the column view. */
async function clickChannel(i, channel) {
  const box = await signals(i).boundingBox();
  const n = await nChannels(i);
  await page.mouse.click(box.x + 64 + (box.width - 104) * 0.7, box.y + 26 + ((channel + 0.5) * (box.height - 64)) / n);
}

test('links: selected channels, Enter, Escape', async () => {
  const all = await nChannels(0);
  assert.ok(all > 5);
  await signals(0).getByRole('button', { name: 'Display mode' }).click();
  await clickChannel(0, 1);
  await clickChannel(0, 3);
  const names = (await signals(0).locator('.figure-channels').innerText()).split(', ');
  assert.equal(names.length, 2);
  await signals(0).press('Enter');
  await waitCount('.timeseries-figure', 2);
  await waitChannels(1, 2);
  // The new figure has its own list, and the selection is empty
  await waitCount('.figure-channels', 0);
  // A channel selected in one figure is selected in the other one
  await clickChannel(1, 0);
  await waitCount('.figure-channels', 2);
  assert.deepEqual(await page.locator('.figure-channels').allInnerTexts(), [names[0], names[0]]);
  await signals(1).press('Escape');
  await waitCount('.figure-channels', 0);
});

test('links: time selection, zoom, double-click', async () => {
  const cursor = () => page.locator('.timeseries-figure .time-cursor').evaluateAll((list) => list.map((e) => e.style.transform));
  const box = await signals(0).boundingBox();
  await page.locator('.time-buttons input').fill('200');
  await page.locator('.time-buttons input').press('Enter');
  await page.mouse.move(box.x + 0.55 * box.width, box.y + 60);
  await page.mouse.down();
  await page.mouse.move(box.x + 0.8 * box.width, box.y + 60, { steps: 5 });
  await page.mouse.up();
  await waitCount('.time-interval', 2);
  const texts = await page.locator('.time-interval').allInnerTexts();
  assert.equal(texts[0], texts[1]);
  const before = await cursor();
  // Shift + click: zoom in the selection
  await page.keyboard.down('Shift');
  await page.mouse.click(box.x + 0.7 * box.width, box.y + 60);
  await page.keyboard.up('Shift');
  await waitCount('.time-interval', 0);
  const after = await cursor();
  assert.ok(after[0] !== before[0] && after[1] !== before[1], 'All the recordings are zoomed');
  await signals(1).dblclick({ position: { x: 200, y: 60 } });
  await page.locator('.time-buttons input').fill('200');
  await page.locator('.time-buttons input').press('Enter');
  await wait(200);
  assert.deepEqual(await cursor(), before);
  // Mouse wheel
  await page.mouse.move(box.x + 0.7 * box.width, box.y + 60);
  await page.mouse.wheel(0, -200);
  await wait(200);
  const wheel = await cursor();
  assert.ok(wheel[0] !== before[0] && wheel[1] !== before[1]);
  await signals(0).dblclick({ position: { x: 200, y: 60 } });
  await signals(0).press('Escape');
});

test('links: bad channels', async () => {
  const all = await nChannels(0);
  await clickChannel(1, 0);
  await waitCount('.figure-channels', 2);
  await signals(1).press('Delete');
  await waitChannels(1, 1);
  await waitChannels(0, all - 1);
  await waitCount('.figure-channels', 0);
  await signals(0).press('Shift+Escape');
  await waitChannels(0, all);
  await waitChannels(1, 2);
  // Only the selected channel
  await clickChannel(0, 1);
  await signals(0).press('Shift+Delete');
  await waitChannels(0, 1);
  await signals(0).press('Shift+Escape');
  await waitChannels(0, all);
});

test('links: sources of the recordings, recordings of the sources, menus', async () => {
  const active = () => page.locator('.figure.is-active').getAttribute('data-figure');
  const ids = await page.locator('.figure').evaluateAll((list) => list.map((f) => [f.dataset.figure, f.querySelector('.surface-figure') !== null]));
  const map = ids.find(([, isMap]) => isMap)[0];
  const main = ids.find(([, isMap]) => !isMap)[0];
  await signals(0).press('Control+s');
  await page.waitForFunction((id) => document.querySelector('.figure.is-active')?.dataset.figure === id, map);
  await page.locator('.surface-figure').press('Control+r');
  await page.waitForFunction((id) => document.querySelector('.figure.is-active')?.dataset.figure === id, main);
  assert.equal(await active(), main);
  await clickChannel(0, 2);
  await signals(0).click({ button: 'right', position: { x: 300, y: 100 } });
  await page.locator('.menu-item', { hasText: 'Channels' }).hover();
  await waitCount('.menu', 2);
  const items = (await page.locator('.menu-item').allInnerTexts()).join('|');
  for (const name of ['View sources', 'View selected', 'Mark selected as bad', 'Mark all channels as good', 'Navigator', 'Flip Y axis']) assert.ok(items.includes(name), name);
  await page.locator('.menu-item', { hasText: 'Reset selection' }).click();
  await waitCount('.figure-channels', 0);
  await page.locator('.surface-figure').click({ button: 'right' });
  await page.locator('.menu-item', { hasText: 'Apply this view to all figures' }).click();
  await waitCount('.menu', 0);
});

test('links: next and previous file, with the same time', async () => {
  await row('Sim ERP').click();
  await page.keyboard.press('Control+c');
  await row(/^Sim$/).click();
  await page.keyboard.press('Control+v');
  await waitName('Sim ERP_02');
  const titles = () => page.locator('.figure-title span').allInnerTexts();
  await page.locator('.time-buttons input').fill('250');
  await page.locator('.time-buttons input').press('Enter');
  await wait(500);
  const before = await titles();
  await signals(0).press('F3');
  await page.waitForFunction((old) => [...document.querySelectorAll('.figure-title span')].every((s, i) => s.textContent !== old[i]), before, { timeout: 20000 });
  await page.waitForFunction(() => document.querySelector('canvas[data-sample]')?.dataset.sample === '350', null, { timeout: 20000 });
  assert.equal(await page.locator('.time-buttons input').inputValue(), '250');
  await signals(0).press('Shift+F3');
  await page.waitForFunction((old) => [...document.querySelectorAll('.figure-title span')].every((s) => !s.textContent.includes('_02')), null, { timeout: 20000 });
  await row('Sim ERP_02').click();
  await page.keyboard.press('Delete');
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await waitName('Sim ERP_02', false);
});

test('links: two pages show the same time, channels and figures', async () => {
  const page2 = await page.context().newPage();
  await page2.goto(address);
  await page2.locator('.timeseries-figure').nth(1).waitFor({ timeout: 20000 });
  await page2.waitForFunction(() => document.querySelector('.time-buttons input').value === '250');
  await page.bringToFront();
  await clickChannel(0, 0);
  const name = await signals(0).locator('.figure-channels').innerText();
  await page.locator('.time-buttons input').fill('300');
  await page.locator('.time-buttons input').press('Enter');
  await page2.waitForFunction(() => document.querySelector('.time-buttons input').value === '300', null, { timeout: 5000 });
  await page2.waitForFunction((n) => document.querySelector('.figure-channels')?.textContent === n, name, { timeout: 5000 });
  // Close the second figure in this page
  await page.locator('.figure', { has: page.locator('.timeseries-figure') }).nth(1).getByRole('button', { name: 'Close' }).click();
  await page2.waitForFunction(() => document.querySelectorAll('.figure').length === 2, null, { timeout: 5000 });
  await page2.close();
  await page.bringToFront();
  await signals(0).press('Escape');
  await signals(0).getByRole('button', { name: 'Display mode' }).click();
  await wait(800);
});

test('surface options', async () => {
  await page.locator('.surface-figure').click();
  await page.getByRole('tab', { name: 'Surface' }).click();
  await page.getByRole('button', { name: 'Left', exact: true }).click();
  assert.equal(await page.getByRole('button', { name: 'Left', exact: true }).getAttribute('aria-pressed'), 'true');
  await page.getByRole('button', { name: 'Edge' }).click();
  await page.getByRole('button', { name: 'Reset', exact: true }).click();
  await page.getByLabel('Smooth:').fill('40');
  await page.getByLabel('Smooth:').press('Tab');
  await wait(800);
  assert.equal(await page.locator('.figure-error').count(), 0);
});

test('rename a file: the special characters are only text', async () => {
  const name = 'My <b>file</b> <img src=x onerror=alert(1)> & "é" µ';
  await row('Sim ERP').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill(name);
  await page.keyboard.press('Enter');
  await waitName(name);
  await wait(800);
  assert.ok((await names()).includes(name));
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Sim ERP');
  await page.keyboard.press('Enter');
  await waitName(name, false);
});

test('process: drag the file, choose the options, run', async () => {
  await row('Sim ERP').dragTo(page.locator('.process-files'));
  await page.getByText('Files to process: Data [1]').waitFor();
  await page.locator('.run-button').click();
  await page.getByPlaceholder('Search a process').fill('band-pass');
  await page.locator('.process-names button', { hasText: 'Band-pass filter' }).click();
  const option = (name) => page.locator('.option', { hasText: name }).locator('input').first();
  await option('Upper cutoff').fill('abc');
  await page.locator('dialog footer .is-primary').click();
  await page.locator('dialog.is-error', { hasText: /number/i }).waitFor();
  await page.locator('dialog.is-error footer .is-primary').click();
  // The other options are not lost
  assert.equal(await option('Upper cutoff').inputValue(), 'abc');
  await option('Lower cutoff').fill('2');
  await option('Upper cutoff').fill('30');
  await page.locator('dialog footer .is-primary').click();
  await page.locator('.toast').waitFor({ timeout: 60000 });
  await waitName('band(2-30Hz)');
  // The warnings of the process are displayed: this file is short
  await page.locator('dialog.is-warning', { hasText: 'transients' }).waitFor();
  await page.keyboard.press('Escape');
  assert.equal(await dialog().count(), 0);
});

test('delete: the question is still there after a reload of the page', async () => {
  await row('band(2-30Hz)').click();
  await page.keyboard.press('Delete');
  await dialog().getByText(/permanently deleted/).waitFor();
  await page.reload();
  await dialog().getByText(/permanently deleted/).waitFor({ timeout: 10000 });
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await page.locator('.tree-row').first().waitFor({ timeout: 20000 });
  await openRow('Sim');
  await waitName('Sim ERP');
  assert.ok(!(await names()).some((n) => n.includes('band(')));
  // The figures are open again
  assert.equal(await page.locator('.figure').count(), 2);
});

test('question: the answer is sent, even if many commands wait', async () => {
  await row('Sim ERP').click();
  await page.keyboard.press('Control+c');
  await row(/^Sim$/).click();
  await page.keyboard.press('Control+v');
  await waitName('Sim ERP_02');
  await row('Sim ERP_02').click();
  await page.keyboard.press('Delete');
  await dialog().getByText(/permanently deleted/).waitFor();
  // The options of the figures change behind the question
  await page.evaluate(() => {
    for (let i = 0; i < 12; i++) document.querySelectorAll('.figure-buttons button')[1].click();
  });
  await wait(700);
  await dialog().getByRole('button', { name: 'Yes' }).click();
  await waitName('Sim ERP_02', false);
});

test('two pages: the tree of the second one follows the first one', async () => {
  const page2 = await page.context().newPage();
  await page2.goto(address);
  await page2.locator('.tree-row').first().waitFor();
  await row('Sim ERP').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Shared');
  await page.keyboard.press('Enter');
  await page2.waitForTimeout(1500);
  if ((await page2.locator('.tree-row', { hasText: 'Shared' }).count()) === 0) await page2.locator('.tree-row', { hasText: /^Sim$/ }).locator('.tree-arrow').click();
  await page2.locator('.tree-row', { hasText: 'Shared' }).waitFor({ timeout: 5000 });
  await page2.close();
  await page.bringToFront();
  await row('Shared').click();
  await page.keyboard.press('F2');
  await page.locator('.tree-editor').fill('Sim ERP');
  await page.keyboard.press('Enter');
  await waitName('Sim ERP');
});

test('small screen: no horizontal scroll', async () => {
  await page.setViewportSize({ width: 400, height: 800 });
  await wait(400);
  // The elements that are too wide
  const wide = await page.evaluate(() => [...document.querySelectorAll('.window *')].filter((e) => !e.closest('.tree, .tab-content, svg') && e.getBoundingClientRect().right > innerWidth + 1).map((e) => e.className));
  assert.deepEqual(wide, []);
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
  // The folders are read again
  await wait(2000);
});

test('MATLAB stops during the work: message, and new start', { skip: process.platform === 'win32' }, async () => {
  const pids = getMatlab();
  for (const pid of pids) process.kill(pid, 'SIGKILL');
  await page.locator('.banner').waitFor({ timeout: 15000 });
  // The items that do not need MATLAB are still in the menu
  await page.getByRole('menuitem', { name: 'File' }).click();
  await page.locator('.menu-item', { hasText: 'Restart MATLAB' }).waitFor({ timeout: 5000 });
  await page.keyboard.press('Escape');
  // The figures are still visible
  assert.equal(await page.locator('.figure').count(), 2);
  await page.locator('.banner button').click();
  await page.locator('.banner').waitFor({ state: 'detached', timeout: 60000 });
  await page.locator('.tree-row').first().waitFor({ timeout: 60000 });
  if (await dialog().count()) await page.keyboard.press('Escape');
});

test('no error in the browser', () => {
  // Messages of the network when MATLAB was stopped, and of the page without the key
  assert.deepEqual(problems.filter((p) => !/Failed to load resource/.test(p)), []);
});

test('quit', async () => {
  await page.getByRole('menuitem', { name: 'File' }).click();
  await page.locator('.menu-item', { hasText: 'Quit' }).click();
  await new Promise((resolve) => gateway.once('exit', resolve));
  assert.equal(gateway.exitCode, 0);
});
