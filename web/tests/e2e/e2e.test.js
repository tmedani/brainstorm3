// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the page in a real browser, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { createRequire } from 'node:module';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { fileURLToPath } from 'node:url';

const { chromium } = createRequire(import.meta.url)('playwright');
const webDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');
let gateway;
let browser;
let page;
let address;
const problems = [];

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
  const args = [path.join(webDir, 'gateway', 'src', 'main.js'), '--matlab', process.env.BST_TEST_MATLAB ?? 'matlab', '--home', process.env.BST_TEST_HOME, '--local', '--no-open'];
  gateway = spawn(process.execPath, args, { stdio: ['ignore', 'pipe', 'inherit'] });
  address = await new Promise((resolve) => {
    let text = '';
    gateway.stdout.on('data', (data) => {
      text += data;
      const match = /http:\S+/.exec(text);
      if (match) resolve(match[0]);
    });
  });
  browser = await chromium.launch({ executablePath: process.env.BST_TEST_BROWSER, args: ['--use-angle=gl-egl', '--ignore-gpu-blocklist'] });
  page = await (await browser.newContext({ viewport: { width: 1400, height: 900 } })).newPage();
  page.on('pageerror', (err) => problems.push(err.stack));
  page.on('console', (message) => message.type() === 'error' && problems.push(message.text()));
});
after(async () => {
  await browser?.close();
  gateway?.kill('SIGTERM');
});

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

test('MATLAB stops during the work: message, and new start', { skip: process.platform === 'win32' }, async () => {
  const { execFileSync } = await import('node:child_process');
  // All the processes started by the gateway
  const list = execFileSync('ps', ['-A', '-o', 'pid=,ppid='], { encoding: 'utf8' }).trim().split('\n').map((l) => l.trim().split(/\s+/).map(Number));
  const children = (pid) => list.filter(([, parent]) => parent === pid).flatMap(([child]) => [child, ...children(child)]);
  const pids = children(gateway.pid);
  assert.ok(pids.length > 0);
  for (const pid of pids) process.kill(pid, 'SIGKILL');
  await page.locator('.banner').waitFor({ timeout: 15000 });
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
