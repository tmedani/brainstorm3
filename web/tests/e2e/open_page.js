// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Starts the gateway, the real MATLAB and a real browser
import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const playwright = createRequire(import.meta.url)('playwright');
const webDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');

/**
 * Environment variables: BST_TEST_MATLAB (program), BST_TEST_HOME (folder made by create_test_database.m),
 * BST_TEST_ARGS (options of Chromium. Drawing without graphics card: --use-angle=swiftshader --enable-unsafe-swiftshader),
 * BST_TEST_PICTURES (folder), BST_TEST_ENGINE: chromium (Chrome, Edge), firefox, or webkit (Safari), BST_TEST_BROWSER (other program)
 */
export async function openPage({ isLocal = true } = {}) {
  const engine = process.env.BST_TEST_ENGINE ?? 'chromium';
  const args = [path.join(webDir, 'gateway', 'src', 'main.js'), '--matlab', process.env.BST_TEST_MATLAB ?? 'matlab', '--home', process.env.BST_TEST_HOME, ...(isLocal ? ['--local'] : []), '--no-open'];
  const gateway = spawn(process.execPath, args, { stdio: ['ignore', 'pipe', 'inherit'] });
  const address = await new Promise((resolve) => {
    let text = '';
    gateway.stdout.on('data', (data) => {
      text += data;
      const match = /http:\S+/.exec(text);
      if (match) resolve(match[0]);
    });
  });
  const browser = await playwright[engine].launch({
    executablePath: process.env.BST_TEST_BROWSER,
    args: engine === 'chromium' ? (process.env.BST_TEST_ARGS ?? '--use-angle=gl-egl --ignore-gpu-blocklist').split(' ') : [],
  });
  console.log(`Browser: ${engine} ${browser.version()}`);
  const page = await (await browser.newContext({ viewport: { width: 1400, height: 900 } })).newPage();
  // Without a screen, WebKit does not always draw, and the default of this function waits for a drawing
  const waitForFunction = page.waitForFunction.bind(page);
  page.waitForFunction = (check, arg, options) => waitForFunction(check, arg, { polling: 100, ...options });
  const problems = [];
  page.on('pageerror', (err) => problems.push(err.stack));
  page.on('console', (message) => message.type() === 'error' && problems.push(message.text()));
  // Commands without answer yet
  let pending = 0;
  page.on('request', (r) => r.url().endsWith('/api/call') && pending++);
  for (const event of ['requestfinished', 'requestfailed']) page.on(event, (r) => r.url().endsWith('/api/call') && pending--);
  const wait = (ms) => page.waitForTimeout(ms);
  const row = (name) => page.locator('.tree-row', { hasText: name }).first();
  return {
    gateway, address, browser, page, problems, wait, row,
    /** Node of the database explorer */
    async openRow(name) {
      if ((await row(name).getAttribute('aria-expanded')) !== 'false') return;
      await row(name).locator('.tree-arrow').click();
      await page.waitForFunction((n) => [...document.querySelectorAll('.tree-row')].some((r) => r.textContent.includes(n) && r.ariaExpanded === 'true'), name);
    },
    waitName: (name, isThere = true) =>
      page.waitForFunction(([n, is]) => [...document.querySelectorAll('.tree-row')].some((r) => r.textContent.includes(n)) === is, [name, isThere], { timeout: 20000 }),
    /** MATLAB finished, and the page displays the result */
    /** MATLAB answered to all the requests */
    async answered() {
      for (let n = 0; n < 3;) {
        await wait(20);
        n = pending > 0 ? 0 : n + 1;
      }
    },
    async ready() {
      for (let n = 0; n < 3;) {
        await wait(120);
        n = pending > 0 || (await page.locator('.menubar-busy, .progress').count()) ? 0 : n + 1;
      }
    },
    figure: (name) => page.locator('.figure', { has: page.locator('.figure-title', { hasText: name }) }).last(),
    /** Picture of the figure. The same picture two times: the drawing is finished */
    async picture(figure) {
      const canvas = figure.locator('.figure-content canvas').first();
      let last = '';
      for (let i = 0; i < 40; i++) {
        await wait(150);
        const next = (await canvas.screenshot()).toString('base64');
        if (next === last) return next;
        last = next;
      }
      throw new Error('The picture never stops changing');
    },
    /** Two pictures must be the same: a graphics card can change the color of some pixels. If not, both are kept in BST_TEST_PICTURES */
    async same(first, second, message) {
      if (first === second) return;
      const part = await page.evaluate(async (pictures) => {
        const [a, b] = await Promise.all(pictures.map(async (data) => {
          const image = new Image();
          image.src = `data:image/png;base64,${data}`;
          await image.decode();
          const ctx = new OffscreenCanvas(image.width, image.height).getContext('2d');
          ctx.drawImage(image, 0, 0);
          return ctx.getImageData(0, 0, image.width, image.height).data;
        }));
        return a.length !== b.length ? 1 : a.reduce((n, v, i) => n + (Math.abs(v - b[i]) > 8), 0) / a.length;
      }, [first, second]);
      const folder = process.env.BST_TEST_PICTURES;
      const name = message.replace(/[^\w]+/g, '_');
      if (part > 0.0005 && folder) [first, second].forEach((data, i) => writeFileSync(path.join(folder, `different_${name}_${i + 1}.png`), Buffer.from(data, 'base64')));
      assert.ok(part <= 0.0005, `${message}: ${(100 * part).toFixed(3)} % of the picture is different`);
    },
    /** Picture of the page after each test, in the folder BST_TEST_PICTURES */
    async save(name) {
      const folder = process.env.BST_TEST_PICTURES;
      if (folder && !page.isClosed()) await page.screenshot({ path: path.join(folder, `${name.replace(/[^\w]+/g, '_').slice(0, 40)}.png`) }).catch(() => {});
    },
    async runItem(target, ...names) {
      await target.click({ button: 'right' });
      for (const name of names.slice(0, -1)) await page.locator('.menu-item', { hasText: name }).first().hover();
      await page.locator('.menu-item', { hasText: names.at(-1) }).first().click();
    },
    async close() {
      await browser.close();
      gateway.kill('SIGTERM');
    },
  };
}
