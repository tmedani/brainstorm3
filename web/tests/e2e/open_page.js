// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Starts the gateway, the real MATLAB and a real browser
import { spawn } from 'node:child_process';
import { createRequire } from 'node:module';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const playwright = createRequire(import.meta.url)('playwright');
const webDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');

/**
 * Environment variables: BST_TEST_MATLAB (program), BST_TEST_HOME (folder made by create_test_database.m),
 * BST_TEST_ENGINE: chromium (Chrome, Edge), firefox, or webkit (Safari), BST_TEST_BROWSER (other program)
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
    args: engine === 'chromium' ? ['--use-angle=gl-egl', '--ignore-gpu-blocklist'] : [],
  });
  console.log(`Browser: ${engine} ${browser.version()}`);
  const page = await (await browser.newContext({ viewport: { width: 1400, height: 900 } })).newPage();
  const problems = [];
  page.on('pageerror', (err) => problems.push(err.stack));
  page.on('console', (message) => message.type() === 'error' && problems.push(message.text()));
  return {
    gateway, address, browser, page, problems,
    async close() {
      await browser.close();
      gateway.kill('SIGTERM');
    },
  };
}
