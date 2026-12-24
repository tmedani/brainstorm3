// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// First start of a new user: no database folder yet. BST_TEST_HOME is not used: see web/README.md
import assert from 'node:assert/strict';
import { existsSync, mkdtempSync, readdirSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { test } from 'node:test';

test('first start: cancel, start again, create the database folder', { timeout: 240000 }, async () => {
  const home = mkdtempSync(path.join(tmpdir(), 'bst-first-'));
  process.env.BST_TEST_HOME = home;
  const { openPage } = await import('./open_page.js');
  const session = await openPage({ isLocal: false });
  try {
    const { page } = session;
    await page.goto(session.address);
    const readMessage = async () => {
      await page.locator('dialog[open]', { hasText: 'It is the first time you run Brainstorm' }).getByRole('button', { name: 'OK' }).click({ timeout: 90000 });
    };
    const select = page.getByRole('button', { name: 'Select this folder' });
    await readMessage();
    await select.waitFor();
    await page.getByRole('button', { name: 'Cancel' }).click();
    await page.getByText('No database folder was selected').first().waitFor();
    await page.getByRole('button', { name: 'Start again' }).click();
    await readMessage();
    await select.waitFor();
    assert.equal(await page.getByRole('textbox', { name: 'Folder', exact: true }).inputValue(), home);
    await page.getByRole('button', { name: 'New folder' }).click();
    await page.getByLabel('Name of the new folder').fill('brainstorm_db');
    await page.getByRole('button', { name: 'Create' }).click();
    await page.waitForFunction((end) => document.querySelector('.file-address input').value.endsWith(end), 'brainstorm_db');
    if (process.env.BST_TEST_PICTURE) await page.screenshot({ path: process.env.BST_TEST_PICTURE });
    await select.click();
    await page.getByRole('menuitem', { name: 'File', exact: true }).waitFor({ timeout: 60000 });
    assert.deepEqual(readdirSync(path.join(home, 'brainstorm_db')), []);
    assert.deepEqual(session.problems, []);
  } finally {
    await session.close();
  }
  // The folder is known at the next start
  await new Promise((resolve) => session.gateway.exitCode !== null ? resolve() : session.gateway.once('exit', resolve));
  // On Windows, the gateway is stopped immediately: MATLAB finds it after one minute, then saves the database
  const file = path.join(home, '.brainstorm', 'brainstorm.mat');
  for (let i = 0; i < 120 && !existsSync(file); i++) await new Promise((resolve) => setTimeout(resolve, 1000));
  assert.ok(existsSync(file));
});
