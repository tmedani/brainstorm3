// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { fileURLToPath } from 'node:url';

/** Runs MATLAB code in the tab "Command" of the page, and reads the messages. Session: see open_page.js */
export async function openCommand({ page, ready, address }) {
  const box = page.locator('.tools textarea');
  const execute = async (code) => {
    // Brainstorm selects another tab when it opens a figure
    if (!(await box.count())) await page.locator('.tools').getByRole('tab', { name: 'Command' }).click();
    await box.fill(code);
    await page.getByRole('button', { name: 'Execute' }).click();
  };
  const messages = () => page.evaluate(() => document.querySelector('.output pre')?.textContent ?? '');
  const clear = () => page.locator('.output').getByRole('button', { name: 'Clear' }).click();
  let n = 0;
  await page.goto(address);
  await page.locator('.tree-row').first().waitFor({ timeout: 100000 });
  await ready();
  await page.getByTitle('Add or remove panels').first().click();
  await page.locator('.menu-item', { hasText: 'Add: Command' }).click();
  await box.waitFor();
  await page.getByTitle('Messages of MATLAB').click();
  await page.locator('.output').waitFor();
  const command = {
    execute, messages, clear,
    /** Runs the code, waits for the end, returns the messages */
    async matlab(code) {
      const mark = `<${++n}>`;
      await clear();
      await execute(`${code}; disp('${mark}')`);
      const text = await page.waitForFunction((m) => {
        const t = document.querySelector('.output pre').textContent;
        return t.includes(m) || t.includes('Error executing command') ? t : null;
      }, mark, { timeout: 60000 }).then((h) => h.jsonValue());
      if (!text.includes(mark)) {
        // As in the desktop version, the progress bar stays after an error
        await execute("bst_progress('stop')");
        await ready();
        throw new Error(text);
      }
      await ready();
      return text;
    },
  };
  await command.matlab(`addpath('${fileURLToPath(new URL('../matlab', import.meta.url)).replaceAll("'", "''")}')`);
  return command;
}
