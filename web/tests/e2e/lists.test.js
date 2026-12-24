// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Lists, tables, files and colors of a surface, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { after, afterEach, before, test } from 'node:test';
import { openCommand } from './command.js';
import { openPage } from './open_page.js';

let session;
let page;
let ready;
let command;
const popup = () => page.locator('.ui-window').last();

before(async () => {
  session = await openPage();
  ({ page, ready } = session);
  command = await openCommand(session);
}, { timeout: 150000 });
after(() => session?.close());
afterEach((t) => session.save(`lists_${t.name}`));

test('events: the keys of the list go to the previous and to the next event', async () => {
  const times = /EVENTS (.*)/.exec(await command.matlab("test_lists('events')"))[1].trim().split(' ');
  const getTime = async () => /TIME (\S+)/.exec(await command.matlab("test_lists('time')"))[1];
  const openRecord = async () => {
    await page.locator('.tools').getByRole('tab', { name: 'Record' }).click();
    await ready();
  };
  await openRecord();
  const types = page.locator('.tools [role="listbox"]').nth(0);
  const occurrences = page.locator('.tools [role="listbox"]').nth(1);
  await types.locator('[role="option"]', { hasText: 'Test event' }).click();
  await ready();
  assert.equal(await occurrences.locator('[role="option"]').count(), 4);
  await occurrences.locator('[role="option"]').first().click();
  await ready();
  assert.equal(await getTime(), times[0]);
  for (const [list, key, expected] of [[occurrences, 'ArrowDown', 1], [occurrences, 'ArrowDown', 2], [occurrences, 'ArrowUp', 1], [occurrences, 'PageUp', 2], [occurrences, 'PageDown', 1], [types, 'PageUp', 2], [types, 'ArrowRight', 3], [types, 'PageDown', 2]]) {
    await openRecord();
    await list.focus();
    await page.keyboard.press(key);
    await ready();
    assert.equal(await occurrences.locator('[role="option"]').nth(expected).getAttribute('aria-selected'), 'true', `${key}: selected event`);
    assert.equal(await occurrences.locator('[aria-selected="true"]').count(), 1);
    assert.equal(await getTime(), times[expected], `${key}: time of the event`);
  }
  await command.matlab("bst_memory('UnloadAll', 'Forced')");
});

test('surface: values, then RGB colors, then values again', async () => {
  await command.matlab("test_lists('surface')");
  const figure = page.locator('.figure').first();
  const draw = async (action) => {
    await command.matlab(`test_lists('${action}')`);
    return session.picture(figure);
  };
  const [rgb, values] = [await draw('rgb'), await draw('values')];
  assert.ok(rgb !== values, 'the colors did not change: RGB to values');
  await session.same(await draw('rgb'), rgb, 'values to RGB');
  await session.same(await draw('values'), values, 'RGB to values');
  await command.matlab("bst_memory('UnloadAll', 'Forced')");
});

test('folder for new files: a new name can be written', async () => {
  await command.clear();
  await command.execute("test_lists('condition')");
  await popup().getByText('Select a condition to save the new file').waitFor();
  await popup().locator('input[type="text"]').fill('New folder');
  await popup().getByRole('button', { name: 'OK' }).click();
  await page.waitForFunction(() => /CONDITION .*/.test(document.querySelector('.output pre').textContent), null, { timeout: 20000 });
  assert.match(await command.messages(), /CONDITION New.folder/);
  await ready();
});

test('long table: keys, titles, and a value that is not validated is kept when its row leaves the page', async () => {
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  await session.runItem(session.row('10-10 (65)'), 'Edit channel file');
  const table = page.locator('.ui-table').first();
  await table.waitFor({ timeout: 20000 });
  const cell = table.locator('[data-row="1"][data-column="1"]');
  // Long table: the keys keep the selected row in the visible part, and the titles of the columns stay
  await cell.click();
  await page.keyboard.press('End');
  await ready();
  const isInside = (selector) => table.evaluate((e, s) => {
    const [part, box] = [e.querySelector(s).getBoundingClientRect(), e.closest('.ui-window-content').getBoundingClientRect()];
    return part.top >= box.top && part.bottom <= box.bottom;
  }, selector);
  assert.ok(await isInside('[data-row="64"]'), 'last row');
  assert.ok(await isInside('.ui-table-header'), 'titles of the columns');
  assert.ok(await table.locator('.ui-table-row').count() < 65, 'only the visible rows are in the page');
  await page.keyboard.press('Home');
  await ready();
  await cell.dblclick();
  await table.locator('input[type="text"]').fill('Test1');
  await table.evaluate((e) => (e.scrollTop = e.scrollHeight));
  await table.locator('[data-row="64"]').first().waitFor();
  await ready();
  await table.evaluate((e) => (e.scrollTop = 0));
  await cell.waitFor();
  assert.equal((await cell.textContent()).trim(), 'Test1');
  // MATLAB received the value: Brainstorm asks if the file must be saved
  await popup().getByRole('button', { name: 'Close', exact: true }).click();
  await page.locator('dialog[open]').getByText('Save modifications to channel file').waitFor();
  await page.locator('dialog[open]').getByRole('button', { name: 'No', exact: true }).click();
  await table.waitFor({ state: 'detached' });
});

test('files: a folder opens with the key Enter', async () => {
  await command.execute("java_getfile('open', 'Folder', bst_get('BrainstormHomeDir'), 'single', 'dirs', {{''}, 'Folder', 'X'}, 1)");
  const address = page.getByRole('textbox', { name: 'Folder', exact: true });
  await address.waitFor();
  const isRead = () => page.waitForFunction(() => ![...document.querySelectorAll('.file-list')].some((e) => e.ariaBusy === 'true'));
  await isRead();
  const first = await address.inputValue();
  const folder = page.locator('.file-list [role="option"]').first();
  const name = await folder.textContent();
  await folder.focus();
  await page.keyboard.press('Enter');
  await page.waitForFunction((old) => document.querySelector('.file-address input').value !== old, first);
  await isRead();
  const next = await address.inputValue();
  assert.ok(next.startsWith(first) && next.endsWith(name), next);
  await page.getByRole('button', { name: 'Cancel' }).click();
});

test('no error in the page', () => assert.deepEqual(session.problems, []));
