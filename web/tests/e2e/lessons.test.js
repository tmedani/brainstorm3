// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the lessons of web/DEVELOP.md. Do not run this file directly: web/tests/lessons.js runs it in a copy of Brainstorm that contains the code of the lessons
import assert from 'node:assert/strict';
import { after, afterEach, before, test } from 'node:test';
import { findHidden } from './layout.js';
import { openPage } from './open_page.js';

let session;
let page;
let ready;
const tab = () => page.locator('.tools').first();
const control = (name) => tab().getByLabel(name, { exact: true });
const signals = () => page.locator('.figure').first();
const time = () => page.getByTitle(/^Current time/);
const list = () => tab().locator('.ui-list');
const waitText = (text) => tab().getByText(text, { exact: true }).waitFor({ timeout: 20000 });
const openTab = async (name) => {
  await tab().getByRole('tab', { name, exact: true }).click();
  await ready();
};
const setTime = async (value) => {
  await time().fill(String(value));
  await time().press('Enter');
  await ready();
};
const nFigures = () => page.locator('.figure').count();

before(async () => {
  session = await openPage();
  ({ page, ready } = session);
  page.setDefaultTimeout(15000);
  await page.goto(session.address);
  await page.locator('.tree-row').first().waitFor({ timeout: 100000 });
  await page.getByTitle('Functional data (sorted by subjects)').click();
  // "Subject01" is also in the first view
  await session.waitName('(subjects)');
  await ready();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  await session.row('Sim ERP').dblclick();
  await signals().waitFor({ timeout: 60000 });
  await ready();
}, { timeout: 200000 });
after(() => session?.close());
afterEach((t) => session.save(t.name));

test('lesson 1: button in the tab Filter', async () => {
  await openTab('Filter');
  await control('Low-pass:').check();
  await ready();
  await tab().getByRole('button', { name: 'Reset' }).click();
  await ready();
  assert.equal(await control('Low-pass:').isChecked(), false);
});

test('lesson 2: controls of the new tab', async () => {
  await page.getByTitle('Add or remove panels').first().click();
  await page.locator('.menu-item', { hasText: 'Add: Example' }).click();
  await tab().getByRole('tab', { name: 'Example', selected: true }).waitFor();
  await ready();
  assert.deepEqual(await page.evaluate(findHidden, '.tools'), []);
  // Text: Enter, and click on another control
  await control('Title').fill('My plot');
  await control('Title').press('Enter');
  await waitText('Last action: Title "My plot"');
  // Number out of the limits
  await control('Gain').fill('500');
  await control('Gain').press('Enter');
  await waitText('Last action: Gain');
  assert.equal(Number(await control('Gain').inputValue()), 100);
  await control('Gain').fill('1');
  await control('Gain').press('Enter');
  await ready();
  await control('Color').selectOption('Blue');
  await waitText('Last action: Color');
  await control('Absolute values').check();
  await waitText('Last action: Absolute values');
  await control('Average').check();
  await waitText('Last action: Average');
  assert.equal(await control('All the channels').isChecked(), false);
  await control('Width').fill('3');
  await waitText('Last action: Width');
  await waitText('3');
});

test('lesson 2: list, menu of the list, window, figure', async () => {
  const before = await session.picture(signals());
  await list().getByText('F4', { exact: true }).click();
  await waitText('Last action: 1 channels');
  await ready();
  assert.notEqual(await session.picture(signals()), before, 'the channel is selected in the figure');
  await list().getByText('F4', { exact: true }).click({ button: 'right' });
  await page.locator('.menu-item', { hasText: 'Select' }).hover();
  await page.locator('.menu-item', { hasText: 'All' }).click();
  await waitText(`Last action: ${await list().locator('li').count()} channels`);
  // Window: cancel, and then OK
  for (const name of ['Cancel', 'OK']) {
    await tab().getByRole('button', { name: 'Options of the plot' }).click();
    const box = page.locator('.ui-window');
    await box.getByLabel('Display the grid').check();
    await box.getByRole('button', { name }).click();
    await box.waitFor({ state: 'detached' });
    await ready();
    assert.equal(await tab().getByText('Last action: Options: grid=1').count(), name === 'OK' ? 1 : 0, name);
  }
  // Figure
  const n = await nFigures();
  await tab().getByRole('button', { name: 'Plot the selected channels' }).click();
  await session.figure('My plot').waitFor({ timeout: 20000 });
  await ready();
  assert.equal(await nFigures(), n + 1);
  // After the first key, the figure that has the keyboard has a border: same border in all the pictures
  for (let i = 0; i < 2; i++) await session.figure('My plot').locator('.figure-content').press('g');
  await ready();
  const withGrid = await session.picture(session.figure('My plot'));
  await session.figure('My plot').locator('.figure-content').press('g');
  await ready();
  const withoutGrid = await session.picture(session.figure('My plot'));
  assert.notEqual(withoutGrid, withGrid, 'key G');
  await session.figure('My plot').locator('.figure-content').click({ button: 'right', position: { x: 200, y: 100 } });
  const item = page.locator('.menu-item', { hasText: 'Grid' });
  assert.match(await item.textContent(), /G$/);
  await item.click();
  await ready();
  await session.same(withGrid, await session.picture(session.figure('My plot')), 'menu Grid');
});

test('lesson 3: links with the figures', async () => {
  await setTime(10);
  await waitText('Current time: 10.0 ms');
  // A click in the new figure changes the time in all the figures
  await session.figure('My plot').locator('.figure-content').click({ position: { x: 200, y: 100 } });
  await ready();
  assert.notEqual(Number(await time().inputValue()), 10);
  await waitText(`Current time: ${Number(await time().inputValue()).toFixed(1)} ms`);
  // The list follows the current figure
  await tab().getByTitle('Display the current time').click();
  await ready();
  assert.equal(await tab().getByText(/^Current time/).count(), 0);
  await tab().getByTitle('Display the current time').click();
});

test('lesson 4: menu of the explorer', async () => {
  await session.runItem(session.row('Sim ERP'), 'Duration');
  const box = page.locator('dialog[open]');
  await box.waitFor();
  assert.match(await box.textContent(), /This file contains [\d.]+ seconds/);
  await box.getByRole('button', { name: 'OK' }).click();
  await ready();
});

test('lesson 5: menu and key of a figure', async () => {
  await setTime(0);
  await signals().locator('.figure-content').click({ button: 'right', position: { x: 300, y: 100 } });
  const item = page.locator('.menu-item', { hasText: 'Go to the maximum' });
  assert.match(await item.textContent(), /M$/);
  await item.click();
  await ready();
  const maximum = await time().inputValue();
  assert.notEqual(Number(maximum), 0);
  await setTime(0);
  await signals().locator('.figure-content').press('m');
  await ready();
  assert.equal(await time().inputValue(), maximum);
});

test('lesson 6: menu bar and icon', async () => {
  await page.getByRole('menuitem', { name: 'Help', exact: true }).click();
  const item = page.locator('.menu-item', { hasText: 'Example tab' });
  await item.waitFor();
  assert.match(await item.locator('img').getAttribute('src'), /iconExample/);
  await openTabFrom(item);
  await page.getByTitle('Window layout options').click();
  await page.locator('.menu-item', { hasText: 'Full screen' }).click();
  await page.waitForFunction(() => document.fullscreenElement !== null);
  await page.evaluate(() => document.exitFullscreen());
});
async function openTabFrom(item) {
  await item.click();
  await ready();
  await tab().getByRole('tab', { name: 'Example', selected: true }).waitFor();
}

test('lesson 7: command and element of the page', async () => {
  const files = page.locator('.menubar-files');
  assert.equal(await files.textContent(), '1 in memory');
  assert.match(await files.getAttribute('title'), /data_.*\.mat/);
});

test('lesson 8: new type of control', async () => {
  await tab().getByTitle('Another color').fill('#ff0000');
  await waitText('Last action: Color 1.0 0.0 0.0');
  assert.equal(await tab().getByTitle('Another color').inputValue(), '#ff0000');
});

test('lesson 9: process with options', async () => {
  await session.row('Sim ERP').dragTo(page.locator('.process-panel .ui-files:visible').first());
  await page.locator('.process-panel', { hasText: 'Data [1]' }).waitFor();
  await page.getByTitle('Start').click();
  // This file is open in a figure
  await page.locator('dialog[open]').getByRole('button', { name: 'Yes' }).click();
  const box = page.locator('.ui-window').last();
  await box.getByTitle('Add process').click();
  for (const name of ['Pre-process', 'Example: gain and offset']) await page.locator('.menu-item', { hasText: name }).first().click();
  await ready();
  // The field is enabled with the check box
  const limit = box.locator('input[type=text]').nth(1);
  assert.equal(await limit.isEnabled(), false);
  await box.getByLabel('Limit the values').check();
  await ready();
  assert.equal(await limit.isEnabled(), true);
  assert.deepEqual(await page.evaluate(findHidden, '.ui-window'), []);
  await box.getByRole('button', { name: 'Run' }).click();
  await session.waitName('| example');
  await ready();
});

test('no error in the browser', () => assert.deepEqual(session.problems, []));
