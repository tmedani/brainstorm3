// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Check lists, sliders, numbers of the menus, controls of the figures, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { after, afterEach, before, test } from 'node:test';
import { openCommand } from './command.js';
import { openPage } from './open_page.js';

let session;
let page;
let ready;
let command;
/** Values displayed by test_controls.m */
const read = async (action, name) => new RegExp(`${name} (.*) END`).exec(await command.matlab(`test_controls('${action}')`))[1].trim();

before(async () => {
  session = await openPage();
  ({ page, ready } = session);
  command = await openCommand(session);
}, { timeout: 150000 });
after(() => session?.close());
afterEach((t) => session.save(`controls_${t.name}`));

test('projectors: a click on the name selects, only a click on the box changes the status', async () => {
  const popup = page.locator('.ui-window').last();
  const open = async () => {
    await command.matlab("test_controls('projectors')");
    await popup.getByText('Component #1').waitFor();
  };
  const category = (n) => popup.getByRole('option', { name: `Category ${n}` });
  const component = (n) => popup.getByRole('option', { name: `Component #${n}` });
  const isChecked = (item) => item.getAttribute('aria-checked');
  await open();
  assert.deepEqual([await isChecked(category(1)), await isChecked(component(1)), await isChecked(component(2))], ['true', 'true', 'false']);
  // Names
  await category(2).locator('.ui-list-text').click();
  await ready();
  await component(2).locator('.ui-list-text').click();
  await component(1).locator('.ui-list-text').click({ position: { x: 1, y: 5 } });
  await ready();
  assert.deepEqual([await isChecked(category(2)), await isChecked(component(1)), await isChecked(component(2))], ['true', 'true', 'false']);
  assert.equal(await category(2).getAttribute('aria-selected'), 'true');
  // Boxes
  await component(2).locator('.ui-list-check').click();
  await ready();
  await component(1).locator('.ui-list-check').click();
  await ready();
  await category(1).locator('.ui-list-check').click();
  await ready();
  assert.deepEqual([await isChecked(category(1)), await isChecked(category(2))], ['false', 'true']);
  await session.save('open_projectors');
  // The components of a category that is not used cannot be changed
  assert.equal(await component(1).locator('xpath=..').getAttribute('class'), 'ui-list is-disabled');
  await popup.getByRole('button', { name: 'Save', exact: true }).click();
  await ready();
  assert.equal(await read('projfile', 'PROJ'), '0:100 1:010');
  // Cancel: the file does not change
  await open();
  await category(1).locator('.ui-list-check').click();
  await ready();
  await popup.getByRole('button', { name: 'Cancel', exact: true }).click();
  await ready();
  assert.equal(await read('projfile', 'PROJ'), '0:100 1:010');
  await command.matlab("bst_memory('UnloadAll', 'Forced')");
});

test('sliders: the direction of the inverted sliders of the dipoles', async () => {
  await command.matlab("test_controls('dipoles')");
  const [inverted, normal] = [page.getByRole('slider', { name: 'ConfVol' }), page.getByRole('slider', { name: 'Goodness' })];
  const click = async (slider, part) => {
    const box = await slider.boundingBox();
    await slider.click({ position: { x: box.width * part, y: box.height / 2 } });
    await ready();
  };
  await click(inverted, 0.1);
  await click(normal, 0.1);
  // Same as in Java: the highest value of an inverted slider is at the left
  assert.ok(Number(await inverted.inputValue()) > 80, `inverted: ${await inverted.inputValue()}`);
  assert.ok(Number(await normal.inputValue()) < 20, `normal: ${await normal.inputValue()}`);
  const first = Number(await inverted.inputValue());
  await inverted.focus();
  await page.keyboard.press('ArrowRight');
  await ready();
  assert.equal(Number(await inverted.inputValue()), first - 1, 'the arrow moves the slider to the right');
  const values = `${first - 1} ${await normal.inputValue()}`;
  await session.save('open_sliders');
  assert.equal(await read('sliders', 'SLIDERS'), values);
  await command.matlab("gui_hide('Dipoles')");
});

test('colormap: the contrast can go back to its first value, and a wrong value is refused', async () => {
  await page.locator('.menubar-button', { hasText: 'Colormaps' }).click();
  await page.locator('.menu-item', { hasText: 'Anatomy' }).first().hover();
  const contrast = page.locator('.menu-spinner', { hasText: 'Contrast' }).locator('input');
  await contrast.waitFor();
  const first = await contrast.inputValue();
  await contrast.fill('20');
  await ready();
  await contrast.fill(first);
  await ready();
  await contrast.fill('250');
  await contrast.blur();
  await ready();
  assert.equal(await contrast.inputValue(), first, 'the last accepted value comes back');
  await page.keyboard.press('Escape');
  await page.keyboard.press('Escape');
  assert.equal(await read('contrast', 'CONTRAST'), first);
});

test('figure: check box and text', async () => {
  await command.matlab("test_controls('figure')");
  const figure = session.figure('Test controls');
  const box = figure.getByRole('checkbox', { name: 'Test option' });
  for (const [expected, n] of [[true, 1], [false, 2], [true, 3]]) {
    await box.click();
    await ready();
    assert.equal(await box.isChecked(), expected);
    assert.equal(await read('values', 'FIGURE'), `${Number(expected)} 1 ${n} 0`);
  }
  // The key Enter, then another control: only one action
  const text = figure.getByRole('textbox', { name: 'Test text' });
  await text.fill('25');
  await page.keyboard.press('Enter');
  await ready();
  await text.blur();
  await ready();
  assert.equal(await text.inputValue(), '25');
  assert.equal(await read('values', 'FIGURE'), '1 25 3 1');
  // Enter two times before MATLAB answers: the old text does not come back
  await text.fill('30');
  await page.keyboard.press('Enter');
  await page.waitForTimeout(200);
  assert.equal(await text.inputValue(), '30');
  await page.keyboard.press('Enter');
  await ready();
  // Two different texts: the answer to the first one does not replace the second one
  await text.fill('40');
  await page.keyboard.press('Enter');
  await page.waitForTimeout(200);
  await text.fill('50');
  await page.keyboard.press('Enter');
  for (let i = 0; i < 12; i++) {
    assert.equal(await text.inputValue(), '50');
    await page.waitForTimeout(150);
  }
  await ready();
  assert.equal(await read('values', 'FIGURE'), '1 50 3 5');
  await command.matlab("close(findobj(0, 'Name', 'Test controls'))");
});

test('filter of the files: the menus of the events work after the key Enter', async () => {
  const times = /EVENTS (.*)/.exec(await command.matlab("test_lists('events')"))[1].trim().split(' ');
  const getTime = async () => /TIME (\S+)/.exec(await command.matlab("test_lists('time')"))[1];
  await page.locator('.tools').getByRole('tab', { name: 'Record' }).click();
  await ready();
  const occurrences = page.locator('.tools [role="listbox"]').nth(1);
  await page.locator('.tools [role="listbox"]').first().locator('[role="option"]', { hasText: 'Test event' }).click();
  await ready();
  await occurrences.locator('[role="option"]').first().click();
  await ready();
  const filter = page.getByPlaceholder('Filter files (names)');
  for (const text of ['abc', '']) {
    await filter.fill(text);
    await page.keyboard.press('Enter');
    await ready();
  }
  await page.locator('.figure-title').first().click();
  await ready();
  await page.locator('.tools .ui-menu', { hasText: 'Events' }).click();
  await page.locator('.menu-item', { hasText: 'Jump to next event' }).first().click();
  await ready();
  assert.equal(await getTime(), times[1]);
  await command.matlab("bst_memory('UnloadAll', 'Forced')");
});

test('digitizer: both panels can be created', async () => {
  assert.equal(await read('digitize', 'DIGITIZE'), 'Digitize Digitize');
});

test('no error in the page', () => assert.deepEqual(session.problems, []));
