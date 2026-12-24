// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Everything can be seen and used: tabs, windows, menus, at several sizes of the page, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { after, afterEach, before, test } from 'node:test';
import { openCommand } from './command.js';
import { findHidden, SIZES } from './layout.js';
import { openPage } from './open_page.js';

const WINDOW = '.ui-window, dialog[open]';
let session;
let page;
let row;
let ready;
let command;

before(async () => {
  session = await openPage();
  ({ page, row, ready } = session);
  command = await openCommand(session);
}, { timeout: 150000 });
after(() => session?.close());
afterEach(async (t) => {
  await session.save(`layout_${t.name}`);
  await page.setViewportSize({ width: 1400, height: 900 });
});

/** Nothing hidden, at all the sizes */
async function check(selector, label, sizes = SIZES) {
  const found = [];
  for (const [width, height] of sizes) {
    await page.setViewportSize({ width, height });
    await session.wait(250);
    if (!(await page.locator(WINDOW).count())) await ready();
    for (const text of await page.evaluate(findHidden, selector)) found.push(`${label}, ${width}x${height}: ${text}`);
  }
  await page.setViewportSize({ width: 1400, height: 900 });
  assert.deepEqual(found, []);
}
const openTab = async (name) => {
  await page.locator('.tools').getByRole('tab', { name, exact: true }).click();
  await ready();
};
const closeWindows = async () => {
  for (let i = 0; i < 6 && (await page.locator(WINDOW).count()); i++) {
    const last = page.locator(WINDOW).last();
    await last.getByRole('button', { name: /^(Cancel|Close|No)$/ }).last().click({ timeout: 2000 }).catch(() => page.keyboard.press('Escape'));
    await session.wait(300);
  }
  await ready();
};
/** Menus: inside the page, texts not cut. Returns the number of items */
async function checkMenus(label, level = 0) {
  await page.waitForFunction((n) => document.querySelectorAll('.menu').length > n && !document.querySelectorAll('.menu')[n].querySelector('.spinner'), level);
  await session.wait(60);
  assert.deepEqual(await page.evaluate(() => [...document.querySelectorAll('.menu')].flatMap((menu) => {
    const r = menu.getBoundingClientRect();
    const isInside = r.left >= -1 && r.top >= -1 && r.right <= innerWidth + 1 && r.bottom <= innerHeight + 1;
    return [...(isInside ? [] : ['outside of the page']), ...[...menu.querySelectorAll('.menu-item')].filter((e) => e.scrollWidth > e.clientWidth + 2).map((e) => `cut: ${e.innerText}`)];
  })), [], label);
  const menu = page.locator('.menu').nth(level);
  let nItems = await menu.locator('.menu-item').count();
  for (const item of await menu.locator('.menu-item[aria-haspopup]:not([aria-disabled])').all()) {
    await item.scrollIntoViewIfNeeded();
    await item.hover();
    nItems += await checkMenus(`${label} > ${(await item.innerText()).trim()}`, level + 1);
  }
  return nItems;
}
const closeMenus = async () => {
  for (let i = 0; i < 6 && (await page.locator('.menu').count()); i++) await page.keyboard.press('Escape');
};

test('surface tab: all the surfaces of a figure can be selected', { timeout: 100000 }, async () => {
  await command.matlab("test_figure('open', 'surface'); h = bst_figures('GetCurrentFigure', '3D'); s = bst_get('Subject', 0); for i = find(cellfun(@isempty, strfind({s.Surface.Comment}, '320553V'))), panel_surface('AddSurface', h, s.Surface(i).FileName); end; panel_surface('UpdatePanel'); fprintf('N %d', length(getappdata(h, 'Surface')))");
  const n = Number(/N (\d+)/.exec(await command.messages())[1]);
  await openTab('Surface');
  await check('.tools', 'Surface');
  const buttons = page.locator('.tools .ui-toolbar button[aria-pressed]');
  assert.ok(n > 5 && (await buttons.count()) >= n, `${await buttons.count()} buttons for ${n} surfaces`);
  await page.setViewportSize({ width: 1024, height: 640 });
  for (const i of [n - 1, 0]) {
    await buttons.nth(i).click();
    await ready();
    assert.equal(await buttons.nth(i).getAttribute('aria-pressed'), 'true');
  }
});

test('tabs: all the buttons and fields can be reached', { timeout: 200000 }, async () => {
  await command.matlab("test_figure('open', 'timefreq'); test_figure('open', 'sources')");
  await page.getByTitle('Add or remove panels').first().click();
  const names = (await page.locator('.menu-item').allInnerTexts()).map((t) => /^Add: (.*)/.exec(t.trim())?.[1]).filter(Boolean);
  await closeMenus();
  for (const name of names) {
    await page.getByTitle('Add or remove panels').first().click();
    await page.locator('.menu-item', { hasText: `Add: ${name}` }).click();
    await ready();
  }
  for (const name of await page.locator('.tools').getByRole('tab').allInnerTexts()) {
    await openTab(name.trim());
    await check('.tools, .menubar, .explorer, .process-panel', name.trim());
  }
  for (const name of names) {
    await page.getByTitle('Add or remove panels').first().click();
    await page.locator('.menu-item', { hasText: `Close: ${name}` }).click();
    await ready();
  }
});

test('windows: all the buttons and fields can be reached', { timeout: 300000 }, async () => {
  const names = (process.env.BST_TEST_WINDOWS ?? /LIST (.*)/.exec(await command.matlab("test_window('list')"))[1]).split(',');
  const found = [];
  for (const name of names) {
    await command.clear();
    // The command waits until the window is closed
    await command.execute(`test_window('${name}')`);
    await page.locator(WINDOW).last().waitFor({ timeout: 30000 }).catch(() => {});
    if (await page.locator(WINDOW).count()) await check(WINDOW, name, SIZES.slice(1)).catch((e) => found.push(...(e.actual ?? [e.message])));
    else found.push(`${name}: no window. ${await command.messages()}`);
    await closeWindows();
    if (/Error executing/.test(await command.messages())) await command.matlab("bst_progress('stop')");
    await page.getByTitle('Close all figures and clear memory').click();
    await ready();
  }
  assert.deepEqual(found, []);
});

test('menus: inside the page, nothing cut', { timeout: 200000 }, async () => {
  await page.setViewportSize({ width: 1024, height: 640 });
  let nItems = 0;
  for (const name of ['File', 'Colormaps', 'Update', 'Help']) {
    await page.getByRole('menuitem', { name, exact: true }).click();
    nItems += await checkMenus(name);
    await closeMenus();
  }
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  for (const name of ['Subject01', 'Sim', 'Sim ERP']) {
    await row(name).click({ button: 'right' });
    nItems += await checkMenus(name);
    await closeMenus();
  }
  assert.ok(nItems > 150, `${nItems} items`);
});

test('menus of the figures', { timeout: 200000 }, async () => {
  for (const name of ['butterfly', 'sources', 'mriviewer', 'topo2d', 'timefreq', 'connectimage']) {
    await command.matlab(`test_figure('open', '${name}')`);
    await page.setViewportSize({ width: 1024, height: 640 });
    await ready();
    await page.locator('.figure').last().locator('.figure-content').click({ button: 'right', position: { x: 120, y: 100 } });
    assert.ok((await checkMenus(name)) > 5);
    await closeMenus();
    await page.setViewportSize({ width: 1400, height: 900 });
    await ready();
  }
});

test('explorer: move a file with the mouse', { timeout: 60000 }, async () => {
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  await session.runItem(row('Subject01'), 'New folder');
  await page.locator('dialog[open] input').fill('Target');
  await page.locator('dialog[open]').getByRole('button', { name: 'OK' }).click();
  await row('Target').waitFor();
  await ready();
  const nInside = () => command.matlab("s = bst_get('StudyWithCondition', 'Subject01/Target'); fprintf('N %d', length(s.Data))").then((t) => Number(/N (\d+)/.exec(t)[1]));
  const name = (await page.locator('.tree-row[aria-level="4"]').allInnerTexts()).map((t) => t.trim()).filter((t) => /Moyenne|ERP \(|copy/.test(t))[0] ?? 'Sim ERP';
  await row(name).dragTo(row('Target'));
  await ready();
  assert.equal(await nInside(), 1);
  await session.openRow('Target');
  await row(name).waitFor();
  // Back to the first folder, for the other tests
  const files = page.locator('.tree-row', { hasText: name });
  const inTarget = await files.evaluateAll((rows, folder) => rows.findIndex((r) => {
    let e = r.previousElementSibling;
    while (e && Number(e.ariaLevel) >= Number(r.ariaLevel)) e = e.previousElementSibling;
    return e?.textContent.includes(folder);
  }), 'Target');
  await files.nth(inTarget).dragTo(row('Sim'));
  await ready();
  assert.equal(await nInside(), 0);
  assert.equal(await page.locator('.is-target').count(), 0);
});

test('display window: quality, edges, test of the graphics card', { timeout: 60000 }, async () => {
  await command.matlab("test_figure('open', 'surface')");
  const width = () => page.locator('.figure canvas').first().evaluate((c) => c.width);
  const normal = await width();
  await page.getByRole('menuitem', { name: 'Help', exact: true }).click();
  await page.locator('.menu-item', { hasText: 'Display and 3D graphics' }).click();
  const box = page.locator('.is-display');
  await check('.is-display', 'Display');
  await box.getByRole('button', { name: 'Test' }).click();
  await box.getByText(/Correct picture, \d+ images per second/).waitFor({ timeout: 20000 });
  await box.getByLabel('Sharp').check();
  await box.getByLabel('Smooth edges').uncheck();
  await session.wait(300);
  assert.deepEqual(await page.evaluate(() => JSON.parse(localStorage['brainstorm-display'])), { quality: 2, isSmooth: false, isLowPower: false });
  assert.ok((await width()) >= normal);
  await box.getByLabel('Normal').check();
  await box.getByLabel('Smooth edges').check();
  await box.locator('footer').getByRole('button', { name: 'Close' }).click();
  assert.equal(await box.count(), 0);
});

test('messages of MATLAB: a command, a warning, an error', { timeout: 60000 }, async () => {
  const text = await command.matlab("x = 2 + 3, warning('Text of the warning')");
  assert.match(text, /x =\s+5/);
  assert.match(text, /Warning: Text of the warning/);
  await assert.rejects(command.matlab("error('Text of the error')"), /Text of the error/);
  await page.locator('.output').getByRole('button', { name: 'Close' }).click();
  assert.equal(await page.locator('.output').count(), 0);
  await page.getByTitle('Messages of MATLAB').click();
  await page.locator('.output').waitFor();
});

test('no error in the page', () => assert.deepEqual(session.problems, []));
