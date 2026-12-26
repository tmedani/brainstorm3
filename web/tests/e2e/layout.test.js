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
  // The menu comes from MATLAB
  await page.locator('.menu-item', { hasText: 'Add: iEEG' }).waitFor();
  const names = (await page.locator('.menu-item').allInnerTexts()).map((t) => /^Add: (.*)/.exec(t.trim())?.[1]).filter(Boolean);
  await closeMenus();
  for (const name of names) {
    await page.getByTitle('Add or remove panels').first().click();
    await page.locator('.menu-item', { hasText: `Add: ${name}` }).click();
    await ready();
  }
  const found = [];
  const tabs = await page.locator('.tools').getByRole('tab').allInnerTexts();
  assert.ok(tabs.length > 8, tabs.join());
  for (const name of tabs) {
    await openTab(name.trim());
    await check('.tools, .menubar, .explorer, .process-panel', name.trim()).catch((e) => found.push(...e.actual));
    // The messages of MATLAB are open: less place for the tab. A box smaller than its content is drawn over the next one
    found.push(...await page.evaluate((tab) => [...document.querySelectorAll('.tools .ui-group')].flatMap((group) => [...group.querySelectorAll('input, button, select, .ui-river, .ui-scroll')]
      .filter((e) => e.checkVisibility() && !e.parentElement.closest('.ui-scroll') && e.getBoundingClientRect().bottom > group.getBoundingClientRect().bottom + 2)
      .map((e) => `${tab}: ${e.className || e.tagName} below the box "${group.querySelector('legend')?.textContent}"`)), name.trim()));
  }
  for (const name of names) {
    await page.getByTitle('Add or remove panels').first().click();
    await page.locator('.menu-item', { hasText: `Close: ${name}` }).click();
    await ready();
  }
  assert.deepEqual([...new Set(found)], []);
});

test('windows: all the buttons and fields can be reached', { timeout: 300000 }, async () => {
  const names = (process.env.BST_TEST_WINDOWS ?? /LIST (.*)/.exec(await command.matlab("test_window('list')"))[1]).split(',');
  const found = [];
  for (const name of names) {
    await command.clear();
    // The command waits until the window is closed
    await command.execute(`test_window('${name}')`);
    // The first volume grid needs an interpolation: 37 s on a laptop
    await page.locator(WINDOW).last().waitFor({ timeout: 100000 }).catch(() => {});
    if (await page.locator(WINDOW).count()) await check(WINDOW, name, SIZES.slice(1)).catch((e) => found.push(...(e.actual ?? [e.message])));
    else found.push(`${name}: no window. ${await command.messages()}`);
    await closeWindows();
    if (/Error executing/.test(await command.messages())) await command.matlab("bst_progress('stop')");
    await page.getByTitle('Close all figures and clear memory').click();
    await ready();
  }
  assert.deepEqual(found, []);
});

test('windows: the button OK closes the window and gives the values', { timeout: 300000 }, async () => {
  const names = (process.env.BST_TEST_WINDOWS ?? /LIST (.*)/.exec(await command.matlab("test_window('dialogs')"))[1]).split(',');
  assert.ok(process.env.BST_TEST_WINDOWS || names.length === 23, `${names.length} windows`);
  const found = [];
  for (const name of names) {
    await command.clear();
    await command.execute(`test_window('${name}')`);
    const box = page.locator(WINDOW).last();
    if (!(await box.waitFor({ timeout: 100000 }).then(() => true, () => false))) {
      found.push(`${name}: no window. ${(await command.messages()).slice(0, 300)}`);
      if (await page.locator('.progress').count()) await command.matlab("bst_progress('stop')");
      continue;
    }
    if (name === 'search') await box.locator('input[type=text]').first().fill('Sim');
    if (name === 'conditions') await box.getByText('side', { exact: true }).click();
    await ready().catch(() => {});
    await box.getByRole('button', { name: /^(OK|Import|Search|Continue|Run)$/ }).last().click({ timeout: 5000 }).catch((e) => found.push(`${name}: ${e.message.slice(0, 100)}`));
    const text = await page.waitForFunction(() => /RESULT .*|\*\* Error.*/.exec(document.querySelector('.output pre').textContent)?.[0], null, { timeout: 15000 })
      .then((h) => h.jsonValue(), () => 'no answer');
    // The window "ascii" saves its values in the preferences
    if (!(name === 'ascii' ? /^RESULT \[\]/ : /^RESULT (\[?\{|")/).test(text) || (await page.locator(WINDOW).count())) found.push(`${name}: ${text.slice(0, 200)}. Windows: ${(await page.locator(WINDOW).allInnerTexts()).join(' / ').slice(0, 200)}`);
    await closeWindows();
    if (await page.locator('.progress').count()) await command.matlab("bst_progress('stop')");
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

test('explorer: MATLAB never replaces the selection of a newer click', { timeout: 60000 }, async () => {
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await ready();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  const selected = () => page.locator('.tree-row.is-selected').allInnerTexts();
  await page.locator('.tree-row', { hasText: /^Sim$/ }).first().click();
  await ready();
  // Two files of the same type, the first one selected by MATLAB
  await command.matlab("[tmp, iStudy] = bst_get('StudyWithCondition', 'Subject01/Sim'); sTest = bst_get('Study', iStudy); fileA = sTest.Data(1).FileName; fileB = sTest.Data(2).FileName; panel_protocols('SelectNode', [], fileB); fprintf('A=%s|B=%s|', sprintf('%d ', sTest.Data(1).Comment), sprintf('%d ', sTest.Data(2).Comment))");
  // Codes of the characters: on Windows, the messages of MATLAB do not have the accents
  const [a, b] = /A=(.*?)\|B=(.*?)\|/.exec(await command.messages()).slice(1).map((codes) => String.fromCharCode(...codes.trim().split(/\s+/).map(Number)));
  await page.waitForFunction((name) => document.querySelector('.tree-row.is-selected')?.textContent === name, b);
  // MATLAB is working, and selects A at the end. The user selects B during this time
  await command.execute("pause(2); panel_protocols('SelectNode', [], fileA); disp('<selected>')");
  await session.wait(500);
  await page.locator('.tree-row', { hasText: b }).first().click();
  await page.waitForFunction(() => document.querySelector('.output pre').textContent.includes('<selected>'), null, { timeout: 20000 });
  await ready();
  await session.wait(500);
  assert.deepEqual(await selected(), [b], `The user clicked on ${b}, not on ${a}`);
  // Without a new click: the selection of MATLAB is displayed
  await command.matlab("panel_protocols('SelectNode', [], fileA)");
  await page.waitForFunction((name) => document.querySelector('.tree-row.is-selected')?.textContent === name, a);
});

test('figures: moved and sized with the mouse, layouts, saved setups', { timeout: 250000 }, async () => {
  const boxes = () => page.evaluate(() => {
    const desk = document.querySelector('.figures').getBoundingClientRect();
    return [...document.querySelectorAll('.figure')].filter((f) => !f.hidden).map((f) => {
      const r = f.getBoundingClientRect();
      return { h: f.dataset.figure, x: Math.round(r.x - desk.x), y: Math.round(r.y - desk.y), width: Math.round(r.width), height: Math.round(r.height), canvas: f.querySelector('canvas').clientWidth };
    });
  });
  const layout = async (...names) => {
    await page.getByRole('button', { name: 'Window layout options' }).click();
    for (const name of names.slice(0, -1)) await page.locator('.menu-item', { hasText: name }).first().hover();
    if (names.length > 2) await page.locator('.menu').nth(2).waitFor();
    await page.locator('.menu-item', { hasText: names.at(-1) }).last().click();
    // A question: MATLAB waits for the answer
    if (names.at(-1) === 'New setup' || names.includes('Delete setup')) return page.locator(WINDOW).last().waitFor();
    await ready();
    await session.wait(400);
  };
  const drag = async (x, y, dx, dy) => {
    await page.mouse.move(x, y);
    await page.mouse.down();
    await page.mouse.move(x + dx / 2, y + dy / 2, { steps: 3 });
    await page.mouse.move(x + dx, y + dy, { steps: 3 });
    await page.mouse.up();
    await session.wait(400);
    await ready();
  };
  await command.matlab("test_figure('open', 'column'); h = bst_figures('GetAllFigures'); f = getappdata(h(1), 'DataFile'); view_topography(f, 'EEG', '2DSensorCap')");
  const start = await boxes();
  assert.equal(start.length, 2);
  // Move with the title: only this figure
  const title = await page.locator('.figure-title').first().boundingBox();
  await drag(title.x + 60, title.y + 10, 90, 70);
  let now = await boxes();
  assert.deepEqual(now[0], { ...start[0], x: start[0].x + 90, y: start[0].y + 70 });
  assert.deepEqual(now[1], start[1]);
  // Size with the corner: the drawing has the new size
  const f = await page.locator('.figure').first().boundingBox();
  await drag(f.x + 3, f.y + 3, 120, 90);
  now = await boxes();
  assert.deepEqual([now[0].x, now[0].y, now[0].width, now[0].height], [start[0].x + 210, start[0].y + 160, start[0].width - 120, start[0].height - 90]);
  assert.ok(Math.abs(now[0].canvas - (now[0].width - 2)) <= 1, JSON.stringify(now[0]));
  // Another figure: arranged again, as on the desktop
  await command.matlab("view_topography(f, 'EEG', '3DSensorCap')");
  await session.wait(400);
  now = await boxes();
  assert.equal(now.length, 3);
  const isOver = (a, b) => a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
  const noOverlap = (list) => assert.ok(!list.some((a, i) => list.some((b, j) => i < j && isOver(a, b))), JSON.stringify(list));
  noOverlap(now);
  // The other layouts
  await layout('Weighted');
  now = await boxes();
  assert.equal(now.length, 3);
  noOverlap(now);
  // Figure of a script: over the others, that do not move
  const weighted = now;
  await command.matlab("hTest = figure('Name', 'Script'); axes('Parent', hTest)");
  await session.wait(600);
  now = await boxes();
  assert.equal(now.length, 4);
  noOverlap(now.slice(0, 3));
  // Opened by MATLAB while the user moves a figure: the figures are arranged, none is lost
  await layout('Tiled');
  await command.execute("pause(1.5); hTest2 = figure('Name', 'Script 2'); axes('Parent', hTest2); disp('<opened>')");
  const moving = await page.locator('.figure-title').first().boundingBox();
  await page.mouse.move(moving.x + 60, moving.y + 10);
  await page.mouse.down();
  await page.mouse.move(moving.x + 100, moving.y + 60, { steps: 4 });
  assert.notDeepEqual((await boxes())[0].x, 0);
  await page.locator('.figure').nth(4).waitFor({ timeout: 15000 });
  await page.mouse.move(moving.x + 160, moving.y + 90, { steps: 4 });
  await page.mouse.up();
  await ready();
  await session.wait(400);
  now = await boxes();
  assert.equal(now.length, 5);
  noOverlap(now);
  await command.matlab('close(hTest); close(hTest2)');
  await session.wait(400);
  await layout('Weighted');
  assert.equal(weighted.length, (await boxes()).length);
  await layout('Full area');
  assert.equal((await boxes()).length, 1);
  await layout('None');
  now = await boxes();
  assert.equal(new Set(now.map((b) => `${b.x} ${b.y}`)).size, 3, 'three windows');
  await layout('Tiled');
  await layout('None');
  // Setup: the positions, the sizes and the view come back
  const second = await page.locator('.figure-title').nth(1).boundingBox();
  await drag(second.x + 60, second.y + 10, -40, 55);
  const placed = await boxes();
  const key = (list) => list.map(({ x, y, width, height }) => [x, y, width, height].join(' ')).sort();
  await layout('User setups', 'New setup');
  await page.locator(WINDOW).last().getByRole('textbox').fill('My setup');
  await page.locator(WINDOW).last().getByRole('button', { name: 'OK' }).click();
  await ready();
  await layout('Tiled');
  assert.notDeepEqual(key(await boxes()), key(placed));
  await layout('User setups', 'My setup');
  await session.wait(800);
  const back = key(await boxes()).map((s) => s.split(' ').map(Number));
  key(placed).map((s) => s.split(' ').map(Number)).forEach((b, i) => b.forEach((v, k) => assert.ok(Math.abs(v - back[i][k]) <= 3, `${JSON.stringify(placed)} ${JSON.stringify(back)}`)));
  // A new page shows the same places
  await page.reload();
  await page.locator('.figure').nth(2).waitFor({ timeout: 30000 });
  await ready();
  await session.wait(500);
  const after = key(await boxes()).map((s) => s.split(' ').map(Number));
  after.forEach((b, i) => b.forEach((v, k) => assert.ok(Math.abs(v - back[i][k]) <= 3, `after a reload: ${JSON.stringify(after)} ${JSON.stringify(back)}`)));
  await layout('User setups', 'Delete setup', 'My setup');
  await page.locator(WINDOW).last().getByRole('button', { name: 'Yes' }).click();
  await ready();
  await layout('Tiled');
  noOverlap(await boxes());
  await page.getByTitle('Messages of MATLAB').click();
  await command.matlab("bst_memory('UnloadAll','Forced')");
});

test('windows: they can always be reached', { timeout: 60000 }, async () => {
  await command.matlab("test_window('about')").catch(() => {});
  if (!(await page.locator('.ui-window').count())) await page.getByRole('button', { name: 'Edit preferences' }).click();
  const box = page.locator('.ui-window').last();
  await box.waitFor();
  const title = await box.locator('header').first().boundingBox();
  await page.mouse.move(title.x + 30, title.y + 8);
  await page.mouse.down();
  await page.mouse.move(1380, 850, { steps: 4 });
  await page.mouse.up();
  await page.setViewportSize({ width: 700, height: 420 });
  await session.wait(300);
  const now = await box.boundingBox();
  assert.ok(now.x < 700 - 40 && now.x + now.width > 40 && now.y >= 0 && now.y < 420 - 20, JSON.stringify(now));
  await page.setViewportSize({ width: 1400, height: 900 });
  await closeWindows();
});

test('display window: quality, edges, test of the graphics card', { timeout: 60000 }, async () => {
  await command.matlab("test_figure('open', 'surface')");
  const width = () => page.locator('.figure canvas').first().evaluate((c) => c.width);
  const normal = await width();
  await page.getByRole('menuitem', { name: 'Help', exact: true }).click();
  await page.locator('.menu-item', { hasText: 'Display and 3D graphics' }).click();
  const box = page.locator('.is-display');
  await check('.is-display', 'Display');
  await box.getByRole('button', { name: 'Help' }).click();
  await box.getByText('What is this window for?').waitFor();
  await check('.is-display', 'Display with the help');
  await box.getByRole('button', { name: 'Hide help' }).click();
  assert.equal(await box.locator('.display-help').count(), 0);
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

test('system info: a value on each line, and no Java', { timeout: 60000 }, async () => {
  await page.getByRole('menuitem', { name: 'Help', exact: true }).click();
  await page.locator('.menu-item', { hasText: 'System info' }).click();
  const box = page.locator(WINDOW).last();
  await box.getByText('=== Matlab ===').waitFor();
  const text = await box.innerText();
  assert.match(text, /Java version +: +Not used \(interface in the web browser\)/);
  for (const name of ['Version', 'Release', 'Variant', 'Plugins', 'Brainstorm', 'DataBase', 'Bst_User', 'Temporary', 'Matlab version', 'OS name', 'OS type', 'Mem total', 'Mem avail']) {
    assert.match(text, new RegExp(`^ *${name} *: +\\S`, 'm'));
  }
  await session.save('system_info');
  await closeWindows();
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
