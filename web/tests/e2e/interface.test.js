// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the buttons, icons, tooltips, colors, shortcuts and help, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { after, afterEach, before, test } from 'node:test';
import { openPage } from './open_page.js';

let session;
let page;
let row;
let wait;
let ready;
let picture;
const dialog = () => page.locator('dialog[open]');
const popup = () => page.locator('.ui-window').last();
const time = () => page.getByTitle(/^Current time/);
const signals = () => page.locator('.figure').nth(0);
const map = () => page.locator('.figure').nth(1);
const nFigures = () => page.locator('.figure').count();
const waitFigures = (n) => page.waitForFunction((k) => document.querySelectorAll('.figure').length === k, n, { timeout: 30000 });
const setTime = async (value) => {
  await time().fill(String(value));
  await time().press('Enter');
  await ready();
};
const openTab = async (name) => {
  await page.locator('.tools').getByRole('tab', { name }).click();
  await ready();
};
const sliderOf = (name) => page.locator('.tools').getByLabel(name, { exact: true });
const setSlider = async (slider, value) => {
  await slider.fill(String(value));
  await slider.press('Tab');
  await ready();
};
async function openMenu(name) {
  await page.getByRole('menuitem', { name, exact: true }).click();
  await page.locator('.menu-item').first().waitFor();
}
/** Errors made by the test itself */
const forget = (text) => session.problems.splice(0, session.problems.length, ...session.problems.filter((p) => !text.test(p)));

before(async () => {
  session = await openPage();
  ({ page, row, wait, ready, picture } = session);
  await page.goto(session.address);
  await page.locator('.tree-row').first().waitFor({ timeout: 60000 });
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await session.openRow('Subject01');
  await session.openRow('Sim');
  await row('Sim ERP').dblclick();
  await waitFigures(1);
  await page.locator('.tree-row[aria-level="5"]').first().dblclick();
  await waitFigures(2);
  await ready();
}, { timeout: 120000 });
after(() => session?.close());
afterEach((t) => session.save(t.name));

test('all the buttons and fields have a name; the ones with only an icon have a tooltip', async () => {
  for (const tab of ['Record', 'Filter', 'Surface', 'Scout']) {
    await openTab(tab);
    const wrong = await page.evaluate(() => [...document.querySelectorAll('button, input, select, textarea, [role="button"], [role="listbox"], [role="separator"][tabindex]')].filter((e) => e.checkVisibility() && !e.closest('[aria-hidden="true"]')).filter((e) => {
      // The content of a list is not its name
      const text = ((/^(SELECT|UL)$/.test(e.tagName) ? '' : e.textContent) + [...(e.labels ?? [])].map((l) => l.textContent).join('')).trim();
      if (text) return false;
      return e.tagName === 'BUTTON' ? !e.title : !(e.title || e.ariaLabel || e.placeholder);
    }).map((e) => e.outerHTML.slice(0, 200)));
    assert.deepEqual(wrong, [], tab);
  }
});

test('split panels: the keyboard changes the size', async () => {
  const splitter = page.getByRole('separator', { name: 'Width of the database explorer' });
  const getWidth = () => page.locator('.explorer').evaluate((e) => e.getBoundingClientRect().width);
  const width = await getWidth();
  await splitter.focus();
  await page.keyboard.press('ArrowRight');
  await page.waitForFunction((w) => document.querySelector('.explorer').getBoundingClientRect().width > w, width);
  await page.keyboard.press('ArrowLeft');
  assert.equal(await getWidth(), width);
});

test('colors: the text is readable in both themes', async () => {
  for (const theme of ['light', 'dark']) {
    if ((await page.evaluate(() => document.documentElement.dataset.theme ?? 'light')) !== theme) await page.getByTitle(theme === 'dark' ? 'Dark theme' : 'Light theme').click();
    for (const tab of ['Record', 'Filter', 'Surface']) {
      await openTab(tab);
      const { count, wrong } = await page.evaluate(() => {
        const context = Object.assign(document.createElement('canvas'), { width: 1, height: 1 }).getContext('2d', { willReadFrequently: true });
        const mix = (color, back) => {
          context.fillStyle = `rgb(${back.join()})`;
          context.fillRect(0, 0, 1, 1);
          context.fillStyle = color;
          context.fillRect(0, 0, 1, 1);
          return [...context.getImageData(0, 0, 1, 1).data.slice(0, 3)];
        };
        const power = (rgb) => rgb.map((v) => (v / 255 <= 0.04045 ? v / 255 / 12.92 : ((v / 255 + 0.055) / 1.055) ** 2.4)).reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i], 0);
        const getBack = (e) => {
          const list = [];
          for (let parent = e; parent; parent = parent.parentElement) list.push(getComputedStyle(parent).backgroundColor);
          return list.reverse().reduce((back, color) => mix(color, back), [255, 255, 255]);
        };
        const all = [...document.querySelectorAll('.window *:not(.figure-content *)')].filter((e) => e.checkVisibility() && [...e.childNodes].some((n) => n.nodeType === 3 && n.data.trim()))
          // The WCAG rule is not for the disabled elements
          .filter((e) => !e.closest('.is-disabled, :disabled, [aria-disabled="true"], fieldset[disabled]'));
        return { count: all.length, wrong: all.map((e) => {
          const back = getBack(e);
          const [a, b] = [power(back), power(mix(getComputedStyle(e).color, back))].sort((x, y) => y - x);
          return { ratio: (a + 0.05) / (b + 0.05), text: e.textContent.trim().slice(0, 40), name: String(e.className.baseVal ?? e.className) };
        }).filter((e) => e.ratio < 4.5) };
      });
      assert.ok(count > 20);
      assert.deepEqual(wrong, [], `${theme}, ${tab}`);
    }
  }
  await page.getByTitle('Light theme').click();
});

test('menus: all the icons are pictures, Escape, arrows', async () => {
  for (const name of ['File', 'Colormaps', 'Update', 'Plugins', 'Help']) {
    await openMenu(name);
    await wait(300);
    const icons = await page.evaluate(() => [...document.querySelectorAll('.menu img')].map((e) => ({ name: e.src.split('/').at(-1), isOk: e.complete && e.naturalWidth > 0 })));
    assert.deepEqual(icons.filter((i) => !i.isOk), [], name);
    // The first key can be the arrow up: last item that can be selected
    for (const key of ['ArrowUp', 'ArrowDown']) {
      await page.keyboard.press(key);
      assert.equal(await page.locator('.menu-item.is-current').count(), 1);
      const isRead = await page.evaluate(() => document.getElementById(document.activeElement.getAttribute('aria-activedescendant'))?.classList.contains('is-current'));
      assert.equal(isRead, true, 'Screen readers know the current item');
    }
    await page.keyboard.press('Escape');
    assert.equal(await page.locator('.menu').count(), 0, name);
  }
  const icons = await page.evaluate(() => [...document.querySelectorAll('img')].filter((e) => e.checkVisibility() && !(e.complete && e.naturalWidth > 0)).map((e) => e.src));
  assert.deepEqual(icons, []);
});

test('surface tab: each option changes the picture', async () => {
  // At this time, the values are not zero
  await setTime(100);
  await map().locator('.figure-title').click();
  await openTab('Surface');
  const resect = (axis) => page.locator('.tools').getByTitle(`Keyboard shortcut: [${axis}]`);
  await setSlider(sliderOf('Amplitude'), 0);
  await setSlider(sliderOf('Transp'), 50);
  const start = await picture(map());
  const changes = [[sliderOf('Transp.'), 60], [sliderOf('Amplitude'), 80], [sliderOf('Transp'), 70], [sliderOf('Smooth'), 60], [resect('X'), 20], [resect('Y'), 20], [resect('Z'), 20]];
  for (const [i, [slider, value]] of changes.entries()) {
    const old = await slider.inputValue();
    await setSlider(slider, value);
    assert.ok(await picture(map()) !== start, `Slider ${i}`);
    await setSlider(slider, old);
    await session.same(start, await picture(map()), `Slider ${i} back`);
  }
  for (const name of ['Sulci', 'Edge', 'Left', 'Right', 'Struct']) {
    const button = page.locator('.tools').getByRole('button', { name, exact: true });
    await button.click();
    await ready();
    assert.ok(await picture(map()) !== start, name);
    await button.click();
    await ready();
    await session.same(start, await picture(map()), `${name} back`);
  }
  await page.locator('.tools').getByRole('button', { name: 'Left', exact: true }).click();
  await ready();
  await page.locator('.tools').getByRole('button', { name: 'Reset', exact: true }).click();
  await ready();
  await session.same(start, await picture(map()), 'Reset');
});

test('3D figure: keys of the standard views, zoom, mouse', async () => {
  const content = map().locator('.figure-content');
  const press = async (key) => {
    await content.press(key);
    await ready();
    return picture(map());
  };
  const top = await press('5');
  const pictures = new Set([top]);
  for (const key of ['1', '2', '3', '4', '6']) pictures.add(await press(key));
  assert.equal(pictures.size, 6, 'Six different views');
  await session.same(top, await press('5'), 'The same view again');
  const box = await map().locator('canvas').first().boundingBox();
  const [x, y] = [box.x + box.width / 2, box.y + box.height / 2];
  await page.mouse.move(x, y);
  await page.mouse.wheel(0, -200);
  await ready();
  const zoomed = await picture(map());
  assert.ok(zoomed !== top, 'Zoom');
  await page.mouse.down();
  await page.mouse.move(x + 80, y + 20, { steps: 4 });
  await page.mouse.up();
  await ready();
  assert.ok(await picture(map()) !== zoomed, 'Rotation');
  // Double-click: initial view
  await page.mouse.dblclick(x, y);
  await ready();
  assert.ok(await press('5') === top, 'Double-click');
  await page.mouse.click(x, y, { button: 'right' });
  for (const text of ['Colormap', 'Views', 'Snapshot', 'Figure']) await page.locator('.menu-item', { hasText: text }).first().waitFor();
  await page.keyboard.press('Escape');
});

// Two errors: the state sent by MATLAB after an old click displayed the previous tab again, and in WebKit the old text came back
test('a text written at the moment when MATLAB answers is not lost', async () => {
  await page.getByTitle('Add or remove panels').first().click();
  await page.locator('.menu-item', { hasText: 'Add: Command' }).click();
  const area = page.locator('.tools textarea');
  await area.waitFor();
  const lost = [];
  for (let n = 1; n <= 60; n++) {
    // Two clicks before the first answer
    await page.locator('.tools').first().evaluate((tools) => {
      const tab = (name) => [...tools.querySelectorAll('[role=tab]')].find((t) => t.textContent === name);
      tab('Record').click();
      tab('Command').click();
    });
    const text = `disp(${n})`;
    await area.fill(text);
    await ready();
    if ((await area.inputValue()) !== text) lost.push(n);
  }
  assert.deepEqual(lost, []);
  await ready();
  await page.locator('.tools').getByRole('button', { name: 'Close' }).click();
  await area.waitFor({ state: 'detached' });
  await ready();
});

test('time box and shortcuts of the recordings', async () => {
  const content = signals().locator('.figure-content');
  const press = async (key) => {
    await content.press(key);
    await ready();
    return Number(await time().inputValue());
  };
  await setTime(100);
  assert.equal(await press('ArrowRight'), 101);
  assert.equal(await press('ArrowLeft'), 100);
  assert.equal(await press('PageUp'), 110);
  assert.equal(await press('PageDown'), 100);
  await setTime(123);
  assert.equal(Number(await time().inputValue()), 123);
  // Not a number: ignored, same as on the desktop
  await setTime('abc');
  assert.equal(await press('ArrowRight'), 124);
});

test('file path: copied by the page, or displayed if the browser refuses', async () => {
  await session.runItem(row('Sim ERP'), /^File$/, 'Copy file path to clipboard');
  const isCopied = await Promise.any([
    page.getByText('Copied to the clipboard').waitFor({ timeout: 10000 }).then(() => true),
    dialog().getByText('Copy this text').waitFor({ timeout: 10000 }).then(() => false)]);
  console.log(`Clipboard: ${isCopied ? 'copied' : 'refused, the text is displayed'}`);
  if (!isCopied) {
    assert.match(await dialog().innerText(), /data_\S*\.mat/);
    await page.keyboard.press('Escape');
    return;
  }
  const field = page.locator('.process-panel').getByPlaceholder('Filter files (names)');
  await field.click();
  await page.keyboard.press('ControlOrMeta+v');
  assert.match(await field.inputValue(), /Subject01.*\.mat$/);
  await field.fill('');
  await field.press('Enter');
  await ready();
});

test('question: it stays open if the answer does not arrive', async () => {
  await row('Sim ERP').click();
  await page.keyboard.press('Delete');
  await dialog().getByRole('button', { name: 'No' }).waitFor();
  await page.route('**/api/answer', (route) => route.fulfill({ status: 500, json: { error: { message: 'Test: no answer' } } }), { times: 1 });
  await dialog().getByRole('button', { name: 'No' }).click();
  await page.locator('dialog.is-error', { hasText: 'Test: no answer' }).waitFor();
  await page.locator('dialog.is-error footer .is-primary').click();
  await dialog().getByRole('button', { name: 'No' }).click();
  await dialog().waitFor({ state: 'detached' });
  await ready();
  await row('Sim ERP').waitFor();
  forget(/500|Test: no answer/);
});

test('selection of a folder: nothing can be validated during the change of folder, the last request wins', async () => {
  await page.getByRole('button', { name: 'Edit preferences' }).click();
  await popup().getByRole('button', { name: '...' }).first().click();
  const address = page.getByRole('textbox', { name: 'Folder', exact: true });
  const select = page.getByRole('button', { name: 'Select this folder' });
  await select.waitFor();
  await page.waitForFunction(() => ![...document.querySelectorAll('.file-list')].some((e) => e.ariaBusy === 'true'));
  const first = await address.inputValue();
  const separator = first.includes('\\') ? '\\' : '/';
  const parent = first.split(separator).slice(0, -1).join(separator);
  // The first request is slow
  await page.route('**/api/folder', async (route) => {
    await wait(1500);
    await route.continue();
  }, { times: 1 });
  await address.fill(parent);
  await address.press('Enter');
  assert.equal(await select.isEnabled(), false);
  await address.fill(first);
  await address.press('Enter');
  await page.waitForFunction(() => ![...document.querySelectorAll('.file-list')].some((e) => e.ariaBusy === 'true'));
  assert.equal(await select.isEnabled(), true);
  await wait(2000);
  assert.equal(await address.inputValue(), first);
  // Folder that cannot be read: nothing is validated, until a click on the list that is displayed
  await address.fill(parent);
  await address.press('Enter');
  await page.locator('.file-list [role="option"]').first().waitFor();
  await address.fill(`${parent}${separator}does_not_exist`);
  await page.route('**/api/folder', (route) => route.fulfill({ status: 500, json: { error: { message: 'Test: no folder' } } }), { times: 1 });
  await address.press('Enter');
  await page.getByText('Test: no folder').waitFor();
  assert.equal(await select.isEnabled(), false);
  await page.locator('.file-list [role="option"]').first().click();
  assert.equal(await address.inputValue(), parent);
  assert.equal(await page.getByText('Test: no folder').count(), 0);
  forget(/500|Test: no folder/);
  await page.keyboard.press('Escape');
  await select.waitFor({ state: 'detached' });
  await popup().getByRole('button', { name: 'Cancel' }).click();
  await page.waitForFunction(() => document.querySelectorAll('.ui-window').length === 0);
});

test('processes: filter of the files, search in the menu, process that does not fit the files', async () => {
  const panel = page.locator('.process-panel');
  const filter = panel.getByPlaceholder('Filter files (names)');
  const remove = panel.getByTitle('Remove the filter');
  // This file is not open
  await page.locator('.tree-row', { hasText: 'Moyenne' }).dragTo(panel.locator('.ui-files:visible').first());
  await panel.filter({ hasText: 'Data [1]' }).waitFor();
  assert.equal(await remove.isVisible(), false);
  await filter.fill('not this file');
  await filter.press('Enter');
  await panel.filter({ hasText: 'Data [0]' }).waitFor();
  await remove.click();
  await panel.filter({ hasText: 'Data [1]' }).waitFor();
  assert.equal(await filter.inputValue(), '');
  // Search: the words can be in the name of the process or of its menu
  await panel.getByTitle('Start').click();
  await popup().getByTitle('Add process').waitFor();
  const search = page.locator('.menu-search');
  if (!(await search.isVisible())) await popup().getByTitle('Add process').click();
  await search.waitFor();
  assert.equal(await search.evaluate((e) => e === document.activeElement), true);
  await page.keyboard.type('welch FREQ');
  assert.deepEqual(await page.locator('.menu-item .menu-text').allInnerTexts(), ['Power spectrum density (Welch)']);
  await page.keyboard.press('Enter');
  await popup().getByRole('option', { name: 'Power spectrum density' }).waitFor();
  // Exponents, no HTML tags
  assert.equal(await popup().locator('span', { hasText: /^2$/ }).first().evaluate((e) => getComputedStyle(e).verticalAlign), 'super');
  assert.doesNotMatch(await popup().innerText(), /<\w/);
  await popup().getByRole('button', { name: 'Cancel' }).click();
  await popup().waitFor({ state: 'detached' });
  // Without files: the process stays in the list, with an error
  // MATLAB disables the list for a moment when the window closes, as on the desktop
  await panel.locator('.ui-files:visible:not(.is-disabled) li').first().click();
  await page.keyboard.press('Delete');
  await panel.filter({ hasText: 'Data [0]' }).waitFor();
  await panel.getByTitle('Start').click();
  await popup().getByTitle('Add process').waitFor();
  if (!(await search.isVisible())) await popup().getByTitle('Add process').click();
  await search.fill('add tag');
  await search.press('Enter');
  await popup().getByRole('option', { name: 'Add tag' }).waitFor();
  await popup().getByRole('button', { name: 'Error' }).click();
  await dialog().filter({ hasText: 'Data type mismatch' }).waitFor();
  await dialog().getByRole('button', { name: 'OK' }).click();
  await popup().getByRole('button', { name: 'Cancel' }).click();
  await popup().waitFor({ state: 'detached' });
});

test('help: the pages open in another tab, without a link to this one', async () => {
  const context = page.context();
  await context.route(/neuroimage\.usc\.edu/, (route) => route.fulfill({ contentType: 'text/html', body: '<title>Help</title>' }));
  await openMenu('Help');
  const texts = await page.locator('.menu-item').allInnerTexts();
  assert.ok(texts.length >= 4, texts.join());
  await page.keyboard.press('Escape');
  for (const text of ['Brainstorm website', 'Brainstorm forum']) {
    await openMenu('Help');
    const opened = context.waitForEvent('page');
    await page.locator('.menu-item', { hasText: text }).click();
    const other = await opened;
    await other.waitForURL(/neuroimage\.usc\.edu/);
    assert.equal(await other.evaluate(() => window.opener), null);
    await other.close();
  }
});

test('anatomy: MRI and surfaces', async () => {
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
  await page.getByTitle('Anatomy', { exact: true }).click();
  await row('Default anatomy').waitFor();
  await session.openRow('Default anatomy');
  await row('head').dblclick();
  await waitFigures(1);
  await ready();
  const head = await picture(signals());
  // Same as on the desktop: the second surface is added to the same figure
  await row('cortex_15002V').dblclick();
  await ready();
  assert.equal(await nFigures(), 1);
  assert.ok(await picture(signals()) !== head, 'Cortex inside the head');
  await row('MRI').dblclick();
  await waitFigures(2);
  await ready();
  assert.ok((await picture(map())).length > 5000, 'MRI');
  // The icons are dark, and the panel of the MRI viewer is black
  const colors = await map().locator('.figure-panel .ui-icon-button').evaluateAll((list) => list.map((e) => getComputedStyle(e).backgroundColor));
  assert.ok(colors.length >= 3);
  assert.deepEqual(colors.filter((color) => !/^rgb\((2\d\d)/.test(color)), [], 'Buttons of the MRI viewer');
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await ready();
});

/** Moves the mouse with a button pressed: list of positions from the center of the figure */
async function drag(figure, button, path) {
  const box = await figure.locator('.figure-content').boundingBox();
  const [x, y] = [box.x + box.width / 2, box.y + box.height / 2];
  await page.mouse.move(x + path[0][0], y + path[0][1]);
  await page.mouse.down({ button });
  for (const [dx, dy] of path.slice(1)) {
    await page.mouse.move(x + dx, y + dy);
    await wait(40);
  }
  await page.mouse.up({ button });
  await ready();
}

test('registration of the sensors: toolbar of the figure, right button of the mouse', async () => {
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
  await session.openRow('Sim');
  await session.runItem(row('10-10 (65)'), 'MRI registration', 'Edit...');
  await waitFigures(1);
  await ready();
  const tool = (name) => page.locator('.figure-toolbar').getByRole('button', { name, exact: true });
  assert.ok((await page.locator('.figure-toolbar button').count()) > 15);
  assert.deepEqual(await page.locator('.figure-toolbar button').evaluateAll((list) => list.filter((e) => !e.ariaLabel && !e.textContent).length), 0);
  await tool('Rotation/X').click();
  await ready();
  await tool('Rotation/Z').click();
  await ready();
  assert.deepEqual(await page.locator('.figure-toolbar [aria-pressed="true"]').evaluateAll((list) => list.map((e) => e.ariaLabel)), ['Rotation/Z']);
  const before = await picture(signals());
  await drag(signals(), 'right', [[0, 0], [0, -50], [0, -100]]);
  assert.ok((await picture(signals())) !== before, 'The sensors move');
  await signals().getByTitle('Close', { exact: true }).click();
  await dialog().getByText('Would you like to save changes?').waitFor();
  await dialog().getByRole('button', { name: 'No', exact: true }).click();
  await waitFigures(0);
  await ready();
});

test('scout drawn in the MRI: buttons, slices and mouse in the window of the mask', async () => {
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
  await page.getByTitle('Anatomy', { exact: true }).click();
  await row('Default anatomy').waitFor();
  await session.openRow('Default anatomy');
  await row('cortex_15002V').dblclick();
  await waitFigures(1);
  await ready();
  await openTab('Scout');
  // New scout: one point of the surface
  await page.locator('.tools').getByRole('button', { name: /Create scout/ }).first().click();
  await ready();
  const box = await signals().locator('.figure-content').boundingBox();
  await page.mouse.click(box.x + box.width * 0.6, box.y + box.height * 0.5);
  await ready();
  await page.locator('.tools').getByRole('button', { name: 'Scout', exact: true }).click();
  await page.locator('.menu-item', { hasText: 'Edit in MRI' }).click();
  await waitFigures(2);
  await ready();
  await map().getByRole('button', { name: 'Sagittal' }).click();
  await ready();
  const before = await picture(map());
  await drag(map(), 'left', Array.from({ length: 13 }, (_, i) => [150 + 50 * Math.sin((i * Math.PI) / 6), 50 - 50 * Math.cos((i * Math.PI) / 6)]));
  assert.ok((await picture(map())) !== before, 'The region is displayed');
  await map().getByRole('button', { name: 'Ok', exact: true }).click();
  await waitFigures(1);
  await ready();
  await page.getByTitle('Close all figures and clear memory').click();
  await waitFigures(0);
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await ready();
});

test('web browser without 3D: message in the figure', async () => {
  const context = await session.browser.newContext();
  await context.addInitScript(() => {
    const { getContext } = HTMLCanvasElement.prototype;
    HTMLCanvasElement.prototype.getContext = function get(type, ...options) {
      return /webgl/.test(type) ? null : getContext.call(this, type, ...options);
    };
  });
  const page2 = await context.newPage();
  await page2.goto(session.address);
  await page2.locator('.tree-row', { hasText: '3-shell sphere' }).waitFor({ timeout: 20000 }).catch(() => {});
  await row('MN: EEG').dblclick();
  await waitFigures(1);
  await page2.getByText('This browser has no 3D graphics (WebGL).').waitFor({ timeout: 20000 });
  // The first page displays it
  await ready();
  assert.ok((await picture(page.locator('.figure').first())).length > 5000);
  await context.close();
});

test('no error in the browser', () => assert.deepEqual(session.problems, []));
