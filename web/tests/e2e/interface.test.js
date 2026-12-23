// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the buttons, icons, tooltips, colors, shortcuts and help, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { after, before, test } from 'node:test';
import { openPage } from './open_page.js';

let session;
let page;
const row = (name) => page.locator('.tree-row', { hasText: name }).first();
const wait = (ms) => page.waitForTimeout(ms);
const dialog = () => page.locator('dialog[open]');
const canvas = () => page.locator('.surface-figure canvas');
const picture = async () => {
  await wait(250);
  return (await canvas().screenshot()).toString('base64');
};
async function openRow(name) {
  if ((await row(name).getAttribute('aria-expanded')) !== 'false') return;
  await row(name).locator('.tree-arrow').click();
  await page.waitForFunction((n) => [...document.querySelectorAll('.tree-row')].some((r) => r.textContent.includes(n) && r.ariaExpanded === 'true'), name);
}
async function openMenu(name) {
  await page.getByRole('menuitem', { name, exact: true }).click();
  await page.locator('.menu-item').first().waitFor();
}

before(async () => {
  session = await openPage();
  page = session.page;
  await page.goto(session.address);
  await page.locator('.tree-row').first().waitFor({ timeout: 60000 });
  await page.getByTitle('Functional data (sorted by subjects)').click();
  await row('Subject01').waitFor();
  await openRow('Subject01');
  await openRow('Sim');
  await row('Sim ERP').dblclick();
  await page.locator('.timeseries-figure').waitFor();
  await openRow('Sim ERP');
  await page.locator('.tree-row[aria-level="5"]').first().dblclick();
  await page.locator('.colorbar').waitFor({ timeout: 20000 });
}, { timeout: 120000 });
after(() => session?.close());

test('all the buttons and fields have a name; the ones with only an icon have a tooltip', async () => {
  for (const tab of ['Record', 'Filter', 'Surface', 'Scout']) {
    await page.getByRole('tab', { name: tab }).click();
    const wrong = await page.evaluate(() => [...document.querySelectorAll('button, input, select, [role="button"]')].filter((e) => e.checkVisibility() && !e.closest('[aria-hidden="true"]')).filter((e) => {
      const text = (e.textContent + [...(e.labels ?? [])].map((l) => l.textContent).join('')).trim();
      if (text) return false;
      return e.tagName === 'BUTTON' ? !e.title : !(e.title || e.ariaLabel || e.placeholder);
    }).map((e) => e.outerHTML.slice(0, 200)));
    assert.deepEqual(wrong, [], tab);
  }
});

test('colors: the text is readable in both themes', async () => {
  for (const theme of ['light', 'dark']) {
    if ((await page.evaluate(() => document.documentElement.dataset.theme ?? 'light')) !== theme) await page.getByTitle(theme === 'dark' ? 'Dark theme' : 'Light theme').click();
    for (const tab of ['Record', 'Filter', 'Surface']) {
      await page.getByRole('tab', { name: tab }).click();
      await wait(300);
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
        const all = [...document.querySelectorAll('.window *')].filter((e) => e.checkVisibility() && [...e.childNodes].some((n) => n.nodeType === 3 && n.data.trim()))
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
  await page.getByLabel(/^Current time/).fill('200');
  await page.keyboard.press('Enter');
  await canvas().click();
  await page.getByRole('tab', { name: 'Surface' }).click();
  await page.getByLabel('Amplitude:').fill('0');
  await page.getByLabel('Transp:').fill('50');
  const start = await picture();
  const changes = {
    'Transp.:': 60, 'Amplitude:': 80, 'Transp:': 70, 'Smooth:': 60, 'Resect X': 20, 'Resect Y': 20, 'Resect Z': 20,
  };
  for (const [name, value] of Object.entries(changes)) {
    const slider = page.getByLabel(name);
    const old = await slider.inputValue();
    await slider.fill(String(value));
    await slider.press('Tab');
    if (name === 'Smooth:') await wait(1500);
    assert.notEqual(await picture(), start, name);
    await slider.fill(old);
    await slider.press('Tab');
    if (name === 'Smooth:') await wait(1500);
    assert.equal(await picture(), start, `${name} back`);
  }
  for (const name of ['Sulci', 'Edge', 'Left', 'Right', 'Struct']) {
    const button = page.getByRole('button', { name, exact: true });
    await button.click();
    assert.notEqual(await picture(), start, name);
    await button.click();
    assert.equal(await picture(), start, `${name} back`);
  }
  await page.getByRole('button', { name: 'Left', exact: true }).click();
  await page.getByLabel('Resect Z').fill('30');
  await page.getByRole('button', { name: 'Reset', exact: true }).click();
  assert.equal(await picture(), start, 'Reset');
});

test('surface tab: the edges and the cuts follow the smoothing', async () => {
  const start = await picture();
  const setSlider = async (name, value) => {
    await page.getByLabel(name).fill(String(value));
    await page.getByLabel(name).press('Tab');
    await wait(name === 'Smooth:' ? 1500 : 100);
  };
  const edge = page.getByRole('button', { name: 'Edge', exact: true });
  await edge.click();
  await setSlider('Smooth:', 60);
  const smooth = await picture();
  await edge.click();
  assert.notEqual(await picture(), smooth);
  await edge.click();
  assert.equal(await picture(), smooth, 'Edges');
  await edge.click();
  await setSlider('Smooth:', 0);
  await setSlider('Resect X', 20);
  await setSlider('Smooth:', 60);
  const cut = await picture();
  await setSlider('Resect X', 40);
  assert.notEqual(await picture(), cut);
  await setSlider('Resect X', 20);
  assert.equal(await picture(), cut, 'Cuts');
  await setSlider('Resect X', 0);
  await setSlider('Smooth:', 0);
  assert.equal(await picture(), start);
});

test('3D figure: keys of the standard views, zoom, mouse', async () => {
  await canvas().click();
  await page.keyboard.press('5');
  const top = await picture();
  const pictures = new Set([top]);
  for (const key of ['1', '2', '3', '4', '6']) {
    await page.keyboard.press(key);
    pictures.add(await picture());
  }
  assert.equal(pictures.size, 6, 'Six different views');
  await page.keyboard.press('5');
  assert.equal(await picture(), top);
  await page.keyboard.press('+');
  assert.notEqual(await picture(), top, '+');
  await page.keyboard.press('-');
  const box = await canvas().boundingBox();
  const [x, y] = [box.x + box.width / 2, box.y + box.height / 2];
  const before = await picture();
  await page.mouse.move(x, y);
  await page.mouse.down();
  await page.mouse.move(x + 80, y + 20, { steps: 4 });
  await page.mouse.up();
  assert.notEqual(await picture(), before, 'Rotation');
  await canvas().dblclick();
  await canvas().click({ button: 'right' });
  for (const text of ['View recordings', 'Colormaps', 'Set view', 'Reset view', 'Apply this view to all figures']) await page.locator('.menu-item', { hasText: text }).first().waitFor();
  await page.keyboard.press('Escape');
});

test('time box and shortcuts of the recordings', async () => {
  const time = () => page.getByLabel(/^Current time/).inputValue();
  await page.locator('.timeseries-figure').click({ position: { x: 200, y: 100 } });
  await page.keyboard.press('Escape');
  const start = await time();
  await page.keyboard.press('ArrowRight');
  assert.notEqual(await time(), start);
  await page.keyboard.press('ArrowLeft');
  assert.equal(await time(), start);
  await page.keyboard.press('PageUp');
  assert.equal(Math.round(Number(await time()) - Number(start)), 10);
  await page.keyboard.press('PageDown');
  assert.equal(await time(), start);
  await page.getByLabel(/^Current time/).fill('123');
  await page.keyboard.press('Enter');
  assert.equal(Number(await time()), 123);
});

test('file path: copied by the page, or displayed if the browser refuses', async () => {
  await row('Sim ERP').click({ button: 'right' });
  await page.locator('.menu-item', { hasText: /^File$/ }).hover();
  await page.locator('.menu-item', { hasText: 'Copy file path to clipboard' }).click();
  const isCopied = await Promise.any([
    page.getByText('Copied to the clipboard').waitFor({ timeout: 10000 }).then(() => true),
    dialog().getByText('Copy this text').waitFor({ timeout: 10000 }).then(() => false)]);
  console.log(`Clipboard: ${isCopied ? 'copied' : 'refused, the text is displayed'}`);
  if (!isCopied) {
    assert.match(await dialog().innerText(), /data_\S*\.mat/);
    await page.keyboard.press('Escape');
    return;
  }
  const field = page.getByLabel(/^Current time/);
  await field.click();
  await field.fill('');
  await page.keyboard.press('ControlOrMeta+v');
  assert.match(await field.inputValue(), /Subject01.*\.mat$/);
  await page.keyboard.press('Escape');
});

test('preferences: button of the toolbar, help of the options', async () => {
  await page.getByRole('button', { name: 'Edit preferences' }).click();
  await dialog().getByText('Preferences').first().waitFor();
  await page.keyboard.press('Escape');
  await dialog().waitFor({ state: 'detached' });
});

test('question: it stays open if the answer does not arrive', async () => {
  await page.getByRole('button', { name: 'Edit preferences' }).click();
  await dialog().getByText('Preferences').first().waitFor();
  await page.route('**/api/answer', (route) => route.fulfill({ status: 500, json: { error: { message: 'Test: no answer' } } }), { times: 1 });
  await dialog().getByRole('button', { name: 'Cancel' }).click();
  await page.locator('dialog.is-error', { hasText: 'Test: no answer' }).waitFor();
  await page.locator('dialog.is-error footer .is-primary').click();
  await dialog().getByText('Preferences').first().waitFor();
  await dialog().getByRole('button', { name: 'Cancel' }).click();
  await dialog().waitFor({ state: 'detached' });
  // The browser wrote the simulated error
  session.problems.splice(0, session.problems.length, ...session.problems.filter((p) => !/500|Test: no answer/.test(p)));
});

test('selection of a folder: nothing can be validated during the change of folder, the last request wins', async () => {
  await page.getByRole('button', { name: 'Edit preferences' }).click();
  await dialog().getByRole('button', { name: /^Browse: / }).first().click();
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
  session.problems.splice(0, session.problems.length, ...session.problems.filter((p) => !/500|Test: no folder/.test(p)));
  await page.keyboard.press('Escape');
  await select.waitFor({ state: 'detached' });
  await page.keyboard.press('Escape');
  await dialog().waitFor({ state: 'detached' });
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

test('anatomy: the surfaces are displayed; MRI: clear message', async () => {
  await page.getByTitle(/^Anatomy/).first().click();
  await row('Default anatomy').waitFor();
  await openRow('Default anatomy');
  for (const name of ['head', 'cortex_15002V']) {
    const n = await page.locator('.surface-figure').count();
    await row(name).dblclick();
    await page.waitForFunction((k) => document.querySelectorAll('.surface-figure').length > k, n, { timeout: 20000 });
  }
  await page.locator('.figure-wait').waitFor({ state: 'detached' }).catch(() => {});
  await row('MRI').dblclick();
  await dialog().getByText('not available in the browser yet').waitFor();
  await page.keyboard.press('Escape');
  await page.getByTitle('Close all figures and clear memory').click();
  await page.locator('.figure').first().waitFor({ state: 'detached' });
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
  await page2.getByTitle('Functional data (sorted by subjects)').click();
  // Sources of the first recordings
  for (const name of ['Sim', 'Sim ERP']) {
    const row = page2.locator('.tree-row', { hasText: name }).filter({ has: page2.getByText(name, { exact: true }) }).first();
    await row.waitFor();
    if ((await row.getAttribute('aria-expanded')) === 'false') await row.locator('.tree-arrow').click();
  }
  await page2.locator('.tree-row[aria-level="5"]').first().dblclick();
  await page2.locator('.figure-error', { hasText: 'cannot display 3D figures' }).waitFor({ timeout: 20000 });
  assert.equal(await page2.locator('.figure-wait').count(), 0);
  await context.close();
});

test('no error in the browser', () => assert.deepEqual(session.problems, []));
