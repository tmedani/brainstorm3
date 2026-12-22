// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the plugin manager with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { existsSync, mkdirSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { makeZip, openSite } from './local_site.js';
import { openSession } from './session.js';

const toList = (x) => (x === undefined || x === null ? [] : Array.isArray(x) ? x : [x]);
const pluginsDir = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'plugins');
const folder = mkdtempSync(path.join(os.tmpdir(), 'bst_plugins_'));
const PROCESS = `function varargout = process_webtest(varargin)
eval(macro_method);
end
function sProcess = GetDescription() %#ok<DEFNU>
    sProcess.Comment     = 'Test of the web plugin';
    sProcess.Category    = 'Filter';
    sProcess.SubGroup    = 'Web test';
    sProcess.Index       = 9999;
    sProcess.InputTypes  = {'data'};
    sProcess.OutputTypes = {'data'};
    sProcess.nInputs     = 1;
    sProcess.nMinFiles   = 1;
end
function Comment = FormatComment(sProcess) %#ok<DEFNU>
    Comment = sProcess.Comment;
end
function sInput = Run(sProcess, sInput) %#ok<DEFNU>
    sInput.A = webtest_double(sInput.A);
    sInput.CommentTag = 'webtest';
end
`;
let site;
let session;

before(async () => {
  const files = {
    'webtest/webtest_double.m': 'function x = webtest_double(x)\nx = 2 * x;\nend\n',
    'webtest/process/process_webtest.m': PROCESS,
    'webtest/README.txt': 'Read me: the test plugin.\n',
  };
  const pages = { '/webtest.zip': makeZip(files) };
  site = await openSite(pages);
  const description = (name) => JSON.stringify({
    Name: name, Version: '1.0', URLzip: `${site.url}/${name}.zip`, URLinfo: 'https://example.org/webtest', TestFile: 'webtest_double.m', ReadmeFile: 'README.txt',
  });
  pages['/webmissing.json'] = description('webmissing');
  writeFileSync(path.join(folder, 'webtest.json'), description('webtest'));
  mkdirSync(path.join(folder, 'local'));
  mkdirSync(path.join(folder, 'empty'));
  session = await openSession();
}, { timeout: 120000 });
after(async () => {
  await session?.quit();
  site?.close();
  rmSync(folder, { recursive: true });
});

const getMenu = async () => toList((await session.call('menu.main', { name: 'Plugins' })).items);
const childrenOf = (items, name) => {
  const item = items.find((i) => i.text === name);
  assert.ok(item, `${name} not in: ${items.map((i) => i.text).join(', ')}`);
  return toList(item.items);
};
const getPlugin = async (name) => childrenOf(childrenOf(await getMenu(), 'User defined'), name);
const itemOf = (items, name) => {
  const item = items.find((i) => i.text?.replace(/<[^>]*>/g, '').startsWith(name));
  assert.ok(item, `${name} not in: ${items.map((i) => i.text).join(', ')}`);
  return item;
};

/** Click on a menu item. answers: one for each question. Returns the events. */
async function click(item, answers = []) {
  assert.ok(item.enabled, `${item.text} is disabled`);
  session.take();
  session.answers.push(...answers);
  await session.call('menu.run', { id: item.id });
  await session.waitEvents();
  assert.equal(session.answers.length, 0, 'All the questions were asked');
  return session.take();
}
const only = (events, name) => events.filter((e) => e.event === name);

test('menu: all the plugins, with their status', async () => {
  const start = Date.now();
  const items = await getMenu();
  console.log(`Plugins menu: ${Date.now() - start} ms`);
  const categories = items.filter((i) => i.kind === 'menu').map((i) => i.text);
  assert.ok(categories.includes('Forward') || categories.includes('Forward modeling'), categories.join(', '));
  assert.ok(categories.includes('User defined'));
  const all = items.flatMap((i) => toList(i.items)).filter((i) => i.kind === 'menu');
  console.log(`${all.length} plugins`);
  assert.ok(all.length > 30);
  const openmeeg = all.find((i) => i.text === 'openmeeg');
  assert.equal(itemOf(openmeeg.items, 'Load').enabled, existsSync(path.join(pluginsDir, 'openmeeg')));
});

test('user defined plugin, from a file', async () => {
  const add = itemOf(childrenOf(await getMenu(), 'User defined'), 'Add from file');
  let events = await click(add, [null]);
  assert.equal(only(events, 'question')[0].type, 'file');
  events = await click(itemOf(childrenOf(await getMenu(), 'User defined'), 'Add from file'), [{ files: [path.join(folder, 'webtest.json')], iFilter: 1 }, 'yes']);
  assert.match(only(events, 'question')[1].message, /has not been verified/);
  const plugin = await getPlugin('webtest');
  assert.equal(itemOf(plugin, 'Not installed').enabled, true);
  assert.equal(itemOf(plugin, 'Load').enabled, false);
  // The same plugin again: error
  events = await click(itemOf(childrenOf(await getMenu(), 'User defined'), 'Add from file'), [{ files: [path.join(folder, 'webtest.json')], iFilter: 1 }, 'yes']);
  assert.match(only(events, 'error').concat(only(events, 'message'))[0].message, /already exist/);
});

test('install: confirmation, license message, read me, link', async () => {
  let events = await click(itemOf(await getPlugin('webtest'), 'Install'), ['No']);
  assert.ok(!existsSync(path.join(pluginsDir, 'webtest')));
  events = await click(itemOf(await getPlugin('webtest'), 'Install'), ['Yes']);
  assert.ok(existsSync(path.join(pluginsDir, 'webtest', 'plugin.mat')));
  assert.match(only(events, 'message')[0].message, /sucessfully installed/);
  assert.match(only(events, 'text')[0].text, /Read me: the test plugin/);
  assert.equal(only(events, 'link')[0].url, 'https://example.org/webtest');
  assert.equal(only(events, 'progress').at(-1).isVisible, false);
  // List of the installed plugins
  const list = await click((await getMenu()).at(-1));
  assert.match(only(list, 'text')[0].text, /webtest/);
  const plugin = await getPlugin('webtest');
  assert.ok(itemOf(plugin, 'Installed version: 1.0'));
  assert.deepEqual(['Install', 'Uninstall', 'Load', 'Unload'].map((n) => plugin.find((i) => i.text?.replace(/<[^>]*>/g, '').trim().split(' ')[0] === n).enabled), [false, true, false, true]);
});

test('the processes of the plugin are in the list, and work', async () => {
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  let tree = await session.call('tree.get');
  for (const k of toList(tree.lazy)) await session.call('tree.expand', { id: tree.ids[k] });
  tree = await session.call('tree.get');
  const id = tree.ids.find((_, k) => tree.types[k] === 'data' && tree.names[k] === 'Sim ERP');
  const files = toList((await session.call('process.files', { ids: [id] })).data);
  const { processes } = await session.call('process.list', { files });
  assert.ok(toList(processes).some((p) => p.name === 'process_webtest'), 'process_webtest is in the list');
  const result = await session.call('process.run', { process: 'process_webtest', files, options: {} });
  assert.deepEqual([result.nOutputs, toList(result.errors).length], [1, 0]);
});

test('unload, load, update', async () => {
  await click(itemOf(await getPlugin('webtest'), 'Unload'));
  assert.equal(itemOf(await getPlugin('webtest'), 'Load').enabled, true);
  await click(itemOf(await getPlugin('webtest'), 'Load'));
  assert.equal(itemOf(await getPlugin('webtest'), 'Load').enabled, false);
  const events = await click(itemOf(await getPlugin('webtest'), 'Update'), ['Yes']);
  assert.deepEqual(only(events, 'error'), []);
  assert.ok(existsSync(path.join(pluginsDir, 'webtest', 'plugin.mat')));
});

test('uninstall, and custom folder', async () => {
  await click(itemOf(await getPlugin('webtest'), 'Uninstall'), ['No']);
  assert.ok(existsSync(path.join(pluginsDir, 'webtest')));
  await click(itemOf(await getPlugin('webtest'), 'Uninstall'), ['Yes']);
  assert.ok(!existsSync(path.join(pluginsDir, 'webtest')));
  const custom = async () => childrenOf((await getPlugin('webtest')).filter((i) => i.kind === 'menu'), 'Custom install');
  // Cancel, then a folder without the plugin, then the plugin
  await click(itemOf(await custom(), 'Select installation folder'), [null]);
  let events = await click(itemOf(await custom(), 'Select installation folder'), [{ files: [path.join(folder, 'empty')], iFilter: 1 }]);
  assert.match(only(events, 'error').concat(only(events, 'message'))[0].message, /could not be found/);
  writeFileSync(path.join(folder, 'local', 'webtest_double.m'), 'function x = webtest_double(x)\nx = 2 * x;\nend\n');
  events = await click(itemOf(await custom(), 'Select installation folder'), [{ files: [path.join(folder, 'local')], iFilter: 1 }]);
  assert.match(only(events, 'message')[0].message, /successfully loaded/);
  assert.ok(itemOf(await getPlugin('webtest'), 'Custom install'));
  await click(itemOf(await custom(), 'Ignore local installation'));
  assert.ok(itemOf(await getPlugin('webtest'), 'Not installed'));
});

test('download error: clear message, no plugin', async () => {
  await click(itemOf(childrenOf(await getMenu(), 'User defined'), 'Add from URL'), [[`${site.url}/webmissing.json`], 'yes']);
  const events = await click(itemOf(await getPlugin('webmissing'), 'Install'), ['Yes']);
  assert.match(only(events, 'error').concat(only(events, 'message'))[0].message, /Impossible to download webmissing/);
  assert.ok(itemOf(await getPlugin('webmissing'), 'Not installed'));
});

test('add manually, website, remove', async () => {
  const events = await click(itemOf(childrenOf(await getMenu(), 'User defined'), 'Add manually'), [['WebManual', '2.0', `${site.url}/x.zip`, 'https://example.org/manual']]);
  assert.equal(toList(events.find((e) => e.event === 'question').labels).length, 4);
  const link = await click(itemOf(await getPlugin('webmanual'), 'Website'));
  assert.equal(only(link, 'link')[0].url, 'https://example.org/manual');
  for (const name of ['webmanual', 'webmissing', 'webtest']) await click(itemOf(childrenOf(await getMenu(), 'User defined'), 'Remove plugin'), [name]);
  assert.equal(childrenOf(await getMenu(), 'User defined').filter((i) => i.kind === 'menu').length, 0);
});

test('addresses outside of this computer', () => {
  console.log(`Refused by the test: ${JSON.stringify([...new Set(site.refused)])}`);
  assert.deepEqual([...new Set(site.refused)].filter((a) => !a.startsWith('neuroimage.usc.edu:')), []);
});
