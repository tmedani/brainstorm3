// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// The work of the user is not lost when something stops, with the real MATLAB: see web/README.md
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { existsSync, mkdirSync, renameSync, rmdirSync, rmSync, statSync } from 'node:fs';
import path from 'node:path';
import { afterEach, test } from 'node:test';
import { openSession, toList } from './session.js';

const file = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db', 'WebTest', 'data', 'protocol.mat');
const startFile = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'is_started.txt');
let session;

const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
async function waitFor(isDone, text, seconds = 30) {
  for (let i = 0; i < 10 * seconds; i++) {
    if (await isDone()) return;
    await sleep(100);
  }
  throw new Error(`Not finished: ${text}`);
}
const isStopped = (child) => child.exitCode !== null || child.signalCode !== null;

async function find(name) {
  await session.call('tree.mode', { mode: 'StudiesSubj' });
  const { ids, names } = await session.readTree();
  assert.ok(names.includes(name), `${names}`);
  return ids[names.indexOf(name)];
}
/** One event: it stays in memory until the file is closed */
async function addEvent(name) {
  const [figure] = await session.open(await find('Sim ERP'));
  const { items } = await session.call('panel.menu', { id: session.getControl('tools', (c) => c.kind === 'JMenu' && c.text === 'Events').id });
  session.answers.push([name]);
  await session.call('menu.run', { id: toList(items).find((i) => i.text === 'Add group').id });
  await session.waitEvents();
  assert.equal(session.answers.length, 0);
  await session.press(figure, 'e', ['control']);
}
const isInFile = async (name) => (await session.runItem([await find('Sim ERP')], 'View file contents')).find((e) => e.event === 'text').text.includes(name);

afterEach(async () => {
  const { child } = session.matlab;
  if (!isStopped(child)) child.kill('SIGKILL');
  await waitFor(() => isStopped(child), 'end of MATLAB');
  rmSync(startFile, { force: true });
});

test('the connection breaks: MATLAB saves the events, and stops', { timeout: 300000 }, async () => {
  // Another name for each run on the same database
  const name = `Event${Date.now()}`;
  session = await openSession();
  assert.ok(!(await isInFile(name)));
  await addEvent(name);
  const { child, socket } = session.matlab;
  socket.destroy();
  await waitFor(() => isStopped(child), 'end of MATLAB without connection', 120);
  assert.ok(!existsSync(startFile), 'Brainstorm was closed correctly');
  session = await openSession();
  assert.ok(await isInFile(name));
  await session.quit();
});

// In a terminal, Ctrl+C is sent to all the programs of the group. MATLAB must not receive it: it would stop without saving.
// The gateway asks MATLAB to close, as the button Quit.
test('Ctrl+C in the terminal does not stop MATLAB', { skip: process.platform === 'win32' }, async () => {
  session = await openSession();
  const groups = execFileSync('ps', ['-o', 'pgid=', '-p', `${session.matlab.child.pid},${process.pid}`], { encoding: 'utf8' }).trim().split(/\s+/);
  assert.equal(new Set(groups).size, 2, 'MATLAB has its own group');
  await session.quit();
});

/** MATLAB cannot write a file if a folder has the same name */
const block = () => {
  renameSync(file, `${file}.old`);
  mkdirSync(path.join(file, 'x'), { recursive: true });
};
const unblock = () => {
  rmdirSync(path.join(file, 'x'));
  rmdirSync(file);
  renameSync(`${file}.old`, file);
};
const rename = async (old, name) => session.call('tree.rename', { id: await find(old), name });

test('the list of files cannot be written: message, and saved later', { timeout: 300000 }, async () => {
  session = await openSession({ saveDelay: 1000 });
  await find('Sim ERP');
  await sleep(2500);
  session.take();
  block();
  session.answers.push('Cancel');
  await rename('Sim ERP', 'Renamed');
  let error;
  await waitFor(() => (error = session.events.find((e) => e.event === 'error' || e.event === 'message')), 'message');
  assert.match(JSON.stringify(error), /could not be saved: protocol \\"WebTest\\"/);
  unblock();
  const { mtimeMs } = statSync(file);
  await waitFor(() => statSync(file).mtimeMs !== mtimeMs, 'saved without any action of the user', 60);
  await session.quit();
  session = await openSession();
  await rename('Renamed', 'Sim ERP');
  await session.quit();
});

test('the list of files cannot be written, and the connection breaks: MATLAB stops', { timeout: 300000 }, async () => {
  session = await openSession();
  await rename('Sim ERP', 'Lost name');
  block();
  const { child, socket } = session.matlab;
  socket.destroy();
  try {
    await waitFor(() => isStopped(child), 'end of MATLAB without connection', 120);
  } finally {
    unblock();
  }
});
