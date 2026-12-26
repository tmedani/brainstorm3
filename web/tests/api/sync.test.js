// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Two Brainstorm on the same database, with the real MATLAB: see bst_web_sync.m and web/README.md
import assert from 'node:assert/strict';
import { statSync } from 'node:fs';
import path from 'node:path';
import { after, before, test } from 'node:test';
import { openSession, toList } from './session.js';

const file = path.join(process.env.BST_TEST_HOME, '.brainstorm', 'local_db', 'WebTest', 'data', 'protocol.mat');
let one;
let two;

const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
async function waitFor(isDone, text) {
  for (let i = 0; i < 300; i++) {
    if (await isDone()) return;
    await sleep(100);
  }
  throw new Error(`Not finished: ${text}`);
}
/** Runs a command that changes the protocol, and waits for the file. */
async function saved(run) {
  const { mtimeMs } = statSync(file);
  await run();
  await waitFor(() => statSync(file).mtimeMs !== mtimeMs, 'protocol.mat');
  await sleep(300);
}
/** Repeats a command while Brainstorm waits for the answer to a question: on a busy computer, the check of the other window can start late. */
async function retry(run) {
  for (let i = 0; ; i++) {
    try {
      return await run();
    } catch (error) {
      if (error.identifier !== 'BstWeb:Wait' || i === 100) throw error;
      await sleep(100);
    }
  }
}
const readTree = (session) => retry(() => session.readTree());
const openMenu = (session) => retry(() => session.call('menu.main', { name: 'File' }));
const getNames = async (session) => (await readTree(session)).names;
const rename = async (session, type, old, name) => {
  const tree = await readTree(session);
  const id = tree.ids.find((_, k) => tree.types[k] === type && tree.names[k] === old);
  assert.ok(id, `${old}: ${tree.names}`);
  await retry(() => session.call('tree.rename', { id, name }));
};
/** The next question of this session is answered with this button. */
function answerNext(session, answer) {
  const questions = [];
  session.answers.push((q) => {
    questions.push(q);
    return answer;
  });
  return questions;
}

before(async () => {
  one = await openSession({ saveDelay: 1000 });
  await one.call('tree.mode', { mode: 'StudiesSubj' });
}, { timeout: 120000 });
after(async () => {
  await two?.quit();
  await one?.quit();
});

test('second Brainstorm: question before the start', { timeout: 120000 }, async () => {
  await assert.rejects(openSession({ answers: ['Cancel'] }), /already open in another window/);
  two = await openSession({ answers: ['Start'], saveDelay: 1000 });
  const [question] = two.take('question');
  assert.match(question.message, /already open/);
  await two.call('tree.mode', { mode: 'StudiesSubj' });
  assert.ok((await getNames(two)).includes('Sim ERP'));
});

test('the protocol is changed in both windows: Reload keeps the work of both', async () => {
  // The check of the second window after its last command is over: its next question is for the changes of this test
  await sleep(8000);
  await saved(() => rename(one, 'data', 'Sim ERP', 'From one'));
  const questions = answerNext(two, 'Reload');
  const { mtimeMs } = statSync(file);
  await rename(two, 'condition', 'Sim', 'FromTwo');
  await waitFor(() => questions.length > 0, 'question');
  assert.match(questions[0].message, /Another Brainstorm saved the protocol "WebTest"/);
  assert.deepEqual(toList(questions[0].buttons), ['Reload', 'Replace', 'Later']);
  await waitFor(async () => (await getNames(two)).includes('From one'), 'reload');
  assert.ok((await getNames(two)).includes('FromTwo'));
  await waitFor(() => statSync(file).mtimeMs !== mtimeMs, 'protocol.mat');
});

test('changed only in the other window: Later, then asked again only after a new change', async () => {
  const later = answerNext(one, 'Later');
  await openMenu(one);
  await waitFor(() => later.length > 0, 'question');
  assert.deepEqual(toList(later[0].buttons), ['Reload', 'Later']);
  await openMenu(one);
  await sleep(2500);
  assert.equal(one.take('question').length, 1, 'Only one question for this version');
  const reload = answerNext(one, 'Reload');
  await saved(() => rename(two, 'data', 'From one', 'Again'));
  await openMenu(one);
  await waitFor(() => reload.length > 0, 'question');
  await waitFor(async () => (await getNames(one)).includes('Again'), 'reload');
});

test('closing: the changes of both windows are in the file', { timeout: 120000 }, async () => {
  await saved(() => rename(one, 'data', 'Again', 'Name of one'));
  // Not saved yet when this window closes
  await rename(two, 'condition', 'FromTwo', 'NameOfTwo');
  const questions = answerNext(two, 'Reload');
  await two.quit();
  assert.equal(two.matlab.state, 'stopped');
  assert.equal(questions.length, 1);
  assert.deepEqual(toList(questions[0].buttons), ['Reload', 'Replace']);
  two = null;
  const last = answerNext(one, 'Reload');
  await openMenu(one);
  await waitFor(() => last.length > 0, 'question');
  await waitFor(async () => (await getNames(one)).includes('NameOfTwo'), 'reload');
  assert.ok((await getNames(one)).includes('Name of one'));
});
