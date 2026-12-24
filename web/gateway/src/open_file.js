// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { createHmac, randomBytes } from 'node:crypto';
import { mkdirSync, readFileSync, renameSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { hostname } from 'node:os';
import path from 'node:path';
import { isSameSecret } from './matlab.js';

// In the folder .brainstorm, while the page is open: address and key of the page. Also read by bst_web_open.m (desktop version)
const FILE = 'web_is_open.json';
const PORT_FILE = 'web_port.json';
const LOCK_FILE = 'web_start.lock';
const ASK_DELAY = 2000;
// Lock without a known owner, and lock of a program that is running. The first start downloads and builds the page: with a slow
// connection, this can be long. The second limit is only for another program that received the number of a program that stopped.
const UNKNOWN_DELAY = 30000;
const START_DELAY = 3 * 3600000;

function read(folder) {
  try {
    const content = JSON.parse(readFileSync(path.join(folder, FILE), 'utf8'));
    return Number.isInteger(content.port) && typeof content.key === 'string' ? content : null;
  } catch {
    return null;
  }
}

/** Shows that a program knows the key, without sending it. Also in bst_web_open.m */
export const getProof = (key, kind, text) => createHmac('sha256', key).update(`${kind}:${text}`).digest('hex');

function isRunning(pid) {
  try {
    return process.kill(pid, 0);
  } catch (err) {
    // Program of another user
    return err.code === 'EPERM';
  }
}

/** Deletes the lock of a start that stopped, only if it is still the same one: another program can have the lock now. */
function removeOldLock(file, text) {
  const guard = `${file}.old`;
  try {
    writeFileSync(guard, '', { flag: 'wx' });
  } catch {
    // Another program does this now, or it was stopped at this moment
    try {
      if (Date.now() - statSync(guard).mtimeMs > UNKNOWN_DELAY) rmSync(guard, { force: true });
    } catch { /* Already deleted */ }
    return;
  }
  try {
    if (readFileSync(file, 'utf8') === text) rmSync(file, { force: true });
  } catch { /* Already deleted */ } finally {
    rmSync(guard, { force: true });
  }
}

function isOldLock(file, text, unknownDelay) {
  let owner = null;
  try {
    owner = JSON.parse(text);
  } catch { /* The other program writes it now, or it was stopped at this moment */ }
  const isHere = owner !== null && owner.host === hostname();
  if (isHere && !isRunning(owner.pid)) return true;
  return Date.now() - statSync(file).mtimeMs > (isHere ? START_DELAY : unknownDelay);
}

/** Two starts at the same moment: the second one waits, and then finds the page of the first one. */
export async function startAlone(folder, start, { log = console.log, messageDelay = 3000, what = 'Brainstorm is starting', unknownDelay = UNKNOWN_DELAY } = {}) {
  const file = path.join(folder, LOCK_FILE);
  const text = JSON.stringify({ pid: process.pid, host: hostname(), id: randomBytes(8).toString('hex') });
  const begin = Date.now();
  let hasMessage = false;
  let isLocked = false;
  while (!isLocked) {
    try {
      mkdirSync(folder, { recursive: true });
      writeFileSync(file, text, { flag: 'wx' });
      isLocked = true;
    } catch (err) {
      // Folder that cannot be written: start without this protection
      if (err.code !== 'EEXIST') break;
      try {
        const other = readFileSync(file, 'utf8');
        if (isOldLock(file, other, unknownDelay)) removeOldLock(file, other);
      } catch { /* The other program deleted it now */ }
      if (!hasMessage && Date.now() - begin > messageDelay) {
        hasMessage = true;
        log(`${what} in another window: waiting... If this is not correct, delete this file: ${file}`);
      }
      await new Promise((resolve) => setTimeout(resolve, 50 + 50 * Math.random()));
    }
  }
  try {
    return await start();
  } finally {
    try {
      if (isLocked && readFileSync(file, 'utf8') === text) rmSync(file, { force: true });
    } catch { /* Already deleted */ }
  }
}

/**
 * Same port as at the last start: the web browser keeps the settings of the page (colors, 3D quality, size of the panels) for one address.
 * @param {number} port Port selected by the user, or 0: the usual port, or another one if it is used
 */
export async function listen(server, folder, port) {
  const tryPort = (n) => new Promise((resolve, reject) => {
    server.once('error', reject);
    server.listen(n, '127.0.0.1', () => {
      server.off('error', reject);
      resolve();
    });
  });
  if (port) return tryPort(port);
  const file = path.join(folder, PORT_FILE);
  let usual = 0;
  try {
    usual = JSON.parse(readFileSync(file, 'utf8')).port;
  } catch { /* First start */ }
  if (Number.isInteger(usual) && usual > 1023 && usual < 65536) {
    try {
      return await tryPort(usual);
    } catch {
      return tryPort(0);
    }
  }
  await tryPort(0);
  try {
    mkdirSync(folder, { recursive: true });
    writeFileSync(file, JSON.stringify({ port: server.address().port }));
  } catch { /* Another port at the next start */ }
}

/** The key gives access to Brainstorm: only the user can read this file. */
export function writeOpenFile(folder, { port, key }) {
  mkdirSync(folder, { recursive: true });
  const file = path.join(folder, FILE);
  const temporary = `${file}.${process.pid}`;
  rmSync(temporary, { force: true });
  writeFileSync(temporary, JSON.stringify({ port, key, pid: process.pid, host: hostname(), started: new Date().toISOString() }), { mode: 0o600 });
  renameSync(temporary, file);
}

/** Not if another Brainstorm wrote this file after. */
export function removeOpenFile(folder, key) {
  if (read(folder)?.key === key) rmSync(path.join(folder, FILE), { force: true });
}

/**
 * Brainstorm that is already open in a web browser, with the same folder .brainstorm.
 * @returns {Promise<string | null>} Link that opens its page, only one time. Null if there is none, or if it was not closed correctly
 */
export async function findOpen(folder) {
  const content = read(folder);
  // Home folder used by several computers: this page is on another one
  if (!content || (content.host && content.host !== hostname()) || (content.pid && !isRunning(content.pid))) return null;
  const url = `http://127.0.0.1:${content.port}`;
  // Another program can use this port now: it does not receive the key, and its answer is refused
  const nonce = randomBytes(16).toString('hex');
  try {
    const res = await fetch(`${url}/api/link`, {
      method: 'POST', body: JSON.stringify({ nonce, proof: getProof(content.key, 'ask', nonce) }), headers: { 'Content-Type': 'application/json' }, signal: AbortSignal.timeout(ASK_DELAY),
    });
    const { code, proof } = await res.json();
    return res.ok && /^[0-9a-f]+$/.test(code) && isSameSecret(proof, getProof(content.key, 'answer', `${nonce}:${code}`)) ? `${url}/#open=${code}` : null;
  } catch {
    return null;
  }
}
