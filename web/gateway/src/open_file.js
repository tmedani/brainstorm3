// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { mkdirSync, readFileSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import path from 'node:path';

// In the folder .brainstorm, while the page is open: address and key of the page. Also read by bst_web_open.m (desktop version)
const FILE = 'web_is_open.json';
const PORT_FILE = 'web_port.json';
const ASK_DELAY = 2000;

function read(folder) {
  try {
    const content = JSON.parse(readFileSync(path.join(folder, FILE), 'utf8'));
    return Number.isInteger(content.port) && typeof content.key === 'string' ? content : null;
  } catch {
    return null;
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
  writeFileSync(temporary, JSON.stringify({ port, key, pid: process.pid, started: new Date().toISOString() }), { mode: 0o600 });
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
  if (!content) return null;
  const url = `http://127.0.0.1:${content.port}`;
  try {
    const res = await fetch(`${url}/api/link`, {
      method: 'POST', body: '{}', headers: { 'Content-Type': 'application/json', 'X-Brainstorm-Key': content.key }, signal: AbortSignal.timeout(ASK_DELAY),
    });
    const { code } = await res.json();
    return res.ok && /^[0-9a-f]+$/.test(code) ? `${url}/#open=${code}` : null;
  } catch {
    return null;
  }
}
