// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { randomBytes } from 'node:crypto';
import { createReadStream } from 'node:fs';
import { mkdir, readdir, realpath, stat } from 'node:fs/promises';
import http from 'node:http';
import os from 'node:os';
import path from 'node:path';
import { toHead } from './messages.js';
import { isSameSecret } from './matlab.js';
import { getProof } from './open_file.js';
import { isSameUser } from './peer.js';

const MAX_REQUEST = 64 * 1024 * 1024;    // Pictures of the figures
const OPEN_DELAY = 2 * 60 * 1000;
const MAX_CODES = 10;
// The web browsers accept only 6 connections to the same address, and each page keeps one for the events
const MAX_PAGES = 4;
// Events that a page did not read yet: a page that does not read anymore is disconnected, it connects again when it can
const MAX_PENDING = 256 * 1024 * 1024;
const TYPES = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.ico': 'image/x-icon',
  '.json': 'application/json; charset=utf-8',
  '.woff2': 'font/woff2',
};
const SECURITY_HEADERS = {
  'Content-Security-Policy':
    "default-src 'self'; img-src 'self' data: blob:; style-src 'self' 'unsafe-inline'; object-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'",
  'X-Content-Type-Options': 'nosniff',
  'Referrer-Policy': 'no-referrer',
  'Cross-Origin-Resource-Policy': 'same-origin',
  'Cross-Origin-Opener-Policy': 'same-origin',
};

class HttpError extends Error {
  constructor(status, message) {
    super(message);
    this.status = status;
  }
}

/**
 * HTTP server for the page. Only the programs of this computer can connect to it, and only with the key.
 *
 * @param {object} options
 * @param {import('./matlab.js').Matlab} options.matlab
 * @param {string} options.key        Secret of this session
 * @param {string[]} options.commands Commands that the page can call
 * @param {string} options.pageDir    Folder of the page
 * @param {() => void} options.onQuit
 * @param {(socket: import('node:net').Socket) => boolean} [options.checkUser] For the tests
 */
export function createServer({ matlab, key, commands, pageDir, onQuit, maxPending = MAX_PENDING, checkUser = isSameUser }) {
  const known = new Set(commands);
  const pages = new Set();
  const root = path.resolve(pageDir);
  /** Code => end of its validity */
  const openCodes = new Map();

  const server = http.createServer(async (req, res) => {
    for (const [name, value] of Object.entries(SECURITY_HEADERS)) res.setHeader(name, value);
    try {
      // One time for each connection
      req.socket.isSameUser ??= checkUser(req.socket);
      if (!req.socket.isSameUser) throw new HttpError(403, 'This Brainstorm belongs to another user of this computer.');
      checkSender(req, server.address().port);
      const { pathname } = new URL(req.url, 'http://localhost');
      if (pathname === '/api/open') {
        requireMethod(req, 'POST');
        // Not identified yet
        const { code } = await readJson(req, 4096);
        const known = [...openCodes.keys()].find((value) => isSameSecret(code, value));
        const isValid = known !== undefined && Date.now() <= openCodes.get(known);
        openCodes.delete(known);
        if (!isValid) throw new HttpError(401, 'This link was already used, or it is too old. Start Brainstorm again.');
        sendJson(res, { key });
      } else if (pathname === '/api/link') {
        // The desktop version, or a second start: opens this page. Both show that they know the key, without sending it
        requireMethod(req, 'POST');
        const { nonce, proof } = await readJson(req, 4096);
        if (typeof nonce !== 'string' || !isSameSecret(proof, getProof(key, 'ask', nonce))) throw new HttpError(401, 'The key is not valid.');
        const code = server.createOpenCode();
        sendJson(res, { code, proof: getProof(key, 'answer', `${nonce}:${code}`) });
      } else if (pathname.startsWith('/api/')) {
        if (!isSameSecret(req.headers['x-brainstorm-key'] ?? '', key)) {
          throw new HttpError(401, 'The key of this page is not valid. Start Brainstorm again.');
        }
        await handleApi(req, res, pathname);
      } else {
        await sendFile(req, res, pathname);
      }
    } catch (err) {
      if (res.headersSent) {
        res.destroy();
        return;
      }
      const status = err instanceof HttpError ? err.status : 500;
      if (status === 500) console.error(err);
      res.writeHead(status, { 'Content-Type': 'application/json; charset=utf-8' });
      res.end(JSON.stringify({ ok: false, error: { message: err.message, identifier: '' } }));
    }
  });

  // ===== API =====
  async function handleApi(req, res, pathname) {
    if (pathname === '/api/events') {
      requireMethod(req, 'GET');
      if (pages.size >= MAX_PAGES) throw new HttpError(429, `Brainstorm is already open in ${MAX_PAGES} pages.`);
      res.writeHead(200, { 'Content-Type': 'application/octet-stream', 'Cache-Control': 'no-store' });
      for (const event of matlab.getSnapshot()) res.write(toHead(event));
      pages.add(res);
      res.on('close', () => {
        pages.delete(res);
        matlab.answerWithoutPage();
      });
      return;
    }
    requireMethod(req, 'POST');
    const body = await readJson(req);
    switch (pathname) {
      case '/api/call':
        await handleCall(res, body);
        return;
      case '/api/answer':
        sendJson(res, { ok: matlab.answer(body.id, body.answer ?? null) });
        return;
      case '/api/folder':
        sendJson(res, await listFolder(body.newName === undefined ? body.path : await createFolder(body.path, body.newName)));
        return;
      case '/api/restart':
        if (await matlab.quit({ isForced: body.isForced === true })) await matlab.start();
        sendJson(res, { ok: true });
        return;
      case '/api/quit':
        sendJson(res, { ok: true });
        onQuit(body.isForced === true);
        return;
      default:
        throw new HttpError(404, 'Unknown address.');
    }
  }

  async function handleCall(res, { command, params, context }) {
    if (!known.has(command)) throw new HttpError(400, `Unknown command: ${command}`);
    let answer;
    let binary = Buffer.alloc(0);
    try {
      const out = await matlab.call(command, params, context);
      answer = { ok: true, result: out.result };
      binary = out.binary;
    } catch (err) {
      answer = { ok: false, error: { message: err.message, identifier: err.identifier ?? '' } };
    }
    // The page was closed during the command
    if (res.destroyed) return;
    const head = toHead(answer);
    res.writeHead(200, { 'Content-Type': 'application/octet-stream', 'Content-Length': head.length + binary.length, 'Cache-Control': 'no-store' });
    // Two parts: the binary data can be large, they are not copied
    res.write(head);
    res.end(binary);
  }

  // ===== PAGE =====
  async function sendFile(req, res, pathname) {
    requireMethod(req, 'GET');
    let name;
    try {
      name = decodeURIComponent(pathname);
    } catch {
      throw new HttpError(400, 'Address not valid.');
    }
    const file = path.resolve(root, '.' + (name === '/' ? '/index.html' : name));
    if (!file.startsWith(root + path.sep) || name.includes('\0')) throw new HttpError(404, 'File not found.');
    // A link could give a file of another folder
    const [info, realRoot, realFile] = await Promise.all([stat(file), realpath(root), realpath(file)]).catch(() => []);
    if (!info?.isFile() || !realFile.startsWith(realRoot + path.sep)) throw new HttpError(404, 'File not found.');
    const isVersioned = name.startsWith('/assets/');
    res.writeHead(200, {
      'Content-Type': TYPES[path.extname(file)] ?? 'application/octet-stream',
      'Content-Length': info.size,
      'Cache-Control': isVersioned ? 'max-age=31536000, immutable' : 'no-cache',
    });
    createReadStream(file).on('error', () => res.destroy()).pipe(res);
  }

  // Same format as the answers: JSON, and then event.bytes bytes of binary data
  function sendEvent(event, binary) {
    const head = toHead(event);
    for (const res of pages) {
      if (res.writableLength > maxPending) {
        res.destroy();
        continue;
      }
      res.write(head);
      if (binary?.length) res.write(binary);
    }
  }
  matlab.on('event', sendEvent);
  // Keeps the connection open, and detects the pages that were closed
  const timer = setInterval(() => sendEvent({ event: 'ping' }), 15000);
  timer.unref();
  server.on('close', () => {
    clearInterval(timer);
    matlab.off('event', sendEvent);
  });
  server.countPages = () => pages.size;
  /**
   * Code that gives the key only once. The other users of the computer can read the address of the page
   * in the list of programs, when the web browser starts: the key itself must not be there.
   */
  server.createOpenCode = () => {
    // The last ones only
    for (const [code, end] of openCodes) if (Date.now() > end || openCodes.size >= MAX_CODES) openCodes.delete(code);
    const code = randomBytes(24).toString('hex');
    openCodes.set(code, Date.now() + OPEN_DELAY);
    return code;
  };
  return server;
}

/** Button "New folder" of the selection of files. */
async function createFolder(parent, name) {
  const text = typeof name === 'string' ? name.trim() : '';
  if (typeof parent !== 'string' || !path.isAbsolute(parent)) throw new HttpError(400, 'Folder not valid.');
  if (!text || text === '.' || text === '..' || /[\\/:*?"<>|\0]/.test(text)) throw new HttpError(400, 'This name is not valid for a folder.');
  const folder = path.join(parent, text);
  try {
    await mkdir(folder);
  } catch (err) {
    throw new HttpError(400, err.code === 'EEXIST' ? 'This folder already exists.' : `The folder cannot be created: ${err.message}`);
  }
  return folder;
}

/**
 * Content of a folder, for the selection of files: MATLAB cannot answer while it waits for the user.
 * If the folder does not exist, its first parent that exists is used.
 */
async function listFolder(name) {
  let folder = path.resolve(typeof name === 'string' && name !== '' ? name : os.homedir());
  for (;;) {
    const list = await readdir(folder, { withFileTypes: true }).catch((err) => err);
    const parent = path.dirname(folder);
    if (Array.isArray(list)) {
      const entries = await Promise.all(list.map(async (entry) => ({
        name: entry.name,
        isFolder: entry.isSymbolicLink()
          ? await stat(path.join(folder, entry.name)).then((info) => info.isDirectory(), () => false)
          : entry.isDirectory(),
      })));
      entries.sort((a, b) => b.isFolder - a.isFolder || a.name.localeCompare(b.name, undefined, { numeric: true }));
      return { path: folder, parent: parent === folder ? null : parent, separator: path.sep, entries };
    }
    if (parent === folder || !['ENOENT', 'ENOTDIR'].includes(list.code)) {
      throw new HttpError(404, `Could not read this folder: ${folder}`);
    }
    folder = parent;
  }
}

/** Refuses the requests of other web sites (DNS rebinding, cross-site requests). */
function checkSender(req, port) {
  const names = [`127.0.0.1:${port}`, `localhost:${port}`];
  if (!names.includes(req.headers.host)) throw new HttpError(403, 'Address not accepted.');
  const { origin } = req.headers;
  if (origin !== undefined && !names.some((name) => origin === `http://${name}`)) {
    throw new HttpError(403, 'This web site cannot use Brainstorm.');
  }
}

function requireMethod(req, method) {
  if (req.method !== method) throw new HttpError(405, 'Method not accepted.');
}

async function readJson(req, maxLength = MAX_REQUEST) {
  if (!(req.headers['content-type'] ?? '').startsWith('application/json')) throw new HttpError(415, 'JSON expected.');
  const chunks = [];
  let length = 0;
  for await (const chunk of req) {
    length += chunk.length;
    if (length > maxLength) throw new HttpError(413, 'Request too large.');
    chunks.push(chunk);
  }
  try {
    const body = JSON.parse(Buffer.concat(chunks).toString('utf8') || '{}');
    if (body === null || typeof body !== 'object') throw new Error();
    return body;
  } catch {
    throw new HttpError(400, 'JSON not valid.');
  }
}

function sendJson(res, value) {
  res.writeHead(200, { 'Content-Type': 'application/json; charset=utf-8', 'Cache-Control': 'no-store' });
  res.end(JSON.stringify(value));
}
