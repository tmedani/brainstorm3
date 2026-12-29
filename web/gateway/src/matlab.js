// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { spawn } from 'node:child_process';
import { randomBytes, timingSafeEqual } from 'node:crypto';
import { EventEmitter } from 'node:events';
import { appendFileSync, chmodSync } from 'node:fs';
import net from 'node:net';
import path from 'node:path';
import { MessageReader, toLine } from './messages.js';

const PING_DELAY = 5000;       // MATLAB stops if it receives nothing during one minute
const QUIT_DELAY = 20000;      // Time given to MATLAB to close correctly
const OLD_DELAY = 120000;      // Time given to a MATLAB that lost its connection to save the work of the user
const HELLO_DELAY = 10000;     // Time given to a program that connects to say the secret
const HELLO_SIZE = 10000;      // Maximum size of this first message
const SAVE_DELAY = 30000;      // MATLAB saves the database when it has nothing to do
const RETRY_FACTOR = 10;       // The database could not be saved: the next try is 10 times later
const LOG_DELAY = 150;
const MAX_LOG = 200000;          // Messages of MATLAB for a page that opens later
const MAX_QUEUE = 20;            // Each page sends one command at a time, but the commands of the closed pages stay in the queue

const WAIT_MESSAGE = 'Brainstorm waits for the answer to a question.';

export class MatlabError extends Error {
  constructor(message, identifier) {
    super(message);
    this.identifier = identifier;
  }
}

/** Compares two secrets in a constant time. */
export function isSameSecret(a, b) {
  const bufA = Buffer.from(String(a));
  const bufB = Buffer.from(String(b));
  return bufA.length === bufB.length && timingSafeEqual(bufA, bufB);
}

const isRunning = (child) => child !== null && child.exitCode === null && child.signalCode === null;
// On Windows, matlab.exe only starts bin\win64\MATLAB.exe and waits for it: kill() would stop the first one only,
// and the real MATLAB would continue (computation, licence, files saved later). taskkill /T stops the whole tree.
export const killTree = (child, signal) => {
  // Program already finished: its number may belong to another program now
  if (!child || !isRunning(child)) return;
  if (process.platform === 'win32' && child.pid) {
    spawn('taskkill', ['/PID', String(child.pid), '/T', '/F'], { stdio: 'ignore', windowsHide: true }).on('error', () => child.kill(signal));
  } else {
    child.kill(signal);
  }
};

/**
 * @param {AbortSignal} signal Stops waiting
 * @returns {Promise<boolean>} False if the process is still running after this delay
 */
function waitExit(child, delay, signal) {
  return new Promise((resolve) => {
    const finish = () => {
      clearTimeout(timer);
      child.off('exit', finish);
      signal.removeEventListener('abort', finish);
      resolve(!isRunning(child));
    };
    const timer = setTimeout(finish, delay);
    child.once('exit', finish);
    signal.addEventListener('abort', finish);
  });
}

/**
 * Starts MATLAB and sends the commands one by one.
 *
 * Events: 'event' (object sent by MATLAB, or change of state)
 * States: 'starting', 'ready', 'busy', 'stopped', 'failed'
 */
export class Matlab extends EventEmitter {
  /**
   * @param {object} options
   * @param {string} options.brainstormDir  Folder of brainstorm.m
   * @param {string} options.matlab         MATLAB program
   * @param {boolean} [options.isLocal]     Same as "brainstorm web local"
   * @param {string} [options.home]         Other home folder, for the tests
   * @param {string} [options.logFile]      File for all the messages of MATLAB
   * @param {Function} [options.start]      Replaces MATLAB in the tests: (port, secret) => child process or null
   */
  constructor(options) {
    super();
    this.options = options;
    this.state = 'stopped';
    this.reason = '';
    this.log = '';
    this.newLog = '';
    this.logTimer = null;
    this.queue = [];
    this.current = null;
    this.lastId = 0;
    this.question = null;
    this.progress = null;
    this.server = null;
    this.socket = null;
    this.child = null;
    this.oldChild = null;
    this.waiting = null;
    this.nStarts = 0;
    this.killTimer = null;
    this.lastEnd = 0;
    this.lastSaved = 0;
    this.isSaving = false;
    this.isClosing = false;
    this.isForced = false;
  }

  // ===== START =====
  async start() {
    if (this.state !== 'stopped' && this.state !== 'failed') return;
    this.log = '';
    this.reason = '';
    const iStart = ++this.nStarts;
    if (isRunning(this.child)) this.oldChild = this.child;
    this.child = null;
    if (isRunning(this.oldChild) && !(await this.#waitOldChild(iStart))) return;
    this.#setState('starting');
    const secret = randomBytes(24).toString('hex');
    const server = net.createServer((socket) => this.#accept(socket, secret, server));
    this.server = server;
    await new Promise((resolve, reject) => {
      server.once('error', reject);
      server.listen(0, '127.0.0.1', resolve);
    });
    const port = server.address().port;
    const child = this.options.start ? this.options.start(port, secret) : this.#spawn(port, secret);
    this.child = child;
    if (!child) return;
    const { logFile } = this.options;
    const write = (data) => {
      try {
        if (logFile) appendFileSync(logFile, data, { mode: 0o600 });
      } catch {
        // The interface works without this file
      }
    };
    // The pages receive the messages together, a few times per second: some functions display a lot of text
    const addLog = (text) => {
      this.log = (this.log + text).slice(-MAX_LOG);
      this.newLog += text;
      this.logTimer ??= setTimeout(() => this.#sendLog(), LOG_DELAY);
      write(text);
    };
    if (logFile) {
      // Only for the user: it contains names of files. The file may exist already, with other permissions.
      write('');
      try {
        chmodSync(logFile, 0o600);
      } catch {
        console.log(`The other users of this computer may be able to read this file: ${logFile}`);
      }
    }
    for (const stream of [child.stdout, child.stderr]) {
      stream?.setEncoding('utf8');
      stream?.on('data', addLog);
    }
    child.once('error', (err) => {
      if (this.child === child) this.#lost(`MATLAB could not be started: ${err.message}`);
    });
    child.once('exit', () => {
      if (this.child === child) this.#lost('MATLAB stopped.');
    });
  }

  /**
   * The connection was lost, but MATLAB still works: it finishes its command, and then it saves the database.
   * Two MATLAB must not write the same files.
   * @returns {Promise<boolean>} True if the new MATLAB can start
   */
  async #waitOldChild(iStart) {
    this.reason = 'The previous MATLAB saves your work and stops. This can take one minute.';
    this.#setState('starting');
    this.waiting = new AbortController();
    const isStopped = await waitExit(this.oldChild, this.options.oldDelay ?? OLD_DELAY, this.waiting.signal);
    // The user closed Brainstorm during this time
    if (this.state !== 'starting' || this.nStarts !== iStart) return false;
    if (isStopped) {
      this.reason = '';
      this.emit('event', this.getState());
      return true;
    }
    this.#lost(`The previous MATLAB (process ${this.oldChild.pid}) is still working on your data. Wait until it stops, and then start again.`);
    return false;
  }

  #spawn(port, secret) {
    const { brainstormDir, matlab, isLocal, home } = this.options;
    const quote = (text) => `'${text.replaceAll("'", "''")}'`;
    const code = `cd(${quote(brainstormDir)}); brainstorm web${isLocal ? ' local' : ''}`;
    const env = { ...process.env, BST_WEB_PORT: String(port), BST_WEB_SECRET: secret };
    delete env.DISPLAY;
    if (home) env.BST_WEB_HOME = home;
    // -nojvm: the page replaces all the Java windows
    return spawn(matlab, ['-nojvm', '-batch', code], {
      cwd: path.dirname(brainstormDir),
      env,
      stdio: ['ignore', 'pipe', 'pipe'],
      windowsHide: true,
      // Ctrl+C in the terminal is sent to all the programs of the group: MATLAB would stop without saving
      detached: process.platform !== 'win32',
    });
  }

  // ===== CONNECTION =====
  #accept(socket, secret, server) {
    socket.setNoDelay(true);
    let isKnown = false;
    let size = 0;
    const helloTimer = setTimeout(() => socket.destroy(), this.options.helloDelay ?? HELLO_DELAY);
    const reader = new MessageReader((message, binary) => {
      if (!isKnown) {
        // Another program of this computer could connect to this port
        if (message.event !== 'hello' || !isSameSecret(message.secret, secret) || this.server !== server) {
          socket.destroy();
          return;
        }
        isKnown = true;
        clearTimeout(helloTimer);
        this.socket = socket;
        server.close();
        this.pingTimer = setInterval(() => this.#ping(), this.options.pingDelay ?? PING_DELAY);
        return;
      }
      this.#receive(message, binary);
    });
    socket.on('data', (chunk) => {
      size += chunk.length;
      if (!isKnown && size > HELLO_SIZE) {
        socket.destroy();
        return;
      }
      try {
        reader.push(chunk);
      } catch (err) {
        console.error('Message of MATLAB not understood:', err);
        socket.destroy();
      }
    });
    socket.on('error', () => {});
    socket.on('close', () => {
      clearTimeout(helloTimer);
      if (isKnown && this.socket === socket) this.#lost('The connection with MATLAB is lost.');
    });
  }

  #ping() {
    this.socket?.write(toLine({ id: 0, command: 'ping', params: {} }));
    // Once after the last command
    if (this.state === 'ready' && !this.isSaving && !this.question && this.lastSaved !== this.lastId && Date.now() - this.lastEnd > (this.options.saveDelay ?? SAVE_DELAY)) {
      this.lastSaved = this.lastId;
      this.isSaving = true;
      this.socket?.write(toLine({ id: 0, command: 'save', params: {} }));
    }
  }

  #receive(message, binary) {
    if (message.event === undefined) {
      const request = this.current;
      if (!request || request.id !== message.id) return;
      this.current = null;
      this.lastEnd = Date.now();
      // Command refused because MATLAB waits for an answer: the question is still open
      const isRefused = !message.ok && message.error.identifier === 'BstWeb:Wait';
      if (!isRefused) this.#closeQuestion();
      if (this.isQuitting && !this.isWorking()) this.#startKill();
      if (message.ok) request.resolve({ result: message.result, binary });
      else request.reject(new MatlabError(message.error.message, message.error.identifier));
      this.#next();
      return;
    }
    switch (message.event) {
      case 'ready':
        this.#setState('ready');
        this.#next();
        return;
      case 'failed':
        this.#lost(message.message);
        return;
      case 'saved':
        this.isSaving = false;
        // Disk full... Try again later, also when the user does nothing
        if (message.isOk === false) {
          this.lastSaved = -1;
          this.lastEnd = Date.now() + (RETRY_FACTOR - 1) * (this.options.saveDelay ?? SAVE_DELAY);
        }
        if (this.isQuitting && !this.isWorking()) this.#startKill();
        this.#next();
        return;
      case 'closing':
        // MATLAB finishes its command and saves the database: this can be long
        this.isClosing = true;
        // Brainstorm can also close by itself: "Reset Brainstorm" in the preferences
        this.isQuitting = true;
        for (const request of this.queue.splice(0)) request.reject(new MatlabError('Brainstorm is closing.', 'BstWeb:Stopped'));
        // MATLAB leaves its question when it closes (bst_web.m, Ask): the page must not keep this window
        this.#closeQuestion();
        if (!this.isForced) {
          clearTimeout(this.killTimer);
          this.killTimer = null;
        }
        return;
      case 'open':
        // The user canceled in "Save modifications?"
        this.isClosing = false;
        this.isQuitting = false;
        this.isForced = false;
        this.emit('open');
        this.#next();
        return;
      case 'closed':
        this.isClosing = false;
        this.#startKill();
        return;
      case 'progress':
        this.progress = message.isVisible ? message : null;
        break;
      case 'question':
        this.question = message;
        // The web browsers accept only 6 connections: the calls that wait must not block the answer of the user
        for (const request of this.queue.splice(0)) request.reject(new MatlabError(WAIT_MESSAGE, 'BstWeb:Wait'));
        this.emit('event', message, binary);
        this.answerWithoutPage();
        return;
      default:
        break;
    }
    this.emit('event', message, binary);
  }

  #sendLog() {
    clearTimeout(this.logTimer);
    this.logTimer = null;
    const text = this.newLog;
    this.newLog = '';
    if (text) this.emit('event', { event: 'log', text });
  }

  /** MATLAB stopped, was stopped, or does not answer anymore. */
  #lost(reason) {
    if (this.state === 'stopped' || this.state === 'failed') return;
    const isQuit = this.isQuitting === true;
    this.isQuitting = false;
    clearInterval(this.pingTimer);
    clearTimeout(this.killTimer);
    this.killTimer = null;
    this.isSaving = false;
    this.isClosing = false;
    this.isForced = false;
    this.server?.close();
    this.server = null;
    const socket = this.socket;
    this.socket = null;
    socket?.destroy();
    this.progress = null;
    this.#closeQuestion();
    this.reason = isQuit ? '' : reason;
    const requests = [...(this.current ? [this.current] : []), ...this.queue];
    this.current = null;
    this.queue = [];
    this.#setState(isQuit ? 'stopped' : 'failed');
    this.waiting?.abort();
    for (const request of requests) request.reject(new MatlabError(reason, 'BstWeb:Stopped'));
    this.emit('stopped');
  }

  // ===== COMMANDS =====
  /**
   * During a question, MATLAB cannot do anything else: error BstWeb:Wait, call again when the question is closed.
   * @returns {Promise<{result: any, binary: Buffer}>}
   */
  call(command, params, context) {
    if (this.state === 'stopped' || this.state === 'failed' || this.isQuitting) {
      return Promise.reject(new MatlabError('MATLAB is not running.', 'BstWeb:Stopped'));
    }
    if (this.question) return Promise.reject(new MatlabError(WAIT_MESSAGE, 'BstWeb:Wait'));
    if (this.queue.length >= MAX_QUEUE) return Promise.reject(new MatlabError('MATLAB is busy, and too many commands are waiting. Try again later.', 'BstWeb:Busy'));
    return new Promise((resolve, reject) => {
      this.queue.push({ id: ++this.lastId, command, params, context, resolve, reject });
      this.#next();
    });
  }

  #next() {
    // During the automatic save, MATLAB may ask a question: then, it reads only the answer
    if (this.current || !this.socket || this.state === 'starting' || this.isQuitting || this.isSaving || this.question) return;
    this.current = this.queue.shift() ?? null;
    if (this.current) {
      const { id, command, params, context } = this.current;
      this.socket.write(toLine({ id, command, params: params ?? {}, context }));
    }
    this.#setState(this.current ? 'busy' : 'ready');
  }

  /** Answer to a question of MATLAB: does not wait for the end of the current command. */
  answer(id, answer) {
    if (!this.question || this.question.id !== id || !this.socket) return false;
    this.socket.write(toLine({ id: 0, command: 'answer', params: { id, answer } }));
    this.#closeQuestion();
    this.#next();
    return true;
  }

  #closeQuestion() {
    if (!this.question) return;
    const { id } = this.question;
    this.question = null;
    this.emit('event', { event: 'question.closed', id });
  }

  // ===== STATE =====
  #setState(state) {
    if (state === this.state) return;
    this.state = state;
    this.emit('event', this.getState());
  }

  getState() {
    return { event: 'state', state: this.state, reason: this.reason, log: this.state === 'failed' ? this.log.slice(-3000) : '' };
  }

  /** Everything that a new page has to know. */
  getSnapshot() {
    // The rest of the messages is not sent two times
    this.#sendLog();
    return [this.getState(), ...(this.log ? [{ event: 'log', text: this.log, isAll: true }] : []), ...(this.progress ? [this.progress] : []), ...(this.question ? [this.question] : [])];
  }

  // ===== STOP =====
  /** MATLAB runs a command, or saves the database: maybe it writes a file. During a question, it only waits. */
  isWorking() {
    return this.isSaving || this.isClosing || (this.current !== null && this.question === null);
  }

  /**
   * Closes Brainstorm. MATLAB finishes its current command and saves the database, without any limit of time:
   * a file could be damaged. With isForced, MATLAB is interrupted.
   * @returns {Promise<boolean>} False if the user canceled: Brainstorm is still open
   */
  async quit({ isForced = false } = {}) {
    if (this.state === 'stopped' || this.state === 'failed') return true;
    const child = this.child;
    const stopped = new Promise((resolve) => {
      const finish = (isStopped) => {
        this.off('stopped', onStopped);
        this.off('open', onOpen);
        resolve(isStopped);
      };
      const onStopped = () => finish(true);
      const onOpen = () => finish(false);
      this.on('stopped', onStopped);
      this.on('open', onOpen);
    });
    if (!this.isQuitting) {
      this.isQuitting = true;
      this.socket?.write(toLine({ id: 0, command: 'quit', params: {} }));
      for (const request of this.queue.splice(0)) request.reject(new MatlabError('Brainstorm is closing.', 'BstWeb:Stopped'));
    }
    this.isForced ||= isForced;
    if (isForced && this.isWorking()) this.#kill();
    else if (!this.isWorking()) this.#startKill();
    if (!(await stopped)) return false;
    // The connection closes just before the end of the process
    if (child && child.exitCode === null && child.signalCode === null) {
      const killTimer = setTimeout(() => killTree(child, 'SIGKILL'), this.options.quitDelay ?? QUIT_DELAY);
      await new Promise((resolve) => child.once('exit', resolve));
      clearTimeout(killTimer);
    }
    return true;
  }

  /** Brainstorm closes or saves the database, and nobody can answer to "Save modifications?": the work of the user is saved. */
  answerWithoutPage() {
    if ((this.isClosing || this.isSaving) && this.question && this.options.hasPages?.() === false) this.answer(this.question.id, this.question.noAnswer ?? this.question.default ?? null);
  }

  /** MATLAB has nothing to do, but it may not answer anymore. */
  #startKill() {
    this.killTimer ??= setTimeout(() => this.#kill(), this.socket ? this.options.quitDelay ?? QUIT_DELAY : 0);
  }

  #kill() {
    killTree(this.child);
    this.#lost('MATLAB was stopped.');
  }
}
