// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { spawn } from 'node:child_process';
import { randomBytes, timingSafeEqual } from 'node:crypto';
import { EventEmitter } from 'node:events';
import net from 'node:net';
import path from 'node:path';
import { MessageReader, toLine } from './messages.js';

const PING_DELAY = 5000;       // MATLAB stops if it receives nothing during one minute
const QUIT_DELAY = 20000;      // Time given to MATLAB to close correctly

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
   * @param {Function} [options.start]      Replaces MATLAB in the tests: (port, secret) => child process or null
   */
  constructor(options) {
    super();
    this.options = options;
    this.state = 'stopped';
    this.reason = '';
    this.log = '';
    this.queue = [];
    this.current = null;
    this.lastId = 0;
    this.question = null;
    this.progress = null;
    this.server = null;
    this.socket = null;
    this.child = null;
  }

  // ===== START =====
  async start() {
    if (this.state !== 'stopped' && this.state !== 'failed') return;
    this.log = '';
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
    const addLog = (data) => {
      this.log = (this.log + data.toString()).slice(-20000);
    };
    child.stdout?.on('data', addLog);
    child.stderr?.on('data', addLog);
    child.once('error', (err) => {
      if (this.child === child) this.#lost(`MATLAB could not be started: ${err.message}`);
    });
    child.once('exit', () => {
      if (this.child === child) this.#lost('MATLAB stopped.');
    });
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
    });
  }

  // ===== CONNECTION =====
  #accept(socket, secret, server) {
    socket.setNoDelay(true);
    let isKnown = false;
    const reader = new MessageReader((message, binary) => {
      if (!isKnown) {
        // Another program of this computer could connect to this port
        if (message.event !== 'hello' || !isSameSecret(message.secret, secret) || this.server !== server) {
          socket.destroy();
          return;
        }
        isKnown = true;
        this.socket = socket;
        server.close();
        this.pingTimer = setInterval(() => socket.write(toLine({ id: 0, command: 'ping', params: {} })), PING_DELAY);
        return;
      }
      this.#receive(message, binary);
    });
    socket.on('data', (chunk) => {
      try {
        reader.push(chunk);
      } catch (err) {
        console.error('Message of MATLAB not understood:', err);
        socket.destroy();
      }
    });
    socket.on('error', () => {});
    socket.on('close', () => {
      if (isKnown && this.socket === socket) this.#lost('The connection with MATLAB is lost.');
    });
  }

  #receive(message, binary) {
    if (message.event === undefined) {
      const request = this.current;
      if (!request || request.id !== message.id) return;
      this.current = null;
      this.#closeQuestion();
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
      case 'progress':
        this.progress = message.isVisible ? message : null;
        break;
      case 'question':
        this.question = message;
        // The web browsers accept only 6 connections: the calls that wait must not block the answer of the user
        for (const request of this.queue.splice(0)) request.reject(new MatlabError(WAIT_MESSAGE, 'BstWeb:Wait'));
        break;
      default:
        break;
    }
    this.emit('event', message);
  }

  /** MATLAB stopped, was stopped, or does not answer anymore. */
  #lost(reason) {
    if (this.state === 'stopped' || this.state === 'failed') return;
    const isQuit = this.isQuitting === true;
    this.isQuitting = false;
    clearInterval(this.pingTimer);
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
    for (const request of requests) request.reject(new MatlabError(reason, 'BstWeb:Stopped'));
    this.emit('stopped');
  }

  // ===== COMMANDS =====
  /**
   * During a question, MATLAB cannot do anything else: error BstWeb:Wait, call again when the question is closed.
   * @returns {Promise<{result: any, binary: Buffer}>}
   */
  call(command, params) {
    if (this.state === 'stopped' || this.state === 'failed' || this.isQuitting) {
      return Promise.reject(new MatlabError('MATLAB is not running.', 'BstWeb:Stopped'));
    }
    if (this.question) return Promise.reject(new MatlabError(WAIT_MESSAGE, 'BstWeb:Wait'));
    return new Promise((resolve, reject) => {
      this.queue.push({ id: ++this.lastId, command, params, resolve, reject });
      this.#next();
    });
  }

  #next() {
    if (this.current || !this.socket || this.state === 'starting') return;
    this.current = this.queue.shift() ?? null;
    if (this.current) {
      const { id, command, params } = this.current;
      this.socket.write(toLine({ id, command, params: params ?? {} }));
    }
    this.#setState(this.current ? 'busy' : 'ready');
  }

  /** Answer to a question of MATLAB: does not wait for the end of the current command. */
  answer(id, answer) {
    if (!this.question || this.question.id !== id || !this.socket) return false;
    this.socket.write(toLine({ id: 0, command: 'answer', params: { id, answer } }));
    this.#closeQuestion();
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
    return [this.getState(), ...(this.progress ? [this.progress] : []), ...(this.question ? [this.question] : [])];
  }

  // ===== STOP =====
  /** Closes Brainstorm. The process is stopped if it does not answer. */
  async quit() {
    if (this.state === 'stopped' || this.state === 'failed') return;
    const child = this.child;
    this.isQuitting = true;
    const stopped = new Promise((resolve) => this.once('stopped', resolve));
    this.socket?.write(toLine({ id: 0, command: 'quit', params: {} }));
    const timer = setTimeout(() => {
      child?.kill();
      this.#lost('MATLAB was stopped.');
    }, this.socket ? this.options.quitDelay ?? QUIT_DELAY : 0);
    await stopped;
    clearTimeout(timer);
    // The connection closes just before the end of the process
    if (child && child.exitCode === null && child.signalCode === null) {
      const killTimer = setTimeout(() => child.kill('SIGKILL'), this.options.quitDelay ?? QUIT_DELAY);
      await new Promise((resolve) => child.once('exit', resolve));
      clearTimeout(killTimer);
    }
  }
}
