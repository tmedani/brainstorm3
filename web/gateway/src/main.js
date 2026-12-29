#!/usr/bin/env node
// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { spawn } from 'node:child_process';
import { randomBytes } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { homedir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { buildPageAlone } from './build_page.js';
import { watchIdle } from './idle.js';
import { Matlab } from './matlab.js';
import { findOpen, listen, removeOpenFile, startAlone, writeOpenFile } from './open_file.js';
import { createServer } from './server.js';

const HELP = `Brainstorm in a web browser

Usage: node web/gateway/src/main.js [options]

  --matlab <file>   MATLAB program (default: matlab)
  --port <number>   Port of the page (default: the same as at the last start, if it is free)
  --local           Use the local database, in the folder .brainstorm
  --home <folder>   Other home folder: it contains the folder .brainstorm
  --no-open         Do not open the web browser
  --keep            Do not stop when all the pages are closed
  --new             Start another Brainstorm, also if it is already open in the web browser
  --quiet           Do not display the messages of MATLAB
  --background      Ctrl+C and the end of the terminal do not stop Brainstorm: used by "brainstorm web"
  --log <file>      Write all the messages of MATLAB in this file, to report a problem
  --help            This text
`;
const IDLE_MINUTES = 10;

const { values: options } = parseArgs({
  options: {
    matlab: { type: 'string', default: 'matlab' },
    port: { type: 'string', default: '0' },
    local: { type: 'boolean', default: false },
    home: { type: 'string' },
    log: { type: 'string' },
    'no-open': { type: 'boolean', default: false },
    keep: { type: 'boolean', default: false },
    new: { type: 'boolean', default: false },
    background: { type: 'boolean', default: false },
    quiet: { type: 'boolean', default: false },
    help: { type: 'boolean', default: false },
  },
});
if (options.help) {
  console.log(HELP);
  process.exit(0);
}

// Same folder as bst_get('BrainstormUserDir'). MATLAB starts in another folder: the address must be complete
const home = options.home && path.resolve(options.home);
const userDir = path.join(home ?? homedir(), '.brainstorm');
const webDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');
const brainstormDir = path.dirname(webDir);
const pageDir = path.join(webDir, 'client', 'dist');
const key = randomBytes(24).toString('hex');
const matlab = new Matlab({ brainstormDir, matlab: options.matlab, isLocal: options.local, home, logFile: options.log, hasPages: () => server.countPages() > 0 });
const commands = Object.keys(JSON.parse(readFileSync(path.join(webDir, 'contract', 'commands.json'), 'utf8')));
const server = createServer({ matlab, key, commands, pageDir, onQuit: stop });

const link = await startAlone(userDir, async () => {
  const other = options.new ? null : await findOpen(userDir);
  if (other) return other;
  // Not before: a page that is open uses these files
  try {
    await buildPageAlone();
  } catch (err) {
    console.error(err.message);
    process.exitCode = 1;
    return null;
  }
  // A port that is not a number would be ignored without any message
  if (options.port !== undefined && !(Number.isInteger(Number(options.port)) && Number(options.port) >= 0 && Number(options.port) <= 65535)) {
    console.error(`Invalid port: ${options.port}`);
    process.exitCode = 1;
    return null;
  }
  try {
    await listen(server, userDir, Number(options.port));
  } catch (err) {
    console.error(err.code === 'EADDRINUSE' ? `The port ${options.port} is already used.` : err.message);
    process.exitCode = 1;
    return null;
  }
  try {
    writeOpenFile(userDir, { port: server.address().port, key });
  } catch (err) {
    console.log(`The desktop version cannot know that Brainstorm is open in the web browser: ${err.message}`);
  }
  return null;
});
if (process.exitCode === 1) process.exit();
if (link) {
  console.log(`Brainstorm is already open in the web browser: ${options['no-open'] ? `open this page: ${link}` : 'its page opens again.'}`);
  if (!options['no-open']) openBrowser(link);
  process.exit(0);
}
server.on('error', (err) => console.error(err.message));
// The key is after "#": the browser never sends it in the address
const url = `http://127.0.0.1:${server.address().port}/`;
console.log(`Brainstorm: ${url}#key=${key}`);
if (!options['no-open']) openBrowser(`${url}#open=${server.createOpenCode()}`);
matlab.start();
process.on('exit', () => removeOpenFile(userDir, key));
if (!options.quiet) matlab.on('event', ({ event, text }) => event === 'log' && process.stdout.write(text));

// Stop when all the pages are closed: MATLAB uses memory and a license. A question without any page does not count as work.
if (!options.keep) {
  watchIdle({
    isUsed: () => server.countPages() > 0 || matlab.isWorking(),
    delay: IDLE_MINUTES * 60000,
    onIdle: () => {
      console.log(`No page is open since ${IDLE_MINUTES} minutes: Brainstorm stops.`);
      stop();
    },
  });
}

let isStopping = false;
/** Waits for the end of the current command, MATLAB may be writing a file. With isForced: does not wait. */
async function stop(isForced = false) {
  if (!isStopping && !isForced && matlab.isWorking()) {
    console.log('Brainstorm stops at the end of the computation. To stop now: Ctrl+C again.');
  }
  isStopping = true;
  if (!(await matlab.quit({ isForced }))) {
    isStopping = false;
    return;
  }
  server.closeAllConnections();
  server.close();
  console.log('Brainstorm is closed.');
  process.exit(0);
}
// Started by the function brainstorm.m: Ctrl+C in this other MATLAB, or closing it, is not for the web version
process.on('SIGINT', () => !options.background && stop(isStopping));
process.on('SIGTERM', () => stop(isStopping));
// The terminal was closed: nobody reads the messages anymore, and Brainstorm closes correctly
process.on('SIGHUP', () => !options.background && stop());
for (const stream of [process.stdout, process.stderr]) stream.on('error', () => {});

function openBrowser(url) {
  const [program, args] =
    process.platform === 'win32' ? ['rundll32', ['url.dll,FileProtocolHandler', url]]
    : process.platform === 'darwin' ? ['open', [url]]
    : ['xdg-open', [url]];
  const child = spawn(program, args, { stdio: 'ignore', detached: true });
  child.on('error', () => console.log('The web browser could not be started. Open the address above.'));
  child.unref();
}
