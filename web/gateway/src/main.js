#!/usr/bin/env node
// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { spawn } from 'node:child_process';
import { randomBytes } from 'node:crypto';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { buildPage } from './build_page.js';
import { watchIdle } from './idle.js';
import { Matlab } from './matlab.js';
import { createServer } from './server.js';

const HELP = `Brainstorm in a web browser

Usage: node web/gateway/src/main.js [options]

  --matlab <file>   MATLAB program (default: matlab)
  --port <number>   Port of the page (default: a free port)
  --local           Use the local database, in the folder .brainstorm
  --home <folder>   Other home folder, for the tests
  --no-open         Do not open the web browser
  --keep            Do not stop when all the pages are closed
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
    help: { type: 'boolean', default: false },
  },
});
if (options.help) {
  console.log(HELP);
  process.exit(0);
}

const webDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');
const brainstormDir = path.dirname(webDir);
const pageDir = path.join(webDir, 'client', 'dist');
try {
  buildPage();
} catch (err) {
  console.error(err.message);
  process.exit(1);
}

const key = randomBytes(24).toString('hex');
const matlab = new Matlab({ brainstormDir, matlab: options.matlab, isLocal: options.local, home: options.home, logFile: options.log, hasPages: () => server.countPages() > 0 });
const commands = Object.keys(JSON.parse(readFileSync(path.join(webDir, 'contract', 'commands.json'), 'utf8')));
const server = createServer({ matlab, key, commands, pageDir, onQuit: stop });

server.on('error', (err) => {
  console.error(err.code === 'EADDRINUSE' ? `The port ${options.port} is already used.` : err.message);
  process.exit(1);
});
server.listen(Number(options.port), '127.0.0.1', () => {
  // The key is after "#": the browser never sends it in the address
  const url = `http://127.0.0.1:${server.address().port}/`;
  console.log(`Brainstorm: ${url}#key=${key}`);
  if (!options['no-open']) openBrowser(`${url}#open=${server.createOpenCode()}`);
  matlab.start();
});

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
  process.exit(0);
}
process.on('SIGINT', () => stop(isStopping));
process.on('SIGTERM', () => stop(isStopping));

function openBrowser(url) {
  const [program, args] =
    process.platform === 'win32' ? ['rundll32', ['url.dll,FileProtocolHandler', url]]
    : process.platform === 'darwin' ? ['open', [url]]
    : ['xdg-open', [url]];
  const child = spawn(program, args, { stdio: 'ignore', detached: true });
  child.on('error', () => console.log('The web browser could not be started. Open the address above.'));
  child.unref();
}
