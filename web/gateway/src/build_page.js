// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// The page (web/client/dist) is not in the source code: it is built at the first start, and again when the source changed.
// Usage: node web/gateway/src/build_page.js [--stamp]
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { existsSync, lstatSync, readdirSync, readFileSync, statSync, writeFileSync } from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { startAlone } from './open_file.js';

const CLIENT_DIR = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..', 'client');
// Relative to web/client
const SOURCES = ['index.html', 'package.json', 'package-lock.json', 'tsconfig.json', 'vite.config.ts', 'public', 'src', '../../doc/logo_splash.gif'];
const NODE_VERSION = [20, 19];

const readJson = (file) => JSON.parse(readFileSync(file, 'utf8'));
const getStampFile = (clientDir) => path.join(clientDir, 'dist', 'source.txt');

/** Number that changes with the content of the source files. */
export function getSourceHash(clientDir) {
  const hash = createHash('sha256');
  const add = (name) => {
    const file = path.join(clientDir, name);
    if (!existsSync(file) || name.endsWith('.test.ts')) return;
    if (statSync(file).isDirectory()) readdirSync(file).sort().forEach((n) => add(`${name}/${n}`));
    else hash.update(`${name}\0`).update(readFileSync(file)).update('\0');
  };
  SOURCES.forEach(add);
  return hash.digest('hex');
}

/** 'ok', 'missing' or 'old' */
export function getPageState(clientDir) {
  if (!existsSync(path.join(clientDir, 'dist', 'index.html'))) return 'missing';
  // Package for the users: the page without its source code
  if (!existsSync(path.join(clientDir, 'src'))) return 'ok';
  const file = getStampFile(clientDir);
  return existsSync(file) && readFileSync(file, 'utf8').trim() === getSourceHash(clientDir) ? 'ok' : 'old';
}

/** The packages of package-lock.json are installed, in the same versions. */
export function isInstalled(clientDir) {
  const file = path.join(clientDir, 'node_modules', '.package-lock.json');
  if (!existsSync(file)) return false;
  const installed = readJson(file).packages;
  return Object.entries(readJson(path.join(clientDir, 'package-lock.json')).packages)
    .every(([name, { version, optional }]) => name === '' || optional || installed[name]?.version === version);
}

function runNpm(clientDir, args) {
  // One line of text, in a shell: on Windows, npm is a .cmd file
  const { status, stdout, stderr } = spawnSync(`npm ${args}`, { cwd: clientDir, shell: true, encoding: 'utf8', env: { ...process.env, CI: '1', NO_COLOR: '1' } });
  const text = `${stdout ?? ''}${stderr ?? ''}`.trim().slice(-3000);
  if (status !== 0) throw new Error(`npm ${args}\n${text}`);
  return text;
}

/** Builds the page if necessary. Error only if there is no page at all. */
export function buildPage({ clientDir = CLIENT_DIR, run = runNpm, log = console.log, version = process.versions.node } = {}) {
  const state = getPageState(clientDir);
  if (state === 'ok') return;
  log(state === 'missing' ? 'BST> First start: building the page of the web interface...' : 'BST> The source code changed: building the page of the web interface again...');
  try {
    const [major, minor] = version.split('.').map(Number);
    if (major < NODE_VERSION[0] || (major === NODE_VERSION[0] && minor < NODE_VERSION[1])) throw new Error(`Node.js ${NODE_VERSION.join('.')} or more recent is needed, this one is ${version}.`);
    if (!isInstalled(clientDir)) {
      // npm would delete the packages of the other folder
      const packages = path.join(clientDir, 'node_modules');
      if (lstatSync(packages, { throwIfNoEntry: false })?.isSymbolicLink()) throw new Error(`The packages of the page changed, and this folder is a link: delete the link, and start again.\n${packages}`);
      log('BST> Downloading the packages of the page (Internet connection needed, only once)...');
      const text = run(clientDir, 'ci --ignore-scripts --no-audit --no-fund');
      // Without Internet, some versions of npm stop with an error message, but with the status of a success
      if (!isInstalled(clientDir)) throw new Error(`The packages could not be downloaded.\n${text}`);
    }
    run(clientDir, 'run build');
    log('BST> The page is ready.');
  } catch (err) {
    if (!existsSync(path.join(clientDir, 'dist', 'index.html'))) {
      throw new Error(`The page of the web interface could not be built. Check the Internet connection and the installation of Node.js, and start again.\n\n${err.message}`);
    }
    log(`BST> Warning: the new page could not be built, the old one is used. Some functions may not work.\n${err.message}`);
  }
}

const BUILD_DELAY = 20 * 60000;

/** Several users, or several windows, can use the same installation of Brainstorm: only one of them builds the page. */
export async function buildPageAlone(options = {}) {
  const { clientDir = CLIENT_DIR, log = console.log } = options;
  if (getPageState(clientDir) === 'ok') return;
  // The folder can be shared by several computers, and the download of the packages can be long
  await startAlone(clientDir, () => buildPage(options), { log, what: 'The page of the web interface is built', unknownDelay: BUILD_DELAY });
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  // After "npm run build": remember the source code of this page
  if (process.argv[2] === '--stamp') writeFileSync(getStampFile(CLIENT_DIR), getSourceHash(CLIENT_DIR) + '\n');
  else {
    try {
      await buildPageAlone();
    } catch (err) {
      console.error(err.message);
      process.exitCode = 1;
    }
  }
}
