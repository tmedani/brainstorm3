// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/**
 * Tests the lessons of web/DEVELOP.md: copies Brainstorm to a temporary folder, applies the code of the manual, builds the page,
 * and uses the result in a web browser (e2e/lessons.test.js). Your copy of Brainstorm is not changed.
 *
 * Usage: node web/tests/lessons.js [--apply <folder>]
 *   --apply <folder> : only copy Brainstorm to this new folder with the code of all the lessons, to look at it or to try it
 * Same environment variables as the other tests: see web/README.md
 */
import { execFileSync, spawnSync } from 'node:child_process';
import { copyFileSync, cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, symlinkSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';

const ROOT = fileURLToPath(new URL('../../', import.meta.url));
const { values: { apply } } = parseArgs({ options: { apply: { type: 'string' } } });

/** The blocks "bash" with cp, and the blocks "diff", in the order of the manual */
export function readLessons(text) {
  const lessons = text.slice(text.indexOf('### Lesson 1.'), text.indexOf('<a name="controls">'));
  return [...lessons.matchAll(/^```(bash|diff)\n([\s\S]*?)^```$/gm)].map(([, kind, code]) => ({ kind, code }))
    .filter(({ kind, code }) => kind === 'diff' || code.startsWith('cp '));
}

/** Applies a block "diff". Some files of Brainstorm have the ends of line of Windows, but not the manual */
export function applyDiff(folder, diff) {
  const isWindows = (name) => existsSync(path.join(folder, name)) && readFileSync(path.join(folder, name), 'latin1').includes('\r\n');
  let eol = '';
  const patch = diff.split('\n').map((line) => {
    if (line.startsWith('--- ')) eol = line.startsWith('--- a/') && isWindows(line.slice(6)) ? '\r' : '';
    return /^[ +-]/.test(line) && !/^(---|\+\+\+) /.test(line) ? line + eol : line;
  }).join('\n');
  // Outside of any git repository: the paths are relative to the folder
  execFileSync('git', ['apply', '--whitespace=nowarn', '-'], { cwd: folder, input: patch, env: { ...process.env, GIT_CEILING_DIRECTORIES: path.dirname(folder) }, stdio: ['pipe', 'inherit', 'inherit'] });
}

const folder = apply ? path.resolve(apply) : mkdtempSync(path.join(tmpdir(), 'bst_lessons_'));
if (apply) {
  if (existsSync(folder)) throw new Error(`This folder already exists: ${folder}`);
  mkdirSync(folder, { recursive: true });
}
try {
  const names = execFileSync('git', ['ls-files', '-z', '--cached', '--others', '--exclude-standard'], { cwd: ROOT, encoding: 'utf8', maxBuffer: 1e8 }).split('\0').filter((name) => name && existsSync(ROOT + name));
  for (const name of names) {
    mkdirSync(path.dirname(path.join(folder, name)), { recursive: true });
    cpSync(ROOT + name, path.join(folder, name));
  }
  let nBlocks = 0;
  for (const { kind, code } of readLessons(readFileSync(path.join(folder, 'web', 'DEVELOP.md'), 'utf8').replaceAll('\r', ''))) {
    nBlocks++;
    if (kind === 'diff') applyDiff(folder, code);
    else {
      for (const [, from, to] of code.matchAll(/^cp (\S+) (\S+)$/gm)) {
        mkdirSync(path.dirname(path.join(folder, to)), { recursive: true });
        copyFileSync(path.join(folder, from), path.join(folder, to));
      }
    }
  }
  console.log(`${nBlocks} blocks of code of DEVELOP.md applied`);
  // Same packages and same anatomy template as this copy of Brainstorm: no download
  for (const name of ['web/client/node_modules', 'defaults/anatomy']) {
    if (existsSync(ROOT + name) && !existsSync(path.join(folder, name))) symlinkSync(path.resolve(ROOT, name), path.join(folder, name), 'junction');
  }
  execFileSync(process.execPath, [path.join(folder, 'web', 'gateway', 'src', 'build_page.js')], { stdio: 'inherit' });
  if (apply) console.log(`Start it with: node ${path.join(folder, 'web', 'gateway', 'src', 'main.js')} --local --home <new folder>`);
  else process.exitCode = spawnSync(process.execPath, ['--test', '--test-reporter=spec', path.join(folder, 'web', 'tests', 'e2e', 'lessons.test.js')], { stdio: 'inherit' }).status ?? 1;
} finally {
  // The folder that this script created. The packages and the template are links: they are not deleted
  if (!apply) rmSync(folder, { recursive: true, force: true });
}
