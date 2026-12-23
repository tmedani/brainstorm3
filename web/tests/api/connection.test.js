// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

// Tests of the messages of MATLAB, without Brainstorm: see web/README.md
import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import net from 'node:net';
import path from 'node:path';
import { test } from 'node:test';
import { fileURLToPath } from 'node:url';
import { MessageReader } from '../../gateway/src/messages.js';

const testDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const brainstormDir = path.resolve(testDir, '..', '..');

test('messages of MATLAB: header and arrays, connection that breaks in the middle of a message', { timeout: 120000 }, async () => {
  const received = [];
  const server = net.createServer((socket) => {
    const reader = new MessageReader((message, binary) => {
      received.push({ message, binary });
      // The next message starts, and then the connection breaks
      socket.once('data', () => socket.destroy());
    });
    socket.on('data', (chunk) => reader.push(chunk));
    socket.on('error', () => {});
  });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  const code = `addpath('${path.join(testDir, 'matlab')}'); test_connection('${brainstormDir}', ${server.address().port})`;
  const child = spawn(process.env.BST_TEST_MATLAB ?? 'matlab', ['-nojvm', '-batch', code], { stdio: ['ignore', 'pipe', 'pipe'] });
  let text = '';
  child.stdout.on('data', (data) => (text += data));
  child.stderr.on('data', (data) => (text += data));
  const status = await new Promise((resolve) => child.on('close', resolve));
  server.close();
  assert.equal(status, 0, text);
  assert.match(text, /test_connection: OK/);
  assert.equal(received.length, 1);
  const { message, binary } = received[0];
  const read = (Type, { offset, size }) => [...new Type(binary.buffer.slice(binary.byteOffset + offset, binary.byteOffset + offset + size[0] * size[1] * Type.BYTES_PER_ELEMENT))];
  assert.equal(message.id, 1);
  assert.deepEqual(read(Float32Array, message.values.binary), [1.5, 0, -2, 4]);
  assert.deepEqual(read(Uint8Array, message.list.binary), [1, 2, 3, 4, 5, 6, 7, 8]);
});
