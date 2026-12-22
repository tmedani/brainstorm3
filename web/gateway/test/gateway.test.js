import assert from 'node:assert/strict';
import { mkdirSync, mkdtempSync, writeFileSync } from 'node:fs';
import http from 'node:http';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { after, test } from 'node:test';
import { Matlab } from '../src/matlab.js';
import { MessageReader, toBody, toLine } from '../src/messages.js';
import { createServer } from '../src/server.js';
import { fakeMatlab } from './fake_matlab.js';

const KEY = 'test-key';
const opened = [];

async function open(commands, setup = {}) {
  const fake = Object.assign(fakeMatlab(commands), setup);
  const matlab = new Matlab({ start: fake.start, quitDelay: 200 });
  const pageDir = mkdtempSync(path.join(tmpdir(), 'bst-page-'));
  writeFileSync(path.join(pageDir, 'index.html'), '<p>page</p>');
  writeFileSync(path.join(path.dirname(pageDir), 'secret.txt'), 'secret');
  const server = createServer({ matlab, key: KEY, commands: ['echo', 'slow', 'ask', 'fail', 'array'], pageDir, onQuit: () => {} });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  opened.push({ server, matlab });
  await matlab.start();
  const { port } = server.address();
  return { fake, matlab, server, port, url: `http://127.0.0.1:${port}` };
}
after(async () => {
  for (const { server, matlab } of opened) {
    await matlab.quit();
    server.closeAllConnections();
    server.close();
  }
});

const post = (url, body, headers = {}) =>
  fetch(url, { method: 'POST', headers: { 'Content-Type': 'application/json', 'X-Brainstorm-Key': KEY, ...headers }, body: JSON.stringify(body) });

async function call(url, command, params) {
  const buffer = Buffer.from(await (await post(`${url}/api/call`, { command, params })).arrayBuffer());
  const length = buffer.readUInt32LE(0);
  return { ...JSON.parse(buffer.subarray(4, 4 + length).toString('utf8')), binary: buffer.subarray(Math.ceil((4 + length) / 8) * 8) };
}

/** Reads the events until the test is true. */
async function readEvents(url, isLast) {
  const controller = new AbortController();
  const res = await fetch(`${url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: controller.signal });
  const events = [];
  let text = '';
  for await (const chunk of res.body) {
    text += Buffer.from(chunk).toString('utf8');
    const lines = text.split('\n');
    text = lines.pop();
    for (const line of lines) events.push(JSON.parse(line));
    if (events.some(isLast)) break;
  }
  controller.abort();
  return events;
}

/** Request with any header: fetch() does not accept to change Host. */
const rawGet = (port, target, headers) =>
  new Promise((resolve, reject) => {
    http.get({ host: '127.0.0.1', port, path: target, headers }, (res) => {
      let text = '';
      res.on('data', (chunk) => (text += chunk));
      res.on('end', () => resolve({ status: res.statusCode, text }));
    }).on('error', reject);
  });

test('messages: lines and binary data cut anywhere', () => {
  const bytes = Buffer.from([1, 10, 2, 10, 3]);
  const all = Buffer.concat([Buffer.from('{"id":1,"bytes":5}\n'), bytes, Buffer.from('{"event":"é"}\n{"event":"b"}\n')]);
  for (let size = 1; size <= all.length; size++) {
    const out = [];
    const reader = new MessageReader((message, binary) => out.push([message, [...binary]]));
    for (let i = 0; i < all.length; i += size) reader.push(all.subarray(i, i + size));
    assert.deepEqual(out, [[{ id: 1, bytes: 5 }, [1, 10, 2, 10, 3]], [{ event: 'é' }, []], [{ event: 'b' }, []]]);
  }
});

test('messages: the lines for MATLAB contain only ASCII', () => {
  const line = toLine({ name: 'Moyenne "été" 😀\n' });
  assert.match(line, /^[\x20-\x7e]*\n$/);
  assert.deepEqual(JSON.parse(line), { name: 'Moyenne "été" 😀\n' });
});

test('messages: the binary data start at a multiple of 8', () => {
  for (const name of ['', 'a', 'ab', 'é', 'abcdefg']) {
    const body = toBody({ name }, Buffer.from([7]));
    assert.equal((body.length - 1) % 8, 0);
    assert.equal(body.at(-1), 7);
  }
});

test('security: key, address, other web site, command, method, file', async () => {
  const { port, url } = await open();
  assert.equal((await post(`${url}/api/call`, { command: 'echo' }, { 'X-Brainstorm-Key': 'wrong' })).status, 401);
  assert.equal((await fetch(`${url}/api/events`)).status, 401);
  assert.equal((await rawGet(port, '/', { Host: 'evil.example' })).status, 403);
  assert.equal((await rawGet(port, '/', { Host: `localhost:${port}` })).status, 200);
  assert.equal((await post(`${url}/api/call`, { command: 'echo' }, { Origin: 'http://evil.example' })).status, 403);
  assert.equal((await post(`${url}/api/call`, { command: 'eval' })).status, 400);
  assert.equal((await post(`${url}/api/call`, { command: 'constructor' })).status, 400);
  assert.equal((await fetch(`${url}/api/call`, { headers: { 'X-Brainstorm-Key': KEY } })).status, 405);
  assert.equal((await post(`${url}/api/call`, {}, { 'Content-Type': 'text/plain' })).status, 415);
  for (const target of ['/../secret.txt', '/%2e%2e/secret.txt', '/..%2fsecret.txt', '/%00', '/%zz', '/none.js']) {
    const res = await rawGet(port, target, { Host: `127.0.0.1:${port}` });
    assert.ok([400, 404].includes(res.status), target);
    assert.ok(!res.text.includes('secret\n'));
  }
  const page = await fetch(url);
  assert.equal(await page.text(), '<p>page</p>');
  assert.match(page.headers.get('content-security-policy'), /default-src 'self'/);
});

test('security: the link of the web browser works only once', async () => {
  const { url, server } = await open();
  assert.equal((await post(`${url}/api/open`, { code: 'null' })).status, 401);
  const code = server.createOpenCode();
  assert.equal((await post(`${url}/api/open`, { code: 'wrong' })).status, 401);
  assert.deepEqual(await (await post(`${url}/api/open`, { code })).json(), { key: KEY });
  assert.equal((await post(`${url}/api/open`, { code })).status, 401);
});

test('security: another program cannot replace MATLAB', async () => {
  const { matlab, fake } = await open({}, { secret: 'wrong' });
  await new Promise((resolve) => fake.socket.once('close', resolve));
  assert.equal(matlab.socket, null);
  assert.equal(matlab.state, 'starting');
});

test('commands: values, text, errors, binary data', async () => {
  const values = Buffer.from(new Float32Array([1.5, -2, NaN]).buffer);
  const { url } = await open({
    fail: () => ({ result: new Error('File “été” <b>not found</b>') }),
    array: () => ({ result: { size: [1, 3] }, bytes: values }),
  });
  assert.deepEqual((await call(url, 'echo', { name: 'é "<b>" 😀', list: ['a'] })).result, { name: 'é "<b>" 😀', list: ['a'] });
  const failed = await call(url, 'fail');
  assert.equal(failed.ok, false);
  assert.equal(failed.error.message, 'File “été” <b>not found</b>');
  assert.deepEqual((await call(url, 'array')).binary, values);
});

test('commands: one after the other, in the same order', async () => {
  let running = 0;
  const { url, fake } = await open({
    slow: async (params) => {
      assert.equal(++running, 1);
      await new Promise((resolve) => setTimeout(resolve, 10));
      running--;
      return { result: params };
    },
  });
  const results = await Promise.all([1, 2, 3, 4].map((n) => call(url, 'slow', { n })));
  assert.deepEqual(results.map((r) => r.result.n), [1, 2, 3, 4]);
  assert.deepEqual(fake.received.map((r) => r.params.n), [1, 2, 3, 4]);
});

test('commands: a command sent during the start waits', async () => {
  const { url, fake } = await open({}, { isSlow: true });
  const answer = call(url, 'echo', { n: 1 });
  await new Promise((resolve) => setTimeout(resolve, 50));
  assert.equal(fake.received.length, 0);
  fake.send({ event: 'ready' });
  assert.equal((await answer).result.n, 1);
});

test('question: answered during a command, shown again after a reload, closed once', async () => {
  const { url, fake } = await open({
    ask: async (params, fakeMatlabProcess) => {
      fakeMatlabProcess.send({ event: 'progress', isVisible: true, text: 'Computing' });
      fakeMatlabProcess.send({ event: 'question', id: 7, message: 'Delete?' });
      while (fakeMatlabProcess.answers.length === 0) await new Promise((resolve) => setTimeout(resolve, 5));
      return { result: { answer: fakeMatlabProcess.answers[0].answer } };
    },
  });
  const answer = call(url, 'ask');
  await readEvents(url, (e) => e.event === 'question');
  // Second page: the question and the progress are still there
  const events = await readEvents(url, (e) => e.event === 'question');
  assert.deepEqual(events.map((e) => e.event), ['state', 'progress', 'question']);
  assert.equal(events[0].state, 'busy');
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 6, answer: 'Yes' })).json(), { ok: false });
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 7, answer: 'Yes' })).json(), { ok: true });
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 7, answer: 'No' })).json(), { ok: false });
  assert.equal((await answer).result.answer, 'Yes');
  assert.equal(fake.answers.length, 1);
});

test('question: the other commands do not keep a connection, not more than 4 pages', async () => {
  const { url, fake, server } = await open({
    ask: async (params, fakeMatlabProcess) => {
      await new Promise((resolve) => setTimeout(resolve, 50));
      fakeMatlabProcess.send({ event: 'question', id: 1, message: 'Delete?' });
      while (fakeMatlabProcess.answers.length === 0) await new Promise((resolve) => setTimeout(resolve, 5));
      return { result: {} };
    },
  });
  const asked = call(url, 'ask');
  // One waits before the question, the other one arrives after it
  const before = await call(url, 'echo');
  const later = await call(url, 'echo');
  assert.deepEqual([before.error.identifier, later.error.identifier], ['BstWeb:Wait', 'BstWeb:Wait']);
  await post(`${url}/api/answer`, { id: 1, answer: 'Yes' });
  assert.equal((await asked).ok, true);
  assert.equal((await call(url, 'echo', { n: 1 })).result.n, 1);
  assert.deepEqual(fake.received.map((r) => r.command), ['ask', 'echo']);

  const controllers = [];
  const openPage = async () => {
    const controller = new AbortController();
    const res = await fetch(`${url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: controller.signal });
    if (res.ok) controllers.push(controller);
    return res.status;
  };
  assert.deepEqual([await openPage(), await openPage(), await openPage(), await openPage(), await openPage()], [200, 200, 200, 200, 429]);
  controllers[0].abort();
  while (server.countPages() > 3) await new Promise((resolve) => setTimeout(resolve, 5));
  assert.equal(await openPage(), 200);
  controllers.forEach((c) => c.abort());
});

test('MATLAB stops during a command: no request waits, and it can start again', async () => {
  const { url, matlab } = await open({
    slow: async (params, fakeMatlabProcess) => {
      if (!fakeMatlabProcess.isSecond) fakeMatlabProcess.socket.destroy();
      return { result: params };
    },
  });
  const [first, second] = await Promise.all([call(url, 'slow', { n: 1 }), call(url, 'echo', { n: 2 })]);
  assert.equal(first.ok, false);
  assert.equal(first.error.identifier, 'BstWeb:Stopped');
  assert.equal(second.ok, false);
  assert.equal(matlab.state, 'failed');
  assert.equal((await call(url, 'echo')).ok, false);
  assert.deepEqual(await (await post(`${url}/api/restart`, {})).json(), { ok: true });
  assert.equal((await call(url, 'echo', { n: 3 })).result.n, 3);
});

test('folders: content, and first parent that exists', async () => {
  const { url } = await open();
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-folder-'));
  writeFileSync(path.join(folder, 'b.mat'), '');
  mkdirSync(path.join(folder, 'z'));
  const list = await (await post(`${url}/api/folder`, { path: path.join(folder, 'none', 'file.mat') })).json();
  assert.equal(list.path, folder);
  assert.deepEqual(list.entries, [{ name: 'z', isFolder: true }, { name: 'b.mat', isFolder: false }]);
  assert.equal((await fetch(`${url}/api/folder`, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: '{}' })).status, 401);
});

test('quit', async () => {
  const { matlab } = await open();
  await matlab.quit();
  assert.equal(matlab.state, 'stopped');
  await assert.rejects(matlab.call('echo'), /not running/);
});
