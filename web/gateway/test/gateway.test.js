import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { EventEmitter } from 'node:events';
import { existsSync, mkdirSync, mkdtempSync, readFileSync, realpathSync, rmSync, statSync, symlinkSync, utimesSync, writeFileSync } from 'node:fs';
import http from 'node:http';
import net from 'node:net';
import { hostname, tmpdir } from 'node:os';
import path from 'node:path';
import { PassThrough } from 'node:stream';
import { after, test } from 'node:test';
import { fileURLToPath } from 'node:url';
import { buildPage, buildPageAlone, getPageState, getSourceHash } from '../src/build_page.js';
import { watchIdle } from '../src/idle.js';
import { Matlab } from '../src/matlab.js';
import { MessageReader, toHead, toLine } from '../src/messages.js';
import { findOpen, getProof, listen, removeOpenFile, startAlone, writeOpenFile } from '../src/open_file.js';
import { findOwner, isSameUser } from '../src/peer.js';
import { createServer } from '../src/server.js';
import { fakeMatlab } from './fake_matlab.js';

const KEY = 'test-key';
const opened = [];

async function open(commands, setup = {}) {
  const fake = Object.assign(fakeMatlab(commands), setup);
  const matlab = new Matlab({ start: fake.start, quitDelay: 200, helloDelay: 100, ...setup.options });
  const pageDir = mkdtempSync(path.join(tmpdir(), 'bst-page-'));
  writeFileSync(path.join(pageDir, 'index.html'), '<p>page</p>');
  writeFileSync(path.join(path.dirname(pageDir), 'secret.txt'), 'secret');
  // Windows: only the administrators can create links
  if (process.platform !== 'win32') symlinkSync('../secret.txt', path.join(pageDir, 'link.txt'));
  const server = createServer({ matlab, key: KEY, commands: ['echo', 'slow', 'ask', 'fail', 'array'], pageDir, onQuit: () => {}, maxPending: setup.maxPending, checkUser: setup.checkUser });
  matlab.options.hasPages = () => server.countPages() > 0;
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

async function waitState(matlab, state) {
  for (let i = 0; i < 200 && matlab.state !== state; i++) await new Promise((resolve) => setTimeout(resolve, 10));
  assert.equal(matlab.state, state);
}

async function waitFor(isTrue) {
  for (let i = 0; i < 200 && !isTrue(); i++) await new Promise((resolve) => setTimeout(resolve, 5));
  assert.ok(isTrue());
}

const post = (url, body, headers = {}) =>
  fetch(url, { method: 'POST', headers: { 'Content-Type': 'application/json', 'X-Brainstorm-Key': KEY, ...headers }, body: JSON.stringify(body) });

async function call(url, command, params, context) {
  const buffer = Buffer.from(await (await post(`${url}/api/call`, { command, params, context })).arrayBuffer());
  const length = buffer.readUInt32LE(0);
  return { ...JSON.parse(buffer.subarray(4, 4 + length).toString('utf8')), binary: buffer.subarray(Math.ceil((4 + length) / 8) * 8) };
}

/** Reads the events until the test is true. */
async function readEvents(url, isLast) {
  const controller = new AbortController();
  const res = await fetch(`${url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: controller.signal });
  const events = [];
  let buffer = Buffer.alloc(0);
  for await (const chunk of res.body) {
    buffer = Buffer.concat([buffer, chunk]);
    while (buffer.length >= 4) {
      const length = buffer.readUInt32LE(0);
      const start = Math.ceil((4 + length) / 8) * 8;
      if (buffer.length < start) break;
      const event = JSON.parse(buffer.subarray(4, 4 + length).toString('utf8'));
      const end = start + (event.bytes ?? 0);
      if (buffer.length < end) break;
      events.push(event.bytes ? { ...event, binary: buffer.subarray(start, end) } : event);
      buffer = buffer.subarray(end);
    }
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

test('page: built at the first start and when the source changes, the old page is used if the build fails', () => {
  const dir = path.join(mkdtempSync(path.join(tmpdir(), 'bst-client-')), 'web', 'client');
  const write = (name, text) => {
    mkdirSync(path.dirname(path.join(dir, name)), { recursive: true });
    writeFileSync(path.join(dir, name), text);
  };
  let lockVersion = '1.0.0';
  const lock = (version) => JSON.stringify({ packages: { '': {}, 'node_modules/a': { version }, 'node_modules/other-system': { version: '1.0.0', optional: true } } });
  write('src/main.tsx', 'one');
  write('package-lock.json', lock(lockVersion));
  const calls = [];
  const logs = [];
  let isOffline = false;
  let isSilent = false;
  const run = (clientDir, args) => {
    calls.push(args.split(' ')[0]);
    if (isOffline) throw new Error('No Internet');
    if (isSilent) return 'npm error Exit handler never called!';
    if (args.startsWith('ci')) write('node_modules/.package-lock.json', JSON.stringify({ packages: { 'node_modules/a': { version: lockVersion } } }));
    else {
      write('dist/index.html', 'page');
      write('dist/source.txt', getSourceHash(clientDir));
    }
  };
  const start = (version = '26.13.1') => {
    calls.length = 0;
    logs.length = 0;
    buildPage({ clientDir: dir, run, log: (text) => logs.push(text), version });
    return calls.join();
  };
  isOffline = true;
  assert.throws(() => start(), /could not be built[^]*No Internet/);
  isOffline = false;
  isSilent = true;
  assert.throws(() => start(), /could not be downloaded[^]*never called/);
  isSilent = false;
  assert.throws(() => start('20.18.0'), /Node.js 20.19/);
  assert.equal(start(), 'ci,run');
  assert.equal(start(), '');
  assert.deepEqual(logs, []);
  write('src/new.test.ts', 'the tests are not in the page');
  assert.equal(start(), '');
  write('src/main.tsx', 'two');
  assert.equal(getPageState(dir), 'old');
  isOffline = true;
  assert.equal(start(), 'run');
  assert.match(logs.at(-1), /the old one is used/);
  isOffline = false;
  assert.equal(start(), 'run');
  // Other version of a package
  lockVersion = '2.0.0';
  write('package-lock.json', lock(lockVersion));
  assert.equal(start(), 'ci,run');
  // Package for the users, without the source code
  rmSync(path.join(dir, 'src'), { recursive: true });
  assert.equal(start(), '');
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
    const head = toHead({ name });
    assert.equal(head.length % 8, 0);
    assert.deepEqual(JSON.parse(head.subarray(4, 4 + head.readUInt32LE(0)).toString('utf8')), { name });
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
  for (const target of ['/../secret.txt', '/%2e%2e/secret.txt', '/..%2fsecret.txt', '/%00', '/%zz', '/none.js', '/link.txt']) {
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

test('commands: the queue has a limit, the pages that were closed can leave commands in it', async () => {
  let isBusy = true;
  const { url, matlab } = await open({ slow: async () => {
    while (isBusy) await new Promise((resolve) => setTimeout(resolve, 5));
    return { result: 'done' };
  } });
  const slow = call(url, 'slow');
  while (!matlab.isWorking()) await new Promise((resolve) => setTimeout(resolve, 5));
  let nRefused = 0;
  const answers = Array.from({ length: 30 }, () => call(url, 'echo').then((answer) => {
    if (!answer.ok) nRefused++;
    return answer;
  }));
  while (nRefused < 10) await new Promise((resolve) => setTimeout(resolve, 5));
  isBusy = false;
  assert.equal((await slow).result, 'done');
  const list = await Promise.all(answers);
  assert.equal(list.filter((a) => a.ok).length, 20);
  assert.deepEqual(new Set(list.filter((a) => !a.ok).map((a) => a.error.identifier)), new Set(['BstWeb:Busy']));
  assert.equal((await call(url, 'echo', { n: 1 })).result.n, 1);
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
  const { url, fake, matlab } = await open({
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
  // Without any page, a question does not keep MATLAB open
  assert.equal(matlab.isWorking(), false);
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 6, answer: 'Yes' })).json(), { ok: false });
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 7, answer: 'Yes' })).json(), { ok: true });
  assert.deepEqual(await (await post(`${url}/api/answer`, { id: 7, answer: 'No' })).json(), { ok: false });
  assert.equal((await answer).result.answer, 'Yes');
  assert.equal(fake.answers.length, 1);
});

test('no page is open: Brainstorm stops, even during a question, but not during a computation', async () => {
  let isBusy = true;
  const commands = {
    slow: async () => {
      while (isBusy) await new Promise((resolve) => setTimeout(resolve, 5));
      return { result: 'done' };
    },
    ask: async (params, fake) => {
      fake.isAsking = true;
      fake.send({ event: 'question', id: 1, type: 'confirm' });
      while (fake.isAsking) await new Promise((resolve) => setTimeout(resolve, 5));
      return { result: new Error('Brainstorm is closing.') };
    },
  };
  const { url, fake, matlab, server } = await open(commands);
  let nCalls = 0;
  const stopped = new Promise((resolve) => watchIdle({
    isUsed: () => server.countPages() > 0 || matlab.isWorking(),
    delay: 100,
    interval: 10,
    onIdle: () => {
      nCalls++;
      resolve(matlab.quit());
    },
  }));
  const slow = call(url, 'slow');
  await new Promise((resolve) => setTimeout(resolve, 300));
  assert.equal(nCalls, 0, 'Computation');
  const controller = new AbortController();
  await fetch(`${url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: controller.signal });
  isBusy = false;
  await slow;
  const asked = call(url, 'ask');
  await new Promise((resolve) => setTimeout(resolve, 300));
  assert.equal(nCalls, 0, 'One page');
  controller.abort();
  await stopped;
  assert.ok(fake.isSaved);
  assert.equal((await asked).error.message, 'Brainstorm is closing.');
  await new Promise((resolve) => setTimeout(resolve, 150));
  assert.ok(nCalls >= 1);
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

test('events: the binary data follow their event', async () => {
  const { url, fake, server } = await open();
  const events = readEvents(url, (e) => e.event === 'last');
  while (server.countPages() < 1) await new Promise((resolve) => setTimeout(resolve, 5));
  const bytes = Buffer.from(new Float64Array([1.5, -2]).buffer);
  fake.send({ event: 'draw', number: 1, bytes: bytes.length }, bytes);
  fake.send({ event: 'draw', number: 2, bytes: 0 });
  fake.send({ event: 'last' });
  const drawings = (await events).filter((e) => e.event === 'draw');
  assert.deepEqual(drawings.map((e) => e.number), [1, 2]);
  assert.deepEqual(drawings[0].binary, bytes);
});

test('events: a page that does not read them is disconnected, the other one continues', async () => {
  const { url, port, matlab, server } = await open({}, { maxPending: 4 * 1024 * 1024 });
  const blocked = net.connect(port, '127.0.0.1');
  blocked.on('error', () => {});
  blocked.write(`GET /api/events HTTP/1.1\r\nHost: 127.0.0.1:${port}\r\nX-Brainstorm-Key: ${KEY}\r\n\r\n`);
  blocked.pause();
  const last = readEvents(url, (e) => e.event === 'last');
  while (server.countPages() < 2) await new Promise((resolve) => setTimeout(resolve, 5));
  const text = 'x'.repeat(1024 * 1024);
  for (let i = 0; i < 40; i++) {
    matlab.emit('event', { event: 'text', i, text });
    await new Promise((resolve) => setTimeout(resolve, 10));
  }
  assert.equal(server.countPages(), 1);
  matlab.emit('event', { event: 'last' });
  assert.deepEqual((await last).filter((e) => e.event === 'text').map((e) => e.i), Array.from({ length: 40 }, (_, i) => i));
  blocked.destroy();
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
  const create = (newName) => post(`${url}/api/folder`, { path: folder, newName });
  const created = await (await create('brainstorm_db')).json();
  assert.deepEqual([created.path, created.entries], [path.join(folder, 'brainstorm_db'), []]);
  for (const wrong of ['brainstorm_db', '', ' ', '..', '../x', 'a/b', 'a\\b', 3, null]) assert.equal((await create(wrong)).status, 400, String(wrong));
  assert.equal((await fetch(`${url}/api/folder`, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: '{}' })).status, 401);
});

test('quit and restart: MATLAB finishes its command, except if the user stops it', async () => {
  let isDone = false;
  const commands = { slow: async () => {
    await new Promise((resolve) => setTimeout(resolve, 600));
    isDone = true;
    return { result: 'saved' };
  } };
  // Longer than the time given to MATLAB to close: 200 ms
  const first = await open(commands);
  const answer = call(first.url, 'slow');
  const waiting = call(first.url, 'echo');
  await new Promise((resolve) => setTimeout(resolve, 50));
  assert.deepEqual(await (await post(`${first.url}/api/restart`, {})).json(), { ok: true });
  assert.ok(isDone);
  assert.equal((await answer).result, 'saved');
  assert.equal((await waiting).error.identifier, 'BstWeb:Stopped');
  assert.equal((await call(first.url, 'echo', { n: 1 })).result.n, 1);

  isDone = false;
  const second = await open(commands);
  const stopped = call(second.url, 'slow');
  await new Promise((resolve) => setTimeout(resolve, 50));
  void post(`${second.url}/api/restart`, {});
  await new Promise((resolve) => setTimeout(resolve, 50));
  assert.deepEqual(await (await post(`${second.url}/api/restart`, { isForced: true })).json(), { ok: true });
  assert.ok(!isDone);
  assert.equal((await stopped).error.identifier, 'BstWeb:Stopped');

  // MATLAB has nothing to do but does not answer
  const third = await open({}, { isBlocked: true });
  await third.matlab.quit();
  assert.equal(third.matlab.state, 'stopped');
});

test('quit: MATLAB has the time to save the database', async () => {
  // All the delays are longer than the time given to MATLAB to close: 200 ms
  const slowExit = await open({}, { exitTime: 500 });
  await call(slowExit.url, 'echo');
  await slowExit.matlab.quit();
  assert.ok(slowExit.fake.isSaved);

  const slowSave = await open({}, { saveTime: 500, options: { saveDelay: 20, pingDelay: 20 } });
  await call(slowSave.url, 'echo');
  await new Promise((resolve) => setTimeout(resolve, 100));
  assert.ok(slowSave.matlab.isWorking());
  await slowSave.matlab.quit();
  assert.equal(slowSave.fake.saves, 1);
  assert.ok(slowSave.fake.isSaved);

  // During a question
  const commands = { ask: async (params, fake) => {
    fake.isAsking = true;
    fake.send({ event: 'question', id: 1, type: 'confirm' });
    while (fake.isAsking) await new Promise((resolve) => setTimeout(resolve, 5));
    return { result: new Error('Brainstorm is closing.') };
  } };
  const asking = await open(commands, { exitTime: 500 });
  const askEvents = [];
  asking.matlab.on('event', (event) => askEvents.push(event));
  const answer = call(asking.url, 'ask');
  await new Promise((resolve) => setTimeout(resolve, 50));
  await asking.matlab.quit();
  assert.ok(asking.fake.isSaved);
  // MATLAB leaves the question when it closes: the page must not keep it
  assert.ok(askEvents.some((event) => event.event === 'question.closed' && event.id === 1), 'Question closed in the page');
  assert.equal((await answer).error.message, 'Brainstorm is closing.');

  // The user does not want to wait
  const forced = await open({}, { exitTime: 5000 });
  await call(forced.url, 'echo');
  void forced.matlab.quit();
  await forced.matlab.quit({ isForced: true });
  assert.ok(!forced.fake.isSaved);
  assert.equal(forced.matlab.state, 'stopped');
});

test('quit with modifications: the user can cancel, or save, and the work is not lost if no page is open', async () => {
  const { matlab, fake, url } = await open({}, { isModified: true });
  // Page that answers
  const answers = ['Cancel', 'No'];
  const events = [];
  const controller = new AbortController();
  const page = await fetch(`${url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: controller.signal });
  matlab.on('event', (event) => {
    events.push(event.event);
    if (event.event === 'question') setTimeout(() => void post(`${url}/api/answer`, { id: event.id, answer: answers.shift() }), 300);
  });
  assert.equal(await matlab.quit(), false);
  assert.equal(matlab.state, 'ready');
  assert.equal((await call(url, 'echo', { n: 2 })).result.n, 2);
  // The time for the answer is not limited
  assert.equal(await matlab.quit(), true);
  assert.equal(fake.choice, 'No');
  assert.ok(fake.isSaved);
  controller.abort();
  await page.body.cancel().catch(() => {});

  const alone = await open({}, { isModified: true });
  await call(alone.url, 'echo');
  assert.equal(await alone.matlab.quit(), true);
  assert.equal(alone.fake.choice, 'Yes');
  assert.ok(alone.fake.isSaved);

  // The last page is closed during the question
  const closed = await open({}, { isModified: true });
  const last = new AbortController();
  await call(closed.url, 'echo');
  await fetch(`${closed.url}/api/events`, { headers: { 'X-Brainstorm-Key': KEY }, signal: last.signal });
  const end = closed.matlab.quit();
  await new Promise((resolve) => setTimeout(resolve, 100));
  assert.equal(closed.fake.choice, undefined);
  last.abort();
  assert.equal(await end, true);
  assert.equal(closed.fake.choice, 'Yes');
});

test('security: the other users of the computer are refused', async () => {
  const table = '  sl  local_address rem_address   st tx_queue rx_queue tr tm->when retrnsmt   uid  timeout inode\n'
    + '   0: 0100007F:1F90 00000000:0000 0A 00000000:00000000 00:00000000 00000000  1000        0 1 1\n'
    + '   1: 0100007F:C001 0100007F:1F90 01 00000000:00000000 00:00000000 00000000  1007        0 2 1\n';
  const local = (port, address = '127.0.0.1') => ({ address, port });
  assert.equal(findOwner(table, local(0xc001), local(0x1f90)), 1007);
  assert.equal(findOwner(table, local(0xc001, '::ffff:127.0.0.1'), local(0x1f90, '::ffff:127.0.0.1')), 1007);
  assert.equal(findOwner(table, local(0xc002), local(0x1f90)), null);
  // Same ports, other address: another connection
  assert.equal(findOwner(table, local(0xc001, '127.0.0.2'), local(0x1f90)), null);
  assert.equal(findOwner(table.replaceAll('0100007F', '0000000000000000FFFF00000100007F'), local(0xc001), local(0x1f90)), 1007);
  assert.equal(findOwner(table, local(0, ''), local(0x1f90)), null);
  const same = await open({}, { checkUser: isSameUser });
  assert.equal((await fetch(same.url)).status, 200);
  if (process.platform === 'linux') {
    const other = await open({}, { checkUser: (socket) => isSameUser(socket, () => 99999) });
    assert.equal((await fetch(other.url)).status, 403);
    assert.equal((await post(`${other.url}/api/call`, { command: 'echo' })).status, 403);
    // Same address, written for an IPv6 program
    const ask = (port) => new Promise((resolve, reject) => {
      http.get({ host: '::ffff:127.0.0.1', port, headers: { host: `127.0.0.1:${port}` } }, (res) => {
        res.resume();
        resolve(res.statusCode);
      }).on('error', reject);
    });
    assert.equal(await ask(other.port), 403);
    assert.equal(await ask(same.port), 200);
  }
});

test('security: only the user can read the file of messages, also if it exists already', { skip: process.platform === 'win32' }, async () => {
  const logFile = path.join(mkdtempSync(path.join(tmpdir(), 'bst-log-')), 'messages.log');
  writeFileSync(logFile, 'old\n', { mode: 0o644 });
  const child = Object.assign(new EventEmitter(), { stdout: new PassThrough(), stderr: new PassThrough(), kill() {}, exitCode: 0 });
  const matlab = new Matlab({ logFile, start: () => child });
  await matlab.start();
  child.stdout.write('new');
  await new Promise((resolve) => setTimeout(resolve, 20));
  assert.equal(readFileSync(logFile, 'utf8'), 'old\nnew');
  assert.equal(statSync(logFile).mode & 0o777, 0o600);
  await matlab.quit();
});

test('messages of MATLAB: all the pages receive them, also the ones that open later', async () => {
  const child = Object.assign(new EventEmitter(), { stdout: new PassThrough(), stderr: new PassThrough(), kill() {}, exitCode: 0 });
  const matlab = new Matlab({ start: () => child });
  const events = [];
  matlab.on('event', (event) => event.event === 'log' && events.push(event.text));
  await matlab.start();
  // A character can be cut in two parts
  const [a, b] = [Buffer.from('BST> été\n').subarray(0, 6), Buffer.from('BST> été\n').subarray(6)];
  child.stdout.write(a);
  await new Promise((resolve) => setTimeout(resolve, 10));
  child.stdout.write(b);
  child.stderr.write('Warning\n');
  await waitFor(() => events.join('').includes('Warning'));
  assert.equal(events.join(''), 'BST> été\nWarning\n');
  // Many short messages: not one event for each
  const n = events.length;
  for (let i = 0; i < 500; i++) child.stdout.write(`${i}\n`);
  await waitFor(() => events.join('').includes('499'));
  assert.ok(events.length - n < 20, `${events.length - n} events`);
  assert.deepEqual(matlab.getSnapshot().find((e) => e.event === 'log'), { event: 'log', text: events.join(''), isAll: true });
  await matlab.quit();
});

test('the terminal is closed: Brainstorm continues to answer, then closes correctly', { skip: process.platform === 'win32' }, async () => {
  const home = mkdtempSync(path.join(tmpdir(), 'bst-term-'));
  // Program that replaces MATLAB: displays messages all the time, writes a file when it is closed correctly
  const program = path.join(home, 'matlab');
  writeFileSync(program, `#!${process.execPath}
    const net = require('node:net'), fs = require('node:fs');
    const socket = net.connect(Number(process.env.BST_WEB_PORT), '127.0.0.1');
    const send = (m) => socket.write(JSON.stringify(m) + '\\n');
    send({ event: 'hello', secret: process.env.BST_WEB_SECRET }); send({ event: 'ready' });
    fs.writeFileSync('${home}/home.txt', process.env.BST_WEB_HOME);
    setInterval(() => console.log('BST> working'), 20);
    socket.on('data', (d) => { if (String(d).includes('"quit"')) { fs.writeFileSync('${home}/closed', ''); send({ event: 'closed' }); setTimeout(() => process.exit(0), 50); } });
  `, { mode: 0o755 });
  const main = spawn(process.execPath, [fileURLToPath(new URL('../src/main.js', import.meta.url)), '--home', path.basename(home), '--matlab', program, '--no-open'], { cwd: path.dirname(home), stdio: ['ignore', 'pipe', 'pipe'] });
  after(() => main.exitCode === null && main.kill('SIGKILL'));
  let text = '';
  main.stdout.on('data', (data) => (text += data));
  for (let i = 0; i < 500 && !text.includes('working'); i++) await new Promise((resolve) => setTimeout(resolve, 20));
  const [, address, key] = /(http:\S+)#key=(\S+)/.exec(text);
  // Folder written from the current folder: MATLAB starts in another one
  assert.equal(readFileSync(path.join(home, 'home.txt'), 'utf8'), path.join(realpathSync(path.dirname(home)), path.basename(home)));
  main.stdout.destroy();
  main.stderr.destroy();
  await new Promise((resolve) => setTimeout(resolve, 600));
  assert.equal(main.exitCode, null, 'the gateway is still there');
  assert.equal((await post(`${address}api/link`, { nonce: 'n', proof: getProof(key, 'ask', 'n') }, { 'X-Brainstorm-Key': '' })).status, 200);
  const end = new Promise((resolve) => main.on('exit', resolve));
  main.kill('SIGHUP');
  assert.equal(await end, 0);
  assert.ok(existsSync(path.join(home, 'closed')), 'MATLAB was closed correctly');
  assert.ok(!existsSync(path.join(home, '.brainstorm', 'web_is_open.json')));
});

// The web browser keeps the colors, the 3D quality and the size of the panels for one address: the port is a part of it
test('the port is the same at the next start, if it is free', { timeout: 60000 }, async () => {
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-port-'));
  const start = async (port) => {
    const server = http.createServer();
    await listen(server, folder, port);
    return { port: server.address().port, close: () => new Promise((resolve) => server.close(resolve)) };
  };
  const first = await start(0);
  // Another Brainstorm at the same time: another port, and the first one is still the usual port
  const other = await start(0);
  assert.notEqual(other.port, first.port);
  await first.close();
  await other.close();
  const next = await start(0);
  assert.equal(next.port, first.port);
  // Port selected by the user: this one, or an error
  await assert.rejects(start(next.port), /EADDRINUSE/);
  await next.close();
  // File that is not correct, folder that cannot be written
  for (const text of ['{"port":', '{"port": 99999999}', '{"port": "a"}', '{"port": 80}']) {
    writeFileSync(path.join(folder, 'web_port.json'), text);
    const server = await start(0);
    assert.ok(server.port > 1023);
    await server.close();
  }
  const server = http.createServer();
  await listen(server, path.join(folder, 'web_port.json', 'not a folder'), 0);
  await new Promise((resolve) => server.close(resolve));
});

test('security: the key is never sent to the program that answers on the port', async () => {
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-fake-'));
  let received = '';
  // Another program uses the port of an old session, and gives its own link
  const fake = http.createServer((req, res) => {
    received += JSON.stringify(req.headers);
    req.on('data', (data) => (received += data)).on('end', () => res.setHeader('Content-Type', 'application/json').end(JSON.stringify({ code: 'a'.repeat(48), proof: 'b'.repeat(64) })));
  });
  await new Promise((resolve) => fake.listen(0, '127.0.0.1', resolve));
  writeOpenFile(folder, { port: fake.address().port, key: 'secret-key' });
  assert.equal(await findOpen(folder), null);
  assert.ok(received.includes('nonce') && !received.includes('secret-key'));
  // Home folder used by several computers: the port is the one of another computer
  received = '';
  const content = JSON.parse(readFileSync(path.join(folder, 'web_is_open.json'), 'utf8'));
  writeFileSync(path.join(folder, 'web_is_open.json'), JSON.stringify({ ...content, host: 'other-computer' }));
  assert.equal(await findOpen(folder), null);
  assert.equal(received, '');
  fake.close();
});

test('a new link does not cancel the previous one', async () => {
  const { url } = await open();
  const getLink = async (nonce) => (await (await post(`${url}/api/link`, { nonce, proof: getProof(KEY, 'ask', nonce) }, { 'X-Brainstorm-Key': '' })).json()).code;
  const [first, second] = [await getLink('1'), await getLink('2')];
  for (const code of [second, first]) assert.equal((await post(`${url}/api/open`, { code })).status, 200);
  assert.notEqual((await post(`${url}/api/open`, { code: first })).status, 200, 'only one time');
});

test('page: two users of the same installation build it one after the other', async () => {
  const dir = path.join(mkdtempSync(path.join(tmpdir(), 'bst-client-')), 'web', 'client');
  mkdirSync(path.join(dir, 'src'), { recursive: true });
  mkdirSync(path.join(dir, 'node_modules'));
  writeFileSync(path.join(dir, 'src', 'main.tsx'), 'one');
  writeFileSync(path.join(dir, 'package-lock.json'), JSON.stringify({ packages: {} }));
  writeFileSync(path.join(dir, 'node_modules', '.package-lock.json'), JSON.stringify({ packages: {} }));
  const calls = [];
  const run = (clientDir, args) => {
    // During the build, the file of the lock exists
    calls.push(`${args} ${existsSync(path.join(dir, 'web_start.lock'))}`);
    mkdirSync(path.join(dir, 'dist'));
    writeFileSync(path.join(dir, 'dist', 'index.html'), 'page');
    writeFileSync(path.join(dir, 'dist', 'source.txt'), getSourceHash(clientDir));
  };
  const options = { clientDir: dir, run, log: () => {}, version: '26.13.1' };
  await buildPageAlone(options);
  assert.deepEqual(calls, ['run build true']);
  assert.ok(!existsSync(path.join(dir, 'web_start.lock')));
  // Another program builds the page now, here or on another computer: wait, then use its page
  for (const [host, age] of [[hostname(), 0], ['another-computer', 60000]]) {
    rmSync(path.join(dir, 'dist'), { recursive: true });
    const lock = path.join(dir, 'web_start.lock');
    writeFileSync(lock, JSON.stringify({ pid: process.pid, host }));
    utimesSync(lock, new Date(), new Date(Date.now() - age));
    let isReady = false;
    const second = buildPageAlone(options).then(() => (isReady = true));
    await new Promise((resolve) => setTimeout(resolve, 400));
    assert.ok(!isReady && existsSync(lock) && calls.length === 1, host);
    mkdirSync(path.join(dir, 'dist'));
    writeFileSync(path.join(dir, 'dist', 'index.html'), 'page');
    writeFileSync(path.join(dir, 'dist', 'source.txt'), getSourceHash(dir));
    rmSync(lock);
    await second;
    assert.equal(calls.length, 1, 'the page is not built two times');
  }
  // The build stops with an error: the next one can start
  rmSync(path.join(dir, 'dist'), { recursive: true });
  await assert.rejects(buildPageAlone({ ...options, run: () => { throw new Error('no space'); } }), /no space/);
  assert.ok(!existsSync(path.join(dir, 'web_start.lock')));
});

test('page: the packages of another installation are never replaced', () => {
  const root = mkdtempSync(path.join(tmpdir(), 'bst-client-'));
  const dir = path.join(root, 'copy');
  mkdirSync(path.join(dir, 'src'), { recursive: true });
  mkdirSync(path.join(root, 'original'));
  symlinkSync(path.join(root, 'original'), path.join(dir, 'node_modules'), 'junction');
  writeFileSync(path.join(dir, 'package-lock.json'), JSON.stringify({ packages: { 'node_modules/a': { version: '1.0.0' } } }));
  const calls = [];
  assert.throws(() => buildPage({ clientDir: dir, run: (_, args) => calls.push(args), log: () => {}, version: '26.13.1' }), /link/);
  assert.deepEqual(calls, []);
});

test('two starts at the same moment: one after the other', { timeout: 20000 }, async () => {
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-lock-'));
  const steps = [];
  const start = (name) => startAlone(folder, async () => {
    steps.push(`${name} starts`);
    await new Promise((resolve) => setTimeout(resolve, 300));
    steps.push(`${name} is open`);
  });
  await Promise.all([start('A'), start('B')]);
  assert.equal(steps[1], steps[0].replace('starts', 'is open'), steps.join());
  assert.equal(steps.length, 4);
  // The program was killed during its start: the next one does not wait
  writeFileSync(path.join(folder, 'web_start.lock'), JSON.stringify({ pid: 999999999, host: hostname() }));
  const begin = Date.now();
  await start('C');
  assert.ok(Date.now() - begin < 2000);
  // An error during the start, or a folder that cannot be written
  await assert.rejects(startAlone(folder, async () => { throw new Error('stop'); }), /stop/);
  assert.ok(!existsSync(path.join(folder, 'web_start.lock')));
  await startAlone(path.join(folder, 'web_port.json', 'x'), async () => steps.push('D'));
  assert.ok(steps.includes('D'));
  // A slow start, for example the first build of the page: the other one waits
  const file = path.join(folder, 'web_start.lock');
  writeFileSync(file, JSON.stringify({ pid: process.pid, host: hostname() }));
  utimesSync(file, new Date(), new Date(Date.now() - 60000));
  const messages = [];
  const last = startAlone(folder, async () => steps.push('E'), { log: (text) => messages.push(text), messageDelay: 200 });
  await new Promise((resolve) => setTimeout(resolve, 600));
  assert.ok(!steps.includes('E') && existsSync(file));
  assert.equal(messages.length, 1);
  assert.match(messages[0], /starting/);
  rmSync(file);
  await last;
  assert.ok(steps.includes('E'));
  // The first start can be long: the program that is still running keeps its file
  writeFileSync(file, JSON.stringify({ pid: process.pid, host: hostname() }));
  utimesSync(file, new Date(), new Date(Date.now() - 1800000));
  const slow = startAlone(folder, async () => steps.push('G'), { log: () => {} });
  await new Promise((resolve) => setTimeout(resolve, 400));
  assert.ok(!steps.includes('G') && existsSync(file));
  rmSync(file);
  await slow;
  // A very old file never blocks Brainstorm: another program can have the same number
  writeFileSync(file, JSON.stringify({ pid: process.pid, host: hostname() }));
  utimesSync(file, new Date(), new Date(Date.now() - 4 * 3600000));
  await startAlone(folder, async () => steps.push('F'));
  assert.ok(steps.includes('F'));
});

test('several programs find the file of a stopped start: only one at a time', async () => {
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-lock-'));
  const steps = path.join(folder, 'steps.txt');
  writeFileSync(path.join(folder, 'web_start.lock'), JSON.stringify({ pid: 999999999, host: hostname() }));
  const code = `import { appendFileSync } from 'node:fs';
    import { startAlone } from ${JSON.stringify(new URL('../src/open_file.js', import.meta.url).href)};
    await new Promise((resolve) => setTimeout(resolve, ${Date.now() + 1500} - Date.now()));
    await startAlone(${JSON.stringify(folder)}, async () => {
      appendFileSync(${JSON.stringify(steps)}, 'start ' + process.pid + '\\n');
      await new Promise((resolve) => setTimeout(resolve, 30));
      appendFileSync(${JSON.stringify(steps)}, 'end ' + process.pid + '\\n');
    });`;
  await Promise.all(Array.from({ length: 8 }, () => new Promise((resolve) => spawn(process.execPath, ['--input-type=module', '-e', code]).on('exit', resolve))));
  const lines = readFileSync(steps, 'utf8').trim().split('\n');
  assert.equal(lines.length, 16);
  for (let i = 0; i < 16; i += 2) assert.equal(lines[i + 1], lines[i].replace('start', 'end'), lines.join());
});

test('a second start finds the page that is already open', async () => {
  const folder = mkdtempSync(path.join(tmpdir(), 'bst-open-'));
  assert.equal(await findOpen(folder), null);
  const { url, port } = await open();
  writeOpenFile(folder, { port, key: KEY });
  if (process.platform !== 'win32') assert.equal(statSync(path.join(folder, 'web_is_open.json')).mode & 0o777, 0o600);
  const link = await findOpen(folder);
  assert.match(link, new RegExp(`^${url}/#open=[0-9a-f]{48}$`));
  // The link gives the key only one time
  const code = link.split('=')[1];
  assert.deepEqual(await (await fetch(`${url}/api/open`, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ code }) })).json(), { key: KEY });
  assert.equal((await post(`${url}/api/link`, { nonce: 'n', proof: 'wrong' }, { 'X-Brainstorm-Key': '' })).status, 401);
  assert.equal((await post(`${url}/api/link`, {}, { 'X-Brainstorm-Key': '' })).status, 401);
  // Another Brainstorm wrote the file after: it is not deleted
  removeOpenFile(folder, 'other-key');
  assert.ok(await findOpen(folder));
  removeOpenFile(folder, KEY);
  assert.equal(await findOpen(folder), null);
  // The program was killed, the file stayed: nobody answers, or another program, or a file that is not complete
  writeOpenFile(folder, { port: 1, key: KEY });
  assert.equal(await findOpen(folder), null);
  writeOpenFile(folder, { port, key: 'old' });
  assert.equal(await findOpen(folder), null);
  writeFileSync(path.join(folder, 'web_is_open.json'), '{"port":');
  assert.equal(await findOpen(folder), null);
});

test('security: a program that connects without the secret cannot stay or send a lot of data', async () => {
  const { matlab, fake } = await open({}, { isSlow: true, secret: 'wrong' });
  const { port } = matlab.server.address();
  const connect = () => net.connect(port, '127.0.0.1').on('error', () => {});
  const closed = (socket) => new Promise((resolve) => socket.on('close', resolve));
  const silent = connect();
  const large = connect();
  large.write(Buffer.alloc(200000, 97));
  await Promise.all([closed(silent), closed(large), fake.socket.destroyed || closed(fake.socket)]);
  assert.equal(matlab.state, 'starting');
});

test('the database is saved once when MATLAB has nothing to do', async () => {
  const { url, fake } = await open({}, { options: { saveDelay: 50, pingDelay: 20 } });
  await new Promise((resolve) => setTimeout(resolve, 200));
  assert.equal(fake.saves, 0);
  await call(url, 'echo', { n: 1 }, 5);
  assert.equal(fake.received[0].context, 5);
  await new Promise((resolve) => setTimeout(resolve, 300));
  assert.equal(fake.saves, 1);
});

test('a command sent during the automatic save waits, also when this save asks a question', async () => {
  const { url, fake, matlab } = await open({}, { options: { saveDelay: 30, pingDelay: 10 } });
  await call(url, 'echo', { n: 1 });
  Object.assign(fake, { isSaveQuestion: true, saveTime: 40 });
  matlab.options.hasPages = () => true;
  await waitFor(() => fake.running === 1 && matlab.isSaving);
  // In the queue: refused when the question arrives, and the page sends it again
  const first = call(url, 'echo', { n: 2 });
  await waitFor(() => matlab.question);
  assert.equal((await first).error?.identifier, 'BstWeb:Wait');
  assert.equal(fake.received.length, 1, 'MATLAB did not receive it');
  fake.isSaveQuestion = false;
  matlab.answer(60, 'Cancel');
  // Between the answer and the end of the save
  const second = matlab.call('echo', { n: 3 });
  assert.deepEqual((await second).result, { n: 3 });
});

test('a command refused because of a question does not close this question', async () => {
  const { fake, matlab } = await open({}, { options: { saveDelay: 30, pingDelay: 10 } });
  matlab.options.hasPages = () => true;
  fake.isRefusing = true;
  const refused = matlab.call('echo', { n: 1 }).catch((err) => err.identifier);
  fake.send({ event: 'question', id: 77, type: 'question', buttons: ['Yes', 'No'], default: 'Yes' });
  assert.equal(await refused, 'BstWeb:Wait');
  assert.equal(matlab.question?.id, 77);
  // And no automatic save: MATLAB waits
  await new Promise((resolve) => setTimeout(resolve, 80));
  assert.equal(fake.saves, 0);
  fake.isRefusing = false;
  assert.equal(matlab.answer(77, 'Yes'), true);
  assert.deepEqual((await matlab.call('echo', { n: 2 })).result, { n: 2 });
});

test('never two automatic saves at the same time', async () => {
  const { url, fake, matlab } = await open({}, { options: { saveDelay: 5, pingDelay: 5 } });
  await call(url, 'echo', { n: 1 });
  fake.saveTime = 80;
  await waitFor(() => matlab.isSaving);
  const waiting = matlab.call('echo', { n: 2 });
  assert.deepEqual((await waiting).result, { n: 2 });
  assert.equal(fake.maxSaves, 1);
});

test('the connection is lost, but MATLAB still works: the new one waits', async () => {
  const children = [];
  const { matlab, fake } = await open({}, { options: { oldDelay: 150 } });
  const { start } = matlab.options;
  // A process that has no connection, to test its end
  matlab.options.start = (port, secret) => {
    start(port, secret);
    const child = Object.assign(new EventEmitter(), { exitCode: null, signalCode: null, pid: 1234, kill() { this.stop(); }, stop() { this.exitCode = 0; this.emit('exit'); } });
    children.push(child);
    return child;
  };
  await matlab.quit();
  await matlab.start();
  await waitState(matlab, 'ready');
  fake.socket.destroy();
  await waitState(matlab, 'failed');
  const [old] = children;
  // Too long: a message, and MATLAB is not stopped
  const events = [];
  matlab.on('event', (event) => events.push(event));
  await matlab.start();
  assert.match(events[0].reason, /saves your work/);
  assert.equal(matlab.state, 'failed');
  assert.match(matlab.reason, /process 1234/);
  assert.equal(old.exitCode, null);
  assert.equal(children.length, 1);
  // The user closes during the wait
  matlab.options.oldDelay = 60000;
  const nListeners = old.listenerCount('exit');
  const cancelled = matlab.start();
  await matlab.quit();
  await cancelled;
  assert.equal(old.listenerCount('exit'), nListeners, 'No timer or listener stays');
  assert.equal(matlab.state, 'stopped');
  assert.equal(children.length, 1);
  // The old one stops: the new one starts
  const started = matlab.start();
  setTimeout(() => old.stop(), 30);
  await started;
  await waitState(matlab, 'ready');
  assert.equal(children.length, 2);
  assert.equal(matlab.getState().reason, '');
  children[1].stop();
});

test('the database could not be saved: MATLAB tries again later, without any new command', async () => {
  const { url, fake } = await open({}, { options: { saveDelay: 30, pingDelay: 10 } });
  fake.isSaveOk = false;
  await call(url, 'echo', { n: 1 });
  await new Promise((resolve) => setTimeout(resolve, 200));
  assert.equal(fake.saves, 1, 'Not immediately');
  fake.isSaveOk = true;
  await new Promise((resolve) => setTimeout(resolve, 600));
  assert.equal(fake.saves, 2);
});

test('quit', async () => {
  const { matlab } = await open();
  await matlab.quit();
  assert.equal(matlab.state, 'stopped');
  await assert.rejects(matlab.call('echo'), /not running/);
});
