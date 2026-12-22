// Replaces MATLAB in the tests: same messages as toolbox/web/bst_web.m
import net from 'node:net';
import { MessageReader } from '../src/messages.js';

export function fakeMatlab(commands = {}) {
  const fake = { received: [], answers: [], pings: 0 };
  fake.start = (port, secret) => {
    const socket = net.connect(port, '127.0.0.1');
    fake.socket = socket;
    fake.send = (message, bytes = Buffer.alloc(0)) => {
      const json = Buffer.from(JSON.stringify(message) + '\n', 'utf8');
      // One byte alone, to test the messages cut by the network
      const all = Buffer.concat([json, bytes]);
      socket.write(all.subarray(0, 1));
      socket.write(all.subarray(1));
    };
    fake.send({ event: 'hello', secret: fake.secret ?? secret });
    if (!fake.isSlow) fake.send({ event: 'ready' });
    const reader = new MessageReader(async (message) => {
      if (message.command === 'ping') fake.pings++;
      else if (message.command === 'quit') socket.end();
      else if (message.command === 'answer') fake.answers.push(message.params);
      else {
        fake.received.push(message);
        const { result, bytes } = await (commands[message.command] ?? (() => ({ result: message.params })))(message.params, fake);
        if (result instanceof Error) fake.send({ id: message.id, ok: false, error: { message: result.message, identifier: 'Bst:Test' }, bytes: 0 });
        else fake.send({ id: message.id, ok: true, result, bytes: bytes?.length ?? 0 }, bytes);
      }
    });
    socket.on('data', (chunk) => reader.push(chunk));
    socket.on('error', () => {});
    return null;
  };
  return fake;
}
