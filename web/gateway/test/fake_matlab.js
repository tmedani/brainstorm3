// Replaces MATLAB in the tests: same messages as toolbox/web/bst_web.m
import net from 'node:net';
import { MessageReader } from '../src/messages.js';

const wait = (delay) => new Promise((resolve) => setTimeout(resolve, delay));

export function fakeMatlab(commands = {}) {
  const fake = { received: [], answers: [], pings: 0, saves: 0, running: 0, maxSaves: 0 };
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
      else if (message.command === 'save') {
        fake.running++;
        fake.maxSaves = Math.max(fake.maxSaves, fake.running);
        await wait(fake.saveTime ?? 0);
        if (fake.isSaveQuestion) {
          // "Cannot save file": during this question, bst_web.m reads only the answers
          fake.answers = [];
          fake.isDeaf = true;
          fake.send({ event: 'question', id: 60, type: 'question', buttons: ['Retry', 'Cancel'], default: 'Retry' });
          while (fake.answers.length === 0) await wait(5);
          fake.isDeaf = false;
        }
        fake.running--;
        fake.saves++;
        fake.send({ event: 'saved', isOk: fake.isSaveOk ?? true });
      }
      else if (message.command === 'quit') {
        // Read only after the current command, as in bst_web.m
        while (fake.running > 0 && !fake.isAsking) await wait(5);
        if (fake.isBlocked) return;
        fake.send({ event: 'closing' });
        // During a question: the command stops, and then Brainstorm closes
        fake.isAsking = false;
        while (fake.running > 0) await wait(5);
        if (fake.isModified) {
          // "Save modifications?"
          fake.answers = [];
          fake.send({ event: 'question', id: 50, type: 'question', buttons: ['Yes', 'No', 'Cancel'], default: 'Yes' });
          while (fake.answers.length === 0) await wait(5);
          fake.choice = fake.answers[0].answer;
          if (fake.choice === 'Cancel') {
            fake.send({ event: 'open' });
            return;
          }
        }
        await wait(fake.exitTime ?? 0);
        fake.isSaved = true;
        fake.send({ event: 'closed' });
        socket.end();
      }
      else if (message.command === 'answer') fake.answers.push(message.params);
      else if (fake.isRefusing) {
        // A command that was sent just before a question
        await wait(20);
        fake.send({ id: message.id, ok: false, error: { message: 'MATLAB waits for an answer.', identifier: 'BstWeb:Wait' }, bytes: 0 });
      }
      else if (!fake.isDeaf) {
        fake.received.push(message);
        fake.running++;
        const { result, bytes } = await (commands[message.command] ?? (() => ({ result: message.params })))(message.params, fake);
        fake.running--;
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
