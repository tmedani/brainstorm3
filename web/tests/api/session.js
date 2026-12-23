// Starts the real MATLAB for the tests, without the page
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Matlab } from '../../gateway/src/matlab.js';

const brainstormDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..', '..');
const ARRAYS = { single: Float32Array, double: Float64Array, uint8: Uint8Array, uint32: Uint32Array };

/** Replaces the description of the binary arrays by their values. */
function readArrays(value, binary) {
  if (Array.isArray(value)) return value.map((v) => readArrays(v, binary));
  if (value === null || typeof value !== 'object') return value;
  if (value.binary) {
    const { type, size, offset } = value.binary;
    const Type = ARRAYS[type];
    const bytes = binary.buffer.slice(binary.byteOffset + offset, binary.byteOffset + offset + size[0] * size[1] * Type.BYTES_PER_ELEMENT);
    return { size, values: new Type(bytes) };
  }
  return Object.fromEntries(Object.entries(value).map(([name, v]) => [name, readArrays(v, binary)]));
}

/**
 * Environment variables: BST_TEST_MATLAB (program), BST_TEST_HOME (folder made by create_test_database.m)
 */
export async function openSession() {
  const matlab = new Matlab({
    brainstormDir,
    matlab: process.env.BST_TEST_MATLAB ?? 'matlab',
    home: process.env.BST_TEST_HOME,
    isLocal: true,
  });
  const events = [];
  let context;
  let isOldTree = true;
  const send = async (command, params, n) => {
    const { result, binary } = await matlab.call(command, params, n);
    return readArrays(result, binary);
  };
  const session = {
    matlab,
    events,
    /** Answers to the next questions, in order. */
    answers: [],
    /** The questions are not answered. */
    isSilent: false,
    /** protocolContext: number of the protocol, see bst_web_tree.m. By default: the current one, as in the page. */
    async call(command, params, protocolContext) {
      if (isOldTree && protocolContext === undefined && command !== 'tree.get') {
        isOldTree = false;
        ({ context } = await send('tree.get'));
      }
      const result = await send(command, params, protocolContext ?? context);
      if (command === 'tree.get') ({ context } = result);
      return result;
    },
    /** Events received since the last call of this function. */
    take(name) {
      const list = events.splice(0);
      return name ? list.filter((e) => e.event === name) : list;
    },
    waitEvents: () => new Promise((resolve) => setTimeout(resolve, 100)),
    quit: () => matlab.quit(),
  };
  matlab.on('event', (event) => {
    events.push(event);
    if (event.event === 'tree') isOldTree = true;
    if (event.event === 'question' && !session.isSilent) {
      const answer = session.answers.shift() ?? null;
      setTimeout(() => matlab.answer(event.id, typeof answer === 'function' ? answer(event) : answer), 0);
    }
  });
  const tStart = Date.now();
  await matlab.start();
  await new Promise((resolve, reject) => {
    const check = () => {
      if (matlab.state === 'failed') reject(new Error(`${matlab.reason}\n${matlab.log}`));
      else if (matlab.state === 'ready') resolve();
      else setTimeout(check, 50);
    };
    check();
  });
  session.startTime = (Date.now() - tStart) / 1000;
  return session;
}
