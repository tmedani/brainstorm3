// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/**
 * Reads the messages of MATLAB: one line of JSON, followed by `bytes` bytes of binary data.
 * The network can cut the messages anywhere.
 */
export class MessageReader {
  #onMessage;
  #chunks = [];
  #length = 0;
  #message = null;   // Message that waits for its binary data
  #scanned = 0;      // Bytes already searched for the end of the line

  /** @param {(message: object, binary: Buffer) => void} onMessage */
  constructor(onMessage) {
    this.#onMessage = onMessage;
  }

  push(chunk) {
    this.#chunks.push(chunk);
    this.#length += chunk.length;
    for (;;) {
      if (this.#message === null) {
        const end = this.#findLineEnd();
        if (end < 0) return;
        const line = this.#take(end + 1).subarray(0, end);
        this.#scanned = 0;
        if (line.length === 0) continue;
        this.#message = JSON.parse(line.toString('utf8'));
      }
      const bytes = this.#message.bytes ?? 0;
      if (this.#length < bytes) return;
      const message = this.#message;
      this.#message = null;
      this.#onMessage(message, this.#take(bytes));
    }
  }

  #findLineEnd() {
    let start = 0;
    for (const chunk of this.#chunks) {
      if (start + chunk.length > this.#scanned) {
        const i = chunk.indexOf(10, Math.max(0, this.#scanned - start));
        if (i >= 0) return start + i;
      }
      start += chunk.length;
    }
    this.#scanned = this.#length;
    return -1;
  }

  /** Removes the first n bytes and returns them. */
  #take(n) {
    if (n === 0) return Buffer.alloc(0);
    if (this.#chunks[0].length < n) this.#chunks = [Buffer.concat(this.#chunks)];
    const first = this.#chunks[0];
    if (first.length === n) this.#chunks.shift();
    else this.#chunks[0] = first.subarray(n);
    this.#length -= n;
    return first.subarray(0, n);
  }
}

/** One line of ASCII JSON for MATLAB: readline() does not decode UTF-8. */
export function toLine(message) {
  const json = JSON.stringify(message);
  return json.replace(/[\u007f-￿]/g, (c) => '\\u' + c.charCodeAt(0).toString(16).padStart(4, '0')) + '\n';
}

/**
 * Answer for the page: uint32 (length of the JSON), JSON, zeros up to a multiple of 8, binary data.
 * The arrays can then be read without any copy.
 */
export function toBody(answer, binary = Buffer.alloc(0)) {
  const json = Buffer.from(JSON.stringify(answer), 'utf8');
  const start = Math.ceil((4 + json.length) / 8) * 8;
  const head = Buffer.alloc(start);
  head.writeUInt32LE(json.length, 0);
  json.copy(head, 4);
  return Buffer.concat([head, binary]);
}
