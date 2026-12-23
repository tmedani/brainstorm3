// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { readFileSync } from 'node:fs';
import os from 'node:os';

const toHex = (port) => port.toString(16).toUpperCase().padStart(4, '0');

/**
 * Linux: list of the connections, with the number of the user who opened them.
 * @returns {number | null} User of the connection from clientPort to serverPort. Null: not in the list
 */
export function findOwner(table, clientPort, serverPort) {
  for (const line of table.split('\n').slice(1)) {
    // Number, local address, remote address, state, queues, timer, retransmissions, user
    const [, local, remote, , , , , uid] = line.trim().split(/\s+/);
    if (uid !== undefined && local.endsWith(`:${toHex(clientPort)}`) && remote.endsWith(`:${toHex(serverPort)}`)) return Number(uid);
  }
  return null;
}

/** Lists of the connections. An IPv6 program can also connect to 127.0.0.1 (::ffff:127.0.0.1): it is only in the second list. */
function readTables() {
  return ['/proc/net/tcp', '/proc/net/tcp6'].flatMap((file) => {
    try {
      return [readFileSync(file, 'latin1')];
    } catch {
      return [];
    }
  });
}

/** Linux inside Windows: the web browser of Windows is not in the lists of Linux. */
const isWindows = () => /microsoft/i.test(os.release());

/**
 * On a server with many users, the other users can also connect to 127.0.0.1.
 * The key protects the data. This is a second protection: only the programs of the same user can connect.
 * Without any wait: the commands stay in the order of their arrival.
 * @returns {boolean} False if the connection was opened by another user. True if there is no list (Windows, macOS)
 */
export function isSameUser(socket, getUser = () => process.getuid?.()) {
  const user = getUser();
  if (process.platform !== 'linux' || user === undefined) return true;
  const tables = readTables();
  if (tables.length === 0) return true;
  for (const table of tables) {
    const owner = findOwner(table, socket.remotePort, socket.localPort);
    // root: port forwarding of some programs
    if (owner !== null) return owner === user || owner === 0;
  }
  return isWindows();
}
