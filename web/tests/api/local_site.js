// Local web site for the tests of the plugins, and proxy that refuses all the other addresses.
// Nothing is downloaded from the Internet, and nothing is sent to the statistics of Brainstorm.
import http from 'node:http';
import zlib from 'node:zlib';

/** ZIP file without compression. files = {name: text} */
export function makeZip(files) {
  const parts = [];
  const list = [];
  let offset = 0;
  for (const [name, text] of Object.entries(files)) {
    const data = Buffer.from(text);
    const title = Buffer.from(name);
    // Fields that are the same in the two headers: version, flags, method, time, date, checksum, sizes, name, extra
    const fields = Buffer.alloc(26);
    fields.writeUInt16LE(10, 0);
    fields.writeUInt16LE(0x5a21, 8);
    fields.writeUInt32LE(zlib.crc32(data), 10);
    fields.writeUInt32LE(data.length, 14);
    fields.writeUInt32LE(data.length, 18);
    fields.writeUInt16LE(title.length, 22);
    parts.push(Buffer.from('PK\x03\x04', 'latin1'), fields, title, data);
    const end = Buffer.alloc(14);
    end.writeUInt32LE(offset, 10);
    list.push(Buffer.from('PK\x01\x02\x14\x00', 'latin1'), fields, end, title);
    offset += 30 + title.length + data.length;
  }
  const directory = Buffer.concat(list);
  const last = Buffer.alloc(22);
  last.write('PK\x05\x06', 0, 'latin1');
  last.writeUInt16LE(Object.keys(files).length, 8);
  last.writeUInt16LE(Object.keys(files).length, 10);
  last.writeUInt32LE(directory.length, 12);
  last.writeUInt32LE(offset, 16);
  return Buffer.concat([...parts, directory, last]);
}

/** pages = {'/name': content}. The addresses that are refused are added to the list "refused". */
export async function openSite(pages) {
  const refused = [];
  const server = http.createServer((request, response) => {
    if (!request.url.startsWith('/')) {
      refused.push(request.url);
      response.writeHead(403).end();
    } else if (pages[request.url]) {
      response.writeHead(200, { 'Content-Type': request.url.endsWith('.zip') ? 'application/zip' : 'text/plain; charset=utf-8', 'Content-Length': Buffer.byteLength(pages[request.url]) }).end(pages[request.url]);
    } else {
      response.writeHead(404).end();
    }
  });
  server.on('connect', (request, socket) => {
    refused.push(request.url);
    socket.end('HTTP/1.1 403 Forbidden\r\n\r\n');
  });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  const url = `http://127.0.0.1:${server.address().port}`;
  // The license of MATLAB still needs its own server
  Object.assign(process.env, { http_proxy: url, https_proxy: url, no_proxy: '.mathworks.com,mathworks.com,localhost,127.0.0.1' });
  return { url, refused, close: () => server.close() };
}
