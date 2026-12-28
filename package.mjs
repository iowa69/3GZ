#!/usr/bin/env node
// package.mjs - puts dist/3GZ.html into one zip for each system, and writes the SHA-256 of each file.
// All zips contain the same 3GZ.html. Only READ-ME-FIRST.txt is different. Run "node build.mjs" first.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { version } from './build.mjs';

const at = path => new URL(path, import.meta.url), text = path => readFileSync(at(path), 'utf8');
const VERSION = version(), DAY = [2026, 12, 28];          // a fixed date, so the same source always gives the same zip

const start = {
  windows: ['START (Windows 10 and 11)', '1. Right-click 3GZ-windows.zip. Choose "Extract All". Open the new folder.', '2. Double-click 3GZ.html. It opens in your browser: Edge, Chrome or Firefox.'],
  mac: ['START (Mac with Apple Silicon or Intel)', '1. Double-click 3GZ-mac.zip if you do not see a folder "3GZ-mac" yet. Open the folder.', '2. Double-click 3GZ.html. It opens in your browser: Safari, Chrome or Firefox.'],
  linux: ['START (Linux)', '1. Unpack 3GZ-linux.zip into a new folder.', '2. Open 3GZ.html in your browser: Firefox or Chrome.'],
};
const readMe = system => `3GZ - Trio Genome Zoom, version ${VERSION}
3GZ compares two or three bacterial genome assemblies, and no more.

${start[system].join('\n')}
3. Click "Open the example". Or choose your own FASTA files, and then click
   "Compare the genomes".
4. Click "Save report". The report goes to your Downloads folder.

GOOD TO KNOW
- Nothing is installed. No internet is needed. Your files stay on this computer.
- The report is one HTML file. Double-click it to open it. You can hand it in.
- If the browser asks to allow the download of the report, click "Allow".
- Another program opens instead of the browser? Right-click 3GZ.html, choose
  "Open with", and then choose your browser.
- Questions and new versions: https://github.com/iowa69/3GZ

Author: Giovanni Lorenzin, IOWA-BioTech. Licences: see LICENCE.txt.
`;
const licence = `${text('LICENSE').trim()}

${'-'.repeat(75)}
PARTS BY OTHERS

${text('THIRD-PARTY.md').replace(/^# .*\n/, '').replace(/[*`]/g, '').replace('see src/fonts/OFL.txt', 'see the end of this file').trim()}

${'-'.repeat(75)}
${text('src/fonts/OFL.txt').trim()}
`;

const CRC = Uint32Array.from({ length: 256 }, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ n >>> 1 : n >>> 1; return n; });
const crc32 = bytes => { let c = -1; for (const b of bytes) c = CRC[(c ^ b) & 255] ^ c >>> 8; return ~c >>> 0; };
const numbers = list => Buffer.concat(list.map(([size, value]) => { const b = Buffer.alloc(size); b.writeUIntLE(value, 0, size); return b; }));

// A plain ZIP file without compression. So the bytes do not depend on the version of a compression library.
function zip(files) {
  const day = (DAY[0] - 1980) << 9 | DAY[1] << 5 | DAY[2], noon = 12 << 11, parts = [], list = [];
  let offset = 0;
  for (const [name, content] of files) {
    const n = Buffer.from(name), data = Buffer.from(content), shared = [[2, 20], [2, 0], [2, 0], [2, noon], [2, day], [4, crc32(data)], [4, data.length], [4, data.length], [2, n.length], [2, 0]];
    parts.push(numbers([[4, 0x04034b50], ...shared]), n, data);
    list.push(numbers([[4, 0x02014b50], [2, 3 << 8 | 20], ...shared, [2, 0], [2, 0], [2, 0], [4, 0o100644 * 65536], [4, offset]]), n);
    offset += 30 + n.length + data.length;
  }
  const directory = Buffer.concat(list);
  return Buffer.concat([...parts, directory, numbers([[4, 0x06054b50], [2, 0], [2, 0], [2, files.length], [2, files.length], [4, directory.length], [4, offset], [2, 0]])]);
}

mkdirSync(at('release/'), { recursive: true });
const program = readFileSync(at('dist/3GZ.html')), sums = [], sha = bytes => createHash('sha256').update(bytes).digest('hex');
for (const system of ['windows', 'mac', 'linux']) {
  const ends = s => (system === 'windows' ? s.replace(/\r?\n/g, '\r\n') : s);
  const file = zip([['3GZ.html', program], ['READ-ME-FIRST.txt', ends(readMe(system))], ['LICENCE.txt', ends(licence)]]);
  writeFileSync(at(`release/3GZ-${system}.zip`), file);
  sums.push(`${sha(file)}  3GZ-${system}.zip`);
}
sums.push(`${sha(program)}  3GZ.html`);
writeFileSync(at('release/SHA256SUMS.txt'), sums.join('\n') + '\n');
console.log(sums.join('\n'));
