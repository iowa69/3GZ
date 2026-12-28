// gzip.js - reads gzip files piece by piece (RFC 1951 and RFC 1952).
//
// Why not the browser's own decoder? It stops at the end of the first gzip member. FASTQ files often
// have many members (bgzip, or files joined with cat), so the browser would lose data.
//
// source = { name, size, read(from, to) -> Promise<Uint8Array> }.  sink(bytes) gets the plain data.

const LENGTH_BASE  = [3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
const LENGTH_EXTRA = [0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
const DIST_BASE    = [1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
const DIST_EXTRA   = [0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
const CODE_ORDER   = [16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];

const CRC_TABLE = (() => {
  const t = new Int32Array(256);
  for (let n = 0; n < 256; n++) { let c = n; for (let i = 0; i < 8; i++) c = c & 1 ? 0xEDB88320 ^ c >>> 1 : c >>> 1; t[n] = c; }
  return t;
})();

// Huffman decoding table: index = next bits, value = symbol << 4 | code length (0 = no such code).
function huffmanTable(lengths) {
  let bits = 1;
  const count = new Uint16Array(17), next = new Uint16Array(17);
  for (const l of lengths) if (l) { count[l]++; if (l > bits) bits = l; }
  for (let b = 1, code = 0; b <= 15; b++) { code = code + count[b - 1] << 1; next[b] = code; }
  const table = new Uint16Array(1 << bits);
  for (let symbol = 0; symbol < lengths.length; symbol++) {
    const l = lengths[symbol];
    if (!l) continue;
    let code = next[l]++, reversed = 0;
    for (let b = 0; b < l; b++) { reversed = reversed << 1 | code & 1; code >>= 1; }
    for (; reversed < table.length; reversed += 1 << l) table[reversed] = symbol << 4 | l;
  }
  return table;
}
const FIXED_LITERALS = huffmanTable([...Array(144).fill(8), ...Array(112).fill(9), ...Array(24).fill(7), ...Array(8).fill(8)]);
const FIXED_DISTANCES = huffmanTable(Array(30).fill(5));

async function gunzip(source, sink) {
  const CHUNK = 1 << 22, WINDOW = 32768, ROOM = 1 << 21;
  const out = new Uint8Array(WINDOW + ROOM + 300);       // the last 32 KB of output, then new output
  let input = await source.read(0, Math.min(CHUNK, source.size)), ip = 0, offset = input.length;
  let hold = 0, held = 0;                                // bit buffer
  let op = WINDOW, crc = -1, size = 0, produced = 0, members = 0, stopped = false;
  const truncated = () => new InputError(`${source.name}: the gzip file is cut short. Please download it again.`);
  const damaged = () => new InputError(`${source.name}: the gzip data is damaged. Please download it again.`);

  const refill = async () => {                           // keep at least 128 KB of input ready
    if (input.length - ip >= 131072 || offset >= source.size) return;
    const more = await source.read(offset, Math.min(source.size, offset + CHUNK));
    offset += more.length;
    const kept = input.subarray(ip - Math.min(ip, 8));   // up to 8 old bytes: the bit buffer may give some back
    const joined = new Uint8Array(kept.length + more.length);
    joined.set(kept); joined.set(more, kept.length);
    input = joined; ip = Math.min(ip, 8);
  };
  const flush = () => {
    if (op === WINDOW) return;
    const part = out.subarray(WINDOW, op);
    for (let i = 0; i < part.length; i++) crc = CRC_TABLE[(crc ^ part[i]) & 255] ^ crc >>> 8;
    size = size + part.length >>> 0; produced += part.length;
    if (sink(part) === false) stopped = true;            // the reader has enough data
    out.copyWithin(0, op - WINDOW, op); op = WINDOW;
  };
  const bits = n => {
    while (held < n) { if (ip >= input.length) throw truncated(); hold |= input[ip++] << held; held += 8; }
    const value = hold & (1 << n) - 1;
    hold >>>= n; held -= n;
    return value;
  };
  const symbol = table => {
    while (held < 15 && ip < input.length) { hold |= input[ip++] << held; held += 8; }
    const entry = table[hold & table.length - 1], l = entry & 15;
    if (!entry) throw ip >= input.length && offset >= source.size ? truncated() : damaged();
    if (l > held) throw truncated();
    hold >>>= l; held -= l;
    return entry >> 4;
  };
  const dynamicTables = () => {
    const nLiteral = bits(5) + 257, nDistance = bits(5) + 1, nCode = bits(4) + 4;
    const codeLengths = new Uint8Array(19), lengths = new Uint8Array(nLiteral + nDistance);
    for (let i = 0; i < nCode; i++) codeLengths[CODE_ORDER[i]] = bits(3);
    const codes = huffmanTable(codeLengths);
    for (let i = 0; i < lengths.length;) {
      const s = symbol(codes);
      if (s < 16) { lengths[i++] = s; continue; }
      if (s === 16 && i === 0) throw damaged();
      const value = s === 16 ? lengths[i - 1] : 0;
      let repeat = s === 16 ? 3 + bits(2) : s === 17 ? 3 + bits(3) : 11 + bits(7);
      if (i + repeat > lengths.length) throw damaged();
      while (repeat--) lengths[i++] = value;
    }
    return [huffmanTable(lengths.subarray(0, nLiteral)), huffmanTable(lengths.subarray(nLiteral))];
  };
  const byte = () => { if (ip >= input.length) throw truncated(); return input[ip++]; };

  while (!stopped) {
    await refill();
    if (ip >= input.length) break;
    if (input[ip] !== 0x1f || input[ip + 1] !== 0x8b) {
      if (members && input.subarray(ip).every(b => b === 0)) break;            // zero padding is allowed
      throw members ? new InputError(`${source.name}: there are unexpected bytes after the gzip data.`) : damaged();
    }
    ip += 3;
    const flags = byte(); ip += 6;
    if (flags & 4) { const n = byte() | byte() << 8; ip += n; }
    if (flags & 8) while (byte());
    if (flags & 16) while (byte());
    if (flags & 2) ip += 2;
    hold = held = size = produced = 0; crc = -1;

    for (let last = 0; !last && !stopped;) {
      await refill();
      last = bits(1);
      const type = bits(2);
      if (type === 3) throw damaged();
      if (type === 0) {                                  // stored block
        ip -= held >> 3; hold = held = 0;                // give whole unused bytes back
        let n = byte() | byte() << 8;
        if ((n ^ 0xffff) !== (byte() | byte() << 8)) throw damaged();
        if (ip + n > input.length) throw truncated();
        for (; n > 0; n--) { out[op++] = input[ip++]; if (op >= WINDOW + ROOM) flush(); }
        continue;
      }
      const [literals, distances] = type === 1 ? [FIXED_LITERALS, FIXED_DISTANCES] : dynamicTables();
      for (;;) {
        if (op >= WINDOW + ROOM) { flush(); if (stopped) break; }
        if (input.length - ip < 64) await refill();
        let s = symbol(literals);
        if (s < 256) { out[op++] = s; continue; }
        if (s === 256) break;
        s -= 257;
        if (s > 28) throw damaged();
        let length = LENGTH_BASE[s] + bits(LENGTH_EXTRA[s]);
        const d = symbol(distances);
        if (d > 29) throw damaged();
        const distance = DIST_BASE[d] + bits(DIST_EXTRA[d]);
        if (distance > produced + op - WINDOW) throw damaged();
        for (let from = op - distance; length > 0; length--) out[op++] = out[from++];
      }
    }
    if (stopped) break;
    flush();
    ip -= held >> 3; hold = held = 0;
    if (ip + 8 > input.length) throw truncated();
    const u32 = p => (input[p] | input[p + 1] << 8 | input[p + 2] << 16 | input[p + 3] << 24) >>> 0;
    if (!stopped && (u32(ip) !== ~crc >>> 0 || u32(ip + 4) !== size)) throw damaged();
    ip += 8; members++;
  }
}

// Sends the plain bytes of a file to sink, gzip or not. The file content decides, not the name.
async function readPlain(source, sink) {
  if (source.size === 0) throw new InputError(`${source.name}: the file is empty.`);
  const magic = await source.read(0, Math.min(2, source.size));
  if (magic[0] === 0x1f && magic[1] === 0x8b) return gunzip(source, sink);
  const CHUNK = 1 << 22;
  for (let p = 0; p < source.size; p += CHUNK)
    if (sink(await source.read(p, Math.min(source.size, p + CHUNK))) === false) return;
}
