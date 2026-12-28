// gzip.cpp - reads plain and gzip files piece by piece (RFC 1951 and RFC 1952).
//
// There are two ways to decode the same data. The careful way reads one symbol at a time and checks
// everything. The quick way does the same for whole groups of symbols, but only far away from the ends
// of the buffers. It stops BEFORE anything unusual, so only the careful way has to report problems.
#include <algorithm>
#include <array>
#include <bit>
#include <cerrno>
#include <cstring>
#include <fstream>
#include <new>
#include <system_error>

#include "engine.hpp"

namespace gz {
namespace {

using Sink = std::function<bool(const u8*, std::size_t)>;

constexpr std::size_t CHUNK = std::size_t(1) << 22;      // we read this much from the disk at once
constexpr std::size_t WINDOW = 32768;                    // a match can go back this far
constexpr std::size_t ROOM = std::size_t(1) << 21;       // the sink gets pieces of about this size
constexpr std::size_t HEAD = 400;                        // checkFileKind wants to see this many bytes at once
constexpr std::size_t KEPT = 8;                          // old bytes in front of a chunk: the bit buffer may give some back
constexpr const char* NOT_OPENED = "this file cannot be opened. You may not have permission to read it, or another program is using it.";

// ---------------------------------------------------------------- the file

// in ... end are the bytes that are in memory and not used yet.
class DiskFile {
 public:
  explicit DiskFile(const SourceFile& file) : in(file.memory.data()), end(in + file.memory.size()), name(file.name) {
    if (in) return;                                      // everything is already there
    mustBeFile(file);
    errno = 0;
    stream.open(file.path, std::ios::binary);
    if (!stream) {
      if (errno == ENOMEM) throw std::bad_alloc();
      refuse(errno == EMFILE || errno == ENFILE ? "this file cannot be opened. The programs on this computer have too many open files." : NOT_OPENED);
    }
    std::error_code error;
    onDisk = std::filesystem::file_size(file.path, error);
    if (error) unreadable();
    if (onDisk == 0) refuse("the file is empty.");
    buffer.resize(KEPT + std::size_t(std::min<u64>(CHUNK, onDisk)));
    in = end = buffer.data() + KEPT;
  }

  // Loads the next chunk when all bytes in memory are used. false = this is the end of the file.
  bool more() {
    if (onDisk == 0) return false;
    std::memmove(buffer.data(), end - KEPT, KEPT);
    const std::size_t size = std::size_t(std::min<u64>(CHUNK, onDisk));
    stream.read(reinterpret_cast<char*>(buffer.data() + KEPT), std::streamsize(size));
    // Some systems report a broken disk like the end of the file. So we compare with the size of the file.
    if (std::size_t(stream.gcount()) != size) unreadable();
    onDisk -= size;
    in = buffer.data() + KEPT; end = in + size;
    return true;
  }
  bool ended() { return in == end && !more(); }
  u64 left() const { return u64(end - in) + onDisk; }

  [[noreturn]] void refuse(const char* why) const { throw InputError(name + ": " + why); }

  const u8 *in, *end;

 private:
  [[noreturn]] void unreadable() const { refuse("this file cannot be read to its end. Was it moved or changed, or is the disk damaged?"); }

  std::string name;
  std::ifstream stream;
  u64 onDisk = 0;                                        // bytes that are not in memory yet
  std::vector<u8> buffer;
};

// ---------------------------------------------------------------- checksum and bytes

inline u64 load64(const u8* p) {                         // little-endian on every computer
  u64 v = 0;
  if constexpr (std::endian::native == std::endian::little) std::memcpy(&v, p, 8);
  else for (int i = 7; i >= 0; i--) v = v << 8 | p[i];
  return v;
}

inline void copy8(u8* to, const u8* from) {              // the two places may overlap
  u64 v;
  std::memcpy(&v, from, 8);
  std::memcpy(to, &v, 8);
}

// CRC[k][b] = checksum of byte b, followed by k zero bytes.
constexpr auto CRC = [] {
  std::array<std::array<u32, 256>, 16> t{};
  for (u32 b = 0; b < 256; b++) {
    u32 c = b;
    for (int i = 0; i < 8; i++) c = c & 1 ? 0xEDB88320u ^ c >> 1 : c >> 1;
    t[0][b] = c;
  }
  for (std::size_t k = 1; k < 16; k++) for (std::size_t b = 0; b < 256; b++) t[k][b] = t[0][t[k - 1][b] & 255] ^ t[k - 1][b] >> 8;
  return t;
}();

u32 addCrc(u32 crc, const u8* p, std::size_t n) {        // 16 bytes in one step ("slicing")
  for (; n >= 16; p += 16, n -= 16) {
    const u64 a = load64(p) ^ crc, b = load64(p + 8);
    crc = 0;
    for (std::size_t i = 0; i < 8; i++) crc ^= CRC[15 - i][a >> (8 * i) & 255] ^ CRC[7 - i][b >> (8 * i) & 255];
  }
  for (; n > 0; p++, n--) crc = CRC[0][(crc ^ *p) & 255] ^ crc >> 8;
  return crc;
}

// ---------------------------------------------------------------- Huffman codes

constexpr u16 LENGTH_BASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
constexpr u8 LENGTH_EXTRA[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
constexpr u16 DIST_BASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
constexpr u8 DIST_EXTRA[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
constexpr u8 CODE_ORDER[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
constexpr int END_OF_BLOCK = 256;

// An entry for the quick way:  value << 16 | flags | n << 4 | length of the code.
// Literal: value = one or two bytes, n = how many. Match: value = base of the length or distance, n = extra bits.
constexpr u32 LITERAL = 1 << 8, END = 1 << 9;
constexpr u32 QUICK = 11;                                // bits that we look up at once

struct Code {
  enum Kind { LENGTHS, LITERALS, DISTANCES };

  // lengths = length of the code of each symbol, 0 = not used.
  // Returns false if such a set of codes cannot be right. These are the rules of zlib.
  bool build(const u8* lengths, int n, Kind k) {
    kind = k;
    count.fill(0);
    for (int s = 0; s < n; s++) count[lengths[s]]++;
    count[0] = 0;
    int left = 1, longest = 0;                           // left = codes of this length that are still free
    std::array<int, 17> place{};
    for (std::size_t l = 1; l <= 15; l++) {
      left = 2 * left - count[l];
      if (left < 0) return false;                        // more codes than possible
      if (count[l]) longest = int(l);
      place[l + 1] = place[l] + count[l];
    }
    if (left > 0 && longest > (kind == LENGTHS ? 0 : 1)) return false;   // a gap is only allowed if there is no code, or one code of 1 bit
    for (int s = 0; s < n; s++) if (lengths[s]) symbol[std::size_t(place[lengths[s]]++)] = u16(s);
    if (kind != LENGTHS) fillQuick();
    return true;
  }

  // Reads one code bit by bit. Returns symbol << 4 | length, or 0 if there is no such code.
  u32 find(u64 bits) const {
    int code = 0, first = 0, index = 0;
    for (u32 l = 1; l <= 15; l++, bits >>= 1) {
      code |= int(bits & 1);
      if (code - first < count[l]) return u32(symbol[std::size_t(index + code - first)]) << 4 | l;
      index += count[l];
      first = (first + count[l]) << 1;
      code <<= 1;
    }
    return 0;
  }

  // The entry of a code that is longer than QUICK bits.
  u32 findLong(u64 bits) const { const u32 found = find(bits); return found ? entry(found >> 4, found & 15) : 0; }

  std::array<u32, std::size_t(1) << QUICK> quick;        // index = the next bits, 0 = use findLong

 private:
  u32 entry(u32 s, u32 length) const {
    if (kind == DISTANCES) return s < 30 ? u32(DIST_BASE[s]) << 16 | u32(DIST_EXTRA[s]) << 4 | length : 0;
    if (s < 256) return s << 16 | LITERAL | 1 << 4 | length;
    if (s == END_OF_BLOCK) return END | length;
    return s < 286 ? u32(LENGTH_BASE[s - 257]) << 16 | u32(LENGTH_EXTRA[s - 257]) << 4 | length : 0;
  }

  void fillQuick() {
    quick.fill(0);
    u32 code = 0;
    std::size_t index = 0;
    for (u32 l = 1; l <= QUICK; l++, code <<= 1)
      for (int i = 0; i < count[l]; i++, code++) {
        u32 reversed = 0;                                // the first bit of a code is the lowest bit of the input
        for (u32 b = 0; b < l; b++) reversed |= (code >> b & 1) << (l - 1 - b);
        const u32 e = entry(symbol[index++], l);
        for (std::size_t at = reversed; at < quick.size(); at += std::size_t(1) << l) quick[at] = e;
      }
    if (kind != LITERALS) return;
    // Two short literals in one entry. From high to low, because quick[at >> length] must still have one literal.
    for (std::size_t at = quick.size(); at-- > 0;) {
      const u32 a = quick[at], b = quick[at >> (a & 15)], length = (a & 15) + (b & 15);
      if (a & b & LITERAL && length <= QUICK) quick[at] = (b >> 16) << 24 | (a >> 16) << 16 | LITERAL | 2 << 4 | length;
    }
  }

  Kind kind = LENGTHS;
  std::array<u16, 16> count;                             // codes of each length
  std::array<u16, 288> symbol;                           // symbols in the order of their codes
};

struct FixedCodes {
  FixedCodes() {
    std::array<u8, 288> l;
    for (std::size_t s = 0; s < 288; s++) l[s] = u8(s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8);
    literals.build(l.data(), 288, Code::LITERALS);
    l.fill(5);
    distances.build(l.data(), 32, Code::DISTANCES);
  }
  Code literals, distances;
};

// ---------------------------------------------------------------- gzip

class Gunzip {
 public:
  Gunzip(DiskFile& from, const Sink& to) : source(from), sink(to), out(WINDOW + ROOM + 300), base(out.data() + WINDOW), limit(base + ROOM), op(base), summed(base), lowest(base) {}

  void run() {
    while (!source.ended()) {                            // a gzip file has one or more members
      const u8 first = byte();
      if (first != 0x1f || source.ended() || byte() != 0x8b) {   // not at the start of the file: readPlain has looked at it
        bool zero = first == 0;                          // zeros after the last member are allowed
        while (zero && !source.ended()) zero = byte() == 0;
        if (!zero) source.refuse("there are unexpected bytes after the gzip data.");
        break;
      }
      member();
      if (stopped) return;
    }
    flush();
    if (!sent) source.refuse("the file is empty.");      // gzip data of nothing
  }

 private:
  [[noreturn]] void truncated() const { source.refuse("the gzip file is cut short. Please download it again."); }
  [[noreturn]] void damaged() const { source.refuse("the gzip data is damaged. Please download it again."); }
  [[noreturn]] void noSuchCode() { if (source.ended()) truncated(); damaged(); }

  u8 byte() {
    if (source.ended()) truncated();
    return *source.in++;
  }
  u32 bytes(int n) {
    u32 value = 0;
    for (int i = 0; i < n; i++) value |= u32(byte()) << (8 * i);
    return value;
  }
  void skip(u32 n) { for (; n > 0; n--) byte(); }

  u32 bits(int n) {
    while (held < n) { hold |= u64(byte()) << held; held += 8; }
    const u32 value = u32(hold & ((u64(1) << n) - 1));
    hold >>= n; held -= n;
    return value;
  }
  void returnBytes() {                                   // whole bytes that the bit buffer does not need go back
    source.in -= held >> 3;
    held &= 7;
    hold &= (u64(1) << held) - 1;
  }
  void toNextByte() { returnBytes(); hold = 0; held = 0; }

  int symbol(const Code& code) {
    while (held < 15 && !source.ended()) { hold |= u64(*source.in++) << held; held += 8; }
    const u32 found = code.find(hold);
    const int length = int(found & 15);
    if (!found) noSuchCode();
    if (length > held) truncated();
    hold >>= length; held -= length;
    return int(found >> 4);
  }

  void addToSum() {
    const std::size_t n = std::size_t(op - summed);
    crc = addCrc(crc, summed, n);
    size += u32(n);                                      // modulo 2^32, as in the file
    summed = op;
  }

  // Sends the new data to the sink and keeps the last 32 KB.
  void flush() {
    if (op == base) return;
    addToSum();
    const std::ptrdiff_t n = op - base;
    if (!sink(base, std::size_t(n))) stopped = true;     // the reader has enough data
    sent = true;
    std::memmove(out.data(), op - WINDOW, WINDOW);
    lowest = lowest - out.data() > n ? lowest - n : out.data();
    op = summed = base;
  }

  void member() {
    byte();                                              // the method, always 8
    const u8 flags = byte();
    skip(6);
    if (flags & 4) skip(bytes(2));                       // extra field
    if (flags & 8) while (byte()) {}                     // file name
    if (flags & 16) while (byte()) {}                    // comment
    if (flags & 2) skip(2);                              // checksum of the header

    hold = 0; held = 0; size = 0; crc = ~u32(0);
    lowest = summed = op;
    for (bool last = false; !last && !stopped;) {
      last = bits(1) == 1;
      switch (bits(2)) {
        case 0: stored(); break;
        case 1: { static const FixedCodes fixed; compressed(fixed.literals, fixed.distances); break; }
        case 2: readCodes(); compressed(literals, distances); break;
        default: damaged();
      }
    }
    if (stopped) return;
    toNextByte();
    // The first piece must not be too short for checkFileKind, so a tiny first member waits for the next one.
    if (sent || op - base >= std::ptrdiff_t(HEAD) || source.left() <= 8) flush(); else addToSum();
    if (source.left() < 8) truncated();
    if (!stopped && (bytes(4) != ~crc || bytes(4) != size)) damaged();
  }

  void stored() {
    toNextByte();
    u32 n = bytes(2);
    if ((n ^ 0xffff) != bytes(2)) damaged();
    if (n > source.left()) truncated();
    while (n > 0 && !stopped && !source.ended()) {
      const std::size_t part = std::min({std::size_t(n), std::size_t(source.end - source.in), std::size_t(limit - op)});
      std::memcpy(op, source.in, part);
      op += part; source.in += part; n -= u32(part);
      if (op >= limit) flush();
    }
  }

  void readCodes() {
    const int literalCount = int(bits(5)) + 257, distanceCount = int(bits(5)) + 1, orderCount = int(bits(4)) + 4;
    if (literalCount > 286 || distanceCount > 30) damaged();
    std::array<u8, 19> own{};
    for (int i = 0; i < orderCount; i++) own[CODE_ORDER[i]] = u8(bits(3));
    if (!literals.build(own.data(), 19, Code::LENGTHS)) damaged();   // for a moment: the code that writes the other two
    std::array<u8, 286 + 30> lengths{};
    for (int i = 0; i < literalCount + distanceCount;) {
      const int s = symbol(literals);
      if (s < 16) { lengths[std::size_t(i++)] = u8(s); continue; }
      if (s == 16 && i == 0) damaged();
      const u8 value = s == 16 ? lengths[std::size_t(i - 1)] : u8(0);
      const int repeat = int(s == 16 ? 3 + bits(2) : s == 17 ? 3 + bits(3) : 11 + bits(7));
      if (i + repeat > literalCount + distanceCount) damaged();
      std::fill_n(lengths.begin() + i, repeat, value);
      i += repeat;
    }
    if (lengths[END_OF_BLOCK] == 0) damaged();
    if (!literals.build(lengths.data(), literalCount, Code::LITERALS)) damaged();
    if (!distances.build(lengths.data() + literalCount, distanceCount, Code::DISTANCES)) damaged();
  }

  void compressed(const Code& literalCode, const Code& distanceCode) {
    for (;;) {
      quickly(literalCode, distanceCode);
      if (op >= limit) { flush(); if (stopped) return; }
      int s = symbol(literalCode);                       // the careful way
      if (s < END_OF_BLOCK) { *op++ = u8(s); continue; }
      if (s == END_OF_BLOCK) return;
      s -= 257;
      if (s > 28) damaged();
      const int length = LENGTH_BASE[s] + int(bits(LENGTH_EXTRA[s]));
      const int d = symbol(distanceCode);
      if (d > 29) noSuchCode();
      const int distance = DIST_BASE[d] + int(bits(DIST_EXTRA[d]));
      if (distance > op - lowest) damaged();             // before the start of the data
      for (int i = 0; i < length; i++, op++) *op = op[-distance];
    }
  }

  void quickly(const Code& literalCode, const Code& distanceCode) {
    const u8 *in = source.in, *const end = source.end, *const low = lowest;
    u8 *to = op, *const stop = limit - 8;
    u64 next = hold;                                     // local copies are faster
    int n = held;
    const auto refill = [&] { next |= load64(in) << n; in += (63 - n) >> 3; n |= 56; };   // now at least 56 bits
    const auto drop = [&](u32 count) { next >>= count; n -= int(count); };
    const auto take = [&](u32 count) { const u32 value = u32(next & ((u64(1) << count) - 1)); drop(count); return value; };
    const auto put = [&](u32 e) { to[0] = u8(e >> 16); to[1] = u8(e >> 24); to += e >> 4 & 3; drop(e & 15); };
    constexpr u64 MASK = (u64(1) << QUICK) - 1;

    while (end - in >= 16 && to < stop) {
      refill();
      u32 e = literalCode.quick[next & MASK];
      if (e & LITERAL) {
        put(e);
        e = literalCode.quick[next & MASK];
        if (e & LITERAL) { put(e); continue; }
        refill();
      }
      if (!e) {
        e = literalCode.findLong(next);
        if (e & LITERAL) { put(e); continue; }
      }
      if (!e || e & END) break;
      // One match needs at most 15 + 5 + 15 + 13 = 48 bits.
      const u64 nextBefore = next;
      const int nBefore = n;
      drop(e & 15);
      const u32 length = (e >> 16) + take(e >> 4 & 15);
      e = distanceCode.quick[next & MASK];
      if (!e) e = distanceCode.findLong(next);
      drop(e & 15);
      const std::ptrdiff_t distance = std::ptrdiff_t(e >> 16) + std::ptrdiff_t(take(e >> 4 & 15));
      if (!e || distance > to - low) { next = nextBefore; n = nBefore; break; }
      const u8* from = to - distance;
      u8* const last = to + length;
      while (to - from < 8 && to < last) { copy8(to, from); to += to - from; }   // a short pattern: its copies double each time
      for (; to < last; to += 8, from += 8) copy8(to, from);
      to = last;
    }
    source.in = in; op = to; hold = next; held = n;
    returnBytes();
  }

  DiskFile& source;
  const Sink& sink;
  u64 hold = 0;                                          // the next bits of the input, the lowest bit first
  int held = 0;                                          // how many
  std::vector<u8> out;                                   // the last 32 KB that were sent, then the new data
  u8 *const base, *const limit;                          // start of the new data, and where it is time to send it
  u8 *op, *summed, *lowest;                              // end of the new data; end of the part in crc; start of this member, or of out
  u32 crc = 0, size = 0;                                 // of this member
  bool sent = false, stopped = false;
  Code literals, distances;
};

}  // namespace

void mustBeFile(const SourceFile& file) {
  const auto refuse = [&file](const char* why) { throw InputError(file.name + ": " + why); };
  std::error_code problem;
  switch (std::filesystem::status(file.path, problem).type()) {
    case std::filesystem::file_type::regular: return;
    case std::filesystem::file_type::directory: refuse("this is a folder. Please choose a file."); break;
    case std::filesystem::file_type::not_found: refuse("this file does not exist."); break;
    case std::filesystem::file_type::none: refuse(NOT_OPENED); break;     // for example a folder that we may not read
    default: refuse("this is not a normal file (it may be a pipe). Please save the data in a file first.");
  }
}

void readPlain(const SourceFile& file, const Sink& sink) {
  DiskFile source(file);
  source.more();
  if (source.end - source.in >= 2 && source.in[0] == 0x1f && source.in[1] == 0x8b) { Gunzip(source, sink).run(); return; }
  do { if (!sink(source.in, std::size_t(source.end - source.in))) return; } while (source.more());
}

}  // namespace gz
