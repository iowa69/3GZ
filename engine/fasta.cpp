// fasta.cpp - reads a genome assembly and checks it.
#include <algorithm>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "engine.hpp"

namespace gz {

std::string showByte(u8 c) {                             // the letter itself, or its number if it cannot be shown
  if (c > 32 && c < 127) return std::string("\"") + char(c) + "\"";
  return "byte number " + std::to_string(c);
}

namespace {

// ---------------------------------------------------------------- letters

enum : u8 { URACIL = 6, PROTEIN = 7, SPACE = 8, GAP = 9, AMBIGUOUS = 10, FORBIDDEN = 255 };

constexpr auto CODE = [] {                               // letter -> code, or a reason to refuse it
  std::array<u8, 256> t{};
  t.fill(FORBIDDEN);
  const auto set = [&t](std::string_view all, u8 code) {
    for (const char c : all) { t[u8(c)] = code; if (c >= 'A' && c <= 'Z') t[u8(c - 'A' + 'a')] = code; }
  };
  set("A", 0); set("C", 1); set("G", 2); set("T", 3);
  set("N", UNKNOWN);
  set("RYSWKMBDHV", AMBIGUOUS);                          // two or three possible bases
  set("U", URACIL);                                      // RNA
  set("EFILPQZJOX*", PROTEIN);                           // letters that are only in proteins
  set(" \t\n\r", SPACE);
  set("-.", GAP);
  return t;
}();

// ---------------------------------------------------------------- text

// Text that is always correct UTF-8. Wrong bytes become U+FFFD, in the same way as in a web browser (WHATWG).
std::string cleanUtf8(std::string_view bytes) {
  std::string out;
  out.reserve(bytes.size());
  for (std::size_t i = 0; i < bytes.size();) {
    const u8 c = u8(bytes[i]);
    if (c < 0x80) { out += char(c); i++; continue; }
    const std::size_t more = c >= 0xC2 && c <= 0xDF ? 1 : c >= 0xE0 && c <= 0xEF ? 2 : c >= 0xF0 && c <= 0xF4 ? 3 : 0;
    u8 low = u8(c == 0xE0 ? 0xA0 : c == 0xF0 ? 0x90 : 0x80);   // limits of the second byte: no long forms, no surrogates
    u8 high = u8(c == 0xED ? 0x9F : c == 0xF4 ? 0x8F : 0xBF);
    std::size_t good = 0;
    while (good < more && i + 1 + good < bytes.size()) {
      const u8 b = u8(bytes[i + 1 + good]);
      if (b < low || b > high) break;
      low = 0x80; high = 0xBF;
      good++;
    }
    if (more > 0 && good == more) out += bytes.substr(i, 1 + more); else out += "\xEF\xBF\xBD";
    i += 1 + good;
  }
  return out;
}

// Length of the white space character at place i of a UTF-8 text, 0 = something else. The same set as in JavaScript.
std::size_t whiteSpace(std::string_view text, std::size_t i) {
  const u8 c = u8(text[i]);
  if (c == ' ' || (c >= 9 && c <= 13)) return 1;
  if (c < 0xC2) return 0;
  if (text.substr(i, 2) == "\xC2\xA0") return 2;
  const std::string_view three = text.substr(i, 3);
  if (three == "\xE1\x9A\x80" || three == "\xE2\x81\x9F" || three == "\xE3\x80\x80" || three == "\xEF\xBB\xBF") return 3;
  if (three.size() < 3 || three.substr(0, 2) != "\xE2\x80") return 0;
  const u8 last = u8(three[2]);
  return (last >= 0x80 && last <= 0x8A) || last == 0xA8 || last == 0xA9 || last == 0xAF ? 3 : 0;
}

struct Header { std::string title, name; };              // the line without spaces at both ends, and its first word

Header readHeader(const std::string& bytes) {
  const std::string text = cleanUtf8(bytes);
  std::size_t from = 0, to = 0, word = 0;                // the title is [from, to), its first word is [from, word)
  bool started = false, inWord = false;
  for (std::size_t i = 0; i < text.size();) {
    const std::size_t space = whiteSpace(text, i);
    if (space) { inWord = false; i += space; continue; }
    if (!started) { started = inWord = true; from = i; }
    to = ++i;
    if (inWord) word = to;
  }
  return {text.substr(from, to - from), text.substr(from, word - from)};
}

bool startsWith(std::string_view text, std::string_view lowerCase) {   // capital letters are the same as small ones
  if (text.size() < lowerCase.size()) return false;
  for (std::size_t i = 0; i < lowerCase.size(); i++) {
    const char c = text[i];
    if ((c >= 'A' && c <= 'Z' ? char(c - 'A' + 'a') : c) != lowerCase[i]) return false;
  }
  return true;
}

// ---------------------------------------------------------------- the file

// Reads the text piece by piece. A line end is LF, CR LF or CR.
class FastaReader {
 public:
  explicit FastaReader(const std::string& name) : file(name) {}

  void add(const u8* p, std::size_t size) {
    const u8* const end = p + size;
    if (first) {
      checkFileKind(file, p, size, false);
      if (size >= 3 && p[0] == 0xEF && p[1] == 0xBB) p += 3;   // byte order mark
      first = false;
    }
    if (seq.size() < used + size + 1) seq.resize(used + size + 1);   // one byte gives at most one place
    while (p < end) {
      if (afterReturn) { afterReturn = false; if (*p == '\n') { p++; continue; } }
      if (*p == '\n' || *p == '\r') {
        afterReturn = *p++ == '\r';
        line++; lineHasText = false;
        if (inHeader) endHeader();
      } else if (inHeader) {
        const u8* const from = p;
        while (p < end && *p != '\n' && *p != '\r') p++;
        header.append(reinterpret_cast<const char*>(from), std::min(std::size_t(p - from), LONGEST_HEADER - header.size()));
      } else if (*p == '>') {
        if (lineHasText) midLine++;
        inHeader = true; p++;
      } else {
        lineHasText = true;
        p = bases(p, end);
        if (used - walls > std::size_t(S::maxGenome)) refuse("this genome is larger than " + number(S::maxGenome / 1e6) + " million bases. 3GZ is made for bacteria and archaea.");
      }
    }
  }

  void finish() {
    if (inHeader) endHeader();
    endContig();
    wall();
    seq.resize(used);
    seq.shrink_to_fit();
  }

  Seq seq;
  std::vector<std::pair<int, char>> ambiguous;
  std::vector<Contig> contigs;                           // only those with a sequence
  i64 records = 0, midLine = 0;                          // header lines, and ">" in the middle of a line
  bool rna = false;

 private:
  // A header line is never this long. The limit only saves memory if the file has no line ends.
  static constexpr std::size_t LONGEST_HEADER = std::size_t(1) << 24;

  [[noreturn]] void refuse(const std::string& why) const { throw InputError(file + ": " + why); }

  const u8* bases(const u8* p, const u8* end) {         // copies known letters, or handles one special one
    u8* to = seq.data() + used;
    u8 code = 0;
    while (p < end && (code = CODE[*p]) <= UNKNOWN) { *to++ = code; p++; }
    if (to != seq.data() + used) { used = std::size_t(to - seq.data()); return p; }
    const std::string where = "line " + std::to_string(line), letter = std::string("\"") + char(*p) + "\"";
    if (code == URACIL) { seq[used++] = 3; rna = true; }
    else if (code == AMBIGUOUS) { ambiguous.emplace_back(int(used), char(*p & 0xDF)); seq[used++] = UNKNOWN; }   // in capital letters
    else if (code == PROTEIN) refuse(where + " has the letter " + letter + ". This looks like a protein file. Please choose the genome file (.fna).");
    else if (code == GAP) refuse(where + " has a gap character (" + letter + "). Please use the original genome, not an alignment.");
    else if (code == FORBIDDEN) refuse(where + " has a character that is not a DNA letter (" + showByte(*p) + ").");
    return p + 1;
  }

  void wall() { if (used == 0 || seq[used - 1] != WALL) { seq[used++] = WALL; walls++; } }   // records without a sequence add no second wall

  void endContig() {
    if (contigs.empty()) return;
    Contig& c = contigs.back();
    c.length = int(used) - c.start;
    if (c.length == 0) contigs.pop_back();               // a header without a sequence
  }

  void endHeader() {
    endContig();
    wall();
    records++;
    Header text = readHeader(header);
    Contig c;
    c.name = text.name.empty() ? "contig_" + std::to_string(records) : std::move(text.name);
    c.title = std::move(text.title);
    c.start = int(used);
    contigs.push_back(std::move(c));
    inHeader = false;
    header.clear();
  }

  const std::string& file;
  std::size_t used = 0, walls = 0;                       // places of seq that are filled, and how many of them are walls
  std::string header;
  i64 line = 1;
  bool first = true, inHeader = false, lineHasText = false, afterReturn = false;
};

std::string counted(std::size_t n, const char* one, const char* many) { return std::to_string(n) + (n == 1 ? one : many); }

// Gives each contig its own name. Returns how many names were changed.
std::size_t renameDuplicates(std::vector<Contig>& contigs) {
  std::unordered_set<std::string> seen;
  std::unordered_map<std::string, int> next;             // the first number to try for a name that is used again
  std::size_t duplicates = 0;
  for (Contig& c : contigs) {
    if (seen.count(c.name)) {
      duplicates++;
      int& i = next.try_emplace(c.name, 2).first->second;
      std::string name;
      do name = c.name + "_" + std::to_string(i++); while (seen.count(name));
      c.name = std::move(name);
    }
    seen.insert(c.name);
  }
  return duplicates;
}

// Most records of a gene list begin with a start codon and end with a stop codon.
bool looksLikeGenes(const Genome& g) {
  if (g.contigs.size() < 100) return false;
  int hits = 0;
  for (const Contig& c : g.contigs) {
    if (c.length % 3 != 0) continue;
    const u8 *s = g.seq.data() + c.start, *e = s + c.length;
    const bool startCodon = s[0] != 1 && s[1] == 3 && s[2] == 2;                                            // ATG GTG TTG
    const bool stopCodon = e[-3] == 3 && ((e[-2] == 0 && (e[-1] == 0 || e[-1] == 2)) || (e[-2] == 2 && e[-1] == 0));   // TAA TAG TGA
    if (startCodon && stopCodon) hits++;
  }
  return hits > double(g.contigs.size()) * 0.7;
}

int n50Of(const Genome& g) {
  std::vector<int> lengths;
  for (const Contig& c : g.contigs) lengths.push_back(c.length);
  std::sort(lengths.begin(), lengths.end(), std::greater<>());
  i64 sum = 0;
  for (const int length : lengths) { sum += length; if (sum * 2 >= g.length) return length; }
  return 0;
}

// Start of the smallest rotation (in the order of the codes) of a circle of n letters. Two candidates i and j
// are compared; the one that loses can jump over everything that was equal. At most about 3 n steps.
std::size_t leastRotation(const u8* s, std::size_t n, const Run& run) {
  std::size_t i = 0, j = 1, k = 0;
  for (u32 steps = 1; i < n && j < n && k < n; steps++) {
    if (steps % (1 << 20) == 0) run.check();
    const u8 a = s[i + k >= n ? i + k - n : i + k], b = s[j + k >= n ? j + k - n : j + k];
    if (a == b) { k++; continue; }
    if (a > b) i += k + 1; else j += k + 1;
    if (i == j) j++;
    k = 0;
  }
  return std::min(i, j);
}

}  // namespace

std::string fileName(const std::filesystem::path& file) {
  const std::filesystem::path last = file.has_filename() ? file.filename() : file.parent_path().filename();   // "folder/" -> "folder"
  std::string out;
  try {
    for (const auto c : last.u8string()) out += char(c);
  } catch (const std::exception&) {                      // Windows allows names that are not correct Unicode
    out.clear();
    for (const auto c : last.native()) out += c >= 32 && c < 127 ? char(c) : '?';
  }
  return cleanUtf8(out);
}

std::vector<std::string> shownNames(const std::vector<std::filesystem::path>& files) {
  std::map<std::string, std::vector<std::size_t>> same;  // file name -> the files that have it
  std::vector<std::string> names;
  for (const std::filesystem::path& file : files) {
    names.push_back(file.empty() ? "" : fileName(file));
    if (!file.empty()) same[names.back()].push_back(names.size() - 1);
  }
  for (const auto& [name, group] : same) {
    if (group.size() == 1) continue;
    std::vector<std::filesystem::path> folders;
    std::error_code problem;
    for (const std::size_t i : group) folders.push_back(std::filesystem::absolute(files[i], problem).lexically_normal().parent_path());
    const auto hasName = [](const std::filesystem::path& folder) { return folder.has_filename(); };
    while (std::any_of(folders.begin(), folders.end(), hasName)) {      // one folder further up each time
      std::set<std::string> different;
      for (const std::filesystem::path& folder : folders) different.insert(folder.has_filename() ? fileName(folder) : "");
      if (different.size() == group.size()) {
        for (std::size_t i = 0; i < group.size(); i++) if (folders[i].has_filename()) names[group[i]] = fileName(folders[i]) + "/" + name;
        break;
      }
      for (std::filesystem::path& folder : folders) folder = folder.parent_path();
    }
  }
  return names;                                          // the same file two times, or one folder is not enough: the plain name stays
}

void checkFileKind(const std::string& name, const u8* head, std::size_t size, bool wantReads) {
  const auto refuse = [&name](const char* why) { throw InputError(name + ": " + why); };
  const std::string_view text(reinterpret_cast<const char*>(head), std::min<std::size_t>(size, 400));
  std::string_view start = text;
  if (startsWith(start, "\xEF\xBB\xBF")) start.remove_prefix(3);       // byte order mark
  const auto isSpace = [](char c) { return c == ' ' || (c >= 9 && c <= 13) || u8(c) == 0xA0; };
  while (!start.empty() && isSpace(start[0])) start.remove_prefix(1);

  if (startsWith(text, "\x1f\x8b")) refuse("this file is compressed twice (gzip inside gzip). Please unzip it once and try again.");
  if (start.substr(0, 4) == "PK\x03\x04") refuse("this is a ZIP file. Please unzip it first and choose the .fna file inside.");
  if (startsWith(text, "\xFF\xFE") || startsWith(text, "\xFE\xFF") || text.find('\0') != std::string_view::npos)
    refuse("this is not a plain text file (it may be UTF-16 or a binary file). Please save it as plain text.");
  if (startsWith(start, "<!doctype") || startsWith(start, "<html") || startsWith(start, "<?xml")) refuse("this is a web page, not sequence data. The download probably failed.");
  if (start.substr(0, 5) == "LOCUS" && start.size() > 5 && isSpace(start[5])) refuse("this is a GenBank file. Please download the FASTA file (.fna) of the same genome.");
  if (startsWith(start, "##gff")) refuse("this is a GFF annotation file. Please choose the FASTA file (.fna).");
  if (start.empty()) refuse("the file has no text in it.");
  if (!wantReads && start[0] == '@')
    refuse("these are sequencing reads (FASTQ), not an assembly. 3GZ needs an assembled genome (FASTA) first. Reads are optional extra evidence.");
  if (wantReads && start[0] == '>') refuse("this is a FASTA file. Please put reads (FASTQ) here.");
  if (!wantReads && start[0] != '>') refuse("a FASTA file must start with a \">\" line. This file does not.");
  if (wantReads && start[0] != '@') refuse("a FASTQ file must start with an \"@\" line. This file does not.");
}

Genome readGenome(const SourceFile& file, char label, Warnings& warnings, Run& run) {
  Genome g;
  g.label = label;
  g.file = file.name;
  const std::string& name = g.file;
  const auto refuse = [&name](const std::string& why) { throw InputError(name + ": " + why); };
  const auto warn = [&](const char* code, const std::string& text) { warnings.push_back({code, name + ": " + text}); };

  FastaReader reader(name);
  readPlain(file, [&](const u8* data, std::size_t size) { run.check(); reader.add(data, size); return true; });
  reader.finish();
  g.seq = std::move(reader.seq);
  g.ambiguous = std::move(reader.ambiguous);
  g.contigs = std::move(reader.contigs);

  if (g.contigs.empty()) refuse("the file has a header line but no sequence.");
  if (const std::size_t empty = std::size_t(reader.records) - g.contigs.size())
    warn("empty_contig", counted(empty, " record has", " records have") + " no sequence. We skipped " + (empty == 1 ? "it." : "them."));
  if (const std::size_t n = renameDuplicates(g.contigs))
    warn("duplicate_name", counted(n, " contig has", " contigs have") + " a name that is already used. We added a number to the name.");
  g.title = g.contigs[0].title;

  for (Contig& c : g.contigs) {
    std::array<int, 6> own{};
    for (int i = c.start; i < c.start + c.length; i++) own[g.seq[std::size_t(i)]]++;
    c.gc = own[1] + own[2];
    c.known = own[0] + own[1] + own[2] + own[3];
    c.unknown = own[UNKNOWN];
    for (std::size_t i = 0; i < 4; i++) g.count[i] += own[i];
    g.known += c.known;
    g.unknown += c.unknown;
    g.length += c.length;
  }
  if (g.known == 0) refuse("the sequence has only unknown letters (N).");
  if (g.known < S::minGenome) refuse("the sequence has only " + std::to_string(g.known) + " known bases. We need at least " + std::to_string(S::minGenome) + ".");
  g.n50 = n50Of(g);
  g.reverse = reverseComplement(g.seq.data(), g.seq.size());

  if (looksLikeGenes(g))
    warn("genes_only", "this looks like a list of genes, not a genome. Most records start with a start codon and end with a stop codon. Please use the .fna file of the whole genome.");
  if (g.unknown > g.length / 20.0)
    warn("many_n", fixed(100.0 * g.unknown / g.length, 1) + "% of the letters are unknown (N). An unknown letter is never counted as a match or as a SNP.");
  if (g.contigs.size() > 1000)
    warn("many_contigs", "the assembly has " + std::to_string(g.contigs.size()) + " contigs. It is very fragmented.");
  if (reader.midLine)
    warn("header_in_line", counted(std::size_t(reader.midLine), " \">\" is", " \">\" are") + " in the middle of a line, probably because two files were joined without a line end. We started a new contig there.");
  if (reader.rna) warn("rna", "the file has the RNA letter U. We read U as T.");
  return g;
}

int Genome::contigAt(int p) const {
  const auto after = std::upper_bound(contigs.begin() + 1, contigs.end(), p, [](int place, const Contig& c) { return place < c.start; });
  return int(after - contigs.begin()) - 1;
}

Seq reverseComplement(const u8* seq, std::size_t size) {
  Seq out(size);
  for (std::size_t i = 0; i < size; i++) { const u8 c = seq[size - 1 - i]; out[i] = c < 4 ? u8(3 - c) : c; }
  return out;
}

std::string letters(const Seq& seq, int from, int to) {
  std::string out;
  for (int i = from; i < to; i++) out += "ACGTN|"[seq[std::size_t(i)]];
  return out;
}

// Each contig is written from its smallest rotation, on the smaller one of the two strands.
std::string canonicalChecksum(const Genome& genome, Run& run) {
  std::vector<std::string> strands(genome.contigs.size() * 2);
  run.pool.each(strands.size(), [&](std::size_t task) {
    run.check();
    const Contig& c = genome.contigs[task / 2];
    const std::size_t n = std::size_t(c.length), start = std::size_t(c.start);
    const u8* s = task % 2 == 0 ? genome.seq.data() + start : genome.reverse.data() + (genome.seq.size() - start - n);
    const std::size_t from = leastRotation(s, n, run);
    Sha256 sum;
    sum.add(s + from, n - from);
    sum.add(s, from);
    strands[task] = sum.hex();
  });
  std::vector<std::string> contigs;
  for (std::size_t i = 0; i < strands.size(); i += 2) contigs.push_back(std::min(strands[i], strands[i + 1]));
  std::sort(contigs.begin(), contigs.end());
  Sha256 all;
  for (std::size_t i = 0; i < contigs.size(); i++) {
    if (i) all.add("\n", 1);
    all.add(contigs[i].data(), contigs[i].size());
  }
  return all.hex();
}

}  // namespace gz
