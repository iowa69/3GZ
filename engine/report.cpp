// report.cpp - writes the report: one HTML file with the numbers, the code that draws them, the style, the fonts and the icon.
//
// The page holds three blocks of JSON. "data-results" are all numbers without the long lists, "data-detail" are the long
// lists in a short form (report/pack.js reads it), and "data-settings" are the settings, limits and sources.
// The page opens from a file, without internet. Its Content-Security-Policy tells the browser to load and send nothing.
#include <array>
#include <cmath>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "embedded.hpp"
#include "engine.hpp"

namespace gz {
namespace {

std::string replaceAll(std::string_view text, std::string_view from, std::string_view to) {
  std::string out;
  for (std::size_t at = 0;;) {
    const std::size_t next = text.find(from, at);
    out += text.substr(at, next == std::string_view::npos ? next : next - at);
    if (next == std::string_view::npos) return out;
    out += to;
    at = next + from.size();
  }
}

// File names come from the user: they must never become HTML.
std::string escaped(std::string_view text) {
  std::string out;
  for (const char c : text) {
    if (c == '&') out += "&amp;";
    else if (c == '<') out += "&lt;";
    else if (c == '>') out += "&gt;";
    else if (c == '"') out += "&quot;";
    else if (c == '\'') out += "&#39;";
    else out += c;
  }
  return out;
}

// "2026-12-28 12:03" -> "28 December 2026 at 12:03". Any other text stays as it is.
std::string longDate(const std::string& made) {
  static constexpr const char* MONTHS[] = {"January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"};
  static constexpr std::string_view shape = "0000-00-00 00:00";
  if (made.size() != shape.size()) return made;
  for (std::size_t i = 0; i < made.size(); i++)
    if (shape[i] == '0' ? made[i] < '0' || made[i] > '9' : made[i] != shape[i]) return made;
  const int month = (made[5] - '0') * 10 + made[6] - '0', day = (made[8] - '0') * 10 + made[9] - '0';
  if (month < 1 || month > 12) return made;
  return std::to_string(day) + " " + MONTHS[month - 1] + " " + made.substr(0, 4) + " at " + made.substr(11);
}

// ---------------------------------------------------------------- the long lists

void addText(Json& json, const std::vector<u8>& bytes) { json.raw('"' + base64(bytes.data(), bytes.size()) + '"'); }

// One column of a list: 32-bit integers, low byte first. -1 = no value. A column without any value is left out.
template <class Item, class Get>
void column(Json& json, const char* name, const std::vector<Item>& list, const Get& get) {
  std::vector<u8> bytes(list.size() * 4);
  u8* to = bytes.data();
  bool any = false;
  for (const Item& item : list) {
    const std::optional<int> value = get(item);
    any = any || value.has_value();
    const u32 x = u32(value.value_or(-1));
    for (int shift = 0; shift < 32; shift += 8) *to++ = u8(x >> shift);
  }
  if (!any) return;
  json.key(name);
  addText(json, bytes);
}

void addVariants(Json& json, const std::vector<Variant>& list) {
  // The median of an even number of reads can end in .5, so it is stored doubled.
  const auto doubled = [](const std::optional<double>& reads) { return reads ? std::optional<int>(int(*reads * 2)) : std::nullopt; };
  const auto snpOnly = [](const Variant& v, u8 base) { return v.type == SNP ? std::optional<int>(base) : std::nullopt; };
  const auto verdict = [](const Evidence& e) { return e.verdict == NOT_TESTED ? std::nullopt : std::optional<int>(e.verdict); };
  json.open('{');
  column(json, "type", list, [](const Variant& v) { return int(v.type); });
  column(json, "block", list, [](const Variant& v) { return v.block; });
  column(json, "a", list, [](const Variant& v) { return v.a; });
  column(json, "b", list, [](const Variant& v) { return v.b; });
  column(json, "length", list, [](const Variant& v) { return v.length; });
  column(json, "ref", list, [&](const Variant& v) { return snpOnly(v, v.ref); });
  column(json, "alt", list, [&](const Variant& v) { return snpOnly(v, v.alt); });
  column(json, "last", list, [](const Variant& v) { return v.last; });
  column(json, "zone", list, [](const Variant& v) { return int(v.zone); });
  column(json, "orf", list, [](const Variant& v) { return v.orf; });
  column(json, "effect", list, [](const Variant& v) { return int(v.effect); });
  column(json, "aaFrom", list, [](const Variant& v) { return v.aaFrom; });
  column(json, "aaTo", list, [](const Variant& v) { return v.aaTo; });
  column(json, "codon", list, [](const Variant& v) { return v.codon; });
  column(json, "readA", list, [&](const Variant& v) { return verdict(v.reads[0]); });
  column(json, "readB", list, [&](const Variant& v) { return verdict(v.reads[1]); });
  column(json, "readAOwn", list, [&](const Variant& v) { return doubled(v.reads[0].own); });
  column(json, "readAOther", list, [&](const Variant& v) { return doubled(v.reads[0].other); });
  column(json, "readBOwn", list, [&](const Variant& v) { return doubled(v.reads[1].own); });
  column(json, "readBOther", list, [&](const Variant& v) { return doubled(v.reads[1].other); });
  json.close();
}

void addBlocks(Json& json, const std::vector<Block>& list) {
  json.open('{');
  column(json, "strand", list, [](const Block& x) { return x.strand; });
  column(json, "a", list, [](const Block& x) { return x.a; });
  column(json, "b", list, [](const Block& x) { return x.b; });
  column(json, "lengthA", list, [](const Block& x) { return x.lengthA; });
  column(json, "lengthB", list, [](const Block& x) { return x.lengthB; });
  column(json, "forwardB", list, [](const Block& x) { return x.forwardB; });
  column(json, "contigA", list, [](const Block& x) { return x.contigA; });
  column(json, "contigB", list, [](const Block& x) { return x.contigB; });
  column(json, "matches", list, [](const Block& x) { return x.matches; });
  column(json, "mismatches", list, [](const Block& x) { return x.mismatches; });
  column(json, "inverted", list, [](const Block& x) { return int(x.inverted); });
  column(json, "otherContig", list, [](const Block& x) { return int(x.otherContig); });
  column(json, "moved", list, [](const Block& x) { return int(x.moved); });
  json.close();
}

void addOrfs(Json& json, const std::vector<Orf>& list) {
  json.open('{');
  column(json, "strand", list, [](const Orf& o) { return o.strand; });
  column(json, "start", list, [](const Orf& o) { return o.start; });
  column(json, "end", list, [](const Orf& o) { return o.end; });
  json.close();
}

void addSegments(Json& json, const std::vector<Segment>& list) {
  json.open('[');
  for (const Segment& s : list) {
    json.open('{').field("contig", s.contig).field("start", s.start).field("length", s.length).field("kind", s.kind)
        .field("elsewhere", s.elsewhere).field("repeated", s.repeated);
    if (s.partner) json.field("partner", *s.partner);
    json.close();
  }
  json.close();
}

// Bases need 2 bits each. Unknown letters and walls are a separate list of runs: start, length, code, start, ...
void addSequence(Json& json, const Seq& seq) {
  std::vector<u8> bits((seq.size() + 3) / 4);
  std::vector<i64> runs;
  for (std::size_t i = 0; i < seq.size();) {
    if (seq[i] < 4) { bits[i >> 2] = u8(bits[i >> 2] | seq[i] << (i & 3) * 2); i++; continue; }
    std::size_t end = i;
    while (end < seq.size() && seq[end] == seq[i]) end++;
    for (const std::size_t x : {i, end - i, std::size_t(seq[i])}) runs.push_back(i64(x));
    i = end;
  }
  json.open('{').field("length", i64(seq.size())).key("bits");
  addText(json, bits);
  json.field("runs", runs).close();
}

std::string detailJson(const Comparison& c) {
  const auto rounded = [](double x, double steps) {       // to 1/steps; a tie goes up
    const double whole = std::floor(x * steps);
    return (x * steps - whole >= 0.5 ? whole + 1 : whole) / steps;
  };
  Json json;
  json.open('{').key("genomes").open('[');
  for (const Genome& g : c.genomes) {
    json.open('{').field("label", std::string_view(&g.label, 1)).key("contigs").open('[');
    for (const Contig& x : g.contigs) json.open('{').field("name", x.name).field("start", x.start).field("length", x.length).close();
    json.close().key("sequence");
    addSequence(json, g.seq);
    json.close();
  }
  json.close().key("orfs").open('[');
  for (const Orfs& o : c.orfs) addOrfs(json, o.list);
  json.close().key("pairs").open('{');
  for (std::size_t i = 0; i < c.pairs.size(); i++) {
    const PairDetail& d = c.details[i];
    json.key(c.pairs[i].name).open('{').field("count", i64(d.variants.size())).key("variants");
    addVariants(json, d.variants);
    json.field("blockCount", i64(d.blocks.size())).key("blocks");
    addBlocks(json, d.blocks);
    json.key("segments").open('[');
    for (const std::vector<Segment>& list : d.segments) addSegments(json, list);
    json.close().key("proteins").open('[');
    for (const ProteinPair& p : d.proteins) json.open('[').value(p.a).value(p.b).value(rounded(p.identity, 100)).value(rounded(p.coverage, 10)).close();
    json.close().close();
  }
  json.close();
  if (c.three) {                                         // positions in genome A where only A, only B or only C has another base, and where all three differ
    json.key("three").open('{');
    for (std::size_t i = 0; i < 4; i++) column(json, std::array{"A", "B", "C", "all"}[i], c.three->sites[i], [](int p) { return p; });
    json.close();
  }
  json.close();
  return json.take();
}

std::string settingsJson() {
  Json json;
  json.open('{').field("program", PROGRAM).field("fullName", FULL_NAME).field("version", VERSION).key("settings").open('[');
  for (const Setting& s : SETTINGS) json.open('{').field("name", s.name).field("value", s.value).field("origin", s.origin).field("why", s.why).field("source", s.source).close();
  json.close().key("limits").open('[');
  for (const Limit& l : LIMITS) json.open('{').field("name", l.name).field("value", l.value).field("text", l.text).field("source", l.source).field("critic", l.critic).close();
  json.close().key("sources").open('[');
  for (const Source& s : SOURCES) json.open('{').field("name", s.name).field("citation", s.citation).field("doi", s.doi).close();
  json.close().close();
  return json.take();
}

// ---------------------------------------------------------------- the page

std::string dataUrl(const char* type, const char* file) {
  const std::string_view bytes = embedded(file);
  return std::string("data:") + type + ";base64," + base64(bytes.data(), bytes.size());
}

std::string style() {
  const auto font = [](const char* family, const char* weight, const char* file) {
    return std::string("@font-face { font-family: '") + family + "'; font-weight: " + weight + "; src: url(" + dataUrl("font/woff2", file) + ") format('woff2'); }\n";
  };
  // The font licence asks that its text travels with the fonts, so it is inside every report too.
  return "/*\n" + replaceAll(embedded("OFL.txt"), "*/", "* /") + "\n*/\n" + font("Atkinson Hyperlegible Next", "400", "a-400-normal.woff2")
       + font("Atkinson Hyperlegible Next", "700", "a-700-normal.woff2") + font("Atkinson Hyperlegible Mono", "500", "m-400.woff2") + std::string(embedded("report.css"));
}

// "</script" inside a script would end it. In JSON, "<" can always be written as \u003c.
std::string dataBlock(const char* id, const std::string& json) {
  return std::string("<script type=\"application/json\" id=\"") + id + "\">" + replaceAll(json, "<", "\\u003c") + "</script>\n";
}

}  // namespace

std::string reportHtml(const Comparison& c, const std::string& made) {
  std::string files;
  for (const Genome& g : c.genomes) files += (files.empty() ? "" : ", ") + escaped(g.file);
  const std::string program = PROGRAM;

  std::string html = "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
    "<meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data: blob:; font-src data:; base-uri 'none'; form-action 'none'\">\n"
    "<title>" + program + " report: " + files + "</title>\n"
    "<link rel=\"icon\" type=\"image/png\" href=\"" + dataUrl("image/png", "icon.png") + "\"><link rel=\"icon\" type=\"image/svg+xml\" href=\"" + dataUrl("image/svg+xml", "icon.svg") + "\">\n"
    "<style>" + style() + "</style></head><body><div id=\"report\"><div style=\"padding:40px\"><h2>" + program + " report</h2><p>Genomes: " + files + "."
    + (made.empty() ? "" : " Made on " + escaped(longDate(made)) + ".") + " " + FULL_NAME + ", version " + VERSION + ".</p><p>Result checksum: " + c.digest + "</p>\n"
    "<p>The report opens in a moment. If this text stays, the graphs cannot be drawn here. Please download the file and open it in a current version of Chrome, Edge, Firefox or Safari.</p></div></div>\n";
  html += dataBlock("data-results", resultsJson(c, made));
  html += dataBlock("data-detail", detailJson(c));
  html += dataBlock("data-settings", settingsJson());
  html += "<script>(() => {\n'use strict';\n";
  // charts.js and stats.js are helpers, core.js makes the shared context, then one file for each part of the page. The order matters only for report.js: it starts everything.
  for (const char* name : {"base.js", "guide.js", "explain.js", "charts.js", "pack.js", "stats.js", "core.js", "answer.js", "size.js", "kmers.js", "synteny.js", "zoom.js", "events.js", "letters.js", "proteins.js", "reads.js", "three.js", "why.js", "about.js", "report.js"})
    html += std::string("// ===== ") + name + " =====\n" + std::string(embedded(name)) + "\n";
  html += "renderReport(document.getElementById('report'), readData('data-results'), unpackDetail(readData('data-detail')));\n})();</script></body></html>\n";
  return html;
}

}  // namespace gz
