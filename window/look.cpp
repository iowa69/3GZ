// look.cpp - see look.hpp.
#include "look.hpp"

#include <FL/Fl.H>
#include <FL/Fl_Window.H>
#include <FL/fl_draw.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <tuple>

#include "../engine/embedded.hpp"
#include "../engine/settings.hpp"

namespace gz {

Fl_Color genomeColour(char label) { return label == 'A' ? colour(0x004E9A) : label == 'B' ? colour(0xC44F00) : colour(0x008573); }

void chooseFonts() {
#if defined(_WIN32)
  Fl::set_font(PLAIN, " Segoe UI"); Fl::set_font(BOLD, "BSegoe UI"); Fl::set_font(ITALIC, "ISegoe UI"); Fl::set_font(MONO, " Consolas");
#elif defined(__APPLE__)
  Fl::set_font(PLAIN, "HelveticaNeue"); Fl::set_font(BOLD, "HelveticaNeue-Bold"); Fl::set_font(ITALIC, "HelveticaNeue-Italic"); Fl::set_font(MONO, "Menlo-Regular");
#else
  Fl::set_font(PLAIN, " sans"); Fl::set_font(BOLD, "Bsans"); Fl::set_font(ITALIC, "Isans"); Fl::set_font(MONO, " monospace");
#endif
}

// ---------------------------------------------------------------- smooth shapes
// On Linux, FLTK draws curves with rough edges. So we calculate small pictures of the curves, for the real pixels of the screen.

namespace {

struct Colour { double r, g, b; };
Colour split(Fl_Color c) { return {double(c >> 24 & 255), double(c >> 16 & 255), double(c >> 8 & 255)}; }

float pixelsPerUnit() {                                  // 2 on a screen with 200% scaling
#ifdef __APPLE__
  return 2;                                              // macOS makes the picture smaller if the screen is simple
#else
  return std::max(1.0f, fl_graphics_driver->scale());
#endif
}

using Paint = std::function<Fl_Color(double x, double y)>;   // the colour at a point, in units from the top left corner

// Each pixel is the mean of 4 x 4 points.
std::unique_ptr<Fl_RGB_Image> paintPicture(int w, int h, float scale, const Paint& paint) {
  const int W = std::max(1, int(std::lround(float(w) * scale))), H = std::max(1, int(std::lround(float(h) * scale)));
  auto* data = new uchar[std::size_t(W) * std::size_t(H) * 3];
  uchar* p = data;
  for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
    Colour sum{0, 0, 0};
    for (int i = 0; i < 16; i++) {
      const Colour c = split(paint((x + (i % 4 + 0.5) / 4) * w / W, (y + (i / 4 + 0.5) / 4) * h / H));
      sum.r += c.r; sum.g += c.g; sum.b += c.b;
    }
    *p++ = uchar(std::lround(sum.r / 16)); *p++ = uchar(std::lround(sum.g / 16)); *p++ = uchar(std::lround(sum.b / 16));
  }
  auto image = std::make_unique<Fl_RGB_Image>(data, W, H, 3);
  image->alloc_array = 1;                                // the image deletes the data
  image->scale(w, h, 0, 1);
  return image;
}

// Is a point inside a box with round corners? The box begins at (0, 0).
bool insideRound(double x, double y, double w, double h, double radius) {
  if (x < 0 || y < 0 || x > w || y > h) return false;
  const double dx = std::max({radius - x, x - (w - radius), 0.0}), dy = std::max({radius - y, y - (h - radius), 0.0});
  return dx * dx + dy * dy <= radius * radius;
}

// Pictures that were already painted. They stay until the program ends, because FLTK needs an open display to delete them.
using Key = std::tuple<int, int, int, int, Fl_Color, Fl_Color, Fl_Color, float>;
Fl_RGB_Image& remembered(const Key& key, const std::function<std::unique_ptr<Fl_RGB_Image>()>& make) {
  static auto& pictures = *new std::map<Key, std::unique_ptr<Fl_RGB_Image>>;
  auto& picture = pictures[key];
  if (!picture) picture = make();
  return *picture;
}

}  // namespace

void drawBox(int x, int y, int w, int h, const Box& box, Fl_Color outside, bool dashed) {
  const int r = std::min({box.radius, w / 2, h / 2}), t = box.thick;
  const float scale = pixelsPerUnit();
  fl_rectf(x + r, y, w - 2 * r, h, box.fill);
  fl_rectf(x, y + r, w, h - 2 * r, box.fill);
  if (t > 0) {
    fl_color(box.border);
    const auto side = [&](int from, int length, const std::function<void(int, int)>& piece) {   // one straight side of the border
      if (!dashed) { piece(from, length); return; }
      const int dash = 9, count = std::max(1, (length + dash) / (2 * dash));   // dashes and gaps of about equal length
      for (int i = 0; i < count; i++) {
        const int a = from + int(i64(length) * (4 * i + 1) / (4 * count)), b = from + int(i64(length) * (4 * i + 3) / (4 * count));
        piece(a, b - a);
      }
    };
    side(x + r, w - 2 * r, [&](int from, int length) { fl_rectf(from, y, length, t); fl_rectf(from, y + h - t, length, t); });
    side(y + r, h - 2 * r, [&](int from, int length) { fl_rectf(x, from, t, length); fl_rectf(x + w - t, from, t, length); });
  }
  for (int corner = 0; corner < 4 && r > 0; corner++) {
    const bool right = corner & 1, low = corner & 2;
    remembered({corner, r, t, 0, box.fill, box.border, outside, scale}, [&] {
      return paintPicture(r, r, scale, [&](double px, double py) {
        const double dx = right ? px : r - px, dy = low ? py : r - py, far = dx * dx + dy * dy;   // from the centre of the round corner
        return far > r * r ? outside : t > 0 && far > (r - t) * (r - t) ? box.border : box.fill;
      });
    }).draw(right ? x + w - r : x, low ? y + h - r : y);
  }
}

void drawBadge(int x, int y, int w, int h, char label, Fl_Color outside) {
  const float scale = pixelsPerUnit();
  const Fl_Color ground = genomeColour(label);
  remembered({label, w, h, -1, ground, 0, outside, scale}, [&] {
    return paintPicture(w, h, scale, [&](double px, double py) -> Fl_Color {
      if (!insideRound(px, py, w, h, 5)) return outside;
      if (label == 'B' && std::fmod((px + h - py) / std::sqrt(2.0), 9) > 7) return colour(0xD3712F);
      if (label == 'C' && std::hypot(std::fmod(px, 8) - 4, std::fmod(py, 8) - 4) < 1.4) return colour(0x4FAB9D);
      return ground;
    });
  }).draw(x, y);
  const char text[2] = {label, 0};
  fl_font(BOLD, h * 2 / 3);
  fl_color(PAPER);
  fl_draw(text, x, y, w, h, FL_ALIGN_CENTER, nullptr, 0);
}

// ---------------------------------------------------------------- text

namespace {

int widthOf(const std::string& text) { return int(std::ceil(fl_width(text.data(), int(text.size())))); }
bool startsLetter(const std::string& text, std::size_t i) { return i >= text.size() || (static_cast<unsigned char>(text[i]) & 0xC0) != 0x80; }   // UTF-8

// How many bytes of the text fit into the width? At least one letter, so every loop ends.
std::size_t fitting(const std::string& text, int width) {
  std::size_t n = 1;
  while (!startsLetter(text, n)) n++;
  for (std::size_t next = n; next < text.size();) {
    next++;
    while (!startsLetter(text, next)) next++;
    if (widthOf(text.substr(0, next)) > width) break;
    n = next;
  }
  return n;
}

}  // namespace

std::string cutMiddle(const std::string& text, int width) {
  if (widthOf(text) <= width) return text;
  std::vector<std::size_t> starts;                       // of each letter
  for (std::size_t i = 0; i < text.size(); i++) if (startsLetter(text, i)) starts.push_back(i);
  // The end of a file name says what it is, so both ends stay. Search for the largest number of letters that fits.
  const auto shorter = [&](std::size_t letters) { return text.substr(0, starts[(letters + 1) / 2]) + "..." + (letters / 2 ? text.substr(starts[starts.size() - letters / 2]) : ""); };
  std::size_t low = 0, high = starts.empty() ? 0 : starts.size() - 1;
  while (low < high) {
    const std::size_t middle = (low + high + 1) / 2;
    if (widthOf(shorter(middle)) <= width) low = middle; else high = middle - 1;
  }
  return starts.empty() ? text : shorter(low);
}

std::vector<std::string> breakLines(const std::string& text, int width) {
  std::vector<std::string> out;
  std::string line;
  for (std::size_t at = 0; at < text.size();) {
    const std::size_t end = std::min(text.find(' ', at), text.size());
    std::string word = text.substr(at, end - at);
    at = end + 1;
    if (!line.empty() && widthOf(line + " " + word) <= width) { line += " " + word; continue; }
    if (!line.empty()) out.push_back(line);
    while (widthOf(word) > width) {                      // a word that is longer than a line
      const std::size_t n = fitting(word, width);
      if (n >= word.size()) break;
      out.push_back(word.substr(0, n));
      word.erase(0, n);
    }
    line = word;
  }
  if (!line.empty()) out.push_back(line);
  return out;
}

Text::Text(int s, Fl_Color i, Fl_Color p, Fl_Font f) : Fl_Widget(0, 0, 10, 10), size(s), ink(i), paper(p), font(f) {}

void Text::set(const std::string& text, bool marked) {
  words.clear();
  parts.clear();
  brokenAt = -1;
  Fl_Font now = font;
  bool space = false;
  std::string part;
  const auto end = [&] { if (!part.empty()) { parts.push_back({part, now, space}); part.clear(); space = false; } };
  for (const char c : text) {
    if (marked && (c == '*' || c == '#')) { end(); const Fl_Font other = c == '*' ? ITALIC : BOLD; now = now == other ? font : other; continue; }
    words += c;
    if (c == ' ' || c == '\n') { end(); space = true; } else part += c;
  }
  end();
  redraw();
}

int Text::need(int width) {
  const int height = size * 3 / 2;
  if (width == brokenAt) return lines * height;
  brokenAt = width;
  placed.clear();
  lines = parts.empty() ? 0 : 1;
  int x = 0;
  for (std::size_t i = 0; i < parts.size(); i++) {
    Part part = parts[i];
    fl_font(part.font, size);
    const int space = part.space && x > 0 ? widthOf(" ") : 0;
    int group = widthOf(part.text);                      // a full stop after a word in italic stays with the word
    for (std::size_t j = i + 1; j < parts.size() && !parts[j].space; j++) { fl_font(parts[j].font, size); group += widthOf(parts[j].text); }
    fl_font(part.font, size);
    if (x > 0 && part.space && x + space + group > width) { x = 0; lines++; } else x += space;
    while (x + widthOf(part.text) > width) {             // a word that is longer than a line, for example a file name
      const std::size_t n = fitting(part.text, width - x);
      if (n >= part.text.size()) break;
      placed.push_back({part.text.substr(0, n), part.font, x, lines - 1});
      part.text.erase(0, n);
      x = 0; lines++;
    }
    placed.push_back({part.text, part.font, x, lines - 1});
    x += widthOf(part.text);
  }
  return lines * height;
}

void Text::draw() {
  need(w());
  fl_rectf(x(), y(), w(), h(), paper);
  fl_color(ink);
  for (const Placed& p : placed) { fl_font(p.font, size); fl_draw(p.text.data(), int(p.text.size()), x() + p.x, y() + p.line * (size * 3 / 2) + size * 6 / 5); }
}

// ---------------------------------------------------------------- buttons

bool Button::keysUsed = false;

Button::Button(const char* label, Style s, int size, Fl_Color p) : Fl_Button(0, 0, 10, 10, label), style(s), paper(p) {
  box(FL_FLAT_BOX);
  labelsize(size);
  labelfont(style == PRIMARY ? BOLD : PLAIN);
}

int Button::needWidth() { fl_font(labelfont(), labelsize()); return widthOf(label()) + 2 * (EDGE + (style == LINK ? 2 : labelsize())); }

// In a very small window, or with a wide font, the button has less room than it needs. Then its text is a little smaller.
int Button::fittingSize() {
  int size = labelsize();
  for (fl_font(labelfont(), size); size > 9 && widthOf(label()) + 2 * EDGE + (style == LINK ? 0 : 8) > w(); fl_font(labelfont(), size)) size--;
  return size;
}
int Button::needHeight() const { return labelsize() + 2 * EDGE + (style == LINK ? 10 : labelsize() + 4); }

int Button::handle(int event) {
  if (event == FL_ENTER || event == FL_LEAVE) {
    over = event == FL_ENTER && active_r();
    if (window()) window()->cursor(over ? FL_CURSOR_HAND : FL_CURSOR_DEFAULT);
    redraw();
    return 1;
  }
  if (event == FL_KEYBOARD) {
    keysUsed = true;
    if (Fl::event_key() == FL_Enter || Fl::event_key() == FL_KP_Enter) { do_callback(FL_REASON_SELECTED); return 1; }
  }
  const int used = Fl_Button::handle(event);
  if (event == FL_FOCUS && keysUsed) {                   // the keyboard can reach a button that is not visible: scroll to it
    for (Fl_Group* group = parent(); group; group = group->parent())
      if (auto* scroll = dynamic_cast<Fl_Scroll*>(group)) {
        const int above = scroll->y() - y(), below = y() + h() - scroll->y() - scroll->h();
        if (above > 0) scroll->scroll_to(0, std::max(0, scroll->yposition() - above - 20));
        else if (below > 0) scroll->scroll_to(0, scroll->yposition() + below + 20);
        if (above > 0 || below > 0) scroll->redraw();    // else a part of the frame around the button can be missing
      }
  }
  if (event == FL_FOCUS || event == FL_UNFOCUS) redraw();
  return used;
}

namespace {
Fl_Color between(Fl_Color a, Fl_Color b, double share) {   // share 0 = a, 1 = b
  const Colour p = split(a), q = split(b);
  const auto mix = [share](double u, double v) { return uchar(std::lround(u + (v - u) * share)); };
  return fl_rgb_color(mix(p.r, q.r), mix(p.g, q.g), mix(p.b, q.b));
}
}  // namespace

void Button::draw() {
  const bool on = active_r();
  const auto shade = [&](Fl_Color c) { return on ? c : between(c, paper, 0.6); };
  fl_rectf(x(), y(), w(), h(), paper);
  if (Fl::focus() == this && keysUsed) drawBox(x(), y(), w(), h(), {9, paper, RING, 3}, paper);
  const int X = x() + EDGE, Y = y() + EDGE, W = w() - 2 * EDGE, H = h() - 2 * EDGE;
  if (style == PRIMARY) drawBox(X, Y, W, H, {6, shade(over || value() ? colour(0x2B3446) : INK), INK, 0}, paper);
  if (style == NORMAL) drawBox(X, Y, W, H, {6, value() ? LINE : over ? PALE : PAPER, shade(INK), 2}, paper);
  const int size = fittingSize();
  fl_font(labelfont(), size);
  fl_color(style == PRIMARY ? PAPER : shade(INK));
  fl_draw(label(), X, Y, W, H, FL_ALIGN_CENTER, nullptr, 0);
  if (style == LINK) {
    const int length = widthOf(label());
    fl_rectf(X + (W - length) / 2, Y + H / 2 + size / 2 + 1, length, over ? 2 : 1);
  }
}

// ---------------------------------------------------------------- the other parts

void Progress::part(double share) {
  share = std::clamp(share, 0.0, 1.0);
  if (share == done) return;
  done = share;
  redraw();
}

void Progress::draw() {
  const int r = h() / 2, full = int(std::lround(done * w()));
  drawBox(x(), y(), w(), h(), {r, SAME, SAME, 0}, PAPER);
  if (full <= 0) return;
  fl_push_clip(x(), y(), full, h());                     // the left part of the same box, in the other colour
  drawBox(x(), y(), w(), h(), {r, DIFFERENT, DIFFERENT, 0}, PAPER);
  fl_pop_clip();
}

void Header::draw() {
  fl_rectf(x(), y(), w(), h(), genomeColour('A'));
  const int middle = std::max(32, (w() - 1040) / 2), base = y() + h() / 2 + 9;
  fl_color(PAPER);
  fl_font(BOLD, 26);
  fl_draw(PROGRAM, middle, base);
  const int next = middle + widthOf(PROGRAM) + 12;
  fl_font(PLAIN, 19);
  fl_draw("Trio Genome Zoom", next, base);
  const int after = next + widthOf("Trio Genome Zoom");
  fl_font(PLAIN, 15);
  const std::string version = std::string(". Version ") + VERSION;
  for (const std::string& right : {AUTHOR + version + ". Works offline.", AUTHOR + version, std::string(AUTHOR)}) {   // the longest text that has room
    const int place = w() - middle - widthOf(right);
    if (place <= after + 20) continue;
    fl_draw(right.c_str(), place, base);
    break;
  }
}

static std::string zoomPicture() {
  std::string svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1200 72\"><polygon points=\"742,0 758,0 1200,48 0,48\" fill=\"#E4EDF7\"/>"
                    "<polygon points=\"0,48 1200,48 1200,72 0,72\" fill=\"#CBD2DC\"/>";
  for (const int place : {70, 214, 229, 391, 660, 903, 1108}) svg += "<rect x=\"" + std::to_string(place) + "\" y=\"48\" width=\"3\" height=\"24\" fill=\"#8B0F50\"/>";
  return svg + "</svg>";
}
Zoom::Zoom() : Fl_Widget(0, 0, 10, 10), picture(nullptr, zoomPicture().c_str()) { picture.proportional = false; }

void Zoom::draw() {
  fl_rectf(x(), y(), w(), h(), PAPER);
  picture.scale(w(), h(), 0, 1);
  picture.draw(x(), y());
}

void GenomeLine::draw() {
  fl_rectf(x(), y(), w(), h(), PAPER);
  drawBadge(x(), y() + 2, 28, 24, genome.label, PAPER);
  const int left = x() + 40, room = w() - 40;
  fl_font(BOLD, 16);
  fl_color(INK);
  const std::string title = cutMiddle(genome.title, room * 3 / 5);
  fl_draw(title.c_str(), left, y() + 20);
  const int used = title.empty() ? 0 : widthOf(title) + 12;
  fl_font(PLAIN, 15);
  fl_color(SOFT);
  fl_draw(cutMiddle(genome.file, room - used).c_str(), left + used, y() + 20);
}

// SNPs along the first genome of the pair. Each pair has its own scale: the highest bar fills the height, and its value
// is written next to it.
void Table::drawGraph(int x, int y, int w, int h, const std::vector<Bar>& bars, Fl_Color notAligned) {
  constexpr int LABEL = 92;
  double highest = 0;
  for (const Bar& bar : bars) highest = std::max(highest, bar.snps);
  const auto edge = [&](std::size_t bar) { return x + int(std::size_t(w - LABEL) * bar / bars.size()); };
  for (std::size_t bar = 0; bar < bars.size(); bar++) {
    const int left = edge(bar), wide = std::max(1, edge(bar + 1) - left), high = highest > 0 ? int(std::ceil(bars[bar].snps / highest * (h - 6))) : 0;
    fl_rectf(left, y + h - 5, wide, 5, bars[bar].aligned ? SAME : notAligned);
    if (high > 0) fl_rectf(left, y + h - 6 - high, wide, high, DIFFERENT);
  }
  fl_font(PLAIN, 13);
  fl_color(SOFT);
  const std::string value = highest == 0 ? "no SNPs" : fixed(highest, highest < 1 ? 2 : highest < 10 ? 1 : 0) + " per 1,000";
  fl_draw(value.c_str(), x + w - LABEL + 8, y + h - 5);
}

int Table::need(int width) { return layout(width, false); }
void Table::draw() {
  fl_rectf(x(), y(), w(), h(), PAPER);
  layout(w(), true);
}

int Table::layout(int width, bool paint) {
  constexpr int LINE_HEIGHT = 23, COLUMNS = 8;
  const bool narrow = width < 900;                       // a small window: the columns stand closer together, so the answer has more room
  const int gap = narrow ? 9 : 18;
  std::array<int, COLUMNS> widths = narrow ? std::array{62, 0, 76, 102, 76, 76, 90, 76} : std::array{62, 0, 84, 110, 80, 80, 98, 84}, left{};
  int others = -gap;
  for (const int c : widths) others += c + gap;
  widths[1] = std::max(100, width - others);
  for (std::size_t i = 0; i < COLUMNS; i++) left[i] = i == 0 ? x() : left[i - 1] + widths[i - 1] + gap;
  const auto cell = [&](std::size_t column, int top, const std::string& text, Fl_Font font, int size) {   // returns the height
    fl_font(font, size);
    const std::vector<std::string> lines = breakLines(text, widths[column]);
    for (std::size_t i = 0; paint && i < lines.size(); i++) {
      const int shift = column >= 4 ? widths[column] - widthOf(lines[i]) : 0;   // numbers end at the same place
      fl_draw(lines[i].c_str(), left[column] + shift, top + int(i) * LINE_HEIGHT + 17);
    }
    return int(lines.size()) * LINE_HEIGHT;
  };

  int top = y(), height = 0;
  static const std::vector<std::string> names = {"Pair", "Answer", "ANI", "Aligned part", "SNPs", "Small indels", "Structural differences", "AAI"};
  for (int pass = 0; pass < 2; pass++) {                 // first the height of the titles, then the titles: they stand on the line
    for (std::size_t i = 0; i < COLUMNS; i++) {
      fl_font(BOLD, 15);
      fl_color(INK);
      const int own = int(breakLines(names[i], widths[i]).size()) * LINE_HEIGHT;
      if (pass == 0) height = std::max(height, own); else cell(i, top + height - own, names[i], BOLD, 15);
    }
  }
  top += height + 6;
  if (paint) fl_rectf(x(), top, width, 2, INK);
  top += 2;
  for (const PairAnswer& p : pairs) {
    top += 10;
    if (paint) { drawBadge(x(), top, 28, 24, p.first, PAPER); drawBadge(x() + 32, top, 28, 24, p.second, PAPER); fl_color(INK); }
    height = LINE_HEIGHT;
    const std::string texts[COLUMNS] = {"", p.verdict, p.ani, p.alignedFirst, p.snps, p.indels, p.structural, p.aai};
    for (std::size_t i = 1; i < COLUMNS; i++) {
      int own = cell(i, top, texts[i], i == 1 ? BOLD : PLAIN, 17);
      if (i == 3) own += cell(i, top + own, p.alignedSecond, PLAIN, 17);
      if (i == 1 && !p.along.empty()) {
        if (paint) { drawGraph(left[1], top + own + 2, widths[1], 24, p.along, genomeColour(p.first)); fl_color(INK); }
        own += 28;
      }
      height = std::max(height, own);
    }
    top += height + 9;
    if (paint) fl_rectf(x(), top, width, 1, LINE);
    top += 1;
  }
  return top - y();
}

void setIcon() {
  static std::vector<std::unique_ptr<Fl_SVG_Image>> icons;
  std::vector<const Fl_RGB_Image*> list;
  const std::string svg(embedded("icon.svg"));
  for (const int size : {16, 32, 48, 128, 256}) {
    icons.push_back(std::make_unique<Fl_SVG_Image>(nullptr, svg.c_str()));
    if (icons.back()->fail()) return;                    // then the window has the standard icon of the system
    icons.back()->resize(size, size);
    icons.back()->normalize();
    list.push_back(icons.back().get());
  }
  Fl_Window::default_icons(list.data(), int(list.size()));
}

void styleScrollbar(Fl_Scroll& scroll) {
  for (Fl_Scrollbar* bar : {&scroll.scrollbar, &scroll.hscrollbar}) {
    bar->box(FL_FLAT_BOX);
    bar->color(PALE);
    bar->selection_color(colour(0xA9B3C2));
    bar->slider(FL_FLAT_BOX);
    bar->visible_focus(0);
    bar->linesize(40);
  }
}

}  // namespace gz
