// look.hpp - colours, fonts and the parts (widgets) of the 3GZ window. They look the same on every system,
// and they have the same colours and letters as the report (report/report.css).
#pragma once
#include <FL/Fl_Button.H>
#include <FL/Fl_SVG_Image.H>
#include <FL/Fl_Scroll.H>
#include <FL/Fl_Widget.H>

#include <string>
#include <utility>
#include <vector>

#include "answer.hpp"

namespace gz {

constexpr Fl_Color colour(unsigned rrggbb) { return rrggbb << 8; }
constexpr Fl_Color INK = colour(0x161B26), SOFT = colour(0x5A6475), LINE = colour(0xDDE2EA), PALE = colour(0xF3F6FA), PAPER = colour(0xFFFFFF),
                   DIFFERENT = colour(0x8B0F50), SAME = colour(0xCBD2DC), ALARM = colour(0xFCEBF3), NOTE = colour(0xE9F1FA), RING = colour(0xF0A500);
Fl_Color genomeColour(char label);                       // A blue, B orange, C green

constexpr Fl_Font PLAIN = FL_HELVETICA, BOLD = FL_HELVETICA_BOLD, ITALIC = FL_HELVETICA_ITALIC, MONO = FL_COURIER;
void chooseFonts();                                      // the normal font of each system. Call this once, before the first window

// A box with round corners. outside = the colour around it. dashed: the border is a broken line.
struct Box { int radius; Fl_Color fill, border; int thick; };
void drawBox(int x, int y, int w, int h, const Box& box, Fl_Color outside, bool dashed = false);
void drawBadge(int x, int y, int w, int h, char label, Fl_Color outside);   // the letter of a genome. B has stripes, C has dots

std::string cutMiddle(const std::string& text, int width);   // "a long na...me.fna", for the current font

// Text that is broken into lines. "*" switches italic on and off, "#" bold - only with rich text, never for file names.
class Text : public Fl_Widget {
 public:
  Text(int size, Fl_Color ink, Fl_Color paper = PAPER, Fl_Font font = PLAIN);
  void say(const std::string& plain) { set(plain, false); }
  void rich(const std::string& marked) { set(marked, true); }
  const std::string& text() const { return words; }      // without the marks
  int need(int width);                                   // the height of the text at this width
 protected:
  void draw() override;
 private:
  void set(const std::string& text, bool marked);
  struct Part { std::string text; Fl_Font font; bool space; };   // space = there is a space before it
  struct Placed { std::string text; Fl_Font font; int x, line; };
  std::string words;
  std::vector<Part> parts;
  std::vector<Placed> placed;
  int size, lines = 0, brokenAt = -1;
  Fl_Color ink, paper;
  Fl_Font font;
};

class Button : public Fl_Button {
 public:
  enum Style { NORMAL, PRIMARY, LINK };
  static constexpr int EDGE = 4;                         // free space around the button, for the ring that shows the keyboard focus
  Button(const char* label, Style style, int size = 16, Fl_Color paper = PAPER);
  int needWidth();
  int fittingSize();                                     // the size of the text that has room in the button, and selects this font
  int needHeight() const;
  int handle(int event) override;
  void behind(Fl_Color colour) { paper = colour; }
  static bool keysUsed;                                  // did the user press a key after the last click? Only then the ring is useful
 protected:
  void draw() override;
 private:
  Style style;
  Fl_Color paper;
  bool over = false;
};

class Progress : public Fl_Widget {
 public:
  Progress() : Fl_Widget(0, 0, 10, 10) {}
  void part(double share);                               // 0 ... 1
 protected:
  void draw() override;
 private:
  double done = 0;
};

// The blue line with the name, at the top of the window.
class Header : public Fl_Widget {
 public:
  Header() : Fl_Widget(0, 0, 10, 10) {}
 protected:
  void draw() override;
};

// The picture from the logo: a zoom from a short piece to a whole genome with a few SNPs.
class Zoom : public Fl_Widget {
 public:
  Zoom();
 protected:
  void draw() override;
 private:
  Fl_SVG_Image picture;
};

// The background of a note.
class Panel : public Fl_Widget {
 public:
  Panel() : Fl_Widget(0, 0, 10, 10) {}
 protected:
  void draw() override { drawBox(x(), y(), w(), h(), {8, NOTE, NOTE, 0}, PAPER); }
};

// One line of the result: the letter of a genome, its name and its file.
class GenomeLine : public Fl_Widget {
 public:
  static constexpr int HEIGHT = 30;
  GenomeLine() : Fl_Widget(0, 0, 10, 10) {}
  using Fl_Widget::show;
  void show(const GenomeAnswer& answer) { genome = answer; show(); redraw(); }
 protected:
  void draw() override;
 private:
  GenomeAnswer genome;
};

// The table with one line for each pair of genomes.
class Table : public Fl_Widget {
 public:
  Table() : Fl_Widget(0, 0, 10, 10) {}
  void show(std::vector<PairAnswer> list) { pairs = std::move(list); redraw(); }
  using Fl_Widget::show;
  int need(int width);
 protected:
  void draw() override;
 private:
  int layout(int width, bool paint);
  static void drawGraph(int x, int y, int w, int h, const std::vector<Bar>& bars, Fl_Color notAligned);
  std::vector<PairAnswer> pairs;
};

std::vector<std::string> breakLines(const std::string& text, int width);   // for the current font

void setIcon();                                          // the icon of all windows
void styleScrollbar(Fl_Scroll& scroll);

}  // namespace gz
