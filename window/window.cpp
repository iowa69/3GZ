// window.cpp - see window.hpp.
#include "window.hpp"

#include <FL/Fl.H>
#include <FL/Fl_Native_File_Chooser.H>
#include <FL/Fl_Tooltip.H>
#include <FL/fl_draw.H>
#ifdef __APPLE__
#include <FL/platform.H>
#endif

#include <algorithm>
#include <cstdlib>
#include <exception>
#include <system_error>
#include <thread>
#include <tuple>
#include <utility>

#include "../engine/command.hpp"
#include "../engine/settings.hpp"
#include "system.hpp"

namespace fs = std::filesystem;

namespace gz {

namespace {

constexpr int MARGIN = 32, WIDEST = 1040, NARROWEST = 860, HEADER = 50, SPACE = 20, PAD = 18;

bool endsWith(const std::string& name, const std::string& end) {   // end is in small letters
  if (name.size() < end.size()) return false;
  for (std::size_t i = 0; i < end.size(); i++) {
    const char c = name[name.size() - end.size() + i];
    if ((c >= 'A' && c <= 'Z' ? c + 32 : c) != end[i]) return false;
  }
  return true;
}
bool looksLikeReads(const std::string& name) {
  for (const char* end : {".fastq", ".fq", ".fastq.gz", ".fq.gz"}) if (endsWith(name, end)) return true;
  return false;
}

u64 bytesOf(const fs::path& file) {
  std::error_code problem;
  const auto size = fs::file_size(file, problem);
  return problem ? 0 : u64(size);
}
std::string sizeText(u64 bytes) { return bytes < 1000000 ? std::to_string((bytes + 999) / 1000) + " kB" : fixed(double(bytes) / 1e6, 1) + " MB"; }

bool sameFile(const fs::path& x, const fs::path& y) {
  std::error_code problem;
  return fs::equivalent(x, y, problem) && !problem;
}

// The files of a drop: one path in each line. On Linux they are addresses such as file:///home/me/my%20genome.fna
std::vector<fs::path> droppedFiles(const std::string& text) {
  std::vector<fs::path> out;
  for (std::size_t at = 0; at < text.size();) {
    const std::size_t end = std::min(text.find_first_of("\r\n", at), text.size());
    std::string line = text.substr(at, end - at);
    at = end + 1;
    line = line.substr(0, line.find('\0'));
    if (line.rfind("file://", 0) == 0) {
      line = line.substr(std::min(line.find('/', 7), line.size()));   // without the name of the computer
      std::string plain;
      for (std::size_t i = 0; i < line.size(); i++) {
        const auto digit = [&](std::size_t k) { const char c = k < line.size() ? line[k] : ' '; return c >= '0' && c <= '9' ? c - '0' : (c | 32) >= 'a' && (c | 32) <= 'f' ? (c | 32) - 'a' + 10 : -1; };
        if (line[i] == '%' && digit(i + 1) >= 0 && digit(i + 2) >= 0) { plain += char(digit(i + 1) * 16 + digit(i + 2)); i += 2; } else plain += line[i];
      }
      line = plain;
    }
    if (!line.empty()) out.push_back(pathOf(line));
  }
  return out;
}

bool sameInputs(const std::vector<Input>& x, const std::vector<Input>& y) {
  return std::equal(x.begin(), x.end(), y.begin(), y.end(), [](const Input& a, const Input& b) { return a.fasta == b.fasta && a.reads == b.reads; });
}

std::string shortened(const std::string& text, std::size_t most) {   // some warnings contain a very long name
  if (text.size() <= most) return text;
  while (most > 0 && (static_cast<unsigned char>(text[most]) & 0xC0) == 0x80) most--;   // not inside a letter
  return text.substr(0, most) + "...";
}

std::string genomeName(int card) { return std::string("genome ") + char('A' + card); }

}  // namespace

// ---------------------------------------------------------------- one card

Card::Card(char c) : Fl_Group(0, 0, 10, 10), letter(c), choose("Choose assembly (FASTA)", Button::NORMAL), reads("Add reads (FASTQ)", Button::NORMAL, 15), remove("Remove", Button::LINK, 15) { end(); }

int Card::need(int) const { return PAD + 32 + 36 + choose.needHeight() + 34 + reads.needHeight() + PAD - Button::EDGE; }

void Card::arrange() {
  const int left = x() + PAD - Button::EDGE;
  choose.resize(left, y() + PAD + 32 + 36, std::min(choose.needWidth(), w() - 2 * PAD + 2 * Button::EDGE), choose.needHeight());
  reads.resize(left, choose.y() + choose.h() + 34, std::min(reads.needWidth(), w() - 2 * PAD + 2 * Button::EDGE), reads.needHeight());
  remove.resize(x() + w() - PAD + Button::EDGE - remove.needWidth(), y() + PAD - 2, remove.needWidth(), remove.needHeight());
}

void Card::refresh() {
  std::string tip, text = textOf(files.fasta);
  for (const fs::path& file : files.reads) text += "\n" + textOf(file);
  for (const char c : text) tip += c == '@' ? "@@" : std::string(1, c);   // FLTK draws a symbol for a single @
  copy_tooltip(tip.empty() ? nullptr : tip.c_str());
  if (files.fasta.empty() && files.reads.empty()) remove.hide(); else remove.show();
  redraw();
}

void Card::mark(bool dropHere, bool problem) {
  if (drop == dropHere && wrong == problem) return;
  drop = dropHere; wrong = problem;
  redraw();
}

void Card::drawFile(int top, const std::string& name, const std::string& size, Fl_Font font, Fl_Color ink) {
  fl_font(PLAIN, 15);
  const int room = w() - 2 * PAD, end = size.empty() ? 0 : int(fl_width(size.c_str())) + 10;
  fl_font(font, 16);
  const std::string text = cutMiddle(name, room - end);
  fl_color(ink);
  fl_draw(text.c_str(), x() + PAD, top + 17);
  const int next = x() + PAD + int(fl_width(text.c_str())) + 10;
  fl_font(PLAIN, 15);
  fl_color(SOFT);
  fl_draw(size.c_str(), next, top + 17);
}

void Card::draw() {
  const bool full = !files.fasta.empty();
  const auto name = [this](std::size_t i) { return i < names.size() ? names[i] : ""; };   // without memory, refresh() can fail before it sets the names
  const Fl_Color ground = wrong ? ALARM : drop ? PALE : PAPER;
  fl_rectf(x(), y(), w(), h(), PAPER);
  drawBox(x(), y(), w(), h(), {12, ground, wrong ? DIFFERENT : genomeColour(letter), 3}, PAPER, !full && !wrong);
  drawBadge(x() + PAD, y() + PAD, 30, 26, letter, ground);
  fl_font(BOLD, 21);
  fl_color(INK);
  const std::string title = std::string("Genome ") + letter;
  fl_draw(title.c_str(), x() + PAD + 40, y() + PAD + 21);
  if (full) drawFile(y() + PAD + 34, name(0), sizeText(bytesOf(files.fasta)), BOLD, INK);
  else drawFile(y() + PAD + 34, letter == 'C' ? "No assembly yet (optional)" : "No assembly yet", "", PLAIN, SOFT);
  const int below = choose.y() + choose.h() + 5;
  if (files.reads.empty()) drawFile(below, "No reads (optional)", "", PLAIN, SOFT);
  else {
    std::string all;
    u64 bytes = 0;
    for (std::size_t i = 0; i < files.reads.size(); i++) { all += (i ? ", " : "") + name(i + 1); bytes += bytesOf(files.reads[i]); }
    drawFile(below, all, sizeText(bytes), PLAIN, INK);
  }
  for (Button* button : {&choose, &reads, &remove}) { button->behind(ground); draw_child(*button); }
}

// ---------------------------------------------------------------- the message box

Message::Message() : Fl_Group(0, 0, 10, 10), words(17, INK, ALARM), details(0, 0, 10, 10), copy("Copy this text", Button::NORMAL, 15, ALARM) {
  end();
  details.buffer(buffer);
  details.box(FL_FLAT_BOX);
  details.textfont(MONO);
  details.textsize(14);
  details.wrap_mode(Fl_Text_Display::WRAP_AT_BOUNDS, 0);
  copy.callback([](Fl_Widget*, void* self) {
    char* text = static_cast<Message*>(self)->buffer.text();
    Fl::copy(text, int(std::char_traits<char>::length(text)), 1);
    std::free(text);
  }, this);
  hide();
}

void Message::say(const std::string& text, const std::string& technical) {
  words.say(text);
  buffer.text(technical.c_str());
  if (technical.empty()) { details.hide(); copy.hide(); } else { details.show(); copy.show(); }
  if (text.empty()) hide(); else show();
  redraw();
}

int Message::need(int width) { return words.need(width - 47) + 28 + (details.visible() ? 130 + 12 + copy.needHeight() : 0); }

void Message::arrange() {
  words.resize(x() + 27, y() + 14, w() - 47, words.need(w() - 47));
  details.resize(x() + 27, words.y() + words.h() + 10, w() - 47, 126);
  copy.resize(x() + 27 - Button::EDGE, details.y() + details.h() + 6, copy.needWidth(), copy.needHeight());
}

void Message::draw() {
  drawBox(x(), y(), w(), h(), {8, ALARM, ALARM, 0}, PAPER);
  fl_rectf(x(), y(), 8, h(), DIFFERENT);
  draw_children();
}

// ---------------------------------------------------------------- the window

namespace {

std::vector<fs::path> askWithDialog(Fl_Native_File_Chooser::Type type, const char* title, const char* filter, const std::string& name) {
  Fl_Native_File_Chooser dialog(type);
  dialog.title(title);
  if (*filter) dialog.filter(filter);                    // each system adds the line for all files itself
  if (!name.empty()) dialog.preset_file(name.c_str());
  dialog.options(Fl_Native_File_Chooser::SAVEAS_CONFIRM | Fl_Native_File_Chooser::NEW_FOLDER | Fl_Native_File_Chooser::PREVIEW);
  std::vector<fs::path> out;
  if (dialog.show() == 0) for (int i = 0; i < dialog.count(); i++) if (const char* file = dialog.filename(i); file && *file) out.push_back(pathOf(file));
  return out;
}

}  // namespace

Window::Window(bool openThem)
    : Fl_Double_Window(1104, 780, FULL_NAME),
      page(0, HEADER, 1104, 730),
      title(32, INK, PAPER, BOLD), lead(18, INK),
      cards{{Card('A'), Card('B'), Card('C')}},
      compareButton("Compare the genomes", Button::PRIMARY, 19), exampleButton("Open the example", Button::NORMAL, 19), hint(17, SOFT),
      step(19, INK, PAPER, BOLD), seconds(16, INK), stopButton("Stop", Button::NORMAL, 16),
      answerTitle(28, INK, PAPER, BOLD),
      certainty(17, INK), more(17, INK), meaning(15, SOFT), warningTitle(18, INK, NOTE, BOLD), warnings(16, INK, NOTE), savedText(16, SOFT),
      openButton("Open the report", Button::PRIMARY, 17), saveAsButton("Save the report as...", Button::NORMAL, 17), listsButton("Save the lists (TSV, VCF)...", Button::NORMAL, 17), againButton("New comparison", Button::LINK, 17),
      helpTitle(22, INK, PAPER, BOLD), help{{Text(16, INK), Text(16, INK), Text(16, INK), Text(16, INK)}},
      bottom(0, 0, 10, 10), openReports(openThem) {
  page.end();
  end();
  color(PAPER);
  page.box(FL_FLAT_BOX);
  page.color(PAPER);
  page.type(Fl_Scroll::VERTICAL);
  styleScrollbar(page);
  resizable(this);

  title.say("Are these genomes the same?");
  lead.say("3GZ compares two or three assemblies, and no more. It zooms from the whole genome down to each SNP. Your files stay on this computer.");
  meaning.rich("#How to read the table.# ANI = average nucleotide identity of the aligned bases. AAI = average amino acid identity of the predicted proteins. SNPs and indels are counted in the aligned part. A small indel has fewer than 50 bases. A structural difference has 50 bases or more: an extra, missing, replaced, inverted or moved piece. The small graph shows the first genome of the pair from its start to its end. Plum bars: SNPs per 1,000 aligned bases. Each graph has its own scale, and the number is the value of its highest bar. The line below is grey where the genomes align. Where less than half of the bases align, it has the genome colour, and there is no bar.");
  warningTitle.say("Check your files first");
  helpTitle.say("Which files do I need?");
  help[0].rich("#FASTA (needed).# The assembled genome. At NCBI, open the genome page, choose Download, and select \"Genome sequences (FASTA)\". The file name often ends in .fna. A .gz file is fine. A .zip file must be unzipped first.");
  help[1].rich("#FASTQ (optional).# The sequencing reads of the same sample. They help to separate real differences from assembly errors. Reads alone are not enough.");
  help[2].rich("#The example.# Three *Bacillus subtilis* genomes from NCBI: GCF_000009045.1 (strain 168), GCF_000789275.1 (a second assembly of strain 168) and GCF_000209795.2 (natto BEST195). It takes a few seconds.");
  help[3].rich("#Limits.# 3GZ is made for bacteria and archaea, up to 20 million bases per genome. For more than three genomes, use other tools.");

  ask = [](Question question, const std::string& name) {
    switch (question) {
      case ASK_ASSEMBLY: return askWithDialog(Fl_Native_File_Chooser::BROWSE_FILE, "Choose an assembly (FASTA)", "FASTA\t*.{fna,fa,fasta,fas,gz,txt}", "");
      case ASK_READS: return askWithDialog(Fl_Native_File_Chooser::BROWSE_MULTI_FILE, "Choose the reads (FASTQ). You can choose several files", "FASTQ\t*.{fastq,fq,gz,txt}", "");
      case ASK_REPORT: return askWithDialog(Fl_Native_File_Chooser::BROWSE_SAVE_FILE, "Save the report", "", name);
      // Not BROWSE_SAVE_DIRECTORY: on a Mac and in KDE it asks for the name of a new file.
      default: return askWithDialog(Fl_Native_File_Chooser::BROWSE_DIRECTORY, "Choose a place. 3GZ makes a new folder there for the lists", "", "");
    }
  };

  callback([](Fl_Widget* w, void*) { static_cast<Window*>(w)->close(); });
  for (Card& card : cards) {                             // each button is inside its card, and the card is in the window
    card.choose.callback([](Fl_Widget* button, void*) {
      Window& w = static_cast<Window&>(*button->window());
      if (const auto files = w.ask(ASK_ASSEMBLY, ""); !files.empty()) w.add(files, static_cast<Card*>(button->parent())->letter - 'A', ASSEMBLY);
    });
    card.reads.callback([](Fl_Widget* button, void*) {
      Window& w = static_cast<Window&>(*button->window());
      if (const auto files = w.ask(ASK_READS, ""); !files.empty()) w.add(files, static_cast<Card*>(button->parent())->letter - 'A', READS);
    });
    card.remove.callback([](Fl_Widget* button, void*) {
      Window& w = static_cast<Window&>(*button->window());
      static_cast<Card*>(button->parent())->files = {};
      w.say("");
      w.refresh();
    });
  }
  compareButton.callback([](Fl_Widget*, void* w) {
    std::vector<Input> inputs = static_cast<Window*>(w)->chosen();
    if (inputs.size() >= 2) static_cast<Window*>(w)->start(std::move(inputs));
  }, this);
  exampleButton.callback([](Fl_Widget*, void* w) { static_cast<Window*>(w)->start({}); }, this);
  stopButton.callback([](Fl_Widget*, void* self) {
    Window& w = *static_cast<Window*>(self);
    // The key that started the comparison can still be down, and Stop has the focus now.
    if (Button::keysUsed && std::chrono::steady_clock::now() - w.begin < std::chrono::milliseconds(700)) return;
    w.stopping = true;
    w.work.stop();
    w.refresh();
  }, this);
  openButton.callback([](Fl_Widget*, void* w) { static_cast<Window*>(w)->openReport(); }, this);
  saveAsButton.callback([](Fl_Widget*, void* w) { static_cast<Window*>(w)->saveReportAs(); }, this);
  listsButton.callback([](Fl_Widget*, void* w) { static_cast<Window*>(w)->saveListsIn(); }, this);
  againButton.callback([](Fl_Widget*, void* w) { static_cast<Window*>(w)->startAgain(); }, this);

  // The first size: comfortable, but never larger than the free part of the screen.
  int X, Y, W, H;
  Fl::screen_work_area(X, Y, W, H);
  size(std::min(1104, W - 20), std::min(800, H - 50));
  size_range(std::min(860, w()), std::min(480, h()));    // a small screen with large letters has less room than that
  position(X + (W - w()) / 2, Y + std::max(30, (H - h()) / 2));
  refresh();
  Fl::add_check(tellFailure, this);
}

Window::~Window() {
  Fl::remove_check(tellFailure, this);
  Fl::remove_timeout(addWaiting, this);
  Fl::remove_timeout(tick, this);
}

void Window::resize(int X, int Y, int W, int H) {
  const bool changed = W != w() || H != h();
  Fl_Double_Window::resize(X, Y, W, H);
  if (changed) guarded([this] { arrange(); });
}

void Window::draw() {
  const auto before = fl_clip_region();
  guarded([&] {
    try { Fl_Double_Window::draw(); }
    catch (...) {                                        // FLTK has a small stack of clip regions: take away what is left there
      for (int i = 0; i < 10 && fl_clip_region() != before; i++) fl_pop_clip();
      throw;
    }
  });
}

void Window::arrange() {
  header.resize(0, 0, w(), HEADER);
  const int before = page.yposition(), sideways = page.xposition();
  page.scroll_to(0, 0);
  page.resize(0, HEADER, w(), h() - HEADER);
  const int whole = std::max(w(), NARROWEST), width = std::min(WIDEST, whole - 2 * MARGIN), left = (whole - width) / 2;
  page.type(whole > w() ? Fl_Scroll::BOTH : Fl_Scroll::VERTICAL);   // the cards and the table need some room. In a very small window, the page also moves sideways
  int top = HEADER;

  const auto place = [&](Text& text, int space) { if (!text.visible()) return; const int height = text.need(width); text.resize(left, top, width, height); top += height + space; };
  const auto row = [&](std::initializer_list<Button*> buttons) {
    int at = left - Button::EDGE, height = 0;
    for (Button* button : buttons) {
      if (!button->visible()) continue;
      if (at > left && at + button->needWidth() > left + width) { at = left - Button::EDGE; top += height + 2; }
      button->resize(at, top, button->needWidth(), button->needHeight());
      at += button->w() + 6;
      height = std::max(height, button->h());
    }
    for (Button* button : buttons) if (button->visible() && button->y() == top) button->position(button->x(), top + (height - button->h()) / 2);
    top += height;
  };

  // On a small screen, or with large letters, the buttons below the cards are more important than the picture.
  const bool low = h() < 540;
  if (low) zoom.hide(); else { zoom.show(); zoom.resize(0, top, whole, 46); top += 46; }
  top += low ? 10 : 18;
  place(title, 4);
  place(lead, low ? 10 : 16);
  const int cardWidth = (width - 2 * SPACE) / 3, cardHeight = cards[0].need(cardWidth);
  for (std::size_t i = 0; i < 3; i++) {
    cards[i].Fl_Widget::resize(left + int(i) * (cardWidth + SPACE), top, cardWidth, cardHeight);
    cards[i].arrange();
  }
  top += cardHeight + (low ? 10 : 16);
  if (message.visible()) {
    message.Fl_Widget::resize(left, top, width, message.need(width));
    message.arrange();
    top += message.h() + 12;
  }
  if (running) {
    place(step, 6);
    progress.resize(left, top, width, 18);
    top += 18 + 6;
    stopButton.resize(left + width - stopButton.needWidth() + Button::EDGE, top, stopButton.needWidth(), stopButton.needHeight());
    seconds.resize(left, top + 8, width - stopButton.w() - 10, seconds.need(width - stopButton.w() - 10));
    top += std::max(stopButton.h(), seconds.h() + 8) + 12;
  } else {
    row({&compareButton, &exampleButton});
    top += 4;
    place(hint, 14);
  }
  if (haveResult) {
    top += 8;
    place(answerTitle, 10);
    for (GenomeLine& line : genomeLines) if (line.visible()) { line.resize(left, top, width, GenomeLine::HEIGHT); top += GenomeLine::HEIGHT; }
    top += 10;
    table.resize(left, top, width, table.need(width));
    top += table.h() + 12;
    place(certainty, more.visible() ? 6 : 14);
    place(more, 14);
    if (warnings.visible()) {
      warningTitle.resize(left + 20, top + 12, width - 40, warningTitle.need(width - 40));
      warnings.resize(left + 20, warningTitle.y() + warningTitle.h() + 2, width - 40, warnings.need(width - 40));
      warningPanel.resize(left, top, width, warningTitle.h() + warnings.h() + 28);
      top += warningPanel.h() + 12;
    }
    row({&openButton, &saveAsButton, &listsButton, &againButton});
    top += 4;
    place(savedText, 10);
    place(meaning, 16);
  }
  top += 10;
  place(helpTitle, 6);
  for (Text& text : help) place(text, 8);
  bottom.resize(left, top, 10, 16);
  top += 16;

  page.init_sizes();
  page.scroll_to(std::clamp(sideways, 0, whole - w()), std::clamp(before, 0, std::max(0, top - HEADER - page.h())));
  redraw();
}

void Window::refresh() {
  const Advice advice = nextStep();
  if (!advice.problem.empty() && !running && message.text().empty()) say(advice.problem);
  std::vector<fs::path> files;
  for (const Card& card : cards) { files.push_back(card.files.fasta); files.insert(files.end(), card.files.reads.begin(), card.files.reads.end()); }
  const std::vector<std::string> names = shownNames(files);
  auto next = names.begin();
  for (Card& card : cards) {
    const auto end = next + 1 + std::ptrdiff_t(card.files.reads.size());
    card.names.assign(next, end);
    next = end;
    card.refresh();
    if (running) card.deactivate(); else card.activate();
    const auto isAbout = [this](const std::string& name) { return !name.empty() && message.visible() && message.text().rfind(name + ":", 0) == 0; };
    card.mark(false, std::any_of(card.names.begin(), card.names.end(), isAbout));
  }
  // The answer stays when the user chooses other files. Then its title says that it is not about them.
  answerTitle.say((used.empty() ? "The example: " : sameInputs(used, chosen()) ? "" : "Last comparison: ") + outcome.answer.headline);
  if (advice.ready) compareButton.activate(); else compareButton.deactivate();
  hint.say(advice.hint);
  if (stopping) stopButton.deactivate(); else stopButton.activate();
  const auto visible = [](bool yes, std::initializer_list<Fl_Widget*> list) { for (Fl_Widget* w : list) if (yes) w->show(); else w->hide(); };
  visible(!running, {&compareButton, &exampleButton});
  visible(!running && !advice.hint.empty(), {&hint});
  visible(running, {&step, &progress, &seconds, &stopButton});
  visible(haveResult, {&answerTitle, &table, &certainty, &meaning, &openButton, &saveAsButton, &listsButton, &againButton, &savedText});
  visible(haveResult && !more.text().empty(), {&more});
  visible(haveResult && !warnings.text().empty(), {&warningPanel, &warningTitle, &warnings});
  for (std::size_t i = 0; i < 3; i++) visible(haveResult && i < outcome.answer.genomes.size(), {&genomeLines[i]});
  arrange();
}

void Window::say(const std::string& text, const std::string& details) { message.say(text, details); }

std::vector<Input> Window::chosen() const {
  std::vector<Input> out;
  for (const Card& card : cards) if (!card.files.fasta.empty()) out.push_back(card.files);
  return out;
}

// What the user should do next. A problem stays in the window until it is solved.
Window::Advice Window::nextStep() const {
  for (const Card& card : cards) if (!card.files.reads.empty() && card.files.fasta.empty()) {
    const std::string letter(1, card.letter);
    return {false, "", "Genome " + letter + " has reads (FASTQ) but no assembly (FASTA). Reads alone are not enough. Please add the assembled genome, or remove the reads of genome " + letter + "."};
  }
  const bool A = !cards[0].files.fasta.empty(), B = !cards[1].files.fasta.empty(), C = !cards[2].files.fasta.empty();
  if (C && !(A && B)) return {false, "", "Please fill genome A and genome B first. Genome C is optional."};
  if (!A && !B) return {false, "Choose genome A and genome B to start. You can also drop the files on this window.", ""};
  if (!A || !B) return {false, std::string("Now choose genome ") + (A ? "B" : "A") + ".", ""};
  for (std::size_t x = 0; x < 3; x++) for (std::size_t y = x + 1; y < 3; y++)
    if (!cards[y].files.fasta.empty() && sameFile(cards[x].files.fasta, cards[y].files.fasta))
      return {true, "Genome " + std::string(1, cards[x].letter) + " and genome " + cards[y].letter + " are the same file (" + fileName(cards[x].files.fasta) + "). Did you choose it twice?", ""};
  double bases = 0;                                      // about: a gzip file has 3.5 bases in each byte
  for (const Card& card : cards) if (!card.files.fasta.empty()) bases += double(bytesOf(card.files.fasta)) * (endsWith(fileName(card.files.fasta), ".gz") ? 3.5 : 1);
  if (bases > 2e7) return {true, "Ready. These genomes are large, so the comparison can take some minutes.", ""};
  return {true, C ? "Ready." : "Ready. Genome C is optional.", ""};
}

void Window::add(const std::vector<fs::path>& files, int card, Kind kind) {
  if (running) return;                                   // the files of a running comparison do not change
  say("");
  std::vector<std::string> notes;
  std::vector<fs::path> reads;
  std::string tooMany;
  std::vector<int> filled;                               // cards that got an assembly now
  for (const fs::path& file : files) {
    std::error_code problem;
    const std::string name = fileName(file);
    if (fs::is_directory(file, problem)) { notes.push_back(name + " is a folder. Please choose the files inside it."); continue; }
    if (!fs::exists(file, problem)) { notes.push_back(name + ": 3GZ cannot find this file."); continue; }
    if (kind == READS || (kind == ANY && looksLikeReads(name))) { reads.push_back(file); continue; }
    int place = card;                                    // several assemblies at once: the others go to the next free cards
    if (card < 0 || !filled.empty()) {
      place = 0;
      while (place < 3 && !cards[std::size_t(place)].files.fasta.empty()) place++;
    }
    if (place == 3) { tooMany += (tooMany.empty() ? "" : ", ") + name; continue; }
    cards[std::size_t(place)].files.fasta = file;
    filled.push_back(place);
  }
  if (!tooMany.empty()) notes.push_back("3GZ compares two or three assemblies, and no more. All three cards are full, so we did not add " + tooMany + ".");

  if (!reads.empty() && card < 0) {                      // dropped next to the cards: only add the reads if there is no doubt
    std::vector<int> possible = filled;
    if (possible.empty()) for (int i = 0; i < 3; i++) if (!cards[std::size_t(i)].files.fasta.empty() && cards[std::size_t(i)].files.reads.empty()) possible.push_back(i);
    if (possible.size() == 1) card = possible[0];
    else notes.push_back("3GZ does not know which genome the reads belong to. Please drop them on the card of their genome.");
  }
  if (card >= 0) for (const fs::path& file : reads) {
    std::vector<fs::path>& list = cards[std::size_t(card)].files.reads;
    if (std::any_of(list.begin(), list.end(), [&](const fs::path& other) { return sameFile(file, other); }))
      notes.push_back(fileName(file) + " is already in the list of " + genomeName(card) + ". We did not add it again.");
    else list.push_back(file);
  }
  refresh();
  if (notes.empty()) {                                   // the next button can be below the visible part
    if (compareButton.active()) reveal(compareButton, hint);
    return;
  }
  std::string all;
  for (std::size_t i = 0; i < notes.size() && i < 3; i++) all += (i ? " " : "") + notes[i];
  say(all);
  arrange();
  reveal(message, message);
}

// macOS sends each file of a drop alone. Reads can only find their genome if we see all files together, so we wait until no more come.
void Window::addSoon(const fs::path& file) {
  waiting.push_back(file);
  Fl::remove_timeout(addWaiting, this);
  Fl::add_timeout(0.3, addWaiting, this);
}

void Window::addWaiting(void* self) {
  Window& w = *static_cast<Window*>(self);
  if (!w.running && !w.waiting.empty()) w.guarded([&] { w.add(std::exchange(w.waiting, {})); });   // during a run: finish() does it
}

// A message about the last click. The message box can be outside the visible part of the page, so we go there.
void Window::tell(const std::string& text, const std::string& details) {
  say(text, details);
  refresh();
  reveal(message, message);
}

// Scrolls if a part of these widgets is outside the visible part of the page.
void Window::reveal(const Fl_Widget& first, const Fl_Widget& last) {
  const int below = last.y() + last.h() + 12 - page.y() - page.h(), above = page.y() + 12 - first.y();
  if (below > 0) page.scroll_to(0, std::max(0, page.yposition() + std::min(below, -above)));
  else if (above > 0) page.scroll_to(0, std::max(0, page.yposition() - above));
}

int Window::cardAt(int x, int y) const {
  for (std::size_t i = 0; i < 3; i++) if (x >= cards[i].x() && x < cards[i].x() + cards[i].w() && y >= cards[i].y() && y < cards[i].y() + cards[i].h()) return int(i);
  return -1;
}

int Window::handle(int event) {
  if (event == FL_KEYBOARD || event == FL_SHORTCUT) Button::keysUsed = true;
  if (event == FL_PUSH && Button::keysUsed) { Button::keysUsed = false; if (Fl::focus()) Fl::focus()->redraw(); }
  switch (event) {
    case FL_DND_ENTER: case FL_DND_DRAG: case FL_DND_RELEASE: {
      if (running) return 0;
      Fl::belowmouse(this);                              // FLTK sends the dropped files to this widget
      if (event != FL_DND_RELEASE) dropCard = cardAt(Fl::event_x(), Fl::event_y());
      for (std::size_t i = 0; i < 3; i++) cards[i].mark(event != FL_DND_RELEASE && int(i) == dropCard, false);
      return 1;
    }
    case FL_DND_LEAVE:
      for (Card& card : cards) card.mark(false, false);
      return 1;
    case FL_PASTE:
      if (Fl::event_text()) add(droppedFiles(std::string(Fl::event_text(), std::size_t(std::max(0, Fl::event_length())))), dropCard);
      return 1;
    case FL_SHORTCUT:                                    // FLTK closes a window when the user presses Escape. Here, that would lose a result
      if (Fl::event_key() == FL_Escape) return 1;
      break;
    default: break;
  }
  return Fl_Double_Window::handle(event);
}

// ---------------------------------------------------------------- the run

void Window::start(std::vector<Input> inputs) {
  if (running || !mayLoseReport()) return;
  say("");
  used = inputs;
  outcome = {};                                          // the last result needs much memory
  listsFolder.clear();
  haveResult = stopping = warnedNotSaved = warnedRunning = false;
  latest = {};
  step.say("Starting");
  progress.part(0);
  seconds.say("0 s.");
  begin = lastNews = std::chrono::steady_clock::now();
  Fl::add_timeout(0.1, tick, this);
  running = true;
  try { work.start(std::move(inputs)); }
  catch (const std::exception& e) {
    running = false;
    Fl::remove_timeout(tick, this);
    say(std::string("3GZ cannot start the comparison: ") + e.what() + ". Close other programs, and try again.");
  }
  refresh();
  if (!running) return;
  stopButton.take_focus();
  reveal(step, stopButton);
}

void Window::tick(void* self) {
  Window& window = *static_cast<Window*>(self);
  if (!window.work.ended()) Fl::repeat_timeout(0.1, tick, self);   // first of all: without it the window never sees the end
  else { window.guarded([&] { window.finish(); }); return; }
  window.guarded([&] { window.showNews(); });
}

void Window::showNews() {
  const auto now = std::chrono::steady_clock::now();
  const Work::News news = work.news();
  if (news.step != latest.step || news.text != latest.text) {
    latest = news;
    lastNews = now;
    if (!stopping) step.say("Step " + std::to_string(news.step) + " of " + std::to_string(news.steps) + ". " + news.text);
    progress.part(news.steps > 0 ? double(news.step - 1) / news.steps : 0);
    const int old = step.h();
    if (step.need(step.w()) != old) arrange();
  }
  const auto passed = [&](auto since) { return std::chrono::duration_cast<std::chrono::seconds>(now - since).count(); };
  std::string text = std::to_string(passed(begin)) + " s.";
  if (stopping) text += " Stopping.";
  else if (!waiting.empty()) text += " 3GZ adds your new files after this comparison.";
  else if (passed(lastNews) >= 60) text += " This step takes longer than usual. Large or distant genomes need more time. You can wait, or stop.";
  else text += " You can use other programs while 3GZ works.";
  if (text != seconds.text()) seconds.say(text);
}

// Most likely the memory of the computer is full. The engine has almost all of it, so the comparison must stop first.
void Window::failed() {
  failure = std::current_exception();
  if (running) { stopping = true; work.stop(); }
}

void Window::tellFailure(void* self) {
  Window& w = *static_cast<Window*>(self);
  if (!w.failure || w.running) return;                   // during a run: finish() says it, when the memory is free again
  w.guarded([&] {
    const auto [text, details] = w.wordsFor(Outcome::of(std::exchange(w.failure, nullptr)));
    w.tell(text, details);
  });
}

std::pair<std::string, std::string> Window::wordsFor(const Outcome& o) const {
  if (o.kind == Outcome::STOPPED) return {"The comparison was stopped.", ""};
  if (o.kind == Outcome::REFUSED) return {o.text, ""};
  if (o.kind == Outcome::NO_MEMORY) return {"This computer does not have enough free memory for these genomes. Close other programs, and try again. Your files are not damaged.", ""};
  std::string details = std::string(FULL_NAME) + " " + VERSION + ", step " + std::to_string(latest.step) + " of " + std::to_string(latest.steps) + ": " + latest.text + "\nSystem: " + SYSTEM_NAME + ", " + std::to_string(std::thread::hardware_concurrency()) + " threads\n";
  if (used.empty()) details += "Genomes: the example\n";
  for (std::size_t i = 0; i < used.size(); i++) {
    details += "Genome " + std::string(1, char('A' + i)) + ": " + fileName(used[i].fasta) + " (" + std::to_string(bytesOf(used[i].fasta)) + " bytes)";
    for (const fs::path& file : used[i].reads) details += ", " + fileName(file) + " (" + std::to_string(bytesOf(file)) + " bytes)";
    details += "\n";
  }
  return {"3GZ stopped because of an error inside 3GZ. This is our mistake, not yours. Your files are not damaged. Please copy the text below and send it to your professor.", details + "Error: " + o.text};
}

void Window::finish() {
  outcome = work.take();
  running = stopping = false;
  if (failure && outcome.kind == Outcome::STOPPED) outcome = Outcome::of(failure);   // the window stopped it, not the user
  failure = nullptr;
  std::string late;                                      // files that came during the run: first their cards, then the result, so that its message stays
  if (!waiting.empty()) { add(std::exchange(waiting, {})); if (message.visible()) late = message.text(); }
  std::string text, details;
  if (outcome.kind != Outcome::FINISHED) std::tie(text, details) = wordsFor(outcome);
  else {
    haveResult = true;
    const Answer& answer = outcome.answer;
    for (std::size_t i = 0; i < answer.genomes.size(); i++) genomeLines[i].show(answer.genomes[i]);
    table.show(answer.pairs);
    certainty.rich("#How sure are we? " + answer.certainty + ".# " + answer.certaintyWhy);   // our own words, without names from files
    more.say(answer.more);
    std::string list;
    for (const std::string& warning : answer.warnings) list += (list.empty() ? "" : " ") + shortened(warning, 400);
    warnings.say(list);
    text = notSaved();
  }
  say(text + (text.empty() || late.empty() ? "" : " ") + late, details);
  refresh();
  if (!haveResult) {
    (compareButton.active() ? compareButton : exampleButton).take_focus();
    reveal(message, exampleButton);
    return;
  }
  showSaved();
  (openButton.active() ? openButton : saveAsButton).take_focus();
  const Fl_Widget& top = message.visible() ? static_cast<Fl_Widget&>(message) : answerTitle;
  page.scroll_to(0, std::clamp(page.yposition() + top.y() - page.y() - 14, 0, std::max(0, page.yposition() + bottom.y() + bottom.h() - page.y() - page.h())));
  if (!openReports) return;
  if (outcome.saved.empty()) saveReportAs(); else openReport();
}

std::string Window::notSaved() const {
  if (!outcome.saved.empty()) return "";
  return "The report is ready, but 3GZ cannot save it in your documents. " + outcome.problem + " Please use \"Save the report as...\" and choose another place.";
}

void Window::showSaved() {
  std::string text = "The report is not saved yet.";
  // The system does not tell us if a browser really opened, so this sentence is always there.
  if (!outcome.saved.empty()) text = "The report is saved: " + textOf(outcome.saved.filename()) + " in the folder " + textOf(outcome.saved.parent_path()) + ". If your browser does not open, open this file yourself.";
  if (!listsFolder.empty()) text += " The lists are saved in the new folder " + textOf(listsFolder) + ". The .tsv files open in Excel or R. The .vcf files are for genome browsers and other tools.";
  savedText.say(text);
  if (outcome.saved.empty()) openButton.deactivate(); else openButton.activate();
  arrange();
}

void Window::openReport() {
  std::error_code problem;
  if (outcome.saved.empty()) return;
  if (!fs::exists(outcome.saved, problem)) {
    tell(textOf(outcome.saved.filename()) + ": this report was moved or deleted. Please use \"Save the report as...\" to save it again.");
    return;
  }
  opened = outcome.saved;
  if (!openReports || openInBrowser(opened)) return;
  tell("3GZ cannot start your browser. Please open this file yourself: " + textOf(outcome.saved));
}

void Window::saveReportAs() {
  std::vector<fs::path> place = ask(ASK_REPORT, outcome.reportName + ".html");
  if (place.empty()) return;
  if (const std::string name = textOf(place[0].filename()); !endsWith(name, ".html") && !endsWith(name, ".htm")) {
    place[0] += ".html";
    std::error_code problem;                             // the dialog asked about the name without .html, so we must not replace this file
    if (fs::exists(place[0], problem)) { tell(textOf(place[0].filename()) + ": this file already exists. Please choose another name."); return; }
  }
  const bool first = outcome.saved.empty();
  try { saveFile(place[0], outcome.report); }
  catch (const InputError& e) { tell(std::string(e.what()) + " Please choose another place."); return; }
  outcome.saved = place[0];
  say("");
  refresh();
  showSaved();
  reveal(openButton, savedText);
  if (first && openReports) openReport();
}

void Window::saveListsIn() {
  const std::vector<fs::path> place = ask(ASK_FOLDER, "");
  if (place.empty()) return;
  std::string name = outcome.reportName;                 // "3GZ-report_..." -> "3GZ-lists_..."
  name.replace(0, std::string("3GZ-report").size(), "3GZ-lists");
  fl_cursor(FL_CURSOR_WAIT);
  try {
    listsFolder = saveLists(*outcome.comparison, place[0], name);
    say(notSaved());
    refresh();
    showSaved();
    reveal(openButton, savedText);
  }
  catch (const InputError& e) { tell(std::string(e.what()) + " Please choose another place."); }
  catch (...) { fl_cursor(FL_CURSOR_DEFAULT); throw; }
  fl_cursor(FL_CURSOR_DEFAULT);
}

void Window::startAgain() {
  if (!mayLoseReport()) return;
  for (Card& card : cards) card.files = {};
  outcome = {};
  listsFolder.clear();
  haveResult = false;
  say("");
  refresh();
  page.scroll_to(0, 0);
  cards[0].choose.take_focus();
}

bool Window::mayLoseReport() {
  if (!haveResult || !outcome.saved.empty() || warnedNotSaved) return true;
  warnedNotSaved = true;
  tell("The report is not saved yet. Please save it first. If you do not need it, click again.");
  return false;
}

void Window::close() {
  if (running && !stopping && !warnedRunning && std::chrono::steady_clock::now() - begin > std::chrono::seconds(10)) {
    warnedRunning = true;                                // one wrong click must not lose the work of some minutes
    tell("The comparison is still running. If you do not need its result, close 3GZ again.");
    return;
  }
  if (!running && !mayLoseReport()) return;
  work.stop();                                           // the destructor waits until the thread has ended
  hide();
}

// ---------------------------------------------------------------- the program

// FLTK sends "drop" to the widget below the mouse. When the user releases the button, a normal mouse event can come first and
// change that widget, for example to a button. Then the drop would be lost. So here it always goes to the window.
static int dispatch(int event, Fl_Window* window) {
  auto* const ours = dynamic_cast<Window*>(window);
  if (!ours) return Fl::handle_(event, window);
  if (event == FL_DND_RELEASE || event == FL_DND_LEAVE) Fl::belowmouse(window);
  int used = 1;
  ours->guarded([&] { used = Fl::handle_(event, window); });
  return used;
}

void prepareWindows() {
  keepMemorySmall();
  Fl::event_dispatch(dispatch);
  Fl::scrollbar_size(14);
  Fl::visible_focus(1);
  Fl::option(Fl::OPTION_FNFC_USES_ZENITY, true);         // Linux: file dialogs in their own process, so they cannot stop 3GZ
  Fl::option(Fl::OPTION_FNFC_USES_KDIALOG, true);
  chooseFonts();
  setIcon();
  Fl_Tooltip::color(PAPER);
  Fl_Tooltip::textcolor(INK);
  Fl_Tooltip::size(14);
}

int openWindow(const std::vector<fs::path>& files) {
  prepareWindows();
  Window window;
#ifdef __APPLE__
  static Window* receiver;                               // macOS sends each file that is dropped on the icon as an event
  receiver = &window;
  fl_open_callback([](const char* file) { receiver->guarded([&] { receiver->addSoon(pathOf(file)); }); });
#endif
  window.show();
  if (!files.empty()) window.add(files);
  while (Fl::first_window()) window.guarded([] { Fl::wait(); });
  return 0;
}

}  // namespace gz
