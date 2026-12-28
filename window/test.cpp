// test.cpp - "3GZ --window-test FOLDER": tests the real window on a real computer, with the same buttons and callbacks
// that a user has. It needs a screen, but no mouse. It saves pictures of the window in FOLDER, prints one line
// for each check, and returns 0 if all checks passed. It never opens a browser or a file dialog.
#include <FL/Fl.H>
#include <FL/Fl_PNG_Image.H>
#include <FL/fl_draw.H>

#include <chrono>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <memory>
#include <system_error>

#include "../engine/command.hpp"
#include "system.hpp"
#include "window.hpp"

namespace fs = std::filesystem;

namespace gz {

class WindowTest {
 public:
  explicit WindowTest(const fs::path& f) : folder(f), window(false) {
    window.ask = [this](Window::Question, const std::string& name) { asked = name; return answer; };
  }

  int run() {
    window.show();
    window.wait_for_expose();
    until([] { return false; }, 0.5);                    // time for the system to place the window
    emptyWindow();
    wrongFiles();
    stopTest();
    example();
    savedFiles();
    errorCase();
    window.close();
    check("the window closes", !window.shown());
    std::printf("%s: %d of %d checks passed.\n", failed ? "FAIL" : "PASS", count - failed, count);
    return failed ? 1 : 0;
  }

 private:
  void check(const std::string& what, bool good, const std::string& detail = "") {
    count++;
    failed += !good;
    std::printf("%s %s%s\n", good ? "PASS" : "FAIL", what.c_str(), good || detail.empty() ? "" : (" - " + detail).c_str());
    std::fflush(stdout);
  }

  template <class Condition>
  bool until(const Condition& condition, double seconds) {   // the window works normally while we wait
    const auto end = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);
    while (!condition()) {
      if (std::chrono::steady_clock::now() > end) return false;
      Fl::wait(0.02);
    }
    return true;
  }

  void picture(const std::string& name, double wait = 0.3) {
    until([] { return false; }, wait);
    Fl::flush();
    window.make_current();
    const std::unique_ptr<Fl_RGB_Image> image(fl_capture_window(&window, 0, 0, window.w(), window.h()));
    const std::string file = textOf(folder / name);
    check("picture " + name, image && fl_write_png(file.c_str(), image.get()) == 0);
  }

  std::string message() const { return window.message.visible() ? window.message.text() : ""; }
  static bool has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

  fs::path makeFile(const std::string& name, const std::string& text) {
    std::ofstream(folder / pathOf(name), std::ios::binary) << text;
    return folder / pathOf(name);
  }

  void emptyWindow() {
    check("the window is open", window.shown() && window.visible());
    check("it says how many genomes", has(window.lead.text(), "3GZ compares two or three assemblies, and no more."));
    check("it says what to do first", has(window.hint.text(), "Choose genome A and genome B"), window.hint.text());
    check("nothing to compare yet", !window.compareButton.active() && window.exampleButton.active());
    picture("1-empty.png");
  }

  void wrongFiles() {
    const fs::path one = makeFile("one.fna", ">one\nACGT\n"), two = makeFile("two.fna", ">two\nACGA\n"), three = makeFile("three.fna", ">three\nACGC\n");
    const fs::path letters = makeFile("\xC3\x86" "ble caf\xC3\xA9 with a very long name, longer than the card, so that the middle must be cut.fna", ">four\nACGG\n");
    const fs::path reads = makeFile("reads.fastq", "@r\nACGT\n+\nIIII\n");
    answer = {reads};
    window.cards[0].reads.do_callback();
    check("reads without an assembly", has(message(), "Reads alone are not enough"), message());
    window.cards[0].remove.do_callback();
    check("remove clears the message", message().empty(), message());
    answer = {one};
    window.cards[0].choose.do_callback();
    check("one genome is not enough", !window.compareButton.active() && has(window.hint.text(), "Now choose genome B"), window.hint.text());
    window.cards[1].choose.do_callback();
    check("the same file twice", has(window.hint.text(), "are the same file"), window.hint.text());
    window.cards[1].remove.do_callback();
    window.add({folder});
    check("a folder", has(message(), "is a folder"), message());
    window.add({folder / "missing.fna"});
    check("a missing file", has(message(), "cannot find"), message());
    window.add({two, letters, three});
    check("a fourth file", has(message(), "two or three assemblies, and no more") && has(message(), "three.fna"), message());
    check("three genomes are ready", window.compareButton.active() && window.cards[2].files.fasta == letters);
    window.add({reads});
    check("reads next to the cards", has(message(), "does not know which genome"), message());
    window.add({reads}, 1);
    window.add({reads}, 1);
    check("the same reads twice", window.cards[1].files.reads.size() == 1 && has(message(), "already in the list"), message());
    picture("2-files.png");
    for (Card& card : window.cards) card.remove.do_callback();
    dropped(one);
  }

  // The events of a drop on card B. When the user releases the button, the system can send a normal mouse event first:
  // then FLTK thinks of another widget. The drop must still come to the window.
  void dropped(const fs::path& file) {
    const Card& card = window.cards[1];
    Fl::e_x = card.x() + card.w() / 2;
    Fl::e_y = card.y() + card.h() / 2;
    Fl::handle(FL_DND_ENTER, &window);
    Fl::handle(FL_DND_DRAG, &window);
    Fl::belowmouse(&window.exampleButton);
    const bool taken = Fl::handle(FL_DND_RELEASE, &window) != 0 && Fl::belowmouse() == &window;
#ifdef __linux__
    std::string text = "file://" + textOf(fs::absolute(file)) + "\r\n";       // Linux sends an address
#else
    std::string text = textOf(fs::absolute(file));                           // Windows and macOS send the path
#endif
    Fl::e_text = text.data();
    Fl::e_length = int(text.size());
    if (taken) window.handle(FL_PASTE);
    Fl::e_text = nullptr;
    Fl::e_length = 0;
    check("a file dropped on card B", taken && window.cards[1].files.fasta.filename() == file.filename(), message());
    window.cards[1].remove.do_callback();
  }

  bool finished() { return until([this] { return !window.running; }, 900); }

  void stopTest() {
    window.exampleButton.do_callback();
    check("the comparison starts", window.running && window.stopButton.visible() && !window.compareButton.visible());
    check("it shows a step", until([this] { return window.latest.step >= 2; }, 300));
    picture("3-running.png", 0.02);
    window.stopButton.do_callback();
    const auto begin = std::chrono::steady_clock::now();
    const bool ended = finished();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    check("Stop works in " + fixed(seconds, 2) + " s", ended && seconds < 5 && has(message(), "was stopped") && !window.haveResult, message());
  }

  void example() {
    window.exampleButton.do_callback();
    check("the example ends", finished() && window.haveResult, message());
    if (!window.haveResult) return;
    const Answer& a = window.outcome.answer;
    check("three pairs in the table", a.pairs.size() == 3 && window.table.visible());
    if (a.pairs.size() == 3) {
      for (const PairAnswer& p : a.pairs)
        std::printf("     %c %c | %s | %s | %s, %s | %s | %s | %s | %s\n", p.first, p.second, p.headline.c_str(), p.ani.c_str(), p.alignedFirst.c_str(), p.alignedSecond.c_str(), p.snps.c_str(), p.indels.c_str(), p.structural.c_str(), p.aai.c_str());
      check("A and B are almost identical", has(a.pairs[0].headline, "Almost identical") && a.pairs[0].ani.rfind("99.99", 0) == 0, a.pairs[0].headline + ", " + a.pairs[0].ani);
      check("A and C are one species", a.pairs[1].ani.rfind("98.", 0) == 0, a.pairs[1].ani);
      check("C is the odd one out", has(a.trio, "Genome C is the odd one out"), a.trio);
    }
    check("the report is saved in the documents", !window.outcome.saved.empty() && fs::exists(window.outcome.saved), message());
    std::ifstream in(window.outcome.saved, std::ios::binary);
    const std::string html{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    check("the report file is complete", html == window.outcome.report && html.rfind("<!DOCTYPE html>", 0) == 0 && has(html.substr(html.size() < 20 ? 0 : html.size() - 20), "</html>"));
    window.openButton.do_callback();
    check("the browser would get this file", window.opened == window.outcome.saved, textOf(window.opened));
    picture("4-finished.png");
  }

  void savedFiles() {
    if (!window.haveResult) return;
    const fs::path first = window.outcome.saved, copy = folder / "copy.html";
    std::error_code ignored;
    fs::remove(copy, ignored);                           // from an earlier test
    answer = {folder / "copy"};
    window.saveAsButton.do_callback();
    check("Save the report as", window.outcome.saved == copy && fs::file_size(copy, ignored) == window.outcome.report.size() && has(asked, "3GZ-report_"), message());
    makeFile("other.html", "important");
    answer = {folder / "other"};
    window.saveAsButton.do_callback();
    check("a file with this name is not replaced", window.outcome.saved == copy && fs::file_size(folder / "other.html", ignored) == 9 && has(message(), "already exists"), message());
    fs::remove(first, ignored);                          // the test leaves nothing in the documents
    fs::remove(first.parent_path(), ignored);            // only works if the folder is empty
    answer = {folder};
    window.listsButton.do_callback();
    int lists = 0;
    for (const auto& place : fs::directory_iterator(folder)) if (fileName(place.path()).rfind("3GZ-lists_", 0) == 0)
      for (const auto& file : fs::directory_iterator(place.path())) lists += fs::file_size(file.path()) > 0;
    check("Save the lists: 5 tables and 3 VCF files", lists >= 8, std::to_string(lists) + " files. " + message());
    answer = {folder / "no such folder" / "copy.html"};
    window.saveAsButton.do_callback();
    check("a place that does not exist", has(message(), "Please choose another place"), message());
    window.againButton.do_callback();
    check("New comparison", !window.haveResult && window.hint.visible() && message().empty(), message());
  }

  void errorCase() {
    window.add({makeFile("letter.txt", "Dear student, this is not a genome.\n"), folder / "one.fna"});
    window.compareButton.do_callback();
    check("a text file is refused with its name", finished() && !window.haveResult && message().rfind("letter.txt:", 0) == 0, message());
    picture("5-refused.png");
    window.cards[0].remove.do_callback();
    check("then the window is ready again", message().empty() && window.exampleButton.active() && !window.running, message());
  }

  const fs::path folder;
  Window window;
  std::vector<fs::path> answer;                          // what the user "chooses" in the next file dialog
  std::string asked;                                     // the file name that the last dialog suggested
  int count = 0, failed = 0;
};

int testWindow(const fs::path& folder) {
  std::error_code problem;
  fs::create_directories(folder, problem);
  if (!fs::is_directory(folder, problem)) { std::fprintf(stderr, "ERROR %s: this folder does not exist, and 3GZ cannot make it.\n", textOf(folder).c_str()); return 2; }
  prepareWindows();
  return WindowTest(folder).run();
}

}  // namespace gz
