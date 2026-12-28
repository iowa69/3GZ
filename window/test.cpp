// test.cpp - "3GZ --window-test FOLDER": tests the real window on a real computer, with the same buttons and callbacks
// that a user has. It needs a screen, but no mouse. It saves pictures of the window in FOLDER, prints one line
// for each check, and returns 0 if all checks passed. It never opens a browser or a file dialog.
#include <FL/Fl.H>
#include <FL/Fl_PNG_Image.H>
#include <FL/fl_draw.H>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <memory>
#include <new>
#include <random>
#include <system_error>

#include "../engine/command.hpp"
#include "../engine/conclusion.hpp"
#include "system.hpp"
#include "window.hpp"

namespace fs = std::filesystem;

namespace gz {

class WindowTest {
 public:
  explicit WindowTest(const fs::path& f) : folder(fs::absolute(f)), window(false) {
    realDialog = window.ask;
    window.ask = [this](Window::Question, const std::string& name) { asked = name; return answer; };
  }

  int run() {
    window.show();
    window.wait_for_expose();
    until([] { return false; }, 0.5);                    // time for the system to place the window
    emptyWindow();
    smallWindow();
    wrongFiles();
    oneByOne();
    stopTest();
    example();
    savedFiles();
    errorCase();
    sameNames();
    oldAnswer();
    fullMemory();
    memoryAfterwards();
    dialogForFolders();
    closeDuringRun();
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
    std::error_code ignored;
    fs::create_directories((folder / pathOf(name)).parent_path(), ignored);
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

  bool visible(const Fl_Widget& widget) const { return widget.visible() && widget.y() >= window.page.y() && widget.y() + widget.h() <= window.h(); }

  // A small screen, or 150% scaling on a normal laptop. The next button must be visible, without scrolling.
  void smallWindow() {
    const int w = window.w(), h = window.h();
    window.size(std::min(w, 660), std::min(h, 400));     // Windows can refuse a very small size. Then this check is easier, but still right
    bool fits = true;
    for (Card& card : window.cards) for (Button* button : {&card.choose, &card.reads}) fits = fits && button->fittingSize() >= button->labelsize() - 2;   // the text can be a little smaller, but not more
    check("a very small window: each label fits into its button", fits, std::to_string(window.cards[0].choose.w()) + " of " + std::to_string(window.cards[0].choose.needWidth()));
    picture("1-very-small.png");
    window.size(std::min(w, 900), std::min(h, 480));
    window.page.scroll_to(0, 0);
    if (w >= 800 && h >= 460) check("a small window: the first screen shows both buttons", visible(window.compareButton) && visible(window.exampleButton), std::to_string(window.compareButton.y()));
    picture("1-small.png");
    window.size(window.w(), std::min(h, 400));
    window.add({makeFile("first.fna", ">one\nACGT\n"), makeFile("second.fna", ">two\nACGA\n")});
    check("a small window: after two files, \"Compare the genomes\" is visible", window.compareButton.active() && visible(window.compareButton) && visible(window.hint), std::to_string(window.compareButton.y()));
    picture("2-small.png");
    for (Card& card : window.cards) card.remove.do_callback();
    window.size(w, h);
    window.page.scroll_to(0, 0);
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
    answer = {makeFile("me@university/one.fna", ">one\nACGT\n")};
    window.cards[0].choose.do_callback();                // FLTK writes a real @ as @@
    check("a folder with an @ in the tip of a card", has(window.cards[0].tooltip() ? window.cards[0].tooltip() : "", "me@@university"));
    window.cards[0].remove.do_callback();
  }

  // macOS sends the files of one drop one by one. They must have the same result as all files together.
  void oneByOne() {
    for (const char* name : {"reads.fastq", "one.fna", "two.fna"}) window.addSoon(folder / name);
    until([this] { return window.waiting.empty(); }, 3);
    check("files that come one by one", window.compareButton.active() && window.cards[0].files.reads.empty() && has(message(), "does not know which genome"), message());
    for (Card& card : window.cards) card.remove.do_callback();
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

  bool reaches(int step) { until([&] { return window.latest.step >= step || !window.running; }, 300); return window.latest.step >= step; }
  bool finished() { return until([this] { return !window.running && !window.failure; }, 900); }   // a failure: its message comes a moment later

  void stopTest() {
    window.exampleButton.do_callback();
    check("the comparison starts", window.running && window.stopButton.visible() && !window.compareButton.visible());
    window.addSoon(folder / "one.fna");
    check("it shows a step", reaches(2));
    window.stopButton.do_callback();
    const auto begin = std::chrono::steady_clock::now();
    const bool ended = finished();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    check("Stop works in " + fixed(seconds, 2) + " s", ended && seconds < 5 && has(message(), "was stopped") && !window.haveResult, message());
    until([] { return false; }, 0.5);                    // longer than the timer of addSoon
    check("a file that came during the run is added after it, and the message stays", window.cards[0].files.fasta.filename() == "one.fna" && has(message(), "was stopped"), message());
    window.cards[0].remove.do_callback();
  }

  void example() {
    window.exampleButton.do_callback();
    reaches(4);
    picture("3-running.png", 0.02);
    finished();
    check("the example ends", !window.running && window.haveResult, message());
    if (!window.haveResult) return;
    const Answer& a = window.outcome.answer;
    check("three pairs in the table", a.pairs.size() == 3 && window.table.visible());
    if (a.pairs.size() == 3) {
      for (const PairAnswer& p : a.pairs)
        std::printf("     %c %c | %s | %s | %s, %s | %s | %s | %s | %s\n", p.first, p.second, p.verdict.c_str(), p.ani.c_str(), p.alignedFirst.c_str(), p.alignedSecond.c_str(), p.snps.c_str(), p.indels.c_str(), p.structural.c_str(), p.aai.c_str());
      check("A and B are almost identical", has(a.pairs[0].verdict, "Almost identical") && a.pairs[0].ani.rfind("99.99", 0) == 0, a.pairs[0].verdict + ", " + a.pairs[0].ani);
      check("A and C are one species", a.pairs[1].ani.rfind("98.", 0) == 0, a.pairs[1].ani);
      check("C is the odd one out", has(window.more.text(), "Genome C is the odd one out") && window.more.visible(), a.more);
      const Conclusion conclusion = conclude(*window.outcome.comparison);
      bool same = has(window.answerTitle.text(), conclusion.headline) && has(window.certainty.text(), conclusion.certaintyWhy);
      for (std::size_t i = 0; i < 3; i++) same = same && a.pairs[i].verdict == conclusion.pairs[i].verdict;
      check("the window has the conclusion of the engine", same && has(window.outcome.report, conclusion.headline), window.answerTitle.text() + " " + window.certainty.text());
      check("first the answer, then the table, then how sure we are", window.answerTitle.y() < window.table.y() && window.table.y() < window.certainty.y() && window.certainty.y() < window.openButton.y());
    }
    check("the report is saved in the documents", !window.outcome.saved.empty() && fs::exists(window.outcome.saved), message());
    std::ifstream in(window.outcome.saved, std::ios::binary);
    const std::string html{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    check("the report file is complete", html == window.outcome.report && html.rfind("<!DOCTYPE html>", 0) == 0 && has(html.substr(html.size() < 20 ? 0 : html.size() - 20), "</html>"));
    window.openButton.do_callback();
    check("the browser would get this file", window.opened == window.outcome.saved, textOf(window.opened));
    check("the title says that this is the example", has(window.answerTitle.text(), "The example"), window.answerTitle.text());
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
    for (const fs::path& place : {folder, folder / "other.html"}) {   // on a Mac, the user can also choose a file: then the lists go next to it
      window.listsFolder.clear();
      answer = {place};
      window.listsButton.do_callback();
      int lists = 0;
      if (window.listsFolder.parent_path() == folder) for (const auto& file : fs::directory_iterator(window.listsFolder)) lists += fs::file_size(file.path()) > 0;
      check("Save the lists: 5 tables and 3 VCF files", lists == 8 && fileName(window.listsFolder).rfind("3GZ-lists_", 0) == 0, std::to_string(lists) + " files. " + message());
      fs::remove_all(window.listsFolder, ignored);
    }
    const std::string text = window.savedText.text();
    check("the text names the report and the lists", has(text, "copy.html") && has(text, "3GZ-lists_") && has(text, "If your browser does not open"), text);
    window.outcome.saved.clear();                        // as if 3GZ could not save the report
    window.listsButton.do_callback();
    check("a report that is not saved stays a problem", has(message(), "cannot save it") && has(window.savedText.text(), "not saved yet"), message() + " " + window.savedText.text());
    fs::remove_all(window.listsFolder, ignored);
    window.outcome.saved = copy;
    answer = {folder / "no such folder" / "copy.html"};
    window.saveAsButton.do_callback();
    check("a place that does not exist", has(message(), "Please choose another place"), message());
    window.againButton.do_callback();
    check("New comparison", !window.haveResult && window.hint.visible() && message().empty(), message());
  }

  void errorCase() {
    window.add({makeFile("letter.txt", "Dear student, this is not a genome.\n"), folder / "one.fna"});
    window.compareButton.do_callback();
    finished();
    check("a text file is refused with its name", !window.running && !window.haveResult && message().rfind("letter.txt:", 0) == 0, message());
    picture("5-refused.png");
    window.cards[0].remove.do_callback();
    check("then the window is ready again", message().empty() && window.exampleButton.active() && !window.running, message());
    window.cards[1].remove.do_callback();
  }

  std::string randomGenome(unsigned seed) {              // 6,000 bases, the same on every computer
    std::mt19937 chance(seed);
    std::string out = ">contig_1\n";
    for (int i = 0; i < 6000; i++) out += "ACGT"[chance() >> 30];
    return out + "\n";
  }

  // Many programs always write the same file name. The user must see which file is which, also in the report and in an error.
  void sameNames() {
    const std::string good = randomGenome(1);
    const fs::path one = makeFile("sample1/out/contigs.fasta", good), two = makeFile("sample2/out/contigs.fasta", good), bad = makeFile("sample3/contigs.fasta", good + "ACGTQ\n");
    window.add({one, two});
    check("two files with the same name", window.cards[0].names[0] == "sample1/contigs.fasta" && window.cards[1].names[0] == "sample2/contigs.fasta", window.cards[0].names[0]);
    window.compareButton.do_callback();
    const bool ended = finished() && window.haveResult;
    check("the report shows both names", ended && has(window.outcome.report, "sample1/contigs.fasta") && has(window.outcome.report, "sample2/contigs.fasta"), message());
    check("the name of the report has both", has(window.outcome.reportName, "sample1_contigs_vs_sample2_contigs"), window.outcome.reportName);
    picture("6-same-names.png");
    removeReport();
    answer = {bad};
    window.cards[1].choose.do_callback();
    check("the answer above other files is an old one", has(window.answerTitle.text(), "Last comparison: "), window.answerTitle.text());
    picture("7-old-answer.png");
    window.compareButton.do_callback();
    finished();
    check("an error names the right file of the two", !window.running && message().rfind("sample3/contigs.fasta:", 0) == 0, message());
    check("only the card of this file is red", window.cards[1].wrong && !window.cards[0].wrong);
    picture("8-same-names-refused.png");
    answer = {two};
    window.cards[1].choose.do_callback();
    for (const char* sample : {"sample1", "sample2"})    // the second file is cut short
      window.add({makeFile(std::string(sample) + "/out/reads.fastq", std::string("@r\nACGT\n+\nIIII\n") + (std::string(sample) == "sample2" ? "@r\nAC" : ""))}, sample[6] - '1', Window::READS);
    window.compareButton.do_callback();
    finished();
    check("the same for reads", !window.running && message().rfind("sample2/reads.fastq:", 0) == 0 && window.cards[1].wrong && !window.cards[0].wrong, message());
    for (Card& card : window.cards) card.remove.do_callback();
  }

  void removeReport() {                                  // the test leaves nothing in the documents
    std::error_code ignored;
    fs::remove(window.outcome.saved, ignored);
    fs::remove(window.outcome.saved.parent_path(), ignored);
  }

  void oldAnswer() {
    window.add({folder / "sample1/out/contigs.fasta", folder / "sample2/out/contigs.fasta"});
    window.compareButton.do_callback();
    finished();
    check("the title of a new answer", window.haveResult && window.answerTitle.text() == window.outcome.answer.headline && !window.answerTitle.text().empty(), window.answerTitle.text());
    removeReport();
    window.againButton.do_callback();
  }

  // The engine and the window share the memory of the computer, so a small request of the window can fail too.
  struct Hungry : Fl_Widget {
    Hungry() : Fl_Widget(0, HEADER_PLACE, 5, 5) {}
    void draw() override { if (armed) { armed = false; fl_push_clip(x(), y(), w(), h()); throw std::bad_alloc(); } }
    static constexpr int HEADER_PLACE = 60;
    bool armed = false;
  };
  void fullMemory() {
    const auto noMemory = [this] { return has(message(), "does not have enough free memory"); };
    Hungry widget;
    static_cast<Fl_Group&>(window).add(widget);
    window.exampleButton.do_callback();
    reaches(2);
    widget.armed = true;
    widget.redraw();
    finished();
    check("no memory to draw during a run: the run ends with a message", !window.running && window.shown() && !widget.armed && !window.haveResult && noMemory(), message());
    window.exampleButton.do_callback();
    finished();
    check("then the next comparison works", !window.running && window.haveResult && message().empty(), message());
    removeReport();
    window.remove(widget);

    // A click on a button, as the system sends it. The callback fails.
    window.againButton.do_callback();
    const auto ask = window.ask;
    window.ask = [](Window::Question, const std::string&) -> std::vector<fs::path> { throw std::bad_alloc(); };
    const Button& button = window.cards[0].choose;
    window.reveal(button, button);
    Fl::e_x = button.x() + button.w() / 2;
    Fl::e_y = button.y() + button.h() / 2;
    Fl::e_keysym = FL_Button + FL_LEFT_MOUSE;
    Fl::handle(FL_PUSH, &window);
    Fl::handle(FL_RELEASE, &window);
    window.ask = ask;
    check("no memory in a callback: a message", until(noMemory, 3) && window.shown(), message());
    window.cards[0].remove.do_callback();
  }

  // After "New comparison", 3GZ gives the memory back. Only for Linux: here it does not happen by itself.
  void memoryAfterwards() {
#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_THREAD__)
    for (int run = 0; run < 3; run++) { window.exampleButton.do_callback(); finished(); removeReport(); }
    window.againButton.do_callback();
    long all = 0, resident = 0;
    std::ifstream("/proc/self/statm") >> all >> resident;
    const double megabytes = double(resident) * 4096 / 1e6;
    check("memory after \"New comparison\": " + fixed(megabytes, 0) + " MB", megabytes > 0 && megabytes < 120);
#endif
  }

  // KDE has another program for its dialogs. With a small script in its place we see which dialog it would show.
  void dialogForFolders() {
#ifdef __linux__
    const fs::path script = makeFile("programs/kdialog", "#!/bin/sh\necho \"$@\" >> '" + textOf(folder / "programs/asked.txt") + "'\necho '" + textOf(folder) + "'\n");
    makeFile("programs/asked.txt", "");
    fs::permissions(script, fs::perms::owner_all);
    const std::string before = std::getenv("PATH") ? std::getenv("PATH") : "";
    setenv("PATH", script.parent_path().c_str(), 1);     // no zenity here
    const std::vector<fs::path> chosen = realDialog(Window::ASK_FOLDER, "");
    setenv("PATH", before.c_str(), 1);
    std::ifstream in(folder / "programs/asked.txt");
    const std::string asked{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    check("KDE: a dialog for a folder, not for a new file", has(asked, "--getexistingdirectory") && chosen.size() == 1 && chosen[0] == folder, asked);
#endif
  }

  void closeDuringRun() {
    window.exampleButton.do_callback();
    window.begin -= std::chrono::seconds(11);            // as if it had started 11 seconds ago
    window.close();
    check("one click does not close 3GZ during a long comparison", window.shown() && window.running && has(message(), "still running"), message());
    window.close();
    check("the second click closes it", !window.shown());
  }

  const fs::path folder;
  Window window;
  std::function<std::vector<fs::path>(Window::Question, const std::string&)> realDialog;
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
