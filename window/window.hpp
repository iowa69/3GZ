// window.hpp - the window of 3GZ: choose the files, start and stop the comparison, see the answer, open the report.
#pragma once
#include <FL/Fl_Box.H>
#include <FL/Fl_Double_Window.H>
#include <FL/Fl_Group.H>
#include <FL/Fl_Scroll.H>
#include <FL/Fl_Text_Display.H>

#include <array>
#include <chrono>
#include <exception>
#include <filesystem>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "look.hpp"
#include "work.hpp"

namespace gz {

// One genome: its assembly (FASTA) and its reads (FASTQ).
class Card : public Fl_Group {
 public:
  explicit Card(char letter);
  int need(int width) const;                             // the height
  void arrange();                                        // puts the buttons at their places
  void refresh();                                        // after a change of the files
  void mark(bool dropHere, bool problem);
  const char letter;
  Input files;
  std::vector<std::string> names;                        // of the assembly and of each file with reads, as the user sees them
  Button choose, reads, remove;
 protected:
  void draw() override;
 private:
  friend class WindowTest;
  void drawFile(int top, const std::string& name, const std::string& size, Fl_Font font, Fl_Color ink);
  bool drop = false, wrong = false;
};

// A message to the user. "details" is technical text that the user can copy.
class Message : public Fl_Group {
 public:
  Message();
  void say(const std::string& text, const std::string& details = "");
  const std::string& text() const { return words.text(); }
  int need(int width);
  void arrange();
 protected:
  void draw() override;
 private:
  Text words;
  Fl_Text_Buffer buffer;
  Fl_Text_Display details;
  Button copy;
};

class Window : public Fl_Double_Window {
 public:
  explicit Window(bool openReports = true);              // false: never open a browser or a file dialog by itself (for the test)
  ~Window() override;
  void resize(int x, int y, int w, int h) override;
  int handle(int event) override;

  enum Kind { ANY, ASSEMBLY, READS };
  void add(const std::vector<std::filesystem::path>& files, int card = -1, Kind kind = ANY);   // card -1 = the next free card
  void addSoon(const std::filesystem::path& file);       // for macOS: it sends several files one by one, but they belong together
  void close();

  // Runs one action of the window. If it fails, for example because the memory of the computer is full, the window stays
  // open and says why. An exception must never leave a callback: Windows would end the program at once.
  template <class Action>
  void guarded(const Action& action) { try { action(); } catch (...) { failed(); } }

 protected:
  void draw() override;

 private:
  friend class WindowTest;                               // test.cpp uses the same buttons and callbacks as a user
  enum Question { ASK_ASSEMBLY, ASK_READS, ASK_REPORT, ASK_FOLDER };

  void arrange();                                        // the place and size of everything
  void refresh();                                        // after a change: buttons, hint, progress
  void say(const std::string& text, const std::string& details = "");
  void tell(const std::string& text, const std::string& details = "");
  struct Advice { bool ready; std::string hint, problem; };
  Advice nextStep() const;
  std::vector<Input> chosen() const;                     // the genomes in the cards
  int cardAt(int x, int y) const;
  void reveal(const Fl_Widget& first, const Fl_Widget& last);

  void start(std::vector<Input> inputs);                 // an empty list = the example
  static void tick(void* window);                        // 10 times a second during a run
  void showNews();
  void finish();
  void failed();                                         // call this inside a catch
  static void tellFailure(void* window);                 // FLTK calls this before it waits for the next event
  static void addWaiting(void* window);
  std::pair<std::string, std::string> wordsFor(const Outcome& outcome) const;   // why there is no result: the message, and its technical details
  std::string notSaved() const;                          // the message about a report without a file, or nothing
  void showSaved();
  bool mayLoseReport();                                  // false, with a message, if the report is not saved. The second time: true
  void openReport();
  void saveReportAs();
  void saveListsIn();
  void startAgain();

  Header header;
  Fl_Scroll page;
  Zoom zoom;
  Text title, lead;
  std::array<Card, 3> cards;
  Message message;
  Button compareButton, exampleButton;
  Text hint;
  Text step;
  Progress progress;
  Text seconds;
  Button stopButton;
  Text answerTitle;                                      // from here to againButton: only after a run
  std::array<GenomeLine, 3> genomeLines;
  Table table;
  Text certainty, more, meaning;
  Panel warningPanel;
  Text warningTitle, warnings, savedText;
  Button openButton, saveAsButton, listsButton, againButton;
  Text helpTitle;
  std::array<Text, 4> help;
  Fl_Box bottom;                                         // free space below the last text

  Work work;
  bool running = false, stopping = false, haveResult = false, warnedNotSaved = false, warnedRunning = false;
  int dropCard = -1;                                     // the card under the files that the user drops
  std::vector<std::filesystem::path> waiting;            // files from addSoon()
  std::vector<Input> used;                               // the files of the last run; empty = the example
  std::filesystem::path listsFolder;                     // where the lists of this result are; empty if they are not saved
  std::exception_ptr failure;                            // an action of the window failed, and the user does not know it yet
  std::chrono::steady_clock::time_point begin, lastNews;
  Work::News latest;
  Outcome outcome;
  const bool openReports;
  std::filesystem::path opened;                          // the last file that was sent to the browser
  std::function<std::vector<std::filesystem::path>(Question question, const std::string& name)> ask;   // file dialogs; the test gives answers here
};

void prepareWindows();                                   // fonts, icon and settings. Call this once, before the first window
int openWindow(const std::vector<std::filesystem::path>& files);   // returns the exit code of the program
int testWindow(const std::filesystem::path& folder);     // test.cpp: "--window-test FOLDER"

}  // namespace gz
