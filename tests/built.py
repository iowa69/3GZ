"""Finds the program that the tests use: the newest 3GZ in the build folder."""
import argparse
import os
import shlex
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PLACES = ("3GZ", "3GZ.app/Contents/MacOS/3GZ", "Release/3GZ.exe", "3GZ.exe")


def newest():
    found = [p for p in (os.path.join(ROOT, "build", place) for place in PLACES) if os.path.isfile(p)]
    return max(found, key=os.path.getmtime, default=None)


def add_option(parser):
    parser.add_argument("--engine", metavar="COMMAND", help="test this program (default: the newest one in build/)")


def command(text):
    """The words of the command. A path with spaces needs no quotes if it is only a path."""
    if not text:
        text = newest()
        if not text:
            sys.exit("FAIL  There is no 3GZ in build/. Build it first (see CMakeLists.txt), or use --engine.")
    words = [os.path.abspath(text)] if os.path.isfile(text) else shlex.split(text)
    if not shutil.which(words[0]):
        sys.exit(f"FAIL  {words[0]} cannot be started.")
    return words


def options(description, *more):
    """Reads the command line of a small test. `more` = (name, keywords) of its own options."""
    parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_option(parser)
    for name, keywords in more:
        parser.add_argument(name, **keywords)
    arg = parser.parse_args()
    arg.engine = command(arg.engine)
    return arg
