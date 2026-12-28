#!/usr/bin/env python3
"""Puts a built program into its zip, with READ-ME-FIRST.txt and LICENCE.txt, and writes the SHA-256 of all zips.

    python3 packaging/package.py windows build/Release/3GZ.exe
    python3 packaging/package.py mac build/3GZ.app
    python3 packaging/package.py linux build/3GZ
    python3 packaging/package.py                       # only SHA256SUMS.txt, for the zips that are in release/

The zips go to release/. The same program always gives the same zip, because the date in it is fixed."""
import hashlib
import re
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT, RELEASE = HERE.parent, HERE.parent / "release"
DATE = (2026, 12, 28, 12, 0, 0)
LINE = "-" * 75
SYSTEMS = {"windows": "3GZ.exe", "mac": "3GZ.app", "linux": "3GZ"}


def text(path):
    return (ROOT / path).read_text(encoding="utf-8")


def version():
    return re.search(r'VERSION = "([^"]+)"', text("engine/settings.hpp"))[1]


START = {
    "windows": """START (Windows 10 or 11)
1. Right-click 3GZ-windows.zip. Choose "Extract All". Open the new folder.
2. Double-click 3GZ.exe.

THE FIRST TIME, WINDOWS SHOWS A WARNING
3GZ is free, and it has no paid certificate. Windows does not know it.
- Blue window "Windows protected your PC": click "More info", and then click
  "Run anyway". Windows asks only once.
- Message from "Smart App Control" (only on some Windows 11 computers): there
  is no "Run anyway". Use another computer, or ask your IT service. You can also
  turn Smart App Control off: Windows Security > App & browser control >
  Smart App Control settings. Then this computer has less protection.
- The browser says that the zip is "not commonly downloaded": choose "Keep".""",
    "mac": """START (macOS 11 or newer, Apple Silicon or Intel)
1. Double-click 3GZ-mac.zip if you do not see the app "3GZ" yet.
2. Move 3GZ to your Applications folder. (You can also leave it where it is.)
3. Double-click 3GZ.

THE FIRST TIME, THE MAC SHOWS A WARNING
3GZ is free, and it has no paid certificate from Apple. So the Mac says that it
cannot check 3GZ. Do this once:
1. Click "Done". Do not click "Move to Trash".
2. Open the Apple menu > System Settings > Privacy & Security.
3. Scroll down to "Security". Next to the text about 3GZ, click "Open Anyway".
   This button is there for about one hour after you tried to open 3GZ.
4. Enter your password. If the warning comes again, click "Open".
On macOS 11 to 14 there is a shorter way: right-click 3GZ, choose "Open", and
then click "Open".""",
    "linux": """START (Linux, 64-bit Intel or AMD)
1. Unpack 3GZ-linux.zip into a new folder.
2. Double-click 3GZ. If your desktop does not start it, open a terminal in this
   folder and type:  ./3GZ
"Permission denied"? Type this once:  chmod +x 3GZ""",
}

NEEDS = {
    "windows": "Windows 10 or 11, 64-bit. On ARM computers: Windows 11.",
    "mac": "macOS 11 or newer. One app for Apple Silicon and Intel.",
    "linux": "Linux from 2022 or newer (glibc 2.35), for example Ubuntu 22.04,\n  Debian 12 or Fedora 36, with a desktop (X11 or Wayland).",
}

# PowerShell needs the .\ before a program in the same folder. 3GZ.exe is a window program, so the terminal does not wait for
# its end. GitHub tests these three commands on Windows (.github/workflows/test.yml).
TERMINAL = {
    "windows": """\
- 3GZ also works in a terminal (PowerShell or Command Prompt), in this folder:
  .\\3GZ.exe A.fna B.fna --html report.html
  The prompt comes back at once. Wait until the short answer appears: then the
  report is ready. For a script that must wait for the end:
  PowerShell:      .\\3GZ.exe A.fna B.fna --html report.html | Out-Default
  Command Prompt:  start /wait 3GZ.exe A.fna B.fna --html report.html""",
    "mac": """\
- 3GZ also works in a terminal:
  3GZ.app/Contents/MacOS/3GZ A.fna B.fna --html report.html""",
    "linux": """\
- 3GZ also works in a terminal:
  ./3GZ A.fna B.fna --html report.html""",
}


def read_me(system):
    return f"""3GZ - Trio Genome Zoom, version {version()}
3GZ compares two or three bacterial genome assemblies, and no more.

{START[system]}

FIRST TEST
Click "Open the example". It compares three genomes of Bacillus subtilis, which
are inside 3GZ. After some seconds the report opens in your browser.

YOUR OWN GENOMES
Choose two or three assemblies (FASTA: .fna, .fa, .fasta, also .gz). You can add
the reads of each genome (FASTQ). Then click "Compare the genomes".

WHAT IT NEEDS
- {NEEDS[system]}
- A web browser, to read the report.

GOOD TO KNOW
- 3GZ is one file. Nothing is installed, and no internet is needed.
  Your genomes stay on this computer.
- The report is one HTML file. It opens without 3GZ. You can hand it in.
{TERMINAL[system]}
- To remove 3GZ, delete it.
- Questions and new versions: https://github.com/iowa69/3GZ

Author: Giovanni Lorenzin, IOWA-BioTech. Licences: see LICENCE.txt.
"""


def licence(system):
    parts = re.sub(r"^# .*\n", "", text("THIRD-PARTY.md"))
    parts = re.sub(r"[*`]", "", parts)                     # Markdown signs are only noise in a plain text file
    texts = [text("LICENSE"), "PARTS BY OTHERS\n" + parts, text("report/fonts/OFL.txt"), text("packaging/licences/fltk.txt")]
    if system == "linux":
        texts.append(text("packaging/licences/x11.txt"))
    return "".join((f"{LINE}\n" if i and not t.startswith(LINE) else "") + t.strip() + "\n\n" for i, t in enumerate(texts))


def files_of(program):
    """(name in the zip, bytes, may be started) for a single file or for all files of a Mac app."""
    if program.is_file():
        return [(program.name, program.read_bytes(), True)]
    inside = sorted(p for p in program.rglob("*") if p.is_file())
    if any(p.is_symlink() for p in program.rglob("*")):
        sys.exit("The app contains a link. This script does not store links.")
    return [(p.relative_to(program.parent).as_posix(), p.read_bytes(), p.parent.name == "MacOS") for p in inside]


def make_zip(system, program):
    if program.name != SYSTEMS[system] or not program.exists():
        sys.exit(f"{program}: this must be an existing file with the name {SYSTEMS[system]}")
    texts = [("READ-ME-FIRST.txt", read_me(system)), ("LICENCE.txt", licence(system))]
    if system == "windows":
        texts = [(name, t.replace("\n", "\r\n")) for name, t in texts]
    everything = files_of(program) + [(name, t.encode("utf-8"), False) for name, t in texts]
    RELEASE.mkdir(exist_ok=True)
    with zipfile.ZipFile(RELEASE / f"3GZ-{system}.zip", "w") as out:
        for name, data, starts in everything:
            entry = zipfile.ZipInfo(name, DATE)
            entry.compress_type = zipfile.ZIP_DEFLATED
            entry.create_system = 3                          # 3 = Unix: only then the permissions are kept
            entry.external_attr = (0o100755 if starts else 0o100644) << 16
            out.writestr(entry, data, compresslevel=9)


def main():
    if len(sys.argv) == 3 and sys.argv[1] in SYSTEMS:
        make_zip(sys.argv[1], Path(sys.argv[2]).resolve())
    elif len(sys.argv) != 1:
        sys.exit(__doc__)
    zips = sorted(RELEASE.glob("3GZ-*.zip"))
    sums = "".join(f"{hashlib.sha256(z.read_bytes()).hexdigest()}  {z.name}\n" for z in zips)
    (RELEASE / "SHA256SUMS.txt").write_text(sums, encoding="utf-8", newline="\n")
    print(sums, end="")


if __name__ == "__main__":
    main()
