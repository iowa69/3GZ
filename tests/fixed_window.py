#!/usr/bin/env python3
"""The program file, READ-ME-FIRST and the licences. Each case was a real mistake in an earlier version.
    python3 tests/fixed_window.py [--engine COMMAND]
The window itself is tested by the program: 3GZ --window-test FOLDER (window/test.cpp)."""
import os, re, struct, sys
import built
ENGINE = built.options(__doc__).engine
ROOT = built.ROOT; bad = 0
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(ROOT, 'packaging'))
import package

def check(name, good, info=''):
    global bad; bad += not good; print(('PASS  ' if good else 'FAIL  ') + name + ('' if good else f'   {str(info)[:300]}'))
flat = lambda text: ' '.join(text.split())

def library_paths(data):
    """RPATH and RUNPATH of a 64-bit Linux program: folders where the system looks for libraries first."""
    place, size, count = struct.unpack_from('<Q', data, 32)[0], *struct.unpack_from('<HH', data, 54)
    parts = [struct.unpack_from('<IIQQQQ', data, place + i * size) for i in range(count)]   # type, flags, offset, address, -, bytes
    offset = lambda address: next(p[2] + address - p[3] for p in parts if p[0] == 1 and p[3] <= address < p[3] + p[5])
    table = next((p for p in parts if p[0] == 2), None)
    if not table: return []
    entries = [struct.unpack_from('<QQ', data, table[2] + i) for i in range(0, table[5], 16)]
    entries = entries[:entries.index((0, 0))]
    names = offset(dict(entries)[5])
    return [data[names + value:data.index(b'\0', names + value)].decode() for kind, value in entries if kind in (15, 29)]

# the last word that is a file is the program: --engine can also be "setarch -R build/3GZ"
program = next(w for w in reversed(ENGINE) if os.path.isfile(w))
with open(program, 'rb') as f: data = f.read()
if data[:5] == b'\x7fELF\x02': check('the program does not look for libraries in a folder of the build computer', library_paths(data) == [], library_paths(data))
else: print('SKIP  library paths: only for the Linux program')

# READ-ME-FIRST: the commands for the terminal
text = {system: package.read_me(system) for system in package.SYSTEMS}
check('Windows: the command also works in PowerShell', re.search(r'^  \.\\3GZ\.exe A\.fna B\.fna --html report\.html$', text['windows'], re.M), text['windows'][-900:])
check('Windows: no command without .\\ or start', not re.search(r'^\s*3GZ\.exe .*--html', text['windows'], re.M))
check('Windows: the text says that the prompt comes back at once', 'The prompt comes back at once' in flat(text['windows']) and 'start /wait 3GZ.exe' in text['windows'])
check('Mac and Linux: their own command', '3GZ.app/Contents/MacOS/3GZ A.fna' in text['mac'] and './3GZ A.fna' in text['linux'] and 'start /wait' not in text['mac'] + text['linux'])
check('READ-ME-FIRST: no line is too long for a small window', all(len(line) <= 80 for t in text.values() for line in t.splitlines()), max((l for t in text.values() for l in t.splitlines()), key=len))

# LICENCE.txt
with open(os.path.join(ROOT, 'packaging', 'fix_fltk.cmake'), encoding='utf-8') as f: patch = f.read()
new = re.search(r'set\(NEW "(.*)"\)', patch)[1]
for system in package.SYSTEMS:
    licence = package.licence(system)
    check(f'{system}: LICENCE.txt says that FLTK is changed, and shows the change', '3GZ contains FLTK with one change' in flat(licence) and new in licence)
    check(f'{system}: LICENCE.txt has the notice of XParseGeometry', 'Massachusetts Institute of Technology 1985, 1986, 1987' in flat(licence) and 'name of M.I.T. not be used in advertising' in flat(licence))
check('the changed file of FLTK gets a note with the date', re.search(r'Changed for 3GZ on \d{4}-\d\d-\d\d', patch))

print('FAIL' if bad else 'PASS', f'{bad} failed' if bad else 'all cases')
sys.exit(bad > 0)
