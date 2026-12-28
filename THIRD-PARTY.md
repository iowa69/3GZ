# Parts by others

- **FLTK 1.4.5**, the library for the window. "3GZ is based in part on the work of the FLTK project (https://www.fltk.org)." Its licence is the GNU LGPL version 2 with exceptions: a program may contain FLTK (static linking) and keep its own licence. 3GZ contains FLTK with one change: one line of `FL/math.h` is different, so that new Microsoft compilers accept it. `packaging/fix_fltk.cmake` makes this change, and it has the same licence as FLTK. FLTK itself contains libpng, zlib, libjpeg, NanoSVG, xutf8 and one function from the X Window System (M.I.T.). "This software is based in part on the work of the Independent JPEG Group." All texts: `packaging/licences/fltk.txt`.
- **X11 libraries** (libXft, libXinerama, libXcursor, libXfixes, libXrender, libXext), only in 3GZ for Linux. Free licences of the MIT type: `packaging/licences/x11.txt`.
- **Fonts.** Atkinson Hyperlegible Next and Atkinson Hyperlegible Mono, by the Atkinson Hyperlegible Project Authors (Braille Institute). SIL Open Font License 1.1: `report/fonts/OFL.txt`. The fonts are inside 3GZ and inside every report.
- **Example genomes.** Three genomes of *Bacillus subtilis* from NCBI RefSeq: GCF_000009045.1, GCF_000789275.1 and GCF_000209795.2. They are inside 3GZ. NCBI places no restrictions on the use of these data. The people who submitted a genome may have rights to it: https://www.ncbi.nlm.nih.gov/home/about/policies/
- **Test genomes.** Three genomes of *Prochlorococcus marinus* from NCBI RefSeq: GCF_000011465.1, GCF_000011485.1 and GCF_047497115.1. They are only in the source code, in `tests/genomes`.

The MIT licence of 3GZ covers its own code and texts. It does not cover the parts in this list. The text of each licence is in LICENCE.txt, next to 3GZ in the zip file.
