# FLTK 1.4.5 defines rint() and copysign() for Windows. New Microsoft compilers have them, and refuse a second one
# (error C2169). CMake runs this file one time, in the folder of FLTK, after the download.
# The licence of FLTK (LGPL) asks for a note with the date in each changed file. packaging/licences/fltk.txt shows the change.
file(READ FL/math.h TEXT)
set(OLD "&& !defined(__MINGW32__)")
set(NEW "&& !defined(__MINGW32__) && !defined(_MSC_VER)")
string(FIND "${TEXT}" "${NEW}" DONE)
if(DONE EQUAL -1)
  string(FIND "${TEXT}" "${OLD}" PLACE)
  if(PLACE EQUAL -1)
    message(FATAL_ERROR "FL/math.h is not the file of FLTK 1.4.5")
  endif()
  string(REPLACE "${OLD}" "${NEW}" TEXT "${TEXT}")
  string(PREPEND TEXT "/* Changed for 3GZ on 2026-12-28: no rint() and copysign() for Microsoft compilers, because they have their own. */\n")
  file(WRITE FL/math.h "${TEXT}")
endif()
