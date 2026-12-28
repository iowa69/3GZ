# Builds 3GZ: one program with everything inside.
#
#   cmake -S . -B build
#   cmake --build build --config Release --parallel
#
# Result: build/3GZ (Linux), build/3GZ.app (Mac), build/Release/3GZ.exe (Windows).
# It needs a C++20 compiler. Linux also needs the development files of X11, Xft and fontconfig: see tests/README.md.
# FLTK is downloaded once, and its checksum is tested. To use a folder that you already have (no internet):
#   -DFETCHCONTENT_SOURCE_DIR_FLTK=/path/to/fltk-1.4.5
# To search for mistakes in memory or in threads (GCC and Clang):
#   -DSANITIZE=address,undefined    or    -DSANITIZE=thread
cmake_minimum_required(VERSION 3.24)

file(STRINGS engine/settings.hpp VERSION_LINE REGEX " VERSION = ")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" VERSION_NUMBER "${VERSION_LINE}")
set(CMAKE_OSX_ARCHITECTURES "arm64;x86_64" CACHE STRING "Processors of the Mac app")
set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Oldest macOS")
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")   # inside the program: no DLL to install
project(3GZ VERSION ${VERSION_NUMBER} LANGUAGES C CXX)

set(SANITIZE "" CACHE STRING "Sanitizers, for example address,undefined")
get_property(MANY_CONFIGURATIONS GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT MANY_CONFIGURATIONS AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
include(CheckPIESupported)
check_pie_supported()
find_package(Threads REQUIRED)

# ---------------------------------------------------------------- compiler settings

if(MSVC)
  # /fp:precise keeps the order of all calculations, and it never joins a * b + c into one rounding step.
  # /MP compiles several files at the same time.
  add_compile_options(/utf-8 /fp:precise /guard:cf /MP)
  add_link_options(/guard:cf /CETCOMPAT)
else()
  # The same digits on every processor: a * b + c is always rounded two times.
  add_compile_options(-ffp-contract=off -fstack-protector-strong)
  if(SANITIZE)
    add_compile_options(-fsanitize=${SANITIZE} -fno-omit-frame-pointer -g)
    add_link_options(-fsanitize=${SANITIZE})
    if(SANITIZE MATCHES "undefined")
      add_compile_options(-fno-sanitize-recover=undefined)
    endif()
  else()
    add_compile_options("$<$<CONFIG:Release>:-U_FORTIFY_SOURCE;-D_FORTIFY_SOURCE=2>")
  endif()
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_link_options(-Wl,-z,relro,-z,now,-z,noexecstack)
  endif()
endif()

add_library(3gz_rules INTERFACE)                           # only for our own code, not for FLTK
if(MSVC)
  target_compile_options(3gz_rules INTERFACE /W4 /permissive- /EHsc /Zc:__cplusplus)
  target_compile_definitions(3gz_rules INTERFACE NOMINMAX WIN32_LEAN_AND_MEAN _CRT_SECURE_NO_WARNINGS)
else()
  target_compile_options(3gz_rules INTERFACE -Wall -Wextra -Wconversion)
endif()

if(NOT SANITIZE)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT WHOLE_PROGRAM OUTPUT IGNORED LANGUAGES CXX)
endif()

# ---------------------------------------------------------------- the engine, with the report and the examples inside

add_executable(embed tools/embed.cpp)
target_link_libraries(embed PRIVATE 3gz_rules)

set(PARTS)
set(PART_FILES)
foreach(FILE base.js guide.js explain.js charts.js pack.js stats.js core.js answer.js size.js kmers.js
             synteny.js zoom.js events.js letters.js proteins.js reads.js three.js why.js about.js report.js report.css fonts/OFL.txt fonts/a-400-normal.woff2
        fonts/a-700-normal.woff2 fonts/m-400.woff2 icon.svg icon.png)
  get_filename_component(NAME ${FILE} NAME)
  list(APPEND PARTS ${NAME}=${CMAKE_CURRENT_SOURCE_DIR}/report/${FILE})
  list(APPEND PART_FILES report/${FILE})
endforeach()
list(APPEND PARTS --examples)
foreach(NAME Bsubtilis_168.fna.gz Bsubtilis_168_second_assembly.fna.gz Bsubtilis_natto_BEST195.fna.gz)
  list(APPEND PARTS ${NAME}=${CMAKE_CURRENT_SOURCE_DIR}/examples/${NAME})
  list(APPEND PART_FILES examples/${NAME})
endforeach()
add_custom_command(
  OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/embedded.cpp
  COMMAND embed ${CMAKE_CURRENT_BINARY_DIR}/embedded.cpp ${PARTS}
  DEPENDS embed ${PART_FILES}
  COMMENT "Putting the report and the example genomes into the program"
  VERBATIM)

file(GLOB ENGINE_FILES CONFIGURE_DEPENDS engine/*.cpp engine/*.hpp)
add_library(engine STATIC ${ENGINE_FILES} ${CMAKE_CURRENT_BINARY_DIR}/embedded.cpp)
target_include_directories(engine PUBLIC engine)
target_link_libraries(engine PRIVATE 3gz_rules PUBLIC Threads::Threads)

# ---------------------------------------------------------------- FLTK, the library for the window

set(FLTK_BUILD_TEST OFF CACHE BOOL "" FORCE)
set(FLTK_BUILD_FLUID OFF CACHE BOOL "" FORCE)
set(FLTK_BUILD_FLTK_OPTIONS OFF CACHE BOOL "" FORCE)
set(FLTK_BUILD_FORMS OFF CACHE BOOL "" FORCE)
set(FLTK_BUILD_GL OFF CACHE BOOL "" FORCE)
set(FLTK_BACKEND_WAYLAND OFF CACHE BOOL "" FORCE)          # X11 also works on Wayland desktops, and needs fewer libraries
set(FLTK_MSVC_RUNTIME_DLL OFF CACHE BOOL "" FORCE)
foreach(LIBRARY LIBJPEG LIBPNG ZLIB)
  set(FLTK_USE_SYSTEM_${LIBRARY} OFF CACHE BOOL "" FORCE)
endforeach()

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  # Small X11 libraries go into the program. Some computers do not have them. libX11, fontconfig and freetype
  # stay outside: every desktop has them, and they must fit the settings and fonts of that desktop.
  set(INSIDE Xft Xinerama Xcursor Xfixes Xrender Xext)
  foreach(NAME IN LISTS INSIDE)
    find_library(X11_${NAME}_LIB NAMES lib${NAME}.a ${NAME})
  endforeach()
endif()

include(FetchContent)
FetchContent_Declare(fltk
  URL https://github.com/fltk/fltk/releases/download/release-1.4.5/fltk-1.4.5-source.tar.gz
  URL_HASH SHA256=eede1fb2b8e9c2e581e77082e15252145855c79aad30070ee3b24aabe2f926f1
  PATCH_COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_SOURCE_DIR}/packaging/fix_fltk.cmake)
FetchContent_MakeAvailable(fltk)

# ---------------------------------------------------------------- 3GZ

file(GLOB WINDOW_FILES CONFIGURE_DEPENDS window/*.cpp window/*.hpp)
add_executable(3GZ WIN32 MACOSX_BUNDLE ${WINDOW_FILES})
target_include_directories(3GZ SYSTEM PRIVATE $<TARGET_PROPERTY:fltk,INTERFACE_INCLUDE_DIRECTORIES>)   # no warnings from FLTK
target_link_libraries(3GZ PRIVATE 3gz_rules engine fltk::images fltk::fltk)
set_target_properties(3GZ engine PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE "${WHOLE_PROGRAM}")
set_target_properties(3GZ PROPERTIES SKIP_BUILD_RPATH ON)  # the program must not look for libraries in folders of this computer

if(WIN32)
  configure_file(packaging/3GZ.rc.in 3GZ.rc @ONLY)
  target_sources(3GZ PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/3GZ.rc packaging/3GZ.manifest)
elseif(APPLE)
  target_sources(3GZ PRIVATE packaging/3GZ.icns)
  set_source_files_properties(packaging/3GZ.icns PROPERTIES MACOSX_PACKAGE_LOCATION Resources)
  set_target_properties(3GZ PROPERTIES MACOSX_BUNDLE_INFO_PLIST ${CMAKE_CURRENT_SOURCE_DIR}/packaging/Info.plist.in)
  target_link_options(3GZ PRIVATE $<$<CONFIG:Release>:-Wl,-dead_strip>)
  # Apple Silicon starts only signed programs. "-" is a signature without a certificate.
  add_custom_command(TARGET 3GZ POST_BUILD COMMAND codesign --force --sign - $<TARGET_BUNDLE_DIR:3GZ> VERBATIM)
else()
  foreach(NAME IN LISTS INSIDE)
    target_link_libraries(3GZ PRIVATE ${X11_${NAME}_LIB})
  endforeach()
  # The libraries inside need these, so they must come after them.
  target_link_libraries(3GZ PRIVATE ${Fontconfig_LIBRARY} ${FREETYPE_LIBRARY_RELEASE} ${X11_X11_LIB})
  if(NOT SANITIZE)
    target_link_options(3GZ PRIVATE -static-libstdc++ -static-libgcc $<$<CONFIG:Release>:-s>)
  endif()
endif()
