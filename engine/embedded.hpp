// embedded.hpp - the files that are inside the program: the JavaScript, the style, the fonts and the icon of the report.
// The definition is made by tools/embed.cpp during the build. See there for the list of names.
#pragma once
#include <string>
#include <string_view>

namespace gz {

std::string_view embedded(std::string_view name);        // for example embedded("report.css"). A wrong name is a bug: std::logic_error

}  // namespace gz
