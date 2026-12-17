#pragma once
// (#microtext) Encode/decode the save text of one MicroCell's layers (no coordinates).
#include <string>
#include "microcell.h"

std::string MicroCell_Encode(const MicroCell& c);               // "" for an empty cell
bool MicroCell_Decode(const std::string& text, MicroCell& out); // out cleared first; false (out empty) on malformed text
