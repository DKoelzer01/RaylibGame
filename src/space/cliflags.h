#ifndef CLIFLAGS_H
#define CLIFLAGS_H

// (#4819) The game's command-line flags, checked first thing in main(): an unknown "--flag" used to be ignored and the game
// started the main menu, which never exits (a job's mistyped flag held the GPU until its timeout). Every flag parsed
// anywhere (main.cpp, scenario*.cpp, spar.cpp, gymsearch.cpp, recorder.cpp, structplan_tool.cpp) is listed in cliflags.cpp.

#include <cstdio>

// The first argument that starts with "--" and is not a listed flag, or nullptr. Values (numbers, paths, "+connect_lobby")
// pass, as does whatever follows --name, --join-password and --host-password.
const char* CliFlags_FirstUnknown(int argc, const char* const* argv);
// True when --help or -h is given.
bool CliFlags_WantsHelp(int argc, const char* const* argv);
void CliFlags_PrintHelp(FILE* out);
// main()'s check, before any window or log: -1 to go on, else the exit code (0 after --help, 2 for an unknown flag).
int CliFlags_Check(int argc, const char* const* argv);

#endif
