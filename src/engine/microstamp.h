#ifndef MICROSTAMP_H
#define MICROSTAMP_H

#include <string>
#include <vector>

// (#3405) Microblock stamps: named shapes of boxes of bits (a cell of 1/16 m splits into 16 bits per axis), from
// resources/data/micro_stamps.txt. Pure data and integer math (deterministic, no GL).
struct MicroStampBox { int lo[3] = {0,0,0}, hi[3] = {0,0,0}; }; // bits [lo,hi), axes x,y,z, hi > lo
struct MicroStamp { std::string name, cat; std::vector<MicroStampBox> boxes; };

// Parses the text: one stamp per line `stamp <name> cat=<cat> box x0 y0 z0 x1 y1 z1 [box ...]`; blank lines and lines
// starting with '#' skipped. A bad line (no name, no box, a box with hi <= lo or a coordinate outside 0..64, a duplicate
// name, an unknown word) is skipped and counted. Returns the number of good stamps; `bad` gets the skipped count.
int MicroStamps_Parse(const std::string& text, std::vector<MicroStamp>& out, int* bad = nullptr);
// Reads resources/data/micro_stamps.txt once (path argument defaults to that) into the shared list; false if the file is
// missing. Returns the list.
bool MicroStamps_Load(const std::string& path = "resources/data/micro_stamps.txt");
const MicroStamp* MicroStamps_Find(const std::string& name); // nullptr when unknown or not loaded
const std::vector<MicroStamp>& MicroStamps_All();

struct NetMicroBox;
struct NetMicro;
// The stamp's boxes after mirroring x (about the stamp's x extent) then turning by Orientation(orient), moved so the minimum
// corner is 0 on every axis. false when orient > 23 or an extent exceeds 64 bits.
bool MicroStamp_Expand(const MicroStamp& s, int orient, bool mirror, std::vector<NetMicroBox>& out);
// A Stamp request (mode 2) into an Add request (mode 0): same material, x, y, z; boxes from MicroStamp_Expand(Find(req.stamp),
// req.orient & 31, (req.orient & 128) != 0); false when the stamp is unknown or expansion fails.
bool MicroStamp_ToBoxes(const NetMicro& req, NetMicro& out);

#endif // MICROSTAMP_H
