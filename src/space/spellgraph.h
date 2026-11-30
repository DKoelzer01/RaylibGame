#ifndef SPELLGRAPH_H
#define SPELLGRAPH_H

// (#2591, the spell grammar #2578) A spell program as a graph: nodes (tokens from spelltokens.h, with an editor position and
// an optional parameter) joined by wires (from node, output pin, to node). Pure data and its one-line text form, the only
// thing ever stored, sent or compared:
//     g1/<node>,<node>,.../<wire>,<wire>,...
//     node := <code>[:<param>][@<x>_<y>]     (index = position in the list; node 0 is the root)
//     wire := <from>.<pin>-<to>              (decimal indices and pin number)
// Limits: 32 nodes, 64 wires, 400 characters. The compiler (spellcompile.h) checks what the graph means; this file only
// checks that the text is well formed.

#include <string>
#include <vector>

constexpr int kGraphMaxNodes = 32;
constexpr int kGraphMaxWires = 64;
constexpr int kGraphMaxChars = 400;
constexpr int kGraphMaxPins = 8;       // the root has up to 8 Flow pins; every other node has fewer
constexpr int kGraphMaxCell = 255;     // editor grid cells, 0..255 each

struct GraphNode {
    int token = -1;                    // SpellTokens index
    int param = 0;                     // 0 = none; else 1..999
    int x = -1, y = -1;                // editor grid cells; x < 0: no position (the editor lays it out)
    bool operator==(const GraphNode& o) const { return token == o.token && param == o.param && x == o.x && y == o.y; }
};
struct GraphWire {
    int from = 0, pin = 0, to = 0;
    bool operator==(const GraphWire& o) const { return from == o.from && pin == o.pin && to == o.to; }
};
struct SpellGraph {
    std::vector<GraphNode> nodes;
    std::vector<GraphWire> wires;
    bool operator==(const SpellGraph& o) const { return nodes == o.nodes && wires == o.wires; }
};

// Errors (short identifiers written to *error): TooLong, UnknownVersion, BadFormat, UnknownToken. `out` is left unchanged on failure.
bool SpellGraph_Parse(const std::string& text, SpellGraph& out, std::string* error = nullptr);
std::string SpellGraph_Text(const SpellGraph& g);        // canonical: nodes as stored, wires stably sorted by (from, pin)
// The v1 text "shape:effect+effect:modifier+modifier" (spellcast.h) as a graph: the root, the modifiers in order, the shape,
// its effects on the carrier's Deliver pin. False on an unknown id or a shape the grammar does not have yet (projectile).
bool SpellGraph_FromLegacy(const std::string& text, SpellGraph& out);
SpellGraph SpellGraph_Starter();                         // g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2

#endif
