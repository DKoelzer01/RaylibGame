// building/decor_free_place (#3289): a table and a seat are placed on a plot at free sub-cell positions and yaws, one is
// turned in place and one moved to another cell, then the set is saved and loaded: position and yaw must come back.
#include "scenario.h"
#include "plots.h"
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>

SCENARIO("building/decor_free_place") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.step("place, turn, move, save, reload", 30.0, [](ScenarioCtx& c) {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
        if (!c.check("plot created", p != nullptr)) return true;
        const int table = p->placeDecor(PartType::Table, { 2, 2, 2 }, 5, 11, 1355);
        const int seat = p->placeDecor(PartType::Seat, { 4, 2, 2 }, 3, 3, -300);
        c.check("both placed", table >= 0 && seat >= 0);
        if (table < 0 || seat < 0) return true;
        FreeXform x{};
        c.check("seat yaw wrapped", p->freeXform(seat, x) && x.yaw10 == 3300);
        const int turned = p->moveDecor(table, { 2, 2, 2 }, FreeXform{ 5, 11, 2700 });
        c.eq("turn in place keeps the index", turned, table);
        const int moved = p->moveDecor(seat, { 6, 2, 2 }, FreeXform{ 8, 1, 450 });
        c.check("moved to another cell", moved >= 0 && p->partAt({ 6, 2, 2 }) == moved && p->partAt({ 4, 2, 2 }) < 0);
        if (moved < 0) return true;

        const char* tmpDir = getenv("TEMP") ? getenv("TEMP") : getenv("TMPDIR") ? getenv("TMPDIR") : ".";
        const std::string path = std::string(tmpDir) + "/raylibgame-decor-free-place.tmp";
        FILE* f = fopen(path.c_str(), "w+b");
        if (!c.check("scratch file", f != nullptr)) return true;
        set.save(f);
        fflush(f);
        rewind(f);
        PlotSet back;
        const bool ok = back.load(f);
        fclose(f);
        remove(path.c_str());
        c.check("reload ok", ok && back.plots.size() == 1);
        if (!ok || back.plots.size() != 1) return true;
        Plot* q = back.plots[0].get();
        FreeXform a{}, b{};
        c.check("table kept position and yaw", q->partAt({ 2, 2, 2 }) == table && q->freeXform(table, a) && a.ox == 5 && a.oz == 11 && a.yaw10 == 2700);
        const int qs = q->partAt({ 6, 2, 2 });
        c.check("seat kept position and yaw", qs >= 0 && q->parts[qs].type == PartType::Seat && q->freeXform(qs, b) && b.ox == 8 && b.oz == 1 && b.yaw10 == 450);
        return true;
    });
}
