// v2 relief builder (#3244 P0): the steps, plinths and posts around a building, run between props and wear.
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "plots.h" // Orientation, Plot::Footprint, BuildMaterialForItem
#include "voxel.h" // Int3

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <string>
#include <vector>

// (#3244 P0) The first orientation whose part-space x column is lx and y column is ly, i.e. the one that puts a part
// facing lx with its up along ly. 255 when no such rotation exists (lx == ly: the columns must differ).
uint8_t SpOrientXY(Int3 lx, Int3 ly) {
    for (int o = 0; o < 24; ++o) {
        const int* m = Orientation(o);
        if (m[0] == lx.x && m[3] == lx.y && m[6] == lx.z && m[1] == ly.x && m[4] == ly.y && m[7] == ly.z) return (uint8_t)o;
    }
    return 255;
}

// The orientation whose local +x points along dir (a unit step), or 0 when none does.
static uint8_t SpOrientX(Int3 dir) {
    for (int o = 0; o < 24; o++) {
        const int* m = Orientation(o);
        if (m[0] == dir.x && m[3] == dir.y && m[6] == dir.z) return (uint8_t)o;
    }
    return 0;
}

// A volume rect in bu, as SpCellIn reads it (the shell's own SpCellIn is file-local).
static bool SpCellIn(const SpRect& r, int x, int y) { return x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h; }

// (#3563) cell -> bu index, floor.
static int SpBuIdx(int c, int u) { return c >= 0 ? c / u : -((-c + u - 1) / u); }

// One part, or nothing: false and nothing added when a cell is taken (in occ, or, for a part outside, under a volume
// rect of m), else the part and its role go in and its cells become taken.
bool SpTryAdd(SpBuilt& out, SpOcc& occ, const SpMass& m, Part part, SpRole role, bool outside, int u) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(part, fp);
    for (const auto& c : fp) {
        if (occ.cells.count({ c.first.x, c.first.y, c.first.z })) return false;
        if (outside) {
            const int bx = SpBuIdx(c.first.x, u), bz = SpBuIdx(c.first.z, u); // (#3563) floor(x/u), floor(z/u): a cell below 0 is in a negative bu
            for (const SpRect& v : m.volumes)
                if (SpCellIn(v, bx, bz)) return false;
        }
    }
    out.parts.push_back(part);
    out.roles.push_back(role);
    for (const auto& c : fp) occ.cells.insert({ c.first.x, c.first.y, c.first.z });
    return true;
}

// The origin that puts a part's footprint min corner at the box min corner.
static Int3 placeInBox(PartType t, uint8_t o, Int3 box) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ t, { 0, 0, 0 }, o, 0 }, fp);
    int minX = fp[0].first.x, minY = fp[0].first.y, minZ = fp[0].first.z;
    for (const auto& c : fp) {
        minX = std::min(minX, c.first.x);
        minY = std::min(minY, c.first.y);
        minZ = std::min(minZ, c.first.z);
    }
    return { box.x - minX, box.y - minY, box.z - minZ };
}

// (#3244 part 11) The outer face of a wall bu: true, with (nx, nz) the unit step out, when exactly one of the 4 side
// bus is outside every volume rect of m (a corner bu, with two, and an inner bu, with none, give false).
static bool SpOuterFace(const SpMass& m, int bx, int bz, int& nx, int& nz) {
    static const Int3 kDirs[4] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    int n = 0;
    for (const Int3& d : kDirs) {
        bool outside = true;
        for (const SpRect& v : m.volumes)
            if (SpCellIn(v, bx + d.x, bz + d.z)) { outside = false; break; }
        if (outside) { ++n; nx = d.x; nz = d.z; }
    }
    return n == 1;
}

// (#3244 P0) The relief steps around the building; the steps themselves come later.
void StructPlan_ReliefV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, const SiteBrief& brief, SpBuilt& out) {
    (void)brief;
    const int u = st.grid; // (#3563) cells per bu; production passes the culture's own style (structplan_shell.cpp:697), tests set grid = 1

    // Rebuild the occupancy set from every part currently in `out`.
    auto rebuildOcc = [&out]() {
        SpOcc o;
        for (const Part& part : out.parts) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(part, fp);
            for (const auto& c : fp) o.cells.insert({ c.first.x, c.first.y, c.first.z });
        }
        return o;
    };

    // (#3244 P0) Jetty: Panel2 cladding on the outer face of wall blocks at even storey lines, with corbels underneath.
    if (st.Relief("jetty") >= 0 && std::find(p.features.begin(), p.features.end(), std::string("jetty")) != p.features.end()) {
        SpOcc occ = rebuildOcc();
        const size_t n0 = out.parts.size();

        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Wall) continue;
            const Int3 pos = out.parts[i].origin;
            if (pos.y < st.storeyCells || pos.y % u != 0) continue;
            const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);

            int nx = 0, nz = 0;
            if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

            const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
            const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;
            const Int3 lx = { nz, 0, -nx };
            const uint8_t o = (u == 1) ? SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 }) : SpOrientXY(lx, Int3{ 0, 1, 0 });
            if (o == 255) continue;

            const PartType panelT = (u == 1) ? PartType::Panel : PartType::Panel2;
            const Part panelPart{ panelT, placeInBox(panelT, o, { x0, pos.y, z0 }), o, out.parts[i].material };
            const bool panelAdded = SpTryAdd(out, occ, m, panelPart, SpRole::Wall, true, u);

            if (panelAdded && pos.y == st.storeyCells) {
                const int buIndex = (nx != 0) ? pos.z : pos.x;
                if (SpBuIdx(buIndex, u) % 2 == 0) {
                    const int corbelM = BuildMaterialForItem(st.palette.floor.c_str());
                    if (corbelM >= 0) {
                        const Int3 cell = (nx != 0) ? Int3{ x0, pos.y - 1, pos.z } : Int3{ pos.x, pos.y - 1, z0 };
                        const uint8_t oCorbel = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, -1, 0 });
                        if (oCorbel != 255) {
                            const Part corbelPart{ PartType::Slab, placeInBox(PartType::Slab, oCorbel, cell), oCorbel, (uint8_t)corbelM };
                            SpTryAdd(out, occ, m, corbelPart, SpRole::Trim, true, u);
                        }
                    }
                }
            }
        }
    }

    // (#3244 P0) Plinth course: a Panel2 band against the outer face of every Plinth Block under the top course.
    if (st.Relief("plinth") >= 0) {
        SpOcc occ = rebuildOcc();

        const int plM = BuildMaterialForItem(st.palette.plinth.c_str());
        const size_t n0 = out.parts.size();
        const int P = st.Relief("plinth"); // courses
        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Plinth) continue;
            const Int3 pos = out.parts[i].origin;
            if (pos.y >= u * P || pos.y % u != 0) continue;
            const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);

            int nx = 0, nz = 0;
            if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

            const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
            const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;
            // At u == 1 the band is a 1-cell Panel, whose thickness is local +x, so it faces along (nx, 0, nz); at u == 2
            // it is a Panel2, whose 2 cells run across the face (lx) and whose thickness is local +z outward.
            const Int3 lx = { nz, 0, -nx };
            const uint8_t o = (u == 1) ? SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 }) : SpOrientXY(lx, Int3{ 0, 1, 0 });
            if (o == 255) continue;

            const PartType panelT = (u == 1) ? PartType::Panel : PartType::Panel2;
            const Int3 origin = placeInBox(panelT, o, { x0, pos.y, z0 });
            SpTryAdd(out, occ, m, Part{ panelT, origin, o, (uint8_t)plM }, SpRole::Plinth, true, u);
        }
    }

    // (#3244 P0) String course: a thin ledge (Slab) trim on each of the two outer-row cells of the first course above every storey line.
    if (st.Relief("string") >= 0) {
        SpOcc occ = rebuildOcc();

        const int trimM = BuildMaterialForItem(st.palette.trim.c_str());
        const size_t n0 = out.parts.size();
        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Wall) continue;
            const Int3 pos = out.parts[i].origin;
            if (pos.y < st.storeyCells || pos.y % st.storeyCells != 0) continue;
            const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);

            int nx = 0, nz = 0;
            if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

            const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
            const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;
            const uint8_t o = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 }); // local +x outward, up
            if (o == 255) continue;

            // The two cells of the outer row along the wall: across the face when it runs in x, along it otherwise.
            Int3 cells[2];
            if (nx != 0) {
                cells[0] = { x0, pos.y, pos.z };
                cells[1] = { x0, pos.y, pos.z + 1 };
            } else {
                cells[0] = { pos.x, pos.y, z0 };
                cells[1] = { pos.x + 1, pos.y, z0 };
            }
            for (int k = 0; k < u; ++k) {
                const Int3& cell = cells[k];
                SpTryAdd(out, occ, m, Part{ PartType::Slab, placeInBox(PartType::Slab, o, cell), o, (uint8_t)trimM }, SpRole::Trim, true, u);
            }
        }
    }

    // (#3244 P0) Cornice: a two-part band on the top course of every wall block.
    if (st.Relief("cornice") >= 0) {
        const int trimM = BuildMaterialForItem(st.palette.trim.c_str());
        SpOcc occ = rebuildOcc();
        const size_t n0 = out.parts.size();
        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Wall) continue;
            const Int3 pos = out.parts[i].origin;
            // TOP course check: no Block with Wall or Plinth role at same x,z and y+2
            bool isTop = true;
            for (size_t j = 0; j < n0; ++j) {
                if (out.parts[j].type != SpUnitPart(u)) continue;
                if (out.roles[j] != SpRole::Wall && out.roles[j] != SpRole::Plinth) continue;
                if (out.parts[j].origin.x == pos.x && out.parts[j].origin.z == pos.z && out.parts[j].origin.y == pos.y + u) {
                    isTop = false;
                    break;
                }
            }
            if (!isTop) continue;

            const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);

            int nx = 0, nz = 0;
            if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

            const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
            const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;

            // The two outer-row cells along the wall
            Int3 cells[2];
            cells[0] = nx != 0 ? Int3{ x0, pos.y, pos.z } : Int3{ pos.x, pos.y, z0 };
            cells[1] = nx != 0 ? Int3{ x0, pos.y, pos.z + 1 } : Int3{ pos.x + 1, pos.y, z0 };

            for (int k = 0; k < u; ++k) {
                const Int3& cell = cells[k];
                // (a) Panel unless prefab
                if (st.construction != "prefab") {
                    const uint8_t o = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 });
                    if (o != 255)
                        SpTryAdd(out, occ, m, Part{ PartType::Panel, placeInBox(PartType::Panel, o, cell), o, (uint8_t)trimM }, SpRole::Trim, true, u);
                }
                // (b) Slab at cell shifted up one, upside-down
                const Int3 cellUp = { cell.x, cell.y + 1, cell.z };
                const uint8_t oS = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, -1, 0 });
                if (oS != 255)
                    SpTryAdd(out, occ, m, Part{ PartType::Slab, placeInBox(PartType::Slab, oS, cellUp), oS, (uint8_t)trimM }, SpRole::Trim, true, u);
            }
        }
    }

    // (#3244 P0) Corbels: a small bracket under each eave cell that touches a wall.
    if (st.Relief("corbels") >= 0) {
        const int trimM = BuildMaterialForItem(st.palette.trim.c_str());
        // Log trim would show as big log-end discs, so use the floor material for the bracket.
        int corbelM = trimM;
        if (st.palette.trim.size() >= 4 && st.palette.trim.compare(st.palette.trim.size() - 4, 4, "_log") == 0)
            corbelM = BuildMaterialForItem(st.palette.floor.c_str());
        if (corbelM < 0) corbelM = trimM;
        SpOcc occ = rebuildOcc();

        // Build wall map: cell (bu) -> part index
        std::map<std::array<int, 3>, size_t> wallMap;
        const size_t n0 = out.parts.size();
        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Wall) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                const int bx = SpBuIdx(c.first.x, u), bz = SpBuIdx(c.first.z, u);
                wallMap[{ bx, 0, bz }] = i;
            }
        }

        // Collect single-cell Slope parts with role Roof whose bu is outside all volumes
        const Int3 dirs[4] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        for (size_t i = 0; i < n0; ++i) {
            if (out.parts[i].type != PartType::Slope || out.roles[i] != SpRole::Roof) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            if (fp.size() != 1) continue;
            const Int3 c = fp[0].first;
            const int cbx = SpBuIdx(c.x, u), cbz = SpBuIdx(c.z, u);
            bool inside = false;
            for (const SpRect& v : m.volumes)
                if (SpCellIn(v, cbx, cbz)) {
                    inside = true;
                    break;
                }
            if (inside) continue;

            for (const Int3& d : dirs) {
                const int nbx = SpBuIdx(c.x - d.x, u), nbz = SpBuIdx(c.z - d.z, u);
                if (wallMap.count({ nbx, 0, nbz }) == 0) continue;
                const int t = d.x != 0 ? c.z : c.x;
                if ((t & 3) != 0) continue;
                const Int3 corbelCell = { c.x, c.y - 1, c.z };
                const uint8_t o = SpOrientXY(Int3{ -d.z, 0, d.x }, Int3{ 0, -1, 0 });
                if (o == 255) continue;
                SpTryAdd(out, occ, m, Part{ PartType::Slab, placeInBox(PartType::Slab, o, corbelCell), o, (uint8_t)corbelM }, SpRole::Trim, true, u);
                break;
            }
        }
    }

    // (#3244 P0, part 11) Door hood: a plank shelf (upside-down Slabs) on top of the lintel box, the door width + 1 cell each side, with a Post bracket under each end where solid wall is behind it; never in the opening. One-storey volumes under an eave (overhang >= 1) get a pair of plank door posts from the ground to the lintel in place of the hood. Log trim becomes oak planks (no end grain).
    if (st.Relief("canopy") >= 0) {
        SpOcc occ = rebuildOcc();

        std::string hoodItem = st.palette.trim;
        if (hoodItem.find("_log") != std::string::npos) hoodItem = "oak_planks"; // a cut log strip shows end-grain discs
        const int hoodM = BuildMaterialForItem(hoodItem.c_str());
        if (hoodM >= 0) {
            const int dl = std::min(st.storeyCells / u - 1, (st.doorH + u - 1) / u);
            const int lintelY = u * dl;
            const size_t n0 = out.parts.size();

            for (size_t i = 0; i < n0; ++i) {
                // Identify door lintels: Block with role Trim or Arch with role Door at lintelY, even x and z.
                const bool isLintel = (out.parts[i].type == PartType::Block && out.roles[i] == SpRole::Trim)
                                   || (out.parts[i].type == PartType::Arch && out.roles[i] == SpRole::Door);
                if (!isLintel) continue;
                const Int3 pos = out.parts[i].origin;
                if (pos.y != lintelY) continue;
                if (pos.x % u != 0 || pos.z % u != 0) continue;

                // Check the 8 cells one course below (y-2 to y-1, x to x+1, z to z+1) are all empty (open door gap).
                bool openGap = true;
                for (int a = 0; a < u && openGap; ++a)
                    for (int b = 0; b < u && openGap; ++b)
                        for (int c = 0; c < u && openGap; ++c)
                            if (occ.cells.count({ pos.x + a, pos.y - u + b, pos.z + c }))
                                openGap = false;
                if (!openGap) continue;

                const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);
                bool openModule = false; // a gantry or porch has no door: its runway / roof edge is not a lintel
                for (size_t v = 0; v < m.volumes.size() && v < m.kinds.size(); ++v)
                    if ((m.kinds[v] == "gantry" || m.kinds[v] == "porch") && SpCellIn(m.volumes[v], bx, bz)) { openModule = true; break; }
                if (openModule) continue;
                int nx = 0, nz = 0;
                if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

                // Hood cells: the 4 outer-row cells along the wall at lintelY + 1, one cell above the lintel base so a player on the door step (feet 1 cell up) keeps 3 cells of headroom.
                const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
                const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;
                Int3 cells[4];
                if (nx != 0) {
                    cells[0] = { x0, lintelY + 1, pos.z - 1 };
                    cells[1] = { x0, lintelY + 1, pos.z };
                    cells[2] = { x0, lintelY + 1, pos.z + 1 };
                    cells[3] = { x0, lintelY + 1, pos.z + u };
                } else {
                    cells[0] = { pos.x - 1, lintelY + 1, z0 };
                    cells[1] = { pos.x, lintelY + 1, z0 };
                    cells[2] = { pos.x + 1, lintelY + 1, z0 };
                    cells[3] = { pos.x + u, lintelY + 1, z0 };
                }

                int doorStoreys = 1;
                for (size_t v = 0; v < m.volumes.size(); ++v)
                    if (SpCellIn(m.volumes[v], bx, bz)) { if (v < m.storeys.size()) doorStoreys = m.storeys[v]; break; }
                const bool underEave = doorStoreys <= 1 && st.overhang >= 1.f; // (BuildingStyle::overhang is a float, cells)

                if (underEave) {
                    // Door posts: a plank post from the ground to the lintel at each outer-row end cell.
                    const uint8_t po = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 });
                    if (po != 255) {
                        for (const Int3& cell : { cells[0], cells[3] }) {
                            for (int y = 0; y <= lintelY; ++y) {
                                Int3 pcell = { cell.x, y, cell.z };
                                SpTryAdd(out, occ, m, Part{ PartType::Post, placeInBox(PartType::Post, po, pcell), po, (uint8_t)hoodM }, SpRole::Trim, true, u);
                            }
                        }
                    }
                } else {
                    // The shelf: the same 4 cells, each an upside-down Slab on top of the lintel box.
                    const uint8_t so = SpOrientXY(Int3{ 1, 0, 0 }, Int3{ 0, -1, 0 });
                    if (so != 255) {
                        for (const Int3& cell : cells)
                            SpTryAdd(out, occ, m, Part{ PartType::Slab, placeInBox(PartType::Slab, so, cell), so, (uint8_t)hoodM }, SpRole::Trim, true, u);
                    }

                    // The brackets: a Post under each shelf end where the wall cell behind it is solid.
                    for (int k = 0; k < 2; ++k) {
                        const Int3& cell = cells[k == 0 ? 0 : 3];
                        const Int3 bcell = { cell.x, lintelY, cell.z };
                        if (!occ.cells.count({ bcell.x - nx, bcell.y, bcell.z - nz })) continue;
                        const uint8_t po = SpOrientXY(Int3{ nx, 0, nz }, Int3{ 0, 1, 0 });
                        if (po == 255) continue;
                        SpTryAdd(out, occ, m, Part{ PartType::Post, placeInBox(PartType::Post, po, bcell), po, (uint8_t)hoodM }, SpRole::Trim, true, u);
                    }
                }
            }
        }
    }

    if (st.Relief("braces") >= 0) {
        SpOcc occ = rebuildOcc();

        const int wallM = BuildMaterialForItem(st.palette.wall.c_str());
        const int trimM = BuildMaterialForItem(st.palette.trim.c_str());
        if (wallM >= 0 && trimM >= 0) {
            const size_t n0 = out.parts.size();
            for (size_t i = 0; i < n0; ++i) {
                if (out.parts[i].type != SpUnitPart(u) || out.roles[i] != SpRole::Wall || out.parts[i].material != wallM) continue;
                const Int3 pos = out.parts[i].origin;
                if (pos.x % u != 0 || pos.y % u != 0 || pos.z % u != 0) continue;
                const int bx = SpBuIdx(pos.x, u), bz = SpBuIdx(pos.z, u);

                int nx = 0, nz = 0;
                if (!SpOuterFace(m, bx, bz, nx, nz)) continue;

                const int t = (nz != 0 ? bx : bz);
                const bool slash = (t % 2 == 0);
                const Int3 right = { nz, 0, -nx };
                const Int3 lx = slash ? right : Int3{ -right.x, -right.y, -right.z };
                const Int3 up = { 0, 1, 0 };
                const uint8_t o = SpOrientXY(lx, up);
                if (o == 255) continue;

                const int x0 = nx > 0 ? pos.x + u : nx < 0 ? pos.x - 1 : pos.x;
                const int z0 = nz > 0 ? pos.z + u : nz < 0 ? pos.z - 1 : pos.z;
                const Int3 origin = placeInBox(PartType::Brace, o, { x0, pos.y, z0 });
                SpTryAdd(out, occ, m, Part{ PartType::Brace, origin, o, (uint8_t)trimM }, SpRole::Trim, true, u);
            }
        }
    }

    if (st.Relief("winbox") >= 0) {
        const int oakM = BuildMaterialForItem("oak_planks");
        if (oakM < 0) return;

        // (1) Occupancy from the parts after the braces step.
        SpOcc occ = rebuildOcc();

        // (2) Ground-floor windows in index order; keep every other one.
        std::vector<size_t> windows;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Pane2 || out.roles[i] != SpRole::Window) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            bool ground = true;
            for (const auto& c : fp)
                if (c.first.y >= st.storeyCells) {
                    ground = false;
                    break;
                }
            if (ground) windows.push_back(i);
        }

        // (3) A planter box cell for each kept window: the cell right outside the wall face (the pane fills the wall's
        // outer layer), at the sill height; the sill Board there is removed in (4).
        std::vector<std::pair<Int3, Int3>> boxes; // (box cell, the unit step d from the wall out to the box)
        const Int3 dirs[4] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        for (size_t wi = 0; wi < windows.size(); wi += 2) {
            const size_t i = windows[wi];
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            int yb = fp[0].first.y;
            for (const auto& c : fp) yb = std::min(yb, c.first.y);
            if (yb - 1 < 0) continue;

            for (const auto& c : fp) {
                if (c.first.y != yb) continue;
                for (const Int3& d : dirs) {
                    const int bx = SpBuIdx(c.first.x + 2 * d.x, u);
                    const int bz = SpBuIdx(c.first.z + 2 * d.z, u);
                    bool inside = false;
                    for (const SpRect& v : m.volumes)
                        if (SpCellIn(v, bx, bz)) {
                            inside = true;
                            break;
                        }
                    if (inside) continue;
                    bool inFp = false;
                    for (const auto& f : fp)
                        if (f.first.x == c.first.x + d.x && f.first.z == c.first.z + d.z) {
                            inFp = true;
                            break;
                        }
                    if (inFp) continue;
                    boxes.push_back({ { c.first.x + d.x, yb - 1, c.first.z + d.z }, d });
                    break;
                }
            }
        }

        // (4) Remove the sill board under every kept window before adding boxes.
        for (const auto& b : boxes) {
            const Int3 cell = b.first;
            for (size_t i = out.parts.size(); i-- > 0;) {
                if (out.parts[i].type != PartType::Board || out.roles[i] != SpRole::Trim) continue;
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                bool hit = false;
                for (const auto& c : fp)
                    if (c.first.x == cell.x && c.first.y == cell.y && c.first.z == cell.z) {
                        hit = true;
                        break;
                    }
                if (hit) {
                    out.parts.erase(out.parts.begin() + i);
                    out.roles.erase(out.roles.begin() + i);
                }
            }
        }
        occ = rebuildOcc();

        // (5) The planter boxes: a shallow oak slab with a lump of foliage (Corner parts, leaning on the wall,
        // mirrored in turn; vines, green plaster and now and then red flowers) on top.
        const int greenM = BuildMaterialForItem("green_plaster");
        const int vinesM = BuildMaterialForItem("vines");
        const int redM = BuildMaterialForItem("red_plaster");
        // The oak slab is upside-down (upper half of its cell) so it meets the foliage on the lower half of the cell above.
        const uint8_t oakO = SpOrientXY(Int3{ 1, 0, 0 }, Int3{ 0, -1, 0 });
        for (size_t k = 0; k < boxes.size(); ++k) {
            const Int3 b = boxes[k].first;
            if (oakO == 255) break;
            if (!SpTryAdd(out, occ, m, Part{ PartType::Slab, placeInBox(PartType::Slab, oakO, b), oakO, (uint8_t)oakM }, SpRole::Trim, true, u)) continue;
            const Int3 n = boxes[k].second; // the unit step out of the wall
            const Int3 up = Int3{ 0, 1, 0 };
            // Both put the Corner's high edge at the wall; they mirror each other along the wall. (Manual visual tuning, part 12:
            // the high edge goes to the side of the window's other box, so the two halves make one mound, a clipped bush,
            // not a V-shaped notch; one colour per mound: no red half, it read as a flag.)
            const Int3 t = Int3{ n.z, 0, -n.x };
            bool partnerPlus = false;
            for (const auto& ob : boxes)
                if (ob.first.x == b.x + t.x && ob.first.y == b.y && ob.first.z == b.z + t.z) partnerPlus = true;
            const uint8_t o = partnerPlus ? SpOrientXY(n, up) : SpOrientXY(t, up);
            (void)redM;
            int mat = ((k / 2) % 3 == 2) ? greenM : vinesM;
            if (mat < 0) mat = greenM;
            if (mat < 0 || o == 255) continue;
            const Int3 cell = Int3{ b.x, b.y + 1, b.z };
            SpTryAdd(out, occ, m, Part{ PartType::Corner, placeInBox(PartType::Corner, o, cell), o, (uint8_t)mat }, SpRole::Trim, true, u);
        }
    }

    if (st.Relief("balcony") >= 0 && ((uint32_t)out.parts.size() * 2654435761u >> 16) % 10 < (uint32_t)st.Relief("balcony")) {
        // (1) Rebuild occupancy and find candidate windows: Pane2, role Window, min y >= storeyCells.
        SpOcc occ = rebuildOcc();

        std::vector<size_t> candidates;
        int yb = -1;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Pane2 || out.roles[i] != SpRole::Window) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            int minY = fp[0].first.y;
            for (const auto& c : fp) minY = std::min(minY, c.first.y);
            if (minY >= st.storeyCells) {
                if (yb < 0 || minY > yb) {
                    yb = minY;
                    candidates.clear();
                    candidates.push_back(i);
                } else if (minY == yb) {
                    candidates.push_back(i);
                }
            }
        }
        if (candidates.empty()) return;

        // Take the first candidate in index order.
        const size_t wi = candidates[0];

        // (2) Find outward dir d and the 2 bottom cells c0, c1.
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[wi], fp);

        const Int3 dirs[4] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        std::vector<Int3> bottomCells;
        Int3 d = { 0, 0, 0 };

        for (const auto& c : fp) {
            if (c.first.y != yb) continue;
            bottomCells.push_back(c.first);
        }

        if (bottomCells.size() != 2) return;

        // Find outward direction: cell c+2d is in a bu inside no volume rect.
        bool found = false;
        for (const Int3& dir : dirs) {
            const int bx = SpBuIdx(bottomCells[0].x + 2 * dir.x, u);
            const int bz = SpBuIdx(bottomCells[0].z + 2 * dir.z, u);
            bool inside = false;
            for (const SpRect& v : m.volumes)
                if (SpCellIn(v, bx, bz)) {
                    inside = true;
                    break;
                }
            if (!inside) {
                d = dir;
                found = true;
                break;
            }
        }
        if (!found) return;

        const Int3 c0 = bottomCells[0];
        const Int3 c1 = bottomCells[1];

        // (3) Erase Board with role Trim whose footprint contains c0+d or c1+d at y = yb - 1 (the D3 sill).
        const Int3 sill0 = { c0.x + d.x, yb - 1, c0.z + d.z };
        const Int3 sill1 = { c1.x + d.x, yb - 1, c1.z + d.z };

        for (size_t i = out.parts.size(); i-- > 0;) {
            if (out.parts[i].type != PartType::Board || out.roles[i] != SpRole::Trim) continue;
            std::vector<std::pair<Int3, CellShape>> partFp;
            Plot::Footprint(out.parts[i], partFp);
            bool hit = false;
            for (const auto& c : partFp)
                if ((c.first.x == sill0.x && c.first.y == sill0.y && c.first.z == sill0.z) ||
                    (c.first.x == sill1.x && c.first.y == sill1.y && c.first.z == sill1.z)) {
                    hit = true;
                    break;
                }
            if (hit) {
                out.parts.erase(out.parts.begin() + i);
                out.roles.erase(out.roles.begin() + i);
            }
        }

        occ = rebuildOcc();

        // (4) Deck (c + d is the first cell outside: the pane fills the wall's outer layer, #3979): Slab2 with origin = {minx, yb - 1, minz} over the 4 deck cells.
        const Int3 deck0 = { c0.x + d.x, yb - 1, c0.z + d.z };
        const Int3 deck1 = { c1.x + d.x, yb - 1, c1.z + d.z };
        const Int3 deck2 = { c0.x + 2 * d.x, yb - 1, c0.z + 2 * d.z };
        const Int3 deck3 = { c1.x + 2 * d.x, yb - 1, c1.z + 2 * d.z };

        int minx = std::min({ deck0.x, deck1.x, deck2.x, deck3.x });
        int minz = std::min({ deck0.z, deck1.z, deck2.z, deck3.z });

        const int floorM = BuildMaterialForItem(st.palette.floor.c_str());
        if (floorM < 0) return;

        if (!SpTryAdd(out, occ, m, Part{ PartType::Slab2, { minx, yb - 1, minz }, 0, (uint8_t)floorM }, SpRole::Trim, true, u)) // role Trim: a Floor role is a storey floor to the validators and tests (manual edit)
            return;

        // (5) Rails: Board parts at y = yb.
        const int trimM = BuildMaterialForItem(st.palette.trim.c_str());

        // Far edge: cells c0+2d and c1+2d with v = -d.
        const Int3 far0 = { c0.x + 2 * d.x, yb, c0.z + 2 * d.z };
        const Int3 far1 = { c1.x + 2 * d.x, yb, c1.z + 2 * d.z };
        const int vFar = SpOrientX(Int3{ -d.x, -d.y, -d.z });
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vFar, far0), (uint8_t)vFar, (uint8_t)trimM }, SpRole::Trim, true, u);
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vFar, far1), (uint8_t)vFar, (uint8_t)trimM }, SpRole::Trim, true, u);

        // End rails: e = c1 - c0 (unit step).
        const Int3 e = { c1.x - c0.x, c1.y - c0.y, c1.z - c0.z };

        // First end: cells c0+d and c0+2d with v = e.
        const Int3 end0a = { c0.x + d.x, yb, c0.z + d.z };
        const Int3 end0b = { c0.x + 2 * d.x, yb, c0.z + 2 * d.z };
        const int vEnd0 = SpOrientX(e);
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vEnd0, end0a), (uint8_t)vEnd0, (uint8_t)trimM }, SpRole::Trim, true, u);
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vEnd0, end0b), (uint8_t)vEnd0, (uint8_t)trimM }, SpRole::Trim, true, u);

        // Second end: cells c1+d and c1+2d with v = -e.
        const Int3 end1a = { c1.x + d.x, yb, c1.z + d.z };
        const Int3 end1b = { c1.x + 2 * d.x, yb, c1.z + 2 * d.z };
        const int vEnd1 = SpOrientX(Int3{ -e.x, -e.y, -e.z });
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vEnd1, end1a), (uint8_t)vEnd1, (uint8_t)trimM }, SpRole::Trim, true, u);
        SpTryAdd(out, occ, m, Part{ PartType::Board, placeInBox(PartType::Board, (uint8_t)vEnd1, end1b), (uint8_t)vEnd1, (uint8_t)trimM }, SpRole::Trim, true, u);
    }
}

// (#3244 part 11) A slab, board, arch or post cut from a log shows its end-grain rings on the cut face: small trim
// shapes of oak_log become oak_planks. Blocks and Columns (posts, frame members) keep the log.
void StructPlan_LogTrimToPlanks(SpBuilt& out) {
    const int logM = BuildMaterialForItem("oak_log"), plankM = BuildMaterialForItem("oak_planks");
    if (logM < 0 || plankM < 0) return;
    for (Part& part : out.parts) {
        if (part.material != (uint8_t)logM) continue;
        switch (part.type) {
            case PartType::Slab: case PartType::Slab2: case PartType::Board: case PartType::Arch: case PartType::Post:
            case PartType::Panel: case PartType::Panel2: case PartType::Brace: case PartType::Slope: case PartType::Corner:
            case PartType::Stair: case PartType::WindowFrame:
                part.material = (uint8_t)plankM; break;
            default: break;
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructRelief, OrientXY) {
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (const Int3& lx : dirs)
        for (const Int3& ly : dirs) {
            if (lx == ly) continue; // the same dir: the columns must differ, checked below
            if (lx.x == -ly.x && lx.y == -ly.y && lx.z == -ly.z) continue; // antiparallel: no rotation sends x to -x with up on y
            const int o = SpOrientXY(lx, ly);
            ASSERT_NE(o, 255) << lx.x << " " << lx.y << " " << lx.z << " / " << ly.x << " " << ly.y << " " << ly.z;
            const int* m = Orientation(o);
            EXPECT_EQ(m[0], lx.x) << "x column of o " << o;
            EXPECT_EQ(m[3], lx.y) << "x column of o " << o;
            EXPECT_EQ(m[6], lx.z) << "x column of o " << o;
            EXPECT_EQ(m[1], ly.x) << "y column of o " << o;
            EXPECT_EQ(m[4], ly.y) << "y column of o " << o;
            EXPECT_EQ(m[7], ly.z) << "y column of o " << o;
        }
    for (const Int3& lx : dirs) EXPECT_EQ(SpOrientXY(lx, lx), 255) << lx.x << " " << lx.y << " " << lx.z;
}

TEST(StructRelief, TryAdd) {
    SpBuilt out;
    SpOcc occ;
    const Int3 wall = { 0, 0, 0 };
    out.parts.push_back(Part{ PartType::Block, wall, 0, 1 });
    out.roles.push_back(SpRole::Wall);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(out.parts[0], fp);
    for (const auto& c : fp) occ.cells.insert({ c.first.x, c.first.y, c.first.z });
    SpMass m;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    m.volumes.push_back({ 0, 0, 1, 1 }); // the whole 2 x 2 bu footprint, so anything under it is inside a volume

    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }, SpRole::Wall, false, 2));
    EXPECT_TRUE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 4, 0, 0 }, 0, 0 }, SpRole::Wall, true, 2));
    EXPECT_EQ(out.parts.size(), 2u);
    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 1, 0, 1 }, 0, 0 }, SpRole::Wall, true, 2));
    EXPECT_FALSE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 1, 0, 1 }, 0, 0 }, SpRole::Wall, true, 2));
    // The spec also wants the same Cube with outside=false to succeed, but (1, 0, 1) is a cell of the Block already in
    // out, so occ refuses it whatever `outside` is. A free cell inside the volume rect shows the same switch instead:
    // (3, 0, 0) is refused with outside=true (its bu (1, 0) is in the rect) and taken with outside=false.
    EXPECT_TRUE(SpTryAdd(out, occ, m, Part{ PartType::Cube, { 3, 0, 0 }, 0, 0 }, SpRole::Wall, false, 2));
}

TEST(StructRelief, SpBuIdxGridUnit) {
    EXPECT_EQ(SpBuIdx(0, 2), 0);
    EXPECT_EQ(SpBuIdx(1, 2), 0);
    EXPECT_EQ(SpBuIdx(2, 2), 1);
    EXPECT_EQ(SpBuIdx(-1, 2), -1);
    EXPECT_EQ(SpBuIdx(-3, 2), -2);
    EXPECT_EQ(SpBuIdx(3, 1), 3);
    EXPECT_EQ(SpBuIdx(-1, 1), -1);

    // Determinism: the same brief and seed build the same parts twice.
    bool sawParts = false;
    for (unsigned seed = 1; seed <= 5; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 1;

        SpBuilt first, second;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, first, issues));
        std::vector<SpIssue> issues2;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, second, issues2));

        if (!first.parts.empty()) sawParts = true;
        ASSERT_EQ(first.parts.size(), second.parts.size()) << "seed " << seed;
        for (size_t i = 0; i < first.parts.size(); ++i) {
            EXPECT_EQ((int)first.parts[i].type, (int)second.parts[i].type) << "seed " << seed << " part " << i;
            EXPECT_EQ(first.parts[i].origin.x, second.parts[i].origin.x) << "seed " << seed << " part " << i;
            EXPECT_EQ(first.parts[i].origin.y, second.parts[i].origin.y) << "seed " << seed << " part " << i;
            EXPECT_EQ(first.parts[i].origin.z, second.parts[i].origin.z) << "seed " << seed << " part " << i;
            EXPECT_EQ(first.parts[i].orient, second.parts[i].orient) << "seed " << seed << " part " << i;
            EXPECT_EQ(first.parts[i].material, second.parts[i].material) << "seed " << seed << " part " << i;
            EXPECT_EQ((int)first.roles[i], (int)second.roles[i]) << "seed " << seed << " part " << i;
        }
    }
    EXPECT_TRUE(sawParts);
}

TEST(StructRelief, OuterFace) {
    SpMass m;
    SpRect r;
    r.x = 0;
    r.y = 0;
    r.w = 4;
    r.h = 3;
    m.volumes.push_back(r);

    int nx = 9, nz = 9;
    EXPECT_TRUE(SpOuterFace(m, 0, 1, nx, nz));
    EXPECT_EQ(nx, -1);
    EXPECT_EQ(nz, 0);
    EXPECT_TRUE(SpOuterFace(m, 2, 2, nx, nz));
    EXPECT_EQ(nx, 0);
    EXPECT_EQ(nz, 1);
    EXPECT_FALSE(SpOuterFace(m, 1, 1, nx, nz)); // inner
    EXPECT_FALSE(SpOuterFace(m, 0, 0, nx, nz)); // corner
}

TEST(StructRelief, BracesOnPlaster) {
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief.push_back({ "braces", 1 });
    const int trimM = BuildMaterialForItem(st.palette.trim.c_str());

    int total = 0;
    for (unsigned seed = 0; seed < 10; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "tiny";
        brief.storeys = 1;

        std::string text = StructPlan_RuleWriteV2(brief, seed);
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err));

        SpMass m = StructPlan_Mass(p, seed);
        SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

        SpBuilt out;
        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
        StructPlan_ReliefV2(p, m, st, brief, out);

        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                seen.insert(cell);
            }
            if (out.parts[i].type == PartType::Brace) {
                ++total;
                EXPECT_EQ(out.parts[i].material, trimM) << "seed " << seed;
                EXPECT_EQ(out.roles[i], SpRole::Trim) << "seed " << seed;
            }
        }
    }
    EXPECT_GT(total, 10);
}

// The v2 shell and its relief for one rule-written medieval plan (#3979 tests).
static bool SpShellWithRelief(const BuildingStyle& st, const char* building, int storeys, unsigned seed, SpMass& m, SpBuilt& out) {
    SiteBrief brief;
    brief.building = building; brief.culture = "medieval"; brief.size = "small"; brief.storeys = storeys;
    StructPlan p;
    std::string err;
    if (!StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) return false;
    m = StructPlan_Mass(p, seed);
    const SpLayout L = StructPlan_LayoutV2(p, m, seed);
    std::vector<SpDoor> doors;
    std::vector<SpIssue> issues;
    StructPlan_DoorsV2(p, m, L, doors, issues);
    if (!StructPlan_BuildShellV2(p, m, L, doors, out)) return false;
    StructPlan_ReliefV2(p, m, st, brief, out);
    return true;
}

TEST(StructRelief, BalconyDeckTouchesTheWall) { // (#3979) a deck a cell off the facade hung in the air
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief = { { "balcony", 10 } };
    const int floorM = BuildMaterialForItem(st.palette.floor.c_str());
    int decks = 0, loose = 0;
    for (unsigned seed = 0; seed < 30; ++seed) {
        SpMass m;
        SpBuilt out;
        ASSERT_TRUE(SpShellWithRelief(st, "hall", 2, seed, m, out));
        std::set<std::array<int, 3>> wall; // cells of parts under a volume rect (the building itself)
        std::vector<std::pair<Int3, CellShape>> fp;
        for (const Part& part : out.parts) {
            Plot::Footprint(part, fp);
            for (const auto& c : fp)
                for (const SpRect& v : m.volumes)
                    if (SpCellIn(v, SpBuIdx(c.first.x, st.grid), SpBuIdx(c.first.z, st.grid))) { wall.insert({ c.first.x, c.first.y, c.first.z }); break; }
        }
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Slab2 || out.roles[i] != SpRole::Trim || out.parts[i].material != (uint8_t)floorM) continue;
            ++decks;
            Plot::Footprint(out.parts[i], fp);
            bool touches = false;
            for (const auto& c : fp) {
                const Int3 a = c.first;
                if (wall.count({ a.x + 1, a.y, a.z }) || wall.count({ a.x - 1, a.y, a.z }) || wall.count({ a.x, a.y, a.z + 1 }) || wall.count({ a.x, a.y, a.z - 1 })) touches = true;
            }
            if (!touches) ++loose;
        }
    }
    EXPECT_GT(decks, 0);
    EXPECT_EQ(loose, 0) << "of " << decks << " balcony decks";
}

TEST(StructRelief, BalconyRailsTouchDeckOrWall) { // (#3979) a rail with no deck below and no wall beside it hangs in the air
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief = { { "balcony", 10 } };
    const int floorM = BuildMaterialForItem(st.palette.floor.c_str());
    const int trimM = BuildMaterialForItem(st.palette.trim.c_str());
    int rails = 0, loose = 0;
    for (unsigned seed = 0; seed < 30; ++seed) {
        SpMass m;
        SpBuilt out;
        ASSERT_TRUE(SpShellWithRelief(st, "hall", 2, seed, m, out));
        std::set<std::array<int, 3>> deck, wall;
        std::vector<std::pair<Int3, CellShape>> fp;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                if (out.parts[i].type == PartType::Slab2 && out.roles[i] == SpRole::Trim && out.parts[i].material == (uint8_t)floorM)
                    deck.insert({ c.first.x, c.first.y, c.first.z });
                for (const SpRect& v : m.volumes)
                    if (SpCellIn(v, SpBuIdx(c.first.x, st.grid), SpBuIdx(c.first.z, st.grid))) { wall.insert({ c.first.x, c.first.y, c.first.z }); break; }
            }
        }
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Board || out.roles[i] != SpRole::Trim || out.parts[i].material != (uint8_t)trimM) continue;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                const Int3 a = c.first;
                if (a.y < st.storeyCells) continue;
                bool inside = false;
                for (const SpRect& v : m.volumes)
                    if (SpCellIn(v, SpBuIdx(a.x, st.grid), SpBuIdx(a.z, st.grid))) { inside = true; break; }
                if (inside) continue;
                ++rails;
                bool touches = deck.count({ a.x, a.y - 1, a.z })
                    || wall.count({ a.x + 1, a.y, a.z }) || wall.count({ a.x - 1, a.y, a.z })
                    || wall.count({ a.x, a.y, a.z + 1 }) || wall.count({ a.x, a.y, a.z - 1 });
                if (!touches) ++loose;
            }
        }
    }
    EXPECT_GT(rails, 0);
    EXPECT_EQ(loose, 0) << "of " << rails << " balcony rails";
}

TEST(StructRelief, MedievalSillsArePlain) { // (#3979) no window box (winbox) under a medieval window
    const BuildingStyle& st = *StructStyle_Get("medieval"); // the shipped style
    const int oakM = BuildMaterialForItem("oak_planks");
    int windows = 0, boxes = 0;
    for (unsigned seed = 0; seed < 30; ++seed) {
        SpMass m;
        SpBuilt out;
        ASSERT_TRUE(SpShellWithRelief(st, "cottage", 1, seed, m, out));
        std::set<std::array<int, 3>> slabs; // cells of the oak trim Slabs a window box stands on
        std::vector<std::pair<Int3, CellShape>> fp;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Slab || out.roles[i] != SpRole::Trim || out.parts[i].material != (uint8_t)oakM) continue;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) slabs.insert({ c.first.x, c.first.y, c.first.z });
        }
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Pane2 || out.roles[i] != SpRole::Window) continue;
            Plot::Footprint(out.parts[i], fp);
            int yb = fp[0].first.y, yt = yb;
            for (const auto& c : fp) { yb = std::min(yb, c.first.y); yt = std::max(yt, c.first.y); }
            if (yt >= st.storeyCells) continue; // window boxes are a ground-floor relief
            ++windows;
            for (const auto& c : fp) {
                const Int3 a = c.first;
                if (a.y != yb) continue;
                boxes += (int)(slabs.count({ a.x + 1, yb - 1, a.z }) + slabs.count({ a.x - 1, yb - 1, a.z })
                             + slabs.count({ a.x, yb - 1, a.z + 1 }) + slabs.count({ a.x, yb - 1, a.z - 1 }));
            }
        }
    }
    EXPECT_GT(windows, 0);
    EXPECT_EQ(boxes, 0) << "window box cells under " << windows << " windows";
}

TEST(StructRelief, WindowBoxes) {
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief.push_back({ "winbox", 1 });
    const int oakM = BuildMaterialForItem("oak_planks");
    const int greenM = BuildMaterialForItem("green_plaster");
    const int vinesM = BuildMaterialForItem("vines");
    const int redM = BuildMaterialForItem("red_plaster");
    auto isFoliage = [&](const SpBuilt& out, size_t i) {
        return out.parts[i].type == PartType::Corner && out.roles[i] == SpRole::Trim
            && (out.parts[i].material == (uint8_t)vinesM || out.parts[i].material == (uint8_t)greenM
                || out.parts[i].material == (uint8_t)redM);
    };

    int total = 0;
    int leaves = 0;
    int foliage = 0;
    int againstWall = 0;
    int flatLids = 0;
    for (unsigned seed = 0; seed < 10; ++seed) {
        SiteBrief brief;
        brief.building = "cottage";
        brief.culture = "medieval";
        brief.size = "tiny";
        brief.storeys = 1;

        std::string text = StructPlan_RuleWriteV2(brief, seed);
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err));

        SpMass m = StructPlan_Mass(p, seed);
        SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

        SpBuilt out;
        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
        StructPlan_ReliefV2(p, m, st, brief, out);

        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                seen.insert(cell);
            }
            if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) {
                if (out.parts[i].material == oakM) ++total;
            }
            if (isFoliage(out, i)) ++leaves;
            if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim && out.parts[i].material == (uint8_t)greenM) ++flatLids;
        }

        // Every lump of planter foliage must sit against a non-foliage part: the box touches the wall it hangs on.
        std::map<std::array<int, 3>, size_t> owner;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) owner[{ c.first.x, c.first.y, c.first.z }] = i;
        }
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (!isFoliage(out, i)) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                const Int3 f = c.first;
                ++foliage;
                const Int3 nbrs[4] = { { f.x + 1, f.y, f.z }, { f.x - 1, f.y, f.z }, { f.x, f.y, f.z + 1 }, { f.x, f.y, f.z - 1 } };
                for (const Int3& n : nbrs) {
                    auto it = owner.find({ n.x, n.y, n.z });
                    if (it == owner.end()) continue;
                    if (isFoliage(out, it->second)) continue; // a neighbouring lump of foliage is not the wall
                    ++againstWall;
                    break;
                }
            }
        }
    }
    EXPECT_GT(total, 3);
    EXPECT_GT(leaves, 3); // foliage on top of the planters (other oak slabs in the shell make total larger)
    EXPECT_GT(foliage, 0);
    EXPECT_EQ(againstWall, foliage) << "planter foliage floats off the wall";
    EXPECT_EQ(flatLids, 0) << "flat planter lid";
}

TEST(StructRelief, Balcony) {
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief.clear();
    st.relief.push_back({ "balcony", 10 });

    int total = 0;
    for (unsigned seed = 0; seed < 30; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;

        std::string text = StructPlan_RuleWriteV2(brief, seed);
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err));

        SpMass m = StructPlan_Mass(p, seed);
        SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

        SpBuilt out;
        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));

        // Count Slab2 Floor parts before the relief step.
        int before = 0;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type == PartType::Slab2 && out.roles[i] == SpRole::Trim) ++before;
        }

        StructPlan_ReliefV2(p, m, st, brief, out);

        // Count Slab2 Floor parts after the relief step.
        int after = 0;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type == PartType::Slab2 && out.roles[i] == SpRole::Trim) ++after;
        }

        total += (after - before);

        // Check no two parts share a footprint cell.
        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                seen.insert(cell);
            }
        }
    }
    EXPECT_GT(total, 5);
}
TEST(StructRelief, PlinthAndString) {
    // Case A: the plinth course under a native hall.
    {
        BuildingStyle st = *StructStyle_Get("native");
        st.relief.clear();
        st.relief.push_back({ "plinth", 3 });
        const int plM = BuildMaterialForItem(st.palette.plinth.c_str());

        int total = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "native";
            brief.size = "small";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
            StructPlan_ReliefV2(p, m, st, brief, out);

            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
                if (out.parts[i].type == PartType::Panel2 && out.roles[i] == SpRole::Plinth && out.parts[i].material == plM) {
                    ++total;
                    EXPECT_LT(out.parts[i].origin.y, 6) << "seed " << seed; // 3 m: the whole plinth band stays low
                }
            }
        }
        EXPECT_GT(total, 20);
    }

    // Case B: the string course on the first course of an upper storey of a steampunk hall.
    {
        BuildingStyle st = *StructStyle_Get("steampunk");
        st.relief.clear();
        st.relief.push_back({ "string", 1 });

        int total = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "steampunk";
            brief.size = "small";
            brief.storeys = 2;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
            StructPlan_ReliefV2(p, m, st, brief, out);

            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim && out.parts[i].origin.y % st.storeyCells == 0) {
                    ++total; // a string-course ledge on a storey line, not a mid-storey sill of the shell
                }
            }
        }
        EXPECT_GT(total, 10);
    }
}
TEST(StructRelief, CorniceAndCorbels) {
    // Case A: cornice on a steampunk hall small storeys 1
    {
        BuildingStyle st = *StructStyle_Get("steampunk");
        st.relief = { { "cornice", 1 } };

        int slabs = 0, panels = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "steampunk";
            brief.size = "small";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
            StructPlan_ReliefV2(p, m, st, brief, out);

            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++slabs;
                if (out.parts[i].type == PartType::Panel && out.roles[i] == SpRole::Trim) ++panels;
            }
        }
        EXPECT_GT(slabs, 20);
        EXPECT_GT(panels, 20);
    }

    // Case B: corbels on a medieval cottage tiny storeys 1
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "corbels", 1 } };

        int total = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "cottage";
            brief.culture = "medieval";
            brief.size = "tiny";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
            StructPlan_EavesV2(p, m, st, out);
            StructPlan_ReliefV2(p, m, st, brief, out);

            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++total;
            }
        }
        EXPECT_GT(total, 5);
    }
}

TEST(StructRelief, DoorCanopy) {
    // Case A: medieval cottage tiny storeys 1 — canopy adds Slab+Trim shelf parts and Post+Trim brackets
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "canopy", 1 } };
        st.overhang = 0.f;

        int added = 0;
        int posts = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "cottage";
            brief.culture = "medieval";
            brief.size = "tiny";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));

            // Count Slab+Trim before relief
            int before = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++before;

            const size_t nBefore = out.parts.size();
            StructPlan_ReliefV2(p, m, st, brief, out);

            // Count Slab+Trim after relief
            int after = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++after;

            added += (after - before);

            // Count Post+Trim added
            int seedPosts = 0;
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Post && out.roles[i] == SpRole::Trim) ++seedPosts;
            posts += seedPosts;

            // The hood shelf and brackets are planks: no log parts added
            int logParts = 0;
            const int logM = BuildMaterialForItem("oak_log");
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if ((out.parts[i].type == PartType::Slab || out.parts[i].type == PartType::Post)
                    && out.parts[i].material == logM) ++logParts;
            EXPECT_EQ(logParts, 0);

            // Assert no two parts share a cell
            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
            }
        }
        EXPECT_GT(added, 8);
        EXPECT_GT(posts, 4);
    }

    // Case B: steampunk hall small storeys 1 — canopy adds Slab+Trim shelf parts and Post+Trim brackets
    {
        BuildingStyle st = *StructStyle_Get("steampunk");
        st.relief = { { "canopy", 1 } };
        st.overhang = 0.f;

        int added = 0;
        int posts = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "steampunk";
            brief.size = "small";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));

            // Count Slab+Trim before relief
            int before = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++before;

            const size_t nBefore = out.parts.size();
            StructPlan_ReliefV2(p, m, st, brief, out);

            // Count Slab+Trim after relief
            int after = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++after;

            added += (after - before);

            // Count Post+Trim added
            int seedPosts = 0;
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Post && out.roles[i] == SpRole::Trim) ++seedPosts;
            posts += seedPosts;

            // Assert no two parts share a cell
            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
            }
        }
        EXPECT_GT(added, 8);
        EXPECT_GT(posts, 4);
    }

    // Case C: medieval cottage tiny storeys 1 — under eave, canopy adds plank door posts instead of hood
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "canopy", 1 } };

        int added = 0;
        int posts = 0;
        for (unsigned seed = 0; seed < 10; ++seed) {
            SiteBrief brief;
            brief.building = "cottage";
            brief.culture = "medieval";
            brief.size = "tiny";
            brief.storeys = 1;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));

            // Count Slab+Trim before relief
            int before = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++before;

            const size_t nBefore = out.parts.size();
            StructPlan_ReliefV2(p, m, st, brief, out);

            // Count Slab+Trim after relief
            int after = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++after;

            added += (after - before);

            // Count Post+Trim added
            int seedPosts = 0;
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Post && out.roles[i] == SpRole::Trim) ++seedPosts;
            posts += seedPosts;

            // No log parts added
            int logParts = 0;
            const int logM = BuildMaterialForItem("oak_log");
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if ((out.parts[i].type == PartType::Slab || out.parts[i].type == PartType::Post)
                    && out.parts[i].material == logM) ++logParts;
            EXPECT_EQ(logParts, 0);

            // Assert no two parts share a cell
            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
            }

            // Every added Post+Trim has origin.y <= 4 + 1
            for (size_t i = nBefore; i < out.parts.size(); ++i) {
                if (out.parts[i].type == PartType::Post && out.roles[i] == SpRole::Trim) {
                    EXPECT_LE(out.parts[i].origin.y, 5);
                }
            }
        }
        EXPECT_EQ(added, 0);
        EXPECT_GT(posts, 20);
    }

    // Case D: medieval cottage small storeys 2 — under eave, canopy adds plank door posts instead of hood
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "canopy", 1 } };

        int added = 0;
        int posts = 0;
        for (unsigned seed = 0; seed < 20; ++seed) {
            SiteBrief brief;
            brief.building = "cottage";
            brief.culture = "medieval";
            brief.size = "small";
            brief.storeys = 2;

            std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err));

            SpMass m = StructPlan_Mass(p, seed);
            SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

            SpBuilt out;
            ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));

            // Count Slab+Trim before relief
            int before = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++before;

            const size_t nBefore = out.parts.size();
            StructPlan_ReliefV2(p, m, st, brief, out);

            // Count Slab+Trim after relief
            int after = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++after;

            added += (after - before);

            // Count Post+Trim added
            int seedPosts = 0;
            for (size_t i = nBefore; i < out.parts.size(); ++i)
                if (out.parts[i].type == PartType::Post && out.roles[i] == SpRole::Trim) ++seedPosts;
            posts += seedPosts;

            // Assert no two parts share a cell
            std::set<std::array<int, 3>> seen;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp) {
                    std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                    EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                    seen.insert(cell);
                }
            }
        }
        EXPECT_GT(added + posts, 0);
    }
}

TEST(StructRelief, NoDoorTrimInGantry) {
    // A gantry runway Block (Trim at the lintel height, open air below) is not a door lintel: no canopy Post under it.
    BuildingStyle st = *StructStyle_Get("steampunk");
    st.relief = { { "canopy", 1 } };

    int gantrySeeds = 0;
    for (unsigned seed = 0; seed < 200; ++seed) {
        SiteBrief brief;
        brief.building = "depot";
        brief.culture = "steampunk";
        brief.size = "small";
        brief.storeys = 1;

        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;

        SpMass m = StructPlan_Mass(p, seed);
        const bool hasGantryVol = std::any_of(m.kinds.begin(), m.kinds.end(), [](const std::string& k) { return k == "gantry"; });
        if (!hasGantryVol) continue;
        ++gantrySeeds;

        SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

        SpBuilt out;
        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
        StructPlan_ReliefV2(p, m, st, brief, out);

        // Post+Trim parts whose cell bu lies inside a gantry volume: the colonnade under a runway.
        int postsInGantry = 0;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type != PartType::Post || out.roles[i] != SpRole::Trim) continue;
            const Int3 pos = out.parts[i].origin;
            const int bx = pos.x / 2, bz = pos.z / 2;
            for (size_t v = 0; v < m.volumes.size() && v < m.kinds.size(); ++v)
                if (m.kinds[v] == "gantry" && SpCellIn(m.volumes[v], bx, bz)) { ++postsInGantry; break; }
        }
        EXPECT_EQ(postsInGantry, 0) << "seed " << seed;
    }

    EXPECT_GT(gantrySeeds, 0);
}

TEST(StructRelief, Jetty) {
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief = { { "jetty", 1 } };

    int cladWith = 0, corbelsWith = 0;

    for (unsigned seed = 0; seed < 200; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;

        std::string text = StructPlan_RuleWriteV2(brief, seed);
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(text, p, err));

        SpMass m = StructPlan_Mass(p, seed);
        SpLayout L = StructPlan_LayoutV2(p, m, seed);
        std::vector<SpDoor> doors;
        std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_DoorsV2(p, m, L, doors, issues) >= 0);

        SpBuilt out;
        ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
        StructPlan_ReliefV2(p, m, st, brief, out);

        const bool hasJetty = std::find(p.features.begin(), p.features.end(), std::string("jetty")) != p.features.end();
        int clad = 0, corbels = 0;

        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "seed " << seed << " cell overlap";
                seen.insert(cell);
            }

            if (out.parts[i].type == PartType::Panel2 && out.roles[i] == SpRole::Wall) {
                ++clad;
                int minY = fp[0].first.y;
                for (const auto& c : fp) minY = std::min(minY, c.first.y);
                EXPECT_GE(minY, st.storeyCells) << "seed " << seed << " clad panel below storey line";
            }
            if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) {
                ++corbels;
            }
        }

        if (hasJetty) {
            cladWith += clad;
            corbelsWith += corbels;
        } else {
            EXPECT_EQ(clad, 0) << "seed " << seed << " clad without jetty feature";
        }
    }

    EXPECT_GT(cladWith, 0);
    EXPECT_GT(corbelsWith, 0);
}

TEST(StructRelief, LogTrimToPlanks) {
    const int logM = BuildMaterialForItem("oak_log"), plankM = BuildMaterialForItem("oak_planks");
    ASSERT_GE(logM, 0);
    ASSERT_GE(plankM, 0);

    SpBuilt out;
    // Pushed one by one: GCC 13's vector::operator=(initializer_list) trips -Werror=nonnull on a false path.
    out.parts.push_back(Part{ PartType::Slab, { 0, 0, 0 }, 0, (uint8_t)logM });
    out.parts.push_back(Part{ PartType::Arch, { 2, 0, 0 }, 0, (uint8_t)logM });
    out.parts.push_back(Part{ PartType::Board, { 4, 0, 0 }, 0, (uint8_t)logM });
    out.parts.push_back(Part{ PartType::Block, { 6, 0, 0 }, 0, (uint8_t)logM });
    out.roles.push_back(SpRole::Trim);
    out.roles.push_back(SpRole::Trim);
    out.roles.push_back(SpRole::Trim);
    out.roles.push_back(SpRole::Trim);

    StructPlan_LogTrimToPlanks(out);

    EXPECT_EQ(out.parts[0].material, (uint8_t)plankM);
    EXPECT_EQ(out.parts[1].material, (uint8_t)plankM);
    EXPECT_EQ(out.parts[2].material, (uint8_t)plankM);
    EXPECT_EQ(out.parts[3].material, (uint8_t)logM); // (#3244 part 11) the Block keeps its log: only cut shapes show plank end grain
}
TEST(StructRelief, GridOneJettyCorbelsBraces) {
    // (#3563) grid = 1: the jetty cladding, corbels and braces find the 1-cell Cube walls at u = 1. The three
    // hand-built sections share one 4 x 3 bu footprint ring; each runs on its own copy with its own relief only.

    // The 4 x 3 bu footprint as one volume (u = 1, so 4 x 3 cells): every relief cell sits outside it.
    SpMass m;
    m.volumes.push_back({ 0, 0, 4, 3 });

    // Jetty: cladding on the outer face of the wall at the storey line and above, a corbel slab under each one.
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "jetty", 1 } };
        st.grid = 1;

        StructPlan p;
        p.features.push_back("jetty");
        SiteBrief brief;
        SpBuilt out;
        // One 1-cell Cube wall on each outer bu of the 4 x 3 ring, material 0, y = 0 .. storeyCells + 2.
        for (int bx = 0; bx < 4; ++bx)
            for (int bz = 0; bz < 3; ++bz) {
                if (!(bx == 0 || bx == 3 || bz == 0 || bz == 2)) continue;
                for (int y = 0; y <= st.storeyCells + 2; ++y) {
                    out.parts.push_back(Part{ PartType::Cube, Int3{ bx, y, bz }, 0, 0 });
                    out.roles.push_back(SpRole::Wall);
                }
            }

        StructPlan_ReliefV2(p, m, st, brief, out);

        int panels = 0, slabs = 0;
        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "part " << i << " cell overlap";
                seen.insert(cell);
            }
            if (out.parts[i].type == PartType::Panel && out.roles[i] == SpRole::Wall) {
                ++panels;
                EXPECT_EQ(fp.size(), 1u) << "part " << i << ": a 1-cell Panel";
            }
            if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++slabs;
        }
        EXPECT_GT(panels, 0);
        EXPECT_GT(slabs, 0);
    }

    // Corbels: a bracket slab under each single-cell eave Slope outside the volume that touches a wall bu.
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "corbels", 1 } };
        st.grid = 1;

        StructPlan p;
        SiteBrief brief;
        SpBuilt out;
        // One 1-cell Cube wall on each outer bu, y = 0 .. 5.
        for (int bx = 0; bx < 4; ++bx)
            for (int bz = 0; bz < 3; ++bz) {
                if (!(bx == 0 || bx == 3 || bz == 0 || bz == 2)) continue;
                for (int y = 0; y <= 5; ++y) {
                    out.parts.push_back(Part{ PartType::Cube, Int3{ bx, y, bz }, 0, 0 });
                    out.roles.push_back(SpRole::Wall);
                }
            }
        // bu (4, 0) is outside the volume; its neighbour bu (3, 0) is a wall; the eave cell's z = 0 passes (t & 3).
        out.parts.push_back(Part{ PartType::Slope, Int3{ 4, 1, 0 }, 0, 0 });
        out.roles.push_back(SpRole::Roof);

        StructPlan_ReliefV2(p, m, st, brief, out);

        int slabs = 0;
        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "part " << i << " cell overlap";
                seen.insert(cell);
            }
            if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++slabs;
        }
        EXPECT_GT(slabs, 0);
    }

    // Braces: a diagonal trim Brace on the outer face of every wall Cube in the wall material.
    {
        BuildingStyle st = *StructStyle_Get("medieval");
        st.relief = { { "braces", 1 } };
        st.grid = 1;
        const int wallM = BuildMaterialForItem(st.palette.wall.c_str());
        ASSERT_GE(wallM, 0);

        StructPlan p;
        SiteBrief brief;
        SpBuilt out;
        // One 1-cell Cube wall on each outer bu, y = 0 .. 5, in the wall material.
        for (int bx = 0; bx < 4; ++bx)
            for (int bz = 0; bz < 3; ++bz) {
                if (!(bx == 0 || bx == 3 || bz == 0 || bz == 2)) continue;
                for (int y = 0; y <= 5; ++y) {
                    out.parts.push_back(Part{ PartType::Cube, Int3{ bx, y, bz }, 0, (uint8_t)wallM });
                    out.roles.push_back(SpRole::Wall);
                }
            }

        StructPlan_ReliefV2(p, m, st, brief, out);

        int braces = 0;
        std::set<std::array<int, 3>> seen;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(out.parts[i], fp);
            for (const auto& c : fp) {
                std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
                EXPECT_EQ(seen.count(cell), 0u) << "part " << i << " cell overlap";
                seen.insert(cell);
            }
            if (out.parts[i].type == PartType::Brace && out.roles[i] == SpRole::Trim) ++braces;
        }
        EXPECT_GT(braces, 0);
    }
}

TEST(StructRelief, CorniceGridOneCells) {
    // (#3563) grid = 1: the cornice band finds the 1-cell Cube walls and lays 1-cell trim on their outer face.
    BuildingStyle st = *StructStyle_Get("medieval");
    st.relief = { { "cornice", 1 } };
    st.grid = 1;
    st.construction = "mass";

    // The whole 4 x 3 bu footprint is one volume (u = 1, so 4 x 3 cells), so every trim cell sits outside it.
    SpMass m;
    m.volumes.push_back({ 0, 0, 4, 3 });

    // A 1-cell Cube wall ring, 4 x 3 cells, 6 cells high, one cell thick.
    StructPlan p;
    SiteBrief brief;
    SpBuilt out;
    for (int bx = 0; bx < 4; ++bx)
        for (int bz = 0; bz < 3; ++bz) {
            if (!(bx == 0 || bx == 3 || bz == 0 || bz == 2)) continue;
            for (int y = 0; y < 6; ++y) {
                out.parts.push_back(Part{ PartType::Cube, Int3{ bx, y, bz }, 0, 0 });
                out.roles.push_back(SpRole::Wall);
            }
        }
    for (size_t i = 0; i < out.parts.size(); ++i)
        EXPECT_EQ(out.parts[i].type, PartType::Cube) << "walls are 1-cell Cubes";

    StructPlan_ReliefV2(p, m, st, brief, out);

    int panels = 0, slabs = 0;
    std::set<std::array<int, 3>> seen;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        EXPECT_NE(out.parts[i].type, PartType::Block) << "part " << i;
        EXPECT_NE(out.parts[i].type, PartType::Slab2) << "part " << i;
        EXPECT_NE(out.parts[i].type, PartType::Panel2) << "part " << i;
        for (const auto& c : fp) {
            std::array<int, 3> cell = { c.first.x, c.first.y, c.first.z };
            EXPECT_EQ(seen.count(cell), 0u) << "part " << i << " cell overlap";
            seen.insert(cell);
        }
        if (out.parts[i].type == PartType::Panel && out.roles[i] == SpRole::Trim) {
            ++panels;
            EXPECT_EQ(fp.size(), 1u) << "part " << i << ": a 1-cell trim Panel";
        }
        if (out.parts[i].type == PartType::Slab && out.roles[i] == SpRole::Trim) ++slabs;
    }
    EXPECT_GT(panels, 0);
    EXPECT_GT(slabs, 0);
    EXPECT_EQ(panels, slabs);
}
#endif // RAYLIBGAME_UNIT_TESTS
