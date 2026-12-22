#ifndef WORLDPROFILE_H
#define WORLDPROFILE_H

// What a planet or moon is (Plan 13 step 2, #1274): one world file per body, resources/data/worlds/<body name>.txt,
// read where the game used to decide by the body's kind. bodies.txt keeps where a body is in the system (position or
// orbit, spin); the world file holds what it is (radius, gravity) and what it is like to be there (terrain style,
// foliage, air, sky, biomes, resources, creatures). Bodies without a file get their kind's default, which is today's
// planet (Terra) or moon (Luna), so a missing file changes nothing (but then radius= has to be on the bodies.txt line).
//
// Radius and gravity (#1298, the user 2026-11-21) live here too: a bodies.txt line without radius= / gravity= takes
// them from the world file when the system is loaded (LoadSystemDef), and the resolved values are saved and sent to
// joining players as before, so a save keeps the size it was made with.
//
// One `key value...` per line, '#' starts a comment, unknown keys are errors (logged with the line):
//   radius    m                     the body's radius (sea level for planets)
//   gravity   auto | m/s^2          at the mean surface (auto: bodies.h AutoSurfaceGravity)
//   terrain   earthlike | airless   PlanetField's style: earthlike = sea, rivers, erosion, caves, the 3D band, biomes;
//                                   airless = cratered regolith, no water, one cold biome
//   newworld  yes | no              the New World screen's choices (#504) shape this body (the home world)
//   erosion   yes | no              the Plan 7 erosion bake runs for it (earthlike terrain only)
//   foliage   yes | no              trees, bushes and grass (and the grass blockers under parts)
//   palette   planet | scene        the terrain's texture palette: the layer palette, or the scene's
//   air       none | top scale density   the air: its top (m above sea level), scale height (m), sea-level density (kg/m^3)
//   sky       none | shell haze clouds   an atmosphere drawn over the stars: its height, haze layer and cloud layer (m)
//   biomes    all | Name...         the biomes it has (voxel.h Biome names)
//   resources id...                 item ids it is a source of (declared; the destination steps hook them up)
//   hazards   word...               what it takes to go there (vacuum, heat, cold, radiation...; declared)
//   creatures all | none | id...    animal species (animals.txt ids) that spawn on it
//   about     text...               one line for the telescope and the help pages

#include "bodies.h"

#include <memory>
#include <string>
#include <vector>

struct WorldProfile {
    std::string name;                 // the body (and file) name
    std::string source;               // the file it came from, or "default:<kind>"
    bool hasRadius = false;           // radius and gravity (#1298): applied to the system definition by LoadSystemDef
    float radius = 0.0f;
    bool hasGravity = false;
    float gravity = -1.0f;            // < 0: auto
    bool airless = false;             // PlanetField's `moon` style
    bool newWorld = true;
    bool erosion = true;
    bool foliage = true;
    bool planetPalette = true;
    // Air (#1274: declared here; rocket.cpp drag and frames.cpp's frame line keep their own 35 km air top
    // until Plan 11 F5 moves them onto this, see #667; "in orbit" is kRocketOrbitAltitude, 40 km, rocket.h, #3693).
    bool hasAir = true;
    float airTop = 35000.0f, airScaleHeight = 4000.0f, airDensity = 1.2f;
    // Sky (Scene::Atmosphere): drawn when hasSky.
    bool hasSky = true;
    float skyHeight = 25000.0f, hazeHeight = 8000.0f, cloudHeight = 1500.0f;
    float hazeViewScale = 1.0f;  // (#3713) aerial-perspective view-distance scale, worlds/<name>.txt key `aerial`
    bool allBiomes = true;
    std::vector<std::string> biomes;  // when !allBiomes
    std::vector<std::string> resources, hazards;
    bool allCreatures = true;
    std::vector<std::string> creatures; // when !allCreatures (empty: none)
    std::string about;

    bool allowsCreature(const std::string& id) const;
};

// Today's values for a kind (planet: Terra, moon: Luna); asteroids and rings have no world profile.
WorldProfile WorldProfile_Default(BodyKind kind, const std::string& name);
// Applies one line (no comment handling) to `p`. On failure returns false and sets error.
bool WorldProfile_ParseLine(const std::string& line, WorldProfile& p, std::string& error);
// The kind's default with the file's lines applied; errors are logged with line numbers (the bad lines are skipped).
// Returns false when the file exists but has errors; `out` is still usable.
bool WorldProfile_LoadFile(const std::string& path, BodyKind kind, const std::string& name, WorldProfile& out);
// The profile for a body: resources/data/worlds/<name>.txt over its kind's default, read once and cached.
// nullptr for asteroids and rings.
std::shared_ptr<const WorldProfile> WorldProfile_For(const std::string& name, BodyKind kind);
void WorldProfile_ClearCache();       // the next WorldProfile_For reads the files again (debug UI "Reload bodies file")

#endif
