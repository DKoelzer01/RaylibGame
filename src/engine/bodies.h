#ifndef BODIES_H
#define BODIES_H

// Star-system definitions: what bodies exist, read from resources/data/bodies.txt instead of
// being generated in code. One body (or one procedural ring of bodies) per line:
//
//   kind name key=value ...
//
// kinds    asteroid | planet | moon   one body
//          ring                       `count` procedural asteroids scattered around the origin
// keys     radius=R          body radius in metres (ring: base size of its members)
//          position=x,y,z    world position, or
//          orbit=parent,altitude,phaseDeg   placed `altitude` above the parent's surface, at
//                            `phaseDeg` around its equator (motion arrives in milestone 1 step 6)
//          spin=deg/s  |  day=seconds        rotation about the body's Y axis (day<0: retrograde)
//          gravity=auto | m/s^2              felt at the mean surface (asteroids: 0.72 R); auto: asteroids 3 + 0.03 R (max 9.81),
//                                            planets/moons 9.81 * R / 100 km
//          seed=N            terrain seed (default: drawn from the system seed)
//          ring only: count=N  size=lo,hi (radius multipliers)  extent=m  flatten=f  maxspin=deg/s
//          ring with orbit=parent,altitude,phase: members on circular orbits in a band `extent` m wide
//          and `thickness` m thick about the parent's equator, spread all the way round (phase unused)
//
// Bodies draw from the system seed in a fixed order (3 position values, the terrain seed, a
// size value for ring members, a spin value), whether or not a key overrides them, so a seed
// reproduces the same system as the original hard-coded generator.

#include <raylib.h>
#include <string>
#include <vector>

// Star (#1273, Plan 13 step 1): the light source; no terrain, appended last so saved kind numbers stay valid.
enum class BodyKind { Asteroid, Planet, Moon, Ring, Star };

struct BodyOreWeight { std::string id; int weight; };

struct BodyDef {
    BodyKind kind = BodyKind::Asteroid;
    std::string name;
    float radius = 50.0f;
    bool hasRadius = false;           // radius= was on the line (#1298: planets and moons without it take their world file's)
    bool hasGravity = false;          // gravity= was on the line (auto counts)
    bool hasPosition = false;
    Vector3 position = { 0, 0, 0 };
    std::string orbitParent;          // empty: use position
    float orbitAltitude = 0.0f, orbitPhaseDeg = 0.0f;
    float spinDegPerSec = 0.0f;       // set from spin= or day=
    bool spinFromDay = false;         // remember which key was used (for writing it back)
    float dayLength = 0.0f;
    float gravity = -1.0f;            // < 0: auto
    bool hasSeed = false;
    unsigned int seed = 0;
    // ring
    int count = 0;
    float sizeMin = 0.5f, sizeMax = 3.0f;
    float extent = 1500.0f, maxSpinDegPerSec = 3.0f;
    double flatten = 0.2;             // double: the y scatter reproduces the old generator exactly
    float thickness = 0.0f;           // orbiting ring: vertical spread (m) about the parent's equator
    // star
    float luminosity = 1.0f;          // light strength relative to Terra's sun (1 = today's)
    bool hasLuminosity = false;       // luminosity= was on the line
    // The star's apparent orbit (stage 1, before bodies move on real orbits around it): it circles the home planet at
    // `distance` m once per `year` s, so the sun direction turns through the seasons. 0 = a fixed sun.
    float distance = 0.0f, yearSeconds = 0.0f;
    std::vector<BodyOreWeight> ores; // #1279 profile; empty = none
};

struct SystemDef {
    std::vector<BodyDef> bodies;
};

const char* BodyKindName(BodyKind kind);
// Parses one definition line (no comment or blank handling). On failure returns false and sets error.
bool ParseBodyDef(const std::string& line, BodyDef& out, std::string& error);
std::string FormatBodyDef(const BodyDef& def);          // round-trips through ParseBodyDef
const std::vector<BodyOreWeight>* BodyOreProfile(const std::string& bodyName); // nullptr if none
// Logs errors with line numbers. A planet or moon line without radius= / gravity= takes them from its world file
// (resources/data/worlds/<name>.txt, worldprofile.h, #1298); the result is the same SystemDef (and the same
// FormatBodyDef lines for saves and joining players) as a line that gave them.
bool LoadSystemDef(const std::string& path, SystemDef& out);
// The system the hard-coded generator used to make, from its old settings (old saves, fallback).
SystemDef LegacySystemDef(int count, int size, float systemRadius, float maxSpin, Vector3 first);
float AutoSurfaceGravity(BodyKind kind, float radius);

#endif
