#pragma once
// (#2789) Conjured mana fields: a spell's timed field (spell phase 5b). ConjuredField_Conjure fills a sphere of air with
// ManaField (TerrainEdit fill, translucent ground: the ground it overlaps is untouched, #2581) and remembers when it is
// due; ConjuredField_Update unfills it then (TerrainEdit::unfill), and its shell dissolves (#2775). Server-authoritative: only
// the host or a single-player game conjures and runs the timers; the edits reach clients through the sink (the host
// sends them as its own terrain edits). Timers are not saved: a loaded save expires every field (world.cpp load).
#include <raylib.h>
#include <cstdint>
#include <functional>
#include <vector>

class Planetoid;
struct TerrainEdit;

// Called with every edit a field applies (its fill and its unfill), after it is applied here.
using ConjuredFieldSink = std::function<void(const Planetoid& body, const TerrainEdit& edit)>;
void ConjuredField_SetSink(ConjuredFieldSink sink);

// A field of `radius` (body-local metres) at `centre` (body-local), standing `seconds` from sim time `now`. Returns its
// id (0: refused, radius or seconds out of range, or the body has no NetId).
// `kind` is the conjured kind's mana-kind index (a Mana_Find id such as "earth"); -1 (the default) means no kind, and the
// shell keeps its default tint (#2868). The default argument keeps every existing caller compiling unchanged.
uint32_t ConjuredField_Conjure(Planetoid& body, Vector3 centre, float radius, double seconds, double now, int kind = -1);
// Expires the fields due at sim time `now`; returns how many went. A field whose body is gone is dropped.
int ConjuredField_Update(double now);
int ConjuredField_Count();                       // fields standing
double ConjuredField_ExpiresAt(uint32_t id);     // its sim time, -1 if no such field
int ConjuredField_Kind(uint32_t id);                 // the field's kind, -1 if no such field (#2868)
// (#2868) The conjured fields whose sphere overlaps the box [lo, hi] (body-local metres); `bodyId` is the Planetoid::id.
struct ConjuredFieldSphere { Vector3 centre; float radius; int kind; };
std::vector<ConjuredFieldSphere> ConjuredField_InBox(uint64_t bodyId, const Vector3& lo, const Vector3& hi);
// Index of the sphere whose surface is nearest to p (a shell vertex lies on its own field's surface); -1 for no spheres.
int ConjuredField_NearestSurface(const std::vector<ConjuredFieldSphere>& spheres, const Vector3& p);
// (#2868) Shell tint hook, registered by the game at startup; unset: default {150,175,255}.
using ConjuredFieldShellTint = Color (*)(int kind);
void ConjuredField_SetShellTint(ConjuredFieldShellTint fn);
Color ConjuredField_ShellTint(int kind); // {150,175,255,255} when none registered
void ConjuredField_Clear();                      // a world change: forget the timers (the world's own fields go with it)

constexpr float kConjuredFieldMaxRadius = 6.0f;      // m, a conjure's largest field (GUESS, the spell plan's 10 s field is ~2 m)
constexpr double kConjuredFieldMaxSeconds = 600.0;   // s
