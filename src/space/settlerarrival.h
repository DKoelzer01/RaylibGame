#ifndef SETTLERARRIVAL_H
#define SETTLERARRIVAL_H
// Settler arrival rules (#3778 part 2): one found survivor per world, a storyteller timer, recruiting and leaving.
// Beds and needs decide whether a settler stays, not whether one comes (user, 2026-12-11), so the trigger is time.
// The base is a plot the player founded (Settler_BasePlot): most beds, then first founded. No bed is needed; without a
// player's plot nobody arrives. A storyteller arrival goes to the one best base of all bodies; a recruited survivor joins
// only the best base on their own body.
// Exception: a plot on a station or a rocket never counts, founded or not. Those bodies have no PlanetField, which
// SettlerSched_Update needs, so settlers there could not walk.
// The rules run on the host (or offline) only. A joined client mirrors the settlers (settlerbody.h), asks to recruit with
// gRecruitRequest, and hears the arrive and leave lines as chat and the recruit line as RecruitResult (#5576).
#include "dvec3.h"
#include <cstdint>
#include <functional>
#include <string>
class Planetoid;
class Scene;

constexpr float kSurvivorDistance = 150.0f;           // m from the spawn (GUESS)
constexpr int kArrivalRations = 3;                    // food each arrival brings (GUESS)
constexpr double kArrivalFirstSeconds = 1800.0;       // world time from the first base to the first arrival (GUESS)
constexpr double kArrivalMinGapSeconds = 3600.0, kArrivalMaxGapSeconds = 7200.0; // between arrivals (GUESS)
constexpr float kAskReach = 3.0f;                     // m from the eye to a survivor's chest to ask them to join
constexpr float kAskAim = 0.9f;                       // m the view ray may pass from that chest point (GUESS)

// The per-frame call: places the survivor (in world.objects[0]) once, runs the storyteller timer, ticks the settlements
// at 1 Hz with the accumulated dt and removes the settlers who left. Does nothing on a joined client.
void Arrival_HostTick(Scene& world, float dt);
// One storyteller arrival at `body`'s base (the hook #3080 will call). False on a client, without a base or at kSettlerCap.
bool Arrival_Storyteller(Scene& world, Planetoid& body);
// (#5576) The rule behind Arrival_Recruit, saying nothing: 0 when there is no such waiting survivor (or on a client), else
// kNetRecruitJoined or why not (netproto.h). `home` (may be null) and `askedAt` (body-local): where they were asked.
uint8_t Arrival_Ask(Scene& world, uint64_t netId, const Planetoid*& home, DVec3& askedAt);
void Arrival_Hear(uint8_t code, const Planetoid* home, DVec3 askedAt); // the subtitle for that code, from there
extern std::function<void(uint64_t)> gRecruitRequest; // (#5576) set on a joined client: Arrival_UseKey sends the ask to the host
// A waiting survivor joins: moved to the base on their body and registered. False on a client, for a settler who is not
// waiting, or when their body has no base (they keep waiting and a subtitle says why).
bool Arrival_Recruit(Scene& world, uint64_t netId);
// The waiting survivor within kAskReach of `eye` whom the view ray (unit `dir`) points at; 0 for none.
uint64_t Arrival_AimedSurvivor(Scene& world, DVec3 eye, Vector3 dir);
// The E key: asks the aimed survivor to join. True when one is aimed at (the press is theirs, joined or refused).
bool Arrival_UseKey(Scene& world, DVec3 eye, Vector3 dir);
// The per-frame prompt: set while a survivor is aimed at and `canUse` (E would reach them), else empty.
void Arrival_UpdatePrompt(Scene& world, DVec3 eye, Vector3 dir, bool canUse);
const std::string& Arrival_Prompt();
void Arrival_DrawPrompt(); // the HUD line, below the crosshair
void Arrival_Reset(); // drops the unticked time and the prompt (the saved state is SettlerArrival, reset by SettlerSched_Reset)

#endif // SETTLERARRIVAL_H
