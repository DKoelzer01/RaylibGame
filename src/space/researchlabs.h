#pragma once

// Research labs at work (#1193, #1030): every 0.5 s (single player and a host's own team for now; joined clients read the
// server's later), each lab is set to run the first node of its team's queue it can (its tier at most the lab's: LV 4,
// MV 5, HV 7), and the research units it made are taken out and added to that node; a node done leaves the queue with a
// toast. Labs on plots the factory doesn't simulate (far ones) wait for the summary sim's step (doc section 8).

class Scene;

#include <raylib.h>
#include <string>

int ResearchLabs_Update(Scene& world, double now, bool force = false); // units counted this call
int ResearchLabs_UnitsCounted();                                         // (tests) since the reset
void ResearchLabs_Reset();

// (#3666) Activity insight for the local player's team (a kill, a magic study); nothing on a joined client.
void ResearchInsight_Local(double units);
int ResearchLabs_OwnerTeam(const std::string& body, Vector3 local, int fallback); // the team whose claim covers the point (Claims_At), else `fallback` (unclaimed land: the host's own team)
