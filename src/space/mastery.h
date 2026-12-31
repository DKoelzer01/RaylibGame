#pragma once

// Spell mastery (#3808 step 3; docs/notes/decisions.md "Late magic" 1): each verb and aspect has a rank. Use fills the
// rank's bar and a shrine trial confirms the new rank; higher ranks cut strain and allow more rings. This is the pure
// model only: nothing calls it yet and nothing saves it (the player-record line and the hooks come later).
// Keys are "verb:<verb>" or "aspect:<aspect id>", e.g. "verb:shape", "aspect:fire".

#include <map>
#include <string>

struct MasteryState {
    std::map<std::string, double> xp;   // by key: progress in the current rank's bar (emptied on a confirm)
    std::map<std::string, int> rank;    // by key: the confirmed rank
};

constexpr int kMasteryMaxRank = 5;                  // GUESS: the step 3 spec's 0..5
// Uses that fill the bar toward rank 1..5 (index = the current rank).
constexpr double kMasteryBar[kMasteryMaxRank] = { 100.0, 200.0, 400.0, 800.0, 1600.0 }; // GUESS: doubles each rank
constexpr float kMasteryStrainCutPerRank = 0.08f;   // GUESS: 40% less strain at rank 5
constexpr int kMasteryRingRankA = 3;                // GUESS: one ring over the tier's cap from this rank
constexpr int kMasteryRingRankB = 5;                // GUESS: a second ring from this rank

int Mastery_Rank(const MasteryState& s, const std::string& key);        // 0..5
double Mastery_Progress(const MasteryState& s, const std::string& key); // 0..1 of the bar; 1 at the top rank
// A full bar holds until the trial: use beyond it is lost (GUESS: no banking toward the next rank).
void Mastery_AddUse(MasteryState& s, const std::string& key, double amount);
bool Mastery_CanConfirm(const MasteryState& s, const std::string& key); // bar full, rank not yet confirmed
bool Mastery_Confirm(MasteryState& s, const std::string& key);          // the shrine trial was passed
float Mastery_StrainScale(const MasteryState& s, const std::string& key); // multiplies kCastStrainPerUnit: 1 .. 0.6
int Mastery_RingLimit(const MasteryState& s, const std::string& key, int tierCap); // tierCap (#3793) plus mastery's extra
