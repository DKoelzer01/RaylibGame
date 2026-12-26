#ifndef GAMESAVE_H
#define GAMESAVE_H

#include <functional>
#include "dvec3.h"
#include "frames.h"

#include <string>
// (#6067) Whether the save file has new (S0) water.
bool GameSave_UsesNewWater(const std::string& save);
// (#6067) Sets a save that is not loaded back to the old water: first a full backup (regions too), then its "water_s0 1"
// line goes. Water is not handed back. The backup's folder; "" if it has no such line or anything failed (save unchanged).
std::string GameSave_SetOldWater(const std::string& save);
// (#6380) Multiplayer has the old water only: run on a save before it is hosted. A save with the new water is switched
// (GameSave_SetOldWater, `backup` the folder); true: go on and host. False: `why` says why not, nothing was changed.
bool GameSave_ReadyToHost(const std::string& save, std::string& backup, std::string& why);
// Registers save/load hooks for gameplay state with the world save file: the world's own state in the save, the player's in
// their record beside it (#346, playerrecord.h).
void GameSave_Register();
// Whether the last load found this game's player (their record, or a format 12 save's player lines).
bool GameSave_PlayerLoaded();
double GameSave_PlayTime();   // (#827) seconds this player has played in this world (their record's, plus this session)
// (#901) The local player's place from the world just loaded, in its body's frame (the body by NetId), once: the loading
// screen holds the player there exactly (a frame later the planet has turned ~1.5 m).
// (Plan 11 F7a, #2074) framePos: the saved frame state too (frame.body 0: the record had none), for the hold to restore.
bool GameSave_TakeLoadedFrame(unsigned long long& bodyNetId, DVec3& local, FramePos* framePos = nullptr);
// Called by a load that found no player of ours (a world from a dedicated server, say): put a new player at the world's
// start with the starting kit. The world's own state (quests, difficulty) is the save's.
void GameSave_SetNewPlayerHook(std::function<void()> hook);
// (#2157) Called at the end of a load in a game with no player of its own (a dedicated server): its unused player object
// still centres streaming, cave gas and the render origin, so it goes to the world's start (no kit), with the bodies
// already in their saved rotation.
void GameSave_SetServerSpawnHook(std::function<void()> hook);
class Scene;
bool GameSave_TestSplit(Scene& world); // --test-save-split (#346)

// A player's record on a server (#346 step 2): read into and written from a remote player's state (position in their
// body's frame, inventory, survival); the lines a server doesn't hold (hotbar, map pins, suit, ...) ride along as text.
#include <string>
#include <vector>
struct Player; class Inventory; struct SurvivalState;
struct PlayerRecordMeta { std::string uuid, name; double firstSeen = 0.0, playTime = 0.0; std::string kept; };
struct SkillState; struct MagicPlayerState; struct PotionState;
bool PlayerRecord_Read(const std::string& path, Player& p, Inventory& inv, SurvivalState& sv, PlayerRecordMeta& meta, SkillState* skills = nullptr, MagicPlayerState* magic = nullptr, PotionState* potions = nullptr);
bool PlayerRecord_Write(const std::string& path, Player& p, Inventory& inv, SurvivalState& sv, PlayerRecordMeta& meta, double sessionSeconds, SkillState* skills = nullptr, MagicPlayerState* magic = nullptr, PotionState* potions = nullptr); // skills (#920), magic and potions (#2400): a remote player's
std::vector<PlayerRecordMeta> PlayerRecord_List(); // the uuid and name of every record beside the save (a server's name claims)

#endif
