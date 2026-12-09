#pragma once
// Ranged launchers as data (#3291): one key=value row per launcher in resources/data/ranged_weapons.txt. projectiles.txt stays the ammo table (shot kinds); a launcher names the kind(s) it fires.
#include "damage.h"
#include <string>
#include <utility>
#include <vector>

enum class LauncherClass { Thrown, Sling, Bow, Crossbow, Firearm, Energy, Turret, Cast };
enum class ReloadKind { Single, Mag, PerRound };
enum class ParryRule { Yes, No, Deflect };

struct Launcher {
    std::string id;                    // id=
    LauncherClass cls = LauncherClass::Thrown; // class=thrown|sling|bow|crossbow|firearm|energy|turret|cast
    int tier = 0;                      // tier=
    std::string item;                  // item= the held item that fires it ("" : a creature's)
    std::vector<std::string> ammo;     // ammo=a,b,c carried items in priority order; "self": the held item itself is shot
    std::string kind, dryKind;         // kind= the projectiles.txt id fired ("" : the first carried ammo's item id); dry= kind with no ammo carried
    float draw = 0.0f;                 // draw= s to a full draw (0: none)
    float drawMin = 1.0f;              // drawmin= damage share of a quick shot (0 draw); 1: no scaling
    float speedMin = 0.0f, speedFull = 0.0f; // speed=min..full or one number (both); 0: the kind row's speed
    float holdMax = 0.0f;              // holdmax= s before an aim wobble
    float spreadStill = 0.0f, spreadMoving = 0.0f; // spread=still..moving (deg) or one number
    float bloomShot = 0.0f, bloomRecover = 0.0f;   // bloom=perShot..recovery
    int mag = 0;                       // mag= rounds (0: none)
    float reload = 0.0f;               // reload= s
    ReloadKind reloadKind = ReloadKind::Single; // reloadkind=single|mag|perround
    float rate = 0.6f;                 // rate= min s between shots (a creature: its cooldown)
    int pellets = 1;                   // pellets=
    float heat = 0.0f, cool = 0.0f, overheat = 0.0f; // heat= per shot, cool= per s, overheat= lockout s
    float power = 0.0f;                // power= per shot
    float stamina = 8.0f;              // stamina= per shot
    float damage = 1.0f;               // damage= scale on the shot's damage
    bool hasType = false; DamageType type = DamageType::Blunt; // type= override
    int pierce = 0;                    // pierce=
    float armourPen = 0.0f;            // armourpen= 0..1 share of flat armour ignored
    ParryRule parry = ParryRule::Yes;  // parry=yes|no|deflect
    float block = 1.0f;                // block= shield share multiplier
    float noise = 0.0f, noiseReload = 0.0f, flash = 0.0f; // noise=, noisereload=, flash=
    std::vector<std::pair<std::string, std::string>> tells; // tell=draw:id,aim:id,reload:id
    std::string recover;               // recover= (empty: the ammo's)
    float traverse = 0.0f, elevMin = 0.0f, elevMax = 0.0f, sensor = 0.0f; // turret mount: traverse= deg/s, elev=min..max, sensor= m
    float zoom = 1.0f;                 // zoom= view scale while drawn (bow 0.7)
    bool aimRmb = false;               // aimrmb=yes: RMB aims it even with a shield in the off hand
    std::string noAmmo;                // noammo= toast text ('_' = space)
    float shotDamage = 0.0f;           // shotdamage= absolute damage (a creature's shot)
    float rangeMin = 0.0f, rangeMax = 0.0f, windUp = 0.0f; // range=min..max m, windup= s (a creature's)
};

bool Launcher_Parse(const std::string& line, Launcher& out, std::string* error); // one row; false + error on an unknown key, a bad value or no id
const std::vector<Launcher>& Launchers();           // resources/data/ranged_weapons.txt, loaded once; bad rows are logged and skipped
const Launcher* Launcher_Find(const std::string& id);
const Launcher* Launcher_ForItem(const std::string& item);       // the launcher a held item fires (nullptr: not one)
float Launcher_Speed(const Launcher& l, float rowSpeed, float draw01); // speedMin..speedFull by draw; rowSpeed when speedFull is 0
float Launcher_DamageShare(const Launcher& l, float draw01);   // drawMin + (1 - drawMin) * draw01; 1 when draw is 0
