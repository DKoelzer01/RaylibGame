#ifndef ELITESHIELD_H
#define ELITESHIELD_H

// (#3355 PR B) The Shielded elite's barrier, as pure functions: its size (shield_hp as a share of the creature's max
// health), what it has left at a time (what is left + regen_rate x max health x the seconds since the last hit past
// regen_delay s, capped at the size) and how much of a hit it takes (all of it until it runs out). The numbers are the
// shielded row of elites.txt (shield_hp, regen_delay s, regen_rate); any other elite id - 0 included - has no barrier,
// so every function here is then the identity.

// The barrier's size: shield_hp x maxHealth for a shielded creature, 0 for any other id.
float EliteShield_Max(int id, float maxHealth);

// What is left at `now`. shieldHp < 0 means never set: the full Max. Otherwise the left-over plus the regen since the
// last hit's delay ran out, capped at Max. Any other id: 0.
float EliteShield_Now(int id, float maxHealth, float shieldHp, double hitAt, double now);

// How much of `amount` gets through the barrier at `now`: the barrier takes as much of it as it has left, `shieldHp`
// keeps the rest and `hitAt` becomes now (the regen's delay restarts, and only when a hit lands). Any other id: the
// whole `amount`, nothing touched. The shield is not saved: a load starts at shieldHp = -1, that is full.
float EliteShield_Absorb(int id, float maxHealth, float& shieldHp, double& hitAt, double now, float amount);

#endif
