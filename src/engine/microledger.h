#ifndef MICROLEDGER_H
#define MICROLEDGER_H

#include <cstdint>
#include <string>

// (#3405) Micro: one item is 4096 bits (a cell of 1/16 m splits into 16 bits per axis, 4096 per item). The inventory counts
// in hundredths ("centi", 1 centi = 40.96 bits), so a charge or refund never divides evenly: rounding must never delete a
// player's resources, and the exact remainder is kept as credit. Ledger units: 1 bit = 100 units, 1 centi = 4096 units,
// 1 item = 409600 units. Invariant per material: sum(centi charged) - sum(centi refunded) times 4096 minus the material's
// credit == 100 * bits held of that material.
constexpr int kMicroLedgerMaterials = 256; // NetMicro::material is a uint8_t
struct MicroLedger { int64_t credit[kMicroLedgerMaterials] = {}; }; // prepaid units per build material index, each 0..4095 after Charge/Refund, more only after PutBack
// A player adds `bits` bits of `material`: the centi to take from the inventory (0 when that material's credit covers it).
int MicroLedger_Charge(MicroLedger& l, uint8_t material, int64_t bits);
// A player removes `bits` bits of `material`: the centi to give back; the sub-centi remainder stays in l.credit[material].
int MicroLedger_Refund(MicroLedger& l, uint8_t material, int64_t bits);
// Centi a refund could not put into the inventory go back as credit (above 4095 then): the next Charge of that material spends them first, the next Refund pays them out again.
void MicroLedger_PutBack(MicroLedger& l, uint8_t material, int centi);
// The save lines of a player's credit: "micro_credit <material> <credit>\n" per material with credit != 0 (ascending), or "" when all are 0.
std::string MicroLedger_SaveText(const MicroLedger& l);
// Reads a line written by MicroLedger_SaveText ("micro_credit <material> <credit>", with or without the trailing newline): sets l.credit[material], clamped to 0..4096000000 (a put-back credit can be larger than 4095); a one-number line ("micro_credit <n>", the old single-pool form) is accepted with l untouched; false (l untouched) otherwise.
bool MicroLedger_LoadLine(MicroLedger& l, const char* line);

#endif // MICROLEDGER_H
