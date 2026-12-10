#ifndef MICROLEDGER_H
#define MICROLEDGER_H

#include <cstdint>
#include <string>

// (#3405) Micro: one item is 4096 bits (a cell of 1/16 m splits into 16 bits per axis, 4096 per item). The inventory counts
// in hundredths ("centi", 1 centi = 40.96 bits), so a charge or refund never divides evenly: rounding must never delete a
// player's resources, and the exact remainder is kept as credit. Ledger units: 1 bit = 100 units, 1 centi = 4096 units,
// 1 item = 409600 units. Invariant: sum(centi charged) - sum(centi refunded) times 4096 minus credit == 100 * bits held.
struct MicroLedger { int64_t credit = 0; }; // prepaid units, kept 0..4095 after each call

// A player adds `bits` bits: the centi to take from the inventory (0 when the credit covers it).
int MicroLedger_Charge(MicroLedger& l, int64_t bits);
// A player removes `bits` bits: the centi to give back; the sub-centi remainder stays in l.credit.
int MicroLedger_Refund(MicroLedger& l, int64_t bits);
// The save line of a player's credit: "micro_credit <n>\n", or "" when the credit is 0.
std::string MicroLedger_SaveText(const MicroLedger& l);
// Reads a line written by MicroLedger_SaveText ("micro_credit <n>", with or without the trailing newline): sets l.credit, clamped to 0..4095; false (l untouched) when the line is not that form.
bool MicroLedger_LoadLine(MicroLedger& l, const char* line);

#endif // MICROLEDGER_H
