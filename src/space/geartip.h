#ifndef GEARTIP_H
#define GEARTIP_H

// (#3351) The compare lines of the gear tooltip: how one copy of an item would change the stats of the piece it is compared
// with. Only the rows that pass their threshold come back, so a like-for-like compare is empty.

#include <string>
#include <vector>
#include "gear.h"

// `id`/`data` is the copy being looked at, `otherId`/`otherData` the piece it is compared with (worn armour or held weapon).
// Empty when there is nothing to compare: no other piece, another class, or two pieces of different kinds.
std::vector<GearLine> GearTip_Lines(const std::string& id, const std::string& data, const std::string& otherId, const std::string& otherData);

#endif // GEARTIP_H
