#pragma once

#include "town.h"
#include "townquests.h"

// The quest offers for one town site: a thin forwarding layer over TownQuests_Offers.
// The town identifier is derived from the biome alone (one town per biome), so host
// and clients derive the same offers from the same TownSite and tier.
std::vector<TownQuestOffer> TownBoard_Offers(const TownSite& site, int tier, bool escortAvailable);
