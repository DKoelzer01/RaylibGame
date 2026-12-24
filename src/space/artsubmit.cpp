#include "artsubmit.h"
#include "animals.h"
#include "artregistry.h"
#include "avatar.h"
#include "machinemodels.h"
#include "plots.h"
#include "projectiles.h"
#include "scene.h"
#include "world.h"
#include "worldtypes.h"
#include <raylib.h>
#include <array>
#include <string>

namespace {
// Per part type: -1 not asked since the last swap, 0 no model, 1 a model draws it. buildSection asks once per cell, so
// the answer is cached; a model that loads later swaps in at a poll, which clears the cache and re-meshes the plots.
std::array<signed char, (size_t)PartType::Count> gPartArt;

bool PartHasArt(PartType t) {
    if (t >= PartType::Count) return false;
    signed char& v = gPartArt[(size_t)t];
    if (v < 0) {
        const std::string id = Machines_PartArtId(t);
        v = !id.empty() && art::ArtModelFor(id) ? 1 : 0;
    }
    return v == 1;
}

// (#2465) Per part type and material (a part's item is a function of the two): the same cache for the per-part hook.
std::array<std::array<signed char, 256>, (size_t)PartType::Count> gPartItemArt;

bool PartHasArtOf(const Part& p) {
    if (p.type >= PartType::Count) return false;
    signed char& v = gPartItemArt[(size_t)p.type][p.material];
    if (v < 0) v = Machines_PartHasArt(p) ? 1 : 0;
    return v == 1;
}

void Submit(Scene& world, const std::vector<AvatarState>* players) {
    if (art::ArtModels_Poll(GetTime()) > 0) { // a model loaded or reloaded: plots re-mesh without (or with) its cells
        const auto baked = gPartItemArt; // (#5690) the answers the built sections were meshed with
        gPartArt.fill(-1);
        for (auto& row : gPartItemArt) row.fill(-1);
        Machines_ArtChanged();
        // (#5690) Only sections whose parts' answer changed: a model that draws no plot part (an animal, an avatar, a
        // re-export) re-meshed every plot. Every present part is asked, so `baked` holds its answer at the next swap too.
        const auto changed = [&baked](const Part& p) {
            if (p.type >= PartType::Count) return false;
            const bool now = PartHasArtOf(p);
            const signed char was = baked[(size_t)p.type][p.material];
            return was >= 0 && now != (was == 1);
        };
        for (const auto& obj : world.objects)
            if (Planetoid* b = dynamic_cast<Planetoid*>(obj.get()); b && b->plots)
                for (auto& p : b->plots->plots) p->remeshWhere(changed);
    }
    Machines_SubmitArt(world);
    Animals_SubmitArt(world); // (and the humanoid creatures through the avatar's model)
    if (players) Avatar_SubmitArt(world, *players);
    Projectiles_SubmitArt(world); // (#2620) arrows in flight
}
} // namespace

void ArtGame_Install(Scene& world, const std::vector<AvatarState>* players) {
    gPartArt.fill(-1);
    gPartArtModel = PartHasArt;
    for (auto& row : gPartItemArt) row.fill(-1);
    gPartArtModelOf = PartHasArtOf;
    world.onSubmitModels = [&world, players] { Submit(world, players); };
}
