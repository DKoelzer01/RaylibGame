#include "artsubmit.h"
#include "animals.h"
#include "artregistry.h"
#include "avatar.h"
#include "machinemodels.h"
#include "plots.h"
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
        const char* item = PartCostItem(t);
        v = item && *item && art::ArtModelFor(std::string("part:") + item) ? 1 : 0;
    }
    return v == 1;
}

void Submit(Scene& world, const std::vector<AvatarState>* players) {
    if (art::ArtModels_Poll(GetTime()) > 0) { // a model loaded or reloaded: plots re-mesh without (or with) its cells
        gPartArt.fill(-1);
        Machines_ArtChanged();
        for (const auto& obj : world.objects)
            if (Planetoid* b = dynamic_cast<Planetoid*>(obj.get()); b && b->plots)
                for (auto& p : b->plots->plots) p->remeshAll();
    }
    Machines_SubmitArt(world);
    Animals_SubmitArt(world); // (and the humanoid creatures through the avatar's model)
    if (players) Avatar_SubmitArt(world, *players);
}
} // namespace

void ArtGame_Install(Scene& world, const std::vector<AvatarState>* players) {
    gPartArt.fill(-1);
    gPartArtModel = PartHasArt;
    world.onSubmitModels = [&world, players] { Submit(world, players); };
}
