#include "conjurefield.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <utility>
#include <vector>

namespace {
struct Field {
    uint32_t id = 0;
    uint64_t body = 0;   // NetId: the body may go (a world change) while the field stands
    Vector3 centre{};
    float radius = 0.0f;
    double expiresAt = 0.0;
};
std::vector<Field> gFields;
uint32_t gNextId = 1;
ConjuredFieldSink gSink;

void Apply(Planetoid& body, const TerrainEdit& e) {
    ApplyTerrainEdit(body, e, EditCause::Conjure);
    if (gSink) gSink(body, e);
}
}

void ConjuredField_SetSink(ConjuredFieldSink sink) { gSink = std::move(sink); }

uint32_t ConjuredField_Conjure(Planetoid& body, Vector3 centre, float radius, double seconds, double now) {
    if (!(radius > 0.0f && radius <= kConjuredFieldMaxRadius) || !(seconds > 0.0 && seconds <= kConjuredFieldMaxSeconds) || body.netId == 0) return 0;
    TerrainEdit e{};
    e.fill = true; e.center = centre; e.radius = radius; e.paint = (int)VoxelMaterial::ManaField;
    Apply(body, e);
    const uint32_t id = gNextId++;
    gFields.push_back(Field{ id, body.netId, centre, radius, now + seconds });
    return id;
}

int ConjuredField_Update(double now) {
    int expired = 0;
    // In the order they were conjured: overlapping fields unfill in a fixed order on every machine (the host's edits).
    for (size_t i = 0; i < gFields.size();) {
        const Field f = gFields[i];
        if (f.expiresAt > now) { ++i; continue; }
        gFields.erase(gFields.begin() + (std::ptrdiff_t)i);
        Planetoid* body = Planetoid::findNet(f.body);
        if (!body) continue;
        // Unfill clears every translucent point in the sphere: an overlapping field still standing loses that part
        // early (rare: two casts at one spot; refilled below so it keeps its shape until its own expiry).
        TerrainEdit e{};
        e.unfill = true; e.center = f.centre; e.radius = f.radius;
        Apply(*body, e);
        for (const Field& o : gFields)
            if (o.body == f.body && Vector3Distance(o.centre, f.centre) < o.radius + f.radius + 1.0f) {
                TerrainEdit r{};
                r.fill = true; r.center = o.centre; r.radius = o.radius; r.paint = (int)VoxelMaterial::ManaField;
                Apply(*body, r);
            }
        ++expired;
    }
    return expired;
}

int ConjuredField_Count() { return (int)gFields.size(); }

double ConjuredField_ExpiresAt(uint32_t id) {
    for (const Field& f : gFields) if (f.id == id) return f.expiresAt;
    return -1.0;
}

void ConjuredField_Clear() { gFields.clear(); }
