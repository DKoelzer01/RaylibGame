// terrain/edit-batch-hold (#6170 step 2): an edit batch's members are held until they can swap together, so a
// drawn member never mixes fresh ground with stale ground. With a tiny upload budget the backlog is real; a
// re-request must not delay the release, and a late member joins the next batch instead of swapping alone.
#include "scenario.h"
#include "gpucompute.h"
#include "terrainarena.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

namespace {
Vector3 gGround{};
std::vector<NodeKey> gMembers;
uint64_t gRev = 0, gBatchId = 0; // the Fluid batch's id; the player dig's own batch takes a new one
int gSamples = 0;
bool gSawMix = false, gSkip = false, gStarted = false;
int gPhase = 0; // phase of the current step (0: set up, 1: poll, 2: second half); reset when stepIndex changes
double gStartMs = 0.0, gFreshAt = -1.0; // ms since the dig; -1: not fresh yet

int gSeenStep = -1;
void Reset() {
    gGround = {}; gMembers.clear(); gRev = 0; gBatchId = 0; gSamples = 0;
    gSawMix = false; gPhase = 0; gSkip = false; gStarted = true; gSeenStep = -1;
    gStartMs = 0.0; gFreshAt = -1.0;
}
void EnsureStarted(ScenarioCtx& c) {
    if (!gStarted) Reset();
    if (c.stepIndex != gSeenStep) { gSeenStep = c.stepIndex; gPhase = 0; }
}

void Dig(ScenarioCtx& c, const Vector3& at, float r, EditCause cause) {
    ApplyTerrainEdit(*c.body, { at, r, -1.0f, true }, cause); // carve, -1.0f strength: the brush digs
}

// True once the world is idle with no batches held or staged, then one edit frame so the next dig starts clean.
bool Settled(ScenarioCtx& c) {
    if (!WorldIdle() || !World_EditBatches(c.body->id).empty() ||
        World_HeldBatchCount(c.body->id) != 0 || World_StagedNodeCount(c.body->id) != 0)
        return false;
    World_AdvanceEditFrame();
    return true;
}

void CaptureBatch(ScenarioCtx& c) {
    const auto batches = World_EditBatches(c.body->id);
    gMembers = batches.empty() ? std::vector<NodeKey>{} : batches.front().members;
    gRev = World_EditRevision(*c.body);
}

// One sample over the batch's members: fresh = built at gRev, stale = built before it.
void SampleMix(ScenarioCtx& c) {
    ++gSamples;
    bool fresh = false, stale = false;
    for (const NodeKey& k : gMembers) {
        auto it = c.body->nodes.find(k);
        if (it == c.body->nodes.end()) continue;
        if (it->second->builtEditRev == gRev) fresh = true;
        else if (it->second->builtEditRev < gRev) stale = true;
    }
    if (fresh && stale) gSawMix = true;
}

bool AllFresh(ScenarioCtx& c) {
    if (gMembers.empty()) return false;
    for (const NodeKey& k : gMembers) {
        auto it = c.body->nodes.find(k);
        if (it == c.body->nodes.end() || it->second->builtEditRev != gRev) return false;
    }
    return true;
}

// Shared first-step setup: wait for an idle world, then dig once and capture its batch.
bool SetupDig(ScenarioCtx& c, EditCause cause) {
    if (c.T < 1.0 || !WorldIdle()) return false;
    if (!TerrainArena_Available() || !Compute_Available()) {
        c.check("skip: terrain arena / compute available", true);
        gSkip = true;
        return true;
    }
    const Vector3 d = Vector3Normalize(c.spawnDirLocal());
    gGround = Vector3Scale(d, c.field->radius + c.field->elevation(d)); // m from the body centre
    World_AdvanceEditFrame();
    Dig(c, gGround, 1.5f, cause);
    CaptureBatch(c);
    return true;
}
} // namespace

SCENARIO("terrain/edit-batch-hold") {
    s.tags = { "world", "Sandbox" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.env = { { "RAYLIBGAME_UPLOAD_BUDGET_MS", "0.05" }, { "RAYLIBGAME_BATCH_HOLD", "1" } }; // 0.05 ms: uploads backlog, batches hold

    s.step("backlog: members never mix fresh and stale", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c);
        if (gPhase == 0) { // first call: set up, then sample
            if (!SetupDig(c, EditCause::Player)) return false;
            gPhase = 1;
            if (gSkip) return true;
            return false;
        }
        SampleMix(c);
        if (gSamples >= 20 && WorldIdle() && World_HeldBatchCount(c.body->id) == 0 &&
            World_StagedNodeCount(c.body->id) == 0) {
            c.check("members never mixed fresh and stale", !gSawMix);
            c.check("all members fresh at the end", AllFresh(c));
            return true;
        }
        return false;
    });

    s.step("re-request every frame does not delay release; next dig flushes", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c);
        if (gSkip) return true;
        if (gPhase == 0) {
            if (!Settled(c)) return false;
            Dig(c, gGround, 1.5f, EditCause::Fluid);
            CaptureBatch(c);
            gStartMs = World_ArrivalNowMs();
            gFreshAt = -1.0;
            gPhase = 1;
            return false;
        }
        if (gPhase == 2) { // second dig: poll until its batch flushes, then check all fresh
            if (World_HeldBatchCount(c.body->id) == 0 && World_StagedNodeCount(c.body->id) == 0 && WorldIdle()) {
                c.check("second dig all fresh", AllFresh(c));
                return true;
            }
            return false;
        }
        if (World_HeldBatchCount(c.body->id) == 1) RequestRemesh(*c.body, gGround, 1.5f);
        if (gFreshAt < 0.0 && AllFresh(c)) gFreshAt = World_ArrivalNowMs() - gStartMs; // ms
        if (World_HeldBatchCount(c.body->id) == 0 && World_StagedNodeCount(c.body->id) == 0 && WorldIdle()) {
            if (gFreshAt < 0.0) gFreshAt = 1e9; // never became fresh: must fail, not record the release time
            c.check("release within 2000.0 ms", gFreshAt <= 2000.0, std::to_string(gFreshAt));
            gPhase = 2; // second half: a fresh dig flushes the batch
            Dig(c, gGround, 1.5f, EditCause::Player);
            CaptureBatch(c);
            return false;
        }
        return false;
    });

    s.step("second dig while a batch is held: members never mix fresh and stale", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c);
        if (gSkip) return true;
        if (gPhase == 0) {
            if (!Settled(c)) return false;
            Dig(c, gGround, 1.5f, EditCause::Fluid);
            CaptureBatch(c);
            gStartMs = World_ArrivalNowMs();
            gSawMix = false;
            gPhase = 1;
            return false;
        }
        if (gPhase == 1 && World_ArrivalNowMs() - gStartMs >= 150.0) { // 150.0 ms: the batch is part-way through
            Dig(c, gGround, 1.5f, EditCause::Fluid);
            CaptureBatch(c);
            gPhase = 2; // sample only after the late member joins
            return false;
        }
        SampleMix(c);
        if (gPhase == 2 && World_HeldBatchCount(c.body->id) == 0 && World_StagedNodeCount(c.body->id) == 0 &&
            WorldIdle() && AllFresh(c)) {
            c.check("late member never mixed fresh and stale", !gSawMix);
            return true;
        }
        return false;
    });

    s.step("player dig flushes a held batch", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c);
        if (gSkip) return true;
        if (gPhase == 0) {
            if (!Settled(c)) return false;
            Dig(c, gGround, 1.5f, EditCause::Fluid);
            CaptureBatch(c);
            const auto batches = World_EditBatches(c.body->id); // the Fluid batch, by id
            gBatchId = batches.empty() ? 0 : batches.front().id;
            gPhase = 1;
            return false;
        }
        if (gPhase == 1) { // next frame: an all-staged batch may already have released in worldUpdate
            if (World_HeldBatchCount(c.body->id) != 1) {
                c.check("a batch was held before the player dig", false);
                return true;
            }
            Dig(c, gGround, 1.5f, EditCause::Player); // flush: releases the earlier-frame batch in this call
            bool flushed = true; // the player dig's own batch takes a new id, so the count stays 1
            for (const auto& b : World_EditBatches(c.body->id)) if (b.id == gBatchId) flushed = false;
            c.check("player dig ends the held batch in that frame", flushed);
            gPhase = 2;
            return false;
        }
        if (WorldIdle() && World_HeldBatchCount(c.body->id) == 0 && World_StagedNodeCount(c.body->id) == 0) {
            bool atLeastRev = !gMembers.empty();
            for (const NodeKey& k : gMembers) { // >= gRev: the player dig raised the revision
                auto it = c.body->nodes.find(k);
                if (it == c.body->nodes.end() || it->second->builtEditRev < gRev) atLeastRev = false;
            }
            c.check("fluid batch members at least as fresh as the fluid revision", atLeastRev);
            return true;
        }
        return false;
    });

    s.step("hold/release/flush order needs no GL", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c); // runs even when gSkip: the hold bookkeeping is CPU-only
        if (gPhase == 0) {
            if (gGround.x == 0.0f && gGround.y == 0.0f && gGround.z == 0.0f) { // no-GPU skip left no ground
                const Vector3 d = Vector3Normalize(c.spawnDirLocal());
                gGround = Vector3Scale(d, c.field->radius + c.field->elevation(d));
            }
            if (!Settled(c)) return false;
            Dig(c, gGround, 1.5f, EditCause::Fluid);
            c.check("one batch held immediately", World_HeldBatchCount(c.body->id) == 1);
            gPhase = 1;
            return false;
        }
        return WorldIdle() && World_HeldBatchCount(c.body->id) == 0 && World_StagedNodeCount(c.body->id) == 0;
    });
}

SCENARIO("terrain/edit-batch-hold-nohold") {
    s.tags = { "world", "Sandbox" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.env = { { "RAYLIBGAME_UPLOAD_BUDGET_MS", "0.05" }, { "RAYLIBGAME_BATCH_HOLD", "0" } };

    s.step("without hold, members mix fresh and stale", 120.0, [](ScenarioCtx& c) {
        EnsureStarted(c);
        if (gPhase == 0) {
            if (!SetupDig(c, EditCause::Player)) return false;
            gPhase = 1;
            if (gSkip) return true;
            return false;
        }
        SampleMix(c);
        if (gSamples >= 20 && WorldIdle()) {
            c.check("mix shown without hold", gSawMix == true);
            return true;
        }
        return false;
    });
}
