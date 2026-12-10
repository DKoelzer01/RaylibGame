// Art model registry (#2454): resources/data/models.txt maps a game object to an optional .glb. An object with no
// entry, a missing file, an LFS pointer or a failed load draws its code-built model, so an asset changes nothing until
// it lands (user ruling 2026-11-29, #2450). Files load on the job system; results appear on the main thread in
// ArtModels_Poll, which also hot-reloads a re-exported file (and models.txt itself) within about half a second.
// A reload that fails keeps the model already shown: a half-written export never drops back to the code model.
#pragma once
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "artmodel.h"

class JobSystem;

namespace art {

// One models.txt entry:
//   model <object id> <file under assets/models/> [scale <s>] [yaw <degrees>] [offset <x> <y> <z>]
//   clip <game state> <clip name>      (for the model line above; a state with no line plays the clip of its own name)
// Object ids are "<kind>:<name>": creature:woolback, part:anvil, item:pickaxe, avatar:player.
struct ModelEntry {
    std::string id;
    std::string file;              // relative to the models root
    float scale = 1.0f;            // metres per model unit, on top of the export's own metres
    float yawDeg = 0.0f;           // about +Y, after scale
    Vector3 offset{0, 0, 0};       // metres, after yaw: puts the model's origin where the code model's is
    std::vector<std::pair<std::string, std::string>> clips; // game state -> clip name
    // Model space -> the object's frame (the code model's): scale, then yaw, then offset.
    Matrix placement() const;
};

// One models.txt attach line (#2558): an adapter drawn where an attached part touches a host, instead of a stub baked
// into the host's model (the tuyere where a bellows meets a furnace):
//   attach <attached id> <host id> <adapter id> <x> <y> <z>
// x y z: the joint (the bellows' nozzle tip) in the attached part's frame: metres from its footprint's floor centre,
// y up, z toward its front, x along its own +x. The adapter's origin goes on the shared face in line with that point;
// its +z points out of the host toward the attached part.
struct AttachRule {
    std::string attached, host, adapter;
    Vector3 anchor{0, 0, 0};
};

// Parses models.txt text into out (replacing it). False and *err (with the line number) on the first bad line; the
// entries before it are kept. A repeated id: the later line wins. attach (optional) gets the attach lines.
bool ParseModelTable(const std::string& text, std::vector<ModelEntry>& out, std::string* err,
                     std::vector<AttachRule>* attach = nullptr);

// Points the registry at a table and a models root, forgetting every loaded model. jobs = null loads inline (tests);
// results still appear at the next ArtModels_Poll. Without a call, the first use takes the defaults with WorldJobs().
void ArtModels_Init(JobSystem* jobs, const std::string& tablePath = "resources/data/models.txt",
                    const std::string& modelsRoot = "assets/models/");
void ArtModels_Shutdown(); // forget everything (waits for nothing: a running load's result is dropped)

// Main thread. The object's model, or null (no entry, not loaded yet, or failed: draw the code model). The first call
// for an id with an entry starts its load. entry (optional) gets the table entry, or null; it stays valid until the
// next ArtModels_Poll (a table reload replaces the entries).
std::shared_ptr<const ArtModel> ArtModelFor(const std::string& id, const ModelEntry** entry = nullptr);
// Main thread. The table's attach lines (#2558); valid until the next ArtModels_Poll.
const std::vector<AttachRule>& ArtAttachRules();
// The clip for a game state: the entry's clip line, else a clip named like the state; -1 if neither exists.
int ClipFor(const ArtModel& model, const ModelEntry* entry, const std::string& state);
// Main thread, once a frame: swaps in finished loads, and every 0.5 s (nowSeconds, any monotonic clock) re-reads
// models.txt and the loaded files when their modification time changed. Returns the number of models swapped in.
int ArtModels_Poll(double nowSeconds);
// Tests (#2773): an entry as if models.txt ended with `model <id> <file>` (it wins over the table's; kept across
// table reloads until ArtModels_Init or ArtModels_Shutdown). file is under the models root ("test/machine_states.glb").
void ArtModels_TestEntry(const std::string& id, const std::string& file);

} // namespace art
