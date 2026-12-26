#ifndef SCENARIO_H
#define SCENARIO_H

// Tier 2 scenarios (#870, testing framework #868): gameplay checked in a running world, one .cpp per scenario under
// tests/scenarios/, registered with SCENARIO(...). main.cpp knows nothing about individual scenarios; it calls four hooks:
//   Scenario_PrepareArgs(argc, argv)  first thing in main(): --scenario NAME adds the scenario's own flags to argv (a bench
//                                     with fixed dt, its seed, sandbox or planet, light streaming, a temporary recording)
//   Scenario_Setup()                  after the bench save path is set: the save goes to the run's scratch dir instead
//   Scenario_Frame(world)             each frame while a bench waits to start: runs the scenario; true while it runs
//                                     (holds the bench start, as the --test-* flags do)
//   Scenario_Shutdown()               after Recorder_Shutdown: results.json final, the capture kept or deleted
//
// Command line:
//   --scenario NAME | tag:TAG | all     run one scenario (in this process) or every match (each in its own process)
//   --scenario-list [tag:TAG]          list the scenarios and exit
//   --scenario-out DIR                 where results.json and captures go (default: %TEMP%/raylibgame_scenarios/<time>)
//   --scenario-keep                    keep the whole recording even on PASS (evidence for a PR); a passing scenario that
//                                      calls keepCapture() alone keeps only its contact sheet (#2838)
//   --scenario-no-record               no recording
//   --scenario-report IN [OUT.html]    results.json (or a dir of them) -> an HTML report; appends to the history
//                                      (RAYLIBGAME_TEST_HISTORY, default //DEWEYSERVER/files/claude-media/raylib-test-history)
//
// A scenario is a list of steps. Each step runs every frame until it returns true (done) or its deadline (sim seconds since
// the step began) passes, which fails the scenario. The deadline doesn't count sim time while the world streams or builds or
// a loading screen runs (#2119, #2335); a step waiting on other wall-clock work says c.waitingForWall. Waits are on state,
// never on the wall clock alone; the whole scenario has a wall-clock timeout too. A heartbeat line every 5 s says which step runs and what it waits for. Checks
// (c.eq / c.near / c.lt / c.gt / c.between / c.check) record the value, the expectation and the verdict in results.json;
// the scenario passes when every check passed and every step finished.

#include <functional>
#include <string>
#include <vector>
#include <raylib.h>

class Scene;
class Planetoid;
class PlanetField;

enum class ScenarioWorld { Sandbox, Planet };

struct ScenarioCheck { std::string name, op, expected, detail; double value = 0.0; bool pass = false; bool recorded = false; }; // recorded: a shot that became its baseline, compared with nothing (#4997)
// (#2187) The verdict reason for failed checks: "<n> of <m> checks failed: <name>; <name>; <name> and N more". It names
// the failed checks so a known-failure line (tools/ci/known_failures*.txt) can match one check, not the whole scenario.
std::string FailedChecksReason(const std::vector<ScenarioCheck>& checks);
struct ScenarioMetric { std::string name, unit; double value = 0.0; bool lowerIsBetter = true; };

// (#3342) Limits for ScenarioCtx::pictureCheck; a negative value = report the number only, judge nothing.
struct PictureLimits { long overBright = -1; long speckles = -1; double flicker = -1.0; };
struct ScenarioCtx {
    Scene& world;
    Planetoid* body = nullptr;            // world.objects[0]
    const PlanetField* field = nullptr;   // its PlanetField (planet and sandbox worlds have one)
    double t = 0.0;                       // sim seconds since the current step began
    double T = 0.0;                       // sim seconds since the scenario began
    double wall = 0.0;                    // wall seconds since the current step began
    double clock = 0.0;                   // what the step's deadline counts: t minus the sim time held by world work (#2119,
                                          // #2335: the world streams or builds, or a loading screen ran), and in a wall wait
                                          // (waitingForWall, realTime) each frame's sim time past its wall time
    long frame = 0;                       // frames since the scenario began
    int stepIndex = 0;

    // Checks: recorded in results.json and printed ("scenario: check NAME = V (want ...) ok|FAIL"). Return the verdict.
    bool check(const std::string& name, bool ok, const std::string& detail = "");
    bool eq(const std::string& name, double v, double want, double tol = 0.0);
    bool near(const std::string& name, double v, double want, double tol);
    bool timingLt(const std::string& name, double v, double bound); // a timing gate (#1034): reported only where RAYLIBGAME_TIMING_GATES=0
    bool lt(const std::string& name, double v, double bound);
    bool gt(const std::string& name, double v, double bound);
    bool between(const std::string& name, double v, double lo, double hi);
    void metric(const std::string& name, double v, const std::string& unit = "", bool lowerIsBetter = true); // reported only
    void note(const std::string& text);       // printed and kept in results.json
    void fail(const std::string& reason);     // ends the scenario now: FAIL
    void waitingFor(const std::string& what); // the heartbeat says so (the deadline pauses while the world isn't idle anyway)
    // (#2335) The step waits on wall-clock work the world's idle state doesn't show: real sockets, the factory's 20 Hz
    // thread, a once-a-second log line, the audio device. Until the step ends (or says c.waitingFor), its deadline counts
    // the lesser of sim and wall time each frame. The only way a scenario waits on the wall clock: a raw clock read in
    // tests/scenarios needs a "wall-clock:" comment saying why (tools/ci/static_checks.sh check 11).
    void waitingForWall(const std::string& what);
    void keepCapture(const std::string& reason); // keep the recording whatever the verdict (a look change for the user)
    void cue();                               // the recording's first frame from now (--record-on-cue)
    // Visual checks (#870 visual tier): grab the screen now as NAME.png (in the run's shots/ folder) and compare it with the
    // baseline on the share (Scenario_BaselineDir()/<scenario>/NAME.png), both shrunk to 320x180: the check fails when more
    // than tolerancePct % of the pixels differ by more than 24 of 255 in any channel. No baseline yet, or
    // RAYLIBGAME_BASELINE_UPDATE=1: the shot becomes the baseline (the check passes, "recorded, not compared"). On a failure the shot and a
    // difference image stay in shots/ and the recording is kept.
    bool shot(const std::string& name, double tolerancePct = 3.0);
    // (#2451) The same for an image the scenario composed (a contact sheet of several views): saved as shots/NAME.png and
    // compared with its baseline like a screen shot.
    bool shotImage(const std::string& name, const Image& image, double tolerancePct = 3.0);
    // (#1071) A picture for the menu slideshow, not a check: only when RAYLIBGAME_SLIDE_SHOTS names a folder, the screen
    // goes there once as <scenario>-<name>.png (the scenario's '/' as '_'); otherwise nothing happens. Scenarios that
    // already frame their subject well call it at that moment (run them with --no-hud --native-window).
    void grab(const std::string& name);
    // (#3342) Picture checks without a baseline: call it every frame of a step whose camera stands still, after the world has
    // settled (it reads the frame back each call; 3 consecutive frames make one measurement). Returns false until the 3rd frame, then
    // records, for VIEW, metrics: "VIEW: non-finite pixels" (HDR scene target before the tonemap, summed over the 3 frames; check ==0),
    // "VIEW: over-bright pixels" (final frame, luma >= 250 of 255, max of the 3), "VIEW: speckle pixels" (final frame, a pixel
    // 100 or more over its 8 neighbours, max of the 3), "VIEW: flicker share" (3 frames, threshold 24 of 255, 0..1); checks the three
    // judged numbers against `lim` (<= lim; negative lim: not judged) and returns true. No-op returning true (a note, once) in a
    // no-render run, without the HDR scene target or in a null-GL build. Never changes what is drawn.
    bool pictureCheck(const std::string& view, const PictureLimits& lim);
    // (#1015) State hashes against goldens: one check per subsystem, "hash LABEL SUBSYSTEM", against the line
    // "<scenario> LABEL SUBSYSTEM <16 hex digits>" (ScenarioDef::goldenName in place of the scenario, when set) in
    // tests/scenarios/golden_hashes.txt. Subsystems: "factory" (every plot's
    // machines, item networks and shafts: Factory::StateHash), "edits" (body 0's terrain edits, as the save encodes them),
    // "water" (the fluid snapshot's fill and flags, brick by brick), "s0water" (#5854: S0's visited columns and ledger, the
    // window's 2D, 3D and box state, its place and tick; fails when S0 holds no water). No golden yet: the check fails and prints the line to
    // add; RAYLIBGAME_GOLDEN_UPDATE=1 passes instead and writes the updated file into the run's folder (never the checkout:
    // #1908), to copy over the checked-in one. A golden needs a run that
    // repeats: the factory in lockstep (s.env RAYLIBGAME_FACTORY_LOCKSTEP=1), the fluid with RAYLIBGAME_FLUID_LOCKSTEP=1.
    // Call it at a moment fixed by state or WaitTicks, never by the wall clock. Returns whether every check passed.
    bool hashState(const std::string& label, const std::vector<std::string>& subsystems = { "factory", "edits", "water" });
    // (#3699) The per-region checksum table as dump lines, one per region: "region factory <body> <plot> <16 hex>"
    // for every plot (Factory::RegionHashes, sorted by (body, plot)), then "region terrain <cx> <cy> <cz> <16 hex>"
    // for every edited region, sorted by region key.
    std::vector<std::string> regionChecksumLines();
    // (#3699) The desync dump: appends "<when> <line>" for every regionChecksumLines() line to
    // <Scenario_RunDir()>/region_checksums.txt, and notes it (or that the file could not be opened).
    void dumpRegionChecksums(const std::string& when);

    // Helpers the fluid and terrain tests share.
    Vector3 spawnDirLocal() const;            // the start's direction, body-local (--spawn-dir override, else the field's)
    Vector3 spawnDirWorld() const;            // the same in the world frame (main.cpp's StartSpawnDir)
    // Camera at body-local points, the player flying there (the subject in view: CLAUDE.md).
    void camera(Vector3 eyeLocal, Vector3 targetLocal, Vector3 upLocal);
};

// (#3435) A net scenario found its host not listening. On a build without GameNetworkingSockets that is a skip (the harness
// has no SKIP verdict: one passing check, said plainly). On a build with it the host failed to start (network init, or its
// port is taken by another game): the scenario fails. The caller then ends its step as before.
void Scenario_NotListening(ScenarioCtx& c);
const char* Scenario_NotListeningFailure(bool netAvailable); // the failure reason, or nullptr when it is a skip (unit-tested)

struct ScenarioStep {
    std::string name;
    double deadline = 60.0;                   // on ScenarioCtx::clock: sim seconds after the step began, less any held by
                                              // world work or a wall wait (#2119, #2335)
    std::function<bool(ScenarioCtx&)> run;    // true: done
};

struct ScenarioDef {
    std::string name, file;
    std::string goldenName;                   // the name in golden_hashes.txt; empty: name. Variants that must hash alike share one
    std::vector<std::string> tags;
    ScenarioWorld world = ScenarioWorld::Sandbox;
    unsigned seed = 42;
    double timeout = 180.0;                   // wall seconds for the whole scenario (loading excluded)
    std::vector<std::string> args;            // extra game flags (e.g. --day)
    std::vector<std::pair<std::string, std::string>> env; // environment set before the game starts
    std::string legacyFlag;                   // the --test-* flag it replaces (the report pairs their verdicts)
    bool record = true;                       // the temporary recording (perf scenarios: off, it costs frame time)
    bool needsPlanetField = true;             // body 0 must have a PlanetField (false: any body, e.g. the asteroid system, #667)
    bool needsWorld = true;                   // (#2249) false: steps may run with no world (back at the main menu); c.body is then null
    // A legacy bench drives the run (its flag in args, e.g. --shot-graves): the scenario has no steps and never holds the
    // bench; when the game ends, every bench_*.png it wrote (or just `shots`, if listed) is compared with its baseline, as
    // c.shot does, and those checks are the verdict. The way to move a screenshot bench without rewriting it (#870).
    bool legacyDrives = false;
    std::vector<std::string> shots;           // (legacyDrives) the files to compare, e.g. "bench_graves.png"; empty: all new
    double shotTolerance = 3.0;               // (legacyDrives) % of differing pixels allowed
    // (#1442) Every scenario reports camera_inside_solid_frames / player_inside_solid_frames (cliptelemetry.h); with this
    // set, a frame with the camera or the player inside solid ground or a built cube turns a PASS into a FAIL.
    bool expectNoClip = false;
    // (#1972) The steps wait on wall-clock work (a join over real sockets, the factory's 20 Hz thread): a headless sim runs
    // up to 50x real time, so a sim-time deadline expired before the work could finish, and a loaded machine runs it slower
    // than real time. With this set, every step is a wall wait (as ScenarioCtx::waitingForWall): its frames count the lesser
    // of sim and wall time toward the deadlines and the timeout. Prefer waitingForWall on the steps that need it.
    bool realTime = false;
    // (#2130) The scenario looks at the screen (c.shot, a picture it reads): it draws even when the tier skips drawing
    // (RAYLIBGAME_SCENARIO_NO_RENDER=1). The visual/, light/ and perf/ areas and legacy benches count as set.
    bool needsRender = false;
    int drawEveryN = 1; // (#4058) on a software renderer (llvmpipe/softpipe/SwiftShader) draw only every Nth frame; 1 = every frame. Sim ticks unchanged.
    // (#3537) checks needing the GPU fluid step: RAYLIBGAME_SCENARIO_GPU_FLUID=skip (the runner's cpu job)
    // leaves them out of tag:/all selections; the GPU fluid step runs them.
    bool needsGpuFluid = false;
    // (#2126) Terrain detail (--lod, the default is 2.5): 1.5 builds ~2.6x fewer chunks and runs a settle-heavy scenario
    // 20-38% faster. A coarser world than players see, so only for scenarios that check no terrain shape, lighting or
    // rendering. 0: the game's default. A --lod on the command line still wins.
    double lod = 0.0;
    std::vector<ScenarioStep> steps;
    // (#2249) Each frame of a loading screen during the run (steps don't run then): e.g. a screenshot of what it shows.
    std::function<void()> loading;
    void step(const std::string& name, double deadline, std::function<bool(ScenarioCtx&)> run) { steps.push_back({ name, deadline, std::move(run) }); }
    bool hasTag(const std::string& t) const { for (const auto& x : tags) if (x == t) return true; return false; }
};

using ScenarioBuild = void (*)(ScenarioDef&);
struct ScenarioRegistrar { ScenarioRegistrar(const char* name, const char* file, ScenarioBuild build); };

#define SCENARIO_CAT2(a, b) a##b
#define SCENARIO_CAT(a, b) SCENARIO_CAT2(a, b)
// SCENARIO("area/name") { s.tags = { ... }; s.world = ...; s.step("...", deadline, [](ScenarioCtx& c) { ...; return done; }); }
#define SCENARIO(NAME)                                                                                                  \
    static void SCENARIO_CAT(ScenarioBuild_, __LINE__)(ScenarioDef & s);                                              \
    static ScenarioRegistrar SCENARIO_CAT(ScenarioReg_, __LINE__)(NAME, __FILE__, SCENARIO_CAT(ScenarioBuild_, __LINE__)); \
    static void SCENARIO_CAT(ScenarioBuild_, __LINE__)(ScenarioDef & s)

// The hooks (see the top).
void Scenario_PrepareArgs(int& argc, char**& argv);
void Scenario_Setup();
bool Scenario_Frame(Scene& world);
void Scenario_Loading(); // (#1422) each frame of a loading screen: heartbeats and the wall backstop for a run held there
int Scenario_Shutdown(); // the process exit code (#2137): 0 for a PASS or no scenario, 1 for any other verdict
bool Scenario_Active();
// (#2436, perf review A13) A loading screen ended on its timeout (20 s; 90 s preparing a spawn) instead of on readiness:
// recorded as a note and the loading_timeouts metric, and a perf/ or soak/ scenario's PASS turns into a FAIL (its numbers
// would be measured on a world still building).
void Scenario_LoadTimedOut(double seconds, const std::string& why);
int Scenario_LoadTimeouts(); // how many so far in this run
bool Scenario_SoftwareRenderer();
bool Scenario_DrawGate();
void Scenario_NoteDrawn(double seconds);
long Scenario_DrawnFrames();
long Scenario_FramesSeen();
void Scenario_RequestForcedDraws(int n);
bool Scenario_ForcedDrawsDone();
bool ScenarioDrawShouldDraw(long frame, int drawEveryN, bool software, long forcedLeft); // pure: software && drawEveryN>1 ? (forcedLeft>0 || frame % drawEveryN == 0) : true
bool ScenarioDrawShouldDraw(long frame, int drawEveryN, bool software, long forcedLeft, bool recording); // pure: recording draws every frame, else as above
long ScenarioDrawConsecutive(bool draw, long consecutive); // pure: draw ? consecutive + 1 : 0 (a skipped frame resets the run)
bool Scenario_RequestForcedDrawsResets(long forcedLeft); // pure: only the first request resets the count (forcedLeft == 0)
// (#1216) A scenario drives gameplay input with scripted holds (gFakeHeld): the bench run takes gameplay input while it is set
// (and the window need not have focus). Scenarios that set it clear it again.
inline bool gScenarioInput = false;
// (#1105) A scenario places the camera itself (world.camera, e.g. a view of the player from outside, for its recording):
// while set, the player's first-person view does not overwrite it each frame. Scenarios that set it clear it again.
inline bool gScenarioCamera = false;
// (#3237) A scenario draws its own 2D text over the frame (labels, bars; the gym replay's move names): called each frame
// after the nameplates, only while the HUD draws. Scenarios that set it clear it again.
inline void (*gScenarioDraw2D)() = nullptr;
// (#5165) Called inside the frame once the 3D view (and hands) is on screen, before any HUD: where a scenario reads a picture
// without the HUD. A step runs before BeginDrawing, where the back buffer is not this frame's. The callee clears it.
inline void (*gScenarioGrabScene)() = nullptr;
std::string Scenario_BaselineDir(); // RAYLIBGAME_BASELINES, default //DEWEYSERVER/files/claude-media/raylib-baselines, else <results>/baselines
std::string Scenario_RunDir();      // (#1693) this run's folder (results.json, shots/): where saves/golden-write puts golden-v<N>/

#endif
