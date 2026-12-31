// factory/tube-filter (#1695): a single player sets a tube's filter through the request path, and only the filtered item
// arrives; cleared, the rest follows. A right click on the tube (the tube tool, the real input path) opens the window, and
// a drag from the same tube does not. visual/tube-filter takes the window's picture.
#include "scenario.h"
#include "belttool.h"
#include "buildtool.h"
#include "conduit.h"
#include "factory.h"
#include "gameui.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr int kStone = 12, kSand = 8;
struct State { Plot* plot = nullptr; uint64_t body = 0; int from = -1, to = -1, tube = 0; float z = 0.0f; } R;

int Held(int part, const char* item) {
    for (const auto& [i, n] : Factory::ChestContents(R.body, R.plot->id, part)) if (i == item) return n;
    return 0;
}
// Above the tube's middle, looking straight down at it.
void Look(ScenarioCtx& c, float x = 2.5f) {
    c.camera(R.plot->toBody({ x, 1.6f, R.z }), R.plot->toBody({ x, 0.0f, R.z }), R.plot->north);
}
// Two chests and one straight tube between their facing sides.
bool Build(ScenarioCtx& c) {
    R = State{};
    terrainTool.creative = true;
    const Vector3 dir = c.spawnDirLocal();
    const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
    const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    R.plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
    R.body = c.body->id;
    bool ok = BuildTool_Place(*c.body, *R.plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false);
    ok = BuildTool_Place(*c.body, *R.plot, { PartType::Chest, { 8, 0, 0 }, 0 }, false) && ok;
    R.from = R.plot->partAt({ 0, 0, 0 }); R.to = R.plot->partAt({ 8, 0, 0 });
    if (!ok) return false;
    int xa = 0, xb = 8;
    while (R.plot->partAt({ xa + 1, 0, 0 }) == R.from) ++xa;
    while (xb > 0 && R.plot->partAt({ xb - 1, 0, 0 }) == R.to) --xb;
    ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial;
    tube.points = { { xa * 8 + 6, 0, 4 }, { xb * 8, 0, 4 } };
    R.tube = R.plot->addRun(tube);
    R.z = 4 * kCellSize / 8.0f;
    Factory::Sync(c.world);
    return R.tube > 0;
}
std::vector<std::string> Filter() {
    for (const ConduitRun& r : R.plot->belts) if (r.id == R.tube) return r.filter;
    return {};
}
void ArmTube() {
    buildTool.active = true;
    buildTool.part = (int)PartType::Conveyor;
    buildTool.variant = kTubeVariant;
}
}

SCENARIO("factory/tube-filter") {
    s.tags = { "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("two chests and a tube", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        if (!c.check("two chests and a tube", Build(c))) return true;
        Look(c);
        return true;
    });
    s.step("the filter is set by request, then stone and sand go into the chest", 15.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        c.waitingFor("the player over the tube and the factory's view of the chest");
        if (c.t < 1.0 || !Factory::View(R.body, R.plot->id, R.from).valid) return false;
        c.check("the request is taken", TubeFilter_Request(c.world, *c.body, *R.plot, R.tube, { "stone" }));
        c.eq("the run carries one item", (double)Filter().size(), 1);
        c.check("an unknown item is refused", !TubeFilter_Request(c.world, *c.body, *R.plot, R.tube, { "no_such_item" }));
        c.eq("the filter kept", (double)Filter().size(), 1);
        Factory::Sync(c.world); // the layout goes first
        Factory::Insert(R.body, R.plot->id, R.from, "sand", kSand); // sand first: without the filter it would leave first
        Factory::Insert(R.body, R.plot->id, R.from, "stone", kStone);
        return true;
    });
    s.step("only the stone arrives", 40.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        c.waitingFor(TextFormat("the destination holds %d stone", Held(R.to, "stone")));
        if (Held(R.to, "stone") < kStone && c.t < 30.0) return false;
        c.eq("stone arrived", Held(R.to, "stone"), kStone);
        c.eq("no sand arrived", Held(R.to, "sand"), 0);
        c.eq("sand waits at the source", Held(R.from, "sand"), kSand);
        Look(c);
        c.check("the filter cleared by request", TubeFilter_Request(c.world, *c.body, *R.plot, R.tube, {}));
        return true;
    });
    s.step("cleared, the sand follows", 40.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        c.waitingFor(TextFormat("the destination holds %d sand", Held(R.to, "sand")));
        if (Held(R.to, "sand") < kSand && c.t < 30.0) return false;
        c.eq("sand arrived", Held(R.to, "sand"), kSand);
        return true;
    });
    s.step("a right drag from the tube is no click; a right click opens the window", 20.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        PlayerInput down; down.press(Act::Secondary); down.hold(Act::Secondary);
        PlayerInput up; up.enabled = true;
        const size_t runs = R.plot->belts.size();
        // the drag: down on the tube, the view a cell further on, then up
        ArmTube();
        BeltTool_Update(c.world, down);
        c.check("the drag started", BeltTool_Dragging());
        Look(c, 3.5f);
        BeltTool_Update(c.world, up);
        c.check("a drag opens no window", !GameUI_TubeFilterOpen());
        if (R.plot->belts.size() > runs) R.plot->removeBelt(R.plot->belts.back().id); // (if the drag could lay a tube)
        Look(c);
        ArmTube();
        BeltTool_Update(c.world, down);
        BeltTool_Update(c.world, up);
        c.check("a click opens the filter window", GameUI_TubeFilterOpen());
        c.eq("and lays nothing", (double)R.plot->belts.size(), (double)runs);
        GameUI_ToggleInventory();
        c.check("closed by the window key", !GameUI_TubeFilterOpen() && !GameUI_InventoryOpen());
        buildTool.active = false;
        buildTool.variant = 0;
        return true;
    });
}

SCENARIO("visual/tube-filter") {
    s.tags = { "factory", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("the window over a filtered tube", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        static bool opened = false;
        static double at = 0.0;
        if (!opened) {
            if (!c.check("two chests and a tube", Build(c))) return true;
            R.plot->setRunFilter(R.tube, { "stone", "sand", "coal" });
            Look(c);
            opened = true; at = c.t;
            return false;
        }
        Look(c);
        if (c.t - at < 1.0) return false;
        if (!GameUI_TubeFilterOpen()) GameUI_OpenTubeFilter(R.body, R.plot->id, R.tube);
        if (c.t - at < 4.0) return false;
        c.check("the window is open", GameUI_TubeFilterOpen());
        c.shot("tube_filter_window");
        return true;
    });
}
