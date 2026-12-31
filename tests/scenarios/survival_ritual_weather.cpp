// survival/ritual-weather-remote (#5561): a called rain or snow chills a player the server simulates (local false), as it
// does the local one. Survival_StepFor on copies of the player and the survival state, under a called clear sky, rain and snow.
#include "scenario.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "suit.h"
#include "survival.h"
#include "weather.h"
#include "world.h"
#include <cmath>

namespace {
// The temperature a remote player feels after one step under the called weather (the first step takes the air's).
float Felt(ScenarioCtx& c, WeatherKind kind) {
    SurvivalState s = survival;
    Player p = player;
    s.temperature = NAN; s.health = 100.0f; s.dead = false;
    Weather_CallRitual((int)kind, 60.0f);
    Survival_StepFor(c.world, 0.1f, PlayerInput::None(), s, p, inventory, Suit_Stats(), false);
    Weather_CallRitual(-1, 0.0f);
    return s.temperature;
}
}

SCENARIO("survival/ritual-weather-remote") {
    s.tags = { "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.record = false; // (numbers only: nothing to watch)
    s.step("a called rain and snow chill a remote player", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const float clear = Felt(c, WeatherKind::Clear), rain = Felt(c, WeatherKind::Rain), snow = Felt(c, WeatherKind::Snow);
        if (!c.check("there is air to feel", !std::isnan(clear))) return true;
        c.near("rain chills (C below a clear sky)", clear - rain, 3.2, 0.01);
        c.near("snow chills (C below a clear sky)", clear - snow, 2.4, 0.01);
        return true;
    });
}
