#!/usr/bin/env bash
# Re-export every art model from its Z:\art-sources script (after a change to lib/tiles.py or lib/artkit.py, #2839), one
# Blender run per model through build_model.sh (it waits out quiet windows and runs at low priority). The manifest is
# below: one line per model, "<env assignment or -> <script under Z:\art-sources>". A filter argument runs only the lines
# containing it (e.g. "rotation_build" or "MODEL=lathe").
# Usage: [FROM=n] [TO=n] tools/art/rebuild_all.sh [filter]   -> previews in build/art/rebuild, a summary of failures at the end
# (FROM/TO: only the manifest lines numbered n.., ..n, counted before the filter).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd -W 2>/dev/null || pwd)
preview="$repo/build/art/rebuild"
filter=${1:-}
manifest() {
    cat <<'EOF'
MODEL=ooze creatures/static_build.py
MODEL=sentinel creatures/static_build.py
MODEL=nest creatures/static_build.py
- machines/anvil_build.py
- machines/assembler_build.py
- machines/bellows_build.py
- machines/blast_furnace_build.py
- machines/bloomery_build.py
CASING=bronze_casing machines/casing_build.py
CASING=steel_casing machines/casing_build.py
MODEL=campfire machines/early_build.py
MODEL=furnace machines/early_build.py
MODEL=kiln machines/early_build.py
MODEL=chest machines/early_build.py
MODEL=bed machines/early_build.py
MODEL=cauldron machines/early_build.py
MODEL=distillery machines/early_build.py
MODEL=fence machines/early_build.py
MODEL=ladder machines/early_build.py
MODEL=snare machines/early_build.py
MODEL=millstone machines/early_build.py
MODEL=torch machines/early_build.py
MODEL=banner machines/early_build.py
MODEL=banner2 machines/early_build.py
MODEL=banner3 machines/early_build.py
MODEL=banner4 machines/early_build.py
MODEL=generator machines/electric_build.py
MODEL=mv_generator machines/electric_build.py
MODEL=hv_generator machines/electric_build.py
MODEL=macerator machines/electric_build.py
MODEL=battery machines/electric_build.py
MODEL=ore_washer machines/electric_build.py
MODEL=centrifuge machines/electric_build.py
MODEL=water_pump machines/electric_build.py
MODEL=electrolyzer machines/electric_build.py
MODEL=chemical_reactor machines/electric_build.py
MODEL=arc_furnace machines/electric_build.py
MODEL=refinery machines/electric_build.py
MODEL=miner machines/electric_build.py
MODEL=precision_assembler machines/electric_build.py
MODEL=lv_lab machines/electric_build.py
MODEL=mv_lab machines/electric_build.py
MODEL=hv_lab machines/electric_build.py
MODEL=fusion_reactor machines/electric_build.py
MODEL=mass_driver machines/electric_build.py
MODEL=borehole_rig machines/electric_build.py
MODEL=lv_borehole_rig machines/electric_build.py
- machines/essence_tank_build.py
- machines/lv_tools_build.py
ITEM=fluid_in_hatch machines/mb_fitting_build.py
ITEM=fluid_out_hatch machines/mb_fitting_build.py
ITEM=item_in_hatch machines/mb_fitting_build.py
ITEM=item_out_hatch machines/mb_fitting_build.py
ITEM=lv_energy_hatch machines/mb_fitting_build.py
ITEM=large_tank_controller machines/mb_fitting_build.py
ITEM=coke_oven_battery_controller machines/mb_fitting_build.py
ITEM=large_macerator_controller machines/mb_fitting_build.py
ITEM=large_boiler_controller machines/mb_fitting_build.py
- machines/research_table_build.py
MODEL=saw machines/rotation_build.py
MODEL=press machines/rotation_build.py
MODEL=lathe machines/rotation_build.py
MODEL=wiremill machines/rotation_build.py
MODEL=trip_hammer machines/rotation_build.py
MODEL=mixer machines/rotation_build.py
MODEL=rotary_sieve machines/rotation_build.py
MODEL=rotary_pump machines/rotation_build.py
MODEL=steam_engine machines/rotation_build.py
MODEL=dynamo machines/rotation_build.py
MODEL=electric_motor machines/rotation_build.py
MODEL=hand_pump machines/smallparts_build.py
MODEL=water_outlet machines/smallparts_build.py
MODEL=lever machines/smallparts_build.py
MODEL=lever_pulled machines/smallparts_build.py
MODEL=pressure_plate machines/smallparts_build.py
MODEL=gas_vent machines/smallparts_build.py
MODEL=gate machines/smallparts_build.py
MODEL=gate_vault machines/smallparts_build.py
MODEL=gate_portcullis machines/smallparts_build.py
MODEL=coke_oven machines/steam_build.py
MODEL=boiler machines/steam_build.py
MODEL=forge_hammer machines/steam_build.py
MODEL=alloy_smelter machines/steam_build.py
MODEL=steam_macerator machines/steam_build.py
MODEL=steam_lab machines/steam_build.py
- machines/transmission_build.py
- machines/tuyere_build.py
- meteorites/meteorite_build.py
- ports/port_belt_build.py
- ports/port_cable_build.py
- ports/port_pipe_build.py
- ports/port_shaft_build.py
PART=rocket_engine rocketry/rocket_parts_build.py
PART=fuel_tank rocketry/rocket_parts_build.py
PART=cockpit rocketry/rocket_parts_build.py
PART=guidance_computer rocketry/rocket_parts_build.py
PART=landing_leg rocketry/rocket_parts_build.py
PART=cabin rocketry/rocket_parts_build.py
PART=station_core rocketry/rocket_parts_build.py
- ruins/ruin_cache_build.py
MODEL=hatch stations/hatch_build.py
MODEL=airlock stations/hatch_build.py
MODEL=wand tools/focus_build.py
MODEL=staff tools/focus_build.py
MODEL=scepter tools/focus_build.py
MODEL=axe tools/handtools_build.py
MODEL=shovel tools/handtools_build.py
MODEL=hoe tools/handtools_build.py
- tools/pickaxe_build.py
MODEL=bow tools/ranged_build.py
MODEL=sling tools/ranged_build.py
MODEL=stone tools/ranged_build.py
MODEL=arrow tools/ranged_build.py
WORKPIECE=bloom workpieces/workpiece_build.py
WORKPIECE=bar workpieces/workpiece_build.py
WORKPIECE=head workpieces/workpiece_build.py
EOF
}
failed=()
n=0
line=0
while read -r envset script; do
    line=$((line + 1)); [ "$line" -lt "${FROM:-1}" ] || [ "$line" -gt "${TO:-99999}" ] && continue
    [ -n "$filter" ] && [[ "$envset $script" != *"$filter"* ]] && continue
    n=$((n + 1))
    if [ "$envset" = "-" ]; then
        "$here/build_model.sh" "Z:/art-sources/$script" "$preview" > /dev/null 2>&1 || failed+=("$script")
    else
        env "$envset" "$here/build_model.sh" "Z:/art-sources/$script" "$preview" > /dev/null 2>&1 || failed+=("$envset $script")
    fi
    echo "[$n] $envset $script"
done < <(manifest)
echo "rebuilt $n, failed ${#failed[@]}"
for f in "${failed[@]}"; do echo "  FAILED: $f"; done
