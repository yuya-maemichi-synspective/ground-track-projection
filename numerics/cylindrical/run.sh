#!/bin/sh
# Regenerates results/ (about 10 minutes), in the environment of uv.lock.
cd "$(dirname "$0")/results" || exit 1
OMM=../data/fleet_2026-12-07.json
uv run --locked python ../scripts/uniform_speed_cylindrical.py $OMM > uniform_speed_cylindrical.log 2>&1
uv run --locked python ../scripts/fleet_cylindrical.py $OMM > fleet_cylindrical.log 2>&1
uv run --locked python ../scripts/fleet_cylindrical_checks.py $OMM > fleet_cylindrical_checks.log 2>&1
uv run --locked python ../scripts/fleet_cylindrical_cv.py $OMM fleet_cylindrical.json > fleet_cylindrical_cv.log 2>&1
