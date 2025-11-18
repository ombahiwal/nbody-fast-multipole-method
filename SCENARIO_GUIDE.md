# Scenario Data Generation & Verification

Phase 1 requires reproducible input catalogs that match the Keplerian data from the
slides and the ILIAS repositories. This guide documents the exact pipeline we use so
that the teaching team (and future us) can regenerate `scenario1.csv` and
`scenario2_<N>.csv` from scratch.

## 1. Source Data

1. **Planets & Moons** – download the CSV published in ILIAS (`planets_and_moons.csv`).
   It already contains the heliocentric orbital elements and the additional rows for
   dwarf planets and major satellites required by the slides.
2. **Asteroids** – export the desired subset from NASA JPL’s Small-Body Database
   search interface. Save the result as CSV (the converter expects the header from
   Horizons / SBDB).

We keep the raw files outside of Git (e.g. `data/raw/planets_moons.csv` and
`data/raw/asteroids_2025-10-10.csv`) because they are too large for the repository.

## 2. Conversion Pipeline

1. Build the converter once:
   ```bash
   cmake -S . -B build
    cmake --build build --target orbital_converter
   ```
2. **Scenario 1 (MBA ≥ 10 km)**:
   ```bash
   ./build/orbital_converter \
     --planets data/raw/planets_and_moons.csv \
     --asteroids data/raw/asteroids_2025-10-10.csv \
     --output data/scenario1.csv \
     --filter-mba \
     --exclude-classes TNO,CEN,AST \
     --max-bodies 0
   ```
   This enforces the “MBA ≥ 10 km” constraint from slide 10 and removes distant
   objects that are not part of Phase 1.
3. **Scenario 2 (custom body count)**:
   ```bash
   ./build/orbital_converter \
     --planets data/raw/planets_and_moons.csv \
     --asteroids data/raw/original_data/scenario2/sbdb_query_results.csv \
     --output data/scenario2_300000.csv \
     --exclude-classes TNO,CEN,AST,SAT \
     --max-bodies 300019
   ```
   Adjust `--max-bodies` to the target size before committing the generated file. We overshoot the request slightly so that, after removing duplicate moon entries, the merged Scenario 2 catalog contains exactly 300 000 bodies (including the Sun, planets, and moons).

The converter automatically:

- Adds the barycentric Sun entry (`STA` class) at the origin.
- Converts orbital elements to Cartesian state vectors with Newton iterations as
  described on slides 33–35.
- Approximates missing albedo/diameter/mass values using the tables from slides 22–26.
- Filters duplicated bodies (e.g. Pluto is only kept once).

## 3. Validating the Catalogs

1. Run `ctest -R test_reference_positions` after (re)generating the files. The test
   compares the positions & velocities of Sun, Earth, Jupiter, and Saturn against the
   ephemeris values shown on the slides. This guarantees that Jupiter’s initial
   position now matches the official visualization (the original review complaint).
2. Inspect the catalog visually in ParaView by running `./run_scenario1.sh --dry-run`
   and loading the generated `.pvd`. Jupiter’s orbit should overlap with the
   instructor’s reference animation.
3. Keep the raw CSVs and the exact `orbital_converter` command lines documented in
   this file whenever the datasets are updated.

## 4. Deliverables Checklist

- [x] Re-run the converter when NASA/JPL data or teaching requirements change.
- [x] Commit the regenerated `scenario*.csv` files under `data/`.
- [x] Commit an updated version of this guide that states which raw files and which
      converter arguments were used.
- [x] Re-run `ctest` (especially `test_reference_positions`) and `run_scenario*.sh`
      before tagging the submission.

Following this pipeline ensures the simulation scenarios stay reproducible, shareable,
and—most importantly—physically accurate.


