# TERRA roadmap

This file records the planned milestones after M16–M17 (live format v14). The
live world `terra` is never reset: every milestone migrates checkpoints in
place, preserves old migrations, and must keep the 4× / 2.00 ticks/s live pace
unless a deliberate speed trade-off is agreed.

## Near term (recommended order)

### M18 — Ecosystem evolution (implemented — format v15)
- Land plant functional types (tropical broadleaf, temperate deciduous,
  needleleaf/boreal, C4 grassland, shrub/tundra, desert ephemeral) competing for
  light, soil moisture, soil N and CO₂.
- Marine plankton functional types (diatoms, coccolithophores/calcifiers,
  flagellates, nitrogen fixers) with nutrient/light/Ω/temperature traits feeding
  through fish guilds and deep export.
- Heritable trait variation, dispersal and local selection; range shifts,
  community turnover and calcifier crises when Ω drops.
- True biodiversity derived from PFT/guild diversity and trait variance rather
  than a purely diagnostic index.
- TUI: enhanced Ecosystems layer/Inspector showing dominant PFT/guild, trait
  means and diversity; chronicle regime-shift events.

### M19 — Orbital forcing, permafrost & glacial cycles (implemented — format v16)
- Slowly varying orbital parameters (eccentricity, obliquity, precession) over
  accelerated Milankovitch-style cycles.
- Permafrost carbon pool, active-layer thaw and methane release feedback.
- Glacier/ice-sheet advance-retreat and glacial/interglacial transition events
  with sea-level lowstands/highstands.
- TUI: history/trends for orbital forcing, permafrost/methane, glacial state.

### M20 — Prognostic 3-D atmosphere dynamics & cloud microphysics (implemented — format v17)
- Prognostic vertical velocity/omega and pressure field; momentum or balanced
  dynamics instead of pure diagnostic thermal winds.
- Cloud liquid/ice water paths, precipitation microphysics, vertically resolved
  cloud radiative heating and aerosol/dust effects.
- Stretch milestone: likely the heaviest compute step; benchmark early and
  optimise/offload before live deployment to protect 2 ticks/s.

### M21 — Land hydrology depth & sediment routing (implemented — format v18)
- Explicit lakes/reservoirs and wetland water depth; groundwater flow between
  cells; river suspended sediment routing, floodplains and delta deposition.
- Seasonal snowmelt/soil frost and drought/flood events; nutrient/sediment
  delivery coupled to coastal ocean.

### M22 — Biogeochemical completeness (implemented — format v19)
- Full 3-D DIC/alkalinity transport on the 32-level ocean; carbonate sediment
  diagenesis and burial; land phosphorus/rock weathering; iron/nutrient
  co-limitation; methane clathrates; stronger acidification feedbacks.

### M23 — Deep geodynamics & mantle evolution (implemented — format v20)
- Mantle thermal evolution and plate-force coefficients tied to lithospheric
  age/temperature; slab pull/ridge push from crust state; dynamic topography.
- Hotspot drift/plume heads, true metamorphic degassing, supercontinent-cycle
  physics; orogeny/erosion coupling over long runs.

## Later options

### M24 — Animal behaviour, migration & evolution (implemented — format v21)
- Spatial predation, herds/migration routes, life cycles, dispersal barriers and
  speciation; richer marine food webs and fisheries.

### M25 — Observability, analysis & replay tools (implemented — no checkpoint format change)
- Vertical cross-sections (atmosphere/ocean), time-series export, deterministic
  replay/branching checkpoints, headless queries, richer `planetctl` inspection
  and history archive.

### M26 — Ensemble / multi-world mode (optional) (implemented — `planet-ensemble`)
- Launcher for N worlds on separate data dirs/sockets with split or
  oversubscribed thread budgets; seed sweeps and comparison dashboard.
- Uses spare RAM/cores only when it does not compromise the live world; still
  not enabled by default on the 12-thread host.

### M27 — Civilisation layer (implemented — explicit scope change; format v22)
- Settlements, agriculture, resource use, population, trade, emissions and
  climate feedback. Must be an explicit product decision: current scope is
  deliberately non-civilisation/geophysical.

## Operating rules for autonomous continuation

1. Implement next milestone in `crates/planet-*`, add core/TUI tests, and add a
   dedicated soak/invariant test when the milestone adds state.
2. Sync to `/root/terra` on ankaa-2, build/test there, benchmark a temp copy
   against the live vN checkpoint before touching the live daemon.
3. Deploy by installing binaries and restarting `planetd`; never reset the live
   world. Bump checkpoint format, keep all older migrations in the loader, and
   verify migration on the real live checkpoint copy.
4. Maintain 4× / 2.00 ticks/s with viewers; use async checkpoint saves and log
   clone/save timings. Keep RSS reported honestly including transient clones.
5. Refresh screenshots, README, Makefile and ROADMAP; mirror `/opt/terra`,
   `/srv/raid/planet-sim/screenshots/` and `/srv/raid/planet-sim/README.md`;
   remove temporary daemons/dirs.
6. If a milestone threatens live latency or stability, tune/optimise or split
   the change rather than degrading the live world.
