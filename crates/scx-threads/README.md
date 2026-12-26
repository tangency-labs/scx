# scx-threads

Screw threads as numbers: sizes, limits, tolerance classes and tap drills from the published
standards. It builds no geometry.

## What it handles

- ISO metric, MJ and trapezoidal threads.
- Unified (UNC, UNF, UNEF and constant pitch), UNJ, Whitworth and BA threads.
- Pipe threads: G, R, Rc, Rp, and the NPT family.
- Acme, stub Acme, buttress, square, knuckle and Pg threads, hose couplings, tapped holes for coil
  inserts, and photographic filter threads.
- Threads that no standard lists, with a standard's profile at a given diameter and pitch.

## Main entry points

- `catalogue`: one way in to every family. `catalogue::find` takes a designation, `catalogue::Item`
  lists a kind, and `catalogue::Thread` gives dimensions, form, limits and tap drills.
- `metric`, `unified`, `whitworth`, `pipe`, `acme`, `trapezoidal` and the other family modules.
- `tap_drills`.
- `types`: `types::Limits`, `types::Side`, `types::Provenance` (where a value comes from), and the
  units `types::Inches` and `types::Microns`.
- `ThreadError`.

To model a thread, sweep its profile along a helix with [scx-paths](../scx-paths/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- No other crate here depends on it; applications use it directly.
