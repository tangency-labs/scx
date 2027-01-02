# 09. Tolerances

What solidcore means by "tolerance" today, where its own specification and its code part, and the
model solidcorex adopts: an **accuracy** per entity and one **resolution** per document. Changed 11-26
(see [01-architecture.md](01-architecture.md) §4 and §12): the model is built in from the start of
solidcorex, not landed as one late step K. The old order of work is gone; section 7 says what the v2
order (01 §10) does instead. Where this document differs from 01 §4, 01 is right.

Path prefixes are as in [07-conventions.md](07-conventions.md). The kernel's tolerance code is
`k/geom/tol.rs`; its specification is solidcore's `docs/validity-and-tolerances.md` (cited as "the
spec"). Research 31 is the earlier survey. Its line numbers are from an older commit and are
re-checked here at the pin where cited.

---

## 1. What solidcore does (READ)

### 1.1 Levels

| Level | Where | Default | Read by |
|---|---|---|---|
| Kernel | `Tolerances` (`k/kernel.rs:47`): `zone_tol_3d` 1e-5, `xsect_tol_3d` 2e-5, `approx_tol_3d` 5e-6, `ang_tol_deg` 0.5, `tol_gap_gain` 1.1, `model_size_estimate` 50, `large_small_size_ratio` 1000 (`:68-81`) | only `KernelOptions::default()` in production (research 31) | `zone_tol3d` and friends map `USE_DEFAULT` to these (`k/geom/tol.rs:229-257`). `xsect` and `approx` fields are never read: derived from zone instead. `ang_tol_deg` is read in 11 places. |
| Context | `Context`: `model_size_estimate`, `large_small_size_ratio`, `zone_tol_3d` | always defaults | `context_zone_tol_3d` (`k/geom/tol.rs:394`) |
| Body | `Brep.tolerance` (`k/topology.rs` ~l.775, `m_sThisZoneTol3d`), default `ZONE_TOL_3D` (~l.2259) | 1e-5 | `brep_*` helpers (`k/geom/tol.rs:665-809`) |
| Face | `Face.tolerance` (`k/topology.rs` ~l.480) | **0** (`Face::new`) | |
| Edge | `Edge.tolerance` (~l.427) | `ZONE_TOL_3D` | |
| Vertex | `Vertex.tolerance` (~l.390) | 0 in `Vertex`, `ZONE_TOL_3D` from the builder | |
| Edge use | none of its own | | |
| Curve, surface | cache their owner's tolerance; ownerless ones fall back to the kernel's (research 31) | | `zone_tol_3d_of_curve` (`k/geom/tol.rs:948`) |
| Angle | kernel only: no body or entity angle tolerance | 0.5° | intersectors use 20° literals; `curve_class` uses `6 * ang_tol_rad()` = 3° (research 31) |
| Record | `Brep.tolerance`, documented as the **intersection** tolerance (`rec/brep.rs:42`) | | convert writes the *least* of the edge and vertex tolerances there (`cv/brep/record.rs:28-29`) |

### 1.2 Derived tolerances

- `size_estimate_to_zone_tol_3d(size)` (`k/geom/tol.rs:331`): a decade table (07 §1).
- `zone_tol_3d(k, small)` (`:378`).
- `xsect_tol_3d_from_zones(a, b) = a + b` (`:434`).
- `contact_tol_3d` = the kernel zone, kernel-wide by design (`:450`, WR-787).
- `within_contact_tol`, widened by γ₃₂ × size (`:483`).
- `coincidence_tol_3d = max(contact, zone1, zone2)`. This is not upstream, which used the sum, and
  is still being migrated. A NaN zone stays NaN (`:519`).
- `zone_reach_3d` (`:547`).
- `calc_edge_zone_tol_3d`, `calc_vertex_zone_tol_3d`, `calc_gap_zone_tol` (`:612-660`).
- `map_to_1d` (`:907`): a 3D tolerance divided by |derivative| gives a parameter tolerance, or
  interval/100 where the derivative is near zero.
- `update_object_tolerance` (`:1863`): the shared raise.
- The comparison zeros `EFF_ZERO`, `scaled_zero` (`:1005-1067`), `is_zero`, `are_same`, `in_tol`
  (`:822-875`). These are numeric, not geometric.

### 1.3 Writers and raises

| Writer | What it does | Source |
|---|---|---|
| Primitives | `set_tolerance`, grow-only | research 31 |
| Boolean | result takes the larger body tolerance; `matched_tolerances` (`k/boolean/operand_tolerances.rs:57`) lowers the coarse operand to max(0.25 × the fine body's shortest edge, the fine tolerance); imprint grows vertex, edge and face tolerances to measured distances | `boolean/topology_intersector/p1.rs`, `p2.rs` via `update_object_tolerance`; spec §8 |
| Import | clamps to [1e-8, 1e-4] × size, or takes the stored value verbatim with `force_same_tol`; entities become max(own, body) | research 31, 39 |
| Heal: `Fix_TolSizes` | size buckets; **can shrink** a tolerance | spec §7 |
| Stitch | grows a vertex to 1.001 × the glued gap | spec §7.3 |
| `validate_and_update_tolerances` | grows to 2 × gap, when under 1/800 of the diagonal | spec §7 |
| Tree build | raises 2 × gap during the face-tree build (393 builds write the body; 271 raises across the goldens; none is a valid body needing it) | research 45, 46 |
| Lazy trim creation | raises the edge by the trim's proved distance (default) or sampled distance (a file's translation) | `Caches::prove_lazy_trim_raise` (`k/kernel.rs` ~l.150); `TrimCoverRaises` (`k/topology.rs:869`) records the import's raises |
| Scale | `scale_tolerances` | research 31 |
| Owner-less trim | four temporary kernels carry an edge tolerance into `Curve::trim` | research 31 |

### 1.4 Where tolerances enter keys

`FaceCacheKey`, ops' `Settings::of` (`ops/body.rs:89-100`, which keys the `Outward` proof by
`k.tolerances`, `k.fixes` and three context numbers), `CurveMemoKey`, and the analysis memo all
include `k.tolerances` (research 31).

## 2. The spec, and where the code departs from it (READ)

The spec's rule (§1, l.37): **"a tolerance grows only to a bound, never to a sample."**

- **§5.1** sets out the levels:
  - the body zone, with local tolerances floored at the body's and τv ≥ τe
  - xsect = the sum of the zones
  - the size-class table
  - Test 82 at a ratio of 1000 (2000 for vertices)
- **§5.2** gives what an edge's tolerance must cover:
  τe = max(τ0, max τf, 1.1·g_ee/2, 1.1·g_ef − τ0). A constructed edge's bound is δ + max εi.
- **§8** gives the growth decision:
  - imported data grows only to an *enclosed* gap, recorded
  - a construction's tolerance is set from its certificate
  - a gap above the certificate is a refusal or a recomputed curve
- **§9** lists 11 invariants. Number 9: "a constructed result's tolerances come from its
  certificates". Number 10: "imported data may be given larger tolerances only to an enclosed gap,
  recorded".

The code departs from the spec in these places, most of which the spec says itself (§8 "Where the
code stands", §10):

| # | Spec | Code |
|---|---|---|
| D1 | Grow only to a bound | Gaps are 20 samples (`calc_max_edge_face_gap`); `Fix_TolSizes`, `validate_and_update_tolerances`, the imprint and stitch all grow to samples |
| D2 | Growth is recorded | Only the import's trim-cover raises are recorded (`TrimCoverRaises`); no other growth is |
| D3 | Imported and constructed data are treated differently | The same code raises both |
| D4 | Construction's tolerance from its certificate | Constructed edges do not carry δ; general SSI is not certified (`ssi.md` §6.1) |
| D5 | Local ≥ body, τv ≥ τe (invariant 5) | Not checked; `Face.tolerance` defaults to 0, below the body's 1e-5 |
| D6 | A check changes nothing (invariant 11) | The tree build writes to the body, and its 2 × gap raise widens the tolerance of the very defect the check is checking (research 45) |
| D7 | Fit to the budget the acceptance uses | `fit_tolerance` (`k/topology/edgeuse/p3.rs:426`) is τe alone; acceptance uses τe + τf; the fitter ignores the gap G (research 34) |
| D8 | One meaning for the body tolerance | Kernel body = zone; record body = "intersection tolerance" but filled with the least entity zone (§1.1) |
| D9 | Tolerances scale with the model | `ZONE/10` guards and `LARGE_SMALL_SIZE_RATIO * b.tolerance()` use constants; the stored ratio is never read; at least six literal copies of the zone (07 §6) |
| D10 | `new_brep` takes the kernel zone | it takes the context zone, which is 1e-5 even if the kernel's is not (research 31) |
| D11 | Healing only grows | `Fix_TolSizes` can shrink |

## 3. The model (JUDGED)

Two quantities, never one field serving both.

**Accuracy** (`num::Accuracy`, a length ≥ 0, per entity)

- **Meaning.** A proved upper bound on how far the stored entity lies from the exact entity it
  stands for. A vertex is a ball of that radius, an edge a tube, and a face a band.
- **For a construction**, it comes from the certificate: δ for an edge traced on the faces' own
  surfaces, the net's ε for a procedural face, and 0 for exact classes (definitions doc §5).
  Changed 12-11 (PF2656): an edge traced where a side was read through a net standing for its
  surface within ε is **not** within δ + max εᵢ of the surfaces' crossing. Each net's gap moves
  the crossing along the other surface, so at an angle θ between the surfaces the crossing moves
  by up to `sqrt(ε_a² + ε_b² + 2|cos θ| ε_a ε_b) / sin θ` (measured: δ + max εᵢ fell short of
  the truth on three of four thread cases, by up to 2x at 22°). Such an edge records, as proved,
  the march's Krawczyk test with each side's residual widened by its gap (the inverse Jacobian
  carries the angle), span by span, each section taking its own spans' bound. Where that proof
  is missing (an unproved span, the field path, a gap that is no certified bound) it records
  δ plus the angle form above with θ sampled along the section, as Sampled owing `NetGap`. A
  contact (a curve on both surfaces) records δ + max εᵢ, since it bounds each surface and not
  the crossing. A NURBS face read as a plane (PF907) stands off its reading in the same way, so a crossing
  of two faces read as planes records the angle form of the two bounds as well (PF8316, 12-24); its certificate still
  claims the distance from each face alone. One found on a cylinder or a torus read records the angle form at the least
  angle the readings are proved to meet at along it (PF8483, 12-24); through or beside a touch, where the crossing may lie
  any way off, it records the distance from each face and owes the other (`Owed::NetGap`). A pcurve records its residual plus its own side's ε.
- **For imported data**, it is the stated value, raised only to an enclosed gap and recorded
  (§6 below).
- **It never grows to let a check pass.**

**Resolution** (`num::Resolution`, a length > 0, per document)

- **Meaning.** How close two things must be for the operation to treat them as the same point,
  curve or surface: coincidence, contact, snapping, merging.
- **Source.** Changed 11-26 (01 §4.3, C7). It is held in the `Document`, chosen at creation from units
  and a size class, can be overridden, and is changed only by `scx-stitch::rebase`
  (`scx-stitch::rebase_preview` first lists what a coarser one would hold as under it: walls, gaps,
  faces, edges and vertex pairs, the 12-10 ruling's clause (g), row PF2790). There is no
  per-operation `resolution_for(size)`. Each `Brep` carries a stamp of the resolution its records were
  made under, a check copy and not a tolerance; an operation or read whose body's stamp differs from
  the document's returns `Refused(ResolutionMismatch)`.
- **Default.** It is 1e-5 mm for parts sized 0.5 to 500 mm, which is today's zone, so nothing moves
  by default.

An operation's decisions read both. Changed 11-27 (research 60, review-60 §0): two entities
coincide when their distance is at most `max(resolution, acc₁, acc₂)`, plus the rounding of
coordinate copies (`num::tol`). That is today's `coincidence_tol_3d` (§1.2), and `scx-num`'s
`coincident`. The sum `acc₁ + acc₂` is only the gap allowed at an intersection, where two constructed
points each lie off the exact meeting by their own bound (`xsect_tol_3d_from_zones`). The earlier
text here said coincidence was `resolution + acc₁ + acc₂`; that was wrong. The pin left the sum on
purpose: at the sum, a groove 1.5e-5 deep in a block at a 1e-5 tolerance comes out as no groove
(pin `docs/booleans.md` §5, §10).

**Exactly the resolution is two places** (Brett's D190, 12-28, row PF10945). A wall, a floor, a gap, a wedge,
a step or an edge of exactly the resolution stays; only what is thinner goes. It replaces the 12-15 answer on a
step and D36 on a wedge. The rounding of copies cuts both ways: a contact may reach that far past the
resolution, and what is drawn exactly the resolution thick may be stored that far under it, along its own thickness. So two entities that
state no accuracy past the resolution are proved two places from the resolution less the rounding of both
(`num::tol::least_apart_along`: the coordinates count by their share of the direction the two are parted in). The body check reads vertices, edges, faces and shells that way; a gap only a search
can measure, and which it cannot tell from that distance, is undecided, not a finding. What finishes a body takes an
edge of exactly the resolution (`brep::shortest_edge`), and an outline a wall of it between two loops: there too the
rounding counts along the separation alone, each axis for its share, so how far out a wall runs along itself allows it
nothing. The rounding is that of the wall's own two sides: a side far out elsewhere lends a near wall nothing. A
body made of the outline has other coordinates, so the maker asks again with those, the largest of the outline's places in
the planes it is put in (`Region::stands_in`, as the body check has them): a wall that only the far coordinates of its
drawing excused is refused by its two sides' names when the outline is placed near the origin. A maker that carries an
outline through more than planes and turns (a screw, a sweep, a blended revolution, a face on a curved surface) takes no
wall that rounding alone holds apart, and an open or closed chain none at all.
A move writes on an edge's vertices only what it rounds along that edge.
The loops of a body's flat face are read by the same rule (`planar::loops_hold`, asked by `local::LeastGap`), and the
rounding there is that of the body's own places, as the body check has it. Where these are so far out that it is no
small part of the resolution, it is that of the two sides' own places in space. A gap, a strip within one loop, an edge
and an arc's radius are all read so, however many of them are that near.
Where the body one step of a move leaves keeps two loops exactly the resolution apart on a face the step changed, it is not
handed on to a Boolean: the move is made in one.
A Boolean keeps a strip exactly the resolution wide between two flat faces, one of each body, plain or nets (#3964,
`scx-boolean` `clear.rs`): a boss beside a hole, a wall or a floor a pocket leaves. The two face the same way, and one of the two
faces has to have all the faces about it on its own side of the other's plane, so that the strip ends where the bodies do.
Left out near flush: where a face about the one of the two and a face about the other face the same way, lean by no more than 1e-3
from each other and lie nearer than the resolution at the one place looked at, the pair is read as before, whether or not the two are
in one plane all over. A cube less itself moved by the resolution is so refused, and a step exactly the resolution high with its
sides flush is still lost: nothing is gained there.
Not yet (later slices of PF10945): those, two walls that face each other, over a gap or an overlap of exactly the resolution, a strip
an overhang passes over, and every curved wall. There the cuts and joins, and everywhere the rounds and direct edits, still read two places exactly the
resolution apart as one. A body with such a wall that the check calls clean is no promise for a later edit: a Boolean on
it fails today, with `Piece` or `Trace`; a cut that leaves a floor of it opens it; a move of exactly the resolution
makes no swept tool. A flat profile's own edge of exactly the resolution, and so a block or an extrusion that wide
or that tall, is refused as too short, as before; a face on a parameter box that wide is made.

**Merged points** take the rule of 01 §4.2: components of "within coincidence", numbered in
item-index order, taken once per operation from the input positions; an operand vertex is the
merged point; the spread is a `Measured` accuracy with a warning, never a `Defect`; the vertex ball
covers every edge and p-curve end the merge moves. A component whose contacts' places (the vertex a member reads as, else the
midpoint of the two members; tangent hits, placed only along their stretch, left out) spread
farther apart than twice the largest coincidence among its contacts is refused by name
(`BooleanRefusal::SpreadPastCoincidence`), not chained into one point (Brett's 12-10
sub-resolution ruling, clause (f), PF2789). One exception, for a single event (PF8437, the coordinator's
12-24 ruling): contacts that all name the same two edges, where the edges are proved to stay within the
coincidence of each other over the whole stretch between the contacts, and their squared separation is
proved to have a unique interior minimum there. They are one point. It is placed at a representative of
that minimum, found by Newton's steps inside a proved bracket and not itself proved the minimum; its gap is
the farthest a contact stands from the representative, at most the capture distance, and no other vertex or
contact lies within its ball. What isn't proved is refused. Likewise a chain of lens or strip collapses may carry an
edge's geometry at most twice the coincidence of the edges it joins in total
(`BooleanRefusal::CollapsedPastResolution`).

There is no angle tolerance (changed 11-26, 01 §4.2: 04 row 42 read as "no angle tolerance at all").
Coincidence angles come from accuracy divided by size. The 20°, 25° and 3° literals become named,
documented constants in `consts`, and feature thresholds become explicit parameters of the operations
that use them: they are algorithm thresholds, not tolerances.

### 3.1 Every use of "tolerance", classified

| Today | Is | Becomes |
|---|---|---|
| `Vertex.tolerance`, `Edge.tolerance`, `Face.tolerance` | accuracy (also misused as resolution where read as "zone") | `accuracy: Accuracy` |
| `Brep.tolerance` (body zone) | resolution, used as an accuracy floor | removed from the body; the resolution is the document's, and the body keeps only a stamp of it (01 C7). An imported entity that cannot be measured keeps the file's value as a `Basis::Stated` accuracy. |
| record `Brep.tolerance` ("XSectTol3d") | ambiguous (D8) | the `Record` stores the body's resolution stamp; the pin-record converter reads the pin's value |
| `Tolerances::zone_tol_3d`, `contact_tol_3d`, `context_zone_tol_3d` | resolution | `Document::resolution` |
| `coincidence_tol_3d` | the larger of resolution and accuracies | `num::coincident(res, acc1, acc2)`, through the `num::tol` helpers |
| `xsect_tol_3d_from_zones` | the gap allowed at an intersection: the sum of the accuracies | `acc1 + acc2`, named at its use |
| `approx_tol_3d` (zone / 2) | a fitting budget | an explicit `budget: Length` argument to fitters, derived from the accuracy being certified |
| `fit_tolerance` (`k/topology/edgeuse/p3.rs:426`) | a fitting budget (D7) | `budget = acc_e + acc_f − G` per research 34/35 |
| `ang_tol_deg` | angle threshold | no angle tolerance: operation parameters and named constants (01 §4.2) |
| `tol_gap_gain` 1.1 | a margin on a *sample* | deleted: a bound needs no margin |
| `model_size_estimate`, size table | resolution policy | the rule that picks the size class at `Document` creation (01 §4.3) |
| `large_small_size_ratio` | validity limit (Test 82) | `num::consts::MAX_ACCURACY_RATIO`: a validity limit for results of our own operations, a warning on imports (§6) |
| search distances (stitch's sewing tolerance, pick radii, nearest-point windows) | how far a search looks | `num::SearchRadius`, which cannot be passed as a coincidence length (research 60 T5) |
| `EFF_ZERO`, `scaled_zero`, `EFF_ZERO_PARAM` | numeric zeros | `num::EPS_LEN`, `EPS_REL`, `EPS_PARAM` (07 §6), not tolerances |
| `map_to_1d` | resolution in parameter space | `num::ParamTol`, from a resolution and a derivative bound |
| `blend_net_tolerance` | an evaluation switch | an argument choosing definition or net |
| gaps (`max_edge_face_gap` etc.) | measurements | diagnostics only; a proved gap is a bound in a `Cert` |

## 4. How two bodies combine (JUDGED)

Today a Boolean result takes the larger body tolerance, and the coarse operand is lowered
(`matched_tolerances`).

In solidcorex there is no body tolerance to combine:

1. **The operation's resolution** is the document's, one value for the whole operation, so both
   operands are judged alike. Changed 11-26: it is not computed from the operands' sizes. Operands
   stamped with a different resolution are refused (`ResolutionMismatch`) until `rebase` re-evaluates
   them (01 C7).
2. **Each entity keeps its accuracy.** Entities that survive unchanged keep their accuracy and their
   `Arc` (research 51).
3. **New entities** (intersection edges, split faces) take the accuracy of their certificate.
4. **Imported operands with stated values** larger than the document's resolution keep them as
   `Stated` accuracies. An accuracy past the resolution gives `Warning::AccuracyPastResolution`, never
   a refusal. On an imported operand, a ratio past `MAX_ACCURACY_RATIO` is a warning too; the ratio is
   a validity limit only for results of our own operations (§6). The coarse operand is never lowered
   or raised.
5. **The result's stamp** is the document's.

Alternative: keep "larger of the two", for fidelity. Rejected, because it makes a fine part coarser
by touching a coarse one, which is exactly the history dependence of research 33.

## 5. What a certificate is, as data (JUDGED)

A certificate is a stored claim, its bound, and what the claim depends on:

```rust
// in scx-num (changed 11-26, 01 §4.1 and §10.1 item 5), so layers 2 and 3 can produce them;
// the bound arithmetic is in num and geomq
pub struct Cert {
    pub claim: Claim,          // what is bounded
    pub bound: Length,         // proved: true distance <= bound, rounding included
    pub method: Method,        // Interval, Bernstein, Taylor, Krawczyk (no Exact; see below) (definitions doc §4.2)
    pub reads: Reads,          // the entity versions it was computed from
}

pub enum Claim {
    PcurveOnSurface { edge_use: EdgeUseId },        // |S(p(t)) - C(t)|
    CurveToIntersection { edge: EdgeId },           // delta: C within delta of S1 ∩ S2
    CurveOnSurfaces { edge: EdgeId },               // C within this of S1 and of S2, a contact (PF816)
    NetToDefinition { face: FaceId },               // epsilon of a procedural face
    EndsAtVertex { edge: EdgeId, end: End },
    Outward,                                        // a predicate: valid and facing out
}
```

- Changed 11-26 (01 §4.1). Where a `Cert` lives: on an edge, vertex or `EdgeUse` as a `Recorded`
  (`Option<Recorded>`, `None` meaning within the resolution stamp), and, for a surface's accuracy, per
  span in the procedural kind's payload in `scx-curve` (`Procedural`), never in a side table.
- `reads` names the inputs (curve, surface, vertex positions) by entity id. Because a changed entity
  is a new entity in a `Draft`, a certificate can never outlive its inputs.
- An edge's or vertex's accuracy is its `Recorded::acc`. A face's accuracy is derived (the maximum of
  its surface's span bounds over its uv box and its uses' pcurve bounds; 12-08, research 98: not its
  edges' or vertices' own records), a face cell and never stored. Nothing is set by hand except on import.
- Exact kinds carry no accuracy and no runtime proof (01 §4.1; this replaces "`Method::Exact` and
  bound 0").
- As built in `scx-num::cert` (11-26, 01 §10.1 item 5; for owner review). The ids in the sketch
  above are defined two layers up, so:
  - `Claim` names what is bounded, not whose. Its variants are `PcurveOnSurface`,
    `CurveToIntersection`, `CurveOnSurfaces`, `NetToDefinition`, `EndsAtVertex(EdgeEnd)` and
    `Outward`. `CurveOnSurfaces` (row `PF816`) is a tangent section's: within the bound of each
    surface, and nothing about where they cross. Changed 12-05 (row `PF1001`, for review): it is
    also the claim of a rib that is tangent at one end and crosses transversally elsewhere (a
    round's rib that closes on a face it touches there). Toward that end the crossing is
    ill-conditioned, so the rib claims the same over its whole length: within the bound of each
    surface, and nothing about how far the true crossing is from it. The owner is
    wherever the `Recorded` is stored.
  - `Reads` holds at most four opaque `u64` keys, which the body layer assigns.
  - `Method` is `Interval`, `Bernstein`, `Taylor` or `Krawczyk`. There is no `Exact`, per the
    bullet above; the code comment in the sketch still lists it.
- An operation declares what it preserves: a rigid move keeps every `Cert`, a uniform scale
  multiplies bounds, an affine map multiplies them by its largest singular value (01 §2.4), and a
  Boolean keeps those of untouched faces.

Today's analogues: the definitions doc §4.1 (ε for nets), `Verdict` (`k/geom/certified.rs:56`),
ops' `Outward` keyed by settings (`ops/body.rs:62-100`), and `TrimCoverRaises`.

## 6. When a raise is legitimate (JUDGED)

A raise is an increase of an entity's accuracy after it was set. It is legitimate only when:

1. **The data is imported**, not constructed by solidcorex.
2. **The gap is enclosed**, not sampled. A bound comes from an interval, Bernstein or Taylor
   enclosure.
3. **The tube stays clear.** The raised tube or ball reaches no entity it does not bound (spec §8,
   invariant 7). Changed 11-27 (research 60 E1): a raise past `MAX_ACCURACY_RATIO` is still made and
   recorded, with a warning. A real healed import needs it: CTC-05 needs 2.05e-2 at a 1e-5
   resolution, a ratio of 2050. The ratio stays a validity limit for results of our own
   operations.
   What an operation carries over from its input is not its own result: see "Old faults in an
   edit's check" below.
   An edge of an imported solid is raised by at most a fiftieth of the body's size, and past a
   thousandth only where the faces come together there, they and their edges are longer than the gap,
   and the check of the body is clean; a warning names the gap (#3236). The faces come together where
   beside each of five points of the edge a point is found within the zone of both their surfaces, a
   spline patch taken only as far as it goes. How far off that joint lies is another length than the
   gap: it may be as far as the line where two square walls at the limit meet. It says nothing of a
   spline between the five points. Only a round that runs smoothly into a side found flat there by its sag needs no joint, and may
   stand off it by at most half its radius.
   Farther off, or in a sheet past a thousandth, the body is refused by name.
   A seam drawn off its wall (a line between two uses on one surface, past the zone from it) bounds no
   material, and is laid on the wall at the same place round it (PF13126). Its ends stay at the rims'
   vertices, which record how far off them it ends; the report names the gap as the file has it. A
   vertex that only such edges end at, and no face names as a point, is laid on the wall with them.
   A seam without the room for the move stays as drawn, with its gap recorded: one no longer than twice
   its gap; one whose line on the wall is not proved, each way, to be no farther from the line as drawn
   than the gap and the zone; one with another edge of the body, or a point that bounds a face, nearer than twice the move
   to the line as drawn or to the new one; one with a neighbour that leaves their corner at under 45
   degrees, whose turning there is not proved small, that is not proved to meet the moved line at most
   once there, for the line may start beside the corner, or that comes near the two lines again past
   it; and one that ends that near a pole and not at it. What surface the other edge's face lies on is not
   asked: two that are not proved the same may be so. Two seams that are both to be laid from one corner
   are also compared as laid, before any is moved: where the two are not proved to leave each other there
   and meet nowhere else, both stay.
   How far a circle's image round a wall is from the circle is a closed form; any other use's bound comes
   from a search that may end a 64th of the zone past the gap. A bound that ends just past its edge's
   record stays the use's accuracy, which its readers measure against, and its certificate states a closer
   one where that is proved: an image at the circle's feet is as far from it as the wall is, and any other
   is searched against the record. The face's accuracy reads the certificate. A use not proved within its
   edge's record is the face's accuracy: nothing tells the search's width from a gap.
4. **It is recorded** as a `Raise { entity, before, after, cert }` in the body's import report, and
   in the `Record` when the body is written back.

Every other raise is a **defect** (the construction's certificate was wrong) or a **refusal** (the
input cannot be built within its budget). In particular:

- **Creating a pcurve never raises.** It is fitted to its budget, as in design T (research 35).
- **The tree build and the validity check never write** (spec invariant 11).
- **Healing may shrink an accuracy** only to a proved bound. The shrink is recorded like a raise.
- **A new entity inside an input's ball is not a raise** (research 60 T4, as changed by review-60).
  A new entity's accuracy is set when it is made, so it is never raised. When it does not exceed the
  input accuracies it lies within, no accuracy was lost: there is no `AccuracyPastResolution`
  warning, and its basis is `Measured`, the containment test being the measurement. It is not
  `Stated`, which would claim an importer stated it.

**Old faults in an edit's check** (PF12554, issue #3221, 12-30). The check of a step that is given
the body before it (`check_edit`, `check_since`, `check_feature`) lists apart, as a warning
(`Findings::carried`), what that body had already. A fault is carried only where the body before, asked
the same question, has the same fault at the same place: a record past the ratio limit on an edge
(`WideEdge`) or vertex (`WideVertex`), an edge whose record bridges its curve's end (`LooseEdge`), and a
curve's shape (`CurveShape`). The step left the edge or vertex alone, or only trimmed the edge, and left
it no wider:

- an edge runs on the same curve over the same stretch or a part of it, between faces on the same
  surfaces, with a record no wider, and the edge before has the same finding, by its own record, basis and
  ends. Each end answers for itself: an end only the edge's record bridges now was bridged there before.
  At an end the step made, the curve may stand off its vertex only square to itself, by no more than the
  old record: the corner lies on the faces, and the curve is off them. A gap along the curve past the
  zone is the step's;
- a vertex has the same point and a record no wider, had the finding before, and only such edges end at it;
- a curve's shape: the edge before, read with its own faces over the stretch in use now, fails first at the
  same test and parameter, and fails over its own stretch.

What the step wrote excuses nothing: a record it made or raised gives no allowance here. Where the body
before cannot be asked within the budget, the finding stays the step's.

All else stays a definite finding: a new fault, a wider one, a vertex the step made past its limit
(also where it lies on a loose edge), an edge past the limit that the step fitted, or one it ran along,
so that one of its faces is another. The gaps of a trimmed edge are searched again as every changed
edge's are. `check` alone, without the body before, lists all of it as findings, as before.

A Boolean measures each piece of an edge past the limit again. Where the piece is proved to need less
than the limit, and where the rewritten body finishes, that is its record, and the old figure is gone: an
edge that leaves its face over one stretch leaves no wide piece once the stretch is cut away. No record
goes up by this.

## 7. Migration (JUDGED)

Changed 11-26. The old text staged this as steps B to K over solidcore, each keeping its goldens
green. 01 v2 has no such steps: solidcorex is written with the model, and the order of work is 01 §10.
What each old step's work becomes:

### 7.1 Types and constants (was step B): 01 §10.1 items 1 to 3 and 5, step 1

- `Length`, `Accuracy`, `Resolution`, `ParamTol` are `Copy` newtypes with private fields and the
  arithmetic each needs, with no arithmetic between `Accuracy` and `Resolution` except through
  `coincident(res, a, b) -> Length`. `AngleTol` is removed (01 §4.2); angle values are plain `f64` radians (01 §4.2).
- `num::consts`, holding one definition of each of `ZONE_DEFAULT`, `EPS_LEN`, `EPS_REL`,
  `EPS_PARAM` and `MAX_ACCURACY_RATIO`. The six literal zone copies (07 §6) are replaced by
  references to it.
- `num::tol::zone_for_size(size)`: today's `size_estimate_to_zone_tol_3d`, unchanged in value. It is
  the rule that picks the size class at `Document` creation, not a per-operation call.
- The `Tolerances` struct is retired for `Resolution` plus named constants, and the `tol.rs` free
  functions are re-expressed over `Resolution` and `Accuracy` (01 §10.1 item 1, §12 item 1). It
  survives only in the difftest facade, because 04 (11-26, "Tolerance functions take a `Tolerances`
  value") was made for the difftest era. It is not "the first piece of `Settings`".
- `Cert`, `Claim`, `Method`, `Basis` and `Recorded` move into `scx-num` (01 §10.1 item 5).

### 7.2 What waits for its layer

- **Bound routines** (was step C): `scx-surface`, step 2 for closed forms, step 5 for fitting with
  per-span certificates and B-spline SSI.
- **Entities with accuracy** (was steps E and K): `scx-brep` is built without a body tolerance and with
  recorded accuracies from the start (step 3). There is no later step that removes `Brep.tolerance`.
- **Fit-to-budget trims** (research 35): step 5. Design T's 40 refusals are settled by 04 (11-26): an
  operation that cannot meet the default accuracy succeeds and records the accuracy it reached.
- **`tol_gap_gain`, the tree-build raise and the sampled growth paths** (was step D): not ported.
  Trees are pure cells that never write the body (01 §3.2, §11.1), so there is nothing to delete.
- **The Boolean's combination** (§4): step 7, with `scx-boolean` in full. The operands' resolution
  stamps must agree (01 C7).

Research 31 estimated 100 to 150 sites in about 60 files for the old step-K changes. Those are
rewritten, not edited, in solidcorex.

## 8. What results would move (from existing measurements only)

Changed 11-26: these are differences from the pin, which the difftest records on purpose (02 §3). Rows
that named an old step now name the v2 equivalent.

| Change | Measured effect | Source |
|---|---|---|
| §7.1 types and constants (01 §10.1) | none: same values, same order | by construction |
| Default 1e-5 bodies under the accuracy/resolution split | none expected: resolution default equals today's zone | research 31 |
| Imports with non-default stated tolerance | may move; not measured | research 31 |
| Remove the tree build's step 2 (corner weld and 2 × gap raise) | 54 golden rows in 7 units (80 on a current main, 04 §5) | research 45 |
| Fit-to-budget trims (design T) | refuses 40 trims that main builds; 3.3× main's time; area up to 2.2e-6 relative, volume 1.8e-9; goldens: `edgeuse_p3` 72 changed, 3 broken; `face_p3` 62 changed, 4 broken; `mass.integrator` 32 changed with status 0→1001 | research 35 |
| Exact record round trip (frames copied, radians, no max(own, body)) | today only 22% of 474 exports keep mass bit-identical; 154 never settle within 6 trips; the fins body is off by 5e-7 | research 39 |
| Keeping certificates (no re-proof) | no result; removes the 19.4 s (38%) of wall time in the certified bound, of which 22.6% repeats identical inputs | research 47 |
| Unfusing the 19 evaluation `mul_add` sites | one rounding at those sites; not measured | 07 §7 |

---

## Questions for the owner

Answered or overtaken 11-26 (04 section 1 and 01 §12); open ones are marked.

1. **Refusals of design T.** Answered (04, 11-26): the operation succeeds and records the accuracy it
   reached. A fallback accuracy past the resolution warns and never refuses.
2. **Body tolerance.** Answered (04, 11-26): one resolution per document. Each `Brep` carries a check
   stamp of it, which is not a per-body tolerance (01 §12 item 5, C7). For the owner's review.
3. **Angle tolerance.** Answered by 01 §12 item 4, for the owner's review: there is none at all, and
   feature thresholds are operation parameters. Open if the owner meant "no per-body angle tolerance"
   only (04 §6).
4. **Combining bodies.** Answered: the resolution is the document's, not taken from operand sizes
   (§4, 01 §4.3).
5. **Recorded raises.** Open: record raises in the stored `Record` (a format change), or only in the
   import report?
6. **Healing.** Open: may healing shrink an accuracy at all? Today `Fix_TolSizes` does; the model allows
   it only to a proved bound.
7. **Step D first.** Moot: the tree build's raise is not ported (§7.2).
