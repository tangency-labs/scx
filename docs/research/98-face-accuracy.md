# 98. Face accuracy: the face's own geometry only (PF2329)

Status: 12-08, design for review (builder face-accuracy-1). Not ruled; sent to main for a ruling before code. Pin: ba1011fe0d.
Row PF2329 (tier P). Blocks PF2256 (shell/26766, the saddle-junction end, WIP
`area-ssi-field-3-2` ddf90f160). Follows the 12-08 PF2256 ruling: "a Sampled edge miss stays on
the edge record, not folded into face accuracy ... readers needing the miss read the edge."

## 1. Where things stand

- `scx_brep::query::face_accuracy` (read through `Face::accuracy` and `Face::bounding_box`) is
  the largest of three things over the face's uses:
  1. the use's pcurve bound (`EdgeUse::bound`, claim `PcurveOnSurface`: `|S(p(t)) - C(t)|`);
  2. the use's edge's accuracy (`EdgeGeom::accuracy`: the curve against where its faces meet,
     an end miss, a sampled trace);
  3. that edge's two end vertices' accuracies.
- So one edge or vertex record loosens every test on every face it bounds, everywhere on the
  face. In shell/26766 the saddle end records e10 Sampled at 8.7e-3 (the traced hyperbola
  passes its vertex by 8.7 um); f5 takes 8.7e-3 as its accuracy, the Full check's face-pair
  reach for (f2, f5) grows to it, and the pair search grinds 515 s to `Undecided`.
- Docs say the same thing two ways. docs/01 §4.1 and research 54 §1 point 2 derive face
  accuracy from "the surface's certificate and its edges' and vertices' records"; research 54
  §3.2 then adds that "a test away from the boundary (box growth, interior classification)
  should read only the surface certificate; a test at the boundary reads the edge or vertex
  involved". The code took the first half. The surface-certificate term was never built
  (`face_accuracy` reads no `Procedural::bound`); see §6.
- scx-boolean already took one step the other way: PF1745 (12-07) reads a face's wider vertex
  accuracies only where the other entity comes within that vertex's coincidence
  (`contact::Parts`), and keeps `Face::accuracy` unchanged.

## 2. What the pin does (READ)

- A face's tolerance is a stored field (`Face::tolerance`, `m_sZoneTol3d`;
  `solidcore-kernel/src/topology.rs`), read by `SmFace::GetTolerance`
  (`topology/face/p2.rs::tolerance`).
- **Load.** `own_tolerances` (`solidcore-convert/src/brep.rs`) sets each face's to the
  **least** of its loops' edges' (and lone vertices') tolerances, capped by the body's zone.
  A face never starts above the body's tolerance, whatever its edges carry.
- **Raises.** `SmFace::SetTolerance` (`face/p3.rs::set_tolerance`) cascades **outward only**:
  a face raise raises its edges below it, an edge raise its vertices
  (`edge.rs::set_tolerance`). Nothing raises a face from an edge's own tolerance. The one
  route that raises a face from its boundary is `SmTol::UpdateObjectTolerance` with
  `check_gaps` (`geom/tol.rs::update_object_tolerance`): a measured **edge-to-face gap** (the
  edge curve off the face's surface, the pin's form of scx's pcurve bound) raises that face to
  `2.001 * gap`. Operand matching and heal write faces from the body's tolerance.
- **Edges read their faces, not the other way.** `ZoneTolWithFaces`: an edge's zone is
  max(own, B-rep, its faces'); the invariant is face <= edge <= vertex.
- **What a face's tolerance stands for at write.** CADIR's `face_tolerance`
  (`solidcore-cadir/src/write.rs`) writes max(body tolerance, the surface's own certified
  deviation: a procedural net's or offset sheet's bound, a screw sweep's). Edges do not enter.

So in the pin a face's tolerance is its surface's own deviation and the gap of its boundary
curves to its surface; an edge's miss (where two faces fail to meet, or where an edge ends off
its vertex) stays on the edge and its vertices.

## 3. The options

**(a1) Fold the pcurve bounds only.** `face_accuracy` = the largest `EdgeUse::bound` of the
face's uses. Edge and vertex records leave it. A reader that needs an edge's or a vertex's miss
(a test at the boundary) reads that record, through the coincidence rule it already uses for
two entities: `coincidence(acc(face), acc(edge))`. Still derived, still a face cell; no
record, codec or `Draft` change.

**(a1e) Fold only the part of a pcurve bound its edge does not hold.** As (a1), but a use's
bound is skipped where its edge's recorded accuracy is at least as large: the use's image
`S(p(t))` is then inside the edge's own tube about `C(t)`, so a reader at that edge already
reaches it through the edge's record. Found by the census (§7): scx's pcurve fitter aims at
`zone/2 + rec`, `rec` the edge's accuracy (`scx_brep::pcurve`, `Target`), the pin's own aim
(`SmTol::GetApproxTol3d = .5 * GetZoneTol3d` of the edge), so under (a1) an edge's miss still
reaches the face through a pcurve fitted loosely inside it.

**(a2) An own-accuracy field on `FaceRecord`.** `FaceRecord::accuracy: Option<Arc<Recorded>>`,
written by the ops that make or edit faces (as the pin's `SetTolerance`), read in O(1);
`scx-record` stores it.

## 4. The pick: (a1), with the end miss kept out of the pcurve aim

Measured (§7): (a1) moves no t_rig line and improves 8 boolean pin-test calls, but leaves f5
at 2.90e-3 (PF2256 still exhausts). (a1e) builds PF2256 but moves t_rig
booleans/21687-insert-intersect-chamfered-block-corner #7 from built truth to `unsupported
nurbs` (deterministic, three runs): faces whose 4e-5 pcurves sit inside 4e-5 edges drop to
the resolution, and a boolean reader there needs the boundary's bound. So (a1e) needs reader
work first and is not taken now.

The pick is two pieces, each small:
1. **`face_accuracy` = (a1)**, the uses' pcurve bounds only (this row, scx-brep).
2. **An edge's end miss does not loosen its pcurve fit.** The fitter's aim
   `zone/2 + rec` (the pin's own aim, edge tolerance) is right for a record that bounds the
   curve off the surfaces (`CurveToIntersection`, `CurveOnSurfaces`, a traced span's
   sampled gap); it is wrong for a record that only says where the curve ends against its
   vertex (`EndsAtVertex`; the saddle end's `Sampled { SaddleReach }`, whose curve is a traced
   section lying on both surfaces). Measured on ddf90f160 + (a1) with the aim taking no record
   for `SaddleReach`: shell/26766 **built truth**, call 21 s, check 11 s warned, 0 fail
   (was 515 s, `offset_exhausted`); f5 9.06e-6. How the fitter tells the two kinds apart is the
   ruling asked for: (i) the saddle end records its miss with an end claim (a `Basis` that
   carries `EndsAtVertex`, or the miss on the vertex record, as the pin raises a vertex for a
   vertex-edge gap) and the fitter skips end claims; or (ii) the fitter matches the Owed kind
   (narrow, but a list to keep). (i) is the honest one; it is ssi-field-3's code (PF2256).

Why not the others:
- It is the pin's rule in scx's form: a face never takes its edges' or vertices' tolerances
  (outward-only cascade, least-of-edges at load); it takes its boundary's gap to its surface,
  as the pin's `update_object_tolerance` raises a face by an edge-to-face gap.
- It keeps docs/01 C4 and research 54's "derived, never stored": no record, codec or writer
  change for faces.
- (a1e) regresses 21687 today (above); revisit after the boundary readers read edges (slice 3).
- (a2) would store what (a1) derives, plus whatever each writer chose to add: one more place
  for an op to raise a tolerance, the pin habit scx's model was built to avoid. Its only gain,
  O(1) reads, is small: `face_accuracy` is linear in uses.

## 5. Adversarial review (against the pick)

1. **A boundary test that today passes only because the face carries the edge's miss.** A
   vertex 8.7 um off a face's surface, tested against the face alone, was within the face's
   reach and now is not. Where the reader passes the vertex's (or edge's) own accuracy as the
   second term, `coincidence(face, vertex)` still reaches 8.7 um: unchanged. Where it passes
   `None` (a point treated as exact, a box), it narrows. Answer: those sites are the slices'
   worklist (§7); each one that reads a boundary entity is changed to pass that entity's
   record, not the face's widened value. Census below says how many lines move.
2. **Face boxes shrink.** A face box grown only by pcurve bounds may no longer hold an edge
   of the face whose curve sits off the surface by its edge accuracy (the edge's own box is
   grown by it, `edge_box`). A broad phase that finds edges through face boxes could miss one.
   Answer: the pcurve bound is the edge curve's distance to this face's surface, so an edge
   curve is inside its face's box grown by the use bound, by construction; only a vertex
   whose accuracy exceeds its edges' falls out. Any reader that boxes a face to find vertices
   must grow by the vertex's accuracy (as `vertex_box` already does). Checked per site.
3. **A fitted surface's own deviation is not in face accuracy at all**, under either the
   current code or (a1): the procedural `bound` is read by the net readers (`read_as`,
   `net_over`), not through `Face::accuracy`. (a1) does not make this worse, but some face
   accuracy today may be accidentally covering a surface deviation through edges that carry
   it (offset faces whose edges record the fit's gap). Answer: the census shows which faces
   change and whether those are procedural; adding the surface term is a separate row (§6),
   not hidden in this one.
4. **Piece 2 is a special case in the fitter.** Taking the edge's record out of the aim only
   for end claims adds a distinction the fitter did not make, and the pin fits to the edge's
   tolerance whatever it stands for. Answer: the pin's face never reads the pcurve's gap
   (least-of-edges at load), so the pin's aim costs its faces nothing; scx's (a1) face does
   read it, so the aim must not import a miss that is not a distance from the surface. A
   tighter aim costs fit spans on those edges only (none measured beyond 26766: not measured
   corpus-wide). If (i) is ruled, the fitter reads the claim, not a list of Owed kinds.
5. **(a1) still lets one coarse pcurve loosen the whole face.** True, and so does the pin's
   2.001 x gap raise. Per-region accuracy is the further step (research 54 §3.2 "edge
   accuracies near the boundary"); not needed for parity.
6. **Moved results.** Narrower reaches can turn a pair decided coincident into a crossing, a
   point on a face into one off it, or a clean Full check into a finding. The census is the
   measure; every moved line is checked against truth or the pin before it lands.

## 6. Not in this row

- The surface-certificate term (docs/01 §4.1 says face accuracy includes the surface's span
  bounds over the uv box; the code never did). It would raise accuracy on procedural faces and
  move cases the other way; a separate row if wanted.

## 7. Census (MEASURED)

Side-channel only (never committed): `face_accuracy` computed both ways on main 103dd1188e,
logging each read where they differ, and the (a1) value used (`SCX_FACC_A1`); count files
then blessed and diffed. 12-08.

- **Readers.** About 35 `Face::accuracy` sites and about 50 face-box sites (`Face::bounding_box`)
  in 15 crates (grep; the slices take the exact list from the compiler). The largest groups:
  scx-bodyq (point on face, picks, rays, measure: 16), scx-boolean (pair reach, classify,
  boxes: 20), scx-check (cross, clearance: 4), scx-blend (room, crease, free_cap, carry_on,
  crease_ring: 9).
- **How often the value changes ((a1)).** t_rig: 32,575 reads differ,
  17,964 by more than 2x, 358 where the old value is over 1e-4 mm; the largest 9.56e-3 ->
  3.35e-5. Most differences are vertex merges at rounding (4.0000000007e-5 -> 4e-5). Count-file
  suites: 133,482 reads differ, 63,154 by more than 2x, 2,942 over 1e-4.
- **Moved lines (the census).**
  - t_rig (1,027 cases): **no line moved**.
  - booleans corpus, blend_replay, fillets corpus, step/cadir/defeature replays: no line moved.
  - booleans pin tests: **8 calls failed -> built**, each `pin=built` with no `differs`
    (volumes within SAME of the pin): pt-1152cd4f, pt-53897758, pt-53cd07f8, pt-b77c32eb,
    pt-c74ec794, pt-debd1812 (builds owing ScxRetry), pt-e67fd527, pt-fa434d49.
    (12-08, slice 1 on main a25cf2e71: all 8 are already built there by other fixes, so slice 1
    moves none of them.)
  - offset_replay: issue460-rounded-box-r3-shell-in-2-closed stays truth, no longer owes
    RailBand (its sampled band read is no longer reached).
  - fillets pin tests: **not measured**: killed by the 16G lane's memory cap twice (also
    with fewer workers); left to the slice's CI run.
  - Nothing moved worse. Slow-listed checks (rig_check_slow) were not run.
- **PF2256 (shell/26766 on ddf90f160 with (a1)).** f5's accuracy goes 8.65e-3 -> **2.90e-3**,
  not to the resolution: e10's pcurve on f5 is certified at 2.90e-3 (`PcurveOnSurface`),
  because the pcurve fitter aims at `zone/2 + rec` where `rec` is the edge's recorded
  accuracy (`scx_brep::pcurve`, `Target`, `aim = t.zone / 2.0 + t.rec`). The edge's end miss
  leaks into its pcurve bound and through it into the face. The call still ends
  `offset_exhausted`, 416 s (515 s before). So (a1) alone does not unblock PF2256; §8 slice 2
  is needed.
- **The two follow-ups on ddf90f160** (shell/26766 alone, `--light`, wall clock on a loaded
  host, not instruction counts):
  - (a1) + the fitter aim taking no `SaddleReach` record: built truth, 32.5 s (call 21 s,
    check 11 s, 1 warned, 0 fail); f5 9.06e-6.
  - (a1e): built truth, 59.8 s (call 39 s, check 20 s, 1 warned, 0 fail).
- **(a1e) on main, t_rig:** one line worse, booleans/21687 #7 built -> `unsupported nurbs`,
  reproduced three times (base and (a1) build it). The other suites were not run for (a1e)
  (the run died in the 14:49 OOM).

## 8. Slices

Each slice measured (count files blessed and diffed; op cost on the moved cases; PF2256's case
before/after) and through CI once.

1. **`face_accuracy` = (a1)** in `scx_brep::query` (one function; doc comments of
   `Face::accuracy`, the `record.rs` module doc, docs/01 §4.1 and research 54 §1 point 2
   amended to say what the face takes). Tests: a face whose edge and vertex carry large
   records and whose pcurves are tight reads its pcurve-only accuracy; a pcurve bound still
   reaches the face; the face box holds each edge curve grown by the edge's own accuracy. The 8
   boolean pin-test calls and the offset_replay line re-blessed, volumes checked against the
   pin; fillets pin tests on CI.
2. **End misses out of the pcurve aim** (§4 piece 2), after the ruling on (i)/(ii); with
   ssi-field-3 if (i), since the record is written in its saddle end. Test: shell/26766 builds
   truth, Full check with no failing finding; a traced-span record still loosens the aim
   (negative test).
3. **Boundary readers that pass `None` for a boundary entity** (adversarial 1, 2): the sites
   that test a vertex or edge of the face against the face alone, or find boundary entities
   through the face box, read that entity's record instead; then (a1e) can be re-measured
   (21687 is its test). Only sites a moved line or a test shows; each with a negative test.
4. **Open, for a ruling only if wanted:** the surface-certificate term (§6).

**Slice 1 as built, after CI (12-08).** Narrowing `Face::accuracy` alone broke readers that
place a point against a face as a whole, boundary included (the pf48_49 unions, where an
edge 0.005 and corner vertex 0.01 records must reach the face; the cross check's allowed
depth; the crease net's volume bound, whose certified record rides on the rim edges). So
slice 1 also adds `Face::rim_accuracy` (the face's accuracy and its edges' and end vertices'
records, the old face value) and the face box grows by it. Readers moved to it: scx-bodyq
`on`, `project`, `rays`, `measure`, `tight`, `still`; scx-boolean `classify` (piece reach),
`contact` (Parts::accuracy), `faceface` (net rim foot), `pinch`; scx-check `cross` (pair
reach). They behave as before. What reads the narrow value: the pcurve fitter (slice 2) and
the offset rail band (issue460). Moving each whole-face reader onto the named boundary
entity's record is item 3 (slice 3), one site at a time with a negative test.
