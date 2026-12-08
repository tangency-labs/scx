# 97. Procedural surfaces as first-class faces (AR-1)

Status: 12-08, design for review (builder ar1-procedural-1). Not ruled. Pin: ba1011fe0d.
Group G-A of `coord/notes/arch-analysis-tasks.md` (findings 1-4, 11, O1, O8). Extends research
77 row 225 as amended 11-28 (one `Surface::Procedural` arm, per-span certified bounds, decided
per call); nothing here reverses it. Curves stay as row 225 rules (AR-2 is separate).

## 1. Where things stand (main e71a7d5d, with AR-6)

- **One net per surface, shared.** AR-6 (slice 1) made `Procedural::net` an `Arc`: an offset,
  in-volume or blend surface holds its definition's own fitted net, and `read_as`,
  `Surface::exact`, `spline_pcurve`, the tess form, the check's asks and the strip sites clone
  the `Arc`, not the net.
- **One bound per surface, C0 only.** `Procedural::bound` is one scalar: the largest gap
  `sup |F - N|` over the whole net (the fit's largest cell bound, or the rounding of a
  closed-form net). The fit (`approximate`) already computes a bound per cell and drops all
  but the maximum.
- **Readers.** Three kinds today:
  1. *Definition readers*: `Procedural::point/jet/eval`, and `Patch::jet` (PF1739: a dual of a
     dual of intervals over the definition, so certified C2 enclosures exist already, at the
     definition's cost: an offset's `Ser<f64, 7>` series is the costly one).
  2. *Net-with-C0-bound readers*: `read_as` (every curve/face intersector reached through it),
     `net_over` (hulls, boxes, inversion, tess form, thicken's swept nets), `gap` (NetPad),
     the check's asks of a revolution or extrusion (PF1620), `spline_pcurve` (PF1217: uv from
     the net where the bound is under the aim).
  3. *`exact_net`-only readers* (finding 4): they need the surface's own partials or normals,
     so they take only a blend (whose points are its net) and refuse or skip the other six
     kinds: `normal_angle` (pole cones, the tess angle bound, O8), tess `grid` poles
     (`is_own_net`), bodyq `net_use` (along, continuity), `fit_pcurve`'s pole handling,
     `open_end`, blend `leave`/`insert` (four sites), mass `enclose`, `delete/rebuild`,
     `brep::pcurve` (one site), `extend/sides`, `offset::folded`.
- **Refusers.** General SSI refuses any procedural operand up front (`SsiError::Procedural`,
  scx-ssi general/mod.rs: "no patch enclosure reads a procedural surface's net yet");
  `replace_faces` refuses a procedural face to replace or around a touched edge
  (`ReplaceUnsupported::Procedural`, two sites in `plan`).
- **Strip sites** (finding 3): five places turn a procedural face into `Surface::Nurbs` of its
  net and the definition is lost for every later step: scx-offset `meets` (`Meet::Net`),
  `read_nets`, `thicken` (swept nets), scx-local `motion` (an offset face moved), `draft/wall`
  (the DraftWall as its net). After AR-6 they no longer copy the net, but they still drop
  the definition, so later readers lose the bound's meaning (they treat a fit as exact
  geometry) and saved bodies hold fitted nets.

## 2. The design

### 2.1 Per-span bounds, C0 and C1, next to `Procedural::bound`

`Procedural` keeps, beside its net, a `SpanBounds`: for every knot cell `(i, j)` of the net,
`c0[i, j] >= sup |F - N|` and `c1[i, j] >= max(sup |F_u - N_u|, sup |F_v - N_v|)` over the
cell, both certified (outward rounding). `Procedural::bound` stays the maximum of `c0` (no
caller changes). New calls:

- `bound_over(uv) -> (c0, c1)`: the maximum over the cells `uv` meets. `net_over` returns this
  `c0` instead of the global one, so a read of a small face box on a large net takes its own
  cells' bound.
- `normal_over_net(uv)`: the net's normal box widened by the C1 gap,
  `|F_u x F_v - N_u x N_v| <= c1 (|N_u| + |N_v|) + c1^2`, enclosed over the box.

Where each bound comes from:

| Definition | c0 (today: one scalar) | c1 (new) |
|---|---|---|
| Revolution, Extrusion (closed-form net) | the control data's rounding, research 75 §13.27 | the same rounding pushed through the derivative: a B-spline's `N_u` is a spline of the differences `p (P_{i+1} - P_i) / (t_{i+p+1} - t_{i+1})`, so `c1 <= 2 p delta / h_min` per cell plus the weight term (`eps / (1 - eps)` on the derivative's own spread). No new evaluation: closed form. |
| Blend | 0 for the surface's own points (it is its net) | 0 |
| Screw sweep | rounding plus `Screw::approx` | rounding as above plus the derivative of the station gap: the screw's lift and law are enclosed per span already (`Screw::approx`'s interval jets carry the first partials) |
| Path sweep, DraftWall, InVolume, Offset (FT7 fits) | the fit's per-cell certificate, kept (today the max is taken and the cells dropped) | from the same enclosures the cell certificate already makes: `approximate`'s cell bound encloses `g = F - S` with `F`'s partials to order 3 over the box (`SurfaceFn::partials_over`) and `S`'s by `partials_over_piece`; `g_u = F_u - S_u` over the box is one subtraction of enclosures it holds. So `c1` costs one extra norm per cell, no extra evaluation. |

Soundness: `c1` over a cell is an enclosure of `g_u`, `g_v` over the whole cell, so any reader
that takes a sub-box of the cell is covered. A cell's enclosure is not tight (interval
overestimation of `F_u - S_u` where both are large); it is an upper bound and may be loose,
which only makes a reader decline more often, never wrongly accept.

### 2.2 Which readers switch, and to what

1. **`exact_net`-only readers** read the net with `bound_over`'s `(c0, c1)` where `c1` is
   finite, instead of refusing: `normal_angle` (cone widened by the C1 normal gap: an angle of
   `asin(gap / |N|)` added outward, `|N|` from the cone's own `m`), tess `grid` poles and the
   tess angle bound (O8, the same cone), bodyq `net_use` (along, convexity read on the net's
   normal widened), `gap`'s pole handling. A blend keeps `(0, 0)`, so its answers do not move.
   One shared reader in scx-surface (`Procedural::net_read(uv) -> NetRead { net, c0, c1 }`) so
   the widening is written once.
2. **General SSI** takes a procedural operand through `read_as` with its `c0` (as every curve
   intersector does), instead of refusing up front. The traced curve lies within `c0` of the
   definition's; the tangency proofs (transversality of `N_a x N_b`) read normals widened by
   `c1` (the same `normal_over_net`). Where `c0` is over the zone the operand is still refused,
   now with the bound in the refusal. This is the PS18 boolean half.
3. **`Patch::jet`** keeps reading the definition (PF1739): it is the certified C2 reader and
   the one the seed solves need. It switches to the net plus bounds only where a caller asks for
   first partials (`jet1`) and the cell's `c1` is under the caller's aim: half the cost of a
   definition jet on an offset (the `Ser<f64, 7>` series), measured per call before it lands.
4. **`spline_pcurve`** (PF1217, done) reads the net for uv where `c0 < within`; it moves to
   `bound_over` so the per-span bound decides, not the global one. No route change.
5. **`replace_faces`** keeps a procedural face: a kept neighbour is read through `read_as`
   (`c0` added to the meet's reach); a replaced procedural face is offset/moved as its
   definition (an offset of an offset folds, `Offset::new`), never stripped. Extension past
   the net's box is the definition's (`Procedural::eval` takes any uv in the domain); past the
   domain it stays refused as today (`ReplaceUnsupported::Procedural`, now only for that
   case).
6. **The 5 strip sites** keep the procedural face: `Meet::Net` carries the procedural surface
   (its net is shared, so no cost), and the readers after it read through 1-2 above. This needs
   AR-7's records for Extrusion/InVolume/DraftWall to save such bodies; until AR-7 lands a site
   whose result would not save keeps stripping (decided by the definition's kind up front).

### 2.3 What this does not change

- No new tolerances: every new acceptance is `c0 <= zone` / `c1`-widened cones, the zones the
  callers already use.
- No retries: each reader decides net-with-bounds vs definition vs refusal up front from the
  kind and the cell bounds.
- The fit's own cost (`approximate::decide` over `procedural::offset::Source`) is construction
  cost; per-span bounds do not reduce it (§4).

## 3. Order of slices, ranked by measured cost saved

**What the suites spend (measured 12-08, perf with LBR call graphs, branch tip of slice 1).**
The three suites the brief names barely touch procedural code:

- `t_offset_replay` (36.1G): 44% in the result check's `cross::run_pairs`, 8% in its edge gaps,
  nearly all on analytic faces (`Cone::eval` in intervals, `Surface::box_over`,
  `normal_angle_over`); under 1% in any procedural function.
- rig `shell/` (3.70T, 211 lines; the SD27 case 21299 is on the slow list and not run): the
  slowest cases are the 15513 thicken loft sheets (about 72 s each). On `-in-250`, 67% is the
  general SSI survey (`roots_deciding` over `loops::Iso`, `NurbsSurface::homogeneous`,
  `ders_basis`) inside the result check, on the fitted nets the thicken made; the offset's
  certified fit (`approximate::Certified<offset::Source>`) is 3.3%. Over the whole run
  (22 390 samples): the general SSI survey 27% (`Survey::examined`), the check's
  `cross::run_pairs` 23%, `Surface::along` on NURBS (`enclose::nurbs_along`) 22%, and the
  offset's certified fit 13% (`approximate::decide` over `offset::Source`, of which the
  source's own interval jets about 5%). The fit is the one procedural cost of size, and it is
  construction (PF1116, SD27, PF2212), which this design does not change.
- scx-offset `offset_` and `thicken_` tests (6.99T, 334 tests): not profiled yet.

So AR-1 as designed is mainly **capability** (six definition kinds stop being refused by the
`exact_net`-only readers, general SSI and `replace_faces`), and its speed effect on these
suites is small: reading through the net is already what `read_as` does, and the check's
SSI cost is the same whether the face is stripped or kept procedural (it reads the same net).
The measured cost on these suites sits in (a) the check's general SSI on dense fitted nets and
(b) the check's crossing and gap search on analytic faces: AR-4 and check perf, not AR-1. The
coordinator should weigh this before staffing AR-1 for speed.

Proposed order (each slice measured on the three suites, any case over 2% listed):

1. **AR-6** (done, slice 1): the net shared. Under 0.04% on all three suites (§5).
2. **Per-span C0** (`bound_over`; keep `approximate`'s cell bounds). Small; the payoff is reads
   of a face box that today exceed the zone on the global bound and fall back to the
   definition (or refuse). Count those fall-backs on the suites first; if none, fold it into 3.
3. **C1 per span + the shared `net_read`**, then the `exact_net`-only readers (finding 4, O8).
   Capability; and on offsets near a pole, `seam_angle` cones read the net instead of the
   definition's series (about 20% of PF1116's shells, docs/13).
4. **General SSI on procedural operands** (PS18), then **replace_faces** (PS5), then the
   **strip sites** (finding 3, after AR-7): capability.
5. Not in this design, but the largest procedural cost measured: the offset fit itself (13% of
   rig `shell/`). Certifying a fitted net's spans lazily, only where a query reads them (row
   225's "decided per call"), would cut it where faces read a small part of a wide net; it
   changes the construction rule, so it needs its own ruling (and PF2212's branch is first).
6. Speed outside AR-1, for the coordinator to file: the general SSI survey on dense fitted nets
   in the result check (15513: 67%), and the check's cross search on analytic faces
   (offset_replay: 44%).

## 4. Adversarial review

- **Is `c1` from the fit sound?** The cell certificate encloses `g` and its second partials
  over the box; `g_u` is enclosed by the same jets (order 3 holds order 1). The only gap is the
  fit's `partials_over_piece` centred form for `S_u`: a centred form is an enclosure over the
  box, so the difference of two enclosures encloses `g_u`. Sound. Risk: the enclosure can be
  much wider than the true `sup |g_u|` near a pole (where `F_u` itself is wide), so the pole
  cones widen and the readers there decline: no worse than today's refusal.
- **Closed-form c1.** The derivative-of-rounding bound divides by the smallest knot span; on a
  net with a near-repeated knot (a quarter arc split close to its end) `c1` grows large. Large
  is still sound; it declines rather than accepting wrongly.
- **What could get slower.**
  - Storing per-cell bounds: an offset net of up to `MAX_CONTROL_POINTS` cells holds two `f64`
    per cell (16 bytes; a 65536-cell net adds 1 MiB). Building them is free (already computed).
  - `bound_over` is a scan of the cells a box meets: O(cells in the box), against today's O(1).
    On a big net read many times over its whole box (thicken's swept nets) this is a cost: keep
    the global maximum and return it when the box covers the net (one comparison).
  - General SSI on procedural operands turns today's immediate refusal into a real trace. A
    case that refuses today and still refuses after (its bound over the zone) must refuse at
    main's cost: the bound check stays first, before any search. A case that newly traces is
    newly built (a capability), costs to be stated against the pin.
  - Readers that switch from the definition to the net are cheaper per call; readers that
    switch from refusal to the net are new work (capability, measured per case).
  - Sharing the net's `Arc` keeps its lazily built hull cache alive as long as the surface
    lives (AR-6): memory held longer, never more copies.
- **PF1217** (spline_pcurve on non-blend procedurals, done): it reads `p.net()` for uv where the
  global bound is under the aim. Moving it to `bound_over` can only accept more (a cell bound is
  at most the global one); the pcurve is still fitted on the definition's points. No conflict.
- **PF716** (thicken a sheet on a procedural surface without an exact net, done): its swept
  nets read `net_over` (`Owed::FittedSweep`). AR-6 removed its copy; per-span C0 makes its
  accept test (`bound > aim`) per box. Its nested-offset cost (425.7G vs the pin's 14.1G on the
  turned trough) is construction, not touched here.
- **PF1463** (HLR on procedural faces, done): HLR reads through `read_as` and the silhouette's
  normal on the net; C1 lets the silhouette proof on a fitted net hold for the definition
  (today it is the net's silhouette within `c0`). No route change for blends.
- **PF2212** (sc-eef2-shell-2, not touched): the slow offset-face fit on the SolidCraft shell
  is fit construction (the meet-net fit capped at 65536 cells); this design does not change
  the fit and must not be mixed into that branch.

## 5. Measurements

instructions:u, one pinned core each, test profile, the whole test on each side (main
e71a7d5d -> slice 1):

| Suite | main | AR-6 | change |
|---|---|---|---|
| `t_offset_replay::offset_replay` | 36.120G | 36.126G | +0.016% |
| `t_rig::rig_corpus_progress`, `SCX_RIG_ONLY=shell/` (211 lines, same landings) | 3697.36G | 3696.60G | -0.021% |
| scx-offset `all`, `offset_ thicken_` (334 tests) | 6996.36G | 6994.10G | -0.032% |

No case moved by 2% (the rig and replay lines are identical).



## 6. Ruling (12-08, coordinator, for Brett's review) and the lazy fit certificate

Ruled (2): AR-1 slices 3+ go back to tier L. The exception is a refusal they would stop on a
pin-answered or SolidCraft case, which becomes a P row. Tier T speed work moves to the Full
check's general SSI survey on fitted nets (15513: 67%; check cross: 44% of offset_replay, 23% of
rig `shell/`), with PF2311. The C0/C1 `net_read` of §2 serves it only if a measurement shows
the gain.

**Design note, to build after PF2212 lands: a lazy per-span fit certificate.** Today
`approximate` certifies every cell of a fitted net when the net is made (13% of rig `shell/`,
most of PF1116 and SD27). Row 225's "decided per call" allows another order:
- Fit the net (the interpolation at the Greville points, cheap) with its knots as now. Leave each
  cell's certificate *pending*, holding nothing but its index.
- A reader asking for the bound over a box (`bound_over`) certifies only the cells the box
  meets, once (a `OnceLock` per cell, or a per-net table under one lock), and takes their max.
- The knot search needs cell ranks to decide where to split, and those come from the
  certificate. So laziness only pays where the search ends at its first fit that passes, or
  where a cheap rank (the sampled gap at cell centres, used only to choose splits, never as a
  bound) decides the knots and the certificate is then run lazily. The second changes which
  knots are chosen, so results can move. It needs its own ruling and before/after counts.
- Sound: a bound is reported only for certified cells; a cell that fails its aim when finally
  read makes that read refuse (or the net `Unproven` there), decided at the read, not retried.
- Risk: a reader that reads the whole net (thicken's swept nets, the check over a whole face)
  certifies every cell anyway, so it gains nothing; the gain is limited to faces that read a
  small part of a wide net (PF2212's meet-net fit is the case to measure first).
