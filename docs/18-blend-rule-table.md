# 18. Blend Rule Table (`scx-blend`)

> Status: Working specification for PR `#4510` (Part of `#4369`).  
> Code: [`crates/scx-blend/src/rules.rs`](../crates/scx-blend/src/rules.rs),
> [`crates/scx-blend/src/reader.rs`](../crates/scx-blend/src/reader.rs),
> [`crates/scx-blend/src/state_machine.rs`](../crates/scx-blend/src/state_machine.rs),
> [`crates/scx-blend/src/normal_form.rs`](../crates/scx-blend/src/normal_form.rs).

Every fact enum, policy enum, and rule enum in `rules.rs` is **closed** (no `#[non_exhaustive]`)
and every decision function has **zero `_` wildcard arms**, **zero `"or"` cells**, and **zero
hidden trial-build flags**. Adding a new fact or policy variant is a compile error until every
decision table answers it.

---

## 1. Closed Fact Inventory (57 Facts Total: 47 Live Readers, 10 `Open — no reader`)

| Layer | Enum | Total | Live Readers | `Open — no reader` |
|---|---|---:|---:|---:|
| Strip foot (per side) | `FootFact` | 17 | 16 | 1 (`FeetMeet`) |
| Non-local obstacle (per side) | `ObstacleFact` | 8 | 8 | 0 |
| Strip end (per vertex) | `EndFact` | 12 | 8 | 4 |
| Shared face / network fit | `FitFact` | 12 | 7 | 5 |
| Corner vertex | `CornerFact` | 8 | 8 | 0 |
| **Total** | | **57** | **47** | **10** |

The unit test `rules::tests::reader_implemented_audit_tracks_all_57_facts_and_10_open_rows`
enforces these exact counts against `is_reader_implemented()` on every fact enum.

---

## 2. Per-Foot Strip Rules (`decide_foot`: `17 × 2 × 2 × 2 = 136` Foot Cells)

Inputs:
- `BendSense`: `ConvexCut` (outside blend removing material) | `ConcaveFill` (inside blend adding material)
- `OverflowPolicy`: `KeepEdges` (default) | `RollPast`
- `WallFootPolicy`: `Stop` (default) | `CutUnder`

Per-side stretches are collected into `EdgeFacts::foot_stretches: [Vec<FootStretchFact>; 2]`,
sorted canonically by `(hop, fact, t0, t1)` along the edge's orientation-invariant endpoint order,
and reduced order-independently to `EdgeFacts::feet: [FootFact; 2]` before `decide_foot` runs.

| # | `FootFact` | Reader Status | `KeepEdges + Stop` | `KeepEdges + CutUnder` | `RollPast + Stop` | `RollPast + CutUnder` |
|---:|---|---|---|---|---|---|
| 1 | `OnOwnFace` | Live | `S1Plain` | `S1Plain` | `S1Plain` | `S1Plain` |
| 2 | `AtFreeSheetEdge` | Live | `S1OpenSheet` | `S1OpenSheet` | `S1OpenSheet` | `S1OpenSheet` |
| 3 | `PastSmoothBorder` | Live | `S2RollSmooth` | `S2RollSmooth` | `S2RollSmooth` | `S2RollSmooth` |
| 4 | `PastSharpOutHoldableConstantR` | Live | `S3HoldOnEdge` | `S3HoldOnEdge` | `S4RollPast` | `S4RollPast` |
| 5 | `PastSharpOutHoldableVaryingR` | Live | `S3HoldOnEdgeExistingRoute` | `S3HoldOnEdgeExistingRoute` | `S4RollPast` | `S4RollPast` |
| 6 | `PastSharpOutTypedAngleChamfer` | Live | `S4RollPastWarned` | `S4RollPastWarned` | `S4RollPast` | `S4RollPast` |
| 7 | `PastSharpOutUnheldOrTangentChain` | Live | `S4RollPastWarned` | `S4RollPastWarned` | `S4RollPast` | `S4RollPast` |
| 8 | `PastWallInFarBoundaryHoldable` | Live | `S3HoldAtWallFoot` | `S5CutUnderWall` | `S5EndOnWall` | `S5CutUnderWall` |
| 9 | `PastWallInFarBoundarySharedCorner` | Live | `S4RollPastWarned` | `S5CutUnderWall` | `S5EndOnWall` | `S5CutUnderWall` |
| 10 | `PastWallInInterior` | Live | `S5EndOnWall` | `S5CutUnderWall` | `S5EndOnWall` | `S5CutUnderWall` |
| 11 | `MultiBorderAlongLength` | Live | `MultiBorderComposite` | `MultiBorderComposite` | `MultiBorderComposite` | `MultiBorderComposite` |
| 12 | `SmoothThenSharpOut` | Live | `S2RollSmoothThenHoldOnEdge` | `S2RollSmoothThenHoldOnEdge` | `S2RollSmoothThenRollPast` | `S2RollSmoothThenRollPast` |
| 13 | `SmoothThenWallIn` | Live | `S2RollSmoothThenEndOnWall` | `S2RollSmoothThenCutUnderWall` | `S2RollSmoothThenEndOnWall` | `S2RollSmoothThenCutUnderWall` |
| 14 | `FeetMeet` | **Open — no reader** | `S6Vanishes` | `S6Vanishes` | `S6Vanishes` | `S6Vanishes` |
| 15 | `TightCurvatureBridgeable` | Live | `S7Bridge` | `S7Bridge` | `S7Bridge` | `S7Bridge` |
| 16 | `TightCurvatureUnbuildable` | Live | `S7Refuse` | `S7Refuse` | `S7Refuse` | `S7Refuse` |
| 17 | `Undecided` | Live | `NoPathUndecided` | `NoPathUndecided` | `NoPathUndecided` | `NoPathUndecided` |

### Symmetric Strip-Pair Rule (`decide_strip_pair`: `2 × 19 × 19 = 722` Cells)

`decide_strip_pair(bend, s0, s1) -> StripPairRule` is strictly symmetric in `(s0, s1)`, ensuring
face-ID swaps between build orders never change the strip's named path:

| Pair condition (`lo = min(s0, s1)`, `hi = max(s0, s1)` by `StripFootRule::rank`) | `StripPairRule` |
|---|---|
| Either foot is `NoPathUndecided` | `NoPathUndecided` |
| Either foot is `S7Refuse` | `RefuseUnbuildable` |
| Either foot is `S6Vanishes` | `StripVanishes` |
| Both `S1Plain` | `PlainBothSides` |
| `S1OpenSheet` paired with `S1Plain` or `S1OpenSheet` | `OpenSheetStrip` |
| `S1Plain` paired with active rule `r` | `OneSideEvent(r)` |
| Two equal active rules `r == r` | `BothSidesSymmetric(r)` |
| Two distinct active rules `lo != hi` | `BothSidesTwoRule(lo, hi)` |

---

## 3. Orthogonal Non-Local Obstacle Rules (`decide_foot`: `8 × 2 × 2 = 32` Obstacle Cells)

Distinct obstacle kinds under one foot are collected in `EdgeFacts::obstacle_stretches` and reduced
order-independently (`>= 2` distinct kinds -> `MultipleObstacles`, never silently dropped).
Holes (`VoidWholeInsideStrip`, `VoidPartialInStrip`) are strictly independent of `WallFoot`.

| # | `ObstacleFact` | Reader Status | `ConvexCut + Stop` | `ConvexCut + CutUnder` | `ConcaveFill + Stop` | `ConcaveFill + CutUnder` |
|---:|---|---|---|---|---|---|
| 18 | `Clear` | Live | `None` | `None` | `None` | `None` |
| 19 | `Boss` | Live | `S8KeepFeature` | `S8CutUnderForeignWall` | `S8KeepFeature` | `S8CutUnderForeignWall` |
| 20 | `Wall` | Live | `S8ForeignWall` | `S8CutUnderForeignWall` | `S8ForeignWall` | `S8CutUnderForeignWall` |
| 21 | `VoidWholeInsideStrip` | Live | `S8KeepHoleWhole` | `S8KeepHoleWhole` | `S8KeepHoleWhole` | `S8KeepHoleWhole` |
| 22 | `VoidPartialInStrip` | Live | `S8TrimHoleMouth` | `S8TrimHoleMouth` | `S8TrimHoleMouth` | `S8TrimHoleMouth` |
| 23 | `SubsurfaceHollowBrokenOpen` | Live | `S8BreakIntoHollow` | `S8BreakIntoHollow` | **Impossible — concave fill adds material outside solid** (`ImpossibleForBendSense`) | **Impossible — concave fill adds material outside solid** (`ImpossibleForBendSense`) |
| 24 | `MultipleObstacles` | Live | `S8CompositeObstacles` | `S8CompositeObstacles` | `S8CompositeObstacles` | `S8CompositeObstacles` |
| 25 | `Undecided` | Live | `NoPathUndecided` | `NoPathUndecided` | `NoPathUndecided` | `NoPathUndecided` |

---

## 4. Per-End Rules (`resolve_end_style` + `decide_end`: `12 × 4 = 48` End Cells)

Up-front compatibility translator `resolve_end_style(EndStyle, LegacyEndRule) -> ResolvedEndStyle`:
- `EndStyle::Square` or `(AsBefore, IsSquare)` -> `ResolvedEndStyle::Square`
- `EndStyle::RunOn` or `(AsBefore, IsRunOn)` -> `ResolvedEndStyle::RunOn`
- `(AsBefore, NoEquivalent)` -> `ResolvedEndStyle::LegacyNoEquivalent`
- `(AsBefore, Unknown)` -> `ResolvedEndStyle::LegacyUnknown`

| # | `EndFact` | Reader Status | `Square` | `RunOn` | `LegacyNoEquivalent` | `LegacyUnknown` |
|---:|---|---|---|---|---|---|
| 26 | `EntersSolid` | Live | `E1StopFlat` | `E3CarryOnToWall` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 27 | `EndTurnGt10Deg` | Live | `E2CutByEndFace` | `E2CutByEndFace` | `E2CutByEndFace` | `E2CutByEndFace` |
| 28 | `EndTurnLe10Deg` | Live | `E1StopFlat` | `E3CarryOnToWall` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 29 | `WideningOpening` | Live | `E1StopFlat` | `E3CarryOnToWideningWall` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 30 | `RisingTopBesideEnd` | Live | `E1StopUnderRise` | `E3CarryOnToRisingTop` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 31 | `StandingOverEnd` | **Open — no reader** | `E1StopUnderOverhang` | `E3CarryOnToWall` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 32 | `OnEarlierRound` | Live | `E1StopAtEarlierRound` | `E3CarryOnOverEarlierRound` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 33 | `RunsIntoCorner` | Live | `DelegatedToCorner` | `DelegatedToCorner` | `DelegatedToCorner` | `DelegatedToCorner` |
| 34 | `SeparatedByShortSharpPiece` | **Open — no reader** | `E1StopEachSquareWithWarning` | `E3CarryBothUntilMeet` | `LegacyRouteNoEquivalent` | `LegacyRouteUnknown` |
| 35 | `ClosedLoop` | Live | `ClosedRing` | `ClosedRing` | `ClosedRing` | `ClosedRing` |
| 36 | `UsedUpBeforeTurn` | **Open — no reader** | `SwallowedBeforeTurn` | `SwallowedBeforeTurn` | `SwallowedBeforeTurn` | `SwallowedBeforeTurn` |
| 37 | `EndsCrossOnStrip` | **Open — no reader** | `RefuseEndsCross` | `RefuseEndsCross` | `RefuseEndsCross` | `RefuseEndsCross` |

---

## 5. Per-Face / Network Fit Rules (`decide_fit`: `12 × 3 = 36` Fit Cells)

Locked Q#1 default: `MixedOverlapPolicy::OutsideFirst`.

| # | `FitFact` | Reader Status | `OutsideFirst` | `SimultaneousSJoin` | `RefuseNamed` |
|---:|---|---|---|---|---|
| 38 | `BandsApart` | Live | `F1AllTogether` | `F1AllTogether` | `F1AllTogether` |
| 39 | `NarrowFlatEqualOverlap` | **Open — no reader** | `F2SingleRoundKeepFarEdge` | `F2SingleRoundKeepFarEdge` | `F2SingleRoundKeepFarEdge` |
| 40 | `NarrowFlatUnequalOverlap` | **Open — no reader** | `F2SingleRoundLargerWithNotice` | `F2SingleRoundLargerWithNotice` | `F2SingleRoundLargerWithNotice` |
| 41 | `ParallelRibOverlap` | Live | `F2ParallelRibRidge` | `F2ParallelRibRidge` | `F2ParallelRibRidge` |
| 42 | `TwoRoundsCantBothHoldFarEdge` | **Open — no reader** | `F2GiveUpFarEdgeHoldWithWarning` | `F2GiveUpFarEdgeHoldWithWarning` | `F2GiveUpFarEdgeHoldWithWarning` |
| 43 | `LowStepMixedOverlapIsolated` | Live | `F2MixedTopFirst` | `F2MixedTopFirst` | `F2MixedTopFirst` |
| 44 | `LowStepMixedOverlapAtCorner` | Live | `F2LowStepAtCorner` | `F2LowStepAtCorner` | `F2LowStepAtCorner` |
| 45 | `LowStepNarrowLowerFlat` | **Open — no reader** | `F2LowStepKeepTodayWithNotice` | `F2LowStepKeepTodayWithNotice` | `F2LowStepKeepTodayWithNotice` |
| 46 | `GeneralMixedBandOverlap` | **Open — no reader** | `F2MixedOutsideFirst` | `F2MixedSimultaneousSJoin` | `F2MixedRefuseNamed` |
| 47 | `FaceUsedUpExact` | Live | `F3FullRoundExact` | `F3FullRoundExact` | `F3FullRoundExact` |
| 48 | `FaceConsumedBySingleEdge` | Live | `F3UsedUpTop` | `F3UsedUpTop` | `F3UsedUpTop` |
| 49 | `WholePartConsumed` | Live | `F3WholePartLimit` | `F3WholePartLimit` | `F3WholePartLimit` |

---

## 6. Corner Vertex Rules (`decide_corner`: `8 × 3 × 3 = 72` Corner Cells)

Pure geometric predicates only (exact common-ball verification across all incident planes for
`ThreeOrMoreExact`, zero trial-build flags).

| # | `CornerFact` | Reader Status | `Auto` (`OutsideFirst`) | `Setback` | `RollingBall` (`OutsideFirst`) | `RefuseNamed` override |
|---:|---|---|---|---|---|---|
| 50 | `TwoTangentEqual` | Live | `TangentJoin` | `TangentJoin` | `TangentJoin` | — |
| 51 | `TwoTangentUnequal` | Live | `UnequalTangentTransition` | `UnequalTangentTransition` | `UnequalTangentTransition` | — |
| 52 | `TwoAtAngleSameBend` | Live | `C1` | `C1SetbackOrRefuse` | `C1SweptTurnOrRefuse` | — |
| 53 | `TwoAtAngleMixed` | Live | `C1Mixed { OutsideFirst }` | `RefuseMixedSetback` | `MixedTwoPassOrRefuse { OutsideFirst }` | `C1MixedRefuseNamed` (`Auto`/`RollingBall`) |
| 54 | `ThreeOrMoreExact` | Live | `C2PathAExact` | `C2PathBGeneralHole` | `C2PathAExact` | — |
| 55 | `ThreeOrMoreSingleFaceFill` | Live | `C2TodayFill` | `C2PathBGeneralHole` | `C2TodayFill` | — |
| 56 | `ThreeOrMoreGeneral` | Live | `C2PathBGeneralHole` | `C2PathBGeneralHole` | `RefuseRollingBallOnGeneral` | — |
| 57 | `ThreeOrMoreMixed` | Live | `C2Mixed { OutsideFirst }` | `RefuseMixedSetback` | `MixedTwoPassOrRefuse { OutsideFirst }` | `C2MixedRefuseNamed` (`Auto`/`RollingBall`) |

---

## 7. Concrete Minimal Test Bodies & Analytical Volumes

Every test body below is exercised in `crates/scx-blend/src/state_machine.rs` (including square,
turned frame `origin=(3,7,11), x=(0.8,0.6,0), z=(0.48,-0.64,0.6)`, and `nurbs_twin` where
applicable). Each analytical volume below is explicitly marked as either **pre-blend** ($V_0$) or
**post-blend** ($V$). Rows in §§2–6 that are marked `Open — no reader` (or live rows without a
dedicated 3D test body yet, such as `PastWallInFarBoundarySharedCorner` and
`PastSharpOutTypedAngleChamfer` end-to-end bodies) remain **Open** for body-level coverage while
their rule cells are exhaustively verified by zero-body Cartesian unit tests.

1. **Body 1 — Build-order invariance (`cut-then-wall` vs `wall-then-cut`):**
   - Geometry: `100 × 40 × 30` block; behind `y = 4`, left half `x ∈ [0, 50]` cut to `z = 10`,
     right half `x ∈ [50, 100]` wall raised to `z = 50`; front top edge `(y = 0, z = 30)` at `r = 6`.
   - Pre-blend solid volume:
     $$V_0 = 100 \cdot 40 \cdot 30 - 50 \cdot 36 \cdot 20 + 50 \cdot 36 \cdot 20 = 120{,}000\text{ mm}^3.$$
   - Expected rule: `FootFact::MultiBorderAlongLength` -> `StripFootRule::MultiBorderComposite`,
     `StripPairRule::OneSideEvent(MultiBorderComposite)`, identical across `cut-then-wall`,
     `wall-then-cut`, square, turned, and spline-copy runs.

2. **Body 2 — Pick-order invariance (`[front, back]` vs `[back, front]`):**
   - Geometry: `60 × 40 × 10` plate + `4 × 4 × 5` square post at `y ∈ [3, 7]`; front (`y = 0`) and
     back (`y = 40`) top edges rounded at `r = 4`.
   - Pre-blend solid volume: $V_0 = 60 \cdot 40 \cdot 10 + 4 \cdot 4 \cdot 5 = 24{,}080\text{ mm}^3$.
   - Expected rule: front edge -> `ObstacleFact::Boss` (`S8KeepFeature`); back edge (33 mm away) ->
     `ObstacleFact::Clear` (`None`) in BOTH pick orders.

3. **Body 3a — Subsurface hollow broken open:**
   - Geometry: `60 × 40 × 20` block minus blind circular shaft (`R = 1.5`, axis `(30, 3)`, `z ∈ [0, 19]`,
     ending 1 mm beneath top); front top edge rounded at `r = 6`.
   - Pre-blend solid volume:
     $$V_0 = 60 \cdot 40 \cdot 20 - \pi \cdot 1.5^2 \cdot 19 = 48{,}000 - 42.75\pi \approx 47{,}865.697\text{ mm}^3.$$
   - Expected rule: `ObstacleFact::SubsurfaceHollowBrokenOpen` -> `ObstacleRule::S8BreakIntoHollow`
     on the single closest side (`top`) in BOTH square and turned frames (`ImpossibleForBendSense`
     on `ConcaveFill`).

4. **Body 3b — Recessed pocket wholly inside blend strip (`1` deep and `2` deep) & `4 × 4` partial hole:**
   - Geometry (pocket): `60 × 40 × 20` block minus `4 × 2 × 1` (or `4 × 2 × 2`) pocket on top face
     (`y ∈ [1.5, 3.5]`); front top edge rounded at `r = 6`.
     Pre-blend solid volume: $V_0 = 47{,}992\text{ mm}^3$ (`1` deep) / $47{,}984\text{ mm}^3$ (`2` deep).
     Expected rule: `S1Plain` + `ObstacleFact::VoidWholeInsideStrip` (`S8KeepHoleWhole`, never `Boss`)
     in BOTH square and turned frames.
   - Geometry (partial hole): `60 × 40 × 20` block minus `4 × 4` through-hole (`y ∈ [4, 8]`); front
     top edge rounded at `r = 6`.
     Pre-blend solid volume: $V_0 = 60 \cdot 40 \cdot 20 - 4 \cdot 4 \cdot 20 = 47{,}680\text{ mm}^3$.
     Expected rule: `S1Plain` + `ObstacleFact::VoidPartialInStrip` (`S8TrimHoleMouth`) in BOTH square
     and turned frames.

5. **Body 4 — Explicit `Undecided` (never `S1Plain`):**
   - Geometry: `60 × 40 × 10` plate with four `R = 10` vertical corner rounds; straight top edge
     rounded at `r = 3` (square & turned), plus zero-body `FootFact::Undecided` and
     `ObstacleFact::Undecided` checks.
   - Pre-blend rounded-plate volume:
     $$V_0 = \left(60 \cdot 40 - (4 - \pi) \cdot 10^2\right) \cdot 10 = 20{,}000 + 1{,}000\pi \approx 23{,}141.593\text{ mm}^3.$$
   - Expected rule: whenever `refined.verdict == PlanVerdict::Undecided` or any edge carries an
     undecided foot/obstacle/reason, emits `PlanStage::UndecidedNoPath` and
     `PlanDispatch::UndecidedNoPath` (never `S1CoreDraft`/`S1Plain`).

6. **Whole-part sphere limit (`F3WholePartLimit`):**
   - Geometry: `10 × 10 × 10` cube, all 12 edges rounded at `r = 5`.
   - Post-blend exact volume: $V = \frac{4}{3}\pi \cdot 5^3 = \frac{500}{3}\pi \approx 523.599\text{ mm}^3$.

7. **Rod with flat (`TightCurvature` non-inversion check):**
   - Geometry: `R = 10`, `L = 30` cylinder with flat at `x = 9.6`, rounded at `r ∈ {9.4, 9.6, 9.7}`.
   - Pre-blend volume:
     $$V_0 = 30 \cdot \left(\pi R^2 - R^2 \arccos(0.96) + 9.6\sqrt{R^2 - 9.6^2}\right) \approx 9{,}379.796\text{ mm}^3.$$
   - Expected rule: `r <= R` never refuses as `TightCurvatureUnbuildable`.

8. **4-plane crossing hipped roof (`ThreeOrMoreGeneral`, not `ThreeOrMoreExact`):**
   - Geometry: intersection of triangular prisms $z \le 10 - |x|$ and $z \le 10 - \frac{1}{2}|y|$
     meeting at apex `(0, 0, 10)`, all 4 apex edges at `r = 1`.
   - Pre-blend volume:
     $$V_0 = \int_0^{10} (2(10 - z))(4(10 - z))\,dz = \frac{8}{3} \cdot 10^3 = \frac{8000}{3} \approx 2{,}666.667\text{ mm}^3.$$
   - Expected rule: `CornerFact::ThreeOrMoreGeneral` (no common tangent sphere across slopes $1$ and $1/2$).

9. **Split sharp + smooth border along one foot (`MultiBorderAlongLength`, Pass-3 Point 1):**
   - Geometry: `100 × 40 × 30` block, top `4` wide (`y ∈ [0, 4]`); behind `y = 4`, left half
     `x ∈ [0, 50]` is cut straight down to `z = 10`, and right half `x ∈ [50, 100]` rolls smoothly
     over an `r = 10` round (`y ∈ [4, 14]`) down to `z = 10`; front top edge `(y = 0, z = 30)` at `r = 6`.
   - Pre-blend solid volume:
     $$V_0 = 100 \cdot 40 \cdot 10 + 100 \cdot 4 \cdot 20 + 50 \cdot \left(10 \cdot 10 + \frac{\pi}{4} \cdot 10^2\right) = 53{,}000 + 1{,}250\pi \approx 56{,}926.991\text{ mm}^3.$$
   - Expected rule: top side sees disjoint `hop = 0` smooth + sharp stretches ->
     `FootFact::MultiBorderAlongLength` (`StripFootRule::MultiBorderComposite`), and front wall side
     does NOT falsely emit `SubsurfaceHollowBrokenOpen` (identical in square & turned frames).
