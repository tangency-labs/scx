// Written for solidcorex. Apache-2.0.
//! Exhaustive, closed-enum rule table for the rule-based blend planner
//! (`blend-selection-gist.md` §2, §4, §7, §8, §10; finalized against Issue `#4369` review findings
//! `#1`–`#13` and final polish points 1–5).
//!
//! Every fact enum, policy enum, and rule enum in this module is **closed** (no
//! `#[non_exhaustive]`), and every decision function matches every variant explicitly with
//! **zero `_` wildcard arms**, **zero `"or"` cells**, and **zero hidden trial-build flags**:
//! adding a new fact or policy variant is a compile error until every affected rule answers it.
//!
//! Key structural invariants:
//! - **Up-front `AsBefore` compatibility translator (Option A, `#1`–`#6`, polish #1):**
//!   `EndStyle::AsBefore` stays untouched as `main`'s default, and `opts.end_at` is read per single
//!   end. [`resolve_end_style`] translates `OldRule::Is(style)` ONLY into
//!   [`ResolvedEndStyle::Square`] / [`ResolvedEndStyle::RunOn`], while preserving
//!   [`ResolvedEndStyle::LegacyNoEquivalent`] and [`ResolvedEndStyle::LegacyUnknown`] explicitly
//!   for bit-for-bit `AsBefore` parity.
//! - **Per-foot strip & obstacle evaluation (`S1`–`S8`, `#7`–`#10`, polish #2):**
//!   [`decide_foot`] evaluates side 0 and side 1 independently:
//!   - `PastSharpOutHoldableConstantR`, `PastSharpOutHoldableVaryingR`,
//!     `PastSharpOutTypedAngleChamfer`, `PastSharpOutUnheldOrTangentChain`
//!   - `PastWallInFarBoundaryHoldable` (`S3HoldAtWallFoot` only under `KeepEdges + WallFoot::Stop`,
//!     NEVER under `CutUnder`!), `PastWallInFarBoundarySharedCorner` (`S4RollPastWarned` under
//!     `KeepEdges + Stop`, `S5CutUnderWall` under `CutUnder`), `PastWallInInterior`
//!   - `TightCurvatureBridgeable` vs. `TightCurvatureUnbuildable` (pure pre-build geometry check,
//!     never trial-build)
//!   - Holes (`VoidWholeInsideStrip`, `VoidPartialInStrip`) are strictly independent of `WallFoot`.
//! - **Per-face / network fit (`F1`–`F3`, `#11`–`#12`, polish #5):**
//!   Same-bend overlap is split into `NarrowFlatEqualOverlap`, `NarrowFlatUnequalOverlap`,
//!   `ParallelRibOverlap`, and `TwoRoundsCantBothHoldFarEdge`; low-step mixed overlap is split into
//!   `LowStepMixedOverlapIsolated` (`F2MixedTopFirst`), `LowStepMixedOverlapAtCorner`
//!   (`F2LowStepAtCorner`, does NOT apply the top-first law), and `LowStepNarrowLowerFlat`
//!   (`F2LowStepKeepTodayWithNotice`); general opposite-bend overlap honors [`MixedOverlapPolicy`]
//!   (default `OutsideFirst`, §10 Q#1).
//! - **Corners (`C1`, `C2`, `#13`, polish #3–#4):**
//!   [`decide_corner`] takes pure geometric [`CornerFact`], [`CornerPolicy`] (`Auto`, `Setback`,
//!   `RollingBall`), and [`MixedOverlapPolicy`] with zero hidden trial-build flags:
//!   - Tangent joins (`TwoTangentEqual`, `TwoTangentUnequal`): `Setback` behaves as `Auto`.
//!   - `TwoAtAngleSameBend`: `Auto` -> `C1`, `Setback` -> `C1SetbackOrRefuse` (never silent mitre),
//!     `RollingBall` -> `C1SweptTurnOrRefuse`.
//!   - Mixed corners (`TwoAtAngleMixed`, `ThreeOrMoreMixed`): `Setback` -> `RefuseMixedSetback`,
//!     `RollingBall` -> `MixedTwoPassOrRefuse` (or `RefuseNamed` under `MixedOverlapPolicy::RefuseNamed`).
//! - **Named unread refusals (§10 Q#4):**
//!   [`UnreadFact`] names any fact the reader could not determine; unreadable facts are never
//!   silently coerced to `false`.

use core::fmt;

use scx_base::error::ErrorKind;
use scx_brep::{EdgeId, FaceId, VertexId};

use crate::{BlendOptions, CornerChoice, EdgeOverflow, EndStyle, OldRule, WallFoot};

// ─────────────────────────────────────────────────────────────────────────────────────────────
// Closed Policy Mirrors & Up-Front End-Style Translator (Option A, Polish #1)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Closed mirror of [`EdgeOverflow`] for exhaustive rule matching.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum OverflowPolicy {
    /// Keep sharp outer edges via Mode B hold-line ([`EdgeOverflow::KeepEdges`]).
    #[default]
    KeepEdges,
    /// Roll past sharp outer edges onto the continued surface ([`EdgeOverflow::RollPast`]).
    RollPast,
}

impl OverflowPolicy {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 2] = [Self::KeepEdges, Self::RollPast];

    /// Project [`EdgeOverflow`] onto this closed enum (zero `_` wildcard arms).
    #[must_use]
    pub const fn from_option(opt: EdgeOverflow) -> Self {
        match opt {
            EdgeOverflow::KeepEdges => Self::KeepEdges,
            EdgeOverflow::RollPast
            | EdgeOverflow::KeepGrooveRim
            | EdgeOverflow::FeetDecided
            | EdgeOverflow::NoFarEdge => Self::RollPast,
        }
    }
}

/// Closed mirror of [`WallFoot`] for exhaustive rule matching (applies to walls & bosses only,
/// never to holes/voids).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum WallFootPolicy {
    /// Stop the strip against the rising wall carried inward ([`WallFoot::Stop`]).
    #[default]
    Stop,
    /// Cut the blend section under the rising wall's foot ([`WallFoot::CutUnder`]).
    CutUnder,
}

impl WallFootPolicy {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 2] = [Self::Stop, Self::CutUnder];

    /// Project [`WallFoot`] onto this closed enum (zero `_` wildcard arms).
    #[must_use]
    pub const fn from_option(opt: WallFoot) -> Self {
        match opt {
            WallFoot::Stop => Self::Stop,
            WallFoot::CutUnder => Self::CutUnder,
        }
    }
}

/// Closed mirror of [`CornerChoice`] for exhaustive corner-rule matching (`#13`, polish #3).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CornerPolicy {
    /// Automatic closed-form / general corner selection ([`CornerChoice::Auto`]).
    #[default]
    Auto,
    /// Explicit setback corner ([`CornerChoice::Setback`]).
    Setback,
    /// Explicit rolling-ball corner ([`CornerChoice::RollingBall`]).
    RollingBall,
}

impl CornerPolicy {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 3] = [Self::Auto, Self::Setback, Self::RollingBall];

    /// Project [`CornerChoice`] onto this closed enum (zero `_` wildcard arms).
    #[must_use]
    pub const fn from_choice(choice: CornerChoice) -> Self {
        match choice {
            CornerChoice::Auto => Self::Auto,
            CornerChoice::Setback => Self::Setback,
            CornerChoice::RollingBall => Self::RollingBall,
        }
    }
}

/// Closed mirror of [`OldRule`] read per single end so [`resolve_end_style`] translates
/// `OldRule::Is(style)` ONLY into `Square`/`RunOn` while keeping `NoEquivalent` and `Unknown`
/// explicitly routed to the legacy end route (Option A, polish #1).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LegacyEndRule {
    /// `OldRule::Is(EndStyle::Square)`: pre-D166 rule matched `Square`.
    #[default]
    IsSquare,
    /// `OldRule::Is(EndStyle::RunOn)`: pre-D166 rule matched `RunOn`.
    IsRunOn,
    /// `OldRule::NoEquivalent { .. }`: neither `Square` nor `RunOn` matched (e.g. leaning-shelf
    /// full section); routed explicitly to the old end route under `AsBefore`.
    NoEquivalent,
    /// `OldRule::Unknown` (or `OldRule::Is(EndStyle::AsBefore)`): not read; keep the old end
    /// route verbatim under `AsBefore`.
    Unknown,
}

impl LegacyEndRule {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 4] = [
        Self::IsSquare,
        Self::IsRunOn,
        Self::NoEquivalent,
        Self::Unknown,
    ];

    /// Project [`OldRule`] onto this closed enum (zero `_` wildcard arms).
    #[must_use]
    pub const fn from_old_rule(old: OldRule) -> Self {
        match old {
            OldRule::Is(EndStyle::Square) => Self::IsSquare,
            OldRule::Is(EndStyle::RunOn) => Self::IsRunOn,
            OldRule::Is(EndStyle::AsBefore) | OldRule::Unknown => Self::Unknown,
            OldRule::NoEquivalent { .. } => Self::NoEquivalent,
        }
    }
}

/// Closed, canonicalized end style consumed by [`decide_end`] (Option A + polish #1).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ResolvedEndStyle {
    /// Stop where the picked edge ends, whatever the faces beside it do next, with a warning
    /// naming what stays (including `#4194`).
    #[default]
    Square,
    /// Run straight on along the edge's line until material ends or hits a blocking wall.
    RunOn,
    /// `AsBefore` with `OldRule::NoEquivalent`: routed to the old end route for bit-for-bit parity.
    LegacyNoEquivalent,
    /// `AsBefore` with `OldRule::Unknown`: routed to the old end route for bit-for-bit parity.
    LegacyUnknown,
}

impl ResolvedEndStyle {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 4] = [
        Self::Square,
        Self::RunOn,
        Self::LegacyNoEquivalent,
        Self::LegacyUnknown,
    ];
}

/// Thin up-front compatibility translator converting `(EndStyle, LegacyEndRule)` into
/// [`ResolvedEndStyle`] *before* [`decide_end`] runs (Option A, polish #1).
///
/// - Translates `OldRule::Is(style)` ONLY into [`ResolvedEndStyle::Square`] /
///   [`ResolvedEndStyle::RunOn`].
/// - Preserves [`ResolvedEndStyle::LegacyNoEquivalent`] and [`ResolvedEndStyle::LegacyUnknown`]
///   explicitly for bit-for-bit `AsBefore` parity.
///
/// Contains **zero `_` wildcard arms**.
#[must_use]
pub const fn resolve_end_style(style: EndStyle, old_rule: LegacyEndRule) -> ResolvedEndStyle {
    match (style, old_rule) {
        (
            EndStyle::Square,
            LegacyEndRule::IsSquare
            | LegacyEndRule::IsRunOn
            | LegacyEndRule::NoEquivalent
            | LegacyEndRule::Unknown,
        )
        | (EndStyle::AsBefore, LegacyEndRule::IsSquare) => ResolvedEndStyle::Square,
        (
            EndStyle::RunOn,
            LegacyEndRule::IsSquare
            | LegacyEndRule::IsRunOn
            | LegacyEndRule::NoEquivalent
            | LegacyEndRule::Unknown,
        )
        | (EndStyle::AsBefore, LegacyEndRule::IsRunOn) => ResolvedEndStyle::RunOn,
        (EndStyle::AsBefore, LegacyEndRule::NoEquivalent) => ResolvedEndStyle::LegacyNoEquivalent,
        (EndStyle::AsBefore, LegacyEndRule::Unknown) => ResolvedEndStyle::LegacyUnknown,
    }
}

/// Explicit 1-line policy hook for `blend-selection-gist.md` §10 Q#1 (locked to **Q#1 = A**:
/// [`Self::OutsideFirst`] globally).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MixedOverlapPolicy {
    /// Build the outside (convex) blend first, then roll the inside (concave) ball on the
    /// resulting part (locked Q#1 = A global default).
    #[default]
    OutsideFirst,
    /// Build the opposite-convexity pair simultaneously as a tangent S-curve join.
    SimultaneousSJoin,
    /// Refuse general opposite-bend band overlap / mixed corner by name.
    RefuseNamed,
}

impl MixedOverlapPolicy {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 3] = [
        Self::OutsideFirst,
        Self::SimultaneousSJoin,
        Self::RefuseNamed,
    ];
}

/// Complete closed policy bundle extracted from [`BlendOptions`] plus the locked §10 Q#1 hook.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct RuleSetPolicy {
    /// Sharp outer edge overflow preference (`S3` vs `S4`).
    pub overflow: OverflowPolicy,
    /// Rising inward wall/boss foot preference (`S5`/`S8`; never affects holes/voids).
    pub wall_foot: WallFootPolicy,
    /// Default corner style (`Auto`, `Setback`, `RollingBall`; overridden per vertex by `corner_at`).
    pub corner: CornerPolicy,
    /// Default strip-end style (translated per end via [`resolve_end_style`]).
    pub default_end_style: EndStyle,
    /// Explicit §10 Q#1 hook (locked Q#1 = A default: `OutsideFirst`).
    pub mixed_overlap: MixedOverlapPolicy,
}

impl RuleSetPolicy {
    /// Build the rule policy from caller [`BlendOptions`].
    #[must_use]
    pub const fn from_options(opts: &BlendOptions) -> Self {
        Self {
            overflow: OverflowPolicy::from_option(opts.edge_overflow),
            wall_foot: WallFootPolicy::from_option(opts.wall_foot),
            corner: CornerPolicy::from_choice(opts.corner),
            default_end_style: opts.ends,
            mixed_overlap: MixedOverlapPolicy::OutsideFirst,
        }
    }

    /// Return a copy of this policy with the §10 Q#1 [`MixedOverlapPolicy`] overridden.
    #[must_use]
    pub const fn with_mixed_overlap(mut self, mixed_overlap: MixedOverlapPolicy) -> Self {
        self.mixed_overlap = mixed_overlap;
        self
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// 1. Per-Foot Facts & Rules (S1–S8, BendSense, StripPairRule; solidcorex #7–#10 & Pass-2)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Closed bend convexity sense of the selected edge (`ConvexCut` removes material; `ConcaveFill`
/// adds material).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BendSense {
    /// Convex (outside) blend removing material from the solid.
    ConvexCut,
    /// Concave (inside) blend adding material to the solid.
    ConcaveFill,
}

impl BendSense {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 2] = [Self::ConvexCut, Self::ConcaveFill];

    /// Project a boolean `is_convex` flag onto this closed enum.
    #[must_use]
    pub const fn from_is_convex(is_convex: bool) -> Self {
        if is_convex {
            Self::ConvexCut
        } else {
            Self::ConcaveFill
        }
    }
}

/// Closed fact read for one foot (side 0 or side 1) of a selected blend strip.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FootFact {
    /// Foot stays strictly inside its own support face with margin `>= Document::resolution()`.
    OnOwnFace,
    /// Foot sits on or reaches a sheet's free boundary edge (only one incident face; `#303`).
    AtFreeSheetEdge,
    /// Foot passes a smooth ($G^1$) seam onto a tangent continuation face.
    PastSmoothBorder,
    /// Foot passes a sharp outer boundary edge with constant radius that can be held cleanly as a
    /// Mode B hold-line (`#7`, PR #4362).
    PastSharpOutHoldableConstantR,
    /// Foot passes a sharp outer boundary edge with varying radius (`Size::Law(_)`, PR #4362):
    /// routed up front to [`StripFootRule::S3HoldOnEdgeExistingRoute`] until true characteristic
    /// circle `(X - C)·C' + r r' = 0` lands after #4362 (zero trial/fallback).
    PastSharpOutHoldableVaryingR,
    /// Foot passes a sharp outer boundary edge on a chamfer with a typed angle (cannot be held
    /// on the far edge without losing its angle; polish #2 -> `S4RollPastWarned` under `KeepEdges`).
    PastSharpOutTypedAngleChamfer,
    /// Foot passes a sharp outer boundary edge that cannot be held (or lies along a tangent chain
    /// where hold-line is given up with a warning under `KeepEdges`; `#7`).
    PastSharpOutUnheldOrTangentChain,
    /// Foot passes an inward-turning wall foot forming the far boundary of its face AND
    /// `alone_or_low_top_corner` is true (`PF7858`, `#8`, polish #2: held at wall foot ONLY under
    /// `KeepEdges + WallFoot::Stop`; NEVER keeps wall foot under `CutUnder`!).
    PastWallInFarBoundaryHoldable,
    /// Foot passes an inward-turning wall foot forming the far boundary of its face, sharing a
    /// corner with another picked edge (`!alone_or_low_top_corner`, polish #2: `S4RollPastWarned`
    /// under `KeepEdges + Stop`, `S5CutUnderWall` under `CutUnder`, `S5EndOnWall` under `RollPast + Stop`).
    PastWallInFarBoundarySharedCorner,
    /// Foot passes an inward-turning wall foot standing inside / along part of the face (`#8`).
    PastWallInInterior,
    /// Two or more distinct border types occur along different stretches of the same foot (e.g.,
    /// half-cut sharp drop-off + half rising wall behind the same support face; PR #4510 Pass-2
    /// Body 1 build-order invariance).
    MultiBorderAlongLength,
    /// Foot rolls across a smooth ($G^1$) border onto a continuation face, then hits a sharp outer
    /// border (`S2` followed by `S3`/`S4`).
    SmoothThenSharpOut,
    /// Foot rolls across a smooth ($G^1$) border onto a continuation face, then hits an inward
    /// rising wall (`S2` followed by `S5`).
    SmoothThenWallIn,
    /// The two feet of the strip meet (support faces become tangent; strip vanishes).
    FeetMeet,
    /// Support surface bends tighter than the rolling ball, and pure pre-build geometry check
    /// (mirroring `tight.rs`, never a trial-build) confirms a bridge patch spans the corner (`#10`).
    TightCurvatureBridgeable,
    /// Support surface bends tighter than the rolling ball with no valid bridge (`#10`).
    TightCurvatureUnbuildable,
    /// Spatial refinement could not decide whether this foot stays clear or overflows (PR #4510
    /// Pass-2 Body 4: never silently collapsed into [`Self::OnOwnFace`] / `S1Plain`).
    Undecided,
}

impl FootFact {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 17] = [
        Self::OnOwnFace,
        Self::AtFreeSheetEdge,
        Self::PastSmoothBorder,
        Self::PastSharpOutHoldableConstantR,
        Self::PastSharpOutHoldableVaryingR,
        Self::PastSharpOutTypedAngleChamfer,
        Self::PastSharpOutUnheldOrTangentChain,
        Self::PastWallInFarBoundaryHoldable,
        Self::PastWallInFarBoundarySharedCorner,
        Self::PastWallInInterior,
        Self::MultiBorderAlongLength,
        Self::SmoothThenSharpOut,
        Self::SmoothThenWallIn,
        Self::FeetMeet,
        Self::TightCurvatureBridgeable,
        Self::TightCurvatureUnbuildable,
        Self::Undecided,
    ];

    /// Whether [`crate::reader`] currently populates this fact from real B-Rep geometry.
    #[must_use]
    pub const fn is_reader_implemented(&self) -> bool {
        match self {
            Self::OnOwnFace
            | Self::AtFreeSheetEdge
            | Self::PastSmoothBorder
            | Self::PastSharpOutHoldableConstantR
            | Self::PastSharpOutHoldableVaryingR
            | Self::PastSharpOutTypedAngleChamfer
            | Self::PastSharpOutUnheldOrTangentChain
            | Self::PastWallInFarBoundaryHoldable
            | Self::PastWallInFarBoundarySharedCorner
            | Self::PastWallInInterior
            | Self::MultiBorderAlongLength
            | Self::SmoothThenSharpOut
            | Self::SmoothThenWallIn
            | Self::TightCurvatureBridgeable
            | Self::TightCurvatureUnbuildable
            | Self::Undecided => true,
            Self::FeetMeet => false,
        }
    }
}

/// Closed orthogonal non-local obstacle fact read on one foot's side of the blend band (`#9`).
///
/// Holes (`VoidWholeInsideStrip`, `VoidPartialInStrip`) are strictly separated from [`WallFoot`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ObstacleFact {
    /// No non-local obstacle stands inside the blend band on this side.
    Clear,
    /// A boss or protrusion stands inside the blend band (respects `WallFoot`).
    Boss,
    /// A foreign non-incident wall stands inside the blend band (respects `WallFoot`).
    Wall,
    /// A hole/void mouth lies wholly inside the blend strip (`#9`: independent of `WallFoot`).
    VoidWholeInsideStrip,
    /// A hole/void mouth partially intersects the blend strip (`#9`: independent of `WallFoot`).
    VoidPartialInStrip,
    /// A subsurface hollow/cavity touching neither support loop lies strictly on the material side
    /// of both supports and is broken open by a convex cut (PR #4510 Pass-2 Body 3; impossible on
    /// [`BendSense::ConcaveFill`]).
    SubsurfaceHollowBrokenOpen,
    /// Two or more distinct obstacle kinds stand under the same foot (e.g. a wall and a void, or a
    /// boss and a void — never dropped by a lossy precedence merge).
    MultipleObstacles,
    /// Spatial refinement could not decide whether a foreign obstacle interferes on this side
    /// (PR #4510 Pass-2 Body 4: never silently collapsed into [`Self::Clear`]).
    Undecided,
}

impl ObstacleFact {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 8] = [
        Self::Clear,
        Self::Boss,
        Self::Wall,
        Self::VoidWholeInsideStrip,
        Self::VoidPartialInStrip,
        Self::SubsurfaceHollowBrokenOpen,
        Self::MultipleObstacles,
        Self::Undecided,
    ];

    /// Whether [`crate::reader`] currently populates this fact from real B-Rep geometry.
    #[must_use]
    pub const fn is_reader_implemented(&self) -> bool {
        match self {
            Self::Clear
            | Self::Boss
            | Self::Wall
            | Self::VoidWholeInsideStrip
            | Self::VoidPartialInStrip
            | Self::SubsurfaceHollowBrokenOpen
            | Self::MultipleObstacles
            | Self::Undecided => true,
        }
    }
}

/// Closed strip-foot rule (`S1`–`S7`, composite stretches, and explicit `NoPathUndecided`) selected
/// for one side of a blend edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StripFootRule {
    /// `S1`: Plain strip on its own support face.
    S1Plain,
    /// `S1` (open sheet): Strip bounded cleanly at the sheet's free edge (`#303`).
    S1OpenSheet,
    /// `S2`: Roll smoothly across $G^1$ seam(s) onto the continuation face.
    S2RollSmooth,
    /// `S2` -> `S3`: Roll across $G^1$ border onto continuation face, then hold on sharp outer edge.
    S2RollSmoothThenHoldOnEdge,
    /// `S2` -> `S4`: Roll across $G^1$ border onto continuation face, then roll past sharp outer edge.
    S2RollSmoothThenRollPast,
    /// `S2` -> `S5` (`Stop`): Roll across $G^1$ border onto continuation face, then stop on inward wall.
    S2RollSmoothThenEndOnWall,
    /// `S2` -> `S5` (`CutUnder`): Roll across $G^1$ border onto continuation face, then cut under wall.
    S2RollSmoothThenCutUnderWall,
    /// `S3` (constant radius): Hold the rolling-ball contact on the sharp outer edge (Mode B hold-line).
    S3HoldOnEdge,
    /// `S3` (varying radius, PR #4362): Keep the existing `main` hold-edge route up front until
    /// true characteristic circle `(X - C)·C' + r r' = 0` lands after #4362.
    S3HoldOnEdgeExistingRoute,
    /// `S3` (`PF7858`, `#8`, polish #2): Hold the blend at the far-boundary wall foot (ONLY under
    /// `KeepEdges + WallFoot::Stop` when `alone_or_low_top_corner`).
    S3HoldAtWallFoot,
    /// `S4`: Roll past the sharp outer edge onto the continued surface (`RollPast`).
    S4RollPast,
    /// `S4` (warned, `#7`, polish #2): Roll past an unheld sharp outer edge, typed-angle chamfer,
    /// tangent chain, or shared-corner wall foot under `KeepEdges`, emitting
    /// `NotHonoured::EdgeRolledPast`.
    S4RollPastWarned,
    /// `S5` (`WallFoot::Stop`): Stop the strip against the rising inward wall carried inward.
    S5EndOnWall,
    /// `S5` (`WallFoot::CutUnder`): Cut the strip under the rising wall's foot (always wins over
    /// `KeepEdges` on every `PastWallIn*` variant; polish #2).
    S5CutUnderWall,
    /// Multi-border composite strip combining distinct border rules along different stretches of
    /// the same foot (PR #4510 Pass-2 Body 1).
    MultiBorderComposite,
    /// `S6`: Strip vanishes where its two feet meet.
    S6Vanishes,
    /// `S7` (bridge, `#10`): Bridge a tight corner cylinder with one patch (`tight.rs` / prune).
    S7Bridge,
    /// `S7` (refuse, `#10`): Refuse unbuildable tight curvature fold by name.
    S7Refuse,
    /// Unresolved foot — no concrete path claimed (PR #4510 Pass-2 Body 4; never `S1Plain`).
    NoPathUndecided,
}

impl StripFootRule {
    /// All closed variants, for exhaustive Cartesian testing of [`decide_strip_pair`].
    pub const ALL: [Self; 19] = [
        Self::S1Plain,
        Self::S1OpenSheet,
        Self::S2RollSmooth,
        Self::S2RollSmoothThenHoldOnEdge,
        Self::S2RollSmoothThenRollPast,
        Self::S2RollSmoothThenEndOnWall,
        Self::S2RollSmoothThenCutUnderWall,
        Self::S3HoldOnEdge,
        Self::S3HoldOnEdgeExistingRoute,
        Self::S3HoldAtWallFoot,
        Self::S4RollPast,
        Self::S4RollPastWarned,
        Self::S5EndOnWall,
        Self::S5CutUnderWall,
        Self::MultiBorderComposite,
        Self::S6Vanishes,
        Self::S7Bridge,
        Self::S7Refuse,
        Self::NoPathUndecided,
    ];

    /// Total canonical rank (`0..19`) used to order [`StripPairRule::BothSidesTwoRule`]
    /// symmetrically regardless of face-ID order.
    #[must_use]
    pub const fn rank(self) -> u8 {
        match self {
            Self::S1Plain => 0,
            Self::S1OpenSheet => 1,
            Self::S2RollSmooth => 2,
            Self::S2RollSmoothThenHoldOnEdge => 3,
            Self::S2RollSmoothThenRollPast => 4,
            Self::S2RollSmoothThenEndOnWall => 5,
            Self::S2RollSmoothThenCutUnderWall => 6,
            Self::S3HoldOnEdge => 7,
            Self::S3HoldOnEdgeExistingRoute => 8,
            Self::S3HoldAtWallFoot => 9,
            Self::S4RollPast => 10,
            Self::S4RollPastWarned => 11,
            Self::S5EndOnWall => 12,
            Self::S5CutUnderWall => 13,
            Self::MultiBorderComposite => 14,
            Self::S7Bridge => 15,
            Self::S6Vanishes => 16,
            Self::S7Refuse => 17,
            Self::NoPathUndecided => 18,
        }
    }
}

/// Closed orthogonal obstacle rule (`S8`), paired with [`StripFootRule`] in [`FootDecision`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ObstacleRule {
    /// No obstacle handling needed on this side.
    None,
    /// `S8`: Keep boss feature (`WallFoot::Stop`).
    S8KeepFeature,
    /// `S8`: Clip / stop blend against a non-local foreign wall (`WallFoot::Stop`).
    S8ForeignWall,
    /// `S8`: Cut the blend section under the foreign wall/boss foot (`WallFoot::CutUnder`).
    S8CutUnderForeignWall,
    /// `S8` (hole whole, `#9`): Keep hole/void whole through the strip (independent of `WallFoot`).
    S8KeepHoleWhole,
    /// `S8` (hole partial, `#9`): Trim the hole mouth cleanly onto the strip (independent of `WallFoot`).
    S8TrimHoleMouth,
    /// `S8` (subsurface hollow, Body 3): Convex cut breaks open an interior cavity behind both
    /// support faces and trims the strip cleanly against the hollow.
    S8BreakIntoHollow,
    /// Impossible geometric combination for this [`BendSense`] (e.g., a concave fill adding material
    /// outside the solid cannot break open a subsurface hollow inside the solid).
    ImpossibleForBendSense,
    /// `S8` (composite): Two or more distinct obstacle kinds under the same foot (never dropped).
    S8CompositeObstacles,
    /// Unresolved foreign obstacle — no concrete path claimed (Body 4; never `None`).
    NoPathUndecided,
}

/// Complete per-foot rule decision: one strip-foot rule (`S1`–`S7`) plus one orthogonal
/// obstacle rule (`None` or `S8`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FootDecision {
    /// Border / curvature rule for this foot (`S1`–`S7`).
    pub foot: StripFootRule,
    /// Orthogonal non-local obstacle rule for this side (`None` or `S8`).
    pub obstacle: ObstacleRule,
}

/// Exhaustively decide [`FootDecision`] for one foot of a blend strip (`S1`–`S8`).
///
/// Contains **zero `_` wildcard arms**: every combination of `(BendSense, FootFact, ObstacleFact,
/// OverflowPolicy, WallFootPolicy)` is answered explicitly and verified by the compiler.
#[must_use]
pub const fn decide_foot(
    bend: BendSense,
    fact: FootFact,
    obstacle: ObstacleFact,
    overflow: OverflowPolicy,
    wall_foot: WallFootPolicy,
) -> FootDecision {
    let foot = match (bend, fact, overflow, wall_foot) {
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::OnOwnFace,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S1Plain,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::AtFreeSheetEdge,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S1OpenSheet,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastSmoothBorder,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S2RollSmooth,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::SmoothThenSharpOut,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S2RollSmoothThenHoldOnEdge,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::SmoothThenSharpOut,
            OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S2RollSmoothThenRollPast,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::SmoothThenWallIn,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop,
        ) => StripFootRule::S2RollSmoothThenEndOnWall,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::SmoothThenWallIn,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::CutUnder,
        ) => StripFootRule::S2RollSmoothThenCutUnderWall,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastSharpOutHoldableConstantR,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S3HoldOnEdge,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastSharpOutHoldableVaryingR,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S3HoldOnEdgeExistingRoute,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastSharpOutHoldableConstantR
            | FootFact::PastSharpOutHoldableVaryingR
            | FootFact::PastSharpOutTypedAngleChamfer
            | FootFact::PastSharpOutUnheldOrTangentChain,
            OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S4RollPast,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastSharpOutTypedAngleChamfer | FootFact::PastSharpOutUnheldOrTangentChain,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        )
        | (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastWallInFarBoundarySharedCorner,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop,
        ) => StripFootRule::S4RollPastWarned,
        // Polish #2: `S3HoldAtWallFoot` ONLY when `alone_or_low_top_corner` AND `WallFoot::Stop`!
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastWallInFarBoundaryHoldable,
            OverflowPolicy::KeepEdges,
            WallFootPolicy::Stop,
        ) => StripFootRule::S3HoldAtWallFoot,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastWallInFarBoundaryHoldable | FootFact::PastWallInFarBoundarySharedCorner,
            OverflowPolicy::RollPast,
            WallFootPolicy::Stop,
        )
        | (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastWallInInterior,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop,
        ) => StripFootRule::S5EndOnWall,
        // Polish #2: `WallFoot::CutUnder` ALWAYS cuts under the wall foot, never holds it!
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::PastWallInFarBoundaryHoldable
            | FootFact::PastWallInFarBoundarySharedCorner
            | FootFact::PastWallInInterior,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::CutUnder,
        ) => StripFootRule::S5CutUnderWall,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::MultiBorderAlongLength,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::MultiBorderComposite,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::FeetMeet,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S6Vanishes,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::TightCurvatureBridgeable,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S7Bridge,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::TightCurvatureUnbuildable,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::S7Refuse,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            FootFact::Undecided,
            OverflowPolicy::KeepEdges | OverflowPolicy::RollPast,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => StripFootRule::NoPathUndecided,
    };

    let obs_rule = match (bend, obstacle, wall_foot) {
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::Clear,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::None,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::Boss,
            WallFootPolicy::Stop,
        ) => ObstacleRule::S8KeepFeature,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::Wall,
            WallFootPolicy::Stop,
        ) => ObstacleRule::S8ForeignWall,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::Boss | ObstacleFact::Wall,
            WallFootPolicy::CutUnder,
        ) => ObstacleRule::S8CutUnderForeignWall,
        // Holes are strictly independent of WallFoot (#9).
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::VoidWholeInsideStrip,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::S8KeepHoleWhole,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::VoidPartialInStrip,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::S8TrimHoleMouth,
        // Subsurface hollow (Body 3): convex cut breaks into hollow; impossible for concave fill.
        (
            BendSense::ConvexCut,
            ObstacleFact::SubsurfaceHollowBrokenOpen,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::S8BreakIntoHollow,
        (
            BendSense::ConcaveFill,
            ObstacleFact::SubsurfaceHollowBrokenOpen,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::ImpossibleForBendSense,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::MultipleObstacles,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::S8CompositeObstacles,
        (
            BendSense::ConvexCut | BendSense::ConcaveFill,
            ObstacleFact::Undecided,
            WallFootPolicy::Stop | WallFootPolicy::CutUnder,
        ) => ObstacleRule::NoPathUndecided,
    };

    FootDecision {
        foot,
        obstacle: obs_rule,
    }
}

/// Closed symmetric pairing rule combining both feet (`side 0` and `side 1`) of a single strip.
///
/// Strictly invariant to face-ID swap: `decide_strip_pair(bend, s0, s1) == decide_strip_pair(bend, s1, s0)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StripPairRule {
    /// Both feet stay plain (`S1Plain` + `S1Plain`).
    PlainBothSides,
    /// Open sheet strip bounded at a free sheet edge (`S1OpenSheet` on one or both sides).
    OpenSheetStrip,
    /// One foot stays `S1Plain`, the other carries a single active rule.
    OneSideEvent(StripFootRule),
    /// Both feet carry the exact same non-plain active rule.
    BothSidesSymmetric(StripFootRule),
    /// Both feet carry distinct active rules (`lo.rank() < hi.rank()`, closing all two-rule cases).
    BothSidesTwoRule(StripFootRule, StripFootRule),
    /// Either foot vanishes where the two feet meet (`S6Vanishes`).
    StripVanishes,
    /// Either foot hits unbuildable tight curvature (`S7Refuse`).
    RefuseUnbuildable,
    /// Either foot remained undecided (`NoPathUndecided`).
    NoPathUndecided,
}

/// Exhaustively pair both feet `(s0, s1)` of one strip into a strictly symmetric [`StripPairRule`].
///
/// Contains **zero `_` wildcard arms**: every [`BendSense`] and every [`StripFootRule`] variant is
/// handled explicitly so adding a new foot rule is a compile error here too.
#[must_use]
pub const fn decide_strip_pair(
    bend: BendSense,
    s0: StripFootRule,
    s1: StripFootRule,
) -> StripPairRule {
    // Explicit bend consumption (zero wildcards); bend-specific pair impossibilities go here as
    // future rows tighten.
    match bend {
        BendSense::ConvexCut | BendSense::ConcaveFill => {}
    }

    let (lo, hi) = if s0.rank() <= s1.rank() {
        (s0, s1)
    } else {
        (s1, s0)
    };

    // High-precedence terminal states (`NoPathUndecided` > `S7Refuse` > `S6Vanishes`).
    // Match explicitly on `hi` (which holds the max-rank variant) with zero `_` wildcards!
    match hi {
        StripFootRule::NoPathUndecided => StripPairRule::NoPathUndecided,
        StripFootRule::S7Refuse => StripPairRule::RefuseUnbuildable,
        StripFootRule::S6Vanishes => StripPairRule::StripVanishes,
        StripFootRule::S1Plain => StripPairRule::PlainBothSides,
        StripFootRule::S1OpenSheet => StripPairRule::OpenSheetStrip,
        StripFootRule::S2RollSmooth
        | StripFootRule::S2RollSmoothThenHoldOnEdge
        | StripFootRule::S2RollSmoothThenRollPast
        | StripFootRule::S2RollSmoothThenEndOnWall
        | StripFootRule::S2RollSmoothThenCutUnderWall
        | StripFootRule::S3HoldOnEdge
        | StripFootRule::S3HoldOnEdgeExistingRoute
        | StripFootRule::S3HoldAtWallFoot
        | StripFootRule::S4RollPast
        | StripFootRule::S4RollPastWarned
        | StripFootRule::S5EndOnWall
        | StripFootRule::S5CutUnderWall
        | StripFootRule::MultiBorderComposite
        | StripFootRule::S7Bridge => match lo {
            StripFootRule::S1Plain => StripPairRule::OneSideEvent(hi),
            StripFootRule::S1OpenSheet
            | StripFootRule::S2RollSmooth
            | StripFootRule::S2RollSmoothThenHoldOnEdge
            | StripFootRule::S2RollSmoothThenRollPast
            | StripFootRule::S2RollSmoothThenEndOnWall
            | StripFootRule::S2RollSmoothThenCutUnderWall
            | StripFootRule::S3HoldOnEdge
            | StripFootRule::S3HoldOnEdgeExistingRoute
            | StripFootRule::S3HoldAtWallFoot
            | StripFootRule::S4RollPast
            | StripFootRule::S4RollPastWarned
            | StripFootRule::S5EndOnWall
            | StripFootRule::S5CutUnderWall
            | StripFootRule::MultiBorderComposite
            | StripFootRule::S6Vanishes
            | StripFootRule::S7Bridge
            | StripFootRule::S7Refuse
            | StripFootRule::NoPathUndecided => {
                if lo.rank() == hi.rank() {
                    StripPairRule::BothSidesSymmetric(lo)
                } else {
                    StripPairRule::BothSidesTwoRule(lo, hi)
                }
            }
        },
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// 2. Per-End Facts & Rules (E1–E3, Option A + solidcorex #1–#6 + polish #1)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Closed fact read at one end vertex (or loop status) of a selected blend strip (`#1`–`#6`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EndFact {
    /// The edge's line, or a foot's, enters the solid at the end (blocking wall).
    EntersSolid,
    /// Unasked continuation / end turns away by strictly more than 10° (cut cleanly by the end
    /// face in every style).
    EndTurnGt10Deg,
    /// Unasked continuation turns by at most 10° (stops square under `Square`, runs on to wall
    /// under `RunOn`).
    EndTurnLe10Deg,
    /// Opening beside the edge widens behind the front end wall (`PF11166`, Brett D193).
    WideningOpening,
    /// Level top rises beside the edge within the blend's width (`PF12983`, Brett D209).
    RisingTopBesideEnd,
    /// Material stands over the edge's end (`#4194`: stays under `Square` with warning naming the
    /// overhang; carried on to wall under `RunOn`).
    StandingOverEnd,
    /// The strip terminates on an earlier-blended round face (`#3264`, locked Q#2).
    OnEarlierRound,
    /// True shared corner with another selected strip (delegated to `C1` / `C2`).
    RunsIntoCorner,
    /// Two selected strips end separated only by a short sharp piece (`Square`: stop each square
    /// with warning; `RunOn`: carry both until they meet).
    SeparatedByShortSharpPiece,
    /// Closed periodic ring with no free ends.
    ClosedLoop,
    /// A short unpicked/picked piece is used up before the turn (`end_fits::used_up`, `#3336`).
    UsedUpBeforeTurn,
    /// Two ends cross on the strip before reaching the end face (`ends_clear`, `#3094`).
    EndsCrossOnStrip,
}

impl EndFact {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 12] = [
        Self::EntersSolid,
        Self::EndTurnGt10Deg,
        Self::EndTurnLe10Deg,
        Self::WideningOpening,
        Self::RisingTopBesideEnd,
        Self::StandingOverEnd,
        Self::OnEarlierRound,
        Self::RunsIntoCorner,
        Self::SeparatedByShortSharpPiece,
        Self::ClosedLoop,
        Self::UsedUpBeforeTurn,
        Self::EndsCrossOnStrip,
    ];

    /// Whether [`crate::reader`] currently populates this fact from real B-Rep geometry.
    #[must_use]
    pub const fn is_reader_implemented(&self) -> bool {
        match self {
            Self::EntersSolid
            | Self::EndTurnGt10Deg
            | Self::EndTurnLe10Deg
            | Self::WideningOpening
            | Self::RisingTopBesideEnd
            | Self::OnEarlierRound
            | Self::RunsIntoCorner
            | Self::ClosedLoop => true,
            Self::StandingOverEnd
            | Self::SeparatedByShortSharpPiece
            | Self::UsedUpBeforeTurn
            | Self::EndsCrossOnStrip => false,
        }
    }
}

/// Closed end rule (`E1`–`E3` + explicit legacy `AsBefore` routes; ZERO `"or"` cells!).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EndRule {
    /// `E1`: Stop flat / square where the picked edge ends.
    E1StopFlat,
    /// `E1` (`PF12983`): Stop on the level face under a rising top and emit
    /// `WarningKind::BlendStoppedUnderRise`.
    E1StopUnderRise,
    /// `E1` (`#4194`): Stop at the picked edge's end under overhanging material and emit a warning
    /// naming what stays.
    E1StopUnderOverhang,
    /// `E1` (`#3264`): Stop cleanly on the earlier-blended round face.
    E1StopAtEarlierRound,
    /// `E1`: Stop each strip square at the short sharp separator with a warning.
    E1StopEachSquareWithWarning,
    /// `E2`: Cut cleanly by the end face (every style for `EndTurnGt10Deg`).
    E2CutByEndFace,
    /// `E3`: Run straight on until material ends or hits a blocking wall.
    E3CarryOnToWall,
    /// `E3` (`PF11166`): Run straight on over a widening opening to the wall behind it, emitting
    /// `WarningKind::BlendRanPastEnd`.
    E3CarryOnToWideningWall,
    /// `E3` (`PF12983`): Run straight on up to the rising top beside the end.
    E3CarryOnToRisingTop,
    /// `E3` (`#3264`): Run on over the earlier-blended round face.
    E3CarryOnOverEarlierRound,
    /// `E3`: Carry both strips past the short sharp separator until they meet.
    E3CarryBothUntilMeet,
    /// Polish #1: `AsBefore` with `OldRule::NoEquivalent` routed to the old end route.
    LegacyRouteNoEquivalent,
    /// Polish #1: `AsBefore` with `OldRule::Unknown` routed to the old end route.
    LegacyRouteUnknown,
    /// Delegated to the corner rule (`C1` or `C2`) at this vertex.
    DelegatedToCorner,
    /// Closed ring — no end cap required.
    ClosedRing,
    /// Short piece swallowed before the turn — resolved by carry-on / swallowing pass.
    SwallowedBeforeTurn,
    /// Ends cross on the strip — refused by name (`ends_clear`).
    RefuseEndsCross,
}

/// Exhaustively decide [`EndRule`] for one end of a blend strip (`E1`–`E3`) from a
/// [`ResolvedEndStyle`] produced by [`resolve_end_style`].
///
/// Contains **zero `_` wildcard arms** and **zero `"or"` cells**.
#[must_use]
pub const fn decide_end(fact: EndFact, style: ResolvedEndStyle) -> EndRule {
    match (fact, style) {
        (
            EndFact::EntersSolid | EndFact::EndTurnLe10Deg | EndFact::WideningOpening,
            ResolvedEndStyle::Square,
        ) => EndRule::E1StopFlat,
        (
            EndFact::EntersSolid | EndFact::EndTurnLe10Deg | EndFact::StandingOverEnd,
            ResolvedEndStyle::RunOn,
        ) => EndRule::E3CarryOnToWall,
        (EndFact::WideningOpening, ResolvedEndStyle::RunOn) => EndRule::E3CarryOnToWideningWall,
        (EndFact::RisingTopBesideEnd, ResolvedEndStyle::Square) => EndRule::E1StopUnderRise,
        (EndFact::RisingTopBesideEnd, ResolvedEndStyle::RunOn) => EndRule::E3CarryOnToRisingTop,
        (EndFact::StandingOverEnd, ResolvedEndStyle::Square) => EndRule::E1StopUnderOverhang,
        (EndFact::OnEarlierRound, ResolvedEndStyle::Square) => EndRule::E1StopAtEarlierRound,
        (EndFact::OnEarlierRound, ResolvedEndStyle::RunOn) => EndRule::E3CarryOnOverEarlierRound,
        (EndFact::SeparatedByShortSharpPiece, ResolvedEndStyle::Square) => {
            EndRule::E1StopEachSquareWithWarning
        }
        (EndFact::SeparatedByShortSharpPiece, ResolvedEndStyle::RunOn) => {
            EndRule::E3CarryBothUntilMeet
        }
        // Polish #1: explicit `AsBefore` non-equivalent / unknown ends route to the old end route.
        (
            EndFact::EntersSolid
            | EndFact::EndTurnLe10Deg
            | EndFact::WideningOpening
            | EndFact::RisingTopBesideEnd
            | EndFact::StandingOverEnd
            | EndFact::OnEarlierRound
            | EndFact::SeparatedByShortSharpPiece,
            ResolvedEndStyle::LegacyNoEquivalent,
        ) => EndRule::LegacyRouteNoEquivalent,
        (
            EndFact::EntersSolid
            | EndFact::EndTurnLe10Deg
            | EndFact::WideningOpening
            | EndFact::RisingTopBesideEnd
            | EndFact::StandingOverEnd
            | EndFact::OnEarlierRound
            | EndFact::SeparatedByShortSharpPiece,
            ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::LegacyRouteUnknown,
        (
            EndFact::EndTurnGt10Deg,
            ResolvedEndStyle::Square
            | ResolvedEndStyle::RunOn
            | ResolvedEndStyle::LegacyNoEquivalent
            | ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::E2CutByEndFace,
        (
            EndFact::RunsIntoCorner,
            ResolvedEndStyle::Square
            | ResolvedEndStyle::RunOn
            | ResolvedEndStyle::LegacyNoEquivalent
            | ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::DelegatedToCorner,
        (
            EndFact::ClosedLoop,
            ResolvedEndStyle::Square
            | ResolvedEndStyle::RunOn
            | ResolvedEndStyle::LegacyNoEquivalent
            | ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::ClosedRing,
        (
            EndFact::UsedUpBeforeTurn,
            ResolvedEndStyle::Square
            | ResolvedEndStyle::RunOn
            | ResolvedEndStyle::LegacyNoEquivalent
            | ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::SwallowedBeforeTurn,
        (
            EndFact::EndsCrossOnStrip,
            ResolvedEndStyle::Square
            | ResolvedEndStyle::RunOn
            | ResolvedEndStyle::LegacyNoEquivalent
            | ResolvedEndStyle::LegacyUnknown,
        ) => EndRule::RefuseEndsCross,
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// 3. Per-Face / Network Fit Facts & Rules (F1–F3, solidcorex #11–#12 & polish #5)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Closed fact read for how blend bands fit together on a shared face or across the whole part.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FitFact {
    /// All blend bands on the shared face stay strictly apart.
    BandsApart,
    /// Two equal-sized same-bend rounds overlap on a narrow flat (`#11`: single round keeping far edge).
    NarrowFlatEqualOverlap,
    /// Two unequal same-bend rounds overlap on a narrow flat (`#11`: larger round with notice).
    NarrowFlatUnequalOverlap,
    /// Two same-bend blends collide head-on across a parallel rib/saddle (`#11`: ridge merge).
    ParallelRibOverlap,
    /// Two rounds meet and cannot both hold their far edges (`#11`: give up far-edge hold with warning).
    TwoRoundsCantBothHoldFarEdge,
    /// Isolated opposite-bend overlap on a low step riser (neither edge shares a corner with
    /// another picked edge; `#12` & polish #5 -> `F2MixedTopFirst`).
    LowStepMixedOverlapIsolated,
    /// Low-step opposite-bend overlap meeting another picked edge at a corner (polish #5 ->
    /// `F2LowStepAtCorner`, does NOT apply the isolated top-first law).
    LowStepMixedOverlapAtCorner,
    /// Low step where the lower flat is too narrow (`#12`: keep today's shape with notice).
    LowStepNarrowLowerFlat,
    /// General opposite-bend band overlap (not a low-step riser; governed by §10 Q#1 policy).
    GeneralMixedBandOverlap,
    /// Two same-bend opposing bands meet tangentially, using up the shared face exactly
    /// (`|combined_reach - face_width| <= 10 * res`, [`crate::tier3::FullRoundTouchEvent`]).
    FaceUsedUpExact,
    /// One single edge's blend consumes an entire flat top face (`used_up::find`).
    FaceConsumedBySingleEdge,
    /// All edges of a solid/polygon are consumed at or past the whole-part limit
    /// (`ball_filled::ahead` / `taken_whole::taken_whole`).
    WholePartConsumed,
}

impl FitFact {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 12] = [
        Self::BandsApart,
        Self::NarrowFlatEqualOverlap,
        Self::NarrowFlatUnequalOverlap,
        Self::ParallelRibOverlap,
        Self::TwoRoundsCantBothHoldFarEdge,
        Self::LowStepMixedOverlapIsolated,
        Self::LowStepMixedOverlapAtCorner,
        Self::LowStepNarrowLowerFlat,
        Self::GeneralMixedBandOverlap,
        Self::FaceUsedUpExact,
        Self::FaceConsumedBySingleEdge,
        Self::WholePartConsumed,
    ];

    /// Whether [`crate::reader`] currently populates this fact from real B-Rep geometry.
    #[must_use]
    pub const fn is_reader_implemented(&self) -> bool {
        match self {
            Self::BandsApart
            | Self::ParallelRibOverlap
            | Self::LowStepMixedOverlapIsolated
            | Self::LowStepMixedOverlapAtCorner
            | Self::FaceUsedUpExact
            | Self::FaceConsumedBySingleEdge
            | Self::WholePartConsumed => true,
            Self::NarrowFlatEqualOverlap
            | Self::NarrowFlatUnequalOverlap
            | Self::TwoRoundsCantBothHoldFarEdge
            | Self::LowStepNarrowLowerFlat
            | Self::GeneralMixedBandOverlap => false,
        }
    }
}

/// Closed network / fit rule (`F1`–`F3`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FitRule {
    /// `F1`: Bands stay apart — build all together in one pass.
    F1AllTogether,
    /// `F2` (`#11`): Narrow flat with equal same-bend overlap — single round keeping far edge.
    F2SingleRoundKeepFarEdge,
    /// `F2` (`#11`): Narrow flat with unequal same-bend overlap — larger round with notice.
    F2SingleRoundLargerWithNotice,
    /// `F2` (`#11`): Parallel rib overlap — merge colliding blends at ridge (`rib_ridge`).
    F2ParallelRibRidge,
    /// `F2` (`#11`): Two rounds cannot both hold far edge — give up far-edge hold with warning.
    F2GiveUpFarEdgeHoldWithWarning,
    /// `F2` (`#12`, polish #5): Isolated low-step opposite-bend overlap — top-first / S-join.
    F2MixedTopFirst,
    /// `F2` (polish #5): Low step at a corner — does NOT apply the isolated top-first law.
    F2LowStepAtCorner,
    /// `F2` (`#12`): Low step with lower flat too narrow — keep today's shape with notice.
    F2LowStepKeepTodayWithNotice,
    /// `F2` (general mixed overlap, §10 Q#1): Outside (convex) pass first, then inside (concave).
    F2MixedOutsideFirst,
    /// `F2` (general mixed overlap, §10 Q#1): Simultaneous tangent S-curve join.
    F2MixedSimultaneousSJoin,
    /// `F2` (general mixed overlap, §10 Q#1): Refuse general opposite-bend overlap by name.
    F2MixedRefuseNamed,
    /// `F3`: Exact full-round touch — two opposing strips meet tangentially in the core engine.
    F3FullRoundExact,
    /// `F3`: Single edge consumes flat top face (`used_up::build`, then recurse on remaining asks).
    F3UsedUpTop,
    /// `F3`: Whole-part or polygon limit (`ball_filled` / `taken_whole`).
    F3WholePartLimit,
}

/// Exhaustively decide [`FitRule`] for a shared face or whole-part network (`F1`–`F3`).
///
/// Contains **zero `_` wildcard arms**.
#[must_use]
pub const fn decide_fit(fact: FitFact, policy: MixedOverlapPolicy) -> FitRule {
    match (fact, policy) {
        (
            FitFact::BandsApart,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F1AllTogether,
        (
            FitFact::NarrowFlatEqualOverlap,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2SingleRoundKeepFarEdge,
        (
            FitFact::NarrowFlatUnequalOverlap,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2SingleRoundLargerWithNotice,
        (
            FitFact::ParallelRibOverlap,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2ParallelRibRidge,
        (
            FitFact::TwoRoundsCantBothHoldFarEdge,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2GiveUpFarEdgeHoldWithWarning,
        (
            FitFact::LowStepMixedOverlapIsolated,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2MixedTopFirst,
        (
            FitFact::LowStepMixedOverlapAtCorner,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2LowStepAtCorner,
        (
            FitFact::LowStepNarrowLowerFlat,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F2LowStepKeepTodayWithNotice,
        (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::OutsideFirst) => {
            FitRule::F2MixedOutsideFirst
        }
        (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::SimultaneousSJoin) => {
            FitRule::F2MixedSimultaneousSJoin
        }
        (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::RefuseNamed) => {
            FitRule::F2MixedRefuseNamed
        }
        (
            FitFact::FaceUsedUpExact,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F3FullRoundExact,
        (
            FitFact::FaceConsumedBySingleEdge,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F3UsedUpTop,
        (
            FitFact::WholePartConsumed,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => FitRule::F3WholePartLimit,
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// 4. Corner Facts & Rules (C1, C2 Path A / Path B, pure geometric predicates, polish #3–#4)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Closed pure-geometric fact read at a vertex where two or more selected strips meet
/// (zero hidden trial-build flags; mirrors `corner::classify`'s pure geometric predicates).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CornerFact {
    /// Two strips of equal size/section and one bend meet tangentially (`JoinKind::Plain`/`Cliff`).
    TwoTangentEqual,
    /// Two strips of unequal size or section meet tangentially (`JoinKind::Unequal`).
    TwoTangentUnequal,
    /// Two strips of one bend meet at an angle (`CornerKind::Turn`).
    TwoAtAngleSameBend,
    /// One convex and one concave strip meet at an angle (`CornerKind::Mixed`).
    TwoAtAngleMixed,
    /// Three or more strips of one bend whose border lies tangent on one exact sphere, plane,
    /// or torus (Path A).
    ThreeOrMoreExact,
    /// Three same-bend strips on planar supports with unequal circular radii (e.g. `(1, 1, 4)`
    /// at a cube corner) that today's single-face `Auto` fill describes directly (PR #4473:
    /// stays on today's fill under `Auto`/`RollingBall`, uses general hole under `Setback`).
    ThreeOrMoreSingleFaceFill,
    /// Three or more strips of one bend that today's single-face fill cannot describe (e.g.
    /// 4+ planes without a common tangent ball, or curved/non-circle corners), requiring a
    /// general $N$-sided corner fill (Path B).
    ThreeOrMoreGeneral,
    /// Three or more strips of mixed bends meeting at a vertex.
    ThreeOrMoreMixed,
}

impl CornerFact {
    /// All closed variants, for exhaustive Cartesian testing.
    pub const ALL: [Self; 8] = [
        Self::TwoTangentEqual,
        Self::TwoTangentUnequal,
        Self::TwoAtAngleSameBend,
        Self::TwoAtAngleMixed,
        Self::ThreeOrMoreExact,
        Self::ThreeOrMoreSingleFaceFill,
        Self::ThreeOrMoreGeneral,
        Self::ThreeOrMoreMixed,
    ];

    /// Whether [`crate::reader`] currently populates this fact from real B-Rep geometry.
    #[must_use]
    pub const fn is_reader_implemented(&self) -> bool {
        match self {
            Self::TwoTangentEqual
            | Self::TwoTangentUnequal
            | Self::TwoAtAngleSameBend
            | Self::TwoAtAngleMixed
            | Self::ThreeOrMoreExact
            | Self::ThreeOrMoreSingleFaceFill
            | Self::ThreeOrMoreGeneral
            | Self::ThreeOrMoreMixed => true,
        }
    }
}

/// Closed corner rule (`C1`, `C2PathAExact`, `C2TodayFill`, `C2PathBGeneralHole`, polish #3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CornerRule {
    /// Smooth tangent continuation sharing one section (`Auto`, `Setback`, `RollingBall` alike).
    TangentJoin,
    /// Smooth tangent transition between unequal sizes or sections (`Auto`, `Setback`, `RollingBall`).
    UnequalTangentTransition,
    /// `C1` (`Auto`): Mitre or swept turn of two strips of one bend.
    C1,
    /// `C1` (`Setback`, polish #3): Explicit setback turn or typed refusal (never silent mitre!).
    C1SetbackOrRefuse,
    /// `C1` (`RollingBall`, polish #3): Explicit rolling-ball swept turn or typed refusal.
    C1SweptTurnOrRefuse,
    /// `C1` mixed (`Auto`, §10 Q#1): Two-pass mixed corner ordered according to [`MixedOverlapPolicy`].
    C1Mixed {
        /// Policy controlling mixed-bend ordering.
        policy: MixedOverlapPolicy,
    },
    /// `C1` mixed refused by name under [`MixedOverlapPolicy::RefuseNamed`].
    C1MixedRefuseNamed,
    /// `C2` Path A: Exact analytic corner (sphere, plane, torus, suitcase).
    C2PathAExact,
    /// `C2` today's single-face `Auto` fill (e.g. unequal 3-edge `(1, 1, 4)` planar corner,
    /// PR #4473 — chosen up front from geometry, not by retrying).
    C2TodayFill,
    /// `C2` Path B: General $N$-sided corner fill (setback / Gregory hole fill) for corners
    /// today's single-face fill cannot describe or when `Setback` is explicitly requested.
    C2PathBGeneralHole,
    /// `C2` mixed (`Auto`): Two-pass or $N \times N$ mixed corner fill.
    C2Mixed {
        /// Policy controlling mixed-bend ordering.
        policy: MixedOverlapPolicy,
    },
    /// `C2` mixed refused by name under [`MixedOverlapPolicy::RefuseNamed`].
    C2MixedRefuseNamed,
    /// `RollingBall` on mixed corner (polish #3): two-pass rolling-ball mixed corner or typed refusal.
    MixedTwoPassOrRefuse {
        /// Policy controlling mixed-bend ordering.
        policy: MixedOverlapPolicy,
    },
    /// Explicit `CornerChoice::Setback` refused on a mixed-bend corner (`SetbackStyleWhy::Mixed`, polish #3).
    RefuseMixedSetback,
    /// Explicit `CornerChoice::RollingBall` refused where no rolling ball fits (`RollingBallWhy`).
    RefuseRollingBallOnGeneral,
}

/// Exhaustively decide [`CornerRule`] from pure geometric [`CornerFact`], [`CornerPolicy`], and
/// [`MixedOverlapPolicy`] with zero hidden trial-build flags (polish #3–#4).
///
/// Contains **zero `_` wildcard arms**.
#[must_use]
pub const fn decide_corner(
    fact: CornerFact,
    corner_policy: CornerPolicy,
    mixed_policy: MixedOverlapPolicy,
) -> CornerRule {
    match (fact, corner_policy, mixed_policy) {
        // Polish #3: tangent joins always behave as `Auto` even under `Setback` or `RollingBall`.
        (
            CornerFact::TwoTangentEqual,
            CornerPolicy::Auto | CornerPolicy::Setback | CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::TangentJoin,
        (
            CornerFact::TwoTangentUnequal,
            CornerPolicy::Auto | CornerPolicy::Setback | CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::UnequalTangentTransition,

        // Polish #3: `TwoAtAngleSameBend` distinguishes `Auto` vs `Setback` vs `RollingBall`.
        (
            CornerFact::TwoAtAngleSameBend,
            CornerPolicy::Auto,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C1,
        (
            CornerFact::TwoAtAngleSameBend,
            CornerPolicy::Setback,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C1SetbackOrRefuse,
        (
            CornerFact::TwoAtAngleSameBend,
            CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C1SweptTurnOrRefuse,

        // 3+ same-bend corners: Path A exact vs today's single-face fill vs Path B general hole.
        (
            CornerFact::ThreeOrMoreExact,
            CornerPolicy::Auto | CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C2PathAExact,
        (
            CornerFact::ThreeOrMoreSingleFaceFill,
            CornerPolicy::Auto | CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C2TodayFill,
        (
            CornerFact::ThreeOrMoreExact | CornerFact::ThreeOrMoreSingleFaceFill,
            CornerPolicy::Setback,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        )
        | (
            CornerFact::ThreeOrMoreGeneral,
            CornerPolicy::Auto | CornerPolicy::Setback,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C2PathBGeneralHole,
        (
            CornerFact::ThreeOrMoreGeneral,
            CornerPolicy::RollingBall,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::RefuseRollingBallOnGeneral,

        // Polish #3: mixed-bend corners under `Setback` ALWAYS refuse (`RefuseMixedSetback`).
        (
            CornerFact::TwoAtAngleMixed | CornerFact::ThreeOrMoreMixed,
            CornerPolicy::Setback,
            MixedOverlapPolicy::OutsideFirst
            | MixedOverlapPolicy::SimultaneousSJoin
            | MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::RefuseMixedSetback,

        // Mixed-bend corners under `Auto`.
        (
            CornerFact::TwoAtAngleMixed,
            CornerPolicy::Auto,
            policy @ (MixedOverlapPolicy::OutsideFirst | MixedOverlapPolicy::SimultaneousSJoin),
        ) => CornerRule::C1Mixed { policy },
        (
            CornerFact::TwoAtAngleMixed,
            CornerPolicy::Auto | CornerPolicy::RollingBall,
            MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C1MixedRefuseNamed,
        (
            CornerFact::ThreeOrMoreMixed,
            CornerPolicy::Auto,
            policy @ (MixedOverlapPolicy::OutsideFirst | MixedOverlapPolicy::SimultaneousSJoin),
        ) => CornerRule::C2Mixed { policy },
        (
            CornerFact::ThreeOrMoreMixed,
            CornerPolicy::Auto | CornerPolicy::RollingBall,
            MixedOverlapPolicy::RefuseNamed,
        ) => CornerRule::C2MixedRefuseNamed,

        // Polish #3: mixed-bend corners under `RollingBall` -> `MixedTwoPassOrRefuse`.
        (
            CornerFact::TwoAtAngleMixed | CornerFact::ThreeOrMoreMixed,
            CornerPolicy::RollingBall,
            policy @ (MixedOverlapPolicy::OutsideFirst | MixedOverlapPolicy::SimultaneousSJoin),
        ) => CornerRule::MixedTwoPassOrRefuse { policy },
    }
}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// 5. Explicit UnreadFact Refusal Enum (§10 Q#4 — never coerce unreadable facts to `false`)
// ─────────────────────────────────────────────────────────────────────────────────────────────

/// Named refusal when the single-pass read-only [`crate::reader`] cannot determine a required
/// geometric or topological fact (`blend-selection-gist.md` §3 & §10 Q#4).
///
/// Unreadable facts are **never** silently coerced to `false`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UnreadFact {
    /// An asked edge ID does not exist in the normalized body.
    MissingEdge(EdgeId),
    /// A selected edge has neither 1 (free sheet edge) nor 2 (manifold) incident faces,
    /// and no wedge pick disambiguated it.
    NonManifoldEdge {
        /// The ambiguous edge.
        edge: EdgeId,
        /// Number of incident faces found.
        face_count: usize,
    },
    /// An asked edge has no evaluable curve geometry.
    NoEdgeCurve(EdgeId),
    /// The dihedral angle or convexity of the edge could not be determined from its surfaces.
    ConvexityUnread(EdgeId),
    /// A support face referenced by an edge could not be read or its outward normal failed.
    SupportFaceUnread {
        /// Selected edge.
        edge: EdgeId,
        /// Support face that could not be read.
        face: FaceId,
    },
    /// A corner vertex's ball/sphere tangency predicate could not be read (`CornerRoute::BallUnread`).
    CornerBallUnread {
        /// Corner vertex whose ball tangency was unreadable.
        vertex: VertexId,
    },
    /// A certified rail-vs-seam crossing query could not be decided.
    SeamCrossingUnread {
        /// Selected edge.
        edge: EdgeId,
        /// Support face.
        face: FaceId,
    },
    /// A strip end could not be read (`EndChoice::Unread`, `NoChoice::BehindUnread`, or missing
    /// end vertex/normal; review #8 — never defaulted to `EndTurnGt10Deg`).
    EndUnread {
        /// Selected edge.
        edge: EdgeId,
        /// Unreadable end vertex.
        vertex: VertexId,
    },
}

impl UnreadFact {
    /// Stable classification kind for structured error reporting.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::MissingEdge(_) | Self::NonManifoldEdge { .. } | Self::NoEdgeCurve(_) => {
                ErrorKind::Refused
            }
            Self::ConvexityUnread(_)
            | Self::SupportFaceUnread { .. }
            | Self::CornerBallUnread { .. }
            | Self::SeamCrossingUnread { .. }
            | Self::EndUnread { .. } => ErrorKind::Unsupported,
        }
    }

    /// Stable machine-readable name of this unreadable fact.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::MissingEdge(_) => "blend_unread_missing_edge",
            Self::NonManifoldEdge { .. } => "blend_unread_non_manifold_edge",
            Self::NoEdgeCurve(_) => "blend_unread_no_edge_curve",
            Self::ConvexityUnread(_) => "blend_unread_convexity",
            Self::SupportFaceUnread { .. } => "blend_unread_support_face",
            Self::CornerBallUnread { .. } => "blend_unread_corner_ball",
            Self::SeamCrossingUnread { .. } => "blend_unread_seam_crossing",
            Self::EndUnread { .. } => "blend_unread_end",
        }
    }
}

impl scx_brep::Located for UnreadFact {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::MissingEdge(edge)
            | Self::NonManifoldEdge { edge, .. }
            | Self::NoEdgeCurve(edge)
            | Self::ConvexityUnread(edge) => edge.loci(),
            Self::SupportFaceUnread { edge, face } | Self::SeamCrossingUnread { edge, face } => {
                [edge.loci(), face.loci()].concat()
            }
            Self::CornerBallUnread { vertex } => vertex.loci(),
            Self::EndUnread { edge, vertex } => [edge.loci(), vertex.loci()].concat(),
        }
    }
}

impl fmt::Display for UnreadFact {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingEdge(_) => f.write_str("a selected blend edge does not exist in the body"),
            Self::NonManifoldEdge { face_count, .. } => write!(
                f,
                "a selected blend edge has {face_count} incident faces (expected 1 or 2)"
            ),
            Self::NoEdgeCurve(_) => f.write_str("a selected blend edge has no evaluable curve"),
            Self::ConvexityUnread(_) => {
                f.write_str("the convexity of a selected blend edge could not be read")
            }
            Self::SupportFaceUnread { .. } => {
                f.write_str("a support face of a selected blend edge could not be read")
            }
            Self::CornerBallUnread { .. } => {
                f.write_str("the corner ball tangency predicate at a vertex could not be read")
            }
            Self::SeamCrossingUnread { .. } => {
                f.write_str("a certified rail-vs-seam crossing could not be read")
            }
            Self::EndUnread { .. } => {
                f.write_str("an end of a selected blend edge could not be read")
            }
        }
    }
}

impl std::error::Error for UnreadFact {}

// ─────────────────────────────────────────────────────────────────────────────────────────────
// Zero-Body Exhaustive Cartesian Combination Tests
// ─────────────────────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhaustive_foot_and_obstacle_cartesian_combinations() {
        let mut count = 0_usize;
        for &bend in &BendSense::ALL {
            for &foot in &FootFact::ALL {
                for &obstacle in &ObstacleFact::ALL {
                    for &overflow in &OverflowPolicy::ALL {
                        for &wall_foot in &WallFootPolicy::ALL {
                            let d = decide_foot(bend, foot, obstacle, overflow, wall_foot);
                            count += 1;

                            let expected_foot = match (foot, overflow, wall_foot) {
                                (FootFact::OnOwnFace, _, _) => StripFootRule::S1Plain,
                                (FootFact::AtFreeSheetEdge, _, _) => StripFootRule::S1OpenSheet,
                                (FootFact::PastSmoothBorder, _, _) => StripFootRule::S2RollSmooth,
                                (FootFact::SmoothThenSharpOut, OverflowPolicy::KeepEdges, _) => {
                                    StripFootRule::S2RollSmoothThenHoldOnEdge
                                }
                                (FootFact::SmoothThenSharpOut, OverflowPolicy::RollPast, _) => {
                                    StripFootRule::S2RollSmoothThenRollPast
                                }
                                (FootFact::SmoothThenWallIn, _, WallFootPolicy::Stop) => {
                                    StripFootRule::S2RollSmoothThenEndOnWall
                                }
                                (FootFact::SmoothThenWallIn, _, WallFootPolicy::CutUnder) => {
                                    StripFootRule::S2RollSmoothThenCutUnderWall
                                }
                                (
                                    FootFact::PastSharpOutHoldableConstantR,
                                    OverflowPolicy::KeepEdges,
                                    _,
                                ) => StripFootRule::S3HoldOnEdge,
                                (
                                    FootFact::PastSharpOutHoldableVaryingR,
                                    OverflowPolicy::KeepEdges,
                                    _,
                                ) => StripFootRule::S3HoldOnEdgeExistingRoute,
                                (
                                    FootFact::PastSharpOutHoldableConstantR
                                    | FootFact::PastSharpOutHoldableVaryingR
                                    | FootFact::PastSharpOutTypedAngleChamfer
                                    | FootFact::PastSharpOutUnheldOrTangentChain,
                                    OverflowPolicy::RollPast,
                                    _,
                                ) => StripFootRule::S4RollPast,
                                (
                                    FootFact::PastSharpOutTypedAngleChamfer
                                    | FootFact::PastSharpOutUnheldOrTangentChain,
                                    OverflowPolicy::KeepEdges,
                                    _,
                                )
                                | (
                                    FootFact::PastWallInFarBoundarySharedCorner,
                                    OverflowPolicy::KeepEdges,
                                    WallFootPolicy::Stop,
                                ) => StripFootRule::S4RollPastWarned,
                                (
                                    FootFact::PastWallInFarBoundaryHoldable,
                                    OverflowPolicy::KeepEdges,
                                    WallFootPolicy::Stop,
                                ) => StripFootRule::S3HoldAtWallFoot,
                                (
                                    FootFact::PastWallInFarBoundaryHoldable
                                    | FootFact::PastWallInFarBoundarySharedCorner,
                                    OverflowPolicy::RollPast,
                                    WallFootPolicy::Stop,
                                )
                                | (FootFact::PastWallInInterior, _, WallFootPolicy::Stop) => {
                                    StripFootRule::S5EndOnWall
                                }
                                (
                                    FootFact::PastWallInFarBoundaryHoldable
                                    | FootFact::PastWallInFarBoundarySharedCorner
                                    | FootFact::PastWallInInterior,
                                    _,
                                    WallFootPolicy::CutUnder,
                                ) => StripFootRule::S5CutUnderWall,
                                (FootFact::MultiBorderAlongLength, _, _) => {
                                    StripFootRule::MultiBorderComposite
                                }
                                (FootFact::FeetMeet, _, _) => StripFootRule::S6Vanishes,
                                (FootFact::TightCurvatureBridgeable, _, _) => {
                                    StripFootRule::S7Bridge
                                }
                                (FootFact::TightCurvatureUnbuildable, _, _) => {
                                    StripFootRule::S7Refuse
                                }
                                (FootFact::Undecided, _, _) => StripFootRule::NoPathUndecided,
                            };
                            assert_eq!(d.foot, expected_foot);

                            // #9: holes are strictly independent of WallFoot!
                            // Body 3: SubsurfaceHollowBrokenOpen is S8BreakIntoHollow on ConvexCut
                            // and ImpossibleForBendSense on ConcaveFill!
                            let expected_obs = match (bend, obstacle, wall_foot) {
                                (_, ObstacleFact::Clear, _) => ObstacleRule::None,
                                (_, ObstacleFact::Boss, WallFootPolicy::Stop) => {
                                    ObstacleRule::S8KeepFeature
                                }
                                (_, ObstacleFact::Wall, WallFootPolicy::Stop) => {
                                    ObstacleRule::S8ForeignWall
                                }
                                (
                                    _,
                                    ObstacleFact::Boss | ObstacleFact::Wall,
                                    WallFootPolicy::CutUnder,
                                ) => ObstacleRule::S8CutUnderForeignWall,
                                (_, ObstacleFact::VoidWholeInsideStrip, _) => {
                                    ObstacleRule::S8KeepHoleWhole
                                }
                                (_, ObstacleFact::VoidPartialInStrip, _) => {
                                    ObstacleRule::S8TrimHoleMouth
                                }
                                (
                                    BendSense::ConvexCut,
                                    ObstacleFact::SubsurfaceHollowBrokenOpen,
                                    _,
                                ) => ObstacleRule::S8BreakIntoHollow,
                                (
                                    BendSense::ConcaveFill,
                                    ObstacleFact::SubsurfaceHollowBrokenOpen,
                                    _,
                                ) => ObstacleRule::ImpossibleForBendSense,
                                (_, ObstacleFact::MultipleObstacles, _) => {
                                    ObstacleRule::S8CompositeObstacles
                                }
                                (_, ObstacleFact::Undecided, _) => ObstacleRule::NoPathUndecided,
                            };
                            assert_eq!(d.obstacle, expected_obs);
                        }
                    }
                }
            }
        }
        // 2 BendSense * 17 FootFact * 8 ObstacleFact * 2 OverflowPolicy * 2 WallFootPolicy = 1088
        assert_eq!(count, 1088);
    }

    #[test]
    fn exhaustive_strip_pair_cartesian_combinations_and_symmetry() {
        let mut count = 0_usize;
        for &bend in &BendSense::ALL {
            for &s0 in &StripFootRule::ALL {
                for &s1 in &StripFootRule::ALL {
                    let r01 = decide_strip_pair(bend, s0, s1);
                    let r10 = decide_strip_pair(bend, s1, s0);
                    count += 1;
                    // Strict face-ID-swap symmetry across all 722 combinations.
                    assert_eq!(
                        r01, r10,
                        "decide_strip_pair must be symmetric for ({bend:?}, {s0:?}, {s1:?})"
                    );
                    if s0 == StripFootRule::NoPathUndecided || s1 == StripFootRule::NoPathUndecided
                    {
                        assert_eq!(r01, StripPairRule::NoPathUndecided);
                    } else if s0 == StripFootRule::S7Refuse || s1 == StripFootRule::S7Refuse {
                        assert_eq!(r01, StripPairRule::RefuseUnbuildable);
                    } else if s0 == StripFootRule::S6Vanishes || s1 == StripFootRule::S6Vanishes {
                        assert_eq!(r01, StripPairRule::StripVanishes);
                    } else if s0 == StripFootRule::S1Plain && s1 == StripFootRule::S1Plain {
                        assert_eq!(r01, StripPairRule::PlainBothSides);
                    } else if (s0 == StripFootRule::S1OpenSheet && s1 == StripFootRule::S1Plain)
                        || (s0 == StripFootRule::S1Plain && s1 == StripFootRule::S1OpenSheet)
                        || (s0 == StripFootRule::S1OpenSheet && s1 == StripFootRule::S1OpenSheet)
                    {
                        assert_eq!(r01, StripPairRule::OpenSheetStrip);
                    } else if s0 == StripFootRule::S1Plain {
                        assert_eq!(r01, StripPairRule::OneSideEvent(s1));
                    } else if s1 == StripFootRule::S1Plain {
                        assert_eq!(r01, StripPairRule::OneSideEvent(s0));
                    } else if s0 == s1 {
                        assert_eq!(r01, StripPairRule::BothSidesSymmetric(s0));
                    } else {
                        let (lo, hi) = if s0.rank() < s1.rank() {
                            (s0, s1)
                        } else {
                            (s1, s0)
                        };
                        assert_eq!(r01, StripPairRule::BothSidesTwoRule(lo, hi));
                    }
                }
            }
        }
        // 2 BendSense * 19 StripFootRule * 19 StripFootRule = 722
        assert_eq!(count, 722);
    }

    #[test]
    fn exhaustive_end_translator_and_end_cartesian_combinations() {
        // 1. Verify up-front Option A + polish #1 translator over all (EndStyle, LegacyEndRule).
        let styles = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];
        let mut t_count = 0_usize;
        for &style in &styles {
            for &old in &LegacyEndRule::ALL {
                let resolved = resolve_end_style(style, old);
                t_count += 1;
                match (style, old) {
                    (EndStyle::Square, _) | (EndStyle::AsBefore, LegacyEndRule::IsSquare) => {
                        assert_eq!(resolved, ResolvedEndStyle::Square);
                    }
                    (EndStyle::RunOn, _) | (EndStyle::AsBefore, LegacyEndRule::IsRunOn) => {
                        assert_eq!(resolved, ResolvedEndStyle::RunOn);
                    }
                    (EndStyle::AsBefore, LegacyEndRule::NoEquivalent) => {
                        assert_eq!(resolved, ResolvedEndStyle::LegacyNoEquivalent);
                    }
                    (EndStyle::AsBefore, LegacyEndRule::Unknown) => {
                        assert_eq!(resolved, ResolvedEndStyle::LegacyUnknown);
                    }
                }
            }
        }
        // 3 EndStyle * 4 LegacyEndRule = 12
        assert_eq!(t_count, 12);

        // Verify `OldRule` projection matches polish #1 strictly.
        assert_eq!(
            LegacyEndRule::from_old_rule(OldRule::Is(EndStyle::Square)),
            LegacyEndRule::IsSquare
        );
        assert_eq!(
            LegacyEndRule::from_old_rule(OldRule::Is(EndStyle::RunOn)),
            LegacyEndRule::IsRunOn
        );
        assert_eq!(
            LegacyEndRule::from_old_rule(OldRule::NoEquivalent {
                nearest: EndStyle::Square,
            }),
            LegacyEndRule::NoEquivalent
        );
        assert_eq!(
            LegacyEndRule::from_old_rule(OldRule::Unknown),
            LegacyEndRule::Unknown
        );

        // 2. Verify all (EndFact, ResolvedEndStyle) cells (zero "or" cells!).
        let mut count = 0_usize;
        for &fact in &EndFact::ALL {
            for &style in &ResolvedEndStyle::ALL {
                let rule = decide_end(fact, style);
                count += 1;
                match (fact, style) {
                    (
                        EndFact::EntersSolid | EndFact::EndTurnLe10Deg | EndFact::WideningOpening,
                        ResolvedEndStyle::Square,
                    ) => assert_eq!(rule, EndRule::E1StopFlat),
                    (
                        EndFact::EntersSolid | EndFact::EndTurnLe10Deg | EndFact::StandingOverEnd,
                        ResolvedEndStyle::RunOn,
                    ) => assert_eq!(rule, EndRule::E3CarryOnToWall),
                    (EndFact::EndTurnGt10Deg, _) => assert_eq!(rule, EndRule::E2CutByEndFace),
                    (EndFact::WideningOpening, ResolvedEndStyle::RunOn) => {
                        assert_eq!(rule, EndRule::E3CarryOnToWideningWall);
                    }
                    (EndFact::RisingTopBesideEnd, ResolvedEndStyle::Square) => {
                        assert_eq!(rule, EndRule::E1StopUnderRise);
                    }
                    (EndFact::RisingTopBesideEnd, ResolvedEndStyle::RunOn) => {
                        assert_eq!(rule, EndRule::E3CarryOnToRisingTop);
                    }
                    (EndFact::StandingOverEnd, ResolvedEndStyle::Square) => {
                        assert_eq!(rule, EndRule::E1StopUnderOverhang);
                    }
                    (EndFact::OnEarlierRound, ResolvedEndStyle::Square) => {
                        assert_eq!(rule, EndRule::E1StopAtEarlierRound);
                    }
                    (EndFact::OnEarlierRound, ResolvedEndStyle::RunOn) => {
                        assert_eq!(rule, EndRule::E3CarryOnOverEarlierRound);
                    }
                    (EndFact::SeparatedByShortSharpPiece, ResolvedEndStyle::Square) => {
                        assert_eq!(rule, EndRule::E1StopEachSquareWithWarning);
                    }
                    (EndFact::SeparatedByShortSharpPiece, ResolvedEndStyle::RunOn) => {
                        assert_eq!(rule, EndRule::E3CarryBothUntilMeet);
                    }
                    (EndFact::RunsIntoCorner, _) => assert_eq!(rule, EndRule::DelegatedToCorner),
                    (EndFact::ClosedLoop, _) => assert_eq!(rule, EndRule::ClosedRing),
                    (EndFact::UsedUpBeforeTurn, _) => {
                        assert_eq!(rule, EndRule::SwallowedBeforeTurn);
                    }
                    (EndFact::EndsCrossOnStrip, _) => assert_eq!(rule, EndRule::RefuseEndsCross),
                    (_, ResolvedEndStyle::LegacyNoEquivalent) => {
                        assert_eq!(rule, EndRule::LegacyRouteNoEquivalent);
                    }
                    (_, ResolvedEndStyle::LegacyUnknown) => {
                        assert_eq!(rule, EndRule::LegacyRouteUnknown);
                    }
                }
            }
        }
        // 12 EndFact * 4 ResolvedEndStyle = 48
        assert_eq!(count, 48);
    }

    #[test]
    fn exhaustive_fit_cartesian_combinations() {
        let mut count = 0_usize;
        for &fact in &FitFact::ALL {
            for &policy in &MixedOverlapPolicy::ALL {
                let rule = decide_fit(fact, policy);
                count += 1;
                match (fact, policy) {
                    (FitFact::BandsApart, _) => assert_eq!(rule, FitRule::F1AllTogether),
                    (FitFact::NarrowFlatEqualOverlap, _) => {
                        assert_eq!(rule, FitRule::F2SingleRoundKeepFarEdge);
                    }
                    (FitFact::NarrowFlatUnequalOverlap, _) => {
                        assert_eq!(rule, FitRule::F2SingleRoundLargerWithNotice);
                    }
                    (FitFact::ParallelRibOverlap, _) => {
                        assert_eq!(rule, FitRule::F2ParallelRibRidge);
                    }
                    (FitFact::TwoRoundsCantBothHoldFarEdge, _) => {
                        assert_eq!(rule, FitRule::F2GiveUpFarEdgeHoldWithWarning);
                    }
                    (FitFact::LowStepMixedOverlapIsolated, _) => {
                        assert_eq!(rule, FitRule::F2MixedTopFirst);
                    }
                    (FitFact::LowStepMixedOverlapAtCorner, _) => {
                        assert_eq!(rule, FitRule::F2LowStepAtCorner);
                    }
                    (FitFact::LowStepNarrowLowerFlat, _) => {
                        assert_eq!(rule, FitRule::F2LowStepKeepTodayWithNotice);
                    }
                    (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::OutsideFirst) => {
                        assert_eq!(rule, FitRule::F2MixedOutsideFirst);
                    }
                    (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::SimultaneousSJoin) => {
                        assert_eq!(rule, FitRule::F2MixedSimultaneousSJoin);
                    }
                    (FitFact::GeneralMixedBandOverlap, MixedOverlapPolicy::RefuseNamed) => {
                        assert_eq!(rule, FitRule::F2MixedRefuseNamed);
                    }
                    (FitFact::FaceUsedUpExact, _) => assert_eq!(rule, FitRule::F3FullRoundExact),
                    (FitFact::FaceConsumedBySingleEdge, _) => {
                        assert_eq!(rule, FitRule::F3UsedUpTop);
                    }
                    (FitFact::WholePartConsumed, _) => {
                        assert_eq!(rule, FitRule::F3WholePartLimit);
                    }
                }
            }
        }
        // 12 FitFact * 3 MixedOverlapPolicy = 36
        assert_eq!(count, 36);
    }

    #[test]
    fn exhaustive_corner_cartesian_combinations() {
        let mut count = 0_usize;
        for &fact in &CornerFact::ALL {
            for &corner_pol in &CornerPolicy::ALL {
                for &mixed_pol in &MixedOverlapPolicy::ALL {
                    let rule = decide_corner(fact, corner_pol, mixed_pol);
                    count += 1;
                    match (fact, corner_pol, mixed_pol) {
                        (CornerFact::TwoTangentEqual, _, _) => {
                            assert_eq!(rule, CornerRule::TangentJoin);
                        }
                        (CornerFact::TwoTangentUnequal, _, _) => {
                            assert_eq!(rule, CornerRule::UnequalTangentTransition);
                        }
                        (CornerFact::TwoAtAngleSameBend, CornerPolicy::Auto, _) => {
                            assert_eq!(rule, CornerRule::C1);
                        }
                        (CornerFact::TwoAtAngleSameBend, CornerPolicy::Setback, _) => {
                            assert_eq!(rule, CornerRule::C1SetbackOrRefuse);
                        }
                        (CornerFact::TwoAtAngleSameBend, CornerPolicy::RollingBall, _) => {
                            assert_eq!(rule, CornerRule::C1SweptTurnOrRefuse);
                        }
                        (
                            CornerFact::ThreeOrMoreExact,
                            CornerPolicy::Auto | CornerPolicy::RollingBall,
                            _,
                        ) => assert_eq!(rule, CornerRule::C2PathAExact),
                        (
                            CornerFact::ThreeOrMoreSingleFaceFill,
                            CornerPolicy::Auto | CornerPolicy::RollingBall,
                            _,
                        ) => assert_eq!(rule, CornerRule::C2TodayFill),
                        (
                            CornerFact::ThreeOrMoreExact | CornerFact::ThreeOrMoreSingleFaceFill,
                            CornerPolicy::Setback,
                            _,
                        )
                        | (
                            CornerFact::ThreeOrMoreGeneral,
                            CornerPolicy::Auto | CornerPolicy::Setback,
                            _,
                        ) => assert_eq!(rule, CornerRule::C2PathBGeneralHole),
                        (CornerFact::ThreeOrMoreGeneral, CornerPolicy::RollingBall, _) => {
                            assert_eq!(rule, CornerRule::RefuseRollingBallOnGeneral);
                        }
                        (
                            CornerFact::TwoAtAngleMixed | CornerFact::ThreeOrMoreMixed,
                            CornerPolicy::Setback,
                            _,
                        ) => assert_eq!(rule, CornerRule::RefuseMixedSetback),
                        (
                            CornerFact::TwoAtAngleMixed,
                            CornerPolicy::Auto,
                            p @ (MixedOverlapPolicy::OutsideFirst
                            | MixedOverlapPolicy::SimultaneousSJoin),
                        ) => assert_eq!(rule, CornerRule::C1Mixed { policy: p }),
                        (CornerFact::TwoAtAngleMixed, _, MixedOverlapPolicy::RefuseNamed) => {
                            assert_eq!(rule, CornerRule::C1MixedRefuseNamed);
                        }
                        (
                            CornerFact::ThreeOrMoreMixed,
                            CornerPolicy::Auto,
                            p @ (MixedOverlapPolicy::OutsideFirst
                            | MixedOverlapPolicy::SimultaneousSJoin),
                        ) => assert_eq!(rule, CornerRule::C2Mixed { policy: p }),
                        (CornerFact::ThreeOrMoreMixed, _, MixedOverlapPolicy::RefuseNamed) => {
                            assert_eq!(rule, CornerRule::C2MixedRefuseNamed);
                        }
                        (
                            CornerFact::TwoAtAngleMixed | CornerFact::ThreeOrMoreMixed,
                            CornerPolicy::RollingBall,
                            p @ (MixedOverlapPolicy::OutsideFirst
                            | MixedOverlapPolicy::SimultaneousSJoin),
                        ) => assert_eq!(rule, CornerRule::MixedTwoPassOrRefuse { policy: p }),
                    }
                }
            }
        }
        // 8 CornerFact * 3 CornerPolicy * 3 MixedOverlapPolicy = 72
        assert_eq!(count, 72);
    }

    #[test]
    fn default_options_lock_q1_and_as_before_and_unread_fact_display() {
        let opts = BlendOptions::default();
        let pol = RuleSetPolicy::from_options(&opts);
        assert_eq!(pol.overflow, OverflowPolicy::KeepEdges);
        assert_eq!(pol.wall_foot, WallFootPolicy::Stop);
        assert_eq!(pol.corner, CornerPolicy::Auto);
        assert_eq!(pol.default_end_style, EndStyle::AsBefore);
        assert_eq!(pol.mixed_overlap, MixedOverlapPolicy::OutsideFirst);

        // Polish #2 spot check: `PastWallInFarBoundaryHoldable` NEVER holds under `CutUnder`!
        assert_eq!(
            decide_foot(
                BendSense::ConvexCut,
                FootFact::PastWallInFarBoundaryHoldable,
                ObstacleFact::Clear,
                OverflowPolicy::KeepEdges,
                WallFootPolicy::CutUnder,
            )
            .foot,
            StripFootRule::S5CutUnderWall
        );

        let unread = [
            UnreadFact::MissingEdge(EdgeId::from_raw(1)),
            UnreadFact::NonManifoldEdge {
                edge: EdgeId::from_raw(2),
                face_count: 3,
            },
            UnreadFact::NoEdgeCurve(EdgeId::from_raw(3)),
            UnreadFact::ConvexityUnread(EdgeId::from_raw(4)),
            UnreadFact::SupportFaceUnread {
                edge: EdgeId::from_raw(5),
                face: FaceId::from_raw(6),
            },
            UnreadFact::CornerBallUnread {
                vertex: VertexId::from_raw(7),
            },
            UnreadFact::SeamCrossingUnread {
                edge: EdgeId::from_raw(8),
                face: FaceId::from_raw(9),
            },
            UnreadFact::EndUnread {
                edge: EdgeId::from_raw(10),
                vertex: VertexId::from_raw(11),
            },
        ];
        for u in &unread {
            assert!(!u.name().is_empty());
            assert!(!u.to_string().is_empty());
            assert!(!scx_brep::Located::loci(u).is_empty());
            let _ = u.kind();
        }
    }

    #[test]
    fn reader_implemented_audit_tracks_all_57_facts_and_10_open_rows() {
        let total_facts = FootFact::ALL.len()
            + ObstacleFact::ALL.len()
            + EndFact::ALL.len()
            + FitFact::ALL.len()
            + CornerFact::ALL.len();
        assert_eq!(
            total_facts, 57,
            "total closed fact rows in docs/18-blend-rule-table.md"
        );

        let open_foot: Vec<FootFact> = FootFact::ALL
            .into_iter()
            .filter(|f| !f.is_reader_implemented())
            .collect();
        let open_obs: Vec<ObstacleFact> = ObstacleFact::ALL
            .into_iter()
            .filter(|f| !f.is_reader_implemented())
            .collect();
        let open_end: Vec<EndFact> = EndFact::ALL
            .into_iter()
            .filter(|f| !f.is_reader_implemented())
            .collect();
        let open_fit: Vec<FitFact> = FitFact::ALL
            .into_iter()
            .filter(|f| !f.is_reader_implemented())
            .collect();
        let open_corner: Vec<CornerFact> = CornerFact::ALL
            .into_iter()
            .filter(|f| !f.is_reader_implemented())
            .collect();

        assert_eq!(open_foot, vec![FootFact::FeetMeet]);
        assert!(open_obs.is_empty());
        assert_eq!(
            open_end,
            vec![
                EndFact::StandingOverEnd,
                EndFact::SeparatedByShortSharpPiece,
                EndFact::UsedUpBeforeTurn,
                EndFact::EndsCrossOnStrip,
            ]
        );
        assert_eq!(
            open_fit,
            vec![
                FitFact::NarrowFlatEqualOverlap,
                FitFact::NarrowFlatUnequalOverlap,
                FitFact::TwoRoundsCantBothHoldFarEdge,
                FitFact::LowStepNarrowLowerFlat,
                FitFact::GeneralMixedBandOverlap,
            ]
        );
        assert!(open_corner.is_empty());
        assert_eq!(
            open_foot.len() + open_obs.len() + open_end.len() + open_fit.len() + open_corner.len(),
            10,
            "exact count of Open — no reader rows"
        );
    }
}
