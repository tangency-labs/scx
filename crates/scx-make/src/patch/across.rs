// Written for solidcorex. Apache-2.0.
//! A loft (row `PT37c`) or a network (row `PT37d`) held G1 or G2 against the faces beside its
//! first and last u-curve (the pin's `network::network_surface` with an `EndCondition` on a
//! u-curve, the face from `boundary_network`'s `CrossFace`).
//!
//! **The face's frame.** Along a held curve each point has the frame of the face beside it
//! (the pin's `end_frame` and `EdgeFaces::frame`): the edge of the chain nearest the point,
//! the point's foot on that edge, placed on its one face by the edge's pcurve (an open edge:
//! the pin refuses an edge between two faces, "G1 and G2 need an open edge"), the face's normal
//! `n` there, the curve's unit tangent `t` in the tangent plane, and the direction out of the
//! face across the edge, `b = t_loop x n`, with `t_loop` the tangent in the sense the face's
//! loop runs (loops run counter-clockwise about the surface's natural normal).
//!
//! **The side.** Every derivative of the surface is read on the face's own side
//! ([`KeptSide`]): a face may end at a knot of its surface, and the piece past it is no part of
//! the face (issue #1479). Where the edge crosses a knot between its ends the face has both
//! pieces, and the one the surface's tangent across comes from is read: the section through that
//! point goes on from the face's own section there.
//!
//! **The derivatives across.** The pin's natural condition: with `step` the chord from the
//! held curve to its neighbour at the same parameter (from the neighbour at the last curve)
//! and `gap` their distance in the parameter across, `a = |step| / gap` (negated at the last
//! curve, where the surface runs into the face) and `c = step . t / gap`, the first derivative
//! across is `S_v = a b + c t` and, for G2, the second `S_vv = n II(S_v)`, the face's second
//! fundamental form on `S_v`: the surface's normal curvature across the edge is the face's,
//! in the same direction. The tangent across must leave the face (`S_v . b` of the surface's
//! sign at every one of 33 samples), else the pin's "would turn back over its face".
//!
//! **The fit.** The curves are exact (homogeneous, on `[0, 1]`); the derivatives are not
//! polynomial in the curve's parameter, so they are fitted (the pin's `fit_direction`): a cubic
//! through their values at the breaks and the middles of the end spans, from 8 equal spans,
//! each span split where its quarter points or midpoint are off by more than `1e-4` of the
//! derivative's largest size and the mesh graded (#24605, #24831), and
//! [`PatchUnsupported::AcrossFit`] past 512 spans or where splitting cannot fit (a jump at a
//! joint, a kink). The weight of an arc of more pieces than one has a kink where they meet
//! though the arc has none: there the derivatives are fitted without the weight, and their
//! products with it are exact (`fields_across`); and curves with two weights are brought to
//! their product first (`one_weight`), in a loft only. A homogeneous surface `H` whose weight does not
//! change across the edge, `H_v = (w S_v, 0)` (and `H_vv = (w S_vv, 0)`), has `S_v` (and
//! `S_vv`) across it, so the fits are of `w S_v` and `w S_vv` with zero weight, made
//! compatible with the curves and held at the skin's edges ([`Edge::Held`]). The result is
//! [`Basis::Sampled`] owing [`Owed::BoundaryContinuity`]: the continuity is the fit's at its
//! samples, not a bound.
//!
//! **Through cross curves** (a network, [`gordon_across`](super::gordon_across)). Where a
//! v-curve crosses a held curve its own derivative must leave the face tangent (`|D' . n| <=
//! sin(0.0175) |D'|`, else [`PatchRefusal::CrossNotTangent`]) and outward, and for G2 its
//! normal curvature `D'' . n / |D'|^2` must be the face's along its tangent's projection
//! within `0.02` of the larger of that and `1 / size` (`size` the diagonal of the network's
//! box; [`PatchRefusal::CrossCurvature`]); the pin's `derivatives_framed` checks. Its `a`,
//! `c` (and for G2 `kb = D'' . b`, `kt = D'' . t`) less the natural ones at the crossings are
//! interpolated along the held curve at its degree (`min(3, n - 1)`, averaged knots) and added
//! to the natural condition, so at each crossing the target is the v-curve's own derivative.
//! The pin then refits the v-curves to the targets; here every curve stays exact: the held
//! surface is `L1 + L2 - T` with `L1` the u-curves skinned with the targets held, `T` the
//! rows of crossings interpolated across `u` by the same operator as `L2` (and the targets'
//! values at the crossing parameters held), so `L2 - T` vanishes on the u-curves and the held
//! derivatives, and `L1 - T` on the v-curves. The fit breaks at the crossing parameters and at
//! the correction's and the curve's knots.
//!
//! | pin | scx |
//! |---|---|
//! | `network::EndCondition::natural` | [`loft_curves_across`] (`Held::targets`) whole |
//! | `network::EndCondition::derivatives_framed` | `Held::targets`, `crossing` whole |
//! | `network::EndCondition::scale` | `Held::scale` whole |
//! | `network::end_frame`, `boundary_network::EdgeFaces::frame` | `FaceAlong::frame`, `Frame::bend` partial: the foot on the edge and its pcurve, `II` by [`Surface::normal_curvature`] on the face's own side (the pin reads above a knot whichever side the face is on) |
//! | `network::fit_direction` | `fit_across`, `fields_across`, replaced: the fits here are of fields, free at the ends as the pin's; its end derivatives, G2 end floor and lean rules act only on refitted curves, and every curve stays exact here |
//! | `network::Mesh` (`parts`, `interval`, `at`, `breaks`, `width`, `split`, `grade`) | `Mesh` whole (`grade`'s G2 end floor guards refitted curves only, as above) |
//! | `network::breaks_at`, `network::breaks_at_joint` | `breaks_at`, `breaks_at_joint` whole for fields (the curve-tangent branch: curves are exact here) |
//! | `network::not_fitted`, `network::named` | replaced by [`PatchUnsupported::AcrossFit`] (no fitted curve to name a joint or a lean of) |
//! | `network::network_surface` (u-curves only, conditioned) | [`loft_curves_across`] whole |
//! | `network::network_surface` (both families, conditioned) | `network_holds` and [`gordon_across`](super::gordon_across) partial: the curves kept exact, not refitted; held both ways G1 (#23840) with the creased-corner check `creased_corner` and the weighted residuals (`weighted`); tangent strength (`AcrossFace::strength`, the placements' end factors `super::monotone`) and the fold check (`super::folds`) |

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate_on};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, SurfaceFitError, interpolate_rows};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::certificate::SpanBound;
use scx_surface::{KeptSide, NoSide, Surface};

use super::folds::{Doubled, FOLD_EXTRA_CELLS, FoldCheck, check_folds, doubled, regular, turns};
use super::gordon::{
    BesideKnots, CROSS_DEGREE, LOFT_NODES, Strand, knots_beside, loft_curves_within, loft_face_of,
    loft_strands, met_ends, skin_surface,
};
use super::{PatchError, PatchRefusal, PatchSide, PatchUnsupported, defect};
use crate::Made;
use crate::blend::EndOrder;

/// The faces a loft's first or last curve is held against: the edges of `body` it runs
/// along, each an open edge (one face), and the continuity held.
#[derive(Debug, Clone, Copy)]
pub struct AcrossFace<'a> {
    /// The body.
    pub body: &'a Brep,
    /// The edges the curve runs along (a chain).
    pub edges: &'a [EdgeId],
    /// The continuity: [`EndOrder::G1`] or [`EndOrder::G2`] ([`EndOrder::G0`] holds nothing).
    pub order: EndOrder,
    /// The tangent strength (G1 and G2, the pin's `Condition::strength`, #24168): a factor on
    /// the length of the surface's tangent across the curve, 1 for the natural one, from
    /// [`MIN_STRENGTH`] to [`MAX_STRENGTH`]. The direction it leaves the face is the same at
    /// any strength. `None`, not given: the natural one, which [`loft_curves_across`] shortens
    /// where the surface folds ([`HeldLoftFaces::shortened`]). A strength given, 1 too, is kept,
    /// and refused where the surface folds. On a network `None` is 1, and only strengths above
    /// 1 are checked (`folds`).
    ///
    /// A loft saved before 1 and not given were told apart has a 1 that nobody gave: to open it,
    /// an application passes `None`. It opens as it was where it didn't fold; one that folded
    /// changes, as its tangent is shortened, or is refused where no strength fits.
    pub strength: Option<f64>,
}

impl AcrossFace<'_> {
    /// The strength asked for: 1 where none is given.
    pub(super) fn factor(&self) -> f64 {
        self.strength.unwrap_or(1.0)
    }
}

/// The smallest tangent strength (the pin's `MIN_STRENGTH`): across two curves the section's
/// curvature at the edge grows as `1 / strength^2`, so at 0.1 it turns 100 times as sharply
/// as at strength 1, a crease to the eye.
pub const MIN_STRENGTH: f64 = 0.1;
/// The largest tangent strength (the pin's `MAX_STRENGTH`): the largest factor on a crossing
/// curve's end speed that keeps its placement rising for any network (Fritsch and Carlson's
/// square, `super::monotone`).
pub const MAX_STRENGTH: f64 = super::monotone::MAX_END_FACTOR;

/// `Some` refusal where a held face's strength is out of range (the pin's
/// `StrengthOutOfRange`); `curve` numbers the held curve.
pub(super) fn strength_out_of_range(a: &AcrossFace<'_>, curve: usize) -> Result<(), PatchError> {
    if (MIN_STRENGTH..=MAX_STRENGTH).contains(&a.factor()) {
        Ok(())
    } else {
        Err(PatchError::Refused(PatchRefusal::StrengthOutOfRange {
            curve,
            strength: a.factor(),
        }))
    }
}

/// A loft held against its end curves' faces: the face, each curve's proved bound and what
/// the continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldLoftFaces {
    /// The face.
    pub face: FaceId,
    /// For each curve in the order given, the proved bound of its distance from the surface's
    /// iso-curve.
    pub curves: Vec<SpanBound>,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` where a curve is held G1 or
    /// G2 (the fit's continuity); `None` for a loft holding nothing.
    pub basis: Option<Basis>,
    /// For the first and the last curve, the strength its tangent was shortened to, where none
    /// was given and the surface folds at the natural one. Where one is shortened, it is the
    /// largest the search found to fit: one larger by at most [`STRENGTH_STEP`] is not shown to, but
    /// a stretch of larger ones that fit can lie between its steps. Where both
    /// are, that holds for one strength at both ends; each is then let out further with the
    /// other at that strength, where the two found so fit together.
    pub shortened: [Option<f64>; 2],
    /// Whether the surface is shown locally regular: no fold in a small neighbourhood of any of its
    /// points. It doesn't say that the surface can't meet itself farther on, nor that the full check
    /// of the face finds nothing. `false` where the check could not decide, which a caller should
    /// show, and for a loft holding nothing, which isn't checked.
    pub unfolded: bool,
}

/// How finely a shortened tangent's strength is found ([`HeldLoftFaces::shortened`]).
pub const STRENGTH_STEP: f64 = 1e-3;
/// The halvings from [`MIN_STRENGTH`] to [`MAX_STRENGTH`] that reach [`STRENGTH_STEP`].
const STRENGTH_TRIES: usize = 12;
/// The strengths tried where the least one folds the loft ([`Tries::stepped`]).
const STRENGTH_SCAN: usize = 12;

/// Samples of each edge the nearest edge to a point is chosen by.
const EDGE_SAMPLES: usize = 16;
/// Samples the derivatives' sizes are taken at (the pin's `scale`).
const SCALE_SAMPLES: usize = 32;
/// The fit's first and most spans (the pin's `MIN_SPANS`, `MAX_SPANS`).
const MIN_SPANS: usize = 8;
pub(super) const MAX_SPANS: usize = 512;
/// The fit's tolerance, of the derivative's largest size (the pin's `scale * 1e-4`).
const FIT_SHARE: f64 = 1e-4;

/// The loft through `sides` ([`super::loft_curves`]), its first curve held against `across[0]`
/// and its last against `across[1]` (the pin's `network_surface` with curves one way and an
/// `EndCondition` on the first and last). See the module docs.
///
/// # Errors
///
/// [`super::loft_curves`]'s; [`PatchRefusal::NotEdge`] for an edge not of the body or with no
/// curve, [`PatchRefusal::NotOpen`] for one that does not bound exactly one face,
/// [`PatchRefusal::OffFace`] where the face has no normal at a point of the curve or the curve
/// runs along it, [`PatchRefusal::NoSide`] where which side of a knot the face lies on is not
/// determined, [`PatchRefusal::TurnsBack`] where the tangent across would turn back over
/// the face; [`PatchUnsupported::AcrossOrder`] for [`EndOrder::G3`],
/// [`PatchUnsupported::AcrossFit`] where the derivatives cannot be fitted in 512 spans. Where the
/// curves are brought to one weight (one has more pieces than one, and a kink in its weight):
/// [`PatchUnsupported::HeldWeights`], [`PatchUnsupported::HeldSpeed`], and
/// [`PatchRefusal::PastTolerance`] where a curve as given isn't proved within the resolution of
/// the surface.
pub fn loft_curves_across(
    sides: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<HeldLoftFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = loft_curves_across_within(sides, across, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_curves_across`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_curves_across_within(
    sides: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<HeldLoftFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let across = across.map(|a| a.filter(|a| a.order != EndOrder::G0));
    if across.iter().all(Option::is_none) {
        let m = loft_curves_within(sides, cx, budget)?;
        return Ok(Made {
            body: m.body,
            faces: HeldLoftFaces {
                face: m.faces.face,
                curves: m.faces.curves,
                basis: None,
                shortened: [None; 2],
                unfolded: false,
            },
        });
    }
    if across.iter().flatten().any(|a| a.order == EndOrder::G3) {
        return Err(PatchError::Unsupported(PatchUnsupported::AcrossOrder));
    }
    let (strands, v_at) = loft_strands(sides, *doc, budget, stop)?;
    let m = strands.len();
    for (e, a) in across.iter().enumerate() {
        if let Some(a) = a {
            strength_out_of_range(a, if e == 0 { 0 } else { m - 1 })?;
        }
    }
    let zone = doc.resolution().zone().mm();
    let build = |across: &[Option<AcrossFace<'_>>; 2], budget: &mut Budget| {
        let HeldSkin { skin, tols, joined } =
            held_skin(&strands, &v_at, across, zone, budget, stop)?;
        let surface = met_ends(skin_surface(&skin)?, &strands, [true; 2], zone)?;
        Ok(HeldSurface {
            surface,
            tols,
            joined,
        })
    };
    let first = build(&across, budget)?;
    let mut checks = Vec::new();
    for (e, (a, tol)) in across.iter().zip(first.tols).enumerate() {
        let (Some(a), Some(tol)) = (a, tol) else {
            continue;
        };
        if a.factor() > 1.0 {
            checks.push(FoldCheck {
                curve: if e == 0 { 0 } else { m - 1 },
                strength: a.factor(),
                along_u: true,
                end: e,
                tol,
            });
        }
    }
    if !checks.is_empty() {
        let one = across.map(|a| {
            a.map(|mut a| {
                a.strength = Some(1.0);
                a
            })
        });
        let mut at_one = || build(&one, budget).map(|h| h.surface);
        check_folds(&first.surface, &checks, &mut at_one, FOLD_EXTRA_CELLS, stop)?;
    }
    let Settled {
        surface,
        joined,
        shortened,
        unfolded,
    } = unfold(
        first,
        Tries {
            across: &across,
            last: m - 1,
            build: &mut { build },
            shown: true,
            zone,
            budget,
            stop,
        },
    )?;
    let nodes = if let Some(joined) = &joined {
        let corners = corners_of(&strands, joined, budget, stop)?;
        smooth_at_joints(&surface, corners.into_iter(), joined.gap, budget, stop)?;
        Some(joined.nodes())
    } else {
        None
    };
    let made = loft_face_of(surface, &strands, &v_at, nodes.as_deref(), cx, budget, stop)?;
    Ok(Made {
        body: made.body,
        faces: HeldLoftFaces {
            face: made.faces.face,
            curves: made.faces.curves,
            basis: Some(Basis::Sampled {
                owed: Owed::BoundaryContinuity,
            }),
            shortened,
            unfolded,
        },
    })
}

/// A held loft.
struct HeldSurface {
    surface: NurbsSurface<3>,
    /// The tolerance each held end's derivatives were fitted to.
    tols: [Option<f64>; 2],
    /// What became of its curves' breaks, where they were brought to one weight.
    joined: Option<Joined>,
}

/// The finer of the tolerances the derivatives of `made` were fitted to.
fn tolerance(made: &HeldSurface) -> f64 {
    made.tols
        .iter()
        .flatten()
        .copied()
        .fold(f64::INFINITY, f64::min)
}

/// A held loft with its tangents shortened as far as it folds.
struct Settled {
    surface: NurbsSurface<3>,
    joined: Option<Joined>,
    shortened: [Option<f64>; 2],
    unfolded: bool,
}

impl Settled {
    /// A loft built with its tangents shortened; `unfolded` as in [`Self::unfolded`].
    fn shortened((shortened, made): (Strengths, HeldSurface), unfolded: bool) -> Self {
        Self {
            surface: made.surface,
            joined: made.joined,
            shortened,
            unfolded,
        }
    }
}

/// A loft built at other strengths.
enum Tried {
    /// It is shown not to fold, as [`Tries::shown`] asks.
    Fits(HeldSurface),
    /// It isn't.
    Folds(HeldSurface),
    /// It isn't built.
    Refused,
}

/// The held curves' strengths, where they are not the ones asked for.
type Strengths = [Option<f64>; 2];

/// A held loft built again at other strengths.
struct Tries<'t, 'a> {
    across: &'t [Option<AcrossFace<'a>>; 2],
    /// The last curve's number.
    last: usize,
    build: &'t mut Build<'t, 'a>,
    /// Whether a loft that fits has to be shown regular too; that the full check doesn't call it
    /// folded is asked either way.
    shown: bool,
    /// The resolution, in mm.
    zone: f64,
    budget: &'t mut Budget,
    stop: &'t Stop,
}

/// Builds the loft held as given.
type Build<'t, 'a> =
    dyn FnMut(&[Option<AcrossFace<'a>>; 2], &mut Budget) -> Result<HeldSurface, PatchError> + 't;

impl Tries<'_, '_> {
    /// Whether `made` is shown regular ([`regular`]).
    fn regular(&mut self, made: &HeldSurface) -> Result<bool, PatchError> {
        regular(&made.surface, tolerance(made), self.budget, self.stop)
    }

    /// Whether the full check names `made` as folded ([`doubled`]).
    fn doubled(&mut self, made: &HeldSurface) -> Result<Doubled, PatchError> {
        doubled(&made.surface, self.zone, self.budget, self.stop)
    }

    /// The loft at the strengths `at`, where it is shown not to fold. A stop and a spent budget
    /// go up as they are.
    fn fits(&mut self, at: Strengths) -> Result<Option<HeldSurface>, PatchError> {
        Ok(match self.tried(at)? {
            Tried::Fits(made) => Some(made),
            Tried::Folds(_) | Tried::Refused => None,
        })
    }

    /// The loft at the strengths `at`, and whether it is shown not to fold.
    fn tried(&mut self, at: Strengths) -> Result<Tried, PatchError> {
        self.stop.check().map_err(|_| PatchError::Stopped)?;
        let mut across = *self.across;
        for (a, s) in across.iter_mut().zip(at) {
            if let (Some(a), Some(s)) = (a, s) {
                a.strength = Some(s);
            }
        }
        let made = match (self.build)(&across, self.budget) {
            Ok(made) => made,
            Err(PatchError::Refused(_) | PatchError::Unsupported(_)) => return Ok(Tried::Refused),
            Err(e) => return Err(e),
        };
        // a regular loft can still bend back tighter than the resolution, which the full check
        // names as folded, so that one is asked too
        let fits = (!self.shown || self.regular(&made)?) && self.doubled(&made)? == Doubled::No;
        Ok(if fits {
            Tried::Fits(made)
        } else {
            Tried::Folds(made)
        })
    }

    /// A strength between `lo` and `hi` that fits at the curve `end` with the other at `base`, the
    /// loft there, and the least strength tried above it. Neither `lo` nor `hi` fits, and `folded`
    /// is the loft at `lo`.
    ///
    /// A tangent can be too short as well as too long: where the two curves' tangents lead the
    /// surface opposite ways, each holds back the other's fold. So a fold beside the other curve
    /// alone asks for a larger strength, and one that isn't beside it for a smaller one. The other
    /// curve's own strength is asked first: what fits may be a narrow stretch about it, as where a
    /// refusal named the largest strength for both.
    fn between(
        &mut self,
        base: Strengths,
        end: usize,
        [mut lo, mut hi]: [f64; 2],
        mut folded: HeldSurface,
    ) -> Result<Option<(f64, HeldSurface, f64)>, PatchError> {
        let least = lo;
        let mut s = lo;
        let mut first_try = self.across.get(1 - end).and_then(|a| {
            let a = a.as_ref()?;
            Some(
                base.get(1 - end)
                    .copied()
                    .flatten()
                    .unwrap_or_else(|| a.factor()),
            )
        });
        for _ in 0..STRENGTH_TRIES {
            let [first, _, last] =
                turns(&folded.surface, tolerance(&folded), self.budget, self.stop)?;
            let (own, other) = if end == 0 {
                (first, last)
            } else {
                (last, first)
            };
            match (own, other) {
                (false, true) => lo = s,
                (_, false) if s > least => hi = s,
                _ => break,
            }
            if hi - lo <= STRENGTH_STEP {
                break;
            }
            s = first_try
                .take()
                .filter(|s| (lo..hi).contains(s))
                .unwrap_or_else(|| f64::midpoint(lo, hi));
            let mut at = base;
            if let Some(x) = at.get_mut(end) {
                *x = Some(s);
            }
            folded = match self.tried(at)? {
                Tried::Fits(made) => return Ok(Some((s, made, hi))),
                Tried::Folds(made) => made,
                Tried::Refused => break,
            };
        }
        Ok(None)
    }

    /// The largest of [`STRENGTH_SCAN`] strengths spread evenly between `lo` and `hi` that fits, the
    /// loft there, and the next one above it: weak tangents can fold a loft that stronger ones
    /// don't, so that `lo` doesn't fit says nothing of those above it.
    fn stepped(
        &mut self,
        at: &dyn Fn(f64) -> Strengths,
        [lo, hi]: [f64; 2],
    ) -> Result<Option<(f64, HeldSurface, f64)>, PatchError> {
        let step = (hi - lo) / (STRENGTH_SCAN + 1) as f64;
        let mut above = hi;
        for k in (1..=STRENGTH_SCAN).rev() {
            let s = lo + step * k as f64;
            if let Some(made) = self.fits(at(s))? {
                return Ok(Some((s, made, above)));
            }
            above = s;
        }
        Ok(None)
    }

    /// The largest strength from `lo` to `hi` that fits at the curves `ends`, none of them above
    /// the one asked for there, the others at `base`, and the loft there: `hi` is not shown to
    /// fit, and in the end nor is a strength [`STRENGTH_STEP`] larger than the one found. Where
    /// `lo` doesn't fit either, one between them is looked for ([`Self::between`] at one curve,
    /// else [`Self::stepped`]); `None` where none is found.
    fn largest(
        &mut self,
        base: Strengths,
        ends: [bool; 2],
        [mut lo, mut hi]: [f64; 2],
    ) -> Result<Option<(f64, HeldSurface)>, PatchError> {
        let most = self
            .across
            .each_ref()
            .map(|a| a.as_ref().map_or(1.0, AcrossFace::factor));
        let at = |s: f64| -> Strengths {
            let [a, b] = base;
            [
                if ends[0] { Some(s.min(most[0])) } else { a },
                if ends[1] { Some(s.min(most[1])) } else { b },
            ]
        };
        let mut best = match self.tried(at(lo))? {
            Tried::Fits(made) => made,
            weakest => {
                let end = match ends {
                    [true, false] => Some(0),
                    [false, true] => Some(1),
                    _ => None,
                };
                let found = match (weakest, end) {
                    (Tried::Folds(made), Some(end)) => self.between(base, end, [lo, hi], made)?,
                    _ => None,
                };
                let found = match found {
                    None => self.stepped(&at, [lo, hi])?,
                    found => found,
                };
                let Some((s, made, above)) = found else {
                    return Ok(None);
                };
                (lo, hi) = (s, above);
                made
            }
        };
        for _ in 0..STRENGTH_TRIES {
            if hi - lo <= STRENGTH_STEP {
                break;
            }
            let mid = f64::midpoint(lo, hi);
            if let Some(made) = self.fits(at(mid))? {
                (lo, best) = (mid, made);
            } else {
                hi = mid;
            }
        }
        Ok(Some((lo, best)))
    }

    /// The loft with the tangents at the curves `ends` shortened until it doesn't fold: both to
    /// one strength, then each let out as far as it goes with the other at that one, where the
    /// two fit together. Where one's natural tangent fits then, that one isn't shortened (`None`),
    /// and the other is let out as far as it goes with it.
    fn shorten(&mut self, ends: [bool; 2]) -> Result<Option<(Strengths, HeldSurface)>, PatchError> {
        let Some((s, made)) = self.largest([None; 2], ends, [MIN_STRENGTH, 1.0])? else {
            return Ok(None);
        };
        let one = ends.map(|e| e.then_some(s));
        if ends != [true; 2] {
            return Ok(Some((one, made)));
        }
        let out = [
            self.let_out([None, Some(s)], [true, false], s)?,
            self.let_out([Some(s), None], [false, true], s)?,
        ];
        // one end's natural tangent fits: the other is the one that folds, and is let out alone
        if let Some(end) = match out {
            [None, Some(_)] => Some([false, true]),
            [Some(_), None] => Some([true, false]),
            _ => None,
        } && let Some((s, made)) = self.largest([None; 2], end, [s, 1.0])?
        {
            return Ok(Some((end.map(|e| e.then_some(s)), made)));
        }
        if out != one
            && let Some(made) = self.fits(out)?
        {
            return Ok(Some((out, made)));
        }
        Ok(Some((one, made)))
    }

    /// The largest strength from `s` that fits at the curve `end`, whose place in `natural` is
    /// `None`, the other at the strength it has there; `None` where the natural tangent fits.
    fn let_out(
        &mut self,
        natural: Strengths,
        end: [bool; 2],
        s: f64,
    ) -> Result<Option<f64>, PatchError> {
        if self.fits(natural)?.is_some() {
            return Ok(None);
        }
        Ok(Some(
            self.largest(natural, end, [s, 1.0])?.map_or(s, |(s, _)| s),
        ))
    }
}

/// The loft held as asked, with the tangents shortened that make it fold.
///
/// A fold that reaches the third of the surface nearest a held curve is that curve's; one that
/// lies in the middle third alone is both curves', and with one curve held every fold is that
/// one's. Of those curves the ones with no strength given are shortened ([`Tries::shorten`]);
/// where that isn't enough, every curve with none given is, and then each of them alone. The order
/// the curves are given in changes nothing, but where either alone fits at the very same strength:
/// then the first is shortened. A fold that is a curve's with a strength given, or that the weakest tangents
/// leave, is refused.
///
/// A loft folds where that is proved, or where the full check names it as folded for its net
/// ([`doubled`]) and its normal turns over ([`turns`]). A proved fold whose place isn't found is
/// taken as one in the middle. Any other is given back as it is, whether it was shown regular or
/// not. Where a loft can't be shown regular even at the weakest tangents (one side a point,
/// say), one the full check doesn't name as folded fits, and is not said to be unfolded.
fn unfold(made: HeldSurface, mut tries: Tries<'_, '_>) -> Result<Settled, PatchError> {
    let unfolded = tries.regular(&made)?;
    let doubled = if unfolded {
        Doubled::No
    } else {
        tries.doubled(&made)?
    };
    let found = if doubled == Doubled::No {
        [false; 3]
    } else {
        turns(&made.surface, tolerance(&made), tries.budget, tries.stop)?
    };
    if doubled == Doubled::No || (doubled == Doubled::Net && found == [false; 3]) {
        return Ok(Settled {
            surface: made.surface,
            joined: made.joined,
            shortened: [None; 2],
            unfolded,
        });
    }
    let across = tries.across;
    let held = across.each_ref().map(Option::is_some);
    let both = held == [true; 2];
    let own = [
        held[0] && (found[0] || !both),
        held[1] && (found[2] || !both),
    ];
    let folds = if own == [false; 2] { held } else { own };
    let given = across
        .each_ref()
        .map(|a| a.as_ref().is_some_and(|a| a.strength.is_some()));
    let free = [held[0] && !given[0], held[1] && !given[1]];
    let kept = [own[0] && given[0], own[1] && given[1]];
    let near = [folds[0] && free[0], folds[1] && free[1]];
    if kept == [false; 2] {
        for shown in [true, false] {
            tries.shown = shown;
            for (ends, again) in [(near, false), (free, near == free)] {
                if again || ends == [false; 2] {
                    continue;
                }
                if let Some(found) = tries.shorten(ends)? {
                    return Ok(Settled::shortened(found, shown));
                }
            }
            // at one strength, neither end helps the other where their tangents lead the surface
            // opposite ways: each alone then, and of two that fit the one shortened less
            if free == [true; 2] {
                let first = tries.shorten([true, false])?;
                let last = tries.shorten([false, true])?;
                let of = |x: &Option<(Strengths, HeldSurface)>| {
                    x.as_ref()
                        .and_then(|(s, _)| s.iter().flatten().copied().next())
                };
                let found = if of(&last) > of(&first) { last } else { first };
                if let Some(found) = found {
                    return Ok(Settled::shortened(found, shown));
                }
            }
        }
    }
    // the curve named: a given strength's that folds, else one that folds, else, for a fold in
    // the middle, a given one's
    let end = [kept, own, given, held]
        .iter()
        .find_map(|which| which.iter().position(|w| *w))
        .unwrap_or(0);
    // The largest there with the other tangent as it is. Where the other folds the loft too, none
    // fits so, and it is the largest with both brought down to it; else the largest of the other
    // alone, which is the one named then.
    let strength_of = |end: usize| {
        across
            .get(end)
            .and_then(Option::as_ref)
            .map_or(1.0, AcrossFace::factor)
    };
    let mut named = (end, 0.0);
    'found: for (which, ends) in [
        (end, [end == 0, end == 1]),
        (end, held),
        (1 - end, [end == 1, end == 0]),
    ] {
        for shown in [true, false] {
            tries.shown = shown;
            let range = [MIN_STRENGTH, strength_of(which)];
            if let Some((s, _)) = tries.largest([None; 2], ends, range)? {
                named = (which, s);
                break 'found;
            }
        }
        if !both {
            break;
        }
    }
    let (end, largest) = named;
    Err(PatchError::Refused(PatchRefusal::StrengthFolds {
        curve: if end == 0 { 0 } else { tries.last },
        strength: strength_of(end),
        largest,
    }))
}

/// What became of the breaks of a loft's curves that were brought to one weight ([`one_weight`]).
struct Joined {
    /// How near to each other joints are one ([`joint_gap`]).
    gap: f64,
    /// For each curve, each of its breaks as `[x, s]`: where it is now, and where it was in the
    /// curve as given, both rising. Those of the pieces left out at an end are at that end.
    places: Vec<Vec<[f64; 2]>>,
}

impl Joined {
    /// The nodes each curve as given is bounded between ([`loft_face_of`]), as `(x, s)`: every
    /// eighth of the surface, and where breaks of the curve were moved all of them, so that each
    /// piece is compared with what became of it.
    fn nodes(&self) -> Vec<Vec<(f64, f64)>> {
        let whole = [[0.0, 0.0], [1.0, 1.0]];
        self.places
            .iter()
            .map(|places| {
                let moved = places.iter().any(|[x, s]| x.to_bits() != s.to_bits());
                let places = if moved { places.as_slice() } else { &whole };
                let mut out = Vec::with_capacity(places.len() + LOFT_NODES);
                for w in places.windows(2) {
                    let &[[x0, s0], [x1, s1]] = w else { continue };
                    out.push((x0, s0));
                    out.extend(
                        (1..LOFT_NODES)
                            .map(|i| i as f64 / LOFT_NODES as f64)
                            .filter(|&x| x0 < x && x < x1)
                            .map(|x| (x, s0 + (x - x0) / (x1 - x0) * (s1 - s0))),
                    );
                }
                out.extend(places.last().map(|&[x, s]| (x, s)));
                out
            })
            .collect()
    }
}

/// The homogeneous curves `plain` of a held loft, and, where they were brought to one weight, what
/// became of their breaks.
/// That is done where the weight of one has a kink ([`weight_kinks`]): each is multiplied by the
/// weights of the others that are not its own. The surface blends numerators and weights apart,
/// so a kink that only one curve's weight has is a crease between them. An arc drawn to end where
/// its circle starts can end in a piece no longer than a rounding: ends shorter than half the
/// resolution `zone` are left out first ([`without_crumbs`]).
///
/// What is limited is the degrees of the different weights together, not the number of arcs: each
/// weight has its curve's degree, a spline with uneven weights included ([`WEIGHT_DEGREES`]).
///
/// A curve of so high a degree that its product with the others' weights, or the derivatives
/// across it, would pass the most a curve may have leaves all of them as they are: such a loft is
/// made as if no weight had a kink, and has the crease, which the full check can miss (scx#3934).
/// That takes a high degree without a weight of its own, a polynomial spline: a weight of that
/// degree is refused.
///
/// The curves here run by their lengths already ([`super::pace::by_length`]). Those refitted for it
/// have no weights, so what is brought to one weight is two curves that keep pace as written.
///
/// # Errors
///
/// [`PatchUnsupported::AcrossFit`] where a piece next to none long is left ([`SHORT_PIECE`]);
/// [`PatchUnsupported::HeldWeights`] where the weights are too many together
/// ([`WEIGHT_DEGREES`]): the surface could have the crease.
fn one_weight(
    plain: Vec<NurbsCurve<4>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<NurbsCurve<4>>, Option<Joined>), PatchError> {
    let mut kinks = false;
    for c in &plain {
        stop.check().map_err(|_| PatchError::Stopped)?;
        // its knots and points are read a fixed number of times here
        let read = c.points().len() as u64;
        budget.charge(read).map_err(PatchError::Exhausted)?;
        kinks |= weight_kinks(c)?;
    }
    if !kinks {
        return Ok((plain, None));
    }
    let gap = joint_gap(&plain, zone);
    let short = |c: &NurbsCurve<4>| {
        let at: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
        at.windows(2)
            .any(|w| matches!(w, [a, b] if b - a <= gap.max(SHORT_PIECE)))
    };
    // each from the weight 1: two arcs that start at other places of their pieces have weights
    // of other sizes, and the heavier would draw the surface between them to it
    let mut curves = Vec::with_capacity(plain.len());
    let mut fronts = Vec::with_capacity(plain.len());
    for (curve, c) in plain.iter().enumerate() {
        let (c, front) = without_crumbs(c, 0.5 * zone)?;
        fronts.push(front);
        if short(&c) {
            let refused = PatchUnsupported::AcrossFit { curve };
            return Err(PatchError::Unsupported(refused));
        }
        let w = c
            .point(0.0, Approach::Above)
            .map_err(PatchError::Compatible)?[3];
        curves.push(c.scaled([1.0 / w; 4]).ok_or(defect("a curve's weight"))?);
    }
    one_knot_for_each_break(&mut curves, gap)?;
    let places = plain
        .iter()
        .zip(&curves)
        .zip(fronts)
        .map(|((given, c), front)| {
            let now: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
            let last = now.len().saturating_sub(1);
            let at = |i: usize| now.get(i.saturating_sub(front).min(last)).copied();
            let given = given.knot_vector().breakpoints().enumerate();
            given
                .map(|(i, (s, _))| Some([at(i)?, s]))
                .collect::<Option<Vec<_>>>()
                .ok_or(defect("a curve's breaks"))
        })
        .collect::<Result<_, _>>()?;
    // the weights there are, each by the first curve that has it, but for a constant one
    let mut weights: Vec<&NurbsCurve<4>> = Vec::new();
    let mut degrees = 0;
    let mut own = Vec::with_capacity(curves.len());
    for c in &curves {
        let steady = |p: &[[f64; 4]]| matches!(p, [a, b] if a[3].to_bits() == b[3].to_bits());
        if c.points().windows(2).all(steady) {
            own.push(None);
            continue;
        }
        let mut at = None;
        for (i, w) in weights.iter().enumerate() {
            if same_weight(w, c, budget, stop)? {
                at = Some(i);
                break;
            }
        }
        own.push(Some(at.unwrap_or(weights.len())));
        if at.is_none() {
            weights.push(c);
            degrees += c.knot_vector().degree();
            if degrees > WEIGHT_DEGREES {
                let refused = PatchUnsupported::HeldWeights {
                    curve: own.len() - 1,
                };
                return Err(PatchError::Unsupported(refused));
            }
        }
    }
    // the degree each comes to, and a held one's derivatives across with it (`fields_across`)
    let past = |most: usize| {
        curves.iter().zip(&own).any(|(c, own)| {
            let has = own.and_then(|i| weights.get(i));
            let others = degrees - has.map_or(0, |w| w.knot_vector().degree());
            c.knot_vector().degree().min(most) + others + FIELD_DEGREE > scx_nurbs::MAX_DEGREE
        })
    };
    if past(FIELD_DEGREE) {
        // the weights are too many for lines, arcs and cubics
        let last = weights.len() - 1;
        let curve = own.iter().position(|o| *o == Some(last));
        let curve = curve.ok_or(defect("a curve's own weight"))?;
        return Err(PatchError::Unsupported(PatchUnsupported::HeldWeights {
            curve,
        }));
    }
    if past(scx_nurbs::MAX_DEGREE) {
        return Ok((plain, None));
    }
    let mut out = Vec::with_capacity(curves.len());
    for (c, own) in curves.iter().zip(own) {
        let mut c = c.clone();
        for (i, w) in weights.iter().enumerate() {
            if own != Some(i) {
                // joints that are one have one value by now: a knot that stayed beside one is
                // a break of its own
                c = times_weight(&c, w, BREAK_GAP, budget, stop)?;
            }
        }
        out.push(c);
    }
    Ok((out, Some(Joined { gap, places })))
}

/// The homogeneous curve `c` on `[0, 1]` without the pieces at its two ends that are shorter than
/// `least` together at an end: the piece beside them runs on to the curve's own end. Also how many
/// pieces are left out at its start. How far that moves the curve is bounded after, with its
/// distance from the surface.
fn without_crumbs(c: &NurbsCurve<4>, least: f64) -> Result<(NurbsCurve<4>, usize), PatchError> {
    let mut out = c.clone();
    let mut left_out = 0;
    for _ in 0..2 {
        // the second time it is the start's
        left_out = 0;
        let kv = out.knot_vector();
        let (p, mut knots, mut points) = (kv.degree(), kv.knots().to_vec(), out.points().to_vec());
        // each end in turn is the last: the curve is turned round after each
        let mut gone = 0.0;
        let mut kept = points.len();
        while kept > 2 * p {
            // the last piece is one of its own if the knots before its end are full
            let Some(&[a, .., b]) = knots.get(kept - p..kept) else {
                break;
            };
            let Some(piece) = points.get(kept - 1 - p..kept) else {
                break;
            };
            if a != b {
                break;
            }
            gone += polygon(piece);
            if gone.is_nan() || gone >= least {
                break;
            }
            kept -= p;
            left_out += 1;
        }
        if kept < points.len() {
            let end = points.last().copied().ok_or(defect("a curve's end"))?;
            let last = knots.get(kept).copied().ok_or(defect("a curve's end"))?;
            points.truncate(kept);
            let w = points.last().ok_or(defect("a curve's end"))?[3];
            if let Some(p) = points.last_mut() {
                *p = end.map(|x| x / end[3] * w);
            }
            knots.truncate(kept);
            knots.extend(core::iter::repeat_n(last, p + 1));
        }
        knots.reverse();
        points.reverse();
        let (Some(&lo), Some(&hi)) = (knots.last(), knots.first()) else {
            return Err(defect("a curve's knots"));
        };
        for t in &mut knots {
            *t = (hi - *t) / (hi - lo);
        }
        let kv = KnotVector::new(p, knots).map_err(PatchError::Compatible)?;
        out = NurbsCurve::new(kv, points, None).map_err(PatchError::Compatible)?;
    }
    // turned round twice for nothing, a curve would have other roundings in its knots
    Ok(if out.points().len() == c.points().len() {
        (c.clone(), 0)
    } else {
        (out, left_out)
    })
}

/// How near to each other, as a share of the curves, joints of `curves` are one. Two arcs drawn
/// apart meet their pieces a little apart, and a span that short is none: the check calls one
/// whose control points lie within a tenth of the resolution a flaw of the edge
/// ([`scx_curve::ShapeTest::InnerPoles`]). So it is a quarter of the resolution `zone` on the
/// shortest curve, and at most half of it on the longest, by their whole lengths. That says
/// nothing of how far a curve moves that runs faster in one place than on the whole, and nor does
/// the least gap ([`JOINT_GAP`]): what holds is the bound of each curve as given from the surface
/// ([`loft_face_of`]).
fn joint_gap(curves: &[NurbsCurve<4>], zone: f64) -> f64 {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for c in curves {
        let long = polygon(c.points());
        (least, most) = (least.min(long), most.max(long));
    }
    (0.25 * zone / least)
        .min(0.5 * zone / most)
        .clamp(JOINT_GAP, 1e-3)
}

/// The length of the polygon through the homogeneous `points`.
fn polygon(points: &[[f64; 4]]) -> f64 {
    let at = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    let side = |w: &[[f64; 4]]| match w {
        [a, b] => at(a).distance(at(b)),
        _ => 0.0,
    };
    points.windows(2).map(side).sum()
}

/// Gives the joints of `curves` that are one break (within `gap`) one value.
///
/// Only joints move, where a curve's pieces meet with full knots. Another inner knot of a smooth
/// curve stays where it is, since the curve would change its shape with it. Between two joints a
/// piece is its own control points alone, and only the parameter moves. So the joints take the
/// place of a knot that stays, else of one whose neighbours are not both joints, else the least.
fn one_knot_for_each_break(curves: &mut [NurbsCurve<4>], gap: f64) -> Result<(), PatchError> {
    let mut all: Vec<(f64, u8)> = Vec::new();
    for c in &*curves {
        let p = c.knot_vector().degree();
        let own: Vec<(f64, bool)> = c
            .knot_vector()
            .breakpoints()
            .map(|(t, m)| (t, m >= p))
            .collect();
        let joint = |i: usize| own.get(i).is_none_or(|&(_, full)| full);
        all.extend(own.iter().enumerate().map(|(i, &(t, full))| {
            let end = i == 0 || i + 1 == own.len();
            let stays = match (end, full) {
                (true, _) => 3,
                (_, false) => 2,
                _ => u8::from(!(joint(i - 1) && joint(i + 1))),
            };
            (t, stays)
        }));
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    // each break: its first knot, and the value it takes with how much that one stays
    let mut breaks: Vec<(f64, (f64, u8))> = Vec::new();
    for (t, stays) in all {
        match breaks.last_mut() {
            Some((first, to)) if t - *first <= gap => {
                if stays > to.1 {
                    *to = (t, stays);
                }
            }
            _ => breaks.push((t, (t, stays))),
        }
    }
    for c in curves {
        let old = c.knot_vector();
        let mut knots = Vec::with_capacity(old.knots().len());
        for (t, m) in old.breakpoints() {
            let i = breaks.partition_point(|b| b.0 <= t);
            let one = i.checked_sub(1).and_then(|i| breaks.get(i));
            let to = one.filter(|_| m >= old.degree()).map_or(t, |b| b.1.0);
            knots.extend(core::iter::repeat_n(to, m));
        }
        if knots
            .iter()
            .zip(old.knots())
            .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            let kv = KnotVector::new(old.degree(), knots).map_err(PatchError::Compatible)?;
            *c = NurbsCurve::new(kv, c.points().to_vec(), None).map_err(PatchError::Compatible)?;
        }
    }
    Ok(())
}

/// Whether two homogeneous curves on `[0, 1]` have one weight up to a factor.
fn same_weight(
    a: &NurbsCurve<4>,
    b: &NurbsCurve<4>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let at = |c: &NurbsCurve<4>, x: f64| -> Result<f64, PatchError> {
        Ok(c.point(x, Approach::Above)
            .map_err(PatchError::Compatible)?[3])
    };
    let mut breaks: Vec<f64> = a
        .knot_vector()
        .breakpoints()
        .chain(b.knot_vector().breakpoints())
        .map(|(t, _)| t)
        .collect();
    breaks.sort_by(f64::total_cmp);
    let (a0, b0) = (at(a, 0.0)?, at(b, 0.0)?);
    let parts = a
        .knot_vector()
        .degree()
        .max(b.knot_vector().degree())
        .max(1);
    for w in breaks.windows(2) {
        let &[lo, hi] = w else { continue };
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(parts as u64).map_err(PatchError::Exhausted)?;
        for i in 1..=parts {
            let x = lo + (hi - lo) * i as f64 / parts as f64;
            let (wa, wb) = (at(a, x)? * b0, at(b, x)? * a0);
            if (wa - wb).abs() > 1e-12 * wa.abs().max(wb.abs()) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Where along a loft's surface a curve of it has a corner of its own, rising.
fn corners_of(
    strands: &[Strand],
    joined: &Joined,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, PatchError> {
    let mut corners = Vec::new();
    for (c, places) in strands.iter().map(|s| &s.work).zip(&joined.places) {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let read = c.points().len() as u64;
        budget.charge(read).map_err(PatchError::Exhausted)?;
        let kv = c.knot_vector();
        for ((j, m), &[x, _]) in kv.breakpoints().zip(places) {
            if m < kv.degree() || x <= 0.0 || x >= 1.0 {
                continue;
            }
            let along = |side| -> Result<Vec3, PatchError> {
                let [h, d] = c.derivs::<2>(j, side).map_err(PatchError::Compatible)?;
                let ([x, y, z, w], [dx, dy, dz, dw]) = (h, d);
                Ok(Vec3::new(dx * w - x * dw, dy * w - y * dw, dz * w - z * dw))
            };
            if turned(along(Approach::Below)?, along(Approach::Above)?) {
                corners.push(x);
            }
        }
    }
    corners.sort_by(f64::total_cmp);
    Ok(corners)
}

/// Refuses a held loft of curves brought to one weight ([`one_weight`]) that still has a crease
/// where pieces of its curves meet: one curve runs on there at another speed, as a spline whose
/// knots don't go by its pieces' lengths, and another curve doesn't. The normals on both sides are
/// compared at 31 places across, by the check's own limit of one degree: a sample, which can miss
/// a crease and proves none away. At a corner of a curve (`corners`, rising) the crease is the
/// curve's.
pub(super) fn smooth_at_joints(
    surface: &NurbsSurface<3>,
    corners: impl Iterator<Item = f64>,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    let mut corners = corners.peekable();
    let kv = surface.knot_vector(ParamAxis::U);
    // both rise: the corners before a knot are passed once
    for (at, m) in kv.breakpoints() {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(1).map_err(PatchError::Exhausted)?;
        while corners.next_if(|c| *c < at - gap).is_some() {}
        if at <= 0.0 || at >= 1.0 || m < kv.degree() {
            continue;
        }
        if corners.peek().is_some_and(|c| *c <= at + gap) {
            continue;
        }
        for i in 1..32 {
            stop.check().map_err(|_| PatchError::Stopped)?;
            budget.charge(1).map_err(PatchError::Exhausted)?;
            let normal = |side| -> Result<Vec3, PatchError> {
                let jet = surface
                    .jet::<1>([at, f64::from(i) / 32.0], [side, Approach::Above])
                    .map_err(PatchError::Surface)?;
                let part = |a, b| jet.get(a, b).map(Vec3::from_array);
                let (Some(su), Some(sv)) = (part(1, 0), part(0, 1)) else {
                    return Err(defect("a loft's derivatives"));
                };
                Ok(su.cross(sv))
            };
            if turned(normal(Approach::Below)?, normal(Approach::Above)?) {
                let refused = PatchUnsupported::HeldSpeed { at };
                return Err(PatchError::Unsupported(refused));
            }
        }
    }
    Ok(())
}

/// Whether two directions are more than a degree apart; one that is none turns nowhere.
fn turned(a: Vec3, b: Vec3) -> bool {
    a.dot(b) < COS_ONE_DEGREE * a.length() * b.length()
}

/// The cosine of one degree, from which the check calls a joint a crease.
const COS_ONE_DEGREE: f64 = 0.999_847_695_156_391_3;

/// The skin of a held loft ([`held_skin`]).
struct HeldSkin {
    skin: NurbsSurface<4>,
    /// The tolerance each held end's derivatives were fitted to.
    tols: [Option<f64>; 2],
    /// Where the curves were brought to one weight, what became of their breaks ([`one_weight`]).
    joined: Option<Joined>,
}

/// The skin of a loft's `strands` at `v_at`, held against `across`.
fn held_skin(
    strands: &[Strand],
    v_at: &[f64],
    across: &[Option<AcrossFace<'_>>; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<HeldSkin, PatchError> {
    let m = strands.len();
    let mut tols = [None; 2];
    let works = strands.iter().map(|s| s.work.clone()).collect();
    let (mut curves, one) = one_weight(works, zone, budget, stop)?;
    let own = curves.clone();
    let gap = one
        .as_ref()
        .map_or_else(|| joint_gap(&own, zone), |j| j.gap);
    let along = Along::of(&own, gap, budget, stop)?;
    // For each held end: its order and the index of its first derivative curve in `curves`.
    let mut held: [Option<(usize, usize)>; 2] = [None, None];
    for ((end, a), slot) in across.iter().enumerate().zip(&mut held) {
        let Some(a) = a else { continue };
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (k, nb) = if end == 0 { (0, 1) } else { (m - 1, m - 2) };
        let (Some(vk), Some(vn), Some(curve), Some(neighbour)) =
            (v_at.get(k), v_at.get(nb), own.get(k), own.get(nb))
        else {
            return Err(defect("a held curve"));
        };
        let gap = (vk - vn).abs().max(1e-12);
        let face = FaceAlong::new(a, k)?;
        let h = Held {
            curve,
            neighbour: Some((neighbour, gap)),
            end,
            face,
            second: a.order == EndOrder::G2,
            strength: a.factor(),
            fix: None,
        };
        let (fits, tol) = if one.is_some() {
            fields_across(&h, &[0.0, 1.0], k, &along, budget, stop)?
        } else {
            fit_across(&h, &[0.0, 1.0], k, &along, None, budget, stop)?
        };
        *tols.get_mut(end).ok_or(defect("a held end"))? = Some(tol);
        *slot = Some((fits.len(), curves.len()));
        curves.extend(fits);
    }
    let all = CompatibleCurves::from_curves(&curves).map_err(PatchError::Compatible)?;
    let (knots, points, _) = all.into_parts();
    let n = knots.point_count();
    let rows = CompatibleCurves::new(knots.clone(), m, line_span(&points, 0, m * n)?, None)
        .map_err(PatchError::Compatible)?;
    let (edges, extra) = held_edges(&points, n, held)?;
    let q = CROSS_DEGREE.min(m - 1 + extra);
    let [start, end] = &edges;
    let skin = interpolate_rows(&rows, v_at, q, start, end).map_err(PatchError::Fit)?;
    Ok(HeldSkin {
        skin,
        tols,
        joined: one,
    })
}

fn line_span(points: &[[f64; 4]], from: usize, to: usize) -> Result<Vec<[f64; 4]>, PatchError> {
    points
        .get(from..to)
        .map(<[_]>::to_vec)
        .ok_or(defect("the rows"))
}

/// The face beside a held curve: the edges it runs along.
struct FaceAlong<'a> {
    edges: Vec<Beside<'a>>,
    /// The highest derivative of the face that is held.
    most: usize,
    /// The held curve, for the refusals.
    curve: usize,
}

/// One edge of a held curve's chain, with its face.
struct Beside<'a> {
    curve: &'a Curve,
    over: Extent1d,
    /// The sense the face's loop runs it in.
    sense: Sense,
    surface: &'a Surface,
    /// The edge on the surface.
    geom: &'a UseGeom,
    /// Points of the edge, by which the edge nearest a point is chosen.
    samples: Vec<Point3>,
}

/// The face's frame at a point of a held curve.
struct Frame<'a> {
    n: Vec3,
    t: Vec3,
    b: Vec3,
    /// The face's surface, the point's place on it and the side of the edge there the face is on.
    surface: &'a Surface,
    uv: Point2,
    side: KeptSide,
}

impl Frame<'_> {
    /// The face's normal curvature along `d`, a tangent of what goes on from it, about the
    /// surface's natural normal; `None` where it has none.
    fn bend(&self, d: Vec3) -> Result<Option<f64>, NoSide> {
        let sides = self.side.sides_toward(self.surface, self.uv, d)?;
        let bend = self.surface.normal_curvature(self.uv, sides, d);
        Ok(bend.map(|b| b.along))
    }
}

impl<'a> FaceAlong<'a> {
    fn new(a: &AcrossFace<'a>, curve: usize) -> Result<Self, PatchError> {
        if a.edges.is_empty() {
            return Err(PatchError::Refused(PatchRefusal::NotEdge { curve }));
        }
        let mut edges = Vec::with_capacity(a.edges.len());
        for &id in a.edges {
            let refuse = |r| PatchError::Refused(r);
            let edge = a
                .body
                .edge(id)
                .ok_or_else(|| refuse(PatchRefusal::NotEdge { curve }))?;
            let EdgeShape::Curve { curve: c, interval } = edge.shape() else {
                return Err(refuse(PatchRefusal::NotEdge { curve }));
            };
            let mut uses = edge.uses();
            let (Some(u), None) = (uses.next(), uses.next()) else {
                return Err(refuse(PatchRefusal::NotOpen { curve }));
            };
            let (lo, hi) = (interval.min(), interval.max());
            let samples = (0..=EDGE_SAMPLES)
                .map(|i| c.point(lo + (hi - lo) * i as f64 / EDGE_SAMPLES as f64))
                .collect();
            edges.push(Beside {
                curve: c,
                over: *interval,
                sense: u.sense(),
                surface: u.face().surface(),
                geom: u.geom(),
                samples,
            });
        }
        Ok(Self {
            edges,
            most: a.order.conditions() - 1,
            curve,
        })
    }

    /// The frame at `p`, where the held curve runs along `tangent` (the pin's `end_frame`).
    fn frame(
        &self,
        p: Point3,
        tangent: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Frame<'a>, PatchError> {
        let off = PatchError::Refused(PatchRefusal::OffFace { curve: self.curve });
        let mut best: Option<(f64, &Beside<'a>)> = None;
        for e in &self.edges {
            for q in &e.samples {
                let dist = q.distance(p);
                if best.is_none_or(|(b, _)| dist < b) {
                    best = Some((dist, e));
                }
            }
        }
        let (_, e) = best.ok_or(defect("an edge sample"))?;
        let near = e.curve.invert_within(p, Some(&e.over), budget, stop);
        let at = near
            .and_then(|i| e.curve.foot_within_metered(&e.over, p, i, budget, stop))
            .map_err(|cause| match cause {
                CurveError::Exhausted(x) => PatchError::Exhausted(x),
                CurveError::Stopped => PatchError::Stopped,
                other => PatchError::Make(other.into()),
            })?
            .at;
        let inside = if at >= e.over.max() {
            Approach::Below
        } else {
            Approach::Above
        };
        let along = e.curve.jet::<1>(at, inside).d[0] * e.sense.sign();
        let s = e.surface;
        let no_side = |NoSide| PatchError::Refused(PatchRefusal::NoSide { curve: self.curve });
        let (uv, side) = match e.geom {
            UseGeom::Pcurve { curve, .. } => {
                let side =
                    KeptSide::at(s, curve, e.over, e.sense, at, self.most).map_err(no_side)?;
                (curve.point(at), side)
            }
            UseGeom::Point(uv) => (*uv, KeptSide::new([0.0; 2], None)),
        };
        let n = s
            .normal(uv, side.sides_across(s, uv, along).map_err(no_side)?)
            .ok_or_else(|| off.clone())?
            .as_vec();
        let t = (tangent - n * tangent.dot(n))
            .normalized()
            .ok_or_else(|| off.clone())?
            .as_vec();
        let lp = if t.dot(along) >= 0.0 { t } else { -t };
        let b = lp.cross(n).normalized().ok_or(off)?.as_vec();
        Ok(Frame {
            n,
            t,
            b,
            surface: s,
            uv,
            side,
        })
    }
}

/// The skin's held edges from the fitted derivative curves among `points` (`n` control points
/// a curve): for each end, its order and the index of its first derivative curve. Returns the
/// edges and the count of conditions they add.
pub(super) fn held_edges(
    points: &[[f64; 4]],
    n: usize,
    held: [Option<(usize, usize)>; 2],
) -> Result<([Edge<4>; 2], usize), PatchError> {
    let line = |i: usize| {
        points
            .get(i * n..(i + 1) * n)
            .ok_or(defect("a fitted curve"))
    };
    let mut edges = [Edge::Point, Edge::Point];
    let mut extra = 0;
    for (h, edge) in held.iter().zip(&mut edges) {
        let Some((orders, at)) = *h else { continue };
        let d1 = line(at)?;
        let ends: Vec<End<4>> = if orders == 2 {
            let d2 = line(at + 1)?;
            d1.iter()
                .zip(d2)
                .map(|(&d1, &d2)| End::Curvature { d1, d2 })
                .collect()
        } else {
            d1.iter().map(|&d1| End::Tangent { d1 }).collect()
        };
        extra += orders;
        *edge = Edge::Held(ends);
    }
    Ok((edges, extra))
}

/// A held curve: its neighbour across, the face and the order.
struct Held<'a, 'c> {
    /// The curve, homogeneous on `[0, 1]`.
    curve: &'c NurbsCurve<4>,
    /// Its neighbour (homogeneous on `[0, 1]`) and the distance between them in the parameter
    /// across; `None` for a network's one held curve, which has no neighbour (the pin's
    /// `EndCondition::neighbour`, `None` where `nu < 2`).
    neighbour: Option<(&'c NurbsCurve<4>, f64)>,
    /// 0 for the first curve, 1 for the last.
    end: usize,
    face: FaceAlong<'a>,
    /// G2: the second derivative too.
    second: bool,
    /// The tangent strength: a factor on the natural tangent.
    strength: f64,
    /// On a network, the corrections through the cross curves (the pin's
    /// `EndCondition::corr`): `(da, dc, kb, kt, w', w'')` on `[0, 1]`, the interpolant across
    /// `u` of the cross curves' values less the natural ones, and of their weights' first and
    /// second derivatives. `None` on a loft.
    fix: Option<NurbsCurve<6>>,
}

/// The natural condition at a point of a held curve: the frame, the curve's point and weight,
/// and the parts `a` (out of the face) and `c` (along it) of the first derivative across.
struct Natural<'a> {
    f: Frame<'a>,
    p: Point3,
    w: f64,
    a: f64,
    c: f64,
}

impl<'a> Held<'a, '_> {
    /// The pin's `natural`: `a = |step| / gap` (negated at the last curve), `c = step . t / gap`,
    /// both times the strength; with no neighbour, `a = c = 0` (the field is then the cross
    /// curves' own, through the corrections).
    fn natural(&self, x: f64, budget: &mut Budget, stop: &Stop) -> Result<Natural<'a>, PatchError> {
        let [h, dh] = self
            .curve
            .derivs::<2>(x, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let w = h[3];
        if !(w.is_finite() && w > 0.0) {
            return Err(defect("a curve's weight"));
        }
        let p = Point3::new(h[0] / w, h[1] / w, h[2] / w);
        let tangent = Vec3::new(
            dh[0] * w - h[0] * dh[3],
            dh[1] * w - h[1] * dh[3],
            dh[2] * w - h[2] * dh[3],
        );
        let f = self.face.frame(p, tangent, budget, stop)?;
        let Some((neighbour, gap)) = self.neighbour else {
            return Ok(Natural {
                f,
                p,
                w,
                a: 0.0,
                c: 0.0,
            });
        };
        let q = point_of(neighbour, x)?;
        let (step, sign) = if self.end == 0 {
            (q - p, 1.0)
        } else {
            (p - q, -1.0)
        };
        let mut a = step.length() / gap * sign;
        let mut c = step.dot(f.t) / gap;
        // the whole tangent scaled, so it keeps its direction (strength 1 left as it was)
        if self.strength != 1.0 {
            a *= self.strength;
            c *= self.strength;
        }
        Ok(Natural { f, p, w, a, c })
    }

    /// The homogeneous derivatives across at `x`, `(w S_v + P w', w')` and
    /// `(w S_vv + 2 w' S_v + P w'', w'')`, with the out-of-face part of `S_v` in the surface's
    /// sense (positive where the tangent leaves the face). `S_v = a b + c t` and, for G2,
    /// `S_vv = n II(S_v) + kb b + kt t` (zero for G1), `a`, `c` natural plus the corrections
    /// (the pin's `derivatives_framed`).
    fn targets(
        &self,
        x: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([[f64; 4]; 2], f64), PatchError> {
        let Natural { f, p, w, a, c } = self.natural(x, budget, stop)?;
        let [da, dc, kb, kt, dw, ddw] = match &self.fix {
            Some(fix) => fix
                .point(x, Approach::Above)
                .map_err(PatchError::Compatible)?,
            None => [0.0; 6],
        };
        let (a, c) = (a + da, c + dc);
        let d1 = f.b * a + f.t * c;
        let d2 = if self.second {
            let curve = self.face.curve;
            let bend = f
                .bend(d1)
                .map_err(|NoSide| PatchError::Refused(PatchRefusal::NoSide { curve }))?
                .ok_or(PatchError::Refused(PatchRefusal::OffFace { curve }))?;
            f.n * (bend * d1.length_squared()) + f.b * kb + f.t * kt
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        let pv = p.to_vec();
        let h1 = d1 * w + pv * dw;
        let h2 = d2 * w + d1 * (2.0 * dw) + pv * ddw;
        let sign = if self.end == 0 { 1.0 } else { -1.0 };
        Ok(([[h1.x, h1.y, h1.z, dw], [h2.x, h2.y, h2.z, ddw]], a * sign))
    }

    /// The derivatives' largest sizes over 33 samples, refusing a tangent across that turns
    /// back over the face (the pin's `scale`).
    fn scale(&self, budget: &mut Budget, stop: &Stop) -> Result<[f64; 2], PatchError> {
        let mut big = [0.0_f64; 2];
        for k in 0..=SCALE_SAMPLES {
            let x = k as f64 / SCALE_SAMPLES as f64;
            let ([d1, d2], out) = self.targets(x, budget, stop)?;
            if out.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Err(PatchError::Refused(PatchRefusal::TurnsBack {
                    curve: self.face.curve,
                }));
            }
            big = [big[0].max(norm(d1)), big[1].max(norm(d2))];
        }
        Ok([big[0].max(1e-9), big[1].max(big[0] * 1e-3).max(1e-9)])
    }
}

/// The length of a homogeneous vector.
fn norm(h: [f64; 4]) -> f64 {
    h.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The point of the homogeneous curve `c` at `x`.
fn point_of(c: &NurbsCurve<4>, x: f64) -> Result<Point3, PatchError> {
    let h = c
        .point(x, Approach::Above)
        .map_err(PatchError::Compatible)?;
    let w = h[3];
    if !(w.is_finite() && w > 0.0) {
        return Err(defect("a curve's weight"));
    }
    Ok(Point3::new(h[0] / w, h[1] / w, h[2] / w))
}

/// Breaks closer than this are one break (the pin's `BREAK_GAP`): the parameters carry about
/// 1e-13 of rounding, so finer breaks resolve nothing.
pub(super) const BREAK_GAP: f64 = 1e-12;
/// The least share of a loft's curves within which their joints are one ([`joint_gap`]): for the
/// roundings of the parameters. It bounds no distance.
const JOINT_GAP: f64 = 1e-9;
/// A curve with a piece shorter than this share of it can't be brought to the others' weight
/// ([`one_weight`]): what its values say of so short a span is lost in their rounding.
const SHORT_PIECE: f64 = 1e-7;
/// The most the degrees of the different weights of a loft's curves come to for them to be
/// brought to one ([`one_weight`]): the cubics of the derivatives across are multiplied by all of
/// them, and a curve's degree has a limit. A curve's own degree (3 at most counts) comes on top of
/// the weights that are not its own. It is enough for 14 arcs cut in as many ways, or for one arc
/// and one weighted spline of degree 26 (25 with a line beside them).
/// The rounding grows about tenfold with each arc past six: at 14 the held edge was seen moved by
/// 4e-9 mm, and creases of 0.01 degrees.
const WEIGHT_DEGREES: usize = scx_nurbs::MAX_DEGREE - FIELD_DEGREE;
/// The degree the derivatives across are fitted at ([`fit_across`]).
const FIELD_DEGREE: usize = 3;
/// Where each span of the fit is checked, as fractions of the span: the quarter points and
/// the midpoint (the pin's `SAMPLES`, #24831). The error of a cubic that meets its data at a
/// span's ends has the shape `t^2 (1 - t)^2` of the Hermite remainder, largest at the
/// midpoint, which the quarter points alone see at 9/16 of its peak.
pub(super) const SAMPLES: [f64; 3] = [0.25, 0.5, 0.75];
/// The misfit a kink leaves at the quarter point nearer it, in units of `h J` (`h` the span's
/// width, `J` the jump of the slope), for a kink at a break of equal spans (the pin's
/// `KINK_QUARTER`, derived there: `(9 + 3 (2 - sqrt 3)) / 128`).
const KINK_QUARTER: f64 = 0.0766;
/// How many grading passes [`Mesh::grade`] makes at most (the pin's `GRADE_PASSES`): a pass
/// moves a refinement's grading one span outward, and the levels stay below 40.
const GRADE_PASSES: usize = 64;

/// One span of the fit's mesh: part `index` of base interval `interval` cut into
/// `m0 2^level` equal parts (the pin's `network::Span`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Span {
    interval: usize,
    level: u32,
    index: u64,
}

/// The fit's mesh: its base intervals, each cut into equal parts at the levels of its spans
/// (the pin's `network::Mesh`, #24605).
pub(super) struct Mesh<'b> {
    base: &'b [f64],
    m0: u64,
    spans: Vec<Span>,
}

impl<'b> Mesh<'b> {
    /// Each interval of `base` cut into `m0` equal parts.
    pub(super) fn new(base: &'b [f64], m0: usize) -> Result<Self, PatchError> {
        let m0 = u64::try_from(m0).map_err(|_| defect("a span count"))?;
        let mut spans = Vec::new();
        for interval in 0..base.len().saturating_sub(1) {
            spans.extend((0..m0).map(|index| Span {
                interval,
                level: 0,
                index,
            }));
        }
        Ok(Self { base, m0, spans })
    }

    /// How many parts of its interval a span at `level` is: `m0 2^level`, below `2^53` so it
    /// and every index are exact as floats.
    pub(super) fn parts(&self, level: u32) -> Result<u64, PatchError> {
        1u64.checked_shl(level)
            .and_then(|p| p.checked_mul(self.m0))
            .filter(|p| *p < 1u64 << 53)
            .ok_or(defect("a span past the mesh's levels"))
    }

    /// The ends of base interval `i`.
    fn interval(&self, i: usize) -> Result<(f64, f64), PatchError> {
        match (self.base.get(i), self.base.get(i + 1)) {
            (Some(&a), Some(&b)) => Ok((a, b)),
            _ => Err(defect("a base interval index")),
        }
    }

    /// Break `i` of `interval` cut at `level`: `a + (b - a) i / (m0 2^level)`, the interval's
    /// ends exactly. Equal cuts use the same expression, so a mesh that is not refined has
    /// the equal breaks bit for bit, and a break is the same float at every level that has it.
    fn at(&self, interval: usize, level: u32, i: u64) -> Result<f64, PatchError> {
        let (a, b) = self.interval(interval)?;
        let n = self.parts(level)?;
        Ok(if i == 0 {
            a
        } else if i >= n {
            b
        } else {
            a + (b - a) * i as f64 / n as f64
        })
    }

    /// The breaks: each span's start and the last span's end.
    pub(super) fn breaks(&self) -> Result<Vec<f64>, PatchError> {
        let mut out = Vec::with_capacity(self.spans.len() + 1);
        for s in &self.spans {
            out.push(self.at(s.interval, s.level, s.index)?);
        }
        if let Some(s) = self.spans.last() {
            out.push(self.at(s.interval, s.level, s.index.saturating_add(1))?);
        }
        Ok(out)
    }

    /// How many spans the mesh has.
    pub(super) fn len(&self) -> usize {
        self.spans.len()
    }

    /// Each span's width ([`Self::width`]), in order.
    pub(super) fn widths(&self) -> Result<Vec<f64>, PatchError> {
        self.spans.iter().map(|s| self.width(*s)).collect()
    }

    /// The most parts any base interval is cut into at its finest span: `m0 2^level`.
    pub(super) fn finest(&self) -> Result<u64, PatchError> {
        self.parts(self.spans.iter().map(|s| s.level).max().unwrap_or(0))
    }

    /// A span's width, from its interval and level (so spans of one interval compare exactly).
    fn width(&self, s: Span) -> Result<f64, PatchError> {
        let (a, b) = self.interval(s.interval)?;
        Ok((b - a) / self.parts(s.level)? as f64)
    }

    /// The mesh with each span flagged in `cut` split into its two halves.
    pub(super) fn split(&mut self, cut: &[bool]) -> Result<(), PatchError> {
        let past = || defect("a span past the mesh's levels");
        let mut out = Vec::with_capacity(self.spans.len() * 2);
        for (s, c) in self.spans.iter().zip(cut) {
            if *c {
                let level = s.level.checked_add(1).ok_or_else(past)?;
                let index = s.index.checked_mul(2).ok_or_else(past)?;
                self.parts(level)?;
                out.push(Span { level, index, ..*s });
                out.push(Span {
                    level,
                    index: index + 1,
                    ..*s
                });
            } else {
                out.push(*s);
            }
        }
        self.spans = out;
        Ok(())
    }

    /// Splits every span more than twice as wide as a refined neighbour (level above 0), pass
    /// by pass, until none is or [`GRADE_PASSES`] are made, so the misfit a span leaves does
    /// not grow into coarser neighbours (the interpolant's Lebesgue constant is 3.2 at ratio
    /// 2, 153 at ratio 4, the pin's #24604 design). Spans of the start mesh are not split for
    /// each other, nor spans across a `corners` joint where a target breaks.
    pub(super) fn grade(&mut self, corners: &[f64]) -> Result<(), PatchError> {
        for _ in 0..GRADE_PASSES {
            let widths: Vec<f64> = self
                .spans
                .iter()
                .map(|s| self.width(*s))
                .collect::<Result<_, _>>()?;
            let breaks = self.breaks()?;
            // the break between span `i` and span `i + 1` is a corner
            let corner = |i: usize| {
                breaks
                    .get(i + 1)
                    .is_some_and(|x| corners.iter().any(|c| (c - x).abs() <= BREAK_GAP))
            };
            let finer = |w: f64, j: Option<usize>| {
                j.and_then(|j| self.spans.get(j).zip(widths.get(j)))
                    .is_some_and(|(n, wn)| n.level > 0 && w > 2.0 * wn)
            };
            let cut: Vec<bool> = widths
                .iter()
                .enumerate()
                .map(|(i, &w)| {
                    let left = i.checked_sub(1).filter(|&j| !corner(j));
                    let right = i.checked_add(1).filter(|_| !corner(i));
                    finer(w, left) || finer(w, right)
                })
                .collect();
            if !cut.contains(&true) {
                return Ok(());
            }
            self.split(&cut)?;
        }
        Ok(())
    }
}

/// The distance between two homogeneous vectors.
fn gap4(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// `2 a - b`, the linear extrapolation one step past `a` from `b`.
fn past(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    let mut out = [0.0; 4];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = 2.0 * x - y;
    }
    out
}

/// The inner knots of the curves a fit across is blended with, rising.
struct Along {
    knots: Vec<f64>,
    /// How near to each other a break of the fit and a knot are one ([`joint_gap`]).
    gap: f64,
}

impl Along {
    fn of(
        curves: &[NurbsCurve<4>],
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, PatchError> {
        let mut knots = Vec::new();
        for c in curves {
            super::pace::pay(budget, stop, c.points().len())?;
            knots.extend(inner_knots(c.knot_vector()));
        }
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        Ok(Self { knots, gap })
    }

    /// The rising `breaks` of a fit's mesh, each inner one that stands beside a knot on that knot:
    /// the blend has the knots of both, and between two that are next to one it would have a span
    /// that is none. The fit goes through its values at whatever breaks it is given, so nothing
    /// else moves. No break moves by more than a quarter of a span beside it.
    fn taken_by(&self, breaks: &[f64]) -> Vec<f64> {
        let mut out = breaks.to_vec();
        for (w, slot) in breaks.windows(3).zip(out.iter_mut().skip(1)) {
            let &[before, x, after] = w else { continue };
            let reach = self.gap.min(0.25 * (x - before).min(after - x));
            let i = self.knots.partition_point(|k| *k < x);
            let beside = [i.checked_sub(1), Some(i)].into_iter().flatten();
            let nearest = beside
                .filter_map(|i| self.knots.get(i).copied())
                .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()));
            if let Some(k) = nearest.filter(|k| (k - x).abs() <= reach) {
                *slot = k;
            }
        }
        out
    }
}

/// The targets of a fit across: the homogeneous derivatives at a parameter, both orders.
type Value<'v> = dyn FnMut(f64) -> Result<[[f64; 4]; 2], PatchError> + 'v;

/// For each order, whether the fitted derivative breaks at the held curve's joint `j` (the
/// pin's `breaks_at` for a cross-boundary field): its one-sided values there, each
/// extrapolated linearly from two points a 64th of `reach` on its side (at most a 64th of the
/// way to the next joint or the end), differ by more than its tolerance. A joint at the end
/// itself has no side there and is no break.
fn breaks_at(
    value: &mut Value<'_>,
    joints: &[f64],
    tol: [f64; 2],
    j: f64,
    reach: [f64; 2],
) -> Result<[bool; 2], PatchError> {
    let (mut below, mut above) = (0.0f64, 1.0f64);
    for &x in joints {
        if x < j - BREAK_GAP {
            below = below.max(x);
        } else if x > j + BREAK_GAP {
            above = above.min(x);
        }
    }
    let (gl, gr) = (j - below, above - j);
    if !(gl > BREAK_GAP && gr > BREAK_GAP) {
        return Ok([false; 2]);
    }
    let (a, b) = (reach[0].min(gl) / 64.0, reach[1].min(gr) / 64.0);
    let (m2, m1) = (value(j - 2.0 * a)?, value(j - a)?);
    let (p1, p2) = (value(j + b)?, value(j + 2.0 * b)?);
    let mut out = [false; 2];
    for ((((b, m1), m2), (p1, p2)), t) in out
        .iter_mut()
        .zip(m1)
        .zip(m2)
        .zip(p1.into_iter().zip(p2))
        .zip(tol)
    {
        let jump = gap4(past(m1, m2), past(p1, p2));
        *b = jump.is_nan() || jump > t;
    }
    Ok(out)
}

/// Whether order `o` breaks ([`breaks_at`]) at a joint at an end of the span `[lo, hi]`, each
/// side read within the span's width (the pin's `breaks_at_joint`).
fn breaks_at_joint(
    value: &mut Value<'_>,
    joints: &[f64],
    tol: [f64; 2],
    o: usize,
    lo: f64,
    hi: f64,
) -> Result<bool, PatchError> {
    let h = hi - lo;
    for &j in joints {
        if ((j - lo).abs() <= BREAK_GAP || (j - hi).abs() <= BREAK_GAP)
            && breaks_at(value, joints, tol, j, [h, h])?
                .get(o)
                .copied()
                .unwrap_or(false)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The joints of a held curve where its derivatives across may jump: its inner knots where
/// its own tangent may turn (multiplicity at least its degree: the meeting of two edges of a
/// chain, or a corner), the pin's `Track::joint_params` of a chain's pieces.
fn joints_of(c: &NurbsCurve<4>) -> Vec<f64> {
    let kv = c.knot_vector();
    let (lo, hi) = (kv.domain().min(), kv.domain().max());
    kv.breakpoints()
        .filter(|&(t, m)| t > lo && t < hi && m >= kv.degree())
        .map(|(t, _)| t)
        .collect()
}

/// A span's misfit past the tolerance of one order ([`fit_across`], the pin's `Miss`).
#[derive(Clone, Copy)]
struct Miss {
    span: usize,
    order: usize,
    /// `off` over the order's tolerance.
    ratio: f64,
    /// The largest misfit past the tolerance at the span's quarter points; 0 where only the
    /// midpoint misses.
    quarter: f64,
}

/// Whether the weight of the homogeneous curve `c` has a kink at one of its joints: an arc of
/// more pieces than one is smooth where they meet, but its weight is not.
fn weight_kinks(c: &NurbsCurve<4>) -> Result<bool, PatchError> {
    for j in joints_of(c) {
        let mut slope = [0.0; 2];
        for (s, side) in slope.iter_mut().zip([Approach::Below, Approach::Above]) {
            let [p, d] = c.derivs::<2>(j, side).map_err(PatchError::Compatible)?;
            *s = d[3] / p[3];
        }
        let [below, above] = slope;
        if (below - above).abs() > 1e-9 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The derivatives across along held curve `k` and the tolerance the first was fitted to
/// ([`fit_across`]), for curves brought to one weight ([`one_weight`]). They are the surface's
/// own times that weight: no smooth curve follows them over a kink of the weight, so the
/// surface's own are fitted and the products with the weight are exact ([`times_weight`]).
fn fields_across(
    h: &Held<'_, '_>,
    base: &[f64],
    k: usize,
    along: &Along,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<NurbsCurve<4>>, f64), PatchError> {
    let heaviest = h.curve.points().iter().map(|p| p[3]).fold(0.0, f64::max);
    let (fits, tol) = fit_across(h, base, k, along, Some(heaviest), budget, stop)?;
    let fits = fits
        .iter()
        .map(|f| times_weight(f, h.curve, along.gap, budget, stop))
        .collect::<Result<_, _>>()?;
    Ok((fits, tol))
}

/// The curve `f` times the weight of `c`, both on `[0, 1]`: the piecewise polynomial of the
/// sum of their degrees, as smooth at each knot as the two are there, read from its values at
/// as many places as it has control points. A knot of `f` that is a joint of `c`
/// (within `gap`) takes its value.
fn times_weight(
    f: &NurbsCurve<4>,
    c: &NurbsCurve<4>,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<4>, PatchError> {
    let (kf, kc) = (f.knot_vector(), c.knot_vector());
    let p = kf.degree() + kc.degree();
    // both rise: the knots of `c` below `t - gap` are passed once
    let own: Vec<(f64, usize)> = kc
        .breakpoints()
        .map(|(t, m)| (t, m + kf.degree()))
        .collect();
    let mut at = own.clone();
    let mut i = 0;
    for (t, m) in kf.breakpoints() {
        let m = m + kc.degree();
        while own.get(i).is_some_and(|(a, _)| *a < t - gap) {
            i += 1;
        }
        match at.get_mut(i) {
            Some((a, had)) if i < own.len() && *a <= t + gap => *had = m.max(*had),
            _ => at.push((t, m)),
        }
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    let flat: Vec<f64> = at
        .into_iter()
        .flat_map(|(t, m)| core::iter::repeat_n(t, m))
        .collect();
    let places: Vec<f64> = flat
        .windows(p + 2)
        .filter_map(|w| w.get(1..=p))
        .map(|w| (w.iter().sum::<f64>() / p as f64).clamp(0.0, 1.0))
        .collect();
    let kv = KnotVector::new(p, flat).map_err(PatchError::Compatible)?;
    let mut data = Vec::with_capacity(places.len());
    for &x in &places {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(p as u64).map_err(PatchError::Exhausted)?;
        let v = f
            .point(x, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let w = c
            .point(x, Approach::Above)
            .map_err(PatchError::Compatible)?[3];
        data.push(v.map(|v| v * w));
    }
    interpolate_on(&kv, &data, &places, &End::Point, &End::Point)
        .map_err(|_| defect("a derivative across times the weight"))?
        .into_curve()
        .map_err(|_| defect("a derivative across times the weight as a curve"))
}

/// The cubic fits of the homogeneous derivatives across along held curve `k` on `[0, 1]` (the
/// pin's `fit_direction` with no end derivatives, #24605 and #24831): one common space for
/// both orders, through the values at the breaks and the middles of the end spans, refined
/// where the fit misses. The start mesh cuts each interval of `base` (rising from 0 to 1) into
/// `m0 = ceil(MIN_SPANS / intervals)` equal parts; each round checks every span at
/// [`SAMPLES`] against [`FIT_SHARE`] of the derivative's largest size, splits every span that
/// misses in half and grades the mesh ([`Mesh::grade`]). A network that fits on its start mesh
/// is fitted on it, as with equal spans.
///
/// `K` is the last level equal spans doubled reached (the smallest `k` with
/// `intervals m0 2^k 2 > MAX_SPANS`). A span at `K` or past it that misses only at its
/// midpoint is split; one that misses at a quarter point beside a joint where the derivative
/// jumps ([`breaks_at_joint`]) is refused at once (the misfit there does not fall with the
/// span); a coarser neighbour of any other is split with it and the miss judged later; one
/// judged is refused where half the derivative's polyline over the span is shorter than
/// `tol / (2 KINK_QUARTER sin(TANGENT_TOL / 2))` (a kink above [`TANGENT_TOL`] is not fitted
/// by splitting) or its half width is below `2 BREAK_GAP`. More than [`MAX_SPANS`] spans
/// refuse. The pin's further rules for a fitted curve leaning out of a face and for an end
/// that takes two derivatives do not arise: the curves here are exact, not fitted, and the
/// fits take no end derivatives.
///
/// A break beside a knot of the curves the fit is blended with stands on it ([`Along`]).
///
/// With `weighed`, the largest weight of the curve, the derivatives are fitted without the
/// weight ([`fields_across`]), to the same tolerance once it is on them.
///
/// # Errors
///
/// [`PatchUnsupported::AcrossFit`] where the fit is refused; the targets' refusals.
fn fit_across(
    h: &Held<'_, '_>,
    base: &[f64],
    k: usize,
    along: &Along,
    weighed: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<NurbsCurve<4>>, f64), PatchError> {
    let refused = || PatchError::Unsupported(PatchUnsupported::AcrossFit { curve: k });
    let scale = h.scale(budget, stop)?;
    let whole = scale.map(|s| s * FIT_SHARE);
    let tol = whole.map(|t| t / weighed.unwrap_or(1.0));
    let orders = if h.second { 2 } else { 1 };
    let intervals = base.len().saturating_sub(1).max(1);
    let m0 = MIN_SPANS.div_ceil(intervals);
    // The last level of equal spans (at most 6: `intervals m0` is at least MIN_SPANS).
    let mut last = 0u32;
    while intervals
        .checked_mul(m0)
        .and_then(|n| n.checked_mul(1usize.checked_shl(last)?))
        .and_then(|n| n.checked_mul(2))
        .is_some_and(|n| n <= MAX_SPANS)
    {
        last += 1;
    }
    let mut mesh = Mesh::new(base, m0)?;
    let joints = joints_of(h.curve);
    let mut value = |x: f64| -> Result<[[f64; 4]; 2], PatchError> {
        let (both, _) = h.targets(x, budget, stop)?;
        if weighed.is_none() {
            return Ok(both);
        }
        let w = h
            .curve
            .point(x, Approach::Above)
            .map_err(PatchError::Compatible)?[3];
        Ok(both.map(|d| d.map(|v| v / w)))
    };
    // The joints where a derivative breaks, each side read at the last level of equal spans
    // of its base interval: grading does not cross them.
    let level_k = mesh.parts(last)? as f64;
    let mut corners: Vec<f64> = Vec::new();
    for &j in &joints {
        let Some(at) = base.iter().position(|b| (b - j).abs() <= BREAK_GAP) else {
            continue;
        };
        let side = |d: isize| Some((base.get(at.checked_add_signed(d)?)? - base.get(at)?).abs());
        let (Some(l), Some(r)) = (side(-1), side(1)) else {
            continue;
        };
        let breaks = breaks_at(&mut value, &joints, tol, j, [l / level_k, r / level_k])?;
        if breaks.iter().take(orders).any(|b| *b) {
            corners.push(j);
        }
    }
    let kink = 2.0 * KINK_QUARTER * scx_num::fmath::sin(TANGENT_TOL / 2.0);
    for _ in 0..=MAX_SPANS {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let breaks = along.taken_by(&mesh.breaks()?);
        let spans = breaks.len() - 1;
        let span = |i: usize| match (breaks.get(i), breaks.get(i + 1)) {
            (Some(&a), Some(&b)) => Ok((a, b)),
            _ => Err(defect("a span of the fit")),
        };
        let (first, end) = (span(0)?, span(spans - 1)?);
        let mut at = breaks.clone();
        at.insert(1, f64::midpoint(first.0, first.1));
        at.insert(at.len() - 1, f64::midpoint(end.0, end.1));
        let mut flat = vec![0.0; 4];
        flat.extend(breaks.iter().skip(1).take(spans - 1).copied());
        flat.extend([1.0; 4]);
        let kv = KnotVector::new(3, flat).map_err(PatchError::Compatible)?;
        let mut data: [Vec<[f64; 4]>; 2] = [Vec::new(), Vec::new()];
        for &x in &at {
            let [d1, d2] = value(x)?;
            data[0].push(d1);
            data[1].push(d2);
        }
        let mut fits = Vec::with_capacity(orders);
        for d in data.iter().take(orders) {
            let spline =
                interpolate_on(&kv, d, &at, &End::Point, &End::Point).map_err(|_| refused())?;
            fits.push(
                spline
                    .into_curve()
                    .map_err(|_| defect("a fit across as a curve"))?,
            );
        }
        let mut misses: Vec<Miss> = Vec::new();
        for s in 0..spans {
            let (a, b) = span(s)?;
            let mut found = [None::<Miss>; 2];
            for q in SAMPLES {
                let x = a + (b - a) * q;
                let want = value(x)?;
                for (o, (c, want)) in fits.iter().zip(want).enumerate() {
                    let got = c
                        .point(x, Approach::Above)
                        .map_err(PatchError::Compatible)?;
                    let off = gap4(got, want);
                    let t = tol.get(o).copied().unwrap_or(0.0);
                    if off > t
                        && let Some(slot) = found.get_mut(o)
                    {
                        let m = slot.get_or_insert(Miss {
                            span: s,
                            order: o,
                            ratio: 0.0,
                            quarter: 0.0,
                        });
                        m.ratio = m.ratio.max(off / t);
                        // the late-miss rules judge the quarter points only
                        if q != 0.5 {
                            m.quarter = m.quarter.max(off);
                        }
                    }
                }
            }
            misses.extend(found.into_iter().flatten());
        }
        if misses.is_empty() {
            return Ok((fits, whole[0]));
        }
        let mut cut = vec![false; mesh.spans.len()];
        for m in &misses {
            if let Some(c) = cut.get_mut(m.span) {
                *c = true;
            }
        }
        // Misses at the last level of equal spans or past it, the worst first: refuse where
        // splitting would fit what equal spans refused.
        let mut late: Vec<Miss> = misses
            .iter()
            .filter(|m| mesh.spans.get(m.span).is_some_and(|sp| sp.level >= last))
            .copied()
            .collect();
        late.sort_by(|a, b| b.ratio.total_cmp(&a.ratio));
        for m in late {
            let (lo, hi) = span(m.span)?;
            let w = hi - lo;
            let t = tol.get(m.order).copied().unwrap_or(0.0);
            let floor = w / 2.0 < 2.0 * BREAK_GAP;
            if m.quarter <= 0.0 {
                // a miss at the midpoint only is split, unless the floor forbids it
                if floor {
                    return Err(refused());
                }
                continue;
            }
            if breaks_at_joint(&mut value, &joints, tol, m.order, lo, hi)? {
                return Err(refused());
            }
            let mut coarse = false;
            for j in [m.span.checked_sub(1), m.span.checked_add(1)]
                .into_iter()
                .flatten()
            {
                if mesh.spans.get(j).is_some_and(|sp| sp.level < last) {
                    coarse = true;
                    if let Some(c) = cut.get_mut(j) {
                        *c = true;
                    }
                }
            }
            if coarse {
                continue;
            }
            let mut length = 0.0;
            let mut prev: Option<[f64; 4]> = None;
            for x in [lo, lo + w * 0.25, lo + w * 0.75, hi] {
                let p = value(x)?.get(m.order).copied().unwrap_or([0.0; 4]);
                if let Some(q) = prev {
                    length += gap4(p, q);
                }
                prev = Some(p);
            }
            if length / 2.0 * kink <= t || floor {
                return Err(refused());
            }
        }
        mesh.split(&cut)?;
        mesh.grade(&corners)?;
        if mesh.spans.len() > MAX_SPANS {
            return Err(refused());
        }
    }
    Err(refused())
}

/// The angle (radians) within which a cross curve must leave a held face tangent, and its
/// tangent must leave the face (the pin's `TANGENT_TOL`).
pub(super) const TANGENT_TOL: f64 = 0.0175;
/// The share of the face's normal curvature (or of `1 / size`, the larger) within which a
/// cross curve must follow it at a G2 edge (the pin's `CURVATURE_TOL`).
const CURVATURE_TOL: f64 = 0.02;

/// The fitted derivative fields across a held end of a network (one for G1, two for G2) and
/// the tolerance the first met, for each end; `None` for an end not held.
pub(super) type Fields = [Option<(Vec<NurbsCurve<4>>, f64)>; 2];

/// The held edges of a network (row `PT37d`, the pin's `network_surface` with an
/// `EndCondition` on the first or last u-curve and cross curves): `us` and `vs` the homogeneous
/// curves on `[0, 1]` that the surface is blended from, crossing at `u_at` and `v_at`, `size`
/// the network's size. For each held end, the fits of the homogeneous derivatives across it
/// (one for G1, two for G2), whose values at the crossings are the cross curves' own up to
/// their part along the face's normal (module docs of `gordon`, "Held"), with the tolerance
/// the first derivative's fit met; `None` for an end not held. `first` numbers the curves for
/// the refusals: `us[k]` is curve `first[0] + k`, `vs[l]` curve `first[1] + l` (the v-curves
/// count after the u-curves, whichever family is held).
///
/// # Errors
///
/// As [`loft_curves_across`]'s held curves, the cross curves numbered by `first`:
/// [`PatchRefusal::CrossNotTangent`], [`PatchRefusal::TurnsBack`] and
/// [`PatchRefusal::CrossCurvature`] where a cross curve does not leave the face tangent, turns
/// back over it, or does not follow its curvature.
#[allow(clippy::too_many_arguments)]
pub(super) fn network_holds(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    u_at: &[f64],
    v_at: &[f64],
    across: &[Option<AcrossFace<'_>>; 2],
    places: &[Vec<Option<Place>>; 2],
    first: [usize; 2],
    size: f64,
    zone: f64,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fields, PatchError> {
    let m = us.len();
    let [own, cross_first] = first;
    let p = CROSS_DEGREE.min(vs.len().saturating_sub(1)).max(1);
    let mut out = [None, None];
    if across.iter().all(Option::is_none) {
        return Ok(out);
    }
    let along = Along::of(us, joint_gap(us, zone), budget, stop)?;
    for ((end, a), slot) in across.iter().enumerate().zip(&mut out) {
        let Some(a) = a else { continue };
        stop.check().map_err(|_| PatchError::Stopped)?;
        // A family of one curve: its one curve is held at its start and has no neighbour (the
        // pin's `end_conditions` with `nu < 2`).
        let (k, nb) = match (end, m) {
            (_, 1) => (0, None),
            (0, _) => (0, Some(1)),
            _ => (m - 1, m.checked_sub(2)),
        };
        let (Some(&vk), Some(curve)) = (v_at.get(k), us.get(k)) else {
            return Err(defect("a held curve"));
        };
        let neighbour = match nb {
            Some(nb) => {
                let (Some(&vn), Some(neighbour)) = (v_at.get(nb), us.get(nb)) else {
                    return Err(defect("a held curve's neighbour"));
                };
                Some((neighbour, (vk - vn).abs().max(1e-12)))
            }
            None => None,
        };
        let mut h = Held {
            curve,
            neighbour,
            end,
            face: FaceAlong::new(a, own + k)?,
            second: a.order == EndOrder::G2,
            strength: a.factor(),
            fix: None,
        };
        let side = if end == 0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let mut rows: Vec<[f64; 6]> = Vec::with_capacity(vs.len());
        let place = |l: usize| places.get(end).and_then(|p| p.get(l)).copied().flatten();
        for (l, (cross, &x)) in vs.iter().zip(u_at).enumerate() {
            let nat = h.natural(x, budget, stop)?;
            let row = crossing(&h, &nat, cross, place(l), vk, side, cross_first + l, size)?;
            rows.push(row);
        }
        // One curve across: the correction is its value, constant (the pin's `Across` gives a
        // lone value a zero slope).
        let (rows, fix_at) = match (rows.as_slice(), u_at) {
            (&[row], [_]) => (vec![row, row], &[0.0, 1.0][..]),
            _ => (rows, u_at),
        };
        let kv = knots_beside(fix_at, p, [0, 0], us, beside, budget, stop)?;
        let fix = interpolate_on(&kv, &rows, fix_at, &End::Point, &End::Point)
            .map_err(|cause| {
                PatchError::Fit(SurfaceFitError::Fit {
                    axis: ParamAxis::U,
                    cause,
                })
            })?
            .into_curve()
            .map_err(PatchError::Compatible)?;
        let mut base: Vec<f64> = [0.0, 1.0]
            .into_iter()
            .chain(u_at.iter().copied())
            .chain(inner_knots(fix.knot_vector()))
            .chain(inner_knots(curve.knot_vector()))
            .filter(|x| (0.0..=1.0).contains(x))
            .collect();
        base.sort_by(f64::total_cmp);
        base.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
        h.fix = Some(fix);
        *slot = Some(fit_across(&h, &base, own + k, &along, None, budget, stop)?);
    }
    Ok(out)
}

/// The corner where held curve `curve` (numbered `ids[0]`, held against `a`) meets held
/// curve `other` (numbered `ids[1]`, held against `b`) at its parameter `x`: refused as
/// [`PatchRefusal::CreasedCorner`] where the two faces' tangent planes there are more than
/// [`TANGENT_TOL`] apart, whichever way each normal points (the pin's check in `construct`,
/// #23840). `ids` are `[u-curve, v-curve]` when `curve` is a u-curve.
#[allow(clippy::too_many_arguments)]
pub(super) fn creased_corner(
    curve: &NurbsCurve<4>,
    x: f64,
    other: &NurbsCurve<4>,
    y: f64,
    faces: [&AcrossFace<'_>; 2],
    ids: [usize; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PatchError> {
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((c, t), (face, (id, n))) in [(curve, x), (other, y)]
        .into_iter()
        .zip(faces.into_iter().zip(ids.into_iter().zip(&mut normals)))
    {
        let side = if t >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        };
        let [h, dh] = c.derivs::<2>(t, side).map_err(PatchError::Compatible)?;
        let w = h[3];
        if !(w.is_finite() && w > 0.0) {
            return Err(defect("a curve's weight"));
        }
        let p = Point3::new(h[0] / w, h[1] / w, h[2] / w);
        let tangent = Vec3::new(
            dh[0] * w - h[0] * dh[3],
            dh[1] * w - h[1] * dh[3],
            dh[2] * w - h[2] * dh[3],
        );
        *n = FaceAlong::new(face, id)?.frame(p, tangent, budget, stop)?.n;
    }
    let [nu, nv] = normals;
    let sin = nu.cross(nv).length().clamp(0.0, 1.0);
    if sin > scx_num::fmath::sin(TANGENT_TOL) {
        return Err(PatchError::Refused(PatchRefusal::CreasedCorner {
            u: ids[0],
            v: ids[1],
            degrees: scx_num::fmath::asin(sin).to_degrees(),
        }));
    }
    Ok(())
}

/// The interior knots of `kv`.
fn inner_knots(kv: &KnotVector) -> impl Iterator<Item = f64> + '_ {
    let (lo, hi) = (kv.domain().min(), kv.domain().max());
    kv.knots()
        .iter()
        .copied()
        .filter(move |&t| t > lo && t < hi)
}

/// A cross curve's placement at its end on a held curve whose strength is not 1: the
/// derivatives `[phi', phi'']` of its placement at that strength and at strength 1
/// (`super::monotone`). The G2 check reads the cross curve on its strength-1 placement (the
/// pin's `Placement::ders_at_one`), so what it accepts does not depend on the strength.
pub(super) type Place = [[f64; 2]; 2];

/// The corrections' data at one crossing (the pin's checks of a cross curve against the face):
/// the cross curve `cross` at its end `v` (`side`) leaves the face tangent, out of it, and for
/// G2 with the face's normal curvature; its `a`, `c` less the natural ones, its `kb`, `kt`, and
/// its weight's first and second derivatives.
fn crossing(
    h: &Held<'_, '_>,
    nat: &Natural<'_>,
    cross: &NurbsCurve<4>,
    place: Option<Place>,
    v: f64,
    side: Approach,
    curve: usize,
    size: f64,
) -> Result<[f64; 6], PatchError> {
    let refuse = |r| PatchError::Refused(r);
    let [g, dg, ddg] = cross.derivs::<3>(v, side).map_err(PatchError::Compatible)?;
    let w = g[3];
    if !(w.is_finite() && w > 0.0) {
        return Err(defect("a cross curve's weight"));
    }
    let xyz = |h: [f64; 4]| Vec3::new(h[0], h[1], h[2]);
    let p = xyz(g) * (1.0 / w);
    let d1 = (xyz(dg) - p * dg[3]) * (1.0 / w);
    let d2 = (xyz(ddg) - d1 * (2.0 * dg[3]) - p * ddg[3]) * (1.0 / w);
    let f = &nat.f;
    let len = d1.length();
    if len.is_nan() || len <= 0.0 || d1.dot(f.n).abs() > scx_num::fmath::sin(TANGENT_TOL) * len {
        return Err(refuse(PatchRefusal::CrossNotTangent { curve }));
    }
    let a = d1.dot(f.b);
    let outward = if h.end == 0 { a } else { -a };
    if outward <= scx_num::fmath::sin(TANGENT_TOL) * len {
        return Err(refuse(PatchRefusal::TurnsBack { curve }));
    }
    let c = d1.dot(f.t);
    let (mut kb, mut kt) = (0.0, 0.0);
    if h.second {
        let along = f.b * a + f.t * c;
        let own = h.face.curve;
        let want = f
            .bend(along)
            .map_err(|NoSide| refuse(PatchRefusal::NoSide { curve: own }))?
            .ok_or_else(|| refuse(PatchRefusal::OffFace { curve: own }))?;
        // On its strength-1 placement: with `D_s` and `D_ss` the cross curve's own derivatives,
        // `d1 = D_s phi'`, `d2 = D_ss phi'^2 + D_s phi''` at either strength.
        let (c1, c2) = match place {
            Some([[s1, s2], [o1, o2]]) => {
                let ds = d1 * (1.0 / s1);
                let dss = (d2 - ds * s2) * (1.0 / (s1 * s1));
                (ds * o1, dss * (o1 * o1) + ds * o2)
            }
            None => (d1, d2),
        };
        let len1 = c1.length();
        let got = c2.dot(f.n) / (len1 * len1);
        let scale = want.abs().max(1.0 / size.max(1e-9));
        let off = (got - want).abs();
        if off.is_nan() || off > CURVATURE_TOL * scale {
            return Err(refuse(PatchRefusal::CrossCurvature { curve }));
        }
        kb = d2.dot(f.b);
        kt = d2.dot(f.t);
    }
    Ok([a - nat.a, c - nat.c, kb, kt, dg[3], ddg[3]])
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod mesh_tests {
    use super::*;

    fn widths(m: &Mesh<'_>) -> Vec<f64> {
        m.spans.iter().map(|s| m.width(*s).unwrap()).collect()
    }

    #[test]
    fn an_unrefined_mesh_has_the_equal_cuts_bit_for_bit() {
        let base = [0.0, 0.3, 1.0];
        let m = Mesh::new(&base, 4).unwrap();
        let got = m.breaks().unwrap();
        let mut want = Vec::new();
        for w in base.windows(2) {
            for i in 0..4 {
                want.push(if i == 0 {
                    w[0]
                } else {
                    w[0] + (w[1] - w[0]) * f64::from(i) / 4.0
                });
            }
        }
        want.push(1.0);
        assert_eq!(got, want);
    }

    #[test]
    fn a_split_keeps_every_break_and_halves_the_span() {
        let base = [0.0, 1.0];
        let mut m = Mesh::new(&base, 8).unwrap();
        let before = m.breaks().unwrap();
        let mut cut = vec![false; 8];
        cut[3] = true;
        m.split(&cut).unwrap();
        let after = m.breaks().unwrap();
        assert_eq!(after.len(), before.len() + 1);
        for b in &before {
            assert!(after.contains(b), "{b} lost");
        }
        assert!(after.contains(&(3.5 / 8.0)));
    }

    #[test]
    fn grading_leaves_neighbours_within_a_factor_two() {
        let base = [0.0, 1.0];
        let mut m = Mesh::new(&base, 8).unwrap();
        // span 3 to level 3: an eighth of its width
        for _ in 0..3 {
            let cut: Vec<bool> = m.spans.iter().map(|s| s.index >> s.level == 3).collect();
            m.split(&cut).unwrap();
        }
        m.grade(&[]).unwrap();
        let w = widths(&m);
        for p in w.windows(2) {
            assert!(p[0] <= 2.0 * p[1] && p[1] <= 2.0 * p[0], "{w:?}");
        }
        // the far spans keep the start width
        assert_eq!(*w.last().unwrap(), 1.0 / 8.0);
    }

    #[test]
    fn grading_crosses_neither_a_corner_nor_the_start_mesh() {
        // 1:9 intervals: the start mesh is not graded between them
        let base = [0.0, 0.1, 1.0];
        let mut m = Mesh::new(&base, 4).unwrap();
        m.grade(&[]).unwrap();
        assert_eq!(m.spans.len(), 8);
        // the span left of the break at 0.5 refined twice; a corner there stops the grading
        let base = [0.0, 1.0];
        let mut m = Mesh::new(&base, 8).unwrap();
        for _ in 0..2 {
            let cut: Vec<bool> = m.spans.iter().map(|s| s.index >> s.level == 3).collect();
            m.split(&cut).unwrap();
        }
        let mut cornered = Mesh {
            base: &base,
            m0: m.m0,
            spans: m.spans.clone(),
        };
        cornered.grade(&[0.5]).unwrap();
        let w = widths(&cornered);
        let at = cornered
            .breaks()
            .unwrap()
            .iter()
            .position(|b| *b == 0.5)
            .unwrap();
        assert_eq!(w[at], 1.0 / 8.0, "{w:?}");
        m.grade(&[]).unwrap();
        let w = widths(&m);
        let at = m.breaks().unwrap().iter().position(|b| *b == 0.5).unwrap();
        assert!(w[at] < 1.0 / 8.0, "{w:?}");
    }

    #[test]
    fn a_field_breaks_where_it_jumps_and_not_where_it_turns_smoothly() {
        let tol = [1e-6, 1e-6];
        let mut jump = |x: f64| -> Result<[[f64; 4]; 2], PatchError> {
            let y = if x < 0.5 { x } else { x + 0.1 };
            Ok([[y, 0.0, 0.0, 0.0], [0.0; 4]])
        };
        let joints = [0.5];
        let b = breaks_at(&mut jump, &joints, tol, 0.5, [0.1, 0.1]).unwrap();
        assert_eq!(b, [true, false]);
        let mut smooth = |x: f64| -> Result<[[f64; 4]; 2], PatchError> {
            Ok([[x * x, 0.0, 0.0, 1.0], [0.0; 4]])
        };
        let b = breaks_at(&mut smooth, &joints, tol, 0.5, [0.1, 0.1]).unwrap();
        assert_eq!(b, [false, false]);
        // a joint at the end has no side there
        let b = breaks_at(&mut jump, &[0.0], tol, 0.0, [0.1, 0.1]).unwrap();
        assert_eq!(b, [false, false]);
        assert!(breaks_at_joint(&mut jump, &joints, tol, 0, 0.25, 0.5).unwrap());
        assert!(!breaks_at_joint(&mut jump, &joints, tol, 0, 0.0, 0.25).unwrap());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_planar::{Region, Segment};

    use super::{AcrossFace, HeldSurface, PatchError, STRENGTH_STEP, Tries};
    use crate::blend::EndOrder;

    /// A flat strip 10 wide whose section runs from y = 0 to 10 with the slopes `10 a` and
    /// `80 b` at its ends, so `a` and `8 b` times the mean one. With `a = 1` the cubic goes one
    /// way as long as `(8 b - 1)^2 <= 3 (8 b - 1)` (Fritsch and Carlson), so up to `b = 0.5`;
    /// with both at one strength only up to `(54 + sqrt(288)) / 146 = 0.486`.
    fn strip(a: f64, b: f64) -> NurbsSurface<3> {
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for x in [0.0, 10.0] {
            for y in [0.0, 10.0 * a / 3.0, 10.0 - 80.0 * b / 3.0, 10.0] {
                points.push([x, y, 0.0]);
            }
        }
        NurbsSurface::new(ku, kv, Net::new(2, 4, points).unwrap(), None).unwrap()
    }

    fn any_body() -> Brep {
        let doc = Document::default();
        let at = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)].map(|(x, y)| Point2::new(x, y));
        let around = vec![
            Segment::line(at[0], at[1]),
            Segment::line(at[1], at[2]),
            Segment::line(at[2], at[0]),
        ];
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let region = Region::new(around, vec![], doc.resolution()).unwrap();
        crate::sheet(&[region], &frame, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A stop set while the strengths are tried goes up as a stop.
    #[test]
    fn a_stop_during_the_tries_is_a_stop() {
        let body = any_body();
        let held = AcrossFace {
            body: &body,
            edges: &[],
            order: EndOrder::G1,
            strength: None,
        };
        for last_try in [1, 4, 9] {
            let (mut budget, stop) = (Budget::new(u64::MAX), Stop::new());
            let mut count = 0;
            let mut build = |across: &[Option<AcrossFace<'_>>; 2],
                             _: &mut Budget|
             -> Result<HeldSurface, PatchError> {
                count += 1;
                if count == last_try {
                    stop.set();
                }
                let [a, b] = across.map(|a| a.map_or(1.0, |a| a.factor()));
                Ok(HeldSurface {
                    surface: strip(a, b),
                    tols: [Some(1e-6); 2],
                    joined: None,
                })
            };
            let mut tries = Tries {
                across: &[Some(held); 2],
                last: 1,
                build: &mut build,
                shown: true,
                zone: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let r = tries.shorten([true; 2]);
            assert!(matches!(r, Err(PatchError::Stopped)), "at {last_try}");
            assert_eq!(count, last_try);
        }
    }

    /// Both ends of the strip are asked to be shortened, but only the last one folds it: with
    /// that one shortened the first keeps its natural tangent, and the last is let out against it.
    #[test]
    fn an_end_whose_natural_tangent_fits_is_let_out_whole() {
        let body = any_body();
        let held = AcrossFace {
            body: &body,
            edges: &[],
            order: EndOrder::G1,
            strength: None,
        };
        let mut build = |across: &[Option<AcrossFace<'_>>; 2],
                         _: &mut Budget|
         -> Result<HeldSurface, PatchError> {
            let [a, b] = across.map(|a| a.map_or(1.0, |a| a.factor()));
            Ok(HeldSurface {
                surface: strip(a, b),
                tols: [Some(1e-6); 2],
                joined: None,
            })
        };
        let (mut budget, stop) = (Budget::new(u64::MAX), Stop::new());
        let mut tries = Tries {
            across: &[Some(held); 2],
            last: 1,
            build: &mut build,
            shown: true,
            zone: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let ([first, last], _) = tries.shorten([true; 2]).unwrap().unwrap();
        assert_eq!(first, None);
        let last = last.unwrap();
        assert!(
            (last - 0.5).abs() < 2.0 * STRENGTH_STEP,
            "{last}, by hand 0.5"
        );
    }

    /// A loft that folds at weak tangents and at strong ones, and not from 0.65 to 0.75: the
    /// strengths between are looked through, at both curves and at one.
    #[test]
    fn a_strength_between_two_that_fold_is_found() {
        let body = any_body();
        let held = AcrossFace {
            body: &body,
            edges: &[],
            order: EndOrder::G1,
            strength: None,
        };
        for ends in [[true; 2], [true, false], [false, true]] {
            let mut build = |across: &[Option<AcrossFace<'_>>; 2],
                             _: &mut Budget|
             -> Result<HeldSurface, PatchError> {
                let [a, b] = across.map(|a| a.map_or(1.0, |a| a.factor()));
                let s = if ends[0] { a } else { b };
                Ok(HeldSurface {
                    surface: strip(1.0, 0.4 + 2.0 * (s - 0.7).abs()),
                    tols: [Some(1e-6); 2],
                    joined: None,
                })
            };
            let (mut budget, stop) = (Budget::new(u64::MAX), Stop::new());
            let mut tries = Tries {
                across: &[Some(held); 2],
                last: 1,
                build: &mut build,
                shown: true,
                zone: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let (s, _) = tries.largest([None; 2], ends, [0.1, 1.0]).unwrap().unwrap();
            assert!(
                (s - 0.75).abs() < 2.0 * STRENGTH_STEP,
                "{ends:?}: {s}, by hand 0.75"
            );
        }
    }
}
