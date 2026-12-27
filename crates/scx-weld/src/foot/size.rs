// Written for solidcorex. Apache-2.0.
//! The size a refused bead names along a curved joint (the pin's `leg_fit`, `toes_held`'s
//! fit, `decided` and `reach_below`, #15129 and #23874).
//!
//! A toe missing at a leg ([`BeadRefusal::NoToe`]) names a leg on that side at which its feet
//! are found at the stations the size is searched at and proved over every segment the build
//! proves ([`Joint::leg_fit`]). A toe off its face ([`BeadRefusal::ToeOffFace`]) names the
//! largest leg on that side whose toes stay on the face at the check stations
//! ([`Joint::room`]). A foot whose solve did not settle is "no toe" where the face's section
//! in some station's plane is proved to stay nearer the root than the leg
//! ([`Joint::decided`], [`Joint::reach_below`]); otherwise it stays a foot that did not
//! converge, with no size. Each search reads only the joint, its spans and the legs: a retry
//! at the size named is not refused for that side's toes.

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::proof::{LegLaw, Rims, Strip, Toe, point_over, strip_margin};
use super::{CLOSED_SEGMENTS, Joint, Miss, Plan, law_at};
use crate::error::BeadError;

/// The halvings of a leg's search before it stops (the pin's `FIT_STEPS`).
const FIT_STEPS: usize = 64;
/// A leg's search stops once its bracket is this share of its upper end, and of 1 for legs
/// below it (the pin's `LEG_FIT_BRACKET`).
const LEG_FIT_BRACKET: f64 = 1e-7;
/// The halvings of the search for a leg whose feet are proved (the pin's
/// `PROVED_LEG_STEPS`).
const PROVED_LEG_STEPS: usize = 16;
/// The proved leg's search stops once its bracket is this share of its upper end (the pin's
/// `PROVED_LEG_BRACKET`).
const PROVED_LEG_BRACKET: f64 = 1e-3;
/// The most cells [`Joint::reach_below`] encloses before it gives up (the pin's
/// `REACH_CELLS`: a refusal's cost, not a bound of the method).
const REACH_CELLS: usize = 1 << 16;
/// The smallest cell [`Joint::reach_below`] cuts to, as a share of the face's uv box in each
/// direction (the pin's `REACH_SMALLEST`).
const REACH_SMALLEST: f64 = 1e-6;

impl<'a> Joint<'a> {
    /// The joint with the leg on support `i` set to `z`.
    pub(super) fn with_leg(&self, i: usize, z: f64) -> Joint<'a> {
        let mut j = self.clone();
        if let Some(s) = j.supports.get_mut(i) {
            s.leg = z;
        }
        j
    }

    /// The segments the build proves the feet over, in order: each span one, the whole of a
    /// closed joint four (the pin's `segments_of`). A size's search proves the feet at the
    /// whole legs over each, not under a shaped end's leg law over its zone, as the pin's.
    pub(super) fn segments(&self) -> Vec<[f64; 2]> {
        let mut segments = Vec::new();
        for &span in &self.within {
            let [lo, hi] = span;
            let pieces = if self.is_ring(span) {
                CLOSED_SEGMENTS
            } else {
                1
            };
            let at = |k: usize| lo + (hi - lo) * k as f64 / pieces as f64;
            segments.extend((0..pieces).map(|k| [at(k), at(k + 1)]));
        }
        segments
    }

    /// A leg on support `i`, up to the joint's own there, at which that side's feet are proved
    /// over every one of [`Joint::segments`] (the pin's `leg_fit`). First the largest leg that
    /// finds its toes at the stations the size is searched at (the check stations of the
    /// segments, each segment's proof stations and `at`, where a toe was missed): the leg
    /// asked where it does, else halved down from it until the bracket is
    /// [`LEG_FIT_BRACKET`]` (1 + hi)` wide ([`FIT_STEPS`]). That leg where the side is proved
    /// at it; else halved down on proved, at most [`PROVED_LEG_STEPS`] times and to a bracket
    /// of [`PROVED_LEG_BRACKET`] of its upper end (whether a side is proved need not grow
    /// with the leg, so the leg named is a proved one, not always the largest). `None` where
    /// no leg finds its toes or none tried is proved: no size is named. The other side is not
    /// read: a size is its own side's.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn leg_fit(
        &self,
        i: usize,
        at: Option<f64>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<f64>, BeadError> {
        let Some(z) = self.legs().get(i).copied() else {
            return Ok(None);
        };
        let segments = self.segments();
        let mut ts = self.check_stations(&segments);
        for &[a, b] in &segments {
            ts.extend(self.proof_stations(a, b));
        }
        ts.extend(at);
        ts.sort_by(f64::total_cmp);
        ts.dedup();
        let found = |leg: f64, budget: &mut Budget| -> Result<bool, BeadError> {
            let mut near: Option<Toe> = None;
            for &t in &ts {
                cx.stop.check()?;
                match self.side_toe(i, t, leg, near.as_ref(), budget, cx)? {
                    Ok(s) => near = Some(s),
                    Err(_) => return Ok(false),
                }
            }
            Ok(true)
        };
        let top = if found(z, budget)? {
            z
        } else {
            let (mut lo, mut hi) = (0.0_f64, z);
            for _ in 0..FIT_STEPS {
                if hi - lo <= LEG_FIT_BRACKET * (1.0 + hi) {
                    break;
                }
                let mid = 0.5 * (lo + hi);
                if found(mid, budget)? {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            lo
        };
        if top <= 0.0 {
            return Ok(None);
        }
        let proved = |leg: f64, budget: &mut Budget| -> Result<bool, BeadError> {
            let trial = self.with_leg(i, leg);
            for &[a, b] in &segments {
                let law = LegLaw::whole(trial.legs());
                let Ok(work) = trial.side_pieces(i, law, a, b, budget, cx)? else {
                    return Ok(false);
                };
                if trial.prove_work(i, law, work, budget, cx)?.is_err() {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        if proved(top, budget)? {
            return Ok(Some(top));
        }
        let (mut lo, mut hi) = (0.0_f64, top);
        for _ in 0..PROVED_LEG_STEPS {
            if hi - lo <= PROVED_LEG_BRACKET * hi {
                break;
            }
            let mid = 0.5 * (lo + hi);
            if proved(mid, budget)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok((lo > 0.0).then_some(lo))
    }

    /// The largest leg on support `i` whose toes stay on its face at the check stations of
    /// `plan`, each leg tried under the shaped ends' leg laws it gives (a station where a
    /// zone's leg is at or below the resolution's zone is passed over: its toe is at the
    /// root), halved down from the joint's leg until the bracket is [`LEG_FIT_BRACKET`]`
    /// (1 + hi)` wide; less the face's accuracy, past which a toe still holds; 0 where that
    /// is not above the resolution's zone, as no leg builds then (the pin's `toes_held`
    /// fit). Of the leg found, not the leg asked: a face far shorter than the leg asked
    /// still gets its fit.
    ///
    /// On a joint between faces each leg's strip is proved too, over the spans
    /// ([`Joint::strip_off_face`], the pin's `toes_on_bodies`): a leg whose strip's proof does
    /// not finish is not taken as holding, and the halving goes on below it, stopping once
    /// the bracket is within the strip's margin ([`strip_margin`]) while that leg is its top.
    ///
    /// # Errors
    ///
    /// Budget and stop; [`BeadUnsupported::StripNotProved`](crate::BeadUnsupported) where
    /// no leg is proved to hold and one was left unproved.
    pub(super) fn room(
        &self,
        i: usize,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<f64, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(0.0);
        };
        self.room_from(i, sup.leg, plan, budget, cx)
    }

    /// [`Joint::room`] searched down from the leg `z` on support `i`, not its own: from the
    /// leg a station's feet are found at, where no toe is found at the joint's (the pin's
    /// `toes_held`, its search from the `no_toe` fit, #25512).
    ///
    /// # Errors
    ///
    /// Those of [`Joint::room`].
    pub(super) fn room_from(
        &self,
        i: usize,
        z: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<f64, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(0.0);
        };
        let zone = cx.doc.resolution().zone().mm();
        let ts = self.check_stations(&plan.within);
        // whether the toes hold at `leg`; `Err(at)` where the strip's proof did not finish at
        // it (at `at`)
        let holds = |leg: f64, budget: &mut Budget| -> Result<Result<bool, Point3>, BeadError> {
            let tried = self.with_leg(i, leg);
            let laws = tried.toe_laws(plan, budget, cx)?;
            let mut near: Option<Toe> = None;
            for &t in &ts {
                cx.stop.check()?;
                let share = law_at(&laws, t).map_or(1.0, |r| r.share(t));
                if share < 1.0 && tried.legs().iter().any(|&l| l * share <= zone) {
                    continue;
                }
                let Ok(toe) = tried.side_toe(i, t, leg * share, near.as_ref(), budget, cx)? else {
                    return Ok(Ok(false));
                };
                if !tried.excused(toe.foot, tried.legs())
                    && Self::toe_off_any(sup, toe.uv, toe.foot, budget, cx)?
                {
                    return Ok(Ok(false));
                }
                near = Some(toe);
            }
            if self.edge.is_some() {
                return Ok(Ok(true));
            }
            Ok(
                match tried.strip_off_face(i, &plan.within, Rims::NotHoles, budget, cx)? {
                    Strip::Held => Ok(true),
                    Strip::Off(_) => Ok(false),
                    Strip::Unproved(at) => Err(at),
                },
            )
        };
        let (mut lo, mut hi) = (0.0_f64, z);
        // where the strip's proof did not finish at a leg tried, that leg is not shown to
        // hold and the halving goes on below it; while such a leg is the bracket's top it stops
        // once the bracket is within the strip's margin, as each spends the whole proof
        let mut unproved: Option<Point3> = None;
        let mut open_top = false;
        for _ in 0..FIT_STEPS {
            if hi - lo <= LEG_FIT_BRACKET * (1.0 + hi) {
                break;
            }
            if open_top && hi - lo <= strip_margin(hi) {
                break;
            }
            let mid = 0.5 * (lo + hi);
            match holds(mid, budget)? {
                Ok(true) => lo = mid,
                Ok(false) => {
                    hi = mid;
                    open_top = false;
                }
                Err(at) => {
                    unproved = Some(at);
                    open_top = true;
                    hi = mid;
                }
            }
        }
        // no leg proved to hold, and one left unproved: the strip is refused as not proved
        if let Some(at) = unproved.filter(|_| lo <= 0.0) {
            return Err(self.strip_not_proved(i, at));
        }
        let slack = sup
            .body
            .face(sup.face)
            .and_then(scx_brep::Face::accuracy)
            .map_or(0.0, |a| a.length().mm());
        let lo = (lo - slack).max(0.0);
        Ok(if lo > zone { lo } else { 0.0 })
    }

    /// `miss` of support `i` at `t` with "no toe at the leg" decided from the face's section
    /// where the foot's solve did not settle (#23874): such a miss is "no toe" where some
    /// station (`t` first, then each of [`Joint::segments`]' proof stations) has every point
    /// of that side's face in its plane nearer the root than the leg the law `law` gives
    /// there ([`Joint::reach_below`]; in a shaped end's zone the leg falls to the tip, so a
    /// face short of the weld's leg may still reach the station's; a station with no
    /// positive leg decides nothing: the pin's `decided` under its leg law, #26844):
    /// the section leaves the root at distance 0 and is continuous, so it meets the leg's
    /// circle only where it reaches it. The miss is then "no toe" at that station. A "no
    /// toe" the solve itself ended on, and any other miss, is left as it is (the pin's
    /// `decided`).
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn decided(
        &self,
        t: f64,
        i: usize,
        law: LegLaw,
        miss: Miss,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(f64, Miss), BeadError> {
        if !matches!(miss, Miss::NotConverged { .. }) {
            return Ok((t, miss));
        }
        let mut stations = vec![t];
        for [a, b] in self.segments() {
            stations.extend(self.proof_stations(a, b));
        }
        for at in stations {
            let z = law.leg(i, at);
            if z > 0.0 && self.reach_below(i, at, z, budget, cx)? {
                return Ok((at, Miss::NoToe));
            }
        }
        Ok((t, miss))
    }

    /// Whether every point of support `i`'s face in the station plane at `t` (through the
    /// root, square to the joint) lies nearer the root than `z`, proved: the surface over the
    /// face's uv box, cut into cells, each cell's points enclosed and clipped to the face's
    /// box (every point of the face lies in it); a cell is set aside where its points miss
    /// the plane or all lie nearer than `z`, and cut in two across its wider side (as a share
    /// of the box) otherwise, down to [`REACH_SMALLEST`] of the box and at most
    /// [`REACH_CELLS`] cells. `false` where a cell reaches `z` at that size, the cells run
    /// out, or the face has no bounded uv box or box: "no toe" is then not proved here,
    /// which is never a claim that a toe exists (the pin's `reach_below`, over the face's uv
    /// box where the pin reads its support's NURBS domain).
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn reach_below(
        &self,
        i: usize,
        t: f64,
        z: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(false);
        };
        let Some(face) = sup.body.face(sup.face) else {
            return Ok(false);
        };
        let (Some(uv), Some(face_box)) = (face.uv_box(), face.bounding_box()) else {
            return Ok(false);
        };
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(false);
        };
        let (lo, hi) = (uv.min(), uv.max());
        let (wu, wv) = (hi.x - lo.x, hi.y - lo.y);
        if !(wu.is_finite() && wv.is_finite() && wu > 0.0 && wv > 0.0) {
            return Ok(false);
        }
        let (bmin, bmax) = (face_box.min(), face_box.max());
        let clip = |c: Ivl, a: f64, b: f64| -> Option<Ivl> {
            let (l, h) = (c.lo.max(a), c.hi.min(b));
            (l <= h).then(|| Ivl::new(l, h))
        };
        let mut cells = vec![[Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)]];
        let mut left = REACH_CELLS;
        while let Some([u, v]) = cells.pop() {
            let Some(l) = left.checked_sub(1) else {
                return Ok(false);
            };
            left = l;
            cx.stop.check()?;
            budget.charge(1)?;
            // `None`: a cell not enclosed, cut further
            if let Some(p) = point_over(sup.surface, u, v) {
                let (Some(x), Some(y), Some(w)) = (
                    clip(p.x, bmin.x, bmax.x),
                    clip(p.y, bmin.y, bmax.y),
                    clip(p.z, bmin.z, bmax.z),
                ) else {
                    continue;
                };
                let s = (x - Ivl::from(root.x)) * Ivl::from(tangent.x)
                    + (y - Ivl::from(root.y)) * Ivl::from(tangent.y)
                    + (w - Ivl::from(root.z)) * Ivl::from(tangent.z);
                if s.lo > 0.0 || s.hi < 0.0 {
                    continue;
                }
                if farthest(Vec3::new(x, y, w), root) < z {
                    continue;
                }
            }
            let (du, dv) = ((u.hi - u.lo) / wu, (v.hi - v.lo) / wv);
            if du.max(dv) <= REACH_SMALLEST {
                return Ok(false);
            }
            if du >= dv {
                let m = 0.5 * (u.lo + u.hi);
                cells.push([Ivl::new(u.lo, m), v]);
                cells.push([Ivl::new(m, u.hi), v]);
            } else {
                let m = 0.5 * (v.lo + v.hi);
                cells.push([u, Ivl::new(v.lo, m)]);
                cells.push([u, Ivl::new(m, v.hi)]);
            }
        }
        Ok(true)
    }

    /// The refusal of a toe missing at `t` on side `i`, with the leg that builds where the
    /// legs are the joint's own (a zone's shrunk legs name no size).
    pub(super) fn leg_size(
        &self,
        t: f64,
        i: usize,
        legs: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Length>, BeadError> {
        if legs != self.legs() {
            return Ok(None);
        }
        Ok(self.leg_fit(i, Some(t), budget, cx)?.map(Length::from_mm))
    }
}

/// The largest distance of a point of the enclosure `v` from `p`, rounded up (the pin's
/// `ivl_off`).
fn farthest(v: Vec3<Ivl>, p: Point3) -> f64 {
    [(v.x, p.x), (v.y, p.y), (v.z, p.z)]
        .iter()
        .map(|(c, x)| (c.hi - x).abs().max((x - c.lo).abs()))
        .map(|d| d * d)
        .sum::<f64>()
        .sqrt()
        * (1.0 + 4.0 * f64::EPSILON)
}
