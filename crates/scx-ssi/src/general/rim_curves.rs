// Written for solidcorex. Apache-2.0.
//! The intersection of two NURBS patches one of whose sides lies along the other, or touches
//! it (row PF693): the pin's answer from `find_boundary_start_points_under` and
//! `find_interior_curves`, for a pair the survey refuses.
//!
//! 1. [`rims`] finds the stretches of the sides that lie along the other patch, and the points
//!    where a side meets it.
//! 2. Each such point is a touch, the start of a curve, or a seam's closest approach to the
//!    other surface, which is neither ([`classify`]). The curves are
//!    marched from the starts first (the pin traces from its boundary start points before it
//!    searches the interior), except beside a shared region, where the march has no direction.
//!    A curve that runs into a stretch ends there at a node, and the stretch is split.
//! 3. The search of the rest is the survey's, over the parts of its pairs away from what is
//!    found ([`Candidates::leave_found`](super::Candidates::leave_found)). As in the pin it
//!    does not run after a stretch along which the surfaces coincide, unless a start is left.
//!    A pair the survey leaves undecided is searched as the pin searches its leaf pairs, by
//!    the local solve from its pieces' middles ([`interior`](super::interior)): a point that
//!    converges seeds the march, and a pair where none does is passed over.
//!
//! There is no answer, and the survey's refusal stands, when a side could not be decided, when
//! there is no stretch, touch or start, when a start is on no curve found, when a marched
//! curve runs along a stretch, and when the search of the rest refuses.
//!
//! Patches that share a region beside a stretch ([`region`](super::region)) have it in
//! [`Traced::coincident`], and the stretches round it are no curves.
//!
//! The answer is sampled, and owes `Owed::BoundaryCurve`, or `Owed::InteriorStart` where the
//! search of the rest left pairs undecided and searched them from their middles as the pin
//! does ([`interior`](super::interior), row PF1053 step 2), or `Owed::CoincidentPatches` with a
//! shared region: the stretches are ranges a search
//! gives, a stretch's kind is read at one point, a touch is told from a start by steps, and the
//! strip beside what is found is not searched.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, Surface, point_curve_gap};

use super::loops::{Seed, Side, Site, Survey};
use super::march::{Along, march};
use super::net::{Net, up};
use super::pieces::PiecePair;
use super::region::Region;
use super::rim_point::{Class, classify};
use super::rims::{
    ALL_SIDES, Cut, Kind, RimPoint, Rims, SideSet, Stretch, StretchEnd, are_parallel, normal,
    on_stretch, ordered, rims, rims_on, sides_touch,
};
use super::shared::{line_on, slope};
use super::traced::{
    Branch, Certificate, CurveBound, End, Ends, Node, NodeKind, OnSurface, Rim, SharedRegion,
    Strip, Touch, Traced,
};
use super::{key, settled};
use crate::error::SsiError;

/// Where `s[0]` over `e[0]` meets `s[1]` over `e[1]`, from their sides first (module docs).
/// `None` where this gives no answer. Either order of the operands gives the same bits.
///
/// `kept` is what [`rim_stretch`] read of the same pair, so the sides are not searched twice
/// (row PF3007); `None` reads them here.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn trace(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    kept: Option<Sides>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Traced, Owed)>, SsiError> {
    let tol = coincident(res, acc[0], acc[1]).mm();
    let Sides { images, found } = kept.unwrap_or_else(|| Sides::imaged([a, b], [ae, be]));
    let pair = Pair::of([a, b], &images, [ae, be], acc, res, tol);
    let found = match found {
        Found::Read(found) => found,
        Found::Unread => pair.rims(budget, stop)?,
    };
    let Some(found) = found else {
        return Ok(None);
    };
    match pair.answer(found, budget, stop) {
        Ok((t, owed)) => Ok(Some((widened(t, images.map(|i| i.map(|(_, d)| d))), owed))),
        Err(Cut::Undecided) => Ok(None),
        Err(Cut::End(e)) => Err(e),
    }
}

/// The along reading's answer (`Ok`), or the touch's point where it gives none (`Err`).
pub(super) type Reading = Result<(Traced, Owed), Point3>;

/// What [`rim_stretch`] read of a pair that holds no rim stretch, kept for [`trace`]: the
/// closed forms' images, and the sides where they were searched.
pub(super) struct Sides {
    images: [Option<(Surface, f64)>; 2],
    found: Found,
}

/// Whether the sides were searched ([`rims`]), and what that found (`None`: not both NURBS,
/// or a side undecided).
enum Found {
    Unread,
    Read(Option<Rims>),
}

impl Sides {
    /// The closed forms' images of `s` over `e`, with the sides not searched yet.
    fn imaged([a, b]: [&Surface; 2], [ae, be]: [&Extent2d; 2]) -> Self {
        Self {
            images: [(a, ae), (b, be)].map(|(s, e)| image(s, e)),
            found: Found::Unread,
        }
    }
}

/// Whether `s[0]` over `e[0]` and `s[1]` over `e[1]` hold a rim stretch (row PF3007): a side
/// of one patch that lies along the other within the pair's coincidence and along a side of
/// the other too (two rims within the coincidence), along which the surfaces cross, and at
/// some point of which they touch: their normals parallel by the pin's limit
/// ([`are_parallel`](super::rims::are_parallel)) at a station, or their crossing turned over
/// between two stations ([`Pair::touching`]). The general survey and march trace such a pair
/// as crossing curves through the near-node the touch becomes once the rims stand a little
/// apart (a rod moved across a thread's rim by `1e-13..1e-9`), with bounds of millimetres;
/// the stretch is the curve there, and the pair is answered by the along reading instead,
/// decided before the survey runs. Two walls that cross along a shared rim at a small angle
/// all along it (a coil's wall and its start face extruded, sweeps case 561) touch nowhere,
/// and the survey answers them.
///
/// A certified test comes first ([`sides_touch`]): where no piece of a side of one patch has
/// a box within the coincidence of a piece of a side of the other with normal cones that may
/// hold parallel normals, the pair holds no rim stretch and its sides are not searched.
///
/// `Err` where the pair holds no rim stretch, or where the sides could not all be decided
/// (the general method then answers it, as without this step), with what was read for
/// [`trace`]; `Ok` with the along reading's answer, or with the touch's point where that
/// gives none.
///
/// The touch is read at stations along the stretch, and the stretch is a sampled range
/// ([`rims`]): the route is sampled, and so is the answer (`Owed::BoundaryCurve`).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn rim_stretch(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Reading, Sides>, SsiError> {
    // A closed-form surface is worked as its exact image over its extent, whose sides are
    // the iso curves the pin's surface gives as its boundary curves; the image's rounding is
    // added to what is found on it ([`widened`]).
    let tol = coincident(res, acc[0], acc[1]).mm();
    let mut sides = Sides::imaged([a, b], [ae, be]);
    let pair = Pair::of([a, b], &sides.images, [ae, be], acc, res, tol);
    let Some(on) = sides_touch(pair.s, pair.e, tol, budget, stop)? else {
        return Ok(Err(sides));
    };
    // Only the sides `sides_touch` leaves in may hold a rim stretch with a touch (a side left
    // out is proved in no pair that holds one): they are searched first, and where they hold
    // none the pair holds none; the rest are read by `trace` if it is reached. Where they
    // hold one, every side is read, as the along reading needs.
    // perf: the sides' search runs here, before the survey, on the sides `sides_touch` leaves
    // in, rim stretch or not; a pair that holds one searches those sides again with the rest
    // (row PF3007: run along a shared rim whose normals the cones cannot part, as a G1 or G2
    // join's, such pairs pay the search and then the survey as on main; a G2 round's rim on
    // its face about 2x main in pf1793, the slanted rods about 1.3x).
    let some = pair.rims_on(on, budget, stop)?;
    if some.as_ref().and_then(|f| pair.touching(f)).is_none() {
        if on == ALL_SIDES {
            sides.found = Found::Read(some);
        }
        return Ok(Err(sides));
    }
    let found = if on == ALL_SIDES {
        some
    } else {
        pair.rims(budget, stop)?
    };
    let Some(at) = found.as_ref().and_then(|f| pair.touching(f)) else {
        sides.found = Found::Read(found);
        return Ok(Err(sides));
    };
    let Some(found) = found else {
        return Ok(Ok(Err(at)));
    };
    Ok(Ok(match pair.answer(found, budget, stop) {
        Ok((t, owed)) => Ok((widened(t, sides.images.map(|i| i.map(|(_, d)| d))), owed)),
        Err(Cut::Undecided) => Err(at),
        Err(Cut::End(e)) => return Err(e),
    }))
}

/// A closed-form surface over `e` as its exact NURBS image in the same uv
/// ([`Surface::to_nurbs`]), with a bound of the distance between the image's point and the
/// surface's at every uv of `e` (the largest `delta` of [`Net::of`] over the image's spans);
/// `None` for a NURBS or procedural surface, and where either cannot be had.
fn image(s: &Surface, e: &Extent2d) -> Option<(Surface, f64)> {
    if matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let n = s.to_nurbs(e).ok()?;
    let cuts = |axis: ParamAxis| {
        let mut k: Vec<f64> = n.knots(axis).to_vec();
        k.dedup();
        k
    };
    let (us, vs) = (cuts(ParamAxis::U), cuts(ParamAxis::V));
    let mut delta = 0.0_f64;
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return None;
            };
            let span = Extent2d::from_bounds(u0, v0, u1, v1)?;
            delta = delta.max(Net::of(s, &span)?.delta);
        }
    }
    Some((Surface::Nurbs(Arc::new(n)), delta))
}

/// `t`, found on the closed forms' images, as it holds of the surfaces: each branch's curve bound,
/// and its pcurve's on a closed form, grown by that image's `delta` (in the caller's order).
fn widened(mut t: Traced, delta: [Option<f64>; 2]) -> Traced {
    let far = delta.iter().flatten().fold(0.0_f64, |m, d| m.max(*d));
    if far == 0.0 {
        return t;
    }
    let grow = |l: Length, d: f64| Length::from_mm(up(l.mm() + d));
    for b in &mut t.branches {
        let c = &mut b.certificate;
        c.curve = match c.curve {
            CurveBound::ToIntersection(l) => CurveBound::ToIntersection(grow(l, far)),
            CurveBound::ToSurfaces(l) => CurveBound::ToSurfaces(grow(l, far)),
        };
        c.away = c.away.map(|a| a.map(|l| grow(l, far)));
        // A gap of the image moves a crossing by more than the gap where the surfaces meet
        // at a small angle (row PF2656): no bound of the definitions' crossing is carried.
        c.definitions = None;
        for (on, d) in c.on_surface.iter_mut().zip(delta) {
            if let Some(d) = d {
                *on = OnSurface::Within(match *on {
                    OnSurface::Within(l) => grow(l, d),
                    OnSurface::Exact => Length::from_mm(up(d)),
                });
            }
        }
    }
    t
}

/// `starts` with those on a side of the other patch too after the rest, each part in its
/// order: the pin's `find_boundary_start_points_under` adds its edge crossings last. Such a
/// start is at a corner of where the curve may run, on a side of each patch, so the way into
/// both is read at the corner; a curve that also has a start inside the other patch is
/// marched from there and ends at the corner on the side, as the pin traces it.
pub(super) fn edge_crossings_last(starts: &mut [RimPoint]) {
    starts.sort_by_key(|p| p.on_both);
}

/// The stations along a stretch at which [`Pair::touching`] reads the normals: its ends and
/// this many parts between (a choice of the sampling, as the pin reads a stretch's kind at
/// its fixed fractions).
const TOUCH_AT: u16 = 64;

/// The two patches in the one order they are worked in; `swap` when it is not the caller's.
struct Pair<'s> {
    s: [&'s Surface; 2],
    e: [&'s Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    /// The pair's coincidence: a side within it of the other patch lies on it.
    tol: f64,
    swap: bool,
}

impl<'s> Pair<'s> {
    /// `s[0]` over `e[0]` and `s[1]` over `e[1]`, each as its image where it has one, in the
    /// order they are worked in.
    fn of(
        [a, b]: [&'s Surface; 2],
        images: &'s [Option<(Surface, f64)>; 2],
        [ae, be]: [&'s Extent2d; 2],
        acc: [Accuracy; 2],
        res: Resolution,
        tol: f64,
    ) -> Self {
        let [a, b] =
            [(a, &images[0]), (b, &images[1])].map(|(s, i)| i.as_ref().map_or(s, |(n, _)| n));
        let swap = key(b, be) < key(a, ae);
        let order = usize::from(swap);
        Pair {
            s: ordered(order, [a, b]),
            e: ordered(order, [ae, be]),
            acc: ordered(order, acc),
            res,
            tol,
            swap,
        }
    }
}

impl Pair<'_> {
    /// The sides' search ([`rims`]); `None` where it gives nothing or left a side undecided.
    fn rims(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Rims>, SsiError> {
        Ok(rims(
            self.s,
            self.e,
            self.res,
            Length::from_mm(self.tol),
            budget,
            stop,
        )?
        .filter(|r| r.undecided.is_empty()))
    }

    /// [`Pair::rims`] on the sides `on` only ([`rims_on`]).
    fn rims_on(
        &self,
        on: SideSet,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Rims>, SsiError> {
        Ok(rims_on(
            self.s,
            self.e,
            on,
            self.res,
            Length::from_mm(self.tol),
            budget,
            stop,
        )?
        .filter(|r| r.undecided.is_empty()))
    }

    /// `pair`, given in this order, in the caller's, or the other way about.
    fn turned<T>(&self, pair: [T; 2]) -> [T; 2] {
        ordered(usize::from(self.swap), pair)
    }

    /// Where `found` holds a rim stretch ([`rim_stretch`]): the first station ([`TOUCH_AT`])
    /// of a crossing stretch on a side of the other patch too (its point there, and at the
    /// stretch's middle, on the other extent's boundary: two rims within the coincidence) at
    /// which the surfaces touch: their normals parallel by the pin's limit
    /// ([`are_parallel`]), or their crossing turned over since the station before (the
    /// normals' cross product, which lies along the stretch, reversed: parallel normals
    /// between), as a point of the stretch.
    fn touching(&self, found: &Rims) -> Option<Point3> {
        let [a, b] = self.s;
        let on_rim = |s: &Stretch, t: f64| {
            let other = 1 - s.on.0;
            let (Some(pc), Some(e)) = (s.pcurves.get(other), self.e.get(other)) else {
                return false;
            };
            e.is_point_on_boundary(pc.point(t), EFF_ZERO_SQRT * e.max_dimension())
                .0
        };
        found
            .stretches
            .iter()
            .filter(|s| s.kind == Kind::Crossing && on_rim(s, s.over.mid()))
            .find_map(|s| {
                let [pa, pb] = &s.pcurves;
                let mut before: Option<Vec3> = None;
                (0..=TOUCH_AT).find_map(|i| {
                    let t = s.over.evaluate(f64::from(i) / f64::from(TOUCH_AT));
                    let normals = normal(a, pa.point(t)).zip(normal(b, pb.point(t)));
                    let Some((na, nb)) = normals.filter(|_| on_rim(s, t)) else {
                        before = None;
                        return None;
                    };
                    let cross = na.cross(nb);
                    let over = before.is_some_and(|c| c.dot(cross) < 0.0);
                    before = Some(cross);
                    (are_parallel(na, nb) || over).then(|| s.curve.point(t))
                })
            })
    }

    fn answer(
        &self,
        mut found: Rims,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Traced, Owed), Cut> {
        let tol = self.tol;
        // Every stretch is left out of the search; those round a shared region are no curves.
        let beside = found.stretches.clone();
        let region = Region::of(self.s, self.e, &found.stretches, self.res, budget, stop)?;
        if let Some(r) = &region {
            found.stretches = r.others(found.stretches);
        }
        let (mut touches, mut starts) = (Vec::new(), Vec::new());
        for p in &found.points {
            match classify(self.s, self.e, p, tol, budget, stop)? {
                Class::Touch => touches.push(self.touch(p)),
                Class::Start => starts.push(*p),
                Class::Beside => {}
            }
        }
        edge_crossings_last(&mut starts);
        // The curves are marched from the starts first, as the pin traces from its boundary
        // start points before it searches the interior. Beside a shared region they are left to
        // the search, which keeps away from the region: a march has no direction where the
        // surfaces coincide.
        let lone = region.is_none() && found.stretches.is_empty() && touches.is_empty();
        if lone && starts.is_empty() {
            return Err(Cut::Undecided);
        }
        let (mut out, mut searched) = (Traced::default(), false);
        let ends_search = found.stretches.iter().any(|s| s.kind == Kind::Coincident);
        if region.is_some() || !ends_search || !starts.is_empty() {
            let from = if region.is_none() {
                starts.as_slice()
            } else {
                &[]
            };
            (out, searched) = self.rest(
                &found.stretches,
                &touches,
                from,
                region.as_ref(),
                budget,
                stop,
            )?;
        }
        for b in &out.branches {
            let mid = b.curve_at_middle();
            if on_stretch(mid, &beside, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        for p in &starts {
            if !on_branch(p.point, &out.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        let mut kept = Vec::new();
        for t in out.touches {
            if !on_stretch(t.point, &beside, tol, budget, stop)? {
                kept.push(t);
            }
        }
        for t in touches {
            let again = kept.iter().any(|k| (k.point - t.point).length() <= tol);
            if !again && !on_branch(t.point, &out.branches, tol, budget, stop)? {
                kept.push(t);
            }
        }
        out.touches = kept;
        for s in &found.stretches {
            out.strips.extend(self.strip(s));
            let cuts = self.cuts(s, &out.nodes, budget, stop)?;
            for (piece, ends) in pieces(s, &cuts).ok_or(Cut::Undecided)? {
                out.branches
                    .push(self.branch(&piece, ends).ok_or(Cut::Undecided)?);
            }
        }
        let Some(r) = region else {
            let owed = if searched {
                Owed::InteriorStart
            } else {
                Owed::BoundaryCurve
            };
            return Ok((out, owed));
        };
        let at = r.at.into_iter().map(|uv| self.turned(uv)).collect();
        out.coincident.push(SharedRegion::InBothFaces(at));
        Ok((out, Owed::CoincidentPatches))
    }

    /// The survey's answer over the parts of its pairs away from what is found, after the
    /// curves marched from `starts` (the pin's trace from its boundary start points), which
    /// are found too.
    fn rest(
        &self,
        stretches: &[Stretch],
        touches: &[Touch],
        starts: &[RimPoint],
        region: Option<&Region<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Traced, bool), Cut> {
        let ([a, b], [ae, be]) = (self.s, self.e);
        let tol = self.tol;
        let mut survey =
            Survey::new(a, ae, b, be, self.acc, self.res, budget, stop).map_err(Cut::End)?;
        let traced = self.marched(&survey, stretches, starts, budget, stop)?;
        let lines: Vec<(Curve, Extent1d)> = traced
            .branches
            .iter()
            .filter_map(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                Some((Curve::Nurbs(Arc::clone(&b.curve)), Extent1d::new(lo, hi)?))
            })
            .collect();
        if lines.len() != traced.branches.len() {
            return Err(Cut::Undecided);
        }
        let mut curves: Vec<(CurveBoxes<'_>, Extent1d)> = stretches
            .iter()
            .map(|s| (CurveBoxes::new(&s.curve), s.over))
            .chain(lines.iter().map(|(c, over)| (CurveBoxes::new(c), *over)))
            .collect();
        // The stretch of a curve that last met a pair, by the curve's index: the pairs are cut
        // depth first, so the next pair is most often a part of that one, near the same
        // stretch (row PF1763). It is looked at first; a miss there goes on to every curve
        // whole, in order, as without it. An order of the search, not a second try.
        let mut last: Option<(usize, (f64, f64))> = None;
        let mut met = |pair: &PiecePair, flat: bool, budget: &mut Budget, stop: &Stop| {
            let at = pair.region();
            if touches.iter().any(|t| at.contains_point(t.point, tol)) {
                return Ok(true);
            }
            if let Some((k, (lo, hi))) = last
                && let Some((c, _)) = curves.get_mut(k)
                && let Some(over) = Extent1d::new(lo, hi)
                && runs_near(c, over, &at, tol, budget, stop)?.is_some()
            {
                return Ok(true);
            }
            for (k, (c, over)) in curves.iter_mut().enumerate() {
                if let Some(near) = runs_near(c, *over, &at, tol, budget, stop)? {
                    last = Some((k, near));
                    return Ok(true);
                }
            }
            Ok(region.is_some_and(|r| !flat || r.is_shared(pair)))
        };
        survey
            .candidates_mut()
            .leave_found(&mut met, budget, stop)
            .map_err(Cut::End)?;
        let (mut out, searched) = settled(
            [a, b],
            [ae, be],
            &survey,
            self.swap,
            true,
            &[],
            None,
            None,
            budget,
            stop,
        )
        .map_err(|e| match e {
            SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
            _ => Cut::Undecided,
        })?;
        // A curve the search finds again beside one marched from a start is that curve.
        for b in &out.branches {
            if on_branch(b.curve_at_middle(), &traced.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        // The marched curves' nodes follow the search's.
        let at = out.nodes.len();
        out.branches
            .extend(traced.branches.into_iter().map(|mut b| {
                if let Ends::Open { start, end } = &mut b.ends {
                    for e in [start, end] {
                        if let End::Node(n) = e {
                            *n += at;
                        }
                    }
                }
                b
            }));
        out.nodes.extend(traced.nodes);
        Ok((out, searched))
    }

    /// The curves marched from `starts` over the whole patches, by the survey's coincidence
    /// and resolution, ending on `stretches` where they run into one; nothing without starts.
    fn marched(
        &self,
        survey: &Survey<'_>,
        stretches: &[Stretch],
        starts: &[RimPoint],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, Cut> {
        if starts.is_empty() {
            return Ok(Traced::default());
        }
        let seeds: Vec<Seed> = starts
            .iter()
            .map(|p| {
                let (surface, side) = p.on;
                Seed::found(p.point, p.uv, Site::Edge { surface, side })
            })
            .collect();
        let found = survey.candidates();
        let along: Vec<Along<'_>> = stretches
            .iter()
            .map(|s| Along {
                curve: &s.curve,
                over: s.over,
                pcurves: &s.pcurves,
            })
            .collect();
        let m = march(
            self.s,
            self.e,
            &seeds,
            &[],
            &along,
            &[],
            found.tolerance(),
            found.floor(),
            None,
            None,
            self.swap,
            budget,
            stop,
        )
        .map_err(|e| match e {
            SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
            _ => Cut::Undecided,
        })?;
        Ok(Traced {
            branches: m.branches,
            nodes: m.nodes,
            owed: m.owed,
            ..Traced::default()
        })
    }

    /// A touch: midway between the side's point and the other surface's.
    fn touch(&self, p: &RimPoint) -> Touch {
        let [a, b] = self.s;
        let [ua, ub] = p.uv;
        let (pa, pb) = (a.point(ua), b.point(ub));
        Touch {
            point: pa + (pb - pa) * 0.5,
            uv: self.turned(p.uv),
        }
    }

    /// Where the marched curves end on stretch `s` ([`NodeKind::Stretch`]): each node's
    /// index with the stretch's parameter there, in order.
    fn cuts(
        &self,
        s: &Stretch,
        nodes: &[Node],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(usize, f64)>, Cut> {
        let tol = self.res.zone().mm();
        let mut cuts = Vec::new();
        for (n, node) in nodes.iter().enumerate() {
            if node.kind != NodeKind::Stretch {
                continue;
            }
            let f = s
                .curve
                .invert_within(node.point, Some(&s.over), budget, stop)?
                .into_foot();
            // The march's own test (`NEAR`, four coincidences), with the node's parameters
            // on the stretch's.
            let near = 4.0 * tol;
            let uv = self.turned(node.uv);
            let own = s
                .pcurves
                .iter()
                .zip(uv)
                .zip(self.s)
                .all(|((pc, uv), surface)| {
                    (surface.point(pc.point(f.at)) - surface.point(uv)).length() <= near
                });
            if f.distance <= near && own && s.over.contains_value(f.at, 0.0) {
                cuts.push((n, f.at));
            }
        }
        cuts.sort_by(|a, b| a.1.total_cmp(&b.1));
        Ok(cuts)
    }

    /// A stretch as a curve of the answer, with `cut` in place of its own ends where set.
    fn branch(&self, s: &Stretch, cut: [Option<usize>; 2]) -> Option<Branch> {
        let Curve::Nurbs(curve) = &s.curve else {
            return None;
        };
        let mut curve = curve.as_ref().clone();
        let [a, b] = self.s;
        let [pa, pb] = &s.pcurves;
        let mut reach = s.reach;
        let mut drawn = Vec::with_capacity(2);
        let sides = self.s.into_iter().zip(self.e).zip(&s.pcurves);
        for (((s, e), pc), reach) in sides.zip(&mut reach) {
            drawn.push(match pc {
                Curve2::Nurbs(c) => c.as_ref().clone(),
                Curve2::Line(l) => {
                    let Surface::Nurbs(n) = s else {
                        return None;
                    };
                    let size = n
                        .points()
                        .points()
                        .iter()
                        .flatten()
                        .fold(0.0_f64, |m, c| m.max(c.abs()));
                    let round = gamma(64) * (size + slope(n, e)? * e.max_dimension());
                    *reach = Length::from_mm(up(reach.mm() + up(round)));
                    line_on(curve.knot_vector(), |t| l.point(t))?
                }
                _ => return None,
            });
        }
        let ends = [0, 1].map(|i| {
            let own = s.ends.get(i).map(|e| End::Rim(self.rim(s, e)));
            cut.get(i).copied().flatten().map(End::Node).or(own)
        });
        let [Some(e0), Some(e1)] = ends else {
            return None;
        };
        let mut ends = [e0, e1];
        let cross = s.kind == Kind::Crossing;
        if cross {
            // Along `n_a x n_b` in the caller's order.
            let t = s.over.mid();
            let (na, nb) = (normal(a, pa.point(t))?, normal(b, pb.point(t))?);
            let step = 1.0e-3 * s.over.length();
            let tangent = s.curve.point(t + step) - s.curve.point(t - step);
            if (tangent.dot(na.cross(nb)) < 0.0) != self.swap {
                curve = curve.reversed();
                drawn = drawn.iter().map(NurbsCurve::reversed).collect();
                ends.reverse();
            }
        }
        let drawn: [NurbsCurve<2>; 2] = drawn.try_into().ok()?;
        let [start, end] = ends;
        let far = reach[0].max(reach[1]);
        Some(Branch {
            curve: Arc::new(curve),
            pcurves: self.turned(drawn.map(|c| Curve2::Nurbs(Arc::new(c)))),
            ends: Ends::Open { start, end },
            certificate: Certificate {
                curve: if cross {
                    CurveBound::ToIntersection(far)
                } else {
                    CurveBound::ToSurfaces(far)
                },
                on_surface: self.turned(reach.map(OnSurface::Within)),
                away: None,
                definitions: None,
            },
        })
    }

    /// The sliver a crossing stretch stands in for ([`Strip`], row PF3006), where its walls
    /// stand apart at the side at some station ([`TOUCH_AT`]) by more than the rounding of the
    /// distance's own computation (no other cutoff); `None` where they meet on the side at
    /// every station, and for a stretch along which they do not cross.
    ///
    /// The surfaces cross beside the side, not on it: the side's distance `d` from the other
    /// surface, over the rate at which the walls close as one goes across the side into its
    /// own patch (the other surface's normal along the patch's derivative across the side), is
    /// how far into the patch they cross, at most the patch's own width there. The bound is
    /// the side's length (by chords between the stations) times the widest station's width.
    /// Read at stations and to first order: sampled, `Owed::RimStripWidth`.
    fn strip(&self, s: &Stretch) -> Option<Strip> {
        if s.kind != Kind::Crossing {
            return None;
        }
        let (own, side) = s.on;
        let other = 1 - own;
        let (Some(so), Some(sx), Some(e), Some(po), Some(px)) = (
            self.s.get(own),
            self.s.get(other),
            self.e.get(own),
            s.pcurves.get(own),
            s.pcurves.get(other),
        ) else {
            return None;
        };
        // Across the side: the held parameter's derivative, and the patch's span of it.
        let (across, span) = match side {
            Side::ULow | Side::UHigh => ((1, 0), e.x_interval().length()),
            Side::VLow | Side::VHigh => ((0, 1), e.y_interval().length()),
        };
        let (mut width, mut apart, mut length) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut before: Option<Point3> = None;
        for i in 0..=TOUCH_AT {
            let t = s.over.evaluate(f64::from(i) / f64::from(TOUCH_AT));
            let p = s.curve.point(t);
            if let Some(q) = before {
                length += (p - q).length();
            }
            before = Some(p);
            let (uo, ux) = (po.point(t), px.point(t));
            let Some(n) = normal(sx, ux) else {
                continue;
            };
            // A distance within the rounding of its own computation is no distance: there the
            // ratio below is rounding over rounding (at a touch, where the walls close at no
            // rate, it reads the whole patch).
            let q = sx.point(ux);
            let d = (p - q).dot(n).abs();
            let rounding = gamma(8) * (p.to_vec().length() + q.to_vec().length());
            if d <= rounding {
                continue;
            }
            apart = apart.max(d);
            let Some(dir) = so
                .jet::<1>(uo, [Approach::Above; 2])
                .get(across.0, across.1)
            else {
                continue;
            };
            let reach = dir.length() * span;
            let rate = dir.dot(n).abs() / dir.length();
            let w = if rate > 0.0 {
                (d / rate).min(reach)
            } else {
                reach
            };
            width = width.max(if w.is_nan() { reach } else { w });
        }
        if apart <= 0.0 || width.is_nan() || width <= 0.0 {
            return None;
        }
        let mid = s.over.mid();
        let [pa, pb] = &s.pcurves;
        Some(Strip {
            area: length * width,
            uv: self.turned([pa.point(mid), pb.point(mid)]),
        })
    }

    /// Whose extent a stretch's end leaves, in the caller's order: that of the patch whose
    /// side it is, and the other's where the end is on its boundary too.
    fn rim(&self, s: &Stretch, end: &StretchEnd) -> Rim {
        let on = self.e.iter().zip(end.uv).all(|(e, uv)| {
            e.is_point_on_boundary(uv, EFF_ZERO_SQRT * e.max_dimension())
                .0
        });
        if on {
            Rim::Both
        } else if (s.on.0 == 0) != self.swap {
            Rim::A
        } else {
            Rim::B
        }
    }
}

/// Stretch `s` cut at `cuts` (node, parameter; in order): each piece with the nodes it ends
/// at. `None` where a piece's curve cannot be cut.
fn pieces(s: &Stretch, cuts: &[(usize, f64)]) -> Option<Vec<(Stretch, [Option<usize>; 2])>> {
    let mut out = Vec::with_capacity(cuts.len() + 1);
    let mut from: (f64, Option<usize>) = (s.over.min(), None);
    let stops = cuts
        .iter()
        .map(|&(n, t)| (t, Some(n)))
        .chain([(s.over.max(), None)]);
    let [pa, pb] = &s.pcurves;
    let end = |t: f64| StretchEnd {
        point: s.curve.point(t),
        uv: [pa.point(t), pb.point(t)],
        corner: false,
    };
    for (to, node) in stops {
        if let Some(over) = Extent1d::new(from.0, to).filter(|o| o.length() > 0.0) {
            let mut piece = s.clone();
            piece.over = over;
            if let Curve::Nurbs(c) = &s.curve {
                piece.curve = Curve::Nurbs(Arc::new(c.trimmed(over).ok()?));
            }
            let [e0, e1] = &mut piece.ends;
            if from.1.is_some() {
                *e0 = end(over.min());
            }
            if node.is_some() {
                *e1 = end(over.max());
            }
            out.push((piece, [from.1, node]));
        }
        from = (to, node);
    }
    Some(out)
}

impl Branch {
    /// The 3D curve's point at the middle of its parameter.
    fn curve_at_middle(&self) -> Point3 {
        let (lo, hi) = self.curve.knot_vector().ends();
        Curve::Nurbs(Arc::clone(&self.curve)).point(0.5 * (lo + hi))
    }
}

/// Whether `p`, within `tol` of the intersection, is on one of `branches`: no farther than
/// `tol` and the branch's own bound together.
pub(super) fn on_branch(
    p: Point3,
    branches: &[Branch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    for b in branches {
        let allowance = tol + b.certificate.curve.to_surfaces().mm();
        let (lo, hi) = b.curve.knot_vector().ends();
        let over = Extent1d::new(lo, hi).ok_or(Cut::Undecided)?;
        let aim = Aim::Decide {
            allowance,
            width: 1e-3 * tol,
        };
        let curve = Curve::Nurbs(Arc::clone(&b.curve));
        let gap = point_curve_gap(p, &curve, &over, aim, budget, stop)?;
        if gap.exceeds(allowance) == Some(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A curve's boxes over the ranges [`runs_near`] halves it into, each worked out once and
/// kept (row PF3239): the search of the rest asks every curve against hundreds of pairs, and
/// each time halved the same ranges again (`rod_into_thread`: 11140 boxes asked, 300 distinct).
/// A box is a function of the curve and the range's bits alone, so the one kept is the one
/// made again, bit for bit, and what is decided with it is unchanged.
pub(super) struct CurveBoxes<'c> {
    curve: &'c Curve,
    kept: BTreeMap<(u64, u64), Option<Extent3d>>,
}

impl<'c> CurveBoxes<'c> {
    /// No box of `curve` kept yet.
    pub(super) const fn new(curve: &'c Curve) -> Self {
        Self {
            curve,
            kept: BTreeMap::new(),
        }
    }

    /// The box of the curve over `[a, b]` (`None` where its enclosure is not finite).
    fn over(&mut self, a: f64, b: f64) -> Option<Extent3d> {
        let curve = self.curve;
        *self
            .kept
            .entry((a.to_bits(), b.to_bits()))
            .or_insert_with(|| {
                let p = curve.enclose_over(a, b);
                Extent3d::hull([
                    Point3::new(p.x.lo, p.y.lo, p.z.lo),
                    Point3::new(p.x.hi, p.y.hi, p.z.hi),
                ])
            })
    }
}

/// Whether `curve` over `over` comes within `tol` of `region`, by its boxes, halved until one
/// near it is no larger than the region.
///
/// Charges one unit per box (row PF1544: a curve lying along a surface it touches keeps
/// many boxes near a long region, and the halving ran for minutes unbudgeted).
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn runs_through(
    curve: &Curve,
    over: Extent1d,
    region: &Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let mut boxes = CurveBoxes::new(curve);
    Ok(runs_near(&mut boxes, over, region, tol, budget, stop)?.is_some())
}

/// [`runs_through`], with the ends of the stretch of `over` whose box came within `tol` of
/// `region` (`None`: the curve does not), and the curve's boxes kept in `boxes` for the next
/// region.
///
/// # Errors
///
/// As [`runs_through`].
pub(super) fn runs_near(
    boxes: &mut CurveBoxes<'_>,
    over: Extent1d,
    region: &Extent3d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, SsiError> {
    let size = region.max_length().max(tol);
    let mut stack = vec![(over.min(), over.max())];
    while let Some((a, b)) = stack.pop() {
        budget.charge(1)?;
        stop.check()?;
        let Some(bbox) = boxes.over(a, b) else {
            return Ok(Some((a, b)));
        };
        if bbox.are_disjoint(region, tol) {
            continue;
        }
        let m = 0.5 * (a + b);
        if bbox.max_length() <= size || !(a < m && m < b) {
            return Ok(Some((a, b)));
        }
        stack.extend([(m, b), (a, m)]);
    }
    Ok(None)
}
