// Written for solidcorex. Apache-2.0.
// Ports the pin's `stretches_on` (`solidcore-blend/src/blend/weld_bead.rs`, #27265).
//! The stretches of an edge that lie on another part's face: where a web longer than the
//! plate it stands on meets the plate, and where it stands across an opening
//! ([`crate::joints_found_between`]).
//!
//! The edge is cut where it meets the face's boundary, its holes and the faces it runs on
//! onto past a split included ([`cuts_on`]): a line in a planar face's plane in closed form
//! ([`crate::room`]), any other edge by the meetings of the two curves
//! ([`Curve::meetings`]). Between two cuts the edge comes near no boundary, so a piece that
//! stays on the face's surface lies on the face as a whole or off it as a whole, however
//! short it is, and is read once ([`Cuts::sides`]): at its own middle against the face's
//! loops, and where it runs along a trim by the side of the trim the face lies on. Nothing
//! looks for an opening at stations or a step beside the edge. Two curves that cross at a
//! small angle, and again a little further on, come back from [`Curve::meetings`] as one
//! point: the trim's offset from the edge is then followed through the whole stretch they
//! stay near each other over ([`Pass`]), and each crossing in it is a cut.
//!
//! The seam of a closed edge, where its parameter starts anew, is a cut only where something
//! crosses or touches the edge there. Anywhere else the edge goes on over it, and the piece
//! between the cuts on either side is one ([`Cuts::pieces`]).
//!
//! A strip of the face, or of an opening, between the edge and a trim counts by its greatest
//! width between two cuts: one that stays thinner than the zone is none, and the edge lies on
//! the trim; one that is as wide as the zone anywhere there is a strip over all of the piece,
//! its thin end included, as the tip of a wedge is part of the wedge. An edge that leaves the
//! face's surface itself, as the wall of an opening that widens leaves the web's side, lies on
//! it as far as it stays within the zone.
//!
//! A piece that is no joint may still lie on the face over a part of it where the edge
//! leaves the surface itself; that is looked for only where the edge is not proved to lie in
//! the face's plane or off it, as the pin reads every edge: at 65 evenly spaced stations, an
//! end placed by 48 halvings and pulled back by the margin.
//!
//! The stretches are owed [`Owed::JointStretchSampled`] unless the edge is proved to lie in
//! the face's plane and its meetings with the boundary are proved to be all of them.

use scx_bodyq::face_contains;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{BeadDefect, BeadError, BeadUnsupported};
use crate::foot::{dropped, normal_at};
use crate::onward::of_bodyq;
use crate::room::{Crossings, Strip, crossings, pay};

/// Stations a piece is read at on the sampled route (the pin's `STRETCH_STATIONS`, 64
/// steps).
const STRETCH_STATIONS: u32 = 64;

/// Halvings that place a sampled stretch's end between a station on the face and one off
/// it (the pin's `STRETCH_HALVINGS`): the end to `2^-48` of a station's step.
const STRETCH_HALVINGS: u32 = 48;

/// A stretch of an edge on another face: its parameter interval, and whether its start and
/// its end are where that face ends (not the edge's own ends).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stretch {
    pub interval: Extent1d,
    pub ends: [bool; 2],
}

/// The stretches [`stretches_on`] found, in order along the edge, the margin a stretch's
/// end may lie inside the face by, whether the edge is closed (its stretches then follow one
/// another round it), and the proof owed where they are not proved.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Stretches {
    pub runs: Vec<Stretch>,
    pub margin: f64,
    pub ring: bool,
    pub owed: Option<Owed>,
}

/// Two cuts nearer than this share of the zone are one: an opening exactly the zone wide is
/// one, whatever its ends' rounding (at a coordinate of 1e4, 2e-12 of the 1e-5).
pub(crate) const ONE_CUT: f64 = 1.0 - 1e-6;

/// Steps in which the offset of a trim passing an edge is read ([`Pass::crossings`]).
const PASS_STATIONS: u32 = 16;

/// Halvings that place a crossing or a turn between two of those reads, at most.
const PASS_HALVINGS: u32 = 60;

/// The sine between an edge and a trim from which on their crossing is a plain one
/// ([`Pass::plain`]): to cross again within a few zones either would have to turn round in a
/// thousandth of a millimetre.
const PLAIN: f64 = 0.1;

/// Steps that place a plain crossing, at most.
const PLAIN_STEPS: u32 = 8;

/// How an edge lies to a face's surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lie {
    /// In the face's plane, within the zone all along: proved.
    In,
    /// No stretch of it lies in the face's plane: proved.
    Off,
    /// Not decided here.
    Open,
}

/// How far inside a face a stretch's end may lie: twice the resolution's zone (the pin's
/// twice the zone tolerance).
pub(crate) fn margin(body: &Brep) -> f64 {
    2.0 * body.resolution().zone().mm()
}

/// Whether `curve` over `[a, b]` is a piece shorter than `limit`, read at its ends and its
/// middle (a closed curve's two ends are one point, its middle is not).
pub(crate) fn shorter(curve: &Curve, a: f64, b: f64, limit: f64) -> bool {
    let p = curve.point(a);
    p.distance(curve.point(b)) < limit && p.distance(curve.point(0.5 * (a + b))) < limit
}

/// The stretches of `curve` over `interval` (an edge's) that are joints on the faces `rims`
/// of `body` (the face asked, then those it runs on onto), as the module docs say. `meets`
/// says whether a piece is a joint. Two joints with no piece between them that is none are
/// one stretch; one over the whole edge has the edge's interval. A stretch no longer than
/// four margins is none, unless it is the whole edge. On a closed edge whose curve is
/// periodic a stretch runs on across the seam, its interval past the curve's period; on one
/// whose curve is not, the two stretches beside the seam stay two.
///
/// # Errors
///
/// [`BeadError::Exhausted`] and [`BeadError::Stopped`]; those of [`cuts_on`] and `meets`; a
/// defect where a point of the edge cannot be classified on the face.
pub(crate) fn stretches_on(
    body: &Brep,
    rims: &[FaceId],
    curve: &Curve,
    interval: Extent1d,
    mut meets: impl FnMut(Extent1d, &Cuts, &mut Budget) -> Result<bool, BeadError>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stretches, BeadError> {
    let zone = body.resolution().zone().mm();
    let margin = margin(body);
    let (lo, hi) = (interval.min(), interval.max());
    let ring = curve.point(lo).distance(curve.point(hi)) <= zone;
    let none = Stretches {
        runs: Vec::new(),
        margin,
        ring,
        owed: None,
    };
    let faces = faces_of(body, rims, budget)?;
    let Some(&first) = faces.first() else {
        return Ok(none);
    };
    // an edge whose enclosure lies apart from every face's box has no point on them: none,
    // certified, without a station read
    let edge_box = box_over(curve, interval);
    let apart = |f: &Face<'_>| {
        f.bounding_box()
            .zip(edge_box)
            .is_some_and(|(f, c)| c.are_disjoint(&f, zone))
    };
    if faces.iter().all(apart) {
        return Ok(none);
    }
    let lie = lie_of(first, curve, interval, body);
    if lie == Lie::Off {
        return Ok(none);
    }
    let cuts = cuts_on(body, rims, curve, interval, budget, cx)?;
    // over the seam of a closed edge a piece goes on past `hi` where the curve itself does; any
    // other curve's is asked in two, one on either side of the seam
    let on = runs_on(curve, interval, ring);
    let halves = |[a, b]: [f64; 2]| {
        let round = hi - lo;
        if a >= hi {
            vec![[a - round, b - round]]
        } else if on || b <= hi {
            vec![[a, b]]
        } else {
            vec![[a, hi], [lo, b - round]]
        }
    };
    budget.charge(cuts.at.len() as u64)?;
    let mut joints: Vec<Extent1d> = Vec::new();
    for [a, b] in cuts.pieces() {
        let mut rest = Vec::new();
        let asked = halves([a, b]);
        let parts = asked.len();
        for [a, b] in asked {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            let Some(piece) = Extent1d::new(a, b) else {
                continue;
            };
            if meets(piece, &cuts, budget)? {
                joints.push(piece);
            } else {
                rest.push([a, b]);
            }
        }
        if lie == Lie::In {
            continue;
        }
        if rest.len() == parts {
            // no half of it is one: looked at as the one piece it is
            rest = vec![[a, b]];
        }
        for [a, b] in rest {
            let Some(piece) = Extent1d::new(a, b) else {
                continue;
            };
            if cuts.shorter(curve, [a, b], 4.0 * margin) {
                continue;
            }
            for &rim in rims {
                for part in sampled(body, rim, curve, &cuts, piece, budget, cx)? {
                    // the run-out of a crossing at a small angle: past the cut the edge leaves
                    // the face's rim by less than the zone for a while. The rim is an edge of the
                    // other part, and says itself where it lies on this edge's face
                    let mut run_out = false;
                    for (end, cut) in [(part.min(), a), (part.max(), b)] {
                        run_out = run_out
                            || (end == cut
                                && cuts.is_cut(cut)
                                && cuts.beside_rim(body, curve, [cut, part.mid()], budget, cx)?);
                    }
                    if run_out || part == piece {
                        continue;
                    }
                    for [a, b] in halves([part.min(), part.max()]) {
                        let Some(half) = Extent1d::new(a, b) else {
                            continue;
                        };
                        if meets(half, &cuts, budget)? {
                            joints.push(half);
                        }
                    }
                }
            }
        }
    }
    budget.charge(joints.len() as u64)?;
    let runs = joined(joints, curve, interval, ring, 4.0 * margin);
    let proved = runs.is_empty() || (lie == Lie::In && cuts.proved);
    Ok(Stretches {
        owed: (!proved).then_some(Owed::JointStretchSampled),
        runs,
        margin,
        ring,
    })
}

/// Whether `curve` itself goes on past the seam of a closed edge (`ring`) over `interval`: it
/// is periodic and goes round once.
fn runs_on(curve: &Curve, interval: Extent1d, ring: bool) -> bool {
    let ParamDomain::Periodic { period, .. } = curve.domain() else {
        return false;
    };
    ring && (interval.max() - interval.min() - period).abs() <= 1e-12 * (1.0 + period)
}

/// The stretches the pieces `joints` of an edge over `interval` make, in order: two with
/// nothing between them are one, over the seam of a closed edge (`ring`) too where its curve
/// goes on there ([`runs_on`]); all of them together are `interval`. One shorter than `least`
/// is none, unless it is that.
fn joined(
    mut joints: Vec<Extent1d>,
    curve: &Curve,
    interval: Extent1d,
    ring: bool,
    least: f64,
) -> Vec<Stretch> {
    let (lo, hi) = (interval.min(), interval.max());
    joints.sort_by(|a, b| a.min().total_cmp(&b.min()));
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for j in joints {
        match runs.last_mut() {
            Some(last) if last[1] == j.min() => last[1] = j.max(),
            _ => runs.push([j.min(), j.max()]),
        }
    }
    // the same place a round on
    let on = |x: f64| if x == lo { hi } else { x + (hi - lo) };
    if runs_on(curve, interval, ring)
        && let (Some(&[a, b]), Some(&[_, end])) = (runs.first(), runs.last())
        && end == on(a)
    {
        if runs.len() == 1 {
            runs = vec![[lo, hi]];
        } else {
            runs.remove(0);
            if let Some(last) = runs.last_mut() {
                last[1] = on(b);
            }
        }
    }
    if runs != [[lo, hi]] {
        runs.retain(|&[a, b]| !shorter(curve, a, b, least));
    }
    // where the edge itself ends; on a closed one only where the next stretch goes on there
    let starts = runs.iter().any(|r| r[0] == lo);
    let stops = runs.iter().any(|r| r[1] == hi);
    runs.iter()
        .filter_map(|&[a, b]| {
            Some(Stretch {
                interval: Extent1d::new(a, b)?,
                ends: [a > lo || (ring && !stops), b != hi || (ring && !starts)],
            })
        })
        .collect()
}

/// The faces `rims` of `body`.
fn faces_of<'b>(
    body: &'b Brep,
    rims: &[FaceId],
    budget: &mut Budget,
) -> Result<Vec<Face<'b>>, BeadError> {
    rims.iter()
        .map(|&f| {
            budget.charge(1)?;
            body.face(f).ok_or(BeadError::Defect(BeadDefect::Station))
        })
        .collect()
}

/// The box of `curve` over `interval`, from its enclosure; `None` where that is not finite.
fn box_over(curve: &Curve, interval: Extent1d) -> Option<Extent3d> {
    let e = curve.enclose_over(interval.min(), interval.max());
    Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
}

/// How `curve` over `interval` lies to `face`'s plane ([`Lie`]): a line's height over it is
/// affine along the line, a circle's and an ellipse's is `k + a cos t + b sin t`. Open for
/// any other curve and on any other surface.
fn lie_of(face: Face<'_>, curve: &Curve, interval: Extent1d, body: &Brep) -> Lie {
    let Surface::Plane(plane) = face.surface() else {
        return Lie::Open;
    };
    let res = body.resolution();
    let zone = res.zone().mm();
    let normal = plane.frame().z().as_vec();
    let height = |p: Point3| (p - plane.frame().origin()).dot(normal);
    let turn = |centre: Point3, x: Vec3, y: Vec3| {
        let (k, swing) = (
            height(centre).abs(),
            fmath::hypot(x.dot(normal), y.dot(normal)),
        );
        if k + swing <= zone {
            Lie::In
        } else if k - swing > zone {
            Lie::Off
        } else {
            Lie::Open
        }
    };
    match curve {
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            return turn(f.origin(), f.x().as_vec() * r, f.y().as_vec() * r);
        }
        Curve::Ellipse(e) => {
            let f = e.frame();
            return turn(
                f.origin(),
                f.x().as_vec() * e.semi_x().mm(),
                f.y().as_vec() * e.semi_y().mm(),
            );
        }
        _ => {}
    }
    let Some((start, _)) = curve.line_within(interval, res.approx().mm()) else {
        return Lie::Open;
    };
    let end = curve.point(interval.max());
    let len = (end - start).length();
    let [d0, d1] = [start, end].map(height);
    if d0.abs() <= zone && d1.abs() <= zone {
        return Lie::In;
    }
    // the line lies within the zone of the plane over `|d0 + (d1 - d0) s / len| <= zone`
    let rise = (d1 - d0) / len;
    let near = if rise == 0.0 {
        0.0
    } else {
        let [a, b] = [(-zone - d0) / rise, (zone - d0) / rise];
        (a.max(b).min(len) - a.min(b).max(0.0)).max(0.0)
    };
    // a line crossing the plane, or lying off it, has no stretch on the face longer than
    // four margins
    if near <= 4.0 * margin(body) {
        Lie::Off
    } else {
        Lie::Open
    }
}

/// A use of a trim that may run along a curve ([`Cuts::sides`]), and the curve's parameters
/// that hold all of the length it does so over.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Rim {
    face: FaceId,
    edge: EdgeId,
    sense: Sense,
    over: [f64; 2],
}

/// Where an edge meets the boundary of some faces ([`cuts_on`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Cuts {
    /// The parameters in order, the edge's own two ends first and last. Two neighbours are
    /// no nearer than the zone; on a closed edge ([`Self::ring`]) a cut may be that near its
    /// seam, and two are then no nearer than that to each other across it.
    pub at: Vec<f64>,
    /// Whether these are proved to be all of them.
    pub proved: bool,
    /// The faces.
    faces: Vec<FaceId>,
    /// The trims that may run along the edge, by where that starts.
    rims: Vec<Rim>,
    /// For each of `rims` the furthest that it and those before it go.
    far: Vec<f64>,
    /// The trims that meet the edge at a single parameter, each with that.
    points: Vec<Rim>,
    /// Whether the edge's two ends are one point, its seam.
    pub ring: bool,
    /// Whether that seam is itself a cut, not only where the parameter starts anew.
    seam: bool,
}

/// A trim beside a curve at one parameter of it, in the surface both lie on ([`beside_at`]).
#[derive(Debug, Clone, Copy)]
struct Near {
    /// The trim's parameter nearest to the curve's point, and the point there.
    foot: f64,
    point: Point3,
    /// From the curve's point to it, along the surface.
    d: Vec3,
    /// The unit direction to the curve's left along the surface.
    left: Vec3,
    /// How fast the trim moves to the left as the curve goes on: the sine between them.
    slope: f64,
    /// How far the point lies from the trim's foot along the trim: not 0 past its end.
    past: f64,
    /// How far ahead of the curve's point, the way it runs, the trim's foot lies.
    ahead: f64,
}

impl Near {
    /// How far to the left of the curve the trim lies.
    fn off(&self) -> f64 {
        self.d.dot(self.left)
    }
}

/// `trim` over `over` beside `curve` at `t`, along `surface`. `None` where the nearest point of
/// an analytic trim is past its end, and where a direction or a normal is missing.
fn beside_at(
    surface: &Surface,
    [curve, trim]: [&Curve; 2],
    over: &Extent1d,
    t: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Near>, BeadError> {
    pay(budget, cx.stop)?;
    let Some((at, tangent)) = direction(curve, t) else {
        return Err(BeadError::Defect(BeadDefect::Station));
    };
    let foot = match trim.invert_within(at, Some(over), budget, cx.stop) {
        Ok(Inversion::Inside(foot)) => foot,
        Ok(Inversion::Outside(_)) => return Ok(None),
        Err(e) => return Err(of_curve(&e)),
    };
    let Some(n) = normal_near(surface, at, budget, cx)? else {
        return Ok(None);
    };
    let Some((_, way)) = direction(trim, foot.at) else {
        return Ok(None);
    };
    let d = foot.point - at;
    let left = n.cross(tangent);
    let along = if way.dot(tangent) < 0.0 { -way } else { way };
    Ok(Some(Near {
        foot: foot.at,
        point: foot.point,
        d: d - n * d.dot(n),
        left,
        slope: along.dot(left),
        past: d.dot(along),
        ahead: d.dot(tangent),
    }))
}

/// The parameter between `a` and `b` where `of` changes sign, `of(a)` having the sign of
/// `at_a`: halved until the two are neighbours or [`PASS_HALVINGS`] times. Where `of` cannot
/// be read the search ends at what it has.
fn sign_change(
    [mut a, mut b]: [f64; 2],
    at_a: f64,
    mut of: impl FnMut(f64) -> Result<Option<f64>, BeadError>,
) -> Result<f64, BeadError> {
    for _ in 0..PASS_HALVINGS {
        let mid = 0.5 * (a + b);
        if mid == a || mid == b {
            break;
        }
        let Some(v) = of(mid)? else { break };
        if (v > 0.0) == (at_a > 0.0) {
            a = mid;
        } else {
            b = mid;
        }
    }
    Ok(0.5 * (a + b))
}

/// An edge and a trim passing each other nearer than `reach`. On a closed edge a parameter
/// past an end goes on from the other ([`Self::at`]), so its seam is a place like any other.
struct Pass<'a> {
    surface: &'a Surface,
    curve: &'a Curve,
    interval: Extent1d,
    ring: bool,
    trim: &'a Curve,
    over: &'a Extent1d,
    zone: f64,
    reach: f64,
}

/// What [`Pass::crossings`] finds.
struct Passed {
    /// The edge's parameters that hold all of the stretch looked at: two ranges where it runs
    /// over the seam of a closed edge.
    over: Vec<[f64; 2]>,
    /// The edge's parameters where the trim crosses it.
    at: Vec<f64>,
    /// Whether the trim is anywhere as far from the edge as the zone.
    parts: bool,
}

impl Pass<'_> {
    /// The edge's own parameter for `x`.
    fn at(&self, x: f64) -> f64 {
        round(self.interval, self.ring, x)
    }

    /// The trim's offset and slope at `x`; `None` past the trim's end.
    fn read(
        &self,
        x: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[f64; 2]>, BeadError> {
        let curves = [self.curve, self.trim];
        let near = beside_at(self.surface, curves, self.over, self.at(x), budget, cx)?;
        Ok(near
            .filter(|n| n.past.abs() <= 1e-3 * self.zone)
            .map(|n| [n.off(), n.slope]))
    }

    /// The crossing at the meeting `t` where the trim passes at an angle ([`PLAIN`]), placed by
    /// stepping to where the two tangents meet; `None` where they run closer together. The
    /// meeting itself is only within the reach of it, and may be given at the edge's seam. Where
    /// the trim ends before it reaches the edge the meeting stands.
    fn plain(&self, t: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<f64>, BeadError> {
        let (lo, hi) = (self.interval.min(), self.interval.max());
        let mut near = |x: f64| {
            let curves = [self.curve, self.trim];
            let near = beside_at(self.surface, curves, self.over, self.at(x), budget, cx)?;
            Ok::<_, BeadError>(near.filter(|n| n.slope.abs() >= PLAIN))
        };
        let Some(mut at) = near(t)? else {
            return Ok(None);
        };
        let mut x = t;
        for _ in 0..PLAIN_STEPS {
            let off = at.d.length();
            if off <= 1e-6 * self.zone {
                break;
            }
            let [speed] = self.curve.jet::<1>(self.at(x), Approach::Above).d;
            let to = x + at.ahead / (at.slope * at.slope * speed.length());
            let to = if self.ring { to } else { to.clamp(lo, hi) };
            match near(to)? {
                Some(next) if next.d.length() < off => (x, at) = (to, next),
                _ => break,
            }
        }
        let there = at.d.length() <= 1e-3 * self.zone;
        Ok(Some(if there { self.at(x) } else { t }))
    }

    /// How far from `from` on, up or down, the two go before they part further than the reach:
    /// to the trim's end (then `true`), the edge's, or half way round a closed one at most.
    fn end(
        &self,
        from: f64,
        up: bool,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(f64, bool), BeadError> {
        let (lo, hi) = (self.interval.min(), self.interval.max());
        if self.read(from, budget, cx)?.is_none() {
            return Ok((from, true));
        }
        let most = match (self.ring, up) {
            (true, _) => 0.5 * (hi - lo),
            (false, true) => hi - from,
            (false, false) => from - lo,
        };
        let to = |h: f64| if up { from + h } else { from - h };
        let [speed] = self.curve.jet::<1>(self.at(from), Approach::Above).d;
        let mut step = self.zone / speed.length();
        if !(step > 0.0 && step.is_finite()) {
            step = 1e-9 * (hi - lo);
        }
        let mut held = 0.0;
        loop {
            let h = step.min(most);
            match self.read(to(h), budget, cx)? {
                // further apart than the reach, and parting: past a crossing it may first turn back
                Some([off, slope]) if off.abs() > self.reach && (off * slope > 0.0) == up => {
                    return Ok((to(h), false));
                }
                Some(_) => held = h,
                None => {
                    // the trim ends before `h`
                    let mut out = h;
                    for _ in 0..PASS_HALVINGS {
                        let mid = 0.5 * (held + out);
                        if mid == held || mid == out {
                            break;
                        }
                        if self.read(to(mid), budget, cx)?.is_some() {
                            held = mid;
                        } else {
                            out = mid;
                        }
                    }
                    return Ok((to(held), true));
                }
            }
            if h >= most {
                return Ok((to(held), false));
            }
            step *= 2.0;
        }
    }

    /// The crossings near the one meeting at `t`. A passing shorter than four margins that
    /// starts and ends on opposite sides is the one crossing at `t`, and given as `None`.
    fn about(&self, t: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<Option<Passed>, BeadError> {
        if self.read(t, budget, cx)?.is_none() {
            return Ok(None);
        }
        let (from, _) = self.end(t, false, budget, cx)?;
        let (to, _) = self.end(t, true, budget, cx)?;
        let [a, b] = [from, to].map(|x| self.curve.point(self.at(x)));
        if a.distance(b) <= 8.0 * self.zone {
            let ends = [self.read(from, budget, cx)?, self.read(to, budget, cx)?];
            if let [Some([a, _]), Some([b, _])] = ends
                && a * b < 0.0
            {
                return Ok(None);
            }
        }
        self.crossings([from, to], budget, cx).map(Some)
    }

    /// The crossings near a run together over `o`, and those of its ends where the trim itself
    /// ends. [`Curve::meetings`] ends a run at the ends and seams of both curves too; the two
    /// may stay near each other on past a seam, so the stretch is followed from there.
    fn along(
        &self,
        o: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Passed, Vec<f64>), BeadError> {
        let (from, first) = self.end(o[0], false, budget, cx)?;
        let (to, last) = self.end(o[1], true, budget, cx)?;
        let ends = [(first, o[0]), (last, o[1])];
        let ends = ends.iter().filter(|(ends, _)| *ends).map(|&(_, t)| t);
        let round = self.interval.max() - self.interval.min();
        let stretch = if self.ring && to - from >= round {
            [self.interval.min(), self.interval.max()]
        } else {
            [from, to]
        };
        Ok((self.crossings(stretch, budget, cx)?, ends.collect()))
    }

    /// The crossings over `[from, to]`: the trim's offset is read at [`PASS_STATIONS`]` + 1`
    /// stations and where its slope changes sign between two of them, and a crossing is placed
    /// between two reads on opposite sides. Two circles, or a circle and a line, near each
    /// other have one such turn there, so theirs are all of them.
    fn crossings(
        &self,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Passed, BeadError> {
        let mut reads: Vec<[f64; 2]> = Vec::new();
        let mut before: Option<[f64; 2]> = None;
        for i in 0..=PASS_STATIONS {
            let x = from + (to - from) * (f64::from(i) / f64::from(PASS_STATIONS));
            let Some([off, slope]) = self.read(x, budget, cx)? else {
                before = None;
                continue;
            };
            if let Some([y, was]) = before
                && was * slope < 0.0
            {
                let turn = sign_change([y, x], was, |x| {
                    Ok(self.read(x, budget, cx)?.map(|[_, slope]| slope))
                })?;
                if let Some([off, _]) = self.read(turn, budget, cx)? {
                    reads.push([turn, off]);
                }
            }
            reads.push([x, off]);
            before = Some([x, slope]);
        }
        let parts = reads
            .iter()
            .any(|[_, off]| off.abs() >= ONE_CUT * self.zone);
        // nearer than a millionth of the zone is a touch
        reads.retain(|[_, off]| off.abs() > 1e-6 * self.zone);
        let mut at = Vec::new();
        // a stretch all the way round has none of its places at an end
        let all = self.interval.max() - self.interval.min();
        let seam = match (reads.first(), reads.last()) {
            (Some(&[y, b]), Some(&last)) if self.ring && to - from >= all * (1.0 - 1e-9) => {
                Some([last, [y + all, b]])
            }
            _ => None,
        };
        let pairs = reads.windows(2).filter_map(|w| match w {
            &[x, y] => Some([x, y]),
            _ => None,
        });
        for [[x, a], [y, b]] in pairs.chain(seam) {
            if a * b < 0.0 {
                let root = sign_change([x, y], a, |x| {
                    Ok(self.read(x, budget, cx)?.map(|[off, _]| off))
                })?;
                at.push(self.at(root));
            }
        }
        let (lo, hi) = (self.interval.min(), self.interval.max());
        let over = if from < lo {
            vec![[from + (hi - lo), hi], [lo, to]]
        } else if to > hi {
            vec![[from, hi], [lo, to - (hi - lo)]]
        } else {
            vec![[from, to]]
        };
        Ok(Passed { over, at, parts })
    }
}

/// The parameter in `interval` of a closed curve's (`ring`) point at `x`, which may lie up to
/// one round past either end; `x` itself on any other curve.
fn round(interval: Extent1d, ring: bool, x: f64) -> f64 {
    let (lo, hi) = (interval.min(), interval.max());
    if !ring {
        x
    } else if x < lo {
        (x + (hi - lo)).clamp(lo, hi)
    } else if x > hi {
        (x - (hi - lo)).clamp(lo, hi)
    } else {
        x
    }
}

/// A trim beside a piece of a curve: how far it lies to the left of the curve (negative: to
/// the right), and whether its face lies on its left, as the curve runs.
#[derive(Debug, Clone, Copy)]
struct Beside {
    off: f64,
    left: bool,
}

impl Cuts {
    fn new(at: Vec<f64>, proved: bool, faces: Vec<FaceId>, mut rims: Vec<Rim>) -> Self {
        rims.sort_by(|a, b| a.over[0].total_cmp(&b.over[0]));
        let mut most = f64::NEG_INFINITY;
        let far = rims
            .iter()
            .map(|r| {
                most = most.max(r.over[1]);
                most
            })
            .collect();
        Self {
            at,
            proved,
            faces,
            rims,
            far,
            points: Vec::new(),
            ring: false,
            seam: false,
        }
    }

    /// The cuts of an edge on the faces it is a trim of: none, and `edge` itself along all of
    /// it, for each of its uses in `faces` (its own face and those that runs on onto).
    /// A trim of the same face beside the edge nearer than the zone is not looked for. `ring`
    /// says whether the edge is closed.
    pub(crate) fn of_own(edge: Edge<'_>, interval: Extent1d, faces: &[FaceId], ring: bool) -> Self {
        let over = [interval.min(), interval.max()];
        let rims = edge
            .fins()
            .filter(|fin| faces.contains(&fin.face))
            .map(|fin| Rim {
                face: fin.face,
                edge: edge.id(),
                sense: fin.sense,
                over,
            })
            .collect();
        Self {
            ring,
            ..Self::new(over.to_vec(), true, faces.to_vec(), rims)
        }
    }

    /// The pieces between two cuts, in order. On a closed edge whose seam is no cut the last one
    /// runs over it to the first cut, its end a round past that.
    pub(crate) fn pieces(&self) -> Vec<[f64; 2]> {
        let pair = |w: &[f64]| match w {
            &[a, b] => Some([a, b]),
            _ => None,
        };
        if let (true, [lo, inner @ .., hi]) = (self.ring && !self.seam, &self.at[..])
            && let (Some(first), Some(last)) = (inner.first(), inner.last())
        {
            let over = [*last, first + (hi - lo)];
            return inner.windows(2).filter_map(pair).chain([over]).collect();
        }
        self.at.windows(2).filter_map(pair).collect()
    }

    /// Whether `x`, an end of one of the [`Self::pieces`], is a cut and not the edge's own end.
    fn is_cut(&self, x: f64) -> bool {
        match &self.at[..] {
            [_, .., _] if self.ring => self.seam || self.at.len() > 2,
            [lo, .., hi] => x > *lo && x < *hi,
            _ => false,
        }
    }

    /// Whether `x` lies past the seam, a round on from a place on the edge.
    pub(crate) fn past_seam(&self, x: f64) -> bool {
        self.ring && self.at.last().is_some_and(|&hi| x > hi)
    }

    /// [`shorter`] for a piece that may run over the seam of a closed edge.
    pub(crate) fn shorter(&self, curve: &Curve, [a, b]: [f64; 2], limit: f64) -> bool {
        let at = |x: f64| curve.point(self.own(x));
        let p = at(a);
        p.distance(at(b)) < limit && p.distance(at(0.5 * (a + b))) < limit
    }

    /// Whether the faces lie on the left and on the right of `curve` over `[a, b]`, a piece
    /// between two cuts or a part of one: immediately beside it, left as the first face's
    /// natural normal sees the curve run (`n × e`).
    ///
    /// Where trims run along the piece, each nearer than the zone all along it ([`Self::along`]),
    /// it lies on them: the outermost of them on a hand tells which side of it its face
    /// is on, whatever lies further out, so a wall, a gap or a strip beside the piece counts
    /// where its greatest width along the piece is the zone or more. Otherwise no boundary
    /// comes between the piece and what is beside it, and both hands are what its middle is: on
    /// a face where that is inside its loops. An opening's side told by a face that cannot
    /// place a point against its loops counts as the face.
    ///
    /// The two pieces beside the seam of a closed edge are read as the one piece they are,
    /// unless the seam is itself a cut.
    ///
    /// # Errors
    ///
    /// [`BeadError::Exhausted`], one unit for each trim looked at and the reads' own, and
    /// [`BeadError::Stopped`]; a defect for a face whose region cannot be read.
    pub(crate) fn sides(
        &self,
        body: &Brep,
        curve: &Curve,
        [a, b]: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<[bool; 2], BeadError> {
        let (mut a, mut b) = (a, b);
        if let (true, [lo, inner @ .., hi]) = (self.ring && !self.seam, &self.at[..])
            && let (Some(first), Some(last)) = (inner.first(), inner.last())
        {
            // on over the seam to the cut past it
            if a == *lo && b == *first {
                a = last - (hi - lo);
            } else if a == *last && b == *hi {
                b = first + (hi - lo);
            }
        }
        let point = |x: f64| curve.point(self.own(x));
        let m = point(0.5 * (a + b));
        let len = point(a).distance(m) + m.distance(point(b));
        let zone = body.resolution().zone().mm();
        // an end is a cut, placed to the zone: read that much inside it, or a quarter of a
        // short piece
        let inset = (b - a) * (zone / len).min(0.25);
        let at = [a + inset, b - inset, 0.5 * (a + b)];
        let beside = self.trims_at(body, curve, &at, budget, cx)?;
        if beside.is_empty() {
            let on = self.holds(body, m, budget, cx)?;
            return Ok([on; 2]);
        }
        // trims within a thousandth of the zone of each other are one (two uses of one edge)
        let one = 1e-3 * zone;
        let outermost = |hand: f64| {
            let most = beside
                .iter()
                .map(|r| hand * r.off)
                .fold(f64::NEG_INFINITY, f64::max);
            beside
                .iter()
                .any(|r| hand * r.off >= most - one && r.left == (hand > 0.0))
        };
        Ok([outermost(1.0), outermost(-1.0)])
    }

    /// The edge's own parameter for `x` ([`round`]).
    fn own(&self, x: f64) -> f64 {
        match (self.ring, &self.at[..]) {
            (true, [lo, .., hi]) => match Extent1d::new(*lo, *hi) {
                Some(interval) => round(interval, true, x),
                None => x,
            },
            _ => x,
        }
    }

    /// Whether a trim of the first face that meets `curve` at the cut `cut` is still nearer
    /// than the zone to it at `t`.
    ///
    /// # Errors
    ///
    /// As [`Self::sides`].
    fn beside_rim(
        &self,
        body: &Brep,
        curve: &Curve,
        [cut, t]: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let zone = body.resolution().zone().mm();
        let cut = self.own(cut);
        let rounds = match &self.at[..] {
            [lo, .., hi] if self.ring => vec![0.0, lo - hi, hi - lo],
            _ => vec![0.0],
        };
        for rim in self.rims.iter().chain(&self.points) {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            // the seam of a closed edge has two parameters
            let meets = rounds.iter().any(|round| {
                let cut = cut + round;
                let nearest = cut.max(rim.over[0]).min(rim.over[1]);
                self.shorter(curve, [nearest, cut], zone)
            });
            if Some(&rim.face) == self.faces.first()
                && meets
                && self.along(rim, body, curve, &[t], budget, cx)?.is_some()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The trims nearer than the zone to `curve` at each of `at`, read at the last of them.
    fn trims_at(
        &self,
        body: &Brep,
        curve: &Curve,
        at: &[f64],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Beside>, BeadError> {
        let Some(middle) = at.last().map(|&x| self.own(x)) else {
            return Ok(Vec::new());
        };
        let mut beside: Vec<Beside> = Vec::new();
        let upto = self.rims.partition_point(|r| r.over[0] <= middle);
        for (rim, far) in self.rims.iter().zip(&self.far).take(upto).rev() {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            if *far < middle {
                break;
            }
            if rim.over[1] >= middle {
                beside.extend(self.along(rim, body, curve, at, budget, cx)?);
            }
        }
        Ok(beside)
    }

    /// `rim` beside `curve` at the last of `at`, where it lies nearer than the zone to the curve
    /// at every one of them, and where it turns between two neighbours of them, as the faces'
    /// surface has it. Between those the distance of a line, a circle or an ellipse from a line
    /// and of two circles from each other has no other greatest value; any other trim that
    /// turns more than once between two of them may part further there unseen.
    fn along(
        &self,
        rim: &Rim,
        body: &Brep,
        curve: &Curve,
        at: &[f64],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Beside>, BeadError> {
        let missing = || BeadError::Defect(BeadDefect::Station);
        let (Some(edge), Some(face), Some(first)) = (
            body.edge(rim.edge),
            body.face(rim.face),
            self.faces.first().and_then(|&f| body.face(f)),
        ) else {
            return Err(missing());
        };
        let EdgeShape::Curve {
            curve: trim,
            interval: over,
        } = edge.shape()
        else {
            return Ok(None);
        };
        let near = ONE_CUT * body.resolution().zone().mm();
        let curves = [curve, trim];
        let mut reads: Vec<(f64, Near)> = Vec::new();
        for &x in at {
            let read = beside_at(first.surface(), curves, over, self.own(x), budget, cx)?;
            let Some(read) = read.filter(|r| r.d.length() < near) else {
                return Ok(None);
            };
            reads.push((x, read));
        }
        let Some(&(
            _,
            Near {
                foot,
                point,
                left,
                d,
                ..
            },
        )) = reads.last()
        else {
            return Ok(None);
        };
        reads.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in reads.windows(2) {
            let [(x, a), (y, b)] = pair else { continue };
            if a.slope * b.slope >= 0.0 {
                continue;
            }
            let mut read =
                |x: f64| beside_at(first.surface(), curves, over, self.own(x), budget, cx);
            let turn = sign_change([*x, *y], a.slope, |x| Ok(read(x)?.map(|r| r.slope)))?;
            if read(turn)?.is_some_and(|r| r.d.length() >= near) {
                return Ok(None);
            }
        }
        // a use has its face on its left, as that face's own natural normal sees it
        let Some((_, way)) = direction(trim, foot) else {
            return Ok(None);
        };
        let Some(own) = normal_near(face.surface(), point, budget, cx)? else {
            return Ok(None);
        };
        let into = own.cross(way) * rim.sense.sign();
        Ok(Some(Beside {
            off: d.dot(left),
            left: into.dot(left) > 0.0,
        }))
    }

    /// Whether `p`, a point of the faces' surface, is inside the loops of one of the faces. A
    /// point outside them is off the face however near an edge it is.
    fn holds(
        &self,
        body: &Brep,
        p: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let shifts = |d: &ParamDomain| match d {
            ParamDomain::Periodic { period, .. } => vec![0.0, -*period, *period],
            _ => vec![0.0],
        };
        for &id in &self.faces {
            let face = body
                .face(id)
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
            let Some(uv) = dropped(face.surface(), p, None, budget, cx)? else {
                continue;
            };
            let domain = face.surface().domain();
            for du in shifts(&domain.u) {
                for dv in shifts(&domain.v) {
                    let at = Point2::new(uv.x + du, uv.y + dv);
                    let mut pay = |units: u64| -> Result<(), BeadError> {
                        cx.stop.check().map_err(|_| BeadError::Stopped)?;
                        budget.charge(units)?;
                        Ok(())
                    };
                    pay(1)?;
                    if face.contains_uv_by(at, &mut pay)? != Some(UvSide::Outside) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }
}

/// The point and the unit tangent of `curve` at `t`.
fn direction(curve: &Curve, t: f64) -> Option<(Point3, Vec3)> {
    let j = curve.jet::<1>(t, Approach::Above);
    let [d] = j.d;
    Some((j.point, d.normalized()?.as_vec()))
}

/// The unit natural normal of `surface` at the foot of `p`.
fn normal_near(
    surface: &Surface,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, BeadError> {
    Ok(dropped(surface, p, None, budget, cx)?.and_then(|uv| normal_at(surface, uv)))
}

/// A curve's refusal: the budget's and the stop as themselves.
fn of_curve(e: &CurveError) -> BeadError {
    match e {
        CurveError::Exhausted(x) => BeadError::Exhausted(*x),
        CurveError::Stopped => BeadError::Stopped,
        _ => BeadError::Defect(BeadDefect::Station),
    }
}

/// Where `curve` over `interval` meets the boundary of the faces `rims` of `body`, every
/// loop of theirs: each crossing and touch, and both ends of a run along a trim. A line in a
/// planar face's plane is read in closed form ([`crossings`]), anything else by
/// [`Curve::meetings`] with each trim, within twice the zone and the trim's own accuracy (the
/// edge may lie a zone off the face, the trim its accuracy); where the two pass each other
/// within that the trim's own crossings are the cuts ([`Pass`]). A trim that is `curve` itself
/// over all of `interval` cuts it nowhere.
///
/// # Errors
///
/// [`BeadError::Exhausted`], one unit for each trim and the meetings' own, and
/// [`BeadError::Stopped`], polled before each; [`BeadUnsupported::TrimKind`] for a trim whose meetings cannot be
/// read.
pub(crate) fn cuts_on(
    body: &Brep,
    rims: &[FaceId],
    curve: &Curve,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cuts, BeadError> {
    let zone = body.resolution().zone().mm();
    let one = ONE_CUT * zone;
    let (lo, hi) = (interval.min(), interval.max());
    let mut at = Vec::new();
    let mut near: Vec<Rim> = Vec::new();
    let mut points: Vec<Rim> = Vec::new();
    let mut proved = true;
    let edge_box = box_over(curve, interval);
    let ring = curve.point(lo).distance(curve.point(hi)) <= zone;
    for face in faces_of(body, rims, budget)? {
        cx.stop.check().map_err(|_| BeadError::Stopped)?;
        // what every look at the face's loops ([`Cuts::holds`]) starts with, paid once
        face.read_region_within(budget, cx.stop)
            .map_err(|e| of_curve(&e))?;
        if let Some(found) = line_cuts(face, curve, interval, body, budget, cx)? {
            at.extend(found.at);
            near.extend(found.near.into_iter().map(|(edge, sense, over)| Rim {
                face: face.id(),
                edge,
                sense,
                over,
            }));
            continue;
        }
        for u in face.uses() {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            let edge = u.edge();
            let EdgeShape::Curve {
                curve: trim,
                interval: over,
            } = edge.shape()
            else {
                continue;
            };
            let along = |over: [f64; 2]| Rim {
                face: face.id(),
                edge: edge.id(),
                sense: u.sense(),
                over,
            };
            if trim == curve && over.min() <= lo && over.max() >= hi {
                near.push(along([lo, hi]));
                continue;
            }
            let own = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
            let reach = 2.0 * zone + own;
            let apart = box_over(trim, *over)
                .zip(edge_box)
                .is_some_and(|(t, c)| c.are_disjoint(&t, reach));
            if apart {
                continue;
            }
            let met = curve
                .meetings(interval, trim, *over, reach, budget, cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => BeadError::Exhausted(x),
                    CurveError::Stopped => BeadError::Stopped,
                    _ => BeadError::Unsupported(BeadUnsupported::TrimKind {
                        face: face.id(),
                        edge: edge.id(),
                    }),
                })?;
            proved &= met.proved;
            let pass = Pass {
                surface: face.surface(),
                curve,
                interval,
                ring,
                trim,
                over,
                zone,
                reach,
            };
            let round = |c: &Curve| matches!(c, Curve::Line(_) | Curve::Circle(_));
            for m in met.meets {
                let (passed, mut cuts, run) = match m {
                    Meeting::Point { t: [t, _], .. } => match pass.plain(t, budget, cx)? {
                        Some(t) => (None, vec![t], false),
                        None => (pass.about(t, budget, cx)?, vec![t], false),
                    },
                    Meeting::Overlap { over: [o, _], .. } => {
                        let o = [o.min(), o.max()];
                        near.push(along(o));
                        let (passed, ends) = pass.along(o, budget, cx)?;
                        (Some(passed), ends, true)
                    }
                };
                if let Some(passed) = passed {
                    // a passing is read at stations, all of it only for lines and circles
                    proved &= round(curve) && round(trim);
                    near.extend(passed.over.into_iter().map(along));
                    // a run that stays nearer than the zone is the trim itself all along
                    if run && passed.parts {
                        cuts.extend(passed.at);
                    } else if !run && !passed.at.is_empty() {
                        cuts = passed.at;
                    }
                }
                points.extend(cuts.iter().map(|&t| along([t, t])));
                at.extend(cuts);
            }
        }
    }
    budget.charge(at.len() as u64)?;
    let by_end = |t: f64| shorter(curve, lo, t, one) || shorter(curve, t, hi, one);
    // a crossing at the seam of a closed edge is one, and so is one a hair beside it; at an open
    // edge's end it is the end's own
    let seam = ring && at.iter().any(|&t| t <= lo || t >= hi);
    at.retain(|&t| t > lo && t < hi && ((ring && !seam) || !by_end(t)));
    at.sort_by(f64::total_cmp);
    at.dedup_by(|b, a| shorter(curve, *a, *b, one));
    let mut cuts = Cuts {
        points,
        ring,
        seam,
        ..Cuts::new(vec![lo, hi], proved, rims.to_vec(), near)
    };
    if let (true, [first, .., last]) = (ring && !seam, &at[..])
        && cuts.shorter(curve, [*last, first + (hi - lo)], one)
    {
        at.pop();
    }
    at.insert(0, lo);
    at.push(hi);
    cuts.at = at;
    Ok(cuts)
}

/// [`cuts_on`] in closed form for a line in the plane of a planar `face`, or `None` for
/// another edge or face, or a trim with no closed form and no hull. All in the line's
/// parameter.
fn line_cuts(
    face: Face<'_>,
    curve: &Curve,
    interval: Extent1d,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Crossings>, BeadError> {
    let res = body.resolution();
    let (zone, approx) = (res.zone().mm(), res.approx().mm());
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let Some((start, _)) = curve.line_within(interval, approx) else {
        return Ok(None);
    };
    if lie_of(face, curve, interval, body) != Lie::In {
        return Ok(None);
    }
    let Some((len, along)) = (curve.point(interval.max()) - start).length_and_unit() else {
        return Ok(None);
    };
    let along = along.as_vec();
    let strip = Strip {
        start,
        along,
        into: plane.frame().z().as_vec().cross(along),
        len,
        zone,
        slack: 0.0,
        approx,
    };
    // the line's parameter at `s` along it: a line's (and a line-proved NURBS's) parameter
    // is affine in the distance from its start
    let param = |s: f64| interval.min() + (interval.max() - interval.min()) * (s / len);
    Ok(
        crossings(face, &strip, budget, cx.stop)?.map(|found| Crossings {
            at: found.at.into_iter().map(param).collect(),
            near: found
                .near
                .into_iter()
                .map(|(edge, sense, over)| (edge, sense, over.map(param)))
                .collect(),
        }),
    )
}

/// The pin's sampled route (the module docs), over one piece: the runs of [`STRETCH_STATIONS`]` + 1`
/// stations on the face, each end placed by [`STRETCH_HALVINGS`] halvings, then pulled
/// back towards its run by the [`margin`].
// perf: 65 classifications and up to 96 more per stretch, as the pin reads them.
fn sampled(
    body: &Brep,
    face: FaceId,
    curve: &Curve,
    cuts: &Cuts,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Extent1d>, BeadError> {
    let margin = margin(body);
    // the piece may run over the seam of a closed edge
    let point = |t: f64| curve.point(cuts.own(t));
    let on = |t: f64, budget: &mut Budget| -> Result<bool, BeadError> {
        face_contains(body, face, point(t), budget, cx.stop).map_err(of_bodyq)
    };
    let mut stations = Vec::new();
    for i in 0..=STRETCH_STATIONS {
        cx.stop.check()?;
        let t = interval.min()
            + (interval.max() - interval.min()) * (f64::from(i) / f64::from(STRETCH_STATIONS));
        stations.push((t, on(t, budget)?));
    }
    // the end between `off` (a parameter off the face) and `inside` (one on it), on the face
    let end = |mut off: f64, mut inside: f64, budget: &mut Budget| -> Result<f64, BeadError> {
        for _ in 0..STRETCH_HALVINGS {
            let mid = 0.5 * (off + inside);
            if on(mid, budget)? {
                inside = mid;
            } else {
                off = mid;
            }
        }
        Ok(inside)
    };
    let inward = |at: f64, toward: f64| -> f64 {
        let gap = point(at).distance(point(toward));
        if gap > 2.0 * margin {
            at + (toward - at) * (margin / gap)
        } else {
            at
        }
    };
    let mut runs = Vec::new();
    // the runs of stations on the face: (the station before, the first, the last)
    let mut run: Option<(Option<f64>, f64, f64)> = None;
    let mut before = None;
    for &(t, inside) in stations.iter().chain([&(f64::NAN, false)]) {
        match (inside, run) {
            (true, None) => run = Some((before, t, t)),
            (true, Some((b, first, _))) => run = Some((b, first, t)),
            (false, Some((b, first, last))) => {
                run = None;
                let lo = match b {
                    Some(off) => inward(end(off, first, budget)?, last),
                    None => interval.min(),
                };
                let hi = if t.is_nan() {
                    interval.max()
                } else {
                    inward(end(t, last, budget)?, first)
                };
                let long = point(lo).distance(point(hi)) > 4.0 * margin;
                if let (true, Some(interval)) = (hi > lo && long, Extent1d::new(lo, hi)) {
                    runs.push(interval);
                }
            }
            (false, None) => {}
        }
        before = Some(t);
    }
    Ok(runs)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Circle, Line};
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};

    use super::*;

    /// A plate 100 square and 10 thick from the origin, and its bottom face (z = 0).
    fn plate(doc: Document) -> (Brep, FaceId) {
        let p = Point2::new;
        let r = [p(0.0, 0.0), p(100.0, 0.0), p(100.0, 100.0), p(0.0, 100.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, Length::from_mm(10.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let face = made.faces.start;
        (made.body, face)
    }

    /// The closed-form route: a line in the plate's plane from y = -20 to y = 120 lies on the
    /// bottom face over y in `[0, 100]`, its parameter `[20/140, 120/140]` exact to rounding,
    /// both ends where the face ends; owed nothing.
    #[test]
    fn a_line_in_a_planar_face_is_clipped_in_closed_form() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let line =
            Line::through(Point3::new(50.0, -20.0, 0.0), Point3::new(50.0, 120.0, 0.0)).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Line(line),
            Extent1d::new(0.0, 1.0).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Line(line), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, None);
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        assert!((s.interval.min() - 20.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert!((s.interval.max() - 120.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert_eq!(s.ends, [true, true]);
    }

    /// Whether the middle of a piece lies on the face.
    fn on_face(
        body: &Brep,
        face: FaceId,
        curve: &Curve,
        piece: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let middle = curve.point(0.5 * (piece.min() + piece.max()));
        face_contains(body, face, middle, budget, cx.stop).map_err(of_bodyq)
    }

    /// A half circle of radius 30 about (50, -10, 0) in the plate's plane lies on the bottom
    /// face where `sin t >= 1/3`: cut at `asin(1/3)` and `π - asin(1/3)`, where it crosses the
    /// plate's side, proved (the pin reads it at stations).
    #[test]
    fn an_arc_in_a_planar_face_is_cut_where_it_crosses_the_rim() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let frame = Frame::new(Point3::new(50.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(30.0), Sense::Forward).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Circle(circle),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Circle(circle), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, None);
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        let t0 = fmath::asin(1.0 / 3.0);
        let t1 = core::f64::consts::PI - t0;
        assert!((s.interval.min() - t0).abs() <= 1e-9, "{s:?}");
        assert!((s.interval.max() - t1).abs() <= 1e-9, "{s:?}");
        assert_eq!(s.ends, [true, true]);
    }

    /// Two circles in a plane, of radius 15 and 3, that overlap by `e`: they cross
    /// `acos((D^2 + 216) / (30 D))` either side of the line of centres, `D = 18 - e`, wherever
    /// the seam of either lies, the one between the crossings included. The one meeting
    /// [`Curve::meetings`] gives holds both. At `e = 0` they touch and cross nowhere. Every
    /// shorter grant is told as short, and a stop wherever it falls.
    #[test]
    fn two_circles_that_just_overlap_cross_twice() {
        use core::f64::consts::{PI, TAU};
        let doc = Document::default();
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let circle = |x: f64, seam: f64, radius: f64| {
            let (sin, cos) = fmath::sin_cos(seam);
            let at = Point3::new(x, 0.0, 0.0);
            let frame = Frame::new(at, Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap())
        };
        let turn = Extent1d::new(0.0, TAU).unwrap();
        for e in [0.0_f64, 5e-6, 1e-5, 1.5e-5, 2.01e-5, 1e-4] {
            let d = 18.0 - e;
            let half = fmath::acos(((d * d + 216.0) / (30.0 * d)).min(1.0));
            for seam in [0.0, 1e-4, 5.7e-4, -3e-4, 0.6131, PI, 5.0] {
                for (other, spline) in [(0.0, false), (PI, false), (PI + 1e-3, false), (0.0, true)]
                {
                    let (curve, mut trim) = (circle(0.0, seam, 15.0), circle(d, other, 3.0));
                    if spline {
                        // the same hole with its rim a spline
                        trim = Curve::Nurbs(std::sync::Arc::new(trim.nurbs_over(turn).unwrap()));
                    }
                    let pass = Pass {
                        surface: &plane,
                        curve: &curve,
                        interval: turn,
                        ring: true,
                        trim: &trim,
                        over: &turn,
                        zone: 1e-5,
                        reach: 2e-5,
                    };
                    let from = (-seam).rem_euclid(TAU);
                    let mut plain = PlainCx::new();
                    let cx = plain.cx(&doc);
                    let mut budget = Budget::unlimited();
                    let got = pass.about(from, &mut budget, &cx).unwrap().unwrap().at;
                    let name = format!("{e}, seams {seam} {other} {spline}: {got:?}");
                    let mut off: Vec<f64> = got
                        .iter()
                        .map(|t| (t + seam + PI).rem_euclid(TAU) - PI)
                        .collect();
                    off.sort_by(f64::total_cmp);
                    if e == 0.0 {
                        assert!(off.is_empty(), "{name}");
                        continue;
                    }
                    assert_eq!(off.len(), 2, "{name}");
                    assert!((off[0] + half).abs() <= 1e-9, "{name}, {half}");
                    assert!((off[1] - half).abs() <= 1e-9, "{name}, {half}");
                    if seam != 0.0 || other != 0.0 || spline {
                        continue;
                    }
                    let units = budget.used();
                    for at in 0..units {
                        let short = pass.about(from, &mut Budget::new(at), &cx);
                        assert!(matches!(short, Err(BeadError::Exhausted(_))), "{name}");
                        let (got, used) = crate::room::tests::stopped_at(at, |budget, stop| {
                            let mut scratch = scx_brep::op::Scratch::new();
                            let cx = Cx {
                                doc: &doc,
                                settings: cx.settings,
                                scratch: &mut scratch,
                                stop,
                                trace: cx.trace,
                            };
                            pass.about(from, budget, &cx)
                        });
                        assert!(matches!(got, Err(BeadError::Stopped)), "{name}");
                        assert_eq!(used, at, "{name}");
                    }
                }
            }
        }
    }

    /// Two circles of radius 15 whose centres lie 1.5e-5 apart stay within the reach of each
    /// other all the way round and cross a quarter turn either side of the line of centres,
    /// wherever the seam lies, at a crossing too.
    #[test]
    fn two_circles_near_each_other_all_round_cross_twice() {
        use core::f64::consts::{FRAC_PI_2, PI, TAU};
        let doc = Document::default();
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let circle = |x: f64, seam: f64| {
            let (sin, cos) = fmath::sin_cos(seam);
            let at = Point3::new(x, 0.0, 0.0);
            let frame = Frame::new(at, Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(15.0), Sense::Forward).unwrap())
        };
        let turn = Extent1d::new(0.0, TAU).unwrap();
        for seam in [
            0.0,
            0.6131,
            FRAC_PI_2,
            FRAC_PI_2 + 5e-7,
            -FRAC_PI_2,
            PI,
            5.0,
        ] {
            let (curve, trim) = (circle(0.0, seam), circle(1.5e-5, 0.3));
            let pass = Pass {
                surface: &plane,
                curve: &curve,
                interval: turn,
                ring: true,
                trim: &trim,
                over: &turn,
                zone: 1e-5,
                reach: 2e-5,
            };
            let mut plain = PlainCx::new();
            let cx = plain.cx(&doc);
            let (passed, ends) = pass
                .along([0.0, TAU], &mut Budget::unlimited(), &cx)
                .unwrap();
            let name = format!("seam {seam}: {:?} {ends:?}", passed.at);
            assert!(passed.parts && ends.is_empty(), "{name}");
            let mut off: Vec<f64> = passed
                .at
                .iter()
                .map(|t| (t + seam + PI).rem_euclid(TAU) - PI)
                .collect();
            off.sort_by(f64::total_cmp);
            assert_eq!(off.len(), 2, "{name}");
            assert!((off[0] + FRAC_PI_2).abs() <= 2e-6, "{name}");
            assert!((off[1] - FRAC_PI_2).abs() <= 2e-6, "{name}");
        }
    }

    /// The pieces of a closed edge, and the stretches made of them: one runs over the seam
    /// unless the seam is a cut. Where the curve's parameter does not run on there, a stretch
    /// over the seam is two that meet. An end at a cut is told as one, at the seam too.
    #[test]
    fn a_seam_is_a_cut_only_where_something_crosses_it() {
        use core::f64::consts::TAU;
        let cuts = |at: &[f64], seam: bool| Cuts {
            ring: true,
            seam,
            ..Cuts::new(at.to_vec(), true, Vec::new(), Vec::new())
        };
        let at = [0.0, 1.0, 5.0, 8.0];
        assert_eq!(cuts(&at, false).pieces(), [[1.0, 5.0], [5.0, 9.0]]);
        assert_eq!(
            cuts(&at, true).pieces(),
            [[0.0, 1.0], [1.0, 5.0], [5.0, 8.0]]
        );
        assert_eq!(cuts(&[0.0, 1.0, 8.0], false).pieces(), [[1.0, 9.0]]);
        assert_eq!(
            cuts(&[0.0, 1.0, 8.0], true).pieces(),
            [[0.0, 1.0], [1.0, 8.0]]
        );
        assert_eq!(cuts(&[0.0, 8.0], false).pieces(), [[0.0, 8.0]]);

        let round = Curve::Circle(
            Circle::new(Frame::WORLD, Length::from_mm(15.0), Sense::Forward).unwrap(),
        );
        let once = Extent1d::new(0.0, TAU).unwrap();
        let spline = Curve::Nurbs(std::sync::Arc::new(round.nurbs_over(once).unwrap()));
        let of = |curve: &Curve, pieces: &[[f64; 2]]| -> Vec<([f64; 2], [bool; 2])> {
            let pieces = pieces
                .iter()
                .map(|&[a, b]| Extent1d::new(a, b).unwrap())
                .collect();
            joined(pieces, curve, once, true, 8e-5)
                .iter()
                .map(|s| ([s.interval.min(), s.interval.max()], s.ends))
                .collect()
        };
        let cut = [true, true];
        for curve in [&round, &spline] {
            // the seam is a cut with the face on one side of it only, or on neither
            assert_eq!(of(curve, &[[0.0, 2.0]]), [([0.0, 2.0], cut)]);
            assert_eq!(of(curve, &[[2.0, TAU]]), [([2.0, TAU], cut)]);
            assert_eq!(
                of(curve, &[[3.0, 4.0], [1.0, 2.0]]),
                [([1.0, 2.0], cut), ([3.0, 4.0], cut)]
            );
            // all of it, whatever the pieces
            let all = [([0.0, TAU], [false; 2])];
            assert_eq!(of(curve, &[[0.0, 2.0], [2.0, TAU]]), all);
            assert_eq!(of(curve, &[[0.0, TAU]]), all);
        }
        assert_eq!(
            of(&round, &[[1.0, 2.0], [2.0, 1.0 + TAU]]),
            [([0.0, TAU], [false; 2])]
        );
        // on both sides of a seam something only touches
        let two = [[0.0, 1.0], [5.0, TAU]];
        assert_eq!(of(&round, &two), [([5.0, 1.0 + TAU], cut)]);
        assert_eq!(
            of(&spline, &two),
            [([0.0, 1.0], [false, true]), ([5.0, TAU], [true, false])]
        );
    }

    /// A half circle of radius 30 leaning off the plate's plane by 1e-6 (its height is
    /// `3e-5 sin t`) leaves the face between its ends without meeting a rim: what lies on the
    /// face is found at stations, and owes the proof.
    #[test]
    fn an_arc_that_leaves_the_plane_is_read_at_stations() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let up = Vec3::new(0.0, -1e-6, 1.0);
        let frame = Frame::new(Point3::new(50.0, 40.0, 0.0), up, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(30.0), Sense::Forward).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Circle(circle),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Circle(circle), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        // within the zone of the plane where `3e-5 sin t <= 1e-5`, at both ends
        assert_eq!(got.owed, Some(Owed::JointStretchSampled));
        let t0 = fmath::asin(1.0 / 3.0);
        let [a, b] = &got.runs[..] else {
            panic!("{got:?}")
        };
        assert!((a.interval.max() - t0).abs() <= 1e-3, "{a:?}");
        assert!(
            (b.interval.min() - core::f64::consts::PI + t0).abs() <= 1e-3,
            "{b:?}"
        );
        assert_eq!((a.ends, b.ends), ([false, true], [true, false]));
    }
}
