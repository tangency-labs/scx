// Written for solidcorex. Apache-2.0.
//! A place inside a shared edge where the two faces turn tangent (row `PF12572`).
//!
//! Two walls that meet in a crease may lie in one tangent plane at one place of it: the hollows of
//! two sweeps from one circle meet along a curve that runs on past the circle's plane, and there
//! the crease turns from one side to the other. The two surfaces cross in a second curve through
//! that place, off both faces. The intersector cannot tell the two curves apart there: it stalls,
//! or its curve is known only to several times the allowance. No vertex is there, so no corner
//! ball (`corner`) decides it, and where the edge's trims lie a good part of the allowance off it
//! somewhere along its length, no band along the whole edge does either.
//!
//! **What is proved.** That within a ball about the place every common point of the two faces
//! scores at most the allowance. The ball's part of each face is then taken out of the asks, as a
//! corner ball's is ("Corners decided first").
//!
//! **The proof** is the band's (`band` module doc, "Flat ends"), over one piece of the edge and with
//! the gaps measured there alone. Let `B` be the ball, `C` the edge, `W` a stretch of its parameters
//! about the place. For each face, `S` its surface, `p` the edge's pcurve on it, `d` a fixed
//! direction of its chart:
//!
//! 1. `Q` is a uv box that holds every parameter of the face's own box whose image may lie in `B`
//!    (`corner::near_part`, again and again until it shrinks no more). A face that comes back into
//!    the ball on another sheet has that sheet's parameters in `Q` too.
//! 2. With `g(x) = x × d`, `g(p(t))` is strictly monotone over `W` and `g(Q)` lies strictly between
//!    its ends. So each `q` of `Q` is `p(t) + s d` for one `t` of `W` ([`super::tube`]).
//! 3. `H` is the hull of `Q`, of `p` over `W` and of a point `x` beyond the edge. Every other piece of
//!    the face's boundary, the edge's own outside `W` too, on a closed surface moved by whole
//!    periods, is proved off `H` or off the range of `g` over `Q`. The segment from `p(t)` to `q`
//!    keeps `g`, so it meets the boundary at `p(t)` alone: all points of `H` in that range on one
//!    side of the curve are inside the face or all are outside. `x`, proved on the side `s < 0`, is
//!    outside. So every point of the face in `B` has `s >= 0`. (The other pieces are closed and off
//!    `H`, so off a little more than `H` too: the points just beyond the curve are joined to each
//!    other along it.)
//! 4. `S(q) = S(p(t)) + s alpha`, `alpha` in the enclosure of `S`'s partial along `d` over the hull.
//!
//! A common point of both faces in `B` is `S_a(p_a(t)) + s alpha = S_b(p_b(t')) + s' beta` with
//! `s, s' >= 0`. The two faces' stretches need not be the same one; from here `W` is the two together,
//! and neither face's image may meet a cut with a step in it. The two images are within `G` of each
//! other over `W`, measured there, and
//! [`sided`] bounds `s` and `s'`: the faces leave the edge to opposite sides, whatever the angle
//! between them. The point is then within `s |alpha|` of the image, and the image within `e` of the
//! edge's curve, so no deeper in the face than the two together. `e` is the image's distance from the
//! *curve*, not from its point at the same parameter ([`off_curve`]): a trim that runs ahead of its
//! edge by a few millionths is on it all the same.
//!
//! A face that turns back over the edge inside the ball has no direction `d` with `alpha` on one side
//! of the edge, and nothing is proved. A second meeting outside the ball is left to the asks.
//!
//! **Where it is looked for** ([`places`]). Readings of the two normals along the edge: where the
//! crease changes sides, or its angle comes down to [`FLAT`] and up again. The ball's radius is the
//! least at which the crease has opened enough for the intersector ([`reach_at`]), halved where that
//! is not proved, [`HALVINGS`] times at the most. Both only choose what is tried.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, Face, UseGeom, UvSide};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::tube::{Lifts, each_lift, g_of, use_ends, uv_box};
use super::walk::BLOCK;
use super::{
    image_at, image_tangent, may_step, over_cuts, reach_of, sided, tangent_over, upper_norm,
    variation,
};
use crate::cross::Halt;
use crate::cross::corner::near_part;

/// How many stretches of an edge [`places`] reads the normals between.
const READINGS: u32 = 64;

/// The sine of the angle between the faces under which a crease that opens again to the same side
/// counts as closed there. A choice of method: it says only where the proof is tried.
const FLAT: f64 = 0.01;

/// How far the crease has opened at the ball's rim: the faces' distance there, about the radius
/// times the sine, over the allowance. A choice of method, as `APART` is.
const OPENED: f64 = 32.0;

/// How many times the radius is halved where the ball is not proved.
const HALVINGS: u32 = 4;

/// How closely the gaps over the stretch `W` are read, as a part of the allowance. A choice of
/// method: the bound holds whatever it is.
const SLACK: f64 = 0.125;

/// What one look for the ball's part of a chart is paid: the cells it reads are those the ball's
/// sphere crosses, some dozens.
const CELLS: u64 = 64;

/// The most pieces of a face's boundary one ball reads.
const MOST: usize = 4096;

/// One face as the proof reads it.
#[derive(Clone, Copy)]
pub(in crate::cross) struct Side<'a> {
    pub(in crate::cross) face: Face<'a>,
    pub(in crate::cross) surface: &'a Surface,
    /// The face's uv box.
    pub(in crate::cross) uv: Extent2d,
}

/// A proved ball: a common point of the faces within `r` of `at` scores at most the allowance.
/// `feet` are the parameters of `at` on the faces.
#[derive(Clone, Copy, Debug)]
pub(in crate::cross) struct Ball {
    pub(in crate::cross) at: Point3,
    pub(in crate::cross) r: f64,
    pub(in crate::cross) feet: [Point2; 2],
}

/// A shared edge with its one pcurve on each face, all over the edge's parameters.
struct Joint<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    span: (f64, f64),
    pcurves: [&'a Curve2; 2],
    /// 1 where the face's loop runs the edge forward, -1 where it runs it back: the face lies to
    /// the left of its loops.
    turns: [f64; 2],
}

/// The balls about the places inside the faces' shared `edges` where the faces turn tangent, each
/// proved (module doc); those that are not are left out. One unit a use of the two faces' loops, a
/// reading of the normals, a cell of a chart and a piece of a boundary or a gap, paid before it is
/// read.
///
/// # Errors
///
/// [`Halt::Exhausted`] where the budget runs out and [`Halt::Cancelled`] where the caller stopped the
/// check.
pub(in crate::cross) fn balls(
    edges: &[scx_brep::Edge<'_>],
    sides: [Side<'_>; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Ball>, Halt> {
    let pay = &mut Pay {
        budget,
        stop,
        ended: None,
    };
    let mut out = Vec::new();
    for joint in joints(edges, sides, pay).unwrap_or_default() {
        for t in places(&joint, sides, pay).unwrap_or_default() {
            let mut r = reach_at(&joint, sides, t, allowed, pay);
            for _ in 0..=HALVINGS {
                let Some(tried) = r else { break };
                let ball = ball(&joint, sides, t, tried, allowed, pay);
                if ball.is_some() || pay.ended.is_some() {
                    out.extend(ball);
                    break;
                }
                r = Some(0.5 * tried);
            }
        }
        if let Some(h) = pay.ended {
            return Err(h);
        }
    }
    pay.ended.map_or(Ok(out), Err)
}

/// The budget and the stop, and which of the two ended the proof: a proof that ends so is not one
/// that failed.
struct Pay<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    ended: Option<Halt>,
}

impl Pay<'_> {
    /// `n` units, before their work; `None` once the proof has ended.
    fn take(&mut self, n: u64) -> Option<()> {
        if self.ended.is_none() {
            if self.stop.check().is_err() {
                self.ended = Some(Halt::Cancelled);
            } else if self.budget.charge(n).is_err() {
                self.ended = Some(Halt::Exhausted);
            }
        }
        self.ended.is_none().then_some(())
    }
}

/// A face's one use of an edge: its pcurve, the parameters it runs over, and [`Joint::turns`].
type Trim<'a> = (&'a Curve2, (f64, f64), f64);

/// Each of `edges` as both faces use it, but those a face uses twice or over other parameters. Each
/// face's loops are walked once, whatever the number of edges; nothing is walked for none.
fn joints<'a>(
    edges: &[scx_brep::Edge<'a>],
    sides: [Side<'a>; 2],
    pay: &mut Pay<'_>,
) -> Option<Vec<Joint<'a>>> {
    if edges.is_empty() {
        return Some(Vec::new());
    }
    let [a, b] = sides;
    let (mut a, mut b) = (trims(edges, a.face, pay)?, trims(edges, b.face, pay)?);
    let joint = |edge: &scx_brep::Edge<'a>| {
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let span = (interval.min(), interval.max());
        let ((pa, on_a, x), (pb, on_b, y)) = (a.remove(&edge.id())??, b.remove(&edge.id())??);
        (on_a == span && on_b == span).then_some(Joint {
            edge: edge.id(),
            curve,
            span,
            pcurves: [pa, pb],
            turns: [x, y],
        })
    };
    Some(edges.iter().filter_map(joint).collect())
}

/// The use of each of `edges` in `face`'s loops; `None` for one used twice or by a point.
fn trims<'a>(
    edges: &[scx_brep::Edge<'a>],
    face: Face<'a>,
    pay: &mut Pay<'_>,
) -> Option<BTreeMap<EdgeId, Option<Trim<'a>>>> {
    let asked: BTreeSet<EdgeId> = edges.iter().map(|e| e.id()).collect();
    let mut found = BTreeMap::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        pay.take(1)?;
        let id = u.edge().id();
        if !asked.contains(&id) {
            continue;
        }
        let trim = match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let forward = u.sense() == Sense::Forward;
                let turn = if forward { 1.0 } else { -1.0 };
                Some((curve, (interval.min(), interval.max()), turn))
            }
            UseGeom::Point(_) => None,
        };
        found.entry(id).and_modify(|x| *x = None).or_insert(trim);
    }
    Some(found)
}

/// The sine of the angle between the faces at `t`, signed about the edge.
fn sine(j: &Joint<'_>, sides: [Side<'_>; 2], t: f64) -> Option<f64> {
    let [na, nb] = [0, 1].map(|k: usize| {
        let (s, p) = (sides.get(k)?, j.pcurves.get(k)?);
        let jet = s.surface.jet::<1>(p.point(t), [Approach::Above; 2]);
        let n = jet.get(1, 0)?.cross(jet.get(0, 1)?).normalized()?;
        Some(n.as_vec())
    });
    let along = middle(j.curve.enclose_jet_over(t, t).d[0]).normalized()?;
    let sine = na?.cross(nb?).dot(along.as_vec());
    sine.is_finite().then_some(sine)
}

fn middle(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}

/// The parameters inside the edge at which the faces are read as tangent (module doc).
fn places(j: &Joint<'_>, sides: [Side<'_>; 2], pay: &mut Pay<'_>) -> Option<Vec<f64>> {
    // one a reading, both ends among them
    pay.take(u64::from(READINGS) + 1)?;
    let (t0, t1) = j.span;
    let at = |i: u32| t0 + (t1 - t0) * f64::from(i) / f64::from(READINGS);
    let read = |t: f64| sine(j, sides, t);
    let all: Vec<Option<f64>> = (0..=READINGS).map(|i| read(at(i))).collect();
    // Smooth all along: no one place.
    if all.iter().flatten().all(|s| s.abs() < FLAT) {
        return Some(Vec::new());
    }
    let mut out = Vec::new();
    for (i, w) in (0u32..).zip(all.windows(2)) {
        let [Some(x), Some(y)] = *w else { continue };
        if x * y < 0.0 {
            pay.take(u64::from(READINGS))?;
            out.push(sign_change(read, x, (at(i), at(i + 1))));
        }
    }
    for (i, w) in (1u32..).zip(all.windows(3)) {
        let [Some(x), Some(y), Some(z)] = *w else {
            continue;
        };
        if y == 0.0 && x * z < 0.0 {
            out.push(at(i));
            continue;
        }
        let closes = x * y >= 0.0 && y * z >= 0.0 && y.abs() < x.abs() && y.abs() <= z.abs();
        if !closes {
            continue;
        }
        pay.take(2 * u64::from(READINGS) + 1)?;
        // The least angle between the two neighbours, by thirds.
        let (mut lo, mut hi) = (at(i - 1), at(i + 1));
        for _ in 0..READINGS {
            let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            match (read(p), read(q)) {
                (Some(a), Some(b)) if a.abs() <= b.abs() => hi = q,
                (Some(_), Some(_)) => lo = p,
                _ => break,
            }
        }
        let m = lo.midpoint(hi);
        if read(m).is_some_and(|s| s.abs() < FLAT) {
            out.push(m);
        }
    }
    Some(out)
}

/// Where between `lo` and `hi` the reading `read` leaves the sign of `x`, which it has at `lo`: by
/// [`READINGS`] readings at the most, so to a rounding of `hi - lo`, not of the place's own size.
fn sign_change(
    mut read: impl FnMut(f64) -> Option<f64>,
    x: f64,
    (mut lo, mut hi): (f64, f64),
) -> f64 {
    for _ in 0..READINGS {
        let m = lo.midpoint(hi);
        if !(lo < m && m < hi) {
            break;
        }
        match read(m) {
            Some(z) if z * x > 0.0 => lo = m,
            Some(_) => hi = m,
            None => break,
        }
    }
    hi
}

/// The least radius about `t`, by doubling, at which the crease has opened by [`OPENED`] to either
/// side; `None` where it does not inside the edge.
fn reach_at(
    j: &Joint<'_>,
    sides: [Side<'_>; 2],
    t: f64,
    allowed: f64,
    pay: &mut Pay<'_>,
) -> Option<f64> {
    let speed = middle(j.curve.enclose_jet_over(t, t).d[0]).length();
    let mut r = OPENED * allowed;
    loop {
        pay.take(2)?;
        let dt = r / speed;
        let (lo, hi) = (t - dt, t + dt);
        if !(dt > 0.0 && lo > j.span.0 && hi < j.span.1) {
            return None;
        }
        let least = sine(j, sides, lo)?.abs().min(sine(j, sides, hi)?.abs());
        if r * least >= OPENED * allowed {
            return Some(r);
        }
        r *= 2.0;
    }
}

/// The ball of radius `r` about the edge's point at `t`, where it is proved (module doc).
fn ball(
    j: &Joint<'_>,
    sides: [Side<'_>; 2],
    t: f64,
    r: f64,
    allowed: f64,
    pay: &mut Pay<'_>,
) -> Option<Ball> {
    let at = j.curve.point(t);
    let [pa, pb] = j.pcurves;
    let [a, b] = sides;
    let found = [
        near(j, a, (pa, j.turns[0]), (t, at, r), pay)?,
        near(j, b, (pb, j.turns[1]), (t, at, r), pay)?,
    ];
    held(j, sides.map(|s| s.surface), &found, (at, r), allowed, pay)?.then(|| Ball {
        at,
        r,
        feet: [pa.point(t), pb.point(t)],
    })
}

/// Whether every common point of the two faces' parts `found` in the ball of radius `r` about `at`
/// scores at most the allowance (module doc, the last step). `None` where an enclosure fails.
fn held(
    j: &Joint<'_>,
    [sa, sb]: [&Surface; 2],
    [a, b]: &[Near; 2],
    (at, r): (Point3, f64),
    allowed: f64,
    pay: &mut Pay<'_>,
) -> Option<bool> {
    let [pa, pb] = j.pcurves;
    // One stretch for both. Either image is followed over all of it, also where the other face alone
    // reaches: a cut there with a step is one no partial tells of.
    let w = (a.over.0.min(b.over.0), a.over.1.max(b.over.1));
    for (s, p) in [(sa, pa), (sb, pb)] {
        let along = uv_box(p.enclose_over(w.0, w.1))?;
        if !whole(s, along, pay) {
            return Some(false);
        }
    }
    let far = [at.x, at.y, at.z]
        .iter()
        .fold(0.0f64, |m, c| m.max(c.abs()))
        + r;
    let rounding = 64.0 * f64::EPSILON * (1.0 + far);
    let up = 1.0 + 16.0 * f64::EPSILON;
    let link = most(w, allowed, pay, |a, m, b| {
        apart([sa, sb], [pa, pb], (a, m, b))
    })?;
    let ea = most(w, allowed, pay, |a, m, b| off_curve(j, sa, pa, (a, m, b)))?;
    let eb = most(w, allowed, pay, |a, m, b| off_curve(j, sb, pb, (a, m, b)))?;
    let [link, ea, eb] = [link, ea, eb].map(|x| (x + rounding) * up);
    let tau = image_tangent(sb, pb, w.0, w.1)?;
    let ties = sided(
        tau,
        a.into,
        b.into,
        link,
        (Ivl::from(w.1) - Ivl::from(w.0)).hi,
    )?;
    let (ka, kb) = reach_of(&ties)?;
    let (na, nb) = (a.into.norm().hi, b.into.norm().hi);
    let depth = |k: f64, n: f64, e: f64| (Ivl::from(k) * Ivl::from(n) + Ivl::from(e)).hi * up;
    let need = |e: f64, n: f64| {
        let room = (Ivl::from(allowed / up) - Ivl::from(e)).lo;
        if room > 0.0 && n > 0.0 {
            (Ivl::from(room) / Ivl::from(n)).lo / up
        } else {
            0.0
        }
    };
    let near = depth(ka, na, ea).min(depth(kb, nb, eb)) <= allowed
        || ties.iter().any(|x| x.parts((need(ea, na), need(eb, nb))));
    Some(near)
}

/// Whether `s` has no step at a cut in the box `uv`: a closed net may.
fn whole(s: &Surface, uv: Extent2d, pay: &mut Pay<'_>) -> bool {
    !may_step(s) || over_cuts(s, uv, || pay.take(1)) == Some(0.0)
}

/// One face about the place: the edge's stretch `W` its part of the ball hangs on, and the enclosure
/// of the partial into the face.
struct Near {
    over: (f64, f64),
    into: Vec3<Ivl>,
}

/// Steps 1 to 4 of the proof on one face.
fn near(
    j: &Joint<'_>,
    side: Side<'_>,
    (pcurve, turn): (&Curve2, f64),
    (t, at, r): (f64, Point3, f64),
    pay: &mut Pay<'_>,
) -> Option<Near> {
    let surface = side.surface;
    let up = 1.0 + 16.0 * f64::EPSILON;
    pay.take(CELLS)?;
    let mut q = near_part(surface, side.uv, at, r * up)?;
    // Each look cuts the box about sixteen times down at the most.
    loop {
        pay.take(CELLS)?;
        let next = near_part(surface, q, at, r * up)?;
        let shrunk = next.x_length() + next.y_length() < 0.75 * (q.x_length() + q.y_length());
        q = next;
        if !shrunk {
            break;
        }
    }
    let foot = pcurve.point(t);
    let d = into_face(surface, pcurve, t)? * turn;
    let gq = g_of(q, d, 1.0);
    let g = |t: f64| Some(g_of(uv_box(pcurve.enclose_over(t, t))?, d, 1.0));
    let run = pcurve.enclose_jet_over(t, t).d[0];
    let rate = (run.x * Ivl::from(d.y) - run.y * Ivl::from(d.x))
        .mid()
        .abs();
    let mut half = (gq.hi - gq.lo) / rate;
    // The ends of the stretch stand past the box's range by a share of it.
    let over = loop {
        pay.take(1)?;
        let (lo, hi) = (t - half, t + half);
        if !(half > 0.0 && lo > j.span.0 && hi < j.span.1) {
            return None;
        }
        let (x, y) = (g(lo)?, g(hi)?);
        let (x, y) = if x.hi <= y.lo { (x, y) } else { (y, x) };
        let past = 0.0625 * (gq.hi - gq.lo);
        if x.hi < gq.lo - past && y.lo > gq.hi + past {
            break (lo, hi);
        }
        half *= 1.5;
    };
    // (2) `g` along the pcurve runs one way.
    let run = pcurve.enclose_jet_over(over.0, over.1).d[0];
    let rate = run.x * Ivl::from(d.y) - run.y * Ivl::from(d.x);
    if !(rate.lo > 0.0 || rate.hi < 0.0) {
        return None;
    }
    let hull = q.union(uv_box(pcurve.enclose_over(over.0, over.1))?);
    // (3) A point beyond the edge, and which side of the curve it is proved on.
    let step = 0.25 * (hull.x_length() + hull.y_length()) / (d.x.abs() + d.y.abs());
    let beyond = Point2::new(foot.x - step * d.x, foot.y - step * d.y);
    let h = hull.union(Extent2d::from_point(beyond)?);
    let gx = g_of(Extent2d::from_point(beyond)?, d, 1.0);
    if !(gx.lo >= gq.lo && gx.hi <= gq.hi) {
        return None;
    }
    let root = root_near(pcurve, d, gx, t, over, pay)?;
    let to = [
        Ivl::from(beyond.x) - Ivl::new(root.x_min(), root.x_max()),
        Ivl::from(beyond.y) - Ivl::new(root.y_min(), root.y_max()),
    ];
    if (to[0] * Ivl::from(d.x) + to[1] * Ivl::from(d.y)).hi >= 0.0 {
        return None;
    }
    if !alone(j, side, pcurve, over, (h, gq, d), pay)? {
        return None;
    }
    if side.face.cell_sides().side_of_point(beyond) != Some(UvSide::Outside) {
        return None;
    }
    // (4) A closed net may step at its cut, where no partial tells of it.
    if !whole(surface, hull, pay) {
        return None;
    }
    let into = tangent_over(surface, hull, Ivl::from(d.x), Ivl::from(d.y))?;
    Some(Near { over, into })
}

/// The pcurve's box over a stretch of `over` about `t` that holds the parameter at which its `g`
/// is `gx`.
fn root_near(
    pcurve: &Curve2,
    d: Vec2,
    gx: Ivl,
    t: f64,
    over: (f64, f64),
    pay: &mut Pay<'_>,
) -> Option<Extent2d> {
    let g = |t: f64| Some(g_of(uv_box(pcurve.enclose_over(t, t))?, d, 1.0));
    let mut half = 1e-6 * (over.1 - over.0);
    loop {
        pay.take(1)?;
        let (lo, hi) = ((t - half).max(over.0), (t + half).min(over.1));
        let (x, y) = (g(lo)?, g(hi)?);
        if (x.hi < gx.lo && gx.hi < y.lo) || (y.hi < gx.lo && gx.hi < x.lo) {
            return uv_box(pcurve.enclose_over(lo, hi));
        }
        if lo == over.0 && hi == over.1 {
            return None;
        }
        half *= 4.0;
    }
}

/// The chart's direction whose image leaves the edge squarely at `t`, to the left of the pcurve, of
/// unit length in space. Point readings: every claim about it is
/// proved.
fn into_face(surface: &Surface, pcurve: &Curve2, t: f64) -> Option<Vec2> {
    let jet = surface.jet::<1>(pcurve.point(t), [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let run = pcurve.enclose_jet_over(t, t).d[0];
    let along = su * run.x.mid() + sv * run.y.mid();
    let across = su.cross(sv).cross(along);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    let (ru, rv) = (su.dot(across), sv.dot(across));
    let d = Vec2::new((g * ru - f * rv) / det, (e * rv - f * ru) / det);
    let len = (su * d.x + sv * d.y).length();
    let d = Vec2::new(d.x / len, d.y / len);
    (d.x.is_finite() && d.y.is_finite()).then_some(d)
}

/// Whether no boundary of the face but the edge's own over `over` meets `h` in the range `gq` of `g`
/// (module doc, 3); `None` where the budget runs out or an enclosure fails.
fn alone(
    j: &Joint<'_>,
    side: Side<'_>,
    pcurve: &Curve2,
    over: (f64, f64),
    (h, gq, d): (Extent2d, Ivl, Vec2),
    pay: &mut Pay<'_>,
) -> Option<bool> {
    let dom = side.surface.domain();
    let periods = [dom.u.period(), dom.v.period()];
    let off = |b: Extent2d| {
        let g = g_of(b, d, 1.0);
        b.are_disjoint(&h, 0.0) || g.hi < gq.lo || g.lo > gq.hi
    };
    // Every copy of `b` a whole number of periods away that comes near is off, and `b` itself unless
    // it is `own`. The moves of a box over many periods are paid, a unit a block.
    let mut moves = 0_u64;
    let mut clear = |b: Extent2d, own: bool, pay: &mut Pay<'_>| {
        if !own && !off(b) {
            return Some(false);
        }
        let mut go = || {
            moves += 1;
            !moves.is_multiple_of(BLOCK) || pay.take(1).is_some()
        };
        match each_lift(b, h, periods, &mut go, |b, _| off(*b)) {
            Lifts::All => Some(true),
            Lifts::Failed => Some(false),
            Lifts::Ended | Lifts::Refused => None,
        }
    };
    let mut todo: Vec<(&Curve2, f64, f64, bool)> = vec![
        (pcurve, j.span.0, over.0, false),
        (pcurve, over.0, over.1, true),
        (pcurve, over.1, j.span.1, false),
    ];
    for l in side.face.loops() {
        let mut ends = Vec::new();
        for u in l.uses() {
            pay.take(1)?;
            ends.push(use_ends(u));
        }
        for (k, [_, end]) in ends.iter().enumerate() {
            let [start, _] = *ends.get((k + 1) % ends.len())?;
            if !clear(uv_box(*end)?.union(uv_box(start)?), false, pay)? {
                return Some(false);
            }
        }
        for u in l.uses() {
            match u.geom() {
                UseGeom::Point(p) => {
                    if !clear(Extent2d::from_point(*p)?, false, pay)? {
                        return Some(false);
                    }
                }
                UseGeom::Pcurve { curve, interval } if u.edge().id() != j.edge => {
                    todo.push((curve, interval.min(), interval.max(), false));
                }
                UseGeom::Pcurve { .. } => {}
            }
        }
    }
    let mut read = 0;
    while let Some((c, x, y, own)) = todo.pop() {
        read += 1;
        if read > MOST {
            return Some(false);
        }
        pay.take(1)?;
        if clear(uv_box(c.enclose_over(x, y))?, own, pay)? {
            continue;
        }
        let m = x.midpoint(y);
        if !(x < m && m < y) {
            return Some(false);
        }
        todo.extend([(c, x, m, own), (c, m, y, own)]);
    }
    Some(true)
}

/// The most of a gap over the stretch `w`: `gap` gives it at the middle `m` of `[a, b]` and how much
/// more it may be over the piece, which is halved until that is within [`SLACK`] of the allowance.
/// `None` where it is past the allowance at one place already, or the budget runs out.
fn most(
    (w0, w1): (f64, f64),
    allowed: f64,
    pay: &mut Pay<'_>,
    gap: impl Fn(f64, f64, f64) -> Option<(f64, f64)>,
) -> Option<f64> {
    let mut worst = 0.0f64;
    let mut todo = vec![(w0, w1)];
    while let Some((a, b)) = todo.pop() {
        pay.take(1)?;
        let m = a.midpoint(b);
        let (at, more) = gap(a, m, b)?;
        if at > allowed || !(a < m && m < b) {
            return None;
        }
        if more <= SLACK * allowed {
            worst = worst.max((Ivl::from(at) + Ivl::from(more)).hi);
        } else {
            todo.extend([(a, m), (m, b)]);
        }
    }
    Some(worst)
}

/// How far the two images lie apart at one parameter of `[a, b]`, as [`most`] reads it.
fn apart(
    [sa, sb]: [&Surface; 2],
    [pa, pb]: [&Curve2; 2],
    (a, m, b): (f64, f64, f64),
) -> Option<(f64, f64)> {
    let gap = upper_norm(image_at(sa, pa, m)? - image_at(sb, pb, m)?)?;
    let slope = image_tangent(sa, pa, a, b)? - image_tangent(sb, pb, a, b)?;
    Some((gap, variation(a, m, b, slope)?))
}

/// How far the image of the pcurve over `[a, b]` lies from the edge's curve, as [`most`] reads it.
///
/// With `T` the edge's unit direction at the middle and `c` its speed there, let the image be off
/// the edge's point `C(t)` by `x`, and `x . T = k`. The point `C(t + k / c)` is off `C(t)` by
/// `(k / c) C'`, `C'` in its enclosure over the parameters between, so off the image by no more than
/// `|x - k T| + |k| |T - C' / c|`.
fn off_curve(
    j: &Joint<'_>,
    s: &Surface,
    p: &Curve2,
    (a, m, b): (f64, f64, f64),
) -> Option<(f64, f64)> {
    let dir = middle(j.curve.enclose_jet_over(m, m).d[0]);
    let c = dir.length();
    let dir = (dir / c).map(Ivl::from);
    let gap = image_at(s, p, m)? - j.curve.point_over(Ivl::from(m)).to_vec();
    let slope = image_tangent(s, p, a, b)? - j.curve.enclose_jet_over(a, b).d[0];
    // `dir` is of unit length to its rounding, which these few parts in 1e16 hold.
    let up = 1.0 + 16.0 * f64::EPSILON;
    let at = upper_norm(gap.cross(dir))? * up;
    let across = variation(a, m, b, slope.cross(dir))? * up;
    let half = (Ivl::from(b) - Ivl::from(a)).hi;
    let k = (gap.dot(dir).mag() + slope.dot(dir).mag() * half) * up;
    let by = 2.0 * k / c;
    let (lo, hi) = (a - by, b + by);
    if !(lo >= j.span.0 && hi <= j.span.1) {
        return None;
    }
    let speed = j.curve.enclose_jet_over(lo, hi).d[0];
    let turn = upper_norm(dir - speed.map(|x| x.div_ulp(Ivl::from(c))))?;
    Some((at, (across + k * turn) * up))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Line, Line2};
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Plane;

    use super::*;

    /// How far out the parts lie: a net is taken as closed over a gap measured against its size.
    const FAR: f64 = 1e6;

    /// A square tube on the plane `z = FAR`, closed along `u` with its cut at `x = 0`, in the middle of
    /// the side from (-1, 0) to (1, 0); its first row stands `gap` beside its last.
    fn tube(gap: f64) -> Surface {
        let round = [
            [0.0, gap],
            [1.0, 0.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let rows = round
            .iter()
            .flat_map(|&[x, y]| [[x, y, FAR], [x, y, FAR + 1.0]]);
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap_or_else(|_| unreachable!());
        let net = NurbsSurface::new(
            knots(&[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]),
            knots(&[0.0, 0.0, 1.0, 1.0]),
            Net::new(6, 2, rows.collect()).unwrap_or_else(|_| unreachable!()),
            None,
        )
        .and_then(|n| n.with_period(ParamAxis::U))
        .unwrap_or_else(|e| unreachable!("{e:?}"));
        Surface::Nurbs(Arc::new(net))
    }

    /// Row PF12572, review: the tube goes up from the edge along the x axis and a plane goes down.
    /// The tube's part of the ball hangs on a stretch short of its cut, the plane's on one past it,
    /// and a common point may lie on that. A cut with a step in the added part leaves the ball
    /// unproved, whichever face comes first; one with no step does not, nor a step that neither
    /// stretch reaches.
    #[test]
    fn a_step_in_the_stretch_of_the_other_face_alone_leaves_the_ball_unproved() {
        let line = Line::new(Point3::new(-0.5, 0.0, FAR), Vec3::X);
        let edge = Curve::Line(line.unwrap_or_else(|_| unreachable!()));
        let along = |u: f64| {
            let line = Line2::new(Point2::new(u, 0.0), Vec2::new(1.0, 0.0));
            Curve2::Line(line.unwrap_or_else(|_| unreachable!()))
        };
        // The cut at u = 5 is at t = 0.5.
        let (on_tube, on_plane) = (along(4.5), along(-0.5));
        let frame = Frame::new(Point3::new(0.0, 0.0, FAR), -Vec3::Y, Vec3::X);
        let plane = Surface::Plane(Plane::new(frame.unwrap_or_else(|| unreachable!())));
        let up = |z: f64| Vec3::new(0.0, 0.0, z).map(Ivl::from);
        for (gap, reach, proved) in [
            (4.95e-6, 0.7, false),
            (0.0, 0.7, true),
            (4.95e-6, 0.48, true),
        ] {
            let tube = tube(gap);
            for swap in [false, true] {
                let mut found = [
                    Near {
                        over: (0.3, 0.45),
                        into: up(1.0),
                    },
                    Near {
                        over: (0.35, reach),
                        into: up(-1.0),
                    },
                ];
                let (mut on, mut pcurves) = ([&tube, &plane], [&on_tube, &on_plane]);
                if swap {
                    found.reverse();
                    on.reverse();
                    pcurves.reverse();
                }
                let j = Joint {
                    edge: EdgeId::from_raw(0),
                    curve: &edge,
                    span: (0.0, 1.0),
                    pcurves,
                    turns: [1.0, -1.0],
                };
                let pay = &mut Pay {
                    budget: &mut Budget::unlimited(),
                    stop: &Stop::new(),
                    ended: None,
                };
                let at = edge.point(0.4);
                let got = held(&j, on, &found, (at, 0.05), 1e-5, pay);
                assert_eq!(got, Some(proved), "{gap:e} {reach} {swap}");
            }
        }
    }

    /// A place next to zero is found in a bounded number of readings.
    #[test]
    fn a_sign_change_beside_zero_takes_no_more_readings_than_paid() {
        let place = 1e-60;
        let mut asked = 0;
        let read = |t: f64| {
            asked += 1;
            Some(t - place)
        };
        let t = sign_change(read, -1.0, (0.0, 1.0 / 64.0));
        assert!(asked <= READINGS, "{asked}");
        assert!((t - place).abs() < 1e-16, "{t:e}");
    }
}
