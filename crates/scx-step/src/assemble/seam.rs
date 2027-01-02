// Written for solidcorex. Apache-2.0.
//! The two passes that take the exporter shapes the model needs completed (74 §62): an edge
//! through a pole of its face's sphere or cone is split there, and a face on a periodic
//! surface that the file leaves without a seam is given one.
//!
//! The kernel keeps every loop closed in uv (07 §3 rule 5); ISO 10303-42 asks no seam of an
//! `ADVANCED_FACE`, and allows a `VERTEX_LOOP` bound. So the read completes the topology:
//!
//! - **Poles.** Each edge of a face on a sphere or a cone whose closed-form pcurve refuses
//!   with [`PcurveError::CrossesPole`] inside its interval is split there, in every face
//!   that uses it (the pieces keep the file's entity); the writer's collapsed edge then
//!   joins the pieces at the pole.
//! - **Seams.** On a face with no edge used twice, each loop's pcurves are lifted into one
//!   chain about the surface's natural normal and its turns counted per periodic direction.
//!   A sphere bounded by points alone, or by points at its poles and loops that wind round
//!   nothing (holes), is given a meridian from pole to pole clear of them; one loop that
//!   winds once round a sphere's or a cone's axis is joined to the pole on the face's side;
//!   two loops that wind once each, opposite ways in one direction, are joined to each
//!   other along an iso line (split at the crossing where the second has no vertex there).
//!   A ring torus face with no bounds at all is the whole torus and gets both its seams.
//!   The seam is an edge of the face's entity that is not the file's. Any other shape waits
//!   ([`Waits::Seamless`]).
//! - **Points.** A `VERTEX_LOOP` at a pole is taken by the seam that ends there. One anywhere
//!   else, on any surface, is where something touches the inside of the face: it stays a loop
//!   of its own ([`Assembler::point_loops`]). One that fits neither waits
//!   ([`Waits::VertexLoop`]).
//! - **Loops through a pole.** Beside a loop that winds round the axis, a hole with a corner at
//!   the pole (a notch that ends at a cone's tip) is taken into the seam's loop there
//!   ([`Assembler::through_pole`]).

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeMap;

use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, ShellId, VertexId, VertexRecord};
use scx_curve::arcs::Arcs;
use scx_curve::{ChartKind, Circle, Curve, Curve2, Ellipse, Line, OnChart};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};
use scx_surface::{
    Closest, Definition, Generator, PcurveError, Pole, Revolution, Sphere, Surface, pcurve_of,
};
use std::sync::Arc;

use super::{Assembler, EdgeIn, Result, reversed};
use crate::import::{BuildError, Waits};
use about::{
    Blocked, Meet, Meets, Perpendicular, Piece, meets, overlap, overlapping_pairs, padded, turns,
    winds,
};

use outside::Outside;
use spline_outside::OnSpline;

pub(super) use beside::Neighbours;

mod about;
pub(crate) mod apple;
mod bands;
mod beside;
mod borne;
mod folded;
mod inside_out;
mod joined;
mod looks_in;
mod lunes;
mod near;
mod outside;
mod round_slit;
mod short_of_pole;
mod slit;
mod sphere_run;
mod spline_outside;
mod tips;
mod told;

/// Where `edge` passes within `reach` of one of `poles` of `surface` (a sphere's poles or a
/// cone's apex) inside its interval, more than `eps` in from each end, with both its ends
/// farther than `reach` from that pole: the edge's own nearest point to the pole, by the
/// curve's closed-form inversion, and the pole (the pin's `Assembler::through_at`,
/// `assembly/seams.rs`, which finds it by golden-section search within the file's
/// tolerance, here the allowance; its `axis()` gives a cone's apex as a pole as it does a
/// sphere's two, row PF3678). An end within `reach` of the pole is the edge ending there,
/// never a pass through it.
///
/// The distance is read on the face ([`on_face`]): from the pole to the foot on the
/// surface of the edge's point. The edge's stand-off from the surface is its own gap,
/// measured and recorded by the gaps step; counted here as well, a rim a hair off its
/// sphere and a hair off its plane through the poles (PF3603: `3.3e-5` and `3.4e-5` at an
/// allowance of `4.7e-5`) would be read as missing a pole that its projection onto the face
/// passes, and its pcurve would have to turn half a period at the pole between two
/// vertices.
fn through_pole(
    edge: &EdgeIn,
    surface: &Surface,
    poles: &[Point3],
    reach: f64,
    eps: f64,
) -> Option<(f64, Point3)> {
    let (lo, hi) = (edge.interval.min(), edge.interval.max());
    poles.iter().find_map(|&q| {
        let Ok(Inversion::Inside(foot)) = edge.curve.invert(q, Some(&edge.interval)) else {
            return None;
        };
        let from = |t: f64| on_face(surface, edge.curve.point(t), q);
        let inside = foot.at > lo + eps && foot.at < hi - eps;
        (inside && from(foot.at) <= reach && from(lo) > reach && from(hi) > reach)
            .then_some((foot.at, q))
    })
}

/// The distance from `q`, a point of `surface`, to the surface's nearest point to `p` (its
/// one foot, in closed form): on a sphere, from `p` itself at the centre, where every point
/// is a foot; on a cone, from the circle of feet at their `v` for `p` on the axis inside the
/// opening (the apex itself past it, PF3678). Any other surface: from `p`.
fn on_face(surface: &Surface, p: Point3, q: Point3) -> f64 {
    match surface {
        Surface::Sphere(sphere) => match sphere.closest(p) {
            Closest::One(f) => (f.point - q).length(),
            _ => (p - q).length(),
        },
        Surface::Cone(cone) => match cone.closest(p) {
            Closest::One(f) => (f.point - q).length(),
            Closest::AlongU { v, .. } => (cone.point(Point2::new(0.0, v)) - q).length(),
            _ => (p - q).length(),
        },
        _ => (p - q).length(),
    }
}

/// The most splits at poles one face makes: a curve meets a sphere's axis at most twice a
/// turn, so a few turns' worth; past it the writer refuses with its cause.
const MAX_SPLITS: usize = 8;
/// The largest distance of a vertex from its surface a seam's start is moved across (the
/// pin's `MAX_TOLERANCE`, the largest tolerance its record takes), in mm.
const MAX_TOLERANCE: f64 = 1.0;
/// Steps per use in a lifted chain (the pin's `SAMPLES`, `assembly::seams`).
const STEPS: usize = 16;
/// The most rulings a band's seam through its other loops tries (the pin's 100).
const MAX_RULINGS: usize = 100;

fn co(p: Point2, k: usize) -> f64 {
    if k == 0 { p.x } else { p.y }
}

fn with(p: Point2, k: usize, c: f64) -> Point2 {
    if k == 0 {
        Point2 { x: c, y: p.y }
    } else {
        Point2 { x: p.x, y: c }
    }
}

/// The turn of a procedural revolution's `u` (`scx_surface`'s `TURN`: one period of `u` is a
/// whole turn, in quarter arcs).
const TURN: Arcs = Arcs::turn(1.0);

/// A direction this close to square (as the cosine of the angle) or two lengths this close
/// (relative) are taken as exactly so: rounding of the numbers, not a shape (as the reader's
/// `swept::FLAT`).
const FLAT: f64 = 16.0 * f64::EPSILON;

/// The surface's poles (a sphere's two, a cone's apex, a horn torus's one, each end in `v` of
/// a NURBS surface closed round `u` that is one point, and each end of a revolution's
/// generator on its axis).
fn poles(surface: &Surface) -> Vec<Pole> {
    match surface {
        Surface::Sphere(s) => s.poles().to_vec(),
        Surface::Cone(c) => vec![c.pole()],
        Surface::Torus(t) => t.pole().into_iter().collect(),
        Surface::Nurbs(n) => nurbs_poles(n),
        Surface::Procedural(_) => revolution(surface).map_or_else(Vec::new, Revolution::poles),
        _ => Vec::new(),
    }
}

/// Whether `surface` closes at two poles, of a spline whichever parameter goes round: [`poles`]
/// names those of one closed round `u`, and one closed round `v` is asked at its sides in `u`,
/// as [`Assembler::seam_face`] asks before it exchanges the two.
fn closed_at_two_poles(surface: &Surface) -> bool {
    match surface {
        Surface::Nurbs(n) => spline_ends(n).is_some(),
        _ => poles(surface).len() > 1,
    }
}

/// The two poles the spline `n` closes at, whichever parameter goes round: asked at its sides, with
/// no exchange of the two. `None` for a spline closed both ways or neither, or open at a side.
fn spline_ends(n: &NurbsSurface<3>) -> Option<[Point3; 2]> {
    let round = |axis| n.period(axis).is_some();
    let sides = match [ParamAxis::U, ParamAxis::V].map(round) {
        [true, false] => [Boundary::VMin, Boundary::VMax],
        [false, true] => [Boundary::UMin, Boundary::UMax],
        _ => return None,
    };
    let [south, north] = sides.map(|side| pole_of_side(n, side));
    Some([south?.point, north?.point])
}

/// The procedural revolution `surface` is (the pin's placed revolution, `Kind::Revolved`).
fn revolution(surface: &Surface) -> Option<&Revolution> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(r),
            _ => None,
        },
        _ => None,
    }
}

/// `(cos, sin)` of the turn at `u`: exact on a quarter line (`4 u` whole), where a
/// revolution's seams lie, so a meridian there is its generator turned without rounding.
fn turn_at(u: f64) -> (f64, f64) {
    let q = 4.0 * u;
    if q == q.round() && q.is_finite() {
        match (q as i64).rem_euclid(4) {
            0 => (1.0, 0.0),
            1 => (0.0, 1.0),
            2 => (-1.0, 0.0),
            _ => (0.0, -1.0),
        }
    } else {
        TURN.trig::<0>(u, Approach::Above).value
    }
}

/// The meridian of revolution `r` at `u` from `v0` to `v1` (the pin's `meridian` and
/// `turned`): its generator turned about the axis by the turn at `u` ([`turn_at`]),
/// on the generator's own parameter (a conic's angle, the turn parameter's angle), run the
/// other way ([`Curve::reversed`]) where `v1` is below `v0`. A NURBS generator's control
/// points are turned (its weights kept), a line's point and direction, a conic's centre and
/// semi-diameters (square ones only: a circle or an ellipse in its own axes).
fn meridian(r: &Revolution, u: f64, v0: f64, v1: f64) -> Option<(Curve, Extent1d)> {
    let (c, s) = turn_at(u);
    let (o, z) = (r.origin(), r.axis().as_vec());
    let turn = |w: Vec3| {
        let rw = w - z * w.dot(z);
        w + rw * (c - 1.0) + z.cross(rw) * s
    };
    let at = |p: Point3| o + turn(p - o);
    let (curve, t0, t1) = match r.generator() {
        Generator::Nurbs(n) => {
            let pts = n
                .points()
                .iter()
                .map(|q| {
                    let p = at(Point3::new(q[0], q[1], q[2]));
                    [p.x, p.y, p.z]
                })
                .collect();
            let m = NurbsCurve::new(
                n.knot_vector().clone(),
                pts,
                n.weights().map(<[f64]>::to_vec),
            )
            .ok()?;
            (Curve::Nurbs(Arc::new(m)), v0, v1)
        }
        Generator::Line { origin, direction } => (
            Curve::Line(Line::new(at(origin), turn(direction)).ok()?),
            v0,
            v1,
        ),
        Generator::Conic { origin, a, b } => {
            let (a, b) = (turn(a), turn(b));
            let (la, lb) = (a.length(), b.length());
            if a.dot(b).abs() > FLAT * la * lb {
                return None;
            }
            let frame = Frame::new(at(origin), a.cross(b), a)?;
            let k = if (la - lb).abs() <= FLAT * la.max(lb) {
                Curve::Circle(Circle::new(frame, Length::from_mm(la), Sense::Forward).ok()?)
            } else {
                Curve::Ellipse(
                    Ellipse::new(
                        frame,
                        Length::from_mm(la),
                        Length::from_mm(lb),
                        Sense::Forward,
                    )
                    .ok()?,
                )
            };
            (k, TURN.angle(v0), TURN.angle(v1))
        }
        _ => return None,
    };
    if t0 < t1 {
        Some((curve, Extent1d::new(t0, t1)?))
    } else {
        Some((curve.reversed(), Extent1d::new(-t0, -t1)?))
    }
}

/// The poles of a NURBS surface closed round `u` (the pin's `spline_axis_in` pole: an end of
/// the other parameter where the surface's points across the closed one are one point): each
/// end in `v` whose side is a pole by [`pole_of_side`]. A surface closed round `v` only has
/// its poles at ends in `u`, which [`Pole`] (a `v`) cannot name: none here ([`Assembler::seam_face`]
/// reads it with u and v exchanged).
fn nurbs_poles(n: &NurbsSurface<3>) -> Vec<Pole> {
    nurbs_sides(n)
        .filter_map(|(side, v)| pole_of_side(n, side).map(|q| Pole { v, point: q.point }))
        .collect()
}

/// The sides of a NURBS surface closed round `u` alone that [`nurbs_poles`] asks, with their
/// `v`; none for any other.
fn nurbs_sides(n: &NurbsSurface<3>) -> impl Iterator<Item = (Boundary, f64)> {
    let closed = n.period(ParamAxis::U).is_some() && n.period(ParamAxis::V).is_none();
    let (lo, hi) = n.knot_vector(ParamAxis::V).ends();
    [(Boundary::VMin, lo), (Boundary::VMax, hi)]
        .into_iter()
        .filter(move |_| closed)
}

/// A side of a NURBS surface that is a pole ([`pole_of_side`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct SidePole {
    point: Point3,
    /// [`Owed::SplinePoleSampled`] where the side was taken as a pole from samples.
    owed: Option<Owed>,
}

/// The iso-line `side` is: a point of it, and the parameters it runs over.
fn side_line(n: &NurbsSurface<3>, side: Boundary) -> ([f64; 2], [f64; 2]) {
    let (lo, hi) = (n.domain().min(), n.domain().max());
    match side {
        Boundary::UMin => ([lo.x, lo.y], [lo.y, hi.y]),
        Boundary::UMax => ([hi.x, lo.y], [lo.y, hi.y]),
        Boundary::VMin => ([lo.x, lo.y], [lo.x, hi.x]),
        Boundary::VMax => ([lo.x, hi.y], [lo.x, hi.x]),
    }
}

/// The point the natural boundary `side` of a NURBS surface closes to, when it is a pole as
/// the pin's `spline_axis_in` reads one (#26121): `p`, the side's point at the start of its
/// own parameter, with the whole side within `1e-9 (1 + |p|)` mm of it (the pin's reach, a
/// relative rounding allowance of the reader, not a tolerance of the body).
///
/// Certified first ([`NurbsSurface::iso_reach`]: a whole clamped side by its control row as
/// written, else each Bézier piece of the side in its control points' hull, inside the ball
/// by their rounding), so a side one point to rounding is one, and so is a side an exporter
/// wrote a hair apart; a certified excursion (a degree-one side's control point outside) is
/// none. Where the enclosure is open (a hull reaching past a side that is itself inside),
/// the pin's one route reads seven points at the side's eighths: within the reach, the side
/// is a pole owing [`Owed::SplinePoleSampled`] (not a retry: the certified read did not
/// decide, so it is the read).
fn pole_of_side(n: &NurbsSurface<3>, side: Boundary) -> Option<SidePole> {
    let (uv, range) = side_line(n, side);
    let p = n.point(uv, [Approach::Above; 2]).ok()?;
    let point = Point3::from(p);
    // The pin's `1e-9 (1 + |p|)` (`assembly::seams::spline_axis_in`).
    let reach = 1e-9 * (1.0 + point.to_vec().length());
    // A side whose enclosure is refused (a point whose rounding is unbounded) is no pole, as a
    // side nothing proves is none ([`Surface::collapsed_side`]).
    let owed = match n.iso_reach(side.along(), uv, range, p, reach).ok()? {
        Some(true) => None,
        Some(false) => return None,
        None => {
            // The pin's eighths (`spline_axis_in`'s `pole`, where `iso_reach` is open).
            let at = |t: f64| match side.along() {
                ParamAxis::U => [t, uv[1]],
                ParamAxis::V => [uv[0], t],
            };
            let (s0, s1) = (range[0], range[1]);
            let within = (1..8u32)
                .filter_map(|k| {
                    n.point(
                        at(s0 + (s1 - s0) * f64::from(k) / 8.0),
                        [Approach::Above; 2],
                    )
                    .ok()
                })
                .map(|q| Point3::from(q).distance(point))
                .fold(0.0, f64::max)
                <= reach;
            if !within {
                return None;
            }
            Some(Owed::SplinePoleSampled)
        }
    };
    Some(SidePole { point, owed })
}

/// [`Owed::SplinePoleSampled`] where a pole of `surface` that [`poles`] names was read from
/// samples ([`pole_of_side`]): every edge built to such a pole owes it.
fn pole_owed(surface: &Surface) -> Option<Owed> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    nurbs_sides(n).find_map(|(side, _)| pole_of_side(n, side).and_then(|q| q.owed))
}

/// One use of a loop, its pcurve sampled and lifted into the loop's chain.
struct Use {
    edge: EdgeId,
    /// The vertex it leaves.
    start: VertexId,
    /// The pcurve: the closed form, or on a NURBS surface with none ([`Self::exact`] false)
    /// the polyline through the feet of the samples ([`feet`]).
    pc: Curve2,
    /// Whether `pc` is the closed form; else a point between samples is refined by
    /// [`Assembler::foot_crossing`].
    exact: bool,
    /// The whole periods added to the pcurve to continue the chain.
    shift: Vec2,
    /// The curve's parameters at the samples, in the use's direction.
    ts: Vec<f64>,
    /// The lifted samples.
    pts: Vec<Point2>,
}

impl Use {
    fn first(&self) -> Option<Point2> {
        self.pts.first().copied()
    }

    fn at(&self, t: f64) -> Point2 {
        self.pc.point(t) + self.shift
    }

    /// Whether its crossings of an iso line in each periodic direction of `pers` are read
    /// from the closed form ([`turns_of`]), not from its samples.
    fn closed(&self, pers: [Option<f64>; 2]) -> bool {
        let (Some(&first), Some(&last)) = (self.ts.first(), self.ts.last()) else {
            return false;
        };
        let (lo, hi) = (first.min(last), first.max(last));
        self.exact
            && (0..2).all(|k| {
                pers.get(k).copied().flatten().is_none() || turns_of(&self.pc, k, lo, hi).is_some()
            })
    }
}

/// A loop as one lifted chain.
struct Lifted {
    uses: Vec<Use>,
    /// Whole turns in `u` and in `v` (zero for a loop through a pole, where `u` jumps).
    turns: [i64; 2],
}

/// A seam to add: from `va` (a vertex of loop `a`, when there is one) to `vb` (a vertex of
/// loop `b`, or a pole).
struct Seam {
    a: Option<usize>,
    va: VertexId,
    b: Option<usize>,
    vb: VertexId,
    curve: Curve,
    interval: Extent1d,
    /// The proof owed where the seam was placed from sampled pcurves.
    owed: Option<Owed>,
}

/// The seam's curve from `p0` to `p1` on `surface`, along an iso line: a ruling of a cylinder
/// or a cone, the surface's own iso curve on a NURBS surface ([`nurbs_seam`]), otherwise the
/// circle through the ends and the iso line's middle.
pub(super) fn seam_curve(surface: &Surface, p0: Point2, p1: Point2) -> Option<(Curve, Extent1d)> {
    if let Surface::Nurbs(n) = surface {
        return nurbs_seam(n, p0, p1);
    }
    if let Some(r) = revolution(surface) {
        // Along `v` only: a revolution's seams are its meridians.
        return (p0.x == p1.x && p0.y != p1.y)
            .then(|| meridian(r, p0.x, p0.y, p1.y))
            .flatten();
    }
    let (a, z) = (surface.point(p0), surface.point(p1));
    if let Surface::Cylinder(_) | Surface::Cone(_) = surface {
        let line = Line::through(a, z).ok()?;
        return Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?));
    }
    let m = surface.point(Point2 {
        x: 0.5 * (p0.x + p1.x),
        y: 0.5 * (p0.y + p1.y),
    });
    // A sphere's meridian is centred on the sphere's own centre: the circle through three
    // points of a short seam (one near a pole) is not, and ends a hair past the pole.
    let c = if let Surface::Sphere(s) = surface {
        s.frame().origin()
    } else {
        let (u, v) = (m - a, z - a);
        let w = u.cross(v);
        let ww = w.dot(w);
        if ww.is_nan() || ww <= f64::MIN_POSITIVE {
            return None;
        }
        a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) / (2.0 * ww)
    };
    let x = a - c;
    let frame = Frame::new(c, x.cross(m - c), x)?;
    let circle = Circle::new(frame, Length::from_mm(x.length()), Sense::Forward).ok()?;
    let angle = |p: Point3| {
        let d = p - c;
        fmath::atan2(d.dot(frame.y().as_vec()), d.dot(frame.x().as_vec()))
            .rem_euclid(core::f64::consts::TAU)
    };
    let (tm, tz) = (angle(m), angle(z));
    (tm > 0.0 && tz > tm)
        .then(|| Extent1d::new(0.0, tz))
        .flatten()
        .map(|iv| (Curve::Circle(circle), iv))
}

/// What lifting a loop by its feet spends: the build's budget and the caller's stop.
pub(super) struct Work<'w> {
    pub(super) budget: &'w mut Budget,
    pub(super) stop: &'w Stop,
    /// What [`Assembler::crossing`] found of the pairs of faces it was asked about.
    crossed: BTreeMap<(usize, usize), [bool; 2]>,
    /// What [`Assembler::all_right`] found of the faces it was asked about.
    right: BTreeMap<usize, bool>,
    /// How often the stop was looked at, and the look before which a test has it set.
    #[cfg(test)]
    pub(super) looks: (usize, Option<usize>),
    /// How much was gone through at each place, and the step at one before which a test has the stop
    /// set.
    #[cfg(test)]
    walked: (BTreeMap<Walk, usize>, Option<(Walk, usize)>),
}

/// The places [`Work::walks`] counts.
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Walk {
    /// The loops a slit of a spline is held against, for each slit.
    Loops,
    /// The uses of a spline's rims, read to keep a seam clear of them.
    Rims,
    /// The points of a face's `VERTEX_LOOP`s.
    Points,
    /// The uses of a face's slits, whose edges are counted in the body.
    Mine,
    /// The same uses, asked for their count.
    Counted,
    /// The ends of edges run on to a pole.
    Moves,
}

/// The most uses of a loop that are gone through between two looks at the stop.
const BLOCK: usize = 4096;

/// The steps of a walk that is paid for already, or costs next to nothing: it looks at the stop
/// before the first and then before every [`BLOCK`].
#[derive(Default)]
struct Steps(usize);

impl Steps {
    /// Before the next step: `pay` is asked for no units, which looks at the stop alone.
    fn next(&mut self, pay: &mut impl FnMut(usize) -> Result<()>) -> Result<()> {
        if self.0.is_multiple_of(BLOCK) {
            pay(0)?;
        }
        self.0 += 1;
        Ok(())
    }
}

impl<'w> Work<'w> {
    pub(super) fn new(budget: &'w mut Budget, stop: &'w Stop) -> Self {
        Self {
            budget,
            stop,
            crossed: BTreeMap::new(),
            right: BTreeMap::new(),
            #[cfg(test)]
            looks: (0, None),
            #[cfg(test)]
            walked: (BTreeMap::new(), None),
        }
    }

    /// Counts one step at `walk`, for the tests.
    #[cfg(test)]
    fn walks(&mut self, walk: Walk) {
        let steps = self.walked.0.entry(walk).or_default();
        *steps += 1;
        if self.walked.1 == Some((walk, *steps)) {
            self.stop.set();
        }
    }

    /// Forgets what was found of the faces, whose rims have changed.
    fn forget(&mut self) {
        self.crossed.clear();
        self.right.clear();
    }

    /// Charge `n` units to the budget, after a check of the stop: [`BuildError::Cancelled`]
    /// where it is set, [`BuildError::Exhausted`] where the budget runs out.
    pub(super) fn charge(&mut self, n: usize) -> Result<()> {
        #[cfg(test)]
        {
            self.looks.0 += 1;
            if self.looks.1 == Some(self.looks.0) {
                self.stop.set();
            }
        }
        self.stop.check().map_err(|_| BuildError::Cancelled)?;
        self.budget
            .charge(u64::try_from(n).unwrap_or(u64::MAX))
            .map_err(BuildError::Exhausted)
    }
}

/// The pcurve of `curve` over `(lo, hi)` on a NURBS surface where it has no closed form, for
/// the seam pass's lifting only: the polyline through the feet of [`STEPS`] samples
/// ([`Surface::invert`], each started from the last), each moved by whole periods next to the
/// last so the polyline does not jump across the cut. A point between samples is refined on
/// the feet ([`Assembler::foot_crossing`]); the face's own pcurves are written later, by the
/// writer.
fn feet(
    curve: &Curve,
    surface: &Surface,
    (lo, hi): (f64, f64),
    periods: [Option<f64>; 2],
    work: &mut Work<'_>,
) -> Option<Curve2> {
    let mut ts = Vec::with_capacity(STEPS + 1);
    let mut pts: Vec<[f64; 2]> = Vec::with_capacity(STEPS + 1);
    let mut last: Option<Point2> = None;
    for i in 0..=STEPS {
        let t = lo + (hi - lo) * (i as f64 / STEPS as f64);
        let mut f = surface
            .invert(curve.point(t), last, None, work.budget, work.stop)
            .ok()?
            .into_foot()
            .at;
        if let Some(l) = last {
            let near = |x: f64, g: f64, per: Option<f64>| {
                per.map_or(x, |per| x + ((g - x) / per).round() * per)
            };
            f = Point2 {
                x: near(f.x, l.x, periods[0]),
                y: near(f.y, l.y, periods[1]),
            };
        }
        last = Some(f);
        ts.push(t);
        pts.push([f.x, f.y]);
    }
    let mut knots = Vec::with_capacity(ts.len() + 2);
    knots.push(lo);
    knots.extend(&ts);
    knots.push(hi);
    let kv = KnotVector::new(1, knots).ok()?;
    let c = NurbsCurve::new(kv, pts, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(c)))
}

/// The seam from `p0` to `p1` on a NURBS surface closed along the iso line they share (the
/// pin's `spline_axis_in`, `Kind::Iso`, PF121): the surface's own curve there
/// ([`NurbsSurface::iso`], exact to the rounding of a knot insertion), run from `p0` to `p1`
/// over the other parameter. The pin takes the line at the closed parameter's first knot,
/// where its control points are the curve's; the insertion gives the line through any vertex,
/// so the seam joins the loops where they are. The shared parameter is brought into the knots'
/// domain by whole periods, and the run must stay inside the other parameter's domain (moved
/// by whole periods where that one is closed too): a seam across that end waits.
fn nurbs_seam(n: &NurbsSurface<3>, p0: Point2, p1: Point2) -> Option<(Curve, Extent1d)> {
    let (axis, other, t, from, to) = if p0.x == p1.x {
        (ParamAxis::U, ParamAxis::V, p0.x, p0.y, p1.y)
    } else if p0.y == p1.y {
        (ParamAxis::V, ParamAxis::U, p0.y, p0.x, p1.x)
    } else {
        return None;
    };
    // `x` moved by whole periods of `a` to the start of its knots or past it.
    let into = |a: ParamAxis, x: f64| {
        let (lo, hi) = n.knot_vector(a).ends();
        match n.period(a) {
            Some(p) => {
                let r = lo + (x - lo).rem_euclid(p);
                if r >= hi { lo } else { r }
            }
            None => x,
        }
    };
    let t = into(axis, t);
    let shift = from - into(other, from);
    let (from, to) = (from - shift, to - shift);
    let (lo, hi) = n.knot_vector(other).ends();
    if from.min(to) < lo || from.max(to) > hi || from == to {
        return None;
    }
    let iso = n.iso(axis, t).ok()?;
    if from < to {
        Some((Curve::Nurbs(Arc::new(iso)), Extent1d::new(from, to)?))
    } else {
        Some((
            Curve::Nurbs(Arc::new(iso.reversed())),
            Extent1d::new(-from, -to)?,
        ))
    }
}

impl Assembler<'_> {
    fn edge_in(&self, id: EdgeId) -> Option<&EdgeIn> {
        self.edges.by_id(id)
    }

    fn start_of(&self, (e, s): (EdgeId, Sense)) -> Option<VertexId> {
        let [a, z] = self.edge_in(e)?.ends;
        Some(if s == Sense::Forward { a } else { z })
    }

    pub(super) fn point_of(&self, v: VertexId) -> Option<Point3> {
        self.draft.vertex(v).map(scx_brep::Vertex::point)
    }

    /// Splits each edge of a face on a sphere, a cone or a horn torus where it crosses a pole, once
    /// the edges of every face that stop short of one end on it ([`Self::reach_poles`]).
    pub(super) fn split_at_poles(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let res = self.doc.resolution();
        for fi in 0..self.faces.len() {
            self.reach_poles(fi, &mut Work::new(budget, stop))?;
            let Some(f) = self.faces.get(fi) else {
                continue;
            };
            if !matches!(
                f.surface,
                Surface::Sphere(_) | Surface::Cone(_) | Surface::Torus(_)
            ) {
                continue;
            }
            let surface = f.surface.clone();
            let torus = matches!(surface, Surface::Torus(_));
            let pole_points: Vec<Point3> = poles(&surface).iter().map(|q| q.point).collect();
            let reach = self.allowance();
            let mut work: Vec<EdgeId> = Vec::new();
            for &(e, _) in f.loops.iter().flatten() {
                if !work.contains(&e) {
                    work.push(e);
                }
            }
            let mut splits = 0;
            while let Some(e) = work.pop() {
                let Some(edge) = self.edge_in(e) else {
                    continue;
                };
                let (lo, hi) = (edge.interval.min(), edge.interval.max());
                let eps = 1e-9 * (hi - lo);
                let crossing = |over: Extent1d| match pcurve_of(&edge.curve, &surface, over, res) {
                    Err(PcurveError::CrossesPole { at }) => Some(at),
                    _ => None,
                };
                // An edge that starts or ends on a pole (the pin's `through_at` takes no pole
                // at an end) is refused there, at its end, or has no closed form at all (no
                // angle at the end): the interval moved in from each end on a pole until the
                // curve is clear of the pole by twice the allowance gives the crossing past it.
                let near_pole = |t: f64| {
                    let p = edge.curve.point(t);
                    pole_points.iter().any(|q| (p - *q).length() <= 2.0 * reach)
                };
                let inward = |from: f64, dir: f64| {
                    let mut d = 1e-6 * (hi - lo);
                    while near_pole(from + dir * d) && d < 0.25 * (hi - lo) {
                        d *= 2.0;
                    }
                    from + dir * d
                };
                let at_end = near_pole(lo) || near_pole(hi);
                // A horn torus's tube runs through its pole with no break in either angle, so
                // the pcurve does not cross it: the edge's own nearest point to the pole, when
                // on it and inside the interval clear of both ends (the pin's `through_at`, by
                // the curve's closed-form inversion rather than a golden-section search).
                if torus {
                    let at = pole_points.iter().find_map(|&q| {
                        let Ok(Inversion::Inside(foot)) =
                            edge.curve.invert(q, Some(&edge.interval))
                        else {
                            return None;
                        };
                        (foot.distance <= reach && foot.at > lo + eps && foot.at < hi - eps)
                            .then_some(foot.at)
                    });
                    if let (Some(at), false, true) = (at, at_end, splits < MAX_SPLITS)
                        && let Some((_, pieces)) = self.split(e, at, None)?
                    {
                        splits += 1;
                        work.extend(pieces);
                    }
                    continue;
                }
                let first = crossing(edge.interval);
                // An end on a pole that its interval passes by a hair (its vertex a hair off
                // the pole, within the allowance, so the vertex's foot on the curve lies just
                // past it): the edge ends at the pole, its vertex's ball covering the curve's
                // end (the pin's `uv_on_singular_side`, #27264, reads such a vertex at its
                // trim's end on the pole). Never a split there: the piece past the pole is
                // shorter than the vertex's reach.
                if let Some(at) = first
                    && at > lo
                    && at < hi
                {
                    let pole = edge.curve.point(at);
                    let within = |t: f64| (edge.curve.point(t) - pole).length() <= reach;
                    let ended = if within(hi) && near_pole(hi) && !within(lo) {
                        Extent1d::new(lo, at)
                    } else if within(lo) && near_pole(lo) && !within(hi) {
                        Extent1d::new(at, hi)
                    } else {
                        None
                    };
                    if let (Some(interval), true) = (ended, splits < MAX_SPLITS) {
                        splits += 1;
                        self.re_end(e, interval);
                        work.push(e);
                        continue;
                    }
                }
                let crosses = match first {
                    Some(at) if at > lo + eps && at < hi - eps => Some(at),
                    None if !at_end => None,
                    _ => {
                        let a = if near_pole(lo) { inward(lo, 1.0) } else { lo };
                        let b = if near_pole(hi) { inward(hi, -1.0) } else { hi };
                        Extent1d::new(a, b)
                            .and_then(crossing)
                            .filter(|&next| next > lo + eps && next < hi - eps)
                    }
                };
                // The closed form finds a crossing to the resolution; the pin's `through_at`
                // splits wherever the edge passes within the allowance of a pole clear of its
                // own ends (a hemisphere's rim on a sphere written a hair off the rim's
                // plane, PF3603): there the uv must still turn half a period at the pole,
                // which a pcurve can do only at a vertex. Both are read from the geometry.
                // As the pin's `split_at_poles` does, the new vertex is the pole itself, its
                // gap from the pieces' ends measured and recorded by the gaps step (a raise
                // where past the allowance): the pieces then meet at the pole, where the
                // loop gets its collapsed edge, so neither piece's pcurve turns about the
                // pole inside it. A cone's apex too (row PF3678): the pin's `axis()` gives it
                // as a pole, so its `through_at` splits a pass within its tolerance of it.
                let (at, onto) = match crosses {
                    Some(at) => (at, None),
                    None => match through_pole(edge, &surface, &pole_points, reach, eps) {
                        Some((at, pole)) => (at, Some(pole)),
                        None => continue,
                    },
                };
                if splits >= MAX_SPLITS {
                    continue;
                }
                if let Some((_, pieces)) = self.split(e, at, onto)? {
                    splits += 1;
                    work.extend(pieces);
                }
            }
        }
        Ok(())
    }

    /// Gives edge `id` the `interval` of its curve, its vertices kept.
    fn re_end(&mut self, id: EdgeId, interval: Extent1d) {
        let Some(edge) = self.edges.by_id_mut(id) else {
            return;
        };
        edge.interval = interval;
        if let Some(g) = self.draft.edge_mut(id) {
            g.shape = EdgeShape::Curve {
                curve: edge.curve.clone(),
                interval,
            };
        }
    }

    /// Splits edge `id` at its curve's parameter `at` into two pieces of its entity, in every
    /// face that uses it, and gives the new vertex and the pieces in the edge's direction.
    /// The new vertex is at `onto` where given (a pole the edge passes off it, within the
    /// allowance: the pin's `split_at_poles` puts it there), else the curve's point at `at`.
    fn split(
        &mut self,
        id: EdgeId,
        at: f64,
        onto: Option<Point3>,
    ) -> Result<Option<(VertexId, [EdgeId; 2])>> {
        let Some(k) = self.edges.slot_of(id) else {
            return Ok(None);
        };
        let Some(old) = self.edges.get(k) else {
            return Ok(None);
        };
        let (curve, entity, [a, z], iv, file, owed) = (
            old.curve.clone(),
            old.entity,
            old.ends,
            old.interval,
            old.file,
            old.owed,
        );
        let (Some(i0), Some(i1)) = (Extent1d::new(iv.min(), at), Extent1d::new(at, iv.max()))
        else {
            return Ok(None);
        };
        let point = onto.unwrap_or_else(|| curve.point(at));
        let v = self.draft.add_vertex(VertexRecord::new(point))?;
        // Measured by the gaps step as a vertex of the file's is: a seam that ends there ends on
        // the surface, which the split edge need not be; a vertex put on a pole stands off
        // the pieces' ends by the pass's distance, recorded there (the pin raises the
        // vertex's tolerance to 1.5 times it).
        self.vertices.push((entity, v, point));
        if onto.is_some() {
            self.pole_vertices.push(v);
        }
        let piece = |draft: &mut Draft, interval: Extent1d, ends: [VertexId; 2]| {
            draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                ends,
            ))
        };
        let p0 = piece(&mut self.draft, i0, [a, v])?;
        let p1 = piece(&mut self.draft, i1, [v, z])?;
        self.draft.remove_edge(id);
        let made = |id, interval, ends| EdgeIn {
            entity,
            id,
            curve: curve.clone(),
            interval,
            ends,
            file,
            owed,
        };
        self.edges.set(k, made(p0, i0, [a, v]));
        self.edges.push(made(p1, i1, [v, z]));
        for f in &mut self.faces {
            for l in &mut f.loops {
                *l = l
                    .iter()
                    .flat_map(|&(e, s)| match (e == id, s) {
                        (false, _) => vec![(e, s)],
                        (true, Sense::Forward) => vec![(p0, s), (p1, s)],
                        (true, Sense::Reversed) => vec![(p1, s), (p0, s)],
                    })
                    .collect();
            }
        }
        Ok(Some((v, [p0, p1])))
    }

    /// `uses` (about the natural normal) as one lifted chain, or `None` where a use has no
    /// closed-form pcurve (the writer gives that cause).
    fn lift(
        &self,
        uses: &[(EdgeId, Sense)],
        surface: &Surface,
        poles: &[Pole],
        work: &mut Work<'_>,
    ) -> Option<Lifted> {
        let res = self.doc.resolution();
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let reach = self.allowance();
        let mut out: Vec<Use> = Vec::with_capacity(uses.len());
        let mut pole = false;
        let mut prev: Option<Point2> = None;
        for &(e, s) in uses {
            let edge = self.edge_in(e)?;
            let start = self.start_of((e, s))?;
            if let Some(p) = self.point_of(start)
                && poles.iter().any(|q| (p - q.point).length() <= reach)
            {
                pole = true;
            }
            let (lo, hi) = (edge.interval.min(), edge.interval.max());
            let (pc, exact) = match pcurve_of(&edge.curve, surface, edge.interval, res) {
                Ok(pc) => (pc, true),
                // No closed form, or the curve a little off the surface where the closed form
                // would be (a rim the file writes off its cylinder by more than the
                // resolution): its feet, as the pin's projection of every sample takes them.
                Err(e) if followed_by_feet(&e) => {
                    (feet(&edge.curve, surface, (lo, hi), periods, work)?, false)
                }
                Err(_) if matches!(surface, Surface::Nurbs(_)) => {
                    (feet(&edge.curve, surface, (lo, hi), periods, work)?, false)
                }
                Err(_) => return None,
            };
            let ts: Vec<f64> = (0..=STEPS)
                .map(|i| {
                    let f = i as f64 / STEPS as f64;
                    if s == Sense::Forward {
                        lo + (hi - lo) * f
                    } else {
                        hi - (hi - lo) * f
                    }
                })
                .collect();
            // A use whose curve starts at a pole passes it there though its vertex stands off
            // it within that vertex's gap (the pin's nearly round spindle pin end: meridians
            // ending 5.3e-7 short of the pole at an apex written 3.6e-5 above it).
            let at = edge.curve.point(*ts.first()?);
            if poles.iter().any(|q| (at - q.point).length() <= reach) {
                pole = true;
            }
            let first = pc.point(*ts.first()?);
            let mut shift = Vec2::default();
            if let Some(p) = prev {
                let whole = |k: usize, per: Option<f64>| {
                    per.map_or(0.0, |per| ((co(p, k) - co(first, k)) / per).round() * per)
                };
                shift = Vec2 {
                    x: whole(0, periods[0]),
                    y: whole(1, periods[1]),
                };
            }
            let pts: Vec<Point2> = ts.iter().map(|&t| pc.point(t) + shift).collect();
            prev = pts.last().copied();
            out.push(Use {
                edge: e,
                start,
                pc,
                exact,
                shift,
                ts,
                pts,
            });
        }
        let (Some(a), Some(z)) = (out.first().and_then(Use::first), prev) else {
            return Some(Lifted {
                uses: out,
                turns: [0, 0],
            });
        };
        let turn = |k: usize, per: Option<f64>| {
            per.filter(|_| !pole)
                .map_or(0, |per| ((co(z, k) - co(a, k)) / per).round() as i64)
        };
        let turns = [turn(0, periods[0]), turn(1, periods[1])];
        Some(Lifted { uses: out, turns })
    }

    /// The crossing of the iso line `k = c` by a use whose pcurve is the polyline of its feet,
    /// near `t`, its crossing of that polyline: the curve parameter, between the samples
    /// around `t`, where the foot of the edge's point on `surface` has coordinate `k` at `c`
    /// (the period nearest), by bisection on the feet, and that foot lifted into the use's
    /// chain. `None` where a foot is not found or the feet do not bracket the line.
    #[allow(clippy::too_many_arguments)]
    fn foot_crossing(
        &self,
        surface: &Surface,
        u: &Use,
        k: usize,
        c: f64,
        t: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Option<(f64, Point2)> {
        let curve = &self.edge_in(u.edge)?.curve;
        let i =
            u.ts.windows(2)
                .position(|w| matches!(w, [a, b] if a.min(*b) <= t && t <= a.max(*b)))?;
        let (mut a, mut b) = (*u.ts.get(i)?, *u.ts.get(i + 1)?);
        let pk = pers.get(k).copied().flatten()?;
        let target = c + ((co(u.at(t), k) - c) / pk).round() * pk;
        let mut lifted = |s: f64| -> Option<Point2> {
            let guess = u.at(s);
            let foot = surface
                .invert(
                    curve.point(s),
                    Some(guess - u.shift),
                    None,
                    work.budget,
                    work.stop,
                )
                .ok()?
                .into_foot()
                .at;
            let near = |x: f64, g: f64, per: Option<f64>| {
                per.map_or(x, |per| x + ((g - x) / per).round() * per)
            };
            Some(Point2 {
                x: near(foot.x, guess.x, pers[0]),
                y: near(foot.y, guess.y, pers[1]),
            })
        };
        let (pa, pb) = (lifted(a)?, lifted(b)?);
        let (mut fa, fb) = (co(pa, k) - target, co(pb, k) - target);
        if fa == 0.0 {
            return Some((a, pa));
        }
        if fb == 0.0 {
            return Some((b, pb));
        }
        if (fa < 0.0) == (fb < 0.0) {
            return None;
        }
        let mut at = pa;
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            let pm = lifted(m)?;
            let fm = co(pm, k) - target;
            at = pm;
            if fm == 0.0 {
                return Some((m, pm));
            }
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        Some((0.5 * (a + b), at))
    }

    /// The frame of a cylinder's, a cone's or a sphere's axis and the arcs of angle about it a
    /// seam between loops `ab` of a face (both the same for a cap's one loop) must keep clear
    /// of (the pin's `blocked_angles`): every piece of every other loop, each of the face's
    /// points off the poles, and of the seam's own loops each piece whose angle is not
    /// certainly one way and the angles two of their pieces both reach unless they are
    /// neighbours running one way (where a loop turns back, it passes those angles three
    /// times). `None` on another surface: its seam is placed from the lifted loops.
    fn hull(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        points: &[VertexId],
        ab: [usize; 2],
    ) -> Option<(Perpendicular, Blocked)> {
        let frame = Perpendicular::of(surface)?;
        Some((
            frame,
            self.hull_about(&frame, &poles(surface), loops, points, ab),
        ))
    }

    /// [`Self::hull`] about `frame`, the surface's poles `poles`.
    fn hull_about(
        &self,
        frame: &Perpendicular,
        poles: &[Pole],
        loops: &[Vec<(EdgeId, Sense)>],
        points: &[VertexId],
        ab: [usize; 2],
    ) -> Blocked {
        let tol = self.allowance();
        let mut arcs = Vec::new();
        for &v in points {
            match self.point_of(v) {
                // A point at a pole (a cone's tip) is every angle at once: a seam to the pole
                // ends there and crosses nothing.
                Some(p) if poles.iter().any(|q| (p - q.point).length() <= tol) => {}
                Some(p) => arcs.push(frame.point_arc(p, tol)),
                None => arcs.push([0.0, core::f64::consts::TAU]),
            }
        }
        for (li, l) in loops.iter().enumerate() {
            let pieces = self.pieces_of(frame, l, tol);
            if !ab.contains(&li) {
                arcs.extend(pieces.iter().map(Piece::blocked));
                continue;
            }
            let n = pieces.len();
            arcs.extend(
                pieces
                    .iter()
                    .filter(|p| p.runs.is_none())
                    .map(Piece::blocked),
            );
            for (i, j) in overlapping_pairs(&pieces) {
                let (Some(p), Some(q)) = (pieces.get(i), pieces.get(j)) else {
                    continue;
                };
                let next = j == i + 1 || (i == 0 && j + 1 == n);
                if next && p.runs.is_some() && p.runs == q.runs {
                    continue;
                }
                arcs.extend(
                    overlap(p.arc, q.arc)
                        .into_iter()
                        .map(|a| padded(a, p.pad.max(q.pad))),
                );
            }
        }
        Blocked { arcs }
    }

    /// How many whole turns loop `l` makes round `frame`'s `z` axis, anticlockwise about it
    /// positive, from its edges' Bezier pieces at the allowance ([`turns`]); `None` where the
    /// turn is not resolved (a use with no form, a piece reaching the axis or half a turn).
    pub(crate) fn turns_about(&self, frame: &Frame, l: &[(EdgeId, Sense)]) -> Option<i32> {
        let about = Perpendicular::from_frame(frame, TURN);
        turns(&self.pieces_of(&about, l, self.allowance()))
    }

    /// The pieces of loop `l` about `frame`'s axis in its order, each with the way its angle
    /// runs along the loop.
    fn pieces_of(&self, frame: &Perpendicular, l: &[(EdgeId, Sense)], tol: f64) -> Vec<Piece> {
        let mut pieces = Vec::new();
        for &(e, sense) in l {
            let form = self
                .edge_in(e)
                .and_then(|x| x.curve.nurbs_form(x.interval).ok());
            let mut own = frame.pieces(form.as_ref().map(|f| &*f.curve), tol);
            if sense == Sense::Reversed {
                own.reverse();
                own = own.into_iter().map(Piece::reversed).collect();
            }
            pieces.extend(own);
        }
        pieces
    }

    /// Whether band loops `ab` of a face on a cylinder or a cone wind round its axis more than a
    /// turn (the pin's `band_seam` test of its loops' extents: a thread's crest between its two
    /// helices, run on into the plain cylinder past the thread's end), so one of them reaches
    /// every angle more than once and no angle is clear of it ([`winds`]).
    fn wound(&self, surface: &Surface, loops: &[Vec<(EdgeId, Sense)>], ab: [usize; 2]) -> bool {
        if !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_)) {
            return false;
        }
        let Some(frame) = Perpendicular::of(surface) else {
            return false;
        };
        let tol = self.allowance();
        ab.iter()
            .filter_map(|&li| loops.get(li))
            .any(|l| winds(&self.pieces_of(&frame, l, tol)))
    }

    /// The seam of a band `ab` on a cylinder or a cone whose loops wind round its axis more
    /// than a turn ([`Self::wound`]; the pin's `wound_band_seam`): along the ruling from a
    /// vertex of one loop where the loop runs its way round on both sides of it, up to the
    /// other loop's nearest crossing, where nothing else reaches the ruling first. Every piece
    /// of every loop is asked how it meets the ruling ([`meets`]): once at a point it decides,
    /// or anywhere over its hull's heights. A piece of the other loop that may meet the ruling
    /// counts unless it is the loop going on from the crossing: the next piece along it, both
    /// running one way round, so the loop passes the ruling once there and this piece reaches
    /// back along the seam only where it is. The other loop is split where it is crossed off its
    /// vertices. `None`, nothing split, where no vertex's ruling is clear.
    fn wound_band(
        &mut self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        points: &[VertexId],
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        struct WoundUse {
            edge: EdgeId,
            sense: Sense,
            form: Option<scx_curve::nurbs_form::NurbsForm>,
            pieces: Vec<Piece>,
        }
        let Some(frame) = Perpendicular::of(surface) else {
            return Ok(None);
        };
        let tol = self.allowance();
        // Which way along the axis `+v` is.
        let rise = frame.height(surface.point(Point2 { x: 0.0, y: 1.0 }))
            - frame.height(surface.point(Point2 { x: 0.0, y: 0.0 }));
        let mut about: Vec<Vec<WoundUse>> = Vec::with_capacity(loops.len());
        for l in loops {
            let mut uses = Vec::with_capacity(l.len());
            for &(edge, sense) in l {
                let form = self
                    .edge_in(edge)
                    .and_then(|x| x.curve.nurbs_form(x.interval).ok());
                let mut pieces = frame.pieces(form.as_ref().map(|f| &*f.curve), tol);
                if sense == Sense::Reversed {
                    pieces.reverse();
                    pieces = pieces.into_iter().map(Piece::reversed).collect();
                }
                uses.push(WoundUse {
                    edge,
                    sense,
                    form,
                    pieces,
                });
            }
            about.push(uses);
        }
        let others: Vec<Point3> = points.iter().filter_map(|&v| self.point_of(v)).collect();
        // Candidate starts: a vertex of either loop with the loop's way round on both sides.
        let mut starts = Vec::new();
        for from in [a, b] {
            let (Some(l), Some(uses)) = (lifted.get(from), about.get(from)) else {
                return Ok(None);
            };
            let way = l.turns[0].signum() as i8;
            let n = uses.len();
            for k in 0..n.min(100) {
                let before = uses.get((k + n - 1) % n).and_then(|u| u.pieces.last());
                let after = uses.get(k).and_then(|u| u.pieces.first());
                if before.is_some_and(|p| p.runs == Some(way))
                    && after.is_some_and(|p| p.runs == Some(way))
                {
                    starts.push((from, way, k));
                }
            }
        }
        for (from, way, k) in starts {
            let onto = if from == a { b } else { a };
            let Some(uses) = about.get(from) else {
                continue;
            };
            let n = uses.len();
            let Some(u) = uses.get(k) else { continue };
            let Some(v) = self.start_of((u.edge, u.sense)) else {
                continue;
            };
            let Some(pv) = self.point_of(v) else { continue };
            let theta = frame.angle(pv);
            // Left of a loop running `+u` is `+v`: towards the other loop along the axis.
            let up = f64::from(way) * rise.signum();
            let base = frame.height(pv);
            let along = |h: f64| up * (h - base);
            let before = (k + n - 1) % n;
            // The nearest crossing of the other loop (distance, edge, point, form parameter),
            // and the nearest reach of anything else along the ruling from the vertex on.
            let mut nearest: Option<(f64, usize, Point3, f64)> = None;
            let mut other = f64::INFINITY;
            // The other loop's pieces counted along it: the place and way of the one its
            // nearest crossing is on, those that may meet the ruling without crossing it
            // (place, way, reach), and how many it has.
            let mut crossed: Option<(usize, Option<i8>)> = None;
            let mut doubtful: Vec<(usize, Option<i8>, f64)> = Vec::new();
            let mut count = 0usize;
            for &p in &others {
                let d = along(frame.height(p));
                let arc = Blocked {
                    arcs: vec![frame.point_arc(p, tol)],
                };
                if !arc.clear(theta) && d > -tol {
                    other = other.min(d.max(0.0));
                }
            }
            for (li, luses) in about.iter().enumerate() {
                let mut place = 0usize;
                for (ui, w) in luses.iter().enumerate() {
                    let last = w.pieces.len().saturating_sub(1);
                    for (pi, piece) in w.pieces.iter().enumerate() {
                        let here = place;
                        place += 1;
                        // The vertex's own pieces meet the ruling there only (monotone, under
                        // half a turn).
                        if li == from && ((ui == k && pi == 0) || (ui == before && pi == last)) {
                            continue;
                        }
                        let form = w.form.as_ref().map(|f| &*f.curve);
                        match meets(&frame, form, piece, theta, along, tol) {
                            Meets::Clear => {}
                            Meets::Once { d, point, t } if li == onto => {
                                // Behind the vertex it is no matter, unless it touches it.
                                if d > 0.0 {
                                    if nearest.is_none_or(|(m, ..)| d < m) {
                                        nearest = Some((d, ui, point, t));
                                        crossed = Some((here, piece.runs));
                                    }
                                } else if d > -tol {
                                    other = 0.0;
                                }
                            }
                            // Another loop's crossing, at its one point.
                            Meets::Once { d, .. } => {
                                if d > -tol {
                                    other = other.min(d.max(0.0));
                                }
                            }
                            // The other loop's own: judged once its nearest crossing is known.
                            Meets::Hull(Some(reach)) if li == onto => {
                                doubtful.push((here, piece.runs, reach));
                            }
                            Meets::Hull(reach) => other = other.min(reach.unwrap_or(f64::INFINITY)),
                        }
                    }
                }
                if li == onto {
                    count = place;
                }
            }
            let Some((d, ui, p, x)) = nearest else {
                continue;
            };
            for (place, runs, reach) in doubtful {
                // The piece next along the loop to the one crossed, both running one way round
                // the axis: the loop passes the ruling once, at the crossing, and this piece is
                // the loop going on from there, on the seam only where it reaches back along it.
                let goes_on = crossed.is_some_and(|(at, way)| {
                    let apart = at.abs_diff(place);
                    way.is_some() && way == runs && (apart == 1 || apart + 1 == count)
                });
                if !(goes_on && reach > d - tol) {
                    other = other.min(reach);
                }
            }
            // Anything else at the crossing or before it, or a seam no longer than the tolerance.
            if d.is_nan() || d <= tol || other <= d + tol {
                continue;
            }
            let Some(w) = about.get(onto).and_then(|l| l.get(ui)) else {
                continue;
            };
            let (edge, Some(form)) = (w.edge, w.form.as_ref()) else {
                continue;
            };
            let Some(e) = self.edge_in(edge) else {
                continue;
            };
            let end = e
                .ends
                .into_iter()
                .find(|&q| self.point_of(q).is_some_and(|q| (q - p).length() <= tol));
            let vb = match end {
                Some(q) => Some(q),
                None => self.vertex_at(edge, form.map.from_form(x))?,
            };
            let Some(vb) = vb else { continue };
            // The ruling through the vertex's foot, to the height of the crossing's.
            let foot = |q: Point3, work: &mut Work<'_>| {
                surface
                    .invert(q, None, None, work.budget, work.stop)
                    .ok()
                    .map(|f| f.into_foot().at)
            };
            let (Some(pa), Some(pb)) = (foot(pv, work), foot(p, work)) else {
                continue;
            };
            let Some((curve, interval)) = seam_curve(surface, pa, with(pb, 0, pa.x)) else {
                continue;
            };
            return Ok(Some(Seam {
                a: Some(from),
                va: v,
                b: Some(onto),
                vb,
                curve,
                interval,
                owed: None,
            }));
        }
        Ok(None)
    }

    /// Whether a seam along the iso line `k = c` from `s0`, `span` along `side`, is blocked:
    /// by an arc of `hull` where the face has one ([`Self::hull`]), else by a loop
    /// ([`Self::blocked`]).
    #[allow(clippy::too_many_arguments)]
    fn line_blocked(
        lifted: &[Lifted],
        hull: Option<&(Perpendicular, Blocked)>,
        k: usize,
        c: f64,
        s0: f64,
        side: f64,
        span: f64,
        pers: [Option<f64>; 2],
    ) -> bool {
        match hull {
            Some((frame, h)) => !h.clear(frame.angle_at(c)),
            None => Self::blocked(lifted, k, c, s0, side, span, pers),
        }
    }

    /// Whether a sample of `lifted` stands on the iso line `k = c`, between `s0` and `span`
    /// past it on the side `side`, away from its ends: a seam there would cross a loop.
    fn blocked(
        lifted: &[Lifted],
        k: usize,
        c: f64,
        s0: f64,
        side: f64,
        span: f64,
        pers: [Option<f64>; 2],
    ) -> bool {
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return true };
        let band = pk / 64.0;
        let margin = span / 32.0;
        let inside = |p: Point2| {
            let mut t = (co(p, 1 - k) - s0) * side;
            if let Some(ps) = ps {
                t = t.rem_euclid(ps);
            }
            t > margin && t < span - margin
        };
        let uses = || lifted.iter().flat_map(|l| &l.uses);
        // A closed-form use's every crossing of the line, exactly: one inside the span blocks.
        let crossed = uses().any(|u| {
            exact_crossings(u, k, c, pk, true).is_some_and(|ts| ts.iter().any(|&t| inside(u.at(t))))
        });
        // Any use's sample near the line inside the span blocks too: on a closed-form use this
        // only refuses more, on another it is the read ([`Owed::SeamWinding`]).
        crossed
            || uses().flat_map(|u| &u.pts).any(|&p| {
                let d = (co(p, k) - c).rem_euclid(pk);
                d.min(pk - d) < band && inside(p)
            })
    }

    /// The vertex at `pole`: a `VERTEX_LOOP`'s there, taken from `points`, or a new one.
    fn pole_vertex(&mut self, pole: Point3, points: &mut Vec<VertexId>) -> Result<VertexId> {
        let reach = self.allowance();
        let found = points.iter().position(|&v| {
            self.point_of(v)
                .is_some_and(|p| (p - pole).length() <= reach)
        });
        if let Some(i) = found {
            return Ok(points.remove(i));
        }
        Ok(self.draft.add_vertex(VertexRecord::new(pole))?)
    }

    /// Gives each face on a periodic surface the file leaves without a seam its seam, and
    /// takes each `VERTEX_LOOP` at a pole into the loop there.
    pub(super) fn seams(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let mut work = Work::new(budget, stop);
        let bands = self.turn_band_rims(&mut work)?;
        self.read_neighbours(bands, &mut work)?;
        // A face split into bands ([`Self::split_bands`]) adds faces after the last: each is
        // seamed in turn.
        let mut fi = 0;
        while fi < self.faces.len() {
            self.seam_face(fi, &mut work)?;
            fi += 1;
        }
        Ok(())
    }

    fn seam_face(&mut self, fi: usize, work: &mut Work<'_>) -> Result<()> {
        if self.complete_slit(fi, work)? {
            return Ok(());
        }
        self.seam_slits(fi, work)?;
        let spline = self.seam_slit_outer(fi, work)?;
        // A sphere face's inner slits (the pin's `drop_inner_slits`, row PF5714), classed
        // before anything is built: beside a verified seam they are left out at once; beside
        // a rim that winds, once the winding is known; else they say the face's side first
        // ([`Self::sphere_round_slit`]). On any other surface a slit says nothing of the side,
        // and is left out at once (the pin's #37222).
        let inner = self.inner_slits(fi, spline, work)?;
        if !inner.is_empty()
            && self.faces.get(fi).is_some_and(|f| {
                !matches!(f.surface, Surface::Sphere(_))
                    || (f.marked
                        && f.loops
                            .first()
                            .is_some_and(|l| slit::slit_path(l).is_some()))
            })
        {
            self.drop_inner_slits(fi, &inner, work)?;
            return self.seam_face(fi, work);
        }
        // A band round a closed spline bounded by its own seam off the spline's start: the
        // spline started at the seam, so the seam's two uses are the knots' two ends.
        if let Some(surface) = self.faces.get(fi).map(|f| f.surface.clone()) {
            let d = surface.domain();
            if let Some(moved) =
                self.started_at_seam(fi, &surface, [d.u.period(), d.v.period()], work)
                && let Some(g) = self.faces.get_mut(fi)
            {
                g.surface = moved;
                // The source's pcurves are in the surface's uv as given.
                g.given.clear();
            }
        }
        if self.neighbours.open(fi) {
            let entity = |fi: usize| self.faces.get(fi).map(|f| f.entity);
            let (of, beside) = self.neighbours.clash(fi);
            if let Some(of) = entity(of) {
                return Err(BuildError::Pending {
                    entity: of,
                    waits: Waits::Contradicted {
                        beside: beside.and_then(entity),
                    },
                });
            }
        }
        if self.clockwise_through_tip(fi) || self.seam_to_other_pole(fi) {
            self.turn_over(fi)?;
        }
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let (entity, surface, natural) = (f.entity, f.surface.clone(), f.natural);
        let wait = |waits| Err(BuildError::Pending { entity, waits });
        let mut ends: Vec<VertexId> = Vec::new();
        let twice = beside::has_seam(&f.loops);
        for &(e, _) in f.loops.iter().flatten() {
            if let Some(x) = self.edge_in(e) {
                ends.extend(x.ends);
            }
        }
        // A seam already in a loop (an edge used twice outside the slits) settles the face
        // with no slit's help: its inner slits are left out all the same (the pin's
        // `drop_inner_slits` treats each loop alone), and the face is seamed again, its seam
        // kept.
        if twice && !inner.is_empty() {
            self.drop_inner_slits(fi, &inner, work)?;
            return self.seam_face(fi, work);
        }
        // A point already on the face's edges is in its loops, and two bounds at one vertex are
        // one point.
        let mut bounds: Vec<VertexId> = Vec::with_capacity(f.points.len());
        for &v in &f.points {
            if !ends.contains(&v) && !bounds.contains(&v) {
                bounds.push(v);
            }
        }
        // One off the poles is a place where something else touches the inside of the face: it
        // takes nothing from the face and settles no seam, which only keeps clear of it, and
        // the face is written with it ([`Assembler::point_loops`]). A sphere bounded by points
        // alone is turned to have its poles at them, where one axis holds them all.
        let ps = poles(&surface);
        let whole_ball = f.loops.is_empty() && matches!(surface, Surface::Sphere(_));
        let mut points: Vec<VertexId> = bounds
            .iter()
            .copied()
            .filter(|&v| whole_ball || self.at_poles(&[v], &ps))
            .collect();
        let domain = surface.domain();
        let pers = [domain.u.period(), domain.v.period()];
        // A NURBS surface closed round v alone with a side in u that is one point (the pin's
        // `spline_axis` pole of a spline closed in v): the same surface with u and v exchanged
        // (exactly, its normal turned, so the face's side turned with it), whose poles are at
        // its ends in v as [`nurbs_poles`] names them.
        if let (Surface::Nurbs(n), [None, Some(_)]) = (&surface, pers)
            && [Boundary::UMin, Boundary::UMax]
                .into_iter()
                .any(|side| pole_of_side(n, side).is_some())
        {
            let swapped = Surface::Nurbs(Arc::new(n.swapped()));
            if let Some(g) = self.faces.get_mut(fi) {
                g.surface = swapped;
                g.natural = !g.natural;
                g.given.clear();
            }
            return self.seam_face(fi, work);
        }
        if pers == [None, None] || twice {
            return if points.is_empty() {
                Ok(())
            } else {
                wait(Waits::VertexLoop)
            };
        }
        let nat: Vec<Vec<(EdgeId, Sense)>> = if natural {
            f.loops.clone()
        } else {
            f.loops.iter().map(|l| reversed(l)).collect()
        };
        let mut lifted = Vec::with_capacity(nat.len());
        for l in &nat {
            match self.lift(l, &surface, &ps, work) {
                Some(x) => lifted.push(x),
                // A loop that does not lift leaves the face as read, but not its inner slits
                // (which may be the loop that did not lift): they go, and the face is seamed
                // from the rest.
                None if !inner.is_empty() => {
                    self.drop_inner_slits(fi, &inner, work)?;
                    return self.seam_face(fi, work);
                }
                None if points.is_empty() => return Ok(()),
                None => return wait(Waits::VertexLoop),
            }
        }
        let winding: Vec<usize> = (0..lifted.len())
            .filter(|&i| lifted.get(i).is_some_and(|l| l.turns != [0, 0]))
            .collect();
        // Inner slits beside a rim that winds, or a pole the file gives: the side is settled
        // without them, and they are left out before the seam is chosen.
        if !inner.is_empty() && (!winding.is_empty() || !points.is_empty()) {
            self.drop_inner_slits(fi, &inner, work)?;
            return self.seam_face(fi, work);
        }
        // Loops winding round more than twice: one face per band, each seamed as its own.
        if winding.len() > 2 && self.split_bands(fi, &lifted, &winding, &bounds, work) {
            return self.seam_face(fi, work);
        }
        // A band with a rim the writer gave backwards: that rim turned.
        if self.turn_band_rim(fi, &lifted, &winding, work)? {
            return self.seam_face(fi, work);
        }
        // A rim whose face, as written, is off the surface: the loop says the other side.
        if let [i] = *winding.as_slice()
            && lifted
                .get(i)
                .is_some_and(|rim| inside_out::runs_off(&surface, rim))
        {
            // A hole through the tip that is right as written says it is not.
            if self.tip_hole_right(fi, i) {
                return wait(Waits::Seamless);
            }
            self.turn_over(fi)?;
            return self.seam_face(fi, work);
        }
        let mut wound = false;
        let seam = match *winding.as_slice() {
            [] if nat.is_empty() && points.is_empty() => match &surface {
                Surface::Torus(t) if t.pole().is_none() => {
                    return self.whole_torus(fi, entity, &surface);
                }
                _ => match self.whole_spline(&surface, &ps, &mut points)? {
                    None => return Ok(()),
                    seam => seam,
                },
            },
            [] if points.is_empty() => {
                // A sphere face with a slit among its bounds: the slit, which lies on the face,
                // says which side of the other loops the face is (the pin's
                // `complete_sphere_round_slit`, row PF5714).
                if self.sphere_round_slit(fi, entity, &surface, &nat, &inner, work)? {
                    return Ok(());
                }
                // A sphere face that is the outside of its loops: seated so one of them winds
                // round the new axis, it gets its seam to the lower pole as a cap does; or,
                // where no seat has room for that, the sphere's own seam as its outer bound.
                match self.sphere_outside(&surface, fi, &nat, &lifted, work)? {
                    Some(Outside::Seated(seated)) => {
                        // Seated once already, and the lift, which reads the edges at steps, sees no
                        // loop wind there though their exact pieces do: seated again it would be the
                        // same. On its sphere as it was, a meridian clear of the loops settles it.
                        if let Some(before) = self.seated.get(&fi).cloned() {
                            let Some(u) = self.outside_meridian(&before, &nat) else {
                                return wait(Waits::Seamless);
                            };
                            let Some(seam) = self.whole_meridian(&before, &mut points, u)? else {
                                return wait(Waits::Seamless);
                            };
                            if let Some(f) = self.faces.get_mut(fi) {
                                f.surface = before;
                                f.given.clear();
                            }
                            return self.add_seam(fi, entity, seam);
                        }
                        self.seated.insert(fi, surface);
                        if let Some(f) = self.faces.get_mut(fi) {
                            f.surface = seated;
                            f.given.clear();
                        }
                        return self.seam_face(fi, work);
                    }
                    Some(Outside::Meridian(u)) => {
                        let Some(seam) = self.whole_meridian(&surface, &mut points, u)? else {
                            return wait(Waits::Seamless);
                        };
                        return self.add_seam(fi, entity, seam);
                    }
                    None => {}
                }
                // A face on a revolution closed at both poles that is the outside of its loops:
                // the revolution's own seam is its outer bound.
                if let Some(u) = self.revolved_outside(&surface, fi, &nat, work)? {
                    let Some(seam) = self.whole_meridian(&surface, &mut points, u)? else {
                        return wait(Waits::Seamless);
                    };
                    return self.add_seam(fi, entity, seam);
                }
                // One on a spline closed at two poles: the spline's own seam, clear of the loops.
                match self.closed_spline_outside(&surface, fi, &nat, &lifted, work)? {
                    OnSpline::Outside(outside) => {
                        let (started, seam) = *outside;
                        if let Some(f) = self.faces.get_mut(fi) {
                            f.surface = started;
                            f.given.clear();
                        }
                        return self.add_seam(fi, entity, seam);
                    }
                    OnSpline::NoRoom => return wait(Waits::Seamless),
                    OnSpline::AsRead => {}
                }
                // A rim [`Self::read_neighbours`] could not turn for a slit beside it, now left
                // out.
                let said = self.rim_said(fi, work)?;
                if let Some(gi) = said.refused {
                    return Err(self.contradicted(fi, gi));
                }
                if said.wrong == Some(true) && self.turn_rim(fi) {
                    self.doubt(fi, &said.doubts, work)?;
                    return self.seam_face(fi, work);
                }
                // A face on a spindle torus's part that is the outside of its loops.
                if let Some(u) = self.spline_outside(fi, &surface, &nat, &lifted, work)? {
                    let Some(seam) = self.whole_meridian(&surface, &mut points, u)? else {
                        return wait(Waits::Seamless);
                    };
                    return self.add_seam(fi, entity, seam);
                }
                // A torus face that is the outside of its loops: the torus less what they
                // enclose, its two seams round the rest as its outer bound.
                if let Some(at) = self.torus_outside(fi, &surface, &nat, &lifted, work)?
                    && let Some(f) = self.faces.get(fi)
                {
                    let natural = f.natural;
                    let lp = self.torus_box(entity, &surface, at)?;
                    if let Some(f) = self.faces.get_mut(fi) {
                        f.loops.insert(0, if natural { lp } else { reversed(&lp) });
                    }
                }
                return Ok(());
            }
            // A whole sphere bounded by a point that is not at a pole of its frame, or by two
            // opposite each other: turned to have its poles there.
            [] if nat.is_empty()
                && !points.is_empty()
                && !self.at_poles(&points, &ps)
                && let Some(seated) = self.seated_at(&surface, &points) =>
            {
                if let Some(f) = self.faces.get_mut(fi) {
                    f.surface = seated;
                    f.given.clear();
                }
                return self.seam_face(fi, work);
            }
            [] if nat.is_empty() && matches!(surface, Surface::Sphere(_)) => {
                // Points no one axis holds stay on the ball, its seam clear of them.
                let (on, off): (Vec<_>, Vec<_>) =
                    points.iter().partition(|&&v| self.at_poles(&[v], &ps));
                points = on;
                let u = if off.is_empty() {
                    Some(0.0)
                } else {
                    self.clear_meridian(&surface, &nat, &off)
                };
                match u {
                    Some(u) => self.whole_meridian(&surface, &mut points, u)?,
                    None => None,
                }
            }
            // So is a spline closed round u with a pole at either end, as some writers leave an
            // ellipsoid (the pin's `whole_spline`): its seam its first column.
            [] if nat.is_empty()
                && matches!(surface, Surface::Nurbs(_))
                && self.at_poles(&points, &ps) =>
            {
                match self.whole_spline(&surface, &ps, &mut points)? {
                    None => return wait(Waits::VertexLoop),
                    seam => seam,
                }
            }
            // A sphere less holes that all miss its seam, as OpenCASCADE writes a ball with
            // holes: a `VERTEX_LOOP` at a pole and one loop per rim, none winding round the
            // axis (PF3089). The face holds the pole, so it is the outside of every rim: a
            // meridian from pole to pole clear of them all is its outer bound.
            [] if matches!(surface, Surface::Sphere(_)) && self.at_poles(&points, &ps) => {
                match self.clear_meridian(&surface, &nat, &bounds) {
                    Some(u) => self.whole_meridian(&surface, &mut points, u)?,
                    None => return wait(Waits::VertexLoop),
                }
            }
            [] => return wait(Waits::VertexLoop),
            [a] => {
                // Loops through the pole's vertex: the seam ends at that vertex.
                let tips = self.vertices_at(&nat, a, &ps);
                let hull = if tips.is_empty() {
                    self.hull(&surface, &nat, &bounds, [a, a])
                } else {
                    let (rest, far) = self.less_meridians(&nat, &lifted, a, &tips);
                    let bounds: Vec<VertexId> = bounds.iter().copied().chain(far).collect();
                    self.hull(&surface, &rest, &bounds, [a, a])
                };
                // A hole that may reach every angle leaves none to run the seam at.
                if !tips.is_empty()
                    && hull
                        .as_ref()
                        .is_some_and(|(_, blocked)| blocked.widest_clear().is_none())
                {
                    return wait(Waits::Seamless);
                }
                points.extend(&tips);
                let seam = self.seam_to_pole(
                    &surface,
                    &lifted,
                    a,
                    pers,
                    hull.as_ref(),
                    &mut points,
                    work,
                )?;
                points.retain(|v| !tips.contains(v));
                match seam {
                    Some(seam) if tips.contains(&seam.vb) => {
                        self.through_pole(fi, &surface, &lifted, seam, pers)
                    }
                    seam => seam,
                }
            }
            [a, b] if self.wound(&surface, &nat, [a, b]) => {
                wound = true;
                self.wound_band(&surface, &nat, &bounds, &lifted, [a, b], work)?
            }
            [a, b] => match self.band(
                &surface,
                &lifted,
                a,
                b,
                pers,
                self.hull(&surface, &nat, &bounds, [a, b]).as_ref(),
                work,
            )? {
                None if points.is_empty()
                    && lifted.len() > 2
                    && matches!(surface, Surface::Cylinder(_) | Surface::Cone(_)) =>
                {
                    return self.band_through(fi, entity, &surface, &lifted, [a, b], pers);
                }
                seam => seam,
            },
            _ => None,
        };
        let Some(seam) = seam else {
            return wait(Waits::Seamless);
        };
        if !points.is_empty() {
            return wait(Waits::VertexLoop);
        }
        // Placed from samples where a use has no closed form to read its crossings from (the
        // pin's 16 samples): on the polyline of a NURBS face's feet, which loops wind, the
        // seam's line and the rims' crossings of it; on a closed form that is not monotone
        // between known turns, the crossings. Read between samples unproved.
        // A wound band's seam is placed from its edges' forms ([`Self::wound_band`]).
        let sampled = !wound && lifted.iter().flat_map(|l| &l.uses).any(|u| !u.closed(pers));
        let seam = Seam {
            owed: sampled.then_some(Owed::SeamWinding),
            ..seam
        };
        self.add_seam(fi, entity, seam)
    }

    /// The NURBS surface of face `fi`, closed round `u` alone, started at the face's own seam
    /// where the face goes once round bounded by it off the surface's start (the pin's
    /// `start_splines_clear_of_faces` second case, #18779: a band round a hole as a general
    /// placement writes it): the seam's two uses are then the knots' two ends, a period apart,
    /// as a pcurve across the period's end of the form cannot be. The loop holding an edge
    /// used twice must wind round nothing and reach a period or more along `u` (a band's reach
    /// is two turns, along each rim). Exact: [`Surface::seam_moved`], the pin's `restarted`,
    /// at the foot of the seam's middle. `None` where nothing moves: another surface or face,
    /// a seam on the start already, or a seam the net refuses (a crease there).
    fn started_at_seam(
        &self,
        fi: usize,
        surface: &Surface,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Option<Surface> {
        let (Surface::Nurbs(n), [Some(period), None]) = (surface, pers) else {
            return None;
        };
        let f = self.faces.get(fi)?;
        let ps = poles(surface);
        let u0 = n.knot_vector(ParamAxis::U).ends().0;
        for l in &f.loops {
            let Some(seam) = l
                .iter()
                .enumerate()
                .find_map(|(i, &(e, _))| l.get(i + 1..)?.iter().any(|&(g, _)| g == e).then_some(e))
            else {
                continue;
            };
            let lifted = self.lift(l, surface, &ps, work)?;
            if lifted.turns != [0, 0] {
                return None;
            }
            let (lo, hi) = lifted
                .uses
                .iter()
                .flat_map(|u| &u.pts)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(x, y), p| {
                    (x.min(p.x), y.max(p.x))
                });
            if (hi - lo).is_nan() || hi - lo < period {
                continue;
            }
            let edge = self.edge_in(seam)?;
            let foot = surface
                .invert(
                    edge.curve.point(edge.interval.mid()),
                    None,
                    None,
                    work.budget,
                    work.stop,
                )
                .ok()?
                .into_foot()
                .at;
            let at = u0 + (foot.x - u0).rem_euclid(period);
            let clear = 1e-9 * period;
            if at - u0 <= clear || u0 + period - at <= clear {
                return None;
            }
            return surface.seam_moved(at).ok();
        }
        None
    }

    /// Where the seams of the torus of face `fi` go when the face is the outside of its
    /// loops (the pin's `complete_outsides` for a torus, #17930, #20550), or `None` to leave
    /// the face as read. On a torus, closed both ways, a loop that winds round neither way
    /// encloses a patch, and run clockwise about the natural normal it bounds all the rest of
    /// the torus. A full ring written as two faces sharing one loop, a patch and the rest
    /// round it, has the rest so: read as the patch turned over, the solid has both faces on
    /// the patch and no volume. So every loop must be clockwise, judged as the reader judges
    /// every face (its exact pcurves do not bound a region, [`FaceRecord::is_bounded_region`],
    /// where the pin integrates 16 samples a use), and a face beside it must settle the way
    /// round ([`Self::patch_beside`]): one on a torus facing the same way (this torus, or
    /// another, as two rings joined are each the torus less the disc inside the other), or a
    /// plane, a cylinder or a cone whose loops are proved the right way round. Not a sphere: a torus beside a
    /// sphere would be completed alone, and the pair stays as read, as in the pin.
    ///
    /// The seams go through the middle of the widest stretch of `u` and of `v` the loops
    /// leave free (the pin's `widest_free`), each clear of them by more than four times the
    /// allowance at the smallest radius that angle is measured at (the pin's margin). The
    /// stretches are read from each use's exact extent ([`Curve2::extent_over`], within the
    /// allowance), not from samples.
    fn torus_outside(
        &mut self,
        fi: usize,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Result<Option<Point2>> {
        let Surface::Torus(torus) = surface else {
            return Ok(None);
        };
        if torus.pole().is_some() || nat.is_empty() {
            return Ok(None);
        }
        if !self.all_clockwise(surface, nat, work)? {
            return Ok(None);
        }
        let mine: Vec<(EdgeId, Sense)> = self
            .faces
            .get(fi)
            .into_iter()
            .flat_map(|f| f.loops.iter().flatten().copied())
            .collect();
        if !self.neighbours.settled(fi) && !self.patch_beside(fi, &mine, work)? {
            return Ok(None);
        }
        // Two faces that meet on one torus are not both the rest of it: a ring in patches with
        // every loop the wrong way round, where each confirms the next. It is turned over when it
        // is written, as every face is whose loops say it is the outside of them.
        for kin in self.kin_on_surface(fi, &mine) {
            if self.all_clockwise(&kin.surface, &kin.loops, work)? {
                return Ok(None);
            }
        }
        let (major, minor) = (torus.major().mm(), torus.minor().mm());
        let reach = self.allowance();
        let free = |k: usize, radius: f64| {
            // The allowance in turns of this angle at its smallest radius.
            let tol = reach / (core::f64::consts::TAU * radius);
            let mut spans = Vec::new();
            for u in lifted.iter().flat_map(|l| &l.uses) {
                let (&first, &last) = (u.ts.first()?, u.ts.last()?);
                let b = u.pc.extent_over(first.min(last), first.max(last), tol)?;
                let i = if k == 0 {
                    b.x_interval()
                } else {
                    b.y_interval()
                };
                let (lo, width) = (i.min(), i.max() - i.min());
                if width >= 1.0 {
                    return None;
                }
                let lo = lo.rem_euclid(1.0);
                spans.push((lo, lo + width));
            }
            widest_free(&spans, 4.0 * tol)
        };
        Ok(free(0, major - minor)
            .zip(free(1, minor))
            .map(|(x, y)| Point2 { x, y }))
    }

    /// Whether every loop of `nat`, about the natural normal of `surface`, a torus, runs
    /// clockwise: its exact pcurves do not bound a region. `false` where they cannot be written.
    fn all_clockwise(
        &self,
        surface: &Surface,
        nat: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        for l in nat {
            if self.region(surface, core::slice::from_ref(l), work)? != Some(false) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether face `gi`, on a plane, has its loops the right way round: written about the
    /// plane's natural normal by the exact pcurve writer, they bound a region
    /// ([`FaceRecord::is_bounded_region`], the certified signed area), or all the plane but one.
    /// `None` for loops the writer cannot place, or whose sign does not show.
    fn plane_way(&self, gi: usize) -> Option<bool> {
        let g = self.faces.get(gi)?;
        let about: Vec<Vec<(EdgeId, Sense)>> = if g.natural {
            g.loops.clone()
        } else {
            g.loops.iter().map(|l| reversed(l)).collect()
        };
        let records = self.draft.exact_loops(&g.surface, &about, self.doc).ok()?;
        let sides = [ShellId::from_raw(0); 2];
        FaceRecord::new(g.surface.clone(), sides, records).is_bounded_region()
    }

    /// A ring torus face with no bounds at all, both its seams left out by the writer (pin
    /// #22997, `whole_surface` and `torus_seams`): the whole torus. It gets the circle round
    /// the axis at `v = 0` and the circle round the tube at `u = 0`, through one new vertex,
    /// as one loop running round the whole `(u, v)` box counter-clockwise about the natural
    /// normal: round the axis, round the tube, back round the axis, back round the tube.
    fn whole_torus(&mut self, fi: usize, entity: u64, surface: &Surface) -> Result<()> {
        let lp = self.torus_box(entity, surface, Point2 { x: 0.0, y: 0.0 })?;
        if let Some(f) = self.faces.get_mut(fi) {
            f.loops = vec![if f.natural { lp } else { reversed(&lp) }];
        }
        Ok(())
    }

    /// The torus's two seams through its point at `at` (pin `torus_seams`): the circle round
    /// the axis at `v = at.y` and the circle round the tube at `u = at.x`, through one new
    /// vertex, as one loop running round one whole period in each direction counter-clockwise
    /// about the natural normal: round the axis, round the tube, back round the axis, back
    /// round the tube.
    fn torus_box(
        &mut self,
        entity: u64,
        surface: &Surface,
        at: Point2,
    ) -> Result<Vec<(EdgeId, Sense)>> {
        let seamless = || BuildError::Pending {
            entity,
            waits: Waits::Seamless,
        };
        let on = |du: f64, dv: f64| {
            surface.point(Point2 {
                x: at.x + du,
                y: at.y + dv,
            })
        };
        let v = self.draft.add_vertex(VertexRecord::new(on(0.0, 0.0)))?;
        // Each circle through the surface's points at quarter turns of one parameter from
        // `at`, the other held: its centre midway between the opposite points, its x axis to
        // the start, its normal so that it runs the way the parameter does.
        let mut uses = Vec::with_capacity(2);
        for along in [0, 1] {
            let p = |t: f64| if along == 0 { on(t, 0.0) } else { on(0.0, t) };
            let (a, q, h) = (p(0.0), p(0.25), p(0.5));
            let c = a + (h - a) * 0.5;
            let x = a - c;
            let frame = Frame::new(c, x.cross(q - c), x).ok_or_else(seamless)?;
            let circle = Circle::new(frame, Length::from_mm(x.length()), Sense::Forward)
                .map_err(|_| seamless())?;
            let interval = Extent1d::new(0.0, core::f64::consts::TAU).ok_or_else(seamless)?;
            let curve = Curve::Circle(circle);
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                [v, v],
            ))?;
            self.edges.push(EdgeIn {
                entity,
                id,
                curve,
                interval,
                ends: [v, v],
                file: false,
                owed: None,
            });
            uses.push(id);
        }
        let [ring, tube] = uses[..] else {
            return Err(seamless());
        };
        Ok(vec![
            (ring, Sense::Forward),
            (tube, Sense::Forward),
            (ring, Sense::Reversed),
            (tube, Sense::Reversed),
        ])
    }

    /// Whether every point of `points` is at one of the poles `ps`.
    fn at_poles(&self, points: &[VertexId], ps: &[Pole]) -> bool {
        let reach = self.allowance();
        points.iter().all(|&v| {
            self.point_of(v)
                .is_some_and(|p| ps.iter().any(|q| (p - q.point).length() <= reach))
        })
    }

    /// The `u` of a meridian of a sphere clear of every loop of `loops` (none winding round
    /// its axis): the middle of the widest range of angles about the axis none of their
    /// pieces reaches, read from the edges' exact forms ([`Self::hull`]); `None` where the
    /// loops leave no angle free.
    fn clear_meridian(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        points: &[VertexId],
    ) -> Option<f64> {
        // No loop is the seam's own.
        let none = loops.len();
        let (frame, blocked) = self.hull(surface, loops, points, [none, none])?;
        blocked.widest_clear().map(|a| frame.u_at(a))
    }

    /// A surface closed at two poles (a sphere, or a revolution whose generator ends on its
    /// axis) bounded by points alone, or by points and loops a meridian at `u` misses: that
    /// meridian, from the lower pole to the upper.
    fn whole_meridian(
        &mut self,
        surface: &Surface,
        points: &mut Vec<VertexId>,
        u: f64,
    ) -> Result<Option<Seam>> {
        let [south, north] = poles(surface)[..] else {
            return Ok(None);
        };
        let Some((curve, interval)) = seam_curve(
            surface,
            Point2 { x: u, y: south.v },
            Point2 { x: u, y: north.v },
        ) else {
            return Ok(None);
        };
        let va = self.pole_vertex(south.point, points)?;
        let vb = self.pole_vertex(north.point, points)?;
        Ok(Some(Seam {
            a: None,
            va,
            b: None,
            vb,
            curve,
            interval,
            owed: None,
        }))
    }

    /// A NURBS surface closed round `u` alone with a pole at each end of `v` (its `ps`), whole:
    /// its first column from the one to the other ([`Self::whole_meridian`]). `None` for any
    /// other surface, and where the two poles are one point within the allowance, which bounds
    /// nothing.
    fn whole_spline(
        &mut self,
        surface: &Surface,
        ps: &[Pole],
        points: &mut Vec<VertexId>,
    ) -> Result<Option<Seam>> {
        let (Surface::Nurbs(n), [south, north]) = (surface, ps) else {
            return Ok(None);
        };
        if (south.point - north.point).length() <= self.allowance() {
            return Ok(None);
        }
        self.whole_meridian(surface, points, n.knot_vector(ParamAxis::U).ends().0)
    }

    /// One loop winding once round a sphere's, a cone's or a closed NURBS surface's axis: a
    /// seam from one of its vertices to the pole on the face's side.
    fn seam_to_pole(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        pers: [Option<f64>; 2],
        hull: Option<&(Perpendicular, Blocked)>,
        points: &mut Vec<VertexId>,
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        if !matches!(
            surface,
            Surface::Sphere(_) | Surface::Cone(_) | Surface::Nurbs(_)
        ) && !matches!(surface, Surface::Torus(t) if t.pole().is_some()
        ) && revolution(surface).is_none()
        {
            return Ok(None);
        }
        let Some(la) = lifted.get(a) else {
            return Ok(None);
        };
        let [tu, tv] = la.turns;
        if tv != 0 || tu.abs() != 1 {
            return Ok(None);
        }
        // About the natural normal the face lies left of its loop: `+v` of a loop running `+u`.
        let side = tu.signum() as f64;
        let (sum, n) = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .fold((0.0, 0.0), |(s, n), p| (s + p.y, n + 1.0));
        let mean = sum / n;
        // On a surface closed round `v` too (a horn torus), the pole's copy next on the
        // face's side of the loop.
        let Some(pole) = poles(surface)
            .into_iter()
            .map(|p| match pers[1] {
                Some(pv) => Pole {
                    v: mean + side * ((p.v - mean) * side).rem_euclid(pv),
                    ..p
                },
                None => p,
            })
            .find(|p| (p.v - mean) * side > 0.0)
        else {
            return Ok(None);
        };
        if let Some((frame, blocked)) = hull {
            return self.once_start(
                surface, la, a, pole, side, frame, blocked, pers, points, work,
            );
        }
        if revolution(surface).is_some() {
            // A revolution's seam lies on the quarter line at its generator (the pin's
            // `pole_seam` from `seam_start` at 0): a vertex of the loop there, else the loop
            // split where it crosses it.
            let Some(pu) = pers[0] else { return Ok(None) };
            let Some((u, t, pa)) = self.on_line(surface, la, 0, 0.0, pu, pers, work) else {
                return Ok(None);
            };
            let (edge, start) = (u.edge, u.start);
            let span = (pole.v - pa.y) * side;
            if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                return Ok(None);
            }
            let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                return Ok(None);
            };
            let va = match t {
                None => start,
                Some(t) => match self.vertex_at(edge, t)? {
                    Some(v) => v,
                    None => return Ok(None),
                },
            };
            let vb = self.pole_vertex(pole.point, points)?;
            return Ok(Some(Seam {
                a: Some(a),
                va,
                b: None,
                vb,
                curve,
                interval,
                owed: None,
            }));
        }
        for u in &la.uses {
            let Some(pa) = u.first() else { continue };
            let span = (pole.v - pa.y) * side;
            if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                continue;
            }
            let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                continue;
            };
            let vb = self.pole_vertex(pole.point, points)?;
            return Ok(Some(Seam {
                a: Some(a),
                va: u.start,
                b: None,
                vb,
                curve,
                interval,
                owed: None,
            }));
        }
        // No vertex sees the pole (the pin's #22812: arcs passing near the pole fan out round
        // it, so the loop passes the vertices' angles more than once): the seam starts where
        // the loop crosses the middle of the widest gap between its samples' angles, the edge
        // split there.
        let Some(pu) = pers[0] else { return Ok(None) };
        let mut angles: Vec<f64> = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .map(|p| p.x.rem_euclid(pu))
            .collect();
        angles.sort_by(f64::total_cmp);
        let mut gaps: Vec<(f64, f64)> = angles
            .iter()
            .zip(angles.iter().cycle().skip(1))
            .map(|(&lo, &hi)| {
                let w = (hi - lo).rem_euclid(pu);
                (w, lo + 0.5 * w)
            })
            .collect();
        gaps.sort_by(|x, y| y.0.total_cmp(&x.0));
        for &(_, c) in gaps.iter().take(4) {
            for u in &la.uses {
                let Some(t) = crossing(u, 0, c, pu) else {
                    continue;
                };
                let (t, pa) = if u.exact {
                    (t, u.at(t))
                } else {
                    match self.foot_crossing(surface, u, 0, c, t, pers, work) {
                        Some(x) => x,
                        None => continue,
                    }
                };
                let span = (pole.v - pa.y) * side;
                if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                    continue;
                }
                let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                    continue;
                };
                let edge = u.edge;
                let Some(e) = self.edge_in(edge) else {
                    continue;
                };
                let (iv, [e0, e1]) = (e.interval, e.ends);
                let eps = 1e-9 * iv.length();
                let va = if (t - iv.min()).abs() <= eps {
                    e0
                } else if (t - iv.max()).abs() <= eps {
                    e1
                } else {
                    let Some((v, _)) = self.split(edge, t, None)? else {
                        continue;
                    };
                    v
                };
                let vb = self.pole_vertex(pole.point, points)?;
                return Ok(Some(Seam {
                    a: Some(a),
                    va,
                    b: None,
                    vb,
                    curve,
                    interval,
                    owed: None,
                }));
            }
        }
        Ok(None)
    }

    /// [`Self::seam_to_pole`] on a cone or a sphere (the pin's `once_start`): the seam from
    /// loop `la` (index `a`) to `pole` starts at an angle about the axis the loop passes only
    /// once ([`Self::hull`]: every piece's angle runs one way there and no other piece reaches
    /// it), so the loop followed from the seam covers exactly one turn. A loop that turns back
    /// partway round (an edge across a drill point cut by another) covers the angles it turns
    /// back over three times; a seam among them leaves it more than a turn wide. The first
    /// vertex off the pole at such an angle, else the loop split where it crosses the middle
    /// of the widest range of them, found on the piece that passes it (the kernel solves where
    /// its angle reaches the middle on the piece itself: samples miss it near a pole, where the
    /// angle turns fast along the edge). Where the pieces leave no angle known to be passed
    /// once (a piece whose hull reaches round the axis), the first vertex off the pole.
    #[allow(clippy::too_many_arguments)]
    fn once_start(
        &mut self,
        surface: &Surface,
        la: &Lifted,
        a: usize,
        pole: Pole,
        side: f64,
        frame: &Perpendicular,
        blocked: &Blocked,
        pers: [Option<f64>; 2],
        points: &mut Vec<VertexId>,
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        let reach = self.allowance();
        let poles = poles(surface);
        let off_pole = |s: &Self, v: VertexId| {
            s.point_of(v)
                .is_some_and(|p| poles.iter().all(|q| (p - q.point).length() > reach))
        };
        let seam = |s: &mut Self, va: VertexId, pa: Point2, points: &mut Vec<VertexId>| {
            if (pole.v - pa.y) * side <= 0.0 {
                return Ok(None);
            }
            let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                return Ok(None);
            };
            let vb = s.pole_vertex(pole.point, points)?;
            Ok(Some(Seam {
                a: Some(a),
                va,
                b: None,
                vb,
                curve,
                interval,
                owed: None,
            }))
        };
        let mut first = None;
        for u in &la.uses {
            let Some(pa) = u.first() else { continue };
            if !off_pole(self, u.start) {
                continue;
            }
            first = first.or(Some((u.start, pa)));
            if blocked.clear(frame.angle_at(pa.x)) {
                return seam(self, u.start, pa, points);
            }
        }
        let Some((v0, p0)) = first else {
            return Ok(None);
        };
        let Some(middle) = blocked.widest_clear() else {
            return seam(self, v0, p0, points);
        };
        let Some(pu) = pers[0] else { return Ok(None) };
        let c = frame.u_at(middle);
        // No blocked arc reaches the middle, so the loop passes it on one piece, whose angle
        // runs one way and spans under half a turn.
        for u in &la.uses {
            let Some(e) = self.edge_in(u.edge) else {
                continue;
            };
            let (ends, Ok(form)) = (e.ends, e.curve.nurbs_form(e.interval)) else {
                continue;
            };
            let found = frame
                .pieces(Some(&form.curve), reach)
                .into_iter()
                .filter(|p| p.runs.is_some() && !(Blocked { arcs: vec![p.arc] }).clear(middle))
                .find_map(|p| match frame.meet(&form.curve, p.on, middle) {
                    Some(Meet::At { point, t }) => Some((point, form.map.from_form(t))),
                    _ => None,
                });
            let Some((point, t)) = found else { continue };
            let at = if u.exact {
                Some((t, u.at(t)))
            } else {
                self.foot_crossing(surface, u, 0, c, t, pers, work)
            };
            let Some((t, at)) = at else { continue };
            let pa = with(at, 0, c + ((at.x - c) / pu).round() * pu);
            let end = ends.into_iter().find(|&v| {
                self.point_of(v)
                    .is_some_and(|q| (q - point).length() <= reach)
            });
            let va = match end {
                Some(v) => Some(v),
                None => self.vertex_at(u.edge, t)?,
            };
            let Some(va) = va else { continue };
            return seam(self, va, pa, points);
        }
        Ok(None)
    }

    /// Where loop `l` meets the iso line `k = c` (modulo the period `pk`): a use's vertex
    /// whose foot is within the zone of the line on the surface, or within the vertex's own
    /// distance from the surface (the pin's `seam_start` tolerance, as [`Self::band`] reads a
    /// vertex on a line), else the loop's first crossing of the line, as the use, the curve's
    /// parameter and the lifted point on the line.
    #[allow(clippy::too_many_arguments)]
    fn on_line<'l>(
        &self,
        surface: &Surface,
        l: &'l Lifted,
        k: usize,
        c: f64,
        pk: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
    ) -> Option<(&'l Use, Option<f64>, Point2)> {
        let zone = self.doc.resolution().zone().mm();
        for u in &l.uses {
            let Some(p) = u.first() else { continue };
            let line = c + ((co(p, k) - c) / pk).round() * pk;
            let on = with(p, k, line);
            let foot = surface.point(p);
            let off = self.point_of(u.start).map_or(0.0, |q| (q - foot).length());
            let reach = zone.max(off).min(MAX_TOLERANCE);
            if (surface.point(on) - foot).length() <= reach {
                return Some((u, None, on));
            }
        }
        for u in &l.uses {
            let Some(t) = crossing(u, k, c, pk) else {
                continue;
            };
            let (t, at) = if u.exact {
                (t, u.at(t))
            } else {
                match self.foot_crossing(surface, u, k, c, t, pers, work) {
                    Some(x) => x,
                    None => continue,
                }
            };
            let line = c + ((co(at, k) - c) / pk).round() * pk;
            return Some((u, Some(t), with(at, k, line)));
        }
        None
    }

    /// The vertex at the curve parameter `t` of `edge`: an end's within rounding of it, else
    /// a new one the edge is split at.
    fn vertex_at(&mut self, edge: EdgeId, t: f64) -> Result<Option<VertexId>> {
        let Some(e) = self.edge_in(edge) else {
            return Ok(None);
        };
        let (iv, [e0, e1]) = (e.interval, e.ends);
        let eps = 1e-9 * iv.length();
        if (t - iv.min()).abs() <= eps {
            return Ok(Some(e0));
        }
        if (t - iv.max()).abs() <= eps {
            return Ok(Some(e1));
        }
        Ok(self.split(edge, t, None)?.map(|(v, _)| v))
    }

    /// [`Self::band`]'s seam on the iso line `k = c`: from where loop `a` meets it to where
    /// loop `b` does, along the face's `side`, each loop split there where it has no vertex;
    /// `None`, nothing split, where a loop misses the line, another loop blocks it, or the
    /// seam would be no longer than the allowance (the pin's `long`: an edge of the face is
    /// longer than its tolerance). `from` names, for either loop, the use whose vertex the seam
    /// starts at (the pin's seam from a vertex), the line being through it; else where the
    /// loop meets the line is found ([`Self::on_line`]).
    #[allow(clippy::too_many_arguments)]
    fn band_at_line(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        k: usize,
        c: f64,
        side: f64,
        pers: [Option<f64>; 2],
        work: &mut Work<'_>,
        from: [Option<usize>; 2],
        hull: Option<&(Perpendicular, Blocked)>,
    ) -> Result<Option<Seam>> {
        let (Some(la), Some(lb)) = (lifted.get(a), lifted.get(b)) else {
            return Ok(None);
        };
        let Some(pk) = pers.get(k).copied().flatten() else {
            return Ok(None);
        };
        let ps = pers.get(1 - k).copied().flatten();
        let ends = [(la, from[0]), (lb, from[1])].map(|(l, at)| match at {
            Some(j) => at_vertex(l, j),
            None => self.on_line(surface, l, k, c, pk, pers, work),
        });
        let [Some((ua, ta, pa)), Some((ub, tb, pb))] = ends else {
            return Ok(None);
        };
        let mut d = (co(pb, 1 - k) - co(pa, 1 - k)) * side;
        if let Some(ps) = ps {
            d = d.rem_euclid(ps);
        }
        if d.is_nan()
            || d <= 0.0
            || Self::line_blocked(lifted, hull, k, co(pa, k), co(pa, 1 - k), side, d, pers)
        {
            return Ok(None);
        }
        let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
        if (surface.point(end) - surface.point(pa)).length() <= self.allowance() {
            return Ok(None);
        }
        let Some((curve, interval)) = seam_curve(surface, pa, end) else {
            return Ok(None);
        };
        let ((ea, sa), (eb, sb)) = ((ua.edge, ua.start), (ub.edge, ub.start));
        let va = match ta {
            None => Some(sa),
            Some(t) => self.vertex_at(ea, t)?,
        };
        let vb = match tb {
            None => Some(sb),
            Some(t) => self.vertex_at(eb, t)?,
        };
        let (Some(va), Some(vb)) = (va, vb) else {
            return Ok(None);
        };
        Ok(Some(Seam {
            a: Some(a),
            va,
            b: Some(b),
            vb,
            curve,
            interval,
            owed: None,
        }))
    }

    /// Two loops winding once each, opposite ways in one direction: a seam along an iso line
    /// from a vertex of the first to the second, split at the crossing where it has no
    /// vertex there.
    fn band(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        b: usize,
        pers: [Option<f64>; 2],
        hull: Option<&(Perpendicular, Blocked)>,
        work: &mut Work<'_>,
    ) -> Result<Option<Seam>> {
        let (Some(la), Some(lb)) = (lifted.get(a), lifted.get(b)) else {
            return Ok(None);
        };
        let k = match (la.turns, lb.turns) {
            ([ta, 0], [tb, 0]) if ta.abs() == 1 && tb == -ta => 0,
            ([0, ta], [0, tb]) if ta.abs() == 1 && tb == -ta => 1,
            _ => return Ok(None),
        };
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return Ok(None) };
        let ta = if k == 0 { la.turns[0] } else { la.turns[1] };
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        let side = if k == 0 { ta.signum() } else { -ta.signum() } as f64;
        let zone = self.doc.resolution().zone().mm();
        // The span from `pa` to the crossing `pb` along the face's side, if any.
        let span = |pa: Point2, pb: Point2| {
            let mut d = (co(pb, 1 - k) - co(pa, 1 - k)) * side;
            if let Some(ps) = ps {
                d = d.rem_euclid(ps);
            }
            (d > 0.0).then_some(d)
        };
        // On a NURBS face, the pin's spline seam (`band_seam` `Kind::Iso`, `seam_start`,
        // PF1068): the form's own start line in the winding direction, both loops starting
        // there, split where they have no vertex on it. A seam elsewhere leaves a use running
        // across the period's end of the form, which its pcurve cannot follow.
        if let Surface::Nurbs(n) = surface {
            let axis = if k == 0 { ParamAxis::U } else { ParamAxis::V };
            let c = n.knot_vector(axis).ends().0;
            if let Some(seam) = self.band_at_line(
                surface,
                lifted,
                [a, b],
                k,
                c,
                side,
                pers,
                work,
                [None; 2],
                None,
            )? {
                return Ok(Some(seam));
            }
        }
        // On a revolution, the pin's `band_seam` `Kind::Revolved`: the meridian on the first
        // quarter line no other loop reaches, both loops starting there (split where they have
        // no vertex on it); a quarter line's meridian is the generator turned exactly.
        if revolution(surface).is_some() {
            if k != 0 {
                return Ok(None);
            }
            for q in 0..4u8 {
                if let Some(seam) = self.band_at_line(
                    surface,
                    lifted,
                    [a, b],
                    0,
                    0.25 * f64::from(q) * pk,
                    side,
                    pers,
                    work,
                    [None; 2],
                    None,
                )? {
                    return Ok(Some(seam));
                }
            }
            return Ok(None);
        }
        // First a vertex of the second loop on the iso line through a vertex of the first: within
        // the zone of it, or within the vertex's own distance from the surface of its foot (the
        // pin's `seam_start`): a surface a little off its edges puts each loop's vertex that far
        // off every line of it, and the loop then crosses the line too near the vertex for a
        // split. The gaps step raises the vertex to the seam's end.
        for ua in &la.uses {
            let Some(pa) = ua.first() else { continue };
            let c = co(pa, k);
            for ub in &lb.uses {
                let Some(pb) = ub.first() else { continue };
                let on = with(pb, k, c);
                let foot = surface.point(pb);
                // On a NURBS face only: the pin widens only its spline seam's (`Kind::Iso`).
                let off = match surface {
                    Surface::Nurbs(_) => {
                        self.point_of(ub.start).map_or(0.0, |p| (p - foot).length())
                    }
                    _ => 0.0,
                };
                let reach = zone.max(off).min(MAX_TOLERANCE);
                if (surface.point(on) - foot).length() > reach {
                    continue;
                }
                let Some(d) = span(pa, on) else { continue };
                if Self::line_blocked(lifted, hull, k, c, co(pa, 1 - k), side, d, pers) {
                    continue;
                }
                // The pin's `long`: the seam is longer than the allowance.
                let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
                if (surface.point(end) - surface.point(pa)).length() <= self.allowance() {
                    continue;
                }
                if let Some((curve, interval)) = seam_curve(surface, pa, end) {
                    return Ok(Some(Seam {
                        a: Some(a),
                        va: ua.start,
                        b: Some(b),
                        vb: ub.start,
                        curve,
                        interval,
                        owed: None,
                    }));
                }
            }
        }
        // Then a vertex of either loop, the first's first, and where the iso line through it
        // meets the other, split there (the pin's `band_seam` from a vertex).
        for (side_of, l) in [(0, la), (1, lb)] {
            for (j, u) in l.uses.iter().enumerate().take(MAX_RULINGS) {
                let Some(p) = u.first() else { continue };
                let mut from = [None; 2];
                if let Some(f) = from.get_mut(side_of) {
                    *f = Some(j);
                }
                let c = co(p, k);
                if let Some(seam) =
                    self.band_at_line(surface, lifted, [a, b], k, c, side, pers, work, from, hull)?
                {
                    return Ok(Some(seam));
                }
            }
        }
        // Else the middle of the widest range of the turn nothing blocks, both loops split
        // there (the pin's `blocked_angles` and `Blocked::widest_clear`), read from the
        // pieces' hulls where the face has them ([`Self::hull`]); none left, the band's seam
        // runs through its other loops ([`Self::band_through`]).
        if let Some((frame, h)) = hull {
            let Some(middle) = h.widest_clear() else {
                return Ok(None);
            };
            return self.band_at_line(
                surface,
                lifted,
                [a, b],
                k,
                frame.u_at(middle),
                side,
                pers,
                work,
                [None; 2],
                hull,
            );
        }
        // On another surface, from the lifted loops (the pin has no seam there): every other loop's
        // whole reach, and each use of the two whose coordinate does not run one way along
        // it (a ruling: a seam there would run along it), read from the lifted chains. With
        // nothing blocked, the line at 0 (the pin's frame angle 0). The seam is then checked
        // against every loop ([`Self::blocked`]).
        let mut spans: Vec<(f64, f64)> = Vec::new();
        let reach = |pts: &mut dyn Iterator<Item = f64>| {
            pts.fold((f64::INFINITY, f64::NEG_INFINITY), |(x, y), g| {
                (x.min(g), y.max(g))
            })
        };
        let span_of = |(lo, hi): (f64, f64)| {
            let start = (lo / pk).rem_euclid(1.0);
            (hi - lo < pk).then_some((start, start + (hi - lo) / pk))
        };
        for (i, l) in lifted.iter().enumerate() {
            if i == a || i == b {
                for u in &l.uses {
                    let ks: Vec<f64> = u.pts.iter().map(|&p| co(p, k)).collect();
                    let runs = ks.windows(2).all(|w| matches!(w, [x, y] if y > x))
                        || ks.windows(2).all(|w| matches!(w, [x, y] if y < x));
                    if !runs {
                        let Some(sp) = span_of(reach(&mut ks.iter().copied())) else {
                            return Ok(None);
                        };
                        spans.push(sp);
                    }
                }
                continue;
            }
            let Some(sp) = span_of(reach(
                &mut l.uses.iter().flat_map(|u| &u.pts).map(|&p| co(p, k)),
            )) else {
                return Ok(None);
            };
            spans.push(sp);
        }
        let middle = if spans.is_empty() {
            Some(0.0)
        } else {
            widest_free(&spans, 0.0)
        };
        if let Some(middle) = middle {
            return self.band_at_line(
                surface,
                lifted,
                [a, b],
                k,
                middle * pk,
                side,
                pers,
                work,
                [None; 2],
                None,
            );
        }
        Ok(None)
    }

    /// The seam of a band on a cylinder or a cone between its winding loops `la` and `lb` (the
    /// face on `la`'s left) when its other loops together reach every angle, so no ruling from
    /// one to the other misses them (pin `seam_through_loops`, #25089: a tube with windows
    /// overlapping in angle). The seam runs along one ruling through the loops it crosses:
    /// from `la` up to the first other loop, on from where the ruling leaves it to the next, and
    /// so on to `lb`, each stretch a seam edge joining the loops at its ends, as
    /// [`Self::add_seam`] joins two. Cut so, the band with its holes is one disc in `(u, v)`
    /// (J. Erickson and S. Har-Peled, "Optimally cutting a surface into a disk", Discrete
    /// Comput. Geom. 31 (2004) 37-59): no window is crossed twice in one stretch, which would cut
    /// a piece off.
    ///
    /// The rulings tried are the middles of the ranges between the loops' vertices' angles,
    /// widest first. One is taken where its crossings, from `la` up, are one of `la`, two of each
    /// other loop it meets, one after the other and each loop once, and one of `lb`, each
    /// further than the zone from the next. Each crossing is at a vertex of its edge or splits
    /// the edge there. Any other shape waits ([`Waits::Seamless`]).
    fn band_through(
        &mut self,
        fi: usize,
        entity: u64,
        surface: &Surface,
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        pers: [Option<f64>; 2],
    ) -> Result<()> {
        let seamless = || {
            Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            })
        };
        let Some(la) = lifted.get(a) else {
            return seamless();
        };
        let k = match la.turns {
            [t, 0] if t.abs() == 1 => 0,
            [0, t] if t.abs() == 1 => 1,
            _ => return seamless(),
        };
        let Some(pk) = pers.get(k).copied().flatten() else {
            return seamless();
        };
        let ps = pers.get(1 - k).copied().flatten();
        let ta = la.turns.get(k).copied().unwrap_or(0);
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        let side = if k == 0 { ta.signum() } else { -ta.signum() } as f64;
        let zone = self.doc.resolution().zone().mm();
        // Each other loop must wind round nothing: a hole in the band.
        if lifted
            .iter()
            .enumerate()
            .any(|(i, l)| i != a && i != b && l.turns != [0, 0])
        {
            return seamless();
        }
        // The angles of the loops' vertices, and the ranges between them round the turn,
        // widest first.
        let mut ends: Vec<f64> = lifted
            .iter()
            .flat_map(|l| &l.uses)
            .filter_map(Use::first)
            .map(|p| co(p, k).rem_euclid(pk))
            .collect();
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let mut ranges: Vec<(f64, f64)> = Vec::with_capacity(ends.len());
        for (i, &x) in ends.iter().enumerate() {
            let next = ends
                .get(i + 1)
                .copied()
                .or_else(|| ends.first().map(|f| f + pk));
            if let Some(y) = next {
                ranges.push((y - x, x + 0.5 * (y - x)));
            }
        }
        ranges.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.total_cmp(&y.1)));
        // (height along the face's side from `la`, loop, edge, curve parameter, uv point).
        let mut chosen: Option<Vec<Crossed>> = None;
        for &(width, c) in ranges.iter().take(MAX_RULINGS) {
            if width.is_nan() || width <= 0.0 {
                break;
            }
            let mut found = Vec::new();
            for (li, l) in lifted.iter().enumerate() {
                for u in &l.uses {
                    for t in crossings(u, k, c, pk) {
                        found.push((li, u.edge, t, u.at(t)));
                    }
                }
            }
            let Some(&(_, _, _, from)) = found.iter().find(|x| x.0 == a) else {
                continue;
            };
            let height = |p: Point2| {
                let mut d = (co(p, 1 - k) - co(from, 1 - k)) * side;
                if let Some(ps) = ps {
                    d = d.rem_euclid(ps);
                }
                d
            };
            let mut crossed: Vec<Crossed> = found
                .into_iter()
                .map(|(li, e, t, p)| (height(p), li, e, t, p))
                .collect();
            crossed.sort_by(|x, y| x.0.total_cmp(&y.0));
            let n = crossed.len();
            let loop_at = |i: usize| crossed.get(i).map(|x| x.1);
            let mut ordered = n >= 4
                && n.is_multiple_of(2)
                && loop_at(0) == Some(a)
                && n.checked_sub(1).and_then(loop_at) == Some(b);
            let mut others: Vec<usize> = Vec::new();
            for i in (1..n.saturating_sub(1)).step_by(2) {
                let (Some(x), Some(y)) = (loop_at(i), loop_at(i + 1)) else {
                    ordered = false;
                    break;
                };
                ordered &= x == y && x != a && x != b && !others.contains(&x);
                others.push(x);
            }
            let apart = crossed.windows(2).all(|w| match w {
                [p, q] => (surface.point(q.4) - surface.point(p.4)).length() > zone,
                _ => true,
            });
            if ordered && apart {
                chosen = Some(crossed);
                break;
            }
        }
        let Some(crossed) = chosen else {
            return seamless();
        };
        // Each crossing's vertex: an end of its edge it is at, else a split of the edge there.
        // An edge met twice is split at its higher parameter first, so its lower crossing is on
        // the first piece.
        let mut vertex: Vec<Option<VertexId>> = vec![None; crossed.len()];
        let mut cuts: Vec<(EdgeId, f64, usize)> = Vec::new();
        for (i, &(_, _, e, t, _)) in crossed.iter().enumerate() {
            let Some(x) = self.edge_in(e) else {
                return seamless();
            };
            let (iv, [e0, e1]) = (x.interval, x.ends);
            let eps = 1e-9 * iv.length();
            let at = if (t - iv.min()).abs() <= eps {
                Some(e0)
            } else if (t - iv.max()).abs() <= eps {
                Some(e1)
            } else {
                cuts.push((e, t, i));
                None
            };
            if let Some(slot) = vertex.get_mut(i) {
                *slot = at;
            }
        }
        cuts.sort_by(|x, y| x.0.cmp(&y.0).then(y.1.total_cmp(&x.1)));
        if cuts.len() > MAX_SPLITS {
            return seamless();
        }
        let mut now: Vec<(EdgeId, EdgeId)> = Vec::new();
        for (e, t, i) in cuts {
            let id = now.iter().rev().find(|x| x.0 == e).map_or(e, |x| x.1);
            let Some((v, [lower, _])) = self.split(id, t, None)? else {
                return seamless();
            };
            now.push((e, lower));
            if let Some(slot) = vertex.get_mut(i) {
                *slot = Some(v);
            }
        }
        // The stretches inside the face, from the lowest: each joins the loops at its ends.
        for (pair, ends) in crossed.chunks(2).zip(vertex.chunks(2)) {
            let ([lo, hi], [Some(va), Some(vb)]) = (pair, ends) else {
                return seamless();
            };
            let start = with(lo.4, k, c_of(lo.4, k, pk, crossed.first().map(|x| x.4)));
            let end = with(start, 1 - k, co(start, 1 - k) + (hi.0 - lo.0) * side);
            let Some((curve, interval)) = seam_curve(surface, start, end) else {
                return seamless();
            };
            let (Some(sa), Some(sb)) = (self.loop_of(fi, *va), self.loop_of(fi, *vb)) else {
                return seamless();
            };
            if sa == sb {
                return seamless();
            }
            self.add_seam(
                fi,
                entity,
                Seam {
                    a: Some(sa),
                    va: *va,
                    b: Some(sb),
                    vb: *vb,
                    curve,
                    interval,
                    owed: None,
                },
            )?;
        }
        Ok(())
    }

    /// The loop of face `fi` with a use that leaves vertex `v`.
    fn loop_of(&self, fi: usize, v: VertexId) -> Option<usize> {
        let f = self.faces.get(fi)?;
        f.loops
            .iter()
            .position(|l| l.iter().any(|&u| self.start_of(u) == Some(v)))
    }

    /// Adds `seam` to face `fi` as an edge of its entity, and makes its loops one: the first
    /// loop from the seam's start, the seam, the second loop from its end, the seam back.
    fn add_seam(&mut self, fi: usize, entity: u64, seam: Seam) -> Result<()> {
        let ends = [seam.va, seam.vb];
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: seam.curve.clone(),
                interval: seam.interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve: seam.curve,
            interval: seam.interval,
            ends,
            file: false,
            owed: seam
                .owed
                .or_else(|| self.faces.get(fi).and_then(|f| pole_owed(&f.surface))),
        });
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let natural = f.natural;
        let nat = |l: &Vec<(EdgeId, Sense)>| if natural { l.clone() } else { reversed(l) };
        let from = |l: Option<usize>, v: VertexId| -> Option<Vec<(EdgeId, Sense)>> {
            let Some(l) = l else { return Some(Vec::new()) };
            let uses = nat(f.loops.get(l)?);
            let at = uses.iter().position(|&u| self.start_of(u) == Some(v))?;
            Some(
                uses.iter()
                    .cycle()
                    .skip(at)
                    .take(uses.len())
                    .copied()
                    .collect(),
            )
        };
        let (Some(first), Some(second)) = (from(seam.a, seam.va), from(seam.b, seam.vb)) else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        let mut merged = first;
        merged.push((id, Sense::Forward));
        merged.extend(second);
        merged.push((id, Sense::Reversed));
        if !natural {
            merged = reversed(&merged);
        }
        let mut gone: Vec<usize> = seam.a.into_iter().chain(seam.b).collect();
        gone.sort_unstable();
        if let Some(f) = self.faces.get_mut(fi) {
            for &g in gone.iter().rev() {
                if g < f.loops.len() {
                    f.loops.remove(g);
                }
            }
            f.loops.insert(0, merged);
            f.points.retain(|v| !ends.contains(v));
        }
        Ok(())
    }
}

/// Whether an edge that has no pcurve for this reason is followed by its feet on the surface
/// ([`Assembler::lift`]); for any other its loop does not lift.
fn followed_by_feet(e: &PcurveError) -> bool {
    matches!(
        e,
        PcurveError::NoClosedForm { .. }
            | PcurveError::NotOnSurface { .. }
            | PcurveError::Inexact { .. }
    )
}

/// Where a reader takes `surface` to have poles: a vertex goes where an edge passes one.
pub(crate) fn pole_points(surface: &Surface) -> impl Iterator<Item = Point3> + use<> {
    poles(surface).into_iter().map(|q| q.point)
}

/// Whether a reader takes two spheres for one within `reach`: it then asks each of two faces on
/// them that share an edge about the other's loops.
pub(crate) fn one_ball(a: &Sphere, b: &Sphere, reach: f64) -> bool {
    outside::same_sphere(a, b, reach)
}

/// Whether a sphere's face bounded by a point at a pole and by rims made of `edges` (each its curve
/// over its interval, as the reader has them: [`edge_as_read`](super::edge_as_read)) has room for a
/// seam, so that the file need not have one (the writer's `unseamed`), for every reader whose
/// tolerance is from `tol` to `times` that. A meridian is clear of them all as
/// [`Assembler::clear_meridian`] finds it, and no edge runs more than a quarter turn round the axis
/// between two of the points [`Assembler::lift`] follows it by. A rim just beside a pole does, and a
/// reader that follows it by points may take it for one that runs round the pole.
///
/// The pieces are the ones the reader takes at `tol`, each widened for the largest tolerance. Where
/// one of them might be halved between the two there is no answer for all, and so no room
/// ([`Piece::blocked_up_to`]). An edge has to lift ([`Assembler::lift`]) at both ends of the range:
/// a form that is proved clear of the poles there is so in between.
///
/// The angles are measured from the clear meridian, which no edge reaches, so they run on without
/// a jump.
pub(crate) fn seam_has_room(
    surface: &Surface,
    edges: &[(Curve, Extent1d)],
    tol: f64,
    times: f64,
) -> bool {
    let Some(frame) = Perpendicular::of(surface) else {
        return false;
    };
    let arcs: Option<Vec<[f64; 2]>> = edges
        .iter()
        .flat_map(|(curve, over)| {
            let form = curve.nurbs_form(*over).ok();
            frame.pieces(form.as_ref().map(|f| &*f.curve), tol)
        })
        .map(|p| p.blocked_up_to(times))
        .collect();
    let Some(clear) = arcs.and_then(|arcs| Blocked { arcs }.widest_clear()) else {
        return false;
    };
    let lifts = |curve: &Curve, over: Extent1d, zone: f64| {
        Resolution::new(Length::from_mm(zone)).is_some_and(|res| {
            pcurve_of(curve, surface, over, res).map_or_else(|e| followed_by_feet(&e), |_| true)
        })
    };
    edges.iter().all(|(curve, over)| {
        if ![tol, tol * times]
            .iter()
            .all(|&zone| lifts(curve, *over, zone))
        {
            return false;
        }
        let at = |i: usize| {
            let t = over.min() + (over.max() - over.min()) * (i as f64 / STEPS as f64);
            (frame.angle(curve.point(t)) - clear).rem_euclid(core::f64::consts::TAU)
        };
        (0..STEPS).all(|i| (at(i + 1) - at(i)).abs() <= FRAC_PI_2)
    })
}

/// The middle of the widest stretch of one turn (`[0, 1)`, periodic) that none of `spans`
/// covers, each span `(lo, hi)` with `lo` in `[0, 1)` and `hi - lo < 1`, when the middle is
/// clear of them by more than `clear` (the pin's `widest_free`, read from extents, not
/// samples, and its `Blocked::widest_clear`); `None` otherwise. A span past the turn's end
/// covers the start of the next turn too, as the pin's `widest_clear` merges it.
fn widest_free(spans: &[(f64, f64)], clear: f64) -> Option<f64> {
    let mut spans: Vec<(f64, f64)> = spans
        .iter()
        .flat_map(|&(lo, hi)| {
            let tail = (hi > 1.0).then_some((0.0, hi - 1.0));
            [Some((lo, hi.min(1.0))), tail]
        })
        .flatten()
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(first, _) = spans.first()?;
    // Sweep once round from the first start: the end reached so far, and the widest gap.
    let mut reach = f64::NEG_INFINITY;
    let mut best: Option<(f64, f64)> = None;
    for &(lo, hi) in &spans {
        if reach > f64::NEG_INFINITY && lo > reach && best.is_none_or(|(g, _)| lo - reach > g) {
            best = Some((lo - reach, reach));
        }
        reach = reach.max(hi);
    }
    // The gap from the last end round to the first start.
    let wrap_gap = first + 1.0 - reach;
    if wrap_gap > 0.0 && best.is_none_or(|(g, _)| wrap_gap > g) {
        best = Some((wrap_gap, reach));
    }
    let (gap, from) = best?;
    (0.5 * gap > clear).then(|| (from + 0.5 * gap).rem_euclid(1.0))
}

/// Use `j` of loop `l` at its vertex, as [`Assembler::on_line`] gives a meeting.
fn at_vertex(l: &Lifted, j: usize) -> Option<(&Use, Option<f64>, Point2)> {
    let u = l.uses.get(j)?;
    Some((u, None, u.first()?))
}

fn crossing(u: &Use, k: usize, c: f64, pk: f64) -> Option<f64> {
    if let Some(ts) = exact_crossings(u, k, c, pk, true) {
        return ts.first().copied();
    }
    let pairs = u.ts.iter().zip(&u.pts).zip(u.ts.iter().zip(&u.pts).skip(1));
    for ((&t0, &p0), (&t1, &p1)) in pairs {
        let (g0, g1) = (co(p0, k), co(p1, k));
        let (lo, hi) = (g0.min(g1), g0.max(g1));
        let target = c + ((lo - c) / pk).ceil() * pk;
        if target > hi {
            continue;
        }
        let f = |t: f64| co(u.at(t), k) - target;
        let (mut a, mut b) = (t0, t1);
        let mut fa = f(a);
        for _ in 0..60 {
            if fa == 0.0 {
                return Some(a);
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        return Some(0.5 * (a + b));
    }
    None
}

/// A ruling's crossing of a loop: its height along the face's side from the first rim's, the
/// loop, the edge, the edge curve's parameter and the lifted point.
type Crossed = (f64, usize, EdgeId, f64, Point2);

/// The ruling's coordinate `k` at `p`: the ruling through the first crossing `first`, taken
/// to the period `p` lies in, so every stretch lies on one line.
fn c_of(p: Point2, k: usize, pk: f64, first: Option<Point2>) -> f64 {
    let c = first.map_or_else(|| co(p, k), |f| co(f, k));
    c + ((co(p, k) - c) / pk).round() * pk
}

/// Every curve parameter in `u`'s range where its lifted coordinate `k` is `c` modulo `pk`,
/// by bisection between the samples that bracket it: each crossing once, a sample on the line
/// counted with the pair it enters.
fn crossings(u: &Use, k: usize, c: f64, pk: f64) -> Vec<f64> {
    if let Some(ts) = exact_crossings(u, k, c, pk, false) {
        return ts;
    }
    let off = |g: f64| (g - c + 0.5 * pk).rem_euclid(pk) - 0.5 * pk;
    let mut out = Vec::new();
    let pairs = u.ts.iter().zip(&u.pts).zip(u.ts.iter().zip(&u.pts).skip(1));
    for ((&t0, &p0), (&t1, &p1)) in pairs {
        let (d0, d1) = (off(co(p0, k)), off(co(p1, k)));
        // Past the opposite line the offset jumps a period: no crossing there.
        let jump = (d1 - d0).abs();
        if jump.is_nan() || jump >= 0.5 * pk {
            continue;
        }
        if !((d0 < 0.0 && d1 >= 0.0) || (d1 < 0.0 && d0 >= 0.0)) {
            continue;
        }
        let f = |t: f64| off(co(u.at(t), k));
        let (mut a, mut b) = (t0, t1);
        let mut fa = d0;
        for _ in 0..60 {
            if fa == 0.0 {
                break;
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        out.push(if fa == 0.0 { a } else { 0.5 * (a + b) });
    }
    out
}

/// The parameters strictly inside `(lo, hi)` where the coordinate `k` of the closed-form
/// pcurve `pc` turns, so that between them it is monotone; `None` for a kind with no such form
/// here. A uv line is linear in `t`. An angle line's angle coordinate is the arc parameter of
/// an angle linear in `t`, which grows with the angle ([`scx_curve::arcs::Arcs::parameter`]:
/// `tan` of half the angle on each arc, continuous across arcs), and its other coordinate is
/// linear; an angle wave's `u` is the same. A circle's or an ellipse's coordinates, and an
/// angle wave's `v`, are harmonic in `t` ([`harmonic`]), turning where the derivative is zero.
/// A 3-D curve through a chart ([`chart_turns`]) turns where its chart coordinate does.
fn turns_of(pc: &Curve2, k: usize, lo: f64, hi: f64) -> Option<Vec<f64>> {
    let harmonic_k = match pc {
        Curve2::Line(_) | Curve2::AngleLine(_) | Curve2::BoostLine(_) => false,
        Curve2::AngleWave(_) => k == 1,
        Curve2::Circle(_) | Curve2::Ellipse(_) => true,
        Curve2::OnChart(o) => return chart_turns(o, k, lo, hi),
        _ => return None,
    };
    if !harmonic_k {
        return Some(Vec::new());
    }
    let (_, a, b) = harmonic(|t| co(pc.point(t), k));
    // The derivative is `b cos t - a sin t`.
    harmonic_zeros((0.0, b, -a), lo, hi)
}

/// `(m, a, b)` of a function known to be `m + a cos t + b sin t`, from its values at `t` = 0,
/// `pi` and `pi / 2`.
fn harmonic(f: impl Fn(f64) -> f64) -> (f64, f64, f64) {
    let (f0, f1) = (f(0.0), f(PI));
    let m = 0.5 * (f0 + f1);
    (m, 0.5 * (f0 - f1), f(FRAC_PI_2) - m)
}

/// The zeros strictly inside `(lo, hi)` of `m + a cos t + b sin t`, which is
/// `m + r cos(t - phi)` with `r = |(a, b)|` and `phi = atan2(b, a)`: `phi ± acos(-m / r)` and
/// every turn from them. None listed for `r` zero: no zero, or zero everywhere, where the
/// function whose derivative it is stays constant, monotone too. `None` for an infinite
/// range.
fn harmonic_zeros((m, a, b): (f64, f64, f64), lo: f64, hi: f64) -> Option<Vec<f64>> {
    if !lo.is_finite() || !hi.is_finite() {
        return None;
    }
    let r = fmath::hypot(a, b);
    if r == 0.0 || m.abs() > r {
        return Some(Vec::new());
    }
    let phi = fmath::atan2(b, a);
    let w = fmath::acos((-m / r).clamp(-1.0, 1.0));
    let turn = 2.0 * PI;
    let mut out = Vec::new();
    for base in [phi - w, phi + w] {
        let mut t = base + ((lo - base) / turn).floor() * turn;
        while t < hi {
            if t > lo {
                out.push(t);
            }
            t += turn;
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Some(out)
}

/// [`turns_of`] for a 3-D line, circle or ellipse through a cylinder's, a cone's or a
/// sphere's chart, or a torus's `u` (the chart's table, `scx_curve::chart`). Its `u` is the
/// turn at the local `(x, y)`, monotone in their angle, whose derivative has the sign of
/// `x y' - y x'`: for a line a constant, and for a conic, with `x` and `y` harmonic, again
/// harmonic, `(a1 b2 - a2 b1) + (a0 b2 - b0 a2) cos t + (b0 a1 - a0 b1) sin t` for
/// `x = a0 + a1 cos t + a2 sin t` and `y = b0 + b1 cos t + b2 sin t`. Its `v` on a cylinder
/// or a cone is `z`, and on a sphere the half turn at `(rho, z)`, monotone in `z` there:
/// linear on a line, harmonic on a conic. The roots, on the 3-D curve's parameter, are moved
/// onto the pcurve's by its shift, which is increasing.
fn chart_turns(o: &OnChart, k: usize, lo: f64, hi: f64) -> Option<Vec<f64>> {
    let chart = o.chart();
    let frame = chart.frame();
    let local = |axis: Vec3| {
        let curve = o.curve().clone();
        let origin = frame.origin();
        move |t: f64| (curve.point(t) - origin).dot(axis)
    };
    let conic = match o.curve() {
        Curve::Line(_) => false,
        Curve::Circle(_) | Curve::Ellipse(_) => true,
        _ => return None,
    };
    let shift = o.shift();
    let (tlo, thi) = (shift.unapply(lo), shift.unapply(hi));
    let round = matches!(
        chart.kind(),
        ChartKind::Cylinder { .. } | ChartKind::Cone | ChartKind::Sphere
    );
    let zeros = match k {
        0 if round || matches!(chart.kind(), ChartKind::Torus { .. }) => {
            if !conic {
                return Some(Vec::new());
            }
            let (a0, a1, a2) = harmonic(local(*frame.x()));
            let (b0, b1, b2) = harmonic(local(*frame.y()));
            let w = (a1 * b2 - a2 * b1, a0 * b2 - b0 * a2, b0 * a1 - a0 * b1);
            harmonic_zeros(w, tlo, thi)?
        }
        1 if round => {
            if !conic {
                return Some(Vec::new());
            }
            let (_, a, b) = harmonic(local(*frame.z() * chart.sense().sign()));
            harmonic_zeros((0.0, b, -a), tlo, thi)?
        }
        _ => return None,
    };
    Some(
        zeros
            .into_iter()
            .map(|t| shift.apply(t))
            .filter(|&s| lo < s && s < hi)
            .collect(),
    )
}

/// Every parameter of a closed-form use (its pcurve exact, with [`turns_of`]) where its lifted coordinate `k` is
/// `c` modulo `pk`, in the use's direction, each point of it on the line once; with `end`
/// false the use's last point is left to the use after it. Between the turns of [`turns_of`]
/// the coordinate is monotone, so each whole-period level between a piece's end values is met
/// there once, and bisection finds it to rounding: no crossing is missed or doubled between
/// samples. `None` for a use without a closed form, whose crossings are read from samples.
fn exact_crossings(u: &Use, k: usize, c: f64, pk: f64, end: bool) -> Option<Vec<f64>> {
    if !u.exact || pk.is_nan() || pk <= 0.0 {
        return None;
    }
    let (&first, &last) = (u.ts.first()?, u.ts.last()?);
    let (lo, hi) = (first.min(last), first.max(last));
    let mut cuts = vec![lo];
    cuts.extend(turns_of(&u.pc, k, lo, hi)?);
    cuts.push(hi);
    let g = |t: f64| co(u.at(t), k);
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        let [p, q] = *w else { continue };
        let (gp, gq) = (g(p), g(q));
        let rising = gq > gp;
        let mut level = c + ((gp.min(gq) - c) / pk).ceil() * pk;
        while level <= gp.max(gq) {
            let t = if gp == level {
                p
            } else if gq == level {
                q
            } else {
                let (mut a, mut b) = (p, q);
                for _ in 0..60 {
                    let mid = 0.5 * (a + b);
                    if (g(mid) < level) == rising {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                0.5 * (a + b)
            };
            out.push(t);
            level += pk;
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    if first > last {
        out.reverse();
    }
    if !end {
        out.retain(|&t| t != last);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Circle2;
    use scx_num::frame::Frame2;
    use scx_surface::Sphere;

    /// The rims, as they are read back, of four caps of a sphere of radius 10 about the origin:
    /// three of angular radius 0.3 round the pole, their middles `theta` from it, and one of 0.1 on
    /// the seam. Each rim is four quarter edges.
    fn four_rims(theta: f64) -> Vec<(Curve, Extent1d)> {
        let (sin, cos) = (fmath::sin(theta), fmath::cos(theta));
        let north = [1.0, 3.0, 5.0].map(|i| {
            let phi = PI * i / 3.0;
            let v = Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0);
            let z = Vec3::new(0.0, 0.0, 1.0);
            let (n, a) = (v * sin + z * cos, z * sin - v * cos);
            (n, a - n.cross(a), 0.3)
        });
        let across = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.1);
        let mut out = Vec::new();
        for (n, a, wide) in north.into_iter().chain([across]) {
            let centre = Point3::default() + n * (10.0 * fmath::cos(wide));
            let radius = Length::from_mm(10.0 * fmath::sin(wide));
            let frame = Frame::new(centre, n, a).unwrap();
            let circle = Curve::Circle(Circle::new(frame, radius, Sense::Forward).unwrap());
            let file = crate::write::geometry::curve(&circle).unwrap();
            for j in 0..4 {
                let ends = [j, j + 1].map(|k| circle.point(f64::from(k) * FRAC_PI_2));
                let mut budget = Budget::unlimited();
                let read =
                    super::super::edge_as_read(&file, ends, false, 1e-5, &mut budget, &Stop::new());
                out.push(read.unwrap());
            }
        }
        out
    }

    /// Whether the reader at `tol` finds a way for its seam between `rims` ([`Assembler::hull`] for
    /// loops that wind round nothing).
    fn finds_a_way(ball: &Surface, rims: &[(Curve, Extent1d)], tol: f64) -> bool {
        let frame = Perpendicular::of(ball).unwrap();
        let arcs = rims
            .iter()
            .flat_map(|(c, over)| {
                let form = c.nurbs_form(*over).unwrap();
                frame.pieces(Some(&*form.curve), tol)
            })
            .map(|p| p.blocked())
            .collect();
        Blocked { arcs }.widest_clear().is_some()
    }

    /// A coarser reader halves a rim's pieces that a finer one takes whole, and finds a way between
    /// their tighter hulls where the finer finds none (t2's two rows, 1303F). The writer's answer
    /// has to hold for every reader from the file's uncertainty to a hundred times it, not for the
    /// two ends alone.
    #[test]
    fn room_for_a_seam_is_room_for_every_reader() {
        let ten = Length::from_mm(10.0);
        let frame = Frame::new(
            Point3::default(),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let ball = Surface::Sphere(Sphere::new(frame.unwrap(), ten, Sense::Forward).unwrap());
        let (tol, times) = (0.999e-5, 100.0 * 1.001 / 0.999);
        for (theta, tols) in [
            (0.412_387_014_979_784_47, [(1e-5, false), (1.001e-3, true)]),
            (0.412_421_539_001_230_3, [(1e-5, true), (1e-4, false)]),
        ] {
            let rims = four_rims(theta);
            for (at, found) in tols {
                assert_eq!(finds_a_way(&ball, &rims, at), found, "{theta} at {at}");
            }
            assert!(finds_a_way(&ball, &rims, 1.001e-3), "{theta}");
            assert!(!seam_has_room(&ball, &rims, tol, times), "{theta}");
        }
        let (mut room, mut kept) = (0, 0);
        for i in 0..400 {
            let theta = 0.4 + 2e-3 * f64::from(i);
            let rims = four_rims(theta);
            let readers =
                || (0..=40).map(|k| 1e-5 * fmath::exp(f64::from(k) * fmath::ln(100.0) / 40.0));
            if seam_has_room(&ball, &rims, tol, times) {
                room += 1;
                for at in readers() {
                    assert!(finds_a_way(&ball, &rims, at), "{theta} at {at}");
                }
            } else if readers().all(|at| finds_a_way(&ball, &rims, at)) {
                kept += 1;
            }
        }
        assert!(room > 200, "{room} with room, {kept} kept that had it");
    }

    /// The upper half of a sphere of radius 5 about `(1, 2, 0)` as its rational B-spline,
    /// closed round its axis, its top row of control points (one point, the pole) spread to a
    /// ring `spread` across round the axis, each point kept in the plane of the row under it.
    fn dome(spread: f64) -> NurbsSurface<3> {
        let f = Frame::new(
            Point3::new(1.0, 2.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
        let half = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap();
        let n = ball.to_nurbs(&half).unwrap();
        let (rows, cols) = (n.points().nrows(), n.points().ncols());
        let mut points = n.points().clone();
        for i in 0..rows {
            let below = n.points().get(i, cols - 2).copied().unwrap();
            let (dx, dy) = (below[0] - 1.0, below[1] - 2.0);
            let len = fmath::hypot(dx, dy);
            let q = points.row_mut(i).and_then(|r| r.get_mut(cols - 1)).unwrap();
            q[0] += 0.5 * spread * dx / len;
            q[1] += 0.5 * spread * dy / len;
        }
        n.with_points(points).unwrap().with_periods()
    }

    /// PF1851, the pin's `spline_axis_in` pole: a NURBS side closed round `u` is a pole when it
    /// lies within `1e-9 (1 + |p|)` of its point `p` (here `|p|` is about 5.5, the reach about
    /// 6.5e-9), proved on its control points. The exact pole is one; a ring 1e-10 across, an
    /// exporter's rounding, is one too, at the side's point; a ring 1e-6 across is no pole.
    /// The equator below is never one. Before, only a side one point to rounding was a pole.
    #[test]
    fn a_side_within_the_pins_reach_of_a_point_is_a_pole() {
        let exact = dome(0.0);
        assert!(exact.period(ParamAxis::U).is_some());
        let poles = nurbs_poles(&exact);
        assert_eq!(poles.len(), 1, "{poles:?}");
        assert_eq!(poles[0].v, 1.0);
        assert!(poles[0].point.distance(Point3::new(1.0, 2.0, 5.0)) <= 1e-12);
        let hair = dome(1e-10);
        assert!(!hair.boundary_collapsed(Boundary::VMax, 0.0).unwrap());
        let poles = nurbs_poles(&hair);
        assert_eq!(poles.len(), 1, "{poles:?}");
        assert_eq!(poles[0].v, 1.0);
        let start = hair.point([0.0, 1.0], [Approach::Above; 2]).unwrap();
        assert_eq!(poles[0].point, Point3::from(start));
        assert!(nurbs_poles(&dome(1e-6)).is_empty());
        assert_eq!(pole_of_side(&hair, Boundary::VMin), None);
        assert_eq!(pole_owed(&Surface::Nurbs(Arc::new(hair))), None);
    }

    /// A unit circle in uv whose three samples (at 0, pi and 2 pi) all lie on `v = 0`: the
    /// samples see no crossing of `v = 1/2`, the closed form both, at `pi/6` and `5 pi/6`.
    #[test]
    fn a_circle_crossing_twice_between_samples_is_crossed_twice() {
        let frame = Frame2::new(Point2 { x: 0.0, y: 0.0 }, Vec2 { x: 1.0, y: 0.0 }).unwrap();
        let circle = Circle2::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let pc = Curve2::Circle(circle);
        let ts = vec![0.0, PI, 2.0 * PI];
        let pts = ts.iter().map(|&t| pc.point(t)).collect();
        let mut u = Use {
            edge: EdgeId::from_raw(0),
            start: VertexId::from_raw(0),
            pc,
            exact: true,
            shift: Vec2::default(),
            ts,
            pts,
        };
        let ts = exact_crossings(&u, 1, 0.5, 100.0, false).unwrap();
        assert_eq!(ts.len(), 2, "{ts:?}");
        assert!((ts[0] - PI / 6.0).abs() < 1e-12, "{ts:?}");
        assert!((ts[1] - 5.0 * PI / 6.0).abs() < 1e-12, "{ts:?}");
        assert_eq!(crossing(&u, 1, 0.5, 100.0), Some(ts[0]));
        // Without the closed form the samples are the read, and they miss both.
        u.exact = false;
        assert!(exact_crossings(&u, 1, 0.5, 100.0, false).is_none());
        assert!(crossings(&u, 1, 0.5, 100.0).is_empty());
    }

    /// `1/2 + cos t` is zero at `2 pi/3` and `4 pi/3` in each turn; `2 + cos t` nowhere; a
    /// zero function lists none.
    /// The pin's `widest_free`: the middle of the widest stretch no span covers, round the
    /// turn's end where that is widest, and none where the spans leave no stretch clear.
    #[test]
    fn the_widest_free_stretch_is_found_round_the_turn() {
        let mid = widest_free(&[(0.1, 0.2), (0.25, 0.3)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.7).abs() < 1e-12), "{mid:?}");
        let mid = widest_free(&[(0.6, 0.9), (0.2, 0.25), (0.25, 0.5)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.05).abs() < 1e-12), "{mid:?}");
        let mid = widest_free(&[(0.5, 0.8), (0.1, 0.55)], 0.0);
        assert!(mid.is_some_and(|m| (m - 0.95).abs() < 1e-12), "{mid:?}");
        assert_eq!(widest_free(&[(0.1, 0.8), (0.7, 1.15)], 0.0), None);
        assert_eq!(widest_free(&[(0.0, 0.9)], 0.05), None);
        assert!(widest_free(&[(0.0, 0.9)], 0.04).is_some());
        assert_eq!(widest_free(&[], 0.0), None);
        // A span past the turn's end covers the next turn's start: its tail covers 0 to
        // 0.25, so the free stretches are 0.25 to 0.3 and 0.5 to 0.55, never 0.2 (the middle
        // of 0.1 to 0.3, under the tail).
        let mid = widest_free(&[(0.05, 0.1), (0.3, 0.5), (0.55, 1.25)], 0.0);
        assert!(
            mid.is_some_and(|m| (m - 0.275).abs() < 1e-12 || (m - 0.525).abs() < 1e-12),
            "{mid:?}"
        );
    }

    #[test]
    fn a_harmonic_has_its_closed_form_zeros() {
        let z = harmonic_zeros((0.5, 1.0, 0.0), 0.0, 4.0 * PI).unwrap();
        let want = [2.0, 4.0, 8.0, 10.0].map(|x| x * PI / 3.0);
        assert_eq!(z.len(), 4, "{z:?}");
        for (g, w) in z.iter().zip(want) {
            assert!((g - w).abs() < 1e-12, "{z:?}");
        }
        assert!(
            harmonic_zeros((2.0, 1.0, 0.0), 0.0, 4.0 * PI)
                .unwrap()
                .is_empty()
        );
        assert!(
            harmonic_zeros((0.0, 0.0, 0.0), 0.0, 1.0)
                .unwrap()
                .is_empty()
        );
        let (m, a, b) = harmonic(|t| 3.0 + 2.0 * fmath::cos(t) - 5.0 * fmath::sin(t));
        assert!((m - 3.0).abs() < 1e-12 && (a - 2.0).abs() < 1e-12 && (b + 5.0).abs() < 1e-12);
    }

    /// A net from the pin's `[u][v]` rows, polynomial or homogeneous `(w x, w y, w z, w)`.
    fn io5_net(
        u: (usize, Vec<f64>),
        v: (usize, Vec<f64>),
        rows: &[Vec<[f64; 4]>],
    ) -> NurbsSurface<3> {
        let (nr, nc) = (rows.len(), rows[0].len());
        let flat: Vec<[f64; 4]> = rows.iter().flatten().copied().collect();
        let u = KnotVector::new(u.0, u.1).unwrap();
        let v = KnotVector::new(v.0, v.1).unwrap();
        let weighted =
            scx_nurbs_surface::Net::new(nr, nc, flat.iter().map(|h| [h[0], h[1], h[2]]).collect())
                .unwrap();
        let weights =
            scx_nurbs_surface::Net::new(nr, nc, flat.iter().map(|h| h[3]).collect()).unwrap();
        if flat.iter().all(|h| h[3] == 1.0) {
            NurbsSurface::new(u, v, weighted, None).unwrap()
        } else {
            NurbsSurface::from_homogeneous(u, v, weighted, weights).unwrap()
        }
    }

    /// The pin's `a_spline_rim_with_an_excursion_between_eighths_is_not_a_pole` (#26121).
    #[test]
    fn io5_a_spline_rim_with_an_excursion_between_eighths_is_not_a_pole() {
        let s = |e: f64| {
            let p = |x: [f64; 3]| [x[0], x[1], x[2], 1.0];
            io5_net(
                (
                    1,
                    vec![0.0, 0.0, 1.0 / 32.0, 1.0 / 16.0, 3.0 / 32.0, 0.5, 1.0, 1.0],
                ),
                (1, vec![0.0, 0.0, 1.0, 1.0]),
                &[
                    vec![p([0.0; 3]), p([1.0, 0.0, 1.0])],
                    vec![p([0.0; 3]), p([0.5, 0.5, 1.0])],
                    vec![p([e, 0.0, 0.0]), p([0.0, 1.0, 1.0])],
                    vec![p([0.0; 3]), p([-1.0, 0.0, 1.0])],
                    vec![p([0.0; 3]), p([0.0, -1.0, 1.0])],
                    vec![p([0.0; 3]), p([1.0, 0.0, 1.0])],
                ],
            )
        };
        // Exact: certified from the control row; the excursion: certified outside at its
        // vertex, which no eighth sees.
        let pole = SidePole {
            point: Point3::new(0.0, 0.0, 0.0),
            owed: None,
        };
        assert_eq!(pole_of_side(&s(0.0), Boundary::VMin), Some(pole));
        assert_eq!(pole_of_side(&s(1e-4), Boundary::VMin), None);
    }

    /// The pin's `a_rational_spline_rim_inside_pole_tolerance_can_have_controls_outside`.
    #[test]
    fn io5_a_rational_spline_rim_inside_pole_tolerance_can_have_controls_outside() {
        let r = 1e-9;
        let s = io5_net(
            (2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            (1, vec![0.0, 0.0, 1.0, 1.0]),
            &[
                vec![[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 1.0]],
                vec![[0.75 * r, 0.0, 0.0, 0.25], [-1.0, 0.0, 1.0, 1.0]],
                vec![[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 1.0]],
            ],
        );
        // The middle control is outside the reach, so the hull is open: the eighths read it.
        let pole = SidePole {
            point: Point3::new(0.0, 0.0, 0.0),
            owed: Some(Owed::SplinePoleSampled),
        };
        assert_eq!(pole_of_side(&s, Boundary::VMin), Some(pole));
        let middle = s.point([0.5, 0.0], [Approach::Above; 2]).unwrap();
        assert!((middle[0] - 0.6 * r).abs() <= f64::EPSILON * r);
    }

    /// The pin's `a_rational_spline_rim_with_unequal_weights_can_be_an_exact_pole`.
    #[test]
    fn io5_a_rational_spline_rim_with_unequal_weights_can_be_an_exact_pole() {
        let w = 1.0 / 1_073_741_824.0; // 2^-30, exact
        let s = io5_net(
            (1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]),
            (1, vec![0.0, 0.0, 1.0, 1.0]),
            &[
                vec![[1.0, 0.0, 0.0, 1.0], [2.0, 0.0, 1.0, 1.0]],
                vec![[w, 0.0, 0.0, w], [1.0, 1.0, 1.0, 1.0]],
                vec![[1.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0]],
                vec![[1.0, 0.0, 0.0, 1.0], [1.0, -1.0, 1.0, 1.0]],
                vec![[1.0, 0.0, 0.0, 1.0], [2.0, 0.0, 1.0, 1.0]],
            ],
        );
        assert_eq!(
            s.iso_reach(ParamAxis::U, [0.0, 0.0], [0.0, 1.0], [1.0, 0.0, 0.0], 2e-9),
            Ok(Some(true))
        );
        let pole = SidePole {
            point: Point3::new(1.0, 0.0, 0.0),
            owed: None,
        };
        assert_eq!(pole_of_side(&s, Boundary::VMin), Some(pole));
    }
}
