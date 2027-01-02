// Written for solidcorex. Apache-2.0.
//! The model's carriers as Part 42 data in millimetres, each placed carrier resolved to where it
//! is, for the STEP build's own conversion (`scx_step::carriers`) to make into the kernel's kinds.
//!
//! The model's carriers are STEP's (86 CD0 study), so this step only changes units and resolves
//! placements: every length and point times the unit's size, angles, knots and weights as given,
//! and a frame as an `AXIS2_PLACEMENT_3D` with both directions stated. A placed carrier is its
//! basis moved by the placement, which must be rigid (a rotation within 64 ε, as the pin's
//! `is_rigid`): a mirror would turn a curve's sense and a scale its sizes, and neither is a
//! placement here. A chain of placements is followed without recursion, once, and a cycle is a typed
//! [`Cause::Cycle`]. A carrier on a chain is kept as the one at its end, shared, with its
//! own placement and the carrier that one places; it has data of its own once it is asked for itself,
//! or once it was halfway to one that was ([`own`]).
//!
//! Following a chain and moving points are paid from the caller's budget and end where its stop is
//! set ([`Room`]). What ends so says nothing of the carrier: nothing of it is kept, and the carrier
//! is resolved anew when it is asked for again.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_p21::part42::geom;
use scx_p21::part42::geom::{Curve as G, Surface as GS};
use scx_step::BuildError;

use crate::cause::{Cause, PlacementFault};
use crate::geometry::{NurbsCurve, NurbsSurface};
use crate::index::Index;
use crate::key::Kind;
use crate::{CurveCarrier, Frame, Model, Pcurve, Placement, SurfaceCarrier};

/// 64 ε, the pin's `SIMILARITY` bound on a placement's squareness and scale.
const SIMILARITY: f64 = 64.0 * f64::EPSILON;

/// The units a point made is charged for the memory it takes, beside one for each placement it goes
/// through.
const POINT_UNITS: u64 = 4;

/// The most placements applied between two questions for the stop.
const BLOCK: usize = 1 << 16;

/// What pays for resolving a carrier, and what ends it.
pub(crate) struct Room<'a> {
    pub(crate) budget: &'a mut Budget,
    pub(crate) stop: &'a Stop,
}

impl Room<'_> {
    fn charge(&mut self, work: u64) -> Result<(), Cause> {
        self.budget
            .charge(work)
            .map_err(|e| Cause::Build(BuildError::Exhausted(e)))?;
        self.go_on()
    }

    fn go_on(&self) -> Result<(), Cause> {
        #[cfg(test)]
        tests::asked(self.stop);
        (self.stop.check()).map_err(|_| Cause::Build(BuildError::Cancelled))
    }
}

/// Whether `why` is the budget run out or the stop, which says nothing of what was read.
pub(crate) fn interrupted(why: &Cause) -> bool {
    matches!(why, Cause::Build(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled))
}

/// A curve carrier resolved: a curve, or a point (a degenerate curve).
#[derive(Clone, Debug)]
pub(crate) enum Made {
    /// A curve, in millimetres.
    Curve(Arc<geom::Curve>),
    /// A point, in millimetres.
    Point([f64; 3]),
}

/// A placement checked rigid, its translation in millimetres.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Rigid {
    r: [[f64; 3]; 3],
    t: [f64; 3],
}

impl Rigid {
    fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let d = self.dir(p);
        [d[0] + self.t[0], d[1] + self.t[1], d[2] + self.t[2]]
    }

    fn dir(&self, v: [f64; 3]) -> [f64; 3] {
        let r = &self.r;
        [
            r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2],
            r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2],
            r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2],
        ]
    }

    /// The rows of `[R | t]`, `t` in millimetres.
    pub(crate) fn rows(&self) -> [[f64; 4]; 3] {
        let (r, t) = (&self.r, &self.t);
        [
            [r[0][0], r[0][1], r[0][2], t[0]],
            [r[1][0], r[1][1], r[1][2], t[1]],
            [r[2][0], r[2][1], r[2][2], t[2]],
        ]
    }
}

/// The placements that put a carrier where it is, the one applied first in front. Each point and
/// each direction goes through all of them, one after another, before the next is taken.
struct Placements(Vec<Rigid>);

impl Placements {
    /// Puts each of `vs` through all placements, `by` one at a time, and asks for the stop on the way,
    /// however many points or placements there are.
    fn through(
        &self,
        vs: &mut [[f64; 3]],
        by: impl Fn(&Rigid, [f64; 3]) -> [f64; 3],
        room: &Room<'_>,
    ) -> Result<(), Cause> {
        for part in self.0.chunks(BLOCK) {
            for some in vs.chunks_mut((BLOCK / part.len().max(1)).max(1)) {
                room.go_on()?;
                for v in some {
                    *v = part.iter().fold(*v, |v, r| by(r, v));
                }
            }
        }
        Ok(())
    }

    fn point(&self, p: [f64; 3], room: &Room<'_>) -> Result<[f64; 3], Cause> {
        let mut one = [p];
        self.through(&mut one, Rigid::point, room)?;
        Ok(one[0])
    }

    fn dir(&self, v: [f64; 3], room: &Room<'_>) -> Result<[f64; 3], Cause> {
        let mut one = [v];
        self.through(&mut one, Rigid::dir, room)?;
        Ok(one[0])
    }

    fn placement(&self, p: &geom::Placement, room: &Room<'_>) -> Result<geom::Placement, Cause> {
        let dir = |v: Option<[f64; 3]>| v.map(|v| self.dir(v, room)).transpose();
        Ok(geom::Placement {
            origin: self.point(p.origin, room)?,
            axis: dir(p.axis)?,
            ref_direction: dir(p.ref_direction)?,
        })
    }

    /// Pays for `points` moved and kept, and for `numbers` copied beside them: knots, their
    /// multiplicities and weights, which nothing has held against the points yet.
    fn pay(&self, points: usize, numbers: usize, room: &mut Room<'_>) -> Result<(), Cause> {
        let each = POINT_UNITS.saturating_add(self.0.len() as u64);
        let points = each.saturating_mul(points as u64);
        room.charge(points.saturating_add(numbers as u64))
    }

    fn curve(&self, c: &geom::Curve, room: &mut Room<'_>) -> Result<geom::Curve, Cause> {
        use geom::Curve as C;
        let (points, numbers) = match c {
            C::BSpline(b) => {
                let weights = b.weights.as_ref().map_or(0, Vec::len);
                let knots = b.knots.len() + b.multiplicities.len();
                (b.points.len(), weights + knots)
            }
            C::Polyline(p) => (p.len(), 0),
            _ => (1, 0),
        };
        self.pay(points, numbers, room)?;
        Ok(match c {
            C::Line { origin, vector } => C::Line {
                origin: self.point(*origin, room)?,
                vector: geom::Vector {
                    orientation: self.dir(vector.orientation, room)?,
                    ..*vector
                },
            },
            C::Circle { position, radius } => C::Circle {
                position: self.placement(position, room)?,
                radius: *radius,
            },
            C::Ellipse {
                position,
                semi_axis_1,
                semi_axis_2,
            } => C::Ellipse {
                position: self.placement(position, room)?,
                semi_axis_1: *semi_axis_1,
                semi_axis_2: *semi_axis_2,
            },
            C::Hyperbola {
                position,
                semi_axis,
                semi_imag_axis,
            } => C::Hyperbola {
                position: self.placement(position, room)?,
                semi_axis: *semi_axis,
                semi_imag_axis: *semi_imag_axis,
            },
            C::Parabola {
                position,
                focal_dist,
            } => C::Parabola {
                position: self.placement(position, room)?,
                focal_dist: *focal_dist,
            },
            C::BSpline(b) => {
                let mut b = b.clone();
                self.through(&mut b.points, Rigid::point, room)?;
                C::BSpline(b)
            }
            C::Polyline(p) => {
                let mut p = p.clone();
                self.through(&mut p, Rigid::point, room)?;
                C::Polyline(p)
            }
            // Only the kinds above are made from a model's carriers.
            other => other.clone(),
        })
    }

    fn surface(&self, s: &geom::Surface, room: &mut Room<'_>) -> Result<geom::Surface, Cause> {
        use geom::Surface as S;
        let (points, numbers) = match s {
            S::BSpline(b) => {
                let weights = b.weights.as_deref().unwrap_or_default();
                // The rows before they are counted: nothing says that there is a point in each.
                room.charge((b.points.len() + weights.len()) as u64)?;
                let knots = b.u_knots.len() + b.v_knots.len();
                let repeats = b.u_multiplicities.len() + b.v_multiplicities.len();
                let weights: usize = weights.iter().map(Vec::len).sum();
                let points = b.points.iter().map(Vec::len).sum();
                (points, weights + knots + repeats)
            }
            _ => (1, 0),
        };
        self.pay(points, numbers, room)?;
        Ok(match s {
            S::Plane { position } => S::Plane {
                position: self.placement(position, room)?,
            },
            S::Cylinder { position, radius } => S::Cylinder {
                position: self.placement(position, room)?,
                radius: *radius,
            },
            S::Cone {
                position,
                radius,
                semi_angle,
            } => S::Cone {
                position: self.placement(position, room)?,
                radius: *radius,
                semi_angle: *semi_angle,
            },
            S::Sphere { position, radius } => S::Sphere {
                position: self.placement(position, room)?,
                radius: *radius,
            },
            S::Torus {
                position,
                major_radius,
                minor_radius,
            } => S::Torus {
                position: self.placement(position, room)?,
                major_radius: *major_radius,
                minor_radius: *minor_radius,
            },
            S::BSpline(b) => {
                let mut b = b.clone();
                for row in &mut b.points {
                    self.through(row, Rigid::point, room)?;
                }
                S::BSpline(b)
            }
            S::Revolution { profile, axis } => S::Revolution {
                profile: Arc::new(self.curve(profile, room)?),
                axis: geom::Axis1 {
                    origin: self.point(axis.origin, room)?,
                    direction: (axis.direction.map(|d| self.dir(d, room))).transpose()?,
                },
            },
            S::Extrusion { profile, vector } => S::Extrusion {
                profile: Arc::new(self.curve(profile, room)?),
                vector: geom::Vector {
                    orientation: self.dir(vector.orientation, room)?,
                    ..*vector
                },
            },
            other => other.clone(),
        })
    }
}

fn finite(xs: &[f64]) -> bool {
    xs.iter().all(|x| x.is_finite())
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `p` checked rigid, its translation scaled by `mm`.
pub(crate) fn rigid(p: &Placement, mm: f64) -> Result<Rigid, PlacementFault> {
    if !p.rows.iter().all(|r| finite(r)) {
        return Err(PlacementFault::NotFinite);
    }
    let r = [
        [p.rows[0][0], p.rows[0][1], p.rows[0][2]],
        [p.rows[1][0], p.rows[1][1], p.rows[1][2]],
        [p.rows[2][0], p.rows[2][1], p.rows[2][2]],
    ];
    let c = [
        [r[0][0], r[1][0], r[2][0]],
        [r[0][1], r[1][1], r[2][1]],
        [r[0][2], r[1][2], r[2][2]],
    ];
    let len = [
        dot(c[0], c[0]).sqrt(),
        dot(c[1], c[1]).sqrt(),
        dot(c[2], c[2]).sqrt(),
    ];
    if len
        .iter()
        .any(|&l| l.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater))
    {
        return Err(PlacementFault::NotSimilar);
    }
    let scale = (len[0] + len[1] + len[2]) / 3.0;
    let off = |a: [f64; 3], b: [f64; 3], la: f64, lb: f64| (dot(a, b) / (la * lb)).abs();
    let square = off(c[0], c[1], len[0], len[1]) <= SIMILARITY
        && off(c[0], c[2], len[0], len[2]) <= SIMILARITY
        && off(c[1], c[2], len[1], len[2]) <= SIMILARITY;
    if !square || len.iter().any(|&l| (l / scale - 1.0).abs() > SIMILARITY) {
        return Err(PlacementFault::NotSimilar);
    }
    let cross = [
        c[0][1] * c[1][2] - c[0][2] * c[1][1],
        c[0][2] * c[1][0] - c[0][0] * c[1][2],
        c[0][0] * c[1][1] - c[0][1] * c[1][0],
    ];
    if dot(cross, c[2]) < 0.0 {
        return Err(PlacementFault::Mirrored);
    }
    if (scale - 1.0).abs() > SIMILARITY {
        return Err(PlacementFault::Scales);
    }
    let t = [p.rows[0][3] * mm, p.rows[1][3] * mm, p.rows[2][3] * mm];
    if !finite(&t) {
        return Err(PlacementFault::NotFinite);
    }
    Ok(Rigid { r, t })
}

/// A memo slot: not asked yet, on the chain being resolved, or decided.
#[derive(Clone, Debug)]
enum Slot<T> {
    Open,
    Busy,
    Done(Result<T, Cause>),
}

/// A carrier resolved.
#[derive(Clone, Debug)]
struct Placed<T> {
    /// The carrier at the end of its chain of placements, shared by all on the chain.
    base: T,
    /// That carrier's place in the model.
    end: usize,
    /// The carrier this one places, by its place in the model, and how; `None` for one not placed.
    place: Option<(usize, Rigid)>,
    /// The carrier where it is, made the first time it is asked for itself.
    own: Option<T>,
}

impl<T> Placed<T> {
    const fn given(base: T, end: usize) -> Self {
        Self {
            base,
            end,
            place: None,
            own: None,
        }
    }

    /// The carrier that puts this one, at `before`, by `by`.
    fn moved(self, before: usize, by: Rigid) -> Self {
        Self {
            base: self.base,
            end: self.end,
            place: Some((before, by)),
            own: None,
        }
    }
}

/// Where the carrier `i`, `at`, starts from, and the carriers from there to it, each with how it is
/// placed on the one before: the start is the one at the end of its chain, or the nearest before it
/// that has data of its own.
fn start<T: Clone>(
    slots: &[Slot<Placed<T>>],
    i: usize,
    at: &Placed<T>,
    room: &mut Room<'_>,
) -> Result<(T, Vec<(usize, Rigid)>), Cause> {
    let mut steps = Vec::new();
    let (mut k, mut next) = (i, at.place);
    let mut from = at.base.clone();
    while let Some((before, by)) = next {
        room.charge(1)?;
        steps.push((k, by));
        (k, next) = (before, None);
        if let Slot::Done(Ok(c)) = slot(slots, before) {
            match &c.own {
                Some(own) => from = own.clone(),
                None => next = c.place,
            }
        }
    }
    steps.reverse();
    Ok((from, steps))
}

/// The carrier `i`, `at`, where it is; `moved` puts one through placements. It is kept, and so is the
/// one halfway from the start. Without that, each of many carriers placed on the far end of a long
/// chain, or the links of one asked for from the far end backwards, would go the whole way again.
fn own<T: Clone>(
    slots: &mut [Slot<Placed<T>>],
    i: usize,
    at: Placed<T>,
    room: &mut Room<'_>,
    moved: impl Fn(&Placements, &T, &mut Room<'_>) -> Result<T, Cause>,
) -> Result<T, Cause> {
    if at.place.is_none() || at.own.is_some() {
        return Ok(at.own.unwrap_or(at.base));
    }
    let (mut from, steps) = start(slots, i, &at, room)?;
    let (first, rest) = steps.split_at(steps.len() / 2);
    for part in [first, rest] {
        let Some(&(k, _)) = part.last() else {
            continue;
        };
        from = moved(&Placements(part.iter().map(|s| s.1).collect()), &from, room)?;
        if let Some(Slot::Done(Ok(c))) = slots.get_mut(k) {
            c.own = Some(from.clone());
        }
    }
    Ok(from)
}

/// The model's carriers, resolved on demand, once each.
pub(crate) struct Carriers<'m> {
    model: &'m Model,
    mm: f64,
    curves: Vec<Slot<Placed<Made>>>,
    surfaces: Vec<Slot<Placed<Arc<geom::Surface>>>>,
}

fn scaled(p: [f64; 3], mm: f64) -> [f64; 3] {
    [p[0] * mm, p[1] * mm, p[2] * mm]
}

fn placement(f: &Frame, mm: f64) -> geom::Placement {
    geom::Placement {
        origin: scaled(f.origin, mm),
        axis: Some(f.axis),
        ref_direction: Some(f.x),
    }
}

fn frame_finite(f: &Frame) -> bool {
    finite(&f.origin) && finite(&f.axis) && finite(&f.x)
}

/// A vector of the model as Part 42's: its own direction and its length in millimetres.
fn vector(v: [f64; 3], mm: f64) -> geom::Vector {
    geom::Vector {
        orientation: v,
        magnitude: dot(v, v).sqrt() * mm,
        scale: [1.0; 3],
    }
}

/// The slot at `i`; every index here comes from the model's own lists or its index.
fn slot<T>(slots: &[Slot<T>], i: usize) -> &Slot<T> {
    slots.get(i).unwrap_or(&Slot::Open)
}

fn set<T>(slots: &mut [Slot<T>], i: usize, to: Slot<T>) {
    if let Some(s) = slots.get_mut(i) {
        *s = to;
    }
}

/// The end of a chain of placements that was not followed to its end: the carriers on it are as they
/// were before.
fn reopen<T>(slots: &mut [Slot<T>], chain: &[(usize, Result<Rigid, Cause>)]) {
    for &(k, _) in chain {
        set(slots, k, Slot::Open);
    }
}

/// Pays for the curve net `n` before anything of it is gone through: its points, and the knots, their
/// multiplicities and the weights beside them.
fn pay_curve(n: &NurbsCurve, room: &mut Room<'_>) -> Result<(), Cause> {
    let beside = 2 * n.knots.len() + n.weights.as_ref().map_or(0, Vec::len);
    let points = POINT_UNITS.saturating_mul(n.points.len() as u64);
    room.charge(points.saturating_add(beside as u64))
}

/// Pays for a pcurve whose points are written multiplied by their weights before it is copied; any other
/// is as it was, not charged.
pub(crate) fn pay_pcurve(p: &Pcurve, room: &mut Room<'_>) -> Result<(), Cause> {
    let Pcurve::NurbsWeighted(n) = p else {
        return Ok(());
    };
    let beside = n.knots.len() + n.weights.as_ref().map_or(0, Vec::len);
    let points = POINT_UNITS.saturating_mul(n.points.len() as u64);
    room.charge(points.saturating_add(beside as u64))
}

/// As [`pay_curve`], for a surface; its rows before they are counted, for nothing says that there is a
/// point in each.
fn pay_surface(n: &NurbsSurface, room: &mut Room<'_>) -> Result<(), Cause> {
    let weights = n.weights.as_deref().unwrap_or_default();
    room.charge((n.points.len() + weights.len()) as u64)?;
    let weights: usize = weights.iter().map(Vec::len).sum();
    let points: usize = n.points.iter().map(Vec::len).sum();
    let beside = 2 * (n.u_knots.len() + n.v_knots.len()) + weights;
    let points = POINT_UNITS.saturating_mul(points as u64);
    room.charge(points.saturating_add(beside as u64))
}

/// `points` in millimetres, each divided by its weight where `weights` are given, one for each: one
/// rounding a coordinate for the division and one for the unit. `done` counts the points and the
/// calls, and the stop is asked for after each [`BLOCK`] of them.
fn in_mm(
    points: &[[f64; 3]],
    weights: Option<&[f64]>,
    mm: f64,
    done: &mut usize,
    room: &Room<'_>,
) -> Result<Vec<[f64; 3]>, Cause> {
    let mut count = || {
        *done += 1;
        if done.is_multiple_of(BLOCK) {
            room.go_on()
        } else {
            Ok(())
        }
    };
    count()?;
    let mut out = Vec::with_capacity(points.len());
    let mut w = weights.unwrap_or_default().iter();
    for &p in points {
        count()?;
        out.push(match w.next() {
            Some(w) => scaled(p.map(|x| x / w), mm),
            None => scaled(p, mm),
        });
    }
    Ok(out)
}

/// The curve net `n` in millimetres, its points divided by `by` where given; `None` where a number of
/// it is not finite.
fn nurbs_curve(
    n: &NurbsCurve,
    by: Option<&[f64]>,
    mm: f64,
    room: &Room<'_>,
) -> Result<Option<geom::Curve>, Cause> {
    if !(finite(&n.knots)
        && n.points.iter().all(|p| finite(p))
        && n.weights.as_deref().is_none_or(finite))
    {
        return Ok(None);
    }
    // The full knot vector, each knot once: the STEP conversion repeats each by its
    // multiplicity, so this is the same vector, not regrouped.
    Ok(Some(G::BSpline(Box::new(geom::BSplineCurve {
        degree: n.degree as usize,
        points: in_mm(&n.points, by, mm, &mut 0, room)?,
        weights: n.weights.clone(),
        knots: n.knots.clone(),
        multiplicities: vec![1; n.knots.len()],
        form: geom::CurveForm::Unspecified,
        closed: geom::Logical::Unknown,
        self_intersect: geom::Logical::Unknown,
        knot_spec: geom::KnotSpec::Unspecified,
    }))))
}

/// As [`nurbs_curve`], for a surface.
fn nurbs_surface(
    n: &NurbsSurface,
    by: Option<&[Vec<f64>]>,
    mm: f64,
    room: &Room<'_>,
) -> Result<Option<geom::Surface>, Cause> {
    if !(finite(&n.u_knots)
        && finite(&n.v_knots)
        && n.points.iter().flatten().all(|p| finite(p))
        && (n.weights.as_ref()).is_none_or(|w| w.iter().all(|r| finite(r))))
    {
        return Ok(None);
    }
    let mut done = 0;
    let mut points = Vec::with_capacity(n.points.len());
    for (i, row) in n.points.iter().enumerate() {
        let by = by.and_then(|w| w.get(i)).map(Vec::as_slice);
        points.push(in_mm(row, by, mm, &mut done, room)?);
    }
    Ok(Some(GS::BSpline(Box::new(geom::BSplineSurface {
        u_degree: n.u_degree as usize,
        v_degree: n.v_degree as usize,
        points,
        weights: n.weights.clone(),
        u_knots: n.u_knots.clone(),
        u_multiplicities: vec![1; n.u_knots.len()],
        v_knots: n.v_knots.clone(),
        v_multiplicities: vec![1; n.v_knots.len()],
        form: geom::SurfaceForm::Unspecified,
        u_closed: geom::Logical::Unknown,
        v_closed: geom::Logical::Unknown,
        self_intersect: geom::Logical::Unknown,
        knot_spec: geom::KnotSpec::Unspecified,
    }))))
}

/// Whether `w` can be divided by: every weight finite and above 0.
pub(crate) fn divides(w: &[f64]) -> bool {
    w.iter().all(|w| w.is_finite() && *w > 0.0)
}

/// The curve net `n` of the curve `id`, paid for, its points multiplied by their weights.
fn weighted_curve(
    n: &NurbsCurve,
    id: &str,
    mm: f64,
    room: &mut Room<'_>,
) -> Result<Option<geom::Curve>, Cause> {
    pay_curve(n, room)?;
    match &n.weights {
        Some(w) if w.len() == n.points.len() && divides(w) => nurbs_curve(n, Some(w), mm, room),
        _ => Err(Cause::Weights {
            kind: Kind::Curve,
            id: id.to_owned(),
        }),
    }
}

/// As [`weighted_curve`], for a surface.
fn weighted_surface(
    n: &NurbsSurface,
    id: &str,
    mm: f64,
    room: &mut Room<'_>,
) -> Result<Option<geom::Surface>, Cause> {
    pay_surface(n, room)?;
    let fits = |w: &Vec<Vec<f64>>| {
        w.len() == n.points.len()
            && (w.iter().zip(&n.points)).all(|(w, p)| w.len() == p.len() && divides(w))
    };
    match &n.weights {
        Some(w) if fits(w) => nurbs_surface(n, Some(w), mm, room),
        _ => Err(Cause::Weights {
            kind: Kind::Surface,
            id: id.to_owned(),
        }),
    }
}

impl<'m> Carriers<'m> {
    /// The carrier at the end of the chain of placements of the curve at `i`, which has been resolved.
    pub(crate) fn curve_end(&self, i: usize) -> Option<&'m CurveCarrier> {
        match slot(&self.curves, i) {
            Slot::Done(Ok(c)) => self.model.curves.get(c.end).map(|c| &c.carrier),
            _ => None,
        }
    }

    /// As [`Self::curve_end`], for a surface.
    pub(crate) fn surface_end(&self, i: usize) -> Option<&'m SurfaceCarrier> {
        match slot(&self.surfaces, i) {
            Slot::Done(Ok(s)) => self.model.surfaces.get(s.end).map(|s| &s.carrier),
            _ => None,
        }
    }

    pub(crate) fn new(model: &'m Model, mm: f64) -> Self {
        Self {
            model,
            mm,
            curves: vec![Slot::Open; model.curves.len()],
            surfaces: vec![Slot::Open; model.surfaces.len()],
        }
    }

    /// The curve at `i`, resolved.
    ///
    /// # Errors
    ///
    /// Why it is not read, which is kept, or that `room` ends it ([`interrupted`]), which is not.
    pub(crate) fn curve(
        &mut self,
        ids: &Index<'_>,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Made, Cause> {
        let at = self.placed_curve(ids, i, room)?;
        own(&mut self.curves, i, at, room, |place, from, room| {
            Ok(match from {
                Made::Point(p) => {
                    place.pay(1, 0, room)?;
                    Made::Point(place.point(*p, room)?)
                }
                Made::Curve(c) => Made::Curve(Arc::new(place.curve(c, room)?)),
            })
        })
    }

    /// The curve at `i` as the one at the end of its chain of placements and how it is placed.
    fn placed_curve(
        &mut self,
        ids: &Index<'_>,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Placed<Made>, Cause> {
        if let Slot::Done(r) = slot(&self.curves, i) {
            return r.clone();
        }
        // The chain of placements down to a carrier that is not placed (or one decided).
        let mut chain: Vec<(usize, Result<Rigid, Cause>)> = Vec::new();
        let mut at = i;
        let base = loop {
            let Some(c) = self.model.curves.get(at) else {
                break Err(Cause::Missing {
                    kind: Kind::Curve,
                    id: String::new(),
                });
            };
            match slot(&self.curves, at) {
                Slot::Done(r) => break r.clone(),
                Slot::Busy => {
                    break Err(Cause::Cycle {
                        kind: Kind::Curve,
                        id: c.id.clone(),
                    });
                }
                Slot::Open => {}
            }
            if let CurveCarrier::Placed { basis, placement } = &c.carrier {
                if let Err(e) = room.charge(1) {
                    reopen(&mut self.curves, &chain);
                    return Err(e);
                }
                set(&mut self.curves, at, Slot::Busy);
                let place = rigid(placement, self.mm).map_err(|fault| Cause::Placement {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    fault,
                });
                chain.push((at, place));
                match ids.get(Kind::Curve, basis) {
                    Ok(j) => at = j,
                    Err(e) => break Err(e),
                }
            } else {
                let r = self.base_curve(at, room).map(|c| Placed::given(c, at));
                if let Err(e) = &r
                    && interrupted(e)
                {
                    reopen(&mut self.curves, &chain);
                    return r;
                }
                set(&mut self.curves, at, Slot::Done(r.clone()));
                break r;
            }
        };
        let (mut made, mut before) = (base, at);
        for (k, place) in chain.into_iter().rev() {
            made = match (made, place) {
                (Err(e), _) | (Ok(_), Err(e)) => Err(e),
                (Ok(c), Ok(r)) => Ok(c.moved(before, r)),
            };
            before = k;
            set(&mut self.curves, k, Slot::Done(made.clone()));
        }
        made
    }

    /// A curve that is not placed.
    fn base_curve(&self, i: usize, room: &mut Room<'_>) -> Result<Made, Cause> {
        let mm = self.mm;
        let Some(c) = self.model.curves.get(i) else {
            return Err(Cause::Missing {
                kind: Kind::Curve,
                id: String::new(),
            });
        };
        let bad = || Cause::NotFinite {
            kind: Kind::Curve,
            id: c.id.clone(),
        };
        let ok = |b: bool| if b { Ok(()) } else { Err(bad()) };
        let made = match &c.carrier {
            CurveCarrier::Line { origin, direction } => {
                ok(finite(origin) && finite(direction))?;
                G::Line {
                    origin: scaled(*origin, mm),
                    vector: vector(*direction, 1.0),
                }
            }
            CurveCarrier::Circle { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                G::Circle {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            CurveCarrier::Ellipse {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                G::Ellipse {
                    position: placement(frame, mm),
                    semi_axis_1: major * mm,
                    semi_axis_2: minor * mm,
                }
            }
            CurveCarrier::Parabola { frame, focal } => {
                ok(frame_finite(frame) && focal.is_finite())?;
                G::Parabola {
                    position: placement(frame, mm),
                    focal_dist: focal * mm,
                }
            }
            CurveCarrier::Hyperbola {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                G::Hyperbola {
                    position: placement(frame, mm),
                    semi_axis: major * mm,
                    semi_imag_axis: minor * mm,
                }
            }
            CurveCarrier::Nurbs(n) => nurbs_curve(n, None, mm, room)?.ok_or_else(bad)?,
            CurveCarrier::NurbsWeighted(n) => {
                weighted_curve(n, &c.id, mm, room)?.ok_or_else(bad)?
            }
            // The net is the curve; the reader says that its form was left out.
            CurveCarrier::Form(f) if f.weighted => {
                weighted_curve(&f.net, &c.id, mm, room)?.ok_or_else(bad)?
            }
            CurveCarrier::Form(f) => {
                pay_curve(&f.net, room)?;
                nurbs_curve(&f.net, None, mm, room)?.ok_or_else(bad)?
            }
            CurveCarrier::Polyline { points } => {
                ok(points.iter().all(|p| finite(p)))?;
                G::Polyline(points.iter().map(|&p| scaled(p, mm)).collect())
            }
            CurveCarrier::Degenerate { point } => {
                ok(finite(point))?;
                return Ok(Made::Point(scaled(*point, mm)));
            }
            CurveCarrier::Other { kind } => {
                return Err(Cause::Unsupported {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                    name: kind.clone(),
                });
            }
            // `curve` resolves a placed carrier before it reaches here; one that did would be
            // a chain this step cannot follow.
            CurveCarrier::Placed { .. } => {
                return Err(Cause::Cycle {
                    kind: Kind::Curve,
                    id: c.id.clone(),
                });
            }
        };
        Ok(Made::Curve(Arc::new(made)))
    }

    /// The curve `id` a surface sweeps, resolved; a point is refused.
    fn profile(
        &mut self,
        ids: &Index<'_>,
        id: &str,
        room: &mut Room<'_>,
    ) -> Result<Arc<geom::Curve>, Cause> {
        let j = ids.get(Kind::Curve, id)?;
        match self.curve(ids, j, room)? {
            Made::Curve(c) => Ok(c),
            Made::Point(_) => Err(Cause::Point {
                kind: Kind::Curve,
                id: id.to_owned(),
            }),
        }
    }

    /// The surface at `i`, resolved.
    ///
    /// # Errors
    ///
    /// As [`Self::curve`].
    pub(crate) fn surface(
        &mut self,
        ids: &Index<'_>,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Arc<geom::Surface>, Cause> {
        let at = self.placed_surface(ids, i, room)?;
        own(&mut self.surfaces, i, at, room, |place, from, room| {
            Ok(Arc::new(place.surface(from, room)?))
        })
    }

    /// The surface at `i`, as [`Self::placed_curve`].
    fn placed_surface(
        &mut self,
        ids: &Index<'_>,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Placed<Arc<geom::Surface>>, Cause> {
        if let Slot::Done(r) = slot(&self.surfaces, i) {
            return r.clone();
        }
        let mut chain: Vec<(usize, Result<Rigid, Cause>)> = Vec::new();
        let mut at = i;
        let base = loop {
            let Some(s) = self.model.surfaces.get(at) else {
                break Err(Cause::Missing {
                    kind: Kind::Surface,
                    id: String::new(),
                });
            };
            match slot(&self.surfaces, at) {
                Slot::Done(r) => break r.clone(),
                Slot::Busy => {
                    break Err(Cause::Cycle {
                        kind: Kind::Surface,
                        id: s.id.clone(),
                    });
                }
                Slot::Open => {}
            }
            if let SurfaceCarrier::Placed { basis, placement } = &s.carrier {
                if let Err(e) = room.charge(1) {
                    reopen(&mut self.surfaces, &chain);
                    return Err(e);
                }
                set(&mut self.surfaces, at, Slot::Busy);
                let place = rigid(placement, self.mm).map_err(|fault| Cause::Placement {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    fault,
                });
                chain.push((at, place));
                match ids.get(Kind::Surface, basis) {
                    Ok(j) => at = j,
                    Err(e) => break Err(e),
                }
            } else {
                let r = (self.base_surface(ids, at, room)).map(|s| Placed::given(s, at));
                if let Err(e) = &r
                    && interrupted(e)
                {
                    reopen(&mut self.surfaces, &chain);
                    return r;
                }
                set(&mut self.surfaces, at, Slot::Done(r.clone()));
                break r;
            }
        };
        let (mut made, mut before) = (base, at);
        for (k, place) in chain.into_iter().rev() {
            made = match (made, place) {
                (Err(e), _) | (Ok(_), Err(e)) => Err(e),
                (Ok(s), Ok(r)) => Ok(s.moved(before, r)),
            };
            before = k;
            set(&mut self.surfaces, k, Slot::Done(made.clone()));
        }
        made
    }

    /// A surface that is not placed.
    fn base_surface(
        &mut self,
        ids: &Index<'_>,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Arc<geom::Surface>, Cause> {
        let mm = self.mm;
        let model = self.model;
        let Some(s) = model.surfaces.get(i) else {
            return Err(Cause::Missing {
                kind: Kind::Surface,
                id: String::new(),
            });
        };
        let bad = || Cause::NotFinite {
            kind: Kind::Surface,
            id: s.id.clone(),
        };
        let ok = |b: bool| if b { Ok(()) } else { Err(bad()) };
        let made = match &s.carrier {
            SurfaceCarrier::Plane { frame } => {
                ok(frame_finite(frame))?;
                GS::Plane {
                    position: placement(frame, mm),
                }
            }
            SurfaceCarrier::Cylinder { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                GS::Cylinder {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            SurfaceCarrier::Cone {
                frame,
                radius,
                half_angle,
            } => {
                ok(frame_finite(frame) && radius.is_finite() && half_angle.is_finite())?;
                GS::Cone {
                    position: placement(frame, mm),
                    radius: radius * mm,
                    semi_angle: *half_angle,
                }
            }
            SurfaceCarrier::Sphere { frame, radius } => {
                ok(frame_finite(frame) && radius.is_finite())?;
                GS::Sphere {
                    position: placement(frame, mm),
                    radius: radius * mm,
                }
            }
            SurfaceCarrier::Torus {
                frame,
                major,
                minor,
            } => {
                ok(frame_finite(frame) && major.is_finite() && minor.is_finite())?;
                GS::Torus {
                    position: placement(frame, mm),
                    major_radius: major * mm,
                    minor_radius: minor * mm,
                }
            }
            SurfaceCarrier::Nurbs(n) => nurbs_surface(n, None, mm, room)?.ok_or_else(bad)?,
            SurfaceCarrier::NurbsWeighted(n) => {
                weighted_surface(n, &s.id, mm, room)?.ok_or_else(bad)?
            }
            // The net is where the face is; the reader says that its definition was left out.
            SurfaceCarrier::Defined(d) if d.weighted => {
                weighted_surface(&d.net, &s.id, mm, room)?.ok_or_else(bad)?
            }
            SurfaceCarrier::Defined(d) => {
                pay_surface(&d.net, room)?;
                nurbs_surface(&d.net, None, mm, room)?.ok_or_else(bad)?
            }
            SurfaceCarrier::Extrusion { profile, vector: v } => {
                ok(finite(v))?;
                GS::Extrusion {
                    profile: self.profile(ids, profile, room)?,
                    vector: vector(*v, mm),
                }
            }
            SurfaceCarrier::Revolution {
                profile,
                origin,
                axis,
            } => {
                ok(finite(origin) && finite(axis))?;
                GS::Revolution {
                    profile: self.profile(ids, profile, room)?,
                    axis: geom::Axis1 {
                        origin: scaled(*origin, mm),
                        direction: Some(*axis),
                    },
                }
            }
            SurfaceCarrier::Other { kind } => {
                return Err(Cause::Unsupported {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                    name: kind.clone(),
                });
            }
            // As for curves: `surface` resolves a placed carrier first.
            SurfaceCarrier::Placed { .. } => {
                return Err(Cause::Cycle {
                    kind: Kind::Surface,
                    id: s.id.clone(),
                });
            }
        };
        Ok(Arc::new(made))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use std::collections::HashMap;
    use std::sync::Mutex;
    use std::thread::ThreadId;

    use super::*;
    use crate::{Curve, LengthUnit, NurbsCurve, NurbsSurface, Surface};

    const LINKS: usize = 2_000;

    /// For each thread that asks ([`ask`]): how many questions for the stop it has had since, and the
    /// one that finds the stop set.
    static ASKED: Mutex<Vec<(ThreadId, usize, usize)>> = Mutex::new(Vec::new());

    /// Counts a question for `stop`, and sets it at the one chosen.
    pub(super) fn asked(stop: &Stop) {
        let me = std::thread::current().id();
        if let Some((_, n, at)) = ASKED.lock().unwrap().iter_mut().find(|a| a.0 == me) {
            *n += 1;
            if n == at {
                stop.set();
            }
        }
    }

    /// Counts this thread's questions anew, the stop set at question `at`; gives how many there were.
    fn ask(at: usize) -> usize {
        let me = std::thread::current().id();
        let mut all = ASKED.lock().unwrap();
        let was = all.iter().position(|a| a.0 == me);
        let was = was.map_or(0, |i| all.swap_remove(i).1);
        all.push((me, 0, at));
        was
    }

    /// The placement of link `i`: a turn about z by the angle whose sine is 0.6, or about x by the one
    /// whose sine is 0.28, and a shift.
    fn step(i: usize) -> Placement {
        let shift = 0.001 * i as f64;
        let rows = if i.is_multiple_of(2) {
            [
                [0.8, -0.6, 0.0, 0.25],
                [0.6, 0.8, 0.0, -0.5],
                [0.0, 0.0, 1.0, shift],
            ]
        } else {
            [
                [1.0, 0.0, 0.0, shift],
                [0.0, 0.96, -0.28, 0.1],
                [0.0, 0.28, 0.96, -0.3],
            ]
        };
        Placement { rows }
    }

    /// The carrier `0` a spline, and each of `1..=LINKS` the one before placed by [`step`].
    fn chained() -> Model {
        let points = vec![[0.0, 0.0, 0.0], [3.0, 1.0, 0.0], [5.0, -2.0, 7.0]];
        let knots = vec![0.0, 0.0, 1.0, 2.0, 2.0];
        let curve = CurveCarrier::Nurbs(NurbsCurve {
            degree: 1,
            knots: knots.clone(),
            points: points.clone(),
            weights: None,
            periodic: false,
        });
        let raised = points.iter().map(|p| [p[0], p[1], p[2] + 1.0]).collect();
        let surface = SurfaceCarrier::Nurbs(NurbsSurface {
            u_degree: 1,
            v_degree: 1,
            u_knots: vec![0.0, 0.0, 1.0, 1.0],
            v_knots: knots,
            points: vec![points, raised],
            weights: None,
            u_periodic: false,
            v_periodic: false,
        });
        let (mut curves, mut surfaces) = (vec![curve], vec![surface]);
        for i in 0..LINKS {
            let (basis, placement) = (i.to_string(), step(i + 1));
            curves.push(CurveCarrier::Placed {
                basis: basis.clone(),
                placement,
            });
            surfaces.push(SurfaceCarrier::Placed { basis, placement });
        }
        let named = |(i, carrier)| Curve {
            id: format!("{i}"),
            carrier,
        };
        let curves = curves.into_iter().enumerate().map(named).collect();
        let named = |(i, carrier)| Surface {
            id: format!("{i}"),
            carrier,
        };
        let surfaces = surfaces.into_iter().enumerate().map(named).collect();
        Model {
            units: LengthUnit::Millimetre,
            tolerance: None,
            description: Vec::new(),
            bodies: vec![],
            regions: vec![],
            shells: vec![],
            faces: vec![],
            loops: vec![],
            coedges: vec![],
            edges: vec![],
            vertices: vec![],
            curves,
            surfaces,
            sources: vec![],
        }
    }

    fn curve_points(made: &Made) -> Vec<[f64; 3]> {
        match made {
            Made::Curve(c) => match &**c {
                G::BSpline(b) => b.points.clone(),
                other => panic!("{other:?}"),
            },
            Made::Point(p) => panic!("{p:?}"),
        }
    }

    fn surface_points(made: &geom::Surface) -> Vec<[f64; 3]> {
        match made {
            GS::BSpline(b) => b.points.concat(),
            other => panic!("{other:?}"),
        }
    }

    /// The carriers on a chain of placements share the points of the one at its end; one that is
    /// asked for has points of its own, and so has the one halfway to it.
    #[test]
    fn the_carriers_of_a_chain_share_their_points() {
        let model = chained();
        let ids = Index::new(&model);
        let (mut paid, stop) = (Budget::unlimited(), Stop::new());
        let mut room = Room {
            budget: &mut paid,
            stop: &stop,
        };
        let mut carriers = Carriers::new(&model, 1.0);
        carriers.curve(&ids, LINKS, &mut room).unwrap();
        carriers.surface(&ids, LINKS, &mut room).unwrap();

        let Ok(Made::Curve(base)) = carriers.curve(&ids, 0, &mut room) else {
            panic!("no curve");
        };
        let net = carriers.surface(&ids, 0, &mut room).unwrap();
        for i in 1..=LINKS {
            let Slot::Done(Ok(c)) = slot(&carriers.curves, i) else {
                panic!("{i}");
            };
            assert!(matches!(&c.base, Made::Curve(c) if Arc::ptr_eq(c, &base)));
            assert_eq!(c.own.is_some(), i == LINKS || i == LINKS / 2);
            let Slot::Done(Ok(s)) = slot(&carriers.surfaces, i) else {
                panic!("{i}");
            };
            assert!(Arc::ptr_eq(&s.base, &net));
            assert_eq!(s.own.is_some(), i == LINKS || i == LINKS / 2);
        }
    }

    /// How many placements the carriers `asked` for in turn go through, of a chain of `links` that has
    /// `leaves` more carriers placed on its far end.
    fn steps(links: usize, leaves: usize, asked: impl Iterator<Item = usize>) -> usize {
        let mut model = chained();
        model.surfaces.truncate(1);
        model.curves.truncate(1);
        for i in 1..=links + leaves {
            model.curves.push(Curve {
                id: i.to_string(),
                carrier: CurveCarrier::Placed {
                    basis: (i - 1).min(links).to_string(),
                    placement: step(i),
                },
            });
        }
        let ids = Index::new(&model);
        let (mut paid, stop) = (Budget::unlimited(), Stop::new());
        let mut room = Room {
            budget: &mut paid,
            stop: &stop,
        };
        let mut carriers = Carriers::new(&model, 1.0);
        let mut all = 0;
        for i in asked {
            let at = carriers.placed_curve(&ids, i, &mut room).unwrap();
            if at.own.is_none() {
                all += start(&carriers.curves, i, &at, &mut room).unwrap().1.len();
            }
            carriers.curve(&ids, i, &mut room).unwrap();
        }
        all
    }

    /// The work of a chain grows with its length, nearly, and not with its square, in whatever order
    /// its links are asked for, and where many carriers are placed on its far end.
    #[test]
    fn a_long_chain_is_not_gone_through_again_for_each_carrier() {
        for n in [1_000_usize, 8_000] {
            let most = n * (n.ilog2() as usize + 2);
            assert!(steps(n, 0, 1..=n) <= n);
            assert!(steps(n, 0, (1..=n).rev()) <= most);
            // Every link once, 7 being prime to both lengths.
            assert!(steps(n, 0, (0..n).map(|i| i * 7 % n + 1)) <= most);
            assert!(steps(n, n, n + 1..=2 * n) <= 4 * n);
        }
    }

    /// A carrier is, to the bit, where its placements put it one after another, each on all of the
    /// points the one before gives; whichever carriers of the chain were asked for before it.
    #[test]
    fn a_carrier_of_a_chain_is_where_each_placement_puts_it_in_turn() {
        let bits = |points: Vec<[f64; 3]>| -> Vec<[u64; 3]> {
            points.iter().map(|p| p.map(f64::to_bits)).collect()
        };
        let model = chained();
        let ids = Index::new(&model);
        let (mut paid, stop) = (Budget::unlimited(), Stop::new());
        let mut room = Room {
            budget: &mut paid,
            stop: &stop,
        };
        for asked in [
            [LINKS, 3, 2, 1, LINKS - 1],
            [1, 2, 3, LINKS - 1, LINKS],
            [3, LINKS, 1, LINKS - 1, 2],
        ] {
            let mut carriers = Carriers::new(&model, 1.0);
            let mut made = HashMap::new();
            for i in asked {
                let curve = curve_points(&carriers.curve(&ids, i, &mut room).unwrap());
                let net = surface_points(&carriers.surface(&ids, i, &mut room).unwrap());
                made.insert(i, (bits(curve), bits(net)));
            }
            let mut points = curve_points(&carriers.curve(&ids, 0, &mut room).unwrap());
            let mut net = surface_points(&carriers.surface(&ids, 0, &mut room).unwrap());
            for i in 1..=LINKS {
                let one = rigid(&step(i), 1.0).unwrap();
                points = points.iter().map(|p| one.point(*p)).collect();
                net = net.iter().map(|p| one.point(*p)).collect();
                if let Some((curve, surface)) = made.get(&i) {
                    assert!(*curve == bits(points.clone()), "the curve {i}");
                    assert!(*surface == bits(net.clone()), "the surface {i}");
                }
            }
        }
    }

    /// What resolving the last carrier of [`chained`] costs: each link once to follow the chain and
    /// once to go back along it, each of its 3 points, moved over each half of the chain, four
    /// units and one for each placement, and each half's copy of 5 knots and their multiplicities.
    const ALL: u64 = 2 * LINKS as u64 + 3 * (2 * POINT_UNITS + LINKS as u64) + 2 * 10;

    /// The curve at the end of [`chained`] on `limit` units, and what was used of them.
    fn last(
        carriers: &mut Carriers<'_>,
        ids: &Index<'_>,
        limit: u64,
        stop: &Stop,
    ) -> (Result<Made, Cause>, u64) {
        let mut budget = Budget::new(limit);
        let mut room = Room {
            budget: &mut budget,
            stop,
        };
        let made = carriers.curve(ids, LINKS, &mut room);
        (made, budget.used())
    }

    /// A carrier is paid for the first time it is asked for, by its chain and its points.
    #[test]
    fn a_placed_carrier_is_paid_for_once() {
        let model = chained();
        let ids = Index::new(&model);
        let mut carriers = Carriers::new(&model, 1.0);
        let (made, used) = last(&mut carriers, &ids, ALL, &Stop::new());
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(used, ALL);
        let (made, used) = last(&mut carriers, &ids, 0, &Stop::new());
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(used, 0);
    }

    /// Where the budget runs out or the stop is set, nothing is kept that says so: asked for again,
    /// the carrier is the one a first question gives, to the bit.
    #[test]
    fn a_carrier_that_was_not_finished_is_resolved_anew() {
        let model = chained();
        let ids = Index::new(&model);
        let bits = |made: &Made| -> Vec<[u64; 3]> {
            let points = curve_points(made);
            points.iter().map(|p| p.map(f64::to_bits)).collect()
        };
        let first = last(&mut Carriers::new(&model, 1.0), &ids, ALL, &Stop::new()).0;
        let first = bits(&first.unwrap());
        let links = LINKS as u64;
        // In following the chain, in going back along it, before each half's points, and at the end.
        for limit in [0, 1, links - 1, links, 2 * links, 2 * links + 100, ALL - 1] {
            let mut carriers = Carriers::new(&model, 1.0);
            let why = last(&mut carriers, &ids, limit, &Stop::new()).0;
            let why = why.expect_err("not enough");
            assert_eq!(why.kind(), ErrorKind::Exhausted, "{limit}");
            assert!(
                !(carriers.curves.iter()).any(|s| matches!(s, Slot::Busy | Slot::Done(Err(_)))),
                "{limit}"
            );
            let again = last(&mut carriers, &ids, ALL, &Stop::new()).0;
            assert!(bits(&again.unwrap()) == first, "{limit}");
        }
        let mut carriers = Carriers::new(&model, 1.0);
        let stop = Stop::new();
        stop.set();
        let why = last(&mut carriers, &ids, ALL, &stop).0;
        let why = why.expect_err("stopped");
        assert_eq!(why.kind(), ErrorKind::Cancelled);
        let again = last(&mut carriers, &ids, ALL, &Stop::new()).0;
        assert_eq!(bits(&again.unwrap()), first);
    }

    /// The same for a surface that sweeps a placed curve: the curve that could not be paid for is no
    /// reason to refuse the surface for good.
    #[test]
    fn a_surface_whose_profile_was_not_finished_is_resolved_anew() {
        let mut model = chained();
        model.surfaces.push(Surface {
            id: "swept".to_owned(),
            carrier: SurfaceCarrier::Extrusion {
                profile: LINKS.to_string(),
                vector: [0.0, 0.0, 1.0],
            },
        });
        model.surfaces.push(Surface {
            id: "placed".to_owned(),
            carrier: SurfaceCarrier::Placed {
                basis: "swept".to_owned(),
                placement: step(0),
            },
        });
        let ids = Index::new(&model);
        let mut carriers = Carriers::new(&model, 1.0);
        let stop = Stop::new();
        let mut on = |limit: u64| {
            let mut budget = Budget::new(limit);
            let mut room = Room {
                budget: &mut budget,
                stop: &stop,
            };
            let made = carriers.surface(&ids, LINKS + 2, &mut room);
            made.map(|_| ()).map_err(|e| e.kind())
        };
        for limit in [0, 1, LINKS as u64, ALL] {
            assert_eq!(on(limit), Err(ErrorKind::Exhausted), "{limit}");
        }
        assert_eq!(on(ALL), Ok(()));
    }

    /// The stop set at any one of the questions for it ends the work there: nothing is asked or done
    /// after it, and the carrier is whole when it is asked for again.
    #[test]
    fn a_stop_on_the_way_ends_a_carrier_where_it_is_set() {
        let model = chained();
        let ids = Index::new(&model);
        let on = |carriers: &mut Carriers<'_>, at: usize| {
            ask(at);
            let made = last(carriers, &ids, ALL, &Stop::new()).0;
            let asked = ask(usize::MAX);
            (made, asked)
        };
        let (whole, all) = on(&mut Carriers::new(&model, 1.0), usize::MAX);
        let whole = curve_points(&whole.unwrap());
        // Each link twice, and for each half what is paid and the points.
        assert!(all > 2 * LINKS + 2, "{all}");
        for at in [1, LINKS / 2, LINKS, LINKS + 1, 2 * LINKS + 1, all - 1, all] {
            let mut carriers = Carriers::new(&model, 1.0);
            let (made, asked) = on(&mut carriers, at);
            assert_eq!(made.expect_err("stopped").kind(), ErrorKind::Cancelled);
            assert_eq!(asked, at);
            let (again, _) = on(&mut carriers, usize::MAX);
            assert_eq!(curve_points(&again.unwrap()), whole, "{at}");
        }
    }

    /// However long the chain, the stop is asked for again after [`BLOCK`] placements, for a point, a
    /// direction and a list alike, and they end where one placement after another puts them.
    #[test]
    fn a_stop_is_heard_within_a_long_chain() {
        let links: Vec<Rigid> = (0..5 * BLOCK / 2)
            .map(|i| rigid(&step(i % LINKS), 1.0).unwrap())
            .collect();
        let (mut paid, stop) = (Budget::unlimited(), Stop::new());
        let room = Room {
            budget: &mut paid,
            stop: &stop,
        };
        let from = [0.5, -0.25, 2.0];
        let point = links.iter().fold(from, |p, r| r.point(p));
        let dir = links.iter().fold(from, |v, r| r.dir(v));
        let place = Placements(links);
        let asked = || ask(usize::MAX);
        asked();
        assert_eq!(place.point(from, &room).unwrap(), point);
        assert_eq!(asked(), 3);
        assert_eq!(place.dir(from, &room).unwrap(), dir);
        assert_eq!(asked(), 3);
        let mut two = [from; 2];
        place.through(&mut two, Rigid::point, &room).unwrap();
        assert_eq!(two, [point; 2]);
        // Each point by itself in the two whole blocks, both at once in the half one.
        assert_eq!(asked(), 5);
        ask(2);
        let why = place.point(from, &room).unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Cancelled);
        assert_eq!(asked(), 2);
    }

    /// A spline is charged for all that is copied of it, also where it has far more knots, weights or
    /// empty rows than points: nothing has refused it yet.
    #[test]
    fn a_placed_spline_is_charged_for_what_is_beside_its_points() {
        const MANY: usize = 1_000;
        let point = vec![[1.0, 2.0, 3.0]];
        let curve = |knots: usize, weights: Option<usize>| {
            CurveCarrier::Nurbs(NurbsCurve {
                degree: 1,
                knots: vec![0.0; knots],
                points: point.clone(),
                weights: weights.map(|n| vec![1.0; n]),
                periodic: false,
            })
        };
        let surface = |rows: usize, knots: [usize; 2], weights: Option<Vec<Vec<f64>>>| {
            let mut points = vec![Vec::new(); rows];
            points[0] = point.clone();
            SurfaceCarrier::Nurbs(NurbsSurface {
                u_degree: 1,
                v_degree: 1,
                u_knots: vec![0.0; knots[0]],
                v_knots: vec![0.0; knots[1]],
                points,
                weights,
                u_periodic: false,
                v_periodic: false,
            })
        };
        let many = MANY as u64;
        // A link followed and gone back along, and one point through one placement.
        let least = 2 + POINT_UNITS + 1;
        let placement = step(0);
        let basis = || "0".to_owned();
        for (carrier, beside) in [
            (curve(0, None), 0),
            (curve(MANY, None), 2 * many),
            (curve(0, Some(MANY)), many),
        ] {
            let mut model = chained();
            model.curves[0].carrier = carrier;
            model.curves[1].carrier = CurveCarrier::Placed {
                basis: basis(),
                placement,
            };
            let ids = Index::new(&model);
            let on = |limit: u64| {
                let mut budget = Budget::new(limit);
                let stop = Stop::new();
                let mut room = Room {
                    budget: &mut budget,
                    stop: &stop,
                };
                let made = Carriers::new(&model, 1.0).curve(&ids, 1, &mut room);
                made.map(|_| ()).map_err(|e| e.kind())
            };
            assert_eq!(on(least + beside), Ok(()));
            assert_eq!(on(least + beside - 1), Err(ErrorKind::Exhausted));
        }
        for (carrier, beside) in [
            (surface(1, [0, 0], None), 1),
            (surface(MANY, [0, 0], None), many),
            (surface(1, [MANY, 0], None), 1 + 2 * many),
            (surface(1, [0, MANY], None), 1 + 2 * many),
            (surface(1, [0, 0], Some(vec![vec![1.0; MANY]])), 2 + many),
            (surface(1, [0, 0], Some(vec![Vec::new(); MANY])), 1 + many),
        ] {
            let mut model = chained();
            model.surfaces[0].carrier = carrier;
            model.surfaces[1].carrier = SurfaceCarrier::Placed {
                basis: basis(),
                placement,
            };
            let ids = Index::new(&model);
            let on = |limit: u64| {
                let mut budget = Budget::new(limit);
                let stop = Stop::new();
                let mut room = Room {
                    budget: &mut budget,
                    stop: &stop,
                };
                let made = Carriers::new(&model, 1.0).surface(&ids, 1, &mut room);
                made.map(|_| ()).map_err(|e| e.kind())
            };
            assert_eq!(on(least + beside), Ok(()));
            assert_eq!(on(least + beside - 1), Err(ErrorKind::Exhausted));
        }
    }

    /// A net that is read for a definition, a form or its weighted points is paid for before it is
    /// gone through, once, and the stop is heard while it is copied. What was not finished is made anew.
    #[test]
    fn a_net_is_paid_for_before_it_is_copied() {
        use crate::definition::{
            Against, BallPatch, Claim, ClaimBasis, CurveForm, Defined, SurfaceDefinition,
        };
        const MANY: usize = 2 * BLOCK;
        let curve = NurbsCurve {
            degree: 1,
            knots: vec![0.0; 7],
            points: vec![[1.0; 3]; MANY],
            weights: Some(vec![1.0; MANY]),
            periodic: false,
        };
        let surface = NurbsSurface {
            u_degree: 1,
            v_degree: 1,
            u_knots: vec![0.0; 3],
            v_knots: vec![0.0; 4],
            points: vec![vec![[1.0; 3]; MANY / 4]; 4],
            weights: Some(vec![vec![1.0; MANY / 4]; 4]),
            u_periodic: false,
            v_periodic: false,
        };
        let form = |weighted| {
            CurveCarrier::Form(Box::new(CurveForm {
                exact: String::new(),
                net: curve.clone(),
                weighted,
                within: None,
            }))
        };
        let defined = |weighted| {
            SurfaceCarrier::Defined(Box::new(Defined {
                net: surface.clone(),
                weighted,
                definition: SurfaceDefinition::BallPatch(BallPatch {
                    centre: [0.0; 3],
                    radius: 1.0,
                }),
                source: None,
                placement: None,
                map: None,
                claim: Claim {
                    bound: None,
                    basis: ClaimBasis::Estimated,
                    against: Against::Definition,
                    aim: None,
                },
            }))
        };
        let mut model = chained();
        model.curves.truncate(1);
        model.surfaces.truncate(1);
        // Each point, its weight, and each knot with its multiplicity; a surface's rows, twice, too.
        let all = (POINT_UNITS + 1) * MANY as u64 + 2 * 7;
        for i in 0..6 {
            match i {
                0 => model.curves[0].carrier = form(false),
                1 => model.curves[0].carrier = form(true),
                2 => model.curves[0].carrier = CurveCarrier::NurbsWeighted(curve.clone()),
                3 => model.surfaces[0].carrier = defined(false),
                4 => model.surfaces[0].carrier = defined(true),
                _ => model.surfaces[0].carrier = SurfaceCarrier::NurbsWeighted(surface.clone()),
            }
            // A surface's payment is two: its rows, then the rest.
            let (grant, paid) = if i < 3 { (all, 1) } else { (all + 8, 2) };
            let ids = Index::new(&model);
            let mut carriers = Carriers::new(&model, 1.0);
            let mut on = |limit: u64, at: usize| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let mut room = Room {
                    budget: &mut budget,
                    stop: &stop,
                };
                ask(at);
                let made = if i < 3 {
                    carriers.curve(&ids, 0, &mut room).map(|_| ())
                } else {
                    carriers.surface(&ids, 0, &mut room).map(|_| ())
                };
                (made.map_err(|e| e.kind()), ask(usize::MAX), budget.used())
            };
            let never = usize::MAX;
            assert_eq!(on(grant - 1, never).0, Err(ErrorKind::Exhausted), "{i}");
            for at in [1, paid + 1, paid + 2] {
                let (made, asked, _) = on(grant, at);
                assert_eq!((made, asked), (Err(ErrorKind::Cancelled), at), "{i}");
            }
            assert_eq!(on(grant, never), (Ok(()), paid + 2, grant), "{i}");
            assert_eq!(on(0, never), (Ok(()), 0, 0), "{i}");
        }
    }
    /// A pcurve whose points are written multiplied by their weights is paid for, points, knots and
    /// weights; one whose are not is free, as it was.
    #[test]
    fn a_weighted_pcurve_is_paid_for() {
        let n = crate::NurbsPcurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 2.0, 2.0],
            points: vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]],
            weights: Some(vec![1.0; 3]),
        };
        let paid = |p: &Pcurve, limit: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut room = Room {
                budget: &mut budget,
                stop: &stop,
            };
            let paid = pay_pcurve(p, &mut room).map_err(|e| e.kind());
            (paid, budget.used())
        };
        let all = 3 * POINT_UNITS + 5 + 3;
        let weighted = Pcurve::NurbsWeighted(n.clone());
        assert_eq!(paid(&weighted, all), (Ok(()), all));
        assert_eq!(paid(&weighted, all - 1).0, Err(ErrorKind::Exhausted));
        assert_eq!(paid(&Pcurve::Nurbs(n), 0), (Ok(()), 0));
    }
}
