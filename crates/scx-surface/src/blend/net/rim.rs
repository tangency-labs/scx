// Written for solidcorex. Apache-2.0.
//! The curve two faces meet in, written from the faces (row `PF5548`).
//!
//! A chamfer held from its edge ([`super::super::Size::Chords`]) runs its sections square to
//! the edge, so its foot at depth `d` moves along the edge at the rate `1 - d k`, `k` the
//! edge's curvature in the foot's plane. An edge's own curve is fitted within a tolerance on
//! position: its curvature is off the faces' by a part in ten thousand, which where `d` is
//! near `1 / k` is the whole of the rate, and of either sign.
//!
//! [`rim`] writes the curve again as a quintic on the edge's own parameter. At each place (the
//! edge curve's knots, where the edge crosses a line past which a face bends differently, and as
//! many between as the aim needs) it takes the point both faces share in the plane square to the
//! edge's curve, the direction `n_0 x n_1`, and the acceleration whose parts along `n_0` and
//! `n_1` are the faces' normal curvatures in that direction. The speed and the acceleration's
//! part along the edge are the plane's own as it goes along the edge, its equation
//! differentiated: the edge's speed would be another parameter's than the points', and the curve
//! between two places would make up for it. A crossing is read from each side.
//!
//! **Where a face bends differently.** The knot lines of a NURBS face, and those a procedural
//! face takes from its base ([`lines`]). An analytic face has none: at its quarter turns only its
//! parameter changes, and nothing read here (a point, a normal, a curvature in a direction) knows
//! of the parameter.
//!
//! **Between the places the rim is measured** (`Owed::RimBetween`, pending): at five stations of
//! each span ([`STATIONS`]) the faces' own point, direction and curvature are solved in the plane
//! square to the written curve, and the span is halved while any is off by more than the aim. A
//! bend the faces make wholly between two stations is not seen. An aim that is still missed where
//! a span can be halved no more is stated ([`Rim::missed`]), never a refusal: the aim is this
//! module's caller's own, and the edge's curve it would fall back to is further off.
//!
//! **Two places too near.** The second derivative of a span of length `h` reads the rounding `r`
//! of its two points as some `6 r / h^2`, so under a length ([`Edge::hair`]) a span says more of
//! rounding than of the faces, and no span is halved under it. An edge can have a knot 1e-14 from
//! a crossing, or end so near one. Places that near are made one before anything is written
//! ([`Edge::apart`]), and each side is read on its own side's pieces of the edge and of the faces,
//! carried over the hair.
//!
//! **Far from the origin.** A curve's points are stored to a part of their coordinates, and its
//! second derivative reads that over a span's length squared. So the rim is read, written and
//! measured in a frame near it ([`Near`]): the faces and the edge are moved by one translation
//! that takes the edge to the origin, a face whose parameters run far is read from an origin near
//! the edge, and the finished curve's points are moved back, each rounded once.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::breaks;
use crate::Surface;
use crate::procedural::base;

/// How far a curve is from the two faces' own intersection, against the intersection's point in
/// the plane square to the curve: the most of what is read at the stations of its spans, or an
/// aim for that. Of a rim far from the origin it is that of the curve in the frame near it that
/// it is written in; moving it back rounds its points once more.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RimOff {
    /// The distance (mm).
    pub off: f64,
    /// The sine of the angle between the directions.
    pub turn: f64,
    /// The length of the curvature vectors' difference (1/mm).
    pub bend: f64,
}

impl RimOff {
    const NONE: Self = Self {
        off: 0.0,
        turn: 0.0,
        bend: 0.0,
    };

    fn worst(self, o: Self) -> Self {
        Self {
            off: self.off.max(o.off),
            turn: self.turn.max(o.turn),
            bend: self.bend.max(o.bend),
        }
    }

    fn within(self, aim: Self) -> bool {
        self.off <= aim.off && self.turn <= aim.turn && self.bend <= aim.bend
    }
}

/// The curve two faces meet in ([`rim`]).
#[derive(Debug, Clone)]
pub struct Rim {
    /// It, on the edge's own parameter.
    pub curve: Arc<NurbsCurve<3>>,
    /// How far it is from the faces' own intersection, measured.
    pub off: RimOff,
    /// Whether that is over the aim somewhere no span could be halved further.
    pub missed: bool,
    /// The furthest it is from the edge's own curve at the same parameter (mm), measured.
    pub moved: f64,
}

/// Why [`rim`] writes no curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RimError {
    /// The faces' point near the edge at `t` is not solved.
    Unsolved {
        /// The edge's parameter.
        t: f64,
    },
    /// The curve the faces meet in is further from the edge than the edge's accuracy, so it is
    /// not shown to be the edge's: what [`rim`]'s caller finds of [`Rim::moved`].
    Strays {
        /// How far (mm).
        by: f64,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The search was stopped.
    Stopped,
}

/// The most places a rim is written at: past them no span is halved.
const PLACES: usize = 4096;

/// Where in a span the written curve is held against the faces. The span is a quintic with the
/// faces' point, direction and curvature at both ends, so what it is off by goes first as
/// `u^3 (1 - u)^3`, whose second derivative is greatest at the middle and next near the ends.
const STATIONS: [f64; 5] = [0.125, 0.3125, 0.5, 0.6875, 0.875];

/// The curve `faces` meet in, each with the edge's pcurve on it, near `own`, the edge's curve,
/// over `over`, measured within `aim` where its spans can be made short enough (module docs).
///
/// # Errors
///
/// [`RimError`], but for [`RimError::Strays`].
pub fn rim(
    faces: [(&Surface, &Curve2); 2],
    own: &NurbsCurve<3>,
    over: Extent1d,
    aim: RimOff,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rim, RimError> {
    let mid = over.mid();
    let near = Near::of(faces, own, mid).ok_or(RimError::Unsolved { t: mid })?;
    let edge = Edge {
        faces: [(&near.faces[0], faces[0].1), (&near.faces[1], faces[1].1)],
        from: near.from,
        own: Curve::Nurbs(Arc::new(near.own.clone())),
        aim,
        most: over.length() / 1024.0,
    };
    let mut ts = vec![over.min()];
    let inside = |k: &f64| *k > over.min() && *k < over.max();
    ts.extend(own.knots().iter().copied().filter(inside));
    ts.push(over.max());
    ts.dedup();
    let mut places = Vec::with_capacity(ts.len());
    for t in ts {
        places.push(edge.place(t, None)?);
    }
    let places = edge.apart(&edge.crossed(places)?)?;
    let mut out: Vec<PlaceAt> = Vec::with_capacity(2 * places.len());
    let mut off = RimOff::NONE;
    let (mut missed, mut moved) = (false, 0.0_f64);
    // the places still to be reached, the next last
    let mut ahead: Vec<PlaceAt> = places;
    ahead.reverse();
    while let Some(b) = ahead.pop() {
        let Some(a) = out.last().copied() else {
            out.push(b);
            continue;
        };
        stop.check().map_err(|_| RimError::Stopped)?;
        budget
            .charge(STATIONS.len() as u64)
            .map_err(RimError::Exhausted)?;
        let mid = 0.5 * (a.t + b.t);
        let halves = 0.5 * (b.t - a.t) > edge.hair(&a).max(edge.hair(&b))
            && out.len() + ahead.len() < PLACES;
        match edge.measured(&a, &b) {
            Ok((x, m)) if x.within(aim) || !halves => {
                missed |= !x.within(aim);
                off = off.worst(x);
                moved = moved.max(m);
                out.push(b);
            }
            Err(e) if !halves => return Err(e),
            _ => {
                let c = edge.place(mid, None)?;
                ahead.push(b);
                ahead.push(c);
            }
        }
    }
    let back = [-near.by.x, -near.by.y, -near.by.z];
    let curve = written(&out)
        .and_then(|c| moved_by(c, back))
        .ok_or(RimError::Unsolved { t: mid })?;
    off.off += near.rounded;
    Ok(Rim {
        curve,
        off,
        missed,
        moved: moved + near.rounded,
    })
}

/// The values of `axis` strictly between `lo` and `hi` past which `s` bends differently,
/// increasing: the knots of a NURBS surface, and what a procedural one takes from its base. An
/// analytic face has none (module docs). `None` where they cannot be told ([`breaks::knots`]).
fn lines(s: &Surface, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<f64>> {
    Some(match s {
        Surface::Nurbs(n) => breaks::knots(n, axis, lo, hi)?.collect(),
        Surface::Procedural(_) => base::arcs(s, axis)
            .and_then(|a| a.breaks(lo, hi))
            .unwrap_or_default(),
        _ => Vec::new(),
    })
}

/// How far the rounding of a solved place leaves a coordinate of size `x`.
fn rounding(x: f64) -> f64 {
    256.0 * f64::EPSILON * (1.0 + x.abs())
}

/// A place's point and first two derivatives by the edge's parameter, read from one side of it.
type Jet = [Vec3; 3];

/// A place of the rim.
#[derive(Debug, Clone, Copy)]
struct PlaceAt {
    t: f64,
    /// Its place on each face.
    uv: [Point2; 2],
    /// Read from before it and from after it.
    jets: [Jet; 2],
    /// On each face, which of `u` and `v` stand on a line it crosses there ([`lines`]).
    lines: [[bool; 2]; 2],
}

/// The coordinate (mm) past which a rim is read near the origin ([`Near`]).
const FAR: f64 = 32.0;

/// The faces and the edge's curve in a frame near the edge (module docs): themselves where the
/// edge is near the origin and its places near its faces' own.
struct Near {
    faces: [Surface; 2],
    /// By face, the parameters its new origin is at in its old ones.
    from: [Vec2; 2],
    own: NurbsCurve<3>,
    /// What everything was moved by.
    by: Vec3,
    /// The most that the moves, there and back, put a point off (mm).
    rounded: f64,
}

impl Near {
    fn of(faces: [(&Surface, &Curve2); 2], own: &NurbsCurve<3>, mid: f64) -> Option<Self> {
        let [x, y, z] = own.point(mid, Approach::Above).ok()?;
        let far = x.abs().max(y.abs()).max(z.abs());
        // whole millimetres, so that the points near the edge are moved exactly
        let by = if far > FAR {
            Vec3::new(-x.round(), -y.round(), -z.round())
        } else {
            Vec3::splat(0.0)
        };
        let still = by == Vec3::splat(0.0);
        let mut most = if still { 0.0 } else { far };
        let mut one = |(s, c): (&Surface, &Curve2)| -> Option<(Surface, Vec2)> {
            let at = c.point(mid);
            let whole = |x: f64| if x.abs() > FAR { x.round() } else { 0.0 };
            // the directions the face is the same moved along: any of a plane, a cylinder's axis
            let from = match s {
                Surface::Plane(_) => Vec2::new(whole(at.x), whole(at.y)),
                Surface::Cylinder(_) => Vec2::new(0.0, whole(at.y)),
                _ => Vec2::new(0.0, 0.0),
            };
            if still && from.x == 0.0 && from.y == 0.0 {
                return Some((s.clone(), from));
            }
            let j = s.jet::<1>(at, [Approach::Above; 2]);
            let slid = j.get(1, 0)? * from.x + j.get(0, 1)? * from.y;
            most = most.max(from.x.abs()).max(from.y.abs());
            let (s, _) = s.transformed(&Affine::translation(slid + by)).ok()?;
            Some((s, from))
        };
        let [(a, fa), (b, fb)] = [one(faces[0])?, one(faces[1])?];
        let own = if still {
            own.clone()
        } else {
            let [dx, dy, dz] = [by.x, by.y, by.z];
            let points = (own.points().iter())
                .map(|&[x, y, z]| [x + dx, y + dy, z + dz])
                .collect();
            let weights = own.weights().map(<[f64]>::to_vec);
            NurbsCurve::new(own.knot_vector().clone(), points, weights).ok()?
        };
        Some(Self {
            faces: [a, b],
            from: [fa, fb],
            own,
            by,
            rounded: 16.0 * f64::EPSILON * most,
        })
    }
}

/// `c`, a curve of no weights, moved by `d`: itself where that is nothing.
fn moved_by(c: Arc<NurbsCurve<3>>, d: [f64; 3]) -> Option<Arc<NurbsCurve<3>>> {
    if d.iter().all(|&x| x == 0.0) {
        return Some(c);
    }
    let points = (c.points().iter())
        .map(|p| core::array::from_fn(|i| p.get(i).zip(d.get(i)).map_or(f64::NAN, |(p, d)| p + d)))
        .collect();
    NurbsCurve::new(c.knot_vector().clone(), points, None)
        .ok()
        .map(Arc::new)
}

/// By `u` and `v`, the line a place on a face is on, or is read from ([`Side::carried`]).
type Lines = [Option<f64>; 2];

struct Edge<'a> {
    /// Each with the edge's pcurve on it, in the parameters the face had before [`Near`].
    faces: [(&'a Surface, &'a Curve2); 2],
    /// By face, [`Near::from`].
    from: [Vec2; 2],
    own: Curve,
    aim: RimOff,
    /// The most a hair may be ([`Edge::hair`]): an aim no span can meet does not make the edge's
    /// places one.
    most: f64,
}
/// A face at a place: its point, partials and unit normal.
struct Side {
    p: Vec3,
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
    n: Vec3,
}

impl Side {
    fn at(s: &Surface, uv: Point2, from: [Approach; 2]) -> Option<Self> {
        let j = s.jet::<2>(uv, from);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let n = su.cross(sv);
        let l = n.length();
        (l > 0.0 && l.is_finite()).then_some(())?;
        Some(Self {
            p: j.get(0, 0)?,
            su,
            sv,
            suu: j.get(2, 0)?,
            suv: j.get(1, 1)?,
            svv: j.get(0, 2)?,
            n: n * l.recip(),
        })
    }

    /// The face at `uv` as its piece on the side `from` of the lines `on` goes on to there: read on
    /// them, and carried from them to `uv` by its third derivatives. (By its second ones the
    /// curvature stays the line's, 6e-9 off 6e-8 past it on a hole of 5.)
    fn carried(s: &Surface, uv: Point2, on: Lines, from: [Approach; 2]) -> Option<Self> {
        let at = Point2::new(on[0].unwrap_or(uv.x), on[1].unwrap_or(uv.y));
        let (x, y) = (uv.x - at.x, uv.y - at.y);
        if x == 0.0 && y == 0.0 {
            return Self::at(s, at, from);
        }
        let j = s.jet::<3>(at, from);
        // a derivative at `uv`, from its own at the line and those of the next order
        let to = |i: usize, k: usize| -> Option<Vec3> {
            Some(j.get(i, k)? + j.get(i + 1, k)? * x + j.get(i, k + 1)? * y)
        };
        let (suu, suv, svv) = (to(2, 0)?, to(1, 1)?, to(0, 2)?);
        let mid = |a: Vec3, i: usize, k: usize| Some((a + j.get(i, k)?) * 0.5);
        let (uu, uv, vv) = (mid(suu, 2, 0)?, mid(suv, 1, 1)?, mid(svv, 0, 2)?);
        let (u0, v0) = (j.get(1, 0)?, j.get(0, 1)?);
        let (su, sv) = (u0 + uu * x + uv * y, v0 + uv * x + vv * y);
        let n = su.cross(sv);
        let l = n.length();
        (l > 0.0 && l.is_finite()).then_some(())?;
        Some(Self {
            p: j.get(0, 0)? + (u0 + su) * (0.5 * x) + (v0 + sv) * (0.5 * y),
            su,
            sv,
            suu,
            suv,
            svv,
            n: n * l.recip(),
        })
    }

    /// The `uv` rate at which the face's point moves at `d`, less `d`'s part along the normal.
    fn rate(&self, d: Vec3) -> Vec2 {
        let n = self.su.cross(self.sv);
        let k = n.dot(n).recip();
        Vec2::new(d.cross(self.sv).dot(n) * k, self.su.cross(d).dot(n) * k)
    }

    /// The part along the normal of the acceleration of any point that goes along the face at the
    /// velocity `d`.
    fn bend(&self, d: Vec3) -> f64 {
        let r = self.rate(d);
        let bent = self.suu * (r.x * r.x) + self.suv * (2.0 * r.x * r.y) + self.svv * (r.y * r.y);
        bent.dot(self.n)
    }
}

/// `x` with `rows[k] . x = b[k]`.
fn solved([a, b, c]: [Vec3; 3], [x, y, z]: [f64; 3]) -> Option<Vec3> {
    let det = a.dot(b.cross(c));
    let v = (b.cross(c) * x + c.cross(a) * y + a.cross(b) * z) * det.recip();
    (v.x.is_finite() && v.y.is_finite() && v.z.is_finite()).then_some(v)
}

fn pick2(uv: Point2, axis: usize) -> f64 {
    if axis == 0 { uv.x } else { uv.y }
}

impl Edge<'_> {
    /// The length by the edge's parameter under which a span at `p` says more of rounding than of
    /// the faces: its two points, each rounded some `r`, put its second derivative off by some
    /// `6 r / h^2` (the quintic `10 u^3 - 15 u^4 + 6 u^5` between two points bends by 5.8 at the
    /// most), which there is the aim's bend. No more than [`Edge::most`].
    fn hair(&self, p: &PlaceAt) -> f64 {
        let [[at, v, _], _] = p.jets;
        let r = 8.0 * f64::EPSILON * (1.0 + at.length());
        ((6.0 * r / self.aim.bend).sqrt() / v.length()).min(self.most)
    }

    /// The place at `t`, on the lines `on` (per face and axis) and on any other it stands on to
    /// rounding.
    fn place(&self, t: f64, on: Option<[Lines; 2]>) -> Result<PlaceAt, RimError> {
        self.solved_at(t, on.unwrap_or_default(), [t; 2])
            .ok_or(RimError::Unsolved { t })
    }

    /// The faces' point in the plane through `at` square to `square`, with its `uv` on each,
    /// near `uv`.
    fn point(&self, at: Vec3, square: Vec3, mut uv: [Point2; 2]) -> Option<(Vec3, [Point2; 2])> {
        let above = [Approach::Above; 2];
        let [(s0, _), (s1, _)] = self.faces;
        let mut p = at;
        let mut last = f64::INFINITY;
        // Newton on the point in the plane and on both faces' tangent planes, run on while it
        // still closes
        for _ in 0..24 {
            let (a, b) = (Side::at(s0, uv[0], above)?, Side::at(s1, uv[1], above)?);
            let to = solved(
                [a.n, b.n, square],
                [a.n.dot(a.p), b.n.dot(b.p), square.dot(at)],
            )?;
            let (ra, rb) = (a.rate(to - a.p), b.rate(to - b.p));
            let step = (to - p)
                .length()
                .max((to - a.p).length())
                .max((to - b.p).length());
            if step >= last {
                break;
            }
            (p, last) = (to, step);
            uv = [
                Point2::new(uv[0].x + ra.x, uv[0].y + ra.y),
                Point2::new(uv[1].x + rb.x, uv[1].y + rb.y),
            ];
        }
        // settled: what is left is the points' own rounding
        (last <= rounding(p.length())).then_some((p, uv))
    }

    /// [`Edge::place`], the edge read before it on the piece that ends at the first of `reach`
    /// and after it on the one that starts at the last. Each face is read on the pieces that meet
    /// in the lines `on`: `uv` is a line's own where it is on it to rounding, and stays where the
    /// faces meet where it is a hair off ([`Edge::apart`]).
    fn solved_at(&self, t: f64, on: [Lines; 2], reach: [f64; 2]) -> Option<PlaceAt> {
        let [(s0, c0), (s1, c1)] = self.faces;
        let j = self.own.jet::<1>(t, Approach::Above);
        let ([rate], at) = (j.d, j.point - Point3::ORIGIN);
        let [f0, f1] = self.from;
        let (p, mut uv) = self.point(at, rate, [c0.point(t) - f0, c1.point(t) - f1])?;
        let mut held: [Lines; 2] = [[None; 2]; 2];
        for (((uv, [u, v]), held), s) in uv.iter_mut().zip(on).zip(&mut held).zip([s0, s1]) {
            let near = |axis: ParamAxis, x: f64| {
                let r = rounding(x);
                Some(lines(s, axis, x - r, x + r)?.first().copied())
            };
            let u = if u.is_some() {
                u
            } else {
                near(ParamAxis::U, uv.x)?
            };
            let v = if v.is_some() {
                v
            } else {
                near(ParamAxis::V, uv.y)?
            };
            let to =
                |x: f64, k: Option<f64>| k.filter(|k| (x - k).abs() <= rounding(x)).unwrap_or(x);
            *held = [u, v];
            *uv = Point2::new(to(uv.x, u), to(uv.y, v));
        }
        Some(PlaceAt {
            t,
            uv,
            jets: self.jets(t, p, uv, held, reach)?,
            lines: held.map(|on| on.map(|k| k.is_some())),
        })
    }

    /// The edge's point and first three derivatives at `t`, of its piece on `side` of `from`: its
    /// own there, carried to `t` by Taylor's formula (a cubic's exactly).
    fn own_from(&self, t: f64, from: f64, side: Approach) -> [Vec3; 4] {
        let j = self.own.jet::<3>(from, side);
        let ([d1, d2, d3], p) = (j.d, j.point - Point3::ORIGIN);
        let x = t - from;
        [
            p + (d1 + (d2 + d3 * (x / 3.0)) * (0.5 * x)) * x,
            d1 + (d2 + d3 * (0.5 * x)) * x,
            d2 + d3 * x,
            d3,
        ]
    }

    /// What the rim's point `p`, at `uv` on the faces, reads from before it and from after it
    /// ([`Edge::solved_at`]).
    fn jets(
        &self,
        t: f64,
        p: Vec3,
        uv: [Point2; 2],
        lines: [Lines; 2],
        [first, last]: [f64; 2],
    ) -> Option<[Jet; 2]> {
        let above = [Approach::Above; 2];
        let [(s0, _), (s1, _)] = self.faces;
        let [_, rate, ..] = self.own_from(t, last, Approach::Above);
        // each face on the side of its lines the edge comes from, or goes to
        let read_on = |s: &Surface, uv: Point2, after: bool, on: Lines| {
            let r = Side::at(s, uv, above)?.rate(rate);
            let pick = |on: bool, up: bool| {
                if on && up != after {
                    Approach::Below
                } else {
                    Approach::Above
                }
            };
            let from = [
                pick(on[0].is_some(), r.x >= 0.0),
                pick(on[1].is_some(), r.y >= 0.0),
            ];
            Side::carried(s, uv, on, from)
        };
        let read = |after: bool, from: f64, side: Approach| -> Option<Jet> {
            let [at, d1, d2, d3] = self.own_from(t, from, side);
            let a = read_on(s0, uv[0], after, lines[0])?;
            let b = read_on(s1, uv[1], after, lines[1])?;
            // the station `(X - C) . C' = 0` the point is taken at, differentiated: once
            // `X' . C' = C' . C' - (X - C) . C''`, twice
            // `X'' . C' = 3 C' . C'' - 2 X' . C'' - (X - C) . C'''`
            let w = p - at;
            let v = solved([a.n, b.n, d1], [0.0, 0.0, d1.dot(d1) - w.dot(d2)])?;
            let along = 3.0 * d1.dot(d2) - 2.0 * v.dot(d2) - w.dot(d3);
            let acc = solved([a.n, b.n, d1], [a.bend(v), b.bend(v), along])?;
            Some([p, v, acc])
        };
        Some([
            read(false, first, Approach::Below)?,
            read(true, last, Approach::Above)?,
        ])
    }

    /// `places` with those nearer each other than [`Edge::hair`] made one, so that no span is all
    /// rounding: at the edge's end where one of them is that, else at the first on a line a face
    /// changes at, else at the first; on every line any of them is on. Before it the edge is read
    /// on the piece that ends at the first of them, after it on the one that starts at the last.
    fn apart(&self, places: &[PlaceAt]) -> Result<Vec<PlaceAt>, RimError> {
        let last = places.len().saturating_sub(1);
        let mut out = Vec::with_capacity(places.len());
        let mut i = 0;
        while let Some(a) = places.get(i) {
            let hair = self.hair(a);
            let near = |p: &&PlaceAt| p.t - a.t <= hair;
            let many = places.iter().skip(i).take_while(near).count().max(1);
            let end = i + many - 1;
            let group = places.get(i..=end).unwrap_or_default();
            // an edge no longer than a hair keeps its two ends
            if many == 1 || (i == 0 && end == last) {
                out.extend_from_slice(group);
                i = end + 1;
                continue;
            }
            let on_line = |p: &&PlaceAt| p.lines != [[false; 2]; 2];
            let at = match (i, end) {
                (0, _) => Some(a),
                (_, e) if e == last => group.last(),
                _ => group.iter().find(on_line),
            }
            .unwrap_or(a);
            let mut on = [[None; 2]; 2];
            for p in group {
                for ((on, line), uv) in on.iter_mut().zip(p.lines).zip(p.uv) {
                    for ((x, held), at) in on.iter_mut().zip(line).zip([uv.x, uv.y]) {
                        *x = x.or(held.then_some(at));
                    }
                }
            }
            let reach = [a.t, group.last().map_or(a.t, |p| p.t)];
            out.push(
                self.solved_at(at.t, on, reach)
                    .ok_or(RimError::Unsolved { t: at.t })?,
            );
            i = end + 1;
        }
        Ok(out)
    }

    /// `places` with one more wherever the edge crosses a line of a face ([`lines`]) between two
    /// of them.
    fn crossed(&self, places: Vec<PlaceAt>) -> Result<Vec<PlaceAt>, RimError> {
        let mut out: Vec<PlaceAt> = Vec::with_capacity(places.len());
        for b in places {
            let Some(a) = out.last().copied() else {
                out.push(b);
                continue;
            };
            let mut found: Vec<PlaceAt> = Vec::new();
            for (f, ((s, _), (p, q))) in self.faces.iter().zip(a.uv.iter().zip(&b.uv)).enumerate() {
                for (i, axis) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
                    let (x, y) = (pick2(*p, i), pick2(*q, i));
                    let met =
                        lines(s, axis, x.min(y), x.max(y)).ok_or(RimError::Unsolved { t: a.t })?;
                    for k in met {
                        found.push(self.crossing([a.t, b.t], (f, i), k, x < k)?);
                    }
                }
            }
            found.sort_by(|p, q| p.t.total_cmp(&q.t));
            out.extend(found);
            out.push(b);
        }
        Ok(out)
    }

    /// The place in `[ta, tb]` where coordinate `i` on face `f` is `k`, `rising` through it.
    fn crossing(
        &self,
        [ta, tb]: [f64; 2],
        (f, i): (usize, usize),
        k: f64,
        rising: bool,
    ) -> Result<PlaceAt, RimError> {
        let (mut lo, mut hi) = (ta, tb);
        loop {
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            let p = self.place(mid, None)?;
            let x = p.uv.get(f).map_or(f64::NAN, |uv| pick2(*uv, i));
            if (x < k) == rising {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let mut on = [[None; 2]; 2];
        if let Some(x) = on.get_mut(f).and_then(|l| l.get_mut(i)) {
            *x = Some(k);
        }
        self.place(hi, Some(on))
    }

    /// How far the span written from `a` to `b` is from the faces' own meeting at its
    /// [`STATIONS`], and from the edge's curve there.
    fn measured(&self, a: &PlaceAt, b: &PlaceAt) -> Result<(RimOff, f64), RimError> {
        let above = [Approach::Above; 2];
        let [(s0, _), (s1, _)] = self.faces;
        let ([_, from], [to, _]) = (a.jets, b.jets);
        let mut most = RimOff::NONE;
        let mut moved = 0.0_f64;
        for u in STATIONS {
            let t = a.t + (b.t - a.t) * u;
            let [r, r1, r2] = between(from, to, b.t - a.t, u);
            let mix =
                |p: Point2, q: Point2| Point2::new(p.x + (q.x - p.x) * u, p.y + (q.y - p.y) * u);
            let uv = [mix(a.uv[0], b.uv[0]), mix(a.uv[1], b.uv[1])];
            let read = || {
                let (x, uv) = self.point(r, r1, uv)?;
                let (f, g) = (Side::at(s0, uv[0], above)?, Side::at(s1, uv[1], above)?);
                let v2 = r1.dot(r1);
                let ahead = r1 * v2.sqrt().recip();
                let way = f.n.cross(g.n);
                let way = way * way.length().recip();
                let way = if way.dot(ahead) < 0.0 {
                    way * -1.0
                } else {
                    way
                };
                let bent = solved([f.n, g.n, way], [f.bend(way), g.bend(way), 0.0])?;
                let ours = (r2 - ahead * r2.dot(ahead)) * v2.recip();
                let x = RimOff {
                    off: (x - r).length(),
                    turn: way.cross(ahead).length(),
                    bend: (bent - ours).length(),
                };
                (x.off.is_finite() && x.turn.is_finite() && x.bend.is_finite()).then_some(x)
            };
            most = most.worst(read().ok_or(RimError::Unsolved { t })?);
            let own = self.own.jet::<1>(t, Approach::Above).point - Point3::ORIGIN;
            moved = moved.max((r - own).length());
        }
        Ok((most, moved))
    }
}

/// The quintic with the jets `a` and `b` at the ends of a span of length `h`, its point and first
/// two derivatives at the part `u` of it.
fn between(a: Jet, b: Jet, h: f64, u: f64) -> Jet {
    let ([p, v0, a0], [q, v1, a1]) = (a, b);
    let (v0, v1) = (v0 * h, v1 * h);
    let (a0, a1) = (a0 * (0.5 * h * h), a1 * (0.5 * h * h));
    let d = q - p;
    let c3 = d * 10.0 - v0 * 6.0 - v1 * 4.0 - a0 * 3.0 + a1;
    let c4 = d * -15.0 + v0 * 8.0 + v1 * 7.0 + a0 * 3.0 - a1 * 2.0;
    let c5 = d * 6.0 - v0 * 3.0 - v1 * 3.0 - a0 + a1;
    let at = p + (v0 + (a0 + (c3 + (c4 + c5 * u) * u) * u) * u) * u;
    let one = v0 + (a0 * 2.0 + (c3 * 3.0 + (c4 * 4.0 + c5 * (5.0 * u)) * u) * u) * u;
    let two = a0 * 2.0 + (c3 * 6.0 + (c4 * 12.0 + c5 * (20.0 * u)) * u) * u;
    [at, one * h.recip(), two * (h * h).recip()]
}

/// The quintics through `places`: `C2` where a place reads the same from both sides, else as
/// smooth as what it reads. Between two of them it is [`between`].
///
/// Each control point is the blossom of a piece at five knots running,
/// `P + (sum of x_i) P' / 5 + (sum of x_i x_j) P'' / 20` with `x_i` how far each is past the
/// place's `t`.
fn written(places: &[PlaceAt]) -> Option<Arc<NurbsCurve<3>>> {
    let last = places.len().checked_sub(1)?;
    let mut knots = Vec::with_capacity(4 * places.len());
    let mut points = Vec::with_capacity(3 * places.len());
    for (i, q) in places.iter().enumerate() {
        let [below, above] = q.jets;
        let before = i.checked_sub(1).and_then(|k| places.get(k));
        let before = before.map(|b| b.t - q.t);
        let after = places.get(i + 1).map(|b| b.t - q.t);
        let one = below == above;
        let times = match (i, one) {
            (i, _) if i == 0 || i == last => 6,
            (_, true) => 3,
            (_, false) => 5,
        };
        knots.extend(core::iter::repeat_n(q.t, times));
        let mut put = |[p, d1, d2]: Jet, x: f64, y: f64| {
            let v = p + d1 * ((x + y) / 5.0) + d2 * (x * y / 20.0);
            points.push([v.x, v.y, v.z]);
        };
        match (before, after) {
            (None, Some(h)) => {
                put(above, 0.0, 0.0);
                put(above, 0.0, h);
                put(above, h, h);
            }
            (Some(h), None) => {
                put(below, h, h);
                put(below, 0.0, h);
                put(below, 0.0, 0.0);
            }
            (Some(h), Some(k)) if one => {
                put(above, h, h);
                put(above, h, k);
                put(above, k, k);
            }
            (Some(h), Some(k)) => {
                put(below, h, h);
                put(below, 0.0, h);
                put(above, 0.0, 0.0);
                put(above, 0.0, k);
                put(above, k, k);
            }
            (None, None) => {}
        }
    }
    let knots = KnotVector::new(5, knots).ok()?;
    NurbsCurve::new(knots, points, None).ok().map(Arc::new)
}

#[cfg(test)]
mod tests;
