// Written for solidcorex. Apache-2.0.
//! A blend kept on a far edge between end faces that curve (row `PF9129`: the bites cut into both
//! ends of a slab's side). The region is not cut by them: it is swept past each end into the air
//! beyond, and they cut the blend, as an open arc's end face cuts the region turned whole
//! ([`super::open_arc_clear`]).
//!
//! That takes what the blend of the edge takes and no more, where every line along the edge
//! leaves the part once at either end within the sweep. It does where, over the whole of each
//! face the sweep reaches, the outward normal points out along the edge at its end, so none lets a
//! line back in, and where those of the one end all lie before those of the other.
//!
//! That is proved on the face's own surface, whatever its kind: a net is not read
//! as the plane, cylinder or ball it may be, so the answer is one with nets promoted or not. Where a
//! face runs along the edge at its far end, as a bite tangent to the side beyond does, it may lean past
//! the tangent, and lines beside it come back into the part.
//!
//! **What of that is let by** ([`Past::within`]). Cut the part square to the edge, farther and farther out. Where
//! a face's outward normal is `e` past square to the edge, its line in that section moves out, square to
//! itself, by no more than `tan e` for each unit along the edge; where it is not past square, not at all. So
//! up to the end of the sweep the outline of the part moves out by no more than those, each times the
//! reach along the edge it holds over, added up over all the faces the sweep meets at that end. That
//! sum is to be within the approximation tolerance. Where the outline runs on smoothly it bounds how thick,
//! across the edge, the material is that the blend takes from a second stretch of a line; not how
//! long that stretch is, which may be as long as the face.
//!
//! **At a sharp corner** of the outline the corner itself moves farther than its sides do. With the outward
//! normals of the two sides `phi` apart and sides that move out by `a` and `b`, nothing of the part comes to
//! lie farther than `a + b` from where it was while `phi` is up to a quarter turn, and `(a + b) / sin phi`
//! past that. So a piece that lets lines back counts that many times over where it meets another that
//! stands as near square to the edge ([`Past::sharpest`]); as `phi` nears a half turn there is no bound, and
//! the other routes take the blend. A side that faces out along the edge by more than the first leans past
//! square draws the corner back by more than that one takes it out, and counts for nothing. A plane face met
//! only along edges proved to stand at one place along the sweep makes no such corner ([`stands`]).
//!
//! **All of a face is read** ([`Cover`]): what its uv box takes off at the cut of a closed net or past a net's
//! open end, and what the records of its edges and vertices allow them. The step a closed net may
//! take at its cut is no lean, and is added to the sum where the face reaches the cut.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide, UseGeom, UvSide};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Surface, SurfaceError};

use super::{DIR_TOL, Hull};
use crate::InsertError;
use crate::on_edge::{face_edges, faces_of, span_over};

/// How far past the last face in its way the region is swept, of the section's width: its caps
/// stand clear in the air.
const CLEAR: f64 = 0.125;

/// The most pieces the faces of one end are cut into together to bound how far they lean out past it.
const PIECES: usize = 256;

/// The section region's corners `P`, `F` and `Q` in space at the edge's start, the unit direction
/// of the edge from there, and its length. (A ball's arc from `F` to `Q` bends towards `P`, so
/// the region lies in the triangle.)
pub(super) struct Strip {
    pub(super) corners: [Point3; 3],
    pub(super) du: Vec3,
    pub(super) length: f64,
}

/// A face in the way of the strip: whether its outward normal points along the edge (else
/// against it; of a curved face, in its middle), and its reach along the edge from the edge's start.
struct InWay<'a> {
    out: bool,
    /// Whether it bulges out of the part in its middle, which only chooses the route ([`Strip::run`]).
    bulges: bool,
    at: [f64; 2],
    /// A curved face, whose lean past the end is to be bounded.
    leans: Option<Leaning<'a>>,
}

/// A curved face at an end.
struct Leaning<'a> {
    s: &'a Surface,
    /// Its trim: a piece outside it is none of the face.
    trim: Option<Face<'a>>,
    uv: Extent2d,
    /// The direction out along the edge, in the sense of the surface's own normal.
    way: Vec3,
    /// Whether the surface's own normal points out of the part.
    outward: bool,
    /// What the face may step at the cut of a closed net and past a net's open end ([`Cover::step`]).
    step: f64,
    /// The outward normals of the plane faces beside it, but for those met only along edges that stand at one
    /// place along the sweep ([`stands`]): such an edge is met whole there, and no corner runs along it.
    flats: Vec<Vec3>,
}

/// All of a face, with nothing of it left out.
struct Cover {
    uv: Extent2d,
    /// How far the face, its edges and its vertices may stand off the surface over `uv`.
    off: f64,
    /// The part of `off` that is a step of the face itself: at the cut of a closed net it reaches, and past
    /// a net's open end.
    step: f64,
    /// Whether the uv box and the stored box hold all of it too.
    boxed: bool,
}

impl Cover {
    /// `None` where it is not bounded.
    fn of(face: Face<'_>) -> Option<Self> {
        let (boxed, uv) = (face.uv_box()?, crate::flat::cover(face)?);
        let step = match face.surface() {
            Surface::Nurbs(net) => {
                let (_, past) = face.net_cover_past()?;
                let all = Extent3d::hull(net.points().points().iter().map(|p| (*p).into()))?;
                let across = (all.max() - all.min()).length() * (1.0 + 8.0 * f64::EPSILON);
                Ivl::from(cut_step(net, ParamAxis::U, [uv.x_min(), uv.x_max()])?)
                    + Ivl::from(cut_step(net, ParamAxis::V, [uv.y_min(), uv.y_max()])?)
                    + Ivl::from(past) * Ivl::from(across)
            }
            _ => Ivl::from(0.0),
        };
        let records = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
        Some(Self {
            uv,
            off: (step + Ivl::from(records)).hi,
            step: step.hi,
            boxed: uv == boxed && step.hi == 0.0,
        })
    }

    /// The span along unit `n` from `at` that holds the face.
    fn along(&self, s: &Surface, n: Vec3, at: Point3) -> Option<[f64; 2]> {
        let [lo, hi] = span_over(s, self.uv, n, at)?;
        Some([-round_up(self.off - lo), round_up(hi + self.off)])
    }
}

/// The most `net` steps at its cut along `axis` where `lo..hi` reaches it: nothing where it does not, or
/// where the net does not close; `None` where that has no bound.
fn cut_step(net: &NurbsSurface<3>, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Option<f64> {
    let d = net.knot_vector(axis).domain();
    match net.period(axis) {
        // (far from zero the last knot and the first one's image are a rounding apart)
        Some(p) if !(d.min() < lo && hi < d.max().min(d.min() + p)) => net.cut_gap(axis),
        _ => Some(0.0),
    }
}

/// The rounding of an angle read from a cone's axis, added to its half angle; and that of the edge's
/// unit direction, which is far less.
const ROUNDING: f64 = 1e-14;

/// The rounding of a place along the edge read from the frames' and corners' coordinates, of their size.
const PLACED: f64 = 32.0 * f64::EPSILON;

/// Whether places read from coordinates of up to `size` are known along the edge to half of `tol`.
fn placed(size: f64, tol: f64) -> bool {
    size * PLACED <= 0.5 * tol
}

/// The largest magnitude of the three coordinates.
fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// How far `s` reaches along `du` over `r`, at most: its range there as it is written, rounded outward. Moved
/// into a frame of its own and back, as [`span_along`] reads a place, it could come out as nothing where a
/// coordinate's rounding is wider than the piece.
fn reach_over(s: &Surface, r: Extent2d, du: Vec3) -> Option<f64> {
    let range = s.range_along(du, r)?;
    Some((Ivl::from(range.hi) - Ivl::from(range.lo)).hi)
}

/// Whether the image `c` over `t` on `s` is proved to stand at one place along `du`, exactly. A corner on an
/// edge that travels along the sweep at all may run its whole length across it meanwhile, however short the
/// travel, and no width of a range tells the one from the other: neither the zone nor the rounding of a
/// coordinate. So no range is read, but what the surface is written with: along the image it moves by nothing
/// that has a part along `du`. What is not seen so is a corner, a sweep that leans by a rounding included.
///
/// That is the surface along its own trim, not the edge's curve, which the surface may stand off by the zone.
fn stands(s: &Surface, c: &Curve2, t: Extent1d, du: Vec3) -> bool {
    if !(t.min() < t.max()) {
        return false;
    }
    let at = c.enclose_held_over(t.min(), t.max());
    // the one value of each parameter the image keeps to
    let [u, v] = [at.x, at.y].map(|x| (x.lo == x.hi).then_some(x.lo));
    let round = |f: &Frame| v.is_some() && square(du, f.x().as_vec()) && square(du, f.y().as_vec());
    match s {
        Surface::Cylinder(c) => {
            round(c.frame()) || (u.is_some() && square(du, c.frame().z().as_vec()))
        }
        Surface::Cone(c) => round(c.frame()),
        Surface::Sphere(c) => round(c.frame()),
        Surface::Torus(c) => round(c.frame()),
        Surface::Nurbs(net) => net_stands(net, [u, v], du),
        Surface::Procedural(p) => match (p.definition(), p.exact_net()) {
            (_, Some(net)) => net_stands(net, [u, v], du),
            (Definition::Extrusion(e), None) => u.is_some() && square(du, e.along()),
            _ => false,
        },
        _ => false,
    }
}

/// Whether `a` and `b` are square with nothing to round: in each coordinate one of them is zero.
fn square(a: Vec3, b: Vec3) -> bool {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
        .iter()
        .all(|(a, b)| *a == 0.0 || *b == 0.0)
}

/// [`stands`] on a net, along a line of it at the one value `at` gives of a parameter: in each row of poles
/// that has a part in the line every pole lies at one place along `du`, by its own numbers, and has the one
/// weight, so that the row's sum is that place at any parameter along it. At a clamped end of the net that is
/// the end row; else every row is asked.
fn net_stands(net: &NurbsSurface<3>, at: [Option<f64>; 2], du: Vec3) -> bool {
    // (the numbers a rational net is read from are its weighted poles)
    let poles = net.weighted_points().unwrap_or_else(|| net.points());
    let alike = |[i, j]: [usize; 2], [k, l]: [usize; 2]| {
        let (Some(p), Some(q)) = (poles.get(i, j), poles.get(k, l)) else {
            return false;
        };
        let held = (p.iter().zip(q)).zip([du.x, du.y, du.z]);
        held.into_iter().all(|((p, q), d)| d == 0.0 || p == q)
            && net
                .weights()
                .is_none_or(|w| w.get(i, j).is_some() && w.get(i, j) == w.get(k, l))
    };
    let count = |axis: ParamAxis| net.knots(axis).len().saturating_sub(net.degree(axis) + 1);
    let (rows, columns) = (count(ParamAxis::U), count(ParamAxis::V));
    // the rows across `axis` that have a part in the line at `t`
    let asked = |axis: ParamAxis, t: f64, rows: usize| {
        let (knots, p) = (net.knots(axis), net.degree(axis));
        let clamped = |k: Option<&[f64]>| k.is_some_and(|k| k.iter().all(|k| *k == t));
        if net.period(axis).is_some() {
            0..rows
        } else if clamped(knots.get(..=p)) {
            0..1
        } else if clamped(knots.get(rows..)) {
            rows.saturating_sub(1)..rows
        } else {
            0..rows
        }
    };
    let [u, v] = at;
    u.is_some_and(|u| {
        asked(ParamAxis::U, u, rows).all(|i| (0..columns).all(|j| alike([i, 0], [i, j])))
    }) || v.is_some_and(|v| {
        asked(ParamAxis::V, v, columns).all(|j| (0..rows).all(|i| alike([0, j], [i, j])))
    })
}

/// The curved faces the sweep meets at one end of an edge along `du`.
struct Past<'a> {
    du: Vec3,
    faces: Vec<Leaning<'a>>,
}

impl Past<'_> {
    /// The piece `r` of the face `of`, with how far, square to itself and to the edge, its outline moves
    /// out over it (module docs), at most.
    fn piece(
        &self,
        of: usize,
        r: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Piece, InsertError> {
        let piece = |past: f64, moved: f64| Piece { of, r, past, moved };
        let Some(face) = self.faces.get(of) else {
            return Ok(piece(f64::INFINITY, f64::INFINITY));
        };
        let (s, way) = (face.s, face.way);
        if face
            .trim
            .is_some_and(|f| f.side_of_cell(r) == Some(UvSide::Outside))
        {
            return Ok(piece(f64::NEG_INFINITY, 0.0));
        }
        let up = if matches!(s, Surface::Nurbs(_)) {
            budget.charge(1)?;
            s.normal_cone_over(r)
                .map(|(a, half)| fmath::atan2(a.cross(way).length(), a.dot(way)) + half)
        } else {
            match s.normal_angle_over(r, way, &mut |_| false, budget, stop) {
                Ok(angles) => angles.map(|[_, up]| up),
                Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => None,
            }
        };
        let past = up.map_or(f64::INFINITY, |up| up + ROUNDING - FRAC_PI_2);
        if past <= 0.0 {
            return Ok(piece(past, 0.0));
        }
        // (a quarter turn past it and more has no bound)
        let (true, Some(reach)) = (past < 1.0, reach_over(s, r, self.du)) else {
            return Ok(piece(past, f64::INFINITY));
        };
        let (sin, cos) = Ivl::from(past).sin_cos();
        Ok(piece(past, (Ivl::from(reach) * (sin / cos)).hi))
    }

    /// Whether pieces of these two may meet at a corner: of one net where they touch (its other copies'
    /// too), and of two faces that share an edge. One face of any other kind has no crease.
    fn meet(&self, a: &Piece, b: &Piece) -> bool {
        let (Some(f), Some(g)) = (self.faces.get(a.of), self.faces.get(b.of)) else {
            return true;
        };
        if a.of != b.of {
            return match (f.trim, g.trim) {
                (Some(f), Some(g)) => f
                    .uses()
                    .any(|x| g.uses().any(|y| x.edge().id() == y.edge().id())),
                _ => true,
            };
        }
        let Surface::Nurbs(net) = f.s else {
            return false;
        };
        let near = |axis: ParamAxis, a: [f64; 2], b: [f64; 2]| {
            let slack = net.period(axis).map_or(0.0, |p| 1e-9 * p);
            let shifts = net.period(axis).map_or([0.0; 3], |p| [-p, 0.0, p]);
            (shifts.iter()).any(|k| a[0] <= b[1] + k + slack && b[0] + k <= a[1] + slack)
        };
        let (r, q) = (a.r, b.r);
        near(ParamAxis::U, [r.x_min(), r.x_max()], [q.x_min(), q.x_max()])
            && near(ParamAxis::V, [r.y_min(), r.y_max()], [q.y_min(), q.y_max()])
    }

    /// The outward normals over `p`: an axis, and the angle about it that holds them.
    fn normals(&self, p: &Piece) -> Option<(Vec3, f64)> {
        let face = self.faces.get(p.of)?;
        let (axis, half) = face.s.normal_cone_over(p.r)?;
        Some((if face.outward { axis } else { -axis }, half))
    }

    /// How many times what piece `i` moves out by a corner it is at may move, at most (module docs), and
    /// of it and the other piece there the one whose normals are the less known. `None` for no piece.
    fn sharpest(&self, pieces: &[Piece], i: usize) -> Option<(f64, usize)> {
        let p = pieces.get(i)?;
        let own = self.normals(p);
        let (mut most, mut wide) = (1.0, i);
        for (j, q) in pieces.iter().enumerate() {
            if j == i || !(q.past + p.past > 0.0) || !self.meet(p, q) {
                continue;
            }
            let other = self.normals(q);
            let tilt = p.past + p.past.max(q.past);
            let times = match (own, other) {
                (Some((a, x)), Some((b, y))) => corner(a, b, x + y + tilt),
                _ => f64::INFINITY,
            };
            if times > most {
                let half = |n: Option<(Vec3, f64)>| n.map_or(f64::INFINITY, |n| n.1);
                (most, wide) = (times, if half(other) > half(own) { j } else { i });
            }
        }
        let face = self.faces.get(p.of)?;
        let out = if face.outward { face.way } else { -face.way };
        for n in &face.flats {
            let past = fmath::atan2(n.cross(out).length(), n.dot(out)) + ROUNDING - FRAC_PI_2;
            if past + p.past > 0.0 {
                let times = own.map_or(f64::INFINITY, |(a, x)| {
                    corner(a, *n, x + p.past + p.past.max(past))
                });
                if times > most {
                    (most, wide) = (times, i);
                }
            }
        }
        Some((most, wide))
    }

    /// Whether the outline is proved to move out by no more than `held` over all the faces together. The
    /// piece with the most is cut until it is, up to [`PIECES`] pieces in all; then the one that leaves a
    /// corner's travel least known ([`Past::sharpest`]).
    // perf: PF9129: where a piece lets lines back only, each such piece against every other, a round of cuts
    fn within(&self, held: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        let mut grids = Vec::new();
        let mut count = 0_usize;
        for face in &self.faces {
            let (lo, hi) = (face.uv.min(), face.uv.max());
            let cut = |axis: ParamAxis, lo: f64, hi: f64| {
                let mut at = face.s.piece_breaks(axis, lo, hi)?;
                at.insert(0, lo);
                at.push(hi);
                Some(at)
            };
            let (Some(us), Some(vs)) =
                (cut(ParamAxis::U, lo.x, hi.x), cut(ParamAxis::V, lo.y, hi.y))
            else {
                return Ok(false);
            };
            count = count.saturating_add((us.len() - 1).saturating_mul(vs.len() - 1));
            grids.push((us, vs));
        }
        if count > PIECES {
            return Ok(false);
        }
        let mut pieces: Vec<Piece> = Vec::with_capacity(count);
        for (of, (us, vs)) in grids.into_iter().enumerate() {
            for (a, b) in us.iter().zip(us.iter().skip(1)) {
                for (c, d) in vs.iter().zip(vs.iter().skip(1)) {
                    let Some(r) = Extent2d::from_bounds(*a, *c, *b, *d) else {
                        return Ok(false);
                    };
                    pieces.push(self.piece(of, r, budget, stop)?);
                }
            }
        }
        let plus = |a: f64, b: f64| round_up(a + b);
        // what no cut of a piece takes away
        let steps = (self.faces.iter()).fold(0.0, |sum, f| plus(sum, f.step));
        loop {
            stop.check().map_err(|_| InsertError::Stopped)?;
            let by = |a: &(usize, f64), b: &(usize, f64)| a.1.total_cmp(&b.1);
            let sides = pieces.iter().fold(steps, |sum, p| plus(sum, p.moved));
            let next = if sides <= held {
                let (mut sum, mut worst) = (steps, (f64::NEG_INFINITY, 0));
                for (i, p) in pieces.iter().enumerate().filter(|(_, p)| p.moved > 0.0) {
                    let Some((times, wide)) = self.sharpest(&pieces, i) else {
                        return Ok(false);
                    };
                    let travel = round_up(p.moved * times);
                    sum = plus(sum, travel);
                    if travel > worst.0 {
                        worst = (travel, wide);
                    }
                }
                if sum <= held {
                    return Ok(true);
                }
                Some(worst.1)
            } else {
                let most = pieces.iter().map(|p| p.moved).enumerate().max_by(by);
                most.map(|(i, _)| i)
            };
            let (Some(next), true) = (next, pieces.len() < PIECES) else {
                return Ok(false);
            };
            if next >= pieces.len() {
                return Ok(false);
            }
            let Piece { of, r, .. } = pieces.swap_remove(next);
            // cut across the axis that leaves the less: along a ruling a cut gains nothing
            let mut best: Option<[Piece; 2]> = None;
            for [a, b] in halved(r).into_iter().flatten() {
                let now = [
                    self.piece(of, a, budget, stop)?,
                    self.piece(of, b, budget, stop)?,
                ];
                let spread = |p: &Piece| self.normals(p).map_or(f64::INFINITY, |n| n.1);
                let sum = |[a, b]: &[Piece; 2]| {
                    let least = a.moved.min(b.moved);
                    (plus(a.moved, b.moved), least, spread(a) + spread(b))
                };
                if best.as_ref().is_none_or(|b| sum(&now) < sum(b)) {
                    best = Some(now);
                }
            }
            let Some(best) = best else {
                return Ok(false);
            };
            pieces.extend(best);
        }
    }
}

/// How many times what two sides of a corner move out by the corner may move, their outward normals about `a`
/// and `b` and apart by up to `more` than those.
fn corner(a: Vec3, b: Vec3, more: f64) -> f64 {
    let apart = fmath::atan2(a.cross(b).length(), a.dot(b)) + more + ROUNDING;
    if apart <= FRAC_PI_2 {
        1.0
    } else if apart < PI {
        round_up(1.0 / Ivl::from(apart).sin_cos().0.lo.max(0.0))
    } else {
        f64::INFINITY
    }
}

/// A piece of a face at an end.
struct Piece {
    /// Its face's place in [`Past::faces`].
    of: usize,
    r: Extent2d,
    /// How far its outward normals lean past square to the edge at most, below zero where they do not.
    past: f64,
    /// How far its outline moves out over it, at most.
    moved: f64,
}

/// `r` cut in two across each of its axes, where it is wide enough to be.
fn halved(r: Extent2d) -> [Option<[Extent2d; 2]>; 2] {
    let (lo, hi) = (r.min(), r.max());
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let two = |a: Option<Extent2d>, b: Option<Extent2d>| Some([a?, b?]);
    [
        (lo.x < mid.x && mid.x < hi.x)
            .then(|| {
                two(
                    Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y),
                    Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y),
                )
            })
            .flatten(),
        (lo.y < mid.y && mid.y < hi.y)
            .then(|| {
                two(
                    Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y),
                    Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y),
                )
            })
            .flatten(),
    ]
}

/// Whether the end face `h` of the edge `e` faces out along it at the ends it stands at.
fn turns_to(body: &Brep, e: EdgeId, h: FaceId) -> Option<bool> {
    let mut met = false;
    for v in body.edge(e)?.ends() {
        if !super::faces_at(body, v).contains(&h) {
            continue;
        }
        met = true;
        let away = super::outward_at(body, h, (v, body.vertex(v)?.point()))?;
        let back = crate::runout::leaving(body, e, v)?;
        if !(away.dot(back) < -crate::crease::SMOOTH) {
            return Some(false);
        }
    }
    Some(met)
}

impl Strip {
    /// Whether `h` is not proved farther than `off` from the strip over `run`, along the edge or across
    /// it (below zero: how deep it may stand in it).
    fn reaches(&self, h: Face<'_>, run: [f64; 2], off: f64) -> bool {
        // (a face whose range is not known is kept: it is then not read to stand anywhere, and the route
        // declines at it)
        let Some(cover) = Cover::of(h) else {
            return true;
        };
        let boxed =
            (h.bounding_box().filter(|_| cover.boxed)).map(|b| Hull::of_box(b.min(), b.max()));
        if boxed.is_some_and(|b| Hull::prism(&self.corners, self.du, &[run; 3]).apart(&b) >= off) {
            return false;
        }
        let [p, f, q] = self.corners;
        let apart = |n: Vec3, own: [f64; 2]| {
            cover
                .along(h.surface(), n, p)
                .is_some_and(|[lo, hi]| lo >= own[1] + off || hi <= own[0] - off)
        };
        let across = |d: Vec3| {
            self.du.cross(d).normalized().is_some_and(|n| {
                let n: Vec3 = *n;
                let at = [0.0, (f - p).dot(n), (q - p).dot(n)];
                let own = [
                    at.into_iter().fold(f64::INFINITY, f64::min),
                    at.into_iter().fold(f64::NEG_INFINITY, f64::max),
                ];
                apart(n, own)
            })
        };
        !(apart(self.du, run) || across(f - p) || across(q - p) || across(q - f))
    }

    /// How `h` stands in the strip's way; `None` where it is not read to face one way along the edge: a
    /// plane by its normal, a curved face by the one in its middle, whose sense over the whole face is still
    /// to be proved ([`Past::within`]).
    fn in_way<'a>(&self, body: &'a Brep, h: FaceId, tol: f64) -> Option<InWay<'a>> {
        let face = body.face(h)?;
        let s = face.surface();
        if matches!(s, Surface::Plane(_)) {
            let x = face_edges(body, h).first().and_then(|x| body.edge(*x))?;
            let on = x.start().point();
            let n = super::outward_at(body, h, (x.start().id(), on))?;
            let slope = n.dot(self.du);
            if !(slope.abs() > DIR_TOL) {
                return None;
            }
            let at = self.corners.map(|c| (on - c).dot(n) / slope);
            return Some(InWay {
                out: slope > 0.0,
                bulges: false,
                at: [
                    at.into_iter().fold(f64::INFINITY, f64::min),
                    at.into_iter().fold(f64::NEG_INFINITY, f64::max),
                ],
                leans: None,
            });
        }
        let centre = match s {
            Surface::Cylinder(c) => Some(c.frame().origin()),
            Surface::Cone(c) => Some(c.frame().origin()),
            Surface::Sphere(c) => Some(c.frame().origin()),
            Surface::Torus(c) => Some(c.frame().origin()),
            _ => None,
        };
        if centre.is_some_and(|o| !placed(largest(o), tol)) {
            return None;
        }
        // (the lesser of two bounds: a uv box over a seam holds more than the face)
        let cover = Cover::of(face)?;
        let [mut lo, mut hi] = cover.along(s, self.du, self.corners[0])?;
        if let Some(b) = face.bounding_box().filter(|_| cover.boxed) {
            let [a, b] = b.span_along(self.corners[0], self.du);
            (lo, hi) = (lo.max(a), hi.min(b));
        }
        let (front, back) = (
            face.shell(FaceSide::Front).region().is_solid(),
            face.shell(FaceSide::Back).region().is_solid(),
        );
        if front == back {
            return None;
        }
        // (the enclosure is as tight as the face, and lies within the uv box)
        let tight = face.uv_enclosure().filter(|_| cover.boxed);
        let uv = tight.unwrap_or(cover.uv);
        let mid = Point2::new(
            0.5 * (uv.min().x + uv.max().x),
            0.5 * (uv.min().y + uv.max().y),
        );
        let side = [Approach::Above; 2];
        let n = s.normal(mid, side)?;
        let bend = s.principal_curvatures(mid, side)?;
        // the outward normal's sense about the surface's, and the way read in the middle
        let sense = if front { -1.0 } else { 1.0 };
        let out = sense * n.as_vec().dot(self.du) > 0.0;
        let way = if out { self.du } else { -self.du } * sense;
        // bent away from its outward normal by more than the zone over the strip's width
        let width = (self.corners[1] - self.corners[0]).length();
        let bulges = bend.iter().any(|k| sense * k * width * width < -8.0 * tol);
        Some(InWay {
            out,
            bulges,
            at: [lo, hi],
            leans: Some(Leaning {
                s,
                trim: Some(face),
                uv,
                way,
                outward: !front,
                step: cover.step,
                flats: self.flats(body, face)?,
            }),
        })
    }

    /// [`Leaning::flats`] of `h`; `None` where a normal is not read.
    fn flats(&self, body: &Brep, h: Face<'_>) -> Option<Vec<Vec3>> {
        let mut out = Vec::new();
        for u in h.uses() {
            let e = u.edge();
            if let UseGeom::Pcurve { curve, interval } = u.geom()
                && stands(h.surface(), curve, *interval, self.du)
            {
                continue;
            }
            for g in faces_of(body, e.id()) {
                let plane = |g: Face<'_>| matches!(g.surface(), Surface::Plane(_));
                if g != h.id() && body.face(g).is_some_and(plane) {
                    let v = e.start();
                    out.push(super::outward_at(body, g, (v.id(), v.point()))?);
                }
            }
        }
        Some(out)
    }

    /// The run along the edge, from its start, that the region is swept over (module docs): past
    /// the `ends`, its end faces, and every other face in its way, into clear air. `None` where
    /// that is not read. `sides` are the blend's two faces and the one across the far edge: they
    /// bound the strip and stand in no line's way.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: PF9129: on a blend that keeps its far edge between curved ends only: the reach of each
    // face of the part, twice or more; up to 256 pieces of the faces in the way at each end
    pub(super) fn run(
        &self,
        body: &Brep,
        (e, far): (EdgeId, EdgeId),
        ends: &[FaceId],
        sides: [FaceId; 3],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, InsertError> {
        let [p, f, q] = self.corners;
        // so far from the origin that a place along the edge is lost in its rounding nothing is told
        let far_out = (body.faces().filter_map(Face::bounding_box))
            .flat_map(|b| [largest(b.min()), largest(b.max())])
            .chain(self.corners.map(largest))
            .fold(0.0, f64::max);
        if !placed(far_out, tol) {
            return Ok(None);
        }
        // the curved faces at the end the edge starts from, and at the other
        let [mut before, mut after] = [(); 2].map(|()| Past {
            du: self.du,
            faces: Vec::new(),
        });
        let clear = CLEAR * (f - p).length().max((q - p).length()).max((q - f).length());
        let mut met: Vec<FaceId> = Vec::new();
        let mut now: Vec<FaceId> = ends.to_vec();
        now.sort_unstable();
        now.dedup();
        // the last face of the one end, and the first of the other: the edge's stretch between
        // them, where the section is the part's own
        let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
        let mut run = [0.0, self.length];
        while !now.is_empty() {
            for h in now.drain(..) {
                budget.charge(1)?;
                let Some(way) = self.in_way(body, h, tol) else {
                    return Ok(None);
                };
                // (whether an end bulges is read in its middle, which proves neither way: it is asked only
                // to leave an end to the other routes, never to take one)
                // a bulging end carried on past its corner runs through the part, and where one turns
                // out past the edge's end the part goes on there: where the blend stops at those is
                // the other routes' to say ([`crate::runout`], row PF9226)
                if ends.contains(&h) && (way.bulges || !turns_to(body, e, h).is_some_and(|to| to)) {
                    return Ok(None);
                }
                let [lo, hi] = way.at;
                if way.out {
                    to = to.min(lo);
                    run[1] = f64::max(run[1], hi);
                    after.faces.extend(way.leans);
                } else {
                    from = from.max(hi);
                    run[0] = f64::min(run[0], lo);
                    before.faces.extend(way.leans);
                }
                met.push(h);
            }
            if !(from + tol < to) {
                return Ok(None);
            }
            let swept = [run[0] - clear, run[1] + clear];
            budget.charge(body.faces().len() as u64 / 16)?;
            now.extend(
                body.faces()
                    .filter(|h| !sides.contains(&h.id()) && !met.contains(&h.id()))
                    .filter(|h| self.reaches(*h, swept, -tol))
                    .map(Face::id),
            );
        }
        let run = [run[0] - clear, run[1] + clear];
        // the blend's two faces are bounded in the strip by the faces met and no other: a wall that
        // stands up from one there would lose its foot
        let [kept, off, _] = sides;
        for x in [kept, off].into_iter().flat_map(|f| face_edges(body, f)) {
            if x == e || x == far {
                continue;
            }
            for h in faces_of(body, x) {
                if !sides.contains(&h)
                    && !met.contains(&h)
                    && body.face(h).is_none_or(|h| self.reaches(h, run, tol))
                {
                    return Ok(None);
                }
            }
        }
        // last, being the dearest: all the faces of an end together, those found on the way too
        let held = body.resolution().approx().mm();
        for end in [before, after] {
            if !end.within(held, budget, stop)? {
                return Ok(None);
            }
        }
        Ok(Some(run))
    }
}

#[cfg(test)]
mod tests;
