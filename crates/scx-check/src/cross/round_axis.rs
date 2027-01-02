// Written for solidcorex. Apache-2.0.
//! Two nets that meet smoothly on a circle and keep to either side of the cylinder through it (row
//! `PF12382`; the `cross` module doc, "Either side of a cylinder").
//!
//! A round at the rim of a hole down the axis of a turned body, and the same round inside its shell,
//! touches the body's side all along a circle about the axis. Near it the two surfaces stand closer
//! than any search tells apart, so the search halved its way along the whole circle: nine tenths of the
//! shell of an egg, and as much again in its check. Yet the round lies inside the cylinder through
//! the circle and the side outside it.
//!
//! **The proof.** Let `l` be a line, `g(p)` the square of `p`'s distance from it and `h(p)` its height
//! along it. Any line will do: it is read off the shared edge, and nothing rests on how well. Let `N` be one
//! net over its face's box and `W` the other.
//! - *The two sides.* `g <= t` on `N` and `g >= b` on `W`. A common point has `b <= g <= t`.
//! - *Where.* The pieces of `N` with a point of `g >= b` lie between two heights, `H`. So a common point
//!   has its height in `H`, and lies on a piece of `W` with a point of `g <= t` and a height in `H`.
//! - *The way out.* On every such piece of `W`, those within the allowance of `H` with them, `g` falls along
//!   one and the same direction of one parameter, by at least `c` for each unit of length. From a common point go
//!   that way. `g` stays under `t`, and the height within the length gone of `H`, so the way stays on such pieces for
//!   as long as it is no longer than the allowance. `g` can fall by `t - b` at most, so the way ends within
//!   `(t - b) / c`, and it ends only where the face does: at a point `q` of a use's trim.
//! - *At the circle.* A use that is no shared edge is held at one value of the other parameter, along
//!   which the way runs and ends where the next use begins, or its trim keeps clear of those pieces.
//!   So `q` is on a shared edge's trim, or between its end and the next trim's start, where the two do not
//!   meet to the bit. That edge is within the trim's distance of `q`, and the size of the surface's box over such
//!   a joint on top.
//! - *The trim's distance* is the certified search's upper bound over the whole edge
//!   ([`lift_until`]): from the forms of the net along the trim, or from a subdivision of the edge whose every piece
//!   is enclosed, rounded outward. It is never the largest of some samples, and never a record. The edge's recorded
//!   accuracy is not added: what is proved is the distance from the edge's curve itself.
//! - *On the other net.* The way out may as well be on `N`, along which `g` climbs, by the same argument with the two
//!   exchanged: a net whose pieces are long, or whose trim lies off the edge, does not show it where the other does.
//!
//! So every common point lies within `(t - b) / c` and the trim's distance of the shared edge itself. Where that
//! is within the allowance, the faces don't cross. Faces that come back to the cylinder at another height have
//! pieces there in `H`, where `g` turns or falls the other way, or a boundary in `H`: not proved.
//!
//! **What is read.** Each net's Bézier pieces over the face's box, as intervals: `g` as the quotient of
//! two Bernstein forms ([`Patch::radial_sq_range`]). On a circle about the line both are one form but for a factor, so a turned net is
//! read to its rounding however few its pieces. A net that stands for its face within a bound counts that
//! bound. Each net is read once for a line and kept for the face's other pairs.
//!
//! What is not proved is not told, and the pair is asked as before.

use std::collections::BTreeMap;
use std::rc::Rc;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, PaidRegion, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{Hb, Patch, patch_on, spans_within};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::Halt;
use crate::gaps::lift_until;

/// The most pieces of a net read, and the most spans each way: a choice of method. An egg's fitted rounds have
/// 2,772 to some 17,000.
const PIECES: usize = 1 << 16;
/// The fewest parts a net is read in each way: one of fewer spans has them cut. On a side of a single span the pieces
/// beside the circle would reach to its far rim, and no way out be told from one that ends there.
const PARTS: usize = 16;
/// The highest degree read: the products of the forms grow with its square.
const DEGREE: usize = 7;
/// The products of two coefficients made for a unit of work.
const PRODUCTS: usize = 256;
/// The pieces or uses looked at for a unit of work.
const READS: usize = 64;
/// The least sine of the angle the surfaces leave the cylinder at, on their circle, that is asked further. Along a surface
/// that runs on beside the cylinder `g` has no rate to speak of.
const LEAVES: f64 = 1e-3;
/// Where along a shared edge its circle is read and looked at.
const ROUND: [f64; 7] = [0.0, 0.3, 0.6, 0.15, 0.45, 0.75, 0.9];

/// A line with two directions square to it.
#[derive(Clone, Copy, Debug)]
struct Line {
    at: Point3,
    along: UnitVec3,
    across: [Vec3; 2],
}

/// A net's piece: its spans, its box, and what `g` and `h` run over on it.
#[derive(Debug)]
struct Piece {
    spans: (usize, usize),
    over: [Point2; 2],
    g: Ivl,
    h: Ivl,
}

/// The lines and the nets read about them, for all the pairs of a body.
#[derive(Default)]
pub(super) struct Kept {
    lines: Vec<Line>,
    nets: BTreeMap<(FaceId, usize), Option<Rc<Vec<Piece>>>>,
}

fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(units).map_err(|_| Halt::Exhausted)
}

/// [`pay`]s for the item `k` of a walk, a unit for every [`READS`] of them.
fn step(k: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    if k.is_multiple_of(READS) {
        pay(1, budget, stop)?;
    }
    Ok(())
}

/// Whether every common point of `faces`, asked as the nets `nets` within their bounds, is proved within `allowed`
/// of one of the edges `shared` (module docs).
///
/// perf: PF12382: a pair of nets with a smooth joint that is no circle, or that runs on beside the cylinder there as a
/// bore's wall does, pays for eight points. Any other pays once a face for the products of its pieces, and a look at the
/// pieces a pair, whether or not it is proved.
///
/// # Errors
///
/// [`Halt::Exhausted`] where `budget` ran out and [`Halt::Cancelled`] where `stop` was set.
pub(super) fn either_side(
    body: &Brep,
    faces: [Face<'_>; 2],
    nets: [(&NurbsSurface<3>, f64); 2],
    shared: &[EdgeId],
    (allowed, zone): (f64, f64),
    kept: &mut Kept,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    pay(1 + (shared.len() / READS) as u64, budget, stop)?;
    let mut shared = shared.to_vec();
    shared.sort_unstable();
    let shared = &shared[..];
    for &e in shared {
        pay(1, budget, stop)?;
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let Some((line, radius)) = circle(edge.shape(), allowed) else {
            continue;
        };
        if !leaves(edge, faces[0], &line) {
            continue;
        }
        // a guess at which is inside: what it says is proved below
        let [a, b] = faces;
        let middle = |f: Face<'_>| Some(line.g(f.surface().point(f.uv_box()?.mid())));
        let (Some(ga), Some(gb)) = (middle(a), middle(b)) else {
            return Ok(false);
        };
        let square = radius * radius;
        let inside = if ga < square && square < gb {
            true
        } else if gb < square && square < ga {
            false
        } else {
            continue;
        };
        let line = kept.line(line, zone, budget, stop)?;
        let [(net_a, pad_a), (net_b, pad_b)] = nets;
        let side = |face, net, pad, climbs| Side {
            face,
            net,
            pad,
            climbs,
        };
        let (one, two) = (
            side(a, net_a, pad_a, inside),
            side(b, net_b, pad_b, !inside),
        );
        // the way out may be proved on either face: one whose pieces are long, or whose trim is loose, does not show it
        for (on, other) in [(one, two), (two, one)] {
            if apart(on, other, line, shared, (allowed, zone), kept, budget, stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The axis and the radius of the circle an edge runs on, as near as a few points tell.
fn circle(edge: &EdgeShape, allowed: f64) -> Option<(Line, f64)> {
    let EdgeShape::Curve { curve, interval } = edge else {
        return None;
    };
    let [p, q, r, rest @ ..] = ROUND.map(|f| curve.point(interval.min() + interval.length() * f));
    let (u, v) = (q - p, r - p);
    let n = u.cross(v);
    let nn = n.dot(n);
    let along = n.normalized()?;
    let to = (v.cross(n) * u.dot(u) + n.cross(u) * v.dot(v)) / (2.0 * nn);
    let radius = to.length();
    let line = Line::new(p + to, along)?;
    let on = |x: Point3| (line.g(x).sqrt() - radius).abs() <= allowed && line.h(x).abs() <= allowed;
    (radius.is_finite() && rest.into_iter().all(on)).then_some((line, radius))
}

/// Whether `face` leaves the cylinder about `line` through `edge` halfway along it: a look that spares a reading of both
/// nets, and no part of the proof.
fn leaves(edge: Edge<'_>, face: Face<'_>, line: &Line) -> bool {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let t = interval.min() + 0.5 * interval.length();
    let trim = edge.uses().find(|u| u.face().id() == face.id());
    let at = trim.and_then(|u| match u.geom() {
        UseGeom::Pcurve { curve, .. } => Some(curve.point(t)),
        UseGeom::Point(_) => None,
    });
    let normal = at.and_then(|at| face.surface().normal(at, [Approach::Above; 2]));
    let (Some(normal), Some(run)) = (normal, curve.tangent_dir(t, Approach::Above)) else {
        return false;
    };
    let out = curve.point(t) - line.at;
    let out = out - line.along * line.along.dot(out);
    let aside = normal.as_vec().cross(run.as_vec()).dot(out);
    aside.abs() >= LEAVES * out.length()
}

impl Line {
    fn new(at: Point3, along: UnitVec3) -> Option<Self> {
        let z = along.as_vec();
        let least = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
            Vec3::X
        } else if z.y.abs() <= z.z.abs() {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let x = z.cross(least).normalized()?.as_vec();
        let across = [x, z.cross(x)];
        Some(Self { at, along, across })
    }

    fn g(&self, p: Point3) -> f64 {
        let [x, y] = self.across.map(|d| (p - self.at).dot(d));
        x * x + y * y
    }

    fn h(&self, p: Point3) -> f64 {
        (p - self.at).dot(self.along.as_vec())
    }

    /// What `h` runs over on `patch`: between the least and the greatest of its control points.
    fn heights(&self, patch: &Patch) -> Option<Ivl> {
        let mut all: Option<Ivl> = None;
        for c in &patch.net {
            let c = enclosed(c);
            let w = c[3];
            if w.lo.is_nan() || w.lo <= 0.0 {
                return None;
            }
            let h = self.weighted(&c, self.along.as_vec()) / w;
            all = Some(all.map_or(h, |a| a.hull(h)));
        }
        all.filter(|a| a.is_finite())
    }

    /// How far a control point lies from the line along `d`, times its weight.
    fn weighted(&self, &[x, y, z, w]: &[Ivl; 4], d: Vec3) -> Ivl {
        let [ox, oy, oz] = [self.at.x, self.at.y, self.at.z].map(Ivl::from);
        let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
        (x - w * ox) * dx + (y - w * oy) * dy + (z - w * oz) * dz
    }

    /// Whether `o` is the same line but for rounding, so that one reading serves both.
    fn is(&self, o: &Self, zone: f64) -> bool {
        let z = self.along.as_vec();
        z.cross(o.along.as_vec()).length() <= 1e-9 && self.g(o.at).sqrt() <= 1e-3 * zone
    }
}

impl Kept {
    /// The place of `line` among those read about.
    fn line(
        &mut self,
        line: Line,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<usize, Halt> {
        for (k, l) in self.lines.iter().enumerate() {
            step(k, budget, stop)?;
            if l.is(&line, zone) {
                return Ok(k);
            }
        }
        self.lines.push(line);
        Ok(self.lines.len() - 1)
    }

    /// The pieces of `net`, which the face `f` is asked as, about the line `k`.
    fn pieces(
        &mut self,
        f: Face<'_>,
        net: &NurbsSurface<3>,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Rc<Vec<Piece>>>, Halt> {
        if let Some(read) = self.nets.get(&(f.id(), k)) {
            return Ok(read.clone());
        }
        let read = match (self.lines.get(k), f.uv_box()) {
            (Some(line), Some(uv)) => pieces(net, uv, line, budget, stop)?.map(Rc::new),
            _ => None,
        };
        self.nets.insert((f.id(), k), read.clone());
        Ok(read)
    }
}

/// The spans of `net` along `axis` over `on`, cut into at least [`PARTS`]: all of them where it closes that way and the box runs past
/// its knots. `None` past an end that does not close, and for too many.
fn spans(net: &NurbsSurface<3>, axis: ParamAxis, on: Extent1d) -> Option<Vec<(usize, f64, f64)>> {
    let (first, last) = net.knot_vector(axis).ends();
    let inside = first <= on.min() && on.max() <= last;
    let (lo, hi) = match (inside, net.period(axis)) {
        (true, _) => (on.min(), on.max()),
        (false, Some(_)) if net.period_meets_knots(axis) => (first, last),
        _ => return None,
    };
    let found = spans_within(net, axis, lo, hi, PIECES)?;
    let parts = PARTS.div_ceil(found.len().max(1));
    if parts == 1 {
        return Some(found);
    }
    let cut = |&(s, a, b): &(usize, f64, f64)| {
        let at = move |k: usize| {
            if k == parts {
                b
            } else {
                a + (b - a) * (k as f64 / parts as f64)
            }
        };
        (0..parts).map(move |k| (s, at(k), at(k + 1)))
    };
    Some(found.iter().flat_map(cut).collect())
}

fn pieces(
    net: &NurbsSurface<3>,
    uv: Extent2d,
    line: &Line,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Piece>>, Halt> {
    let (p, q) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    if p.max(q) > DEGREE {
        return Ok(None);
    }
    // each span is looked up on its own
    let knots = net.knots(ParamAxis::U).len() + net.knots(ParamAxis::V).len();
    pay(1 + (knots.min(2 * PIECES) / READS) as u64, budget, stop)?;
    let (us, vs) = (
        spans(net, ParamAxis::U, uv.x_interval()),
        spans(net, ParamAxis::V, uv.y_interval()),
    );
    let (Some(us), Some(vs)) = (us, vs) else {
        return Ok(None);
    };
    let Some(all) = us
        .len()
        .checked_mul(vs.len())
        .filter(|&n| 0 < n && n <= PIECES)
    else {
        return Ok(None);
    };
    let poles = (p + 1) * (q + 1);
    let each = 1 + (3 * poles * poles / PRODUCTS) as u64;
    let mut out = Vec::with_capacity(all);
    for &(su, a, b) in &us {
        for &(sv, c, d) in &vs {
            pay(each, budget, stop)?;
            let over = [Point2::new(a, c), Point2::new(b, d)];
            let Some(patch) = patch_on(net, su, sv, over[0], over[1]) else {
                return Ok(None);
            };
            let [x, y] = line.across;
            let (Some(g), Some(h)) = (patch.radial_sq_range(line.at, x, y), line.heights(&patch))
            else {
                return Ok(None);
            };
            out.push(Piece {
                spans: (su, sv),
                over,
                g,
                h,
            });
        }
    }
    Ok(Some(out))
}

/// A control point's homogeneous coordinates, its weight last, with their error bounds.
fn enclosed((h, e): &Hb) -> [Ivl; 4] {
    let mut out = h.map(Ivl::from);
    for (x, &e) in out.iter_mut().zip(e) {
        *x = *x + Ivl::new(-e, e);
    }
    out
}

/// A form in Bernstein's basis over a piece, its coefficient `i, j` at `i (q + 1) + j`.
#[derive(Clone, Debug)]
struct Form {
    d: (usize, usize),
    c: Vec<Ivl>,
}

/// `n` over `k`, exact for the degrees read.
fn binomial(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64)
}

impl Form {
    fn times(&self, o: &Self) -> Self {
        let ((p, q), (r, s)) = (self.d, o.d);
        let d = (p + r, q + s);
        let weighted = |f: &Self| -> Vec<Ivl> {
            (f.c.iter().enumerate())
                .map(|(k, &c)| {
                    let (i, j) = (k / (f.d.1 + 1), k % (f.d.1 + 1));
                    c * Ivl::from(binomial(f.d.0, i) * binomial(f.d.1, j))
                })
                .collect()
        };
        let (a, b) = (weighted(self), weighted(o));
        let mut c = vec![Ivl::from(0.0); (d.0 + 1) * (d.1 + 1)];
        for (i, row) in a.chunks(q + 1).enumerate() {
            for (k, other) in b.chunks(s + 1).enumerate() {
                let Some(to) = c.get_mut((i + k) * (d.1 + 1)..) else {
                    continue;
                };
                for (j, &x) in row.iter().enumerate() {
                    for (t, &y) in to.iter_mut().skip(j).zip(other) {
                        *t = *t + x * y;
                    }
                }
            }
        }
        for (k, t) in c.iter_mut().enumerate() {
            let (i, j) = (k / (d.1 + 1), k % (d.1 + 1));
            *t = *t / Ivl::from(binomial(d.0, i) * binomial(d.1, j));
        }
        Self { d, c }
    }

    /// `self + k o`, of one degree.
    fn plus(&self, o: &Self, k: f64) -> Self {
        let k = Ivl::from(k);
        Self {
            d: self.d,
            c: self.c.iter().zip(&o.c).map(|(&x, &y)| x + k * y).collect(),
        }
    }

    /// The derivative along `axis`, by the piece's own parameter from 0 to 1, at the same degree.
    fn slope(&self, axis: ParamAxis) -> Self {
        let (p, q) = self.d;
        let (by, d, one) = match axis {
            ParamAxis::U => (q + 1, (p.saturating_sub(1), q), (1, 0)),
            ParamAxis::V => (1, (p, q.saturating_sub(1)), (0, 1)),
        };
        let n = match axis {
            ParamAxis::U => p,
            ParamAxis::V => q,
        };
        if n == 0 {
            return Self {
                d: self.d,
                c: vec![Ivl::from(0.0); self.c.len()],
            };
        }
        let n = Ivl::from(n as f64);
        let mut c = Vec::with_capacity((d.0 + 1) * (d.1 + 1));
        for (k, (&x, &y)) in self.c.iter().zip(self.c.iter().skip(by)).enumerate() {
            if matches!(axis, ParamAxis::U) || k % (q + 1) < q {
                c.push((y - x) * n);
            }
        }
        // times the form that is one throughout
        Self { d, c }.times(&Self {
            d: one,
            c: vec![Ivl::from(1.0); 2],
        })
    }

    /// What `self / o` runs over, `o` above zero: each value is a mean of the quotients of the coefficients.
    fn over(&self, o: &Self) -> Option<Ivl> {
        let mut all: Option<Ivl> = None;
        for (&x, &w) in self.c.iter().zip(&o.c) {
            if w.lo.is_nan() || w.lo <= 0.0 {
                return None;
            }
            let r = x / w;
            all = Some(all.map_or(r, |a| a.hull(r)));
        }
        all.filter(|a| a.is_finite())
    }
}

/// A piece as a line sees it: the two coordinates across it and the one along it, times the weight.
struct Turned {
    x: [Form; 2],
    z: Form,
    w: Form,
    ww: Form,
}

impl Turned {
    fn of(p: &Patch, line: &Line) -> Option<Self> {
        if p.net.len() != (p.degrees.0 + 1) * (p.degrees.1 + 1) {
            return None;
        }
        let net: Vec<[Ivl; 4]> = p.net.iter().map(enclosed).collect();
        let along = |d: Vec3| Form {
            d: p.degrees,
            c: net.iter().map(|c| line.weighted(c, d)).collect(),
        };
        let w = Form {
            d: p.degrees,
            c: net.iter().map(|&[_, _, _, w]| w).collect(),
        };
        Some(Self {
            ww: w.times(&w),
            z: along(line.along.as_vec()),
            x: line.across.map(along),
            w,
        })
    }

    /// The least `g` changes by for each unit of length along `axis`, and whether it grows: `None`
    /// where it is not proved to go one way.
    fn climb(&self, axis: ParamAxis) -> Option<(f64, bool)> {
        let dw = self.w.slope(axis);
        // `X' w - X w'`, which over `w^2` is the coordinate's rate
        let rate = |x: &Form| x.slope(axis).times(&self.w).plus(&x.times(&dw), -1.0);
        let [a, b] = [&self.x[0], &self.x[1]].map(rate);
        let c = rate(&self.z);
        // twice `X . X'`, over `w^3`
        let rise = self.x[0].times(&a).plus(&self.x[1].times(&b), 1.0);
        let rise = rise.over(&self.ww.times(&self.w))?;
        let (grows, least) = if rise.lo > 0.0 {
            (true, rise.lo)
        } else if rise.hi < 0.0 {
            (false, -rise.hi)
        } else {
            return None;
        };
        let mut speed = 0.0_f64;
        for (((&x, &y), &z), &w) in a.c.iter().zip(&b.c).zip(&c.c).zip(&self.ww.c) {
            let [x, y, z] = [x, y, z].map(|r| Ivl::from((r / w).mag()));
            speed = speed.max((x * x + y * y + z * z).sqrt().hi);
        }
        let least = (Ivl::from(2.0) * Ivl::from(least) / Ivl::from(speed)).lo;
        // the three directions are of length one and square to each other but for rounding
        let least = least * (1.0 - 1e-12);
        (least > 0.0 && least.is_finite()).then_some((least, grows))
    }
}

/// A face as it is asked: the net, its bound, and whether the way out on it climbs, as on the inner one.
#[derive(Clone, Copy)]
struct Side<'a> {
    face: Face<'a>,
    net: &'a NurbsSurface<3>,
    pad: f64,
    climbs: bool,
}

/// The proof of the module doc, the way out on `on`.
fn apart(
    on: Side<'_>,
    other: Side<'_>,
    line: usize,
    shared: &[EdgeId],
    (allowed, zone): (f64, f64),
    kept: &mut Kept,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let room = (Ivl::from(allowed) / Ivl::from(1.0 + 16.0 * f64::EPSILON)).lo;
    let mut gap = 0.0_f64;
    for (k, u) in on.face.uses().enumerate() {
        step(k, budget, stop)?;
        if shared.binary_search(&u.edge().id()).is_err() {
            continue;
        }
        let lift = lift_until(u, zone, budget, stop);
        pay(0, budget, stop)?;
        let Some(lift) = lift.filter(|&g| g < room) else {
            return Ok(false);
        };
        gap = gap.max(lift);
    }
    let Some(joint) = joints(on, shared, budget, stop)? else {
        return Ok(false);
    };
    let gap = (Ivl::from(gap) + Ivl::from(joint)).hi;
    let Some(mine) = kept.pieces(on.face, on.net, line, budget, stop)? else {
        return Ok(false);
    };
    let Some(others) = kept.pieces(other.face, other.net, line, budget, stop)? else {
        return Ok(false);
    };
    let Some(&line) = kept.lines.get(line) else {
        return Ok(false);
    };
    let (ns, ws) = if on.climbs {
        (&mine, &others)
    } else {
        (&others, &mine)
    };
    let mut t = f64::NEG_INFINITY;
    for (k, p) in ns.iter().enumerate() {
        step(k, budget, stop)?;
        t = t.max(p.g.hi);
    }
    let mut b = f64::INFINITY;
    for (k, p) in ws.iter().enumerate() {
        step(k, budget, stop)?;
        b = b.min(p.g.lo);
    }
    // A common point of the faces stands within its pad of a point of each net, so the two are no farther apart than
    // both pads, and the way on a net begins and ends within its pad of the face: all of it is in `pad`. What the one
    // net bounds `g` by holds on the other's point with the pad on top.
    let pad = (Ivl::from(on.pad) * Ivl::from(2.0) + Ivl::from(other.pad)).hi;
    if pad > 0.0 {
        let root = |g: f64| Ivl::from(g.max(0.0)).sqrt();
        if on.climbs {
            let r = Ivl::from((root(b) - Ivl::from(pad)).lo.max(0.0));
            b = (r * r).lo;
        } else {
            let r = root(t) + Ivl::from(pad);
            t = (r * r).hi;
        }
    }
    let reaches = |p: &Piece, climbs: bool| if climbs { p.g.hi >= b } else { p.g.lo <= t };
    let mut near: Option<Ivl> = None;
    for (k, p) in others.iter().enumerate() {
        step(k, budget, stop)?;
        // the other net's own bound of `g` is not widened: what it has past the line by a pad counts too
        let past = if pad > 0.0 {
            true
        } else {
            reaches(p, !on.climbs)
        };
        if past {
            near = Some(near.map_or(p.h, |h| h.hull(p.h)));
        }
    }
    let Some(near) = near else {
        return Ok(true);
    };
    let wide = (Ivl::from(allowed) * Ivl::from(2.0) + Ivl::from(pad)).hi;
    let near = near + Ivl::new(-wide, wide);
    let strip = |p: &Piece| reaches(p, on.climbs) && p.h.hi >= near.lo && p.h.lo <= near.hi;
    let drop = (Ivl::from(t) - Ivl::from(b)).hi.max(0.0);
    let room = (Ivl::from(room) - Ivl::from(gap) - Ivl::from(pad)).lo;
    let poles = (on.net.degree(ParamAxis::U) + 1) * (on.net.degree(ParamAxis::V) + 1);
    let each = 1 + (32 * poles * poles / PRODUCTS) as u64;
    // the parameter the way runs along, and whether `g` grows with it, by the strip's first piece; and where
    // along it the strip lies
    let mut along: Option<(ParamAxis, bool)> = None;
    let mut run: Option<Ivl> = None;
    for (k, p) in mine.iter().enumerate() {
        step(k, budget, stop)?;
        if !strip(p) {
            continue;
        }
        pay(each, budget, stop)?;
        let (su, sv) = p.spans;
        let patch = patch_on(on.net, su, sv, p.over[0], p.over[1]);
        let Some(read) = patch.and_then(|p| Turned::of(&p, &line)) else {
            return Ok(false);
        };
        let (axis, grows) = if let Some(known) = along {
            known
        } else {
            let climbs = [ParamAxis::U, ParamAxis::V].into_iter();
            let best = climbs
                .filter_map(|a| read.climb(a).map(|(least, grows)| (a, least, grows)))
                .max_by(|x, y| x.1.total_cmp(&y.1));
            let Some((a, _, grows)) = best else {
                return Ok(false);
            };
            *along.insert((a, grows))
        };
        let Some((least, _)) = read.climb(axis).filter(|c| c.1 == grows) else {
            return Ok(false);
        };
        let way = (Ivl::from(drop) / Ivl::from(least)).hi;
        if way.is_nan() || way > room {
            return Ok(false);
        }
        let [lo, hi] = p.over.map(|c| match axis {
            ParamAxis::U => c.x,
            ParamAxis::V => c.y,
        });
        let part = Ivl::new(lo, hi);
        run = Some(run.map_or(part, |r| r.hull(part)));
    }
    let (Some(run), Some((axis, _))) = (run, along) else {
        // no piece in the strip: no common point
        return Ok(true);
    };
    ends_on(on, shared, (axis, run), budget, stop)
}

/// Whether a way along `axis` that keeps to the stretch `run` of it leaves the face on the trim of a `shared`
/// edge alone.
fn ends_on(
    on: Side<'_>,
    shared: &[EdgeId],
    (axis, run): (ParamAxis, Ivl),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(uv) = on.face.uv_box() else {
        return Ok(false);
    };
    let (first, last) = on.net.knot_vector(axis).ends();
    let on_axis = match axis {
        ParamAxis::U => uv.x_interval(),
        ParamAxis::V => uv.y_interval(),
    };
    // read on another copy of the net the strip's place would not be the trims'
    if !(first <= on_axis.min() && on_axis.max() <= last) {
        return Ok(false);
    }
    for (k, u) in on.face.uses().enumerate() {
        step(k, budget, stop)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return Ok(false);
        };
        if shared.binary_search(&u.edge().id()).is_ok() {
            continue;
        }
        // its box and what it holds are read from all its control points
        let poles = if let Curve2::Nurbs(n) = curve {
            n.points().len()
        } else {
            1
        };
        pay(1 + (poles / READS) as u64, budget, stop)?;
        let held = curve.held();
        let box_of = curve.enclose_over(interval.min(), interval.max());
        let (across, at) = match axis {
            ParamAxis::U => (held[1], box_of.x),
            ParamAxis::V => (held[0], box_of.y),
        };
        // the way runs along a trim held across it, and never comes to one beside the strip
        let clear = at.hi < run.lo || at.lo > run.hi;
        if across.is_none() && !clear {
            return Ok(false);
        }
    }
    let region = PaidRegion::read(on.face.record().clone(), &mut |units| {
        pay(units, budget, stop)
    })?;
    Ok(region.is_bounded() == Some(true))
}

/// The most a shared edge's trim is apart, in space, from the trims before and after it in its loop: the size of the
/// surface's box over the parameters between the two ends, 0 where they meet to the bit. `None` where that is not bounded.
fn joints(
    on: Side<'_>,
    shared: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    let mut most = 0.0_f64;
    for l in on.face.loops() {
        let after = l.uses().skip(1).chain(l.uses().take(1));
        for (k, (u, v)) in l.uses().zip(after).enumerate() {
            step(k, budget, stop)?;
            let ours = |id| shared.binary_search(&id).is_ok();
            if !ours(u.edge().id()) && !ours(v.edge().id()) {
                continue;
            }
            let (Some([_, from]), Some([to, _])) = (ends(u), ends(v)) else {
                return Ok(None);
            };
            if from == to {
                continue;
            }
            pay(1, budget, stop)?;
            let Some(size) = Extent2d::spanning(from, to)
                .and_then(|uv| on.face.surface().box_over(uv))
                // the box is rounded outward already, its diagonal is not
                .map(|b| b.size().length() * (1.0 + 8.0 * f64::EPSILON))
            else {
                return Ok(None);
            };
            most = most.max(size);
        }
    }
    Ok(most.is_finite().then_some(most))
}

/// Where `u`'s trim starts and ends, as its loop runs.
fn ends(u: Use<'_>) -> Option<[Point2; 2]> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
    Some(match u.fin().sense {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    })
}

#[cfg(test)]
mod tests;
