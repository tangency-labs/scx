// Written for solidcorex. Apache-2.0.
//! Whether two planar faces part (PF2435): the pin's plane-pair decision
//! (`query/face/p1.rs::planes_part`, `plane_gap`, `PlaneLevel`, `edge_parts`, `line_parts`,
//! `GapPiece`), read by stage 4 before it reads a plane pair at its pair reach.
//!
//! Two planar faces are one surface where they meet only while they stay within the band of
//! their own accuracies. A record of a rim edge (a chamfer's 4e-5) holds the face only near
//! that edge (research 98, a record counts where it is): read at the pair's reach, which
//! takes such an edge where its box meets the other face, an insert's side 5.6e-6 rad off a
//! chamfered block's wall, 1.125e-5 outside it at the insert's corner (#21687), reads as
//! the wall over the whole pair, while the insert's corner edge, read away from the chamfer,
//! stands off it. The pin decides the pair by the faces' own band: a point of either face
//! proved farther than that band from the other's plane shows the planes part, and the pair
//! is read as two planes at that band (a crossing where the planes cross, not a shared
//! region).
//!
//! The band is the coincidence of the faces' own accuracies ([`Face::accuracy`], the pin's
//! face tolerance) under the resolution. Two planes whose gap cannot change by that much over
//! the two faces (the sine of their angle times the diagonal of the faces' boxes) stand at an
//! offset, not an angle, and keep the sum of the two zones (the pin's intersection
//! tolerance): their common edge was placed on both at that sum.
//!
//! The gap to a plane is affine, so over a planar face it is largest on the face's rim, the
//! edges. An edge lies on its face's plane within its own record, not on its curve: each
//! curve is dropped onto its own face's plane along that plane's normal and the gap read
//! there ([`PlaneLevel`]); the edge is within its record of that point, where the gap
//! changes by at most the record times `sin φ` (φ between the normals), which the edge's band
//! adds. A gap is proved past the band only on enclosures, never on samples: a line's ends
//! (the gap is affine along it); a NURBS edge's Bézier pieces, on which the gap is the
//! rational Bernstein function `Σ D_i B_i / Σ W_i B_i` and lies in the hull of the
//! `D_i / W_i` (positive weights; Piegl and Tiller, *The NURBS Book*, 2nd ed., §4.4), halved
//! by de Casteljau (Farouki and Rajan 1987) until a piece's end proves the gap, at most
//! [`PLANE_GAP_DEPTH`] times each and [`PLANE_GAP_HALVINGS`] times per edge. Other curves
//! (a conic, whose NURBS form scx builds on demand with no rounding bound) prove nothing:
//! the faces are then left to the pair reach, as before.
//!
//! Deviations from the pin: the faces' boxes are scx's grown boxes ([`Face::bounding_box`]);
//! a conic edge proves nothing (the pin reads its stored B-spline); the band carries the
//! rounding of copies, as every scx coincidence does.

use scx_brep::{EdgeShape, Face};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Accuracy;
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::{bezier_spans, split};
use scx_ssi::analytic::Intersection;
use scx_surface::{Closed, Plane, Surface};

use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::reading::Readings;

/// The most halvings of Bézier pieces while one edge's gap to a plane is enclosed (the pin's
/// `PLANE_GAP_HALVINGS`).
const PLANE_GAP_HALVINGS: usize = 1024;
/// The most halvings of one Bézier piece of an edge (the pin's `PLANE_GAP_DEPTH`).
const PLANE_GAP_DEPTH: usize = 40;

/// Whether the planar faces `a` and `b` (of A and B) are proved to part by more than the
/// band of their own accuracies (module docs), each on its plane and off it by at most `off`
/// together. `false` where nothing is proved: the pair is then read at its pair reach.
fn planes_part(ops: Operands<'_>, [a, b]: [Face<'_>; 2], [pa, pb]: [&Plane; 2], off: f64) -> bool {
    let Some(level) = PlaneLevel::new(pa, pb) else {
        return false;
    };
    let (acc_a, acc_b) = (a.accuracy(), b.accuracy());
    let coincidence = ops.coincidence(acc_a, acc_b);
    let diagonal = match (a.bounding_box(), b.bounding_box()) {
        (Some(x), Some(y)) => {
            let s = x.union(y).size();
            (s.x * s.x + s.y * s.y + s.z * s.z).sqrt()
        }
        _ => f64::INFINITY,
    };
    let band = if level.sin_phi * diagonal <= coincidence {
        // At an offset, not an angle: the sum of the two zones (the pin's
        // `xsect_tol_3d_from_zones`), and the rounding of copies past it.
        zone(ops, acc_a) + zone(ops, acc_b) + rounding_of_copies(ops.size()).mm()
    } else {
        coincidence
    } + off;
    plane_gap(ops, a, pa, pb, band) || plane_gap(ops, b, pb, pa, band)
}

/// Whether stage 4 reads the planar faces `a` and `b` (over their uv boxes `extents`) at
/// their own accuracies rather than at their pair accuracies `pair` ([`pair_accuracy`]): the
/// pair reach is wider than their own, the closed form reads them as one surface at that
/// reach, and [`planes_part`] proves them apart. A net counts as the plane it is read as: read as
/// one surface with a plane it stands off, a post's bottom was taken for the plate's top it is
/// sunk under, and the union came out as two lumps one inside the other (PF8878).
///
/// perf: a second plane-plane closed form, only for a planar pair the pair reach reads as
/// coincident where a rim record widened it, and the edges' gap enclosures then; a net's reading
/// is stage 2's, or made here for stage 4 to read on.
///
/// # Errors
///
/// [`Operands::closed_form`]'s and [`Readings::of`]'s.
///
/// [`pair_accuracy`]: crate::contact::pair_accuracy
pub(crate) fn parted(
    ops: Operands<'_>,
    [a, b]: [Face<'_>; 2],
    extents: [&Extent2d; 2],
    pair: [Option<Accuracy>; 2],
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if pair == [a.accuracy(), b.accuracy()] {
        return Ok(false);
    }
    let [ua, ub] = extents;
    let Some((qa, xa, off_a)) = flat(ops, Side::A, a, ua, readings, budget, stop)? else {
        return Ok(false);
    };
    let Some((qb, xb, off_b)) = flat(ops, Side::B, b, ub, readings, budget, stop)? else {
        return Ok(false);
    };
    let [pa, pb] = pair;
    let one = matches!(
        ops.closed_form(
            [&Surface::Plane(qa), &Surface::Plane(qb)],
            [&xa, &xb],
            pa,
            pb,
            crate::geom::rims([a, b], ops.a.resolution())
        )?,
        Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. })
    );
    Ok(one && planes_part(ops, [a, b], [&qa, &qb], off_a + off_b))
}

/// The plane `face` lies in, the box of it in that plane's uv (`uv` for its own plane) and how far
/// off it the face may be, in mm; `None` for a face that is no plane.
fn flat(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    uv: &Extent2d,
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, Extent2d, f64)>, BooleanError> {
    if let Surface::Plane(p) = face.surface() {
        return Ok(Some((*p, *uv, 0.0)));
    }
    let read = readings.of(ops, side, face, budget, stop)?;
    Ok(read.and_then(|r| match r.surface() {
        Surface::Plane(p) => Some((*p, *r.over(), r.gap)),
        _ => None,
    }))
}

/// The zone of an entity of accuracy `acc`: the larger of the resolution's zone and `acc`
/// (the pin's `zone_tol3d` of the entity's tolerance).
pub(crate) fn zone(ops: Operands<'_>, acc: Option<Accuracy>) -> f64 {
    let z = ops.a.resolution().zone().mm();
    acc.map_or(z, |a| a.length().mm().max(z))
}

/// Whether an edge of `face` (on `own`) is proved to leave the band about `plane`, read on
/// `own`: `faces_band` and the edge's zone times `sin φ` (the pin's `plane_gap`).
fn plane_gap(
    ops: Operands<'_>,
    face: Face<'_>,
    own: &Plane,
    plane: &Plane,
    faces_band: f64,
) -> bool {
    let Some(level) = PlaneLevel::new(own, plane) else {
        return false;
    };
    let mut seen = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        if seen.contains(&e.id()) {
            continue;
        }
        seen.push(e.id());
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let band = faces_band + zone(ops, recorded(e.accuracy())) * level.sin_phi;
        if edge_parts(curve, *interval, &level, band) {
            return true;
        }
    }
    false
}

/// The gap to a plane `B` of the point `x` dropped onto a plane `A` along `A`'s normal, as the
/// affine function `a . x - c`: with unit normals `n_A`, `n_B` and origins `o_A`, `o_B`,
/// `a = n_B - (n_A . n_B) n_A` and `c = n_B . o_B - (n_A . n_B) (n_A . o_A)`. `|a|` is the
/// sine of the angle between the planes; parallel planes give `a = 0` and the constant gap
/// between them. The coefficients carry bounds on their rounding (Higham's `gamma_k`): each
/// normal unitised within `gamma_6` per component, their products and sums each rounding once
/// more, bounded together by `gamma_40` of the sizes (the pin's `PlaneLevel`, as it is).
#[derive(Debug, Clone, Copy)]
struct PlaneLevel {
    /// `a`, as computed.
    a: [f64; 3],
    /// A bound on the rounding of each component of `a`.
    a_err: f64,
    /// `c`, as computed.
    c: f64,
    /// A bound on the rounding of `c`.
    c_err: f64,
    /// An upper bound of `|a|`: the sine of the angle between the planes.
    sin_phi: f64,
}

impl PlaneLevel {
    /// `None` where a normal or an origin is not finite, or a normal is not proved non-zero.
    fn new(own: &Plane, other: &Plane) -> Option<Self> {
        let unit = |p: &Plane| {
            let f = p.frame();
            let (o, z) = (f.origin(), *f.z());
            let len = (z.x * z.x + z.y * z.y + z.z * z.z).sqrt();
            (above(len, 0.0) && len.is_finite())
                .then_some(([z.x / len, z.y / len, z.z / len], [o.x, o.y, o.z]))
        };
        let ((na, oa), (nb, ob)) = (unit(own)?, unit(other)?);
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let s = dot(na, nb);
        let a = [nb[0] - s * na[0], nb[1] - s * na[1], nb[2] - s * na[2]];
        let c = dot(nb, ob) - s * dot(na, oa);
        let norm1 = |v: [f64; 3]| v[0].abs() + v[1].abs() + v[2].abs();
        let a_err = gamma(40);
        let c_err = gamma(40) * 2.0 * (norm1(oa) + norm1(ob));
        let sin_phi = dot(a, a).sqrt() * (1.0 + gamma(4)) + 2.0 * a_err;
        let finite = a.iter().all(|v| v.is_finite()) && c.is_finite() && c_err.is_finite();
        finite.then_some(Self {
            a,
            a_err,
            c,
            c_err,
            sin_phi,
        })
    }

    /// `a . x - c w` for the homogeneous point `(x, w)` (`x` the weighted coordinates), and a
    /// bound on its rounding with the coordinates and the weight within `err` each.
    fn homogeneous(&self, x: [f64; 3], w: f64, err: f64) -> (f64, f64) {
        let [a0, a1, a2] = self.a;
        let terms = [a0 * x[0], a1 * x[1], a2 * x[2], -(self.c * w)];
        let value = terms[0] + terms[1] + terms[2] + terms[3];
        // four products and three sums; the coefficients' and the coordinates' errors
        let size = terms[0].abs() + terms[1].abs() + terms[2].abs() + terms[3].abs();
        let a1n = a0.abs() + a1.abs() + a2.abs() + 3.0 * self.a_err;
        let bound = gamma(4) * size
            + self.a_err * (x[0].abs() + x[1].abs() + x[2].abs())
            + self.c_err * w.abs()
            + (a1n + self.c.abs() + self.c_err) * err;
        (value, bound)
    }

    /// A lower bound of the gap of the point whose homogeneous gap is `num` (within `num_err`)
    /// and weight `den` (within `den_err`); 0 where nothing positive is proved.
    fn lower(num: f64, num_err: f64, den: f64, den_err: f64) -> f64 {
        let top = num.abs() - num_err;
        let bottom = den + den_err;
        if !(above(top, 0.0) && above(den - den_err, 0.0) && bottom.is_finite()) {
            return 0.0;
        }
        // the difference, the sum and the quotient each round once
        top * (1.0 - gamma(3)) / bottom
    }

    /// An upper bound of the same gap (see [`Self::lower`]); infinite where the weight is not
    /// proved positive.
    fn upper(num: f64, num_err: f64, den: f64, den_err: f64) -> f64 {
        if !above(den - den_err, 0.0) {
            return f64::INFINITY;
        }
        (num.abs() + num_err) * (1.0 + gamma(3)) / (den - den_err)
    }
}

/// Whether the edge on `curve` over `ivl` is proved to leave the band `band` of the gap
/// `level`: a point of the curve within the interval whose certified gap exceeds the band
/// (rounded up for the sum that made it). A line by its ends, a NURBS curve by its Bézier
/// pieces (module docs); `false` (not proved) for another curve, an interval outside a
/// NURBS curve's domain, or weights not all positive.
fn edge_parts(curve: &Curve, ivl: Extent1d, level: &PlaneLevel, band: f64) -> bool {
    // the band as summed may round below the exact sum of its terms
    let band = band * (1.0 + gamma(2));
    if !band.is_finite() {
        return false;
    }
    match curve {
        Curve::Line(line) => line_parts(line, ivl, level, band),
        Curve::Nurbs(n) => nurbs_parts(n, ivl, level, band),
        _ => false,
    }
}

/// Whether an end of the line over `ivl` lies past `band` from the plane `level`: the gap is
/// affine along the line, so its ends hold its largest value. An end `o + t d` rounds once in
/// the product and once in the sum, within `gamma_2` of `|o| + |t| |d|` per coordinate.
fn line_parts(line: &Line, ivl: Extent1d, level: &PlaneLevel, band: f64) -> bool {
    let (o, d) = (line.origin(), line.direction());
    let size = o.x.abs().max(o.y.abs()).max(o.z.abs());
    let step = d.x.abs().max(d.y.abs()).max(d.z.abs());
    [ivl.min(), ivl.max()].into_iter().any(|t| {
        let err = gamma(2) * (size + t.abs() * step);
        if !err.is_finite() {
            return false;
        }
        let x = line.point(t);
        let (num, num_err) = level.homogeneous([x.x, x.y, x.z], 1.0, err);
        above(PlaneLevel::lower(num, num_err, 1.0, 0.0), band)
    })
}

/// [`edge_parts`] for a NURBS edge: the curve cut to `ivl` and into its Bézier pieces, each
/// piece's homogeneous control points read as gaps and weights, halved until an end proves
/// the gap or the hull keeps it within the band.
fn nurbs_parts(n: &NurbsCurve<3>, ivl: Extent1d, level: &PlaneLevel, band: f64) -> bool {
    let dom = n.domain();
    let (t0, t1) = (ivl.min(), ivl.max());
    if !(dom.min() <= t0 && t0 < t1 && t1 <= dom.max()) {
        return false;
    }
    let weights = n.weights();
    let mut most = 0.0_f64;
    let mut w_min = f64::INFINITY;
    for (i, p) in n.points().iter().enumerate() {
        let w = weights.and_then(|w| w.get(i).copied()).unwrap_or(1.0);
        most = most
            .max(p[0].abs())
            .max(p[1].abs())
            .max(p[2].abs())
            .max(w.abs());
        w_min = w_min.min(w);
    }
    if !(most.is_finite() && above(w_min, 0.0)) {
        return false;
    }
    let cut;
    let held = if t0 == dom.min() && t1 == dom.max() {
        n
    } else {
        let Ok(c) = n.trimmed(ivl) else {
            return false;
        };
        cut = c;
        &cut
    };
    let Some(spans) = bezier_spans(held) else {
        return false;
    };
    // the knot insertions that cut the interval out and the pieces apart: each is a convex
    // combination (three roundings in its ratio, two in its sum), at most 3 (p + 1) deep, of
    // homogeneous coordinates no larger than the curve's (the pin's bound)
    let err = gamma(5 * (3 * held.degree() + 5)) * most;
    let mut stack: Vec<GapPiece> = spans
        .iter()
        .rev()
        .map(|span| {
            let (mut d, mut w, mut d_err) = (Vec::new(), Vec::new(), 0.0_f64);
            for &(x, wi) in span {
                let (v, e) = level.homogeneous(x, wi, err);
                d.push(v);
                w.push(wi);
                d_err = d_err.max(e);
            }
            GapPiece {
                d,
                w,
                d_err,
                w_err: err,
                depth: 0,
            }
        })
        .collect();
    let mut halvings = 0;
    while let Some(piece) = stack.pop() {
        if piece.end_beyond(band) {
            return true;
        }
        if piece.hull_within(band) || piece.depth >= PLANE_GAP_DEPTH {
            continue;
        }
        if halvings >= PLANE_GAP_HALVINGS {
            break;
        }
        halvings += 1;
        let (left, right) = piece.halves();
        stack.push(right);
        stack.push(left);
    }
    false
}

/// A Bézier piece of an edge's gap to a plane ([`nurbs_parts`]): the gaps `d` of its
/// homogeneous control points and their weights `w`, each within its bound, and how often it
/// was halved.
#[derive(Debug, Clone)]
struct GapPiece {
    d: Vec<f64>,
    w: Vec<f64>,
    d_err: f64,
    w_err: f64,
    depth: usize,
}

impl GapPiece {
    /// Whether an end of the piece, a point of the edge, is proved past `band`.
    fn end_beyond(&self, band: f64) -> bool {
        [
            (self.d.first(), self.w.first()),
            (self.d.last(), self.w.last()),
        ]
        .into_iter()
        .any(|end| match end {
            (Some(&d), Some(&w)) => above(PlaneLevel::lower(d, self.d_err, w, self.w_err), band),
            _ => false,
        })
    }

    /// Whether every point of the piece is proved within `band` (the hull of its gaps).
    fn hull_within(&self, band: f64) -> bool {
        self.d
            .iter()
            .zip(&self.w)
            .all(|(&d, &w)| PlaneLevel::upper(d, self.d_err, w, self.w_err) <= band)
    }

    /// Its two halves at the middle of its parameter (de Casteljau): each of the degree's
    /// levels averages once, which adds `gamma` of the degree plus one of the largest value.
    fn halves(&self) -> (Self, Self) {
        let largest = |v: &[f64], e: f64| v.iter().fold(0.0_f64, |m, x| m.max(x.abs())) + e;
        let grow = gamma(self.d.len() + 1);
        let d_err = self.d_err + grow * largest(&self.d, self.d_err);
        let w_err = self.w_err + grow * largest(&self.w, self.w_err);
        let (dl, dr) = halved(&self.d);
        let (wl, wr) = halved(&self.w);
        let half = |d, w| Self {
            d,
            w,
            d_err,
            w_err,
            depth: self.depth + 1,
        };
        (half(dl, wl), half(dr, wr))
    }
}

/// The Bernstein coefficients of the two halves of the polynomial with coefficients `c`
/// ([`split`] at the middle); `c` itself both ways for no coefficients.
fn halved(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let points: Vec<[f64; 1]> = c.iter().map(|&x| [x]).collect();
    split(&points, 0.5).map_or_else(
        |_| (c.to_vec(), c.to_vec()),
        |(l, r)| {
            (
                l.into_iter().map(|[x]| x).collect(),
                r.into_iter().map(|[x]| x).collect(),
            )
        },
    )
}

#[cfg(test)]
mod tests {
    //! The pin's `query/face/p1.rs` tests of `edge_parts`, ported, and the line edge of
    //! #21687.
    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::{PlaneLevel, edge_parts};

    /// The plane through the line along `chord` through `origin`, turned out of z = 0 by
    /// `theta` about it towards `side` (a unit vector in z = 0 across the chord): a point `s`
    /// across the chord in z = 0 lies `s sin theta` from it.
    fn tilted_plane(origin: Point3, chord: Vec3, side: Vec3, theta: f64) -> Plane {
        let up = side * fmath::cos(theta) + Vec3::new(0.0, 0.0, 1.0) * fmath::sin(theta);
        Plane::new(Frame::new(origin, chord.cross(up), chord).unwrap())
    }

    /// The plane z = 0, which the test curves lie in.
    fn flat() -> Plane {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        tilted_plane(Point3::new(0.0, 0.0, 0.0), x, y, 0.0)
    }

    fn whole() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    /// A curved boundary whose gap to the other plane is past the band only near its middle
    /// (the pin's `a_curved_edge_parts_from_a_plane_between_samples`): the quadratic
    /// `y = 4 h t (1 - t)` over the chord from (0, 0) to (2, 0), against the plane turned
    /// about the chord by `theta`, `h sin theta = 1.005 band`. Its largest gap, at `t = 1/2`,
    /// is past the band; ten even samples read at most 80/81 of it. At `0.99 band` the
    /// halves' hulls stay within the band: not proved.
    #[test]
    fn a_curved_edge_parts_from_a_plane_between_samples() {
        let band = 2e-5;
        let h = 10.0;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0, 0.0], [1.0, 2.0 * h, 0.0], [2.0, 0.0, 0.0]];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        for (ratio, parts) in [(1.005, true), (0.99, false)] {
            let theta = fmath::asin(ratio * band / h);
            let plane = tilted_plane(Point3::new(0.0, 0.0, 0.0), x, y, theta);
            let gap = |t: f64| {
                let p = c.point(t);
                (p - plane.frame().origin()).dot(*plane.frame().z()).abs()
            };
            assert!((gap(0.5) / band - ratio).abs() < 1e-9, "{ratio}");
            let sampled = (0..=9).map(|i| gap(f64::from(i) / 9.0)).fold(0.0, f64::max);
            assert!(sampled < band, "{ratio}");
            let level = PlaneLevel::new(&flat(), &plane).unwrap();
            assert_eq!(edge_parts(&c, whole(), &level, band), parts, "{ratio}");
        }
    }

    /// The same on a rational curve (the pin's
    /// `a_circular_edge_parts_from_a_plane_by_its_enclosure`): the quarter circle of radius
    /// `r` from (r, 0) to (0, r) against the plane turned by `theta` about its chord; the
    /// arc's middle is `r (1 - 1 / sqrt 2)` across the chord. Cut to its first quarter of
    /// parameter, the edge stays within the band.
    #[test]
    fn a_circular_edge_parts_from_a_plane_by_its_enclosure() {
        let band = 2e-5;
        let r = 50.0;
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]];
        let n = NurbsCurve::new(knots, pts, Some(vec![1.0, w, 1.0])).unwrap();
        let c = Curve::Nurbs(Arc::new(n));
        let across = r * (1.0 - w);
        let side = Vec3::new(-w, -w, 0.0);
        let chord = Vec3::new(-w, w, 0.0);
        let at = Point3::new(r, 0.0, 0.0);
        for (ratio, parts) in [(1.005, true), (0.99, false)] {
            let theta = fmath::asin(ratio * band / across);
            let level = PlaneLevel::new(&flat(), &tilted_plane(at, chord, side, theta)).unwrap();
            assert_eq!(edge_parts(&c, whole(), &level, band), parts, "{ratio}");
        }
        let quarter = Extent1d::new(0.0, 0.25).unwrap();
        let end_across = (c.point(0.25) - at).dot(side).abs();
        let theta = fmath::asin(1.005 * band / across);
        assert!(end_across * fmath::sin(theta) < band);
        let level = PlaneLevel::new(&flat(), &tilted_plane(at, chord, side, theta)).unwrap();
        assert!(!edge_parts(&c, quarter, &level, band));
    }

    /// #21687: the insert's corner edge, vertical at (0.00015, -1.125e-5), on its side plane
    /// through that corner and (2, 0) (5.6e-6 rad off the block's wall y = 0). Its gap to the
    /// wall, 1.125e-5, is past a 1e-5 band (the faces' own accuracies at the resolution) and
    /// within the 4e-5 of the chamfer edges' records: the planes part at the faces' band, not
    /// at the wider one. The wall's far edge at x = 2, on both planes, parts nothing.
    #[test]
    fn the_inserts_corner_edge_parts_from_the_wall_at_the_faces_band() {
        let corner = Point3::new(0.00015, -1.125e-5, 0.0);
        let along = Point3::new(2.0, 0.0, 0.0) - corner;
        let up = Vec3::new(0.0, 0.0, 1.0);
        let side = Plane::new(Frame::new(corner, along.cross(up), along).unwrap());
        let wall = Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let level = PlaneLevel::new(&side, &wall).unwrap();
        assert!(
            level.sin_phi < 6e-6 && level.sin_phi > 5e-6,
            "{}",
            level.sin_phi
        );
        let edge = Curve::Line(Line::new(corner, up).unwrap());
        let span = Extent1d::new(0.0, 0.8).unwrap();
        assert!(edge_parts(&edge, span, &level, 1e-5));
        assert!(!edge_parts(&edge, span, &level, 4e-5));
        let far = Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), up).unwrap());
        assert!(!edge_parts(&far, span, &level, 1e-5));
    }
}
