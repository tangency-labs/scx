// Written for solidcorex. Apache-2.0.
//! Two plane faces crossing at a small angle: the band within the tolerance about the
//! crossing is one coincident place (PF3261, PF3262; the coordinator's 12-06 ruling "walls
//! within a few zones", which names plane-plane, finished for planes by the 12-12 ruling on
//! capband-design-1, option C). The derivation is [`super`]'s, for two cylinders, with the
//! cross-section's circles replaced by straight lines:
//!
//! - on the first plane `k` the gap to the second, `g = n . (p - p0)`, is affine in `k`'s uv,
//!   so over the faces' shared region (the exact overlap polygon, [`plane_polygon`]) it is
//!   bounded by the polygon's vertices, and the lines `g = +- tol` are straight;
//! - the band is used only under stage 4's small-angle bar (`sin phi <=`
//!   [`SMALL_ANGLE_SINE`]), only where the crossing passes through the shared region (the gap
//!   takes both signs there), and only where the exact route cannot decide: it resolves a
//!   side of the crossing where the faces part there by more than `2 tol` (the boolean28
//!   switch), so the band is used only where a side parts in `(tol, 2 tol]`; elsewhere the
//!   plain crossing stands, as before;
//! - each band-end line is placed midway between `k`'s line at `g = +- tol` and its foot on
//!   the other plane, so it stands about `tol / 2` off each, and that measured distance (with
//!   the rounding) is the curve's `near`, as [`super::bands`]' ends are;
//! - a piece past a band-end line narrower than the tolerance in the plane belongs to the
//!   band (Brett's 12-12 ruling: geometry thinner than the resolution is gone): that side gets
//!   no line, and the band runs to the polygon's edge, so the faces are one place over the
//!   whole shared region ([`Intersection::Coincident`]);
//! - built for one side only, and only where one face's extent lies inside the other's (a
//!   cap on a face): where both sides of the crossing part past the tolerance (a cap tilted
//!   across it), or the faces overlap only in part (two boxes' faces), the plain crossing
//!   stands as before (each is its own row; there main builds the cases clean).
//!
//! A band piece of no width (two faces of one body meeting only along their shared edge at a
//! shallow crease) keeps the plain crossing: the faces touch there, they are not one place.
//! No new constant; no retry: the route is decided up front from the closed form.

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Plane, Surface};

use super::SMALL_ANGLE_SINE;
use crate::analytic::Contact::Transversal;
use crate::analytic::clip::{Clip, Raw, Shape};
use crate::analytic::overlap::{half_plane, on_both, plane_polygon, plane_within};
use crate::analytic::{Intersection, Rim, Rims};

/// The band of two planes about their shallow crossing, in `k`'s uv: the closed form both
/// [`planes`] and [`holds`] read, so the face level and the edge level decide alike.
struct Band {
    /// The gap to the other plane, `g = a u + b v + c`, affine in `k`'s uv.
    g: [f64; 3],
    /// The rounding of `g` at the shared region's vertices.
    rounding: f64,
    /// The band: the shared region less the pieces past each emitted band-end line.
    poly: Vec<Point2>,
    /// The sides of the crossing (`+1` or `-1`, the sign of `g`) that keep a band-end line,
    /// each with whether the line is the crossing itself (else it stands midway at `tol`).
    sides: Vec<(f64, bool)>,
}

impl Band {
    /// The band of `k` over `se` and `plane` over `pe` (module docs), or `None` where the
    /// plain crossing stands: above the bar, no crossing in the shared region, a side resolved
    /// (parting past `2 tol`), past the tolerance on both sides, or no shared region.
    fn of(
        (k, se): (&Plane, &Extent2d),
        (plane, pe): (&Plane, &Extent2d),
        tol: f64,
        Rims([rk, rp]): Rims,
    ) -> Option<Self> {
        let (fs, fp) = (k.frame(), plane.frame());
        let (nk, n) = (*fs.z(), *fp.z());
        let sine = nk.cross(n).length();
        if sine > SMALL_ANGLE_SINE {
            return None;
        }
        // Built so far where one face's extent lies inside the other's (a cap on a face):
        // the band is bounded by the one face's rim. Faces overlapping only in part (two
        // boxes' faces, a tilted top across a block's) keep the plain crossing, as before
        // this route (their band is its own row).
        if !(plane_within(k, se, plane, pe) || plane_within(plane, pe, k, se)) {
            return None;
        }
        // The faces by their regions where the caller read them (cap-review-5 FIX 1, 2): the
        // band lies in both faces only where one face's whole region is held in the other's
        // (a hole under the cap, or a round rim across it, leaves part of the band over no
        // face), so elsewhere the plain crossing stands, as before this route. The uv boxes
        // above only stand in for faces no caller read.
        if let [Some(a), Some(b)] = [rk, rp]
            && !(a.within || b.within)
        {
            return None;
        }
        let poly = plane_polygon(k, se, plane, pe);
        let (a, b) = (n.dot(*fs.x()), n.dot(*fs.y()));
        let c = n.dot(fs.origin() - fp.origin());
        if poly.is_empty() || a * a + b * b == 0.0 {
            return None;
        }
        let g = |p: Point2| a * p.x + b * p.y + c;
        // The rounding of the gap at a vertex: the affine form's evaluation and the vertex's
        // own (carried by dot products into `k`'s uv, then clipped), as band's `rounding_of`.
        let scale = poly.iter().fold(0.0_f64, |m, p| {
            m.max((a * p.x).abs() + (b * p.y).abs() + c.abs() + p.x.abs() + p.y.abs())
        });
        let rounding = gamma(8) * scale;
        let (mut lo, mut hi) = poly
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &p| {
                (l.min(g(p)), h.max(g(p)))
            });
        // The faces read by their boundaries where the caller gave them (cap-review-4 FIX 3):
        // the shared region lies in each face, so the gap over it lies in each face's range
        // too. `k`'s boundary heights over `plane` are `g` itself; `plane`'s over `k`, `h`,
        // carry into `k`'s uv at `g = -(n_k . n) h` (the foot on `k` of a point on `plane`).
        let cn = nk.dot(n);
        if let Some(r) = rk {
            lo = lo.max(r.heights[0]);
            hi = hi.min(r.heights[1]);
        }
        if let Some(r) = rp {
            let [x, y] = r.heights.map(|h| -cn * h);
            lo = lo.max(x.min(y));
            hi = hi.min(x.max(y));
        }
        if lo > hi + rounding {
            return None;
        }
        // A band about a crossing: where the gap is proved to keep one sign over the whole
        // shared region (a tilted top a hair under a face, never crossing it), there is no
        // crossing in it, and the film or lying-edge route decides, as before.
        if lo - rounding > 0.0 || hi + rounding < 0.0 {
            return None;
        }
        // The boolean28 switch: a side proved to part by more than `2 tol` is resolved by
        // the exact route, so the band is used only where a side parts in `(tol, 2 tol]`;
        // where a side parts further (two boxes crossing at a tenth, their strip one side of
        // the crossing and the faces opening wide on the other), the plain crossing stands.
        if hi - rounding > 2.0 * tol || -lo - rounding > 2.0 * tol {
            return None;
        }
        // Built so far for one side only: the band runs from its one end line (or a piece
        // folded in) to the rim on the side within the tolerance. Where both sides part past
        // the tolerance (a cap tilted across the crossing), the plain crossing stands, as
        // before this route (PF3261/PF3262's two-sided band is its own row).
        if hi - rounding > tol && -lo - rounding > tol {
            return None;
        }
        // `g` at the foot on `k` of a band-end line (`k`'s point at `g = tol` moved `tol / 2`
        // along `-n`): `tol (1 + (n_k . n)^2) / 2`, so the band on `k` ends under its line.
        let cut = 0.5 * tol * (1.0 + cn * cn);
        // Whether operand material lies between the faces on `side` of the crossing (where
        // `side g > 0`): `k`'s, where its material faces `plane` (along `-side n`), or
        // `plane`'s, where its material faces `k` (along `side n`). Unknown (no rim given):
        // read as no material, as before the rims (the fold of ruling 4).
        let material = |side: f64| {
            let toward = |r: Option<Rim>, z: Vec3, d: Vec3| {
                r.is_some_and(|r| (if r.solid_along_z { z } else { -z }).dot(d) > 0.0)
            };
            toward(rk, nk, -n * side) || toward(rp, n, n * side)
        };
        let mut band = poly.clone();
        let mut sides = Vec::with_capacity(2);
        for side in [1.0, -1.0] {
            // The piece past the band on this side: `side g >= tol`, reaching `top`.
            let top = if side > 0.0 { hi } else { -lo };
            let past = half_plane(&poly, [-side * a, -side * b, tol - side * c]);
            if past.is_empty() || top + rounding < tol {
                continue;
            }
            // Narrower than the tolerance in the plane: it belongs to the band (ruling 4), but
            // only where it is a gap, void in both operands between the faces. A piece of
            // material there stands at or above the resolution (`side g >= tol`) and is never
            // folded (cap-review-4 FIX 1: the cap's lump past the band, 1.00001e-5 deep, read
            // whole as one place, so the depth guard refused what main builds); nor can a line
            // be placed off a piece that narrow, so the plain crossing stands.
            if top - tol + rounding < tol * sine {
                if material(side) {
                    return None;
                }
                continue;
            }
            // Operand material between the faces on this side is a lump (or a dent) that
            // reaches past the resolution, `top` at its deepest: geometry at or past the
            // resolution stays whole (Brett's 12-10 sub-resolution ruling, clause (e); PF3832).
            // Its stretch from the crossing to the band-end line is thinner than the
            // resolution, but it is a part of that lump, not a film of its own, so the band
            // ends at the exact crossing on this side (the line both planes hold, `g = 0`),
            // and only the side within the tolerance is one place. Folding that stretch into
            // the band kept the lump's part past the line alone and recorded the rest as
            // removed (a pin's cap 3.1e-6 into a block at a tilt of 1e-4: 1.58e-10 of its
            // 5.33e-8 built).
            let at_crossing = material(side);
            let end = if at_crossing { 0.0 } else { cut };
            band = half_plane(&band, [side * a, side * b, side * c - end]);
            sides.push((side, at_crossing));
        }
        if band.is_empty() {
            return None;
        }
        Some(Self {
            g: [a, b, c],
            rounding,
            poly: band,
            sides,
        })
    }
}

/// Whether the planes `a` and `b` cross under the band's angle bar (`sin phi <=`
/// [`SMALL_ANGLE_SINE`]), as [`Band::of`] reads it first.
pub(in crate::analytic) fn under_bar(a: &Plane, b: &Plane) -> bool {
    a.frame().z().cross(*b.frame().z()).length() <= SMALL_ANGLE_SINE
}

/// The band of the plane `k` over `se` (the surface `s`) and `plane` over `pe` about their
/// crossing (module docs): [`Intersection::Mixed`], the band and its end lines, or
/// [`Intersection::Coincident`] where the band takes the whole shared region. `None` where the
/// plain crossing stands: above the bar, no crossing in the shared region, a side resolved, or
/// no band with width.
///
/// perf: one polygon clip and up to four half-plane clips per plane pair under the bar.
pub(in crate::analytic) fn planes(
    s: &Surface,
    (k, se): (&Plane, &Extent2d),
    (plane, pe): (&Plane, &Extent2d),
    tol: f64,
    clip: &Clip<'_>,
    rims: Rims,
) -> Option<Closed<Intersection>> {
    let band = Band::of((k, se), (plane, pe), tol, rims)?;
    let piece = on_both(k, se, plane, pe, &band.poly);
    if !piece.has_width(s, tol) {
        return None;
    }
    if band.sides.is_empty() {
        return Some(Closed::Solved(Intersection::Coincident(vec![piece])));
    }
    let (fs, fp) = (k.frame(), plane.frame());
    let (nk, n) = (*fs.z(), *fp.z());
    let dir = nk.cross(n);
    let [a, b, c] = band.g;
    let g2 = a * a + b * b;
    let g = |p: Point2| a * p.x + b * p.y + c;
    let (k0, p0) = (fs.origin(), fp.origin());
    let m0 = se.mid();
    let (mut curves, mut points) = (Vec::new(), Vec::new());
    for &(side, at_crossing) in &band.sides {
        // `k`'s point at `g = side tol` nearest the extent's middle, moved midway to its foot;
        // where the band ends at the crossing, `k`'s point at `g = 0`, on both planes.
        let m = if at_crossing {
            let t = -g(m0) / g2;
            k.point(Point2::new(m0.x + t * a, m0.y + t * b))
        } else {
            let t = (side * tol - g(m0)) / g2;
            let p = k.point(Point2::new(m0.x + t * a, m0.y + t * b));
            p - n * (0.5 * side * tol)
        };
        let near = nk.dot(m - k0).abs().max(n.dot(m - p0).abs()) + band.rounding;
        let raw = Raw::new(
            Shape::Line {
                o: m,
                d: *dir.normalized()?,
            },
            Transversal,
        );
        let mut got = Vec::new();
        if clip.clip(vec![raw], &mut got, &mut points).is_none() {
            return Some(Closed::General);
        }
        for mut curve in got {
            curve.near = Length::from_mm(near);
            curves.push(curve);
        }
    }
    Some(Closed::Solved(Intersection::Mixed {
        overlaps: vec![piece],
        curves,
        points,
    }))
}

/// Whether `p`, a point on both planes, lies in their band ([`planes`]' answer, decided by
/// the same closed form): there the faces are one place, so an edge of either crossing the
/// other plane there meets it at no determined place (the plane analogue of
/// [`super::holds`], edge-level R2). `false` where [`planes`] answers no band.
pub(in crate::analytic) fn holds(
    s: &Surface,
    (k, se): (&Plane, &Extent2d),
    (plane, pe): (&Plane, &Extent2d),
    p: Point3,
    tol: f64,
    rims: Rims,
) -> bool {
    let Some(band) = Band::of((k, se), (plane, pe), tol, rims) else {
        return false;
    };
    if !on_both(k, se, plane, pe, &band.poly).has_width(s, tol) {
        return false;
    }
    let f = k.frame();
    let d = p - f.origin();
    let q = Point2::new(d.dot(*f.x()), d.dot(*f.y()));
    // Inside the convex band polygon, within the tolerance of its rim in the plane (a point
    // on a face's own rim, where the band runs to it, is in the band).
    let poly = &band.poly;
    let turn = signed_area(poly).signum();
    poly.iter()
        .zip(poly.iter().cycle().skip(1))
        .all(|(&a, &b)| {
            let e = b - a;
            let len = e.length();
            len == 0.0 || turn * (e.x * (q.y - a.y) - e.y * (q.x - a.x)) / len >= -tol
        })
}

/// Twice the signed area of `poly` (its turning sense).
fn signed_area(poly: &[Point2]) -> f64 {
    poly.iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(a, b)| a.x * b.y - a.y * b.x)
        .sum()
}

#[cfg(test)]
mod tests {
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Closed, Plane, Surface};

    use crate::analytic::{Intersection, intersect};

    const TOL: f64 = 1e-5;

    fn plane(o: [f64; 3], z: [f64; 3]) -> Surface {
        let x = if z[0] == 0.0 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let z = Vec3::new(z[0], z[1], z[2]);
        let frame = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
        Surface::Plane(Plane::new(frame))
    }

    fn square(h: f64) -> Extent2d {
        Extent2d::from_bounds(-h, -h, h, h).unwrap()
    }

    /// The face `z = 0` over `[-2, 2]^2` against a square of half-width `h` at height `d`
    /// tilted `t` about x: its gap to the face runs `d -+ v sin t` over `|v| <= h`.
    fn cap(d: f64, t: f64, h: f64) -> Closed<Intersection> {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(TOL)).unwrap();
        let face = plane([0.0; 3], [0.0, 0.0, 1.0]);
        let tilted = plane([0.0, 0.0, d], [0.0, fmath::sin(t), fmath::cos(t)]);
        intersect(&face, &square(2.0), &tilted, &square(h), [a, a], res)
    }

    fn lines(got: &Closed<Intersection>) -> usize {
        match got.as_solved() {
            Some(Intersection::Pieces { curves, points }) if points.is_empty() => curves.len(),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn a_square_crossing_keeps_its_line_and_no_band() {
        // The 12-06 amendment's required test: no band about a crossing above the bar.
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(TOL)).unwrap();
        let face = plane([0.0; 3], [0.0, 0.0, 1.0]);
        let wall = plane([0.5, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let got = intersect(&face, &square(2.0), &wall, &square(1.0), [a, a], res);
        assert_eq!(lines(&got), 1);
    }

    #[test]
    fn a_shallow_crossing_resolved_on_both_sides_keeps_its_line() {
        // Five degrees, under the bar: both sides part by far more than twice the tolerance.
        assert_eq!(lines(&cap(0.0, 5f64.to_radians(), 1.0)), 1);
        // Just past twice the tolerance on the less-parted side.
        assert_eq!(lines(&cap(0.0, 1e-4, 0.2 + 1e-3)), 1);
    }

    /// [`super::Band::of`] for the face `z = 0` over `[-2, 2]^2` and a square of half-width
    /// `h` at height `d` tilted `t` about x (as [`cap`]).
    fn band_of(d: f64, t: f64, h: f64) -> bool {
        let Surface::Plane(face) = plane([0.0; 3], [0.0, 0.0, 1.0]) else {
            unreachable!()
        };
        let Surface::Plane(tilted) = plane([0.0, 0.0, d], [0.0, fmath::sin(t), fmath::cos(t)])
        else {
            unreachable!()
        };
        let (fe, te) = (square(2.0), square(h));
        let one = super::Band::of(
            (&face, &fe),
            (&tilted, &te),
            TOL,
            crate::analytic::Rims::default(),
        )
        .is_some();
        let other = super::Band::of(
            (&tilted, &te),
            (&face, &fe),
            TOL,
            crate::analytic::Rims::default(),
        )
        .is_some();
        assert_eq!(one, other, "d {d:e} t {t:e} h {h}");
        one
    }

    #[test]
    fn a_band_only_about_a_crossing_in_the_shared_region_and_a_side_within_twice_the_tolerance() {
        let s = fmath::sin(1e-4);
        // A cap straddling the tolerance: one side within it, the other parting in
        // `(tol, 2 tol]`.
        assert!(band_of(5e-6, 1e-4, 0.07));
        // A tilted top under the face that never crosses it (its gap 5e-6 to 1.5e-5, the
        // tilted film's top): no crossing in the shared region, no band.
        let mid = 1e-5;
        assert!(!band_of(mid, 1e-4, 0.5e-5 / s));
        assert!(!band_of(-mid, 1e-4, 0.5e-5 / s));
        // A face crossing at a tenth with its strip within the tolerance on one side and the
        // faces opening far past twice it on the other (the strip cubes): the exact route
        // resolves that side, no band.
        let t = fmath::atan(0.1);
        assert!(!band_of(0.2 * fmath::sin(t) - 5e-7, t, 0.2));
    }

    #[test]
    fn a_cap_past_the_tolerance_on_both_sides_keeps_its_line() {
        // Not built yet: the two-sided band. Its rims part 1.00002e-5, 1.015e-5 and 1.4e-5
        // either side of the crossing, under twice the tolerance: the plain crossing stands.
        for t in [1.4286e-4, 1.45e-4, 2e-4] {
            assert_eq!(lines(&cap(0.0, t, 0.07)), 1, "{t:e}");
        }
    }

    #[test]
    fn a_cap_straddling_the_tolerance_is_a_band_and_one_line() {
        for d in [5e-6, -5e-6] {
            let Some(Intersection::Mixed {
                overlaps,
                curves,
                points,
            }) = cap(d, 1e-4, 0.07).solved()
            else {
                panic!("d {d:e}")
            };
            assert!(points.is_empty() && overlaps.len() == 1, "d {d:e}");
            let [line] = &curves[..] else {
                panic!("d {d:e}: {curves:?}")
            };
            // Midway: about tol / 2 off each plane, within its near.
            let near = line.near.mm();
            assert!(near > 0.4 * TOL && near < 0.6 * TOL, "d {d:e}: {near:e}");
            let p = line.curve.point(line.span.mid());
            let (s, c) = fmath::sin_cos(1e-4);
            assert!(p.z.abs() <= near, "d {d:e}");
            assert!((p.y * s + (p.z - d) * c).abs() <= near, "d {d:e}");
            // The band runs from the line to the rim on the side within the tolerance: in the
            // tilted square's uv its far side is the whole half-width.
            let vs: Vec<f64> = overlaps[0].on_b.iter().map(|q| q.y).collect();
            let (lo, hi) = vs
                .iter()
                .fold((1.0_f64, -1.0_f64), |(l, h), &v| (l.min(v), h.max(v)));
            let end = (TOL * (1.0 - 0.5 * s * s) - d.abs()) / s;
            // The square's gap falls as v rises: past the tolerance at v below `-end` (d > 0),
            // or above `end` (d < 0).
            if d > 0.0 {
                assert!(
                    (hi - 0.07).abs() < 1e-9 && (lo + end).abs() < 1e-8,
                    "{lo} {hi}"
                );
            } else {
                assert!(
                    (lo + 0.07).abs() < 1e-9 && (hi - end).abs() < 1e-8,
                    "{lo} {hi}"
                );
            }
        }
    }

    #[test]
    fn a_piece_past_the_band_narrower_than_the_tolerance_joins_it() {
        // PF3261: the rim 7e-10 past the band: the whole cap is one place with the face.
        assert!(matches!(
            cap(-3e-6, 1e-4, 0.07).solved(),
            Some(Intersection::Coincident(o)) if o.len() == 1
        ));
        // A piece 0.9 tol wide past the band joins it; 1.1 tol wide stays, past a line.
        let s = fmath::sin(1e-4);
        for (w, joins) in [(0.9, true), (1.1, false)] {
            let d = TOL + w * TOL * s - 0.07 * s;
            let got = cap(-d, 1e-4, 0.07).solved();
            match got {
                Some(Intersection::Coincident(_)) => assert!(joins, "{w}"),
                Some(Intersection::Mixed { curves, .. }) => {
                    assert!(!joins && curves.len() == 1, "{w}");
                }
                other => panic!("{w}: {other:?}"),
            }
        }
    }

    /// [`super::Band::of`] for the face `z = 0` over `[-2, 2]^2` and the square of [`cap`] of
    /// half-width `h` (face first), the square read by `rims` where given.
    fn band_with(d: f64, t: f64, h: f64, rims: crate::analytic::Rims) -> Option<super::Band> {
        let Surface::Plane(face) = plane([0.0; 3], [0.0, 0.0, 1.0]) else {
            unreachable!()
        };
        let Surface::Plane(tilted) = plane([0.0, 0.0, d], [0.0, fmath::sin(t), fmath::cos(t)])
        else {
            unreachable!()
        };
        super::Band::of((&face, &square(2.0)), (&tilted, &square(h)), TOL, rims)
    }

    /// The rims of the face (its box, solid along `z` where `face_up`) and of a disc of radius
    /// `r` on [`cap`]'s square at height `d` tilted `t` (its heights over the face
    /// `d -+ r sin t`, solid along its own z where `cap_up`).
    fn rims(d: f64, t: f64, r: f64, face_up: bool, cap_up: bool) -> crate::analytic::Rims {
        let s = fmath::sin(t);
        // The face's box over the tilted plane: its heights are the box's, as read there.
        let reach = 2.0 * (2.0_f64).sqrt() * s + d.abs();
        crate::analytic::Rims([
            Some(crate::analytic::Rim {
                heights: [-reach, reach],
                solid_along_z: face_up,
                within: false,
            }),
            Some(crate::analytic::Rim {
                heights: [d - r * s, d + r * s],
                solid_along_z: cap_up,
                within: true,
            }),
        ])
    }

    #[test]
    fn a_disc_read_by_its_rim_crosses_where_its_box_would_not() {
        // cap-review-4 FIX 3: the square of half-width 0.1 (a turned disc's box, the disc
        // r 0.07) at height 8e-6 tilted 1e-4: over the box the gap runs -2e-6 to 1.8e-5, a
        // crossing with one side within the tolerance, a band; over the disc 1e-6 to 1.5e-5,
        // no crossing, no band.
        let (d, t) = (8e-6, 1e-4);
        assert!(band_with(d, t, 0.1, crate::analytic::Rims::default()).is_some());
        assert!(band_with(d, t, 0.1, rims(d, t, 0.07, false, true)).is_none());
    }

    #[test]
    fn a_band_only_where_one_face_is_held_in_the_other() {
        // cap-review-5 FIX 1, 2: the cap of `a_band_only_about_a_crossing_in_the_shared_region_and_a_side_within_twice_the_tolerance`
        // read by its rims: a band where the cap's region is held in the face's, none where
        // neither face is proved held in the other (a hole under the cap, a round rim across
        // it), whatever the boxes say.
        let (d, t) = (5e-6, 1e-4);
        let held = rims(d, t, 0.07, false, true);
        assert!(band_with(d, t, 0.07, held).is_some());
        let crate::analytic::Rims([face, cap]) = held;
        let loose = crate::analytic::Rims([
            face,
            cap.map(|r| crate::analytic::Rim { within: false, ..r }),
        ]);
        assert!(band_with(d, t, 0.07, loose).is_none());
    }

    #[test]
    fn a_narrow_piece_past_the_band_folds_only_where_it_is_a_gap() {
        // cap-review-4 FIX 1: the piece 0.9 tol wide past the band of
        // `a_piece_past_the_band_narrower_than_the_tolerance_joins_it` (on the side where the
        // face stands above the square) is folded where it is void in both operands, and is
        // no band where it is either's material: it stands at or above the resolution.
        let t = 1e-4;
        let s = fmath::sin(t);
        let d = -(TOL + 0.9 * TOL * s - 0.07 * s);
        let unknown = band_with(d, t, 0.07, crate::analytic::Rims::default());
        assert!(unknown.is_some_and(|b| b.sides.is_empty()));
        // A gap: the face's material above it, the square's below it (each away from the
        // other where the face stands above the square).
        let gap = band_with(d, t, 0.07, rims(d, t, 0.07, true, false));
        assert!(gap.is_some_and(|b| b.sides.is_empty()));
        // A lump (a block's top over a pin's cap): the face's material below, the square's
        // above; or either one's material alone between them.
        for (face_up, cap_up) in [(false, true), (false, false), (true, true)] {
            assert!(band_with(d, t, 0.07, rims(d, t, 0.07, face_up, cap_up)).is_none());
        }
    }

    #[test]
    fn a_rim_crossing_inside_the_band_is_in_it_and_a_square_one_is_not() {
        // Edge-level R2 for planes: where the cap's rim crosses the face inside the band,
        // no contact is made there ([`crate::analytic::in_band`], the band's own decision).
        let tol = Length::from_mm(TOL);
        let t: f64 = 1e-4;
        let (s, c) = fmath::sin_cos(t);
        let face = plane([0.0; 3], [0.0, 0.0, 1.0]);
        let cap = plane([0.0, 0.0, 5e-6], [0.0, s, c]);
        // The cap's point at gap 0 to the face: `5e-6 - v sin t = 0` in its uv (its v runs
        // along `(0, cos t, -sin t)`).
        let v = 5e-6 / s;
        let on = Point3::new(0.0, v * c, 5e-6 - v * s);
        let rim = Point3::new(0.07 * fmath::cos(0.3), on.y, on.z);
        let cap_box = square(0.07);
        for p in [on, rim] {
            assert!(crate::analytic::in_band(
                (&cap, &cap_box),
                (&face, &square(2.0)),
                p,
                tol,
                tol,
                crate::analytic::Rims::default()
            ));
            assert!(crate::analytic::in_band(
                (&face, &square(2.0)),
                (&cap, &cap_box),
                p,
                tol,
                tol,
                crate::analytic::Rims::default()
            ));
        }
        // Past the band: the cap's point 1.1e-5 off the face is in no band.
        let far = -0.06;
        let off = Point3::new(0.0, far * c, 5e-6 - far * s);
        assert!(!crate::analytic::in_band(
            (&cap, &cap_box),
            (&face, &square(2.0)),
            off,
            tol,
            tol,
            crate::analytic::Rims::default()
        ));
        // A square crossing has no band.
        let wall = plane([0.5, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let p = Point3::new(0.5, 0.0, 0.0);
        assert!(!crate::analytic::in_band(
            (&face, &square(2.0)),
            (&wall, &square(1.0)),
            p,
            tol,
            tol,
            crate::analytic::Rims::default()
        ));
    }
}
