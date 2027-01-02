// Written for solidcorex. Apache-2.0.
//! A face on a cone that is its cylinder within the resolution read as that cylinder (the pin's
//! `topology::swept::round_cone` and `support_bound`, #33979, which take the file's own accuracy
//! for the limit and so read a shallow cone of a coarse file as a cylinder, #4145): a writer that rounds an
//! axis-aligned face writes a semi-angle a rounding error from zero (3.49e-14 rad in a
//! leadscrew file, 6.9e-13 in SolidCraft's own export), a cone whose apex lies 1e14 mm away.
//!
//! The reading is decided up front from the face's bound, before the face is built. The
//! cylinder is the pin's: the cone's circle at its datum, the plane across its axis where the
//! file writes its radius ([`crate::geom::cone_datum`], carried through offsets and replicas
//! as the pin carries the placement), on the cone's own axis frame. At height `h` along the
//! frame's `z` the cone's radius is `r + s h`, `s` its slope signed by its sense (its `v` runs
//! along `z` turned by the sense), so over a face lying clear of the apex its distance from
//! that cylinder is largest at the face's least or greatest height: each bound curve's
//! heights along the axis, enclosed outward from the curve's own data relative to the cone's
//! origin (never from world points, whose rounded coordinates far from the world's origin lose
//! the height before the subtraction). The recorded deviation bounds it outwards, with the
//! rounding of the stored radius, added to any deviation of the cone from the written surface.
//!
//! A face clear of the apex is one whose loops winding round the axis pair into bands: the
//! loops' turns about the axis are resolved from their edges' Bezier pieces
//! ([`crate::assemble::Assembler::turns_about`]), never sampled; the winding loops (rims),
//! sorted along the axis, lie apart and come in pairs run opposite ways round it, and a loop
//! that winds nothing (a window, or a face's own outline) bounds no cap. A bounded region of
//! one nappe whose rims are even in number excludes the apex: the regions between rims
//! alternate, the one past the last rim away from the apex is unbounded, so the one holding
//! the apex is the face's only for an odd count (a cap, with or without windows in it). Any
//! other layout, a turn not resolved, a curve with no enclosed heights, or a face reaching
//! the apex keeps the cone (the pin reads one loop that winds as a cap and takes any face of two or
//! more loops as a band, so a window in a cap passes there: this reads it as the cap it is).

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder};

/// One loop of a face's bound.
#[derive(Debug, Default, Clone)]
pub(crate) struct LoopBound<'a> {
    /// Each use's curve and its interval on it; `None` where a use's curve is missing.
    pub curves: Option<Vec<(&'a Curve, Extent1d)>>,
    /// The whole turns the loop makes round the cone's axis; `None` where not resolved.
    pub turns: Option<i32>,
}

/// A face's bound as the cone reading needs it (the pin's `swept::Extent`, its walks replaced
/// by each loop's resolved turns).
#[derive(Debug, Default, Clone)]
pub(crate) struct FaceBound<'a> {
    /// The face's loops of edges.
    pub loops: Vec<LoopBound<'a>>,
    /// The points of its vertex-only bounds; `None` where one is missing.
    pub points: Option<Vec<Point3>>,
}

/// The cylinder of `cone`'s frame and its radius at the plane across its axis through `datum`,
/// where the face `bound` holds lies within `within` (mm) of it, together with `before`, the
/// cone's own deviation from the written surface; with the deviation bound of the two. `None`
/// where it does not, where the face is not proved clear of the apex (module notes), or where
/// the cone's radius at the datum or over the face is not positive. The cylinder's sense is
/// the cone's: both normals point the same way along the radial on the face's side.
pub(crate) fn cylinder(
    cone: &Cone,
    datum: Point3,
    bound: &FaceBound<'_>,
    before: f64,
    within: f64,
) -> Option<(Cylinder, f64)> {
    let frame = *cone.frame();
    let (o, k) = (frame.origin(), frame.z().as_vec());
    // The radius at height `h` along `k` is `r + s h`.
    let (r, s) = (cone.radius().mm(), cone.slope() * cone.sense().sign());
    // The face's heights, each enclosed outward relative to the origin ([`heights`]).
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut rims: Vec<([f64; 2], i32)> = Vec::new();
    for l in &bound.loops {
        let (curves, turns) = (l.curves.as_ref()?, l.turns?);
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for &(c, over) in curves {
            let [x, y] = heights(c, over, o, k)?;
            (a, b) = (a.min(x), b.max(y));
        }
        (lo, hi) = (lo.min(a), hi.max(b));
        match turns {
            0 => {}
            1 | -1 => rims.push(([a, b], turns)),
            _ => return None,
        }
    }
    for &p in bound.points.as_ref()? {
        let [x, y] = spread(along(p, o, k), 0.0);
        (lo, hi) = (lo.min(x), hi.max(y));
    }
    if !(lo <= hi && lo.is_finite() && hi.is_finite()) {
        return None;
    }
    // The rims pair into bands: apart along the axis and run opposite ways round it in pairs.
    rims.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
    if !rims.len().is_multiple_of(2)
        || rims
            .windows(2)
            .any(|w| matches!(w, [x, y] if x.0[1] >= y.0[0]))
        || rims.chunks(2).any(|p| matches!(p, [x, y] if x.1 == y.1))
    {
        return None;
    }
    let radius = r + s * along(datum, o, k).0;
    // Rounding: each radius `r + s h` at the enclosed heights and its difference from
    // `radius` (three operations on their magnitudes); the heights are already outward.
    let reach = lo.abs().max(hi.abs());
    let rounding = gamma(3) * (r + s.abs() * reach + radius.abs());
    let (at_lo, at_hi) = (r + s * lo, r + s * hi);
    // Clear of the apex: the cone's radius keeps one sign over the face, past rounding.
    if !(radius > 0.0 && at_lo.min(at_hi) > rounding) {
        return None;
    }
    let taper = (at_lo - radius).abs().max((at_hi - radius).abs());
    // The sum of four terms, rounded outward.
    let deviation = (before + taper + rounding) * (1.0 + gamma(4));
    if !(deviation <= within) {
        return None;
    }
    let cyl = Cylinder::new(frame, Length::from_mm(radius), cone.sense()).ok()?;
    Some((cyl, deviation))
}

/// `(p - o) . k` and a bound on its rounding: the three differences (each within a unit of
/// its own magnitude) and the dot product, `gamma(4)` of the sum of the terms' magnitudes.
/// Relative to the origin, so a point far from the world's origin keeps its height to the
/// rounding of its distance from the cone's, not of its own coordinates.
fn along(p: Point3, o: Point3, k: Vec3) -> (f64, f64) {
    let d = p - o;
    (d.dot(k), gamma(4) * magnitude(d, k))
}

/// The sum of the magnitudes of `v . k`'s terms.
fn magnitude(v: Vec3, k: Vec3) -> f64 {
    (v.x * k.x).abs() + (v.y * k.y).abs() + (v.z * k.z).abs()
}

/// An upper bound on `|v . k|`: its value and its dot product's rounding.
fn reach_along(v: Vec3, k: Vec3) -> f64 {
    (v.dot(k).abs() + gamma(3) * magnitude(v, k)) * (1.0 + f64::EPSILON)
}

/// The heights `centre +- (err + amp)`, rounded outward: the two sums and the centre's own
/// rounding there.
fn spread((centre, err): (f64, f64), amp: f64) -> [f64; 2] {
    let w = (err + amp) * (1.0 + gamma(2)) + gamma(2) * centre.abs();
    [centre - w, centre + w]
}

/// The heights along `k` over the origin `o` that curve `c` reaches over `over`, enclosed
/// outward from the curve's own data relative to `o` (the pin's `support_bound`): a line's
/// two ends, `(a - o) . k + t (d . k)`; a circle's or an ellipse's centre's height and its
/// whole in-plane spread about `k` (`r |(x . k, y . k)|`, each semi-axis on its own direction),
/// which holds any arc of it; a NURBS curve's control points' (the curve in their hull), over
/// an interval within its knots' domain and with every weight positive. `None` for any other
/// curve, an interval past a NURBS curve's domain or a weight not positive: no bound, and the
/// cone is kept, as the pin's `f64::MAX`.
fn heights(c: &Curve, over: Extent1d, o: Point3, k: Vec3) -> Option<[f64; 2]> {
    let join = |[a, b]: [f64; 2], [x, y]: [f64; 2]| [a.min(x), b.max(y)];
    let r = match c {
        Curve::Line(l) => {
            let (h, e) = along(l.origin(), o, k);
            let d = l.direction();
            let (m, em) = (d.dot(k), gamma(3) * magnitude(d, k));
            let end = |t: f64| {
                let ht = m * t;
                let err = e + t.abs() * em + gamma(2) * (h.abs() + ht.abs());
                spread((h + ht, err), 0.0)
            };
            join(end(over.min()), end(over.max()))
        }
        Curve::Circle(ci) => {
            let f = ci.frame();
            let (x, y) = (
                reach_along(f.x().as_vec(), k),
                reach_along(f.y().as_vec(), k),
            );
            let amp = ci.radius().mm() * fmath::hypot(x, y) * (1.0 + gamma(3));
            spread(along(f.origin(), o, k), amp)
        }
        Curve::Ellipse(el) => {
            let f = el.frame();
            let x = el.semi_x().mm() * reach_along(f.x().as_vec(), k);
            let y = el.semi_y().mm() * reach_along(f.y().as_vec(), k);
            let amp = fmath::hypot(x, y) * (1.0 + gamma(3));
            spread(along(f.origin(), o, k), amp)
        }
        Curve::Nurbs(n) => {
            let d = n.domain();
            if !(d.min() <= over.min() && over.max() <= d.max()) {
                return None;
            }
            if n.weights()
                .is_some_and(|w| w.iter().any(|&w| !(w > 0.0 && w.is_finite())))
            {
                return None;
            }
            let mut r = [f64::INFINITY, f64::NEG_INFINITY];
            for p in n.points() {
                r = join(r, spread(along(Point3::new(p[0], p[1], p[2]), o, k), 0.0));
            }
            r
        }
        _ => return None,
    };
    (r[0] <= r[1] && r[0].is_finite() && r[1].is_finite()).then_some(r)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use std::f64::consts::TAU;
    use std::sync::Arc;

    use scx_curve::{Circle, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::eft::{two_prod, two_sum};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Accuracy;
    use scx_num::vector3d::Vec3;
    use scx_p21::part42::geom::{self, Logical, Placement};
    use scx_surface::Surface;

    use super::*;
    use crate::geom::{Recognize, face_surface};

    const WORLD: Placement = Placement {
        origin: [0.0, 0.0, 0.0],
        axis: None,
        ref_direction: None,
    };

    fn cone(radius: f64, semi_angle: f64) -> geom::Surface {
        geom::Surface::Cone {
            position: WORLD,
            radius,
            semi_angle,
        }
    }

    /// `s` as a face bounded by `bound` reads it in a file accurate to 1e-3 mm (the pin's default
    /// tolerance): as its cylinder within 1e-5 all the same.
    fn read(s: &geom::Surface, bound: &FaceBound<'_>) -> Surface {
        let mut budget = Budget::unlimited();
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut budget,
            stop: &Stop::new(),
        };
        face_surface(
            s,
            &mut rec,
            &[],
            None,
            crate::geom::Replicas::InTheirUnits,
            |_| bound.clone(),
        )
        .unwrap()
        .0
    }

    fn points(points: Vec<Point3>) -> FaceBound<'static> {
        FaceBound {
            loops: Vec::new(),
            points: Some(points),
        }
    }

    /// The `us` x `vs` grid of the cone's points (the pin's `same_surface` extent).
    fn grid(radius: f64, semi_angle: f64, us: (f64, f64), vs: (f64, f64)) -> FaceBound<'static> {
        let mut p = Vec::new();
        for i in 0..=4 {
            for j in 0..=4 {
                let u = us.0 + (us.1 - us.0) * f64::from(i) / 4.0;
                let v = vs.0 + (vs.1 - vs.0) * f64::from(j) / 4.0;
                let r = radius + v * fmath::tan(semi_angle);
                p.push(Point3::new(r * fmath::cos(u), r * fmath::sin(u), v));
            }
        }
        points(p)
    }

    fn is_cylinder(s: &Surface, radius: f64) -> bool {
        matches!(s, Surface::Cylinder(c) if c.radius().mm() == radius)
    }

    /// The pin's `a_cone_rounding_error_from_a_cylinder_reads_as_the_cylinder_it_is` (#33823):
    /// a cone whose semi-angle is a rounding error from zero is read as the cylinder of its
    /// frame and radius, a cone whose taper over the face passes the accuracy is kept.
    #[test]
    fn a_cone_rounding_error_from_a_cylinder_reads_as_the_cylinder_it_is() {
        // 3.49e-14 rad (the issue's face): over 5 mm of height the taper is 1.7e-13 mm.
        for a in [3.49e-14, -3.49e-14] {
            let s = read(&cone(5.0, a), &grid(5.0, a, (0.0, TAU), (0.0, 5.0)));
            assert!(is_cylinder(&s, 5.0), "{a}: {s:?}");
        }
        // 0.3 rad over 1 mm is 0.31 mm, far past the accuracy: the cone.
        let s = read(&cone(5.0, 0.3), &grid(5.0, 0.3, (0.0, TAU), (0.0, 1.0)));
        assert!(matches!(s, Surface::Cone(_)), "{s:?}");
        // At the edge: a taper of half of 1e-5 over the face's 10 mm reads as the cylinder,
        // twice it is kept, and so is one of half of what the file is accurate to (#4145).
        let bound = points(vec![
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 10.0),
        ]);
        for (a, want) in [(0.5e-6, true), (2e-6, false), (0.5e-4, false)] {
            let s = read(&cone(5.0, a), &bound);
            assert_eq!(is_cylinder(&s, 5.0), want, "{a}: {s:?}");
        }
    }

    /// The deviation is measured from the cone's circle at its datum, the pin's: a cone
    /// written at z 0 over a face at z 100..101 is 1.01e-4 mm from that circle at tan a 1e-6,
    /// past 1e-5, and kept, though its own taper over the face is 1e-6 (PF5836-1).
    #[test]
    fn a_cone_is_measured_from_its_written_datum() {
        let a = fmath::atan(1e-6);
        let bound = points(vec![
            Point3::new(5.0001, 0.0, 100.0),
            Point3::new(5.000_101, 0.0, 101.0),
        ]);
        let s = read(&cone(5.0, a), &bound);
        assert!(matches!(s, Surface::Cone(_)), "{s:?}");
    }

    /// The reading's distance bound is the face's largest distance from the cylinder, `|s h|`
    /// from the datum, rounded outwards by a few units in the last place; the cylinder keeps
    /// the cone's frame, radius and sense. The slope is signed by the sense: a reversed cone's
    /// `v` runs down its frame's `z`.
    #[test]
    fn the_cylinder_is_the_cones_frame_and_radius_within_the_taper() {
        let frame = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let c = Cone::new(frame, Length::from_mm(5.0), 1e-5, Sense::Reversed).unwrap();
        let bound = points(vec![
            Point3::new(6.0, 2.0, -7.0),
            Point3::new(6.0, 2.0, 13.0),
        ]);
        let (cyl, dev) = cylinder(&c, frame.origin(), &bound, 0.0, 1e-3).unwrap();
        assert_eq!(*cyl.frame(), frame);
        assert_eq!(cyl.radius().mm(), 5.0);
        assert_eq!(cyl.sense(), Sense::Reversed);
        let taper = 10.0 * c.slope();
        assert!(dev >= taper && dev - taper <= 1e-13, "{dev}");
        assert!(cylinder(&c, frame.origin(), &bound, 0.0, taper).is_none());
        // An earlier deviation adds to it.
        let (_, more) = cylinder(&c, frame.origin(), &bound, 2e-4, 1e-3).unwrap();
        assert!(more > 2e-4 + taper, "{more}");
        assert!(cylinder(&c, frame.origin(), &bound, 1e-3 - taper, 1e-3).is_none());
        // A datum 2 mm down the frame's z is 2 mm up the cone's v: the radius there is
        // `5 + 2 tan`, and the face 10 mm either side of the origin is 12 mm from it at most.
        let datum = frame.origin() - Vec3::Z * 2.0;
        let (cyl, dev) = cylinder(&c, datum, &bound, 0.0, 1e-3).unwrap();
        assert_eq!(cyl.radius().mm(), 5.0 + 2.0 * c.slope());
        assert!(dev >= 12.0 * c.slope(), "{dev}");
    }

    /// t2's rounding case (zzGP): the recorded bound holds against the stored cylinder at the
    /// face's extremes computed in exact arithmetic (`fma` gives `s h` and the sums' errors
    /// exactly): a radius 5 cone of slope 1e-4 read from a datum 100 mm up its axis over the
    /// heights 100..101, the cylinder's radius 5.01 rounded.
    #[test]
    fn the_deviation_bounds_the_stored_cylinder_exactly() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let a = fmath::atan(1e-4);
        let c = Cone::new(frame, Length::from_mm(5.0), a, Sense::Forward).unwrap();
        let bound = points(vec![
            Point3::new(5.01, 0.0, 100.0),
            Point3::new(5.0101, 0.0, 101.0),
        ]);
        let (cyl, dev) = cylinder(&c, Point3::new(0.0, 0.0, 100.0), &bound, 0.0, 1e-3).unwrap();
        let stored = cyl.radius().mm();
        // `r + s h - stored`, exactly: `s h = p + e` and `r + p = q + f` (error-free), then
        // `q - stored` exact (Sterbenz), summed largest last.
        let exact = |h: f64| {
            let (p, e) = two_prod(c.slope(), h);
            let (q, f) = two_sum(5.0, p);
            ((q - stored) + (f + e)).abs()
        };
        for h in [100.0, 101.0] {
            assert!(exact(h) <= dev, "{h}: {} > {dev}", exact(h));
        }
    }

    /// The pin's `an_offset_cone_is_its_cylinder_only_once_composed`: an offset of a cone is
    /// read as its cylinder only once the offset has composed, at the written datum, where the
    /// pin's offset puts the radius `r + d / cos a` (scx's offset cone moves its origin; its
    /// radius at the datum is the pin's in real arithmetic, here within 1e-12). At tan a 0.0015
    /// the composed cone's own taper over the heights +-0.01 is 1.5e-5, past 1e-5: kept. t2's
    /// case (zzGP): an offset of 100 on radius 5 at tan a 0.0006 over the composed rims at
    /// +-0.01 is 6e-6 from its cylinder at the datum, and reads as it.
    #[test]
    fn an_offset_cone_is_its_cylinder_only_once_composed() {
        for (r, tan, want_cylinder) in [
            (1.0, 1e-4_f64, true),
            (1.0, 0.0015, false),
            (5.0, 6e-4, true),
        ] {
            let a = fmath::atan(tan);
            let composed = r + 100.0 / fmath::cos(a);
            let bound = points(vec![
                Point3::new(composed + 0.01 * tan, 0.0, 0.01),
                Point3::new(-(composed - 0.01 * tan), 0.0, -0.01),
            ]);
            let s = geom::Surface::Offset {
                basis: Arc::new(cone(r, a)),
                distance: 100.0,
                self_intersect: Logical::False,
            };
            let got = read(&s, &bound);
            // The composed cone's radius at height 0 (scx's offset moves its frame along the
            // normal; the pin's keeps the basis's).
            let at_zero = |c: &Cone| c.radius().mm() - c.frame().origin().z * c.slope();
            if want_cylinder {
                assert!(
                    matches!(&got, Surface::Cylinder(c)
                        if (c.radius().mm() - composed).abs() < 1e-12),
                    "{tan}: {got:?}"
                );
            } else {
                assert!(
                    matches!(&got, Surface::Cone(c)
                        if (at_zero(c) - composed).abs() < 1e-12
                            && (c.half_angle() - a).abs() < 1e-15),
                    "{tan}: {got:?}"
                );
            }
        }
    }

    fn one_loop(curves: Vec<(&Curve, Extent1d)>, turns: i32) -> LoopBound<'_> {
        LoopBound {
            curves: Some(curves),
            turns: Some(turns),
        }
    }

    /// The pin's `a_cone_is_kept_when_its_boundary_curve_rises_past_its_samples`: the reading
    /// takes each bound curve's height range, not only its samples. An oblique circle rises
    /// 0.3 / sqrt 2 above the origin, 2.12e-5 at the taper of 1e-4, past 1e-5, while
    /// the samples at heights +-0.01 alone read the cylinder. The line through the same samples
    /// is exact at its ends, and the cone reads as the cylinder.
    #[test]
    fn a_cone_is_kept_when_its_boundary_curve_rises_past_its_samples() {
        let a = fmath::atan(1e-4);
        let samples = vec![Point3::new(5.0, 0.0, 0.01), Point3::new(5.0, 0.0, -0.01)];
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let oblique = Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::new(0.0, -half, half), Vec3::X).unwrap(),
                Length::from_mm(0.3),
                Sense::Forward,
            )
            .unwrap(),
        );
        let bound = FaceBound {
            loops: vec![one_loop(
                vec![(&oblique, Extent1d::new(0.0, TAU).unwrap())],
                0,
            )],
            points: Some(samples.clone()),
        };
        let s = read(&cone(5.0, a), &bound);
        assert!(matches!(s, Surface::Cone(_)), "{s:?}");
        let line = Curve::Line(Line::new(samples[0], samples[1] - samples[0]).unwrap());
        let bound = FaceBound {
            loops: vec![one_loop(vec![(&line, Extent1d::new(0.0, 1.0).unwrap())], 0)],
            points: Some(samples),
        };
        let s = read(&cone(5.0, a), &bound);
        assert!(is_cylinder(&s, 5.0), "{s:?}");
    }

    /// The circle of the cone of radius 5 and slope `tan` at height `z`.
    fn rim(tan: f64, z: f64) -> Curve {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(5.0 + z * tan), Sense::Forward).unwrap())
    }

    /// The face is read as its cylinder only where its winding loops pair into bands (zzGP):
    /// the ordinary band of two rims run opposite ways, a band with a window, the split
    /// shaft's half wall (one loop winding nothing), and two bands of four rims read as the
    /// cylinder; a bare cap's one rim, t2's window in a cap (radius 5, tan a 1e-6, the rim at
    /// z 0 and a window z -1..-2 over angles 0..0.5, winding nothing: the cap still reaches
    /// the apex at z -5000000, 5 mm off the cylinder), two rims run the same way, rims that
    /// overlap along the axis, a loop winding twice, a turn not resolved and a missing curve
    /// keep the cone.
    #[test]
    fn a_cone_face_reads_as_a_cylinder_only_where_its_rims_pair_into_bands() {
        let tan = 1e-6;
        let s = cone(5.0, fmath::atan(tan));
        let whole = Extent1d::new(0.0, TAU).unwrap();
        let wedge = Extent1d::new(0.0, 0.5).unwrap();
        let (r0, r1, r2, r3) = (rim(tan, 0.0), rim(tan, 1.0), rim(tan, -1.0), rim(tan, -2.0));
        let (r4, r5, r6) = (rim(tan, 3.0), rim(tan, 4.0), rim(tan, -3.0));
        let ruling = |t: f64| {
            let at = |z: f64| {
                let r = 5.0 + z * tan;
                Point3::new(r * fmath::cos(t), r * fmath::sin(t), z)
            };
            Curve::Line(Line::new(at(-1.0), at(-2.0) - at(-1.0)).unwrap())
        };
        let (l0, l1) = (ruling(0.0), ruling(0.5));
        let line = Extent1d::new(0.0, 1.0).unwrap();
        let window = || {
            one_loop(
                vec![(&r2, wedge), (&l1, line), (&r3, wedge), (&l0, line)],
                0,
            )
        };
        let face = |loops: Vec<LoopBound<'_>>| {
            read(
                &s,
                &FaceBound {
                    loops,
                    points: Some(Vec::new()),
                },
            )
        };
        let reads_cylinder =
            |loops: Vec<LoopBound<'_>>| matches!(face(loops), Surface::Cylinder(_));
        // Bands.
        assert!(reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 1),
            one_loop(vec![(&r1, whole)], -1)
        ]));
        assert!(reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], -1),
            one_loop(vec![(&r6, whole)], 1),
            window(),
        ]));
        assert!(reads_cylinder(vec![one_loop(
            vec![(&r0, wedge), (&l1, line), (&r1, wedge), (&l0, line)],
            0
        )]));
        assert!(reads_cylinder(vec![
            one_loop(vec![(&r5, whole)], -1),
            one_loop(vec![(&r0, whole)], 1),
            one_loop(vec![(&r1, whole)], -1),
            one_loop(vec![(&r4, whole)], 1),
        ]));
        // Caps and ambiguous layouts.
        assert!(!reads_cylinder(vec![one_loop(vec![(&r0, whole)], 1)]));
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 1),
            window()
        ]));
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 1),
            one_loop(vec![(&r1, whole)], 1)
        ]));
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole), (&r1, wedge)], 1),
            one_loop(vec![(&r1, whole)], -1),
        ]));
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 2),
            one_loop(vec![(&r1, whole)], -2)
        ]));
        let unresolved = LoopBound {
            curves: Some(vec![(&r1, whole)]),
            turns: None,
        };
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 1),
            unresolved
        ]));
        let missing = LoopBound {
            curves: None,
            turns: Some(-1),
        };
        assert!(!reads_cylinder(vec![
            one_loop(vec![(&r0, whole)], 1),
            missing
        ]));
    }

    /// t2's translated band (zzGZ): a forward cone of radius 5 and tan a 0.0002000000002 on a
    /// frame tilted in the xz plane, its origin at z `far`, with rims at heights 0 and 5 run
    /// opposite ways. The taper over the band is 5 tan a = 0.001000000001 mm, past the
    /// accuracy, so the cone is kept: at `far` 0 and at 1e9, where each rim's world z keeps
    /// only 1.2e-7 of its height, with the frame's x either way round. The heights are
    /// enclosed from each circle's centre and axes relative to the cone's origin, never read
    /// back from its rounded world points.
    #[test]
    fn a_band_far_from_the_worlds_origin_keeps_its_taper() {
        let tan = 0.000_200_000_000_2;
        let k = Vec3::new(0.6, 0.0, 0.8);
        for far in [0.0, 1e9] {
            for x in [Vec3::new(-0.8, 0.0, 0.6), Vec3::new(0.8, 0.0, -0.6)] {
                let at =
                    |h: f64| Frame::new(Point3::new(0.6 * h, 0.0, far + 0.8 * h), k, x).unwrap();
                let c = Cone::new(
                    at(0.0),
                    Length::from_mm(5.0),
                    fmath::atan(tan),
                    Sense::Forward,
                )
                .unwrap();
                let circle = |h: f64| {
                    let r = Length::from_mm(5.0 + h * c.slope());
                    Curve::Circle(Circle::new(at(h), r, Sense::Forward).unwrap())
                };
                let (low, high) = (circle(0.0), circle(5.0));
                let whole = Extent1d::new(0.0, TAU).unwrap();
                let bound = FaceBound {
                    loops: vec![
                        one_loop(vec![(&low, whole)], 1),
                        one_loop(vec![(&high, whole)], -1),
                    ],
                    points: Some(Vec::new()),
                };
                let read = cylinder(&c, at(0.0).origin(), &bound, 0.0, 1e-3);
                assert!(read.is_none(), "{far} {x:?}: {read:?}");
                // Within an accuracy past the taper the band reads as its cylinder, its bound
                // at least the taper.
                let (_, dev) = cylinder(&c, at(0.0).origin(), &bound, 0.0, 2e-3).unwrap();
                assert!(dev >= 5.0 * c.slope(), "{far} {x:?}: {dev}");
            }
        }
    }
}
