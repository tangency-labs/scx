// Written for solidcorex. Apache-2.0.
//! An edge along one spindle's meridian against another spindle (rows PF7135, PF7136).

#![allow(clippy::unwrap_used, clippy::panic)]
#![allow(clippy::disallowed_methods)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::TorusPart;

use super::*;

const BIG: f64 = 91.0 / 6.0;
const SMALL: f64 = 109.0 / 6.0;

/// The spindle about the axis `lean` radians from z towards x, turned `turn` about z.
fn torus(lean: f64, turn: f64) -> SpindleTorus {
    SpindleTorus {
        origin: Point3::ORIGIN,
        axis: Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos()),
        major: BIG,
        minor: SMALL,
        part: TorusPart::Lemon,
        within: 0.0,
    }
}

/// The same arc as [`seam`]'s, as one rational quadratic span over `[0, 1]`: what a revolution's
/// seam is written as.
fn written(c: &Circle, over: Extent1d) -> Curve {
    written_on(c, over, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
}

/// [`written`]'s controls and weights on `knots`.
fn written_on(c: &Circle, over: Extent1d, knots: [f64; 6]) -> Curve {
    let half = 0.5 * over.length();
    let (a, b) = (c.point(over.min()), c.point(over.max()));
    let o = c.frame().origin();
    let mid = o + (c.point(over.mid()) - o) * (1.0 / half.cos());
    let kv = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
    let points = [a, mid, b].map(|p| [p.x, p.y, p.z]).to_vec();
    let weights = vec![1.0, half.cos(), 1.0];
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(kv, points, Some(weights)).unwrap(),
    ))
}

/// The meridian of `torus(lean, 0)` on the side of x, from the lower apex to the upper.
fn seam(lean: f64) -> (Circle, Extent1d) {
    let out = Vec3::new(lean.cos(), 0.0, -lean.sin());
    let up = Vec3::new(lean.sin(), 0.0, lean.cos());
    let at = Point3::ORIGIN - out * BIG;
    let frame = Frame::new(at, out.cross(up), out).unwrap();
    let h = (10.0 / SMALL).asin();
    let c = Circle::new(frame, Length::from_mm(SMALL), Sense::Forward).unwrap();
    (c, Extent1d::new(-h, h).unwrap())
}

/// Two equal spindles meet in the planes of the points as far along either axis, or as far along
/// one as the other backwards: `x . (a - b) = 0` and `x . (a + b) = 0`. The first's seam crosses
/// the first plane beside an apex and the second by the widest circle, however small the lean: at 0.00045 mm the second crossing is 1.15e-4 mm off the widest circle, where
/// the two are within the coincidence over 0.2 mm either way.
#[test]
fn a_seam_crosses_a_leaning_copy_where_the_planes_say() {
    for tilt in [2.5 * std::f64::consts::PI, 1.0, 0.1, 0.045, 0.005, 0.000_45] {
        let lean = tilt / 10.0;
        let (a, b) = (torus(lean, 0.0), torus(lean, std::f64::consts::FRAC_PI_4));
        let (c, over) = seam(lean);
        let pair = SpindlePair::new([a, b], [0.0; 2]).unwrap();
        let got = pair
            .meridian_crossings(&Curve::Circle(c), over, 1e-5, Proofs::Sample)
            .unwrap_or_else(|| panic!("tilt {tilt}: not decided"));
        // The same places on the arc written as a NURBS curve, whole and over a stretch of it.
        let n = written(&c, over);
        for to in [1.0, 0.75] {
            let half = Extent1d::new(0.0, to).unwrap();
            let on = pair
                .meridian_crossings(&n, half, 1e-5, Proofs::Sample)
                .unwrap_or_else(|| panic!("tilt {tilt}: not decided on the curve to {to}"));
            let on: Vec<_> = on.iter().map(|t| n.point(*t)).collect();
            assert_eq!(on.len(), got.len(), "tilt {tilt} to {to}");
            for (p, t) in on.iter().zip(&got) {
                assert!((*p - c.point(*t)).length() <= 2e-7, "tilt {tilt} to {to}");
            }
        }
        // The zeros of both planes along the arc, by bisection.
        let mut want = Vec::new();
        for n in [a.axis - b.axis, a.axis + b.axis] {
            let g = |t: f64| (c.point(t) - Point3::ORIGIN).dot(n);
            let (mut lo, mut hi) = (over.min(), over.max());
            if (g(lo) > 0.0) == (g(hi) > 0.0) {
                // One plane may be crossed twice: split at the middle.
                for [x, y] in [[lo, 0.0], [0.0, hi]] {
                    if (g(x) > 0.0) != (g(y) > 0.0) {
                        want.push(bisect(&g, x, y));
                    }
                }
                continue;
            }
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if (g(m) > 0.0) == (g(hi) > 0.0) {
                    hi = m;
                } else {
                    lo = m;
                }
            }
            want.push(0.5 * (lo + hi));
        }
        want.sort_by(f64::total_cmp);
        assert_eq!(
            got.len(),
            want.len(),
            "tilt {tilt}: {got:?} against {want:?}"
        );
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g - w).abs() * SMALL <= 2e-7,
                "tilt {tilt}: {g} against {w}"
            );
        }
    }
}

fn bisect(g: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if (g(m) > 0.0) == (g(hi) > 0.0) {
            hi = m;
        } else {
            lo = m;
        }
    }
    0.5 * (lo + hi)
}

/// A seam that runs along the other surface, or touches it, is not decided by the form.
#[test]
fn a_seam_along_the_other_part_is_left_undecided() {
    let (c, over) = seam(0.0);
    let c = Curve::Circle(c);
    // Leant in the seam's own plane, the two sections there are two arcs: they cross by the widest
    // circle and beside the upper apex.
    let same = SpindlePair::new([torus(0.0, 0.0), torus(1e-3, 0.0)], [0.0; 2]).unwrap();
    let crossed = same.meridian_crossings(&c, over, 1e-5, Proofs::Sample);
    assert!(crossed.is_some_and(|x| x.len() == 2));
    // An end of the seam within the coincidence of the other part.
    let near = SpindlePair::new([torus(0.0, 0.0), torus(1e-7, 0.0)], [0.0; 2]).unwrap();
    assert_eq!(
        near.meridian_crossings(&c, over, 1e-5, Proofs::Sample),
        None
    );
}

/// Under Prove, a seam `off` beside a point where two spindles square to each other touch crosses the
/// other twice, where it stands as far along the one axis as along the other. Between the two it is
/// never more than 1.4e-9 to 9e-6 mm from it. Among the pairs are some whose axes' rounding leaves
/// the touches off the form, which the sampled arm moves onto them.
#[test]
fn a_seam_beside_a_touch_is_proved_to_cross_twice() {
    let h = (10.0 / SMALL).asin();
    let over = Extent1d::new(-h, h).unwrap();
    let ring = SMALL - BIG;
    let mut moved = 0;
    for lean in [0.0, 0.3, 0.7, 1.1] {
        let tori = [0.0, std::f64::consts::FRAC_PI_2].map(|by| SpindleTorus {
            within: 4e-15,
            ..torus(lean + by, 0.0)
        });
        let pair = SpindlePair::new(tori, [0.0; 2]).unwrap();
        moved += usize::from(Difference::with_nodes(&pair) != Difference::of(&pair));
        for off in [1e-4, 8.7e-4, 8e-3] {
            let up = tori[0].axis;
            let turn: f64 = off / ring;
            let out = Vec3::Y * turn.cos() + up.cross(Vec3::Y) * turn.sin();
            let frame = Frame::new(Point3::ORIGIN - out * BIG, out.cross(up), out).unwrap();
            let c = Circle::new(frame, Length::from_mm(SMALL), Sense::Forward).unwrap();
            // The height at which the seam is as far along the other axis.
            let want = (0..50).fold(0.0, |z: f64, _| {
                ((SMALL * SMALL - z * z).sqrt() - BIG) * turn.sin()
            });
            for curve in [Curve::Circle(c), written(&c, over)] {
                let over = match &curve {
                    Curve::Circle(_) => over,
                    _ => Extent1d::new(0.0, 1.0).unwrap(),
                };
                let got = pair
                    .meridian_crossings(&curve, over, 1e-5, Proofs::Prove)
                    .unwrap_or_else(|| panic!("{lean} {off}: not proved"));
                let z = |t: &f64| (curve.point(*t) - Point3::ORIGIN).dot(up);
                let at: Vec<f64> = got.iter().map(z).collect();
                let [lo, hi] = at[..] else {
                    panic!("{lean} {off}: {at:?}");
                };
                assert!((lo + want).abs() <= 2e-6, "{lean} {off}: {lo} {want}");
                assert!((hi - want).abs() <= 2e-6, "{lean} {off}: {hi} {want}");
            }
        }
    }
    assert!(moved > 0, "no pair's nodes were moved");
}

/// The same seam against a second spindle recorded no nearer its torus than the dip is deep is not
/// proved to cross it.
#[test]
fn a_dip_no_deeper_than_the_record_is_not_proved() {
    let h = (10.0 / SMALL).asin();
    let turn = 8.7e-4 / (SMALL - BIG);
    let out = Vec3::Y * turn.cos() + Vec3::Z.cross(Vec3::Y) * turn.sin();
    let frame = Frame::new(Point3::ORIGIN - out * BIG, out.cross(Vec3::Z), out).unwrap();
    let c = Circle::new(frame, Length::from_mm(SMALL), Sense::Forward).unwrap();
    let mut other = torus(std::f64::consts::FRAC_PI_2, 0.0);
    let at = |within: f64, other: &mut SpindleTorus| {
        other.within = within;
        let over = Extent1d::new(-h, h).unwrap();
        SpindlePair::new([torus(0.0, 0.0), *other], [0.0; 2])
            .unwrap()
            .meridian_crossings(&Curve::Circle(c), over, 1e-5, Proofs::Prove)
    };
    assert_eq!(at(1e-15, &mut other).map(|x| x.len()), Some(2));
    assert_eq!(at(1e-6, &mut other), None);
}

/// The seam that crosses the leaning copy twice, written on other knots: two apart in the last place,
/// it has no parameter between its ends to name a crossing by; unclamped, its points are not the
/// controls of its span. Neither is decided. Its own knots a mile along still name the places.
#[test]
fn a_seam_whose_parameters_do_not_name_its_places_is_left_undecided() {
    let (a, b) = (torus(0.1, 0.0), torus(0.1, std::f64::consts::FRAC_PI_4));
    let (c, over) = seam(0.1);
    let pair = SpindlePair::new([a, b], [0.0; 2]).unwrap();
    let last = 1.0 + f64::EPSILON;
    for (knots, found) in [
        ([0.0, 0.0, 0.0, 1.0, 1.0, 1.0], Some(2)),
        ([1.0, 1.0, 1.0, last, last, last], None),
        ([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0], None),
        ([1e6, 1e6, 1e6, 1e6 + 1.0, 1e6 + 1.0, 1e6 + 1.0], Some(2)),
        ([1e12, 1e12, 1e12, 1e12 + 1.0, 1e12 + 1.0, 1e12 + 1.0], None),
    ] {
        let n = written_on(&c, over, knots);
        let on = Extent1d::new(knots[2], knots[3]).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = pair.meridian_crossings(&n, on, 1e-5, proofs);
            assert_eq!(got.map(|x| x.len()), found, "{knots:?} {proofs:?}");
        }
    }
}

/// The same seam as a circle's arc some turns on: an angle's last place grows with the turns, and
/// the crossings are given while it still names their places.
#[test]
fn a_seam_many_turns_on_is_given_while_its_angle_names_the_places() {
    let (a, b) = (torus(0.1, 0.0), torus(0.1, std::f64::consts::FRAC_PI_4));
    let (c, over) = seam(0.1);
    let pair = SpindlePair::new([a, b], [0.0; 2]).unwrap();
    let curve = Curve::Circle(c);
    let at = |turns: f64| {
        let by = turns * std::f64::consts::TAU;
        let on = Extent1d::new(over.min() + by, over.max() + by).unwrap();
        pair.meridian_crossings(&curve, on, 1e-5, Proofs::Prove)
    };
    let home = at(0.0).unwrap();
    let far = at(1000.0).unwrap();
    assert_eq!((home.len(), far.len()), (2, 2));
    for (x, y) in home.iter().zip(&far) {
        assert!((c.point(*x) - c.point(*y)).length() <= 2e-7);
    }
    // the last place of the angle there is 1.2e-4 radians, 2 microns of the arc
    assert_eq!(at(1e11), None);
}
