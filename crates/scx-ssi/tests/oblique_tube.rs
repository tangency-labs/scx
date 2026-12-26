// Written for solidcorex. Apache-2.0.
//! PF8326: the wall of a tube of radius 1 along x whose end circle leans about z, against the
//! ball of radius 1 at that circle's centre. They meet in two great circles of the ball, the
//! end circle and its mirror image in the plane square to x, which cross where the wall
//! touches the ball, at `(20, 0, 1)` and `(20, 0, -1)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::analytic::Contact;
use scx_ssi::general::{CurveBound, intersect_crossing_under};
use scx_surface::{Plane, Sphere, Surface};

/// The wall: the ruled net between the circle in the plane of z and `(s, -c, 0)` and the same
/// circle 20 along x, over its whole domain; `v = 1` is the end on the ball.
fn wall(deg: f64) -> (Surface, Extent2d) {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let h = FRAC_1_SQRT_2;
    let ring = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, h),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, h),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, h),
        (1.0, 0.0, 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (p, q, w) in ring {
        for x in [0.0, 20.0] {
            points.push([x + q * s, -q * c, p]);
            weights.push(w);
        }
    }
    let ku = KnotVector::new(
        2,
        vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
    )
    .unwrap();
    let kv = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let n = NurbsSurface::new(
        ku,
        kv,
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    (
        Surface::from(n),
        Extent2d::from_bounds(0., 0., 1., 1.).unwrap(),
    )
}

/// The ball, its poles on the axis `pole`.
fn ball(pole: Vec3) -> (Surface, Extent2d) {
    let across = if pole.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(Point3::new(20.0, 0.0, 0.0), pole, across).unwrap();
    (
        Surface::Sphere(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap()),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// How far a point `p` from the centre lies from the nearer of the two circles.
fn off(p: Vec3, deg: f64) -> f64 {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let (one, two) = ((p.x * c + p.y * s).abs(), (p.x * c - p.y * s).abs());
    one.min(two).max((p.length() - 1.0).abs())
}

/// The answer is the end circle and the half of its mirror image on the wall, whatever the
/// ball's poles are, in either order and in both modes. Every branch ends where the wall touches the
/// ball, so each is bounded by its distance from both, reads as a crossing, and owes the proof that
/// it is one.
#[test]
fn an_oblique_wall_meets_the_ball_in_its_end_circle_and_half_the_mirrored_one() {
    let res = Resolution::default();
    let centre = Point3::new(20.0, 0.0, 0.0);
    let poles = [Vec3::Z, Vec3::X, Vec3::new(1.0, 2.0, 0.5)];
    for deg in [1.5, 2.0, 3.0, 5.0, 7.0, 10.0] {
        for pole in poles {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for ball_first in [false, true] {
                    let what = format!("{deg} {pole:?} {proofs:?} {ball_first}");
                    let ((w, we), (b, be)) = (wall(deg), ball(pole));
                    let ((p, pe), (q, qe)) = if ball_first {
                        ((&b, &be), (&w, &we))
                    } else {
                        ((&w, &we), (&b, &be))
                    };
                    let (t, _) = intersect_crossing_under(
                        p,
                        pe,
                        q,
                        qe,
                        [Accuracy::ZERO; 2],
                        [Length::ZERO; 2],
                        &[],
                        res,
                        res.approx(),
                        true,
                        proofs,
                        scx_ssi::general::SideReach::Half,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .settle_with(|_| ());
                    assert!(t.coincident.is_empty(), "{what}");
                    let debts: Vec<Owed> = t.debts().collect();
                    assert!(debts.contains(&Owed::RimCornerLeave), "{what}: {debts:?}");
                    assert!(
                        debts
                            .iter()
                            .all(|o| matches!(o, Owed::RimCornerLeave | Owed::ScxRetry)),
                        "{what}: {debts:?}"
                    );
                    // Any contact it names is one of the two places the wall touches the ball.
                    for x in &t.touches {
                        let at = x.point - centre;
                        assert!((at.z.abs() - 1.0).abs() < 1e-9, "{what}: {x:?}");
                    }
                    let mut length = 0.0;
                    for br in &t.branches {
                        let c = &br.certificate;
                        assert!(
                            matches!(c.curve, CurveBound::ToSurfaces(d) if d.mm() < 1e-5),
                            "{what}: {:?}",
                            c.curve
                        );
                        assert_eq!(br.contact(), Contact::Transversal, "{what}");
                        let (lo, hi) = br.curve.knot_vector().ends();
                        let c = Curve::Nurbs(br.curve.clone());
                        let at = |i: u32| c.point(lo + (hi - lo) * f64::from(i) / 1024.0) - centre;
                        for i in 0..1024 {
                            let (x, y) = (at(i), at(i + 1));
                            assert!(off(x, deg) < 1e-6, "{what}: {x:?}");
                            length += (y - x).length();
                        }
                    }
                    // 2 pi and pi of radius 1; the chords lose under 1e-5 of it.
                    assert!((length - 3.0 * PI).abs() < 1e-4, "{what}: {length}");
                }
            }
        }
    }
}

/// The net `(1024 s, 1024 t, gap + s (s + t))` over the unit square, and the plane `z = 0`. The
/// net's side `s = 0` is on the plane at `gap = 0`, and touches it at the origin; the other line
/// it meets it in, `s + t = 0`, has that point alone on the square. At any `gap > 0` they do not
/// meet at all. The plane's window starts at `y = low`.
fn graze(gap: f64, low: f64) -> [(Surface, Extent2d); 2] {
    let mut points = Vec::new();
    for (x, z) in [
        (0.0, [gap, gap]),
        (512.0, [gap, gap + 0.5]),
        (1024.0, [gap + 1.0, gap + 2.0]),
    ] {
        points.push([x, 0.0, z[0]]);
        points.push([x, 1024.0, z[1]]);
    }
    let ku = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let kv = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let n = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let unit = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    [
        (Surface::from(n), unit),
        (
            Surface::Plane(plane),
            Extent2d::from_bounds(-2048., low, 2048., 2048.).unwrap(),
        ),
    ]
}

/// The side of [`graze`]'s net is answered as near both surfaces, with the proof owed, whether
/// they meet along it (`gap = 0`), or not at all, by a gap within the rounding of the field:
/// nothing here tells the three apart, so none may claim a crossing within its bound. Nor may the
/// part of that side left where the plane's window cuts the corner off, at `y = 2^-16`: past it the
/// two still do not meet, on the square or on its net carried on.
#[test]
fn a_rim_a_rounding_off_the_other_surface_claims_no_crossing() {
    let res = Resolution::default();
    let gap = fmath::powi(2.0, -51);
    let cut = fmath::powi(2.0, -16);
    for (gap, low) in [(0.0, -2048.0), (gap, -2048.0), (-gap, -2048.0), (gap, cut)] {
        for (flip, proofs) in [
            (false, Proofs::Sample),
            (false, Proofs::Prove),
            (true, Proofs::Sample),
            (true, Proofs::Prove),
        ] {
            let what = format!("{gap:e} from {low:e} {flip} {proofs:?}");
            let mut pair = graze(gap, low);
            if flip {
                pair.reverse();
            }
            let [(p, pe), (q, qe)] = &pair;
            let (t, _) = intersect_crossing_under(
                p,
                pe,
                q,
                qe,
                [Accuracy::ZERO; 2],
                [Length::ZERO; 2],
                &[],
                res,
                res.approx(),
                true,
                proofs,
                scx_ssi::general::SideReach::Half,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .settle_with(|_| ());
            let [b] = &t.branches[..] else {
                panic!("{what}: {:?}", t.branches);
            };
            let CurveBound::ToSurfaces(far) = b.certificate.curve else {
                panic!("{what}: {:?}", b.certificate.curve);
            };
            assert!(far.mm() < res.approx().mm(), "{what}: {far:?}");
            assert_eq!(b.contact(), Contact::Transversal, "{what}");
            assert!(t.debts().any(|o| o == Owed::RimCornerLeave), "{what}");
        }
    }
}
