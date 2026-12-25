// Written for solidcorex. Apache-2.0.
//! Two walls that meet along a side of both and nowhere else (row PF8460): the nets of a
//! cylinder of radius 4 and of a cone on the same axis with the same circle at `z = 0`, the
//! cone's over half a turn. They meet on that circle, over the turn both cover.
//!
//! The box of the cone's middle quarter reaches the axis, where the gradient of the form
//! fitted to the cylinder vanishes, so no coincidence was proved of the piece and its side on
//! the cylinder was not read as a rim run: 6.283 mm of 12.566 were answered, with no debt but
//! the fitted form's.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Cylinder, Surface};

use super::super::{CurveBound, SsiError, Traced, intersect, intersect_sampled};

const R: f64 = 4.0;

/// How many chords a curve is measured by.
const CHORDS: i32 = 256;

/// The net of the cylinder (`lean` `None`) or of the cone of half-angle `lean` through the
/// circle of radius [`R`] at `z = 0`, turned by `deg` about z, over `u` in turns and `v` from 0
/// to `h`.
fn wall(lean: Option<f64>, deg: f64, u: [f64; 2], h: f64) -> (Surface, Extent2d) {
    let a = deg.to_radians();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    )
    .unwrap();
    let r = Length::from_mm(R);
    // A cylinder's `u` is an arc length, a cone's a turn.
    let (s, turn) = match lean {
        None => {
            let c = Cylinder::new(at, r, Sense::Forward).unwrap();
            (Surface::Cylinder(c), R * TAU)
        }
        Some(l) => {
            let c = Cone::new(at, r, l, Sense::Forward).unwrap();
            (Surface::Cone(c), 1.0)
        }
    };
    let e = Extent2d::from_bounds(u[0] * turn, 0.0, u[1] * turn, h).unwrap();
    let net = s.to_nurbs(&e).unwrap();
    (Surface::Nurbs(Arc::new(net)), e)
}

/// The cylinder of radius [`R`] about z, turned by `deg`.
fn cylinder(deg: f64) -> Surface {
    let a = deg.to_radians();
    let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
    Surface::Cylinder(Cylinder::new(at, Length::from_mm(R), Sense::Forward).unwrap())
}

/// The angle of a net's circle at `u` turns: a rational arc each quarter.
fn angle(u: f64) -> f64 {
    let q = (u * 4.0).floor();
    let t = u * 4.0 - q;
    let mid = 2.0 * FRAC_1_SQRT_2 * t * (1.0 - t);
    let (x, y) = ((1.0 - t) * (1.0 - t) + mid, mid + t * t);
    q * FRAC_PI_2 + fmath::atan2(y, x)
}

/// The length of the circle that two walls over the angles `a` and `b` share.
fn shared(a: [f64; 2], b: [f64; 2]) -> f64 {
    (-2..=2)
        .map(|n| {
            let by = f64::from(n) * TAU;
            R * (a[1].min(b[1] + by) - a[0].max(b[0] + by)).max(0.0)
        })
        .sum()
}

/// The length of `t`'s curves by chords, and the furthest a chord's end lies off the circle.
fn measured(t: &Traced) -> (f64, f64) {
    let (mut length, mut off) = (0.0, 0.0_f64);
    for b in &t.branches {
        let (lo, hi) = b.curve.knot_vector().ends();
        let at: Vec<Point3> = (0..=CHORDS)
            .map(|i| {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(CHORDS);
                Point3::from_array(b.curve.point(t, Approach::Above).unwrap())
            })
            .collect();
        length += (at.windows(2)).map(|p| (p[1] - p[0]).length()).sum::<f64>();
        off = at
            .iter()
            .map(|p| ((p.x * p.x + p.y * p.y).sqrt() - R).abs().max(p.z.abs()))
            .fold(off, f64::max);
    }
    (length, off)
}

/// Where two walls meet, by sampling or by proof, and what the answer owes.
fn met(
    sample: bool,
    (s, se): (&Surface, &Extent2d),
    (o, oe): (&Surface, &Extent2d),
) -> Result<(Traced, Option<Owed>), SsiError> {
    let res = Resolution::DEFAULT;
    let (acc, stop) = ([Accuracy::ZERO; 2], Stop::new());
    let mut budget = Budget::new(3_000_000);
    if sample {
        intersect_sampled(s, se, o, oe, acc, res, res.approx(), &mut budget, &stop)
    } else {
        let t = intersect(s, se, o, oe, acc, res, res.approx(), &mut budget, &stop)?;
        let owed = t.owed;
        Ok((t, owed))
    }
}

/// A quarter turn about z of the profile `r(z) = 4 + 5e-15 + 1e-7 z + z^2` over `z` from 0 to
/// 1, all of it outside the cylinder of radius 4 and beside it at `z = 0`.
fn flared() -> (Surface, Extent2d) {
    let r0 = R + 5e-15;
    assert!(r0 > R);
    let rows = [(r0, 0.0), (r0 + 5e-8, 0.5), (r0 + 1e-7 + 1.0, 1.0)];
    let turn = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let points = turn
        .iter()
        .flat_map(|&(x, y)| rows.map(|(r, z)| [r * x, r * y, z]))
        .collect();
    let weights = [1.0, FRAC_1_SQRT_2, 1.0]
        .iter()
        .flat_map(|&w| [w; 3])
        .collect();
    let weights = Net::new(3, 3, weights).unwrap();
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(kv(), kv(), Net::new(3, 3, points).unwrap(), Some(weights));
    (
        Surface::Nurbs(Arc::new(net.unwrap())),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// A wall whose side stands beside the cylinder by a rounding and leans off it from there never
/// meets it: no curve may claim a crossing, whatever else is answered (a contact, or a refusal
/// that says where).
#[test]
fn a_wall_beside_the_rim_by_a_rounding_claims_no_crossing() {
    let (net, wall_net) = (flared(), wall(None, 0.0, [0.0, 1.0], 1.0));
    let turn = Extent2d::from_bounds(0.0, 0.0, R * TAU, 1.0).unwrap();
    let exact = (cylinder(0.0), turn);
    let mut wrong = Vec::new();
    for (name, cylinder) in [("a net", &wall_net), ("the cylinder", &exact)] {
        for sample in [true, false] {
            for (a, b) in [(cylinder, &net), (&net, cylinder)] {
                let got = met(sample, (&a.0, &a.1), (&b.0, &b.1));
                let Ok((t, _)) = got else { continue };
                if (t.branches.iter())
                    .any(|b| matches!(b.certificate.curve, CurveBound::ToIntersection(_)))
                {
                    wrong.push(format!("{name}, sampled {sample}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "a crossing claimed: {wrong:?}");
}

#[test]
fn walls_that_share_a_rim_meet_on_all_of_it() {
    const HALF: [f64; 2] = [0.1, 0.6];
    let res = Resolution::DEFAULT;
    let mut wrong = Vec::new();
    for deg in [0.0_f64, 30.0, 90.0] {
        for u in [[0.0, 1.0], [0.0, 0.25]] {
            for (h, k) in [(10.0, 10.0), (10.0, 5.0), (5.0, 10.0), (5.0, 5.0)] {
                let (net, cone) = (wall(None, deg, u, h), wall(Some(-0.2), 0.0, HALF, k));
                let exact = (cylinder(deg), net.1);
                let on = u.map(|u| deg.to_radians() + angle(u));
                let want = shared(on, HALF.map(angle));
                // An arc of a radian is longer than its chords by a 24th of their angle squared; no
                // chord spans twice the mean one, and an end may stand a resolution off.
                let chord = 2.0 * TAU / f64::from(CHORDS);
                let slack = want * chord * chord / 24.0 + 4.0 * res.zone().mm();
                // By proof two nets have no form to be traced against: they may be refused, but
                // not answered short.
                for (name, a, sample, debt, refusable) in [
                    ("nets", &net, true, Some(Owed::FittedForm), false),
                    ("nets", &net, false, None, true),
                    ("the cylinder and a net", &exact, false, None, false),
                ] {
                    for (s, o) in [(a, &cone), (&cone, a)] {
                        let at = format!("{name}, turned {deg}, over {u:?}, {h} and {k} high");
                        let (t, owed) = match met(sample, (&s.0, &s.1), (&o.0, &o.1)) {
                            Ok(x) => x,
                            Err(SsiError::Unresolved { .. }) if refusable => continue,
                            Err(e) => {
                                wrong.push(format!("{at}, sampled {sample}: {e:?}"));
                                continue;
                            }
                        };
                        let (got, off) = measured(&t);
                        if (got - want).abs() > slack || off > res.zone().mm() || owed != debt {
                            wrong.push(format!(
                                "{at}, sampled {sample}: {got} of {want} in {} curves, {off:e} \
                                 off the circle, {owed:?}",
                                t.branches.len()
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row PF5973: a face that runs on past its net's seam has a window past the net's own domain. The
/// net has no line at such a window's side, so the sides were left undecided, and a wall whose rim
/// lies on it was refused. A ring's net with its periods, over windows across its seam and a turn
/// past it, holds the rim of a cone along its outer equator: they meet on all the windows share.
#[test]
fn a_rim_on_a_ring_past_its_net_s_seam_is_met_on_all_of_it() {
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::Torus;
    const HALF: [f64; 2] = [0.1, 0.6];
    let res = Resolution::DEFAULT;
    let (major, minor) = (35.0, 10.0);
    let equator = major + minor;
    let mm = Length::from_mm;
    let ring = Torus::new(Frame::WORLD, mm(major), mm(minor), Sense::Forward).unwrap();
    let ring = Surface::Torus(ring);
    let d = ring.domain();
    let (pu, pv) = (d.u.period().unwrap(), d.v.period().unwrap());
    let whole = Extent2d::from_bounds(0.0, 0.0, pu, pv).unwrap();
    let net = ring.to_nurbs(&whole).unwrap();
    let net = net.with_period(ParamAxis::U).unwrap();
    let net = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()));
    // a fitted wall's rim stands off the ring by a part of the tolerance, all of it outside here:
    // the two never cross, and only the sides say that they meet
    let rim = mm(equator + 0.4 * res.zone().mm());
    let cone = Surface::Cone(Cone::new(Frame::WORLD, rim, 0.7, Sense::Forward).unwrap());
    let ce = Extent2d::from_bounds(HALF[0], 0.0, HALF[1], 2.0).unwrap();
    let cone = Surface::Nurbs(Arc::new(cone.to_nurbs(&ce).unwrap()));
    let step = 2.0 * TAU / f64::from(CHORDS);
    for u in [[-0.1, 0.45], [0.3, 1.2], [1.05, 1.55]] {
        let e = Extent2d::from_bounds(u[0] * pu, -0.2 * pv, u[1] * pu, 0.2 * pv).unwrap();
        let want = shared(u.map(angle), HALF.map(angle)) * equator / R;
        let slack = want * step * step / 24.0 + 4.0 * res.zone().mm();
        for (s, o) in [((&net, &e), (&cone, &ce)), ((&cone, &ce), (&net, &e))] {
            let (t, _) = met(true, s, o).unwrap_or_else(|e| panic!("over {u:?}: {e:?}"));
            let (mut got, mut off) = (0.0, 0.0_f64);
            for b in &t.branches {
                let (lo, hi) = b.curve.knot_vector().ends();
                let at = |i: i32| {
                    let t = lo + (hi - lo) * f64::from(i) / f64::from(CHORDS);
                    Point3::from_array(b.curve.point(t, Approach::Above).unwrap())
                };
                for i in 0..CHORDS {
                    got += (at(i + 1) - at(i)).length();
                    let p = at(i);
                    off = off.max((fmath::hypot(p.x, p.y) - equator).abs().max(p.z.abs()));
                }
            }
            assert!(
                (got - want).abs() <= slack && off <= res.zone().mm(),
                "over {u:?}: {got} of {want}, {off:e} off the equator"
            );
        }
    }
}
