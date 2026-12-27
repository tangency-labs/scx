// Written for solidcorex. Apache-2.0.
//! `net_screw` and `offset_screwed` (row PF3907): a screw sweep's net read back as its screw,
//! a net that is not one refused, and the offset of a thread's flank as the screw of its offset
//! generator.
//!
//! Truth, independent of the offset: the screw is rigid, so the exact offset at the angle
//! `theta` and profile parameter `v` is the definition's point there plus `d` times its unit
//! normal; both are read from the source's definition at the parameter its own screw gives
//! that angle ([`Screw::param_at`]); the offset is read at the same `uv` (it keeps the source's
//! stations).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Definition, Generator, Motion, Procedural, Screw, ScrewedError, SideMargins, Surface, Sweep,
    continued_along_profile, net_screw, offset_screwed,
};

/// A thread's flank as SolidCraft records it (31237's face 11): the screw sweep of a line from
/// the crest (radius 10.125) to the root (8.6468), pitch 2.5 about `z`, over `turns` turns
/// from `start`, at stations `pi / 8` apart.
fn flank(start: f64, turns: usize) -> Procedural {
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 10.124999999999998, 154.75],
            [0.0, 8.646835306586812, 153.8965812163513],
        ],
        None,
    )
    .unwrap();
    let stations: Vec<f64> = (0..=16 * turns)
        .map(|i| start + i as f64 * PI / 8.0)
        .collect();
    let screw = Screw::stationed(
        Point3::new(0.0, 0.0, 153.5840812163513),
        Vec3::Z.normalized().unwrap(),
        2.5,
        None,
        stations,
    )
    .unwrap();
    let sweep = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(line)),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw,
    )
    .unwrap();
    Procedural::new(sweep).unwrap()
}

fn screw_of(s: &Surface) -> Screw {
    let Surface::Procedural(p) = s else { panic!() };
    let Definition::Sweep(w) = p.definition() else {
        panic!()
    };
    let Motion::Screw(m) = w.motion() else {
        panic!()
    };
    m.clone()
}

/// A flank's net reads as its screw, from a first station at zero and off it, the gap the
/// built net's bound and the net the same to the slack.
#[test]
fn a_flank_net_reads_as_its_screw() {
    for start in [0.0, 0.3] {
        let p = flank(start, 3);
        let read = net_screw(p.net()).expect("read as a screw");
        let Surface::Procedural(q) = &read.surface else {
            panic!()
        };
        assert!(
            read.gap >= p.bound() && read.gap <= p.bound() + 1e-7,
            "{}",
            read.gap
        );
        for (a, b) in p
            .net()
            .points()
            .points()
            .iter()
            .zip(q.net().points().points())
        {
            let d = (Vec3::from_array(*a) - Vec3::from_array(*b)).length();
            assert!(d <= 1e-11, "{d}");
        }
        let m = screw_of(&read.surface);
        assert!((m.pitch() - 2.5).abs() <= 1e-12, "{}", m.pitch());
        assert!((m.axis().as_vec() - Vec3::Z).length() <= 1e-14);
    }
}

/// One middle control point moved by a micrometre: that span is not the screw's quadratic
/// lift, so the net is no screw (the offset then takes the general route).
#[test]
fn a_net_with_a_span_off_its_lift_is_no_screw() {
    let p = flank(0.0, 3);
    let n = p.net();
    let mut pts = n.points().points().to_vec();
    let cols = n.points().ncols();
    pts[(2 * 7 + 1) * cols][2] += 1e-6;
    let moved = Net::new(n.points().nrows(), cols, pts).unwrap();
    let off = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        moved,
        n.weights().cloned(),
    )
    .unwrap();
    assert!(net_screw(&off).is_none());
    assert!(net_screw(n).is_some());
}

/// The flank moved by -0.2 and +0.05 (31237's distances) is within its bound plus its net's
/// of the exact offset at every angle and profile parameter read.
#[test]
fn a_flank_offset_is_the_screw_of_its_offset_generator() {
    let base = Surface::Procedural(Arc::new(flank(0.0, 3)));
    let bs = screw_of(&base);
    for d in [-0.2, 0.05] {
        let made = offset_screwed(
            &base,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .expect("a screw");
        assert!(made.bound <= 1e-6 && made.recognised.is_none());
        let ms = screw_of(&made.surface);
        assert_eq!(ms.pitch(), 2.5);
        assert_eq!(ms.stations(), bs.stations());
        let Surface::Procedural(mp) = &made.surface else {
            panic!()
        };
        let allowed = made.bound + mp.bound() + 1e-9;
        let mut worst = 0.0_f64;
        for i in 0..=60 {
            let theta = 6.0 * PI * f64::from(i) / 60.0;
            for j in 0..=10 {
                let v = f64::from(j) / 10.0;
                let ub = bs.param_at(theta);
                let p = base.point(Point2::new(ub, v));
                let n = base
                    .normal(Point2::new(ub, v), [Approach::Above; 2])
                    .unwrap();
                let exact = p + n.as_vec() * d;
                let got = made.surface.point(Point2::new(ub, v));
                worst = worst.max((got - exact).length());
            }
        }
        assert!(worst <= allowed, "{worst} > {allowed}");
        // The same through the flank's net read as a screw: the gap is the input's, recorded.
        let net = Surface::Nurbs(Arc::new(flank(0.0, 3).net().clone()));
        let read = offset_screwed(
            &net,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .expect("read as a screw");
        assert!(read.recognised.is_some_and(|g| g > 0.0 && g < 1e-3));
    }
}

/// A screw of a quarter circle of radius 1: offset 1.5 toward its centre it passes the focal
/// fold and is refused by name; 1.5 the other way and 0.5 toward the centre are built.
#[test]
fn an_offset_past_the_focal_fold_is_refused() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 6.0, 0.0], [0.0, 6.0, 1.0], [0.0, 5.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    let stations: Vec<f64> = (0..=8).map(|i| f64::from(i) * PI / 8.0).collect();
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        2.5,
        None,
        stations,
    )
    .unwrap();
    let sweep = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(arc)),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let run = |d: f64| {
        offset_screwed(
            &s,
            d,
            1e-6,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    // The side the centre lies on, from the normal at the arc's middle.
    let uv = Point2::new(0.0, 0.5);
    let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
    let to_centre = (Point3::new(0.0, 5.0, 0.0) - s.point(uv)).dot(n);
    let toward = if to_centre > 0.0 { 1.0 } else { -1.0 };
    assert!(
        matches!(run(1.5 * toward), Err(ScrewedError::Fold { .. })),
        "{:?}",
        run(1.5 * toward)
    );
    assert!(run(-1.5 * toward).unwrap().is_some());
    assert!(run(0.5 * toward).unwrap().is_some());
}

/// A flank continued past its turn: the same screw (its stations kept, so the old domain's
/// points are the same), on the screw past it (the flank's points at a turn past the end are
/// the turn's image of the first station's).
#[test]
fn a_screw_sweep_continues_past_its_turn() {
    let p = flank(0.0, 1);
    let s = Surface::Procedural(Arc::new(p));
    let to = Extent2d::from_intervals(
        Extent1d::new(-1.0, 2.0 * PI + 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    let made = scx_surface::extend(&s, to).unwrap().surface;
    let (old, new) = (screw_of(&s), screw_of(&made));
    assert!(
        new.stations()
            .windows(old.stations().len())
            .any(|w| w == old.stations())
    );
    for i in 0..=20 {
        let uv = Point2::new(2.0 * PI * f64::from(i) / 20.0, 0.3);
        assert!((made.point(uv) - s.point(uv)).length() <= 1e-12);
    }
    // A whole turn on, the point is the same one lifted by the pitch.
    for t in [-0.9, -0.4] {
        let a = made.point(Point2::new(new.param_at(t), 0.7));
        let b = made.point(Point2::new(new.param_at(t + 2.0 * PI), 0.7));
        let d = b - a - Vec3::Z * 2.5;
        assert!(
            d.length() <= 2.0 * (made_bound(&made) + 1e-12),
            "{}",
            d.length()
        );
    }
}

fn made_bound(s: &Surface) -> f64 {
    let Surface::Procedural(p) = s else { panic!() };
    p.bound()
}

/// A flank about z in the plane of the axis, `t` from radius 3 to radius 2 over `[0, 1]`: the
/// parabola of control heights `z` (a line where they are evenly spaced), over one turn of pitch 2.
struct Parabola {
    z: [f64; 3],
}

impl Parabola {
    fn surface(&self) -> Procedural {
        let [z0, z1, z2] = self.z;
        let ends = [[3.0, 0.0, z0], [2.0, 0.0, z2]];
        let profile = if self.is_line() {
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                ends.to_vec(),
                None,
            )
        } else {
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![ends[0], [2.5, 0.0, z1], ends[1]],
                None,
            )
        }
        .unwrap();
        let screw = Screw::stationed(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::Z.normalized().unwrap(),
            2.0,
            None,
            (0..=8).map(|i| f64::from(i) * PI / 4.0).collect(),
        )
        .unwrap();
        let sweep = Sweep::from_generator(
            &Generator::Nurbs(Arc::new(profile)),
            Extent1d::new(0.0, 1.0).unwrap(),
            screw,
        )
        .unwrap();
        Procedural::new(sweep).unwrap()
    }

    fn is_line(&self) -> bool {
        self.z[0] + self.z[2] == 2.0 * self.z[1]
    }

    /// The exact offset by `d` at `t`, past `[0, 1]` too, turned by `theta`: the point
    /// `G = (r, 0, z)` moved along `(c k + k x G) x G'`.
    fn moved(&self, theta: f64, t: f64, d: f64) -> Point3 {
        let c = 1.0 / PI;
        let [z0, z1, z2] = self.z;
        let r = 3.0 - t;
        let z = z0 * (1.0 - t) * (1.0 - t) + 2.0 * z1 * t * (1.0 - t) + z2 * t * t;
        let dz = 2.0 * ((z1 - z0) * (1.0 - t) + (z2 - z1) * t);
        let n = Vec3::new(r * dz, -c, r);
        let k = d / n.length();
        let (x, y) = (r + k * n.x, k * n.y);
        let (sin, cos) = scx_num::fmath::sin_cos(theta);
        Point3::new(
            x * cos - y * sin,
            x * sin + y * cos,
            z + k * n.z + c * theta,
        )
    }

    /// The farthest `s` stands from the exact offset over the whole of its profile, and that
    /// range of the profile.
    fn off(&self, s: &Surface, d: f64) -> (f64, Extent1d) {
        let scx_num::domain::ParamDomain::Bounded(v) = s.domain().v else {
            panic!("an open profile");
        };
        let mut worst = 0.0_f64;
        for i in 0..=400 {
            let t = v.min() + v.length() * f64::from(i) / 400.0;
            // the turn's parameter is the angle at the stations and halfway between two
            for theta in [0.0, 0.125 * PI, 0.75 * PI, 2.0 * PI] {
                let at = s.point(Point2::new(theta, t));
                worst = worst.max(at.distance(self.moved(theta, t, d)));
            }
        }
        (worst, v)
    }
}

/// Row PF6863: a flank moved by `d` is continued along its profile before it is offset, so the
/// offset's bound holds past both ends of the old range, straight or bent, moved either way, a
/// sweep or the net of one. Continued after it is offset, the bent flank leaves the exact offset
/// by more than the bound given.
#[test]
fn a_flank_continued_before_it_is_offset_is_within_its_bound_past_both_ends() {
    let aim = 5e-6;
    let m = 0.4;
    let margins = SideMargins::all(m);
    let offset = |s: &Surface, d: f64| {
        offset_screwed(
            s,
            d,
            aim,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap()
    };
    let mut after = 0.0_f64;
    for z in [[0.5, 1.0, 1.5], [0.6, 1.0, 1.2], [0.6, 0.75, 1.2]] {
        let flank = Parabola { z };
        let sweep = flank.surface();
        let net = Surface::Nurbs(Arc::clone(sweep.shared_net()));
        let sweep = Surface::Procedural(Arc::new(sweep));
        let fb = Extent2d::from_bounds(0.0, 0.0, 2.0 * PI, 1.0).unwrap();
        for d in [-0.3, -0.1, 0.1, 0.3] {
            for (what, s) in [("sweep", &sweep), ("net", &net)] {
                let (base, rest) = continued_along_profile(
                    s,
                    fb,
                    (margins, [false; 2]),
                    d,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .unwrap();
                assert_eq!((rest.u_min, rest.u_max), (m, m));
                assert_eq!((rest.v_min, rest.v_max), (0.0, 0.0));
                let made = offset(&base, d);
                let (off, v) = flank.off(&made.surface, d);
                assert!(v.min() < -0.2 && v.max() > 1.2, "{z:?} {d} {what}: {v:?}");
                assert!(
                    off <= made.bound + 1e-9 && made.bound <= aim,
                    "{z:?} {d} {what}: {off} for {}",
                    made.bound
                );
            }
            let made = offset(&sweep, d);
            let (late, _) = scx_surface::extend_by_side_margins(&made.surface, fb, margins);
            after = after.max(flank.off(&late, d).0 / made.bound);
        }
    }
    assert!(after > 2.0, "{after}");
}

/// Row PF6863: the parabola `z = -2 (t + 0.2)^2` moved in by 0.4 folds just past its outer end
/// (its curvature's radius is 0.53 at that end and 0.25 at `t = -0.2`): the continuation stops
/// short of the fold there and runs its whole way at the other end, and moved out it runs its
/// whole way at both.
#[test]
fn a_flank_is_continued_only_as_far_as_its_offset_is_regular() {
    let flank = Parabola {
        z: [-0.08, -0.48, -2.88],
    };
    let s = Surface::Procedural(Arc::new(flank.surface()));
    let fb = Extent2d::from_bounds(0.0, 0.0, 2.0 * PI, 1.0).unwrap();
    let run = |d: f64| {
        let budget = &mut Budget::unlimited();
        let (base, _) = continued_along_profile(
            &s,
            fb,
            (SideMargins::all(0.4), [false; 2]),
            d,
            budget,
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let made = offset_screwed(&base, d, 5e-6, Proofs::Prove, budget, &Stop::new());
        let (off, v) = flank.off(&made.as_ref().unwrap().as_ref().unwrap().surface, d);
        assert!(off <= 5e-6 + 1e-9, "{d}: {off}");
        v
    };
    let (inward, outward) = (run(-0.4), run(0.4));
    assert!(outward.min() < -0.1 && outward.max() > 1.05, "{outward:?}");
    assert_eq!(inward.max(), outward.max());
    assert!(
        inward.min() > outward.min() && inward.min() <= 0.0,
        "{inward:?} {outward:?}"
    );
    // the distance's factor of the exact offset's area, by differences, is lost at the old
    // way's end and kept at this one's
    let kept = |t: f64| {
        let h = 1e-6;
        let along = |d: f64| flank.moved(0.0, t + h, d) - flank.moved(0.0, t - h, d);
        along(-0.4).dot(along(0.0)) > 0.0
    };
    assert!(kept(inward.min()) && !kept(outward.min()));
}

/// Row PF6863: a budget that runs out in the continuation refuses it: it never gives the flank
/// short.
#[test]
fn a_flanks_continuation_cut_short_is_refused() {
    let s = Surface::Procedural(Arc::new(Parabola { z: [0.6, 1.0, 1.2] }.surface()));
    let fb = Extent2d::from_bounds(0.0, 0.0, 2.0 * PI, 1.0).unwrap();
    let budget = &mut Budget::new(1);
    let e = continued_along_profile(
        &s,
        fb,
        (SideMargins::all(0.4), [false; 2]),
        0.1,
        budget,
        &Stop::new(),
    );
    assert_eq!(e.unwrap_err(), ScrewedError::Exhausted);
}

/// A flank about z in the plane of the axis: the arc `(4, 0, 0) + e(w - 1/4)` of the ellipse
/// `e(x) = (cos x, 0, 2 sin x)` over the angles `[0.2, 1.5]`, its parameter the quarter-arc one of
/// `w`, over one turn of pitch 2. It ends short of the quarter at `pi / 2`.
struct Oval;

impl Oval {
    const TURNED: f64 = 0.25;
    const LEAD: f64 = 1.0 / PI;

    fn surface() -> Surface {
        let (sin, cos) = scx_num::fmath::sin_cos(Self::TURNED);
        let screw = Screw::stationed(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::Z.normalized().unwrap(),
            2.0,
            None,
            (0..=8).map(|i| f64::from(i) * PI / 4.0).collect(),
        )
        .unwrap();
        let sweep = Sweep::from_generator(
            &Generator::Conic {
                origin: Point3::new(4.0, 0.0, 0.0),
                a: Vec3::new(cos, 0.0, -2.0 * sin),
                b: Vec3::new(sin, 0.0, 2.0 * cos),
            },
            Extent1d::new(Self::parameter(0.2), Self::parameter(1.5)).unwrap(),
            screw,
        )
        .unwrap();
        Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
    }

    /// The ellipse's angle at the parameter `t`: on the quarter `[k / 4, (k + 1) / 4]` the tangent
    /// of half the angle from its middle is linear in `t`.
    fn angle(t: f64) -> f64 {
        let k = (4.0 * t).floor();
        let half = scx_num::fmath::tan(PI / 8.0) * (8.0 * t - 2.0 * k - 1.0);
        k * 0.5 * PI + 0.25 * PI + 2.0 * scx_num::fmath::atan(half)
    }

    /// The exact offset by `d` at the angle `w`, in the flank's own half-plane: the point
    /// `G = (r, 0, z)` moved along `(c k + k x G) x G'`.
    fn moved(w: f64, d: f64) -> Point3 {
        let (sin, cos) = scx_num::fmath::sin_cos(w - Self::TURNED);
        let (r, z, dr, dz) = (4.0 + cos, 2.0 * sin, -sin, 2.0 * cos);
        let n = Vec3::new(r * dz, Self::LEAD * dr, -r * dr);
        let k = d / n.length();
        Point3::new(r + k * n.x, k * n.y, z + k * n.z)
    }

    /// The offset by `d` of the flank continued by 0.4 past its ends: its range of the profile, and
    /// the farthest it stands from the exact one over that range, each quarter read at 200 steps.
    fn off(d: f64) -> (Extent1d, f64) {
        let fb = Extent2d::from_bounds(0.0, Self::parameter(0.2), 2.0 * PI, Self::parameter(1.5));
        let budget = &mut Budget::unlimited();
        let (base, _) = continued_along_profile(
            &Self::surface(),
            fb.unwrap(),
            (SideMargins::all(0.4), [false; 2]),
            d,
            budget,
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let made = offset_screwed(&base, d, 5e-6, Proofs::Prove, budget, &Stop::new())
            .unwrap()
            .unwrap();
        let scx_num::domain::ParamDomain::Bounded(v) = made.surface.domain().v else {
            panic!("an open profile");
        };
        let mut worst = 0.0_f64;
        for (from, to) in [(v.min(), 0.25), (0.25, v.max())] {
            for i in 0..=200 {
                let t = from + (to - from) * f64::from(i) / 200.0;
                let at = made.surface.point(Point2::new(0.0, t));
                worst = worst.max(at.distance(Self::moved(Self::angle(t), d)));
            }
        }
        assert!(
            worst <= made.bound + 1e-9 && made.bound <= 5e-6,
            "{d}: {worst}"
        );
        (v, worst)
    }

    /// The parameter of an angle in the first quarter ([`Self::angle`]'s inverse).
    fn parameter(w: f64) -> f64 {
        let half = scx_num::fmath::tan(0.5 * w - PI / 8.0) / scx_num::fmath::tan(PI / 8.0);
        (half + 1.0) / 8.0
    }
}

/// Row PF6863 (t2 1222qB): an elliptic flank that ends short of a quarter point is continued
/// across it, each side of the point proved regular on its own quarter, and its offset is within
/// its bound of the exact one on both. Moved in by 0.58 it folds a little past the quarter, where
/// the ellipse bends most: the continuation crosses the quarter and stops short of the fold. By the
/// exact offset's differences along the profile the fold lies between the angles 1.62 and 1.68.
#[test]
fn a_flank_of_a_part_conic_is_continued_across_its_quarter_and_not_past_a_fold() {
    let far = Oval::parameter(1.5) + 0.03;
    for d in [-0.3, 0.3] {
        let (v, _) = Oval::off(d);
        assert!(v.min() < Oval::parameter(0.2), "{d}: {v:?}");
        assert!(v.max() > far && far > 0.25, "{d}: {v:?}");
    }
    let regular = |w: f64| {
        let h = 1e-6;
        let along = |d: f64| Oval::moved(w + h, d) - Oval::moved(w - h, d);
        along(-0.58).dot(along(0.0)) > 0.0
    };
    assert!(regular(1.5) && regular(1.62) && !regular(1.68));
    let (v, _) = Oval::off(-0.58);
    assert!(
        v.max() > 0.25 && Oval::angle(v.max()) < 1.68,
        "{v:?} {}",
        Oval::angle(v.max())
    );
}

/// Row PF9013: past an end asked for straight the flank's profile goes on along its end tangent,
/// by the margin in length, and its offset there is the exact offset of the flank that tangent
/// line sweeps; past the other end it goes on as the parabola. On its own range it is itself.
#[test]
fn a_flanks_profile_goes_on_straight_past_the_ends_asked_for() {
    let z = [0.6, 1.0, 1.2];
    let flank = Parabola { z };
    let s = Surface::Procedural(Arc::new(flank.surface()));
    let fb = Extent2d::from_bounds(0.0, 0.0, 2.0 * PI, 1.0).unwrap();
    // the tangent line at each end, as a flank on the same parameter, and its speed there
    let low = Parabola {
        z: [z[0], z[1], 2.0 * z[1] - z[0]],
    };
    let high = Parabola {
        z: [2.0 * z[1] - z[2], z[1], z[2]],
    };
    let m = 0.4;
    let runs = |k: f64| m / scx_num::fmath::hypot(1.0, 2.0 * k);
    let (first, last) = (-runs(z[1] - z[0]), 1.0 + runs(z[2] - z[1]));
    for ruled in [[true, true], [true, false], [false, true]] {
        for d in [-0.3, 0.3] {
            let budget = &mut Budget::unlimited();
            let (base, _) = continued_along_profile(
                &s,
                fb,
                (SideMargins::all(m), ruled),
                d,
                budget,
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            let made = offset_screwed(&base, d, 5e-6, Proofs::Prove, budget, &Stop::new())
                .unwrap()
                .unwrap();
            let scx_num::domain::ParamDomain::Bounded(v) = made.surface.domain().v else {
                panic!("an open profile");
            };
            if ruled[0] {
                assert!((v.min() - first).abs() < 1e-12, "{ruled:?} {d}: {v:?}");
            }
            if ruled[1] {
                assert!((v.max() - last).abs() < 1e-12, "{ruled:?} {d}: {v:?}");
            }
            assert!(v.min() < -0.2 && v.max() > 1.2, "{ruled:?} {d}: {v:?}");
            for i in 0..=200 {
                let t = v.min() + v.length() * f64::from(i) / 200.0;
                let want = if t < 0.0 && ruled[0] {
                    &low
                } else if t > 1.0 && ruled[1] {
                    &high
                } else {
                    &flank
                };
                let off =
                    (made.surface.point(Point2::new(0.0, t)) - want.moved(0.0, t, d)).length();
                assert!(off <= made.bound + 1e-9, "{ruled:?} {d} at {t}: {off}");
            }
        }
    }
}
