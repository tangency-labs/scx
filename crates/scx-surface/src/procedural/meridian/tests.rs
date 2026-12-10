// Written for solidcorex. Apache-2.0.
//! The meridian section against its closed form: the 23570 disc (radius 1 at r 10, square to
//! the axis, pitch 0.5), its section's points turned back into the half-plane at their own
//! radius, the fit within its certified bound, a moved fit caught, and the jet the points'.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_num::units::Resolution;

use super::*;
use crate::procedural::Generator;

const PITCH: f64 = 0.5;

/// The disc's centre direction (azimuth 220 degrees) and its square in the plane.
fn radial() -> Vec3 {
    Vec3::new(-0.766_044_443_118_977_9, -0.642_787_609_686_539_5, 0.0)
}

fn tangential() -> Vec3 {
    Vec3::new(0.642_787_609_686_539_5, -0.766_044_443_118_977_9, 0.0)
}

/// Half the disc, from its point at r 11 (where the motion grazes it) to its point at r 9.
fn half_disc() -> Arc<NurbsCurve<3>> {
    let centre = (radial() * 10.0).to_point() + Vec3::new(0.0, 0.0, 0.305_555_555_555_555_6);
    let angles = Extent1d::new(0.0, PI).unwrap();
    let (_, _, c) = Generator::conic_arc(centre, radial(), tangential(), angles).unwrap();
    Arc::new(c)
}

fn screw() -> Screw {
    let turn = Extent1d::new(0.0, TAU * 0.777_777_777_777_777_8).unwrap();
    Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        PITCH,
        turn,
        None,
        Resolution::DEFAULT,
    )
    .unwrap()
}

fn section(aim: f64) -> Meridian {
    let source = half_disc();
    let stretch = source.domain();
    Meridian::new(
        &source,
        stretch,
        &screw(),
        radial().normalized().unwrap(),
        aim,
        0.0,
    )
    .unwrap()
}

/// Every sampled point of the fit is within the certified bound of the section, the bound
/// within the aim and within twice the largest sampled gap; each section point lies in the
/// half-plane along `e` at its profile point's radius.
#[test]
fn the_fit_holds_its_certified_bound() {
    let aim = 2.5e-6;
    let m = section(aim);
    let d = m.fit().domain();
    let mut most = 0.0_f64;
    for i in 0..=20_000 {
        let w = d.min() + (d.max() - d.min()) * f64::from(i) / 20_000.0;
        let exact = m.point(w, Approach::Above);
        let fitted = Point3::from_array(m.fit().point(w, Approach::Above).unwrap());
        most = most.max((exact - fitted).length());
        let p = Point3::from_array(m.source().point(w, Approach::Above).unwrap());
        let off = exact.to_vec().dot(Vec3::Z.cross(radial()));
        assert!(off.abs() <= 1e-13, "{off} off the half-plane at {w}");
        let r = |q: Point3| fmath::hypot(q.x, q.y);
        assert!((r(exact) - r(p)).abs() <= 1e-13, "radius at {w}");
    }
    assert!(most <= m.bound(), "{most} past {}", m.bound());
    assert!(m.bound() <= aim, "{} past the aim", m.bound());
    assert!(
        m.bound() <= 2.0 * most,
        "{} loose against {most}",
        m.bound()
    );
}

/// A fit moved 1e-4 off the section is caught when it is certified again; the fit as built
/// certifies to the same bound.
#[test]
fn a_moved_fit_is_caught() {
    let m = section(2.5e-6);
    let again = Meridian::restored(
        Arc::clone(m.source()),
        m.fit().domain(),
        &screw(),
        m.radial(),
        Arc::clone(m.fit()),
        m.aim(),
    )
    .unwrap();
    assert_eq!(again.bound().to_bits(), m.bound().to_bits());
    let mut pts = m.fit().points().to_vec();
    pts[3][2] += 1e-4;
    let moved = NurbsCurve::new(m.fit().knot_vector().clone(), pts, None).unwrap();
    let caught = Meridian::restored(
        Arc::clone(m.source()),
        m.fit().domain(),
        &screw(),
        m.radial(),
        Arc::new(moved),
        m.aim(),
    )
    .unwrap();
    assert!(caught.bound() >= 1e-5, "{}", caught.bound());
}

/// The jet's derivatives to order three are those of the section's points (central
/// differences of the order below).
#[test]
fn the_jet_is_the_points_derivatives() {
    let m = section(2.5e-6);
    let d = m.fit().domain();
    let w = d.min() + 0.137 * (d.max() - d.min());
    let j = m.jet::<4>(w, Approach::Above);
    let h = 1e-4 * (d.max() - d.min());
    let (before, after) = (
        m.jet::<3>(w - h, Approach::Above),
        m.jet::<3>(w + h, Approach::Above),
    );
    let order = |jet: &CurveJet<3>, n: usize| {
        if n == 0 {
            jet.point.to_vec()
        } else {
            jet.d[n - 1]
        }
    };
    for (n, &want) in j.d.iter().take(3).enumerate() {
        let fd = (order(&after, n) - order(&before, n)) * (0.5 / h);
        assert!(
            (fd - want).length() <= 1e-5 * (1.0 + want.length()),
            "order {}: {fd:?} against {want:?}",
            n + 1
        );
    }
    let p = m.point(w, Approach::Above);
    assert!((j.point - p).length() <= 1e-14);
}

/// What the section refuses: a radial direction off square to the axis, and a stretch
/// past the profile.
#[test]
fn a_section_off_its_frame_is_refused() {
    let source = half_disc();
    let stretch = source.domain();
    let tilted = (radial() + Vec3::Z * 1e-3).normalized().unwrap();
    assert_eq!(
        Meridian::new(&source, stretch, &screw(), tilted, 1e-6, 0.0).unwrap_err(),
        ProceduralError::Section(SectionFault::Radial)
    );
    let past = Extent1d::new(stretch.min(), stretch.max() + 0.1).unwrap();
    assert_eq!(
        Meridian::new(
            &source,
            past,
            &screw(),
            radial().normalized().unwrap(),
            1e-6,
            0.0
        )
        .unwrap_err(),
        ProceduralError::Section(SectionFault::Stretch)
    );
}

/// The half disc placed at a turn is the screw of its section at the net parameter of the
/// placed pcurve: sampled, the image is within the certified bound of the placed profile, the
/// bound within the aim, and `v` is the profile's parameter.
#[test]
fn the_placed_section_holds_its_certified_bound() {
    let m = section(2.5e-6);
    let s = screw();
    let lambda = PITCH / TAU;
    for phase in [0.0, 1.3, TAU * 0.777_777_777_777_777_8] {
        let aim = 2.5e-6;
        let (pc, bound) = m.placed(&s, phase, m.fit().domain(), aim).unwrap();
        assert!(bound <= aim, "{bound} past the aim at {phase}");
        let d = pc.domain();
        let mut most = 0.0_f64;
        for i in 0..=20_000 {
            let w = d.min() + (d.max() - d.min()) * f64::from(i) / 20_000.0;
            let [u, v] = pc.point(w, Approach::Above).unwrap();
            assert!((v - w).abs() <= 1e-14, "v {v} at {w}");
            let image = s.eval(u, m.point(v, Approach::Above));
            let p = Point3::from_array(m.source().point(w, Approach::Above).unwrap());
            let (sn, cs) = fmath::sin_cos(phase);
            let placed = Point3::new(
                p.x * cs - p.y * sn,
                p.x * sn + p.y * cs,
                p.z + lambda * phase,
            );
            most = most.max((image - placed).length());
        }
        assert!(most <= bound, "{most} past {bound} at {phase}");
    }
}

/// The half disc grown past its ridges by a reach: the stretch's ends are nodes of the fit,
/// each grown end stands the reach from its end's point, the continuation lies on the disc's
/// circle, and the fit holds its certified bound over the grown range.
#[test]
fn a_grown_section_continues_on_its_circle() {
    let source = half_disc();
    let stretch = source.domain();
    let reach = 0.02;
    let centre = (radial() * 10.0).to_point() + Vec3::new(0.0, 0.0, 0.305_555_555_555_555_6);
    let m = Meridian::new(
        &source,
        stretch,
        &screw(),
        radial().normalized().unwrap(),
        2.5e-6,
        reach,
    )
    .unwrap();
    let d = m.fit().domain();
    assert!(d.min() < stretch.min() && stretch.max() < d.max(), "{d:?}");
    for (end, grown) in [(stretch.min(), d.min()), (stretch.max(), d.max())] {
        let at = m.point(end, Approach::Above);
        let fitted = Point3::from_array(m.fit().point(end, Approach::Above).unwrap());
        assert!(
            (at - fitted).length() <= 1e-13,
            "fit off the section at {end}"
        );
        let far = (m.point(grown, Approach::Above) - at).length();
        assert!(
            (far - reach).abs() <= 1e-12 * reach.max(1.0),
            "{far} at {grown}"
        );
    }
    let mut most = 0.0_f64;
    for i in 0..=20_000 {
        let w = d.min() + (d.max() - d.min()) * f64::from(i) / 20_000.0;
        let exact = m.point(w, Approach::Above);
        let fitted = Point3::from_array(m.fit().point(w, Approach::Above).unwrap());
        most = most.max((exact - fitted).length());
        let p = Point3::from_array(m.source().point(w, Approach::Above).unwrap());
        assert!(
            ((p - centre).length() - 1.0).abs() <= 1e-12,
            "off the circle at {w}"
        );
        assert!(
            (p.z - centre.z).abs() <= 1e-12,
            "off the disc's plane at {w}"
        );
    }
    assert!(most <= m.bound(), "{most} past {}", m.bound());
}
