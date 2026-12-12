// Written for solidcorex. Apache-2.0.
//! SolidCraft's `center_of_mass_reports_the_same_volume_and_centre_as_measure` (#6173; PF3018
//! batch B25, `crates/engine/src/measure_centre_tests.rs`), restated on scx's sphere, cylinder,
//! shell and mass with no app session. SolidCraft's Center of Mass once measured the display
//! mesh, a sphere of radius 10 coming out 0.13% small; here the volume and centre are the
//! boundary integrals' and are held to the closed forms worked out by hand: the ball
//! `4/3 pi r^3` about its centre, the cup a cylinder less its 8 x 18 bore, its centre on the
//! axis at `(2000 x 10 - 1152 x 11) / 848`. That Center of Mass and Measure report the same
//! numbers is the app's: both read this one measure.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{cylinder, sphere};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn up_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::from(o),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn measured(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

fn held(what: &str, m: &Mass, volume: f64, centre: [f64; 3]) {
    assert!(
        (m.volume - volume).abs() <= 1e-9 * volume,
        "{what}: volume {} vs {volume}",
        m.volume
    );
    let c = m.centroid().unwrap();
    for (got, want) in [c.x, c.y, c.z].into_iter().zip(centre) {
        assert!(
            (got - want).abs() <= 1e-9 * 50.0,
            "{what}: centre {c:?} vs {centre:?}"
        );
    }
}

#[test]
fn center_of_mass_reports_the_same_volume_and_centre_as_measure() {
    let ball = with_cx(|cx| sphere(&up_at([0.0; 3]), Length::from_mm(10.0), cx))
        .unwrap()
        .body;
    sound("Ball", &ball);
    held("Ball", &measured(&ball), 4.0 / 3.0 * PI * 1000.0, [0.0; 3]);
    let can = with_cx(|cx| {
        cylinder(
            &up_at([50.0, 0.0, 0.0]),
            Length::from_mm(10.0),
            Length::from_mm(20.0),
            cx,
        )
    })
    .unwrap();
    let cup = with_cx(|cx| {
        shell(
            &can.body,
            &[can.faces.top],
            Length::from_mm(-2.0),
            Join::Extend,
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    sound("Cup", &cup);
    let volume = PI * (100.0 * 20.0 - 64.0 * 18.0);
    let z = (2000.0 * 10.0 - 1152.0 * 11.0) / 848.0;
    held("Cup", &measured(&cup), volume, [50.0, 0.0, z]);
}
