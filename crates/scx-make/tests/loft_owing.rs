// Written for solidcorex. Apache-2.0.
//! A loft's sampled steps are the returned body's debt (row PF5491, as PF5455 for the rails'
//! kept spans): each `Owed` the build owes (the match's, `Plan::owe`; the walls' knots read
//! smooth by test 4's samples, `Owed::SurfaceHealth`; scx's own retry the other way round,
//! `Owed::ScxRetry`) is recorded on the made body, so `Made::warnings` gives the matching
//! `WarningKind::Sampled` and `Brep::noted` the `Basis::Sampled` note even when the caller drops
//! its scratch unsettled (SolidCraft's `with_cx`). Every test reads the result as returned, from
//! a fresh scratch that nothing settles.

#![allow(clippy::unwrap_used)]
use core::f64::consts::PI;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings, WarningKind};
use scx_make::loft::{Loft, LoftFaces, LoftRules, Section, loft, loft_to_point_tangent};
use scx_make::{Made, Record};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The kinds of Sampled debt `m` carries as returned: its Sampled warnings, which must be its
/// body's Sampled notes (sorted, each once).
pub(crate) fn sampled_on<R: Record>(m: &Made<R>) -> Vec<Owed> {
    let mut warned: Vec<Owed> = m
        .warnings()
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    let mut noted: Vec<Owed> = m
        .body
        .noted()
        .iter()
        .filter_map(|b| match *b {
            Basis::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    warned.sort_unstable();
    warned.dedup();
    noted.sort_unstable();
    noted.dedup();
    assert_eq!(warned, noted, "warnings and body notes");
    warned
}

/// `make` under Sample and under Prove, each on a fresh scratch dropped unsettled.
fn both<R>(make: impl Fn(&mut Cx<'_>) -> Made<R>) -> [Made<R>; 2] {
    let doc = Document::default();
    [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        make(&mut cx)
    })
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn volume(m: &Made<LoftFaces>) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    let got = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    got.volume
}

fn sound(m: &Made<LoftFaces>) {
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

/// Three circles of radius 5 at z = 0, 5 and 12 loft to the cylinder (volume `25 pi 12`). The
/// circle is a rational quadratic with a double knot at each quarter, so the skin has a full
/// knot there in u; test 4 reads it smooth by samples (the pin's `CalculateContinuities`) and
/// leaves the wall in one face, owing `SurfaceHealth`, which the returned body carries in
/// both modes.
#[test]
fn a_circle_loft_carries_its_walls_read_smooth_on_the_returned_body() {
    let sections: Vec<Section> = [0.0, 5.0, 12.0]
        .iter()
        .map(|&z| {
            let c = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
            Section::new(level(z), vec![c])
        })
        .collect();
    for m in both(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx).unwrap()) {
        sound(&m);
        assert_eq!(m.faces.walls.len(), 1);
        let v = volume(&m);
        assert!((v - 25.0 * PI * 12.0).abs() <= 1e-9 * v, "{v}");
        assert_eq!(sampled_on(&m), [Owed::SurfaceHealth]);
    }
}

/// The square of side 10 lofted 10 straight up is the box (volume 1000). Through two sections
/// in parallel planes the walls' fold check (the pin's `folds::walls_fold`, 32 samples a
/// piece) is sampled, so the returned box owes `WallsFold` alone; through a third section at
/// 5 the check is not made and the walls are planes with no knot inside them: the control,
/// owing nothing, with no notes. Both modes.
#[test]
fn a_square_loft_owes_only_its_fold_check() {
    let square = || {
        let p =
            [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let at = |zs: &[f64]| -> Vec<Section> {
        zs.iter()
            .map(|&z| Section::new(level(z), square()))
            .collect()
    };
    for (zs, owed) in [
        (vec![0.0, 10.0], vec![Owed::WallsFold]),
        (vec![0.0, 5.0, 10.0], vec![]),
    ] {
        let sections = at(&zs);
        for m in both(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx).unwrap()) {
            sound(&m);
            let v = volume(&m);
            assert!((v - 1000.0).abs() <= 1e-9 * v, "{v}");
            assert_eq!(sampled_on(&m), owed, "{zs:?}");
            if owed.is_empty() {
                assert!(m.body.noted().is_empty(), "{:?}", m.body.noted());
            }
        }
    }
}

/// The dome over the circle of radius 5 to the apex 8 above its centre
/// (`loft_to_point_tangent`): its wall's rows are the circle, with the same full knots read
/// smooth, so the returned dome carries `SurfaceHealth` as the loft does.
#[test]
fn a_dome_over_a_circle_carries_its_walls_read_smooth() {
    let c = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
    let section = Section::new(level(0.0), vec![c]);
    let apex = Point3::new(0.0, 0.0, 8.0);
    for m in both(|cx| loft_to_point_tangent(&section, apex, cx).unwrap()) {
        sound(&m);
        assert_eq!(sampled_on(&m), [Owed::SurfaceHealth]);
    }
}
