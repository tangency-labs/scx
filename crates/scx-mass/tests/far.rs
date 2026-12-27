// Written for solidcorex. Apache-2.0.
//! An accuracy that cannot be reached is never a defect (research 72 §14.18, MA3): far from
//! the origin or at an accuracy near rounding, a measurement meets it, or says by a typed
//! cause that it cannot, and states the error it reached.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{MassError, MassSpec, RelAccuracy, area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

/// The block kind with sides `side` at `(at, at, at)`.
fn cube(side: f64, at: f64) -> Brep {
    let doc = Document::default();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let map = Affine::from_axes(
        Vec3::new(side, 0.0, 0.0),
        Vec3::new(0.0, side, 0.0),
        Vec3::new(0.0, 0.0, side),
        Point3::new(at, at, at),
    );
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `mass` and `volume` of `b` at `acc`, about `about`, in a bounded budget: neither is a
/// defect and neither runs on.
fn bounded(name: &str, b: &Brep, acc: f64, about: Option<Point3>) {
    let a = RelAccuracy::new(acc).unwrap();
    let spec = match about {
        Some(p) => MassSpec::new(a).with_about(p),
        None => MassSpec::new(a),
    };
    let mut budget = Budget::new(20_000_000);
    let m = mass(b, &spec, &mut Scratch::new(), &mut budget, &Stop::new());
    if let Err(e) = &m {
        assert!(
            !matches!(e, MassError::Defect(_)),
            "{name} {acc:e} mass: {e}"
        );
    }
    let mut budget = Budget::new(20_000_000);
    let v = volume(b, a, &mut Scratch::new(), &mut budget, &Stop::new());
    if let Err(e) = &v {
        assert!(
            !matches!(e, MassError::Defect(_)),
            "{name} {acc:e} volume: {e}"
        );
    }
}

/// MK2b's smallest case: a 2e-4 cube at 1e3.
#[test]
fn a_tiny_cube_far_out() {
    let b = cube(2e-4, 1e3);
    let at = Point3::new(1e3, 1e3, 1e3);
    for acc in [1e-9, 1e-12, 1e-13] {
        bounded("2e-4 at 1e3", &b, acc, Some(at));
    }
}

/// A 0.1 cube at 1e8.
#[test]
fn a_small_cube_very_far_out() {
    let b = cube(0.1, 1e8);
    for acc in [1e-6, 1e-9, 1e-12] {
        bounded("0.1 at 1e8", &b, acc, None);
    }
}

/// A 5e3 cube at 1e12: bounded, whatever it returns.
#[test]
fn a_large_cube_at_1e12_ends() {
    let b = cube(5e3, 1e12);
    for acc in [1e-9, 1e-12, 1e-13] {
        bounded("5e3 at 1e12", &b, acc, None);
    }
}

/// Every kind far out at tight accuracies.
#[test]
fn every_kind_far_out_is_never_a_defect() {
    for kind in Kind::ALL {
        for at in [1e6, 1e9, 1e12] {
            let doc = Document::default();
            let mut d = generate(kind, 0, 2).unwrap().draft;
            let map = Affine::from_axes(
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Point3::new(at, at, at),
            );
            d.transform(&map, &doc).unwrap();
            // A body too far out for the resolution is refused by `finish`, not a case here.
            let Ok((b, _)) = d.finish(&doc) else { continue };
            for acc in [1e-10, 1e-13] {
                bounded(kind.name(), &b, acc, None);
            }
        }
    }
}

/// What a far cube returns holds: the volume within its stated error, and the stated error
/// at least what the coordinates allow when the accuracy asked is below that.
#[test]
fn a_far_cubes_stated_error_covers_its_miss() {
    for (side, at) in [(2e-4, 1e3), (0.1, 1e8), (5e3, 1e12)] {
        let b = cube(side, at);
        let want = side * side * side;
        for acc in [1e-9, 1e-12, 1e-13] {
            let spec =
                MassSpec::new(RelAccuracy::new(acc).unwrap()).with_about(Point3::new(at, at, at));
            let m = mass(
                &b,
                &spec,
                &mut Scratch::new(),
                &mut Budget::new(20_000_000),
                &Stop::new(),
            )
            .unwrap();
            let miss = (m.volume - want).abs();
            assert!(
                miss <= m.error.volume.max(acc * want),
                "{side:e} at {at:e}, {acc:e}: miss {miss:e}, stated {:e}",
                m.error.volume
            );
            // Where the coordinates cannot give the accuracy, the stated error says so.
            let floor = 8.0 * f64::EPSILON * at / side;
            if (side, at, acc) == (5e3, 1e12, 1e-13) {
                assert!(
                    m.error.volume >= 0.5 * floor * want,
                    "stated {:e}",
                    m.error.volume
                );
            }
        }
    }
}

/// An edge far out: the length within its stated error, never a defect.
#[test]
fn a_far_edges_length_holds_its_stated_error() {
    use scx_mass::edge_length;
    let b = cube(5e3, 1e12);
    let e = b.edges().next().unwrap();
    for acc in [1e-9, 1e-13] {
        let r = edge_length(
            e,
            RelAccuracy::new(acc).unwrap(),
            &mut Budget::new(20_000_000),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (r.value - 5e3).abs() <= r.error.max(1e-9 * 5e3),
            "{acc:e}: {r:?}"
        );
    }
}

/// The kind `kind` moved by `(at, at, at)`.
fn moved(kind: Kind, at: f64) -> Brep {
    let doc = Document::default();
    let mut d = generate(kind, 0, 2).unwrap().draft;
    let map = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(at, at, at),
    );
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// scx's own integration retry (PF1222) is reported, not hidden: a sphere asked at 1e-14, near
/// rounding itself, whose first attempt gives up, measures owing `ScxRetry`. At 1e-10 it
/// converges on its first attempt and owes nothing, at the origin and far out (PF10174).
#[test]
fn a_measure_made_by_the_retry_owes_scx_retry() {
    let run = |b: &Brep, a: f64| {
        let a = RelAccuracy::new(a).unwrap();
        let budget = || Budget::new(20_000_000);
        let v = volume(b, a, &mut Scratch::new(), &mut budget(), &Stop::new());
        let m = mass(
            b,
            &MassSpec::new(a),
            &mut Scratch::new(),
            &mut budget(),
            &Stop::new(),
        );
        (v.unwrap().owed, m.unwrap().owed)
    };
    for at in [0.0, 1e9] {
        assert_eq!(run(&moved(Kind::Sphere, at), 1e-10), (None, None), "{at:e}");
    }
    let sphere = generate(Kind::Sphere, 1, 2).unwrap().draft;
    let (b, _) = sphere
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    let retried = Some(Owed::ScxRetry);
    assert_eq!(run(&b, 1e-14), (retried, retried));
}

/// A curved body far out measures as it does at the origin, for the same work (PF10174): it
/// is read about its own reference. The moves are powers of two and multiples of one, both
/// sides of the 1,024 sizes from where a face is moved.
#[test]
fn a_far_curved_body_costs_and_states_what_it_does_in_place() {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let run = |b: &Brep| {
        let mut budget = Budget::new(20_000_000);
        let m = mass(b, &spec, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap();
        (m, budget.used())
    };
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        let (near, work) = run(&moved(kind, 0.0));
        for at in [1e3, 4e3, 5e3, 1e5, 1e6, 536_870_912.0] {
            let (far, used) = run(&moved(kind, at));
            let name = kind.name();
            assert_eq!(far.owed, None, "{name} at {at:e}");
            assert!(used <= 2 * work, "{name} at {at:e}: {used} against {work}");
            // the stored origin rounds to its place, which moves a cap by as much
            let placed = f64::EPSILON * at * near.area;
            let miss = (far.volume - near.volume).abs();
            assert!(
                miss <= far.error.volume + near.error.volume + placed,
                "{name} at {at:e}: miss {miss:e}, stated {:e}",
                far.error.volume
            );
        }
    }
}

/// The rounding between the faces is an estimate in a volume's error, and the result says so by
/// itself (PF10375): with every gap proved and nothing else owed, about any point.
#[test]
fn a_volume_says_that_its_rounding_is_estimated() {
    let a = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    for at in [0.0, 1e5] {
        let b = cube(1.0, at);
        for about in [None, Some(Point3::new(at, at, at)), Some(Point3::ORIGIN)] {
            let mut spec = MassSpec::new(a);
            spec.about = about;
            let m = mass(&b, &spec, &mut scratch, &mut Budget::unlimited(), &stop).unwrap();
            assert!(m.rounding_estimated && m.gaps_proved, "{at:e} {about:?}");
            assert_eq!((m.owed, m.area_owed, m.removed_owed), (None, None, None));
        }
        let v = volume(&b, a, &mut scratch, &mut Budget::unlimited(), &stop).unwrap();
        assert!(v.rounding_estimated && v.gaps_proved && v.owed.is_none());
        let s = area(&b, a, &mut scratch, &mut Budget::unlimited(), &stop).unwrap();
        assert!(!s.rounding_estimated);
    }
}

/// A far point's own work is charged beside the integrals', on a memo hit as on a fill, so a
/// budget ends at the same place whichever it is (PF10375).
#[test]
fn a_far_point_is_charged_on_a_memo_hit_too() {
    let (b, stop) = (cube(1.0, 0.0), Stop::new());
    let own = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let far = own.with_about(Point3::new(1e4, 0.0, 0.0));
    let used = |spec: &MassSpec, scratch: &mut Scratch| {
        let mut budget = Budget::unlimited();
        mass(&b, spec, scratch, &mut budget, &stop).unwrap();
        budget.used()
    };
    let mut scratch = Scratch::new();
    let home = used(&own, &mut Scratch::new());
    let fill = used(&far, &mut scratch);
    // six faces of four edges, 17 points an edge
    assert_eq!(fill, home + 6 * 4 * 17);
    assert_eq!(used(&far, &mut scratch), fill);
    let mut short = Budget::new(fill - 1);
    let e = mass(&b, &far, &mut scratch, &mut short, &stop);
    assert!(matches!(e, Err(MassError::Exhausted { .. })), "{e:?}");
}
