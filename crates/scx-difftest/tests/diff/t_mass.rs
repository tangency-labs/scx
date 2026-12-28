// Written for solidcorex. Apache-2.0.
//! `scx-mass` (research 72 MA1) against the pin's `mass::integrator::properties`
//! (`brep_volume_default`, `brep_area`, `brep_mass_properties_default`) on the seed-0
//! primitives the pin also builds (`t_bodies`): the volume, the area and the centroid.
//! Each side is judged against the closed form (`scx_testkit::solid`), not against the
//! other: both must hold the accuracy asked; the misses are printed side by side.

use scx_brep::Document;
use scx_brep::op::Scratch;
use scx_mass::{MassSpec, RelAccuracy, area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::solid;

#[cfg(scx_pin_recorder)]
use crate::pin_cache;
#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self as pc, Pins};

const ACCURACIES: [f64; 3] = [1e-6, 1e-9, 1e-11];

fn cases() -> [(Kind, solid::Solid); 5] {
    [
        (Kind::Block, solid::block(1.0, 1.0, 1.0).unwrap()),
        (Kind::Cylinder, solid::cylinder(1.0, 2.0).unwrap()),
        (Kind::Cone, solid::cone(1.0, 0.0, 1.0).unwrap()),
        (Kind::Sphere, solid::sphere(1.0).unwrap()),
        (Kind::Torus, solid::torus(2.0, 1.0).unwrap()),
    ]
}

// The pin's side: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10, QK13). The
// recorded answer is the pin's volume, area and centroid at an accuracy on a body.

// pin driver: begin
#[cfg(scx_pin_recorder)]
mod pin_side {
    use scx_testkit::bodies::Kind;
    use solidcore::Kernel;
    use solidcore::mass::integrator::properties as pin;
    use solidcore::primitive::api_primitives as ap;

    fn pin_body(kind: Kind, k: &mut Kernel) -> solidcore::Brep {
        let o = solidcore::Point3::new(0.0, 0.0, 0.0);
        match kind {
            Kind::Block => ap::create_box(k, o, 1.0, 1.0, 1.0),
            Kind::Cylinder => ap::create_cylinder(k, o, 1.0, 2.0),
            Kind::Cone => ap::create_cone(k, o, 1.0, 0.0, 1.0),
            Kind::Sphere => ap::create_sphere(k, o, 1.0),
            _ => ap::create_torus(k, o, 2.0, 1.0),
        }
        .unwrap()
    }

    /// The pin's `(volume, area, centroid)` of the body `kind` at accuracy `acc`.
    pub fn pin_answer(kind: Kind, acc: f64) -> (f64, f64, [f64; 3]) {
        let mut k = Kernel::new(&solidcore::KernelOptions::default());
        // The pin as SolidCraft runs it: every upstream fix on (PF5804).
        k.fixes = solidcore::kernel::UpstreamFixes::all();
        let mut p = pin_body(kind, &mut k);
        let v = pin::brep_volume_default(&k, &mut p, acc).unwrap();
        let a = pin::brep_area(&k, &mut p, acc).unwrap();
        let pm = pin::brep_mass_properties_default(
            &k,
            &mut p,
            acc,
            1.0,
            solidcore::Point3::new(0.0, 0.0, 0.0),
        )
        .unwrap();
        (v, a, [pm.centroid.x, pm.centroid.y, pm.centroid.z])
    }
}

const PIN_RECORD: &str = "mass_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_mass.rs"];

/// What the pin is given: the body and the accuracy.
fn case_name(kind: Kind, acc: f64) -> String {
    format!("{}-{acc:e}", kind.name())
}

/// Records the pin's answer on every body and accuracy (the recorder's `mass`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("mass", PIN_RECORD, &PIN_DRIVERS);
    let jobs: Vec<(Kind, f64)> = cases()
        .iter()
        .flat_map(|(kind, _)| ACCURACIES.map(|acc| (*kind, acc)))
        .collect();
    pin_cache::par(
        &jobs,
        || {},
        |&(kind, acc)| {
            pins.record(
                &case_name(kind, acc),
                pc::hash(&case_name(kind, acc)),
                || pin_side::pin_answer(kind, acc),
                |&(v, a, c)| {
                    let mut e = Enc::default();
                    for x in [v, a, c[0], c[1], c[2]] {
                        e.f(x);
                    }
                    e.0
                },
            );
        },
    );
    pins.finish();
}
// pin driver: end

#[cfg(not(scx_pin_recorder))]
fn centroid_misses(
    ours: [f64; 3],
    pin: [f64; 3],
    truth: [f64; 3],
    acc: f64,
) -> Result<[f64; 2], String> {
    // f64::max would discard a single NaN and could report zero error.
    for (side, c) in [("ours", ours), ("pin", pin), ("truth", truth)] {
        if !c.into_iter().all(f64::is_finite) {
            return Err(format!("{side} non-finite centroid {c:?}"));
        }
    }
    let check = |side: &str, c: [f64; 3]| {
        let miss = (0..3).map(|i| (c[i] - truth[i]).abs()).fold(0.0, f64::max);
        if miss <= acc * 4.0 {
            Ok(miss)
        } else {
            Err(format!("{side} centroid {c:?}, miss {miss:e}"))
        }
    };
    Ok([check("ours", ours)?, check("pin", pin)?])
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn mass_centroids_require_three_finite_coordinates_on_each_side() {
    let cube = [0.5; 3];
    let acc = 1e-11;
    assert_eq!(centroid_misses(cube, cube, cube, acc), Ok([0.0; 2]));
    let near = [0.5 + 2.0 * acc; 3];
    assert!(centroid_misses(near, near, cube, acc).is_ok());
    for axis in 0..3 {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.501] {
            let mut changed = cube;
            changed[axis] = value;
            assert!(centroid_misses(changed, cube, cube, acc).is_err());
            assert!(centroid_misses(cube, changed, cube, acc).is_err());
            assert!(centroid_misses(cube, cube, changed, acc).is_err());
        }
    }
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn mass_against_pin_and_truth() {
    let doc = Document::default();
    for (kind, want) in cases() {
        let b = generate(kind, 0, 1).unwrap().draft;
        let b = b.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let pins = Pins::open("mass", PIN_RECORD, &PIN_DRIVERS);
        let (wv, wa) = (want.volume(), want.area);
        let wc = want.moments.centroid();
        for acc in ACCURACIES {
            let r = RelAccuracy::new(acc).unwrap();
            let ours_v = volume(
                &b,
                r,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let ours_a = area(
                &b,
                r,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let spec = MassSpec::new(r).with_about(Point3::new(0.0, 0.0, 0.0));
            let m = mass(
                &b,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let ours_c = m.centroid().unwrap();
            let (pin_v, pin_a, pin_c) = pins.answer(
                &case_name(kind, acc),
                pc::hash(&case_name(kind, acc)),
                |d| Ok((d.f()?, d.f()?, [d.f()?, d.f()?, d.f()?])),
            );
            let ours_c = [ours_c.x, ours_c.y, ours_c.z];
            let name = kind.name();
            let [ours_miss, pin_miss] = centroid_misses(ours_c, pin_c, wc, acc)
                .map_err(|why| format!("{name} {acc:e}: {why}"))
                .unwrap();
            eprintln!(
                "{name} {acc:e}: volume miss ours {:e} pin {:e}; area ours {:e} pin {:e}; centroid ours {:e} pin {:e}",
                (ours_v - wv).abs(),
                (pin_v - wv).abs(),
                (ours_a - wa).abs(),
                (pin_a - wa).abs(),
                ours_miss,
                pin_miss,
            );
            let scale = wa.max(wv);
            assert!(
                (ours_v - wv).abs() <= acc * scale,
                "{name} {acc:e}: ours volume {ours_v}"
            );
            assert!(
                (ours_a - wa).abs() <= acc * wa,
                "{name} {acc:e}: ours area {ours_a}"
            );
            // The pin is held to the same bar; it is the comparison, not the reference.
            assert!(
                (pin_v - wv).abs() <= acc * scale,
                "{name} {acc:e}: pin volume {pin_v}"
            );
            assert!(
                (pin_a - wa).abs() <= acc * wa,
                "{name} {acc:e}: pin area {pin_a}"
            );
        }
    }
}
