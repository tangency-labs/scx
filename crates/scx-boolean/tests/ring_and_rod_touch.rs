// Written for solidcorex. Apache-2.0.
//! A rod that touches a ring in one place from outside (#4792): the ring has the radii 50 and 13 about z, the rod the
//! radius 3.
//!
//! **Truth.** The rod stands off the ring by the distance from its axis to the ring's middle circle, less 16. At the
//! touch that is 0, and every other place of the axis is known by it: a rod that never comes nearer shares nothing
//! with the ring, so each body keeps its volume, and the two together have the sum. Past 90 degrees round the tube the
//! ring bends toward the rod, and some rods run into it further along; what those share ([`SHARED`]) is by
//! quadrature, outside of scx: chords of the rod's cross sections within the ring, by Gauss's rule between the places
//! where they start and end, to better than 1e-7. A rod a little in the ring shares a flat lens with it ([`lens`]).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean, intersect};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

const BIG: f64 = 50.0;
const TUBE: f64 = 13.0;
const ROD: f64 = 3.0;

/// Degrees round the tube and degrees of lean.
const PLACES: [f64; 4] = [90.0, 105.0, 120.0, 135.0];
const LEANS: [f64; 3] = [15.0, 30.0, 45.0];

/// A place, a lean, and the volume that the rod there shares with the ring, mm³. Every other rod of the table shares
/// none.
const SHARED: [(f64, f64, f64); 5] = [
    (105.0, 15.0, 3.627_560_2),
    (120.0, 15.0, 13.952_834_3),
    (120.0, 30.0, 0.178_418_3),
    (135.0, 15.0, 32.962_409_5),
    (135.0, 30.0, 3.366_096_8),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The ring, its surface starting `turned` rad round from x.
fn ring(turned: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turned);
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    (torus(&at, mm(BIG), mm(TUBE), &Document::default()).unwrap()).body
}

/// The rod that touches the ring `place` degrees round its tube from the outside over the top, where the ring comes
/// through x = 0. It leans by `lean` degrees from the way of the ring, goes 15 either way and is moved `off` from the
/// ring.
fn rod(place: f64, lean: f64, off: f64) -> Brep {
    let (s, c) = fmath::sin_cos(place.to_radians());
    let (sl, cl) = fmath::sin_cos(lean.to_radians());
    let (out, along) = (Vec3::new(0.0, c, s), Vec3::new(cl, -sl * s, sl * c));
    let start = Point3::new(0.0, BIG, 0.0) + out * (TUBE + ROD + off) + along * -15.0;
    rod_from(start, along, out, 30.0)
}

fn rod_from(start: Point3, along: Vec3, across: Vec3, long: f64) -> Brep {
    let at = Frame::new(start, along, across).unwrap();
    (cylinder(&at, mm(ROD), mm(long), &Document::default()).unwrap()).body
}

fn volume(body: &Brep) -> f64 {
    let (rel, mut budget) = (RelAccuracy::new(1e-11).unwrap(), Budget::unlimited());
    (scx_mass::volume(body, rel, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap()).value
}

/// What the ring and a rod share that is `deep` mm into it, `place` degrees round the tube and leaning by `lean`, mm³. By
/// the curvatures: beside the place the two lie `deep - h(x, y) / 2` in each other, `h` the sum of the ring's form and the
/// rod's, and a lens of that kind holds `π deep² / √det h`.
fn lens(place: f64, lean: f64, deep: f64) -> f64 {
    let c = fmath::cos(place.to_radians());
    let (sl, cl) = fmath::sin_cos(lean.to_radians());
    // along the ring's way, and round its tube
    let (way, round) = (c / (BIG + TUBE * c), 1.0 / TUBE);
    let (a, b, d) = (way + sl * sl / ROD, sl * cl / ROD, round + cl * cl / ROD);
    PI * deep * deep / (a * d - b * b).sqrt()
}

/// What is wrong, if anything, with the ring and the rod cut from each other, joined and what they share, in both orders
/// and with both kinds of proofs, where they share `shared`. Where that is nothing, both keep their faces and no curve
/// comes out of [`intersect`], and the results pass the full check.
fn wrong(ring: &Brep, rod: &Brep, shared: f64) -> Vec<String> {
    let (doc, stop) = (Document::default(), Stop::new());
    let (own, other) = (volume(ring), volume(rod));
    let apart = shared == 0.0;
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for (a, b, op, want, faces) in [
            (ring, rod, BooleanOp::Subtract, own - shared, 1),
            (rod, ring, BooleanOp::Subtract, other - shared, 3),
            (ring, rod, BooleanOp::Union, own + other - shared, 4),
            (rod, ring, BooleanOp::Union, own + other - shared, 4),
            (ring, rod, BooleanOp::Intersect, shared, 0),
            (rod, ring, BooleanOp::Intersect, shared, 0),
        ] {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = match boolean(a, b, op, &mut cx) {
                Ok(done) => done.body,
                Err(e) => {
                    all.push(format!("{op:?}, {proofs:?}: {e:?}"));
                    continue;
                }
            };
            let n = body.faces().count();
            let got = if n == 0 { 0.0 } else { volume(&body) };
            let near = if op == BooleanOp::Intersect {
                (0.01 * want).min(1e-5)
            } else {
                1e-5
            };
            if (got - want).abs() > near || (apart && n != faces) {
                all.push(format!(
                    "{op:?}, {proofs:?}: {got} mm³, {n} faces, not {want}"
                ));
            }
            if apart && n > 0 {
                let plain = Settings::new();
                let mut cx = Cx::new(&doc, &plain, &mut scratch, &stop, &NoTrace);
                let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                if !full.is_clean() {
                    all.push(format!(
                        "{op:?}, {proofs:?}: {:?} {:?}",
                        full.list, full.undecided
                    ));
                }
            }
        }
        for (a, b) in [(ring, rod), (rod, ring)] {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match intersect(a, b, &mut cx).map(|m| m.body.edges().count()) {
                Ok(n) if (n == 0) == apart => {}
                other => all.push(format!("the curves, {proofs:?}: {other:?}")),
            }
        }
    }
    all
}

fn assert_right(all: &[(String, Vec<String>)]) {
    let bad: Vec<_> = all.iter().filter(|a| !a.1.is_empty()).collect();
    assert!(
        bad.is_empty(),
        "{} of {} wrong:\n{bad:#?}",
        bad.len(),
        all.len()
    );
}

/// Every place and lean of the table. 120 degrees with a lean of 30 or 45 were refused: the field's bound for a touch
/// was taken over the box of a quarter of the ring, which the rod's axis goes through there.
#[test]
fn a_rod_that_touches_a_ring_is_cut_and_joined_everywhere() {
    let whole = ring(0.0);
    let all: Vec<_> = (PLACES.iter())
        .flat_map(|&place| LEANS.map(|lean| (place, lean)))
        .map(|(place, lean)| {
            let shared = SHARED.iter().find(|s| (s.0, s.1) == (place, lean));
            let wrong = wrong(&whole, &rod(place, lean, 0.0), shared.map_or(0.0, |s| s.2));
            (format!("{place} round the tube, leaning {lean}"), wrong)
        })
        .collect();
    assert_right(&all);
}

/// The same rod moved a little away from the ring and a little into it. By less than the resolution it still touches, and
/// shares nothing. 1e-9 mm in, where the surfaces share a loop 1e-4 mm wide, it was refused; and the joined body said it
/// touched in one place where the full check found another.
#[test]
fn a_rod_moved_by_a_hair_keeps_its_touch_within_the_resolution_only() {
    let whole = ring(0.0);
    let (place, lean) = (120.0, 45.0);
    let moves = [
        1e-3, 1e-4, 1.5e-5, 5e-6, 1e-9, -1e-9, -1e-8, -1e-7, -5e-6, -1.5e-5, -1e-4, -1e-3,
    ];
    let all = moves.map(|off| {
        let shared = if off < -1e-5 {
            lens(place, lean, off)
        } else {
            0.0
        };
        let wrong = wrong(&whole, &rod(place, lean, off), shared);
        (format!("{off:e} away"), wrong)
    });
    assert_right(&all);
}

/// 123 degrees round the tube with a lean of 25 the rod touches the ring, enters it 0.61 mm further along, and is never
/// 1e-5 mm away from it in between: no touch to be told from the crossing. It is refused, and by name.
#[test]
fn a_rod_that_enters_the_ring_right_beside_its_touch_is_refused_by_name() {
    let (doc, settings, stop, mut scratch) = (
        Document::default(),
        Settings::new(),
        Stop::new(),
        Scratch::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let refused = boolean(
        &ring(0.0),
        &rod(123.0, 25.0, 0.0),
        BooleanOp::Subtract,
        &mut cx,
    );
    let why = format!("{:?}", refused.unwrap_err());
    assert!(
        why.contains("SsiPair") && why.contains("Unresolved"),
        "{why}"
    );
}
