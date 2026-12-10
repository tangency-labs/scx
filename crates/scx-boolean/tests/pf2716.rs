// Written for solidcorex. Apache-2.0.
//! Row `PF2716`: SolidCraft's `fuzz_seed_185_pattern_builds`, step 3. A plate 47.5 x 55 x 5
//! carries a boss r 7.5, 17.5 high, centred on its x = 47.5 side at y = 37.5; a pin r 2.5 along
//! +y from y = 15 to 37.5, its axis at x = 54.9956 and z = 15, is cut from it. The pin's top
//! ruling lies in the boss's top (z = 17.5), so the cut touches the top along the ruling from
//! the boss's rim (y = 37.2445) to the pin's end (y = 37.5): the exact difference meets itself
//! there, an edge of four fins. Between that ruling and the rim, 4.4e-3 away, the top and the
//! pin's wall bound a flap at most 3.8e-6 thick (at the pin's end), under the 1e-5 resolution.
//! At that resolution the flap is a strip (`classify::strips`): its two faces are one place and
//! both go, so the ruling is a tangent edge of two fins. The strip test read the pin's piece over
//! its pcurves' box, which the boss's rim, charted on the pin's wall through the turned frames
//! SolidCraft gives both cylinders, widened 16 times (a 3e-4 gap): the flap stayed, its faces
//! tied at the pin's end, and the cut was refused `NonManifold`. With the seams on the axes it
//! built. At a finer resolution the flap stands on an edge of four fins, as the pin keeps it.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The pin's axis in SolidCraft's step: its top ruling 4.4e-3 inside the boss's rim.
const PIN_X: f64 = 54.995646772172904;

/// SolidCraft's seam directions: the boss's (about +z), the pin's (about +y).
const BOSS_SEAM: [f64; 3] = [0.8178681931579773, 0.5754056122601738, 0.0];
const PIN_SEAM: [f64; 3] = [-0.8178681931579774, 0.0, 0.5754056122601738];

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate with its boss: the plate and the boss less the boss's half inside the plate,
/// `pi 56.25 (17.5 - 2.5)`.
fn part_volume() -> f64 {
    47.5 * 55.0 * 5.0 + PI * 56.25 * 15.0
}

/// The volume the pin at `x0` takes from the boss, independently: over the pin's section, the
/// boss's depth along y below its centre line, `sqrt(7.5^2 - (x - 47.5)^2)`, integrated by
/// Simpson's rule in the pin's angle (x = `x0` + 2.5 sin t) up to the boss's side at x = 55.
fn cut_volume(x0: f64) -> f64 {
    let f = |t: f64| {
        let x = x0 + 2.5 * fmath::sin(t);
        let depth = (56.25 - (x - 47.5) * (x - 47.5)).max(0.0).sqrt();
        2.0 * 6.25 * fmath::cos(t) * fmath::cos(t) * depth
    };
    let (a, b) = (-FRAC_PI_2, fmath::asin((55.0 - x0) / 2.5));
    let n = 200_000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f64::from(if i % 2 == 1 { 4 } else { 2 }) * f(a + f64::from(i) * h))
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The plate with its boss, and the pin at `x`, with SolidCraft's seams where `turned`.
fn operands(x: f64, turned: bool, doc: Document) -> (Brep, Brep) {
    let [boss_seam, pin_seam] = if turned {
        [BOSS_SEAM, PIN_SEAM]
    } else {
        [[1.0, 0.0, 0.0]; 2]
    };
    let (mm, up) = (Length::from_mm, [0.0, 0.0, 1.0]);
    let plate = block(
        &frame([0.0; 3], up, [1.0, 0.0, 0.0]),
        [47.5, 55.0, 5.0].map(mm),
        &doc,
    )
    .unwrap()
    .body;
    let boss = cylinder(
        &frame([47.5, 37.5, 0.0], up, boss_seam),
        mm(7.5),
        mm(17.5),
        &doc,
    )
    .unwrap()
    .body;
    let part = boolean(
        &plate,
        &boss,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let pin = cylinder(
        &frame([x, 15.0, 15.0], [0.0, 1.0, 0.0], pin_seam),
        mm(2.5),
        mm(22.5),
        &doc,
    )
    .unwrap()
    .body;
    (part, pin)
}

/// `part` less `pin`, held to the full check as a solid, with its face count and its number of
/// edges of four fins.
fn cut(part: &Brep, pin: &Brep, doc: Document, label: &str) -> (Brep, usize, usize) {
    let body = boolean(part, pin, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{label}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{label}");
    assert!(found.list.is_empty(), "{label}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{label}: {:?}", found.undecided);
    let faces = body.faces().count();
    let fours = body.edges().filter(|e| e.fins().len() == 4).count();
    (body, faces, fours)
}

#[test]
fn solidcraft_s_fuzz_seed_185_cut_builds_without_its_flap() {
    let part = read(include_str!("data/pf2716/a.txt"));
    let pin = read(include_str!("data/pf2716/b.txt"));
    let doc = Document::default();
    let (body, faces, fours) = cut(&part, &pin, doc, "records");
    assert_eq!((faces, fours), (11, 0));
    let want = part_volume() - cut_volume(PIN_X);
    let got = volume(&body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

#[test]
fn the_flap_under_the_resolution_goes_whichever_way_the_seams_face() {
    let doc = Document::default();
    let want = part_volume() - cut_volume(PIN_X);
    for turned in [false, true] {
        let label = format!("seams turned {turned}");
        let (part, pin) = operands(PIN_X, turned, doc);
        let (body, faces, fours) = cut(&part, &pin, doc, &label);
        assert_eq!((faces, fours), (11, 0), "{label}");
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{label}: {got} against {want}"
        );
    }
}

#[test]
fn a_flap_past_the_resolution_stands_on_an_edge_of_four_fins() {
    // At a finer resolution the 3.8e-6 flap is a solid of its own beside the touch; at the
    // default one, a pin 1e-2 inside the rim leaves a flap 2e-5 thick, past it too.
    let fine = Document::with_resolution(Resolution::new(Length::from_mm(1e-7)).unwrap());
    for (x, doc) in [(PIN_X, fine), (54.99, Document::default())] {
        let label = format!("pin at {x}, resolution {:?}", doc.resolution());
        let (part, pin) = operands(x, true, doc);
        let (body, faces, fours) = cut(&part, &pin, doc, &label);
        assert_eq!((faces, fours), (12, 1), "{label}");
        let want = part_volume() - cut_volume(x);
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{label}: {got} against {want}"
        );
    }
}
