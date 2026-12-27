// Written for solidcorex. Apache-2.0.
//! A round's laws by tangent chain (`each`, PF8126) on the pin: what its calls take is asked of
//! them, and only laws on several chains, which no call takes, are left unasked.

#![allow(clippy::unwrap_used)]

use scx_lab::points::{Agreement, Answer, agreement};
use scx_lab::run::Scope;
use scx_lab::{Mode, Point};
use scx_lab_pin::{SideBySide, compare_point};

/// Both kernels' answers to `options` on `edges` of a half cylinder of radius 10, its top arc in
/// two edges, or of a box 40 x 20 x 10.
fn rounded(edges: &str, options: &str) -> SideBySide {
    rounded_from(edges, 2.0, options)
}

/// [`rounded`] with the radius `r0` at the law's start, not 2.
fn rounded_from(edges: &str, r0: f64, options: &str) -> SideBySide {
    let source = format!(
        "describe(\"t\", \"t\");
        let z = [0.0, 0.0, 1.0];
        let x = [1.0, 0.0, 0.0];
        let o = [0.0, 0.0, 0.0];
        let cyl = cylinder(frame(o, z, x), 10.0, 10.0);
        let half = subtract(cyl, box(frame([-20.0, -20.0, -1.0], z, x), 20.0, 40.0, 12.0));
        let block = box(frame(o, z, x), 40.0, 20.0, 10.0);
        let arc = between(face(cyl, \"+z\"), face(cyl, \"side\"));
        let front = between(face(block, \"+z\"), face(block, \"-y\"));
        let back = between(face(block, \"+z\"), face(block, \"+y\"));
        show(round({edges}, {r0:?}, #{{ {options} }}));"
    );
    compare_point(
        &source,
        &Point::default(),
        Mode::Sample,
        Scope::Full,
        &|| 0.0,
    )
    .unwrap()
}

/// The volumes of scx and of the pin.
fn volumes(s: &SideBySide) -> [f64; 2] {
    let scx = s.scx.modes[0].volume.unwrap().0;
    let pin = s.pin.volume.clone().unwrap().unwrap();
    [scx, pin]
}

/// One chain with `each` is a law on that chain: the pin is asked and answers as it does
/// without `each`. A half cylinder's top arc in two edges, by a law of one radius, is built by
/// both kernels; by a law from 2 to 3 the pin refuses it itself. The round of 2 takes
/// `pi (10 a - m)` from the half cylinder of radius and length 10, `a = 4 - pi` its section and `m = 8 (10 - 3
/// pi) / 12` that section's moment about the wall. The pin rounds the body as its record reads back
/// (PF8063), and is 4.4e-4 under that.
#[test]
fn a_law_on_each_of_one_chain_is_asked_of_the_pin() {
    let arc = |r1: &str, each: &str| {
        let law = format!("law: [[1.0, {r1}]], start: [0.0, -10.0, 10.0]{each}");
        rounded("half, arc", &law)
    };
    let (plain, each) = (
        volumes(&arc("2.0", "")),
        volumes(&arc("2.0", ", each: true")),
    );
    let pi = std::f64::consts::PI;
    let truth = 500.0 * pi - pi * (10.0 * (4.0 - pi) - 8.0 * (10.0 - 3.0 * pi) / 12.0);
    for [scx, pin] in [plain, each] {
        assert!((scx - truth).abs() < 1e-7, "{truth}: {plain:?} {each:?}");
        assert!((pin - truth).abs() < 1e-3, "{truth}: {plain:?} {each:?}");
        assert!((pin - plain[1]).abs() < 1e-7, "{plain:?} {each:?}");
    }
    for each in ["", ", each: true"] {
        let refused = arc("3.0", each).pin.not_made.unwrap();
        assert_eq!(
            (refused.kind.as_str(), refused.name.as_str()),
            ("pin", "BlendFailed"),
            "{each}"
        );
    }
}

/// One edge with a law of its own in `each`: both kernels take that law, its radius, stations
/// and start in place of the round's, and build what the same law given plainly does.
#[test]
fn one_edges_own_law_reaches_the_pin() {
    let outer = "law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0]";
    let own = "radius: 3.0, law: [[0.25, 5.0], [1.0, 4.0]], start: [40.0, 0.0, 10.0]";
    let got = volumes(&rounded(
        "block, front",
        &format!("{outer}, each: [#{{ {own} }}]"),
    ));
    // the same with the radius moved to the round itself
    let own = own.replace("radius: 3.0, ", "");
    let want = volumes(&rounded_from("block, front", 3.0, &own));
    let round = volumes(&rounded("block, front", outer));
    for (k, v) in got.iter().enumerate() {
        assert!((v - want[0]).abs() < 1e-7, "{got:?} {want:?}");
        assert!((v - want[k]).abs() < 1e-7, "{got:?} {want:?}");
        assert!((v - round[k]).abs() > 100.0, "{got:?} {round:?}");
    }
}

/// Two chains, a law on each: no call of the pin takes them, so it is not asked, and the lab's
/// own refusal says so: neither a match with scx's body nor a win for it. scx takes off twice
/// what one edge's round does.
#[test]
fn laws_on_two_chains_are_not_asked_of_the_pin() {
    let law = "law: [[1.0, 3.0]], start: [0.0, 0.0, 10.0]";
    let one = volumes(&rounded("block, front", law));
    let two = rounded("block, [front, back]", &format!("{law}, each: true"));
    let scx = two.scx.modes[0].volume.unwrap().0;
    assert!(
        (scx - (2.0 * one[0] - 8000.0)).abs() < 1e-7,
        "{scx} {one:?}"
    );
    let refused = two.pin.not_made.as_ref().unwrap();
    assert_eq!(
        (refused.kind.as_str(), refused.name.as_str()),
        ("unsupported", "lab_no_call_law_on_each_chain")
    );
    let [scx, pin] = [
        Answer::of_scx(&two.scx.modes[0]),
        scx_lab_pin::points::answer_of_pin(&two.pin),
    ];
    assert!(scx.valid());
    assert!(matches!(agreement(&scx, &pin), Agreement::Differ(_)));
}
