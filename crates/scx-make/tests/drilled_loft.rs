// Written for solidcorex. Apache-2.0.
//! A countersunk drill down through a leaning wall whose bore touches the base's outline at one
//! point (row `PF8567`). The solid narrows from a base 15 deep in `y` to a circle of radius 10,
//! 20 higher; the drill (radius 3, its countersink from 3 at `z = 17` out at 45 degrees) stands
//! about the vertical line through `(0, 12)`, so its bore meets the base's outline at `(0, 15)`
//! alone, from inside. The wall leans in over that point, so the bore breaks out of it from the
//! base up.
//!
//! **Truth.** At `z` just over 0 the wall passes `z / 4` inside the bore's far side and the solid
//! is parted there; at `z = 0` the two sides of the opening meet in the point `(0, 15, 0)`. The
//! solid is two lobes meeting at that point: one solid (it runs round the drill's other side)
//! that touches itself at one vertex, `VertexNotManifold { pieces: 2 }` there and nothing else
//! (the 12-15 pinch ruling; solidcore's check names none, docs/12
//! `check-passes-non-manifold-vertex`). A drill a little in or out leaves a clean solid. The
//! part common to both and the two joined have one lobe at the point: clean. The volumes are integrals over the height of the overlap of an ellipse and a circle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
// The operands' geometry and the integral the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Finding, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::cone;

const HEIGHT: f64 = 20.0;
const TOP: f64 = 10.0;
const DEEP: f64 = 15.0;
const BORE: f64 = 3.0;
/// Where the countersink starts, and the drill's ends.
const SINK: f64 = 17.0;
const ENDS: [f64; 2] = [-20.0, 22.0];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The ellipse of semi-axes `a`, `b` about the origin, a quarter at a time from `(a, 0)`.
fn oval(a: f64, b: f64) -> Vec<Segment> {
    let ends = [[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b], [a, 0.0]];
    let p = |[x, y]: [f64; 2]| Point2::new(x, y);
    (ends.windows(2))
        .map(|w| {
            let apex = [w[0][0] + w[1][0], w[0][1] + w[1][1]];
            Segment::conic(p(w[0]), p(apex), p(w[1]), FRAC_1_SQRT_2).unwrap()
        })
        .collect()
}

/// The leaning solid: `wide` its base's other semi-axis; as a cone frustum (`wide` 15) or lofted,
/// its walls nets.
fn leaning(wide: f64, lofted: bool, cx: &mut Cx<'_>) -> Brep {
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    if lofted {
        let sections = [
            Section::new(at(0.0), oval(wide, DEEP)),
            Section::new(at(HEIGHT), oval(TOP, TOP)),
        ];
        return loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
    }
    let mm = Length::from_mm;
    cone(&at(0.0), [mm(wide), mm(TOP)], mm(HEIGHT), cx.doc)
        .unwrap()
        .body
}

/// The drill about the vertical line through `(0, y)`.
fn drill(y: f64, cx: &mut Cx<'_>) -> Brep {
    let out = BORE + ENDS[1] - SINK;
    let p = [
        [0.0, ENDS[0]],
        [BORE, ENDS[0]],
        [BORE, SINK],
        [out, ENDS[1]],
        [0.0, ENDS[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let sides = (0..5).map(|k| Segment::line(p[k], p[(k + 1) % 5]));
    let region = Region::new(sides.collect(), Vec::new(), cx.doc.resolution()).unwrap();
    // the profile's x out from the axis, its y up it
    let f = Frame::new(Point3::new(0.0, y, 0.0), -Vec3::Y, Vec3::X).unwrap();
    revolve(&region, &f, Turn::Full, cx).unwrap().body
}

/// The integral of `f` over `[a, b]` by the midpoint rule on `n` steps.
fn sum(a: f64, b: f64, n: u32, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(n);
    (0..n).map(|i| f(a + (f64::from(i) + 0.5) * h)).sum::<f64>() * h
}

/// The volume common to the solid and the drill: over the height, the disc's chords along `y`
/// cut off at the ellipse's far side (its near side stands clear of the drill).
fn common(wide: f64, y: f64) -> f64 {
    let area = |z: f64| {
        let s = z / HEIGHT;
        let (a, b) = (wide + (TOP - wide) * s, DEEP + (TOP - DEEP) * s);
        let r = BORE + (z - SINK).max(0.0);
        sum(-FRAC_PI_2, FRAC_PI_2, 2000, |t| {
            let (x, half) = (r * t.sin(), r * t.cos());
            let far = b * (1.0 - (x / a) * (x / a)).max(0.0).sqrt();
            ((y + half).min(far) - (y - half)).max(0.0) * half
        })
    };
    sum(0.0, SINK, 1700, area) + sum(SINK, HEIGHT, 300, area)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is one solid, its full check in the mode `proofs` finds the pinch at `pinch` if given and
/// nothing else, and leaves nothing undecided.
fn sound(b: &Brep, proofs: Proofs, pinch: Option<Point3>, wanted: usize, what: &str) {
    let r = with(proofs, |cx| {
        scx_check::contract(b, cx, Contacts::Radial).unwrap();
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert!(
        r.undecided.is_empty() && r.class == Class::Solid,
        "{what}: {r:?}"
    );
    match (pinch, r.list.as_slice()) {
        (None, []) => {}
        (Some(at), [Finding::VertexNotManifold { vertex, pieces: 2 }]) => {
            let p = b.vertex(*vertex).unwrap().point();
            assert!((p - at).length() <= 1e-9, "{what}: the pinch at {p:?}");
        }
        (_, list) => panic!("{what}: {pinch:?} wanted: {list:?}"),
    }
    let solids = b.regions().filter(|x| x.is_solid()).count();
    assert_eq!(solids, wanted, "{what}");
}

/// The results for one solid and one drill, in both modes and in both orders of the operands.
fn all_ways(wide: f64, lofted: bool, y: f64) {
    let at_touch = y == DEEP - BORE;
    let touch = at_touch.then_some(Point3::new(0.0, DEEP, 0.0));
    let cut = common(wide, y);
    let whole = PI * HEIGHT / 6.0 * (2.0 * (wide * DEEP + TOP * TOP) + TOP * (wide + DEEP));
    let sink = ENDS[1] - SINK;
    let out = BORE + sink;
    let tool =
        PI * (BORE * BORE * (SINK - ENDS[0]) + sink / 3.0 * (BORE * BORE + BORE * out + out * out));
    let both = whole + tool - cut;
    let (sub, and, or) = (BooleanOp::Subtract, BooleanOp::Intersect, BooleanOp::Union);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (solid, tool_body) = with(proofs, |cx| (leaning(wide, lofted, cx), drill(y, cx)));
        let mut cases = vec![
            ("drilled", &solid, &tool_body, sub, whole - cut, touch, 1),
            ("common", &solid, &tool_body, and, cut, None, 1),
            ("common, drill first", &tool_body, &solid, and, cut, None, 1),
            ("joined", &solid, &tool_body, or, both, None, 1),
            ("joined, drill first", &tool_body, &solid, or, both, None, 1),
        ];
        // At the touch the drill less the solid is two solids that meet at that point, one
        // leaving the other tangentially: the check says they touch beside it too (row
        // `PF8609`), so it is not held here.
        if !at_touch {
            let parts = if y > DEEP - BORE { 1 } else { 2 };
            cases.push((
                "drill less it",
                &tool_body,
                &solid,
                sub,
                tool - cut,
                None,
                parts,
            ));
        }
        for (name, a, b, op, truth, pinch, solids) in cases {
            let what = format!("{name}, wide {wide}, lofted {lofted}, y {y}, {proofs:?}");
            let done = with(proofs, |cx| boolean(a, b, op, cx).unwrap());
            let told = done.report.warnings.iter();
            let told = told
                .filter(|w| matches!(w.kind, WarningKind::Pinched { .. }))
                .count();
            assert_eq!(told, usize::from(pinch.is_some()), "{what}");
            let made = done.body;
            // cut again well away from the touch, the drilled solid says nothing new (PF8581)
            if pinch.is_some() {
                let again = with(proofs, |cx| {
                    let far = drill(-y, cx);
                    boolean(&made, &far, sub, cx).unwrap()
                });
                let at = |k: WarningKind| match k {
                    WarningKind::Pinched { at } => Some(at[1].mm()),
                    _ => None,
                };
                let told = again.report.warnings.iter().filter_map(|w| at(w.kind));
                assert!(told.clone().all(|y| y < 0.0), "{what}: said again");
                assert_eq!(told.count(), 1, "{what}: the second drill's own touch");
            }
            let v = vol(&made);
            // the midpoint rule's own error is under 4e-8 of the smallest
            assert!((v - truth).abs() <= 1e-7 * truth, "{what}: {v} {truth}");
            sound(&made, proofs, pinch, solids, &what);
        }
    }
}

/// The bore takes the seam between two of the loft's walls away but for its lower end, so the
/// two walls share that vertex alone while their nets still run on into each other along the
/// whole seam: Prove left the pair undecided (`SsiRefused`, `DegenerateForm`).
#[test]
fn a_drill_touching_a_lofts_base_outline_leaves_one_pinched_vertex() {
    all_ways(25.0, true, 12.0);
}

#[test]
fn a_drill_touching_a_frustums_base_outline_leaves_one_pinched_vertex() {
    all_ways(15.0, false, 12.0);
}

#[test]
fn a_drill_touching_a_round_lofts_base_outline_leaves_one_pinched_vertex() {
    all_ways(15.0, true, 12.0);
}

#[test]
fn a_drill_a_little_in_or_out_of_the_touch_leaves_a_clean_solid() {
    all_ways(25.0, true, 11.9);
    all_ways(25.0, true, 12.1);
}
