// Written for solidcorex. Apache-2.0.
//! Two balls of radius 5 overlapping by 1e-6 (brep-bench `tangent/thin-lens`, CO8, 74 §77).
//!
//! Under the default 1e-5 resolution the balls meet within coincidence at a touch, and their
//! common lens is 1e-6 thick: thinner than the resolution, it does not exist (Brett 12-12,
//! PF3173), so the intersection is empty, as the pin answers, but named by a removal warning
//! and recorded with a bound covering the lens's closed-form volume. A union or a subtraction
//! there differs from the truth by less than the resolution and is built. Under a 1e-7
//! resolution the lens is built and holds its closed forms.
//!
//! The empty answers stay answers: `A - A`, disjoint `A ∩ B` and a cut that takes all.
//!
//! `MR1q` (74 §106): the same lens a million out is read as in place (gone, named and
//! recorded), and a cube less a copy of itself raised by less than the resolution (stage 4
//! reads the faces coincident) is empty, named and recorded the same way, not returned empty
//! unnamed.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

const R: f64 = 5.0;

fn doc(res: f64) -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap())
}

fn at(c: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ball(c: [f64; 3], doc: Document) -> Brep {
    sphere(&at(c), Length::from_mm(R), &doc).unwrap().body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    run_done(a, b, op, doc).map(|d| d.body)
}

/// The result with its report; a non-empty body held to the contract (an empty answer has
/// none to check: [`crate::x::gone`] checks it instead).
fn run_done(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    doc: Document,
) -> Result<Done<NoItems>, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    Ok(done)
}

fn measure(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} against {want}"
    );
}

/// The lens of two balls of radius `R`, centres `d` apart: `π(4R + d)(2R − d)²/12`, and its
/// two caps' area `2·2πR(R − d/2)`.
fn lens(d: f64) -> (f64, f64) {
    let h = 2.0 * R - d;
    (
        PI * (4.0 * R + d) * h * h / 12.0,
        4.0 * PI * R * (R - d / 2.0),
    )
}

#[test]
fn a_lens_thinner_than_the_resolution_is_gone_named_and_recorded() {
    let doc = doc(1e-5);
    let d = 9.999_999;
    let a = ball([0.0; 3], doc);
    let b = ball([d, 0.0, 0.0], doc);
    let (lv, _) = lens(d);
    // Both orders: empty, named, the record's bound covering the lens.
    for (x, y, what) in [(&a, &b, "a b"), (&b, &a, "b a")] {
        let got = run_done(x, y, BooleanOp::Intersect, doc).unwrap();
        crate::x::gone(&got, lv, what);
    }
    // A union or a subtraction differs from its truth by less than the resolution.
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let ball_a = 4.0 * PI * R * R;
    let (lv, la) = lens(d);
    let (v, ar) = measure(&run(&a, &b, BooleanOp::Union, doc).unwrap());
    close(v, 2.0 * ball_v - lv, 1e-9, "union volume");
    close(ar, 2.0 * ball_a - la, 1e-6, "union area");
    let (v, _) = measure(&run(&a, &b, BooleanOp::Subtract, doc).unwrap());
    close(v, ball_v - lv, 1e-9, "subtract volume");
}

#[test]
fn a_finer_resolution_builds_the_true_lens() {
    for res in [1e-7, 1e-8] {
        let doc = doc(res);
        let d = 9.999_999;
        let a = ball([0.0; 3], doc);
        let b = ball([d, 0.0, 0.0], doc);
        let (want_v, want_a) = lens(d);
        let (v, ar) = measure(&run(&a, &b, BooleanOp::Intersect, doc).unwrap());
        close(v, want_v, 1e-6, &format!("lens volume at {res}"));
        close(ar, want_a, 1e-6, &format!("lens area at {res}"));
    }
}

#[test]
fn exactly_tangent_and_apart_balls_intersect_to_nothing() {
    let doc = doc(1e-5);
    for d in [10.0, 10.0 + 1e-6] {
        let a = ball([0.0; 3], doc);
        let b = ball([d, 0.0, 0.0], doc);
        let got = run(&a, &b, BooleanOp::Intersect, doc).unwrap();
        assert_eq!(got.faces().count(), 0, "{d}");
        assert!(got.regions().all(|r| !r.is_solid()), "{d}");
    }
}

#[test]
fn empty_answers_stay_answers() {
    let doc = Document::default();
    let cube = |o: [f64; 3], s: f64| block(&at(o), [Length::from_mm(s); 3], &doc).unwrap().body;
    let empty = |b: &Brep, what: &str| {
        assert_eq!(b.faces().count(), 0, "{what}");
        assert!(b.regions().all(|r| !r.is_solid()), "{what}");
    };
    // A − A of one body (the closed form) and of a copy (the pipeline).
    let a = cube([0.0; 3], 10.0);
    let copy = cube([0.0; 3], 10.0);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    empty(
        &boolean(&a, &a, BooleanOp::Subtract, &mut cx).unwrap().body,
        "a - a",
    );
    empty(
        &run(&a, &copy, BooleanOp::Subtract, doc).unwrap(),
        "a - copy",
    );
    // A body and its copy united: all faces coincident, the guard's one asking case.
    let (v, _) = measure(&run(&a, &copy, BooleanOp::Union, doc).unwrap());
    close(v, 1000.0, 1e-12, "a + copy");
    // Disjoint parts intersected, and a cut by a tool that holds the whole part.
    let far = cube([20.0, 0.0, 0.0], 5.0);
    empty(
        &run(&a, &far, BooleanOp::Intersect, doc).unwrap(),
        "disjoint",
    );
    let big = cube([-1.0; 3], 12.0);
    empty(&run(&a, &big, BooleanOp::Subtract, doc).unwrap(), "cut all");
}

#[test]
fn a_wall_thinned_to_the_resolution_at_a_touch_is_kept() {
    // A ball inside a box whose face it stops 1e-6 short of, and one it passes by 1e-6: the
    // box less the ball is one solid either way. Since PF2787 the wall within the resolution
    // at the touch is opened (a mouth where the face and the ball part by the zone), its
    // volume under the closed form's accuracy here (`thin_at_the_zone` checks the record).
    let doc = doc(1e-5);
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    for gap in [1e-6, -1e-6] {
        let x = 2.0 * R + 1.0 + gap;
        let size = [
            Length::from_mm(x),
            Length::from_mm(12.0),
            Length::from_mm(12.0),
        ];
        let boxed = block(&at([-6.0; 3]), size, &doc).unwrap().body;
        let a = ball([0.0; 3], doc);
        let (v, _) = measure(&run(&boxed, &a, BooleanOp::Subtract, doc).unwrap());
        // Past the face, the ball's cap of height 1e-6 is not in the box.
        let h = (-gap).max(0.0);
        let cap = PI * h * h * (3.0 * R - h) / 3.0;
        close(
            v,
            144.0 * x - (ball_v - cap),
            1e-9,
            &format!("box less ball, gap {gap}"),
        );
    }
}

#[test]
fn a_lens_a_million_out_is_read_as_in_place() {
    // MR1q (74 §106): the guard read the feet's offset against `1e-12` times the distance
    // from the origin, so a million out the 1e-6 lens was "rounding" and came back empty
    // unnamed. Read as in place, it is gone, named and recorded (PF3173).
    let doc = doc(1e-5);
    let d = 9.999_999;
    let o = [1.0e6, -1.0e6, 1.0e6];
    let a = ball(o, doc);
    let b = ball([o[0] + d, o[1], o[2]], doc);
    let (lv, _) = lens(d);
    let got = run_done(&a, &b, BooleanOp::Intersect, doc).unwrap();
    crate::x::gone(&got, lv, "a million out");
    // The union is still built, within its far rounding of the closed form.
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let (v, _) = measure(&run(&a, &b, BooleanOp::Union, doc).unwrap());
    close(v, 2.0 * ball_v - lv, 1e-6, "far union volume");
}

/// A cube of side `s` at the origin and a copy raised by `t` along `z`.
fn cube_and_raised(s: f64, t: f64, doc: Document) -> (Brep, Brep) {
    let cube = |z: f64| {
        block(&at([0.0, 0.0, z]), [Length::from_mm(s); 3], &doc)
            .unwrap()
            .body
    };
    (cube(0.0), cube(t))
}

#[test]
fn a_cube_less_itself_raised_within_the_resolution_is_gone_and_named() {
    // MR1q (74 §106): brep-bench `small-cube-raised-a-hundredth-cut` at 0.3 its size. The
    // copy's bottom stands 4.5e-6 over the cube's, within the 1e-5 resolution, so stage 4
    // finds the two coincident; the slab between them is all the cut keeps, thinner than
    // the resolution. It was returned empty unnamed, then refused by name; since PF3173
    // (Brett 12-12) it is gone: empty, named, the record covering the slab `s² t`.
    let (s, t) = (4.5e-4, 4.5e-6);
    let doc = doc(1e-5);
    let (a, b) = cube_and_raised(s, t, doc);
    let got = run_done(&a, &b, BooleanOp::Subtract, doc).unwrap();
    crate::x::gone(&got, s * s * t, "cube less itself raised");
    // The common part and the union join the slab to solid on one side: built, each face
    // within the resolution of the truth, so the volume within the zone times the area.
    let zone = 1e-5;
    for (op, want_v, want_a) in [
        (
            BooleanOp::Intersect,
            s * s * (s - t),
            2.0 * s * s + 4.0 * s * (s - t),
        ),
        (
            BooleanOp::Union,
            s * s * (s + t),
            2.0 * s * s + 4.0 * s * (s + t),
        ),
    ] {
        let (v, _) = measure(&run(&a, &b, op, doc).unwrap());
        assert!(
            (v - want_v).abs() <= zone * want_a,
            "{op:?}: {v} against {want_v}"
        );
    }
    // Under a resolution below the gap the slab is a body, and holds its closed form.
    let fine = doc_fine();
    let (a, b) = cube_and_raised(s, t, fine);
    let (v, ar) = measure(&run(&a, &b, BooleanOp::Subtract, fine).unwrap());
    close(v, s * s * t, 1e-9, "slab volume");
    close(ar, 2.0 * s * s + 4.0 * s * t, 1e-9, "slab area");
    // Exactly on the cube (no gap) the cut takes all: an answer, not a refusal.
    let (a, b) = cube_and_raised(s, 0.0, doc);
    assert_eq!(
        run(&a, &b, BooleanOp::Subtract, doc)
            .unwrap()
            .faces()
            .count(),
        0
    );
}

fn doc_fine() -> Document {
    doc(3e-6)
}

/// The cube `[-5, 5]² × [-10, 0]` in common with a block standing on the plane
/// `z = k·y` (normal `(0, -k, 1)`, the block's `x` along `x`): the wedge between the plane
/// and the cube's top over `y < 0`.
fn wedge_done(k: f64, doc: Document) -> Result<Done<NoItems>, BooleanError> {
    let cube = block(
        &at([-5.0, -5.0, -10.0]),
        [
            Length::from_mm(10.0),
            Length::from_mm(10.0),
            Length::from_mm(10.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let frame = Frame::new(
        Point3::new(-20.0, -20.0, -20.0 * k),
        Vec3::new(0.0, -k, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [
        Length::from_mm(40.0),
        Length::from_mm(40.0),
        Length::from_mm(20.0),
    ];
    let above = block(&frame, size, &doc).unwrap().body;
    run_done(&cube, &above, BooleanOp::Intersect, doc)
}

fn wedge(k: f64, doc: Document) -> Result<Brep, BooleanError> {
    wedge_done(k, doc).map(|d| d.body)
}

/// The wedge's volume `∫₋₅⁰ 10·(−k·y) dy = 125k` and area: the top's half `50`, the plane's
/// half `50·√(1 + k²)`, the two end triangles `2·(5·5k)/2` and the face at `y = −5`, `10·5k`.
fn wedge_truth(k: f64) -> (f64, f64) {
    (
        125.0 * k,
        50.0 + 50.0 * (1.0 + k * k).sqrt() + 25.0 * k + 50.0 * k,
    )
}

#[test]
fn a_wedge_a_millionth_steep_is_gone_named_and_recorded() {
    // Research 88 `BB1` (brep-bench `tangent/wedge-a-millionth-steep`): at slope 1e-6 the
    // plane stands within the 1e-5 resolution of the cube's top at every corner, so stage 4
    // finds the two coincident; the wedge, 5e-6 at its thickest, is all the common part
    // keeps. Asked only at the piece's centroid (on the planes' crossing line) the guard saw
    // no gap and the result came back empty unnamed; it was then refused by name. Since
    // PF3173 (Brett 12-12) it is gone: empty, named, the record covering its `125 k`. Its
    // film is bounded over the cube's top, where the two faces overlap, not over the far
    // corners of the 40 mm plane, which stand 2e-5 off.
    let got = wedge_done(1e-6, doc(1e-5)).unwrap();
    crate::x::gone(&got, wedge_truth(1e-6).0, "wedge 1e-6");
    // Steep enough that the corners stand apart, the planes cross and the wedge is built.
    // Under a resolution below its thickness the millionth-steep wedge is a body too.
    for (k, res) in [(4e-6, 1e-5), (1e-2, 1e-5), (1e-6, 1e-7)] {
        let (v, ar) = measure(&wedge(k, doc(res)).unwrap());
        let (want_v, want_a) = wedge_truth(k);
        close(v, want_v, 1e-6, &format!("wedge volume, slope {k}"));
        close(ar, want_a, 1e-9, &format!("wedge area, slope {k}"));
    }
}

#[test]
fn a_part_a_thousandth_across_keeps_features_a_hundredth_of_it_apart() {
    // The pin's test of the same name (#3528, `operand_tolerances::sized_tolerances`): the
    // pin tightens the operands of a boolean of a part under 0.5 across to the zone of its
    // size. In scx the resolution is the document's, picked from the model's size when the
    // document is made (`zone_for_size`, docs/09 §7.1): 1e-7 for the cube s = 0.0015, whose
    // copy raised h = s / 100 leaves the slab s^2 h (area 2 s^2 + 4 s h) cut; s^2 (s - h) and
    // 2 s^2 + 4 s (s - h) in common; s^2 (s + h) and 2 s^2 + 4 s (s + h) united; the cylinder
    // r = s / 2 raised h has the common pi r^2 (s - h), area 2 pi r^2 + 2 pi r (s - h).
    let s: f64 = 0.0015;
    let h = s / 100.0;
    let size = (s * s * 2.0 + (s + h) * (s + h)).sqrt();
    let zone = scx_num::tol::zone_for_size(size);
    assert_eq!(zone.mm(), 1e-7);
    let doc = Document::with_resolution(Resolution::new(zone).unwrap());
    let (cube, raised) = cube_and_raised(s, h, doc);
    for (op, want_v, want_a) in [
        (BooleanOp::Subtract, s * s * h, 2.0 * s * s + 4.0 * s * h),
        (
            BooleanOp::Intersect,
            s * s * (s - h),
            2.0 * s * s + 4.0 * s * (s - h),
        ),
        (
            BooleanOp::Union,
            s * s * (s + h),
            2.0 * s * s + 4.0 * s * (s + h),
        ),
    ] {
        let (v, ar) = measure(&run(&cube, &raised, op, doc).unwrap());
        close(v, want_v, 1e-9, &format!("{op:?} volume"));
        close(ar, want_a, 1e-9, &format!("{op:?} area"));
    }
    let r = s / 2.0;
    let rod = |z: f64| {
        cylinder(
            &at([0.0, 0.0, z]),
            Length::from_mm(r),
            Length::from_mm(s),
            &doc,
        )
        .unwrap()
        .body
    };
    let (v, ar) = measure(&run(&rod(0.0), &rod(h), BooleanOp::Intersect, doc).unwrap());
    close(v, PI * r * r * (s - h), 1e-9, "cylinder common volume");
    close(
        ar,
        2.0 * PI * r * r + 2.0 * PI * r * (s - h),
        1e-9,
        "cylinder common area",
    );
}

#[test]
fn the_size_rule_leaves_a_part_of_normal_size_at_the_default_resolution() {
    // The pin's test of the same name: the cut a thousand times larger is of normal size,
    // its zone the default 1e-5, and holds its closed form.
    let s: f64 = 1.5;
    let h = s / 100.0;
    assert_eq!(
        scx_num::tol::zone_for_size(s * 3.0_f64.sqrt()),
        Document::default().resolution().zone()
    );
    let doc = Document::default();
    let (cube, raised) = cube_and_raised(s, h, doc);
    let (v, _) = measure(&run(&cube, &raised, BooleanOp::Subtract, doc).unwrap());
    close(v, s * s * h, 1e-9, "slab volume");
}

/// The solid regions of `b`.
fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// A cap of a ball of radius `r`, `h` deep.
fn cap(r: f64, h: f64) -> f64 {
    PI * h * h * (3.0 * r - h) / 3.0
}

/// PF2785 W2-1 (Brett's sub-resolution ruling (a), (c)): two solids a union joins that overlap
/// by less than the resolution at a point are one solid exactly, through a neck `2 sqrt(2 R o)`
/// across (2.2e-3 for two balls of radius 5 overlapping by 1e-6). The closed forms read that
/// lens as a touch, so the union was two solids meeting at a point (S2 of sliver-adv-2). It is
/// welded: one solid, its faces meeting along a circle where they part by the zone, which
/// passes the full check, its volume the exact union's to the band closed round the neck
/// (under 1e-9 here). Two balls, and a ball on a block's face, in both orders. A gap and an
/// exact touch are two solids exactly, built as before; so is any selection but a union's.
#[test]
fn a_union_overlapping_under_the_resolution_at_a_point_is_welded_into_one_solid() {
    let doc = doc(1e-5);
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let block_v = 20.0 * 20.0 * 10.0;
    let mut failed = Vec::new();
    for o in [1e-6, 5e-6, 9e-6, 1e-5, 0.0, -1e-6] {
        let pairs = [
            (
                "balls",
                ball([0.0; 3], doc),
                ball([2.0 * R - o, 0.0, 0.0], doc),
                2.0 * ball_v - 2.0 * cap(R, o / 2.0).max(0.0),
            ),
            (
                "ball on block",
                block(
                    &at([-10.0, -10.0, -10.0]),
                    [20.0, 20.0, 10.0].map(Length::from_mm),
                    &doc,
                )
                .unwrap()
                .body,
                ball([0.0, 0.0, R - o], doc),
                block_v + ball_v - cap(R, o).max(0.0),
            ),
        ];
        for (what, a, b, want) in pairs {
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("{what} o {o} order {order}");
                match run(x, y, BooleanOp::Union, doc) {
                    Ok(u) => {
                        // Welded strictly under the resolution; at it, as before the weld
                        // (the volume only: the touch is read at the tolerance).
                        let n = if o > 0.0 && o < 1e-5 {
                            Some(1)
                        } else if o < 1e-5 {
                            Some(2)
                        } else {
                            None
                        };
                        let (v, _) = measure(&u);
                        if n.is_some_and(|n| solids(&u) != n) || (v - want).abs() > 1e-9 * want {
                            failed.push(format!(
                                "{at}: {} solids, volume {v} (want {want})",
                                solids(&u)
                            ));
                        }
                        if n == Some(1) {
                            failed.extend(
                                welded_clean(&u, what, o, doc)
                                    .into_iter()
                                    .map(|e| format!("{at}: {e}")),
                            );
                        }
                    }
                    Err(e) => failed.push(format!("{at}: {e:?}")),
                }
                // The difference and the intersection are as before: the ball whole less
                // nothing, and the lens refused or nothing.
                if o > 0.0 && o < 1e-5 && what == "balls" {
                    let (v, _) = measure(&run(x, y, BooleanOp::Subtract, doc).unwrap());
                    if (v - (ball_v - cap(R, o / 2.0) * 2.0)).abs() > 1e-9 * ball_v {
                        failed.push(format!("{at}: difference volume {v}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// What is wrong with the welded union `u` of the pair `what` sunk `o` (none when right): the
/// full check finds nothing and decides everything, and the weld's circle stands half the
/// reach off both operands' surfaces at every one of 256 points, the bound `weld` records
/// without sampling (the surfaces moved half the reach are the faces' parallel offsets). The
/// samples here only test that bound.
fn welded_clean(u: &Brep, what: &str, o: f64, doc: Document) -> Vec<String> {
    let mut wrong = Vec::new();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(u, &mut cx, scx_check::Scope::Full).unwrap();
    if !found.is_clean() {
        wrong.push(format!("full check {:?} {:?}", found.list, found.undecided));
    }
    // Each operand's exact distance out of its material.
    let off_ball = |c: [f64; 3], p: Point3| (p - Point3::new(c[0], c[1], c[2])).length() - R;
    let offs = |p: Point3| {
        if what == "balls" {
            [off_ball([0.0; 3], p), off_ball([2.0 * R - o, 0.0, 0.0], p)]
        } else {
            [p.z, off_ball([0.0, 0.0, R - o], p)]
        }
    };
    let half = 0.5 * doc.resolution().zone().mm();
    let mut circles = 0;
    for e in u.edges() {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // The weld's arcs, not the balls' meridians (radius R).
        if !matches!(curve, scx_curve::Curve::Circle(k) if k.radius().mm() < 0.1) {
            continue;
        }
        circles += 1;
        for i in 0..=256 {
            let q = curve.point(interval.min() + interval.length() * f64::from(i) / 256.0);
            for d in offs(q) {
                // Half the reach: half the zone and the rounding of copies at size 10.
                if (d - half).abs() > 1e-12 {
                    wrong.push(format!("weld circle {d:e} off a surface, not {half:e}"));
                }
            }
        }
    }
    if circles == 0 {
        wrong.push("no weld circle".into());
    }
    wrong.sort();
    wrong.dedup();
    wrong
}

/// A ball of radius `R` about `c`, its frame's x axis (so its seam's half-plane) turned `xa`
/// about z.
fn turned_ball(c: [f64; 3], xa: f64, doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(xa.cos(), xa.sin(), 0.0),
    )
    .unwrap();
    sphere(&f, Length::from_mm(R), &doc).unwrap().body
}

/// What is wrong with the union of `x` and `y` (none when right): built, it is one solid
/// that passes the full check, its volume `want` within 1e-9; refused, only by the names of
/// a weld the resolution cannot hold (no defect, no unsupported loop). Whether it built.
fn weld_or_named(
    x: &Brep,
    y: &Brep,
    want: f64,
    doc: Document,
    wrong: &mut Vec<String>,
    at: &str,
) -> bool {
    match run(x, y, BooleanOp::Union, doc) {
        Ok(u) => {
            let (v, _) = measure(&u);
            if solids(&u) != 1 || (v - want).abs() > 1e-9 * want {
                wrong.push(format!(
                    "{at}: {} solids, volume {v} (want {want})",
                    solids(&u)
                ));
            }
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(&u, &mut cx, scx_check::Scope::Full).unwrap();
            if !found.is_clean() {
                wrong.push(format!(
                    "{at}: full check {:?} {:?}",
                    found.list, found.undecided
                ));
            }
            true
        }
        Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. } | BooleanRefusal::ShorterThanResolution,
        )) => false,
        Err(e) => {
            wrong.push(format!("{at}: {e:?}"));
            false
        }
    }
}

/// PF2785: two balls pole to pole, the second's seam turned `alpha` from
/// the first's, so the weld's circle (radius `r`, about 7.4e-3 here) crosses the two seams
/// `r alpha` apart. At one place (alpha 0) the crossing is one point on both seams; apart by
/// more than the reach, two points; between, the circle's piece between them is an edge
/// shorter than the resolution, refused by that name (it was a defect of the build: one
/// vertex left the circle across the other seam in its uv). Both orders, two overlaps.
#[test]
fn a_weld_crossing_two_turned_seams_is_built_or_refused_by_name() {
    let doc = doc(1e-5);
    let bv = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6] {
        let want = 2.0 * bv - 2.0 * cap(R, o / 2.0);
        for alpha in [0.0, 1e-4, 5e-4, 1e-3, 1.3e-3, 1.4e-3, 2e-3, 0.5] {
            let a = turned_ball([0.0; 3], 0.0, doc);
            let b = turned_ball([0.0, 0.0, 2.0 * R - o], alpha, doc);
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("o {o} alpha {alpha} order {order}");
                let built = weld_or_named(x, y, want, doc, &mut wrong, &at);
                if !built && (alpha == 0.0 || alpha >= 1.4e-3) {
                    wrong.push(format!("{at}: refused, the seams one place or apart"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF2785: a ball's seam grazing the weld's circle, its meridian `frac`
/// of the circle's radius from the circle's centre. The crossings are found in closed form
/// (no samples to miss). Up to 0.995 the circle crosses the seam well apart and is built: the
/// seam's dip inside the band is not cut onto the circle (it was an unsupported loop sense:
/// the dip, 2.2e-4 inside, cut the circle's piece across the seam at its apex). From 0.999,
/// where the circle's piece across the seam stands within the resolution of it, refused by
/// name; past 1.0 the circle misses the seam and is built.
#[test]
fn a_weld_grazing_a_seam_is_built_or_refused_by_name() {
    let doc = doc(1e-5);
    let bv = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6] {
        let want = 2.0 * bv - 2.0 * cap(R, o / 2.0);
        let r = (2.0 * R * (5e-6 + o / 2.0)).sqrt();
        for frac in [0.9, 0.97, 0.99, 0.995, 0.999, 1.0, 1.01] {
            let phi = frac * r / R;
            let d = 2.0 * R - o;
            let a = turned_ball([0.0; 3], 0.0, doc);
            let b = turned_ball([d * phi.cos(), d * phi.sin(), 0.0], 0.0, doc);
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("o {o} frac {frac} order {order}");
                let built = weld_or_named(x, y, want, doc, &mut wrong, &at);
                if !built && (frac <= 0.995 || frac > 1.0) {
                    wrong.push(format!("{at}: refused"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A seeded generator for the frames below (a linear congruential step; fixed, so each run
/// asks the same cases).
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }

    /// A direction, uniform over the ball's surface by rejection.
    fn unit(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                2.0 * self.next() - 1.0,
                2.0 * self.next() - 1.0,
                2.0 * self.next() - 1.0,
            );
            let n = v.length();
            if n > 0.2 && n < 1.0 {
                return v * (1.0 / n);
            }
        }
    }

    /// A direction square to the unit `z`.
    fn square_to(&mut self, z: Vec3) -> Vec3 {
        let v = self.unit();
        let p = v - z * v.dot(z);
        p * (1.0 / p.length())
    }
}

/// A ball of radius `r` about `c`, its frame's axis `z` and seam's half-plane toward `x`.
fn framed_ball(c: Point3, r: f64, z: Vec3, x: Vec3, doc: Document) -> Brep {
    sphere(&Frame::new(c, z, x).unwrap(), Length::from_mm(r), &doc)
        .unwrap()
        .body
}

/// The volume common to balls of radii `r1`, `r2` whose centres are `d` apart.
fn common(d: f64, r1: f64, r2: f64) -> f64 {
    PI * (r1 + r2 - d).powi(2)
        * (d * d + 2.0 * d * r2 - 3.0 * r2 * r2 + 2.0 * d * r1 + 6.0 * r1 * r2 - 3.0 * r1 * r1)
        / (12.0 * d)
}

/// PF2785 (weld-review-4 F1): two balls in general frames welded where they overlap under
/// the resolution. Both frames are turned at random, the radii run 0.05 to 20, the touch
/// lies near the first ball's pole (inside the weld's band, off its centre), near its seam
/// or anywhere, `o` from 1e-6 to 8e-6, at the origin and 2e3 out, in both orders. Each union
/// is one solid at the exact union's volume within 1e-9 that the full check decides clean.
/// About a third of these were undecided (`RadialOrder`, `Exhausted` on the weld's edge):
/// the faces leave the weld's circle about a thousandth of a radian apart while their
/// leavings turn a whole turn round it, and the check's boxes over a piece grow with that
/// turn, so it needed more pieces than it may cut. It now reads such a piece by its centred
/// form (`scx-check` `radial`), which grows with how fast the angle itself changes.
#[test]
fn a_union_welded_in_any_frame_is_one_clean_solid() {
    let doc = doc(1e-5);
    let mut rng = Seeded(0x5eed_1234);
    let mut wrong = Vec::new();
    for i in 0..48usize {
        let r1 = [5.0, 1.0, 0.3, 20.0][i % 4];
        let r2 = [5.0, 2.0, 0.5, 5.0, 0.05][i % 5];
        let za = rng.unit();
        let xa = rng.square_to(za);
        let zb = rng.unit();
        let xb = rng.square_to(zb);
        let dir = match i % 3 {
            // Near the first ball's pole, a thousandth of a radian off at most.
            0 => {
                let e = 1e-3 * rng.next();
                let p = rng.square_to(za);
                let s = if rng.next() < 0.5 { 1.0 } else { -1.0 };
                let v = za * s + p * e;
                v * (1.0 / v.length())
            }
            // Near its seam's half-plane.
            1 => {
                let th = 2.0 * rng.next() - 1.0;
                let eps = 3e-3 * (2.0 * rng.next() - 1.0);
                let v = xa * th.cos() + za * th.sin() + za.cross(xa) * eps;
                v * (1.0 / v.length())
            }
            _ => rng.unit(),
        };
        let o = [1e-6, 3e-6, 5e-6, 8e-6][i % 4];
        let base = [Point3::new(0.0, 0.0, 0.0), Point3::new(1e3, -2e3, 5e2)][(i / 7) % 2];
        let d = r1 + r2 - o;
        let a = framed_ball(base, r1, za, xa, doc);
        let b = framed_ball(base + dir * d, r2, zb, xb, doc);
        let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
        let want = ball(r1) + ball(r2) - common(d, r1, r2);
        for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
            let at = format!("case {i} r {r1}/{r2} o {o} order {order}");
            if !weld_or_named(x, y, want, doc, &mut wrong, &at) {
                wrong.push(format!("{at}: refused"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF2785 with PF2819 plan A (the 12-10 sub-resolution ruling (d)): a weld closes the
/// crevice round its neck, a void between the two solids under the resolution, and says so.
/// The welded faces carry a `FeatureRemoved` (closed) warning and the result records one
/// removal: its area at least the weld circle's disc `pi r^2` (the band's, as `weld` bounds
/// it: within 1% here, the circle centred on the touch) and its bound that area times the
/// resolution, which holds what the weld adds to the exact union's volume. Two balls, and a
/// ball on a block, in both orders; a gap and an exact touch (not welded) record nothing.
#[test]
fn a_weld_names_and_records_the_crevice_it_closes() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let block_v = 20.0 * 20.0 * 10.0;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6, 0.0, -1e-6] {
        let pairs = [
            (
                "balls",
                ball([0.0; 3], doc),
                ball([2.0 * R - o, 0.0, 0.0], doc),
                2.0 * ball_v - 2.0 * cap(R, o / 2.0).max(0.0),
            ),
            (
                "ball on block",
                block(
                    &at([-10.0, -10.0, -10.0]),
                    [20.0, 20.0, 10.0].map(Length::from_mm),
                    &doc,
                )
                .unwrap()
                .body,
                ball([0.0, 0.0, R - o], doc),
                block_v + ball_v - cap(R, o).max(0.0),
            ),
        ];
        for (what, a, b, want) in pairs {
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let tag = format!("{what} o {o} order {order}");
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(x, y, BooleanOp::Union, &mut cx).unwrap();
                let named: Vec<Removal> = done
                    .report
                    .warnings
                    .iter()
                    .filter_map(|w| match w.kind {
                        WarningKind::FeatureRemoved { how } => Some(how),
                        _ => None,
                    })
                    .collect();
                let removed = done.body.removed();
                if o <= 0.0 {
                    if !named.is_empty() || !removed.is_empty() {
                        wrong.push(format!("{tag}: {named:?} {removed:?}"));
                    }
                    continue;
                }
                if named.is_empty() || named.iter().any(|&h| h != Removal::Closed) {
                    wrong.push(format!("{tag}: warnings {named:?}"));
                }
                let [r] = removed else {
                    wrong.push(format!("{tag}: removed {removed:?}"));
                    continue;
                };
                // The weld's circle: the one arc of radius under 0.1.
                let semi = done
                    .body
                    .edges()
                    .find_map(|e| match e.shape() {
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Circle(k),
                            ..
                        } if k.radius().mm() < 0.1 => Some(k.radius().mm()),
                        _ => None,
                    })
                    .unwrap();
                let disc = PI * semi * semi;
                let (v, _) = measure(&done.body);
                if r.how != Removal::Closed
                    || r.area < disc
                    || r.area > 1.01 * disc
                    || (r.bound - r.area * zone).abs() > 1e-15 * r.bound
                    || (v - want).abs() > r.bound
                {
                    wrong.push(format!(
                        "{tag}: {r:?} against disc {disc:e}, volume off {:e}",
                        v - want
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
