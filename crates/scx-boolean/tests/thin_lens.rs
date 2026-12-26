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
/// Two balls sunk exactly the zone into each other are a lens the zone deep, a true crossing
/// (the 12-12 depth rule, PF6232: a lens is a touch only when proved under the zone): one
/// solid through their exact crossing circle, the union's volume, no weld. The ball on the
/// block at the zone stays welded (the plane-sphere depth test is its own row).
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
                        // Welded under the resolution and at it (PF2958: the pin welds a
                        // ball sunk exactly the resolution into a block, one solid, valid).
                        let n = if o > 0.0 && o <= 1e-5 {
                            Some(1)
                        } else {
                            Some(2)
                        };
                        let (v, _) = measure(&u);
                        if n.is_some_and(|n| solids(&u) != n) || (v - want).abs() > 1e-9 * want {
                            failed.push(format!(
                                "{at}: {} solids, volume {v} (want {want})",
                                solids(&u)
                            ));
                        }
                        if n == Some(1) && o >= 1e-5 && what == "balls" {
                            let (settings, mut scratch, stop) =
                                (Settings::new(), Scratch::new(), Stop::new());
                            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                            let found =
                                scx_check::check(&u, &mut cx, scx_check::Scope::Full).unwrap();
                            if !found.is_clean() {
                                failed.push(format!("{at}: full check {:?}", found.list));
                            }
                        } else if n == Some(1) {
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

/// How a union of two balls (or a ball and a block) overlapping under the resolution came
/// out ([`weld_or_held`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Union {
    /// Welded: one solid. `collapsed` is whether a short piece of the weld's circle was
    /// gone into one point (PF3421, a `FeatureRemoved` (collapsed) warning and record).
    Welded { collapsed: bool },
    /// Held at the touch (PF3421): two solids meeting at the point, the neck removed.
    Held,
    /// Refused (no case should be, under Brett's 12-12 sub-resolution rule).
    Refused,
}

/// What is wrong with the union of `x` and `y` (none when right), and how it came out.
/// Welded: one solid that passes the full check, its volume `want` within 1e-9. Held at the
/// touch (PF3421): two solids that pass the full check, the pieces about the touch named
/// `FeatureRemoved` (collapsed) and the result recording the band, whose bound holds the
/// volume's distance from `want` (the neck the two solids no longer share). Refused only by
/// the names of a weld the resolution cannot hold (no defect, no unsupported loop).
fn weld_or_held(
    x: &Brep,
    y: &Brep,
    want: f64,
    doc: Document,
    wrong: &mut Vec<String>,
    at: &str,
) -> Union {
    match run_done(x, y, BooleanOp::Union, doc) {
        Ok(done) => {
            let u = &done.body;
            let (v, _) = measure(u);
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(u, &mut cx, scx_check::Scope::Full).unwrap();
            if !found.is_clean() {
                wrong.push(format!(
                    "{at}: full check {:?} {:?}",
                    found.list, found.undecided
                ));
            }
            let named = done.report.warnings.iter().any(|w| {
                w.kind
                    == WarningKind::FeatureRemoved {
                        how: Removal::Collapsed,
                    }
            });
            let collapsed: f64 = u
                .removed()
                .iter()
                .filter(|r| r.how == Removal::Collapsed)
                .map(|r| r.bound)
                .sum();
            if named != (collapsed > 0.0) {
                wrong.push(format!("{at}: named {named}, recorded {collapsed:e}"));
            }
            match solids(u) {
                1 => {
                    if (v - want).abs() > 1e-9 * want {
                        wrong.push(format!("{at}: welded, volume {v} (want {want})"));
                    }
                    Union::Welded { collapsed: named }
                }
                2 => {
                    if !named || (v - want).abs() > collapsed {
                        wrong.push(format!(
                            "{at}: held, volume {v} (want {want}), named {named}, bound \
                             {collapsed:e}"
                        ));
                    }
                    Union::Held
                }
                n => {
                    wrong.push(format!("{at}: {n} solids, volume {v} (want {want})"));
                    Union::Refused
                }
            }
        }
        Err(BooleanError::Refused(
            BooleanRefusal::ThinnerThanResolution { .. } | BooleanRefusal::ShorterThanResolution,
        )) => Union::Refused,
        Err(e) => {
            wrong.push(format!("{at}: {e:?}"));
            Union::Refused
        }
    }
}

/// PF2785, PF3421: two balls pole to pole, the second's seam turned `alpha` from the first's,
/// so the weld's circle (radius `r`, about 7.4e-3 here) crosses the two seams `r alpha` apart.
/// At one place (alpha 0) the crossing is one point on both seams; apart by more than the
/// reach, two points. Between, the circle's piece between them would be an edge shorter than
/// the resolution: it was refused by that name (and before that a defect of the build: one
/// vertex left the circle across the other seam in its uv). Under Brett's 12-12
/// sub-resolution rule it is gone into one point, named and recorded (`FeatureRemoved`,
/// collapsed), and the weld is built, one clean solid. Both orders, two overlaps.
#[test]
fn a_weld_crossing_two_turned_seams_within_the_reach_is_built_with_the_short_piece_named() {
    let doc = doc(1e-5);
    let bv = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    let mut collapsed = 0;
    for o in [1e-6, 5e-6] {
        let want = 2.0 * bv - 2.0 * cap(R, o / 2.0);
        for alpha in [0.0, 1e-4, 5e-4, 1e-3, 1.3e-3, 1.4e-3, 2e-3, 0.5] {
            let a = turned_ball([0.0; 3], 0.0, doc);
            let b = turned_ball([0.0, 0.0, 2.0 * R - o], alpha, doc);
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("o {o} alpha {alpha} order {order}");
                match weld_or_held(x, y, want, doc, &mut wrong, &at) {
                    Union::Welded { collapsed: true } => {
                        collapsed += 1;
                        if alpha == 0.0 || alpha >= 1.4e-3 {
                            wrong
                                .push(format!("{at}: a piece named, the seams one place or apart"));
                        }
                    }
                    Union::Welded { collapsed: false } => {
                        if alpha > 0.0 && alpha <= 1e-3 {
                            wrong.push(format!("{at}: the short piece not named"));
                        }
                    }
                    other => wrong.push(format!("{at}: {other:?}")),
                }
            }
        }
    }
    if collapsed == 0 {
        wrong.push("no short piece named".into());
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF2785, PF3421: a ball's seam grazing the weld's circle, its meridian `frac` of the
/// circle's radius from the circle's centre. The crossings are found in closed form (no
/// samples to miss). Up to 0.995 the circle crosses the seam well apart and is built: the
/// seam's dip inside the band is not cut onto the circle (it was an unsupported loop sense:
/// the dip, 2.2e-4 inside, cut the circle's piece across the seam at its apex). At 0.999 the
/// circle's stretch past the seam stands within the coincidence of it, leaving a sliver of
/// the face the band cannot hold: it was refused as thinner than the resolution. Under Brett's
/// 12-12 sub-resolution rule the touch is held (two solids meeting at the point, the 12-12
/// ruling's (b)), the neck removed, named and recorded. From 1.0 the circle reaches the seam's
/// plane at most at one point, or misses it, and is built.
#[test]
fn a_weld_grazing_a_seam_is_built_or_held_at_the_touch() {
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
                let got = weld_or_held(x, y, want, doc, &mut wrong, &at);
                let held = frac == 0.999;
                if got
                    != (if held {
                        Union::Held
                    } else {
                        Union::Welded { collapsed: false }
                    })
                {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3970, PF3997: the weld's circle passing a ball's pole by `p` of its radius, the second ball
/// off the first's pole by the angle that takes, toward azimuth `psi` from the seam. Near 1 the
/// circle runs within the pole zone (the resolution's zone and the reach) of the pole. The circle
/// is cut at the pole's foot and each arc reaching the pole is written with its `u` held over the
/// stretch at the pole (PF3997), so at 1 (through the pole) and at 1.001 beside it the weld builds
/// one clean solid of exact volume. Since PF4085 so does 0.9999 (the pole inside the circle, cut at
/// its vertex or within the fit's tolerance of it), and 0.999 where the circle reaches the pole
/// along the seam (R 5 a quarter turn from the seam) or passes it within the fit's tolerance (R
/// 0.5). The touch is still held (two solids meeting at the point, the neck removed, named and
/// recorded) where the band cannot pass: at 0.999 elsewhere (R 20; R 5 at azimuth 0, pi/4 and pi)
/// the pole lies inside the circle within the zone of its rim, as before PF4085 (at R 20 the band's
/// build fails at the seam's crossing, at R 5 pi/4 the crossing and the pole's mark stand 7.4e-6
/// apart unmerged; PF4469, PF4470, tier X); at 1.001 where the circle crosses the seam within the
/// zone of the pole and its cut stands past the pole's coincidence (R 20 at azimuth 0 and pi; R 5
/// at overlap 5e-6, azimuth 0, pi/4 and pi); where the cut stands past the fit's tolerance from the
/// pole's axis (R 5 at overlap 1e-6; R 20 at azimuth pi/4), held as before PF3997. A quarter turn
/// from the seam (pi/2, 3pi/2) the circle runs along the seam's meridian within the reach of its
/// plane (at 1, and at 1.001 for R 0.5), the side it passes the seam on decided by rounding: held
/// until PF4471 (one operand order was refused, the pole's vertex copied twice in the imprint),
/// welded since, one solid in both orders (the pin keeps a point touch there). Where the cut at the
/// seam is merged with the pole's vertex (R 0.5 at overlap 1e-6, azimuth 0 and pi) the circle's
/// piece between them is gone into the point, named and recorded. At 0.99 the circle passes the
/// pole by 7e-5, past the zone, and is welded. Since PF4218 a pole outside the circle past its
/// coincidence (1.001 at R 20, and at R 5 overlap 5e-6) is held at every azimuth, as the pin holds
/// two balls at the touch. Radii 0.5, 5 and 20, both orders. The pin (22ba5d37ce) builds none of
/// these as a weld: it keeps the two balls whole, meeting at one touch vertex, as one body (the
/// topology the hold returns as two solids).
#[test]
fn a_weld_passing_a_pole_within_the_zone_is_held_at_the_touch() {
    let doc = doc(1e-5);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let mut wrong = Vec::new();
    for rr in [0.5, R, 20.0] {
        for o in [1e-6, 5e-6] {
            let r = (rr * (1e-5 + o)).sqrt();
            let d = 2.0 * rr - o;
            let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
            for p in [0.99, 0.999, 0.9999, 1.0, 1.001] {
                for psi in [0.0, 0.25 * PI, 0.5 * PI, PI, 1.5 * PI] {
                    if p == 0.99 && psi != 0.0 {
                        continue;
                    }
                    // Beside the pole, a seam crossed within the zone, the cut past the
                    // pole's coincidence: held.
                    let crossed = p == 1.001
                        && ((rr == 20.0 && (psi == 0.0 || psi == PI))
                            || (rr == R && o == 5e-6 && [0.0, 0.25 * PI, PI].contains(&psi)));
                    // Beside the pole, the cut past the fit's tolerance (5e-6) from the pole's
                    // axis (R 5, overlap 1e-6; R 20, azimuth pi/4): held as before PF3997.
                    let past =
                        p == 1.001 && ((rr == R && o == 1e-6) || (rr == 20.0 && psi == 0.25 * PI));
                    // Beside the pole past its coincidence (R 20, and R 5 at overlap 5e-6),
                    // outside the circle: held at every azimuth, as the pin holds two balls
                    // (PF4218).
                    let outside = p == 1.001 && (rr == 20.0 || (rr == R && o == 5e-6));
                    let th = p * r / rr;
                    let dir = Vec3::new(th.sin() * psi.cos(), th.sin() * psi.sin(), th.cos());
                    let a = framed_ball(Point3::new(0.0, 0.0, 0.0), rr, z, x, doc);
                    let b = framed_ball(Point3::new(0.0, 0.0, 0.0) + dir * d, rr, z, x, doc);
                    for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                        let at = format!("R {rr} o {o} p {p} psi {psi:.3} order {order}");
                        let got = weld_or_held(u, v, want, doc, &mut wrong, &at);
                        // Inside the circle at 0.999, held but where the band passes (PF4085):
                        // R 0.5 (the cut within the fit's tolerance of the axis), R 5 a quarter
                        // turn from the seam (reached along it).
                        let inside = p == 0.999
                            && rr != 0.5
                            && !(rr == R && (psi == 0.5 * PI || psi == 1.5 * PI));
                        let held = inside || crossed || past || outside;
                        // Across the seam, the cut's vertex merged with the pole's: the
                        // circle's piece between them is gone into the point (PF3421).
                        let collapsed = p == 1.001 && (psi == 0.0 || psi == PI) && o == 1e-6;
                        if got
                            != (if held {
                                Union::Held
                            } else {
                                Union::Welded { collapsed }
                            })
                        {
                            wrong.push(format!("{at}: {got:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3997 (review weld-pole-review-1): the pole family in two frames, the upright one at the
/// origin and one tilted and moved far out (about (731, -413, 256)), the second ball's axis
/// across the first's there so only the first's pole is near the circle. The circle passes
/// the first ball's pole at `p` of the weld radius toward azimuth `psi` (`pi + 0.05` beside
/// the seam). Each union is welded or held, never refused, a defect, undecided by the check
/// or of NaN volume ([`weld_or_held`]): where the narrowed hold builds a weld whose build
/// fails, or the cut stands past the resolution's zone from the pole, the touch is held as
/// before PF3997. Radii 0.5, 5 and 20, both orders; far out the circles passing past the
/// coincidence (1.001 at R 20, and at overlap 5e-6) are left out: their check is undecided
/// as it was before PF3997.
#[test]
fn a_weld_beside_a_pole_in_a_far_tilted_frame_is_welded_or_held() {
    let doc = doc(1e-5);
    let mut wrong = Vec::new();
    let mut welded = 0;
    for far in [false, true] {
        let (za, xa, base) = if far {
            let z = Vec3::new(0.3, -0.5, 0.81);
            let z = z * (1.0 / z.length());
            let x = Vec3::new(0.0, 0.0, 1.0).cross(z);
            (z, x * (1.0 / x.length()), Point3::new(731.3, -412.7, 255.9))
        } else {
            (
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            )
        };
        let ya = za.cross(xa);
        let (zb, xb) = if far {
            (xa, za)
        } else {
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0))
        };
        for rr in [0.5, R, 20.0] {
            for o in [1e-7, 5e-6] {
                let r = (rr * (1e-5 + o)).sqrt();
                let d = 2.0 * rr - o;
                let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
                for p in [1.0, 1.000_001, 1.0003, 1.001] {
                    // Far out at 1.001 the circle passes 1e-5 or more off the pole, past the
                    // coincidence: not held before PF3997 either, and its radial order is
                    // undecided by the check there as before (an open row, not this one's).
                    if far && p == 1.001 && (rr == 20.0 || o == 5e-6) {
                        continue;
                    }
                    for psi in [0.25 * PI, 0.5 * PI, PI + 0.05, 1.5 * PI] {
                        let th = p * r / rr;
                        let dir = xa * (th.sin() * psi.cos())
                            + ya * (th.sin() * psi.sin())
                            + za * th.cos();
                        let a = framed_ball(base, rr, za, xa, doc);
                        let b = framed_ball(base + dir * d, rr, zb, xb, doc);
                        for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                            let at =
                                format!("far {far} R {rr} o {o} p {p} psi {psi:.3} order {order}");
                            match weld_or_held(u, v, want, doc, &mut wrong, &at) {
                                Union::Refused => wrong.push(format!("{at}: refused")),
                                Union::Welded { .. } => welded += 1,
                                Union::Held => {}
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    // The narrowed hold's gain: most of these build one solid (144 since PF4218 holds two
    // balls whose pole lies outside the circle past its coincidence, as the pin does).
    assert!(welded >= 144, "{welded} welded");
}

/// PF4430: the same far tilted frame at R 20, the second ball's touch 1.002 weld radii from
/// the first's pole, so the weld's circle passes about 2.8e-5 from it: past the pole zone,
/// welded into one clean solid (the pin holds every such pair at the touch; a known
/// difference). Its volume was unread at 1e-10 (`StepControl` on the first ball's face):
/// near the pole the sphere's chart magnifies the circle's rounding in its pcurve's `u'`
/// past what halving resolves, and the integrator now reads that rounding in the face's
/// last attempt (`scx-mass` `ChartNoise`). Both orders, overlaps 1e-9 and 1e-6, three
/// azimuths (each unread before): welded, and the volume read at 1e-10 holds the exact
/// union's within its error and within 1e-9.
#[test]
fn a_weld_passing_a_pole_past_the_zone_far_out_reads_its_volume() {
    let doc = doc(1e-5);
    let z = Vec3::new(0.3, -0.5, 0.81);
    let za = z * (1.0 / z.length());
    let x = Vec3::new(0.0, 0.0, 1.0).cross(za);
    let xa = x * (1.0 / x.length());
    let ya = za.cross(xa);
    let base = Point3::new(731.3, -412.7, 255.9);
    let rr: f64 = 20.0;
    let mut wrong = Vec::new();
    for o in [1e-9, 1e-6] {
        let r = (rr * (1e-5 + o)).sqrt();
        let d = 2.0 * rr - o;
        let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
        for psi in [0.0, 0.25 * PI, PI + 0.05] {
            let th = 1.002 * r / rr;
            let dir = xa * (th.sin() * psi.cos()) + ya * (th.sin() * psi.sin()) + za * th.cos();
            let a = framed_ball(base, rr, za, xa, doc);
            let b = framed_ball(base + dir * d, rr, xa, za, doc);
            for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("o {o} psi {psi:.3} order {order}");
                let got = weld_or_held(u, v, want, doc, &mut wrong, &at);
                if !matches!(got, Union::Welded { .. }) {
                    wrong.push(format!("{at}: {got:?}"));
                    continue;
                }
                let body = run(u, v, BooleanOp::Union, doc).unwrap();
                let read = scx_mass::volume(
                    &body,
                    scx_mass::RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                match read {
                    Ok(v) if (v.value - want).abs() <= v.error.min(1e-9 * want) => {}
                    other => wrong.push(format!("{at}: volume {other:?} (want {want})")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3997 (review weld-pole-review-1): a block's vertical edge `e` off a ball's pole axis
/// (R 20): the block's face `x = e` cuts the ball in a circle passing the pole `e` off, the
/// arcs ending at the block's `y = 0` face at their nearest point. An arc ending 1.3 times the
/// fit's aim off the pole keeps the chart's own `u` and fits (it was refused as an
/// unsupported pcurve when held there; 1.6 times too). Subtract, intersect and union, both
/// orders: each builds and the full check decides it clean. (At 0.8 and 1.1 times the
/// aim, axis upright, the check finds a sharp trim on the arc at the pole, as before PF3997:
/// an open row, not this one's.)
#[test]
fn a_block_edge_beside_a_balls_pole_builds_clean() {
    let doc = doc(1e-5);
    let rr: f64 = 20.0;
    let ball = framed_ball(
        Point3::new(0.0, 0.0, 0.0),
        rr,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        doc,
    );
    let mut wrong = Vec::new();
    for e in [1.3e-5, 1.6e-5] {
        let bk = block(
            &at([e, 0.0, -2.0 * rr]),
            [4.0 * rr; 3].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        for op in [BooleanOp::Subtract, BooleanOp::Intersect, BooleanOp::Union] {
            for (order, (x, y)) in [(&ball, &bk), (&bk, &ball)].into_iter().enumerate() {
                let what = format!("e {e:e} {op:?} order {order}");
                match run(x, y, op, doc) {
                    Ok(u) => {
                        let (settings, mut scratch, stop) =
                            (Settings::new(), Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let found = scx_check::check(&u, &mut cx, scx_check::Scope::Full).unwrap();
                        if !found.is_clean() {
                            wrong.push(format!(
                                "{what}: full check {:?} {:?}",
                                found.list, found.undecided
                            ));
                        }
                    }
                    Err(err) => wrong.push(format!("{what}: {err:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3969: a ball's seam whose half-plane the weld's circle runs past by `s`, 1.0 to 1.5
/// zones (the coincidence, 1e-5 here, and its half again). The seam's dip there is a point of
/// the band, standing at the circle's height half way across the faces' parting: it was cut
/// onto the circle at its apex, within the reach and its own gap, and the loop mis-traced
/// (two balls: an unsupported loop sense; a ball on a block: the block's band flooded to its
/// edge, refused as thinner than the resolution). Read within the reach alone, the circle is
/// not cut there and the weld is built: one solid, as just past the band. Two balls and a ball
/// on a big block, the seam turned toward the circle's apex, both orders.
#[test]
fn a_weld_passing_a_seam_by_up_to_half_again_the_reach_is_welded() {
    let doc = doc(1e-5);
    let bv = 4.0 / 3.0 * PI * R * R * R;
    let big = block(
        &at([-50.0, -50.0, -50.0]),
        [100.0, 100.0, 50.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let big_v = 100.0 * 100.0 * 50.0;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut wrong = Vec::new();
    for o in [1e-7, 5e-6] {
        for zones in [1.02, 1.1, 1.3, 1.45] {
            let s = zones * 1e-5;
            // Two balls: the circle's radius (the surfaces moved half the reach each).
            let r = (R * (1e-5 + o)).sqrt();
            let phi = (1.0 - s / r) * r / R;
            let d = 2.0 * R - o;
            let a = framed_ball(
                Point3::new(0.0, 0.0, 0.0),
                R,
                z,
                Vec3::new(1.0, 0.0, 0.0),
                doc,
            );
            let b = framed_ball(
                Point3::new(d * phi.cos(), d * phi.sin(), 0.0),
                R,
                z,
                Vec3::new(1.0, 0.0, 0.0),
                doc,
            );
            let want = 2.0 * bv - 2.0 * cap(R, o / 2.0);
            for (order, (x, y)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("balls o {o} s {zones} zones order {order}");
                let got = weld_or_held(x, y, want, doc, &mut wrong, &at);
                if got != (Union::Welded { collapsed: false }) {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
            // A ball on the block's top, its seam's meridian turned toward the circle.
            let r = (2.0 * R * (1e-5 + o)).sqrt();
            let g = (1.0 - s / r) * r / R;
            let ball = framed_ball(
                Point3::new(0.0, 0.0, R - o),
                R,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(g.sin(), 0.0, -g.cos()),
                doc,
            );
            let want = big_v + bv - cap(R, o);
            for (order, (x, y)) in [(&big, &ball), (&ball, &big)].into_iter().enumerate() {
                let at = format!("ball on block o {o} s {zones} zones order {order}");
                let got = weld_or_held(x, y, want, doc, &mut wrong, &at);
                if got != (Union::Welded { collapsed: false }) {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3969 review: a ball on a block whose top edge crosses the weld's circle by about one zone
/// (the contact `r + k` zones from the edge, k from -1.006 to -0.991, r the circle's radius).
/// The circle then meets a face boundary edge that is no seam of the face, and a point there
/// is read with its gap as anywhere else: read against the reach alone (as a seam's dip is) the
/// edge's crossing was left off the circle and the union built unclean, an undecided
/// `LoopsCross` (221 of the review's cases). A weld on a seam of the ball (the one case that
/// is read within the reach) stays welded: the test above. Both orders; whatever is built is
/// clean (`weld_or_held` checks), and the ball's seam turned away from and toward the edge.
#[test]
fn a_block_edge_crossing_a_weld_by_a_zone_is_never_built_unclean() {
    let res = 1e-5;
    let doc = doc(res);
    let bv = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6, 9.5e-6] {
        let r = (2.0 * R * (res + o)).sqrt();
        for k in [-1.006, -1.0, -0.998, -0.995, -0.991, -0.5, 0.0] {
            for az in [0.0_f64, 1.0, 2.5] {
                // The block's +x top edge `r + k` zones from the contact; top at z = 0.
                let e = r + k * res;
                let block = block(
                    &Frame::new(
                        Point3::new(e - 100.0, -50.0, -50.0),
                        Vec3::new(0.0, 0.0, 1.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap(),
                    [100.0, 100.0, 50.0].map(Length::from_mm),
                    &doc,
                )
                .unwrap()
                .body;
                let ball = framed_ball(
                    Point3::new(0.0, 0.0, R - o),
                    R,
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(az.cos(), 0.0, az.sin()),
                    doc,
                );
                let want = 100.0 * 100.0 * 50.0 + bv - cap(R, o);
                for (order, (x, y)) in [(&block, &ball), (&ball, &block)].into_iter().enumerate() {
                    let at = format!("edge o {o} k {k} seam {az} order {order}");
                    weld_or_held(x, y, want, doc, &mut wrong, &at);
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
            let got = weld_or_held(x, y, want, doc, &mut wrong, &at);
            if !matches!(got, Union::Welded { .. }) {
                wrong.push(format!("{at}: {got:?}"));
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

/// The union's warnings and its one removal record checked as a weld's (PF2785, PF4075): every
/// warning `Closed`, one record, closed, its bound its area times the zone, and the volume
/// within that bound of `want` (the exact union's, up to `slack` more). A finding for `tag`
/// where any fails.
fn weld_closed(
    done: &Done<NoItems>,
    want: f64,
    slack: f64,
    zone: f64,
    tag: &str,
) -> Option<String> {
    let named: Vec<Removal> = done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect();
    if named.is_empty() || named.iter().any(|&h| h != Removal::Closed) {
        return Some(format!("{tag}: warnings {named:?}"));
    }
    let removed = done.body.removed();
    let [r] = removed else {
        return Some(format!("{tag}: removed {removed:?}"));
    };
    let (v, _) = measure(&done.body);
    let off = v - want;
    (r.how != Removal::Closed
        || (r.bound - r.area * zone).abs() > 1e-15 * r.bound
        || off < -r.bound
        || off > slack + r.bound)
        .then(|| format!("{tag}: {r:?}, volume off {off:e}"))
}

/// PF4075 (W2-2): a ball's touch on a block's top a few thousandths from its edge, where the
/// weld's band reaches the top's boundary (its circle clipped by the face). The block is moved
/// on its side face too: the moved ball crosses the moved top and the moved side in two arcs
/// meeting at the moved edge, one loop, the weld across the edge; the arc on the side runs
/// along the edge where its feet are within the zone of it. One solid, Full-clean (the
/// contract), the crevice named `Closed` and recorded, the volume within the record's bound of
/// the exact union's (the block and the ball less their overlap: the cap under the top, less
/// what of it lies past the side, at most the cap). Both orders, two overlaps, two distances
/// from the edge. Refused by name before PF4075 (`ThinnerThanResolution`).
#[test]
fn a_weld_clipped_by_its_face_closes_across_the_edge() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let block_v = 20.0 * 20.0 * 10.0;
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6] {
        for e in [3e-3, 8e-3] {
            let blk = block(
                &at([-10.0, -10.0, -10.0]),
                [20.0, 20.0, 10.0].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let b = ball([10.0 - e, 0.0, R - o], doc);
            let want = block_v + ball_v - cap(R, o);
            for (order, (x, y)) in [(&blk, &b), (&b, &blk)].into_iter().enumerate() {
                let tag = format!("o {o} e {e} order {order}");
                match run_done(x, y, BooleanOp::Union, doc) {
                    Ok(done) if solids(&done.body) == 1 => {
                        wrong.extend(weld_closed(&done, want, cap(R, o), zone, &tag));
                    }
                    other => wrong.push(format!("{tag}: {:?}", other.map(|d| solids(&d.body)))),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF8416: the block's top parted by a seam the weld's circle crosses, square to a side or oblique,
/// up to 5e-3 beside the touch or through it: the plane runs on over the seam and so does the weld,
/// one circle in two arcs that end on the seam. One solid of 11 faces (9 with the block cut corner to corner), the volume the whole top's,
/// one crevice closed and recorded once. A diagonal through the middle leaves two triangles, each
/// with the whole top for its box: the circle is cut at the seam's line, not at a box, and a touch off
/// the far triangle of a diagonal is none of its. Refused `ThinnerThanResolution` before.
///
/// The ball touches at its pole, then at a point of its own seam, which crosses the plane's inside
/// the band: the two are cut there.
#[test]
fn a_weld_over_a_seam_of_its_plane_is_the_whole_planes() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let (block_v, ball_v) = (20.0 * 20.0 * 10.0, 4.0 / 3.0 * PI * R * R * R);
    let size = [20.0, 20.0, 10.0].map(Length::from_mm);
    let whole = block(&at([-10.0, -10.0, -10.0]), size, &doc).unwrap().body;
    let mut wrong = Vec::new();
    // The seam's direction and how far it passes from the touch.
    let square = [0.0, 3e-6, 1e-3, -1e-3, 5e-3, 0.5].map(|s| ([1.0, 0.0], s));
    let oblique = [
        ([1.0, 1.0], 0.0),
        ([1.0, 1.0], 1e-3),
        ([1.0, 1.0], -1e-3),
        ([1.0, 0.3], 0.0),
        ([1.0, 0.3], 5e-3),
        ([-1.0, 1.0], 2e-3),
        ([0.0, 1.0], 1e-3),
        ([0.0, 1.0], -1e-3),
        ([1.0, 1.0], 4.0),
    ];
    for o in [1e-6, 5e-6] {
        for ([dx, dy], seam) in square.into_iter().chain(oblique) {
            let blk = {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let n = Vec3::new(-dy, dx, 0.0).normalized().unwrap().as_vec();
                let on = Point3::new(0.0, 0.0, 0.0) + n * seam;
                let by = Frame::new(on, n, Vec3::Z).unwrap();
                let by = scx_surface::Surface::Plane(scx_surface::Plane::new(by));
                let faces: Vec<_> = whole.faces().map(scx_brep::Face::id).collect();
                let by = [scx_boolean::Tool::Surface(&by)];
                scx_boolean::split_faces(&whole, &faces, &by, &mut cx)
                    .unwrap()
                    .body
            };
            let faces = blk.faces().count() + 1;
            // Its pole at the touch, then a point of its seam.
            let c = Point3::new(0.0, 0.0, R - o);
            let on_seam = Frame::new(c, Vec3::X, -Vec3::Z).unwrap();
            let on_seam = sphere(&on_seam, Length::from_mm(R), &doc).unwrap().body;
            let balls = [ball([0.0, 0.0, R - o], doc), on_seam];
            let want = block_v + ball_v - cap(R, o);
            for (order, (x, y)) in balls
                .iter()
                .flat_map(|b| [(&blk, b), (b, &blk)])
                .enumerate()
            {
                let tag = format!("o {o} seam {dx} {dy} {seam} order {order}");
                match run_done(x, y, BooleanOp::Union, doc) {
                    Ok(done) if solids(&done.body) == 1 => {
                        if done.body.faces().count() != faces {
                            wrong.push(format!("{tag}: {} faces", done.body.faces().count()));
                        }
                        wrong.extend(weld_closed(&done, want, cap(R, o), zone, &tag));
                    }
                    other => wrong.push(format!("{tag}: {:?}", other.map(|d| solids(&d.body)))),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF4146: a ball whose touch (its lowest point) lies just past a block's top edge, 1e-4 to
/// 3e-3 beyond it, dipping under the top by `o` under the resolution: the ball still overlaps
/// the block about the edge (its circle on the top's plane, `sqrt(2 R o)` across, reaches
/// back over the edge). The pin (22ba5d37ce) builds all twelve as one solid, check-clean, of
/// the exact union's volume. Welded across the edge as a touch on the top beside the edge is
/// (PF4075): one solid, Full-clean, the crevice named `Closed` and recorded, the volume within
/// the record's bound of the exact union's (the block and the ball less the overlap, at most
/// the cap). Both orders. Built as two solids overlapping, Full `ShellsTouch`, unnamed and
/// unrecorded before PF4146. Control: a ball whose lens stays short of the edge (apart from
/// the block across it by under the resolution) stays two solids, unnamed, as in the pin.
#[test]
fn a_weld_whose_touch_lies_just_past_the_edge_closes_across_it() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let block_v = 20.0 * 20.0 * 10.0;
    let ball_v = 4.0 / 3.0 * PI * R * R * R;
    let mut wrong = Vec::new();
    for o in [1e-6, 5e-6] {
        for e in [1e-4, 1e-3, 3e-3] {
            let blk = block(
                &at([-10.0, -10.0, -10.0]),
                [20.0, 20.0, 10.0].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let b = ball([10.0 + e, 0.0, R - o], doc);
            let want = block_v + ball_v - cap(R, o);
            for (order, (x, y)) in [(&blk, &b), (&b, &blk)].into_iter().enumerate() {
                let tag = format!("o {o} past {e} order {order}");
                match run_done(x, y, BooleanOp::Union, doc) {
                    Ok(done) if solids(&done.body) == 1 => {
                        wrong.extend(weld_closed(&done, want, cap(R, o), zone, &tag));
                        wrong.extend(full_clean(&done.body, doc, &tag));
                    }
                    other => wrong.push(format!("{tag}: {:?}", other.map(|d| solids(&d.body)))),
                }
            }
        }
    }
    // Past the lens: the cap stays off the top (its circle short of the edge), the ball apart
    // from the block across the edge by under the resolution. Not welded (gaps are not,
    // `WELD_GAPS`): two solids, Full-clean, nothing recorded, as the pin builds them. Where the gap is
    // under the resolution they share one vertex, and that is said (PF8581); past it nothing is.
    for (o, e, touches) in [(1e-6, 5e-3, 1), (5e-6, 8e-3, 1), (1e-6, 2e-2, 0)] {
        let blk = block(
            &at([-10.0, -10.0, -10.0]),
            [20.0, 20.0, 10.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body;
        let b = ball([10.0 + e, 0.0, R - o], doc);
        for (order, (x, y)) in [(&blk, &b), (&b, &blk)].into_iter().enumerate() {
            let tag = format!("apart o {o} past {e} order {order}");
            match run_done(x, y, BooleanOp::Union, doc) {
                Ok(done)
                    if solids(&done.body) == 2
                        && done.report.warnings.len() == touches
                        && (done.report.warnings.iter())
                            .all(|w| matches!(w.kind, WarningKind::Pinched { .. }))
                        && done.body.removed().is_empty() =>
                {
                    wrong.extend(full_clean(&done.body, doc, &tag));
                }
                other => wrong.push(format!(
                    "{tag}: {:?}",
                    other.map(|d| (solids(&d.body), d.report.warnings.len()))
                )),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A finding for `tag` where `b` fails the full check.
fn full_clean(b: &Brep, doc: Document, tag: &str) -> Option<String> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::check(b, &mut cx, scx_check::Scope::Full) {
        Ok(f) if f.list.is_empty() && f.undecided.is_empty() => None,
        other => Some(format!("{tag}: full {other:?}")),
    }
}

/// PF4075's control: a ball of radius 2 whose touch lies on a small block's convex edge (the
/// block's face `x = 2 - o` meeting its face `y = 0` through the touch), so the weld is clipped
/// through its middle. Its seam turned away from the block, nothing of the seam reads; turned
/// to it, the ball's pole sits at the touch and its seam crosses the face `y = 0`. One solid,
/// Full-clean, `Closed` and recorded, the volume within the record's bound of the exact
/// union's (the overlap is half the cap past the face). Both seams, both orders, overlaps
/// under the zone. Refused before PF4075 (`NonManifold` turned away, `ThinnerThanResolution`
/// at the seam).
#[test]
fn a_weld_on_a_block_edge_closes_across_it() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let r = 2.0;
    let ball_v = 4.0 / 3.0 * PI * r * r * r;
    let block_v = 0.6 * 0.6;
    let mut wrong = Vec::new();
    for (seam, dx) in [("away", -1.0), ("at the touch", 1.0)] {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(dx, 0.0, 0.0),
        )
        .unwrap();
        let b = sphere(&frame, Length::from_mm(r), &doc).unwrap().body;
        for o in [1e-9, 1e-6, 5e-6, 8e-6] {
            // x in [2 - o, 2.6 - o], y in [0, 1], z in [-0.3, 0.3] (its frame's z along x)
            let blk = block(
                &Frame::new(
                    Point3::new(2.0 - o, 0.0, -0.3),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                )
                .unwrap(),
                [1.0, 0.6, 0.6].map(Length::from_mm),
                &doc,
            )
            .unwrap()
            .body;
            let want = block_v + ball_v - cap(r, o) / 2.0;
            for (order, (x, y)) in [(&blk, &b), (&b, &blk)].into_iter().enumerate() {
                let tag = format!("seam {seam} o {o} order {order}");
                match run_done(x, y, BooleanOp::Union, doc) {
                    Ok(done) if solids(&done.body) == 1 => {
                        wrong.extend(weld_closed(&done, want, 0.0, zone, &tag));
                    }
                    other => wrong.push(format!("{tag}: {:?}", other.map(|d| solids(&d.body)))),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3997 review 2: the circle cut beside the first ball's pole with its point nearest the
/// pole 4.8e-6 to 4.95e-6 off the ball's axis (R 0.5, overlap 5e-6, azimuth 0.7, the second
/// ball's axis along the first's), in frames moved 900 and 15000 out. Within the fit's
/// tolerance (5e-6) of the axis, the use's end is taken to the pole by the fit (the pole
/// stretch's fade) and the weld builds one clean solid of exact volume in both orders; the
/// end kept off the axis and moved onto the pole's vertex by the writer widened the use past
/// the stretch the check holds, a dog-leg (a defect of the build where main held the touch).
#[test]
fn a_weld_cut_within_the_tolerance_of_a_poles_axis_far_out_is_welded() {
    let doc = doc(1e-5);
    let (rr, o, gap) = (0.5, 5e-6, 5e-6);
    let unit = |v: Vec3| v * (1.0 / v.length());
    let mut wrong = Vec::new();
    for (base, z) in [
        (
            Point3::new(731.3, -412.7, 255.9),
            Vec3::new(0.3, -0.5, 0.81),
        ),
        (
            Point3::new(12034.5, -7712.25, 3301.0),
            Vec3::new(0.05, 0.03, 1.0),
        ),
    ] {
        let za = unit(z);
        let xa = unit(Vec3::new(0.0, 0.0, 1.0).cross(za));
        let ya = za.cross(xa);
        let d = 2.0 * rr - o;
        let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
        let rw = ((rr + gap) * (rr + gap) - 0.25 * d * d).sqrt();
        for s in [4.8e-6, 4.9e-6, 4.95e-6] {
            let th = ((rw + s) / rr).asin();
            let psi: f64 = 0.7;
            let dir = xa * (th.sin() * psi.cos()) + ya * (th.sin() * psi.sin()) + za * th.cos();
            let a = framed_ball(base, rr, za, xa, doc);
            let b = framed_ball(base + dir * d, rr, za, xa, doc);
            for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("base {base:?} s {s} order {order}");
                let got = weld_or_held(u, v, want, doc, &mut wrong, &at);
                if got != (Union::Welded { collapsed: false }) {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF4171: a weld's circle passing a ball's pole 1.03 to 1.12 zones off, the pole's axis
/// inside the circle's lift's box: the radial order there was read from the surface's
/// normal over the use's uv box, whose angle range is unbounded about the pole, so no normal
/// was read and the order stayed undecided (`RadialOrder`, `Enclosure`) after the halvings.
/// Read from the ball's own normal over the use's band of latitude (the sphere's points less
/// its centre, the same direction as `S_u x S_v`), the order is decided and the union is one
/// clean solid: a ball on a block (its pole beside the block's weld) at 0.5 and 5; near and
/// far frames, both orders. Two balls (the second's axis turned a quarter, its pole beside
/// the circle) at radii 5 and 20 were here too; since PF4218 they are held at the touch, as
/// the pin holds them, and are kept as a check of that.
#[test]
fn a_weld_passing_a_pole_just_past_the_zone_has_its_radial_order_decided() {
    let doc = doc(1e-5);
    let gap = 5e-6;
    let unit = |v: Vec3| v * (1.0 / v.length());
    let far = unit(Vec3::new(0.05, 0.03, 1.0));
    let frames = [
        (
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        (
            Point3::new(12034.5, -7712.25, 3301.0),
            far,
            unit(Vec3::new(0.0, 0.0, 1.0).cross(far)),
        ),
    ];
    let mut wrong = Vec::new();
    for (base, za, xa) in frames {
        let ya = za.cross(xa);
        // Two balls: the second's pole (its axis along the first's x) beside the circle.
        // Since PF4218 two balls with a pole this near the circle are held at the touch, as
        // the pin holds them; their radial order is no longer asked. Kept as a check that
        // they hold cleanly; the blocks below still weld through the decided order.
        for (rr, s) in [(5.0, 9e-6), (20.0, 1e-5)] {
            let o = 1e-6;
            let d = 2.0 * rr - o;
            let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
            let rw = ((rr + gap) * (rr + gap) - 0.25 * d * d).sqrt();
            let th = ((rw + s) / rr).asin();
            let psi = PI + 0.05;
            let dir = xa * (th.sin() * psi.cos()) + ya * (th.sin() * psi.sin()) + za * th.cos();
            let a = framed_ball(base, rr, za, xa, doc);
            let b = framed_ball(base + dir * d, rr, xa, za, doc);
            for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("balls base {base:?} R {rr} s {s} order {order}");
                let got = weld_or_held(u, v, want, doc, &mut wrong, &at);
                if got != Union::Held {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
        }
        // A ball on a block, its pole tilted beside the block's weld.
        for (rr, o, s) in [(0.5, 5e-6, 1.2e-5), (5.0, 1e-9, 9e-6)] {
            let l = Length::from_mm;
            let corner = base - xa * (2.0 * rr) - ya * (2.0 * rr) - za * (2.0 * rr);
            let bk = block(
                &Frame::new(corner, za, xa).unwrap(),
                [l(4.0 * rr), l(4.0 * rr), l(2.0 * rr)],
                &doc,
            )
            .unwrap()
            .body;
            let hc = rr - o - gap;
            let rw = ((rr + gap) * (rr + gap) - hc * hc).sqrt();
            let t = ((rw + s) / rr).asin();
            let psi: f64 = 0.7;
            let lat = xa * psi.cos() + ya * psi.sin();
            let zb = unit(za * t.cos() - lat * t.sin());
            let xb = unit(lat.cross(zb));
            let ball = framed_ball(base + za * (rr - o), rr, zb, xb, doc);
            for (order, (u, v)) in [(&bk, &ball), (&ball, &bk)].into_iter().enumerate() {
                let at = format!("block base {base:?} R {rr} o {o} s {s} order {order}");
                match run(u, v, BooleanOp::Union, doc) {
                    Ok(u) => {
                        let (settings, mut scratch, stop) =
                            (Settings::new(), Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let found = scx_check::check(&u, &mut cx, scx_check::Scope::Full).unwrap();
                        if !found.is_clean() {
                            wrong.push(format!(
                                "{at}: full check {:?} {:?}",
                                found.list, found.undecided
                            ));
                        }
                        if solids(&u) != 1 {
                            wrong.push(format!("{at}: {} solids", solids(&u)));
                        }
                    }
                    Err(err) => wrong.push(format!("{at}: {err:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF4218: two balls (the second's axis turned a quarter), the second's pole outside the weld's
/// circle by a little past the zone (1.0023e-5 to 1.3e-5 off it at R 0.5, s 1e-5 to 1.3e-5).
/// The circle would be cut at its point nearest the pole, an end past the fit's tolerance from
/// the ball's axis but within the check's pole reach, and the check read its `u` turning there
/// as a dog-leg (`Defect(Build)` at R 0.5 in every frame). The pin (22ba5d37ce) holds every
/// such pair at the touch, two solids meeting at the point, counts [2, 2, 5]; so does scx
/// (`weld`'s `passes_pole`). Radii 0.5, 5 and 20, overlaps 1e-6 and 5e-6, near and far
/// frames, both orders.
#[test]
fn a_weld_with_a_pole_just_outside_its_circle_is_held_at_the_touch() {
    let doc = doc(1e-5);
    let gap = 5e-6;
    let unit = |v: Vec3| v * (1.0 / v.length());
    let far = unit(Vec3::new(0.05, 0.03, 1.0));
    let frames = [
        (
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        (
            Point3::new(12034.5, -7712.25, 3301.0),
            far,
            unit(Vec3::new(0.0, 0.0, 1.0).cross(far)),
        ),
    ];
    let mut wrong = Vec::new();
    for (base, za, xa) in frames {
        let ya = za.cross(xa);
        for (rr, o, s) in [
            (0.5, 1e-6, 1e-5),
            (0.5, 5e-6, 1.3e-5),
            (5.0, 1e-6, 1.2e-5),
            (20.0, 1e-6, 1e-5),
        ] {
            let d = 2.0 * rr - o;
            let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
            let rw = ((rr + gap) * (rr + gap) - 0.25 * d * d).sqrt();
            let th = ((rw + s) / rr).asin();
            let psi = PI + 0.05;
            let dir = xa * (th.sin() * psi.cos()) + ya * (th.sin() * psi.sin()) + za * th.cos();
            let a = framed_ball(base, rr, za, xa, doc);
            let b = framed_ball(base + dir * d, rr, xa, za, doc);
            for (order, (u, v)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let at = format!("balls base {base:?} R {rr} o {o} s {s} order {order}");
                let got = weld_or_held(u, v, want, doc, &mut wrong, &at);
                if got != Union::Held {
                    wrong.push(format!("{at}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF3997 review 2, PF4471: the circle through the first ball's pole (`p` 1) a quarter turn from
/// its seam and nearly so (azimuth `pi/2` and `3pi/2`, give or take up to 1e-3), so it runs along
/// the seam's meridian within the reach of its plane, the second ball's poles far off. Which side
/// of the seam it lies on is rounding's. The band was refused in one operand order and built in the
/// other: the touch's point and the pole's mark, both at the first ball's pole, each made a copy of
/// its vertex when that ball was the second operand, and the circle's section ran between the two
/// copies, closing no loop. Held at the touch in both orders until PF4471; now one vertex, welded
/// into one clean solid of exact volume in both orders. The pin (22ba5d37ce) keeps a point touch
/// there (one body, the two balls whole meeting at a vertex), the topology `Held` returns as two
/// solids: the weld goes past it. At R 20, 1e-3 off the quarter turn, the circle crosses the seam a
/// second time 2.7e-5 from the pole, past the pole zone, its piece between running within the reach
/// of the seam: that sliver is held at the touch (`grazes_seam`), in both orders. Radii 0.5, 5 and
/// 20, overlaps 1e-7 and 5e-6.
#[test]
fn a_weld_along_a_seams_meridian_through_a_pole_is_the_same_in_both_orders() {
    let doc = doc(1e-5);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let mut wrong = Vec::new();
    for rr in [0.5, R, 20.0] {
        for o in [1e-7, 5e-6] {
            let r = (rr * (1e-5 + o)).sqrt();
            let d = 2.0 * rr - o;
            let want = 2.0 * 4.0 / 3.0 * PI * rr * rr * rr - common(d, rr, rr);
            for psi in [
                0.5 * PI,
                0.5 * PI - 1e-4,
                0.5 * PI - 1e-3,
                1.5 * PI,
                1.5 * PI + 1e-4,
            ] {
                let th = r / rr;
                let dir = Vec3::new(th.sin() * psi.cos(), th.sin() * psi.sin(), th.cos());
                let a = framed_ball(Point3::new(0.0, 0.0, 0.0), rr, z, x, doc);
                let b = framed_ball(Point3::new(0.0, 0.0, 0.0) + dir * d, rr, x, z, doc);
                let got: Vec<Union> = [(&a, &b), (&b, &a)]
                    .into_iter()
                    .enumerate()
                    .map(|(order, (u, v))| {
                        let at = format!("R {rr} o {o} psi {psi:.5} order {order}");
                        weld_or_held(u, v, want, doc, &mut wrong, &at)
                    })
                    .collect();
                let one = if rr == 20.0 && psi == 0.5 * PI - 1e-3 {
                    Union::Held
                } else {
                    Union::Welded { collapsed: false }
                };
                if got != [one, one] {
                    wrong.push(format!("R {rr} o {o} psi {psi:.5}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF4075's control turned off the axes (local z along `(1, 2, 3)`) and moved up to 8e3 out:
/// the same one Full-clean solid, `Closed` and recorded, in every frame, both seams, both
/// orders. Two causes made it a `Defect` before the fix round (weld-clip-fix-1): with the
/// seam at the touch, the seam's tangent hit on the block's face beside the edge read
/// `Inside` the face by 4.8e-13 (the edge itself ruled apart there by the ball's own
/// crossings, PF2234), a face contact no lying piece holds (`Piece`); with the seam away at
/// an overlap of half the coincidence, the side arc's lens with the edge is as wide as the
/// zone, and the walk of the side face read the arc off the face by the curvatures alone
/// (`Trace`).
#[test]
fn a_weld_on_a_block_edge_closes_across_it_turned_and_far() {
    let doc = doc(1e-5);
    let zone = doc.resolution().zone().mm();
    let r = 2.0;
    let ball_v = 4.0 / 3.0 * PI * r * r * r;
    let block_v = 0.6 * 0.6;
    // world = o + m local, m's columns the images of local x, y, z
    let unit = |v: Vec3| v * (1.0 / v.length());
    let z = unit(Vec3::new(1.0, 2.0, 3.0));
    let x = unit(Vec3::new(0.3, -1.0, 0.7).cross(z));
    let y = z.cross(x);
    let dir = |l: [f64; 3]| x * l[0] + y * l[1] + z * l[2];
    let mut wrong = Vec::new();
    for o3 in [
        [0.0, 0.0, 0.0],
        [1e3, 1e3, 1e3],
        [2e3, -3e3, 5e3],
        [8e3, -8e3, 8e3],
    ] {
        let place = |l: [f64; 3]| Point3::new(o3[0], o3[1], o3[2]) + dir(l);
        for (seam, dx) in [("away", -1.0), ("at the touch", 1.0)] {
            let frame =
                Frame::new(place([0.0; 3]), dir([0.0, 0.0, 1.0]), dir([dx, 0.0, 0.0])).unwrap();
            let b = sphere(&frame, Length::from_mm(r), &doc).unwrap().body;
            for o in [1e-9, 1e-8, 1e-7, 1e-6, 5e-6, 8e-6] {
                let blk = block(
                    &Frame::new(
                        place([2.0 - o, 0.0, -0.3]),
                        dir([1.0, 0.0, 0.0]),
                        dir([0.0, 1.0, 0.0]),
                    )
                    .unwrap(),
                    [1.0, 0.6, 0.6].map(Length::from_mm),
                    &doc,
                )
                .unwrap()
                .body;
                let want = block_v + ball_v - cap(r, o) / 2.0;
                for (order, (p, q)) in [(&blk, &b), (&b, &blk)].into_iter().enumerate() {
                    let tag = format!("at {o3:?} seam {seam} o {o} order {order}");
                    match run_done(p, q, BooleanOp::Union, doc) {
                        Ok(done) if solids(&done.body) == 1 => {
                            wrong.extend(weld_closed(&done, want, 0.0, zone, &tag));
                        }
                        other => {
                            wrong.push(format!("{tag}: {:?}", other.map(|d| solids(&d.body))));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
