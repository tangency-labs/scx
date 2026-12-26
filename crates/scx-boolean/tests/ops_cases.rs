// Written for solidcorex. Apache-2.0.
//! Whole-recipe Boolean cases (81 §26, TP-boolean-a), each a placed-primitive recipe whose
//! answer is its closed form: contacts along a line, voids filled and kept out, tolerance-edge
//! placements (a hair sunk, a hair short of tangent), grazing a seam, and a ball whose poles
//! lie on another body's wall. Each result is judged by the contract (`scx_check::contract`),
//! its solid regions and its volume against the closed form; nothing is read from the pin.
//!
//! A case the Boolean answers wrongly is `#[ignore]`d with its cause, and listed in 81 §26.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names,
    clippy::similar_names
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean, boolean_all};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The block with corner `o` and edges `size`.
fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The cylinder of radius `r` and height `h` standing on `base`, along +z.
fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(&at(base), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// The cylinder on the frame `f`.
fn cyl_on(f: &Frame, r: f64, h: f64) -> Brep {
    cylinder(f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// The ball of radius `r` about `c`, its seam meridian turned `turn` radians about +z from +x.
fn ball(c: [f64; 3], r: f64, turn: f64) -> Brep {
    let (s, k) = turn.sin_cos();
    sphere(
        &frame(c, [0.0, 0.0, 1.0], [k, s, 0.0]),
        mm(r),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    done(a, b, op).map(|d| d.body)
}

/// `a op b` with its report.
fn done(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

fn go(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

/// The cases a test saw the Boolean refuse by name (`Unsupported`), as `label: name`. A refusal
/// is a stated answer, never a wrong body; the test lists the ones it expects today, so a case
/// that gains support (or one that starts failing another way) fails the list.
#[derive(Default)]
struct Log(Vec<String>);

impl Log {
    /// `a op b`, or `None` when the Boolean answers `Unsupported`; any other error is a failure.
    fn ans(&mut self, label: &str, a: &Brep, b: &Brep, op: BooleanOp) -> Option<Brep> {
        match run(a, b, op) {
            Ok(r) => Some(r),
            Err(e @ BooleanError::Unsupported(_)) => {
                self.0.push(format!("{label} {op:?}: {}", e.name()));
                None
            }
            Err(e) => {
                self.0.push(format!("{label} {op:?}: DEFECT {e:?}"));
                None
            }
        }
    }

    /// The refusals seen are exactly `want`, and the defects exactly `known`: each a case's
    /// label and the defect's name, the work each still waits on named where the test lists
    /// it. A defect cleared fails the list as surely as a new one, so the list only shrinks.
    fn expect_known(self, want: &[&str], known: &[(&str, &str)]) {
        let (defects, refused): (Vec<_>, Vec<_>) =
            self.0.into_iter().partition(|r| r.contains(": DEFECT"));
        let mut seen: Vec<String> = defects
            .iter()
            .map(|d| {
                // `Defect(Name {..})` or `Refused(Name)`: the inner name
                let (case, error) = d.split_once(": DEFECT ").unwrap_or((d, ""));
                let inner = error.split_once('(').map_or(error, |(_, rest)| rest);
                let name = inner.split([' ', '(', ')']).next().unwrap_or("");
                format!("{case}: {name}")
            })
            .collect();
        seen.sort();
        let mut listed: Vec<String> = known.iter().map(|(c, n)| format!("{c}: {n}")).collect();
        listed.sort();
        assert_eq!(
            seen, listed,
            "defects seen, against defects known: {defects:#?}"
        );
        Self(refused).expect(want, true);
    }

    /// The refusals seen are exactly `want`. A `DEFECT` (the method's own failure, never a
    /// stated refusal) is a failure only when `strict`; the whole-case tests that set it are
    /// `#[ignore]`d with their cause.
    fn expect(self, want: &[&str], strict: bool) {
        let (defects, refused): (Vec<_>, Vec<_>) =
            self.0.into_iter().partition(|r| r.contains(": DEFECT"));
        assert!(!strict || defects.is_empty(), "defects: {defects:#?}");
        let mut got = refused;
        got.sort();
        got.dedup();
        let mut want: Vec<String> = want.iter().map(|s| (*s).to_string()).collect();
        want.sort();
        assert_eq!(got, want, "refusals seen, against refusals expected");
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The default resolution: the coincidence reach of made operands.
const REACH: f64 = 1e-5;

/// The area of `body`'s boundary.
fn area(body: &Brep) -> f64 {
    scx_mass::area(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The faces of `body` flat in the plane z = `z0` (by their boxes).
fn flat_at(body: &Brep, z0: f64) -> usize {
    body.faces()
        .filter_map(scx_brep::Face::bounding_box)
        .filter(|b| {
            b.max_at(Axis::Z) - b.min_at(Axis::Z) < 1e-3
                && (0.5 * (b.max_at(Axis::Z) + b.min_at(Axis::Z)) - z0).abs() < 1e-3
        })
        .count()
}

fn near(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-7 * want.abs().max(1.0)
}

fn is_empty(body: &Brep) -> bool {
    body.faces().len() == 0 && body.regions().all(|r| !r.is_solid())
}

/// The solid regions of `body`.
fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The shells that bound solid regions.
fn shells(body: &Brep) -> usize {
    body.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

/// `body` keeps the contract: closed, manifold up to radial contacts, outward. A sign the
/// certified volume cannot yet settle beside a traced edge is not a failure of the body.
fn proved(body: &Brep, what: &str) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_check::contract(body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

/// A union of two free solids touching along a line within the resolution, the line the sole
/// link between them (PF3404, by PF3356's rule): two solids sharing the line's edge of four
/// fins (D5), valid under the radial contract, the volumes' sum `sum` within `lens` (the sliver
/// an overlap inside the coincidence shares, read as a touch) and 2e-9 of itself. Where they
/// overlap (`lens` past 0) the neck that joined them is gone, recorded once as collapsed with a
/// bound that holds it (PF6251); an exact touch removes nothing.
fn at_line(body: &Brep, sum: f64, lens: f64, what: &str) {
    assert_eq!(solids(body), 2, "{what}: solids");
    assert_eq!(
        body.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "{what}: edges of four fins"
    );
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    match body.removed() {
        [] => assert!(lens == 0.0, "{what}: the neck went unrecorded"),
        [r] => assert!(
            r.how == Removal::Collapsed && 0.0 < lens && lens <= r.bound,
            "{what}: {r:?} for a lens of {lens}"
        ),
        more => panic!("{what}: {more:?}"),
    }
    let v = volume(body);
    assert!(
        (v - sum).abs() <= lens + 2e-9 * sum,
        "{what}: volume {v} against {sum}, lens {lens}"
    );
}

/// One valid solid of volume `want`.
fn one_solid_of(body: &Brep, want: f64, what: &str) {
    proved(body, what);
    assert_eq!(solids(body), 1, "{what}: solids");
    let v = volume(body);
    assert!(near(v, want), "{what}: volume {v}, closed form {want}");
}

// ---------------------------------------------------------------------------------------
// Contacts and voids

#[test]
fn apart_blocks_intersect_in_nothing() {
    let a = blk([0.0; 3], [1.0; 3]);
    let b = blk([5.0, 0.0, 0.0], [1.0; 3]);
    for (x, y) in [(&a, &b), (&b, &a)] {
        let i = go(x, y, BooleanOp::Intersect);
        assert!(is_empty(&i));
    }
    // A block less one that holds it is nothing.
    assert!(is_empty(&go(
        &blk([1.0; 3], [1.0; 3]),
        &blk([0.0; 3], [3.0; 3]),
        BooleanOp::Subtract
    )));
    // Their difference is the minuend, and their union is both.
    let d = go(&a, &b, BooleanOp::Subtract);
    one_solid_of(&d, 1.0, "difference");
    let u = go(&a, &b, BooleanOp::Union);
    proved(&u, "union");
    assert_eq!(solids(&u), 2);
    assert!(near(volume(&u), 2.0));
}

#[test]
fn blocks_touching_along_an_edge_unite_to_two_solids() {
    let a = blk([0.0; 3], [1.0; 3]);
    let b = blk([1.0, 1.0, 0.0], [1.0; 3]);
    let u = go(&a, &b, BooleanOp::Union);
    proved(&u, "union");
    assert!(near(volume(&u), 2.0), "{}", volume(&u));
    assert_eq!(solids(&u), 2);
    assert!(is_empty(&go(&a, &b, BooleanOp::Intersect)));
    // The difference leaves the minuend whole.
    one_solid_of(&go(&a, &b, BooleanOp::Subtract), 1.0, "difference");
}

/// A 20 block with a closed void at its middle: a 10 cube void, or a sphere void of radius 5.
fn block_with_void(cube: bool) -> Brep {
    let tool = if cube {
        blk([5.0; 3], [10.0; 3])
    } else {
        ball([10.0; 3], 5.0, 0.0)
    };
    go(&blk([0.0; 3], [20.0; 3]), &tool, BooleanOp::Subtract)
}

#[test]
fn a_union_that_fills_a_void_is_the_whole_block() {
    // Every face of the void is deleted and the region they joined is material; the tool's
    // faces lie on the void's or inside the material, so none of them is copied in.
    let fillers = [
        (true, blk([5.0; 3], [10.0; 3])),
        (true, blk([4.0; 3], [12.0; 3])),
        (true, blk([5.0, 4.0, 4.0], [12.0; 3])),
        (false, ball([10.0; 3], 5.0, 0.0)),
        (false, ball([10.0; 3], 6.0, 0.0)),
        (false, blk([5.0; 3], [10.0; 3])),
    ];
    for (n, (cube, filler)) in fillers.iter().enumerate() {
        let u = go(&block_with_void(*cube), filler, BooleanOp::Union);
        one_solid_of(&u, 8000.0, &format!("filler {n}"));
        assert_eq!(shells(&u), 1, "filler {n}: no void is left");
        assert_eq!(u.faces().len(), 6, "filler {n}");
    }
    // A filler that leaves part of the void keeps that part: 20^3 - 10 * 10 * 1.
    let part = blk([6.0, 5.0, 5.0], [10.0; 3]);
    let u = go(&block_with_void(true), &part, BooleanOp::Union);
    one_solid_of(&u, 7900.0, "a filler short of the void");
    assert_eq!(shells(&u), 2);
}

#[test]
fn a_block_on_a_void_is_kept_out_by_a_difference_and_shares_nothing_with_it() {
    let cube = blk([5.0; 3], [10.0; 3]);
    // The faces bound material on opposite sides: a difference keeps them, so the body is
    // unchanged; an intersection deletes them and leaves nothing.
    let d = go(&block_with_void(true), &cube, BooleanOp::Subtract);
    one_solid_of(&d, 7000.0, "difference");
    assert_eq!(d.faces().len(), 12);
    assert!(is_empty(&go(
        &block_with_void(true),
        &cube,
        BooleanOp::Intersect
    )));
}

/// A cylinder cavity whose side touches the block's y = 5 wall along a line (and the x = 25 wall
/// too, in the second cut): the wall between the cavity and the outside is thinner than the
/// resolution beside each line, so it is opened (PF2887; Brett's sub-resolution ruling (a),
/// (b)): one solid of one shell, no void, no edge of four fins, a mouth per line closed at
/// the cavity's end rims, each recorded `Opened` with the volume within their bounds. Before
/// PF2887 each line was a slit in the wall (`BO31b`), an edge of four fins joining the
/// cavity's faces to the block's, the cavity a void of its own (as the pin builds it).
#[test]
fn a_cavity_touching_the_outside_along_a_line_opens_its_mouth() {
    let mut log = Log::default();
    for (base, touches) in [([30.0, 7.5, 22.5], 1), ([27.5, 7.5, 22.5], 2)] {
        let b = blk([25.0, 5.0, 12.5], [20.0, 30.0, 22.5]);
        let cavity = cyl(base, 2.5, 10.0);
        let label = format!("{base:?}");
        if let Some(d) = log.ans(&label, &b, &cavity, BooleanOp::Subtract) {
            let want = 20.0 * 30.0 * 22.5 - PI * 2.5 * 2.5 * 10.0;
            proved(&d, &label);
            assert_eq!(solids(&d), 1, "{label}: solids");
            assert_eq!(shells(&d), 1, "{label}: one shell");
            let voids = d
                .regions()
                .filter(|r| !r.is_solid() && !r.is_outside())
                .count();
            assert_eq!(voids, 0, "{label}: no void");
            assert!(d.edges().all(|e| e.fins().len() == 2), "{label}: manifold");
            let removed = d.removed();
            assert_eq!(removed.len(), touches, "{label}: {removed:?}");
            assert!(
                removed.iter().all(|r| r.how == Removal::Opened),
                "{label}: {removed:?}"
            );
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let v = volume(&d);
            assert!(
                (v - want).abs() <= bound,
                "{label}: volume {v} against {want}, bound {bound}"
            );
        }
        // The cavity is inside the block: their common part is the cavity.
        if let Some(back) = log.ans(&label, &cavity, &b, BooleanOp::Intersect) {
            assert!(near(volume(&back), PI * 2.5 * 2.5 * 10.0), "{label}");
        }
    }
    log.expect(&[], true);
}

/// Two solids touching along a line at 1 to 1000 times the size, whose faces leave the line
/// together and part as the square of the distance over the radius.
fn a_large_cylinder_resting_on_a_block_edge_unites_to_one_solid_cases(strict: bool) {
    let mut log = Log::default();
    for k in [1.0, 10.0, 40.0, 100.0, 1000.0] {
        let cylinder = || {
            cyl_on(
                &frame([0.0, 15.0 * k, 2.5 * k], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                7.5 * k,
                25.0 * k,
            )
        };
        let block = || blk([0.0; 3], [5.0 * k, 7.5 * k, 5.0 * k]);
        // The block's face y = 7.5 k is tangent to the cylinder (axis at y = 15 k,
        // z = 2.5 k, radius 7.5 k) along the line z = 2.5 k across it.
        let want = (PI * 7.5 * 7.5 * 25.0 + 5.0 * 7.5 * 5.0) * (k * k * k);
        for (order, (a, b)) in [(cylinder(), block()), (block(), cylinder())]
            .into_iter()
            .enumerate()
        {
            let label = format!("k {k} order {order}");
            if let Some(u) = log.ans(&label, &a, &b, BooleanOp::Union) {
                at_line(&u, want, 0.0, &label);
            }
            if let Some(i) = log.ans(&label, &a, &b, BooleanOp::Intersect) {
                assert!(is_empty(&i), "{label}");
            }
        }
    }
    log.expect(&REST_REFUSED, strict);
}

/// The line is the sole link between the two at every size, so the union is two solids
/// sharing its edge of four fins ([`at_line`], PF3404; one solid, the crevice closed, from
/// PF2957 to PF3407); the intersections are empty. The pin builds two solids sharing
/// nothing, docs/12 near-touch-union-two-lumps.
// Every union was `NonManifold` before BO31b: the cylinder's side is slit along the line.
const REST_REFUSED: [&str; 0] = [];

#[test]
fn two_large_cylinders_touching_along_a_line_unite_to_two_solids() {
    let mut log = Log::default();
    for k in [1.0, 100.0, 1000.0] {
        let left = || cyl([0.0; 3], 7.5 * k, 25.0 * k);
        let right = || cyl([15.0 * k, 0.0, 2.5 * k], 7.5 * k, 25.0 * k);
        let want = 2.0 * PI * 7.5 * 7.5 * 25.0 * (k * k * k);
        for (order, (a, b)) in [(left(), right()), (right(), left())]
            .into_iter()
            .enumerate()
        {
            let label = format!("k {k} order {order}");
            if let Some(u) = log.ans(&label, &a, &b, BooleanOp::Union) {
                proved(&u, &label);
                assert_eq!(solids(&u), 2, "{label}");
                let v = volume(&u);
                assert!(near(v, want), "{label}: {v}, closed form {want}");
            }
        }
        if let Some(i) = log.ans(&format!("k {k}"), &left(), &right(), BooleanOp::Intersect) {
            assert!(is_empty(&i), "k {k}");
        }
    }
    log.expect(&TWO_REFUSED, true);
}

// Every union was `NonManifold` before BO31b: each wall is slit along the line.
const TWO_REFUSED: [&str; 0] = [];

/// Two equal cylinders of radius 5 along z from -30 to 30, at x = 26 and x = 36 - eps, so that
/// they overlap by eps, united (the pin's #23685). Below the contact tolerance (1e-5) the walls
/// touch along one line and the coplanar caps' rims at one point: the union is the two solids
/// touching along the line, of the two volumes 2 pi 5^2 60 (the lens they share is under
/// 6e-6 mm^3). Each pair is run with both seams on the touching line (frame x along +x and -x),
/// one on it (both along +x, the pin's frames), both off it (along +y) and both where SolidCraft's
/// `rod` puts them (0.6131 rad from +x), in both orders. At
/// the zone itself (`36 - eps` 1.0000000003e-5 apart in floats) the lens is a true crossing
/// (the 12-12 point touch-vs-crossing ruling, PF6232; a touch by PF1179's reach before, and in
/// the pin, which builds two lumps at the summed volume): one solid less the lens, every seam
/// placement, both orders.
#[test]
fn two_cylinders_overlapping_by_up_to_the_tolerance_unite_as_touching() {
    let want = 2.0 * PI * 25.0 * 60.0;
    let (s, c) = 0.6131_f64.sin_cos();
    let mut log = Log::default();
    for eps in [1e-7, 5e-6, 1e-5] {
        for (seam, (xa, xb)) in [
            ("on", ([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0])),
            ("one", ([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])),
            ("off", ([0.0, 1.0, 0.0], [0.0, 1.0, 0.0])),
            ("rod", ([c, s, 0.0], [c, s, 0.0])),
        ] {
            let a = cyl_on(&frame([26.0, 0.0, -30.0], [0.0, 0.0, 1.0], xa), 5.0, 60.0);
            let b = cyl_on(
                &frame([36.0 - eps, 0.0, -30.0], [0.0, 0.0, 1.0], xb),
                5.0,
                60.0,
            );
            for (order, (p, q)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                let label = format!("eps {eps} seam {seam} order {order}");
                if let Some(u) = log.ans(&label, p, q, BooleanOp::Union) {
                    proved(&u, &label);
                    let v = volume(&u);
                    if eps < 1e-5 {
                        assert_eq!(solids(&u), 2, "{label}");
                        assert!(near(v, want), "{label}: {v}, closed form {want}");
                    } else {
                        // The lens of two equal circles `d` apart over the height 60: two
                        // segments of half-chord `q`, `x = d / 2` from each centre.
                        let (x, h) = (0.5 * (10.0 - eps), 60.0);
                        let q = ((5.0 - x) * (5.0 + x)).sqrt();
                        let lens = 2.0 * (25.0 * scx_num::fmath::atan2(q, x) - x * q) * h;
                        assert_eq!(solids(&u), 1, "{label}");
                        assert!(
                            (v - (want - lens)).abs() <= 0.1 * lens,
                            "{label}: {v}, lens {lens}"
                        );
                    }
                }
            }
        }
    }
    log.expect(&[], true);
}

/// A cylinder of radius 9 lying along x on a block's top face (z = 0), sunk `d` into it, joined.
/// Up to the resolution (1e-5) the overlap lies inside the coincidence: a line touch (12-12
/// depth ruling), the line the sole link between the free cylinder and the block, so two
/// solids sharing its edge of four fins ([`at_line`], PF3404; one solid, the crevice closed,
/// from PF2957 to PF3407). Past it (2e-5) one solid, the exact union, as before. The exact union is the two less the lens they share, a circular segment of depth
/// `d` over the length. Each with the cylinder's seam off the line (along +y) and on it
/// (along -z, the pin's frame). Before PF2957 up to 1e-5 the top face was slit along the line
/// (`BO31b`): two solids meeting at an edge of four fins (the pin builds two solids sharing
/// nothing, docs/12 near-touch-union-two-lumps).
#[test]
fn a_cylinder_sunk_a_hair_into_a_flat_face_joins_it() {
    let (r, len) = (9.0, 30.0);
    let whole = 40.0 * 40.0 * 10.0 + PI * r * r * len;
    let mut log = Log::default();
    for (d, touch) in [(1e-6, true), (5e-6, true), (1e-5, true), (2e-5, false)] {
        let lens = (r * r * scx_num::fmath::acos((r - d) / r)
            - (r - d) * (2.0 * r * d - d * d).sqrt())
            * len;
        for (seam, x) in [("off", [0.0, 1.0, 0.0]), ("on", [0.0, 0.0, -1.0])] {
            let b = blk([-20.0, -20.0, -10.0], [40.0, 40.0, 10.0]);
            let c = cyl_on(&frame([-15.0, 0.0, r - d], [1.0, 0.0, 0.0], x), r, len);
            let label = format!("d {d} seam {seam}");
            if let Some(u) = log.ans(&label, &b, &c, BooleanOp::Union) {
                if touch {
                    at_line(&u, whole, lens, &label);
                } else {
                    proved(&u, &label);
                    assert_eq!(solids(&u), 1, "{label}");
                    let v = volume(&u);
                    assert!(
                        (v - whole).abs() <= 1e-8 * whole + 2e-5 * 2e-5 * 60.0,
                        "{label}: {v}, closed form {whole}"
                    );
                }
            }
        }
    }
    log.expect(&SUNK_REFUSED, true);
}

/// Up to 1e-5 the crevice is closed (PF2957); before it the top face was slit along the line
/// (`BO31b`), and at 1e-5, where the line stands the tolerance off the top face with no exact
/// pcurve on it, the slit's use was fitted (PF2235; refused `non_manifold` before).
const SUNK_REFUSED: [&str; 0] = [];

/// A 0.68 mm sphere and a block whose edge runs 4.2e-6 deep inside it, across the sphere's seam,
/// with a corner 9.8e-6 outside it: each of the union, the intersection and the difference is
/// one valid solid, and their volumes add up (union + common = sphere + block, difference +
/// common = sphere) to 1e-6 of the sphere.
fn a_block_edge_grazing_a_tiny_sphere_across_its_seam_gives_valid_solids_cases(strict: bool) {
    let c = [
        0.000_620_018_136_026_583_4,
        -0.000_460_304_429_701_722_37,
        0.000_076_983_630_377_661_13,
    ];
    let r = 0.000_681_902_795_490_716_8_f64;
    let o = [
        0.000_510_378_840_547_897,
        -0.000_598_367_716_621_174,
        0.000_197_124_463_185_099_34,
    ];
    let d = [
        0.000_776_710_634_559_774_7,
        0.000_535_188_654_593_634_2,
        0.000_719_601_710_449_030_5,
    ];
    let sphere_v = 4.0 / 3.0 * PI * r * r * r;
    let block_v = d[0] * d[1] * d[2];
    let mut log = Log::default();
    let mut make = |op| {
        let a = ball(c, r, 0.0);
        let b = blk(o, d);
        log.ans("graze", &a, &b, op).map(|body| {
            proved(&body, &format!("{op:?}"));
            assert_eq!(solids(&body), 1, "{op:?}");
            for (name, pin) in GRAZE_PIN_VERTICES {
                let off = body
                    .vertices()
                    .map(|v| v.point().distance(Point3::new(pin[0], pin[1], pin[2])))
                    .fold(f64::INFINITY, f64::min);
                assert!(off <= 1e-16, "{op:?}: {name} {off:e} from the pin's vertex");
            }
            volume(&body)
        })
    };
    let union = make(BooleanOp::Union);
    let common = make(BooleanOp::Intersect);
    let difference = make(BooleanOp::Subtract);
    if let (Some(union), Some(common), Some(difference)) = (union, common, difference) {
        let off = [
            union + common - sphere_v - block_v,
            difference + common - sphere_v,
        ];
        assert!(
            off.iter().all(|v| v.abs() <= 1e-6 * sphere_v),
            "union {union:e} common {common:e} difference {difference:e}"
        );
    }
    log.expect(&GRAZE_REFUSED, strict);
}

/// The box's bottom edge crosses the sphere twice, 1.49e-4 apart, and between the crossings
/// runs inside it (4.2e-6 deep at the seam): each crossing is a vertex, proved by the line's
/// closed-form roots, and the edge between them is off the sphere (PF2234; refused
/// `touch_spread` before).
const GRAZE_REFUSED: [&str; 0] = [];

/// The pin's vertices of the graze (pin ba1011fe0d, all three operations): where the bottom
/// edge crosses the sphere (`L`, `R`), and where the x-max face's circle crosses the sphere's
/// seam (`top`).
const GRAZE_PIN_VERTICES: [(&str, [f64; 3]); 3] = [
    (
        "L",
        [
            0.001_287_089_475_107_672,
            -0.000_534_959_847_234_229_5,
            0.000_197_124_463_185_099_34,
        ],
    ),
    (
        "R",
        [
            0.001_287_089_475_107_672,
            -0.000_385_649_012_169_215_3,
            0.000_197_124_463_185_099_34,
        ],
    ),
    (
        "top",
        [
            0.001_287_089_475_107_672,
            -0.000_460_304_429_701_722_37,
            0.000_218_430_620_711_912_13,
        ],
    ),
];

/// The area two circles of radius `r` whose centres are `d` apart have in common.
fn lens_area(r: f64, d: f64) -> f64 {
    2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt()
}

/// Two parallel holes of radius 2.5 whose axes are 5 - eps apart, a hair less than tangent: each
/// cut is one valid solid of the plate less the holes' union, whose volume is the holes' areas
/// less the lens they share (nothing shared up to eps = 0), in either order, up to the contact
/// tolerance (1e-5) and past the walls' crossing (2e-5). Between the two (1.5e-5) the cut may be
/// refused but is never a valid solid of another volume. At eps = -1e-9 the holes stand a wall
/// of 1e-9 apart, thinner than the resolution: the wall is gone and the cut is the one solid
/// of the holes touching, pinched to an edge of four fins (D5, the pin's answer), the pinch
/// named and recorded (PF3319, Brett 12-12 ruling (b); refused `ThinnerThanResolution`,
/// PF506, until then). The two cylinders unite to two solids touching along the line.
fn parallel_holes_a_hair_less_than_tangent_cut_as_touching_cases(strict: bool) {
    let plate = || blk([0.0; 3], [20.0, 20.0, 10.0]);
    let hole = |y: f64| cyl([10.0, y, -1.0], 2.5, 12.0);
    let r = 2.5;
    let lens = |eps: f64| {
        if eps > 0.0 {
            lens_area(r, 5.0 - eps)
        } else {
            0.0
        }
    };
    let mut log = Log::default();
    let mut cut_twice = |label: &str, one: &Brep, two: &Brep| {
        let first = go(&plate(), one, BooleanOp::Subtract);
        log.ans(label, &first, two, BooleanOp::Subtract)
    };
    for eps in [-1e-9, 1e-9, 2.3e-9, 1e-8, 1e-7, 3e-6, 9.9e-6, 2.5e-5] {
        let want = 4000.0 - (2.0 * PI * r * r - lens(eps)) * 10.0;
        for (y1, y2) in [(10.0, 5.0 + eps), (5.0 + eps, 10.0)] {
            let label = format!("eps {eps}, holes {y1} {y2}");
            if eps < 0.0 {
                let first = go(&plate(), &hole(y1), BooleanOp::Subtract);
                let got = done(&first, &hole(y2), BooleanOp::Subtract)
                    .unwrap_or_else(|e| panic!("{label}: {e:?}"));
                one_solid_of(&got.body, want, &label);
                assert!(
                    got.body.edges().any(|e| e.fins().len() == 4),
                    "{label}: no edge of four fins"
                );
                crate::x::removal_recorded(&got, 0.0, &label);
                continue;
            }
            if let Some(c) = cut_twice(&label, &hole(y1), &hole(y2)) {
                one_solid_of(&c, want, &label);
            }
        }
    }
    let eps = 1.5e-5;
    let want = 4000.0 - (2.0 * PI * r * r - lens(eps)) * 10.0;
    for (y1, y2) in [(10.0, 5.0 + eps), (5.0 + eps, 10.0)] {
        // A refusal is allowed here; a valid solid of another volume is not.
        if let Some(c) = cut_twice(&format!("eps {eps}"), &hole(y1), &hole(y2)) {
            one_solid_of(&c, want, &format!("eps {eps}"));
        }
    }
    for eps in [-1e-9, 1e-9, 2.3e-9, 1e-8, 1e-7] {
        let label = format!("union {eps}");
        if let Some(u) = log.ans(&label, &hole(10.0), &hole(5.0 + eps), BooleanOp::Union) {
            proved(&u, &label);
            assert_eq!(solids(&u), 2, "{label}");
            let want = (2.0 * PI * r * r - lens(eps)) * 12.0;
            assert!(near(volume(&u), want), "{label}: {}", volume(&u));
        }
    }
    log.expect(&HOLES_REFUSED, strict);
}

const HOLES_REFUSED: [&str; 0] = [];

/// Two unit blocks touching along the edge x = y = 1 (one body, two solids): subtract
/// `[0.5, 1.5]^2 x [0, 0.5]` (an eighth of a unit from each block, across the edge) leaves 1.75;
/// intersect `[0.5, 1.5]^2 x [0, 1]` keeps 0.5; union with a far unit block gives 3.
#[test]
fn two_solids_touching_along_an_edge_take_booleans_in_closed_form() {
    let pair = go(
        &blk([0.0; 3], [1.0; 3]),
        &blk([1.0, 1.0, 0.0], [1.0; 3]),
        BooleanOp::Union,
    );
    let cut = go(
        &pair,
        &blk([0.5, 0.5, 0.0], [1.0, 1.0, 0.5]),
        BooleanOp::Subtract,
    );
    proved(&cut, "subtract");
    assert!(near(volume(&cut), 1.75), "{}", volume(&cut));
    let kept = go(
        &pair,
        &blk([0.5, 0.5, 0.0], [1.0, 1.0, 1.0]),
        BooleanOp::Intersect,
    );
    proved(&kept, "intersect");
    assert!(near(volume(&kept), 0.5), "{}", volume(&kept));
    let far = go(&pair, &blk([5.0, 0.0, 0.0], [1.0; 3]), BooleanOp::Union);
    proved(&far, "union");
    assert!(near(volume(&far), 3.0), "{}", volume(&far));
    assert_eq!(solids(&far), 3);
}

// ---------------------------------------------------------------------------------------
// A ball whose poles lie on another body's wall

fn lens(r: f64, rho: f64, c: f64) -> f64 {
    if rho <= 0.0 || c >= r + rho {
        return 0.0;
    }
    if c <= (r - rho).abs() {
        return PI * r.min(rho).powi(2);
    }
    let a1 = ((c * c + r * r - rho * rho) / (2.0 * c * r))
        .clamp(-1.0, 1.0)
        .acos();
    let a2 = ((c * c + rho * rho - r * r) / (2.0 * c * rho))
        .clamp(-1.0, 1.0)
        .acos();
    let k = ((-c + r + rho) * (c + r - rho) * (c - r + rho) * (c + r + rho))
        .max(0.0)
        .sqrt();
    r * r * a1 + rho * rho * a2 - 0.5 * k
}

/// `f` over `[a, b]` by tanh-sinh quadrature at step `h` (endpoint singularities included).
fn tanh_sinh(f: impl Fn(f64) -> f64, a: f64, b: f64, h: f64) -> f64 {
    let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
    let mut sum = 0.0;
    for k in 0..10_000 {
        let t = f64::from(k) * h;
        let u = PI / 2.0 * t.sinh();
        let (x, w) = (u.tanh(), PI / 2.0 * t.cosh() / u.cosh().powi(2));
        if w < 1e-300 || 1.0 - x < 1e-17 {
            break;
        }
        sum += w * f(mid + half * x);
        if k > 0 {
            sum += w * f(mid - half * x);
        }
    }
    sum * h * half
}

/// The volume of the radius 6 ball about (0, `c`, 20) inside the radius `radius(z)` about the z
/// axis: the integral over z of the lens its section (radius sqrt(36 - (z-20)^2), centred `c`
/// from the axis) shares with the circle of radius `radius(z)`, by tanh-sinh quadrature between
/// the heights where a lens turns whole or empty (found by bisection). Steps 1/32 and 1/64
/// must agree to 1e-13 relative.
fn ball_inside(radius: impl Fn(f64) -> f64, c: f64) -> f64 {
    let section = |z: f64| (36.0 - (z - 20.0) * (z - 20.0)).max(0.0).sqrt();
    let kink = |z: f64| section(z) - (radius(z) - c).abs();
    let mut cuts = vec![14.0];
    let n = 1200;
    for i in 0..n {
        let (mut a, mut b) = (
            14.0 + 12.0 * f64::from(i) / f64::from(n),
            14.0 + 12.0 * f64::from(i + 1) / f64::from(n),
        );
        if (kink(a) > 0.0) != (kink(b) > 0.0) {
            for _ in 0..200 {
                let m = (a + b) / 2.0;
                if (kink(a) > 0.0) == (kink(m) > 0.0) {
                    a = m;
                } else {
                    b = m;
                }
            }
            cuts.push((a + b) / 2.0);
        }
    }
    cuts.push(26.0);
    let v = |h: f64| {
        cuts.windows(2)
            .map(|w| tanh_sinh(|z| lens(radius(z), section(z), c), w[0], w[1], h))
            .sum::<f64>()
    };
    let (coarse, fine) = (v(1.0 / 32.0), v(1.0 / 64.0));
    assert!(
        (coarse - fine).abs() <= 1e-13 * fine.abs().max(1.0),
        "{coarse} {fine}"
    );
    fine
}

/// `a` less `b` is one valid solid of `want`; the failure, if any, in words.
fn cut_is_valid_solid(log: &mut Log, a: &Brep, b: &Brep, want: f64, what: &str) -> Option<String> {
    match log.ans(what, a, b, BooleanOp::Subtract) {
        Some(r) => {
            let doc = Document::default();
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let valid = matches!(
                scx_check::contract(&r, &mut cx, Contacts::Radial),
                Ok(_) | Err(ContractError::Mass(_))
            );
            let v = volume(&r);
            let off = (v - want).abs() / want;
            (!valid || solids(&r) != 1 || off.is_nan() || off > 1e-8)
                .then(|| format!("{what}: valid {valid}, {v} mm3 ({off:e} off {want})"))
        }
        None => None,
    }
}

/// The ball's poles on a plane and on a cone: a block on one side of the plane y = 0 (which
/// holds the ball's seam meridian) or x = 0 (square to it) less the ball about the origin: the
/// plane cuts the ball in a great circle through both poles, V = 20 * 10 * 20 less half the
/// ball. A frustum about +z, radius 60 at z = 0 to 40 at z = 40, less the ball about (0, 47, 20):
/// its top pole (0, 47, 26) is on the cone and the line runs into it along the ball's seam
/// meridian; V = frustum less the ball inside radius 60 - z/2.
#[test]
fn a_ball_with_its_poles_on_a_plane_or_a_cone_is_cut() {
    let half_ball = 2.0 / 3.0 * PI * 216.0;
    let mut log = Log::default();
    let mut failed = Vec::new();
    // The seam meridian lies in x > 0 (y = 0) at turn 0; turned a quarter turn it is in y > 0.
    for (turn, lo, size) in [
        (0.0, [-10.0, 0.0, -10.0], [20.0, 10.0, 20.0]),
        (0.0, [0.0, -10.0, -10.0], [10.0, 20.0, 20.0]),
    ] {
        failed.extend(cut_is_valid_solid(
            &mut log,
            &blk(lo, size),
            &ball([0.0; 3], 6.0, turn),
            4000.0 - half_ball,
            &format!("plane at {lo:?}"),
        ));
    }
    let frustum = PI * 40.0 / 3.0 * (3600.0 + 2400.0 + 1600.0);
    let cone_body = cone(
        &at([0.0; 3]),
        [mm(60.0), mm(40.0)],
        mm(40.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    failed.extend(cut_is_valid_solid(
        &mut log,
        &cone_body,
        &ball([0.0, 47.0, 20.0], 6.0, 0.0),
        frustum - ball_inside(|z| 60.0 - z / 2.0, 47.0),
        "cone",
    ));
    assert!(failed.is_empty(), "{failed:#?}");
    log.expect(&[], true);
}

/// The ball's poles on a cylinder's seam: a solid cylinder r 50, z 0..40, its seam on +x, less
/// the ball about (50, 0, 20), the ball's own seam on the line's meridian there or square to it;
/// V = pi 50^2 40 less the ball inside radius 50.
#[test]
fn a_ball_with_its_poles_on_a_cylinders_seam_is_cut() {
    let inside = ball_inside(|_| 50.0, 50.0);
    let mut log = Log::default();
    let mut failed = Vec::new();
    // The half roll's end edge (y = 0): the ball is symmetric about that plane, so half of it
    // lies between radii 48 and 50.
    let between = inside - ball_inside(|_| 48.0, 50.0);
    for turn in [0.0, PI / 2.0] {
        failed.extend(cut_is_valid_solid(
            &mut log,
            &half_roll(0),
            &ball([50.0, 0.0, 20.0], 6.0, turn),
            3920.0 * PI - between / 2.0,
            &format!("roll's end edge, turned {turn}"),
        ));
        failed.extend(cut_is_valid_solid(
            &mut log,
            &cyl([0.0; 3], 50.0, 40.0),
            &ball([50.0, 0.0, 20.0], 6.0, turn),
            PI * 2500.0 * 40.0 - inside,
            &format!("turned {turn}"),
        ));
    }
    assert!(failed.is_empty(), "{failed:#?}");
    // Before BO32b the roll's end edge cases stopped at `ssi_pair`.
    log.expect(&[], true);
}

/// The half roll r 48..50 about the z axis, z 0..40, on the y > 0 side: a ring of two
/// cylinders cut by a half space. `frame` turns the cylinders' frames (seam on +x or -x, about
/// +z or -z), as the pin's sixteen frames of the walls' cylinders did.
fn half_roll(frame_no: u32) -> Brep {
    let (zdir, xdir, base) = match frame_no % 4 {
        0 => ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0),
        1 => ([0.0, 0.0, -1.0], [-1.0, 0.0, 0.0], 40.0),
        2 => ([0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], 0.0),
        _ => ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], 40.0),
    };
    let outer = cyl_on(&frame([0.0, 0.0, base], zdir, xdir), 50.0, 40.0);
    let inner = cyl_on(
        &frame([0.0, 0.0, base - 1.0 * zdir[2]], zdir, xdir),
        48.0,
        42.0,
    );
    let ring = go(&outer, &inner, BooleanOp::Subtract);
    go(
        &ring,
        &blk([-60.0, 0.0, -5.0], [120.0, 60.0, 50.0]),
        BooleanOp::Intersect,
    )
}

/// The half roll less the r 6 ball about (0, 50 + delta, 20): its poles `delta` off the roll's
/// outside, from 1e-6 to 1e-4 either side and on it, in four frames and six turns of the
/// ball. Each case is one valid solid of V = 3920 pi less the ball between radii 48 and 50
/// (contract, closed-form volume). Before the re-bound all 120 stopped at `ssi_pair`. The poles
/// on the face and 1e-6 either side build since the thin-lens touches (research 88); 1e-4
/// outside, and 1e-4 inside at turns up to 0.01, since the refit starts its solve beside the
/// pole from the foot of the branch's point (PF2231); 1e-4 inside at turns 0.03 and 0.1 since
/// the field trace halves a chord that crosses the ball's seam meridian beside its pole
/// (PF2235: the branch passes the pole 1e-4 off it, and one chord swept a quarter turn and
/// more of the ball's `u` there, too far for a seam cut and too far from the pole for a pole
/// cut).
fn roll_cases(cases: &[(f64, u32, f64)]) {
    let mut log = Log::default();
    let mut failed = Vec::new();
    for &(delta, frame_no, turn) in cases {
        let d = 50.0 + delta;
        let volume = 3920.0 * PI - (ball_inside(|_| 50.0, d) - ball_inside(|_| 48.0, d));
        let name = format!("delta {delta:e}, frame {frame_no}, turn {turn}");
        failed.extend(cut_is_valid_solid(
            &mut log,
            &half_roll(frame_no),
            &ball([0.0, d, 20.0], 6.0, turn),
            volume,
            &name,
        ));
    }
    assert!(failed.is_empty(), "{failed:#?}");
    log.expect(&[], true);
}

/// A sample of the roll sweep below, cheap enough for every run: builds across every delta,
/// frame and turn.
#[test]
fn a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut() {
    roll_cases(&[
        (1e-4, 0, 0.0),
        (-1e-4, 2, 0.03),
        (-1e-4, 1, 0.1),
        (-1e-6, 0, 1e-8),
        (-1e-6, 3, 0.01),
        (0.0, 0, 0.0),
        (0.0, 1, 1e-3),
        (0.0, 2, 0.03),
        (1e-6, 0, 1e-8),
        (1e-6, 1, 0.01),
        (1e-6, 3, 0.1),
        (-1e-6, 2, 0.0),
        (-1e-6, 1, 0.1),
    ]);
}

/// The whole sweep, 120 cases (minutes). Run it with `cargo nextest run -p scx-boolean
/// --run-ignored only ops_cases::every_case_of_a_ball_with_its_poles_near_a_rolls_face`.
#[test]
#[ignore = "the full 120-case sweep takes minutes; the gate runs the sample above"]
fn every_case_of_a_ball_with_its_poles_near_a_rolls_face_is_cut() {
    let mut cases = Vec::new();
    for delta in [0.0, -1e-6, 1e-6, -1e-4, 1e-4] {
        for frame_no in 0..4 {
            for turn in [0.0, 1e-8, 1e-3, 0.01, 0.03, 0.1] {
                cases.push((delta, frame_no, turn));
            }
        }
    }
    roll_cases(&cases);
}

#[test]
fn a_large_cylinder_resting_on_a_block_edge_unites_to_one_solid() {
    a_large_cylinder_resting_on_a_block_edge_unites_to_one_solid_cases(false);
}

#[test]
fn a_large_cylinder_resting_on_a_block_edge_unites_to_one_solid_whole() {
    a_large_cylinder_resting_on_a_block_edge_unites_to_one_solid_cases(true);
}

#[test]
fn a_block_edge_grazing_a_tiny_sphere_across_its_seam_gives_valid_solids() {
    a_block_edge_grazing_a_tiny_sphere_across_its_seam_gives_valid_solids_cases(false);
}

#[test]
fn a_block_edge_grazing_a_tiny_sphere_across_its_seam_gives_valid_solids_whole() {
    a_block_edge_grazing_a_tiny_sphere_across_its_seam_gives_valid_solids_cases(true);
}

#[test]
fn parallel_holes_a_hair_less_than_tangent_cut_as_touching() {
    parallel_holes_a_hair_less_than_tangent_cut_as_touching_cases(false);
}

#[test]
fn parallel_holes_a_hair_less_than_tangent_cut_as_touching_whole() {
    parallel_holes_a_hair_less_than_tangent_cut_as_touching_cases(true);
}

// ---------------------------------------------------------------------------------------
// Holes, a drum and a stadium: cylinders and blocks, closed-form volumes

/// A stadium hole through an 80 x 75 x 48 block (y from -75 to 0): two 16 radius half circles
/// about axes along y at x = 21 and 59, centred `bottom + 16` high, and the 38 x 32 flat
/// between them; the hole runs from y = 5 to -80, so it goes through both faces.
fn block_less_stadium(bottom: f64) -> Brep {
    let along_y = |x: f64, z: f64| frame([x, 5.0, z], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let round = |x: f64| cyl_on(&along_y(x, bottom + 16.0), 16.0, 85.0);
    let flat = blk([21.0, -80.0, bottom], [38.0, 85.0, 32.0]);
    let block = blk([0.0, -75.0, 0.0], [80.0, 75.0, 48.0]);
    let a = go(&block, &round(21.0), BooleanOp::Subtract);
    let b = go(&a, &round(59.0), BooleanOp::Subtract);
    go(&b, &flat, BooleanOp::Subtract)
}

fn stadium_area() -> f64 {
    38.0 * 32.0 + PI * 16.0 * 16.0
}

/// The block less the stadium whose bottom lies `h` below z = 12, less the rest of the block
/// from z = 12 up over y from -65 to 0: the stadium's part above z = 12 is its area less the
/// strip 38 h of its flat side and the two half segments of depth h of its circles, one whole
/// segment r^2 acos((r - h) / r) - (r - h) sqrt(2 r h - h^2).
fn block_less_stadium_and_cut(h: f64) -> f64 {
    let r = 16.0;
    let segment = r * r * ((r - h) / r).acos() - (r - h) * (2.0 * r * h - h * h).sqrt();
    let above = stadium_area() - 38.0 * h - segment;
    80.0 * 75.0 * 48.0 - 75.0 * stadium_area() - 65.0 * (80.0 * 36.0 - above)
}

#[test]
fn a_stadium_holed_block_is_the_block_less_the_stadium() {
    let b = block_less_stadium(12.0);
    one_solid_of(&b, 80.0 * 75.0 * 48.0 - 75.0 * stadium_area(), "stadium");
}

/// A box cut from z = 12 up, its bottom face on the stadium's flat bottom, which lies 3.756e-11
/// below it (as a sketch solve leaves it), its back face flush with the block's: the line where
/// the box's bottom meets the block's back face runs along the stadium's bottom edge and leaves
/// it where the edge and the half circles are tangent. Flush, or past every side of the block,
/// the result is the closed form.
#[test]
fn a_cut_whose_bottom_is_a_hair_above_a_stadium_holes_flat_side_removes_the_rest() {
    let h = 3.756e-11;
    let want = block_less_stadium_and_cut(h);
    let mut log = Log::default();
    for (label, tool) in [
        ("flush", blk([0.0, -65.0, 12.0], [80.0, 65.0, 36.0])),
        ("past", blk([-5.0, -65.0, 12.0], [90.0, 70.0, 40.0])),
    ] {
        if let Some(r) = log.ans(
            label,
            &block_less_stadium(12.0 - h),
            &tool,
            BooleanOp::Subtract,
        ) {
            one_solid_of(&r, want, label);
        }
    }
    // The flush case's `LooseSpan` cleared with `PT18b` (an arc grazing the flat side's edge
    // is carried along it to the held corner).
    log.expect_known(&[], &[]);
}

/// A cylinder through the stadium whose circle is tangent to the stadium's flat bottom and its
/// half circle at their common vertex, of a smaller radius, so it bends into the hole there: it
/// lies in the hole and cuts nothing.
#[test]
fn a_cylinder_in_a_stadium_hole_tangent_at_its_vertex_cuts_nothing() {
    let h = 3.756e-11;
    let want = 80.0 * 75.0 * 48.0 - 75.0 * stadium_area();
    let mut log = Log::default();
    for r in [15.0, 15.9, 15.99] {
        let tool = cyl_on(
            &frame([59.0, 0.0, 12.0 - h + r], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            r,
            65.0,
        );
        let label = format!("r {r}");
        if let Some(cut) = log.ans(
            &label,
            &block_less_stadium(12.0 - h),
            &tool,
            BooleanOp::Subtract,
        ) {
            one_solid_of(&cut, want, &label);
        }
    }
    log.expect(&[], true);
}

/// A drum (radius 105.5, 82 high) with a 3 mm floor, a void of radius 102.5 above it and a hole
/// of radius 9 through floor and lid.
fn drum_with_a_hole() -> Brep {
    let drum = cyl([0.0; 3], 105.5, 82.0);
    let void = cyl([0.0, 0.0, 3.0], 102.5, 76.0);
    let drum = go(&drum, &void, BooleanOp::Subtract);
    go(
        &drum,
        &cyl([0.0, 0.0, -1.0], 9.0, 97.0),
        BooleanOp::Subtract,
    )
}

/// Split Body keeps what lies on each side of a plane by intersecting with a box whose face lies
/// in it, here the plane of the drum's void ceiling, z = 79. Below: pi (105.5^2 79 - 102.5^2 76
/// - 9^2 3); above, the 3 mm lid: pi (105.5^2 - 9^2) 3. Each is one valid solid.
#[test]
fn a_drum_cut_on_its_void_ceiling_with_a_hole_through_both_is_two_valid_solids() {
    let drum = drum_with_a_hole();
    one_solid_of(
        &drum,
        PI * (105.5 * 105.5 * 82.0 - 102.5 * 102.5 * 76.0 - 9.0 * 9.0 * 6.0),
        "drum",
    );
    let mut log = Log::default();
    let below = blk([-200.0, -200.0, -10.0], [400.0, 400.0, 89.0]);
    let above = blk([-200.0, -200.0, 79.0], [400.0, 400.0, 20.0]);
    for (label, tool, want) in [
        (
            "below",
            below,
            PI * (105.5 * 105.5 * 79.0 - 102.5 * 102.5 * 76.0 - 9.0 * 9.0 * 3.0),
        ),
        ("above", above, PI * (105.5 * 105.5 - 9.0 * 9.0) * 3.0),
    ] {
        if let Some(r) = log.ans(label, &drum, &tool, BooleanOp::Intersect) {
            one_solid_of(&r, want, label);
        }
    }
    log.expect(&[], true);
}

/// The length of the chord of the 40 cube drilled by the O18 holes along x, y and z and the O8
/// holes along x at y = +-10, along y through (x, z).
fn drilled_cube_chord(x: f64, z: f64) -> f64 {
    if x * x + z * z < 81.0 {
        return 0.0;
    }
    let mut taken = [
        (0.0, 81.0 - z * z),
        (0.0, 81.0 - x * x),
        (-10.0, 16.0 - z * z),
        (10.0, 16.0 - z * z),
    ]
    .map(|(centre, r2): (f64, f64)| {
        let h = r2.max(0.0).sqrt();
        ((centre - h).max(-20.0), (centre + h).min(20.0))
    });
    taken.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut length, mut lo, mut hi) = (0.0, taken[0].0, taken[0].1);
    for &(a, b) in &taken[1..] {
        if a <= hi {
            hi = hi.max(b);
        } else {
            length += hi - lo;
            (lo, hi) = (a, b);
        }
    }
    40.0 - (length + hi - lo)
}

/// A 40 cube about the origin drilled by O18 holes along x, y and z and by O8 holes along x at
/// y = +-10, then cut by an O8 hole along y at x = -10 whose axis passes 1e-5 above the two O8 x
/// holes' axes: equal holes whose axes cross a hair apart meet in curves that nearly pinch.
/// Each hole is a cylinder whose seam starts 0.6131 rad round from its plane's x axis. The volume
/// the cut removes is the integral over the hole's section of [`drilled_cube_chord`], by the
/// midpoint rule on a polar grid (2000 rings of 8000 cells).
#[test]
fn a_hole_crossing_equal_holes_a_hair_off_their_axes_cuts_a_drilled_cube() {
    let seam = 0.6131_f64;
    // The hole through the plane (origin, px, py), 42 long, its seam turned `seam` from `px`.
    let hole = |origin: [f64; 3], px: [f64; 3], py: [f64; 3], r: f64| {
        let n = [
            px[1] * py[2] - px[2] * py[1],
            px[2] * py[0] - px[0] * py[2],
            px[0] * py[1] - px[1] * py[0],
        ];
        let x = [0, 1, 2].map(|i| px[i] * seam.cos() + py[i] * seam.sin());
        cyl_on(&frame(origin, n, x), r, 42.0)
    };
    let (ex, ey, ez, mx) = (
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-1.0, 0.0, 0.0],
    );
    let mut log = Log::default();
    let mut part = blk([-20.0; 3], [40.0; 3]);
    for (n, tool) in [
        hole([-21.0, 0.0, 0.0], ey, ez, 9.0),
        hole([0.0, -21.0, 0.0], mx, ez, 9.0),
        hole([0.0, 0.0, -21.0], ex, ey, 9.0),
        hole([-21.0, -10.0, 0.0], ey, ez, 4.0),
        hole([-21.0, 10.0, 0.0], ey, ez, 4.0),
    ]
    .iter()
    .enumerate()
    {
        part = log
            .ans(&format!("drill {n}"), &part, tool, BooleanOp::Subtract)
            .unwrap_or_else(|| panic!("drill {n} is the drilled cube's own setup"));
    }
    let before = volume(&part);
    let tool = hole([-10.0, -21.0, 1e-5], mx, ez, 4.0);
    // The volume the cut removes: the integral of the chords over the new hole's section.
    let (rings, cells) = (2000_u32, 8000_u32);
    let mut want = 0.0;
    for i in 0..rings {
        let rho = 4.0 * (f64::from(i) + 0.5) / f64::from(rings);
        for j in 0..cells {
            let t = core::f64::consts::TAU * (f64::from(j) + 0.5) / f64::from(cells);
            want += drilled_cube_chord(-10.0 + rho * t.cos(), 1e-5 + rho * t.sin()) * rho;
        }
    }
    want *= (4.0 / f64::from(rings)) * (core::f64::consts::TAU / f64::from(cells));
    assert!(
        want > 0.0 && want < PI * 16.0 * 40.0,
        "the integral: {want}"
    );
    if let Some(cut) = log.ans("crossfire", &part, &tool, BooleanOp::Subtract) {
        proved(&cut, "crossfire");
        assert_eq!(solids(&cut), 1);
        let removed = before - volume(&cut);
        assert!(
            (removed - want).abs() <= 0.01,
            "removed {removed}, the integral gives {want}"
        );
    }
    // The new hole's section meets the O8 holes' walls in NURBS curves: their edge feet are
    // placed as the pin places them (BO23k), and the pair of walls' own intersection, which
    // nearly meets itself, is traced by the tangent curve pass through its nodes; the rim step,
    // its sides read at the pair's coincidence (PF1035-A), answers the same pair.
    log.expect(&[], true);
}

// ---------------------------------------------------------------------------------------
// Bosses and notches on a seam, at the contact tolerance

/// The cylinder of radius `r` and height `h` on `base` along +z, its seam 0.6131 rad from +x
/// (where SolidCraft puts a cylinder's).
fn rod(base: [f64; 3], r: f64, h: f64) -> Brep {
    let (s, c) = 0.6131_f64.sin_cos();
    cyl_on(&frame(base, [0.0, 0.0, 1.0], [c, s, 0.0]), r, h)
}

fn cone_on(base: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    cone(&at(base), [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}

/// A boss of radius 0.12 and height 0.24 joined on the top face (z = 3, a rim of radius 1) of a
/// frustum of radii 2 and 1, at x = 0.88001, so that it overhangs the rim by exactly the contact
/// tolerance (1e-5): one valid solid, the frustum and the boss less nothing, in either order.
/// The boss's top circle past the uv box's cut lies on the rim's arc within the coincidence,
/// which carries the span to the point the circles touch at (`circle_on_arc`, PF2233).
#[test]
fn a_boss_overhanging_a_frustums_rim_by_exactly_the_tolerance_joins() {
    let mut log = Log::default();
    let frustum = cone_on([0.0; 3], 2.0, 1.0, 3.0);
    let boss = rod([0.88001, 0.0, 3.0], 0.12, 0.24);
    let want = PI * 3.0 * (4.0 + 2.0 + 1.0) / 3.0 + PI * 0.12 * 0.12 * 0.24;
    for (a, b, what) in [(&frustum, &boss, "boss"), (&boss, &frustum, "boss first")] {
        if let Some(u) = log.ans(what, a, b, BooleanOp::Union) {
            one_solid_of(&u, want, what);
        }
    }
    log.expect(&[], true);
}

/// The radius 2 ball cut flat at z = 1.2 (a cap edge of radius 1.6), less a notch of radius 0.19
/// from z = -0.4 up to the cap, centred on the cap's edge just off the ball's seam meridian so
/// that its side passes `d` outside the corner (1.6, 0, 1.2) where the seam meets the cap's edge.
/// The cut is one valid solid: the ball less its cap, less the notch's share of it: over each
/// radius rho about z, the notch's arc at rho times the ball's height there between the bottom
/// and the cap.
#[test]
fn a_notch_passing_within_a_tolerance_outside_a_balls_seam_corner_cuts_it() {
    let (big, cap, edge, r, bottom) = (2.0_f64, 1.2_f64, 1.6_f64, 0.19_f64, -0.4_f64);
    let h = big - cap;
    let capped = 4.0 / 3.0 * PI * big.powi(3) - PI * h * h * (3.0 * big - h) / 3.0;
    let height = |rho: f64| (big * big - rho * rho).max(0.0).sqrt().min(cap) - bottom;
    let arc = |rho: f64| {
        2.0 * rho
            * ((rho * rho + edge * edge - r * r) / (2.0 * rho * edge))
                .clamp(-1.0, 1.0)
                .acos()
    };
    let share = |step: f64| {
        tanh_sinh(|rho| height(rho) * arc(rho), edge - r, edge, step)
            + tanh_sinh(|rho| height(rho) * arc(rho), edge, edge + r, step)
    };
    let (coarse, fine) = (share(1.0 / 32.0), share(1.0 / 64.0));
    assert!((coarse - fine).abs() <= 1e-13 * fine, "{coarse} {fine}");
    let want = capped - fine;
    let mut log = Log::default();
    let capped_ball = go(
        &ball([0.0; 3], big, 0.0),
        &blk([-3.0, -3.0, cap], [6.0, 6.0, 2.0]),
        BooleanOp::Subtract,
    );
    for d in [5e-6, 1e-5, 2e-5] {
        let angle = 2.0 * ((r + d) / (2.0 * edge)).asin();
        let notch = rod(
            [edge * angle.cos(), edge * angle.sin(), bottom],
            r,
            cap - bottom,
        );
        let label = format!("d {d}");
        if let Some(res) = log.ans(&label, &capped_ball, &notch, BooleanOp::Subtract) {
            proved(&res, &label);
            assert_eq!(solids(&res), 1, "{label}");
            let v = volume(&res);
            assert!((v - want).abs() <= 1e-8 * want, "{label}: {v} vs {want}");
        }
    }
    log.expect(&[], true);
}

/// What a round notch, radius 0.06 about `c` and from z = 999.5 to the top, takes from the
/// frustum of radius 3 at z = 0 to 0.5 at z = 1000 about +z: the integral over z of the lens
/// its disc shares with the cone's circle there, by Simpson's rule.
fn notch_in_the_seam_cones_rim(c: [f64; 2]) -> f64 {
    let (r_base, r_top, height, r, depth) = (3.0, 0.5, 1000.0_f64, 0.06, 0.5);
    let d = c[0].hypot(c[1]);
    let lens_of = |big: f64| {
        let a = big * big * ((d * d + big * big - r * r) / (2.0 * d * big)).acos();
        let b = r * r * ((d * d + r * r - big * big) / (2.0 * d * r)).acos();
        let k = (-d + big + r) * (d + big - r) * (d - big + r) * (d + big + r);
        a + b - 0.5 * k.sqrt()
    };
    let radius_at = |z: f64| r_top + (r_base - r_top) * (height - z) / height;
    let n = 2000;
    let h = depth / f64::from(n);
    (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * lens_of(radius_at(height - depth + f64::from(i) * h))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// A frustum of radius 3 at z = 0 to 0.5 at z = 1000, its seam on +x, less a round notch of
/// radius 0.06 centred on the top rim, 9.2e-5 rad past the seam, from z = 999.5 to the top: the
/// frustum less [`notch_in_the_seam_cones_rim`].
/// Refused at `ssi_pair` until CO6's `seam_cut` (74 §81); it now builds, proved and on the
/// closed form.
#[test]
fn a_round_notch_overlapping_a_cones_seam_backwards_is_cut() {
    let (r_base, r_top, height, r, depth) = (3.0, 0.5, 1000.0_f64, 0.06, 0.5);
    let c: [f64; 2] = [0.496_405_514_95, 0.059_846_175_546_1];
    let frustum = PI * height / 3.0 * (r_base * r_base + r_base * r_top + r_top * r_top);
    let mut log = Log::default();
    let notch = cyl_on(&at([c[0], c[1], height - depth]), r, depth);
    if let Some(cut) = log.ans(
        "notch",
        &cone_on([0.0; 3], r_base, r_top, height),
        &notch,
        BooleanOp::Subtract,
    ) {
        one_solid_of(&cut, frustum - notch_in_the_seam_cones_rim(c), "notch");
    }
    log.expect(&[], true);
}

/// solidcore #23047 (#22813): the frustum above revolved so that its side is parametrised from
/// the top rim down and clockwise (its frame at the top, its axis along -z), less the r 0.06
/// notch whose circle reaches d = 1e-5 past the seam (centre at the angle (0.06 + d) / 0.5 on
/// the rim), and the same notch turned 1e-5 rad about +z (d = 5e-6). The notch's wall crosses
/// the seam at a slant of about 2e-4 rad; the pin's surface intersection gave its curve in two
/// pieces overlapping along the seam, one folding back along the other from a shared proto
/// vertex, and the cut came out empty. Each is one valid solid, the frustum less
/// [`notch_in_the_seam_cones_rim`].
#[test]
fn a_round_notch_a_tolerance_over_a_revolved_cones_seam_is_cut() {
    let (r_base, r_top, height, r, depth) = (3.0, 0.5, 1000.0_f64, 0.06, 0.5);
    let frustum = PI * height / 3.0 * (r_base * r_base + r_base * r_top + r_top * r_top);
    let revolved = cone(
        &frame([0.0, 0.0, height], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        [mm(r_top), mm(r_base)],
        mm(height),
        &Document::default(),
    )
    .unwrap()
    .body;
    let c = [0.496_405_514_949_725_07, 0.059_846_175_546_130_59];
    let mut log = Log::default();
    for turn in [0.0, 1e-5_f64] {
        let (s, co) = turn.sin_cos();
        let c = [c[0] * co - c[1] * s, c[0] * s + c[1] * co];
        let notch = cyl_on(&at([c[0], c[1], height - depth]), r, depth);
        let label = format!("turn {turn}");
        if let Some(cut) = log.ans(&label, &revolved, &notch, BooleanOp::Subtract) {
            one_solid_of(&cut, frustum - notch_in_the_seam_cones_rim(c), &label);
        }
    }
    log.expect(&[], true);
}

// ---------------------------------------------------------------------------------------
// Plates side by side, and an empty operand

/// A plate 42 x 42 x 5 at `x0` along x with a pocket 2 deep cut into its top: a 41 x 41 square
/// with corners rounded to 4, 0.5 in from each side. Its volume is 42^2 5 - 2 (41^2 - (4 - pi)
/// 4^2) = 5586 - 32 pi. The pocket is the two rectangles that make the rounded square and
/// four corner cylinders, cut one after the other.
fn pocketed_plate(x0: f64) -> Brep {
    let mut plate = blk([x0, 0.0, 0.0], [42.0, 42.0, 5.0]);
    let mut tools = vec![
        blk([x0 + 4.5, 0.5, 3.0], [33.0, 41.0, 2.0]),
        blk([x0 + 0.5, 4.5, 3.0], [41.0, 33.0, 2.0]),
    ];
    for (cx, cy) in [(4.5, 4.5), (37.5, 4.5), (4.5, 37.5), (37.5, 37.5)] {
        tools.push(cyl([x0 + cx, cy, 3.0], 4.0, 2.0));
    }
    for tool in &tools {
        plate = go(&plate, tool, BooleanOp::Subtract);
    }
    plate
}

/// A join of copies of a pocketed plate side by side: each pair of neighbours touches over a
/// whole 42 x 5 face, so both go, and faces on one surface merge across an edge both sides of
/// which the join keeps. The row is one box of 6 faces, 12 edges and 8 vertices, its top
/// holding the 4 openings, with 4 pockets of 9 faces, 24 edges and 16 vertices each: 42 faces,
/// 108 edges and 72 vertices; its volume is the four plates' (4 (5586 - 32 pi)), one solid.
#[test]
fn a_join_of_pocketed_plates_is_their_sum_in_one_solid() {
    let one = 5586.0 - 32.0 * PI;
    let plates: Vec<Brep> = (0..4)
        .map(|i| pocketed_plate(42.0 * f64::from(i)))
        .collect();
    one_solid_of(&plates[0], one, "one plate");
    assert_eq!(
        (
            plates[0].faces().len(),
            plates[0].edges().len(),
            plates[0].vertices().len()
        ),
        (15, 36, 24)
    );
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rest: Vec<&Brep> = plates[1..].iter().collect();
    let row = boolean_all(&plates[0], &rest, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    one_solid_of(&row, 4.0 * one, "row of four");
    assert_eq!(
        (row.faces().len(), row.edges().len(), row.vertices().len()),
        (42, 108, 72)
    );
}

/// The body with nothing in it (a body less itself): a union with it is the other operand, an
/// intersection with it or a difference from it is nothing, and a difference of it is the
/// operand whole.
#[test]
fn an_empty_operand_is_nothing_in_every_boolean() {
    let b = blk([0.0; 3], [1.0, 2.0, 3.0]);
    let empty = go(
        &blk([5.0; 3], [1.0; 3]),
        &blk([5.0; 3], [1.0; 3]),
        BooleanOp::Subtract,
    );
    assert!(is_empty(&empty));
    one_solid_of(&go(&empty, &b, BooleanOp::Union), 6.0, "empty + b");
    one_solid_of(&go(&b, &empty, BooleanOp::Union), 6.0, "b + empty");
    one_solid_of(&go(&b, &empty, BooleanOp::Subtract), 6.0, "b - empty");
    assert!(is_empty(&go(&empty, &b, BooleanOp::Subtract)));
    assert!(is_empty(&go(&empty, &b, BooleanOp::Intersect)));
    assert!(is_empty(&go(&b, &empty, BooleanOp::Intersect)));
}

// ---------------------------------------------------------------------------------------
// A ball or a clipped ball drilled at its rim

/// The area two circles of radii `a` and `b` whose centres are `d` apart have in common.
fn circles_common_area(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b).powi(2);
    }
    let ta = ((d * d + a * a - b * b) / (2.0 * d * a)).acos();
    let tb = ((d * d + b * b - a * a) / (2.0 * d * b)).acos();
    a * a * ta + b * b * tb - 0.5 * ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)).sqrt()
}

/// A ball of radius 2 cut flat at z = 1.2, drilled by a cylinder of radius 0.19 from z = -0.4 up
/// to the flat, whose wall passes `d` outside the flat rim's vertex (1.6, 0, 1.2) on the
/// sphere's seam. Each cut is one valid solid of the volume of the ball, less its cap of height
/// 0.8, less the part of the cylinder inside the ball: the integral over z of the area the
/// drill's circle has in common with the ball's section (the cylinder's whole area below z0,
/// where sqrt(4 - z0^2) = rho + 0.19 for its axis rho from the ball's, and a lens above),
/// integrated by Simpson's rule on each side of z0.
#[test]
fn a_drill_grazing_the_seam_vertex_of_a_cut_balls_rim_cuts_it() {
    let (big, r, flat, bottom): (f64, f64, f64, f64) = (2.0, 0.19, 1.2, -0.4);
    let vertex = [(big * big - flat * flat).sqrt(), 0.0];
    // The direction from the vertex to the drill's axis.
    let (ux, uy): (f64, f64) = (-0.011_280_0, 0.189_655_0);
    let n = (ux * ux + uy * uy).sqrt();
    let (ux, uy) = (ux / n, uy / n);
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let n = 20_000;
        let h = (b - a) / f64::from(n);
        let mut s = f(a) + f(b);
        for i in 1..n {
            s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    };
    let cap = PI * (big - flat).powi(2) * (3.0 * big - (big - flat)) / 3.0;
    let mut log = Log::default();
    let clipped = go(
        &ball([0.0; 3], big, 0.0),
        &blk([-3.0, -3.0, flat], [6.0, 6.0, 2.0]),
        BooleanOp::Subtract,
    );
    for d in [-1e-5, 0.0, 5e-6, 1e-5, 1.5e-5, 4e-5, 1e-4] {
        let axis = [vertex[0] + (r - d) * ux, vertex[1] + (r - d) * uy];
        let rho = axis[0].hypot(axis[1]);
        let section = |z: f64| circles_common_area(r, (big * big - z * z).sqrt(), rho);
        let z0 = (big * big - (rho + r).powi(2)).sqrt();
        let drilled = PI * r * r * (z0 - bottom) + simpson(&section, z0, flat);
        let want = 4.0 / 3.0 * PI * big.powi(3) - cap - drilled;
        let drill = cyl([axis[0], axis[1], bottom], r, flat - bottom);
        let label = format!("d {d}");
        if let Some(got) = log.ans(&label, &clipped, &drill, BooleanOp::Subtract) {
            proved(&got, &label);
            assert_eq!(solids(&got), 1, "{label}");
            let v = volume(&got);
            assert!((v - want).abs() <= 1e-7 * want, "{label}: {v} vs {want}");
            // PF7023: at 1e-5 the vertex stands at the reach to the last digit. The seam only
            // nears the drill's wall from there to its crossing, so that end decides the stretch,
            // compared exactly, and nothing is left undecided.
            assert!(
                got.edges()
                    .filter_map(scx_brep::Edge::accuracy)
                    .flat_map(|r| r.basis.debts().iter())
                    .all(|debt| debt.owes() != Some(Owed::ScxRetry)),
                "{label}: owes a retry"
            );
        }
    }
    // Its defects, each to be cleared by a row proposed in research 81's "PR1j as built".
    // d 5e-6 builds since PR1k's thin-lens touches (research 88), its volume the closed form.
    // d 1e-5 stopped at `Seeds` until stage 4 took the seam's stretch beside the crossing
    // (#24064), then at an edge read 1e-17 past the coincidence off a face (`no_exact_pcurve`)
    // until every coincidence site read the rounding of copies past it (PF1179): it builds.
    log.expect_known(&[], &[]);
}

/// A cylinder of radius 10 + d standing flush on one of radius 10, d under the coincidence reach:
/// the wider disc's rim lies a hair outside the narrower disc, within the reach of its rim along
/// its whole length, so the two rims are one edge and the union has no annulus at z = 0 (a touch,
/// 04 12-01). One valid solid, its volume the closed form within the tolerance band (the
/// reach times the body's area), in both operand orders.
#[test]
fn a_disc_a_hair_wider_than_a_coplanar_disc_joins_it_without_an_annulus() {
    for d in [1e-9, 1e-8, 7.5e-8, 1e-7, 1e-6] {
        let wide = cyl([0.0, 0.0, 0.0], 10.0 + d, 5.0);
        let narrow = cyl([0.0, 0.0, -15.0], 10.0, 15.0);
        let want = PI * (10.0 + d) * (10.0 + d) * 5.0 + PI * 100.0 * 15.0;
        for (a, b, order) in [
            (&wide, &narrow, "wide first"),
            (&narrow, &wide, "narrow first"),
        ] {
            let label = format!("d {d:e}, {order}");
            let u = run(a, b, BooleanOp::Union).unwrap_or_else(|e| panic!("{label}: {e:?}"));
            proved(&u, &label);
            assert_eq!(solids(&u), 1, "{label}");
            assert_eq!(flat_at(&u, 0.0), 0, "{label}: no annulus");
            let band = REACH * area(&u);
            assert!(
                (volume(&u) - want).abs() <= band,
                "{label}: {} against {want}",
                volume(&u)
            );
        }
    }
}

/// The lower rim of the sphere of radius 10 clipped at z = `base_z` has radius sqrt(100 - z^2). A
/// bore of radius rim + offset from z = `base_z` up to z = 0 opens to the exterior even when its
/// rim is only one tolerance inside: the volume alone cannot tell the opening from a sealed
/// cylindrical void, so one shell is asserted (a void would be a second). Beyond the rim the
/// tool includes a thin slice outside the sphere.
///
/// Under the coincidence reach (`1e-5`, the default resolution) the two rims are one edge: the
/// annulus between them is narrower than the zone, so it is a touch (04 12-01, the pin's
/// rule). There the body has no face at z = `base_z` and its volume is the closed form within
/// the tolerance band, the reach times the body's area (every face stands within the reach of
/// its exact place). At the reach and beyond, the closed form at 1e-7 as before.
#[test]
fn a_bore_starting_at_a_clipped_spheres_rim_opens_the_bottom() {
    let mut log = Log::default();
    let upper = go(
        &ball([0.0; 3], 10.0, 0.0),
        &blk([-11.0, -11.0, 7.0], [22.0, 22.0, 11.0]),
        BooleanOp::Subtract,
    );
    let cases: [(f64, &[f64], [f64; 3]); 3] = [
        (
            -6.0,
            &[
                -1e-5, -1e-4, -2e-5, -1.5e-5, -1.25e-5, -1.01e-5, -5e-6, 0.0, 1.01e-5, 1.1e-5,
                1.25e-5, 1.5e-5, 2e-5,
            ],
            [1.0, 0.0, 0.0],
        ),
        // Turning the seam turns the rational tangent hull outside the face box.
        (-6.0, &[-2e-5], [0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0]),
        // At z = -8 the true section is within a tolerance of the cutter's cap, while the old
        // rim is more than a tolerance from the cutter's wall.
        (-8.0, &[1.25e-5], [1.0, 0.0, 0.0]),
    ];
    for (base_z, offsets, reference) in cases {
        let below = blk([-11.0, -11.0, base_z - 11.0], [22.0, 22.0, 11.0]);
        let target = go(&upper, &below, BooleanOp::Subtract);
        let target_volume = volume(&target);
        let target_area = area(&target);
        let rim = (100.0 - base_z * base_z).sqrt();
        for &offset in offsets {
            let radius = rim + offset;
            let bore = cyl_on(
                &frame([0.0, 0.0, base_z], [0.0, 0.0, 1.0], reference),
                radius,
                -base_z,
            );
            let label = format!("z {base_z}, offset {offset}, seam {reference:?}");
            if let Some(cut) = log.ans(&label, &target, &bore, BooleanOp::Subtract) {
                proved(&cut, &label);
                assert_eq!(solids(&cut), 1, "{label}");
                assert_eq!(shells(&cut), 1, "{label}: the bore opens the bottom");
                let z0 = (100.0 - radius * radius).sqrt().min(-base_z);
                let h = -base_z - z0;
                let want =
                    target_volume + PI * radius * radius * base_z + PI * h * h * (z0 + h / 3.0);
                if offset < 0.0 && -offset < REACH {
                    // Sub-reach: touch, no annulus, closed form within the tolerance band.
                    assert_eq!(flat_at(&cut, base_z), 0, "{label}: no annulus");
                    assert_eq!(flat_at(&cut, 0.0), 1, "{label}: the bore's cap");
                    let band = REACH * area(&cut);
                    assert!(
                        (volume(&cut) - want).abs() <= band,
                        "{label}: {} against {want} within {band}",
                        volume(&cut)
                    );
                } else {
                    assert!(near(volume(&cut), want), "{label}: {}", volume(&cut));
                }
                // Beyond the reach the boundary tells the annulus apart (as the pin's check
                // of this test does): the bore takes its disc of the bottom (all of it, and a
                // zone of height `h` of the sphere, past the rim) and adds its wall of
                // height `z0` and its top disc.
                if offset.abs() > 1e-5 {
                    let taken = PI * radius.min(rim).powi(2) + 2.0 * PI * 10.0 * h;
                    let added = 2.0 * PI * radius * z0 + PI * radius * radius;
                    let want = target_area + added - taken;
                    assert!(near(area(&cut), want), "{label}: area {}", area(&cut));
                }
            }
        }
    }
    // Rows proposed in research 81's "PR1j as built"; the sub-reach -5e-6 `LooseSpan` is
    // cleared by PR1i's touch rule (04 12-01), and -1.25e-5's `NearWithoutBoundary` by a hit
    // past a face's uv box being no contact (PF941). PF2239 builds 1.01e-5 and 1.1e-5 at
    // their closed forms, as the pin does: the bore's seam vertex and the sphere's rim vertex
    // are two places, the section circle closes at the crossing, and the bore's bottom rim,
    // lying on the sphere, runs along its rim on the face. z = -8 is left (the pin builds it).
    log.expect_known(
        &[],
        &[(
            "z -8, offset 0.0000125, seam [1.0, 0.0, 0.0] Subtract",
            "ShorterThanResolution",
        )],
    );
}

// ---------------------------------------------------------------------------------------
// One place or two (EC1b)

/// A 20 mm block bored along `z` (radius 3 at x = y = 10), less a cylinder of the same radius
/// along `x` whose axis passes `d` from the bore's: block less both cylinders, plus the
/// Steinmetz solid's `16 r^3 / 3` they share (exact at `d = 0`, within `d` times the bore's
/// area beyond). Axes within the tolerance are one place (the pin's Miller-Goldman snap);
/// the run up to twice the tolerance is refused by name while its sections are fitted or
/// unresolved (after @N3MI's survey).
#[test]
fn a_bore_crossed_by_a_near_meeting_bore_is_the_closed_form_or_refused() {
    let r = 3.0;
    let want = 8000.0 - 2.0 * PI * r * r * 20.0 + 16.0 * r * r * r / 3.0;
    let bored = go(
        &blk([0.0; 3], [20.0; 3]),
        &cyl([10.0, 10.0, -1.0], r, 22.0),
        BooleanOp::Subtract,
    );
    let mut log = Log::default();
    for (seam, ds) in [
        (
            [0.0, 0.0, 1.0],
            &[0.0, 1e-9, 1e-7, 1e-6, 5e-6, 1e-5, 1.5e-5, 2e-5, 1e-4][..],
        ),
        // The cutter's seam turned 45 degrees: the snapped section crosses it elsewhere.
        (
            [0.0, 0.5_f64.sqrt(), 0.5_f64.sqrt()],
            &[1e-7, 1e-6, 1e-5][..],
        ),
    ] {
        for &d in ds {
            let label = format!("d {d}, seam {seam:?}");
            let xc = cyl_on(
                &frame([-1.0, 10.0 + d, 10.0], [1.0, 0.0, 0.0], seam),
                r,
                22.0,
            );
            if let Some(cut) = log.ans(&label, &bored, &xc, BooleanOp::Subtract) {
                proved(&cut, &label);
                assert_eq!(solids(&cut), 1, "{label}");
                let band = (1e-7 * want).max(d * area(&cut));
                let v = volume(&cut);
                assert!(
                    (v - want).abs() <= band,
                    "{label}: {v} against {want} within {band}"
                );
            }
        }
    }
    // With the seam turned 45 degrees, 1e-5 builds since a loop closed on a seam is cut there
    // (row PF4331); with the seam along z since the cutter's seam and the bore's, crossed a
    // resolution apart, are crossed as one (row PF4498), as the pin builds it (Subtract
    // [8, 23, 15], volume 7013.026644699).
    log.expect(&[], true);
}

/// The bore and the near-meeting bore of
/// [`a_bore_crossed_by_a_near_meeting_bore_is_the_closed_form_or_refused`] at `d = 1e-5`, the
/// cutter's seam along `z`: the section crosses the cutter's seam at `(13, 10 + d, 13)` and the
/// bore's at `(13, 10, 13)`, a resolution apart. The march crosses both there as one (row
/// PF4498; it refused `ssi_pair` before, a closing span across the period), and every
/// operation is its closed form, the pin's volume each (Subtract 7013.026644699, Union
/// 7635.061990110, Intersect 421.486677655), one solid.
#[test]
fn two_seams_a_resolution_apart_are_crossed_as_one_in_every_operation() {
    let (r, d) = (3.0, 1e-5);
    let common = 2.0 * PI * r * r * 20.0 / 2.0 - 16.0 * r * r * r / 3.0;
    let bored_v = 8000.0 - PI * r * r * 20.0;
    let bored = go(
        &blk([0.0; 3], [20.0; 3]),
        &cyl([10.0, 10.0, -1.0], r, 22.0),
        BooleanOp::Subtract,
    );
    let xc = cyl_on(
        &frame([-1.0, 10.0 + d, 10.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        r,
        22.0,
    );
    for (op, want) in [
        (BooleanOp::Subtract, bored_v - common),
        (BooleanOp::Union, bored_v + PI * r * r * 22.0 - common),
        (BooleanOp::Intersect, common),
    ] {
        let label = format!("{op:?}");
        let got = go(&bored, &xc, op);
        proved(&got, &label);
        assert_eq!(solids(&got), 1, "{label}");
        let band = (1e-7 * want).max(d * area(&got));
        let v = volume(&got);
        assert!(
            (v - want).abs() <= band,
            "{label}: {v} against {want} within {band}"
        );
    }
}

/// Two cylinders of radius 3 and height 10 side by side, overlapping by `ov`, united: under
/// the zone they touch (two solids, the closed form within the tolerance band), from it on
/// one solid less their lens (PF6232: at the zone, read a touch by the reach before).
#[test]
fn cylinders_overlapping_by_about_the_tolerance_unite_in_closed_form_or_are_refused() {
    let r = 3.0;
    let mut log = Log::default();
    for ov in [0.0, 1e-9, 1e-7, 1e-6, 5e-6, 1e-5, 1.5e-5, 2e-5, 3e-5, 1e-4] {
        let label = format!("ov {ov}");
        let a = cyl([0.0; 3], r, 10.0);
        let b = cyl([2.0 * r - ov, 0.0, 0.0], r, 10.0);
        let lens = if ov > 0.0 {
            lens_area(r, 2.0 * r - ov)
        } else {
            0.0
        };
        let want = (2.0 * PI * r * r - lens) * 10.0;
        if let Some(u) = log.ans(&label, &a, &b, BooleanOp::Union) {
            proved(&u, &label);
            let v = volume(&u);
            // A lens under the zone is a touch; at the zone a true crossing (PF6232).
            if ov < 1e-5 {
                assert_eq!(solids(&u), 2, "{label}: a touch");
                let band = REACH * area(&u);
                assert!(
                    (v - want).abs() <= band,
                    "{label}: {v} against {want} within {band}"
                );
            } else {
                assert_eq!(solids(&u), 1, "{label}");
                assert!(near(v, want), "{label}: {v} against {want}");
            }
        }
    }
    // At the tolerance itself the walls touch too: the line, the tolerance off one wall, is
    // written on it by its projection's exact form (PF46, the pin's #23685).
    log.expect(&[], true);
}

/// The pin's `two_cylinders_overlapping_a_hair_past_the_contact_tolerance_join_as_one_solid`
/// (solidcraft#18235, its `wall_strips`): two cylinders of radius 5, z -30..30, at x = 26 and
/// x = 36 - eps, overlapping past touching by eps from just past the contact tolerance (1e-5)
/// to just under twice it. The walls cross in two lines and between them each lies within eps
/// of the other along a thin strip; each union, in either order, is one valid solid of the two
/// cylinders less their lens, `60 (2 pi 25 - L(5, 10 - eps))`, to 1e-9.
#[test]
fn two_cylinders_overlapping_a_hair_past_the_contact_tolerance_join_as_one_solid() {
    for eps in [1.01e-5, 1.2e-5, 1.5e-5, 1.8e-5, 1.99e-5] {
        let want = 60.0 * (2.0 * PI * 25.0 - lens_area(5.0, 10.0 - eps));
        // the seam on +x, and where SolidCraft puts a cylinder's (`rod`)
        for seam in ["+x", "SolidCraft's"] {
            let make = |base| {
                if seam == "+x" {
                    cyl(base, 5.0, 60.0)
                } else {
                    rod(base, 5.0, 60.0)
                }
            };
            let (a, b) = (make([26.0, 0.0, -30.0]), make([36.0 - eps, 0.0, -30.0]));
            for (first, x, y) in [("x = 26 first", &a, &b), ("x = 36 - eps first", &b, &a)] {
                let label = format!("{eps}, seam {seam}, {first}");
                let u = go(x, y, BooleanOp::Union);
                proved(&u, &label);
                assert_eq!(solids(&u), 1, "{label}");
                let v = volume(&u);
                assert!(
                    (v - want).abs() <= 1e-9 * want,
                    "{label}: {v}, closed form {want}"
                );
            }
        }
    }
}

/// The pin's `two_pins_overlapping_a_hair_past_the_tolerance_join_under_a_half_torus`
/// (solidcraft#18235): two pins of radius 0.95 and height 1.9 under the flat face of a half
/// torus (radii 30 and 8) at x = 36.4, their axes 1.9 - eps apart, overlapping past touching by
/// eps, joined one after the other in either order. Each join is one valid solid of the volumes
/// added less the pins' lens, `pi^2 30 8^2 + 2 pi 0.95^2 1.9 - 1.9 L(0.95, 1.9 - eps)`, to 1e-10.
#[test]
fn two_pins_overlapping_a_hair_past_the_tolerance_join_under_a_half_torus() {
    let doc = Document::default();
    let ring = torus(&Frame::WORLD, mm(30.0), mm(8.0), &doc).unwrap().body;
    let half = go(
        &ring,
        &blk([-40.0, -40.0, -9.0], [80.0, 80.0, 9.0]),
        BooleanOp::Subtract,
    );
    for eps in [1.01e-5, 1.2e-5, 1.5e-5, 1.8e-5, 1.99e-5] {
        let want =
            PI * PI * 30.0 * 64.0 + 2.0 * PI * 0.95 * 0.95 * 1.9 - 1.9 * lens_area(0.95, 1.9 - eps);
        let pin = |side: f64| rod([36.4, side * (0.95 - eps / 2.0), -1.9], 0.95, 1.9);
        for (first, second) in [(-1.0, 1.0), (1.0, -1.0)] {
            let label = format!("{eps}, the pin at y {first} first");
            let one = go(&half, &pin(first), BooleanOp::Union);
            let two = go(&one, &pin(second), BooleanOp::Union);
            proved(&two, &label);
            assert_eq!(solids(&two), 1, "{label}");
            let v = volume(&two);
            assert!(
                (v - want).abs() <= 1e-10 * want,
                "{label}: {v}, closed form {want}"
            );
        }
    }
}

/// Two 4 mm blocks stacked or side by side, overlapping by `ov` around the tolerance, united:
/// one block of `128 - 16 ov` at every overlap (the cleanest reproducer: planes only).
/// The overlap is a face pair one place apart within the tolerance and two beyond; either
/// way the union is one solid of the closed form.
#[test]
fn blocks_overlapping_by_about_the_tolerance_unite_to_one_block() {
    for ov in [0.0, 5e-6, 1e-5, 1.5e-5, 2e-5, 3e-5] {
        for (how, lo) in [
            ("stacked", [0.0, 0.0, 4.0 - ov]),
            ("side by side", [4.0 - ov, 0.0, 0.0]),
        ] {
            let label = format!("{how}, ov {ov}");
            let u = go(
                &blk([0.0; 3], [4.0; 3]),
                &blk(lo, [4.0; 3]),
                BooleanOp::Union,
            );
            one_solid_of(&u, 128.0 - 16.0 * ov, &label);
        }
    }
}

/// A plane tangent to two cylinders along one line (PF1672): a 20 x 10 x 10 block less an
/// r 2 hole touching its top face along a line (the block meets itself there, an edge of
/// four fins), united with an r 2 cylinder standing on that line, its axis set off along
/// the plane by `dx` (0, the 2.6e-8 of #9216's sketch, 1e-6; within the contact
/// tolerance), in both orders. The cylinder's slit joins the block's edge: one edge of six
/// fins in the Boolean's certified radial order, two solids touching along it, of volume
/// `2000 - 40 pi + 48 pi`. The pin builds each at 2025.13274122871[83|85]; main refused
/// `NonManifold` (the slit of research 75 took four fins only).
///
/// Since PF2786 the block less the hole is no edge of four fins: the wall between the hole and
/// the outside is thinner than the resolution along the line, so it opens a mouth there, two
/// lines where the top and the hole part by the zone (the block's removal record bounds the
/// volume it left). The cylinder standing on the line then touches neither of the mouth's
/// edges: two solids apart, no edge of more than two fins, the volume within that bound.
#[test]
fn a_cylinder_on_a_line_where_a_block_meets_itself_unites_along_it() {
    let want = 2000.0 + 8.0 * PI;
    for dx in [0.0, 2.6e-8, 1e-6] {
        let block = blk([-10.0, -5.0, -10.0], [20.0, 10.0, 10.0]);
        let hole = cyl_on(
            &frame([0.0, -6.0, -2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            2.0,
            12.0,
        );
        let a = go(&block, &hole, BooleanOp::Subtract);
        one_solid_of(&a, 2000.0 - 40.0 * PI, "block less hole");
        let opened: f64 = a.removed().iter().map(|r| r.bound).sum();
        assert!(opened > 0.0, "dx {dx}: the mouth's record");
        let above = cyl_on(
            &frame([dx, -6.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            2.0,
            12.0,
        );
        for (order, u) in [
            go(&a, &above, BooleanOp::Union),
            go(&above, &a, BooleanOp::Union),
        ]
        .into_iter()
        .enumerate()
        {
            let what = format!("dx {dx} order {order}");
            proved(&u, &what);
            assert_eq!(solids(&u), 2, "{what}");
            let radial: Vec<usize> = u
                .edges()
                .map(|e| e.fins().len())
                .filter(|&n| n > 2)
                .collect();
            assert_eq!(radial, [0; 0], "{what}");
            let v = volume(&u);
            assert!(
                (v - want).abs() <= 1e-10 * want + opened,
                "{what}: {v}, closed form {want}"
            );
        }
    }
}

// ---------------------------------------------------------------------------------------
// The pin's #18494 (solidcraft#18475): a hole across an equal hole whose axis misses by a hair

/// Two equal holes of radius 0.9 crossing at right angles in a 25 x 20.9 x 4.5 block, one
/// along z, the other along y with its axis `d` off the first's along x (the pin's
/// `a_hole_whose_axis_misses_an_equal_crossing_holes_by_a_hair_cuts`, #18494). The y hole's
/// seam lies on its +x side. At d = 0 the walls cross in two ellipses; for nonzero d they
/// cross in one loop, and for negative d the y hole's seam crosses that loop twice,
/// 2 sqrt(2 r |d| - d^2) apart, cutting it into two arcs with the same ends (the pin took them
/// for one edge at d = -1e-5 and -2e-5 and refused). Each cut is one valid solid: the block
/// less both holes plus what they share, 16/3 r^3, which the miss changes by under 3e-5.
/// Each passes the Full check.
#[test]
fn a_hole_whose_axis_misses_an_equal_crossing_hole_by_a_hair_cuts() {
    let r = 0.9;
    let want = 25.0 * 20.9 * 4.5 - PI * r * r * (4.5 + 20.9) + 16.0 / 3.0 * r * r * r;
    let block = blk([0.0, -10.45, 0.0], [25.0, 20.9, 4.5]);
    let first = go(&block, &cyl([12.5, 0.0, -1.0], r, 6.5), BooleanOp::Subtract);
    for d in [0.0, -1e-7, -1e-6, -5e-6, -1e-5, -2e-5, 1e-5, -1e-4, 1e-3] {
        let along_y = cyl_on(
            &frame([12.5 + d, -11.45, 2.25], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            r,
            22.9,
        );
        let what = format!("d {d}");
        let cut =
            run(&first, &along_y, BooleanOp::Subtract).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        proved(&cut, &what);
        // Full-clean too: at d = -1e-5 the seam's dip is within the reach, read as one touch,
        // and the section crossing it at the dip's two ends was left whole across the seam
        // (`LoopsCross`) until it was cut at those ends (PF2250); the pin's body there is
        // 8 faces, 21 edges, 14 vertices.
        let findings = full_findings(&cut);
        assert!(findings.is_empty(), "{what}: {findings:?}");
        if d == -1e-5 {
            let fev = [
                cut.faces().count(),
                cut.edges().count(),
                cut.vertices().count(),
            ];
            assert_eq!(fev, [8, 21, 14], "{what}");
        }
        assert_eq!(solids(&cut), 1, "{what}: solids");
        let v = volume(&cut);
        assert!(
            (v - want).abs() <= 3e-5,
            "{what}: volume {v}, closed form {want}"
        );
    }
}

/// The findings of the body's Full check.
fn full_findings(body: &Brep) -> Vec<scx_check::Finding> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full)
        .unwrap()
        .list
}
