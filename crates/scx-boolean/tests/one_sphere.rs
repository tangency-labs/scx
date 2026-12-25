// Written for solidcorex. Apache-2.0.
//! Two sphere faces of one centre and radius held in frames whose poles stand apart are one
//! surface, whichever region they share: a whole overlap, a thin zone, their rims alone, or
//! nothing (`one_sphere::one_sphere`, row PF7867). The trims alone are cut against each other.
//! Every volume is a closed form; the pin loses the unions (`bug:leant-ball-parts-united-lose-the-ball`).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder, sphere};

const R: f64 = 5.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a` and `b` under `which`, contract-clean, of the volume `want`.
fn meets(what: &str, a: &Brep, b: &Brep, which: BooleanOp, want: f64) -> Brep {
    let body = with_cx(|cx| {
        let body = boolean(a, b, which, cx)
            .unwrap_or_else(|e| panic!("{what}, {which:?}: {e}"))
            .body;
        scx_check::contract(&body, cx, scx_check::Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}, {which:?}: contract {e:?}"));
        body
    });
    let got = volume(&body);
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}, {which:?}: volume {got}, want {want}"
    );
    body
}

fn made(a: &Brep, b: &Brep, which: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, which, cx)).unwrap().body
}

fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The ball of radius 5 about `(0, 0, z)`, its poles leant `lean` from `z` towards `-y`.
fn ball(z: f64, lean: f64) -> Brep {
    let (s, c) = sin_cos(lean.to_radians());
    let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, -s, c), Vec3::X).unwrap();
    sphere(&f, Length::from_mm(R), &Document::default())
        .unwrap()
        .body
}

fn rod(r: f64, z0: f64, z1: f64) -> Brep {
    cylinder(
        &at(z0),
        Length::from_mm(r),
        Length::from_mm(z1 - z0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn slab(z0: f64, z1: f64) -> Brep {
    let f = Frame::new(Point3::new(-9.0, -9.0, z0), Vec3::Z, Vec3::X).unwrap();
    let size = [18.0, 18.0, z1 - z0].map(Length::from_mm);
    block(&f, size, &Document::default()).unwrap().body
}

fn domes(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The sphere faces of `b` split by the plane through `p` with the normal `n`.
fn split(b: &Brep, p: Point3, n: Vec3) -> Brep {
    let plane = Surface::Plane(Plane::new(
        Frame::new(p, n, Vec3::new(0.3, 1.0, 0.1)).unwrap(),
    ));
    with_cx(|cx| split_faces(b, &domes(b), &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// The volume of the ball's cap `h` high.
fn cap(h: f64) -> f64 {
    PI * h * h * (3.0 * R - h) / 3.0
}

/// The capsule (rod 5, 10 high, its dome's ball leant) less its cavity open at the dome: rod 4
/// from 1 up into the same ball held upright, whose seam crosses the upright split.
fn cavity_case(what: &str, across: bool, upright: bool) {
    for lean in [0.0, 20.0, 45.0, 70.0] {
        cavity_leant(&format!("{what}, lean {lean}"), lean, across, upright);
    }
}

fn cavity_leant(what: &str, lean: f64, across: bool, upright: bool) {
    let mut outer = made(&rod(R, 0.0, 10.0), &ball(10.0, lean), BooleanOp::Union);
    if across {
        outer = split(&outer, Point3::new(0.0, 0.0, 12.0), Vec3::Z);
    }
    if upright {
        outer = split(&outer, Point3::new(0.7, 0.0, 0.0), Vec3::X);
    }
    let top = made(
        &rod(4.0, 10.0, 20.0),
        &ball(10.0, 0.0),
        BooleanOp::Intersect,
    );
    let cavity = made(&rod(4.0, 1.0, 10.0), &top, BooleanOp::Union);
    meets(what, &outer, &cavity, BooleanOp::Subtract, 124.0 * PI);
}

#[test]
fn a_cavity_opens_a_whole_dome() {
    cavity_case("whole", false, false);
}

#[test]
fn a_cavity_opens_a_dome_split_across() {
    cavity_case("across", true, false);
}

#[test]
fn a_cavity_opens_a_dome_split_upright() {
    cavity_case("upright", false, true);
}

#[test]
fn a_cavity_opens_a_dome_split_both_ways() {
    cavity_case("both", true, true);
}

/// The ball below `z = 3` and the same ball above it, its poles leant: one region apart from
/// the other, sharing the rim alone.
#[test]
fn two_parts_of_one_ball_that_share_their_rim_unite_into_it() {
    let below = made(&ball(0.0, 0.0), &slab(3.0, 9.0), BooleanOp::Subtract);
    for lean in [20.0, 70.0, 90.0] {
        let above = made(&ball(0.0, lean), &slab(3.0, 9.0), BooleanOp::Intersect);
        let what = format!("lean {lean}");
        meets(&what, &below, &above, BooleanOp::Union, cap(2.0 * R));
        meets(&what, &above, &below, BooleanOp::Union, cap(2.0 * R));
    }
}

/// Two parts of one ball that share a zone `w` high, however thin.
#[test]
fn two_parts_of_one_ball_that_share_a_thin_zone_unite_into_it() {
    for w in [1.0, 0.1, 1e-2, 1e-3] {
        let below = made(&ball(0.0, 0.0), &slab(3.0, 9.0), BooleanOp::Subtract);
        for lean in [20.0, 70.0] {
            let above = made(&ball(0.0, lean), &slab(3.0 - w, 9.0), BooleanOp::Intersect);
            let what = format!("zone {w}, lean {lean}");
            meets(&what, &below, &above, BooleanOp::Union, cap(2.0 * R));
            let zone = cap(2.0 + w) - cap(2.0);
            meets(&what, &below, &above, BooleanOp::Intersect, zone);
        }
    }
}

/// The kernel's coincidence, in mm.
fn coincidence() -> f64 {
    Resolution::DEFAULT.zone().mm()
}

/// The ball about the origin, its poles along `z`.
fn turned(z: Vec3) -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::Y).unwrap();
    sphere(&f, Length::from_mm(R), &Document::default())
        .unwrap()
        .body
}

fn slab_at(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let [x, y, z] = corner;
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// The lower half of the ball, and the part of it over `-1 < x < 1`, `y < 0`, `z > -w`: a belt
/// `w` wide and 2 long shared, both balls' seams and poles away from it. The union's volume.
fn even_belt(w: f64) -> ([Brep; 2], f64) {
    let lower = made(&turned(Vec3::X), &slab(0.0, 9.0), BooleanOp::Subtract);
    let over = made(
        &turned(Vec3::new(0.96, 0.0, 0.28)),
        &slab_at([-1.0, -9.0, -w], [2.0, 9.0, 18.0]),
        BooleanOp::Intersect,
    );
    // half the ball, and a quarter of its slice: the section at `x` is `pi (25 - x^2)`
    let want = cap(R) + 0.25 * PI * (50.0 - 2.0 / 3.0);
    ([lower, over], want)
}

/// Two parts of the ball that share a belt over `-1 < x < 1` about `(0, -5, 0)`, `w` wide at
/// its two ends and in its middle and up to 0.0008 between them, each long side one smooth
/// edge even about `x = 0`: the cap under the plane `z = -k (y + 5)`, and what the slab
/// `-1 < x < 1` keeps above the cylinder of radius `rho` along `y` whose top is at `z = -w`.
/// `k` puts the plane through the cylinder's points at `x = 0` and `x = +-1` for `w = 0`. The
/// two volumes' sum: the union's and what they share.
fn uneven_belt(rho: f64, w: f64) -> ([Brep; 2], f64) {
    let z1 = (rho * rho - 1.0).sqrt() - rho;
    let k = -z1 / (5.0 - (24.0 - z1 * z1).sqrt());
    let n = 1.0 / (1.0 + k * k).sqrt();
    // The plane's normal towards the cap, and the way up in it: the rim's one vertex is then off
    // to a side, beyond the belt, whose long side is one stretch.
    let f = Frame::new(
        Point3::new(9.0, -R + 9.0 * n, -9.0 * k * n),
        Vec3::new(0.0, -k * n, -n),
        Vec3::new(0.0, -n, k * n),
    )
    .unwrap();
    let under = block(&f, [18.0; 3].map(Length::from_mm), &Document::default())
        .unwrap()
        .body;
    let below = made(&turned(Vec3::X), &under, BooleanOp::Intersect);
    let along = Frame::new(Point3::new(0.0, -9.0, -rho - w), Vec3::Y, -Vec3::Z).unwrap();
    let rod = cylinder(
        &along,
        Length::from_mm(rho),
        Length::from_mm(18.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let tool = made(
        &slab_at([-1.0, -8.0, -1.0], [2.0, 8.0, 10.0]),
        &rod,
        BooleanOp::Subtract,
    );
    let above = made(
        &turned(Vec3::new(0.96, 0.0, 0.28)),
        &tool,
        BooleanOp::Intersect,
    );
    let want = cap(R - R * k * n) + volume(&above);
    ([below, above], want)
}

/// Both orders of the union and of the intersection.
fn both_ways(what: &str, [a, b]: [&Brep; 2], union: f64, shared: f64) {
    for (order, a, b) in [("a, b", a, b), ("b, a", b, a)] {
        let what = format!("{what}, {order}");
        meets(&what, a, b, BooleanOp::Union, union);
        meets(&what, a, b, BooleanOp::Intersect, shared);
    }
}

/// A shared belt little wider than the coincidence is a region: no point twice the coincidence
/// from its long sides is in it, nor any farther than that from the middle of its short ends.
#[test]
fn a_belt_of_a_ball_just_wider_than_the_coincidence_is_shared() {
    for w in [1.1, 1.5, 2.5].map(|w| w * coincidence()) {
        let ([lower, over], union) = even_belt(w);
        // the section at `x` is `w` by `sqrt(25 - x^2)`, `w^3` left out
        let shared = w * (24.0_f64.sqrt() + 25.0 * asin(0.2));
        both_ways(&format!("belt {w}"), [&lower, &over], union, shared);
    }
}

/// A shared belt as narrow as that where its long sides begin, end and have their middles, and
/// far wider between: whole, and with one side split at its middle.
#[test]
fn a_belt_of_a_ball_narrow_only_at_its_middle_and_ends_is_shared() {
    let ([below, above], sum) = uneven_belt(2.0, 1.1 * coincidence());
    // Simpson's rule on the depth between the plane and the ball over the belt, 400 by 200
    let shared = 9.633_44e-8;
    both_ways("whole", [&below, &above], sum - shared, shared);
    let halves = split(&below, Point3::new(0.0, 0.0, 0.0), Vec3::X);
    both_ways("split", [&halves, &above], sum - shared, shared);
}
