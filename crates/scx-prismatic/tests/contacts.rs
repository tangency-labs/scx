// Written for solidcorex. Apache-2.0.
//! Cuts whose result touches itself along a line (PF1253): the material on both sides of the
//! line meets there, so the body has one edge of four fins (BO31, brep slice 20) and is a
//! solid under `Contacts::Radial`. The pin builds each (its two coincident edges on the line,
//! the contact unrecorded). Truths: the closed-form volume, the four-fin edge on the touch
//! line, and the contract's verdict. A hole tangent to a side from inside is a wall pinched
//! between two voids, and is opened instead (PF2786).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::NoItems;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{
    CutCause, Depth, Extent, ExtrudeCut, FeatureError, Featured, Hole, Pocket, Shape, extrude_cut,
    hole, pocket,
};
use scx_testkit::bodies::made::block;

type Out = Result<Featured<NoItems>, FeatureError<CutCause>>;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The block 40 x 30 x 20 with its low corner at the origin: top face at z = 20.
fn slab() -> Brep {
    block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 20.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;

/// The datum frame on the slab's top face at (x, y), the axis pointing down into it.
fn down(x: f64, y: f64) -> Frame {
    frame([x, y, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
}

fn run(f: impl Fn(&mut Cx<'_>) -> Out) -> Out {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The 20 x 16 rectangle about the profile's origin less an r 3 disc touching its right
/// side from inside at (10, 0): a region pinched there.
fn pinched() -> Region {
    let p = Point2::new;
    let c = [
        p(-10.0, -8.0),
        p(10.0, -8.0),
        p(10.0, 0.0),
        p(10.0, 8.0),
        p(-10.0, 8.0),
    ];
    let outer = (0..5)
        .map(|i| Segment::line(c[i], c[(i + 1) % 5]))
        .collect();
    let disc = vec![Segment::circle(p(7.0, 0.0), 3.0, Sense::Forward)];
    let r = Region::with_pinches(outer, vec![disc], doc().resolution()).unwrap();
    assert_eq!(r.pinches(), [p(10.0, 0.0)]);
    r
}

/// The pinched profile's area.
const PINCHED: f64 = 20.0 * 16.0 - PI * 9.0;

/// `out` built, of volume `want`, with one edge of four fins, a straight line along the
/// slab's z from `z0` to `z1` at `(x, y)`.
fn touches_along(out: Out, want: f64, [x, y]: [f64; 2], [z0, z1]: [f64; 2], what: &str) {
    let out = out.unwrap_or_else(|e| panic!("{what}: {e}"));
    let body = out.body.body();
    let v = volume(body);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}: volume {v}, want {want}"
    );
    let fours: Vec<_> = body.edges().filter(|e| e.fins().len() > 2).collect();
    assert_eq!(fours.len(), 1, "{what}: one edge of contact");
    assert_eq!(fours[0].fins().len(), 4, "{what}");
    let mut ends = fours[0].ends().map(|v| body.vertex(v).unwrap().point());
    ends.sort_by(|a, b| a.z.total_cmp(&b.z));
    assert_eq!(
        ends,
        [Point3::new(x, y, z0), Point3::new(x, y, z1)],
        "{what}"
    );
}

#[test]
fn a_pocket_of_a_pinched_profile_leaves_its_island_touching_the_wall() {
    let r = pinched();
    let p = Pocket {
        profile: &r,
        plane: down(20.0, 15.0),
        depth: 4.0,
    };
    let out = run(|cx| pocket(&slab(), &p, cx));
    touches_along(
        out,
        SLAB - PINCHED * 4.0,
        [30.0, 15.0],
        [16.0, 20.0],
        "pocket",
    );
}

#[test]
fn a_cut_through_of_a_pinched_profile_leaves_its_pillar_touching_the_wall() {
    let r = pinched();
    let c = ExtrudeCut {
        profile: &r,
        plane: down(20.0, 15.0),
        extent: Extent::Through,
    };
    let out = run(|cx| extrude_cut(&slab(), &c, cx));
    touches_along(
        out,
        SLAB - PINCHED * 20.0,
        [30.0, 15.0],
        [0.0, 20.0],
        "through",
    );
}

#[test]
fn a_hole_tangent_to_a_side_from_inside_opens_the_side_along_a_line() {
    // The pin's `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`, as a
    // feature: an r 5 hole whose circle touches the side x = 40. The wall between the hole
    // and the outside is thinner than the resolution along the line, so it is opened there
    // (PF2786, Brett's sub-resolution ruling 12-10 (a), (b)): a manifold solid, no edge of
    // more than two fins, the mouth recorded with a bound covering the volume change. (Before
    // PF2786 the line was one edge of four fins, `BO31b`.)
    let h = Hole {
        at: down(35.0, 15.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Through,
    };
    let out = run(|cx| hole(&slab(), &h, cx)).unwrap_or_else(|e| panic!("hole: {e}"));
    let body = out.body.body();
    assert!(
        body.edges().all(|e| e.fins().len() == 2),
        "hole: a manifold"
    );
    let [r] = body.removed() else {
        panic!("hole: removed {:?}", body.removed());
    };
    assert_eq!(r.how, scx_brep::op::Removal::Opened, "hole");
    let want = SLAB - PI * 25.0 * 20.0;
    let v = volume(body);
    assert!(
        (v - want).abs() <= r.bound + 1e-9 * want,
        "hole: volume {v}, want {want} within {}",
        r.bound
    );
}
