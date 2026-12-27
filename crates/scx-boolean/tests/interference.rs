// Written for solidcorex. Apache-2.0.
//! [`interference`] (`BO19`) judged against closed forms: the gap bracket of spheres and
//! boxes apart holds the distance between them, the depth bracket of spheres and boxes
//! overlapping holds the penetration (the shortest translation that parts them), and
//! touching bodies name their contacts: a box on a box and a frustum in a countersink by
//! their flush patch (its area against the closed form), a sphere on a box by the nearest
//! points. Operands with no solid region or of another document are refused. The pin has
//! no such entry; its #24064 (a screw seated off its hole) is judged here by closed forms.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_bodyq::Chart;
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, Contact, Interference,
    InterferenceRefusal, InterferenceUnsupported, boolean, interference,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, Operand};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bracket, Surface};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, cone, countersink, cylinder, extrude, sphere, torus, wire,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(&at(c[0], c[1], c[2]), mm(r), &Document::default())
        .unwrap()
        .body
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(&at(lo[0], lo[1], lo[2]), size, &Document::default())
        .unwrap()
        .body
}

fn run_in(a: &Brep, b: &Brep, doc: Document) -> Result<Interference, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    interference(a, b, &mut cx)
}

fn run(a: &Brep, b: &Brep) -> Interference {
    run_in(a, b, Document::default()).unwrap()
}

/// The bracket holds `want`, to the floating point.
fn holds(b: Bracket, want: f64) {
    let slack = 1e-9 * (1.0 + want.abs());
    assert!(
        b.lower() <= want + slack && want - slack <= b.upper(),
        "[{}, {}] does not hold {want}",
        b.lower(),
        b.upper()
    );
}

fn gap(i: &Interference) -> Bracket {
    match i {
        Interference::Apart { gap } => *gap,
        other => panic!("not apart: {other:?}"),
    }
}

fn depth(i: &Interference) -> Bracket {
    match i {
        Interference::Overlap { depth } => *depth,
        other => panic!("not overlapping: {other:?}"),
    }
}

fn contacts(i: Interference) -> Vec<Contact> {
    match i {
        Interference::Touch { at } => at,
        other => panic!("not touching: {other:?}"),
    }
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Two spheres apart: the gap is the distance between centres less the radii, along an
/// axis and slantwise, either way round.
#[test]
fn spheres_apart_bracket_their_distance() {
    let a = ball([0.0; 3], 1.0);
    for c in [[4.0, 0.0, 0.0], [2.0, 2.5, -1.5], [0.0, 0.0, 3.01]] {
        let b = ball(c, 2.0);
        let want = dist([0.0; 3], c) - 3.0;
        holds(gap(&run(&a, &b)), want);
        holds(gap(&run(&b, &a)), want);
    }
}

/// Two spheres overlapping: the penetration is the radii less the distance between
/// centres, and one inside the other must travel the radii plus the distance's shortfall
/// (`r1 + r2 - d` both ways). Along an axis with equal radii the bracket is the point to
/// within a few coincidences.
#[test]
fn spheres_overlapping_bracket_their_penetration() {
    let a = ball([0.0; 3], 1.0);
    let b = ball([1.5, 0.0, 0.0], 1.0);
    let d = depth(&run(&a, &b));
    holds(d, 0.5);
    assert!(d.width() < 1e-4, "{d:?}");
    for (c, r) in [
        ([1.0, 1.0, 0.5], 2.0),
        ([0.0, 0.0, 2.5], 2.0),
        ([0.3, 0.0, 0.0], 3.0),
    ] {
        let b = ball(c, r);
        let want = 1.0 + r - dist([0.0; 3], c);
        let d = depth(&run(&a, &b));
        holds(d, want);
        assert!(d.lower() > 0.0, "{d:?}");
        holds(depth(&run(&b, &a)), want);
    }
}

/// Boxes apart face to face and edge to edge: the gap is the distance between them.
#[test]
fn boxes_apart_bracket_their_distance() {
    let a = cuboid([0.0; 3], [1.0; 3]);
    let face = cuboid([2.5, 0.2, 0.2], [3.0, 0.8, 0.8]);
    holds(gap(&run(&a, &face)), 1.5);
    let edge = cuboid([2.0, 2.0, 0.0], [3.0, 3.0, 1.0]);
    holds(gap(&run(&a, &edge)), 2.0_f64.sqrt());
    let corner = cuboid([2.0, 3.0, 4.0], [3.0, 4.0, 5.0]);
    holds(gap(&run(&corner, &a)), (1.0 + 4.0 + 9.0_f64).sqrt());
}

/// Boxes square to the axes overlapping: the penetration is the least push along an axis,
/// and the bracket is that point to within a few coincidences.
#[test]
fn boxes_overlapping_bracket_their_penetration() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    for (lo, hi, want) in [
        ([1.5, 0.5, -1.0], [3.5, 1.5, 3.0], 0.5),
        ([0.5, 0.5, 0.5], [1.5, 1.5, 1.5], 1.5),
        ([-1.0, -1.0, 1.25], [3.0, 3.0, 4.0], 0.75),
    ] {
        let b = cuboid(lo, hi);
        let d = depth(&run(&a, &b));
        holds(d, want);
        assert!(d.width() < 1e-4, "{d:?}");
        holds(depth(&run(&b, &a)), want);
    }
}

/// A box resting on a box: one flush patch, the top of the lower on the bottom of the
/// upper, of the overlap's area.
#[test]
fn a_box_on_a_box_touches_over_their_overlap() {
    let a = cuboid([0.0; 3], [2.0, 2.0, 1.0]);
    let b = cuboid([0.5, 0.5, 1.0], [1.5, 3.0, 2.0]);
    for (x, y) in [(&a, &b), (&b, &a)] {
        let at = contacts(run(x, y));
        assert_eq!(at.len(), 1, "{at:?}");
        let Contact::Flush(f) = &at[0] else {
            panic!("not flush: {at:?}");
        };
        assert!((f.area - 1.5).abs() < 1e-9, "{f:?}");
        assert!(matches!(f.chart, Chart::Plane { .. }), "{f:?}");
    }
}

/// A sphere resting on a box touches at a point: the nearest points, at the box's top.
#[test]
fn a_sphere_on_a_box_touches_at_a_point() {
    let a = cuboid([0.0; 3], [2.0, 2.0, 1.0]);
    let b = ball([1.0, 0.7, 2.0], 1.0);
    let at = contacts(run(&a, &b));
    assert_eq!(at.len(), 1, "{at:?}");
    let Contact::Near(w) = at[0] else {
        panic!("not a point contact: {at:?}");
    };
    for p in [w.a.point, w.b.point] {
        assert!(dist([p.x, p.y, p.z], [1.0, 0.7, 1.0]) < 1e-5, "{w:?}");
    }
    assert!(matches!(w.a.entity, Entity::Face(_)), "{w:?}");
}

/// A frustum in a countersink of its radii touches over its wall, `pi (r0 + r1)` times the
/// slant; raised by `h` it stands off by `h` times the cone's sine across the walls, and
/// lowered by `h` it overlaps by `h`.
#[test]
fn a_frustum_in_a_countersink_touches_over_its_wall() {
    let doc = Document::default();
    let sink = countersink(&Frame::WORLD, [mm(1.0), mm(2.0)], mm(2.0), mm(4.0), &doc).unwrap();
    let frustum = |z: f64| cone(&at(0.0, 0.0, z), [mm(1.0), mm(2.0)], mm(2.0), &doc).unwrap();
    let seated = frustum(0.0);
    let at = contacts(run(&sink.body, &seated.body));
    assert_eq!(at.len(), 1, "{at:?}");
    let Contact::Flush(f) = &at[0] else {
        panic!("not flush: {at:?}");
    };
    assert_eq!(f.a, sink.faces.seat);
    assert!(matches!(f.chart, Chart::Cone { .. }), "{f:?}");
    assert!((f.area - 3.0 * PI * 5.0_f64.sqrt()).abs() < 1e-6, "{f:?}");
    // the walls lie 0.5 / 2 apart radially at a slope of 1 in 2: sine 1 / sqrt 5
    holds(
        gap(&run(&sink.body, &frustum(0.5).body)),
        0.25 * 2.0 / 5.0_f64.sqrt(),
    );
    // lifting it 0.5 seats it again; no shorter push parts two nested cones
    holds(depth(&run(&sink.body, &frustum(-0.5).body)), 0.5);
}

/// A wire has no interior: refused, naming the operand. So is a body of another
/// document.
#[test]
fn operands_with_no_solid_or_of_another_document_are_refused() {
    let doc = Document::default();
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let w = wire(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), &doc).unwrap();
    let a = cuboid([0.0; 3], [1.0; 3]);
    for (x, y, operand) in [(&w, &a, 0), (&a, &w, 1)] {
        let err = run_in(x, y, doc).unwrap_err();
        assert_eq!(
            err,
            BooleanError::Refused(BooleanRefusal::Interference(InterferenceRefusal::NotSolid(
                Operand::from_raw(operand)
            )))
        );
        assert_eq!(err.name(), "interference_refused");
    }
    let other = Document::with_resolution(Resolution::new(mm(1e-4)).unwrap());
    let err = run_in(&a, &a, other).unwrap_err();
    assert!(
        matches!(
            err,
            BooleanError::Refused(BooleanRefusal::OtherDocument { .. })
        ),
        "{err:?}"
    );
}

/// The bodies of a screw of shank radius [`SHANK`] seated `d` off its hole in a plate 3 thick
/// (the pin's #24064): the plate, the plain shank through it, and the shank under a head flush
/// on the plate.
fn seated(d: f64) -> (Brep, [Brep; 2]) {
    let rod = |z: f64, r: f64, h: f64, off: f64| {
        let b = cylinder(&at(0.0, -off, z), mm(r), mm(h), &Document::default());
        b.unwrap().body
    };
    let box_ = cuboid([-10.0, -10.0, -3.0], [10.0, 10.0, 0.0]);
    let plate = built(&box_, &rod(-4.0, SHANK, 5.0, 0.0), BooleanOp::Subtract);
    let shank = rod(-5.0, SHANK, 6.0, d);
    let screw = built(&rod(0.0, HEAD, 2.0, 0.0), &shank, BooleanOp::Union);
    (plate, [shank, screw])
}

const SHANK: f64 = 1.5;
const HEAD: f64 = 2.75;

/// The Boolean's result, its whole contract proved.
fn built(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx).unwrap().body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused).unwrap();
    body
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// A screw seated flush on a plate overlaps it where its shank stands off its hole, and only
/// touches it where the shank fills the hole (the pin's #24064). The common part is the
/// shank's crescent outside the hole, through the plate: the closed form of two equal circles
/// `d` apart. At 3.92e-4 the walls cross at 2.6e-4 rad, so the shank's seam and the hole's lie
/// within coincidence of the other wall beside the crossing; at 6e-3 and 8.5e-3 (#18475's
/// nearly aligned holes) they do not.
#[test]
fn a_screw_seated_flush_on_a_plate_interferes_where_it_overlaps() {
    let (plate, [shank, screw]) = seated(0.0);
    for tool in [&shank, &screw] {
        match run(&plate, tool) {
            Interference::Touch { at } => assert!(!at.is_empty()),
            other => panic!("flush: {other:?}"),
        }
    }
    for d in [3.92e-4, 1e-3, 4e-3, 5e-3, 6e-3, 8.5e-3] {
        let (plate, tools) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        // the two circles' lens, and the crescent of one outside the other
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = 3.0 * (PI * r * r - lens);
        for (tool, x) in tools.iter().zip([0, 1]) {
            assert!(
                matches!(run(&plate, tool), Interference::Overlap { .. }),
                "{d} {x}"
            );
            let [vp, vt] = [volume(&plate), volume(tool)];
            // the body may stand a coincidence (1e-5) off over the strips beside the two
            // seams, each under 3e-3 wide and 3 long
            let near = |got: f64, want: f64, what: &str| {
                assert!((got - want).abs() <= 1e-7, "{d} {x} {what}: {got}, {want}");
            };
            let common = volume(&built(&plate, tool, BooleanOp::Intersect));
            near(common, want, "common");
            for (a, b, va) in [(&plate, tool, vp), (tool, &plate, vt)] {
                near(volume(&built(a, b, BooleanOp::Subtract)), va - want, "rest");
                near(
                    volume(&built(a, b, BooleanOp::Union)),
                    vp + vt - want,
                    "union",
                );
            }
        }
    }
}

/// A screw off its hole by a few coincidence zones (1e-5): 5e-5 to 2e-4 (PF670). The walls
/// stay within coincidence of each other over a strip either side of where they cross, and
/// the plate and the screw are still built to the crescent's closed form, the shank's
/// common part as thin as 7.5e-5 at its widest. Below 5e-5 (one or two zones) the strip is
/// PF670's open part.
#[test]
fn a_screw_off_its_hole_by_a_few_coincidences_is_built_to_its_crescent() {
    for d in [5e-5, 1e-4, 1.5e-4, 2e-4] {
        let (plate, tools) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = 3.0 * (PI * r * r - lens);
        for (tool, x) in tools.iter().zip([0, 1]) {
            let [vp, vt] = [volume(&plate), volume(tool)];
            // the body may stand a coincidence (1e-5) off over the strips beside the
            // crossing, each a few 1e-2 wide and 3 long
            let near = |got: f64, want: f64, what: &str| {
                assert!((got - want).abs() <= 1e-7, "{d} {x} {what}: {got}, {want}");
            };
            near(
                volume(&built(&plate, tool, BooleanOp::Intersect)),
                want,
                "common",
            );
            near(
                volume(&built(&plate, tool, BooleanOp::Subtract)),
                vp - want,
                "rest",
            );
            near(
                volume(&built(&plate, tool, BooleanOp::Union)),
                vp + vt - want,
                "union",
            );
        }
    }
}

/// The most a screw `d` off its hole may move by its bands (PF670, the coordinator's 12-06
/// rulings): two bands about the crossings where the walls stay within the zone (1e-5),
/// each `2 r asin(z / d)` wide and 3 long, times the zone. Bands are made only where the
/// walls never part by more than twice the zone; elsewhere the crossings stand, exact.
fn band_bound(d: f64) -> f64 {
    let z = 1e-5;
    2.0 * 2.0 * SHANK * fmath::asin((z / d).min(1.0)) * 3.0 * z
}

/// The most the screw's union `d` off its hole may move by filling its crevice (PF2672): the
/// hole's wall past the bands, where the walls part by more than the zone (1e-5), times its
/// gap from the shank, at most `d`.
fn crevice_bound(d: f64) -> f64 {
    let z = 1e-5;
    2.0 * SHANK * fmath::acos((z / d).min(1.0)) * 3.0 * d
}

/// A screw off its hole by three zones (1e-5, PF670): the walls cross at 2e-5 rad but part
/// by three zones, over twice the zone, so the exact crossing route resolves them and no
/// band is made. The plate with the plain shank and with the screw is built for every op in
/// both orders to the crescent's closed form, every body passing its contract.
#[test]
fn a_screw_off_its_hole_by_three_zones_keeps_its_exact_crossings() {
    let d = 3e-5;
    let (plate, tools) = seated(d);
    let (r, h) = (SHANK, d / 2.0);
    let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
    let want = 3.0 * (PI * r * r - lens);
    let bound = 1e-7;
    for (tool, x) in tools.iter().zip([0, 1]) {
        let [vp, vt] = [volume(&plate), volume(tool)];
        let near = |got: f64, want: f64, what: &str| {
            assert!(
                (got - want).abs() <= bound,
                "{x} {what}: {got}, {want}, bound {bound}"
            );
        };
        for (a, b, va) in [(&plate, tool, vp), (tool, &plate, vt)] {
            near(volume(&built(a, b, BooleanOp::Subtract)), va - want, "rest");
            near(
                volume(&built(a, b, BooleanOp::Union)),
                vp + vt - want,
                "union",
            );
            near(volume(&built(a, b, BooleanOp::Intersect)), want, "common");
        }
    }
}

/// A screw and a shank off the hole by 2.2 and 5 zones (1e-5, row PF2755), past twice the
/// zone, so their union keeps the exact crossings. Each wall of the result is cut at a crossing,
/// and its box ends there; the check reads the pair over the faces' shared stretch (the 12-08
/// PF2238 ruling), and the gap's sign at that end is the rounding's. Read as meeting the other
/// crescent by 2e-16, the pair was not resolved there, the check took the band, and listed the
/// hole wall's rim as running into the shank's wall (`FacesCross`, at a depth of 0.59 and more).
/// The plate with the screw at 2.2 zones and the shank with the plate at 5 zones (each listed on
/// main) are clean under the full check and within 1e-7 of the closed form.
#[test]
fn the_union_of_a_screw_off_its_hole_past_two_zones_checks_clean() {
    for (d, tool, plate_first) in [(2.2e-5, 1, true), (5e-5, 0, false)] {
        let (plate, tools) = seated(d);
        let tool = &tools[tool];
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = volume(&plate) + volume(tool) - 3.0 * (PI * r * r - lens);
        let (a, b) = if plate_first {
            (&plate, tool)
        } else {
            (tool, &plate)
        };
        let union = built(a, b, BooleanOp::Union);
        let got = volume(&union);
        assert!((got - want).abs() <= 1e-7, "{d}: {got}, {want}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&union, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{d}: {:?}", found.list);
    }
}

/// The screw of [`seated`] with its shank tilted by slope `s` toward +y, `d` off its hole at
/// the head (row PF2766), unioned screw first. The tilt's reach widens the shared stretch the
/// check reads each hole-wall pair over past the crossings, where the walls part by about
/// `d` times that widening in the other crescent: read as met, the pair was unresolved and
/// the full check listed the exact crossings as `FacesCross` (faces 0 x 14, depth 0.59 to
/// 2.1), on main at 1e-10, 1e-8 and -1e-8 with d 2.2e-5 and 1e-8 with d 5e-5. Each union is
/// within 1e-7 of the crescents' closed form at the plate's mid-height offset, and checks
/// clean.
#[test]
fn a_tilted_screw_off_its_hole_past_two_zones_checks_clean() {
    let doc = Document::default();
    let (plate, _) = seated(0.0);
    for (s, d) in [(1e-10_f64, 2.2e-5), (-1e-8, 2.2e-5), (1e-8, 5e-5)] {
        let n = (1.0 + s * s).sqrt();
        let o = Point3::new(0.0, -d - 5.0 * s, -5.0);
        let f = Frame::new(o, Vec3::new(0.0, s / n, 1.0 / n), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let shank = cylinder(&f, mm(SHANK), mm(6.0 * n), &doc).unwrap().body;
        let head = cylinder(&at(0.0, 0.0, 0.0), mm(HEAD), mm(2.0), &doc)
            .unwrap()
            .body;
        let screw = built(&head, &shank, BooleanOp::Union);
        let union = built(&screw, &plate, BooleanOp::Union);
        // The shank's offset at height z is d - s z; over the plate (z in [-3, 0]) the lens
        // area is linear in it to 1e-13, so its mean is the mid-height's.
        let m = d + 1.5 * s;
        let (r, h) = (SHANK, m / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - m * (r * r - h * h).sqrt();
        let want = volume(&plate) + volume(&screw) - 3.0 * (PI * r * r - lens);
        let got = volume(&union);
        assert!((got - want).abs() <= 1e-7, "{s} {d}: {got}, {want}");
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&union, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{s} {d}: {:?}", found.list);
    }
}

/// A plain shank off its hole by 1.5 and 2 zones (1e-5, PF670): the walls part by at most 1.5 and
/// 2 zones. At 1.5 zones the plate less the shank is built (as on main); at 2 zones the plate less
/// the shank and their union, in both orders. Each within the bands' area times the zone of the
/// crescent's closed form, every body passing its contract. The band's stretch along the hole's
/// rim runs inside the band only: a stretch to the other ruling end, across the walls' parting,
/// tied at 1.5 zones with the slack of the ruling end's gap and put the rim on the shank's wall.
#[test]
fn a_shank_off_its_hole_by_under_three_zones_is_built_where_main_built_it() {
    for d in [1.5e-5, 2e-5] {
        let (plate, [shank, _]) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = 3.0 * (PI * r * r - lens);
        let bound = band_bound(d);
        let [vp, vt] = [volume(&plate), volume(&shank)];
        let near = |got: f64, want: f64, what: &str| {
            assert!(
                (got - want).abs() <= bound,
                "{d} {what}: {got}, {want}, bound {bound}"
            );
        };
        near(
            volume(&built(&plate, &shank, BooleanOp::Subtract)),
            vp - want,
            "plate less shank",
        );
        if d < 2e-5 {
            continue;
        }
        near(
            volume(&built(&shank, &plate, BooleanOp::Subtract)),
            vt - want,
            "shank less plate",
        );
        for (a, b) in [(&plate, &shank), (&shank, &plate)] {
            near(
                volume(&built(a, b, BooleanOp::Union)),
                vp + vt - want,
                "union",
            );
        }
    }
}

/// A plain shank and a screw off the hole by 1.1 to 2 zones (1e-5, PF670 edge-level R2, the
/// coordinator's 12-07 ruling): inside a band the hole's rims cross the shank's wall at no
/// determined place, and each rim's stretch in the band runs between the band's two ruling
/// ends (on a rim circle, the way round that stays inside the band, past the rim's seam
/// vertex). The plate less the tool and their union are built in both orders, each within the
/// bands' area times the zone of the crescent's closed form and passing its contract; the
/// common part, nowhere thicker than two zones, is refused as thinner than the resolution.
#[test]
fn a_screw_off_its_hole_within_its_bands_is_built_in_both_orders() {
    for d in [1.1e-5, 1.2e-5, 1.5e-5, 2e-5] {
        let (plate, tools) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = 3.0 * (PI * r * r - lens);
        let bound = band_bound(d);
        for (tool, x) in tools.iter().zip(["shank", "screw"]) {
            let [vp, vt] = [volume(&plate), volume(tool)];
            let near = |got: f64, want: f64, what: &str, bound: f64| {
                assert!(
                    (got - want).abs() <= bound,
                    "{d} {x} {what}: {got}, {want}, bound {bound}"
                );
            };
            // The screw's union fills its crevice (PF2672).
            let filled = if x == "screw" { crevice_bound(d) } else { 0.0 };
            for (a, b, va) in [(&plate, tool, vp), (tool, &plate, vt)] {
                let rest = volume(&built(a, b, BooleanOp::Subtract));
                near(rest, va - want, "rest", bound);
                near(
                    volume(&built(a, b, BooleanOp::Union)),
                    vp + vt - want,
                    "union",
                    bound + filled,
                );
                let doc = Document::default();
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let common = boolean(a, b, BooleanOp::Intersect, &mut cx).map(|_| ());
                assert!(
                    matches!(
                        common,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{d} {x} common: {common:?}"
                );
            }
        }
    }
}

/// A plain shank and a screw off the hole by half a zone to one zone (1e-5, PF670 R1): the walls
/// never part by more than the zone, so they are one coincident wall and the plate with either
/// tool is built flush, the plate less the tool and their union in both orders, each within the
/// wall's area times the zone of the crescent's closed form and passing its contract. The
/// common part, the crescent, is gone under the zone (Brett 12-12, PF3173): empty, named and
/// recorded over its closed form; at one zone it is not proved under the resolution and stays
/// refused as thinner than it (the 12-10 ruling's (e)). The tool's wall below the plate ends
/// at the hole's rim, whose seam vertex stands up to a zone off the tool's seam: that piece
/// covers the stretch between them twice, one place on the wall (0.86 to 1 zones were refused
/// `FaceWraps` when the stretch was read a quarter round, where the wall's `u` steps longer).
#[test]
fn a_screw_off_its_hole_within_the_zone_is_built_flush_in_both_orders() {
    for d in [5e-6, 9e-6, 1e-5] {
        let (plate, tools) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let want = 3.0 * (PI * r * r - lens);
        let bound = band_bound(d);
        for (tool, x) in tools.iter().zip(["shank", "screw"]) {
            let [vp, vt] = [volume(&plate), volume(tool)];
            let near = |got: f64, want: f64, what: &str| {
                assert!(
                    (got - want).abs() <= bound,
                    "{d} {x} {what}: {got}, {want}, bound {bound}"
                );
            };
            for (a, b, va) in [(&plate, tool, vp), (tool, &plate, vt)] {
                near(volume(&built(a, b, BooleanOp::Subtract)), va - want, "rest");
                near(
                    volume(&built(a, b, BooleanOp::Union)),
                    vp + vt - want,
                    "union",
                );
                let doc = Document::default();
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let common = boolean(a, b, BooleanOp::Intersect, &mut cx);
                if d < 1e-5 {
                    let done = common.unwrap_or_else(|e| panic!("{d} {x} common: {e:?}"));
                    crate::x::gone(&done, want, &format!("{d} {x} common"));
                    continue;
                }
                let common = common.map(|_| ());
                assert!(
                    matches!(
                        common,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{d} {x} common: {common:?}"
                );
            }
        }
    }
}

/// A screw off its hole by 1.1 to 1.9 zones (1e-5, PF2672): the plate with the screw. Where
/// the shank's wall stands off the hole's by less than the resolution, by the crevice's two
/// ends, the two are one place, and the void between them is closed; between the ends it is
/// at or above the resolution, so it stays (Brett's 12-10 sub-resolution ruling, clause
/// (e); PF2788): no lens under the head and no strip of the hole's wall is collapsed, as
/// they were while the bars were the edges' reaches summed (up to twice the resolution).
/// The union, in both orders, holds its contract and the full check, its volume the
/// plate's and the screw's less the shank in the plate within the bands' and the crevice's
/// bounds of the crescent's closed form; nothing is undecided at any `d` (PF2921: the
/// shank's section circle within the allowance band inside the hole's rim is decided per
/// piece by its closed-form distance from the rim's circle, where at 1.9e-5 it ran out of
/// pieces). The
/// screw less the plate leaves a dent no deeper than `d` in the shank where the plate cut
/// it; the shank's wall runs on from it rather than folding back over it, so it is a face
/// and stays, clean under the full check. The pin's union fills the crevice at 1.1e-5 (11
/// faces, level-2 clean) and keeps it from 1.2e-5 (12 faces).
#[test]
fn a_screw_off_its_hole_within_its_bands_keeps_its_crevice_above_the_resolution() {
    for d in [1.1e-5, 1.2e-5, 1.5e-5, 1.9e-5] {
        let (plate, [_, screw]) = seated(d);
        let (r, h) = (SHANK, d / 2.0);
        let lens = 2.0 * r * r * fmath::acos(h / r) - d * (r * r - h * h).sqrt();
        let crescent = 3.0 * (PI * r * r - lens);
        let [vp, vt] = [volume(&plate), volume(&screw)];
        let cases = [
            (&plate, &screw, BooleanOp::Union, vp + vt - crescent, true),
            (&screw, &plate, BooleanOp::Union, vp + vt - crescent, true),
            (&screw, &plate, BooleanOp::Subtract, vt - crescent, false),
        ];
        for (k, (a, b, op, want, union)) in cases.into_iter().enumerate() {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, op, &mut cx).unwrap();
            let what = format!("{d} case {k} {op:?}");
            assert_eq!(
                collapses(&done.report.warnings),
                [0, 0],
                "{what}: {:?}",
                done.report.warnings
            );
            let body = &done.body;
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            scx_check::contract(body, &mut cx, scx_check::Contacts::Refused).unwrap();
            let got = volume(body);
            let bound = band_bound(d) + if union { crevice_bound(d) } else { 0.0 };
            assert!(
                (got - want).abs() <= bound,
                "{what}: {got}, {want}, bound {bound}"
            );
        }
    }
}

/// The face-pair kinds of undecided item the crossing test leaves: under `Proofs::Sample`
/// each face of them is owed (`Owed::CrossPairs`, row PF4322).
fn pair_open(u: &scx_check::Undecided) -> Option<[FaceId; 2]> {
    match *u {
        scx_check::Undecided::FacesCross { a, b, .. }
        | scx_check::Undecided::ShellsTouch { a, b, .. }
        | scx_check::Undecided::SsiRefused { a, b, .. }
        | scx_check::Undecided::FacesTangent { a, b, .. } => Some([a, b]),
        _ => None,
    }
}

/// Row PF4322 (Brett 12-15) on PF2921's crevice: the seated screw's union at 1.9e-5, its full
/// check run on budgets of 1/40 to 39/40 of what it spends, so the crossing test runs out on
/// some face pairs (the crevice's walls are decided with the whole budget since PF2921).
/// Under Prove and Defer those pairs stay undecided, alike. Under Sample each face of them is
/// owed (`Owed::CrossPairs` in `Findings::unchecked`) and no face pair is undecided: the body
/// reads not proved, never checked. The per-feature check (`check_feature`, the plate as the
/// base) leaves no face pair undecided under Sample either.
#[test]
fn a_crevice_pair_the_check_cannot_settle_is_owed_under_sample_only() {
    let (plate, [_, screw]) = seated(1.9e-5);
    let body = built(&plate, &screw, BooleanOp::Union);
    let doc = Document::default();
    let checked = |proofs: Proofs, base: Option<&Brep>, work: Option<u64>| {
        let settings = Settings::new().with_proofs(proofs);
        let settings = match work {
            Some(w) => settings.with_budget(w),
            None => settings,
        };
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match base {
            None => scx_check::check(&body, &mut cx, scx_check::Scope::Full),
            Some(base) => scx_check::check_feature(&body, base, &[], &mut cx),
        }
    };
    let owed = |f: &scx_check::Findings| -> BTreeSet<FaceId> {
        f.unchecked
            .iter()
            .filter_map(|&(e, o)| match e {
                Entity::Face(x) if o == Owed::CrossPairs => Some(x),
                _ => None,
            })
            .collect()
    };
    let whole = checked(Proofs::Prove, None, None).unwrap();
    assert!(whole.list.is_empty(), "{:?}", whole.list);
    assert!(whole.undecided.is_empty(), "{:?}", whole.undecided);
    let mut seen = false;
    for limit in (1..40).map(|k| whole.spent.work * k / 40) {
        let Ok(prove) = checked(Proofs::Prove, None, Some(limit)) else {
            continue;
        };
        let open: BTreeSet<FaceId> = prove
            .undecided
            .iter()
            .filter_map(pair_open)
            .flatten()
            .collect();
        assert!(owed(&prove).is_empty(), "{limit}: {:?}", prove.unchecked);
        let defer = checked(Proofs::Defer, None, Some(limit)).unwrap();
        assert_eq!(defer.undecided, prove.undecided, "{limit}");
        assert!(owed(&defer).is_empty(), "{limit}: {:?}", defer.unchecked);
        let sample = checked(Proofs::Sample, None, Some(limit)).unwrap();
        assert!(
            !sample.undecided.iter().any(|u| pair_open(u).is_some()),
            "{limit}: {:?}",
            sample.undecided
        );
        assert_eq!(owed(&sample), open, "{limit}");
        if !open.is_empty() {
            seen = true;
            assert!(!sample.is_proved(), "{limit}");
            if let Ok(feature) = checked(Proofs::Sample, Some(&plate), Some(limit)) {
                assert!(
                    !feature.undecided.iter().any(|u| pair_open(u).is_some()),
                    "{limit}: {:?}",
                    feature.undecided
                );
            }
        }
    }
    assert!(seen);
}

/// The plate with a screw whose shank is drilled under its crevice (ls-review-1): a blind
/// radial hole of radius 0.2 at z = -1.5 into the shank's +y side, off its hole by 1.5 and
/// 1.9 zones (1e-5). The drill's mouth lies where the shank's wall stands off the hole's by
/// more than the resolution, so the void between them is a part of the result, and stays
/// (clause (e), PF2788), the drill opening into it; before PF2788 the lens over it was
/// collapsed and the union refused as thinner than the resolution. The union, in both
/// orders, is built with no collapse, holds its contract and the full check, nothing
/// undecided (PF2921).
#[test]
fn a_screw_drilled_under_its_crevice_keeps_it_open_to_the_drill() {
    let doc = Document::default();
    for d in [1.5e-5, 1.9e-5] {
        let (plate, [_, screw]) = seated(d);
        let f = Frame::new(
            Point3::new(0.0, 0.0, -1.5),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let drill = cylinder(&f, mm(0.2), mm(3.0), &doc).unwrap().body;
        let drilled = built(&screw, &drill, BooleanOp::Subtract);
        for (k, (a, b)) in [(&plate, &drilled), (&drilled, &plate)]
            .into_iter()
            .enumerate()
        {
            let what = format!("{d} order {k}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap();
            assert_eq!(collapses(&done.report.warnings), [0, 0], "{what}");
            let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused).unwrap();
        }
    }
}

/// The plate with a screw whose shank is tilted in its hole (ls-review-1): 1.9 zones off at
/// the head, leaning 1e-6 and 1.5e-6 rad toward +y, so the crevice is 2.2e-5 and 2.35e-5
/// wide at the plate's bottom, wider than the summed reaches of its edges (the zone each,
/// 2e-5). The lens under the head is collapsed and its kept edge (the crevice's top) raised
/// to its gap; the strip test reads the reaches as they were before the op, so that raise
/// does not license the strip: it is kept, in both orders.
#[test]
fn a_tilted_screw_s_crevice_past_its_edges_reaches_is_kept() {
    let doc = Document::default();
    let (plate, _) = seated(0.0);
    for s in [1e-6_f64, 1.5e-6] {
        let n = (1.0 + s * s).sqrt();
        let o = Point3::new(0.0, -1.9e-5 - 5.0 * s, -5.0);
        let f = Frame::new(o, Vec3::new(0.0, s / n, 1.0 / n), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let shank = cylinder(&f, mm(SHANK), mm(6.0 * n), &doc).unwrap().body;
        let head = cylinder(&at(0.0, 0.0, 0.0), mm(HEAD), mm(2.0), &doc)
            .unwrap()
            .body;
        let screw = built(&head, &shank, BooleanOp::Union);
        for (a, b) in [(&plate, &screw), (&screw, &plate)] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap();
            assert!(
                !done
                    .report
                    .warnings
                    .iter()
                    .any(|w| matches!(w.kind, WarningKind::StripDropped { .. })),
                "{s}: {:?}",
                done.report.warnings
            );
            scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused).unwrap();
        }
    }
}

/// The screw of [`seated`] with its shank's seam turned to `seam` radians about its axis from
/// +x (the made cylinder's seam runs along its frame's x).
fn seated_screw(d: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let f = Frame::new(
        Point3::new(0.0, -d, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    let shank = cylinder(&f, mm(SHANK), mm(6.0), &doc).unwrap().body;
    let head = cylinder(&at(0.0, 0.0, 0.0), mm(HEAD), mm(2.0), &doc)
        .unwrap()
        .body;
    built(&head, &shank, BooleanOp::Union)
}

/// The union's collapses: its strips' and lenses' kept edges, counted.
fn collapses(warnings: &[scx_brep::op::Warning]) -> [usize; 2] {
    let n = |strip: bool| {
        warnings
            .iter()
            .filter(|w| match w.kind {
                WarningKind::StripDropped { .. } => strip,
                WarningKind::LensDropped { .. } => !strip,
                _ => false,
            })
            .count()
    };
    [n(true), n(false)]
}

/// A screw off its hole by 1.5 and 1.9 zones, its shank's seam turned into the crevice
/// (PF2763: at +y, the seam's end splits the shank's rim under the head) and to either side
/// of it: the union is the made seam's whatever the seam, in both orders. The crevice is
/// kept (at or above the resolution between its ends, PF2788), so nothing is collapsed on
/// any seam; before PF2788 its lens and strip collapsed (one each), the seam turned off
/// them first. The full check finds nothing and leaves nothing undecided on any seam (PF2921;
/// before, the crevice's ends ran out of pieces at 1.9e-5 and at 1.5e-5 with the seam at 1
/// rad). The volume is the made seam's within the crevice's bound.
#[test]
fn a_screw_whose_seam_runs_up_its_crevice_is_built_as_on_its_made_seam() {
    use core::f64::consts::FRAC_PI_2;
    for d in [1.5e-5, 1.9e-5] {
        let (plate, _) = seated(d);
        let made = built(&plate, &seated_screw(d, 0.0), BooleanOp::Union);
        let want = volume(&made);
        for seam in [FRAC_PI_2, 1.0, -FRAC_PI_2] {
            let screw = seated_screw(d, seam);
            for (k, (a, b)) in [(&plate, &screw), (&screw, &plate)].into_iter().enumerate() {
                let what = format!("{d} seam {seam} order {k}");
                let doc = Document::default();
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(a, b, BooleanOp::Union, &mut cx).unwrap();
                assert_eq!(
                    collapses(&done.report.warnings),
                    [0, 0],
                    "{what}: {:?}",
                    done.report.warnings
                );
                let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
                scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused).unwrap();
                let got = volume(&done.body);
                assert!(
                    (got - want).abs() <= crevice_bound(d),
                    "{what}: {got}, {want}"
                );
            }
        }
    }
}

/// A screw off its hole by 1.2 to 1.9 zones whose crevice's end is cut (PF2762,
/// ls-review-2; PF2894): a radial drill of radius 0.1 into the shank at the angle where the
/// crevice closes, through the plate's bottom; or a slot 1.5e-5 wide beside that end,
/// within 5e-6 of its vertex, through the plate's bottom or up the wall (z -2.5 to -1). The crevice's far side then meets a third
/// face within the resolution: the drill's mouth runs along the hole's wall less than the
/// resolution off it, or the slot's wall stands less than the resolution from the crevice's
/// fold, leaving the shank's wall between them a sliver. Kept, the crevice is a void the
/// full check reads as the two walls crossing (`FacesCross` at the drill, `EdgesOverlap` at
/// the slot, main's body at 1.2e-5); collapsed, the third face would lose its edge. The
/// union is refused as thinner than the resolution, in both orders. The slot through the
/// bottom at 1.2 zones is a trace defect (before PF2788 too): not this test's. A fine drill
/// (radius 0.02, 3e-5 past the end) is refused the same way (PF2942): the crevice's end
/// ruling ends at the drill's mouth, not on the plate's rim inside the drill's hole, and the
/// mouth pinches the crevice's far side. The pin refuses all of the fine drill's unions too
/// (status 1001).
#[test]
fn a_screw_cut_at_its_crevice_s_end_is_refused_as_thinner_than_the_resolution() {
    let doc = Document::default();
    for d in [1.2e-5, 1.5e-5, 1.9e-5] {
        let (plate, _) = seated(d);
        let screw = seated_screw(d, 0.0);
        // The angle from +x at which the shank's wall leaves the hole's by one zone.
        let end = fmath::asin(1e-5 / d);
        let drill = |phi: f64, r: f64| {
            let f = Frame::new(
                Point3::new(0.0, -d, -3.0),
                Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            cylinder(&f, mm(r), mm(3.0), &doc).unwrap().body
        };
        let slot = |z0: f64| {
            let a = end + 5e-6 / SHANK;
            let n = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
            let o = Point3::new(0.0, -d, z0) + n * (SHANK - 0.1);
            let f = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), n).unwrap();
            block(&f, [mm(0.2), mm(1.5e-5), mm(1.5)], &doc)
                .unwrap()
                .body
        };
        let mut tools = vec![
            ("drill", drill(end, 0.1)),
            ("fine drill", drill(end + 3e-5 / SHANK, 0.02)),
            ("slot up the wall", slot(-2.5)),
        ];
        if d > 1.3e-5 {
            tools.push(("slot", slot(-3.5)));
        }
        for (cut, tool) in &tools {
            let cut_screw = built(&screw, tool, BooleanOp::Subtract);
            for (k, (a, b)) in [(&plate, &cut_screw), (&cut_screw, &plate)]
                .into_iter()
                .enumerate()
            {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(a, b, BooleanOp::Union, &mut cx).map(|_| ());
                assert!(
                    matches!(
                        got,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{d} {cut} order {k}: {got:?}"
                );
            }
        }
    }
}

/// A screw off its hole by 1.2 and 1.5 zones cut across its crevice (PF2815; PF2788):
/// radial drills into the shank at 0.2 rad past the crevice's end and at +y (through the
/// plate's bottom and halfway up), and tangential slots at the crevice's end, with the
/// shank's seam at its made place (+x) and turned up the crevice (+y). The crevice is at or
/// above the resolution between its ends, so it is kept (Brett's 12-10 sub-resolution
/// ruling, clause (e)): where a cut lies clear of its ends (the drills, and the wide slot
/// past the end) the union is built with nothing collapsed, the cut opening into the
/// crevice, and holds its contract and the full check, in both orders, whatever the seam.
/// A slot over the end meets the crevice's fold within the resolution, and is refused as
/// thinner than it (so is the slot beside the end at 1.5 zones; at 1.2 a trace defect,
/// before PF2788 too: not this test's). Before PF2788 the lens under the head was collapsed
/// at the edges' reaches summed and every one of these unions was refused.
#[test]
fn a_screw_cut_across_its_crevice_is_built_clear_of_its_ends_whatever_its_seam() {
    use core::f64::consts::FRAC_PI_2;
    let doc = Document::default();
    for d in [1.2e-5, 1.5e-5] {
        let (plate, _) = seated(d);
        // The angle from +x at which the shank's wall leaves the hole's by one zone.
        let end = fmath::asin(1e-5 / d);
        let drill = |phi: f64, z: f64, r: f64| {
            let f = Frame::new(
                Point3::new(0.0, -d, z),
                Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            cylinder(&f, mm(r), mm(3.0), &doc).unwrap().body
        };
        let slot = |off: f64, w: f64| {
            let a = end + off / SHANK;
            let n = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
            let o = Point3::new(0.0, -d, -3.5) + n * (SHANK - 0.1);
            let f = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), n).unwrap();
            block(&f, [mm(0.2), mm(w), mm(1.5)], &doc).unwrap().body
        };
        let mut tools = vec![
            ("drill past the end", drill(end + 0.2, -3.0, 0.05), true),
            ("drill at +y", drill(FRAC_PI_2, -3.0, 0.1), true),
            ("drill at +y, halfway up", drill(FRAC_PI_2, -1.5, 0.1), true),
            ("wide slot past the end", slot(1e-3, 1e-3), true),
            ("slot over the end", slot(-5e-6, 2e-5), false),
        ];
        if d > 1.3e-5 {
            tools.push(("slot beside the end", slot(5e-6, 1.5e-5), false));
        }
        for seam in [0.0, FRAC_PI_2] {
            let screw = seated_screw(d, seam);
            for (cut, tool, kept) in &tools {
                let cut_screw = built(&screw, tool, BooleanOp::Subtract);
                for (k, (a, b)) in [(&plate, &cut_screw), (&cut_screw, &plate)]
                    .into_iter()
                    .enumerate()
                {
                    let what = format!("{d} seam {seam} {cut} order {k}");
                    let (settings, mut scratch, stop) =
                        (Settings::new(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let got = boolean(a, b, BooleanOp::Union, &mut cx);
                    if !kept {
                        assert!(
                            matches!(
                                got,
                                Err(BooleanError::Refused(
                                    BooleanRefusal::ThinnerThanResolution { .. }
                                ))
                            ),
                            "{what}: {:?}",
                            got.map(|_| ())
                        );
                        continue;
                    }
                    let done = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(collapses(&done.report.warnings), [0, 0], "{what}");
                    let found =
                        scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                    assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
                    scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused).unwrap();
                }
            }
        }
    }
}

/// A screw off its hole by 1.5 zones, drilled radially across the end of its crevice (lsr3,
/// PF2920): a 0.02 drill 3e-5 past the end on the plate's bottom, and a 0.05 drill at the end
/// under the head. The crevice's end ruling (the walls one zone apart) then ends inside the
/// drill's hole. Brought back onto the drill's rim (PF2858's `back_on`, meant for an end a
/// face's uv box clipped loose), it let the union through to the drill mouth's imprint
/// (PF2894), which built bodies whose faces cross by 1.2-2.3 mm. The pin refuses the first
/// union (and builds the second only with a seam fault its own check reports). Each union, in
/// both orders, is refused or built Full-clean, never a body that crosses itself.
#[test]
fn a_screw_drilled_across_its_crevice_end_builds_no_crossing_body() {
    let doc = Document::default();
    let d = 1.5e-5;
    let (plate, [_, screw]) = seated(d);
    let end = fmath::asin(1e-5 / d);
    let drill = |phi: f64, z: f64, r: f64| {
        let f = Frame::new(
            Point3::new(0.0, -d, z),
            Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        cylinder(&f, mm(r), mm(3.0), &doc).unwrap().body
    };
    for (cut, tool) in [
        (
            "drill past the end, on the bottom",
            drill(end + 3e-5 / SHANK, -3.0, 0.02),
        ),
        ("drill at the end, under the head", drill(end, 0.0, 0.05)),
    ] {
        let cut_screw = built(&screw, &tool, BooleanOp::Subtract);
        for (k, (a, b)) in [(&plate, &cut_screw), (&cut_screw, &plate)]
            .into_iter()
            .enumerate()
        {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let Ok(done) = boolean(a, b, BooleanOp::Union, &mut cx) else {
                continue;
            };
            let found = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{cut} order {k}: {:?} {:?}",
                found.list,
                found.undecided
            );
        }
    }
}

/// A screw off its hole by a hair past the zone (1e-5, PF3115): 1.0001e-5 to 1.01e-5, its
/// shank's seam at 0, 1 and pi/2 rad. Its crevice is at most `d` wide, at or above the
/// resolution, but the shank's wall carries its band rims' bounds (up to 1.0152e-5): the
/// full check reads the two walls within those as one place and the kept crevice as them
/// crossing (`FacesCross` at the crevice's mouth, depth up to its breadth), so main's Ok
/// body failed it. The union is refused as thinner than the resolution, in both orders, as
/// the pin refuses it (`NotSolid`). Past the records (1.05e-5) the crevice is kept and the
/// union clean under the full check, as on main (the made seam). The pin refuses all of these
/// (`NotSolid`, 1.0001e-5 to 1.05e-5).
#[test]
fn a_screw_off_its_hole_within_its_walls_records_is_refused_as_thinner_than_the_resolution() {
    use core::f64::consts::FRAC_PI_2;
    for d in [1.0001e-5, 1.001e-5, 1.01e-5, 1.05e-5] {
        let (plate, _) = seated(d);
        // Past the records, on the made seam only (the seams are kept clean from 1.5e-5 up).
        let seams: &[f64] = if d < 1.02e-5 {
            &[0.0, 1.0, FRAC_PI_2]
        } else {
            &[0.0]
        };
        for &seam in seams {
            let screw = seated_screw(d, seam);
            for (k, (a, b)) in [(&plate, &screw), (&screw, &plate)].into_iter().enumerate() {
                let what = format!("{d} seam {seam} order {k}");
                let doc = Document::default();
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(a, b, BooleanOp::Union, &mut cx);
                if d < 1.02e-5 {
                    assert!(
                        matches!(
                            done,
                            Err(BooleanError::Refused(
                                BooleanRefusal::ThinnerThanResolution { .. }
                            ))
                        ),
                        "{what}: {:?}",
                        done.map(|d| d.body.faces().len())
                    );
                    continue;
                }
                let body = done.unwrap().body;
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused).unwrap();
            }
        }
    }
}

/// A post 1 by 1 and 5 long, extruded down and leaning about 9 degrees, its section drawn
/// `off` along both axes of its sketch, whose lowest corner stands `up` over the origin.
fn leaning_post(off: f64, up: f64) -> Brep {
    let doc = Document::default();
    let down = Vec3::new(0.14, 0.08, -1.0);
    let sketch = |o: Point3| Frame::new(o, down, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        .map(|(x, y)| Point2::new(off + x, off + y));
    let sides = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let post = |o: Point3| {
        extrude(&region, &sketch(o), Span::new(mm(0.0), mm(5.0)), &doc)
            .unwrap()
            .body
    };
    let low = post(Point3::new(0.0, 0.0, 0.0))
        .vertices()
        .map(scx_brep::Vertex::point)
        .min_by(|p, q| p.z.total_cmp(&q.z))
        .unwrap();
    post(Point3::new(-low.x, -low.y, up - low.z))
}

/// A leaning post over a plate 10 square is its lowest corner's height off it: apart by that
/// height, touching where the corner stands on the plate, overlapping by the depth it is sunk
/// (row PF6604: a face whose plane has its origin well off the plate was proved as far off it,
/// so a post standing on the plate, or sunk in it, was apart; with the plate asked first, only
/// where the section is drawn away from its sketch's origin).
#[test]
fn a_leaning_post_is_its_lowest_corners_height_off_a_plate() {
    let plate = cuboid([-5.0, -5.0, -1.0], [5.0, 5.0, 0.0]);
    let mut wrong = Vec::new();
    for off in [-10.0, 0.0, 10.0] {
        for up in [0.25, 0.0, -0.125] {
            let post = leaning_post(off, up);
            for (order, (a, b)) in [(&plate, &post), (&post, &plate)].into_iter().enumerate() {
                let got = run_in(a, b, Document::default());
                let near =
                    |b: Bracket, want: f64| b.lower() <= want + 1e-9 && want - 1e-9 <= b.upper();
                let right = match &got {
                    Ok(Interference::Apart { gap }) => up > 0.0 && near(*gap, up),
                    Ok(Interference::Touch { at }) => {
                        up == 0.0
                            && at.iter().all(|c| match c {
                                Contact::Near(w) => {
                                    dist_from_origin(w.a.point) < 1e-9
                                        && dist_from_origin(w.b.point) < 1e-9
                                }
                                Contact::Flush(_) => false,
                            })
                    }
                    Ok(Interference::Overlap { depth }) => up < 0.0 && near(*depth, -up),
                    Err(_) => false,
                };
                if !right {
                    wrong.push(format!("section at {off}, up {up}, order {order}: {got:?}"));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of 18 wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

fn dist_from_origin(p: Point3) -> f64 {
    p.to_vec().length()
}

/// An L of a floor `y = 1` and a wall leaning over it, `x = 6 + (y - 1) / 2` for `y` from 1 to
/// 7, 4 high, set at `o`: the wall held as a NURBS surface.
fn leaning_wall(o: [f64; 3]) -> Brep {
    let doc = Document::default();
    let corners = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 1.0],
        [6.0, 1.0],
        [9.0, 7.0],
        [0.0, 7.0],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let outline = (0..6)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 6]))
        .collect();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &at(o[0], o[1], o[2]),
        Span::new(mm(0.0), mm(4.0)),
        &doc,
    )
    .unwrap()
    .body;
    let wall = body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                z.x.abs() > 0.1 && z.y.abs() > 0.1
            }
            _ => false,
        })
        .unwrap();
    let net = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
    let wall = wall.id();
    let mut draft = body.edit();
    draft
        .edit_face(wall, |r| r.surface = Surface::Nurbs(Arc::new(net)))
        .unwrap();
    draft.finish(&doc).unwrap().0
}

/// A box standing on the floor under a leaning NURBS wall, inside the wall's own box (PR #541).
/// Its top edge is `x - 7` along `x` from the wall, `2 / sqrt(5)` of that square to it. Clear of
/// the wall the two bodies touch over the floor alone, the box's foot (2 by 2) its area; with the
/// edge on the wall, or nearer it than the coincidence, whether the two lie flush there is not
/// settled and the call says so; past it they overlap. The same far from the origin.
#[test]
fn a_box_on_the_floor_under_a_leaning_net_touches_the_floor_alone() {
    let coin = Document::default().resolution().zone().mm();
    let square = 2.0 / 5.0_f64.sqrt();
    for o in [[0.0; 3], [2.0e4, -3.0e4, 1.0e4]] {
        let wall = leaning_wall(o);
        let stand = |x: f64| {
            let lo = [o[0] + x, o[1] + 1.0, o[2] + 1.0];
            cuboid(lo, [lo[0] + 2.0, lo[1] + 2.0, lo[2] + 2.0])
        };
        for off in [0.5, 1e-3, 3.0 * coin / square] {
            let post = stand(7.0 + off);
            for (a, b) in [(&wall, &post), (&post, &wall)] {
                let met = contacts(run(a, b));
                let [Contact::Flush(f)] = &met[..] else {
                    panic!("{o:?}, {off} off: {met:?}");
                };
                assert!((f.area - 4.0).abs() <= 1e-6, "{o:?}, {off} off: {}", f.area);
            }
        }
        for off in [0.0, 0.5 * coin / square] {
            let post = stand(7.0 + off);
            for (a, b) in [(&wall, &post), (&post, &wall)] {
                let got = run_in(a, b, Document::default());
                assert!(
                    matches!(
                        got,
                        Err(BooleanError::Unsupported(BooleanUnsupported::Interference(
                            InterferenceUnsupported::Unsettled { .. }
                        )))
                    ),
                    "{o:?}, {off} off: {got:?}"
                );
            }
        }
        depth(&run(&wall, &stand(6.5)));
    }
}

/// A ring of radii 10 and 3 about `z` at `o`, and what lies `gap` from its tube along `(0.6, 0, 0.8)` or `x`: a
/// ball, a ring in the same plane, and one across it. Each pair comes that near at one point alone.
fn beside_a_ring(o: [f64; 3], gap: f64) -> Vec<(Brep, Brep)> {
    let doc = Document::default();
    let ring = |c: [f64; 3], z: Vec3, x: Vec3, major: f64, minor: f64| {
        let f = Frame::new(Point3::from(c), z, x).unwrap();
        torus(&f, mm(major), mm(minor), &doc).unwrap().body
    };
    let from = |d: f64, n: [f64; 3]| [o[0] + 10.0 + n[0] * d, o[1] + n[1] * d, o[2] + n[2] * d];
    let (out, up) = ([1.0, 0.0, 0.0], [0.6, 0.0, 0.8]);
    let a = || ring(o, Vec3::Z, Vec3::X, 10.0, 3.0);
    vec![
        (a(), ball(from(5.0 + gap, up), 2.0)),
        (a(), ring(from(12.0 + gap, out), Vec3::Z, Vec3::X, 7.0, 2.0)),
        (a(), ring(from(12.0 + gap, out), Vec3::Y, Vec3::X, 7.0, 2.0)),
        (
            a(),
            ring(
                from(12.0 + gap, up),
                Vec3::new(0.8, 0.0, -0.6),
                Vec3::Y,
                7.0,
                2.0,
            ),
        ),
    ]
}

/// A gap under the coincidence is touching, however good the search's lower bound is: a bracket of a tenth to
/// just over the whole of the coincidence says nothing yet.
#[test]
fn a_gap_well_under_the_coincidence_is_touching() {
    for gap in [1e-7, 1e-6, 3e-6, 7e-6] {
        for (i, (a, b)) in beside_a_ring([0.0; 3], gap).iter().enumerate() {
            for (x, y) in [(a, b), (b, a)] {
                let got = run_in(x, y, Document::default());
                assert!(
                    matches!(got, Ok(Interference::Touch { .. })),
                    "gap {gap}, pair {i}: {got:?}"
                );
            }
        }
    }
}

/// A gap at the coincidence is still refused as such, and soon: near the origin and 1e6 mm from it.
#[test]
fn a_gap_at_the_coincidence_is_refused_within_the_budget() {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_budget(200_000);
    for o in [[0.0; 3], [1e6, -1e6, 1e6]] {
        for (i, (a, b)) in beside_a_ring(o, 1e-5).iter().enumerate() {
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = interference(a, b, &mut cx);
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Unsupported(BooleanUnsupported::Interference(
                        InterferenceUnsupported::AtCoincidence { .. }
                    )))
                ),
                "pair {i} at {o:?}: {got:?}"
            );
        }
    }
}
