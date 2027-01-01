// Written for solidcorex. Apache-2.0.
//! The certified volume of what a coil fills or leaves (#3096): a round wire of 1 on a coil of
//! diameter 80, 7 turns, pitch -2, cut out of a cylinder of radius 45. Its void took 18 s: the
//! wall was read by its net, which may be 5e-6 off the screw, so the width asked for was never
//! reached. Read by the screw itself, a wall between two sections costs those two sections.
//!
//! The truths are by hand: a region in a half-plane through the axis, turned about it while it
//! rises, sweeps its area times the way its centroid goes round, whatever the pitch.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape, ShellId};
use scx_mass::{MassError, Settle, VolumeEnclosure, enclose_shell, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};

/// What SolidCraft asks for.
const WIDTH: f64 = 1e-6;
const PITCH: f64 = -2.0;

fn round() -> Vec<Segment> {
    vec![Segment::circle(Point2::new(40.0, 0.0), 0.5, Sense::Forward)]
}

fn polygon(at: &[(f64, f64)]) -> Vec<Segment> {
    let at: Vec<Point2> = at.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    (0..at.len())
        .map(|i| Segment::line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// `outline`, drawn in the half-plane through the axis, `turns` turns about Z.
fn coil(outline: Vec<Segment>, turns: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let upright = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let helix = Helix {
        pitch: PITCH,
        turns,
        law: &[],
    };
    let cx = &mut PlainCx::new();
    sweep_helix(
        &region,
        &upright,
        Point3::ORIGIN,
        Vec3::Z,
        &helix,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body
}

fn cylinder(radius: f64, from: f64, tall: f64) -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap();
    let (r, h) = (Length::from_mm(radius), Length::from_mm(tall));
    scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let cx = &mut PlainCx::new();
    boolean(a, b, BooleanOp::Subtract, &mut cx.cx(&Document::default()))
        .unwrap()
        .body
}

/// The body moved, its axis along `up` from `to`.
fn placed(body: &Brep, to: Point3, up: Vec3, x: Vec3) -> Brep {
    let onto = Affine::from_axes(x, up.cross(x), up, to);
    let doc = Document::default();
    let mut draft = body.clone().into_draft();
    draft.transform(&onto, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The volume to `width`, and the work it took.
fn volume(body: &Brep, width: f64) -> (VolumeEnclosure, u64) {
    let mut budget = Budget::new(1 << 40);
    let e = enclose_volume(body, width, &mut budget, &Stop::new()).unwrap();
    (e, budget.used())
}

fn assert_holds(e: &VolumeEnclosure, truth: f64, what: &str) {
    // The truth is itself read in `f64`.
    let slack = 1e-13 * truth.abs();
    assert!(
        e.lo - slack <= truth && truth <= e.hi + slack,
        "{what}: {e:?} against {truth}"
    );
}

fn assert_reached(e: &VolumeEnclosure, truth: f64, what: &str) {
    assert_holds(e, truth, what);
    assert_eq!(e.settle, Settle::Reached, "{what}: {e:?}");
    assert!(e.width() <= WIDTH, "{what}: {e:?}");
}

/// The wire's own volume: its area times the way its middle goes round.
fn wire(turns: f64) -> f64 {
    PI * 0.25 * 2.0 * PI * 40.0 * turns
}

#[test]
fn a_round_wire_costs_no_more_by_the_turn_than_its_turns() {
    let work: Vec<(f64, u64)> = [1.0, 7.0, 20.0]
        .into_iter()
        .map(|turns| {
            let (e, work) = volume(&coil(round(), turns), WIDTH);
            assert_reached(&e, wire(turns), &format!("{turns} turns"));
            (turns, work)
        })
        .collect();
    for w in work.windows(2) {
        let ((t0, w0), (t1, w1)) = (w[0], w[1]);
        assert!(w1 as f64 <= w0 as f64 * t1 / t0, "{work:?}");
    }
    println!("turns and work: {work:?}");
    assert!(work[1].1 < 200_000, "{work:?}");
}

/// The shell of the material round its void: the one it lies outside of.
fn void(body: &Brep) -> ShellId {
    let inward = |s: &ShellId| {
        let mut budget = Budget::new(1 << 40);
        let e = enclose_shell(body, *s, 1.0, &mut budget, &Stop::new()).unwrap();
        e.hi < 0.0
    };
    let solid = body.shells().filter(|s| s.region().is_solid());
    let of: Vec<ShellId> = solid.map(scx_brep::Shell::id).filter(inward).collect();
    assert_eq!(of.len(), 1);
    of[0]
}

#[test]
fn the_void_in_a_cylinder_is_the_wire_s_volume() {
    let body = cut(&cylinder(45.0, -20.0, 40.0), &coil(round(), 7.0));
    let shell = void(&body);
    let mut budget = Budget::new(1 << 40);
    let e = enclose_shell(&body, shell, WIDTH, &mut budget, &Stop::new()).unwrap();
    // Counted from the material round it.
    assert_reached(&e, -wire(7.0), "the void");
    let all = PI * 45.0 * 45.0 * 40.0 - wire(7.0);
    let (e, _) = volume(&body, 1e-5);
    assert_holds(&e, all, "what is left of the cylinder");
}

/// The four-cornered outline's area, and its centroid's distance from the axis, by the shoelace
/// sums.
fn section(at: &[(f64, f64)]) -> (f64, f64) {
    let (mut twice, mut first) = (0.0, 0.0);
    for (i, &(x0, y0)) in at.iter().enumerate() {
        let (x1, y1) = at[(i + 1) % at.len()];
        let c = x0 * y1 - x1 * y0;
        twice += c;
        first += c * (x0 + x1);
    }
    (0.5 * twice, first / (3.0 * twice))
}

#[test]
fn a_wire_with_corners_holds_its_section_s_volume() {
    let square = [(39.5, -0.5), (40.5, -0.5), (40.5, 0.5), (39.5, 0.5)];
    let wedge = [(39.0, -0.1), (40.5, -0.5), (40.5, 0.4), (39.0, 0.2)];
    let slanted = [(39.2, 0.0), (40.0, -0.6), (40.8, 0.0), (40.0, 0.6)];
    // An upright side sweeps an exact cylinder: its walls' strips have none to cancel.
    for (at, turns) in [
        (square, 0.7),
        (square, 1.0),
        (square, 7.0),
        (wedge, 1.0),
        (slanted, 0.7),
        (slanted, 30.0),
    ] {
        let (area, middle) = section(&at);
        let (e, work) = volume(&coil(polygon(&at), turns), WIDTH);
        println!("{at:?}, {turns} turns: work {work}");
        let truth = area * 2.0 * PI * middle * turns;
        assert_reached(&e, truth, &format!("{at:?}, {turns} turns"));
    }
}

#[test]
fn a_thread_s_groove_takes_the_part_of_its_section_inside() {
    // A groove open at the wall: of its outline, what lies within 40 of the axis.
    let groove = [(39.0, -0.1), (40.5, -0.5), (40.5, 0.5), (39.0, 0.1)];
    let inside = {
        let y = 0.1 + 0.4 / 1.5;
        [(39.0, -0.1), (40.0, -y), (40.0, y), (39.0, 0.1)]
    };
    let turns = 3.0;
    let whole = PI * 1600.0 * 30.0;
    let (area, middle) = section(&inside);
    let body = cut(&cylinder(40.0, -20.0, 30.0), &coil(polygon(&groove), turns));
    let (e, _) = volume(&body, 1e-3);
    // The edges on the wall are traced: the body is this one to their accuracy.
    let truth = whole - area * 2.0 * PI * middle * turns;
    assert!(
        (e.lo - truth).abs() < 0.02 && (e.hi - truth).abs() < 0.02,
        "{e:?} against {truth}"
    );
    // Its walls' trims on the cylinder are traced, and cross every line of the walls.
    let (fine, _) = volume(&body, WIDTH);
    assert_eq!(fine.settle, Settle::Reached, "{fine:?}");
    assert!(fine.width() <= WIDTH, "{fine:?}");
    assert!(e.lo <= fine.hi && fine.lo <= e.hi, "{e:?}, {fine:?}");
}

#[test]
fn a_wire_that_breaks_through_the_wall_takes_the_part_of_its_section_inside() {
    let (turns, wall, r) = (3.0, 40.2, 0.5_f64);
    let body = cut(&cylinder(wall, -20.0, 30.0), &coil(round(), turns));
    let (e, _) = volume(&body, 1e-3);
    // Of the wire's disc the segment past the wall is missing, a chord 0.2 from its middle.
    let d = wall - 40.0;
    let chord = (r * r - d * d).sqrt();
    let area = PI * r * r - (r * r * fmath::acos(d / r) - d * chord);
    let first = 40.0 * area - 2.0 / 3.0 * chord * chord * chord;
    let truth = PI * wall * wall * 30.0 - 2.0 * PI * turns * first;
    assert!(
        (e.lo - truth).abs() < 0.02 && (e.hi - truth).abs() < 0.02,
        "{e:?} against {truth}"
    );
}

#[test]
fn a_turned_wire_holds_the_same_volume_along_every_axis_of_the_field() {
    let body = coil(round(), 7.0);
    let lean = Vec3::new(0.36, 0.48, 0.8);
    // Along each axis and back, leaning, and its first section turned to where the seams lie.
    let (c, s) = (fmath::cos(0.6131), fmath::sin(0.6131));
    let places = [
        (Vec3::X, Vec3::Y),
        (Vec3::Y, Vec3::Z),
        (Vec3::new(0.0, 0.0, -1.0), Vec3::X),
        (lean, Vec3::new(0.8, -0.6, 0.0)),
        (Vec3::Z, Vec3::new(c, s, 0.0)),
    ];
    for (up, x) in places {
        let near = placed(&body, Point3::new(3.0, -5.0, 7.0), up, x);
        let (e, work) = volume(&near, WIDTH);
        assert_reached(&e, wire(7.0), &format!("along {up:?}"));
        assert!(work < 1_000_000, "{work}");
    }
}

#[test]
fn a_wire_far_out_holds_the_same_volume() {
    // Far out the coordinates' own rounding moves the walls.
    let (up, x) = (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0));
    let to = Point3::new(3000.0, -5000.0, 7000.0);
    let far = placed(&coil(round(), 7.0), to, up, x);
    let (e, _) = volume(&far, 1e-3);
    assert!(e.width() <= 1e-3, "{e:?}");
    let truth = wire(7.0);
    assert!(
        (e.lo - truth).abs() < 1e-3 && (e.hi - truth).abs() < 1e-3,
        "{e:?}"
    );
}

#[test]
fn a_wire_with_its_ends_as_splines_holds_the_same_volume() {
    let twin = scx_bodyq::nurbs_twin(&coil(round(), 7.0), &[]).unwrap();
    let (e, _) = volume(&twin.body, WIDTH);
    assert_reached(&e, wire(7.0), "the twin");
}

/// The body with its tallest edge, the coil's seam, cut in `parts`.
fn seam_cut(body: &Brep, parts: u32) -> Brep {
    let tall = |e: &scx_brep::Edge<'_>| e.bounding_box().map_or(0.0, |b| b.max().z - b.min().z);
    let seam = body
        .edges()
        .max_by(|a, b| tall(a).total_cmp(&tall(b)))
        .unwrap();
    let EdgeShape::Curve { interval, .. } = seam.shape() else {
        panic!("the seam is a curve")
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at: Vec<f64> = (1..parts)
        .map(|k| lo + (hi - lo) * f64::from(k) / f64::from(parts))
        .collect();
    let doc = Document::default();
    let mut draft = body.clone().into_draft();
    draft.split_edge_at(seam.id(), &at).unwrap();
    let cut = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert_eq!(cut.edges().count(), body.edges().count() + at.len());
    cut
}

#[test]
fn a_seam_in_many_pieces_costs_no_more_by_the_piece_than_its_pieces() {
    let body = coil(round(), 7.0);
    let work = [1, 8, 32].map(|parts| {
        let (e, work) = volume(&seam_cut(&body, parts), WIDTH);
        assert_reached(&e, wire(7.0), &format!("{parts} pieces"));
        work
    });
    println!("work with the seam in 1, 8 and 32 pieces: {work:?}");
    // The same more for each piece, a little over for rounding up.
    let (first, then) = (work[1] - work[0], work[2] - work[1]);
    assert!(7 * then <= 24 * first + 7 * 24 * 8, "{work:?}");
}

#[test]
fn a_width_under_the_net_s_own_gap_ends_at_once() {
    // A radial law: the wall is still read by its net.
    let doc = Document::default();
    let region = Region::new(round(), Vec::new(), doc.resolution()).unwrap();
    let upright = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let helix = Helix {
        pitch: 3.0,
        turns: 2.0,
        law: &[(0.0, 0.0), (1.0, 0.0), (2.0, 5.0)],
    };
    let cx = &mut PlainCx::new();
    let made = sweep_helix(
        &region,
        &upright,
        Point3::ORIGIN,
        Vec3::Z,
        &helix,
        &mut cx.cx(&doc),
    );
    let body = made.unwrap().body;
    let (e, _) = volume(&body, WIDTH);
    assert_eq!(e.settle, Settle::Floor, "{e:?}");
    // The cells were split to their cap of 131,072.
    assert!(e.cells < 60_000, "{e:?}");
    // One turn at 40, one from 40 to 45: the middle of the way out counts.
    let truth = PI * 0.25 * 2.0 * PI * (40.0 + 42.5);
    assert_holds(&e, truth, "a coil that widens");
}

#[test]
fn the_budget_and_the_stop_end_it_as_themselves() {
    let body = coil(
        polygon(&[(39.5, -0.5), (40.5, -0.5), (40.5, 0.5), (39.5, 0.5)]),
        1.0,
    );
    let (whole, used) = volume(&body, WIDTH);
    let run = |units: u64, stop: &Stop| {
        let mut budget = Budget::new(units);
        enclose_volume(&body, WIDTH, &mut budget, stop)
    };
    assert_eq!(run(used, &Stop::new()).unwrap(), whole);
    for units in [used - 1, used / 2, 1] {
        let short = run(units, &Stop::new());
        assert!(
            matches!(short, Err(MassError::Exhausted { .. })),
            "{units}: {short:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(run(used, &stop), Err(MassError::Cancelled)));
}
