// Written for solidcorex. Apache-2.0.
//! `pick_first` against closed forms and against `pick`: on every ray it is the first of `pick`'s
//! faces, the same bits and the same face of a tie; it searches fewer faces of walls behind one
//! another; and a face that cannot be decided refuses it only where the ray enters it by the first
//! hit.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::common::{self, Builder};

use scx_bodyq::{BodyqError, BodyqRefusal, BodyqUnsupported, RayPicked, pick, pick_first};
use scx_brep::{Brep, Document, Entity, EntityKind, Vertex};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

const EPS: f64 = 1e-9;
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

type First = Result<Option<RayPicked>, BodyqError>;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The faces `pick` finds and the first face, each with the work it took.
fn both(
    b: &Brep,
    [ox, oy, oz]: [f64; 3],
    [dx, dy, dz]: [f64; 3],
    aperture: f64,
) -> [(First, u64); 2] {
    let (o, d) = (Point3::new(ox, oy, oz), Vec3::new(dx, dy, dz));
    let stop = Stop::new();
    let mut all = Budget::unlimited();
    let faces = pick(b, o, d, EntityKind::Face, mm(aperture), &mut all, &stop);
    let mut one = Budget::unlimited();
    let first = pick_first(b, o, d, mm(aperture), &mut one, &stop);
    [
        (faces.map(|h| h.first().copied()), all.used()),
        (first, one.used()),
    ]
}

/// The first face, checked to be the first `pick` finds, to the bit.
fn first(b: &Brep, o: [f64; 3], d: [f64; 3], aperture: f64) -> Option<RayPicked> {
    let [(all, _), (one, _)] = both(b, o, d, aperture);
    let (all, one) = (all.unwrap(), one.unwrap());
    let bits = |h: &RayPicked| {
        let place = [h.depth, h.distance, h.at.x, h.at.y, h.at.z];
        (h.entity, place.map(f64::to_bits))
    };
    assert_eq!(
        one.as_ref().map(bits),
        all.as_ref().map(bits),
        "{o:?} {d:?} {aperture}: {one:?}, pick {all:?}"
    );
    one
}

/// The first face is met at `depth`, `distance` off the ray.
fn met(h: Option<RayPicked>, depth: f64, distance: f64) -> Entity {
    let h = h.unwrap();
    assert!((h.depth - depth).abs() < EPS, "{h:?}, not {depth}");
    assert!((h.distance - distance).abs() < EPS, "{h:?}, not {distance}");
    h.entity
}

/// `n` unit cubes along x, one every 2.
fn row(n: u32) -> Brep {
    let mut b = Builder::new();
    for i in 0..n {
        if i > 0 {
            b.new_solid();
        }
        b.cube([2.0 * f64::from(i), 0.0, 0.0]);
    }
    b.finish()
}

/// A 4 by 3 by 2.5 block: into it, out of it from inside and from a face, past it and away from
/// it, down one of its walls, and through an edge and a vertex, where faces tie.
#[test]
fn the_first_face_of_a_block_is_at_its_closed_form() {
    let made = block(&world(), [mm(4.0), mm(3.0), mm(2.5)], &Document::default()).unwrap();
    let (b, faces) = (&made.body, &made.faces);
    let (bottom, top) = (Entity::Face(faces.bottom), Entity::Face(faces.top));
    let up = first(b, [1.0, 0.7, -2.0], Z, 0.0);
    assert_eq!(met(up, 2.0, 0.0), bottom);
    let inside = first(b, [1.0, 0.7, 0.5], Z, 0.0);
    assert_eq!(met(inside, 2.0, 0.0), top);
    assert_eq!(met(first(b, [1.0, 0.7, 0.0], Z, 0.0), 0.0, 0.0), bottom);
    assert!(first(b, [1.0, 0.7, -2.0], [0.0, 0.0, -1.0], 0.0).is_none());
    assert!(first(b, [5.0, 0.7, -2.0], Z, 0.0).is_none());
    // The ray lies along the wall x = 0, which has no hit.
    let down = first(b, [0.0, 0.7, 3.5], [0.0, 0.0, -1.0], 0.0);
    assert_eq!(met(down, 1.0, 0.0), top);
    let edge = first(b, [-1.0, 0.7, -1.0], [1.0, 0.0, 1.0], 0.0);
    met(edge, 2f64.sqrt(), 0.0);
    let vertex = first(b, [-1.0; 3], [1.0; 3], 0.0);
    met(vertex, 3f64.sqrt(), 0.0);
}

/// Seven cubes in a row have fourteen walls across the ray. The first alone is searched: a
/// fourteenth of the work of `pick`, where each wall takes the same. From inside the third cube
/// the first is that cube's far wall.
#[test]
fn of_walls_behind_one_another_only_the_first_is_searched() {
    let b = row(7);
    let o = [-1.5, 0.4, 0.3];
    met(first(&b, o, X, 0.0), 1.5, 0.0);
    met(first(&b, [4.4, 0.4, 0.3], X, 0.0), 0.6, 0.0);
    let [(_, all), (_, one)] = both(&b, o, X, 0.0);
    assert!(one > 0 && all == 14 * one, "pick {all}, pick_first {one}");
}

/// Along the row's top, in its plane; and within an aperture of its side, 0.2 off, where the walls
/// across and the side tie at the first corner's depth.
#[test]
fn the_first_face_of_a_row_along_the_ray_is_its_first_wall() {
    let b = row(3);
    met(first(&b, [-1.5, 0.4, 1.0], X, 0.0), 1.5, 0.0);
    assert!(first(&b, [-1.5, 1.2, 0.3], X, 0.1).is_none());
    met(first(&b, [-1.5, 1.2, 0.3], X, 0.25), 1.5, 0.2);
}

/// Within an aperture of a round: a ball of radius 2 grazed 0.05 off, and a cylinder's wall from
/// its axis, as near all along and first met where the cap is.
#[test]
fn a_round_within_the_aperture_is_met_at_its_nearest_approach() {
    let doc = Document::default();
    let ball = sphere(&world(), mm(2.0), &doc).unwrap().body;
    assert!(first(&ball, [-6.0, 2.05, 0.0], X, 0.04).is_none());
    let h = first(&ball, [-6.0, 2.05, 0.0], X, 0.06).unwrap();
    assert!((h.depth - 6.0).abs() < 1e-6 && (h.distance - 0.05).abs() < EPS);
    let tube = cylinder(&world(), mm(1.5), mm(4.0), &doc).unwrap().body;
    met(first(&tube, [0.0, 0.0, -2.0], Z, 0.0), 2.0, 0.0);
    first(&tube, [0.0, 0.0, -2.0], Z, 1.6).unwrap();
}

/// The same rounds written as NURBS faces, crossed 0.9 off their middles, and a block so written.
#[test]
fn a_freeform_wall_is_met_first_at_its_closed_form() {
    let doc = Document::default();
    let size = [mm(4.0), mm(3.0), mm(2.5)];
    for (made, o, depth) in [
        (
            cylinder(&world(), mm(1.5), mm(4.0), &doc).unwrap().body,
            [-6.0, 0.9, 1.3],
            4.8,
        ),
        (
            sphere(&world(), mm(1.5), &doc).unwrap().body,
            [-6.0, 0.9, 0.0],
            4.8,
        ),
        (
            block(&world(), size, &doc).unwrap().body,
            [-6.0, 0.9, 1.3],
            6.0,
        ),
    ] {
        let h = first(&common::nurbs_twin(&made), o, X, 0.0).unwrap();
        assert!((h.depth - depth).abs() < 1e-7, "{h:?}, not {depth}");
    }
}

/// Every primitive, in the world frame, turned and far out, from 26 sides, at its middle and at
/// each of its vertices, with no aperture and with one: many of the rays run along faces and
/// edges, and many hits tie.
#[test]
fn the_first_face_is_the_first_of_pick_from_every_side() {
    let steps = [-1.0, 0.0, 1.0];
    let (mut met, mut missed) = (0, 0);
    for (_, b, _) in common::primitives() {
        let mut at: Vec<Point3> = b.vertices().map(Vertex::point).collect();
        at.push(b.bounding_box().unwrap().mid());
        for q in at {
            for i in 0..27 {
                let d = [steps[i / 9], steps[i / 3 % 3], steps[i % 3]];
                if i == 13 {
                    continue;
                }
                let o = [q.x - 6.0 * d[0], q.y - 6.0 * d[1], q.z - 6.0 * d[2]];
                for aperture in [0.0, 0.1] {
                    if first(&b, o, d, aperture).is_some() {
                        met += 1;
                    } else {
                        missed += 1;
                    }
                }
            }
        }
    }
    assert!(met > 0 && missed > 0, "met {met}, missed {missed}");
}

/// A block at the origin and far out, met by rays in and beside the planes of its walls that lean
/// off them by nothing, by a hair or by less than a coordinate can show, from past the top, from
/// the top and from inside: where a box is entered is then a small difference over a small slope,
/// and rounds most.
#[test]
fn a_ray_that_all_but_runs_along_a_wall_meets_the_first_of_pick() {
    for far in [0.0, 1e6, 1e9] {
        let frame = Frame::new(Point3::new(far, -far, far), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [mm(4.0), mm(3.0), mm(2.5)], &Document::default()).unwrap();
        let top = Entity::Face(made.faces.top);
        for lean in [0.0, 5e-324, 1e-17, 1e-9, 1e-5] {
            for lean in [lean, -lean] {
                for x in [0.0, 1e-6, 2.0, 4.0] {
                    for z in [0.5, 2.5, 3.5] {
                        let o = [far + x, 0.7 - far, far + z];
                        for aperture in [0.0, 0.1] {
                            first(&made.body, o, [lean, 0.0, -1.0], aperture);
                            first(&made.body, o, [1.0, lean, lean], aperture);
                        }
                    }
                }
                let down = [far + 2.0, 0.7 - far, far + 3.5];
                let h = first(&made.body, down, [lean, 0.0, -1.0], 0.0).unwrap();
                assert_eq!(h.entity, top);
                assert!((h.depth - 1.0).abs() < 1e-6, "{h:?}");
            }
        }
    }
}

/// A ball of radius 1.5 written as a NURBS face, grazed over its pole, is undecided. A cube stands
/// before it from one side and past it from the other: `pick` refuses both rays, and `pick_first`
/// only the one that comes to the ball first.
#[test]
fn an_undecided_face_refuses_only_where_it_is_entered_by_the_first_hit() {
    let ball = sphere(&world(), mm(1.5), &Document::default())
        .unwrap()
        .body;
    let ball = common::nurbs_twin(&ball);
    let at = Entity::Face(ball.faces().next().unwrap().id());
    let mut b = Builder::extend(&ball);
    b.new_solid();
    b.cube([-4.0, -0.5, 1.0]);
    let b = b.finish();
    let undecided: First = Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
        at,
    }));

    let [(all, _), (one, _)] = both(&b, [-6.0, 0.0, 1.5], X, 0.0);
    assert_eq!(all, undecided);
    assert_ne!(met(one.unwrap(), 2.0, 0.0), at);

    let [(all, _), (one, _)] = both(&b, [6.0, 0.0, 1.5], [-1.0, 0.0, 0.0], 0.0);
    assert_eq!(all, undecided);
    assert_eq!(one, undecided);
}

/// What `pick` refuses is refused alike, and a budget one unit short or a stop ends the search.
#[test]
fn bad_requests_short_budgets_and_stops_are_refused() {
    let b = row(2);
    let o = [-1.5, 0.4, 0.3];
    for (o, d, aperture, why) in [
        ([f64::NAN, 0.4, 0.3], X, 0.0, BodyqRefusal::NotFinite),
        (o, [0.0; 3], 0.0, BodyqRefusal::NoDirection),
        (o, X, -1.0, BodyqRefusal::Tolerance),
        (o, X, f64::INFINITY, BodyqRefusal::Tolerance),
    ] {
        let [(all, _), (one, _)] = both(&b, o, d, aperture);
        assert_eq!(one, Err(BodyqError::Refused(why)));
        assert_eq!(one, all);
    }
    let [_, (_, work)] = both(&b, o, X, 0.0);
    let run = |limit: u64, stop: &Stop| {
        let o = Point3::new(o[0], o[1], o[2]);
        pick_first(&b, o, Vec3::X, mm(0.0), &mut Budget::new(limit), stop)
    };
    let short = run(work - 1, &Stop::new());
    assert_eq!(short, Err(BodyqError::Exhausted { limit: work - 1 }));
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(work, &stop), Err(BodyqError::Cancelled));
}
