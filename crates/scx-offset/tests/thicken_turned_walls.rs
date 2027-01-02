// Written for solidcorex. Apache-2.0.
//! `thicken` of upright flat walls in a row that turn a little from one to the next, their tops
//! level or falling (row PF12151, issue #2685).
//!
//! Each wall's part of the solid is the wall slid along its normal, up to the plane it meets its
//! neighbour's part in. So the volume is an integral by hand: at the distance `y` from the sheet a
//! wall of length `l` runs from `-y tan(a / 2)` to `l + y tan(b / 2)`, `a` and `b` being the turns
//! at its two ends, and its top goes on in its own line.
//!
//! Where two tops rise differently away from their corner, the top faces cross that plane at two
//! heights, `y tan(a / 2)` times the difference of the two slopes apart. Closer than the resolution
//! they are one point; from exactly it on a triangle lies between the two top faces, one on each
//! side of the sheet that is thickened.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::sheet;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

/// Turns in degrees, from far under to far over the ones where the two heights part by the
/// resolution. The first two are under the angle a line and its two planes were solved at.
const TURNS: [f64; 14] = [
    0.001, 0.005, 0.01, 0.1, 0.15, 0.2, 0.26, 0.3, 0.5, 0.52, 0.53, 1.0, 2.0, 5.0,
];

/// How far to the right of the way along the walls, and how far to the left.
const SIDES: [[f64; 2]; 5] = [[0.4, 0.4], [0.8, 0.0], [0.0, 0.8], [0.7, 0.1], [0.05, 0.75]];

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Where the walls stand: the first at `at`, running along `x`, up along `z`.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    x: Vec3,
    z: Vec3,
}

const HOME: Place = Place {
    at: Point3::new(0.0, 0.0, 0.0),
    x: Vec3::new(1.0, 0.0, 0.0),
    z: Vec3::new(0.0, 0.0, 1.0),
};

/// Walls in a row: each one's length and the heights of its top at its two ends, and the turn to
/// the left, in degrees, between each and the next.
struct Walls {
    walls: Vec<(f64, [f64; 2])>,
    turns: Vec<f64>,
}

impl Walls {
    /// The walls 56 and 52 long.
    fn two(tops: [[f64; 2]; 2], turn: f64) -> Self {
        Self {
            walls: vec![(56.0, tops[0]), (52.0, tops[1])],
            turns: vec![turn],
        }
    }

    fn scaled(mut self, k: f64) -> Self {
        for (l, [a, b]) in &mut self.walls {
            (*l, *a, *b) = (*l * k, *a * k, *b * k);
        }
        self
    }

    fn body(&self, on: Place) -> Brep {
        let doc = Document::default();
        let side = on.z.cross(on.x);
        let (mut from, mut way) = (on.at, 0.0);
        let mut parts = Vec::new();
        for (i, &(l, [a, b])) in self.walls.iter().enumerate() {
            if i > 0 {
                way += self.turns[i - 1].to_radians();
            }
            let along = on.x * cos(way) + side * sin(way);
            let mut p = vec![[0.0, 0.0], [l, 0.0]];
            if b > 0.0 {
                p.push([l, b]);
            }
            p.push([0.0, a]);
            let p: Vec<_> = p.into_iter().map(|[x, y]| Point2::new(x, y)).collect();
            let edges = (0..p.len())
                .map(|k| Segment::line(p[k], p[(k + 1) % p.len()]))
                .collect();
            let region = Region::new(edges, vec![], doc.resolution()).unwrap();
            // the normal is to the right of the way
            let frame = Frame::new(from, along.cross(on.z), along).unwrap();
            parts.push(with_cx(|cx| sheet(&[region], &frame, cx)).unwrap().body);
            from += along * l;
        }
        let parts: Vec<&Brep> = parts.iter().collect();
        with_cx(|cx| stitch(&parts, Want::Sheets, cx))
            .unwrap()
            .done
            .body
    }

    /// The volume by hand, from `low` to `high` to the right of the way (module docs).
    fn volume(&self, low: f64, high: f64) -> f64 {
        let half = |i: usize| self.turns.get(i).map_or(0.0, |a| tan(a.to_radians() / 2.0));
        let mut sum = 0.0;
        for (i, &(l, [a, b])) in self.walls.iter().enumerate() {
            let (first, last) = (if i > 0 { half(i - 1) } else { 0.0 }, half(i));
            // a square in `y`, so Simpson's rule is exact
            let area = |y: f64| {
                let (from, to) = (-y * first, l + y * last);
                a * (to - from) + (b - a) / l * (to * to - from * from) / 2.0
            };
            sum += (high - low) / 6.0 * (area(low) + 4.0 * area((low + high) / 2.0) + area(high));
        }
        sum
    }
}

/// The walls thickened to each of [`SIDES`] times `k` are sound solids of the volume by hand.
/// Returns how many faces each has.
#[track_caller]
fn held(name: &str, walls: &Walls, on: Place, k: f64) -> [usize; 5] {
    held_as(name, walls, &walls.body(on), k)
}

/// As [`held`], of `body`, a sheet of the walls.
#[track_caller]
fn held_as(name: &str, walls: &Walls, body: &Brep, k: f64) -> [usize; 5] {
    SIDES.map(|[right, left]| {
        let mm = |x: f64| Length::from_mm(x * k);
        let how = Thicken::Both {
            out: mm(right),
            inside: mm(left),
        };
        let name = format!("{name}, {right} right and {left} left");
        let made = with_cx(|cx| thicken(body, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
            .body;
        let checked = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(
            checked.class == Class::Solid
                && checked.list.is_empty()
                && checked.undecided.is_empty(),
            "{name}: {checked:?}"
        );
        let got = with_cx(|cx| {
            volume(
                &made,
                RelAccuracy::new(1e-12).unwrap(),
                cx.scratch,
                &mut Budget::unlimited(),
                cx.stop,
            )
        })
        .unwrap()
        .value;
        let want = walls.volume(-left * k, right * k);
        // rounding, and where two points are one the resolution over the strip beside them
        let within = 1e-10 * want + 1e-7 * k;
        assert!((got - want).abs() <= within, "{name}: {got} for {want}");
        made.faces().len()
    })
}

/// Falling to the turn and rising after it, falling all along, a ridge, level, and falling to a
/// point at the far end.
const TOPS: [[[f64; 2]; 2]; 5] = [
    [[28.0, 18.0], [18.0, 27.0]],
    [[28.0, 18.0], [18.0, 9.0]],
    [[10.0, 18.0], [18.0, 9.0]],
    [[20.0, 20.0], [20.0, 20.0]],
    [[28.0, 18.0], [18.0, 0.0]],
];

#[test]
fn two_walls_that_turn_a_little_thicken_to_either_side_and_to_both() {
    for tops in TOPS {
        for turn in TURNS {
            for turn in [turn, -turn] {
                let name = format!("{tops:?} turned {turn}");
                held(&name, &Walls::two(tops, turn), HOME, 1.0);
            }
        }
    }
}

/// Away from the corner the tops rise by 5 / 28 and by 9 / 52, so the two heights part by the
/// resolution at 0.52 degrees for a strip 0.4 wide and at 0.26 for one of 0.8.
#[test]
fn a_triangle_stands_between_two_tops_only_where_they_part_by_the_resolution() {
    let walls = |turn| Walls::two(TOPS[0], turn);
    let faces = |turn: f64| held(&format!("turned {turn}"), &walls(turn), HOME, 1.0);
    // two faces on each side, two tops, two ends and one bottom
    assert_eq!(faces(0.2), [9; 5]);
    // to one side by 0.8, 0.7 or 0.75
    assert_eq!(faces(0.4), [9, 10, 10, 10, 10]);
    // to both sides; 0.1 and 0.05 reach the resolution at 2.1 and 4.1
    assert_eq!(faces(1.0), [11, 10, 10, 10, 10]);
    assert_eq!(faces(3.0), [11, 10, 10, 11, 10]);
    assert_eq!(faces(5.0), [11, 10, 10, 11, 11]);
}

/// Exactly the resolution between the two heights stays, and only what is less becomes one point,
/// however steep the tops: one top level, the other rising by `rise` for each unit along it.
#[test]
fn two_heights_become_one_point_only_when_they_are_closer_than_the_resolution() {
    for rise in [1.0, 0.5] {
        for (apart, two) in [
            (0.000_009_9, false),
            // less than the resolution by under a thousandth of it, which is no rounding here
            (0.000_009_990_3, false),
            (0.000_009_999, false),
            (0.000_01, true),
            (0.000_010_5, true),
            (0.000_012, true),
            (0.000_012_2, true),
        ] {
            for side in [1.0, -1.0] {
                let turn = side * 2.0 * atan(apart / (0.8 * rise)).to_degrees();
                let walls = Walls::two([[18.0; 2], [18.0, 18.0 + 52.0 * rise]], turn);
                let sheet = walls.body(HOME);
                for (kind, sheet) in [("planes", &sheet), ("nets", &on_nets(&sheet))] {
                    for (how, low, high) in [
                        (Thicken::Out(Length::from_mm(0.8)), 0.0, 0.8),
                        (Thicken::In(Length::from_mm(0.8)), -0.8, 0.0),
                    ] {
                        let name = format!("{rise}, {apart} apart, side {side}, {kind}, {how:?}");
                        let made = with_cx(|cx| thicken(sheet, how, Join::Extend, cx))
                            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                            .body;
                        let counts = [
                            made.faces().len(),
                            made.edges().len(),
                            made.vertices().len(),
                        ];
                        let want = if two { [10, 21, 13] } else { [9, 19, 12] };
                        assert_eq!(counts, want, "{name}");
                        let heights: Vec<f64> = made
                            .vertices()
                            .map(scx_brep::Vertex::point)
                            .filter(|p| p.z > 17.9 && p.z < 18.1 && (p.x - 56.0).abs() < 1.0)
                            .filter(|p| p.y.abs() > 0.4)
                            .map(|p| p.z)
                            .collect();
                        assert_eq!(heights.len(), if two { 2 } else { 1 }, "{name}");
                        match heights[..] {
                            [a, b] => {
                                assert!(((a - b).abs() - apart).abs() < 1e-12, "{name}: {a} {b}");
                            }
                            // between the two, about as near to the one top as to the other
                            [a] => {
                                let part = (a - 18.0).abs() / apart;
                                assert!(part > 0.3 && part < 0.7, "{name}: {a}");
                            }
                            _ => {}
                        }
                        let got = with_cx(|cx| {
                            let mut budget = Budget::unlimited();
                            let to = RelAccuracy::new(1e-12).unwrap();
                            volume(&made, to, cx.scratch, &mut budget, cx.stop)
                        });
                        let by_hand = walls.volume(low, high);
                        assert!((got.unwrap().value - by_hand).abs() < 1e-6, "{name}");
                    }
                }
            }
        }
    }
}

/// `v` turned by `by` radians about (1, 2, 3).
fn turned(v: Vec3, by: f64) -> Vec3 {
    let axis = Vec3::new(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
    v * cos(by) + axis.cross(v) * sin(by) + axis * (axis.dot(v) * (1.0 - cos(by)))
}

/// Walls with one top level and the other rising by `rise`, turned so that the two heights are `apart`
/// once they are thickened by `thick` to the right.
fn walls_with_heights(apart: f64, rise: f64, thick: f64, side: f64, on: Place) -> Brep {
    let turn = side * 2.0 * atan(apart / (thick * rise)).to_degrees();
    Walls::two([[18.0; 2], [18.0, 18.0 + 52.0 * rise]], turn).body(on)
}

/// The faces of [`walls_with_heights`] so thickened.
fn faces_with_heights(apart: f64, rise: f64, thick: f64, side: f64, on: Place) -> usize {
    faces_of(&walls_with_heights(apart, rise, thick, side, on), thick)
}

fn faces_of(walls: &Brep, thick: f64) -> usize {
    let how = Thicken::Out(Length::from_mm(thick));
    let made = with_cx(|cx| thicken(walls, how, Join::Extend, cx));
    made.unwrap_or_else(|e| panic!("{thick} thick: {e:?}"))
        .body
        .faces()
        .len()
}

/// Exactly the resolution stays with gentle tops too, whose walls turn so little that the crease's
/// own place is rounded, and wherever the part stands: the corner itself, or its offset, may lie at
/// zero, while the walls it is made from reach 56 away.
#[test]
fn heights_exactly_the_resolution_apart_stay_two_wherever_the_part_stands() {
    for by in [0.0, 0.83, 1.22, 2.1, 3.8, 4.2] {
        let turned = |v| turned(v, by);
        for rise in [0.05, 0.3, 1.0] {
            for thick in [0.8, 0.75, 0.7, 0.4] {
                let corner = Vec3::new(56.0, 0.0, 18.0);
                let offset = Vec3::new(56.0, -thick, 18.0);
                for (at, what) in [
                    (Vec3::ZERO, "home"),
                    (corner, "corner at zero"),
                    (offset, "offset at zero"),
                ] {
                    let on = Place {
                        at: HOME.at - turned(at),
                        x: turned(HOME.x),
                        z: turned(HOME.z),
                    };
                    for side in [1.0, -1.0] {
                        let faces = faces_with_heights(0.000_01, rise, thick, side, on);
                        assert_eq!(faces, 10, "{what}, {by}, {rise}, {thick} thick, {side}");
                    }
                }
            }
        }
    }
}

/// Near zero as elsewhere, what is less than the resolution by more than rounding goes.
#[test]
fn heights_just_under_the_resolution_become_one_wherever_the_part_stands() {
    for at in [[0.0; 3], [-56.0, 0.0, -18.0], [-56.0, 0.8, -18.0]] {
        let on = Place {
            at: Point3::new(at[0], at[1], at[2]),
            ..HOME
        };
        for side in [1.0, -1.0] {
            let faces = [0.000_009_990_3, 0.000_009_999, 0.000_01, 0.000_010_001]
                .map(|apart| faces_with_heights(apart, 0.05, 0.8, side, on));
            assert_eq!(faces, [9, 9, 10, 10], "at {at:?}, {side}");
        }
    }
}

/// So too 100 m out on every axis, where a coordinate's last digit is 1.5e-11: the crease's image is
/// the crease moved, not the meet of two planes that turn by a thousandth of a radian.
#[test]
fn heights_the_resolution_apart_stay_two_far_from_zero() {
    for by in [0.0, 0.83, 1.22, 2.1, 3.8, 4.2] {
        let on = Place {
            at: Point3::new(100_000.0, -100_000.0, 100_000.0),
            x: turned(HOME.x, by),
            z: turned(HOME.z, by),
        };
        // the last two at 0.8 thick turn by a little more and a little less than 1e-4 radians
        for rise in [0.05, 0.16, 0.24, 0.4, 0.249, 0.251] {
            for thick in [0.8, 0.4] {
                for side in [1.0, -1.0] {
                    let of = [0.000_010_01, 0.000_01, 0.000_009_98]
                        .map(|apart| walls_with_heights(apart, rise, thick, side, on));
                    let name = format!("{by}, {rise}, {thick} thick, {side}");
                    let faces = of.each_ref().map(|b| faces_of(b, thick));
                    assert_eq!(faces, [10, 10, 9], "{name}");
                    let nets = of.each_ref().map(|b| faces_of(&on_nets(b), thick));
                    assert_eq!(nets, [10, 10, 9], "{name}, on nets");
                }
            }
        }
    }
}

/// Two walls that turn by `turn` radians on a floor, each of the three moved by its `off` along its
/// normal before they are sewn, so that the creases and the corner lie as far off its plane.
fn cornered(turn: f64, off: [f64; 3]) -> Brep {
    let (x, up) = (HOME.x, HOME.z);
    let side = up.cross(x);
    let along = x * cos(turn) + side * sin(turn);
    let at = Point2::new;
    let on = |v: Vec3| at(v.dot(x), v.dot(side));
    let left = up.cross(along);
    // each: the normal, the frame's x and the outline; a wall's own y runs down
    let wall = |way: Vec3| {
        let outline = vec![at(0.0, -20.0), at(30.0, -20.0), at(30.0, 0.0), at(0.0, 0.0)];
        (up.cross(way), way, outline)
    };
    let floor = vec![
        at(0.0, 0.0),
        on(along * 30.0),
        on(along * 30.0 + left * 25.0),
        at(-30.0, 25.0),
        at(-30.0, 0.0),
    ];
    let outlines = [wall(x * -1.0), wall(along), (up, x, floor)];
    let parts: Vec<Brep> = outlines
        .into_iter()
        .zip(off)
        .map(|((normal, way, p), off)| {
            let edges = (0..p.len())
                .map(|k| Segment::line(p[k], p[(k + 1) % p.len()]))
                .collect();
            let region = Region::new(edges, vec![], Document::default().resolution()).unwrap();
            let frame = Frame::new(HOME.at + normal * off, normal, way).unwrap();
            with_cx(|cx| sheet(&[region], &frame, cx)).unwrap().body
        })
        .collect();
    let parts: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&parts, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// A crease sewn over a gap says less about the meet than the planes it lies off: there the planes
/// are solved. Moved as it is, it would miss the creases to the floor.
#[test]
fn walls_sewn_over_a_gap_to_a_floor_thicken_at_every_turn() {
    for turn in [0.001, 0.01, 0.1, -0.001, -0.1] {
        for off in [[0.0; 3], [3e-6, -3e-6, 3e-6], [-3e-6, -3e-6, -3e-6]] {
            let body = cornered(turn, off);
            assert_eq!(body.faces().len(), 3);
            for (out, inside) in [(0.8, 0.0), (0.0, 0.8), (0.4, 0.4)] {
                let name = format!("turned {turn}, moved {off:?}, {out} out and {inside} in");
                let how = Thicken::Both {
                    out: Length::from_mm(out),
                    inside: Length::from_mm(inside),
                };
                let made = with_cx(|cx| thicken(&body, how, Join::Extend, cx))
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .body;
                let checked = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                assert!(
                    checked.class == Class::Solid
                        && checked.list.is_empty()
                        && checked.undecided.is_empty(),
                    "{name}: {checked:?}"
                );
                // two layers of three, an end at each side, the back, and one top along both walls
                assert_eq!(made.faces().len(), 10, "{name}");
            }
        }
    }
}

/// A layer the resolution from the sheet keeps its own vertex at the corner, beside the sheet's; a
/// layer that is nearer shares the one.
#[test]
fn a_layer_exactly_the_resolution_off_keeps_the_sheets_own_corner() {
    let walls = Walls::two(TOPS[0], 2.0);
    let vertices = |inside: f64| {
        let how = Thicken::Both {
            out: Length::from_mm(0.8),
            inside: Length::from_mm(inside),
        };
        let made = with_cx(|cx| thicken(&walls.body(HOME), how, Join::Extend, cx)).unwrap();
        made.body.vertices().len()
    };
    assert_eq!(vertices(0.000_01), vertices(0.1));
    assert_eq!(vertices(0.000_009_995) + 1, vertices(0.1));
}

/// The cost of a row of tops that slope differently stays far below the square of its length. It is more than
/// in proportion: the check that no two faces of the result cross is in it.
#[test]
fn a_long_row_of_tops_does_not_cost_its_square() {
    let work = |n: usize| {
        let walls = Walls {
            walls: (0..n)
                .map(|i| (5.0, if i % 2 == 0 { [5.0, 6.0] } else { [6.0, 5.0] }))
                .collect(),
            turns: (1..n)
                .map(|i| if i % 2 == 0 { 0.3 } else { -0.2 })
                .collect(),
        };
        let how = Thicken::Out(Length::from_mm(0.8));
        with_cx(|cx| thicken(&walls.body(HOME), how, Join::Extend, cx))
            .unwrap()
            .report
            .work
    };
    let (short, long) = (work(8), work(64));
    assert!(long < 20 * short, "{short} for 8 walls, {long} for 64");
}

#[test]
fn three_walls_in_a_row_thicken_with_both_turns() {
    for turn in [0.001, 0.15, 0.3, 0.5, 2.0, 5.0] {
        for next in [turn, -turn] {
            let walls = Walls {
                walls: vec![
                    (56.0, [28.0, 18.0]),
                    (52.0, [18.0, 9.0]),
                    (47.0, [9.0, 15.0]),
                ],
                turns: vec![turn, next],
            };
            held(&format!("turned {turn} and {next}"), &walls, HOME, 1.0);
        }
    }
}

#[test]
fn turned_walls_thicken_wherever_they_stand_and_at_every_size() {
    let x = Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0);
    let z = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let at = Point3::new(13.0, -7.0, 5.0);
    for turn in [0.01, 0.15, 0.3, 0.5, 2.0] {
        for (k, on) in [
            (1.0, Place { at, x, z }),
            (0.01, Place { at, x, z }),
            (1000.0, Place { at, x, z }),
        ] {
            let walls = Walls::two(TOPS[0], turn).scaled(k);
            held(&format!("{k} times, turned {turn}"), &walls, on, k);
        }
    }
}

/// `b` with each face on a net of its plane, one degree up.
fn on_nets(b: &Brep) -> Brep {
    let mut d = b.clone().into_draft();
    for f in b.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let net = net
            .elevate(ParamAxis::U, 1)
            .and_then(|n| n.elevate(ParamAxis::V, 1))
            .unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    let made = d.finish_unoriented(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// The offset of a net ends where the net does, short of the meet on the outside of a turn.
#[test]
fn turned_walls_on_flat_nets_thicken_as_on_planes() {
    for tops in [TOPS[0], TOPS[3]] {
        for turn in [0.001, 0.15, 0.5, 2.0, 5.0, 60.0, -0.5, -60.0] {
            let walls = Walls::two(tops, turn);
            let name = format!("{tops:?} turned {turn}, on nets");
            let nets = on_nets(&walls.body(HOME));
            let faces = held(&name, &walls, HOME, 1.0);
            assert_eq!(held_as(&name, &walls, &nets, 1.0), faces, "{name}");
        }
    }
}
