// Written for solidcorex. Apache-2.0.
//! A sweep round a closed path that is cut at one corner alone, that corner next to an arc. It
//! starts and ends at that corner, whichever joint the path is given from: it is opened at a smooth
//! joint as well, and joined there again. Refused before (`CornerOnArc`, or a trim that does not
//! cut for a sheet).
//!
//! Truth, from no kernel code: a profile point `d` inside the path runs on the path moved `d`
//! square to itself, to where the two sides of a corner cross; one outside goes straight on
//! `d tan(turn / 2)` past it. A solid's plan is that length integrated over `d`. Each length is
//! written out below, path by path.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeSet;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, SweepFaces, sweep, sweep_open};
use scx_mass::{MassSpec, RelAccuracy, area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

/// A closed path in `z = 0`, its inside on the left.
struct Round {
    name: &'static str,
    pieces: Vec<Piece>,
    /// How long the path is moved `d` to its inside.
    moved: fn(f64) -> f64,
}

fn at(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn line(from: Point3, to: Point3) -> Piece {
    Piece::Line { from, to }
}

/// An arc to the left.
fn arc(centre: Point3, start: Point3, angle: f64) -> Piece {
    Piece::Arc {
        centre,
        axis: UnitVec3::Z,
        start,
        angle,
    }
}

/// A line of 10, half a turn of radius 5 and a quarter turn of radius 10 back to its start, where
/// the one corner is, of 90 degrees.
fn drop() -> Round {
    Round {
        name: "drop",
        pieces: vec![
            line(at(0.0, 0.0), at(10.0, 0.0)),
            arc(at(10.0, 5.0), at(10.0, 0.0), PI),
            arc(at(10.0, 0.0), at(10.0, 10.0), FRAC_PI_2),
        ],
        // inside, `y = d` meets the circle of radius `10 - d` about (10, 0)
        moved: |d| {
            let half = PI * (5.0 - d);
            if d <= 0.0 {
                (10.0 - d) + half + (10.0 - d) * FRAC_PI_2 - d
            } else {
                let r = 10.0 - d;
                (100.0 - 20.0 * d).sqrt() + half + r * (FRAC_PI_2 - fmath::asin(d / r))
            }
        },
    }
}

/// The leaf's half angles: its corner turns `180 - 2 * 40` degrees, its long arcs 60 and its tip 140.
const LEAF: [f64; 3] = [40.0, 60.0, 70.0];

/// The radius of the leaf's tip: its centre is on `y = 0`, on the spoke of a long arc's end.
fn tip() -> f64 {
    let [b, turn, _] = LEAF.map(f64::to_radians);
    20.0 - 20.0 * fmath::cos(b) / fmath::cos(turn - b)
}

/// Two arcs of radius 20 that mirror each other in `y = 0` and the arc between their far ends: the
/// two smooth joints are as far from the corner at the origin, whose runs meet on that plane.
fn leaf() -> Round {
    let [b, turn, half] = LEAF.map(f64::to_radians);
    let (sin, cos) = fmath::sin_cos(b);
    let (out, up) = fmath::sin_cos(turn - b);
    let (x, y) = (20.0 * (sin + out), 20.0 * (up - cos));
    let centre = 20.0 * sin + (20.0 - tip()) * out;
    Round {
        name: "leaf",
        pieces: vec![
            arc(at(20.0 * sin, 20.0 * cos), at(0.0, 0.0), turn),
            arc(at(centre, 0.0), at(x, -y), 2.0 * half),
            arc(at(20.0 * sin, -20.0 * cos), at(x, y), turn),
        ],
        moved: |d| {
            let [b, turn, half] = LEAF.map(f64::to_radians);
            let r = 20.0 - d;
            let end = 2.0 * half * (tip() - d);
            if d <= 0.0 {
                2.0 * r * turn + end - 2.0 * d * fmath::tan(FRAC_PI_2 - b)
            } else {
                2.0 * r * (turn - b + fmath::acos(20.0 * fmath::cos(b) / r)) + end
            }
        },
    }
}

/// Where the point's arc of radius 40 starts on its circle of radius 10, as an angle about the
/// origin, and its centre: 30 from the origin, and 40 from (-8, -10).
fn point_arc() -> (f64, [f64; 2]) {
    let from = fmath::atan2(10.0, 8.0) + fmath::acos(-(536.0 / 60.0) / 164.0_f64.sqrt());
    let (sin, cos) = fmath::sin_cos(from);
    (from, [-30.0 * cos, -30.0 * sin])
}

/// A circle of radius 10 with a point drawn out of it, to (-8, -10): a line of 8 along the tangent
/// at its foot, 276 degrees of the circle and an arc of radius 40 back, 9.26 long. Both smooth joints
/// lie near the corner.
fn pointed() -> Round {
    let (from, [x, y]) = point_arc();
    let (sin, cos) = fmath::sin_cos(from);
    let end = PI + fmath::asin((y + 10.0) / 40.0);
    Round {
        name: "pointed",
        pieces: vec![
            line(at(-8.0, -10.0), at(0.0, -10.0)),
            arc(at(0.0, 0.0), at(0.0, -10.0), from + FRAC_PI_2),
            arc(at(x, y), at(10.0 * cos, 10.0 * sin), end - from),
        ],
        // inside, `y = d - 10` meets the circle of radius `40 - d` about the arc's centre
        moved: |d| {
            let (from, [x, y]) = point_arc();
            let round = (10.0 - d) * (from + FRAC_PI_2);
            let r = 40.0 - d;
            if d <= 0.0 {
                let end = PI + fmath::asin((y + 10.0) / 40.0);
                // the path turns once all round
                let turn = 2.0 * PI - (end + FRAC_PI_2);
                8.0 + round + r * (end - from) - 2.0 * d * fmath::tan(0.5 * turn)
            } else {
                let up = y + 10.0 - d;
                let end = PI + fmath::asin(up / r);
                (r * r - up * up).sqrt() - x + round + r * (end - from)
            }
        },
    }
}

/// A quarter turn of radius 10, a line of 10 and one back to its start: a second corner, between the
/// lines, stays uncut inside a run.
fn kite() -> Round {
    Round {
        name: "kite",
        pieces: vec![
            arc(at(0.0, 0.0), at(10.0, 0.0), FRAC_PI_2),
            line(at(0.0, 10.0), at(-10.0, 10.0)),
            line(at(-10.0, 10.0), at(10.0, 0.0)),
        ],
        // the second line falls 1 in 2, `sqrt 20` from the origin and to `sqrt 180` before its foot
        moved: |d| {
            let fall = fmath::atan2(1.0, 2.0);
            let sharp = fmath::tan(0.5 * (PI - fall));
            let r = 10.0 - d;
            let lines = 10.0 + 180.0_f64.sqrt() - 2.0 * d * sharp;
            if d <= 0.0 {
                let out = -d * fmath::tan(0.5 * (FRAC_PI_2 + fall));
                lines + 80.0_f64.sqrt() + r * FRAC_PI_2 + 2.0 * out
            } else {
                let off = 20.0_f64.sqrt() + d;
                let on = (r * r - off * off).sqrt();
                lines + on + r * (FRAC_PI_2 + fall - fmath::atan2(off, on))
            }
        },
    }
}

/// Half a disc of radius 10: two corners, both cut.
fn half_disc() -> Round {
    Round {
        name: "half disc",
        pieces: vec![
            line(at(-10.0, 0.0), at(10.0, 0.0)),
            arc(at(0.0, 0.0), at(10.0, 0.0), PI),
        ],
        moved: |d| {
            let r = 10.0 - d;
            if d <= 0.0 {
                20.0 + PI * r - 4.0 * d
            } else {
                2.0 * (r * r - d * d).sqrt() + r * (PI - 2.0 * fmath::asin(d / r))
            }
        },
    }
}

/// Two lines of 10 and two half turns of radius 5: no corner.
fn slot() -> Round {
    Round {
        name: "slot",
        pieces: vec![
            line(at(0.0, 0.0), at(10.0, 0.0)),
            arc(at(10.0, 5.0), at(10.0, 0.0), PI),
            line(at(10.0, 10.0), at(0.0, 10.0)),
            arc(at(0.0, 5.0), at(0.0, 10.0), PI),
        ],
        moved: |d| 20.0 + 2.0 * PI * (5.0 - d),
    }
}

/// The integral of `f` over `[a, b]`, by Simpson's rule either side of the path, a kink.
fn integral(f: fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let over = |a: f64, b: f64| {
        let n = 400;
        let h = (b - a) / f64::from(n);
        let weight = |i: i32| match i {
            _ if i == 0 || i == n => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let sum: f64 = (0..=n).map(|i| weight(i) * f(a + h * f64::from(i))).sum();
        sum * h / 3.0
    };
    let path = 0.0_f64.clamp(a, b);
    over(a, path) + over(path, b)
}

/// `piece` the other way round.
fn reversed(piece: &Piece) -> Piece {
    match *piece {
        Piece::Line { from, to } => line(to, from),
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Piece::Arc {
            centre,
            axis: -axis,
            start: piece.end(),
            angle,
        },
        Piece::Helix { .. } => unreachable!("lines and arcs"),
    }
}

/// `piece` in two halves.
fn halves(piece: &Piece) -> [Piece; 2] {
    match *piece {
        Piece::Line { from, to } => {
            let middle = from + (to - from) * 0.5;
            [line(from, middle), line(middle, to)]
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let half = |start| Piece::Arc {
                centre,
                axis,
                start,
                angle: 0.5 * angle,
            };
            let first = half(start);
            [first, half(first.end())]
        }
        Piece::Helix { .. } => unreachable!("lines and arcs"),
    }
}

/// `pieces` from every joint and from the middle of every piece, both ways round, each with whether
/// the inside is on its left.
fn starts(pieces: &[Piece]) -> Vec<(String, Vec<Piece>, bool)> {
    let back: Vec<Piece> = pieces.iter().rev().map(reversed).collect();
    let mut out = Vec::new();
    for (round, left) in [(pieces, true), (&back[..], false)] {
        let way = if left { "left" } else { "right" };
        for k in 0..round.len() {
            let mut from = round.to_vec();
            from.rotate_left(k);
            let mut middle = from.clone();
            let [before, after] = halves(&from[0]);
            middle[0] = after;
            middle.push(before);
            out.push((format!("{way}, from piece {k}"), from, left));
            out.push((format!("{way}, from the middle of {k}"), middle, left));
        }
    }
    out
}

/// The plane square to the path at its start: `x` to the path's left, `y` up.
fn plane(pieces: &[Piece]) -> Frame {
    let way = pieces[0].tangents().unwrap().0.as_vec();
    Frame::new(pieces[0].start(), way, Vec3::Z.cross(way)).unwrap()
}

/// The body is whole by the full check and has no caps, each piece has its walls, and walls and
/// corners name every face.
#[track_caller]
fn whole(body: &Brep, faces: &SweepFaces, class: Class, pieces: usize, what: &str) {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, class, "{what}");
    assert!(faces.start.is_empty() && faces.end.is_empty(), "{what}");
    assert_eq!(faces.walls.len(), pieces, "{what}");
    let mut named: BTreeSet<FaceId> = BTreeSet::new();
    named.extend(
        faces
            .walls
            .iter()
            .flatten()
            .flatten()
            .flat_map(scx_make::Wall::faces),
    );
    for c in &faces.corners {
        named.extend(c.leads.iter().flatten().flatten().copied());
        named.extend(c.mitre.iter().copied());
    }
    let all: BTreeSet<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    assert_eq!(named, all, "{what}");
}

/// The bar from `a` to `b` to the inside, `height` high, round `round`: its volume from every start
/// and both ways round, and as many faces from each joint, and from the middle of each piece.
#[track_caller]
fn bar_is_whole(round: &Round, (a, b): (f64, f64), height: f64) {
    let want = height * integral(round.moved, a, b);
    let doc = Document::default();
    let mut counts = BTreeSet::new();
    for (start, pieces, left) in starts(&round.pieces) {
        let what = format!("{}, {a} to {b}, {start}", round.name);
        let (lo, hi) = if left { (a, b) } else { (-b, -a) };
        let q = Point2::new;
        let c = [q(lo, 0.0), q(hi, 0.0), q(hi, height), q(lo, height)];
        let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
        let bar = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let made = sweep(
            &bar,
            &plane(&pieces),
            &Path::new(&pieces, doc.resolution()).unwrap(),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}, volume {want}"));
        whole(&made.body, &made.faces, Class::Solid, pieces.len(), &what);
        let got = mass(
            &made.body,
            &MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .volume;
        assert!((got - want).abs() < 1e-8 * want, "{what}: {got} for {want}");
        counts.insert((pieces.len(), made.body.faces().len()));
    }
    // (a path from the middle of a piece has a piece more)
    assert_eq!(counts.len(), 2, "{}: {counts:?} pieces, faces", round.name);
}

/// The chain `points` round `round`, the same drawn on both ways round: its area `want` from every
/// start.
#[track_caller]
fn sheet_is_whole(round: &Round, points: [[f64; 2]; 2], want: f64) {
    let doc = Document::default();
    let [a, b] = points.map(|[x, y]| Point2::new(x, y));
    let chain = Polycurve::new(vec![Segment::line(a, b)], doc.resolution()).unwrap();
    for (start, pieces, _) in starts(&round.pieces) {
        let what = format!("{}, {points:?}, {start}", round.name);
        let made = sweep_open(
            &chain,
            &plane(&pieces),
            &Path::new(&pieces, doc.resolution()).unwrap(),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}, area {want}"));
        whole(&made.body, &made.faces, Class::Sheet, pieces.len(), &what);
        let got = area(
            &made.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((got - want).abs() < 1e-8 * want, "{what}: {got} for {want}");
    }
}

/// A square of 2 round a line and two arcs whose one corner lies between the line and an arc. The two
/// runs meet inside it on the parabola between their walls. Of the plan, 2 of width over the path's
/// `10 + 10 pi` and half a unit outside the corner, that takes 0.518700.
#[test]
fn a_bar_round_a_path_with_one_corner_beside_an_arc_is_whole() {
    let round = drop();
    let want = 2.0 * integral(round.moved, -1.0, 1.0);
    assert!((want - 165.626_600_215).abs() < 1e-8, "{want}");
    bar_is_whole(&round, (-1.0, 1.0), 2.0);
}

/// The same path under a bar off it to the inside, which leaves the runs' leads clear of each other,
/// and under one that reaches from the outside farther in than out.
#[test]
fn a_bar_to_one_side_of_a_path_with_one_corner_is_whole() {
    bar_is_whole(&drop(), (0.2, 1.0), 1.0);
    bar_is_whole(&drop(), (-0.5, 2.5), 1.0);
}

/// Where the runs meet on the plane halving the corner, and two joints are as far from it: the same
/// body from every start.
#[test]
fn a_bar_round_a_path_that_mirrors_itself_in_its_corner_is_whole() {
    let round = leaf();
    let want = 2.0 * integral(round.moved, -1.0, 1.0);
    assert!((want - 203.611_239_357).abs() < 1e-8, "{want}");
    bar_is_whole(&round, (-1.0, 1.0), 2.0);
}

/// A bar that reaches 4 in, where the cuts at the corner come near the joints either side of it.
#[test]
fn a_bar_round_a_path_whose_joints_lie_near_its_one_corner_is_whole() {
    let round = pointed();
    let want = integral(round.moved, -1.0, 4.0);
    assert!((want - 278.127_206_903).abs() < 1e-8, "{want}");
    bar_is_whole(&round, (-1.0, 4.0), 1.0);
}

/// One corner is cut, next to the arc; the other lies between two lines and is mitred inside a run.
/// It is no place to open the path at.
#[test]
fn a_bar_past_a_second_corner_between_two_lines_is_whole() {
    let round = kite();
    let want = integral(round.moved, -0.5, 0.5);
    assert!((want - 48.059_032_149).abs() < 1e-8, "{want}");
    bar_is_whole(&round, (-0.5, 0.5), 1.0);
}

/// Sheets, cut on the plane halving the corner. One standing on the path is as long as the path. One
/// lying across it has the plane's wedge of half a unit outside the corner and loses, inside it, what
/// the arc sweeps past the plane: to where `r (cos t + sin t) = 10`, for `r` from 9 to 10.
#[test]
fn a_sheet_round_a_path_with_one_corner_beside_an_arc_is_whole() {
    let round = drop();
    let long = 10.0 + 10.0 * PI;
    sheet_is_whole(&round, [[0.0, 0.0], [0.0, 5.0]], 5.0 * long);
    let past = |r: f64| r * (0.25 * PI - fmath::acos((10.0 / (r * 2.0_f64.sqrt())).min(1.0)));
    let bite = integral_from_nine(past);
    let want = 2.0 * long + 0.5 - bite;
    assert!((want - 82.811_547_144).abs() < 1e-8, "{want}");
    sheet_is_whole(&round, [[-1.0, 0.0], [1.0, 0.0]], want);
}

/// The integral of `f` from 9 to 10.
fn integral_from_nine(f: impl Fn(f64) -> f64) -> f64 {
    let h = 1.0 / 400.0;
    let sum: f64 = (0..200)
        .map(|i| {
            let r = 9.0 + 2.0 * h * f64::from(i);
            f(r) + 4.0 * f(r + h) + f(r + 2.0 * h)
        })
        .sum();
    sum * h / 3.0
}

/// A path cut at two corners and one without a corner are swept as before.
#[test]
fn a_closed_path_with_two_corners_or_none_is_as_before() {
    let round = half_disc();
    let want = 2.0 * integral(round.moved, -1.0, 1.0);
    assert!((want - 205.589_494_287).abs() < 1e-8, "{want}");
    bar_is_whole(&round, (-1.0, 1.0), 2.0);
    let round = slot();
    let want = 2.0 * integral(round.moved, -1.0, 1.0);
    assert!((want - 4.0 * (20.0 + 10.0 * PI)).abs() < 1e-9, "{want}");
    bar_is_whole(&round, (-1.0, 1.0), 2.0);
}
