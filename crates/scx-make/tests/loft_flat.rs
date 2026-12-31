// Written for solidcorex. Apache-2.0.
//! CO33: a loft of two sections of lines whose every wall is flat is the polyhedron it is,
//! with plane walls, and the Boolean of such lofts (the bbench `hollow-reducer`) builds,
//! judged against closed forms:
//!
//! - a frustum of a square pyramid, `V = h (A1 + A2 + sqrt(A1 A2)) / 3`;
//! - an oblique square prism (the top moved sideways), `V = A h`;
//! - the hollow reducer: the outer frustum (half widths 12 to 6 over 40) less the inner
//!   one (half width `10 - 0.15 y`, carried a unit past each end), the difference of the two
//!   frustums over `0 <= y <= 40`;
//! - walls off flat by up to the zone (the top turned by a hair), and two such lofts joined
//!   along one: the prismatoid's `V = h (A0 + 4 Am + A1) / 6`, `Am` the middle section's area;
//! - a wall that is not flat (the top turned) or a square end keeps the skin's NURBS walls.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The plane `y = y` with its x axis along x.
fn level_y(y: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half width `h` about `(cx, 0)`, turned `turn` radians.
fn square(h: f64, cx: f64, turn: f64) -> Vec<Segment> {
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let p: Vec<Point2> = [[-h, -h], [h, -h], [h, h], [-h, h]]
        .iter()
        .map(|q| Point2::new(cx + c * q[0] - s * q[1], s * q[0] + c * q[1]))
        .collect();
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn lofted(a: Section, b: Section, how: &Loft) -> scx_make::Made<scx_make::loft::LoftFaces> {
    loft(&[a, b], how, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn planes(body: &Brep) -> usize {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

fn valid(body: &Brep) {
    let zone = Tolerance {
        space: 1e-7,
        uv: 1e-9,
    };
    let bad = violations(&body.edit(), zone);
    assert!(bad.is_empty(), "{bad:?}");
}

/// `h (A1 + A2 + sqrt(A1 A2)) / 3` for squares of half widths `a` and `b`.
fn frustum(h: f64, a: f64, b: f64) -> f64 {
    h * 4.0 * (a * a + b * b + a * b) / 3.0
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn a_frustum_loft_has_plane_walls() {
    let m = lofted(
        Section::new(level_y(0.0), square(12.0, 0.0, 0.0)),
        Section::new(level_y(40.0), square(6.0, 0.0, 0.0)),
        &Loft::new(LoftRules::as_saved()),
    );
    valid(&m.body);
    assert_eq!(m.body.faces().count(), 6);
    assert_eq!(planes(&m.body), 6);
    assert_eq!(m.faces.walls.len(), 4);
    assert!(m.faces.start.is_some() && m.faces.end.is_some());
    near(volume(&m.body), frustum(40.0, 12.0, 6.0), "frustum");
}

#[test]
fn an_oblique_prism_loft_has_plane_walls() {
    let m = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(5.0, 6.0, 0.0)),
        &Loft::new(LoftRules::as_saved()),
    );
    valid(&m.body);
    assert_eq!(planes(&m.body), 6);
    near(volume(&m.body), 100.0 * 8.0, "oblique prism");
}

#[test]
fn a_turned_top_or_a_square_end_keeps_the_skin() {
    let turned = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(5.0, 0.0, 0.2)),
        &Loft::new(LoftRules::as_saved()),
    );
    assert_eq!(planes(&turned.body), 2, "twisted walls are not flat");
    let square_end = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(3.0, 0.0, 0.0)),
        &Loft::new(LoftRules::as_saved()).with_ends(
            LoftEnd::Square {
                weight: 1.0,
                order: 1,
            },
            LoftEnd::Free,
        ),
    );
    assert_eq!(planes(&square_end.body), 2, "a square end bends the walls");
}

/// The bbench case `hollow-reducer` (CO10d): refused `nurbs` before CO33.
#[test]
fn the_hollow_reducer_is_the_frustums_difference() {
    let outer = lofted(
        Section::new(level_y(0.0), square(12.0, 0.0, 0.0)),
        Section::new(level_y(40.0), square(6.0, 0.0, 0.0)),
        &Loft::new(LoftRules::as_saved()),
    );
    let hole = lofted(
        Section::new(level_y(-1.0), square(10.15, 0.0, 0.0)),
        Section::new(level_y(41.0), square(3.85, 0.0, 0.0)),
        &Loft::new(LoftRules::as_saved()),
    );
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(&outer.body, &hole.body, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    valid(&got);
    assert_eq!(got.faces().count(), 10);
    assert_eq!(planes(&got), 10);
    near(
        volume(&got),
        frustum(40.0, 12.0, 6.0) - frustum(40.0, 10.0, 4.0),
        "hollow reducer",
    );
}

/// The outline through `p`.
fn outline(p: &[[f64; 2]]) -> Vec<Segment> {
    let q: Vec<Point2> = p.iter().map(|&a| Point2::from(a)).collect();
    (0..q.len())
        .map(|i| Segment::line(q[i], q[(i + 1) % q.len()]))
        .collect()
}

/// `h (A0 + 4 Am + A1) / 6` for the loft of height `h` between the outlines `a` and `b`, matched
/// corner to corner.
fn prismatoid(h: f64, a: &[[f64; 2]], b: &[[f64; 2]]) -> f64 {
    let area = |p: &[[f64; 2]]| {
        let twice: f64 = (0..p.len())
            .map(|i| {
                let (q, r) = (p[i], p[(i + 1) % p.len()]);
                q[0] * r[1] - q[1] * r[0]
            })
            .sum();
        twice / 2.0
    };
    let middle: Vec<[f64; 2]> = a
        .iter()
        .zip(b)
        .map(|(p, q)| [f64::midpoint(p[0], q[0]), f64::midpoint(p[1], q[1])])
        .collect();
    h * (area(a) + 4.0 * area(&middle) + area(b)) / 6.0
}

/// Half the width of [`hair_turned`]'s square, and its loft's height.
const HALF: f64 = 9.0;
const TALL: f64 = 14.0;

/// A square and the same one turned until each wall's corners stand `off` from the plane through
/// their centre, on alternate sides of it: `HALF * angle / 2`.
fn hair_turned(off: f64) -> [Vec<[f64; 2]>; 2] {
    let (s, c) = scx_num::fmath::sin_cos(2.0 * off / HALF);
    let square = [[-HALF, -HALF], [HALF, -HALF], [HALF, HALF], [-HALF, HALF]];
    [
        square.to_vec(),
        square
            .iter()
            .map(|q| [c * q[0] - s * q[1], s * q[0] + c * q[1]])
            .collect(),
    ]
}

fn between(
    [a, b]: &[Vec<[f64; 2]>; 2],
) -> Result<scx_make::Made<scx_make::loft::LoftFaces>, String> {
    loft(
        &[
            Section::new(level_y(0.0), outline(a)),
            Section::new(level_y(TALL), outline(b)),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map_err(|e| format!("{e:?}"))
}

/// What is wrong with `body`, a solid of volume `want`: its structure, its full check, its volume.
fn faults(body: &Brep, want: f64) -> Vec<String> {
    let zone = Tolerance {
        space: 1e-7,
        uv: 1e-9,
    };
    let mut out: Vec<String> = violations(&body.edit(), zone)
        .iter()
        .map(|v| format!("{v:?}"))
        .collect();
    let found = scx_check::check(
        body,
        &mut PlainCx::new().cx(&Document::default()),
        scx_check::Scope::Full,
    )
    .unwrap();
    if !found.is_clean() {
        out.push(format!("{:?} {:?}", found.list, found.undecided));
    }
    let v = volume(body);
    if (v - want).abs() > 1e-9 * want {
        out.push(format!("volume {v} vs {want}"));
    }
    out
}

/// A wall is flat up to the whole zone off the plane through its centre, and its loft is whole and
/// of the closed form's volume (a plane stored through a wall's first corner made neither).
#[test]
fn walls_off_flat_by_up_to_the_zone_are_planes() {
    let zone = Document::default().resolution().zone().mm();
    let mut bad = Vec::new();
    for (share, flat) in [
        (0.2, 6),
        (0.35, 6),
        (0.45, 6),
        (0.6, 6),
        (0.8, 6),
        (0.97, 6),
        (1.1, 2),
    ] {
        let ends = hair_turned(share * zone);
        match between(&ends) {
            Err(e) => bad.push(format!("{share} of the zone off: {e}")),
            Ok(m) => {
                if planes(&m.body) != flat {
                    bad.push(format!("{share}: {} planes", planes(&m.body)));
                }
                let f = faults(&m.body, prismatoid(TALL, &ends[0], &ends[1]));
                if !f.is_empty() {
                    bad.push(format!("{share}: {f:?}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Two lofts that share a wall off flat by a hair, its ring starting at another corner in each,
/// join to one solid without it.
#[test]
fn lofts_sharing_a_wall_off_flat_join() {
    let zone = Document::default().resolution().zone().mm();
    let mut bad = Vec::new();
    for share in [0.0, 0.2, 0.45, 0.6, 0.97] {
        let one = hair_turned(share * zone);
        // The second square stands on the first's side at x = HALF, whose corners it takes.
        let two = [0, 1].map(|k: usize| {
            let far = 3.0 * HALF;
            vec![[far, -HALF], [far, HALF], one[k][2], one[k][1]]
        });
        let want = prismatoid(TALL, &one[0], &one[1]) + prismatoid(TALL, &two[0], &two[1]);
        let (a, b) = match (between(&one), between(&two)) {
            (Ok(a), Ok(b)) => (a, b),
            (a, b) => {
                bad.push(format!("{share}: {:?} {:?}", a.err(), b.err()));
                continue;
            }
        };
        match boolean(
            &a.body,
            &b.body,
            BooleanOp::Union,
            &mut PlainCx::new().cx(&Document::default()),
        ) {
            Err(e) => bad.push(format!("{share}: {e:?}")),
            Ok(got) => {
                let f = faults(&got.body, want);
                if !f.is_empty() {
                    bad.push(format!("{share}: {f:?}"));
                }
                let left = got.body.regions().filter(|r| r.is_solid()).count();
                if left != 1 {
                    bad.push(format!("{share}: {left} solids"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
