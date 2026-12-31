// Written for solidcorex. Apache-2.0.
//! Issue 2698. A round given by the width of its chord, at the edges round a boss's foot: where every
//! edge there has one angle, it is the round of one radius, and the same body.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size};
use scx_bodyq::nurbs_twin;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan2, cos, sin, tan};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::b3::{
    blend, block, close, edges_at, extrude_on, faces, fillet, frame, full_clean, mm, op, p3,
    polygon, union, vol,
};

/// The corners of a regular figure of `n` sides about the origin, 10 from it.
fn corners(n: usize) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let a = 2.0 * PI * (i as f64) / (n as f64);
            [10.0 * cos(a), 10.0 * sin(a)]
        })
        .collect()
}

/// The plate 60 x 60 x 10 the bosses stand on.
fn plate() -> Brep {
    block([-30.0, -30.0, 0.0], [30.0, 30.0, 10.0])
}

/// The plate with a boss of `n` sides on it, 10 high.
fn part(n: usize) -> Brep {
    let on = frame(
        p3(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    union(
        &plate(),
        &extrude_on(&on, polygon(&corners(n)), vec![], 0.0, 10.0),
    )
}

/// The plate with a boss 20 x 20 at its foot and 10 high, whose four walls lean in by `lean` degrees.
fn leaning(lean: f64) -> Brep {
    let q = 10.0 * tan(lean.to_radians());
    let outline = [
        [-10.0, 0.0],
        [10.0, 0.0],
        [10.0 - q, 10.0],
        [q - 10.0, 10.0],
    ];
    let along_y = frame(
        p3(0.0, 0.0, 10.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let along_x = frame(
        p3(0.0, 0.0, 10.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let boss = op(
        &extrude_on(&along_y, polygon(&outline), vec![], -10.0, 10.0),
        &extrude_on(&along_x, polygon(&outline), vec![], -10.0, 10.0),
        BooleanOp::Intersect,
    );
    union(&plate(), &boss)
}

/// The middles of the edges at the boss's foot.
fn foot(n: usize) -> Vec<Point3> {
    let c = corners(n);
    c.iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| p3((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, 10.0))
        .collect()
}

fn by_width(b: &Brep, at: &[Point3], w: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges_at(b, at),
        size: Size::ChordWidth(mm(w)),
        section: Section::Circle,
    };
    blend(b, &[ask])
}

/// The width of the chord of the round of `r` where the open angle between the faces is `open`.
fn width(r: f64, open: f64) -> f64 {
    2.0 * r * cos(open / 2.0)
}

#[test]
fn a_round_by_its_width_round_a_square_boss_is_the_round_of_its_radius() {
    let b = part(4);
    let made = by_width(&b, &foot(4), 2.0 * 2.0_f64.sqrt()).unwrap();
    full_clean(&made, "width");
    let plain = fillet(&b, &foot(4), 2.0).unwrap();
    assert_eq!(faces(&made), faces(&plain));
    close(vol(&made), vol(&plain), 1e-12, "the two bodies");
    // the four sides, 10 sqrt(2) long, and at least that much of the corners
    let sides = 4.0 * 200.0_f64.sqrt() * 4.0 * (1.0 - PI / 4.0);
    let added = vol(&made) - vol(&b);
    assert!(added > sides && added < 1.2 * sides, "{added}, {sides}");
}

#[test]
fn a_round_by_its_width_is_the_round_of_its_radius_round_any_figure() {
    for n in [3, 5, 6, 8] {
        let b = part(n);
        for r in [0.3, 1.0, 3.0] {
            let what = format!("{n} sides, {r}");
            let made = by_width(&b, &foot(n), width(r, PI / 2.0))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let plain = fillet(&b, &foot(n), r).unwrap();
            assert_eq!(faces(&made), faces(&plain), "{what}");
            close(vol(&made), vol(&plain), 1e-11, &what);
        }
    }
}

/// One edge, or two that meet: a part of the foot.
#[test]
fn a_round_by_its_width_is_the_round_of_its_radius_on_part_of_a_foot() {
    let b = part(4);
    for picks in [&foot(4)[..1], &foot(4)[..2], &foot(4)[..3]] {
        let what = format!("{} picks", picks.len());
        let made = by_width(&b, picks, width(1.5, PI / 2.0));
        let plain = fillet(&b, picks, 1.5);
        match (made, plain) {
            (Ok(made), Ok(plain)) => {
                full_clean(&made, &what);
                close(vol(&made), vol(&plain), 1e-11, &what);
            }
            (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{what}: {a}; {b}"),
            (a, b) => panic!("{what}: width {:?}, radius {:?}", a.err(), b.err()),
        }
    }
}

/// The walls lean in, so the open angle at the foot is wider than a right one, and the same at every
/// edge.
#[test]
fn a_round_by_its_width_has_one_radius_at_the_foot_of_leaning_walls() {
    for lean in [5.0, 15.0] {
        let b = leaning(lean);
        let foot =
            [[10.0, 0.0], [0.0, 10.0], [-10.0, 0.0], [0.0, -10.0]].map(|[x, y]| p3(x, y, 10.0));
        let open = PI / 2.0 + f64::to_radians(lean);
        let what = format!("leaning {lean}");
        let made = by_width(&b, &foot, width(2.0, open)).unwrap_or_else(|e| panic!("{what}: {e}"));
        full_clean(&made, &what);
        let plain = fillet(&b, &foot, 2.0).unwrap();
        close(vol(&made), vol(&plain), 1e-9, &what);
    }
}

/// A foot whose edges have two angles: one width is two radii there. Refused by name or clean, and each
/// round of the width asked where the two do not meet.
#[test]
fn a_round_by_its_width_keeps_the_width_at_two_angles() {
    // a wedge on the plate: its front leans back, the other three walls stand
    let at = |x: f64, z: f64| Point2::new(x, z);
    let on = frame(
        p3(0.0, 8.0, 10.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = [
        at(-10.0, 0.0),
        at(10.0, 0.0),
        at(10.0, 12.0),
        at(-4.0, 12.0),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let wedge = extrude_on(&on, segs, vec![], 0.0, 16.0);
    let b = union(&plate(), &wedge);
    let [front, back] = [p3(-10.0, 0.0, 10.0), p3(10.0, 0.0, 10.0)];
    let [left, right] = [p3(0.0, 8.0, 10.0), p3(0.0, -8.0, 10.0)];
    let open = PI - atan2(12.0, 6.0);
    // apart: each edge has the radius of its own angle
    for (pick, open) in [(front, open), (back, PI / 2.0)] {
        let made = by_width(&b, &[pick], 2.0);
        let plain = fillet(&b, &[pick], 1.0 / cos(open / 2.0));
        match (made, plain) {
            (Ok(made), Ok(plain)) => {
                full_clean(&made, "one edge");
                close(vol(&made), vol(&plain), 1e-9, "one edge");
            }
            (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{a}; {b}"),
            (a, b) => panic!("width {:?}, radius {:?}", a.err(), b.err()),
        }
    }
    match by_width(&b, &[front, back, left, right], 2.0) {
        Ok(made) => full_clean(&made, "two angles"),
        Err(e) => assert!(
            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
            "{e}"
        ),
    }
}

/// A width too large names a width that builds.
#[test]
fn a_width_too_large_names_a_width() {
    let b = part(4);
    // the plate ends 30 - 10 / sqrt(2) from the wall's middle, and the boss is 10 high
    let e = by_width(&b, &foot(4), width(60.0, PI / 2.0)).unwrap_err();
    let plain = fillet(&b, &foot(4), 60.0).unwrap_err();
    assert_eq!(e.kind(), plain.kind(), "{e}; {plain}");
    if let (InsertError::TooLarge { fits: w, .. }, InsertError::TooLarge { fits: r, .. }) =
        (&e, &plain)
    {
        close(*w, width(*r, PI / 2.0), 1e-9, "the size named");
    }
}

#[test]
fn a_round_by_its_width_builds_on_a_part_stored_as_splines() {
    let b = nurbs_twin(&part(4), &[]).unwrap().body;
    let made = by_width(&b, &foot(4), 2.0 * 2.0_f64.sqrt());
    let plain = fillet(&b, &foot(4), 2.0);
    match (made, plain) {
        (Ok(made), Ok(plain)) => close(vol(&made), vol(&plain), 1e-9, "splines"),
        (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{a}; {b}"),
        (a, b) => panic!("width {:?}, radius {:?}", a.err(), b.err()),
    }
}
