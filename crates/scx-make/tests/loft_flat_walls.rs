// Written for solidcorex. Apache-2.0.
//! A skin solid's flat walls are planes (R5, the pin's `flat_walls_as_planes`, WR-782): the
//! rest of the pin's `skin_flat_walls.rs` tests (three squares in line, out of line, either way
//! round and the D shape are in `loft_walls.rs`), judged against the frustum's closed form
//! `V = h (A1 + A2 + sqrt(A1 A2)) / 3`:
//!
//! - a duct twenty times the size turned about an oblique axis keeps plane walls;
//! - corners drawn to 8 decimals are planes; a middle corner ten zones off keeps the skin.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Line};
use scx_make::PatchSide;
use scx_make::loft::{Loft, LoftRules, Section, loft, loft_capped, loft_uncapped};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

/// A rigid motion of space: the identity, or a turn about an axis through the origin.
type Place = dyn Fn(Point3) -> Point3;

fn same(p: Point3) -> Point3 {
    p
}

/// The section plane `z = z` moved by `to` (a turn about an axis through the origin): its
/// origin, normal and x axis carried.
fn level(z: f64, to: &Place) -> Frame {
    let o = to(Point3::new(0.0, 0.0, z));
    let normal = to(Point3::new(0.0, 0.0, z + 1.0)) - o;
    Frame::new(o, normal, to(Point3::new(1.0, 0.0, z)) - o).unwrap()
}

/// The square of half side `h`, counter-clockwise in its plane.
fn plain(h: f64) -> Vec<Segment> {
    let p: Vec<Point2> = [[-h, -h], [h, -h], [h, h], [-h, h]]
        .iter()
        .map(|q| Point2::new(q[0], q[1]))
        .collect();
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

/// The capped loft through `sections` at heights `zs`, placed by `to`: its walls' count of
/// planes and of the skin's pieces, and its volume, after the body check passes.
fn lofted(sections: Vec<Vec<Segment>>, zs: &[f64], to: &Place) -> (usize, usize, f64) {
    let sections: Vec<Section> = sections
        .into_iter()
        .zip(zs)
        .map(|(s, &z)| Section::new(level(z, to), s))
        .collect();
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    valid(&m.body);
    let (mut planes, mut skins) = (0, 0);
    for &f in &m.faces.walls {
        match m.body.face(f).unwrap().surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Nurbs(_) => skins += 1,
            other => panic!("a wall on {other:?}"),
        }
    }
    (planes, skins, volume(&m.body))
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

fn valid(body: &Brep) {
    let zone = Tolerance {
        space: 1e-7,
        uv: 1e-9,
    };
    let bad = violations(&body.edit(), zone);
    assert!(bad.is_empty(), "{bad:?}");
}

/// A frustum's volume: height `h` between similar ends of areas `a` and `b`.
fn frustum(h: f64, a: f64, b: f64) -> f64 {
    h / 3.0 * (a + b + (a * b).sqrt())
}

fn near(v: f64, want: f64, what: &str) {
    assert!(((v - want) / want).abs() < 1e-6, "{what}: {v} vs {want}");
}

const ZS: [f64; 3] = [0.0, 60.0, 120.0];

/// A duct twenty times the size (half sides 1100 / 1550 / 2000, 2.4 m long) turned 37 degrees
/// about the oblique axis (1, 2, 3): the rounding in the skin's net grows with its size and the
/// tilt, and the walls are still found flat.
#[test]
fn a_large_tilted_loft_still_has_plane_walls() {
    let (axis, angle) = ([1.0f64, 2.0, 3.0], 37f64.to_radians());
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let a = Vec3::new(axis[0] / n, axis[1] / n, axis[2] / n);
    let (s, c) = scx_num::fmath::sin_cos(angle);
    // Rodrigues: p cos + (a x p) sin + a (a . p)(1 - cos)
    let turn = move |p: Point3| {
        let v = p - Point3::ORIGIN;
        Point3::ORIGIN + v * c + a.cross(v) * s + a * (a.dot(v) * (1.0 - c))
    };
    let sections = vec![plain(1100.0), plain(1550.0), plain(2000.0)];
    let (planes, skins, v) = lofted(sections, &[0.0, 1200.0, 2400.0], &turn);
    assert_eq!((planes, skins), (4, 0));
    near(
        v,
        frustum(2400.0, 4.0 * 1100.0 * 1100.0, 4.0 * 2000.0 * 2000.0),
        "tilted frustum",
    );
}

/// The squares in line, each corner drawn to 8 decimals in its section's plane turned 4.5
/// degrees (a pleat's sections: the corners 1e-9 to 5e-9 off the planes the walls are meant to
/// lie in): the walls are flat within the zone, so they are planes. The middle section's
/// corners moved ten zones (1e-4) off their walls' planes leave the walls the skin's. (The pin
/// reads flat within a hundredth of its tolerance, 1e-8, and so keeps the skin at 1e-6 off;
/// scx reads a wall by the document's zone, the rule its lofted sheets and procedural nets are
/// read by.)
#[test]
fn walls_drawn_to_a_few_decimals_are_planes() {
    let (s, c) = scx_num::fmath::sin_cos(4.5f64.to_radians());
    let round = |x: f64| (x * 1e8).round() / 1e8;
    // The section turned 4.5 degrees in its plane, corners rounded after the turn.
    let turned = |h: f64, off: f64| -> Vec<Segment> {
        let p: Vec<Point2> = [[-h, -h], [h, -h], [h, h], [-h, h]]
            .iter()
            .map(|q: &[f64; 2]| {
                let (x, y) = (q[0] + off * q[0].signum(), q[1] + off * q[1].signum());
                Point2::new(round(x * c - y * s), round(x * s + y * c))
            })
            .collect();
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect()
    };
    let of = |off: f64| {
        let sections = vec![turned(55.0, 0.0), turned(77.5, off), turned(100.0, 0.0)];
        lofted(sections, &ZS, &same)
    };
    let (planes, skins, v) = of(0.0);
    assert_eq!((planes, skins), (4, 0), "drawn to 8 decimals");
    near(
        v,
        frustum(120.0, 4.0 * 55.0 * 55.0, 4.0 * 100.0 * 100.0),
        "drawn",
    );
    let (planes, skins, _) = of(1e-4);
    assert_eq!((planes, skins), (0, 4), "ten zones off");
}

/// Two squares of side 10, the upper turned by a hair. Each wall is twisted, its corners `off` zones to
/// either side of its plane: a side of `s` turned by `a` has ends `s a / 2` off to either side, and the
/// plane between the four corners takes half of that. The edges are the lines between the corners. Past
/// half a zone they are too far off the plane for a curve on it, and the walls are the skin's (scx#3826);
/// up to one zone they were refused. Asked of the capped loft and of the walls alone: `loft` has a
/// writer of its own for two such squares.
#[test]
fn walls_twisted_by_less_than_the_zone_are_built() {
    let square = |by: f64| {
        let (s, c) = scx_num::fmath::sin_cos(by);
        [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]]
            .map(|[x, y]: [f64; 2]| Point2::new(x * c - y * s, x * s + y * c))
    };
    let doc = Document::default();
    for to in PLACES {
        for off in [0.0, 0.3, 0.45, 0.49, 0.51, 0.6, 0.75, 0.9, 0.99, 1.01, 2.0] {
            for back in [false, true] {
                let mut at = [(0.0, square(0.0)), (10.0, square(4.0 * off * 1e-5 / 10.0))];
                if back {
                    at.reverse();
                }
                let what = format!("{off} zones, back {back}");
                let want = if off < 0.5 { (4, 0) } else { (0, 4) };

                let rings = at.map(|(z, p)| ring(p.map(|p| to(Point3::new(p.x, p.y, z)))));
                let m = loft_capped(
                    &rings,
                    1,
                    LoftRules::as_saved(),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap();
                valid(&m.body);
                let (planes, skins) = kinds(&m.body);
                // the caps are planes always
                assert_eq!((planes - 2, skins), want, "{what}");
                let v = volume(&m.body);
                assert!((v - 1000.0).abs() < 1e-5 * 400.0, "{what}: {v}");

                let sections = at.map(|(z, p)| {
                    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
                    Section::new(level(z, &to), sides.collect())
                });
                let m = loft_uncapped(
                    &sections,
                    &Loft::new(LoftRules::as_saved()),
                    &mut PlainCx::new().cx(&doc),
                );
                let m = m.unwrap();
                valid(&m.body);
                assert_eq!(kinds(&m.body), want, "{what}, walls alone");
            }
        }
    }
}

/// Three squares of side 10, the middle one shifted by `d` along x. The two walls across x bow by the
/// parabola `4 d t (1 - t)`, whose control points are 0, `2 d` and 0; their plane goes through the mean
/// of the net's rim, `2 d / 3`. So the curve is up to `2 d / 3` off it and the net `4 d / 3`: up to 0.75
/// zones of `d` the wall is a plane, though its control points are past half a zone from 0.375 on. The
/// walls along x are planes always.
#[test]
fn a_wall_is_judged_by_its_edges_and_not_by_their_control_points() {
    let doc = Document::default();
    for to in PLACES {
        for d in [0.0, 0.3, 0.5, 0.7, 0.8, 1.0, 3.0] {
            for way in [1.0, -1.0] {
                let rings = [(0.0, 0.0), (10.0, way * d * 1e-5), (20.0, 0.0)].map(|(z, x)| {
                    let at = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
                    ring(at.map(|[a, y]| to(Point3::new(a + x, y, z))))
                });
                let m = loft_capped(
                    &rings,
                    3,
                    LoftRules::as_saved(),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap();
                valid(&m.body);
                let want = if d < 0.75 { (6, 0) } else { (4, 2) };
                assert_eq!(kinds(&m.body), want, "{d} zones, {way}");
                let v = volume(&m.body);
                assert!((v - 2000.0).abs() < 1e-5 * 800.0, "{d} zones, {way}: {v}");
            }
        }
    }
}

/// [`walls_twisted_by_less_than_the_zone_are_built`] with one side drawn in two parts, read by the curves
/// ([`LoftRules::whole_curves`]). Each part is judged by its own plane and its own edges, not by the wall
/// it is cut from: over a share `s` of the side the twist, and so the distance of its corners from its
/// plane, is `s` of the whole wall's. So a part may be a plane where the walls beside it, and the other
/// part, keep the skin, and the edge between the two is on both.
#[test]
fn each_part_of_a_twisted_wall_is_judged_by_itself() {
    let doc = Document::default();
    let rules = LoftRules::as_saved().with_whole_curves(true);
    for to in PLACES {
        for share in [0.5, 0.3] {
            for off in [0.0, 0.3, 0.45, 0.6, 0.65, 0.75, 0.9, 0.99, 1.2, 2.0] {
                let square = |by: f64| {
                    let (s, c) = scx_num::fmath::sin_cos(by);
                    [
                        [-5.0, -5.0],
                        [10.0 * share - 5.0, -5.0],
                        [5.0, -5.0],
                        [5.0, 5.0],
                        [-5.0, 5.0],
                    ]
                    .map(|[x, y]: [f64; 2]| Point2::new(x * c - y * s, x * s + y * c))
                };
                let at = [(0.0, square(0.0)), (10.0, square(4.0 * off * 1e-5 / 10.0))];
                let what = format!("{off} zones, cut at {share}");
                let skins = [share, 1.0 - share, 1.0, 1.0, 1.0]
                    .iter()
                    .filter(|&s| s * off > 0.5)
                    .count();
                let want = (5 - skins, skins);
                let sections = at.map(|(z, p)| {
                    let sides = (0..5).map(|i| Segment::line(p[i], p[(i + 1) % 5]));
                    Section::new(level(z, &to), sides.collect())
                });
                let how = Loft::new(rules);
                let m = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
                valid(&m.body);
                assert_eq!(kinds(&m.body), want, "{what}");

                // (the two squares' own writer, which takes a wall up to one zone off)
                let m = loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
                valid(&m.body);
                let v = volume(&m.body);
                assert!((v - 1000.0).abs() < 1e-5 * 400.0, "{what}: {v}");
            }
        }
    }
}

/// [`a_wall_is_judged_by_its_edges_and_not_by_their_control_points`] with a bowed wall drawn in two parts:
/// both bow as the whole one does, and the curve between them is an edge of both.
#[test]
fn both_parts_of_a_bowed_wall_are_judged_as_the_whole_one() {
    let doc = Document::default();
    let rules = LoftRules::as_saved().with_whole_curves(true);
    for to in PLACES {
        for d in [0.0, 0.3, 0.5, 0.7, 0.8, 1.0, 3.0] {
            let sections = [(0.0, 0.0), (10.0, d * 1e-5), (20.0, 0.0)].map(|(z, x)| {
                let p = [
                    [-5.0, -5.0],
                    [5.0, -5.0],
                    [5.0, -2.0],
                    [5.0, 5.0],
                    [-5.0, 5.0],
                ]
                .map(|[a, y]| Point2::new(a + x, y));
                let sides = (0..5).map(|i| Segment::line(p[i], p[(i + 1) % 5]));
                Section::new(level(z, &to), sides.collect())
            });
            let m = loft(&sections, &Loft::new(rules), &mut PlainCx::new().cx(&doc)).unwrap();
            valid(&m.body);
            // the caps are planes always
            let want = if d < 0.75 { (7, 0) } else { (4, 3) };
            assert_eq!(kinds(&m.body), want, "{d} zones");
            let v = volume(&m.body);
            assert!((v - 2000.0).abs() < 1e-5 * 800.0, "{d} zones: {v}");
        }
    }
}

/// The lines round four corners.
fn ring(p: [Point3; 4]) -> Vec<PatchSide> {
    (0..4)
        .map(|i| {
            let line = Line::new(p[i], p[(i + 1) % 4] - p[i]).unwrap();
            PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        })
        .collect()
}

/// How many faces are planes, and how many pieces of a skin.
fn kinds(body: &Brep) -> (usize, usize) {
    let planes = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    (planes, body.faces().len() - planes)
}

/// At the origin, and turned about an oblique axis.
const PLACES: [fn(Point3) -> Point3; 2] = [same, |p| {
    // a turn: the images of x, y and z are square to each other and right-handed
    Point3::new(0.6 * p.z - 0.8 * p.x, 0.8 * p.z + 0.6 * p.x, p.y)
}];
