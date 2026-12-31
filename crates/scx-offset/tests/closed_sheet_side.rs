// Written for solidcorex. Apache-2.0.
//! Which way a closed sheet looks, read by the wall `thicken` gives it.
//!
//! A sheet swept or revolved from a closed profile that closes on itself looks outward as made
//! (row `PF11954`), whichever way its profile, its plane and its path run: `Out` is the wall
//! outside. solidcore 0.77.0 gives the same on every row here. The volumes are by hand, of the
//! wall between the sheet and its offset.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::{Brep, ShellRecord};
use scx_check::{Class, Scope, check};
use scx_make::{Path, PathFrame, Piece, Shape, Turn, revolve_open, revolve_sheet, sweep_open};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Region, Segment};

use crate::sc_b11::{mm, vol, with_cx};

/// The path's radius (or half its side), the tube's (or half its side), and the wall.
const PATH: f64 = 40.0;
const TUBE: f64 = 5.0;
const WALL: f64 = 2.0;

const fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn turned(segs: &[Segment]) -> Vec<Segment> {
    segs.iter().rev().map(Segment::reversed).collect()
}

fn lines(q: &[[f64; 2]]) -> Vec<Segment> {
    let at = |[x, y]: [f64; 2]| Point2::new(x, y);
    q.iter()
        .zip(q.iter().skip(1))
        .map(|(a, b)| Segment::line(at(*a), at(*b)))
        .collect()
}

fn circle(x: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(x, 0.0), TUBE, Sense::Forward)]
}

fn square(x: f64) -> Vec<Segment> {
    let (a, b, h) = (x - TUBE, x + TUBE, TUBE);
    lines(&[[a, -h], [b, -h], [b, h], [a, h], [a, -h]])
}

fn chain(segs: Vec<Segment>) -> Polycurve {
    with_cx(|cx| Polycurve::new(segs, cx.doc.resolution()).unwrap())
}

/// The plane of the profiles, holding the z axis: `x` along the world's, its normal along `-y`
/// or `y`.
fn planes(at: Point3) -> [Frame; 2] {
    [-Vec3::Y, Vec3::Y].map(|n| Frame::new(at, n, Vec3::X).unwrap())
}

/// The wall's volume; the sheet clean, in one shell, and closed or not as `closed` says.
fn wall(name: &str, sheet: &Brep, closed: bool, how: Thicken) -> f64 {
    with_cx(|cx| {
        let found = check(sheet, cx, Scope::Full).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Sheet,
            "{name}: {found:?}"
        );
        assert_eq!(
            (sheet.shells().count(), sheet.regions().count()),
            (1, 1),
            "{name}"
        );
        let free = sheet.edges().filter(|e| e.fins().count() == 1);
        let free = free.filter(|e| !matches!(e.shape(), scx_brep::EdgeShape::Collapsed));
        assert_eq!(free.count() == 0, closed, "{name}");
        let made =
            thicken(sheet, how, Join::Extend, cx).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        vol(&made.body)
    })
}

/// `sheet` by [`WALL`] out and in, `volume(w)` what it encloses moved out by `w`.
fn outward(name: &str, sheet: &Brep, volume: impl Fn(f64) -> f64) {
    outward_by(name, sheet, WALL, volume);
}

/// [`outward`] with a wall of `thick`.
fn outward_by(name: &str, sheet: &Brep, thick: f64, volume: impl Fn(f64) -> f64) {
    let own = volume(0.0);
    for (how, right) in [
        (Thicken::Out(mm(thick)), volume(thick) - own),
        (Thicken::In(mm(thick)), own - volume(-thick)),
    ] {
        let got = wall(name, sheet, true, how);
        assert!(
            (got - right).abs() < 1e-6 * right,
            "{name} {how:?}: {got} for {right}"
        );
    }
}

/// `sheet` closed, its fronts away from what it encloses, `right`: with the space behind its faces
/// filled it is a solid, which `Draft::finish` refuses inside out.
fn encloses(name: &str, sheet: &Brep, right: f64) {
    let filled = with_cx(|cx| {
        let outside = sheet.shells().next().unwrap().id();
        let mut draft = sheet.edit();
        let region = draft.add_region(true).unwrap();
        let within = draft.add_shell(ShellRecord::new(region)).unwrap();
        for f in sheet.faces() {
            draft.edit_face(f.id(), |f| f.sides = [outside, within]);
        }
        draft
            .finish(cx.doc)
            .unwrap_or_else(|e| panic!("{name}: {:?}", e.cause))
            .0
    });
    let got = vol(&filled);
    assert!(
        (got - right).abs() < 1e-6 * right,
        "{name}: {got} for {right}"
    );
}

/// The paths round the z axis from `(PATH, 0, 0)`, each both ways: a circle, a slot (two lines and
/// two half circles) and a square, with each one's length.
fn paths() -> Vec<(&'static str, Vec<Piece>, f64)> {
    let r = PATH;
    let mut out = Vec::new();
    for s in [1.0, -1.0] {
        let arc = |start: Point3, centre: Point3, angle: f64| Piece::Arc {
            centre,
            axis: (Vec3::Z * s).normalized().unwrap(),
            start,
            angle,
        };
        let line = |a: Point3, b: Point3| Piece::Line { from: a, to: b };
        let l = 30.0 * s;
        let start = p3(r, 0.0, 0.0);
        out.push(("ring", vec![arc(start, Point3::ORIGIN, TAU)], TAU * r));
        out.push((
            "slot",
            vec![
                line(start, p3(r, l, 0.0)),
                arc(p3(r, l, 0.0), p3(0.0, l, 0.0), PI),
                line(p3(-r, l, 0.0), p3(-r, -l, 0.0)),
                arc(p3(-r, -l, 0.0), p3(0.0, -l, 0.0), PI),
                line(p3(r, -l, 0.0), start),
            ],
            TAU * r + 120.0,
        ));
        let q = [
            [r, 0.0],
            [r, r * s],
            [-r, r * s],
            [-r, -r * s],
            [r, -r * s],
            [r, 0.0],
        ];
        let q = q.map(|[x, y]| p3(x, y, 0.0));
        out.push((
            "square",
            q.iter()
                .zip(q.iter().skip(1))
                .map(|(a, b)| line(*a, *b))
                .collect(),
            8.0 * r,
        ));
    }
    out
}

fn swept(segs: Vec<Segment>, plane: &Frame, pieces: &[Piece]) -> Brep {
    let profile = chain(segs);
    with_cx(|cx| {
        let path = Path::new(pieces, cx.doc.resolution()).unwrap();
        let plain = PathFrame::Shaped(Shape::PLAIN);
        sweep_open(&profile, plane, &path, &plain, cx).unwrap().body
    })
}

#[test]
fn a_tube_swept_round_a_closed_path_looks_outward() {
    let start = p3(PATH, 0.0, 0.0);
    let round = |w: f64| PI * (TUBE + w) * (TUBE + w);
    let four = |w: f64| 4.0 * (TUBE + w) * (TUBE + w);
    for (path, pieces, length) in paths() {
        for (k, plane) in planes(start).iter().enumerate() {
            for (way, turn) in [("as drawn", false), ("turned", true)] {
                let drawn = |s: Vec<Segment>| if turn { turned(&s) } else { s };
                let name = |p: &str| format!("{p} round a {path}, plane {k}, {way}");
                if path != "square" {
                    let tube = swept(drawn(circle(0.0)), plane, &pieces);
                    encloses(&name("circle"), &tube, round(0.0) * length);
                    if path == "ring" {
                        outward(&name("circle"), &tube, |w| round(w) * length);
                    }
                }
                let bar = swept(drawn(square(0.0)), plane, &pieces);
                encloses(&name("square"), &bar, four(0.0) * length);
            }
        }
    }
}

/// Turning a closed tube's normals turns the side `Out` adds on: a tube of radius 5 round 40 by 2,
/// `2 pi 40` long, gains the ring from 5 to 7 as made and the one from 3 to 5 turned.
#[test]
fn a_closed_tube_turned_over_grows_inside() {
    let [_, plane] = planes(p3(PATH, 0.0, 0.0));
    let round = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start: p3(PATH, 0.0, 0.0),
        angle: TAU,
    };
    let tube = swept(circle(0.0), &plane, &[round]);
    let turned = with_cx(|cx| {
        let faces: Vec<_> = tube.faces().map(scx_brep::Face::id).collect();
        let mut draft = tube.clone().edit();
        assert_eq!(draft.turn_over(cx.doc, &faces).unwrap(), None);
        draft.finish(cx.doc).unwrap().0
    });
    let long = TAU * PATH;
    let (outside, inside) = (long * PI * (49.0 - 25.0), long * PI * (25.0 - 9.0));
    for (name, sheet, right) in [("as made", &tube, outside), ("turned", &turned, inside)] {
        let got = wall(name, sheet, true, Thicken::Out(mm(WALL)));
        assert!(
            (got - right).abs() < 1e-6 * right,
            "{name}: {got} for {right}"
        );
    }
}

/// A profile round the path's start in its plane, `w` wider.
type Section = (&'static str, Vec<Segment>, f64);

/// A profile drawn part way along the path is carried back to its start, and turned over there
/// where its plane faces back: the side is told where the walls are made. Read from the plane as
/// drawn against the direction at the start, a profile past a right angle came out inward.
#[test]
fn a_ring_from_a_profile_drawn_part_way_round_looks_outward() {
    let start_at = |a: f64, r: f64| p3(r * cos(a), r * sin(a), 0.0);
    for r in [40.0, 5.0] {
        // a square, a circle, and a plate with a hole in it, whose two outlines sweep a sheet each
        let (h, thick) = (r / 8.0, r / 40.0);
        let box_of = |h: f64| lines(&[[-h, -h], [h, -h], [h, h], [-h, h], [-h, -h]]);
        let disc = |h: f64| vec![Segment::circle(Point2::ORIGIN, h, Sense::Forward)];
        let sections: [Section; 4] = [
            ("square", box_of(h), 4.0),
            ("circle", disc(h), PI),
            ("plate", box_of(1.5 * h), 9.0),
            ("the plate's hole", turned(&disc(h)), PI),
        ];
        for (what, segs, area) in sections {
            let size = if what == "plate" { 1.5 * h } else { h };
            let unit = area * h * h / (size * size);
            for deg in [0, 1, 89, 90, 91, 120, 150, 180, 210, 270, 359] {
                let a = f64::from(deg).to_radians();
                let at = start_at(a, r);
                for way in [1.0, -1.0] {
                    for facing in [1.0, -1.0] {
                        let name = format!("{what} at {deg} on {r}, way {way}, facing {facing}");
                        let tangent = p3(-sin(a), cos(a), 0.0) - Point3::ORIGIN;
                        let radial = p3(cos(a), sin(a), 0.0) - Point3::ORIGIN;
                        let plane = Frame::new(at, tangent * facing, radial).unwrap();
                        let round = Piece::Arc {
                            centre: Point3::ORIGIN,
                            axis: (Vec3::Z * way).normalized().unwrap(),
                            start: start_at(0.0, r),
                            angle: TAU,
                        };
                        let ring = swept(segs.clone(), &plane, &[round]);
                        outward_by(&name, &ring, thick, |w| {
                            TAU * r * unit * (size + w) * (size + w)
                        });
                    }
                }
            }
        }
    }
}

/// Half a turn on, the profile stands in the start's own plane, across the axis from it. The plane
/// may have its origin at the start and the profile drawn away from it.
#[test]
fn a_profile_across_the_axis_from_the_start_sweeps_its_ring() {
    for facing in [1.0, -1.0] {
        for back in [false, true] {
            let across = square(-2.0 * PATH);
            let segs = if back { turned(&across) } else { across };
            let start = p3(PATH, 0.0, 0.0);
            let plane = Frame::new(start, Vec3::Y * facing, Vec3::X).unwrap();
            let round = Piece::Arc {
                centre: Point3::ORIGIN,
                axis: Vec3::Z.normalized().unwrap(),
                start,
                angle: TAU,
            };
            let ring = swept(segs, &plane, &[round]);
            outward(&format!("facing {facing}, back {back}"), &ring, |w| {
                TAU * PATH * 4.0 * (TUBE + w) * (TUBE + w)
            });
        }
    }
}

/// An open path leaves the side to the chain and the path wherever the profile is drawn.
#[test]
fn an_open_tube_from_a_profile_drawn_part_way_keeps_its_side() {
    let area = |w: f64| 4.0 * (TUBE + w) * (TUBE + w);
    for deg in [0.0_f64, 30.0, 100.0] {
        let a = deg.to_radians();
        let at = p3(PATH * cos(a), PATH * sin(a), 0.0);
        let along = p3(-sin(a), cos(a), 0.0) - Point3::ORIGIN;
        let plane = Frame::new(at, along, at - Point3::ORIGIN).unwrap();
        let bend = Piece::Arc {
            centre: Point3::ORIGIN,
            axis: Vec3::Z.normalized().unwrap(),
            start: p3(PATH, 0.0, 0.0),
            angle: 2.0,
        };
        for (segs, wide) in [
            (square(0.0), area(WALL) - area(0.0)),
            (turned(&square(0.0)), area(0.0) - area(-WALL)),
        ] {
            let tube = swept(segs, &plane, &[bend]);
            let got = wall("bend", &tube, false, Thicken::Out(mm(WALL)));
            let right = wide * 2.0 * PATH;
            assert!(
                (got - right).abs() < 1e-6 * right,
                "drawn at {deg}: {got} for {right}"
            );
        }
    }
}

/// A profile, and what its walls enclose moved out by `w`.
type Case = (&'static str, Vec<Segment>, fn(f64) -> f64);

#[test]
fn walls_revolved_a_whole_turn_that_close_look_outward() {
    let r = 20.0;
    let ball = vec![Segment::arc(
        Point2::ORIGIN,
        Point2::new(0.0, -r),
        Point2::new(0.0, r),
        Sense::Forward,
    )];
    let can = lines(&[[0.0, -r], [r, -r], [r, r], [0.0, r]]);
    let cases: [Case; 4] = [
        ("tube", circle(PATH), |w| {
            TAU * PATH * PI * (TUBE + w) * (TUBE + w)
        }),
        ("square", square(PATH), |w| {
            TAU * PATH * 4.0 * (TUBE + w) * (TUBE + w)
        }),
        ("ball", ball, |w| {
            4.0 / 3.0 * PI * (20.0 + w) * (20.0 + w) * (20.0 + w)
        }),
        ("can", can, |w| {
            PI * (20.0 + w) * (20.0 + w) * 2.0 * (20.0 + w)
        }),
    ];
    let mirrored = |s: &Segment| match *s {
        Segment::Line { start, end } => {
            Segment::line(Point2::new(-start.x, start.y), Point2::new(-end.x, end.y))
        }
        Segment::Circle { centre, radius, .. } => {
            Segment::circle(Point2::new(-centre.x, centre.y), radius, Sense::Reversed)
        }
        Segment::Arc {
            centre, start, end, ..
        } => Segment::arc(
            Point2::new(-centre.x, centre.y),
            Point2::new(-start.x, start.y),
            Point2::new(-end.x, end.y),
            Sense::Reversed,
        ),
        ref s => panic!("{s:?}"),
    };
    for (what, segs, volume) in cases {
        for (k, plane) in planes(Point3::ORIGIN).iter().enumerate() {
            for (way, segs) in [
                ("as drawn", segs.clone()),
                ("turned", turned(&segs)),
                ("beyond the axis", segs.iter().map(mirrored).collect()),
            ] {
                let name = format!("{what}, plane {k}, {way}");
                let c = chain(segs.clone());
                let made = with_cx(|cx| revolve_open(&c, &[], plane, Turn::Full, cx).unwrap());
                outward(&name, &made.body, volume);
                if c.closed() {
                    let made = with_cx(|cx| {
                        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
                        revolve_sheet(&region, plane, Turn::Full, cx).unwrap()
                    });
                    outward(&format!("{name}, as a region"), &made.body, volume);
                }
            }
        }
    }
}

/// A sheet with an open edge keeps the side its profile gives it: on the right of the profile as
/// it runs. A clockwise circle's tube along a line or a quarter turn grows inward.
#[test]
fn a_sheet_with_an_open_edge_keeps_its_profile_s_side() {
    let [plane, _] = planes(Point3::ORIGIN);
    let quarter = Turn::Partial {
        from: 0.0,
        to: FRAC_PI_2,
    };
    let area = |w: f64| PI * (TUBE + w) * (TUBE + w);
    let own = area(0.0);
    for (segs, wide) in [
        (circle(PATH), area(WALL) - own),
        (turned(&circle(PATH)), own - area(-WALL)),
    ] {
        let c = chain(segs);
        let made = with_cx(|cx| revolve_open(&c, &[], &plane, quarter, cx).unwrap());
        let got = wall("quarter", &made.body, false, Thicken::Out(mm(WALL)));
        let right = wide * FRAC_PI_2 * PATH;
        assert!(
            (got - right).abs() < 1e-6 * right,
            "quarter: {got} for {right}"
        );
    }
    // A band round the axis from a line, up or down: a whole turn, both rims free.
    for (up, right) in [
        (
            true,
            PI * ((PATH + WALL) * (PATH + WALL) - PATH * PATH) * 10.0,
        ),
        (
            false,
            PI * (PATH * PATH - (PATH - WALL) * (PATH - WALL)) * 10.0,
        ),
    ] {
        let line = lines(&[[PATH, -5.0], [PATH, 5.0]]);
        let c = chain(if up { line } else { turned(&line) });
        let made = with_cx(|cx| revolve_open(&c, &[], &plane, Turn::Full, cx).unwrap());
        let got = wall("band", &made.body, false, Thicken::Out(mm(WALL)));
        assert!(
            (got - right).abs() < 1e-6 * right,
            "band up {up}: {got} for {right}"
        );
    }
}

/// A bar with a lip over a step of its height `h`, `side` its corners in the plane of
/// [`planes`]`[1]`, whose `y` runs down the world's z; its list of sides is started `first` on,
/// and run back where `back`.
fn lipped(h: f64, first: usize, back: bool) -> Vec<Segment> {
    let mut sides = lines(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [5.0, -h],
        [-5.0, -h],
        [-5.0, 6.0],
        [5.0, 6.0],
        [5.0, 2.0],
        [0.0, 2.0],
        [0.0, 0.0],
    ]);
    sides.rotate_left(first);
    if back { turned(&sides) } else { sides }
}

/// Far from the origin a step of 0.0003 is less than what the reading of a finished solid's side
/// allows for rounding there; the side is told from the profile, so the ring looks out wherever it
/// is, whichever side is listed first and whichever way they run.
#[test]
fn a_ring_far_out_with_a_thin_step_looks_outward() {
    for (far, h) in [(0.0, 3e-4), (1e5, 3e-4), (1e6, 3e-4), (1e6, 0.03)] {
        let start = p3(PATH, 0.0, far);
        let plane = Frame::new(start, Vec3::Y, Vec3::X).unwrap();
        let round = Piece::Arc {
            centre: p3(0.0, 0.0, far),
            axis: Vec3::Z.normalized().unwrap(),
            start,
            angle: TAU,
        };
        for first in 0..8 {
            for back in [false, true] {
                let name = format!("{h} at {far}, from side {first}, back {back}");
                let ring = swept(lipped(h, first, back), &plane, &[round]);
                // each level face by its height over the start: the lip's top and underside, the
                // ledge under it and the bottom
                let mut seen = 0;
                for f in ring.faces() {
                    let scx_surface::Surface::Plane(p) = f.surface() else {
                        continue;
                    };
                    let z = p.frame().origin().z - far;
                    let up = p.frame().z().as_vec().z > 0.0;
                    let level = |at: f64| (z - at).abs() < h / 3.0;
                    let right = if level(h) || level(-2.0) {
                        true
                    } else {
                        assert!(level(0.0) || level(-6.0), "{name}: a face at {z}");
                        false
                    };
                    assert_eq!(up, right, "{name}: the face at {z}");
                    seen += 1;
                }
                assert_eq!(seen, 4, "{name}");
            }
        }
    }
}

/// A thin disc and a thin needle, `h` and `r` of the resolution's 0.00001 mm: drawn from the axis
/// nothing is put on it, so the side is told down to the thinnest that is made. A disc drawn from
/// beside the axis within the resolution moves by that over its height alone.
#[test]
fn a_thin_revolve_from_the_axis_looks_outward() {
    let zone = with_cx(|cx| cx.doc.resolution().zone().mm());
    let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    for thin in [1.5, 2.0, 3.0, 4.0, 5.0, 20.0] {
        for beside in [0.0, 0.5, 0.9] {
            let (h, x) = (thin * zone, beside * zone);
            let mut shapes = vec![("disc", [10.0, h])];
            if beside == 0.0 {
                shapes.push(("needle", [h, 40.0]));
            }
            for (what, [r, h]) in shapes {
                let drawn = lines(&[[x, 0.0], [r, 0.0], [r, h], [x, h]]);
                for (way, segs) in [("up", drawn.clone()), ("down", turned(&drawn))] {
                    let name = format!("{what} {thin} from {beside}, {way}");
                    let c = chain(segs);
                    let made = with_cx(|cx| {
                        revolve_open(&c, &[], &upright, Turn::Full, cx)
                            .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    });
                    assert_eq!(made.body.faces().count(), 3, "{name}");
                    let mut seen = 0;
                    for f in made.body.faces() {
                        match f.surface() {
                            // the two ends look away from each other
                            scx_surface::Surface::Plane(p) => {
                                let z = p.frame().origin().z;
                                let up = p.frame().z().as_vec().z > 0.0;
                                assert_eq!(up, z > 0.5 * h, "{name}: the end at {z}");
                                seen += 1;
                            }
                            scx_surface::Surface::Cylinder(c) => {
                                assert_eq!(c.sense(), Sense::Forward, "{name}: the side");
                                seen += 1;
                            }
                            s => panic!("{name}: {s:?}"),
                        }
                    }
                    assert_eq!(seen, 3, "{name}");
                }
            }
        }
    }
}
