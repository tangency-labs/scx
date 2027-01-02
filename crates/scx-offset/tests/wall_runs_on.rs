// Written for solidcorex. Apache-2.0.
//! The flat end of a part moved out beside a wall turned from a conic, or on the extrusion of one: the wall goes on along
//! the conic, or straight where that is asked for. One on a free curve goes on straight, and what was drawn and cut off
//! comes back first. A wall turned from an arc is in `barrel_end_moved`.
//!
//! **Truth.** By hand, from the curve's own equation carried on past where it was drawn, or its tangent there.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_local::{GapCause, LocalError, LocalRefusal, Motion, ReplaceRefusal, WallEnd};
use scx_make::Turn;
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{asin, cos, ln, sin};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, MoveOptions, OffsetError, PastEnd, WallsOn, direct, offset_faces_with};
use scx_planar::{Region, Segment, Sense};
use scx_surface::{Extrusion, Procedural, Surface};

use crate::sc_b12::{
    cut, extrude_in, extrude_xy, face_at, frame, mm, p2, polygon, rel, sound, vol, with_cx,
};

/// The three operations that move an end, in the two proof modes.
const HOW: [(&str, Proofs); 3] = [
    ("offset", Proofs::Prove),
    ("direct", Proofs::Sample),
    ("local", Proofs::Sample),
];

/// `b` with its faces at `at` moved out by `d`.
fn moved(b: &Brep, at: &[[f64; 3]], d: f64, how: (&str, Proofs)) -> Result<Brep, OffsetError> {
    moved_with(b, at, d, how, MoveOptions::default())
}

/// [`moved`] with the choices of `options`.
fn moved_with(
    b: &Brep,
    at: &[[f64; 3]],
    d: f64,
    (how, proofs): (&str, Proofs),
    options: MoveOptions,
) -> Result<Brep, OffsetError> {
    let faces: Vec<FaceId> = at.iter().map(|&at| face_at(b, at)).collect();
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if how == "offset" {
        let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
        offset_faces_with(b, &asks, Join::Extend, options, &mut cx).map(|m| m.body)
    } else if how == "direct" {
        direct::move_faces_with(b, &faces, Motion::Offset(mm(d)), options, &mut cx).map(|m| m.body)
    } else {
        scx_local::move_faces_with(b, &faces, Motion::Offset(mm(d)), options, &mut cx)
            .map(|m| m.body)
            .map_err(OffsetError::Local)
    }
}

/// A cubic that would turn back 0.189 past its end if it went on as itself.
const TURNING: [[f64; 2]; 4] = [[10.0, -8.0], [11.0, 2.0], [9.5, 7.0], [9.0, 8.0]];

/// A cubic side of a prism 20 high, from the bottom of its section to the top.
struct Side([[f64; 2]; 4]);

impl Side {
    /// The prism between the side and x = 0, its wall there on the extrusion of the cubic and not on a net.
    fn on_its_definition(&self) -> Brep {
        let [a, b, c, e] = self.0.map(|p| p2(p[0], p[1]));
        let [low, top] = [self.0[0], self.0[3]];
        let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
        let segs = vec![
            l([0.0, low[1]], low),
            Segment::cubic(a, b, c, e),
            l(top, [0.0, top[1]]),
            l([0.0, top[1]], [0.0, low[1]]),
        ];
        on_definition(&extrude_xy(segs, 0.0, 20.0))
    }

    /// The prism's volume with its top moved by `d`: under the cubic carried on to where it is first that high, which
    /// is before the parameter `to`.
    fn holds(&self, d: f64, to: f64) -> f64 {
        let (x, y) = (self.0.map(|[x, _]| x), self.0.map(|[_, y]| y));
        let at = |[a, b, c, e]: [f64; 4], t: f64| {
            let s = 1.0 - t;
            s * s * s * a + 3.0 * s * s * t * b + 3.0 * s * t * t * c + t * t * t * e
        };
        let slope = |t: f64| {
            let ([a, b, c, e], s) = (y, 1.0 - t);
            3.0 * (s * s * (b - a) + 2.0 * s * t * (c - b) + t * t * (e - c))
        };
        let lo = root(&|t| at(y, t) - y[3] - d, (0.5, to));
        // Boole's rule is exact for the fifth degree
        let f = |k: f64| at(x, lo * k / 4.0) * slope(lo * k / 4.0);
        20.0 * lo / 90.0
            * (7.0 * f(0.0) + 32.0 * f(1.0) + 12.0 * f(2.0) + 32.0 * f(3.0) + 7.0 * f(4.0))
    }
}

/// `part`, a section extruded from 0 to 20, with its one wall on a spline put on the extrusion of its edge at the bottom.
fn on_definition(part: &Brep) -> Brep {
    let on = |f: FaceId| matches!(part.face(f).unwrap().surface(), Surface::Nurbs(_));
    let found = part.edges().find_map(|e| {
        let low = [e.start().point(), e.end().point()]
            .iter()
            .all(|p| p.z.abs() < 1e-9);
        let wall = e.fins().map(|x| x.face).find(|&f| on(f))?;
        low.then_some((e, wall))
    });
    let (edge, wall) = found.unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("no curve");
    };
    let up = Extent1d::new(0.0, 20.0).unwrap();
    let whole = Extrusion::new(curve, *interval, Vec3::Z, up).unwrap();
    let mut draft = part.edit();
    draft
        .edit_face(wall, |r| {
            r.surface = Surface::Procedural(Arc::new(Procedural::new(whole).unwrap()));
        })
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// The place between `lo` and `hi` where `f`, below 0 at `lo` and above it at `hi`, is 0.
fn root(f: &dyn Fn(f64) -> f64, (mut lo, mut hi): (f64, f64)) -> f64 {
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// `part`'s faces at `at` moved by each of `by`, past the place where the wall beside it ends as `end` says: refused,
/// each way and with the same largest move. That is given, in millimetres.
fn refused(what: &str, part: &Brep, at: &[[f64; 3]], by: &[f64], end: WallEnd) -> f64 {
    let mut largest = None;
    for &d in by {
        for how in HOW {
            let e = moved(part, at, d, how).map(|b| vol(&b));
            let e = e.unwrap_err();
            let said = e.to_string();
            let OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::GapDoesNotClose {
                    cause:
                        GapCause::WallEnds {
                            end: got,
                            most: Some(most),
                            ..
                        },
                    ..
                },
            ))) = e
            else {
                panic!("{what} by {d}, {how:?}: {e:?}");
            };
            assert_eq!(got, end, "{what} by {d}, {how:?}");
            assert_eq!(*largest.get_or_insert(most), most, "{what} by {d}, {how:?}");
            let most = f64::from(most) / 1000.0;
            assert!(
                said.contains(&format!("largest move is {most} mm")),
                "{said}"
            );
        }
    }
    f64::from(largest.unwrap()) / 1000.0
}

/// A wall on the extrusion of a free curve goes on straight along its end tangent, whatever is asked for.
#[test]
fn a_wall_on_the_extrusion_of_a_free_curve_goes_on_straight() {
    let part = Side(TURNING).on_its_definition();
    // 161.0 by Green's theorem, the tangent at (9, 8) falls 1 in 2
    let want = |d: f64| 20.0 * (161.0 + 9.0 * d - 0.25 * d * d);
    let by = [0.05, 0.15, 0.5, 6.0];
    moves("free", &part, &[[3.0, 8.0, 10.0]], &by, &want);
    straight("free", &part, &[[3.0, 8.0, 10.0]], &by, &want);
}

/// One drawn longer and cut off at a height of 5 gets back what was drawn first, up to 8, and goes on straight from there.
#[test]
fn what_was_drawn_and_cut_off_comes_back_first() {
    let side = Side(TURNING);
    let square = [[-30.0, 5.0], [30.0, 5.0], [30.0, 30.0], [-30.0, 30.0]];
    let over = extrude_xy(polygon(&square), -5.0, 25.0);
    let part = cut(&side.on_its_definition(), &over);
    let want = |d: f64| {
        let past = (d - 3.0).max(0.0);
        side.holds(d.min(3.0) - 3.0, 1.0) + 20.0 * (9.0 * past - 0.25 * past * past)
    };
    let (top, by) = (&[[3.0, 5.0, 10.0]], [1.0, 2.5, 4.0, 5.0]);
    moves("cut off", &part, top, &by, &want);
    straight("cut off", &part, top, &by, &want);
}

/// A wall 1 long on a parabola is followed as far as the move goes, here twelve times its length. Asked for straight it goes
/// along its tangent.
#[test]
fn a_short_wall_goes_on_along_its_parabola() {
    // x = 10 - y^2 / 20, for y from 0 to 1, held as a cubic
    let side = Side([
        [10.0, 0.0],
        [10.0, 1.0 / 3.0],
        [10.0 - 0.05 / 3.0, 2.0 / 3.0],
        [9.95, 1.0],
    ]);
    let part = side.on_its_definition();
    let along = |d: f64| 20.0 * (10.0 * (1.0 + d) - (1.0 + d) * (1.0 + d) * (1.0 + d) / 60.0);
    let (what, top) = ("a short wall", &[[3.0, 1.0, 10.0]]);
    moves(what, &part, top, &[1.0, 7.0, 12.0], &along);
    let want = |d: f64| along(0.0) + 20.0 * (9.95 * d - 0.05 * d * d);
    straight(what, &part, top, &[1.0, 7.0, 12.0], &want);
}

/// A step of another operation has no such choice and goes straight, as before.
#[test]
fn a_move_that_nobody_asked_for_goes_on_straight() {
    let part = hyperbola();
    let top = face_at(&part, [3.0, 4.0, 10.0]);
    let up = Motion::Translate(Vec3::Y * 2.0);
    let steps = [scx_local::move_faces_unread, scx_local::move_faces_alone];
    for step in steps {
        let made = with_cx(|cx| step(&part, &[top], up, cx)).unwrap().body;
        // the tangent at (7, 4) leans out 4 in 5
        let want = vol(&part) + 20.0 * (7.0 * 2.0 + 0.4 * 4.0);
        assert!(rel(vol(&made), want) < 1e-9, "{}", vol(&made));
    }
}

/// The prism between x = 0 and the hyperbola `x = 2 + sqrt(9 + y^2)` from y = 0 to 4, 20 high: a rational spline of one piece.
fn hyperbola() -> Brep {
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    // the tangents at its ends meet at (5, 1.5), and the weight 2 / sqrt(3) puts the middle on the hyperbola
    let apex = [5.0, 1.5];
    let weight = (4.0_f64 / 3.0).sqrt();
    let wall = Segment::conic(p2(5.0, 0.0), p2(apex[0], apex[1]), p2(7.0, 4.0), weight).unwrap();
    let segs = vec![
        l([0.0, 0.0], [5.0, 0.0]),
        wall,
        l([7.0, 4.0], [0.0, 4.0]),
        l([0.0, 4.0], [0.0, 0.0]),
    ];
    on_definition(&extrude_xy(segs, 0.0, 20.0))
}

/// A wall on a hyperbola goes on along it, or straight.
#[test]
fn a_wall_goes_on_along_its_hyperbola() {
    let part = hyperbola();
    let up_to = |y: f64| {
        let r = (9.0 + y * y).sqrt();
        2.0 * y + 0.5 * (y * r + 9.0 * ln((y + r) / 3.0))
    };
    let (what, top) = ("hyperbola", &[[3.0, 4.0, 10.0]]);
    moves(what, &part, top, &[-1.0, 0.5, 6.0, 40.0], &|d| {
        20.0 * up_to(4.0 + d)
    });
    // the tangent at (7, 4) rises 4 in 5
    straight(what, &part, top, &[0.5, 6.0], &|d| {
        20.0 * (up_to(4.0) + 7.0 * d + 0.4 * d * d)
    });
}

/// A prism with both its flat ends moved out beside one wall, on the ellipse `x = 5 + 6 sqrt(1 - ((y - m) / 10)^2)` from
/// y = 0 to 9: it bends back past the one end at `10 + m - 9` and past the other at `10 - m`. Whichever comes first, the
/// shorter is named, and that move is made.
#[test]
fn a_wall_between_two_moved_faces_reaches_as_far_as_its_shorter_end() {
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    for m in [4.0, 5.0] {
        let x = |y: f64| 5.0 + 6.0 * (1.0 - (y - m) * (y - m) / 100.0).sqrt();
        let wall = Segment::ellipse(
            p2(5.0, m),
            Vec2::new(6.0, 0.0),
            10.0 / 6.0,
            [p2(x(0.0), 0.0), p2(x(9.0), 9.0)],
            Sense::Forward,
        );
        let segs = vec![
            l([0.0, 0.0], [x(0.0), 0.0]),
            wall,
            l([x(9.0), 9.0], [0.0, 9.0]),
            l([0.0, 9.0], [0.0, 0.0]),
        ];
        let part = on_definition(&extrude_xy(segs, 0.0, 20.0));
        let up_to = |y: f64| {
            let s = (y - m) / 10.0;
            5.0 * y + 30.0 * (s * (1.0 - s * s).sqrt() + asin(s))
        };
        let want = |d: f64| 20.0 * (up_to(9.0 + d) - up_to(-d));
        let what = format!("between two, {m}");
        let both = &[[3.0, 0.0, 10.0], [3.0, 9.0, 10.0]];
        moves(&what, &part, both, &[0.2, 3.0], &want);
        let most = refused(&what, &part, both, &[5.5, 20.0], WallEnd::BendsBack);
        assert!((4.98..5.0).contains(&most), "{most}");
        moves(&what, &part, both, &[most], &want);
    }
}

/// [`moves`] with the walls asked to go on straight, by either name a saved feature may have for it.
fn straight(what: &str, part: &Brep, at: &[[f64; 3]], by: &[f64], want: &dyn Fn(f64) -> f64) {
    let saved = [WallsOn::Straight.into(), PastEnd::AsBefore.into()];
    for (&d, options) in by.iter().zip(saved.iter().cycle()) {
        for how in HOW {
            let what = format!("{what} straight by {d}, {how:?}, {options:?}");
            let made = moved_with(part, at, d, how, *options);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(rel(vol(&made), want(d)) < 1e-9, "{what}: {}", vol(&made));
            sound(&what, &made);
        }
    }
}

/// `part`'s faces at `at` moved by each of `by`, each way: the volume is `want` of the step, on a clean body.
fn moves(what: &str, part: &Brep, at: &[[f64; 3]], by: &[f64], want: &dyn Fn(f64) -> f64) {
    assert!(rel(vol(part), want(0.0)) < 1e-9, "{what}");
    for &d in by {
        for how in HOW {
            let what = format!("{what} by {d}, {how:?}");
            let made = moved(part, at, d, how);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(rel(vol(&made), want(d)) < 1e-9, "{what}: {}", vol(&made));
            sound(&what, &made);
        }
    }
}

/// An arch whose two ends both stand on the moved flat, turned: a ring under half an ellipse about (8, 0), 4 wide
/// and 5 high, cut off at a height of 1. Its section above `h` is `20 (acos(s) - s sqrt(1 - s^2))`, `s = h / 5`.
#[test]
fn both_ends_of_an_arch_stay_on_its_ellipse() {
    let x = 4.0 * (1.0_f64 - 0.04).sqrt();
    let (a, b) = (p2(8.0 + x, 1.0), p2(8.0 - x, 1.0));
    let segs = vec![
        Segment::ellipse(
            p2(8.0, 0.0),
            Vec2::new(0.0, 5.0),
            0.8,
            [a, b],
            Sense::Forward,
        ),
        Segment::line(b, a),
    ];
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let part = with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    });
    let want = |d: f64| {
        let s = (1.0 - d) / 5.0;
        2.0 * PI * 8.0 * 20.0 * (PI / 2.0 - asin(s) - s * (1.0 - s * s).sqrt())
    };
    let (flat, by) = (&[[8.0, 0.0, 1.0]], [-0.5, 0.1, 0.5, 4.0]);
    moves("arch", &part, flat, &by, &want);
}

/// The same walls not turned but extruded, and one with a leaned cap, are as they were. The arc runs on round
/// itself; a cubic, which has no shape of its own past its end, along its tangent there.
#[test]
fn the_ends_of_extruded_walls_are_as_before() {
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let wall = |side: Segment, x: f64| {
        let segs = vec![
            l([0.0, -8.0], [10.0, -8.0]),
            side,
            l([x, 8.0], [0.0, 8.0]),
            l([0.0, 8.0], [0.0, -8.0]),
        ];
        extrude_xy(segs, 0.0, 20.0)
    };
    // x = -5 + sqrt(289 - y^2)
    let arc = Segment::arc(p2(-5.0, 0.0), p2(10.0, -8.0), p2(10.0, 8.0), Sense::Forward);
    let up_to = |y: f64| -5.0 * y + (y * (289.0 - y * y).sqrt() + 289.0 * asin(y / 17.0)) / 2.0;
    let want = |d: f64| 20.0 * (up_to(8.0 + d) - up_to(-8.0));
    let by = [-1.0, -0.5, 0.5, 1.0];
    moves("arc", &wall(arc, 10.0), &[[3.0, 8.0, 10.0]], &by, &want);

    // 177.05 by Green's theorem; the tangent at (9, 8) falls 3 in 4
    let cubic = Segment::cubic(p2(10.0, -8.0), p2(13.0, -3.0), p2(12.0, 4.0), p2(9.0, 8.0));
    let want = |d: f64| 20.0 * (177.05 + 9.0 * d - 0.375 * d * d);
    moves(
        "cubic",
        &wall(cubic, 9.0),
        &[[3.0, 8.0, 10.0]],
        &[0.5, 1.0],
        &want,
    );

    // one that would bend back 0.19 past its end if it went on as the cubic it is; 161.0 by Green's theorem, the
    // tangent at (9, 8) falls 1 in 2
    let [a, b, c, e] = TURNING.map(|p| p2(p[0], p[1]));
    let want = |d: f64| 20.0 * (161.0 + 9.0 * d - 0.25 * d * d);
    moves(
        "turning cubic",
        &wall(Segment::cubic(a, b, c, e), 9.0),
        &[[3.0, 8.0, 10.0]],
        &[0.1, 0.25, 2.0, 6.0],
        &want,
    );

    // an ellipse 10 by 8, 10 high on its axis under a cap that leans 3 in 4
    let (e, w, v) = (p2(5.0, 0.0), p2(-5.0, 0.0), Vec2::new(5.0, 0.0));
    let half = |ends| Segment::ellipse(p2(0.0, 0.0), v, 0.8, ends, Sense::Forward);
    let lean = frame([0.0, 0.0, 10.0], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]);
    let square = [[-30.0, -30.0], [30.0, -30.0], [30.0, 30.0], [-30.0, 30.0]];
    let off = extrude_in(&lean, polygon(&square), vec![], 0.0, 40.0);
    let part = cut(
        &extrude_xy(vec![half([e, w]), half([w, e])], 0.0, 30.0),
        &off,
    );
    let want = |d: f64| 20.0 * PI * (10.0 + d / 0.8);
    moves(
        "leaned cap",
        &part,
        &[[0.0, 1.0, 9.25]],
        &[-1.0, 0.3, 2.0],
        &want,
    );
}

/// The arc `(-4 + 10 cos t, 7.2 sin t)` of an ellipse from (6, 0) to (2, -5.76), turned all the way or in part. It is
/// upright at (6, 0), and goes on there with its radius falling again, to the axis at 6.599.
#[test]
fn a_wall_turned_from_an_ellipse_goes_on_round_the_ellipse() {
    let (top, low) = (p2(6.0, 0.0), p2(2.0, -5.76));
    let round = Segment::ellipse(
        p2(-4.0, 0.0),
        Vec2::new(10.0, 0.0),
        0.72,
        [top, low],
        Sense::Reversed,
    );
    let segs = vec![
        Segment::line(p2(0.0, 0.0), top),
        round,
        Segment::line(low, p2(0.0, -5.76)),
        Segment::line(p2(0.0, -5.76), p2(0.0, 0.0)),
    ];
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    // the integral of `(10 sqrt(1 - (z / 7.2)^2) - 4)^2`
    let whole = |z: f64| {
        let s = z / 7.2;
        let circle = 0.5 * 7.2 * (s * (1.0 - s * s).sqrt() + asin(s));
        100.0 * (z - z * z * z / (3.0 * 7.2 * 7.2)) - 80.0 * circle + 16.0 * z
    };
    for turn in [2.0 * PI, PI, 2.0] {
        let how = if turn > 6.0 {
            Turn::Full
        } else {
            Turn::Partial {
                from: 0.0,
                to: turn,
            }
        };
        let part = with_cx(|cx| {
            let region = Region::new(segs.clone(), vec![], cx.doc.resolution()).unwrap();
            scx_make::revolve(&region, &f, how, cx).unwrap().body
        });
        let want = |d: f64| turn / 2.0 * (whole(d) - whole(-5.76));
        let at = &[[2.0 * cos(turn / 2.0), 2.0 * sin(turn / 2.0), 0.0]];
        moves(
            &format!("turned by {turn}"),
            &part,
            at,
            &[-0.27, 0.5, 2.0, 5.0, 6.5],
            &want,
        );
        // the axis is at 7.2 sin(acos(0.4)) = 6.5989
        let what = format!("turned by {turn} to its axis");
        let most = refused(&what, &part, at, &[6.7, 12.0], WallEnd::Axis);
        assert!((6.58..6.5989).contains(&most), "{most}");
        moves(&what, &part, at, &[most], &want);
        // the tangent is upright: a cylinder of radius 6 above the old end, past the height of the axis too
        let want = |d: f64| want(0.0) + turn / 2.0 * 36.0 * d;
        straight(&what, &part, at, &[0.5, 2.0, 6.7], &want);
    }
}
