// Written for solidcorex. Apache-2.0.
//! A ball on the end of a round or tapered pin, or at the foot of a hole, moved or grown (rows
//! `PF12122`, `PF12126`). The wall run on meets the ball twice, and the end stays on the circle it
//! was on, however near the other one comes. Volumes by hand: the frustum up to that circle and the
//! ball's cap over it.

use super::*;
use core::f64::consts::PI;
use scx_boolean::{BooleanOp, Tool, boolean};
use scx_make::Turn;
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use std::sync::Arc;

/// A wall of radius `foot` at `z = 0` that loses `slope` a height, up to `rim`, with a ball of
/// radius `ball` on it.
#[derive(Clone, Copy)]
struct Pin {
    foot: f64,
    slope: f64,
    rim: f64,
    ball: f64,
}

const STRAIGHT: Pin = Pin {
    foot: 6.0,
    slope: 0.0,
    rim: 15.0,
    ball: 10.0,
};
const NARROWING: Pin = Pin {
    foot: 9.0,
    slope: 0.2,
    rim: 15.0,
    ball: 10.0,
};
const WIDENING: Pin = Pin {
    foot: 4.5,
    slope: -0.1,
    rim: 15.0,
    ball: 10.0,
};

impl Pin {
    fn radius(self, z: f64) -> f64 {
        self.foot - self.slope * z
    }

    /// How far the ball's centre lies under the rim.
    fn under(self) -> f64 {
        let r = self.radius(self.rim);
        (self.ball * self.ball - r * r).sqrt()
    }

    /// The solid with its ball moved up by `up` and grown by `grown`.
    fn volume(self, up: f64, grown: f64) -> f64 {
        let (centre, ball) = (self.rim - self.under() + up, self.ball + grown);
        // (foot - slope z)^2 + (z - centre)^2 = ball^2, the higher root
        let a = 1.0 + self.slope * self.slope;
        let b = self.foot * self.slope + centre;
        let c = self.foot * self.foot + centre * centre - ball * ball;
        let z = (b + (b * b - a * c).sqrt()) / a;
        let (r, cap) = (self.radius(z), centre + ball - z);
        let wall = PI * z * (self.foot * self.foot + self.foot * r + r * r) / 3.0;
        wall + PI * cap * cap * (3.0 * ball - cap) / 3.0
    }

    /// The outline turned as one body.
    fn turned(self, cx: &mut Cx<'_>) -> Brep {
        let [foot, rim] = [(self.foot, 0.0), (self.radius(self.rim), self.rim)].map(at);
        let (low, high) = (at((0.0, 0.0)), at((0.0, self.top())));
        let arc = Segment::arc(self.centre(), rim, high, Sense::Forward);
        let sides = [(low, foot), (foot, rim)].map(|(a, b)| Segment::line(a, b));
        turn(vec![sides[0], sides[1], arc, Segment::line(high, low)], cx)
    }

    /// A drum with this pin, upside down, cut out of its top at the height 0.
    fn hole(self, cx: &mut Cx<'_>) -> Brep {
        let down = |(x, y): (f64, f64)| at((x, -y));
        let [mouth, rim] = [(self.foot, 0.0), (self.radius(self.rim), self.rim)].map(down);
        let deep = down((0.0, self.top()));
        let [low, out, up] = [(0.0, DEEP), (WIDE, DEEP), (WIDE, 0.0)].map(down);
        let c = self.centre();
        let arc = Segment::arc(Point2::new(c.x, -c.y), rim, deep, Sense::Reversed);
        let line = Segment::line;
        let sides = vec![
            line(low, out),
            line(out, up),
            line(up, mouth),
            line(mouth, rim),
            arc,
            line(deep, low),
        ];
        turn(sides, cx)
    }

    fn centre(self) -> Point2 {
        at((0.0, self.rim - self.under()))
    }

    fn top(self) -> f64 {
        self.rim - self.under() + self.ball
    }
}

/// The drum a hole is in.
const WIDE: f64 = 20.0;
const DEEP: f64 = 80.0;

fn at((x, y): (f64, f64)) -> Point2 {
    Point2::new(x, y)
}

fn turn(outline: Vec<Segment>, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
    let up = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    scx_make::revolve(&region, &up, Turn::Full, cx)
        .unwrap()
        .body
}

/// The straight pin with a ball's cap joined on, the cap's seam and the wall's apart.
fn joined(cx: &mut Cx<'_>) -> Brep {
    let p = STRAIGHT;
    let wall = scx_make::cylinder(&frame(0., 0., 0.), mm(p.foot), mm(p.rim), cx);
    let across = Frame::new(
        Point3::new(0., 0., p.rim - p.under()),
        Vec3::Z,
        Vec3::new(-3., 4., 0.),
    );
    let ball = scx_make::sphere(&across.unwrap(), mm(p.ball), cx)
        .unwrap()
        .body;
    let over = scx_make::block(&frame(-20., -20., p.rim), [mm(40.); 3], cx)
        .unwrap()
        .body;
    let cap = boolean(&ball, &over, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    boolean(&wall.unwrap().body, &cap, BooleanOp::Union, cx)
        .unwrap()
        .body
}

fn ball(b: &Brep) -> FaceId {
    let mut balls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)));
    balls.next().unwrap().id()
}

/// `b` with its ball moved by `by`, through the plain move and through the direct edit; each body
/// clean, and its volume `want`.
fn both(b: &Brep, by: Motion, want: f64, cx: &mut Cx<'_>) {
    let pick = [ball(b)];
    let plain = scx_local::move_faces(b, &pick, by, cx).unwrap().body;
    let edit = direct::move_faces(b, &pick, by, cx).unwrap().body;
    for made in [plain, edit] {
        assert_eq!(made.faces().len(), b.faces().len());
        let v = valid(&made, cx);
        assert!((v - want).abs() < 1e-7 * want, "{by:?}: {v}, not {want}");
    }
}

fn up(z: f64) -> Motion {
    Motion::Translate(Vec3::new(0., 0., z))
}

/// Up to the ball's centre passing the old rim (8), at it, past it, past twice that, and far on.
#[test]
fn a_ball_end_moved_past_its_own_centre_keeps_the_pin() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for b in [STRAIGHT.turned(cx), joined(cx)] {
        for d in [-4.0, 2.0, 7.99999, 8.0, 8.00001, 11.0, 16.0, 25.0, 80.0] {
            // 540 pi up to the rim, and a cap 2 high
            let want = PI * (540.0 + 36.0 * d + 112.0 / 3.0);
            assert!((want - STRAIGHT.volume(d, 0.0)).abs() < 1e-9 * want);
            both(&b, up(d), want, cx);
        }
    }
}

/// On a taper the other circle lies on the wall's old edge from the first step.
#[test]
fn a_ball_end_on_a_taper_moves_and_grows_on_its_own_circle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for pin in [NARROWING, WIDENING] {
        let b = pin.turned(cx);
        for d in [-1.0, 0.5, 1.0, 2.0, 9.0, 14.0] {
            both(&b, up(d), pin.volume(d, 0.0), cx);
        }
        for g in [0.5, 1.0, 2.0, 4.0] {
            let want = pin.volume(0.0, g);
            both(&b, Motion::Offset(mm(g)), want, cx);
            let pick = [(ball(&b), mm(g))];
            let grown = scx_offset::offset_faces(&b, &pick, scx_offset::Join::Extend, cx).unwrap();
            let v = valid(&grown.body, cx);
            assert!((v - want).abs() < 1e-7 * want, "grown {g}: {v}, not {want}");
        }
    }
}

#[test]
fn a_holes_ball_end_goes_deeper_on_its_own_circle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    let drum = PI * WIDE * WIDE * DEEP;
    for pin in [STRAIGHT, NARROWING, WIDENING] {
        let b = pin.hole(cx);
        for d in [2.0, 8.00001, 14.0] {
            both(&b, up(-d), drum - pin.volume(d, 0.0), cx);
        }
    }
}

/// A pin that ends on its ball's lower circle, the ball wider than the pin over it, stays there.
#[test]
fn a_knob_stays_on_the_circle_under_its_middle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    // the ball's middle 8 over the rim at 15: what is left of it is the ball less a cap 2 high
    let [low, foot, rim] = [(0.0, 0.0), (6.0, 0.0), (6.0, 15.0)].map(at);
    let high = at((0.0, 33.0));
    let arc = Segment::arc(at((0.0, 23.0)), rim, high, Sense::Forward);
    let line = Segment::line;
    let sides = vec![line(low, foot), line(foot, rim), arc, line(high, low)];
    let b = turn(sides, cx);
    for d in [-14.0, -9.0, -2.0, 3.0, 20.0] {
        let want = PI * (540.0 + 36.0 * d + 4000.0 / 3.0 - 112.0 / 3.0);
        both(&b, up(d), want, cx);
    }
}

/// A pin whose wall is two halves of an ellipse, `across` by 5, under a ball. Each half runs on past
/// its ends as a flat strip, over which the ball's upper and lower crossing are one closed curve:
/// at the height where the two are as far from the old rim as each other, too, the end stays on the
/// upper one. The pin only gets longer: its volume grows by its section's area a height.
#[test]
fn a_pin_of_two_halves_keeps_its_upper_end() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for (across, moves) in [
        (6.0, &[2.0, 8.0, 8.00001][..]),
        (5.0, &[2.0, 11.0, 16.0][..]),
    ] {
        let half = |from: f64, to: f64| {
            let ends = [(from, 0.0), (to, 0.0)].map(at);
            let long = scx_num::vector2d::Vec2::new(across, 0.0);
            Segment::ellipse(at((0.0, 0.0)), long, 5.0 / across, ends, Sense::Forward)
        };
        let outline = vec![half(across, -across), half(-across, across)];
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, mm(40.0));
        let column = scx_make::extrude(&region, &frame(0., 0., 0.), span, cx)
            .unwrap()
            .body;
        let round = scx_make::sphere(&frame(0., 0., 12.), mm(10.0), cx)
            .unwrap()
            .body;
        let low = scx_make::block(&frame(-20., -20., 0.), [mm(40.0), mm(40.0), mm(15.0)], cx)
            .unwrap()
            .body;
        let tool = boolean(&low, &round, BooleanOp::Union, cx).unwrap().body;
        let b = boolean(&column, &tool, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let was = valid(&b, cx);
        for &d in moves {
            both(&b, up(d), was + PI * across * 5.0 * d, cx);
        }
    }
}

/// The heights of the ends of the edges between the ball and the pin's wall.
fn rim(b: &Brep) -> Vec<f64> {
    let on = |f: FaceId, ball: bool| match b.face(f).unwrap().surface() {
        Surface::Sphere(_) => ball,
        Surface::Cylinder(_) | Surface::Nurbs(_) => !ball,
        _ => false,
    };
    b.edges()
        .filter(|e| [false, true].map(|x| e.fins().any(|f| on(f.face, x))) == [true, true])
        .flat_map(|e| [e.start().point().z, e.end().point().z])
        .collect()
}

/// A ball of radius 1000 on a pin that meets it at a sine of `s`: the two circles are `2000 s` apart,
/// 1.8 at 0.0009, and only `500 s^2` deep between them, however square ball and wall look. The rim
/// goes up by what the ball does, on the whole pin and on one cut in half, whose rim ends on a flat
/// face. The other circle is 4 mm3 of 5e9 away: the rim's height tells, not the volume.
#[test]
fn a_pin_almost_as_wide_as_its_ball_keeps_its_circle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for (ball_radius, s) in [
        (10.0, 0.002),
        (1000.0, 0.0011),
        (1000.0, 0.001),
        (1000.0, 0.0009),
        (1000.0, 0.0003),
    ] {
        let pin = Pin {
            foot: ball_radius * (1.0_f64 - s * s).sqrt(),
            slope: 0.0,
            rim: 1.5 * ball_radius,
            ball: ball_radius,
        };
        let whole = pin.turned(cx);
        let wide = 3.0 * ball_radius;
        let corner = frame(-wide, 0., -wide);
        let side = scx_make::block(&corner, [mm(2.0 * wide), mm(wide), mm(3.0 * wide)], cx)
            .unwrap()
            .body;
        let half = boolean(&whole, &side, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        for b in [whole, half] {
            for d in [0.1, 4.0, -4.0] {
                let pick = [ball(&b)];
                let plain = scx_local::move_faces(&b, &pick, up(d), cx).unwrap().body;
                let edit = direct::move_faces(&b, &pick, up(d), cx).unwrap().body;
                for made in [plain, edit] {
                    valid(&made, cx);
                    let at = rim(&made);
                    assert!(!at.is_empty());
                    for z in at {
                        let want = pin.rim + d;
                        assert!((z - want).abs() < 1e-6, "{s}, up {d}: {z}, not {want}");
                    }
                }
            }
        }
    }
}

/// The straight pin with wall and ball split by a plane through its axis: four faces meet at each end
/// of the split and of the old seam. Their corner takes the upper circle too, past the height where the lower one is the
/// nearer (8 and on).
#[test]
fn a_pin_split_along_its_axis_keeps_its_upper_end() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    let p = STRAIGHT;
    let pin = p.turned(cx);
    let round: Vec<FaceId> = pin
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let across = Frame::new(Point3::ORIGIN, Vec3::new(3.0, 4.0, 0.0), Vec3::Z).unwrap();
    let plane = Surface::Plane(scx_surface::Plane::new(across));
    let whole = scx_boolean::split_faces(&pin, &round, &[Tool::Surface(&plane)], cx)
        .unwrap()
        .body;
    let balls: Vec<FaceId> = whole
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    let faces = |v: &scx_brep::Vertex<'_>| {
        let on = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>());
        on.collect::<std::collections::BTreeSet<_>>().len()
    };
    let four = whole.vertices().filter(|v| faces(v) == 4).count();
    // The old seam parts one of the two halves again.
    assert_eq!((balls.len(), four), (3, 3));
    for d in [2.0, 7.9, 8.0, 9.0, 20.0, -2.0] {
        let want = p.volume(d, 0.0);
        let plain = scx_local::move_faces(&whole, &balls, up(d), cx);
        let edit = direct::move_faces(&whole, &balls, up(d), cx);
        for made in [plain.unwrap().body, edit.unwrap().body] {
            assert_eq!(made.faces().len(), whole.faces().len());
            let v = valid(&made, cx);
            assert!((v - want).abs() < 1e-7 * want, "{d}: {v}, not {want}");
        }
    }
}

/// A half ball on a rod of its own radius, 7, or at the foot of such a hole, the wall as it was made
/// and as a net (#2747). The ball grown by `g` meets the wall again `sqrt((7 + g)^2 - 49)` over its
/// middle and as far under it: the wall runs on to the upper circle. The plain move and the direct
/// edit refuse the made wall's round by name.
#[test]
fn a_half_ball_grown_runs_its_wall_on() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    let pin = Pin {
        foot: 7.0,
        slope: 0.0,
        rim: 15.0,
        ball: 7.0,
    };
    let drum = PI * WIDE * WIDE * DEEP;
    for (made, hole) in [(pin.turned(cx), false), (pin.hole(cx), true)] {
        let wall = made
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(7.0)))
            .unwrap()
            .id();
        let net = scx_local::convert_faces(&made, &[wall], cx).unwrap();
        for (b, is_net) in [(&made, false), (&net.done.body, true)] {
            for g in [1.0, 3.0, 10.0] {
                let solid = pin.volume(0.0, g);
                let (want, by) = if hole { (drum - solid, -g) } else { (solid, g) };
                let pick = [(ball(b), mm(by))];
                let grown =
                    scx_offset::offset_faces(b, &pick, scx_offset::Join::Extend, cx).unwrap();
                let v = valid(&grown.body, cx);
                assert!((v - want).abs() < 1e-7 * want, "grown {g}: {v}, not {want}");
                if is_net {
                    both(b, Motion::Offset(mm(by)), want, cx);
                }
            }
        }
    }
}

/// A dome on a rod of radius `rod`, its ball's middle `under` over the rim, the wall made or a net. With
/// it the height of the ball's middle and its radius. `down`: all of it upside down, so that the wall's
/// seam starts at the rim and does not end there.
fn domed((rod, under): (f64, f64), down: bool, net: bool, cx: &mut Cx<'_>) -> (Brep, f64, f64) {
    let line = Segment::line;
    let (r, long) = ((rod * rod + under * under).sqrt(), 3.0 * rod);
    let centre = long + under;
    let lie = |(x, y): (f64, f64)| at((x, if down { -y } else { y }));
    let [low, foot, rim] = [(0.0, 0.0), (rod, 0.0), (rod, long)].map(lie);
    let [high, middle] = [(0.0, centre + r), (0.0, centre)].map(lie);
    let sides = if down {
        let arc = Segment::arc(middle, high, rim, Sense::Forward);
        vec![arc, line(rim, foot), line(foot, low), line(low, high)]
    } else {
        let arc = Segment::arc(middle, rim, high, Sense::Forward);
        vec![line(low, foot), line(foot, rim), arc, line(high, low)]
    };
    let made = turn(sides, cx);
    let wall = |f: FaceId| matches!(made.face(f).unwrap().surface(), Surface::Cylinder(_));
    let from = made
        .edges()
        .find(|x| x.fins().all(|f| wall(f.face)))
        .map(|x| x.start().point().z)
        .unwrap();
    assert!((from - if down { -long } else { 0.0 }).abs() < 1e-9 * long);
    if !net {
        return (made, centre, r);
    }
    let mut walls = made.faces();
    let wall = walls.find(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let wall = [wall.unwrap().id()];
    let b = scx_local::convert_faces(&made, &wall, cx)
        .unwrap()
        .done
        .body;
    (b, centre, r)
}

/// Domes on rods, grown (#1561): up to a half ball the rim is on the ball's upper circle and stays there,
/// over it on the lower one. Circles nearer each other than 1e-5 are one, and the dome is a half ball:
/// the ball's middle less than 5e-6 over the rim. Exactly 1e-5 apart they are two. The rim's height
/// tells, by hand, and a net for a wall gives the same body.
#[test]
fn a_dome_higher_than_half_a_ball_keeps_the_circle_under_its_middle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    let turn = [(4.99e-6, true), (5e-6, false), (5.01e-6, false)];
    let far = [
        (-5.25, true),
        (-1e-4, true),
        (0.0, true),
        (1e-9, true),
        (1e-6, true),
        (0.0125, false),
        (4.0, false),
    ];
    let mut cases: Vec<_> = far.map(|x| (5.0, x, false)).to_vec();
    for (rod, down) in [(0.7, false), (5.0, false), (250.0, false), (5.0, true)] {
        cases.extend(turn.map(|x| (rod, x, down)));
    }
    cases.extend([far[0], far[2], far[6]].map(|x| (5.0, x, true)));
    for (rod, (under, upper), down) in cases {
        let walls = [false, true].map(|net| domed((rod, under), down, net, cx));
        for g in [0.002 * rod, 1.6 * rod] {
            let [made, net] = walls.each_ref().map(|(b, centre, r)| {
                let pick = [(ball(b), mm(g))];
                let grown =
                    scx_offset::offset_faces(b, &pick, scx_offset::Join::Extend, cx).unwrap();
                let half = ((r + g) * (r + g) - rod * rod).sqrt();
                let want = centre + if upper { half } else { -half };
                let ends = rim(&grown.body);
                assert!(!ends.is_empty());
                for z in ends {
                    let off = (z.abs() - want).abs();
                    assert!(off < 1e-5, "{rod}, {under}, {down}, {g}: {z}, not {want}");
                }
                valid(&grown.body, cx)
            });
            let off = (made - net).abs();
            assert!(
                off < 1e-7 * made,
                "{rod}, {under}, {down}: {made}, net {net}"
            );
        }
    }
}

/// Review 1411E: the rim's vertex records that it is known to 1e-6 and nothing is moved. That says nothing
/// of how far apart the two circles are: the grown dome keeps the circle it has without the record. By hand
/// as above, on both walls, the wall's seam ending at the rim or, `down`, starting there.
fn recorded_rim(down: bool) {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for (under, upper) in [
        (0.0, true),
        (4e-6, true),
        (5e-6, false),
        (6e-6, false),
        (10e-6, false),
        (20e-6, false),
    ] {
        for net in [false, true] {
            let (plain, centre, r) = domed((5.0, under), down, net, cx);
            let mut draft = plain.edit();
            let on_rim = plain
                .vertices()
                .filter(|v| (v.point().z.abs() - 15.0).abs() < 1e-9);
            let mut count = 0;
            for v in on_rim {
                draft.vertex_mut(v.id()).unwrap().accuracy = Some(Arc::new(Recorded {
                    acc: Accuracy::new(mm(1e-6)).unwrap(),
                    basis: Basis::Measured,
                }));
                count += 1;
            }
            assert_eq!(count, 1);
            let known = draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0;
            let half = ((r + 1.0) * (r + 1.0) - 25.0).sqrt();
            let want = centre + if upper { half } else { -half };
            for b in [&plain, &known] {
                let pick = [(ball(b), mm(1.0))];
                let join = scx_offset::Join::Extend;
                let grown = scx_offset::offset_faces(b, &pick, join, cx).unwrap().body;
                let mut bodies = vec![grown];
                if net {
                    let moved = scx_local::move_faces(b, &[ball(b)], Motion::Offset(mm(1.0)), cx);
                    bodies.push(moved.unwrap().body);
                }
                for b in &bodies {
                    let ends = rim(b);
                    assert!(!ends.is_empty());
                    for z in ends {
                        assert!(
                            (z.abs() - want).abs() < 1e-5,
                            "{under}, {net}: {z}, not {want}"
                        );
                    }
                    valid(b, cx);
                }
            }
        }
    }
}

#[test]
fn a_recorded_rim_at_the_end_of_its_wall_keeps_its_circle() {
    recorded_rim(false);
}

#[test]
fn a_recorded_rim_at_the_start_of_its_wall_keeps_its_circle() {
    recorded_rim(true);
}

/// The ball of a dome as a net, whose bend at the rim says which circle it is on. Up to a half ball the rim
/// goes to the upper one, a good deal over it to the lower one. A little over, where 0.6.0 took the
/// upper one without a word, the lower one is not reached yet: refused by name, and never the upper one.
#[test]
fn a_dome_on_a_net_never_takes_the_other_circle() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for (under, upper, built) in [
        (-1e-3, true, true),
        (0.0, true, true),
        (6e-6, false, false),
        (20e-6, false, false),
        (1e-3, false, false),
        (0.5, false, true),
    ] {
        let (made, centre, r) = domed((5.0, under), false, false, cx);
        let top = ball(&made);
        let done = scx_local::convert_faces(&made, &[top], cx).unwrap().done;
        for g in [0.1, 1.0] {
            let half = ((r + g) * (r + g) - 25.0).sqrt();
            let want = centre + if upper { half } else { -half };
            let join = scx_offset::Join::Extend;
            let grown = scx_offset::offset_faces(&done.body, &[(top, mm(g))], join, cx);
            let b = match grown {
                Ok(b) => b.body,
                Err(e) => {
                    let named = format!("{e:?}").contains("OtherCrossing");
                    assert!(!built && named, "{under}, {g}: {e:?}");
                    continue;
                }
            };
            let on_ball = |e: &scx_brep::Edge<'_>| e.fins().any(|x| x.face == top);
            let ends: Vec<f64> = b
                .edges()
                .filter(|e| on_ball(e) && e.fins().any(|x| x.face != top))
                .flat_map(|e| [e.start().point().z, e.end().point().z])
                .collect();
            assert!(!ends.is_empty(), "{under}, {g}");
            for z in ends {
                assert!((z - want).abs() < 2e-6, "{under}, {g}: {z}, not {want}");
            }
        }
    }
}

/// A rod joined to a ball a hair wider, its middle at the middle of the rod's top: by the stored numbers the
/// ball meets the wall `e` over the rim and as far under it, and stands off it by a millionth of that. That
/// is a half ball, and grown it takes the upper circle at every such `e`, also where the two are exactly the
/// resolution apart, on both walls.
#[test]
fn a_ball_joined_to_its_rod_takes_one_circle_at_every_size() {
    let mut px = PlainCx::new();
    let doc = Document::default();
    let cx = &mut px.cx(&doc);
    for e in [0.0, 3e-6, 5e-6, 9e-6] {
        let r = 5.0 + e * e / 10.0;
        let rod = scx_make::cylinder(&frame(0., 0., 0.), mm(5.0), mm(15.0), cx);
        let whole = scx_make::sphere(&frame(0., 0., 15.0), mm(r), cx);
        let made = boolean(
            &rod.unwrap().body,
            &whole.unwrap().body,
            BooleanOp::Union,
            cx,
        );
        let made = made.unwrap().body;
        let mut walls = made.faces();
        let wall = walls.find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let net = scx_local::convert_faces(&made, &[wall.unwrap().id()], cx).unwrap();
        for g in [0.05, 1.0] {
            let want = 15.0 + ((r + g) * (r + g) - 25.0).sqrt();
            for b in [&made, &net.done.body] {
                let pick = [(ball(b), mm(g))];
                let join = scx_offset::Join::Extend;
                let grown = scx_offset::offset_faces(b, &pick, join, cx).unwrap().body;
                let ends = rim(&grown);
                assert!(!ends.is_empty());
                for z in ends {
                    assert!((z - want).abs() < 1e-5, "{e}, {g}: {z}, not {want}");
                }
                valid(&grown, cx);
            }
        }
    }
}
