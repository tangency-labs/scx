// Written for solidcorex. Apache-2.0.
//! A ball on the end of a round or tapered pin, or at the foot of a hole, moved or grown (rows
//! `PF12122`, `PF12126`). The wall run on meets the ball twice, and the end stays on the circle it
//! was on, however near the other one comes. Volumes by hand: the frustum up to that circle and the
//! ball's cap over it.

use super::*;
use core::f64::consts::PI;
use scx_boolean::{BooleanOp, Tool, boolean};
use scx_make::Turn;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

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
        Surface::Cylinder(_) => !ball,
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
