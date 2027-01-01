// Written for solidcorex. Apache-2.0.
//! A round on the upright corner of a step that stands out over the rounded corner of the block
//! under it.
//!
//! The round is large enough to take all of the overhang away, so both its rails come down on the
//! block's top, past the small free underside of the step's corner, and the round ends flush there.
//! The part is its own mirror image in y, and the two corners are rounded one at a time: which side
//! of the edge comes first differs between them, and what is taken may not.
//!
//! **Truth.** The round takes the step's height times the area between its section's two sides and
//! the arc of the round: with a flat front `r^2 (1 - pi / 4)`, with a front that is an arc about a
//! point on the middle line [`arched`].

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The block: its front, half its width, its height, and the radius of its upright corners.
const BLOCK: [f64; 4] = [32.0, 15.0, 6.0, 7.0];
/// The step: its back, the x and y of its corners, and its height over the block.
const STEP: [f64; 4] = [10.0, 29.5, 14.5, 2.0];
/// The radius of the step's front where it is an arc.
const FRONT: f64 = 100.0;
const R: f64 = 4.0;
/// The block's corner cut straight, so that the step stands out over it by 2.5 along its side, less
/// than the round's rail is in from the corner, and by 5.5 along its front, more than that.
const SLANT: [[f64; 2]; 2] = [[27.0 - 0.5 / 2.2, 15.0], [32.0, 3.5]];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn prism(outline: Vec<Segment>, [from, to]: [f64; 2], over: bool) -> Brep {
    let [from, to] = if over { [-to, -from] } else { [from, to] };
    let outline = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    with_cx(|cx| extrude(&outline, &at, span, cx)).unwrap().body
}

/// Where the centre of the arched front is on the x axis.
fn centre() -> f64 {
    let [_, x, y, _] = STEP;
    x - (FRONT * FRONT - y * y).sqrt()
}

/// The block with the step on it, the step's front flat or an arc; `over` turns it over in z, `slant` cuts the
/// block's corners straight in place of round.
fn part(arc: bool, over: bool, slant: bool) -> Brep {
    let p = Point2::new;
    let [x, y, top, r] = BLOCK;
    // where the block's corner leaves its side and meets its front, at y > 0
    let [from, to] = if slant {
        SLANT
    } else {
        [[x - r, y], [x, y - r]]
    };
    let corner = |a: [f64; 2], b: [f64; 2], side: f64| {
        let (a, b) = (p(a[0], side * a[1]), p(b[0], side * b[1]));
        if slant {
            Segment::line(a, b)
        } else {
            Segment::arc(p(x - r, side * (y - r)), a, b, Sense::Forward)
        }
    };
    let block = prism(
        vec![
            Segment::line(p(0.0, -y), p(from[0], -from[1])),
            corner(from, to, -1.0),
            Segment::line(p(to[0], -to[1]), p(to[0], to[1])),
            corner(to, from, 1.0),
            Segment::line(p(from[0], from[1]), p(0.0, y)),
            Segment::line(p(0.0, y), p(0.0, -y)),
        ],
        [0.0, top],
        over,
    );
    let [back, x, y, high] = STEP;
    let front = if arc {
        Segment::arc(p(centre(), 0.0), p(x, -y), p(x, y), Sense::Forward)
    } else {
        Segment::line(p(x, -y), p(x, y))
    };
    let step = prism(
        vec![
            Segment::line(p(back, -y), p(x, -y)),
            front,
            Segment::line(p(x, y), p(back, y)),
            Segment::line(p(back, y), p(back, -y)),
        ],
        [top, top + high],
        over,
    );
    with_cx(|cx| boolean(&block, &step, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The area the round takes of the section where the front is an arc about `c` on the middle line:
/// the four-sided figure of the corner, the two feet and the round's centre, with the sliver
/// between the front and its chord, less the round's sector.
fn arched() -> f64 {
    let [_, x, y, _] = STEP;
    let c = centre();
    let (reach, up) = (FRONT - R, y - R);
    let o = [c + (reach * reach - up * up).sqrt(), up];
    let on_front = [
        c + (o[0] - c) * FRONT / (FRONT - R),
        o[1] * FRONT / (FRONT - R),
    ];
    let ring = [[x, y], [o[0], y], o, on_front];
    let next = ring.iter().cycle().skip(1);
    let twice: f64 = ring
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    let turn = atan2(y, x - c) - atan2(o[1], o[0] - c);
    let sliver = 0.5 * FRONT * FRONT * (turn - sin(turn));
    // from square to the side round to the foot on the front
    let sector = 0.5 * R * R * (std::f64::consts::FRAC_PI_2 - atan2(o[1], o[0] - c));
    0.5 * twice.abs() + sliver - sector
}

/// Rounds the step's corners on the `sides` of the middle, in that order, and holds what that takes
/// to `want` at each.
fn holds((arc, over, slant): (bool, bool, bool), sides: &[f64], want: f64) {
    let body = part(arc, over, slant);
    let [_, x, y, high] = STEP;
    let corner = |side: f64| {
        let on = |p: Point3| (p.x - x).abs() < 1e-9 && (p.y - side * y).abs() < 1e-9;
        let e = body
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()));
        e.unwrap().id()
    };
    let ask = BlendAsk {
        edges: sides.iter().map(|s| corner(*s)).collect(),
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let what = format!("sides {sides:?}, turned over {over}");
    let got = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    let took = vol(&body) - vol(&got);
    let want = want * high * sides.iter().map(|_| 1.0).sum::<f64>();
    assert!(
        (took - want).abs() < 1e-6,
        "{what}: took {took}, not {want}"
    );
}

fn flat() -> f64 {
    R * R * (1.0 - std::f64::consts::FRAC_PI_4)
}

/// The step's front flat, each corner alone.
#[test]
fn a_round_that_takes_an_overhang_away_is_the_same_at_both_corners() {
    holds((false, false, false), &[1.0], flat());
    holds((false, false, false), &[-1.0], flat());
}

/// The step's front an arc, each corner alone.
#[test]
fn a_round_beside_an_arched_front_is_the_same_at_both_corners() {
    holds((true, false, false), &[1.0], arched());
    holds((true, false, false), &[-1.0], arched());
}

/// The part turned over: the overhang is at the edge's other end.
#[test]
fn a_round_that_takes_an_overhang_away_is_the_same_at_either_end() {
    holds((false, true, false), &[1.0], flat());
    holds((true, true, false), &[-1.0], arched());
}

/// Both corners in one request, picked in either order.
#[test]
fn rounds_that_take_two_overhangs_away_are_the_same_in_either_order() {
    holds((false, false, false), &[1.0, -1.0], flat());
    holds((true, false, false), &[-1.0, 1.0], arched());
}

/// One rail comes down on the block, the other on the end face's own edge. A guard: this end was
/// built before rails that land on the block were told apart.
#[test]
fn a_round_with_one_rail_on_the_block_is_the_same_at_both_corners() {
    holds((false, false, true), &[1.0], flat());
    holds((false, false, true), &[-1.0], flat());
}
