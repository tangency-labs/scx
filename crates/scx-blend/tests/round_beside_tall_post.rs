// Written for solidcorex. Apache-2.0.
//! A round of a short plate's top edge that ends at a post standing higher than the plate (row
//! `PF12843`, issue #3566).
//!
//! **The part.** A plate `x` -2.5 to `x1`, `y` 0 to 12, `z` 0 to 30, joined with an upright cylinder of
//! radius 8 about (-2.5, 6), `z` 0 to `h`. The edge at `y` = 0 runs from the post to the plate's end;
//! the post cuts the edge at `x1` in two, and the piece from `y` = 0 is taken.
//!
//! **What is right.** The post's wall stands there above the plate, so the round ends on it whatever
//! [`SurfaceExtension`] says of faces that stop. The choice is the caller's only where the post is
//! level with the plate.
//!
//! **Truth.** The round takes the plate less the post: at each distance `t` from the edge's wall the
//! depth `r - sqrt(2 r t - t^2)` times the length of plate left beside the post there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EndStyle, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::relations;

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const CHOICES: [SurfaceExtension; 3] = [
    SurfaceExtension::Tangent,
    SurfaceExtension::Follow,
    SurfaceExtension::FollowUnlessLevel,
];
const POST: f64 = 8.0;
const TOP: f64 = 30.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The plate to `x1` joined with the post to `h`.
fn part(x1: f64, h: f64) -> Brep {
    let mm = Length::from_mm;
    let at = |y| Frame::new(Point3::new(-2.5, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let size = [mm(x1 + 2.5), mm(12.0), mm(TOP)];
        let plate = scx_make::block(&at(0.0), size, cx).unwrap().body;
        let post = scx_make::cylinder(&at(6.0), mm(POST), mm(h), cx)
            .unwrap()
            .body;
        boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
    })
}

/// The plate to `x1` joined with a post of the outline `post`, in the plate's own `x` and `y`, to `h`.
fn part_with(x1: f64, post: Vec<Segment>, h: f64) -> Brep {
    let mm = Length::from_mm;
    let at = Frame::new(Point3::new(-2.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let size = [mm(x1 + 2.5), mm(12.0), mm(TOP)];
        let plate = scx_make::block(&at, size, cx).unwrap().body;
        let region = Region::new(post, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(h));
        let post = scx_make::extrude(&region, &Frame::WORLD, span, cx);
        let post = post.unwrap().body;
        boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
    })
}

const AXIS: Point2 = Point2::new(-2.5, 6.0);

/// The post's outline as arcs that begin at the points `at` round it, counter-clockwise.
fn arcs(at: &[Point2]) -> Vec<Segment> {
    let next = at.iter().cycle().skip(1);
    (at.iter().zip(next))
        .map(|(&a, &b)| Segment::arc(AXIS, a, b, Sense::Forward))
        .collect()
}

/// The point where the post's wall crosses the edge at `y` = 0, and the one opposite.
fn at_the_pick() -> [Point2; 2] {
    let x = chord(6.0);
    [Point2::new(AXIS.x + x, 0.0), Point2::new(AXIS.x - x, 12.0)]
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Pick {
    /// The edge at `y` = 0.
    Side,
    /// The piece of the edge at `x1` from `y` = 0 to the post.
    End,
}

/// The top edge through the point the pick is known by.
fn picked(b: &Brep, pick: Pick, x1: f64) -> EdgeId {
    let mut all = b.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let m = curve.point(interval.mid());
        (m.z - TOP).abs() < 1e-6
            && match pick {
                Pick::Side => m.y.abs() < 1e-6 && m.x > 0.0,
                Pick::End => (m.x - x1).abs() < 1e-6 && m.y < 6.0,
            }
    });
    let one = all.next().unwrap().id();
    assert!(all.next().is_none());
    one
}

/// The integral of `f` over `[a, b]`, the steps crowded toward both ends.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 20_000_u32;
    let at = |i: u32| {
        let u = (f64::from(i) + 0.5) / f64::from(n);
        let t = u * u * (3.0 - 2.0 * u);
        f(a + (b - a) * t) * 6.0 * u * (1.0 - u) / f64::from(n) * (b - a)
    };
    (0..n).map(at).sum()
}

/// Half the post's chord at `d` from its axis.
fn chord(d: f64) -> f64 {
    (POST * POST - d * d).max(0.0).sqrt()
}

/// The part's volume with the round of `r` (`0`: as it is).
fn truth(x1: f64, h: f64, pick: Pick, r: f64) -> f64 {
    let w = x1 + 2.5;
    let shared = integral(|y| w.min(chord(y - 6.0)), 0.0, 12.0);
    let whole = (PI * POST * POST + 12.0 * w - shared) * TOP + PI * POST * POST * (h - TOP);
    let left = |t: f64| match pick {
        Pick::Side => w - chord(t - 6.0),
        Pick::End => 6.0 - chord(w - t),
    };
    let depth = |t: f64| r - (2.0 * r * t - t * t).max(0.0).sqrt();
    whole - integral(|t| left(t).max(0.0) * depth(t), 0.0, r)
}

fn volume_of(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, rel, &mut scratch, &mut budget, &Stop::new());
    got.unwrap().value
}

fn rounded(b: &Brep, edge: EdgeId, r: f64, end: SurfaceExtension, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        surface_extension: end,
        ..BlendOptions::default()
    };
    with_cx(proofs, |cx| {
        let made = blend_with(b, std::slice::from_ref(&ask), &opts, cx);
        made.unwrap_or_else(|e| panic!("{r} {end:?} {proofs:?}: {e}"))
            .done
            .body
    })
}

fn holds(x1: f64, h: f64, pick: Pick, r: f64) {
    holds_on(&part(x1, h), (x1, h, pick, r));
}

/// [`holds`] on `b`, the same part with its faces divided otherwise.
fn holds_on(b: &Brep, (x1, h, pick, r): (f64, f64, Pick, f64)) {
    let edge = picked(b, pick, x1);
    let want = truth(x1, h, pick, r);
    for end in CHOICES {
        for proofs in MODES {
            let what = format!("x1 {x1} h {h} {pick:?} r {r} {end:?} {proofs:?}");
            let made = rounded(b, edge, r, end, proofs);
            let got = volume_of(&made);
            assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
            let found = with_cx(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
            let found = found.unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
        }
    }
}

/// On both sides of the sizes at which the round's inner line passes the place where the plate's end
/// meets the post, 3.8306, and of the 4.15 up to which the round once ended flat.
#[test]
fn the_side_edge_ends_on_the_post_at_every_size() {
    for r in [2.0, 3.8, 3.84, 4.0, 4.15, 4.2, 5.0] {
        holds(5.2, 40.0, Pick::Side, r);
    }
}

#[test]
fn the_end_edge_ends_on_the_post_at_every_size() {
    for r in [2.0, 2.5, 3.0, 3.8, 4.2, 5.0, 5.9] {
        holds(5.2, 40.0, Pick::End, r);
    }
}

#[test]
fn a_little_higher_post_and_other_plates_are_the_same() {
    for (x1, h, pick, r) in [
        (5.2, 30.01, Pick::Side, 4.0),
        (5.2, 31.0, Pick::Side, 4.0),
        (5.0, 40.0, Pick::End, 3.0),
        (3.5, 40.0, Pick::Side, 3.0),
        (4.5, 40.0, Pick::Side, 4.0),
        (7.0, 40.0, Pick::Side, 4.0),
    ] {
        holds(x1, h, pick, r);
    }
}

/// A post level with the plate stops at its wall, so the end is the caller's to choose, as before.
#[test]
fn at_a_level_post_the_choice_still_decides() {
    let b = part(20.0, TOP);
    let edge = picked(&b, Pick::Side, 20.0);
    let on_post = truth(20.0, TOP, Pick::Side, 3.0);
    for proofs in MODES {
        let of = |end| volume_of(&rounded(&b, edge, 3.0, end, proofs));
        let follow = of(SurfaceExtension::Follow);
        assert!((follow - on_post).abs() < 2e-4, "{proofs:?}: {follow}");
        let tangent = of(SurfaceExtension::Tangent);
        assert!(
            (tangent - on_post - 0.251918).abs() < 2e-4,
            "{proofs:?}: {tangent}"
        );
    }
}

/// The post's wall in two faces that part where it meets the pick: one stands on the plate, the other
/// runs down beside it. It is one wall all the same.
#[test]
fn a_post_divided_at_the_pick_is_one_wall() {
    for (r, h) in [
        (3.0, 40.0),
        (3.84, 40.0),
        (4.0, 40.0),
        (4.15, 30.01),
        (5.0, 40.0),
    ] {
        let b = part_with(5.2, arcs(&at_the_pick()), h);
        holds_on(&b, (5.2, h, Pick::Side, r));
    }
    // where the wall leaves the plate's end
    let v = Point2::new(5.2, 6.0 - chord(7.7));
    let opposite = Point2::new(2.0 * AXIS.x - v.x, 2.0 * AXIS.y - v.y);
    let b = part_with(5.2, arcs(&[v, opposite]), 40.0);
    for r in [2.5, 4.0, 5.0] {
        holds_on(&b, (5.2, 40.0, Pick::End, r));
    }
}

#[test]
fn a_post_divided_elsewhere_is_too() {
    for turn in [20.0_f64, 77.0, 196.31] {
        let (s, c) = turn.to_radians().sin_cos();
        let at = [1.0, -1.0].map(|k| Point2::new(AXIS.x + k * POST * c, AXIS.y + k * POST * s));
        let b = part_with(5.2, arcs(&at), 40.0);
        holds_on(&b, (5.2, 40.0, Pick::Side, 4.0));
        holds_on(&b, (5.2, 40.0, Pick::End, 4.0));
    }
}

/// The same circle as rational quadratics, four from the pick round: walls stored as nets, which are
/// the cylinder they lie on.
#[test]
fn a_post_of_nets_divided_at_the_pick_is_one_wall() {
    let [v, _] = at_the_pick();
    let d = v - AXIS;
    // the quarter turns of the pick's point about the axis, and the corners between them
    let turned = |k: usize| [d, Vec2::new(-d.y, d.x), -d, Vec2::new(d.y, -d.x)][k % 4];
    let post = (0..4).map(|k| {
        let (a, b) = (turned(k), turned(k + 1));
        Segment::conic(AXIS + a, AXIS + a + b, AXIS + b, 0.5_f64.sqrt()).unwrap()
    });
    let b = part_with(5.2, post.collect(), 40.0);
    holds_on(&b, (5.2, 40.0, Pick::Side, 4.0));
}

/// The volume of `b` with the round of `r` up to a wall at `x` = `wall(y)`.
fn round_to(b: &Brep, r: f64, wall: impl Fn(f64) -> f64) -> f64 {
    let depth = |t: f64| r - (2.0 * r * t - t * t).max(0.0).sqrt();
    volume_of(b) - integral(|y| (5.2 - wall(y)).max(0.0) * depth(y), 0.0, r)
}

/// `x` of the circle on the pick's side at `y`, and of its tangent where it meets the pick.
fn circle(y: f64) -> f64 {
    AXIS.x + chord(y - 6.0)
}

fn tangent(y: f64) -> f64 {
    let x = chord(6.0);
    AXIS.x + x + y * 6.0 / x
}

/// The outline that is the circle up to the pick, then an arc about `centre` to `end`, and back over the
/// plate at `y` = 9.
fn circle_then_arc(centre: Point2, end: Point2, sense: Sense) -> Vec<Segment> {
    let [v, _] = at_the_pick();
    let left = Point2::new(2.0 * AXIS.x - v.x, 0.0);
    let (over, back) = (Point2::new(end.x, 9.0), Point2::new(left.x, 9.0));
    let mut out = vec![
        Segment::arc(AXIS, left, v, Sense::Forward),
        Segment::arc(centre, v, end, sense),
    ];
    if end.y < 9.0 {
        out.push(Segment::line(end, over));
    }
    out.extend([Segment::line(over, back), Segment::line(back, left)]);
    out
}

fn all_give(b: &Brep, r: f64, wants: [f64; 3]) {
    let edge = picked(b, Pick::Side, 5.2);
    for proofs in MODES {
        for (end, want) in CHOICES.into_iter().zip(wants) {
            let got = volume_of(&rounded(b, edge, r, end, proofs));
            assert!(
                (got - want).abs() < 2e-4,
                "{end:?} {proofs:?}: {got} for {want}"
            );
        }
    }
}

/// At a crease the wall beside the plate stops, and another stands on it. That one alone ends the round, whatever is
/// asked: the wall beside the plate carried on, or its tangent plane, would keep a fin of the plate
/// that no wall stands on (row `PF13029`). Until then this test held the fins.
#[test]
fn at_a_crease_the_wall_over_the_plate_ends_the_round() {
    let [v, _] = at_the_pick();
    let centre = Point2::new(v.x - 9.0, 63.0_f64.sqrt());
    let post = circle_then_arc(
        centre,
        Point2::new(centre.x + 12.0, centre.y),
        Sense::Forward,
    );
    let b = part_with(5.2, post, 40.0);
    let wall = |y: f64| centre.x + (144.0 - (y - centre.y).powi(2)).sqrt();
    let r = 4.5;
    let want = round_to(&b, r, wall);
    let flat = round_to(&b, r, |y| tangent(y).max(wall(y)));
    assert!(flat - want > 0.1);
    all_give(&b, r, [want; 3]);
}

/// The circle runs on smoothly into a flatter one, and into one that bends the other way. Neither the
/// circle nor, at the second, its tangent plane stands out of the wall.
#[test]
fn a_round_wall_that_runs_on_flatter_is_kept_whole() {
    let [v, _] = at_the_pick();
    let n = (v - AXIS) * (1.0 / POST);
    let r = 4.0;
    let flatter = v - n * 12.0;
    let post = circle_then_arc(
        flatter,
        Point2::new(flatter.x + 12.0, flatter.y),
        Sense::Forward,
    );
    let b = part_with(5.2, post, 40.0);
    let wall = |y: f64| flatter.x + (144.0 - (y - flatter.y).powi(2)).sqrt();
    all_give(&b, r, [round_to(&b, r, wall); 3]);
    let other = v + n * 12.0;
    let wall = |y: f64| other.x - (144.0 - (y - other.y).powi(2)).max(0.0).sqrt();
    let post = circle_then_arc(other, Point2::new(wall(2.5), 2.5), Sense::Reversed);
    let b = part_with(5.2, post, 40.0);
    all_give(&b, r, [round_to(&b, r, wall); 3]);
}

/// The same at a crease however slight, on either side of straight on (row `PF13029`): the wall that stands over
/// the plate ends the round, and no choice brings back the fin this test held before.
#[test]
fn at_a_slight_crease_the_wall_over_the_plate_ends_the_round() {
    let [v, _] = at_the_pick();
    let n = (v - AXIS) * (1.0 / POST);
    for (big, turn) in [11.0, 8.0]
        .into_iter()
        .flat_map(|big| [0.51, 0.48, 0.01, 0.001].map(|t| (big, t)))
        .flat_map(|(big, t)| [(big, t), (big, -t)])
    {
        let (s, c) = f64::to_radians(turn).sin_cos();
        let centre = v - Vec2::new(c * n.x - s * n.y, s * n.x + c * n.y) * big;
        let end = Point2::new(centre.x + big, centre.y);
        let b = part_with(5.2, circle_then_arc(centre, end, Sense::Forward), 40.0);
        let wall = |y: f64| centre.x + (big * big - (y - centre.y).powi(2)).sqrt();
        let r = 4.0;
        let want = round_to(&b, r, wall);
        assert!(round_to(&b, r, |y| tangent(y).max(wall(y))) - want > 0.1);
        all_give(&b, r, [want; 3]);
    }
}

/// What a blend that may be refused gives, where it gives anything.
fn gives_only(b: &Brep, r: f64, end: SurfaceExtension, proofs: Proofs, want: f64) {
    let ask = BlendAsk {
        edges: vec![picked(b, Pick::Side, 5.2)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        surface_extension: end,
        ..BlendOptions::default()
    };
    let made = with_cx(proofs, |cx| {
        blend_with(b, std::slice::from_ref(&ask), &opts, cx)
    });
    match made {
        Ok(made) => {
            let got = volume_of(&made.done.body);
            assert!(
                (got - want).abs() < 2e-4,
                "{end:?} {proofs:?}: {got} for {want}"
            );
        }
        Err(e) => println!("{end:?} {proofs:?}: {e}"),
    }
}

/// The circle runs on smoothly into a parabola, no plane and no cylinder. How that bends isn't read, so no
/// flat end is made for the post; asked to follow, the round does.
#[test]
fn a_wall_that_is_not_read_gets_no_made_end() {
    let [v, _] = at_the_pick();
    let slope = 6.0 / chord(6.0);
    let wall = |y: f64| v.x + slope * y - 0.07 * y * y;
    let left = Point2::new(2.0 * AXIS.x - v.x, 0.0);
    let (far, back) = (Point2::new(wall(9.0), 9.0), Point2::new(left.x, 9.0));
    let apex = Point2::new(v.x + slope * 4.5, 4.5);
    let post = vec![
        Segment::arc(AXIS, left, v, Sense::Forward),
        Segment::conic(v, apex, far, 1.0).unwrap(),
        Segment::line(far, back),
        Segment::line(back, left),
    ];
    let b = part_with(5.2, post, 40.0);
    let want = round_to(&b, 4.0, wall);
    assert!(round_to(&b, 4.0, tangent) - want > 0.1);
    for proofs in MODES {
        for end in CHOICES {
            gives_only(&b, 4.0, end, proofs, want);
        }
        let got = volume_of(&rounded(
            &b,
            picked(&b, Pick::Side, 5.2),
            4.0,
            SurfaceExtension::Follow,
            proofs,
        ));
        assert!((got - want).abs() < 2e-4, "{proofs:?}: {got} for {want}");
    }
}

/// A wall in front of the plate runs on into the circle on it, flat or as an arc of 12, smoothly or at a slight
/// crease: neither that wall carried on nor its tangent plane is the post's, and no blend ends there.
#[test]
fn a_front_that_runs_on_rounder_is_not_carried_on() {
    let [v, _] = at_the_pick();
    let n = (v - AXIS) * (1.0 / POST);
    let slope = 6.0 / chord(6.0);
    let flat = |t: f64| Point2::new(v.x - 5.0 * t * slope, -5.0);
    let big = v - n * 12.0;
    let low = Point2::new(big.x + (144.0 - 11.5_f64.powi(2)).sqrt(), big.y - 11.5);
    let top = Point2::new(AXIS.x, 14.0);
    for (from, first) in [
        (flat(1.0), Segment::line(flat(1.0), v)),
        (flat(0.99), Segment::line(flat(0.99), v)),
        (flat(1.01), Segment::line(flat(1.01), v)),
        (low, Segment::arc(big, low, v, Sense::Forward)),
    ] {
        let post = vec![
            first,
            Segment::arc(AXIS, v, top, Sense::Forward),
            Segment::line(top, Point2::new(-12.0, 14.0)),
            Segment::line(Point2::new(-12.0, 14.0), Point2::new(-12.0, from.y)),
            Segment::line(Point2::new(-12.0, from.y), from),
        ];
        let b = part_with(5.2, post, 40.0);
        for proofs in MODES {
            for end in CHOICES {
                gives_only(&b, 4.0, end, proofs, round_to(&b, 4.0, circle));
            }
        }
    }
}

/// The post round over the plate, its front beside the plate flat and turned by `turn` degrees from the round
/// wall's tangent at the pick: to more upright where that is positive.
fn front(turn: f64) -> Vec<Segment> {
    let [v, _] = at_the_pick();
    let (s, c) = turn.to_radians().sin_cos();
    let (x, y) = (6.0 / POST, chord(6.0) / POST);
    let way = Vec2::new(x * c - y * s, x * s + y * c);
    let low = v - way * (5.0 / way.y);
    let left = (low.x - 3.0).min(-12.0);
    let top = Point2::new(AXIS.x, 14.0);
    vec![
        Segment::line(low, v),
        Segment::arc(AXIS, v, top, Sense::Forward),
        Segment::line(top, Point2::new(left, 14.0)),
        Segment::line(Point2::new(left, 14.0), Point2::new(left, -5.0)),
        Segment::line(Point2::new(left, -5.0), low),
    ]
}

/// The part less a chamfer of `d` up to a wall at `x` = `wall(y)`.
fn chamfer_to(b: &Brep, d: f64, wall: impl Fn(f64) -> f64) -> f64 {
    volume_of(b) - integral(|y| (5.2 - wall(y)).max(0.0) * (d - y), 0.0, d)
}

/// The blend of the pick of `b` as asked, whole in the full check and of the volume `want`.
fn is_whole(b: &Brep, (size, section): (Size, Section), want: f64, what: &str) {
    for end in CHOICES {
        for proofs in MODES {
            let ask = BlendAsk {
                edges: vec![picked(b, Pick::Side, 5.2)],
                size: size.clone(),
                section,
            };
            let opts = BlendOptions {
                surface_extension: end,
                ..BlendOptions::default()
            };
            let made = with_cx(proofs, |cx| {
                blend_with(b, std::slice::from_ref(&ask), &opts, cx)
            });
            let made = made.unwrap_or_else(|e| panic!("{what} {end:?} {proofs:?}: {e}"));
            let got = volume_of(&made.done.body);
            assert!(
                (got - want).abs() < 2e-4,
                "{what} {end:?} {proofs:?}: {got} for {want}"
            );
            let found = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&made.done.body, cx, Scope::Full)
            });
            let found = found.unwrap();
            assert!(found.is_clean(), "{what} {end:?} {proofs:?}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
        }
    }
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(Length::from_mm(r)), Section::Circle)
}

/// Row `PF13029`, issue #3759: the front beside the plate is flat, and turned by a small angle from the round wall
/// over it. The round wall alone ends the round: at 4 the front carried on kept 0.34 mm3 of the plate at
/// 3 degrees, and 3.81 mm3 at -30.
#[test]
fn a_flat_front_beside_the_plate_keeps_none_of_it() {
    for turn in [-30.0, -3.0, 3.0, 14.0, 40.0] {
        let b = part_with(5.2, front(turn), 40.0);
        for r in [1.0, 2.0, 4.0] {
            let want = round_to(&b, r, circle);
            is_whole(&b, round(r), want, &format!("front {turn} r {r}"));
        }
    }
}

#[test]
fn a_chamfer_beside_a_flat_front_is_the_same() {
    for (turn, d) in [(3.0, 2.0), (3.0, 4.0), (-10.0, 3.0)] {
        let b = part_with(5.2, front(turn), 40.0);
        let size = Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d)));
        let want = chamfer_to(&b, d, circle);
        is_whole(
            &b,
            (size, Section::Chord),
            want,
            &format!("{turn} chamfer {d}"),
        );
    }
}

/// The round wall beside the plate and the flat one over it.
#[test]
fn a_flat_wall_over_the_plate_ends_the_round_too() {
    let [v, _] = at_the_pick();
    for turn in [-20.0_f64, 20.0] {
        let (s, c) = turn.to_radians().sin_cos();
        let (x, y) = (6.0 / POST, chord(6.0) / POST);
        let way = Vec2::new(x * c - y * s, x * s + y * c);
        let slope = way.x / way.y;
        let left = Point2::new(2.0 * AXIS.x - v.x, 0.0);
        let far = Point2::new(v.x + 9.0 * slope, 9.0);
        let back = Point2::new(left.x, 9.0);
        let post = vec![
            Segment::arc(AXIS, left, v, Sense::Forward),
            Segment::line(v, far),
            Segment::line(far, back),
            Segment::line(back, left),
        ];
        let b = part_with(5.2, post, 40.0);
        let want = round_to(&b, 4.0, |y| v.x + slope * y);
        is_whole(&b, round(4.0), want, &format!("swapped {turn}"));
    }
}

/// Every face stored as a net, and the post taken first in the join.
#[test]
fn nets_and_the_other_order_give_the_same() {
    for turn in [-10.0, 3.0] {
        let b = part_with(5.2, front(turn), 40.0);
        let want = round_to(&b, 4.0, circle);
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        is_whole(&nets, round(4.0), want, &format!("nets {turn}"));
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(-2.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let other = with_cx(Proofs::Prove, |cx| {
            let plate = scx_make::block(&at, [mm(7.7), mm(12.0), mm(TOP)], cx);
            let plate = plate.unwrap().body;
            let region = Region::new(front(turn), vec![], cx.doc.resolution()).unwrap();
            let post = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(40.0)), cx);
            let post = post.unwrap().body;
            boolean(&post, &plate, BooleanOp::Union, cx).unwrap().body
        });
        is_whole(&other, round(4.0), want, &format!("other order {turn}"));
    }
}

/// The part as issue #3759 words it: the plate, an upright cylinder and an upright prism whose front meets the
/// cylinder at the plate's side, joined in each order. The cylinder's seam runs down the post.
#[test]
fn the_part_of_the_issue_joined_in_any_order() {
    let mm = Length::from_mm;
    let ring = [
        [-2.311018, -5.0],
        [2.791503, 0.0],
        [-2.5, 6.0],
        [-2.5, 13.0],
        [-12.0, 13.0],
        [-12.0, -5.0],
    ];
    let at = |i: usize| Point2::new(ring[i % 6][0], ring[i % 6][1]);
    let foot = |y: f64| Frame::new(Point3::new(-2.5, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let bodies = with_cx(Proofs::Prove, |cx| {
        let plate = scx_make::block(&foot(0.0), [mm(7.7), mm(12.0), mm(TOP)], cx);
        let round = scx_make::cylinder(&foot(6.0), mm(POST), mm(40.0), cx);
        let sides = (0..6).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let prism = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(40.0)), cx);
        [
            plate.unwrap().body,
            round.unwrap().body,
            prism.unwrap().body,
        ]
    });
    for [a, b, c] in [[1, 2, 0], [0, 1, 2], [0, 2, 1]] {
        let part = with_cx(Proofs::Prove, |cx| {
            let two = boolean(&bodies[a], &bodies[b], BooleanOp::Union, cx).unwrap();
            boolean(&two.body, &bodies[c], BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        for r in [1.0, 4.0] {
            let want = round_to(&part, r, circle);
            is_whole(&part, round(r), want, &format!("issue {a}{b}{c} r {r}"));
        }
    }
}

/// A chamfer of `d` on `edges`.
fn chamfer_of(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }
}

/// What a chamfer of `d` on `edges` gives, or the refusal's words.
fn chamfered(b: &Brep, edges: &[EdgeId], d: f64, proofs: Proofs) -> Result<Brep, String> {
    let ask = chamfer_of(edges, d);
    let made = with_cx(proofs, |cx| {
        blend_with(b, std::slice::from_ref(&ask), &BlendOptions::default(), cx)
    });
    made.map(|m| m.done.body).map_err(|e| e.to_string())
}

/// The post leaves the plate's end at `y` = `far` and a chamfer a little deeper than that cuts plate with no post on
/// it, 0.04 by 0.011 at its widest: that patch is not kept. No volume tells it, so the point in it is asked.
#[test]
fn the_plate_behind_the_post_is_cut_too() {
    let far = 6.0 + chord(7.7);
    let b = part_with(5.2, front(3.0), 40.0);
    for past in [-0.01, 0.0001, 0.002, 0.04, 0.12] {
        let d = far + past;
        let want = chamfer_to(&b, d, circle);
        for proofs in MODES {
            let made = match chamfered(&b, &[picked(&b, Pick::Side, 5.2)], d, proofs) {
                Ok(made) => made,
                Err(e) => {
                    println!("{past} {proofs:?}: {e}");
                    assert!(past > 0.0, "{past} {proofs:?}: {e}");
                    continue;
                }
            };
            let got = volume_of(&made);
            assert!(
                (got - want).abs() < 2e-7,
                "{past} {proofs:?}: {got} for {want}"
            );
            let at = Point3::new(5.2 - 0.05 * past, far + 0.5 * past, TOP - 0.25 * past);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let found = scx_bodyq::classify_point(&made, at, &mut budget, &stop).unwrap();
            if past > 0.001 {
                let out = scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE);
                assert_eq!(found, out, "{past} {proofs:?}");
            }
        }
    }
}

/// A post across the plate's edge from `z` = 5, 2.5 wide there and wider over the plate, so that one front in three
/// walls stands before the plate for both ends. A chamfer of 1 has room to run on into it and one of 4 has not. Asked
/// together they give what is right or a refusal, the same in both orders.
#[test]
fn two_edges_at_one_front_are_decided_together() {
    let ring = [
        (-1.25, -4.0),
        (-0.75, -4.0),
        (1.25, 0.0),
        (2.85, 8.0),
        (-2.85, 8.0),
        (-1.25, 0.0),
    ];
    let ring = ring.map(|(x, y)| Point2::new(x, y));
    let next = ring.iter().cycle().skip(1);
    let post: Vec<Segment> = (ring.iter().zip(next))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let mm = Length::from_mm;
    let b = with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-9.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&at, [mm(18.0), mm(12.0), mm(TOP)], cx);
        let region = Region::new(post, vec![], cx.doc.resolution()).unwrap();
        let post = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(5.0), mm(40.0)), cx);
        let (plate, post) = (plate.unwrap().body, post.unwrap().body);
        boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
    });
    let edge = |side: f64| {
        let mut all = b.edges().filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.mid());
            (m.z - TOP).abs() < 1e-6 && m.y.abs() < 1e-6 && m.x * side > 2.0
        });
        let one = all.next().unwrap().id();
        assert!(all.next().is_none());
        one
    };
    let taken = |d: f64| integral(|y| (7.75 - 0.2 * y) * (d - y), 0.0, d);
    let whole = volume_of(&b);
    let (right, left) = (edge(1.0), edge(-1.0));
    for proofs in MODES {
        let gives = |picks: &[(EdgeId, f64)]| {
            let asks: Vec<BlendAsk> = picks.iter().map(|&(e, d)| chamfer_of(&[e], d)).collect();
            let made = with_cx(proofs, |cx| {
                blend_with(&b, &asks, &BlendOptions::default(), cx)
            });
            let made = made.map_err(|e| e.to_string());
            println!("{proofs:?} {:?}: {:?}", picks, made.as_ref().err());
            let got = made.ok().map(|m| volume_of(&m.done.body));
            let want = whole - picks.iter().map(|p| taken(p.1)).sum::<f64>();
            if let Some(got) = got {
                assert!(
                    (got - want).abs() < 1e-6,
                    "{proofs:?} {picks:?}: {got} for {want}"
                );
            }
            got.is_some()
        };
        for e in [right, left] {
            assert!(gives(&[(e, 1.0)]), "{proofs:?}");
            gives(&[(e, 4.0)]);
        }
        for (one, other) in [(1.0, 1.0), (1.0, 4.0), (4.0, 1.0)] {
            let (one, other) = ((right, one), (left, other));
            assert_eq!(gives(&[one, other]), gives(&[other, one]), "{proofs:?}");
        }
    }
}

/// A grant too small ends the blend as spent and gives no other answer.
#[test]
fn a_small_grant_is_spent_and_nothing_else() {
    let b = part_with(5.2, front(3.0), 40.0);
    let want = round_to(&b, 2.0, circle);
    let ask = BlendAsk {
        edges: vec![picked(&b, Pick::Side, 5.2)],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let run = |grant: Option<u64>| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = grant.map_or(settings, |g| settings.with_budget(g));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(
            &b,
            std::slice::from_ref(&ask),
            &BlendOptions::default(),
            &mut cx,
        )
    };
    let work = run(None).unwrap().done.report.work;
    let mut spent = 0;
    for n in 1..=16 {
        match run(Some(work * n / 16)) {
            Ok(made) => assert!((volume_of(&made.done.body) - want).abs() < 2e-4, "{n}"),
            Err(e) => {
                assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{n}: {e}");
                spent += 1;
            }
        }
    }
    assert!(spent > 4, "{spent}");
}

/// How much wider the post of [`widening`] is for each millimetre of height.
const GROWTH: f64 = 0.1;

/// The plate and a post that widens upwards, 36 high: a cone of radius [`POST`] at the plate's top, its seam at
/// `seam` degrees, joined with an upright prism that ends flat at the pick. The prism stands before the plate's side
/// alone, or goes on `inside` the cone, with a corner that the plate hides.
fn widening(seam: f64, inside: bool) -> Brep {
    let mm = Length::from_mm;
    let [v, _] = at_the_pick();
    let low = Point2::new(-2.311_018, -5.0);
    let corners = if inside {
        vec![
            low,
            v,
            AXIS,
            Point2::new(AXIS.x, 13.0),
            Point2::new(-12.0, 13.0),
            Point2::new(-12.0, -5.0),
        ]
    } else {
        vec![low, v, Point2::new(-12.0, 0.0), Point2::new(-12.0, -5.0)]
    };
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let sides: Vec<_> = sides.take(corners.len()).collect();
    with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-2.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&at, [mm(7.7), mm(12.0), mm(TOP)], cx);
        let plate = plate.unwrap().body;
        let (s, c) = seam.to_radians().sin_cos();
        let at = Point3::new(AXIS.x, AXIS.y, 0.0);
        let at = Frame::new(at, Vec3::Z, Vec3::X * c + Vec3::Y * s).unwrap();
        let radii = [mm(POST - GROWTH * TOP), mm(POST + GROWTH * 6.0)];
        let cone = scx_make::cone(&at, radii, mm(36.0), cx).unwrap().body;
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let prism = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(36.0)), cx);
        let prism = prism.unwrap().body;
        let post = boolean(&cone, &prism, BooleanOp::Union, cx).unwrap().body;
        boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
    })
}

/// The volume of `b` less what a blend of `size` takes beside the cone alone: `depth(y)` under the plate's top at `y`.
fn beside_the_cone(b: &Brep, size: f64, depth: impl Fn(f64) -> f64) -> f64 {
    let bare = |y: f64| {
        let deep = depth(y);
        let steps = 200_u32;
        let at = |i: u32| {
            let r = POST - GROWTH * deep * (f64::from(i) + 0.5) / f64::from(steps);
            (5.2 - AXIS.x - (r * r - (y - 6.0) * (y - 6.0)).sqrt()).max(0.0)
        };
        deep * (0..steps).map(at).sum::<f64>() / f64::from(steps)
    };
    volume_of(b) - integral(bare, 0.0, size)
}

/// The round of 4 on `b`, sampled, ends on the cone alone under every choice, and the body is whole.
fn ends_on_the_cone(b: &Brep, what: &str) {
    let want = beside_the_cone(b, 4.0, |y| 4.0 - (8.0 * y - y * y).max(0.0).sqrt());
    for end in CHOICES {
        let made = rounded(b, picked(b, Pick::Side, 5.2), 4.0, end, Proofs::Sample);
        let got = volume_of(&made);
        assert!(
            (got - want).abs() < 2e-4,
            "{what} {end:?}: {got} for {want}"
        );
        let found = with_cx(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
        let found = found.unwrap();
        assert!(found.is_clean(), "{what} {end:?}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
    }
}

/// The cone, as it goes on down, ends a round of 4 alone: the flat front keeps no fin, and a corner of the post
/// inside the plate, which the part no longer holds, counts for nothing (issue #3967).
#[test]
fn a_post_that_widens_upwards_ends_the_round_on_its_own_wall() {
    for inside in [false, true] {
        ends_on_the_cone(&widening(0.0, inside), &format!("inside {inside}"));
    }
}

/// Wherever the cone's seam lies: in the blend, before the plate and away from both. Exactly at the pick's end the
/// round is still refused.
#[test]
fn the_seam_of_a_post_that_widens_says_nothing() {
    for seam in [-48.0, -45.0, -30.0, 35.13, 90.0, 180.0, 270.0] {
        ends_on_the_cone(&widening(seam, true), &format!("seam at {seam}"));
    }
}

/// A small blend is no other case: the round and the chamfer end on the cone alone at every size, however the ends are
/// asked to end, under exact proofs too.
#[test]
fn a_small_blend_beside_a_post_that_widens_keeps_no_fin() {
    let b = widening(0.0, false);
    let edge = picked(&b, Pick::Side, 5.2);
    for d in [0.5, 1.0, 2.0, 4.0] {
        let round = beside_the_cone(&b, d, |y| d - (2.0 * d * y - y * y).max(0.0).sqrt());
        let chamfer = beside_the_cone(&b, d, |y| d - y);
        let equal = Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d)));
        for (size, section, want) in [
            (Size::Radius(Length::from_mm(d)), Section::Circle, round),
            (equal, Section::Chord, chamfer),
        ] {
            for ends in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
                for proofs in MODES {
                    let what = format!("{size:?} {ends:?} {proofs:?}");
                    let ask = BlendAsk {
                        edges: vec![edge],
                        size: size.clone(),
                        section,
                    };
                    let opts = BlendOptions {
                        ends,
                        ..BlendOptions::default()
                    };
                    let made = with_cx(proofs, |cx| {
                        blend_with(&b, std::slice::from_ref(&ask), &opts, cx)
                    });
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
                    let got = volume_of(&made);
                    assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
                    let found =
                        with_cx(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
                    assert!(found.unwrap().is_clean(), "{what}");
                }
            }
        }
    }
}

/// Beside a cone too: a grant that is short, or a stop, ends the blend as that, never as the refusal of the wall.
#[test]
fn a_small_grant_beside_a_post_that_widens_is_spent_and_nothing_else() {
    use scx_num::error::ErrorKind;
    let b = widening(0.0, false);
    let want = beside_the_cone(&b, 2.0, |y| 2.0 - (4.0 * y - y * y).max(0.0).sqrt());
    let ask = BlendAsk {
        edges: vec![picked(&b, Pick::Side, 5.2)],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let run = |grant: Option<u64>, stopped: bool| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = grant.map_or(settings, |g| settings.with_budget(g));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = std::slice::from_ref(&ask);
        blend_with(&b, asks, &BlendOptions::default(), &mut cx)
    };
    let work = run(None, false).unwrap().done.report.work;
    let mut spent = 0;
    // the first steps of the search one by one, then the whole blend in sixteenths
    for grant in (0..64).chain((1..=16).map(|n| work * n / 16)) {
        match run(Some(grant), false) {
            Ok(made) => assert!((volume_of(&made.done.body) - want).abs() < 2e-4, "{grant}"),
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e}");
                spent += 1;
            }
        }
    }
    assert!(spent > 64, "{spent}");
    assert_eq!(run(None, true).unwrap_err().kind(), ErrorKind::Cancelled);
}

/// With every face stored as a net the cone is not carried on: refused by name at every size, and no fin.
#[test]
fn a_post_that_widens_stored_as_nets_is_refused_by_name() {
    let b = scx_bodyq::nurbs_twin(&widening(0.0, false), &[])
        .unwrap()
        .body;
    for r in [1.0, 2.0, 4.0] {
        let ask = BlendAsk {
            edges: vec![picked(&b, Pick::Side, 5.2)],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        for proofs in MODES {
            let made = with_cx(proofs, |cx| {
                let asks = std::slice::from_ref(&ask);
                blend_with(&b, asks, &BlendOptions::default(), cx).map(|_| ())
            });
            let named = matches!(made, Err(scx_blend::InsertError::IntoMaterial { .. }));
            assert!(named, "{r} {proofs:?}: {made:?}");
        }
    }
}

/// A post of flat walls, 36 high: of the block `x` -30 to 30, `y` -9 to 13, what lies behind each of `walls`, as
/// `[a, l, c]`: `s` `x` <= `c` - `a` `y` + `l` (`z` - 30), with `s` = 1 for a post to the left and -1 for one to the right.
fn flat_post(s: f64, walls: &[[f64; 3]]) -> Brep {
    let mm = Length::from_mm;
    with_cx(Proofs::Prove, |cx| {
        let at = Frame::new(Point3::new(-30.0, -9.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [mm(60.0), mm(22.0), mm(36.0)], cx);
        let mut post = block.unwrap().body;
        for &[a, l, c] in walls {
            let n = Vec3::new(s, a, -l);
            let (len, x) = (n.length(), Vec3::new(s * l, 0.0, 1.0));
            let n = n * (1.0 / len);
            let x = x - n * x.dot(n);
            let at = Point3::new(0.0, 0.0, TOP) + n * (c / len);
            let f = Frame::new(at, n * -1.0, x * (1.0 / x.length())).unwrap();
            let w = 150.0;
            let c = [(-w, -w), (w, -w), (w, w), (-w, w)].map(|(x, y)| Point2::new(x, y));
            let sides = (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect();
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let half = scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(w)), cx);
            let half = half.unwrap().body;
            post = boolean(&post, &half, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
        }
        post
    })
}

/// The plate of the other parts joined with `post`.
fn plate_with(post: &Brep) -> Brep {
    let mm = Length::from_mm;
    let at = Frame::new(Point3::new(-2.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let plate = scx_make::block(&at, [mm(7.7), mm(12.0), mm(TOP)], cx);
        let plate = plate.unwrap().body;
        boolean(&plate, post, BooleanOp::Union, cx).unwrap().body
    })
}

/// What a blend of `d` with the depth `depth(y)` takes of the plate from `x0` to `x1` beside the `walls` of a post to the left
/// ([`flat_post`]).
fn beside_walls(
    walls: &[[f64; 3]],
    ([x0, x1], d): ([f64; 2], f64),
    depth: impl Fn(f64) -> f64,
) -> f64 {
    let bare = |y: f64| {
        let deep = depth(y);
        let steps = 400_u32;
        let at = |i: u32| {
            let under = deep * (f64::from(i) + 0.5) / f64::from(steps);
            let wall = |&[a, l, c]: &[f64; 3]| c - a * y - l * under;
            let post = walls.iter().map(wall).fold(f64::INFINITY, f64::min);
            x1 - post.max(x0)
        };
        deep * (0..steps).map(at).sum::<f64>() / f64::from(steps)
    };
    integral(bare, 0.0, d)
}

/// The blend as asked, whole in the full check; a refusal by its words.
fn blended(
    b: &Brep,
    edges: &[EdgeId],
    blend: &(Size, Section),
    how: (EndStyle, Proofs),
) -> Result<Brep, scx_blend::InsertError> {
    blended_and_said(b, edges, blend, how).map(|(made, _)| made)
}

/// [`blended`], and at how many ends it says that it stopped on one wall's plane and left what stands before another.
fn blended_and_said(
    b: &Brep,
    edges: &[EdgeId],
    (size, section): &(Size, Section),
    (ends, proofs): (EndStyle, Proofs),
) -> Result<(Brep, usize), scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: size.clone(),
        section: *section,
    };
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let made = with_cx(proofs, |cx| {
        blend_with(b, std::slice::from_ref(&ask), &opts, cx)
    })?;
    let found = with_cx(Proofs::Prove, |cx| {
        scx_check::check(&made.done.body, cx, Scope::Full)
    });
    assert!(found.unwrap().is_clean());
    let stopped = |w: &&scx_brep::op::Warning| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::BlendStoppedUnderRise { .. }
        )
    };
    let said = made.done.report.warnings.iter().filter(stopped).count();
    Ok((made.done.body, said))
}

fn equal(d: f64) -> (Size, Section) {
    let size = Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d)));
    (size, Section::Chord)
}

/// Issue #4291: a blend asked to run on past its edge's end, at a convex corner of two flat walls, one or both leaning, ends on
/// both, as if the plate were blended alone and then joined with the post. By default it stops there, on the plane of the squarer wall
/// (row `PF922`), and a wedge before the other stays. At the third post that end is cut by both by itself. The last two are turned 60
/// degrees towards the pick, and need a longer way in.
#[test]
fn asked_to_run_on_two_flat_walls_end_the_blend_together() {
    let posts = [
        ([[0.4, 0.0, 1.0], [0.0, 0.2, 1.0]], Some(1..2)),
        ([[0.4, 0.0, 1.0], [0.0, 0.5, 1.0]], Some(0..1)),
        ([[0.4, 0.0, 1.0], [0.0, 0.05, 1.0]], Some(0..2)),
        ([[0.0, -0.2, 1.0], [-0.3, 0.0, 1.0]], Some(0..1)),
        ([[0.5, -0.3, 1.0], [-0.3, 0.1, 1.0]], Some(1..2)),
        ([[1.732, -0.36, 1.0], [-0.27, 0.11, 1.0]], None),
        ([[1.732, 0.11, 1.0], [-1.732, 0.36, 1.0]], None),
    ];
    for (walls, holds) in &posts {
        let b = plate_with(&flat_post(1.0, walls));
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let edge = [picked(&b, Pick::Side, 5.2)];
        let net_edge = [picked(&net, Pick::Side, 5.2)];
        for d in [0.5, 1.0, 2.0, 4.0] {
            let arc = |y: f64| d - (2.0 * d * y - y * y).max(0.0).sqrt();
            // beside both walls, and beside those that the blend stops on
            let held = holds.clone().map_or(&walls[..], |i| &walls[i]);
            let both = |walls: &[[f64; 3]]| {
                let over = ([-2.5, 5.2], d);
                [
                    beside_walls(walls, over, arc),
                    beside_walls(walls, over, |y| d - y),
                ]
            };
            let ([r, c], [r1, c1]) = (both(walls), both(held));
            for (blend, runs, stops) in [(round(d), r, r1), (equal(d), c, c1)] {
                let styles = [EndStyle::RunOn, EndStyle::AsBefore];
                let asked = styles.into_iter().take(if holds.is_some() { 2 } else { 1 });
                for how in asked.flat_map(|s| MODES.map(|m| (s, m))) {
                    let stop = how.0 == EndStyle::AsBefore;
                    let want = volume_of(&b) - if stop { stops } else { runs };
                    for (body, edge) in [(&b, &edge), (&net, &net_edge)] {
                        let what = format!("{walls:?} {blend:?} {how:?}");
                        let made = blended_and_said(body, edge, &blend, how);
                        let (made, said) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        let got = volume_of(&made);
                        assert_eq!(said, 0, "{what}");
                        assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
                    }
                }
            }
        }
    }
}

/// Issue #4334: a cone that narrows upwards, cut off by an upright flat front, ends the blend with the front. The outlines
/// are the issue's, written with six decimals, and the same moved along the plate's side: so the corner stands from some 1e-8 to
/// 3e-6 off the cone, and the edge's ends with it. With the corner within 1e-6 of the cone each is right, but that a
/// spline copy may be refused for more than 1; with it 3e-6 off any may be refused, and none is wrong.
#[test]
fn a_cone_that_narrows_ends_the_blend_with_its_front() {
    let posts = [
        (0.05, [(-27.768_925, -9.0), (46.934_342, 13.0)]),
        (0.1, [(-10.852_727, -9.0), (22.499_835, 13.0)]),
    ];
    let moved = [0.0, 1e-7, -1e-6, 3e-6];
    for ((slope, outline), by) in posts.iter().flat_map(|p| moved.map(|by| (*p, by))) {
        let outline = outline.map(|(x, y)| (x + by, y));
        let mm = Length::from_mm;
        let outline = [outline[0], outline[1], (-30.0, 13.0), (-30.0, -9.0)];
        let c = outline.map(|(x, y)| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        let post = with_cx(Proofs::Prove, |cx| {
            let at = Frame::new(Point3::new(AXIS.x, AXIS.y, 0.0), Vec3::Z, Vec3::X).unwrap();
            let radii = [mm(POST + slope * TOP), mm(POST - slope * 6.0)];
            let cone = scx_make::cone(&at, radii, mm(36.0), cx).unwrap().body;
            let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
            let prism = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(36.0)), cx);
            let prism = prism.unwrap().body;
            boolean(&cone, &prism, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        });
        let b = plate_with(&post);
        // the front through the outline's first two corners
        let front = (c[1].x - c[0].x) / (c[1].y - c[0].y);
        let takes = |d: f64, depth: &dyn Fn(f64) -> f64| {
            let bare = |y: f64| {
                let deep = depth(y);
                let at = |i: u32| {
                    let r = POST + slope * deep * (f64::from(i) + 0.5) / 400.0;
                    let cone = AXIS.x + (r * r - (y - 6.0) * (y - 6.0)).sqrt();
                    // (the cone passes the plate's far side from some 3.8 off the pick)
                    (5.2 - cone.min(c[0].x + front * (y + 9.0))).max(0.0)
                };
                deep * (0..400).map(at).sum::<f64>() / 400.0
            };
            integral(bare, 0.0, d)
        };
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for d in [1.0, 2.0, 4.0] {
            let arc = |y: f64| d - (2.0 * d * y - y * y).max(0.0).sqrt();
            for (blend, takes) in [(round(d), takes(d, &arc)), (equal(d), takes(d, &|y| d - y))] {
                let want = volume_of(&b) - takes;
                for (proofs, body) in [(MODES[0], &b), (MODES[1], &b), (MODES[0], &net)] {
                    let edge = [picked(body, Pick::Side, 5.2)];
                    let exact = core::ptr::eq(body, &raw const b);
                    let what = format!("{slope} {by:?} {blend:?} {proofs:?} exact {exact}");
                    match blended(body, &edge, &blend, (EndStyle::AsBefore, proofs)) {
                        Ok(made) => {
                            let got = volume_of(&made);
                            assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
                        }
                        Err(e) => assert!(by > 1e-6 || !exact && d > 1.0, "{what}: {e}"),
                    }
                }
            }
        }
    }
}

/// A plate between two such posts: its one edge ends at both, and the blend runs into each. The same turned and moved
/// far off, and mirrored. Asked to stop, it holds the first wall of each, the other leaning out over the plate's edge by
/// more than 10 degrees, and says so twice.
#[test]
fn a_blend_between_two_posts_runs_into_both() {
    let (left, right) = (
        [[0.4, 0.1, 0.0], [-0.3, 0.3, 0.0]],
        [[0.5, -0.1, -6.0], [-0.2, 0.2, -6.0]],
    );
    let mm = Length::from_mm;
    let at = Frame::new(Point3::new(-2.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(Proofs::Prove, |cx| {
        let size = [mm(12.0), mm(12.0), mm(TOP)];
        let mut b = scx_make::block(&at, size, cx).unwrap().body;
        for post in [flat_post(1.0, &left), flat_post(-1.0, &right)] {
            b = boolean(&b, &post, BooleanOp::Union, cx).unwrap().body;
        }
        b
    });
    let edge = picked(&b, Pick::Side, 9.5);
    for d in [0.5, 1.0] {
        // each post from the edge's middle
        let chamfer = |y: f64| d - y;
        let right = right.map(|[a, l, c]| [a, l, c + 3.0]);
        let takes = beside_walls(&left, ([-2.5, 3.0], d), chamfer)
            + beside_walls(&right, ([-6.5, 0.0], d), chamfer);
        let runs = volume_of(&b) - takes;
        for proofs in MODES {
            let got =
                volume_of(&blended(&b, &[edge], &equal(d), (EndStyle::RunOn, proofs)).unwrap());
            assert!(
                (got - runs).abs() < 2e-4,
                "{d} {proofs:?}: {got} for {runs}"
            );
        }
        for map in [relations::turned(), relations::mirrored()] {
            let moved = relations::moved(&b, &map).unwrap();
            let middle = map.affine.apply(Point3::new(3.0, 0.0, TOP));
            let near = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - middle).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            };
            let edge = moved.edges().find(near).unwrap().id();
            let how = (EndStyle::RunOn, Proofs::Prove);
            let got = volume_of(&blended(&moved, &[edge], &equal(d), how).unwrap());
            assert!((got - runs).abs() < 2e-4, "{d} moved: {got} for {runs}");
        }
    }
}

/// A post in the middle of a plate's edge parts it in two, and both ends at it are blended: the order of the picks, in
/// one request or in two, says nothing.
#[test]
fn both_edges_beside_one_post_run_into_it_in_either_order() {
    let mm = Length::from_mm;
    let (to_right, to_left) = (
        [[0.4, 0.0, 4.0], [0.0, 0.2, 4.0]],
        [[0.3, 0.0, 4.0], [0.0, 0.3, 4.0]],
    );
    let at = Frame::new(Point3::new(-12.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(Proofs::Prove, |cx| {
        let plate = scx_make::block(&at, [mm(24.0), mm(12.0), mm(TOP)], cx);
        let (right, left) = (flat_post(1.0, &to_right), flat_post(-1.0, &to_left));
        let post = boolean(&right, &left, BooleanOp::Intersect, cx).unwrap();
        boolean(&plate.unwrap().body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let near = |x: f64| {
        let middle = Point3::new(x, 0.0, TOP);
        let at = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - middle).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        };
        b.edges().find(at).unwrap().id()
    };
    let (right, left) = (near(8.0), near(-8.0));
    let d = 1.0;
    let chamfer = |y: f64| d - y;
    let takes = beside_walls(&to_right, ([0.0, 12.0], d), chamfer)
        + beside_walls(&to_left, ([0.0, 12.0], d), chamfer);
    let want = volume_of(&b) - takes;
    for how in MODES.map(|m| (EndStyle::RunOn, m)) {
        for edges in [[right, left], [left, right]] {
            let got = volume_of(&blended(&b, &edges, &equal(d), how).unwrap());
            assert!((got - want).abs() < 2e-4, "{how:?}: {got} for {want}");
            let asks = edges.map(|e| BlendAsk {
                edges: vec![e],
                size: equal(d).0,
                section: Section::Chord,
            });
            let opts = BlendOptions {
                ends: how.0,
                ..BlendOptions::default()
            };
            let made = with_cx(how.1, |cx| blend_with(&b, &asks, &opts, cx)).unwrap();
            let got = volume_of(&made.done.body);
            assert!((got - want).abs() < 2e-4, "{how:?} apart: {got} for {want}");
        }
    }
}

/// A short grant beside two leaning walls is spent, and a stop is a stop: neither comes out as the wall's refusal.
#[test]
fn a_small_grant_beside_leaning_walls_is_spent_and_nothing_else() {
    use scx_num::error::ErrorKind;
    let walls = [[0.4, 0.0, 1.0], [0.0, 0.2, 1.0]];
    let b = plate_with(&flat_post(1.0, &walls));
    let want = volume_of(&b) - beside_walls(&walls, ([-2.5, 5.2], 2.0), |y| 2.0 - y);
    let ask = BlendAsk {
        edges: vec![picked(&b, Pick::Side, 5.2)],
        size: equal(2.0).0,
        section: Section::Chord,
    };
    let run = |grant: Option<u64>, stopped: bool| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = grant.map_or(settings, |g| settings.with_budget(g));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = std::slice::from_ref(&ask);
        let opts = BlendOptions {
            ends: EndStyle::RunOn,
            ..BlendOptions::default()
        };
        blend_with(&b, asks, &opts, &mut cx)
    };
    let work = run(None, false).unwrap().done.report.work;
    let mut spent = 0;
    for grant in (0..64).chain((1..=32).map(|n| work * n / 32)) {
        match run(Some(grant), false) {
            Ok(made) => assert!((volume_of(&made.done.body) - want).abs() < 2e-4, "{grant}"),
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e}");
                spent += 1;
            }
        }
    }
    assert!(spent > 64, "{spent}");
    assert_eq!(run(None, true).unwrap_err().kind(), ErrorKind::Cancelled);
}

/// A plate 28 wide with the post of the walls `right` and `left` in the middle of its edge, and that edge's two pieces.
fn plate_around(right: &[[f64; 3]], left: &[[f64; 3]]) -> (Brep, [EdgeId; 2]) {
    let mm = Length::from_mm;
    let at = Frame::new(Point3::new(-14.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(Proofs::Prove, |cx| {
        let plate = scx_make::block(&at, [mm(28.0), mm(12.0), mm(TOP)], cx);
        let (right, left) = (flat_post(1.0, right), flat_post(-1.0, left));
        let post = boolean(&right, &left, BooleanOp::Intersect, cx).unwrap();
        boolean(&plate.unwrap().body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let on = |right: bool| {
        let at = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                let line = (p.z - TOP).abs() < 1e-6 && p.y.abs() < 1e-6;
                line && if right { p.x > 5.0 } else { p.x < -5.0 }
            }
            EdgeShape::Collapsed => false,
        };
        b.edges().find(at).unwrap().id()
    };
    let edges = [on(true), on(false)];
    (b, edges)
}

/// One pick and two at a post 3 wide, whose far walls are less than the blend's run away, and at a post that stands
/// across the whole plate and parts its top face: each blend ends at the post's near walls and takes nothing past it.
#[test]
fn a_thin_post_and_one_across_the_plate_end_the_blends_beside_them() {
    let (a, b, c) = (
        [[0.4, 0.0], [0.0, 0.2]],
        [[0.4, 0.1], [-0.3, 0.3]],
        [[0.5, -0.3], [-0.3, 0.1]],
    );
    let posts = [(a, a, 1.5), (b, c, 1.5), (c, b, 1.5), (b, c, 8.0)];
    for (right, left, c) in posts {
        let [right, left] = [right, left].map(|w| w.map(|[a, l]| [a, l, c]));
        let (body, [r, l]) = plate_around(&right, &left);
        for d in [0.5, 1.0] {
            let arc = |y: f64| d - (2.0 * d * y - y * y).max(0.0).sqrt();
            let takes = |depth: &dyn Fn(f64) -> f64| {
                [&right, &left].map(|w| beside_walls(w, ([-14.0, 14.0], d), depth))
            };
            for (blend, [tr, tl]) in [(round(d), takes(&arc)), (equal(d), takes(&|y| d - y))] {
                for proofs in MODES {
                    let picks = [
                        (vec![r], tr),
                        (vec![l], tl),
                        (vec![r, l], tr + tl),
                        (vec![l, r], tr + tl),
                    ];
                    for (edges, takes) in picks {
                        let what =
                            format!("{right:?} {left:?} {blend:?} {proofs:?} {}", edges.len());
                        let made = blended(&body, &edges, &blend, (EndStyle::RunOn, proofs));
                        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        let (got, want) = (volume_of(&made), volume_of(&body) - takes);
                        assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
                    }
                }
            }
        }
    }
}

/// A blend of 3 beside two flat walls: a spline copy gives the volume of the flat one, upright walls or leaning ones. Blended on its own
/// surfaces the copy kept a wedge of up to 5.85 at the first three posts, with a clean check, and was refused at the last two.
#[test]
fn a_spline_copy_ends_beside_two_walls_as_the_flat_one_does() {
    let posts = [
        [[1.0, 0.0], [-0.3, 0.0]],
        [[0.1, 0.0], [0.7, 0.0]],
        [[0.4, 0.0], [0.8, -0.0175]],
        [[1.0, 0.0], [0.5, -0.0175]],
        [[1.732, 0.1], [0.0, 0.05]],
    ];
    let d = 3.0;
    for walls in posts {
        let walls = walls.map(|[a, l]| [a, l, 1.0]);
        let flat = plate_with(&flat_post(1.0, &walls));
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        let arc = |y: f64| d - (2.0 * d * y - y * y).max(0.0).sqrt();
        let takes = |depth: &dyn Fn(f64) -> f64| beside_walls(&walls, ([-2.5, 5.2], d), depth);
        for (blend, takes) in [(round(d), takes(&arc)), (equal(d), takes(&|y| d - y))] {
            let want = volume_of(&flat) - takes;
            for body in [&flat, &net] {
                let edge = [picked(body, Pick::Side, 5.2)];
                let what = format!(
                    "{walls:?} {blend:?} net {}",
                    core::ptr::eq(body, &raw const net)
                );
                let made = blended(body, &edge, &blend, (EndStyle::RunOn, Proofs::Sample));
                let got = volume_of(&made.unwrap_or_else(|e| panic!("{what}: {e}")));
                assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
            }
        }
    }
}

/// Two picks at one post, of which one end alone is asked to run on into the two walls there: the other stops on one wall's plane. The two
/// in one request are refused by the wall, in either order and at either width of the post.
#[test]
fn an_end_that_runs_on_beside_one_that_stops_is_refused_in_either_order() {
    for c in [1.5, 4.0] {
        let walls = [[0.4, 0.0, c], [0.0, 0.2, c]];
        let (body, [r, l]) = plate_around(&walls, &walls);
        let ends = body.edge(r).unwrap().ends();
        let x = |v: &scx_brep::VertexId| body.vertex(*v).unwrap().point().x;
        let at = ends.into_iter().min_by(|a, b| x(a).total_cmp(&x(b)));
        let opts = BlendOptions {
            end_at: vec![scx_blend::EndAt {
                edge: r,
                vertex: at.unwrap(),
                style: EndStyle::RunOn,
            }],
            ..BlendOptions::default()
        };
        for edges in [[r, l], [l, r]] {
            let ask = BlendAsk {
                edges: edges.to_vec(),
                size: equal(1.0).0,
                section: Section::Chord,
            };
            let asks = std::slice::from_ref(&ask);
            let made = with_cx(Proofs::Sample, |cx| blend_with(&body, asks, &opts, cx));
            assert!(
                matches!(made, Err(scx_blend::InsertError::IntoMaterial { .. })),
                "{c}: {:?}",
                made.err()
            );
        }
    }
}

/// A block whose front and back both lean along y, with the long top edge at x = 14 chamfered by 4 and an upright that covers its top
/// from x = -10 to 10. The short edges between that chamfer and the leaning sides end at the upright's corners.
fn upright_on_a_leaning_block() -> Brep {
    let mm = Length::from_mm;
    let end = Frame::new(Point3::new(-14.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let side =
        [(-12.9, 9.0), (12.9, 9.0), (17.9, 29.0), (-7.9, 29.0)].map(|(y, z)| Point2::new(y, z));
    let sides = (0..4)
        .map(|i| Segment::line(side[i], side[(i + 1) % 4]))
        .collect();
    let block = with_cx(Proofs::Prove, |cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &end, Span::new(mm(0.0), mm(28.0)), cx)
            .unwrap()
            .body
    });
    let top = edge_at(&block, Point3::new(14.0, 5.0, 29.0));
    let how = (EndStyle::AsBefore, Proofs::Prove);
    let block = blended(&block, &[top], &equal(4.0), how).unwrap();
    let at = Frame::new(Point3::new(-10.0, -7.9, 29.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let post = scx_make::block(&at, [mm(20.0), mm(25.8), mm(36.0)], cx).unwrap();
        boolean(&block, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The straight edge of `b` with its middle at `p`.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let at = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length() < 1e-6,
        EdgeShape::Collapsed => false,
    };
    b.edges().find(at).unwrap().id()
}

/// An upright's corner at the short edge between a leaning side and a chamfer. Where the side hangs over, the upright's wall over it
/// faces away from the edge, and the other wall ends the blend alone, however it is to end. Where the side leans back both walls face the
/// edge: by default the chamfer stops on the squarer one's plane, as row `PF922` has it, and asked to run on it goes on under the
/// upright's corner to its front.
#[test]
fn an_uprights_corner_ends_a_short_edges_chamfer_on_the_walls_that_face_it() {
    let body = upright_on_a_leaning_block();
    let whole = volume_of(&body);
    // the edges go (4, 1, 4) each way, the upright's side across them at x = 10
    let on = Vec3::new(-4.0, 1.0, 4.0) * (1.0 / 33.0_f64.sqrt());
    for d in [0.5, 1.0, 2.0] {
        // the leaning side's own way in, and the chamfer's
        let into = Vec3::new(
            -0.717_740_562_565_273_4,
            -0.168_880_132_368_299_6,
            -0.675_520_529_473_198_5,
        ) * d;
        let down = Vec3::new(
            0.123_091_490_979_332_75,
            0.984_731_927_834_661_9,
            -0.123_091_490_979_332_72,
        ) * d;
        let area = 0.5 * into.cross(down).length();
        let alone = area * 4.0 / on.x.abs();
        // how much later each far corner comes to the front than to the side
        let later = |p: Vec3| p.x / on.x - p.y / on.y;
        let (a, b) = (later(into), later(down));
        let fin = area * a / 3.0 * a / (a - b);
        for (y, on) in [(17.4, 0.0), (-8.4, fin)] {
            let pick = edge_at(&body, Point3::new(12.0, y, 27.0));
            for (ends, proofs) in [EndStyle::AsBefore, EndStyle::RunOn]
                .into_iter()
                .flat_map(|e| MODES.map(|p| (e, p)))
            {
                let made = blended(&body, &[pick], &equal(d), (ends, proofs));
                let made = made.unwrap_or_else(|e| panic!("{y} {d} {ends:?} {proofs:?}: {e}"));
                let want = if ends == EndStyle::RunOn {
                    alone + on
                } else {
                    alone
                };
                let took = whole - volume_of(&made);
                assert!(
                    (took - want).abs() < 1e-5,
                    "{y} {d} {ends:?} {proofs:?}: {took} for {want}"
                );
            }
        }
    }
}
