// Written for solidcorex. Apache-2.0.
//! A pocket or a slot open at the side of the floor a boss stands on, with the boss's foot rounded or
//! chamfered over it: it stays open (scx issue 4364).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, Chamfer, InsertError, KeepError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided, check};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::sc::{frame, mm, vol, with_cx};

/// The floor is 80 x 80 x 15 about the origin, the boss 24 x 24 x 15 or a round one of radius 12 on it.
const FLOOR: f64 = 40.0;
const TOP: f64 = 15.0;
const HALF: f64 = 12.0;

/// The pocket of the issue, in the boss's frame: `[x0, y0, x1, y1]`. Turned by 37 degrees about z with the
/// boss it runs out at a side of the floor.
const POCKET: [f64; 4] = [18.0, -28.0, 30.0, -20.0];
const TURN: f64 = 37.0;

/// `f` under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The prism over the polygon `p` of `f`'s plane, over `span`.
fn prism(f: &Frame, p: &[[f64; 2]], span: [f64; 2]) -> Brep {
    let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| Segment::line(q(i), q(i + 1)))
        .collect();
    swept(f, sides, span)
}

fn swept(f: &Frame, outline: Vec<Segment>, span: [f64; 2]) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, f, Span::new(mm(span[0]), mm(span[1])), cx)
            .unwrap()
            .body
    })
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

const fn corners([x0, y0, x1, y1]: [f64; 4]) -> [[f64; 2]; 4] {
    [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

/// The frame of the boss, turned by `turn` degrees about z.
fn turned(turn: f64) -> Frame {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0])
}

/// The floor with the square boss turned by `turn` degrees.
fn bossed(turn: f64) -> Brep {
    let floor = prism(
        &turned(0.0),
        &corners([-FLOOR, -FLOOR, FLOOR, FLOOR]),
        [0.0, TOP],
    );
    let boss = prism(
        &turned(turn),
        &corners([-HALF, -HALF, HALF, HALF]),
        [TOP, 30.0],
    );
    op(&floor, &boss, BooleanOp::Union)
}

/// `body` less a pocket of the boss's frame, 10 deep or, for `through`, through the floor.
fn pocketed(body: &Brep, turn: f64, pocket: [f64; 4], through: bool) -> Brep {
    let span = [if through { -5.0 } else { 5.0 }, 20.0];
    let tool = prism(&turned(turn), &corners(pocket), span);
    op(body, &tool, BooleanOp::Subtract)
}

/// The edges of the boss's foot, `far` from its axis at the middle of each.
fn foot(b: &Brep, far: f64, scale: f64) -> Vec<EdgeId> {
    let on = |p: Point3| {
        (p.z - TOP * scale).abs() < 1e-3 && (fmath::hypot(p.x, p.y) - far * scale).abs() < 1e-3
    };
    b.edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval } if on(curve.point(interval.mid())))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn chamfer(c: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(c))), Section::Chord)
}

fn blended(
    b: &Brep,
    (size, section): (Size, Section),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let edges = foot(b, HALF, 1.0);
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    under(proofs, |cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// Simpson's rule over `[a, b]`, cut at `knots`.
fn integral(f: &dyn Fn(f64) -> f64, [a, b]: [f64; 2], knots: &[f64]) -> f64 {
    let mut at = vec![a];
    at.extend(knots.iter().copied().filter(|&k| a < k && k < b));
    at.push(b.max(a));
    at.windows(2)
        .map(|w| {
            let h = (w[1] - w[0]) / 400.0;
            let weight = |i: u32| match i {
                0 | 400 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            (0..=400_u32)
                .map(|i| weight(i) * f(w[0] + h * f64::from(i)))
                .sum::<f64>()
                * h
                / 3.0
        })
        .sum()
}

/// The height of the fill at `u` and `v` past the two sides of the boss at a corner of it: the ball turns about
/// the corner, and a chamfer's two planes meet in a mitre.
fn height(size: f64, ball: bool, u: f64, v: f64) -> f64 {
    let (u, v) = (u.max(0.0), v.max(0.0));
    if ball {
        let d = fmath::hypot(u, v).min(size);
        size - (size * size - (size - d) * (size - d)).sqrt()
    } else {
        (size - u.max(v)).max(0.0)
    }
}

/// The fill over the rectangle `[x0, y0, x1, y1]` to the right of the square boss, `y1` at most its middle.
fn over(size: f64, ball: bool, [x0, y0, x1, y1]: [f64; 4]) -> f64 {
    let (u0, v0, v1) = (x0 - HALF, -y1 - HALF, -y0 - HALF);
    let inner = |u: f64| {
        let end = if ball {
            (size * size - u * u).max(0.0).sqrt()
        } else {
            size
        };
        integral(&|v| height(size, ball, u, v), [v0, v1.min(end)], &[0.0, u])
    };
    // where the ball's fill ends at the near side of the rectangle
    let end = if ball && v0 > 0.0 {
        (size * size - v0 * v0).max(0.0).sqrt()
    } else {
        size
    };
    if u0 >= end {
        return 0.0;
    }
    integral(&inner, [u0, end.min(x1 - HALF)], &[v0])
}

/// What a round's fill is where its section turns about a corner, for each radian: the integral of
/// `(r - sqrt(r^2 - s^2)) (r - s)`.
fn turning(r: f64) -> f64 {
    r * r * r * (5.0 / 6.0 - FRAC_PI_4)
}

/// The fill along the whole foot of the square boss: four strips and four corners.
fn whole(size: f64, ball: bool) -> f64 {
    let side = 2.0 * HALF;
    if ball {
        4.0 * (side * (1.0 - FRAC_PI_4) * size * size + FRAC_PI_2 * turning(size))
    } else {
        4.0 * (side * size * size / 2.0 + size * size * size / 3.0)
    }
}

/// The full check finds nothing wrong with `b`, one solid, and leaves no more undecided than `but`. It is sampled:
/// proved, it leaves open whether the ball at the boss's corner meets the fill beside it on the floor, and so it
/// does where the same pocket is cut after the blend.
fn sound_but(case: &str, b: &Brep, but: fn(&Undecided) -> bool) {
    let report = under(Proofs::Sample, |cx| check(b, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.list.is_empty() && report.carried.is_empty(),
        "{case}: {report:?}"
    );
    assert!(report.undecided.iter().all(but), "{case}: {report:?}");
}

fn sound(case: &str, b: &Brep) {
    sound_but(case, b, |_| false);
}

/// `body` with its foot blended holds `fill` more, and is sound.
fn holds(case: &str, body: &Brep, by: (Size, Section), proofs: Proofs, fill: f64) {
    holds_but(case, body, by, proofs, fill, |_| false);
}

/// [`holds`], with what the check may leave undecided.
fn holds_but(
    case: &str,
    body: &Brep,
    by: (Size, Section),
    proofs: Proofs,
    fill: f64,
    but: fn(&Undecided) -> bool,
) {
    let made = blended(body, by, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
    sound_but(case, &made, but);
    let got = vol(&made) - vol(body);
    assert!((got - fill).abs() < 2e-5, "{case}: {got} for {fill}");
}

/// The part of the issue: `(size, round, pocket, the whole volume by hand)`.
const ISSUE: [(f64, bool, [f64; 4], f64); 4] = [
    (12.0, true, POCKET, 107_173.816_718),
    (12.0, true, [19.4, -26.0, 31.4, -18.0], 107_172.308_236),
    (9.0, false, POCKET, 108_545.490_149),
    (12.0, false, POCKET, 112_865.490_149),
];

/// The pocket stays open under the round and the chamfer: the floor and the boss, the fill, less the
/// pocket in the floor and the fill over it.
#[test]
fn the_pocket_stays_open() {
    for (size, ball, pocket, want) in ISSUE {
        let body = pocketed(&bossed(TURN), TURN, pocket, false);
        let by = if ball { round(size) } else { chamfer(size) };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{size} {ball} {pocket:?} {proofs:?}");
            let made = blended(&body, by.clone(), proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
            sound(&case, &made);
            let got = vol(&made);
            assert!((got - want).abs() < 2e-5, "{case}: {got} for {want}");
            // a fill for each side of the foot, and a round's for each corner
            let more = made.faces().count() - body.faces().count();
            assert_eq!(more, if ball { 8 } else { 4 }, "{case}");
        }
    }
}

/// The line the round ends on goes through the pocket's corner at 10, hypot(6, 8), and the chamfer's along
/// its wall at 8. Just short of there the pocket is not reached, and just past it, it is, also where the round,
/// tangent to the floor, stands less than the resolution over it: 5e-6 at 10.01. At 10 the floor's two loops touch
/// at that corner, and the check may leave that contact undecided.
#[test]
fn where_the_blend_first_reaches_the_pocket() {
    let body = pocketed(&bossed(TURN), TURN, POCKET, false);
    for (ball, at) in [(true, 10.0), (false, 8.0)] {
        for by in [-1.0, -0.01, 0.0, 1e-4, 0.01, 0.02, 1.0] {
            let size = at + by;
            let ask = if ball { round(size) } else { chamfer(size) };
            let fill = whole(size, ball) - over(size, ball, POCKET);
            let case = format!("{ball} {size}");
            holds_but(&case, &body, ask, Proofs::Sample, fill, |u| {
                matches!(u, Undecided::LoopContact { .. })
            });
        }
    }
}

/// A round of 12 and a chamfer of 12 of the square boss's foot, over a body less the cuts that `over` says what
/// of the fill is above them.
fn twelve(case: &str, body: &Brep, over: &dyn Fn(bool) -> f64) {
    for ball in [true, false] {
        let by = if ball { round(12.0) } else { chamfer(12.0) };
        let fill = whole(12.0, ball) - over(ball);
        holds(&format!("{case} {ball}"), body, by, Proofs::Sample, fill);
    }
}

/// Open along a side of the boss too, at two sides of the floor, two at once, and through the floor.
#[test]
fn pockets_open_in_other_ways() {
    let corner = [17.0, -50.0, 50.0, -18.0];
    let none = bossed(0.0);
    let one = |turn: f64, pocket: [f64; 4], through: bool| {
        let body = pocketed(&bossed(turn), turn, pocket, through);
        let case = format!("{turn} {pocket:?} {through}");
        twelve(&case, &body, &|ball| over(12.0, ball, pocket));
    };
    one(0.0, corner, false);
    one(TURN, POCKET, true);
    // in the floor's corner, out of the blend's reach
    let clear = pocketed(&none, 0.0, [25.0, -50.0, 50.0, -25.0], false);
    twelve("clear", &clear, &|_| 0.0);
    // the same pocket at the boss's corner across from it too
    let two = pocketed(&bossed(TURN), TURN, POCKET, false);
    let two = pocketed(&two, TURN, [-30.0, 20.0, -18.0, 28.0], false);
    twelve("two", &two, &|ball| 2.0 * over(12.0, ball, POCKET));
}

/// A slot through the floor, and a boss on each face of it, both blended at once: the rounds are made, and the chamfers
/// refused by name.
#[test]
fn a_slot_between_two_bosses() {
    let lower = prism(
        &turned(TURN),
        &corners([-HALF, -HALF, HALF, HALF]),
        [-15.0, 0.0],
    );
    let body = op(&bossed(TURN), &lower, BooleanOp::Union);
    let body = pocketed(&body, TURN, POCKET, true);
    let below = |p: Point3| p.z.abs() < 1e-3 && (fmath::hypot(p.x, p.y) - HALF).abs() < 1e-3;
    let mut edges = foot(&body, HALF, 1.0);
    edges.extend(
        body.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { curve, interval } if below(curve.point(interval.mid()))))
            .map(scx_brep::Edge::id),
    );
    assert_eq!(edges.len(), 8);
    let made = |(size, section): (Size, Section)| {
        let edges = edges.clone();
        let ask = BlendAsk {
            edges,
            size,
            section,
        };
        under(Proofs::Sample, |cx| blend(&body, &[ask], cx)).map(|d| d.done.body)
    };
    let rounds = made(round(12.0)).unwrap();
    sound("two bosses", &rounds);
    let got = vol(&rounds) - vol(&body);
    let want = 2.0 * (whole(12.0, true) - over(12.0, true, POCKET));
    assert!((got - want).abs() < 2e-5, "{got} for {want}");
    let got = made(chamfer(12.0));
    assert!(
        matches!(
            got,
            Err(InsertError::Kept {
                cause: KeepError::OtherRound { .. },
                ..
            })
        ),
        "{got:?}"
    );
}

/// Past the boss's corner too. The check may leave the order of the faces about one edge undecided, as it does
/// where the same pocket is cut after the blend.
#[test]
fn a_pocket_along_a_side_and_past_its_end() {
    let wide = [18.0, -20.0, 50.0, 5.0];
    let body = pocketed(&bossed(0.0), 0.0, wide, false);
    for ball in [true, false] {
        let by = if ball { round(12.0) } else { chamfer(12.0) };
        let fill = whole(12.0, ball) - over(12.0, ball, wide);
        holds_but(
            &format!("wide {ball}"),
            &body,
            by,
            Proofs::Sample,
            fill,
            |u| matches!(u, Undecided::RadialOrder { .. }),
        );
    }
}

/// The pocket's corner is just past the floor's side, and its mouth open there by a few hundredths.
#[test]
fn the_pocket_open_by_a_sliver() {
    let far = fmath::hypot(30.0, 28.0);
    let at = (fmath::atan2(28.0, 30.0) - fmath::acos(FLOOR / far)).to_degrees();
    let body = pocketed(&bossed(at + 0.01), at + 0.01, POCKET, false);
    twelve("sliver", &body, &|ball| over(12.0, ball, POCKET));
}

/// The floor a round plate of radius 40: what goes on over the pocket is an arc, of the one side the plate has.
#[test]
fn on_a_round_plate() {
    let plate = with_cx(|cx| {
        scx_make::cylinder(&turned(0.0), mm(FLOOR), mm(TOP), cx)
            .unwrap()
            .body
    });
    let square = corners([-HALF, -HALF, HALF, HALF]);
    let boss = prism(&turned(TURN), &square, [TOP, 30.0]);
    let body = op(&plate, &boss, BooleanOp::Union);
    let body = pocketed(&body, TURN, POCKET, false);
    twelve("plate", &body, &|ball| over(12.0, ball, POCKET));
}

/// A pocket beside a side of the boss only, or beside a round boss, is no cut of this rule: the blend says what size has
/// room, as it does for a slot along a foot.
#[test]
fn a_pocket_beside_a_side_only_leaves_the_blend_as_it_was() {
    let floor = prism(
        &turned(0.0),
        &corners([-FLOOR, -FLOOR, FLOOR, FLOOR]),
        [0.0, TOP],
    );
    let post = with_cx(|cx| {
        let on = frame([0.0, 0.0, TOP], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::cylinder(&on, mm(HALF), mm(15.0), cx)
            .unwrap()
            .body
    });
    for top in [bossed(0.0), op(&floor, &post, BooleanOp::Union)] {
        let body = pocketed(&top, 0.0, [18.0, -5.0, 50.0, 5.0], false);
        for by in [round(12.0), chamfer(12.0)] {
            let got = blended(&body, by, Proofs::Sample);
            assert!(matches!(got, Err(InsertError::TooLarge { .. })), "{got:?}");
        }
    }
}

/// The pocket's own corner rounded by 3, and its near wall leaning either way under the floor.
#[test]
fn pockets_of_other_shapes() {
    let top = bossed(TURN);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sides = vec![
        Segment::line(p(18.0, -28.0), p(30.0, -28.0)),
        Segment::line(p(30.0, -28.0), p(30.0, -20.0)),
        Segment::line(p(30.0, -20.0), p(21.0, -20.0)),
        Segment::arc(
            p(21.0, -23.0),
            p(21.0, -20.0),
            p(18.0, -23.0),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(p(18.0, -23.0), p(18.0, -28.0)),
    ];
    let body = op(
        &top,
        &swept(&turned(TURN), sides, [5.0, 20.0]),
        BooleanOp::Subtract,
    );
    twelve("rounded", &body, &|ball| {
        // between the arc and the corner it takes off, by the angle about the arc's centre
        let sliver = |a: f64| {
            let (sin, cos) = fmath::sin_cos(a);
            let (u, v) = (9.0 - 3.0 * cos, 11.0 - 3.0 * sin);
            3.0 * sin * integral(&|v| height(12.0, ball, u, v), [8.0, v], &[u])
        };
        over(12.0, ball, POCKET) - integral(&sliver, [0.0, FRAC_PI_2], &[])
    });
    // seen along y, which is the frame's -z
    let (s, c) = fmath::sin_cos(TURN.to_radians());
    let side = frame([0.0; 3], [s, -c, 0.0], [c, s, 0.0]);
    for low in [21.0, 15.0] {
        let up = 18.0 - (low - 18.0) * 0.2;
        let tool = prism(
            &side,
            &[[low, 5.0], [30.0, 5.0], [30.0, 17.0], [up, 17.0]],
            [20.0, 28.0],
        );
        let body = op(&top, &tool, BooleanOp::Subtract);
        twelve(&format!("leaning {low}"), &body, &|ball| {
            over(12.0, ball, POCKET)
        });
    }
}

/// The part of the issue as splines, mirrored, and 1000 times as large.
#[test]
fn the_same_part_in_other_forms() {
    let body = pocketed(&bossed(TURN), TURN, POCKET, false);
    let over = |ball| over(12.0, ball, POCKET);
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    twelve("net", &net, &over);
    let through = pocketed(&bossed(TURN), TURN, POCKET, true);
    let net = scx_bodyq::nurbs_twin(&through, &[]).unwrap().body;
    // the deletion of the slot's faces is refused (row PT202), and the slot is not closed without a word
    for by in [round(12.0), chamfer(12.0)] {
        let got = blended(&net, by, Proofs::Sample);
        assert!(matches!(got, Err(InsertError::Kept { .. })), "{got:?}");
    }
    let flipped = pocketed(&bossed(-TURN), -TURN, [18.0, 20.0, 30.0, 28.0], false);
    twelve("mirrored", &flipped, &over);
    let k = 1000.0;
    let big = |turn: f64, p: [f64; 4], span: [f64; 2]| {
        prism(
            &turned(turn),
            &corners(p.map(|x| k * x)),
            span.map(|z| k * z),
        )
    };
    let floor = big(0.0, [-FLOOR, -FLOOR, FLOOR, FLOOR], [0.0, TOP]);
    let boss = big(TURN, [-HALF, -HALF, HALF, HALF], [TOP, 30.0]);
    let body = op(&floor, &boss, BooleanOp::Union);
    let body = op(&body, &big(TURN, POCKET, [5.0, 20.0]), BooleanOp::Subtract);
    for ball in [true, false] {
        let (size, section) = if ball {
            round(k * 12.0)
        } else {
            chamfer(k * 12.0)
        };
        let ask = BlendAsk {
            edges: foot(&body, HALF, k),
            size,
            section,
        };
        let made = under(Proofs::Sample, |cx| blend(&body, &[ask], cx)).unwrap();
        sound("large", &made.done.body);
        let got = (vol(&made.done.body) - vol(&body)) / (k * k * k);
        let fill = whole(12.0, ball) - over(ball);
        assert!((got - fill).abs() < 2e-5, "{ball}: {got} for {fill}");
    }
}

/// The floor's corner at `(40, -40)` rounded by 35.7, the boss turned and its pocket over where the side and that
/// round meet: a mouth between a line and an arc is not read. Short of it the round is made as it is, and over
/// it refused by name: it would roof the pocket.
#[test]
fn a_mouth_that_is_not_read_is_not_roofed() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let at = FLOOR - 35.7;
    let sides = vec![
        Segment::line(p(-FLOOR, -FLOOR), p(at, -FLOOR)),
        Segment::arc(
            p(at, -at),
            p(at, -FLOOR),
            p(FLOOR, -at),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(p(FLOOR, -at), p(FLOOR, FLOOR)),
        Segment::line(p(FLOOR, FLOOR), p(-FLOOR, FLOOR)),
        Segment::line(p(-FLOOR, FLOOR), p(-FLOOR, -FLOOR)),
    ];
    let boss = prism(
        &turned(TURN),
        &corners([-HALF, -HALF, HALF, HALF]),
        [TOP, 30.0],
    );
    let body = op(
        &swept(&turned(0.0), sides, [0.0, TOP]),
        &boss,
        BooleanOp::Union,
    );
    let issue = pocketed(&body, TURN, POCKET, false);
    let size = 9.9;
    let fill = whole(size, true);
    holds("short", &issue, round(size), Proofs::Sample, fill);
    for size in [10.01, 12.0] {
        refused(&format!("{size}"), &issue, round(size));
    }
    // where the pocket's corners are rounded and the ball goes over the straight wall between them only, the blend
    // itself is refused, and that reason stays
    let near = HALF * 2.0_f64.sqrt() + 9.0;
    let sides = vec![
        Segment::line(p(near + 1.0, -9.5), p(60.0, -9.5)),
        Segment::line(p(60.0, -9.5), p(60.0, 9.5)),
        Segment::line(p(60.0, 9.5), p(near + 1.0, 9.5)),
        Segment::arc(
            p(near + 1.0, 8.5),
            p(near + 1.0, 9.5),
            p(near, 8.5),
            scx_num::frame::Sense::Forward,
        ),
        Segment::line(p(near, 8.5), p(near, -8.5)),
        Segment::arc(
            p(near + 1.0, -8.5),
            p(near, -8.5),
            p(near + 1.0, -9.5),
            scx_num::frame::Sense::Forward,
        ),
    ];
    let tool = swept(&turned(TURN - 45.0), sides, [5.0, 20.0]);
    let body = op(&body, &tool, BooleanOp::Subtract);
    let got = blended(&body, round(12.0), Proofs::Sample);
    assert!(matches!(got, Err(InsertError::Consumed { .. })), "{got:?}");
}

/// The plate's rim chamfered by 1 where the pocket goes through it: the cut meets a third face of the part's side,
/// and is not told from the rest. Short of the pocket the round is made as it is, and over it refused by name.
#[test]
fn a_pocket_through_a_chamfered_rim_is_not_roofed() {
    let side = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let rim = prism(
        &side,
        &[[39.0, 15.0], [41.0, 13.0], [41.0, 17.0], [39.0, 17.0]],
        [-50.0, 50.0],
    );
    let body = op(&bossed(TURN), &rim, BooleanOp::Subtract);
    let body = pocketed(&body, TURN, POCKET, false);
    let size = 9.9;
    let fill = whole(size, true);
    holds("short", &body, round(size), Proofs::Sample, fill);
    refused("round", &body, round(12.0));
    assert!(blended(&body, chamfer(12.0), Proofs::Sample).is_err());
}

/// The blend of `body` is refused for a cut that it would close.
fn refused(case: &str, body: &Brep, by: (Size, Section)) {
    let got = blended(body, by, Proofs::Sample);
    assert!(
        matches!(
            got,
            Err(InsertError::Kept {
                cause: KeepError::SealedCut { .. },
                ..
            })
        ),
        "{case}: {got:?}"
    );
}
