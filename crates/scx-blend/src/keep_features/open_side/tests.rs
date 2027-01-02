// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Span, extrude};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_surface::blend::Section;

use super::*;

fn prism(p: &[[f64; 2]], [lo, hi]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A plate along x with `n` pockets open at its near side, each 2 wide, from y -3 on, and a bar past them on it with a
/// corner at y 0, 1 along x from the last of them.
fn comb(n: u32) -> Brep {
    let long = 4.0 * f64::from(n);
    // the plate's near side is out of the ball's reach
    let (near, far, most) = (-long - 8.0, 6.0, long + 6.0);
    let mut outline = vec![[0.0, far], [0.0, near]];
    for i in 0..n {
        let x = 4.0 * f64::from(i) + 1.0;
        outline.extend([[x, near], [x, -3.0], [x + 2.0, -3.0], [x + 2.0, near]]);
    }
    outline.extend([[most, near], [most, far]]);
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let join = |a: &Brep, b: &Brep, plain: &mut PlainCx| {
        boolean(a, b, BooleanOp::Union, &mut plain.cx(&doc))
            .unwrap()
            .body
    };
    let under = prism(
        &[[0.0, near], [most, near], [most, far], [0.0, far]],
        [-5.0, -2.0],
    );
    let bar = prism(
        &[
            [long, 0.0],
            [long + 3.0, 0.0],
            [long + 3.0, 3.0],
            [long, 3.0],
        ],
        [0.0, 6.0],
    );
    let plate = join(&prism(&outline, [-2.0, 0.0]), &under, &mut plain);
    join(&plate, &bar, &mut plain)
}

/// The two edges of the bar's foot at its corner by the pockets, rounded by `r`.
fn foot(b: &Brep, r: f64) -> BlendAsk {
    let corner = (b.vertices())
        .map(scx_brep::Vertex::point)
        .filter(|p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9)
        .min_by(|p, q| p.x.total_cmp(&q.x))
        .unwrap();
    let at = |p: Point3| (p - corner).length() < 1e-9;
    let flat = |e: &scx_brep::Edge<'_>| (e.start().point().z - e.end().point().z).abs() < 1e-9;
    let edges: Vec<EdgeId> = (b.edges())
        .filter(|e| (at(e.start().point()) || at(e.end().point())) && flat(e))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 2);
    BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

fn found(b: &Brep, r: f64, budget: &mut Budget, stop: &Stop) -> Result<usize, InsertError> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    cx.stop = stop;
    let ask = foot(b, r);
    let asked = ask.edges.iter().copied().collect();
    cuts(b, &[ask], (&asked, &BTreeSet::new()), budget, &cx).map(|(f, closed)| {
        assert_eq!(closed, []);
        f.len()
    })
}

/// Each pocket the ball goes over as it turns about the bar's corner is a cut: the nearest corners of the pockets are
/// at hypot(1, 3) = 3.16228, hypot(5, 3) = 5.83 and hypot(9, 3) = 9.49 from it.
#[test]
fn the_pockets_in_reach_are_read() {
    let b = comb(3);
    for (r, n) in [
        (3.0, 0),
        (3.1622, 0),
        (3.1624, 1),
        (5.8, 1),
        (5.9, 2),
        (9.5, 3),
    ] {
        let got = found(&b, r, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(got, n, "{r}");
    }
}

/// A ball about the corner at (2, -12) of a boss to its left and above, of reach 10: it turns from the one side to
/// the other, and never back over the boss's far side.
#[test]
fn a_ball_reaches_ahead_of_its_corner_only() {
    let at = |x: f64, y: f64| Point2::new(x, y);
    let past = [Vec2::new(0.0, -1.0), Vec2::new(1.0, 0.0)];
    let foot = Foot {
        edge: comb(1).edges().next().unwrap().id(),
        shape: Shape::Line(
            [at(2.0, 12.0), at(2.0, -12.0)],
            [End::Free, End::Ball(10.0, past)],
        ),
        far: 10.0,
        near: 1e-5,
    };
    for (from, to, over) in [
        (at(-7.0, -11.0), at(-7.0, -5.0), false),
        (at(-7.0, -14.0), at(-7.0, -30.0), false),
        (at(9.0, -19.0), at(9.0, -30.0), true),
        (at(9.0, -20.0), at(9.0, -30.0), false),
        (at(-20.0, -14.0), at(20.0, -14.0), true),
    ] {
        assert_eq!(foot.turns_over([from, to], 0.0), over, "{from:?} {to:?}");
    }
}

/// A side on a circle of radius 1e6, whose polyline stands 0.125 off it: a ball of reach 10 about a corner 9.95 below
/// the side goes over it, and one about a corner 10.01 below does not.
#[test]
fn a_side_that_is_a_large_arc_is_met_where_it_is() {
    let big = 1e6_f64;
    let y = |x: f64| x * x / (big + (big * big - x * x).sqrt());
    let on = |x: f64| Point2::new(x, y(x));
    let side = Segment::arc(
        Point2::new(0.0, big),
        on(-1000.0),
        on(1000.0),
        Sense::Forward,
    );
    let edge = comb(1).edges().next().unwrap().id();
    for (below, met) in [(9.95, true), (10.01, false)] {
        let c = Point2::new(-500.2, y(-500.2) - below);
        let feet = [Foot {
            edge,
            shape: Shape::Line(
                [Point2::new(c.x, c.y - 5.0), c],
                [End::Free, End::Ball(10.0, [Vec2::new(0.0, 1.0); 2])],
            ),
            far: 10.0,
            near: 1e-5,
        }];
        let outline = Outline {
            sides: Vec::new(),
            feet: &feet,
            near: 1e-5,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = outline
            .reached(&side, Foot::goes_past, &mut Walk::new(&mut budget, &stop))
            .unwrap();
        assert_eq!(got.is_some(), met, "{below}");
    }
}

#[test]
fn nothing_is_read_without_a_grant_or_past_a_stop() {
    let b = comb(3);
    let got = found(&b, 9.5, &mut Budget::new(0), &Stop::new());
    assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
    let stop = Stop::new();
    stop.set();
    let mut all = Budget::unlimited();
    let got = found(&b, 9.5, &mut all, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    assert_eq!(all.used(), 0);
}

/// Every grant short of the whole cost ends as that, never as an answer about the cuts.
#[test]
fn a_short_grant_is_no_answer() {
    let b = comb(3);
    let on = |limit: u64| {
        let mut budget = Budget::new(limit);
        found(&b, 9.5, &mut budget, &Stop::new()).map(|n| (n, budget.used()))
    };
    let (n, cost) = on(u64::MAX).unwrap();
    assert_eq!(n, 3);
    for limit in 0..cost {
        let got = on(limit);
        let kind = got.as_ref().map_err(InsertError::kind);
        assert_eq!(
            kind.err(),
            Some(ErrorKind::Exhausted),
            "{limit} of {cost}: {got:?}"
        );
    }
    assert_eq!(on(cost).unwrap(), (n, cost));
}

/// Ten times the pockets report about ten times the work, with the round over them and short of them.
#[test]
fn the_work_goes_with_the_outline() {
    for over in [0.0, 4.0] {
        let work = |n: u32| {
            let mut budget = Budget::unlimited();
            let r = 2.0 + over * f64::from(n);
            let got = found(&comb(n), r, &mut budget, &Stop::new()).unwrap();
            assert_eq!(got, if over > 0.0 { n as usize } else { 0 });
            budget.used()
        };
        let (few, many) = (work(12), work(120));
        assert!(many >= 5 * few && many <= 15 * few, "{over}: {few}, {many}");
    }
}
