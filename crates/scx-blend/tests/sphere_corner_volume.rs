// Written for solidcorex. Apache-2.0.
//! A block's corner standing out of a ball: its upright edge (convex) and the two arcs where its
//! walls meet the ball (concave) rounded in one blend (PF7216, the pin's #36790).
//!
//! The volumes are a rolling ball's, integrated apart from either kernel: the ball of radius `r`
//! rolls outside, its centre `r` off the walls and, round the rounded upright, on the cylinder of
//! radius `2 r` about that round's axis, always `50 + r` from the middle; the material added is
//! what lies under it (Gauss-Legendre at 40 and at 80 points agreeing to 1e-6). The pin's one
//! blend is too full there (docs/12 `pin-sphere-box-mixed-corner-not-rolled`).

#![allow(clippy::expect_used, clippy::panic)]

use scx_brep::Brep;
use scx_check::{Class, Scope, Undecided};
use scx_num::fmath;
use scx_ssi::SsiError;
use scx_surface::Surface;

use crate::sc::{block, cut, edge_at, edges_at, frame, mm, round, sound, union, vol, with_cx};

/// The middle of each edge of the corner on the ball, and of its upright, before the turn.
const ARC_X: [f64; 3] = [10.0, 0.0, 48.989_794_855_663_56];
const ARC_Y: [f64; 3] = [0.0, 10.0, 48.989_794_855_663_56];

/// The upright's middle above the ball, and inside it (the post cut away).
const UP: [f64; 3] = [0.0, 0.0, 60.0];
const UP_IN: [f64; 3] = [0.0, 0.0, 25.0];

/// The ball of radius 50, its seam at `seam` degrees, and the 20 x 20 post whose one upright
/// runs out of the middle along +z turned `turn` degrees about x (0: out of the ball's pole);
/// and the turn itself.
fn ball_and_post(seam: f64, turn: f64) -> (Brep, Brep, impl Fn([f64; 3]) -> [f64; 3]) {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let at = move |[x, y, z]: [f64; 3]| [x, y * c - z * s, y * s + z * c];
    let (qs, qc) = fmath::sin_cos(seam.to_radians());
    let ball = with_cx(|cx| {
        scx_make::sphere(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [qc, qs, 0.0]),
            mm(50.0),
            cx,
        )
        .expect("a ball")
        .body
    });
    let post = with_cx(|cx| {
        scx_make::block(
            &frame([0.0; 3], at([0.0, 0.0, 1.0]), [1.0, 0.0, 0.0]),
            [mm(20.0), mm(20.0), mm(75.0)],
            cx,
        )
        .expect("a block")
        .body
    });
    (ball, post, at)
}

/// The pairs of faces the full check of the solid `b` leaves undecided, by their surfaces and in
/// the intersector's own words. A finding is no such pair: there is none.
fn undecided(case: &str, b: &Brep) -> Vec<[Surface; 2]> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).expect("checked"));
    assert_eq!(report.class, Class::Solid, "{case}");
    assert!(report.list.is_empty(), "{case}: {:?}", report.list);
    let surface = |f| b.face(f).expect("a face of it").surface().clone();
    report
        .undecided
        .iter()
        .map(|open| match open {
            Undecided::SsiRefused {
                a,
                b,
                cause: SsiError::Unresolved { .. },
            } => [surface(*a), surface(*b)],
            other => panic!("{case}: {other:?}"),
        })
        .collect()
}

#[test]
fn a_blocks_corner_on_a_balls_equator_rounds_to_the_rolling_balls_volume() {
    let (ball, post, at) = ball_and_post(0.0, -90.0);
    let body = union(&ball, &post);
    for (r, want) in [
        (2.0, 534_720.990_793),
        (4.0, 534_748.803_158),
        (6.0, 534_784.243_086),
    ] {
        let picks = [UP, ARC_X, ARC_Y];
        let edges: Vec<_> = picks.iter().map(|&p| edge_at(&body, at(p))).collect();
        let made = round(&body, &edges, r).expect("the corner rounds");
        let got = vol(&made);
        // the pin's answers are 0.242, 1.448 and 3.360 over
        assert!((got - want).abs() < 1e-4, "r {r}: {got} against {want}");
        // every pair is decided, the round of an arc (a canal's envelope) against the corner's
        // torus beside it at r 4 since row PF7444
        let open = undecided(&format!("r {r}"), &made);
        assert!(open.is_empty(), "r {r}: {open:?}");
    }
}

/// One arc and the upright, off the pole: the corner is a fitted patch. The solid is the same
/// however it lies, with no finding; what the full check leaves undecided at some radii and
/// places is that patch against the ball or a round it is tangent to, never two other faces.
#[test]
fn one_arc_and_the_upright_leave_only_the_corners_patch_undecided() {
    for (joined, r) in [(true, 2.0), (false, 4.0)] {
        let make = |turn: f64| {
            let (ball, post, at) = ball_and_post(200.0, turn);
            let (body, up) = if joined {
                (union(&ball, &post), UP)
            } else {
                (cut(&ball, &post), UP_IN)
            };
            let edges = [ARC_X, up].map(|p| edge_at(&body, at(p)));
            round(&body, &edges, r).expect("the arc and the upright round")
        };
        let (made, turned) = (make(-60.0), make(-90.0));
        let case = format!("joined {joined}, r {r}");
        let (got, other) = (vol(&made), vol(&turned));
        assert!((got - other).abs() < 1e-4, "{case}: {got}, {other}");
        for pair in undecided(&case, &made) {
            assert!(
                pair.iter().any(|s| matches!(s, Surface::Nurbs(_))),
                "{case}: {pair:?}"
            );
        }
    }
}

/// The two arcs rounded where the ball's pole is their common vertex and no seam runs along or
/// beside them (at 30 and at 200 degrees), the post joined and cut away: the solid of the body
/// turned 60 degrees, whose corner is off the pole, clean under the full check.
///
/// The other sets of edges that end on the pole do not build (row PF7287).
#[test]
fn both_arcs_from_a_balls_pole_round_to_the_volume_off_the_pole() {
    for joined in [true, false] {
        for r in [2.0, 4.0] {
            let make = |seam: f64, turn: f64| {
                let (ball, post, at) = ball_and_post(seam, turn);
                let body = if joined {
                    union(&ball, &post)
                } else {
                    cut(&ball, &post)
                };
                let edges = [ARC_X, ARC_Y].map(|p| edge_at(&body, at(p)));
                let case = format!("joined {joined}, r {r}, seam {seam}, turn {turn}");
                let made = round(&body, &edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made);
                (case, vol(&made))
            };
            let (_, off) = make(200.0, -60.0);
            for seam in [30.0, 200.0] {
                let (case, got) = make(seam, 0.0);
                assert!((got - off).abs() < 1e-4, "{case}: {got} for {off}");
            }
        }
    }
}

/// The pin's #33443: the rim round of a pocket, then its four upright corners. Each upright
/// round adds its corner's column below the rim round and something more beside it.
#[test]
fn a_pockets_uprights_round_under_its_rim_round() {
    let body = cut(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &block([8.0, 8.0, 10.0], [24.0, 14.0, 12.0]),
    );
    let rim = edges_at(
        &body,
        &[
            [20.0, 8.0, 20.0],
            [20.0, 22.0, 20.0],
            [8.0, 15.0, 20.0],
            [32.0, 15.0, 20.0],
        ],
    );
    let one = round(&body, &rim, 2.0).expect("the rim rounds");
    for r in [1.0, 2.0, 2.5] {
        let up = edges_at(
            &one,
            &[
                [8.0, 8.0, 14.0],
                [32.0, 8.0, 14.0],
                [32.0, 22.0, 14.0],
                [8.0, 22.0, 14.0],
            ],
        );
        let two = round(&one, &up, r).expect("the uprights round");
        let columns = 4.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r * 8.0;
        let more = vol(&two) - vol(&one) - columns;
        assert!(more > 0.0 && more < 4.0 * r * r * 2.0, "r {r}: {more}");
    }
}

/// The control of #33443, convex: a block's two top edges at a corner rounded, then the upright
/// there: the three equal quarter cylinders meet in the corner. What goes past the upright's
/// column below the rounds is what stands under them there, outside the upright's.
#[test]
fn a_blocks_upright_rounds_under_its_top_rounds() {
    let body = block([0.0; 3], [40.0, 30.0, 20.0]);
    let tops = edges_at(&body, &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0]]);
    let one = round(&body, &tops, 2.0).expect("the top edges round");
    let two = round(&one, &[edge_at(&one, [0.0, 0.0, 9.0])], 2.0).expect("the upright rounds");
    let column = (1.0 - std::f64::consts::FRAC_PI_4) * 4.0 * 18.0;
    // Under the two rounds, inward x and y from the axes, the solid stands (4 - max(x, y)^2)^(1/2)
    // above their level. Outside the quarter disc of radius 2, by the diagonal's symmetry:
    // 2 int_{2^(1/2)}^{2} (4 - x^2)^(1/2) (x - (4 - x^2)^(1/2)) dx = 8 2^(1/2) - 32/3
    let corner = 8.0 * std::f64::consts::SQRT_2 - 32.0 / 3.0;
    let more = vol(&one) - vol(&two) - column;
    assert!((more - corner).abs() < 1e-6, "{more} for {corner}");
}
