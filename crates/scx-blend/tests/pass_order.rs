// Written for solidcorex. Apache-2.0.
//! Rounds of both bends in one blend whose corners want opposite orders (row `PF7198`),
//! against closed forms.
//!
//! At a notch's corner one concave upright meets two convex top edges: the upright's fill
//! goes first and the top's round wraps around it. At a post's foot one convex upright meets
//! two concave foot edges: the foot turns about the rounded upright. In one blend each place
//! keeps its own order; where the two hang together, as on the L-shaped boss and pocket, one
//! call builds both.
//!
//! Truth (Pappus). A round of radius `r` in a square corner has the section `S r^2`, `S = 1 -
//! pi / 4`, and the moment `M r^3`, `M = 5 / 6 - pi / 4`, about either wall. Run a quarter
//! turn about an upright's round of radius `q` it holds `(pi / 2) (S q r^2 +- M r^3)`: plus
//! where the section stands outside the turn, minus inside it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, RollRefusedWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const S: f64 = 1.0 - FRAC_PI_4;
const M: f64 = 5.0 / 6.0 - FRAC_PI_4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block from `lo` to `hi`.
fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    with_cx(Proofs::Prove, |cx| block(&at, size, cx).unwrap().body)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

/// The slab, 40 by 40 (or `long` in x) by 5, its top at z = 0.
fn slab(long: f64) -> Brep {
    bx([-20.0, -20.0, -5.0], [long - 20.0, 20.0, 0.0])
}

/// The slab with a corner beyond (10, 10) cut away, 10 by 10, through it.
fn notched(long: f64) -> Brep {
    let tool = bx([10.0, 10.0, -6.0], [20.0, 30.0, 6.0]);
    joined(&slab(long), &tool, BooleanOp::Subtract)
}

/// `body` with a post 6 by 6 by 8 on its top, centred on `at`.
fn posted(body: &Brep, at: [f64; 2]) -> Brep {
    let [x, y] = at;
    let post = bx([x - 3.0, y - 3.0, -1.0], [x + 3.0, y + 3.0, 8.0]);
    joined(body, &post, BooleanOp::Union)
}

/// The L about `x`: the square of half side 6 without its quarter beyond (0, 0), from `lo` to
/// `hi`.
fn ell(x: f64, lo: f64, hi: f64) -> Brep {
    let tool = bx([x, 0.0, lo - 1.0], [x + 7.0, 7.0, hi + 1.0]);
    let square = bx([x - 6.0, -6.0, lo], [x + 6.0, 6.0, hi]);
    joined(&square, &tool, BooleanOp::Subtract)
}

/// The ends of `e`.
fn ends(b: &Brep, e: EdgeId) -> [[f64; 3]; 2] {
    b.edge(e).unwrap().ends().map(|v| {
        let p = b.vertex(v).unwrap().point();
        [p.x, p.y, p.z]
    })
}

/// The edges of `b` with both ends over the square of half side `h` about `at`: the uprights
/// (`None`) or those lying at a height.
fn over(b: &Brep, at: [f64; 2], h: f64, z: Option<f64>) -> Vec<EdgeId> {
    b.edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            let p = ends(b, e);
            let inside = p
                .iter()
                .all(|p| (p[0] - at[0]).abs() < h + 1e-9 && (p[1] - at[1]).abs() < h + 1e-9);
            inside
                && match z {
                    None => (p[0][2] - p[1][2]).abs() > 1.0,
                    Some(z) => p.iter().all(|p| (p[2] - z).abs() < 1e-9),
                }
        })
        .collect()
}

/// The notch's upright and its two top edges.
fn notch_edges(b: &Brep) -> Vec<EdgeId> {
    let corner = |p: &[f64; 3]| (p[0] - 10.0).abs() < 1e-9 && (p[1] - 10.0).abs() < 1e-9;
    b.edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            let p = ends(b, e);
            p.iter().all(corner) || (p.iter().any(corner) && p.iter().all(|p| p[2].abs() < 1e-9))
        })
        .collect()
}

/// A post's uprights and foot.
fn post_edges(b: &Brep, at: [f64; 2]) -> Vec<EdgeId> {
    let mut e = over(b, at, 3.0, None);
    e.extend(over(b, at, 3.0, Some(0.0)));
    e
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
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

/// What the notch's corner takes off the slab, its upright and top rounded `r`.
fn notch_takes(r: f64) -> f64 {
    500.0 - 5.0 * S * r * r + 2.0 * S * r * r * (10.0 - r) + FRAC_PI_2 * (S + M) * r * r * r
}

/// What a post holds with its uprights and foot rounded `r`.
fn post_holds(r: f64) -> f64 {
    288.0 - 32.0 * S * r * r + S * r * r * (24.0 - 8.0 * r) + 2.0 * PI * (S + M) * r * r * r
}

/// What a round of radius `a` holds at a square corner beside its walls' whole runs, along an
/// upright rounded `q`. `same`: both bend one way, so the round turns inside the upright's,
/// which no ball larger than `q` does: past it the upright's ball rolls on along the crease of the
/// two walls' rounds (`scx_testkit::tight_corner`; at `a = q` the ball's `pi a^3 / 12`).
fn corner_holds(a: f64, q: f64, same: bool) -> f64 {
    if same && a > q {
        return scx_testkit::tight_corner::holds(a, q, FRAC_PI_2) - 2.0 * S * a * a * a;
    }
    let m = if same { -M } else { M };
    FRAC_PI_2 * (S * q * a * a + m * a * a * a) - 2.0 * S * a * a * q
}

/// What a loop rounded `a` along walls `run` long holds, `same` of its corners bending as it
/// does and `other` the other way.
fn loop_holds(a: f64, q: f64, run: f64, same: f64, other: f64) -> f64 {
    S * a * a * run + same * corner_holds(a, q, true) + other * corner_holds(a, q, false)
}

/// What an L boss 8 high holds, its uprights rounded `q`, its foot `f` and its top `t`.
fn boss_holds([q, f, t]: [f64; 3]) -> f64 {
    864.0 - 32.0 * S * q * q + loop_holds(f, q, 48.0, 1.0, 5.0) - loop_holds(t, q, 48.0, 5.0, 1.0)
}

/// What an L pocket 3 deep takes, its uprights rounded `q`, its floor `f` and its rim `t`.
fn pocket_takes([q, f, t]: [f64; 3]) -> f64 {
    324.0 - 12.0 * S * q * q - loop_holds(f, q, 48.0, 5.0, 1.0) + loop_holds(t, q, 48.0, 1.0, 5.0)
}

/// What the square post holds, its uprights rounded `q`, its foot `f` and its top `t`.
fn square_holds([q, f, t]: [f64; 3]) -> f64 {
    288.0 - 32.0 * S * q * q + loop_holds(f, q, 24.0, 0.0, 4.0) - loop_holds(t, q, 24.0, 4.0, 0.0)
}

/// The L boss about `x`, or the L pocket, on the slab `long`.
fn l_body(boss: bool, x: f64, long: f64) -> Brep {
    if boss {
        joined(&slab(long), &ell(x, -1.0, 8.0), BooleanOp::Union)
    } else {
        joined(&slab(long), &ell(x, -3.0, 1.0), BooleanOp::Subtract)
    }
}

/// Its uprights, its lower and its upper loop, rounded `sizes`.
fn l_asks(b: &Brep, boss: bool, x: f64, sizes: [f64; 3]) -> Vec<BlendAsk> {
    let [low, high] = if boss { [0.0, 8.0] } else { [-3.0, 0.0] };
    let picks = [None, Some(low), Some(high)].map(|z| over(b, [x, 0.0], 6.0, z));
    assert_eq!(picks.each_ref().map(Vec::len), [6; 3]);
    picks
        .into_iter()
        .zip(sizes)
        .map(|(e, r)| round(e, r))
        .collect()
}

/// Blends `body` under `proofs`: the result's volume and the Full check's findings.
fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<(f64, usize), InsertError> {
    with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx).map(|o| {
            let found = scx_check::check(&o.done.body, cx, Scope::Full).unwrap();
            (vol(&o.done.body), found.list.len())
        })
    })
}

/// Every way of `ways` passes the Full check and has its volume, to its last figure. All are
/// run before the test fails.
fn all_right(ways: &[(String, &Brep, &[BlendAsk], f64, f64)]) {
    let wrong = wrongs(ways);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The ways of `ways` that are refused or not as given, each in words.
fn wrongs(ways: &[(String, &Brep, &[BlendAsk], f64, f64)]) -> Vec<String> {
    let mut wrong = Vec::new();
    for (what, b, asks, truth, within) in ways {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match blended(b, asks, proofs) {
                Ok((v, 0)) if (v - truth).abs() <= *within => {}
                Ok((v, found)) => wrong.push(format!(
                    "{what}, {proofs:?}: volume {v}, off by {:e}, {found} findings",
                    v - truth
                )),
                Err(e) => wrong.push(format!("{what}, {proofs:?}: refused: {e}")),
            }
        }
    }
    wrong
}

/// `body` between planes and its NURBS twin, the edges of `parts` rounded `r` in one blend,
/// against `truth`.
fn all_ways(what: &str, body: &Brep, parts: &[Vec<EdgeId>], r: f64, truth: f64) {
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let one = [round(parts.concat(), r)];
    all_right(&[
        (format!("{what}, planes"), body, &one, truth, 1e-9 * truth),
        (format!("{what}, nets"), &twin, &one, truth, 1e-6),
    ]);
}

#[test]
fn a_post_s_foot_turns_about_its_rounded_uprights_beside_a_notch() {
    // (6, 6) stands 1 mm from the notch's corner
    for (at, long, r) in [
        ([0.0, 0.0], 40.0, 1.0),
        ([2000.0, 0.0], 2040.0, 1.0),
        ([6.0, 6.0], 40.0, 1.0),
        ([6.0, 6.0], 40.0, 0.5),
    ] {
        let body = posted(&notched(long), at);
        let parts = [notch_edges(&body), post_edges(&body, at)];
        assert_eq!(parts.each_ref().map(Vec::len), [3, 8]);
        let truth = 200.0 * long - notch_takes(r) + post_holds(r);
        let what = format!("post at {at:?}, r {r}");
        if at == [6.0, 6.0] && r == 1.0 {
            // its twin is refused, a rail running on past an edge not asked
            let one = [round(parts.concat(), r)];
            all_right(&[(what, &body, &one, truth, 1e-8)]);
        } else {
            all_ways(&what, &body, &parts, r, truth);
        }
    }
}

/// The notch's upright rounded 3 and all else 1: the top's round turns 3 outside the wall.
#[test]
fn a_notch_s_larger_upright_goes_first_beside_a_post() {
    let body = posted(&notched(40.0), [0.0, 0.0]);
    let (up, mut rest): (Vec<EdgeId>, Vec<EdgeId>) = notch_edges(&body)
        .into_iter()
        .partition(|&e| ends(&body, e).iter().any(|p| p[2] < -1.0));
    rest.extend(post_edges(&body, [0.0, 0.0]));
    assert_eq!([up.len(), rest.len()], [1, 10]);
    let asks = [round(up, 3.0), round(rest, 1.0)];
    let takes = 500.0 - 45.0 * S + 2.0 * S * 7.0 + FRAC_PI_2 * (3.0 * S + M);
    let truth = 8000.0 - takes + post_holds(1.0);
    all_right(&[("upright 3".to_owned(), &body, &asks, truth, 1e-8)]);
}

#[test]
fn a_mirrored_post_and_notch_take_the_same_order() {
    let notch = bx([-30.0, 10.0, -6.0], [-10.0, 30.0, 6.0]);
    let body = joined(&slab(40.0), &notch, BooleanOp::Subtract);
    let body = posted(&body, [-1.0, 2.0]);
    let corner = |p: &[f64; 3]| (p[0] + 10.0).abs() < 1e-9 && (p[1] - 10.0).abs() < 1e-9;
    let mut e = Vec::new();
    e.extend(body.edges().map(scx_brep::Edge::id).filter(|&e| {
        let p = ends(&body, e);
        p.iter().all(corner) || (p.iter().any(corner) && p.iter().all(|p| p[2].abs() < 1e-9))
    }));
    let parts = [post_edges(&body, [-1.0, 2.0]), e];
    assert_eq!(parts.each_ref().map(Vec::len), [8, 3]);
    let truth = 8000.0 - notch_takes(1.0) + post_holds(1.0);
    all_ways("mirrored", &body, &parts, 1.0, truth);
}

#[test]
fn two_posts_and_two_notches_each_keep_their_order() {
    let second = bx([10.0, -30.0, -6.0], [20.0, -10.0, 6.0]);
    let mut body = joined(&notched(40.0), &second, BooleanOp::Subtract);
    let posts = [[-10.0, -10.0], [0.0, 4.0]];
    for at in posts {
        body = posted(&body, at);
    }
    let mut e = Vec::new();
    let corner = |p: &[f64; 3]| (p[0] - 10.0).abs() < 1e-9 && (p[1] + 10.0).abs() < 1e-9;
    e.extend(body.edges().map(scx_brep::Edge::id).filter(|&e| {
        let p = ends(&body, e);
        p.iter().all(corner) || (p.iter().any(corner) && p.iter().all(|p| p[2].abs() < 1e-9))
    }));
    let mut parts = vec![notch_edges(&body), e];
    parts.extend(posts.map(|at| post_edges(&body, at)));
    assert_eq!(parts.iter().map(Vec::len).collect::<Vec<_>>(), [3, 3, 8, 8]);
    let truth = 8000.0 + 2.0 * (post_holds(1.0) - notch_takes(1.0));
    all_ways("two and two", &body, &parts, 1.0, truth);
}

/// The corners hang together in a circle, so at one size the group is one call, every corner
/// filled. The foot at the concave upright's end is the ball of the one radius. Uprights of
/// another size than a loop go first, also where one of their corners alone would not ask it (2,
/// 1, 1: the top corner of a convex upright does, its foot is below the fold).
#[test]
fn an_l_boss_and_an_l_pocket_round_every_corner() {
    let near = [[1.0; 3], [2.0; 3]].map(|s| (true, 0.0, s));
    let far = [(true, [1.0; 3]), (true, [2.0; 3]), (false, [1.0; 3])];
    let mut ways = near.to_vec();
    ways.push((false, 0.0, [1.0; 3]));
    ways.extend(far.map(|(boss, s)| (boss, 2000.0, s)));
    for s in SIZES {
        ways.push((true, 0.0, s));
        if !POCKET_REFUSED.contains(&s) {
            ways.push((false, 0.0, s));
        }
    }
    let mut wrong = Vec::new();
    for (boss, x, sizes) in ways {
        let body = l_body(boss, x, x + 40.0);
        let asks = l_asks(&body, boss, x, sizes);
        let own = if boss {
            boss_holds(sizes)
        } else {
            -pocket_takes(sizes)
        };
        let truth = 200.0 * (x + 40.0) + own;
        let what = format!("boss {boss} at {x}, {sizes:?}");
        wrong.extend(wrongs(&[(what, &body, &asks, truth, 1e-9 * truth)]));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

fn ball(at: [f64; 3], r: f64) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| sphere(&f, mm(r), cx).unwrap().body)
}

/// On nets a foot is rolled after its upright's round. The boss's uprights hang together with
/// its top edges, and two of those are the pair at the concave upright, which goes before them:
/// refused by name, the top flat or a sphere (where the concave upright's own corner is rolled).
#[test]
fn a_group_that_holds_another_corner_s_pair_does_not_go_first() {
    let flat = l_body(true, 0.0, 40.0);
    let tall = ell(0.0, -1.0, 12.0);
    // its poles level and its seam below, off the L's corners
    let on = Frame::new(Point3::new(0.0, 0.0, -2.0), Vec3::X, -Vec3::Z).unwrap();
    let dome = with_cx(Proofs::Prove, |cx| sphere(&on, mm(12.0), cx).unwrap().body);
    let domed = joined(&tall, &dome, BooleanOp::Intersect);
    let domed = joined(&slab(40.0), &domed, BooleanOp::Union);
    for (name, body) in [("flat", flat), ("domed", domed)] {
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let mut edges = over(&twin, [0.0; 2], 6.0, None);
        edges.extend(over(&twin, [0.0; 2], 6.0, Some(0.0)));
        let rims: Vec<EdgeId> = (twin.edges().map(scx_brep::Edge::id))
            .filter(|&e| ends(&twin, e).iter().all(|p| p[2] > 1.0) && !edges.contains(&e))
            .collect();
        edges.extend(rims);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = blended(&twin, &[round(edges.clone(), 1.0)], proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::RollRefused {
                        why: RollRefusedWhy::Shared,
                        ..
                    })
                ),
                "{name}: {got:?}"
            );
        }
    }
}

/// A ball with a square post on it and a square pocket under it: the post's convex uprights and
/// the pocket's concave ones are each the odd edges of corners on the ball, and go first
/// together, neither holding the other's pair. One request changes the volume by the sum of
/// what each does alone, in either order of the asks.
#[test]
fn both_odd_bends_go_first_in_groups_of_their_own() {
    let post = bx([-3.0, -3.0, 6.0], [3.0, 3.0, 20.0]);
    let pocket = bx([-3.0, -3.0, -20.0], [3.0, 3.0, -6.0]);
    let body = joined(&ball([0.0; 3], 12.0), &post, BooleanOp::Union);
    let body = joined(&body, &pocket, BooleanOp::Subtract);
    // where the walls' corners meet the ball
    let z = 126.0_f64.sqrt();
    let asks = |side: f64| -> [BlendAsk; 2] {
        let (mut ups, mut rim) = (Vec::new(), Vec::new());
        for e in body.edges() {
            let p = ends(&body, e.id());
            let square = |p: &[f64; 3]| p[0].abs() < 3.0 + 1e-6 && p[1].abs() < 3.0 + 1e-6;
            if !p.iter().all(square) {
                continue;
            }
            // the ball's seam may end on a wall's middle, so the rim is read by its height
            let on_ball = |p: &[f64; 3]| {
                p[2] * side > z - 1e-6
                    && (fmath::hypot(fmath::hypot(p[0], p[1]), p[2]) - 12.0).abs() < 1e-6
            };
            let wall = p.iter().all(|p| p[0].abs().max(p[1].abs()) > 3.0 - 1e-6);
            // not the ball's own seam, from the post to the pocket
            let upright = p.iter().all(|p| p[0].abs().min(p[1].abs()) > 3.0 - 1e-6);
            if (p[0][2] - p[1][2]).abs() > 2.0 && p.iter().any(on_ball) && upright {
                ups.push(e.id());
            } else if p.iter().all(on_ball) && wall {
                rim.push(e.id());
            }
        }
        assert_eq!(ups.len(), 4);
        assert!(rim.len() == 4 || rim.len() == 5, "{}", rim.len());
        [round(ups, 1.0), round(rim, 0.5)]
    };
    let [post, pocket] = [asks(1.0), asks(-1.0)];
    let bare = vol(&body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let alone = [&post, &pocket].map(|a| {
            let (v, found) = blended(&body, a, proofs).unwrap();
            assert_eq!(found, 0);
            v - bare
        });
        assert!(alone[0].abs() > 1e-3 && alone[1].abs() > 1e-3, "{alone:?}");
        for asks in [
            [&post[..], &pocket[..]].concat(),
            [&pocket[..], &post[..]].concat(),
        ] {
            let (v, found) = blended(&body, &asks, proofs).unwrap();
            let off = v - (bare + alone[0] + alone[1]);
            assert!(
                off.abs() <= 1e-6 && found == 0,
                "{proofs:?}: off {off:e}, {found} findings"
            );
        }
    }
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// Round uprights with a chamfered loop: one call does not fill a corner of one round and two
/// chamfers, as a post's alone, and is refused. In passes the foot was cut about the still sharp
/// uprights and the body came out 0.26 to 2.80 mm3 too full.
#[test]
fn a_chamfered_loop_beside_round_uprights_is_refused_not_built_wrong() {
    for boss in [true, false] {
        let body = l_body(boss, 0.0, 40.0);
        let [low, high] = if boss { [0.0, 8.0] } else { [-3.0, 0.0] };
        let [ups, foot, top] = [None, Some(low), Some(high)].map(|z| over(&body, [0.0; 2], 6.0, z));
        for (rounds, chamfers) in [
            ([ups.clone(), top.clone()].concat(), foot.clone()),
            ([ups.clone(), foot.clone()].concat(), top.clone()),
            (ups.clone(), [foot, top].concat()),
        ] {
            let asks = [round(rounds, 1.0), chamfer(chamfers, 1.0)];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = blended(&body, &asks, proofs);
                assert!(
                    matches!(got, Err(InsertError::CornerSolve { .. })),
                    "{got:?}"
                );
            }
        }
    }
}

/// Chamfers are cut by planes laid out from the sharp edges, the same in any order: 28/3 off
/// the L boss of 8864, as the pin gives.
#[test]
fn an_l_boss_s_chamfers_keep_their_volume() {
    let body = l_body(true, 0.0, 40.0);
    let edges = [None, Some(0.0), Some(8.0)].map(|z| over(&body, [0.0; 2], 6.0, z));
    let asks = [chamfer(edges.concat(), 1.0)];
    let truth = 8864.0 - 28.0 / 3.0;
    all_right(&[("chamfered".to_owned(), &body, &asks, truth, 1e-8)]);
}

/// Uprights, foot and top (floor and rim) of unlike sizes.
const SIZES: [[f64; 3]; 16] = [
    [2.0, 1.0, 1.0],
    [1.5, 1.0, 1.0],
    [2.0, 0.9, 0.9],
    [2.0, 0.5, 1.0],
    [2.0, 1.0, 0.5],
    [1.0, 1.0, 0.5],
    [2.0, 1.5, 1.0],
    [2.4, 1.0, 1.0],
    [2.5, 1.0, 1.0],
    [1.0, 2.0, 1.0],
    [1.0, 1.0, 2.0],
    [1.0, 2.0, 2.0],
    [0.5, 1.0, 1.0],
    [1.0, 1.5, 1.5],
    [1.0, 1.5, 0.5],
    [1.0, 0.5, 1.5],
];

/// Of [`SIZES`], those the L pocket, 3 deep, is refused at by name, as before: a loop larger than
/// the uprights leaves a corner's setback or the rolled ball no room.
const POCKET_REFUSED: [[f64; 3]; 4] = [
    [1.0, 2.0, 1.0],
    [1.0, 1.0, 2.0],
    [1.0, 2.0, 2.0],
    [1.0, 1.5, 1.5],
];

#[test]
fn an_l_pocket_s_larger_loops_are_refused_by_name() {
    let body = l_body(false, 0.0, 40.0);
    for sizes in POCKET_REFUSED {
        let asks = l_asks(&body, false, 0.0, sizes);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = blended(&body, &asks, proofs);
            let named = matches!(
                got,
                Err(InsertError::RollRefused { .. } | InsertError::Fill { .. })
            );
            assert!(named, "{sizes:?}, {proofs:?}: {got:?}");
        }
    }
}

#[test]
fn a_post_of_unlike_sizes() {
    let body = posted(&slab(40.0), [0.0, 0.0]);
    let picks = [None, Some(0.0), Some(8.0)].map(|z| over(&body, [0.0; 2], 3.0, z));
    assert_eq!(picks.each_ref().map(Vec::len), [4; 3]);
    let mut wrong = Vec::new();
    for sizes in SIZES {
        let asks: Vec<BlendAsk> = (picks.iter().zip(sizes))
            .map(|(e, r)| round(e.clone(), r))
            .collect();
        let truth = 8000.0 + square_holds(sizes);
        let what = format!("post, {sizes:?}");
        wrong.extend(wrongs(&[(what, &body, &asks, truth, 1e-8)]));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// On nets, a post with its top asked too (rows `PF7351`, `PF7566`). Each upright's top corner is
/// one of one bend with the larger round odd, and its foot, on the same edge, a mixed corner
/// below the fold (2, 1, 1) or past it (2.5, 1, 1): each corner keeps its own passes and the body
/// is the closed form. Uprights smaller than the top are the tight corner, refused by name at a
/// top vertex.
#[test]
fn a_post_on_nets_with_larger_uprights_is_rolled_top_and_foot() {
    let body = posted(&slab(40.0), [0.0, 0.0]);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let picks = [None, Some(0.0), Some(8.0)].map(|z| over(&twin, [0.0; 2], 3.0, z));
    assert_eq!(picks.each_ref().map(Vec::len), [4; 3]);
    let asks = |sizes: [f64; 3]| -> Vec<BlendAsk> {
        (picks.iter().zip(sizes))
            .map(|(e, r)| round(e.clone(), r))
            .collect()
    };
    for sizes in [[2.0, 1.0, 1.0], [2.5, 1.0, 1.0]] {
        let truth = 8000.0 + square_holds(sizes);
        all_right(&[(format!("nets, {sizes:?}"), &twin, &asks(sizes), truth, 1e-5)]);
    }
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = blended(&twin, &asks([1.0, 1.5, 1.5]), proofs);
        let Err(InsertError::ViaSetback { vertex, why, .. }) = got else {
            panic!("{proofs:?}: {got:?}");
        };
        assert_eq!(why, scx_blend::SetbackWhy::UnequalSizes, "{proofs:?}");
        let z = twin.vertex(vertex).unwrap().point().z;
        assert!((z - 8.0).abs() < 1e-9, "{proofs:?}: at height {z}");
    }
}

/// On nets, a post's uprights and foot of unlike sizes, its top not asked.
#[test]
fn a_post_s_foot_on_nets_of_another_size_than_its_uprights() {
    let body = posted(&slab(40.0), [0.0, 0.0]);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let picks = [None, Some(0.0)].map(|z| over(&twin, [0.0; 2], 3.0, z));
    assert_eq!(picks.each_ref().map(Vec::len), [4; 2]);
    for (q, f) in [(2.0, 1.0), (1.0, 2.0)] {
        let asks: Vec<BlendAsk> = (picks.iter().zip([q, f]))
            .map(|(e, r)| round(e.clone(), r))
            .collect();
        let truth = 8000.0 + square_holds([q, f, 0.0]);
        all_right(&[(format!("nets, {q}, {f}"), &twin, &asks, truth, 1e-6)]);
    }
}

/// A slab's corner, its upright 2 and its top 1, goes in two passes; the second also wraps the
/// top's round about the notch's upright, on an arc no caller's edge is. Its face is named by
/// the ask and the chain it runs on from.
#[test]
fn a_wrap_in_the_second_of_two_passes_is_named_by_its_ask() {
    let body = notched(40.0);
    let corner = |p: &[f64; 3]| (p[0] + 20.0).abs() < 1e-9 && (p[1] + 20.0).abs() < 1e-9;
    let (mut up, mut top) = (Vec::new(), Vec::new());
    for e in body.edges().map(scx_brep::Edge::id) {
        let p = ends(&body, e);
        if p.iter().all(corner) {
            up.push(e);
        } else if p.iter().any(corner) && p.iter().all(|p| p[2].abs() < 1e-9) {
            top.push(e);
        }
    }
    assert_eq!([up.len(), top.len()], [1, 2]);
    let asks = [
        round(up, 2.0),
        round(top, 1.0),
        round(notch_edges(&body), 1.0),
    ];
    let takes = 20.0 * S + S * 80.0 + corner_holds(1.0, 2.0, true);
    let truth = 8000.0 - notch_takes(1.0) - takes;
    all_right(&[("corner and notch".to_owned(), &body, &asks, truth, 1e-8)]);
    let made = with_cx(Proofs::Prove, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .made
    });
    let known = |e: EdgeId| body.edge(e).is_some();
    let wrap: Vec<_> = made.iter().filter(|m| !known(m.edge())).collect();
    assert_eq!(wrap.len(), 1);
    let beside = (made.iter())
        .find(|m| m.ask() == 2 && m.chain() == wrap[0].chain() && known(m.edge()))
        .expect("the wrap runs on from an asked edge of its ask");
    assert!(asks[2].edges.contains(&beside.edge()));
    assert_eq!(wrap[0].ask(), 2);
}

/// A ball cut flat at the top, a post on the flat, its uprights 2 and its loops 1, and a square
/// pocket under it. The post's uprights go first with a corner below the fold; that does not
/// send the pocket's corners on the ball back to one pass. The one request changes the volume by
/// the post's closed form and what the pocket does alone.
#[test]
fn a_post_s_larger_uprights_leave_a_pocket_on_a_ball_its_passes() {
    let half = bx([-20.0, -20.0, -20.0], [20.0, 20.0, 0.0]);
    let post = bx([-3.0, -3.0, -1.0], [3.0, 3.0, 8.0]);
    let pocket = bx([-3.0, -3.0, -30.0], [3.0, 3.0, -14.0]);
    let body = joined(&ball([0.0, 0.0, -8.0], 12.0), &half, BooleanOp::Intersect);
    let body = joined(&body, &post, BooleanOp::Union);
    let body = joined(&body, &pocket, BooleanOp::Subtract);
    let on_wall = |p: &[f64; 3]| {
        let (x, y) = (p[0].abs(), p[1].abs());
        x < 3.0 + 1e-6 && y < 3.0 + 1e-6 && x.max(y) > 3.0 - 1e-6
    };
    let (mut ups, mut rim) = (Vec::new(), Vec::new());
    for e in body.edges().map(scx_brep::Edge::id) {
        let p = ends(&body, e);
        if !p.iter().all(|p| on_wall(p) && p[2] < -13.9) {
            continue;
        }
        let level = |h: f64| p.iter().all(|p| (p[2] - h).abs() < 1e-6);
        if (p[0][2] - p[1][2]).abs() > 1.0 {
            ups.push(e);
        } else if !level(-14.0) {
            rim.push(e);
        }
    }
    assert_eq!(ups.len(), 4);
    assert!(rim.len() == 4 || rim.len() == 5, "{}", rim.len());
    let pocket = [round(ups, 1.0), round(rim, 0.5)];
    let picks = [None, Some(0.0), Some(8.0)].map(|z| over(&body, [0.0; 2], 3.0, z));
    let picks = picks.map(|e| {
        let above = |e: &EdgeId| ends(&body, *e).iter().all(|p| p[2] > -1e-6);
        e.into_iter().filter(above).collect::<Vec<_>>()
    });
    assert_eq!(picks.each_ref().map(Vec::len), [4; 3]);
    let sizes = [2.0, 1.0, 1.0];
    let post: Vec<BlendAsk> = (picks.into_iter().zip(sizes))
        .map(|(e, r)| round(e, r))
        .collect();
    let bare = vol(&body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (alone, found) = blended(&body, &pocket, proofs).unwrap();
        assert_eq!(found, 0);
        let (v, found) = blended(&body, &[&post[..], &pocket[..]].concat(), proofs).unwrap();
        let off = v - alone - (square_holds(sizes) - 288.0);
        assert!(
            off.abs() <= 1e-6 && found == 0,
            "{proofs:?}: off {off:e}, {found} findings, the pocket's {:e}",
            alone - bare
        );
    }
}

/// The cube `[-5, 5]^3` less the step `x >= 0, y >= 1, z >= 0`, every edge rounded 0.5 but the
/// concave one along `x`, rounded `k`: three unlike concave rounds at its one end, a mixed corner
/// at its other, below the fold at 0.7 and 1. The truths are an integral's apart from the kernel.
#[test]
fn a_step_s_larger_concave_edge_goes_first_among_every_edge() {
    let step = bx([0.0, 1.0, 0.0], [6.0, 6.0, 6.0]);
    let cube = bx([-5.0; 3], [5.0; 3]);
    let body = joined(&cube, &step, BooleanOp::Subtract);
    let on = |p: &[f64; 3]| (p[1] - 1.0).abs() < 1e-9 && p[2].abs() < 1e-9;
    let (one, rest): (Vec<EdgeId>, Vec<EdgeId>) =
        (body.edges().map(scx_brep::Edge::id)).partition(|&e| ends(&body, e).iter().all(on));
    assert_eq!(one.len(), 1);
    let mut wrong = Vec::new();
    for (k, truth) in [
        (0.5, 893.756_579_038),
        (0.7, 894.014_101_242),
        (1.0, 894.561_335_926),
        (1.5, 895.902_597_404),
    ] {
        let asks = [round(rest.clone(), 0.5), round(one.clone(), k)];
        wrong.extend(wrongs(&[(format!("step {k}"), &body, &asks, truth, 1e-8)]));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A slab's upright rounded 1 before, then its top rounded 2 there in one blend with a notch: the
/// top's arc about the upright is `PF102`'s tight corner, on no chain of the plan, and goes in the
/// pass of the rounds beside it.
#[test]
fn a_tight_arc_beside_a_notch_is_rounded_with_its_neighbours() {
    let sharp = notched(40.0);
    let near = |p: &[f64; 3]| p[0] < -18.9 && p[1] < -18.9;
    let up: Vec<EdgeId> = (sharp.edges().map(scx_brep::Edge::id))
        .filter(|&e| ends(&sharp, e).iter().all(near))
        .collect();
    assert_eq!(up.len(), 1);
    let body = with_cx(Proofs::Prove, |cx| {
        let asks = [round(up, 1.0)];
        blend_with(&sharp, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    });
    let top: Vec<EdgeId> = (body.edges().map(scx_brep::Edge::id))
        .filter(|&e| {
            let p = ends(&body, e);
            p.iter().any(near) && p.iter().all(|p| p[2].abs() < 1e-9)
        })
        .collect();
    assert_eq!(top.len(), 3);
    let asks = [round(top, 2.0), round(notch_edges(&body), 1.0)];
    let takes = 5.0 * S + 320.0 * S + corner_holds(2.0, 1.0, true);
    let truth = 8000.0 - notch_takes(1.0) - takes;
    all_right(&[("tight arc and notch".to_owned(), &body, &asks, truth, 1e-8)]);
}

/// The slab `long` with a half pipe 4 long and of radius 2 sunk in its top along x at each of
/// `slots`, and a post 6 by 6 by 8 at x 0.
fn slotted(long: f64, slots: &[f64]) -> Brep {
    let base = posted(&slab(long), [0.0, 0.0]);
    slots.iter().fold(base, |b, x| {
        let at = Frame::new(Point3::new(x - 2.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
        let pipe = with_cx(Proofs::Prove, |cx| {
            cylinder(&at, mm(2.0), mm(4.0), cx).unwrap().body
        });
        joined(&b, &pipe, BooleanOp::Subtract)
    })
}

/// A half pipe's end wall meets its floor in a half circle, whose round's seam leaves the plane
/// the top's round is wrapped in, so its group is built again in one call (row `PT67f`). Two
/// such pipes apart cost one second start, not one each (row `PF7456`), and a post beside them
/// keeps its own order.
#[test]
fn two_half_pipes_start_again_once_beside_a_post() {
    const LONG: f64 = 80.0;
    const R: f64 = 0.25;
    let run = |slots: &[f64], post: bool, turned: bool, proofs: Proofs| {
        let body = slotted(LONG, slots);
        // the half circles too, whose ends are on the top
        let mut parts: Vec<Vec<EdgeId>> = (slots.iter())
            .map(|&x| over(&body, [x, 0.0], 2.0, Some(0.0)))
            .collect();
        assert!(parts.iter().all(|p| p.len() == 6));
        if post {
            parts.push(post_edges(&body, [0.0, 0.0]));
        }
        if turned {
            parts.reverse();
        }
        let asks: Vec<BlendAsk> = parts.into_iter().map(|e| round(e, R)).collect();
        with_cx(proofs, |cx| {
            let out = blend_with(&body, &asks, &BlendOptions::default(), cx).unwrap();
            let found = scx_check::check(&out.done.body, cx, Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{:?}", found.list);
            let debt = sampled_warnings(&out.done.body);
            let retried = (debt.iter()).any(|w| {
                matches!(
                    w.kind,
                    WarningKind::Sampled {
                        owed: Owed::ScxRetry
                    }
                )
            });
            (vol(&out.done.body), retried, out.done.report.work)
        })
    };
    let bare = 200.0 * LONG + 288.0;
    let (one, retried, work) = run(&[12.0], false, false, Proofs::Sample);
    assert!(retried);
    let (two, retried, both) = run(&[12.0, 40.0], false, false, Proofs::Sample);
    assert!(retried);
    let twice = 2.0 * (one - bare);
    assert!((two - bare - twice).abs() < 1e-8, "{two}, {one}");
    // two starts are about twice one pipe's work, three about three times (3.1 before PF7456):
    // held halfway between
    assert!(2 * both <= 5 * work, "work {both}, one pipe {work}");
    for (turned, proofs) in [
        (false, Proofs::Sample),
        (true, Proofs::Sample),
        (true, Proofs::Prove),
    ] {
        let (all, retried, _) = run(&[12.0, 40.0], true, turned, proofs);
        assert!(retried);
        let post = all - two;
        assert!((post - post_holds(R) + 288.0).abs() < 1e-8, "{post}");
    }
}
