// Written for solidcorex. Apache-2.0.
//! Rows `PF6593`, `PF6587`, `PF6617`, `PF7137`: a blend of the outer top edge of a window through a wall
//! ends the same way at both of its ends, and follows the one wall-foot setting there.
//!
//! The wall is 3 thick (`x` 0 to 3), 60 wide and 60 high, the window `z` 15 to 45. In plan its
//! sides are the lines `|y| = 15 + m x` up to `x = at`, and from there narrow by `k` per unit of
//! `x` (a filled inner corner; whole corners at `at = 3`). The edge is `x = 0, z = 45`. Each
//! side's foot on the ceiling meets the edge's end, so the blend ends on that side:
//!
//! - cut under ([`WallFoot::CutUnder`]) on the side's own plane carried on up, the corner's
//!   material above the ceiling cut with the rest (the pin's, where it builds), but no farther
//!   than the wall itself stands: where the corner draws back from the side's plane the blend runs
//!   on to the corner (row `PF6593`; the pin refuses every size past such a corner);
//! - stopped ([`WallFoot::Stop`]) on the side and the corner both, drawing back or not, so what it
//!   takes is part of what cut under takes.
//!
//! What a blend takes is `int h(x) w(x) dx` over the wall for each side, `w` its half width (the
//! side's line all the way, or the corner's past `at`) and `h` the section's height over the
//! ceiling: `min(d - x, 15)` for a chamfer (15 of wall over the window); for a round `r <= 3`,
//! `r - sqrt(r^2 - (r - x)^2)`; for a larger one picked alone, which keeps the ceiling's far edge,
//! the circle through that edge, `c - sqrt(r^2 - (r - x)^2)`, `c = sqrt(r^2 - (r - 3)^2)`. Several
//! edges picked together roll past a far edge instead (`EdgeOverflow`, as the pin's do): each
//! round is then the first form at every size, 15 high at most.
//!
//! A blend that fits on the ceiling, up to 3 deep, ends on the side's plane where the corner draws
//! back past it (Brett, D132).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerKind, EdgeLaw, EndKind, InsertError, RollWhy, Size,
    WallFoot, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::Stop;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{
    Where, block, classify, common, cut, edge_at, extrude_in, extrude_xy, frame, mm, polygon,
    sound, union, vol, with_cx,
};

const WALL: f64 = 3.0;
const CEILING: f64 = 45.0;
const OVER: f64 = 15.0;

/// What a blend takes across its edge.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Across {
    Chamfer,
    /// A round: past the wall's thickness it keeps the ceiling's far edge, whatever else is
    /// picked (row `PF7336`).
    Round,
}

#[derive(Debug, Clone, Copy)]
struct Window {
    /// The slopes of the sides at `y < 0` and `y > 0`.
    m: [f64; 2],
    at: f64,
    k: f64,
}

impl Window {
    fn half(self, m: f64, x: f64, stopped: bool) -> f64 {
        let side = 15.0 + m * x;
        if x <= self.at || self.at >= WALL {
            return side;
        }
        let corner = 15.0 + m * self.at - self.k * (x - self.at);
        if stopped { corner } else { side.max(corner) }
    }

    /// Whether a blend `d` deep fits on the ceiling beside a side of slope `m` whose corner draws
    /// back: its contact is on the ceiling along the whole edge and up to the side's plane. It then
    /// ends on that plane, a recess behind it or not (Brett, D132).
    fn fits(self, m: f64, d: f64) -> bool {
        let corner = self.half(m, d, true);
        self.at < d && d <= WALL && m + self.k < 0.0 && corner >= 15.0 && corner >= 15.0 + m * d
    }

    /// The opening's outline in plan, run past both of the wall's faces.
    fn plan(self) -> [[f64; 2]; 6] {
        let at = if self.at < WALL { self.at } else { 1.0 };
        let half = |m: f64, x: f64| self.half(m, x, self.at < WALL);
        let [a, b] = self.m;
        let (x0, x1) = (-1.0, 3.5);
        [
            [x0, -half(a, x0)],
            [at, -half(a, at)],
            [x1, -half(a, x1)],
            [x1, half(b, x1)],
            [at, half(b, at)],
            [x0, half(b, x0)],
        ]
    }

    /// The window's opening from `z0` to `z1`.
    fn opening(self, z0: f64, z1: f64) -> Brep {
        let plan = self.plan();
        if self.at < WALL {
            return extrude_xy(polygon(&plan), Vec::new(), z0, z1);
        }
        // whole sides, no vertex on the way
        let [a, _, b, c, _, d] = plan;
        extrude_xy(polygon(&[a, b, c, d]), Vec::new(), z0, z1)
    }

    fn body(self) -> Brep {
        cut(
            &block([0.0, -30.0, 0.0], [WALL, 60.0, CEILING + OVER]),
            &self.opening(15.0, CEILING),
        )
    }

    /// `int_0^min(d, 3) h (w- + w+)`, the two sides' half widths: Simpson on each smooth piece, exact for the chamfer's cubics;
    /// the round in `x = t^2`, smooth at the edge.
    fn taken(self, d: f64, across: Across, stopped: bool) -> f64 {
        let end = d.min(WALL);
        let h = |x: f64| height(d, across, x);
        // where the section is as high as the wall over the window
        let top = if d > OVER { d - OVER } else { 0.0 };
        let mut cuts = [0.0, self.at.min(end), top.clamp(0.0, end), end];
        cuts.sort_by(f64::total_cmp);
        let f = |t: f64| {
            h(t * t)
                * self
                    .m
                    .map(|m| {
                        if self.fits(m, d) {
                            15.0 + m * t * t
                        } else {
                            self.half(m, t * t, stopped)
                        }
                    })
                    .iter()
                    .sum::<f64>()
                * 2.0
                * t
        };
        let n = 2000_u32;
        cuts.windows(2)
            .map(|w| {
                let (a, b) = (w[0].sqrt(), w[1].sqrt());
                let s = (b - a) / f64::from(n);
                (0..n)
                    .map(|i| {
                        let t = a + f64::from(i) * s;
                        (f(t) + 4.0 * f(t + s / 2.0) + f(t + s)) * s / 6.0
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

/// The height over the ceiling, at `x` into the wall, of what a blend of size `d` takes.
fn height(d: f64, across: Across, x: f64) -> f64 {
    let round = |top: f64| top - (d * d - (d - x) * (d - x)).max(0.0).sqrt();
    match across {
        Across::Chamfer => (d - x).min(OVER),
        Across::Round if d > WALL => round((d * d - (d - WALL) * (d - WALL)).sqrt()),
        Across::Round => round(d),
    }
}

/// The material at each end of a built blend, midway between the side's plane and the corner's
/// where they part, half way up the section there: gone under [`WallFoot::CutUnder`] whichever
/// of the two stands farther out; stopped, still there over a corner that stands proud of the
/// plane. Just under the ceiling the wall stands, or the window is open, as before.
fn material_at_the_corner(
    what: &str,
    done: &Brep,
    w: Window,
    (d, across, stop): (f64, Across, bool),
    wrong: &mut Vec<String>,
) {
    let x = 0.5 * (w.at + d.min(WALL));
    if x <= w.at || height(d, across, x) < 1e-3 {
        return;
    }
    let z = CEILING + 0.5 * height(d, across, x);
    for (m, out) in [(w.m[0], -1.0), (w.m[1], 1.0)] {
        let (side, corner) = (15.0 + m * x, w.half(m, x, true));
        if (side - corner).abs() < 1e-3 {
            continue;
        }
        let y = out * 0.5 * (side + corner);
        let proud = corner < side;
        let gone = classify(done, [x, y, z]) == Where::Outside;
        if gone == ((proud && stop) || w.fits(m, d)) {
            wrong.push(format!("{what}: gone {gone} at {x}, {y}, {z}"));
        }
        let open = classify(done, [x, y, CEILING - 0.01]) == Where::Outside;
        if open == proud {
            wrong.push(format!("{what}: open {open} under the ceiling at {x}, {y}"));
        }
        let past = out * (side.max(corner) + 0.01);
        if classify(done, [x, past, z]) == Where::Outside {
            wrong.push(format!("{what}: gone past {past}"));
        }
    }
}

/// What is wrong with a built blend of window `w`: not sound, not taking `want`, or not ending as
/// [`material_at_the_corner`] says.
fn judge(
    what: &str,
    [before, done]: [&Brep; 2],
    want: f64,
    w: Window,
    blend: (f64, Across, bool),
    wrong: &mut Vec<String>,
) {
    let report = with_cx(|cx| scx_check::check(done, cx, scx_check::Scope::Full).unwrap());
    if !report.is_clean() || report.class != scx_check::Class::Solid {
        wrong.push(format!("{what}: {report:?}"));
        return;
    }
    let took = vol(before) - vol(done);
    if (took - want).abs() >= 1e-5 {
        wrong.push(format!("{what}: {took} against {want}"));
    }
    material_at_the_corner(what, done, w, blend, wrong);
}

/// The window's outer top edge blended by `d`.
fn blended(
    b: &Brep,
    d: f64,
    is_round: bool,
    foot: WallFoot,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    blended_edges(b, &[[0.0, 0.0, CEILING]], d, is_round, foot, proofs)
}

/// The edges through `picks` blended by `d`, in that order.
fn blended_edges(
    b: &Brep,
    picks: &[[f64; 3]],
    d: f64,
    is_round: bool,
    foot: WallFoot,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let done = edges_told(b, picks, d, is_round, foot, proofs);
    done.map(|(body, _)| body)
}

/// The window's outer top edge blended by `d`, and what the blend says of it.
fn blended_told(
    b: &Brep,
    d: f64,
    is_round: bool,
    foot: WallFoot,
    proofs: Proofs,
) -> Result<(Brep, Vec<Warning>), InsertError> {
    edges_told(b, &[[0.0, 0.0, CEILING]], d, is_round, foot, proofs)
}

/// [`blended_edges`], with the warnings.
fn edges_told(
    b: &Brep,
    picks: &[[f64; 3]],
    d: f64,
    is_round: bool,
    foot: WallFoot,
    proofs: Proofs,
) -> Result<(Brep, Vec<Warning>), InsertError> {
    edges_told_by(
        b,
        picks,
        d,
        is_round,
        foot,
        Settings::new().with_proofs(proofs),
    )
}

/// [`edges_told`] under `settings`.
fn edges_told_by(
    b: &Brep,
    picks: &[[f64; 3]],
    d: f64,
    is_round: bool,
    foot: WallFoot,
    settings: Settings,
) -> Result<(Brep, Vec<Warning>), InsertError> {
    let (size, section) = if is_round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: picks.iter().map(|&p| edge_at(b, p)).collect(),
        size,
        section,
    };
    let opts = BlendOptions {
        wall_foot: foot,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|x| (x.done.body, x.done.report.warnings))
}

/// Whether the blend must build: the rest is refused (a square or widening window's chamfer
/// wider than its wall names the size that fits, `chamfer_past_slivers.rs`; cut under past a
/// filled corner that stands proud, within the wall's thickness, row `PF4948`), and where it builds it is held all the
/// same.
fn must_build(w: Window, d: f64, is_round: bool, foot: WallFoot) -> bool {
    if w.m.iter().all(|&m| w.fits(m, d)) {
        return true;
    }
    let narrows = w.m.iter().any(|&m| m < 0.0);
    let draws_back = w.at < WALL && w.m.iter().any(|&m| m + w.k < 0.0);
    if is_round {
        return (narrows && d <= 5.0) || (draws_back && d > WALL);
    }
    if foot == WallFoot::Stop {
        narrows || (w.at < WALL && d > WALL)
    } else {
        (narrows && d > WALL) || (draws_back && d > w.at)
    }
}

/// Every blend of the window at sizes either side of each change (the filled corner's depth,
/// the wall's thickness, its height over the window): both settings, both proofs, what it takes
/// against the closed form, and the body sound.
fn both_ends_follow_the_setting(w: Window) -> Vec<String> {
    let b = w.body();
    let mut wrong = Vec::new();
    for d in [w.at - 0.05, w.at + 0.2, 3.2, 5.0, 14.0, 15.5, 16.0] {
        for (is_round, foot) in [
            (false, WallFoot::Stop),
            (false, WallFoot::CutUnder),
            (true, WallFoot::Stop),
            (true, WallFoot::CutUnder),
        ] {
            let across = if is_round {
                Across::Round
            } else {
                Across::Chamfer
            };
            let want = w.taken(d, across, foot == WallFoot::Stop);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{w:?} {d} round {is_round} {foot:?} {proofs:?}");
                match blended(&b, d, is_round, foot, proofs) {
                    Ok(done) => {
                        let blend = (d, across, foot == WallFoot::Stop);
                        judge(&what, [&b, &done], want, w, blend, &mut wrong);
                    }
                    Err(e) if must_build(w, d, is_round, foot) => {
                        wrong.push(format!("{what}: {e:?}"));
                    }
                    Err(_) => {}
                }
            }
        }
    }
    wrong
}

/// Rows `PF6593` and `PF6587`: sides that narrow inwards, by more and by less than the corner
/// does. Before, one end was cut on the side's plane and the other stopped on the corner
/// (198.0408 at slope -1.5, size 4, where stopped is 198.0816 and cut under 198), and cut under
/// one end ran on to the end of the wall (469.8 at slope -0.2, size 5, for 309.6).
#[test]
fn a_narrowing_window_s_blend_ends_alike_at_both_ends() {
    let mut wrong = Vec::new();
    for m in [-1.5, -0.5, -0.2] {
        for (at, k) in [(1.0, 0.3), (2.6, 1.05), (WALL, 0.0)] {
            wrong.extend(both_ends_follow_the_setting(Window { m: [m; 2], at, k }));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rows `PF9250` and `PF9251`: a round higher than the wall over a window narrowing inwards, asked to stay on
/// the wall, stays there or is refused, on planes and on nets. It took 831.34 on either
/// for 263.34.
#[test]
fn a_round_past_the_wall_s_top_never_rolls_over_a_narrowing_window() {
    let mut wrong = Vec::new();
    for m in [[-0.2, 0.2], [-0.2, -0.2], [-1.5, -1.5]] {
        let w = Window {
            m,
            at: WALL,
            k: 0.0,
        };
        let planes = w.body();
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            for d in [15.1, 15.5, 16.0, 17.0] {
                if let Ok(done) = blended(body, d, true, WallFoot::Stop, Proofs::Sample) {
                    let (took, want) = (vol(body) - vol(&done), w.taken(d, Across::Round, true));
                    if (took - want).abs() > 1e-3 {
                        wrong.push(format!("{m:?}, {on}, {d}: {took} for {want}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF9311`: a round over a window narrowing inwards, asked to stay on the wall, at and either side of
/// the wall's height over the window. The ceiling's far edge is shorter than the picked one, between
/// the same two sides, and was not read as the edge the round rests on: at 15 it rolled past the
/// wall's top without a word (784.3470 for 255.1470), from 15.001 on it was refused.
#[test]
fn a_round_as_high_as_the_wall_over_a_narrowing_window_is_kept() {
    let mut wrong = Vec::new();
    for m in [[-0.2, -0.2], [-0.2, 0.2], [0.0, -0.5], [-1.5, -1.5]] {
        let w = Window {
            m,
            at: WALL,
            k: 0.0,
        };
        let planes = w.body();
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            for d in [
                3.5, 14.0, 14.999_999, 15.0, 15.000_001, 15.000_1, 15.001, 15.5,
            ] {
                let what = format!("{m:?}, {on}, {d}");
                match blended(body, d, true, WallFoot::Stop, Proofs::Sample) {
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                    Ok(done) => {
                        sound(&what, &done);
                        let got = vol(body) - vol(&done);
                        let want = w.taken(d, Across::Round, true);
                        if (got - want).abs() > 1e-3 {
                            wrong.push(format!("{what}: {got} for {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6617`: square and widening sides, the chamfer deeper than the wall stopped on the
/// filled corners, at 16 past the wall's top too (cut under them before: 1290 at slope 0 for
/// 1287.7936).
#[test]
fn a_square_or_widening_window_s_chamfer_stops_on_its_filled_corners() {
    let mut wrong = Vec::new();
    for m in [0.0, 0.2, 0.5] {
        for k in [1.05, 3.0] {
            wrong.extend(both_ends_follow_the_setting(Window {
                m: [m; 2],
                at: 2.6,
                k,
            }));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593`: a corner that draws back from the side's plane, whichever way the side runs,
/// at every size and in either setting: the blend runs on to the corner, for past the plane there
/// no wall stands under the ceiling; one that fits on the ceiling (1.2 where the side does not
/// narrow) ends on the plane. Before, a chamfer past the wall's top (16) was cut off on the plane
/// (1101.5 at slope -1.5 for 1167.1) and one that was not (5, 14) ran on to the corner.
#[test]
fn a_blend_runs_on_to_a_corner_that_draws_back() {
    let mut wrong = Vec::new();
    for (m, k) in [(-0.5, 0.2), (0.0, -0.3), (0.2, -0.5)] {
        wrong.extend(both_ends_follow_the_setting(Window {
            m: [m; 2],
            at: 1.0,
            k,
        }));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same corners on nets: a side that is a flat net ends a blend that fits as its plane does, or the blend is
/// refused. Row `PF9585` read only a plane as flat, and ran on to the corner (117.1085 for 116.1365).
#[test]
fn a_blend_that_fits_on_nets_is_never_run_on_to_a_corner_that_draws_back() {
    let mut wrong = Vec::new();
    for (m, k) in [(0.0, -0.3), (-0.2, -0.3)] {
        let w = Window {
            m: [m; 2],
            at: 1.0,
            k,
        };
        let nets = scx_bodyq::nurbs_twin(&w.body(), &[]).unwrap().body;
        for (is_round, across) in [(false, Across::Chamfer), (true, Across::Round)] {
            if let Ok(done) = blended(&nets, 2.8, is_round, WallFoot::Stop, Proofs::Sample) {
                let (took, want) = (vol(&nets) - vol(&done), w.taken(2.8, across, true));
                if (took - want).abs() > 1e-4 {
                    wrong.push(format!("{m} {k} round {is_round}: {took} for {want}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Sides that narrow, on nets: the blend's edges on them are lines, so the volume is read beside a strip of ceiling
/// 0.001 wide too, and the check decides every pair of faces. Edges marched there (row `PF9585`, before its review)
/// gave neither.
#[test]
fn a_blend_on_nets_whose_sides_narrow_is_written_so_that_its_volume_is_read() {
    let mut wrong = Vec::new();
    for (at, m, k, d, is_round) in [
        (2.6, -0.5, 1.05, 2.999, false),
        (2.6, -0.5, -0.3, 2.999, false),
        (2.6, -0.5, -0.3, 2.999, true),
        (2.6, -0.2, -0.3, 2.999, false),
        (2.6, -0.2, -0.3, 2.999, true),
        (1.0, -0.5, -0.3, 2.0, true),
    ] {
        let w = Window { m: [m; 2], at, k };
        let nets = scx_bodyq::nurbs_twin(&w.body(), &[]).unwrap().body;
        let done = blended(&nets, d, is_round, WallFoot::Stop, Proofs::Sample).unwrap();
        let across = if is_round {
            Across::Round
        } else {
            Across::Chamfer
        };
        let blend = (d, across, true);
        let what = format!("{w:?} {d} round {is_round}");
        judge(
            &what,
            [&nets, &done],
            w.taken(d, across, true),
            w,
            blend,
            &mut wrong,
        );
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593` (t2): sides narrowing at 1 and corners drawing back, through the slope at which the
/// foot leaves the wall square to the way it came in. The side comes to the wall's far face on
/// either side of it, so it bounds the blend: at 1.25 chamfer 5 takes 312, where the plane's end
/// gave 4.32 back. The volume runs on through the slope.
#[test]
fn a_side_that_turns_square_on_its_way_through_still_ends_the_blend() {
    let mut wrong = Vec::new();
    for k in [-0.5, -0.999, -1.0, -1.001, -1.25, -2.0] {
        let w = Window {
            m: [-1.0; 2],
            at: 1.0,
            k,
        };
        for stopped in [true, false] {
            // int_0^1 (5 - x)(15 - x) dx and int_0^2 (4 - u)(14 - k u) du, either side
            let want = 2.0 * (196.0 / 3.0 + 84.0 - k * 16.0 / 3.0);
            assert!((w.taken(5.0, Across::Chamfer, stopped) - want).abs() < 1e-8);
        }
        wrong.extend(both_ends_follow_the_setting(w));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall with an opening of outline `plan` in plan chamfered or rounded at the outer top edge
/// by `d` in both settings and proofs, against `want(stopped)`. With `spline`, a foot that is no
/// line or arc: cut under it is refused, naming the foot, for the regions given back there are cut
/// in the plane from lines and arcs alone (`RegionBooleanError::GeneralCurve`); a body is held to
/// `want` all the same.
fn takes(
    (what, spline): (&str, bool),
    plan: &[scx_planar::Segment],
    (d, is_round): (f64, bool),
    want: impl Fn(bool) -> f64,
) -> Vec<String> {
    let b = cut(
        &block([0.0, -30.0, 0.0], [WALL, 60.0, CEILING + OVER]),
        &extrude_xy(plan.to_vec(), Vec::new(), 15.0, CEILING),
    );
    takes_of((what, spline), &b, (d, is_round), want, &[])
}

/// [`takes`] of the body `b`, whose blended body holds each of the points `at` or, `false`, does not.
fn takes_of(
    (what, spline): (&str, bool),
    b: &Brep,
    (d, is_round): (f64, bool),
    want: impl Fn(bool) -> f64,
    at: &[([f64; 3], bool)],
) -> Vec<String> {
    let mut wrong = Vec::new();
    for foot in [WallFoot::Stop, WallFoot::CutUnder] {
        let want = want(foot == WallFoot::Stop);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{what} {d} round {is_round} {foot:?} {proofs:?}");
            match blended(b, d, is_round, foot, proofs) {
                Ok(done) => {
                    sound(&what, &done);
                    let took = vol(b) - vol(&done);
                    if (took - want).abs() >= 1e-5 {
                        wrong.push(format!("{what}: {took} against {want}"));
                    }
                    for &(p, held) in at {
                        let found = classify(&done, p);
                        if found != if held { Where::Inside } else { Where::Outside } {
                            wrong.push(format!("{what}: {found:?} at {p:?}"));
                        }
                    }
                }
                Err(InsertError::IntoMaterial { .. }) if spline && foot == WallFoot::CutUnder => {}
                Err(e) => wrong.push(format!("{what}: {e:?}")),
            }
        }
    }
    wrong
}

/// Row `PF6593` (t2): an opening 5 wider either side past 1 of the wall, its corner turning square.
/// The wall stands at 20 there, and the blend ends on it: chamfer 5 takes
/// `2 (15 (5 - 1/2) + 20 (10 - 4)) = 375`.
#[test]
fn a_rebated_window_s_blend_ends_on_the_rebate() {
    let plan = polygon(&[
        [-1.0, -15.0],
        [1.0, -15.0],
        [1.0, -20.0],
        [4.0, -20.0],
        [4.0, 20.0],
        [1.0, 20.0],
        [1.0, 15.0],
        [-1.0, 15.0],
    ]);
    let mut wrong = takes(("rebate", false), &plan, (5.0, false), |_| 375.0);
    // the round's own height over the ceiling, 30 and 40 long
    let n = 400_000_u32;
    let step = 3.0_f64.sqrt() / f64::from(n);
    let round: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * step;
            let x = t * t;
            let long = if x < 1.0 { 30.0 } else { 40.0 };
            height(3.2, Across::Round, x) * long * 2.0 * t * step
        })
        .sum();
    wrong.extend(takes(("rebate", false), &plan, (3.2, true), |_| round));
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall of outline `x <= back` in plan (its back from `y = 18` to -18 the segments `back`), the
/// window through it 15 to either side to 1 deep and from there to 18 at 3 deep, on in one line.
fn backed_wall(back: &[scx_planar::Segment]) -> Brep {
    use scx_planar::Segment;
    let p = scx_num::vector2d::Point2::new;
    let mut ring = polygon(&[
        [3.0, 18.0],
        [3.0, 60.0],
        [0.0, 60.0],
        [0.0, -30.0],
        [3.0, -30.0],
    ]);
    ring.pop();
    ring.push(Segment::line(p(3.0, -30.0), p(3.0, -18.0)));
    ring.extend(back.iter().rev().map(Segment::reversed));
    cut(
        &extrude_xy(ring, Vec::new(), 0.0, CEILING + OVER),
        &extrude_xy(
            polygon(&[
                [-1.0, -15.0],
                [1.0, -15.0],
                [4.0, -19.5],
                [4.0, 19.5],
                [1.0, 15.0],
                [-1.0, 15.0],
            ]),
            Vec::new(),
            15.0,
            CEILING,
        ),
    )
}

/// Row `PF6593` (t2): the wall's back behind the window is bent or bevelled, and kept whole or in
/// pieces. The walls of the window stand to 3 deep and end the blend there; the back changes only
/// how far it goes behind them. Chamfer 5 takes `2 int_0^3 (5 - x) w dx`, `w` 15 and from 1 deep
/// `15 + 1.5 (x - 1)`, and the same over what stands behind 3. Given back past the end wall's plane
/// instead, a wedge of 8 a side would stand, about (2, 15.75).
#[test]
fn a_window_s_blend_ends_on_its_walls_however_its_back_is_divided() {
    use scx_planar::Segment;
    let p = scx_num::vector2d::Point2::new;
    let gone = [15.75, -15.75].map(|y| ([2.0, y, CEILING + 1.5], false));
    let stands = [17.0, -17.0].map(|y| ([2.0, y, CEILING + 1.5], true));
    let at = [gone, stands].concat();
    // 2 (int_0^1 15 (5 - x) dx + int_1^3 (5 - x) (15 + 1.5 (x - 1)) dx)
    let front = 2.0 * (67.5 + 90.0 + 8.0);
    let mut wrong = Vec::new();
    // behind 3 deep, over `u = x - 3`: half width 18 - (18 - w) u / 0.25
    for w in [17.749, 17.75, 17.751] {
        let ring = [[3.0, 18.0], [3.25, w], [3.25, -w], [3.0, -18.0]];
        let back: Vec<Segment> = ring
            .windows(2)
            .map(|e| Segment::line(p(e[0][0], e[0][1]), p(e[1][0], e[1][1])))
            .collect();
        let (u, k) = (0.25_f64, (18.0 - w) / 0.25);
        let behind = 36.0 * u - (18.0 + 2.0 * k) * u * u / 2.0 + k * u * u * u / 3.0;
        let want = front + 2.0 * behind;
        let b = backed_wall(&back);
        wrong.extend(takes_of(
            (&format!("bevel to {w}"), false),
            &b,
            (5.0, false),
            |_| want,
            &at,
        ));
    }
    // the quadratic (3, 18), (3.25, 18), (3.25, 0) and its mirror image
    let on = |t: f64| [3.0 + 0.5 * t - 0.25 * t * t, 18.0 - 18.0 * t * t];
    let slope = |t: f64| [0.5 - 0.5 * t, -36.0 * t];
    let part = |[a, b]: [f64; 2], out: f64| {
        let (q, r, u, v, w) = (on(a), on(b), slope(a), slope(b), (b - a) / 3.0);
        Segment::Cubic {
            start: p(q[0], out * q[1]),
            c1: p(q[0] + u[0] * w, out * (q[1] + u[1] * w)),
            c2: p(r[0] - v[0] * w, out * (r[1] - v[1] * w)),
            end: p(r[0], out * r[1]),
        }
    };
    let n = 2000_u32;
    let step = 1.0 / f64::from(n);
    let f = |t: f64| (5.0 - on(t)[0]) * on(t)[1] * slope(t)[0];
    let behind: f64 = (0..n)
        .map(|i| {
            let t = f64::from(i) * step;
            (f(t) + 4.0 * f(t + 0.5 * step) + f(t + step)) * step / 6.0
        })
        .sum();
    let want = front + 2.0 * behind;
    let cut = 1.0 / 128.0;
    for (what, parts) in [
        ("bent, whole", vec![[0.0, 1.0]]),
        ("bent, split", vec![[0.0, cut], [cut, 1.0]]),
    ] {
        let mut back: Vec<Segment> = parts.iter().map(|&q| part(q, 1.0)).collect();
        back.extend(parts.iter().rev().map(|&q| part(q, -1.0).reversed()));
        let b = backed_wall(&back);
        wrong.extend(takes_of((what, false), &b, (5.0, false), |_| want, &at));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A wall 3 thick with an opening 15 to 45 high, 30 wide from `y` = -15 to 15 at the front. From 1
/// deep on it is `wide` wider at each end that has a recess, up to a wall there or, `far` false,
/// to the part's end (a step). An end with no wall is open: the part ends there with the edge.
#[derive(Debug, Clone, Copy)]
struct Recess {
    /// At `y < 0` and `y > 0`.
    ends: [End; 2],
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    Open,
    Wall,
    Back { wide: f64, far: bool },
}

impl End {
    /// How far past the edge's end the part goes, and the opening from 1 deep on.
    const fn past(self) -> [f64; 2] {
        match self {
            Self::Open => [0.0, 5.0],
            Self::Wall => [10.0, 0.0],
            Self::Back { wide, far: true } => [wide + 10.0, wide],
            Self::Back { wide, far: false } => [wide, wide + 5.0],
        }
    }

    /// How far past the edge's end a blend deeper than 1 runs.
    const fn runs(self) -> f64 {
        match self {
            Self::Back { wide, far: true } => wide,
            _ => 0.0,
        }
    }
}

impl Recess {
    fn body(self) -> Brep {
        let [[a, u], [b, v]] = self.ends.map(End::past);
        let front = |e: End| if e == End::Open { 20.0 } else { 15.0 };
        let [f, g] = self.ends.map(front);
        let plan = [
            [-1.0, -f],
            [1.0, -f],
            [1.0, -15.0 - u],
            [4.0, -15.0 - u],
            [4.0, 15.0 + v],
            [1.0, 15.0 + v],
            [1.0, g],
            [-1.0, g],
        ];
        // no corner where a side runs straight through
        let n = plan.len();
        let kept: Vec<[f64; 2]> = (0..n)
            .filter(|&i| plan[i] != plan[(i + 1) % n])
            .map(|i| plan[i])
            .collect();
        let m = kept.len();
        let bends = |i: usize| {
            let ([p, q, r], d) = ([kept[(i + m - 1) % m], kept[i], kept[(i + 1) % m]], 1);
            (q[0] - p[0]) * (r[d] - q[d]) != (q[d] - p[d]) * (r[0] - q[0])
        };
        let ring: Vec<[f64; 2]> = (0..m).filter(|&i| bends(i)).map(|i| kept[i]).collect();
        cut(
            &block([0.0, -15.0 - a, 0.0], [WALL, 30.0 + a + b, CEILING + OVER]),
            &extrude_xy(polygon(&ring), Vec::new(), 15.0, CEILING),
        )
    }

    /// `int_0^3 h dx` times the length it is along: 30, and past 1 deep `past` more.
    fn taken(d: f64, across: Across, past: f64) -> f64 {
        let n = 2000_u32;
        // `x = t^2`, smooth at the edge
        let f = |t: f64| height(d, across, t * t) * 2.0 * t;
        let int = |a: f64, b: f64| {
            let s = (b - a) / f64::from(n);
            (0..n)
                .map(|i| {
                    let t = a + f64::from(i) * s;
                    (f(t) + 4.0 * f(t + s / 2.0) + f(t + s)) * s / 6.0
                })
                .sum::<f64>()
        };
        let end = d.min(WALL).sqrt();
        30.0 * int(0.0, 1.0) + (30.0 + past) * int(1.0, end)
    }
}

/// How far the blend of the edge says it runs past each of its ends, at `y < 0` and `y > 0`.
fn told(b: &Brep, warnings: &[Warning]) -> [Vec<f64>; 2] {
    let edge = edge_at(b, [0.0, 0.0, CEILING]);
    let mut out = [Vec::new(), Vec::new()];
    for w in warnings {
        if let WarningKind::BlendRanPastEnd { end, by } = w.kind {
            assert_eq!(w.entity, Entity::Edge(edge));
            let y = b.vertex(end).unwrap().point().y;
            assert!((y.abs() - 15.0).abs() < 1e-9, "the end at {y}");
            let by = by.expect("how far it runs is known");
            out[usize::from(y > 0.0)].push(by.mm());
        }
    }
    out
}

/// Rows `PF6593`, `PF6353` (Brett, D132): the wall the edge ends on is a skin 1 thick, and the
/// opening is wider behind it (a recess, 5 or 40 wide beside an edge of 30). The blend follows it
/// to its far wall whatever the edge's other end does, and says at which end and how far past it
/// runs; over a step, with no far wall, it ends with the edge and says nothing. Chamfer 5 takes
/// `4.5 * 30 + 6 (30 + wide)`. A blend that fits on the ceiling, 2.5 and 2.9 here, ends with the
/// edge at every width and in either setting, and says nothing (row `PF7818`; the pin's too):
/// chamfers take 93.75 and 126.15, rounds 40.23784 and 54.14404. No edge nobody picked is parted
/// (row `PF6853`), so the recess is said once.
#[test]
fn a_blend_follows_a_recess_at_either_end_and_says_how_far_past_the_edge_it_runs() {
    let mut cases = vec![[End::Wall; 2]];
    for wide in [5.0, 40.0] {
        let back = End::Back { wide, far: true };
        let step = End::Back { wide, far: false };
        for other in [End::Open, End::Wall, back, step] {
            cases.push([other, back]);
            cases.push([back, other]);
        }
        cases.extend([[End::Open, step], [step, End::Open], [End::Wall, step]]);
    }
    let mut wrong = Vec::new();
    for ends in cases {
        let r = Recess { ends };
        let b = r.body();
        for (d, is_round) in [
            (5.0, false),
            (3.0, false),
            (2.9, false),
            (2.5, false),
            (5.0, true),
            (3.0, true),
            (2.9, true),
            (2.5, true),
        ] {
            let past = ends.map(|e| if d > WALL { e.runs() } else { 0.0 });
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{ends:?} {d} round {is_round} {foot:?} {proofs:?}");
                    let across = if is_round {
                        Across::Round
                    } else {
                        Across::Chamfer
                    };
                    let done = match blended_told(&b, d, is_round, foot, proofs) {
                        Ok(done) => done,
                        // with no recess a chamfer wider than its wall names the size that fits
                        Err(InsertError::TooLarge { fits, .. })
                            if !is_round && d > WALL && past == [0.0; 2] =>
                        {
                            if !(2.99 - 1e-9..=WALL + 1e-9).contains(&fits) {
                                wrong.push(format!("{what}: names {fits}"));
                            }
                            continue;
                        }
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            continue;
                        }
                    };
                    let (body, warnings) = done;
                    sound(&what, &body);
                    let (took, want) = (
                        vol(&b) - vol(&body),
                        Recess::taken(d, across, past.iter().sum()),
                    );
                    if (took - want).abs() >= 1e-5 {
                        wrong.push(format!("{what}: {took} against {want}"));
                    }
                    let cuts = |w: &Warning| matches!(w.kind, WarningKind::BlendCutEdge { .. });
                    if warnings.iter().any(cuts) {
                        wrong.push(format!("{what}: an edge cut, {warnings:?}"));
                    }
                    let said = told(&b, &warnings);
                    let right = said.iter().zip(past).all(|(said, past)| match said[..] {
                        [] => past == 0.0,
                        [by] => past > 0.0 && (by - past).abs() < 1e-9,
                        _ => false,
                    });
                    if !right {
                        wrong.push(format!("{what}: said {said:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rows `PF6593`, `PF7818`: what a blend that fits takes beside a recess, held against figures
/// worked out apart from [`Recess::taken`]: `30 d^2 / 2` for a chamfer, `30 r^2 (1 - pi / 4)` for a
/// round.
#[test]
fn a_blend_that_fits_beside_a_recess_takes_the_plain_section_along_its_edge() {
    let round = |r: f64| 30.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    for (d, is_round, want) in [
        (2.5, false, 93.75),
        (2.9, false, 126.15),
        (2.5, true, round(2.5)),
        (2.9, true, round(2.9)),
    ] {
        let taken = Recess::taken(
            d,
            if is_round {
                Across::Round
            } else {
                Across::Chamfer
            },
            0.0,
        );
        assert!((taken - want).abs() < 1e-5, "{d} {is_round}: {taken}");
        let back = End::Back {
            wide: 5.0,
            far: true,
        };
        for ends in [[End::Wall, back], [End::Open, back], [back; 2]] {
            let b = Recess { ends }.body();
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{ends:?} {d} round {is_round} {foot:?} {proofs:?}");
                    let done = blended(&b, d, is_round, foot, proofs)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let took = vol(&b) - vol(&done);
                    assert!((took - want).abs() < 1e-5, "{what}: {took}");
                }
            }
        }
    }
}

/// Row `PF7818`: whether a blend fits goes by how far it reaches on the ceiling, 3 deep, and no
/// farther than that it is said nothing of. At 3 exactly it fits still; past it (3.001, a round
/// of 3.1) it follows the recess, 5 wide, and says so. A chamfer of two distances goes by the one
/// on the ceiling: 2.5 there and 5 down the front fits (`30 * 2.5 * 5 / 2`), 5 there and 2.5 down follows
/// (`30 * 5.25 + 5 * 3`).
#[test]
fn whether_a_blend_fits_beside_a_recess_goes_by_its_reach_on_the_ceiling() {
    let back = End::Back {
        wide: 5.0,
        far: true,
    };
    let mut wrong = Vec::new();
    for ends in [[End::Wall, back], [back, End::Open]] {
        let b = Recess { ends }.body();
        let edge = edge_at(&b, [0.0, 0.0, CEILING]);
        let ceiling = b
            .edge(edge)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| {
                let up = scx_bodyq::outward_plane(&b, f).unwrap().outward;
                up.z.abs() > 0.5
            })
            .unwrap();
        let two = |on: f64, down: f64| {
            Size::Chamfer(Chamfer::Distances {
                first: mm(on),
                second: mm(down),
                along: ceiling,
            })
        };
        let equal = |d: f64| Size::Chamfer(Chamfer::Equal(mm(d)));
        let round = |d: f64| Size::Radius(mm(d));
        let taken =
            |d: f64, across: Across| Recess::taken(d, across, if d > WALL { 5.0 } else { 0.0 });
        for (what, size, want, follows) in [
            ("chamfer 3", equal(3.0), 135.0, false),
            (
                "chamfer 3.001",
                equal(3.001),
                taken(3.001, Across::Chamfer),
                true,
            ),
            ("round 3", round(3.0), taken(3.0, Across::Round), false),
            ("round 3.1", round(3.1), taken(3.1, Across::Round), true),
            ("2.5 on the ceiling, 5 down", two(2.5, 5.0), 187.5, false),
            ("5 on the ceiling, 2.5 down", two(5.0, 2.5), 172.5, true),
        ] {
            let section = if matches!(size, Size::Radius(_)) {
                Section::Circle
            } else {
                Section::Chord
            };
            let ask = BlendAsk {
                edges: vec![edge],
                size,
                section,
            };
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                let what = format!("{ends:?} {what} {foot:?}");
                let opts = BlendOptions {
                    wall_foot: foot,
                    ..BlendOptions::default()
                };
                let asks = core::slice::from_ref(&ask);
                match with_cx(|cx| blend_with(&b, asks, &opts, cx)) {
                    Ok(x) => {
                        sound(&what, &x.done.body);
                        let took = vol(&b) - vol(&x.done.body);
                        if (took - want).abs() >= 1e-5 {
                            wrong.push(format!("{what}: {took} against {want}"));
                        }
                        let said = told(&b, &x.done.report.warnings).concat();
                        let right = match said[..] {
                            [] => !follows,
                            [by] => follows && (by - 5.0).abs() < 1e-9,
                            _ => false,
                        };
                        if !right {
                            wrong.push(format!("{what}: said {said:?}"));
                        }
                    }
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593` (D132): every face its NURBS image, the ceiling among them. Read as the plane it is
/// proved to be, the blend beside a recess is the one on the body as made, its warning too; with
/// geometry promotion off no face is read as a plane, and a blend is that one or refused by name,
/// never another shape. A round that keeps a net's far edge ends the same way (row `PF8174`), beside
/// a plain window too.
#[test]
fn a_net_ceiling_beside_a_recess_is_read_as_its_plane_or_refused_by_name() {
    let back = End::Back {
        wide: 5.0,
        far: true,
    };
    let mut wrong = Vec::new();
    for ends in [[End::Wall, back], [back, End::Open], [End::Wall, End::Wall]] {
        let r = Recess { ends };
        let plain = ends == [End::Wall; 2];
        let b = scx_bodyq::nurbs_twin(&r.body(), &[]).unwrap().body;
        for (d, is_round) in [(2.5, false), (5.0, false), (2.5, true), (5.0, true)] {
            // a plain window's chamfer wider than its wall names the size that fits
            if plain && d > WALL && !is_round {
                continue;
            }
            let past = ends.map(|e| if d > WALL { e.runs() } else { 0.0 });
            let across = if is_round {
                Across::Round
            } else {
                Across::Chamfer
            };
            let want = Recess::taken(d, across, past.iter().sum());
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    for promoted in [true, false] {
                        let what = format!(
                            "{ends:?} {d} round {is_round} {foot:?} {proofs:?} promoted {promoted}"
                        );
                        let settings = Settings::new()
                            .with_proofs(proofs)
                            .with_geometry_promotion_disabled(!promoted);
                        let at = [[0.0, 0.0, CEILING]];
                        match edges_told_by(&b, &at, d, is_round, foot, settings) {
                            Ok((body, warnings)) => {
                                sound(&what, &body);
                                let took = vol(&b) - vol(&body);
                                if (took - want).abs() >= 1e-5 {
                                    wrong.push(format!("{what}: {took} against {want}"));
                                }
                                let said = told(&b, &warnings);
                                let count = |x: f64| usize::from(x > 0.0);
                                if said.each_ref().map(Vec::len) != past.map(count) {
                                    wrong.push(format!("{what}: said {said:?}"));
                                }
                            }
                            Err(
                                InsertError::TooLarge { .. }
                                | InsertError::IntoMaterial { .. }
                                | InsertError::Unrolled {
                                    why: RollWhy::WallFoot { .. } | RollWhy::TracedWall { .. },
                                    ..
                                },
                            ) if !(promoted || plain && is_round) => {}
                            // the crease trim's ends are read on planes as stored: named by the
                            // edge's end, as before
                            Err(InsertError::Corner {
                                kind: CornerKind::End(EndKind::RunsOut),
                                ..
                            }) if d < WALL => {}
                            Err(e) => wrong.push(format!("{what}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593` (t2): the ceiling goes on behind the wall, 1 farther and wider than the window
/// there (25 to either side, the walls ending at 18). Neither the walls nor the side's plane end
/// the blend behind them, so it is refused, naming the edge and the ceiling, a round as a chamfer;
/// one that ends beside the window's sides is built.
#[test]
fn a_blend_under_a_ceiling_wider_than_the_window_behind_it_is_refused_by_name() {
    let wall = backed_wall(&[scx_planar::Segment::line(
        scx_num::vector2d::Point2::new(3.0, 18.0),
        scx_num::vector2d::Point2::new(3.0, -18.0),
    )]);
    let b = union(&wall, &block([3.0, -25.0, CEILING], [1.0, 50.0, OVER]));
    let mut wrong = Vec::new();
    for foot in [WallFoot::Stop, WallFoot::CutUnder] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for is_round in [false, true] {
                let what = format!("round {is_round} {foot:?} {proofs:?}");
                match blended(&b, 5.0, is_round, foot, proofs) {
                    Err(InsertError::IntoMaterial { .. } | InsertError::TooLarge { .. }) => {}
                    Ok(done) => wrong.push(format!("{what}: took {}", vol(&b) - vol(&done))),
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    let beside = 30.0 * 0.5 * 0.9 * 0.9;
    wrong.extend(takes_of(
        ("beside", false),
        &b,
        (0.9, false),
        |_| beside,
        &[],
    ));
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rows `PF6593`, `PF6353`: the wall is 1 deep past the window's sides and the part ends behind it
/// at 30, square or leaning in to `out`. No wall stands behind the step, so the blend ends on the
/// sides' plane: chamfer 5 takes `30 (5 * 3 - 9 / 2) = 315` whichever way the part's end leans.
#[test]
fn a_blend_beside_a_step_ends_on_the_side_s_plane() {
    let mut wrong = Vec::new();
    let at = [20.0, -20.0].map(|y| ([2.0, y, CEILING + 1.5], true));
    for out in [30.0, 28.0, 25.0] {
        let b = cut(
            &extrude_xy(
                polygon(&[
                    [0.0, -30.0],
                    [1.0, -30.0],
                    [3.0, -out],
                    [3.0, out],
                    [1.0, 30.0],
                    [0.0, 30.0],
                ]),
                Vec::new(),
                0.0,
                CEILING + OVER,
            ),
            &extrude_xy(
                polygon(&[
                    [-1.0, -15.0],
                    [1.0, -15.0],
                    [1.0, -40.0],
                    [4.0, -40.0],
                    [4.0, 40.0],
                    [1.0, 40.0],
                    [1.0, 15.0],
                    [-1.0, 15.0],
                ]),
                Vec::new(),
                15.0,
                CEILING,
            ),
        );
        wrong.extend(takes_of(
            (&format!("step to {out}"), false),
            &b,
            (5.0, false),
            |_| 315.0,
            &at,
        ));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593` (t2): the corner's foot is `(1 + 2 t, 15 + 0.4 t - t^2)`, past the side's plane by
/// up to 0.04 before 0.4 and short of it after, at its middle and its end too. Whole and split at a
/// quarter, one closed form, or cut under it the refusal that names it; an arc of that shape builds
/// in both settings; and a straight corner kept as a spline ends the blend as the line does.
#[test]
fn a_corner_s_foot_is_read_whole_however_it_is_kept() {
    use scx_planar::Segment;
    let p = scx_num::vector2d::Point2::new;
    // the part of the foot from `a` to `b`, as a cubic, on the side `out`
    let bow = |a: f64, b: f64, out: f64| {
        let at = |t: f64| [1.0 + 2.0 * t, 15.0 + 0.4 * t - t * t];
        let slope = |t: f64| [2.0, 0.4 - 2.0 * t];
        let (q, r, u, v) = (at(a), at(b), slope(a), slope(b));
        let third = (b - a) / 3.0;
        Segment::Cubic {
            start: p(q[0], out * q[1]),
            c1: p(q[0] + u[0] * third, out * (q[1] + u[1] * third)),
            c2: p(r[0] - v[0] * third, out * (r[1] - v[1] * third)),
            end: p(r[0], out * r[1]),
        }
    };
    let window = |feet: &dyn Fn(f64) -> Vec<Segment>| {
        let up = feet(1.0);
        let down = feet(-1.0);
        let (first, last) = (down[0].start(), down[down.len() - 1].end());
        let mut ring = vec![Segment::line(p(-1.0, -15.0), first)];
        ring.extend(down);
        ring.push(Segment::line(last, p(4.0, last.y)));
        ring.push(Segment::line(p(4.0, last.y), p(4.0, -last.y)));
        ring.push(Segment::line(p(4.0, -last.y), p(last.x, -last.y)));
        ring.extend(up.iter().rev().map(Segment::reversed));
        ring.push(Segment::line(p(first.x, -first.y), p(-1.0, 15.0)));
        ring.push(Segment::line(p(-1.0, 15.0), p(-1.0, -15.0)));
        ring
    };
    let over = |half: &dyn Fn(f64) -> f64, d: f64| {
        let n = 300_000_u32;
        let step = WALL / f64::from(n);
        (0..n)
            .map(|i| {
                let x = (f64::from(i) + 0.5) * step;
                2.0 * (d - x) * half(x) * step
            })
            .sum::<f64>()
    };
    let curved = |stopped: bool| {
        over(
            &|x| {
                let t = (0.5 * (x - 1.0)).max(0.0);
                let foot = 15.0 + 0.4 * t - t * t;
                if stopped { foot } else { foot.max(15.0) }
            },
            5.0,
        )
    };
    let mut wrong = takes(
        ("whole", true),
        &window(&|out| vec![bow(0.0, 1.0, out)]),
        (5.0, false),
        curved,
    );
    wrong.extend(takes(
        ("split", true),
        &window(&|out| vec![bow(0.0, 0.25, out), bow(0.25, 1.0, out)]),
        (5.0, false),
        curved,
    ));
    // an arc that leaves the plane at the same slope, 0.2, and ends at the same place: about
    // (1.436, 12.82), up to 0.043 past the plane and under it from 1.872 on
    let radius = scx_num::fmath::hypot(0.436, 2.18);
    let arc = |out: f64| {
        let sense = if out > 0.0 {
            scx_num::frame::Sense::Reversed
        } else {
            scx_num::frame::Sense::Forward
        };
        let (from, to) = (p(1.0, out * 15.0), p(3.0, out * 14.4));
        vec![Segment::arc(p(1.436, out * 12.82), from, to, sense)]
    };
    wrong.extend(takes(
        ("arc", false),
        &window(&arc),
        (5.0, false),
        |stopped: bool| {
            over(
                &|x| {
                    let foot = 12.82 + (radius * radius - (x - 1.436) * (x - 1.436)).sqrt();
                    let foot = if x < 1.0 { 15.0 } else { foot };
                    if stopped { foot } else { foot.max(15.0) }
                },
                5.0,
            )
        },
    ));
    // straight, 15 to 15.6, as a line and as a cubic
    let drawn = Window {
        m: [0.0; 2],
        at: 1.0,
        k: -0.3,
    };
    let [a, b] = [[1.0, 15.0], [3.0, 15.6]];
    let line = |out: f64| vec![Segment::line(p(a[0], out * a[1]), p(b[0], out * b[1]))];
    let spline = |out: f64| {
        let at = |t: f64| p(a[0] + 2.0 * t, out * (a[1] + 0.6 * t));
        vec![Segment::Cubic {
            start: at(0.0),
            c1: at(1.0 / 3.0),
            c2: at(2.0 / 3.0),
            end: at(1.0),
        }]
    };
    for (kept, plan) in [("line", window(&line)), ("spline", window(&spline))] {
        for (is_round, across) in [(false, Across::Chamfer), (true, Across::Round)] {
            wrong.extend(takes((kept, false), &plan, (5.0, is_round), |stopped| {
                drawn.taken(5.0, across, stopped)
            }));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593`: the corner's slope passes the side's, where the plane and the corner change
/// places, by 0.01 either way and not at all: one closed form throughout.
#[test]
fn a_corner_on_the_sides_own_slope_ends_the_blend_as_its_neighbours_do() {
    let mut wrong = Vec::new();
    for k in [1.49, 1.5, 1.51] {
        wrong.extend(both_ends_follow_the_setting(Window {
            m: [-1.5; 2],
            at: 1.0,
            k,
        }));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rows `PF6593`, `PF7137`: the window's outer top and bottom edges picked together, in either
/// order, each ending on its walls as alone. At 5 both build; at a size the two leave no room for
/// the walls' boxes a refusal stands, the same in either order. Before, both cuts ran on to the
/// wall's ends, sound bodies all the same: round 5 took 610.99 on either window, chamfer 5 took
/// 1260.
#[test]
fn both_outer_edges_of_a_window_end_alike_in_either_order() {
    let (top, bottom) = ([0.0, 0.0, CEILING], [0.0, 0.0, 15.0]);
    let mut wrong = Vec::new();
    for (m, at, k, [chamfer, round]) in [
        (-1.5, 1.0, 0.3, [574.6, 215.17928]),
        (-0.2, 2.6, 1.05, [619.2, 227.83253]),
    ] {
        let w = Window { m: [m; 2], at, k };
        // the closed form itself, against the row's figures
        for (across, want) in [(Across::Chamfer, chamfer), (Across::Round, round)] {
            assert!((2.0 * w.taken(5.0, across, false) - want).abs() < 1e-5);
        }
        let b = w.body();
        for d in [5.0, 14.0, 15.5, 16.0] {
            for is_round in [false, true] {
                let across = if is_round {
                    Across::Round
                } else {
                    Across::Chamfer
                };
                let want = 2.0 * w.taken(d, across, false);
                let built = [[top, bottom], [bottom, top]].map(|picks| {
                    let what = format!("{w:?} {d} round {is_round} {picks:?}");
                    let foot = WallFoot::CutUnder;
                    match blended_edges(&b, &picks, d, is_round, foot, Proofs::Sample) {
                        Ok(done) => {
                            let blend = (d, across, false);
                            judge(&what, [&b, &done], want, w, blend, &mut wrong);
                            true
                        }
                        Err(e) => {
                            if d <= 5.0 {
                                wrong.push(format!("{what}: {e:?}"));
                            }
                            false
                        }
                    }
                });
                if built[0] != built[1] {
                    wrong.push(format!("{w:?} {d} round {is_round}: built {built:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A side that narrows and one that does not: the box that takes one end's wall away holds the
/// other's, so both ends' walls are planned together, whichever comes first.
#[test]
fn a_lopsided_window_s_blend_ends_on_each_side() {
    let mut wrong = Vec::new();
    for m in [[-0.2, 0.2], [0.2, -0.2], [0.0, -0.5]] {
        for (at, k) in [(2.6, 1.05), (WALL, 0.0)] {
            wrong.extend(both_ends_follow_the_setting(Window { m, at, k }));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6696`, the same fault as `PF6587`: under [`WallFoot::CutUnder`] the retry into the walls
/// planned both sides' columns and filled only the first, so the edge ran from one side
/// (`y = -15`) to the wall's end (`y = 30`): 335.7, 469.8, 872.1 and 1676.7 at 4, 5, 8 and 14.
/// Whole and filled corners, both ends alike and each way round, sizes either side of the 2.59 and
/// 2.99 the pin names, between the corner's depth and the wall's too (row `PF4948`).
#[test]
fn a_narrowing_window_s_chamfer_cut_under_takes_the_closed_form() {
    let whole = Window {
        m: [-0.2; 2],
        at: WALL,
        k: 0.0,
    };
    // the closed form itself, against the row's figures
    for (d, want) in [(4.0, 221.4), (5.0, 309.6), (8.0, 574.2), (14.0, 1103.4)] {
        assert!(
            (whole.taken(d, Across::Chamfer, false) - want).abs() < 1e-6,
            "{d}"
        );
    }
    let mut wrong = Vec::new();
    for m in [[-0.2, -0.2], [-0.2, -0.5], [-0.5, -0.2]] {
        for (at, k) in [(WALL, 0.0), (2.6, 1.05)] {
            let w = Window { m, at, k };
            let b = w.body();
            for d in [2.55, 2.63, 2.95, 3.04, 4.0, 5.0, 8.0, 14.0] {
                let want = w.taken(d, Across::Chamfer, false);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{w:?} {d} {proofs:?}");
                    match blended(&b, d, false, WallFoot::CutUnder, proofs) {
                        Ok(done) => {
                            sound(&what, &done);
                            let took = vol(&b) - vol(&done);
                            if (took - want).abs() >= 1e-5 {
                                wrong.push(format!("{what}: {took} against {want}"));
                            }
                        }
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF7137`: the edges either side of a bar 8 high between two windows, one above the other,
/// chamfered 5 together: the two cuts meet over the outer 1 of the bar, all of it gone there.
/// What they take together, or a refusal, the same in either order; at 3.5 they do not meet and
/// both build.
#[test]
fn the_two_edges_of_a_bar_between_windows_end_alike_in_either_order() {
    let bar = 8.0;
    let mut wrong = Vec::new();
    for (m, at, k) in [(-1.5, 1.0, 0.3), (-0.2, 2.6, 1.05), (0.0, 1.0, -0.3)] {
        let w = Window { m: [m; 2], at, k };
        let wall = block([0.0, -30.0, 0.0], [WALL, 60.0, 2.0 * CEILING + bar]);
        let b = [[15.0, CEILING], [CEILING + bar, 2.0 * CEILING + bar - 15.0]]
            .iter()
            .fold(wall, |b, &[z0, z1]| cut(&b, &w.opening(z0, z1)));
        let (under, over) = ([0.0, 0.0, CEILING], [0.0, 0.0, CEILING + bar]);
        for d in [3.5, 5.0] {
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                let n = 30_000_u32;
                let step = WALL / f64::from(n);
                let want: f64 = (0..n)
                    .map(|i| {
                        let x = (f64::from(i) + 0.5) * step;
                        let half = w.half(m, x, foot == WallFoot::Stop);
                        2.0 * half * (2.0 * (d - x)).min(bar) * step
                    })
                    .sum();
                let built = [[under, over], [over, under]].map(|picks| {
                    let what = format!("{w:?} {d} {foot:?} {picks:?}");
                    match blended_edges(&b, &picks, d, false, foot, Proofs::Sample) {
                        Ok(done) => {
                            sound(&what, &done);
                            let took = vol(&b) - vol(&done);
                            // the midpoint sum's own error, under 1e-6 here
                            if (took - want).abs() >= 1e-5 {
                                wrong.push(format!("{what}: {took} against {want}"));
                            }
                            true
                        }
                        Err(e) => {
                            if d < 0.5 * bar {
                                wrong.push(format!("{what}: {e:?}"));
                            }
                            false
                        }
                    }
                });
                if built[0] != built[1] {
                    wrong.push(format!("{w:?} {d} {foot:?}: built {built:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593`: the window's sides leaning, 0.2 along the wall for each 1 up, so one overhangs
/// the opening and the other falls away from it. Every level is the square window's moved along
/// the wall, so each blend takes what it takes there.
#[test]
fn a_leaning_window_s_blend_ends_on_the_corners_that_draw_back() {
    let lean = 0.2_f64;
    let mut wrong = Vec::new();
    for (m, k) in [(-1.5, 0.3), (0.0, -0.3), (-1.5, 1.5), (-1.0, -1.25)] {
        let w = Window {
            m: [m; 2],
            at: 1.0,
            k,
        };
        let f = frame([0.0, 0.0, CEILING], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
        // the plan at the ceiling seen square to the way the sides run
        let seen = w.plan().map(|[x, y]| [x, y / (1.0 + lean * lean).sqrt()]);
        let sides = extrude_in(&f, polygon(&seen), Vec::new(), -60.0, 20.0);
        let level = block([-2.0, -40.0, 15.0], [8.0, 80.0, CEILING - 15.0]);
        let b = cut(
            &block([0.0, -30.0, 0.0], [WALL, 60.0, CEILING + OVER]),
            &common(&sides, &level),
        );
        for d in [3.2, 5.0, 14.0] {
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                let want = w.taken(d, Across::Chamfer, foot == WallFoot::Stop);
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{w:?} {d} {foot:?} {proofs:?}");
                    match blended(&b, d, false, foot, proofs) {
                        Ok(done) => {
                            sound(&what, &done);
                            let took = vol(&b) - vol(&done);
                            if (took - want).abs() >= 1e-5 {
                                wrong.push(format!("{what}: {took} against {want}"));
                            }
                        }
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593`: a radius law, 2 to 3 either way along an edge 20 long that ends on a wall at one
/// end alone, the block running on 60 past it. The law keeps to the 20 and the blend ends on the
/// wall, its foot 0.4 back for each 1 in: at each depth `u` in from the front, over `x` from 0 to
/// `20 - 0.4 u`, the section's height `r - sqrt(2 r u - u^2)`, `r` the law there.
#[test]
fn a_law_on_an_edge_a_wall_ends_keeps_to_its_edge() {
    let base = block([0.0; 3], [80.0, 30.0, 10.0]);
    let foot = [[20.0, 0.0], [23.0, 0.0], [24.0, 10.0], [16.0, 10.0]];
    let wall = extrude_xy(polygon(&foot), Vec::new(), 10.0, 14.0);
    let b = union(&base, &wall);
    let e = edge_at(&b, [10.0, 0.0, 10.0]);
    let taken = |r0: f64, r1: f64| {
        let m = (r1 - r0) / 20.0;
        // over `x`, by `r = r0 + m x`, from where the round reaches the depth
        let over_x = |u: f64| {
            let whole = |r: f64| {
                let r = r.max(u);
                let half = (2.0 * r * u - u * u).max(0.0);
                (0.5 * r * r - half * half.sqrt() / (3.0 * u)) / m
            };
            whole(r0 + m * (20.0 - 0.4 * u)) - whole(r0)
        };
        // over the depth, `u = t^2`, by midpoints
        let n = 400_000_u32;
        let step = 3.0_f64.sqrt() / f64::from(n);
        (0..n)
            .map(|i| {
                let t = (f64::from(i) + 0.5) * step;
                over_x(t * t) * 2.0 * t * step
            })
            .sum::<f64>()
    };
    let mut wrong = Vec::new();
    for from in b.edge(e).unwrap().ends() {
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[mm(2.0), mm(3.0)],
            from,
        );
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::law(law.unwrap()),
            section: Section::Circle,
        };
        let at_wall = b.vertex(from).unwrap().point().x > 10.0;
        let want = if at_wall {
            taken(3.0, 2.0)
        } else {
            taken(2.0, 3.0)
        };
        let what = format!("2 at the {}", if at_wall { "wall" } else { "open end" });
        match with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx)) {
            Ok(x) => {
                sound(&what, &x.done.body);
                let took = vol(&b) - vol(&x.done.body);
                if (took - want).abs() >= 1e-5 {
                    wrong.push(format!("{what}: {took} against {want}"));
                }
            }
            Err(e) => wrong.push(format!("{what}: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Rows `PF6353`, `PF7133`, `PF6593` (D132): the column 10 x 10 on a block, a step 9 down beside
/// it. Its upright edge stands on the step's top, where both of the edge's faces end, so a blend
/// wider than the column's sides ends there, a shelf, and says nothing; beside a recess the edge's other
/// face goes on past the end and the blend follows (above). On the body as made; on its nets refused by
/// name, never followed. Over
/// the 10 of the edge the chamfer leaves the corner beyond `x + y = 20 - d`, and the round takes
/// `r^2 (1 - pi / 4)` less the two strips past the sides.
#[test]
fn a_blend_of_an_edge_on_a_step_s_top_keeps_its_shelf() {
    let step = cut(
        &block([0.0; 3], [20.0; 3]),
        &block([-1.0, -1.0, 11.0], [22.0, 10.0, 10.0]),
    );
    let made = union(&step, &block([0.0, 0.0, 10.0], [10.0, 10.0, 20.0]));
    let net = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
    let d: f64 = 10.1;
    let e = d - 10.0;
    let strip = d * e - 0.5 * (e * (d * d - e * e).sqrt() + d * d * scx_num::fmath::asin(e / d));
    let round = 10.0 * ((1.0 - core::f64::consts::FRAC_PI_4) * d * d - 2.0 * strip);
    let chamfer = 10.0 * (100.0 - 0.5 * (20.0 - d) * (20.0 - d));
    let mut wrong = Vec::new();
    for (form, b) in [("as made", &made), ("net", &net)] {
        for (is_round, want) in [(true, round), (false, chamfer)] {
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{form} round {is_round} {foot:?} {proofs:?}");
                    match edges_told(b, &[[10.0, 10.0, 25.0]], d, is_round, foot, proofs) {
                        Ok((done, warnings)) => {
                            sound(&what, &done);
                            let took = vol(b) - vol(&done);
                            if (took - want).abs() >= 1e-5 {
                                wrong.push(format!("{what}: {took} against {want}"));
                            }
                            let ran =
                                |w: &Warning| matches!(w.kind, WarningKind::BlendRanPastEnd { .. });
                            if warnings.iter().any(ran) {
                                wrong.push(format!("{what}: {warnings:?}"));
                            }
                        }
                        // on nets a rail off its face past the column's side is not built yet: named
                        Err(InsertError::Unrolled {
                            why: RollWhy::Blocked { .. },
                            ..
                        }) if form == "net" => {}
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6593` (t2, 1251C): how far a blend says it runs past its edge is read as deep as its own
/// setback on the ceiling, whatever the one down the front is. At one end the opening goes on from
/// (1, 15) to (4, 30), 5 along for 1 in, in one face or two that meet 2 deep. The wall is 1.5 thick up
/// to `y = 16` and from there 3 by `y = 17`, so nothing of these sizes fits at the edge's end. With
/// `h = v (1 - x / u)`, `u` on the ceiling and `v` down, it takes `int h l dx`: `l` is 30 to 1 deep,
/// `25 + 5 x` to 1.5, and `(13 x - 15) / 3` from there to `u`, between the back and the side:
/// `v 1025 / 36` for `u = 2`, 5 past the end, and `v 11657 / 360` for 2.5, 7.5 past it.
#[test]
fn a_blend_beside_a_slanted_recess_says_how_far_it_runs_at_its_own_setback() {
    let back = [[1.5, -40.0], [1.5, 16.0], [3.0, 17.0], [3.0, 40.0]];
    let wall = [&[[0.0, 40.0], [0.0, -40.0]][..], &back].concat();
    let side = [[1.0, 15.0], [2.0, 20.0], [4.0, 30.0]];
    let rest = [[4.0, -15.0], [-1.0, -15.0], [-1.0, 15.0]];
    let mut wrong = Vec::new();
    for parted in [false, true] {
        let mut open = [&side[..], &rest].concat();
        if !parted {
            open.remove(1);
        }
        let b = cut(
            &extrude_xy(polygon(&wall), Vec::new(), 0.0, CEILING + OVER),
            &extrude_xy(polygon(&open), Vec::new(), 15.0, CEILING),
        );
        let edge = edge_at(&b, [0.0, 0.0, CEILING]);
        let mut faces = b.edge(edge).unwrap().fins().map(|f| f.face);
        let flat = |&f: &_| scx_bodyq::outward_plane(&b, f).unwrap().outward.z.abs() > 0.5;
        let along = faces.find(flat).unwrap();
        for (on, down, want, past) in [
            (2.0, 2.5, 2.5 * 1025.0 / 36.0, 5.0),
            (2.5, 2.0, 2.0 * 11657.0 / 360.0, 7.5),
        ] {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(on),
                    second: mm(down),
                    along,
                }),
                section: Section::Chord,
            };
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                let what = format!("{on} on the ceiling, {down} down, {foot:?}, parted {parted}");
                let opts = BlendOptions {
                    wall_foot: foot,
                    ..BlendOptions::default()
                };
                let asks = core::slice::from_ref(&ask);
                let done = with_cx(|cx| blend_with(&b, asks, &opts, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(&what, &done.done.body);
                let took = vol(&b) - vol(&done.done.body);
                if (took - want).abs() >= 1e-5 {
                    wrong.push(format!("{what}: {took} against {want}"));
                }
                let said = told(&b, &done.done.report.warnings);
                let right = |by: &[f64]| matches!(by, [by] if (by - past).abs() <= 1e-5);
                if !said[0].is_empty() || !right(&said[1]) {
                    wrong.push(format!("{what}: said {said:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF11453`: the step of [`a_blend_beside_a_step_ends_on_the_side_s_plane`] behind sides that
/// lean `m` for each 1 in, alike or not, at both ends or beside a whole side. The blend ends on the
/// sides' planes, all behind them given back, in the edge's own span too where they narrow. With
/// `s` the sum of the slopes a chamfer of 5 takes `int_0^3 (5 - x)(30 + s x) dx = 315 + 13.5 s`; a round of 5
/// keeps the ceiling's far edge, `int_0^3 (sqrt(21) - sqrt(25 - (5 - x)^2))(30 + s x) dx`. Before, the cut went on
/// square from the edge's end past the step: 312.833 for 301.5 at slope -0.5.
#[test]
fn a_blend_beside_a_step_ends_on_the_plane_of_a_side_that_narrows() {
    // `int sqrt(25 - u^2) du` and `int u sqrt(25 - u^2) du` from 2 to 5
    let root = 21.0_f64.sqrt();
    let area =
        0.5 * (25.0 * core::f64::consts::FRAC_PI_2 - 2.0 * root - 25.0 * scx_num::fmath::asin(0.4));
    let moment = 21.0 * root / 3.0;
    let mut wrong = Vec::new();
    for (m, both, at) in [
        ([-0.2, -0.2], true, 1.0),
        ([-0.5, -0.5], true, 1.0),
        ([-0.5, -0.5], true, WALL - 1e-5),
        ([-0.8, -0.8], true, 1.0),
        ([-3.0, -3.0], true, 1.0),
        ([-0.2, -0.8], true, 2.6),
        ([-0.5, 0.3], true, 1.0),
        ([-0.5, -0.8], false, 1.0),
        ([0.0, 0.0], true, 1.0),
        ([0.3, 0.3], true, 1.0),
    ] {
        let stepped = |m: f64| {
            vec![
                [-1.0, 15.0 - m],
                [at, 15.0 + m * at],
                [at, 40.0],
                [4.0, 40.0],
            ]
        };
        let whole = |m: f64| vec![[-1.0, 15.0 - m], [4.0, 15.0 + 4.0 * m]];
        let other = if both { stepped(m[1]) } else { whole(m[1]) };
        let mut plan: Vec<[f64; 2]> = stepped(m[0]).iter().map(|&[x, y]| [x, -y]).collect();
        plan.extend(other.iter().rev());
        let b = cut(
            &block([0.0, -30.0, 0.0], [WALL, 60.0, CEILING + OVER]),
            &extrude_xy(polygon(&plan), Vec::new(), 15.0, CEILING),
        );
        let s = m[0] + m[1];
        for (is_round, want) in [
            (false, 315.0 + 13.5 * s),
            (
                true,
                30.0 * (3.0 * root - area) + s * (4.5 * root - 5.0 * area + moment),
            ),
        ] {
            for foot in [WallFoot::Stop, WallFoot::CutUnder] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{m:?} {both} {at} round {is_round} {foot:?} {proofs:?}");
                    match blended(&b, 5.0, is_round, foot, proofs) {
                        Ok(done) => {
                            sound(&what, &done);
                            let took = vol(&b) - vol(&done);
                            if (took - want).abs() >= 1e-6 {
                                wrong.push(format!("{what}: {took} against {want}"));
                            }
                        }
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
