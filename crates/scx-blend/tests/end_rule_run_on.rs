// Written for solidcorex. Apache-2.0.
//! Row `PF11166` (Brett, D193): a blend asked to run on ([`EndStyle::RunOn`]) at an end where the opening
//! widens behind the wall it ends on follows the opening to the wall that stands there, at every size, over
//! the opening alone, and says which edge, which end and how far. Never straight on through the stock.
//!
//! The wall is 3 thick (`x` 0 to 3), the opening `z` 15 to 45, the edge `x = 0, z = 45`. With `w(x)` the
//! opening's width at `x` and `h` the section's height over the ceiling, the blend takes `int h w dx`: `h` is
//! `d - x` for a chamfer and `c - sqrt(r^2 - (r - x)^2)` for a round, `c = r` up to 3 and, past the wall's
//! thickness, where the round rests on the ceiling's far edge, `sqrt(r^2 - (r - 3)^2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendEnd, BlendOptions, Blended, Chamfer, EdgeLaw, EndAt, EndAtWhy, EndChoice,
    EndStyle, InsertError, NoChoice, OldRule, RunOnWhy, Size, WallFoot, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{
    block, common, cut, edge_at, extrude_in, extrude_xy, frame, mm, p3, polygon, sound, vol,
};

const TOP: [f64; 3] = [0.0, 0.0, 45.0];
const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const FEET: [WallFoot; 2] = [WallFoot::Stop, WallFoot::CutUnder];

/// One side of the opening from the front to the back: `(x, |y|)`.
type SideLine = Vec<[f64; 2]>;

/// The side of the plain fold: in by 22.5 degrees to 1 deep, then out by 45.
fn fold() -> SideLine {
    let s = core::f64::consts::SQRT_2 - 1.0;
    vec![[-1.0, 15.0 + s], [1.0, 15.0 - s], [4.0, 18.0 - s]]
}

/// A front skin 1 thick, and a recess `wide` behind it.
fn recess(wide: f64) -> SideLine {
    vec![
        [-1.0, 15.0],
        [1.0, 15.0],
        [1.0, 15.0 + wide],
        [4.0, 15.0 + wide],
    ]
}

fn square() -> SideLine {
    vec![[-1.0, 15.0], [4.0, 15.0]]
}

/// The wall with an opening between the side `near` (`y < 0`) and `far`.
fn wall(near: &SideLine, far: &SideLine) -> Brep {
    let mut ring: SideLine = near.iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(far.iter().rev());
    cut(
        &block([0.0, -80.0, 0.0], [3.0, 160.0, 60.0]),
        &extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0),
    )
}

/// `|y|` of the side at `x`, the farther one where it steps.
fn at(side: &SideLine, x: f64) -> f64 {
    let on = side.windows(2).rfind(|p| p[0][0] <= x && x < p[1][0]);
    let [[a, u], [b, v]] = <[[f64; 2]; 2]>::try_from(on.unwrap()).unwrap();
    u + (v - u) * (x - a) / (b - a)
}

fn height((round, d): (bool, f64), x: f64) -> f64 {
    if !round {
        return d - x;
    }
    let c = if d > 3.0 {
        (d * d - (d - 3.0) * (d - 3.0)).sqrt()
    } else {
        d
    };
    c - (d * d - (d - x) * (d - x)).sqrt()
}

/// What the blend takes between two sides: `int h w dx`, in `x = t^2`, smooth at the edge, a piece for
/// each side of `x = 1`.
fn taken(ask: (bool, f64), [near, far]: [&SideLine; 2]) -> f64 {
    let f = |t: f64| {
        let x = t * t;
        height(ask, x) * (at(near, x) + at(far, x)) * 2.0 * t
    };
    let piece = |a: f64, b: f64| {
        let n = 2000_u32;
        let s = (b - a) / f64::from(n);
        let step = |i: u32| {
            // off the ends, where a side may step
            let (p, q) = (a + f64::from(i) * s, a + f64::from(i + 1) * s);
            let g = 0.774_596_669_241_483_4 * s / 2.0;
            let m = f64::midpoint(p, q);
            (5.0 * f(m - g) + 8.0 * f(m) + 5.0 * f(m + g)) * s / 18.0
        };
        (0..n).map(step).sum::<f64>()
    };
    piece(0.0, 1.0) + piece(1.0, ask.1.min(3.0).sqrt())
}

fn ask_of(b: &Brep, picks: &[[f64; 3]], (round, d): (bool, f64)) -> BlendAsk {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    BlendAsk {
        edges: picks.iter().map(|&p| edge_at(b, p)).collect(),
        size,
        section,
    }
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn styled(ends: EndStyle, wall_foot: WallFoot) -> BlendOptions {
    BlendOptions {
        ends,
        wall_foot,
        ..BlendOptions::default()
    }
}

fn blended(
    b: &Brep,
    picks: &[[f64; 3]],
    ask: (bool, f64),
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = [ask_of(b, picks, ask)];
    with(proofs, |cx| blend_with(b, &ask, opts, cx))
}

/// The ends of the blend of the top edge, at `y < 0` and `y > 0`.
fn ends(b: &Brep, ask: (bool, f64), opts: &BlendOptions) -> [BlendEnd; 2] {
    let ask = [ask_of(b, &[TOP], ask)];
    let mut found = with(Proofs::Sample, |cx| blend_ends(b, &ask, opts, cx)).unwrap();
    found.sort_by(|a, b| a.point.y.total_cmp(&b.point.y));
    <[BlendEnd; 2]>::try_from(found).unwrap()
}

/// How far the blend says it runs past the top edge's ends, at `y < 0` and `y > 0`.
fn told(b: &Brep, made: &Blended) -> [Vec<f64>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for w in &made.done.report.warnings {
        if let WarningKind::BlendRanPastEnd { end, by } = w.kind {
            assert_eq!(w.entity, Entity::Edge(edge_at(b, TOP)));
            let far = b.vertex(end).unwrap().point().y > 0.0;
            out[usize::from(far)].push(by.expect("how far it runs is known").mm());
        }
    }
    out
}

/// The recess, 5 and 40 wide, beside a square side: at 2.5, which fits on the front, as at 3.1, which does
/// not, the blend goes on to the recess's far wall and says so at that end alone. The chamfers take 99.375
/// and 138.75, 155 and 232.
#[test]
fn a_run_on_follows_a_recess_to_its_far_wall_at_every_size() {
    let mut wrong = Vec::new();
    for (wide, d, figure) in [
        (5.0, 2.5, 99.375),
        (40.0, 2.5, 138.75),
        (5.0, 3.1, 155.0),
        (40.0, 3.1, 232.0),
    ] {
        let sides = [&square(), &recess(wide)];
        assert!((taken((false, d), sides) - figure).abs() < 1e-9);
        let b = wall(sides[0], sides[1]);
        for round in [false, true] {
            let ask = (round, d);
            for foot in FEET {
                let opts = styled(EndStyle::RunOn, foot);
                let found = ends(&b, ask, &opts);
                if found[1].choice != EndChoice::Offered || found[0].choice == EndChoice::Offered {
                    wrong.push(format!("{wide} {ask:?} {foot:?}: offers {found:?}"));
                }
                for proofs in MODES {
                    let what = format!("{wide} {ask:?} {foot:?} {proofs:?}");
                    match blended(&b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(&b) - vol(&made.done.body);
                            let want = taken(ask, sides);
                            if (took - want).abs() > 1e-5 {
                                wrong.push(format!("{what}: {took} for {want}"));
                            }
                            let said = told(&b, &made);
                            let right = matches!((&said[0][..], &said[1][..]), ([], [by]) if (by - wide).abs() < 1e-9);
                            if !right {
                                wrong.push(format!("{what}: said {said:?}"));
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

/// The plain fold, drawn, or made of plain widening sides by chamfers of 1.41421 on the two front uprights,
/// before the top edge's blend or after it: asked to run on, one body every way. At 2.8 the chamfer takes
/// 117.318293 and the round 50.065150.
#[test]
fn a_run_on_past_a_fold_gives_one_body_whichever_opening_is_made_first() {
    let sides = fold();
    let drawn = wall(&sides, &sides);
    // the sides before their front corners are cut off
    let s = core::f64::consts::SQRT_2 - 1.0;
    let plain: SideLine = vec![[-1.0, 13.0 - s], [4.0, 18.0 - s]];
    let bare = wall(&plain, &plain);
    let edge = 14.0 - s;
    let uprights = [[0.0, -edge, 30.0], [0.0, edge, 30.0]];
    let first = (false, core::f64::consts::SQRT_2);
    let mut wrong = Vec::new();
    for (round, figure) in [(false, 117.318_293), (true, 50.065_150)] {
        let ask = (round, 2.8);
        assert!((taken(ask, [&sides, &sides]) - figure).abs() < 1e-6);
        let want = vol(&drawn) - taken(ask, [&sides, &sides]);
        for foot in FEET {
            let opts = styled(EndStyle::RunOn, foot);
            for proofs in MODES {
                let step = |b: &Brep, picks: &[[f64; 3]], ask, opts: &BlendOptions| {
                    blended(b, picks, ask, opts, proofs).map(|m| m.done.body)
                };
                let made = [
                    ("drawn", step(&drawn, &[TOP], ask, &opts)),
                    (
                        "uprights first",
                        step(&bare, &uprights, first, &opts)
                            .and_then(|b| step(&b, &[TOP], ask, &opts)),
                    ),
                    (
                        "top first",
                        step(&bare, &[TOP], ask, &opts)
                            .and_then(|b| step(&b, &uprights, first, &opts)),
                    ),
                ];
                for (order, made) in made {
                    let what = format!("{order} {ask:?} {foot:?} {proofs:?}");
                    match made {
                        Ok(b) => {
                            sound(&what, &b);
                            if (vol(&b) - want).abs() > 1e-5 {
                                wrong.push(format!("{what}: {} left for {want}", vol(&b)));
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

/// Each end by its own style: over recesses at both, one asked to run on and one to stop. The one that
/// stops ends on the front's plane.
#[test]
fn each_end_of_a_blend_beside_two_recesses_goes_by_its_own_style() {
    let b = wall(&recess(5.0), &recess(40.0));
    let mut wrong = Vec::new();
    for d in [2.5, 3.1] {
        for round in [false, true] {
            let ask = (round, d);
            let [near, far] = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
            for (on, sides, by) in [
                (&near, [&recess(5.0), &square()], [Some(5.0), None]),
                (&far, [&square(), &recess(40.0)], [None, Some(40.0)]),
            ] {
                let opts = BlendOptions {
                    end_at: vec![EndAt {
                        edge: on.edge,
                        vertex: on.vertex,
                        style: EndStyle::RunOn,
                    }],
                    ..styled(EndStyle::Square, WallFoot::Stop)
                };
                for proofs in MODES {
                    let what = format!("{ask:?} on {by:?} {proofs:?}");
                    let made = match blended(&b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => made,
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            continue;
                        }
                    };
                    sound(&what, &made.done.body);
                    let (took, want) = (vol(&b) - vol(&made.done.body), taken(ask, sides));
                    if (took - want).abs() > 1e-5 {
                        wrong.push(format!("{what}: {took} for {want}"));
                    }
                    let said = told(&b, &made);
                    let right = said.iter().zip(by).all(|(said, by)| match (&said[..], by) {
                        ([], None) => true,
                        ([a], Some(b)) => (a - b).abs() < 1e-9,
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

/// Beside an end that runs on, one that keeps the rule before does what that rule does there alone, whichever is
/// listed first: it stops on the front, in silence, where the blend fits on the front, and follows the opening where
/// it does not.
#[test]
fn an_end_by_the_rule_before_keeps_it_beside_one_that_runs_on() {
    let deep = recess(5.0);
    let short: SideLine = vec![[-1.0, 15.6], [1.0, 14.4], [1.0, 14.6], [4.0, 14.6]];
    let mut wrong = Vec::new();
    for (kept, to) in [(&deep, &square()), (&short, &short)] {
        let (alone, b) = (wall(kept, kept), wall(kept, &recess(40.0)));
        for round in [false, true] {
            let ask = (round, 2.5);
            let old = styled(EndStyle::AsBefore, WallFoot::Stop);
            let made = blended(&alone, &[TOP], ask, &old, Proofs::Sample).unwrap();
            let took = vol(&alone) - vol(&made.done.body);
            assert!((took - taken(ask, [to, to])).abs() < 1e-5, "{took}");
            let [near, far] = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
            let at = |x: &BlendEnd, style| EndAt {
                edge: x.edge,
                vertex: x.vertex,
                style,
            };
            let list = [at(&near, EndStyle::AsBefore), at(&far, EndStyle::RunOn)];
            for end_at in [list.to_vec(), list.iter().rev().copied().collect()] {
                for proofs in MODES {
                    let opts = BlendOptions {
                        end_at: end_at.clone(),
                        ..styled(EndStyle::Square, WallFoot::Stop)
                    };
                    let made = blended(&b, &[TOP], ask, &opts, proofs).unwrap();
                    sound("kept", &made.done.body);
                    let took = vol(&b) - vol(&made.done.body);
                    let want = taken(ask, [to, &recess(40.0)]);
                    if (took - want).abs() > 1e-5 {
                        wrong.push(format!("{ask:?} {end_at:?} {proofs:?}: {took} for {want}"));
                    }
                    let stopped = (made.done.report.warnings.iter())
                        .any(|w| matches!(w.kind, WarningKind::BlendStoppedAtEnd { .. }));
                    assert!(!stopped, "said of a rule nobody asked: {end_at:?}");
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A fold whose walls lean, the rule before kept at one end while the other runs on: that end takes as much more than
/// where it stops as it does beside another by the rule before, by 6 to 1 too, where that rule takes over 15 more. The
/// other way round the walls run on to reach under the kept end by 6 to 1, and the pair is refused by name, at that end.
/// A chamfer of 3.1 cut under the foot goes on to those walls by the rule before, and takes 171.433 for a run-on's
/// 143.65: beside a run-on it is refused by name, either way round.
#[test]
fn the_rule_before_beside_a_leaning_fold_is_kept_or_refused_by_name() {
    let fold: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let mut ring: SideLine = fold.iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(fold.iter().rev());
    let ask = (false, 2.5);
    let (old, on) = (EndStyle::AsBefore, EndStyle::RunOn);
    for lean in [0.1_f64, 6.0] {
        let seen = (ring.iter()).map(|[x, y]| [*x, y / (1.0 + lean * lean).sqrt()]);
        let f = frame([0.0, 0.0, 45.0], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
        let seen = polygon(&seen.collect::<Vec<_>>());
        let through = extrude_in(&f, seen, Vec::new(), -200.0, 60.0);
        let level = block([-2.0, -139.0, 35.0], [8.0, 278.0, 10.0]);
        let b = cut(
            &block([0.0, -140.0, 0.0], [3.0, 280.0, 60.0]),
            &common(&through, &level),
        );
        let asked = |styles| {
            let opts = at_ends(&b, ask, styles, WallFoot::Stop);
            blended(&b, &[TOP], ask, &opts, Proofs::Sample)
        };
        let took = |styles| {
            let made = asked(styles).unwrap().done.body;
            sound("leaning", &made);
            vol(&b) - vol(&made)
        };
        let more = |beside| took([old, beside]) - took([EndStyle::Square, beside]);
        let (alone, mixed) = (more(old), more(on));
        assert!((alone - mixed).abs() < 1e-6, "{lean}: {alone} {mixed}");
        if lean < 1.0 {
            let more = |beside| took([beside, old]) - took([beside, EndStyle::Square]);
            let (alone, mixed) = (more(old), more(on));
            assert!((alone - mixed).abs() < 1e-6, "{lean}: {alone} {mixed}");
            continue;
        }
        assert!(alone > 15.0, "{alone}");
        let kept = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop))[1].vertex;
        let made = asked([on, old]).map(|m| vol(&m.done.body));
        assert!(
            matches!(
                made,
                Err(InsertError::RunOn { vertex, why: RunOnWhy::TakesOtherEnd, .. })
                    if vertex == kept
            ),
            "{made:?}"
        );
        for styles in [[old, on], [on, old]] {
            let ask = (false, 3.1);
            let opts = at_ends(&b, ask, styles, WallFoot::CutUnder);
            let kept = ends(&b, ask, &opts)[usize::from(styles[1] == old)].vertex;
            let made = blended(&b, &[TOP], ask, &opts, Proofs::Sample).map(|m| vol(&m.done.body));
            assert!(
                matches!(
                    made,
                    Err(InsertError::EndStyle { vertex, why: EndAtWhy::RuleBefore(OldRule::Unknown), .. })
                        if vertex == kept
                ),
                "{styles:?} {made:?}"
            );
        }
    }
}

/// Where the side itself ends the blend there is nothing to run on to: no choice is offered, asked by name
/// it is refused before anything is built, and asked for the whole blend it changes nothing.
#[test]
fn a_run_on_is_not_offered_where_the_opening_does_not_widen_behind_the_front() {
    let widening: SideLine = vec![[-1.0, 14.0], [4.0, 19.0]];
    for (side, ask) in [
        (square(), (false, 2.0)),
        (square(), (true, 2.0)),
        (widening, (false, 2.0)),
    ] {
        let b = wall(&side, &side);
        for foot in FEET {
            let opts = styled(EndStyle::RunOn, foot);
            for end in ends(&b, ask, &opts) {
                assert!(matches!(end.choice, EndChoice::None(_)), "{end:?}");
                let pick = BlendOptions {
                    end_at: vec![EndAt {
                        edge: end.edge,
                        vertex: end.vertex,
                        style: EndStyle::RunOn,
                    }],
                    ..styled(EndStyle::Square, foot)
                };
                let refused = blended(&b, &[TOP], ask, &pick, Proofs::Sample);
                assert!(
                    matches!(
                        refused,
                        Err(InsertError::EndStyle {
                            why: EndAtWhy::NoChoice(_),
                            ..
                        })
                    ),
                    "{refused:?}"
                );
            }
            let made = blended(&b, &[TOP], ask, &opts, Proofs::Sample).unwrap();
            let took = vol(&b) - vol(&made.done.body);
            assert!((took - taken(ask, [&side, &side])).abs() < 1e-6);
            let idle =
                |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::RunOnChangedNothing);
            assert!(made.done.report.warnings.iter().any(idle));
        }
    }
}

/// Row `PF11167`: the window's sides narrow by 0.5 for each unit to 1 deep and then widen by 0.3. Asked to
/// stop, the blend ends on the narrowing front's plane at every size, the wall's own thickness included
/// (130.5 for a chamfer of 3, 139.05 for 3.1); asked to run on it goes to the sides behind it at every size.
#[test]
fn a_blend_as_deep_as_the_wall_goes_by_the_style_where_the_sides_narrow_first() {
    let side: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let front: SideLine = vec![[-1.0, 15.5], [4.0, 13.0]];
    let b = wall(&side, &side);
    for (d, figure) in [(3.0, 130.5), (3.1, 139.05)] {
        assert!((taken((false, d), [&front, &front]) - figure).abs() < 1e-9);
    }
    let mut wrong = Vec::new();
    for d in [
        2.0,
        2.9,
        3.0 - 4e-6,
        3.0,
        3.0 + 4e-6,
        3.0 + 1.1e-5,
        3.1,
        5.0,
    ] {
        for round in [false, true] {
            let ask = (round, d);
            for (style, to) in [(EndStyle::Square, &front), (EndStyle::RunOn, &side)] {
                for foot in FEET {
                    for proofs in MODES {
                        let what = format!("{ask:?} {style:?} {foot:?} {proofs:?}");
                        match blended(&b, &[TOP], ask, &styled(style, foot), proofs) {
                            Ok(made) => {
                                sound(&what, &made.done.body);
                                let took = vol(&b) - vol(&made.done.body);
                                let want = taken(ask, [to, to]);
                                if (took - want).abs() > 1e-4 {
                                    wrong.push(format!("{what}: {took} for {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{what}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A law's round is not built on over an opening: that is not offered, and asked for the end or for the whole
/// blend it is refused by name, never stopped instead.
#[test]
fn a_run_on_over_an_opening_that_cannot_be_built_is_not_offered() {
    let b = wall(&square(), &recess(5.0));
    let e = edge_at(&b, TOP);
    let from = b.edge(e).unwrap().start().id();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(2.0), mm(2.5)],
        from,
    );
    let ask = [BlendAsk {
        edges: vec![e],
        size: Size::law(law.unwrap()),
        section: Section::Circle,
    }];
    let opts = styled(EndStyle::RunOn, WallFoot::Stop);
    let found = with(Proofs::Sample, |cx| blend_ends(&b, &ask, &opts, cx)).unwrap();
    let far = found.iter().find(|x| x.point.y > 0.0).unwrap();
    assert_eq!(far.choice, EndChoice::None(NoChoice::NotFollowed));
    let at_end = BlendOptions {
        end_at: vec![EndAt {
            edge: far.edge,
            vertex: far.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    for opts in [opts, at_end] {
        let made = with(Proofs::Sample, |cx| blend_with(&b, &ask, &opts, cx));
        assert!(
            matches!(
                made,
                Err(InsertError::EndStyle {
                    why: EndAtWhy::NoChoice(NoChoice::NotFollowed),
                    ..
                })
            ),
            "{made:?}"
        );
    }
}

/// The two uprights of a widening opening rounded first, by 1: the front runs into the wall behind without a
/// fold, so there is no plane to stop on, no choice is offered, and either style takes the blend on to the
/// wall, below, at and above the depth the round ends at.
#[test]
fn past_a_round_made_first_both_styles_go_on_to_the_wall() {
    let s = core::f64::consts::SQRT_2;
    let plain: SideLine = vec![[-1.0, 13.0], [4.0, 18.0]];
    let bare = wall(&plain, &plain);
    let uprights = [[0.0, -14.0, 30.0], [0.0, 14.0, 30.0]];
    let square = styled(EndStyle::Square, WallFoot::Stop);
    let b = blended(&bare, &uprights, (true, 1.0), &square, Proofs::Prove)
        .unwrap()
        .done
        .body;
    // the round's centre is 1 behind the front, and it leaves the side at 1 + 1 / sqrt(2)
    let to = 1.0 + 1.0 / s;
    let half = |x: f64| {
        if x < to {
            15.0 + s - (1.0 - (x - 1.0) * (x - 1.0)).sqrt()
        } else {
            14.0 + x
        }
    };
    let taken = |d: f64| {
        let piece = |a: f64, b: f64| {
            let n = 4000_u32;
            let h = (b - a) / f64::from(n);
            (0..n)
                .map(|i| {
                    // `x = t^2`, smooth where the round's own profile starts upright
                    let t = a + (f64::from(i) + 0.5) * h;
                    (d - t * t) * 2.0 * half(t * t) * 2.0 * t * h
                })
                .sum::<f64>()
        };
        let end = d.min(3.0);
        piece(0.0, to.min(end).sqrt()) + piece(to.min(end).sqrt(), end.sqrt())
    };
    let mut wrong = Vec::new();
    for d in [0.5, 1.5, to - 1e-3, to, to + 1e-3, 2.5] {
        for style in [EndStyle::Square, EndStyle::RunOn] {
            let opts = styled(style, WallFoot::Stop);
            for end in ends(&b, (false, d), &opts) {
                if end.choice == EndChoice::Offered {
                    wrong.push(format!("{d}: offered"));
                }
            }
            match blended(&b, &[TOP], (false, d), &opts, Proofs::Sample) {
                Ok(made) => {
                    let took = vol(&b) - vol(&made.done.body);
                    if (took - taken(d)).abs() > 1e-4 {
                        wrong.push(format!("{d} {style:?}: {took} for {}", taken(d)));
                    }
                }
                Err(e) => wrong.push(format!("{d} {style:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The fold with its sides leaning by 0.2 along the edge: stopped, the blend ends on the leaning front's plane,
/// and run on it goes to the leaning sides behind, at sizes that fit on the front and past them. Both sides
/// lean one way, so over the ceiling what one gives the other takes; beside a square side it is one end alone.
#[test]
fn a_run_on_past_a_leaning_fold_goes_to_the_leaning_walls() {
    let side: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let front: SideLine = vec![[-1.0, 15.5], [4.0, 13.0]];
    let square: SideLine = vec![[-1.0, 15.0], [4.0, 15.0]];
    let folds = [
        (0.2, [&side, &side], [&front, &front]),
        (0.2, [&side, &square], [&front, &square]),
    ];
    let mut wrong = Vec::new();
    for (lean, sides, fronts) in folds {
        let b = leaning(lean, sides);
        for d in [2.0, 2.9, 3.0, 3.1, 5.0] {
            for (style, to) in [(EndStyle::Square, fronts), (EndStyle::RunOn, sides)] {
                for foot in FEET {
                    for proofs in MODES {
                        let what = format!("{lean} {d} {style:?} {foot:?} {proofs:?}");
                        match blended(&b, &[TOP], (false, d), &styled(style, foot), proofs) {
                            Ok(made) => {
                                sound(&what, &made.done.body);
                                let took = vol(&b) - vol(&made.done.body);
                                let want = taken((false, d), to);
                                if (took - want).abs() > 1e-5 {
                                    wrong.push(format!("{what}: {took} for {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{what}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall with an opening whose `sides` lean by `lean` along the picked edge, as they are at its ceiling.
fn leaning(lean: f64, sides: [&SideLine; 2]) -> Brep {
    let mut ring: SideLine = sides[0].iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(sides[1].iter().rev());
    let seen = ring
        .iter()
        .map(|[x, y]| [*x, y / (1.0 + lean * lean).sqrt()]);
    let f = frame([0.0, 0.0, 45.0], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
    let seen = polygon(&seen.collect::<Vec<_>>());
    let through = extrude_in(&f, seen, Vec::new(), -60.0, 20.0);
    let level = block([-2.0, -40.0, 15.0], [8.0, 80.0, 30.0]);
    cut(
        &block([0.0, -40.0, 0.0], [3.0, 80.0, 60.0]),
        &common(&through, &level),
    )
}

/// One end beside a fold and the other at a plain side that leans away, where Run on goes straight on: both in
/// one request are refused by name, and the fold's end alone is built.
#[test]
fn a_run_on_over_an_opening_and_one_straight_on_are_not_one_request() {
    let fold: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let square: SideLine = vec![[-1.0, 15.0], [4.0, 15.0]];
    let b = leaning(-0.2, [&fold, &square]);
    let all = styled(EndStyle::RunOn, WallFoot::Stop);
    let made = blended(&b, &[TOP], (false, 3.1), &all, Proofs::Sample);
    assert!(
        matches!(
            made,
            Err(InsertError::RunOn {
                why: RunOnWhy::OverOpening,
                ..
            })
        ),
        "{made:?}"
    );
    let found = ends(&b, (false, 3.1), &all);
    let at = found.iter().find(|x| x.point.y < 0.0).unwrap();
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: at.edge,
            vertex: at.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    let made = blended(&b, &[TOP], (false, 3.1), &one, Proofs::Prove).unwrap();
    let took = vol(&b) - vol(&made.done.body);
    let want = taken((false, 3.1), [&fold, &square]);
    assert!((took - want).abs() < 1e-5, "{took} for {want}");
}

/// The top and the bottom edge of an opening with a recess at either side, in one request: each runs on over its own
/// end of the recess, whole.
#[test]
fn two_edges_of_one_opening_run_on_in_one_request() {
    let b = wall(&recess(5.0), &recess(5.0));
    let picks = [TOP, [0.0, 0.0, 15.0]];
    for ask in [(false, 2.5), (true, 2.5), (true, 3.1)] {
        for proofs in MODES {
            let opts = styled(EndStyle::RunOn, WallFoot::Stop);
            let made = blended(&b, &picks, ask, &opts, proofs).unwrap().done;
            sound("both edges", &made.body);
            let took = vol(&b) - vol(&made.body);
            let want = 2.0 * taken(ask, [&recess(5.0), &recess(5.0)]);
            assert!((took - want).abs() < 1e-5, "{ask:?}: {took} for {want}");
            let said =
                |x: &&scx_brep::op::Warning| matches!(x.kind, WarningKind::BlendRanPastEnd { .. });
            assert_eq!(made.report.warnings.iter().filter(said).count(), 4);
        }
    }
}

/// Behind the front the wall runs out to an open side of the ceiling: whether the opening goes on there, and how far, is
/// not known. Run on is not offered at that end, and asked for the end or for the whole blend it is refused by name.
#[test]
fn a_run_on_is_refused_where_what_stands_behind_is_not_read() {
    let ring = [
        [-1.0, -31.0],
        [5.0, -31.0],
        [5.0, 25.0],
        [3.25, 25.0],
        [3.0, 18.0],
        [1.0, 15.0],
        [-1.0, 15.0],
    ];
    let slot = polygon(&[[3.0, 18.0], [3.25, 25.0], [2.6, 25.0]]);
    let b = cut(
        &block([0.0, -30.0, 0.0], [4.0, 70.0, 60.0]),
        &extrude_xy(slot, Vec::new(), -1.0, 61.0),
    );
    let b = cut(&b, &extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0));
    let whole = styled(EndStyle::RunOn, WallFoot::Stop);
    let found = ends(&b, (false, 3.5), &whole);
    let at = found.iter().find(|x| x.point.y > 0.0).unwrap();
    assert_eq!(at.choice, EndChoice::None(NoChoice::BehindUnread));
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: at.edge,
            vertex: at.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    for opts in [whole, one] {
        let made = blended(&b, &[TOP], (false, 3.5), &opts, Proofs::Sample);
        assert!(
            matches!(
                made,
                Err(InsertError::EndStyle {
                    why: EndAtWhy::NoChoice(NoChoice::BehindUnread),
                    ..
                })
            ),
            "{made:?}"
        );
    }
}

/// A side out by 1 deep, in by 1 from there to 1.6, then out by 3 of the front.
fn stepped() -> SideLine {
    let line = [
        [-1.0, 15.0],
        [1.0, 15.0],
        [1.0, 14.0],
        [1.6, 14.0],
        [1.6, 18.0],
        [4.0, 18.0],
    ];
    line.to_vec()
}

/// What a chamfer of `d` takes over `wide(x)`, straight between the depths `breaks`: exact, by Simpson's rule on
/// each piece.
fn chamfer_over(d: f64, wide: impl Fn(f64) -> f64, breaks: &[f64]) -> f64 {
    let mut at = vec![0.0];
    at.extend(breaks.iter().copied().filter(|x| *x < d));
    at.push(d);
    let piece = |p: &[f64]| {
        // (off the ends, where a side may step)
        let (a, b) = (p[0] + 1e-12, p[1] - 1e-12);
        let f = |x: f64| (d - x) * wide(x);
        (b - a) / 6.0 * (f(a) + 4.0 * f(f64::midpoint(a, b)) + f(b))
    };
    at.windows(2).map(piece).sum()
}

fn at_ends(b: &Brep, ask: (bool, f64), styles: [EndStyle; 2], foot: WallFoot) -> BlendOptions {
    let found = ends(b, ask, &styled(EndStyle::Square, foot));
    let end_at = found.iter().zip(styles).map(|(x, style)| EndAt {
        edge: x.edge,
        vertex: x.vertex,
        style,
    });
    BlendOptions {
        end_at: end_at.collect(),
        ..styled(EndStyle::Square, foot)
    }
}

/// The side steps in behind the front and out again, 14 from 1 to 1.6 deep and 18 behind. A chamfer of 2.5 fits on
/// the front there and takes 46.875 by the rule before and where it stops, across the piece that steps in; where it
/// runs on that piece holds it (0.72) and the opening behind gives it 1.215 more, 47.37. Each end takes its own
/// whatever the other is asked, also beside one that runs on to a side 21 wide (53.625).
#[test]
fn an_end_that_runs_on_leaves_the_other_its_own_cut() {
    use EndStyle::{AsBefore, RunOn, Square};
    let wide: SideLine = vec![[-1.0, 15.0], [1.0, 15.0], [1.0, 21.0], [4.0, 21.0]];
    let (alike, other) = (wall(&stepped(), &stepped()), wall(&wide, &stepped()));
    let mut rows = vec![
        (&alike, [RunOn, RunOn], 94.74),
        (&other, [RunOn, RunOn], 100.995),
    ];
    for kept in [AsBefore, Square] {
        rows.push((&alike, [kept, kept], 93.75));
        rows.push((&alike, [RunOn, kept], 94.245));
        rows.push((&alike, [kept, RunOn], 94.245));
        rows.push((&other, [RunOn, kept], 100.5));
        rows.push((&other, [kept, RunOn], 94.245));
    }
    let ask = (false, 2.5);
    let mut wrong = Vec::new();
    for (b, styles, want) in rows {
        let opts = at_ends(b, ask, styles, WallFoot::Stop);
        for proofs in MODES {
            let what = format!("{styles:?} {want} {proofs:?}");
            match blended(b, &[TOP], ask, &opts, proofs) {
                Ok(made) => {
                    sound(&what, &made.done.body);
                    let took = vol(b) - vol(&made.done.body);
                    if (took - want).abs() > 1e-7 {
                        wrong.push(format!("{what}: {took}"));
                    }
                    let on = told(b, &made).map(|x| x.len());
                    if on != styles.map(|s| usize::from(s == RunOn)) {
                        wrong.push(format!("{what}: said {on:?}"));
                    }
                }
                Err(e) => wrong.push(format!("{what}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// [`stepped`] with what stands behind it `d` behind the front.
fn set_back(d: f64) -> SideLine {
    let mut side = stepped();
    side[4][1] = 15.0 + d;
    side[5][1] = 15.0 + d;
    side
}

/// `b` with the foot that runs out at `x = 1.6` on the side `s` of `y` split at each `|y|` of `at`.
fn foot_split(b: &Brep, s: f64, at: &[f64]) -> Brep {
    let mut b = b.clone();
    for &y in at {
        let p = p3([1.6, s * y, 45.0]);
        let through = b.edges().find(|e| {
            let (from, to) = (e.start().point(), e.end().point());
            ((p - from).length() + (to - p).length() - (to - from).length()).abs() < 1e-12
        });
        let e = through.unwrap();
        let (from, to) = (e.start().point(), e.end().point());
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            panic!("no curve")
        };
        // (a line's parameter runs evenly)
        let t = interval.min() + interval.length() * (p - from).length() / (to - from).length();
        let mut draft = b.edit();
        draft.split_edge(e.id(), t).unwrap();
        b = draft.finish(&Document::default()).unwrap().0;
    }
    b
}

/// The area of the section of `ask` from the edge to `x` in, up to its contact.
fn area(ask: (bool, f64), x: f64) -> f64 {
    let (round, d) = ask;
    if !round {
        return d * x - x * x / 2.0;
    }
    let u = d - x;
    let under = u * (d * d - u * u).sqrt() + d * d * fmath::asin(u / d);
    d * x - (d * d * core::f64::consts::PI / 2.0 - under) / 2.0
}

/// What stops a blend at a side is the side's shape, not how its edges are parted (#4657): a vertex on the foot
/// where it passes the front's line, and more beside it, on one side or on both, leave every style its own cut. At 0
/// the piece stands on the front's wall and holds the blend, and there is nothing to run on over.
#[test]
fn a_split_foot_leaves_every_style_its_cut() {
    use EndStyle::{AsBefore, RunOn, Square};
    let mut rows = Vec::new();
    for d in [0.000_02, 0.001, 0.1] {
        let side = set_back(d);
        let whole = wall(&side, &side);
        let near = foot_split(&whole, -1.0, &[15.0]);
        let mut parted = vec![foot_split(&near, 1.0, &[15.0]), near, whole.clone()];
        if d > 0.000_02 {
            let at = [14.5, 15.0, 15.0 + d / 2.0];
            parted.push(foot_split(&foot_split(&whole, -1.0, &at), 1.0, &at));
        }
        rows.extend(parted.into_iter().map(|b| (b, [d, d])));
    }
    let rib = wall(&set_back(0.0), &set_back(0.0));
    rows.push((foot_split(&rib, -1.0, &[14.5]), [0.0, 0.0]));
    rows.push((rib, [0.0, 0.0]));
    let mut wrong = Vec::new();
    for (k, (b, sides)) in rows.iter().enumerate() {
        for ask in [(false, 2.5), (true, 2.5)] {
            let [front, piece, all] = [1.0, 1.6, 2.5].map(|x| area(ask, x));
            let styles = if sides[0] > 0.0 {
                &[Square, AsBefore, RunOn][..]
            } else {
                &[Square, AsBefore]
            };
            for &style in styles {
                let passes = sides.map(|d| d > 0.0 && style == RunOn);
                let want: f64 = sides
                    .map(|d| {
                        if d > 0.0 && style != RunOn {
                            15.0 * all
                        } else {
                            15.0 * all - (piece - front) + d * (all - piece)
                        }
                    })
                    .iter()
                    .sum();
                let opts = at_ends(b, ask, [style; 2], WallFoot::Stop);
                for proofs in MODES {
                    let what = format!("{k} {sides:?} {ask:?} {style:?} {proofs:?}");
                    match blended(b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(b) - vol(&made.done.body);
                            if (took - want).abs() > 1e-6 {
                                wrong.push(format!("{what}: {took}, not {want}"));
                            }
                            let on = told(b, &made).map(|x| x.len());
                            if on != passes.map(usize::from) {
                                wrong.push(format!("{what}: said {on:?}"));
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

/// Behind a side that widens to the front, a recess whose back the front's plane crosses farther in: run on, the
/// blend follows the recess's wall under [`WallFoot::Stop`], and takes the wider of that and the front's plane under
/// [`WallFoot::CutUnder`]. The chamfers of 2.5 take 94.5875 and 94.616435, and the steeper side's part by 0.28125.
#[test]
fn past_where_the_fronts_plane_crosses_a_recess_the_wall_foot_decides() {
    let mut wrong = Vec::new();
    // the slope, how deep the side is, its step there, the chamfer, and the two figures where they are round
    for (slope, deep, step, d, figures) in [
        (0.3, 1.0, 0.2, 2.5, Some([94.5875, 94.616_435_185_2])),
        (0.3, 1.0, 0.2, 1.5, Some([33.9375, 33.9375])),
        (0.5, 0.8, 0.1, 2.5, None),
    ] {
        let out = 15.0 + slope * deep;
        let side: SideLine = vec![
            [-1.0, 15.0 - slope],
            [deep, out],
            [deep, out + step],
            [4.0, out + step],
        ];
        let b = wall(&square(), &side);
        let cross = deep + step / slope;
        let front = |x: f64| 15.0 + slope * x;
        let wall_line = |x: f64| if x < deep { front(x) } else { out + step };
        let want = [
            chamfer_over(d, |x| 15.0 + wall_line(x), &[deep, cross]),
            chamfer_over(d, |x| 15.0 + wall_line(x).max(front(x)), &[deep, cross]),
        ];
        if let Some(figures) = figures {
            for (w, f) in want.iter().zip(figures) {
                assert!((w - f).abs() < 1e-9, "{w} {f}");
            }
        } else {
            assert!((want[1] - want[0] - 0.28125).abs() < 1e-9, "{want:?}");
        }
        for (foot, want) in FEET.into_iter().zip(want) {
            for proofs in MODES {
                let what = format!("{slope} {deep} {step} {d} {foot:?} {proofs:?}");
                match blended(
                    &b,
                    &[TOP],
                    (false, d),
                    &styled(EndStyle::RunOn, foot),
                    proofs,
                ) {
                    Ok(made) => {
                        sound(&what, &made.done.body);
                        let took = vol(&b) - vol(&made.done.body);
                        if (took - want).abs() > 1e-7 {
                            wrong.push(format!("{what}: {took} for {want}"));
                        }
                    }
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Two shapes where the walls one end runs on to are the other's too: the pocket's walls are one line, round its
/// back, and the slot is so narrow that taking the one side away takes the other. The end asked to keep its own cut
/// would lose the piece that steps in there, so that pair is refused by name, at that end; both ends alike are built.
#[test]
fn a_run_on_whose_walls_are_the_other_ends_too_is_refused_by_name() {
    let ring = |less: f64| {
        let mut ring: SideLine = stepped().iter().map(|[x, y]| [*x, less - y]).collect();
        ring.extend(stepped().iter().rev().map(|[x, y]| [*x, y - less]));
        extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0)
    };
    let stock = |thick: f64| block([0.0, -80.0, 0.0], [thick, 160.0, 60.0]);
    let ask = (false, 2.5);
    for (what, b) in [
        ("pocket", cut(&stock(6.0), &ring(0.0))),
        ("slot", cut(&stock(3.0), &ring(11.0))),
    ] {
        for kept in [EndStyle::AsBefore, EndStyle::Square] {
            for proofs in MODES {
                let made = |styles| {
                    let opts = at_ends(&b, ask, styles, WallFoot::Stop);
                    blended(&b, &[TOP], ask, &opts, proofs)
                };
                for same in [kept, EndStyle::RunOn] {
                    sound(what, &made([same; 2]).unwrap().done.body);
                }
                let found = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
                for (styles, at) in [
                    ([kept, EndStyle::RunOn], &found[0]),
                    ([EndStyle::RunOn, kept], &found[1]),
                ] {
                    let made = made(styles);
                    let named = matches!(
                        made,
                        Err(InsertError::RunOn { vertex, why: RunOnWhy::TakesOtherEnd, .. })
                            if vertex == at.vertex
                    );
                    assert!(named, "{what} {styles:?} {proofs:?}: {made:?}");
                }
            }
        }
    }
}

/// A side that narrows from 15.6 to 14.4 and steps out to 14.6 at 1 deep. Cut under the foot, the rule before goes on
/// to that step by itself where both ends have a wall, and still does beside an end that runs on, whose walls are taken
/// away first: a chamfer of 2.5 takes 45.875 at such an end and 45.3125 where it stops. The round of 2.5 beside a side
/// that widens to its step is refused by name there, never stopped short of it.
#[test]
fn the_rule_before_goes_on_to_its_wall_beside_an_end_that_runs_on() {
    use EndStyle::{AsBefore, RunOn, Square};
    let side: SideLine = vec![[-1.0, 15.6], [1.0, 14.4], [1.0, 14.6], [4.0, 14.6]];
    let b = wall(&side, &side);
    let ask = (false, 2.5);
    let mut wrong = Vec::new();
    for (styles, want) in [
        ([AsBefore, AsBefore], 91.75),
        ([RunOn, RunOn], 91.75),
        ([AsBefore, RunOn], 91.75),
        ([RunOn, AsBefore], 91.75),
        ([Square, RunOn], 91.1875),
        ([RunOn, Square], 91.1875),
    ] {
        let opts = at_ends(&b, ask, styles, WallFoot::CutUnder);
        for proofs in MODES {
            let what = format!("{styles:?} {proofs:?}");
            match blended(&b, &[TOP], ask, &opts, proofs) {
                Ok(made) => {
                    sound(&what, &made.done.body);
                    let took = vol(&b) - vol(&made.done.body);
                    if (took - want).abs() > 1e-7 {
                        wrong.push(format!("{what}: {took} for {want}"));
                    }
                    let on = told(&b, &made).map(|x| x.len());
                    if on != styles.map(|s| usize::from(s != Square)) {
                        wrong.push(format!("{what}: said {on:?}"));
                    }
                }
                Err(e) => wrong.push(format!("{what}: {e:?}")),
            }
        }
    }
    let side: SideLine = vec![[-1.0, 15.0], [1.0, 15.3], [1.0, 15.5], [4.0, 15.5]];
    let b = wall(&side, &side);
    let ask = (true, 2.5);
    for styles in [[AsBefore, RunOn], [RunOn, AsBefore]] {
        let opts = at_ends(&b, ask, styles, WallFoot::CutUnder);
        let got = blended(&b, &[TOP], ask, &opts, Proofs::Sample);
        let named = matches!(
            got,
            Err(InsertError::RunOn {
                why: RunOnWhy::NotCut,
                ..
            })
        );
        if !named {
            wrong.push(format!("round {styles:?}: {:?}", got.map(|_| ())));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Every ordered pair of styles with a run-on, over every ordered pair of four sides, at a size that fits on the front
/// and at one deeper than the part: the blend takes the sum of the two halves, each half that of the like blend, its
/// side and its style at both ends. Run on is refused only at a side that does not widen.
#[test]
fn the_halves_of_a_mixed_blend_add_up() {
    use EndStyle::{AsBefore, RunOn, Square};
    let instead: SideLine = vec![[-1.0, 15.0], [1.0, 15.0], [1.0, 14.0], [4.0, 14.0]];
    let sides = [square(), recess(5.0), stepped(), instead];
    let widens = [false, true, true, false];
    let run = |b: &Brep, ask, opts: &BlendOptions| {
        blended(b, &[TOP], ask, opts, Proofs::Sample).map(|m| vol(b) - vol(&m.done.body))
    };
    let mut wrong = Vec::new();
    let mut summed = 0;
    for d in [2.5, 3.1] {
        let ask = (false, d);
        let half = sides.each_ref().map(|side| {
            let b = wall(side, side);
            [AsBefore, Square, RunOn].map(|style| {
                let took = run(&b, ask, &styled(style, WallFoot::Stop));
                took.ok().map(|v| v / 2.0)
            })
        });
        for (i, near) in sides.iter().enumerate() {
            for (j, far) in sides.iter().enumerate() {
                let b = wall(near, far);
                for (p, q) in [(0, 2), (1, 2), (2, 0), (2, 1), (2, 2)] {
                    let styles = [p, q].map(|k| [AsBefore, Square, RunOn][k]);
                    let what = format!("{d} {i} {j} {styles:?}");
                    let opts = at_ends(&b, ask, styles, WallFoot::Stop);
                    let none = (p == 2 && !widens[i]) || (q == 2 && !widens[j]);
                    match (run(&b, ask, &opts), half[i][p].zip(half[j][q])) {
                        (
                            Err(InsertError::EndStyle {
                                why: EndAtWhy::NoChoice(NoChoice::EndsOnWall),
                                ..
                            }),
                            _,
                        ) if none => {}
                        (Ok(took), Some((x, y))) if !none => {
                            summed += 1;
                            if (took - x - y).abs() > 1e-6 {
                                wrong.push(format!("{what}: {took} for {}", x + y));
                            }
                        }
                        // (deeper than the part between two square sides: that like blend has no size)
                        (Ok(_), None) if d > 3.0 => {}
                        (got, half) => wrong.push(format!("{what}: {got:?} {half:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(summed >= 60, "{summed}");
}

/// A stretch of a side, from and to an `x`, and how far it stands ahead of the front.
type Stretch = ([f64; 2], f64);

/// A side of the opening whose stretches `at` of `x` stand that far ahead of its front (behind it below 0), and what a
/// blend of 2.5 leaves over those ahead where they hold it, for its two sections, chamfer and round.
fn stretched(at: &[Stretch]) -> (SideLine, [f64; 2]) {
    let mut line: SideLine = vec![[-1.0, 15.0]];
    let mut x = -1.0;
    for &([a, b], by) in at {
        if a > x {
            line.extend([[x, 15.0], [a, 15.0]]);
        }
        line.extend([[a, 15.0 - by], [b, 15.0 - by]]);
        x = b;
    }
    if x < 4.0 {
        line.extend([[x, 15.0], [4.0, 15.0]]);
    }
    line.dedup();
    let left = [false, true].map(|round| {
        let to = |x: f64| area((round, 2.5), x.min(2.5));
        at.iter()
            .map(|&([a, b], by)| by.max(0.0) * (to(b) - to(a)))
            .sum()
    });
    (line, left)
}

/// The sides [`each_end_goes_by_its_own_shape_beside_a_rib`] puts at either end, each with whether it holds a blend of 2.5.
fn far_sides() -> Vec<(&'static str, bool, SideLine, [f64; 2])> {
    let all: [(&str, bool, &[Stretch]); 8] = [
        ("plain", false, &[]),
        ("rib", true, &[([1.0, 1.6], 1.0)]),
        ("rib to past the contact", true, &[([1.0, 2.8], 1.0)]),
        (
            "piece, set back a little",
            false,
            &[([1.0, 1.6], 1.0), ([1.6, 4.0], -0.000_02)],
        ),
        (
            "piece, set back",
            false,
            &[([1.0, 1.6], 1.0), ([1.6, 4.0], -0.1)],
        ),
        (
            "rib, and a recess past it",
            true,
            &[([1.0, 1.4], 1.0), ([1.8, 4.0], -0.4)],
        ),
        ("notch", false, &[([1.0, 1.6], -0.5)]),
        ("recess", false, &[([1.0, 4.0], -0.3)]),
    ];
    let side = |(name, holds, at)| {
        let (line, left) = stretched(at);
        (name, holds, line, left)
    };
    all.map(side).to_vec()
}

/// A rib at one end of an edge holds a blend there and there alone: the other end is cut as its own shape asks (#4657),
/// by either rule that stops, for each pair of ends in both orders, with the sides' feet whole and split, and on
/// flat faces stored as splines.
#[test]
fn each_end_goes_by_its_own_shape_beside_a_rib() {
    let sides = far_sides();
    let mut wrong = Vec::new();
    for (i, near) in sides.iter().enumerate() {
        for (j, far) in sides.iter().enumerate() {
            if !near.1 && !far.1 {
                continue;
            }
            let whole = wall(&near.2, &far.2);
            // the foot at 1.6, in front of the front's line and, where it goes on behind that, on the line
            let parts = |side: &str| match side {
                "rib" => &[14.5][..],
                "piece, set back a little" | "piece, set back" => &[14.5, 15.0],
                _ => &[],
            };
            let split = foot_split(&whole, -1.0, parts(near.0));
            let split = foot_split(&split, 1.0, parts(far.0));
            let faces: Vec<_> = whole.faces().map(scx_brep::Face::id).collect();
            let nets = scx_bodyq::nurbs_twin_of(&whole, &faces).unwrap().body;
            for (kind, b) in [("whole", &whole), ("split", &split), ("nets", &nets)] {
                for round in [false, true] {
                    let ask = (round, 2.5);
                    let left: f64 = [near, far]
                        .iter()
                        .filter(|s| s.1)
                        .map(|s| s.3[usize::from(round)])
                        .sum();
                    let want = 30.0 * area(ask, 2.5) - left;
                    for style in [EndStyle::Square, EndStyle::AsBefore] {
                        for proofs in MODES {
                            // (the whole feet in both orders, by both rules and in both modes)
                            if kind != "whole"
                                && (i > j || style != EndStyle::Square || proofs != Proofs::Sample)
                            {
                                continue;
                            }
                            let what = format!(
                                "{} / {} {kind} {ask:?} {style:?} {proofs:?}",
                                near.0, far.0
                            );
                            let opts = styled(style, WallFoot::Stop);
                            match blended(b, &[TOP], ask, &opts, proofs) {
                                Ok(made) => {
                                    sound(&what, &made.done.body);
                                    let took = vol(b) - vol(&made.done.body);
                                    if (took - want).abs() > 1e-6 {
                                        wrong.push(format!("{what}: {took}, not {want}"));
                                    }
                                    if told(b, &made).iter().any(|x| !x.is_empty()) {
                                        wrong.push(format!("{what}: said to run past"));
                                    }
                                }
                                Err(e) => wrong.push(format!("{what}: {e:?}")),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Where a foot passes the front's line at a small angle, whether the run goes behind it is read from how far it goes,
/// not from the foot's direction: split where it passes, on a line or near an arc's tangent, it gives the same (#4657).
#[test]
fn a_foot_that_passes_the_fronts_line_slowly_gives_the_same_split() {
    let mut wrong = Vec::new();
    for d in [0.001, 0.004, 0.02] {
        let side: SideLine = vec![
            [-1.0, 15.0],
            [1.0, 15.0],
            [1.0, 14.0],
            [1.3, 14.0],
            [1.3, 15.0 - d],
            [2.1, 15.0 + d],
            [4.0, 15.0 + d],
        ];
        let whole = wall(&side, &side);
        let mut draft = whole.edit();
        for s in [-1.0, 1.0] {
            let id = edge_at(&whole, [1.7, s * 15.0, 45.0]);
            let EdgeShape::Curve { interval, .. } = whole.edge(id).unwrap().shape() else {
                panic!("no curve")
            };
            draft.split_edge(id, interval.mid()).unwrap();
        }
        let split = draft.finish(&Document::default()).unwrap().0;
        for (kind, b) in [("whole", &whole), ("split", &split)] {
            for ask in [(false, 2.5), (true, 2.5)] {
                let want = 30.0 * area(ask, 2.5);
                let opts = at_ends(b, ask, [EndStyle::Square; 2], WallFoot::Stop);
                for proofs in MODES {
                    let what = format!("{d} {kind} {ask:?} {proofs:?}");
                    match blended(b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(b) - vol(&made.done.body);
                            if (took - want).abs() > 1e-6 {
                                wrong.push(format!("{what}: {took}, not {want}"));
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

/// Two edges of one opening, its front's and its back's, in either order: a rib on one side and a piece with the side
/// set back behind it on the other, and each edge's each end has its own cut (#4657).
#[test]
fn two_edges_beside_a_rib_keep_their_ends_apart_in_either_order() {
    // (the rib is 1 to 1.4 in from either edge, the piece as well)
    let rib: SideLine = [[-1.0, 15.0], [0.6, 15.0], [0.6, 14.0], [1.0, 14.0]].to_vec();
    let on = |last: &[[f64; 2]]| [rib.as_slice(), last].concat();
    let ribs = on(&[
        [1.0, 15.0],
        [2.0, 15.0],
        [2.0, 14.0],
        [2.4, 14.0],
        [2.4, 15.0],
        [4.0, 15.0],
    ]);
    let pieces = on(&[
        [1.0, 15.1],
        [2.0, 15.1],
        [2.0, 14.0],
        [2.4, 14.0],
        [2.4, 15.0],
        [4.0, 15.0],
    ]);
    let back = [3.0, 0.0, 45.0];
    let mut wrong = Vec::new();
    for (near, far) in [(&ribs, &pieces), (&pieces, &ribs)] {
        let b = wall(near, far);
        for ask in [(false, 1.3), (true, 1.3)] {
            let held = area(ask, 1.0) - area(ask, 0.6);
            let want = 2.0 * (30.0 * area(ask, 1.3) - held);
            for picks in [[TOP, back], [back, TOP]] {
                for proofs in MODES {
                    let what = format!("{ask:?} {picks:?} {proofs:?}");
                    let opts = styled(EndStyle::Square, WallFoot::Stop);
                    match blended(&b, &picks, ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(&b) - vol(&made.done.body);
                            if (took - want).abs() > 1e-6 {
                                wrong.push(format!("{what}: {took}, not {want}"));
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

/// `b` without an upright cylinder of `r` about `(x, y)`, as high as the opening, its seam `seam` round from +X.
fn bored(b: &Brep, [x, y]: [f64; 2], r: f64, seam: f64) -> Brep {
    let to = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let at = frame([x, y, 15.0], [0.0, 0.0, 1.0], to);
    let bore = with(Proofs::Sample, |cx| {
        scx_make::cylinder(&at, mm(r), mm(30.0), cx)
    });
    cut(b, &bore.unwrap().body)
}

/// An arc that passes the front's line slowly, by less than the kernel's angle at the smallest `d`: whole, split where
/// it passes, and with its cylinder's seam there, the blend stops on the front (#4657).
#[test]
fn an_arc_that_passes_the_fronts_line_slowly_gives_the_same_split_or_seamed() {
    let piece: SideLine = vec![[-1.0, 15.0], [1.0, 15.0], [1.0, 14.0], [4.0, 14.0]];
    let mut wrong = Vec::new();
    for d in [0.000_1_f64, 0.001, 0.02] {
        // (the arc of 5 about `(2.5, 10 + d)` is on the line this far before its farthest point)
        let half = (25.0 - (5.0 - d) * (5.0 - d)).sqrt();
        let pass = fmath::atan2(5.0 - d, -half);
        let plain = wall(&piece, &piece);
        let both = |seam: f64| {
            let far = bored(&plain, [2.5, 10.0 + d], 5.0, seam);
            bored(&far, [2.5, -10.0 - d], 5.0, -seam)
        };
        let whole = both(-1.0);
        let mut draft = whole.edit();
        for s in [-1.0, 1.0] {
            let foot = whole.edges().find(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let arc = matches!(e.shape(), EdgeShape::Curve { curve, .. }
                    if !matches!(curve, scx_curve::Curve::Line(_)));
                arc && a.z == 45.0 && b.z == 45.0 && a.y * s > 0.0
            });
            let foot = foot.unwrap();
            let EdgeShape::Curve { curve, interval } = foot.shape() else {
                panic!("no curve")
            };
            // (the place on the line, by halving: the arc rises from its start at 1 to 2.5)
            let ahead = |t: f64| curve.point(t).x < 2.5 - half;
            let (mut a, mut b) = (interval.min(), interval.max());
            let first = ahead(a);
            for _ in 0..60 {
                let m = f64::midpoint(a, b);
                if ahead(m) == first {
                    a = m;
                } else {
                    b = m;
                }
            }
            draft.split_edge(foot.id(), a).unwrap();
        }
        let split = draft.finish(&Document::default()).unwrap().0;
        for (kind, b) in [
            ("whole", &whole),
            ("split", &split),
            ("seamed", &both(pass)),
        ] {
            for ask in [(false, 2.5), (true, 2.5)] {
                let want = 30.0 * area(ask, 2.5);
                for proofs in MODES {
                    let what = format!("{d} {kind} {ask:?} {proofs:?}");
                    let opts = styled(EndStyle::Square, WallFoot::Stop);
                    match blended(b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(b) - vol(&made.done.body);
                            if (took - want).abs() > 1e-5 {
                                wrong.push(format!("{what}: {took}, not {want}"));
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

/// A rib whose foot runs out into the front's line by a small round is a rib still, and holds the blend; the other end,
/// set back behind such a rib, is cut on the front (#4657).
#[test]
fn a_rib_that_runs_smoothly_into_its_wall_holds_the_blend() {
    // (1 to 1.6 in and 1 ahead, then a round of 0.5 down to the wall at 2.1)
    let foot: SideLine = vec![
        [-1.0, 15.0],
        [1.0, 15.0],
        [1.0, 14.0],
        [1.6, 14.0],
        [1.6, 14.5],
        [2.1, 14.5],
        [2.1, 15.0],
        [4.0, 15.0],
    ];
    let mut wrong = Vec::new();
    for both in [true, false] {
        let b = wall(&foot, &if both { foot.clone() } else { set_back(0.1) });
        // (what is left of the corner between the rib and the wall, bored out to the round)
        let mut b = bored(&b, [2.1, -14.5], 0.5, 1.0);
        if both {
            b = bored(&b, [2.1, 14.5], 0.5, -1.0);
        }
        for ask in [(false, 2.5), (true, 2.5)] {
            let n = 2000_u32;
            let by = core::f64::consts::FRAC_PI_2 / f64::from(n);
            let round: f64 = (0..n)
                .map(|i| {
                    let t = (f64::from(i) + 0.5) * by;
                    let x = 2.1 - 0.5 * fmath::sin(t);
                    height(ask, x) * 0.5 * (1.0 - fmath::cos(t)) * 0.5 * fmath::cos(t) * by
                })
                .sum();
            let rib = area(ask, 1.6) - area(ask, 1.0) + round;
            let want = 30.0 * area(ask, 2.5) - if both { 2.0 * rib } else { rib };
            for proofs in MODES {
                let what = format!("{both} {ask:?} {proofs:?}");
                let opts = styled(EndStyle::Square, WallFoot::Stop);
                match blended(&b, &[TOP], ask, &opts, proofs) {
                    Ok(made) => {
                        sound(&what, &made.done.body);
                        let took = vol(&b) - vol(&made.done.body);
                        if (took - want).abs() > 1e-5 {
                            wrong.push(format!("{what}: {took}, not {want}"));
                        }
                    }
                    Err(e) => wrong.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// In a recess closed at its back both ends of the edge are on one run of feet: a rib at the one and a piece set back
/// behind it at the other are still told apart, either way round, also where the rib stands past the edge's middle
/// (#4657).
#[test]
fn the_ends_of_an_edge_over_a_closed_recess_are_told_apart() {
    let side = |half: f64, by: f64, back: f64| -> SideLine {
        vec![
            [-1.0, half],
            [1.0, half],
            [1.0, half - by],
            [1.6, half - by],
            [1.6, half + back],
            [4.0, half + back],
        ]
    };
    let mut wrong = Vec::new();
    for (half, [rib, piece]) in [(15.0, [1.0, 1.0]), (2.7, [3.2, 1.5])] {
        let (holds, stops) = (side(half, rib, 0.0), side(half, piece, 0.1));
        for (near, far) in [(&holds, &stops), (&stops, &holds)] {
            let mut ring: SideLine = near.iter().map(|[x, y]| [*x, -y]).collect();
            ring.extend(far.iter().rev());
            let b = cut(
                &block([0.0, -80.0, 0.0], [8.0, 160.0, 60.0]),
                &extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0),
            );
            for ask in [(false, 2.5), (true, 2.5)] {
                let want = 2.0 * half * area(ask, 2.5) - rib * (area(ask, 1.6) - area(ask, 1.0));
                for proofs in MODES {
                    let what = format!("{half} {ask:?} {proofs:?}");
                    let opts = styled(EndStyle::AsBefore, WallFoot::Stop);
                    match blended(&b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(&b) - vol(&made.done.body);
                            if (took - want).abs() > 1e-6 {
                                wrong.push(format!("{what}: {took}, not {want}"));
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
