// Written for solidcorex. Apache-2.0.
//! Where a blend of one picked edge ends (rows `PF9234`, `PF7967`, `PF9308`, Brett D166 to D168):
//! square at the edge's end, whatever the next side does up to 10 degrees, or run on straight
//! along the edge's line where the caller asks for it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendEnd, BlendOptions, Blended, Chamfer, EdgeOverflow, EndAt, EndChoice, EndStyle,
    EndsNow, InsertError, NoChoice, OldRule, RollWhy, RunOnWhy, Size,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, polygon, union, vol, with_cx,
};

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> BlendOptions {
    BlendOptions {
        ends: EndStyle::Square,
        ..BlendOptions::default()
    }
}

/// How far back the plate goes: the arc of 30 that starts along the edge has come in by 0.58 there.
pub(crate) const FAR: f64 = 15.885_280_65;

/// The plate 20 high over x 0..10, y 0..`back`, its left side straight from y 0 to 10 and from
/// there turned in by `deg` degrees (out where negative), as an arc of 30 curving on inwards or straight.
pub(crate) fn plate(curved: bool, deg: f64, back: f64) -> Brep {
    let t = deg.to_radians();
    let to = [0.0, 10.0];
    let (side, far) = if curved {
        let c = [30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t)];
        let far = [c[0] - (900.0 - (back - c[1]) * (back - c[1])).sqrt(), back];
        let from = fmath::atan2(far[1] - c[1], far[0] - c[0]);
        (arc(c, 30.0, from, PI - t - from), far)
    } else {
        let far = [(back - 10.0) * fmath::tan(t), back];
        (line(far, to), far)
    };
    let outer = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, back]),
        line([10.0, back], far),
        side,
        line(to, [0.0, 0.0]),
    ];
    extrude_xy(outer, Vec::new(), 0.0, 20.0)
}

/// The box 10 x 15 x 20 whose upright edge at x 0, y 15 is rounded at 5 already: the edge picked
/// goes smoothly into the round's arc at y 10.
pub(crate) fn rounded_upright() -> Brep {
    let turn = core::f64::consts::FRAC_PI_2;
    let outer = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 15.0]),
        line([10.0, 15.0], [5.0, 15.0]),
        arc([5.0, 10.0], 5.0, turn, turn),
        line([0.0, 10.0], [0.0, 0.0]),
    ];
    extrude_xy(outer, Vec::new(), 0.0, 20.0)
}

/// The straight plate, its picked edge stored in two pieces that meet at y 10.
fn in_pieces() -> Brep {
    let outer = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, FAR]),
        line([10.0, FAR], [0.0, FAR]),
        line([0.0, FAR], [0.0, 0.0]),
    ];
    let b = extrude_xy(outer, Vec::new(), 0.0, 20.0);
    let e = edge_at(&b, [0.0, 5.0, 20.0]);
    let edge = b.edge(e).unwrap();
    let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
        unreachable!()
    };
    // a line's parameter runs evenly
    let from = edge.start().point().y;
    let share = (10.0 - from) / (edge.end().point().y - from);
    let t = interval.min() + share * (interval.max() - interval.min());
    with_cx(|cx| scx_local::split_edge(&b, e, t, cx))
        .unwrap()
        .done
        .body
}

/// `size` taken off the edge at x 0, z 20 of `b`, a round or an equal chamfer.
pub(crate) fn blended(
    b: &Brep,
    (round, size): (bool, f64),
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = asked(b, round, size);
    with_settings(proofs, |cx| scx_blend::blend_with(b, &[ask], opts, cx))
}

/// Sizes to ask for, each a round's (`true`) or an equal chamfer's.
type Asks = Vec<(bool, f64)>;

pub(crate) fn asked(b: &Brep, round: bool, size: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge_at(b, [0.0, 5.0, 20.0])],
        size: if round {
            Size::Radius(mm(size))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(size)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

pub(crate) fn with_settings<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The section a round of `r` takes from a corner whose top is 10 wide: the ball in the corner where it
/// fits; wider, the ball on the wall and on the top's far edge (`keep`), or the ball in the corner less
/// what of its section lies past the far edge.
fn round_section(r: f64, keep: bool) -> f64 {
    if r <= 10.0 {
        return (1.0 - core::f64::consts::FRAC_PI_4) * r * r;
    }
    // the ball's centre stands `r` in from the wall and `off` past the far edge; under the arc, over x from
    // the wall to that edge, the circle's height over its centre's level
    let off = r - 10.0;
    let level = if keep { (r * r - off * off).sqrt() } else { r };
    // the integral of sqrt(r^2 - u^2) over u from `off` to `r`
    let under = 0.5
        * (r * r * (core::f64::consts::FRAC_PI_2 - fmath::asin(off / r))
            - off * (r * r - off * off).sqrt());
    10.0 * level - under
}

/// A round wider than the top beside a side turned in by 5 degrees stops square whether it is asked to roll
/// past the top's far edge or to keep it, from just past the top's width on, on planes and on nets, and with
/// the nets' promotion to planes off as with it on (the old run-on took 410.946156 at 11 for 259.516519 on
/// planes). On nets that are not promoted, the round asked to roll past is refused by name.
#[test]
fn a_round_wider_than_its_top_stops_square_beside_a_side_turned_in() {
    let mut wrong = Vec::new();
    for (name, b) in [
        ("arc", plate(true, 5.0, FAR)),
        ("straight", plate(false, 5.0, FAR)),
        // tighter than the ball: a route of its own, which rolls past every far edge
        ("rounded upright", rounded_upright()),
    ] {
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (on, x, off) in [
            ("planes", &b, false),
            ("nets", &nets, false),
            ("nets not promoted", &nets, true),
        ] {
            for (r, keep) in [10.001, 11.0, 18.0]
                .into_iter()
                .flat_map(|r| [(r, false), (r, true)])
            {
                let case = format!("{name}, {on}, {r}, keep {keep}");
                let opts = BlendOptions {
                    edge_overflow: if keep {
                        EdgeOverflow::KeepEdges
                    } else {
                        EdgeOverflow::RollPast
                    },
                    ..stopping()
                };
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(Proofs::Sample)
                    .with_geometry_promotion_disabled(off);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = match scx_blend::blend_with(x, &[asked(x, true, r)], &opts, cx) {
                    Ok(made) => made.done.body,
                    Err(InsertError::Unrolled { .. }) if off && !keep => continue,
                    Err(e) => {
                        wrong.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                let (took, want) = (vol(x) - vol(&made), 10.0 * round_section(r, keep));
                let clean = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
                if (took - want).abs() > 1e-5 || !clean.is_clean() {
                    wrong.push(format!("{case}: took {took}, want {want}, {clean:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A round asked to stop square and to keep its top's far edge does not roll past that edge: where the edge
/// runs at a slant, so that no one round ends on it, it is refused naming the edge. Asked to roll past, it does.
#[test]
fn a_stop_that_cannot_keep_a_slanted_far_edge_is_refused_by_name() {
    let turn = core::f64::consts::FRAC_PI_2;
    let outer = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [9.0, 15.0]),
        line([9.0, 15.0], [5.0, 15.0]),
        arc([5.0, 10.0], 5.0, turn, turn),
        line([0.0, 10.0], [0.0, 0.0]),
    ];
    let b = extrude_xy(outer, Vec::new(), 0.0, 20.0);
    let far = edge_at(&b, [9.5, 7.5, 20.0]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let got = blended(&b, (true, 11.0), &stopping(), proofs).map(|m| vol(&m.done.body));
        assert!(
            matches!(&got, Err(InsertError::Unrolled { why: RollWhy::FarEdge { edge }, .. }) if *edge == far),
            "{proofs:?}: {got:?}"
        );
        let past = BlendOptions {
            edge_overflow: EdgeOverflow::RollPast,
            ..stopping()
        };
        let made = blended(&b, (true, 11.0), &past, proofs).unwrap();
        // the round's section from the pick to the far side, which stands at `10 - y / 15`
        let to = |x: f64| 11.0 * x - integral(|t| (121.0 - (11.0 - t) * (11.0 - t)).sqrt(), 0.0, x);
        let want = integral(|y| to(10.0 - y / 15.0), 0.0, 10.0);
        let took = vol(&b) - vol(&made.done.body);
        assert!(
            (took - want).abs() < 1e-5,
            "{proofs:?}: took {took}, want {want}"
        );
    }
}

/// Picked with another edge a round keeps its far edge as alone (PF7336), one asked to stop square too, and
/// then nothing is said.
#[test]
fn a_stop_picked_with_another_edge_keeps_its_far_edge() {
    let b = rounded_upright();
    let wide = asked(&b, true, 11.0);
    let far = edge_at(&b, [10.0, 7.5, 0.0]);
    let asks = [
        wide.clone(),
        BlendAsk {
            edges: vec![far],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let made = |opts: &BlendOptions| {
            with_settings(proofs, |cx| scx_blend::blend_with(&b, &asks, opts, cx)).unwrap()
        };
        let past = |m: &Blended| -> Vec<Entity> {
            let said = m.done.report.warnings.iter();
            said.filter(|w| {
                matches!(
                    w.kind,
                    WarningKind::PickNotHonoured {
                        why: NotHonoured::EdgeRolledPast
                    }
                )
            })
            .map(|w| w.entity)
            .collect()
        };
        let stopped = made(&stopping());
        let took = vol(&b) - vol(&stopped.done.body);
        let want = 10.0 * round_section(11.0, true) + 15.0 * (1.0 - PI / 4.0);
        assert!(
            (took - want).abs() < 1e-5,
            "{proofs:?}: took {took}, want {want}"
        );
        assert_eq!(past(&stopped), [], "{proofs:?}");
    }
}

/// Brett D166: asked to stop, a blend stops square at the end of the edge picked, whatever the next side does up
/// to 10 degrees: turned in or out as an arc or straight, exactly smooth, or the same edge stored in pieces.
/// What it takes is its section times the edge's length of 10.
#[test]
fn a_blend_stops_square_at_the_end_of_the_edge_picked() {
    let (c, r) = (false, true);
    let cases: Vec<(&str, Brep, Asks)> = vec![
        (
            "arc in 5",
            plate(true, 5.0, FAR),
            vec![(c, 5.0), (c, 10.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "straight in 5",
            plate(false, 5.0, FAR),
            vec![(c, 5.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "smooth arc",
            plate(true, 0.0, FAR),
            vec![(c, 5.0), (c, 10.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "two pieces",
            in_pieces(),
            vec![(c, 5.0), (c, 10.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "arc in 0.1",
            plate(true, 0.1, FAR),
            vec![(c, 5.0), (r, 5.0)],
        ),
        (
            "arc out 5",
            plate(true, -5.0, FAR),
            vec![(c, 5.0), (r, 5.0)],
        ),
        ("straight in 10", plate(false, 10.0, 60.0), vec![(c, 2.0)]),
        (
            "rounded upright",
            rounded_upright(),
            vec![(c, 2.0), (r, 2.0)],
        ),
    ];
    for (name, b, asks) in &cases {
        let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for &(round, d) in asks {
            for (on, x) in [("planes", b), ("nets", &nets)] {
                for keep in [true, false] {
                    if !keep && (!round || d <= 10.0) {
                        continue;
                    }
                    let opts = BlendOptions {
                        edge_overflow: if keep {
                            EdgeOverflow::KeepEdges
                        } else {
                            EdgeOverflow::RollPast
                        },
                        ..stopping()
                    };
                    let section = if round {
                        round_section(d, keep)
                    } else {
                        0.5 * d * d
                    };
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let case = format!("{name}, {round} {d}, {on}, keep {keep}, {proofs:?}");
                        let made = blended(x, (round, d), &opts, proofs)
                            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        let took = vol(x) - vol(&made.done.body);
                        let off = (took - 10.0 * section).abs();
                        assert!(off < 1e-5, "{case}: took {took}, want {}", 10.0 * section);
                        let full = with_settings(proofs, |cx| {
                            scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
                        });
                        assert!(full.unwrap().is_clean(), "{case}");
                    }
                }
            }
        }
    }
}

/// Past 10 degrees the blend ends on the next side's plane, and goes past the pick there: chamfer 2 beside a
/// side turned in by 10.1 takes its section times 10 and, past the end, the triangle that side cuts away as it
/// comes in, `d^3 / (6 tan t)`.
#[test]
fn a_side_turned_in_past_ten_degrees_ends_the_blend_on_its_plane() {
    let b = plate(false, 10.1, 60.0);
    let want = 20.0 + 8.0 / (6.0 * fmath::tan(10.1_f64.to_radians()));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let made = blended(&b, (false, 2.0), &stopping(), proofs).unwrap();
        let took = vol(&b) - vol(&made.done.body);
        assert!(
            (took - want).abs() < 1e-6,
            "{proofs:?}: took {took}, want {want}"
        );
    }
}

fn ends_of(b: &Brep, (round, size): (bool, f64), opts: &BlendOptions) -> Vec<BlendEnd> {
    let ask = asked(b, round, size);
    with_settings(Proofs::Prove, |cx| {
        scx_blend::blend_ends(b, &[ask], opts, cx)
    })
    .unwrap()
}

/// The one end of the picked edge at y 10.
fn far_end(b: &Brep, ask: (bool, f64), opts: &BlendOptions) -> BlendEnd {
    let ends = ends_of(b, ask, opts);
    assert_eq!(ends.len(), 2);
    let [end] = <[BlendEnd; 1]>::try_from(
        ends.into_iter()
            .filter(|x| (x.point.y - 10.0).abs() < 1e-9)
            .collect::<Vec<_>>(),
    )
    .unwrap();
    assert!((end.direction.y - 1.0).abs() < 1e-9);
    end
}

fn past() -> BlendOptions {
    BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..stopping()
    }
}

/// What the ends say: up to 10 degrees, that angle itself included, in and out, the end is square and may
/// run on; past it the end is on the next side's plane, with a choice where the side turns out only. The
/// other end, a box corner, has none. Exact faces and nets answer alike.
#[test]
fn an_end_says_where_it_stops_and_whether_it_may_run_on() {
    let one = stopping();
    for (curved, deg, square, offered) in [
        (true, 5.0, true, true),
        (true, 0.0, true, true),
        (true, -5.0, true, true),
        (false, 10.0 - 1e-6, true, true),
        (false, 10.0, true, true),
        (false, -10.0, true, true),
        (false, 10.0 + 1e-6, false, false),
        (false, -10.0 - 1e-6, false, true),
        (false, -30.0, false, true),
    ] {
        let b = plate(curved, deg, FAR);
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for x in [&b, &nets] {
            let end = far_end(x, (false, 2.0), &one);
            let case = format!("{curved} {deg}: {end:?}");
            assert_eq!(end.default == EndsNow::Square, square, "{case}");
            assert_eq!(end.choice == EndChoice::Offered, offered, "{case}");
            if !offered {
                assert_eq!(end.choice, EndChoice::None(NoChoice::EndsOnFace), "{case}");
            }
            let near = ends_of(x, (false, 2.0), &one);
            let near = near.iter().find(|x| x.point.y.abs() < 1e-9).unwrap();
            assert_eq!(near.choice, EndChoice::None(NoChoice::EndsOnFace), "{case}");
            assert!(matches!(near.default, EndsNow::OnFace { .. }), "{case}");
        }
    }
    assert_eq!(
        far_end(&in_pieces(), (false, 5.0), &one).default,
        EndsNow::Square
    );
}

/// What the rule before D166 did at each end of the table, for the size and options asked: the volumes it
/// took on main at ab25196efe beside those of the two styles. A round wider than the top stopped square, but
/// beside an arc where it was asked to roll past the far edge.
#[test]
fn the_old_rule_is_read_for_the_size_and_the_options_asked() {
    let (keep, past) = (stopping(), past());
    let square = OldRule::Is(EndStyle::Square);
    let on = OldRule::Is(EndStyle::RunOn);
    let (c, r) = (false, true);
    for (name, b, ask, opts, want) in [
        ("arc in", plate(true, 5.0, FAR), (c, 5.0), &keep, on),
        ("arc in", plate(true, 5.0, FAR), (r, 5.0), &keep, on),
        ("arc in", plate(true, 5.0, FAR), (r, 11.0), &past, on),
        ("arc in", plate(true, 5.0, FAR), (r, 11.0), &keep, square),
        ("smooth arc", plate(true, 0.0, FAR), (c, 5.0), &keep, on),
        (
            "smooth arc",
            plate(true, 0.0, FAR),
            (r, 11.0),
            &keep,
            square,
        ),
        ("arc in 0.1", plate(true, 0.1, FAR), (c, 5.0), &keep, on),
        ("arc out", plate(true, -5.0, FAR), (c, 5.0), &keep, square),
        (
            "straight in",
            plate(false, 5.0, FAR),
            (c, 5.0),
            &keep,
            square,
        ),
        (
            "straight in",
            plate(false, 5.0, FAR),
            (r, 11.0),
            &past,
            square,
        ),
        (
            "straight in",
            plate(false, 5.0, FAR),
            (r, 11.0),
            &keep,
            square,
        ),
        ("two pieces", in_pieces(), (c, 5.0), &keep, square),
        ("rounded upright", rounded_upright(), (c, 2.0), &keep, on),
        ("rounded upright", rounded_upright(), (r, 2.0), &keep, on),
    ] {
        let end = far_end(&b, ask, opts);
        assert_eq!(end.old_rule, want, "{name} {ask:?}");
    }
}

/// A style that can't be taken is refused before anything is built, naming the end.
#[test]
fn an_end_style_that_cannot_be_taken_is_refused() {
    let b = plate(true, 5.0, FAR);
    let edge = edge_at(&b, [0.0, 5.0, 20.0]);
    let other = edge_at(&b, [5.0, 0.0, 20.0]);
    let ends = ends_of(&b, (false, 2.0), &stopping());
    let at = |y: f64| {
        ends.iter()
            .find(|x| (x.point.y - y).abs() < 1e-9)
            .unwrap()
            .vertex
    };
    let run_on = |edge, vertex| EndAt {
        edge,
        vertex,
        style: EndStyle::RunOn,
    };
    for (picks, code) in [
        (vec![run_on(edge, at(10.0)); 2], "blend_end_at_twice"),
        (vec![run_on(other, at(0.0))], "blend_end_at_not_picked"),
        (vec![run_on(edge, at(0.0))], "blend_end_at_no_choice"),
        (
            vec![run_on(
                edge,
                b.edge(other)
                    .unwrap()
                    .ends()
                    .into_iter()
                    .find(|&v| v != at(0.0))
                    .unwrap(),
            )],
            "blend_end_at_not_an_end",
        ),
    ] {
        let opts = BlendOptions {
            end_at: picks,
            ..stopping()
        };
        match blended(&b, (false, 2.0), &opts, Proofs::Prove) {
            Err(InsertError::EndStyle { why, .. }) => assert_eq!(why.code(), code),
            other => panic!("{code}: {other:?}"),
        }
    }
}

/// Every blend gives back how each of its ends was built, for the caller to save.
#[test]
fn a_blend_gives_the_record_of_its_ends() {
    let b = plate(true, 5.0, FAR);
    let made = blended(&b, (false, 2.0), &stopping(), Proofs::Prove).unwrap();
    assert_eq!(made.ends.len(), 2);
    for x in &made.ends {
        assert_eq!(x.style, EndStyle::Square);
        assert!(!x.made.is_empty());
        assert!(x.made.iter().all(|&f| made.done.body.face(f).is_some()));
    }
}

/// `∫ f` from `a` to `b`, composite Gauss-Legendre of five points on 200 panels, even in the root of the
/// distance from `a`: smooth there for what goes as a power of a half.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let nodes = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let half = 0.5 / 200.0;
    let mut sum = 0.0;
    for k in 0..200 {
        let mid = (2.0 * f64::from(k) + 1.0) * half;
        for (x, w) in nodes {
            let u = mid + half * x;
            sum += w * half * f(a + (b - a) * u * u) * 2.0 * u * (b - a);
        }
    }
    sum
}

/// What a blend's section takes at a place past the end where the side stands at `x`, the top 10 wide: within
/// the old section, the part of it inside the side; past its plane, a round's ledge level with its contact on
/// the wall, or the chamfer's plane carried on.
fn section_beside(x: f64, (round, d): (bool, f64), keep: bool) -> f64 {
    let wide = d.min(10.0);
    if !round {
        return if x < wide {
            0.5 * (d - x) * (d - x) - 0.5 * (d - wide) * (d - wide)
        } else {
            0.0
        };
    }
    let level = if d > 10.0 && keep {
        (d * d - (d - 10.0) * (d - 10.0)).sqrt()
    } else {
        d
    };
    let under = |u: f64| 0.5 * (u * (d * d - u * u).max(0.0).sqrt() + d * d * fmath::asin(u / d));
    let from = x.max(0.0);
    if from >= wide {
        return 0.0;
    }
    level * (wide - from) - (under(d - from) - under(d - wide)) + level * (-x).max(0.0)
}

/// Where a plate's side stands at a place along the picked edge's line.
type Side = Box<dyn Fn(f64) -> f64>;

fn on() -> BlendOptions {
    BlendOptions {
        ends: EndStyle::RunOn,
        ..stopping()
    }
}

/// Brett D166 and D168: asked to run on, a blend's section goes straight on along the edge's line until the
/// plate ends. What it takes is the section times the edge's length of 10 and the integral of what of the section
/// the side leaves past the end.
#[test]
fn a_blend_asked_to_run_on_goes_straight_on_to_the_end_of_the_part() {
    let (c, r) = (false, true);
    // where an arc of 30 leaves the edge's line and where it crosses it again
    let arc_side = |deg: f64| {
        move |y: f64| {
            let t = deg.to_radians();
            let (cx, cy) = (30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t));
            cx - (900.0 - (y - cy) * (y - cy)).sqrt()
        }
    };
    let flat_side = |deg: f64| move |y: f64| (y - 10.0) * fmath::tan(deg.to_radians());
    let back_in = 10.0 + 60.0 * fmath::sin(5.0_f64.to_radians());
    let cases: Vec<(&str, Brep, Side, Vec<f64>, Asks)> = vec![
        (
            "arc in 5",
            plate(true, 5.0, FAR),
            Box::new(arc_side(5.0)),
            vec![10.0, FAR],
            vec![(c, 5.0), (c, 10.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "straight in 5",
            plate(false, 5.0, FAR),
            Box::new(flat_side(5.0)),
            vec![10.0, FAR],
            vec![(c, 5.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "smooth arc",
            plate(true, 0.0, FAR),
            Box::new(arc_side(0.0)),
            vec![10.0, FAR],
            vec![(c, 5.0), (c, 10.0), (r, 5.0), (r, 11.0)],
        ),
        (
            "two pieces",
            in_pieces(),
            Box::new(|_| 0.0),
            vec![10.0, FAR],
            vec![(c, 5.0), (r, 5.0)],
        ),
        (
            "arc in 0.1",
            plate(true, 0.1, FAR),
            Box::new(arc_side(0.1)),
            vec![10.0, FAR],
            vec![(c, 5.0)],
        ),
        (
            "arc out 5",
            plate(true, -5.0, FAR),
            Box::new(arc_side(-5.0)),
            vec![10.0, back_in, FAR],
            vec![(c, 5.0), (r, 5.0)],
        ),
        (
            "straight out 5",
            plate(false, -5.0, 60.0),
            Box::new(flat_side(-5.0)),
            vec![10.0, 60.0],
            vec![(c, 5.0), (r, 5.0)],
        ),
        (
            "straight out 30",
            plate(false, -30.0, 20.0),
            Box::new(flat_side(-30.0)),
            vec![10.0, 20.0],
            vec![(c, 5.0), (r, 5.0)],
        ),
    ];
    let mut wrong = Vec::new();
    for (name, b, side, stations, asks) in &cases {
        let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for &(round, d) in asks {
            for keep in [true, false] {
                if !keep && (!round || d <= 10.0) {
                    continue;
                }
                let past: f64 = stations
                    .windows(2)
                    .map(|w| integral(|y| section_beside(side(y), (round, d), keep), w[0], w[1]))
                    .sum();
                let want = 10.0 * section_beside(0.0, (round, d), keep) + past;
                let opts = BlendOptions {
                    edge_overflow: if keep {
                        EdgeOverflow::KeepEdges
                    } else {
                        EdgeOverflow::RollPast
                    },
                    ..on()
                };
                for (form, x) in [("planes", b), ("nets", &nets)] {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let case = format!(
                            "{name}, {round} {d}, {form}, keep {keep}, {proofs:?}, want {want}"
                        );
                        let made = match blended(x, (round, d), &opts, proofs) {
                            Ok(made) => made,
                            Err(e) => {
                                wrong.push(format!("{case}: {e:?}"));
                                continue;
                            }
                        };
                        let took = vol(x) - vol(&made.done.body);
                        if (took - want).abs() > 1e-5 {
                            wrong.push(format!("{case}: took {took}"));
                        }
                        let full = with_settings(proofs, |cx| {
                            scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
                        });
                        if !full.unwrap().is_clean() {
                            wrong.push(format!("{case}: not clean"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A body, its picked edge, the side beside it and the stations between which it runs.
type Row = (&'static str, Brep, [f64; 3], Side, Vec<f64>);

/// A chamfer of two distances runs on as an equal one does: beside a square corner it takes, at every place
/// along the edge, the equal chamfer's section times the ratio of the distance down the wall to the one along
/// the top, past the side's plane too, where the chamfer's plane goes on. Asked as two distances from either
/// face, as a distance and an angle, and as offsets, which are the same chamfer there; filled inside, too. The
/// steep one stays over the plate's bottom, past which the run-on is refused.
#[test]
fn a_chamfer_of_two_distances_runs_on_by_its_own_section() {
    let arc_side = |deg: f64| {
        move |y: f64| {
            let t = deg.to_radians();
            let (cx, cy) = (30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t));
            cx - (900.0 - (y - cy) * (y - cy)).sqrt()
        }
    };
    let flat_side = |deg: f64| move |y: f64| (y - 10.0) * fmath::tan(deg.to_radians());
    let back_in = 10.0 + 60.0 * fmath::sin(5.0_f64.to_radians());
    let rows: Vec<Row> = vec![
        (
            "arc in 5",
            plate(true, 5.0, FAR),
            [0.0, 5.0, 20.0],
            Box::new(arc_side(5.0)),
            vec![10.0, FAR],
        ),
        (
            "arc out 5",
            plate(true, -5.0, FAR),
            [0.0, 5.0, 20.0],
            Box::new(arc_side(-5.0)),
            vec![10.0, back_in, FAR],
        ),
        (
            "straight out 5",
            plate(false, -5.0, 30.0),
            [0.0, 5.0, 20.0],
            Box::new(flat_side(-5.0)),
            vec![10.0, 30.0],
        ),
        (
            "inside, straight in 5",
            corner(false, 5.0, 60.0),
            [0.0, 5.0, 0.0],
            Box::new(flat_side(5.0)),
            vec![10.0, 10.0 + 4.0 / fmath::tan(5.0_f64.to_radians())],
        ),
    ];
    let mut wrong = Vec::new();
    for (name, b, at, side, stations) in &rows {
        let e = edge_at(b, *at);
        let level = |f: scx_brep::FaceId| {
            matches!(b.face(f).unwrap().surface(), Surface::Plane(p)
                if p.frame().z().as_vec().z.abs() > 0.5)
        };
        let faces: Vec<_> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
        let top = *faces.iter().find(|f| level(**f)).unwrap();
        let wall = *faces.iter().find(|f| !level(**f)).unwrap();
        let flat = 4.0;
        let past: f64 = stations
            .windows(2)
            .map(|w| integral(|y| section_beside(side(y), (false, flat), true), w[0], w[1]))
            .sum();
        let equal = 10.0 * section_beside(0.0, (false, flat), true) + past;
        for k in [0.25, 1.0, 3.0] {
            let tall = k * flat;
            let asked = [
                Chamfer::Distances {
                    first: mm(flat),
                    second: mm(tall),
                    along: top,
                },
                Chamfer::Distances {
                    first: mm(tall),
                    second: mm(flat),
                    along: wall,
                },
                Chamfer::DistanceAngle {
                    distance: mm(flat),
                    angle: fmath::atan2(tall, flat),
                    along: top,
                },
                // the point whose feet are the rails stands as far off a face as the other foot is back
                Chamfer::Offsets {
                    first: mm(tall),
                    second: mm(flat),
                    along: top,
                },
            ];
            for size in asked {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("{name}, {size:?}, {proofs:?}, want {}", k * equal);
                    let ask = BlendAsk {
                        edges: vec![e],
                        size: Size::Chamfer(size),
                        section: Section::Chord,
                    };
                    let made =
                        with_settings(proofs, |cx| scx_blend::blend_with(b, &[ask], &on(), cx));
                    match made {
                        Ok(made) => {
                            let moved = (vol(&made.done.body) - vol(b)).abs();
                            if (moved - k * equal).abs() > 1e-5 {
                                wrong.push(format!("{case}: moved {moved}"));
                            }
                            if !clean(&made.done.body, proofs) {
                                wrong.push(format!("{case}: not clean"));
                            }
                        }
                        Err(e) => wrong.push(format!("{case}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The integral above against the design's figures, worked out apart from it.
#[test]
fn the_run_on_table_s_integral_gives_the_hand_figures() {
    let past = |deg: f64, ask, keep| {
        let t = deg.to_radians();
        let (cx, cy) = (30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t));
        let side = move |y: f64| cx - (900.0 - (y - cy) * (y - cy)).sqrt();
        10.0 * section_beside(0.0, ask, keep)
            + integral(|y| section_beside(side(y), ask, keep), 10.0, FAR)
    };
    for (got, want) in [
        (past(5.0, (false, 5.0), true), 186.073),
        (past(5.0, (false, 10.0), true), 768.357),
        (past(5.0, (true, 5.0), true), 76.265),
        (past(5.0, (true, 11.0), true), 382.315),
        (past(5.0, (true, 11.0), false), 389.428),
        (past(0.0, (true, 11.0), true), 394.560),
        (past(-5.0, (false, 5.0), true), 200.473),
        (past(-5.0, (true, 5.0), true), 87.122),
    ] {
        assert!((got - want).abs() < 2.5e-3, "{got}, want {want}");
    }
}

/// On a box both ends of an edge run out of the part: asked to run on, the blend is the same and says that
/// nothing changed. Beside an end with a choice, one without is not named.
#[test]
fn a_run_on_that_changes_nothing_says_so() {
    let says = |b: &Brep| {
        let made = blended(b, (false, 2.0), &on(), Proofs::Prove).unwrap();
        let took = vol(b) - vol(&made.done.body);
        let said = made
            .done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::RunOnChangedNothing));
        (took, said)
    };
    let whole = extrude_xy(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 10.0]),
            line([10.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    );
    let (took, said) = says(&whole);
    assert!((took - 20.0).abs() < 1e-9 && said, "{took} {said}");
    assert!(!says(&plate(true, 5.0, FAR)).1);
}

/// What a chamfer of 5 run on takes of the plate whose side turns in by 5 degrees from y 10, from `a` to `b`.
fn turned_in(a: f64, b: f64) -> f64 {
    let side = |y: f64| (y - 10.0) * fmath::tan(5.0_f64.to_radians());
    integral(|y| section_beside(side(y), (false, 5.0), true), a, b)
}

/// A run-on takes the stock it starts in: a slot right through the section ends it, though both sides join
/// below; a slot through a part of the section is passed beside.
#[test]
fn a_run_on_ends_at_a_gap_across_its_whole_section() {
    let plate = plate(false, 5.0, 60.0);
    let through = cut(&plate, &block([-1.0, 20.0, 10.0], [12.0, 4.0, 11.0]));
    let partly = cut(&plate, &block([-1.0, 20.0, 10.0], [3.0, 4.0, 11.0]));
    for (name, b, want) in [
        ("through", through, 125.0 + turned_in(10.0, 20.0)),
        (
            "partly",
            partly,
            125.0 + turned_in(10.0, 20.0) + 4.0 * 4.5 + turned_in(24.0, 60.0),
        ),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = blended(&b, (false, 5.0), &on(), proofs).unwrap();
            let took = vol(&b) - vol(&made.done.body);
            assert!(
                (took - want).abs() < 1e-6,
                "{name}: took {took}, want {want}"
            );
            let full = with_settings(proofs, |cx| {
                scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
            });
            assert!(full.unwrap().is_clean(), "{name}");
        }
    }
}

/// A boss that stands on the run is never cut in silence, nor is a rib behind a gap where the side goes out.
#[test]
fn a_run_on_into_a_boss_or_a_second_rib_is_refused_by_name() {
    let boss = union(
        &plate(false, 5.0, 60.0),
        &block([1.0, 20.0, 20.0], [8.0, 4.0, 5.0]),
    );
    let rib = cut(
        &plate(false, -5.0, 60.0),
        &block([-2.0, 40.0, 10.0], [1.0, 21.0, 11.0]),
    );
    for (b, ask, want) in [
        (boss, (false, 5.0), RunOnWhy::MeetsWall),
        (rib, (true, 5.0), RunOnWhy::NoOuterSide),
    ] {
        match blended(&b, ask, &on(), Proofs::Prove) {
            Err(InsertError::RunOn { why, .. }) => assert_eq!(why, want),
            other => panic!("{want:?}: {:?}", other.map(|m| vol(&b) - vol(&m.done.body))),
        }
    }
}

/// Two run-ons that cross take the same whichever is picked first: a plate 20 x 30 whose left and back sides
/// turn in by 5 degrees half way and meet. Each place loses the deeper of the two chamfers of 5.
#[test]
fn two_run_ons_that_cross_do_not_depend_on_their_order() {
    let t = fmath::tan(5.0_f64.to_radians());
    // the left side stands at (y - 10) t, the back one at 30 - (10 - x) t
    let y = (30.0 - 10.0 * t - 10.0 * t * t) / (1.0 - t * t);
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 30.0],
            [10.0, 30.0],
            [(y - 10.0) * t, y],
            [0.0, 10.0],
        ]),
        Vec::new(),
        0.0,
        20.0,
    );
    let row = |y: f64| {
        let back = (y - 25.0).max(0.0);
        let from = ((y - 10.0) * t).max(0.0).max(10.0 - (30.0 - y) / t);
        if from < 5.0 - back {
            0.5 * ((5.0 - from) * (5.0 - from) - back * back) + back * (15.0 + back)
        } else {
            back * (20.0 - from)
        }
    };
    let ridge = 30.0 - 10.0 / (1.0 + 1.0 / t);
    let mut at = [0.0, 10.0, 25.0, y, ridge, 30.0];
    at.sort_by(f64::total_cmp);
    let want: f64 = at.windows(2).map(|w| integral(row, w[0], w[1])).sum();
    let picks = [
        edge_at(&b, [0.0, 5.0, 20.0]),
        edge_at(&b, [15.0, 30.0, 20.0]),
    ];
    let mut took = Vec::new();
    for edges in [picks, [picks[1], picks[0]]] {
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
            section: Section::Chord,
        };
        let made = with_settings(Proofs::Prove, |cx| {
            scx_blend::blend_with(&b, &[ask], &on(), cx)
        })
        .unwrap();
        let full = with_settings(Proofs::Prove, |cx| {
            scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
        });
        assert!(full.unwrap().is_clean());
        took.push(vol(&b) - vol(&made.done.body));
    }
    assert!((took[0] - want).abs() < 1e-5, "took {took:?}, want {want}");
    assert!((took[0] - took[1]).abs() < 1e-9, "{took:?}");
}

/// A design saved before ends had a style asks for what the old rule did at each end, and gets the body it was
/// saved with: on the box with a rounded upright chamfer 2 took 24.559763 and round 2 took 10.169016 on main at
/// 0e7e87b547. The box's side past the pick stands at `5 - sqrt(25 - (y - 10)^2)`, past the section from y 14.
#[test]
fn a_saved_blend_asked_as_before_keeps_its_body() {
    let b = rounded_upright();
    let side = |y: f64| 5.0 - (25.0 - (y - 10.0) * (y - 10.0)).sqrt();
    for (ask, main) in [((false, 2.0), 24.559_763), ((true, 2.0), 10.169_016)] {
        let end_at = ends_of(&b, ask, &stopping())
            .into_iter()
            .filter(|x| x.choice == EndChoice::Offered)
            .map(|x| {
                let OldRule::Is(style) = x.old_rule else {
                    panic!("{x:?}")
                };
                EndAt {
                    edge: x.edge,
                    vertex: x.vertex,
                    style,
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(end_at.len(), 1);
        let opts = BlendOptions {
            end_at,
            ..stopping()
        };
        let want = 10.0 * section_beside(0.0, ask, true)
            + integral(|y| section_beside(side(y), ask, true), 10.0, 14.0);
        assert!((want - main).abs() < 1e-5, "{want}, main {main}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = blended(&b, ask, &opts, proofs).unwrap();
            let took = vol(&b) - vol(&made.done.body);
            assert!(
                (took - want).abs() < 1e-5,
                "{proofs:?}: took {took}, want {want}"
            );
        }
    }
}

/// Run on asked for a whole request: picks that meet have no end where they do, and only the free ends that have
/// a choice run on. The plate's side turned in by 5 degrees from y 10, its left edge picked with the front one it
/// meets at a corner, or with the right one far from it, whose ends both run out of the part. The two at the
/// corner take what either takes alone, less what both do: of chamfers `d^3 / 3`, of rounds `(5/3 - pi/2) r^3`.
#[test]
fn a_request_of_several_edges_runs_on_at_its_free_ends() {
    let b = plate(false, 5.0, 60.0);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let side = |y: f64| (y - 10.0) * fmath::tan(5.0_f64.to_radians());
    let mut wrong = Vec::new();
    for (other, corner) in [([5.0, 0.0, 20.0], true), ([10.0, 30.0, 20.0], false)] {
        for (round, d) in [(false, 2.0), (true, 2.0), (false, 4.0), (true, 4.0)] {
            let section = section_beside(0.0, (round, d), true);
            let both = match (corner, round) {
                (false, _) => 0.0,
                (true, false) => d * d * d / 3.0,
                (true, true) => (5.0 / 3.0 - core::f64::consts::FRAC_PI_2) * d * d * d,
            };
            let alone = 10.0 * section
                + integral(|y| section_beside(side(y), (round, d), true), 10.0, 60.0);
            let want = alone + section * if corner { 10.0 } else { 60.0 } - both;
            for (form, x) in [("planes", &b), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("{other:?}, {round} {d}, {form}, {proofs:?}, want {want}");
                    let mut ask = asked(x, round, d);
                    ask.edges.push(edge_at(x, other));
                    let made =
                        with_settings(proofs, |cx| scx_blend::blend_with(x, &[ask], &on(), cx));
                    let made = match made {
                        Ok(made) => made,
                        Err(e) => {
                            wrong.push(format!("{case}: {e:?}"));
                            continue;
                        }
                    };
                    let took = vol(x) - vol(&made.done.body);
                    if (took - want).abs() > 1e-5 {
                        wrong.push(format!("{case}: took {took}"));
                    }
                    let full = with_settings(proofs, |cx| {
                        scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
                    });
                    if !full.unwrap().is_clean() {
                        wrong.push(format!("{case}: not clean"));
                    }
                    let on = made
                        .ends
                        .iter()
                        .filter(|e| e.style == EndStyle::RunOn)
                        .count();
                    if on != 1
                        || made
                            .made
                            .iter()
                            .any(|m| made.done.body.face(m.face()).is_none())
                    {
                        wrong.push(format!("{case}: {on} run on, made {}", made.made.len()));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// What a run-on takes beside a straight side turned by `deg` (in where positive) over `length` past the end,
/// in closed form, the pick's own 10 too. With `s = length tan t` the side's place at the far end: a chamfer
/// takes `(d^3 - (d - s)^3) / (6 tan t)`. A round's section with the side at `x` is `level (w - x) - G(r - x) +
/// G(r - w)`, `w` what of the top it covers and `G' = sqrt(r^2 - u^2)`; past the plane it is the whole section
/// and the ledge `level |x|`.
fn beside_a_straight_side(deg: f64, length: f64, (round, d): (bool, f64), keep: bool) -> f64 {
    let t = fmath::tan(deg.to_radians());
    let s = length * t;
    if !round {
        let far = (d - s).max(0.0);
        return 5.0 * d * d + (d * d * d - far * far * far) / (6.0 * t);
    }
    let w = d.min(10.0);
    let level = if keep {
        (d * d - (d - w) * (d - w)).sqrt()
    } else {
        d
    };
    let root = |u: f64| (d * d - u * u).max(0.0).sqrt();
    let g = |u: f64| 0.5 * (u * root(u) + d * d * fmath::asin(u / d));
    // the integral of G
    let h = |u: f64| {
        let cube = root(u) * root(u) * root(u);
        0.5 * (d * d * (u * fmath::asin(u / d) + root(u)) - cube / 3.0)
    };
    let whole = level * w - g(d) + g(d - w);
    if t < 0.0 {
        return whole * (10.0 + length) + 0.5 * level * -s * length;
    }
    let to = s.min(w);
    10.0 * whole + (level * (w * to - 0.5 * to * to) - (h(d) - h(d - to)) + g(d - w) * to) / t
}

/// Rows 4 and 5 of the design's table and the straight side turned out, which the run-on test holds the bodies
/// to by its integral: the closed forms, and the figures they give.
#[test]
fn the_run_on_table_s_straight_sides_have_closed_forms() {
    for (deg, length, ask, keep, figure) in [
        (5.0, FAR - 10.0, (false, 5.0), true, 191.250),
        (5.0, FAR - 10.0, (true, 11.0), true, 391.120),
        (5.0, FAR - 10.0, (true, 11.0), false, 398.287),
        (-5.0, 50.0, (true, 5.0), true, 868.704),
    ] {
        let side = |y: f64| (y - 10.0) * fmath::tan(f64::to_radians(deg));
        let want = beside_a_straight_side(deg, length, ask, keep);
        let sum = 10.0 * section_beside(0.0, ask, keep)
            + integral(|y| section_beside(side(y), ask, keep), 10.0, 10.0 + length);
        assert!(
            (sum - want).abs() < 1e-7,
            "{deg} {ask:?}: {sum}, want {want}"
        );
        assert!(
            (want - figure).abs() < 4e-3,
            "{deg} {ask:?}: {want}, by hand {figure}"
        );
    }
}

/// The outside of [`plate`]'s left side: a floor over x -10..20 whose top is at z 0, 5 thick, and on it a wall
/// 20 high whose face runs along x 0 to y 10 and from there turns into the open by `deg` degrees (back where
/// negative), as an arc of 30 or straight.
fn corner(curved: bool, deg: f64, back: f64) -> Brep {
    let t = deg.to_radians();
    let to = [0.0, 10.0];
    let (side, far) = if curved {
        let c = [30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t)];
        let far = [c[0] - (900.0 - (back - c[1]) * (back - c[1])).sqrt(), back];
        let from = fmath::atan2(far[1] - c[1], far[0] - c[0]);
        (arc(c, 30.0, from, PI - t - from), far)
    } else {
        let far = [(back - 10.0) * fmath::tan(t), back];
        (line(far, to), far)
    };
    let open = extrude_xy(
        vec![
            line([0.0, 0.0], [20.0, 0.0]),
            line([20.0, 0.0], [20.0, back]),
            line([20.0, back], far),
            side,
            line(to, [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    );
    cut(&block([-10.0, 0.0, -5.0], [30.0, back, 25.0]), &open)
}

/// The blend of the edges at `at`, each filled or cut by a round or an equal chamfer of `d`.
fn along(
    b: &Brep,
    at: &[[f64; 3]],
    (round, d): (bool, f64),
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|p| edge_at(b, *p)).collect(),
        size: if round {
            Size::Radius(mm(d))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    with_settings(proofs, |cx| scx_blend::blend_with(b, &[ask], opts, cx))
}

fn clean(b: &Brep, proofs: Proofs) -> bool {
    with_settings(proofs, |cx| scx_check::check(b, cx, scx_check::Scope::Full))
        .unwrap()
        .is_clean()
}

/// An inside edge asked to run on is filled straight on, as an outside one is cut: the wall that turns in stands
/// in the fill and leaves what the plate's side leaves of the cut. A slot across the floor ends it.
#[test]
fn an_inside_edge_asked_to_run_on_is_filled_straight_on() {
    let (c, r) = (false, true);
    let arc_side = |deg: f64| {
        move |y: f64| {
            let t = deg.to_radians();
            let (cx, cy) = (30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t));
            cx - (900.0 - (y - cy) * (y - cy)).sqrt()
        }
    };
    let flat_side = |y: f64| (y - 10.0) * fmath::tan(5.0_f64.to_radians());
    let slot = cut(
        &corner(false, 5.0, 60.0),
        &block([0.0, 20.0, -6.0], [21.0, 4.0, 6.0]),
    );
    let cases: Vec<(&str, Brep, Side, f64)> = vec![
        (
            "arc in 5",
            corner(true, 5.0, FAR),
            Box::new(arc_side(5.0)),
            FAR,
        ),
        (
            "smooth arc",
            corner(true, 0.0, FAR),
            Box::new(arc_side(0.0)),
            FAR,
        ),
        (
            "straight in 5",
            corner(false, 5.0, 60.0),
            Box::new(flat_side),
            60.0,
        ),
        ("a slot in the floor", slot, Box::new(flat_side), 20.0),
    ];
    let mut wrong = Vec::new();
    for (name, b, side, to) in &cases {
        let nets = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (round, d) in [(c, 2.0), (c, 5.0), (r, 2.0), (r, 5.0)] {
            // the wall leaves the section where it has come in by the whole of it
            let mut stop = *to;
            if *to > 30.0 {
                stop = to.min(10.0 + d / fmath::tan(5.0_f64.to_radians()));
            }
            let section = section_beside(0.0, (round, d), true);
            let want = 10.0 * section
                + integral(|y| section_beside(side(y), (round, d), true), 10.0, stop);
            for (form, x) in [("planes", b), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    // alone, and with an outside edge far from it cut along its whole length
                    let mut asks = vec![(vec![[0.0, 5.0, 0.0]], want)];
                    if *name == "arc in 5" && d < 5.0 {
                        asks.push((
                            vec![[0.0, 5.0, 0.0], [20.0, 5.0, 0.0]],
                            want - FAR * section,
                        ));
                    }
                    for (at, want) in asks {
                        let case = format!(
                            "{name}, {round} {d}, {} picks, {form}, {proofs:?}, want {want}",
                            at.len()
                        );
                        match along(x, &at, (round, d), &on(), proofs) {
                            Ok(made) => {
                                let put = vol(&made.done.body) - vol(x);
                                if (put - want).abs() > 1e-5 {
                                    wrong.push(format!("{case}: put {put}"));
                                }
                                if !clean(&made.done.body, proofs) {
                                    wrong.push(format!("{case}: not clean"));
                                }
                                if made.made.is_empty() {
                                    wrong.push(format!("{case}: no face made"));
                                }
                            }
                            Err(e) => wrong.push(format!("{case}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A fill is run on only where the part stands behind it on both sides, whole: not beside a wall that turns
/// back, and not over an opening in a part of its band. A cut and a fill that meet are refused.
#[test]
fn an_inside_run_on_without_backing_is_refused_by_name() {
    let hole = cut(
        &corner(false, 5.0, 60.0),
        &block([2.0, 20.0, -6.0], [1.0, 4.0, 7.0]),
    );
    // a rib along y 0..60 at x 4 to 6, its top edge beside the inside one
    let rib = union(
        &corner(false, 5.0, 60.0),
        &block([7.0, 0.0, 0.0], [2.0, 60.0, 3.0]),
    );
    let one = vec![[0.0, 5.0, 0.0]];
    for (b, at, want) in [
        (corner(false, -5.0, 60.0), one.clone(), RunOnWhy::Unbacked),
        (hole, one, RunOnWhy::Unbacked),
        (
            rib,
            vec![[0.0, 5.0, 0.0], [7.0, 5.0, 3.0]],
            RunOnWhy::MeetsOtherBlend,
        ),
    ] {
        match along(&b, &at, (false, 4.0), &on(), Proofs::Prove) {
            Err(InsertError::RunOn { why, .. }) => assert_eq!(why, want),
            other => panic!("{want:?}: {:?}", other.map(|m| vol(&m.done.body) - vol(&b))),
        }
    }
}

/// A fill run on ends in the plane of the side its stock ends in, whichever way that leans (the drafted gusset of
/// scx-offset's `draft_gusset`): a floor, and on it a wall whose end goes off by `s` over the wall's 10. The fill
/// is `h(x)` high at `x` from the wall and `10 - s x / 10` long there. Its area is `r^2 (1 - pi/4)` and its
/// moment about the wall `r^3 (5/6 - pi/4)`, a chamfer's `r^2/2` and `r^3/6`. An end nearer to the wall's own
/// plane than to square is refused.
#[test]
fn a_fill_run_on_ends_in_the_plane_of_a_leaning_end() {
    let r = 4.0_f64;
    for s in [0.0, 0.2, -0.2, 3.0, -3.0, 12.0] {
        let wall = polygon(&[[-10.0, 0.0], [0.0, 0.0], [0.0, 10.0], [-10.0, 10.0 + s]]);
        let b = union(
            &block([-10.0, 0.0, -5.0], [30.0, 60.0, 5.0]),
            &extrude_xy(wall, Vec::new(), 0.0, 20.0),
        );
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (round, [area, moment]) in [
            (true, [1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0]),
            (false, [0.5, 1.0 / 6.0]),
        ] {
            let want = 10.0 * area * r * r - 0.1 * s * moment * r * r * r;
            for (form, x) in [("planes", &b), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("end {s}, {round}, {form}, {proofs:?}");
                    let made = along(x, &[[0.0, 5.0, 0.0]], (round, r), &on(), proofs);
                    if s > 10.0 {
                        assert!(
                            matches!(&made, Err(InsertError::RunOn { why, .. }) if *why == RunOnWhy::Unbacked),
                            "{case}: {:?}",
                            made.map(|m| vol(&m.done.body) - vol(x))
                        );
                        continue;
                    }
                    let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let put = vol(&made.done.body) - vol(x);
                    assert!((put - want).abs() < 1e-6, "{case}: {put} for {want}");
                    assert!(clean(&made.done.body, proofs), "{case}");
                }
            }
        }
    }
}

/// The stock behind a face that leans is told without the floor it stands on, which goes on past the end: a rib
/// 20 long and 10 high on a wider floor, its side leaning in or out, or square. Where it leans in, the two open wider than square, and
/// the wedge beside the edge is part of the fill. The fill ends in
/// the rib's end, at `x = 20`. Its section is the wedge between the two faces less the ball's circle: with the
/// angle `a` between them, `r^2 (1 / tan(a/2) - (pi - a) / 2)`.
#[test]
fn a_fill_run_on_beside_a_leaning_side_ends_with_it() {
    let r = 2.0_f64;
    for lean in [0.0, 1.5_f64, -1.5, 20.0, -20.0] {
        let t = lean.to_radians();
        let foot = 10.0 * fmath::tan(t);
        // the rib's section across its length: its side goes from y 0 to y `foot`, into the rib where positive
        let rib = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [foot, 10.0]]);
        let across = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let rib = extrude_in(&across, rib, Vec::new(), 0.0, 20.0);
        let b = union(&block([0.0, -15.0, -5.0], [40.0, 40.0, 5.0]), &rib);
        let a = PI / 2.0 + t;
        let want = 20.0 * r * r * (1.0 / fmath::tan(a / 2.0) - (PI - a) / 2.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = along(&b, &[[10.0, 0.0, 0.0]], (true, r), &on(), proofs)
                .unwrap_or_else(|e| panic!("lean {lean}, {proofs:?}: {e:?}"));
            let put = vol(&made.done.body) - vol(&b);
            assert!(
                (put - want).abs() < 1e-6,
                "lean {lean}, {proofs:?}: {put} for {want}"
            );
            assert!(clean(&made.done.body, proofs), "lean {lean}, {proofs:?}");
        }
    }
}

/// The same between two faces at any angle, either or both of them leaning up to 25 degrees, the part turned
/// anywhere, as planes and as nets: a round's section by the formula above, a chamfer's `d^2 sin(a) / 2`.
#[test]
fn a_fill_run_on_between_leaning_faces_has_its_whole_section() {
    // a plain generator, the same parts each time
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = |lo: f64, hi: f64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        #[allow(clippy::cast_precision_loss)]
        let part = (seed >> 40) as f64 / f64::from(1_u32 << 24);
        lo + (hi - lo) * part
    };
    let mut wrong = Vec::new();
    for n in 0..12 {
        let (wall, floor) = (next(-25.0, 25.0), next(-25.0, 25.0));
        // the wall alone, the floor alone, then both
        let (wall, floor) = match n % 3 {
            0 => (wall, 0.0),
            1 => (0.0, floor),
            _ => (wall, floor),
        };
        let size = next(0.5, 2.5);
        let (up, rise) = (
            fmath::tan(wall.to_radians()),
            fmath::tan(floor.to_radians()),
        );
        let mut turned = || [next(-1.0, 1.0), next(-1.0, 1.0), next(-1.0, 1.0)];
        // the edge along the frame's normal, the wall towards its y
        let at = frame(turned(), turned(), turned());
        let base = [
            [-15.0, -12.0],
            [25.0, -12.0],
            [25.0, 25.0 * rise],
            [-15.0, -15.0 * rise],
        ];
        let rib = [
            [0.0, 0.0],
            [8.0, 8.0 * rise - 1.0],
            [8.0, 10.0],
            [10.0 * up, 10.0],
        ];
        let b = union(
            &extrude_in(&at, polygon(&base), Vec::new(), 0.0, 40.0),
            &extrude_in(&at, polygon(&rib), Vec::new(), 0.0, 20.0),
        );
        let mid = at.origin() + at.z().as_vec() * 10.0;
        let a = PI / 2.0 + (wall + floor).to_radians();
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (round, area) in [
            (true, 1.0 / fmath::tan(a / 2.0) - (PI - a) / 2.0),
            (false, fmath::sin(a) / 2.0),
        ] {
            let want = 20.0 * area * size * size;
            for (form, x) in [("planes", &b), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!(
                        "{n}: wall {wall:.3}, floor {floor:.3}, {round} {size:.3}, {form}, {proofs:?}"
                    );
                    match along(x, &[[mid.x, mid.y, mid.z]], (round, size), &on(), proofs) {
                        Ok(made) => {
                            let put = vol(&made.done.body) - vol(x);
                            if (put - want).abs() > 1e-6 {
                                wrong.push(format!("{case}: {put} for {want}"));
                            }
                            if !clean(&made.done.body, proofs) {
                                wrong.push(format!("{case}: not clean"));
                            }
                        }
                        Err(e) => wrong.push(format!("{case}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// The stock behind a fill has to be square only up to where the fill ends: a floor along x under a back wall,
/// and an end wall on it whose far side leans. The upright corner of the two walls is filled first by the same
/// radius, so the floor's edge ends on that round, and the fill run on ends at the end wall, 12 short of the
/// leaning side. It adds its section over the whole 30, less what the two fills share, the square of
/// `r - sqrt(2 r u - u^2)` over `u` from 0 to `r`: `r^3 (5/3 - pi/2)`.
#[test]
fn a_run_on_that_a_wall_ends_does_not_ask_what_stands_past_it() {
    let r = 4.0;
    for lean in [0.0, 2.0, -2.0] {
        let far = [lean - 12.0, 20.0];
        let l = [
            [-12.0, 0.0],
            [30.0, 0.0],
            [30.0, 5.0],
            [0.0, 5.0],
            [0.0, 20.0],
            far,
        ];
        let back = [[-12.0, 0.0], [30.0, 0.0], [30.0, 20.0], far];
        let b = union(
            &extrude_xy(polygon(&l), Vec::new(), 0.0, 20.0),
            &extrude_xy(polygon(&back), Vec::new(), -5.0, 0.0),
        );
        let first = along(
            &b,
            &[[0.0, 12.0, 0.0]],
            (true, r),
            &stopping(),
            Proofs::Prove,
        );
        let b = first.unwrap().done.body;
        let want = 30.0 * r * r * (1.0 - PI / 4.0) - r * r * r * (5.0 / 3.0 - PI / 2.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = along(&b, &[[17.0, 5.0, 0.0]], (true, r), &on(), proofs)
                .unwrap_or_else(|e| panic!("lean {lean}, {proofs:?}: {e:?}"));
            let put = vol(&made.done.body) - vol(&b);
            assert!(
                (put - want).abs() < 1e-6,
                "lean {lean}, {proofs:?}: {put} for {want}"
            );
            assert!(clean(&made.done.body, proofs), "lean {lean}, {proofs:?}");
        }
    }
}

/// Under `CutUnder` a wall or a boss on the run stands whole over the cut, which takes the section it would take
/// without it.
#[test]
fn a_run_on_cuts_under_a_wall_where_asked() {
    let plain = plate(false, 5.0, 60.0);
    let boss = union(&plain, &block([1.0, 20.0, 20.0], [8.0, 4.0, 5.0]));
    let wall = union(&plain, &block([4.5, 0.0, 20.0], [5.5, 60.0, 5.0]));
    let side = |y: f64| (y - 10.0) * fmath::tan(5.0_f64.to_radians());
    let opts = BlendOptions {
        wall_foot: scx_blend::WallFoot::CutUnder,
        ..on()
    };
    let mut wrong = Vec::new();
    for (name, b) in [("boss", boss), ("wall", wall)] {
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (round, d) in [(false, 5.0), (true, 5.0)] {
            let want = 10.0 * section_beside(0.0, (round, d), true)
                + integral(|y| section_beside(side(y), (round, d), true), 10.0, 60.0);
            for (form, x) in [("planes", &b), ("nets", &nets)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("{name}, {round} {d}, {form}, {proofs:?}, want {want}");
                    match blended(x, (round, d), &opts, proofs) {
                        Ok(made) => {
                            let took = vol(x) - vol(&made.done.body);
                            if (took - want).abs() > 1e-5 {
                                wrong.push(format!("{case}: took {took}"));
                            }
                            if !clean(&made.done.body, proofs) {
                                wrong.push(format!("{case}: not clean"));
                            }
                        }
                        Err(e) => wrong.push(format!("{case}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The old rule ran a bent edge's blend on along the faces, which no style gives: such an end never asks for the
/// straight run-on, which is not built there, and the square body is named as the nearest.
#[test]
fn a_bent_edge_s_old_run_on_has_no_equivalent() {
    // a side that bends out smoothly from the straight one: the arc goes on past its start out of the part
    let t = 0.15;
    let far = [30.0 * fmath::cos(t) - 30.0, 10.0 + 30.0 * fmath::sin(t)];
    let out = extrude_xy(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, far[1]]),
            line([10.0, far[1]], far),
            arc([-30.0, 10.0], 30.0, t, -t),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    );
    let mut told = 0;
    for b in [
        out,
        plate(true, 0.0, FAR),
        plate(true, 5.0, FAR),
        rounded_upright(),
    ] {
        let arc = b
            .edges()
            .find(|e| {
                let at = [e.start().point(), e.end().point()];
                at.iter().all(|p| (p.z - 20.0).abs() < 1e-9)
                    && matches!(
                        e.shape(),
                        scx_brep::EdgeShape::Curve { curve, .. } if curve.as_line().is_none()
                            && !matches!(curve, scx_curve::Curve::Line(_))
                    )
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![arc],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let ends =
            with_cx(|cx| scx_blend::blend_ends(&b, core::slice::from_ref(&ask), &stopping(), cx))
                .unwrap();
        for x in ends {
            assert_ne!(x.old_rule, OldRule::Is(EndStyle::RunOn), "{x:?}");
            if let OldRule::NoEquivalent { nearest } = x.old_rule {
                assert_eq!(nearest, EndStyle::Square, "{x:?}");
                told += 1;
            }
        }
    }
    assert!(told > 0);
}

/// The plate whose side turns in by `deg` from y 10, its back wall `past` beyond the end at x 0 and `lean`
/// further at x 10.
fn short_plate(deg: f64, past: f64, lean: f64) -> Brep {
    let t = fmath::tan(deg.to_radians());
    let m = lean / 10.0;
    // the side x = (y - 10) t meets the back wall y = 10 + past + m x
    let x = past * t / (1.0 - m * t);
    let y = 10.0 + past + m * x;
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 + past + lean],
            [x, y],
            [0.0, 10.0],
        ]),
        Vec::new(),
        0.0,
        20.0,
    )
}

/// What the left edge's blend run on takes of [`short_plate`], from y 0.
fn taken_short(deg: f64, past: f64, lean: f64, ask: (bool, f64)) -> f64 {
    let t = fmath::tan(deg.to_radians());
    let m = lean / 10.0;
    let d = ask.1;
    let wall = 10.0 + past;
    let row = |y: f64| {
        let mut lo = ((y - 10.0) * t).max(0.0);
        let mut hi = d;
        if m > 0.0 {
            lo = lo.max((y - wall) / m);
        } else if m < 0.0 {
            hi = hi.min(((y - wall) / m).max(0.0));
        } else if y > wall {
            return 0.0;
        }
        if lo >= hi {
            return 0.0;
        }
        section_beside(lo, ask, true) - section_beside(hi, ask, true)
    };
    let x = past * t / (1.0 - m * t);
    let mut at = vec![0.0, 10.0, wall, wall + m * x, wall + m * d];
    at.retain(|y| *y <= wall.max(wall + m * d) + 1e-15);
    at.sort_by(f64::total_cmp);
    at.windows(2).map(|w| integral(row, w[0], w[1])).sum()
}

/// Picks that meet are blended first with a square end, whose cap leaves a sliver where the back wall stands
/// just past it, or leans over it; what the run-on takes goes after. The slivers change nothing: the body is the
/// one the section carried straight on gives, as for the left edge alone, which is cut once.
#[test]
fn a_run_on_past_a_square_end_s_sliver_leaves_nothing_behind() {
    let d = 2.0;
    let mut wrong = Vec::new();
    for round in [false, true] {
        let section = section_beside(0.0, (round, d), true);
        let both = if round {
            (5.0 / 3.0 - core::f64::consts::FRAC_PI_2) * d * d * d
        } else {
            d * d * d / 3.0
        };
        for past in [1e-4, 1e-3, 0.1] {
            for lean in [0.0, 3.0, -0.1, -3.0] {
                let b = short_plate(5.0, past, lean);
                let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
                let alone = taken_short(5.0, past, lean, (round, d));
                for (form, x) in [("planes", &b), ("nets", &nets)] {
                    // a net round beside a side 1e-4 wide stops in the Boolean, one pick or two
                    if form == "nets" && round && past < 1e-3 {
                        continue;
                    }
                    for (at, want) in [
                        (vec![[0.0, 5.0, 20.0]], alone),
                        (
                            vec![[0.0, 5.0, 20.0], [5.0, 0.0, 20.0]],
                            alone + 10.0 * section - both,
                        ),
                    ] {
                        let case = format!(
                            "{round}, past {past}, lean {lean}, {form}, {} picks, want {want}",
                            at.len()
                        );
                        match along(x, &at, (round, d), &on(), Proofs::Prove) {
                            Ok(made) => {
                                let took = vol(x) - vol(&made.done.body);
                                if (took - want).abs() > 1e-5 {
                                    wrong.push(format!("{case}: took {took}"));
                                }
                                if !clean(&made.done.body, Proofs::Prove) {
                                    wrong.push(format!("{case}: not clean"));
                                }
                            }
                            Err(e) => wrong.push(format!("{case}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// PF11373: a bump on the run whose wall is a closed net and whose top is a corner of it, on each line round
/// the turn it can be built on, is refused as any wall there is. Its box ended at the plate, and the chamfer
/// took the bump away without a word.
#[test]
fn a_run_on_into_a_bump_with_a_closed_wall_is_refused_by_name() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let doc = Document::default();
    let plain = plate(false, 5.0, 60.0);
    for at in 1..4_usize {
        let mut rows = Vec::new();
        for i in 0..5_usize {
            let k = (i + 4 - at) % 4;
            let (x, y) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][k];
            let mid = if k == 0 { 22.0 } else { 19.2 };
            for (r, z) in [(2.0, 19.0), (1.8, mid), (1.0, 19.5)] {
                rows.push([2.25 + r * x, 30.0 + r * y, z]);
            }
        }
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(5, 3, rows).unwrap(), None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        let caps = [
            Frame::new(Point3::new(2.25, 30.0, 19.0), -Vec3::Z, Vec3::X).unwrap(),
            Frame::new(Point3::new(2.25, 30.0, 19.5), Vec3::Z, Vec3::X).unwrap(),
        ];
        let bump = scx_testkit::bodies::net_tube(&net, caps, &doc).unwrap();
        let b = union(&plain, &bump.finish(&doc).unwrap().0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match blended(&b, (false, 5.0), &on(), proofs) {
                Err(InsertError::RunOn { why, .. }) => assert_eq!(why, RunOnWhy::NoOuterSide),
                other => panic!(
                    "{at}, {proofs:?}: {:?}",
                    other.map(|m| vol(&b) - vol(&m.done.body))
                ),
            }
        }
    }
}
