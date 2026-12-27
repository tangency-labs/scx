// Written for solidcorex. Apache-2.0.
//! Row `PF9234`: a blend whose ends are asked for by no name keeps the rule before Brett's D166
//! ([`EndStyle::AsBefore`]), and so does a design saved under it. Asking for nothing and asking for that
//! rule by name are one blend; one end asked for by name leaves the other as it was, or the request is
//! refused naming the end that can't keep its rule beside it; and the rule each end was built by is
//! enough to save, load and build the feature again.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, EdgeOverflow, EndAt, EndAtWhy, EndChoice, EndRecord, EndStyle,
    EndsNow, InsertError, OldRule, PlanError, RunOnWhy, Size, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::blend_ends::{FAR, asked, blended, plate, rounded_upright, with_settings};
use crate::sc::{arc, edge_at, extrude_xy, line, sound, vol};

fn all(ends: EndStyle) -> BlendOptions {
    BlendOptions {
        ends,
        ..BlendOptions::default()
    }
}

/// The body, its warnings and its ends' styles: what two calls of one blend agree on.
fn said(made: &Blended) -> (u64, [usize; 3], String, Vec<EndStyle>) {
    let b = &made.done.body;
    (
        vol(b).to_bits(),
        [b.faces().count(), b.edges().count(), b.vertices().count()],
        format!("{:?}", made.done.report.warnings),
        made.ends.iter().map(|x| x.style).collect(),
    )
}

/// The styles a design keeps are the words of [`EndStyle::code`]; the rule before is among them, and is
/// not among those to choose from.
#[test]
fn a_style_is_saved_by_its_code_and_the_rule_before_is_not_offered() {
    for style in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
        assert_eq!(EndStyle::from_code(style.code()), Some(style));
    }
    assert_eq!(EndStyle::from_code("Square"), None);
    assert_eq!(EndStyle::OFFERED, [EndStyle::Square, EndStyle::RunOn]);
    assert_eq!(BlendOptions::default().ends, EndStyle::AsBefore);
}

/// Asked for nothing, for the rule before by name, or for it at each end: one body, with the rule as each
/// end's record. Where a style gives what the rule does, that style's blend has the same volume.
#[test]
fn asking_for_the_rule_before_is_asking_for_nothing() {
    for (name, b) in [
        ("arc in", plate(true, 5.0, FAR)),
        ("arc out", plate(true, -5.0, FAR)),
        ("straight in", plate(false, 5.0, FAR)),
        ("rounded upright", rounded_upright()),
    ] {
        for (round, size) in [(false, 2.0), (true, 2.0), (true, 11.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{name} {round} {size} {proofs:?}");
                let nothing = blended(&b, (round, size), &BlendOptions::default(), proofs);
                let named = blended(&b, (round, size), &all(EndStyle::AsBefore), proofs);
                let ends = with_settings(proofs, |cx| {
                    blend_ends(&b, &[asked(&b, round, size)], &BlendOptions::default(), cx)
                })
                .unwrap();
                let at = |style: &dyn Fn(OldRule) -> EndStyle| BlendOptions {
                    end_at: ends
                        .iter()
                        .map(|x| EndAt {
                            edge: x.edge,
                            vertex: x.vertex,
                            style: style(x.old_rule),
                        })
                        .collect(),
                    ..BlendOptions::default()
                };
                let each = blended(&b, (round, size), &at(&|_| EndStyle::AsBefore), proofs);
                let nothing = match nothing {
                    Ok(made) => made,
                    Err(e) => {
                        assert_eq!(
                            format!("{e:?}"),
                            format!("{:?}", named.unwrap_err()),
                            "{case}"
                        );
                        assert_eq!(
                            format!("{e:?}"),
                            format!("{:?}", each.unwrap_err()),
                            "{case}"
                        );
                        continue;
                    }
                };
                let first = said(&nothing);
                assert_eq!(first, said(&named.unwrap()), "{case}");
                assert_eq!(first, said(&each.unwrap()), "{case}");
                assert_eq!(first.3, [EndStyle::AsBefore; 2], "{case}");
                let told = ends.iter().all(|x| matches!(x.old_rule, OldRule::Is(_)));
                if !told {
                    continue;
                }
                let same = at(&|rule| match rule {
                    OldRule::Is(style) => style,
                    _ => unreachable!(),
                });
                let by_style = blended(&b, (round, size), &same, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
                let [a, z] = [&nothing, &by_style].map(|m| vol(&m.done.body));
                assert!((a - z).abs() < 1e-5, "{case}: {a} before, {z} by {same:?}");
            }
        }
    }
}

/// The plate 20 high whose left side runs along x 0 from y 0 to 10 and goes on at both ends as `near` and
/// `far` say.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Next {
    /// An arc of 30 that starts turned in by 5 degrees: the rule before ran on over it.
    ArcIn,
    /// A straight side turned in by 5 degrees: it stopped square there.
    LineIn,
}

fn between(sides: [Next; 2]) -> Brep {
    outlined(sides, &[])
}

/// [`between`], its left wall in pieces that meet along seams at the heights `seams` of y, upwards.
fn outlined([near, far]: [Next; 2], seams: &[f64]) -> Brep {
    const LONG: f64 = 5.0;
    let t = 5.0_f64.to_radians();
    // the far side from (0, 10); the near one is its mirror image in y 5
    let c = [30.0 * fmath::cos(t), 10.0 - 30.0 * fmath::sin(t)];
    let past = |next: Next| match next {
        Next::ArcIn => c[0] - (900.0 - (10.0 + LONG - c[1]) * (10.0 + LONG - c[1])).sqrt(),
        Next::LineIn => LONG * fmath::tan(t),
    };
    let start = core::f64::consts::PI - t;
    let turned = fmath::atan2(10.0 + LONG - c[1], past(Next::ArcIn) - c[0]);
    let far_side = match far {
        Next::ArcIn => arc(c, 30.0, turned, start - turned),
        Next::LineIn => line([past(far), 10.0 + LONG], [0.0, 10.0]),
    };
    let near_side = match near {
        Next::ArcIn => arc([c[0], 10.0 - c[1]], 30.0, -start, start - turned),
        Next::LineIn => line([0.0, 0.0], [past(near), -LONG]),
    };
    let mut outer = vec![
        line([past(near), -LONG], [10.0, -LONG]),
        line([10.0, -LONG], [10.0, 10.0 + LONG]),
        line([10.0, 10.0 + LONG], [past(far), 10.0 + LONG]),
        far_side,
    ];
    let mut from = 10.0;
    for &y in seams.iter().rev().chain(&[0.0]) {
        outer.push(line([0.0, from], [0.0, y]));
        from = y;
    }
    outer.push(near_side);
    extrude_xy(outer, Vec::new(), 0.0, 20.0)
}

/// One end asked for by name, the other left out: the left one is what the rule before does there, at
/// either end, whatever is asked at the first. The volumes say so: what both ends take is what the blend
/// of each end's own style takes, and the omitted blend is the sum of the two rules'.
#[test]
fn one_end_asked_leaves_the_other_as_it_was() {
    let sides = [Next::ArcIn, Next::LineIn];
    for near in sides {
        for far in sides {
            let b = between([near, far]);
            for ask in [(false, 2.0), (true, 2.0)] {
                let ends = with_settings(Proofs::Prove, |cx| {
                    blend_ends(&b, &[asked(&b, ask.0, ask.1)], &BlendOptions::default(), cx)
                })
                .unwrap();
                assert_eq!(ends.len(), 2);
                let rule = |k: usize| {
                    let want = match if ends[k].point.y < 5.0 { near } else { far } {
                        Next::ArcIn => EndStyle::RunOn,
                        Next::LineIn => EndStyle::Square,
                    };
                    assert_eq!(ends[k].old_rule, OldRule::Is(want), "{near:?} {far:?}");
                    want
                };
                let styled = |picks: &[(usize, EndStyle)]| BlendOptions {
                    end_at: picks
                        .iter()
                        .map(|&(k, style)| EndAt {
                            edge: ends[k].edge,
                            vertex: ends[k].vertex,
                            style,
                        })
                        .collect(),
                    ..BlendOptions::default()
                };
                let took = |opts: &BlendOptions, proofs| {
                    let made = blended(&b, ask, opts, proofs)
                        .unwrap_or_else(|e| panic!("{near:?} {far:?} {ask:?} {opts:?}: {e}"));
                    sound("one end asked", &made.done.body);
                    let styles: Vec<EndStyle> = made.ends.iter().map(|x| x.style).collect();
                    (vol(&b) - vol(&made.done.body), styles)
                };
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let nothing = took(&BlendOptions::default(), proofs).0;
                    let as_ruled = took(&styled(&[(0, rule(0)), (1, rule(1))]), proofs).0;
                    let case = format!("{near:?} {far:?} {ask:?} {proofs:?}");
                    assert!((nothing - as_ruled).abs() < 1e-5, "{case}");
                    for (k, other) in [(0, 1), (1, 0)] {
                        for style in EndStyle::OFFERED {
                            let (alone, styles) = took(&styled(&[(k, style)]), proofs);
                            let both = took(&styled(&[(k, style), (other, rule(other))]), proofs).0;
                            assert!((alone - both).abs() < 1e-9, "{case}: {alone}, {both}");
                            assert_eq!(styles[k], style, "{case}");
                            assert_eq!(styles[other], EndStyle::AsBefore, "{case}");
                        }
                    }
                }
            }
        }
    }
}

/// The wall in two faces that meet along a seam, the edge over each picked, in either order, with a second
/// chain along the wall's foot picked before or after them: the seam is no end, each chain has its own two,
/// one end asked for leaves the other three as they were, and the volume is that of the wall in one piece.
#[test]
fn picks_across_a_seam_in_any_order_keep_the_ends_left_out() {
    let (one, two) = (
        between([Next::ArcIn, Next::LineIn]),
        outlined([Next::ArcIn, Next::LineIn], &[5.0]),
    );
    let chain = |b: &Brep, picks: &[[f64; 3]], proofs, style: Option<EndStyle>| {
        let ask = BlendAsk {
            edges: picks.iter().map(|&at| edge_at(b, at)).collect(),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        };
        with_settings(proofs, |cx| {
            let ends =
                blend_ends(b, std::slice::from_ref(&ask), &BlendOptions::default(), cx).unwrap();
            assert_eq!(ends.len(), 4);
            let top_near = |z: f64, y: f64| z > 10.0 && y < 5.0;
            let near = ends.iter().find(|x| top_near(x.point.z, x.point.y));
            let near = near.unwrap();
            let pick = |style| EndAt {
                edge: near.edge,
                vertex: near.vertex,
                style,
            };
            let opts = BlendOptions {
                end_at: style.map(pick).into_iter().collect(),
                ..BlendOptions::default()
            };
            let made =
                blend_with(b, &[ask], &opts, cx).unwrap_or_else(|e| panic!("{style:?}: {e}"));
            sound("picks across a seam", &made.done.body);
            assert_eq!(made.ends.len(), 4);
            for x in &made.ends {
                let asked = (x.edge, x.vertex) == (near.edge, near.vertex);
                let want = style.filter(|_| asked).unwrap_or_default();
                assert_eq!(x.style, want, "{style:?}");
            }
            vol(&made.done.body)
        })
    };
    let (low, high, foot) = ([0.0, 2.5, 20.0], [0.0, 7.5, 20.0], [0.0, 2.5, 0.0]);
    let far_foot = [0.0, 7.5, 0.0];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for style in [None, Some(EndStyle::Square), Some(EndStyle::RunOn)] {
            let whole = [[0.0, 5.0, 20.0], [0.0, 5.0, 0.0]];
            let want = chain(&one, &whole, proofs, style);
            for picks in [
                [low, high, foot, far_foot],
                [high, low, far_foot, foot],
                [far_foot, foot, low, high],
                [foot, high, far_foot, low],
            ] {
                let got = chain(&two, &picks, proofs, style);
                assert!(
                    (got - want).abs() < 1e-6,
                    "{proofs:?} {style:?} {picks:?}: {got}, not {want}"
                );
            }
        }
    }
}

/// The wall in two faces of one plane with a side turned in past its end, a round wider than what of the top
/// lies near the edge: the rule read at each end is one answer, however the two picks are grouped into asks,
/// and that of the wall in one piece.
#[test]
fn an_end_s_rule_does_not_depend_on_how_the_picks_are_grouped() {
    for sides in [[Next::ArcIn, Next::LineIn], [Next::LineIn, Next::ArcIn]] {
        let (one, two) = (between(sides), outlined(sides, &[5.0]));
        for r in [2.0, 9.0, 11.0] {
            let ask = |edges: Vec<scx_brep::EdgeId>| BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let rules = |b: &Brep, asks: &[BlendAsk]| -> Vec<(bool, OldRule)> {
                let read = with_settings(Proofs::Prove, |cx| {
                    // one pick alone would keep the top's far edge, several never do
                    let opts = BlendOptions {
                        edge_overflow: EdgeOverflow::RollPast,
                        ..BlendOptions::default()
                    };
                    blend_ends(b, asks, &opts, cx)
                });
                let mut of: Vec<_> = read
                    .unwrap()
                    .iter()
                    .map(|x| (x.point.y > 5.0, x.old_rule))
                    .collect();
                of.sort_by_key(|x| x.0);
                of
            };
            let [low, high] = [2.5, 7.5].map(|y| edge_at(&two, [0.0, y, 20.0]));
            let whole = rules(&one, &[ask(vec![edge_at(&one, [0.0, 5.0, 20.0])])]);
            for asks in [
                vec![ask(vec![low, high])],
                vec![ask(vec![high, low])],
                vec![ask(vec![low]), ask(vec![high])],
                vec![ask(vec![high]), ask(vec![low])],
            ] {
                assert_eq!(rules(&two, &asks), whole, "{sides:?} {r}: {asks:?}");
            }
        }
    }
}

/// An end that could not be read is not one whose rule is unknown: a square end the body shows there is
/// kept, and where it shows none the blend goes back by the rule before.
#[test]
fn a_square_end_shown_where_the_end_was_not_read_is_kept() {
    let b = plate(false, 5.0, FAR);
    let ask = [asked(&b, true, 2.0)];
    let mut end = with_settings(Proofs::Prove, |cx| {
        blend_ends(&b, &ask, &BlendOptions::default(), cx)
    })
    .unwrap()
    .remove(0);
    end.default = EndsNow::OnFace { plane: None };
    end.old_rule = OldRule::Unknown;
    end.choice = EndChoice::Offered;
    assert!(end.as_before(true) && end.as_before(false));
    end.choice = EndChoice::Unread(Box::new(PlanError::Stopped));
    assert!(!end.as_before(true) && end.as_before(false));
}

/// Reading the ends takes nothing from a blend asked for by nothing. Where stopping square is the same
/// blend, the one asked by name charges the reading of the ends on top of the other's work; the one asked for
/// by nothing charges none of it, and needs no larger a budget. On a block, where neither rule asks how an
/// edge goes on, the reading is all that parts the two.
#[test]
fn a_blend_that_asks_for_no_end_pays_for_no_reading() {
    let block = crate::sc::block([0.0; 3], [10.0, 15.0, 20.0]);
    let b = &block;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let on = |limit: Option<u64>, ends: EndStyle, read: bool| {
            let doc = Document::default();
            let mut settings = Settings::new().with_proofs(proofs);
            if let Some(limit) = limit {
                settings = settings.with_budget(limit);
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = [asked(b, true, 2.0)];
            if read {
                blend_ends(b, &ask, &all(ends), cx).unwrap();
                return Ok((0.0, cx.scratch.charged()));
            }
            blend_with(b, &ask, &all(ends), cx).map(|m| (vol(&m.done.body), m.done.report.work))
        };
        let case = format!("{proofs:?}");
        let (none, by_name) = (EndStyle::AsBefore, EndStyle::Square);
        let read = on(None, by_name, true).unwrap().1;
        let [(v, work), (w, named)] = [none, by_name].map(|x| on(None, x, false).unwrap());
        assert!((v - w).abs() < 1e-9, "{case}: {v}, {w}");
        assert!(read > 0, "{case}");
        assert!(
            named >= work + read,
            "{case}: {work} for nothing asked, {named} by name, {read} to read"
        );
        // the least budget each builds on
        let least = |ends: EndStyle| {
            let (mut short, mut enough) = (0, 1);
            while let Err(e) = on(Some(enough), ends, false) {
                assert_eq!(
                    e.kind(),
                    scx_num::error::ErrorKind::Exhausted,
                    "{case}: {e}"
                );
                (short, enough) = (enough, 2 * enough);
            }
            while enough - short > 1 {
                let mid = short.midpoint(enough);
                if on(Some(mid), ends, false).is_ok() {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            enough
        };
        let [a, b] = [none, by_name].map(least);
        assert!(a <= b, "{case}: least budget {a}, asked by name {b}");
    }
}

/// Where no style gives what the rule before does, that rule can't stand beside a style asked by name: the
/// request is refused before anything is built, naming the end that keeps it. Left out everywhere, it builds.
#[test]
fn a_rule_no_style_gives_is_refused_beside_one_asked_by_name() {
    use crate::kinked_wall_past_arc::{RC, arc_top, plate};
    // a hollow arc run on over the walls past both its ends
    let b = plate(&Frame::WORLD, RC, 0.0);
    let asks = [BlendAsk {
        edges: vec![arc_top(&b, &Frame::WORLD, RC)],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let build =
        |opts: &BlendOptions| with_settings(Proofs::Prove, |cx| blend_with(&b, &asks, opts, cx));
    let ends = with_settings(Proofs::Prove, |cx| {
        blend_ends(&b, &asks, &BlendOptions::default(), cx)
    })
    .unwrap();
    assert_eq!(ends.len(), 2);
    for (asked, left) in [(0, 1), (1, 0)] {
        let left = &ends[left];
        assert!(
            matches!(left.old_rule, OldRule::NoEquivalent { .. }),
            "{left:?}"
        );
        let opts = BlendOptions {
            end_at: vec![EndAt {
                edge: ends[asked].edge,
                vertex: ends[asked].vertex,
                style: EndStyle::Square,
            }],
            ..BlendOptions::default()
        };
        match build(&opts) {
            Err(InsertError::EndStyle { edge, vertex, why }) => {
                assert_eq!((edge, vertex), (left.edge, left.vertex));
                assert_eq!(why, EndAtWhy::RuleBefore(left.old_rule));
                assert_eq!(why.code(), "blend_end_at_rule_before");
            }
            other => panic!("{other:?}"),
        }
    }
    assert!(build(&BlendOptions::default()).is_ok());
}

/// What an application writes of a blend's ends, and the choices it reads back.
fn saved(ends: &[EndRecord]) -> String {
    let line = |x: &EndRecord| {
        let (edge, vertex) = (x.edge.raw(), x.vertex.raw());
        format!("{edge} {vertex} {}\n", x.style.code())
    };
    ends.iter().map(line).collect()
}

fn loaded(text: &str) -> BlendOptions {
    let one = |line: &str| {
        let mut words = line.split(' ');
        let mut id = || words.next().unwrap().parse::<u32>().unwrap();
        let (edge, vertex) = (id(), id());
        EndAt {
            edge: scx_brep::EdgeId::from_raw(edge),
            vertex: scx_brep::VertexId::from_raw(vertex),
            style: EndStyle::from_code(words.next().unwrap()).unwrap(),
        }
    };
    BlendOptions {
        end_at: text.lines().map(one).collect(),
        ..BlendOptions::default()
    }
}

/// A round saved with its ends' rules, loaded, built, changed to another size and back: the first body
/// again, by the same rules.
fn there_and_back(name: &str, b: &Brep, ask: &BlendAsk, [r, other]: [f64; 2], opts: &BlendOptions) {
    let build = |r: f64, opts: &BlendOptions| {
        let ask = BlendAsk {
            size: Size::Radius(Length::from_mm(r)),
            ..ask.clone()
        };
        with_settings(Proofs::Prove, |cx| blend_with(b, &[ask], opts, cx))
            .unwrap_or_else(|e| panic!("{name} r {r}: {e}"))
    };
    let first = build(r, opts);
    assert!(!first.ends.is_empty(), "{name}");
    let again = build(r, &loaded(&saved(&first.ends)));
    assert_eq!(said(&first), said(&again), "{name}, loaded");
    let sized = build(other, &loaded(&saved(&again.ends)));
    let styles = |m: &Blended| m.ends.iter().map(|x| x.style).collect::<Vec<_>>();
    assert_eq!(styles(&sized), styles(&first), "{name}, r {other}");
    let back = build(r, &loaded(&saved(&sized.ends)));
    assert_eq!(said(&first), said(&back), "{name}, back");
}

/// The bodies whose old ends no style gives keep them: the three curvature-continuous rounds of row
/// `PF9032` that run on over a fin, the round along a groove's floor of row `PF9719`, and that of row
/// `PF9766`, its ramp turned a hair from the floor. A straight run-on is refused on each.
#[test]
fn a_saved_rule_builds_the_same_body_after_a_change_and_back() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let round = |edge, r: f64, section| BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section,
    };
    let mut bodies = Vec::new();
    for (eps, r) in [(1e-5_f64, 0.1_f64), (1e-5, 1.0), (5e-5, 0.1)] {
        use crate::kinked_wall_past_arc::{RC, arc_top, plate};
        let b = plate(&Frame::WORLD, RC, eps);
        let edge = arc_top(&b, &Frame::WORLD, RC);
        // the other of the table's sizes that this kink runs on at, or the circle's own
        let other = if (eps, r) == (1e-5, 0.1) { 1.0 } else { 0.1 };
        let to = if (r - other).abs() < 1e-9 {
            0.11
        } else {
            other
        };
        bodies.push((format!("kink {eps}, r {r}"), b, round(edge, r, g2), [r, to]));
    }
    for (name, kink) in [("groove", 0.0), ("groove, turned", 5e-10)] {
        let (b, edge) = crate::groove_floor_end::grooved(60.0, kink);
        bodies.push((
            name.into(),
            b,
            round(edge, 1.5, Section::Circle),
            [1.5, 1.4],
        ));
    }
    for (name, b, ask, sizes) in &bodies {
        there_and_back(name, b, ask, *sizes, &BlendOptions::default());
        let on = with_settings(Proofs::Prove, |cx| {
            blend_with(b, core::slice::from_ref(ask), &all(EndStyle::RunOn), cx)
        });
        match on {
            Err(InsertError::RunOn { why, .. }) => {
                let refused = [RunOnWhy::NotStraight, RunOnWhy::Section];
                assert!(refused.contains(&why), "{name}: {why:?}");
            }
            other => panic!("{name}: {other:?}"),
        }
    }
    // and a partial choice: the end left out keeps its rule beside the one asked
    let b = between([Next::ArcIn, Next::ArcIn]);
    let edge = edge_at(&b, [0.0, 5.0, 20.0]);
    let near = with_settings(Proofs::Prove, |cx| {
        blend_ends(&b, &[asked(&b, true, 2.0)], &BlendOptions::default(), cx)
    })
    .unwrap()
    .into_iter()
    .find(|x| x.point.y < 5.0)
    .unwrap();
    let opts = BlendOptions {
        end_at: vec![EndAt {
            edge: near.edge,
            vertex: near.vertex,
            style: EndStyle::Square,
        }],
        ..BlendOptions::default()
    };
    there_and_back(
        "one end asked",
        &b,
        &round(edge, 2.0, Section::Circle),
        [2.0, 2.5],
        &opts,
    );
}
