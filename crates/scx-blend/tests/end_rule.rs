// Written for solidcorex. Apache-2.0.
//! What the end style decides where an opening widens behind the wall its picked edge ends on (row
//! PF11166, Brett D193): [`EndStyle::Square`] stops on that wall's plane at every size and says that the
//! ceiling behind stays, [`EndStyle::AsBefore`] keeps the rule before.
//!
//! A wall x 0 to 3 has an opening z 15 to 45. Its top edge at x = 0 ends on a front skin 1 thick; behind
//! it the opening widens. Two shapes: a recess with a far wall, and sides that fold back. What a
//! stopped blend takes off is `int_0^3 h(x) w(x) dx`, `h` its height at `x` and `w` the distance between
//! the two front planes there, carried on to the wall's far side.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndAt, EndStyle, Size, WallFoot, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::Stop;
use scx_surface::blend::Section;

use crate::past_first_blend as notch;
use crate::sc::{block, cut, edge_at, extrude_xy, mm, polygon, sound, union, vol};

/// The slope of the fold's front: tan 22.5 degrees.
const K: f64 = core::f64::consts::SQRT_2 - 1.0;
const TOP: [f64; 3] = [0.0, 0.0, 45.0];
const FEET: [WallFoot; 2] = [WallFoot::Stop, WallFoot::CutUnder];

/// The opening behind the skin goes out to a wall `w` farther at y > 0.
fn recess(w: f64) -> Brep {
    let wall = block([0.0, -30.0, 0.0], [3.0, 100.0, 60.0]);
    let a = cut(&wall, &block([-1.0, -15.0, 15.0], [5.0, 30.0, 30.0]));
    cut(&a, &block([1.0, 14.0, 15.0], [3.0, 1.0 + w, 30.0]))
}

/// The sides close in to x = 1 at the slope `K` and go out at 45 degrees past it.
fn fold() -> Brep {
    let (a, m) = (15.0 + K, 15.0 - K);
    let half = [[-1.0, a], [1.0, m], [4.0, m + 3.0]];
    let other = half.map(|[x, y]| [x, -y]);
    let sides: Vec<[f64; 2]> = other.into_iter().chain(half.into_iter().rev()).collect();
    let wall = block([0.0, -30.0, 0.0], [3.0, 60.0, 60.0]);
    cut(&wall, &extrude_xy(polygon(&sides), vec![], 15.0, 45.0))
}

/// The height of the blend at `x`: a chamfer's, or a round's, one larger than the wall is thick keeping
/// the ceiling's far edge.
fn height(round: bool, d: f64, x: f64) -> f64 {
    if !round {
        return (d - x).max(0.0);
    }
    let over = |x: f64| {
        let left = (d - x).max(0.0);
        (d * d - left * left).sqrt()
    };
    let top = if d > 3.0 { over(3.0) } else { d };
    top - over(x)
}

/// What a stopped blend takes off, `w` the distance between the front planes at x = 0, closing in by `k`
/// a unit on each side.
fn stopped(round: bool, d: f64, (w, k): (f64, f64)) -> f64 {
    let (n, deep) = (4000_u32, d.min(3.0));
    // steps that close up at the edge, where a round stands upright, with Simpson's weights
    let at = |i: u32| {
        let t = f64::from(i) / f64::from(n);
        let x = deep * t * t;
        height(round, d, x) * (w - 2.0 * k * x) * 2.0 * deep * t
    };
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * at(i))
        .sum();
    (at(0) + inner + at(n)) / f64::from(3 * n)
}

type Made = (f64, Vec<Warning>);

fn go(
    b: &Brep,
    p: [f64; 3],
    (round, d): (bool, f64),
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<(Brep, Made), String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, p)],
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
    let made = blend_with(b, &[ask], opts, &mut cx).map_err(|e| e.to_string())?;
    let body = made.done.body;
    sound(&format!("{d} {opts:?}"), &body);
    let off = vol(b) - vol(&body);
    Ok((body, (off, made.done.report.warnings)))
}

fn styled(ends: EndStyle, wall_foot: WallFoot) -> BlendOptions {
    BlendOptions {
        ends,
        wall_foot,
        ..BlendOptions::default()
    }
}

/// The ends named as stopped at: their y, and how far the ceiling goes on there.
fn stops(b: &Brep, p: [f64; 3], said: &[Warning]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for w in said {
        if let WarningKind::BlendStoppedAtEnd { end, face, by } = w.kind {
            assert_eq!(w.entity, Entity::Edge(edge_at(b, p)));
            let ceiling = b.face(face).unwrap();
            let level = |u: scx_brep::Use<'_>| (u.end().point().z - 45.0).abs() < 1e-9;
            assert!(
                ceiling.uses().all(level),
                "the face that stays is the ceiling"
            );
            let by = by.expect("read on straight feet").mm();
            out.push((b.vertex(end).unwrap().point().y, by));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Both shapes, chamfers and rounds that fit on the wall and that are deeper than it is thick, both
/// wall-foot settings and both proof modes.
#[test]
fn a_blend_that_stops_ends_on_the_front_plane_at_every_size() {
    let out = |x: f64| (1.0 + K) * (x - 1.0) / (1.0 + K * K).sqrt();
    let mut wrong = Vec::new();
    for round in [false, true] {
        for d in [0.5_f64, 1.5, 2.8, 3.0, 3.1, 4.0] {
            let far = |w: f64| if d > 1.0 { vec![(15.0, w)] } else { vec![] };
            let both = if d > 1.0 {
                [-15.0, 15.0].map(|y| (y, out(d.min(3.0)))).to_vec()
            } else {
                vec![]
            };
            let shapes = [
                ("recess 5", recess(5.0), (30.0, 0.0), far(5.0)),
                ("recess 40", recess(40.0), (30.0, 0.0), far(40.0)),
                ("fold", fold(), (30.0, K), both),
            ];
            for (name, b, span, ends) in shapes {
                let want = stopped(round, d, span);
                for foot in FEET {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let opts = styled(EndStyle::Square, foot);
                        let tag = format!("{name} round {round} {d} {foot:?} {proofs:?}");
                        match go(&b, TOP, (round, d), &opts, proofs) {
                            Ok((_, (off, said))) => {
                                let at = stops(&b, TOP, &said);
                                let same = at.len() == ends.len()
                                    && at.iter().zip(&ends).all(|(a, b)| {
                                        (a.0 - b.0).abs() < 1e-9 && (a.1 - b.1).abs() < 2e-5
                                    });
                                if (off - want).abs() > 1e-6 || !same {
                                    wrong.push(format!("{tag}: {off} {want} {at:?} {ends:?}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{tag}: {want}: {e}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The rule before stays what saved features are rebuilt with: a blend that fits stops and says nothing, one
/// deeper than the wall is thick runs on and says that. The volumes run on main before the setting did.
#[test]
fn the_rule_before_is_as_it_was() {
    for (name, b, d, want, ran) in [
        ("fold", fold(), 2.8, 114.569_061, 0),
        ("fold", fold(), 3.1, 144.236_207, 2),
        ("recess 5", recess(5.0), 2.5, 93.75, 0),
        ("recess 5", recess(5.0), 3.1, 155.0, 1),
        ("recess 40", recess(40.0), 3.1, 232.0, 1),
    ] {
        let at = edge_at(&b, TOP);
        let single = |v| EndAt {
            edge: at,
            vertex: v,
            style: EndStyle::AsBefore,
        };
        for foot in FEET {
            let [u, v] = b.edge(at).unwrap().ends();
            let alone = BlendOptions {
                end_at: vec![single(u), single(v)],
                ..styled(EndStyle::Square, foot)
            };
            for opts in [styled(EndStyle::AsBefore, foot), alone] {
                let (_, (off, said)) = go(&b, TOP, (false, d), &opts, Proofs::Sample).unwrap();
                assert!((off - want).abs() < 1e-6, "{name} {d} {foot:?}: {off}");
                assert!(stops(&b, TOP, &said).is_empty(), "{name} {d}: {said:?}");
                let on = |w: &&Warning| matches!(w.kind, WarningKind::BlendRanPastEnd { .. });
                assert_eq!(said.iter().filter(on).count(), ran, "{name} {d}: {said:?}");
            }
        }
    }
}

/// One request, one end by each rule: the ceiling's end at y = 15 follows as before, the other stops.
#[test]
fn an_end_can_keep_the_rule_before_beside_one_that_stops() {
    let b = fold();
    let edge = edge_at(&b, TOP);
    let ends = b.edge(edge).unwrap().ends();
    for v in ends {
        let opts = BlendOptions {
            end_at: vec![EndAt {
                edge,
                vertex: v,
                style: EndStyle::AsBefore,
            }],
            ..styled(EndStyle::Square, WallFoot::Stop)
        };
        let (_, (off, said)) = go(&b, TOP, (false, 3.1), &opts, Proofs::Sample).unwrap();
        // half of each: the body is the same both sides of y = 0
        let want = 0.5 * (stopped(false, 3.1, (30.0, K)) + 144.236_207);
        assert!((off - want).abs() < 1e-6, "{off} {want}");
        let at = stops(&b, TOP, &said);
        let y = b.vertex(v).unwrap().point().y;
        assert!(at.len() == 1 && (at[0].0 + y).abs() < 1e-9, "{at:?}");
    }
}

/// The order of the list of ends tells nothing. A pocket 20 by 20 open at z = 0, two walls across from each
/// other chamfered by 1 and by a half, then the edge between them by 2: an end by the rule before goes on
/// below the first chamfer of `c` there and takes `(2 - c)^3 / 6` more than one that stops on its plane.
#[test]
fn the_styles_of_two_ends_stand_in_any_order() {
    let hole = block([10.0, 10.0, -10.0], [20.0, 20.0, 11.0]);
    let mut b = cut(&block([0.0, 0.0, -20.0], [40.0, 40.0, 20.0]), &hole);
    let plain = BlendOptions::default();
    for (x, c) in [(10.0, 1.0), (30.0, 0.5)] {
        (b, _) = go(&b, [x, 20.0, 0.0], (false, c), &plain, Proofs::Prove).unwrap();
    }
    let top = [20.0, 10.0, 0.0];
    let edge = edge_at(&b, top);
    let end = |x: f64| {
        let mut ends = b.edge(edge).unwrap().ends().into_iter();
        ends.find(|&v| (b.vertex(v).unwrap().point().x - x).abs() < 1e-9)
            .unwrap()
    };
    let [one, half] = [9.0, 30.5].map(end);
    let more = |c: f64| (2.0 - c) * (2.0 - c) * (2.0 - c) / 6.0;
    // int_0^2 (2 - s)(21.5 - 2 s) ds
    let stop = 121.0 / 3.0;
    let (old, new) = (EndStyle::AsBefore, EndStyle::Square);
    for (styles, want) in [
        ([new, new], stop),
        ([old, new], stop + more(1.0)),
        ([new, old], stop + more(0.5)),
        ([old, old], stop + more(1.0) + more(0.5)),
    ] {
        let list = [(one, styles[0]), (half, styles[1])];
        let mut end_at: Vec<EndAt> = (list.into_iter())
            .map(|(vertex, style)| EndAt {
                edge,
                vertex,
                style,
            })
            .collect();
        for _ in 0..2 {
            end_at.reverse();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let opts = BlendOptions {
                    end_at: end_at.clone(),
                    ..styled(EndStyle::Square, WallFoot::Stop)
                };
                let (_, (off, _)) = go(&b, top, (false, 2.0), &opts, proofs).unwrap();
                assert!((off - want).abs() < 1e-7, "{off} {want} {end_at:?}");
            }
        }
    }
}

/// The order of blends tells in a result that stops: the sides' own chamfers first make the fold the top
/// edge's chamfer then stops on, and that is said; made last there is nothing to say.
#[test]
fn the_order_of_blends_is_said_where_a_blend_stops() {
    let r2 = core::f64::consts::SQRT_2;
    let m = 16.0 - r2;
    let sides = [
        [-1.0, 2.0 - m],
        [4.0, -m - 3.0],
        [4.0, m + 3.0],
        [-1.0, m - 2.0],
    ];
    let wall = block([0.0, -30.0, 0.0], [3.0, 60.0, 60.0]);
    let plain = cut(&wall, &extrude_xy(polygon(&sides), vec![], 15.0, 45.0));
    let ups = [[0.0, 15.0 - r2, 30.0], [0.0, r2 - 15.0, 30.0]];
    let opts = styled(EndStyle::Square, WallFoot::Stop);
    let run = |order: &[([f64; 3], f64)]| {
        let (mut b, mut said) = (plain.clone(), 0);
        for &(p, d) in order {
            let (next, (_, notes)) = go(&b, p, (false, d), &opts, Proofs::Sample).unwrap();
            said += stops(&b, p, &notes).len();
            b = next;
        }
        (vol(&b), said)
    };
    let [one, other] = ups.map(|p| (p, r2));
    let (sides_only, _) = run(&[one, other]);
    // what the top edge's chamfer takes off beside what the sides' take
    for (order, want, says) in [
        ([one, other, (TOP, 2.8)], 114.569_061, 2),
        ([(TOP, 2.8), one, other], 117.318_292, 0),
    ] {
        let (left, said) = run(&order);
        let off = sides_only - left;
        assert!((off - want).abs() < 1e-5, "{order:?}: {off}");
        assert_eq!(said, says, "{order:?}");
    }
}

/// A notch whose first blend is a chamfer: the second one, however deep, stops on that chamfer's plane. The
/// integral stands in `past_first_blend`. On one lean the notch's floor comes up to the second chamfer's
/// contact a little before the edge's other end: cut under, it is what the integral has; with the floor kept,
/// it is refused there, for the plane at this end says nothing of that one.
#[test]
fn a_blend_in_a_notch_stops_on_the_plane_of_the_chamfer_before_it() {
    let (mut wrong, mut refused) = (Vec::new(), 0);
    for (lean, proofs) in notch::LEANS
        .into_iter()
        .flat_map(|l| [Proofs::Sample, Proofs::Prove].map(|p| (l, p)))
    {
        let e = notch::axes(lean);
        let b = notch::block(e);
        for cuts in [
            [(1.0, true), (2.0, true)],
            [(1.0, true), (2.0, false)],
            [(1.0, true), (0.5, true)],
            [(1.0, true), (1.4, true)],
            [(1.0, true), (1.01, true)],
            [(1.0, true), (1.2, true)],
            [(1.0, true), (1.1, false)],
            [(2.0, true), (4.0, true)],
        ] {
            let square = |foot| (proofs, EndStyle::Square, foot);
            let style = square(WallFoot::Stop);
            let first = notch::blended_as(&b, notch::top_edge(&b, e[0]), cuts[0], style);
            let (first, _) = first.unwrap();
            let want = notch::taken_by(e, cuts, Some(0));
            for style in FEET.map(square) {
                match notch::blended_as(&first, notch::top_edge(&first, e[1]), cuts[1], style) {
                    Ok((body, said)) => {
                        let got = notch::volume_of(&b) - notch::volume_of(&body);
                        let widens = notch::depth(e[1], cuts[1]) > notch::depth(e[0], cuts[0]);
                        if (got - want).abs() > 3e-8 || (said == 1) != widens {
                            wrong.push(format!("{lean:?} {cuts:?} {style:?}: {got} {want} {said}"));
                        }
                    }
                    Err(e) => {
                        let floor =
                            (lean, cuts) == ([-8.0, -13.5, 2.0], [(2.0, true), (4.0, true)]);
                        if floor
                            && style.2 == WallFoot::Stop
                            && e.contains("into the body's material")
                        {
                            refused += 1;
                        } else {
                            wrong.push(format!("{lean:?} {cuts:?} {style:?}: {want}: {e}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert_eq!(refused, 2);
}

/// The five notches of rows PF11166 and PF11376, each a chamfer and a second blend that reaches past it. The
/// one that reaches less far first: the other stops on its plane, a wedge of the wall stays, and that is said.
/// The other way round nothing stands in front, both come out whole, and there is nothing to say.
#[test]
fn the_five_notches_give_what_stop_means_in_either_order() {
    let mut wrong = Vec::new();
    for (lean, side, back) in [
        ([15.0, 10.0, -20.0], (0.3, true), (1.0, false)),
        ([15.0, 10.0, -20.0], (0.5, true), (3.0, false)),
        ([15.0, 10.0, -20.0], (0.5, true), (3.0, true)),
        ([12.0, -18.0, 5.0], (0.5, true), (3.0, true)),
        ([-20.0, 15.0, 30.0], (4.0, true), (1.0, true)),
    ] {
        // the notch lies at x > 0, y < 0 of its own axes
        let [x, y, z] = notch::axes(lean);
        let e = [y * -1.0, x, z];
        let (b, cuts) = (notch::block(e), [side, back]);
        let short = usize::from(side.0 > back.0);
        for (first, stops_at) in [(short, 1), (1 - short, 0)] {
            let want = notch::taken_by(e, cuts, (stops_at == 1).then_some(first));
            let (mut body, mut said) = (b.clone(), 0);
            for k in [first, 1 - first] {
                let edge = notch::top_edge(&body, e[k]);
                let style = (Proofs::Sample, EndStyle::Square, WallFoot::Stop);
                match notch::blended_as(&body, edge, cuts[k], style) {
                    Ok((next, n)) => (body, said) = (next, said + n),
                    Err(e) => wrong.push(format!("{lean:?} {cuts:?} {first}: {e}")),
                }
            }
            let got = notch::volume_of(&b) - notch::volume_of(&body);
            if (got - want).abs() > 3e-8 || said != stops_at {
                wrong.push(format!("{lean:?} {cuts:?} {first}: {got} {want}, {said}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Every face on a net: a blend deeper than the wall is thick ends there too. (One that fits is refused by
/// name beside an opening on nets, in every style.)
#[test]
fn a_deep_blend_that_stops_does_so_on_nets_too() {
    for (b, span) in [(recess(5.0), (30.0, 0.0)), (fold(), (30.0, K))] {
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for cut @ (round, d) in [(false, 3.1), (true, 3.1)] {
            let want = stopped(round, d, span);
            let opts = styled(EndStyle::Square, WallFoot::Stop);
            let (_, (off, said)) = go(&nets, TOP, cut, &opts, Proofs::Sample).unwrap();
            assert!((off - want).abs() < 1e-6, "{cut:?}: {off} {want}");
            assert!(!stops(&nets, TOP, &said).is_empty(), "{cut:?}");
        }
    }
}

/// One side of the opening widens behind its front and the other is square, the blend as large as the wall
/// is thick or near it: its contact is the ceiling's far edge at 3.
#[test]
fn a_blend_as_large_as_the_wall_stops_beside_one_square_side() {
    let mut wrong = Vec::new();
    // the front's depth and slope, then the back: a slope, or a step 0.2 out
    for (depth, m, back) in [
        (2.2, -0.2, Some(0.31)),
        (2.2, -0.6, Some(0.31)),
        (2.2, -0.6, Some(1.0)),
        (0.4, -0.6, None),
        (1.0, -0.6, None),
        (2.2, -0.2, None),
        (2.2, -0.6, None),
    ] {
        let y = 15.0 + m * depth;
        let mut side = vec![[-1.0, 15.0 - m], [depth, y]];
        match back {
            Some(k) => side.push([4.0, y + k * (4.0 - depth)]),
            None => side.extend([[depth, y + 0.2], [4.0, y + 0.2]]),
        }
        side.extend([[4.0, -15.0], [-1.0, -15.0]]);
        side.reverse();
        let wall = block([0.0, -30.0, 0.0], [3.0, 60.0, 60.0]);
        let b = cut(&wall, &extrude_xy(polygon(&side), vec![], 15.0, 45.0));
        for foot in FEET {
            for cut @ (round, d) in [(true, 2.9), (true, 3.0), (true, 3.1), (false, 3.0)] {
                let want = stopped(round, d, (30.0, -0.5 * m));
                match go(
                    &b,
                    TOP,
                    cut,
                    &styled(EndStyle::Square, foot),
                    Proofs::Sample,
                ) {
                    Ok((_, (off, _))) if (off - want).abs() < 1e-6 => {}
                    Ok((_, (off, _))) => {
                        wrong.push(format!(
                            "{depth} {m} {back:?} {foot:?} {cut:?}: {off} {want}"
                        ));
                    }
                    Err(e) => wrong.push(format!(
                        "{depth} {m} {back:?} {foot:?} {cut:?}: {want}: {e}"
                    )),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A straight run along x from the wall that ends it at x = 0 to the outer side of the part at x = 10, whose
/// normal is that wall's own: `cut` is taken out of the top, or a boss stands on it, `wide` at x = `at`.
fn between_like_planes(at: f64, wide: f64, boss: bool) -> Brep {
    let wall = block([-5.0, -5.0, -10.0], [5.0, 15.0, 15.0]);
    let run = block([-1.0, 0.0, -10.0], [11.0, 10.0, 10.0]);
    let b = union(&wall, &run);
    let from = |z: f64| block([at - 0.5 * wide, 0.5, z], [wide, 2.5, 4.0]);
    if boss {
        union(&b, &from(-0.5))
    } else {
        cut(&b, &from(-3.0))
    }
}

/// What stands across a blend's contact between its two ends is in the blend's way, seen from either of them.
/// The far end is the part's outer side: all of the run is behind that plane, and it is no wall to stop on. The
/// styles differ at none of these ends, so a blend that stops is the one of the rule before, or both are refused.
#[test]
fn what_stands_between_the_ends_is_not_left_out_by_the_far_one() {
    let mut wrong = Vec::new();
    for at in [2.0, 5.0, 8.0] {
        for boss in [false, true] {
            let b = between_like_planes(at, 0.4, boss);
            let p = [0.3, 0.0, 0.0];
            let edge = edge_at(&b, p);
            for cut @ (round, d) in [(false, 1.0), (true, 1.0), (false, 0.4)] {
                let run = |opts: &BlendOptions| {
                    [Proofs::Sample, Proofs::Prove].map(|x| go(&b, p, cut, opts, x).map(|x| x.1.0))
                };
                let before = run(&styled(EndStyle::AsBefore, WallFoot::Stop));
                let mut each = vec![styled(EndStyle::Square, WallFoot::Stop)];
                for v in b.edge(edge).unwrap().ends() {
                    each.push(BlendOptions {
                        end_at: vec![EndAt {
                            edge,
                            vertex: v,
                            style: EndStyle::AsBefore,
                        }],
                        ..styled(EndStyle::Square, WallFoot::Stop)
                    });
                }
                // the band along the whole run, less what the pocket had taken of it
                let open = |y: f64| height(round, d, y) * if y > 0.5 && !boss { 9.6 } else { 10.0 };
                let n = 200_000_u32;
                let step = d / f64::from(n);
                let want: f64 = (0..n)
                    .map(|i| open((f64::from(i) + 0.5) * step) * step)
                    .sum();
                for opts in each {
                    for (got, was) in run(&opts).into_iter().zip(&before) {
                        let same = match (&got, was) {
                            (Ok(a), Ok(b)) => (a - b).abs() < 1e-9,
                            (Err(_), Err(_)) => true,
                            _ => false,
                        };
                        let right = boss || got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-5);
                        if !same || !right {
                            wrong.push(format!(
                                "{at} boss {boss} {cut:?} {:?}: {got:?}, before {was:?}, {want}",
                                opts.end_at
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Behind the front the opening widens to a wall, deeper than the contact reaches there, and a pocket in the
/// ceiling crosses the contact on the way. Such a pocket is refused by the rule before too, with no recess
/// behind the front as well: a blend that stops is the right one or refused for the pocket, never one that
/// takes the pocket for a part of the wall behind the plane.
#[test]
fn a_pocket_on_the_way_counts_and_the_wall_behind_the_plane_does_not() {
    let mut wrong = Vec::new();
    for y in [-10.0, 0.0, 10.0] {
        let b = cut(&recess(5.0), &block([1.5, y - 0.2, 44.0], [1.1, 0.4, 6.0]));
        let p = [0.0, 5.0, 45.0];
        let want = stopped(false, 2.0, (30.0, 0.0)) - 0.5 * 0.5 * 0.5 * 0.4;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match go(
                &b,
                p,
                (false, 2.0),
                &styled(EndStyle::Square, WallFoot::Stop),
                proofs,
            ) {
                Ok((_, (off, said))) => {
                    if (off - want).abs() > 1e-6 || stops(&b, p, &said).len() != 1 {
                        wrong.push(format!("{y} {proofs:?}: {off} {want} {said:?}"));
                    }
                }
                Err(e) => {
                    let before = styled(EndStyle::AsBefore, WallFoot::Stop);
                    let was = go(&b, p, (false, 2.0), &before, proofs).map(|x| x.1.0);
                    if was.as_ref().err() != Some(&e) {
                        wrong.push(format!("{y} {proofs:?}: {want}: {e}, before {was:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Behind the front the wall runs out to an open side of the ceiling, and neither ends the blend for sure: how
/// far the opening goes on is not known. A blend that stops there does so on the plane, and says that the
/// ceiling may go on, by no distance.
#[test]
fn an_opening_that_is_not_read_is_said_to_be_so() {
    let opening = |far: f64| {
        [
            [-1.0, far],
            [5.0, far],
            [5.0, 25.0],
            [3.25, 25.0],
            [3.0, 18.0],
            [1.0, 15.0],
            [-1.0, 15.0],
        ]
    };
    let wall = block([0.0, -30.0, 0.0], [4.0, 70.0, 60.0]);
    // the wall behind the front stands as far as (3, 18), and past it the part is open from top to bottom
    let slot = extrude_xy(
        polygon(&[[3.0, 18.0], [3.25, 25.0], [2.6, 25.0]]),
        vec![],
        -1.0,
        61.0,
    );
    let b = cut(&wall, &slot);
    let b = cut(
        &b,
        &extrude_xy(polygon(&opening(-31.0)), vec![], 15.0, 45.0),
    );
    let p = [0.0, 0.0, 45.0];
    let opts = styled(EndStyle::Square, WallFoot::Stop);
    let (_, (off, said)) = go(&b, p, (false, 3.5), &opts, Proofs::Sample).unwrap();
    assert!((off - 0.5 * 3.5 * 3.5 * 45.0).abs() < 1e-6, "{off}");
    let blind = |w: &Warning| match w.kind {
        WarningKind::BlendStoppedAtEnd { end, by, .. } => {
            Some((b.vertex(end).unwrap().point().y, by.is_none()))
        }
        _ => None,
    };
    let at: Vec<(f64, bool)> = said.iter().filter_map(blind).collect();
    assert!(at.len() == 1 && at[0].1, "{said:?}");
    assert!((at[0].0 - 15.0).abs() < 1e-9, "{said:?}");
}
