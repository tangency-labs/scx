// Written for solidcorex. Apache-2.0.
//! The one reading of what the openings do at the ends of a blend ([`super::widening`], row `PF11166`): what
//! it says past a seam, and what it costs.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::borrow::Cow;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, LoopRecord, UseGeom};
use scx_brep::{VertexId, VertexRecord};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::shut_in::shut_in;
use super::{InsertError, feet_behind, over_the_opening, step_read, step_within, widening};
use crate::ends::{Openings, in_order};
use crate::flat::Halt;
use crate::outline::line_edge_paid;
use crate::{
    BlendAsk, BlendEnd, BlendOptions, Chamfer, EdgeOverflow, EndAt, EndStyle, RunOnWhy, Size,
};

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The prism over the straight sides through `ring`, from `z` to `z` higher.
fn prism(ring: &[[f64; 2]], [from, to]: [f64; 2]) -> Brep {
    let at = |k: usize| Point2::new(ring[k % ring.len()][0], ring[k % ring.len()][1]);
    let outer = (0..ring.len()).map(|k| Segment::line(at(k), at(k + 1)));
    let region = Region::new(
        outer.collect(),
        Vec::new(),
        Document::default().resolution(),
    );
    let made = with(|cx| {
        scx_make::extrude(
            &region.unwrap(),
            &Frame::WORLD,
            Span::new(mm(from), mm(to)),
            cx,
        )
    });
    made.unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge with `p` on it.
fn edge_on(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let on = |e: &scx_brep::Edge<'_>| {
        let [a, c] = [e.start().point(), e.end().point()];
        (p.distance(a) + p.distance(c) - a.distance(c)).abs() < 1e-9
    };
    b.edges().find(on).unwrap().id()
}

fn vertex_at(b: &Brep, p: [f64; 3]) -> VertexId {
    let p = Point3::new(p[0], p[1], p[2]);
    let mut all = b.vertices();
    all.find(|v| v.point().distance(p) < 1e-9).unwrap().id()
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn square() -> BlendOptions {
    BlendOptions {
        ends: EndStyle::Square,
        ..BlendOptions::default()
    }
}

/// `use_` of the edge with its image drawn anew on the plane of `frame`.
fn on_plane(b: &Brep, use_: &EdgeUse, over: Extent1d, frame: &Frame) -> EdgeUse {
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    } = b.edge(use_.edge).unwrap().shape()
    else {
        panic!("a straight edge");
    };
    let (p, d) = (
        frame.to_local(line.origin()),
        frame.dir_to_local(line.direction()),
    );
    let image = Line2::new(Point2::new(p.x, p.y), Vec2::new(d.x, d.y)).unwrap();
    let geom = UseGeom::Pcurve {
        curve: Curve2::Line(image),
        interval: over,
    };
    EdgeUse::new(use_.edge, use_.sense, geom)
}

/// The recess of `tests/end_rule.rs` open at the top, its floor at z = 30 and its front one face: a slit runs
/// down that face from the middle of the floor's front edge to z = 20, both its sides that face, and parts the
/// edge in two there as a support's own seam does.
fn slit() -> Brep {
    let outline = [
        [0.0, 0.0],
        [0.0, -30.0],
        [3.0, -30.0],
        [3.0, 70.0],
        [0.0, 70.0],
    ];
    let opening = [
        [-1.0, -15.0],
        [5.0, -15.0],
        [5.0, 20.0],
        [1.0, 20.0],
        [1.0, 15.0],
        [-1.0, 15.0],
    ];
    let b = cut(
        &prism(&outline, [0.0, 60.0]),
        &prism(&opening, [30.0, 61.0]),
    );
    let s = edge_on(&b, [0.0, 0.0, 10.0]);
    let faces: Vec<FaceId> = b.edge(s).unwrap().fins().map(|f| f.face).collect();
    let &[f, g] = &faces[..] else {
        panic!("{faces:?}");
    };
    let foot = vertex_at(&b, [0.0, 0.0, 0.0]);
    let geom = b.edge(s).unwrap();
    let EdgeShape::Curve { interval, .. } = geom.shape() else {
        panic!("a curve");
    };
    let down_first = geom.start().id() == foot;
    // two thirds of it are cut off from below
    let part = |t: f64| interval.min() + t * (interval.max() - interval.min());
    let over = if down_first {
        Extent1d::new(part(2.0 / 3.0), part(1.0))
    } else {
        Extent1d::new(part(0.0), part(1.0 / 3.0))
    }
    .unwrap();
    let mut d = b.edit();
    let other = d.merge_face(g, f).unwrap();
    let tip = VertexRecord::new(Point3::new(0.0, 0.0, 20.0));
    let tip = d.add_vertex(tip).unwrap();
    let edge = d.edge_mut(s).unwrap();
    edge.ends[usize::from(!down_first)] = tip;
    if let EdgeShape::Curve { interval, .. } = &mut edge.shape {
        *interval = over;
    }
    d.edit_face(f, |face| {
        let Surface::Plane(plane) = &face.surface else {
            panic!("no plane");
        };
        let frame = *plane.frame();
        // each half's loop from past the slit on, the slit last
        let mut halves = [&face.loops, &other.loops].map(|loops| {
            let [one] = &loops[..] else {
                panic!("one loop");
            };
            let mut uses = one.uses.clone();
            let at = uses.iter().position(|u| u.edge == s).unwrap();
            uses.rotate_left(at + 1);
            uses
        });
        // the one that runs down the slit first: it ends where the slit starts
        if (halves[0].last().unwrap().sense == Sense::Reversed) != down_first {
            halves.reverse();
        }
        let [mut a, mut c] = halves;
        let (there, back) = (a.pop().unwrap(), c.pop().unwrap());
        a.extend([there, back]);
        a.extend(c);
        let uses = a.iter().map(|u| {
            let own = if u.edge == s {
                over
            } else {
                match &u.geom {
                    UseGeom::Pcurve { interval, .. } => *interval,
                    UseGeom::Point(_) => panic!("a curve"),
                }
            };
            on_plane(&b, u, own, &frame)
        });
        face.loops = vec![LoopRecord::new(uses.collect())];
    })
    .unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// The ends of the blend of `asks` and those the opening widens behind, with the work of each.
fn read(
    b: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    limit: u64,
) -> Result<(Vec<super::Widening>, [u64; 2]), InsertError> {
    with(|cx| {
        let mut budget = Budget::unlimited();
        let ends: Vec<(BlendEnd, EndStyle)> =
            crate::ends::asked(b, asks, opts, Openings::Read, &mut budget, cx)?;
        let first = budget.used();
        let mut budget = Budget::new(limit);
        let wide = widening(b, asks, &ends, &mut budget, cx);
        Ok((wide?, [first, budget.used()]))
    })
}

/// The pick is the half of the edge before the slit, and its blend ends past the other half, on the front beside
/// which the opening widens: that end is read where it is, on the piece there, and said of the pick. An end that
/// keeps the rule before is told to the blend by the piece it is built on.
#[test]
fn an_end_past_a_seam_is_read_on_its_piece_and_said_of_the_pick() {
    let b = slit();
    let (pick, past) = (
        edge_on(&b, [0.0, -7.0, 30.0]),
        edge_on(&b, [0.0, 7.0, 30.0]),
    );
    assert_ne!(pick, past);
    let end = vertex_at(&b, [0.0, 15.0, 30.0]);
    let asks = [chamfer(vec![pick], 2.0)];
    for style in [EndStyle::Square, EndStyle::AsBefore] {
        let opts = BlendOptions {
            end_at: vec![EndAt {
                edge: pick,
                vertex: end,
                style,
            }],
            ..square()
        };
        let (wide, _) = read(&b, &asks, &opts, u64::MAX).unwrap();
        let [w] = &wide[..] else {
            panic!("{}", wide.len());
        };
        assert_eq!(
            (w.edge, w.piece, w.vertex, w.style),
            (pick, past, end, style)
        );
        assert!((w.past.unwrap() - 5.0).abs() < 1e-5, "{:?}", w.past);
        assert_eq!(w.said().is_some(), style == EndStyle::Square);
        // the blend itself: the plane chosen and what is said of it together
        let made = with(|cx| step_within(&b, &asks, &opts, cx)).unwrap();
        let said = |w: &Warning| {
            w.entity == Entity::Edge(pick)
                && matches!(w.kind, WarningKind::BlendStoppedAtEnd { end: v, .. } if v == end)
        };
        let warnings = &made.done.report.warnings;
        assert_eq!(
            warnings.iter().any(said),
            style == EndStyle::Square,
            "{warnings:?}"
        );
        let was = |p: Point3| b.vertices().any(|v| v.point().distance(p) < 1e-9);
        let mut new = made.done.body.vertices().map(scx_brep::Vertex::point);
        assert!(new.all(|p| p.y <= 15.0 + 1e-9 || was(p)));
    }
}

/// Run on past a seam is not built over the opening: it is refused by name at that end, not stopped in silence, asked
/// for the end or for the whole blend.
#[test]
fn a_run_on_past_a_seam_is_refused_by_name() {
    let b = slit();
    let pick = edge_on(&b, [0.0, -7.0, 30.0]);
    let end = vertex_at(&b, [0.0, 15.0, 30.0]);
    let asks = [chamfer(vec![pick], 2.0)];
    let whole = BlendOptions {
        ends: EndStyle::RunOn,
        ..BlendOptions::default()
    };
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: pick,
            vertex: end,
            style: EndStyle::RunOn,
        }],
        ..square()
    };
    for opts in [whole, one] {
        let made = with(|cx| step_within(&b, &asks, &opts, cx));
        let Err(InsertError::EndStyle { vertex, why, .. }) = made else {
            panic!("{made:?}");
        };
        assert_eq!(vertex, end);
        let not = crate::EndAtWhy::NoChoice(crate::NoChoice::NotFollowed);
        assert!(why == not, "{why:?}");
    }
}

/// A floor with a post between each two of its `n` front edges, 4 wide to 1 behind the front and 1 wide from
/// there to 3, and the whole floor behind them: one loop, and at both ends of each edge an opening that
/// widens by 1.5, to the post's stem.
fn comb(n: u32) -> (Brep, Vec<EdgeId>) {
    let long = f64::from(n) * 14.0;
    let wall = [
        [0.0, -5.0],
        [6.0, -5.0],
        [6.0, long + 9.0],
        [0.0, long + 9.0],
    ];
    let mut opening = vec![[5.0, 2.5], [5.0, long + 1.5], [1.0, long + 1.5]];
    for k in (0..n).rev() {
        let y = f64::from(k) * 14.0;
        opening.extend([
            [1.0, y + 14.0],
            [-1.0, y + 14.0],
            [-1.0, y + 4.0],
            [1.0, y + 4.0],
            [1.0, y + 2.5],
        ]);
        if k > 0 {
            opening.extend([[3.0, y + 2.5], [3.0, y + 1.5], [1.0, y + 1.5]]);
        }
    }
    let b = cut(&prism(&wall, [0.0, 20.0]), &prism(&opening, [10.0, 21.0]));
    let picks = (0..n).map(|k| edge_on(&b, [0.0, f64::from(k) * 14.0 + 9.0, 10.0]));
    let picks = picks.collect();
    (b, picks)
}

/// The floor's loop is walked once, whatever the number of picks on it: twice the picks on twice the loop is
/// twice the work, whether they widen or, a blend no deeper than the posts' fronts, all miss.
#[test]
fn the_ends_of_many_picks_on_one_loop_are_read_in_step_with_their_number() {
    for d in [2.0, 0.5] {
        let work = [8, 16, 32].map(|n| {
            let (b, picks) = comb(n);
            let asks: Vec<BlendAsk> = picks.iter().map(|&e| chamfer(vec![e], d)).collect();
            let (wide, [_, used]) = read(&b, &asks, &square(), u64::MAX).unwrap();
            let want = if d > 1.0 { 2 * n as usize } else { 0 };
            assert_eq!(wide.len(), want);
            used
        });
        assert!(work[1] <= 2 * work[0] + 50, "{d}: {work:?}");
        assert!(work[2] <= 2 * work[1] + 50, "{d}: {work:?}");
    }
}

/// On any less than it needs the reading runs out by name and does not go on past the charge refused, and a
/// stop asked before it is answered before anything is read.
#[test]
fn a_short_grant_and_a_stop_end_the_reading_of_the_ends() {
    let (b, picks) = comb(4);
    let asks = [chamfer(picks, 2.0)];
    let (_, [_, all]) = read(&b, &asks, &square(), u64::MAX).unwrap();
    assert!(read(&b, &asks, &square(), all).is_ok());
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::unlimited();
    let ends = crate::ends::asked(&b, &asks, &square(), Openings::Read, &mut budget, &cx).unwrap();
    for limit in [0, 1, 5, all / 4, all / 2, all - 1] {
        let mut budget = Budget::new(limit);
        let made = widening(&b, &asks, &ends, &mut budget, &mut cx);
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit} of {all}"
        );
        assert!(budget.used() <= all, "{} of {limit}", budget.used());
    }
    stop.set();
    let mut budget = Budget::unlimited();
    let made = widening(&b, &asks, &ends, &mut budget, &mut cx);
    assert!(matches!(made, Err(InsertError::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// The feet a blend runs on to are read in step with the number of ends, and on any less than that takes the
/// reading runs out by name; a stop ends it before anything is read.
#[test]
fn a_short_grant_and_a_stop_end_the_reading_of_the_feet_behind() {
    let run_on = |n: u32| {
        let (b, picks) = comb(n);
        let ends = picks.iter().flat_map(|&edge| {
            let e = b.edge(edge).unwrap();
            [e.start().id(), e.end().id()].map(|vertex| EndAt {
                edge,
                vertex,
                style: EndStyle::RunOn,
            })
        });
        let ends: Vec<EndAt> = ends.collect();
        (b, [chamfer(picks, 2.0)], ends)
    };
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let work = [4, 8, 16].map(|n| {
        let (b, asks, ends) = run_on(n);
        let mut budget = Budget::unlimited();
        let found = feet_behind(&b, &asks, &ends, &mut budget, &cx).unwrap();
        assert_eq!(found.len(), 2 * n as usize);
        budget.used()
    });
    assert!(work[1] <= 2 * work[0] + 50, "{work:?}");
    assert!(work[2] <= 2 * work[1] + 50, "{work:?}");
    let (b, asks, ends) = run_on(4);
    let all = work[0];
    for limit in [0, 1, 5, all / 4, all / 2, all - 1] {
        let mut budget = Budget::new(limit);
        let made = feet_behind(&b, &asks, &ends, &mut budget, &cx);
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit} of {all}"
        );
    }
    stop.set();
    let mut budget = Budget::unlimited();
    let made = feet_behind(&b, &asks, &ends, &mut budget, &cx);
    assert!(matches!(made, Err(InsertError::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// A blend refused after its ends were read: what both readings of them took is told, once, in the work no
/// report has, inside a caller's meter too.
#[test]
fn a_refusal_after_the_ends_are_read_tells_their_work() {
    let (b, picks) = comb(2);
    let vertex = b.edge(picks[0]).unwrap().start().id();
    let opts = BlendOptions {
        end_at: vec![EndAt {
            edge: picks[0],
            vertex,
            style: EndStyle::AsBefore,
        }],
        edge_overflow: EdgeOverflow::RollPast,
        ..square()
    };
    // deeper than the part, and no edge is kept: nothing builds it
    let asks = [chamfer(picks, 50.0)];
    let (_, [asked, wide]) = read(&b, &asks, &opts, u64::MAX).unwrap();
    assert!(asked > 0 && wide > 0);
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut outer = Budget::new(u64::MAX);
    let mut read = 0;
    let made = cx.metered(&mut outer, |cx| {
        let since = cx.scratch.charged();
        step_read(&b, &asks, &opts, (since, &mut read), cx)
    });
    assert!(made.is_err());
    assert!(read >= asked + wide, "{read}, {asked} and {wide}");
    assert!(outer.used() >= read, "{} of {read}", outer.used());
}

/// A pocket 20 by 20 open at z = 0, the top edges of two walls across from each other chamfered by 1 (at
/// x = 10) and by a half (at x = 30), and the top edge of the wall between, y = 10, with its ends there in that
/// order. A chamfer of 2 on that edge reaches below both first chamfers.
fn between_two() -> (Brep, EdgeId, [VertexId; 2]) {
    let ring = |a: f64, b: f64| [[a, a], [b, a], [b, b], [a, b]];
    let b = cut(
        &prism(&ring(0.0, 40.0), [-20.0, 0.0]),
        &prism(&ring(10.0, 30.0), [-10.0, 1.0]),
    );
    let first = [
        chamfer(vec![edge_on(&b, [10.0, 20.0, 0.0])], 1.0),
        chamfer(vec![edge_on(&b, [30.0, 20.0, 0.0])], 0.5),
    ];
    let b = with(|cx| crate::blend(&b, &first, cx)).unwrap().done.body;
    let edge = edge_on(&b, [20.0, 10.0, 0.0]);
    let ends = [[9.0, 10.0, 0.0], [30.5, 10.0, 0.0]].map(|p| vertex_at(&b, p));
    (b, edge, ends)
}

/// Each end of a plan has the style listed for it, whatever the order of the list, and the first where an end is
/// listed again: an end by the rule before is cut by both faces there, one that stops is not.
#[test]
fn a_plan_takes_the_styles_of_its_ends_in_any_order() {
    let (b, edge, ends) = between_two();
    let asks = [chamfer(vec![edge], 2.0)];
    let at = |k: usize, style: EndStyle| EndAt {
        edge,
        vertex: ends[k],
        style,
    };
    let (old, new) = (EndStyle::AsBefore, EndStyle::Square);
    let cases = [
        (vec![], [new, new]),
        (vec![at(0, old), at(1, new)], [old, new]),
        (vec![at(1, new), at(0, old)], [old, new]),
        (vec![at(0, new), at(1, old)], [new, old]),
        (vec![at(1, old), at(0, new)], [new, old]),
        (vec![at(0, old), at(1, old)], [old, old]),
        (vec![at(1, old), at(0, old)], [old, old]),
        // an end listed again, against its first style
        (
            vec![at(1, old), at(0, new), at(1, new), at(0, old)],
            [new, old],
        ),
        (
            vec![at(0, old), at(1, new), at(1, old), at(0, new)],
            [old, new],
        ),
    ];
    for (end_at, want) in cases {
        let reads = crate::Reads {
            ends: EndStyle::Square,
            end_at: &end_at,
            ..Proofs::Prove.into()
        };
        let plan = crate::plan_under(
            &b,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
            reads,
        )
        .unwrap();
        for (v, style) in ends.into_iter().zip(want) {
            assert_eq!(plan.stops_at(edge, v), style == new, "{end_at:?}");
            let both = plan.past_first(edge, v).is_some();
            assert_eq!(both, style == old, "{end_at:?}");
        }
    }
}

/// The one ordering of a list: one in order is only read, a unit an end; one that is not is sorted, paid before
/// it is copied. A short grant and a stop end it.
#[test]
fn putting_the_ends_in_order_is_paid() {
    let (_, edge, [a, b]) = between_two();
    let at = |vertex: VertexId, style: EndStyle| EndAt {
        edge,
        vertex,
        style,
    };
    let (old, new) = (EndStyle::AsBefore, EndStyle::Square);
    let (low, high) = (a.min(b), a.max(b));
    let sorted = [at(low, old), at(high, new)];
    let turned = [at(high, new), at(low, old), at(high, old)];
    let go = Stop::new();
    let cost = |list: &[EndAt]| {
        let mut budget = Budget::unlimited();
        let made = in_order(list, &mut budget, &go).unwrap();
        assert_eq!(&made[..], if list.is_empty() { list } else { &sorted[..] });
        (matches!(made, Cow::Borrowed(_)), budget.used())
    };
    assert_eq!(cost(&[]), (true, 0));
    assert_eq!(cost(&sorted), (true, 2));
    let (borrowed, all) = cost(&turned);
    // the two read, then three ends at two halvings
    assert_eq!((borrowed, all), (false, 8));
    for limit in 0..all {
        let mut budget = Budget::new(limit);
        let made = in_order(&turned, &mut budget, &go);
        assert!(matches!(made, Err(Halt::Exhausted(_))), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let made = in_order(&turned, &mut budget, &stop);
    assert!(matches!(made, Err(Halt::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// The whole blend over an opening is on one budget: what the feet took is gone from what the route into the walls
/// has, so that a grant that ends just after the feet, or anywhere on, ends the blend by name, near where it ends.
#[test]
fn a_short_grant_after_the_feet_ends_the_blend_over_the_opening() {
    let (b, picks) = comb(1);
    let edge = b.edge(picks[0]).unwrap();
    let end_at = [edge.start().id(), edge.end().id()].map(|vertex| EndAt {
        edge: picks[0],
        vertex,
        style: EndStyle::RunOn,
    });
    let mut end_at = end_at.to_vec();
    end_at.sort_by_key(|x| (x.edge, x.vertex));
    let opts = BlendOptions { end_at, ..square() };
    let asks = [chamfer(picks, 2.0)];
    let run = |limit: u64, stopped: bool| {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if stopped {
            stop.set();
        }
        let made = over_the_opening(&b, &asks, &opts, &mut cx).map(|m| m.is_some());
        (made, scratch.charged())
    };
    let (made, all) = run(u64::MAX, false);
    assert!(made.unwrap());
    let feet = {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        feet_behind(&b, &asks, &opts.end_at, &mut budget, &cx).unwrap();
        budget.used()
    };
    assert!(feet > 0 && feet < all, "{feet} of {all}");
    assert!(run(all, false).0.unwrap(), "{all}");
    for limit in [feet - 1, feet, feet + 1, feet + (all - feet) / 2, all - 1] {
        let (made, spent) = run(limit, false);
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit} of {all}: {made:?}"
        );
        assert!(spent <= all, "{limit}: {spent} of {all}");
    }
    let (made, spent) = run(u64::MAX, true);
    assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
    assert_eq!(spent, 0);
}

/// One line of walls round the opening ends the edge at both ends: a run-on at one is refused, and the work of finding
/// that is told; on anything less the budget runs out by name first.
#[test]
fn a_run_on_that_takes_the_other_end_is_refused_with_its_work_told() {
    let (b, picks) = comb(1);
    let vertex = b.edge(picks[0]).unwrap().start().id();
    let end_at = vec![EndAt {
        edge: picks[0],
        vertex,
        style: EndStyle::RunOn,
    }];
    let opts = BlendOptions { end_at, ..square() };
    let kept = b.edge(picks[0]).unwrap().end().id();
    let asks = [chamfer(picks, 2.0)];
    let run = |limit: u64| {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = over_the_opening(&b, &asks, &opts, &mut cx).map(|m| m.is_some());
        (made, scratch.charged())
    };
    let named = |made: &Result<bool, InsertError>| {
        matches!(
            made,
            Err(InsertError::RunOn { vertex, why: RunOnWhy::TakesOtherEnd, .. }) if *vertex == kept
        )
    };
    let (made, all) = run(u64::MAX);
    assert!(named(&made), "{made:?}");
    let (made, used) = run(all);
    assert!(named(&made) && used == all, "{used} of {all}: {made:?}");
    for limit in [1, all / 4, all / 2, all - 20, all - 10, all - 2, all - 1] {
        let (made, _) = run(limit);
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit} of {all}: {made:?}"
        );
    }
}

/// `b` with its straight `edge` stored as a spline of degree one, `n` poles evenly along it.
fn long(b: &Brep, edge: EdgeId, n: u32) -> Brep {
    let EdgeShape::Curve { curve, interval } = b.edge(edge).unwrap().shape() else {
        panic!("a straight edge");
    };
    let (from, to) = (interval.min(), interval.max());
    let at = |i: u32| from + (to - from) * f64::from(i) / f64::from(n - 1);
    let mut knots = vec![from];
    knots.extend((0..n).map(at));
    knots.push(to);
    let poles = (0..n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y, p.z]);
    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
    let net = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
    let mut draft = b.edit();
    draft.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(std::sync::Arc::new(net)),
        interval: *interval,
    };
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// What [`shut_in`] says of the step at the end (0, 10, 20) of the front's edge `x = 0, z = 20`, and what it took.
fn told(
    b: &Brep,
    size: Size,
    limit: u64,
    stopped: bool,
) -> (Result<bool, InsertError>, u64, [FaceId; 2]) {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    if stopped {
        stop.set();
    }
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let edge = edge_on(b, [0.0, 5.0, 20.0]);
    let foot = edge_on(b, [0.0, 10.0, 19.0]);
    let end = vertex_at(b, [0.0, 10.0, 20.0]);
    let faces = |e| b.edge(e).unwrap().fins().map(|fin| fin.face);
    let side = faces(edge).find(|f| faces(foot).any(|g| g == *f)).unwrap();
    let top = faces(edge).find(|f| *f != side).unwrap();
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let mut flats = crate::flat::Flats::default();
    let mut budget = Budget::new(limit);
    let on = (side, foot);
    let made = shut_in(b, &ask, (edge, end), on, &mut flats, &mut budget, &cx);
    (made, budget.used(), [side, top])
}

/// A front 10 long, and behind it a part that stands out by 5 past the side `x = 0`, 20 high; and the same with
/// a sill 8 high before the wall.
fn step_and_sill() -> [Brep; 2] {
    let ring = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [-5.0, 20.0],
        [-5.0, 10.0],
        [0.0, 10.0],
    ];
    let step = prism(&ring, [0.0, 20.0]);
    let sill = [[-5.0, 0.0], [0.0, 0.0], [0.0, 10.0], [-5.0, 10.0]];
    let sill = with(|cx| boolean(&step, &prism(&sill, [0.0, 8.0]), BooleanOp::Union, cx));
    [step, sill.unwrap().body]
}

/// Row `PF12622`: whether the wall shuts the run-on in is read off the pick and the wall's straight sides. One of
/// them stored as a spline of 32,769 poles gives the answer of the line, each pole paid for before it is read: on
/// any less the budget runs out by name, never another answer, and a stop is a stop. A side that is not come to
/// costs nothing.
#[test]
fn a_long_side_of_the_wall_is_paid_for_and_answers_as_its_line() {
    const POLES: u32 = 32_769;
    let [step, sill] = step_and_sill();
    let (pick, foot) = ([0.0, 5.0, 20.0], [0.0, 10.0, 10.0]);
    let (side, below) = ([-5.0, 10.0, 10.0], [-2.0, 10.0, 0.0]);
    let (on_sill, of_sill) = ([-2.0, 10.0, 8.0], [-5.0, 5.0, 8.0]);
    let mut wrong = Vec::new();
    // a chamfer of 2 comes out on the wall's side, one of 16 at the part's foot, one of 8 over the sill
    for (body, d, shut, at, read) in [
        (&step, 2.0, false, pick, true),
        (&step, 2.0, false, foot, true),
        (&step, 2.0, false, side, true),
        (&step, 16.0, true, pick, true),
        // (the way round from the end answers first)
        (&step, 16.0, true, foot, false),
        (&step, 16.0, true, side, true),
        (&step, 16.0, true, below, true),
        (&sill, 8.0, true, pick, true),
        (&sill, 8.0, true, on_sill, true),
        (&sill, 8.0, true, of_sill, true),
    ] {
        let size = || Size::Chamfer(Chamfer::Equal(mm(d)));
        let what = format!("{d}, the side at {at:?}");
        let mut hold = |right: bool, said: String| {
            if !right {
                wrong.push(format!("{what}: {said}"));
            }
        };
        let (line, short, _) = told(body, size(), u64::MAX, false);
        hold(matches!(line, Ok(x) if x == shut), format!("line {line:?}"));
        // drawn anew each time, so that nothing is known of the body
        let drawn = || long(body, edge_on(body, at), POLES);
        let (made, all, _) = told(&drawn(), size(), u64::MAX, false);
        hold(matches!(made, Ok(x) if x == shut), format!("{made:?}"));
        let paid = if read {
            all >= short + u64::from(POLES)
        } else {
            all == short
        };
        hold(paid, format!("{short} and {all}"));
        for limit in [0, 1, short - 1, all / 2, all - 1] {
            let (made, used, _) = told(&drawn(), size(), limit, false);
            let spent = matches!(made, Err(InsertError::Exhausted(_))) && used <= all;
            hold(spent, format!("{limit} of {all}: {made:?}, {used}"));
        }
        let (made, used, _) = told(&drawn(), size(), u64::MAX, true);
        let stopped = matches!(made, Err(InsertError::Stopped)) && used == 0;
        hold(stopped, format!("stopped {made:?}, {used}"));
        // stopped before the fourth pole: the first question is for the curve's ends
        let (b, mut seen) = (drawn(), 0);
        let line = line_edge_paid(&b, edge_on(&b, at), || {
            seen += 1;
            if seen == 5 {
                Err(Halt::Stopped)
            } else {
                Ok(())
            }
        });
        let stopped = matches!(line, Err(Halt::Stopped));
        hold(stopped && seen == 5, format!("the fifth question, {seen}"));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF12622`: for a round the uses of the pick's two faces are looked through for a far edge it may rest on,
/// each paid for before it is read: on any grant short of the whole the budget runs out by name.
#[test]
fn a_round_pays_for_the_look_for_a_far_edge() {
    let [step, sill] = step_and_sill();
    for (b, r) in [(&step, 2.0), (&sill, 2.0)] {
        let size = || Size::Radius(mm(r));
        let (made, all, faces) = told(b, size(), u64::MAX, false);
        assert!(!made.unwrap(), "{r}");
        let uses: usize = faces
            .map(|f| b.face(f).unwrap().uses().count())
            .iter()
            .sum();
        assert!(uses >= 10 && all >= uses as u64, "{uses}, {all}");
        for limit in 0..all {
            let (made, used, _) = told(b, size(), limit, false);
            assert!(
                matches!(made, Err(InsertError::Exhausted(_))),
                "{limit} of {all}: {made:?}"
            );
            assert!(used <= all, "{used} of {all}");
        }
        let (made, used, _) = told(b, size(), u64::MAX, true);
        assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
        assert_eq!(used, 0);
    }
}
