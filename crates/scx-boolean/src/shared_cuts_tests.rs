// Written for solidcorex. Apache-2.0.
//! Which places two edges that run along each other get, and what that costs.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{Brep, Document, FaceId};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

use super::*;

/// The prism of height 1 over the corners `ring`.
fn prism(ring: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let next = ring.iter().cycle().skip(1);
    let sides = (ring.iter().zip(next))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    extrude(&region, &frame, span, &doc).unwrap().body
}

/// The edge of `body` between two corners.
fn edge_of(body: &Brep, ends: [[f64; 2]; 2]) -> EdgeId {
    let at = |p: Point3| ends.iter().any(|e| p == Point3::new(e[0], e[1], 0.0));
    let on = |e: &scx_brep::Edge<'_>| {
        let ends = e.ends().into_iter();
        ends.filter(|v| at(body.vertex(*v).unwrap().point()))
            .count()
            == 2
    };
    body.edges().find(on).unwrap().id()
}

/// A wedge 0.06 wide from the origin, with its flat side along x (`flat`) and the other (`leans`), and a
/// block whose edge `line` runs along x.
struct Case {
    wedge: Brep,
    block: Brep,
    flat: EdgeId,
    leans: EdgeId,
    line: EdgeId,
    face: FaceId,
}

fn case() -> Case {
    let wedge = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 0.6]]);
    let block = prism(&[[-1.0, -1.0], [11.0, -1.0], [11.0, 0.0], [-1.0, 0.0]]);
    let flat = edge_of(&wedge, [[0.0, 0.0], [10.0, 0.0]]);
    let face = wedge.edge(flat).unwrap().fins().next().unwrap().face;
    Case {
        flat,
        leans: edge_of(&wedge, [[0.0, 0.0], [10.0, 0.6]]),
        line: edge_of(&block, [[-1.0, 0.0], [11.0, 0.0]]),
        face,
        wedge,
        block,
    }
}

impl Case {
    const fn ops(&self) -> Operands<'_> {
        Operands {
            a: &self.wedge,
            b: &self.block,
        }
    }

    /// The parameter of `side`'s `edge` beside `x`.
    fn t(&self, side: Side, edge: EdgeId, x: f64) -> f64 {
        let ed = self.ops().of(side).edge(edge).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let at = Point3::new(x, 0.0, 0.0);
        let foot = edge_foot(ed, side, at, 1e-3, &mut budget, &stop).unwrap();
        foot.unwrap().t
    }

    /// A merged point at `x`, on these edges of the wedge and, with `line`, on the block's.
    fn point(&self, x: f64, on: &[EdgeId], line: bool) -> Point {
        let a = on.iter().map(|&edge| On::Edge {
            edge,
            t: self.t(Side::A, edge, x),
        });
        let b = line.then(|| On::Edge {
            edge: self.line,
            t: self.t(Side::B, self.line, x),
        });
        Point {
            at: Point3::new(x, 0.0, 0.0),
            anchor: None,
            gap: 0.0,
            on: [a.collect(), b.into_iter().collect()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        }
    }

    /// The block's edge between two places, along `along`.
    fn piece(&self, x: [f64; 2], along: EdgeId, ends: [usize; 2]) -> Lying {
        let [a, b] = x.map(|x| self.t(Side::B, self.line, x));
        let ends = if a < b { ends } else { [ends[1], ends[0]] };
        Lying {
            side: Side::B,
            edge: self.line,
            face: self.face,
            t: Extent1d::new(a.min(b), a.max(b)).unwrap(),
            along: Some(along),
            ends,
        }
    }

    fn run(
        &self,
        points: &mut [Point],
        lying: Vec<Lying>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Vec<Lying>, BooleanError> {
        let mut ff = FaceFace {
            lying,
            ..FaceFace::default()
        };
        shared_cuts(self.ops(), points, &mut ff, budget, stop)?;
        Ok(ff.lying)
    }
}

/// The place `1e-4` from the corner is on the wedge's flat side alone, `6e-6` from the other, and the
/// block's edge runs along both up to it. The piece is the flat side's, whichever is named first; with
/// no other edge to carry it, the leaning one gets the place.
#[test]
fn a_piece_another_edge_carries_puts_no_place_on_this_one() {
    let c = case();
    let far = 1e-4;
    let points = [
        c.point(2e-5, &[c.flat, c.leans], true),
        c.point(far, &[c.flat], true),
    ];
    let along = |e| c.piece([2e-5, far], e, [0, 1]);
    for lying in [
        vec![along(c.flat), along(c.leans)],
        vec![along(c.leans), along(c.flat)],
    ] {
        let mut own = points.to_vec();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let left = c.run(&mut own, lying, (&mut budget, &stop)).unwrap();
        assert_eq!(left, [along(c.flat)]);
        assert!(!held_on(c.ops(), &own[1], Side::A, c.leans));
    }
    // the same, said as the flat side's piece along the block's edge
    let b = along(c.flat);
    let said = Lying {
        side: Side::A,
        edge: c.flat,
        t: Extent1d::new(c.t(Side::A, c.flat, 2e-5), c.t(Side::A, c.flat, far)).unwrap(),
        along: Some(c.line),
        ends: [0, 1],
        ..b
    };
    for lying in [vec![said, along(c.leans)], vec![along(c.leans), said]] {
        let mut own = points.to_vec();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let left = c.run(&mut own, lying, (&mut budget, &stop)).unwrap();
        assert_eq!(left, [said]);
        assert!(!held_on(c.ops(), &own[1], Side::A, c.leans));
    }
    let mut own = points.to_vec();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let left = c.run(&mut own, vec![along(c.leans)], (&mut budget, &stop));
    assert_eq!(left.unwrap(), [along(c.leans)]);
    assert!(held_on(c.ops(), &own[1], Side::A, c.leans));
    assert!((own[1].gap - 6e-6).abs() < 1e-7, "{}", own[1].gap);
}

/// The places of the wedge's side between a piece's ends are put on the block's edge, and the piece is cut
/// at each. Four times as many cost about four times as much; the exact grant is enough, one less is
/// not, and a stop comes out as one.
#[test]
fn places_between_the_ends_cut_the_piece_and_are_paid_for() {
    let c = case();
    let run = |n: usize, limit: Option<u64>, stop: &Stop| {
        let x = |i: usize| 1.0 + 8.0 * i as f64 / (n + 1) as f64;
        let inner = |i: usize| i > 0 && i <= n;
        let mut points: Vec<Point> = (0..n + 2)
            .map(|i| c.point(x(i), &[c.flat], !inner(i)))
            .collect();
        let whole = c.piece([x(0), x(n + 1)], c.flat, [0, n + 1]);
        let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
        let out = c.run(&mut points, vec![whole], (&mut budget, stop));
        let held = |p: &Point| held_on(c.ops(), p, Side::B, c.line);
        (out, budget.used(), points.iter().all(held))
    };
    let go = Stop::new();
    let (small, large) = (run(100, None, &go), run(400, None, &go));
    for (n, (out, used, held)) in [(100, &small), (400, &large)] {
        let out = out.as_ref().unwrap();
        assert!(
            *held && out.len() == n + 1 && *used >= n as u64,
            "{n}: {used}"
        );
        assert!(out.windows(2).all(|w| w[0].t.max() == w[1].t.min()));
        assert!(out.windows(2).all(|w| w[0].ends[1] == w[1].ends[0]));
    }
    assert!(large.1 <= 5 * small.1, "{} {}", small.1, large.1);
    assert!(run(400, Some(large.1), &go).0.is_ok());
    let short = run(400, Some(large.1 - 1), &go).0;
    assert!(
        matches!(short, Err(BooleanError::Exhausted { .. })),
        "{short:?}"
    );
    let stopped = Stop::new();
    stopped.set();
    let out = run(100, None, &stopped).0;
    assert!(matches!(out, Err(BooleanError::Cancelled)), "{out:?}");
}

/// The places a test lays along x, which edges each is on, and the pieces between them.
type Layout = fn(&Case, usize) -> (Vec<Point>, Vec<Lying>);

/// `n` pieces end to end along the wedge's side, which alone has the place in the middle of each.
fn end_to_end(c: &Case, n: usize) -> (Vec<Point>, Vec<Lying>) {
    let x = |i: usize| 1.0 + 4.0 * i as f64 / n as f64;
    let points = (0..=2 * n).map(|i| c.point(x(i), &[c.flat], i % 2 == 0));
    let pieces = (0..n).map(|j| (2 * j, 2 * j + 2));
    let pieces = pieces.map(|(i, k)| c.piece([x(i), x(k)], c.flat, [i, k]));
    (points.collect(), pieces.collect())
}

/// `2 n` places on the one and the other of two edges by turns, and the whole stretch said as a piece of each.
fn by_turns(c: &Case, n: usize) -> (Vec<Point>, Vec<Lying>) {
    let last = 2 * n + 1;
    let x = |i: usize| 1.0 + 8.0 * i as f64 / last as f64;
    let points = (0..=last).map(|i| {
        let (end, odd) = (i == 0 || i == last, i % 2 == 1);
        let on = if end || odd { &[c.flat][..] } else { &[] };
        c.point(x(i), on, end || !odd)
    });
    let whole = c.piece([x(0), x(last)], c.flat, [0, last]);
    let [a, b] = [x(0), x(last)].map(|x| c.t(Side::A, c.flat, x));
    let other = Lying {
        side: Side::A,
        edge: c.flat,
        t: Extent1d::new(a.min(b), a.max(b)).unwrap(),
        along: Some(c.line),
        ends: if a < b { [0, last] } else { [last, 0] },
        ..whole
    };
    (points.collect(), vec![whole, other])
}

/// Many places on one edge cost in proportion, however the pieces lie and in either order; the exact grant
/// is enough, and one unit less, a tenth, and a stop come out as themselves.
#[test]
fn many_pieces_of_one_edge_cost_in_proportion() {
    let c = case();
    let run = |layout: Layout, n: usize, back: bool, limit: Option<u64>, stop: &Stop| {
        let (mut points, mut lying) = layout(&c, n);
        if back {
            lying.reverse();
        }
        let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
        let out = c.run(&mut points, lying, (&mut budget, stop));
        (out, budget.used(), points)
    };
    let go = Stop::new();
    // the pieces each comes to
    for (layout, per, more) in [(end_to_end as Layout, 2, 0), (by_turns, 2, 2)] {
        for back in [false, true] {
            let mut used = Vec::new();
            for n in [100, 400] {
                let (out, units, points) = run(layout, n, back, None, &go);
                let out = out.unwrap();
                assert_eq!(out.len(), per * n + more);
                for w in out.windows(2).filter(|w| w[0].side == w[1].side) {
                    assert_eq!((w[0].t.max(), w[0].ends[1]), (w[1].t.min(), w[1].ends[0]));
                }
                for p in &points {
                    assert!(held_on(c.ops(), p, Side::A, c.flat));
                    assert!(held_on(c.ops(), p, Side::B, c.line));
                }
                used.push(units);
            }
            assert!(
                used[0] >= 100 && used[1] * 10 <= used[0] * 42,
                "{back}: {used:?}"
            );
            assert!(run(layout, 400, back, Some(used[1]), &go).0.is_ok());
            for short in [used[1] - 1, used[1] / 10] {
                let out = run(layout, 400, back, Some(short), &go).0;
                assert!(
                    matches!(out, Err(BooleanError::Exhausted { .. })),
                    "{out:?}"
                );
            }
            let stopped = Stop::new();
            stopped.set();
            let out = run(layout, 100, back, None, &stopped).0;
            assert!(matches!(out, Err(BooleanError::Cancelled)), "{out:?}");
        }
    }
}

/// A stop, or a grant used up, while the new places are given to the pieces that hold them comes out as itself,
/// before a piece is cut.
#[test]
fn a_stop_while_places_are_given_out_is_one() {
    let c = case();
    for halt in [true, false] {
        for layout in [end_to_end as Layout, by_turns] {
            let (mut points, lying) = layout(&c, 100);
            let before = lying.clone();
            let mut ff = FaceFace {
                lying,
                ..FaceFace::default()
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let work = waiting(c.ops(), &mut points, &mut ff, &mut budget, &stop);
            let mut work = work.unwrap().unwrap();
            let new = work.ask().unwrap();
            assert!(new.values().all(|new| new.len() == 100));
            if halt {
                stop.set();
            } else {
                *work.budget = Budget::new(50);
            }
            let out = work.give(new);
            let itself = match out {
                Err(BooleanError::Cancelled) => halt,
                Err(BooleanError::Exhausted { .. }) => !halt,
                _ => false,
            };
            assert!(itself, "{halt}: {out:?}");
            assert_eq!(ff.lying, before);
        }
    }
}

/// The leaning side's piece goes, as the flat side carries it. A place inside it that the block's edge gets
/// afterwards, from a third edge, cuts the flat side's piece and brings no part of the other back.
#[test]
fn a_piece_that_went_is_not_cut() {
    let low = -5e-4;
    let wedge = prism(&[
        [10.0, 0.0],
        [0.0, 0.0],
        [10.0, 0.6],
        [10.0, 1.0],
        [-2.0, 1.0],
        [-2.0, -1.0],
        [10.0, -1.0],
        [10.0, low],
        [-1.0, low],
    ]);
    let flat = edge_of(&wedge, [[0.0, 0.0], [10.0, 0.0]]);
    let third = edge_of(&wedge, [[10.0, low], [-1.0, low]]);
    let face = wedge.edge(flat).unwrap().fins().next().unwrap().face;
    let c = Case {
        flat,
        leans: edge_of(&wedge, [[0.0, 0.0], [10.0, 0.6]]),
        face,
        wedge,
        ..case()
    };
    let (from, mid, to) = (2e-5, 6e-5, 1e-4);
    let points = [
        c.point(from, &[c.flat, c.leans], true),
        c.point(to, &[c.flat], true),
        c.point(mid, &[third], false),
        c.point(1e-5, &[third], true),
        c.point(1.0, &[third], true),
    ];
    let pieces = [
        c.piece([from, to], c.leans, [0, 1]),
        c.piece([from, to], c.flat, [0, 1]),
        c.piece([1e-5, 1.0], third, [3, 4]),
    ];
    let mut want = vec![
        c.piece([from, mid], c.flat, [0, 2]),
        c.piece([mid, to], c.flat, [2, 1]),
        c.piece([1e-5, mid], third, [3, 2]),
        c.piece([mid, 1.0], third, [2, 4]),
    ];
    let by = |a: &Lying, b: &Lying| (a.along, a.ends).cmp(&(b.along, b.ends));
    want.sort_by(by);
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut own = points.to_vec();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let lying = order.map(|k| pieces[k]).to_vec();
        let mut left = c.run(&mut own, lying, (&mut budget, &stop)).unwrap();
        left.sort_by(by);
        assert_eq!(left, want, "{order:?}");
        assert!(!held_on(c.ops(), &own[1], Side::A, c.leans));
        assert!(!held_on(c.ops(), &own[2], Side::A, c.leans));
    }
}

/// A stretch is found by every parameter it holds, its ends included, and by no other.
#[test]
fn a_stretch_is_found_by_what_it_holds() {
    let all = [
        [-3.0, 8.0],
        [0.0, 0.5],
        [-0.0, 0.0],
        [0.5, 0.5],
        [0.5, 1e9],
        [-1e-300, 2e-9],
        [1.0, 1.0 + f64::EPSILON],
        [-7.0, -3.0],
    ];
    let mut s = Stretches::default();
    for (k, t) in all.into_iter().enumerate() {
        s.put(t, k);
    }
    let asked = all
        .as_flattened()
        .iter()
        .flat_map(|&t| [t.next_down(), t, t.next_up()]);
    let asked: Vec<f64> = asked.collect();
    for gone in 0..=all.len() {
        for &t in &asked {
            let mut got = s.holding(t);
            got.sort_unstable();
            let held = |k: &usize| *k >= gone && all[*k][0] <= t && t <= all[*k][1];
            let want: Vec<usize> = (0..all.len()).filter(held).collect();
            assert_eq!(got, want, "{t:e} without the first {gone}");
        }
        if let Some(&t) = all.get(gone) {
            s.take(t, gone);
        }
    }
}

/// Faces are noted only beside edges that got a place or lost a piece. A piece whose ends both edges have
/// changes nothing and notes none.
#[test]
fn only_faces_beside_a_changed_edge_are_noted() {
    let c = case();
    let run = |points: &[Point], lying: Vec<Lying>| {
        let mut ff = FaceFace {
            lying,
            ..FaceFace::default()
        };
        let mut own = points.to_vec();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        shared_cuts(c.ops(), &mut own, &mut ff, &mut budget, &stop).unwrap();
        (own == points, ff.helped)
    };
    let beside = |edges: &[(Side, EdgeId)]| {
        let faces = edges.iter().flat_map(|&(side, e)| {
            let fins = c.ops().of(side).edge(e).unwrap().fins();
            fins.map(move |f| (side, f.face))
        });
        faces.collect::<BTreeSet<_>>()
    };
    let whole = [2.0, 4.0, 6.0].map(|x| c.point(x, &[c.flat], true));
    let pieces = vec![
        c.piece([2.0, 4.0], c.flat, [0, 1]),
        c.piece([4.0, 6.0], c.flat, [1, 2]),
    ];
    assert_eq!(run(&whole, pieces), (true, BTreeSet::new()));
    // the place between the ends is on the wedge's side alone
    let mut lacks = whole.to_vec();
    lacks[1] = c.point(4.0, &[c.flat], false);
    let (same, noted) = run(&lacks, vec![c.piece([2.0, 6.0], c.flat, [0, 2])]);
    assert!(!same);
    assert_eq!(noted, beside(&[(Side::A, c.flat), (Side::B, c.line)]));
    // a piece that the flat side carries is taken from the leaning one
    let far = [
        c.point(2e-5, &[c.flat, c.leans], true),
        c.point(1e-4, &[c.flat], true),
    ];
    let along = |e| c.piece([2e-5, 1e-4], e, [0, 1]);
    let (same, noted) = run(&far, vec![along(c.flat), along(c.leans)]);
    assert!(same);
    assert_eq!(noted, beside(&[(Side::A, c.leans), (Side::B, c.line)]));
}
