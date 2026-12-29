// Written for solidcorex. Apache-2.0.
//! What is read of a floor's outlines, and the work and the stops of it (rows PF9587, PF10768).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::super::zone::boxed;
use super::{Meter, PutBack, floor_splits, splits_read};
use crate::{BlendAsk, BlendOptions, EdgeLaw, InsertError, Size};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A plate of 40 x 40, its top at `z = 0`.
fn plate() -> Brep {
    let low = Frame::new(
        Point3::new(-20.0, -20.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    made::block(&low, [40.0, 40.0, 5.0].map(mm), &doc)
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The plate with a boss on it, a prism of `n` sides, their corners 6 off the axis.
fn prism(n: u32) -> Brep {
    let doc = Document::default();
    let at = |i: u32| {
        let t = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
        Point2::new(6.0 * fmath::cos(t), 6.0 * fmath::sin(t))
    };
    let outline = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    let boss = made::extrude(&region, &Frame::WORLD, span, &doc).unwrap();
    joined(&plate(), &boss.body)
}

/// `body` with the lines `ends` drawn on its floor, all over one face of it.
fn drawn(body: &Brep, ends: &[[[f64; 2]; 2]]) -> Brep {
    let cuts: Vec<Cut> = ends
        .iter()
        .map(|ends| {
            let [a, b] = ends.map(|p| Point3::new(p[0], p[1], 0.0));
            let long = (b - a).length();
            let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
            Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
        })
        .collect();
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| level(u.edge())))
        .unwrap()
        .id();
    let doc = Document::default();
    imprint_curves(body, top, &cuts, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

fn level(e: scx_brep::Edge<'_>) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0]
            .iter()
            .all(|&s| curve.point(interval.evaluate(s)).z.abs() < 1e-9),
        EdgeShape::Collapsed => false,
    }
}

/// The edges at `z = 0` with both ends no further than `far` off the axis.
fn within(body: &Brep, far: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|&e| level(e))
        .filter(|e| {
            e.ends().iter().all(|&v| {
                let p = body.vertex(v).unwrap().point();
                fmath::hypot(p.x, p.y) < far
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }]
}

/// [`floor_splits`] on `limit` units, and what it used.
fn read(
    body: &Brep,
    asks: &[BlendAsk],
    limit: u64,
    stop: &Stop,
) -> (Result<Option<PutBack>, InsertError>, u64) {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let mut budget = Budget::new(limit);
    let made = floor_splits(body, asks, &BlendOptions::default(), &mut budget, &cx);
    (made, budget.used())
}

/// One closed edge is an outline of its own. A drawn line asked with it, from the vertex it closes at,
/// is a third end there: the two are no outline, whichever is asked first.
#[test]
fn a_closed_edge_with_a_spur_is_no_outline() {
    let doc = Document::default();
    let boss = made::cylinder(&Frame::WORLD, mm(6.0), mm(10.0), &doc).unwrap();
    let body = joined(&plate(), &boss.body);
    let &[foot] = within(&body, 6.1).as_slice() else {
        panic!("one closed edge");
    };
    let at = body.edge(foot).unwrap().start().point();
    let out = [at.x, at.y].map(|x| 20.0 / 6.0 * x);
    let body = drawn(&body, &[[[at.x, at.y], out], [[-20.0, 6.5], [20.0, 6.5]]]);
    let &[foot] = within(&body, 6.1).as_slice() else {
        panic!("one closed edge");
    };
    let v = body.edge(foot).unwrap().start().id();
    let spur = body
        .edges()
        .find(|e| e.id() != foot && level(*e) && e.ends().contains(&v))
        .unwrap()
        .id();
    let stop = Stop::new();
    let (whole, _) = read(&body, &round(vec![foot]), u64::MAX, &stop);
    assert_eq!(whole.unwrap().unwrap().floors.len(), 1);
    for edges in [vec![foot, spur], vec![spur, foot]] {
        let (made, _) = read(&body, &round(edges), u64::MAX, &stop);
        assert!(made.unwrap().is_none());
    }
}

/// An outline of `n` edges is read in work that grows as `n` does, asked whole or but for one edge, which
/// is told only at the end of a walk. A unit short of it is a budget spent, whatever was being read.
#[test]
fn a_long_outline_is_read_once_and_charged() {
    let stop = Stop::new();
    let work = |n: u32, miss: bool| {
        let body = drawn(&prism(n), &[[[-20.0, 7.0], [20.0, 7.0]]]);
        let edges = within(&body, 6.1);
        assert_eq!(edges.len(), n as usize);
        let mut least = u64::MAX;
        let mut most = 0;
        for at in if miss {
            vec![0, n as usize / 2, n as usize - 1]
        } else {
            vec![0]
        } {
            let mut asked = edges.clone();
            if miss {
                asked.remove(at);
            }
            let asks = round(asked);
            let (made, used) = read(&body, &asks, u64::MAX, &stop);
            assert_eq!(made.unwrap().is_none(), miss);
            for limit in [0, 1, used / 4, used / 2, used - 1] {
                let short = read(&body, &asks, limit, &stop).0.err().unwrap();
                assert_eq!(
                    short.kind(),
                    ErrorKind::Exhausted,
                    "{limit} of {used}: {short}"
                );
            }
            assert!(read(&body, &asks, used, &stop).0.is_ok());
            least = least.min(used);
            most = most.max(used);
        }
        assert!(2 * least > most, "{n}: {least} to {most}");
        most
    };
    for miss in [false, true] {
        let [short, long] = [24, 48].map(|n| work(n, miss));
        assert!(
            2 * long < 5 * short,
            "{miss}: {short}, twice as long {long}"
        );
    }
}

/// The whole reading, stopped from outside once `halt` units are spent: whether it takes lines out, and
/// the work at its end.
fn halted(body: &Brep, asks: &[BlendAsk], halt: u64) -> (Result<bool, InsertError>, u64) {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut m = Meter::new(&mut budget, &stop);
    m.halt = halt;
    let made = splits_read(body, asks, &BlendOptions::default(), &mut m, &cx);
    (made.map(|x| x.is_some()), budget.used())
}

/// A stop ends the reading wherever it falls: at every unit of its work, in the index, a walk, the reach,
/// the boxes of a line, the crossing and the merges. So for an outline asked whole, one with a side not
/// picked, which is told only at the end of a walk, and an open chain, which pays its index alone.
#[test]
fn a_stop_ends_the_reading_at_every_unit_of_its_work() {
    let lines = [[[-20.0, 7.0], [20.0, 7.0]], [[-20.0, -8.0], [20.0, -8.0]]];
    let body = drawn(&prism(16), &lines);
    let foot = within(&body, 6.1);
    for (asked, goes) in [
        (foot.clone(), true),
        (foot.iter().copied().skip(1).collect(), false),
        (foot.iter().copied().take(1).collect::<Vec<_>>(), false),
    ] {
        let picks = asked.len() as u64;
        let asks = round(asked);
        let (made, all) = halted(&body, &asks, u64::MAX);
        assert_eq!(made.unwrap(), goes);
        assert!(all >= picks);
        for halt in 1..=all {
            let (made, used) = halted(&body, &asks, halt);
            assert!(
                matches!(made, Err(InsertError::Stopped)),
                "{halt} of {all}: {made:?} at {used}"
            );
        }
    }
    // the pieces each on a net of its own: the comparisons, the room of their trims and both puts too
    let on = on_nets(&drawn(&prism(4), &[[[-20.0, 8.0], [20.0, 8.0]]]), 0.0);
    let asks = round(within(&on, 6.5));
    let (made, all) = halted(&on, &asks, u64::MAX);
    assert!(made.unwrap());
    for halt in 1..=all {
        let (made, used) = halted(&on, &asks, halt);
        assert!(
            matches!(made, Err(InsertError::Stopped)),
            "nets, {halt} of {all}: {made:?} at {used}"
        );
    }
    // up before the first step
    let stop = Stop::new();
    stop.set();
    let (made, used) = read(&body, &round(foot), u64::MAX, &stop);
    assert!(matches!(made, Err(InsertError::Stopped)) && used == 0);
}

/// The index is paid as it is made, a unit a pick, though no floor is looked at: no upright of a prism
/// goes on as another.
#[test]
fn picks_that_close_no_outline_pay_for_their_index() {
    let body = prism(24);
    let uprights: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
            (a.z - b.z).abs() > 1.0 && a.x.abs() < 7.0 && a.y.abs() < 7.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(uprights.len(), 24);
    let (asks, stop) = (round(uprights), Stop::new());
    let (made, used) = read(&body, &asks, u64::MAX, &stop);
    assert!(made.unwrap().is_none() && used == 24, "{used}");
    for limit in [0, 1, 23] {
        let (made, used) = read(&body, &asks, limit, &stop);
        assert_eq!(made.err().unwrap().kind(), ErrorKind::Exhausted);
        assert_eq!(used, limit + 1);
    }
}

/// The box of a long spline is read in blocks, whatever its knots: 5000 spans of single knots; the same
/// number with a double knot over every 64th place, where a block would else end inside one; and all
/// triple. A stop after the first block or in the middle ends it within one. It is the box of the whole.
#[test]
fn a_long_spline_is_boxed_in_blocks() {
    let single: Vec<u32> = (1..5000).collect();
    let doubled: Vec<u32> = (0..4999).map(|i| i - i / 64 + 1).collect();
    let triple: Vec<u32> = (0..4998).map(|i| i / 3 + 1).collect();
    for (what, inner) in [("single", single), ("doubled", doubled), ("triple", triple)] {
        let last = f64::from(inner[inner.len() - 1] + 1);
        let mut knots = vec![0.0; 4];
        knots.extend(inner.iter().copied().map(f64::from));
        knots.extend([last; 4]);
        let points: Vec<[f64; 3]> = (0..knots.len() - 4)
            .map(|i| {
                let t = 0.01 * i as f64;
                [t, 3.0 * fmath::sin(t), fmath::cos(t)]
            })
            .collect();
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        for range in [[0.0, last], [0.5, last - 0.25]] {
            let run = |halt: u64| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut m = Meter::new(&mut budget, &stop);
                m.halt = halt;
                let made = boxed(&curve, range, &mut m).and_then(|b| m.pay(0).map(|()| b));
                (made, budget.used())
            };
            let (all, used) = run(u64::MAX);
            let (all, whole) = (all.unwrap(), curve.enclose_over(range[0], range[1]));
            assert!(used >= inner.len() as u64, "{what}: {used}");
            for (a, b) in [(all.x, whole.x), (all.y, whole.y), (all.z, whole.z)] {
                let off = (a.lo - b.lo).abs().max((a.hi - b.hi).abs());
                assert!(off < 1e-9, "{what}: {a:?} {b:?}");
            }
            for halt in [1, 700, used / 2, used - 1] {
                let (made, at) = run(halt);
                assert!(matches!(made, Err(InsertError::Stopped)), "{what} {halt}");
                assert!(at <= halt + 68, "{what}: {at} for {halt}");
            }
        }
    }
}

/// A size is named only where the blend is built at it on the body as given. A square pocket of 12, 12
/// deep, is rounded 5.5 at its floor, and not with a line drawn across the floor that parts two of its
/// sides 5 from a corner: with the lines out those sides are still in two. A refusal that names 5.5
/// names it for the first pocket, and no size for the second. A stop and a spent budget pass on.
#[test]
fn a_size_is_named_only_where_it_builds_with_the_lines_drawn() {
    use crate::insert::{Began, named_with_lines};
    let doc = Document::default();
    let block = |low: [f64; 3], size: [f64; 3]| {
        let at = Frame::new(Point3::new(low[0], low[1], low[2]), Vec3::Z, Vec3::X).unwrap();
        made::block(&at, size.map(mm), &doc).unwrap().body
    };
    let bare = boolean(
        &block([-10.0, -10.0, -8.0], [20.0, 20.0, 20.0]),
        &block([-6.0, -6.0, 0.0], [12.0, 12.0, 20.0]),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let lined = drawn(&bare, &[[[-6.0, 1.0], [6.0, 1.0]]]);
    let foot = |body: &Brep| -> Vec<EdgeId> {
        let wall = |e: &scx_brep::Edge<'_>| {
            e.fins()
                .any(|x| !body.face(x.face).unwrap().uses().all(|u| level(u.edge())))
        };
        body.edges()
            .filter(|e| level(*e) && wall(e))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let named = |body: &Brep, limit: u64, stop: &Stop| {
        let mut asks = round(foot(body));
        asks[0].size = Size::Radius(mm(6.5));
        let refused = InsertError::TooLarge {
            edge: asks[0].edges[0],
            fits: 5.5,
            site: None,
        };
        let mut own = PlainCx::with_budget(limit);
        let mut cx = own.cx_stopping(&doc, stop);
        let began = Began::now(&cx);
        named_with_lines(
            body,
            &asks,
            &BlendOptions::default(),
            refused,
            began,
            &mut cx,
        )
    };
    let (go, stop) = (Stop::new(), Stop::new());
    stop.set();
    let fits = |e: &InsertError| match e {
        InsertError::TooLarge { fits, .. } => *fits,
        e => panic!("{e:?}"),
    };
    assert_eq!(foot(&lined).len(), foot(&bare).len() + 2);
    assert_eq!(fits(&named(&bare, u64::MAX, &go)), 5.5);
    assert_eq!(fits(&named(&lined, u64::MAX, &go)), 0.0);
    for body in [&bare, &lined] {
        assert_eq!(named(body, u64::MAX, &stop).kind(), ErrorKind::Cancelled);
        let short = named(body, 5, &go);
        assert!(
            matches!(&short, InsertError::Exhausted(e) if e.limit == 5),
            "{short:?}"
        );
    }
}

/// `body` with each face at `z = 0` on the net that `net` gives for its plane and its box.
fn netted(body: &Brep, net: impl Fn(&Surface, Extent2d) -> Surface) -> Brep {
    let mut draft = body.edit();
    let mut count = 0;
    for f in body.faces().filter(|f| f.uses().all(|u| level(u.edge()))) {
        let own = net(f.surface(), f.uv_box().unwrap());
        draft.edit_face(f.id(), |rec| rec.surface = own).unwrap();
        count += 1;
    }
    assert!(count > 1);
    draft.finish(&Document::default()).unwrap().0
}

/// `body` with each face at `z = 0` on a net of its own over 50 x 50 and a little more, quadratic, its
/// middle point `up` off the plane: one surface at the same parameters, which bends where `up` is
/// more than rounding. A reading's body: its edges stay where they were.
fn on_nets(body: &Brep, up: f64) -> Brep {
    // the plate's own parameters run from 0 to 40
    let far = [-5.0, 20.0, 45.0];
    netted(body, |plane, over| {
        let knots = || KnotVector::new(2, [[-5.0; 3], [45.0; 3]].concat()).unwrap();
        let mut points = Vec::new();
        for (i, u) in far.into_iter().enumerate() {
            for (j, v) in far.into_iter().enumerate() {
                let p = plane.point(Point2::new(u, v));
                points.push([p.x, p.y, if [i, j] == [1, 1] { up } else { p.z }]);
            }
        }
        let net = NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None);
        // each over a part of the parameters of its own
        Surface::Nurbs(Arc::new(net.unwrap()))
            .restrict(over)
            .unwrap()
    })
}

/// A net flat on its own domain is no floor where the faces run on past it and it leaves the plane there
/// (t2, 1378K). Quadratic one way, its last span `last` long, and the plate runs `2^-24` past its end: by
/// 1024 of a last span of `2^-34`, where a last row 1e-12 off the plane is 1e-6 off it, and by 16 of one of
/// `2^-28`. (A body is refused where a trim's end is a resolution off its net's.) The same net for both
/// pieces, or one that stops at the line for each.
#[test]
fn a_net_that_leaves_its_plane_past_its_end_is_no_floor() {
    let body = drawn(&prism(4), &[[[-20.0, 8.0], [20.0, 8.0]]]);
    let asks = round(within(&body, 6.5));
    let stop = Stop::new();
    let end = 40.0 - fmath::powi(2.0, -24);
    for equal in [true, false] {
        for (last, up, goes) in [(-34, 1e-12, false), (-28, 0.0, true), (-28, 1e-10, false)] {
            let b = end - fmath::powi(2.0, last);
            let on = netted(&body, |plane, over| {
                let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, b, b, end, end, end]).unwrap();
                let [low, high] = if equal {
                    [0.0, 40.0]
                } else {
                    [over.y_min(), over.y_max()]
                };
                let v = KnotVector::new(1, vec![low, low, high, high]).unwrap();
                let mut points = Vec::new();
                for u in [0.0, 0.5 * b, b, 0.5 * (b + end), end] {
                    for v in [low, high] {
                        let p = plane.point(Point2::new(u, v));
                        points.push([p.x, p.y, if u == end { up } else { 0.0 }]);
                    }
                }
                let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
                let net = Surface::Nurbs(Arc::new(net));
                // on its own domain it is flat to far under what a floor is told within
                assert!(
                    crate::flat_end::plane_of(&net, 1e-8).is_some(),
                    "{last} {up}"
                );
                net
            });
            let (made, _) = read(&on, &asks, u64::MAX, &stop);
            assert_eq!(made.unwrap().is_some(), goes, "{equal} {last} {up}");
        }
    }
}

/// The reading of nets is paid before it is taken: two pieces on dense nets, the same or apart at their
/// last point alone, and a side of a piece whose pcurve is a long spline. A short grant or a stop ends
/// it, and no box of a face is read that was not. A law's pick reads none of it.
#[test]
fn dense_nets_and_long_trims_are_paid_for() {
    const N: usize = 60;
    let body = drawn(&prism(4), &[[[-20.0, 8.0], [20.0, 8.0]]]);
    let dense = |off: f64| {
        netted(&body, |plane, over| {
            let at = |lo: f64, hi: f64| -> Vec<f64> {
                let last = (N - 1) as f64;
                (0..N).map(|i| lo + (hi - lo) * i as f64 / last).collect()
            };
            let (us, vs) = (at(-1.0, 41.0), at(over.y_min() - 1.0, over.y_max() + 1.0));
            let knots = |t: &[f64]| KnotVector::new(1, [&t[..1], t, &t[N - 1..]].concat()).unwrap();
            let mut points: Vec<[f64; 3]> = Vec::new();
            for &u in &us {
                for &v in &vs {
                    let p = plane.point(Point2::new(u, v));
                    points.push([p.x, p.y, p.z]);
                }
            }
            points[N * N - 1][2] += off;
            let net = Net::new(N, N, points).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots(&us), knots(&vs), net, None).unwrap(),
            ))
        })
    };
    // one side of a piece, a line, as a spline of many spans
    let trimmed = |body: &Brep| {
        const SPANS: usize = 20_000;
        let id = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap()
            .id();
        let mut draft = body.edit();
        draft
            .edit_face(id, |rec| {
                let UseGeom::Pcurve { curve, interval } = &mut rec.loops[0].uses[0].geom else {
                    panic!("a pcurve")
                };
                let ts: Vec<f64> = (0..=SPANS)
                    .map(|k| interval.evaluate(k as f64 / SPANS as f64))
                    .collect();
                let points = ts.iter().map(|&t| curve.point(t)).map(|p| [p.x, p.y]);
                let knots = [&ts[..1], &ts, &ts[SPANS..]].concat();
                let knots = KnotVector::new(1, knots).unwrap();
                let line = NurbsCurve::new(knots, points.collect(), None).unwrap();
                *curve = Curve2::Nurbs(Arc::new(line));
            })
            .unwrap();
        (draft.finish(&Document::default()).unwrap().0, SPANS as u64)
    };
    let (asks, go) = (round(within(&body, 6.5)), Stop::new());
    let nets = 2 * (N * N) as u64;
    let (long, spans) = trimmed(&dense(0.0));
    for (what, on, goes, least) in [
        ("alike", dense(0.0), true, nets),
        ("a late miss", dense(1e-3), false, nets),
        ("a long trim", long, true, nets + spans),
    ] {
        let boxes = || -> Vec<bool> { on.faces().map(scx_brep::Face::uv_box_is_read).collect() };
        let before = boxes();
        let (made, all) = halted(&on, &asks, u64::MAX);
        assert_eq!(made.unwrap(), goes, "{what}");
        assert!(all > least, "{what}: {all}");
        if !goes {
            assert_eq!(boxes(), before, "{what}");
        }
        for part in [0, 1, all / 8, all / 4, all / 2, all - 1] {
            let (short, _) = read(&on, &asks, part, &go);
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{what}: {part} of {all}"
            );
            let (made, _) = halted(&on, &asks, part + 1);
            assert!(
                matches!(made, Err(InsertError::Stopped)),
                "{what}: {part} of {all}"
            );
        }
    }
    let on = dense(0.0);
    let mut asks = round(within(&on, 6.5));
    let from = on.edge(asks[0].edges[0]).unwrap().start().id();
    let (at, radii) = ([0.0, 0.0, 1.0, 1.0], [mm(1.0); 2]);
    let rolling = LawRound::RollingBall;
    let law = EdgeLaw::bspline(Measure::Radius, rolling, 1, &at, &radii, from).unwrap();
    asks[0].size = Size::Law(Arc::new(law));
    let (made, used) = read(&on, &asks, u64::MAX, &go);
    assert!(made.unwrap().is_none() && used < 20, "{used}");
}

/// Two pieces on nets over the whole plate, `n` points along u for one and along v for the other, either
/// way round: what the two nets make together is paid for before it is made, and where that is too much the
/// lines stay, at a cost that is counted and small.
#[test]
fn pieces_whose_knots_cross_are_paid_for_or_keep_their_lines() {
    let body = drawn(&prism(4), &[[[-20.0, 8.0], [20.0, 8.0]]]);
    let crossed = |n: usize, turned: bool| {
        netted(&body, |plane, over| {
            let along_u = (over.y_min() < 1.0) != turned;
            let at = |n: usize, lo: f64, hi: f64| -> Vec<f64> {
                let last = (n - 1) as f64;
                (0..n).map(|i| lo + (hi - lo) * i as f64 / last).collect()
            };
            let (nu, nv) = if along_u { (n, 2) } else { (2, n) };
            let us = at(nu, -1.0, 41.0);
            let vs = at(nv, -1.0, 41.0);
            let knots =
                |t: &[f64]| KnotVector::new(1, [&t[..1], t, &t[t.len() - 1..]].concat()).unwrap();
            let mut points: Vec<[f64; 3]> = Vec::new();
            for &u in &us {
                for &v in &vs {
                    let p = plane.point(Point2::new(u, v));
                    points.push([p.x, p.y, p.z]);
                }
            }
            let net = Net::new(nu, nv, points).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(knots(&us), knots(&vs), net, None).unwrap(),
            ))
        })
    };
    let go = Stop::new();
    for turned in [false, true] {
        let on = crossed(40, turned);
        let asks = round(within(&on, 6.5));
        let (made, all) = halted(&on, &asks, u64::MAX);
        assert!(made.unwrap(), "{turned}");
        // the cells between the two, read twice
        assert!(all > 2 * 39 * 10 * 8, "{turned}: {all}");
        for part in [all / 16, all / 8, all / 4, all / 2, all - 1] {
            let (short, _) = read(&on, &asks, part, &go);
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{turned}: {part} of {all}"
            );
            let (made, _) = halted(&on, &asks, part + 1);
            assert!(
                matches!(made, Err(InsertError::Stopped)),
                "{turned}: {part} of {all}"
            );
        }
        let on = crossed(1000, turned);
        let asks = round(within(&on, 6.5));
        let (made, used) = halted(&on, &asks, u64::MAX);
        assert!(!made.unwrap() && used < 20_000, "{turned}: {used}");
    }
}

/// The control: only a net that is flat is a floor whose lines go out. Beside the same foot and line,
/// pieces of one net that is flat to rounding lose theirs; where it bends by 2.5e-7, more than the
/// thousandth of the resolution a plane is told within, they keep them.
#[test]
fn a_floor_of_nets_that_bends_keeps_its_lines() {
    let body = drawn(&prism(4), &[[[-20.0, 8.0], [20.0, 8.0]]]);
    let asks = round(within(&body, 6.5));
    assert_eq!(asks[0].edges.len(), 4);
    let stop = Stop::new();
    for (up, goes) in [(0.0, true), (1e-12, true), (1e-6, false)] {
        let on = on_nets(&body, up);
        let (made, _) = read(&on, &asks, u64::MAX, &stop);
        assert_eq!(made.unwrap().is_some(), goes, "{up}");
    }
    assert!(read(&body, &asks, u64::MAX, &stop).0.unwrap().is_some());
}

/// A floor that is really curved is none of this reading's, on nets as before: a post of four sides on
/// a rod of radius 20 lying along x, a line drawn along the rod 8 beside its top.
#[test]
fn a_curved_floor_of_nets_is_left_with_its_lines() {
    let doc = Document::default();
    let along = Frame::new(
        Point3::new(-20.0, 0.0, -20.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let rod = made::cylinder(&along, mm(20.0), mm(40.0), &doc).unwrap();
    let at = [[6.0, 0.0], [0.0, 6.0], [-6.0, 0.0], [0.0, -6.0]].map(|[x, y]| Point2::new(x, y));
    let outline = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let post = made::extrude(&region, &Frame::WORLD, Span::new(mm(-10.0), mm(10.0)), &doc).unwrap();
    let body = joined(&rod.body, &post.body);
    let curved = |b: &Brep| -> Vec<_> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let high = -20.0 + (400.0_f64 - 64.0).sqrt();
    let line = Line::new(Point3::new(-20.0, 8.0, high), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let cut = Cut::over(Curve::Line(line), Extent1d::new(0.0, 40.0).unwrap());
    let cut = imprint_curves(
        &body,
        curved(&body)[0],
        &[cut],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    let floor = curved(&cut);
    // the post's foot: beside one piece of the rod and one side of the post, clear of its ends
    let foot: Vec<EdgeId> = cut
        .edges()
        .filter(|e| e.fins().filter(|x| floor.contains(&x.face)).count() == 1)
        .filter(|e| {
            e.ends()
                .iter()
                .all(|&v| cut.vertex(v).unwrap().point().x.abs() < 7.0)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(foot.len() >= 4, "{}", foot.len());
    let twin = scx_bodyq::nurbs_twin(&cut, &[]).unwrap().body;
    let stop = Stop::new();
    for on in [&cut, &twin] {
        assert!(
            read(on, &round(foot.clone()), u64::MAX, &stop)
                .0
                .unwrap()
                .is_none()
        );
    }
}
