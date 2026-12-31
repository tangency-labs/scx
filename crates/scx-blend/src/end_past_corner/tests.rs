// Written for solidcorex. Apache-2.0.
//! What the look at a corner costs, and which piece it takes there, on bodies with a piece cut out by hand.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::*;
use crate::{Chamfer, EdgeExtension};

/// The joint, and the size of the chamfers.
const AT: Point3 = Point3::new(2.0, 0.0, 0.0);
const SIZE: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let made = boolean(a, b, op, &mut PlainCx::new().cx(&doc));
    made.unwrap().body
}

fn block(at: Point3, z: Vec3, x: Vec3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(at, z, x).unwrap();
    let block = made::block(&frame, size.map(mm), &Document::default());
    block.unwrap().body
}

fn chamfers(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(SIZE))),
        section: Section::Chord,
    }
}

/// A bar 12 by 12 along x, an edge of it on the axis from the boss's wall at the origin to [`AT`]. There a
/// slanting end cuts it, and the edge goes on in two: along `low` on the bottom, along `side` on the side.
fn part(boss: &Brep, [low, side]: [Vec3; 2]) -> Brep {
    let bar = block(
        Point3::new(-2.5, 0.0, 0.0),
        Vec3::Z,
        Vec3::X,
        [16.5, 12.0, 12.0],
    );
    let off = low.cross(side);
    let corner = AT - low * 50.0 - off.cross(low).normalized().unwrap().as_vec() * 50.0;
    let end = block(corner, off, low, [100.0; 3]);
    joined(
        &joined(&bar, &end, BooleanOp::Subtract),
        boss,
        BooleanOp::Union,
    )
}

/// A ball whose centre is as far from the bar's bottom as from its side.
fn ball() -> Brep {
    let at = Frame::new(Point3::new(-2.5, 6.0, 6.0), Vec3::Z, Vec3::X).unwrap();
    let made = made::sphere(&at, mm(78.25_f64.sqrt()), &Document::default());
    made.unwrap().body
}

/// An upright post.
fn post() -> Brep {
    let at = Frame::new(Point3::new(-2.5, 6.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let made = made::cylinder(&at, mm(6.5), mm(20.0), &Document::default());
    made.unwrap().body
}

/// The edge from [`AT`] along `way`.
fn edge_along(body: &Brep, way: Vec3) -> EdgeId {
    let v = joint(body);
    let mut star = body.vertex(v).unwrap().edges().map(scx_brep::Edge::id);
    star.find(|&e| leaving(body, e, v).is_some_and(|d| (d - way).length() < 1e-9))
        .unwrap()
}

fn joint(body: &Brep) -> VertexId {
    let mut all = body.vertices();
    all.find(|v| v.point().distance(AT) < 1e-9).unwrap().id()
}

/// `body` without what the chamfer along `way` takes beside its foot on the face that lies along `across`
/// from it.
fn without_foot(body: &Brep, way: Vec3, across: Vec3) -> Brep {
    let n = way.cross(across);
    let at = AT - way * 3.0 + across * 2.0 - n * 0.9;
    joined(
        body,
        &block(at, n, way, [8.0, 2.1, 1.8]),
        BooleanOp::Subtract,
    )
}

fn seen(
    body: &Brep,
    asks: &[BlendAsk],
    out: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(VertexId, FaceId)>, InsertError> {
    let of = (body, asks, &BlendOptions::default(), Proofs::Sample);
    taken(of, out, budget, stop)
}

fn look<'a>(body: &'a Brep, asks: &'a [BlendAsk]) -> Look<'a> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    Look {
        body,
        asks,
        picks: Picks::of(body, asks, &mut budget, &stop).unwrap(),
        follows: Follows::of(&BlendOptions::default(), &mut budget, &stop).unwrap(),
        tol: 1e-5,
        proofs: Proofs::Sample,
    }
}

/// The two ways the edge goes on alike, and the ways across to their feet on the bottom and on the side.
fn even() -> ([Vec3; 2], [Vec3; 2]) {
    let h = 0.5_f64.sqrt();
    (
        [Vec3::new(h, h, 0.0), Vec3::new(h, 0.0, h)],
        [Vec3::new(-h, h, 0.0), Vec3::new(-h, 0.0, h)],
    )
}

/// The part with the ball, and its mirror image, on which the two edges have changed numbers.
fn both_numberings() -> [Brep; 2] {
    let one = part(&ball(), even().0);
    let doc = Document::default();
    let swap = Affine::reflection(Point3::ORIGIN, Vec3::new(0.0, 1.0, -1.0)).unwrap();
    let mut other = one.edit();
    other.transform(&swap, &doc).unwrap();
    let other = other.finish(&doc).unwrap().0;
    [one, other]
}

/// Two edges go on as straight as each other past a ball: whichever has lost what lies behind the ball is
/// seen, in either numbering.
#[test]
fn of_two_pieces_as_straight_the_numbers_choose_none() {
    let (ways, across) = even();
    let mut first = Vec::new();
    for body in both_numberings() {
        let [a, b] = ways.map(|w| edge_along(&body, w));
        first.push(a < b);
        let e = edge_along(&body, -Vec3::X);
        let asks = [chamfers(vec![e, a, b])];
        let v = joint(&body);
        let look = look(&body, &asks);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let from = look.far_end(e, v).unwrap();
        let walls = look.walls(e, from, &mut budget, &stop).unwrap();
        assert_eq!(walls.len(), 1);
        let at = |out: &Brep| seen(&body, &asks, out, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(at(&body).unwrap(), None);
        for (k, next) in [a, b].into_iter().enumerate() {
            let out = without_foot(&body, ways[k], across[k]);
            assert_eq!(at(&out).unwrap(), Some((v, walls[0].face)), "{k}");
            // the other piece alone does not show it
            for x in [a, b] {
                let got = look.cut_behind(&out, (e, x, v), &walls[0], &mut budget, &stop);
                assert_eq!(got.unwrap(), x == next, "{k}");
            }
        }
    }
    assert_ne!(first[0], first[1], "the image has the same order of edges");
}

/// Past an upright post the side's edge goes on straighter than the bottom's, which turns by 45 degrees:
/// the post stands on the bottom all the same, and the piece on the bottom is the one that is to stop.
#[test]
fn the_piece_on_the_face_the_wall_stands_on_goes_on() {
    let ([low, _], [across, _]) = even();
    let h = 0.75_f64.sqrt();
    let side = Vec3::new(h, 0.0, 0.5);
    let body = part(&post(), [low, side]);
    let [e, a, b] = [-Vec3::X, low, side].map(|w| edge_along(&body, w));
    for edges in [vec![e, a, b], vec![b, a, e]] {
        let asks = [chamfers(edges)];
        let at = |out: &Brep| {
            let got = seen(&body, &asks, out, &mut Budget::unlimited(), &Stop::new());
            got.unwrap().map(|(v, _)| v)
        };
        assert_eq!(at(&body), None);
        assert_eq!(at(&without_foot(&body, low, across)), Some(joint(&body)));
        let up = Vec3::new(-0.5, 0.0, h);
        assert_eq!(at(&without_foot(&body, side, up)), None);
    }
}

/// The look of a corner on every short grant ends as such, and so does each part of it on a stop.
#[test]
fn a_short_grant_and_a_stop_end_the_look() {
    let ([low, side], [across, _]) = even();
    let body = part(&ball(), [low, side]);
    let [e, a, b] = [-Vec3::X, low, side].map(|w| edge_along(&body, w));
    let asks = [chamfers(vec![e, a, b])];
    let out = without_foot(&body, low, across);
    let go = Stop::new();
    let mut full = Budget::new(u64::MAX);
    let found = seen(&body, &asks, &out, &mut full, &go).unwrap();
    let used = full.used();
    for grant in (0..used).filter(|g| *g < 64 || g % (used / 64 + 1) == 0 || g + 1 == used) {
        let got = seen(&body, &asks, &out, &mut Budget::new(grant), &go);
        assert!(
            matches!(got, Err(InsertError::Exhausted(_))),
            "{grant} of {used}: {got:?}"
        );
    }
    let got = seen(&body, &asks, &out, &mut Budget::new(used), &go);
    assert_eq!(got.unwrap(), found);

    let look = look(&body, &asks);
    let v = joint(&body);
    let from = look.far_end(e, v).unwrap();
    let mut budget = Budget::unlimited();
    let wall = look.walls(e, from, &mut budget, &go).unwrap().remove(0);
    let stop = Stop::new();
    stop.set();
    let stopped = [
        seen(&body, &asks, &out, &mut budget, &stop).err(),
        look.taken(&out, &mut budget, &stop).err(),
        look.leads_on(e, v, &mut budget, &stop).err(),
        look.walls(e, from, &mut budget, &stop).err(),
        look.followed(&out, (e, v), &wall, &mut budget, &stop).err(),
        look.cut_behind(&out, (e, a, v), &wall, &mut budget, &stop)
            .err(),
    ];
    for (i, got) in stopped.into_iter().enumerate() {
        assert!(matches!(got, Some(InsertError::Stopped)), "{i}: {got:?}");
    }
}

/// A prism over a rim in `n` pieces: the rim's edges around the bottom in order, the body, and the upright
/// edge between the last one and the first.
fn prism(n: usize) -> (Vec<EdgeId>, Brep, EdgeId) {
    let at = |i: usize| {
        let t = core::f64::consts::TAU * (i % n) as f64 / n as f64;
        Point2::new(50.0 * fmath::cos(t), 50.0 * fmath::sin(t))
    };
    let doc = Document::default();
    let ring = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    let span = made::Span::new(mm(0.0), mm(10.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc);
    let body = body.unwrap().body;
    let near = |x: Point2, z: f64| {
        let mut all = body.edges();
        all.find(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            let m = a + (b - a) * 0.5;
            fmath::hypot(m.x - x.x, m.y - x.y) < 1e-6 && (m.z - z).abs() < 1e-6
        })
        .unwrap()
        .id()
    };
    let rim = (0..n)
        .map(|i| near(at(i) + (at(i + 1) - at(i)) * 0.5, 0.0))
        .collect();
    let up = near(at(0), 5.0);
    (rim, body, up)
}

/// A long pick with no corner of three costs one unit for each edge, closed or open. With a corner the look
/// is walked once from each open end, and a rim of four times the pieces costs four times as much.
#[test]
fn a_long_pick_is_paid_by_its_length() {
    let mut costs = Vec::new();
    for n in [50, 200] {
        let (rim, body, up) = prism(n);
        let cost = |edges: Vec<EdgeId>| {
            let mut budget = Budget::new(u64::MAX);
            let asks = [chamfers(edges)];
            let got = seen(&body, &asks, &body, &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), None);
            budget.used()
        };
        let with = |x: &[EdgeId]| x.iter().copied().chain([up]).collect::<Vec<_>>();
        let many = n as u64;
        assert_eq!(cost(rim.clone()), many);
        assert_eq!(cost(rim[1..].to_vec()), many - 1);
        // the rim closed, and one end of it at the corner
        costs.push([cost(with(&rim)), cost(with(&rim[..n - 1]))]);
        // the open end two edges past the corner, the other a rim's length from it
        let cut: Vec<EdgeId> = (0..n).filter(|&i| i != 2).map(|i| rim[i]).collect();
        costs.last_mut().unwrap()[1] = cost(with(&cut));
        assert!(costs.last().unwrap()[1] > 2 * many);
    }
    for k in 0..2 {
        assert!(costs[1][k] <= 4 * costs[0][k], "{costs:?}");
    }
}

/// The index of the listed ends gives what the list read from its start gives, whatever its order.
#[test]
fn the_first_listed_end_that_holds_is_kept() {
    let body = block(Point3::ORIGIN, Vec3::Z, Vec3::X, [1.0; 3]);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).take(2).collect();
    let ends: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).take(2).collect();
    let mut entries = Vec::new();
    for edge in [edges[0], edges[1]] {
        for vertex in [None, Some(ends[0]), Some(ends[1])] {
            for extension in [SurfaceExtension::Follow, SurfaceExtension::Tangent] {
                entries.push(EdgeExtension {
                    edge,
                    extension,
                    vertex,
                });
            }
        }
    }
    let mut lists = vec![Vec::new()];
    for x in &entries {
        lists.push(vec![*x]);
        for y in &entries {
            lists.push(vec![*x, *y]);
            lists.extend(entries.iter().map(|z| vec![*x, *y, *z]));
        }
    }
    for listed in lists {
        let opts = BlendOptions {
            edge_extensions: listed,
            ..BlendOptions::default()
        };
        let mut budget = Budget::new(u64::MAX);
        let index = Follows::of(&opts, &mut budget, &Stop::new()).unwrap();
        assert_eq!(budget.used(), opts.edge_extensions.len() as u64);
        for &e in &edges {
            for &v in &ends {
                let (all, listed) = (opts.surface_extension, &opts.edge_extensions);
                let read = crate::corner::extension_at(all, listed, e, v);
                assert_eq!(index.at(e, v), read, "{listed:?}");
            }
        }
    }
}
