// Written for solidcorex. Apache-2.0.
//! Row `PF2073`: the wall boundary of a G2 setback fill on each face. Its rounds end at their
//! setbacks on a face; the fill's boundary on that face runs from one round's rail end to the
//! other's. Truth, whatever kernel built it: a round's rail is a straight line on its face, and
//! the face keeps the side of it away from the rounded edge; so the boundary stays on that side
//! of both rails' lines (it does not hook back toward the edge) and turns one way only (no
//! inflection).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, SetBack, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// The block `[0, side]^3`.
fn block_of(side: f64) -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(side); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .unwrap()
        .id()
}

/// G2 rounds of `r[i]` on the edges through `mids`, each set back `setback` at `corner` (the
/// default rule where none): a solid with no finding of the check at `scope`.
fn run(
    body: &Brep,
    corner: Point3,
    mids: [Point3; 3],
    r: [f64; 3],
    setback: Option<f64>,
    scope: Scope,
) -> Blended {
    let v = vertex_at(body, corner);
    let edges = mids.map(|q| edge_at(body, q));
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(r)
        .map(|(e, r)| BlendAsk {
            edges: vec![*e],
            size: Size::Radius(mm(r)),
            section: G2,
        })
        .collect();
    let opts = BlendOptions {
        setbacks: setback.map_or_else(Vec::new, |s| {
            edges
                .iter()
                .map(|e| SetBack {
                    edge: *e,
                    vertex: Some(v),
                    distance: mm(s),
                })
                .collect()
        }),
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(body, &asks, &opts, &mut cx).unwrap();
    let report = scx_check::check(&got.done.body, &mut cx, scope).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert_eq!(got.fills().len(), 1);
    got
}

/// A face's wall boundary: how far it crosses its rails' lines toward the rounded edges
/// (0 where it does not) and how many times its turn changes sign.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Wall {
    pub(crate) crossing: f64,
    pub(crate) inflections: usize,
}

/// Points along an edge, `n + 1` of them, from `from`'s end.
fn along(body: &Brep, e: EdgeId, from: VertexId, n: usize) -> Vec<Point3> {
    let edge = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{e} has no curve");
    };
    #[allow(clippy::cast_precision_loss)]
    let mut pts: Vec<Point3> = (0..=n)
        .map(|i| {
            curve.point(interval.min() + (interval.max() - interval.min()) * i as f64 / n as f64)
        })
        .collect();
    if edge.ends()[0] != from {
        pts.reverse();
    }
    pts
}

/// Each face the fill meets that is neither fill nor round (a wall), with its wall boundary
/// measured against the rails of the rounds that end on it.
pub(crate) fn walls(got: &Blended) -> Vec<(FaceId, Wall)> {
    let b = &got.done.body;
    let fill: Vec<FaceId> = got.fills()[0].faces().to_vec();
    let made: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let point = |v: VertexId| b.vertex(v).unwrap().point();
    let mut out = Vec::new();
    for face in b.faces() {
        let f = face.id();
        if fill.contains(&f) || made.contains(&f) {
            continue;
        }
        let faces_of = |e: &scx_brep::Edge<'_>| e.fins().map(|x| x.face).collect::<Vec<_>>();
        let bounds: Vec<(EdgeId, [VertexId; 2])> = b
            .edges()
            .filter(|e| {
                let fs = faces_of(e);
                fs.contains(&f) && fs.iter().any(|g| fill.contains(g))
            })
            .map(|e| (e.id(), e.ends()))
            .collect();
        if bounds.is_empty() {
            continue;
        }
        // the rails on this face: edges with a round, as lines through their two ends
        let rails: Vec<[VertexId; 2]> = b
            .edges()
            .filter(|e| {
                let fs = faces_of(e);
                fs.contains(&f) && fs.iter().any(|g| made.contains(g))
            })
            .map(scx_brep::Edge::ends)
            .collect();
        // chain the boundary from a vertex on a rail
        let on_rail = |v: VertexId| rails.iter().find(|r| r.contains(&v)).copied();
        let start = bounds
            .iter()
            .flat_map(|(_, ends)| ends.iter().copied())
            .find(|&v| on_rail(v).is_some())
            .expect("a boundary end on a rail");
        let mut chain = Vec::new();
        let (mut at, mut left) = (start, bounds.clone());
        while let Some(k) = left.iter().position(|(_, ends)| ends.contains(&at)) {
            let (e, ends) = left.remove(k);
            let pts = along(b, e, at, 400);
            chain.extend(pts);
            at = if ends[0] == at { ends[1] } else { ends[0] };
        }
        let stop = at;
        assert!(left.is_empty(), "the boundary on {f} is not one chain");
        // the plane: the rail at the start and the chain's far end
        let mut crossing = 0.0_f64;
        let mut normal = Vec3::ZERO;
        for (end, other) in [(start, stop), (stop, start)] {
            let Some(rail) = on_rail(end) else { continue };
            let (a, c) = (point(rail[0]), point(rail[1]));
            let t = (c - a) / (c - a).length();
            let n = t.cross(point(other) - a);
            let n = n / n.length();
            normal = n;
            // toward the wall: the side the other end lies on
            let wall = n.cross(t);
            let wall = if (point(other) - a).dot(wall) > 0.0 {
                wall
            } else {
                -wall
            };
            for &q in &chain {
                crossing = crossing.max(-(q - a).dot(wall));
            }
        }
        // the turn's sign at each sample, ignoring turns too small to have one
        let turns: Vec<f64> = chain
            .windows(3)
            .map(|w| (w[1] - w[0]).cross(w[2] - w[1]).dot(normal))
            .collect();
        let big = turns.iter().fold(0.0_f64, |m, t| m.max(t.abs()));
        let mut inflections = 0;
        let mut sign = 0.0;
        for t in turns {
            if t.abs() <= 1e-6 * big {
                continue;
            }
            if sign != 0.0 && t.signum() != sign {
                inflections += 1;
            }
            sign = t.signum();
        }
        out.push((
            f,
            Wall {
                crossing,
                inflections,
            },
        ));
    }
    out
}

/// The block's side: long enough that the rounds' far ends are far from the corner.
const SIDE: f64 = 40.0;

/// The walls of the block's corner `(SIDE, SIDE, SIDE)`, rounds `r` set back `setback`,
/// checked at `scope`.
fn cube_corner_at(r: [f64; 3], setback: f64, scope: Scope) -> Vec<(FaceId, Wall)> {
    let s = SIDE;
    let corner = p(s, s, s);
    let mids = [p(s / 2.0, s, s), p(s, s / 2.0, s), p(s, s, s / 2.0)];
    walls(&run(&block_of(s), corner, mids, r, Some(setback), scope))
}

/// The sweeps take the import check (a solid, nothing found); the full check, one to three
/// minutes a body, runs on the card at its default setbacks.
fn cube_corner(r: [f64; 3], setback: f64) -> Vec<(FaceId, Wall)> {
    cube_corner_at(r, setback, Scope::Import)
}

/// How far a wall boundary may lie past a rail's line: its ends lie on the lines, so this is
/// the rounding of the points evaluated there (measured 3.8e-15 at most, in a block of 40).
const ON_LINE: f64 = 1e-12;

/// Each of the three walls stays on the kept side of its rails and turns one way.
pub(crate) fn hook_free(walls: &[(FaceId, Wall)], what: &str) {
    assert_eq!(walls.len(), 3, "{what}");
    for (f, w) in walls {
        assert!(w.crossing <= ON_LINE, "{what} {f}: {w:?}");
        assert_eq!(w.inflections, 0, "{what} {f}: {w:?}");
    }
}

/// Equal rounds r 2 at setbacks 2.5 to 10 (the default is 3): the pin crosses by 0.552,
/// 0.449, 0.318 and 0.095 with an inflection, and not at 10 (`bug:g2-setback-fill-hooks`).
#[test]
fn equal_g2_rounds_wall_boundaries_neither_cross_their_rails_nor_inflect() {
    for s in [2.5, 3.0, 4.0, 6.0, 10.0] {
        hook_free(&cube_corner([2.0; 3], s), &format!("r 2 s {s}"));
    }
}

/// The same corner scaled to r 5 (setbacks 2.5 times): the pin crosses by 2.5 times as much.
#[test]
fn larger_g2_rounds_wall_boundaries_neither_cross_their_rails_nor_inflect() {
    for s in [6.25, 7.5, 10.0, 15.0, 25.0] {
        hook_free(&cube_corner([5.0; 3], s), &format!("r 5 s {s}"));
    }
}

/// Unequal rounds 1.5, 2 and 2.5: the rooms differ per face, and each round takes the least
/// of its two. (A setback of 2.5 is not past the 2.5 round's radius, so its hole pinches and is
/// refused, as before PF2073.)
#[test]
fn unequal_g2_rounds_wall_boundaries_neither_cross_their_rails_nor_inflect() {
    for s in [3.0, 4.0, 6.0, 10.0] {
        hook_free(&cube_corner([1.5, 2.0, 2.5], s), &format!("unequal s {s}"));
    }
}

/// A NodeCraft-shaped part: a flat card 60 by 30 by 8, its corner rounded G2 r 3 at the
/// default setbacks (the case SolidCraft showed hooked).
#[test]
fn a_card_s_g2_corner_at_the_default_setbacks_does_not_hook() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = made::block(&frame, [mm(60.0), mm(30.0), mm(8.0)], &Document::default())
        .unwrap()
        .body;
    let mids = [p(30.0, 30.0, 8.0), p(60.0, 15.0, 8.0), p(60.0, 30.0, 4.0)];
    let got = run(&body, p(60.0, 30.0, 8.0), mids, [3.0; 3], None, Scope::Full);
    hook_free(&walls(&got), "card");
}
