// Written for solidcorex. Apache-2.0.
//! Row `PF899`, the pin's `cov-fillet-exact-cylinders-touching-at-a-point-r1` #3: two pipes
//! touching at one point (R10 about y = 0, z = -10 along x, and R5 about x = 0, z = -5 along
//! y), joined and cut at z = -2. The concave arc of their edge on the +y side, from (4, 6, -2)
//! down through (0, 10, -10) to (-4, 6, -2), is rounded 1. The pin's Boolean leaves the arc
//! cut in links ([`PIN`]); scx builds the links cut deep in the arc, on one curve or each on
//! its own (row `PF992`), and plans the cut near the end past the chain's end (row `PF997`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, mirrored, moved, turned};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn extruded(segs: Vec<Segment>, frame: &Frame, from: f64, to: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(from), Length::from_mm(to));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// A disc of radius `r` about `c`, as two arcs through `c` plus and minus `r` along v.
fn disc(c: Point2, r: f64) -> Vec<Segment> {
    let (a, b) = (Point2::new(c.x, c.y + r), Point2::new(c.x, c.y - r));
    vec![
        Segment::arc(c, a, b, Sense::Forward),
        Segment::arc(c, b, a, Sense::Forward),
    ]
}

/// The two pipes joined and cut at z = -2.
fn part() -> Brep {
    // along x: frame x is world y, frame y world z
    let fa = Frame::new(
        Point3::new(-20.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let a = extruded(disc(Point2::new(0.0, -10.0), 10.0), &fa, 0.0, 40.0);
    // along y: frame x is world x, frame y world -z
    let fb = Frame::new(
        Point3::new(0.0, -20.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = extruded(disc(Point2::new(0.0, 5.0), 5.0), &fb, 0.0, 40.0);
    let p = Point2::new;
    let square = [
        p(-30.0, -30.0),
        p(30.0, -30.0),
        p(30.0, 30.0),
        p(-30.0, 30.0),
    ];
    let lines = (0..4).map(|i| Segment::line(square[i], square[(i + 1) % 4]));
    let top = extruded(lines.collect(), &Frame::WORLD, -2.0, 10.0);
    let both = with_cx(|cx| {
        boolean_with(
            &a,
            &b,
            BooleanOp::Union,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| {
        boolean_with(
            &both,
            &top,
            BooleanOp::Subtract,
            scx_brep::op::MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body
}

/// The edges between the two pipes on the +y side.
fn arc_edges(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let cylinders = e
                .fins()
                .filter(|f| {
                    body.face(f.face)
                        .is_some_and(|f: Face<'_>| matches!(f.surface(), Surface::Cylinder(_)))
                })
                .count();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            cylinders == 2 && mid.y > 0.0
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }]
}

fn blended(body: &Brep, edges: Vec<EdgeId>) -> Result<Blended, InsertError> {
    with_cx(|cx| blend(body, &round(edges), cx))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// `body` with its arc cut at each of `at`, points on it.
fn cut_at(body: &Brep, at: &[Point3]) -> Brep {
    let mut body = body.clone();
    for &q in at {
        let mut best = (f64::INFINITY, None);
        for e in arc_edges(&body) {
            let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
                continue;
            };
            let (lo, hi) = (interval.min(), interval.max());
            let n = 4000;
            let d = |t: f64| (curve.point(t) - q).length();
            let i = (1..n)
                .min_by(|&i, &j| {
                    let ti = lo + (hi - lo) * f64::from(i) / f64::from(n);
                    let tj = lo + (hi - lo) * f64::from(j) / f64::from(n);
                    d(ti).total_cmp(&d(tj))
                })
                .unwrap();
            let step = (hi - lo) / f64::from(n);
            let (mut a, mut b) = (lo + step * f64::from(i - 1), lo + step * f64::from(i + 1));
            for _ in 0..200 {
                let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                if d(m1) < d(m2) {
                    b = m2;
                } else {
                    a = m1;
                }
            }
            let t = 0.5 * (a + b);
            if d(t) < best.0 {
                best = (d(t), Some((e, t)));
            }
        }
        assert!(best.0 < 1e-6, "{q:?} {}", best.0);
        let (edge, t) = best.1.unwrap();
        let mut draft = body.edit();
        draft.split_edge(edge, t).unwrap();
        body = draft.finish(&Document::default()).unwrap().0;
    }
    body
}

/// The pin's cuts of the arc: where its Boolean cut it for the faces it took away.
const PIN: [Point3; 3] = [
    Point3::new(4.942812899955534, 8.178681931579773, -4.245943877398263),
    Point3::new(-4.942812899955534, 8.178681931579773, -4.245943877398263),
    Point3::new(-4.089340965789886, 6.160554270638208, -2.1229719386991315),
];

/// `body` with each edge of its arc on its own curve: the curve cut to the edge's interval.
fn pieces(body: &Brep) -> Brep {
    let mut draft = body.edit();
    for e in arc_edges(body) {
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(n),
            interval,
        } = body.edge(e).unwrap().shape()
        else {
            panic!()
        };
        let piece = n.trimmed(*interval).unwrap();
        let interval = piece.domain();
        draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(std::sync::Arc::new(piece)),
            interval,
        };
    }
    for f in body.faces().map(Face::id).collect::<Vec<_>>() {
        let _ = draft.write_pcurves(f, &Document::default());
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The case's analytic volume (the corpus case's own): the two cut pipes less their overlap,
/// 13437.742049099792 by the integral, and what the round adds, by the flux of the position.
const ANALYTIC: f64 = 13442.703130586538;

/// `body` placed by `map`, its arc rounded 1: the volume, within 1e-6 of the analytic as the
/// case grades it, and the counts.
fn rounded(body: &Brep, map: &Map) -> (f64, [usize; 3]) {
    // the arc read before the body is moved: a move keeps the ids
    let edges = arc_edges(body);
    let body = moved(body, map).unwrap();
    let made = blended(&body, edges).unwrap_or_else(|e| panic!("{} {e:?}", map.name));
    let b = &made.done.body;
    sound(b);
    let v = vol(b);
    assert!((v - ANALYTIC).abs() <= 1e-6 * ANALYTIC, "{} {v}", map.name);
    (v, counts(b))
}

fn maps() -> [Map; 3] {
    [Map::IDENTITY, turned(), mirrored()]
}

/// The arc whole, and cut deep in it at either of the pin's cuts there: cut deep, the two
/// links' rounds are one group on one net (row PF2544, the pin's one geometry per smooth edge
/// sequence), merged across their Join into one round face, as on the whole arc. Each of its two
/// rails is one edge too (row PF7073): the vertices where the cut's section met the rails parted
/// smooth curves between the same two faces, so the counts are the whole arc's.
#[test]
fn the_arc_whole_and_cut_deep() {
    for map in maps() {
        let (_, n) = rounded(&part(), &map);
        assert_eq!(n, [9, 21, 14], "{}", map.name);
        for at in [PIN[0], PIN[1]] {
            let (_, n) = rounded(&cut_at(&part(), &[at]), &map);
            assert_eq!(n, [9, 21, 14], "{}", map.name);
        }
    }
}

/// Row `PF992`: each link on a curve of its own (one grouped face, row PF2544), cut from the exact quartic (a single rational
/// Bezier over its own short span). Cut deep in the arc the round is the same as on the
/// links of one curve: the spine's derivative boxes over a run come from its homogeneous
/// hodograph by the quotient rule, where the interval evaluator's 4th-order box over the
/// short span was 1e6 times as wide and the trace found no series.
#[test]
fn pieces_of_the_quartic_on_curves_of_their_own() {
    for map in maps() {
        for at in [PIN[0], PIN[1]] {
            let (v, n) = rounded(&pieces(&cut_at(&part(), &[at])), &map);
            let (one, _) = rounded(&cut_at(&part(), &[at]), &map);
            assert_eq!(n, [9, 21, 14], "{}", map.name);
            assert!((v - one).abs() <= 1e-9 * one, "{} {v} {one}", map.name);
        }
    }
}

/// Row `PF997`: cut at the pin's point near the end, (-4.09, 6.16, -2.12), alone or with the
/// other two, the short end link's rails are off their faces along the whole link, and the
/// long link's leave across their supports' side edges at the chain's end, onto the end
/// plane: the pin's `leaves_past_an_end`. The plan traces the end link past the end, its
/// rails on their supports continued; the long link's round ends on the plane's cut to the
/// join's section, the section and the cut on, and the end link's round below the plane is
/// a lens bounded by the section and the plane's cut round its tip. One round face per link
/// cut near the end alone; with all three cuts two of the four links are one group, merged
/// into one face with one edge on each pipe (rows PF2544, PF7073: 11 faces, 12 before; the pin's
/// own body of the case, cut by its Boolean, records 14 raw faces, scx 12 there, 13 before):
/// the volume the analytic's, the body sound. On curves of their own as on one
/// curve, placed as the case is, turned and mirrored.
#[test]
fn cut_near_the_end_builds_a_lens_past_the_end() {
    for map in maps() {
        for (cut, n) in [
            (cut_at(&part(), &[PIN[2]]), [10, 24, 16]),
            (cut_at(&part(), &PIN), [11, 27, 18]),
        ] {
            let (_, got) = rounded(&cut, &map);
            let (_, pgot) = rounded(&pieces(&cut), &map);
            assert_eq!(got, n, "{}", map.name);
            assert_eq!(pgot, n, "{}", map.name);
        }
    }
}

/// The arc rounded under `proofs`.
fn blended_under(body: &Brep, edges: Vec<EdgeId>, proofs: Proofs) -> Blended {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &round(edges), &mut cx).unwrap_or_else(|e| panic!("{proofs:?} {e:?}"))
}

/// The uses of `b` whose bound is recorded `Deferred { PcurveEdgeGap }`.
fn seen_gaps(b: &Brep) -> usize {
    b.edges()
        .flat_map(|e| e.uses().collect::<Vec<_>>())
        .filter(|u| {
            u.bound().is_some_and(|r| {
                r.basis
                    == Basis::Deferred {
                        owed: Owed::PcurveEdgeGap,
                    }
            })
        })
        .count()
}

/// Row PF3744: under `Proofs::Sample` the gaps of the round's new spline edges from their
/// faces are read at samples, as the pin's trim with "Certify geometry" off
/// (`sampled_trim_raise_distance`), and recorded `Deferred { PcurveEdgeGap }` (here the
/// certified search was 73% of the op). Under Prove and Defer none is (the brief keeps them as
/// they were). The sampled body has the proved body's counts and the case's volume, and the
/// Full check, which runs under Prove and proves each deferred gap in place, finds nothing and
/// leaves undecided only what it leaves on the proved body.
#[test]
fn sample_reads_the_new_edges_gaps_at_samples() {
    let body = part();
    let edges = arc_edges(&body);
    let prove = blended_under(&body, edges.clone(), Proofs::Prove);
    let defer = blended_under(&body, edges.clone(), Proofs::Defer);
    let sample = blended_under(&body, edges, Proofs::Sample);
    let (p, d, s) = (&prove.done.body, &defer.done.body, &sample.done.body);
    assert_eq!((seen_gaps(p), seen_gaps(d)), (0, 0));
    assert!(seen_gaps(s) > 0);
    assert_eq!(counts(s), counts(p));
    let v = vol(s);
    assert!((v - ANALYTIC).abs() <= 1e-6 * ANALYTIC, "{v}");
    let full = |b: &Brep| with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    let (report, proved) = (full(s), full(p));
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    // what the check leaves undecided on the proved body (an intersection with the round's
    // procedural face it does not run), and nothing more
    assert_eq!(report.undecided, proved.undecided);
}
