// Written for solidcorex. Apache-2.0.
//! Which curve made which new edge and vertex of `imprint_curves` (#4158): every edge that isn't a
//! piece of a side and every new vertex is named, and what the names say is held against where the
//! edge or the vertex lies.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, Cut, Imprinted, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::{block, cylinder};

/// The resolution of a plain document.
const NEAR: f64 = 1e-5;

/// How far an edge's stretch may run past the end of the curve given, in the curve's parameter: the edge ends where the
/// curve meets the side, which rounds apart from the end as given.
const END: f64 = 1e-9;

fn frame(o: [f64; 3], from: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(from), fmath::sin(from), 0.0),
    )
    .unwrap()
}

/// A block from the origin and its top, as planes and as a spline copy.
fn blocks(size: [f64; 3]) -> [(Brep, FaceId); 2] {
    let made = block(
        &frame([0.0; 3], 0.0),
        size.map(Length::from_mm),
        &Document::default(),
    )
    .unwrap();
    let twin = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
    [(made.body, made.faces.top), (twin, made.faces.top)]
}

fn line(a: [f64; 3], b: [f64; 3]) -> Cut {
    let l = Line::through(Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2])).unwrap();
    Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

fn circle(c: [f64; 3], r: f64, from: f64) -> Circle {
    Circle::new(frame(c, from), Length::from_mm(r), Sense::Forward).unwrap()
}

fn whole(c: Circle) -> Cut {
    Cut::whole(Curve::Circle(c))
}

/// The circle as a closed spline.
fn spline(c: Circle) -> Cut {
    let turn = Extent1d::new(0.0, TAU).unwrap();
    let s = Curve::Circle(c).nurbs_over(turn).unwrap();
    Cut::over(Curve::Nurbs(Arc::new(s)), turn)
}

fn run(body: &Brep, face: FaceId, cuts: &[Cut]) -> Imprinted {
    under(body, face, cuts, &Settings::new(), &Stop::new()).unwrap()
}

fn under(
    body: &Brep,
    face: FaceId,
    cuts: &[Cut],
    settings: &Settings,
    stop: &Stop,
) -> Result<Imprinted, BooleanError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    imprint_curves(body, face, cuts, &mut cx)
}

/// How far `p` is from `curve` over `over`.
fn off(curve: &Curve, over: Option<Extent1d>, p: Point3) -> f64 {
    let over = over.or_else(|| match curve.domain() {
        ParamDomain::Bounded(t) => Some(t),
        _ => None,
    });
    let found = curve
        .invert_within(p, over.as_ref(), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let t = found.foot().at;
    let t = over.map_or(t, |o| t.clamp(o.min(), o.max()));
    curve.point(t).distance(p)
}

fn shape(body: &Brep, e: EdgeId) -> (Curve, Extent1d) {
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape().clone() else {
        panic!("an edge with a curve");
    };
    (curve, interval)
}

/// Holds every name of `r` against where its edge or vertex lies: an edge on all its curves and on
/// no other, a vertex on every curve and side it names and on no other. Gives the counts of both.
fn hold(body: &Brep, face: FaceId, cuts: &[Cut], r: &Imprinted) -> (usize, usize) {
    let out = &r.done.body;
    let from_a_side = |e: EdgeId| {
        let from = r.done.changes.edges.origins(e).unwrap();
        from.iter().any(|o| matches!(o, Origin::Edge(_)))
    };
    let new: BTreeSet<EdgeId> = (out.edges().map(scx_brep::Edge::id))
        .filter(|&e| body.edge(e).is_none() && !from_a_side(e))
        .collect();
    assert_eq!(new, r.edges.keys().copied().collect(), "every new edge");
    let new: BTreeSet<VertexId> = (out.vertices().map(scx_brep::Vertex::id))
        .filter(|&v| body.vertex(v).is_none())
        .collect();
    assert_eq!(
        new,
        r.vertices.keys().copied().collect(),
        "every new vertex"
    );
    for (&e, curves) in &r.edges {
        let (c, t) = shape(out, e);
        let at = [0.2, 0.5, 0.8].map(|k| c.point(t.min() + k * t.length()));
        let on: BTreeSet<usize> = (0..cuts.len())
            .filter(|&i| {
                at.iter()
                    .all(|&p| off(cuts[i].curve(), cuts[i].interval(), p) <= NEAR)
            })
            .collect();
        assert_eq!(&on, curves, "{e:?}");
        // its own curve is the curve given, over a stretch of that curve's own parameter
        for &i in curves {
            assert_eq!(c, *cuts[i].curve(), "{e:?}");
            if let Some(whole) = cuts[i].interval() {
                assert!(
                    whole.min() - END <= t.min() && t.max() <= whole.max() + END,
                    "{e:?}: {t:?} of {whole:?}"
                );
            }
        }
        // what the changes say stays as it was: the face alone
        let from: Vec<Origin> = r
            .done
            .changes
            .edges
            .origins(e)
            .unwrap()
            .iter()
            .copied()
            .collect();
        assert_eq!(from, [Origin::Face(face)]);
    }
    let sides: BTreeSet<EdgeId> = (body.face(face).unwrap().loops())
        .flat_map(|l| l.uses().map(|u| u.edge().id()))
        .collect();
    for (&v, named) in &r.vertices {
        let p = out.vertex(v).unwrap().point();
        let on: BTreeSet<usize> = (0..cuts.len())
            .filter(|&i| off(cuts[i].curve(), cuts[i].interval(), p) <= NEAR)
            .collect();
        assert_eq!(on, named.curves, "{v:?} at {p:?}");
        let on: BTreeSet<EdgeId> = (sides.iter().copied())
            .filter(|&e| {
                let (c, t) = shape(body, e);
                off(&c, Some(t), p) <= NEAR
            })
            .collect();
        assert_eq!(on, named.sides, "{v:?} at {p:?}");
    }
    (r.edges.len(), r.vertices.len())
}

/// The example of #4158: a sheet of 40 by 20 and two lines across it.
#[test]
fn each_of_two_lines_names_its_edge_and_its_ends() {
    let cuts = [
        line([10.0, 0.0, 1.0], [10.0, 20.0, 1.0]),
        line([20.0, 0.0, 1.0], [20.0, 20.0, 1.0]),
    ];
    for (body, top) in blocks([40.0, 20.0, 1.0]) {
        let r = run(&body, top, &cuts);
        assert_eq!(hold(&body, top, &cuts, &r), (2, 4));
        let named: Vec<(f64, Vec<usize>)> = (r.edges.iter())
            .map(|(&e, c)| {
                let (curve, t) = shape(&r.done.body, e);
                (curve.point(t.mid()).x, c.iter().copied().collect())
            })
            .collect();
        for want in [(10.0, vec![0]), (20.0, vec![1])] {
            assert!(named.contains(&want), "{named:?}");
        }
        // each end is on one curve and one side
        for v in r.vertices.values() {
            assert_eq!((v.curves.len(), v.sides.len()), (1, 1), "{v:?}");
        }
    }
}

/// Curves that cross, that end on one another, that go on from one another and that end at a corner
/// of the face, in either order of the list.
#[test]
fn crossings_ends_and_corners_name_what_meets_there() {
    let z = 1.0;
    let crossing = [
        line([0.0, 5.0, z], [10.0, 5.0, z]),
        line([5.0, 0.0, z], [5.0, 10.0, z]),
        line([0.0, 2.0, z], [10.0, 8.5, z]),
    ];
    let ending = [
        line([0.0, 5.0, z], [10.0, 5.0, z]),
        line([4.0, 5.0, z], [7.0, 10.0, z]),
        line([4.0, 5.0, z], [3.0, 0.0, z]),
    ];
    let chained = [
        line([0.0, 5.0, z], [4.0, 5.0, z]),
        line([4.0, 5.0, z], [6.0, 7.0, z]),
        line([6.0, 7.0, z], [10.0, 7.0, z]),
    ];
    let cornered = [
        line([0.0, 0.0, z], [10.0, 10.0, z]),
        line([0.0, 10.0, z], [5.0, 5.0, z]),
    ];
    for (body, top) in blocks([10.0, 10.0, z]) {
        for (cuts, want) in [
            (&crossing[..], (9, 9)),
            (&ending[..], (4, 5)),
            (&chained[..], (3, 4)),
            (&cornered[..], (3, 1)),
        ] {
            let r = run(&body, top, cuts);
            assert_eq!(hold(&body, top, cuts, &r), want);
            let turned: Vec<Cut> = cuts.iter().rev().cloned().collect();
            let back = run(&body, top, &turned);
            assert_eq!(hold(&body, top, &turned, &back), want);
        }
    }
}

/// Closed curves: one alone has the one vertex where it starts, and lines cut another into pieces
/// that all name it.
#[test]
fn closed_curves_name_their_pieces_and_their_start() {
    let z = 1.0;
    for (body, top) in blocks([10.0, 10.0, z]) {
        for from in [0.0, 1.0] {
            let round = circle([5.0, 5.0, z], 2.0, from);
            for cut in [whole(round), spline(round)] {
                let r = run(&body, top, std::slice::from_ref(&cut));
                let cuts = [cut];
                assert_eq!(hold(&body, top, &cuts, &r), (1, 1));
            }
        }
        // the circle starts where the line crosses it
        let cuts = [
            whole(circle([5.0, 5.0, z], 2.0, 0.0)),
            line([0.0, 5.0, z], [10.0, 5.0, z]),
        ];
        let r = run(&body, top, &cuts);
        assert_eq!(hold(&body, top, &cuts, &r), (5, 4));
    }
}

/// A ring round a cylinder's wall and an upright line: the ring is cut at the seam, a side of the
/// wall, and by the line.
#[test]
fn a_ring_and_a_line_on_a_wall_name_their_pieces() {
    let made = cylinder(
        &frame([0.0; 3], 0.0),
        Length::from_mm(1.0),
        Length::from_mm(1.0),
        &Document::default(),
    )
    .unwrap();
    for from in [0.0, 1.0, PI] {
        let (c, s) = (fmath::cos(2.0), fmath::sin(2.0));
        let cuts = [
            spline(circle([0.0, 0.0, 0.5], 1.0, from)),
            line([c, s, 0.0], [c, s, 1.0]),
        ];
        let r = run(&made.body, made.faces.wall, &cuts);
        hold(&made.body, made.faces.wall, &cuts, &r);
        let pieces = |i: usize| r.edges.values().filter(|c| c.contains(&i)).count();
        assert_eq!(pieces(1), 2);
        assert!(pieces(0) >= 2, "{from}: {:?}", r.edges);
    }
}

/// Two faces of one body cut one after the other: each call names its own curves, and the vertex on
/// the edge between the two faces is the first call's.
#[test]
fn two_faces_cut_in_turn_name_their_own_curves() {
    let made = block(
        &frame([0.0; 3], 0.0),
        [10.0, 10.0, 10.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap();
    let on_top = [
        line([0.0, 3.0, 10.0], [10.0, 3.0, 10.0]),
        line([6.0, 0.0, 10.0], [6.0, 10.0, 10.0]),
    ];
    let one = run(&made.body, made.faces.top, &on_top);
    assert_eq!(hold(&made.body, made.faces.top, &on_top, &one), (4, 5));
    let side = (one.done.body.faces())
        .find(|f| {
            let at = f.record().inner_uv().map(|uv| f.surface().point(uv));
            at.is_some_and(|p| p.y.abs() < 1e-9)
        })
        .unwrap()
        .id();
    let on_side = [
        line([6.0, 0.0, 10.0], [6.0, 0.0, 0.0]),
        line([0.0, 0.0, 4.0], [10.0, 0.0, 4.0]),
    ];
    let two = run(&one.done.body, side, &on_side);
    assert_eq!(hold(&one.done.body, side, &on_side, &two), (4, 4));
}

/// Two curves that run along each other are refused, whatever they are drawn as: so no new edge lies along more
/// than one, and each has one name.
#[test]
fn curves_that_share_a_stretch_are_refused() {
    let z = 1.0;
    let bow = |h: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let hull = vec![[0.0, 5.0, z], [5.0, 5.0 + h, z], [10.0, 5.0, z]];
        Cut::whole(Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, hull, None).unwrap(),
        )))
    };
    let across = || line([0.0, 5.0, z], [10.0, 5.0, z]);
    let round = circle([5.0, 5.0, z], 2.0, 0.3);
    let arc = Cut::over(Curve::Circle(round), Extent1d::new(0.5, 2.0).unwrap());
    let cases = [
        ("a line twice", [across(), across()]),
        (
            "a line and back",
            [across(), line([10.0, 5.0, z], [0.0, 5.0, z])],
        ),
        ("a line and a straight spline", [across(), bow(0.0)]),
        ("a line and a spline beside it", [across(), bow(4e-6)]),
        ("a straight spline twice", [bow(0.0), bow(0.0)]),
        ("a circle twice", [whole(round), whole(round)]),
        ("a circle and its spline", [whole(round), spline(round)]),
        ("a circle and an arc of it", [whole(round), arc]),
        (
            "a line and half of it",
            [across(), line([0.0, 5.0, z], [5.0, 5.0, z])],
        ),
    ];
    for (kind, (body, top)) in ["plane", "spline"].into_iter().zip(blocks([10.0, 10.0, z])) {
        for (name, cuts) in &cases {
            let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = imprint_curves(&body, top, cuts, &mut cx);
            assert!(made.is_err(), "{kind}, {name}: {:?}", made.map(|m| m.edges));
        }
    }
}

/// A plate of 10 by 10 by 1 from `o` with a hole over `[2, 8] x [3, 7]`, and its top, as planes and as a spline copy.
fn holed(o: [f64; 3]) -> [(Brep, FaceId); 2] {
    let doc = Document::default();
    let made = |at: [f64; 3], size: [f64; 3]| {
        let at = [o[0] + at[0], o[1] + at[1], o[2] + at[2]];
        block(&frame(at, 0.0), size.map(Length::from_mm), &doc).unwrap()
    };
    let plate = made([0.0; 3], [10.0, 10.0, 1.0]);
    let tool = made([2.0, 3.0, -1.0], [6.0, 4.0, 3.0]);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&plate.body, &tool.body, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let top = plate.faces.top;
    assert_eq!(body.face(top).unwrap().loops().count(), 2);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    [(body, top), (twin, top)]
}

/// A curve that crosses a hole and ends on its far side cuts that side too, though it keeps no edge there: the vertex
/// names the curve and the side, and every other curve that ends there. Lines, a spline copy and an arc, in both
/// orders of the list, in every proof mode, at the origin and far from it.
#[test]
fn a_curve_that_ends_across_a_hole_names_the_vertex_there() {
    for o in [[0.0; 3], [4000.0, -3000.0, 2000.0]] {
        let at = |x: f64, y: f64| [o[0] + x, o[1] + y, o[2] + 1.0];
        let over = line(at(0.0, 5.0), at(8.0, 5.0));
        let copy = Cut::whole(Curve::Nurbs(Arc::new(
            over.curve().nurbs_over(over.interval().unwrap()).unwrap(),
        )));
        let back = line(at(8.0, 5.0), at(0.0, 5.0));
        let on = line(at(8.0, 5.0), at(10.0, 5.0));
        // from the side x = 0 through (2, 5) to (8, 5), over the hole between the last two
        let r = 45.0_f64.sqrt();
        let arc = Cut::over(
            Curve::Circle(circle(at(5.0, -1.0), r, 0.0)),
            Extent1d::new(fmath::atan2(6.0, 3.0), fmath::atan2(20.0_f64.sqrt(), -5.0)).unwrap(),
        );
        for (kind, (body, top)) in ["plane", "spline"].into_iter().zip(holed(o)) {
            for (name, cuts, want, there) in [
                ("a line", vec![over.clone()], (1, 3), vec![0]),
                ("a line back", vec![back.clone()], (1, 3), vec![0]),
                ("a spline", vec![copy.clone()], (1, 3), vec![0]),
                ("an arc", vec![arc.clone()], (1, 3), vec![0]),
                (
                    "two lines",
                    vec![over.clone(), on.clone()],
                    (2, 4),
                    vec![0, 1],
                ),
                (
                    "two turned",
                    vec![on.clone(), over.clone()],
                    (2, 4),
                    vec![0, 1],
                ),
                (
                    "an arc and a line",
                    vec![arc.clone(), on.clone()],
                    (2, 4),
                    vec![0, 1],
                ),
            ] {
                let mut first = None;
                for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
                    let tag = format!("{kind}, {name}, {proofs:?}, {o:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let r = under(&body, top, &cuts, &settings, &Stop::new())
                        .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                    assert_eq!(hold(&body, top, &cuts, &r), want, "{tag}");
                    let p = at(8.0, 5.0);
                    let p = Point3::new(p[0], p[1], p[2]);
                    let named: Vec<_> = (r.vertices.iter())
                        .filter(|(v, _)| {
                            r.done.body.vertex(**v).unwrap().point().distance(p) <= NEAR
                        })
                        .map(|(_, n)| (n.curves.iter().copied().collect::<Vec<_>>(), n.sides.len()))
                        .collect();
                    assert_eq!(named, [(there.clone(), 1)], "{tag}");
                    let (doc, mut scratch, stop) =
                        (Document::default(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let found =
                        scx_check::check(&r.done.body, &mut cx, scx_check::Scope::Full).unwrap();
                    // one piece from the rim to the hole parts nothing: it is a slit, and the check says so
                    let slits = usize::from(want.0 == 1);
                    assert_eq!(found.list.len(), slits, "{tag}: {:?}", found.list);
                    assert!(
                        found
                            .list
                            .iter()
                            .all(|f| matches!(f, scx_check::Finding::Slit { .. })),
                        "{tag}: {:?}",
                        found.list
                    );
                    assert_eq!(r.regions.len(), 2 - slits, "{tag}");
                    let names = (r.edges, r.vertices);
                    assert_eq!(first.get_or_insert_with(|| names.clone()), &names, "{tag}");
                }
            }
        }
    }
}

/// The names are paid for: the work reported is the least that is enough, one unit less is the spent budget, and a stop
/// is a stop.
#[test]
fn the_names_are_paid_for() {
    let z = 1.0;
    let cuts: Vec<Cut> = (1..40)
        .map(|i| f64::from(i) * 0.25)
        .map(|x| line([x, 0.0, z], [x, 10.0, z]))
        .collect();
    for (body, top) in blocks([10.0, 10.0, z]) {
        let whole = run(&body, top, &cuts);
        assert_eq!((whole.edges.len(), whole.vertices.len()), (39, 78));
        let work = whole.done.report.work;
        let with = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            under(&body, top, &cuts, &settings, &Stop::new())
        };
        let same = with(work).unwrap();
        assert_eq!((same.edges, same.vertices), (whole.edges, whole.vertices));
        // the last of them are the names' own
        for less in 1..=50 {
            let got = with(work - less).map(|m| m.edges);
            assert!(
                matches!(got, Err(BooleanError::Exhausted { .. })),
                "{less} short: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = under(&body, top, &cuts, &Settings::new(), &stop).map(|m| m.edges);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    }
}
