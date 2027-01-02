// Written for solidcorex. Apache-2.0.
//! PF5098: two edges of one wall that leave a vertex within reach of each other, one lying on
//! the other operand's face all along and one leaving it a little way on. The short run is the
//! long one's there and goes; it stays where anything else is at its inner end, and where the
//! other run is no surer than it.
//!
//! `a` is a wedge 10 long that rises 1 in 100 from its tip, standing on `b`'s flat top: in its
//! front wall the bottom edge lies on the top and the rising edge leaves it.

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Span as Heights, extrude};

use super::{cuboid, pt};
use crate::BooleanError;
use crate::contact::{
    Contact, Found, Member, On, Scanned, Span, Touched, drop_runs, runs_beside_an_edge,
    runs_grazing_from_a_vertex, within_gap,
};
use crate::geom::{Operands, Side};
use crate::points::touch_from_end;
use crate::round_start::{
    Strip, leaves_with_its_faces, level_within, off_past_an_eighth, starts_off_level, stays_beside,
};

const RISE: f64 = 0.01;

struct Bodies {
    a: Brep,
    b: Brep,
    /// The bottom edge of `a`'s front wall, along x from the tip.
    flat: EdgeId,
    /// The rising edge of that wall.
    rising: EdgeId,
    /// The edge of `a` at the far end of that wall.
    far: EdgeId,
    /// `b`'s top.
    top: FaceId,
    reach: f64,
}

fn edge_between(body: &Brep, p: Point3, q: Point3) -> EdgeId {
    let near = |s: Point3, p: Point3| s.distance(p) <= 1e-9;
    body.edges()
        .find(|e| {
            let [s, t] = e.ends().map(|v| body.vertex(v).unwrap().point());
            (near(s, p) && near(t, q)) || (near(s, q) && near(t, p))
        })
        .unwrap()
        .id()
}

fn bodies() -> Bodies {
    let doc = Document::default();
    let p = Point2::new;
    let wall = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0 * RISE)];
    let sides = (0..3)
        .map(|i| Segment::line(wall[i], wall[(i + 1) % 3]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = Heights::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let a = extrude(&region, &frame, span, &doc).unwrap().body;
    let b = cuboid([-5.0, -5.0, -1.0], [15.0, 5.0, 0.0], doc);
    let [tip, end, up] = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 0.0, 10.0 * RISE]].map(pt);
    let top = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = u.edge();
                e.start().point().z == 0.0 && e.end().point().z == 0.0
            })
        })
        .unwrap()
        .id();
    Bodies {
        flat: edge_between(&a, tip, end),
        rising: edge_between(&a, tip, up),
        far: edge_between(&a, end, up),
        reach: doc.resolution().zone().mm(),
        a,
        b,
        top,
    }
}

impl Bodies {
    const fn ops(&self) -> Operands<'_> {
        Operands {
            a: &self.a,
            b: &self.b,
        }
    }

    /// The parameter and point `x` along the wall on `edge`.
    fn at(&self, edge: EdgeId, x: f64) -> (f64, Point3) {
        let EdgeShape::Curve { curve, .. } = self.a.edge(edge).unwrap().shape() else {
            panic!("a wedge's edge has a curve");
        };
        let z = if edge == self.rising { RISE * x } else { 0.0 };
        let t = curve.invert(pt([x, 0.0, z]), None).unwrap().foot().at;
        (t, curve.point(t))
    }

    /// `edge` on the top from the tip to `x` along.
    fn span(&self, edge: EdgeId, x: f64) -> Span {
        Span {
            side: Side::A,
            edge,
            face: self.top,
            t: Extent1d::spanning(self.at(edge, 0.0).0, self.at(edge, x).0).unwrap(),
            ranged: false,
            read: self.reach,
            stub: self.reach,
            bridged: None,
        }
    }

    /// `edge` meeting the top `x` along.
    fn hit(&self, edge: EdgeId, x: f64, tangent: bool) -> Contact {
        let (t, point) = self.at(edge, x);
        let foot = pt([point.x, point.y, 0.0]);
        Contact {
            members: [
                Member {
                    on: On::Edge { edge, t },
                    point,
                },
                Member {
                    on: On::Face {
                        face: self.top,
                        // not read by the rule
                        uv: Point2::new(point.x, point.y),
                    },
                    point: foot,
                },
            ],
            reach: self.reach,
            tangent,
            sampled: [None, None],
            banded: false,
            off_end: [false; 2],
            placed_by: None,
            closing: false,
            by_section: false,
        }
    }

    /// How far along the rising edge is nine tenths of the reach above the top.
    fn inner(&self) -> f64 {
        0.9 * self.reach / RISE
    }

    /// The edges whose spans go, the spans of `found` taken in its order and in reverse.
    fn gone(&self, spans: &[Span], contacts: &[Contact]) -> Vec<EdgeId> {
        let ask = |spans: Vec<Span>, contacts: Vec<Contact>| {
            let found = Found {
                contacts,
                spans,
                ..Found::default()
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            runs_beside_an_edge(self.ops(), &found, &mut budget, &stop)
                .unwrap()
                .into_iter()
                .map(|k| found.spans[k].edge)
                .collect::<Vec<_>>()
        };
        let out = ask(spans.to_vec(), contacts.to_vec());
        let back = |n: usize| (0..n).rev();
        let turned = ask(
            back(spans.len()).map(|i| spans[i]).collect(),
            back(contacts.len()).map(|i| contacts[i]).collect(),
        );
        assert_eq!(out, turned, "the order of the spans decides");
        out
    }
}

/// The rising edge's short run beside the bottom edge's whole one goes.
#[test]
fn a_short_run_beside_a_whole_edge_goes() {
    let w = bodies();
    let x = w.inner();
    let spans = [w.span(w.flat, 10.0), w.span(w.rising, x)];
    assert_eq!(w.gone(&spans, &[w.hit(w.rising, x, false)]), [w.rising]);
    // and beside a run that ends well past it
    let spans = [w.span(w.flat, 5.0), w.span(w.rising, x)];
    let hits = [w.hit(w.flat, 5.0, false), w.hit(w.rising, x, false)];
    assert_eq!(w.gone(&spans, &hits), [w.rising]);
}

/// Entries are charged one unit per 64 of their total, past 2^32 as below it: 32,768 contacts
/// and as many spans read twice a span get there.
#[test]
fn entries_past_a_32_bit_count_are_charged_as_the_first_are() {
    let (mut budget, mut scanned) = (Budget::unlimited(), Scanned::default());
    let entries = 0x1_0001_usize;
    let passes = 0x1_0000_u64;
    for k in 1..=passes {
        scanned.pass(entries, &mut budget).unwrap();
        assert_eq!(budget.used(), k * entries as u64 / 64, "pass {k}");
    }
    assert!(passes * entries as u64 > 1 << 32);
}

/// The runs that go are taken out with the contact each made and nothing else is; a stop leaves
/// everything in.
#[test]
fn dropped_runs_take_their_own_contacts_and_a_stop_drops_none() {
    let w = bodies();
    let x = w.inner();
    let spans = vec![
        w.span(w.rising, x),
        w.span(w.flat, 10.0),
        w.span(w.rising, x),
        w.span(w.flat, 5.0),
    ];
    let contacts = vec![w.hit(w.flat, 5.0, false), w.hit(w.rising, x, false)];
    let mut found = Found {
        contacts: contacts.clone(),
        spans: spans.clone(),
        ..Found::default()
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stop.set();
    let halted = drop_runs(w.ops(), &mut found, &[0, 2], &mut budget, &stop);
    assert!(matches!(halted, Err(BooleanError::Cancelled)), "{halted:?}");
    assert_eq!((&found.contacts, &found.spans), (&contacts, &spans));
    drop_runs(w.ops(), &mut found, &[0, 2], &mut budget, &Stop::new()).unwrap();
    assert_eq!(found.contacts, contacts[..1]);
    assert_eq!(found.spans, [spans[1], spans[3]]);
}

/// Something else at the run's inner end makes that end a place of its own: a hit of the run's
/// edge, a touch put on the neighbour there, another edge's hit within the reach, or another
/// span's end. The same things farther off do not.
#[test]
fn a_run_whose_inner_end_something_else_hits_stays() {
    let w = bodies();
    let (x, r) = (w.inner(), w.reach);
    let spans = [w.span(w.flat, 10.0), w.span(w.rising, x)];
    let own = w.hit(w.rising, x, false);
    for other in [
        w.hit(w.rising, x, true),
        w.hit(w.rising, x + 0.5 * r, false),
        w.hit(w.flat, x, true),
    ] {
        assert!(w.gone(&spans, &[own, other]).is_empty(), "{other:?}");
    }
    let mut met = w.hit(w.flat, x, false);
    met.members[0].on = On::Edge {
        edge: w.far,
        t: 0.0,
    };
    assert!(w.gone(&spans, &[own, met]).is_empty());
    let (from, to) = (w.at(w.flat, x + 0.2 * r).0, w.at(w.flat, 10.0).0);
    let mut beyond = w.span(w.flat, 10.0);
    beyond.t = Extent1d::spanning(from, to).unwrap();
    assert!(w.gone(&[spans[0], spans[1], beyond], &[own]).is_empty());

    let clear = w.hit(w.flat, x + 5.0 * r, true);
    assert_eq!(w.gone(&spans, &[own, clear]), [w.rising]);
}

/// A crossing stage 3 would join to the run's end by the two midpoints, though both its members
/// stand off the edge there, keeps the run: with the reach 1, the edge's point at the origin
/// and its foot on the face at (0, 0, 1), another crossing with both members at (0.8, 0, 1) is
/// 1.28 from the edge's point and `sqrt(0.89)` between midpoints. At 1.2 it is clear.
#[test]
fn a_run_whose_end_stage_3_would_join_to_another_crossing_stays() {
    let w = bodies();
    let (x, r) = (w.inner(), w.reach);
    let spans = [w.span(w.flat, 10.0), w.span(w.rising, x)];
    let mut own = w.hit(w.rising, x, false);
    let at = own.members[0].point;
    own.members[1].point = at + Vec3::Z * r;
    let crossing = |along: f64| {
        let mut c = w.hit(w.flat, x, false);
        c.members[0].on = On::Edge {
            edge: w.far,
            t: 0.0,
        };
        for m in &mut c.members {
            m.point = at + Vec3::X * (along * r) + Vec3::Z * r;
        }
        c
    };
    let near = crossing(0.8);
    assert!(near.members.iter().all(|m| m.point.distance(at) > r));
    assert!(near.mid().distance(own.mid()) < r);
    assert!(w.gone(&spans, &[own, near]).is_empty());
    assert!(w.gone(&spans, &[near, own]).is_empty());
    assert_eq!(w.gone(&spans, &[own, crossing(1.2)]), [w.rising]);

    // the larger of the two reaches decides, whichever contact has it
    let mut wide = crossing(1.2);
    wide.reach = 1.31 * r;
    assert!(
        wide.members
            .iter()
            .all(|m| m.point.distance(at) > wide.reach)
    );
    assert!(w.gone(&spans, &[own, wide]).is_empty());
}

/// The rule's passes are charged to the budget, and it stops when asked.
#[test]
fn the_passes_over_contacts_and_spans_are_charged_and_stop() {
    let w = bodies();
    let x = w.inner();
    let found = Found {
        contacts: vec![w.hit(w.rising, x, false)],
        spans: vec![w.span(w.flat, 10.0), w.span(w.rising, x)],
        ..Found::default()
    };
    let ask = |budget: &mut Budget, stop: &Stop| runs_beside_an_edge(w.ops(), &found, budget, stop);
    assert!(ask(&mut Budget::new(0), &Stop::new()).is_err());
    // with no other span nothing is asked of the curves: the passes alone are charged
    let alone = |more: usize, mut budget: Budget| {
        let far = w.hit(w.flat, x + 5.0 * w.reach, true);
        let mut contacts = vec![w.hit(w.rising, x, false)];
        contacts.extend(vec![far; more]);
        let found = Found {
            contacts,
            spans: vec![w.span(w.rising, x)],
            ..Found::default()
        };
        let gone = runs_beside_an_edge(w.ops(), &found, &mut budget, &Stop::new());
        gone.map(|gone| (gone.len(), budget.used()))
    };
    // 641 contacts, then those again and twice the one span: 1284 entries
    assert_eq!(alone(640, Budget::unlimited()).unwrap(), (0, 20));
    assert!(alone(640, Budget::new(19)).is_err());
    assert_eq!(alone(0, Budget::unlimited()).unwrap(), (0, 0));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        ask(&mut Budget::unlimited(), &stop),
        Err(BooleanError::Cancelled)
    ));
}

/// A run whose end made no contact ends on the face's boundary, a place of its own.
#[test]
fn a_run_that_ends_on_the_faces_boundary_stays() {
    let w = bodies();
    let spans = [w.span(w.flat, 10.0), w.span(w.rising, w.inner())];
    assert!(w.gone(&spans, &[]).is_empty());
}

/// Two short runs from the tip, each within the reach of the other over its whole length:
/// neither is dropped for the other, whichever is a hair longer.
#[test]
fn two_short_runs_that_cover_each_other_both_stay() {
    let w = bodies();
    let x = w.inner();
    for by in [-0.3 * w.reach, 0.0, 0.3 * w.reach] {
        let spans = [w.span(w.flat, x + by), w.span(w.rising, x)];
        let hits = [w.hit(w.flat, x + by, false), w.hit(w.rising, x, false)];
        assert!(w.gone(&spans, &hits).is_empty(), "{by}");
    }
}

/// A neighbour's run that ends short of the split covers only a part of the run.
#[test]
fn a_run_longer_than_its_neighbours_stays() {
    let w = bodies();
    let x = w.inner();
    let spans = [w.span(w.flat, 0.5 * x), w.span(w.rising, x)];
    let hits = [w.hit(w.flat, 0.5 * x, false), w.hit(w.rising, x, false)];
    assert_eq!(w.gone(&spans, &hits), [w.flat]);
}

/// The rising edge leaves the top from the tip as slowly as an edge between two rounds may (issue
/// 3647), but the wall beside it stands square to the top and crosses it: the run is no mere touch
/// and stays, with a contact of the tip itself on the top or without.
#[test]
fn a_run_of_an_edge_whose_face_crosses_the_other_stays() {
    let w = bodies();
    let x = w.inner();
    let mut tip = w.hit(w.rising, 0.0, false);
    let rising = w.a.edge(w.rising).unwrap();
    let on_tip = |v: &scx_brep::Vertex<'_>| v.point().distance(tip.members[0].point) < 1e-9;
    let v = [rising.start(), rising.end()]
        .into_iter()
        .find(on_tip)
        .unwrap();
    tip.members[0].on = On::Vertex(v.id());
    for contacts in [
        vec![w.hit(w.rising, x, false)],
        vec![w.hit(w.rising, x, false), tip],
    ] {
        let found = Found {
            contacts,
            spans: vec![w.span(w.rising, x)],
            ..Found::default()
        };
        let mut budget = Budget::unlimited();
        let gone = runs_grazing_from_a_vertex(w.ops(), &found, &mut budget, &Stop::new());
        assert!(gone.unwrap().is_empty());
    }
}

/// Whether `c`'s run between two parameters, read within 5e-6 of `plane`, leaves it at its start with no
/// level stretch: the edge's own part of the rule, on the edge's own curve.
fn leaves(c: &Curve, plane: &Plane, [from, to]: [f64; 2]) -> bool {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let off = 5e-6 / 16_777_216.0;
    let Some(start) = off_past_an_eighth(c, [from, to], plane, off, &mut budget, &stop).unwrap()
    else {
        return false;
    };
    let run = [from, start.near, to];
    let up = plane.frame().z();
    starts_off_level(c, run, up, start.above, &mut budget, &stop).unwrap()
}

fn spline(knots: Vec<f64>, degree: usize, poles: Vec<[f64; 3]>) -> Curve {
    let knots = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

/// An edge that bends off the plane from its first point leaves it at once, whether by the second power
/// of the way, the third, the fifth or the sixth, and from either end. One that lies in the plane for
/// half its length and bends off then does not, nor an arc in the plane, whichever way that stands, nor
/// one that dips through the plane.
#[test]
fn an_edge_leaves_a_plane_at_once_or_lies_in_it_first() {
    let up = Vec3::new(0.3, -0.2, 0.9).normalized().unwrap().as_vec();
    let along = up.cross(Vec3::Y).normalized().unwrap().as_vec();
    let side = up.cross(along);
    let o = Point3::new(40.0, -7.0, 3.0);
    let plane = Plane::new(Frame::new(o, up, along).unwrap());
    // a spline whose poles stand evenly along, with the heights given and bent to the side
    let both = |inner: &[f64], heights: &[f64]| {
        let degree = heights.len() - inner.len() - 1;
        let poles = heights.iter().zip(0_u8..);
        let points = poles
            .map(|(&h, i)| {
                let i = f64::from(i);
                (o + along * i + side * (0.1 * i * i) + up * h).to_array()
            })
            .collect();
        let knots = [&vec![0.0; degree + 1], inner, &vec![1.0; degree + 1]].concat();
        let c = spline(knots, degree, points);
        [[0.0, 1.0], [1.0, 0.0]].map(|over| leaves(&c, &plane, over))
    };
    assert_eq!(both(&[], &[0.0, 0.0, 5e-6]), [true, false]);
    assert_eq!(both(&[], &[0.0, 0.0, 0.0, 5e-6]), [true, false]);
    assert_eq!(both(&[], &[-5e-6, 0.0, 0.0, 0.0]), [false, true]);
    let six = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5e-6];
    assert_eq!(both(&[], &six[1..]), [true, false]);
    assert_eq!(both(&[], &six), [true, false]);
    assert_eq!(both(&[0.5], &[0.0, 0.0, 0.0, 0.0, 5e-6]), [false; 2]);
    assert_eq!(both(&[], &[0.0; 4]), [false; 2]);
    assert_eq!(both(&[], &[0.0, 0.0, -5e-6, 5e-6]), [false; 2]);
}

/// A cubic of two pieces, level for exactly 0.09 mm and leaving the plane from there: a real line in the
/// plane, wherever the knot between them stands in the parameter, on either side of the plane and from
/// either end. The last tenth of the run is off the plane by 4e-6.
#[test]
fn a_level_start_is_a_line_in_the_plane_wherever_its_knot_stands() {
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    let third = 0.01 / 3.0;
    let along = [
        0.0,
        0.03,
        0.06,
        0.09,
        0.09 + third,
        0.09 + 2.0 * third,
        0.1,
        0.11,
        0.12,
        0.13,
    ];
    let heights = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 16.0, 28.0, 40.0];
    for k in [0.9, 0.5, 1.0 / 16.0, 1.0 / 256.0] {
        for sign in [1.0, -1.0] {
            let mut poles: Vec<_> = (along.iter().zip(heights))
                .map(|(&x, z)| [x, 0.0, sign * 1e-6 * z])
                .collect();
            let knots = [vec![0.0; 4], vec![k; 3], vec![1.0; 3], vec![2.0; 4]].concat();
            let ahead = spline(knots.clone(), 3, poles.clone());
            assert!(!leaves(&ahead, &plane, [0.0, 1.0]), "{k}, {sign}");
            poles.reverse();
            let back = knots.iter().rev().map(|t| 1.0 - t).collect();
            let back = spline(back, 3, poles);
            assert!(!leaves(&back, &plane, [1.0, 0.0]), "{k}, {sign}, back");
        }
    }
}

/// The graph `z = 5e-6 (x / 0.1)^3 + bend y^2` over the xy plane touches it at the origin alone where it
/// bends up beside the edge over the x axis, and crosses it along two branches from the origin where it
/// bends down: the edge and both its normals at the origin are the same. Level across, it stays with
/// the edge.
#[test]
fn a_face_that_crosses_the_plane_beside_its_edge_does_not_stay_with_it() {
    let [knots_u, knots_v] =
        [3, 2].map(|d| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap());
    // y = v / 2, z = bend y^2: control heights 0, 0, bend / 4
    let graph = |bend: f64| {
        let rows = [0.0, 0.0, 0.0, 5e-6]
            .iter()
            .zip([0.0, 0.1 / 3.0, 0.2 / 3.0, 0.1]);
        let poles = rows
            .flat_map(|(z, x)| [[x, 0.0, *z], [x, 0.25, *z], [x, 0.5, z + 0.25 * bend]])
            .collect();
        let net = Net::new(4, 3, poles).unwrap();
        let s = NurbsSurface::new(knots_u.clone(), knots_v.clone(), net, None).unwrap();
        Surface::Nurbs(Arc::new(s))
    };
    let edge = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let stays = |bend: f64, side: f64| {
        let strip = Strip {
            run: [0.0, 1.0],
            width: 0.1,
            up: Vec3::Z * side,
            most: 5e-6 / 16_777_216.0,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stays_beside(&graph(bend), &edge, &strip, &mut budget, &stop).unwrap()
    };
    assert!(stays(1.0, 1.0));
    assert!(stays(0.0, 1.0));
    assert!(!stays(-1.0, 1.0));
    assert!(!stays(-1e-3, 1.0));
    assert!(stays(-1.0, -1.0));
}

/// A face that slows down past its edge: `x = u / 10`, and across, over the knot `k`, the controls
/// `(y, d)` of [`slowing`] with `z = 4e-5 x + d`. It dives through the plane 0.07 out, past the bend, where by the
/// speed at the edge a strip 0.1 wide would end short of the bend.
#[test]
fn a_strip_beside_an_edge_reaches_as_far_out_as_asked_where_the_face_slows_down() {
    let stays = |k: f64, first: [f64; 3], fall: f64| {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, k, k, 1.0, 1.0, 1.0]).unwrap();
        let [a, b, c] = first;
        let across = [
            (a, 0.0),
            (b, 0.0),
            (c, 0.0),
            (0.08, -fall),
            (0.09, -2.0 * fall),
        ];
        let row = |x: f64| across.map(|(y, d)| [x, y, 4e-5 * x + d]);
        let net = Net::new(2, 5, [row(0.0), row(0.1)].concat()).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let edge = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let strip = Strip {
            run: [0.0, 1.0],
            width: 0.1,
            up: Vec3::Z,
            most: 5e-6 / 16_777_216.0,
        };
        stays_beside(&s, &edge, &strip, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert!(!stays(0.12, [0.0, 0.06, 0.07], 0.01));
    assert!(!stays(0.08, [0.0, 0.04, 0.06], 0.01));
}

/// The sheet of two faces over uv from 0 to 1 that meet along `edge`: the first's side `v = 0`, the
/// second's `v = 1`. Each comes with the curve of its other side along `u`.
fn two_faces(edge: Curve, sides: [(Surface, Curve); 2]) -> (Brep, EdgeId) {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let add = |d: &mut Draft, curve: Curve, ends: [VertexId; 2]| {
        let shape = EdgeShape::Curve {
            curve,
            interval: unit,
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let vertices = |d: &mut Draft, c: &Curve| {
        [0.0, 1.0].map(|t| d.add_vertex(VertexRecord::new(c.point(t))).unwrap())
    };
    let at = vertices(&mut d, &edge);
    let shared = add(&mut d, edge, at);
    for ((surface, rim), first) in sides.into_iter().zip([true, false]) {
        let far = vertices(&mut d, &rim);
        let rim = add(&mut d, rim, far);
        // the sides v = 0 and v = 1, and the two across them, from v = 0
        let (low, high) = if first { (at, far) } else { (far, at) };
        let (e_low, e_high) = if first { (shared, rim) } else { (rim, shared) };
        let across = [0, 1].map(|i| {
            let [p, q] = [low[i], high[i]].map(|v| d.vertex(v).unwrap().point());
            add(
                &mut d,
                Curve::Line(Line::new(p, q - p).unwrap()),
                [low[i], high[i]],
            )
        });
        let side = |e, sense, o: [f64; 2], way: [f64; 2]| {
            let line = Line2::new(Point2::new(o[0], o[1]), Vec2::new(way[0], way[1]));
            let curve = Curve2::Line(line.unwrap());
            EdgeUse::new(
                e,
                sense,
                UseGeom::Pcurve {
                    curve,
                    interval: unit,
                },
            )
        };
        let uses = vec![
            side(e_low, Sense::Forward, [0.0, 0.0], [1.0, 0.0]),
            side(across[1], Sense::Forward, [1.0, 0.0], [0.0, 1.0]),
            side(e_high, Sense::Reversed, [0.0, 1.0], [1.0, 0.0]),
            side(across[0], Sense::Reversed, [0.0, 0.0], [0.0, 1.0]),
        ];
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(surface, [outside; 2], loops))
            .unwrap();
    }
    (d.finish(&Document::default()).unwrap().0, shared)
}

/// Two faces extruded across `y` on either side of an edge at `y = 0` that rises by `f(k)`: level for
/// `0.2 k` mm, then up by the second power. The edge's own start decides: level, its stretch is a line in
/// the plane whatever its faces' lines do, for they are within any distance of it and may still leave at once.
#[test]
fn an_edge_level_first_stays_a_line_though_its_faces_leave_at_once() {
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    // x = 0.2 u; level to k, 4e-6 ((u - k) / (0.5 - k))^2 to 0.5, straight to 20e-6 at 1
    let line = |k: f64, y: f64| {
        let mut knots = vec![0.0; 3];
        let (mut us, mut hs) = (vec![], vec![]);
        if k > 0.0 {
            knots.extend([k; 2]);
            us.extend([0.0, 0.5 * k]);
            hs.extend([0.0; 2]);
        }
        us.extend([k, 0.5 * (k + 0.5), 0.5, 0.75, 1.0]);
        hs.extend([0.0, 0.0, 4e-6, 12e-6, 20e-6]);
        knots.extend([0.5, 0.5, 1.0, 1.0, 1.0]);
        let poles: Vec<_> = us.iter().zip(hs).map(|(u, h)| [0.2 * u, y, h]).collect();
        (knots, poles)
    };
    let body = |edge: f64, faces: [f64; 2], back: bool| {
        let turned = |knots: Vec<f64>| -> Vec<f64> {
            if back {
                knots.iter().rev().map(|t| 1.0 - t).collect()
            } else {
                knots
            }
        };
        let laid = |mut poles: Vec<[f64; 3]>| {
            if back {
                poles.reverse();
            }
            poles
        };
        let (knots, poles) = line(edge, 0.0);
        let curve = spline(turned(knots), 2, laid(poles));
        // each face over y from `lo` to `lo + 1`, with its rim on the other side of the edge
        let sides = [(faces[0], 0.0), (faces[1], -1.0)].map(|(k, lo)| {
            let [(knots, near), (_, far)] = [lo, lo + 1.0].map(|y| line(k, y));
            let (knots, near, far) = (turned(knots), laid(near), laid(far));
            let rim = spline(
                knots.clone(),
                2,
                if lo < 0.0 { near.clone() } else { far.clone() },
            );
            let n = near.len();
            let poles = near
                .into_iter()
                .zip(far)
                .flat_map(|(p, q)| [p, q])
                .collect();
            let u = KnotVector::new(2, knots).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(n, 2, poles).unwrap();
            let s = NurbsSurface::new(u, v, net, None).unwrap();
            (Surface::Nurbs(Arc::new(s)), rim)
        });
        two_faces(curve, sides)
    };
    for back in [false, true] {
        let run = if back { [1.0, 0.5] } else { [0.0, 0.5] };
        let asked = |edge: f64, faces: [f64; 2]| {
            let (sheet, id) = body(edge, faces, back);
            let ed = sheet.edge(id).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            leaves_with_its_faces(ed, run, &plane, 5e-6, &mut budget, &stop).unwrap()
        };
        for k in [0.02, 1e-3, 1e-4] {
            for faces in [[k, k], [k, 0.0], [0.0, k], [0.0, 0.0]] {
                assert!(!asked(k, faces), "{k} {faces:?} {back}");
            }
        }
        assert!(asked(0.0, [0.0, 0.0]), "{back}");
    }
}

/// A comb whose front wall stands on the plane at `teeth` tips, every side of a tooth rising 1 in 1000
/// from its tip: a start within reach of the plane for each. What is asked of one start is charged and
/// doesn't grow with the wall its edge is in, and the budget and the stop end the walk.
#[test]
fn the_work_of_a_grazing_start_does_not_grow_with_its_face() {
    let doc = Document::default();
    let plate = bodies();
    let asked = |teeth: u32, mut budget: Budget, stop: &Stop| {
        let p = |i: u32| {
            let z = if i.is_multiple_of(2) { 0.0 } else { 1e-3 };
            Point2::new(f64::from(i), z)
        };
        let last = 2 * teeth;
        let mut around: Vec<_> = (0..=last).map(p).collect();
        around.push(Point2::new(f64::from(last), 5.0));
        around.push(Point2::new(0.0, 5.0));
        let next = around.iter().cycle().skip(1);
        let sides = (around.iter().zip(next))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let span = Heights::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let comb = extrude(&region, &frame, span, &doc).unwrap().body;
        let spans: Vec<_> = comb
            .edges()
            .filter_map(|e| {
                let ends = [e.start().point(), e.end().point()];
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let rises = ends.iter().all(|q| q.y == 0.0) && ends[0].x != ends[1].x;
                let t = if ends[0].z == 0.0 && ends[1].z == 1e-3 {
                    [
                        interval.min(),
                        0.996 * interval.min() + 0.004 * interval.max(),
                    ]
                } else if ends[1].z == 0.0 && ends[0].z == 1e-3 {
                    [
                        interval.max(),
                        0.996 * interval.max() + 0.004 * interval.min(),
                    ]
                } else {
                    return None;
                };
                assert!((curve.point(t[1]).z - 4e-6).abs() < 1e-9);
                rises.then(|| Span {
                    side: Side::A,
                    edge: e.id(),
                    face: plate.top,
                    t: Extent1d::spanning(t[0], t[1]).unwrap(),
                    ranged: false,
                    read: plate.reach,
                    stub: plate.reach,
                    bridged: None,
                })
            })
            .collect();
        assert_eq!(spans.len(), last as usize);
        let found = Found {
            spans,
            ..Found::default()
        };
        let ops = Operands {
            a: &comb,
            b: &plate.b,
        };
        runs_grazing_from_a_vertex(ops, &found, &mut budget, stop).map(|gone| {
            assert!(gone.is_empty());
            budget.used()
        })
    };
    let go = Stop::new();
    let few = asked(8, Budget::unlimited(), &go).unwrap();
    let many = asked(256, Budget::unlimited(), &go).unwrap();
    // two units a start, for the uses of its edge's two fins
    assert_eq!((few, many), (32, 1024));
    assert!(asked(256, Budget::new(many - 1), &go).is_err());
    let stop = Stop::new();
    stop.set();
    let stopped = asked(8, Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
}

/// A parabola over a line, 10 long and so high at its middle, as far from the line as it is high: no
/// bound off its control points, twice as high, tells it from the reach.
fn bow(high: f64) -> [(Curve, Extent1d); 2] {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let poles = vec![[0.0, 0.0, 0.0], [5.0, 0.0, 2.0 * high], [10.0, 0.0, 0.0]];
    let bow = spline(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, poles);
    let line = Line::new(pt([0.0, 0.0, 0.0]), Vec3::X * 10.0).unwrap();
    [(bow, over), (Curve::Line(line), over)]
}

/// A curve a hundredth under the reach from a line is within it, one a hundredth over is not, nor is one
/// the reach itself away, which the search leaves open. Each says so on the units it takes; on any fewer
/// the budget has run out, and on a set stop the search was stopped: never that the two are apart.
#[test]
fn a_gap_the_budget_or_the_stop_ends_is_not_a_gap_past_the_reach() {
    let reach = 1e-5;
    for (share, within) in [(0.99, true), (1.0, false), (1.01, false)] {
        let [(a, ta), (b, tb)] = bow(share * reach);
        for pair in [[(&a, &ta), (&b, &tb)], [(&b, &tb), (&a, &ta)]] {
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = within_gap(pair[0], pair[1], reach, &mut budget, stop);
                (got, budget.used())
            };
            let (got, took) = ask(u64::MAX, &Stop::new());
            assert_eq!(got.unwrap(), within, "{share}");
            assert!(took > 1, "{share}: {took}");
            assert_eq!(ask(took, &Stop::new()).0.unwrap(), within, "{share}");
            for limit in 0..took {
                let (got, _) = ask(limit, &Stop::new());
                let spent = matches!(got, Err(BooleanError::Exhausted { .. }));
                assert!(spent, "{share}, {limit} of {took}: {got:?}");
            }
            let stop = Stop::new();
            stop.set();
            let (got, _) = ask(u64::MAX, &stop);
            assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        }
    }
}

/// The short run goes while its end stands a hundredth under the reach over the top, and stays from a
/// hundredth over it on; a budget too short to tell is told, whichever search it ends.
#[test]
fn a_run_stays_or_goes_by_the_reach_and_not_by_the_budget() {
    let w = bodies();
    for (share, goes) in [(0.99, true), (1.01, false)] {
        let x = share * w.reach / RISE;
        let spans = [w.span(w.flat, 10.0), w.span(w.rising, x)];
        let hits = [w.hit(w.rising, x, false)];
        let want = if goes { vec![w.rising] } else { vec![] };
        assert_eq!(w.gone(&spans, &hits), want, "{share}");
        let found = Found {
            contacts: hits.to_vec(),
            spans: spans.to_vec(),
            ..Found::default()
        };
        let ask = |limit: u64| {
            let mut budget = Budget::new(limit);
            let gone = runs_beside_an_edge(w.ops(), &found, &mut budget, &Stop::new());
            (gone, budget.used())
        };
        let (_, took) = ask(u64::MAX);
        assert!(took > 0, "{share}");
        for limit in 0..took {
            let (gone, _) = ask(limit);
            let spent = matches!(gone, Err(BooleanError::Exhausted { .. }));
            assert!(spent, "{share}, {limit} of {took}: {gone:?}");
        }
    }
}

/// A touch of an edge with a flat face is the contact of the edge's end vertex where the edge stays within
/// the rounding of the plane from there to it (issue 4648): on the bottom edge it is, however far out; on the
/// edge that rises 1 in 100 it is only as far as the rounding reaches, 1e-10 here but not 1e-4. It takes a
/// contact of the vertex with that face, and neither the order of the contacts nor that of the operands counts.
#[test]
fn a_touch_level_with_its_edges_end_is_that_ends() {
    let w = bodies();
    let swapped = Operands { a: &w.b, b: &w.a };
    let walls: Vec<FaceId> = w.a.faces().map(scx_brep::Face::id).collect();
    let pairs: Vec<_> = walls.iter().map(|&f| (f, w.top)).collect();
    let back: Vec<_> = walls.iter().map(|&f| (w.top, f)).collect();
    let (here, there) = (Touched::of(w.ops(), &pairs), Touched::of(swapped, &back));
    let turned = |c: &Contact| Contact {
        members: [c.members[1], c.members[0]],
        ..*c
    };
    for (edge, x, is_ends) in [
        (w.flat, 1e-4, true),
        (w.flat, 3.0, true),
        (w.rising, 1e-12, true),
        (w.rising, 1e-4, false),
    ] {
        let touch = w.hit(edge, x, true);
        let mut tip = w.hit(edge, 0.0, false);
        let ends = w.a.edge(edge).unwrap();
        let v = [ends.start(), ends.end()]
            .into_iter()
            .find(|v| v.point().distance(tip.members[0].point) < 1e-9)
            .unwrap()
            .id();
        tip.members[0].on = On::Vertex(v);
        // a place within the contact's own reading of the vertex is the vertex's without this rule
        let is_ends = is_ends && x > w.reach;
        for contacts in [vec![touch, tip], vec![tip, touch]] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got =
                touch_from_end(w.ops(), &here, &contacts, &touch, &mut budget, &stop).unwrap();
            assert_eq!(got.as_ref().map(|t| t.vertex), is_ends.then_some(v), "{x}");
            assert!(got.is_none_or(|t| !t.removes && t.side == Side::A));
            let used = budget.used();
            for limit in 0..used {
                let mut short = Budget::new(limit);
                let got = touch_from_end(w.ops(), &here, &contacts, &touch, &mut short, &stop);
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{limit}"
                );
            }
            let other: Vec<_> = contacts.iter().map(turned).collect();
            let touch = turned(&touch);
            let got = touch_from_end(swapped, &there, &other, &touch, &mut budget, &stop).unwrap();
            assert_eq!(
                got.map(|t| (t.side, t.vertex)),
                is_ends.then_some((Side::B, v))
            );
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let alone = touch_from_end(w.ops(), &here, &[touch], &touch, &mut budget, &stop);
        assert_eq!(alone.unwrap(), None, "no contact of the vertex");
        if is_ends {
            stop.set();
            let ended = touch_from_end(w.ops(), &here, &[touch, tip], &touch, &mut budget, &stop);
            assert!(matches!(ended, Err(BooleanError::Cancelled)));
        }
    }
}

/// The face may be a net as well as a plane: a touch on the bottom edge is its end's, one on the rising edge
/// is not. Reading whether the net is flat is paid for by its points.
#[test]
fn a_touch_on_a_flat_net_is_its_edges_ends_as_on_a_plane() {
    let mut w = bodies();
    let face = w.b.face(w.top).unwrap();
    let flat = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let mut took = Vec::new();
    for cuts in [0, 15, 63] {
        let mut net = flat.clone();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (lo, hi) = {
                let d = net.domain();
                let over = match axis {
                    ParamAxis::U => d.x_interval(),
                    ParamAxis::V => d.y_interval(),
                };
                (over.min(), over.max())
            };
            for i in 1..=cuts {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(cuts + 1);
                net = net.insert_knot(axis, t, 1).unwrap();
            }
        }
        let points = net.points().points().len() as u64;
        let mut draft = w.b.clone().into_draft();
        draft.face_mut(w.top).unwrap().surface = Surface::Nurbs(Arc::new(net));
        w.b = draft
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let pairs: Vec<_> = w.a.faces().map(|f| (f.id(), w.top)).collect();
        let touched = Touched::of(w.ops(), &pairs);
        for (edge, is_ends) in [(w.flat, true), (w.rising, false)] {
            let (touch, mut tip) = (w.hit(edge, 1e-4, true), w.hit(edge, 0.0, false));
            let ends = w.a.edge(edge).unwrap();
            let near = |v: &scx_brep::Vertex<'_>| v.point().distance(tip.members[0].point) < 1e-9;
            let v = [ends.start(), ends.end()]
                .into_iter()
                .find(near)
                .unwrap()
                .id();
            tip.members[0].on = On::Vertex(v);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let contacts = [touch, tip];
            let got = touch_from_end(w.ops(), &touched, &contacts, &touch, &mut budget, &stop);
            assert_eq!(
                got.unwrap().map(|t| t.vertex),
                is_ends.then_some(v),
                "{cuts}"
            );
            assert!(budget.used() >= points / 64, "{cuts}");
            took.push(budget.used());
        }
    }
    // 4, 289 and 4225 points: the work past the net's own is the same for each
    assert_eq!(
        [took[2] - took[0], took[4] - took[0]],
        [293 / 64, 4229 / 64]
    );
}

/// A run is level where every point that holds it is within the distance asked, not only its two ends, and
/// whichever way round and whichever way the plane faces it is asked. What is proved is that distance and a
/// rounding.
#[test]
fn a_run_is_level_only_where_all_of_it_is() {
    let bezier = |z: [f64; 5]| {
        let poles = (0..5).map(|i| [0.25 * f64::from(i), 0.0, z[i as usize]]);
        spline([[0.0; 5], [1.0; 5]].concat(), 4, poles.collect())
    };
    // z = h x^4, and a bow that is back in the plane at its end
    let power = |h| bezier([0.0, 0.0, 0.0, 0.0, h]);
    let bow = |h| bezier([0.0, 0.0, h, 0.0, 0.0]);
    let most = 1e-12;
    for (curve, to, level) in [
        (power(1e-3), 1e-3, true),
        (power(1e-3), 1e-2, false),
        (power(0.9e-12), 1.0, true),
        (bow(1e-9), 1.0, false),
        (bow(0.9e-12), 1.0, true),
    ] {
        for up in [Vec3::Z, -Vec3::Z] {
            let plane = Plane::new(Frame::new(pt([3.0, 1.0, 0.0]), up, Vec3::X).unwrap());
            for run in [[0.0, to], [to, 0.0]] {
                let ask = |budget: &mut Budget, stop: &Stop| {
                    level_within(&curve, run, &plane, most, budget, stop)
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let got = ask(&mut budget, &stop).unwrap();
                assert_eq!(got.is_some(), level, "{run:?} {up:?}");
                assert!(
                    got.is_none_or(|d| (most..1.1 * most).contains(&d)),
                    "{got:?}"
                );
                if level {
                    for limit in 0..budget.used() {
                        let short = ask(&mut Budget::new(limit), &stop);
                        assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
                    }
                    stop.set();
                    let ended = ask(&mut budget, &stop);
                    assert!(matches!(ended, Err(BooleanError::Cancelled)));
                }
            }
        }
    }
}
