// Written for solidcorex. Apache-2.0.
//! PF5098: two edges of one wall that leave a vertex within reach of each other, one lying on
//! the other operand's face all along and one leaving it a little way on. The short run is the
//! long one's there and goes; it stays where anything else is at its inner end, and where the
//! other run is no surer than it.
//!
//! `a` is a wedge 10 long that rises 1 in 100 from its tip, standing on `b`'s flat top: in its
//! front wall the bottom edge lies on the top and the rising edge leaves it.

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span as Heights, extrude};

use super::{cuboid, pt};
use crate::BooleanError;
use crate::contact::{Contact, Found, Member, On, Scanned, Span, drop_runs, runs_beside_an_edge};
use crate::geom::{Operands, Side};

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
            off_end: None,
            placed_by: None,
            closing: false,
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
