// Written for solidcorex. Apache-2.0.
//! What puts an edge's touch inside a face at its crossing of the face's rim (PF12252, review 1401U):
//! which crossing, on which wall, by which way, and that no touch of its own is lost; paid, stopped reads.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Line};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::{Region, Segment, Span as Over, extrude};
use scx_testkit::bodies::spline_block;

use super::*;
use crate::contact::{Rests, Span};

/// The coincidence distance.
const T: f64 = 1e-5;

/// How far the edge leans from the rim, radians.
const LEAN: f64 = 0.06;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A prism of `segs` along `along` from `from`, `x` of the profile along `side`, `y` of it up.
fn prism(segs: Vec<Segment>, from: Point3, along: Vec3, long: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let side = Vec3::new(along.y, -along.x, 0.0);
    // the profile's axes are `side` and up, so its normal is against `along`
    let f = Frame::new(from + along * long, -along, side).unwrap();
    extrude(&region, &f, Over::new(mm(0.0), mm(long)), &doc)
        .unwrap()
        .body
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |k: usize| Point2::new(p[k % p.len()][0], p[k % p.len()][1]);
    (0..p.len())
        .map(|k| Segment::line(at(k), at(k + 1)))
        .collect()
}

/// A block under `z = 0`, an edge of its top through the origin, `LEAN` from the y axis.
fn leaning() -> Brep {
    let along = Vec3::new(fmath::sin(LEAN), fmath::cos(LEAN), 0.0);
    let square = polygon(&[[0.0, 0.0], [0.0, -1.0], [1.0, -1.0], [1.0, 0.0]]);
    prism(square, Point3::ORIGIN - along, along, 2.0)
}

/// A wedge on `z = 0` under a round of radius 1 about `x = off`, over `y` in `[-half, half]`: its rim is
/// `x = 0`, and the round is nearest to `z = 0` along `x = off`.
fn wedge(off: f64, half: f64) -> Brep {
    wedge_along(Vec3::Y, off, half)
}

/// [`wedge`], its rim along `along` and the round to the right of it.
fn wedge_along(along: Vec3, off: f64, half: f64) -> Brep {
    let wall = 0.5;
    let top = |x: f64| 1.0 - (1.0 - (x - off) * (x - off)).sqrt();
    let q = [
        [0.0, top(0.0)],
        [0.0, -0.2],
        [wall, -0.2],
        [wall, top(wall)],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let segs = vec![
        Segment::line(q[0], q[1]),
        Segment::line(q[1], q[2]),
        Segment::line(q[2], q[3]),
        Segment::arc(Point2::new(off, 1.0), q[3], q[0], Sense::Reversed),
    ];
    prism(segs, Point3::ORIGIN - along * half, along, 2.0 * half)
}

fn face(b: &Brep, is: impl Fn(&Surface) -> bool) -> FaceId {
    let mut of = b.faces().filter(|f| is(f.surface())).map(Face::id);
    let one = of.next().unwrap();
    assert_eq!(of.next(), None);
    one
}

/// The edge of `b` through both points.
fn edge(b: &Brep, p: Point3, q: Point3) -> EdgeId {
    let through = |e: Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } => [p, q].iter().all(|x| {
            let l = Curve::Line(*l);
            let (a, b) = (l.point(interval.min()), l.point(interval.max()));
            ((a.distance(*x) + b.distance(*x)) - a.distance(b)).abs() < 1e-9
        }),
        _ => false,
    };
    let mut of = b.edges().filter(|e| through(*e)).map(Edge::id);
    let one = of.next().unwrap();
    assert_eq!(of.next(), None);
    one
}

/// The parameter of the point `p` on the line of the edge `e`.
fn at(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    let e = b.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("no curve")
    };
    let (a, z) = (curve.point(interval.min()), curve.point(interval.max()));
    interval.min() + interval.length() * a.distance(p) / a.distance(z)
}

/// What stage 2 has found, told by hand.
struct Told {
    a: Brep,
    b: Brep,
    contacts: Vec<Contact>,
    spans: Vec<Span>,
}

impl Told {
    /// The touch of `a`'s `edge` at `p` inside `b`'s `face`.
    fn touch(&self, edge: EdgeId, face: FaceId, p: Point3) -> Contact {
        let stop = Stop::new();
        let s = self.b.face(face).unwrap().surface();
        let foot = s.invert(p, None, None, &mut Budget::unlimited(), &stop);
        let uv = foot.unwrap().foot().at;
        let t = at(&self.a, edge, p);
        Contact::of(
            Side::A,
            Member {
                on: On::Edge { edge, t },
                point: p,
            },
            Member {
                on: On::Face { face, uv },
                point: p,
            },
            T,
            true,
        )
    }

    /// The whole of `b`'s `rim`, or the part over `t` of it, on `a`'s `wall`.
    fn lies(&mut self, rim: EdgeId, wall: FaceId, t: Option<[f64; 2]>) {
        let e = self.b.edge(rim).unwrap();
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            panic!("no curve")
        };
        let t = t.map_or(*interval, |[a, b]| Extent1d::new(a, b).unwrap());
        self.spans.push(Span {
            side: Side::B,
            edge: rim,
            face: wall,
            t,
            ranged: false,
            read: T,
            stub: 0.0,
            bridged: None,
        });
    }

    /// What becomes of the first contact, the face's edges read `turned` round or not.
    fn asked(&self, turned: bool, budget: &mut Budget) -> Result<Option<Contact>, BooleanError> {
        self.asked_of(turned, &mut Sampling::new(Proofs::Prove), budget)
    }

    /// [`Told::asked`], what it rests on without a proof told to `sampling`.
    fn asked_of(
        &self,
        turned: bool,
        sampling: &mut Sampling,
        budget: &mut Budget,
    ) -> Result<Option<Contact>, BooleanError> {
        let ops = Operands {
            a: &self.a,
            b: &self.b,
        };
        let touch = Touch::of(&self.contacts[0]).unwrap();
        let On::Face { face, .. } = touch.theirs.on else {
            panic!("no face")
        };
        let mut parts = Parts::of(self.b.face(face).unwrap());
        if turned {
            parts.edges.reverse();
        }
        let (stop, mut scanned) = (Stop::new(), Scanned::default());
        let free = &mut Budget::unlimited();
        let places = Places::of(&self.contacts, &self.spans, &mut scanned, free, &stop)?;
        crossing_of(
            ops,
            &touch,
            &parts,
            (&self.contacts, &places),
            sampling,
            &mut Scanned::default(),
            budget,
            &stop,
        )
    }

    /// [`Told::asked`] in both orders of the face's edges, which say the same.
    fn both(&self) -> Option<Contact> {
        let [x, y] = [false, true].map(|t| self.asked(t, &mut Budget::unlimited()).unwrap());
        assert_eq!(x, y);
        x
    }
}

/// The leaning block and the wedge, the block's edge touching the round `far` along from the crossing of
/// its rim, and the rim on the block's top.
fn rolled(off: f64, half: f64, far: f64) -> (Told, EdgeId, EdgeId) {
    let (a, b) = (leaning(), wedge(off, half));
    let along = Vec3::new(fmath::sin(LEAN), fmath::cos(LEAN), 0.0);
    let e = edge(
        &a,
        Point3::ORIGIN - along * 0.5,
        Point3::ORIGIN + along * 0.5,
    );
    let z = 1.0 - (1.0 - off * off).sqrt();
    let y = 0.5 * half;
    let rim = edge(&b, Point3::new(0.0, -y, z), Point3::new(0.0, y, z));
    let round = face(&b, |s| matches!(s, Surface::Cylinder(_)));
    let top = a.edge(e).unwrap().fins().find(|f| {
        let Surface::Plane(p) = a.face(f.face).unwrap().surface() else {
            return false;
        };
        p.frame().z().z.abs() > 0.5
    });
    let mut told = Told {
        a,
        b,
        contacts: vec![],
        spans: vec![],
    };
    told.lies(rim, top.unwrap().face, None);
    let touch = told.touch(e, round, Point3::ORIGIN + along * far);
    told.contacts.push(touch);
    (told, e, rim)
}

/// The touch, wherever the search put it along the stretch within the reach, is the crossing of the rim.
#[test]
fn a_touch_beside_the_rim_a_round_rolls_on_is_the_edges_crossing_of_it() {
    for far in [4e-4, 7e-3, 3e-2, 6e-2] {
        let (told, e, rim) = rolled(0.0, 1.0, far);
        let to = told.both().unwrap();
        let [On::Edge { edge: x, .. }, On::Edge { edge: y, .. }] = to.members.map(|m| m.on) else {
            panic!("{to:?}")
        };
        assert_eq!((x, y), (e, rim), "{far}");
        assert!(to.mid().distance(Point3::ORIGIN) < 1e-9, "{far}: {to:?}");
        assert!(to.tangent);
    }
}

/// A round that dips on past its rim touches the edge there itself: 2e-6 deeper, a fifth of the reach.
/// Where it dips by the last digits of a fit, 5e-9, it does not.
#[test]
fn a_touch_of_its_own_past_the_rim_stays() {
    assert!(
        rolled(1e-4, 1.0, 1e-4 / fmath::sin(LEAN))
            .0
            .both()
            .is_some()
    );
    for far in [1.0, 0.5, 1.5] {
        let off = 2e-3;
        assert_eq!(
            rolled(off, 1.0, far * off / fmath::sin(LEAN)).0.both(),
            None,
            "{far}"
        );
    }
}

/// The rim is on the wall somewhere, and not where the edge crosses it.
#[test]
fn a_rim_on_the_wall_only_elsewhere_says_nothing() {
    let (mut told, _, rim) = rolled(0.0, 1.0, 7e-3);
    let wall = told.spans[0].face;
    told.spans.clear();
    let [a, b] = [0.2, 0.9].map(|y| at(&told.b, rim, Point3::new(0.0, y, 0.0)));
    told.lies(rim, wall, Some([a.min(b), a.max(b)]));
    assert_eq!(told.both(), None);
    told.spans.clear();
    assert_eq!(told.both(), None);
}

/// The wedge ends 3e-3 past the crossing: another edge of the round comes into the way.
#[test]
fn a_way_past_another_edge_of_the_face_says_nothing() {
    assert_eq!(rolled(0.0, 3e-3, 7e-3).0.both(), None);
    assert!(rolled(0.0, 0.1, 7e-3).0.both().is_some());
}

/// A contact of the edge with a corner or an edge of the face, nearer than the crossing, says itself what is
/// there; one farther off does not.
#[test]
fn a_nearer_place_with_a_name_keeps_the_touch() {
    for (y, stays) in [(5e-3, true), (0.0, true), (0.5, false)] {
        let (mut told, e, rim) = rolled(0.0, 1.0, 7e-3);
        let p = Point3::new(0.0, y, 0.0);
        let ends = told.b.edge(rim).unwrap().ends();
        for on in [
            On::Edge {
                edge: rim,
                t: at(&told.b, rim, p),
            },
            On::Vertex(ends[0]),
        ] {
            let mine = On::Edge {
                edge: e,
                t: at(&told.a, e, p),
            };
            let [m, n] = [mine, on].map(|on| Member { on, point: p });
            told.contacts.truncate(1);
            told.contacts.push(Contact::of(Side::A, m, n, T, false));
            assert_eq!(told.both().is_none(), stays, "{y} {on:?}");
        }
    }
}

/// The review's own bodies: a block's edge over the middle of another's top, a touch told halfway between
/// the two edges it crosses. Neither is nearer, whichever is read first, and with the touch nearer to one the
/// edge still runs along the top all the way.
#[test]
fn two_crossings_as_near_as_each_other_keep_the_touch() {
    let square = |x: [f64; 2], z: [f64; 2]| {
        polygon(&[[x[0], z[1]], [x[0], z[0]], [x[1], z[0]], [x[1], z[1]]])
    };
    for (x, over) in [
        (0.0, Some([0.5, 1.0])),
        (0.0, None),
        (0.3, Some([0.5, 1.0])),
        (0.3, None),
    ] {
        let a = prism(
            square([-2.0, 2.0], [0.0, 1.0]),
            Point3::ORIGIN,
            Vec3::Y,
            2.0,
        );
        let b = prism(
            square([-1.0, 1.0], [-1.0, 0.0]),
            Point3::new(0.0, -1.0, 0.0),
            Vec3::Y,
            2.0,
        );
        let e = edge(&a, Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let level = |z: f64| {
            move |s: &Surface| match s {
                Surface::Plane(p) => {
                    p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9
                }
                _ => false,
            }
        };
        let (floor, top) = (face(&a, level(0.0)), face(&b, level(0.0)));
        let rims =
            [-1.0, 1.0].map(|x| edge(&b, Point3::new(x, -0.5, 0.0), Point3::new(x, 0.5, 0.0)));
        let mut told = Told {
            a,
            b,
            contacts: vec![],
            spans: vec![],
        };
        for rim in rims {
            let t = over.map(|ys: [f64; 2]| {
                let [p, q] = ys.map(|y| at(&told.b, rim, Point3::new(0.0, y, 0.0)));
                [p.min(q), p.max(q)]
            });
            told.lies(rim, floor, t);
        }
        let touch = told.touch(e, top, Point3::new(x, 0.0, 0.0));
        told.contacts.push(touch);
        assert_eq!(told.both(), None, "{x} {over:?}");
    }
}

/// Two touches that would name one crossing both stay, in either order; one of another place does not mind.
#[test]
fn two_touches_do_not_take_one_crossing() {
    let (told, ..) = rolled(0.0, 1.0, 7e-3);
    let to = told.both().unwrap();
    let mut off = to;
    for m in &mut off.members {
        m.point += Vec3::Y * 0.1;
    }
    let left = |moved: Vec<(usize, Contact)>| {
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let kept = apart_only(moved, &mut Scanned::default(), budget, &stop).unwrap();
        kept.into_iter().map(|x| x.0).collect::<Vec<_>>()
    };
    assert_eq!(left(vec![(3, to)]), [3]);
    assert_eq!(left(vec![(3, to), (5, off), (8, to)]), [5]);
    assert_eq!(left(vec![(3, off), (5, to), (8, to)]), [3]);
}

/// The feet the touch rested on are kept beside the crossing's own.
#[test]
fn a_foot_the_touch_owed_stays_owed() {
    let (mut told, e, rim) = rolled(0.0, 1.0, 7e-3);
    told.contacts[0].sampled = [Some(e), Some(rim)];
    assert_eq!(told.both().unwrap().sampled, [Some(e), Some(rim)]);
}

/// A sampled search owes its proof where a crossing it found moves the touch, or a nearer place keeps the
/// touch from it. One that found none decides nothing, and owes nothing.
#[test]
fn a_sampled_search_owes_only_for_what_it_found() {
    // the edge crosses the rim; it does, and a corner is told nearer; it passes the rim's end
    for (x, half, named, moves, owes) in [
        (0.0, 1.0, false, true, true),
        (0.0, 1.0, true, false, true),
        (0.15, 0.1, false, false, false),
    ] {
        // the edge is a cubic through `x` on the x axis, the rim lies on that axis
        let net = [
            [-1.0, -0.06],
            [-1.0 / 3.0, -0.01],
            [1.0 / 3.0, 0.01],
            [1.0, 0.06],
        ];
        let net = net.map(|[u, v]| [u + x, v]);
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let doc = Document::default();
        let made = spline_block((3, &knots), &net, 1.0, [-1.0, 0.0], &doc).unwrap();
        let (a, b) = (
            made.draft.finish(&doc).unwrap().0,
            wedge_along(Vec3::X, 0.0, half),
        );
        let top = face(&a, |s| {
            matches!(s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5
                && p.frame().origin().z.abs() < 1e-9)
        });
        let e = a.edges().find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            ) && e.fins().any(|f| f.face == top)
        });
        let e = e.unwrap().id();
        let round = face(&b, |s| matches!(s, Surface::Cylinder(_)));
        let y = 0.5 * half;
        let rim = edge(&b, Point3::new(-y, 0.0, 0.0), Point3::new(y, 0.0, 0.0));
        let mut told = Told {
            a,
            b,
            contacts: vec![],
            spans: vec![],
        };
        told.lies(rim, top, None);
        // a little before the middle, over the round
        let (t, p) = {
            let EdgeShape::Curve { curve, .. } = told.a.edge(e).unwrap().shape() else {
                panic!("no curve")
            };
            (0.49, curve.point(0.49))
        };
        let mut touch = told.touch(e, round, p);
        touch.members[0].on = On::Edge { edge: e, t };
        told.contacts.push(touch);
        if named {
            let corner = On::Vertex(told.b.edge(rim).unwrap().ends()[0]);
            let [m, n] = [touch.members[0].on, corner].map(|on| Member { on, point: p });
            told.contacts.push(Contact::of(Side::A, m, n, T, false));
        }
        let mut sampling = Sampling::new(Proofs::Sample);
        let to = told.asked_of(false, &mut sampling, &mut Budget::unlimited());
        assert_eq!(to.unwrap().is_some(), moves, "{x} {named}");
        let rests: Vec<_> = sampling.take().into_iter().map(|t| t.what).collect();
        let want = if owes {
            vec![Rests::Search(Owed::MeetingsSeeded)]
        } else {
            vec![]
        };
        assert_eq!(rests, want, "{x} {named}");
    }
}

/// Nothing is answered on less than the whole price: at every budget short of it the call is out of
/// budget, the proof of the way's gap among it.
#[test]
fn a_unit_short_is_out_of_budget() {
    let (told, ..) = rolled(0.0, 1.0, 7e-3);
    let mut whole = Budget::unlimited();
    assert!(told.asked(false, &mut whole).unwrap().is_some());
    assert!(whole.used() > 4, "{}", whole.used());
    for short in 0..whole.used() {
        let ended = told.asked(false, &mut Budget::new(short));
        assert!(
            matches!(ended, Err(BooleanError::Exhausted { .. })),
            "{short} of {}: {ended:?}",
            whole.used()
        );
    }
}

/// Spans that name no wall of the edge are paid for, and the stop is read among them.
#[test]
fn a_long_miss_is_paid_and_stops_late() {
    let (told, e, _) = rolled(0.0, 1.0, 7e-3);
    let ed = told.a.edge(e).unwrap();
    let elsewhere: Lain = (FaceId::from_raw(4_000_000), told.spans[0].t, false);
    let spans = vec![elsewhere; 6400];
    let read = |budget: &mut Budget, at: usize| {
        let (stop, mut seen) = (Stop::new(), 0);
        let of = spans.iter().inspect(|_| {
            seen += 1;
            if seen == at {
                stop.set();
            }
        });
        let got = on_wall(ed, of, |_| true, &mut Scanned::default(), budget, &stop);
        (got, seen)
    };
    let mut budget = Budget::unlimited();
    assert!(!read(&mut budget, 0).0.unwrap());
    // an entry and the edge's two fins each
    assert_eq!(budget.used(), 300);
    let (got, seen) = read(&mut Budget::new(299), 0);
    assert!(
        matches!(got, Err(BooleanError::Exhausted { .. })),
        "{got:?}"
    );
    assert_eq!(seen, 6400);
    let (got, seen) = read(&mut Budget::unlimited(), 1000);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    assert_eq!(seen, 1025);
}

/// A closed rim's span is read whole turns away from the crossing it holds.
#[test]
fn a_span_a_turn_away_holds_its_place() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let round = Curve::Circle(Circle::new(f, mm(5.0), Sense::Forward).unwrap());
    let on = |a: f64, b: f64, ranged| (FaceId::from_raw(1), Extent1d::new(a, b).unwrap(), ranged);
    for turn in [-2.0, -1.0, 0.0, 1.0, 3.0] {
        let s = |ranged| on(0.5 + turn * TAU, 1.5 + turn * TAU, ranged);
        assert!(holds(&round, 1.0, T, &s(false)), "{turn}");
        assert!(!holds(&round, 2.0, T, &s(false)), "{turn}");
        assert!(!holds(&round, 1.0, T, &s(true)), "{turn}");
    }
    // over the seam, and an end within the coincidence
    assert!(holds(&round, 0.1, T, &on(6.0, 6.5, false)));
    assert!(holds(&round, 1.5 + 1e-6, T, &on(0.5, 1.5, false)));
    assert!(!holds(&round, 1.5 + 1e-5, T, &on(0.5, 1.5, false)));
}

/// Whether the way of `curve` from `end` to `t` runs along the face, and whether it is proved to have one
/// least place there.
fn way_of(b: &Brep, id: FaceId, curve: &Curve, [end, t]: [f64; 2]) -> [bool; 2] {
    let (fc, stop) = (b.face(id).unwrap(), Stop::new());
    let free = &mut Budget::unlimited();
    let on = fc.surface().invert(curve.point(t), None, None, free, &stop);
    let uv = on.unwrap().foot().at;
    [
        runs_on(curve, [end, t], fc.surface(), T, free, &stop).unwrap(),
        one_place(curve, [end, t], fc, uv, [T, T], free, &stop).unwrap(),
    ]
}

/// The review's own edge (1405Z): two legs that touch the round at either end of the way, with a corner
/// between them farther off it. Every span bends one way and the rate jumps back at the corner. Read from
/// either end; with the last pole left at the rim's height the way leaves the round.
#[test]
fn a_corner_of_the_edge_between_two_touches_is_no_one_place() {
    let b = wedge(0.0, 1.0);
    let round = face(&b, |s| matches!(s, Surface::Cylinder(_)));
    let legs = |far: f64, height: f64, mid: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, mid, far, far]).unwrap();
        let poles = vec![[0.0; 3], [mid, 10.0 * mid, 0.0], [far, 10.0 * far, height]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
    };
    for far in [0.002_f64, 0.004, 0.006, 0.008] {
        let flat = (1.0 - far * far).sqrt();
        let height = 1.0 - flat;
        let mid = far - height * flat / far;
        let edge = legs(far, height, mid);
        for way in [[0.0, far], [far, 0.0]] {
            assert_eq!(way_of(&b, round, &edge, way), [true, false], "{way:?}");
        }
    }
    let far: f64 = 0.008;
    let flat = (1.0 - far * far).sqrt();
    let off = legs(far, 0.0, far - (1.0 - flat) * flat / far);
    assert!(!way_of(&b, round, &off, [0.0, far])[0]);
}

/// A wall of two bends with a crease between them, a line that touches both: the same, the crease in the
/// wall. A way on one side of the crease has one place.
#[test]
fn a_crease_of_the_face_between_two_touches_is_no_one_place() {
    // y = 0.08 (|x| - 0.01)^2 over x in [-1, 1], the corner a knot of the whole degree
    let (out, by) = (0.08 * 0.99 * 0.99, 0.08 * 0.99);
    let net = [
        [-1.0, out],
        [-0.5, out - by],
        [0.0, 0.08 * 1e-4],
        [0.5, out - by],
        [1.0, out],
    ];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let doc = Document::default();
    let made = spline_block((2, &knots), &net, 1.0, [-1.0, 0.0], &doc).unwrap();
    let wall = made.wall;
    let b = made.draft.finish(&doc).unwrap().0;
    let line = Curve::Line(Line::new(Point3::new(0.0, 0.0, -0.5), Vec3::X).unwrap());
    for (way, one) in [
        ([-0.01, 0.01], false),
        ([0.01, -0.01], false),
        ([-0.01, -0.006], true),
        ([0.01, 0.006], true),
    ] {
        assert_eq!(way_of(&b, wall, &line, way), [true, one], "{way:?}");
    }
}
