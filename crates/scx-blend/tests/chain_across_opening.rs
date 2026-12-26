// Written for solidcorex. Apache-2.0.
//! What a chain across an opening gives a blend ([`scx_bodyq::edges_across_openings`], row
//! PF7443; its other cases are scx-boolean's `across_opening`): the rim of a disc with a flat
//! milled on it goes on past the flat, round to itself, so the one arc is all there is to pick,
//! and its chamfer or round is the whole rim's, cut by the flat. And the one answer that owes a
//! proof, on a free-form top; what stands near an opening under such a top; and a wall that comes
//! back to the edge's line close to where it leaves it.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_bodyq::{EdgeOpenings, NotAcross, OpeningWall, PastEnd, edges_across_openings, nurbs_twin};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{Region, Segment, block, cylinder};

/// The disc's radius and the flat's distance from its axis.
const BIG: f64 = 20.0;
const FLAT: f64 = 15.0;
/// The blend's size.
const S: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let budget = &mut Budget::unlimited();
    mass(b, &spec, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .volume
}

/// The area of the disc of radius `r` on the axis' side of the flat.
fn area(r: f64) -> f64 {
    PI * r * r - (r * r * acos(FLAT / r) - FLAT * (r * r - FLAT * FLAT).sqrt())
}

/// What the blend takes: over its depth `t` from the top, the disc's area less that of the disc
/// `inset(t)` smaller, by Simpson's rule in the angle `a` with `t = S (1 - cos a)`, in which
/// both insets are smooth.
fn removed(inset: impl Fn(f64) -> f64) -> f64 {
    let n = 2000_u32;
    let h = PI / 2.0 / f64::from(n);
    let f = |i: u32| {
        let a = f64::from(i) * h;
        (area(BIG) - area(BIG - inset(a))) * S * sin(a)
    };
    let inner: f64 = (1..n)
        .map(|i| f(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(0) + inner + f(n)) * h / 3.0
}

#[test]
fn the_rim_beside_a_flat_is_blended_as_the_whole_rim_cut_by_it() {
    let doc = Document::default();
    let disc = cylinder(&Frame::WORLD, mm(BIG), mm(10.0), &doc)
        .unwrap()
        .body;
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let at = Frame::new(Point3::new(FLAT, -30.0, -5.0), z, x).unwrap();
    let tool = block(&at, [mm(10.0), mm(60.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let body = cut(&disc, &tool, doc);
    let rim = body
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m.z - 10.0).abs() < 1e-9 && m.x < FLAT - 1.0)
        })
        .unwrap()
        .id();
    // the chamfer is in by `S - t`, the round by `S - sqrt(S^2 - (S - t)^2)`
    let chamfer = (Size::Chamfer(Chamfer::Equal(mm(S))), Section::Chord);
    let round = (Size::Radius(mm(S)), Section::Circle);
    for (name, (size, section), took) in [
        ("chamfer", chamfer, removed(|a| S * cos(a))),
        ("round", round, removed(|a| S * (1.0 - sin(a)))),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: vec![rim],
                size: size.clone(),
                section,
            };
            let settings = Settings::new().with_proofs(proofs);
            let (stop, mut scratch) = (Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{name}, {proofs:?}: {e:?}"));
            let got = volume(&body) - volume(&made.done.body);
            assert!(
                (got - took).abs() < 1e-5,
                "{name}, {proofs:?}: {got}, not {took}"
            );
        }
    }
}

fn cut(a: &Brep, b: &Brep, doc: Document) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Two blocks 30 long, made each on its own and joined end to end, an upright bore over the joint
/// parting their top front edge. Their tops are flat, one plane, and nothing is owed, nor on the
/// spline copy, whose faces are proved the planes they are; or arched by a cubic drawn along the
/// edge, two free-form nets sampled as one surface, and that is owed.
#[test]
fn only_a_sampled_surface_is_owed() {
    let doc = Document::default();
    let p = Point2::new;
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let half = |top: Segment, from: f64| {
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
            Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
            top,
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let yz = Frame::new(Point3::ORIGIN, x, y).unwrap();
        let span = scx_make::Span::new(mm(from), mm(from + 30.0));
        scx_make::extrude(&region, &yz, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let flat = Segment::line(p(30.0, 20.0), p(0.0, 20.0));
    let arched = Segment::Cubic {
        start: p(30.0, 20.0),
        c1: p(20.0, 26.0),
        c2: p(10.0, 23.0),
        end: p(0.0, 20.0),
    };
    let at = Frame::new(Point3::new(30.0, 0.0, -5.0), z, x).unwrap();
    let bore = cylinder(&at, mm(0.602), mm(40.0), &doc).unwrap().body;
    let sampled = Some(Owed::SurfaceCover);
    for (name, top, want) in [("flat", flat, None), ("arched", arched, sampled)] {
        let [a, b] = [0.0, 30.0].map(|from| half(top, from));
        let block = boolean(&a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let body = cut(&block, &bore, doc);
        let twin = nurbs_twin(&body, &[]).unwrap().body;
        for (how, body) in [("as made", &body), ("spline copy", &twin)] {
            let on = |q: Point3| q.y.abs() < 1e-9 && (q.z - 20.0).abs() < 1e-9;
            let pieces: Vec<_> = body
                .edges()
                .filter(|e| on(e.start().point()) && e.middle().is_some_and(on))
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(pieces.len(), 2, "{name}, {how}");
            let budget = &mut Budget::unlimited();
            let got = edges_across_openings(body, &pieces, 0.00873, budget, &Stop::new()).unwrap();
            let mut seen = 0;
            for end in got.iter().flat_map(|a| a.ends.unwrap()) {
                match end.past {
                    PastEnd::NoOpening => {}
                    PastEnd::Next {
                        edge, length, owed, ..
                    } => {
                        assert!(pieces.contains(&edge));
                        assert!((length.mm() - 1.204).abs() < 1e-6, "{length:?}");
                        assert_eq!(owed, want, "{name}, {how}");
                        seen += 1;
                    }
                    other @ PastEnd::NotCrossed { .. } => panic!("{name}, {how}: {other:?}"),
                }
            }
            assert_eq!(seen, 2, "{name}, {how}");
        }
    }
}

/// A bite whose wall is a net and no cylinder, drawn from a cubic: hollow all the same. With
/// `s = t (1 - t)` the cubic is at `y = -1 + 15 s`, so it meets the edge at `s = 1 / 15`.
#[test]
fn a_free_form_bite_is_hollow() {
    let doc = Document::default();
    let p = Point2::new;
    let cubic = Segment::Cubic {
        start: p(28.0, -1.0),
        c1: p(29.0, 4.0),
        c2: p(31.0, 4.0),
        end: p(32.0, -1.0),
    };
    let outline = vec![cubic, Segment::line(p(32.0, -1.0), p(28.0, -1.0))];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(-5.0), mm(25.0));
    let cx = &mut PlainCx::new();
    let tool = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let size = [mm(60.0), mm(30.0), mm(20.0)];
    let body = cut(&block(&Frame::WORLD, size, &doc).unwrap().body, &tool, doc);
    let t = 0.5 * (1.0 - (1.0_f64 - 4.0 / 15.0).sqrt());
    let u = 1.0 - t;
    // twice how far the cubic is from x = 30 there
    let long = 4.0 * (u * u * u - t * t * t) + 6.0 * t * u * (u - t);
    let on = |q: Point3| q.y.abs() < 1e-9 && (q.z - 20.0).abs() < 1e-9;
    let pieces: Vec<_> = body
        .edges()
        .filter(|e| on(e.start().point()) && e.middle().is_some_and(on))
        .map(scx_brep::Edge::id)
        .collect();
    let budget = &mut Budget::unlimited();
    let got = edges_across_openings(&body, &pieces, 0.00873, budget, &Stop::new()).unwrap();
    let crossed: Vec<_> = got
        .iter()
        .flat_map(|a| a.ends.unwrap())
        .filter_map(|e| match e.past {
            PastEnd::Next {
                length, wall, owed, ..
            } => Some((length.mm(), wall, owed)),
            _ => None,
        })
        .collect();
    assert_eq!(crossed.len(), 2, "{got:?}");
    for (length, wall, owed) in crossed {
        assert!((length - long).abs() < 1e-6, "{length}, not {long}");
        assert_eq!((wall, owed), (OpeningWall::Hollow, None));
    }
}

/// Every edge of `body` on the line `y = 0, z = high`, by where it starts along x.
fn on_line(body: &Brep, high: f64) -> Vec<EdgeId> {
    let on = |q: Point3| q.y.abs() < 1e-9 && (q.z - high).abs() < 1e-9;
    let mut out: Vec<_> = body
        .edges()
        .filter(|e| on(e.start().point()) && e.middle().is_some_and(on))
        .map(|e| (e.middle().unwrap().x, e.id()))
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|(_, e)| e).collect()
}

/// What lies past the inner ends of `body`'s first and last piece on the line at `high`.
fn both_ways(body: &Brep, high: f64) -> [PastEnd; 2] {
    let pieces = on_line(body, high);
    let ask = [*pieces.first().unwrap(), *pieces.last().unwrap()];
    let budget = &mut Budget::unlimited();
    let got = edges_across_openings(body, &ask, 0.00873, budget, &Stop::new()).unwrap();
    let past = |a: &EdgeOpenings| {
        let mut past = a.ends.unwrap().map(|e| e.past).into_iter();
        past.find(|p| *p != PastEnd::NoOpening).unwrap()
    };
    [past(got.first().unwrap()), past(got.last().unwrap())]
}

/// The profile of a block arched by a cubic from front to back, extruded along the edge.
fn arched(from: f64, to: f64, doc: Document) -> Brep {
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
        Segment::Cubic {
            start: p(30.0, 20.0),
            c1: p(20.0, 26.0),
            c2: p(10.0, 23.0),
            end: p(0.0, 20.0),
        },
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let yz = Frame::new(Point3::ORIGIN, x, y).unwrap();
    let span = scx_make::Span::new(mm(from), mm(to));
    scx_make::extrude(&region, &yz, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A post standing free in the bore between two pieces of one arched face, its own top drawn from
/// the same cubic but a face of its own, which only the sampled grid takes for the same surface.
/// It is read as the face it is: across the edge's line it blocks the opening, 0.1 behind it it
/// does not, and the answer then rests on no sampling.
#[test]
fn a_post_under_the_same_sampled_top_is_read_as_a_face() {
    let doc = Document::default();
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let at = |x0: f64, y0: f64| Frame::new(Point3::new(x0, y0, -5.0), z, x).unwrap();
    let round = |r: f64| {
        cylinder(&at(30.0, 0.0), mm(r), mm(40.0), &doc)
            .unwrap()
            .body
    };
    let bored = cut(&arched(0.0, 60.0, doc), &round(2.0), doc);
    let front = [mm(60.0), mm(5.1), mm(40.0)];
    let front = block(&at(0.0, -5.0), front, &doc).unwrap().body;
    let op = |a: &Brep, b: &Brep, how| {
        boolean(a, b, how, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let post = op(&arched(29.0, 31.0, doc), &round(1.5), BooleanOp::Intersect);
    let behind = cut(&post, &front, doc);
    for (name, post, clear) in [("across", post, false), ("behind", behind, true)] {
        let body = op(&bored, &post, BooleanOp::Union);
        assert_eq!(body.faces().len(), bored.faces().len() + post.faces().len());
        for got in both_ways(&body, 20.0) {
            match got {
                PastEnd::Next { wall, owed, .. } if clear => {
                    assert_eq!((wall, owed), (OpeningWall::Hollow, None));
                }
                PastEnd::NotCrossed { why, .. } if !clear => assert_eq!(why, NotAcross::Blocked),
                other => panic!("{name}: {other:?}"),
            }
        }
    }
}

/// How far the wall of [`returning`] stands above the line through the edge, at `x`, in hundredths
/// of a mm, less its lift: 0 at 0 and 4000 and, without crossing, at 500. Its second derivative is
/// the same from either side of 500, so the wall is one smooth face.
fn stand(x: f64) -> f64 {
    let k = 4e-7 * (x - 500.0) * (x - 500.0);
    if x < 500.0 {
        k * x
    } else {
        k * (4000.0 - x) / 7.0
    }
}

/// A block whose two pieces of edge, 40 mm apart, end on one ruled wall `y + z = stand(x) + lift`
/// (lengths in hundredths of a mm), its edges known to a hundredth: the wall leaves the edge's
/// line at 0, comes back to `lift` above it 5 mm on, and leaves it again.
fn returning(lift: f64, doc: Document) -> Brep {
    let u = 0.01;
    let h = 0.5_f64.sqrt();
    // the wall in the plane across its rulings, which run down into the block at 45 degrees
    let p = |x: f64, y: f64| Point2::new(u * x, -u * h * y);
    let bezier = |a: f64, b: f64| {
        let w = (b - a) / 3.0;
        // the slope from inside the span, exact for a cubic by its own divided differences
        let s = |t: f64| stand(a + t * (b - a));
        let (s0, s1, s2, s3) = (s(0.0), s(1.0 / 3.0), s(2.0 / 3.0), s(1.0));
        let c1 = (-5.0 * s0 + 18.0 * s1 - 9.0 * s2 + 2.0 * s3) / 6.0;
        let c2 = (2.0 * s0 - 9.0 * s1 + 18.0 * s2 - 5.0 * s3) / 6.0;
        Segment::Cubic {
            start: p(a, s0 + lift),
            c1: p(a + w, c1 + lift),
            c2: p(b - w, c2 + lift),
            end: p(b, s3 + lift),
        }
    };
    let (a, b) = (-200.0, 4200.0);
    let under = -2300.0;
    let outline = vec![
        bezier(a, 500.0),
        bezier(500.0, b),
        Segment::line(p(b, stand(b) + lift), p(b, under)),
        Segment::line(p(b, under), p(a, under)),
        Segment::line(p(a, under), p(a, stand(a) + lift)),
    ];
    let joins = vec![vec![false, true, false, false, false]];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let down = Vec3::new(0.0, h, -h);
    let f = Frame::new(Point3::ORIGIN, down, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let span = scx_make::Span::new(mm(-5.0), mm(45.0));
    let cx = &mut PlainCx::new();
    let tool = scx_make::extrude_joined(&region, &joins, &f, span, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let at = Frame::new(
        Point3::new(-1.0, 0.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let whole = block(&at, [mm(42.0), mm(30.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let made = cut(&whole, &tool, doc);
    let mut d = made.edit();
    for e in on_line(&made, 0.0) {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(u)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    d.finish(&doc).unwrap().0
}

/// A wall that comes back to the missing line 500 coincidences in from an end, where that end's
/// own contact is still near, stands in the opening; lifted clear of the line there it does not,
/// and the opening is crossed.
#[test]
fn a_wall_that_comes_back_to_the_line_near_an_end_blocks_it() {
    let doc = Document::default();
    for (lift, clear) in [(0.3, false), (5.0, true)] {
        let body = returning(lift, doc);
        for got in both_ways(&body, 0.0) {
            match got {
                PastEnd::Next { wall, .. } if clear => assert_eq!(wall, OpeningWall::Hollow),
                PastEnd::NotCrossed { why, .. } if !clear => assert_eq!(why, NotAcross::Blocked),
                other => panic!("{lift}: {other:?}"),
            }
        }
    }
}
