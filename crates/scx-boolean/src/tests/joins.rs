// Written for solidcorex. Apache-2.0.
//! Edges that run on along one line or circle are joined whichever way each is stored (PF904).
//!
//! The pin decides the same way: `is_topological_vertex` takes both tangents in the direction
//! of travel through the vertex, so a vertex in the middle of a line goes however its two
//! edges run, and one where the path turns back stays.

use std::sync::Arc;

use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_curve::{Curve, Line};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;

use super::face_face::{Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, near, volume};
use super::{cuboid, pt};
use crate::build::{backwards, line_gap, lines_run_on, run_on};

/// The body with `picked` edges stored the other way: the same solid.
fn stored_backwards(body: &Brep, doc: Document, picked: fn(&Edge<'_>) -> bool) -> Brep {
    let along: Vec<EdgeId> = body.edges().filter(picked).map(Edge::id).collect();
    assert!(!along.is_empty());
    let mut d = body.edit();
    for &e in &along {
        let g = d.edge_mut(e).unwrap();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            panic!("no curve");
        };
        let (curve, interval) = backwards(curve, *interval).unwrap();
        g.shape = EdgeShape::Curve { curve, interval };
        g.ends.swap(0, 1);
    }
    for f in body.faces() {
        let loops: Vec<Vec<_>> = f
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| match (along.contains(&u.edge), u.sense) {
                        (false, s) => (u.edge, s),
                        (true, Sense::Forward) => (u.edge, Sense::Reversed),
                        (true, Sense::Reversed) => (u.edge, Sense::Forward),
                    })
                    .collect()
            })
            .collect();
        let new = d.exact_loops(f.surface(), &loops, &doc).unwrap();
        d.edit_face(f.id(), |r| r.loops = new).unwrap();
    }
    d.finish(&doc).unwrap().0
}

/// The body with its edges along x stored the other way.
fn turned(body: &Brep, doc: Document) -> Brep {
    stored_backwards(body, doc, |e| {
        let d = e.end().point() - e.start().point();
        d.x.abs() > d.y.abs() + d.z.abs()
    })
}

#[test]
fn pieces_of_a_line_join_however_each_is_stored() {
    // Each result is a block: a vertex left on one of its edges would show in the counts. The
    // pieces' ids go the other way round with the operands swapped.
    let doc = Document::default();
    let (lo, hi) = (
        cuboid([0.0; 3], [10.0; 3], doc),
        cuboid([10.0, 0.0, 0.0], [15.0, 10.0, 10.0], doc),
    );
    let over = cuboid([5.0, 0.0, 0.0], [15.0, 10.0, 10.0], doc);
    let each = |b: &Brep| [b.clone(), turned(b, doc)];
    for (b, what) in [(&hi, "flush"), (&over, "overlapping")] {
        for (i, a) in each(&lo).iter().enumerate() {
            for (j, b) in each(b).iter().enumerate() {
                for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                    let d = checked(a, b, UNION, doc);
                    let got = [
                        d.body.faces().count(),
                        d.body.edges().count(),
                        d.body.vertices().count(),
                    ];
                    assert_eq!(got, [6, 12, 8], "{what} {i} {j} order {order}");
                    near(volume(&d.body), 1500.0, 1e-12);
                }
            }
        }
    }
    // The same operands where nothing runs on: a corner stays a corner.
    for a in &each(&lo) {
        for b in &each(&over) {
            for (op, v) in [(INTERSECT, 500.0), (SUBTRACT, 500.0)] {
                let d = checked(a, b, op, doc);
                assert_eq!((d.body.edges().count(), d.body.vertices().count()), (12, 8));
                near(volume(&d.body), v, 1e-12);
            }
        }
    }
}

#[test]
fn pieces_that_fold_back_on_each_other_stay_apart() {
    // Two pieces of the x axis that meet at x = 5, as the first running into the vertex and
    // the second out of it. Read along the path, `back` returns over the first piece.
    let span = |a, b| Extent1d::new(a, b).unwrap();
    let x = Line::new(pt([0.0; 3]), pt([1.0, 0.0, 0.0]) - pt([0.0; 3])).unwrap();
    let first = (&x, span(0.0, 5.0));
    let turn = |i| {
        let (Curve::Line(l), i) = backwards(&Curve::Line(x), i).unwrap() else {
            panic!("a line turned is a line");
        };
        (l, i)
    };
    let (back, i) = turn(span(2.0, 5.0));
    assert_eq!(
        (back.point(i.min()), back.point(i.max())),
        (x.point(5.0), x.point(2.0))
    );
    for keep_first in [true, false] {
        assert!(lines_run_on(first, (&back, i), keep_first, 1e-5).is_none());
        assert!(
            lines_run_on(
                (&back, span(-9.0, -5.0)),
                (&x, span(5.0, 8.0)),
                keep_first,
                1e-5
            )
            .is_none()
        );
        // One running on, stored from its far end to the vertex, does join once turned.
        let far = Line::new(pt([8.0, 0.0, 0.0]), pt([0.0; 3]) - pt([1.0, 0.0, 0.0])).unwrap();
        let (Curve::Line(on), j) = backwards(&Curve::Line(far), span(0.0, 3.0)).unwrap() else {
            panic!("a line turned is a line");
        };
        let (line, k) = lines_run_on(first, (&on, j), keep_first, 1e-5).unwrap();
        assert_eq!(
            (line.point(k.min()), line.point(k.max())),
            (x.point(0.0), x.point(8.0))
        );
    }
}

#[test]
fn arcs_of_a_circle_join_however_each_is_stored() {
    // Two quarters of a disc, flush along x = 0, are half a disc: 4 faces, 6 edges, 4
    // vertices, its two arcs whole.
    let doc = Document::default();
    let disc = cyl([0.0; 3], Z, [0.0, -1.0, 0.0], 5.0, 2.0, doc);
    let quarter = |x0: f64| {
        let part = cuboid([x0, 0.0, -1.0], [x0 + 10.0, 10.0, 5.0], doc);
        checked(&disc, &part, INTERSECT, doc).body
    };
    let each = |b: Brep| {
        let back = stored_backwards(&b, doc, |e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        });
        [b, back]
    };
    let (left, right) = (each(quarter(-10.0)), each(quarter(0.0)));
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                let d = checked(a, b, UNION, doc);
                let got = [
                    d.body.faces().count(),
                    d.body.edges().count(),
                    d.body.vertices().count(),
                ];
                assert_eq!(got, [4, 6, 4], "{i} {j} order {order}");
                near(volume(&d.body), 25.0 * std::f64::consts::PI, 1e-10);
            }
        }
    }
}

/// PF1769: two pieces of one NURBS curve that meet a rounding apart join into a run that ends
/// at the curve's knot range at most, where `i1` shifted by the gap ran a few ulps past it.
#[test]
fn a_run_on_along_a_nurbs_curve_ends_within_its_knot_range() {
    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    let knots = KnotVector::new(1, vec![0.0, 0.0, 37.7, 37.7]).unwrap();
    let n = NurbsCurve::new(knots, vec![[0.0; 3], [37.7, 0.0, 0.0]], None).unwrap();
    let curve = Curve::Nurbs(Arc::new(n));
    let gap = 4.0 * 37.7 * f64::EPSILON;
    let first = Extent1d::new(0.0, 18.85 + gap).unwrap();
    let second = Extent1d::new(18.85, 37.7).unwrap();
    let run = run_on(&curve, first, second, 0.0).unwrap();
    assert_eq!((run.min(), run.max()), (0.0, 37.7));
    // Inside the range the run ends where the second piece does, moved by the gap.
    let third = Extent1d::new(18.85, 30.0).unwrap();
    let run = run_on(&curve, first, third, 0.0).unwrap();
    assert!(
        run.max() > 30.0 && run.max() - 30.0 <= 2.0 * gap,
        "{}",
        run.max()
    );
}

/// The edge of a block along x at `y = z = 0`.
fn front_edge(body: &Brep) -> Edge<'_> {
    let on = |p: scx_num::vector3d::Point3| p.y.abs() + p.z.abs() < 1e-4;
    body.edges()
        .find(|e| on(e.start().point()) && on(e.end().point()))
        .unwrap()
}

/// The block with its [`front_edge`] moved `off` along y, off the front face, and recorded `r`.
fn recorded_front(body: &Brep, off: f64, r: Option<Recorded>, doc: Document) -> Brep {
    let e = front_edge(body).id();
    let mut d = body.edit();
    let g = d.edge_mut(e).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = &g.shape
    else {
        panic!("a block's edge is a line");
    };
    let moved = Line::new(l.origin() + Vec3::Y * off, l.direction()).unwrap();
    g.shape = EdgeShape::Curve {
        curve: Curve::Line(moved),
        interval: *interval,
    };
    g.accuracy = r.map(Arc::new);
    d.finish(&doc).unwrap().0
}

#[test]
fn a_joined_edge_states_no_less_than_either_piece_stands_off() {
    // Two blocks flush at x = 10. The front edge of one is exact and says so, within 1e-9; the
    // other's stands 4e-6 off the front face, which it may, as it states nothing, or only a
    // debt. The union has one edge of the two, on the line of either, and it says no less than
    // that line's distance from the faces (row PF8402: it said 1e-9 on the line 4e-6 off).
    let doc = Document::default();
    let off = 4e-6;
    let fine = Recorded {
        acc: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
        basis: Basis::Stated,
    };
    let debt = Recorded {
        acc: Accuracy::ZERO,
        basis: Basis::Decided {
            owed: Owed::TangentTrace,
        },
    };
    let lo = cuboid([0.0; 3], [10.0; 3], doc);
    let hi = cuboid([10.0, 0.0, 0.0], [15.0, 10.0, 10.0], doc);
    let mut far = 0;
    for says in [None, Some(debt)] {
        for silent in [0, 1] {
            let made = |i: usize, b: &Brep| {
                let b = if i == silent {
                    recorded_front(b, off, says, doc)
                } else {
                    recorded_front(b, 0.0, Some(fine), doc)
                };
                let back = turned(&b, doc);
                [b, back]
            };
            let (left, right) = (made(0, &lo), made(1, &hi));
            for (i, a) in left.iter().enumerate() {
                for (j, b) in right.iter().enumerate() {
                    for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                        let what = format!("{says:?}, {silent} silent, {i} {j} order {order}");
                        let d = checked(a, b, UNION, doc);
                        assert_eq!((d.body.edges().count(), d.body.vertices().count()), (12, 8));
                        let e = front_edge(&d.body);
                        let EdgeShape::Curve { curve, interval } = e.shape() else {
                            panic!("{what}: no curve");
                        };
                        // Both faces are planes and the edge a line: farthest at an end.
                        let stands = [interval.min(), interval.max()]
                            .map(|t| curve.point(t))
                            .map(|p| p.y.abs().max(p.z.abs()));
                        let stands = stands[0].max(stands[1]);
                        far += usize::from(stands > 0.9 * off);
                        let r = e.accuracy().unwrap();
                        let told = r.stated().unwrap().length().mm();
                        assert!(told >= stands, "{what}: {told} for {stands}");
                        assert!(told <= 2.1 * off, "{what}: {told}");
                        if says.is_some() {
                            let owed = debt.basis;
                            assert!(r.basis.debts().iter().any(|b| b == owed), "{what}: {r:?}");
                        }
                    }
                }
            }
        }
    }
    assert!(far > 0, "no joined edge kept the line that stands off");
}

/// How far the front edge's line stands off the front and the floor, planes `y = 0` and `z = 0`,
/// at most, and its record.
fn stands_and_told(body: &Brep) -> (f64, Option<Recorded>) {
    let e = front_edge(body);
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("no curve");
    };
    let far = [interval.min(), interval.max()]
        .map(|t| curve.point(t))
        .map(|p| p.y.abs().max(p.z.abs()));
    (far[0].max(far[1]), e.accuracy().copied())
}

/// The block with its [`front_edge`] turned about the origin to a slope of `slope` along y, and
/// recorded `r`.
fn sloped_front(body: &Brep, slope: f64, r: Option<Recorded>, doc: Document) -> Brep {
    let e = front_edge(body).id();
    let mut d = body.edit();
    let g = d.edge_mut(e).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = &g.shape
    else {
        panic!("a block's edge is a line");
    };
    let way = l.direction();
    let lift = Vec3::Y * (slope * l.origin().x);
    let line = Line::new(l.origin() + lift, way + Vec3::Y * (slope * way.x)).unwrap();
    // the stored direction may be made of unit length: the same ends along x
    let stretch = way.x / line.direction().x;
    let at = |t: f64| t * stretch;
    g.shape = EdgeShape::Curve {
        curve: Curve::Line(line),
        interval: Extent1d::new(at(interval.min()), at(interval.max())).unwrap(),
    };
    g.accuracy = r.map(Arc::new);
    d.finish(&doc).unwrap().0
}

/// Row PF8466, review 1271N: the line of a short piece, off the other's by a slope of `2^-26`, is
/// carried on 16 times its length. The far end is `2.4e-7` off, more than either piece is or
/// states, and less than the rounding of copies of an operand with a part `2^27` mm away: the join
/// left it out for that. With no remote part the same edge counts it as well.
#[test]
fn a_short_pieces_line_carried_on_counts_its_slope_whatever_the_operands_size() {
    let doc = Document::default();
    let slope = fmath::powi(2.0, -26);
    let says = Recorded {
        acc: Accuracy::new(Length::from_mm(2e-8)).unwrap(),
        basis: Basis::Stated,
    };
    let far = fmath::powi(2.0, 27);
    let away = cuboid([far, 0.0, 0.0], [far + 8.0, 8.0, 8.0], doc);
    let short = cuboid([-1.0, 0.0, 0.0], [0.0, 10.0, 10.0], doc);
    let long = cuboid([0.0; 3], [16.0, 10.0, 10.0], doc);
    let mut most = 0.0_f64;
    for remote in [false, true] {
        let long = if remote {
            checked(&long, &away, UNION, doc).body
        } else {
            long.clone()
        };
        let short = sloped_front(&short, slope, None, doc);
        let long = recorded_front(&long, 0.0, Some(says), doc);
        for (order, [a, b]) in [[&short, &long], [&long, &short]].into_iter().enumerate() {
            let d = checked(a, b, UNION, doc);
            let (stands, told) = stands_and_told(&d.body);
            most = most.max(stands);
            let told = told.unwrap().stated().unwrap().length().mm();
            assert!(told >= stands, "{remote} {order}: {told:e} for {stands:e}");
            assert!(told <= 2.7e-7, "{remote} {order}: {told:e}");
        }
    }
    assert!(
        most > 2.3e-7,
        "the short piece's line was never kept: {most:e}"
    );
}

/// Row PF8466: two pieces that state nothing, each within the resolution, whose joined line is not:
/// the line of a short one, `0.8` of it off at its far end, is carried on past the other's, which
/// stands `0.6` of it off. The record says how far the joined line is, no certificate, with what
/// the pieces owe; for one that stays within the resolution it says nothing still. The record is
/// asked for itself: a block's faces take no pcurve of so tilted a line, and its pieces stay two.
#[test]
fn two_unstated_pieces_joined_past_the_resolution_say_so() {
    let doc = Document::default();
    let zone = doc.resolution().zone();
    let body = cuboid([-1.0, 0.0, 0.0], [1.5, 10.0, 10.0], doc);
    let e = front_edge(&body).id();
    let on = body
        .faces()
        .filter(|f| f.uses().any(|u| u.record().edge == e));
    let faces: Vec<_> = on.map(scx_brep::Face::id).collect();
    assert_eq!(faces.len(), 2);
    let debt = Recorded {
        acc: Accuracy::ZERO,
        basis: Basis::Decided {
            owed: Owed::TangentTrace,
        },
    };
    let over = Extent1d::new(-1.0, 1.5).unwrap();
    let draft = body.edit();
    for kept in [None, Some(Arc::new(debt))] {
        for (slope, off, past) in [(0.8, 0.6, true), (0.4, 0.3, false), (1e-9, 0.0, false)] {
            let line = Line::new(pt([0.0; 3]), Vec3::new(1.0, slope * zone.mm(), 0.0)).unwrap();
            let by = line_gap(
                &Line::new(pt([0.0, off * zone.mm(), 0.0]), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                Extent1d::new(0.0, 1.5).unwrap(),
                &line,
            );
            let curve = (&Curve::Line(line), &over);
            let got = draft
                .joined_unstated(kept.clone(), curve, &faces, Length::from_mm(by), zone)
                .unwrap();
            if !past {
                assert_eq!(got, kept, "{slope}");
                continue;
            }
            let (r, far) = (got.unwrap(), 1.5 * slope * zone.mm());
            let told = r.stated().unwrap().length().mm();
            assert!(told >= far && told <= 1.01 * far, "{told:e} for {far:e}");
            assert!(!matches!(r.basis, Basis::Certified(_)), "{r:?}");
            assert_eq!(r.basis.owes().is_some(), kept.is_some(), "{r:?}");
        }
    }
}

/// Row PF8466: the distance between two lines is a bound, and zero where they are one.
#[test]
fn a_lines_gap_is_a_bound_and_zero_on_itself() {
    let span = |a, b| Extent1d::new(a, b).unwrap();
    let line = |p: [f64; 3], d: [f64; 3]| Line::new(pt(p), Vec3::from(d)).unwrap();
    let x = line([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        line_gap(&line([7.3, 0.0, 0.0], [1.0, 0.0, 0.0]), span(0.1, 2.7), &x),
        0.0
    );
    assert_eq!(
        line_gap(&line([7.3, 0.0, 0.0], [-1.0, 0.0, 0.0]), span(0.1, 2.7), &x),
        0.0
    );
    for off in [1e-200, 1e-16, 0.1, 1e6] {
        let got = line_gap(&line([3.0, off, 0.0], [1.0, 0.0, 0.0]), span(-1.0, 1.0), &x);
        // squares under the doubles are rounded up
        assert!(
            got >= off && got <= (off * (1.0 + 1e-12)).max(1e-140),
            "{off}: {got}"
        );
    }
}

/// Reassemble two complementary pieces of a bored block. The cutter
/// meets both pieces at the same vertex, but the two angular parameters
/// there round independently. Only the cylinder seam splits the rims.
#[test]
fn a_distant_bore_gets_its_whole_rims_back() {
    let doc = Document::default();
    for x in [0., 630000.] {
        let y = -0.35 * x;
        let z = 1.1 * x;
        for side in [-1., 1.] {
            let drill = cyl([x + 8.9, y + 5., z - 1.], Z, [side, 0., 0.], 1., 6., doc);
            let part = |a, b| {
                let block = cuboid([x + a, y, z], [x + b, y + 10., z + 4.], doc);
                checked(&block, &drill, SUBTRACT, doc).body
            };
            let (left, right) = (part(0., 9.75), part(9.75, 10.));
            for (a, b) in [(&left, &right), (&right, &left)] {
                let body = checked(a, b, UNION, doc).body;
                assert_eq!(
                    (
                        body.faces().len(),
                        body.edges().len(),
                        body.vertices().len()
                    ),
                    (7, 15, 10),
                    "{x} {side}"
                );
                let rims: Vec<_> = body
                    .edges()
                    .filter(|e| {
                        matches!(
                            e.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Circle(_),
                                ..
                            }
                        )
                    })
                    .collect();
                assert_eq!(rims.len(), 2);
                assert!(rims.iter().all(|e| e.start().id() == e.end().id()));
                near(volume(&body), 400. - 4. * std::f64::consts::PI, 1e-8);
            }
        }
    }
}
