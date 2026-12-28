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
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made;

use super::face_face::{X, Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, edge_from, near, volume};
use super::{cuboid, pt};
use crate::build::{backwards, line_gap, lines_run_on, run_on, same_sides};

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

/// On the surviving line the far trim is already known. Reading its
/// point back as a parameter can break the next join on that line.
#[test]
fn joining_lines_keeps_the_surviving_trim_for_the_next_join() {
    let span = |a, b| Extent1d::new(a, b).unwrap();
    let o = pt([1_048_576., 0., 0.]);
    let x = pt([1., 0., 0.]) - pt([0.; 3]);
    let a = Line::new(o, x).unwrap();
    let b = Line::new(o + x, x).unwrap();
    let left = 0.25 + 1e-11;
    let right = -0.25 + 1e-11;
    assert_eq!(a.point(left), a.point(0.25));
    assert_eq!(b.point(right), b.point(-0.25));
    let join =
        |first| lines_run_on((&a, span(left, 0.5)), (&b, span(-0.5, right)), first, 0.).unwrap();
    let (line, i) = join(true);
    assert_eq!(i, span(left, 0.75));
    assert_eq!(
        run_on(&Curve::Line(line), span(0., left), i, 0.),
        Some(span(0., 0.75))
    );
    let (line, i) = join(false);
    assert_eq!(i, span(-0.75, right));
    assert_eq!(
        run_on(&Curve::Line(line), i, span(right, 0.), 0.),
        Some(span(-0.75, 0.))
    );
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

/// The block with its [`front_edge`] turned about x = at to a slope of `slope` along y, and
/// recorded `r`.
fn sloped_front(body: &Brep, at: f64, slope: f64, r: Option<Recorded>, doc: Document) -> Brep {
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
    let lift = Vec3::Y * (slope * (l.origin().x - at));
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
        let short = sloped_front(&short, 0.0, slope, None, doc);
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

/// The places the rejoined bores stand at: the origin, and far out.
const PLACES: [[f64; 3]; 2] = [[0.0; 3], [630000.0, -220500.0, 693000.0]];

/// The edges on a circle at height `z`.
fn rim(body: &Brep, z: f64) -> Vec<Edge<'_>> {
    body.edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.frame().origin().z - z).abs() < 1e-3)
        })
        .collect()
}

/// The 10 x 10 x 4 block at `at` in two parts, cut at x = `cuts[0]` and at x = `cuts[1]`, each
/// drilled 1 in radius at (8.9, 5), the drill's seam to `seam`.
fn drilled(at: [f64; 3], cuts: [f64; 2], seam: [f64; 3], doc: Document) -> [Brep; 2] {
    let [x, y, z] = at;
    let drill = cyl([x + 8.9, y + 5.0, z - 1.0], Z, seam, 1.0, 6.0, doc);
    [[0.0, cuts[0]], [cuts[1], 10.0]].map(|[a, b]| {
        let block = cuboid([x + a, y, z], [x + b, y + 10.0, z + 4.0], doc);
        checked(&block, &drill, SUBTRACT, doc).body
    })
}

/// Row PF9599: with the drill's seam on the partition, one of the rim's two meeting points is an
/// end of the seam as well. The other goes, and the seam's stays: a third edge ends there.
#[test]
fn a_rim_keeps_the_vertex_the_seam_ends_at() {
    let doc = Document::default();
    for at in PLACES {
        for side in [-1.0, 1.0] {
            let [l, r] = drilled(at, [8.9, 8.9], [0.0, side, 0.0], doc);
            for (a, b) in [(&l, &r), (&r, &l)] {
                let body = checked(a, b, UNION, doc).body;
                for z in [0.0, 4.0] {
                    let arcs = rim(&body, at[2] + z);
                    assert_eq!(arcs.len(), 1, "{at:?} {side} {z}");
                    let v = arcs[0].start().point();
                    assert!((v.y - (at[1] + 5.0 + side)).abs() < 1e-6, "{at:?}: {v:?}");
                }
            }
        }
    }
}

/// Row PF9599: the right part stands 1 higher, its bore countersunk from the left part's top. The
/// rim there is one circle, but the plane bounds one half of it and the cone the other, and the
/// step's edges end between them. Both vertices stay, near and far.
#[test]
fn a_rim_between_two_faces_keeps_its_vertices() {
    let doc = Document::default();
    for [x, y, z] in PLACES {
        let drill = cyl([x + 8.9, y + 5.0, z - 1.0], Z, X, 1.0, 7.0, doc);
        let frame = Frame::new(pt([x + 8.9, y + 5.0, z + 4.0]), Vec3::Z, Vec3::X).unwrap();
        let sink = made::cone(
            &frame,
            [1.0, 2.0].map(Length::from_mm),
            Length::from_mm(1.0),
            &doc,
        )
        .unwrap()
        .body;
        let left = cuboid([x, y, z], [x + 8.5, y + 10.0, z + 4.0], doc);
        let right = cuboid([x + 8.5, y, z], [x + 12.0, y + 10.0, z + 5.0], doc);
        let left = checked(&left, &drill, SUBTRACT, doc).body;
        let right = checked(&right, &drill, SUBTRACT, doc).body;
        let right = checked(&right, &sink, SUBTRACT, doc).body;
        for (a, b) in [(&left, &right), (&right, &left)] {
            let body = checked(a, b, UNION, doc).body;
            assert_eq!(rim(&body, z).len(), 1, "{x}");
            let arcs = rim(&body, z + 4.0);
            let mut ends: Vec<_> = arcs.iter().flat_map(|e| [e.start(), e.end()]).collect();
            ends.sort_by_key(|v| v.id());
            ends.dedup_by_key(|v| v.id());
            let between = ends
                .iter()
                .filter(|v| (v.point().x - (x + 8.5)).abs() < 1e-6)
                .count();
            assert_eq!(between, 2, "{x}: {}", arcs.len());
            // The arcs on one of them: the plane's and the cone's, which don't bound the same.
            let v = ends
                .iter()
                .find(|v| (v.point().x - (x + 8.5)).abs() < 1e-6)
                .unwrap()
                .id();
            let met: Vec<_> = arcs
                .iter()
                .filter(|e| [e.start().id(), e.end().id()].contains(&v))
                .collect();
            assert_eq!(met.len(), 2, "{x}");
            for turned in [false, true] {
                assert_eq!(
                    same_sides(met[0].fins(), met[1].fins(), turned),
                    None,
                    "{x}"
                );
                assert_eq!(
                    same_sides(met[0].fins(), met[0].fins(), turned).is_some(),
                    !turned
                );
            }
        }
    }
}

/// Row PF9599: every arc the parts had on a rim is told to be the one edge the rim is now, so a
/// pick saved on any of them, the body's own or the other part's, finds it. The body's own are
/// followed by [`EntityChanges::kept`](scx_brep::changes::EntityChanges::kept).
#[test]
fn a_rejoined_rim_is_every_arc_it_was() {
    let doc = Document::default();
    for at in PLACES {
        let [l, r] = drilled(at, [9.75, 9.75], X, doc);
        for (a, b) in [(&l, &r), (&r, &l)] {
            let done = checked(a, b, UNION, doc);
            for z in [0.0, 4.0] {
                let now = rim(&done.body, at[2] + z);
                assert_eq!(now.len(), 1, "{at:?} {z}");
                let from = edge_from(&done.changes, now[0].id());
                let mut want = Vec::new();
                for (k, part) in [(0, a), (1, b)] {
                    want.extend(rim(part, at[2] + z).iter().map(|e| (k, e.id())));
                }
                assert!(want.len() >= 2);
                for w in &want {
                    assert!(from.contains(w), "{at:?} {z}: {w:?} not in {from:?}");
                }
                for (_, e) in want.iter().filter(|w| w.0 == 0) {
                    assert_eq!(done.changes.edges.kept(*e), [now[0].id()]);
                }
            }
        }
    }
}

/// Row PF9599: a real gap between the parts, or an overlap of them. The parts are one within the
/// resolution, so each partition's two vertices are one, and the ends of the arcs there stand
/// apart along the rim by the gap over the sine of the partition's angle, 0.53. Far out the
/// rounding of copies is 2.5e-9: a gap read under it is no gap, one past it keeps the vertices.
/// Near the origin the rounding is under them all.
#[test]
fn a_real_gap_between_the_parts_keeps_the_rims_vertices() {
    let doc = Document::default();
    let (near, far) = (PLACES[0], PLACES[1]);
    for (at, gap, whole) in [
        (near, 5e-10, false),
        (far, 5e-10, true),
        (far, 4e-9, false),
        (far, 1e-6, false),
    ] {
        for cuts in [[9.75, 9.75 + gap], [9.75 + gap, 9.75]] {
            let [l, r] = drilled(at, cuts, X, doc);
            let body = checked(&l, &r, UNION, doc).body;
            for z in [0.0, 4.0] {
                let want = if whole { 1 } else { 3 };
                assert_eq!(rim(&body, at[2] + z).len(), want, "{at:?} {gap:e} {z}");
            }
        }
    }
}

/// Row PF9750: the rims whose last two pieces pass a whole turn by rounding. A block 10 x 10 x 4 in
/// a turned frame far out, cut across a bore and united again: 11000 mm out with a bore of 0.05, and
/// 880000 mm out with one of 1. Both rims are one edge, one whole turn long, in either order.
#[test]
fn a_far_rim_closes_where_its_pieces_pass_a_turn_by_rounding() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0));
    let y = z.cross(x);
    let mm = Length::from_mm;
    for (at, r, cut) in [
        ([10000.0, -3500.0, 11000.0], 0.05, 8.91),
        ([800000.0, -280000.0, 880000.0], 1.0, 9.75),
    ] {
        let sub = |o: [f64; 3]| {
            let p = pt(at) + x * o[0] + y * o[1] + z * o[2];
            Frame::new(p, z, x).unwrap()
        };
        let drill = made::cylinder(&sub([8.9, 5.0, -1.0]), mm(r), mm(6.0), &doc)
            .unwrap()
            .body;
        let part = |a: f64, b: f64| {
            let block = made::block(&sub([a, 0.0, 0.0]), [b - a, 10.0, 4.0].map(mm), &doc)
                .unwrap()
                .body;
            checked(&block, &drill, SUBTRACT, doc).body
        };
        let (left, right) = (part(0.0, cut), part(cut, 10.0));
        for (a, b) in [(&left, &right), (&right, &left)] {
            let body = checked(a, b, UNION, doc).body;
            let rims: Vec<_> = body
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        interval,
                    } => Some(interval.length()),
                    _ => None,
                })
                .collect();
            assert_eq!(rims.len(), 2, "{at:?}");
            for l in rims {
                assert!((l - std::f64::consts::TAU).abs() <= 1e-15, "{at:?}: {l}");
            }
            let bore = std::f64::consts::PI * r * r * 4.0;
            near(volume(&body), 400.0 - bore, 1e-7);
        }
    }
}

/// A slope negligible on a short edge matters over the whole join.
/// In one case its line passes coincidence but a face cannot write
/// the pcurve. In the other the continuation misses coincidence,
/// while the long line fits both pieces to the rounding of copies.
#[test]
fn the_long_line_joins_a_short_piece_whose_continuation_a_face_refuses() {
    let doc = Document::default();
    for (at, slope) in [(0.0, 3.5e-7), (524_288.0, 8e-7)] {
        let short = cuboid([at - 0.0002, 0.0, 0.0], [at, 10.0, 10.0], doc);
        let short = sloped_front(&short, at, slope, None, doc);
        let long = cuboid([at, 0.0, 0.0], [at + 18.0, 10.0, 10.0], doc);
        for a in [&short, &turned(&short, doc)] {
            for b in [&long, &turned(&long, doc)] {
                for [first, second] in [[a, b], [b, a]] {
                    let d = checked(first, second, UNION, doc);
                    assert_eq!(
                        (
                            d.body.faces().count(),
                            d.body.edges().count(),
                            d.body.vertices().count()
                        ),
                        (6, 12, 8)
                    );
                    near(volume(&d.body), 1800.02, 1e-10);
                }
            }
        }
    }
}
