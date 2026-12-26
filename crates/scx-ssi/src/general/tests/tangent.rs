// Written for solidcorex. Apache-2.0.
//! The pin's tangent curve pass (`tangent_curves::find_tangent_curves`) and its tracer
//! (`tangent_tracer`): a trough resting on a floor along a line inside both, which `intersect`
//! refuses at its valley and `intersect_sampled` traces, in place and turned and in both
//! orders; tangent curves meeting at a node; a saddle on a floor, whose crossing branches meet
//! where it touches; the tracer's contact, probe (in both modes) and tangents.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Sphere, Surface};

use super::super::tangent::tracer::{Contact, Tracer, near_poly, poly_distance, tangents};
use super::super::tangent::{Run, split, trace};
use super::super::{
    Branch, CurveBound, End, Ends, NodeKind, OnSurface, Traced, intersect, intersect_sampled,
};
use super::rims::{Patch, TOL, floor, frames, line, near, patch, place, res};
use super::{frame, mm};
use crate::SsiError;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

/// The trough `z = y^2` over `x, y` in `[-1, 1]`, which rests on the floor `z = 0` along
/// `y = 0` from `x = -1` to `x = 1`.
fn trough(f: &Frame) -> Patch {
    patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [
            line([-1.0, 1.0], i),
            line([-1.0, 1.0], j),
            [1.0, -1.0, 1.0][j],
        ]
    })
}

type Sampled = (Traced, Option<Owed>);

fn both(
    a: &Patch,
    b: &Patch,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Traced, SsiError>, Result<Sampled, SsiError>) {
    let within = res().approx();
    let mut p = Budget::unlimited();
    (
        intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, stop),
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, budget, stop),
    )
}

fn at(b: &Branch, s: f64) -> Point3 {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    let [x, y, z] = b.curve.point(over.evaluate(s), Approach::Above).unwrap();
    Point3::new(x, y, z)
}

/// `p` in `f`'s coordinates.
fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let d = p - f.origin();
    [d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z())]
}

/// One curve from rim to rim along the line the trough rests on, owing nothing (the floor's
/// proved plane is the field side up front, rows PF2068 and PF2114; before, `intersect`
/// refused it as untraced) and
/// the same from the tangent pass alone, owing
/// `TangentTrace`: its
/// samples within its bound of both surfaces (the floor's distance is `|z|`, the trough's at
/// most `|z - y^2|`) and of their images on both pcurves, and within the square root of the
/// tolerance of the line (a contact of order 2 fixes the curve across it only to that).
#[test]
fn a_trough_on_a_floor_is_one_tangent_curve() {
    for f in frames() {
        let (t, fl) = (trough(&f), floor(&f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
        for (pair, k) in [([&t, &fl], 0), ([&fl, &t], 1)] {
            let stop = Stop::new();
            let (proved, sampled) = both(pair[0], pair[1], &mut Budget::unlimited(), &stop);
            // The floor is flat: its proved plane is the field side up front (row PF2114),
            // and the tangent pass on its own gives the same curve to its bound.
            let (traced, owed) = sampled.unwrap();
            assert_eq!(owed, None);
            assert_eq!(proved.as_ref().ok(), Some(&traced));
            let (pass, owed) = trace(
                [&pair[0].0, &pair[1].0],
                [&pair[0].1, &pair[1].1],
                ACC,
                res(),
                Proofs::Prove,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .unwrap();
            assert_eq!(owed, Owed::TangentTrace);
            for traced in [traced, pass] {
                assert!(traced.nodes.is_empty() && traced.touches.is_empty());
                assert!(traced.coincident.is_empty());
                let [b] = traced.branches.as_slice() else {
                    panic!("{traced:?}");
                };
                let Ends::Open { start, end } = b.ends else {
                    panic!("{:?}", b.ends);
                };
                assert!(
                    matches!((start, end), (End::Rim(_), End::Rim(_))),
                    "{:?}",
                    b.ends
                );
                let [p, q] = [place(&f, [-1.0, 0.0, 0.0]), place(&f, [1.0, 0.0, 0.0])];
                let (s, e) = (at(b, 0.0), at(b, 1.0));
                assert!(
                    near(s, p, TOL) && near(e, q, TOL) || near(s, q, TOL) && near(e, p, TOL),
                    "{s:?} {e:?}"
                );
                let bound = b.certificate.curve.to_surfaces().mm();
                let (lo, hi) = b.curve.knot_vector().ends();
                let over = Extent1d::new(lo, hi).unwrap();
                for i in 0..=256 {
                    let s = f64::from(i) / 256.0;
                    let c = at(b, s);
                    let [_, y, z] = local(&f, c);
                    assert!(z.abs() <= bound + 1e-12, "{s} {z}");
                    assert!((z - y * y).abs() <= bound + 1e-12, "{s} {y} {z}");
                    assert!(y.abs() <= TOL.sqrt(), "{s} {y}");
                    for (side, patch) in pair.iter().enumerate() {
                        let OnSurface::Within(reach) = b.certificate.on_surface[side] else {
                            panic!("{b:?}");
                        };
                        let img = patch.0.point(b.pcurves[side].point(over.evaluate(s)));
                        assert!((img - c).length() <= reach.mm() + 1e-12, "{k} {side} {s}");
                    }
                }
            }
        }
    }
}

/// The pin's `the_tangent_curve_pass_stops_when_cancelled`: the pass is charged to the call's
/// budget, one unit short ends it, and a set stop ends it.
#[test]
fn the_tangent_pass_stops_with_the_budget_and_the_stop() {
    let f = &frames()[1];
    let (t, fl) = (trough(f), floor(f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
    let stop = Stop::new();
    let mut spent = Budget::unlimited();
    both(&t, &fl, &mut spent, &stop).1.unwrap();
    both(&t, &fl, &mut Budget::new(spent.used()), &stop)
        .1
        .unwrap();
    let out = both(&t, &fl, &mut Budget::new(spent.used() - 1), &stop).1;
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    stop.set();
    let out = both(&t, &fl, &mut Budget::unlimited(), &stop).1;
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// The pin's `sphere_on_plane_is_a_touching_point`: a sphere of radius 3 resting on the plane
/// `z = -3` touches it at its south pole only. The contact is found from near the pole, and no
/// direction goes on from it.
#[test]
fn a_sphere_on_a_plane_is_a_touching_point() {
    let s = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let p = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, -3.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let e = [
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
    ];
    let mut tr = Tracer::new([&s, &p], e, 1e-6, 6.0);
    tr.sign = -1.0;
    let c = tr.solve_free([0.1, 0.02, 0.3, 0.2]).unwrap();
    assert!(
        (c.p - Point3::new(0.0, 0.0, -3.0)).length() < 1e-6,
        "{:?}",
        c.p
    );
    assert_eq!(tr.probe(&c), Some(Vec::new()));
}

/// The pin's `tangent_tangents_of_three_points`: the parabola tangent at the middle of three
/// points, the parameter differences, and the near test.
#[test]
fn the_tangents_of_three_points() {
    let pt = |x: f64, y: f64| Contact {
        x: [x, y, x, y],
        p: Point3::new(x, y, 0.0),
        n: [Vec3::new(0.0, 0.0, 1.0); 2],
        gap: 0.0,
    };
    let c = [pt(0.0, 0.0), pt(1.0, 1.0), pt(2.0, 0.0)];
    let (tan, fd) = tangents(&c, false).unwrap();
    assert!((tan[1] - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12);
    assert_eq!(fd.len(), 3);
    assert!(near_poly(Point3::new(0.5, 0.5, 0.0), &c, 1e-9));
}

/// The surface `z = x^2 y^2` over `x, y` in `[-1, 1]`, which rests on the floor `z = 0` along
/// both axes: two tangent curves crossing at the origin, where the contact is of order 4.
fn crossed_troughs(f: &Frame) -> Patch {
    let c = [1.0, -1.0, 1.0];
    patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [line([-1.0, 1.0], i), line([-1.0, 1.0], j), c[i] * c[j]]
    })
}

/// Tangent branches meeting at a contact of order 4: `intersect` refuses where a survey cut
/// runs through the origin (a flat valley in place, an undecided pair turned), and answers
/// elsewhere; the pass answers a tangent node at the origin with four branches from it to the
/// rims along the axes, within their bounds of both surfaces.
#[test]
fn crossed_troughs_on_a_floor_meet_at_a_tangent_node() {
    for f in frames() {
        let (t, fl) = (
            crossed_troughs(&f),
            floor(&f, [-2.0, 2.0], [-2.0, 2.0], 0.0),
        );
        for pair in [[&t, &fl], [&fl, &t]] {
            let (proved, sampled) = both(pair[0], pair[1], &mut Budget::unlimited(), &Stop::new());
            let (traced, owed) = sampled.unwrap();
            // The proved path answers where no survey cut runs through the node (row PF961),
            // owing nothing; where it refuses, the tangent pass answers, owing its trace.
            let want_owed = if proved.is_ok() {
                None
            } else {
                Some(Owed::TangentTrace)
            };
            assert_eq!(owed, want_owed, "{proved:?}");
            let [node] = traced.nodes.as_slice() else {
                panic!("{:?}", traced.nodes);
            };
            assert_eq!(node.kind, NodeKind::Tangent);
            assert!(
                near(node.point, place(&f, [0.0; 3]), TOL),
                "{:?}",
                node.point
            );
            assert!(traced.touches.is_empty() && traced.coincident.is_empty());
            assert_eq!(traced.branches.len(), 4);
            let mut tips: Vec<[f64; 3]> = Vec::new();
            for b in &traced.branches {
                let Ends::Open { start, end } = b.ends else {
                    panic!("{:?}", b.ends);
                };
                let (at_node, tip) = match (start, end) {
                    (End::Node(0), End::Rim(_)) => (at(b, 0.0), at(b, 1.0)),
                    (End::Rim(_), End::Node(0)) => (at(b, 1.0), at(b, 0.0)),
                    e => panic!("{e:?}"),
                };
                assert_eq!(at_node, node.point);
                tips.push(local(&f, tip).map(f64::round));
                let bound = b.certificate.curve.to_surfaces().mm();
                for i in 0..=64 {
                    let [x, y, z] = local(&f, at(b, f64::from(i) / 64.0));
                    assert!(z.abs() <= bound + 1e-12, "{z}");
                    assert!((z - x * x * y * y).abs() <= bound + 1e-12, "{x} {y} {z}");
                    assert!(x.abs().min(y.abs()) <= TOL.sqrt(), "{x} {y}");
                }
            }
            tips.sort_by(|p, q| p.partial_cmp(q).unwrap());
            let want = [
                [-1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ];
            assert_eq!(tips.as_slice(), want.as_slice());
        }
    }
}

fn contact(x: f64, y: f64) -> Contact {
    Contact {
        x: [x, y, x, y],
        p: Point3::new(x, y, 0.0),
        n: [Vec3::new(0.0, 0.0, 1.0); 2],
        gap: 0.0,
    }
}

fn run(pts: Vec<Contact>, closed: bool) -> Run {
    Run {
        pts,
        closed,
        sign: 1.0,
        cross: false,
        ends: [None; 2],
    }
}

/// A run through a node is two, each ending at it; one away from it is kept; a closed run
/// through it opens there, from the node round to it.
#[test]
fn a_run_through_a_node_is_split_there() {
    let n = contact(0.0, 0.0);
    let line: Vec<Contact> = (-4..=4)
        .map(|i| contact(f64::from(i) * 0.25, 0.0))
        .collect();
    let parts = split(run(line, false), 3, &n, 0.1);
    assert_eq!(parts.len(), 2);
    assert_eq!(parts[0].ends, [None, Some(3)]);
    assert_eq!(parts[1].ends, [Some(3), None]);
    assert_eq!(parts[0].pts.last().unwrap().p, n.p);
    assert_eq!(parts[1].pts[0].p, n.p);
    assert_eq!(parts[0].pts.len() + parts[1].pts.len(), 10);

    let away: Vec<Contact> = (0..4).map(|i| contact(f64::from(i), 1.0)).collect();
    let kept = split(run(away.clone(), false), 0, &n, 0.1);
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].pts, away);

    let ring: Vec<Contact> = (0..12)
        .map(|i| {
            let t = f64::from(i) * core::f64::consts::TAU / 12.0;
            {
                let (sin, cos) = fmath::sin_cos(t);
                contact(cos - 1.0, sin)
            }
        })
        .collect();
    let opened = split(run(ring, true), 0, &n, 0.1);
    let [o] = opened.as_slice() else {
        panic!("{}", opened.len());
    };
    assert!(!o.closed);
    assert_eq!(o.ends, [Some(0); 2]);
    assert_eq!((o.pts[0].p, o.pts.last().unwrap().p), (n.p, n.p));
    assert_eq!(o.pts.len(), 13);
}

/// The pin's `tangent_tangents_of_three_points`, its polyline distance part.
#[test]
fn the_polyline_distance_of_three_points() {
    let c = [contact(0.0, 0.0), contact(1.0, 1.0), contact(2.0, 0.0)];
    let (d, seg, _) = poly_distance(Point3::new(1.5, 0.5, 0.0), &c).unwrap();
    assert!(d < 1e-12 && seg == 1);
}

/// The saddle `z = xy + lift` over `x, y` in `[-1, 1]`.
fn saddle(f: &Frame, lift: f64) -> Patch {
    let c = [-1.0, 0.0, 1.0];
    patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [
            line([-1.0, 1.0], i),
            line([-1.0, 1.0], j),
            c[i] * c[j] + lift,
        ]
    })
}

/// The exact saddle `z = xy` touches the floor `z = 0` at the origin and crosses it along both
/// axes: `intersect` refuses where a survey cut runs through the origin (the march stalls
/// there in place, an undecided pair turned), and answers elsewhere. Where it refuses, the
/// floor's proved plane answers first, as for the troughs, owing nothing (row PF2068): the
/// field path splits the proved saddle squares at the origin on to its node squares (row
/// PF1938; before it, squares whose sides had reached the floor but whose diagonals had not
/// stopped there, and the tangent pass answered, owing `TangentTrace`). Either way a crossing
/// node, with four crossing branches from it to the rims along the axes, each certified to
/// the intersection and sampled within its bound of both surfaces.
#[test]
fn an_exact_saddle_on_a_floor_meets_it_at_a_crossing_node() {
    for f in frames() {
        let (s, fl) = (saddle(&f, 0.0), floor(&f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
        for pair in [[&s, &fl], [&fl, &s]] {
            let (proved, sampled) = both(pair[0], pair[1], &mut Budget::unlimited(), &Stop::new());
            let (traced, owed) = sampled.unwrap();
            // As the troughs: the proved path may answer, owing nothing (row PF961).
            // Either way nothing is owed: the floor's plane is proved (row PF2068).
            assert_eq!(owed, None, "{proved:?}");
            let [node] = traced.nodes.as_slice() else {
                panic!("{:?}", traced.nodes);
            };
            assert_eq!(node.kind, NodeKind::Crossing);
            assert!(node.kind.meets());
            assert!(
                near(node.point, place(&f, [0.0; 3]), TOL),
                "{:?}",
                node.point
            );
            assert!(traced.touches.is_empty() && traced.coincident.is_empty());
            assert_eq!(traced.branches.len(), 4, "{:?}", traced.branches);
            let mut tips: Vec<[f64; 3]> = Vec::new();
            for b in &traced.branches {
                assert!(
                    matches!(b.certificate.curve, CurveBound::ToIntersection(_)),
                    "{:?}",
                    b.certificate
                );
                let Ends::Open { start, end } = b.ends else {
                    panic!("{:?}", b.ends);
                };
                let (at_node, tip) = match (start, end) {
                    (End::Node(0), End::Rim(_)) => (at(b, 0.0), at(b, 1.0)),
                    (End::Rim(_), End::Node(0)) => (at(b, 1.0), at(b, 0.0)),
                    e => panic!("{e:?}"),
                };
                assert_eq!(at_node, node.point);
                tips.push(local(&f, tip).map(f64::round));
                let bound = b.certificate.curve.to_surfaces().mm();
                for i in 0..=64 {
                    let [x, y, z] = local(&f, at(b, f64::from(i) / 64.0));
                    assert!(z.abs() <= bound + 1e-12, "{z}");
                    assert!((z - x * y).abs() <= bound + 1e-12, "{x} {y} {z}");
                    assert!(x.abs().min(y.abs()) <= TOL.sqrt(), "{x} {y}");
                }
            }
            tips.sort_by(|p, q| p.partial_cmp(q).unwrap());
            let want = [
                [-1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ];
            assert_eq!(tips.as_slice(), want.as_slice());
        }
    }
}

/// The crossing probe at the contact the crossing mode solves from the middle of `a` and `b`
/// (tolerance `1e-6`, model size 2).
fn crossing_probe(a: &Patch, b: &Patch) -> Option<Vec<Vec3>> {
    let tr = Tracer::new([&a.0, &b.0], [a.1, b.1], TOL, 2.0).crossing();
    let ([p, q], [r, s]) = ([a.1.mid().x, a.1.mid().y], [b.1.mid().x, b.1.mid().y]);
    let c = tr.solve_free([p, q, r, s]).unwrap();
    tr.probe(&c)
}

/// The pin's `the_probe_continues_only_where_the_surfaces_meet`: two parallel floors `1e-9`
/// apart, within the tolerance but not meeting, give the crossing probe no direction; a patch
/// crossing a floor at `1e-3` radians along `x = 0` gives it the two directions of the line
/// they cross on, at the origin and `1e6` from it.
#[test]
fn the_crossing_probe_goes_on_only_where_the_surfaces_meet() {
    let f = &frames()[0];
    let (lo, hi) = (
        floor(f, [-1.0, 1.0], [-1.0, 1.0], 0.0),
        floor(f, [-1.0, 1.0], [-1.0, 1.0], 1e-9),
    );
    assert_eq!(crossing_probe(&lo, &hi), Some(Vec::new()));
    for c in [0.0, 1e6] {
        let g = frame([c, c, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let flat = floor(&g, [-1.0, 1.0], [-1.0, 1.0], 0.0);
        let tilted = patch(&g, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
            let x = line([-1.0, 1.0], i);
            [x, line([-1.0, 1.0], j), 1e-3 * x]
        });
        let dirs = crossing_probe(&flat, &tilted).unwrap();
        let [d, e] = dirs.as_slice() else {
            panic!("at {c}: {dirs:?}");
        };
        assert!(
            d.y.abs() > 1.0 - 1e-6 && e.y.abs() > 1.0 - 1e-6,
            "at {c}: {dirs:?}"
        );
        assert!(d.y * e.y < 0.0, "at {c}: {dirs:?}");
    }
}

/// The pin's `a_contact_where_the_surfaces_do_not_meet_is_no_node`: `z = xy + 1e-9` comes
/// within `1e-9` of the floor at the origin, inside the tolerance, with parallel normals, and
/// crosses it along the hyperbola `xy = -1e-9`. The contact solved there is within the
/// tolerance, but the surfaces do not meet at it, so it is no crossing node; the exact saddle's
/// is.
#[test]
fn a_contact_where_the_surfaces_do_not_meet_is_no_crossing_node() {
    let f = &frames()[0];
    let (s, fl) = (saddle(f, 1e-9), floor(f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
    let tr = Tracer::new([&s.0, &fl.0], [s.1, fl.1], TOL, 2.0);
    let c = tr.solve_free([0.01, -0.02, 0.03, 0.01]).unwrap();
    assert!(c.gap > 0.5e-9 && c.gap < TOL, "{}", c.gap);
    assert!(c.p.to_vec().length() < 1e-6, "{:?}", c.p);
    assert_eq!(tr.meets(&c.x), Some(false));
    // The exact saddle meets the floor there.
    let exact = saddle(f, 0.0);
    let tr = Tracer::new([&exact.0, &fl.0], [exact.1, fl.1], TOL, 2.0);
    let e = tr.solve_free([0.01, -0.02, 0.03, 0.01]).unwrap();
    assert_eq!(tr.meets(&e.x), Some(true));
}

/// The strip `z = -xy/100` over `x` in `[-50, 50]` and `y` in `[-1, 1]`, turned `turn`
/// degrees about `z`.
fn twisted_strip(f: &Frame, turn: f64) -> Patch {
    let (s, c) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
    let k = [-1.0, 0.0, 1.0];
    patch(f, [-50.0, 50.0], [-1.0, 1.0], |i, j| {
        let (x, y) = (50.0 * k[i], k[j]);
        [c * x - s * y, s * x + c * y, -x * y / 100.0]
    })
}

/// The pin's branch point split (#19957, #24307, rows PF72 and PF90, `singular_splits`): two
/// twisted strips, the ends of a thickened ruled loft and of its copy turned -60 degrees (the
/// pin's case; and at other angles), touch at the origin with the normal `z` and cross along
/// the lines at `45 + turn / 2` and `135 + turn / 2` degrees through it (15 and 105).
/// The pin traced the line at 15 degrees passing the origin a little off it and then split it
/// where the normals' sine is least, moving both pieces' ends to the point. Here the point is
/// proved a crossing node and the march answers from it, owing nothing (before PF6453 the first
/// step from the node, 5 long, ran past the strips' sides 1 away and stalled there, and the tangent
/// pass's crossing mode answered, owed): four branches, each
/// ending at the one crossing node at the origin, along the two lines, their pcurves inside
/// both strips' extents (#24416: the pin's move onto the point keeps them there; here nothing
/// moves).
#[test]
fn twisted_strips_cross_at_a_branch_point_their_curves_end_at() {
    for (f, turn) in frames()
        .into_iter()
        .flat_map(|f| [-60.0, -20.0, -90.0, -150.0].map(|t| (f, t)))
    {
        let (a, b) = (twisted_strip(&f, 0.0), twisted_strip(&f, turn));
        for pair in [[&a, &b], [&b, &a]] {
            let (_, sampled) = both(pair[0], pair[1], &mut Budget::unlimited(), &Stop::new());
            let (traced, owed) = sampled.unwrap();
            assert_eq!(owed, None);
            let [node] = traced.nodes.as_slice() else {
                panic!("{:?}", traced.nodes);
            };
            assert_eq!(node.kind, NodeKind::Crossing);
            assert!(
                near(node.point, place(&f, [0.0; 3]), TOL),
                "{:?}",
                node.point
            );
            assert_eq!(traced.branches.len(), 4, "{:?}", traced.branches);
            let mut angles = Vec::new();
            for b in &traced.branches {
                let Ends::Open { start, end } = b.ends else {
                    panic!("{:?}", b.ends);
                };
                let (at_node, tip) = match (start, end) {
                    (End::Node(0), End::Rim(_)) => (at(b, 0.0), at(b, 1.0)),
                    (End::Rim(_), End::Node(0)) => (at(b, 1.0), at(b, 0.0)),
                    e => panic!("{e:?}"),
                };
                assert_eq!(at_node, node.point);
                let (lo, hi) = b.curve.knot_vector().ends();
                let over = Extent1d::new(lo, hi).unwrap();
                for k in 0..2 {
                    for i in 0..=64 {
                        let uv = b.pcurves[k].point(over.evaluate(f64::from(i) / 64.0));
                        assert!(pair[k].1.contains_point(uv, 0.0), "{turn} {uv:?}");
                    }
                }
                let [x, y, _] = local(&f, tip);
                // Less half the turn, so that none lies where the angles start again.
                angles.push((fmath::atan2(y, x).to_degrees() - turn / 2.0).rem_euclid(360.0));
            }
            angles.sort_by(f64::total_cmp);
            for (got, want) in angles.iter().zip([45.0, 135.0, 225.0, 315.0]) {
                assert!((got - want).abs() < 1e-3, "{turn} {angles:?}");
            }
        }
    }
}

/// Row PF2110: the exact saddle against an analytic floor, in either order. The field path
/// refuses at the origin, where a survey cut runs through it; the touch-end step proves the
/// node a crossing and the march arrives at it from the four axes. Every arrival ends on that
/// proved node: one crossing node, not a second made a rounding from it (in the turned frame
/// the march made one 1e-15 from the proved node, as two nodes).
#[test]
fn the_march_ends_at_a_proved_crossing_node_without_making_another() {
    for f in frames() {
        let s = saddle(&f, 0.0);
        let fl = (
            Surface::Plane(Plane::new(f)),
            Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap(),
        );
        for pair in [[&s, &fl], [&fl, &s]] {
            let t = intersect(
                &pair[0].0,
                &pair[0].1,
                &pair[1].0,
                &pair[1].1,
                ACC,
                res(),
                res().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            // The saddle's node is not read on a remade field within its band (PF2450).
            assert_eq!(t.owed, None);
            let [node] = t.nodes.as_slice() else {
                panic!("{:?}", t.nodes);
            };
            assert_eq!(node.kind, NodeKind::Crossing);
            assert!(near(node.point, place(&f, [0.0; 3]), TOL), "{node:?}");
            assert_eq!(t.branches.len(), 4, "{:?}", t.branches);
            for b in &t.branches {
                let Ends::Open { start, end } = b.ends else {
                    panic!("{:?}", b.ends);
                };
                assert!(
                    matches!(
                        (start, end),
                        (End::Node(0), End::Rim(_)) | (End::Rim(_), End::Node(0))
                    ),
                    "{:?}",
                    b.ends
                );
            }
        }
    }
}

/// Row `PF8464`: a net of period `3/8 + 2e` climbs 1 in `2^-30` up to its knot `1/4 + e`, whose line on turn -3
/// is written `3e` below where it stands: the surface there is still on the climb, `3 / 2^24` under
/// the top. A plane at that height meets it at the line; one `2^-20` under the top does not.
#[test]
fn a_point_on_a_line_that_rounds_meets_the_plane_through_it() {
    let e = 0.25 * f64::EPSILON;
    let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
    let u = vec![0.0, 0.0, k - fmath::powi(2.0, -30), k, 0.3125, p, p];
    let z = [0.0, 0.0, 1.0, 1.0, 0.0];
    let points = z.iter().flat_map(|&z| [[0.0, 0.0, z], [0.0, 1.0, z]]);
    let n = scx_nurbs_surface::NurbsSurface::new(
        scx_nurbs::KnotVector::new(1, u).unwrap(),
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(5, 2, points.collect()).unwrap(),
        None,
    )
    .unwrap()
    .with_period(scx_nurbs_surface::ParamAxis::U)
    .unwrap();
    let s = Surface::Nurbs(std::sync::Arc::new(n));
    let line = k + -3.0 * p;
    let at = s.point(Point2::new(line, 0.4));
    assert!(
        (1.0 - at.z - 3.0 * fmath::powi(2.0, -24)).abs() < 1e-12,
        "{}",
        at.z
    );
    let e = Extent2d::from_bounds(-2.0, 0.0, 2.0, 1.0).unwrap();
    let meets = |z: f64| {
        let f = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let plane = Surface::Plane(Plane::new(f.unwrap()));
        Tracer::new([&s, &plane], [e, e], TOL, 2.0).meets(&[line, 0.4, 0.0, 0.4])
    };
    assert_eq!(meets(at.z), Some(true));
    assert_eq!(meets(1.0 - fmath::powi(2.0, -20)), Some(false));
}
