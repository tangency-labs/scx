// Written for solidcorex. Apache-2.0.
//! Rows SM7 and SM8 against the SM0 truths: the march for NURBS against NURBS. Every branch
//! lies on the truth curves and covers them, its certificate holds at samples, crossings
//! meet at their nodes, and the answer is the same bits every run, under any budget that
//! suffices and with the operands swapped; the budget and the stop end it.
//!
//! In a debug build the tests take the cases whose survey is quick (not the spheres', about a
//! minute unoptimised): the accuracy test a tiny loop and two cylinders at the fine
//! coincidence, the bits test the first three cases. Release builds take them all.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_ssi::general::{End, Ends, NodeKind, OnSurface, Traced, intersect};
use scx_surface::{Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::ssi_truth::{self as truth, Truth};

/// How far a branch may lie from the truth, and the truth from a branch's samples: the
/// coincidence (`2e-9` here) with room for the rounding of the NURBS images.
const ON: f64 = 1e-8;

/// The most a pcurve's certificate may claim: the span bounds' sum of the ends' and the
/// interpolation's terms, a few coincidences.
const BOUND: f64 = 1e-8;

/// The most a branch ending at a crossing node may claim to the intersection: beside the
/// node the Krawczyk test fails (the normals agree there), and the spans are bounded by
/// their distance to the node plus its own (row `SM8`, "beside a node").
const NODE_BOUND: f64 = 1e-6;

/// Samples per span of the answer's curves: enough that their chords' sag is within [`ON`]
/// at the fine coincidence's spans.
const PER_SPAN: usize = 128;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc(tol: f64) -> [Accuracy; 2] {
    let a = Accuracy::new(mm(tol)).unwrap();
    [a, a]
}

/// The coincidence of the accuracy test. The others need no more than [`COARSE`]: the
/// march's vertex count goes as `1/sqrt(tol)`, and they run it many times.
const FINE: f64 = 1e-9;
const COARSE: f64 = 1e-6;

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn ex(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A tilted frame axis, so no pole or seam of a sphere's uv lies on a symmetry of the case.
const TILT: [f64; 3] = [0.3, -0.4, 0.866_025_403_784_438_6];

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(frame(c, TILT, [0.0, 0.908, 0.419]), mm(r), Sense::Forward).unwrap();
    (Surface::Sphere(s), ex(0.0, 0.0, 1.0, 1.0))
}

struct Case {
    name: &'static str,
    a: (Surface, Extent2d),
    b: (Surface, Extent2d),
    truth: Truth,
}

/// A plane at height `3 - delta` through a sphere of radius 3: a loop of radius
/// `sqrt(delta (6 - delta))`.
fn tiny_loop(delta: f64) -> Case {
    let h = 3.0 - delta;
    let p = Plane::new(frame([0.1, 0.2, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    Case {
        name: "tiny_loop",
        a: sphere([0.0; 3], 3.0),
        b: (Surface::Plane(p), ex(-5.0, -5.0, 5.0, 5.0)),
        truth: truth::tiny_loop(3.0, delta).unwrap(),
    }
}

/// Two spheres crossing in a circle.
fn spheres() -> Case {
    let (c1, c2) = ([0.0; 3], [1.2, 0.7, -0.5]);
    Case {
        name: "sphere_sphere",
        a: sphere(c1, 2.0),
        b: sphere(c2, 1.5),
        truth: truth::sphere_sphere(c1, 2.0, c2, 1.5).unwrap(),
    }
}

/// Two perpendicular cylinders, radii `r` (axis z) and `big` (axis x, offset `e` in y):
/// two loops, a figure eight, one loop or the Steinmetz pair (`truth::cylinders_perpendicular`).
fn cylinders(r: f64, big: f64, e: f64) -> Case {
    let a = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.955, 0.296, 0.0]),
        mm(r),
        Sense::Forward,
    )
    .unwrap();
    let b = Cylinder::new(
        frame([0.0, e, 0.0], [1.0, 0.0, 0.0], [0.0, 0.389, 0.921]),
        mm(big),
        Sense::Forward,
    )
    .unwrap();
    Case {
        name: "cylinders_perpendicular",
        // Extents off the symmetric heights: an edge of a piece tangent to the other surface
        // (the Steinmetz case's z = r circle) is a double root its seed solve refuses.
        a: (Surface::Cylinder(a), ex(0.0, -2.9, TAU * r, 3.3)),
        b: (Surface::Cylinder(b), ex(0.0, -3.1, TAU * big, 2.7)),
        truth: truth::cylinders_perpendicular(r, big, e).unwrap(),
    }
}

/// The case's surfaces as NURBS: where a side has an implicit form, `intersect` takes the
/// field path (row `SM6a`), so the survey's answer is seen on NURBS against NURBS.
fn as_nurbs(c: &Case) -> [(Surface, Extent2d); 2] {
    [&c.a, &c.b].map(|(s, e)| (Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap())), *e))
}

fn run(
    pair: &[(Surface, Extent2d); 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let [(a, ae), (b, be)] = pair;
    let [p, q] = acc(tol);
    let zone = scx_num::units::coincident(res(), p, q);
    intersect(a, ae, b, be, [p, q], res(), zone, budget, stop)
}

/// `per` parameters in each span of `knots`, and the last.
fn params(knots: &[f64], per: usize) -> Vec<f64> {
    let mut ks = knots.to_vec();
    ks.dedup();
    let mut out = Vec::new();
    for w in ks.windows(2) {
        for i in 0..per {
            out.push(w[0] + (w[1] - w[0]) * (i as f64) / (per as f64));
        }
    }
    out.extend(ks.last());
    out
}

fn samples(c: &scx_nurbs::NurbsCurve<3>, per: usize) -> Vec<[f64; 3]> {
    params(c.knots(), per)
        .into_iter()
        .map(|t| c.point(t, scx_nurbs::Approach::Above).unwrap())
        .collect()
}

fn polylines(t: &Traced) -> Vec<Vec<[f64; 3]>> {
    t.branches
        .iter()
        .map(|b| samples(&b.curve, PER_SPAN))
        .collect()
}

fn cases() -> Vec<Case> {
    vec![
        tiny_loop(0.5),
        tiny_loop(1e-3),
        spheres(),
        cylinders(1.0, 2.0, 0.3),
        cylinders(1.0, 2.0, 1.6),
        cylinders(1.5, 1.5, 0.0),
    ]
}

/// The answer's bits: every branch's points, knots, pcurves and ends, and the nodes.
fn bits(t: &Traced) -> Vec<u64> {
    let mut out = Vec::new();
    for b in &t.branches {
        out.extend(b.curve.points().iter().flatten().map(|x| x.to_bits()));
        out.extend(b.curve.knots().iter().map(|x| x.to_bits()));
        for p in &b.pcurves {
            let Curve2::Nurbs(n) = p else { panic!("{p:?}") };
            out.extend(n.points().iter().flatten().map(|x| x.to_bits()));
        }
        out.push(match b.ends {
            Ends::Closed => 0,
            Ends::Open { start, end } => {
                let e = |x: End| match x {
                    End::Rim(r) => 1 + r as u64,
                    End::Node(n) => 100 + n as u64,
                };
                e(start) * 1000 + e(end)
            }
        });
        out.push(b.certificate.curve.to_surfaces().mm().to_bits());
    }
    for n in &t.nodes {
        out.extend([n.point.x, n.point.y, n.point.z].map(f64::to_bits));
    }
    out
}

#[test]
fn every_branch_is_on_the_truth_and_covers_it() {
    // Debug builds take the cases whose survey is quick; the spheres' takes about a minute.
    let cs = if cfg!(debug_assertions) {
        vec![tiny_loop(1e-3), cylinders(1.0, 2.0, 0.3)]
    } else {
        cases()
    };
    for c in cs {
        let t = run(&as_nurbs(&c), FINE, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{}: {e:?}", c.name));
        assert!(!t.branches.is_empty(), "{}", c.name);
        let h = c.truth.hausdorff(&polylines(&t), 720);
        assert!(h.to_truth <= ON && h.from_truth <= ON, "{}: {h:?}", c.name);
        for b in &t.branches {
            // Each pcurve maps onto its surface's points of the branch.
            let [(a, _), (s, _)] = &as_nurbs(&c);
            for (k, (surf, p)) in [a, s].into_iter().zip(&b.pcurves).enumerate() {
                let Curve2::Nurbs(n) = p else { panic!() };
                assert_eq!(n.knots(), b.curve.knots(), "{}", c.name);
                let OnSurface::Within(bound) = b.certificate.on_surface[k] else {
                    panic!()
                };
                assert!(bound.mm() <= BOUND, "{}: {bound:?}", c.name);
                for t in params(n.knots(), 16) {
                    let uv = n.point(t, scx_nurbs::Approach::Above).unwrap();
                    let q = b.curve.point(t, scx_nurbs::Approach::Above).unwrap();
                    let x = surf.point(scx_num::vector2d::Point2::new(uv[0], uv[1]));
                    let d = (x - Point3::new(q[0], q[1], q[2])).length();
                    assert!(d <= bound.mm(), "{}: {d} {bound:?}", c.name);
                }
            }
            let claim = b.certificate.curve.to_surfaces().mm();
            let at_node = matches!(
                b.ends,
                Ends::Open { start: End::Node(i), .. } | Ends::Open { end: End::Node(i), .. }
                    if t.nodes[i].kind == NodeKind::Crossing
            );
            let most = if at_node { NODE_BOUND } else { ON };
            assert!(claim <= most, "{}: {claim}", c.name);
        }
    }
}

#[test]
fn each_closed_curve_is_one_branch() {
    // The tiny loops and the cylinders' two loops lie inside the extents with no seam on
    // them: closed branches, one per truth loop (or, for `tiny_loop(0.5)`, which crosses the
    // sphere patch's seam, one branch from one seam rim to the other at one point). The spheres' circle crosses the seam of
    // the first sphere's uv once: one branch from the seam node back to it.
    let mut cs = vec![tiny_loop(0.5), tiny_loop(1e-3), cylinders(1.0, 2.0, 0.3)];
    // The spheres' survey takes about a minute in a debug build; seam nodes are met there
    // by `seeds_where_a_coordinate_turns_are_met` too.
    if !cfg!(debug_assertions) {
        cs.push(spheres());
    }
    for c in cs {
        let t = run(
            &as_nurbs(&c),
            COARSE,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(t.branches.len(), c.truth.loops(), "{}: {t:?}", c.name);
        for b in &t.branches {
            match b.ends {
                Ends::Closed => {}
                Ends::Open {
                    start: End::Node(i),
                    end: End::Node(j),
                } if i == j => {
                    assert_eq!(t.nodes[i].kind, NodeKind::Seam, "{}", c.name);
                }
                // The field path over a planar side (row PF2114) cuts a loop where it crosses
                // a closed patch's seam, as on any periodic net: both ends on the rim at one
                // point, the patch's two seam rims (ruled 12-09, the analytic nets' form).
                Ends::Open {
                    start: End::Rim(_),
                    end: End::Rim(_),
                } => {
                    let pts = b.curve.points();
                    let (p, q) = (pts[0], pts[pts.len() - 1]);
                    let gap = hypot(hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2]);
                    assert!(gap <= ON, "{}: ends {gap} apart", c.name);
                    let seam = b.pcurves.iter().any(|pc| {
                        let Curve2::Nurbs(n) = pc else { return false };
                        let uv = n.points();
                        let (a, z) = (uv[0], uv[uv.len() - 1]);
                        let across =
                            |k: usize| (a[k] == 0.0 && z[k] == 1.0) || (a[k] == 1.0 && z[k] == 0.0);
                        across(0) || across(1)
                    });
                    assert!(seam, "{}: not on the seam rims", c.name);
                }
                e @ Ends::Open { .. } => panic!("{}: {e:?}", c.name),
            }
        }
    }
}

#[test]
fn seeds_where_a_coordinate_turns_are_met() {
    // A torus (radii 3 and 1, axis z) and the plane at height `z`: two circles about the
    // axis, of radii `3 +/- sqrt(1 - z^2)`, each the image of a `v` line. The survey's seeds
    // on the torus's piece edges include those where the plane's `x` along a circle turns
    // (the circles' least and greatest `x`); there the chord's two ends lie on one side of
    // the seed's coordinate by the chord's sag, which at these coincidences passes the uv
    // box's own margin. Each such seed must be met by the march that passes it, so each
    // circle is traced once (a seed missed there is marched again, met as used: `Stalled`).
    // Debug builds take two of the heights.
    let zs: &[f64] = if cfg!(debug_assertions) {
        &[0.5, -0.4]
    } else {
        &[0.5, 0.7, -0.4]
    };
    for &z in zs {
        let t = Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let p = Plane::new(frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
        let pair = [
            (Surface::Torus(t), ex(0.0, 0.0, 1.0, 1.0)),
            (Surface::Plane(p), ex(-5.0, -5.0, 5.0, 5.0)),
        ]
        .map(|(s, e)| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e));
        let [(a, ae), (b, be)] = &pair;
        let off = (1.0 - z * z).sqrt();
        for tol in [1e-5, 1e-6, 1e-7] {
            let acc = Accuracy::new(mm(tol)).unwrap();
            let t = intersect(
                a,
                ae,
                b,
                be,
                [acc, acc],
                res(),
                scx_num::units::coincident(res(), acc, acc),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{z} {tol}: {e:?}"));
            let mut radii = Vec::new();
            for br in &t.branches {
                let closed = match br.ends {
                    Ends::Closed => true,
                    Ends::Open { start, end } => start == end,
                };
                assert!(closed, "{z} {tol}: {:?}", br.ends);
                let q = samples(&br.curve, 8);
                let r0 = hypot(q[0][0], q[0][1]);
                let big = if r0 > 3.0 { 3.0 + off } else { 3.0 - off };
                for q in q {
                    let d = hypot(hypot(q[0], q[1]) - big, q[2] - z);
                    assert!(d <= tol, "{z} {tol}: {d}");
                }
                radii.push(big);
            }
            radii.sort_by(f64::total_cmp);
            assert_eq!(radii, [3.0 - off, 3.0 + off], "{z} {tol}");
        }
    }
}

/// The bilinear patch on four corners, `[u][v]`.
fn bilinear(p: [[[f64; 3]; 2]; 2]) -> (Surface, Extent2d) {
    bilinear_over(1.0, 1.0, p)
}

/// [`bilinear`] over `0..u` by `0..v`.
fn bilinear_over(u: f64, v: f64, p: [[[f64; 3]; 2]; 2]) -> (Surface, Extent2d) {
    let knots = |x: f64| scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, x, x]).unwrap();
    let net = scx_nurbs_surface::Net::new(2, 2, p.concat()).unwrap();
    let s = scx_nurbs_surface::NurbsSurface::new(knots(u), knots(v), net, None).unwrap();
    (Surface::Nurbs(Arc::new(s)), ex(0.0, 0.0, u, v))
}

/// The length of each branch of two patches at a coincidence of `1e-5`, in both orders.
fn sliver_lengths(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> [Vec<f64>; 2] {
    let res = Resolution::new(mm(1e-5)).unwrap();
    [(a, b), (b, a)].map(|(a, b)| {
        let t = intersect(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            acc(1e-6),
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        polylines(&t)
            .iter()
            .map(|l| {
                let (p, q) = (l[0], l[l.len() - 1]);
                hypot(hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2])
            })
            .collect()
    })
}

/// A march in whole steps of the longest length that lands within rounding of where the curve
/// leaves an extent ends there, though there is no room for a next step: at the side of a patch,
/// and at the corner of one with both its sides within rounding of the point, the curve on
/// either side of the corner.
#[test]
fn a_step_that_lands_short_of_an_edge_ends_on_it() {
    let turned = |turn: f64, [x, y]: [f64; 2], z: f64| {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        [c * x - s * y, s * x + c * y, z]
    };
    // A wall on `y = 3` from `x = from` to `to`, leaning.
    let wall = |turn: f64, from: f64, to: f64| {
        let ends = [from, to].map(|x| [turned(turn, [x, 2.4], -1.0), turned(turn, [x, 3.78], 1.3)]);
        bilinear_over(to - from, 1.0, ends)
    };
    let mut missed = Vec::new();
    let mut look = |what: String, a: &(Surface, Extent2d), b: &(Surface, Extent2d), len: f64| {
        for pair in [[a.clone(), b.clone()], [b.clone(), a.clone()]] {
            match run(&pair, 1e-6, &mut Budget::unlimited(), &Stop::new()) {
                Ok(t) if t.branches.len() == 1 => {
                    let l = &polylines(&t)[0];
                    let (p, q) = (l[0], l[l.len() - 1]);
                    let got = hypot(hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2]);
                    assert!((got - len).abs() < 1e-9, "{what}: {got}");
                }
                other => missed.push((what.clone(), other.map(|t| t.branches.len()))),
            }
        }
    };
    let y = 2.4 + 1.38 / 2.3;
    for turn in [0.0, 0.3, 1.1] {
        for from in (0..12).map(|i| 0.35 * f64::from(i)) {
            // Twenty long: steps of 2, five of them to the wall's end.
            let floor = bilinear_over(
                20.0,
                12.5,
                [-4.0, 16.0].map(|x| [-5.0, 7.5].map(|y| turned(turn, [x, y], 0.0))),
            );
            look(
                format!("side {turn} {from}"),
                &floor,
                &wall(turn, from, from + 10.0),
                10.0,
            );
            // The floor's corner points along the wall, which runs on past it or ends there too.
            for dx in -2..=2 {
                for dy in -2..=2 {
                    let ulp = |x: f64, n: i32| x + f64::from(n) * f64::EPSILON * x.abs();
                    let (cx, cy) = (ulp(from + 10.0, dx), ulp(y, dy));
                    let d = 200.0_f64.sqrt();
                    let corner = bilinear_over(
                        d,
                        d,
                        [
                            [
                                turned(turn, [cx - 20.0, cy], 0.0),
                                turned(turn, [cx - 10.0, cy + 10.0], 0.0),
                            ],
                            [
                                turned(turn, [cx - 10.0, cy - 10.0], 0.0),
                                turned(turn, [cx, cy], 0.0),
                            ],
                        ],
                    );
                    for past in [0.0, 2.0] {
                        look(
                            format!("corner {past} {turn} {from} {dx} {dy}"),
                            &corner,
                            &wall(turn, from, from + 10.0 + past),
                            10.0,
                        );
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "{} {missed:?}", missed.len());
}

/// A branch shorter than the seeds' reach (four coincidences) and longer than the
/// coincidence is found, whole, whether it runs between two edges of one patch or from an
/// edge of one to an edge of the other; a shorter one is a point, and a corner only grazed
/// gives no branch (N1f).
#[test]
fn a_sliver_longer_than_the_coincidence_is_a_branch() {
    let floor = bilinear([
        [[0.0, 0.0, 0.0], [0.0, 7.0, 0.0]],
        [[5.0, 0.0, 0.0], [5.0, 7.0, 0.0]],
    ]);
    // A wall over the line `x + y = len / sqrt 2`, across the floor's corner.
    let across = |len: f64| {
        let s = len * core::f64::consts::FRAC_1_SQRT_2;
        bilinear([
            [[s + 2.0, -2.0, -1.0], [s + 2.0, -2.0, 1.5]],
            [[s - 2.0, 2.0, -1.0], [s - 2.0, 2.0, 1.5]],
        ])
    };
    // A wall askew over the floor's edge `x = 0`, ending `len` past it.
    let past = |len: f64| {
        bilinear([
            [
                [-4.0 * 0.8, 3.0 - 4.0 * 0.6, -1.0],
                [-4.0 * 0.8, 3.0 - 4.0 * 0.6, 1.5],
            ],
            [
                [len * 0.8, 3.0 + len * 0.6, -1.0],
                [len * 0.8, 3.0 + len * 0.6, 1.5],
            ],
        ])
    };
    for len in [1.5e-5, 2.5e-5, 3.9e-5, 4.5e-5, 1e-3] {
        for (what, wall) in [("across", across(len)), ("past", past(len))] {
            for got in sliver_lengths(&floor, &wall) {
                assert_eq!(got.len(), 1, "{what} {len}: {got:?}");
                assert!((got[0] - len).abs() < 1e-9, "{what} {len}: {got:?}");
            }
        }
    }
    for len in [0.0, 4e-6, 9e-6] {
        for (what, wall) in [("across", across(len)), ("past", past(len))] {
            for got in sliver_lengths(&floor, &wall) {
                assert!(got.is_empty(), "{what} {len}: {got:?}");
            }
        }
    }
}

/// One touch of `a` and `b` within `within` of `at`, and no branch, in both orders.
fn one_touch(
    what: &str,
    a: &(Surface, Extent2d),
    b: &(Surface, Extent2d),
    at: [f64; 3],
    within: f64,
) {
    let res = Resolution::new(mm(1e-5)).unwrap();
    for (x, y) in [(a, b), (b, a)] {
        let t = intersect(
            &x.0,
            &x.1,
            &y.0,
            &y.1,
            acc(1e-6),
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(t.branches.is_empty(), "{what}: {t:?}");
        assert_eq!(t.touches.len(), 1, "{what}: {t:?}");
        let p = t.touches[0].point;
        let d = hypot(hypot(p.x - at[0], p.y - at[1]), p.z - at[2]);
        assert!(d <= within, "{what}: {p:?} is {d} from {at:?}");
        for (k, s) in [x, y].iter().enumerate() {
            let q = s.0.point(t.touches[0].uv[k]);
            assert!((q - p).length() <= within, "{what}: uv {k} at {q:?}");
        }
    }
}

/// A curve that only grazes a corner of the extents meets them at one point: the answer is
/// that point, a touch, not nothing (row PF1073; a certified empty answer is a proof that the
/// surfaces do not meet). A wall across a floor's corner by less than the coincidence (the
/// slivers [`a_sliver_longer_than_the_coincidence_is_a_branch`] leaves out), and two patches on
/// opposite sides of a plane whose sides cross in it (the pin's boundary plane test answers
/// that point as a touching curve).
#[test]
fn a_curve_that_only_grazes_a_corner_is_a_touch() {
    let floor = bilinear([
        [[0.0, 0.0, 0.0], [0.0, 7.0, 0.0]],
        [[5.0, 0.0, 0.0], [5.0, 7.0, 0.0]],
    ]);
    let across = |len: f64| {
        let s = len * core::f64::consts::FRAC_1_SQRT_2;
        bilinear([
            [[s + 2.0, -2.0, -1.0], [s + 2.0, -2.0, 1.5]],
            [[s - 2.0, 2.0, -1.0], [s - 2.0, 2.0, 1.5]],
        ])
    };
    for len in [0.0, 4e-6, 9e-6] {
        let wall = across(len);
        one_touch("across", &floor, &wall, [0.0, 0.0, 0.0], 1e-5);
    }
    // The patches (u, v, v^2) on y >= 0 and (1/2 - 0.6 v (1 - v), -v, w) on y <= 0, their
    // sides v = 0 crossing at (1/2, 0, 0) in the plane y = 0 that parts them.
    let quadratic = |rows: [[[f64; 3]; 3]; 2]| {
        let knots = |d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![1.0; d + 1]);
            scx_nurbs::KnotVector::new(d, k).unwrap()
        };
        let net = scx_nurbs_surface::Net::new(2, 3, rows.concat()).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(knots(1), knots(2), net, None).unwrap();
        let e = n.domain();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    let up = quadratic([0.0, 1.0].map(|x| [[x, 0.0, 0.0], [x, 0.5, 0.0], [x, 1.0, 1.0]]));
    let down = quadratic([-0.5, 0.5].map(|z| [[0.5, 0.0, z], [0.2, -0.5, z], [0.5, -1.0, z]]));
    one_touch("sides crossing", &up, &down, [0.5, 0.0, 0.0], 1e-9);
}

#[test]
fn crossing_branches_meet_at_their_nodes() {
    // Steinmetz: two ellipses crossing at (0, +/- 1.5, 0): four arcs, each from node to node.
    let c = cylinders(1.5, 1.5, 0.0);
    let t = run(&as_nurbs(&c), FINE, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let crossings: Vec<_> = t
        .nodes
        .iter()
        .filter(|n| n.kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossings.len(), 2, "{t:?}");
    for n in &crossings {
        let d = c
            .truth
            .nodes
            .iter()
            .map(|m| truth::dist([n.point.x, n.point.y, n.point.z], m.point))
            .fold(f64::MAX, f64::min);
        assert!(d <= 1e-6, "{n:?}");
    }
    // Each crossing node is the end of four arcs.
    for (i, n) in t.nodes.iter().enumerate() {
        if n.kind != NodeKind::Crossing {
            continue;
        }
        let ends = t
            .branches
            .iter()
            .map(|b| match b.ends {
                Ends::Open { start, end } => {
                    usize::from(start == End::Node(i)) + usize::from(end == End::Node(i))
                }
                Ends::Closed => 0,
            })
            .sum::<usize>();
        assert_eq!(ends, 4, "node {i}: {t:?}");
    }
}

/// The saddle `z = (x^2 - 4 y^2) / 40 + gap` over `[-4, 4]^2`, with a knot of `u` at 0.5025,
/// 0.02 beside the node at the origin.
fn gap_saddle(gap: f64) -> (Surface, Extent2d) {
    // Degree two each way: the middle control value of `s^2` over `[-4, 4]` is -16.
    let sq = [16.0, -16.0, 16.0];
    let at = [-4.0, 0.0, 4.0];
    let net: Vec<[f64; 3]> = (0..9)
        .map(|k| {
            let (i, j) = (k / 3, k % 3);
            [at[i], at[j], (sq[i] - 4.0 * sq[j]) / 40.0 + gap]
        })
        .collect();
    let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = scx_nurbs_surface::Net::new(3, 3, net).unwrap();
    let cut = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, None)
        .unwrap()
        .insert_knot(scx_nurbs_surface::ParamAxis::U, 0.5025, 1)
        .unwrap();
    (Surface::Nurbs(Arc::new(cut)), ex(0.0, 0.0, 1.0, 1.0))
}

/// The gaps of the [`gap_saddle`] tests: zero (the two lines `x = 2 y` and `x = -2 y`
/// crossing at the origin) and within the coincidence either way (a hyperbola with those
/// asymptotes, its vertices at `y = +-sqrt(10 gap)` for a positive gap, at
/// `x = +-2 sqrt(-10 gap)` for a negative one).
const GAPS: [f64; 5] = [0.0, 3e-7, -3e-7, 6e-7, -6e-7];

/// How far `p` lies from the exact section of the plane `z = 0` and [`gap_saddle`]: the
/// two lines `x = +-2 y` at gap zero, else the hyperbola `x^2 - 4 y^2 + 40 gap = 0`, by its
/// value over its gradient (first order, exact enough where the gradient is at least
/// `8 sqrt(10 |gap|)`, as it is all along it), and the height off the plane.
fn off_the_section(p: [f64; 3], gap: f64) -> f64 {
    let [x, y, z] = p;
    let across = if gap == 0.0 {
        (x - 2.0 * y).abs().min((x + 2.0 * y).abs()) / 5.0_f64.sqrt()
    } else {
        (x * x - 4.0 * y * y + 40.0 * gap).abs() / hypot(2.0 * x, 8.0 * y)
    };
    across.max(z.abs())
}

/// The field path (the plane `z = 0` against [`gap_saddle`], as an analytic plane or as a
/// bilinear NURBS patch whose proved plane is its form, row PF2114) reads each gap as the
/// exact section (ruled 12-09, PF2114 Q2): at gap zero one crossing node at the origin and
/// four branches from it along the two lines; at a gap within the coincidence no node and
/// the hyperbola's two branches, at least `2 sqrt(10 |gap|)` apart (3.5e-3 at 3e-7), each from rim
/// to rim on its own side of the asymptotes. Row PF2516: the knot beside the node leaves
/// the node inside an edge of its squares, where the field is below the cell's rounding
/// and every edge reads no crossing; the node's crossings are read one ring of squares out,
/// not dropped (which linked the four branches into two turning arcs). The bilinear patch was
/// marched before its plane was a form, and the march read each gap as one tolerant node
/// (row PF772): no longer reached for it.
#[test]
fn the_field_path_reads_a_gap_as_the_exact_hyperbola() {
    let plane = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let bilinear_flat = bilinear([
        [[-4.0, -4.0, 0.0], [-4.0, 4.0, 0.0]],
        [[4.0, -4.0, 0.0], [4.0, 4.0, 0.0]],
    ]);
    for flat in [
        (Surface::Plane(plane), ex(-4.0, -4.0, 4.0, 4.0)),
        bilinear_flat,
    ] {
        reads_the_exact_section(&flat);
    }
}

/// [`the_field_path_reads_a_gap_as_the_exact_hyperbola`] for one flat side.
fn reads_the_exact_section(flat: &(Surface, Extent2d)) {
    for gap in GAPS {
        let t = run(
            &[flat.clone(), gap_saddle(gap)],
            COARSE,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{gap}: {e:?}"));
        for b in &t.branches {
            for p in samples(&b.curve, PER_SPAN) {
                assert!(off_the_section(p, gap) < 4.0 * COARSE, "{gap} {p:?}");
            }
        }
        if gap == 0.0 {
            let [node] = &t.nodes[..] else {
                panic!("{gap}: {:?}", t.nodes)
            };
            assert_eq!(node.kind, NodeKind::Crossing);
            assert!(node.point.distance(Point3::ORIGIN) < COARSE, "{node:?}");
            assert_eq!(t.branches.len(), 4, "{t:?}");
            // One branch along each half line: the far end's quadrant names it.
            let mut quadrants = Vec::new();
            for b in &t.branches {
                let Ends::Open { start, end } = b.ends else {
                    panic!("{t:?}")
                };
                let pts = b.curve.points();
                let far = match (start, end) {
                    (End::Node(0), End::Rim(_)) => pts[pts.len() - 1],
                    (End::Rim(_), End::Node(0)) => pts[0],
                    e => panic!("{e:?}: {t:?}"),
                };
                assert!((far[0].abs() - 4.0).abs() < ON, "{far:?}");
                quadrants.push((far[0] > 0.0, far[1] > 0.0));
            }
            quadrants.sort_unstable();
            quadrants.dedup();
            assert_eq!(quadrants.len(), 4, "{t:?}");
        } else {
            assert!(t.nodes.is_empty(), "{gap}: {:?}", t.nodes);
            assert_eq!(t.branches.len(), 2, "{gap}: {t:?}");
            // gap > 0: the branches y > 0 and y < 0, each from x = -4 to x = 4; gap < 0:
            // x > 0 and x < 0, each from y = -2 to y = 2 (on the rim x = +-4).
            let side = usize::from(gap > 0.0);
            let mut sides = Vec::new();
            for b in &t.branches {
                assert!(
                    matches!(
                        b.ends,
                        Ends::Open {
                            start: End::Rim(_),
                            end: End::Rim(_)
                        }
                    ),
                    "{gap}: {:?}",
                    b.ends
                );
                let s = samples(&b.curve, PER_SPAN);
                let above = s[0][side] > 0.0;
                let vertex = (10.0 * gap.abs()).sqrt() * if gap > 0.0 { 1.0 } else { 2.0 };
                assert!(
                    s.iter()
                        .all(|p| (p[side] > 0.0) == above && p[side].abs() >= 0.99 * vertex),
                    "{gap}"
                );
                let (a, z) = (s[0], s[s.len() - 1]);
                if gap > 0.0 {
                    assert!(
                        (a[0].abs() - 4.0).abs() < ON && a[0] * z[0] < 0.0,
                        "{a:?} {z:?}"
                    );
                } else {
                    assert!(
                        (a[0].abs() - 4.0).abs() < ON && a[1] * z[1] < 0.0,
                        "{a:?} {z:?}"
                    );
                }
                sides.push(above);
            }
            sides.sort_unstable();
            assert_eq!(sides, [false, true], "{gap}");
        }
    }
}

#[test]
fn the_answer_is_the_same_bits_every_run_under_any_budget_and_either_way_round() {
    // Debug builds take the cases whose survey is quick (not the spheres').
    let cs = if cfg!(debug_assertions) {
        vec![tiny_loop(0.5), tiny_loop(1e-3), cylinders(1.0, 2.0, 0.3)]
    } else {
        cases()
    };
    for c in cs {
        let pair = as_nurbs(&c);
        let first = run(&pair, COARSE, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut used = Budget::unlimited();
        assert_eq!(
            bits(&run(&pair, COARSE, &mut used, &Stop::new()).unwrap()),
            bits(&first)
        );
        let enough = used.used();
        assert_eq!(
            bits(&run(&pair, COARSE, &mut Budget::new(enough), &Stop::new()).unwrap()),
            bits(&first),
            "{}",
            c.name
        );
        // One unit short: the budget, never a shorter answer.
        assert!(matches!(
            run(&pair, COARSE, &mut Budget::new(enough - 1), &Stop::new()),
            Err(SsiError::Budget(_))
        ));
        let [p, q] = pair;
        let rev = run(&[q, p], COARSE, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(rev.branches.len(), first.branches.len(), "{}", c.name);
        for (x, y) in first.branches.iter().zip(&rev.branches) {
            // The same points, the curve reversed; the pcurves and rims swapped.
            let mut pts = y.curve.points().to_vec();
            pts.reverse();
            assert_eq!(x.curve.points(), &pts[..], "{}", c.name);
            let [ya, yb] = &y.pcurves;
            let [Curve2::Nurbs(xa), Curve2::Nurbs(xb)] = &x.pcurves else {
                panic!()
            };
            let [Curve2::Nurbs(ya), Curve2::Nurbs(yb)] = [ya, yb] else {
                panic!()
            };
            let rev_pts = |n: &scx_nurbs::NurbsCurve<2>| {
                let mut v = n.points().to_vec();
                v.reverse();
                v
            };
            assert_eq!(xa.points(), &rev_pts(yb)[..], "{}", c.name);
            assert_eq!(xb.points(), &rev_pts(ya)[..], "{}", c.name);
            // One side's knots are the other's as `T - t`, reversed (the march builds the
            // canonical order and the other is its mirror).
            let mirror = |a: &[f64]| -> Vec<u64> {
                let t = a.last().copied().unwrap();
                a.iter().rev().map(|k| (t - k).to_bits()).collect()
            };
            let bits = |a: &[f64]| a.iter().map(|k| k.to_bits()).collect::<Vec<_>>();
            let (kx, ky) = (x.curve.knots(), y.curve.knots());
            assert!(
                mirror(kx) == bits(ky) || mirror(ky) == bits(kx),
                "{}",
                c.name
            );
            assert_eq!(
                x.certificate.curve.to_surfaces(),
                y.certificate.curve.to_surfaces()
            );
        }
        let pts = |t: &Traced| t.nodes.iter().map(|n| n.point).collect::<Vec<_>>();
        assert_eq!(pts(&rev), pts(&first), "{}", c.name);
    }
}

#[test]
fn the_budget_and_the_stop_end_the_march() {
    // The spheres; in debug builds, where their survey takes about a minute, two cylinders.
    let c = if cfg!(debug_assertions) {
        cylinders(1.0, 2.0, 0.3)
    } else {
        spheres()
    };
    let pair = as_nurbs(&c);
    let mut survey = Budget::unlimited();
    run(&pair, COARSE, &mut survey, &Stop::new()).unwrap();
    // Half the budget ends inside the work (the survey's and the march's).
    let mut half = Budget::new(survey.used() / 2);
    assert!(matches!(
        run(&pair, COARSE, &mut half, &Stop::new()),
        Err(SsiError::Budget(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&pair, COARSE, &mut Budget::unlimited(), &stop).unwrap_err(),
        SsiError::Stopped
    );
}

/// Two extents of ONE net that crosses itself, given as both operands: SolidCraft's hook, a cubic
/// from (0, 0) to (4, 6), run on straight down x = 4 to y = -4, 20 tall. The line comes back through
/// the cubic at one height, along a segment up the wall; an empty answer is documented as a proof
/// that the two do not meet, and it is false. Two nets of the same numbers, one cut to each
/// extent, are found to cross.
#[test]
#[ignore = "PF7639: general::intersect answers that a net's two crossing parts do not meet"]
fn one_net_through_itself_is_found_to_cross() {
    let u = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.5, 1.5, 1.5, 1.5];
    let xy = [
        [0.0, 0.0],
        [15.0, 0.0],
        [4.0, 12.0],
        [4.0, 6.0],
        [4.0, 8.0 / 3.0],
        [4.0, -2.0 / 3.0],
        [4.0, -4.0],
    ];
    let net = xy
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 20.0]])
        .collect();
    let s = scx_nurbs_surface::NurbsSurface::new(
        scx_nurbs::KnotVector::new(3, u).unwrap(),
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(7, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let extents = [ex(0.0, 0.0, 0.5, 0.5), ex(1.0, 0.0, 1.5, 0.5)];
    let ask = |[a, b]: [Surface; 2]| {
        intersect(
            &a,
            &extents[0],
            &b,
            &extents[1],
            [Accuracy::ZERO; 2],
            res(),
            mm(COARSE),
            &mut Budget::new(1 << 22),
            &Stop::new(),
        )
        .unwrap()
    };
    let cut = extents.map(|e| Surface::Nurbs(Arc::new(s.restrict(&e).unwrap())));
    assert!(!ask(cut).is_empty(), "each part its own net");
    let whole = Surface::Nurbs(Arc::new(s));
    assert!(!ask([whole.clone(), whole]).is_empty(), "one net");
}

/// Row `PF5548`, t2 1252I: a unit cylinder, its seam a hair beside its lowest line, cut by a plane
/// that ends at that line or a hair below it, and 0.5 to the side. At the seam the curve's tangent
/// takes it over the plane's edge within the coincidence, but it turns back and runs on: it is one
/// arc, from the plane's side round to it again. All four ways round.
#[test]
fn a_curve_that_nears_an_edge_at_a_seam_and_turns_back_runs_on() {
    let tol = COARSE;
    for side in [1.0, -1.0] {
        for turn in [0.5, -0.5] {
            for part in [0.0, 0.125, 0.2] {
                let a: f64 = turn * tol;
                let lift = part * tol * tol;
                let at = frame([0.0, 1.0 + lift, 0.0], [0.0, 0.0, 1.0], [a, -1.0, 0.0]);
                let wall = Surface::Cylinder(Cylinder::new(at, mm(1.0), Sense::Forward).unwrap());
                let round = ex(0.0, -1.0, TAU, 1.0);
                let wall = Surface::Nurbs(Arc::new(wall.to_nurbs(&round).unwrap()));
                let [lo, hi] = if side > 0.0 { [-2.0, 0.5] } else { [-0.5, 2.0] };
                let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
                let sheet = ex(lo, 0.0, hi, 3.0);
                let flat = Surface::Plane(flat).to_nurbs(&sheet).unwrap();
                let flat = (Surface::Nurbs(Arc::new(flat)), sheet);
                let what = format!("side {side}, turn {turn}, part {part}");
                let pair = [(wall, round), flat];
                let t = run(&pair, tol, &mut Budget::unlimited(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                // its pieces together go round but for the 120 degrees past the plane's side
                let length: f64 = polylines(&t)
                    .iter()
                    .flat_map(|l| l.windows(2).map(|w| dist(w[0], w[1])).collect::<Vec<_>>())
                    .sum();
                assert!((length - TAU * 2.0 / 3.0).abs() < 1e-4, "{what}: {length}");
            }
        }
    }
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    hypot(hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2])
}

/// Two walls that share a straight side and leave it at an angle meet along that side alone, and
/// the answer costs a reading of their nets, not a search along the side box by box. No side of
/// either has a plane of its own to part them. Each wall is a cubic across, twisted along the side,
/// so that neither is flat; the second leaves at `open` degrees from the first, from a narrow fold
/// to one smooth sheet and past it.
#[test]
fn walls_that_share_a_straight_side_meet_along_it_alone() {
    let from = Vec3::new(1.0, 2.0, 3.0);
    let to = Vec3::new(1.5, -1.0, 7.0);
    let wall = |at: f64, scale: f64, far: f64, back: bool| {
        let dir = Vec3::from((to - from).normalized().unwrap());
        let e1 = Vec3::from(dir.cross(Vec3::X).normalized().unwrap());
        let e2 = dir.cross(e1);
        let row = |end: Vec3, twist: f64, long: f64| {
            // Off the side at 0, 1/3, 2/3 and all of the way across, swaying by a few degrees.
            [0.0_f64, 3.0, -2.0, 4.0]
                .iter()
                .enumerate()
                .map(|(i, sway)| {
                    let a = (at + twist + sway).to_radians();
                    let r = long * f64::from(u8::try_from(i).unwrap()) / 3.0;
                    let p =
                        end + e1 * (r * scx_num::fmath::cos(a)) + e2 * (r * scx_num::fmath::sin(a));
                    [far + scale * p.x, scale * p.y, scale * p.z]
                })
                .collect::<Vec<_>>()
        };
        let (a, b) = (row(from, 0.0, 20.0), row(to, 5.0, 30.0));
        let net = if back { [b, a] } else { [a, b] }.concat();
        let kv = |d: usize| {
            scx_nurbs::KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap()
        };
        let net = scx_nurbs_surface::Net::new(2, 4, net).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(kv(1), kv(3), net, None).unwrap();
        let e = n.domain();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    let res = Resolution::new(mm(1e-5)).unwrap();
    for (scale, far) in [(1.0, 0.0), (0.01, 0.0), (1000.0, 0.0), (1.0, 1e5)] {
        for open in [30.0, 90.0, 150.0, 180.0, 210.0, 300.0] {
            for back in [false, true] {
                let what = format!("open {open}, times {scale}, at {far}, back {back}");
                let (a, ae) = wall(20.0, scale, far, false);
                let (b, be) = wall(20.0 + open, scale, far, back);
                for [(s, se), (t, te)] in [[(&a, &ae), (&b, &be)], [(&b, &be), (&a, &ae)]] {
                    let mut budget = Budget::new(1 << 16);
                    let got = intersect(
                        s,
                        se,
                        t,
                        te,
                        acc(1e-6),
                        res,
                        mm(1e-5),
                        &mut budget,
                        &Stop::new(),
                    );
                    let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert!(budget.used() < 256, "{what}: {} units", budget.used());
                    // Every unit is needed: with one less the call ends for want of it.
                    let short = Budget::new(budget.used() - 1);
                    let cut = intersect(
                        s,
                        se,
                        t,
                        te,
                        acc(1e-6),
                        res,
                        mm(1e-5),
                        &mut { short },
                        &Stop::new(),
                    );
                    assert!(matches!(cut, Err(SsiError::Budget(_))), "{what}: {cut:?}");
                    assert!(
                        got.touches.is_empty() && got.nodes.is_empty(),
                        "{what}: {got:?}"
                    );
                    let [side] = got.branches.as_slice() else {
                        panic!("{what}: {got:?}")
                    };
                    let over = side.curve.domain();
                    let place = |p: Vec3| Point3::new(far + scale * p.x, scale * p.y, scale * p.z);
                    let ends = [over.min(), over.max()].map(|t| {
                        Point3::from(side.curve.point(t, scx_nurbs::Approach::Below).unwrap())
                    });
                    let near =
                        |p: Point3, q: Vec3| (p - place(q)).length() <= 1e-9 * scale.max(1.0);
                    assert!(
                        (near(ends[0], from) && near(ends[1], to))
                            || (near(ends[0], to) && near(ends[1], from)),
                        "{what}: {ends:?}"
                    );
                }
            }
        }
    }
}

/// A wall that leaves a straight side of a flat-lying one upwards and comes back down through it
/// meets it twice: along the side, and across its middle. No plane through the side parts the two,
/// so the side is never given for the whole answer.
#[test]
fn a_wall_that_comes_back_through_its_neighbour_is_not_parted_from_it() {
    let sheet = |z: [f64; 4], twist: f64| {
        let net = [0.0, 6.0].iter().flat_map(|&y| {
            [0.0, 1.0, 2.0, 3.0]
                .iter()
                .zip(z)
                .map(move |(&x, z)| [4.0 * x, y, z + twist * x * y])
        });
        let kv = |d: usize| {
            scx_nurbs::KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap()
        };
        let net = scx_nurbs_surface::Net::new(2, 4, net.collect()).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(kv(1), kv(3), net, None).unwrap();
        let e = n.domain();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    let (a, ae) = sheet([0.0, 0.1, -0.1, 0.0], 0.01);
    let (b, be) = sheet([0.0, 3.0, 2.0, -5.0], 0.02);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let mut budget = Budget::new(1 << 16);
    let got = intersect(
        &a,
        &ae,
        &b,
        &be,
        acc(1e-6),
        res,
        mm(1e-5),
        &mut budget,
        &Stop::new(),
    );
    if let Ok(t) = got {
        let far = |b: &scx_ssi::general::Branch| {
            let d = b.curve.domain();
            b.curve
                .point(0.5 * (d.min() + d.max()), scx_nurbs::Approach::Below)
                .unwrap()[0]
                > 1.0
        };
        assert!(t.branches.iter().any(far), "the crossing is lost: {t:?}");
    }
}
