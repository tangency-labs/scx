// Written for solidcorex. Apache-2.0.
//! The answer from two NURBS patches' sides (row PF693): the curves along which a side lies on
//! the other patch, the touches, and what crosses away from both. Every patch is biquadratic
//! with closed-form answers, asked in both orders, in place and turned.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::super::loops::Survey;

use super::super::march::Rule;
use super::super::rim_curves::{edge_crossings_last, trace};
use super::super::rims::{normal, rims};
use super::super::touch_end::{self, Bend, TouchEnd, touch_end};
use super::super::{
    Branch, End, Ends, NodeKind, OnSurface, Rim, Traced, intersect, intersect_sampled, settled,
};
use super::rims::{Patch, TOL, floor, fold, frames, line, near, patch, place, res, wall};
use super::{mm, tpipe};
use crate::SsiError;
use crate::analytic::Contact;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

fn ask(a: &Patch, b: &Patch) -> Option<Traced> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    trace(
        [&a.0, &b.0],
        [&a.1, &b.1],
        ACC,
        None,
        res(),
        None,
        &mut budget,
        &stop,
    )
    .unwrap()
    .ok()
    .map(|(t, _)| t)
}

/// `check` of the step's answer, in place and turned and in both orders. The two orders have
/// the same touches and the same `sides` curves along a side to the bit, up to the way a curve
/// runs, and the marched curves before those from end to end.
fn each(sides: usize, make: impl Fn(&Frame) -> [Patch; 2], check: impl Fn(&Frame, &Traced)) {
    for f in frames() {
        let [a, b] = make(&f);
        let there = ask(&a, &b).unwrap();
        let back = ask(&b, &a).unwrap();
        for (pair, t) in [([&a, &b], &there), ([&b, &a], &back)] {
            for b in &t.branches {
                holds(pair, b);
            }
            check(&f, t);
        }
        let touches = |t: &Traced| t.touches.iter().map(|p| p.point).collect::<Vec<_>>();
        assert_eq!(touches(&there), touches(&back));
        assert_eq!(there.branches.len(), back.branches.len());
        let marched = there.branches.len() - sides;
        for (i, (p, q)) in there.branches.iter().zip(&back.branches).enumerate() {
            if i < marched {
                let [s, e] = [0.0, 1.0].map(|s| at(q, s));
                ends_at(p, s, e, TOL);
            } else {
                assert!(p.curve == q.curve || *p.curve == q.curve.reversed());
                assert_eq!(p.certificate.curve, q.certificate.curve);
            }
        }
    }
}

fn at(b: &Branch, s: f64) -> Point3 {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    let [x, y, z] = b.curve.point(over.evaluate(s), Approach::Above).unwrap();
    Point3::new(x, y, z)
}

/// A pcurve's image is the curve within its bound, and a crossing runs along `n_a x n_b`.
fn holds(pair: [&Patch; 2], b: &Branch) {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    for k in 0..2 {
        let OnSurface::Within(reach) = b.certificate.on_surface[k] else {
            panic!("{b:?}");
        };
        assert!(reach <= b.certificate.curve.to_surfaces());
        for i in 0..=32 {
            let s = f64::from(i) / 32.0;
            let p = pair[k].0.point(b.pcurves[k].point(over.evaluate(s)));
            assert!((p - at(b, s)).length() <= reach.mm() + 1e-13);
        }
    }
    if b.contact() == Contact::Transversal {
        let n = |k: usize| -> Vec3 { normal(&pair[k].0, b.pcurves[k].point(over.mid())).unwrap() };
        let along = at(b, 0.501) - at(b, 0.499);
        assert!(n(0).cross(n(1)).dot(along) > 0.0);
    }
}

/// The ends of `b` are `p` and `q`, either way round, each on the boundary `rim` allows.
fn ends_at(b: &Branch, p: Point3, q: Point3, tol: f64) {
    let (s, e) = (at(b, 0.0), at(b, 1.0));
    assert!(
        near(s, p, tol) && near(e, q, tol) || near(s, q, tol) && near(e, p, tol),
        "{s:?} {e:?}"
    );
    let Ends::Open { start, end } = b.ends else {
        panic!("{:?}", b.ends);
    };
    assert!(matches!((start, end), (End::Rim(_), End::Rim(_))));
}

/// How far in `x` the sheets beside a floor lean for each unit of `y`.
const LEAN: f64 = 0.25;

/// A floor and a patch over four units of `y` whose section `z` has the control values `c`, which
/// share the side `y = x (10 - x) / 50`, `z = 0`. The patch leans by `LEAN`, so no side of it
/// runs along a side or a parameter line of the floor.
fn beside(f: &Frame, c: [f64; 3]) -> [Patch; 2] {
    let bow = [0.0, 1.0, 0.0];
    [
        patch(f, [0.0, 10.0], [-4.0, 0.0], |i, j| {
            [line([0.0, 10.0], i), line([-4.0, 0.0], j) + bow[i], 0.0]
        }),
        patch(f, [0.0, 10.0], [0.0, 4.0], |i, j| {
            let y = line([0.0, 4.0], j);
            [line([0.0, 10.0], i) + LEAN * y, y + bow[i], c[j]]
        }),
    ]
}

/// One side in common, along which the two cross, touch or run on: one curve from corner to
/// corner, and nothing else.
#[test]
fn a_shared_side_is_one_curve() {
    for (c, contact) in [
        ([0.0, 2.0, 4.0], Contact::Transversal),
        ([0.0, 0.0, 8.0], Contact::Tangent),
        ([0.0, 0.0, 0.0], Contact::Tangent),
    ] {
        each(
            1,
            |f| beside(f, c),
            |f, t| {
                let [b] = &t.branches[..] else {
                    panic!("{c:?} {t:?}");
                };
                assert_eq!(b.contact(), contact);
                ends_at(b, place(f, [0.0; 3]), place(f, [10.0, 0.0, 0.0]), 1e-12);
                let Ends::Open { start, end } = b.ends else {
                    unreachable!()
                };
                assert_eq!([start, end], [End::Rim(Rim::Both); 2]);
                assert!(b.certificate.curve.to_surfaces().mm() < 1e-2 * TOL);
                assert!(t.touches.is_empty() && t.coincident.is_empty() && t.nodes.is_empty());
            },
        );
    }
}

/// A wall standing in a floor: its foot, whose ends leave the wall's boundary alone.
#[test]
fn a_foot_inside_the_other_patch_ends_on_one_boundary() {
    for f in frames() {
        let (w, fl) = (
            wall(&f, [2.0, 8.0], [0.0, 3.0]),
            floor(&f, [0.0, 10.0], [-5.0, 5.0], 0.0),
        );
        for (a, b, rim) in [(&w, &fl, Rim::A), (&fl, &w, Rim::B)] {
            let t = ask(a, b).unwrap();
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            ends_at(
                b,
                place(&f, [2.0, 0.0, 0.0]),
                place(&f, [8.0, 0.0, 0.0]),
                1e-12,
            );
            let Ends::Open { start, end } = b.ends else {
                unreachable!()
            };
            assert_eq!([start, end], [End::Rim(rim); 2]);
        }
    }
}

/// `z = y^2 + x (k - x)` over `x` in `0..to`: its side `x = 0` touches the floor at the origin,
/// and for `to` past `k` it crosses the floor along `y^2 = x (x - k)`, through `(k, 0, 0)`.
fn saddle(f: &Frame, k: f64, to: f64) -> [Patch; 2] {
    [
        patch(f, [0.0, to], [-1.0, 1.0], |i, j| {
            let x = [0.0, 0.5 * k * to, (k - to) * to][i];
            let y = [1.0, -1.0, 1.0][j];
            [line([0.0, to], i), line([-1.0, 1.0], j), x + y]
        }),
        floor(f, [-3.0, 5.0], [-4.0, 4.0], 0.0),
    ]
}

/// Two sheets whose least point on the side `x = 0` against an analytic floor is no touch of
/// its own (row PF2531), each traced as a graph, as before, with no lone touch there:
/// - a hair above the floor over a strip right across the square (the cusp cut's tool end
///   on the block's wall, scx-rig): `z = 1e-9 (1 + x) + 1e-4 (y - 1/2)^2`, within the
///   coincidence for `|y - 1/2| < 0.3` at every `x`, rising across the side only by `1e-9`;
/// - a side lying on the floor along its whole length (the cusp cut's swept edge on the
///   block's wall): `z = 1e-10 + x + 1e-12 (y - 1/2)^2`, steep across, within `1e-10` of
///   the floor all along `x = 0`.
#[test]
fn a_strip_or_a_side_on_the_floor_is_no_touch_on_its_rim() {
    let sheets: [fn(usize, usize) -> f64; 2] = [
        |i, j| 1e-9 * (1.0 + [0.0, 0.5, 1.0][i]) + 1e-4 * [0.25, -0.25, 0.25][j],
        |i, j| 1e-10 + [0.0, 0.5, 1.0][i] + 1e-12 * [0.25, -0.25, 0.25][j],
    ];
    for f in frames() {
        for z in sheets {
            let sheet = patch(&f, [0.0, 1.0], [0.0, 1.0], |i, j| {
                [line([0.0, 1.0], i), line([0.0, 1.0], j), z(i, j)]
            });
            let fl = floor(&f, [-3.0, 5.0], [-4.0, 4.0], 0.0);
            let plane = Surface::Plane(Plane::new(f));
            let within = res().approx();
            for swap in [false, true] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let t = if swap {
                    intersect(
                        &plane,
                        &fl.1,
                        &sheet.0,
                        &sheet.1,
                        ACC,
                        res(),
                        within,
                        &mut budget,
                        &stop,
                    )
                } else {
                    intersect(
                        &sheet.0,
                        &sheet.1,
                        &plane,
                        &fl.1,
                        ACC,
                        res(),
                        within,
                        &mut budget,
                        &stop,
                    )
                };
                let t = t.unwrap();
                assert!(t.touches.is_empty(), "{t:?}");
            }
        }
    }
}

/// A side that touches the floor and leaves it: one touch, and no curve.
#[test]
fn a_touch_alone() {
    each(
        0,
        |f| saddle(f, 2.0, 1.0),
        |f, t| {
            assert!(t.branches.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(near(p.point, place(f, [0.0; 3]), 2.0 * TOL.sqrt()));
        },
    );
}

/// The same saddle against an analytic floor (row PF2531): the field path finds the touch where
/// the side rests on the floor, proved, in both orders. Before, its rim was a graph square's
/// edge whose double root has no crossing, and the answer was a certified empty.
#[test]
fn a_touch_alone_on_an_analytic_floor() {
    for f in frames() {
        let [s, fl] = saddle(&f, 2.0, 1.0);
        let plane = Surface::Plane(Plane::new(f));
        let within = res().approx();
        for swap in [false, true] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let t = if swap {
                intersect(
                    &plane,
                    &fl.1,
                    &s.0,
                    &s.1,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            } else {
                intersect(
                    &s.0,
                    &s.1,
                    &plane,
                    &fl.1,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            }
            .unwrap();
            assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(
                near(p.point, place(&f, [0.0; 3]), 2.0 * TOL.sqrt()),
                "{p:?}"
            );
        }
    }
}

/// The saddle resting on a cylinder of radius 2 whose top line runs along `x` through the
/// origin (row PF2531, another analytic field side): the cylinder's top `z = sqrt(4 - y^2) -
/// 2` is below the saddle's side `z = y^2` but at the origin, and below its inside, so one
/// touch there, in both orders.
#[test]
fn a_touch_alone_on_a_cylinder() {
    for f in frames() {
        let [s, _] = saddle(&f, 2.0, 1.0);
        let axis = Frame::new(place(&f, [0.0, 0.0, -2.0]), *f.x(), *f.z()).unwrap();
        let tube = Surface::Cylinder(Cylinder::new(axis, mm(2.0), Sense::Forward).unwrap());
        let te = Extent2d::from_bounds(-1.0, -3.0, 1.0, 3.0).unwrap();
        let within = res().approx();
        for swap in [false, true] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let t = if swap {
                intersect(
                    &tube,
                    &te,
                    &s.0,
                    &s.1,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            } else {
                intersect(
                    &s.0,
                    &s.1,
                    &tube,
                    &te,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            }
            .unwrap();
            assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(
                near(p.point, place(&f, [0.0; 3]), 2.0 * TOL.sqrt()),
                "{p:?}"
            );
        }
    }
}

/// A sheet `z = x + y (2 - y) / 2` over `0..1` in `x` and `y` whose corner rests on an
/// analytic floor (row PF2531): one touch at that corner, in both orders.
#[test]
fn a_corner_resting_on_an_analytic_floor_is_a_touch() {
    for f in frames() {
        let sheet = patch(&f, [0.0, 1.0], [0.0, 1.0], |i, j| {
            let y = [0.0, 0.5, 0.5][j];
            [
                line([0.0, 1.0], i),
                line([0.0, 1.0], j),
                line([0.0, 1.0], i) + y,
            ]
        });
        let fl = floor(&f, [-3.0, 5.0], [-4.0, 4.0], 0.0);
        let plane = Surface::Plane(Plane::new(f));
        let within = res().approx();
        for swap in [false, true] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let t = if swap {
                intersect(
                    &plane,
                    &fl.1,
                    &sheet.0,
                    &sheet.1,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            } else {
                intersect(
                    &sheet.0,
                    &sheet.1,
                    &plane,
                    &fl.1,
                    ACC,
                    res(),
                    within,
                    &mut budget,
                    &stop,
                )
            }
            .unwrap();
            assert!(t.branches.is_empty() && t.nodes.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(near(p.point, place(&f, [0.0; 3]), TOL), "{p:?}");
        }
    }
}

/// The same with a crossing farther in: the search after the touch still finds it.
#[test]
fn a_crossing_beside_a_touch_is_found() {
    each(
        0,
        |f| saddle(f, 2.0, 2.4),
        |f, t| {
            assert_eq!(t.touches.len(), 1, "{t:?}");
            assert!(near(
                t.touches[0].point,
                place(f, [0.0; 3]),
                2.0 * TOL.sqrt()
            ));
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            assert_eq!(b.contact(), Contact::Transversal);
            // `y^2 = x (x - 2)` at `x = 2.4`.
            let y = 0.96_f64.sqrt();
            ends_at(
                b,
                place(f, [2.4, -y, 0.0]),
                place(f, [2.4, y, 0.0]),
                10.0 * TOL,
            );
        },
    );
}

/// A sheet that meets the floor along its side and again at `y = 3`: the rest is searched after
/// a stretch, one along which the two cross (`z = y (y - 3)`) and a tangent one
/// (`z = y^2 (3 - y)`) alike.
#[test]
fn a_crossing_beside_a_side_is_found() {
    for (c, contact) in [
        (&[0.0, -6.0, 4.0][..], Contact::Transversal),
        (&[0.0, 0.0, 16.0, -16.0], Contact::Tangent),
    ] {
        each(
            1,
            |f| {
                [
                    floor(f, [-1.0, 12.0], [-4.0, 6.0], 0.0),
                    sheet(f, [0.0, 10.0], [0.0, 4.0], LEAN, c),
                ]
            },
            |f, t| {
                assert_eq!(t.branches.len(), 2, "{t:?}");
                assert!(t.touches.is_empty(), "{t:?}");
                let mut found: Vec<(f64, Contact)> = t
                    .branches
                    .iter()
                    .map(|b| {
                        let y = (at(b, 0.5) - f.origin()).dot(f.y().as_vec());
                        (y, b.contact())
                    })
                    .collect();
                found.sort_by(|p, q| p.0.total_cmp(&q.0));
                let [side, far] = found[..] else {
                    unreachable!()
                };
                assert!(
                    side.0.abs() < 1e-9 && (far.0 - 3.0).abs() < TOL,
                    "{found:?}"
                );
                assert_eq!([side.1, far.1], [contact, Contact::Transversal]);
            },
        );
    }
}

/// The patch over `x`, which leans by `lean` for each unit of `y`, and `y`, whose height has the
/// Bézier values `c` along `y`. Of degree 1 in `x`.
pub(super) fn sheet(f: &Frame, x: [f64; 2], y: [f64; 2], lean: f64, c: &[f64]) -> Patch {
    let d = c.len() - 1;
    let kv = |n: usize, [a, b]: [f64; 2]| {
        KnotVector::new(n, [vec![a; n + 1], vec![b; n + 1]].concat()).unwrap()
    };
    let points = x
        .iter()
        .flat_map(|&x| c.iter().enumerate().map(move |(j, &z)| (x, j, z)))
        .map(|(x, j, z)| {
            let y = y[0] + (y[1] - y[0]) * j as f64 / d as f64;
            let p = place(f, [x + lean * y, y, z]);
            [p.x, p.y, p.z]
        })
        .collect();
    let net = Net::new(2, d + 1, points).unwrap();
    let n = NurbsSurface::new(kv(1, x), kv(d, y), net, None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(x[0], y[0], x[1], y[1]).unwrap(),
    )
}

/// A wall through a floor has starts and neither a stretch nor a touch: the curve is marched
/// from them, as the pin traces from its boundary start points (`z = 0` on the wall, `x` from
/// 2 to 8).
#[test]
fn a_plain_crossing_is_marched_from_its_starts() {
    each(
        0,
        |f| {
            [
                wall(f, [2.0, 8.0], [-1.0, 3.0]),
                floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
            ]
        },
        |f, t| {
            assert_eq!(t.branches.len(), 1, "{t:?}");
            assert!(t.touches.is_empty(), "{t:?}");
            let b = &t.branches[0];
            ends_at(b, place(f, [2.0, 0.0, 0.0]), place(f, [8.0, 0.0, 0.0]), TOL);
            assert_eq!(b.contact(), Contact::Transversal);
        },
    );
}

/// A sheet at `z = 1` whose `y` runs from -1 to 1 over two quadratic spans, so that the line
/// `y = 0` where it crosses the wall is its knot line `v = 1`, from corner to corner of both
/// (booleans/3604, a swept tool's face through a box's wall). Every piece of the sheet ends on
/// the curve, so the survey refuses it; the step marches it from the corners. The sheet is
/// flat, so `intersect` traces it against its proved plane up front (row PF2114).
fn along_knot(f: &Frame) -> [Patch; 2] {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let ku = KnotVector::new(1, vec![2.0, 2.0, 8.0, 8.0]).unwrap();
    let points = [2.0, 8.0]
        .iter()
        .flat_map(|&x| [-1.0, -0.5, 0.5, 1.0].map(|y| place(f, [x, y, 1.0])))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(2, 4, points).unwrap(), None).unwrap();
    [
        wall(f, [2.0, 8.0], [-1.0, 3.0]),
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(2.0, 0.0, 8.0, 2.0).unwrap(),
        ),
    ]
}

#[test]
fn a_crossing_along_a_knot_line_is_marched_from_the_corners() {
    each(0, along_knot, |f, t| {
        assert_eq!(t.branches.len(), 1, "{t:?}");
        assert!(t.touches.is_empty(), "{t:?}");
        ends_at(
            &t.branches[0],
            place(f, [2.0, 0.0, 1.0]),
            place(f, [8.0, 0.0, 1.0]),
            TOL,
        );
    });
    for f in frames() {
        let [a, b] = along_knot(&f);
        let (proved, sampled) = both(&a, &b);
        // The sheet is flat: its proved plane (row PF2068) is the field side up front (row
        // PF2114), owing nothing: the line where it crosses the wall, from corner to corner.
        let (t, owed) = sampled.unwrap();
        assert_eq!(owed, None);
        assert_eq!(proved.as_ref().ok(), Some(&t));
        let [br] = t.branches.as_slice() else {
            panic!("{t:?}");
        };
        ends_at(
            br,
            place(&f, [2.0, 0.0, 1.0]),
            place(&f, [8.0, 0.0, 1.0]),
            TOL,
        );
    }
}

type Sampled = (Traced, Option<Owed>);

/// What `intersect` and `intersect_sampled` say of a pair.
fn both(a: &Patch, b: &Patch) -> (Result<Traced, SsiError>, Result<Sampled, SsiError>) {
    let (mut p, mut q, stop) = (Budget::unlimited(), Budget::unlimited(), Stop::new());
    let within = res().approx();
    (
        intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, &stop),
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut q, &stop),
    )
}

/// A pair `intersect` answers has that answer to the bit and owes nothing. Its cost is the
/// same but for the sampled call's test for a rim stretch (row PF3007,
/// `rims::sides_touch`): each side of one patch against each side of the other, 16 pieces
/// pairs, every one proved apart at once (by its boxes or its normal cones), so the sides are
/// not searched: a declared cost (row PF3007's slow-down; rim-stretch-1's side reading took
/// the wall and floor from 181 to 241).
#[test]
fn a_proved_answer_is_kept() {
    let f = &frames()[1];
    let pairs = [
        [
            wall(f, [2.0, 8.0], [-1.0, 3.0]),
            floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
        ],
        tpipe(),
    ];
    for [a, b] in pairs {
        let (mut p, mut q, stop) = (Budget::unlimited(), Budget::unlimited(), Stop::new());
        let within = res().approx();
        let t = intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, &stop).unwrap();
        let (s, owed) =
            intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut q, &stop).unwrap();
        assert_eq!((t, None), (s, owed));
        assert_eq!(q.used(), p.used() + 16);
    }
}

/// Where a side is flat (a NURBS sheet whose control points lie on a plane), the pair is
/// traced against that plane, proved (row PF2068), up front (row PF2114; before, `intersect`
/// refused and the sampled call took the plane): the shared side as one
/// curve from corner to corner, and for the saddle its one touch at the origin, where the
/// saddle's side rests on the floor ([`a_touch_alone`]; a corner clip within the coincidence
/// is a touch, PF2114 Q1). The same geometry with an analytic floor answers the same one touch,
/// through the field path (row PF2531). The sides' step, after it, answers each with one
/// curve or touch.
#[test]
fn a_refused_pair_with_a_flat_side_is_traced_on_its_proved_plane() {
    for f in frames() {
        let [a, b] = beside(&f, [0.0, 0.0, 8.0]);
        let (proved, sampled) = both(&a, &b);
        let (t, owed) = sampled.unwrap();
        assert_eq!(owed, None);
        // The flat side's plane is the field side up front (row PF2114): `intersect`
        // gives the same answer.
        assert_eq!(proved.as_ref().ok(), Some(&t));
        let [br] = t.branches.as_slice() else {
            panic!("{t:?}");
        };
        ends_at(br, place(&f, [0.0; 3]), place(&f, [10.0, 0.0, 0.0]), TOL);
        let [s, fl] = saddle(&f, 2.0, 1.0);
        let (proved, sampled) = both(&s, &fl);
        let (t, owed) = sampled.unwrap();
        assert_eq!(owed, None);
        // The flat side's plane is the field side up front (row PF2114): `intersect`
        // gives the same answer.
        assert_eq!(proved.as_ref().ok(), Some(&t));
        assert!(t.branches.is_empty(), "{t:?}");
        let [p] = &t.touches[..] else {
            panic!("{t:?}");
        };
        assert!(near(p.point, place(&f, [0.0; 3]), 2.0 * TOL.sqrt()));
        // The same geometry with an analytic floor: one touch, through the field path (row PF2531).
        let plane = Surface::Plane(Plane::new(f));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let within = res().approx();
        let analytic = intersect(
            &s.0,
            &s.1,
            &plane,
            &fl.1,
            ACC,
            res(),
            within,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert_eq!((analytic.branches.len(), analytic.touches.len()), (0, 1));
        for [p, q] in [beside(&f, [0.0, 0.0, 8.0]), saddle(&f, 2.0, 1.0)] {
            let t = ask(&p, &q).unwrap();
            assert_eq!(t.branches.len() + t.touches.len(), 1);
        }
    }
}

/// A trough that touches the floor along a line inside both has no answer from the sides: they
/// only say where that line starts. The call's answer is traced against the floor's proved
/// plane up front (rows PF2068, PF2114; before, `intersect` refused): the line `y = 0` from
/// rim to rim, owing nothing.
#[test]
fn the_sides_have_no_answer_for_a_line_inside_both() {
    let f = &frames()[0];
    let trough = patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [
            line([-1.0, 1.0], i),
            line([-1.0, 1.0], j),
            [1.0, -1.0, 1.0][j],
        ]
    });
    let fl = floor(f, [-3.0, 3.0], [-3.0, 3.0], 0.0);
    assert!(ask(&trough, &fl).is_none());
    let (proved, sampled) = both(&trough, &fl);
    let (t, owed) = sampled.unwrap();
    assert_eq!(owed, None);
    // The flat side's plane is the field side up front (row PF2114): `intersect`
    // gives the same answer.
    assert_eq!(proved.as_ref().ok(), Some(&t));
    let [br] = t.branches.as_slice() else {
        panic!("{t:?}");
    };
    ends_at(
        br,
        place(f, [-1.0, 0.0, 0.0]),
        place(f, [1.0, 0.0, 0.0]),
        TOL,
    );
}

/// The budget and the stop end the step as they end `intersect`: no answer is tried past them.
#[test]
fn the_budget_and_the_stop_end_the_step() {
    let f = &frames()[0];
    let [a, b] = beside(f, [0.0, 0.0, 8.0]);
    let (mut spent, stop) = (Budget::unlimited(), Stop::new());
    let within = res().approx();
    let call = |budget: &mut Budget, stop: &Stop| {
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, budget, stop)
    };
    call(&mut spent, &stop).unwrap();
    // The step is charged to the call's own budget: one unit short ends it.
    call(&mut Budget::new(spent.used()), &stop).unwrap();
    let out = call(&mut Budget::new(spent.used() - 1), &stop);
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    stop.set();
    let out = call(&mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// A plane over `x` in `[0, 10]` and `y` in `[-4, 1]`, at `z = 0`, its parameters the
/// coordinates.
fn plane(f: &Frame) -> Patch {
    (
        Surface::Plane(Plane::new(*f)),
        Extent2d::from_bounds(0.0, -4.0, 10.0, 1.0).unwrap(),
    )
}

/// A plane and a patch one of whose sides lies in it (row PF907, the pin's plane in its
/// boundary step): the side is the one curve, the plane worked as its exact image, and the
/// curve's bounds on the plane hold the image's rounding.
#[test]
fn a_side_lying_in_a_plane_is_one_curve() {
    each(
        1,
        |f| {
            let [_, sheet] = beside(f, [0.0, 2.0, 4.0]);
            [plane(f), sheet]
        },
        |f, t| {
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            assert_eq!(b.contact(), Contact::Transversal);
            ends_at(b, place(f, [0.0; 3]), place(f, [10.0, 0.0, 0.0]), 1e-12);
            for on in b.certificate.on_surface {
                let OnSurface::Within(reach) = on else {
                    panic!("{b:?}");
                };
                assert!(reach.mm() > 0.0 && reach.mm() < 1e-2 * TOL);
            }
            assert!(t.touches.is_empty() && t.coincident.is_empty() && t.nodes.is_empty());
        },
    );
}

/// Two pieces of the bowl `z = (x^2 + y^2) / 8` that meet in a corner only, at the origin:
/// one touch there and no curve, though the two agree to every order.
#[test]
fn pieces_of_one_bowl_that_meet_in_a_corner_touch() {
    let piece = |f: &Frame, x: [f64; 2], y: [f64; 2]| {
        patch(f, x, y, |i, j| {
            let (px, py) = (line(x, i), line(y, j));
            // The control heights of `x^2 / 8` and `y^2 / 8` over the ranges.
            let h = |[a, b]: [f64; 2], k: usize| [a * a, a * b, b * b][k] / 8.0;
            [px, py, h(x, i) + h(y, j)]
        })
    };
    each(
        0,
        |f| {
            [
                piece(f, [0.0, 2.0], [0.0, 2.0]),
                piece(f, [-2.0, 0.0], [-2.0, 0.0]),
            ]
        },
        |f, t| {
            assert!(t.branches.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(near(p.point, place(f, [0.0; 3]), TOL));
        },
    );
}

/// The fold's crossing (`y = (5 - x) / 5` on the floor) is marched from the point where the
/// sheet comes back through the shared side, as the pin traces from its start there (row
/// PF1053): the side, and the crossing from `(5, 0, 0)` to `(0, 1, 0)`.
#[test]
fn a_crossing_from_where_a_sheet_folds_back_through_a_shared_side_is_found() {
    each(1, fold, |f, t| {
        assert_eq!(t.branches.len(), 2, "{t:?}");
        assert!(t.touches.is_empty(), "{t:?}");
        let b = &t.branches[0];
        ends_at(b, place(f, [5.0, 0.0, 0.0]), place(f, [0.0, 1.0, 0.0]), TOL);
        assert_eq!(b.contact(), Contact::Transversal);
    });
}

/// A sheet whose side lies on a floor, crossing it there, and which crosses the floor again
/// along `x = 6` (`z = y (x - 6) / 5`): that line runs into the side. It is marched from the
/// sheet's far side to a node on the side, which is cut there in two (row PF1053, the stretch
/// as a seed for an exit).
#[test]
fn a_crossing_that_runs_into_a_side_ends_at_a_node_that_cuts_it() {
    for f in frames() {
        let a = floor(&f, [-1.0, 12.0], [-4.0, 6.0], 0.0);
        let b = patch(&f, [0.0, 10.0], [0.0, 4.0], |i, j| {
            let (x, y) = (line([0.0, 10.0], i), line([0.0, 4.0], j));
            [x, y, y * (x - 6.0) / 5.0]
        });
        for (pair, t) in [([&a, &b], ask(&a, &b)), ([&b, &a], ask(&b, &a))] {
            let t = t.unwrap();
            for br in &t.branches {
                holds(pair, br);
            }
            assert!(t.touches.is_empty(), "{t:?}");
            let [node] = &t.nodes[..] else {
                panic!("{:?}", t.nodes);
            };
            assert_eq!(node.kind, NodeKind::Stretch);
            assert!(
                near(node.point, place(&f, [6.0, 0.0, 0.0]), TOL),
                "{node:?}"
            );
            assert_eq!(t.branches.len(), 3, "{t:?}");
            for br in &t.branches {
                let Ends::Open { start, end } = br.ends else {
                    panic!("{:?}", br.ends);
                };
                assert!(start == End::Node(0) || end == End::Node(0), "{br:?}");
            }
        }
    }
}

/// Row PF1544: `runs_through` charges every box it halves and polls the stop, so a curve
/// whose boxes stay near the region (here a line through a single point, asked with no
/// slack: each halving keeps the one box about the point until the parameter runs out)
/// ends on the budget or the stop instead of running unbudgeted.
#[test]
fn runs_through_ends_on_the_budget_and_the_stop() {
    let line = scx_curve::Curve::Line(
        scx_curve::Line::through(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 1.0)).unwrap(),
    );
    let at = scx_num::extent3d::Extent3d::from_bounds(
        1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
    )
    .unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let ask = |budget: &mut Budget, stop: &Stop| {
        super::super::rim_curves::runs_through(&line, over, &at, 0.0, budget, stop)
    };
    let mut budget = Budget::unlimited();
    assert!(ask(&mut budget, &Stop::new()).unwrap());
    let boxes = budget.used();
    assert!(boxes > 2, "{boxes}");
    // away from the line: not met
    let off = scx_num::extent3d::Extent3d::from_bounds(2.0, 0.0, 0.0, 3.0, 0.0, 0.0).unwrap();
    let mut b = Budget::unlimited();
    assert!(
        !super::super::rim_curves::runs_through(&line, over, &off, 0.0, &mut b, &Stop::new())
            .unwrap()
    );
    let out = ask(&mut Budget::new(boxes - 1), &Stop::new());
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    let stop = Stop::new();
    stop.set();
    let out = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// A plain crossing along the exact middle line of a sheet (`z = y^2 (3 - y)` over `y` in
/// `2..4`, against a floor; row PF961): the line `y = 3`, as the pin answers it, where the
/// survey's cut at the middle put the curve along an edge of both halves and refused it.
#[test]
fn a_crossing_along_a_patch_s_middle_line_is_answered() {
    for f in frames() {
        for lean in [0.0, LEAN] {
            let a = sheet(&f, [0.0, 10.0], [2.0, 4.0], lean, &[4.0, 4.0, 0.0, -16.0]);
            let b = floor(&f, [-1.0, 12.0], [-4.0, 6.0], 0.0);
            for (p, q) in [(&a, &b), (&b, &a)] {
                let (proved, _) = both(p, q);
                let t = proved.unwrap();
                assert!(t.touches.is_empty(), "{t:?}");
                let [br] = t.branches.as_slice() else {
                    panic!("{t:?}");
                };
                holds([p, q], br);
                assert_eq!(br.contact(), Contact::Transversal);
                let ends = [
                    place(&f, [3.0 * lean, 3.0, 0.0]),
                    place(&f, [10.0 + 3.0 * lean, 3.0, 0.0]),
                ];
                let [s, e] = [0.0, 1.0].map(|s| at(br, s));
                let fwd = near(s, ends[0], 10.0 * TOL) && near(e, ends[1], 10.0 * TOL);
                let back = near(s, ends[1], 10.0 * TOL) && near(e, ends[0], 10.0 * TOL);
                assert!(fwd || back, "{s:?} {e:?}");
            }
        }
    }
}

/// A unit ball about the origin, its poles on z and its seam on the half plane `y = 0`,
/// `x > 0`, and the NURBS image of a tube of radius 1 on the axis `(0, 1, lean)` from the
/// origin, three units long. The tube's start circle is a great circle of the ball and the
/// tube runs on outside it, so they touch along that circle alone (the end of brep-bench's
/// helical pipe with round ends, row PF1551). The circle starts `start` radians round from
/// `(1, 0, 0)`, the one point where it crosses the ball's seam.
fn tube_on_ball(lean: f64, start: f64) -> [Patch; 2] {
    let ball = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(ball, mm(1.0), Sense::Forward).unwrap());
    let axis = Vec3::new(0.0, 1.0, lean);
    let side = axis.cross(Vec3::new(1.0, 0.0, 0.0));
    let x =
        Vec3::new(1.0, 0.0, 0.0) * fmath::cos(start) + side * (fmath::sin(start) / side.length());
    let tube = Frame::new(Point3::ORIGIN, axis, x).unwrap();
    let tube = Surface::Cylinder(Cylinder::new(tube, mm(1.0), Sense::Forward).unwrap());
    let turn = tube.domain().u.period().unwrap();
    let n = tube
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, 3.0).unwrap())
        .unwrap();
    let (u0, u1) = n.knot_vector(ParamAxis::U).ends();
    let (v0, v1) = n.knot_vector(ParamAxis::V).ends();
    [
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(u0, v0, u1, v1).unwrap(),
        ),
        (ball, Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()),
    ]
}

/// The tube's start circle is where it touches the ball: one curve when the circle starts on
/// the ball's seam, two split at the seam when it crosses the seam inside its range (a pcurve
/// on the ball cannot run past its side, as the pin's ranges, solved in the ball's
/// parameters, end there). Both orders give it, each curve on the ball and in the circle's
/// plane, a tangent contact, the two together the whole circle.
#[test]
fn a_side_along_a_ball_is_split_where_it_crosses_the_seam() {
    let lean = 5.0 / (20.0 * core::f64::consts::PI);
    for (start, curves) in [(0.0, 1), (2.0, 2), (-0.7, 2)] {
        let [tube, ball] = tube_on_ball(lean, start);
        let plane = Vec3::new(0.0, 1.0, lean);
        let plane = plane * (1.0 / plane.length());
        for pair in [[&tube, &ball], [&ball, &tube]] {
            let t = ask(pair[0], pair[1]).unwrap();
            assert_eq!(t.branches.len(), curves, "{start}: {t:?}");
            assert!(t.touches.is_empty(), "{t:?}");
            let mut length = 0.0;
            for b in &t.branches {
                holds(pair, b);
                assert_eq!(b.contact(), Contact::Tangent);
                let mut last = at(b, 0.0);
                for i in 0..=64 {
                    let p = at(b, f64::from(i) / 64.0);
                    let v = p - Point3::ORIGIN;
                    assert!((v.length() - 1.0).abs() <= TOL, "{p:?}");
                    assert!(v.dot(plane).abs() <= TOL, "{p:?}");
                    length += (p - last).length();
                    last = p;
                }
            }
            // 64 chords of each curve fall short of its length by at most 1 part in 2000
            assert!((length - core::f64::consts::TAU).abs() <= 4e-3, "{length}");
        }
    }
}

/// A wall through a floor whose far side `x = 8` is the wall's own far side: the start there is
/// on a side of both patches (the pin's edge crossing), the one at `x = 2` only on the wall's.
/// The floor's sides are read first when it is asked first, so the corner is found first; it is
/// marched last, as the pin adds its edge crossings last, and the curve is the same either way.
#[test]
fn a_start_on_both_patches_sides_is_marched_last() {
    let make = |f: &Frame| {
        [
            wall(f, [2.0, 8.0], [-1.0, 3.0]),
            floor(f, [0.0, 8.0], [-5.0, 5.0], 0.0),
        ]
    };
    for f in frames() {
        let [w, fl] = make(&f);
        for (pair, corner_first) in [([&fl, &w], true), ([&w, &fl], false)] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let r = rims(
                [&pair[0].0, &pair[1].0],
                [&pair[0].1, &pair[1].1],
                res(),
                res().zone(),
                Rule::CERTIFIED,
                &mut budget,
                &stop,
            )
            .unwrap()
            .unwrap();
            let found: Vec<bool> = r.points.iter().map(|p| p.on_both).collect();
            assert_eq!(found, [corner_first, !corner_first], "{r:?}");
            let mut starts = r.points.clone();
            edge_crossings_last(&mut starts);
            let order: Vec<(bool, Point3)> = starts.iter().map(|p| (p.on_both, p.point)).collect();
            for ((on_both, p), (want, x)) in order.iter().zip([(false, 2.0), (true, 8.0)]) {
                assert_eq!(*on_both, want);
                assert!(near(*p, place(&f, [x, 0.0, 0.0]), TOL), "{p:?}");
            }
        }
    }
    each(0, make, |f, t| {
        assert_eq!(t.branches.len(), 1, "{t:?}");
        assert!(t.touches.is_empty(), "{t:?}");
        let b = &t.branches[0];
        ends_at(b, place(f, [2.0, 0.0, 0.0]), place(f, [8.0, 0.0, 0.0]), TOL);
        assert_eq!(b.contact(), Contact::Transversal);
    });
}

/// Row PF3239: a curve's boxes kept across regions answer each region as boxes made afresh,
/// with the same stretch and the same charge, so the search of the rest decides as before.
#[test]
fn kept_curve_boxes_answer_as_fresh_ones() {
    use super::super::rim_curves::{CurveBoxes, runs_near};
    let line = scx_curve::Curve::Line(
        scx_curve::Line::through(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 2.0, 0.5)).unwrap(),
    );
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let region = |x: f64| {
        scx_num::extent3d::Extent3d::from_bounds(x, 2.0 * x - 0.1, 0.0, x + 0.05, 2.0 * x, 1.0)
            .unwrap()
    };
    let mut kept = CurveBoxes::new(&line);
    for x in [0.1, 0.3, 0.31, 0.7, 0.3, 2.0, 0.1] {
        let at = region(x);
        let (mut b1, mut b2) = (Budget::unlimited(), Budget::unlimited());
        let again = runs_near(&mut kept, over, &at, 1e-9, &mut b1, &Stop::new()).unwrap();
        let fresh = runs_near(
            &mut CurveBoxes::new(&line),
            over,
            &at,
            1e-9,
            &mut b2,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(again, fresh, "{x}");
        assert_eq!(b1.used(), b2.used(), "{x}");
        assert_eq!(again.is_some(), x < 1.0, "{x}");
    }
}

/// Row PF3829: the tangent trace keeps each traced line's boxes across the survey's pairs, and
/// its lines are NURBS curves: kept boxes of a cubic answer every region, in any order and
/// again, with the stretch and the charge of boxes made afresh.
#[test]
fn kept_boxes_of_a_traced_line_answer_as_fresh_ones() {
    use super::super::rim_curves::{CurveBoxes, runs_near};
    let knots = KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.0, -1.0, 1.0],
        [3.0, 1.0, 0.0],
    ];
    let line = scx_curve::Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap(),
    ));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let region = |x: f64, y: f64| {
        scx_num::extent3d::Extent3d::from_bounds(x, y, 0.0, x + 0.1, y + 0.1, 1.0).unwrap()
    };
    let mut kept = CurveBoxes::new(&line);
    let mut met = 0;
    for (x, y) in [
        (0.0, 0.0),
        (1.5, 0.5),
        (1.5, 0.5),
        (2.9, 0.9),
        (0.5, -2.0),
        (5.0, 5.0),
        (0.0, 0.0),
    ] {
        let at = region(x, y);
        let (mut b1, mut b2) = (Budget::unlimited(), Budget::unlimited());
        let again = runs_near(&mut kept, over, &at, 1e-9, &mut b1, &Stop::new()).unwrap();
        let fresh = runs_near(
            &mut CurveBoxes::new(&line),
            over,
            &at,
            1e-9,
            &mut b2,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(again, fresh, "{x} {y}");
        assert_eq!(b1.used(), b2.used(), "{x} {y}");
        met += usize::from(again.is_some());
    }
    // the curve's ends and a point near its middle are met, the far box is not
    assert!((3..7).contains(&met), "{met}");
}

/// #36755: the wall from the straight side `y = 0`, `z = 0` to that side turned 5 degrees about
/// its middle, 30 up, and the plane `y = off` through `x` in `[-10, 10]`: the two meet along
/// `sin(5) w (x0 - x) = off` nearly, a line up from the side at `off = 0`, a hyperbola beside it.
fn twisted(f: &Frame, off: f64) -> [Patch; 2] {
    let (s, c) = (fmath::sin(5f64.to_radians()), fmath::cos(5f64.to_radians()));
    let wall = patch(f, [0.0, 1.0], [0.0, 1.0], |i, j| {
        let (u, w) = (line([-23.5, 23.5], i), line([0.0, 1.0], j));
        let top = [u * c + 10.5 * s, -10.5 - u * s + 10.5 * c];
        [u + (top[0] - u) * w, top[1] * w, 30.0 * w]
    });
    let at = Frame::new(place(f, [0.0, off, 0.0]), *f.y() * -1.0, *f.x()).unwrap();
    let plane = Surface::Plane(Plane::new(at));
    [
        wall,
        (
            plane,
            Extent2d::from_bounds(-10.0, -5.0, 10.0, 35.0).unwrap(),
        ),
    ]
}

/// How far the wall of [`twisted`] stands past the plane `y = off` at the place of `p`, a point of
/// it in the frame's own coordinates.
fn past(p: [f64; 3], off: f64) -> f64 {
    let (s, c) = (fmath::sin(5f64.to_radians()), fmath::cos(5f64.to_radians()));
    let w = p[2] / 30.0;
    let u = (p[0] - 10.5 * s * w) / (1.0 + w * (c - 1.0));
    w * (10.5 * c - 10.5 - u * s) - off
}

/// Where the plane of [`twisted`] is parallel to the wall, on the side it twists from, the two part
/// as a saddle: `y = -w (10.5 (1 - cos 5) + u sin 5)`, whose form in `x` and `z` there has the
/// eigenvalues `m -+ r`. With the plane on the side the crossing's curves meet at that point; off it
/// they are a hyperbola about it, and turn beside it `sqrt(2 off / l)` away on the radius
/// `sqrt(2 off l) / k`, `l` the eigenvalue of `off`'s sign and `k` the other in size. A curve of this
/// size (30 or so) may turn on a few thousandths, so from `5e-7` a curve goes by; at `1e-9` it would
/// turn on 8e-4, a corner.
#[test]
fn a_contact_says_how_the_curves_go_by_it() {
    let (s, c) = (fmath::sin(5f64.to_radians()), fmath::cos(5f64.to_radians()));
    let [f, _] = frames();
    let x = -10.5 * (1.0 - c) / s;
    let across = -s / 30.0;
    let up = 2.0 * s * (10.5 * s + x * (c - 1.0)) / 900.0;
    let (m, r) = (0.5 * up, (0.25 * up * up + across * across).sqrt());
    for off in [0.0, 1e-9, 5e-7, -5e-7, 9e-7] {
        let [a, b] = twisted(&f, off);
        let at = place(&f, [x, 0.5 * off, 0.0]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
        let (met, contact) = touch_end(s, e, at, 0.0, res().zone().mm(), &mut budget, &stop)
            .unwrap()
            .unwrap();
        assert_eq!(contact, touch_end::Contact::Crossing, "{off:e}");
        assert_eq!(met.is_passed_by(s, e, TOL), off.abs() > 1e-8, "{off:e}");
        let Some(by) = met.bend else {
            assert!(off == 0.0, "{off:e}");
            continue;
        };
        let (l, k) = if off > 0.0 {
            (m + r, r - m)
        } else {
            (r - m, m + r)
        };
        let want = (2.0 * off.abs() / l).sqrt();
        // The gap is read less the rounding of the points, `1024 eps` of their size (under 100).
        let slack = 1024.0 * f64::EPSILON * 100.0 / off.abs() + 1e-3;
        assert!(
            (by.off / want - 1.0).abs() < slack,
            "{off:e}: {by:?} {want}"
        );
        let turn = want * l / k;
        assert!(
            (by.radius / turn - 1.0).abs() < slack,
            "{off:e}: {by:?} {turn}"
        );
    }
}

/// #36755 (row PF7890): the plane a hair off the side the wall twists up from. Where the two cross
/// farther than the resolution from the side's ends, the crossing is one curve from the plane's own
/// side to the wall's top, whatever part of the resolution the plane stands off by; nearer, the side
/// is itself the crossing, and the curve up ends on it.
///
/// From `8.5e-7` to the resolution the sides leave this open, and the march answers the pair (the
/// whole cut, `cut_on_body_edge` in scx-offset, asks it there).
#[test]
fn a_plane_a_hair_off_the_side_a_wall_twists_from_meets_it_in_one_curve() {
    let [f, _] = frames();
    let local = |p: Point3| {
        let d = p - place(&f, [0.0; 3]);
        [
            d.dot(f.x().as_vec()),
            d.dot(f.y().as_vec()),
            d.dot(f.z().as_vec()),
        ]
    };
    for off in [
        0.0, 1e-9, 5e-8, 2e-7, 5e-7, 8e-7, 2e-6, 1.5e-5, -5e-8, -2e-7, -5e-7, -8e-7, -2e-6,
    ] {
        let [a, b] = twisted(&f, off);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
        let met = trace(s, e, ACC, None, res(), None, &mut budget, &stop).unwrap();
        let (t, _) = met.unwrap_or_else(|left| panic!("{off:e}: {left:?}"));
        if off.abs() < 2e-8 {
            assert_eq!((t.branches.len(), t.nodes.len()), (3, 1), "{off:e}");
            continue;
        }
        let [curve] = t.branches.as_slice() else {
            panic!("{off:e}: {} curves", t.branches.len());
        };
        assert!(t.nodes.is_empty(), "{off:e}");
        for i in 0..=64 {
            let p = local(at(curve, f64::from(i) / 64.0));
            assert!(
                (p[1] - off).abs() < 5e-6 && past(p, off).abs() < 5e-6,
                "{off:e}: {p:?}"
            );
        }
        let mut ends = [0.0, 1.0].map(|s| local(at(curve, s)));
        ends.sort_by(|p, q| p[2].total_cmp(&q[2]));
        // An end is a point of the curve, which the answer states lies within `reach` of each
        // surface: there the two stand apart by no more than both, read along `y`, square to the
        // plane and under 8 degrees off square to the wall (a cosine over 0.99).
        let [a, b] = curve.certificate.on_surface.map(|o| match o {
            OnSurface::Within(reach) => reach.mm(),
            o @ OnSurface::Exact => panic!("{off:e}: {o:?}"),
        });
        let apart = a / 0.99 + b;
        assert!(apart < 1e-6, "{off:e}: {apart:e}");
        assert!((ends[0][0].abs() - 10.0).abs() < apart, "{off:e}: {ends:?}");
        assert!((ends[1][2] - 30.0).abs() < apart, "{off:e}: {ends:?}");
        assert!(
            ends.iter().all(|p| past(*p, off).abs() < apart),
            "{off:e}: {ends:?}"
        );
    }
}

/// The contact of [`twisted`]'s two patches, at the foot of the wall.
fn contact_of(f: &Frame, [a, b]: [&Patch; 2], off: f64) -> TouchEnd {
    let turn = 5f64.to_radians();
    let x = -10.5 * (1.0 - fmath::cos(turn)) / fmath::sin(turn);
    let at = place(f, [x, 0.5 * off, 0.0]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let zone = res().zone().mm();
    touch_end(
        [&a.0, &b.0],
        [&a.1, &b.1],
        at,
        0.0,
        zone,
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap()
    .0
}

/// What the Sample arm answers of a pair whose contact `t` is told to it; `search` as in [`settled`].
fn sampled_with(
    [a, b]: [&Patch; 2],
    t: &TouchEnd,
    search: bool,
) -> Result<(usize, usize, Vec<Owed>), SsiError> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
    let survey = Survey::new(s[0], e[0], s[1], e[1], ACC, res(), &mut budget, &stop)?;
    assert!(!survey.candidates().pairs().is_empty());
    let rule = Rule::SAMPLED.under(Proofs::Sample);
    let (t, _) = settled(
        s,
        e,
        &survey,
        false,
        search,
        crate::general::Near {
            ends: std::slice::from_ref(t),
            met: &[],
        },
        None,
        None,
        rule,
        &[],
        None,
        &mut budget,
        &stop,
    )?;
    Ok((t.branches.len(), t.nodes.len(), t.debts().collect()))
}

/// Either side of the least radius a curve may turn on, a ten-thousandth of the smaller patch (row
/// PF7890). Tighter, the contact is a corner: a branch along the wall's foot and one up the wall end at
/// it. Wider, they are one curve that goes by it. The same place under a longer plane has a longer
/// curve to be judged by, so an offset between the two limits is a curve on the short plane and a
/// corner on the long one. At the limit itself, and at ten coincidences off, it is a corner.
#[test]
fn a_contact_is_a_corner_or_gone_by_either_side_of_the_least_bend() {
    let [f, _] = frames();
    // The plane 20 wide and 40 or 100 high: 44.72 and, the wall being smaller then, 56.60 across.
    for (off, by) in [
        (2.5e-8, [false, false]),
        (3.2e-8, [true, false]),
        (4e-8, [true, false]),
        (5e-8, [true, true]),
        (-3e-8, [false, false]),
        (-4e-8, [true, false]),
        (-6e-8, [true, true]),
    ] {
        for (high, by) in [35.0, 95.0].into_iter().zip(by) {
            let [a, mut b] = twisted(&f, off);
            b.1 = Extent2d::from_bounds(-10.0, -5.0, 10.0, high).unwrap();
            let t = contact_of(&f, [&a, &b], off);
            let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
            assert_eq!(t.is_passed_by(s, e, TOL), by, "{off:e} {high}");
            let (curves, nodes, _) = sampled_with([&a, &b], &t, false).unwrap();
            let want = if by { (1, 0) } else { (2, 1) };
            assert_eq!((curves, nodes), want, "{off:e} {high}");
        }
    }
    let [a, b] = twisted(&f, 5e-7);
    let t = contact_of(&f, [&a, &b], 5e-7);
    let (s, e) = ([&a.0, &b.0], [&a.1, &b.1]);
    let across = |k: usize| s[k].box_over(*e[k]).unwrap().size().length();
    let least = across(0).min(across(1)) / 1e4;
    let passes = |off: f64, radius: f64| {
        let bend = Some(Bend { off, radius });
        TouchEnd { bend, ..t }.is_passed_by(s, e, TOL)
    };
    let wide = 10.0 * TOL;
    assert!(!passes(2.0 * wide, least) && passes(2.0 * wide, least.next_up()));
    assert!(!passes(wide, 2.0 * least) && passes(wide.next_up(), 2.0 * least));
}

/// An answer whose pairs were seeded by samples and that went by a contact owes both, each by name.
#[test]
fn a_contact_gone_by_is_owed_beside_the_sampled_starts() {
    let [f, _] = frames();
    let [a, b] = twisted(&f, 5e-7);
    let t = contact_of(&f, [&a, &b], 5e-7);
    let (curves, nodes, owed) = sampled_with([&a, &b], &t, false).unwrap();
    assert_eq!((curves, nodes), (1, 0));
    assert_eq!(owed, [Owed::InteriorStart, Owed::NodeNotCrossing]);
}

/// Windows about the contact smaller than the curves pass it by: the patches are candidates, within
/// the resolution of each other, and no start from their middles gives a curve. With the contact gone
/// by nothing is left to answer with, and an empty answer would say the patches do not cross.
#[test]
fn a_contact_gone_by_with_no_curve_found_is_refused() {
    let [f, _] = frames();
    let [(wall, _), (plane, _)] = twisted(&f, 5e-7);
    let turn = 5f64.to_radians();
    let x = -10.5 * (1.0 - fmath::cos(turn)) / fmath::sin(turn);
    let u = |x: f64| (x + 23.5) / 47.0;
    for h in [0.002, 0.005, 0.01] {
        let a = Extent2d::from_bounds(u(x - h), 0.0, u(x + h), h / 30.0).unwrap();
        let b = Extent2d::from_bounds(x - h, -h, x + h, h).unwrap();
        let (a, b) = ((wall.clone(), a), (plane.clone(), b));
        let t = contact_of(&f, [&a, &b], 5e-7);
        assert!(t.is_passed_by([&a.0, &b.0], [&a.1, &b.1], TOL), "{h}");
        for search in [false, true] {
            let got = sampled_with([&a, &b], &t, search);
            assert!(
                matches!(got, Err(SsiError::Unresolved { at, .. }) if at == t.point),
                "{h} {search}: {got:?}"
            );
        }
    }
}
