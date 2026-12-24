// Written for solidcorex. Apache-2.0.
//! Unit tests: the general intersector's plumbing (budget, stop, the typed refusal, the
//! closed forms first) and its determinism. The proofs of apartness are in `apart`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Claim, Method, Reads};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::{Certificate, CurveBound, OnSurface, Traced, intersect};
use crate::{Answer, SingularKind, SsiError};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = o;
    let [zx, zy, zz] = z;
    let [xx, xy, xz] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(zx, zy, zz),
        Vec3::new(xx, xy, xz),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

/// The coincidence of `acc()` at `res()`: the bound the traces are asked for.
fn zone() -> Length {
    scx_num::units::coincident(res(), acc()[0], acc()[1])
}

/// The pin's `tpipe` walls: an R=2 cylinder along z and an r=1.5 one along y, crossing at
/// right angles, each over a whole turn (`u` is arc length). Unequal radii, so a quartic: no closed form (`General`).
fn tpipe() -> [(Surface, Extent2d); 2] {
    let pipe = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let branch = Cylinder::new(
        frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        mm(1.5),
        Sense::Forward,
    )
    .unwrap();
    [
        (
            Surface::Cylinder(pipe),
            Extent2d::from_bounds(0.0, -10.0, TAU * 2.0, 10.0).unwrap(),
        ),
        (
            Surface::Cylinder(branch),
            Extent2d::from_bounds(0.0, 0.0, TAU * 1.5, 10.0).unwrap(),
        ),
    ]
}

/// A NURBS sphere of radius 3 (its exact rational form) against a plane through it: a
/// NURBS side has no closed form here.
fn nurbs_sphere_and_plane() -> [(Surface, Extent2d); 2] {
    let s = Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let n = s.to_nurbs(&e).unwrap();
    let p = Plane::new(frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    [
        (Surface::Nurbs(Arc::new(n)), e),
        (
            Surface::Plane(p),
            Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
        ),
    ]
}

/// A pair with both sides as their NURBS images: no implicit form on either side, so the
/// field path (row `SM6a`) does not apply and the pair waits for the march (row `SM7`).
fn as_nurbs(pair: [(Surface, Extent2d); 2]) -> [(Surface, Extent2d); 2] {
    pair.map(|(s, e)| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e))
}

/// The pairs the general method marches (row SM7): NURBS against NURBS.
fn marched_pairs() -> [[(Surface, Extent2d); 2]; 2] {
    [as_nurbs(tpipe()), as_nurbs(nurbs_sphere_and_plane())]
}

fn run(
    pair: &[(Surface, Extent2d); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let [(a, ae), (b, be)] = pair;
    intersect(a, ae, b, be, acc(), res(), zone(), budget, stop)
}

/// Points of the answer's branches: eight per span of each curve, and its ends.
fn points(t: &Traced) -> Vec<Point3> {
    t.branches
        .iter()
        .flat_map(|b| {
            let mut ks = b.curve.knots().to_vec();
            ks.dedup();
            let mut ts: Vec<f64> = ks
                .iter()
                .zip(ks.iter().skip(1))
                .flat_map(|(&a, &b)| (0..8).map(move |i| a + (b - a) * f64::from(i) / 8.0))
                .collect();
            ts.extend(ks.last());
            ts.into_iter().map(move |u| {
                let [x, y, z] = b.curve.point(u, scx_nurbs::Approach::Above).unwrap();
                Point3::new(x, y, z)
            })
        })
        .collect()
}

/// How far `p` lies from the pair's two surfaces, by their closed forms (`tpipe` first,
/// then `nurbs_sphere_and_plane`).
fn off(which: usize, p: Point3) -> f64 {
    if which == 0 {
        let (r, q) = (
            (p.x * p.x + p.y * p.y).sqrt(),
            (p.x * p.x + p.z * p.z).sqrt(),
        );
        (r - 2.0).abs().max((q - 1.5).abs())
    } else {
        let r = (p.x * p.x + p.y * p.y + p.z * p.z).sqrt();
        (r - 3.0).abs().max((p.z - 1.0).abs())
    }
}

#[test]
fn a_general_pair_is_marched_onto_its_curve() {
    for (which, pair) in marched_pairs().into_iter().enumerate() {
        let mut budget = Budget::unlimited();
        let t = run(&pair, &mut budget, &Stop::new()).unwrap();
        // tpipe: two loops, each across the seam of both cylinders' uv; the sphere and the
        // plane: one circle.
        assert!(!t.branches.is_empty());
        for p in points(&t) {
            assert!(off(which, p) <= 1e-8, "{p:?}");
        }
        // The pair of pieces, each piece pair's proofs and the steps were charged.
        assert!(budget.used() > 1);
    }
}

#[test]
fn a_march_that_meets_no_seed_at_the_rim_is_stalled_there() {
    // Two NURBS planes crossing in the line x = 0.3, z = 0, given only the seed at its
    // y = -1 end: the march crosses the square and reaches the rim at y = 1 with no seed
    // there, so it has left what the survey proved.
    let flat = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let n = Plane::new(frame(o, z, x)).to_nurbs(&e).unwrap();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    let (a, ae) = flat([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (b, be) = flat([0.3, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let mut budget = Budget::unlimited();
    let survey =
        super::Survey::new(&a, &ae, &b, &be, acc(), res(), &mut budget, &Stop::new()).unwrap();
    let plans = survey.plans(&mut budget, &Stop::new()).unwrap();
    let mut seeds: Vec<super::Seed> = plans.iter().flat_map(|p| p.seeds.clone()).collect();
    seeds.sort_by(|p, q| p.point.y.total_cmp(&q.point.y));
    assert_eq!(seeds.len(), 2, "{plans:?}");
    seeds.truncate(1);
    let tol = survey.candidates().tolerance();
    let e = super::march::march(
        [&a, &b],
        [&ae, &be],
        &seeds,
        &[],
        &[],
        &[],
        tol,
        1e-9,
        None,
        None,
        false,
        super::march::Rule::CERTIFIED,
        &mut budget,
        &Stop::new(),
    )
    .err()
    .unwrap();
    let SsiError::Stalled { at, step } = e else {
        panic!("{e:?}")
    };
    assert!((at - Point3::new(0.3, 1.0, 0.0)).length() <= 1e-9, "{at:?}");
    assert!(step.mm() > 0.0);
    // With both seeds, one branch from rim to rim.
    let t = intersect(
        &a,
        &ae,
        &b,
        &be,
        acc(),
        res(),
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
}

#[test]
fn a_shallow_exit_short_of_the_corner_ends_at_the_corner_seed() {
    // The pin's `short_of_shallow_crossing` at the march's rim exit. Two NURBS planes meet
    // in a line that leaves the square z = 0 across its rim y = 1 at x = 0.3, at a shallow
    // angle (slope 0.01 to the rim). The far seed is the corner as another solve would put
    // it: on the rim, `gap` past the exit along it, so off the line by gap sin(theta) and
    // past the seed coincidence of the exit. Without it the march stalls at the exit.
    let s: f64 = 0.01;
    let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let a = Surface::Nurbs(Arc::new(
        Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
            .to_nurbs(&e)
            .unwrap(),
    ));
    // B holds the line through (0.3, 1, 0) along (1, -s, 0), tilted 45 degrees about it;
    // its v axis is k (-dy, dx, -1).
    let len = (1.0 + s * s).sqrt();
    let (dx, dy) = (1.0 / len, -s / len);
    let k = core::f64::consts::FRAC_1_SQRT_2;
    let be = Extent2d::from_bounds(-1.0, -1.0, 2.0, 1.0).unwrap();
    let bf = frame(
        [0.3, 1.0, 0.0],
        [s / len * k, 1.0 / len * k, k],
        [dx, dy, 0.0],
    );
    let b = Surface::Nurbs(Arc::new(Plane::new(bf).to_nurbs(&be).unwrap()));
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let survey = super::Survey::new(&a, &e, &b, &be, acc(), res(), &mut budget, &stop).unwrap();
    let plans = survey.plans(&mut budget, &stop).unwrap();
    let mut seeds: Vec<super::Seed> = plans.iter().flat_map(|p| p.seeds.clone()).collect();
    seeds.sort_by(|p, q| q.point.x.total_cmp(&p.point.x));
    assert_eq!(seeds.len(), 2, "{plans:?}");
    let tol = survey.candidates().tolerance();
    // the exit seed, moved `gap` along the rim past the exit: off the line by gap * s
    let exit = seeds.pop().unwrap();
    assert!(
        (exit.point - Point3::new(0.3, 1.0, 0.0)).length() <= 1e-9,
        "{exit:?}"
    );
    let gap = 0.5 * tol / s;
    assert!(gap > super::march::NEAR * tol);
    let p = Point3::new(0.3 - gap, 1.0, 0.0);
    let q = p - Point3::new(0.3, 1.0, 0.0);
    let ub = scx_num::vector2d::Point2::new(q.x * dx + q.y * dy, (q.y * dx - q.x * dy) * k);
    let corner = super::Seed::found(p, [scx_num::vector2d::Point2::new(p.x, p.y), ub], exit.site);
    let walk = |seeds: &[super::Seed], budget: &mut Budget| {
        super::march::march(
            [&a, &b],
            [&e, &be],
            seeds,
            &[],
            &[],
            &[],
            tol,
            1e-9,
            None,
            None,
            false,
            super::march::Rule::CERTIFIED,
            budget,
            &stop,
        )
    };
    // Past the reach of 2 tol / sin(theta) the seed is another point: the march stalls.
    let far = Point3::new(0.3 - 5.0 * gap, 1.0, 0.0);
    let fq = far - Point3::new(0.3, 1.0, 0.0);
    let fb = scx_num::vector2d::Point2::new(fq.x * dx + fq.y * dy, (fq.y * dx - fq.x * dy) * k);
    let beyond = super::Seed::found(
        far,
        [scx_num::vector2d::Point2::new(far.x, far.y), fb],
        exit.site,
    );
    let stalled = walk(&[seeds[0], beyond], &mut budget).err().unwrap();
    assert!(matches!(stalled, SsiError::Stalled { .. }), "{stalled:?}");
    // Within it, the arc ends at the corner seed.
    let m = walk(&[seeds[0], corner], &mut budget).unwrap();
    let ends: Vec<Point3> = m
        .branches
        .iter()
        .flat_map(|b| {
            let ks = b.curve.knots();
            [ks[0], ks[ks.len() - 1]].map(|u| {
                let [x, y, z] = b.curve.point(u, scx_nurbs::Approach::Above).unwrap();
                Point3::new(x, y, z)
            })
        })
        .collect();
    // the end is the corner seed's point (between its two surfaces' points, each within
    // the coincidence of it), not the exit
    assert!(
        ends.iter().any(|e| (*e - p).length() <= tol),
        "{ends:?} {p:?}"
    );
}

#[test]
fn the_budget_is_charged_before_the_stop_is_polled() {
    let pair = tpipe();
    let mut none = Budget::new(0);
    assert_eq!(
        run(&pair, &mut none, &Stop::new()),
        Err(SsiError::Budget(Exhausted { limit: 0 }))
    );
    assert_eq!(none.used(), 1);
    let stop = Stop::new();
    stop.set();
    // Out of budget and stopped: the budget answers, as the global solver orders them.
    assert_eq!(
        run(&pair, &mut Budget::new(0), &stop),
        Err(SsiError::Budget(Exhausted { limit: 0 }))
    );
    let mut one = Budget::new(1);
    assert_eq!(run(&pair, &mut one, &stop), Err(SsiError::Stopped));
    assert_eq!(one.used(), 1);
}

#[test]
fn closed_forms_answer_first_and_spend_nothing() {
    // A plane through a sphere: a circle, in closed form, even with no budget and the flag
    // set.
    let s = Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let p = Plane::new(frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let pe = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap();
    let (sa, sb) = (Surface::Sphere(s), Surface::Plane(p));
    let stop = Stop::new();
    stop.set();
    let mut none = Budget::new(0);
    let answer =
        crate::intersect(&sa, &se, &sb, &pe, acc(), res(), zone(), &mut none, &stop).unwrap();
    assert!(matches!(answer, Answer::Closed(_)), "{answer:?}");
    assert_eq!(none.used(), 0);
    // A pair with no closed form goes on to the general method, which charges and marches.
    let [(a, ae), (b, be)] = as_nurbs(tpipe());
    let mut budget = Budget::unlimited();
    let answer = crate::intersect(
        &a,
        &ae,
        &b,
        &be,
        acc(),
        res(),
        zone(),
        &mut budget,
        &Stop::new(),
    );
    let Ok(Answer::Traced(t)) = answer else {
        panic!("{answer:?}")
    };
    assert_eq!(
        t,
        run(&as_nurbs(tpipe()), &mut Budget::unlimited(), &Stop::new()).unwrap()
    );
    assert!(budget.used() > 1);
}

#[test]
fn the_answer_is_the_same_bits_every_run_and_under_any_budget_that_suffices() {
    for pair in marched_pairs() {
        let bits = |budget: &mut Budget| {
            let t = run(&pair, budget, &Stop::new()).unwrap();
            points(&t)
                .iter()
                .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
                .collect::<Vec<_>>()
        };
        let mut used = Budget::unlimited();
        let first = bits(&mut used);
        assert_eq!(bits(&mut Budget::unlimited()), first);
        assert_eq!(bits(&mut Budget::new(used.used())), first);
    }
}

/// The kept cells give the bits, the work and the cut of the cells worked out again (row
/// PF3428): each marched pair, also moved far off (into a local frame), asked with one store
/// in both orders, against [`intersect`] each time.
#[test]
fn kept_cells_give_the_same_answer_work_and_cut() {
    let far = scx_num::math::Affine::translation(Vec3::new(4.0e5, -3.0e5, 2.5e5));
    let moved = |pair: [(Surface, Extent2d); 2]| {
        pair.map(|(s, e)| {
            let (m, map) = s.transformed(&far).unwrap();
            assert_eq!(map, scx_surface::UvMap::IDENTITY);
            (m, e)
        })
    };
    let bits = |t: &Traced| {
        points(t)
            .iter()
            .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .collect::<Vec<_>>()
    };
    for pair in marched_pairs()
        .into_iter()
        .flat_map(|p| [p.clone(), moved(p)])
    {
        let [(a, ae), (b, be)] = &pair;
        let mut kept = super::KeptCells::new();
        // The second order finds the first's cells kept.
        for [(x, xe), (y, ye)] in [[(a, ae), (b, be)], [(b, be), (a, ae)]] {
            let mut plain = Budget::unlimited();
            let want =
                intersect(x, xe, y, ye, acc(), res(), zone(), &mut plain, &Stop::new()).unwrap();
            let mut used = Budget::unlimited();
            let got = super::intersect_kept(
                x,
                xe,
                y,
                ye,
                acc(),
                res(),
                zone(),
                &mut kept,
                &mut used,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(bits(&got), bits(&want));
            assert_eq!(used.used(), plain.used());
            // One unit short: cut where the plain call is cut.
            let short = plain.used() - 1;
            let (mut b0, mut b1) = (Budget::new(short), Budget::new(short));
            let alone = intersect(x, xe, y, ye, acc(), res(), zone(), &mut b0, &Stop::new());
            let with = super::intersect_kept(
                x,
                xe,
                y,
                ye,
                acc(),
                res(),
                zone(),
                &mut kept,
                &mut b1,
                &Stop::new(),
            );
            assert_eq!(format!("{:?}", with.err()), format!("{:?}", alone.err()));
            assert_eq!(b1.used(), b0.used());
        }
        // One entry a surface: each is asked over one extent, in one frame.
        assert_eq!(kept.len(), 2);
    }
}

/// PF4814: the Boolean's crossing ask with kept cells ([`super::intersect_crossing_kept`])
/// gives the bits, the work, the mark and the cut of [`super::intersect_crossing_under`]
/// under each mode: each marched pair, also moved far off (into a local frame), asked twice in
/// both orders on one store, the later asks reading what the first kept.
#[test]
fn kept_crossing_asks_give_the_same_answer_work_mark_and_cut() {
    use scx_num::cert::Proofs;
    let far = scx_num::math::Affine::translation(Vec3::new(4.0e5, -3.0e5, 2.5e5));
    let bits = |t: &Traced| {
        points(t)
            .iter()
            .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .collect::<Vec<_>>()
    };
    let gaps = [Length::ZERO; 2];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for pair in marched_pairs().into_iter().flat_map(|p| {
            let moved = p.clone().map(|(s, e)| (s.transformed(&far).unwrap().0, e));
            [p, moved]
        }) {
            let [(a, ae), (b, be)] = &pair;
            let mut kept = super::KeptCells::new();
            for _ in 0..2 {
                for [(x, xe), (y, ye)] in [[(a, ae), (b, be)], [(b, be), (a, ae)]] {
                    let mut plain = Budget::unlimited();
                    let want = super::intersect_crossing_under(
                        x,
                        xe,
                        y,
                        ye,
                        acc(),
                        gaps,
                        &[],
                        res(),
                        zone(),
                        false,
                        proofs,
                        &mut plain,
                        &Stop::new(),
                    )
                    .unwrap();
                    let mut used = Budget::unlimited();
                    let got = super::intersect_crossing_kept(
                        x,
                        xe,
                        y,
                        ye,
                        acc(),
                        gaps,
                        &[],
                        res(),
                        zone(),
                        false,
                        proofs,
                        &mut kept,
                        &mut used,
                        &Stop::new(),
                    )
                    .unwrap();
                    assert_eq!(got.is_sampled(), want.is_sampled());
                    let ((got, got_owed), (want, want_owed)) =
                        (got.settle_with(|_| {}), want.settle_with(|_| {}));
                    assert_eq!(bits(&got), bits(&want));
                    assert_eq!((got.owed, got_owed), (want.owed, want_owed));
                    assert_eq!(used.used(), plain.used());
                    // One unit short: cut where the plain ask is cut.
                    let short = plain.used() - 1;
                    let (mut b0, mut b1) = (Budget::new(short), Budget::new(short));
                    let alone = super::intersect_crossing_under(
                        x,
                        xe,
                        y,
                        ye,
                        acc(),
                        gaps,
                        &[],
                        res(),
                        zone(),
                        false,
                        proofs,
                        &mut b0,
                        &Stop::new(),
                    );
                    let with = super::intersect_crossing_kept(
                        x,
                        xe,
                        y,
                        ye,
                        acc(),
                        gaps,
                        &[],
                        res(),
                        zone(),
                        false,
                        proofs,
                        &mut kept,
                        &mut b1,
                        &Stop::new(),
                    );
                    assert_eq!(format!("{:?}", with.err()), format!("{:?}", alone.err()));
                    assert_eq!(b1.used(), b0.used());
                }
            }
            // One entry a surface: each is asked over one extent, in one frame.
            assert_eq!(kept.len(), 2, "{proofs:?}");
        }
    }
}

/// PF3625: each surface moved into the pair's local frame is kept with the store and read
/// again by the pair's later asks in that frame, and each NURBS side's window moved onto its
/// knots likewise; the answer is the bits of [`intersect`] at every ask. Each marched pair
/// moved far off (so a frame is used), asked three times in each order on one store: one
/// moved copy a surface, one window a NURBS side. (A dense net was copied and moved again
/// for every ask, thousands of asks a face pair on a fuselage skin.)
#[test]
fn kept_moves_and_windows_give_the_same_answer() {
    let far = scx_num::math::Affine::translation(Vec3::new(4.0e5, -3.0e5, 2.5e5));
    let bits = |t: &Traced| {
        points(t)
            .iter()
            .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .collect::<Vec<_>>()
    };
    for pair in marched_pairs() {
        let [(a, ae), (b, be)] = pair.map(|(s, e)| (s.transformed(&far).unwrap().0, e));
        let nurbs = [&a, &b]
            .iter()
            .filter(|s| matches!(s, Surface::Nurbs(_)))
            .count();
        let mut kept = super::KeptCells::new();
        for _ in 0..3 {
            for [(x, xe), (y, ye)] in [[(&a, &ae), (&b, &be)], [(&b, &be), (&a, &ae)]] {
                let want = intersect(
                    x,
                    xe,
                    y,
                    ye,
                    acc(),
                    res(),
                    zone(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let got = super::intersect_kept(
                    x,
                    xe,
                    y,
                    ye,
                    acc(),
                    res(),
                    zone(),
                    &mut kept,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(bits(&got), bits(&want));
            }
        }
        assert_eq!(kept.store.moved.len(), 2);
        assert!(kept.store.moved.values().all(Option::is_some));
        assert_eq!(kept.store.knotted.len(), nurbs);
    }
}

#[test]
fn swapping_the_operands_gives_the_same_points() {
    // NURBS against NURBS is marched in one order of the operands: the same points either
    // way, each branch reversed.
    for pair in marched_pairs() {
        let [p, q] = pair;
        let fwd = run(
            &[p.clone(), q.clone()],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let rev = run(&[q, p], &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(fwd.branches.len(), rev.branches.len());
        for (x, y) in fwd.branches.iter().zip(&rev.branches) {
            let mut back = y.curve.points().to_vec();
            back.reverse();
            assert_eq!(x.curve.points(), &back[..]);
        }
    }
}

#[test]
fn every_cause_has_a_kind_a_name_and_a_line() {
    let at = Point3::new(1.0, 2.0, 3.0);
    let cases = [
        (
            SsiError::Unresolved { at, size: mm(0.5) },
            ErrorKind::Unsupported,
            "ssi_unresolved",
            "a region of size 0.5 at (1, 2, 3) is neither proved apart nor loop-free",
        ),
        (
            SsiError::Stalled { at, step: mm(1e-9) },
            ErrorKind::Unsupported,
            "ssi_stalled",
            "the march stalled at (1, 2, 3) with a step of 0.000000001",
        ),
        (
            SsiError::Singular {
                at,
                kind: SingularKind::DegenerateForm,
            },
            ErrorKind::Unsupported,
            "ssi_singular",
            "a contact whose relative curvature form is singular at (1, 2, 3)",
        ),
        (
            SsiError::Singular {
                at,
                kind: SingularKind::HighOrderTangency,
            },
            ErrorKind::Unsupported,
            "ssi_singular",
            "a tangent curve of contact order above 2 at (1, 2, 3)",
        ),
        (
            SsiError::Uncertified { at },
            ErrorKind::Unsupported,
            "ssi_uncertified",
            "a span through (1, 2, 3) could not be certified",
        ),
        (
            SsiError::Refuted { at, gap: mm(0.5) },
            ErrorKind::Unsupported,
            "ssi_refuted",
            "a crossing curve at (1, 2, 3) is 0.5 off one of its surfaces, past its bound",
        ),
        (
            SsiError::Untraced { at },
            ErrorKind::Unsupported,
            "ssi_untraced",
            "a tangential contact at (1, 2, 3) is not traced",
        ),
        (
            SsiError::Procedural { operand: 1 },
            ErrorKind::Unsupported,
            "ssi_procedural",
            "operand 1 is a procedural surface, not yet intersected in general",
        ),
        (
            SsiError::Budget(Exhausted { limit: 7 }),
            ErrorKind::Exhausted,
            "budget_exhausted",
            "the work budget of 7 units ran out",
        ),
        (
            SsiError::Stopped,
            ErrorKind::Cancelled,
            "stopped",
            "the caller stopped the operation",
        ),
    ];
    for (e, kind, name, line) in cases {
        assert_eq!(
            (e.kind(), e.name(), e.to_string().as_str()),
            (kind, name, line)
        );
        let named = matches!(
            e,
            SsiError::Procedural { .. } | SsiError::Budget(_) | SsiError::Stopped
        );
        assert_eq!(e.at(), if named { None } else { Some(at) });
    }
    assert_eq!(SingularKind::DegenerateForm.name(), "degenerate_form");
    assert_eq!(
        SingularKind::HighOrderTangency.name(),
        "high_order_tangency"
    );
}

#[test]
fn budget_and_stop_causes_convert_with_the_question_mark() {
    fn charge(budget: &mut Budget, stop: &Stop) -> Result<(), SsiError> {
        budget.charge(1)?;
        stop.check()?;
        Ok(())
    }
    assert_eq!(
        charge(&mut Budget::new(0), &Stop::new()),
        Err(SsiError::Budget(Exhausted { limit: 0 }))
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(charge(&mut Budget::new(1), &stop), Err(SsiError::Stopped));
    assert_eq!(SsiError::from(Stopped), SsiError::Stopped);
    assert_eq!(charge(&mut Budget::new(1), &Stop::new()), Ok(()));
}

#[test]
fn a_certificate_becomes_records_with_the_callers_keys() {
    let reads = Reads::new(&[1, 2, 3]).unwrap();
    let c = Certificate {
        curve: CurveBound::ToIntersection(mm(1e-7)),
        on_surface: [OnSurface::Exact, OnSurface::Within(mm(2e-7))],
        away: None,
        definitions: None,
        walls: None,
        read: None,
    };
    let curve = c.curve.cert(reads);
    assert_eq!(
        (curve.claim, curve.bound, curve.method, curve.reads),
        (
            Claim::CurveToIntersection,
            mm(1e-7),
            Method::Krawczyk,
            reads
        )
    );
    // A contact claims the surfaces alone, and so does a curve joined from one of each.
    let touch = CurveBound::ToSurfaces(mm(5e-8));
    let on = touch.cert(reads);
    assert_eq!(
        (on.claim, on.bound, on.method, on.reads),
        (Claim::CurveOnSurfaces, mm(5e-8), Method::Bernstein, reads)
    );
    assert_eq!(c.curve.join(touch), CurveBound::ToSurfaces(mm(1e-7)));
    assert_eq!(touch.join(c.curve), CurveBound::ToSurfaces(mm(1e-7)));
    assert_eq!(c.curve.join(c.curve), c.curve);
    // An exact pcurve carries no record; a fitted one its enclosure.
    assert_eq!(c.on_surface[0].cert(reads), None);
    let p = c.on_surface[1].cert(reads).unwrap();
    assert_eq!(
        (p.claim, p.bound, p.method),
        (Claim::PcurveOnSurface, mm(2e-7), Method::Interval)
    );
}

#[test]
fn an_empty_trace_is_the_proof_of_no_meeting() {
    assert!(Traced::default().is_empty());
}

/// PF1102's invariant: where the march ran from a proved crossing node, a march that comes
/// back with no branch keeps the field path's refusal, never an empty answer; without such
/// a node an empty march is the answer. A cut passes through; any other march refusal
/// keeps the field path's.
#[test]
fn a_proved_crossing_marched_to_no_branch_keeps_the_refusal() {
    let e = SsiError::Unresolved {
        at: Point3::new(1.0, 2.0, 3.0),
        size: mm(1e-5),
    };
    let other = SsiError::Unresolved {
        at: Point3::new(0.0, 0.0, 0.0),
        size: mm(1.0),
    };
    assert_eq!(super::kept(true, Ok(Traced::default()), e), Err(e));
    assert_eq!(
        super::kept(false, Ok(Traced::default()), e),
        Ok(Traced::default())
    );
    for crossing in [false, true] {
        assert_eq!(super::kept(crossing, Err(other), e), Err(e));
        assert_eq!(
            super::kept(crossing, Err(SsiError::Stopped), e),
            Err(SsiError::Stopped)
        );
        let cut = SsiError::Budget(Exhausted { limit: 3 });
        assert_eq!(super::kept(crossing, Err(cut), e), Err(cut));
    }
}

mod algebraic;
mod apart;
mod band_astride;
mod corner_graze;
mod curve_kind;
mod extrusion_corner;
mod field;
mod form_runs;
mod interior;
mod knot_fork;
mod knot_line_graze;
mod knot_saddle;
mod leave_found;
mod node_join;
mod plane;
mod pole_floor;
mod pole_limit;
mod region;
mod rim_contact;
mod rim_corner;
mod rim_curves;
mod rim_foot;
mod rim_graze;
mod rim_leave;
mod rim_lost;
mod rim_point;
mod rim_saddle;
mod rim_seed;
mod rim_sliver;
mod rim_start;
mod rim_touch;
mod rims;
mod saddles;
mod seam_cut_span;
mod seam_tangency;
mod shared;
mod shoulder_off;
mod slot_corner;
mod survey_ceiling;
mod tangent;
mod through_share;
mod tiny_windows;
mod tube_top;

/// A procedural operand is refused at once by name, either side, with nothing spent.
#[test]
fn a_procedural_operand_is_refused_before_any_work() {
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_surface::{Procedural, Revolution};
    let g =
        Curve::Line(Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.5, 1.0)).unwrap());
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let p = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let pe = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 0.5],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let qe = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap();
    for (pair, operand) in [
        ([(p.clone(), pe), (plane.clone(), qe)], 0),
        ([(plane, qe), (p, pe)], 1),
    ] {
        let mut budget = Budget::new(1_000);
        let e = run(&pair, &mut budget, &Stop::new());
        assert_eq!(e, Err(SsiError::Procedural { operand }));
        assert_eq!(budget.used(), 0);
    }
}

/// A straight cut far longer than the plane face it crosses (`QK3c`, difftest
/// `sweeps/4683-cut-mirrored-loft-with-tilted-last-section#6`): the flat NURBS side's
/// branch can be one span with both ends far outside the face, and that span passes
/// through it. The cut across the face is kept, within the face's `y` range.
#[test]
fn a_span_through_the_far_face_with_both_ends_outside_is_kept() {
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let fe = Extent2d::from_bounds(-300.0, -300.0, 300.0, 300.0).unwrap();
    let n = Surface::Plane(flat).to_nurbs(&fe).unwrap();
    let wall = Plane::new(frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    let pair = [
        (Surface::Nurbs(Arc::new(n)), fe),
        (
            Surface::Plane(wall),
            Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap(),
        ),
    ];
    let t = run(&pair, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(t.branches.len(), 1);
    let ps = points(&t);
    assert!(
        ps.iter()
            .all(|p| p.x.abs() < 1e-6 && p.z.abs() < 1e-6 && p.y.abs() <= 10.0 + 1e-6)
    );
    let (lo, hi) = ps
        .iter()
        .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.y), h.max(p.y)));
    assert!(lo < -10.0 + 1e-6 && hi > 10.0 - 1e-6, "{lo} {hi}");
}

/// The pair of the touched-rim tests: the NURBS plane z = 0 over x in [-2, 2], y in [0, 3],
/// and a NURBS cylinder of radius 1 about the line x = 0, y = 1 (its u arc length from the
/// bottom line y = 0), over half a turn. They meet in the half circle from (0, 0, 0) to
/// (0, 2, 0): it leaves the cylinder's extent across its rims u = 0 and u = pi, and at
/// (0, 0, 0) it touches the plane's rim y = 0, running along it there (row PF1545: a
/// crease ending where its round's rail crosses a sharp edge runs along that edge).
fn touched_rim_pair() -> [(Surface, Extent2d); 2] {
    let pe = Extent2d::from_bounds(-2.0, 0.0, 2.0, 3.0).unwrap();
    let plane = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let cylinder = Cylinder::new(
        frame([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let ce = Extent2d::from_bounds(0.0, -1.0, core::f64::consts::PI, 1.0).unwrap();
    as_nurbs([
        (Surface::Plane(plane), pe),
        (Surface::Cylinder(cylinder), ce),
    ])
}

/// The branch's two end points.
fn ends(branch: &super::Branch) -> [Point3; 2] {
    let ks = branch.curve.knots();
    [ks[0], ks[ks.len() - 1]].map(|u| {
        let [x, y, z] = branch.curve.point(u, scx_nurbs::Approach::Above).unwrap();
        Point3::new(x, y, z)
    })
}

#[test]
fn a_curve_touching_a_rim_at_its_corner_is_marched_from_the_corner() {
    // The curve runs along the plane's rim y = 0 at its end: its velocity across the rim is
    // nothing there, so the way in is the cylinder rim's alone, and the steps beside the
    // touch do not leave across it.
    let pair = touched_rim_pair();
    let mut budget = Budget::unlimited();
    let t = run(&pair, &mut budget, &Stop::new()).unwrap();
    let [branch] = t.branches.as_slice() else {
        panic!("{:?}", t.branches);
    };
    assert!(
        matches!(branch.certificate.curve, CurveBound::ToIntersection(_)),
        "{:?}",
        branch.certificate
    );
    let tol = zone().mm();
    let mut got = ends(branch);
    got.sort_by(|p, q| p.y.total_cmp(&q.y));
    assert!(
        (got[0] - Point3::new(0.0, 0.0, 0.0)).length() <= tol,
        "{got:?}"
    );
    assert!(
        (got[1] - Point3::new(0.0, 2.0, 0.0)).length() <= tol,
        "{got:?}"
    );
    for p in points(&t) {
        let r = (p.x * p.x + (p.y - 1.0) * (p.y - 1.0)).sqrt();
        assert!((r - 1.0).abs().max(p.z.abs()) <= tol, "{p:?}");
    }
}

#[test]
fn a_seed_beside_a_touched_rim_is_inside_not_on_the_rim() {
    // A seed on the curve a little way from the touch, within the seed coincidence of the
    // plane's rim y = 0 (the circle is 1 - cos(phi) off it) but far past the seeds' reach
    // from the touch: the curve does not leave there, so the seed is an inner point the
    // arc from the corner passes, not an end of its own.
    let pair = touched_rim_pair();
    let [(a, ae), (b, be)] = &pair;
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let survey = super::Survey::new(a, ae, b, be, acc(), res(), &mut budget, &stop).unwrap();
    let plans = survey.plans(&mut budget, &stop).unwrap();
    let seeds: Vec<super::Seed> = plans.iter().flat_map(|p| p.seeds.clone()).collect();
    let tol = survey.candidates().tolerance();
    let phi = (2.0 * tol).sqrt();
    let (sin, cos) = scx_num::fmath::sin_cos(phi);
    let depth = 1.0 - cos;
    assert!(depth < super::march::NEAR * tol && phi > 64.0 * super::march::NEAR * tol);
    let p = Point3::new(sin, depth, 0.0);
    let uv = [
        scx_num::vector2d::Point2::new(p.x, p.y),
        scx_num::vector2d::Point2::new(phi, 0.0),
    ];
    let site = seeds.first().unwrap().site;
    let mut all = seeds.clone();
    all.push(super::Seed::found(p, uv, site));
    let m = super::march::march(
        [a, b],
        [ae, be],
        &all,
        &[],
        &[],
        &[],
        tol,
        1e-9,
        None,
        None,
        false,
        super::march::Rule::CERTIFIED,
        &mut budget,
        &stop,
    )
    .unwrap();
    let [branch] = m.branches.as_slice() else {
        panic!("{:?}", m.branches);
    };
    let mut got = ends(branch);
    got.sort_by(|p, q| p.y.total_cmp(&q.y));
    assert!(
        (got[0] - Point3::new(0.0, 0.0, 0.0)).length() <= tol,
        "{got:?}"
    );
    assert!(
        (got[1] - Point3::new(0.0, 2.0, 0.0)).length() <= tol,
        "{got:?}"
    );
}

/// Row PF3607: a net whose `u` knots hold four distinct values within a few ulps of 0.25
/// (SolidCraft's aircraft cutter, a loft's joined spans, has such runs) leaves pieces of no
/// width between them. A plane's curve crossing that knot line passes through them one edge
/// at a time; every one of their edges is within the slack of the crossing, and the link
/// took the match across the edge by its line's value, bit for bit, where it refused
/// `Unresolved` at the crossing (size the port's slack, 1.5e-8 on the cutter).
#[test]
fn a_plane_crosses_knots_within_ulps_of_one_another() {
    crosses_knots_within_ulps(false);
    crosses_knots_within_ulps(true);
}

/// [`a_plane_crosses_knots_within_ulps_of_one_another`] with the knots in `u` (the curve
/// crossing a line of constant `u`), or with the hump turned over its diagonal, the knots in
/// `v`.
fn crosses_knots_within_ulps(in_v: bool) {
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    // A bicubic hump over 10 x 10, `x = 10 u` and `y = 10 v` exactly.
    let mut points = Vec::new();
    for i in 0..4_u32 {
        for j in 0..4_u32 {
            let (x, y) = (10.0 * f64::from(i) / 3.0, 10.0 * f64::from(j) / 3.0);
            let (x, y) = if in_v { (y, x) } else { (x, y) };
            points.push([
                x,
                y,
                2.0 - 0.04 * (x - 5.0) * (x - 5.0) - 0.02 * (y - 5.0) * (y - 5.0),
            ]);
        }
    }
    let mut s =
        NurbsSurface::new(clamped(), clamped(), Net::new(4, 4, points).unwrap(), None).unwrap();
    for t in [
        0.249_999_999_999_998_4,
        0.250_000_000_000_000_83,
        0.250_000_000_000_001_1,
        0.250_000_000_000_001_94,
    ] {
        s = s
            .insert_knot(if in_v { ParamAxis::V } else { ParamAxis::U }, t, 1)
            .unwrap();
    }
    let net = Surface::Nurbs(Arc::new(s));
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The plane `x = y / 2 + 1/2`, standing on the hump: it crosses `u = 0.25` at `y = 4`.
    let normal = Vec3::new(1.0, -0.5, 0.0);
    let plane = Surface::Plane(Plane::new(frame(
        [0.5, 0.0, 0.0],
        [1.0, -0.5, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let pe = Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
    let t = intersect(
        &plane,
        &pe,
        &net,
        &ne,
        acc(),
        Resolution::default(),
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // One curve, from the hump's `v = 0` rim to its `v = 1` rim, on the plane and the hump.
    let [b] = t.branches.as_slice() else {
        panic!("{:?}", t.branches.len());
    };
    let d = b.curve.domain();
    let mut ys = Vec::new();
    for i in 0..=32 {
        let at = d.min() + (d.max() - d.min()) * f64::from(i) / 32.0;
        let side = if i == 32 {
            Approach::Below
        } else {
            Approach::Above
        };
        let [x, y, z] = b.curve.point(at, side).unwrap();
        let off_plane =
            (Point3::new(x, y, z) - Point3::new(0.5, 0.0, 0.0)).dot(normal) / normal.length();
        let uv = if in_v { [y, x] } else { [x, y] };
        let dome = net.point(scx_num::vector2d::Point2::new(uv[0] / 10.0, uv[1] / 10.0));
        assert!(
            off_plane.abs() <= 1e-6 && (z - dome.z).abs() <= 1e-6,
            "{x} {y} {z}"
        );
        ys.push(y);
    }
    let (lo, hi) = ys
        .iter()
        .fold((f64::MAX, f64::MIN), |(l, h), y| (l.min(*y), h.max(*y)));
    assert!(lo.abs() <= 1e-6 && (hi - 10.0).abs() <= 1e-6, "{lo} {hi}");
}

/// Row PF3955: the sampled march a caller only reads ([`super::March::sampled`], the room
/// check's) leaves its branches as traced, while the sampled rule whose answer is written
/// (the Boolean's, [`super::Rule::sampled`]) compacts them; both trace the same branches,
/// each on its curve. The read march is seeded at the pin's start points (`Rule::by_leaves`)
/// and the written one at the survey's, so the two traces start apart and their knots are
/// not compared (row PF3955 slice 2).
#[test]
fn a_queried_sampled_march_is_the_sampled_one_left_uncompacted() {
    use scx_num::cert::{DecisionSite, Proofs};
    let pairs = [
        tpipe(),
        as_nurbs(tpipe()),
        as_nurbs(nurbs_sphere_and_plane()),
    ];
    for (k, pair) in pairs.iter().enumerate() {
        let [(a, ae), (b, be)] = pair;
        let ask = |rule: super::Rule, budget: &mut Budget| {
            super::moved(
                a,
                ae,
                b,
                be,
                acc(),
                None,
                &[],
                res(),
                zone(),
                false,
                false,
                None,
                rule,
                budget,
                &Stop::new(),
            )
            .map(|(t, _)| t)
            .map_err(super::Refusal::from)
        };
        let [written, read] = [false, true].map(|queried| {
            Proofs::Sample
                .fork_decision(
                    DecisionSite::MarchCert,
                    &mut Budget::unlimited(),
                    (),
                    |_, ()| -> Result<Traced, super::Refusal> {
                        unreachable!("Sample takes the arm")
                    },
                    |budget, lic, ()| {
                        let rule = if queried {
                            assert!(!super::Rule::queried(lic).compacts());
                            super::March::sampled(lic).0
                        } else {
                            assert!(super::Rule::sampled(lic).compacts());
                            super::Rule::sampled(lic)
                        };
                        assert!(rule.samples());
                        ask(rule, budget).map(|t| lic.unproved(t))
                    },
                )
                .unwrap()
                .settle_with(|_| ())
        });
        assert!(!read.branches.is_empty(), "pair {k}");
        assert_eq!(read.branches.len(), written.branches.len(), "pair {k}");
        let which = usize::from(k == 2);
        for p in points(&read) {
            assert!(
                off(which, p) < 1e-6,
                "pair {k}: {p:?} off by {}",
                off(which, p)
            );
        }
    }
    assert!(super::Rule::CERTIFIED.compacts());
}

/// Row PF3955: the room check's sampled march ([`super::March::sampled`]) alone takes the
/// pin's route (`Rule::by_leaves`: seeds from the pin's start points, no critical solve, no
/// field path); the proved march and the Boolean's sampled one do not. On pairs that cross
/// (an analytic pair the field path would answer, and NURBS pairs) it finds the branches the
/// proved march finds, each on its curve; on a pair apart it finds none.
#[test]
fn the_room_checks_sampled_march_seeds_at_the_pins_start_points() {
    use scx_num::cert::{DecisionSite, Proofs};
    assert!(!super::Rule::CERTIFIED.by_leaves());
    let [(sphere, se), (_, pe)] = nurbs_sphere_and_plane();
    let far = Plane::new(frame([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let pairs = [
        tpipe(),
        as_nurbs(tpipe()),
        as_nurbs(nurbs_sphere_and_plane()),
        [(sphere, se), (Surface::Plane(far), pe)],
    ];
    for (k, pair) in pairs.iter().enumerate() {
        let [(a, ae), (b, be)] = pair;
        let ask = |rule: super::Rule, budget: &mut Budget| {
            super::moved(
                a,
                ae,
                b,
                be,
                acc(),
                None,
                &[],
                res(),
                zone(),
                false,
                false,
                None,
                rule,
                budget,
                &Stop::new(),
            )
            .map(|(t, _)| t)
            .map_err(super::Refusal::from)
        };
        let proved = ask(super::Rule::CERTIFIED, &mut Budget::unlimited()).unwrap();
        let read = Proofs::Sample
            .fork_decision(
                DecisionSite::MarchCert,
                &mut Budget::unlimited(),
                (),
                |_, ()| -> Result<Traced, super::Refusal> { unreachable!("Sample takes the arm") },
                |budget, lic, ()| {
                    assert!(!super::Rule::sampled(lic).by_leaves());
                    let rule = super::March::sampled(lic).0;
                    assert!(rule.by_leaves());
                    ask(rule, budget).map(|t| lic.unproved(t))
                },
            )
            .unwrap()
            .settle_with(|_| ());
        assert_eq!(read.branches.len(), proved.branches.len(), "pair {k}");
        assert_eq!(read.branches.is_empty(), k == 3, "pair {k}");
        let which = usize::from(k == 2);
        for p in points(&read) {
            assert!(
                off(which, p) < 1e-6,
                "pair {k}: {p:?} off by {}",
                off(which, p)
            );
        }
    }
}

/// The nets the field proof reads of whole cells, and the range forms of cells with no hull
/// (none, for an analytic kind), are kept with the cells (row PF4238) and are those made
/// afresh, bit for bit: a NURBS sphere's nets against a plane's field and the cylinders'
/// range forms of `tpipe`, each
/// pair asked three times on one store, give the pairs and the work of a call that keeps
/// nothing each time.
#[test]
fn kept_cells_keep_the_nets_and_range_forms_as_made_afresh() {
    use super::net::Net;
    use super::pieces::{Candidates, CellStore, SideId};
    let mut kinds = [false; 2];
    for [(a, ae), (b, be)] in [nurbs_sphere_and_plane(), tpipe()] {
        let new = |budget: &mut Budget| {
            Candidates::new(&a, &ae, &b, &be, acc(), res(), budget, &Stop::new()).unwrap()
        };
        let fresh = new(&mut Budget::unlimited());
        let ids = [0, 1].map(|at| SideId { at, frame: [0; 3] });
        let mut store = CellStore::default();
        for _ in 0..3 {
            let mut plain = Budget::unlimited();
            new(&mut plain);
            let mut used = Budget::unlimited();
            let kept = Candidates::new_kept(
                &a,
                &ae,
                &b,
                &be,
                acc(),
                res(),
                Some((&mut store, ids)),
                &mut used,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(kept.pairs(), fresh.pairs());
            assert_eq!(used.used(), plain.used());
        }
        for (id, uv, kept) in store.nets() {
            let s = if id.at == 0 { &a } else { &b };
            if let Some(kept) = kept.strip_prefix("along ") {
                let along = s
                    .along_form(uv)
                    .as_ref()
                    .and_then(scx_surface::AlongForm::single);
                assert_eq!(kept, format!("{along:?}"));
                kinds[1] = true;
            } else {
                assert_eq!(kept, format!("{:?}", Net::of(s, &uv)));
                kinds[0] = true;
            }
        }
    }
    assert_eq!(kinds, [true; 2]);
}

/// Row PF3905 slice 2: the pin's reach at a found curve's end (`reaches_found_curve_end`,
/// #31822; its tests `a_span_that_ends_on_a_junction_has_reached_a_found_curve_end_anywhere_along_it`
/// and `a_trace_two_steps_onto_a_junction_ends_on_the_line_of_its_last_point_before_it`), read
/// at a leftover seed beside a crossing node: near tangent (normals within 1 degree) and within
/// `max(10 tol, sqrt(tol (1 + size)))` of a node the branches reached, and only then.
#[test]
fn a_leftover_seed_beside_a_reached_junction_is_its_point_by_the_pin_s_reach() {
    use super::march::reaches_found_end;
    let tilted = |deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Some(Vec3::new(s, 0.0, c))
    };
    let up = Some(Vec3::new(0.0, 0.0, 1.0));
    let tol = 1e-5;
    // At the cabin's size (about 1550 mm) the reach is sqrt(tol (1 + size)), 0.125 mm; the
    // seed there was 2.9e-3 from the node.
    let node = Point3::new(-503.68, 1553.50, 331.60);
    let reach = (tol * (1.0 + 1553.50_f64)).sqrt();
    let seed = node + Vec3::new(0.0, 2.9e-3, 0.0);
    // planes half a degree apart, as the pin's test: near tangent
    assert!(reaches_found_end(tol, seed, [up, tilted(0.5)], [node]));
    // opposite normals are tangent too
    assert!(reaches_found_end(
        tol,
        seed,
        [up, tilted(180.0 - 0.5)],
        [node]
    ));
    // past the reach the seed is a point of its own, walked from
    let far = node + Vec3::new(0.0, 1.01 * reach, 0.0);
    assert!(!reaches_found_end(tol, far, [up, tilted(0.5)], [node]));
    assert!(reaches_found_end(
        tol,
        node + Vec3::new(0.0, 0.99 * reach, 0.0),
        [up, tilted(0.5)],
        [node]
    ));
    // a crossing past 1 degree is a transverse curve: never taken
    assert!(!reaches_found_end(tol, seed, [up, tilted(1.5)], [node]));
    // no node reached, or a normal undefined: walked
    assert!(!reaches_found_end(tol, seed, [up, tilted(0.5)], []));
    assert!(!reaches_found_end(tol, seed, [None, tilted(0.5)], [node]));
    // near the origin with a coarse coincidence the floor of ten of them holds: 0.2, where
    // sqrt(tol) is 0.141
    let o = Point3::new(0.0, 0.0, 0.0);
    let coarse = 0.02;
    assert!(reaches_found_end(
        coarse,
        o + Vec3::new(0.19, 0.0, 0.0),
        [up, up],
        [o]
    ));
    assert!(!reaches_found_end(
        coarse,
        o + Vec3::new(0.21, 0.0, 0.0),
        [up, up],
        [o]
    ));
    // and the size term at the cabin's coincidence: sqrt(1e-5) is 3.16e-3 at the origin
    assert!(reaches_found_end(
        tol,
        o + Vec3::new(3.0e-3, 0.0, 0.0),
        [up, up],
        [o]
    ));
    assert!(!reaches_found_end(
        tol,
        o + Vec3::new(3.3e-3, 0.0, 0.0),
        [up, up],
        [o]
    ));
}

/// Two ring tori of tube 0.1 about crossing axes, 1e-3 apart where they are nearest: the sampled
/// search of their pairs lands on no start, and its answer without curves owes
/// `Owed::InteriorStart` (rows PF6719, PF6772): no solve landing proves nothing. (Asked by the
/// front door the pair is proved apart and owes nothing.)
#[test]
fn a_search_that_lands_on_no_start_owes_its_empty_answer() {
    use scx_num::cert::Owed;
    let (h, s) = (9.9, 0.1);
    // `sqrt 2 (h - m)` between the circles where they are nearest, twice `s` off for the tubes.
    let m = h - (2.0 * s + 1e-3) / f64::sqrt(2.0);
    let ring = |o: [f64; 3], z: [f64; 3]| {
        let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
        let at = Point3::new(o[0], o[1], o[2]);
        let f = Frame::new(at, v(z), v([1.0, 0.0, 0.0])).unwrap();
        let (m, s) = (Length::from_mm(m), Length::from_mm(s));
        Surface::Torus(scx_surface::Torus::new(f, m, s, Sense::Forward).unwrap())
    };
    let a = ring([0.0, 0.0, h], [0.0, 0.0, 1.0]);
    let b = ring([0.0, h, 0.0], [0.0, 1.0, 0.0]);
    // The quarter of each tube that faces the other (nearest at 7/8 of a turn).
    let e = Extent2d::from_bounds(0.0, 0.75, 1.0, 1.0).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let got = super::searched(
        [&a, &b],
        [&e, &e],
        [Accuracy::ZERO; 2],
        res,
        res.approx(),
        super::Rule::SAMPLED,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (t, owed) = got.expect("pairs were left to search");
    assert_eq!(
        (t.branches.len(), t.nodes.len(), t.touches.len()),
        (0, 0, 0)
    );
    assert_eq!(owed, Owed::InteriorStart);
}
