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
use scx_surface::{Cylinder, Plane, Sphere, Surface, Torus};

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

/// A ring and a rod through its tube, near no tangency, so that the general method answers first and
/// the closed form only after it: where the caller's payer has no more the general method ends, that
/// is the caller's end, and the closed form is not asked.
#[test]
fn a_method_ends_where_the_caller_s_payer_has_no_more() {
    let ring = Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap();
    let axis = frame([10.3, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = Cylinder::new(axis, mm(1.0), Sense::Forward).unwrap();
    let (ring, rod) = (Surface::Torus(ring), Surface::Cylinder(rod));
    let round = Extent2d::from_bounds(0.0, 0.0, TAU * 10.0, TAU * 2.0).unwrap();
    let long = Extent2d::from_bounds(0.0, -5.0, TAU, 5.0).unwrap();
    let ask = |mut budget: Budget| {
        let stop = Stop::new();
        let got = intersect(
            &ring,
            &round,
            &rod,
            &long,
            acc(),
            res(),
            zone(),
            &mut budget,
            &stop,
        );
        (got, budget.charged())
    };
    let limit = 1 << 30;
    for payer in [0, 1, 100, 5_000] {
        let (got, charged) = ask(Budget::within(limit, payer));
        assert_eq!(got, Err(SsiError::Budget(Exhausted { limit })), "{payer}");
        assert_eq!(charged, payer + 1, "{payer}");
        assert_eq!(charged, ask(Budget::new(payer)).1, "{payer}");
    }
}

/// Whose budget ended the general method decides what the caller hears where the closed form
/// declines too: his own is exhausted, the method's own most is not his, whatever he has left.
#[test]
fn a_method_s_own_most_is_not_the_caller_s_budget() {
    let spent = SsiError::Budget(Exhausted { limit: 7 });
    let missed = SsiError::NodeArms { at: Point3::ORIGIN };
    let ring = Torus::new(
        Frame::WORLD,
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    );
    let (ring, rod) = (
        Surface::Torus(ring.unwrap()),
        Surface::Plane(Plane::new(Frame::WORLD)),
    );
    let own = super::tube::ceiling(&rod, &ring);
    assert_eq!(
        own,
        SsiError::Ceiling {
            at: Point3::ORIGIN,
            size: Length::from_mm(24.0),
        }
    );
    let none = || Ok(None);
    let ask = |found, caller, closed: &dyn Fn() -> Result<Option<Traced>, SsiError>| {
        super::or_closed(found, (caller, if caller { spent } else { own }), closed)
    };
    assert_eq!(ask(Err(spent), false, &none), Err(own));
    assert_eq!(ask(Err(missed), false, &none), Err(missed));
    let made = || Ok(Some(Traced::default()));
    assert_eq!(ask(Err(spent), false, &made), Ok(Traced::default()));
    assert_eq!(ask(Err(missed), true, &made), Ok(Traced::default()));
    // the closed form's own halt goes back as it is
    assert_eq!(ask(Err(spent), false, &|| Err(spent)), Err(spent));
    // the caller's end, and a stop, ask no other method
    let never = || panic!("asked");
    assert_eq!(ask(Err(spent), true, &never), Err(spent));
    assert_eq!(
        ask(Err(SsiError::Stopped), false, &never),
        Err(SsiError::Stopped)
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
    // A plane through a sphere: a circle, in closed form, even with no budget. A flag that is set is
    // seen before it.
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
    let mut none = Budget::new(0);
    let mut ask =
        |stop: &Stop| crate::intersect(&sa, &se, &sb, &pe, acc(), res(), zone(), &mut none, stop);
    let answer = ask(&stop).unwrap();
    assert!(matches!(answer, Answer::Closed(_)), "{answer:?}");
    stop.set();
    assert_eq!(ask(&stop), Err(SsiError::Stopped));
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

#[test]
fn kept_coincidence_bounds_separate_forms_placements_windows_and_tolerances() {
    use super::pieces::{CellStore, SideId};
    let [_, (plane, pe)] = nurbs_sphere_and_plane();
    let net = Surface::Nurbs(Arc::new(plane.to_nurbs(&pe).unwrap()));
    let high = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 2.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let sub = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let mut store = CellStore::default();
    let tol = 1.0e-5_f64;
    for (field, id, shift, extent, band, count, flat) in [
        (&plane, 1, 0, &pe, tol, 1, true),
        (&plane, 1, 0, &pe, tol, 1, true),
        (&high, 2, 0, &pe, tol, 2, false),
        (&plane, 1, 0, &sub, tol, 3, true),
        (&plane, 1, 0, &pe, tol.next_up(), 4, true),
        (&plane, 1, 1, &pe, tol, 5, true),
    ] {
        let ids = [0, id].map(|at| SideId {
            at,
            frame: [shift; 3],
        });
        let mut budget = Budget::unlimited();
        let form = super::Implicit::of(field).unwrap();
        let routed = super::coincide::routed(
            [&net, field],
            extent,
            &form,
            band,
            Some((&mut store, ids)),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        // Affine parameterizations need no shared-region trace, but
        // their feet must be evaluated and charged even on a hull hit.
        assert!(!routed);
        assert_eq!(budget.used() > 0, flat);
        assert_eq!(store.hulls.len(), count);
    }
}

#[test]
fn kept_coincidence_bounds_follow_the_net_and_preserve_the_cut() {
    let [(n, ne), (p, pe)] = nurbs_sphere_and_plane();
    let mut kept = super::KeptCells::new();
    for [(x, xe), (y, ye)] in [[(&n, &ne), (&p, &pe)], [(&p, &pe), (&n, &ne)]] {
        let mut plain = Budget::unlimited();
        let want = intersect(x, xe, y, ye, acc(), res(), zone(), &mut plain, &Stop::new()).unwrap();
        for (short, mut used) in [
            (false, Budget::unlimited()),
            (true, Budget::new(plain.used() - 1)),
        ] {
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
            );
            if short {
                let mut cut = Budget::new(plain.used() - 1);
                let refused = intersect(x, xe, y, ye, acc(), res(), zone(), &mut cut, &Stop::new())
                    .unwrap_err();
                assert_eq!(format!("{:?}", got.unwrap_err()), format!("{refused:?}"));
                assert_eq!(used.used(), cut.used());
            } else {
                assert_eq!(used.used(), plain.used());
                assert_eq!(format!("{:?}", got.unwrap()), format!("{want:?}"));
            }
            assert_eq!(kept.store.hulls.len(), 1);
        }
    }
}

/// The kept cells give the bits, the work and the cut of the cells worked out again (row
/// PF3428), and so do the kept planes: each marched pair, also moved far off (into a local
/// frame), asked with one store in both orders, against [`intersect`] each time.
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
    // The two pipes, neither side flat, then the sphere and its flat net.
    for (flat, pair) in (marched_pairs().into_iter().enumerate())
        .flat_map(|(flat, p)| [(flat, p.clone()), (flat, moved(p))])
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
        // Likewise whether each is flat (row PF7284), asked once for every order and cut.
        assert_eq!(kept.store.planes(), (2, flat));
    }
}

/// PF7284: one surface asked with one store against two partners that put the pair in different
/// frames, over two extents, and the first ask again: each answer has the bits and the work of
/// [`intersect`]'s, and the surface keeps a plane test for each frame and extent.
#[test]
fn a_store_keeps_a_surface_apart_by_frame_and_extent() {
    let far = scx_num::math::Affine::translation(Vec3::new(4.0e5, -3.0e5, 2.5e5));
    let moved = |s: &Surface| s.transformed(&far).unwrap().0;
    let [(ball, whole), (sheet, se)] = as_nurbs(nurbs_sphere_and_plane());
    // The same plane, a thousand long to one side: the pair's middle is far from the ball's.
    let [_, (plane, _)] = nurbs_sphere_and_plane();
    let we = Extent2d::from_bounds(-5.0, -5.0, 1005.0, 5.0).unwrap();
    let wide = Surface::Nurbs(Arc::new(plane.to_nurbs(&we).unwrap()));
    let half = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
    let [ball, sheet, wide] = [&ball, &sheet, &wide].map(moved);
    let mut kept = super::KeptCells::new();
    for (e, (b, be)) in [
        (&whole, (&sheet, &se)),
        (&whole, (&wide, &we)),
        (&half, (&sheet, &se)),
        (&half, (&wide, &we)),
        (&whole, (&sheet, &se)),
    ] {
        let stop = Stop::new();
        let mut plain = Budget::unlimited();
        let want = intersect(&ball, e, b, be, acc(), res(), zone(), &mut plain, &stop).unwrap();
        let mut used = Budget::unlimited();
        let got = super::intersect_kept(
            &ball,
            e,
            b,
            be,
            acc(),
            res(),
            zone(),
            &mut kept,
            &mut used,
            &stop,
        )
        .unwrap();
        assert!(!want.branches.is_empty());
        let bits = |t: &Traced| {
            points(t)
                .iter()
                .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&got), bits(&want));
        assert_eq!(used.used(), plain.used());
    }
    // The ball in two frames over two extents, and each sheet, which is flat, in its own.
    assert_eq!(kept.store.planes(), (6, 2));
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
                        super::SideReach::Half,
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
                        super::SideReach::Half,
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
                        super::SideReach::Half,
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
                        super::SideReach::Half,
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
/// moved copy a surface, one window and one box a NURBS side. (A dense net was copied and moved again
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
        assert_eq!(kept.store.boxes.len(), nurbs);
    }
}

/// Row PF7345: a pair is proved in a frame only where both surfaces move into it exactly. A
/// cylinder of radius 1004 along `-y` read over a millimetre at its top, `z0 + 1004`, against a
/// flat net that crosses it at half a right angle, one `1e-4` under the top (which crosses it at
/// `4.5e-4`) and one `1e-3` over it (which does not meet it). The net is 1.5 wide, the
/// longest side of the pair's box, so the frame's grid is `4 * 2 = 8`, and its origin is the
/// middle of the box, about `(x0, 0, z0 + 1004)`, cut to the grid towards 0: 1000 along `z`, and
/// along `x` 4096 for `x0 = 4100` and 0 for 0. The 1004 and the 4100 lie halfway between grid
/// points, where no rounding of the box decides.
/// - `z0 = 0`: the cylinder's origin moves exactly, and the frame is used along every axis.
/// - `z0 = 0.1`: `0.1 - 1000` rounds by up to `5.7e-14`. The frame leaves `z` where it is, so the
///   answer is to the bit the one made with no frame, or with a frame along `x` alone.
///
/// The same with a store as without one. The frame used the rounded copy, and proved the answer
/// of it.
#[test]
fn a_pair_is_proved_in_a_frame_only_where_it_moves_there_exactly() {
    let (far, grid) = (4100.0, 4096.0);
    let along = |x: f64, z: f64| [x, 0.0, z].map(f64::to_bits);
    let bits = |t: &Traced| {
        points(t)
            .iter()
            .flat_map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .collect::<Vec<_>>()
    };
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // the arc length at the top, a quarter turn from `x`
    let top = 251.0 * TAU;
    let window = Extent2d::from_bounds(top - 0.5, -0.5, top + 0.5, 0.5).unwrap();
    for (x0, z0) in [(0.0, 0.0), (0.0, 0.1), (far, 0.0), (far, 0.1)] {
        let wall = Cylinder::new(
            frame([x0, 0.0, z0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(1004.0),
            Sense::Forward,
        );
        let wall = Surface::Cylinder(wall.unwrap());
        // `rise` per millimetre along x, `up` over the top in its middle
        for (rise, up, curves) in [
            (1.0, 0.0, Some(1)),
            (0.0, -1e-4, Some(2)),
            (0.0, 1e-3, None),
        ] {
            let at = |x: f64, y: f64| [x0 + x, y, z0 + 1004.0 + up + rise * x];
            let kv = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = vec![
                at(-0.75, -0.75),
                at(-0.75, 0.75),
                at(0.75, -0.75),
                at(0.75, 0.75),
            ];
            let net = scx_nurbs_surface::Net::new(2, 2, net).unwrap();
            let flat = scx_nurbs_surface::NurbsSurface::new(kv(), kv(), net, None).unwrap();
            let flat: Surface = flat.into();
            let mut kept = super::KeptCells::new();
            let ask = |kept: Option<&mut super::KeptCells<'_>>| {
                super::moved(
                    &wall,
                    &window,
                    &flat,
                    &unit,
                    acc(),
                    None,
                    &[],
                    res(),
                    zone(),
                    false,
                    false,
                    kept.map(|k| &mut k.store),
                    super::Rule::CERTIFIED,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{x0} {z0} {rise} {up}: {e:?}"))
                .0
            };
            let (plain, stored) = (ask(None), ask(Some(&mut kept)));
            assert_eq!(plain, stored);
            assert_eq!(plain.branches.len(), curves.unwrap_or(0), "{x0} {z0} {up}");
            // the frame the store was asked in, none where it is the world's: one tried first that a
            // surface does not move into exactly is kept too, and not used
            let moved = &kept.store.moved;
            let used = |frame: [u64; 3]| {
                (moved.iter())
                    .filter(|(k, _)| k.frame == frame)
                    .all(|(_, at)| at.as_ref().is_some_and(|at| at.off == 0.0))
            };
            let frames: Vec<_> = moved.keys().map(|k| k.frame).filter(|f| used(*f)).collect();
            let want = match (x0 == far, z0 == 0.0) {
                (x, true) => vec![along(if x { grid } else { 0.0 }, 1000.0); 2],
                (true, false) => vec![along(grid, 0.0); 2],
                (false, false) => vec![],
            };
            assert_eq!(frames, want, "{x0} {z0}");
            if frames.is_empty() {
                let world = super::intersect_here(
                    &wall,
                    &window,
                    &flat,
                    &unit,
                    super::tube::stored(&wall, &flat),
                    acc(),
                    None,
                    &[],
                    res(),
                    zone(),
                    None,
                    super::Rule::CERTIFIED,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let bar = zone().mm().min(res().approx().mm());
                let budget = &mut Budget::unlimited();
                let on = [&wall, &flat];
                let world = super::compact::compacted(world, on, bar, None, budget, &Stop::new());
                assert_eq!(bits(&plain), bits(&world), "{rise} {up}");
                assert_eq!(plain, world);
            }
        }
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
            "a stretch of the crossing through (1, 2, 3) could not be traced",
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
        displaced: false,
        at_cut: false,
        stretch: None,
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
mod beside_rim;
mod border_node;
mod bowed_side;
mod corner_clip;
mod corner_graze;
mod crossed_on_seam;
mod curve_kind;
mod extrusion_corner;
mod far_net;
mod field;
mod form_runs;
mod interior;
mod knot_fork;
mod knot_line_graze;
mod knot_lines_passed;
mod knot_saddle;
mod leave_found;
mod node_join;
mod over_cut;
mod own_crossing;
mod planar_paid;
mod plane;
mod pole_floor;
mod pole_limit;
mod region;
mod restated;
mod rim_along;
mod rim_and_crossing;
mod rim_clear;
mod rim_contact;
mod rim_contact_start;
mod rim_corner;
mod rim_curves;
mod rim_foot;
mod rim_graze;
mod rim_knots;
mod rim_leave;
mod rim_lost;
mod rim_point;
mod rim_saddle;
mod rim_seed;
mod rim_sliver;
mod rim_start;
mod rim_stray;
mod rim_tacnode;
mod rim_to_apex;
mod rim_touch;
mod rims;
mod saddles;
mod seam_cut_span;
mod seam_tangency;
mod seam_touch;
mod shared;
mod short_crossings;
mod shoulder_off;
mod slot_corner;
mod stated_node;
mod survey_ceiling;
mod tangent;
mod through_share;
mod tiny_windows;
mod touch_past_seam;
mod tube_top;
mod walk_end_span;
mod window_arm;
mod window_exit;
mod window_node;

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

/// The unit square flat at `z = 0`, and one that stands on its middle line `y = 1/2` as high
/// above as below, both on parameters of `[0, 1]`: they cross along that whole line, a row
/// of the grid [`super::cross_inside`] looks on (row PF4788).
fn squares_crossing_on_the_middle_row() -> [(Surface, Extent2d); 2] {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let up = Plane::new(frame([0.0, 0.5, -0.5], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]));
    [(Surface::Plane(flat), e), (Surface::Plane(up), e)]
}

fn seen_to_cross(
    [(a, ae), (b, be)]: &[(Surface, Extent2d); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    super::cross_inside([a, b], [ae, be], 1e-5, budget, stop)
}

/// Every place of one square on the crossing is within the tolerance of the other, so no two
/// neighbours of the grid lie on opposite sides: the places either side of the row do.
#[test]
fn a_crossing_on_a_row_of_the_grid_is_seen() {
    let pair = squares_crossing_on_the_middle_row();
    let mid = scx_num::vector2d::Point2::new(0.25, 0.5);
    assert_eq!(pair[1].0.point(mid), Point3::new(0.25, 0.5, 0.0));
    let [(a, ae), (b, be)] = &pair;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = intersect(a, ae, b, be, acc(), res(), zone(), &mut budget, &stop).unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
    assert!(seen_to_cross(&pair, &mut budget, &stop).unwrap());
}

/// A ball that rises through the square between the grid's places: a circle 2e-3 across.
fn a_ball_a_hair_through_the_square() -> [(Surface, Extent2d); 2] {
    let [(flat, e), _] = squares_crossing_on_the_middle_row();
    // Its top stands 2e-5 over the square, on a circle 2e-3 across at (0.3, 0.3); its poles lie
    // level, and the top a sixteenth of a turn from its seam, between two of its own places.
    let (r, turn) = (0.025, TAU / 16.0);
    let seam = [-scx_num::fmath::sin(turn), 0.0, scx_num::fmath::cos(turn)];
    let ball = Sphere::new(
        frame([0.3, 0.3, 2e-5 - r], [0.0, 1.0, 0.0], seam),
        mm(r),
        Sense::Forward,
    )
    .unwrap();
    let belt = Extent2d::from_bounds(0.0, 0.25, 1.0, 0.75).unwrap();
    let over = Point3::new(0.3, 0.3, 1.0);
    let top = ball.point(ball.invert(over, Some(&belt)).into_foot().at);
    assert!((top.z - 2e-5).abs() < 1e-12, "{top:?}");
    [(flat, e), (Surface::Sphere(ball), belt)]
}

/// A crossing narrower than the grid is not seen, by either patch's grid: the grid's `false`
/// excludes nothing. An empty search of the pair is then an answer under Sample alone, a
/// sampled one; under Prove and Defer it is none, as the ball does not keep to one side.
#[test]
fn an_empty_search_is_no_answer_under_prove_where_the_patches_cross() {
    use scx_num::cert::{DecisionSite, Proofs};

    let pair = a_ball_a_hair_through_the_square();
    let stop = Stop::new();
    assert!(!seen_to_cross(&pair, &mut Budget::unlimited(), &stop).unwrap());
    let [(a, ae), (b, be)] = &pair;
    let mut budget = Budget::unlimited();
    let survey = super::Survey::new(a, ae, b, be, acc(), res(), &mut budget, &stop).unwrap();
    let mut stands = |rule: super::Rule| {
        super::empty_stands(
            rule,
            |budget| seen_to_cross(&pair, budget, &stop),
            |budget| survey.candidates().one_sided(budget, &stop),
            &mut budget,
        )
    };
    assert!(!stands(super::Rule::CERTIFIED).unwrap());
    let sampled = Proofs::Sample
        .fork_decision(
            DecisionSite::MarchCert,
            &mut Budget::unlimited(),
            (),
            |_, ()| -> Result<bool, super::Refusal> { unreachable!("Sample takes the arm") },
            |_, lic, ()| {
                stands(super::Rule::sampled(lic))
                    .map(|t| lic.unproved(t))
                    .map_err(super::Refusal::from)
            },
        )
        .unwrap()
        .settle_with(|_| ());
    assert!(sampled);
}

/// The budget and the stop end the look wherever they run out, at its last foot too.
#[test]
fn the_budget_and_the_stop_end_the_look_for_a_crossing() {
    let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let net = |z: f64| {
        let p = Plane::new(frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
        (Surface::Nurbs(Arc::new(p.to_nurbs(&e).unwrap())), e)
    };
    let pair = [net(0.0), net(0.1)];
    let mut budget = Budget::unlimited();
    assert!(!seen_to_cross(&pair, &mut budget, &Stop::new()).unwrap());
    let work = budget.used();
    for short in [1, work / 2, work - 1] {
        let cut = seen_to_cross(&pair, &mut Budget::new(short), &Stop::new());
        assert!(matches!(cut, Err(SsiError::Budget(_))), "{short}: {cut:?}");
    }
    let stop = Stop::new();
    stop.set();
    let cut = seen_to_cross(&pair, &mut Budget::unlimited(), &stop);
    assert!(matches!(cut, Err(SsiError::Stopped)), "{cut:?}");
}

/// Two patches that meet along a side of both are proved to have no crossing, either way round
/// and as nets: a cylinder's quarter that leaves a plane's end tangent to it, going on from it or
/// turned back under it, as a sweep's walls do. Where the plane goes on past the line on both sides, the
/// quarter's side lies on its inside, and that is not proved although the quarter keeps to
/// one side: what goes on from that side of it may be on the other. Nor are a quarter through
/// the plane and one that crosses it by less than a grid shows (row PF4788).
///
/// The two that are proved are so at the default resolution, 1e-5. A coincidence past the rim the quarter
/// is off the plane by the square of that over its diameter: 1e-10 there, and at 1e-9 1e-18, far under what the
/// evaluation of a point may lack, so that which side it is on is not known. The rest are not proved at either.
#[test]
fn a_side_of_both_patches_is_told_from_one_that_ends_on_the_other() {
    let one_sided_at = |pair: &_, res| {
        proved_one_sided_at(pair, res, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let flat = |[from, to]: [f64; 2]| {
        let p = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
        let e = Extent2d::from_bounds(from, -1.0, to, 1.0).unwrap();
        (Surface::Plane(p), e)
    };
    // The cylinder's ruling at its start is the line x = z = 0, `up` over the plane.
    let under = |up: f64| {
        let wall = Cylinder::new(
            frame([0.0, -0.5, up - 0.5], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            mm(0.5),
            Sense::Forward,
        )
        .unwrap();
        let quarter = wall
            .invert(Point3::new(1.0, 0.5, up - 0.5), None)
            .into_foot()
            .at;
        let e = Extent2d::from_bounds(0.0, 0.0, quarter.x, quarter.y).unwrap();
        (Surface::Cylinder(wall), e)
    };
    let net = |(s, e): (Surface, Extent2d)| (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e);
    for (at, to, up, want) in [
        ("going on", [-1.0, 0.0], 0.0, true),
        ("turned back", [0.0, 1.0], 0.0, true),
        ("ends on it", [-1.0, 1.0], 0.0, false),
        ("through", [-1.0, 1.0], 1e-3, false),
    ] {
        for (name, pair) in [
            ("given", [flat(to), under(up)]),
            ("turned", [under(up), flat(to)]),
            ("nets", [net(flat(to)), net(under(up))]),
        ] {
            let coarse = Resolution::new(mm(1e-5)).unwrap();
            assert_eq!(one_sided_at(&pair, coarse), want, "{at}, {name}");
            assert!(want || !one_sided_at(&pair, res()), "{at}, {name}, 1e-9");
        }
    }
    assert!(!one_sided_at(&squares_crossing_on_the_middle_row(), res()));
}

/// Whether the survey's pairs of `pair` prove that no crossing of the patches cuts either,
/// the survey itself on a budget of its own.
fn proved_one_sided(
    pair: &[(Surface, Extent2d); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    proved_one_sided_at(pair, res(), budget, stop)
}

/// [`proved_one_sided`] at the resolution given.
fn proved_one_sided_at(
    [(a, ae), (b, be)]: &[(Surface, Extent2d); 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let whole = &mut Budget::unlimited();
    super::Survey::new(a, ae, b, be, acc(), res, whole, &Stop::new())
        .unwrap()
        .candidates()
        .one_sided(budget, stop)
}

/// A net bent like a U on its side that crosses the plane `z = 0` at right angles along
/// `x = z = 0`, where two of its cells join: the one cell lies under the plane and the other
/// over it, and each is on the same side of the plane seen along its own normal.
fn a_bend_through_the_plane() -> [(Surface, Extent2d); 2] {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let third = 1.0 / 3.0;
    let bend = [
        (1.0, -1.0),
        (third, 0.0),
        (0.0, -1.0),
        (0.0, 0.0),
        (0.0, 1.0),
        (third, 0.0),
        (1.0, 1.0),
    ];
    let points = bend
        .into_iter()
        .flat_map(|(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let u = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let a = NurbsSurface::new(
        KnotVector::new(3, u).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap();
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    [
        (
            Surface::Nurbs(Arc::new(a)),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        ),
        (Surface::Nurbs(Arc::new(flat.to_nurbs(&e).unwrap())), e),
    ]
}

/// A square net of degrees `(1, 1)`, or `(2, 1)` for three rows, over the unit square.
fn ruled(rows: &[[f64; 2]]) -> (Surface, Extent2d) {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let points = rows
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let deg = rows.len() - 1;
    let ends = |deg: usize| [vec![0.0; deg + 1], vec![1.0; deg + 1]].concat();
    let s = NurbsSurface::new(
        KnotVector::new(deg, ends(deg)).unwrap(),
        KnotVector::new(1, ends(1)).unwrap(),
        Net::new(rows.len(), 2, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// Patches that cross are never proved to keep to one side, and their empty
/// search under Prove and Defer is no answer (row PF4788): where the crossing runs along a side of two
/// cells, each on one side of the other patch by its own normal; where it is a hair long,
/// so that every part of the patches near it is within the coincidence; and where it is a side of the
/// one patch, across the inside of the other, which is flat or bowed so that both its halves are over
/// the first, at a right angle or a small one: the first patch is on one side of the second then,
/// and so is the next one, that goes on from that side.
#[test]
fn a_crossing_is_not_proved_one_sided_and_its_empty_search_is_no_answer() {
    let bend = a_bend_through_the_plane();
    // A strip 1e-7 wide that stands through the plane at a third of its width.
    let [_, (plane, e)] = bend.clone();
    let third = 1.0 / 3.0;
    let up = Plane::new(frame([0.0, third, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]));
    let strip = Extent2d::from_bounds(third, -0.3, third + 1e-7, 0.47).unwrap();
    let hair = [(Surface::Plane(up), strip), (plane, e)];
    let half = ruled(&[[0.0, 0.0], [1.0, 0.0]]);
    let wall = ruled(&[[0.0, -1.0], [0.0, 1.0]]);
    let bowed = ruled(&[[1.0 / 64.0, -1.0], [-1.0 / 64.0, 0.0], [1.0 / 64.0, 1.0]]);
    let leant = ruled(&[[-1.0, -1e-3], [1.0, 1e-3]]);
    let mut wrong = Vec::new();
    for (at, pair) in [
        ("bend", bend),
        ("hair", hair),
        ("side on a wall", [half.clone(), wall]),
        ("side on a bowed wall", [half.clone(), bowed]),
        ("side on a leaning sheet", [half, leant]),
    ] {
        wrong.extend(unlike(&pair, false, at));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Whether `pair` is proved to have no crossing, and whether its search under Prove and Defer answers
/// that it has no meeting of any kind; as given, and swapped.
fn proof_and_empty_answer([a, b]: &[(Surface, Extent2d); 2]) -> [[bool; 2]; 2] {
    [[a, b], [b, a]].map(|[(a, ae), (b, be)]| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let pair = [(a.clone(), *ae), (b.clone(), *be)];
        let proved = proved_one_sided(&pair, &mut budget, &stop).unwrap();
        let found = super::searched(
            [a, b],
            [ae, be],
            acc(),
            res(),
            zone(),
            super::Rule::CERTIFIED,
            &[],
            &mut budget,
            &stop,
        )
        .unwrap();
        let empty = found.is_some_and(|(t, _)| {
            t.branches.is_empty() && t.touches.is_empty() && t.nodes.is_empty()
        });
        [proved, empty]
    })
}

/// What of [`proof_and_empty_answer`] is not `want`, named `at`.
fn unlike(pair: &[(Surface, Extent2d); 2], want: bool, at: &str) -> Option<String> {
    let got = proof_and_empty_answer(pair);
    (got != [[want; 2]; 2]).then(|| format!("{at}: given and swapped [proved, empty] {got:?}"))
}

/// A net over the unit square, `u` along the rows of `points` and linear, `v` along each with the knots given.
fn sheet(rows: [&[[f64; 3]]; 2], deg: usize, knots: Vec<f64>) -> (Surface, Extent2d) {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let s = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(deg, knots).unwrap(),
        Net::new(2, rows[0].len(), rows.concat()).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// The side of a square along a wall is the wall's rim where the two are within the coincidence, and an
/// empty search is then the answer: both patches end there. Where the wall goes on `k` coincidences past
/// the square, by a little more than one or by two and a half, the square cuts it along its whole
/// length, however short that end of the wall is, or all of the wall (row PF4788, t2's control).
#[test]
fn a_side_is_on_a_rim_only_within_the_coincidence_of_it() {
    let z = zone().mm();
    let square = ruled(&[[0.0, 0.0], [1.0, 0.0]]);
    let mut wrong = Vec::new();
    for (k, want) in [(0.0, true), (0.9, true), (1.1, false), (2.5, false)] {
        for (top, wall) in [("tall", 1.0), ("slender", 3.0 * z)] {
            let pair = [square.clone(), ruled(&[[0.0, -k * z], [0.0, wall]])];
            wrong.extend(unlike(&pair, want, &format!("{k} {top}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A side that lies on the other patch's inside for its first half and then leaves it, the patches square to
/// each other: whole, and in two at the place it leaves (row PF4788, t2's control). The first half
/// has the crossing along it all, and the second touches the other patch at its corner. So neither
/// is proved, and no search of either says that there is nothing.
#[test]
fn a_side_that_lies_on_the_other_patch_for_half_its_length_is_undecided() {
    let wall = sheet(
        [
            &[[0.0, 0.0, -1.0], [0.0, 1.0, -1.0]],
            &[[0.0, 0.0, 1.0], [0.0, 1.0, 1.0]],
        ],
        1,
        vec![0.0, 0.0, 1.0, 1.0],
    );
    let mut wrong = Vec::new();
    for h in [0.125, 1e-2, 1e-4] {
        let row = |x: f64| {
            [
                [x, 0.0, 0.0],
                [x, 0.25, 0.0],
                [x, 0.75, 0.0],
                [x + h, 1.0, 0.0],
            ]
        };
        let knots = vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
        let (leaves, whole) = sheet([&row(0.0), &row(1.0)], 2, knots);
        for (at, from, to) in [
            ("whole", 0.0, 1.0),
            ("on it", 0.0, 0.5),
            ("off it", 0.5, 1.0),
        ] {
            let over = Extent2d::from_bounds(whole.x_min(), from, whole.x_max(), to).unwrap();
            let pair = [(leaves.clone(), over), wall.clone()];
            wrong.extend(unlike(&pair, false, &format!("{h} {at}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A side may leave the other patch from a rim of both, and from nowhere else. An open sheet over a square, its side
/// at rest on the square's inside at a point of the side or at a corner, is a touch: never an empty
/// answer. So is one whose side goes through the square's inside. One that starts on the square's rim half a
/// coincidence under it and comes up through it three further in crosses it there, though no part of it
/// is a coincidence under the square; from the rim itself it only rises.
#[test]
fn a_side_leaves_the_other_patch_from_a_rim_of_both_alone() {
    let z = zone().mm();
    let square = ruled(&[[-1.0, 0.0], [1.0, 0.0]]);
    let line = || vec![0.0, 0.0, 1.0, 1.0];
    let bow = || vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    // Over a line of the square's inside, by the square of the distance from its middle; and up from there.
    let bowl = |x: f64, up: f64| {
        [
            [x, 0.2, up + 0.09],
            [x, 0.5, up - 0.09],
            [x, 0.8, up + 0.09],
        ]
    };
    let rests = sheet([&bowl(0.0, 0.0), &bowl(0.5, 0.5)], 2, bow());
    let corner = sheet(
        [
            &[[0.0, 0.5, 0.0], [0.3, 0.7, 0.5]],
            &[[-0.3, 0.7, 0.5], [0.0, 0.9, 1.0]],
        ],
        1,
        line(),
    );
    let through = sheet(
        [
            &[[0.0, 0.5, -0.5], [0.1, 0.5, 0.5]],
            &[[0.7, 0.6, -0.5], [0.8, 0.6, 0.5]],
        ],
        1,
        line(),
    );
    // A wall across the square, its foot from the rim `x = 1` inward.
    let rises = |from: f64| {
        let slope = 1.0 / 6.0;
        let end = from + 0.5 * slope;
        sheet(
            [
                &[[1.0, 0.5, from], [0.5, 0.5, end]],
                &[[1.0, 0.5, from + 1.0], [0.5, 0.5, end + 1.0]],
            ],
            1,
            line(),
        )
    };
    let mut wrong = Vec::new();
    for (at, other) in [
        ("rests at a point of its side", rests),
        ("rests on a corner", corner),
        ("goes through", through),
        ("comes up through it", rises(-0.5 * z)),
    ] {
        let pair = [square.clone(), other];
        wrong.extend(unlike(&pair, false, at));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // The two meet at the corner on the rim, which the search may give: the proof is of the rest.
    let [(a, b), (c, d)] = [(square.clone(), rises(0.0)), (rises(0.0), square)];
    for pair in [[a, b], [c, d]] {
        assert!(proved_one_sided(&pair, &mut Budget::unlimited(), &Stop::new()).unwrap());
    }
}

/// A wall whose foot starts a hair under a square's rim and rises slowly comes up through the square well inside the rim,
/// three and eight coincidences in: the height it starts at is smaller than the rounding allowed a point far from the
/// origin, or is close to it, and the shallower the slope the further in the crossing is. Never
/// proved, near the origin or far along the rim, and no empty search is an answer (row PF4788, t2's control). From the
/// rim itself the same wall only rises.
#[test]
fn a_side_that_starts_a_hair_under_the_rim_is_not_proved_to_leave_it() {
    let z = zone().mm();
    let line = || vec![0.0, 0.0, 1.0, 1.0];
    let mut wrong = Vec::new();
    for y in [0.0, 100.0, 500.0, 1000.0] {
        let square = sheet(
            [
                &[[-1.0, y, 0.0], [-1.0, y + 1.0, 0.0]],
                &[[1.0, y, 0.0], [1.0, y + 1.0, 0.0]],
            ],
            1,
            line(),
        );
        for slope in [5e-3, 1e-3, 1e-5] {
            for k in [3.0, 8.0] {
                let from = -k * z * slope;
                let end = from + 0.5 * slope;
                let wall = sheet(
                    [
                        &[[1.0, y + 0.5, from], [0.5, y + 0.5, end]],
                        &[[1.0, y + 0.5, from + 1.0], [0.5, y + 0.5, end + 1.0]],
                    ],
                    1,
                    line(),
                );
                let pair = [square.clone(), wall];
                wrong.extend(unlike(&pair, false, &format!("y {y} slope {slope} {k} in")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A wall whose foot leaves a square's rim at a corner by one in 500, outward and up at once, is off it where
/// the two are a coincidence apart. There the foot is nearer than that along the square's normal and
/// square to its rim, so the way between the two is what tells (row PF4788, a sweep's stretch against
/// its bend: `sweep_joined`).
#[test]
fn a_side_that_leaves_a_rim_askew_is_off_by_its_distance() {
    let square = || ruled(&[[0.0, 0.0], [1.0, 0.0]]);
    for (out, up) in [(0.94, 0.35), (0.35, 0.94), (0.7, 0.7)] {
        let (x, z) = (-2e-3 * out, 2e-3 * up);
        let wall = || {
            sheet(
                [
                    &[[0.0, 0.0, 0.0], [x, 1.0, z]],
                    &[[0.0, 0.0, 1.0], [x, 1.0, 1.0]],
                ],
                1,
                vec![0.0, 0.0, 1.0, 1.0],
            )
        };
        for pair in [[square(), wall()], [wall(), square()]] {
            let proved = proved_one_sided(&pair, &mut Budget::unlimited(), &Stop::new());
            assert!(proved.unwrap(), "{out} {up}");
        }
    }
}

/// The look at how patches meet is metered and polled at every pair, those proved as they stand
/// too: two squares side by side need no halving, and the bend some.
#[test]
fn the_budget_and_the_stop_end_the_look_for_one_side() {
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let e = |x: f64| Extent2d::from_bounds(x, -1.0, x + 1.0, 1.0).unwrap();
    let joined = [
        (Surface::Plane(flat), e(0.0)),
        (Surface::Plane(flat), e(1.0)),
    ];
    for pair in [joined, a_bend_through_the_plane()] {
        let mut budget = Budget::unlimited();
        proved_one_sided(&pair, &mut budget, &Stop::new()).unwrap();
        let work = budget.used();
        assert!(work > 0);
        for short in [0, work / 2, work - 1] {
            let cut = proved_one_sided(&pair, &mut Budget::new(short), &Stop::new());
            assert!(matches!(cut, Err(SsiError::Budget(_))), "{short}: {cut:?}");
        }
        let stop = Stop::new();
        stop.set();
        let cut = proved_one_sided(&pair, &mut Budget::unlimited(), &stop);
        assert!(matches!(cut, Err(SsiError::Stopped)), "{cut:?}");
    }
}

/// Two nets of 65 strips each, across each other on one square, make 4225 pairs of pieces flat as they
/// stand: more than the look takes on, so it ends, within its work. One strip fewer each way is
/// taken.
#[test]
fn more_flat_pairs_than_the_limit_end_the_look() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let sheet = |count: usize, across: bool| {
        let at = |i: usize| i as f64 / count as f64;
        let many = [vec![0.0], (0..=count).map(at).collect(), vec![1.0]].concat();
        let (many, one) = (
            KnotVector::new(1, many).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        );
        let points = |us: &[f64], vs: &[f64]| -> Vec<[f64; 3]> {
            us.iter()
                .flat_map(|&u| vs.iter().map(move |&v| [u, v, 0.0]))
                .collect()
        };
        let (long, ends) = ((0..=count).map(at).collect::<Vec<_>>(), [0.0, 1.0]);
        let s = if across {
            let net = Net::new(count + 1, 2, points(&long, &ends)).unwrap();
            NurbsSurface::new(many, one, net, None)
        } else {
            let net = Net::new(2, count + 1, points(&ends, &long)).unwrap();
            NurbsSurface::new(one, many, net, None)
        };
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        (Surface::Nurbs(Arc::new(s.unwrap())), e)
    };
    for (count, taken) in [(64, true), (65, false)] {
        let [(a, ae), (b, be)] = [sheet(count, true), sheet(count, false)];
        let (whole, stop) = (&mut Budget::unlimited(), Stop::new());
        let found = super::Candidates::new(&a, &ae, &b, &be, acc(), res(), whole, &stop).unwrap();
        assert_eq!(found.pairs().len(), count * count);
        let mut budget = Budget::unlimited();
        let flat = found.flat_pairs(&mut budget, &stop).unwrap();
        assert_eq!(flat.map(|f| f.len()), taken.then_some(count * count));
        assert!(budget.used() <= 4097, "{count}: {}", budget.used());
    }
}

/// What a run of parts of a side holds, each part one long and a run of two next to `o`, off, too short to
/// meet: `r` a part on a rim of both, `+` and `-` one on a slope up or down, `?` one of which
/// nothing is proved. Each part's ends are at the height given.
#[test]
fn a_side_meets_the_other_patch_on_a_rim_of_both_alone() {
    use super::pieces::{Part, Stretch};

    let free = |parts: &str, height: Option<f64>| {
        let mut run = Stretch::new(2.0);
        let above = |up: bool| height.is_some_and(|h| if up { h >= -0.1 } else { h <= 0.1 });
        parts.chars().all(|c| {
            let part = match c {
                'o' => Part::Off,
                'r' => Part::Rim,
                '+' | '-' => Part::Slope {
                    grows: c == '+',
                    from: above(c == '+'),
                    to: above(c == '-'),
                },
                _ => Part::Open,
            };
            run.next(part, 1.0)
        }) && run.ends()
    };
    for (parts, height, want) in [
        // On a rim all along, or off.
        ("rrr", None, true),
        ("ooo", None, true),
        ("ror", None, true),
        // Too short to meet, next to a part that is off.
        ("r??o", None, true),
        ("o??r", None, true),
        ("o??oo", None, true),
        ("o++??o", Some(0.0), true),
        ("o?????o", None, false),
        ("r???o", None, false),
        ("??o", None, true),
        ("o??", None, true),
        // Rising or falling away from a rim, from nought to the rounding.
        ("r+++++o", Some(0.0), true),
        ("r-----o", Some(0.0), true),
        ("r++++??o", Some(-0.05), true),
        ("o-----r", Some(0.0), true),
        ("o+++++r", Some(-0.05), true),
        // From the far side of nought: it comes back through the other patch.
        ("r+++++o", Some(-0.5), false),
        ("r-----o", Some(0.5), false),
        ("o-----r", Some(-0.5), false),
        ("r+++++o", None, false),
        // It turns back, or nothing is known of it on the way.
        ("r+++---o", Some(0.0), false),
        ("r++?+++o", Some(0.0), false),
        // Through the other patch or at a touch of it, with no rim.
        ("o+++++o", Some(0.0), false),
        ("o---+++o", Some(0.0), false),
        // From the side's own end on the other's inside.
        ("+++++o", Some(0.0), false),
        ("o-----", Some(0.0), false),
        ("???", None, false),
        // From rim to rim, or to the side's end, and never off.
        ("r+++r", Some(0.0), false),
        ("r+++", Some(0.0), false),
        ("r?r", None, false),
    ] {
        assert_eq!(free(parts, height), want, "{parts} at {height:?}");
    }
}

/// The distance a pair is proved not to exceed is one in space, whatever the direction's own length
/// is: two squares apart by a little under and a little over the coincidence, square to directions off the
/// axes, asked along directions a little short and a little long.
#[test]
fn a_direction_s_length_is_no_part_of_the_distance() {
    let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    for n in [[1.0, 2.0, 3.0], [-3.0, 1.0, 1.0], [0.3, -0.4, 1.2]] {
        let at = frame([0.0; 3], n, [2.0, 1.0, 0.0]);
        let n = at.z().as_vec();
        for (apart, over) in [(1.0 - 1e-4, false), (1.0 + 1e-4, true)] {
            let off = Point3::ORIGIN + n * (zone().mm() * apart);
            let to = frame([off.x, off.y, off.z], [n.x, n.y, n.z], [2.0, 1.0, 0.0]);
            let (a, b) = (
                Surface::Plane(Plane::new(at)),
                Surface::Plane(Plane::new(to)),
            );
            let (whole, stop) = (&mut Budget::unlimited(), Stop::new());
            let found = super::Candidates::new(&a, &e, &b, &e, acc(), res(), whole, &stop).unwrap();
            let pair = super::pieces::PiecePair::new(
                found.piece_of_a(e).unwrap(),
                found.piece_of_b(e).unwrap(),
            );
            for long in [0.999, 1.0, 1.001] {
                let open = found.not_over(&pair, &[n * long]).is_some();
                assert_eq!(open, over, "{n:?} apart {apart} long {long}");
            }
        }
    }
}

/// An empty answer of the search carries its debt beside the trace, not in it: no march ran that
/// could owe, yet that the pieces hold nothing rests on the search (`Owed::InteriorStart`). A
/// caller that read the debt from the branches or the trace alone would take the answer
/// for proved. The pair is a sweep's (`sweep_any_curve`, row PF4788): a cubic bulge turned
/// about the axis its ends lie on, from the one side of that axis a quarter and a hair, against
/// a plane face that ends at the axis. The face holds the bulge's two ends and nothing else of it.
#[test]
fn an_empty_searched_answer_owes_beside_its_trace() {
    use scx_num::cert::Owed;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

    // The bulge stands off the axis `x = z = 0` by 3/4 at most.
    let turn = [
        (1.0, 0.0),
        (1.0, -1.0),
        (0.0, -1.0),
        (-1.0, -1.0),
        (-1.0, 0.0),
        (-1.0, 1.0),
        (0.0, 1.0),
        (1.0, 1.0),
        (1.0, 0.0),
    ];
    let k = core::f64::consts::FRAC_1_SQRT_2;
    let (points, weights) = turn
        .into_iter()
        .zip([1.0, k].into_iter().cycle())
        .flat_map(|((x, z), w)| {
            [(0.0, -1.25), (1.0, -0.5), (1.0, 0.5), (0.0, 1.25)]
                .map(|(r, y)| ([r * x, y, r * z], w))
        })
        .unzip();
    let u = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let v = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let wall = NurbsSurface::new(
        KnotVector::new(2, u).unwrap(),
        KnotVector::new(3, v).unwrap(),
        Net::new(9, 4, points).unwrap(),
        Some(Net::new(9, 4, weights).unwrap()),
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let wall = (
        Surface::Nurbs(Arc::new(wall)),
        Extent2d::from_bounds(0.0, 0.0, 0.25 + 1e-6, 1.0).unwrap(),
    );
    let end = Plane::new(frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]));
    let end = (
        Surface::Plane(end),
        Extent2d::from_bounds(0.0, -2.0, 1.5, 2.0).unwrap(),
    );
    let tol = mm(1e-5);
    for [(a, ae), (b, be)] in [[&wall, &end], [&end, &wall]] {
        let (t, owed) = super::intersect_sampled(
            a,
            ae,
            b,
            be,
            [Accuracy::ZERO; 2],
            Resolution::new(tol).unwrap(),
            mm(5e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            t.branches.is_empty() && t.touches.is_empty() && t.nodes.is_empty(),
            "{t:?}"
        );
        assert_eq!((t.owed, owed), (None, Some(Owed::InteriorStart)));
    }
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
        Surface::Torus(Torus::new(f, m, s, Sense::Forward).unwrap())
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
        &[],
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

/// Two sheets over `x` from 0 to 62.5 and `y` from 0 to 40: the first with the given heights over
/// `x` and slopes at six knots 12.5 apart, less `(y - 13)^2 / 50`, the second flat. Both are
/// twisted by `t (x - 25) (y - 13)`, which leaves where they cross as it is and neither a plane.
fn bumps_over_flat(heights: [(f64, f64); 6], t: f64) -> ([Surface; 2], Extent2d) {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    const STEP: f64 = 12.5;
    let mut along = vec![(0.0, heights[0].0)];
    let mut knots = vec![0.0];
    for (k, w) in (0_u8..).zip(heights.windows(2)) {
        let (x, [(p, dp), (q, dq)]) = (f64::from(k) * STEP, [w[0], w[1]]);
        knots.extend([x; 3]);
        along.push((x + STEP / 3.0, p + dp * STEP / 3.0));
        along.push((x + 2.0 * STEP / 3.0, q - dq * STEP / 3.0));
        along.push((x + STEP, q));
    }
    let end = STEP * 5.0;
    knots.extend([end; 4]);
    // `(y - 13)^2 / 50` over `y` from 0 to 40, taken off.
    let across = [(0.0, 169.0), (20.0, -351.0), (40.0, 729.0)];
    let net = |rows: &[(f64, f64)], ku: Vec<f64>, off: f64| {
        let points = (rows.iter())
            .flat_map(|&(x, z)| {
                across.map(|(y, w)| [x, y, z - off * w / 50.0 + t * (x - 25.0) * (y - 13.0)])
            })
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(if rows.len() == 2 { 1 } else { 3 }, ku).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 40.0, 40.0, 40.0]).unwrap(),
            Net::new(rows.len(), 3, points).unwrap(),
            None,
        );
        Surface::Nurbs(Arc::new(s.unwrap()))
    };
    let bumps = net(&along, knots, 1.0);
    let flat = net(&[(0.0, 0.0), (end, 0.0)], vec![0.0, 0.0, end, end], 0.0);
    let e = Extent2d::from_bounds(0.0, 0.0, end, 40.0).unwrap();
    ([bumps, flat], e)
}

/// How many of the branches are open and how many closed.
fn open_and_closed(t: &Traced) -> [usize; 2] {
    let closed = |b: &&super::Branch| matches!(b.ends, super::Ends::Closed);
    let n = t.branches.iter().filter(closed).count();
    [t.branches.len() - n, n]
}

/// A small loop beside another curve, in the search of pairs with no plans (row PF9780): two sheets
/// cross along a line near `x = 55` and share a closed lens 1e-3 deep about (25, 13), on a knot line
/// of one and off every middle of a piece. The search landed on the long curve alone and answered it
/// with nothing said of the lens. (No pair asked by the front door is known to come here and be
/// answered with a second curve; the search is asked itself.)
#[test]
fn a_search_that_finds_one_curve_keeps_the_small_loop_beside_it() {
    // The lens is at the third knot.
    let heights = [
        (-2.0, 0.0),
        (-1.0, 0.1),
        (1e-3, 0.0),
        (-1.0, -0.1),
        (-1.0, 0.1),
        (1.0, 0.0),
    ];
    let ([bumps, flat], e) = bumps_over_flat(heights, 0.0);
    for [a, b] in [[&bumps, &flat], [&flat, &bumps]] {
        let got = super::searched(
            [a, b],
            [&e, &e],
            [Accuracy::ZERO; 2],
            res(),
            zone(),
            super::Rule::SAMPLED,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let (t, _) = got.unwrap().expect("the search answers");
        assert_eq!(open_and_closed(&t), [1, 1]);
    }
}

/// The planned march keeps a loop that a critical point's empty ray tells of, though no point solve
/// from the pieces' middles finds the common normal in it (rows PF9670, PF9787): sheets as above,
/// neither a plane, the bump leaning so that the solve misses. At `x` = 25 they cross at `y` = 13
/// less and plus the root of 0.05.
#[test]
fn a_leaning_bump_keeps_its_small_loop_beside_a_long_curve() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    for slope in [0.0, 0.01, 0.05] {
        let heights = [
            (-2.0, 0.0),
            (-1.0, slope),
            (1e-3, -0.005),
            (-1.0, -slope),
            (-1.0, 0.1),
            (1.0, 0.0),
        ];
        for twist in [1e-4, 1e-3, 1e-2] {
            let ([bumps, flat], e) = bumps_over_flat(heights, twist);
            for [a, b] in [[&bumps, &flat], [&flat, &bumps]] {
                let (t, _) = super::moved(
                    a,
                    &e,
                    b,
                    &e,
                    [Accuracy::ZERO; 2],
                    None,
                    &[],
                    res,
                    res.approx(),
                    true,
                    false,
                    None,
                    super::Rule::SAMPLED,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(open_and_closed(&t), [1, 1], "slope {slope} twist {twist}");
            }
        }
    }
}

/// The starts about a common normal lie on both surfaces, wherever the pair's pieces end (row
/// PF9780): a sheet whose curvature across `v` jumps at a knot, with its lowest line 4e-6 past the
/// knot, over a flat one. The pair of the piece below the knot counts the common normal in, within
/// the coincidence, and takes no ray from it: on its own formula the ray's root was 1.6e-4 off the
/// surface. The pair of the piece above holds it and has its ray. A budget that runs out names the
/// caller's limit.
#[test]
fn a_ray_from_a_common_normal_stays_on_its_own_piece() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    const PAST: f64 = 4e-6;
    let res = Resolution::new(mm(1e-5)).unwrap();
    for w in [1e-3, 1e-4, 2e-5] {
        for k in [1e6, 1e7] {
            let (kv, off) = (
                vec![-w, -w, -w, 0.0, 0.0, 1.0, 1.0, 1.0],
                PAST * PAST - 5e-4,
            );
            // `(u - 0.3)^2 - 5e-4 + d^2 - 2 d v + c v^2`, `c` being `k` below 0 and 1 above.
            let along = [(0.0, 0.09), (0.5, -0.21), (1.0, 0.49)];
            let across = [
                (-w, 2.0 * PAST * w + k * w * w),
                (-0.5 * w, PAST * w),
                (0.0, 0.0),
                (0.5, -PAST),
                (1.0, 1.0 - 2.0 * PAST),
            ];
            let net = |on: f64| {
                let points = (along.iter())
                    .flat_map(|&(x, p)| across.map(|(y, q)| [x, y, on * (p + q + off)]))
                    .collect();
                let s = NurbsSurface::new(
                    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                    KnotVector::new(2, kv.clone()).unwrap(),
                    Net::new(3, 5, points).unwrap(),
                    None,
                );
                Surface::Nurbs(Arc::new(s.unwrap()))
            };
            let (a, b) = (net(1.0), net(0.0));
            let e = Extent2d::from_bounds(0.0, -w, 1.0, 1.0).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let acc = [Accuracy::ZERO; 2];
            let survey = super::Survey::new(&a, &e, &b, &e, acc, res, &mut budget, &stop).unwrap();
            let tol = survey.candidates().tolerance();
            let mut asked = [0, 0];
            for p in survey.candidates().pairs() {
                let above = p.a.uv.y_min() >= 0.0;
                if p.b.uv.y_min() < 0.0 {
                    continue;
                }
                let seeds = survey.loop_starts(p, &mut budget, &stop).unwrap();
                let rays = (seeds.iter())
                    .filter(|s| s.site == super::loops::Site::Ray)
                    .count();
                assert_eq!(rays, usize::from(above), "w {w} k {k}");
                for s in &seeds {
                    let [on_a, on_b] = [a.point(s.uv[0]), b.point(s.uv[1])];
                    let apart = (s.point - on_a).length().max((s.point - on_b).length());
                    assert!(apart <= tol, "{s:?}: {apart}");
                }
                asked[usize::from(above)] += 1;

                let mut one = Budget::new(1);
                let limit = SsiError::Budget(Exhausted { limit: 1 });
                assert_eq!(survey.loop_starts(p, &mut one, &stop), Err(limit));
                assert_eq!(one.used(), 2);
            }
            assert_eq!(asked, [1, 1], "w {w} k {k}");
        }
    }
}

/// A common normal at a saddle of the height between two surfaces has no loop about it and is not
/// taken; one that is not told from a flat place is, as an extreme's is (row PF9787). Two sheets
/// both curved by 1/6 along `y`, one more than the other by `c`, and curved apart along `x`: at `c`
/// about 0 they are tangent along a line but for rounding, and the sign of `c` says nothing. Turned
/// off the axes, so that nothing is exact.
#[test]
fn a_common_normal_is_passed_over_at_a_clear_saddle_only() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let turned = frame([3.0, -7.0, 11.0], [0.3, -0.5, 0.8], [1.0, 0.4, 0.1]);
    // `p x^2 + q y^2 + off` over -1 to 1.
    let sheet = |p: f64, q: f64, off: f64| {
        let at = |c: f64, i: i32| if i == 0 { -c } else { c };
        let points = (-1..=1)
            .flat_map(|i| (-1..=1).map(move |j| (i, j)))
            .map(|(i, j)| {
                let z = at(p, i) + at(q, j) + off;
                let w = turned.to_world(Point3::new(f64::from(i), f64::from(j), z));
                [w.x, w.y, w.z]
            })
            .collect();
        let k = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(k(), k(), Net::new(3, 3, points).unwrap(), None);
        Surface::Nurbs(Arc::new(s.unwrap()))
    };
    let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    for (c, taken) in [
        (-0.1, false),
        (-1e-3, false),
        (-1e-9, true),
        (1e-9, true),
        (1e-3, true),
        (0.1, true),
    ] {
        let (a, b) = (
            sheet(0.25, 1.0 / 12.0 + c, -1e-3),
            sheet(0.0, 1.0 / 12.0, 0.0),
        );
        for [a, b] in [[&a, &b], [&b, &a]] {
            let acc = [Accuracy::ZERO; 2];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let survey = super::Survey::new(a, &e, b, &e, acc, res, &mut budget, &stop).unwrap();
            let found = survey.candidates();
            let any = (found.pairs().iter()).any(|p| {
                super::interior::common_normal([a, b], [&e, &e], p, found.tolerance()).is_some()
            });
            assert_eq!(any, taken, "c {c}");
        }
    }
}

/// A common normal at a strict extreme is taken however the second surface's parameters lie (row
/// PF9787, review 1341Z): the height `2^-14 - (x^2 + y^2) / 2` between a saddle sheet and one whose
/// two tangents are 1.1e-8 apart in direction. A change of parameters worked out through the squares
/// of those tangents made a saddle of it, with the saddle sheet asked first.
#[test]
fn a_common_normal_at_an_extreme_is_taken_in_skew_parameters() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let sheet = |w: f64, at: &dyn Fn([f64; 2], [f64; 2]) -> [f64; 3]| {
        // Controls of the coordinate and of its square over -w to w.
        let row = [(-w, w * w), (0.0, -w * w), (w, w * w)];
        let points = (row.iter())
            .flat_map(|&(u, uu)| row.map(|(v, vv)| at([u, uu], [v, vv])))
            .collect();
        let k = || KnotVector::new(2, vec![-w, -w, -w, w, w, w]).unwrap();
        let s = NurbsSurface::new(k(), k(), Net::new(3, 3, points).unwrap(), None);
        Surface::Nurbs(Arc::new(s.unwrap()))
    };
    // 3 / 2^28 and 1 / 2^14.
    let (d, h) = (3.0 / 268_435_456.0, 1.0 / 16_384.0);
    // 2^21.
    let wide = 2_097_152.0;
    let a = sheet(1.0, &|[x, xx], [y, yy]| [x, y, h + (yy - xx) / 2.0]);
    let b = sheet(wide, &|[u, _], [v, vv]| [u + v, d * v, d * d * vv]);
    let over = |w: f64| Extent2d::from_bounds(-w, -w, w, w).unwrap();
    let (ae, be) = (over(1.0), over(wide));
    let res = Resolution::new(mm(1e-5)).unwrap();
    for ([a, b], [ae, be]) in [([&a, &b], [&ae, &be]), ([&b, &a], [&be, &ae])] {
        let acc = [Accuracy::ZERO; 2];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let survey = super::Survey::new(a, ae, b, be, acc, res, &mut budget, &stop).unwrap();
        let found = survey.candidates();
        let any = (found.pairs().iter()).any(|p| {
            super::interior::common_normal([a, b], [ae, be], p, found.tolerance()).is_some()
        });
        assert!(any);
    }
}

/// The veto at a saddle reads a net's spans only where they are few (row PF9787, review 1343U): a
/// saddle over a flat net whose `n` spans along x lie within 2^-24, all inside the box asked about.
/// Of more than sixteen none is read, and the place stays a reason to look, paid for by the caller.
#[test]
fn a_common_normal_on_a_crowded_net_reads_none_of_its_spans() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let net = |ku: KnotVector, kv: KnotVector, rows: Vec<Vec<[f64; 3]>>| {
        let points = Net::new(rows.len(), rows[0].len(), rows.concat()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, points, None).unwrap()))
    };
    // (u, v, (u^2 - v^2) / 4) over -1 to 1: the controls of a square are 1, -1, 1.
    let k = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    let row = [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)];
    let at = |(u, uu): (f64, f64)| row.map(|(v, vv)| [u, v, (uu - vv) / 4.0]).to_vec();
    let a = net(k(), k(), row.map(at).to_vec());
    let ae = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    // 2^-25.
    let w = 1.0 / 33_554_432.0;
    let be = Extent2d::from_bounds(-w, -1.0, w, 1.0).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    for (n, taken) in [(9, false), (33, true), (129, true), (513, true)] {
        let xs = (0..=n).map(|i| w * (f64::from(2 * i - n) / f64::from(n)));
        let xs: Vec<f64> = xs.collect();
        let ku = [&[-w], xs.as_slice(), &[w]].concat();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let rows = (xs.iter()).map(|&x| vec![[x, -1.0, 0.0], [x, 1.0, 0.0]]);
        let b = net(KnotVector::new(1, ku).unwrap(), kv, rows.collect());
        let acc = [Accuracy::ZERO; 2];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let survey = super::Survey::new(&a, &ae, &b, &be, acc, res, &mut budget, &stop).unwrap();
        let found = survey.candidates();
        let off = |p: &super::pieces::PiecePair| p.b.uv.mid().x.abs() + p.a.uv.mid().x.abs();
        let pair = (found.pairs().iter()).min_by(|p, q| off(p).total_cmp(&off(q)));
        let pair = pair.unwrap();
        let place = super::interior::common_normal([&a, &b], [&ae, &be], pair, found.tolerance());
        assert_eq!(place.is_some(), taken, "{n} spans");
        let got = survey.loop_starts(pair, &mut Budget::new(0), &stop);
        assert_eq!(got.is_err(), taken, "{n} spans: {got:?}");
        if taken {
            assert_eq!(got, Err(SsiError::Budget(Exhausted { limit: 0 })));
        }
    }
}
