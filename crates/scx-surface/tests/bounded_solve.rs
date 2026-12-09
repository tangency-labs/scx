// Written for solidcorex. Apache-2.0.
//! The pin's #26476 ("bounded surface solves expose the distance proof to classification")
//! checked on scx's own route. The pin's bounded point solve may drop a candidate beyond its
//! target only with a certified lower bound of the whole domain's distance; scx's NURBS
//! inversion drops a patch only by its certified hull bound ([`Surface::invert`]), and the
//! bound itself is [`Surface::distance_floor`] (the pin's `surface_distance_lower_bound`,
//! closed form for a plane: its `plane_distance_lower_bound`). The pin's tests, in scx form:
//! - the arch's nearest points to `(1/2, 1/2, -10)` are `sqrt(100.25)` away: a target of 9
//!   is excluded by the floor, which never passes that distance, and the foot is exact;
//! - the quadratic-by-linear patch whose solver candidate was a corner beyond a target of
//!   1.847 while a point within it exists: the foot is no farther than that witness, and no
//!   floor asked for the target can prove the target band empty;
//! - all four weights -1 (the same point set as weights 1): the pin's positive-weight hull
//!   certificate does not cover it, so it keeps the real foot 2 away. scx refuses such a net
//!   at construction (weights must be positive), and the same surface with weights 1 has
//!   that foot;
//! - a plane far from the origin: the closed-form floor is the distance to within rounding
//!   and never more (the pin's widened displacement).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Foot, Plane, Surface};

fn nurbs(
    (pu, pv): (usize, usize),
    ku: Vec<f64>,
    kv: Vec<f64>,
    rows: usize,
    points: Vec<[f64; 3]>,
) -> Surface {
    let u = KnotVector::new(pu, ku).unwrap();
    let v = KnotVector::new(pv, kv).unwrap();
    let cols = points.len() / rows;
    Surface::from(NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), None).unwrap())
}

fn foot(s: &Surface, p: Point3) -> Foot<Point2> {
    s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .into_foot()
}

/// The arch `(u, v, 2u(1 - u))` over `[0, 1]^2`, quadratic in `u`, linear in `v` (the pin's
/// `arch`, p4 tests).
fn arch() -> Surface {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 1.0, z]];
    let points = [row(0.0, 0.0), row(0.5, 1.0), row(1.0, 0.0)].concat();
    nurbs(
        (2, 1),
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        3,
        points,
    )
}

/// Pin `a_bounded_solve_returns_its_domain_distance_certificate` and
/// `a_target_distance_bounds_a_minimize`: closed form `|S - p|^2 = 100.25 + 39u(1 - u)` at
/// `v = 1/2`, least at `u` 0 or 1.
#[test]
fn the_arch_floor_excludes_a_near_target_and_its_foot_is_the_closed_form() {
    let s = arch();
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let p = Point3::new(0.5, 0.5, -10.0);
    let exact = 100.25_f64.sqrt();
    let tol = 1e-6;
    // A target of 9: the floor asked for the band proves it empty, never past the distance.
    let far = s.distance_floor(p, Some(&dom), 9.0 + tol).unwrap();
    assert!(far > 9.0 + tol && far <= exact, "{far}");
    // A target of 11 holds the minimum: no floor may prove that band empty.
    let near = s.distance_floor(p, Some(&dom), 11.0 + tol).unwrap();
    assert!(near <= exact, "{near}");
    let f = foot(&s, p);
    assert!((f.distance - exact).abs() < 1e-12, "{f:?}");
    assert!(
        (s.point(f.at).distance(p) - f.distance).abs() < 1e-12,
        "{f:?}"
    );
    assert!((f.at.y - 0.5).abs() < 1e-9, "{f:?}");
    assert!(f.at.x.min(1.0 - f.at.x) < 1e-9, "{f:?}");
}

/// Pin `a_target_distance_never_empties_a_minimize_with_a_point_within_it` (#20483, the
/// goldens' `matrix_0069`): the pin's solver candidate is the corner `(u1, 1)`, beyond a target
/// of 1.847, while `(u1, 0.715)` lies within it.
#[test]
fn a_patch_with_a_point_within_the_target_has_a_foot_no_farther() {
    let (u0, u1) = (0.6180686791137355, 3.5225152313052512);
    let points = vec![
        [
            -0.17305149026657834,
            -0.03346908101705068,
            0.12396611893554604,
        ],
        [0.08583970969907223, 1.0253179032590498, -0.5613949912243834],
        [
            0.8044779710024103,
            -0.17434933740555447,
            -0.09841187988082518,
        ],
        [1.007550194126116, 0.8615878352372972, -0.4012642745306253],
        [2.1396832703821573, 0.17500811210056272, 0.5199135561009172],
        [1.8351039035975116, 0.9379205668584327, 0.14562033638753827],
    ];
    let s = nurbs(
        (2, 1),
        vec![u0, u0, u0, u1, u1, u1],
        vec![0.0, 0.0, 1.0, 1.0],
        3,
        points,
    );
    let dom = Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap();
    let p = Point3::new(1.9758618749156707, 1.5474606483386255, 1.8929611293797999);
    let tol = 2.1396832703821572e-6;
    let target = 1.847;
    let witness = s.point(Point2::new(u1, 0.715)).distance(p);
    let corner = s.point(Point2::new(u1, 1.0)).distance(p);
    assert!(witness < target - tol, "{witness}");
    assert!(corner > target + tol, "{corner}");
    // No floor proves the target band empty: a point lies within it.
    let floor = s.distance_floor(p, Some(&dom), target + tol).unwrap();
    assert!(floor <= witness, "{floor} > {witness}");
    let f = foot(&s, p);
    assert!(
        (s.point(f.at).distance(p) - f.distance).abs() <= 1e-12,
        "{f:?}"
    );
    assert!(f.distance <= witness, "{f:?} > {witness}");
    assert!(f.distance >= floor, "{f:?} < {floor}");
}

/// Pin `an_uncertified_target_drop_keeps_a_real_surface_gap`: all four homogeneous weights
/// -1, the point set `(u, v, 0)`. scx takes no net with a weight not positive, so no search
/// meets one; the same surface with its weights scaled to 1 has the foot `(1/4, 1/4, 0)`, 2
/// from `(1/4, 1/4, 2)`.
#[test]
fn a_net_of_negative_weights_is_refused_and_its_point_set_has_the_real_foot() {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    // The pin's homogeneous net, `w P` with `w = -1`.
    let weighted = vec![
        [0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [-1.0, -1.0, 0.0],
    ];
    let negative = NurbsSurface::from_homogeneous(
        knots(),
        knots(),
        Net::new(2, 2, weighted).unwrap(),
        Net::new(2, 2, vec![-1.0; 4]).unwrap(),
    );
    assert!(negative.is_err(), "{negative:?}");
    let s = nurbs(
        (1, 1),
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    let p = Point3::new(0.25, 0.25, 2.0);
    let f = foot(&s, p);
    assert!(
        s.point(f.at).distance(Point3::new(0.25, 0.25, 0.0)) < 1e-12,
        "{f:?}"
    );
    assert!((f.distance - 2.0).abs() < 1e-12, "{f:?}");
    // The floor of a band short of the foot proves it empty, and never passes the foot.
    let floor = s.distance_floor(p, None, 1.0 + 0.125).unwrap();
    assert!(floor > 1.125 && floor <= 2.0, "{floor}");
}

/// Pin `plane_distance_lower_bound` (moved from its goldens' certifier, its displacement
/// widened for large coordinates): a plane and a point both far from the origin.
#[test]
fn a_far_planes_floor_is_its_distance_and_never_more() {
    let o = Point3::new(1.0e8, -3.0e7, 2.5e8);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let s = Surface::Plane(Plane::new(
        Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    for dz in [0.75, -0.75, 1e-3, 0.0] {
        let p = Point3::new(o.x + 0.3, o.y - 0.2, o.z + dz);
        // The stored difference is exact here (Sterbenz): the true distance of the stored point.
        let exact = (p.z - o.z).abs();
        let floor = s.distance_floor(p, None, 0.0).unwrap();
        assert!(floor <= exact, "{dz}: {floor} > {exact}");
        assert!(
            floor >= exact * (1.0 - 1e-12) - 1e-300,
            "{dz}: {floor} {exact}"
        );
    }
}
