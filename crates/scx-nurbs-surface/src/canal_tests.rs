// Written for solidcorex. Apache-2.0.
//! The moved canal net against the closed form: a torus is the canal surface of radius `r`
//! about its centre circle, and moved to `r'` it is the torus of tube `r'`, point by point at
//! the same parameters (the pin's `canal_of_radius`, row PF4452).

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::NurbsSurface;
use crate::canal::{CanalError, SpineMap};

const AT: [Approach; 2] = [Approach::Above, Approach::Above];
const CENTRE: f64 = 10.0;

/// The circle of radius `r` about `c`, rational quadratic on nine points.
fn circle(c: [f64; 2], r: f64) -> NurbsCurve<2> {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let unit = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let points = unit
        .iter()
        .map(|p| [c[0] + r * p[0], c[1] + r * p[1]])
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points,
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

/// The torus of tube `r` about the circle of radius [`CENTRE`] in the xy plane (the tube's
/// circle along `u`, the centre circle along `v`), and that centre circle as a curve in space
/// on the same parameter as `v`.
fn torus(r: f64) -> (NurbsSurface<3>, NurbsCurve<3>) {
    let net =
        NurbsSurface::swung(&circle([CENTRE, 0.0], r), &circle([0.0, 0.0], 1.0), 1.0).unwrap();
    let c = circle([0.0, 0.0], CENTRE);
    let spine = NurbsCurve::new(
        c.knot_vector().clone(),
        c.points().iter().map(|p| [p[0], p[1], 0.0]).collect(),
        c.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    (net, spine)
}

fn grid() -> impl Iterator<Item = [f64; 2]> {
    (0..=8).flat_map(|i| (0..=16).map(move |j| [f64::from(i) / 8.0, f64::from(j) / 16.0]))
}

const ALONG_V: SpineMap = SpineMap {
    a: 0.0,
    b: 1.0,
    along_v: true,
};

#[test]
fn a_torus_moved_to_another_tube_radius_is_that_torus_at_the_same_parameters() {
    let (r, moved) = (3.0, 2.0);
    let (net, spine) = torus(r);
    let out = net.canal_moved(&spine, ALONG_V, r, moved).unwrap();
    // along the spine the degree is the net's plus the spine's; across it is kept
    assert_eq!(out.degree(crate::ParamAxis::V), 4);
    assert_eq!(out.degree(crate::ParamAxis::U), 2);
    let (want, _) = torus(moved);
    for uv in grid() {
        let p = out.point(uv, AT).unwrap();
        let q = want.point(uv, AT).unwrap();
        let gap = fmath::hypot(fmath::hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2]);
        assert!(gap < 1e-12, "{uv:?}: {gap}");
        // on the torus of tube `moved` about the centre circle
        let tube = fmath::hypot(fmath::hypot(p[0], p[1]) - CENTRE, p[2]);
        assert!((tube - moved).abs() < 1e-12, "{uv:?}: {tube}");
    }
}

#[test]
fn a_net_off_its_spine_or_a_radius_not_above_zero_has_no_moved_canal() {
    let (net, spine) = torus(3.0);
    // a spine on another parameter range: the net's spans fall off it
    let off = SpineMap { a: 5.0, ..ALONG_V };
    assert_eq!(
        net.canal_moved(&spine, off, 3.0, 2.0).err(),
        Some(CanalError::NotPaired)
    );
    for (r, m) in [(0.0, 1.0), (3.0, 0.0), (f64::NAN, 1.0), (3.0, -1.0)] {
        assert_eq!(
            net.canal_moved(&spine, ALONG_V, r, m).err(),
            Some(CanalError::Radius)
        );
    }
}

#[test]
fn a_torus_is_proved_on_its_canal_and_its_offset_is_the_moved_canal() {
    let (r, moved) = (3.0, 4.5);
    let (net, spine) = torus(r);
    assert!(net.canal().is_none());
    let proved = net
        .clone()
        .with_proved_canal(spine.clone(), ALONG_V, r)
        .unwrap();
    let canal = proved.canal().unwrap();
    assert!(canal.bound() < 1e-12, "{}", canal.bound());
    assert!((canal.radius() - r).abs() < f64::EPSILON);
    // the tag is a proof about the same net: equal to it untagged
    assert_eq!(proved, net);
    let out = proved.moved_on_canal(moved).unwrap().unwrap();
    let (want, _) = torus(moved);
    for uv in grid() {
        let p = out.point(uv, AT).unwrap();
        let q = want.point(uv, AT).unwrap();
        let gap = fmath::hypot(fmath::hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2]);
        assert!(gap < 1e-12, "{uv:?}: {gap}");
    }
    // the moved net is a new surface: no canal of its own
    assert!(out.canal().is_none());
}

/// The proof within a budget is the proof without one; one unit short of it, or once stopped, it
/// tells nothing of the net.
#[test]
fn a_canal_is_proved_within_the_budget() {
    let (net, spine) = torus(3.0);
    let prove = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let net = net.clone();
        let made = net.with_proved_canal_within(spine.clone(), ALONG_V, 3.0, &mut budget, stop);
        (made, budget.used())
    };
    let (go, set) = (Stop::new(), Stop::new());
    set.set();
    let (made, used) = prove(u64::MAX, &go);
    let want = (net.clone().with_proved_canal(spine.clone(), ALONG_V, 3.0)).unwrap();
    assert_eq!(made.unwrap().canal(), want.canal());
    // sixteen patches of degree 2 by 2 over a spine of degree 2
    assert_eq!(used, 16 * 9 * 5);
    assert!(prove(used, &go).0.is_ok());
    let kind = |made: Result<NurbsSurface<3>, CanalError>| made.unwrap_err().kind();
    assert_eq!(kind(prove(used - 1, &go).0), ErrorKind::Exhausted);
    assert_eq!(kind(prove(u64::MAX, &set).0), ErrorKind::Cancelled);
}

#[test]
fn a_net_off_the_canal_is_not_proved_on_it() {
    let (net, spine) = torus(3.0);
    assert_eq!(
        net.clone()
            .with_proved_canal(spine.clone(), ALONG_V, 3.0 + 1e-6)
            .err(),
        Some(CanalError::Off)
    );
    let along_u = SpineMap {
        along_v: false,
        ..ALONG_V
    };
    assert!(net.with_proved_canal(spine, along_u, 3.0).is_err());
}

#[test]
fn a_transform_a_reversal_and_a_refit_each_drop_the_canal() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Vec3;

    let (net, spine) = torus(3.0);
    let proved = net.with_proved_canal(spine, ALONG_V, 3.0).unwrap();
    assert!(proved.canal().is_some());
    // a clone shares it
    assert!(proved.clone().canal().is_some());
    let moved = proved
        .transformed(&Affine::translation(Vec3::new(1.0, 2.0, 3.0)))
        .unwrap();
    assert!(moved.canal().is_none());
    assert!(proved.reversed(crate::ParamAxis::V).canal().is_none());
    // a refit that changes the net: a knot taken out again (with nothing to take out,
    // the removal answers the same net, proof and all)
    let (net, spine) = torus(3.0);
    let knotted = net.insert_knot(crate::ParamAxis::V, 0.1, 1).unwrap();
    let proved_knotted = knotted.with_proved_canal(spine, ALONG_V, 3.0).unwrap();
    let refit = proved_knotted
        .remove_knots(&[crate::ParamAxis::V], [&[], &[]], 1e-9)
        .unwrap();
    assert_eq!(refit.removed, [0, 1]);
    assert!(refit.surface.canal().is_none());
    assert!(
        proved
            .insert_knot(crate::ParamAxis::V, 0.1, 1)
            .unwrap()
            .canal()
            .is_none()
    );
}
