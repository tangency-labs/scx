// Written for solidcorex. Apache-2.0.
//! The step cap of one geodesic, which no public call tells from an end that did not settle.

use super::*;

/// Row `PF6493`: a plane strip as a net of degree one whose parameter runs out at `x = 1`: along
/// `x` it is `t / (t + 1)`, `t` from 0 to 1e9. From `x = 0` to `1 - g` the parameter lines bend by
/// `2 ln(1 / g)` in all, so a count of `n` steps takes some `n ln(1 / g) / 2` of them ([`BENDS`]):
/// for `g = 1e-8` about 19200 at 2048, under the cap of 32768, and 38300 at 4096, past
/// it. The first ends at `x = 1 - g`; the second is refused, not ended by one long step.
#[test]
fn a_step_count_that_runs_to_the_cap_is_refused() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = 1e9 + 1.0;
    let far = 1e9 / w;
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [far, 0.0, 0.0],
        [far, 4.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap()),
    )
    .unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let d = 1.0 - 1e-8;
    let mut shoot = Shoot::new(&s, &dom, None, d, Side::Left, 1e-6, &mut budget, &stop);
    let (start, _, _) = shoot
        .leaving_point(Point3::new(0.0, 2.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap();
    let (end, _, stopped) = shoot.integrate_over(start, 2048, d).unwrap();
    assert_eq!(stopped, None);
    assert!((s.point(end).x - d).abs() <= 1e-9, "{end:?}");
    assert_eq!(
        shoot.integrate_over(start, 4096, d).unwrap_err(),
        GeodesicOffsetError::NotSettled
    );
}

/// Row `PF6493`: a geodesic pays for every step tried, not for its foot alone. A net's quarter
/// cylinder of radius 5: with the foot found and ten steps left, the way across it and a count
/// of steps are refused as out of budget, and a count that ends has paid for all its steps.
#[test]
fn a_geodesic_s_steps_are_paid_for_after_its_foot() {
    let k =
        |p| scx_nurbs::KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let row = |x: f64, y: f64| [[x, y, 0.0], [x, y, 8.0]];
    let pts = [row(5.0, 0.0), row(5.0, 5.0), row(0.0, 5.0)].concat();
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(2),
        k(1),
        scx_nurbs_surface::Net::new(3, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let (from, along) = (Point3::new(5.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.5));
    let stop = Stop::new();
    let out = |limit| {
        GeodesicOffsetError::Surface(SurfaceError::Exhausted(scx_num::budget::Exhausted {
            limit,
        }))
    };
    let mut budget = Budget::unlimited();
    let mut shoot = Shoot::new(&s, &dom, None, 6.0, Side::Left, 1e-6, &mut budget, &stop);
    let (start, _, _) = shoot.leaving_point(from, along).unwrap();
    let foot = shoot.budget.used();
    shoot.integrate_over(start, 256, 6.0).unwrap();
    assert!(shoot.budget.used() >= foot + 256);

    let mut few = Budget::new(foot + 10);
    let mut shoot = Shoot::new(&s, &dom, None, 6.0, Side::Left, 1e-6, &mut few, &stop);
    let (start, _, _) = shoot.leaving_point(from, along).unwrap();
    assert_eq!(
        shoot.integrate_over(start, 256, 6.0).unwrap_err(),
        out(foot + 10)
    );
    let way = |limit| {
        let mm = Length::from_mm;
        let mut budget = Budget::new(limit);
        geodesic_way(&s, &dom, from, along, mm(6.0), mm(1e-6), &mut budget, &stop)
    };
    assert_eq!(way(foot + 10).unwrap_err(), out(foot + 10));
    assert!((way(u64::MAX).unwrap().ran - 6.0).abs() < 1e-9);
}

/// A box longer across than the limit by less than a rounding, in its diagonal or in one side, whose
/// length reads as the limit itself: it is not proved within it. One shorter by 1e-14 of it is.
#[test]
fn a_box_a_rounding_longer_than_the_limit_is_not_within_it() {
    let most = 1e-6;
    let over = |lo: [f64; 3], hi: [f64; 3]| {
        Extent3d::from_bounds(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]).unwrap()
    };
    for b in [
        over([0.0; 3], [most, 1e-20, 0.0]),
        over([0.0, -1e-30, 0.0], [0.0, most, 0.0]),
    ] {
        assert_eq!(b.size().length().to_bits(), most.to_bits());
        assert!(!is_within(&b, most), "{b:?}");
    }
    let near = most * (1.0 - 1e-14);
    assert!(is_within(&over([0.0; 3], [near, 0.0, 0.0]), most));
    assert!(is_within(
        &over([0.0; 3], [0.6 * near, 0.0, 0.8 * near]),
        most
    ));
    assert!(is_within(&over([1.0; 3], [1.0; 3]), most));
}

/// The stop a test wants set (its address), and the units paid at which [`paid`] sets it.
static STOP_AT: std::sync::Mutex<Vec<(usize, u64)>> = std::sync::Mutex::new(Vec::new());

/// A step is tried and paid for, `used` units in all.
pub(super) fn paid(used: u64, stop: &Stop) {
    let wanted = (std::ptr::from_ref(stop).addr(), used);
    if STOP_AT.lock().unwrap().contains(&wanted) {
        stop.set();
    }
}

/// Issue #5061: from where a sheet's speed is least, the first step is halved over and over
/// ([`STAGE_BENDS`]). Each try is a unit of the caller's budget, and the stop is read before the next:
/// a budget that runs out at any of the first ten tries refuses there, and a stop set at one ends it
/// with nothing more paid.
#[test]
fn a_step_halved_over_and_over_is_paid_for_and_can_be_stopped() {
    let k = scx_nurbs::KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    let across = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    // x = 0.00005 (u - 0.5) + 20 (u - 0.5)^3
    let (end, slope) = (2.500025, 15.00005 / 3.0);
    let xs = [-end, slope - end, end - slope, end];
    let pts = (xs.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])).collect();
    let net = scx_nurbs_surface::Net::new(4, 2, pts).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(k, across, net, None).unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let d = 1.6;
    let run = |limit: Option<u64>, stop_at: Option<u64>| {
        let stop = Stop::new();
        let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
        let mut shoot = Shoot::new(&s, &dom, None, d, Side::Left, 1e-5, &mut budget, &stop);
        let (from, along) = (Point3::new(0.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let (start, _, _) = shoot.leaving_point(from, along).unwrap();
        let foot = shoot.budget.used();
        let key = std::ptr::from_ref(&stop).addr();
        STOP_AT.lock().unwrap().extend(stop_at.map(|at| (key, at)));
        let end = shoot.integrate_over(start, FIRST_STEPS, d);
        STOP_AT.lock().unwrap().retain(|(of, _)| *of != key);
        (end, foot, shoot.budget.used())
    };
    let (end, foot, used) = run(None, None);
    assert_eq!(end.unwrap().2, None);
    assert!(used > foot + 11, "{foot} {used}");
    // the first step is 0.1 long and the parameter runs 20000 a unit of length there, so even after
    // ten halvings it is longer than the box: every try below is one of the first step
    for tries in 1..=10 {
        let limit = foot + tries;
        let out = scx_num::budget::Exhausted { limit };
        let (end, _, used) = run(Some(limit), None);
        let refused = GeodesicOffsetError::Surface(SurfaceError::Exhausted(out));
        assert_eq!((end.unwrap_err(), used), (refused, limit + 1), "{tries}");
        let (end, _, used) = run(None, Some(limit));
        let refused = GeodesicOffsetError::Surface(SurfaceError::Stopped);
        assert_eq!((end.unwrap_err(), used), (refused, limit), "{tries}");
    }
}
