// Written for solidcorex. Apache-2.0.
//! What a pair traced in its own frame claims where a net's side was kept one point there and so
//! stands off the net as stored (row `PF7605`, reading 1236H (b)). At `x = 2^36` the stored
//! numerators round by up to `7.6e-6`, so a claim that leaves the displacement out is false by
//! more than any rounding could explain.

use scx_num::fmath::hypot;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::general::restated::accuracies;

/// `2^36`, where neighbouring numbers are `1.5e-5` apart.
const FAR: f64 = 68_719_476_736.0;
/// The pole side's weight over the other's: `w P` rounds, `P` does not.
const EPS: f64 = 1.0 / 131_072.0;

/// The patch at `x = c + 1` from a side written as one point at `y = 0` to one `2 half` long at
/// `y = 2`, the point's weight `w`.
fn wedge(c: f64, w: f64) -> (Surface, Extent2d) {
    wedge_at(w, |y, z| [c + 1.0, y, z])
}

/// [`wedge`], its points placed by `at` from their `y` and `z`.
fn wedge_at(w: f64, at: impl Fn(f64, f64) -> [f64; 3]) -> (Surface, Extent2d) {
    let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![at(0.0, 0.0), at(0.0, 0.0), at(2.0, -1.0), at(2.0, 1.0)];
    let points = Net::new(2, 2, points).unwrap();
    let weights = Net::new(2, 2, vec![w, w, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(kv(), kv(), points, Some(weights)).unwrap();
    // off the pole itself: only what the move does is under test
    let uv = Extent2d::from_bounds(0.25, 0.0, 0.75, 1.0).unwrap();
    (s.into(), uv)
}

fn plane(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> (Surface, Extent2d) {
    let uv = Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap();
    (Surface::Plane(Plane::new(frame(o, z, x))), uv)
}

fn traced(a: &(Surface, Extent2d), b: &(Surface, Extent2d), res: f64) -> Traced {
    intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        [Accuracy::ZERO; 2],
        Resolution::new(mm(res)).unwrap(),
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn within(o: OnSurface) -> f64 {
    match o {
        OnSurface::Exact => 0.0,
        OnSurface::Within(l) => l.mm(),
    }
}

/// How far the wedge as stored lies from the plane `x = c + 1` at `u`: its numerator is
/// `w c + 1` where `w (c + 1)` stands for `w c + w`.
fn stands_off(w: f64, u: f64) -> f64 {
    (w - 1.0) * (1.0 - u) / (w * (1.0 - u) + u)
}

/// The reading's own case: the plane `y = 1` cuts the wedge along a line whose `x` is off by
/// `3.8e-6` as stored. Every bound of the answer holds it.
#[test]
fn a_kept_pole_s_displacement_is_in_every_bound_of_the_answer() {
    let w = 1.0 + EPS;
    let a = wedge(FAR, w);
    let Surface::Nurbs(n) = &a.0 else {
        panic!("a net");
    };
    // the stored numerator is the one the case is about
    assert_eq!(
        n.weighted_points().unwrap().get(0, 0).unwrap()[0],
        FAR * w + 1.0
    );
    let b = plane([FAR + 1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    for swap in [false, true] {
        let t = if swap {
            traced(&b, &a, 1e-5)
        } else {
            traced(&a, &b, 1e-5)
        };
        let [br] = &t.branches[..] else {
            panic!("{t:?}");
        };
        let net = usize::from(swap);
        assert!(br.curve.points().iter().all(|p| p[0] == FAR + 1.0));
        let u = br.pcurves[net].point(br.curve.domain().min()).x;
        let off = stands_off(w, u);
        assert!(off > 3.8e-6, "{off}");
        let on = within(br.certificate.on_surface[net]);
        assert!(on >= off, "{on} {off}");
        let CurveBound::ToIntersection(d) = br.certificate.curve else {
            panic!("a crossing at right angles is proved again: {br:?}");
        };
        // what is stated is of the size of what was moved: 7.6e-6, taken by both rows
        assert!(d.mm() >= off && d.mm() < 4e-5, "{d:?} {off}");
    }
}

/// Both sides moved: two wedges square to each other, each off by `3.8e-6` its own way. The
/// true crossing is off by both, and the bound holds the two together.
#[test]
fn two_kept_poles_displacements_add() {
    let w = 1.0 + EPS;
    let a = wedge_at(w, |s, z| [FAR + 1.0, FAR + s, z]);
    let b = wedge_at(w, |s, z| [FAR + s, FAR + 1.0, z]);
    let t = traced(&a, &b, 1e-5);
    let [br] = &t.branches[..] else {
        panic!("{t:?}");
    };
    let CurveBound::ToIntersection(d) = br.certificate.curve else {
        panic!("a crossing at right angles is proved again: {br:?}");
    };
    let t0 = br.curve.domain().min();
    let off = [0, 1].map(|k| {
        let u = br.pcurves[k].point(t0).x;
        let off = stands_off(w, u);
        let on = within(br.certificate.on_surface[k]);
        assert!(on >= off, "{k}: {on} {off}");
        off
    });
    // The stored walls stand `off` from `x = c + 1` and from `y = c + 1`, the lines are square.
    let [oa, ob] = off;
    assert!(d.mm() >= hypot(oa, ob), "{d:?} {off:?}");
}

/// A plane leaning `lean` from the wedge's own: the displacement moves their crossing along the
/// wedge by itself over the lean, far more than both displacements added. A claim of the
/// crossing holds that; where the lean is of the size of what the move does to the wedge's own
/// partials, none is made, and the distance from each surface is stated instead.
#[test]
fn a_near_tangent_pair_s_crossing_is_proved_again_or_not_claimed() {
    let w = 1.0 + EPS;
    let a = wedge(FAR, w);
    for (lean, claimed) in [(1e-2, true), (1e-3, true), (1e-4, false)] {
        let b = plane([FAR + 1.0, 1.0, 0.0], [1.0, lean, 0.0], [-lean, 1.0, 0.0]);
        let t = traced(&a, &b, 1e-6);
        let [br] = &t.branches[..] else {
            panic!("{lean}: {t:?}");
        };
        eprintln!("lean {lean}: {:?}", br.certificate);
        // Of the wedge as stored, `y` at `u`, and the `u` where it meets the plane.
        let y = |u: f64| 2.0 * u / (w * (1.0 - u) + u);
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let u = 0.5 * (lo + hi);
            if lean * (y(u) - 1.0) < stands_off(w, u) {
                lo = u;
            } else {
                hi = u;
            }
        }
        let off = stands_off(w, lo);
        let at = br.curve.points()[0];
        let true_err = hypot(y(lo) - at[1], off);
        // the case is one where the displacements added would not do
        assert!(true_err > 0.9 * off / lean, "{lean}: {true_err}");
        match br.certificate.curve {
            CurveBound::ToIntersection(d) => {
                assert!(claimed, "{lean}: {d:?}");
                assert!(d.mm() >= true_err, "{lean}: {d:?} {true_err}");
            }
            CurveBound::ToSurfaces(d) => {
                assert!(!claimed, "{lean}: {d:?}");
                assert!(d.mm() >= off, "{lean}: {d:?} {off}");
            }
        }
        assert_eq!(br.contact(), crate::analytic::Contact::Transversal);
        // and says why it states none
        let why = (!claimed).then_some(crate::general::Withheld::Displaced);
        assert_eq!(br.withheld(), why, "{lean}");
    }
}

/// A net with no side written as one point is answered as before, bit for bit: what its move
/// rounds is the local frame's own matter (`local`'s module doc).
#[test]
fn an_ordinary_far_net_s_answer_is_not_restated() {
    let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = 100_000.0;
    let points = vec![
        [c + 1.0, 0.0, -0.5],
        [c + 1.0, 0.0, 0.5],
        [c + 1.3, 2.0, -1.0],
        [c + 1.3, 2.0, 1.0],
    ];
    let points = Net::new(2, 2, points).unwrap();
    let weights = Net::new(2, 2, vec![0.9, 0.7, 1.0, 0.8]).unwrap();
    let s = NurbsSurface::new(kv(), kv(), points, Some(weights)).unwrap();
    let a = (
        Surface::from(s),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    );
    let b = plane([c + 1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let t = traced(&a, &b, 1e-5);
    let [br] = &t.branches[..] else {
        panic!("{t:?}");
    };
    let CurveBound::ToIntersection(d) = br.certificate.curve else {
        panic!("{br:?}");
    };
    // the trace's own bits, as before the displacement was carried
    assert_eq!(d.mm().to_bits(), 4_500_669_392_278_343_515);
    assert_eq!(
        br.certificate.on_surface.map(|o| within(o).to_bits()),
        [4_497_696_877_679_984_220, 4_442_356_099_619_830_256]
    );
}

/// What a pair is asked at: where neither side was moved off its place the caller's accuracies bit
/// for bit, whatever they are, and where one was both displacements in each.
#[test]
fn only_a_displaced_pair_s_accuracies_are_widened() {
    let acc = |x: f64| Accuracy::new(mm(x)).unwrap();
    let bits = |a: [Accuracy; 2]| a.map(|a| a.length().mm().to_bits());
    for given in [[0.0, 0.0], [1e-6, 0.0], [3.7e-6, 1.0 / 3.0 * 1e-5]] {
        let given = given.map(acc);
        assert_eq!(bits(accuracies(given, [0.0; 2]).unwrap()), bits(given));
        let [a, b] = accuracies(given, [2e-6, 5e-6]).unwrap();
        for (wide, given) in [a, b].into_iter().zip(given) {
            let by = wide.length().mm() - given.length().mm();
            assert!((by - 7e-6).abs() < 1e-18 && wide > given, "{by}");
        }
    }
}
