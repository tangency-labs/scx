// Written for solidcorex. Apache-2.0.
//! The arms of a crossing node on a window's side, one of them at a slight angle to that side
//! (row PF7767). The plane `z = 0` and the graph `z = (y - f(x)) (y - x)`, `f(x) = s x + c x^2`,
//! meet in the line `y = x` and the curve `y = f(x)`, which cross at the origin, on the side
//! `y = 0` of both windows. An arm is left out only where it is proved to leave: `y = x / 10` is
//! inside from the origin on, though never by more than a tenth of its way.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use crate::SsiError;
use crate::general::march::{ArmSight, Marched, Rule, Unmet, arms_of};
use crate::general::rim_curves::on_branch;
use crate::general::rims::Cut;
use crate::general::touch_end::TouchEnd;
use crate::general::{Branch, CurveBound, End, Ends, Traced, intersect, intersect_sampled};

const TOL: f64 = 1e-6;

fn net(order: [usize; 2], u: [f64; 2], v: [f64; 2], pts: Vec<[f64; 3]>) -> Surface {
    let kv = |n: usize, [lo, hi]: [f64; 2]| {
        let knots = [vec![lo; n], vec![hi; n]].concat();
        KnotVector::new(n - 1, knots).unwrap()
    };
    let [nu, nv] = order;
    let net = Net::new(nu, nv, pts).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(kv(nu, u), kv(nv, v), net, None).unwrap(),
    ))
}

/// The blossom of `x^k`, `k <= 3`, at `t`.
fn blossom(t: &[f64], k: usize) -> f64 {
    let n = t.len();
    let (mut sum, mut count) = (0.0, 0.0);
    for pick in 0_u32..1 << n {
        if pick.count_ones() as usize == k {
            let chosen = t.iter().enumerate().filter(|(i, _)| pick >> i & 1 == 1);
            sum += chosen.map(|(_, x)| x).product::<f64>();
            count += 1.0;
        }
    }
    sum / count
}

/// The plane `z = 0` in the chart `x = u + shear v`, `y = v / speed`, and the graph with `y` in
/// its own chart at the same speed; both over `y` in `0..=1`, `x` with room both ways.
fn pair(slope: f64, bend: f64, shear: f64, speed: f64) -> [(Surface, Extent2d); 2] {
    pair_at(0.0, slope, bend, shear, speed)
}

/// [`pair`] moved by `x0` along x, its parameters kept.
fn pair_at(x0: f64, slope: f64, bend: f64, shear: f64, speed: f64) -> [(Surface, Extent2d); 2] {
    let (lo, hi) = (-2.0, 2.0);
    let mut flat = Vec::new();
    for u in [lo, hi] {
        for v in [lo, hi] {
            flat.push([x0 + u + shear * v, v, 0.0]);
        }
    }
    let mut graph = Vec::new();
    for i in 0..4 {
        let x: Vec<f64> = (0..3).map(|k| if k < i { hi } else { lo }).collect();
        for j in 0..3 {
            let y: Vec<f64> = (0..2).map(|k| if k < j { hi } else { lo }).collect();
            let [x1, x2, x3] = [1, 2, 3].map(|k| blossom(&x, k));
            let [y1, y2] = [1, 2].map(|k| blossom(&y, k));
            let z = y2 - (1.0 + slope) * x1 * y1 + slope * x2 - bend * x2 * y1 + bend * x3;
            graph.push([x0 + x1, y1, z]);
        }
    }
    let v = [lo * speed, hi * speed];
    let e = |x: f64| Extent2d::from_bounds(-x, 0.0, x, speed).unwrap();
    [
        (net([2, 2], [lo, hi], v, flat), e(1.0)),
        (net([4, 3], [lo, hi], v, graph), e(1.0)),
    ]
}

fn ask([(a, ae), (b, be)]: &[(Surface, Extent2d); 2]) -> Result<Traced, SsiError> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::new(1 << 26), Stop::new());
    let (acc, zone) = ([Accuracy::ZERO; 2], Length::from_mm(TOL));
    intersect(a, ae, b, be, acc, res, zone, &mut budget, &stop)
}

/// The node at the origin.
fn node() -> TouchEnd {
    TouchEnd {
        point: Point3::new(0.0, 0.0, 0.0),
        uv: [Point2::new(0.0, 0.0); 2],
        err: TOL,
        by: TOL,
        held: 0.0,
        owes: false,
        crossed: 0,
        chart: None,
        bend: None,
        along: None,
    }
}

fn answer(t: &Traced) -> Marched {
    Marched {
        branches: t.branches.clone(),
        nodes: t.nodes.clone(),
        grazed: Vec::new(),
        owed: None,
        arm_unread: false,
        found_end: false,
        by_each: Vec::new(),
        ways: Vec::new(),
        fruitless: Vec::new(),
    }
}

fn unmet(m: &Marched, t: &TouchEnd, arms: &[ArmSight], tol: f64) -> Unmet {
    let (mut budget, stop) = (Budget::new(1 << 26), Stop::new());
    // Read only for an end matched at its disc, which none here is.
    let [(a, _), (b, _)] = pair(0.1, 0.0, 0.0, 1.0);
    m.unmet([&a, &b], t, arms, tol, None, &mut budget, &stop)
        .unwrap()
}

/// `of` with the polyline through `pts` for its curve, from the node at `pts[0]`: an answer's
/// branch as the guard reads one, by its curve and its ends.
fn through(of: &Branch, pts: &[[f64; 3]]) -> Branch {
    let n = pts.len();
    let inner = (1..n - 1).map(|i| i as f64);
    let last = (n - 1) as f64;
    let knots = [0.0, 0.0].into_iter().chain(inner).chain([last, last]);
    let kv = KnotVector::new(1, knots.collect()).unwrap();
    let mut b = of.clone();
    b.curve = Arc::new(NurbsCurve::new(kv, pts.to_vec(), None).unwrap());
    b.ends = Ends::Open {
        start: End::Node(0),
        end: End::Node(1),
    };
    b
}

/// An answer whose first node is the crossing and whose second is far from it, and a branch.
fn sample() -> (Marched, Branch) {
    let whole = ask(&pair(0.1, 0.0, 0.0, 1.0)).unwrap();
    let mut m = answer(&whole);
    let mut far = m.nodes[0];
    far.point = Point3::new(1.0, 1.0, 1.0);
    m.nodes = vec![m.nodes[0], far];
    m.nodes[0].point = node().point;
    let b = m.branches[0].clone();
    (m, b)
}

fn alone(b: &Branch) -> Traced {
    Traced {
        branches: vec![b.clone()],
        ..Traced::default()
    }
}

/// How far `p` lies from the branches of `t`, by their chords.
fn away(t: &Traced, p: Point3) -> f64 {
    let mut best = f64::INFINITY;
    for b in &t.branches {
        let d = b.curve.domain();
        let at = |i: u32| {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 256.0;
            Point3::from(b.curve.point(s.min(d.max()), Approach::Below).unwrap())
        };
        for i in 0..256 {
            let (from, to) = (at(i), at(i + 1));
            let (e, r) = (to - from, p - from);
            let s = (e.dot(r) / e.dot(e)).clamp(0.0, 1.0);
            best = best.min((r - e * s).length());
        }
    }
    best
}

/// The charts the arms are asked in: the plain one, a sheared plane, sides run at other speeds.
const CHARTS: [(f64, f64); 4] = [(0.0, 1.0), (0.7, 1.0), (0.0, 1000.0), (-0.7, 0.001)];

#[test]
fn a_shallow_arm_from_a_node_on_a_side_is_answered() {
    for (shear, speed) in CHARTS {
        let mut p = pair(0.1, 0.0, shear, speed);
        for order in 0..2 {
            let t = ask(&p).unwrap();
            for x in [0.01, 0.1, 0.25] {
                for y in [x, 0.1 * x] {
                    let off = away(&t, Point3::new(x, y, 0.0));
                    assert!(off < 1e-5, "{shear} {speed} {order}: ({x}, {y}) {off:e}");
                }
            }
            let debts: Vec<_> = t.debts().collect();
            // The field route owes the corner of its last chart (row PF7608), and no arm is owed.
            let corner = (speed < 1.0).then_some(Owed::CornerPass);
            let want: Vec<_> = corner.into_iter().collect();
            assert_eq!(debts, want, "{shear} {speed} {order}");
            p.swap(0, 1);
        }
    }
}

/// The guard itself: an answer with either arm withheld lacks it, by a place on that arm.
#[test]
fn an_answer_without_an_arm_lacks_a_place_on_it() {
    for (shear, speed) in CHARTS {
        let [(a, ae), (b, be)] = pair(0.1, 0.0, shear, speed);
        let t = node();
        let arms = arms_of([&a, &b], [&ae, &be], &t, TOL).unwrap();
        assert_eq!(arms.len(), 4);
        let whole = ask(&[(a.clone(), ae), (b.clone(), be)]).unwrap();
        let state = |branches| {
            let mut m = answer(&whole);
            m.branches = branches;
            unmet(&m, &t, &arms, TOL)
        };
        assert_eq!(state(whole.branches.clone()), Unmet::default());
        for slope in [0.1, 1.0] {
            // Every piece of that arm: its middle tells it from the other's.
            let on_it = |b: &Branch| {
                let d = b.curve.domain();
                let [x, y, _] = b
                    .curve
                    .point(0.5 * (d.min() + d.max()), Approach::Below)
                    .unwrap();
                (y - slope * x).abs() < 1e-3 * x.abs()
            };
            let rest = whole.branches.iter().filter(|b| !on_it(b));
            let rest: Vec<_> = rest.cloned().collect();
            assert!(rest.len() < whole.branches.len());
            let lost = state(rest).lost;
            assert_eq!(lost.len(), 1, "{shear} {speed}: the arm of slope {slope}");
            let (at, _) = lost[0];
            assert!((at.y - slope * at.x).abs() < 1e-9 && at.x > 0.0, "{at:?}");
        }
    }
}

/// The slope and the bend turned about flat: every answer has the arms that are inside, the one
/// along the side too, and what the side's own contact leaves undecided is refused at the node.
#[test]
fn an_arm_near_the_side_is_answered_whole_or_refused() {
    let mut answered = 0;
    for slope in [0.1, 0.01, 1e-3, 1e-6, 0.0, -1e-6, -1e-3, -0.01, -0.1] {
        for bend in [0.0, 0.2, -0.2] {
            let at = |x: f64| {
                [
                    Point3::new(x, x, 0.0),
                    Point3::new(x, slope * x + bend * x * x, 0.0),
                ]
            };
            match ask(&pair(slope, bend, 0.0, 1.0)) {
                Ok(t) => {
                    answered += 1;
                    for x in [-0.25, -0.02, 0.02, 0.25] {
                        for p in at(x).into_iter().filter(|p| p.y > 1e-4) {
                            let off = away(&t, p);
                            assert!(off < 1e-5, "{slope} {bend}: {p:?} {off:e}");
                        }
                    }
                }
                Err(SsiError::Unresolved { at, .. }) => {
                    let off = (at - Point3::new(0.0, 0.0, 0.0)).length();
                    assert!(off < 1e-4, "{slope} {bend}: {at:?}");
                }
                Err(e) => panic!("{slope} {bend}: {e:?}"),
            }
        }
    }
    assert!(answered >= 10, "{answered}");
}

/// An arm with no evidence either way is owed by name, never taken for one that leaves.
#[test]
fn an_arm_not_read_is_owed() {
    let [(a, ae), (b, be)] = pair(0.0, -0.2, 0.0, 1.0);
    let t = node();
    let arms = arms_of([&a, &b], [&ae, &be], &t, TOL).unwrap();
    let mut m = answer(&Traced::default());
    let line = ask(&pair(-0.1, 0.0, 0.0, 1.0)).unwrap();
    m.nodes.clone_from(&line.nodes);
    // The line `y = x` alone, from the node on.
    let p = Point3::new(0.1, 0.1, 0.0);
    m.branches = line
        .branches
        .iter()
        .filter(|b| away(&alone(b), p) < 1e-5)
        .cloned()
        .collect();
    assert_eq!(m.branches.len(), 1);
    let state = unmet(&m, &t, &arms, TOL);
    assert!(state.unread && state.lost.is_empty() && !state.beside);

    // The answer as it is finished owes it, by itself or beside what the march owes already.
    let states = [(t, state)];
    for owed in [None, Some(Owed::FoundCurveEnd)] {
        let mut m = Marched {
            branches: m.branches.clone(),
            nodes: m.nodes.clone(),
            ..answer(&Traced::default())
        };
        if owed.is_some() {
            m.owe_found_end();
        }
        m.settle_arms(&states, Rule::CERTIFIED).unwrap();
        let done = m.traced(Vec::new(), None);
        assert_eq!(done.owed, owed);
        let want = [owed, Some(Owed::NodeArmUnread)];
        let debts: Vec<_> = done.debts().collect();
        assert_eq!(debts, want.into_iter().flatten().collect::<Vec<_>>());
        // The record of an edge on it owes every one.
        let mut each = debts.into_iter().map(|owed| Basis::Sampled { owed });
        let first = each.next().unwrap();
        assert_eq!(done.basis(), Some(each.fold(first, Basis::join)));
    }
}

/// The node of [`pair_at`] and an answer to it of `line`, the arm `y = x` whole, and one more.
fn at(x0: f64) -> (TouchEnd, Vec<ArmSight>, Marched, Branch) {
    let [(a, ae), (b, be)] = pair_at(x0, 0.1, 0.0, 0.0, 1.0);
    let by = Point3::new(x0, 0.0, 0.0);
    let t = TouchEnd {
        point: by,
        ..node()
    };
    let arms = arms_of([&a, &b], [&ae, &be], &t, TOL).unwrap();
    let (mut m, of) = sample();
    for n in &mut m.nodes {
        n.point.x += x0;
    }
    m.branches = vec![through(&of, &[[x0, 0.0, 0.0], [x0 + 0.9, 0.9, 0.0]])];
    (t, arms, m, of)
}

/// A branch that leaves along an arm answers for no more of it than it covers: one that ends
/// before a place found farther out is not the whole arm, and an answer finished so is refused.
/// 1000 mm out the reach of the node by its coordinates ([`reaches_found_end`]) takes in every
/// place of the arm, 0.03 mm against 0.016 mm, and excuses none of them.
///
/// [`reaches_found_end`]: crate::general::march::reaches_found_end
#[test]
fn a_branch_that_stops_short_of_a_place_on_its_arm_lacks_it() {
    for x0 in [0.0, 1000.0] {
        let (t, arms, mut m, of) = at(x0);
        let line = m.branches[0].clone();
        // Past the node's reach, four tolerances, each time.
        for end in [1e-5, 1e-4, 2e-3] {
            let short = through(&of, &[[x0, 0.0, 0.0], [x0 + end, 0.1 * end, 0.0]]);
            m.branches = vec![line.clone(), short];
            let state = unmet(&m, &t, &arms, TOL);
            assert_eq!(state.lost.len(), 1, "{x0} {end}");
            let (at, _) = state.lost[0];
            let x = at.x - x0;
            assert!(x > end && (at.y - 0.1 * x).abs() < 1e-9, "{x0} {at:?}");
            assert!(matches!(
                m.settle_arms(&[(t, state)], Rule::CERTIFIED),
                Err(SsiError::Unresolved { at, .. }) if at == t.point
            ));
        }
        let whole = through(&of, &[[x0, 0.0, 0.0], [x0 + 0.9, 0.09, 0.0]]);
        m.branches = vec![line, whole];
        assert_eq!(unmet(&m, &t, &arms, TOL), Unmet::default(), "{x0}");
    }
}

/// A place exactly as far from the branch along its arm as the two bounds allow is neither on it
/// nor off it. Where the node may take it for its own that is owed as such, else as an arm not
/// read; a branch that does hold it settles it, in whichever order they come.
#[test]
fn a_place_not_told_on_or_off_its_branch_is_owed() {
    for (x0, want) in [
        (0.0, &[Owed::FoundCurveEnd, Owed::NodeArmUnread][..]),
        (1000.0, &[Owed::FoundCurveEnd][..]),
    ] {
        let (t, arms, mut m, of) = at(x0);
        let line = m.branches[0].clone();
        let d = TOL + of.certificate.curve.to_surfaces().mm();
        let k = 1.0 / 1.01_f64.sqrt();
        let side = |x: f64| [x0 + x + 0.1 * k * d, 0.1 * x - k * d, 0.0];
        let edge = through(&of, &[[x0, 0.0, 0.0], side(4e-6), side(0.9)]);
        let p = Point3::new(x0 + 0.01, 0.001, 0.0);
        let whole = through(&of, &[[x0, 0.0, 0.0], [x0 + 0.9, 0.09, 0.0]]);
        let held = |bs: &[Branch]| {
            let (mut budget, stop) = (Budget::new(1 << 26), Stop::new());
            on_branch(p, bs, TOL, &mut budget, &stop)
        };
        assert!(matches!(
            held(std::slice::from_ref(&edge)),
            Err(Cut::Undecided)
        ));
        assert!(matches!(held(&[edge.clone(), whole.clone()]), Ok(true)));
        assert!(matches!(held(&[whole.clone(), edge.clone()]), Ok(true)));

        m.branches = vec![line.clone(), edge.clone()];
        let state = unmet(&m, &t, &arms, TOL);
        assert!(state.lost.is_empty(), "{x0}: {state:?}");
        // Each is owed whatever else is: by the march before, or added as the answer is finished.
        let before = Some(Owed::KnotRayStrand);
        let after = Some(Owed::InteriorStart);
        for (marched, added) in [(None, None), (before, None), (None, after), (before, after)] {
            let mut m = Marched {
                branches: m.branches.clone(),
                nodes: m.nodes.clone(),
                owed: marched,
                ..answer(&Traced::default())
            };
            m.settle_arms(&[(t, state.clone())], Rule::CERTIFIED)
                .unwrap();
            let done = m.traced(Vec::new(), added);
            let least = [marched, added].into_iter().flatten().min();
            assert_eq!(done.owed, Some(least.unwrap_or(Owed::FoundCurveEnd)));
            let sorted = |t: &Traced| {
                let mut all: Vec<_> = t.debts().collect();
                all.sort();
                all
            };
            let mut all: Vec<_> = least.iter().chain(want).copied().collect();
            all.sort();
            assert_eq!(sorted(&done), all, "{x0} {marched:?} {added:?}");
            // The record of an edge on it, and the answer for the surfaces the other way round.
            let each = all.iter().map(|&owed| Basis::Sampled { owed });
            assert_eq!(done.basis(), each.reduce(Basis::join));
            assert_eq!(sorted(&done.turned().unwrap()), all);
        }

        let (_, _, mut m, _) = at(x0);
        m.branches = vec![line, edge, whole];
        assert_eq!(unmet(&m, &t, &arms, TOL), Unmet::default(), "{x0}");
    }
}

/// A branch's first leg of no length has no heading: it leaves along the arm its next leg does,
/// and stands for no other.
#[test]
fn a_first_leg_of_no_length_is_no_arm() {
    let [(a, ae), (b, be)] = pair(0.0, -0.2, 0.0, 1.0);
    let t = node();
    let arms = arms_of([&a, &b], [&ae, &be], &t, TOL).unwrap();
    let (mut m, of) = sample();
    let mut state = |pts: &[[f64; 3]]| {
        m.branches = vec![through(&of, pts)];
        unmet(&m, &t, &arms, TOL)
    };
    let plain = state(&[[0.0; 3], [0.9, 0.9, 0.0]]);
    assert!(plain.unread, "the arms along the side");
    assert_eq!(state(&[[0.0; 3], [0.0; 3], [0.9, 0.9, 0.0]]), plain);
}

/// Row PF7767: an arm steeply out by its tangent need not leave. With `n` the node's reach and
/// the node at `(0, d, 0)`, `d = n / 2`, the arm `y = d - x + x^2 / n` heads for the side `y = 0`
/// at 45 degrees and never comes nearer than `n / 4`. Withheld, it is owed. The straight arm of
/// the same tangent does leave.
#[test]
fn an_arm_steeply_out_by_its_tangent_alone_is_owed() {
    let tol = 0.01;
    let n = 4.0 * tol;
    let d = 0.5 * n;
    for bend in [1.0 / n, 0.0] {
        // z = (y - d + x - bend x^2) (y - d + 2 x), by the blossom over x and y in -1..1.
        let mut graph = Vec::new();
        let ends = |i: usize, n: usize| -> Vec<f64> {
            (0..n).map(|k| if k < i { 1.0 } else { -1.0 }).collect()
        };
        for i in 0..4 {
            let x = [0, 1, 2, 3].map(|k| blossom(&ends(i, 3), k));
            for j in 0..3 {
                let y = [0, 1, 2].map(|k| blossom(&ends(j, 2), k));
                let z = y[2] - 2.0 * d * y[1] + d * d + 3.0 * x[1] * (y[1] - d) + 2.0 * x[2]
                    - bend * (x[2] * (y[1] - d) + 2.0 * x[3]);
                graph.push([x[1], y[1], z]);
            }
        }
        let flat = [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]];
        let flat = flat.map(|[x, y]| [x, y, 0.0]).to_vec();
        let (span, e) = ([-1.0, 1.0], Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0));
        let (a, b, e) = (
            net([2, 2], span, span, flat),
            net([4, 3], span, span, graph),
            e.unwrap(),
        );
        let t = TouchEnd {
            point: Point3::new(0.0, d, 0.0),
            uv: [Point2::new(0.0, d); 2],
            err: tol,
            by: tol,
            ..node()
        };
        let arms = arms_of([&a, &b], [&e, &e], &t, tol).unwrap();
        let (mut m, of) = sample();
        m.nodes[0].point = t.point;
        // The two arms to the left, whole; to the right the line leaves and the other is withheld.
        let bowed = (0..=400).map(|i| {
            let x = -f64::from(i) / 2000.0;
            [x, d - x + bend * x * x, 0.0]
        });
        m.branches = vec![
            through(&of, &[[0.0, d, 0.0], [-0.45, d + 0.9, 0.0]]),
            through(&of, &bowed.collect::<Vec<_>>()),
        ];
        let state = unmet(&m, &t, &arms, tol);
        assert_eq!(state.unread, bend > 0.0, "{bend}: {state:?}");
        assert!(bend == 0.0 || state.lost.is_empty(), "{state:?}");
        if bend > 0.0 {
            m.settle_arms(&[(t, state)], Rule::CERTIFIED).unwrap();
            let done = m.traced(Vec::new(), None);
            assert_eq!(done.debts().collect::<Vec<_>>(), [Owed::NodeArmUnread]);
        }
    }
}

/// Row PF7255: an arm that runs into both windows, on no branch and with no place found on it, is
/// lost: refused under Prove, owed under Sample. One the march has matched to a curve is there, and
/// so is one a branch leaves along.
#[test]
fn an_answer_short_of_an_arm_that_runs_in_is_refused_under_prove() {
    let (t, mut arms, mut m, of) = at(0.0);
    let line = m.branches[0].clone();
    let whole = through(&of, &[[0.0; 3], [0.9, 0.09, 0.0]]);
    m.branches = vec![line.clone(), whole];
    let full = unmet(&m, &t, &arms, TOL);
    assert_eq!(full, Unmet::default());
    m.settle_arms(&[(t, full)], Rule::CERTIFIED).unwrap();

    m.branches = vec![line];
    let state = unmet(&m, &t, &arms, TOL);
    assert_eq!(state.lost.len(), 1, "the places are asked for");
    for arm in &mut arms {
        arm.places.clear();
    }
    let state = unmet(&m, &t, &arms, TOL);
    assert!(state.short && state.lost.is_empty(), "{state:?}");
    let states = [(t, state)];
    assert!(matches!(
        m.settle_arms(&states, Rule::CERTIFIED),
        Err(SsiError::Unresolved { at, .. }) if at == t.point
    ));
    m.settle_arms(&states, Rule::SAMPLED).unwrap();
    let debts: Vec<_> = m.traced(Vec::new(), None).debts().collect();
    assert_eq!(debts, [Owed::NodeArmUnread]);

    let (_, _, mut m, _) = at(0.0);
    m.by_each = vec![t.point];
    assert!(!unmet(&m, &t, &arms, TOL).short);
}

/// Row PF7255, the floor of review 1293H: `z = y (x - 0.1 y + 0.0015 y^2)`, `x` and `y` in
/// tolerances in the bracket, over `x >= 0`. Beside the arm `y = 0` one goes in and comes back to
/// the side at `y = 66 2/3`, 1 2/3 in at most: no place of it is two tolerances inside. The answer
/// holds it, or is refused, or owes it under Sample.
#[test]
fn an_arm_that_soon_comes_back_to_the_side_is_never_dropped() {
    let k = |t: f64| t * TOL;
    let (x, y) = ([0.0, 0.1], [-0.05, 0.05]);
    let ends = |i: usize| -> Vec<f64> { (0..3).map(|k| y[usize::from(k < i)]).collect() };
    let mut graph = Vec::new();
    for x in x {
        for j in 0..4 {
            let [_, y1, y2, y3] = [0, 1, 2, 3].map(|k| blossom(&ends(j), k));
            graph.push([x, y1, x * y1 - 0.1 * y2 + 0.0015 / TOL * y3]);
        }
    }
    let flat = [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]].map(|[x, y]| [x, y, 0.0]);
    let wide = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let mut p = [
        (net([2, 2], [-1.0, 1.0], [-1.0, 1.0], flat.to_vec()), wide),
        (
            net([2, 4], x, y, graph),
            Extent2d::from_bounds(x[0], y[0], x[1], y[1]).unwrap(),
        ),
    ];
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    for order in 0..2 {
        let [(a, ae), (b, be)] = &p;
        let end = TouchEnd {
            uv: [0, 1].map(|_| Point2::ORIGIN),
            ..node()
        };
        let arms = arms_of([a, b], [ae, be], &end, TOL).unwrap();
        // The arm has no place, whichever it is.
        assert_eq!(arms.iter().filter(|a| !a.places.is_empty()).count(), 1);
        let bare = answer(&Traced::default());
        assert!(unmet(&bare, &end, &arms, TOL).short);
        for sampled in [false, true] {
            let (mut budget, stop) = (Budget::new(1 << 26), Stop::new());
            let (acc, zone) = ([Accuracy::ZERO; 2], res.zone());
            let got = if sampled {
                intersect_sampled(a, ae, b, be, acc, res, zone, &mut budget, &stop).map(|t| t.0)
            } else {
                intersect(a, ae, b, be, acc, res, zone, &mut budget, &stop)
            };
            let what = format!("order {order}, sampled {sampled}");
            let t = match got {
                Ok(t) => t,
                Err(SsiError::Unresolved { at, .. }) => {
                    let off = (at - Point3::ORIGIN).length();
                    assert!(off < 1e-3, "{what}: {at:?}");
                    continue;
                }
                Err(e) => panic!("{what}: {e:?}"),
            };
            for x in [0.001, 0.01, 0.09] {
                let off = away(&t, Point3::new(x, 0.0, 0.0));
                assert!(off < 1e-5, "{what}: {x} {off:e}");
            }
            let s = 100.0 / 3.0;
            let back = away(&t, Point3::new(k(0.1 * s - 0.0015 * s * s), k(s), 0.0));
            let owed = sampled && t.debts().any(|o| o == Owed::NodeArmUnread);
            assert!(back < 2.0 * TOL || owed, "{what}: {back:e}");
        }
        p.swap(0, 1);
    }
}

/// The floor and `z = 1024 (y - x) (y - k x)`, both over `[-270, 270] x [0, 270]` in tolerances (review
/// 1295D of row PF7255): two arms run in from the origin, `y = x` and `y = k x`.
fn slow_pair(k: f64) -> [(Surface, Extent2d); 2] {
    let h = 1.0 / 2048.0;
    let ends =
        |i: usize, n: usize| -> Vec<f64> { (0..n).map(|j| if j < i { h } else { -h }).collect() };
    let mut graph = Vec::new();
    for i in 0..3 {
        let x = [0, 1, 2].map(|p| blossom(&ends(i, 2), p));
        for j in 0..3 {
            let y = [0, 1, 2].map(|p| blossom(&ends(j, 2), p));
            let z = y[2] - (1.0 + k) * x[1] * y[1] + k * x[2];
            graph.push([x[1], y[1], 1024.0 * z]);
        }
    }
    let flat = [[-h, -h], [-h, h], [h, -h], [h, h]].map(|[x, y]| [x, y, 0.0]);
    let to = 270.0 * TOL;
    let e = Extent2d::from_bounds(-to, 0.0, to, to).unwrap();
    let span = [-h, h];
    [
        (net([2, 2], span, span, flat.to_vec()), e),
        (net([3, 3], span, span, graph), e),
    ]
}

/// Every order of the first `n` numbers.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for of in orders(n - 1) {
        for at in 0..n {
            let mut of = of.clone();
            of.insert(at, n - 1);
            out.push(of);
        }
    }
    out
}

/// Row PF7255, review 1295D: two arms that part slowly are not both answered by one branch, though
/// every place of the missing one lies on it. With `k = 0.9` a place is off it already. Both branches
/// answer both, and so does one that runs by the node uncut for the arms to either side.
#[test]
fn one_branch_does_not_answer_for_two_arms_that_part_slowly() {
    for (k, swap) in [(0.97, false), (0.97, true), (0.9, false), (0.9, true)] {
        let mut p = slow_pair(k);
        if swap {
            p.swap(0, 1);
        }
        let [(a, ae), (b, be)] = &p;
        let t = node();
        let arms = arms_of([a, b], [ae, be], &t, TOL).unwrap();
        let (mut m, mut of) = sample();
        of.certificate.curve = CurveBound::ToIntersection(Length::from_mm(1e-14));
        let to = 270.0 * TOL;
        let [first, second] = [1.0, k].map(|k| through(&of, &[[0.0; 3], [to, k * to, 0.0]]));
        for order in orders(arms.len()) {
            let arms: Vec<_> = order.iter().map(|&i| arms[i].clone()).collect();
            let what = format!("{k} {swap} {order:?}");
            for one in [&first, &second] {
                m.branches = vec![one.clone()];
                let state = unmet(&m, &t, &arms, TOL);
                assert_eq!(state.lost.is_empty(), k > 0.95, "{what}: {state:?}");
                assert!(state.short, "{what}: {state:?}");
                let states = [(t, state)];
                assert!(matches!(
                    m.settle_arms(&states, Rule::CERTIFIED),
                    Err(SsiError::Unresolved { at, .. }) if at == t.point
                ));
                if k > 0.95 {
                    m.settle_arms(&states, Rule::SAMPLED).unwrap();
                    assert!(m.arm_unread, "{what}");
                }
            }
            for both in [[&first, &second], [&second, &first]] {
                m.branches = both.map(Clone::clone).to_vec();
                m.arm_unread = false;
                let state = unmet(&m, &t, &arms, TOL);
                // The two arms out of the windows part too slowly for the proof that they leave: owed.
                assert!(state.lost.is_empty() && !state.short, "{what}: {state:?}");
                m.settle_arms(&[(t, state)], Rule::CERTIFIED).unwrap();
            }
        }
    }
}

/// A branch that runs by the node uncut is both arms it lies on, to either side: two such answer for
/// all four of a crossing inside both windows, one of them for its own two alone.
#[test]
fn a_branch_uncut_at_the_node_answers_for_its_two_arms() {
    let to = 270.0 * TOL;
    let e = Extent2d::from_bounds(-to, -to, to, to).unwrap();
    let [(a, _), (b, _)] = slow_pair(0.97);
    let t = node();
    let arms = arms_of([&a, &b], [&e, &e], &t, TOL).unwrap();
    let (mut m, mut of) = sample();
    of.certificate.curve = CurveBound::ToIntersection(Length::from_mm(1e-14));
    let whole = [1.0, 0.97].map(|k| {
        let mut b = through(&of, &[[-to, -k * to, 0.0], [to, k * to, 0.0]]);
        b.ends = Ends::Open {
            start: End::Node(1),
            end: End::Node(1),
        };
        b
    });
    for b in &whole {
        m.branches = vec![b.clone()];
        let state = unmet(&m, &t, &arms, TOL);
        assert!(state.short && state.lost.is_empty(), "{state:?}");
    }
    m.branches = whole.to_vec();
    assert_eq!(unmet(&m, &t, &arms, TOL), Unmet::default());
}

/// A curve found before the march stands for no two arms to one side either: which curve holds a place
/// is not said, so the second arm is owed under Sample, where alone such curves are given.
#[test]
fn a_curve_found_before_does_not_answer_for_two_arms_to_one_side() {
    let [(a, ae), (b, be)] = slow_pair(0.9);
    let t = node();
    let arms = arms_of([&a, &b], [&ae, &be], &t, TOL).unwrap();
    let (mut m, mut of) = sample();
    of.certificate.curve = CurveBound::ToIntersection(Length::from_mm(1e-14));
    let to = 270.0 * TOL;
    let one = through(&of, &[[0.0; 3], [to, to, 0.0]]);
    for (branches, short) in [(vec![], true), (vec![one], false)] {
        m.branches = branches;
        let (mut budget, stop) = (Budget::new(1 << 26), Stop::new());
        let mut known = |_: Point3, _: [Point2; 2], _: &mut Budget, _: &Stop| Ok(true);
        let state = m
            .unmet(
                [&a, &b],
                &t,
                &arms,
                TOL,
                Some(&mut known),
                &mut budget,
                &stop,
            )
            .unwrap();
        assert!(state.lost.is_empty() && state.short == short, "{state:?}");
    }
}

/// Row PF7255, review 1297X: a branch whose first leg lies as near one arm as the other, to the bit,
/// leaves along one of them. Two such, one along each arm farther on, answer for both, in either order.
/// An arm that could not be told, tied with one that runs in, is owed.
#[test]
fn a_heading_as_near_two_arms_answers_for_one() {
    let k = 0.97;
    let to = 270.0 * TOL;
    for swap in [false, true] {
        let mut p = slow_pair(k);
        if swap {
            p.swap(0, 1);
        }
        let [(a, ae), (b, be)] = &p;
        let t = node();
        let mut arms = arms_of([a, b], [ae, be], &t, TOL).unwrap();
        arms.retain(|a| a.inward);
        assert_eq!(arms.len(), 2);
        let (v, w) = (arms[0].way, arms[1].way);
        // The leg halfway between the two, moved by the last places until both products are one number.
        let slope = (w.x - v.x) / (v.y - w.y);
        let leg = (0..4096_u32)
            .map(|i| {
                let x = 1e-8 * (1.0 + f64::from(i / 64) / 64.0);
                let ulps = f64::from(i % 64) - 32.0;
                Vec3::new(x, slope * x * (1.0 + ulps * f64::EPSILON), 0.0)
            })
            .find(|leg| {
                let d = Vec3::from(leg.normalized().unwrap());
                v.dot(d).to_bits() == w.dot(d).to_bits()
            })
            .expect("a tie");
        let (mut m, mut of) = sample();
        of.certificate.curve = CurveBound::ToIntersection(Length::from_mm(1e-9));
        let [first, second] =
            [1.0, k].map(|k| through(&of, &[[0.0; 3], [leg.x, leg.y, 0.0], [to, k * to, 0.0]]));
        for _ in 0..2 {
            for one in [&first, &second] {
                m.branches = vec![one.clone()];
                let state = unmet(&m, &t, &arms, TOL);
                assert!(state.short && state.unread, "{swap}: {state:?}");
                assert!(state.lost.is_empty(), "{swap}: {state:?}");
                let states = [(t, state)];
                assert!(matches!(
                    m.settle_arms(&states, Rule::CERTIFIED),
                    Err(SsiError::Unresolved { at, .. }) if at == t.point
                ));
                m.arm_unread = false;
                m.settle_arms(&states, Rule::SAMPLED).unwrap();
                assert!(m.arm_unread);
                for k in 0..2 {
                    let mut arms = arms.clone();
                    arms[k].inward = false;
                    arms[k].places.clear();
                    let state = unmet(&m, &t, &arms, TOL);
                    assert!(state.unread && !state.short, "{swap}: {state:?}");
                }
            }
            for both in [[&first, &second], [&second, &first]] {
                m.branches = both.map(Clone::clone).to_vec();
                assert_eq!(unmet(&m, &t, &arms, TOL), Unmet::default(), "{swap}");
            }
            arms.reverse();
        }
    }
}
