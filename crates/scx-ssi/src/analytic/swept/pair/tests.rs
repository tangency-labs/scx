// Written for solidcorex. Apache-2.0.
//! Truth for two extrusions along one line: ellipses' crossings in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::super::{Contact, Intersection};
use super::{Swept, View, Wall, Work, clear, pair, parted};

const TOL: f64 = 1e-5;

/// The points `p` with weights `w` over `[0, 1]` along `u`, raised from `z[0]` to `z[1]`.
fn wall(p: &[[f64; 2]], w: Option<&[f64]>, z: [f64; 2]) -> NurbsSurface<3> {
    let n = p.len();
    let ends = |k: usize| {
        let mut v = vec![0.0; k];
        v.extend(vec![1.0; k]);
        KnotVector::new(k - 1, v).unwrap()
    };
    let net: Vec<[f64; 3]> = p.iter().flat_map(|q| z.map(|z| [q[0], q[1], z])).collect();
    let ws = w.map(|w| Net::new(n, 2, w.iter().flat_map(|&w| [w, w]).collect()).unwrap());
    NurbsSurface::new(ends(n), ends(2), Net::new(n, 2, net).unwrap(), ws).unwrap()
}

/// The arc of the ellipse about `(0, y)` of semi-axes `s` from the angle `t0` to `t1`.
fn arc(y: f64, s: [f64; 2], [t0, t1]: [f64; 2], z: [f64; 2]) -> NurbsSurface<3> {
    let w = fmath::cos(0.5 * (t1 - t0));
    let at = |t: f64, w: f64| [s[0] * fmath::cos(t) / w, y + s[1] * fmath::sin(t) / w];
    let p = [at(t0, 1.0), at(0.5 * (t0 + t1), w), at(t1, 1.0)];
    wall(&p, Some(&[1.0, w, 1.0]), z)
}

fn whole() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

fn met(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Option<Vec<[[f64; 3]; 2]>> {
    Some(contacts(a, b)?.into_iter().map(|(l, _)| l).collect())
}

fn contacts(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Option<Vec<([[f64; 3]; 2], Contact)>> {
    let curves = match pair(a, &whole(), b, &whole(), TOL, TOL)? {
        Intersection::Empty => return Some(Vec::new()),
        Intersection::Pieces { curves, points } if points.is_empty() => curves,
        other => panic!("{other:?}"),
    };
    let ends = |c: &super::IntersectionCurve| {
        assert!(matches!(c.curve, Curve::Line(_)));
        let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t).to_array());
        (ends, c.contact)
    };
    Some(curves.iter().map(ends).collect())
}

const TALL: [f64; 2] = [10.0, 15.0];
const WIDE: [f64; 2] = [20.0, 7.5];

/// The ellipses `x^2/100 + y^2/225 = 1` and `x^2/400 + (y - 15/2)^2/(225/4) = 1` cross where
/// `1 - y^2/225 = 4 - 16 (y - 15/2)^2/225`, `y^2 - 16 y + 15 = 0`: at `y = 1`; the other root
/// is `15`, where they touch.
const Y: f64 = 1.0;

fn x() -> f64 {
    10.0 * (1.0 - Y * Y / 225.0).sqrt()
}

/// The angle of the crossing on each ellipse.
fn angles() -> [f64; 2] {
    [
        fmath::atan2(Y / TALL[1], x() / TALL[0]),
        fmath::atan2((Y - 7.5) / WIDE[1], x() / WIDE[0]),
    ]
}

fn is_the_crossing(line: [[f64; 3]; 2], z: [f64; 2]) {
    for p in line {
        assert!(
            (p[0] - x()).abs() < 1e-12 && (p[1] - Y).abs() < 1e-12,
            "{p:?}"
        );
    }
    let (lo, hi) = (line[0][2].min(line[1][2]), line[0][2].max(line[1][2]));
    assert!(
        (lo - z[0]).abs() < 1e-12 && (hi - z[1]).abs() < 1e-12,
        "{line:?}"
    );
}

/// The crossing on the seams of both walls, of one, of neither, and with a seam a little off
/// it either way: the same ruling, over the heights both have, once per pair that reaches it
/// and along the cross product of the normals, in either order.
#[test]
fn the_crossing_is_met_wherever_the_seams_stand() {
    let [ta, tb] = angles();
    let (za, zb) = ([0.0, 10.0], [-3.0, 20.0]);
    let off = [0.0, 0.3, 1e-2, 1e-4, 1e-6, 1e-9];
    for da in off {
        for db in off {
            for (sa, sb) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let (ca, cb) = (ta + sa * da, tb + sb * db);
                let mut count = 0;
                for ra in [[ca - 0.8, ca], [ca, ca + 0.8]] {
                    for rb in [[cb - 0.6, cb], [cb, cb + 0.6]] {
                        let (a, b) = (arc(0.0, TALL, ra, za), arc(7.5, WIDE, rb, zb));
                        let (m, n) = (met(&a, &b).unwrap(), met(&b, &a).unwrap());
                        assert_eq!(m.len(), n.len());
                        let inside = |r: [f64; 2], t: f64| r[0] <= t && t <= r[1];
                        if inside(ra, ta) && inside(rb, tb) {
                            assert_eq!(m.len(), 1, "{da} {db} {sa} {sb}");
                        }
                        for (p, q) in m.iter().zip(&n) {
                            count += 1;
                            // a wall that ends short within the tolerance meets at its end
                            let near =
                                |p: [f64; 3]| fmath::hypot(p[0] - x(), p[1] - Y) <= 1.1 * TOL;
                            assert!(near(p[0]) && near(p[1]), "{p:?}");
                            if inside(ra, ta) && inside(rb, tb) {
                                is_the_crossing(*p, [0.0, 10.0]);
                                is_the_crossing(*q, [0.0, 10.0]);
                            }
                            // swapped, the line runs the other way
                            assert!((p[1][2] - p[0][2]) * (q[1][2] - q[0][2]) < 0.0);
                        }
                    }
                }
                assert!((1..=4).contains(&count), "{count}");
            }
        }
    }
}

/// The upper right of both: a crossing at `y = 1` and a touch at `y = 15`, on an end of both
/// walls or, turned a little, inside either. With the wide ellipse 1 lower they cross twice,
/// at the roots of `15 y^2 - 208 y + 1 = 0`.
#[test]
fn a_crossing_and_a_touch_and_two_crossings() {
    let z = [0.0, 1.0];
    let half = 0.5 * PI;
    for (da, db) in [(0.0, 0.0), (0.1, 0.0), (0.0, 0.1), (0.1, 0.2), (1e-9, 1e-3)] {
        let a = arc(0.0, TALL, [0.0, half + da], z);
        let b = arc(7.5, WIDE, [-0.4 * PI, half + db], z);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let mut got = contacts(a, b).unwrap();
            got.sort_by(|x, y| x.0[0][1].total_cmp(&y.0[0][1]));
            let [(cross, first), (touch, second)] = got.as_slice() else {
                panic!("{da} {db}: {got:?}");
            };
            assert_eq!((*first, *second), (Contact::Transversal, Contact::Tangent));
            is_the_crossing(*cross, z);
            // the touch is an extremum: placed to the root of the rounding
            for p in touch {
                assert!(p[0].abs() < 1e-7 && (p[1] - 15.0).abs() < 1e-12, "{p:?}");
            }
        }
    }
    let walls = (
        arc(0.0, TALL, [0.0, half], z),
        arc(6.5, WIDE, [-0.4 * PI, half], z),
    );
    let mut ys: Vec<f64> = met(&walls.0, &walls.1)
        .unwrap()
        .iter()
        .map(|l| l[0][1])
        .collect();
    ys.sort_by(f64::total_cmp);
    let root = (208.0_f64 * 208.0 - 60.0).sqrt();
    let want = [1.0 / 15.0 / ((208.0 + root) / 30.0), (208.0 + root) / 30.0];
    assert_eq!(ys.len(), 2, "{ys:?}");
    for (y, w) in ys.iter().zip(want) {
        assert!((y - w).abs() < 1e-11, "{y} for {w}");
    }
}

/// Two parabolas back to back, `y = x^2` and `y = -x^2 - gap`, parted by less than the tolerance
/// touch, by more do not meet; overlapping by 1e-3 they cross, at `x = +- sqrt(1e-3 / 2)`, at 5
/// degrees; an arc on its own curve runs along it, which falls through.
#[test]
fn a_touch_is_what_parts_within_the_tolerance() {
    let z = [0.0, 1.0];
    let cup = |s: f64, c: f64, [l, r]: [f64; 2]| {
        let at = |x: f64| [x, s * x * x + c];
        wall(&[at(l), [0.5 * (l + r), s * l * r + c], at(r)], None, z)
    };
    let up = cup(1.0, 0.0, [-1.0, 2.0]);
    let touch = contacts(&up, &cup(-1.0, -0.9 * TOL, [-1.5, 0.7])).unwrap();
    assert_eq!(touch.len(), 1, "{touch:?}");
    assert!(touch[0].1 == Contact::Tangent && touch[0].0[0][0].abs() < 1e-9);
    assert_eq!(met(&up, &cup(-1.0, -1.1 * TOL, [-1.5, 0.7])), Some(vec![]));
    let twice = contacts(&up, &cup(-1.0, 1e-3, [-1.5, 0.7])).unwrap();
    assert_eq!(twice.len(), 2, "{twice:?}");
    for (l, c) in twice {
        assert_eq!(c, Contact::Transversal);
        assert!((l[0][0].abs() - 5e-4_f64.sqrt()).abs() < 1e-12, "{l:?}");
    }
    assert!(met(&up, &cup(1.0, 0.0, [-0.5, 1.0])).is_none());
}

/// A wall that leaves its rim on a flat wall upwards, 3.0e-6 at most, and goes down through it
/// 6.0e-3 on (PF7411: `y(v) = 0.006 v - 3.012 v^2 + 1.006 v^3` at `x = 4 - 3 v`) meets it at both,
/// which one ruling for the touch is not: the pair is left to the general method, whichever end of
/// the wall the rim is and in either order. So it is with a joint of the wall between the rim and
/// the highest place (`v` about 1e-3), between that and the crossing, or at either.
#[test]
fn a_wall_that_bows_off_its_rim_and_goes_through_is_no_touch() {
    let flat = wall(&[[-10.0, 0.0], [10.0, 0.0]], None, [-10.0, 10.0]);
    let p = [[4.0, 0.0], [3.0, 0.002], [2.0, -1.0], [1.0, -2.0]];
    let mut q = p;
    q.reverse();
    let crossing = (3.012 - f64::sqrt(3.012 * 3.012 - 4.0 * 1.006 * 0.006)) / 2.012;
    let highest = (6.024 - f64::sqrt(6.024 * 6.024 - 4.0 * 3.018 * 0.006)) / 6.036;
    for (points, turned) in [(p, false), (q, true)] {
        let whole = wall(&points, None, [-12.0, 12.0]);
        let mut walls = vec![whole.clone()];
        for v in [5e-4, highest, 1.5e-3, crossing, 0.3] {
            let at = if turned { 1.0 - v } else { v };
            walls.push(whole.insert_knot(ParamAxis::U, at, 1).unwrap());
        }
        for flare in &walls {
            for (a, b) in [(&flat, flare), (flare, &flat)] {
                let got = contacts(a, b);
                assert!(got.is_none(), "{got:?}");
            }
        }
    }
}

/// A wall 1 long whose two ends lie on a flat wall and that stands 3e-6 off it at a joint halfway,
/// where its slope turns with no level place beside it: the ends are two rulings, 1 apart, or the
/// pair is left to the general method. One end never stands for both, whichever way the wall's
/// profile runs and in either order.
#[test]
fn two_ends_on_the_other_wall_are_not_one() {
    let up = [0.0, 0.0, 1.0];
    let flat = swept(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[-1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        up,
    );
    let mut p = [
        [0.0, 0.0, 0.0],
        [0.25, 2.25e-6, 0.0],
        [0.5, 3e-6, 0.0],
        [0.75, 2.25e-6, 0.0],
        [1.0, 0.0, 0.0],
    ];
    for _ in 0..2 {
        let arch = swept(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], &p, up);
        for (a, b) in [(&flat, &arch), (&arch, &flat)] {
            let Some(mut got) = met(a, b) else {
                continue;
            };
            got.sort_by(|x, y| x[0][0].total_cmp(&y[0][0]));
            assert_eq!(got.len(), 2, "{got:?}");
            for (line, x) in got.iter().zip([0.0, 1.0]) {
                assert!((line[0][0] - x).abs() < 1e-9, "{line:?}");
            }
        }
        p.reverse();
    }
}

/// Profiles apart, heights apart, sweeps apart; and a corner that touches a line from one side,
/// which is no crossing.
#[test]
fn what_does_not_cross() {
    let z = [0.0, 1.0];
    let line = wall(&[[-1.0, 0.0], [1.0, 0.0]], None, z);
    let above = wall(&[[-1.0, 1e-3], [1.0, 1e-3]], None, z);
    assert_eq!(met(&line, &above), Some(vec![]));
    let cross = |z| wall(&[[0.2, -1.0], [0.3, 1.0]], None, z);
    assert_eq!(met(&line, &cross([2.0, 3.0])), Some(vec![]));
    assert_eq!(met(&line, &cross([0.5, 3.0])).unwrap().len(), 1);
    let net = vec![
        [-1.0, 1.0, 0.0],
        [-1.0, 1.0, 1.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    let vee = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, net).unwrap(),
        None,
    )
    .unwrap();
    assert!(met(&line, &vee).is_none());
}

/// The profile of degree `d` over `knots` through or by `p`, swept by `by`.
fn swept(d: usize, knots: &[f64], p: &[[f64; 3]], by: [f64; 3]) -> NurbsSurface<3> {
    let up = |q: &[f64; 3]| [q[0] + by[0], q[1] + by[1], q[2] + by[2]];
    let net: Vec<[f64; 3]> = p.iter().flat_map(|q| [*q, up(q)]).collect();
    NurbsSurface::new(
        KnotVector::new(d, knots.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(p.len(), 2, net).unwrap(),
        None,
    )
    .unwrap()
}

/// The polyline through `p`, a unit of the parameter a side.
fn polyline(p: &[[f64; 3]], by: [f64; 3]) -> NurbsSurface<3> {
    let last = (p.len() - 1) as f64;
    let mut knots = vec![0.0];
    knots.extend((0..p.len()).map(|i| i as f64));
    knots.push(last);
    swept(1, &knots, p, by)
}

fn over(n: &NurbsSurface<3>) -> Extent2d {
    let (lo, hi) = n.knot_vector(ParamAxis::U).ends();
    Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap()
}

/// The rulings of the pair in both orders, each end low first, sorted.
fn both_ways(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> [Option<Vec<[[f64; 3]; 2]>>; 2] {
    [(a, b), (b, a)].map(|(a, b)| {
        let got = pair(a, &over(a), b, &over(b), TOL, TOL)?;
        let curves = match got {
            Intersection::Empty => Vec::new(),
            Intersection::Pieces { curves, points } if points.is_empty() => curves,
            other => panic!("{other:?}"),
        };
        let mut out: Vec<[[f64; 3]; 2]> = curves
            .iter()
            .map(|c| [c.span.min(), c.span.max()].map(|t| c.curve.point(t).to_array()))
            .collect();
        for l in &mut out {
            l.sort_by(|p, q| p[2].total_cmp(&q[2]).then(p[0].total_cmp(&q[0])));
        }
        out.sort_by(|p, q| p[0][2].total_cmp(&q[0][2]));
        Some(out)
    })
}

/// Two flat walls square to one another, swept far along `(1, 1, 0)`: they cross along `(t, t, 0)`
/// for `8192 <= t <= 16384`. Seen along the sweep their middles are one point, and what the
/// rounding leaves between them runs along the sweep, where the profiles stand 11585 apart.
#[test]
fn a_direction_along_the_sweep_parts_nothing() {
    let by = [16384.0, 16384.0, 0.0];
    let a = polyline(&[[-1.0, 1.0, 0.0], [1.0, -1.0, 0.0]], by);
    let b = polyline(&[[8192.0, 8192.0, -1.0], [8192.0, 8192.0, 1.0]], by);
    for got in both_ways(&a, &b) {
        let got = got.unwrap();
        let [line] = got.as_slice() else {
            panic!("{got:?}");
        };
        for (p, t) in line.iter().zip([8192.0, 16384.0]) {
            let off = [p[0] - t, p[1] - t, p[2]];
            assert!(off.iter().all(|d| d.abs() < 1e-7), "{p:?} for {t}");
        }
    }
}

/// A profile that does not lie square to the sweep passes the axis twice, at the heights 0 and
/// 2, and stays embedded: swept by 1 its wall has the heights `[0, 1]` and `[2, 3]` there. A flat
/// wall through the axis meets the one, the other or both, whichever it reaches; swept by 2.5
/// the profile's wall meets itself there, which falls through.
#[test]
fn two_rulings_over_one_point_are_two_meetings() {
    let bow = [
        [-1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, -1.0, 2.0],
        [-1.0, 1.0, 2.0],
    ];
    let b = polyline(&bow, [0.0, 0.0, 1.0]);
    let flat = |z: [f64; 2]| {
        let p = [[0.0, -0.5, z[0]], [0.0, 0.5, z[0]]];
        polyline(&p, [0.0, 0.0, z[1] - z[0]])
    };
    for (z, want) in [
        ([0.0, 4.0], vec![[0.0, 1.0], [2.0, 3.0]]),
        ([0.0, 1.5], vec![[0.0, 1.0]]),
        ([1.5, 4.0], vec![[2.0, 3.0]]),
        ([1.25, 1.75], vec![]),
    ] {
        for got in both_ways(&flat(z), &b) {
            let got = got.unwrap();
            assert_eq!(got.len(), want.len(), "{z:?}: {got:?}");
            for (line, w) in got.iter().zip(&want) {
                for (p, z) in line.iter().zip(w) {
                    let off = [p[0], p[1], p[2] - z];
                    assert!(off.iter().all(|d| d.abs() < 1e-12), "{p:?} for {z}");
                }
            }
        }
    }
    let b = polyline(&bow, [0.0, 0.0, 2.5]);
    assert_eq!(both_ways(&flat([0.0, 4.0]), &b), [None, None]);
}

/// A profile crosses a flat wall at `x = -3` and `x = 3` nm, nearer than the tolerance, and
/// between them only above the wall: two rulings, `[0, 100]` and `[75, 175]` nm high, or both
/// `[0, 100]` where the profile comes back to the height it left. Both are answered or neither,
/// never one for the two.
#[test]
fn two_rulings_near_one_another_are_not_one() {
    let nm = |p: [f64; 3]| p.map(|x| 1e-6 * x);
    let a = [[-1000.0, 0.0, 0.0], [1000.0, 0.0, 0.0]].map(nm);
    let a = polyline(&a, nm([0.0, 0.0, 200.0]));
    for (last, z) in [(-250.0, [75.0, 175.0]), (-400.0, [0.0, 100.0])] {
        let b = [
            [-4.0, -20.0, -400.0],
            [-2.0, 20.0, 400.0],
            [2.0, -20.0, 400.0],
            [4.0, 20.0, last],
        ];
        let b = polyline(&b.map(nm), nm([0.0, 0.0, 100.0]));
        for got in both_ways(&a, &b) {
            let Some(mut got) = got else {
                continue;
            };
            assert_eq!(got.len(), 2, "{last}: {got:?}");
            got.sort_by(|p, q| p[0][0].total_cmp(&q[0][0]));
            for (line, (x, z)) in got.iter().zip([(-3.0, [0.0, 100.0]), (3.0, z)]) {
                for (p, z) in line.iter().zip(z) {
                    let want = nm([x, 0.0, z]);
                    let off = p.iter().zip(want).map(|(p, w)| (p - w).abs());
                    assert!(off.fold(0.0, f64::max) < 1e-12, "{p:?} for {want:?}");
                }
            }
        }
    }
}

/// The half tube of radius 10 about the origin, `y >= 0`, as a net with a knot at its top.
fn half_tube(z: [f64; 2]) -> (NurbsSurface<3>, Extent2d) {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    let c =
        scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let e = Extent2d::from_bounds(0.0, z[0], 10.0 * PI, z[1]).unwrap();
    (c.to_nurbs(&e).unwrap(), e)
}

/// A flat dips into a round of radius 10 by a little more than the tolerance: the two rulings at
/// `x = +-sqrt(2 r d - d^2)`, 0.028 apart and more, each crossed at a tenth of a degree or so, are
/// two, from the tolerance itself on (row PF8248, as two cylinders: PF6232). By less it touches, once.
#[test]
fn a_shallow_dip_has_two_crossings() {
    let z = [0.0, 8.0];
    let mut rounds = vec![half_tube(z)];
    // in one span, the top on its middle or beside it
    for [t0, t1] in [[0.25, 0.75], [0.2, 0.7], [0.3, 0.8], [0.31, 0.62]] {
        rounds.push((arc(0.0, [10.0, 10.0], [t0 * PI, t1 * PI], z), whole()));
    }
    for (i, (tube, te)) in rounds.iter().enumerate() {
        for half in [12.0, 5.0, 0.7] {
            for d in [
                0.0, 2e-6, 9e-6, 0.999e-5, TOL, 1.001e-5, 1.01e-5, 1.1e-5, 1.3e-5, 1.6e-5, 2e-5,
                2.5e-5, 3e-5, 1e-3,
            ] {
                let line = [[-half, 10.0 - d, 0.0], [half, 10.0 - d, 0.0]];
                let flat = polyline(&line, [0.0, 0.0, 8.0]);
                for swap in [false, true] {
                    let got = if swap {
                        pair(&flat, &over(&flat), tube, te, TOL, TOL)
                    } else {
                        pair(tube, te, &flat, &over(&flat), TOL, TOL)
                    };
                    let name = format!("round {i}, half {half}, dip {d:e}, swapped {swap}");
                    let Some(Intersection::Pieces { curves, points }) = got else {
                        panic!("{name}: {got:?}");
                    };
                    assert!(points.is_empty(), "{name}");
                    let mut xs: Vec<f64> = curves
                        .iter()
                        .map(|c| c.curve.point(c.span.min()).x)
                        .collect();
                    xs.sort_by(f64::total_cmp);
                    let at = (20.0 * d - d * d).sqrt();
                    let want = if d < TOL { vec![0.0] } else { vec![-at, at] };
                    assert_eq!(xs.len(), want.len(), "{name}: {xs:?} for {want:?}");
                    for (x, w) in xs.iter().zip(want) {
                        assert!((x - w).abs() < 1e-6, "{name}: {xs:?} for {w}");
                    }
                }
            }
        }
    }
}

/// Three quadratic spans joined C1 over a flat: `5e-6` off it at `x = 0`, level there but for
/// `1e-8`, `3.5e-5` off it at 0.015, and through it at 0.0262 at a slope of 0.004. The touch at the
/// first is no part of the crossing, and the crossing no part of the touch, though every hull is
/// near: two rulings. So where the first span starts before 0 and holds its least height.
#[test]
fn a_touch_does_not_take_a_crossing_past_a_gap() {
    let flat = polyline(&[[-0.01, 0.0, 0.0], [0.04, 0.0, 0.0]], [0.0, 0.0, 8.0]);
    let spans = [
        [5e-6, 0.0, 0.2],
        [25e-6, 0.004, -0.4],
        [25e-6, -0.004, -0.005],
    ];
    let root = {
        // 25e-6 + 2e-10 - (0.004 - 1e-8) u - 0.005 u^2 = 0
        let (c, b): (f64, f64) = (25e-6 + 2e-10, 0.004 - 1e-8);
        0.02 + 2.0 * c / (b + (b * b + 0.02 * c).sqrt())
    };
    for start in [0.0, -0.001] {
        let mut p: Vec<[f64; 3]> = Vec::new();
        for (i, [c0, c1, c2]) in spans.into_iter().enumerate() {
            let from = 0.01 * i as f64;
            let (u0, u1) = (if i == 0 { start } else { 0.0 }, 0.01);
            // the blossom of the span's quadratic
            let at = |u: f64, v: f64| {
                let (m, x) = (0.5 * (u + v), from + 0.5 * (u + v));
                [x, c0 + c1 * m + c2 * u * v + 1e-8 * x, 0.0]
            };
            if i == 0 {
                p.push(at(u0, u0));
            }
            p.extend([at(u0, u1), at(u1, u1)]);
        }
        let knots = [
            start, start, start, 0.01, 0.01, 0.02, 0.02, 0.03, 0.03, 0.03,
        ];
        let wave = swept(2, &knots, &p, [0.0, 0.0, 8.0]);
        for (a, b) in [(&flat, &wave), (&wave, &flat)] {
            let stop = Stop::new();
            let mut work = Work::new(u64::MAX, &stop);
            let (view, x, y) = seen(a, b);
            let mut met = view.meets(&x, &y, &mut work).unwrap();
            met.reverse();
            let mut xs: Vec<f64> = view
                .once(&x, &y, met, &mut work)
                .unwrap()
                .iter()
                .map(|(m, _)| m.points[0].x)
                .collect();
            xs.sort_by(f64::total_cmp);
            let mut ys: Vec<f64> = met_at(a, b);
            ys.sort_by(f64::total_cmp);
            for got in [xs, ys] {
                assert_eq!(got.len(), 2, "{start}: {got:?}");
                assert!(got[0].abs() < 1e-5, "{start}: {got:?}");
                assert!((got[1] - root).abs() < 1e-7, "{start}: {got:?} for {root}");
            }
        }
    }
}

/// The walls of the pair as [`pair`] reads them, swept along `z`.
fn seen(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> (View, Wall, Wall) {
    let e = scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0);
    let wall = |n: &NurbsSurface<3>| {
        let swept = Swept::along(n, ParamAxis::V, TOL).unwrap();
        Wall::of((swept, None), &over(n), e).unwrap()
    };
    let view = View {
        e,
        w: 1e-11,
        tol: TOL,
        zone: TOL,
    };
    (view, wall(a), wall(b))
}

/// A profile that touches a flat at its start, goes off it and turns back, to cross it 1.8e-5
/// from where it started: the two are near one another and the way between them is not near the
/// flat. Both rulings or neither, never one.
#[test]
fn a_crossing_beside_a_touch_the_long_way_round_is_another() {
    let flat = polyline(&[[-0.02, 0.0, 0.0], [0.02, 0.0, 0.0]], [0.0, 0.0, 8.0]);
    // the last span: y = -0.004 u + 0.005 u^2 at x = u - 1.8e-5
    let last = |u: f64, v: f64| {
        let m = 0.5 * (u + v);
        [m - 1.8e-5, 0.005 * u * v - 0.004 * m, 0.0]
    };
    let p = [
        [0.0, 0.0, 0.0],
        [0.005, 0.0, 0.0],
        [0.01, 2e-5, 0.0],
        [0.0, 0.01, 0.0],
        last(-0.01, -0.01),
        last(-0.01, 2e-6),
        last(2e-6, 2e-6),
    ];
    let knots = [0.0, 0.0, 0.0, 0.01, 0.01, 0.02, 0.02, 0.03, 0.03, 0.03];
    let back = swept(2, &knots, &p, [0.0, 0.0, 8.0]);
    for (a, b) in [(&flat, &back), (&back, &flat)] {
        let stop = Stop::new();
        let mut work = Work::new(u64::MAX, &stop);
        let (view, x, y) = seen(a, b);
        let met = view.meets(&x, &y, &mut work).unwrap();
        for at in [0.0, -1.8e-5] {
            let there = |m: &super::Found| (m.points[0].x - at).abs() < 1e-7;
            assert!(met.iter().any(there), "nothing met at {at}");
        }
        if let Some(kept) = view.once(&x, &y, met, &mut work) {
            assert_eq!(kept.len(), 2);
        }
        match pair(a, &over(a), b, &over(b), TOL, TOL) {
            None => {}
            Some(Intersection::Pieces { curves, points }) => {
                assert_eq!((curves.len(), points.len()), (2, 0));
            }
            other => panic!("{other:?}"),
        }
    }
}

fn met_at(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Vec<f64> {
    match pair(a, &over(a), b, &over(b), TOL, TOL) {
        Some(Intersection::Pieces { curves, points }) if points.is_empty() => curves
            .iter()
            .map(|c| c.curve.point(c.span.min()).x)
            .collect(),
        other => panic!("{other:?}"),
    }
}

/// The second of two branches over one point turns back at a corner on the flat wall, which it
/// touches and does not cross: the first branch's crossing there does not answer for it.
#[test]
fn a_corner_over_a_crossing_is_not_that_crossing() {
    let b = [
        [-1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, -1.0, 2.0],
        [0.0, 0.0, 2.0],
        [1.0, 1.0, 2.0],
    ];
    let b = polyline(&b, [0.0, 0.0, 1.0]);
    let flat = |h: f64| polyline(&[[0.0, -0.5, 0.0], [0.0, 0.5, 0.0]], [0.0, 0.0, h]);
    assert_eq!(both_ways(&flat(4.0), &b), [None, None]);
    // below the corner there is the crossing alone
    for got in both_ways(&flat(1.5), &b) {
        assert_eq!(got.unwrap().len(), 1);
    }
}

/// A square closed over a corner, its seam there: a flat wall that touches the corner from
/// outside meets each side of the seam at its end, which together are no crossing; one through
/// the corner crosses there once.
#[test]
fn a_corner_on_the_seam() {
    let square = |closed: bool| {
        let p = [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ];
        let s = polyline(&p, [0.0, 0.0, 1.0]);
        if closed {
            s.with_period(ParamAxis::U).unwrap()
        } else {
            s
        }
    };
    for closed in [true, false] {
        let s = square(closed);
        let beside = polyline(&[[1.0, -0.5, 0.0], [1.0, 0.5, 0.0]], [0.0, 0.0, 1.0]);
        assert_eq!(both_ways(&beside, &s), [None, None], "{closed}");
        let through = polyline(&[[0.5, 0.0, 0.0], [2.0, 0.0, 0.0]], [0.0, 0.0, 1.0]);
        for got in both_ways(&through, &s) {
            let got = got.unwrap();
            assert_eq!(got.len(), 1, "{closed}: {got:?}");
            assert!((got[0][0][0] - 1.0).abs() < 1e-12, "{got:?}");
        }
    }
}

/// A span between two neighbouring parameters, whose middle rounds onto the next span: the cubic
/// `y = x^2 (1/2 - x)` on it touches `y = 0` at 0 and crosses it at 1/2, and `y = -1/2 - (x - 1)^2`
/// after it bends one way alone. What that one does proves nothing of the first.
#[test]
fn a_span_is_not_read_from_its_neighbour() {
    let a = f64::from_bits(1.0_f64.to_bits() + 1);
    let b = f64::from_bits(1.0_f64.to_bits() + 2);
    assert_eq!(0.5 * (a + b), b);
    let third = 1.0 / 3.0;
    let y = [
        -1.0,
        -third,
        0.0,
        0.0,
        0.0,
        0.5 * third,
        -0.5,
        -0.5,
        -0.5 - third,
        -1.5,
    ];
    let p: Vec<[f64; 3]> = (0..10)
        .map(|i| [f64::from(i) * third - 1.0, y[i as usize], 0.0])
        .collect();
    let knots = [0.0, 0.0, 0.0, 0.0, a, a, a, b, b, b, 2.0, 2.0, 2.0, 2.0];
    let wave = swept(3, &knots, &p, [0.0, 0.0, 1.0]);
    let line = polyline(&[[-2.0, 0.0, 0.0], [3.0, 0.0, 0.0]], [0.0, 0.0, 1.0]);
    assert_eq!(both_ways(&wave, &line), [None, None]);
}

/// Windows whose periods or spans are too many to look at, or too far out for their parameters
/// to tell one from the next, fall through at once.
#[test]
fn the_work_is_bounded_before_it_starts() {
    let p = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
    ];
    let ring = polyline(&p, [0.0, 0.0, 1.0])
        .with_period(ParamAxis::U)
        .unwrap();
    let flat = polyline(&[[0.1, 0.0, 0.0], [2.0, 0.0, 0.0]], [0.0, 0.0, 1.0]);
    let far = (1_u64 << 56) as f64;
    for (lo, hi) in [(far, far + 16.0), (0.0, 1e12), (-1e300, 1e300)] {
        let window = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
        assert!(pair(&ring, &window, &flat, &over(&flat), TOL, TOL).is_none());
        assert!(pair(&flat, &over(&flat), &ring, &window, TOL, TOL).is_none());
    }
    // a few turns are looked at, and the ruling met in each is one
    let window = Extent2d::from_bounds(-3.0, 0.0, 9.0, 1.0).unwrap();
    for got in [
        pair(&ring, &window, &flat, &over(&flat), TOL, TOL),
        pair(&flat, &over(&flat), &ring, &window, TOL, TOL),
    ] {
        let Some(Intersection::Pieces { curves, points }) = got else {
            panic!("{got:?}");
        };
        assert!(curves.len() == 1 && points.is_empty());
    }
    let zigzag = |x: f64| {
        let p: Vec<[f64; 3]> = (0..2001)
            .map(|i| [f64::from(i) + x, f64::from(i % 2), 0.0])
            .collect();
        polyline(&p, [0.0, 0.0, 1.0])
    };
    let (a, b) = (zigzag(0.0), zigzag(0.5));
    assert_eq!(both_ways(&a, &b), [None, None]);
}

/// The two whole ellipses, each one wall closed over its seam, with the seams on the right-hand
/// crossing, on the touch or elsewhere, and their windows starting at the seam or running over
/// it: the two crossings and the touch, each once.
#[test]
fn closed_walls_meet_over_their_seams() {
    let ring = |y: f64, s: [f64; 2], t: f64| -> NurbsSurface<3> {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let at = |t: f64, w: f64| [s[0] * fmath::cos(t) / w, y + s[1] * fmath::sin(t) / w];
        let turn = |i: i32| t + 0.25 * PI * f64::from(i % 8);
        let mut net = Vec::new();
        let mut ws = Vec::new();
        for i in 0..9 {
            let w = if i % 2 == 0 { 1.0 } else { w };
            let p = at(turn(i), w);
            for z in [0.0, 1.0] {
                net.push([p[0], p[1], z]);
                ws.push(w);
            }
        }
        let u = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        NurbsSurface::new(
            KnotVector::new(2, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, net).unwrap(),
            Some(Net::new(9, 2, ws).unwrap()),
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
    };
    let [ta, tb] = angles();
    let over = |s: f64| Extent2d::from_bounds(s, 0.0, s + 4.0, 1.0).unwrap();
    for (sa, sb) in [(ta, tb), (ta, 0.3), (0.5 * PI, 0.5 * PI), (0.1, 0.2)] {
        let (a, b) = (ring(0.0, TALL, sa), ring(7.5, WIDE, sb));
        for (wa, wb) in [(0.0, 0.0), (1.3, 0.0), (-0.7, 2.5), (4.0, 1.0)] {
            let Some(Intersection::Pieces { curves, points }) =
                pair(&a, &over(wa), &b, &over(wb), TOL, TOL)
            else {
                panic!("{sa} {sb} {wa} {wb}");
            };
            assert!(points.is_empty());
            let mut got: Vec<_> = curves
                .iter()
                .map(|c| (c.curve.point(c.span.min()), c.contact))
                .collect();
            got.sort_by(|p, q| p.0.x.total_cmp(&q.0.x));
            let want = [
                (-x(), Y, Contact::Transversal),
                (0.0, 15.0, Contact::Tangent),
                (x(), Y, Contact::Transversal),
            ];
            assert_eq!(got.len(), 3, "{sa} {sb} {wa} {wb}: {got:?}");
            for ((p, c), (x, y, k)) in got.iter().zip(want) {
                assert_eq!(*c, k);
                assert!((p.x - x).abs() < 1e-7 && (p.y - y).abs() < 1e-11, "{p:?}");
            }
        }
    }
}

/// Two walls of one ellipse end to end meet along the ruling they share alone, tangent, though
/// their curvatures agree there.
#[test]
fn two_walls_of_one_curve_meet_at_their_joint() {
    let z = [0.0, 1.0];
    for t in [0.0, 0.7, 0.5 * PI] {
        let (a, b) = (
            arc(0.0, TALL, [t - 1.0, t], z),
            arc(0.0, TALL, [t, t + 0.6], z),
        );
        for (a, b) in [(&a, &b), (&b, &a)] {
            let got = contacts(a, b).unwrap();
            let [(line, contact)] = got.as_slice() else {
                panic!("{t}: {got:?}");
            };
            assert_eq!(*contact, Contact::Tangent);
            let p = line[0];
            let near = [10.0 * fmath::cos(t), 15.0 * fmath::sin(t)];
            assert!(fmath::hypot(p[0] - near[0], p[1] - near[1]) < TOL, "{p:?}");
        }
    }
}

/// Two round walls of radius 5 side by side, overlapping by the zone as written: `36 - 1e-5 - 26` is
/// 3e-15 short of the difference, which a reading of the profiles rounds away. They cross along two lines
/// 0.0141 apart, wherever their seams lie, and by the longer reach of recorded operands no less;
/// a thousandth less deep they touch once (row PF8248, as the cylinders: PF6232).
#[test]
fn two_rods_that_overlap_by_the_zone_cross_twice() {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    let rod = |x: f64, turn: f64| {
        let (o, up) = (
            scx_num::vector3d::Point3::new(x, 0.0, -30.0),
            scx_num::vector3d::Vec3::Z,
        );
        let along = scx_num::vector3d::Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let at = Frame::new(o, up, along).unwrap();
        let c = scx_surface::Cylinder::new(at, Length::from_mm(5.0), Sense::Forward).unwrap();
        let e = Extent2d::from_bounds(0.0, 0.0, 10.0 * PI, 60.0).unwrap();
        (c.to_nurbs(&e).unwrap(), e)
    };
    for (depth, want) in [
        (2.0 * TOL, 2),
        (1.001 * TOL, 2),
        (TOL, 2),
        (0.999 * TOL, 1),
        (0.5 * TOL, 1),
        (-0.5 * TOL, 1),
    ] {
        for turn in [0.0, 0.6131, 1.0, PI] {
            let ((a, ae), (b, be)) = (rod(26.0, turn), rod(36.0 - depth, turn));
            for tol in [TOL, 2.0 * TOL] {
                let name = format!("depth {depth:e}, turn {turn}, tol {tol:e}");
                for (x, xe, y, ye) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
                    let Some(Intersection::Pieces { curves, points }) =
                        pair(x, xe, y, ye, tol, TOL)
                    else {
                        panic!("{name}: no answer");
                    };
                    assert!(
                        points.is_empty() && curves.len() == want,
                        "{name}: {curves:?}"
                    );
                    let d = 10.0 - depth;
                    let half = ((5.0 - 0.5 * d) * (5.0 + 0.5 * d)).max(0.0).sqrt();
                    for c in &curves {
                        let p = c.curve.point(c.span.min());
                        let off = if want == 2 { half } else { 0.0 };
                        assert!((p.y.abs() - off).abs() < 1e-6, "{name}: {p:?} for {off}");
                    }
                }
            }
        }
    }
}

/// The parabola `y = 5 x^2 - depth` over `[-0.003, 0.003]`, cut at `cuts` into spans of its own, joined
/// C1, over a line. From the zone on they cross twice, however near its lowest point the parabola is
/// cut; under it they touch once (row PF8248: a span that ends beside the lowest point read its
/// depth at the cut, 3e-10 short, and gave a touch for its crossing; two pieces that only meet at a cut
/// gave the end of one inside the lens for a meeting).
#[test]
fn a_cut_beside_the_deepest_point_hides_no_crossing() {
    let end = 0.003;
    let flat = polyline(&[[-end, 0.0, 0.0], [end, 0.0, 0.0]], [0.0, 0.0, 1.0]);
    let bowl = |cuts: &[f64], depth: f64| {
        let (mut at, mut knots) = (vec![-end], vec![-end; 3]);
        for &c in cuts {
            at.push(c);
            knots.extend([c; 2]);
        }
        at.push(end);
        knots.extend([end; 3]);
        let on = |u: f64, v: f64| [0.5 * (u + v), 5.0 * u * v - depth, 0.0];
        let mut poles = vec![on(-end, -end)];
        for w in at.windows(2) {
            poles.extend([on(w[0], w[1]), on(w[1], w[1])]);
        }
        swept(2, &knots, &poles, [0.0, 0.0, 1.0])
    };
    let split: [&[f64]; 13] = [
        &[],
        &[-8e-6, 8e-6],
        &[8e-6],
        &[-8e-6],
        &[0.0],
        &[1e-9],
        &[-1e-9, 1e-9],
        &[-2e-6, 2e-6],
        &[-3e-6, 1.5e-5],
        &[-3e-5, 3e-5],
        &[-5e-4, 8e-6, 5e-4],
        &[-1.2e-3, -8e-6, 1.2e-3],
        &[-8e-6, 1.414e-3],
    ];
    for depth in [
        1.000001e-5_f64,
        1.00001e-5,
        1.2e-5,
        1.8e-5,
        0.99999e-5,
        0.9e-5,
    ] {
        let root = (depth / 5.0).sqrt();
        let want = if depth > TOL {
            vec![-root, root]
        } else {
            vec![0.0]
        };
        for cuts in split {
            let b = bowl(cuts, depth);
            for swap in [false, true] {
                let name = format!("depth {depth:e}, cuts {cuts:?}, swapped {swap}");
                let (x, y) = if swap { (&b, &flat) } else { (&flat, &b) };
                let got = pair(x, &over(x), y, &over(y), 2.0 * TOL, TOL);
                // a span 2e-9 long is halved last and spends the halvings: left to the general method
                if got.is_none() && cuts == [-1e-9, 1e-9] {
                    continue;
                }
                let Some(Intersection::Pieces { curves, points }) = got else {
                    panic!("{name}: {got:?}");
                };
                assert!(points.is_empty(), "{name}");
                let at = |c: &super::IntersectionCurve| c.curve.point(c.span.min()).x;
                let mut xs: Vec<f64> = curves.iter().map(at).collect();
                xs.sort_by(f64::total_cmp);
                assert_eq!(xs.len(), want.len(), "{name}: {xs:?} for {want:?}");
                for (x, w) in xs.iter().zip(&want) {
                    assert!((x - w).abs() < 1.1e-5, "{name}: {xs:?} for {w}");
                }
            }
        }
    }
}

/// Two walls that lean on each other over a long stretch, `2^-17 x^2 ((x + a)^2 + a^2)`, `a = 1/64`,
/// flat about 0 and flatter beside it, and `0.01 (x - a)^4`, with no bend at its lowest point: they
/// touch the line there or, where that is not proved, are left to the general method. Nothing
/// else is read off a cut that happens to be near, nor is a second touch.
#[test]
fn a_flat_touch_is_at_the_extremum_or_not_answered() {
    let a = 1.0 / 64.0;
    let k = fmath::powi(0.5, 17);
    let flat = [0.0, 0.0, 2.0 * a * a * k, 2.0 * a * k, k];
    let fourth = [
        0.01 * fmath::powi(a, 4),
        -0.04 * fmath::powi(a, 3),
        0.06 * a * a,
        -0.04 * a,
        0.01,
    ];
    let binomial =
        |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    // the quartic of coefficients `c` over the stretches between the places `at`
    let wall = |c: [f64; 5], at: &[f64]| {
        let mut poles: Vec<[f64; 3]> = Vec::new();
        let mut knots = vec![at[0]];
        for w in at.windows(2) {
            let h = w[1] - w[0];
            let shifted: Vec<f64> = (0..5)
                .map(|j| {
                    let term = |i: usize| c[i] * binomial(i, j) * fmath::powi(w[0], (i - j) as i32);
                    (j..5).map(term).sum::<f64>() * fmath::powi(h, j as i32)
                })
                .collect();
            for i in usize::from(!poles.is_empty())..5 {
                let y = (0..=i).map(|j| binomial(i, j) / binomial(4, j) * shifted[j]);
                poles.push([w[0] + h * i as f64 / 4.0, y.sum(), 0.0]);
            }
            knots.extend([w[0]; 4]);
        }
        knots.extend([at[at.len() - 1]; 5]);
        swept(4, &knots, &poles, [0.0, 0.0, 1.0])
    };
    let end = 2.0;
    let line = polyline(&[[-end, 0.0, 0.0], [end, 0.0, 0.0]], [0.0, 0.0, 1.0]);
    for (c, truth) in [(flat, 0.0), (fourth, a)] {
        for cut in [None, Some(truth), Some(truth + 3e-6), Some(truth - 0.01)] {
            let mut at = vec![-end, end];
            at.splice(1..1, cut);
            let b = wall(c, &at);
            for swap in [false, true] {
                let (x, y) = if swap { (&b, &line) } else { (&line, &b) };
                let Some(got) = pair(x, &over(x), y, &over(y), TOL, TOL) else {
                    continue;
                };
                let name = format!("touch at {truth}, cut {cut:?}, swapped {swap}");
                let Intersection::Pieces { curves, points } = got else {
                    panic!("{name}: {got:?}");
                };
                assert!(points.is_empty() && curves.len() == 1, "{name}: {curves:?}");
                let x = curves[0].curve.point(curves[0].span.min()).x;
                assert!((x - truth).abs() <= TOL, "{name}: {x}");
            }
        }
    }
}

/// Both walls over the same two spans, the first `2^-42` of the parameter long at 1: a step of the
/// parameter there is 1.6e-5 of space, and the lowest point of the parabola is 2.5e-6 past the cut,
/// a sixth of a step. No reading can place it, so the pair is left to the general method; a touch at the
/// cut would stand for the crossing 1.41e-3 before it (row PF8248).
#[test]
fn a_span_whose_parameters_do_not_place_a_point_is_not_read() {
    let (c, depth): (f64, f64) = (-2.5e-6, 1.000_001e-5);
    let xs = [c - 0.016, c, c + 0.016];
    let us = [1.0, 1.0 + fmath::powi(0.5, 42), 1.0 + fmath::powi(0.5, 19)];
    let line = swept(
        1,
        &[us[0], us[0], us[1], us[2], us[2]],
        &xs.map(|x| [x, 0.0, 0.0]),
        [0.0, 0.0, 1.0],
    );
    let on = |u: f64, v: f64| [0.5 * (u + v), 5.0 * u * v - depth, 0.0];
    let poles = [(0, 0), (0, 1), (1, 1), (1, 2), (2, 2)].map(|(i, j)| on(xs[i], xs[j]));
    let knots = [us[0], us[0], us[0], us[1], us[1], us[2], us[2], us[2]];
    let bowl = swept(2, &knots, &poles, [0.0, 0.0, 1.0]);
    let root = (depth / 5.0).sqrt();
    for swap in [false, true] {
        let (x, y) = if swap { (&bowl, &line) } else { (&line, &bowl) };
        let Some(got) = pair(x, &over(x), y, &over(y), 2.0 * TOL, TOL) else {
            continue;
        };
        let Intersection::Pieces { curves, points } = got else {
            panic!("swapped {swap}: {got:?}");
        };
        let at = |c: &super::IntersectionCurve| c.curve.point(c.span.min()).x;
        let mut xs: Vec<f64> = curves.iter().map(at).collect();
        xs.sort_by(f64::total_cmp);
        assert!(points.is_empty() && xs.len() == 2, "swapped {swap}: {xs:?}");
        for (x, w) in xs.iter().zip([-root, root]) {
            assert!((x - w).abs() < 2e-5, "swapped {swap}: {xs:?}");
        }
    }
}

/// The depth between two crossings on two profiles of 600 spans is paid from one allowance, the
/// spans cut and the distances alike: as many units as it takes are enough and one less is not, a
/// few are none, and a stop set once the crossings are found is seen.
#[test]
fn a_lens_between_long_profiles_is_told_within_its_allowance_alone() {
    // y = h (1 - x^2) in spans of the second degree
    let bow = |h: f64| {
        let n = 600;
        let at = |i: i32| f64::from(i.clamp(0, n)) / f64::from(n) * 2.0 - 1.0;
        let knots: Vec<f64> = (-2..=n + 2).map(at).collect();
        let points: Vec<[f64; 3]> = (0..n + 2)
            .map(|i| {
                let (s, t) = (at(i - 1), at(i));
                [0.5 * (s + t), h * (1.0 - s * t), 0.0]
            })
            .collect();
        swept(2, &knots, &points, [0.0, 0.0, 8.0])
    };
    let (a, b) = (bow(0.5), bow(-0.5));
    let clear_stop = Stop::new();
    let mut free = Work::new(u64::MAX, &clear_stop);
    let (_, x, y) = seen(&a, &b);
    let (at, by) = (|| vec![-1.0, 1.0], 2.0 * TOL);
    assert_eq!(parted(&x, &y, at(), by, &mut free), Some(true));
    let took = u64::MAX - free.left;
    assert!(took > 600, "the spans are paid for: {took}");
    for (units, told) in [
        (took, Some(true)),
        (took - 1, None),
        (took / 2, None),
        (600, None),
        (1, None),
        (0, None),
    ] {
        let mut work = Work::new(units, &clear_stop);
        assert_eq!(
            parted(&x, &y, at(), by, &mut work),
            told,
            "{units} of {took}"
        );
        assert_eq!(work.left, 0, "{units} of {took}");
    }
    let late = Stop::new();
    late.set();
    let mut work = Work::new(u64::MAX, &late);
    assert_eq!(parted(&x, &y, at(), by, &mut work), None);
    let top = scx_num::vector3d::Vec3::new(0.0, 0.5, 0.0);
    let on = [-1.0, 1.0];
    assert_eq!(clear(top, &y, on, by, &mut free), Some(true));
    assert_eq!(clear(top, &y, on, by, &mut work), None);
    assert_eq!(
        clear(top, &y, on, by, &mut Work::new(600, &clear_stop)),
        None
    );
}
