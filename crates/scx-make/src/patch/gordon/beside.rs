// Written for solidcorex. Apache-2.0.
//! A knot of an operator's own beside one of the curves' (#4463): the surface takes the curves'
//! where that leaves it where it was.

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::parameter_line::homogeneous_net;
use scx_nurbs_surface::{CompatibleSurfaces, Net, NurbsSurface, ParamAxis};

use super::{H, KNOT_ROUNDING, PatchError, across_knots, pace};

/// An operator's own knot this close beside a curve's may be put on it ([`knots_beside`]). In a
/// span thinner than about 1e-10 the rounding of the control points shows as a wrong curvature
/// (#4463); the rest is room for larger coordinates.
pub(super) const KNOT_BESIDE: f64 = 1e-7;
/// How far, in mm, a surface may lie from the one on the operators' own knots to be taken
/// ([`on_their_knots`]): a network saved before stays where it is.
const MOVED: f64 = 1e-5;

/// What a build does with an operator's knot beside a curve's.
#[derive(Clone, Copy, Debug)]
pub(in crate::patch) struct BesideKnots {
    /// Whether it is put on the curve's.
    pub(super) take: bool,
    /// Whether there was one, further apart than knots that are one anyway ([`KNOT_ROUNDING`]).
    pub(super) met: bool,
}

/// What `make` gives with the operators' own knots, or with the curves' where one lies beside
/// another: that surface is taken where it is proved within [`MOVED`] of the first, or where the
/// first is refused. So nothing is made twice without such a pair, and a surface that would move
/// further is the first to the last bit.
///
/// perf: with such a pair everything is made and proved twice and the two are compared, 1.4 to 1.9
/// times the time on the pipe of #4463, all of it on the caller's budget. The second is made
/// also where the first is refused. An end of the budget, a stop or a defect in either is passed on.
pub(super) fn on_their_knots<T>(
    budget: &mut Budget,
    stop: &Stop,
    mut make: impl FnMut(&mut BesideKnots, &mut Budget) -> Result<(NurbsSurface<3>, T), PatchError>,
) -> Result<(NurbsSurface<3>, T), PatchError> {
    let ended = |e: &PatchError| {
        matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled)
            || matches!(e, PatchError::Defect { .. })
    };
    let mut beside = BesideKnots {
        take: false,
        met: false,
    };
    let own = make(&mut beside, budget);
    if !beside.met || own.as_ref().is_err_and(ended) {
        return own;
    }
    beside.take = true;
    match (own, make(&mut beside, budget)) {
        (_, Err(e)) if ended(&e) => Err(e),
        (own, Err(_)) => own,
        (Err(_), theirs) => theirs,
        (Ok(own), Ok(theirs)) => {
            let near = parted(&own.0, &theirs.0, budget, stop)?.is_some_and(|d| d <= MOVED);
            Ok(if near { theirs } else { own })
        }
    }
}

/// A bound of the distance between `a` and `b` at the same parameters, `None` where there is none:
/// a weight that isn't positive, or knots no common net takes.
///
/// Both are written on their common knots, `a = X / w` and `b = Y / z` with the controls `X`, `w`,
/// `Y`, `z`. For any point `c`, `b - a = (Y - X - c (z - w) - (a - c)(z - w)) / z`, and the sums
/// over the controls stay within their largest. Rounding leaves each control off by a share of the
/// largest weight times the coordinates, and the division is by the least.
pub(super) fn parted(
    a: &NurbsSurface<3>,
    b: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PatchError> {
    let size = |s: &NurbsSurface<3>| (s.points().nrows(), s.points().ncols());
    let ((au, av), (bu, bv)) = (size(a), size(b));
    pace::pay(budget, stop, 4 * (au + bu) * (av + bv))?;
    let (Some(a), Some(b)) = (lifted(a), lifted(b)) else {
        return Ok(None);
    };
    let common = CompatibleSurfaces::from_surfaces(ParamAxis::U, &[a, b])
        .and_then(|s| CompatibleSurfaces::from_surfaces(ParamAxis::V, s.surfaces()));
    let Ok(common) = common else { return Ok(None) };
    let [a, b] = common.surfaces() else {
        return Ok(None);
    };
    let (a, b) = (a.points().points(), b.points().points());
    let Some(&[x, y, z, w]) = a.first() else {
        return Ok(None);
    };
    let c = [x / w, y / w, z / w];
    let about = |&[x, y, z, w]: &H| [x - c[0] * w, y - c[1] * w, z - c[2] * w];
    let long = |p: [f64; 3]| Point3::from_array(p).distance(Point3::ORIGIN);
    let (mut off, mut reach, mut turn) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for (p, q) in a.iter().zip(b) {
        let (wp, wq) = (p[3], q[3]);
        if !(wp > 0.0 && wq > 0.0) {
            return Ok(None);
        }
        let ([px, py, pz], [qx, qy, qz]) = (about(p), about(q));
        off = off.max(long([qx - px, qy - py, qz - pz]));
        reach = reach.max(long([px, py, pz]) / wp);
        turn = turn.max((wq - wp).abs());
        least = least.min(wq);
        most = most.max(wp).max(wq);
    }
    let rounding = gamma(64) * (reach + long(c)) * most;
    let bound = (off + reach * turn + rounding) / least;
    Ok((a.len() == b.len() && bound.is_finite()).then_some(bound))
}

/// The homogeneous controls of `s` as a polynomial surface, its first weight 1.
fn lifted(s: &NurbsSurface<3>) -> Option<NurbsSurface<4>> {
    let mut all = homogeneous_net(s);
    let first = all.first()?[3];
    for p in &mut all {
        *p = p.map(|x| x / first);
    }
    let net = Net::new(s.points().nrows(), s.points().ncols(), all).ok()?;
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| s.knot_vector(axis).clone());
    NurbsSurface::new(u, v, net, None).ok()
}

/// [`across_knots`], where `beside` says so with an inner knot within [`KNOT_BESIDE`] of an inner
/// knot of the curves `along` moved onto the nearest of those: the curves cross the surface in the
/// same direction, and beside one of theirs the operator's knot is free. Left where it is if two
/// would become one. The knots of `along` are paid for before they are read.
pub(in crate::patch) fn knots_beside<'c>(
    at: &[f64],
    degree: usize,
    ends: [usize; 2],
    along: impl IntoIterator<Item = &'c NurbsCurve<4>>,
    beside: &mut BesideKnots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<KnotVector, PatchError> {
    let own = across_knots(at, degree, ends)?;
    if own.interior_breakpoints().next().is_none() {
        return Ok(own);
    }
    let along: Vec<_> = along.into_iter().collect();
    let count = along.iter().map(|c| c.knot_vector().knots().len()).sum();
    pace::pay(budget, stop, count)?;
    let mut theirs: Vec<f64> = along
        .into_iter()
        .flat_map(|c| c.knot_vector().interior_breakpoints().map(|(k, _)| k))
        .collect();
    theirs.sort_by(f64::total_cmp);
    let (lo, hi) = (own.domain().min(), own.domain().max());
    let moved: Vec<f64> = own
        .knots()
        .iter()
        .map(|&k| {
            if k <= lo || k >= hi {
                return k;
            }
            let i = theirs.partition_point(|t| *t < k);
            let near = [i.checked_sub(1), Some(i)]
                .into_iter()
                .flatten()
                .filter_map(|i| theirs.get(i).copied())
                .min_by(|a, b| (a - k).abs().total_cmp(&(b - k).abs()));
            near.filter(|t| (t - k).abs() <= KNOT_BESIDE).unwrap_or(k)
        })
        .collect();
    let apart = own
        .knots()
        .windows(2)
        .zip(moved.windows(2))
        .all(|(a, b)| matches!((a, b), ([a, c], [b, d]) if a == c || b < d));
    let far = own.knots().iter().zip(&moved);
    if !apart || !far.into_iter().any(|(k, t)| (k - t).abs() > KNOT_ROUNDING) {
        return Ok(own);
    }
    beside.met = true;
    if !beside.take {
        return Ok(own);
    }
    KnotVector::new(degree, moved).map_err(PatchError::Compatible)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An operator's knot goes onto a curve's within the limit and stays, to the last bit, past it
    /// and where two would become one.
    #[test]
    fn a_knot_beside_a_curves_own_is_put_on_it() {
        let with_knot = |k: f64| {
            let kv = KnotVector::new(1, vec![0.0, 0.0, k, 1.0, 1.0]).unwrap();
            NurbsCurve::new(kv, vec![[0.0, 0.0, 0.0, 1.0]; 3], None).unwrap()
        };
        let beside = |at: &[f64], along: &[NurbsCurve<4>]| {
            let mut met = BesideKnots {
                take: true,
                met: false,
            };
            let (mut all, go) = (Budget::unlimited(), Stop::new());
            let got = knots_beside(at, 3, [0, 0], along, &mut met, &mut all, &go).unwrap();
            let mut left = BesideKnots { take: false, ..met };
            let same = knots_beside(at, 3, [0, 0], along, &mut left, &mut all, &go).unwrap();
            assert_eq!(same.knots(), across_knots(at, 3, [0, 0]).unwrap().knots());
            assert_eq!(got.knots() != same.knots(), met.met);
            got
        };
        let even = [0.0, 0.25, 0.5, 0.75, 1.0];
        let own = across_knots(&even, 3, [0, 0]).unwrap();
        for (off, moves) in [
            (0.5 * KNOT_ROUNDING, false),
            (2.0 * KNOT_ROUNDING, true),
            (0.99 * KNOT_BESIDE, true),
            (1.01 * KNOT_BESIDE, false),
        ] {
            for k in [0.5 - off, 0.5 + off] {
                let got = beside(&even, &[with_knot(0.25), with_knot(k)]);
                let mut want = own.knots().to_vec();
                if moves {
                    want[4] = k;
                }
                assert_eq!(got.knots(), want);
            }
        }
        let close = [0.0, 0.5, 0.5 + 1e-7, 0.5 + 2e-7, 0.5 + 2.4e-7, 1.0];
        let own = across_knots(&close, 3, [0, 0]).unwrap();
        let got = beside(&close, &[with_knot(0.5 + 1.4e-7)]);
        assert_eq!(got.knots(), own.knots());
    }

    /// A surface on `[0, 1]²` of degree 2 along u and 1 along v, `inner` knots along u, its controls
    /// at even x and y with the heights and weights that `at` says.
    fn sheet(inner: &[f64], at: impl Fn(usize, usize) -> [f64; 2]) -> NurbsSurface<3> {
        let knots = [&[0.0; 3], inner, &[1.0; 3]].concat();
        let u = KnotVector::new(2, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = u.point_count();
        let each = || (0..n).flat_map(|i| [(i, 0), (i, 1)]);
        let x = |i: usize| i as f64 / (n - 1) as f64;
        let points = each().map(|(i, j)| [x(i), j as f64, at(i, j)[0]]).collect();
        let weights = each().map(|(i, j)| at(i, j)[1]).collect();
        let net = Net::new(n, 2, points).unwrap();
        NurbsSurface::new(u, v, net, Some(Net::new(n, 2, weights).unwrap())).unwrap()
    }

    type Ask<'a> = &'a dyn Fn(u32, &mut Budget, &Stop) -> Result<(), PatchError>;

    /// The curves' knots are paid for before they are read, more for more of them, and so are the
    /// nets of two surfaces that are compared; a spent budget and a stop end it as that.
    #[test]
    fn the_knots_and_the_nets_are_paid_for() {
        let line = |spans: u32| {
            let inner = (1..spans).map(|i| f64::from(i) / f64::from(spans));
            let knots = [0.0; 2].into_iter().chain(inner).chain([1.0; 2]);
            let points = vec![[0.0, 0.0, 0.0, 1.0]; spans as usize + 1];
            let kv = KnotVector::new(1, knots.collect()).unwrap();
            NurbsCurve::<4>::new(kv, points, None).unwrap()
        };
        let at = [0.0, 0.25, 0.5, 0.75, 1.0];
        let knots = |spans: u32, budget: &mut Budget, stop: &Stop| {
            let mut beside = BesideKnots {
                take: true,
                met: false,
            };
            knots_beside(&at, 3, [0, 0], &[line(spans)], &mut beside, budget, stop).map(|_| ())
        };
        let nets = |spans: u32, budget: &mut Budget, stop: &Stop| {
            let inner: Vec<f64> = (1..spans)
                .map(|i| f64::from(i) / f64::from(spans))
                .collect();
            let s = sheet(&inner, |_, _| [0.0, 1.0]);
            parted(&s, &s, budget, stop).map(|_| ())
        };
        for ask in [&knots as Ask<'_>, &nets] {
            let cost = |spans: u32| {
                let mut all = Budget::unlimited();
                ask(spans, &mut all, &Stop::new()).unwrap();
                all.used()
            };
            let (few, many) = (cost(1000), cost(4000));
            assert!(few > 0 && many >= 3 * few, "{few}, {many}");
            assert!(ask(1000, &mut Budget::new(few), &Stop::new()).is_ok());
            let short = ask(1000, &mut Budget::new(few - 1), &Stop::new());
            assert!(matches!(short, Err(PatchError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = ask(1000, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(PatchError::Stopped)), "{stopped:?}");
        }
    }

    fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Option<f64> {
        parted(a, b, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The bound is no less than the distance anywhere, nor many times it, across two knot vectors
    /// and with weights that differ; a common factor of the weights is no distance.
    #[test]
    fn the_bound_holds_between_two_surfaces_everywhere() {
        let wave = |i: usize, j: usize| [0.3 * (i * i + j) as f64, 1.0 + 0.2 * (i + j) as f64];
        let a = sheet(&[0.5], wave);
        for (k, lift, weigh, over) in [
            (0.5, 1e-6, 0.0, 8.0),
            (0.5, 0.0, 1e-6, 32.0),
            (0.5 + 1e-6, 0.0, 0.0, 8.0),
        ] {
            let b = sheet(&[k], |i, j| {
                let [z, w] = wave(i, j);
                let on = f64::from(u8::from(i == 2));
                [z + lift * on, w + weigh * on]
            });
            let bound = apart(&a, &b).unwrap();
            let mut most = 0.0_f64;
            for i in 0..=200 {
                for j in 0..=10 {
                    let uv = [f64::from(i) / 200.0, f64::from(j) / 10.0];
                    let at = |s: &NurbsSurface<3>| {
                        Point3::from_array(s.point(uv, [scx_nurbs::Approach::Above; 2]).unwrap())
                    };
                    most = most.max(at(&a).distance(at(&b)));
                }
            }
            assert!(
                most > 0.0 && most <= bound && bound < over * most,
                "{most:e} {bound:e}"
            );
        }
        let scaled = sheet(&[0.5], |i, j| [wave(i, j)[0], 3.0 * wave(i, j)[1]]);
        assert!(apart(&a, &scaled).unwrap() < 1e-12);
        // rounding goes with the largest weight over the least
        let [even, uneven] = [1.0, 1e6].map(|w| {
            let s = sheet(&[0.5], |i, j| [0.0, if (i, j) == (0, 0) { w } else { 1.0 }]);
            apart(&s, &s).unwrap()
        });
        assert!(
            uneven > 1e5 * even && uneven < 1e7 * even,
            "{even:e} {uneven:e}"
        );
    }

    /// The second build is made only where a knot lay beside another, and taken only where it is near
    /// the first or the first is refused; an end of the budget, a stop or a defect is passed on.
    #[test]
    fn the_curves_knots_are_taken_only_where_the_surface_stays() {
        let flat = |z: f64| sheet(&[0.5], move |_, _| [z, 1.0]);
        let go = Stop::new();
        let refused = || PatchError::Surface(scx_nurbs_surface::NurbsSurfaceError::NoSurfaces);
        let run = |met: bool, own: Option<f64>, theirs: Result<f64, PatchError>| {
            let mut builds = 0;
            let got = on_their_knots(&mut Budget::unlimited(), &go, |beside, _| {
                builds += 1;
                beside.met |= met;
                let z = if beside.take {
                    theirs.clone()?
                } else {
                    own.ok_or_else(refused)?
                };
                Ok((flat(z), beside.take))
            });
            (got.map(|(_, take)| take), builds)
        };
        assert!(matches!(run(false, Some(0.0), Ok(0.0)), (Ok(false), 1)));
        assert!(matches!(
            run(true, Some(0.0), Ok(0.99 * MOVED)),
            (Ok(true), 2)
        ));
        assert!(matches!(
            run(true, Some(0.0), Ok(1.01 * MOVED)),
            (Ok(false), 2)
        ));
        assert!(matches!(run(true, None, Ok(0.0)), (Ok(true), 2)));
        assert!(matches!(
            run(true, Some(0.0), Err(refused())),
            (Ok(false), 2)
        ));
        let stopped = run(true, Some(0.0), Err(PatchError::Stopped));
        assert!(matches!(stopped, (Err(PatchError::Stopped), 2)));
        assert!(matches!(run(true, None, Err(refused())), (Err(_), 2)));
        let broken = run(true, Some(0.0), Err(PatchError::Defect { why: "a test" }));
        assert!(matches!(broken, (Err(PatchError::Defect { .. }), 2)));
    }
}
