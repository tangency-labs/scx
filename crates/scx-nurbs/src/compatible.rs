// Written for solidcorex. Apache-2.0.
//! [`CompatibleCurves::from_curves`]: curves of any knot vectors made compatible exactly.
//!
//! The pin's `make_compatible` moves knots of different curves that lie within a tolerance of
//! each other to their average, which changes the geometry by an amount nobody measures, and
//! it edits its inputs in place, leaving them half done on an error (77 §4.2). Here nothing
//! is moved and nothing is borrowed mutably:
//!
//! 1. every curve's parameter is mapped affinely onto the first curve's domain (a relabelling
//!    of the knots; the curve is the same set of points);
//! 2. every curve is elevated to the highest degree ([`NurbsCurve::elevate`]);
//! 3. the knot union is inserted into every curve (the largest multiplicity of each knot over
//!    the curves, after elevation), by Boehm's insertion, which is exact up to rounding;
//! 4. if any curve is rational, the polynomial ones get unit weights (every curve then shares
//!    one weight layout; a rational curve's weights are made compatible by the same
//!    insertions and elevations in homogeneous coordinates).
//!
//! Two knots a hair apart stay two knots; a caller whose knots are one place rounded apart makes
//! them one first ([`one_knot_for_one_place`]). A case that cannot be done exactly is refused with
//! its cause: unclamped curves of different knots ([`NurbsError::Unclamped`]), a knot the
//! mapping rounds onto its neighbour ([`NurbsError::Multiplicity`]), an elevation past its
//! rounding bound ([`NurbsError::Unstable`]).

use std::borrow::Cow;

use crate::{CompatibleCurves, KnotVector, NurbsCurve, NurbsError, Result};

impl<const D: usize> CompatibleCurves<D> {
    /// The curves of `curves` made compatible: one knot vector (the knot union, at the
    /// highest degree) over the first curve's domain, curve `i` of the result the same
    /// geometry as `curves[i]` with its parameter mapped affinely onto that domain.
    ///
    /// The result is rational if any input is, with unit weights on the polynomial ones.
    /// Inputs that already share a knot vector come back unchanged, bit for bit.
    ///
    /// # Errors
    ///
    /// [`NurbsError::NoCurves`] for an empty slice; [`NurbsError::Unclamped`] when work is
    /// needed and a curve's end knots are not of multiplicity `degree + 1`;
    /// [`NurbsError::Unstable`] or [`NurbsError::Degree`] from the degree elevation; the
    /// knot vector's own errors if the mapping rounds two knots together.
    pub fn from_curves(curves: &[NurbsCurve<D>]) -> Result<Self> {
        let first = curves.first().ok_or(NurbsError::NoCurves)?;
        let (low, high) = (first.domain().min(), first.domain().max());
        let mut work: Vec<Cow<'_, NurbsCurve<D>>> = curves
            .iter()
            .map(|c| map_domain(c, low, high))
            .collect::<Result<_>>()?;
        let degree = work.iter().map(|c| c.degree()).max().unwrap_or(1);
        for c in &mut work {
            let times = degree - c.degree();
            if times > 0 {
                *c = Cow::Owned(c.elevate(times)?);
            }
        }
        let union = knot_union(&work);
        for c in &mut work {
            // Each knot of the union inserted in order where the curve has fewer copies.
            if union
                .iter()
                .any(|&(knot, multiplicity)| c.knot_vector().multiplicity(knot) < multiplicity)
            {
                *c = Cow::Owned(c.with_knots_raised(&union)?);
            }
        }
        assemble(&work)
    }
}

/// `curve` with its knots `a + (k - c) / (d - c) (b - a)` for its domain `[c, d]`, the end
/// knots exactly `a` and `b`; the curve itself when its domain is `[a, b]` already.
/// Where [`CompatibleCurves::from_curves`] takes the parameter `t` of a curve on the domain
/// `from` when it maps that curve onto the first curve's domain `onto`: the affine map, with
/// the ends exact and an interior parameter kept inside (its rounding must not carry it onto
/// or past an end). A curve already on `onto` keeps every parameter.
#[must_use]
pub fn mapped_parameter(t: f64, from: [f64; 2], onto: [f64; 2]) -> f64 {
    let ([c, d], [a, b]) = (from, onto);
    if (c, d) == (a, b) {
        t
    } else if t == c {
        a
    } else if t == d {
        b
    } else if c < t && t < d {
        (a + (t - c) / (d - c) * (b - a)).clamp(a, b)
    } else {
        a + (t - c) / (d - c) * (b - a)
    }
}

pub(crate) fn map_domain<const D: usize>(
    curve: &NurbsCurve<D>,
    a: f64,
    b: f64,
) -> Result<Cow<'_, NurbsCurve<D>>> {
    let (c, d) = (curve.domain().min(), curve.domain().max());
    if (c, d) == (a, b) {
        return Ok(Cow::Borrowed(curve));
    }
    let knots = curve
        .knots()
        .iter()
        .map(|&k| mapped_parameter(k, [c, d], [a, b]))
        .collect();
    let knots = KnotVector::new(curve.degree(), knots)?;
    let weights = curve.weights().map(<[f64]>::to_vec);
    Ok(Cow::Owned(NurbsCurve::new(
        knots,
        curve.points().to_vec(),
        weights,
    )?))
}

/// Gives the inner knots of different curves that are one place one value.
///
/// Curves made from one another have their joints at the same places, each rounded on its own.
/// [`CompatibleCurves::from_curves`] keeps two knots a rounding apart as two: between them a surface
/// blended over the curves would have a span of no length, its control points on one another,
/// where neither it nor its edges have a tangent that can be read.
///
/// Knots that follow one another at no more than `near`, in the curves' own parameter, are one
/// place, whichever order the curves are in. It takes the value of the knot held most often, of
/// those the least. The knots stay as they are where one curve has two of them, and where one would
/// move by more than a quarter of a span beside it. A curve whose knots move keeps its control
/// points, so a place on it moves along by about its speed times the move.
///
/// `pay` is asked for each walk before it is made, with the numbers it reads (none to poll only).
///
/// # Errors
///
/// What `pay` answers.
pub fn one_knot_for_one_place<const D: usize, E>(
    family: &mut [&mut NurbsCurve<D>],
    near: f64,
    pay: &mut impl FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<(), E> {
    struct Inner {
        at: f64,
        held: usize,
        curve: usize,
        /// The most it may move: a quarter of the shorter span beside it.
        reach: f64,
    }
    let Some((first, rest)) = family.split_first() else {
        return Ok(());
    };
    let mut alike = true;
    for s in rest {
        pay(s.knots().len())?;
        alike &= s.knots() == first.knots();
    }
    if alike {
        return Ok(());
    }
    let mut inner: Vec<Inner> = Vec::new();
    for (curve, s) in family.iter().enumerate() {
        pay(2 * s.knots().len())?;
        let breaks: Vec<(f64, usize)> = s.knot_vector().breakpoints().collect();
        inner.extend(breaks.windows(3).filter_map(|w| match *w {
            [(a, _), (at, held), (b, _)] => Some(Inner {
                at,
                held,
                curve,
                reach: 0.25 * (at - a).min(b - at),
            }),
            _ => None,
        }));
    }
    // sorted, then walked through
    pay(2 * inner.len())?;
    inner.sort_by(|a, b| a.at.total_cmp(&b.at).then(a.curve.cmp(&b.curve)));
    // for each curve its knots that move, rising: where from and where to
    let mut moves: Vec<Vec<(f64, f64)>> = vec![Vec::new(); family.len()];
    // the last place each curve has a knot at
    let mut seen = vec![None; family.len()];
    for (place, knots) in inner.chunk_by(|a, b| b.at - a.at <= near).enumerate() {
        pay(0)?;
        let most = knots.iter().map(|i| i.held).max().unwrap_or(0);
        let Some(to) = knots.iter().find(|i| i.held == most).map(|i| i.at) else {
            continue;
        };
        let mut one = true;
        for i in knots {
            one &= (i.at - to).abs() <= i.reach;
            if let Some(last) = seen.get_mut(i.curve) {
                one &= *last != Some(place);
                *last = Some(place);
            }
        }
        if !one {
            continue;
        }
        for i in knots.iter().filter(|i| i.at != to) {
            if let Some(of) = moves.get_mut(i.curve) {
                of.push((i.at, to));
            }
        }
    }
    for (s, moves) in family.iter_mut().zip(moves) {
        if moves.is_empty() {
            continue;
        }
        pay(2 * s.knots().len())?;
        let mut next = moves.iter().peekable();
        let mut knots = Vec::with_capacity(s.knots().len());
        for (t, held) in s.knot_vector().breakpoints() {
            let to = next.next_if(|m| m.0 == t).map_or(t, |m| m.1);
            knots.extend(core::iter::repeat_n(to, held));
        }
        // the knots keep their order and how often each is held, so this is a curve again
        let weights = s.weights().map(<[f64]>::to_vec);
        if let Ok(moved) = KnotVector::new(s.degree(), knots)
            .and_then(|kv| NurbsCurve::new(kv, s.points().to_vec(), weights))
        {
            **s = moved;
        }
    }
    Ok(())
}

/// The knots strictly inside the domain with the largest multiplicity any curve has, in
/// increasing order.
/// The values are compared by `==`, so `-0.0` and `0.0` are one knot.
fn knot_union<const D: usize>(curves: &[Cow<'_, NurbsCurve<D>>]) -> Vec<(f64, usize)> {
    let mut all: Vec<(f64, usize)> = Vec::new();
    for c in curves {
        let (a, b) = (c.domain().min(), c.domain().max());
        all.extend(
            c.knot_vector()
                .breakpoints()
                .filter(|&(k, _)| a < k && k < b),
        );
    }
    // `-0.0 + 0.0` is `0.0`: the two zeros are one knot, and the larger multiplicity comes first.
    // Between equal multiplicities `-0.0` comes first.
    all.sort_by(|x, y| {
        let by_value = (x.0 + 0.0).total_cmp(&(y.0 + 0.0));
        by_value.then(y.1.cmp(&x.1)).then(x.0.total_cmp(&y.0))
    });
    all.dedup_by(|later, kept| later.0 == kept.0);
    all
}

/// The curves, which must share one knot vector, as [`CompatibleCurves`].
fn assemble<const D: usize>(curves: &[Cow<'_, NurbsCurve<D>>]) -> Result<CompatibleCurves<D>> {
    let first = curves.first().ok_or(NurbsError::NoCurves)?;
    let knots = first.knot_vector();
    if curves.iter().any(|c| c.knot_vector() != knots) {
        // Unclamped curves with different knots: insertion cannot reach the ends.
        return if curves.iter().all(|c| c.knot_vector().is_clamped()) {
            Err(NurbsError::Defect {
                why: "compatible curves' knot vectors differ after the union",
            })
        } else {
            Err(NurbsError::Unclamped)
        };
    }
    let rational = curves.iter().any(|c| c.is_rational());
    let n = knots.point_count();
    let points: Vec<[f64; D]> = curves
        .iter()
        .flat_map(|c| c.points().iter().copied())
        .collect();
    let weights = rational.then(|| {
        curves
            .iter()
            .flat_map(|c| match c.weights() {
                Some(w) => w.to_vec(),
                None => vec![1.0; n],
            })
            .collect()
    });
    CompatibleCurves::new(knots.clone(), curves.len(), points, weights)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Approach;
    use scx_base::hash::Rng;
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    /// A random curve of the family, its knots mapped onto `[lo, hi]`.
    fn source(
        rng: &mut Rng,
        degree: usize,
        knots: Knots,
        w: Weights,
        lo: f64,
        hi: f64,
    ) -> Option<NurbsCurve<3>> {
        let spec = Spec {
            degree,
            count: degree + 4,
            knots,
        };
        let d = sample::curve::<3>(rng, spec, w);
        let (a, b) = (d.knots[degree], d.knots[d.knots.len() - 1 - degree]);
        let ks = d
            .knots
            .iter()
            .map(|&k| lo + (k - a) / (b - a) * (hi - lo))
            .collect();
        let kv = KnotVector::new(degree, ks).ok()?;
        NurbsCurve::new(kv, d.points, d.weights).ok()
    }

    fn families() -> Vec<Vec<NurbsCurve<3>>> {
        let mut rng = Rng::new(77);
        let mut out = Vec::new();
        let kinds = [
            Knots::Uniform,
            Knots::Random,
            Knots::Clustered,
            Knots::Multiple,
        ];
        for (i, &k1) in kinds.iter().enumerate() {
            for (j, &k2) in kinds.iter().enumerate() {
                for (p1, p2) in [(1, 3), (2, 2), (3, 5), (4, 1)] {
                    let w = |n: usize| match (i + j + n) % 3 {
                        0 => Weights::Unit,
                        _ => Weights::Moderate,
                    };
                    let family: Option<Vec<_>> = [
                        source(&mut rng, p1, k1, w(0), 0.0, 1.0),
                        source(&mut rng, p2, k2, w(1), -2.0, 5.5),
                        source(&mut rng, p1, k2, w(2), 3.0, 4.0),
                    ]
                    .into_iter()
                    .collect();
                    out.extend(family);
                }
            }
        }
        out
    }

    #[test]
    fn evaluate_as_their_sources() {
        let mut totals = (0, 0, 0, 0);
        let all = families();
        assert!(all.len() > 30, "{}", all.len());
        for family in all {
            let Ok(cc) = CompatibleCurves::from_curves(&family) else {
                panic!("sampled family refused");
            };
            let top = family.iter().map(NurbsCurve::degree).max().unwrap();
            assert_eq!(cc.degree(), top);
            let (a, b) = (family[0].domain().min(), family[0].domain().max());
            for (i, src) in family.iter().enumerate() {
                let c = cc.curve(i).unwrap();
                assert_eq!(c.knots(), cc.knot_vector().knots());
                assert_eq!(c.degree(), top);
                let (sa, sb) = (src.domain().min(), src.domain().max());
                for j in 0..1000 {
                    let t = (f64::from(j) + 0.5) / 1000.0;
                    let want = src.point(sa + t * (sb - sa), Approach::Above).unwrap();
                    let got = c.point(a + t * (b - a), Approach::Above).unwrap();
                    for k in 0..3 {
                        let tol = 1e-9 * (1.0 + want[k].abs());
                        assert!((got[k] - want[k]).abs() <= tol, "{got:?} {want:?}");
                    }
                }
                totals.0 += src.knots().len();
                totals.1 += src.points().len();
            }
            totals.2 += cc.knot_vector().knots().len() * cc.count();
            totals.3 += cc.points().len();
        }
        // Work counts, in then out (knots and control points, summed over curves).
        eprintln!(
            "CN1 counts: knots in {} out {}; points in {} out {}",
            totals.0, totals.2, totals.1, totals.3
        );
    }

    #[test]
    fn same_knots_come_back_unchanged() {
        let mut rng = Rng::new(5);
        let c = source(&mut rng, 3, Knots::Random, Weights::Moderate, 0.0, 1.0).unwrap();
        let cc = CompatibleCurves::from_curves(&[c.clone(), c.clone()]).unwrap();
        assert_eq!(cc.curve(0).unwrap(), c);
        assert_eq!(cc.curve(1).unwrap(), c);
    }

    #[test]
    fn near_knots_stay_two_and_mixed_weights_become_unit() {
        let line = |inner: f64, weights| {
            let kv = KnotVector::new(1, vec![0.0, 0.0, inner, 1.0, 1.0]).unwrap();
            NurbsCurve::new(
                kv,
                vec![[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
                weights,
            )
            .unwrap()
        };
        let a = line(0.5, None);
        let b = line(0.5 + 1e-12, Some(vec![1.0, 2.0, 1.0]));
        let cc = CompatibleCurves::from_curves(&[a.clone(), b]).unwrap();
        assert_eq!(cc.knot_vector().knots().len(), 6);
        assert!(cc.is_rational());
        let w = cc.weights().unwrap();
        assert!(
            w[..cc.knot_vector().point_count()]
                .iter()
                .all(|&x| x == 1.0)
        );
        // The input is untouched.
        assert_eq!(a, line(0.5, None));
    }

    /// Row PF7472: a knot is never moved to meet another curve's. Beside a span `g = 2^-19` wide,
    /// moving one by `2^-46` carries this curve 2.6e-5 mm past the line `x - y = l / 2` its first
    /// span touches from below: `x - y = 2 l s (1 - s)` at the share `s` of that span.
    #[test]
    fn a_curve_beside_another_with_a_hair_different_knot_stays_where_it_is() {
        let (l, g) = (20_000.0, 1.0 / 524_288.0);
        let curve = |k: f64| {
            let knots = vec![0.0, 0.0, 0.0, k, 2.0 * g, 2.0 * g, 1.0, 1.0, 1.0];
            let points = [
                [0., 0.],
                [1., 0.],
                [0., 1.],
                [-1., 1.],
                [-2., 1.],
                [-3., 1.],
            ]
            .map(|p| p.map(|x| x * l))
            .to_vec();
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap()
        };
        let (a, b) = (curve(g), curve(g - 1.0 / 70_368_744_177_664.0));
        let cc = CompatibleCurves::from_curves(&[a.clone(), b.clone()]).unwrap();
        for (i, src) in [a, b].iter().enumerate() {
            let c = cc.curve(i).unwrap();
            for t in [0.25 * g, 0.5 * g, g, 1.5 * g, 0.3] {
                let [got, want] = [&c, src].map(|c| c.point(t, Approach::Above).unwrap());
                assert!((0..2).all(|k| (got[k] - want[k]).abs() < 1e-9), "{i} {t}");
            }
        }
        let [x, y] = cc
            .curve(0)
            .unwrap()
            .point(0.5 * g, Approach::Above)
            .unwrap();
        assert!(x - y <= 0.5 * l + 1e-9, "{x} {y}");
    }

    /// `-0.0` and `0.0` are one knot, which gets the larger multiplicity of the two. A curve
    /// that is reversed has `-0.0` in place of `0.0`.
    #[test]
    fn a_zero_knot_of_either_sign_gets_the_largest_multiplicity() {
        let curve = |inner: &[f64], ys: &[f64]| {
            let knots = [&[-1.0; 3], inner, &[1.0; 3]].concat();
            let points = (0_u8..).zip(ys).map(|(x, &y)| [f64::from(x), y]).collect();
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap()
        };
        let twice = curve(&[0.0, 0.0], &[0.0, 1.0, 2.0, 1.0, 0.0]);
        let once = curve(&[0.0], &[0.0, 1.0, 1.0, 0.0]).reversed();
        let none = curve(&[], &[0.0, 1.0, 0.0]);
        assert!(once.knots()[3].is_sign_negative());
        for family in [
            vec![&twice, &once],
            vec![&once, &twice],
            vec![&none, &once, &twice],
            vec![&twice, &none, &once],
            vec![&once, &twice, &none],
        ] {
            let family: Vec<_> = family.into_iter().cloned().collect();
            let cc = CompatibleCurves::from_curves(&family).unwrap();
            assert_eq!(
                cc.knot_vector().knots(),
                [-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0]
            );
            for (i, src) in family.iter().enumerate() {
                let c = cc.curve(i).unwrap();
                for t in [-1.0, -0.5, -0.0, 0.0, 0.25, 1.0] {
                    let [got, want] = [&c, src].map(|c| c.point(t, Approach::Above).unwrap());
                    assert!((0..2).all(|k| (got[k] - want[k]).abs() < 1e-15), "{i} {t}");
                }
            }
        }
    }

    /// Where the zeros of both signs have one multiplicity, the knot that is inserted is `-0.0`,
    /// in each order of the curves.
    #[test]
    fn zero_knots_of_one_multiplicity_insert_the_negative_zero() {
        let line = |inner: &[f64]| {
            let knots = [&[-1.0; 2], inner, &[1.0; 2]].concat();
            let points = (0_u8..)
                .take(inner.len() + 2)
                .map(|x| [f64::from(x)])
                .collect();
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
        };
        let (none, plus, minus) = (line(&[]), line(&[0.0]), line(&[-0.0]));
        for family in [
            [none.clone(), plus.clone(), minus.clone()],
            [none, minus, plus],
        ] {
            let cc = CompatibleCurves::from_curves(&family).unwrap();
            assert_eq!(cc.knot_vector().knots()[2].to_bits(), (-0.0_f64).to_bits());
        }
    }

    #[test]
    fn refusals() {
        assert_eq!(
            CompatibleCurves::<3>::from_curves(&[]),
            Err(NurbsError::NoCurves)
        );
        let free = |inner: f64| {
            let kv = KnotVector::new(1, vec![0.0, 1.0, inner, 3.0]).unwrap();
            NurbsCurve::new(kv, vec![[0.0; 3], [1.0; 3]], None).unwrap()
        };
        assert_eq!(
            CompatibleCurves::from_curves(&[free(2.0), free(2.5)]),
            Err(NurbsError::Unclamped)
        );
    }
}
