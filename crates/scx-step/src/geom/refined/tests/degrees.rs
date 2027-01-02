// Written for solidcorex. Apache-2.0.
//! #939: every degree, another one in u than in v, the domain inside the knots, and the five kinds.
//! The truth is the sum of the file's own products, by the definition of the functions.

use super::*;

/// The function with the knots `k`, each as often as it has it, and its slope, by the recurrence of
/// the definition. At a knot it is the piece above it, and at the last one that below.
pub(super) fn function_at(k: &[f64], x: f64) -> [f64; 2] {
    let over = |a: f64, b: f64| if b == 0.0 { 0.0 } else { a / b };
    let n = k.len();
    // The functions of one degree after the other on the knots, up to the one below the last.
    let last = k.iter().rposition(|&a| a < k[n - 1]).unwrap();
    let ends = x == 1.0 && k[n - 1] == 1.0;
    let mut of: Vec<f64> = (0..n - 1)
        .map(|i| f64::from((k[i] <= x && x < k[i + 1]) || (ends && i == last)))
        .collect();
    let mut slope = 0.0;
    for p in 1..n - 1 {
        if p == n - 2 {
            slope = p as f64 * (over(of[0], k[p] - k[0]) - over(of[1], k[p + 1] - k[1]));
        }
        for i in 0..n - 1 - p {
            of[i] = over((x - k[i]) * of[i], k[i + p] - k[i])
                + over((k[i + p + 1] - x) * of[i + 1], k[i + p + 1] - k[i + 1]);
        }
    }
    [of[0], slope]
}

/// One product: its functions by their knots, its point, scale factor and weight.
#[derive(Clone, Debug)]
struct Term {
    of: [Vec<f64>; 2],
    point: P3,
    scale: f64,
    weight: f64,
}

impl Term {
    /// The two terms that are this one, by inserting `t` along `axis`. The factors are exact for the
    /// knots of these tests.
    fn split(&self, axis: usize, t: f64) -> [Self; 2] {
        let k = &self.of[axis];
        let n = k.len();
        let low = ((t - k[0]) / (k[n - 2] - k[0])).min(1.0);
        let high = ((k[n - 1] - t) / (k[n - 1] - k[1])).min(1.0);
        let mut all = k.clone();
        all.push(t);
        all.sort_by(f64::total_cmp);
        [(low, 0..n), (high, 1..n + 1)].map(|(factor, part)| {
            let mut out = self.clone();
            out.of[axis] = all[part].to_vec();
            out.scale *= factor;
            out
        })
    }
}

/// A patch of the degrees `[p, q]` on the unit square with a refined corner: the first function is
/// split at 1/2 both ways, and what of it is below that once more at 1/4. The corner's own point
/// is lifted. The weights are none, sevenths of `scale` or no fractions of two.
fn corner(degrees: [usize; 2], scale: f64) -> Vec<Term> {
    let [p, q] = degrees;
    let bernstein = |degree: usize, i: usize| {
        let mut k = vec![0.0; degree + 1 - i];
        k.resize(degree + 2, 1.0);
        k
    };
    let mut terms = Vec::new();
    for i in 0..=p {
        for j in 0..=q {
            let (x, y) = (i as f64 / p as f64, j as f64 / q as f64);
            let weight = if scale == 0.0 {
                1.0
            } else {
                scale * (1.0 + 0.7 * x + 0.3 * y * y)
            };
            terms.push(Term {
                of: [bernstein(p, i), bernstein(q, j)],
                point: [10.0 * x + y, 8.0 * y - x * y, 3.0 * x * (1.0 - y) + y * y],
                scale: 1.0,
                weight,
            });
        }
    }
    for t in [0.5, 0.25] {
        for axis in [0, 1] {
            let first = terms.remove(0);
            for (i, term) in first.split(axis, t).into_iter().enumerate() {
                terms.insert(i, term);
            }
        }
    }
    terms[0].point[2] += 2.0;
    terms
}

/// The records of `terms` as the surface `#920`.
fn records(terms: &[Term], knots: [&[f64]; 2], domain: [[f64; 2]; 2], kind: &str) -> String {
    let real = |x: &[f64]| {
        let all: Vec<_> = x.iter().map(|x| format!("{x:?}")).collect();
        all.join(",")
    };
    let rational = terms.iter().any(|t| t.weight != 1.0);
    let (mut data, mut lists) = (String::new(), [String::new(), String::new(), String::new()]);
    for (n, t) in terms.iter().enumerate() {
        for axis in [0, 1] {
            let id = 2000 * (axis + 1) + n;
            let runs: Vec<(usize, usize)> = knots[axis]
                .iter()
                .enumerate()
                .map(|(i, x)| (i + 1, t.of[axis].iter().filter(|k| *k == x).count()))
                .filter(|&(_, m)| m > 0)
                .collect();
            let list = |of: fn(&(usize, usize)) -> usize| {
                runs.iter()
                    .map(|r| of(r).to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let (ids, mult) = (list(|r| r.0), list(|r| r.1));
            let degree = t.of[axis].len() - 2;
            writeln!(data, "#{id}=LOCAL_B_SPLINE('',{degree},({ids}),({mult}));").unwrap();
            write!(lists[axis], "{}#{id}", if n == 0 { "" } else { "," }).unwrap();
        }
        writeln!(
            data,
            "#{}=CARTESIAN_POINT('',({}));",
            6000 + n,
            real(&t.point)
        )
        .unwrap();
        write!(lists[2], "{}#{}", if n == 0 { "" } else { "," }, 6000 + n).unwrap();
    }
    let [us, vs, points] = lists;
    let of = |get: fn(&Term) -> f64| real(&terms.iter().map(get).collect::<Vec<_>>());
    let (name, weights) = if rational {
        (RATIONAL, format!(",({})", of(|t| t.weight)))
    } else {
        (LOCAL, String::new())
    };
    format!(
        "{data}#920={name}('',({us}),({vs}),({}),({}),({points}),({}),.NOT_TESTED.,.{kind}.,
.F.,.F.,.F.,(({}),({})){weights});",
        real(knots[0]),
        real(knots[1]),
        of(|t| t.scale),
        real(&domain[0]),
        real(&domain[1]),
    )
}

/// The patch the reader makes of `data`, and how far its rounding may have moved it.
fn made(data: &str, tol: f64) -> std::result::Result<(BSplineSurface, f64), BuildError> {
    let ex = file(data, 3);
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(tol)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::unlimited(),
        stop: &Stop::new(),
    };
    let mut reader = Reader::new(&ex, Units::default());
    let (s, note) = on_face(&ex, &mut reader, 42, 920, &mut rec)?;
    let (Surface::BSpline(b), Some(Note::LocalRefinementLost { moved, grid, .. })) = (&*s, note)
    else {
        panic!()
    };
    assert_eq!(grid, [b.points.len(), b.points[0].len()]);
    Ok(((**b).clone(), moved))
}

/// Points and slopes of the patch are those of the sum of the products.
fn compare(b: &BSplineSurface, terms: &[Term], domain: [[f64; 2]; 2], what: &str) {
    let n = super::super::super::nurbs(b).unwrap();
    for i in 0..=13 {
        for j in 0..=11 {
            let at = |[a, b]: [f64; 2], t: f64| a + (b - a) * t;
            let (u, v) = (
                at(domain[0], f64::from(i) / 13.0),
                at(domain[1], f64::from(j) / 11.0),
            );
            let mut sums = [[0.0; 4]; 3];
            for t in terms {
                let ([f, df], [g, dg]) = (function_at(&t.of[0], u), function_at(&t.of[1], v));
                for (sum, c) in sums.iter_mut().zip([f * g, df * g, f * dg]) {
                    for (to, x) in sum
                        .iter_mut()
                        .zip([t.point[0], t.point[1], t.point[2], 1.0])
                    {
                        *to += c * t.scale * t.weight * x;
                    }
                }
            }
            let [s, su, sv] = sums;
            let p = [0, 1, 2].map(|k| s[k] / s[3]);
            let slope = |d: [f64; 4]| [0, 1, 2].map(|k| (d[k] - p[k] * d[3]) / s[3]);
            let jet = n.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
            for ((k, l), want) in [((0, 0), p), ((1, 0), slope(su)), ((0, 1), slope(sv))] {
                for (a, b) in jet.get(k, l).unwrap().iter().zip(want) {
                    let near = 1e-10 * (1.0 + b.abs());
                    assert!((a - b).abs() < near, "{what} at {u} {v}: {a} for {b}");
                }
            }
        }
    }
}

const QUARTERS: [f64; 4] = [0.0, 0.25, 0.5, 1.0];
const UNIT: [[f64; 2]; 2] = [[0.0, 1.0]; 2];

#[test]
fn every_degree_and_another_one_the_other_way() {
    for degrees in [
        [1, 2],
        [2, 1],
        [2, 3],
        [3, 1],
        [4, 4],
        [5, 2],
        [7, 5],
        [12, 1],
        [1, 31],
    ] {
        for scale in [0.0, 1.0, 3.0] {
            let what = format!("{degrees:?} by {scale}");
            let terms = corner(degrees, scale);
            let data = records(&terms, [&QUARTERS; 2], UNIT, "HIERARCHICAL_B_SPLINE");
            let (b, moved) = made(&data, 1e-9).unwrap_or_else(|why| panic!("{what}: {why}"));
            assert_eq!([b.u_degree, b.v_degree], degrees);
            let ends = |p: usize| vec![p + 1, 1, 1, p + 1];
            assert_eq!(b.u_multiplicities, ends(degrees[0]));
            assert_eq!(b.v_multiplicities, ends(degrees[1]));
            assert_eq!(
                (&b.u_knots[..], &b.v_knots[..]),
                (&QUARTERS[..], &QUARTERS[..])
            );
            assert_eq!(b.weights.is_some(), scale != 0.0);
            assert!(moved < 1e-12, "{what}: {moved:e}");
            compare(&b, &terms, UNIT, &what);
        }
    }
    // One more than an ordinary spline can have.
    let terms = corner([1, 32], 0.0);
    let data = records(&terms, [&QUARTERS; 2], UNIT, "HIERARCHICAL_B_SPLINE");
    assert!(matches!(
        made(&data, 1e-9),
        Err(BuildError::LocalSpline {
            face: 42,
            surface: 920,
            cause: Fault::Unsupported,
            ..
        })
    ));
}

/// The kinds have the same attributes, and what they say is read by the same rule: also that the
/// functions add up to one.
#[test]
fn the_five_kinds_are_read_alike() {
    let terms = corner([3, 2], 1.0);
    let read = |kind: &str| made(&records(&terms, [&QUARTERS; 2], UNIT, kind), 1e-9).unwrap();
    let first = read("LR_B_SPLINE");
    let mut torn = terms.clone();
    torn[1].scale *= 0.5;
    for kind in KINDS {
        assert_eq!(read(kind), first, "{kind}");
        let data = records(&torn, [&QUARTERS; 2], UNIT, kind);
        assert!(matches!(made(&data, 1e-9), Err(BuildError::LocalSpline {
            form, cause: Fault::Scaling, ..
        }) if form == kind));
    }
}

/// As an ordinary spline that is not clamped: the functions run over the ends of the domain, and only
/// inside it do they add up to one. The patch is given on the domain, clamped at its ends, which need
/// not be knots.
#[test]
fn the_domain_can_be_inside_the_knots() {
    let knots: Vec<f64> = (0..10).map(f64::from).collect();
    let mut terms = Vec::new();
    for i in 0..7 {
        for j in 0..6 {
            let (x, y) = (i as f64, j as f64);
            terms.push(Term {
                of: [knots[i..i + 4].to_vec(), knots[j..j + 5].to_vec()],
                point: [x, y + 0.1 * x * x, x * y / 7.0],
                scale: 1.0,
                weight: 1.0 + 0.5 * ((i + j) % 3) as f64,
            });
        }
    }
    // One of them cut in half at a knot of its own: sevenths and halves are not needed.
    let fine = terms.remove(17).split(0, 3.5);
    let mut with_half = knots.clone();
    with_half.push(3.5);
    with_half.sort_by(f64::total_cmp);
    terms.extend(fine);
    for (domain, mult) in [
        ([[2.0, 7.0], [3.0, 6.0]], Some(vec![3, 1, 1, 1, 1, 1, 3])),
        ([[2.25, 6.5], [3.5, 5.0]], None),
    ] {
        let data = records(&terms, [&with_half, &knots], domain, "LR_B_SPLINE");
        let (b, _) = made(&data, 1e-9).unwrap();
        assert_eq!([b.u_knots[0], *b.u_knots.last().unwrap()], domain[0]);
        assert_eq!([b.v_knots[0], *b.v_knots.last().unwrap()], domain[1]);
        if let Some(mult) = mult {
            assert_eq!(b.u_multiplicities, mult);
        }
        compare(&b, &terms, domain, &format!("{domain:?}"));
    }
    for (domain, why) in [
        // Past where all functions of a point are there.
        ([[1.0, 7.0], [3.0, 6.0]], Fault::Scaling),
        // Past the knots.
        ([[2.0, 9.5], [3.0, 6.0]], Fault::Support),
        ([[2.0, 2.0], [3.0, 6.0]], Fault::Support),
        ([[7.0, 2.0], [3.0, 6.0]], Fault::Support),
    ] {
        let data = records(&terms, [&with_half, &knots], domain, "LR_B_SPLINE");
        assert!(
            matches!(made(&data, 1e-9), Err(BuildError::LocalSpline { cause, .. }) if cause == why),
            "{domain:?}"
        );
    }
}

/// A weight that no number is, is rounded, and what that moves the patch is in the bound: there is
/// none it is refused for, but for a tolerance of nothing.
#[test]
fn a_rounded_weight_is_in_the_bound() {
    let mut terms = corner([2, 2], 1.0);
    for (i, t) in terms.iter_mut().enumerate() {
        t.weight = [std::f64::consts::FRAC_1_SQRT_2, 1.0, 1.0 / 3.0][i % 3];
    }
    let data = records(&terms, [&QUARTERS; 2], UNIT, "LR_B_SPLINE");
    let (b, moved) = made(&data, 1e-9).unwrap();
    assert!(0.0 < moved && moved < 1e-13, "{moved:e}");
    compare(&b, &terms, UNIT, "rounded");
    assert!(matches!(
        made(&data, 0.0),
        Err(BuildError::LocalSpline {
            cause: Fault::Rounding,
            ..
        })
    ));

    // The bound itself, with weights off by far more than rounding.
    for off in [1e-2, 1e-4] {
        let mut other = b.clone();
        for (i, w) in other.weights.iter_mut().flatten().flatten().enumerate() {
            *w *= if i % 2 == 0 { 1.0 + off } else { 1.0 - off };
        }
        let change = Change {
            points: 0.0,
            weights: off,
        };
        let most = change.bound(&b.points).unwrap();
        let [n, m] = [&b, &other].map(|b| super::super::super::nurbs(b).unwrap());
        let mut far = 0.0_f64;
        for i in 0..=20 {
            for j in 0..=20 {
                let (u, v) = (f64::from(i) / 20.0, f64::from(j) / 20.0);
                let [p, q] = [at(&n, u, v), at(&m, u, v)].map(Point3::from_array);
                far = far.max(p.distance(q));
            }
        }
        assert!(far <= most && far > most / 50.0, "{far:e} of {most:e}");
    }
    let change = Change {
        points: 0.0,
        weights: 0.5,
    };
    assert_eq!(change.bound(&b.points), Err(Fault::Rounding));
}

/// The many steps of a high degree are paid for beyond the one unit of each pair, and asked for the
/// stop.
#[test]
fn a_high_degree_is_paid_for() {
    let used = |degrees: [usize; 2], limit: u64| {
        let terms = corner(degrees, 0.0);
        let ex = file(&records(&terms, [&QUARTERS; 2], UNIT, "LR_B_SPLINE"), 3);
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut Budget::new(limit),
            stop: &Stop::new(),
        };
        let mut reader = Reader::new(&ex, Units::default());
        let done = on_face(&ex, &mut reader, 42, 920, &mut rec).map(|_| ());
        let pairs = terms.len() * (degrees[0] + 3) * (degrees[1] + 3);
        (rec.budget.used(), pairs as u64, done)
    };
    let (low, pairs, _) = used([3, 3], u64::MAX);
    assert_eq!(low, pairs);
    let (high, pairs, _) = used([20, 1], u64::MAX);
    assert!(high > 2 * pairs, "{high} for {pairs}");
    let (_, _, done) = used([20, 1], pairs);
    assert!(matches!(done, Err(BuildError::Exhausted(_))));
}
