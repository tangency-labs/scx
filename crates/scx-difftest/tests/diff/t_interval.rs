// Written for solidcorex. Apache-2.0.
//! `interval.rs`, the ring part of `tay.rs` (`ring`), `taylor_model.rs`, `series.rs` and
//! `interval_vector.rs` (the last against the pin's own bodies over its `Ivl`, the module
//! being `pub(crate)` there). Intervals are drawn as `[lo, hi]` pairs from the edge pool,
//! so reversed, NaN, infinite, subnormal and overflowing ends all occur.

use crate::diff;
use crate::harness::{
    Applies, Bits, Item, Law, List, Out, PinDefect, RecBetter, Tol, Verdict, want,
};
use crate::holds;
use std::collections::BTreeSet;
use std::fmt::Debug;

type I = [f64; 2];
type Iv = scx_num::interval::Ivl;

/// `got` is `want`, to the bit (a NaN is a NaN).
fn is<T: Debug>(got: &T, want: &T) -> Result<(), String> {
    let (g, w) = (format!("{got:?}"), format!("{want:?}"));
    if g == w {
        Ok(())
    } else {
        Err(format!("got {g}, the definition gives {w}"))
    }
}
fn ends(i: Iv) -> [f64; 2] {
    [i.lo, i.hi]
}
const WHOLE: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
/// How far `x` is moved outward: twice the rounding error of an operation that gave it,
/// `|x| 2.3e-16 + 1e-300`.
fn widening(x: f64) -> f64 {
    x.abs() * 2.3e-16 + 1.0e-300
}
/// The ends `[a - widening, b + widening]`, the whole line for a NaN end. An end past the largest
/// double, which no widening moves back, is that double: a lower end `inf`, an upper end `-inf`.
fn widened(a: f64, b: f64) -> [f64; 2] {
    if a.is_nan() || b.is_nan() {
        return WHOLE;
    }
    [
        if a == f64::INFINITY {
            f64::MAX
        } else {
            a - widening(a)
        },
        if b == f64::NEG_INFINITY {
            f64::MIN
        } else {
            b + widening(b)
        },
    ]
}
/// `sm_sqrt`: 0 at or below 0.
fn sqrt0(x: f64) -> f64 {
    if x <= 0.0 { 0.0 } else { x.sqrt() }
}
#[allow(clippy::type_complexity)]
fn i_rounding_law() -> Law<(f64,), (f64, f64)> {
    Law::new(
        "x moved down and up by |x| 2.3e-16 + 1e-300",
        |&(x,), got| is(got, &(x - widening(x), x + widening(x))),
    )
}
#[allow(clippy::type_complexity)]
fn i_build_law() -> Law<(f64, f64), (Iv, Iv, Iv, Iv, Iv)> {
    Law::new(
        "the ends as given, widened, the point, and a step outward",
        |&(a, b), got| {
            let ulp = if a.is_finite() && b.is_finite() && a <= b {
                [a.next_down(), b.next_up()]
            } else {
                WHOLE
            };
            is(
                &(
                    ends(got.0),
                    ends(got.1),
                    ends(got.2),
                    ends(got.3),
                    ends(got.4),
                ),
                &([a, b], WHOLE, widened(a, b), [a, a], ulp),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn i_queries_law() -> Law<(I,), (bool, Iv, f64, f64, f64, bool)> {
    Law::new("each query by its definition", |&(a,), got| {
        let (lo, hi) = (a[0], a[1]);
        let sqrt = if hi >= 0.0 {
            // `cmax(lo, 0)` keeps a NaN `lo`
            let l = if lo < 0.0 { 0.0 } else { lo };
            widened(sqrt0(l), sqrt0(hi))
        } else {
            WHOLE
        };
        let (al, ah) = (lo.abs(), hi.abs());
        let mig = if lo > 0.0 {
            lo
        } else if hi < 0.0 {
            -hi
        } else {
            0.0
        };
        is(
            &(got.0, ends(got.1), got.2, got.3, got.4, got.5),
            &(
                lo > 0.0,
                sqrt,
                if al < ah { ah } else { al },
                mig,
                0.5 * (lo + hi),
                lo.is_finite() && hi.is_finite() && lo <= hi,
            ),
        )
    })
}
#[allow(clippy::type_complexity)]
fn i_hull_law() -> Law<(I, I), Iv> {
    Law::new(
        "the lower of the lower ends and the upper of the upper ends",
        |&(a, b), got| {
            let lo = if b[0] < a[0] { b[0] } else { a[0] };
            let hi = if a[1] < b[1] { b[1] } else { a[1] };
            is(&ends(*got), &[lo, hi])
        },
    )
}

/// Three intervals from six numbers.
fn six(a: [f64; 6]) -> [I; 3] {
    [[a[0], a[1]], [a[2], a[3]], [a[4], a[5]]]
}

// --- past the largest double
/// Why an answer may differ from solidcore's where a result's near end is past the largest double.
const PAST_LARGEST: &str = "a result past the largest double has that double as its near end, where the pin \
                                widens it to inf - inf, a NaN, and goes on with that";

/// Whether scx's interval `x` is right where the pin has `p`. Either each end is the pin's, but for the
/// largest double where the pin has a NaN (ends out of order stay so, as their operands were); or `x` is
/// in order, with no NaN, and no wider than `p` on a side where that has a number.
///
/// A nearer end is right because the operations enclose: each result holds the exact one
/// (`truth_interval_tv4.rs`), from operands that hold theirs, whatever the pin made of its NaN.
fn encloses_no_wider(x: [f64; 2], p: [f64; 2]) -> bool {
    let near = |a: f64, b: f64| Tol::DEFAULT.floats_agree(a, b);
    let end = |k: usize, most: f64| near(x[k], p[k]) || (p[k].is_nan() && x[k] == most);
    let replaced = end(0, f64::MAX) && end(1, f64::MIN);
    // a lower end of inf leaves out the numbers past the largest double, so it bounds no better than that
    let (least, most) = (p[0].min(f64::MAX), p[1].max(f64::MIN));
    replaced
        || (x[0] <= x[1]
            && (p[0].is_nan() || x[0] >= least || near(x[0], least))
            && (p[1].is_nan() || x[1] <= most || near(x[1], most)))
}

/// scx's answer `x` against the pin's `pin`, where they may differ only by [`PAST_LARGEST`]. Floats that follow one
/// another are the ends of intervals, two and two.
fn past_largest(x: &Out, pin: &Out) -> Result<(), String> {
    if x.text != pin.text || x.bits.len() != pin.bits.len() {
        return Err("more than the ends of intervals differ".to_owned());
    }
    let mut at = 0;
    while let (Some(&a), Some(&b)) = (x.bits.get(at), pin.bits.get(at)) {
        let float = |i: Option<&Item>| match i {
            Some(Item::F(v)) => Some(f64::from_bits(*v)),
            _ => None,
        };
        let ends = |o: &Out| Some([float(o.bits.get(at))?, float(o.bits.get(at + 1))?]);
        let Some((xs, ps)) = ends(x).zip(ends(pin)) else {
            if a != b {
                return Err(format!("{a:?} is not the pin's {b:?}"));
            }
            at += 1;
            continue;
        };
        let agree = (0..2).all(|k| Tol::DEFAULT.floats_agree(xs[k], ps[k]));
        if !agree && !encloses_no_wider(xs, ps) {
            return Err(format!("{xs:?} where the pin has {ps:?}"));
        }
        at += 2;
    }
    Ok(())
}

/// [`past_largest`] as a recorded test's judge.
fn larger<A, RX: Bits>() -> RecBetter<A, RX> {
    RecBetter {
        reason: PAST_LARGEST,
        check: |_, x, pin| past_largest(&want(x), pin).map(|()| Verdict::Labelled(PAST_LARGEST)),
    }
}

/// scx's own answers where the record keeps the pin's as a hash only, each with its input as one
/// hash ([`own`]), sorted.
const OWN: &str = include_str!("t_interval_own.txt");

/// scx's answer `x` to `c` is the one that was reviewed, to the bit: its hash is in [`OWN`]. And it has a
/// NaN only where an operand of `c` has one.
///
/// After a change that is meant to move these answers, and was checked, the list is made again from the
/// lines that start with `own ` which the failing tests print under `--no-capture`.
/// The list first and the record after it: where a judge refuses an answer, the recorder keeps the pin's
/// in full.
pub fn own<A: Debug>(c: &A, x: &Out) -> Result<(), String> {
    static LIST: std::sync::LazyLock<BTreeSet<u64>> = std::sync::LazyLock::new(|| {
        OWN.lines()
            .map(|l| u64::from_str_radix(l, 16).unwrap())
            .collect()
    });
    let nan = |v: u64| f64::from_bits(v).is_nan();
    let given = format!("{c:?}");
    if !given.contains("NaN") && x.bits.iter().any(|i| matches!(i, Item::F(v) if nan(*v))) {
        return Err("a NaN from operands with none".to_owned());
    }
    let mut words: Vec<u64> = given.bytes().chain(x.text.bytes()).map(u64::from).collect();
    for i in &x.bits {
        words.extend(match *i {
            Item::F(v) if nan(v) => [2, 0],
            Item::F(v) => [0, v],
            Item::I(v) => [1, v],
        });
    }
    let hash = scx_base::hash::mix(&words);
    if LIST.contains(&hash) {
        return Ok(());
    }
    println!("own {hash:016x}");
    Err("not scx's answer as it was reviewed (t_interval_own.txt)".to_owned())
}

/// The judge of answers made of many intervals, of which the record keeps the pin's as a hash: scx's own,
/// to the bit ([`own`]). The tests of the operations they are made of, [`larger`]'s, hold the ends.
/// A Taylor model's reciprocal and root there are other expansions than the pin's;
/// `scx_num::taylor_model`'s tests hold them to the exact values.
fn larger_many<A: Debug, RX: Bits>() -> PinDefect<A, RX> {
    PinDefect {
        reason: PAST_LARGEST,
        applies: Applies::Disagreeing,
        check: |c, x| own(c, &want(x)),
    }
}

/// [`larger_many`], where a model's range can be out of order as well, as its operand was.
fn larger_or_no_interval<A: Debug, RX: Bits>() -> PinDefect<A, RX> {
    PinDefect {
        reason: "a result past the largest double has that double as its near end, where the pin has a \
                 NaN; and trig of a range out of order, which is no interval, is the whole line",
        ..larger_many()
    }
}

// --- interval
holds!(i_rounding, i_rounding_law, |x: f64| (
    m::interval::round_down(x),
    m::interval::round_up(x)
));
holds!(i_build, i_build_law, |a: f64, b: f64| (
    m::interval::Ivl::new(a, b),
    m::interval::Ivl::whole(),
    m::interval::Ivl::checked(a, b),
    m::interval::Ivl::from(a),
    m::interval::Ivl::outward_ulp(a, b)
));
holds!(i_queries, i_queries_law, |a: I| {
    let x = m::iv(a);
    (
        x.is_positive(),
        x.sqrt(),
        x.mag(),
        x.mig(),
        x.mid(),
        x.is_finite(),
    )
});
holds!(i_hull, i_hull_law, |a: I, b: I| m::iv(a).hull(m::iv(b)));
diff!(i_operators, recorded, better = larger, |a: I, b: I| {
    let (x, y) = (m::iv(a), m::iv(b));
    (x + y, x - y, x * y, x / y)
});
diff!(i_ulp, recorded, |a: I, b: I| {
    let (x, y) = (m::iv(a), m::iv(b));
    (x.add_ulp(y), x.sub_ulp(y), x.mul_ulp(y), x.div_ulp(y))
});

// --- ring (solidcore's `tay`)
diff!(r_f64, recorded, |x: f64| {
    use m::ring::{Ring, TayScalar};
    (
        <f64 as Ring>::lift(x),
        x.sqrt_s(),
        x.acos_s(),
        x.sin_cos_s(),
        m::ring::acos_clamped(x),
    )
});
diff!(r_ivl, recorded, better = larger, |a: I| {
    use m::ring::{Ring, TayScalar};
    let x = m::iv(a);
    (
        <m::interval::Ivl as Ring>::lift(a[0]),
        x.sqrt_s(),
        x.acos_s(),
        x.sin_cos_s(),
    )
});
// arc cosine and sine/cosine where they are defined, off the edge pool
diff!(r_ivl_inside, recorded, |a: f64, b: f64| {
    use m::ring::TayScalar;
    let (p, q) = (
        (scx_num::fmath::sin(a) + 1.0) / 2.0,
        (scx_num::fmath::sin(b) + 1.0) / 2.0,
    );
    let y = m::interval::Ivl::new(2.0 * p.min(q) - 1.0, 2.0 * p.max(q) - 1.0);
    let t = m::interval::Ivl::new(
        p.min(q) * core::f64::consts::FRAC_PI_2,
        p.max(q) * core::f64::consts::FRAC_PI_2,
    );
    (y.acos_s(), t.sin_cos_s())
});
diff!(
    r_wide,
    recorded,
    pin_defect = crate::pin_defects::r_wide,
    |a: f64, b: f64| m::ring::wide(a, b)
);

// --- taylor_model
diff!(t_consts, recorded, || (
    m::taylor_model::TM_DEG,
    m::taylor_model::TM_MAX
));
diff!(t_build, recorded, pin_defect = larger_many, |c: List<I>,
                                                    r: I,
                                                    p: List<
    f64,
>| {
    use m::taylor_model::Tm;
    let t = m::tm(&c, r);
    (
        (
            Tm::constant(m::iv(r)),
            Tm::whole(),
            t,
            Tm::from_points(&p.0),
        ),
        t.mid_poly(),
        t.with_rem(m::iv(r)),
        t.scale(m::iv(r)),
        t.add_ivl(m::iv(r)),
    )
});
diff!(
    t_ranges,
    recorded,
    better = larger,
    |c: List<I>, r: I, x: f64| {
        let t = m::tm(&c, r);
        (
            t.poly_range(),
            t.range(),
            t.at(x),
            t.at(scx_num::fmath::sin(x)),
        )
    }
);
diff!(
    t_arith,
    recorded,
    pin_defect = larger_many,
    |c: List<I>, d: List<I>, r: I| {
        let (a, b) = (m::tm(&c, r), m::tm(&d, [0.0, 0.0]));
        (a + b, a - b, a * b, a / b, a.recip(), a.sqrt_tm())
    }
);
// models of functions bounded away from 0, where the reciprocal and the root are made
diff!(
    t_positive,
    recorded,
    better = larger,
    |p: List<f64>, q: List<f64>, r: I| {
        let lift = |v: &List<f64>| {
            let mut c: Vec<f64> = v.0.iter().map(|&x| scx_num::fmath::sin(x)).collect();
            let rest: f64 = c.iter().skip(1).map(|x| x.abs()).sum();
            if let Some(c0) = c.first_mut() {
                *c0 = rest + 1.0 + c0.abs();
            }
            m::taylor_model::Tm::from_points(&c)
        };
        let (a, b) = (
            lift(&p),
            lift(&q).with_rem(m::iv([
                scx_num::fmath::sin(r[0]) * 0.1,
                scx_num::fmath::sin(r[0]).abs() * 0.1,
            ])),
        );
        (
            a.recip(),
            a.sqrt_tm(),
            b.recip(),
            b.sqrt_tm(),
            a / b,
            (a * b).sqrt_tm(),
        )
    }
);
diff!(
    t_scalar_traits,
    recorded,
    pin_defect = larger_or_no_interval,
    |c: List<I>, r: I, x: f64| {
        use m::ring::{Ring, TayScalar};
        use m::series::GnScalar;
        use m::taylor_model::Tm;
        let t = m::tm(&c, r);
        (
            (<Tm as Ring>::lift(x), t.sqrt_s(), t.acos_s(), t.sin_cos_s()),
            <Tm as GnScalar>::of(x),
            GnScalar::is_positive(t),
            GnScalar::sqrt(t),
            <Tm as GnScalar>::JOINT_OFFSET,
        )
    }
);

// --- series
diff!(s_consts, recorded, || (
    m::series::MAX_S,
    m::series::MAX_E,
    m::series::TAYLOR,
    m::series::MAX_K,
    m::series::STORE_E,
    m::sv3(0.0, 0.0, 0.0)
));
diff!(s_trunc, recorded, |s: usize,
                          e: usize,
                          d: usize,
                          p: usize| {
    use m::series::Trunc;
    let tr = Trunc::new(s, e);
    let ok = tr.as_ref().ok().map(|&t| {
        let c = t.computing(d, p);
        let k = c.skipping(Trunc::bit(d % 8, p % 6) | Trunc::bit(0, 0));
        (
            (c, k, k.computes(d % 8, p % 6), k.computes(1, 1)),
            t.degree(),
            t.s(),
            t.e(),
            t.computed_mask(),
        )
    });
    (tr.map(|_| ()), ok)
});
diff!(s_gn_scalars, recorded, better = larger, |x: f64, a: I| {
    use m::series::GnScalar;
    (
        (
            <f64 as GnScalar>::of(x),
            GnScalar::is_positive(x),
            GnScalar::sqrt(x),
            <f64 as GnScalar>::JOINT_OFFSET,
        ),
        <m::interval::Ivl as GnScalar>::of(x),
        GnScalar::is_positive(m::iv(a)),
        GnScalar::sqrt(m::iv(a)),
        <m::interval::Ivl as GnScalar>::JOINT_OFFSET,
    )
});
diff!(s_f64_ops, recorded, |u: List<f64>,
                            v: List<f64>,
                            s: usize,
                            e: usize| {
    let tr = m::trunc(s, e);
    let (a, b) = (m::ser(&u.0, tr), m::ser(&v.0, tr));
    let f = v.0.first().copied().unwrap_or(0.5);
    let mut acc = a;
    acc.add_scaled(&b, f, tr);
    let mut from = a;
    from.add_scaled_from(&b, f, (s + e) % 4, tr);
    let mut merged = b;
    merged.merge_computed(&a, tr.computing(s % 3, e % 2));
    (
        (a.add(&b, tr), a.sub(&b, tr), acc, from, merged),
        a.masked(tr.computing(2, 1)),
        a.scale(f, tr),
        a.mul(&b, tr),
        a.mul_valued(&b, s % 3, e % 2, tr),
        (a.at(s, e), a.at(9, 9)),
    )
});
diff!(
    s_ivl_ops,
    recorded,
    pin_defect = larger_many,
    |u: List<I>, v: List<I>, s: usize, e: usize| {
        let tr = m::trunc(s, e);
        let (a, b) = (m::ser(&m::ivs(&u), tr), m::ser(&m::ivs(&v), tr));
        let f = m::ivs(&v)
            .first()
            .copied()
            .unwrap_or_else(|| m::interval::Ivl::from(0.5));
        let mut acc = a.clone();
        acc.add_scaled(&b, f, tr);
        let mut from = a.clone();
        from.add_scaled_from(&b, f, (s + e) % 4, tr);
        let mut merged = b.clone();
        merged.merge_computed(&a, tr.computing(s % 3, e % 2));
        (
            (a.add(&b, tr), a.sub(&b, tr), acc, from, merged),
            a.masked(tr.computing(2, 1)),
            a.scale(f, tr),
            a.mul(&b, tr),
            a.mul_valued(&b, s % 3, e % 2, tr),
        )
    }
);
diff!(
    s_inv_sqrt_f64,
    recorded,
    |u: List<f64>, s: usize, e: usize| {
        let tr = m::trunc(s, e);
        let a = m::ser(&u.0, tr);
        let mut inc = m::series::InvSqrtSeries::<f64>::default();
        let first = inc.update(&a, tr.computing(1, 1)).cloned();
        let all = inc.update(&a, tr).cloned();
        (a.inv_sqrt(tr), first, all)
    }
);
diff!(
    s_inv_sqrt_ivl,
    recorded,
    pin_defect = larger_many,
    |u: List<I>, s: usize, e: usize| {
        let tr = m::trunc(s, e);
        let a = m::ser(&m::ivs(&u), tr);
        let mut inc = m::series::InvSqrtSeries::<m::interval::Ivl>::default();
        let first = inc.update(&a, tr.computing(1, 1)).cloned();
        let all = inc.update(&a, tr).cloned();
        (a.inv_sqrt(tr), first, all)
    }
);
// positive constants, where the series is made rather than refused
diff!(
    s_inv_sqrt_positive,
    recorded,
    |u: List<f64>, s: usize, e: usize| {
        let tr = m::trunc(s, e);
        let mut v: Vec<f64> = u.0.iter().map(|&x| scx_num::fmath::sin(x)).collect();
        if let Some(v0) = v.first_mut() {
            *v0 = 1.0 + v0.abs();
        }
        let a = m::ser(&v, tr);
        let ai = m::ser(
            &v.iter()
                .map(|&x| m::interval::Ivl::from(x))
                .collect::<Vec<_>>(),
            tr,
        );
        (a.inv_sqrt(tr), ai.inv_sqrt(tr))
    }
);
diff!(
    s_vectors,
    recorded,
    pin_defect = larger_many,
    |a: [f64; 3], p: [f64; 6], q: [f64; 6], x: I| {
        let (p, q) = (m::v3i(six(p)), m::v3i(six(q)));
        (
            m::v3(a),
            m::v3(a).map(m::interval::Ivl::from),
            p + q,
            p - q,
            p * m::iv(x),
            p.hull(q),
        )
    },
    {
        use m::series::{V3, v_add, v_hull, v_scale, v_sub};
        let (p, q) = (m::v3i(six(p)), m::v3i(six(q)));
        (
            V3::<f64>::from_vec3(m::v3(a)),
            V3::<m::interval::Ivl>::from_vec3(m::v3(a)),
            v_add(p, q),
            v_sub(p, q),
            v_scale(p, m::iv(x)),
            v_hull(p, q),
        )
    }
);
diff!(
    s_vector_series,
    recorded,
    |u: List<f64>, v: List<f64>, s: usize, e: usize| {
        use m::series::VSer;
        let tr = m::trunc(s, e);
        let w = |k: usize| u.0.get(k).copied().unwrap_or(1.0);
        let a = VSer::<f64>::constant(m::sv3(w(0), w(1), w(2)));
        let mut b = VSer::<f64>::constant(m::sv3(w(2), w(0), w(1)));
        b.a[0] = m::ser(&v.0, tr);
        let k = m::ser(&u.0, tr);
        (
            a.add(&b, tr),
            a.sub(&b, tr),
            b.times(&k, tr),
            a.dot(&b, tr),
            a.cross(&b, tr),
        )
    }
);
diff!(
    s_vector_series_ivl,
    recorded,
    pin_defect = larger_many,
    |p: [f64; 6], u: List<I>, s: usize, e: usize| {
        use m::series::VSer;
        let tr = m::trunc(s, e);
        let a = VSer::<m::interval::Ivl>::constant(m::v3i(six(p)));
        let mut b = a.clone();
        b.a[1] = m::ser(&m::ivs(&u), tr);
        let k = m::ser(&m::ivs(&u), tr);
        (
            a.add(&b, tr),
            a.sub(&b, tr),
            b.times(&k, tr),
            a.dot(&b, tr),
            a.cross(&b, tr),
        )
    }
);

// --- interval_vector (scx-num's public functions against the pin's bodies)
diff!(
    v_ops,
    recorded,
    better = larger,
    |p: [f64; 6], q: [f64; 6]| {
        let (a, b) = (six(p).map(m::iv), six(q).map(m::iv));
        (
            m::interval_vector::cross(a, b),
            m::interval_vector::dot(a, b),
            m::interval_vector::norm([a[0], m::iv([0.0, 0.0]), m::iv([0.0, 0.0])]),
            m::interval_vector::norm(a),
            m::interval_vector::unit(a),
        )
    }
);

crate::diff_recorder!(
    i_operators,
    i_ulp,
    r_f64,
    r_ivl,
    r_ivl_inside,
    r_wide,
    t_consts,
    t_build,
    t_ranges,
    t_arith,
    t_positive,
    t_scalar_traits,
    s_consts,
    s_trunc,
    s_gn_scalars,
    s_f64_ops,
    s_ivl_ops,
    s_inv_sqrt_f64,
    s_inv_sqrt_ivl,
    s_inv_sqrt_positive,
    s_vectors,
    s_vector_series,
    s_vector_series_ivl,
    v_ops
);
