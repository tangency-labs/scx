// Written for solidcorex. Apache-2.0.
//! `tol.rs` and `kernel::Tolerances`: the scalar tolerance functions. The pin's functions
//! take a `&Kernel` holding a tolerance set (`m::tolk`, built from the seven numbers of a
//! [`TolR`]); scx's take the set's zone as a [`Resolution`], and the other six are
//! constants or retired. So a set compares only where scx can say it: its zone is a
//! resolution (above 0 and finite) and every other field the function reads holds its
//! default ([`expressible`]); elsewhere both sides give `None`. Likewise an accuracy is
//! finite and at least 0, and the pin's `SM_USE_DEFAULT` argument is scx's `None`.

use crate::diff;
use crate::facade::TolR;
use crate::harness::{Bits, Law, Out, Tol};
use crate::holds;
use scx_num::consts::{PARALLEL_ANGLE_DEG, PARALLEL_ANGLE_RAD, ZONE_DEFAULT};
use scx_num::{Accuracy, Length, Resolution};

type V = [f64; 3];
type P = [f64; 2];
type I = [f64; 2];
type B = [f64; 6];
type R = [f64; 4];

/// `got` is `want`, to the bit (a NaN is a NaN).
fn is<T: std::fmt::Debug>(got: &T, want: &T) -> Result<(), String> {
    let (g, w) = (format!("{got:?}"), format!("{want:?}"));
    if g == w {
        Ok(())
    } else {
        Err(format!("got {g}, the definition gives {w}"))
    }
}

/// scx's result judged by an oracle of `pin_truths`: a total, scx-free recomputation of the
/// true result (judged only where the pin was wrong before; here on every input, at the
/// tolerance the pin comparison used).
fn oracle<A, Got: Bits>(truth: fn(&A) -> Out, a: &A, got: &Got) -> Result<(), String> {
    let mut have = Out::default();
    got.bits(&mut have);
    let want = truth(a);
    if Tol::DEFAULT.agree(&have, &want) {
        Ok(())
    } else {
        Err(format!("the truth is {want:?}"))
    }
}
macro_rules! oracle_law {
    ($law:ident, $truth:path, $a:ty) => {
        fn $law<Got: Bits>() -> Law<$a, Got> {
            Law::new("the truth (a total oracle, pin_truths)", |a, got| {
                oracle($truth().truth, a, got)
            })
        }
    };
}
oracle_law!(
    scaled_zero_of_each_law,
    crate::pin_truths::scaled_zero_of_each,
    (f64, P, V, I)
);
oracle_law!(
    scaled_zero_n_law,
    crate::pin_truths::scaled_zero_n,
    (f64, V, I, B)
);

#[allow(clippy::type_complexity)]
fn small_topo_codes_law() -> Law<(i32,), Option<i32>> {
    Law::new(
        "the code of each of the five flags, none for another",
        |&(c,), got| is(got, &(0..=4).contains(&c).then_some(c)),
    )
}
/// `2^-53`, the unit roundoff.
const UNIT: f64 = f64::EPSILON / 2.0;
/// `gamma_32`, the rounding of a distance read off two copies of the same geometry.
fn gamma32() -> f64 {
    let nu = 32.0 * UNIT;
    nu / (1.0 - nu)
}
#[allow(clippy::type_complexity)]
fn zone_for_size_law() -> Law<(f64,), f64> {
    Law::new(
        "the zone of the size's range, or 10^floor(log10(size) / 2) * 1e-5",
        |&(s,), got| {
            let table = [
                ((0.5, 500.0), 1.0e-5),
                ((500.0, 50000.0), 1.0e-4),
                ((0.005, 0.5), 1.0e-6),
                ((50000.0, 5e6), 1.0e-3),
                ((0.00005, 0.005), 1.0e-7),
            ];
            let want = match table.iter().find(|((lo, hi), _)| (*lo..=*hi).contains(&s)) {
                Some((_, z)) => *z,
                None if s.is_nan() => f64::NAN,
                None if s == 0.0 => 0.0,
                None if s.is_infinite() => f64::INFINITY,
                None => {
                    let a = s.abs();
                    // `mp` leaves the exact logarithms (powers of ten) and the power 0 to the caller
                    let l = scx_testkit::mp::log10(a)
                        .unwrap_or_else(|| scx_num::fmath::log10(a).round());
                    let e = (l / 2.0).floor();
                    let p = if e == 0.0 {
                        1.0
                    } else {
                        scx_testkit::mp::pow(10.0, e).ok_or("no reference")?
                    };
                    (p * 1.0e-5).abs()
                }
            };
            is(got, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn tol3d_law() -> Law<(f64,), f64> {
    Law::new("the magnitude", |&(d,), got| is(got, &d.abs()))
}
#[allow(clippy::type_complexity)]
fn tol_mul_law() -> Law<(f64, f64), f64> {
    Law::new("the product", |&(a, b), got| is(got, &(a * b)))
}
#[allow(clippy::type_complexity)]
fn within_contact_tol_law() -> Law<(f64, f64, f64), bool> {
    Law::new(
        "the distance within the contact tolerance and gamma_32 of the size",
        |&(d, c, s), got| is(got, &(d <= c + gamma32() * s.abs())),
    )
}
#[allow(clippy::type_complexity)]
fn zone_reach_3d_law() -> Law<(f64, f64), f64> {
    Law::new("the zone and gamma_32 of the size", |&(z, s), got| {
        is(got, &(z + gamma32() * s.abs()))
    })
}
#[allow(clippy::type_complexity)]
fn in_tol_law() -> Law<(f64, f64), (bool, bool, bool)> {
    Law::new(
        "within the tolerance, its magnitude, and the scaled zero of the pair",
        |&(a, t), got| {
            let zero = scx_num::math::EFF_ZERO * (1.0 + 0.0_f64.max(a.abs()).max(t.abs()));
            is(
                got,
                &(a.abs() <= t, a.abs() <= t.abs(), (a - t).abs() <= zero),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn is_zero_law() -> Law<(f64,), (bool, bool)> {
    Law::new("within EFF_ZERO, and within its square", |&(a,), got| {
        is(
            got,
            &(
                a.abs() <= scx_num::math::EFF_ZERO,
                a.abs() <= scx_num::math::EFF_ZERO_SQ,
            ),
        )
    })
}
#[allow(clippy::type_complexity)]
fn are_same_to_tol_law() -> Law<(f64, f64, f64), bool> {
    Law::new(
        "the gap within the tolerance's magnitude",
        |&(a, b, t), got| is(got, &((a - b).abs() <= t.abs())),
    )
}
/// `tol / |deriv|`, or a hundredth of the interval's length where the derivative is nearly 0.
#[allow(clippy::type_complexity)]
fn map_to_1d_law() -> Law<(f64, V, I), Option<f64>> {
    Law::new(
        "the tolerance over the derivative's length, or a hundredth of the interval",
        |&(t, d, i), got| {
            let len_sq = (d[0] * d[0]) + (d[1] * d[1]) + (d[2] * d[2]);
            let size = if len_sq <= 0.0 { 0.0 } else { len_sq.sqrt() };
            let want = scx_num::extent1d::Extent1d::new(i[0], i[1]).map(|e| {
                if size < scx_num::math::EFF_ZERO {
                    ((e.max() - e.min()) / 100.0).abs()
                } else {
                    (t / size).abs()
                }
            });
            is(got, &want)
        },
    )
}

/// The pin's `SM_USE_DEFAULT` ("use the system value"): scx's `None`.
const UD: f64 = 9_876_543.21;
/// The pin's `SM_UNINIT_TOL`, which its small-topology zone reads as "uninitialised".
const UNINIT: f64 = 1.23456e-61;
/// The pin's default tolerance set, field by field.
const DEFAULTS: [f64; 7] = [1.0e-5, 2.0e-5, 0.5e-5, 0.5, 1.1, 50.0, 1000.0];

fn small(code: i32) -> scx_num::tol::SmallTopoType {
    scx_num::tol::SmallTopoType::from_code(code.rem_euclid(5)).unwrap()
}
#[cfg(scx_pin_recorder)]
fn small_s(code: i32) -> solidcore::geom::tol::SmallTopoType {
    solidcore::geom::tol::SmallTopoType::from_code(code.rem_euclid(5)).unwrap()
}
/// `SM_ST_SMALL_SIZE` or `SM_ST_FORCE_SMALL_SIZE`.
fn is_small(code: i32) -> bool {
    matches!(code.rem_euclid(5), 1 | 3)
}

/// Whether scx can say the pin's set `r`: its zone is above 0 and finite, and each other
/// field in `reads` (indices into [`TolR`]) holds its default.
fn expressible(r: &TolR, reads: &[usize]) -> bool {
    let z = r.0[0];
    z.is_finite()
        && z > 0.0
        && reads
            .iter()
            .all(|&i| r.0[i].to_bits() == DEFAULTS[i].to_bits())
}
/// scx's resolution for the pin's set `r`, where [`expressible`].
fn res(r: &TolR, reads: &[usize]) -> Option<Resolution> {
    if expressible(r, reads) {
        Resolution::new(Length::from_mm(r.0[0]))
    } else {
        None
    }
}
/// scx's accuracies `a` and `b`, where both are ones.
fn accs(a: f64, b: f64) -> Option<(Accuracy, Accuracy)> {
    Accuracy::new(Length::from_mm(a)).zip(Accuracy::new(Length::from_mm(b)))
}
/// Whether `a` is an accuracy (finite, at least 0), as the pin reads a zone tolerance.
#[cfg(scx_pin_recorder)]
fn acc_ok(a: f64) -> bool {
    a.is_finite() && a >= 0.0
}

diff!(
    tolerances_default,
    recorded,
    || {
        use m::tol::{LARGE_SMALL_SIZE_RATIO, MODEL_SIZE_ESTIMATE};
        let k = Resolution::DEFAULT;
        (
            [k.zone().mm(), k.xsect().mm(), k.approx().mm()],
            [
                PARALLEL_ANGLE_DEG,
                MODEL_SIZE_ESTIMATE,
                LARGE_SMALL_SIZE_RATIO,
            ],
            PARALLEL_ANGLE_RAD,
        )
    },
    {
        let t = solidcore::kernel::Tolerances::default();
        (
            [t.zone_tol_3d, t.xsect_tol_3d, t.approx_tol_3d],
            [
                t.ang_tol_deg,
                t.model_size_estimate,
                t.large_small_size_ratio,
            ],
            t.ang_tol_rad(),
        )
    }
);
diff!(
    tolerances_ang_tol_rad,
    recorded,
    |r: TolR| (r.0[3] == DEFAULTS[3]).then_some(PARALLEL_ANGLE_RAD),
    (r.0[3] == DEFAULTS[3]).then(|| m::tol_set(&r).ang_tol_rad())
);
diff!(
    consts,
    recorded,
    || [
        m::tol::MODEL_SIZE_ESTIMATE,
        m::tol::LARGE_SMALL_SIZE_RATIO,
        ZONE_DEFAULT,
        PARALLEL_ANGLE_DEG,
        PARALLEL_ANGLE_RAD,
    ],
    [
        m::tol::MODEL_SIZE_ESTIMATE,
        m::tol::LARGE_SMALL_SIZE_RATIO,
        m::tol::ZONE_TOL_3D,
        m::tol::ANG_TOL_DEG,
        m::tol::ANG_TOL_RAD,
    ]
);
holds!(tol3d, tol3d_law, |d: f64| m::tol::tol3d(d));
diff!(
    zone_xsect_approx_tol3d,
    recorded,
    |r: TolR, d: f64| {
        // `d` given, the zone is not read: any resolution
        let k = if d == UD {
            res(&r, &[])
        } else {
            Some(res(&r, &[]).unwrap_or(Resolution::DEFAULT))
        };
        let d = (d != UD).then_some(d);
        k.map(|k| {
            (
                m::tol::zone_tol3d(k, d),
                m::tol::xsect_tol3d(k, d),
                m::tol::approx_tol3d(k, d),
            )
        })
    },
    (d != UD || expressible(&r, &[])).then(|| {
        let t = m::tolk(&r);
        (
            m::tol::zone_tol3d(&t, d),
            m::tol::xsect_tol3d(&t, d),
            m::tol::approx_tol3d(&t, d),
        )
    })
);
holds!(tol_mul, tol_mul_law, |a: f64, b: f64| m::tol::tol_mul(a, b));
holds!(small_topo_codes, small_topo_codes_law, |c: i32| {
    m::tol::SmallTopoType::from_code(c).map(m::tol::SmallTopoType::code)
});
holds!(zone_for_size, zone_for_size_law, |s: f64| {
    scx_num::tol::zone_for_size(s).mm()
});
diff!(
    kernel_reads,
    recorded,
    |r: TolR| (
        (r.0[5] == DEFAULTS[5]).then_some(m::tol::MODEL_SIZE_ESTIMATE),
        res(&r, &[]).map(m::tol::contact_tol_3d),
    ),
    {
        let t = m::tolk(&r);
        (
            (r.0[5] == DEFAULTS[5]).then(|| m::tol::model_size_estimate(&t)),
            expressible(&r, &[]).then(|| m::tol::contact_tol_3d(&t)),
        )
    }
);
diff!(
    small_topo_tols,
    recorded,
    |r: TolR, c: i32| {
        // the pin's uninitialised zone skips the small-topology factor
        let k = res(&r, &[6]).filter(|_| !(is_small(c) && r.0[0] == UNINIT));
        let s = small(c);
        k.map(|k| {
            (
                m::tol::zone_tol_3d(k, s),
                m::tol::approx_tol_3d(k, s),
                m::tol::xsect_tol_3d(k, s),
            )
        })
    },
    (expressible(&r, &[6]) && !(is_small(c) && r.0[0] == UNINIT)).then(|| {
        let t = m::tolk(&r);
        let s = small_s(c);
        (
            m::tol::zone_tol_3d(&t, s),
            m::tol::approx_tol_3d(&t, s),
            m::tol::xsect_tol_3d(&t, s),
        )
    })
);
diff!(
    zones,
    recorded,
    |r: TolR, a: f64, b: f64| {
        let ab = accs(a, b);
        (
            ab.filter(|_| a + b != UD)
                .map(|(a, b)| m::tol::xsect_tol_3d_from_zones(a, b)),
            res(&r, &[])
                .zip(ab)
                .map(|(k, (a, b))| scx_num::coincident(k, a, b).mm()),
        )
    },
    {
        let t = m::tolk(&r);
        let ok = acc_ok(a) && acc_ok(b);
        (
            (ok && a + b != UD).then(|| m::tol::xsect_tol_3d_from_zones(&t, a, b)),
            (ok && expressible(&r, &[])).then(|| m::tol::coincidence_tol_3d(&t, a, b)),
        )
    }
);
diff!(
    coincidence_reach_3d,
    recorded,
    |r: TolR, a: f64, b: f64, s: f64| {
        let ab = accs(a, b);
        res(&r, &[])
            .zip(ab)
            .map(|(k, (a, b))| m::tol::coincidence_reach_3d(k, a, b, s))
    },
    (acc_ok(a) && acc_ok(b) && expressible(&r, &[])).then(|| m::tol::coincidence_reach_3d(
        &m::tolk(&r),
        a,
        b,
        s
    ))
);
diff!(
    within_coincidence_tol,
    recorded,
    |r: TolR, d: f64, a: f64, b: f64, s: f64| {
        let ab = accs(a, b);
        res(&r, &[])
            .zip(ab)
            .map(|(k, (a, b))| m::tol::within_coincidence_tol(k, d, a, b, s))
    },
    (acc_ok(a) && acc_ok(b) && expressible(&r, &[])).then(|| m::tol::within_coincidence_tol(
        &m::tolk(&r),
        d,
        a,
        b,
        s
    ))
);
holds!(
    within_contact_tol,
    within_contact_tol_law,
    |d: f64, c: f64, s: f64| m::tol::within_contact_tol(d, c, s)
);
holds!(zone_reach_3d, zone_reach_3d_law, |z: f64, s: f64| {
    m::tol::zone_reach_3d(z, s)
});
diff!(
    fixed_zeros,
    recorded,
    || (
        PARALLEL_ANGLE_RAD,
        [
            m::tol::eff_zero(),
            m::tol::eff_zero_sq(),
            m::tol::eff_zero_param(),
            m::tol::eff_zero_ang_rad(),
            m::tol::scaled_zero(),
            m::tol::scaled_zero_sq(),
            m::tol::scaled_zero_sqrt(),
        ]
    ),
    (
        m::tol::ang_tol_rad(),
        [
            m::tol::eff_zero(),
            m::tol::eff_zero_sq(),
            m::tol::eff_zero_param(),
            m::tol::eff_zero_ang_rad(),
            m::tol::scaled_zero(),
            m::tol::scaled_zero_sq(),
            m::tol::scaled_zero_sqrt(),
        ]
    )
);
holds!(in_tol, in_tol_law, |a: f64, t: f64| (
    m::tol::in_tol(a, t),
    m::tol::is_zero_to_tol(a, t),
    m::tol::are_same(a, t)
));
holds!(is_zero, is_zero_law, |a: f64| (
    m::tol::is_zero(a),
    m::tol::is_zero_squared(a)
));
holds!(
    are_same_to_tol,
    are_same_to_tol_law,
    |a: f64, b: f64, t: f64| m::tol::are_same_to_tol(a, b, t)
);
diff!(is_zero_speed, recorded, |a: f64, d: f64, o: Option<f64>| {
    m::tol::is_zero_speed(a, d, o)
});
diff!(
    is_degenerate_vec3,
    recorded,
    |r: TolR, v: V, o: Option<f64>| {
        // an override given, the zone is not read: any resolution
        let k = if o.is_none() {
            res(&r, &[])
        } else {
            Some(res(&r, &[]).unwrap_or(Resolution::DEFAULT))
        };
        k.map(|k| m::tol::is_degenerate_vec3(k, m::v3(v), o))
    },
    (o.is_some() || expressible(&r, &[])).then(|| m::tol::is_degenerate_vec3(
        &m::tolk(&r),
        m::v3(v),
        o
    ))
);
diff!(
    are_parallel_perpendicular,
    recorded,
    pin_defect = crate::pin_defects::are_parallel_perpendicular,
    |a: V, b: V, o: Option<f64>| {
        let ang = o.unwrap_or(PARALLEL_ANGLE_RAD);
        (
            m::tol::are_parallel(m::v3(a), m::v3(b), ang),
            m::tol::are_perpendicular(m::v3(a), m::v3(b), ang),
        )
    },
    (
        m::tol::are_parallel(m::v3(a), m::v3(b), o),
        m::tol::are_perpendicular(m::v3(a), m::v3(b), o)
    )
);
holds!(map_to_1d, map_to_1d_law, |t: f64, d: V, i: I| {
    scx_num::extent1d::Extent1d::new(i[0], i[1]).map(|e| m::tol::map_to_1d(t, m::v3(d), &e))
});
holds!(
    scaled_zero_of_each,
    scaled_zero_of_each_law,
    |a: f64, b: P, c: V, d: I| {
        use m::tol::ScaledZero;
        let (b, c) = (m::v2(b), m::v3(c));
        m::e1(d).map(|d| {
            (
                [
                    a.scaled_zero(),
                    b.scaled_zero(),
                    c.scaled_zero(),
                    d.scaled_zero(),
                ],
                [
                    m::tol::scaled_zero_sq_of(&a),
                    m::tol::scaled_zero_sqrt_of(&c),
                ],
                [
                    m::tol::scaled_zero_sq_of(&b),
                    m::tol::scaled_zero_sqrt_of(&d),
                ],
            )
        })
    }
);
diff!(scaled_zero_of_boxes, recorded, |e: B, f: R| {
    use m::tol::ScaledZero;
    m::e3(e).zip(m::e2(f)).map(|(e, f)| {
        [
            e.scaled_zero(),
            f.scaled_zero(),
            m::tol::scaled_zero_sq_of(&e),
            m::tol::scaled_zero_sqrt_of(&f),
        ]
    })
});
holds!(
    scaled_zero_n,
    scaled_zero_n_law,
    |a: f64, b: V, c: I, d: B| {
        let b = m::v3(b);
        m::e1(c).zip(m::e3(d)).map(|(c, d)| {
            (
                [
                    m::tol::scaled_zero2(&a, &b),
                    m::tol::scaled_zero_sq2(&b, &c),
                    m::tol::scaled_zero_sqrt2(&c, &d),
                ],
                [
                    m::tol::scaled_zero3(&a, &b, &c),
                    m::tol::scaled_zero_sq3(&b, &c, &d),
                    m::tol::scaled_zero_sqrt3(&a, &c, &d),
                ],
                [
                    m::tol::scaled_zero4(&a, &b, &c, &d),
                    m::tol::scaled_zero_sq4(&a, &b, &c, &d),
                    m::tol::scaled_zero_sqrt4(&a, &b, &c, &d),
                ],
            )
        })
    }
);

crate::diff_recorder!(
    tolerances_default,
    tolerances_ang_tol_rad,
    consts,
    zone_xsect_approx_tol3d,
    kernel_reads,
    small_topo_tols,
    zones,
    coincidence_reach_3d,
    within_coincidence_tol,
    fixed_zeros,
    is_zero_speed,
    is_degenerate_vec3,
    are_parallel_perpendicular,
    scaled_zero_of_boxes
);
