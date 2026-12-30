// Written for solidcorex. Apache-2.0.
//! `vector3d.rs` and `vector2d.rs`: every public function, constant and operator.

use crate::diff;
use crate::harness::Law;
use crate::holds;
use scx_num::math::{BIG_DOUBLE, EFF_ZERO};

type V = [f64; 3];
type Vec3 = scx_num::vector3d::Vec3;
type Vec2 = scx_num::vector2d::Vec2;
type P = [f64; 2];

/// `got` is `want` to the bit (a NaN is a NaN): the numbers print alike only if they are.
fn is<T: std::fmt::Debug>(got: &T, want: &T) -> Result<(), String> {
    let (g, w) = (format!("{got:?}"), format!("{want:?}"));
    if g == w {
        Ok(())
    } else {
        Err(format!("got {g}, the closed form gives {w}"))
    }
}

/// `sm_sqrt`: the square root, 0 for a non-positive argument.
fn sqrt0(x: f64) -> f64 {
    if x <= 0.0 { 0.0 } else { x.sqrt() }
}
#[allow(clippy::type_complexity)]
fn sqrt_law() -> Law<(f64,), f64> {
    Law::new(
        "the square root, 0 at or below 0 (to the bit)",
        |&(a,), got| is(got, &sqrt0(a)),
    )
}
#[allow(clippy::type_complexity)]
fn cbrt_law() -> Law<(f64,), f64> {
    Law::new(
        "the correctly rounded cube root (testkit's `mp`)",
        |&(a,), got| {
            let want = if a.is_finite() && a != 0.0 {
                scx_testkit::mp::cbrt(a).ok_or("no reference")?
            } else {
                a
            };
            is(got, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn acos_law() -> Law<(f64,), f64> {
    Law::new(
        "the correctly rounded arc cosine, clamped to 0 and PI",
        |&(a,), got| {
            let want = if a >= 1.0 {
                0.0
            } else if a <= -1.0 {
                core::f64::consts::PI
            } else if a.is_nan() {
                a
            } else {
                scx_testkit::mp::acos(a).ok_or("no reference")?
            };
            is(got, &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn asin_law() -> Law<(f64,), f64> {
    Law::new(
        "the correctly rounded arc sine, clamped to +-PI/2",
        |&(a,), got| {
            let want = if a >= 1.0 {
                core::f64::consts::FRAC_PI_2
            } else if a <= -1.0 {
                -core::f64::consts::FRAC_PI_2
            } else if a.is_nan() {
                a
            } else {
                if a == 0.0 {
                    a
                } else {
                    scx_testkit::mp::asin(a).ok_or("no reference")?
                }
            };
            is(got, &want)
        },
    )
}

// The 3-vector formulas, as the documentation writes them (IEEE operations, left to right).
fn dot3(a: &V, b: &V) -> f64 {
    (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2])
}
fn cross3(a: &V, b: &V) -> V {
    [
        (a[1] * b[2]) - (a[2] * b[1]),
        (a[2] * b[0]) - (a[0] * b[2]),
        (a[0] * b[1]) - (a[1] * b[0]),
    ]
}
fn sub3(a: &V, b: &V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn len_sq3(a: &V) -> f64 {
    dot3(a, a)
}
fn dist_sq3(a: &V, b: &V) -> f64 {
    let d = sub3(a, b);
    (d[0] * d[0]) + (d[1] * d[1]) + (d[2] * d[2])
}
fn max_dim3(a: &V) -> f64 {
    let mut d = if a[0].abs() > a[1].abs() {
        a[0].abs()
    } else {
        a[1].abs()
    };
    if a[2].abs() > d {
        d = a[2].abs();
    }
    d
}
fn min_dim3(a: &V) -> f64 {
    let mut d = if a[0].abs() < a[1].abs() {
        a[0].abs()
    } else {
        a[1].abs()
    };
    if a[2].abs() < d {
        d = a[2].abs();
    }
    d
}
fn arr3(v: &Vec3) -> V {
    v.to_array()
}

#[allow(clippy::type_complexity)]
fn v3_consts_law() -> Law<(), [Vec3; 4]> {
    Law::new("zero and the three axes", |(), got| {
        is(
            &got.map(|v| v.to_array()),
            &[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        )
    })
}
#[allow(clippy::type_complexity)]
fn v3_from_array_law() -> Law<(V,), V> {
    Law::new("the round trip", |&(a,), got| is(got, &a))
}
/// An undirected axis is turned to the positive side of its first near-largest component
/// (within a relative 1e-9 of the largest magnitude), keeping its length.
#[allow(clippy::type_complexity)]
fn v3_canonical_law() -> Law<(V,), Vec3> {
    Law::new(
        "the vector or its negation, turned positive at its largest",
        |&(a,), got| {
            let largest = a.iter().fold(0.0_f64, |s, c| s.max(c.abs()));
            let first = a.iter().find(|c| c.abs() >= largest * (1.0 - 1e-9));
            let want = if first.is_some_and(|c| *c < 0.0) {
                a.map(|c| -c)
            } else {
                a
            };
            is(&arr3(got), &want)
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_is_zero_law() -> Law<(V, f64), bool> {
    Law::new(
        "the squared length below the squared tolerance",
        |&(a, t), got| is(got, &(len_sq3(&a) < t * t)),
    )
}
#[allow(clippy::type_complexity)]
fn v3_lengths_law() -> Law<(V,), (f64, f64, f64, f64)> {
    Law::new("the lengths and extreme components", |&(a,), got| {
        is(
            got,
            &(len_sq3(&a), sqrt0(len_sq3(&a)), max_dim3(&a), min_dim3(&a)),
        )
    })
}
#[allow(clippy::type_complexity)]
fn v3_dot_law() -> Law<(V, V), f64> {
    Law::new("the dot product", |&(a, b), got| is(got, &dot3(&a, &b)))
}
#[allow(clippy::type_complexity)]
fn v3_distance_along_law() -> Law<(V, V, V), f64> {
    Law::new("(p - origin) . direction", |&(a, b, c), got| {
        is(got, &dot3(&sub3(&a, &b), &c))
    })
}
#[allow(clippy::type_complexity)]
fn v3_cross_law() -> Law<(V, V), Vec3> {
    Law::new("the cross product", |&(a, b), got| {
        is(&arr3(got), &cross3(&a, &b))
    })
}
/// `a . (b x c)`, the same to the bit as the dot of `a` with the cross product.
#[allow(clippy::type_complexity)]
fn v3_triple_law() -> Law<(V, V, V), f64> {
    Law::new("a . (b x c)", |&(a, b, c), got| {
        is(got, &dot3(&a, &cross3(&b, &c)))
    })
}
#[allow(clippy::type_complexity)]
fn v3_distance_law() -> Law<(V, V), (f64, f64)> {
    Law::new("the squared distance, and its root", |&(a, b), got| {
        is(got, &(sqrt0(dist_sq3(&a, &b)), dist_sq3(&a, &b)))
    })
}
#[allow(clippy::type_complexity)]
fn v3_closer_than_law() -> Law<(V, f64, V), bool> {
    Law::new(
        "no coordinate gap and not the squared distance beyond the limit",
        |&(a, t, b), got| {
            let d = sub3(&a, &b);
            let far = d.iter().any(|c| c.abs() > t) || dist_sq3(&a, &b) > t * t;
            is(got, &!far)
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_multiply_law() -> Law<(V, V), Vec3> {
    Law::new("the component-wise product", |&(a, b), got| {
        is(&arr3(got), &[a[0] * b[0], a[1] * b[1], a[2] * b[2]])
    })
}
#[allow(clippy::type_complexity)]
fn v3_component_law() -> Law<(V, usize), f64> {
    Law::new("the component, 0 past the last axis", |&(a, i), got| {
        is(got, &a.get(i).copied().unwrap_or(0.0))
    })
}
#[allow(clippy::type_complexity)]
fn v3_component_mut_law() -> Law<(V, usize, f64), (bool, Vec3)> {
    Law::new(
        "the component set when there is one",
        |&(a, i, x), (ok, v)| {
            let mut want = a;
            if let Some(c) = want.get_mut(i) {
                *c = x;
            }
            is(&(*ok, arr3(v)), &(i < 3, want))
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_approx_eq_law() -> Law<(V, V), bool> {
    Law::new(
        "the L1 gap below EFF_ZERO times (1 + the largest coordinate)",
        |&(a, b), got| {
            let d = sub3(&a, &b);
            let gap = d[0].abs() + d[1].abs() + d[2].abs();
            is(got, &(gap < EFF_ZERO * (1.0 + max_dim3(&a))))
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_predicates_law() -> Law<(V,), bool> {
    Law::new(
        "a NaN, or a coordinate beyond +-BIG/100, is invalid",
        |&(a,), got| {
            let valid = |c: &f64| !c.is_nan() && c.abs() <= BIG_DOUBLE / 100.0;
            is(got, &!a.iter().all(valid))
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_from_conversions_law() -> Law<(V, P), (Vec3, Vec3)> {
    Law::new(
        "the array, and the plane vector lifted to z = 0",
        |&(a, b), (x, y)| is(&(arr3(x), arr3(y)), &(a, [b[0], b[1], 0.0])),
    )
}
#[allow(clippy::type_complexity)]
fn v3_ops_law() -> Law<(V, V), (Vec3, Vec3, Vec3, bool)> {
    Law::new(
        "negation, sum, difference and equality, per component",
        |&(a, b), (n, s, d, e)| {
            is(
                &(arr3(n), arr3(s), arr3(d), *e),
                &(
                    a.map(|c| -c),
                    [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
                    sub3(&a, &b),
                    a[0] == b[0] && a[1] == b[1] && a[2] == b[2],
                ),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn v3_scalar_ops_law() -> Law<(V, f64), (Vec3, Vec3, Vec3, [Vec3; 4])> {
    Law::new(
        "the product, quotient and the in-place forms, per component",
        |&(a, s), (m1, m2, q, ip)| {
            let times = a.map(|c| c * s);
            is(
                &(arr3(m1), arr3(m2), arr3(q), ip.map(|v| arr3(&v))),
                &(
                    times,
                    a.map(|c| s * c),
                    a.map(|c| c / s),
                    [
                        [a[0] + a[0], a[1] + a[1], a[2] + a[2]],
                        sub3(&a, &a),
                        times,
                        // `/=` leaves the vector as it is when |s| is within EFF_ZERO of every component
                        if a.iter().all(|c| s.abs() <= EFF_ZERO * c.abs()) {
                            a
                        } else {
                            a.map(|c| c / s)
                        },
                    ],
                ),
            )
        },
    )
}

// The 2-vector formulas.
fn dot2(a: &P, b: &P) -> f64 {
    (a[0] * b[0]) + (a[1] * b[1])
}
fn dist_sq2(a: &P, b: &P) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1]];
    (d[0] * d[0]) + (d[1] * d[1])
}
/// `sqrt(x^2 + y^2)` correctly rounded (testkit's `mp`, exact): what `Vec2::length` and
/// `Point2::distance` give since PF1607 (research 95 D1), where the pin's `sqrt(x*x + y*y)`
/// underflows to 0 for a subnormal vector and overflows past `1e154`.
fn hypot2(x: f64, y: f64) -> f64 {
    if x.is_infinite() || y.is_infinite() {
        f64::INFINITY
    } else if x.is_nan() || y.is_nan() {
        f64::NAN
    } else {
        scx_testkit::mp::hypot(x, y).unwrap_or(0.0)
    }
}
fn max_dim2(a: &P) -> f64 {
    if a[0].abs() > a[1].abs() {
        a[0].abs()
    } else {
        a[1].abs()
    }
}
fn arr2(v: &Vec2) -> P {
    v.to_array()
}

#[allow(clippy::type_complexity)]
fn v2_consts_law() -> Law<(), [Vec2; 1]> {
    Law::new("zero", |(), got| {
        is(&got.map(|v| v.to_array()), &[[0.0; 2]])
    })
}
#[allow(clippy::type_complexity)]
fn v2_from_to_array_law() -> Law<(P,), P> {
    Law::new("the round trip", |&(a,), got| is(got, &a))
}
#[allow(clippy::type_complexity)]
fn v2_from_xy_law() -> Law<(V,), Vec2> {
    Law::new("x and y of the 3-vector", |&(a,), got| {
        is(&arr2(got), &[a[0], a[1]])
    })
}
#[allow(clippy::type_complexity)]
fn v2_is_zero_law() -> Law<(P, f64), bool> {
    Law::new(
        "the squared length below the squared tolerance",
        |&(a, t), got| is(got, &(dot2(&a, &a) < t * t)),
    )
}
#[allow(clippy::type_complexity)]
fn v2_lengths_law() -> Law<(P,), (f64, f64, f64, Vec2)> {
    Law::new(
        "the lengths (the root correctly rounded, PF1607), the largest coordinate and the swap",
        |&(a,), (sq, len, mx, sw)| {
            is(
                &(*sq, *len, *mx, arr2(sw)),
                &(dot2(&a, &a), hypot2(a[0], a[1]), max_dim2(&a), [a[1], a[0]]),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn v2_dot_law() -> Law<(P, P), f64> {
    Law::new("the dot product", |&(a, b), got| is(got, &dot2(&a, &b)))
}
#[allow(clippy::type_complexity)]
fn v2_distance_law() -> Law<(P, P), (f64, f64)> {
    Law::new(
        "the squared distance, and the correctly rounded root (PF1607)",
        |&(a, b), got| is(got, &(hypot2(a[0] - b[0], a[1] - b[1]), dist_sq2(&a, &b))),
    )
}
#[allow(clippy::type_complexity)]
fn v2_closer_than_law() -> Law<(P, f64, P), bool> {
    Law::new(
        "no coordinate gap and not the squared distance beyond the limit",
        |&(a, t, b), got| {
            let far =
                (a[0] - b[0]).abs() > t || (a[1] - b[1]).abs() > t || dist_sq2(&a, &b) > t * t;
            is(got, &!far)
        },
    )
}
/// The rotation by the correctly rounded cosine and sine of the angle.
#[allow(clippy::type_complexity)]
fn v2_rotate_law() -> Law<(P, f64), Vec2> {
    Law::new(
        "the rotation matrix of the correctly rounded cosine and sine",
        |&(a, t), got| {
            let (c, s) = if t == 0.0 {
                (1.0, t)
            } else if t.is_finite() {
                (
                    scx_testkit::mp::cos(t).ok_or("no reference")?,
                    scx_testkit::mp::sin(t).ok_or("no reference")?,
                )
            } else {
                (f64::NAN, f64::NAN)
            };
            is(&arr2(got), &[c * a[0] - s * a[1], s * a[0] + c * a[1]])
        },
    )
}
#[allow(clippy::type_complexity)]
fn v2_approx_law() -> Law<(P, P), (bool, bool)> {
    Law::new(
        "the L1 gap against EFF_ZERO times (1 + the largest coordinate)",
        |&(a, b), got| {
            let gap = (a[0] - b[0]).abs() + (a[1] - b[1]).abs();
            let lim = EFF_ZERO * (1.0 + max_dim2(&a));
            is(got, &(gap < lim, gap >= lim))
        },
    )
}
#[allow(clippy::type_complexity)]
fn v2_component_law() -> Law<(P, usize), Option<f64>> {
    Law::new("the component, none past the last axis", |&(a, i), got| {
        is(got, &a.get(i).copied())
    })
}
#[allow(clippy::type_complexity)]
fn v2_component_mut_law() -> Law<(P, usize, f64), (bool, Vec2)> {
    Law::new(
        "the component set when there is one",
        |&(a, i, x), (ok, v)| {
            let mut want = a;
            if let Some(c) = want.get_mut(i) {
                *c = x;
            }
            is(&(*ok, arr2(v)), &(i < 2, want))
        },
    )
}
#[allow(clippy::type_complexity)]
fn v2_ops_law() -> Law<(P, P), (Vec2, Vec2, Vec2, [Vec2; 2], bool, Vec2)> {
    Law::new(
        "negation, sum, difference, the in-place forms and equality",
        |&(a, b), (n, s, d, ip, e, from)| {
            let sum = [a[0] + b[0], a[1] + b[1]];
            let diff = [a[0] - b[0], a[1] - b[1]];
            is(
                &(
                    arr2(n),
                    arr2(s),
                    arr2(d),
                    ip.map(|v| arr2(&v)),
                    *e,
                    arr2(from),
                ),
                &(
                    a.map(|c| -c),
                    sum,
                    diff,
                    [sum, diff],
                    a[0] == b[0] && a[1] == b[1],
                    a,
                ),
            )
        },
    )
}
#[allow(clippy::type_complexity)]
fn v2_scalar_ops_law() -> Law<(P, f64), (Vec2, Vec2, Vec2)> {
    Law::new(
        "the product, quotient and in-place product",
        |&(a, s), (m, q, r)| {
            // `v / d` leaves `v` as it is when `|d|` is under a component's EFF_ZERO share
            let quotient = if s.abs() < a[0].abs() * EFF_ZERO || s.abs() < a[1].abs() * EFF_ZERO {
                a
            } else {
                a.map(|c| c / s)
            };
            is(
                &(arr2(m), arr2(q), arr2(r)),
                &(a.map(|c| c * s), quotient, a.map(|c| c * s)),
            )
        },
    )
}

holds!(sqrt, sqrt_law, |a: f64| m::vector3d::sqrt(a));
holds!(cbrt, cbrt_law, |a: f64| m::vector3d::cbrt(a));
holds!(acos, acos_law, |a: f64| m::vector3d::acos(a));
holds!(asin, asin_law, |a: f64| m::vector3d::asin(a));
holds!(v3_consts, v3_consts_law, || [
    m::vector3d::Vec3::ZERO,
    m::vector3d::Vec3::X,
    m::vector3d::Vec3::Y,
    m::vector3d::Vec3::Z
]);
holds!(v3_canonical_axis_direction, v3_canonical_law, |a: V| m::v3(
    a
)
.canonical_axis_direction());
diff!(v3_unit_axis_direction, recorded, |a: V, t: f64| m::v3(a)
    .unit_axis_direction(t));
holds!(v3_from_array, v3_from_array_law, |a: V| {
    m::vector3d::Vec3::from_array(a).to_array()
});
diff!(
    v3_between,
    recorded,
    |a: V, b: V| m::p3(b) - m::p3(a),
    m::vector3d::Vec3::between(m::v3(a), m::v3(b))
);
holds!(v3_predicates, v3_predicates_law, |a: V| m::v3(a)
    .is_invalid());
holds!(v3_is_zero, v3_is_zero_law, |a: V, t: f64| m::v3(a)
    .is_zero(t));
holds!(v3_lengths, v3_lengths_law, |a: V| {
    let v = m::v3(a);
    (
        v.length_squared(),
        v.length(),
        v.max_dimension(),
        v.min_dimension(),
    )
});
holds!(v3_dot, v3_dot_law, |a: V, b: V| m::v3(a).dot(m::v3(b)));
holds!(
    v3_distance_along,
    v3_distance_along_law,
    |a: V, b: V, c: V| m::p3(a).distance_along(m::p3(b), m::v3(c))
);
holds!(v3_cross, v3_cross_law, |a: V, b: V| m::v3(a)
    .cross(m::v3(b)));
diff!(
    v3_unitize,
    recorded,
    pin_defect = crate::pin_defects::v3_normalized,
    |a: V| m::v3(a).normalized(),
    m::v3(a).unitize().ok()
);
diff!(v3_length_and_unit, recorded, |a: V| m::v3(a)
    .length_and_unit());
holds!(v3_triple_product, v3_triple_law, |a: V, b: V, c: V| m::v3(
    a
)
.triple_product(m::v3(b), m::v3(c)));
diff!(v3_normal_in_plane, recorded, |a: V, b: V| m::v3(a)
    .normal_in_plane(m::v3(b)));
diff!(
    v3_is_parallel_to,
    recorded,
    pin_defect = crate::pin_defects::v3_is_parallel_to,
    |a: V, b: V, t: f64| m::v3(a).is_parallel_to(m::v3(b), m::angle_tol(t))
);
diff!(
    v3_alignment,
    recorded,
    pin_defect = crate::pin_defects::v3_alignment,
    |a: V, b: V, t: f64| m::alignment(m::v3(a), m::v3(b), t)
);
diff!(v3_with_sense_of, recorded, |a: V, b: V| m::v3(a)
    .with_sense_of(m::v3(b)));
diff!(
    v3_is_perpendicular_to,
    recorded,
    pin_defect = crate::pin_defects::v3_is_perpendicular_to,
    |a: V, b: V, t: f64| m::v3(a).is_perpendicular_to(m::v3(b), m::angle_tol(t))
);
diff!(v3_project_to_plane, recorded, |a: V, b: V| m::v3(a)
    .project_to_plane(m::v3(b)));
diff!(v3_project_point_to_plane, recorded, |a: V, b: V, c: V| {
    m::p3(a).project_point_to_plane(m::p3(b), m::v3(c))
});
diff!(v3_rotate_project_to_plane, recorded, |a: V, b: V, c: V| {
    m::v3(a).rotate_project_to_plane(m::v3(b), m::v3(c))
});
diff!(
    v3_rotate_project_point_to_plane,
    recorded,
    |a: V, b: V, c: V, d: V| m::p3(a).rotate_project_point_to_plane(m::p3(b), m::v3(c), m::v3(d))
);
diff!(
    v3_perspective_project_to_plane,
    recorded,
    |a: V, b: V, c: V, d: V, e: V| m::v3(a).perspective_project_to_plane(
        m::p3(b),
        m::p3(c),
        m::v3(d),
        m::p3(e)
    )
);
diff!(
    v3_perspective_project_point_to_plane,
    recorded,
    |a: V, b: V, c: V, d: V| m::p3(a).perspective_project_point_to_plane(
        m::p3(b),
        m::v3(c),
        m::p3(d)
    )
);
holds!(v3_distance, v3_distance_law, |a: V, b: V| (
    m::p3(a).distance(m::p3(b)),
    m::p3(a).distance_squared(m::p3(b))
));
holds!(v3_closer_than, v3_closer_than_law, |a: V, t: f64, b: V| {
    m::p3(a).closer_than(t, m::p3(b))
});
holds!(v3_multiply, v3_multiply_law, |a: V, b: V| m::v3(a)
    .multiply(m::v3(b)));
diff!(
    v3_derivative_of_cross_product,
    recorded,
    |a: V, b: V, c: V, d: V| m::v3(a).derivative_of_cross_product(m::v3(b), m::v3(c), m::v3(d))
);
diff!(v3_solve_two_linear_equations, recorded, |a: V, b: V| m::v3(
    a
)
.solve_two_linear_equations(m::v3(b)));
holds!(v3_component, v3_component_law, |a: V, i: usize| {
    m::component3(m::v3(a), i)
});
holds!(
    v3_component_mut,
    v3_component_mut_law,
    |a: V, i: usize, x: f64| {
        let mut v = m::v3(a);
        let r = m::set3(&mut v, i, x);
        (r, v)
    }
);
holds!(v3_approx_eq, v3_approx_eq_law, |a: V, b: V| m::v3(a)
    .approx_eq(m::v3(b)));
diff!(
    v3_is_inside_sector,
    recorded,
    pin_defect = crate::pin_defects::v3_is_inside_sector,
    |a: V, b: V, c: V, d: V| m::v3(a).is_inside_sector(m::v3(b), m::v3(c), m::v3(d))
);
diff!(
    v3_make_unit_ortho_vectors,
    recorded,
    pin_defect = crate::pin_defects::v3_make_unit_ortho_vectors,
    |a: V, b: Option<V>| m::v3(a).make_unit_ortho_vectors(b.map(m::v3))
);
// scx's axis is a unit vector, thus the pin gets one too: Z where the axis is too short.
diff!(
    v3_rotate_vec_about_axis,
    recorded,
    pin_defect = crate::pin_defects::v3_rotate_vec_about_axis,
    |a: V, b: V, t: f64| m::v3(a)
        .rotate_vec_about_axis(m::v3(b).normalized().unwrap_or(m::vector3d::UnitVec3::Z), t),
    m::v3(a).rotate_vec_about_axis(m::v3(b).unitize_or_z(), t)
);
diff!(v3_unitized_derivative, recorded, |a: V, b: V| m::v3(a)
    .unitized_derivative(m::v3(b)));
diff!(v3_unitized_derivative2, recorded, |a: V, b: V, c: V| m::v3(
    a
)
.unitized_derivative2(m::v3(b), m::v3(c)));
diff!(
    v3_unitized_derivative3,
    recorded,
    |a: V, b: V, c: V, d: V| m::v3(a).unitized_derivative3(m::v3(b), m::v3(c), m::v3(d))
);
diff!(
    v3_angle_between,
    recorded,
    pin_defect = crate::pin_defects::v3_angle_between,
    |a: V, b: V| m::v3(a).angle_between(m::v3(b))
);
diff!(v3_signed_unit_angle, recorded, |a: V, b: V, c: V| m::v3(a)
    .signed_unit_angle(m::v3(b), m::v3(c)));
/// Unit directions perpendicular to a unit normal (random draws almost never are), at the
/// half-turn, near it, and at the 1e-9 unit and perpendicular limits.
const UNIT_TRIPLES: &[[V; 3]] = &[
    [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
    [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [-1.0, 1.0e-13, 0.0]],
    [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [-1.0, -1.0e-11, 0.0]],
    [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.6, -0.8, 0.0]],
    [[0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]],
    [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0e-9], [0.0, 1.0, 0.0]],
    [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.000_000_000_000_001e-9],
        [0.0, 1.0, 0.0],
    ],
    [[0.0, 0.0, 1.0 + 5.0e-10], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    [[0.0, 0.0, 1.0 + 6.0e-10], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
];
diff!(v3_signed_unit_angle_units, recorded, |i: usize| {
    UNIT_TRIPLES
        .get(i)
        .map(|&[a, b, c]| m::v3(a).signed_unit_angle(m::v3(b), m::v3(c)))
});
diff!(
    v3_ccw_angle_between,
    recorded,
    pin_defect = crate::pin_defects::v3_ccw_angle_between,
    |a: V, b: V, c: V| m::v3(a).ccw_angle_between(m::v3(b), m::v3(c))
);
diff!(
    v3_square_turn,
    recorded,
    pin_defect = crate::pin_defects::v3_square_turn,
    |a: V, b: V, c: V| m::v3(a).square_turn(m::v3(b), m::v3(c))
);
diff!(v3_is_colinear_with, recorded, |a: V, b: V, c: V, d: V| {
    m::v3(a).is_colinear_with(m::v3(b), m::p3(c), m::p3(d))
});
holds!(
    v3_from_conversions,
    v3_from_conversions_law,
    |a: V, b: P| (
        m::vector3d::Vec3::from(a),
        m::vector3d::Vec3::from(m::v2(b))
    )
);
holds!(v3_ops, v3_ops_law, |a: V, b: V| {
    let (x, y) = (m::v3(a), m::v3(b));
    (-x, x + y, x - y, x == y)
});
holds!(v3_scalar_ops, v3_scalar_ops_law, |a: V, s: f64| {
    let x = m::v3(a);
    let (mut p, mut q, mut r, mut t) = (x, x, x, x);
    p += x;
    q -= x;
    r *= s;
    t /= s;
    (x * s, s * x, x / s, [p, q, r, t])
});

holds!(v2_consts, v2_consts_law, || [m::vector2d::Vec2::ZERO]);
holds!(v2_from_to_array, v2_from_to_array_law, |a: P| {
    m::vector2d::Vec2::from_array(a).to_array()
});
holds!(v2_from_xy, v2_from_xy_law, |a: V| {
    m::vector2d::Vec2::from_xy(m::v3(a))
});
holds!(v2_is_zero, v2_is_zero_law, |a: P, t: f64| m::v2(a)
    .is_zero(t));
holds!(v2_lengths, v2_lengths_law, |a: P| {
    let v = m::v2(a);
    (
        v.length_squared(),
        v.length(),
        v.max_dimension(),
        v.swap_xy(),
    )
});
holds!(v2_dot, v2_dot_law, |a: P, b: P| m::v2(a).dot(m::v2(b)));
diff!(
    v2_unitize,
    recorded,
    pin_defect = crate::pin_defects::v2_normalized,
    |a: P| m::v2(a).normalized(),
    m::v2(a).unitize().ok()
);
holds!(v2_distance, v2_distance_law, |a: P, b: P| (
    m::p2(a).distance(m::p2(b)),
    m::p2(a).distance_squared(m::p2(b))
));
holds!(v2_closer_than, v2_closer_than_law, |a: P, t: f64, b: P| {
    m::p2(a).closer_than(t, m::p2(b))
});
holds!(v2_rotate, v2_rotate_law, |a: P, t: f64| m::v2(a).rotate(t));
holds!(v2_approx, v2_approx_law, |a: P, b: P| (
    m::v2(a).approx_eq(m::v2(b)),
    m::v2(a).approx_ne(m::v2(b))
));
holds!(v2_component, v2_component_law, |a: P, i: usize| {
    m::component2(m::v2(a), i)
});
holds!(
    v2_component_mut,
    v2_component_mut_law,
    |a: P, i: usize, x: f64| {
        let mut v = m::v2(a);
        let r = m::set2(&mut v, i, x);
        (r, v)
    }
);
diff!(
    v2_angle_between,
    recorded,
    pin_defect = crate::pin_defects::v2_angle_between,
    |a: P, b: P| m::v2(a).angle_between(m::v2(b))
);
diff!(
    v2_ccw_angle_between,
    recorded,
    pin_defect = crate::pin_defects::v2_ccw_angle_between,
    |a: P, b: P| m::v2(a).ccw_angle_between(m::v2(b))
);
holds!(v2_ops, v2_ops_law, |a: P, b: P| {
    let (x, y) = (m::v2(a), m::v2(b));
    let (mut p, mut q) = (x, x);
    p += y;
    q -= y;
    (-x, x + y, x - y, [p, q], x == y, m::vector2d::Vec2::from(a))
});
holds!(v2_scalar_ops, v2_scalar_ops_law, |a: P, s: f64| {
    let x = m::v2(a);
    let mut r = x;
    r *= s;
    (x * s, x / s, r)
});

crate::diff_recorder!(
    v3_unit_axis_direction,
    v3_between,
    v3_unitize,
    v3_length_and_unit,
    v3_normal_in_plane,
    v3_is_parallel_to,
    v3_alignment,
    v3_with_sense_of,
    v3_is_perpendicular_to,
    v3_project_to_plane,
    v3_project_point_to_plane,
    v3_rotate_project_to_plane,
    v3_rotate_project_point_to_plane,
    v3_perspective_project_to_plane,
    v3_perspective_project_point_to_plane,
    v3_derivative_of_cross_product,
    v3_solve_two_linear_equations,
    v3_is_inside_sector,
    v3_make_unit_ortho_vectors,
    v3_rotate_vec_about_axis,
    v3_unitized_derivative,
    v3_unitized_derivative2,
    v3_unitized_derivative3,
    v3_angle_between,
    v3_signed_unit_angle,
    v3_signed_unit_angle_units,
    v3_ccw_angle_between,
    v3_square_turn,
    v3_is_colinear_with,
    v2_unitize,
    v2_angle_between,
    v2_ccw_angle_between
);
