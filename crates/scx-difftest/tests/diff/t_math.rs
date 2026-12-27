// Written for solidcorex. Apache-2.0.
//! `math.rs`: scalar helpers, the affine map (the pin's row-vector `Transform`) and the 2D
//! sketch helpers.

use crate::harness::{Law, List, want};
use crate::{diff, holds};

type V = [f64; 3];
type P = [f64; 2];
type M = [[f64; 4]; 4];

// The pin's sampling half-size, `SM_BOUNDED_INFINITE_PARAM` (33), as scx's `Clamp::Sample` rule
// (scx has no end marker, so no `is_infinite_param`).
holds!(clamp_sample, sample_half_width, || {
    scx_num::domain::Clamp::Sample.half_width()
});
// A parameter domain's working range against the pin's `ApproximateUnbounded(0, half)` on the
// extent whose missing ends are `SM_INFINITE_PARAMETER`: kind 0 has no end, 1 runs from `a`, 2
// up to `a`, 3 is `[a, b]`. The rule is `Clamp::Sample` (the pin's 33) or `Clamp::Linear` of
// reach `h`. An end the pin cannot hold (not finite, or its marker) is no domain on both sides.
diff!(
    domain_working,
    recorded,
    pin_defect = crate::pin_defects::domain_working,
    |kind: usize, a: f64, b: f64, h: f64, sample: bool| {
        use scx_num::domain::{Clamp, ParamDomain, Reach};
        let rule = if sample {
            Some(Clamp::Sample)
        } else {
            Reach::new(h).map(Clamp::Linear)
        };
        let domain = crate::facade::plain_ends(&[a, b])
            .then(|| match kind % 4 {
                0 => Some(ParamDomain::Unbounded),
                1 => ParamDomain::at_least(a),
                2 => ParamDomain::at_most(a),
                _ => scx_num::extent1d::Extent1d::new(a, b).map(ParamDomain::Bounded),
            })
            .flatten();
        rule.zip(domain).map(|(r, d)| {
            let e = d.working(r);
            (e.min(), e.max())
        })
    },
    {
        use solidcore::geom::extent1d::Extent1d;
        use solidcore::math::{BOUNDED_INFINITE_PARAM, INFINITE_PARAMETER as MARK};
        let half = if sample {
            Some(BOUNDED_INFINITE_PARAM)
        } else {
            (h.is_finite() && h > 0.0).then_some(h)
        };
        let ends = crate::facade::plain_ends(&[a, b])
            .then(|| match kind % 4 {
                0 => Some((-MARK, MARK)),
                1 => Some((a, MARK)),
                2 => Some((-MARK, a)),
                _ => (a <= b).then_some((a, b)),
            })
            .flatten();
        half.zip(ends).map(|(h, (lo, hi))| {
            let e = Extent1d::from_min_max(lo, hi).approximate_unbounded(0.0, h);
            (e.min(), e.max())
        })
    }
);
// A frame from an origin, an axis and a reference direction against the pin's
// `SetSTEPCanonical`: the axes, and a point mapped from frame coordinates (`TransformPoint`).
diff!(
    frame_new,
    recorded,
    pin_defect = crate::pin_defects::frame_new,
    |o: V, z: V, h: V, q: V| {
        let a = |v: scx_num::vector3d::Vec3| [v.x, v.y, v.z];
        scx_num::frame::Frame::new(m::p3(o), m::v3(z), m::v3(h)).map(|f| {
            let p = f.to_affine().apply(m::p3(q));
            ([a(*f.x()), a(*f.y()), a(*f.z())], [p.x, p.y, p.z])
        })
    },
    {
        let a = |v: solidcore::geom::vector3d::Vec3| [v.x, v.y, v.z];
        let mut f = solidcore::geom::axis2_placement::Axis2Placement::IDENTITY;
        f.set_step_canonical(m::p3(o), m::v3(z), m::v3(h))
            .ok()
            .map(|()| {
                let p = f.transform_point(m::p3(q));
                ([a(f.x_axis()), a(f.y_axis()), a(f.z_axis())], a(p))
            })
    }
);
holds!(max2, extreme::max2, |a: f64, b: f64| m::math::max2(a, b));
holds!(min2, extreme::min2, |a: f64, b: f64| m::math::min2(a, b));
holds!(max3, extreme::max3, |a: f64, b: f64, c: f64| m::math::max3(
    a, b, c
));
holds!(min3, extreme::min3, |a: f64, b: f64, c: f64| m::math::min3(
    a, b, c
));
holds!(max4, extreme::max4, |a: f64, b: f64, c: f64, d: f64| {
    m::math::max4(a, b, c, d)
});
holds!(min4, extreme::min4, |a: f64, b: f64, c: f64, d: f64| {
    m::math::min4(a, b, c, d)
});
holds!(rad_to_deg, degrees, |a: f64| m::math::rad_to_deg(a));
// `det3` is `pub(crate)` at the pin: no solidcore counterpart to call (see 52-num-move.md).

diff!(tr_translation, recorded, |d: V| m::Map::translation(m::v3(
    d
)));
diff!(tr_default, recorded, || <m::Map as Default>::default());
diff!(tr_from_axes, recorded, |a: V, b: V, c: V, d: V| {
    m::Map::from_axes(m::v3(a), m::v3(b), m::v3(c), m::p3(d))
});
diff!(tr_axes, recorded, |t: M| {
    let t = m::mt(t);
    (t.x_axis(), t.y_axis(), t.z_axis(), t.translation_part())
});
// The pin's matrix read whole: scx refuses a projective column, the pin holds it.
diff!(
    tr_try_from,
    recorded,
    |t: M| m::Map::try_from(t).ok(),
    (t[0][3] == 0.0 && t[1][3] == 0.0 && t[2][3] == 0.0 && t[3][3] == 1.0)
        .then_some(m::math::Transform { m: t })
);
diff!(
    tr_concat,
    recorded,
    pin_defect = crate::pin_defects::tr_concat,
    |a: M, b: M| m::mt(b) * m::mt(a),
    m::mt(a).concat(&m::mt(b))
);
diff!(
    tr_transform_point,
    recorded,
    |t: M, p: V| m::mt(t).apply(m::p3(p)),
    m::mt(t).transform_point(m::p3(p))
);
diff!(
    tr_transform_points,
    recorded,
    |t: M, p: V, q: V| [p, q].map(|a| m::mt(t).apply(m::p3(a)).to_array()),
    {
        let mut pts = [p, q];
        m::mt(t).transform_points(&mut pts);
        pts
    }
);
// The box spanned by `a` and `b`; the pin takes its two corners, scx the box.
diff!(
    tr_transformed_box,
    recorded,
    |t: M, a: V, b: V| m::e3([a[0], a[1], a[2], b[0], b[1], b[2]])
        .and_then(|e| m::mt(t).transformed_box(e)),
    m::e3([a[0], a[1], a[2], b[0], b[1], b[2]])
        .map(|e| m::mt(t).transformed_box(e.min(), e.max()))
        .and_then(|(lo, hi)| m::extent3d::Extent3d::from_corners(lo, hi))
);
diff!(
    tr_row_lengths,
    recorded,
    pin_defect = crate::pin_defects::tr_row_lengths,
    |t: M| m::mt(t).axis_lengths(),
    m::mt(t).row_lengths()
);
diff!(
    tr_is_regular,
    recorded,
    pin_defect = crate::pin_defects::tr_is_regular,
    |t: M, r: f64| m::mt(t).is_regular(r)
);
// scx dropped the projective tolerance `b`, which an affine map always passes when it is
// finite and positive.
diff!(
    tr_is_rigid,
    recorded,
    |t: M, a: f64, b: f64| m::mt(t).is_rigid(a) && b.is_finite() && b > 0.0,
    m::mt(t).is_rigid(a, b)
);
diff!(
    tr_plane_motion,
    recorded,
    |t: M, o: V, x: V, y: V, tol: f64, id: f64| m::mt(t).plane_motion(
        m::p3(o),
        m::v3(x),
        m::v3(y),
        tol,
        id
    )
);
diff!(
    tr_orthonormal_frame,
    recorded,
    pin_defect = crate::pin_defects::tr_orthonormal_frame,
    |a: V, b: V| m::math::orthonormal_frame(m::v3(a), m::v3(b)),
    m::Map::orthonormal_frame(m::v3(a), m::v3(b))
);
diff!(
    tr_axis_squared_frame,
    recorded,
    pin_defect = crate::pin_defects::tr_axis_squared_frame,
    |a: V, b: V, n: f64| m::math::axis_squared_frame(m::v3(a), m::v3(b), n),
    m::Map::axis_squared_frame(m::v3(a), m::v3(b), n)
);
diff!(tr_rigid_plane_axes, recorded, |t: M, a: V, b: V| m::mt(t)
    .rigid_plane_axes(m::v3(a), m::v3(b)));
diff!(
    tr_rigid_plane_through,
    recorded,
    |t: M, a: V, b: V, c: V| m::mt(t).rigid_plane_through(m::p3(a), m::p3(b), m::p3(c))
);
diff!(
    tr_transform_vector,
    recorded,
    |t: M, v: V| m::mt(t).apply_vec(m::v3(v)),
    m::mt(t).transform_vector(m::v3(v))
);
diff!(
    tr_transform_line,
    recorded,
    |t: M, p: V, v: V| m::mt(t).apply_line(m::p3(p), m::v3(v)),
    m::mt(t).transform_line(m::p3(p), m::v3(v))
);
diff!(
    tr_transform_canonical_axis,
    recorded,
    |t: M, p: V, v: V| m::mt(t).apply_axis(m::p3(p), m::v3(v)),
    m::mt(t).transform_canonical_axis(m::p3(p), m::v3(v))
);
diff!(tr_pivot_displacement, recorded, |t: M, p: V| m::mt(t)
    .pivot_displacement(m::v3(p)));
diff!(
    tr_rotation,
    recorded,
    pin_defect = crate::pin_defects::tr_rotation,
    |p: V, a: V, ang: f64| m::Map::rotation(m::p3(p), m::v3(a), ang)
);
diff!(tr_uniform_scaling, recorded, |p: V, f: f64| {
    m::Map::uniform_scaling(m::p3(p), f)
});
diff!(
    tr_reflection,
    recorded,
    pin_defect = crate::pin_defects::tr_reflection,
    |p: V, n: V| m::Map::reflection(m::p3(p), m::v3(n))
);
diff!(
    tr_into_plane_frame,
    recorded,
    pin_defect = crate::pin_defects::tr_into_plane_frame,
    |p: V, x: V, y: V| m::Map::into_plane_frame(m::p3(p), m::v3(x), m::v3(y))
);
diff!(
    tr_inverse,
    recorded,
    |t: M| m::mt(t).inverse(),
    m::mt(t).inverse().ok()
);
diff!(tr_eq, recorded, |t: M, u: M| {
    let (a, b) = (m::mt(t), m::mt(u));
    (a == b, a)
});

diff!(
    rect_of_aspect,
    recorded,
    |a: V, b: V, c: Option<V>, n: V, asp: f64| {
        m::math::rect_of_aspect(m::p3(a), m::p3(b), c.map(m::p3), m::v3(n), asp)
    }
);
diff!(fit_aspect, recorded, |a: V, b: V, c: V, asp: f64| {
    m::math::fit_aspect(m::p3(a), m::p3(b), m::p3(c), asp)
});
diff!(
    offset_quad,
    recorded,
    pin_defect = crate::pin_defects::offset_quad,
    |a: V, b: V, c: V, d: V, l: f64| {
        m::math::offset_quad([m::p3(a), m::p3(b), m::p3(c), m::p3(d)], l)
    }
);
diff!(
    parallelogram_point,
    recorded,
    |c: V, u: V, v: V, s: f64, t: f64| {
        m::math::parallelogram_point(m::p3(c), m::v3(u), m::v3(v), s, t)
    }
);
diff!(
    box_extent_along,
    recorded,
    pin_defect = crate::pin_defects::box_extent_along,
    |a: V, b: V, t: M, ax: V| {
        m::math::box_extent_along(m::p3(a), m::p3(b), &m::mt(t), m::v3(ax))
    }
);
diff!(
    axis_along_own_axes,
    recorded,
    pin_defect = crate::pin_defects::axis_along_own_axes,
    |t: M, ax: V| m::math::axis_along_own_axes(&m::mt(t), m::v3(ax))
);
diff!(
    plane_offset_square_to,
    recorded,
    pin_defect = crate::pin_defects::plane_offset_square_to,
    |t: M, o: V, n: V, ax: V| {
        m::math::plane_offset_square_to(&m::mt(t), m::p3(o), m::v3(n), m::v3(ax))
    }
);
diff!(
    centroid_and_mean_radius,
    recorded,
    pin_defect = crate::pin_defects::centroid_and_mean_radius,
    |l: List<P>| {
        let pts: Vec<_> = l.0.iter().map(|&p| m::p2(p)).collect();
        m::math::centroid_and_mean_radius(&pts)
    }
);
/// Point sets whose distance sums overflow (the random pools do not draw them).
const CENTROID_EDGES: &[&[P]] = &[
    &[[f64::MAX, 0.0], [-f64::MAX, 0.0]],
    &[[f64::MAX, f64::MAX], [-f64::MAX, -f64::MAX]],
    &[[f64::MAX, 0.0], [-f64::MAX, 0.0], [0.0, 0.0]],
];
diff!(centroid_and_mean_radius_overflow, recorded, |i: usize| {
    CENTROID_EDGES.get(i).map(|l| {
        let pts: Vec<_> = l.iter().map(|&p| m::p2(p)).collect();
        m::math::centroid_and_mean_radius(&pts)
    })
});
// The 2D arc helpers: scx refuses with typed causes decided exactly where the pin uses
// floors (`pin_arc`); each scx body is mapped to the pin's shape, so the two compare.
diff!(
    unit_2d,
    recorded,
    pin_defect = crate::pin_arc::unit_2d,
    |v: P| m::math::unit_2d(v)
);
diff!(
    unit_between_2d,
    recorded,
    pin_defect = crate::pin_arc::unit_between_2d,
    |a: P, b: P| m::math::unit_between_2d(a, b).ok(),
    m::math::unit_between_2d(a, b)
);
diff!(
    left_normal_between_2d,
    recorded,
    pin_defect = crate::pin_arc::left_normal_between_2d,
    |a: P, b: P| m::math::left_normal_between_2d(a, b).ok(),
    m::math::left_normal_between_2d(a, b)
);
diff!(
    tangent_arc_centre_2d,
    recorded,
    pin_defect = crate::pin_arc::tangent_arc_centre_2d,
    |a: P, b: P, d: P| {
        m::math::tangent_arc_centre_2d(a, b, crate::pin_arc::unit_dir(d))
            .ok()
            .map(|c| (c.centre, c.radius))
    },
    m::math::tangent_arc_centre_2d(a, b, crate::pin_arc::unit_dir(d))
);
diff!(
    bisector_centre_2d,
    recorded,
    pin_defect = crate::pin_arc::bisector_centre_2d,
    |a: P, b: P, p: P| m::math::bisector_centre_2d(a, b, p).ok().map(|c| c.point),
    m::math::bisector_centre_2d(a, b, p)
);
// The pin answers `false` where `p` is on the centre: scx's `Coincident`.
diff!(
    is_square_to_radius_2d,
    recorded,
    pin_defect = crate::pin_arc::is_square_to_radius_2d,
    |c: P, p: P, d: P| {
        match m::math::is_square_to_radius_2d(c, p, crate::pin_arc::unit_dir(d)) {
            Ok(b) => Some(b),
            Err(m::math::ArcRefusal::Coincident) => Some(false),
            Err(_) => None,
        }
    },
    Some(m::math::is_square_to_radius_2d(
        c,
        p,
        crate::pin_arc::unit_dir(d)
    ))
);
diff!(
    circumcentre_2d,
    recorded,
    pin_defect = crate::pin_arc::circumcentre_2d,
    |a: P, b: P, c: P| m::math::circumcentre_2d(a, b, c).ok().map(|c| c.point),
    m::math::circumcentre_2d(a, b, c)
);
diff!(
    three_point_circle_2d,
    recorded,
    pin_defect = crate::pin_defects::three_point_circle_2d,
    |a: P, b: P, c: P| {
        m::math::three_point_circle_2d(a, b, c)
            .ok()
            .map(|a| (a.circle.centre, a.circle.radius, a.sweep))
    },
    m::math::three_point_circle_2d(a, b, c)
);
diff!(
    arc_third_point_2d,
    recorded,
    pin_defect = crate::pin_arc::arc_third_point_2d,
    |a: P, b: P, h: P, r: Option<f64>, sw: Option<f64>| {
        m::math::arc_third_point_2d(a, b, h, r, sw)
            .ok()
            .map(|c| c.point)
    },
    m::math::arc_third_point_2d(a, b, h, r, sw)
);

holds!(constants, constant_values, || [
    m::math::PI,
    m::math::HALF_PI,
    m::math::THREE_HALF_PI,
    m::math::TWO_PI,
    m::math::SQRT3,
    m::math::EFF_ZERO,
    m::math::EFF_ZERO_SQ,
    m::math::EFF_ZERO_SQRT,
    m::math::EFF_ZERO_PARAM,
    m::math::EFF_ZERO_DEG,
    m::math::EFF_ZERO_RAD,
    m::math::BIG_DOUBLE,
]);

crate::diff_recorder!(
    domain_working,
    frame_new,
    tr_translation,
    tr_default,
    tr_from_axes,
    tr_axes,
    tr_try_from,
    tr_concat,
    tr_transform_point,
    tr_transform_points,
    tr_transformed_box,
    tr_row_lengths,
    tr_is_regular,
    tr_is_rigid,
    tr_plane_motion,
    tr_orthonormal_frame,
    tr_axis_squared_frame,
    tr_rigid_plane_axes,
    tr_rigid_plane_through,
    tr_transform_vector,
    tr_transform_line,
    tr_transform_canonical_axis,
    tr_pivot_displacement,
    tr_rotation,
    tr_uniform_scaling,
    tr_reflection,
    tr_into_plane_frame,
    tr_inverse,
    tr_eq,
    rect_of_aspect,
    fit_aspect,
    offset_quad,
    parallelogram_point,
    box_extent_along,
    axis_along_own_axes,
    plane_offset_square_to,
    centroid_and_mean_radius,
    centroid_and_mean_radius_overflow,
    unit_2d,
    unit_between_2d,
    left_normal_between_2d,
    tangent_arc_centre_2d,
    bisector_centre_2d,
    is_square_to_radius_2d,
    circumcentre_2d,
    three_point_circle_2d,
    arc_third_point_2d,
);

// --- Truths (80 QK12b).

/// `Clamp::Sample`'s half-width is the documented `SM_BOUNDED_INFINITE_PARAM`, 33.
fn sample_half_width() -> Law<(), f64> {
    Law::new("the documented sampling half-size, 33", |_, &h| {
        if h.to_bits() == 33.0f64.to_bits() {
            Ok(())
        } else {
            Err(format!("{h}"))
        }
    })
}

/// The extremes of two to four numbers: the largest (smallest) operand that is not NaN, NaN
/// only when every operand is (`pin_truths`'s oracle, a total one, at the default tolerance).
mod extreme {
    use crate::harness::{Law, Out, Tol, want};

    fn agrees<A>(a: &A, got: f64, truth: fn(&A) -> Out) -> Result<(), String> {
        let w = truth(a);
        if Tol::DEFAULT.agree(&want(got), &w) {
            Ok(())
        } else {
            Err(format!("the truth is {w:?}"))
        }
    }
    macro_rules! extreme {
        ($($n:ident: $t:ty),*) => {$(
            pub fn $n() -> Law<$t, f64> {
                Law::new("the extreme of the operands that are not NaN", |a, &x| {
                    agrees(a, x, crate::pin_truths::$n().truth)
                })
            }
        )*};
    }
    extreme!(
        max2: (f64, f64),
        min2: (f64, f64),
        max3: (f64, f64, f64),
        min3: (f64, f64, f64),
        max4: (f64, f64, f64, f64),
        min4: (f64, f64, f64, f64)
    );
}

/// `rad_to_deg` is its documented `a * (180 / PI)`, to the bit.
fn degrees() -> Law<(f64,), f64> {
    Law::new("a * (180 / PI)", |&(a,), &d| {
        let w = a * (180.0 / std::f64::consts::PI);
        if want(d) == want(w) {
            Ok(())
        } else {
            Err(format!("{w}"))
        }
    })
}

/// Each constant is the double nearest its definition: the circle constants and `sqrt 3`
/// from `std` (correctly rounded) or their decimal expansions, the zero tolerances their
/// documented values.
fn constant_values() -> Law<(), [f64; 12]> {
    Law::new("each constant is its definition", |_, got| {
        let want: [f64; 12] = [
            std::f64::consts::PI,
            std::f64::consts::FRAC_PI_2,
            // 3 pi / 2 = 4.712388980384689857693965074919254326295754099062658731462...
            4.712_388_980_384_689_857_693_965_074_919_254_326_295_754,
            std::f64::consts::TAU,
            3.0f64.sqrt(),
            1e-12,
            1e-24,
            1e-6,
            scx_num::consts::EPS_PARAM,
            1e-4,
            1e-4 * std::f64::consts::PI / 180.0,
            1e20,
        ];
        let bad: Vec<usize> = (0..12)
            .filter(|&i| got[i].to_bits() != want[i].to_bits())
            .collect();
        if bad.is_empty() {
            Ok(())
        } else {
            Err(format!("constants {bad:?} differ from {want:?}"))
        }
    })
}
