// Written for solidcorex. Apache-2.0.
//! [`skinned_surface`] (the pin's `create_skinned_surface`) against closed forms: rings of a
//! cylinder and of a cone skin the cylinder and the cone, lines on a plane skin the plane with
//! rails and with flat strips, rings along a straight spine skin the cylinder about it; the
//! sections are the surface's iso-curves at constant `u` by default, and the knot maps send
//! each section's knots onto the first section's domain. The pin's input checks (no sections,
//! parameters not one per section) are typed; its checks for a spine or rails without their
//! parameters are not representable here.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::skinned::{Guides, Rails, SkinnedError, SkinnedOptions, skinned_surface};

type P = [f64; 3];

const AT: [Approach; 2] = [Approach::Above, Approach::Above];

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn free(degree: usize) -> SkinnedOptions<'static> {
    SkinnedOptions {
        guides: Guides::Free { params: None },
        strips: [None, None],
        degree,
        removal: 0.0,
        iso: ParamAxis::U,
        res: res(),
    }
}

/// A segment on the domain `[0, t]`.
fn line_on(a: P, b: P, t: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, t, t]).unwrap(),
        vec![a, b],
        None,
    )
    .unwrap()
}

fn line(a: P, b: P) -> NurbsCurve<3> {
    line_on(a, b, 1.0)
}

/// The circle of radius `r` about the axis through the origin along `axis` (0, 1 or 2), at
/// `h` along it: rational quadratic on nine points.
fn ring(axis: usize, h: f64, r: f64) -> NurbsCurve<3> {
    let s = FRAC_1_SQRT_2;
    let xy = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let points = xy
        .iter()
        .map(|&[a, b]| {
            let mut p = [0.0; 3];
            p[axis] = h;
            p[(axis + 1) % 3] = r * a;
            p[(axis + 2) % 3] = r * b;
            p
        })
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points,
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

/// `f` at an 11 x 11 grid of the surface's domain.
fn grid(s: &NurbsSurface<3>, mut f: impl FnMut([f64; 2], P)) {
    let d = s.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = [
                u.min() + (u.max() - u.min()) * f64::from(i) / 10.0,
                v.min() + (v.max() - v.min()) * f64::from(j) / 10.0,
            ];
            f(uv, s.point(uv, AT).unwrap());
        }
    }
}

fn near(a: P, b: P, tol: f64) -> bool {
    a.iter().zip(&b).all(|(x, y)| (x - y).abs() <= tol)
}

/// Section `k` is the iso-curve at `u = at`: its points at a few of its parameters.
fn on_iso_u(s: &NurbsSurface<3>, c: &NurbsCurve<3>, at: f64) {
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let p = c.point(t, Approach::Above).unwrap();
        let q = s.point([at, t], AT).unwrap();
        assert!(near(p, q, 1e-12), "{p:?} {q:?} at {at} {t}");
    }
}

#[test]
fn needs_sections_and_a_parameter_each() {
    let e = skinned_surface(&[], &free(3)).unwrap_err();
    assert_eq!(e, SkinnedError::NoSections);
    let cs = [ring(2, 0.0, 1.0), ring(2, 1.0, 1.0)];
    let how = SkinnedOptions {
        guides: Guides::Free {
            params: Some(&[0.0]),
        },
        ..free(3)
    };
    assert_eq!(
        skinned_surface(&cs, &how).unwrap_err(),
        SkinnedError::Parameters {
            count: 1,
            sections: 2
        }
    );
    let rail = line([1.0, 0.0, 0.0], [1.0, 0.0, 1.0]);
    let how = SkinnedOptions {
        guides: Guides::Rails {
            rails: Rails::First(&rail),
            params: &[0.0, 0.5, 1.0],
        },
        ..free(3)
    };
    assert!(matches!(
        skinned_surface(&cs, &how),
        Err(SkinnedError::Parameters {
            count: 3,
            sections: 2
        })
    ));
    let how = SkinnedOptions {
        guides: Guides::Spine {
            spine: &rail,
            params: &[0.0],
        },
        ..free(3)
    };
    assert!(matches!(
        skinned_surface(&cs, &how),
        Err(SkinnedError::Parameters { .. })
    ));
}

/// Three rings of one radius skin the cylinder, at degree 2 (3 lowered to the sections less
/// one), the sections the iso-curves at constant `u` (and at constant `v` when asked).
#[test]
fn rings_skin_the_cylinder() {
    let cs = [ring(2, 0.0, 2.0), ring(2, 1.0, 2.0), ring(2, 3.0, 2.0)];
    let out = skinned_surface(&cs, &free(3)).unwrap();
    let s = &out.skinned.surface;
    assert_eq!(s.degree(ParamAxis::U), 2);
    assert!(out.skinned.through <= 1e-9);
    assert_eq!(out.owed, None);
    grid(s, |uv, p| {
        let r = fmath::hypot(p[0], p[1]);
        assert!((r - 2.0).abs() < 1e-9, "radius {r} at {uv:?}");
        assert!((-1e-12..=3.0 + 1e-12).contains(&p[2]));
    });
    let u = s.domain().x_interval();
    on_iso_u(s, &cs[0], u.min());
    on_iso_u(s, &cs[2], u.max());

    let v = skinned_surface(
        &cs,
        &SkinnedOptions {
            iso: ParamAxis::V,
            ..free(3)
        },
    )
    .unwrap();
    assert_eq!(v.skinned.surface, s.swapped());
}

/// Rings whose radius is linear in height skin the cone: `r = 1 + z / 2` everywhere, with the
/// parameters given.
#[test]
fn rings_skin_the_cone() {
    let cs = [ring(2, 0.0, 1.0), ring(2, 2.0, 2.0), ring(2, 4.0, 3.0)];
    let how = SkinnedOptions {
        guides: Guides::Free {
            params: Some(&[0.0, 0.5, 1.0]),
        },
        ..free(2)
    };
    let out = skinned_surface(&cs, &how).unwrap();
    let s = &out.skinned.surface;
    grid(s, |uv, p| {
        let r = fmath::hypot(p[0], p[1]);
        assert!((r - (1.0 + p[2] / 2.0)).abs() < 1e-9, "{r} at {p:?} {uv:?}");
    });
    on_iso_u(s, &cs[1], 0.5);
}

/// Lines in the plane `y = 0` with a rail through their first points (and a second through
/// their last, on another domain): the plane, the rails on its sides; the sections at their
/// rail parameters.
#[test]
fn rails_keep_the_plane() {
    let cs = [
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        line([0.0, 0.0, 1.0], [1.5, 0.0, 1.0]),
        line([0.0, 0.0, 2.0], [2.0, 0.0, 2.0]),
    ];
    let first = line([0.0, 0.0, 0.0], [0.0, 0.0, 2.0]);
    let second = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 4.0, 4.0, 4.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.5, 0.0, 1.0], [2.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    let second_unit = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        second.points().to_vec(),
        None,
    )
    .unwrap();
    let params = [0.0, 0.5, 1.0];
    for rails in [
        Rails::First(&first),
        Rails::Second(&second_unit),
        Rails::Both(&first, &second),
    ] {
        let how = SkinnedOptions {
            guides: Guides::Rails {
                rails,
                params: &params,
            },
            ..free(2)
        };
        let out = skinned_surface(&cs, &how).unwrap();
        let s = &out.skinned.surface;
        grid(s, |uv, p| {
            assert!(p[1].abs() < 1e-12, "{p:?} at {uv:?}");
            // between the lines x = 0 and x = 1 + z / 2
            assert!(p[0] >= -1e-12 && p[0] <= 1.0 + p[2] / 2.0 + 1e-12, "{p:?}");
        });
        for (c, &t) in cs.iter().zip(&params) {
            on_iso_u(s, c, t);
        }
        // the first rail along the surface's v = v_min side
        if matches!(rails, Rails::Second(_)) {
            continue;
        }
        for i in 0..=8 {
            let t = f64::from(i) / 8.0;
            let p = s.point([t, 0.0], AT).unwrap();
            assert!(near(p, [0.0, 0.0, 2.0 * t], 1e-12), "{rails:?} {p:?}");
        }
    }
}

/// The plane strip whose `v = v_min` side lies on `c`, reaching out by `d`.
fn flat_strip(c: &NurbsCurve<3>, d: P) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for p in c.points() {
        pts.push(*p);
        pts.push([p[0] + d[0], p[1] + d[1], p[2] + d[2]]);
    }
    let n = c.points().len();
    NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// Lines in the plane `z = 0` with flat strips in it at the first and last: the skin stays
/// in the plane, through the sections.
#[test]
fn flat_strips_keep_the_plane() {
    let cs = [
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        line([0.0, 1.0, 0.0], [1.0, 1.5, 0.0]),
        line([0.0, 2.0, 0.0], [1.0, 2.0, 0.0]),
    ];
    let a = flat_strip(&cs[0], [0.0, -1.0, 0.0]);
    let b = flat_strip(&cs[2], [0.0, 1.0, 0.0]);
    for strips in [[Some(&a), None], [None, Some(&b)], [Some(&a), Some(&b)]] {
        let how = SkinnedOptions { strips, ..free(3) };
        let out = skinned_surface(&cs, &how).unwrap();
        assert!(out.skinned.through <= 1e-9);
        let s = &out.skinned.surface;
        grid(s, |uv, p| assert!(p[2].abs() < 1e-12, "{p:?} at {uv:?}"));
        let u = s.domain().x_interval();
        on_iso_u(s, &cs[0], u.min());
        on_iso_u(s, &cs[2], u.max());
    }
}

/// A rail and a strip: with three sections, the rail is raised to cubic (four constraints) and
/// its knots are the skin's across; the skin stays in the plane on the rail.
#[test]
fn a_rail_and_a_strip_keep_the_plane() {
    let cs = [
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        line([0.0, 1.0, 0.0], [1.0, 1.5, 0.0]),
        line([0.0, 2.0, 0.0], [1.0, 2.0, 0.0]),
    ];
    let rail = line([0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    let a = flat_strip(&cs[0], [0.0, -1.0, 0.0]);
    let how = SkinnedOptions {
        guides: Guides::Rails {
            rails: Rails::First(&rail),
            params: &[0.0, 0.5, 1.0],
        },
        strips: [Some(&a), None],
        ..free(1)
    };
    let out = skinned_surface(&cs, &how).unwrap();
    let s = &out.skinned.surface;
    assert_eq!(s.degree(ParamAxis::U), 3);
    assert_eq!(
        s.knots(ParamAxis::U),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
    );
    grid(s, |uv, p| assert!(p[2].abs() < 1e-12, "{p:?} at {uv:?}"));
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let p = s.point([t, 0.0], AT).unwrap();
        assert!(near(p, [0.0, 2.0 * t, 0.0], 1e-12), "{p:?}");
    }
}

/// Circles drawn in the frame's `y z` plane, placed along a straight spine on `x`: the
/// cylinder of their radius about it, owing the carried frame.
#[test]
fn rings_along_a_straight_spine_skin_the_cylinder() {
    let spine = line([0.0, 0.0, 0.0], [3.0, 0.0, 0.0]);
    for count in [2_usize, 3, 4] {
        let cs: Vec<_> = (0..count).map(|_| ring(0, 0.0, 1.5)).collect();
        let params: Vec<f64> = (0..count).map(|k| k as f64 / (count - 1) as f64).collect();
        let how = SkinnedOptions {
            guides: Guides::Spine {
                spine: &spine,
                params: &params,
            },
            ..free(3)
        };
        let out = skinned_surface(&cs, &how).unwrap();
        assert_eq!(out.owed, Some(Owed::SpineFrame));
        grid(&out.skinned.surface, |uv, p| {
            let r = fmath::hypot(p[1], p[2]);
            assert!((r - 1.5).abs() < 1e-9, "{count}: radius {r} at {uv:?}");
            assert!((-1e-9..=3.0 + 1e-9).contains(&p[0]), "{p:?}");
        });
    }
}

/// A half circle of radius `r` about the origin in the plane `z = 0`, from `(r, 0, 0)` towards
/// `+y`, on the domain `[0, 1]`: rational quadratic on five points.
fn half_circle(r: f64) -> NurbsCurve<3> {
    let s = FRAC_1_SQRT_2;
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [r, 0.0, 0.0],
            [r, r, 0.0],
            [0.0, r, 0.0],
            [-r, r, 0.0],
            [-r, 0.0, 0.0],
        ],
        Some(vec![1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

/// TG148: circles of radius 1 drawn in the frame's `y z` plane (the spine's tangent on `x`),
/// placed along a half circle of radius 3 in `z = 0`: the skin is a torus segment, so a point
/// of it is `1` from the spine's circle, `hypot(hypot(x, y) - 3, z) = 1`, and the first and last
/// sections lie exactly on it at their ends of the skin. The placed sections ride the Sampled
/// carried frame (`Owed::SpineFrame`), so the middle of the skin holds the torus only to the
/// skin's own interpolation error (measured 2.4e-4 with 17 sections; the spine skin's unit test
/// `rational_profiles_placed_round_a_circle_spine_skin_a_torus` holds the same 5e-4 for its end
/// derivatives). A frame
/// that turned about the spine's tangent (the circles are round) cannot move a point off it, but
/// one that left the tangent would: the points then leave the torus by far more.
#[test]
fn rings_along_a_circular_spine_skin_a_torus() {
    let (big, small) = (3.0, 1.0);
    let spine = half_circle(big);
    let count = 17_usize;
    let cs: Vec<_> = (0..count).map(|_| ring(0, 0.0, small)).collect();
    let params: Vec<f64> = (0..count).map(|k| k as f64 / (count - 1) as f64).collect();
    let how = SkinnedOptions {
        guides: Guides::Spine {
            spine: &spine,
            params: &params,
        },
        ..free(3)
    };
    let out = skinned_surface(&cs, &how).unwrap();
    assert_eq!(out.owed, Some(Owed::SpineFrame));
    let off_torus = |p: P| (fmath::hypot(fmath::hypot(p[0], p[1]) - big, p[2]) - small).abs();
    let mut worst: f64 = 0.0;
    grid(&out.skinned.surface, |_, p| worst = worst.max(off_torus(p)));
    assert!(worst < 5e-4, "worst distance off the torus {worst}");
    // The skin runs along the half circle: its section at the start is at the circle's start,
    // its section at the end at the circle's end, each a unit circle about its centre.
    let sur = &out.skinned.surface;
    let d = sur.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    for (at, centre) in [(u.min(), [big, 0.0, 0.0]), (u.max(), [-big, 0.0, 0.0])] {
        for i in 0..=16 {
            let t = v.min() + (v.max() - v.min()) * f64::from(i) / 16.0;
            let p = sur.point([at, t], AT).unwrap();
            assert!(off_torus(p) < 1e-9, "end section {p:?}");
            let r = fmath::hypot(fmath::hypot(p[0] - centre[0], p[1] - centre[1]), p[2]);
            assert!((r - small).abs() < 1e-9, "section radius {r} at {at}");
        }
    }
}

/// Each section's distinct knots and their value on the first section's domain: the affine
/// map, ends exact.
#[test]
fn knot_maps_onto_the_first_domain() {
    let cs = [
        line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        line_on([0.0, 0.0, 1.0], [1.0, 0.0, 1.0], 4.0),
    ];
    let out = skinned_surface(&cs, &free(1)).unwrap();
    assert_eq!(
        out.section_maps,
        vec![vec![(0.0, 0.0), (1.0, 1.0)], vec![(0.0, 0.0), (4.0, 1.0)]]
    );
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![2.0, 2.0, 3.0, 6.0, 6.0]).unwrap(),
        vec![[0.0, 0.0, 2.0], [0.5, 0.0, 2.0], [1.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    let cs = [cs[0].clone(), cs[1].clone(), c];
    let out = skinned_surface(&cs, &free(2)).unwrap();
    assert_eq!(
        out.section_maps[2],
        vec![(2.0, 0.0), (3.0, 0.25), (6.0, 1.0)]
    );
}

/// A rational section the skin reparametrises to meet two rails of different weights (the
/// pin's #24894 `two_rails_with_distinct_weights_keep_multispan_sections`): its knot map
/// follows the Moebius map, so the inner knot `1/2` goes to `1 / (1 + e)` with
/// `e = w_left^(-1/2)`, where the sections' ends at the rails' ends keep theirs.
#[test]
fn knot_maps_follow_a_section_moved_onto_its_rails_weights() {
    let w = 0.99965;
    let left = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 3.0], [0.0, 0.0, 6.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let right = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[3.0, 0.0, 0.0], [3.0, 0.0, 3.0], [3.0, 0.0, 6.0]],
        None,
    )
    .unwrap();
    let ts = [0.0, 0.2, 0.65, 1.0];
    let cs: Vec<NurbsCurve<3>> = ts
        .iter()
        .map(|&t| {
            let a = left.point(t, Approach::Below).unwrap();
            let b = right.point(t, Approach::Below).unwrap();
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
                vec![a, [1.0, 0.5, b[2]], [2.0, -0.3, b[2]], b],
                None,
            )
            .unwrap()
        })
        .collect();
    let how = SkinnedOptions {
        guides: Guides::Rails {
            rails: Rails::Both(&left, &right),
            params: &ts,
        },
        ..free(3)
    };
    let out = skinned_surface(&cs, &how).unwrap();
    for (map, &t) in out.section_maps.iter().zip(&ts) {
        let e = (1.0 + 2.0 * t * (1.0 - t) * (w - 1.0)).sqrt().recip();
        assert_eq!(map.len(), 3, "{map:?}");
        assert_eq!((map[0], map[2]), ((0.0, 0.0), (1.0, 1.0)), "{map:?}");
        assert_eq!(map[1].0, 0.5);
        assert!((map[1].1 - 1.0 / (1.0 + e)).abs() < 1e-12, "{t}: {map:?}");
    }
    assert_ne!(out.section_maps[1][1].1, 0.5);
}
