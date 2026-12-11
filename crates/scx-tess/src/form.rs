// Written for solidcorex. Apache-2.0.
//! The forms a display plan draws its faces on (research 94 §5-§6, the pin's `EvalSurface`
//! and `eval_surface`): a face's surface as the GPU evaluates it, in the face's own `uv`.
//!
//! [`form_of`]: the form of a face's surface over the box of its nodes. The forms themselves
//! (`PlanSurface`, `Form`, `NoForm` and the display limits) are scx-tess-model's, re-exported
//! here; see that module for the one rule they follow.

use std::sync::Arc;

use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{NetProof, Surface};

pub use scx_tess_model::form::*;

/// The form of a face on `surface` whose nodes' `uv` lie in `over` (the exact box of them,
/// unpadded, so a collapsed side's `uv` is the net's end knot), for a plan whose spec's
/// chord is `chord` (mm).
///
/// # Errors
///
/// [`NoForm`], as its variants say.
pub fn form_of(surface: &Surface, over: &Extent2d, chord: f64) -> Result<Form, NoForm> {
    let exact = |net: NurbsSurface<3>| Form::nurbs(Arc::new(net), 0.0, None);
    match surface {
        Surface::Plane(p) => {
            let f = p.frame();
            Ok(Form {
                surface: PlanSurface::Plane {
                    origin: f.origin(),
                    du: *f.x(),
                    dv: *f.y(),
                },
                gap: 0.0,
                owed: None,
            })
        }
        Surface::Nurbs(n) => Form::nurbs(Arc::clone(n), 0.0, None),
        Surface::Procedural(p) => {
            if let Some(net) = p.exact_shared_net() {
                return Form::nurbs(Arc::clone(net), 0.0, None);
            }
            match p.to_nurbs(over) {
                Ok(net) => exact(net),
                Err(scx_surface::SurfaceError::Procedural(
                    scx_surface::ProceduralError::Inexact { .. },
                )) => {
                    let (net, bound) = p.net_over(over).ok_or(NoForm::NoNet)?;
                    if bound
                        .partial_cmp(&chord)
                        .is_none_or(core::cmp::Ordering::is_gt)
                    {
                        return Err(NoForm::OverChord { bound });
                    }
                    let owed = match p.proof() {
                        NetProof::Certified { .. } => None,
                        NetProof::Unproven { .. } | NetProof::Deferred { .. } => {
                            Some(Owed::DisplayNet)
                        }
                    };
                    Form::nurbs(Arc::clone(net), bound, owed)
                }
                Err(_) => Err(NoForm::NoNet),
            }
        }
        other => {
            // A face whose nodes run more than a period round a closed direction (a cylinder
            // face whose `u` goes on past a turn, as a record may give it) is drawn on the net
            // of one whole period, closed there, which the shader reads its nodes on after
            // wrapping them in (PF2881); its surface has no net over more than a turn.
            let d = other.domain();
            let mut window = *over;
            let mut wraps = Vec::new();
            for (axis, dom, e) in [
                (ParamAxis::U, d.u, over.x_interval()),
                (ParamAxis::V, d.v, over.y_interval()),
            ] {
                if let ParamDomain::Periodic { period, base, .. } = dom
                    && e.length() > period
                    && let Some(turn) = Extent1d::new(base, base + period)
                {
                    window = match axis {
                        ParamAxis::U => window.with_x_interval(turn),
                        ParamAxis::V => window.with_y_interval(turn),
                    };
                    wraps.push(axis);
                }
            }
            let mut net = other.to_nurbs(&window).map_err(|_| NoForm::NoNet)?;
            for axis in wraps {
                net = net.with_period(axis).map_err(|_| NoForm::NoNet)?;
            }
            exact(net)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::Approach;
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn uv_box(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
        Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
    }

    /// The form's point and normal at a grid of `uv` over `over` equal the surface's, the
    /// point within `tol` and the normals within a millionth of a radian, up to one sign
    /// for the whole face (the plan's `flip`).
    fn agrees(surface: &Surface, over: &Extent2d, tol: f64) {
        let form = form_of(surface, over, 0.01).unwrap();
        assert_eq!(form.gap, 0.0);
        assert_eq!(form.owed, None);
        let (lo, hi) = (over.min(), over.max());
        let mut sign = None;
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
                );
                let want = surface.point(uv);
                let Some((at, n)) = form.surface.point_normal(uv) else {
                    // A pole: no normal from the partials, as the shader finds.
                    let (p, ..) = form.surface.derivs(uv).unwrap();
                    assert!((p - want).length() < tol, "{uv:?}");
                    continue;
                };
                assert!((at - want).length() < tol, "{uv:?}: {at:?} {want:?}");
                let m = surface.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let s = *sign.get_or_insert_with(|| n.dot(m).signum());
                assert!((n * s - m).length() < 1e-6, "{uv:?}: {n:?} {m:?}");
            }
        }
    }

    /// The pin's `plane_point_and_normal`: a plane's form is its frame.
    #[test]
    fn plane_point_and_normal() {
        let f = Frame::from_axes(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let s = Surface::Plane(Plane::new(f));
        let form = form_of(&s, &uv_box(-5.0, -5.0, 5.0, 5.0), 0.01).unwrap();
        let (p, n) = form.surface.point_normal(Point2::new(2.0, 3.0)).unwrap();
        assert_eq!(p, s.point(Point2::new(2.0, 3.0)));
        assert!(
            (n - s
                .normal(Point2::new(2.0, 3.0), [Approach::Above; 2])
                .unwrap()
                .as_vec())
            .length()
                < 1e-15
        );
    }

    /// The pin's `primitives_evaluate_like_the_record`, in scx's one rule: every analytic
    /// kind's form over a box is the surface in the same `uv` (quarter arcs, not radians).
    #[test]
    fn analytic_kinds_draw_as_their_exact_nets_in_their_own_uv() {
        let f = Frame::from_axes(
            Point3::new(0.5, -1.0, 2.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::X,
        )
        .unwrap();
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
        // A cylinder's u is arc length: a box over three quarters of its turn.
        let turn = 2.0 * core::f64::consts::PI * 3.0;
        agrees(&cyl, &uv_box(0.1 * turn, -2.0, 0.85 * turn, 4.0), 1e-12);
        let rev = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Reversed).unwrap());
        agrees(&rev, &uv_box(0.0, 0.0, turn, 1.0), 1e-12);
        let cone = Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Forward).unwrap());
        agrees(&cone, &uv_box(0.05, -1.0, 0.7, 3.0), 1e-12);
        let sphere = Surface::Sphere(Sphere::new(f, mm(5.0), Sense::Forward).unwrap());
        // Up to both poles: the partials vanish there, the point does not.
        agrees(&sphere, &uv_box(0.2, 0.0, 0.9, 1.0), 1e-12);
        let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(1.5), Sense::Forward).unwrap());
        agrees(&torus, &uv_box(0.0, 0.1, 1.0, 0.6), 1e-12);
    }

    /// PF2881: a face whose nodes run past a whole turn of a closed direction (a record's
    /// cylinder face from `-0.3` to `1.6` turns, a torus face past a turn both ways) is drawn
    /// on the net of one period, closed there, and every node is the surface's point.
    #[test]
    fn a_face_past_a_turn_draws_on_a_closed_period() {
        let f = Frame::from_axes(
            Point3::new(0.5, -1.0, 2.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::X,
        )
        .unwrap();
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
        let turn = 2.0 * core::f64::consts::PI * 3.0;
        let over = uv_box(-0.3 * turn, -2.0, 1.6 * turn, 4.0);
        agrees(&cyl, &over, 1e-11);
        let form = form_of(&cyl, &over, 0.01).unwrap();
        assert!(
            matches!(
                form.surface,
                PlanSurface::Nurbs {
                    closed: [true, false],
                    ..
                }
            ),
            "{:?}",
            form.surface
        );
        // A turn and a rounding: the nodes of a face that closes on itself.
        agrees(&cyl, &uv_box(-1e-13, 0.0, turn, 1.0), 1e-12);
        let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(1.5), Sense::Forward).unwrap());
        let d = torus.domain();
        let period = |p| match p {
            ParamDomain::Periodic { period, .. } => period,
            _ => panic!("{p:?}"),
        };
        let (pu, pv) = (period(d.u), period(d.v));
        let over = uv_box(-0.25 * pu, -0.5 * pv, 1.25 * pu, 0.75 * pv);
        agrees(&torus, &over, 1e-11);
        let form = form_of(&torus, &over, 0.01).unwrap();
        assert!(matches!(
            form.surface,
            PlanSurface::Nurbs {
                closed: [true, true],
                ..
            }
        ));
    }

    /// The pin's `bilinear_nurbs_patch_and_derivatives`: a degree-1 patch is drawn on its own
    /// net, shared, with the bilinear partials.
    #[test]
    fn bilinear_nurbs_patch_and_derivatives() {
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 2.0, 1.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 2.0, 3.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let net = Arc::new(net);
        let s = Surface::Nurbs(Arc::clone(&net));
        let form = form_of(&s, &uv_box(0.0, 0.0, 1.0, 2.0), 0.01).unwrap();
        let PlanSurface::Nurbs { net: drawn, closed } = &form.surface else {
            panic!("{form:?}");
        };
        assert!(Arc::ptr_eq(drawn, &net));
        assert_eq!(*closed, [false, false]);
        let (p, du, dv) = form.surface.derivs(Point2::new(0.5, 1.0)).unwrap();
        assert!((p - Point3::new(0.5, 1.0, 1.0)).length() < 1e-15, "{p:?}");
        // S = (u, v, u v (3 - 1) / 2 + v / 2): S_u = (1, 0, v), S_v = (0, 1, (1 + 2u) / 2).
        assert!((du - Vec3::new(1.0, 0.0, 1.0)).length() < 1e-15, "{du:?}");
        assert!((dv - Vec3::new(0.0, 1.0, 1.0)).length() < 1e-15, "{dv:?}");
        let h = form.surface.homogeneous().unwrap();
        // u fastest: P[0][0], P[1][0], P[0][1], P[1][1].
        assert_eq!(
            h,
            vec![
                [0.0, 0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0, 1.0],
                [0.0, 2.0, 1.0, 1.0],
                [1.0, 2.0, 3.0, 1.0]
            ]
        );
        assert_eq!(form.surface.degree(), Some([1, 1]));
    }

    /// The pin's `hostile_surfaces_do_not_panic`, and its limits: a degree over the shader's
    /// is no form, named, never a panic.
    #[test]
    fn a_degree_past_the_shaders_is_no_form() {
        let p = MAX_PLAN_DEGREE + 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let pts = (0..=p)
            .flat_map(|i| [[i as f64, 0.0, 0.0], [i as f64, 1.0, 0.0]])
            .collect();
        let net = NurbsSurface::new(
            scx_nurbs::KnotVector::new(p, knots).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(p + 1, 2, pts).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(net));
        assert_eq!(
            form_of(&s, &uv_box(0.0, 0.0, 1.0, 1.0), 0.01),
            Err(NoForm::Degree { degree: p })
        );
    }

    /// A moved form is the form of the moved surface: its points move with the map.
    #[test]
    fn a_transformed_form_evaluates_to_the_moved_points() {
        let f = Frame::WORLD;
        let s = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
        let form = form_of(&s, &uv_box(0.0, 0.1, 1.0, 0.9), 0.01).unwrap();
        let motion = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(3.0, 4.0, 5.0));
        let moved = form.surface.transformed(&motion).unwrap();
        for uv in [Point2::new(0.3, 0.4), Point2::new(0.8, 0.2)] {
            let (p, _) = form.surface.point_normal(uv).unwrap();
            let (q, _) = moved.point_normal(uv).unwrap();
            assert!((motion.apply(p) - q).length() < 1e-12, "{uv:?}");
        }
    }

    /// The shader's `nurbs` (viewport-gpu `tess.wgsl`), in f64, on the arrays a packer reads:
    /// the point and partials from `degree`, `knots`, `count` and `homogeneous` alone.
    #[expect(
        clippy::needless_range_loop,
        reason = "the shader's index loops, as written"
    )]
    fn shader_nurbs(f: &PlanSurface, uv: [f64; 2]) -> (Point3, Vec3, Vec3) {
        let ([pu, pv], [ku, kv], [nu, nv]) =
            (f.degree().unwrap(), f.knots().unwrap(), f.count().unwrap());
        let ctrl = f.homogeneous().unwrap();
        let span = |k: &[f64], p: usize, n: usize, t: f64| {
            let mut s = p;
            while s + 1 < n && k[s + 1] <= t {
                s += 1;
            }
            s
        };
        // Cox-de Boor, A2.2.
        let basis = |k: &[f64], s: usize, p: usize, t: f64| {
            let mut n = vec![0.0; p + 1];
            n[0] = 1.0;
            let (mut left, mut right) = (vec![0.0; p + 1], vec![0.0; p + 1]);
            for j in 1..=p {
                left[j] = t - k[s + 1 - j];
                right[j] = k[s + j] - t;
                let mut saved = 0.0;
                for r in 0..j {
                    let tmp = n[r] / (right[r + 1] + left[j - r]);
                    n[r] = saved + right[r + 1] * tmp;
                    saved = left[j - r] * tmp;
                }
                n[j] = saved;
            }
            n
        };
        let (su, sv) = (span(ku, pu, nu, uv[0]), span(kv, pv, nv, uv[1]));
        let (bu0, bv0) = (basis(ku, su, pu, uv[0]), basis(kv, sv, pv, uv[1]));
        let (bu1, bv1) = (basis(ku, su, pu - 1, uv[0]), basis(kv, sv, pv - 1, uv[1]));
        let c = |i: usize, j: usize| ctrl[j * nu + i];
        let add = |a: &mut [f64; 4], w: f64, q: [f64; 4]| (0..4).for_each(|k| a[k] += w * q[k]);
        let (mut a, mut au, mut av) = ([0.0; 4], [0.0; 4], [0.0; 4]);
        for j in 0..=pv {
            for i in 0..=pu {
                add(&mut a, bu0[i] * bv0[j], c(su + i - pu, sv + j - pv));
            }
        }
        for j in 0..=pv {
            for i in 0..pu {
                let ix = su + i - pu;
                let den = ku[ix + pu + 1] - ku[ix + 1];
                let (q0, q1) = (c(ix, sv + j - pv), c(ix + 1, sv + j - pv));
                let d = [0, 1, 2, 3].map(|k| q1[k] - q0[k]);
                add(&mut au, bu1[i] * bv0[j] * pu as f64 / den, d);
            }
        }
        for j in 0..pv {
            for i in 0..=pu {
                let iy = sv + j - pv;
                let den = kv[iy + pv + 1] - kv[iy + 1];
                let (q0, q1) = (c(su + i - pu, iy), c(su + i - pu, iy + 1));
                let d = [0, 1, 2, 3].map(|k| q1[k] - q0[k]);
                add(&mut av, bu0[i] * bv1[j] * pv as f64 / den, d);
            }
        }
        let p = Vec3::new(a[0], a[1], a[2]) / a[3];
        let der = |d: [f64; 4]| (Vec3::new(d[0], d[1], d[2]) - p * d[3]) / a[3];
        (Point3::ORIGIN + p, der(au), der(av))
    }

    /// The accessors give a packer exactly the shader's layout: the shader's evaluation on
    /// them is the form's own, on a rational periodic-free net (a sphere's) and a NURBS one.
    #[test]
    fn the_packers_arrays_evaluate_as_the_form_does() {
        let f = Frame::from_axes(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::X,
        )
        .unwrap();
        let sphere = Surface::Sphere(Sphere::new(f, mm(4.0), Sense::Forward).unwrap());
        let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(1.5), Sense::Reversed).unwrap());
        for (s, over) in [
            (sphere, uv_box(0.1, 0.1, 0.9, 0.8)),
            (torus, uv_box(0.0, 0.2, 0.7, 1.0)),
        ] {
            let form = form_of(&s, &over, 0.01).unwrap();
            let [nu, nv] = form.surface.count().unwrap();
            let [ku, kv] = form.surface.knots().unwrap();
            let [pu, pv] = form.surface.degree().unwrap();
            assert_eq!((ku.len(), kv.len()), (nu + pu + 1, nv + pv + 1));
            for (i, j) in [(1, 1), (3, 5), (7, 2), (4, 7)] {
                let (lo, hi) = (over.min(), over.max());
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
                );
                let (p, du, dv) = form.surface.derivs(uv).unwrap();
                let (q, eu, ev) = shader_nurbs(&form.surface, [uv.x, uv.y]);
                let scale = 1.0 + du.length() + dv.length();
                assert!((p - q).length() < 1e-12, "{uv:?}: {p:?} {q:?}");
                assert!((du - eu).length() < 1e-11 * scale, "{uv:?}: {du:?} {eu:?}");
                assert!((dv - ev).length() < 1e-11 * scale, "{uv:?}: {dv:?} {ev:?}");
            }
        }
    }
}
