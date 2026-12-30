// Written for solidcorex. Apache-2.0.
//! The analytic surfaces a plan's faces stand for (the pin's `BlendQuadric::from_surface`,
//! `fillet_exact/class.rs`, which `blend_corner/setback.rs` `quadric_face` reads too): a face
//! beside an asked edge whose surface is NURBS, or an offset, is read once as the plane,
//! cylinder, cone, sphere or torus it is, so that the exact round's class ([`Blend::exact`])
//! and the corner's quadrics (`corner::quadric_ball::Quadric::of`) read the same answer.
//!
//! Each reading is a [`StandIn`]: the analytic surface with the box and the accuracy it was
//! proved over ([`StandIn::of`], which a record's reader proves again).
//!
//! - **NURBS.** The surface over the face's uv box (clipped to its own domain) is recognised
//!   ([`scx_surface::recognize`]) within the body's approximation tolerance, the pin's
//!   recognisers' `1.0` times the tolerance. Only a certified recognition counts: none is
//!   taken from samples.
//! - **Offset** (the pin's `from_surface_at_depth`). An offset of a quadric by `d` is exactly
//!   a quadric, so the offset of the base, analytic or recognised over the same box (the
//!   offset keeps its base's uv), is taken in closed form ([`Surface::offset`]'s analytic
//!   arms). An offset whose base is no quadric is none; one placed by a map or with a
//!   direction flipped is not read (its uv is no longer the base's).
//!
//! - **Revolution** of a straight generator (row `PF1766`): the cone or cylinder read from its
//!   definition ([`scx_surface::recognize_revolution`]), its axis the revolution's own.
//!
//! - **Blend** (row `PF8757`): a round's face is the net it carries, recognised as a NURBS one is,
//!   where the operation promotes geometry (row `PF6194`); with promotion disabled it has no entry.
//!
//! A NURBS face proved a plane has no entry either: the flat pass puts it on its plane
//! (`crate::flat`, rows BL60 and PF835).
//!
//! Every other face (an analytic one, which is its own quadric, a procedural one other than
//! an offset, a revolved line or a blend) has no entry.
//!
//! [`Blend::exact`]: scx_surface::blend::Blend::exact

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_surface::{Definition, StandIn, Surface, SurfaceError};

use crate::PlanError;
use crate::retried::Retried;

/// Each face beside an asked edge of `edges` with the analytic surface it stands for (module
/// docs). Each face is read once. Owes [`scx_num::cert::Owed::PinRetry`] where a
/// recognition's refusal was read as no quadric ([`recognition`], RD14).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn of_edges(
    body: &Brep,
    edges: &[EdgeId],
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<BTreeMap<FaceId, StandIn>>, PlanError> {
    let mut found = BTreeMap::new();
    let mut retried = None;
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(Retried::clean(found));
    };
    let mut read: Vec<FaceId> = Vec::new();
    for &e in edges {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for fin in edge.fins() {
            if read.contains(&fin.face) {
                continue;
            }
            read.push(fin.face);
            let Some(face) = body.face(fin.face) else {
                continue;
            };
            // the reading would choose the next round's geometry (row PF8757)
            let blend = matches!(face.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)));
            if blend && !promotes {
                continue;
            }
            let read = stands_for(&face, acc, budget, stop)?;
            retried = retried.or(read.retried);
            match read.value {
                // a NURBS plane is the flat pass's (`crate::flat`, rows BL60 and PF835),
                // which puts it on its plane; standing in for it here would take the corner
                // past that pass with the face left a net
                Some(s)
                    if matches!(s.surface(), Surface::Plane(_))
                        && matches!(face.surface(), Surface::Nurbs(_)) => {}
                Some(s) => {
                    found.insert(fin.face, s);
                }
                None => {}
            }
        }
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// The analytic surface `face` stands for, where its surface is NURBS or an offset (module
/// docs): read over the face's uv box, clipped to the surface's own domain.
pub(crate) fn stands_for(
    face: &Face<'_>,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<StandIn>>, PlanError> {
    let s = face.surface();
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(Retried::clean(None));
    }
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = face.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    match over {
        Some(over) => recognition(face.support_stand_in(&over, acc, budget, stop)),
        None => Ok(Retried::clean(None)),
    }
}

/// [`stands_for`] of the whole face: `None` too where the proof leaves out a part the face uses,
/// past the cut of a closed net ([`Face::uv_cover`], row `PF7782`) or at a pole its scope was drawn
/// in from.
pub(crate) fn stands_for_whole(
    face: &Face<'_>,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<StandIn>>, PlanError> {
    let s = face.surface();
    let mut found = stands_for(face, acc, budget, stop)?;
    let Some(cover) = face.uv_cover() else {
        return Ok(Retried::clean(None));
    };
    if found.value.is_some() && face.uv_box() != Some(cover) {
        found = recognition(face.support_stand_in(&cover, acc, budget, stop))?;
    }
    // past a bounded end there is no surface: only the loops' rounding is there
    let dom = s.domain();
    let ends = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => [lo.max(e.min()), hi.min(e.max())],
        _ => [lo, hi],
    };
    let ([u0, u1], [v0, v1]) = (
        ends(cover.x_min(), cover.x_max(), dom.u),
        ends(cover.y_min(), cover.y_max(), dom.v),
    );
    found.value = found.value.filter(|x| {
        let on = x.over();
        on.x_min() <= u0 && on.x_max() >= u1 && on.y_min() <= v0 && on.y_max() >= v1
    });
    Ok(found)
}

/// What `s` stands for over `over` ([`StandIn::of`]), or `None` where none is proved. A
/// recognition refused other than by the budget or the stop (an `over` the domain does not
/// hold, a Bernstein form that does not build) is read as no quadric, so the general round's
/// class is taken: the pin's own swallow (RD14), as its sphere and torus recognisers write it
/// (`fillet_exact/class.rs`, `is_nurb_surface_sphere_on` / `_torus_on`: `Ok(None) | Err(_)
/// => {}`), owing [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry). The pin propagates its
/// plane, cylinder and cone recognisers' refusals; scx's one recogniser cannot tell which
/// kind refused, so every refusal is read as the pin reads the sphere's and the torus's.
fn recognition(
    result: Result<Option<StandIn>, SurfaceError>,
) -> Result<Retried<Option<StandIn>>, PlanError> {
    match result {
        Ok(found) => Ok(Retried::clean(found)),
        Err(SurfaceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(Retried {
            value: None,
            retried: Some(scx_num::cert::Owed::PinRetry),
        }),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cylinder;

    #[test]
    fn a_support_read_belongs_to_one_body_and_exact_arguments() {
        let doc = scx_brep::Document::default();
        let stop = Stop::new();
        for bow in [0.0, -2.0] {
            let block = scx_testkit::bodies::spline_block(
                (2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
                &[[0.0, 0.0], [8.0, bow], [16.0, 0.0]],
                12.0,
                [0.0, 5.0],
                &doc,
            )
            .unwrap();
            let body = block.draft.finish(&doc).unwrap().0;
            let face = body.face(block.wall).unwrap();
            let s = face.surface();
            assert!(matches!(s, Surface::Nurbs(_)));
            for u in [0.25, 0.75, 0.25] {
                let p = s.point(Point2::new(u, 0.5));
                let mut reference = Budget::unlimited();
                let expected = s.invert(p, None, None, &mut reference, &stop).unwrap();
                for _ in 0..2 {
                    let mut b = Budget::unlimited();
                    assert_eq!(face.invert_support(p, &mut b, &stop).unwrap(), expected);
                    assert_eq!(b.used(), reference.used());
                }
                let over = Extent2d::from_bounds(0.0, 0.0, u, 1.0).unwrap();
                for within in [acc(), Accuracy::new(Length::from_mm(1e-5)).unwrap()] {
                    let mut reference = Budget::unlimited();
                    let expected = StandIn::of(s, &over, within, &mut reference, &stop).unwrap();
                    for _ in 0..2 {
                        let mut b = Budget::unlimited();
                        let got = face.support_stand_in(&over, within, &mut b, &stop).unwrap();
                        assert_eq!(got, expected);
                        assert_eq!(b.used(), reference.used());
                    }
                }
            }
        }
    }
    fn surface_stands_for(
        s: &Surface,
        over: &Extent2d,
        acc: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Retried<Option<StandIn>>, PlanError> {
        recognition(StandIn::of(s, over, acc, budget, stop))
    }

    fn acc() -> Accuracy {
        Accuracy::new(Length::from_mm(1e-6)).unwrap()
    }

    /// The NURBS image of the cylinder of radius `r` about the z axis over a quarter turn,
    /// 3 high, and that box.
    fn nurbs_cylinder(r: f64) -> (Surface, Extent2d) {
        let c = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let over = Extent2d::from_bounds(0.0, 0.0, r * core::f64::consts::FRAC_PI_2, 3.0).unwrap();
        (Surface::Nurbs(Arc::new(c.to_nurbs(&over).unwrap())), over)
    }

    /// The radius of `s` if it is a cylinder about the z axis.
    fn z_cylinder(s: &Surface) -> f64 {
        let Surface::Cylinder(c) = s else {
            panic!("not a cylinder: {s:?}")
        };
        let f = c.frame();
        assert!(
            f.z()
                .as_vec()
                .cross(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0))
                .length()
                < 1e-9
        );
        let o = f.origin();
        assert!(scx_num::fmath::hypot(o.x, o.y) < 1e-9, "{o:?}");
        c.radius().mm()
    }

    /// A NURBS cylinder stands for its cylinder, proved over its box.
    #[test]
    fn a_nurbs_cylinder_stands_for_its_cylinder() {
        let (s, over) = nurbs_cylinder(4.0);
        let found = surface_stands_for(&s, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .value
            .unwrap();
        assert!((z_cylinder(found.surface()) - 4.0).abs() < 1e-6);
    }

    /// An offset by 1 of a NURBS cylinder of radius 4 stands for the cylinder of radius 5:
    /// the base's recognised cylinder offset in closed form (the pin's
    /// `from_surface_at_depth`), every point of the offset on it.
    #[test]
    fn an_offset_nurbs_cylinder_stands_for_the_offset_cylinder() {
        let (base, over) = nurbs_cylinder(4.0);
        let (off, _) = base
            .offset(
                Length::from_mm(1.0),
                over,
                1e-8,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(matches!(off, Surface::Procedural(_)));
        let found = surface_stands_for(&off, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .value
            .unwrap();
        let r = z_cylinder(found.surface());
        assert!((r - 5.0).abs() < 1e-6, "{r}");
        for (u, v) in [(0.0, 0.0), (3.0, 1.5), (6.0, 3.0)] {
            let p = off.point(Point2::new(u, v));
            assert!((scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-6);
        }
    }

    /// An offset of an analytic cylinder stands for its closed-form offset; a plain NURBS
    /// surface that is no quadric (a twisted patch) stands for nothing.
    #[test]
    fn an_offset_of_an_analytic_base_is_its_closed_form() {
        let c = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap(),
        );
        let over = Extent2d::from_bounds(0.0, 0.0, 6.0, 3.0).unwrap();
        // a procedural offset of it (as a record may write one), read in closed form
        let def = scx_surface::Offset::new(
            c,
            Length::from_mm(-1.0),
            over,
            1e-8,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let off = Surface::Procedural(Arc::new(scx_surface::Procedural::new(def).unwrap()));
        let found = surface_stands_for(&off, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .value
            .unwrap();
        assert!((z_cylinder(found.surface()) - 3.0).abs() < 1e-12);
        let (base, over) = nurbs_cylinder(4.0);
        let Surface::Nurbs(n) = &base else {
            panic!("not NURBS")
        };
        let mut pts = n.points().points().to_vec();
        // a radial push: off the cylinder, not along it
        pts[0][0] += 0.5;
        let twisted = scx_nurbs_surface::NurbsSurface::new(
            n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
            n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
            scx_nurbs_surface::Net::new(n.points().nrows(), n.points().ncols(), pts).unwrap(),
            n.weights().cloned(),
        )
        .unwrap();
        let found = surface_stands_for(
            &Surface::Nurbs(Arc::new(twisted)),
            &over,
            acc(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // refuted, not refused: no retry is owed
        assert_eq!(found.retried, None);
        assert!(found.value.is_none(), "{found:?}");
    }

    /// A recognition refused (an extent the surface's domain does not hold) is read as no
    /// quadric, as the pin's sphere and torus recognisers read theirs, owing the pin's retry
    /// (RD14).
    #[test]
    fn a_refused_recognition_is_no_quadric_owing_the_pin_retry() {
        let (s, _) = nurbs_cylinder(4.0);
        let past = Extent2d::from_bounds(100.0, 100.0, 200.0, 200.0).unwrap();
        let found =
            surface_stands_for(&s, &past, acc(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(found.value, None);
        assert_eq!(found.retried, Some(scx_num::cert::Owed::PinRetry));
    }

    /// A face that passes the cut of its closed net stands for no plane where what lies past the cut is
    /// bowed, though all the box cut there is flat (row `PF7782`).
    #[test]
    fn a_face_past_its_net_s_cut_stands_for_nothing_the_part_past_it_is_not() {
        for base in [0.0, scx_num::fmath::powi(2.0, 34)] {
            let whole = |bow| {
                let (body, f) = crate::own_plane::tests::passing(
                    [8.0; 3],
                    scx_nurbs_surface::ParamAxis::U,
                    base,
                    1.0 / 128.0,
                    bow,
                );
                let face = body.face(f).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                stands_for_whole(&face, acc(), &mut budget, &stop)
                    .unwrap()
                    .value
            };
            assert!(whole(1e-3).is_none(), "{base}");
            assert!(whole(0.0).is_some(), "{base}");
        }
    }
}
