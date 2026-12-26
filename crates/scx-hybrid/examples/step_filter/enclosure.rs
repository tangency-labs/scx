// Written for solidcorex. Apache-2.0.
//! Only expose face boxes that can be used for device screening.
use scx_brep::{Face, UseGeom};
use scx_curve::{AngleAxis, Curve2};
use scx_num::{
    domain::{ParamDomain, UvDomain},
    extent3d::Extent3d,
    interval::Ivl,
};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

fn contained(trim: &UseGeom, domain: UvDomain) -> bool {
    [(ParamAxis::U, domain.u), (ParamAxis::V, domain.v)]
        .into_iter()
        .all(|(axis, range)| {
            // A constant transverse coordinate at an end of a revolution
            // need not pay for the angle line's interval widening.
            if let UseGeom::Pcurve {
                curve: Curve2::AngleLine(line),
                ..
            } = trim
                && line.rate() == 0.
                && matches!(
                    (line.axis(), axis),
                    (AngleAxis::U, ParamAxis::V) | (AngleAxis::V, ParamAxis::U)
                )
            {
                return range.holds(line.other());
            }
            match range {
                ParamDomain::Bounded(span) => {
                    trim.stays(axis, span.min(), true) && trim.stays(axis, span.max(), false)
                }
                ParamDomain::AtLeast { from, .. } => trim.stays(axis, from, true),
                ParamDomain::AtMost { to, .. } => trim.stays(axis, to, false),
                ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
            }
        })
}

pub(super) fn screening_box(face: Face<'_>) -> Option<Extent3d> {
    // Registration already checks spline reach against uv_box. For
    // procedural and spherical supports uv_box can clip a bounded end,
    // so test the original trims before trusting the mapped enclosure.
    match face.surface() {
        Surface::Procedural(_) | Surface::Sphere(_) => {
            let domain = face.surface().domain();
            // A meridian enclosure may cross a pole. The continuation
            // still lies on the sphere. A UV box spanning both poles
            // and at least a full turn already encloses all of it.
            let whole_sphere = matches!(face.surface(), Surface::Sphere(_))
                && face.uv_box().is_some_and(|b| {
                    b.y_min() <= 0.
                        && b.y_max() >= 1.
                        && Ivl::from(b.x_max()).sub_ulp(Ivl::from(b.x_min())).lo >= 1.
                });
            if !whole_sphere && !face.uses().all(|u| contained(u.geom(), domain)) {
                return None;
            }
        }
        Surface::Nurbs(net) if !face.net_reach()?.is_contained_by(&net.domain(), 0.) => {
            return None;
        }
        _ => {}
    }
    face.bounding_box()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{
        extent1d::Extent1d,
        frame::{Frame, Sense},
        units::Length,
        vector2d::{Point2, Vec2},
    };
    use scx_planar::{Region, Segment};

    #[test]
    fn procedural_revolution_accepts_constant_end_trims() -> std::io::Result<()> {
        let doc = Document::default();
        let p = Point2::new;
        let outline = vec![
            Segment::line(p(2., -1.), p(4., -1.)),
            Segment::Ellipse {
                centre: p(4., 0.),
                major: Vec2::new(2., 0.),
                ratio: 0.5,
                start: p(4., -1.),
                end: p(4., 1.),
                sense: Sense::Forward,
            },
            Segment::line(p(4., 1.), p(2., 1.)),
            Segment::line(p(2., 1.), p(2., -1.)),
        ];
        let section = Region::new(outline, vec![], doc.resolution()).map_err(crate::problem)?;
        let shape = scx_make::revolve(
            &section,
            &Frame::WORLD,
            scx_make::Turn::Full,
            &mut PlainCx::new().cx(&doc),
        )
        .map_err(crate::problem)?;
        assert!(
            shape
                .body
                .faces()
                .any(|face| matches!(face.surface(), Surface::Procedural(_)))
        );
        assert!(shape.body.faces().all(|face| screening_box(face).is_some()));
        Ok(())
    }

    #[test]
    fn whole_sphere() -> std::io::Result<()> {
        let shape = scx_make::sphere(
            &Frame::WORLD,
            Length::from_mm(3.),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .map_err(crate::problem)?;
        assert!(shape.body.faces().all(|face| screening_box(face).is_some()));
        Ok(())
    }

    #[test]
    fn reject_trim_past_either_bounded_axis() -> std::io::Result<()> {
        let span = ParamDomain::Bounded(
            Extent1d::new(0., 1.).ok_or_else(|| std::io::Error::other("invalid span"))?,
        );
        let point = |x, y| UseGeom::Point(Point2::new(x, y));
        for outside in [-f64::EPSILON, 1. + f64::EPSILON] {
            let u = UvDomain::new(span, ParamDomain::TURN);
            let v = UvDomain::new(ParamDomain::TURN, span);
            assert!(contained(&point(0., outside), u));
            assert!(contained(&point(outside, 1.), v));
            assert!(!contained(&point(outside, 0.), u));
            assert!(!contained(&point(1., outside), v));
        }
        Ok(())
    }
}
