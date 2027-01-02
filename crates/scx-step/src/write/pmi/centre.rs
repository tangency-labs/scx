// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's
// `kernel-solidcore` `step_out/pmi.rs` (`write_pmi`). Apache-2.0.
//! A centre of symmetry (CAx-IF recommended practice 4.1 §5.1.4): the axis of a cylinder face, or
//! the one centre of several faces, with its geometry.

use std::collections::BTreeSet;

use scx_brep::{Brep, FaceId};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::Param;
use scx_surface::Surface;

use super::super::{axis_item, r, s};
use super::{E, Out, PmiCause, R};
use crate::pmi::{Item, On, Record};

/// The faces `item` is the centre of; none for an item that is no centre.
pub(super) fn faces(item: &Item) -> Option<&[FaceId]> {
    match item {
        Item::Centre(f) => Some(core::slice::from_ref(f)),
        Item::CentreOf(faces) => Some(faces),
        Item::Face(_)
        | Item::Edge(_)
        | Item::Vertex(_)
        | Item::Construction(_)
        | Item::Curves(_)
        | Item::Curve { .. } => None,
    }
}

/// Whether `items` are centres, one or more, and nothing else.
pub(super) fn only(items: &[On]) -> bool {
    !items.is_empty() && items.iter().all(|on| faces(&on.item).is_some())
}

/// What the centre of some faces is.
pub(super) enum Centre {
    /// Cylinders about one axis, the z of the frame.
    Axis(Frame),
    /// The plane half way between two parallel ones: the frame's x-y plane.
    MiddlePlane(Frame),
}

/// The ends of the edges of the face `f`.
fn corners(b: &Brep, f: FaceId) -> Vec<Point3> {
    b.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses)
        .flat_map(|u| u.edge().ends())
        .filter_map(|v| Some(b.vertex(v)?.point()))
        .collect()
}

/// The one centre of `faces`, held to the body's resolution at their corners: the axis of
/// cylinders that share it, or the plane half way between two parallel planes, each of which may
/// be several faces.
fn centre_of(b: &Brep, faces: &[FaceId]) -> Option<Centre> {
    let near = b.resolution().zone().mm();
    let surfaces = faces
        .iter()
        .map(|f| Some((*f, b.face(*f)?.surface())))
        .collect::<Option<Vec<_>>>()?;
    match surfaces.first()?.1 {
        Surface::Cylinder(c) => {
            let axis = *c.frame();
            for (f, surface) in &surfaces {
                let Surface::Cylinder(c) = surface else {
                    return None;
                };
                let own = *c.frame();
                // Its own axis beside each of its corners, and at one radius along, so that a
                // face without corners is held to the same direction too.
                let heights = corners(b, *f).into_iter().map(|p| own.to_local(p).z);
                let mut heights = heights.chain([0.0, c.radius().mm()]);
                let shared = heights.all(|z| {
                    let p = axis.to_local(own.to_world(Point3::new(0.0, 0.0, z)));
                    scx_num::fmath::hypot(p.x, p.y) <= near
                });
                if !shared {
                    return None;
                }
            }
            Some(Centre::Axis(axis))
        }
        Surface::Plane(p) => {
            let side = *p.frame();
            let height = |p: Point3| side.to_local(p).z;
            // The height of the other plane over the first; each face is on one of the two.
            let mut other: Option<f64> = None;
            for (f, surface) in &surfaces {
                let Surface::Plane(p) = surface else {
                    return None;
                };
                let own = p.frame();
                let at = height(own.origin());
                let level = if at.abs() <= near {
                    0.0
                } else {
                    *other.get_or_insert(at)
                };
                // Its corners, and two directions in it in case it has none.
                let zero = Vec3::new(0.0, 0.0, 0.0);
                let within = [zero, *own.x(), *own.y()].map(|d| own.origin() + d);
                let mut points = corners(b, *f).into_iter().chain(within);
                if !points.all(|p| (height(p) - level).abs() <= near) {
                    return None;
                }
            }
            side.offset(other? / 2.0).map(Centre::MiddlePlane)
        }
        _ => None,
    }
}

/// What the centre `on` is, on its body `brep`.
pub(super) fn of(brep: Option<&Brep>, on: &On) -> Result<Centre, PmiCause> {
    let faces = faces(&on.item).unwrap_or(&[]);
    let face = |f: FaceId| On {
        body: on.body,
        item: Item::Face(f),
    };
    let b = brep.ok_or_else(|| PmiCause::NotWritten { item: on.clone() })?;
    // One face has a centre of its own, and a file has each face once.
    if matches!(on.item, Item::CentreOf(_))
        && !faces.is_empty()
        && (faces.len() < 2 || faces.iter().collect::<BTreeSet<_>>().len() < faces.len())
    {
        return Err(PmiCause::NoCentre { item: on.clone() });
    }
    centre_of(b, faces).ok_or_else(|| match faces {
        [] => PmiCause::NoItems,
        [one] => PmiCause::NotACylinder { item: face(*one) },
        _ => PmiCause::NoCentre { item: on.clone() },
    })
}

impl Out<'_, '_, '_> {
    /// The centre of symmetry of `faces` together: derived from a shape aspect of them, and
    /// identified with its geometry in a
    /// `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` related to the faces' representation (RP 4.1
    /// §5.1.4; the pin's `write_pmi`).
    pub(super) fn centre(&mut self, rec: Record, on: &On) -> R<u64> {
        let no = |c: PmiCause| E::Pmi((rec, c));
        let at = self.at;
        let brep = at.bodies.get(on.body).map(|b| b.brep);
        let centre = of(brep, on).map_err(no)?;
        let sides: Vec<On> = faces(&on.item)
            .unwrap_or(&[])
            .iter()
            .map(|f| On {
                body: on.body,
                item: Item::Face(*f),
            })
            .collect();
        let one = sides.first().ok_or(E::Pmi((rec, PmiCause::NoItems)))?;
        let shape = at.entities(one).map_err(no)?;
        let shape = shape.first().map(|e| e.0);
        let shape = shape.ok_or_else(|| no(PmiCause::NotWritten { item: one.clone() }))?;
        let source = self.aspect(rec, &sides)?;
        let p = self.four("", false);
        let aspect = self.add("CENTRE_OF_SYMMETRY", p)?;
        self.add(
            "SHAPE_ASPECT_DERIVING_RELATIONSHIP",
            vec![s(""), Param::Unset, r(aspect), r(source)],
        )?;
        let geometry = match centre {
            Centre::Axis(axis) => self.axis(&axis)?,
            Centre::MiddlePlane(frame) => axis_item(self.w, "middle plane", &frame)?,
        };
        self.supplemental(shape, aspect, geometry)?;
        Ok(aspect)
    }
}
