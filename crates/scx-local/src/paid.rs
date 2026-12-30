// Written for solidcorex. Apache-2.0.
//! Reads of a face that cost by the numbers it stores, paid for before they are made. The uv box, the
//! box and what is read of the rim are kept with the body from the first read on; each of these costs the
//! same whether an earlier read has filled them or not.

use scx_brep::{Brep, EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

/// Asked for the work of each step before it is done; its error ends the read.
pub type Pay<'a, E> = dyn FnMut(usize) -> Result<(), E> + 'a;

/// The control points a pcurve is stored with, a chart's those of its curve in space; one for a closed
/// form.
#[must_use]
pub fn poles(c: &Curve2) -> usize {
    match c {
        Curve2::Nurbs(n) => n.points().len(),
        Curve2::OnChart(c) => match c.curve() {
            Curve::Nurbs(n) => n.points().len(),
            _ => 1,
        },
        _ => 1,
    }
}

/// The knots and control points of an edge's curve; none for a closed form.
fn curve_numbers(shape: &EdgeShape) -> usize {
    match shape {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.knots().len() + n.points().len(),
        _ => 0,
    }
}

/// [`Face::uv_box`], paid for: the outline loop by loop, each use with its pcurve's control
/// points, then the parts of it that are enclosed.
///
/// # Errors
///
/// The first of `pay`.
pub fn uv_box<E>(f: Face<'_>, pay: &mut Pay<'_, E>) -> Result<Option<Extent2d>, E> {
    for l in f.loops() {
        pay(1 + l.len())?;
        for u in l.uses() {
            if let UseGeom::Pcurve { curve, .. } = u.geom() {
                pay(poles(curve))?;
            }
        }
    }
    f.uv_box_by(|n| pay(usize::try_from(n).unwrap_or(usize::MAX)))
}

/// [`Face::bounding_box`], paid for: [`uv_box`], and what the surface holds over that. The loops are
/// paid for before the box asks each use for its accuracy, which a box read before does too.
///
/// # Errors
///
/// The first of `pay`.
pub fn bounding_box<E>(f: Face<'_>, pay: &mut Pay<'_, E>) -> Result<Option<Extent3d>, E> {
    let Some(uv) = uv_box(f, pay)? else {
        return Ok(None);
    };
    pay(f.surface().box_work(uv))?;
    Ok(f.bounding_box())
}

/// A face whose box is paid for, to be read along directions ([`Ranged::along`]).
pub struct Ranged<'a> {
    face: Face<'a>,
    /// What one direction reads: the surface's numbers again, and the uses for the accuracy of the box.
    each: Option<usize>,
}

impl<'a> Ranged<'a> {
    /// Pays for the box of `face` and reads it.
    ///
    /// # Errors
    ///
    /// The first of `pay`.
    pub fn new<E>(face: Face<'a>, pay: &mut Pay<'_, E>) -> Result<Self, E> {
        let Some(uv) = uv_box(face, pay)? else {
            return Ok(Self { face, each: None });
        };
        let holds = face.surface().box_work(uv);
        pay(holds)?;
        let _filled = face.bounding_box();
        let uses: usize = face.loops().map(scx_brep::Loop::len).sum();
        Ok(Self {
            face,
            each: Some(holds.saturating_add(uses)),
        })
    }

    /// [`scx_bodyq::face_range_along`] `d`, paid for; `None` where the face has none.
    ///
    /// # Errors
    ///
    /// The first of `pay`.
    pub fn along<E>(&self, d: Vec3, pay: &mut Pay<'_, E>) -> Result<Option<Ivl>, E> {
        let Some(each) = self.each else {
            return Ok(None);
        };
        pay(each)?;
        Ok(scx_bodyq::face_range_along(self.face, d).ok())
    }
}

/// [`Brep::bounding_box`], paid for. The first read of it fills the box of every face, edge and vertex.
///
/// # Errors
///
/// The first of `pay`.
pub fn body_box<E>(body: &Brep, pay: &mut Pay<'_, E>) -> Result<Option<Extent3d>, E> {
    for f in body.faces() {
        if let Some(uv) = uv_box(f, pay)? {
            pay(f.surface().box_work(uv))?;
        }
    }
    for e in body.edges() {
        pay(1 + curve_numbers(e.shape()))?;
    }
    for _ in body.vertices() {
        pay(1)?;
    }
    Ok(body.bounding_box())
}

/// Pays for the outline of `face` read as segments of its plane: each use, and the numbers of its edge's curve,
/// which are all read before it shows that the curve has several spans.
///
/// # Errors
///
/// The first of `pay`.
pub fn outline<E>(face: Face<'_>, pay: &mut Pay<'_, E>) -> Result<(), E> {
    for u in face.uses() {
        pay(1 + curve_numbers(u.edge().shape()))?;
    }
    Ok(())
}
