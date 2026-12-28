// Written for solidcorex. Apache-2.0.
//! The per-face memo (research 72 MA5): a face's integral about its own reference, kept in
//! the caller's [`Scratch`] and keyed by the bits it is computed from.
//!
//! A face is integrated about its own reference with floors from its own box
//! ([`face::integrate`]), so its [`FaceIntegral`] (values, and the stated error with its
//! rounding bound, 72 §14.31) is a function of what that integral reads, and nothing else
//! of the body. The key is those bits, written by the record format's own writers
//! ([`scx_record::Record`]), so every bit counts:
//!
//! - which integrals ([`Set`]) and the accuracy, as its bits;
//! - the face's grown box ([`Face::bounding_box`]): it fixes the reference, the floors and
//!   the rounding test, and holds the face's accuracy and the body's resolution;
//! - the surface, its sense included (the natural normal the integral is taken about). A
//!   drafted wall is written as its definition's fields as it holds them, its net and the
//!   net's bound ([`wall`]), not by its record: the record proves that the face reads back
//!   by building the wall again, a fit that costs more than the integral (PF1689), and a key
//!   needs the bits, not that proof. A leading byte tells the two forms apart;
//! - each loop's uses in order: the use's sense, its pcurve and interval (or its point) and
//!   its recorded bound; and for a use with a bound on a curve edge, what its gap closure
//!   reads: the edge's curve and the use's end vertices' points.
//!
//! Left out on purpose: the face's id, its uses' edge ids and its sides. None is read by the
//! integral (an id appears only in an error, and an error is never kept); the sides give
//! the sign the body sums the face with, applied after ([`crate::body`]). So a face a
//! Boolean keeps, renumbers or turns over (a subtract swaps a kept tool face's sides) hits.
//!
//! **A hit is the recompute.** An entry holds the full bits beside the result, and a hit
//! needs them equal, so a hash collision only replaces the entry. A hit charges the work
//! its fill recorded, at once (04, 11-27: work does not depend on the memo's warmth), so a
//! budget runs out on a hit exactly where the recompute runs out, as `Exhausted` for the
//! call (the budget's `used` then holds the face's whole work, where a recompute stops
//! partway). Only a finished integral is kept: an error, the budget's included, keeps
//! nothing. A face whose bits cannot be written (a value not finite, a kind with no record,
//! no box) is integrated without the memo.

use scx_brep::op::{Memo, Scratch, bits_key};
use scx_brep::{EdgeShape, Entity, Face, UseGeom};
use scx_num::frame::Sense;
use scx_record::{Record, Sink, WriteError, Writer};
use scx_surface::{Definition, Generator, Procedural, Surface};

use crate::error::MassError;
use crate::face::{self, FaceIntegral, fail};
use crate::integrand::Set;
use crate::kronrod::Meter;

/// The face's `set` integrals at `accuracy`, from `scratch` when the same bits were
/// integrated before, else by [`face::integrate`] and kept. The entry's input is the bits
/// themselves ([`Scratch::memo`] compares them in full).
pub(crate) fn integrate(
    face: Face<'_>,
    set: Set,
    accuracy: f64,
    scratch: &mut Scratch,
    meter: &mut Meter<'_>,
) -> Result<FaceIntegral, MassError> {
    integrate_on(face, set, accuracy, scratch, meter, None)
}

/// The native frame reading uses the same record and a separate memo key.
/// Its frame and scale follow from that record alone.
pub(crate) fn integrate_on(
    face: Face<'_>,
    set: Set,
    accuracy: f64,
    scratch: &mut Scratch,
    meter: &mut Meter<'_>,
    native: Option<(&Surface, f64)>,
) -> Result<FaceIntegral, MassError> {
    let read = |meter: &mut Meter<'_>| match native {
        None => face::integrate(face, set, accuracy, meter),
        Some(_) => face::integrate_on(face, set, accuracy, meter, native),
    };
    let Some(mut bits) = bits(face, face.surface(), set, accuracy) else {
        return read(meter);
    };
    if native.is_some() {
        bits.push(1);
    }
    let key = bits_key(&bits);
    let miss = match scratch.memo::<Vec<u8>, FaceIntegral>(key, bits) {
        Memo::Hit(hit) => {
            return hit
                .charge(|w| meter.charge(w))
                .map_err(|f| fail(Entity::from(face.id()), f));
        }
        Memo::Miss(miss) => miss,
    };
    let before = meter.used();
    let integral = read(meter)?;
    let work = meter.used().saturating_sub(before);
    miss.keep(scratch, integral, work);
    Ok(integral)
}

/// The bits the face's `set` integral at `accuracy` reads, with `surface` as its surface
/// (the face's own, but for the tests); `None` when they cannot be written.
fn bits(face: Face<'_>, surface: &Surface, set: Set, accuracy: f64) -> Option<Vec<u8>> {
    let b = face.bounding_box()?;
    let mut w = Writer::new();
    write(&mut w, face, surface, set, accuracy, b.min(), b.max()).ok()?;
    Some(w.finish())
}

fn sense(w: &mut Writer, s: Sense) {
    w.u8(match s {
        Sense::Forward => 0,
        Sense::Reversed => 1,
    });
}

fn write(
    w: &mut Writer,
    face: Face<'_>,
    surface: &Surface,
    set: Set,
    accuracy: f64,
    lo: scx_num::vector3d::Point3,
    hi: scx_num::vector3d::Point3,
) -> Result<(), WriteError> {
    w.u8(match set {
        Set::Area => 0,
        Set::Volume => 1,
        Set::Full => 2,
    });
    w.f64(accuracy)?;
    for x in [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z] {
        w.f64(x)?;
    }
    match surface {
        Surface::Procedural(p) if wall(w, p)? => {}
        _ => {
            w.u8(0);
            surface.put(w)?;
        }
    }
    w.u64(face.loops().len() as u64);
    for lp in face.loops() {
        w.u64(lp.len() as u64);
        for u in lp.uses() {
            sense(w, u.sense());
            match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    w.u8(0);
                    curve.put(w)?;
                    w.f64(interval.min())?;
                    w.f64(interval.max())?;
                }
                UseGeom::Point(p) => {
                    w.u8(1);
                    w.f64(p.x)?;
                    w.f64(p.y)?;
                }
            }
            let Some(tol) = face::closing(u) else {
                w.u8(0);
                continue;
            };
            w.u8(1);
            w.f64(tol)?;
            // What the gap closure reads (`face::strip`).
            match u.edge().shape() {
                EdgeShape::Curve { curve, .. } => {
                    w.u8(0);
                    curve.put(w)?;
                    for p in [u.start().point(), u.end().point()] {
                        w.f64(p.x)?;
                        w.f64(p.y)?;
                        w.f64(p.z)?;
                    }
                }
                EdgeShape::Collapsed => w.u8(1),
            }
        }
    }
    Ok(())
}

/// A drafted wall's key ([`write`]): everything [`Procedural::jet`] and the net's readers
/// take from it, as the surface holds them. Each field is its own value, so two walls with
/// the same bits evaluate and enclose alike: the generator (its kind and data) and range,
/// the direction, slope, heights, aim and placement, then the net and its bound. `false`
/// (nothing written) for every other kind, and for a generator kind with no record.
fn wall(w: &mut Writer, p: &Procedural) -> Result<bool, WriteError> {
    let Definition::DraftWall(d) = p.definition() else {
        return Ok(false);
    };
    let generator = d.generator();
    let tag = match &generator {
        Generator::Line { .. } => 0,
        Generator::Conic { .. } => 1,
        Generator::Nurbs(_) => 2,
        _ => return Ok(false),
    };
    w.u8(1);
    w.u8(tag);
    match &generator {
        Generator::Line { origin, direction } => {
            put_all(w, &[origin.x, origin.y, origin.z])?;
            put_all(w, &[direction.x, direction.y, direction.z])?;
        }
        Generator::Conic { origin, a, b } => {
            put_all(w, &[origin.x, origin.y, origin.z])?;
            put_all(w, &[a.x, a.y, a.z, b.x, b.y, b.z])?;
        }
        Generator::Nurbs(n) => n.put(w)?,
        _ => {}
    }
    let (range, heights, up) = (d.range(), d.heights(), d.up().as_vec());
    put_all(w, &[range.min(), range.max(), up.x, up.y, up.z])?;
    put_all(w, &[d.slope(), heights.min(), heights.max(), d.aim()])?;
    let a = d.place();
    for v in [a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part()] {
        put_all(w, &[v.x, v.y, v.z])?;
    }
    p.net().put(w)?;
    w.f64(p.bound())?;
    Ok(true)
}

fn put_all(w: &mut Writer, xs: &[f64]) -> Result<(), WriteError> {
    xs.iter().try_for_each(|&x| w.f64(x))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use scx_brep::Document;
    use scx_num::frame::Sense;
    use scx_surface::{Cylinder, Surface};
    use scx_testkit::bodies::{Kind, generate, loose};

    use super::bits;
    use crate::integrand::Set;

    fn cylinder() -> scx_brep::Brep {
        let d = generate(Kind::Cylinder, 0, 1).unwrap().draft;
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    #[test]
    fn a_flipped_sense_another_set_or_accuracy_is_another_key() {
        let body = cylinder();
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let Surface::Cylinder(c) = wall.surface() else {
            panic!("a cylinder wall");
        };
        let other = match c.sense() {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        let flipped = Surface::Cylinder(Cylinder::new(*c.frame(), c.radius(), other).unwrap());
        let own = bits(wall, wall.surface(), Set::Volume, 1e-9).unwrap();
        assert_eq!(own, bits(wall, wall.surface(), Set::Volume, 1e-9).unwrap());
        assert_ne!(own, bits(wall, &flipped, Set::Volume, 1e-9).unwrap());
        assert_ne!(own, bits(wall, wall.surface(), Set::Full, 1e-9).unwrap());
        assert_ne!(own, bits(wall, wall.surface(), Set::Volume, 1e-10).unwrap());
        // The next accuracy up by one bit is another key too.
        let up = f64::from_bits(1e-9f64.to_bits() + 1);
        assert_ne!(own, bits(wall, wall.surface(), Set::Volume, up).unwrap());
    }

    /// A drafted wall is keyed by its own fields, net and bound, without building it again
    /// (PF1689): the same wall gives the same bits; the wall reversed, or with another slope
    /// or placement, gives others; and a wall's key is never another kind's record.
    #[test]
    fn a_drafted_wall_is_keyed_by_its_fields() {
        use scx_curve::{Circle, Curve};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::math::Affine;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_nurbs_surface::ParamAxis;
        use scx_surface::{DraftWall, Procedural};

        let body = cylinder();
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let res = Document::default().resolution();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let circle = Curve::Circle(
            Circle::new(
                Frame::WORLD,
                scx_num::units::Length::from_mm(5.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let range = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let heights = Extent1d::new(0.0, 2.0).unwrap();
        let wall = |slope: f64| {
            Procedural::new(
                DraftWall::new(&circle, range, up, slope, heights, res.approx()).unwrap(),
            )
            .unwrap()
        };
        let key = |p: &Procedural| {
            bits(
                face,
                &Surface::Procedural(std::sync::Arc::new(p.clone())),
                Set::Volume,
                1e-9,
            )
            .unwrap()
        };
        let own = key(&wall(0.1));
        assert_eq!(own, key(&wall(0.1)));
        assert_ne!(own, key(&wall(0.2)));
        assert_ne!(own, key(&wall(0.1).reversed(ParamAxis::U).0));
        assert_ne!(own, key(&wall(0.1).reversed(ParamAxis::V).0));
        let moved = Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 1.0),
        );
        assert_ne!(own, key(&wall(0.1).transformed(&moved).unwrap().0));
        // The face's own surface goes by its record, behind another leading byte.
        let cyl = bits(face, face.surface(), Set::Volume, 1e-9).unwrap();
        let at = 1 + 8 + 6 * 8;
        assert_ne!(own[at], cyl[at]);
    }

    /// A face closes onto an edge its neighbour's use records, so that record is in its key
    /// though none of its own uses changed.
    #[test]
    fn a_neighbours_record_is_another_key() {
        let body = |record: bool| {
            let mut d = loose(Kind::Block, 0, 1, 1e-6).unwrap();
            let faces: Vec<_> = d.faces().map(scx_brep::Face::id).collect();
            for (i, f) in faces.into_iter().enumerate() {
                for u in d
                    .face_mut(f)
                    .unwrap()
                    .loops
                    .iter_mut()
                    .flat_map(|l| &mut l.uses)
                {
                    if i == 0 || !record {
                        u.bound = None;
                    }
                }
            }
            d.finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap()
                .0
        };
        let (with, without) = (body(true), body(false));
        let key = |b: &scx_brep::Brep| {
            let f = b.faces().next().unwrap();
            assert!(f.uses().all(|u| u.bound().is_none()));
            bits(f, f.surface(), Set::Volume, 1e-9).unwrap()
        };
        assert_ne!(key(&with), key(&without));
    }
}
