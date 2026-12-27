// Written for solidcorex. Apache-2.0.
//! An inside round below the smallest round, met sharp in an inward shell's cavity (the pin's
//! `sharpen_inside_rounds`, `offset/offset_faces.rs`, #33441, issue #30027).
//!
//! In an inward shell with an opening, a convex round of radius `r` between two walls the
//! shell moves in by `t` leaves an inside round of radius `r - t`. Where that is above zero but
//! below the smallest round the blend builds ([`scx_blend::radius_supported`], eight zones:
//! the pin's `is_radius_supported`), the round is taken off the cavity's source and the walls
//! meet at its sharp edge: the cavity's round is not made, as a blend of that radius is not.
//! The outside keeps its round of `r`. A round of `r <= t` is the collapsed-face drop's
//! (`crate::drop`), and one of `r - t` of eight zones or more keeps its inside round.
//!
//! **Which rounds** ([`hair_round`], the pin's `small_inside_round`): a face that is a
//! constant circular round with a straight or circular spine (a cylinder or a torus), read as
//! a fillet ([`scx_local::blend::identify`], tangent to its supports along its rails), convex
//! (the material on the spine's side), with one rail on each side to two distinct support
//! faces neither of which is open. A straight spine needs plane supports; a circular one may
//! also have a cylinder or cone (a revolved line), so that both supports are straight in the
//! section. The section's turn `a` must satisfy `2 r cos(a) >= -zone`: each wall's continuation
//! to the sharp edge is `(r - t) tan(a / 2)`, so this bounds it by the inside radius plus the
//! zone (`tan(a / 2) <= 1 + zone / (2 r - zone)`; the pin's `inside_round_turn_fits`). The pin
//! reads the cosine from the surface's chart in intervals (a cylinder's angular domain, the
//! exact circle class's Bezier weights); here it is the dot product of the round's unit radial
//! directions at its two rails in its section (the cylinder's about its axis, the torus's
//! about its tube), which is the same cosine, enclosed in intervals as the pin's is: a turn
//! whose enclosure straddles the limit is left in place.
//!
//! **Which sets** ([`hair_rounds`], the pin's gate before `delete_fillet_faces`): every face
//! across a round's edge that is not another such round must be one whose continuation is
//! exact (a plane, a cylinder or cone, a sphere: the pin's `grows_exactly`); a round joined to
//! others must have four edges and at most two joins (a section of a chain, the pin's chain
//! edit). Any round failing this leaves every round in place, as in the pin. The set taken off
//! is deleted from the cavity's source with the collapsed faces (`crate::drop`'s
//! `hollow_dropped`): the cavity is the offset of the body without them.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId, FaceSide};
use scx_local::blend::{Recognised, RoundKind};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;

/// The rounds of `body` an inward shell of wall `wall` (mm, above zero) open at `opened`
/// takes off its cavity's source (module docs): empty where there are none, where nothing is
/// open, or where any of them cannot be taken off exactly.
///
/// # Errors
///
/// [`OffsetError::Local`] from the fillet reading (a stop, a tangency proof refusing an edge of
/// a valid body); [`OffsetError::Exhausted`] where that reading ran out of work.
pub(crate) fn hair_rounds(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut rounds = BTreeSet::new();
    if opened.is_empty() {
        return Ok(rounds);
    }
    for face in body.faces() {
        let f = face.id();
        if !opened.contains(&f) && hair_round(body, f, opened, wall, cx)? {
            rounds.insert(f);
        }
    }
    // Only the faces round the whole set grow. A section at the end of another goes with it.
    for &f in &rounds {
        let Some(face) = body.face(f) else {
            return Ok(BTreeSet::new());
        };
        let (mut edges, mut joins) = (0_usize, 0_usize);
        for u in face.uses() {
            edges += 1;
            let Some(edge) = body.edge(u.record().edge) else {
                return Ok(BTreeSet::new());
            };
            let Some(other) = edge.fins().map(|x| x.face).find(|&g| g != f) else {
                continue; // the round's own seam
            };
            if rounds.contains(&other) {
                joins += 1;
                continue;
            }
            let Some(across) = body.face(other) else {
                return Ok(BTreeSet::new());
            };
            if !grows_exactly(across.surface()) {
                return Ok(BTreeSet::new());
            }
        }
        // The chain edit joins opposite ends of four-sided sections; a lone ring has no joins.
        if joins > 0 && (edges != 4 || joins > 2) {
            return Ok(BTreeSet::new());
        }
    }
    Ok(rounds)
}

/// Whether a face's continuation past its edges is exact: a plane, a cylinder or cone, a
/// sphere (the pin's `grows_exactly`).
fn grows_exactly(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
    )
}

/// Whether face `f` of `body` is a round whose inside round, the shell's wall `wall` in, is
/// above zero and below the smallest round (module docs; the pin's `small_inside_round`).
fn hair_round(
    body: &Brep,
    f: FaceId,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    let surface = face.surface();
    let (radius, sense, straight) = match surface {
        Surface::Cylinder(c) => (c.radius().mm(), c.sense(), true),
        Surface::Torus(t) => (t.minor().mm(), t.sense(), false),
        _ => return Ok(false),
    };
    let zone = body.resolution().zone().mm();
    // The inside radius, enclosed: `r - t` is exact where they are within a factor two, but
    // the interval says so for any pair.
    let residual = Ivl::new(radius, radius).sub_ulp(Ivl::new(wall, wall));
    let resolved = zone.is_finite()
        && zone > 0.0
        && wall >= 2.0 * zone
        && residual.is_positive()
        && residual.is_finite();
    if !resolved || scx_blend::radius_supported(residual.hi, zone) {
        return Ok(false);
    }
    // Convex: the face's outward normal points away from the spine, the surface's natural
    // normal (outward for `Forward`) turned where the material is on the face's front.
    let front_solid = face.shell(FaceSide::Front).region().is_solid();
    let back_solid = face.shell(FaceSide::Back).region().is_solid();
    if front_solid == back_solid || (sense == Sense::Forward) == front_solid {
        return Ok(false);
    }
    let chain = match crate::blends::identified(body, f, cx)? {
        Recognised::Found(chain) => chain,
        Recognised::NotRecognised { .. } => return Ok(false),
    };
    let Some(i) = chain.faces().iter().position(|&g| g == f) else {
        return Ok(false);
    };
    let kind = if straight {
        RoundKind::Cylinder
    } else {
        RoundKind::Torus
    };
    if chain.kinds().get(i) != Some(&kind)
        || chain
            .circles()
            .get(i)
            .copied()
            .flatten()
            .is_none_or(|c| (c - radius).abs() > zone)
    {
        return Ok(false);
    }
    let Some(supports) = chain.supports().get(i) else {
        return Ok(false);
    };
    let [a, z] = supports.iter().copied().collect::<Vec<_>>()[..] else {
        return Ok(false);
    };
    if opened.contains(&a) || opened.contains(&z) {
        return Ok(false);
    }
    // One rail on each side: the face's edges to its supports.
    let mut rails: Vec<(FaceId, Point3)> = Vec::new();
    for u in face.uses() {
        let Some(edge) = body.edge(u.record().edge) else {
            return Ok(false);
        };
        let Some(g) = edge.fins().map(|x| x.face).find(|&g| g != f) else {
            continue;
        };
        if g != a && g != z {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        rails.push((g, curve.point(interval.mid())));
    }
    let [(ga, pa), (gz, pz)] = rails[..] else {
        return Ok(false);
    };
    if ga == gz {
        return Ok(false);
    }
    // Both supports straight in the section: planes on a straight spine; planes, cylinders
    // or cones on a circular one (a revolved line).
    for g in [a, z] {
        let Some(support) = body.face(g) else {
            return Ok(false);
        };
        match support.surface() {
            Surface::Plane(_) => {}
            Surface::Cylinder(_) | Surface::Cone(_) if !straight => {}
            _ => return Ok(false),
        }
    }
    // The turn fits where the enclosure's low end does; a turn too near the limit to decide
    // is left in place (its round kept, as the pin's `bound.lo >= -tol`).
    let Some(cosine) = section_cosine(surface, pa, pz) else {
        return Ok(false);
    };
    let bound = cosine * Ivl::from(2.0 * radius);
    Ok(bound.is_finite() && bound.lo >= -zone)
}

/// The cosine of the turn of the section between `p` and `q` on a cylinder (about its axis)
/// or a torus (about its tube), enclosed: the dot product of the unit radial directions there,
/// in interval arithmetic with the points and the surface's frame as exact data (the pin's
/// `inside_round_turn_fits` bounds its chart's angle so). `None` for another surface or a
/// point on the axis (or the torus's core circle).
fn section_cosine(surface: &Surface, p: Point3, q: Point3) -> Option<Ivl> {
    let radial = |x: Point3| -> Option<V> {
        match surface {
            Surface::Cylinder(c) => {
                let fr = c.frame();
                let along = exact(fr.z().as_vec());
                let d = sub(
                    exact(x - Point3::ORIGIN),
                    exact(fr.origin() - Point3::ORIGIN),
                );
                let up = dot(d, along);
                unit(sub(d, scale(along, up)))
            }
            Surface::Torus(t) => {
                let fr = t.frame();
                let along = exact(fr.z().as_vec());
                let d = sub(
                    exact(x - Point3::ORIGIN),
                    exact(fr.origin() - Point3::ORIGIN),
                );
                let up = dot(d, along);
                let out = unit(sub(d, scale(along, up)))?;
                // The tube's angle, as a direction in the meridian: out from the core
                // circle, then along the axis.
                let across = dot(sub(d, scale(out, Ivl::from(t.major().mm()))), out);
                unit([across, up, Ivl::from(0.0)])
            }
            _ => None,
        }
    };
    let c = dot(radial(p)?, radial(q)?);
    c.is_finite().then_some(c)
}

/// A vector of intervals.
type V = [Ivl; 3];

/// `v`'s coordinates as exact intervals.
fn exact(v: Vec3) -> V {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: V, k: Ivl) -> V {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: V, b: V) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a` over its length, `None` where the length may be zero.
fn unit(a: V) -> Option<V> {
    let len = dot(a, a).sqrt();
    if !(len.lo > 0.0 && len.is_finite()) {
        return None;
    }
    Some([a[0] / len, a[1] / len, a[2] / len])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_blend::{BlendAsk, Size, blend};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    use super::*;

    /// Row `PF10409`: a round 1e-5 over the wall on a block's top edge is one the shell takes off.
    /// On one unit of work it is not read, which is `Exhausted` and never "no such round".
    #[test]
    fn a_round_not_read_on_a_short_budget_is_not_left_on() {
        let (doc, stop) = (Document::default(), Stop::new());
        let with = |limit: Option<u64>, f: &mut dyn FnMut(&mut Cx<'_>)| {
            let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
            let mut scratch = Scratch::new();
            f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
        };
        let mm = Length::from_mm;
        let mut made = None;
        with(None, &mut |cx| {
            let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [mm(60.0), mm(40.0), mm(25.0)];
            let block = scx_make::block(&at, size, cx).unwrap().body;
            let edges = block
                .edges()
                .filter(|e| {
                    let m = e.middle().unwrap();
                    m.y.abs() < 1e-9 && (m.z - 25.0).abs() < 1e-9
                })
                .map(scx_brep::Edge::id)
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(3.000_01)),
                section: Section::Circle,
            };
            made = Some(blend(&block, &[ask], cx).unwrap().done.body);
        });
        let body = made.unwrap();
        let low = |f: &scx_brep::Face<'_>| f.bounding_box().is_some_and(|b| b.max().z < 1.0);
        let bottom = body.faces().filter(low).map(scx_brep::Face::id).collect();
        let round: BTreeSet<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(round.len(), 1);
        let read = |limit| {
            let mut told = None;
            with(limit, &mut |cx| {
                told = Some(hair_rounds(&body, &bottom, 3.0, cx));
            });
            told.unwrap()
        };
        assert_eq!(read(Some(1)), Err(OffsetError::Exhausted));
        for enough in [Some(2), None] {
            assert_eq!(read(enough), Ok(round.clone()), "{enough:?}");
        }
    }
}
