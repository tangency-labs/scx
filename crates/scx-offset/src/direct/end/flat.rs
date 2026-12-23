// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_num::vector3d::{Point3, Vec3};

pub(super) enum Event {
    Gone,
    Shorten,
    Extend,
}

const EPS: f64 = 64. * f64::EPSILON;

/// Read only a single trimmed outer cylinder with two square ends.
/// At a cap centre x the last point in direction n is at signed height
/// (x-p).n + r |axis x n|. Between the caps this bound is affine.
pub(super) fn event(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let face = b.face(id)?;
    if face.loops().len() != 1 || b.lumps().take(2).count() != 1 {
        return None;
    }
    let mut cylinder = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let g = b.face(edge.fins().find(|f| f.face != id)?.face)?;
        match g.surface() {
            Surface::Cylinder(c) => cylinder = Some(c),
            Surface::Plane(_) if ends.len() < 2 => ends.push(g.id()),
            _ => return None,
        }
    }
    let c = cylinder?;
    let axis = c.frame().z().as_vec();
    let r = c.radius().mm();
    let o = c.frame().origin();
    let zone = b.resolution().zone().mm();
    let span = r * axis.cross(n).length();
    if ends.is_empty() || span <= zone {
        return None;
    }
    let mut caps = [None; 2];
    for g in b.faces() {
        tick()?;
        match g.surface() {
            Surface::Cylinder(s)
                if s.frame() == c.frame()
                    && s.radius() == c.radius()
                    && g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
                    && g.shell(FaceSide::Back).region().is_solid() == (s.sense().sign() > 0.) => {}
            Surface::Plane(_) if g.loops().len() == 1 => {
                let (q, m) = outward_plane(g)?;
                if m.cross(axis).length() <= EPS {
                    let x = o + axis * ((q - o).dot(m) / axis.dot(m));
                    let end = caps.get_mut(usize::from(m.dot(axis) > 0.))?;
                    if end.replace((g.id(), x)).is_some() {
                        return None;
                    }
                } else if ends.contains(&g.id()) {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let [Some(a), Some(z)] = caps else {
        return None;
    };
    let mut gone = true;
    let mut change = false;
    // Permit roundoff in the cap support comparison, never a modelling
    // tolerance of travel before contact.
    let noise = (EPS * r).min(zone * 1e-6);
    for (cap, x) in [a, z] {
        let h = (x - p).dot(n) + span;
        if !h.is_finite() || h - d.min(0.) >= span {
            return None;
        }
        gone &= h - d <= noise;
        change |= if d > 0. {
            ends.contains(&cap) && h - d <= noise
        } else {
            !ends.contains(&cap) && h - d >= -noise
        };
    }
    if !change {
        return None;
    }
    // Other flats must miss the entire swept segment. A point cut
    // by both planes would exceed the disk's support in their summed
    // direction. Prove separation at both ends for the deeper cut.
    for g in b.faces() {
        tick()?;
        if [id, a.0, z.0].contains(&g.id()) {
            continue;
        }
        if let Some((q, m)) = outward_plane(g) {
            let reach = r * axis.cross(n + m).length();
            for x in [a.1, z.1] {
                let gap = (p - x).dot(n) + d.min(0.) + (q - x).dot(m) - reach;
                if !gap.is_finite() || gap <= zone {
                    return None;
                }
            }
        }
    }
    Some(if d < 0. {
        Event::Extend
    } else if gone {
        Event::Gone
    } else {
        Event::Shorten
    })
}
