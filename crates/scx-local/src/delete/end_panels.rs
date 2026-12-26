// Written for solidcorex. Apache-2.0.
//! End triangles left by a chord chamfer between two supports.
//! Filling back to the original intersection shrinks each such
//! triangle to the point where its two rails used to meet.

use super::{Brep, FaceId, Point3, Surface};
use scx_brep::{Use, UseGeom, VertexId};
use scx_curve::Curve2;
use scx_nurbs::Approach;
use scx_surface::{BlendSurface, Definition, blend::Section};
use std::collections::BTreeSet;

/// The actual end of a rail. A cut across a blend can trim the
/// rails at different stations, both short of the end of its net.
fn foot(net: &BlendSurface, u: Use<'_>, at: VertexId, tol: f64) -> Option<(bool, Point3)> {
    let UseGeom::Pcurve {
        curve: curve @ Curve2::Line(_),
        interval,
    } = u.geom()
    else {
        return None;
    };
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let v = net.net().domain().y_interval();
    if a.y != b.y || (a.y != v.min() && a.y != v.max()) {
        return None;
    }
    let (uv, p) = if u.edge().start().id() == at {
        (a, u.edge().start())
    } else {
        (b, u.edge().end())
    };
    let xyz = net.net().point([uv.x, uv.y], [Approach::Above; 2]).ok()?;
    if Point3::from_array(xyz).distance(p.point()) > tol {
        return None;
    }
    let t = if net.flip()[0] { -uv.x } else { uv.x };
    let t = net.base().leader().t(t);
    Some((
        a.y == v.min(),
        net.place().apply(net.base().blend().spine().point(t)),
    ))
}

fn panels(body: &Brep, id: FaceId) -> Option<Vec<FaceId>> {
    let face = body.face(id)?;
    let Surface::Procedural(p) = face.surface() else {
        return None;
    };
    let Definition::Blend(net) = p.definition() else {
        return None;
    };
    let blend = net.base().blend();
    if !matches!(blend.section(), Section::Chord)
        || net.across().is_some()
        || net.scale().is_none()
        || face.loops().len() != 1
        || face.uses().take(5).count() != 4
    {
        return None;
    }
    let tol = body.resolution().zone().mm();
    let mut panels = Vec::new();
    let mut sections = 0;
    let mut supports = [None; 2];
    for u in face.uses() {
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let other = body.face(edge.fins().find(|fin| fin.face != id)?.face)?;
        let a = u.start();
        let b = u.end();
        // A section must join opposite rails. At a skew end the
        // uncut station can be the one on either rail.
        if let (Some((i, x)), Some((j, y))) = (
            foot(net, u.prev(), a.id(), tol),
            foot(net, u.next(), b.id(), tol),
        ) {
            if i == j {
                return None;
            }
            sections += 1;
            if matches!(other.surface(), Surface::Plane(_))
                && other.loops().len() == 1
                && other.uses().take(4).count() == 3
                && other.uses().map(Use::start).any(|v| {
                    v.id() != a.id()
                        && v.id() != b.id()
                        && (v.point().distance(x) <= tol || v.point().distance(y) <= tol)
                })
            {
                panels.push(other.id());
            }
            continue;
        }
        // Each rail must still have its own placed original support.
        if !super::is_analytic(other.surface()) {
            return None;
        }
        let bounds = other.bounding_box()?.union(face.bounding_box()?);
        for (seen, s) in supports.iter_mut().zip(blend.supports()) {
            if !super::is_analytic(s.surface()) {
                return None;
            }
            let (placed, _) = s.surface().transformed(net.place()).ok()?;
            if scx_surface::same_surface(other.surface(), &placed, &bounds, body.resolution()) {
                if seen.replace(other.id()).is_some() {
                    return None;
                }
                break;
            }
        }
    }
    let [Some(a), Some(b)] = supports else {
        return None;
    };
    (a != b && sections == 2).then_some(panels)
}

pub(super) fn include(body: &Brep, gone: &mut BTreeSet<FaceId>) {
    let more: Vec<_> = gone
        .iter()
        .filter_map(|&f| panels(body, f))
        .flatten()
        .collect();
    gone.extend(more);
}
