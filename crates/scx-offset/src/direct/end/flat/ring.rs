// Written for solidcorex. Apache-2.0.
//! Reconnect the outer equator where a flat leaves a ring torus.
use super::{Brep, EPS, FaceId, FaceSide, Point3, Vec3, at_support, outward_plane, spacing};
use scx_brep::{Draft, EdgeShape, UseGeom};
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_surface::Surface;

/// Beyond the major radius, a plane parallel to the axis cuts a
/// single disk out of the outer flank. Its two halves interrupt the
/// same chart boundary. Leave all other seam layouts to replacement.
pub(super) fn restore(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Draft> {
    let Surface::Torus(t) = wall.surface() else {
        return None;
    };
    let axis = t.frame().z().as_vec();
    let center = t.frame().origin();
    let (major, minor) = (t.major().mm(), t.minor().mm());
    let zone = b.resolution().zone().mm();
    let h = (p - center).dot(n);
    let support = |w: Vec3| major * axis.cross(w).length() + minor * w.length();
    let outside = t.sense().sign() > 0.;
    if d <= 0.
        || major <= minor + zone
        || axis.dot(n).abs() > EPS
        || h <= major + zone
        || wall.shell(FaceSide::Front).region().is_solid() == outside
        || wall.shell(FaceSide::Back).region().is_solid() != outside
        || !at_support(
            center,
            p,
            n,
            support(n),
            d,
            spacing(center, n, major + minor, zone),
        )
    {
        return None;
    }
    for f in b.faces() {
        tick()?;
        if f.id() == id || f.id() == wall.id() {
            continue;
        }
        let (q, m) = outward_plane(f)?;
        // A point common to the two excised patches would exceed
        // the support of the torus in the sum direction.
        let gap = h + (q - center).dot(m) - support(n + m);
        if !gap.is_finite() || gap <= zone || f.loops().len() != 1 {
            return None;
        }
    }
    let mut rim = b.face(id)?.uses();
    let (first, second) = (rim.next()?.edge(), rim.next()?.edge());
    if rim.next().is_some() || first.id() == second.id() {
        return None;
    }
    for edge in [first, second] {
        if edge.fins().len() != 2 || !edge.fins().any(|f| f.face == wall.id()) {
            return None;
        }
    }
    let spoke = |v| {
        let mut edges = b
            .vertex(v)?
            .edges()
            .filter(|e| e.id() != first.id() && e.id() != second.id());
        let e = edges.next()?;
        if edges.next().is_some() || e.fins().len() != 2 || e.fins().any(|f| f.face != wall.id()) {
            return None;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            return None;
        };
        (c.frame().origin() == center
            && c.radius().mm() == major + minor
            && c.frame().z().as_vec().cross(axis).length() <= EPS)
            .then_some((e, *c, *interval))
    };
    let (mut a, mut z) = (spoke(first.start().id())?, spoke(first.end().id())?);
    if a.2.min() > z.2.min() {
        std::mem::swap(&mut a, &mut z);
    }
    let ((left, c, i), (right, k, j)) = (a, z);
    let ends = [left.end().id(), right.start().id()];
    let span = Extent1d::new(i.min(), j.max())?;
    if c != k
        || i.max() >= j.min()
        || j.min() - i.max() >= std::f64::consts::PI
        || (c.point(f64::midpoint(i.max(), j.min())) - p).dot(n) <= 0.
        || span.length() > std::f64::consts::TAU
        || ends[0] == ends[1]
        || !ends
            .iter()
            .all(|v| first.geometry().ends.contains(v) && second.geometry().ends.contains(v))
    {
        return None;
    }
    let mut draft = b.edit();
    let doc = scx_brep::Document::with_resolution(b.resolution());
    let mut kept = draft.kept_uses(wall.id(), &doc)?;
    kept.forget(left.id());
    draft.remove_face(id)?;
    let g = draft.edge_mut(left.id())?;
    g.ends[1] = right.end().id();
    let EdgeShape::Curve { interval, .. } = &mut g.shape else {
        return None;
    };
    *interval = span;
    draft.edit_face(wall.id(), |rec| {
        extend(
            rec,
            [first.id(), second.id()],
            [left.id(), right.id()],
            [i, j],
            tick,
        )
    })??;
    draft.remove_edge(first.id())?;
    draft.remove_edge(second.id())?;
    draft.merge_edge(right.id(), left.id())?;
    for v in ends {
        draft.remove_vertex(v)?;
    }
    // Scaling may record an explicit bound on each half and a
    // subsequent edit may certify them independently. Neither bound
    // covers the full turn. Resolve both uses on the joined interval.
    draft.write_pcurves_kept(wall.id(), &doc, &mut kept).ok()?;
    Some(draft)
}

fn extend(
    rec: &mut scx_brep::FaceRecord,
    [first, second]: [scx_brep::EdgeId; 2],
    [left, right]: [scx_brep::EdgeId; 2],
    [i, j]: [Extent1d; 2],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    // Each side of the seam has a different constant V. Require
    // matching angle maps before asking the writer to join them.
    for l in &mut rec.loops {
        let uses = &mut l.uses;
        for u in uses.iter() {
            tick()?;
            if u.edge != left {
                continue;
            }
            let other = uses
                .iter()
                .find(|v| v.edge == right && v.sense == u.sense)?;
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(a),
                interval: s,
            } = &u.geom
            else {
                return None;
            };
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(b),
                interval: t,
            } = &other.geom
            else {
                return None;
            };
            if a != b || a.axis() != AngleAxis::U || a.rate() != 0. || *s != i || *t != j {
                return None;
            }
        }
        uses.retain(|u| u.edge != first && u.edge != second && u.edge != right);
    }
    Some(())
}
