// Written for solidcorex. Apache-2.0.
//! The fixed end of a rectangular boss is a hole in the plate's upper face.
//! Read that loop as the foot of the prism. The plane of the cut ends at
//! the foot: extending the cut to the plate's outside would cut the plate.

use super::{
    BTreeMap, BTreeSet, Brep, Corner, EdgeId, EdgeShape, FaceId, Ivl, Level, LocalError, Plan,
    Point3, Vec3, corners_on, out_side, past, wall_of,
};
use scx_brep::{Face, Fin, Loop};
use scx_curve::Curve;
use scx_surface::{Plane, Surface};

pub(super) struct Boss {
    pub(super) foot: usize,
    pub(super) edges: BTreeSet<EdgeId>,
}

/// A second rectangle runs up to its own lid or down to a hole in the underside.
/// A circular rim may only run down, on a cylinder. In particular a pocket's
/// floor, even one parallel to the deck, is neither of those ends.
enum Neighbour {
    Block {
        lid: FaceId,
    },
    Hole {
        exit: FaceId,
        cylinder: Option<FaceId>,
    },
}

fn neighbour(
    body: &Brep,
    rim: Loop<'_>,
    (origin, axis): (Point3, Vec3),
    zone: f64,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Neighbour>, LocalError> {
    if !matches!(rim.len(), 1 | 4) {
        return Ok(None);
    }
    let mut cylinder = None;
    let mut end: Option<(EdgeId, Fin)> = None;
    let mut across = BTreeSet::new();
    for u in rim.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 {
            return Ok(None);
        }
        let Some(wall) = wall_of(body, e.id(), rim.face().id()).and_then(|id| body.face(id)) else {
            return Ok(None);
        };
        if wall.loops().len() != 1 || wall.loops().next().is_none_or(|lp| lp.len() != 4) {
            return Ok(None);
        }
        match wall.surface() {
            Surface::Cylinder(c)
                if rim.len() == 1 && c.frame().z().as_vec().cross(axis).length() <= 1e-12 =>
            {
                cylinder = Some(wall.id());
            }
            Surface::Plane(p)
                if rim.len() == 4 && p.frame().z().as_vec().dot(axis).abs() <= 1e-12 =>
            {
                let a = u.end().point() - u.start().point();
                let b = u.next().end().point() - u.end().point();
                if a.dot(b).abs() > 1e-12 * a.length() * b.length() {
                    return Ok(None);
                }
            }
            _ => return Ok(None),
        }
        // Follow each wall to its far edge. The face there is read off the
        // edge's fins: looking up its use could go through that whole face.
        let Some(side) = wall.uses().find(|v| v.edge().id() == e.id()) else {
            return Ok(None);
        };
        let far = side.next().next().edge();
        if far.fins().len() != 2 || !across.insert(far.id()) {
            return Ok(None);
        }
        let Some(fin) = far.fins().find(|f| f.face != wall.id()) else {
            return Ok(None);
        };
        if end.is_some_and(|(_, first)| first.face != fin.face) {
            return Ok(None);
        }
        end = Some((far.id(), fin));
    }
    let Some((far, fin)) = end else {
        return Ok(None);
    };
    let Some(face) = body.face(fin.face) else {
        return Ok(None);
    };
    // A lid has one loop, the underside at most the exits of two holes
    // beside its own, and none has over four sides ([`plate`]).
    if face.loops().len() > 3 || face.loops().any(|lp| lp.len() > 4) {
        return Ok(None);
    }
    // Two holes can exit through the same face, in either order on its
    // underside. One far edge names the loop; the others are matched to it below.
    let mut exit = None;
    for u in face.uses() {
        tick()?;
        if u.edge().id() == far && u.sense() == fin.sense {
            exit = Some(u.lp());
            break;
        }
    }
    let Some(lp) = exit else {
        return Ok(None);
    };
    let (Surface::Plane(p), Some(sign)) = (face.surface(), out_side(body, face.id())?) else {
        return Ok(None);
    };
    let up = p.frame().z().as_vec() * sign;
    let hole = up.dot(axis) < 0.;
    let way = if hole { -axis } else { axis };
    // A lid must end at its outer wire, a through hole at an inner one.
    if hole != (lp.index() != 0) {
        return Ok(None);
    }
    if up.cross(axis).length() > 1e-12 || (!hole && cylinder.is_some()) || lp.len() != rim.len() {
        return Ok(None);
    }
    for u in lp.uses() {
        tick()?;
        if !across.remove(&u.edge().id()) || past(origin, way, u.start().point()).lo <= zone {
            return Ok(None);
        }
    }
    Ok(Some(if hole {
        Neighbour::Hole {
            exit: face.id(),
            cylinder,
        }
    } else {
        Neighbour::Block { lid: face.id() }
    }))
}

/// A vertical plane separating the two footprints keeps them apart throughout
/// the tilt. Try the sides of both rectangles. For a bore, also try the line
/// from each corner to its centre: the seam vertex alone says nothing.
fn apart(
    foot: Loop<'_>,
    rim: Loop<'_>,
    lid: Option<Face<'_>>,
    axis: Vec3,
    zone: f64,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<bool, LocalError> {
    let Some(first) = foot.uses().next() else {
        return Ok(false);
    };
    let origin = first.start().point();
    let circle = rim.uses().next().and_then(|u| match u.edge().shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some((c.frame().origin(), c.radius().mm())),
        _ => None,
    });
    let mut separates = |direction: Vec3| -> Result<bool, LocalError> {
        tick()?;
        let Some(unit) = direction.normalized() else {
            return Ok(false);
        };
        let project = |p| past(origin, unit.as_vec(), p);
        let mut block = Ivl::from(0.);
        for u in foot.uses() {
            tick()?;
            block = block.hull(project(u.start().point()));
        }
        let other = if let Some((centre, r)) = circle {
            project(centre) + Ivl::new(-r, r)
        } else {
            let mut extent: Option<Ivl> = None;
            for v in rim.uses().chain(lid.into_iter().flat_map(Face::uses)) {
                tick()?;
                let here = project(v.start().point());
                extent = Some(extent.map_or(here, |span| span.hull(here)));
            }
            extent.unwrap_or_else(Ivl::whole)
        };
        Ok((block - other).mig() > zone)
    };
    for u in foot.uses().chain(rim.uses().filter(|_| circle.is_none())) {
        let start = u.start().point();
        if separates((u.end().point() - start).cross(axis))? {
            return Ok(true);
        }
        if let Some((centre, _)) = circle
            && separates(axis.cross(centre - start).cross(axis))?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// All other walls of the plate stay below its deck. Only the two ends of a
/// through hole may add trims, and only its wall may be round.
fn plate(
    body: &Brep,
    deck: FaceId,
    beside: &[Neighbour],
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<bool, LocalError> {
    for face in body.faces() {
        tick()?;
        let mut wall = false;
        let mut loops = if face.id() == deck {
            2 + beside.len()
        } else {
            1
        };
        for other in beside {
            if let Neighbour::Hole { exit, cylinder } = other {
                wall |= Some(face.id()) == *cylinder;
                loops += usize::from(face.id() == *exit);
            }
        }
        if face.loops().len() != loops || (!wall && !matches!(face.surface(), Surface::Plane(_))) {
            return Ok(false);
        }
        for lp in face.loops() {
            // All inner loops are accounted for: only a bore has a one-edge rim.
            let ring = lp.index() != 0 && lp.len() == 1;
            if !ring && lp.len() != 4 {
                return Ok(false);
            }
            for u in lp.uses() {
                tick()?;
                if u.edge().fins().len() != 2 {
                    return Ok(false);
                }
                match u.edge().shape() {
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    } if !ring => {}
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    } if ring || wall => {}
                    _ => return Ok(false),
                }
            }
        }
    }
    Ok(true)
}

/// A rectangular top and the loop found down its own walls. The tilted
/// top stays over this footprint, even where one side of it rises.
pub(super) fn plan(
    body: &Brep,
    top: Face<'_>,
    foot: Loop<'_>,
    target: &Plane,
    sign: f64,
    zone: f64,
    allow_askew: bool,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Plan>, LocalError> {
    let base = foot.face();
    if foot.index() == 0 || foot.len() != 4 || !(2..=4).contains(&base.loops().len()) {
        return Ok(None);
    }
    let (Surface::Plane(p), Surface::Plane(q)) = (top.surface(), base.surface()) else {
        return Ok(None);
    };
    let Some(side) = out_side(body, base.id())? else {
        return Ok(None);
    };
    let axis = q.frame().z().as_vec() * side;
    let normal = target.frame().z().as_vec() * sign;
    let point = target.frame().origin();
    let tangent = axis.cross(normal);
    if (p.frame().z().as_vec() * sign - axis).length() > 1e-12
        || normal.dot(axis) <= crate::replace::SQUARE
        || tangent.length() <= 1e-12
    {
        return Ok(None);
    }
    let origin = q.frame().origin();
    let mut beside = Vec::new();
    let mut lid = None;
    for rim in base.loops().skip(1).filter(|lp| lp.index() != foot.index()) {
        let Some(other) = neighbour(body, rim, (origin, axis), zone, tick)? else {
            return Ok(None);
        };
        // At most one other block may rise above the deck. Check only
        // its own lid against this rim, regardless of which rim came first.
        let cover = match other {
            Neighbour::Block { lid: id } if lid.is_none() => {
                lid = body.face(id);
                lid
            }
            Neighbour::Block { .. } => return Ok(None),
            Neighbour::Hole { .. } => None,
        };
        if !apart(foot, rim, cover, axis, zone, tick)? {
            return Ok(None);
        }
        beside.push(other);
    }
    if !plate(body, base.id(), &beside, tick)? {
        return Ok(None);
    }
    let mut rims = BTreeSet::new();
    for u in top.uses() {
        tick()?;
        // A pocket's floor is on the other side of the deck.
        if past(q.frame().origin(), axis, u.start().point()).lo <= zone {
            return Ok(None);
        }
        rims.insert(u.edge().id());
    }
    // A plate's wall that rises over its own face could stand in the way of a side that rises.
    for v in body.vertices() {
        tick()?;
        if past(q.frame().origin(), axis, v.point()).hi > zone
            && !top.uses().any(|u| u.start().id() == v.id())
            && !lid.is_some_and(|f| f.uses().any(|u| u.start().id() == v.id()))
        {
            return Ok(None);
        }
    }
    let mut edges = BTreeSet::new();
    let mut along = false;
    for u in foot.uses() {
        tick()?;
        let e = u.edge().id();
        let Some(wall) = wall_of(body, e, base.id()).and_then(|id| body.face(id)) else {
            return Ok(None);
        };
        let Surface::Plane(w) = wall.surface() else {
            return Ok(None);
        };
        let out = w.frame().z().as_vec();
        let Some(bottom) = wall.uses().find(|v| v.edge().id() == e) else {
            return Ok(None);
        };
        // The side across from the foot must be on the picked face.
        if out.dot(axis).abs() > 1e-12 || !rims.remove(&bottom.next().next().edge().id()) {
            return Ok(None);
        }
        let Some(next) =
            wall_of(body, u.next().edge().id(), base.id()).and_then(|id| body.face(id))
        else {
            return Ok(None);
        };
        let Surface::Plane(next) = next.surface() else {
            return Ok(None);
        };
        if out.dot(next.frame().z().as_vec()).abs() > 1e-12 {
            return Ok(None);
        }
        along |= out.dot(tangent).abs() <= 1e-12 * tangent.length();
        for v in wall.uses() {
            tick()?;
            edges.insert(v.edge().id());
        }
    }
    if !rims.is_empty() || edges.len() != 12 {
        return Ok(None);
    }
    // Keep the oblique case to the six plate faces, four walls and lid.
    if !along && (!allow_askew || body.faces().len() != 11) {
        return Ok(None);
    }
    let level = Level {
        point,
        normal,
        cos: past(Point3::ORIGIN, normal, Point3::new(axis.x, axis.y, axis.z)),
        zone,
    };
    let Some(read) = corners_on(foot.uses(), &level, false, tick)? else {
        return Ok(None);
    };
    if !read.met {
        // The four walls still stand. Use ordinary replacement.
        return Ok(None);
    }
    if !read.under {
        // Nothing of the foot is left but a hair: the caller takes a block that is all gone.
        return Ok(None);
    }
    if !along {
        // As in Cut::straight, a side keeps area if either end is under the
        // plane. A single point on the plane leaves no wall. Count sides in
        // loop order so the closing side is treated like every other one.
        let stands = |v| read.each.get(&v) == Some(&Corner::Under);
        let mut lost = 0;
        for u in foot.uses() {
            tick()?;
            if !stands(u.start().id()) && !stands(u.end().id()) {
                lost += 1;
            }
        }
        if lost != 1 {
            return Ok(None);
        }
    }
    Ok(Some(Plan {
        boss: Some(Boss {
            foot: foot.index(),
            edges,
        }),
        fixed: base.id(),
        normal,
        point,
        axis,
        on: read.on,
        arcs: BTreeMap::new(),
        snapped: read.snapped,
        thin: read.thin,
    }))
}
