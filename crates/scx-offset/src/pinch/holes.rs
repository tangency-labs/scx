// Written for solidcorex. Apache-2.0.
//! Round holes whose rim tubes pinch at the hole's axis in a rounded outset (the pin's
//! `offset_executive::tube_pinch`, #33289, the hole half of `offset_with_pinched_rims`; row
//! PF4659).
//!
//! **The event.** A wall `W` on a whole cylinder of radius `rho` about the line `C + t a`, the
//! material outside it, between two planes square to `a`: the top `T` and either a bottom (a
//! through hole: a second rim) or a floor `F` (a blind bore or a recess). With `d >= rho` the
//! tube of radius `d` about each rim circle runs through the axis and folds, so the join
//! refuses it ([`OffsetError::TubeFolds`]); `W`'s own offset, of radius `rho - d <= 0`, vanishes.
//!
//! **The geometry.** Over the rim's disc (`r < rho`, height `z > 0` above the rim's plane) a
//! point is nearest the body at the rim circle at its own angle, at distance
//! `sqrt((rho - r)^2 + z^2)`: the tube `C + rho e_r + d (cos v e_r + sin v a)`. Its distance from
//! the axis, `rho + d cos v`, is zero at `cos v* = -rho / d`, the apex `(axis, h*)`,
//! `h* = d sin v* = sqrt(d^2 - rho^2)`. Over the disc the offset is the space under the tube's
//! part `v in [pi/2, v*]` (the apple of the spindle torus of major radius `rho` and minor `d`,
//! [`SpindlePart`]; down to the apex, the revolution of the tube's arc that ends there, its
//! pole), the dimple above it left out. Inside the hole every
//! point is within `rho <= d` of the wall: the hole is filled. A floor at depth `depth`, moved
//! to `u = d - depth`, cuts the dimple where `u > h*`: its offset is the disc of radius
//! `rho - sqrt(d^2 - u^2)` at `u`, and the torus runs from the top's circle down to that disc's.
//! Otherwise the floor is buried.
//!
//! **How it is built.** The body with each such hole filled (its walls and floor deleted,
//! [`scx_local::delete_faces`], which drops the rims' loops from their planes) is a solid whose
//! outset contains the body's (the pin's module notes give the argument): the outset adds the
//! dimples alone. In that outset each rim's plane, moved by `d`, covers the rim's disc; the
//! dimple is cut out of it as a Draft edit ([`dimpled`]): the circle of radius `rho` at height
//! `d` becomes an inner loop of the moved plane, and the dimple's skin (the apple face down to
//! its apex pole, or down to the raised floor's circle and that floor's disc) closes it. The pin
//! builds the same faces as a revolved sheet merged and stitched in place of a separate disc.
//!
//! **When.** Decided from the topology and the numbers alone ([`pinched_holes`]), as the pin:
//! the wall's faces on one cylinder, the material outside it; every edge of the wall on the
//! wall, the top or the other end; the other end a plane square to the axis (a floor: one loop,
//! meeting only the wall); `d >= rho` within the tolerance; and nothing else of the body within
//! `d` of a dimple ([`clear`]). A hole that pinches with something else within reach is
//! refused as its tube's fold with the largest size short of its radius (in
//! [`super::with_pinched_rims`]).

use std::sync::Arc;

use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, ShellId,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Procedural, Revolution, SpindlePart, Surface, TorusPart};

use super::{apart, apex_height, outward, plane, radial};

/// A rim of a pinched hole: the circle where its wall meets a plane square to its axis.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HoleRim {
    /// The plane (the top or a through hole's bottom).
    plane: FaceId,
    /// The rim's edge: the whole circle.
    pub(crate) edge: EdgeId,
    /// The circle's centre on the axis.
    centre: Point3,
    /// The plane's outward normal (unit), along the axis.
    out: Vec3,
    /// A point of the rim circle (its vertex): the dimple's seam turns about the axis there.
    at: Point3,
    /// How far behind the plane the hole's other end lies (its depth from this rim).
    depth: f64,
    /// Whether the other end is a floor (kept, raised by `d`), not a second rim.
    floored: bool,
}

/// A hole whose rims' tubes pinch at its axis.
#[derive(Debug, Clone)]
pub(crate) struct Hole {
    /// The wall's faces, on one cylinder.
    pub(crate) walls: Vec<FaceId>,
    /// The floor of a blind hole.
    pub(crate) floor: Option<FaceId>,
    /// Its rims (two for a through hole).
    pub(crate) rims: Vec<HoleRim>,
    /// The cylinder's radius, mm.
    pub(crate) rho: f64,
    /// Whether nothing else of the body comes within the distance of its dimples ([`clear`]):
    /// a hole that is not clear is refused (its tube folds, and the dimple would be wrong).
    pub(crate) clear: bool,
}

/// The box of the solid cylinder of radius `r` about the axis through `c` along the unit `a`,
/// between the heights `h0 <= h1` along it (the pin's `column_box`): the radius times the
/// sine of the axis's angle to each coordinate axis, from the other two components, padded by
/// a few rounding units of the radius. `None` for one not finite.
fn column_box(c: Point3, a: Vec3, r: f64, h0: f64, h1: f64) -> Option<Extent3d> {
    let (p, q) = (c + a * h0, c + a * h1);
    let reach = |s: f64, t: f64| r * (s * s + t * t).sqrt() * (1.0 + 1e-12) + r * 1e-12;
    let (rx, ry, rz) = (reach(a.y, a.z), reach(a.x, a.z), reach(a.x, a.y));
    Extent3d::spanning(
        Point3::new(p.x.min(q.x) - rx, p.y.min(q.y) - ry, p.z.min(q.z) - rz),
        Point3::new(p.x.max(q.x) + rx, p.y.max(q.y) + ry, p.z.max(q.z) + rz),
    )
}

/// The edges of face `f`, each with the faces across it (not `f`: none for a seam), in loop
/// order.
fn edges_across(body: &Brep, f: FaceId) -> Option<Vec<(EdgeId, Vec<FaceId>)>> {
    let face = body.face(f)?;
    Some(
        face.uses()
            .map(|u| {
                let e = u.edge();
                (
                    e.id(),
                    e.fins().map(|n| n.face).filter(|&g| g != f).collect(),
                )
            })
            .collect(),
    )
}

/// The axis point, unit axis and radius of the hole wall `f` (a cylinder face whose material
/// lies away from its axis); `None` for any other face.
fn hole_cylinder(body: &Brep, f: FaceId) -> Option<(Point3, Vec3, f64)> {
    let cyl = scx_bodyq::cylinder_face(body, f).ok()?;
    if cyl.material_toward_axis {
        return None;
    }
    Some((
        cyl.axis_point,
        cyl.axis.normalized()?.as_vec(),
        cyl.radius.mm(),
    ))
}

/// The hole whose wall has the cylinder face `w`, where the outset by `d` pinches its rims
/// (module notes); `None` otherwise.
fn pinched_hole(body: &Brep, w: FaceId, d: f64, tol: f64) -> Option<Hole> {
    let cyl = scx_bodyq::cylinder_face(body, w).ok()?;
    let (origin, axis, rho) = (
        cyl.axis_point,
        cyl.axis.normalized()?.as_vec(),
        cyl.radius.mm(),
    );
    if !(rho > tol && rho.is_finite() && d >= rho - tol) {
        return None;
    }
    // a hole's wall: the outward normal points at the axis
    if cyl.material_toward_axis {
        return None;
    }
    // the same cylinder: the axis parallel, through the same line, the same radius; a face on
    // it whose material lies toward the axis is not this event's
    let same_cylinder = |g: FaceId| -> Option<bool> {
        let Ok(c) = scx_bodyq::cylinder_face(body, g) else {
            return Some(false);
        };
        let a = c.axis.normalized()?.as_vec();
        let off = c.axis_point - origin;
        let gap = off - axis * off.dot(axis);
        let same = a.cross(axis).length() <= 1e-9
            && gap.length() <= tol
            && (c.radius.mm() - rho).abs() <= tol;
        if same && c.material_toward_axis {
            return None;
        }
        Some(same)
    };
    let square =
        |g: FaceId| plane(body, g).is_some_and(|(_, n)| (n.dot(axis).abs() - 1.0).abs() <= 1e-9);
    // the wall's faces, gathered across their edges; the planes they meet
    let mut walls = vec![w];
    let mut planes: Vec<FaceId> = Vec::new();
    let mut next = 0;
    while let Some(&f) = walls.get(next) {
        next += 1;
        for (_, across) in edges_across(body, f)? {
            match across.as_slice() {
                [] => {}
                [g] if walls.contains(g) || planes.contains(g) => {}
                [g] => {
                    if same_cylinder(*g)? {
                        walls.push(*g);
                    } else if square(*g) {
                        planes.push(*g);
                    } else {
                        return None;
                    }
                }
                _ => return None,
            }
        }
    }
    let [p, q] = planes.as_slice() else {
        return None;
    };
    let level = |g: FaceId| plane(body, g).map(|(pt, n)| ((pt - origin).dot(axis), n));
    let ((hp, np), (hq, nq)) = (level(*p)?, level(*q)?);
    if (hp - hq).abs() <= tol {
        return None;
    }
    // each plane faces away from the hole (a rim) or into it (a floor)
    let rim_at = |n: Vec3, own: f64, other: f64| n.dot(axis) * (own - other) > 0.0;
    let mut ends = Vec::new();
    let mut floor = None;
    for (g, h, n, other) in [(*p, hp, np, hq), (*q, hq, nq, hp)] {
        if rim_at(n, h, other) {
            ends.push((g, h, n, (h - other).abs()));
        } else {
            // a floor: a whole disc meeting the wall alone
            let one_loop = body.face(g)?.loops().len() == 1;
            let on_wall = edges_across(body, g)?
                .iter()
                .all(|(_, across)| across.len() == 1 && across.iter().all(|x| walls.contains(x)));
            if floor.is_some() || !one_loop || !on_wall {
                return None;
            }
            floor = Some(g);
        }
    }
    let mut rims = Vec::new();
    for (g, h, n, depth) in ends {
        // the rim: the wall's one edge with the plane, a closed curve
        let mut on: Vec<EdgeId> = Vec::new();
        for &f in &walls {
            for (e, across) in edges_across(body, f)? {
                if across.as_slice() == [g] && !on.contains(&e) {
                    on.push(e);
                }
            }
        }
        let [e] = on.as_slice() else {
            return None;
        };
        let edge = body.edge(*e)?;
        let [v0, v1] = edge.ends();
        if v0 != v1 {
            return None;
        }
        rims.push(HoleRim {
            plane: g,
            edge: *e,
            centre: origin + axis * h,
            out: n.normalized()?.as_vec(),
            at: edge.start().point(),
            depth,
            floored: floor.is_some(),
        });
    }
    if rims.is_empty() {
        return None;
    }
    let mut hole = Hole {
        walls,
        floor,
        rims,
        rho,
        clear: false,
    };
    hole.clear = clear(body, &hole, d, tol);
    Some(hole)
}

/// Whether nothing of `body` but the hole's own faces comes within `d` of a dimple of `hole`
/// (module notes): each other face has a box apart from the points within `d` of the dimple's
/// column, or lies behind the rim's plane apart from the hole's column, or is a plane square to
/// the axis further than `d` below the apex.
fn clear(body: &Brep, hole: &Hole, d: f64, tol: f64) -> bool {
    let rho = hole.rho;
    let h_star = apex_height(rho, d);
    let own = |f: FaceId| {
        hole.walls.contains(&f) || hole.floor == Some(f) || hole.rims.iter().any(|r| r.plane == f)
    };
    for rim in &hole.rims {
        let (c, a) = (rim.centre, rim.out);
        // the dimple lies in the column of radius rho between h* and d over the rim: points
        // within d of it in the column of radius rho + d between h* - d and 2 d
        let (Some(near), Some(col)) = (
            column_box(c, a, rho + d + tol, h_star - d - tol, 2.0 * d + tol),
            column_box(c, a, rho + tol, h_star - d - tol, tol),
        ) else {
            return false;
        };
        for f in body.faces() {
            if own(f.id()) {
                continue;
            }
            let Some(bx) = f.bounding_box() else {
                return false;
            };
            if apart(&bx, &near) {
                continue;
            }
            // behind the rim's plane, apart from the hole's column
            let behind = bx.corners().iter().all(|&p| (p - c).dot(a) <= tol);
            if behind && apart(&bx, &col) {
                continue;
            }
            // a plane square to the axis further than d below the apex
            if let Some((p, n)) = plane(body, f.id())
                && (n.dot(a).abs() - 1.0).abs() <= 1e-9
                && (p - c).dot(a) < h_star - d - tol
            {
                continue;
            }
            return false;
        }
    }
    true
}

/// The holes of `body` whose rims' tubes pinch at their axes in a rounded outset by `d`.
pub(crate) fn pinched_holes(body: &Brep, d: f64) -> Vec<Hole> {
    let tol = body.resolution().xsect().mm();
    let mut holes: Vec<Hole> = Vec::new();
    for f in body.faces() {
        if holes.iter().any(|h| h.walls.contains(&f.id())) {
            continue;
        }
        if hole_cylinder(body, f.id()).is_none() {
            continue;
        }
        if let Some(hole) = pinched_hole(body, f.id(), d, tol) {
            holes.push(hole);
        }
    }
    holes
}

/// The face of `o` the outset by `d` made of `rim`'s plane: a plane square to the rim's axis
/// at `d` over it that holds the moved rim's centre and its moved point (the pin's
/// `moved_disc`, which finds the disc its filled body kept apart; here the plane is whole).
fn moved_top(o: &Brep, rim: &HoleRim, d: f64, stop: &Stop) -> Option<FaceId> {
    let tol = o.resolution().xsect().mm();
    let centre = rim.centre + rim.out * d;
    let at = rim.at + rim.out * d;
    let mut found = None;
    for f in o.faces() {
        let Some((p, n)) = plane(o, f.id()) else {
            continue;
        };
        if n.dot(rim.out) < 1.0 - 1e-9 || (p - centre).dot(rim.out).abs() > tol {
            continue;
        }
        let holds = |q: Point3| {
            scx_bodyq::face_contains(o, f.id(), q, &mut Budget::unlimited(), stop).unwrap_or(false)
        };
        if holds(centre) && holds(at) {
            if found.is_some() {
                return None;
            }
            found = Some(f.id());
        }
    }
    found
}

/// A whole circle edge about `centre` of radius `r` in the plane square to `z`, from and to
/// the vertex `v` at `from`.
fn circle_edge(
    draft: &mut Draft,
    centre: Point3,
    z: Vec3,
    r: f64,
    from: Point3,
    v: VertexId,
) -> Option<EdgeId> {
    let frame = Frame::new(centre, z, from - centre)?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    let interval = Extent1d::new(0.0, 2.0 * core::f64::consts::PI)?;
    let shape = EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    };
    draft.add_edge(EdgeGeom::new(shape, [v, v])).ok()
}

/// An arc edge from `from` to `to` about `centre`, of radius `r`, in the plane square to `z`,
/// turned by `angle` (radians) from `from` about `z`.
fn arc_edge(
    draft: &mut Draft,
    centre: Point3,
    z: Vec3,
    r: f64,
    from: (Point3, VertexId),
    to: VertexId,
    angle: f64,
) -> Option<EdgeId> {
    let frame = Frame::new(centre, z, from.0 - centre)?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    let interval = Extent1d::new(0.0, angle)?;
    let shape = EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    };
    draft.add_edge(EdgeGeom::new(shape, [from.1, to])).ok()
}

/// One rim's dimple: its axis point `centre` and unit axis `a`, the radial direction `e_r` its
/// seam turns at, the hole's radius and the distance.
struct Ring {
    centre: Point3,
    a: Vec3,
    e_r: Vec3,
    rho: f64,
    d: f64,
}

/// The faces a dimple meets or makes: the moved top (id, surface, whether its front is its
/// outside), the apple (surface, sides, whether its front is its outside) and a floor's sides.
struct Faces<'s> {
    top: (FaceId, &'s Surface, bool),
    apple: (&'s Surface, [ShellId; 2], bool),
    floor: [ShellId; 2],
}

impl Ring {
    /// The point of the tube at `e` (a unit radial direction) at the angle `v` past the top
    /// (`v = 0` on the top's circle, turning towards the axis).
    fn at(&self, e: Vec3, v: f64) -> Point3 {
        self.centre + e * (self.rho - self.d * fmath::sin(v)) + self.a * (self.d * fmath::cos(v))
    }
}

/// The top `faces.top` given the inner loop `uses` (clockwise about its outward normal).
fn hole_in_top(
    draft: &mut Draft,
    faces: &Faces<'_>,
    uses: Vec<(EdgeId, Sense)>,
    doc: Document,
) -> Option<()> {
    let (top, surface, _) = faces.top;
    let lp = draft.exact_loops(surface, &[uses], &doc).ok()?;
    draft.edit_face(top, |rec| rec.loops.extend(lp))?;
    let mut kept = draft.kept_uses(top, &doc)?;
    draft.write_pcurves_kept(top, &doc, &mut kept).ok()
}

/// The meridians' turn from the top down to the apex at `h_star`: `asin(rho / d)`, a quarter
/// turn exactly for a horn (`h_star` 0).
fn dip(rho: f64, d: f64, h_star: f64) -> f64 {
    if h_star > 0.0 {
        fmath::asin((rho / d).min(1.0))
    } else {
        core::f64::consts::FRAC_PI_2
    }
}

/// The dimple's skin down to its apex: the circle of radius `d` about the rim's point
/// `ring.centre + rho e_r` in the meridian plane, from the top (`d a` over that point) turned
/// by `dip` towards the axis (along `-e_r`), revolved about the axis through `ring.centre`
/// along `a`. The arc's end is the apex, on the axis: the revolution's pole
/// ([`scx_surface::Revolution::poles`]). `None` where it is not made.
fn skin_to_apex(ring: &Ring, dip: f64) -> Option<Surface> {
    let (a, e_r) = (ring.a, ring.e_r);
    let frame = Frame::new(ring.centre + e_r * ring.rho, e_r.cross(a), a)?;
    let circle = Circle::new(frame, Length::from_mm(ring.d), Sense::Forward).ok()?;
    let range = Extent1d::new(0.0, dip)?;
    let rev = Revolution::new(&Curve::Circle(circle), range, ring.centre, a).ok()?;
    Some(Surface::Procedural(Arc::new(Procedural::new(rev).ok()?)))
}

/// The dimple down to its apex at `h_star` over the rim (`0` for a horn, `d == rho`), as the
/// pin's: the top's circle, a seam meridian turned down to the apex (`asin(rho / d)`, a quarter
/// turn for a horn), and one apple face closed there by a collapsed edge.
/// Its surface is [`skin_to_apex`]'s, whose generator ends at the apex, so
/// [`scx_surface::Revolution::poles`] reads the apex as its pole (row PF4825).
fn pointed(
    draft: &mut Draft,
    ring: &Ring,
    h_star: f64,
    faces: &Faces<'_>,
    doc: Document,
) -> Option<()> {
    let (a, e_r, rho, d) = (ring.a, ring.e_r, ring.rho, ring.d);
    let (_, _, top_front_out) = faces.top;
    let (surface, sides, torus_front_out) = faces.apple;
    let dip = dip(rho, d, h_star);
    let start = ring.at(e_r, 0.0);
    let vc = draft.add_vertex(VertexRecord::new(start)).ok()?;
    let vb = draft
        .add_vertex(VertexRecord::new(ring.centre + a * h_star.max(0.0)))
        .ok()?;
    let circle = circle_edge(draft, ring.centre + a * d, a, rho, start, vc)?;
    hole_in_top(
        draft,
        faces,
        vec![(circle, outward(Sense::Reversed, top_front_out))],
        doc,
    )?;
    let seam = arc_edge(
        draft,
        ring.centre + e_r * rho,
        e_r.cross(a),
        d,
        (start, vc),
        vb,
        dip,
    )?;
    let pole = draft
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [vb, vb]))
        .ok()?;
    // the circle the other way to the top's (read outward), down the seam, round the pole, up
    let uses = vec![
        (circle, outward(Sense::Forward, torus_front_out)),
        (seam, Sense::Forward),
        (pole, Sense::Forward),
        (seam, Sense::Reversed),
    ];
    let loops = draft.exact_loops(surface, &[uses], &doc).ok()?;
    draft
        .add_face(FaceRecord::new(surface.clone(), sides, loops))
        .ok()?;
    Some(())
}

/// The dimple down to a floor raised to `u` above the apex: the top's circle, a seam meridian
/// down to the floor's circle of radius `rho - sqrt(d^2 - u^2)`, the apple's band between the
/// two circles and the floor's disc.
fn floored(draft: &mut Draft, ring: &Ring, u: f64, faces: &Faces<'_>, doc: Document) -> Option<()> {
    let (a, e_r, rho, d) = (ring.a, ring.e_r, ring.rho, ring.d);
    let (_, _, top_front_out) = faces.top;
    let (surface, sides, torus_front_out) = faces.apple;
    let start = ring.at(e_r, 0.0);
    // `d sin v_f = u` past the top: turned `acos(u / d)`
    let turn = fmath::acos((u / d).min(1.0));
    let lowest = ring.at(e_r, turn);
    let vc = draft.add_vertex(VertexRecord::new(start)).ok()?;
    let vb = draft.add_vertex(VertexRecord::new(lowest)).ok()?;
    let circle = circle_edge(draft, ring.centre + a * d, a, rho, start, vc)?;
    hole_in_top(
        draft,
        faces,
        vec![(circle, outward(Sense::Reversed, top_front_out))],
        doc,
    )?;
    let seam = arc_edge(
        draft,
        ring.centre + e_r * rho,
        e_r.cross(a),
        d,
        (start, vc),
        vb,
        turn,
    )?;
    let r_f = rho - (d * d - u * u).max(0.0).sqrt();
    let low = ring.centre + a * u;
    let bottom = circle_edge(draft, low, a, r_f, lowest, vb)?;
    // the floor's disc, its natural normal `a` outward
    let floor_surface = Surface::Plane(Plane::new(Frame::new(low, a, e_r)?));
    let floor_loops = draft
        .exact_loops(&floor_surface, &[vec![(bottom, Sense::Forward)]], &doc)
        .ok()?;
    draft
        .add_face(FaceRecord::new(floor_surface, faces.floor, floor_loops))
        .ok()?;
    // the band: the top's circle the other way to the top's (read outward), down the seam,
    // back round the floor's circle, up the seam
    let uses = vec![
        (circle, outward(Sense::Forward, torus_front_out)),
        (seam, Sense::Forward),
        (bottom, outward(Sense::Reversed, torus_front_out)),
        (seam, Sense::Reversed),
    ];
    let loops = draft.exact_loops(surface, &[uses], &doc).ok()?;
    draft
        .add_face(FaceRecord::new(surface.clone(), sides, loops))
        .ok()?;
    Some(())
}

/// `o` (the outset of the filled body) with each of `holes`' rims' dimples cut out of the
/// moved plane over it (module notes); `None` where the moved plane is not found or the body
/// does not finish.
pub(crate) fn dimpled(
    o: &Brep,
    holes: &[Hole],
    d: f64,
    doc: Document,
    stop: &Stop,
) -> Option<(Brep, Changes)> {
    // the moved planes, read on the finished outset before the edit
    let mut tops = Vec::new();
    for hole in holes {
        for rim in &hole.rims {
            tops.push(moved_top(o, rim, d, stop)?);
        }
    }
    let mut draft = o.edit();
    let mut tops = tops.into_iter();
    for hole in holes {
        let rho = hole.rho;
        let h_star = apex_height(rho, d);
        for rim in &hole.rims {
            let top = tops.next()?;
            let a = rim.out;
            let e_r = radial(rim.at, rim.centre, a)?;
            let rim_point = rim.centre + e_r * rho;
            // the floor's height once moved, where it is above the apex
            let floor_at = (rim.floored)
                .then_some(d - rim.depth)
                .filter(|&u| u > h_star);
            // the top's sides and which way its front faces
            let (top_surface, top_sides, top_front_out) = {
                let face = draft.face(top)?;
                let Surface::Plane(p) = face.surface() else {
                    return None;
                };
                let front_out = p.frame().z().as_vec().dot(a) > 0.0;
                (face.surface().clone(), face.record().sides, front_out)
            };
            let (outside, inside) = if top_front_out {
                (top_sides[0], top_sides[1])
            } else {
                (top_sides[1], top_sides[0])
            };
            let ring = Ring {
                centre: rim.centre,
                a,
                e_r,
                rho,
                d,
            };
            // the skin: the apple of the spindle torus about the axis, its tube the circle of
            // radius d about the rim; down to a raised floor the spindle part itself, down to
            // the apex the revolution of the tube's arc from the top to the apex alone, whose
            // generator ends on the axis there, so the apex is its pole (row PF4825: the
            // spindle part's generator runs on past it, and a seamed loop through a point that
            // is no pole winds); then its natural normal against the outward one (away from
            // the tube's centre, into the dimple) half way down to the apex
            let surface = match floor_at {
                Some(_) => {
                    let frame = Frame::new(rim.centre, a, e_r)?;
                    let part = SpindlePart::new(
                        &frame,
                        Length::from_mm(rho),
                        Length::from_mm(d),
                        TorusPart::Apple,
                    )
                    .ok()?;
                    Surface::Procedural(Arc::new(part.surface().clone()))
                }
                None => skin_to_apex(&ring, dip(rho, d, h_star))?,
            };
            let half = 0.5 * fmath::asin((rho / d).min(1.0));
            let probe = rim_point + e_r * (-d * fmath::sin(half)) + a * (d * fmath::cos(half));
            let uv = surface
                .invert(probe, None, None, &mut Budget::unlimited(), stop)
                .ok()?
                .foot()
                .at;
            let n = surface.normal(uv, [Approach::Above; 2])?.as_vec();
            let torus_front_out = n.dot(probe - rim_point) > 0.0;
            let sides = if torus_front_out {
                [outside, inside]
            } else {
                [inside, outside]
            };
            let faces = Faces {
                top: (top, &top_surface, top_front_out),
                apple: (&surface, sides, torus_front_out),
                floor: [outside, inside],
            };
            match floor_at {
                Some(u) => floored(&mut draft, &ring, u, &faces, doc)?,
                None => pointed(&mut draft, &ring, h_star, &faces, doc)?,
            }
        }
    }
    draft.finish(&doc).ok()
}
