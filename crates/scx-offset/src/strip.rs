// Written for solidcorex. Apache-2.0.
//! Plane strips an inward shell eliminates: the pin's `offset_executive::eliminated_strip`
//! (row PF1869), decided up front from three planes.
//!
//! A plane face P of one loop of four edges, each shared with one other face, has two opposite
//! edges (its rails) on plane faces N1 and N2, both convex, the three planes parallel to one
//! direction: a chamfer between N1 and N2. Inset by d, P' is bounded by the lines P' ∩ N1' and
//! P' ∩ N2', which move towards each other at a constant rate; past the distance where they
//! meet no point of P' lies between them and P' is empty (the edge event of the straight
//! skeleton: Aichholzer et al. 1995; Barequet et al. 2008). N1' and N2' then meet directly, as
//! they would had the edge between N1 and N2 never been chamfered.
//!
//! With unit outward normals n = a n1 + b n2, P is a chamfer of the wedge of N1 and N2 only
//! where a > 0 and b > 0. The ridge N1' ∩ N2' stands
//! `h(d) = a n1 · (o1 - o) + b n2 · (o2 - o) - d (a + b - 1)` outside P' (o, o1, o2 points of
//! P, N1, N2), the same all along the ridge; the strip is eliminated where h(d) is at most the
//! body's tolerance. The rails are convex where each lies inside the other neighbour's
//! material half-space. N1 and N2 must not be parallel within the tangency angle (a rib's
//! top: the walls meet across the rib, not this event).
//!
//! The strip then joins the shell's dropped faces ([`crate::drop`]): the cavity is the offset
//! of the body with the strip deleted, N1 and N2 extended to meet. The pin mates the rails'
//! offsets across the strip in its executive; deleting the face before the offset is the same
//! body.
//!
//! **Sectors of a band** (the pin's #32038, solidcraft#31609; row `PF4092`). Where the chamfer
//! between a side and a bottom runs on round a rounded corner, the corner's piece is a sector
//! of a cone: one loop of four edges, two opposite arcs on N1 (the corner's cylinder) and N2
//! (the bottom), two ends on the plane strips beside it. A plane square to an axis, a cylinder
//! and a cone about it are the revolutions of lines of the half-plane (r, z) through the axis
//! (r the distance from it, z the height along it), and inset by d each is the revolution of
//! its line moved d in that half-plane while the line's part in question stays at r > 0. The
//! sector's section is a strip's, so the same test on the three meridian lines decides it
//! ([`closed_section`]): both arcs convex and the ridge of N1' and N2' on the sector's inset or
//! inside it. Where that ridge still stands off the axis the sector is eliminated as a strip is
//! (N1' and N2' meet across it). Where it has passed the axis and N1 or N2 is a cylinder, that
//! cylinder has no inset either (a wall of the corner's radius or more, [`crate::drop`]): the
//! sector is eliminated with it and the planes beside the cylinder meet in a sharp corner. A
//! cone past the axis goes on above its new apex, and its sector is kept.
//!
//! **Beside a sphere** (the pin's #32485, solidcraft#32442; row `PF4329`). A sphere centred on
//! the axis is the revolution of a circle, which the inset moves by `d`; a neighbour may be one
//! ([`band_axis`]: the axis then runs through its centre along the plane's normal, or through
//! two spheres' centres). The ridge is then one of two crossings of a line and a circle (or of
//! two circles), followed from the unchamfered ridge to the inset ([`curved`]): a ball
//! pocket's rim chamfer that ends on a side the ball breaks through is eliminated as the plane
//! strips' sectors are.
//!
//! **Whole bands** (the pin's `band`, solidcraft#29963; row `PF5724`). A band round a rim (two
//! circles, no ends: a chamfer or cone between a cylinder and a plane, every edge but its seams
//! on one of two neighbours) is eliminated by the same section test, where the neighbours'
//! ridge stays off the axis ([`band`]). Its inset may still stand a hair wide when the ridge is
//! within the tolerance of it: the neighbours' insets then meet each at its own place, as the
//! pin's do, and no face of the cavity moves to close the hair (row `PF5724`, #32419's chamfered
//! cylinder at the wall that leaves its inner chamfer 5e-6 wide). Two bands found beside each
//! other are left to the offset, as the pin leaves them.
//!
//! **Strips of a ball** (the pin's #34118, solidcraft#34026; row `PF7214`): what a ball leaves of
//! a corner of planes, eliminated once the corner's inset ridge is in the inset ball ([`ball`]).
//!
//! **Short walls** (the pin's #37233, solidcraft#37004; row `PF7861`): a wall between a pocket's
//! corner and a hole it runs into, one corner reentrant and the other convex ([`short`]). Two of
//! them beside each other between parallel walls do not both go ([`last_between_parallels`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_local::TANGENT_ANGLE;
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use scx_surface::Surface;

use crate::closes::Meridian;
use crate::error::OffsetError;
use crate::extinct::{Halfspace, one_sided, plane_of};

mod ball;
mod curved;
pub(crate) mod opening;
pub(crate) mod short;

use curved::{MeridianCurve, closed_curved_section};

/// The pin's `gamma(64)` (Higham's `γ_n = n u / (1 - n u)`): the bound on the triple product of
/// three unit normals parallel to one direction, rounding only.
fn gamma_64() -> f64 {
    let nu = 64.0 * f64::EPSILON / 2.0;
    nu / (1.0 - nu)
}

/// The faces of `asks` that are plane strips or sectors of a band eliminated by their inward
/// offset (module docs), and the cylinders beside the sectors that go with them
/// ([`Eliminated::WithItsCylinder`]).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], from a ball's strip
/// ([`ball::eliminated`]) and from the question whether the offset takes such faces out itself.
pub(crate) fn eliminated(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<(BTreeSet<FaceId>, BTreeSet<FaceId>), OffsetError> {
    let mut budget = cx.budget();
    let found = found(body, asks, &mut budget, cx.stop);
    cx.scratch.note_unreported(budget.used());
    found
}

/// [`eliminated`] on `budget`.
fn found(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BTreeSet<FaceId>, BTreeSet<FaceId>), OffsetError> {
    // the pin's `b.tolerance()`, its zone
    let tol = body.resolution().zone().mm();
    let asked: BTreeSet<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut faces = BTreeSet::new();
    let mut cylinders = BTreeSet::new();
    let mut bands: Vec<(FaceId, [FaceId; 2])> = Vec::new();
    let mut mated = BTreeMap::new();
    for &(f, along) in asks.iter().filter(|&&(_, along)| along.mm() < 0.0) {
        match rails(body, f, -along.mm(), tol, &asked) {
            Some(Eliminated::Mated(beside)) => {
                mated.insert(f, (beside, -along.mm()));
            }
            Some(Eliminated::WithItsCylinder(c)) => {
                faces.insert(f);
                cylinders.insert(c);
            }
            None => {
                if ball::eliminated(body, f, -along.mm(), tol, &asked, (budget, stop))? {
                    faces.insert(f);
                } else if let Some(beside) = band(body, f, -along.mm(), tol, &asked) {
                    bands.push((f, beside));
                }
            }
        }
    }
    if !mated.is_empty() {
        left_to_the_offset(body, asks, &mut mated, budget, stop)?;
    }
    faces.extend(mated.keys());
    for f in last_between_parallels(body, &mated, tol, &asked) {
        faces.remove(&f);
    }
    // Two bands that close beside each other are not decided here (the pin's
    // `eliminate_closed_bands`): each is offset as any other face.
    for &(f, beside) in &bands {
        if !beside.iter().any(|n| bands.iter().any(|&(g, _)| g == *n)) {
            faces.insert(f);
        }
    }
    Ok((faces, cylinders))
}

/// Takes out of `mated`, faces with the two each closes between, those that the offset of `asks` is to take out
/// itself. Where a strip between a corner that stands in and one that stands out closes on the way of a body of
/// planes ([`crate::planar::strips_close`], #2899), a neighbour may close before the face does, and the face goes on
/// beside the next one: such a face stays, and with it each that closes beside one that stays, whose gap would
/// be closed over it.
///
/// perf: one raw offset more for a body of planes with such a face.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn left_to_the_offset(
    body: &Brep,
    asks: &[(FaceId, Length)],
    mated: &mut BTreeMap<FaceId, ([FaceId; 2], f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let Some(closing) = crate::planar::strips_close(body, asks, budget, stop)? else {
        return Ok(());
    };
    if !closing.told {
        return Ok(());
    }
    crate::planar::spend(budget, stop, mated.len())?;
    let by: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, along)| (f, along.mm())).collect();
    let mut next_to: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut stay = Vec::new();
    for (&f, &(beside, _)) in mated.iter() {
        for n in beside {
            next_to.entry(n).or_default().push(f);
        }
        if !closing.outlived(f, beside) && !beside.iter().any(|n| both_go(body, f, *n, mated, &by))
        {
            stay.push(f);
        }
    }
    while let Some(f) = stay.pop() {
        crate::planar::spend(budget, stop, 1)?;
        if mated.remove(&f).is_some() {
            // each list is read once, as its face goes once
            stay.extend(next_to.remove(&f).unwrap_or_default());
        }
    }
    Ok(())
}

/// Whether `f` and `g`, two faces beside each other that both close, are gone together when the move is done: the
/// corner that each makes with its other neighbour then lies behind the two walls at the other one's corner, so nothing
/// of either is seen and those two neighbours meet. Each was read with the other in place, and the one that closes last
/// may come out again beside the next wall; here it doesn't. Only for planes that stand on one way.
fn both_go(
    body: &Brep,
    f: FaceId,
    g: FaceId,
    mated: &BTreeMap<FaceId, ([FaceId; 2], f64)>,
    by: &BTreeMap<FaceId, f64>,
) -> bool {
    let beyond = |f: FaceId, g: FaceId| {
        let (&([a, b], _), true) = (mated.get(&f)?, f != g) else {
            return None;
        };
        if b == g {
            Some(a)
        } else {
            (a == g).then_some(b)
        }
    };
    let moved = |f: FaceId| {
        let p = plane_of(body, f)?;
        let along = by.get(&f).copied().unwrap_or(0.0);
        Some((p.origin + p.outward * along, p.outward))
    };
    let gone = || {
        let (a, c) = (beyond(f, g)?, beyond(g, f)?);
        let [a, f, g, c] = [moved(a)?, moved(f)?, moved(g)?, moved(c)?];
        let way = f.1.cross(g.1).normalized()?.as_vec();
        let tol = body.resolution().zone().mm();
        let level = (f.0, way);
        let upright = [a, c].iter().all(|p| p.1.dot(way).abs() <= EFF_ZERO_RAD);
        let hidden = |corner: [(Point3, Vec3); 2], walls: [(Point3, Vec3); 2]| {
            let at = crate::features::planes_meet([corner[0], corner[1], level])?;
            Some(walls.iter().all(|w| (at - w.0).dot(w.1) > tol))
        };
        Some(upright && hidden([a, f], [g, c])? && hidden([g, c], [a, f])?)
    };
    gone() == Some(true)
}

/// Steps of the bisection for the distance a strip closes at: as many as halve an interval of
/// doubles down to its rounding.
const CLOSING_STEPS: usize = 60;

/// Of each two strips of `mated` beside each other (each with its rails' other faces and its
/// distance) between two parallel planes, the one that closes last. Each was read with the other
/// in place; but once one is gone the other spans what is between those planes, and it closes only
/// where they do. So it stays: until then its inset is a wall of the hollow, and past that, where
/// two planes that face apart have crossed, there is no hollow between them for the offset to
/// keep.
///
/// Two that close at one distance close with their planes. Where the planes are one from the start
/// (a ridge's flanks on a flat side) both go. Else the planes face apart and have crossed, and
/// both stay for the offset to trim. So no choice hangs on a face's number.
///
/// A longer run may lose any of its walls first; that is not decided here, and all its strips go
/// as each was read.
///
/// The pin takes both out, is refused, and makes the shell again with every such wall left in
/// (`shell_brep_simple_reporting`, #38105, row `PF8061`); here it is decided before.
fn last_between_parallels(
    body: &Brep,
    mated: &BTreeMap<FaceId, ([FaceId; 2], f64)>,
    tol: f64,
    moved: &BTreeSet<FaceId>,
) -> Vec<FaceId> {
    let parallel = scx_num::fmath::sin(TANGENT_ANGLE);
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for (&f, &(beside, _)) in mated {
        if !seen.insert(f) {
            continue;
        }
        let mut run = vec![f];
        let ends = beside.map(|mut at| {
            let mut from = f;
            while let Some(&([a, b], _)) = mated.get(&at) {
                if (a != from && b != from) || !seen.insert(at) {
                    break;
                }
                run.push(at);
                (from, at) = (at, if a == from { b } else { a });
            }
            at
        });
        let [Some(a), Some(b)] = ends.map(|e| plane_of(body, e)) else {
            continue;
        };
        let &[g, h] = run.as_slice() else {
            continue;
        };
        let one_way = a.outward.dot(b.outward) > 0.0;
        if a.outward.cross(b.outward).length() > parallel
            || (one_way && (b.origin - a.origin).dot(a.outward).abs() <= tol)
        {
            continue;
        }
        // perf: a bisection of the section test, only for two strips between parallel planes
        let closing = |g: FaceId| {
            let (mut open, mut shut) = (0.0, mated.get(&g).map_or(0.0, |m| m.1));
            for _ in 0..CLOSING_STEPS {
                let d = f64::midpoint(open, shut);
                if rails(body, g, d, tol, moved).is_some() {
                    shut = d;
                } else {
                    open = d;
                }
            }
            shut
        };
        let (first, second) = (closing(g), closing(h));
        if first >= second - tol {
            out.push(g);
        }
        if second >= first - tol {
            out.push(h);
        }
    }
    out
}

/// The two neighbours of face `p` where it is a whole band of revolution (every edge but its
/// seams shared with one other face, two faces in all, both in `moved`) whose inset by `d` is
/// empty between theirs with their ridge off the axis (module docs, "Sectors of a band": the
/// same section test, [`closed_section`]); `None` for any other face. The pin's
/// `eliminated_strip::band` (solidcraft#29963): a rim's chamfer the wall leaves no wider than
/// the tolerance goes, and its neighbours' insets meet where they cross.
fn band(body: &Brep, p: FaceId, d: f64, tol: f64, moved: &BTreeSet<FaceId>) -> Option<[FaceId; 2]> {
    if !one_sided(body, p) {
        return None;
    }
    let face = body.face(p)?;
    let mut beside: Vec<FaceId> = Vec::new();
    for u in face.uses() {
        let fins: Vec<FaceId> = u.edge().fins().map(|n| n.face).collect();
        // a seam: the face meets only itself across it
        if fins.iter().all(|&f| f == p) {
            continue;
        }
        let (&[a, b], 2) = (fins.as_slice(), fins.len()) else {
            return None;
        };
        let other = match (a == p, b == p) {
            (true, false) => b,
            (false, true) => a,
            _ => return None,
        };
        if !beside.contains(&other) {
            beside.push(other);
        }
    }
    let &[f1, f2] = beside.as_slice() else {
        return None;
    };
    if !moved.contains(&f1) || !moved.contains(&f2) {
        return None;
    }
    // the neighbours' circle after the inset lies off the axis too: the ridge moves on a
    // line, so it does all the way
    let ridge = closed_section(body, [p, f1, f2], d, tol)?;
    (ridge > tol).then_some([f1, f2])
}

/// The face beyond edge `e` of face `p`: its one other fin's face.
fn neighbour(body: &Brep, p: FaceId, e: EdgeId) -> Option<FaceId> {
    let edge = body.edge(e)?;
    if edge.fins().len() != 2 {
        return None;
    }
    let mut other = edge.fins().map(|n| n.face).filter(|&f| f != p);
    let f = other.next()?;
    other.next().is_none().then_some(f)
}

/// What an inward offset makes of a face ([`rails`]) that is empty between its rails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Eliminated {
    /// These neighbours' offsets meet across it, if neither closes before it does.
    Mated([FaceId; 2]),
    /// A sector beside a cylinder (this face) as thin as the wall, which has no inset either:
    /// the corner is the cylinder's other neighbours' (module docs, "Sectors of a band").
    WithItsCylinder(FaceId),
}

/// Whether face `p`, a plane strip or a sector of a band of revolution, is empty between two
/// opposite rails once inset by `d` (module docs), and how; `None` for any other face. `moved`
/// are the faces the offset moves (a neighbour left in place is no rail).
fn rails(body: &Brep, p: FaceId, d: f64, tol: f64, moved: &BTreeSet<FaceId>) -> Option<Eliminated> {
    if !one_sided(body, p) {
        return None;
    }
    let face = body.face(p)?;
    let mut loops = face.loops();
    let lp = loops.next()?;
    if loops.next().is_some() {
        return None;
    }
    let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
    let [e0, e1, e2, e3] = edges.as_slice() else {
        return None;
    };
    if edges.iter().any(|&e| neighbour(body, p, e).is_none()) {
        return None;
    }
    let parallel = scx_num::fmath::sin(TANGENT_ANGLE);
    for (ea, eb) in [(*e0, *e2), (*e1, *e3)] {
        let (Some(f1), Some(f2)) = (neighbour(body, p, ea), neighbour(body, p, eb)) else {
            continue;
        };
        if ea == eb || f1 == f2 || !moved.contains(&f1) || !moved.contains(&f2) {
            continue;
        }
        if short::closes(body, p, [ea, eb], d, tol, parallel) {
            return Some(Eliminated::Mated([f1, f2]));
        }
        let (Some(strip), Some(n1), Some(n2)) =
            (plane_of(body, p), plane_of(body, f1), plane_of(body, f2))
        else {
            let Some(ridge) = closed_section(body, [p, f1, f2], d, tol) else {
                continue;
            };
            if ridge > tol {
                return Some(Eliminated::Mated([f1, f2]));
            }
            // past the axis only a cylinder is gone; a cone goes on above its new apex
            if let Some(&c) = [f1, f2].iter().find(|&&f| is_cylinder(body, f)) {
                return Some(Eliminated::WithItsCylinder(c));
            }
            continue;
        };
        let across = n1.outward.cross(n2.outward);
        if strip.outward.dot(across).abs() > gamma_64() || across.length() <= parallel {
            continue;
        }
        // the rails are no tangent sectors: the strip is not tangent to either neighbour
        if strip.outward.cross(n1.outward).length() <= parallel
            || strip.outward.cross(n2.outward).length() <= parallel
        {
            continue;
        }
        let (Some(rail_1), Some(rail_2), Some(ridge)) = (
            rail_from(strip, n1, n2),
            rail_from(strip, n2, n1),
            ridge_outside(strip, n1, n2, d),
        ) else {
            continue;
        };
        if rail_1 < -tol && rail_2 < -tol && ridge <= tol {
            return Some(Eliminated::Mated([f1, f2]));
        }
    }
    None
}

/// Whether face `f` lies on a cylinder.
fn is_cylinder(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|face| matches!(face.surface(), Surface::Cylinder(_)))
}

/// The line of face `f`'s meridian about the axis through `origin` along the unit `axis`, as a
/// [`Halfspace`] of the half-plane (x the distance from the axis, z the height along it, y
/// zero) with its normal out of the material; `None` for a face that is no plane, cylinder or
/// cone about that axis ([`Meridian`]), or whose surface at the middle of its uv box is not on
/// that line within `tol` (a cone's other nappe) or has no normal there. The pin's
/// `eliminated_strip::meridian_plane`.
fn meridian_plane(
    body: &Brep,
    f: FaceId,
    origin: Point3,
    axis: Vec3,
    tol: f64,
) -> Option<Halfspace> {
    let face = body.face(f)?;
    let surface = face.surface();
    let line = Meridian::of(surface, origin, axis, tol)?;
    let uv = face.uv_box()?.mid();
    let at = surface.point(uv);
    let normal = scx_bodyq::outward_normal(body, f, uv).ok()??;
    let from = at - origin;
    let height = from.dot(axis);
    let radial = from - axis * height;
    let r = radial.length();
    // off the line by no more than the tolerance; a plane's point may lie on the axis
    let off = (line.n.0 * r + line.n.1 * height - line.c).abs();
    if off.is_nan() || off > tol {
        return None;
    }
    let away = if r > 0.0 { normal.dot(radial) / r } else { 0.0 };
    let out = line.n.0 * away + line.n.1 * normal.dot(axis);
    if out.is_nan() || out == 0.0 {
        return None;
    }
    let sign = out.signum();
    Some(Halfspace {
        origin: Point3::new(line.n.0 * line.c, 0.0, line.n.1 * line.c),
        outward: Vec3::new(sign * line.n.0, 0.0, sign * line.n.1),
    })
}

/// The distance from the axis of the point where the insets by `d` of the meridian lines `a`
/// and `b` ([`meridian_plane`]) cross; `None` where they are parallel or it is not finite. The
/// pin's `eliminated_strip::crossing_radius`.
fn crossing_radius(a: Halfspace, b: Halfspace, d: f64) -> Option<f64> {
    let det = a.outward.x * b.outward.z - a.outward.z * b.outward.x;
    let ca = a.outward.dot(a.origin - Point3::ORIGIN) - d;
    let cb = b.outward.dot(b.origin - Point3::ORIGIN) - d;
    let r = (ca * b.outward.z - cb * a.outward.z) / det;
    r.is_finite().then_some(r)
}

/// The axis of the band `faces[0]` between `faces[1]` and `faces[2]`: the first cylinder's or
/// cone's of the three; else, beside a plane and a sphere, the line through the sphere's centre
/// along the plane's normal; else, beside two spheres, the line through their centres (`None`
/// where these are within `tol`). Whether the faces are coaxial about it is for their
/// meridians to say ([`meridian_curve`]). The pin's `local_operation::band_axis` (#32485); its
/// surface of revolution has no counterpart among scx's surfaces.
fn band_axis(body: &Brep, faces: [FaceId; 3], tol: f64) -> Option<(Point3, Vec3)> {
    let surfaces: Vec<&Surface> = faces
        .iter()
        .map(|&f| body.face(f).map(scx_brep::Face::surface))
        .collect::<Option<_>>()?;
    let turned = surfaces.iter().find_map(|s| match s {
        Surface::Cylinder(c) => Some((c.frame().origin(), *c.frame().z())),
        Surface::Cone(c) => Some((c.frame().origin(), *c.frame().z())),
        _ => None,
    });
    if turned.is_some() {
        return turned;
    }
    match (surfaces.get(1)?, surfaces.get(2)?) {
        (Surface::Plane(p), Surface::Sphere(s)) | (Surface::Sphere(s), Surface::Plane(p)) => {
            Some((s.frame().origin(), *p.frame().z()))
        }
        (Surface::Sphere(a), Surface::Sphere(b)) => {
            let apart = b.frame().origin() - a.frame().origin();
            let length = apart.length();
            (length > tol && length.is_finite())
                .then(|| (a.frame().origin(), apart * (1.0 / length)))
        }
        _ => None,
    }
}

/// Face `f`'s meridian about the axis through `origin` along the unit `axis`: its line
/// ([`meridian_plane`]), or the circle of a sphere centred on the axis within `tol` whose
/// face's point at the middle of its uv box is on it within `tol`, its sense from the face's
/// normal out of the material there (`None` where that normal is within 60 degrees of
/// tangent to the sphere, which a face of it never is). The pin's
/// `eliminated_strip::meridian_curve`.
fn meridian_curve(
    body: &Brep,
    f: FaceId,
    origin: Point3,
    axis: Vec3,
    tol: f64,
) -> Option<MeridianCurve> {
    if let Some(line) = meridian_plane(body, f, origin, axis, tol) {
        return Some(MeridianCurve::Line(line));
    }
    let face = body.face(f)?;
    let Surface::Sphere(s) = face.surface() else {
        return None;
    };
    let (centre, radius) = (s.frame().origin(), s.radius().mm());
    let from_origin = centre - origin;
    let z_c = from_origin.dot(axis);
    let off_axis = (from_origin - axis * z_c).length();
    let near = off_axis <= tol && radius > tol && radius.is_finite();
    if !near {
        return None;
    }
    let uv = face.uv_box()?.mid();
    let from_centre = face.surface().point(uv) - centre;
    let dist = from_centre.length();
    let on = dist > tol && (dist - radius).abs() <= tol;
    if !on {
        return None;
    }
    let normal = scx_bodyq::outward_normal(body, f, uv).ok()??;
    let out = normal.dot(from_centre) / dist;
    let across = out.abs() > 0.5;
    if !across {
        return None;
    }
    Some(MeridianCurve::Circle {
        z_c,
        radius,
        outward: out.signum(),
    })
}

/// The `(r, z)` meridian coordinates of a vertex of an edge face `p` shares with `other`
/// (every edge of the body has two). The pin's `eliminated_strip::rail_meridian_point`.
fn rail_meridian_point(
    body: &Brep,
    p: FaceId,
    other: FaceId,
    origin: Point3,
    axis: Vec3,
) -> Option<(f64, f64)> {
    let face = body.face(p)?;
    face.loops().flat_map(scx_brep::Loop::uses).find_map(|u| {
        let edge = u.edge();
        if !edge.fins().any(|n| n.face == other) {
            return None;
        }
        let from = edge.start().point() - origin;
        let z = from.dot(axis);
        let r = (from - axis * z).length();
        (r.is_finite() && z.is_finite()).then_some((r, z))
    })
}

/// Where the first of `faces` is a surface of revolution between the other two, all three
/// planes, cylinders, cones or (the neighbours) spheres about one axis, the first a plane,
/// cylinder or cone, and its inset by `d` is empty between theirs (module docs, "Sectors of a
/// band", and [`curved`] beside a sphere): the distance from the axis of the ridge of the
/// neighbours' insets, zero or less where it has passed the axis. `None` for any other faces.
/// The pin's `eliminated_strip::closed_section`.
fn closed_section(body: &Brep, faces: [FaceId; 3], d: f64, tol: f64) -> Option<f64> {
    let [p, f1, f2] = faces;
    let (origin, axis) = band_axis(body, faces, tol)?;
    let (Some(strip), Some(c1), Some(c2)) = (
        meridian_plane(body, p, origin, axis, tol),
        meridian_curve(body, f1, origin, axis, tol),
        meridian_curve(body, f2, origin, axis, tol),
    ) else {
        return None;
    };
    let parallel = scx_num::fmath::sin(TANGENT_ANGLE);
    let (MeridianCurve::Line(n1), MeridianCurve::Line(n2)) = (c1, c2) else {
        let rails = [
            rail_meridian_point(body, p, f1, origin, axis)?,
            rail_meridian_point(body, p, f2, origin, axis)?,
        ];
        return closed_curved_section(strip, [c1, c2], rails, d, parallel, tol);
    };
    // N1' and N2' meet, and neither meets the face within the tangency angle
    if [(n1, n2), (strip, n1), (strip, n2)].iter().any(|(a, b)| {
        let sine = a.outward.cross(b.outward).length();
        sine.is_nan() || sine <= parallel
    }) {
        return None;
    }
    // the face's two circles, and the neighbours' ridge before the inset, lie off the axis
    let off_axis = [
        crossing_radius(strip, n1, 0.0),
        crossing_radius(strip, n2, 0.0),
        crossing_radius(n1, n2, 0.0),
    ]
    .iter()
    .all(|r| r.is_some_and(|r| r > tol));
    if !off_axis {
        return None;
    }
    let (rail_1, rail_2, ridge) = (
        rail_from(strip, n1, n2)?,
        rail_from(strip, n2, n1)?,
        ridge_outside(strip, n1, n2, d)?,
    );
    // both circles convex, and the neighbours' ridge on the face's inset or inside it
    if rail_1 < -tol && rail_2 < -tol && ridge <= tol {
        return crossing_radius(n1, n2, d);
    }
    None
}

/// A point of the line where planes `a` and `b` meet; `None` where they are parallel.
fn meet(a: Halfspace, b: Halfspace) -> Option<Point3> {
    let c = a.outward.dot(b.outward);
    let den = 1.0 - c * c;
    if den <= 0.0 {
        return None;
    }
    let ha = a.outward.dot(a.origin - Point3::ORIGIN);
    let hb = b.outward.dot(b.origin - Point3::ORIGIN);
    let ka = (ha - hb * c) / den;
    let kb = (hb - ha * c) / den;
    let v: Vec3 = a.outward * ka + b.outward * kb;
    let x = Point3::ORIGIN + v;
    [x.x, x.y, x.z].into_iter().all(f64::is_finite).then_some(x)
}

/// Where the rail of `p` on `near` stands from `far`: the signed distance of the line
/// P ∩ `near` from `far`'s plane, negative on its material side.
fn rail_from(p: Halfspace, near: Halfspace, far: Halfspace) -> Option<f64> {
    let x = meet(p, near)?;
    let h = far.outward.dot(x - far.origin);
    h.is_finite().then_some(h)
}

/// `h(d)` of the module docs: how far the ridge of the insets by `d` of `n1` and `n2` stands
/// outside the inset of `p`, negative on its material side. `None` where `n1` and `n2` are
/// parallel, where `p`'s normal is not strictly between theirs, or the value is not finite.
fn ridge_outside(p: Halfspace, n1: Halfspace, n2: Halfspace, d: f64) -> Option<f64> {
    let c = n1.outward.dot(n2.outward);
    let den = 1.0 - c * c;
    if den <= 0.0 {
        return None;
    }
    let (m1, m2) = (p.outward.dot(n1.outward), p.outward.dot(n2.outward));
    let a = (m1 - c * m2) / den;
    let b = (m2 - c * m1) / den;
    if a <= 0.0 || b <= 0.0 {
        return None;
    }
    let h = a * n1.outward.dot(n1.origin - p.origin) + b * n2.outward.dot(n2.origin - p.origin)
        - d * (a + b - 1.0);
    h.is_finite().then_some(h)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Halfspace, rail_from, ridge_outside};
    use scx_num::vector3d::{Point3, Vec3};

    fn hs(o: [f64; 3], n: [f64; 3]) -> Halfspace {
        Halfspace {
            origin: Point3::new(o[0], o[1], o[2]),
            outward: Vec3::new(n[0], n[1], n[2]),
        }
    }

    /// The pin's `a_chamfers_ridge_reaches_its_inset_where_the_strip_closes`: a 0.5 chamfer
    /// between the wall x = 0 and the top z = 0; each rail 0.5 inside the other face; the ridge
    /// 0.5 / √2 - d (√2 - 1) outside the inset chamfer.
    #[test]
    fn a_chamfers_ridge_reaches_its_inset_where_the_strip_closes() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let strip = hs([0.25, 3.0, -0.25], [-s, 0.0, s]);
        let wall = hs([0.0, 1.0, -4.0], [-1.0, 0.0, 0.0]);
        let top = hs([7.0, -2.0, 0.0], [0.0, 0.0, 1.0]);
        for (near, far) in [(wall, top), (top, wall)] {
            let got = rail_from(strip, near, far).unwrap();
            assert!((got + 0.5).abs() < 1e-14, "{got}");
        }
        let closes = 0.5 / (2.0 - std::f64::consts::SQRT_2);
        for d in [0.0, 0.5, closes, 1.0, 2.0] {
            let want = 0.5 * s - d * (std::f64::consts::SQRT_2 - 1.0);
            for (n1, n2) in [(wall, top), (top, wall)] {
                let got = ridge_outside(strip, n1, n2, d).unwrap();
                assert!((got - want).abs() < 1e-14, "{d}: {got} {want}");
            }
        }
    }

    /// The pin's `a_ridge_far_outside_a_strip_between_nearly_parallel_faces_is_measured_as_such`.
    #[test]
    fn a_ridge_far_outside_a_strip_between_nearly_parallel_faces_is_measured_as_such() {
        let (c, s) = (9999.0 / 10001.0, 200.0 / 10001.0);
        let strip = hs([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let left = hs([-1.0, 0.0, 0.0], [-c, 0.0, s]);
        let right = hs([1.0, 0.0, 0.0], [c, 0.0, s]);
        let tau = 1e-6;
        let d = (c - tau / 4.0) / (1.0 - s);
        let got = ridge_outside(strip, left, right, d).unwrap();
        let want = tau / (4.0 * s);
        assert!((got - want).abs() < 1e-12, "{got} {want}");
        assert!(got > 12.0 * tau);
        let closed = ridge_outside(strip, left, right, c / (1.0 - s)).unwrap();
        assert!(closed.abs() < 1e-12, "{closed}");
    }

    /// The pin's `a_base_between_flanks_leaning_together_is_no_strip_of_their_wedge`.
    #[test]
    fn a_base_between_flanks_leaning_together_is_no_strip_of_their_wedge() {
        let r = 181f64.sqrt();
        let base = hs([0.0, 0.0, 15.0], [0.0, -1.0, 0.0]);
        let left = hs([-10.0, 0.0, 0.0], [-10.0 / r, 9.0 / r, 0.0]);
        let right = hs([10.0, 0.0, 0.0], [10.0 / r, 9.0 / r, 0.0]);
        for d in [0.0, 1.5, 3.0, 50.0] {
            assert!(ridge_outside(base, left, right, d).is_none(), "{d}");
            assert!(ridge_outside(base, right, left, d).is_none(), "{d}");
        }
        let inside = rail_from(base, left, right).unwrap();
        assert!((inside + 200.0 / r).abs() < 1e-12, "{inside}");
    }
}
