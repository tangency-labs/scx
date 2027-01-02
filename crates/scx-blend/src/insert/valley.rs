// Written for solidcorex. Apache-2.0.
//! Row PF5338 (s4d): the ball's lune between a round's two pieces at a valley's change-over
//! ([`FaceEnd::Valley`], [`ValleyLune`]).
//!
//! The near piece ends on its section from the ball's foot `w` on the support that does not
//! fold to its foot `pa` on the folded one, and the far piece starts on its section from `w`
//! to `pb`. Between them the round is the ball's own sphere: the spherical triangle `w`,
//! `pa`, `pb`, its side from `pa` to `pb` the great arc in the plane through the centre and
//! the two feet. The insert makes:
//!
//! - the three vertices `w`, `pa` and `pb`, once per valley; the rails end there (the rail on
//!   the support that does not fold at `w`, the other at its piece's foot), so that support's
//!   loop turns at `w` from the near rail to the far one;
//! - each piece's section as its own edge, the end of its face;
//! - the arc from `pa` to `pb`, and the lune's face on the sphere, bounded by the two
//!   sections and the arc, its sides those of the near piece's face where their normals
//!   agree along its section;
//! - on the folded support, between the two pieces' rails: where the fold's line stands off
//!   the ball by more than the resolution (ruling a2, [`ValleyLune::off`]), the two lines
//!   from `pa` to the fold `k` and on to `pb` (the support's cut by the arc's plane, `k` on
//!   its knot line), and the sliver face on that plane between them and the arc; else the
//!   arc itself, shared by the lune and the support.

use std::sync::Arc;

use scx_brep::{EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin};
use scx_brep::{UseGeom, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::{LuneClip, LuneSide, ValleyLune};
use scx_surface::{Plane, Sphere, Surface, SurfaceError, pcurve_of};

use super::{ABOVE, Insert, InsertError, fit_loop, on_net, turn_outer};
use crate::{BlendFace, CapPiece, FaceEnd, GeomError, NextValley, Rib, ValleyCap};

/// A valley's lune as made ([`Insert::valley_vertex`]): the edge and station it is at, the
/// lune, its vertices (`w`, `pa`, `pb`), each piece's section (the near piece's, then the
/// far's), whether the near piece's face's normal agrees with the sphere's along its
/// section, and the arc from `pa` to `pb` with the fold's lines and vertex where there is a
/// sliver.
pub(super) struct ValleyMade {
    edge: EdgeId,
    t: f64,
    lune: ValleyLune,
    verts: [VertexId; 3],
    ribs: [Option<EdgeId>; 2],
    agrees: Option<bool>,
    arc: Option<EdgeId>,
    sliver: Option<Sliver>,
    /// Row PF5338 s4e3b: the cap that cuts the lune in part ([`CapPiece`]), and what it
    /// adds once made ([`Insert::valley_cap`]). The cut side's slot in `verts` holds the
    /// cap's cut `a` of that section, its foot being cut away.
    cap: Option<(Box<CapPiece>, Option<CapMade>)>,
    /// Row PF5338 s4e3c-3: the far piece's end where the cap cuts both sections.
    far: Option<FarMade>,
    /// D64 for a whole lune (row PF5338, E132, the drafted ellipse's wall knots): where no cap
    /// cuts it and its two sections stand within the resolution of each other over their
    /// whole width ([`shared_width`], t2 1218zzCV), the lune is no face. Its two feet are one
    /// vertex (`verts[1] == verts[2]`), the owner's foot: a Join's shape (t2 1218zzDO). The
    /// owner is the near piece (piece 0, the face ending on the valley at its end 1,
    /// [`owners`]), whichever piece first asks for the vertex; its section is the common
    /// section, its own rib, curve and interval unchanged ([`Insert::valley_rib`]), so its use
    /// of it is its own iso, exact by construction but for the rib's own record. The far
    /// piece ends on its own rib's iso along that edge, its gap to it searched over the
    /// sections' whole width and recorded on the use ([`Insert::shared_section`]); its rail's
    /// end is moved onto the owner's foot and covered there. The folded support's loop runs
    /// from one piece's rail to the other's through that vertex, with no arc.
    shared: Option<Point3>,
    /// The owner's section and its face's surface where [`Self::shared`] is set.
    owner: Option<(Rib, Surface)>,
}

/// Row PF5338 s4e3b (review-pf5338-capvalley-1218-response.md, construction step 3): what
/// a cap on a plane that cuts a lune in part adds (E10 and E7 on the folded block). The cap
/// keeps the apex `w`, the kept piece's section whole and its foot, and cuts the cap-side
/// piece's section at `a` and the base at `bc`; the fold `k` lies on the cap. Made: the
/// vertices `e0` (the kept rail's end on the cap), `bc` and `k` (the first and last at the
/// cap's vertex, so its spokes start there); the cap-side piece's rail (`e0` to `w`), its
/// section's sub-arc (`w` to `a`) and the cap's cut of its net (`e0` to `a`); the cap's arc
/// on the sphere (`a` to `bc`); the base kept (`bc` to the kept foot); and the sliver's
/// lines, on the cap (`bc` to `k`) and on the folded support (`k` to the kept foot).
struct CapMade {
    e0: VertexId,
    rail: EdgeId,
    section: EdgeId,
    cut: EdgeId,
    arc: EdgeId,
    /// The rail's use on its support, along the run.
    rail_use: EdgeUse,
    /// What lies past the cap's arc: the base and the sliver (E10, E7), or the far piece's
    /// cut section and cut (s4e3c-3, E134).
    rest: CapRest,
    /// Row PF5338 s4e3c-2 (item 2): the further valleys inside the same cap, toward it
    /// ([`crate::NextValley`], E134's end 1). Where there are any, `rail` runs between this
    /// lune's station and the first's, `cut` from the first's `b` to `a`, and `e0` is the
    /// last piece's rail's end on the cap.
    next: Vec<NextMade>,
}

/// Row PF5338 s4e3c-2 (item 2): one further valley inside a cap ([`crate::NextValley`]) as
/// made: its apex `w`, the section of the piece before it from `w` to `b` (where the cap's
/// plane cuts it), the cap's arc on its sphere from the piece past it's `a` to `b`, and
/// that piece's rail (from `w` toward the cap), section (`w` to its `a`) and cut (from the
/// next valley's `b`, or the rail's end on the cap, to its `a`), with the rail's use on its
/// support along the run. Item 3, D64's shared foot ([`crate::SharedFoot`]): `a` and `b`
/// are one vertex, `before` is the piece past's `section` (one edge, a use on each piece's
/// face) and there is no arc.
struct NextMade {
    w: VertexId,
    before: EdgeId,
    arc: Option<EdgeId>,
    rail: EdgeId,
    section: EdgeId,
    cut: EdgeId,
    rail_use: EdgeUse,
}

/// Past a clipped lune's cap arc ([`CapMade`]).
enum CapRest {
    /// The cap keeps the far piece's section whole (E10, E7): the fold `k`, the base kept
    /// (`bc` to the kept foot), the sliver's lines (on the cap, `bc` to `k`; on the folded
    /// support, `k` to the kept foot) and the line's use on the folded support.
    Sliver {
        k: VertexId,
        base: EdgeId,
        lines: [EdgeId; 2],
        line_use: EdgeUse,
    },
    /// Row PF5338 s4e3c-3: the cap cuts the far piece's section too ([`crate::FarCut`],
    /// E134 on F21): its section from `w` to `b` and the cap's cut of its net from `b` to
    /// its rail's end `e1` on the cap ([`FarMade`]); no base and no sliver.
    Far(FarMade),
}

/// Row PF5338 s4e3c-3: the far piece's end where the cap cuts both sections of a lune
/// ([`crate::FarCut`]): its rail's end on the cap `e1`, its section from `w` to `b` and the
/// cap's cut of its net from `b` to `e1`. Made with the far piece's rails and ribs
/// ([`Insert::far_made`]), before the cap's chain.
#[derive(Clone, Copy)]
struct FarMade {
    e1: VertexId,
    section: EdgeId,
    cut: EdgeId,
}

/// A further valley inside a cap as planned ([`Insert::far_cap`]): its `w`'s index among the
/// chain's points, its cap arc, and D64's shared foot's area bound (item 3).
type Span = (usize, Option<(Curve, Extent1d)>, Option<f64>);

/// An edge of a cap's chain as planned ([`Insert::far_cap`]): its curve and interval, the
/// section or cut it is (sampled), the station it is refused at, the two points it runs
/// between and whether that is its direction (a rail's).
type Planned = (Curve, Extent1d, Option<Rib>, f64, [usize; 2], bool);

/// The uses a cap beside a lune adds to a support along the run ([`Insert::valley_cap_use`]),
/// their end vertices along the run, and whether they come before the face's own.
type CapUses = (Vec<EdgeUse>, [VertexId; 2], bool);

/// The sliver between the arc and the folded support (ruling a2): the fold's vertex `k`,
/// the lines from `pa` to `k` and from `k` to `pb`, and the support they lie on.
struct Sliver {
    lines: [EdgeId; 2],
    support: FaceId,
}

/// A piece of a rail's support's new uses held until both pieces of a valley's round are
/// in ([`Insert::put_valley_uses`]): the support, the old edge's use it replaces, whether
/// the rails run against it, the uses (forward, along the run) and their end vertices.
pub(super) struct HeldUses {
    pub(super) support: FaceId,
    pub(super) old: EdgeId,
    pub(super) against: bool,
    pub(super) news: Vec<EdgeUse>,
    pub(super) ends: [VertexId; 2],
    /// The old edge's vertices at the run's ends, where a stretch of the pieces' uses
    /// beside them is spliced ([`Insert::splice_piece`]).
    pub(super) olds: [VertexId; 2],
}

/// The station and lune of face `f`'s end `k` where it is a valley's.
pub(super) fn valley_end(f: &BlendFace, k: usize) -> Option<(f64, ValleyLune)> {
    match f.ends().get(k)? {
        FaceEnd::Valley { t, lune, .. } => Some((*t, *lune)),
        _ => None,
    }
}

/// The cap that cuts the lune of face `f`'s end `k` in part, where it is a valley's
/// ([`CapPiece`]).
pub(super) fn valley_cap(f: &BlendFace, k: usize) -> Option<&CapPiece> {
    match f.ends().get(k)? {
        FaceEnd::Valley { cap: Some(c), .. } => Some(c),
        _ => None,
    }
}

/// t2 1218zz66: a face whose two ends each carry a cap inside a valley's lune (each its
/// station and the run's end the cap is at), refused by name at its end 1's: one cap is
/// built per face ([`Insert::valley_cap`]). `None` where at most one end is capped.
fn both_ends_capped(edge: EdgeId, capped: [Option<(f64, usize)>; 2]) -> Option<GeomError> {
    let [Some(_), Some((t, end))] = capped else {
        return None;
    };
    Some(GeomError::ValleyInCap {
        edge,
        t,
        end,
        cause: ValleyCap::Uninserted,
    })
}

/// The ball's sphere at a lune, its poles off the lune: its axis along the arc's chord,
/// its seam across from the lune.
fn lune_sphere(lune: &ValleyLune) -> Option<Surface> {
    let mid = (lune.other - lune.centre) + (lune.feet[0] - lune.centre);
    let chord = lune.feet[1] - lune.feet[0];
    let frame = Frame::new(lune.centre, chord, -mid)?;
    Sphere::new(frame, Length::from_mm(lune.radius), Sense::Forward)
        .ok()
        .map(Surface::Sphere)
}

/// D64 for a whole lune (t2 1218zzCV): whether `lune`, uncapped (`capped` false), is no
/// face: its two sections stand within `res` of each other over their whole width
/// ([`shared_width`]), not only at their feet.
pub(super) fn shared_lune(lune: &ValleyLune, capped: bool, res: f64) -> bool {
    !capped && shared_width(lune).is_some_and(|w| w <= res)
}

/// The widest two great arcs of `lune`'s sphere from its apex `w` ([`ValleyLune::other`]) to
/// its two feet stand apart, bounded in closed form: at polar angle `s` from `w` two arcs
/// at azimuths `phi` apart stand `2 r sin(s) sin(phi / 2)` apart, at most `sin(s)` = 1 where
/// the arcs reach a quarter turn (obtuse sections: wider than at their feet), else at their
/// longer end, and arcs of polar spans `sa`, `sb` read at one fraction of their spans stand
/// at most `r |sa - sb|` further apart. Widened by its own rounding. `None` where the points
/// give no arcs.
pub(super) fn shared_width(lune: &ValleyLune) -> Option<f64> {
    let unit = |p: Point3| {
        (p - lune.centre)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let (w, a, b) = (unit(lune.other)?, unit(lune.feet[0])?, unit(lune.feet[1])?);
    let polar = |x: Vec3| scx_num::fmath::atan2(w.cross(x).length(), w.dot(x));
    let (sa, sb) = (polar(a), polar(b));
    let (pa, pb) = (a - w * w.dot(a), b - w * w.dot(b));
    let phi = scx_num::fmath::atan2(pa.cross(pb).length(), pa.dot(pb));
    let top = sa.max(sb);
    let reach = if top >= core::f64::consts::FRAC_PI_2 {
        1.0
    } else {
        scx_num::fmath::sin(top)
    };
    let width = lune.radius * (2.0 * scx_num::fmath::sin(0.5 * phi) * reach + (sa - sb).abs());
    let width = width * (1.0 + 16.0 * f64::EPSILON);
    width.is_finite().then_some(width)
}

/// D64 for a whole lune: the owner of each shared foot's common section ([`ValleyMade::shared`],
/// t2 1218zzDO), bound once for all callers: per valley (its edge and station), the near
/// piece's section, the rib of the face that ends on the valley at its end 1, with that
/// face's surface.
pub(super) fn owners(all: &[Vec<BlendFace>]) -> Vec<(EdgeId, f64, Rib, Surface)> {
    all.iter()
        .flatten()
        .filter_map(|f| match f.ends().get(1) {
            Some(FaceEnd::Valley { t, rib, .. }) => {
                Some((f.lead(), *t, rib.clone(), f.surface().clone()))
            }
            _ => None,
        })
        .collect()
}

/// The end of `rib`, a valley's section from the apex `w` to its foot, farther from `w`:
/// the foot.
fn rib_foot(rib: &Rib, w: Point3) -> Point3 {
    let over = rib.over();
    let [p, q] = [over.min(), over.max()].map(|s| rib.curve().point(s));
    if (p - w).length() >= (q - w).length() {
        p
    } else {
        q
    }
}

/// D64 (item 3): a bound on the area of sphere a shared foot leaves out ([`crate::SharedFoot`]),
/// the lune clipped at a further valley inside a cap: bounded by the two sections, great arcs
/// from the apex `w` ([`ValleyLune::other`]) to their cuts `b` and `a`, and the cap's arc
/// between the cuts. The great-circle triangle `w`, `b`, `a` has area `R^2 E`, its spherical
/// excess `E` from `tan(E/2) = |u.(v x w)| / (1 + u.v + v.w + w.u)` (unit vectors from the
/// centre), with `8 eps` for that formula's rounding; the cap's arc is the short one between
/// cuts `d` apart (the clip keeps no arc there), so it stands off their great arc by at most
/// `d/2`, adding at most `d^2/2`. (Half `d` times the section's chord can underestimate it,
/// t2 1218zu.) `None` where the three points give no triangle.
fn shared_area(lune: &ValleyLune, b: Point3, a: Point3) -> Option<f64> {
    triangle_area(lune.centre, lune.radius, [lune.other, b, a])
}

/// [`shared_area`]'s bound for the triangle `w`, `b`, `a` on the sphere about `centre`.
fn triangle_area(centre: Point3, radius: f64, [w0, b, a]: [Point3; 3]) -> Option<f64> {
    let unit = |p: Point3| {
        (p - centre)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let (u, v, w) = (unit(w0)?, unit(b)?, unit(a)?);
    let den = 1.0 + u.dot(v) + v.dot(w) + w.dot(u);
    if den.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let excess = 2.0 * scx_num::fmath::atan(u.dot(v.cross(w)).abs() / den);
    let d = a.distance(b);
    let r2 = radius * radius;
    let area = r2 * (excess + 8.0 * f64::EPSILON) + 0.5 * d * d;
    area.is_finite().then_some(area)
}

/// Where a cap cuts both of a lune's sections from its apex, each kept in one piece from
/// it, the base gone and one cap arc across (s4e3c-3, [`crate::FarCut`]): that arc's angle
/// interval on the cap's circle. `None` for any other clip.
fn both_cut(clip: &LuneClip) -> Option<[f64; 2]> {
    let [near, far, base] = &clip.sides;
    match (&near[..], &far[..], &clip.cap[..], clip.circle) {
        (&[[n0, _]], &[[f0, _]], &[arc], Some(_)) if n0 == 0.0 && f0 == 0.0 && base.is_empty() => {
            Some(arc)
        }
        _ => None,
    }
}

/// Where the straight run in the folded support's uv between `uv` crosses the lune's knot
/// line (the fold), as a fraction of the run; `None` where it does not cross between them.
fn fold_at(lune: &ValleyLune, uv: [Point2; 2]) -> Option<Point2> {
    let [a, b] = [along(uv[0], lune.line.axis), along(uv[1], lune.line.axis)];
    let s = (lune.line.knot - a) / (b - a);
    (s > 0.0 && s < 1.0).then(|| {
        Point2::new(
            uv[0].x + (uv[1].x - uv[0].x) * s,
            uv[0].y + (uv[1].y - uv[0].y) * s,
        )
    })
}

/// t2 1218zzAB/zzBA: whether the cap's cut `cut` of a piece's net, from the join `at` (where
/// the piece's section from the lune's apex meets the cap) to its other end `end`, lies off
/// the lune over its whole trim: on the far side of that section's plane (through the
/// ball's centre) from the lune's other cut `other`. Then the cap's boundary turns at the
/// join from the cut onto the lune's arc and goes on. `Some(false)` where some part of the
/// cut is proved on the lune's side (it leaves the join toward `other`, or turns back
/// within its trim): the piece's trimmed face covers the lune at the cap and the boundary
/// through the arc doubles back (E134's two caps before the stations were each piece's
/// own). `None` where nothing decides it: `other` within the cut's accuracy of the plane
/// (its recorded bound, or the rounding where it has none), the cut's ends not matching `at`
/// and `end` within `reach` in exactly one orientation, or a part of the cut whose side the
/// enclosures do not settle before they are within that accuracy of the plane.
///
/// The cut is read by its enclosures ([`Curve::enclose_over`], [`Curve::enclose_jet_over`]),
/// split in halves until each piece is decided (t2 1218zzBI): a piece whose enclosure lies
/// wholly inside the join's ball (radius `reach` about `at`) is the join's; any other piece
/// is read by its points' signed distance; the piece at the join also by the distance's
/// derivative along the cut, but only with a compatible enclosure of the distance at its
/// join end (a derivative off the lune settles it from a start not on the lune's side, one
/// onto it from a start not off it): an end matched within `reach` is no zero distance.
fn leaves_off_lune(
    lune: &ValleyLune,
    at: Point3,
    other: Point3,
    cut: &Rib,
    end: Point3,
    reach: f64,
    budget: &mut Budget,
) -> Result<Option<bool>, InsertError> {
    let Some(n) = (lune.other - lune.centre)
        .cross(at - lune.centre)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    // the side readings' floor: the cut's recorded accuracy (none for a closed form), and
    // the rounding of a reading at the join's distance from the origin
    let acc = cut
        .sampled
        .as_ref()
        .map_or(0.0, |r| r.acc.length().mm())
        .max(16.0 * f64::EPSILON * (1.0 + at.x.abs().max(at.y.abs()).max(at.z.abs())));
    let y = n.dot(other - at);
    if !(y.abs() > acc) {
        return Ok(None);
    }
    // off the lune is positive
    let m = if y < 0.0 { n } else { -n };
    let (c, o) = (cut.curve(), cut.over());
    let [p0, p1] = [o.min(), o.max()].map(|s| c.point(s));
    let fits = |p: Point3, q: Point3| p.distance(at) <= reach && q.distance(end) <= reach;
    // the join's parameter, then the cut's other end's
    let (j, e) = match (fits(p0, p1), fits(p1, p0)) {
        (true, false) => (o.min(), o.max()),
        (false, true) => (o.max(), o.min()),
        _ => return Ok(None),
    };
    let lift = Ivl::from;
    let off = |p: Point3<Ivl>| {
        (p.x - lift(at.x)) * lift(m.x)
            + (p.y - lift(at.y)) * lift(m.y)
            + (p.z - lift(at.z)) * lift(m.z)
    };
    // the squared distance from the join
    let away = |p: Point3<Ivl>| {
        let [x, y, z] = [p.x - lift(at.x), p.y - lift(at.y), p.z - lift(at.z)];
        x * x + y * y + z * z
    };
    // each piece: its end at the join's side, its other end, whether it holds the join
    let mut todo = vec![(j, e, true)];
    let mut undecided = false;
    while let Some((x, z, at_join)) = todo.pop() {
        budget.charge(1)?;
        let (lo, hi) = (x.min(z), x.max(z));
        let p = c.enclose_over(lo, hi);
        if at_join {
            // the join's own only where the whole piece is inside its ball
            if away(p).hi <= reach * reach {
                continue;
            }
            // the distance's derivative away from the join, with the distance at the
            // join end of the piece: a sign settles the piece only from a start on the
            // same side or on the plane
            let [d] = c.enclose_jet_over(lo, hi).d;
            let mut g = d.x * lift(m.x) + d.y * lift(m.y) + d.z * lift(m.z);
            if z < x {
                g = lift(0.0) - g;
            }
            let start = off(c.point_over(lift(x)));
            if g.lo > 0.0 && start.lo >= 0.0 {
                continue;
            }
            if g.hi < 0.0 && start.hi <= 0.0 {
                return Ok(Some(false));
            }
        }
        // the points' signed distance, at the join's piece too
        let h = off(p);
        if h.lo > 0.0 {
            continue;
        }
        if h.hi < 0.0 {
            return Ok(Some(false));
        }
        if h.hi < acc && h.lo > -acc {
            undecided = true;
            continue;
        }
        let mid = 0.5 * (x + z);
        if !(mid != x && mid != z) {
            undecided = true;
            continue;
        }
        todo.push((mid, z, false));
        todo.push((x, mid, at_join));
    }
    Ok((!undecided).then_some(true))
}

/// The vertex of `ids` whose point in `at` is nearest `p`.
fn nearest(ids: &[(VertexId, Point3)], p: Point3) -> Option<VertexId> {
    ids.iter()
        .min_by(|x, y| x.1.distance(p).total_cmp(&y.1.distance(p)))
        .map(|x| x.0)
}

/// The parameter of `uv` along `axis`.
const fn along(uv: Point2, axis: ParamAxis) -> f64 {
    match axis {
        ParamAxis::U => uv.x,
        ParamAxis::V => uv.y,
    }
}

impl Insert<'_> {
    /// The index of the lune made at edge `edge`'s station `t`, its vertices made the first
    /// time.
    fn valley_made(&mut self, f: &BlendFace, k: usize) -> Result<usize, InsertError> {
        let (t, lune) = valley_end(f, k).ok_or(InsertError::Full)?;
        let edge = f.lead();
        if let Some(k) = self
            .valleys
            .iter()
            .position(|v| v.edge == edge && v.t.to_bits() == t.to_bits())
        {
            return Ok(k);
        }
        let cap = valley_cap(f, k).cloned().map(Box::new);
        // a cap cutting the lune in part: its cut `a` in place of the cut side's foot
        let mut corners = [lune.other, lune.feet[0], lune.feet[1]];
        if let Some(c) = &cap {
            let slot = match c.side() {
                LuneSide::Near => 1,
                LuneSide::Far => 2,
                LuneSide::Base => return Err(InsertError::Full),
            };
            if let Some(q) = corners.get_mut(slot) {
                *q = c.a();
            }
            // s4e3c-3: the cap cuts the far piece's section too, at `b`
            if let Some(far) = c.far()
                && let Some(q) = corners.get_mut(3 - slot)
            {
                *q = far.b();
            }
        }
        // D64 for a whole lune: an uncapped lune whose sections stand within the resolution
        // over their whole width is gone, a sub-resolution removal recorded by its sphere's
        // triangle `w`, `pa`, `pb` ([`shared_area`]); its two feet one vertex, the owner's
        // foot (t2 1218zzDO: the near piece's, [`owners`], whichever piece asks first)
        let owner = if shared_lune(&lune, cap.is_some(), self.res.zone().mm()) {
            let own = self
                .valley_owners
                .iter()
                .find(|o| o.0 == edge && o.1.to_bits() == t.to_bits())
                .map(|o| (o.2.clone(), o.3.clone()))
                .ok_or(InsertError::Full)?;
            Some(own)
        } else {
            None
        };
        let shared = owner.as_ref().map(|own| rib_foot(&own.0, lune.other));
        if shared.is_some() {
            let area = shared_area(&lune, lune.feet[1], lune.feet[0]).ok_or(InsertError::Full)?;
            self.feet_shared.push((edge, area));
        }
        let corners = match shared {
            Some(at) => vec![corners[0], at],
            None => corners.to_vec(),
        };
        let mut verts = Vec::with_capacity(3);
        for p in corners {
            let id = self.draft.add_vertex(VertexRecord::new(p))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            verts.push(id);
        }
        let [w, pa, pb] = match verts[..] {
            [w, pa, pb] => [w, pa, pb],
            [w, foot] => [w, foot, foot],
            _ => return Err(InsertError::Full),
        };
        self.valleys.push(ValleyMade {
            edge,
            t,
            lune,
            verts: [w, pa, pb],
            ribs: [None, None],
            agrees: None,
            arc: None,
            sliver: None,
            cap: cap.map(|c| (c, None)),
            far: None,
            shared,
            owner,
        });
        Ok(self.valleys.len() - 1)
    }

    /// The vertex chain `chain`'s face `f`'s rail ends at, at its end `k` (at point `p`), where that end is a
    /// valley's: the lune's `w`, or the piece's own foot. The rail end's distance from it is
    /// recorded on it as the face's sampled basis owes it ([`Insert::rail_end_vertex`]).
    /// `None` at any other end.
    pub(super) fn valley_vertex(
        &mut self,
        chain: usize,
        f: &BlendFace,
        k: usize,
        p: Point3,
        budget: &mut Budget,
    ) -> Result<Option<VertexId>, InsertError> {
        let Some((t, lune)) = valley_end(f, k) else {
            return Ok(None);
        };
        let i = self.valley_made(f, k)?;
        // s4e3c-3: where the cap cuts both sections, the far piece's rail on the folded
        // support starts on the cap (`e1`), its other rail at `w`
        if let Some(m) = self.far_made(chain, f, k, budget)? {
            let v = self.valleys.get(i).ok_or(InsertError::Full)?;
            let w = v.verts[0];
            let gap = (p - lune.other).length();
            if gap > self.reach {
                return Ok(Some(m.e1));
            }
            if let Some(owed) = f.sampled().and_then(|b| b.owed()) {
                self.owe(w, gap, owed);
            }
            if !self.joined_ends.contains(&w) {
                self.joined_ends.push(w);
            }
            return Ok(Some(w));
        }
        // the near piece ends on the valley (its end 1), the far one starts there: the lune's
        // feet are up the spine as the pieces are, whichever way the march ran (t2 1218zzAB,
        // `trace::Valley::lune`: a backward march swapped the feet at 14.08752); where a cap
        // cuts the lune, the one piece left keeps the foot the cap keeps
        let foot = match valley_cap(f, k).map(CapPiece::side) {
            Some(LuneSide::Near) => 1,
            Some(_) => 0,
            None => usize::from(k == 0),
        };
        let (id, at) = {
            let v = self.valleys.get(i).ok_or(InsertError::Full)?;
            let [w, pa, pb] = v.verts;
            let feet = match v.shared {
                Some(at) => [(pa, at), (pb, at)],
                None => [(pa, lune.feet[0]), (pb, lune.feet[1])],
            };
            let own = feet.get(foot).copied().ok_or(InsertError::Full)?;
            if (p - lune.other).length() <= (p - own.1).length() {
                (w, lune.other)
            } else {
                own
            }
        };
        let gap = (p - at).length();
        if !(gap <= self.reach) {
            return Err(InsertError::Geom {
                chain,
                cause: crate::geom::valley_refused(f.lead(), t, t),
            });
        }
        if let Some(owed) = f.sampled().and_then(|b| b.owed()) {
            self.owe(id, gap, owed);
        }
        // its edges' ends covered once they are in ([`Insert::cover_ends`])
        if !self.joined_ends.contains(&id) {
            self.joined_ends.push(id);
        }
        Ok(Some(id))
    }

    /// Where `id` is the common section of a lune with no face ([`ValleyMade::shared`]), the
    /// reach the far piece's use of it, its own rib's iso, is searched to and recorded within
    /// ([`Insert::owe_between`], as a plain Join's second face is, row `PF115`; t2 1218zzDO):
    /// the sections' whole width ([`shared_width`]: the common section is the owner's own, so
    /// the far piece's stands off it by up to that width) and the trace's tolerance `tol`
    /// (the piece's surface about its own section), at most the resolution's zone; a use
    /// proved past it is refused by name ([`InsertError::Unbounded`]), and under
    /// `Proofs::Sample` a doubled observation is taken only where it fits it. `None` for any
    /// other edge.
    pub(super) fn shared_section(&self, id: EdgeId, tol: f64) -> Option<f64> {
        let v = self
            .valleys
            .iter()
            .find(|v| v.shared.is_some() && v.ribs.contains(&Some(id)))?;
        let aim = shared_width(&v.lune)? + tol;
        Some(aim.min(self.res.zone().mm()))
    }

    /// Where `id` is the common section of a lune with no face, its owner's section and that
    /// face's surface ([`ValleyMade::owner`]): the edge is that rib's curve over its interval,
    /// and the owner's use of it that rib's own iso on that surface.
    pub(super) fn shared_owner(&self, id: EdgeId) -> Option<(&Rib, &Surface)> {
        self.valleys
            .iter()
            .find(|v| v.shared.is_some() && v.ribs.contains(&Some(id)))?
            .owner
            .as_ref()
            .map(|(r, s)| (r, s))
    }

    /// D64 for a whole lune: each shared foot's vertices (the lune's apex `w` and the owner's
    /// foot) record the widest certified gap to the ends of their edges, at any size
    /// ([`super::cover_ends`] with no zone; t2 1218zzDO): the far piece's rail's end is moved
    /// onto the owner's foot by up to the sections' width, within the resolution, and is
    /// covered there, not left to it.
    pub(super) fn cover_shared_feet(&mut self) {
        let feet: Vec<VertexId> = self
            .valleys
            .iter()
            .filter(|v| v.shared.is_some())
            .flat_map(|v| [v.verts[0], v.verts[1]])
            .collect();
        for v in feet {
            super::cover_ends(self.draft, 0.0, v);
        }
    }

    /// The edge of face `f`'s section `rib` at its valley end `k`, between the lune's `w`
    /// and the piece's foot.
    pub(super) fn valley_rib(
        &mut self,
        chain: usize,
        f: &BlendFace,
        k: usize,
        rib: &Rib,
        budget: &mut Budget,
    ) -> Result<EdgeId, InsertError> {
        let (_, lune) = valley_end(f, k).ok_or(InsertError::Full)?;
        let i = self.valley_made(f, k)?;
        let piece = usize::from(k == 0);
        // D64 for a whole lune: both pieces end on one common section, the owner's own rib
        // (t2 1218zzDO: a Join's shape), made the first time whichever piece asks; the
        // owner's use of it is its own iso, the far piece's its own rib's iso, its gap
        // searched and recorded ([`Insert::shared_section`])
        if let Some(v) = self.valleys.get(i)
            && v.shared.is_some()
        {
            let [w, foot, _] = v.verts;
            let first = v.ribs.iter().flatten().next().copied();
            let own = v
                .owner
                .as_ref()
                .map(|o| o.0.clone())
                .ok_or(InsertError::Rib { vertex: foot })?;
            let from_w = |r: &Rib| {
                let over = r.over();
                (r.curve().point(over.min()) - lune.other).length()
                    <= (r.curve().point(over.max()) - lune.other).length()
            };
            // the far piece's section runs as the owner's does, from the apex or to it: its
            // iso is read on the owner's parameter ([`Insert::owe_between`] reads the rest)
            if piece != 0 && from_w(rib) != from_w(&own) {
                return Err(InsertError::Rib { vertex: foot });
            }
            let made = if let Some(made) = first {
                made
            } else {
                let ends = if from_w(&own) { [w, foot] } else { [foot, w] };
                let id = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: own.curve().clone(),
                        interval: own.over(),
                    },
                    ends,
                ))?;
                self.derive_from_edges(id, f)?;
                // the owner's rib's ends at `w` (the lune's apex) and at its own foot, covered
                // there once the edges are in ([`Insert::cover_ends`])
                for v in [w, foot] {
                    if !self.joined_ends.contains(&v) {
                        self.joined_ends.push(v);
                    }
                }
                id
            };
            if let Some(slot) = self.valleys.get_mut(i).and_then(|v| v.ribs.get_mut(piece)) {
                *slot = Some(made);
            }
            return Ok(made);
        }
        // s4e3c-3: the far piece's section cut at `b` where the cap cuts both sections
        let far = valley_cap(f, k)
            .and_then(CapPiece::far)
            .map(|x| x.section().clone());
        let (id, rib) = if let (Some(m), Some(section)) = (self.far_made(chain, f, k, budget)?, far)
        {
            (m.section, section)
        } else {
            let over = rib.over();
            let [a, b] = [over.min(), over.max()].map(|s| rib.curve().point(s));
            let ends = [
                self.valley_vertex(chain, f, k, a, budget)?,
                self.valley_vertex(chain, f, k, b, budget)?,
            ];
            let [Some(va), Some(vb)] = ends else {
                return Err(InsertError::Full);
            };
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: rib.curve().clone(),
                    interval: over,
                },
                [va, vb],
            ))?;
            self.derive_from_edges(id, f)?;
            self.sampled(id, rib);
            (id, rib.clone())
        };
        let over = rib.over();
        // whether the piece's normal agrees with the sphere's (outward) along the section
        let mid = over.mid();
        let here = f.surface().normal(rib.on_blend().point(mid), ABOVE);
        let out = (rib.curve().point(mid) - lune.centre).normalized();
        let agrees = match (here, out) {
            (Some(n), Some(o)) => Vec3::from(n).dot(o.as_vec()) >= 0.0,
            _ => return Err(InsertError::Side { edge: f.lead() }),
        };
        let v = self.valleys.get_mut(i).ok_or(InsertError::Full)?;
        if let Some(slot) = v.ribs.get_mut(piece) {
            *slot = Some(id);
        }
        if piece == 0 || v.agrees.is_none() {
            v.agrees = Some(agrees);
        }
        Ok(id)
    }

    /// Row PF5338 s4e3c-3: where the cap that cuts face `f`'s valley end `k`'s lune cuts
    /// the far piece's section too ([`crate::FarCut`]), the far piece's end there
    /// ([`FarMade`]), made the first time: the vertex `e1` at its rail's end on the cap (on
    /// the folded support, at the cap's vertex so its spoke starts there), its section from
    /// `w` to `b` and the cap's cut of its net from `b` to `e1`. `None` at any other end.
    /// D64's shared foot at the cap is refused by name ([`ValleyCap::Uninserted`]).
    fn far_made(
        &mut self,
        chain: usize,
        f: &BlendFace,
        k: usize,
        budget: &mut Budget,
    ) -> Result<Option<FarMade>, InsertError> {
        let Some(piece) = valley_cap(f, k) else {
            return Ok(None);
        };
        let Some(far) = piece.far() else {
            return Ok(None);
        };
        let i = self.valley_made(f, k)?;
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        if let Some(m) = v.far {
            return Ok(Some(m));
        }
        let (lune, [w, va, vb], edge, t) = (v.lune, v.verts, v.edge, v.t);
        let refuse = || InsertError::Geom {
            chain,
            cause: GeomError::ValleyInCap {
                edge,
                t,
                end: piece.end(),
                cause: ValleyCap::Uninserted,
            },
        };
        if far.shared().is_some() {
            return Err(refuse());
        }
        let b_v = if piece.side() == LuneSide::Near {
            vb
        } else {
            va
        };
        let at = piece.vertex.ok_or_else(refuse)?;
        let rail = f.rails().get(piece.support() ^ 1).ok_or_else(refuse)?;
        let e1p = rail.end_point(piece.end());
        let e1 = self.vertex_at(at, e1p, Some(rail.face()), budget)?;
        // t2 1218zzAB (as zz96 for `far_cap`): each edge's intended pair, the section from
        // `w` to `b` and the cut from `b` to `e1`, in the one orientation that fits its
        // curve's ends; after `vertex_at` (`e1` may be a vertex already there) its two
        // vertices again distinct and within the reach of those ends
        let reach = self.reach;
        let mut ids = Vec::with_capacity(2);
        for (r, pair) in [
            (far.section(), [(w, lune.other), (b_v, far.b())]),
            (far.cut(), [(b_v, far.b()), (e1, e1p)]),
        ] {
            let o = r.over();
            let [s0, s1] = [o.min(), o.max()].map(|x| r.curve().point(x));
            let fits = |[(_, p), (_, q)]: [(VertexId, Point3); 2]| {
                p.distance(s0) <= reach && q.distance(s1) <= reach
            };
            let [x, y] = pair;
            let (p0, p1) = match (fits([x, y]), fits([y, x])) {
                (true, false) => (x.0, y.0),
                (false, true) => (y.0, x.0),
                _ => return Err(refuse()),
            };
            let at_end = |id: VertexId, q: Point3| {
                self.draft
                    .vertex(id)
                    .is_some_and(|v| v.point().distance(q) <= reach)
            };
            if p0 == p1 || !at_end(p0, s0) || !at_end(p1, s1) {
                return Err(refuse());
            }
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: r.curve().clone(),
                    interval: o,
                },
                [p0, p1],
            ))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            self.sampled(id, r);
            ids.push(id);
        }
        let [section, cut] = ids[..] else {
            return Err(refuse());
        };
        let m = FarMade { e1, section, cut };
        if let Some(v) = self.valleys.get_mut(i) {
            v.far = Some(m);
        }
        Ok(Some(m))
    }

    /// Row PF5338 s4e3b: makes what the cap that cuts face `f`'s valley's lune in part adds
    /// ([`CapMade`]), the first time; `None` where `f`'s valley end carries no such cap.
    /// Returns the lune's index. Refused by name ([`ValleyCap::Uninserted`]) where the cut
    /// is not the pattern built here: the cap keeps one section whole, cuts the other from
    /// the apex once and the base once, crosses the sphere in one arc between those cuts,
    /// and the fold `k` stands off the ball by more than the resolution on the cap (on E10
    /// and E7 the knot line lies in the cap's plane).
    pub(super) fn valley_cap(
        &mut self,
        chain: usize,
        f: &BlendFace,
        budget: &mut Budget,
    ) -> Result<Option<usize>, InsertError> {
        let Some(end) = (0..2).find(|&k| valley_cap(f, k).is_some()) else {
            return Ok(None);
        };
        // t2 1218zz66: one face capped inside a lune at both its ends is not built here
        // (this takes one end's cap); refused by name rather than leaving the other end's
        // cap unmade
        let capped = [0, 1].map(|k| {
            valley_cap(f, k)
                .zip(valley_end(f, k))
                .map(|(c, (t, _))| (t, c.end()))
        });
        if let Some(cause) = both_ends_capped(f.lead(), capped) {
            return Err(InsertError::Geom { chain, cause });
        }
        let i = self.valley_made(f, end)?;
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let Some((piece, None)) = &v.cap else {
            return Ok(Some(i));
        };
        let piece = piece.clone();
        let (lune, [w, va, vb], edge, t) = (v.lune, v.verts, v.edge, v.t);
        let refuse = || InsertError::Geom {
            chain,
            cause: GeomError::ValleyInCap {
                edge,
                t,
                end: piece.end(),
                cause: ValleyCap::Uninserted,
            },
        };
        // a chain of valleys inside one cap is built only where the cap cuts both sections
        // (geom's own condition for one, s4e3c-2)
        if piece.next().is_some() && piece.far().is_none() {
            return Err(refuse());
        }
        if piece.far().is_some() {
            let made = self.far_cap(chain, f, i, budget)?;
            if let Some(v) = self.valleys.get_mut(i)
                && let Some((_, slot)) = &mut v.cap
            {
                *slot = Some(made);
            }
            return Ok(Some(i));
        }
        let clip = piece.clip();
        let (s, o) = (piece.support(), piece.support() ^ 1);
        let cut_near = piece.side() == LuneSide::Near;
        // the kept foot's vertex and point, and the cap's cut `a`
        let (a_v, foot_v, foot) = if cut_near {
            (va, vb, lune.feet[1])
        } else {
            (vb, va, lune.feet[0])
        };
        let [near, far, base] = &clip.sides;
        let (cut_kept, whole) = if cut_near { (near, far) } else { (far, near) };
        let (&[[c0, _]], &[[h0, h1]], &[[b0, b1]], &[[v0, v1]], Some(circle)) = (
            &cut_kept[..],
            &whole[..],
            &base[..],
            &clip.cap[..],
            clip.circle,
        ) else {
            return Err(refuse());
        };
        // the family built here (t2's boundary for s4e3b, review-batch-1218l-response.md):
        // the cut section kept in one piece from `w`, the other section whole, the base kept
        // in one piece from its cut to the kept foot, one cap arc between the cuts
        let [span_near, span_far, span_base] = clip.arcs.map(|x| x.span);
        let span_whole = if cut_near { span_far } else { span_near };
        let base_to_foot = if cut_near { b1 == span_base } else { b0 == 0.0 };
        if !(c0 == 0.0 && h0 == 0.0 && h1 == span_whole && base_to_foot) {
            return Err(refuse());
        }
        // the base kept from its cut to the kept foot
        let ub = if cut_near { b0 } else { b1 };
        let bc = clip.side_point(&lune, LuneSide::Base, ub);
        let at = piece.vertex.ok_or_else(refuse)?;
        let res = self.res.zone().mm();
        let (origin, normal) = piece.plane;
        let n = normal.normalized().ok_or_else(refuse)?.as_vec();
        // and the cap-side piece a straight translation (its kept rail a line), so the cap's
        // signed distance is linear along it: the rail from its end on the cap to `w` kept,
        // the absent rail's foot at the station strictly past the cap and the section's cut
        // the only crossing. Any other piece keeps the guard.
        let h = |q: Point3| (q - origin).dot(n);
        let rail = piece.rail();
        let straight = crate::flat::line_of(rail.curve(), rail.over(), res).is_some();
        let cut_foot_h = h(if cut_near { lune.feet[0] } else { lune.feet[1] });
        let at_cap = h(rail.end_point(piece.end()));
        let at_w = h(rail.end_point(piece.end() ^ 1));
        if !(straight && at_cap.abs() <= res && at_w < -res && cut_foot_h > res) {
            return Err(refuse());
        }
        // the fold, where the run in the folded support's uv between the feet crosses its
        // knot line, as for an uncut lune ([`Insert::valley_gap`])
        let [r_s, r_o] = [s, o].map(|j| f.rails().get(j));
        let (Some(r_s), Some(r_o)) = (r_s, r_o) else {
            return Err(refuse());
        };
        let (face_s, face_o) = (r_s.face(), r_o.face());
        let folded = self
            .draft
            .face(face_o)
            .ok_or_else(refuse)?
            .record()
            .surface
            .clone();
        let ro = r_o.over();
        let uv_foot = r_o
            .on_support()
            .point(if end == 0 { ro.min() } else { ro.max() });
        let cut_foot = if cut_near { lune.feet[0] } else { lune.feet[1] };
        let uv_cut = match folded.invert(cut_foot, Some(uv_foot), None, budget, self.stop) {
            Ok(inv) => inv.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Err(refuse()),
        };
        let k = folded.point(fold_at(&lune, [uv_foot, uv_cut]).ok_or_else(refuse)?);
        let side_n = lune.side_normal().ok_or_else(refuse)?;
        if !((k - origin).dot(n).abs() <= res
            && (k - lune.centre).dot(side_n).abs() <= res
            && lune.off(k) > res
            && k.distance(bc) > res)
        {
            return Err(refuse());
        }
        // the vertices at the cap's vertex (its spokes start there) and the base's cut
        let e0p = piece.rail().end_point(piece.end());
        let e0 = self.vertex_at(at, e0p, Some(face_s), budget)?;
        let kv = self.vertex_at(at, k, Some(face_o), budget)?;
        let bcv = self.draft.add_vertex(VertexRecord::new(bc))?;
        self.draft.derive(bcv, Origin::Edge(edge))?;
        let a = piece.a();
        let pts = [
            (w, lune.other),
            (a_v, a),
            (foot_v, foot),
            (e0, e0p),
            (bcv, bc),
            (kv, k),
        ];
        // an edge on `curve` over `over`, its ends the vertices nearest its ends
        let add = |me: &mut Self, curve: Curve, over: Extent1d| -> Result<EdgeId, InsertError> {
            let ends =
                [over.min(), over.max()].map(|x| nearest(&pts, curve.point(x)).ok_or_else(refuse));
            let [Ok(p), Ok(q)] = ends else {
                return Err(refuse());
            };
            if p == q {
                return Err(refuse());
            }
            let id = me.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                [p, q],
            ))?;
            me.draft.derive(id, Origin::Edge(edge))?;
            Ok(id)
        };
        let rail_id = add(self, piece.rail().curve().clone(), piece.rail().over())?;
        let section = piece.section();
        let section_id = add(self, section.curve().clone(), section.over())?;
        self.sampled(section_id, section);
        let cut = piece.cut();
        let cut_id = add(self, cut.curve().clone(), cut.over())?;
        self.sampled(cut_id, cut);
        let circle_frame = Frame::new(circle.centre, n, circle.x).ok_or_else(refuse)?;
        let arc = Circle::new(circle_frame, Length::from_mm(circle.radius), Sense::Forward)
            .map_err(|_| refuse())?;
        let arc_id = add(
            self,
            Curve::Circle(arc),
            Extent1d::new(v0, v1).ok_or_else(refuse)?,
        )?;
        let [_, _, b] = clip.arcs;
        let base_frame = Frame::new(lune.centre, b.x.cross(b.y), b.x).ok_or_else(refuse)?;
        let base_circle = Circle::new(base_frame, Length::from_mm(lune.radius), Sense::Forward)
            .map_err(|_| refuse())?;
        let base_id = add(
            self,
            Curve::Circle(base_circle),
            Extent1d::new(b0, b1).ok_or_else(refuse)?,
        )?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(refuse)?;
        let on_cap = Curve::Line(Line::through(bc, k).map_err(|_| refuse())?);
        let on_cap_id = add(self, on_cap, unit)?;
        // the line on the folded support and the rail, along the run
        let (p, q) = if end == 0 { (k, foot) } else { (foot, k) };
        let line = Curve::Line(Line::through(p, q).map_err(|_| refuse())?);
        let line_id = add(self, line.clone(), unit)?;
        let mut uses = Vec::with_capacity(2);
        for (face, id, curve, over) in [
            (
                face_s,
                rail_id,
                piece.rail().curve().clone(),
                piece.rail().over(),
            ),
            (face_o, line_id, line, unit),
        ] {
            let surface = self
                .draft
                .face(face)
                .ok_or(InsertError::Loop { face })?
                .record()
                .surface
                .clone();
            let (geom, bound) = on_net(
                &surface, &curve, over, self.res, self.tol, budget, self.stop,
            )
            .ok_or(InsertError::Loop { face })??;
            let mut u = EdgeUse::new(id, Sense::Forward, geom);
            u.bound = bound;
            uses.push(u);
        }
        let [Some(u_rail), Some(u_line)] = [uses.first().cloned(), uses.get(1).cloned()] else {
            return Err(refuse());
        };
        let made = CapMade {
            e0,
            rail: rail_id,
            section: section_id,
            cut: cut_id,
            arc: arc_id,
            rail_use: u_rail,
            rest: CapRest::Sliver {
                k: kv,
                base: base_id,
                lines: [on_cap_id, line_id],
                line_use: u_line,
            },
            next: Vec::new(),
        };
        if let Some(v) = self.valleys.get_mut(i)
            && let Some((_, slot)) = &mut v.cap
        {
            *slot = Some(made);
        }
        Ok(Some(i))
    }

    /// Row PF5338 s4e3c-3: what the cap adds where it cuts both sections of lune `i` from
    /// its apex, the base gone ([`crate::FarCut`], E134 on F21): the cap-side piece's rail
    /// (`e0` to `w`), section (`w` to `a`) and the cap's cut of its net (`e0` to `a`), and
    /// the cap's arc on the sphere (`a` to `b`); the far piece's end ([`FarMade`]) is made
    /// with its rails. geom proved each piece's net crosses the cap's plane once over its
    /// trim (`plane_side::along_u`), so the cap-side rail need not be straight. Refused by
    /// name ([`ValleyCap::Uninserted`]) outside that pattern: both sections kept in one piece
    /// from `w`, the base cut away, one cap arc.
    ///
    /// s4e3c-2 (item 2): where further valleys lie inside the same cap toward it
    /// ([`crate::NextValley`], E134's end 1), each piece ends at the next one's station: its
    /// rail runs between the two apexes, its cut from the next valley's `b` to its `a`, and
    /// the next valley adds the piece's section there (its `w` to `b`), its own cap arc (the
    /// piece past it's `a` to `b`) and the piece past it ([`NextMade`]), the last one's rail
    /// ending on the cap at `e0`. Every edge's ends are matched first; a further valley whose
    /// two cuts share one foot (D64, [`crate::SharedFoot`], item 3) gets one vertex there and
    /// one section edge, the piece past's from its `w` to the foot, used by both pieces; no
    /// arc and no lune face. The sphere it leaves out, no wider than the resolution, is
    /// recorded as a removal ([`shared_area`], `Insert::feet_shared`).
    fn far_cap(
        &mut self,
        chain: usize,
        f: &BlendFace,
        i: usize,
        budget: &mut Budget,
    ) -> Result<CapMade, InsertError> {
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let (lune, [w, va, vb], edge, t, far) = (v.lune, v.verts, v.edge, v.t, v.far);
        let Some((piece, None)) = &v.cap else {
            return Err(InsertError::Full);
        };
        let piece = piece.clone();
        let refuse_at = |t: f64| InsertError::Geom {
            chain,
            cause: GeomError::ValleyInCap {
                edge,
                t,
                end: piece.end(),
                cause: ValleyCap::Uninserted,
            },
        };
        let refuse = || refuse_at(t);
        let (Some(arc1), Some(fm)) = (both_cut(piece.clip()), far) else {
            return Err(refuse());
        };
        let (a_v, b_v) = if piece.side() == LuneSide::Near {
            (va, vb)
        } else {
            (vb, va)
        };
        let at = piece.vertex.ok_or_else(refuse)?;
        let (_, normal) = piece.plane;
        let n = normal.normalized().ok_or_else(refuse)?.as_vec();
        let face_s = f
            .rails()
            .get(piece.support())
            .map(crate::FaceRail::face)
            .ok_or_else(refuse)?;
        // the pieces toward the cap, each past the one before's next valley
        let pieces: Vec<&CapPiece> =
            std::iter::successors(Some(&*piece), |p| p.next().map(NextValley::piece)).collect();
        let nexts: Vec<&NextValley> =
            std::iter::successors(piece.next(), |x| x.piece().next()).collect();
        let last = pieces.last().copied().ok_or_else(refuse)?;
        let e0p = last.rail().end_point(last.end());
        let b = self
            .draft
            .vertex(b_v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(refuse)?;
        // the points the edges end at: `w`, `a`, `b` and `e0`, then each further valley's
        // `w`, `b` and the piece past it's `a` (item 3: D64's shared foot one point for both)
        let mut pts = vec![lune.other, piece.a(), b, e0p];
        let arc_of = |clip: &LuneClip, [v0, v1]: [f64; 2]| {
            let circle = clip.circle?;
            let frame = Frame::new(circle.centre, n, circle.x)?;
            let c = Circle::new(frame, Length::from_mm(circle.radius), Sense::Forward).ok()?;
            Some((Curve::Circle(c), Extent1d::new(v0, v1)?))
        };
        // per further valley: its `w`'s index in `pts`, its cap arc, D64's shared foot (item
        // 3) with the area it leaves out
        let mut spans: Vec<Span> = Vec::with_capacity(nexts.len());
        let half_res = 0.5 * self.res.zone().mm();
        for x in &nexts {
            let p = x.piece();
            let refuse_x = || refuse_at(x.t);
            // the same cap and the same kept support, its lune cut the same way
            let same = p.end() == piece.end()
                && p.support() == piece.support()
                && p.vertex == piece.vertex
                && p.far().is_none();
            // D64's shared foot needs the clip to keep no cap arc between the two cuts (t2
            // 1218zzBA: read from the clip itself, not from an arc that failed to build)
            let k = pts.len();
            match (x.shared(), x.clip.cap.is_empty()) {
                // D64 (item 3): `b` and `a` mapped to one foot halfway between them, each
                // moved by half their distance, within half the resolution (D64's bound, so
                // the cuts' ends lie within the reach of the foot)
                // the short-arc premise: the clip keeps no arc between the two cuts (t2
                // 1218zzAB: `geom::cut_both` lets one arc through, which is refused here)
                (Some(sf), true) => {
                    let area = shared_area(&x.lune, x.b(), p.a()).ok_or_else(refuse_x)?;
                    let moved = x.b().distance(sf.at()).max(p.a().distance(sf.at()));
                    if !same || moved > half_res {
                        return Err(refuse_x());
                    }
                    spans.push((k, None, Some(area)));
                    pts.extend([x.lune.other, sf.at()]);
                }
                // t2 1218zz96/1218zzAB: a further lune with its own cap arc (the five-edge
                // variant) is reached by no case yet and held behind its name until an
                // isolated two-resolved-lune fixture exercises its construction; only D64's
                // shared foot is built
                _ => return Err(refuse_x()),
            }
        }
        // t2 1218zzAB: at each join of a cap's arc on a lune, the cut that ends there leaves
        // it off the lune (its section's far side from the arc's other end); else the
        // pieces' trimmed faces cover the lune at the cap and the cap's boundary through
        // the arc doubles back, refused by name until that construction is settled
        // (t2 1218zzBA: each join on its own, each cut matched to its intended ends, read
        // over its whole trim; a side nothing decides is refused as not built)
        let cut_from = |p: &CapPiece| {
            p.next()
                .map_or_else(|| p.rail().end_point(p.end()), NextValley::b)
        };
        let e1 = self
            .draft
            .vertex(fm.e1)
            .map(scx_brep::Vertex::point)
            .ok_or_else(refuse)?;
        let head_far = piece.far().map(|x| (x.cut(), e1));
        let mut joins = vec![
            (t, lune, piece.a(), b, Some((piece.cut(), cut_from(&piece)))),
            (t, lune, b, piece.a(), head_far),
        ];
        for (j, x) in nexts.iter().enumerate() {
            if spans.get(j).is_some_and(|s| s.1.is_some()) {
                let before = pieces.get(j).map(|p| (p.cut(), p.a()));
                joins.push((x.t, x.lune, x.b(), x.piece().a(), before));
                let past = x.piece();
                joins.push((
                    x.t,
                    x.lune,
                    past.a(),
                    x.b(),
                    Some((past.cut(), cut_from(past))),
                ));
            }
        }
        for (tx, l, at, other, cut) in joins {
            budget.charge(1)?;
            let (cut, end) = cut.ok_or_else(refuse)?;
            let cause = match leaves_off_lune(&l, at, other, cut, end, self.reach, budget)? {
                Some(true) => continue,
                Some(false) => ValleyCap::DoublesBack,
                None => ValleyCap::Uninserted,
            };
            return Err(InsertError::Geom {
                chain,
                cause: GeomError::ValleyInCap {
                    edge,
                    t: tx,
                    end: piece.end(),
                    cause,
                },
            });
        }
        // the points of further valley `j`: its `w`, `b` and the piece past it's `a`
        let w_of = |j: usize| spans.get(j).map(|s| s.0);
        let b_of = |j: usize| w_of(j).map(|k| k + 1);
        let a_of = |j: usize| {
            spans
                .get(j)
                .map(|s| s.0 + if s.2.is_some() { 1 } else { 2 })
        };
        // the edges: each with its curve, interval, the section or cut it is (sampled), the
        // station it is refused at, the points it runs between and whether that is its
        // direction (a rail's, along the run as its support uses it: from `w` toward the cap
        // at end 1, from the cap at end 0)
        let rib = |r: &Rib| (r.curve().clone(), r.over(), Some(r.clone()));
        let along = |w: usize, toward: usize| {
            if piece.end() == 0 {
                [toward, w]
            } else {
                [w, toward]
            }
        };
        let (c1, o1) = arc_of(piece.clip(), arc1).ok_or_else(refuse)?;
        let mut plan: Vec<Planned> = Vec::with_capacity(4 + 5 * nexts.len());
        // each piece: the head (lune 1's `w` and `a`), then the one past each further valley;
        // its rail runs to the next valley's `w` (or `e0`), its cut from that one's `b`
        for (i, p) in pieces.iter().enumerate() {
            let (pw, pa, tx) = if i == 0 {
                (0, 1, t)
            } else {
                let tx = nexts.get(i - 1).map_or(t, |x| x.t);
                (
                    w_of(i - 1).ok_or_else(refuse)?,
                    a_of(i - 1).ok_or_else(refuse)?,
                    tx,
                )
            };
            let (to_w, to_b) = (w_of(i).unwrap_or(3), b_of(i).unwrap_or(3));
            plan.push((
                p.rail().curve().clone(),
                p.rail().over(),
                None,
                tx,
                along(pw, to_w),
                true,
            ));
            for (r, pair) in [(p.section(), [pw, pa]), (p.cut(), [to_b, pa])] {
                let (c, o, r) = rib(r);
                plan.push((c, o, r, tx, pair, false));
            }
            if i == 0 {
                plan.push((c1.clone(), o1, None, t, [1, 2], false));
            }
            // the next valley's: the piece's section to its `b` and its cap arc, but at a
            // shared foot (the piece past's section stands for this one's)
            if let (Some(x), Some(span)) = (nexts.get(i), spans.get(i))
                && let Some((ca, oa)) = &span.1
            {
                let (wx, bx, ax) = (span.0, span.0 + 1, span.0 + 2);
                let (c, o, r) = rib(x.section());
                plan.push((c, o, r, x.t, [wx, bx], false));
                plan.push((ca.clone(), *oa, None, x.t, [ax, bx], false));
            }
        }
        // each edge's ends: its two points, within the reach of its curve's ends, in its
        // direction (a rail) or in the one order that fits (the others)
        let reach = self.reach;
        let fits = |curve: &Curve, over: Extent1d, [p, q]: [usize; 2]| {
            let near = |s: f64, i: usize| {
                pts.get(i)
                    .is_some_and(|x| x.distance(curve.point(s)) <= reach)
            };
            near(over.min(), p) && near(over.max(), q)
        };
        let mut ends = Vec::with_capacity(plan.len());
        for (curve, over, _, tx, [p, q], directed) in &plan {
            budget.charge(1)?;
            let ahead = fits(curve, *over, [*p, *q]);
            let back = !*directed && fits(curve, *over, [*q, *p]);
            match (ahead, back) {
                (true, false) if p != q => ends.push([*p, *q]),
                (false, true) if p != q => ends.push([*q, *p]),
                _ => return Err(refuse_at(*tx)),
            }
        }
        // the vertices: the lune's, `e0` at the cap's vertex (its spoke starts there), and
        // each further valley's
        let e0 = self.vertex_at(at, e0p, Some(face_s), budget)?;
        let mut ids = vec![w, a_v, b_v, e0];
        for &p in pts.get(4..).unwrap_or_default() {
            let id = self.draft.add_vertex(VertexRecord::new(p))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            ids.push(id);
        }
        // t2 1218zz96: `e0` may be a vertex already there (`vertex_at`): each edge's two
        // vertices again distinct and within the reach of its curve's ends
        for ((curve, over, _, tx, ..), [p, q]) in plan.iter().zip(&ends) {
            let (Some(&p), Some(&q)) = (ids.get(*p), ids.get(*q)) else {
                return Err(refuse_at(*tx));
            };
            let near = |id: VertexId, s: f64| {
                self.draft
                    .vertex(id)
                    .is_some_and(|v| v.point().distance(curve.point(s)) <= reach)
            };
            if p == q || !near(p, over.min()) || !near(q, over.max()) {
                return Err(refuse_at(*tx));
            }
        }
        let mut made = Vec::with_capacity(plan.len());
        for ((curve, over, r, tx, ..), [p, q]) in plan.into_iter().zip(ends) {
            let (Some(&p), Some(&q)) = (ids.get(p), ids.get(q)) else {
                return Err(refuse_at(tx));
            };
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                [p, q],
            ))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            if let Some(r) = &r {
                self.sampled(id, r);
            }
            made.push(id);
        }
        let surface = self
            .draft
            .face(face_s)
            .ok_or(InsertError::Loop { face: face_s })?
            .record()
            .surface
            .clone();
        // each piece's rail's use on the kept support
        let mut uses = Vec::with_capacity(pieces.len());
        for p in &pieces {
            let (geom, bound) = on_net(
                &surface,
                p.rail().curve(),
                p.rail().over(),
                self.res,
                self.tol,
                budget,
                self.stop,
            )
            .ok_or(InsertError::Loop { face: face_s })??;
            uses.push((geom, bound));
        }
        let mut uses = uses.into_iter();
        let mut use_of = |id: EdgeId| {
            let (geom, bound) = uses.next().ok_or_else(refuse)?;
            let mut u = EdgeUse::new(id, Sense::Forward, geom);
            u.bound = bound;
            Ok::<_, InsertError>(u)
        };
        let [rail, section, cut, arc, ..] = made[..] else {
            return Err(refuse());
        };
        let rail_use = use_of(rail)?;
        let mut next = Vec::with_capacity(nexts.len());
        // the further valleys' edges follow the head's four, each's in plan order
        let mut at = 4;
        for (pt, arc, shared) in &spans {
            let w = ids.get(*pt).copied().ok_or_else(refuse)?;
            let base = at;
            let made_x = |k: usize| made.get(base + k).copied().ok_or_else(refuse);
            let n = match (shared, arc) {
                // the piece past's section stands for the piece before's too
                (Some(area), _) => {
                    let (rail, section, cut) = (made_x(0)?, made_x(1)?, made_x(2)?);
                    at += 3;
                    self.feet_shared.push((edge, *area));
                    NextMade {
                        w,
                        before: section,
                        arc: None,
                        rail,
                        section,
                        cut,
                        rail_use: use_of(rail)?,
                    }
                }
                (None, Some(_)) => {
                    let rail = made_x(2)?;
                    let n = NextMade {
                        w,
                        before: made_x(0)?,
                        arc: Some(made_x(1)?),
                        rail,
                        section: made_x(3)?,
                        cut: made_x(4)?,
                        rail_use: use_of(rail)?,
                    };
                    at += 5;
                    n
                }
                (None, None) => return Err(refuse()),
            };
            next.push(n);
        }
        Ok(CapMade {
            e0,
            rail,
            section,
            cut,
            arc,
            rail_use,
            rest: CapRest::Far(fm),
            next,
        })
    }

    /// Row PF5338 s4e3c-3: face `f`'s end `k`, where the cap cuts both sections of its
    /// valley's lune: its section's edge, the cap's cut's edge and the cut ([`FarMade`]),
    /// the end's two ribs from `w` to the rail's end on the cap.
    pub(super) fn far_step(&self, f: &BlendFace, k: usize) -> Option<(EdgeId, EdgeId, Rib)> {
        let (t, _) = valley_end(f, k)?;
        let cut = valley_cap(f, k)?.far()?.cut().clone();
        let v = self
            .valleys
            .iter()
            .find(|v| f.covers(v.edge) && v.t.to_bits() == t.to_bits())?;
        let m = v.far?;
        Some((m.section, m.cut, cut))
    }

    /// Row PF5338 s4e3b: the uses face `f`'s rail `j` adds to its support beside the lune
    /// a cap cuts in part ([`CapMade`]), along the run, with their end vertices along the
    /// run, and whether they come before the face's own (the cap at the run's start): the
    /// cap-side piece's rail on the kept rail's support (s4e3c-2: each piece's of a chain of
    /// valleys inside the cap, in turn), the line from the fold to the kept foot on the
    /// folded one. `None` where `f` has no such end.
    pub(super) fn valley_cap_use(
        &mut self,
        chain: usize,
        f: &BlendFace,
        j: usize,
        budget: &mut Budget,
    ) -> Result<Option<CapUses>, InsertError> {
        let Some(i) = self.valley_cap(chain, f, budget)? else {
            return Ok(None);
        };
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let Some((piece, Some(made))) = &v.cap else {
            return Err(InsertError::Full);
        };
        let kept = usize::from(piece.side() == LuneSide::Near) + 1;
        let (w, foot) = (
            v.verts[0],
            v.verts.get(kept).copied().ok_or(InsertError::Full)?,
        );
        let before = piece.end() == 0;
        // from the lune toward the cap
        let (mut uses, [x, y]) = match &made.rest {
            _ if j == piece.support() => (
                std::iter::once(&made.rail_use)
                    .chain(made.next.iter().map(|n| &n.rail_use))
                    .cloned()
                    .collect::<Vec<_>>(),
                [w, made.e0],
            ),
            CapRest::Sliver { k, line_use, .. } => (vec![line_use.clone()], [foot, *k]),
            // s4e3c-3: the far piece's rail on the folded support starts on the cap itself
            CapRest::Far(_) => return Ok(None),
        };
        // along the run: the cap at its start comes first
        if before {
            uses.reverse();
        }
        let ends = if before { [y, x] } else { [x, y] };
        Ok(Some((uses, ends, before)))
    }

    /// Row PF5338 s4e3b: each cap that cuts a lune in part: its vertex, the round's edge,
    /// its chain of ribs from the kept rail's end (the cap's cut of the cap-side piece, the
    /// cap's arc on the sphere, the sliver's line on the cap to the fold; s4e3c-2: from the
    /// last piece of a chain of valleys inside the cap, each piece's cut and the cap's arc
    /// on each lune in turn) and its spokes' feet in the run's support order (the rail's end
    /// and the fold).
    pub(super) fn valley_cap_chains(&self) -> Vec<(VertexId, EdgeId, Vec<EdgeId>, [Point3; 2])> {
        let point = |id: VertexId| self.draft.vertex(id).map(scx_brep::Vertex::point);
        self.valleys
            .iter()
            .filter_map(|v| {
                let (piece, Some(m)) = v.cap.as_ref()? else {
                    return None;
                };
                // the chain's last rib and its foot: the sliver's line on the cap to the
                // fold, or (s4e3c-3) the far piece's cut to its rail's end
                let (last, end) = match &m.rest {
                    CapRest::Sliver { k, lines, .. } => (lines[0], *k),
                    CapRest::Far(far) => (far.cut, far.e1),
                };
                let (e0, k) = (point(m.e0)?, point(end)?);
                let feet = if piece.support() == 0 {
                    [e0, k]
                } else {
                    [k, e0]
                };
                // from `e0`: the last piece's cut, then back along the chain each lune's arc
                // and the piece before's cut
                let mut ribs = Vec::with_capacity(3 + 2 * m.next.len());
                for n in m.next.iter().rev() {
                    ribs.push(n.cut);
                    ribs.extend(n.arc);
                }
                ribs.extend([m.cut, m.arc, last]);
                Some((piece.vertex?, v.edge, ribs, feet))
            })
            .collect()
    }

    /// Puts each support's held uses ([`HeldUses`]) in place of its one use of the old
    /// edge, in turn along the run, with the uses between two pieces' feet on the folded
    /// support ([`Insert::valley_gap`]) between them. Where the run's pieces between seams
    /// have taken the old use's place already (a round rolling over its support's seams
    /// between its valleys, E134 on F21: [`Insert::splice_piece`]), each connected stretch
    /// of held uses is spliced into the gap it fills instead.
    pub(super) fn put_valley_uses(
        &mut self,
        held: Vec<HeldUses>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let mut groups: Vec<Vec<HeldUses>> = Vec::new();
        for h in held {
            match groups.iter_mut().find(|g| {
                g.first()
                    .is_some_and(|x| (x.support, x.old) == (h.support, h.old))
            }) {
                Some(g) => g.push(h),
                None => groups.push(vec![h]),
            }
        }
        for group in groups {
            let Some(first) = group.first() else { continue };
            let (support, old, against, olds) =
                (first.support, first.old, first.against, first.olds);
            // the stretches of uses, each with its end vertices
            let mut runs: Vec<(Vec<EdgeUse>, [VertexId; 2])> = Vec::new();
            let mut at: Option<(VertexId, Option<Point2>)> = None;
            for h in group {
                budget.charge(1)?;
                let gap = at.filter(|(to, _)| *to != h.ends[0]);
                let lune = gap.is_some_and(|(to, _)| {
                    self.valleys
                        .iter()
                        .any(|v| v.verts[1] == to && v.verts[2] == h.ends[0])
                });
                let uv_last = h.news.last().and_then(|u| use_end(u, true));
                match (gap, runs.last_mut()) {
                    // a lune's feet: the uses between them
                    (Some((to, uv_to)), Some(run)) if lune => {
                        let uv_from = h.news.first().and_then(|u| use_end(u, false));
                        let (Some(a), Some(b)) = (uv_to, uv_from) else {
                            return Err(InsertError::Loop { face: support });
                        };
                        let gap = self.valley_gap(support, [to, h.ends[0]], [a, b], budget)?;
                        run.0.extend(gap);
                        run.0.extend(h.news);
                        run.1[1] = h.ends[1];
                    }
                    // end to end
                    (None, Some(run)) => {
                        run.0.extend(h.news);
                        run.1[1] = h.ends[1];
                    }
                    // the first, or past a gap another piece fills
                    _ => runs.push((h.news, h.ends)),
                }
                at = Some((h.ends[1], uv_last));
            }
            match &runs[..] {
                [(news, _)] if self.uses(support, old) => {
                    self.replace_use(support, old, news, against)?;
                }
                _ => {
                    // a stretch ending (or starting) at a lune's foot whose other foot a
                    // spliced piece's use already holds: the uses between the feet first
                    for run in &mut runs {
                        self.gap_to_spliced(support, run, budget)?;
                    }
                    // each stretch joins the old edge's vertex at the run's end whose gap in
                    // the loop it fills (`splice_piece`'s gaps: from `join` or one end to the
                    // other end)
                    for (news, ends) in &runs {
                        let join = self
                            .gap_join(support, *ends, olds)
                            .ok_or(InsertError::Loop { face: support })?;
                        self.splice_piece(support, news, *ends, join)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Which of the old edge's vertices `olds` the gap in `support`'s loop that a stretch
    /// from `p0` to `p1` fills runs from or to, as [`Insert::splice_piece`] reads its gaps
    /// (consecutive uses from `p0` or the join to `p1`, from `p0` to the join, or the same
    /// the other way): the one vertex for which exactly one gap fits. `None` otherwise.
    fn gap_join(
        &self,
        support: FaceId,
        [p0, p1]: [VertexId; 2],
        olds: [VertexId; 2],
    ) -> Option<VertexId> {
        let rec = self.draft.face(support)?.record();
        let span = |u: &EdgeUse| {
            let [a, b] = self.draft.edge(u.edge)?.ends();
            Some(if u.sense == Sense::Forward {
                [a, b]
            } else {
                [b, a]
            })
        };
        let fits = |join: VertexId| {
            let mut n = 0;
            for l in &rec.loops {
                let k = l.uses.len();
                for i in 0..k {
                    let (Some(u), Some(w)) = (l.uses.get(i), l.uses.get((i + 1) % k)) else {
                        continue;
                    };
                    let (Some([_, a]), Some([b, _])) = (span(u), span(w)) else {
                        continue;
                    };
                    let hit = a != b
                        && (((a == p0 || a == join) && b == p1)
                            || (a == p0 && b == join)
                            || ((a == p1 || a == join) && b == p0)
                            || (a == p1 && b == join));
                    n += usize::from(hit);
                }
            }
            n == 1
        };
        match olds.map(fits) {
            [true, false] => Some(olds[0]),
            [false, true] => Some(olds[1]),
            _ => None,
        }
    }

    /// A stretch of held uses on `support` (its uses and end vertices) that ends at a lune's
    /// near foot whose far foot a use already in the support's loop holds (a piece spliced
    /// at a seam, [`Insert::splice_piece`]), or starts at a far foot whose near foot one
    /// holds: the uses between the feet ([`Insert::valley_gap`]) added at that end.
    fn gap_to_spliced(
        &mut self,
        support: FaceId,
        run: &mut (Vec<EdgeUse>, [VertexId; 2]),
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face: support };
        // the uv at vertex `v` of a use in the support's loop
        let uv_in_loop = |this: &Self, v: VertexId| {
            let rec = this.draft.face(support)?.record();
            rec.loops.iter().flat_map(|l| &l.uses).find_map(|u| {
                let ends = this.draft.edge(u.edge)?.ends();
                let k = ends.iter().position(|x| *x == v)?;
                use_end(u, k == 1)
            })
        };
        let feet: Vec<[VertexId; 2]> = self
            .valleys
            .iter()
            .filter(|v| v.shared.is_none())
            .map(|v| [v.verts[1], v.verts[2]])
            .collect();
        for [pa, pb] in feet {
            budget.charge(1)?;
            if run.1[1] == pa
                && let Some(b) = uv_in_loop(self, pb)
            {
                let a = run
                    .0
                    .last()
                    .and_then(|u| use_end(u, true))
                    .ok_or_else(|| bad.clone())?;
                let gap = self.valley_gap(support, [pa, pb], [a, b], budget)?;
                run.0.extend(gap);
                run.1[1] = pb;
            } else if run.1[0] == pb
                && let Some(a) = uv_in_loop(self, pa)
            {
                let b = run
                    .0
                    .first()
                    .and_then(|u| use_end(u, false))
                    .ok_or_else(|| bad.clone())?;
                let mut gap = self.valley_gap(support, [pa, pb], [a, b], budget)?;
                gap.append(&mut run.0);
                run.0 = gap;
                run.1[0] = pa;
            }
        }
        Ok(())
    }

    /// The uses on folded support `support` from the near piece's foot to the far piece's
    /// (`feet`, at `uv` on it): the lines to the fold and on from it where the lune has a
    /// sliver, else the arc.
    fn valley_gap(
        &mut self,
        support: FaceId,
        feet: [VertexId; 2],
        uv: [Point2; 2],
        budget: &mut Budget,
    ) -> Result<Vec<EdgeUse>, InsertError> {
        let bad = InsertError::Loop { face: support };
        let i = self
            .valleys
            .iter()
            .position(|v| v.verts[1] == feet[0] && v.verts[2] == feet[1])
            .ok_or_else(|| bad.clone())?;
        let (lune, edge) = {
            let v = self.valleys.get(i).ok_or_else(|| bad.clone())?;
            (v.lune, v.edge)
        };
        let surface = self
            .draft
            .face(support)
            .ok_or_else(|| bad.clone())?
            .record()
            .surface
            .clone();
        let res_mm = self.res.zone().mm();
        // the arc first, with the rails' ends, so its ends are covered with theirs
        let (arc, over) = self.valley_arc(i)?;
        // the fold: where the straight run in the support's uv from foot to foot crosses
        // the knot line
        let k_uv = fold_at(&lune, uv).ok_or_else(|| bad.clone())?;
        let k = surface.point(k_uv);
        let mut out = Vec::with_capacity(2);
        if lune.off(k) > res_mm {
            let n = lune.side_normal().ok_or_else(|| bad.clone())?;
            // the fold lies on the arc's plane: the support's cut by it
            if !((k - lune.centre).dot(n).abs() <= res_mm) {
                return Err(bad);
            }
            let kv = self.draft.add_vertex(VertexRecord::new(k))?;
            self.draft.derive(kv, Origin::Edge(edge))?;
            let mut lines = Vec::with_capacity(2);
            for (p, q, ends) in [
                (lune.feet[0], k, [feet[0], kv]),
                (k, lune.feet[1], [kv, feet[1]]),
            ] {
                let line = Curve::Line(Line::through(p, q).map_err(|_| bad.clone())?);
                let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
                let id = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: line.clone(),
                        interval: unit,
                    },
                    ends,
                ))?;
                self.draft.derive(id, Origin::Edge(edge))?;
                let (geom, bound) =
                    on_net(&surface, &line, unit, self.res, self.tol, budget, self.stop)
                        .ok_or_else(|| bad.clone())??;
                let mut u = EdgeUse::new(id, Sense::Forward, geom);
                u.bound = bound;
                out.push(u);
                lines.push(id);
            }
            let [l0, l1] = lines[..] else {
                return Err(bad);
            };
            if let Some(v) = self.valleys.get_mut(i) {
                v.sliver = Some(Sliver {
                    lines: [l0, l1],
                    support,
                });
            }
        } else {
            let (geom, bound) = on_net(&surface, &arc, over, self.res, self.tol, budget, self.stop)
                .ok_or_else(|| bad.clone())??;
            let id = self
                .valleys
                .get(i)
                .and_then(|v| v.arc)
                .ok_or_else(|| bad.clone())?;
            let mut u = EdgeUse::new(id, Sense::Forward, geom);
            u.bound = bound;
            out.push(u);
        }
        Ok(out)
    }

    /// The arc of lune `i` from `pa` to `pb` (in the plane through the centre and the feet)
    /// and its range, its edge made the first time.
    fn valley_arc(&mut self, i: usize) -> Result<(Curve, Extent1d), InsertError> {
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let (lune, [_, pa, pb], edge) = (v.lune, v.verts, v.edge);
        let bad = InsertError::Rib { vertex: pa };
        let n = lune.side_normal().ok_or_else(|| bad.clone())?;
        let frame =
            Frame::new(lune.centre, n, lune.feet[0] - lune.centre).ok_or_else(|| bad.clone())?;
        let circle = Circle::new(frame, Length::from_mm(lune.radius), Sense::Forward)
            .map_err(|_| bad.clone())?;
        let x = (lune.feet[1] - lune.centre).dot(frame.x().as_vec());
        let y = (lune.feet[1] - lune.centre).dot(frame.y().as_vec());
        let over = Extent1d::new(0.0, scx_num::fmath::atan2(y, x)).ok_or_else(|| bad.clone())?;
        let arc = Curve::Circle(circle);
        if v.arc.is_none() {
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: arc.clone(),
                    interval: over,
                },
                [pa, pb],
            ))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            if let Some(v) = self.valleys.get_mut(i) {
                v.arc = Some(id);
            }
        }
        Ok((arc, over))
    }

    /// Each lune's face on its ball's sphere, bounded by the two sections and the arc, and
    /// its sliver's face on the arc's plane where it has one. Returns the faces made, the
    /// lune's with its edge.
    pub(super) fn add_lunes(
        &mut self,
        budget: &mut Budget,
    ) -> Result<Vec<(FaceId, EdgeId)>, InsertError> {
        let mut made = Vec::with_capacity(self.valleys.len());
        for i in 0..self.valleys.len() {
            budget.charge(1)?;
            if self.valleys.get(i).is_some_and(|v| v.cap.is_some()) {
                made.extend(self.capped_lune(i, budget)?);
                continue;
            }
            // D64 for a whole lune: no face
            if self.valleys.get(i).is_some_and(|v| v.shared.is_some()) {
                continue;
            }
            let (arc, arc_over) = self.valley_arc(i)?;
            let v = self.valleys.get(i).ok_or(InsertError::Full)?;
            let (lune, [w, pa, pb], edge) = (v.lune, v.verts, v.edge);
            let bad = InsertError::Rib { vertex: w };
            let ([Some(near), Some(far)], Some(agrees), Some(arc_id)) = (v.ribs, v.agrees, v.arc)
            else {
                return Err(bad);
            };
            let sliver = v.sliver.as_ref().map(|s| (s.lines, s.support));
            let sphere = lune_sphere(&lune).ok_or_else(|| bad.clone())?;
            let mut pieces = Vec::with_capacity(3);
            for id in [near, arc_id, far] {
                let (curve, over, ends) = self.edge_parts(id).ok_or_else(|| bad.clone())?;
                let (geom, bound) =
                    on_net(&sphere, &curve, over, self.res, self.tol, budget, self.stop)
                        .ok_or_else(|| bad.clone())??;
                pieces.push((id, ends, geom, bound));
            }
            let mut uses = walk(pieces, w).ok_or_else(|| bad.clone())?;
            let near_face = self
                .draft
                .edge(near)
                .and_then(|e| e.fins().next().map(|f| f.face))
                .ok_or_else(|| bad.clone())?;
            if !fit_loop(&mut uses, 0, &sphere) {
                return Err(InsertError::Loop { face: near_face });
            }
            turn_outer(&mut uses, &sphere, near_face)?;
            let [front, back] = self
                .draft
                .face(near_face)
                .ok_or_else(|| bad.clone())?
                .record()
                .sides;
            let sides = if agrees { [front, back] } else { [back, front] };
            let id =
                self.draft
                    .add_face(FaceRecord::new(sphere, sides, vec![LoopRecord::new(uses)]))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            made.push((id, edge));
            // the sliver: on the arc's plane, its normal toward `w` (the side the sphere's
            // outward normal takes there, so the lune's sides)
            if let Some((lines, support)) = sliver {
                let mut n = lune.side_normal().ok_or_else(|| bad.clone())?;
                if (lune.other - lune.centre).dot(n) < 0.0 {
                    n = -n;
                }
                let frame = Frame::new(lune.centre, n, lune.feet[0] - lune.centre)
                    .ok_or_else(|| bad.clone())?;
                let plane = Surface::Plane(Plane::new(frame));
                let mut pieces = Vec::with_capacity(3);
                let mut put = |id: EdgeId, curve: &Curve, over: Extent1d, ends: [VertexId; 2]| {
                    let pc = pcurve_of(curve, &plane, over, self.res)
                        .map_err(|_| InsertError::Loop { face: support })?;
                    pieces.push((
                        id,
                        ends,
                        UseGeom::Pcurve {
                            curve: pc,
                            interval: over,
                        },
                        None,
                    ));
                    Ok::<(), InsertError>(())
                };
                put(arc_id, &arc, arc_over, [pa, pb])?;
                for l in lines {
                    let (curve, over, ends) = self.edge_parts(l).ok_or_else(|| bad.clone())?;
                    put(l, &curve, over, ends)?;
                }
                let mut uses = walk(pieces, pa).ok_or_else(|| bad.clone())?;
                turn_outer(&mut uses, &plane, support)?;
                let id = self.draft.add_face(FaceRecord::new(
                    plane,
                    sides,
                    vec![LoopRecord::new(uses)],
                ))?;
                self.draft.derive(id, Origin::Edge(edge))?;
            }
        }
        Ok(made)
    }

    /// Row PF5338 s4e3b: lune `i`'s faces where a cap cuts it in part ([`CapMade`]): the
    /// lune clipped, on the ball's sphere (the kept section from `w` to the kept foot, the
    /// base on to its cut, the cap's arc to `a`, the cut section back to `w`); the sliver
    /// clipped, on the base's plane (the base, the line on the cap to the fold, the line on
    /// the folded support back to the kept foot); and the cap-side piece, on its net (its
    /// rail from the cap to `w`, its section to `a`, the cap's cut back to the rail's end).
    /// Returns the lune's face and the piece's, each with its edge.
    fn capped_lune(
        &mut self,
        i: usize,
        budget: &mut Budget,
    ) -> Result<Vec<(FaceId, EdgeId)>, InsertError> {
        let v = self.valleys.get(i).ok_or(InsertError::Full)?;
        let (lune, [w, ..], edge) = (v.lune, v.verts, v.edge);
        let bad = InsertError::Rib { vertex: w };
        let Some((piece, Some(m))) = &v.cap else {
            return Err(bad);
        };
        // the kept face's own section ([`Insert::valley_rib`]: the slot of its end's piece)
        let kept = v.ribs.get(usize::from(piece.end() == 0)).copied().flatten();
        let (Some(kept), Some(agrees)) = (kept, v.agrees) else {
            return Err(bad);
        };
        // the lune clipped: four-sided past a kept base, or (s4e3c-3) the sphere's triangle
        // `w`, `a`, `b` where the cap cuts both sections
        let (lune_ids, sliver_ids) = match &m.rest {
            CapRest::Sliver { base, lines, .. } => (
                vec![kept, *base, m.arc, m.section],
                Some([*base, lines[0], lines[1]]),
            ),
            CapRest::Far(_) => (vec![kept, m.arc, m.section], None),
        };
        let kept_face = self
            .draft
            .edge(kept)
            .and_then(|e| e.fins().next().map(|f| f.face))
            .ok_or_else(|| bad.clone())?;
        let [front, back] = self
            .draft
            .face(kept_face)
            .ok_or_else(|| bad.clone())?
            .record()
            .sides;
        let turn = |agrees: bool| if agrees { [front, back] } else { [back, front] };
        // the faces, each on its surface, its edges, its sides and the vertex its loop is
        // walked from: the lune clipped on the sphere as for an uncut lune
        // ([`Insert::add_lunes`]) and the cap-side piece on its net, ending (s4e3c-2) at the
        // next valley's section where there is one
        let sphere = lune_sphere(&lune).ok_or_else(|| bad.clone())?;
        let first = m.next.first().map(|n| n.before);
        let mut faces = vec![
            (sphere, lune_ids, turn(agrees), w),
            (
                piece.surface().clone(),
                [m.rail, m.section, m.cut]
                    .into_iter()
                    .chain(first)
                    .collect(),
                [front, back],
                w,
            ),
        ];
        // s4e3c-2 (item 2): each further valley inside the cap: its lune clipped, the
        // sphere's triangle (the piece before's section from `w` to `b`, the cap's arc, the
        // piece past's section back to `w`), its sides by the piece before's normal along
        // its section as for the first ([`Insert::valley_rib`]), and the piece past it
        let nexts: Vec<&NextValley> =
            std::iter::successors(piece.next(), |x| x.piece().next()).collect();
        if nexts.len() != m.next.len() {
            return Err(bad);
        }
        let mut before: &CapPiece = piece;
        for (j, (x, n)) in nexts.iter().zip(&m.next).enumerate() {
            let s = x.section();
            let mid = s.over().mid();
            let here = before.surface().normal(s.on_blend().point(mid), ABOVE);
            let out = (s.curve().point(mid) - x.lune.centre).normalized();
            let agrees = match (here, out) {
                (Some(h), Some(o)) => Vec3::from(h).dot(o.as_vec()) >= 0.0,
                _ => return Err(InsertError::Side { edge }),
            };
            let sphere = lune_sphere(&x.lune).ok_or_else(|| bad.clone())?;
            // D64's shared foot (item 3): no lune face, the two pieces meet on one section
            if let Some(arc) = n.arc {
                faces.push((sphere, vec![n.before, arc, n.section], turn(agrees), n.w));
            }
            let after = m.next.get(j + 1).map(|q| q.before);
            faces.push((
                x.piece().surface().clone(),
                [n.rail, n.section, n.cut]
                    .into_iter()
                    .chain(after)
                    .collect(),
                [front, back],
                n.w,
            ));
            before = x.piece();
        }
        let mut made = Vec::with_capacity(faces.len());
        for (on, ids, sides, from) in faces {
            let ids_first = ids.first().copied();
            let mut pieces = Vec::with_capacity(ids.len());
            for id in ids {
                let (curve, over, ends) = self.edge_parts(id).ok_or_else(|| bad.clone())?;
                let (geom, bound) =
                    on_net(&on, &curve, over, self.res, self.tol, budget, self.stop)
                        .ok_or_else(|| bad.clone())??;
                pieces.push((id, ends, geom, bound));
            }
            let mut uses = walk(pieces, from).ok_or_else(|| bad.clone())?;
            if !fit_loop(&mut uses, 0, &on) {
                return Err(InsertError::Loop { face: kept_face });
            }
            turn_outer(&mut uses, &on, kept_face)?;
            // a lune's sphere: its sides from the face across its first section (the kept
            // face, or the piece before a further valley), whose use of it runs the other
            // way where the two normals agree (the two FarCut triangles of E134 read the
            // sphere's normal against the far piece's otherwise)
            let sides = match matches!(on, Surface::Sphere(_))
                .then(|| ids_first)
                .flatten()
            {
                Some(r) => {
                    let ours = uses.iter().find(|u| u.edge == r).map(|u| u.sense);
                    let across = self.draft.edge(r).and_then(|e| e.fins().next());
                    let (Some(ours), Some(fin)) = (ours, across) else {
                        return Err(bad);
                    };
                    let theirs = self
                        .draft
                        .face(fin.face)
                        .ok_or_else(|| bad.clone())?
                        .record()
                        .sides;
                    if fin.sense == ours {
                        [theirs[1], theirs[0]]
                    } else {
                        theirs
                    }
                }
                None => sides,
            };
            let id =
                self.draft
                    .add_face(FaceRecord::new(on, sides, vec![LoopRecord::new(uses)]))?;
            self.draft.derive(id, Origin::Edge(edge))?;
            made.push((id, edge));
        }
        let Some(sliver_ids) = sliver_ids else {
            return Ok(made);
        };
        // the sliver: on the base's plane, its normal toward `w` (the lune's sides there)
        let mut n = lune.side_normal().ok_or_else(|| bad.clone())?;
        if (lune.other - lune.centre).dot(n) < 0.0 {
            n = -n;
        }
        let frame =
            Frame::new(lune.centre, n, lune.feet[0] - lune.centre).ok_or_else(|| bad.clone())?;
        let plane = Surface::Plane(Plane::new(frame));
        let mut pieces = Vec::with_capacity(3);
        let mut from = None;
        for id in sliver_ids {
            let (curve, over, ends) = self.edge_parts(id).ok_or_else(|| bad.clone())?;
            let pc = pcurve_of(&curve, &plane, over, self.res).map_err(|_| bad.clone())?;
            from = from.or(Some(ends[0]));
            let geom = UseGeom::Pcurve {
                curve: pc,
                interval: over,
            };
            pieces.push((id, ends, geom, None));
        }
        let mut uses = walk(pieces, from.ok_or_else(|| bad.clone())?).ok_or_else(|| bad.clone())?;
        turn_outer(&mut uses, &plane, kept_face)?;
        let sides = if agrees { [front, back] } else { [back, front] };
        let id = self
            .draft
            .add_face(FaceRecord::new(plane, sides, vec![LoopRecord::new(uses)]))?;
        self.draft.derive(id, Origin::Edge(edge))?;
        Ok(made)
    }

    /// Edge `id`'s curve, interval and ends.
    fn edge_parts(&self, id: EdgeId) -> Option<(Curve, Extent1d, [VertexId; 2])> {
        let e = self.draft.edge(id)?;
        match &e.geometry().shape {
            EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval, e.ends())),
            EdgeShape::Collapsed => None,
        }
    }
}

/// The uv a use starts (or, with `end`, ends) at along its own curve's direction.
fn use_end(u: &EdgeUse, end: bool) -> Option<Point2> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    Some(curve.point(if end { interval.max() } else { interval.min() }))
}

/// An edge, its ends, its use's geometry and bound.
type Piece = (
    EdgeId,
    [VertexId; 2],
    UseGeom,
    Option<Arc<scx_num::cert::Recorded>>,
);

/// One loop from `pieces` (each an edge, its ends, its use's geometry and bound), walked
/// from vertex `from` edge to joined edge back to `from`. `None` where they do not close.
fn walk(mut pieces: Vec<Piece>, from: VertexId) -> Option<Vec<EdgeUse>> {
    let mut uses = Vec::with_capacity(pieces.len());
    let mut here = from;
    while !pieces.is_empty() {
        let k = pieces.iter().position(|p| p.1.contains(&here))?;
        let (id, [a, b], geom, bound) = pieces.swap_remove(k);
        let sense = if a == here {
            here = b;
            Sense::Forward
        } else {
            here = a;
            Sense::Reversed
        };
        let mut u = EdgeUse::new(id, sense, geom);
        u.bound = bound;
        uses.push(u);
    }
    (here == from).then_some(uses)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// t2 1218zu's case: on a sphere of radius 6.1, two great-circle sections from the apex
    /// at azimuths 2e-6 rad apart, each cut 30 degrees from it: the triangle's area by its
    /// spherical excess is 9.97039e-6 mm^2 (half the gap times the chord gives 9.63066e-6,
    /// under it). The bound holds it, within the cap arc's allowance `d^2/2` past it.
    #[test]
    fn a_shared_foot_s_area_bounds_t2_s_spherical_triangle() {
        let (r, phi, az) = (6.1, 30f64.to_radians(), 2e-6);
        let c = Point3::new(0.0, 0.0, 0.0);
        let w = Point3::new(0.0, 0.0, r);
        let at = |t: f64| {
            let (s, k) = (scx_num::fmath::sin(phi), scx_num::fmath::cos(phi));
            Point3::new(
                r * s * scx_num::fmath::cos(t),
                r * s * scx_num::fmath::sin(t),
                r * k,
            )
        };
        let (b, a) = (at(0.0), at(az));
        let got = triangle_area(c, r, [w, b, a]).unwrap();
        let d = a.distance(b);
        // t2 1218zzAB: the reference excess's area, R^2 (2 pi (1 - cos phi) az / (2 pi) less
        // the great-circle sector's), 9.97038945036e-6, a lower bound; the bound adds at
        // most the segment's d^2/2 and the rounding's 8 eps R^2
        let reference = 9.970_389_450_36e-6;
        assert!(
            got >= reference && got <= reference + 0.5 * d * d + 16.0 * f64::EPSILON * r * r,
            "{got}"
        );
    }

    /// t2 1218zzBA's follow-up to [`leaves_off_lune`]: a lune on a ball of radius 6.1 about
    /// the origin, its apex `w` on the z axis, a cap's join `at` on the near section (the
    /// plane `y = 0`) and the lune's other cut 1e-5 toward `+y`; each cut a circle of radius
    /// 0.1 in the plane `z = z(at)`, centred 0.1 along `+x` from `at`, leaving `at` toward
    /// `-y` (off the lune). Kept short of a full turn back to `y = 0` it lies off the lune
    /// all along (`Some(true)`); run on past that turn it comes back across the section
    /// onto the lune's side (`Some(false)`), though its tangent at the join leaves off it;
    /// read from either end of its parameter, the join chosen by the cut's matched ends.
    /// With the other cut within the rounding of the section's plane, or a straight cut
    /// lying in it, nothing decides it (`None`), as with ends that match neither way.
    #[test]
    fn a_cut_off_the_lune_over_its_whole_trim_and_one_turning_back() {
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::Vec2;
        let r = 6.1;
        let c = Point3::new(0.0, 0.0, 0.0);
        let w = Point3::new(0.0, 0.0, r);
        let phi = 0.5_f64;
        let (sp, cp) = (scx_num::fmath::sin(phi), scx_num::fmath::cos(phi));
        let at = Point3::new(r * sp, 0.0, r * cp);
        let lune = ValleyLune {
            centre: c,
            radius: r,
            other: w,
            feet: [Point3::new(r, 0.0, 0.0), Point3::new(r, 2e-5, 0.0)],
            line: scx_surface::blend::KnotLine {
                support: 1,
                axis: ParamAxis::U,
                knot: 0.0,
            },
        };
        let other = Point3::new(at.x, 1e-5, at.z);
        let rho = 0.1;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(at.x + rho, 0.0, at.z), z, x).unwrap();
        let circle =
            Curve::Circle(Circle::new(frame, Length::from_mm(rho), Sense::Forward).unwrap());
        let rib = |curve: Curve, lo: f64, hi: f64| Rib {
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            on_blend: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            on_face: None,
            sampled: None,
            grown: None,
            stands: None,
            standoff: None,
            corner: None,
        };
        let pi = std::f64::consts::PI;
        let reach = 1e-9;
        let mut budget = Budget::unlimited();
        let mut read = |r: &Rib, end: Point3, other: Point3| {
            leaves_off_lune(&lune, at, other, r, end, reach, &mut budget).unwrap()
        };
        // from the join at angle pi on, three quarters of the way round: off the lune
        let short = rib(circle.clone(), pi, 1.8 * pi);
        let short_end = circle.point(1.8 * pi);
        assert_eq!(read(&short, short_end, other), Some(true));
        // on past the turn back to y = 0 at 2 pi: onto the lune's side
        let long = rib(circle.clone(), pi, 2.5 * pi);
        let long_end = circle.point(2.5 * pi);
        assert_eq!(read(&long, long_end, other), Some(false));
        // the same circle read the other way: its join at the parameter's top
        let back = Frame::new(Point3::new(at.x + rho, 0.0, at.z), -z, x).unwrap();
        let reversed =
            Curve::Circle(Circle::new(back, Length::from_mm(rho), Sense::Forward).unwrap());
        let (lo, hi) = (-0.5 * pi, pi);
        assert!(reversed.point(hi).distance(at) < 1e-12);
        assert!(reversed.point(lo).distance(long_end) < 1e-12);
        assert_eq!(read(&rib(reversed, lo, hi), long_end, other), Some(false));
        // the other cut within the rounding of the section's plane (the circle has no
        // recorded accuracy): undecided
        let close = Point3::new(at.x, 1e-15, at.z);
        assert_eq!(read(&short, short_end, close), None);
        // ends matching neither way
        assert_eq!(read(&short, long_end, other), None);
        // a straight cut in the section's plane: undecided
        let flat = Curve::Line(Line::new(at, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let flat_end = flat.point(0.05);
        assert_eq!(read(&rib(flat, 0.0, 0.05), flat_end, other), None);
    }

    /// t2 1218zzBI's false accepts of [`leaves_off_lune`], on the lune of
    /// [`a_cut_off_the_lune_over_its_whole_trim_and_one_turning_back`] (the section is
    /// `y = 0`, `+y` the lune's side): each cut goes onto the lune's side well outside the
    /// join's ball, so each is `Some(false)`.
    /// (1) A clamped cubic Bezier over `[0, 1]` from `at`, offsets `x = t(t - 1/2)(t - 1/4)`,
    /// `y = 0.4 t (0.49996 - t)`, `z = 0`, reach 2e-5: its point at `t = 1/2` is within
    /// 8e-6 of the join, yet at `t = 1/4` it is 0.024996 on the lune's side.
    /// (2) A line from `at + (0, 5e-10, 0)` along `(1, -2e-8, 0)` over `[0, 0.05]`, reach
    /// 1e-9: its start matches the join within reach and its derivative leaves off the lune
    /// all along, yet it stays on the lune's side for 0.025 (3e-10 at 0.01).
    /// (3) The circle of radius 0.1 from the join, run on round past `y = 0` at `2 pi` to
    /// within 6e-10 of the join (inside the reach 1e-9): its far half is on the lune's side.
    #[test]
    fn cuts_onto_the_lune_outside_the_join_s_ball_are_not_off_it() {
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{KnotVector, NurbsCurve};
        let r = 6.1;
        let phi = 0.5_f64;
        let (sp, cp) = (scx_num::fmath::sin(phi), scx_num::fmath::cos(phi));
        let at = Point3::new(r * sp, 0.0, r * cp);
        let lune = ValleyLune {
            centre: Point3::new(0.0, 0.0, 0.0),
            radius: r,
            other: Point3::new(0.0, 0.0, r),
            feet: [Point3::new(r, 0.0, 0.0), Point3::new(r, 2e-5, 0.0)],
            line: scx_surface::blend::KnotLine {
                support: 1,
                axis: ParamAxis::U,
                knot: 0.0,
            },
        };
        let other = Point3::new(at.x, 1e-5, at.z);
        let rib = |curve: Curve, lo: f64, hi: f64| Rib {
            curve,
            over: Extent1d::new(lo, hi).unwrap(),
            on_blend: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            on_face: None,
            sampled: None,
            grown: None,
            stands: None,
            standoff: None,
            corner: None,
        };
        let mut budget = Budget::unlimited();
        let mut read = |cut: &Rib, end: Point3, reach: f64| {
            leaves_off_lune(&lune, at, other, cut, end, reach, &mut budget).unwrap()
        };
        // (1) the Bezier's Bernstein points from its power basis (x: 0, 1/8, -3/4, 1;
        // y: 0, 0.199984, -0.4, 0): b1 = a0 + a1/3, b2 = a0 + 2 a1/3 + a2/3, b3 = sum
        let power = [[0.0, 0.125, -0.75, 1.0], [0.0, 0.199_984, -0.4, 0.0]];
        let bern = power.map(|a| {
            [
                a[0],
                a[0] + a[1] / 3.0,
                a[0] + 2.0 * a[1] / 3.0 + a[2] / 3.0,
                a[0] + a[1] + a[2] + a[3],
            ]
        });
        let points = (0..4)
            .map(|i| [at.x + bern[0][i], at.y + bern[1][i], at.z])
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let bezier = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        assert!(bezier.point(0.5).distance(at) < 8.1e-6);
        assert!(bezier.point(0.25).y > 0.024);
        let bezier_end = bezier.point(1.0);
        assert_eq!(read(&rib(bezier, 0.0, 1.0), bezier_end, 2e-5), Some(false));
        // (2) the line off the section's plane at its matched start
        let line = Curve::Line(
            Line::new(Point3::new(at.x, 5e-10, at.z), Vec3::new(1.0, -2e-8, 0.0)).unwrap(),
        );
        assert!(line.point(0.01).y > 2e-10);
        let line_end = line.point(0.05);
        assert_eq!(read(&rib(line, 0.0, 0.05), line_end, 1e-9), Some(false));
        // (3) the circle near a full turn: its end 6e-10 from the join, the far end
        // matched 9e-10 past it (1.5e-9 from the join, outside the reach)
        let rho = 0.1;
        let frame = Frame::new(
            Point3::new(at.x + rho, 0.0, at.z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let circle =
            Curve::Circle(Circle::new(frame, Length::from_mm(rho), Sense::Forward).unwrap());
        let pi = std::f64::consts::PI;
        let top = 3.0 * pi - 6e-9;
        let back = circle.point(top);
        assert!(back.distance(at) < 1e-9);
        let far = at + (back - at) * 2.5;
        assert!(far.distance(at) > 1e-9 && far.distance(back) <= 1e-9);
        assert_eq!(read(&rib(circle, pi, top), far, 1e-9), Some(false));
    }

    /// t2 1218zz79 (a): a face capped inside lunes at two distinct stations is refused at
    /// the second (end 1's) station, by its edge, end 1 and `Uninserted`; one capped end, or
    /// none, passes.
    #[test]
    fn a_face_capped_at_both_ends_is_refused_at_its_second_station() {
        let edge = EdgeId::from_raw(134);
        let (t0, t1) = (13.958_89, 15.679_23);
        let got = both_ends_capped(edge, [Some((t0, 0)), Some((t1, 1))]);
        assert!(
            matches!(
                got,
                Some(GeomError::ValleyInCap {
                    edge: e,
                    t,
                    end: 1,
                    cause: ValleyCap::Uninserted,
                }) if e == edge && t.to_bits() == t1.to_bits()
            ),
            "{got:?}"
        );
        for one in [[Some((t0, 0)), None], [None, Some((t1, 1))], [None, None]] {
            assert!(both_ends_capped(edge, one).is_none(), "{one:?}");
        }
    }
}
