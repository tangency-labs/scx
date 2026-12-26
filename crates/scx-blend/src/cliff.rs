// Written for solidcorex. Apache-2.0.
//! Cliff joins beyond the plane cliff of row `BL12` (88 row `PT17`): where an asked chain runs
//! through a vertex and an edge not asked there is sharp, the shared section ends on a cliff
//! ([`JoinKind::Cliff`](crate::JoinKind::Cliff)). Two shapes are built here besides
//! `BL12`'s pinched step (in `corner`):
//!
//! - **A tangent cliff** ([`tangent`], rows `SE1g`, `PT17` and `PF4852`): one concave chain
//!   between a plane `S` and a wall `L` runs through the vertex where it touches the convex
//!   rim of a cliff `W` tangentially, its edges there one closed edge or two linked ones (`S`
//!   may be two faces of one plane there, split at the vertex). The rim is one closed edge or
//!   two pieces; `W` a plane, cylinder or cone, one face or two faces of one surface (the
//!   pin's #33487, a boss whose foot touches its plate's rim). Each run on either side is cut
//!   by `W` continued; the two cuts meet on `L`'s rail at the touching point.
//! - **Square cliffs** ([`square`]): two linked concave lines between planes that share no
//!   face (a concave edge running on through a vertex where the notch it lies in turns to the
//!   other side), each run ending on its own plane cliff `W_i` the line crosses squarely. Each
//!   run is cut by its `W_i` as at an end face.
//!
//! The pin builds both by its cliff overflow (`fillet_cliff_overflow`): the fillet runs on
//! past the vertex on the support faces' surfaces continued and is cut at the open end by the
//! end face's plane (`cut_fillet_at_open_end`, refused for an end face that is not planar).
//! scx keeps the cut (planar, or a tangent cliff's wall continued) and builds it where the
//! corner is cut ([`crate::geom`]'s cliff end), so these are classifier rules: the geometry
//! and topology are the plane cliff's. A round of the tangent cliff whose rail overflows `S` lands on the
//! overflow's own refusal (`BL16`), not here.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Closest, Surface};

use crate::{Bend, Corner, Plan};

/// The largest cosine between a cliff `W` and a direction lying in it (the touching chain's
/// tangent), and the largest sine between a square cliff's normal and the line it cuts.
const LIES: f64 = 1e-9;

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// The unit normal of a plane face; `None` for any other face.
fn plane(body: &Brep, f: FaceId) -> Option<Vec3> {
    body.face(f).and_then(|x| match x.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        _ => None,
    })
}

fn concave(plan: &Plan, e: EdgeId) -> bool {
    crate::corner::planned_of(plan, e).map(crate::Planned::bend) == Some(Bend::Concave)
}

/// A tangent cliff ([`tangent`]): the rim's pieces at the vertex and the cliff beside each.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TangentCliff {
    /// The two pieces of the rim that meet at the vertex (one closed rim edge twice).
    pub(crate) rim: [EdgeId; 2],
    /// The cliff beside each piece of the rim, in `rim`'s order: one face, or two faces of
    /// one surface split at the vertex.
    pub(crate) cliffs: [FaceId; 2],
}

impl TangentCliff {
    /// The cliff on the side of the vertex that `e` (a blended edge at it) leaves along:
    /// the cliff of the rim piece leaving the vertex the same way, the two touching there.
    /// `end` names `e`'s end at the vertex where `e` is closed (`0` its start).
    pub(crate) fn beside(&self, body: &Brep, e: EdgeId, v: VertexId, end: usize) -> Option<FaceId> {
        let [a, b] = self.cliffs;
        if a == b {
            return Some(a);
        }
        let d = leaving_at(body, e, v, end)?;
        let mut found = None;
        for (r, c) in self.rim.iter().zip(self.cliffs) {
            let t = leaving_at(body, *r, v, 0)?;
            if t.dot(d) > 0.0 {
                if found.is_some() {
                    return None;
                }
                found = Some(c);
            }
        }
        found
    }
}

/// The unit direction `e` leaves `v` along, from its start where it is closed and `end` is
/// `0`, from its end otherwise.
pub(crate) fn leaving_at(body: &Brep, e: EdgeId, v: VertexId, end: usize) -> Option<Vec3> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let [s, t] = edge.ends();
    if s == v && (t != v || end == 0) {
        curve
            .tangent_dir(interval.min(), Approach::Above)
            .map(Vec3::from)
    } else if t == v {
        curve
            .tangent_dir(interval.max(), Approach::Below)
            .map(|d| -Vec3::from(d))
    } else {
        None
    }
}

/// Whether a cliff join is a tangent cliff (the module docs).
pub(crate) fn tangent(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    tangent_cliff(body, plan, corner).is_some()
}

/// A tangent cliff (the module docs; the pin's `tangent_cliff_join`, #33487, tangency-labs
/// solidcore#3466): the blended edges one closed edge or two that run on into each other,
/// concave; every other edge at the vertex smooth (one face on both sides, or two faces of one
/// surface: a periodic face's seam, a wall or a cliff split at the vertex), except the rim:
/// two pieces running on into each other there (or one closed edge), touching the blended
/// edges, each between a face of a blended edge (a support `S`, planes all parallel) and a
/// cliff `W` (no face of a blended edge). The cliff is a plane or a cylinder or cone (the
/// pin's `ContinuedWall`), the two pieces' cliffs one face or two faces of one surface with
/// the material on one side, meeting `S` at an angle at the vertex. Each blended edge has
/// one face among the supports; its other faces (`L`, the wall) are bounded at the vertex
/// only by smooth edges. `None` where the join is none.
pub(crate) fn tangent_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> Option<TangentCliff> {
    let v = corner.vertex();
    let blended = corner.blended();
    if blended.iter().any(|&e| !concave(plan, e)) {
        return None;
    }
    // the blended edges' ends at `v`: a closed edge gives both of its ends
    let ends = |e: EdgeId| {
        body.edge(e)
            .map_or(0, |x| x.ends().iter().filter(|&&w| w == v).count())
    };
    match blended {
        [e] if ends(*e) == 2 => {}
        [a, b] if a != b && ends(*a) == 1 && ends(*b) == 1 => {
            if !crate::chain::touch(body, *a, *b, v).unwrap_or(false) {
                return None;
            }
        }
        _ => return None,
    }
    let mut each = Vec::new();
    for &e in blended {
        let f = faces_on(body, e)?;
        if f.len() != 2 {
            return None;
        }
        each.push(f);
    }
    let on_blended = |f: FaceId| each.iter().any(|fs| fs.contains(&f));
    let at = body.vertex(v)?.point();
    let res = body.resolution();
    // the rim's pieces (the sharp edges), each with its support and its cliff
    let mut rim: Vec<(EdgeId, FaceId, FaceId)> = Vec::new();
    for &o in corner.others() {
        let f = faces_on(body, o)?;
        let (f0, f1) = match f[..] {
            [_] => continue,
            [f0, f1] => (f0, f1),
            _ => return None,
        };
        if smooth(body, f0, f1, at, res)? {
            continue;
        }
        let (s, w) = match (on_blended(f0), on_blended(f1)) {
            (true, false) => (f0, f1),
            (false, true) => (f1, f0),
            _ => return None,
        };
        if !rim.iter().any(|r| r.0 == o) {
            rim.push((o, s, w));
        }
    }
    let ((left, s0, w0), (right, s1, w1)) = match rim[..] {
        [one] if ends(one.0) == 2 => (one, one),
        [a, b] => (a, b),
        _ => return None,
    };
    if left != right && !crate::chain::touch(body, left, right, v).unwrap_or(false) {
        return None;
    }
    if !crate::chain::touch(body, *blended.first()?, left, v).unwrap_or(false) {
        return None;
    }
    // each blended edge on one support; the supports planes, parallel
    if each
        .iter()
        .any(|fs| fs.iter().filter(|f| [s0, s1].contains(f)).count() != 1)
    {
        return None;
    }
    let (n0, n1) = (plane(body, s0)?, plane(body, s1)?);
    if n0.cross(n1).length() > LIES {
        return None;
    }
    // the cliff a wall that continues as itself; two cliffs one surface, the material on
    // one side
    let n_w = wall_outward(body, w0, at)?;
    if w0 != w1 {
        let (a, b) = (body.face(w0)?, body.face(w1)?);
        let over = a.bounding_box()?.union(b.bounding_box()?);
        if !scx_surface::same_surface(a.surface(), b.surface(), &over, res)
            || wall_outward(body, w1, at)?.dot(n_w) <= 0.0
        {
            return None;
        }
    }
    // the cliff meets the supports at an angle
    if n0.cross(n_w).length() <= LIES {
        return None;
    }
    Some(TangentCliff {
        rim: [left, right],
        cliffs: [w0, w1],
    })
}

/// Whether the edge between faces `f0` and `f1` through `at` is smooth for a tangent cliff:
/// the two faces one surface (a seam where a surface is split), the material on one side.
/// `None` where a face is missing.
fn smooth(body: &Brep, f0: FaceId, f1: FaceId, at: Point3, res: Resolution) -> Option<bool> {
    let (a, b) = (body.face(f0)?, body.face(f1)?);
    let over = a.bounding_box()?.union(b.bounding_box()?);
    if !scx_surface::same_surface(a.surface(), b.surface(), &over, res) {
        return Some(false);
    }
    Some(match (outward_at(body, f0, at), outward_at(body, f1, at)) {
        (Some(x), Some(y)) => x.dot(y) > 0.0,
        _ => false,
    })
}

/// The unit normal of face `f` away from the material at the foot of `at` on its surface, for
/// a plane, cylinder or cone (the pin's `ContinuedWall::of`: a wall that continues as
/// itself); `None` for any other face, or at a cone's apex.
fn wall_outward(body: &Brep, f: FaceId, at: Point3) -> Option<Vec3> {
    let face = body.face(f)?;
    if !matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return None;
    }
    outward_at(body, f, at)
}

/// The unit normal of an analytic face `f` away from the material at the foot of `at`.
pub(crate) fn outward_at(body: &Brep, f: FaceId, at: Point3) -> Option<Vec3> {
    outward_on(body, f, body.face(f)?.surface(), at)
}

/// [`outward_at`] with the face `f` read as `s`, whose natural side is the side of the face's own
/// surface (a net's plane, cylinder or cone: [`crate::flat::read_as`]).
pub(crate) fn outward_on(body: &Brep, f: FaceId, s: &Surface, at: Point3) -> Option<Vec3> {
    let uv = match s {
        Surface::Plane(p) => match p.closest(at) {
            Closest::One(foot) => foot.at,
            _ => return None,
        },
        Surface::Cylinder(c) => match c.closest(at) {
            Closest::One(foot) => foot.at,
            _ => return None,
        },
        Surface::Cone(c) => match c.closest(at) {
            Closest::One(foot) => foot.at,
            _ => return None,
        },
        Surface::Sphere(c) => match c.closest(at) {
            Closest::One(foot) => foot.at,
            _ => return None,
        },
        Surface::Torus(c) => match c.closest(at) {
            Closest::One(foot) => foot.at,
            _ => return None,
        },
        _ => return None,
    };
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    crate::chain::outward(body, f, n)
}

/// Whether a cliff join is two square cliffs (the module docs): two linked concave lines
/// between planes, sharing no face; each line's two faces bounded at the vertex by one other
/// edge apiece, both onto one plane `W_i` that is not a face of either line and that the line
/// crosses squarely; and no other edge.
pub(crate) fn square(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| !concave(plan, e) || !crate::corner::plane_round(body, e))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    if fa.iter().any(|f| fb.contains(f)) {
        return false;
    }
    let mut used = 0;
    for (e, sides) in [(*a, &fa), (*b, &fb)] {
        // the other edges bounding this line's faces, each onto the one cliff
        let mut cliff = None;
        let mut bounded = Vec::new();
        for &o in others {
            let Some(f) = faces_on(body, o) else {
                return false;
            };
            let [f0, f1] = f[..] else {
                continue;
            };
            let w = match (sides.contains(&f0), sides.contains(&f1)) {
                (true, false) => f1,
                (false, true) => f0,
                (false, false) => continue,
                (true, true) => return false,
            };
            if fa.contains(&w) || fb.contains(&w) || cliff.is_some_and(|c| c != w) {
                return false;
            }
            cliff = Some(w);
            bounded.push(if w == f1 { f0 } else { f1 });
        }
        bounded.sort_unstable();
        bounded.dedup();
        let Some(w) = cliff else {
            return false;
        };
        if bounded.len() != 2 || bounded != *sides {
            return false;
        }
        used += 2;
        let Some(n) = plane(body, w) else {
            return false;
        };
        let Some(EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        }) = body.edge(e).map(|x| x.shape().clone())
        else {
            return false;
        };
        let Some(d) = line.direction().normalized() else {
            return false;
        };
        if Vec3::from(d).cross(n).length() > LIES {
            return false;
        }
    }
    used == others.len()
}
