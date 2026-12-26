// Written for solidcorex. Apache-2.0.
//! A sphere's seam that ends inside a closed round's band (the pin's `seams_short_of_rails`
//! and `seam_point_farthest_from_plane`, `fillet_corner/topology/join.rs`, solidcraft#21940;
//! row `PF1`).
//!
//! A closed edge rounded whole meets itself at its one vertex `v`, a Join (or a closed chain's
//! two links meet there, a rim split into two edges, row `PF1599`). Where the one other
//! edge there is a seam of the round's support `F` (both its fins on `F`), `F` a sphere, that
//! runs from `v` to a pole (a vertex on the sphere's axis no other edge reaches but the pole's
//! collapsed one, where the body records one), and
//! the round's other support `G` is a plane, the seam may lie wholly inside the band the round
//! takes off `F`: the round's contact line on `F` never crosses it, and nothing stands between
//! the round's ends there. The seam then goes with the band, and so do the pole's edge and
//! vertex; the rail on `F` is a whole closed curve.
//!
//! **Decided exactly.** The seam is an arc of a great circle of the sphere, less than half a
//! turn. The ball touching `F` at a point and touching `G` grows with the point's distance `h`
//! from `G`'s plane (`h r / (r - h)` for a nub as for a socket), so the largest ball along the
//! seam is the one at the arc's point farthest from the plane ([`farthest_from_plane`], in
//! closed form). The seam lies inside the band exactly where that ball is smaller than the
//! round's: the round's ball touching `F` there, its centre `p + R m` (`m` `F`'s normal toward
//! the ball), reaches past the plane, `|n_G . (p + R m - o)| < R`. The pin finds the same
//! answer by bisecting the ball's radius (`ball_touching_with`, 100 steps); here it is one
//! comparison. A point on `G`'s plane (within the body's zone) is not inside the band, as the
//! pin's `on_g`.
//!
//! **Only these supports.** The pin reads the seam of a sphere against a plane only, and so
//! does this. A seam that runs over the sphere's top and back down reaches the contact line
//! and stays a side edge, unless (row `PF1100`) the seam runs on over the top in pieces that
//! meet outside the band, each meeting a point where another face only touches the sphere
//! (kept as a loop of that face's collapsed edge) or, in a body that records no touch there
//! (row `PF1599`: the pin's own Boolean records none), a vertex that goes with the seam.
//!
//! **Through a hole** (row `PF2896`). A hole outside the band that the seam runs through
//! over the top (a drill down through a socket's top) cuts it in pieces that end on the
//! hole's loop: `F`'s loop runs from one piece along the hole's edges to the next. With the
//! seam's ends inside the band and the hole's vertices where the pieces end outside it, the
//! seam goes as over a touch, and the hole's edges, left in `F`'s loop with the rim's, become
//! a loop of their own ([`split_holes`]), placed against the rail once it is written
//! ([`place_holes`]). The pin keeps the seam there (its `seams_short_of_rails` reads only a
//! seam from the vertex straight to a pole) and takes off the same ring.
//!
//! **Cost.** Only a closed edge's corner with one other edge reads it: a few edge and face
//! lookups and one closed form; through a hole, one walk along `F`'s loop per mouth, and
//! the loop split and placed once by its vertices.

use scx_brep::pcurve::moved_by_periods;
use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, FaceSide, LoopRecord, UseGeom, VertexId,
};
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::Bend;

/// A seam inside a closed round's band, and what goes with it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ShortSeam {
    /// The seam: the piece at the round's vertex.
    pub(crate) seam: EdgeId,
    /// The seam's other pieces, over the sphere's top (row `PF1100`).
    pub(crate) more: Vec<EdgeId>,
    /// The sphere face it lies on, both fins.
    pub(crate) face: FaceId,
    /// The pole it ends at.
    pub(crate) pole: VertexId,
    /// The pole's collapsed edges.
    pub(crate) collapsed: Vec<EdgeId>,
    /// Where the seam's pieces meet over the top, outside the band: each vertex and the
    /// collapsed edge of the other face that touches the sphere there. The sphere keeps it
    /// as a loop of that edge alone.
    pub(crate) touches: Vec<(VertexId, EdgeId)>,
    /// Where the seam's pieces meet over the top, outside the band, with no other face's
    /// edge there (a body that records no touch, as the pin's own Boolean leaves it): the
    /// vertex goes with the seam.
    pub(crate) joints: Vec<VertexId>,
    /// Where a hole outside the band cuts the seam over the top (row `PF2896`): the vertex
    /// where one piece ends on the hole's loop and the one where the next leaves it. Both
    /// stay, on the hole's loop, which becomes a loop of its own once the seam goes.
    pub(crate) mouths: Vec<[VertexId; 2]>,
}

/// The seams at `v` that lie inside the band the round of the closed edge `e` (of bend
/// `bend` and radius `radius`) takes off its sphere support: at most one, the corner's one
/// other edge. Empty everywhere else (module docs).
pub(crate) fn short_seams(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    bend: Bend,
    radius: f64,
) -> Vec<ShortSeam> {
    match others {
        &[seam] => short_of_rails(body, v, e, seam, bend, radius)
            .into_iter()
            .collect(),
        _ => Vec::new(),
    }
}

/// `seam` at `v` where it lies inside the band of the round of `e` (module docs).
fn short_of_rails(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    seam: EdgeId,
    bend: Bend,
    radius: f64,
) -> Option<ShortSeam> {
    let edge = body.edge(e)?;
    let s = body.edge(seam)?;
    let supports: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let on: Vec<FaceId> = s.fins().map(|f| f.face).collect();
    let (&[a, b], &[f0, f1]) = (supports.as_slice(), on.as_slice()) else {
        return None;
    };
    // the seam's two fins on one support, the sphere `F`
    if f0 != f1 {
        return None;
    }
    let (f, g) = if f0 == a {
        (a, b)
    } else if f0 == b {
        (b, a)
    } else {
        return None;
    };
    let (face_f, face_g) = (body.face(f)?, body.face(g)?);
    let (Surface::Sphere(sphere), Surface::Plane(plane)) = (face_f.surface(), face_g.surface())
    else {
        return None;
    };
    // from `v` to a pole: the far vertex reaches no other edge but collapsed ones; or over
    // the sphere's top to it, the seam's pieces meeting at points where another face only
    // touches the sphere (a collapsed edge of its own, row `PF1100`)
    let mut pieces = vec![seam];
    let mut touch_at: Vec<(VertexId, Option<EdgeId>)> = Vec::new();
    let mut mouths: Vec<[VertexId; 2]> = Vec::new();
    let mut from = v;
    let mut piece = s;
    let (far, collapsed) = loop {
        let [s0, s1] = piece.ends();
        let far = if s0 == from { s1 } else { s0 };
        if far == v || pieces.len() > MAX_PIECES {
            return None;
        }
        let at = body.vertex(far)?;
        let (mut next, mut own, mut other) = (None, Vec::new(), Vec::new());
        let mut hole = false;
        for x in at.edges() {
            let mine = x.fins().all(|fin| fin.face == f);
            match x.shape() {
                EdgeShape::Collapsed if mine => {
                    if !own.contains(&x.id()) {
                        own.push(x.id());
                    }
                }
                EdgeShape::Collapsed => {
                    if !other.contains(&x.id()) {
                        other.push(x.id());
                    }
                }
                EdgeShape::Curve { .. } if pieces.contains(&x.id()) => {}
                EdgeShape::Curve { .. } if mine && next.is_none() => next = Some(x),
                // an edge of `F` with another face: the seam ends on a hole's loop (or
                // another feature's), read below
                EdgeShape::Curve { .. } if !mine && x.fins().any(|fin| fin.face == f) => {
                    hole = true;
                }
                EdgeShape::Curve { .. } => return None,
            }
        }
        // the seam cut by a hole (row PF2896): the piece ends on the hole's loop, and the
        // next piece leaves that loop where `F`'s loop next comes back to the seam
        if hole {
            if next.is_some() || !own.is_empty() || !other.is_empty() {
                return None;
            }
            let (leave, x) = through_hole(body, f, piece.id(), far)?;
            if pieces.contains(&x) {
                return None;
            }
            mouths.push([far, leave]);
            pieces.push(x);
            from = leave;
            piece = body.edge(x)?;
            continue;
        }
        // a pole with no collapsed edge of its own (a body that records none, as the pin's
        // Boolean leaves it) is a pole where its point is the sphere's, checked below
        match (next, other.as_slice()) {
            (None, []) => break (far, own),
            (Some(x), &[]) if own.is_empty() => {
                touch_at.push((far, None));
                pieces.push(x.id());
                from = far;
                piece = x;
            }
            (Some(x), &[touch]) if own.is_empty() => {
                touch_at.push((far, Some(touch)));
                pieces.push(x.id());
                from = far;
                piece = x;
            }
            _ => return None,
        }
    };
    let pole = body.vertex(far)?;
    let at_v = body.vertex(v)?.point();
    let centre = sphere.frame().origin();
    let r = sphere.radius().mm();
    let o = plane.frame().origin();
    let n = *plane.frame().z();
    let zone = body.resolution().zone().mm();
    // the far end is the sphere's pole: on its axis, a radius from its centre
    let axis = sphere.frame().z().as_vec();
    if (pole.point() - centre).cross(axis).length() > zone {
        return None;
    }
    // `F`'s normal toward the ball: out of the material for a concave round, into it for a
    // convex one
    let solid_front = face_f.shell(FaceSide::Front).region().is_solid();
    // whether the round's ball touching `F` at `p` reaches past `G`'s plane: `p` inside the
    // band; on `G`'s plane (within the zone) it is not (the pin's `on_g`)
    let inside = |p: Point3| -> Option<bool> {
        let natural = *(p - centre).normalized()? * sphere.sense().sign();
        let outward = if solid_front { -natural } else { natural };
        let m = match bend {
            Bend::Concave => outward,
            Bend::Convex => -outward,
        };
        Some(ball_off(face_g.surface(), p, m, radius, zone).is_some_and(|d| d < radius))
    };
    let mut touches = Vec::with_capacity(touch_at.len());
    let mut joints = Vec::new();
    if touch_at.is_empty() && mouths.is_empty() {
        let p = farthest_from_plane(centre, r, at_v, pole.point(), o, n)?;
        if !inside(p)? {
            return None;
        }
    } else {
        // Over the top: every piece an arc of one great circle, so the distance from `G`'s
        // plane along the seam is one sinusoid, and the ball grows with it. The seam's ends
        // (the rim's vertex on the plane, and the pole) inside the band and every touch
        // outside it, the rail crosses the seam once each side of the touches; the face left
        // is a cap about no pole, which needs no seam: the seam goes with the band and the
        // touches stay as loops of their own.
        let mut normal: Option<Vec3> = None;
        for &x in &pieces {
            let EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } = body.edge(x)?.shape()
            else {
                return None;
            };
            let z = c.frame().z().as_vec();
            if (c.frame().origin() - centre).length() > zone
                || (c.radius().mm() - r).abs() > zone
                || normal.is_some_and(|w| w.cross(z).length() * r > zone)
            {
                return None;
            }
            normal.get_or_insert(z);
        }
        if !inside(pole.point())? {
            return None;
        }
        // a hole's mouths outside the band too: the hole's loop then lies wholly outside
        // it, or the rail would cross that loop, which this does not read
        for w in mouths.iter().flatten() {
            if inside(body.vertex(*w)?.point())? {
                return None;
            }
        }
        for (w, touch) in touch_at {
            let p = body.vertex(w)?.point();
            if inside(p)? {
                return None;
            }
            match touch {
                Some(touch) => touches.push((w, touch)),
                None => joints.push(w),
            }
        }
    }
    Some(ShortSeam {
        seam,
        more: pieces.into_iter().skip(1).collect(),
        face: f,
        pole: far,
        collapsed,
        touches,
        joints,
        mouths,
    })
}

/// Where `F`'s seam, cut by a hole (row `PF2896`), runs on past the hole: `piece` ends at
/// `at` on the hole's loop, and `F`'s loop, read on from its use of `piece` arriving at `at`,
/// runs along the hole's edges (each with another face) to the next seam piece (both fins
/// on `F`). That piece and the vertex it leaves the hole's loop at; `None` where the loop
/// reaches no such piece, meets a collapsed edge first, or `piece` has no use arriving at
/// `at`.
fn through_hole(body: &Brep, f: FaceId, piece: EdgeId, at: VertexId) -> Option<(VertexId, EdgeId)> {
    let face = body.face(f)?;
    let arrives = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = body.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    for l in &face.record().loops {
        let n = l.uses.len();
        let Some(k) = l
            .uses
            .iter()
            .position(|u| u.edge == piece && arrives(u).is_some_and(|[_, b]| b == at))
        else {
            continue;
        };
        let mut end = at;
        for i in 1..n {
            let u = l.uses.get((k + i) % n)?;
            let [a, b] = arrives(u)?;
            if a != end {
                return None;
            }
            let x = body.edge(u.edge)?;
            if matches!(x.shape(), EdgeShape::Collapsed) {
                return None;
            }
            if x.fins().all(|fin| fin.face == f) {
                return (i > 1).then_some((a, u.edge));
            }
            end = b;
        }
        return None;
    }
    None
}

/// Splits the hole's edges off `face`'s loop once the seam that ran through the hole has
/// gone (row `PF2896`, [`ShortSeam::mouths`]): the loop's uses left after the seam's are
/// read into closed runs by their vertices, and each run through a mouth's vertex becomes a
/// loop of its own after the others. Each of its uses after the first is moved by whole
/// periods to start where the one before ends: the seam's two sides stood a period apart in
/// `u`, and the hole's edges either side of it with them. Where the hole's loop lies against
/// the rail's is decided once the rail is written ([`place_holes`]). `false` where the uses
/// do not close into such runs; the face is then left as it is.
pub(crate) fn split_holes(draft: &mut Draft, face: FaceId, mouths: &[[VertexId; 2]]) -> bool {
    let Some(view) = draft.face(face) else {
        return false;
    };
    let surface = view.surface().clone();
    let periods = [surface.domain().u.period(), surface.domain().v.period()];
    let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let mut loops: Vec<LoopRecord> = Vec::new();
    let mut holes: Vec<LoopRecord> = Vec::new();
    for l in &view.record().loops {
        let through = |u: &EdgeUse| {
            ends(u).is_some_and(|[a, b]| mouths.iter().flatten().any(|&w| w == a || w == b))
        };
        if !l.uses.iter().any(through) {
            loops.push(l.clone());
            continue;
        }
        let Some(runs) = closed_runs(&l.uses, &ends) else {
            return false;
        };
        for run in runs {
            if run.iter().any(through) {
                let Some(lifted) = chained(&surface, run, periods) else {
                    return false;
                };
                holes.push(LoopRecord::new(lifted));
            } else {
                loops.push(LoopRecord::new(run));
            }
        }
    }
    if holes.is_empty() || loops.is_empty() {
        return false;
    }
    loops.extend(holes);
    draft.edit_face(face, |rec| rec.loops = loops).is_some()
}

/// `uses` (a loop's, some taken out) read into closed runs by their vertices, each run in
/// the loop's order from its first use: a use follows the one before where it starts at the
/// vertex that one ends at. `None` where a use's vertices are not read or the uses do not
/// close.
fn closed_runs(
    uses: &[EdgeUse],
    ends: &dyn Fn(&EdgeUse) -> Option<[VertexId; 2]>,
) -> Option<Vec<Vec<EdgeUse>>> {
    let mut left: Vec<(EdgeUse, [VertexId; 2])> = uses
        .iter()
        .map(|u| Some((u.clone(), ends(u)?)))
        .collect::<Option<_>>()?;
    let mut runs = Vec::new();
    while !left.is_empty() {
        let (first, [start, mut end]) = left.remove(0);
        let mut run = vec![first];
        while end != start {
            let k = left.iter().position(|(_, [a, _])| *a == end)?;
            let (u, [_, b]) = left.remove(k);
            run.push(u);
            end = b;
        }
        runs.push(run);
    }
    Some(runs)
}

/// `run`'s uses, each after the first moved by whole periods so it starts nearest where the
/// one before ends in uv. `None` for a pcurve that has no exact move by a period.
fn chained(
    surface: &Surface,
    run: Vec<EdgeUse>,
    periods: [Option<f64>; 2],
) -> Option<Vec<EdgeUse>> {
    let mut out: Vec<EdgeUse> = Vec::with_capacity(run.len());
    for mut u in run {
        if let Some(before) = out.last() {
            let gap = use_end(before) - use_start(&u);
            let m = whole(gap, periods);
            if m != [0.0, 0.0] {
                u.geom = moved_by_periods(surface, &u.geom, m)?;
            }
        }
        out.push(u);
    }
    Some(out)
}

/// Moves each loop of `face` after the first that runs through a mouth's vertex
/// ([`split_holes`]) by whole periods so the centre of its uses' starts is nearest that of
/// the first loop's, as the exact writer places a face's inner loops
/// ([`scx_brep::pcurve::placed`]). Called once the rail is written: the first loop is then
/// the rail's. `false` where a pcurve has no exact move by a period.
pub(crate) fn place_holes(draft: &mut Draft, face: FaceId, mouths: &[[VertexId; 2]]) -> bool {
    let Some(view) = draft.face(face) else {
        return false;
    };
    let surface = view.surface().clone();
    let periods = [surface.domain().u.period(), surface.domain().v.period()];
    let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = draft.edge(u.edge)?.ends();
        Some([a, b])
    };
    let loops = &view.record().loops;
    let Some(c0) = loops.first().and_then(centre) else {
        return false;
    };
    let mut moves: Vec<(usize, [f64; 2])> = Vec::new();
    for (k, l) in loops.iter().enumerate().skip(1) {
        let through = l.uses.iter().any(|u| {
            ends(u).is_some_and(|[a, b]| mouths.iter().flatten().any(|&w| w == a || w == b))
        });
        if !through {
            continue;
        }
        let Some(c) = centre(l) else {
            return false;
        };
        let m = whole(c0 - c, periods);
        if m != [0.0, 0.0] {
            moves.push((k, m));
        }
    }
    let mut moved: Vec<(usize, Vec<UseGeom>)> = Vec::with_capacity(moves.len());
    for &(k, m) in &moves {
        let Some(l) = loops.get(k) else {
            return false;
        };
        let Some(g) = l
            .uses
            .iter()
            .map(|u| moved_by_periods(&surface, &u.geom, m))
            .collect::<Option<Vec<_>>>()
        else {
            return false;
        };
        moved.push((k, g));
    }
    draft
        .edit_face(face, |rec| {
            for (k, g) in moved {
                if let Some(l) = rec.loops.get_mut(k) {
                    for (u, g) in l.uses.iter_mut().zip(g) {
                        u.geom = g;
                    }
                }
            }
        })
        .is_some()
}

/// The centre of a loop's uses' starts in uv.
fn centre(l: &LoopRecord) -> Option<Point2> {
    let n = l.uses.len();
    if n == 0 {
        return None;
    }
    let mut sum = Vec2::new(0.0, 0.0);
    for u in &l.uses {
        let p = use_start(u);
        sum += Vec2::new(p.x, p.y);
    }
    #[allow(clippy::cast_precision_loss)]
    let k = n as f64;
    Some(Point2::new(sum.x / k, sum.y / k))
}

/// Where a use starts in uv, in its loop's direction.
fn use_start(u: &EdgeUse) -> Point2 {
    match &u.geom {
        UseGeom::Point(p) => *p,
        UseGeom::Pcurve { curve, interval } => curve.point(match u.sense {
            Sense::Forward => interval.min(),
            Sense::Reversed => interval.max(),
        }),
    }
}

/// Where a use ends in uv, in its loop's direction.
fn use_end(u: &EdgeUse) -> Point2 {
    match &u.geom {
        UseGeom::Point(p) => *p,
        UseGeom::Pcurve { curve, interval } => curve.point(match u.sense {
            Sense::Forward => interval.max(),
            Sense::Reversed => interval.min(),
        }),
    }
}

/// The whole periods nearest `d`, per direction (`0` where a direction has none).
fn whole(d: Vec2, periods: [Option<f64>; 2]) -> [f64; 2] {
    let m = |x: f64, p: Option<f64>| p.filter(|p| *p > 0.0).map_or(0.0, |p| (x / p).round());
    [m(d.x, periods[0]), m(d.y, periods[1])]
}

/// The most pieces of a seam over a sphere's top read.
const MAX_PIECES: usize = 8;

/// How far the centre of the ball of `radius` touching a face at its point `p`, on the side of the
/// unit `m`, stands off the surface `g`: under `radius` where the ball reaches past `g`, and `p`
/// lies inside the band a round of that radius along the face's crossing with `g` takes off it (module
/// docs). In closed form, `g` a plane or a cylinder. `None` where `p` lies on `g` within `zone` (the
/// pin's `on_g`), and for every other surface. A closed edge's seam and an open chain's
/// ([`crate::ball_seam`]) are both read by it.
pub(crate) fn ball_off(g: &Surface, p: Point3, m: Vec3, radius: f64, zone: f64) -> Option<f64> {
    let off = |q: Point3| match g {
        Surface::Plane(g) => Some(g.frame().z().dot(q - g.frame().origin()).abs()),
        Surface::Cylinder(g) => {
            let (d, axis) = (q - g.frame().origin(), g.frame().z().as_vec());
            Some(((d - axis * d.dot(axis)).length() - g.radius().mm()).abs())
        }
        _ => None,
    };
    if off(p)? <= zone {
        return None;
    }
    off(p + m * radius)
}

/// The point of the arc of the great circle of the sphere about `centre` of radius `radius`
/// from its point `from` to its point `to` (less than half a turn) farthest from the plane
/// through `o` square to the unit `n` (the pin's `seam_point_farthest_from_plane`). On the arc
/// `p(t) = c + r (cos t e1 + sin t e2)`, `t` in `[0, phi]`, the distance `n . (p - o)` is
/// `a + r (A cos t + B sin t)`, whose extrema lie at `atan2(B, A)` and half a turn from it;
/// the farthest of those inside the arc and the arc's ends is taken. `None` where the arc is
/// not defined (`to` on the line of `centre` and `from`).
pub(crate) fn farthest_from_plane(
    centre: Point3,
    radius: f64,
    from: Point3,
    to: Point3,
    o: Point3,
    n: Vec3,
) -> Option<Point3> {
    use core::f64::consts::PI;
    use scx_num::fmath;
    let e1 = *(from - centre).normalized()?;
    let w = to - centre;
    let e2 = *(w - e1 * w.dot(e1)).normalized()?;
    let phi = fmath::atan2(w.dot(e2), w.dot(e1));
    let (a, b) = (n.dot(e1), n.dot(e2));
    let point = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        centre + (e1 * c + e2 * s) * radius
    };
    let distance = |t: f64| n.dot(point(t) - o).abs();
    let peak = fmath::atan2(b, a);
    let mut best = (0.0, distance(0.0));
    for t in [phi, peak, peak + PI, peak - PI] {
        if (0.0..=phi).contains(&t) && distance(t) > best.1 {
            best = (t, distance(t));
        }
    }
    Some(point(best.0))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// The pin's `the_seam_s_farthest_point_from_the_plane_is_in_closed_form` (#21940): a
    /// sphere of radius 1 about the origin and the plane y = 0. Turned 0.1 about x, the seam
    /// from the rim's vertex (1, 0, 0) to the pole (0, -sin 0.1, cos 0.1) rises all the way:
    /// the pole is the farthest. An arc from (1, 0, 0) to (-cos 0.1, -sin 0.1, 0), as a seam
    /// running over the sphere's top, passes (0, -1, 0), the farthest, inside the arc, at
    /// distance 1.
    #[test]
    fn the_seams_farthest_point_from_the_plane_is_in_closed_form() {
        let (c, n, o) = (
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        let (s, co) = scx_num::fmath::sin_cos(0.1);
        let pole = Point3::new(0.0, -s, co);
        let p = farthest_from_plane(c, 1.0, Point3::new(1.0, 0.0, 0.0), pole, o, n).unwrap();
        assert!((p - pole).length() < 1e-12, "{p:?}");
        let far = Point3::new(-co, -s, 0.0);
        let p = farthest_from_plane(c, 1.0, Point3::new(1.0, 0.0, 0.0), far, o, n).unwrap();
        assert!((n.dot(p - o).abs() - 1.0).abs() < 1e-12, "{p:?}");
        assert!((p - Point3::new(0.0, -1.0, 0.0)).length() < 1e-12, "{p:?}");
    }

    /// An arc from a point to its antipode, or to itself, has no plane: no point.
    #[test]
    fn an_arc_with_no_plane_has_no_farthest_point() {
        let c = Point3::new(0.0, 0.0, 0.0);
        let (o, n) = (c, Vec3::new(0.0, 1.0, 0.0));
        let x = Point3::new(1.0, 0.0, 0.0);
        assert!(farthest_from_plane(c, 1.0, x, Point3::new(-1.0, 0.0, 0.0), o, n).is_none());
        assert!(farthest_from_plane(c, 1.0, x, x, o, n).is_none());
    }
}
