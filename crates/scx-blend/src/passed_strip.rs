// Written for solidcorex. Apache-2.0.
//! A round over a strip narrower than its ball reaches, whose far edge is a crease (row
//! `PF7802`, pin #31776 and #36446, `blend::contact_crossings`): a tunnel that bends where it
//! nears a wall leaves such a strip beside the wall's rim, running out to a point where the
//! crease meets it.
//!
//! **The rule** (the pin's). Where the ball touches both faces of an edge its centre is on the
//! plane halving the edge's turn, so each side's contact normal stays on its side of that
//! plane: a face across a crease that turns less than half as much may hold the contact, one
//! across a crease that turns as much or more holds none. A ball whose contact lies past such
//! a crease along the whole edge rolls on the face beyond it.
//!
//! **Here.** The strip lies in what the round takes, so the round is the one on the body with
//! the strip taken off and the face beyond run on to the wall ([`scx_local::delete_faces`]), as
//! [`crate::split_support`] takes out a split its ball has passed. The pin splits the edge
//! where the contact crosses a smooth seam of the faces beyond, and rolls each piece over the
//! crease; on this body the seam itself ends on the edge, and the chain is one of whole links
//! that run on into each other.
//!
//! **Decided before the blend** ([`ahead`]). A strip is a face of one loop beside one asked
//! edge, none of its others asked, with a crease as above nearer the edge's middle than the
//! flat contact would be. One of the edges beside a strip is neither a line nor a circle: the
//! round along those runs past the crease in closed form ([`crate::crease`]). On the body
//! without the strips the ball is solved along each new edge ([`crate::trace::contacts_at`])
//! and [`passes`] must show, at each section, that
//!
//! - the ball clears the strip itself, the whole face and not only its part in that section. A
//!   contact past the crease does not say so: a strip that widens stands farther into the
//!   corner than the face beyond run on, and the ball can cut it on its way there;
//! - the strip ends short of the contact, and lies beside the sections read;
//! - the contact is one the face beyond had before. Only at the edge's ends may a contact lie
//!   off the face beyond, past the edge that ends it there: that part is trimmed away.
//!
//! Any other body, and any section not read, leaves the blend to the body as it is.
//!
//! **Sampled** (`Owed::RollSections`, stated on the result by the caller): the ball is read at
//! the edge's ends and at 63 sections between. A strip on a net is held against each ball at its
//! nearest boundary point and at a grid of its points.

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, UvSide};
use scx_curve::Curve;
use scx_local::LocalError;
use scx_num::budget::{Budget, Exhausted};
use scx_num::fmath;
use scx_num::math::UnitVec3;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::corner::BlendOptions;
use crate::plan::BlendAsk;
use crate::split_support::Merged;
use crate::trace::{At, side_told};
use crate::{InsertError, Size, TraceError};

/// The spans of an edge its sections are read between: the pin's `STATIONS`.
const SPANS: u32 = 64;

/// Each edge that took an asked edge's place, with that edge.
type Named = Vec<(EdgeId, EdgeId)>;

/// A strip beside an asked edge.
struct Strip {
    /// The asked edge.
    edge: EdgeId,
    /// The strip.
    face: FaceId,
    /// The face across the asked edge.
    wall: FaceId,
    /// The face across the crease.
    beyond: FaceId,
}

/// `body` without the strips the balls of `asks` pass, blended in its place (module docs), and
/// each edge that took an asked edge's place with that edge; `None` where there are none.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a blend of an edge that is no line or circle reads, for each asked edge, the middles of
// its faces' edges; one with a strip pays a face deletion and 65 ball sections an edge
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Merged, Named)>, InsertError> {
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if !asked.iter().any(|&e| curved(body, e))
        || !opts.setbacks.is_empty()
        || !opts.edge_turns.is_empty()
    {
        return Ok(None);
    }
    let mut strips: Vec<Strip> = Vec::new();
    for ask in asks {
        let (Size::Radius(r), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        for &e in &ask.edges {
            strips.extend(beside(body, e, r.mm(), &asked, budget, cx)?);
        }
    }
    let Some(first) = strips.first() else {
        return Ok(None);
    };
    let face = first.beyond;
    if !strips.iter().any(|s| curved(body, s.edge)) {
        return Ok(None);
    }
    let mut taken: Vec<FaceId> = strips.iter().map(|s| s.face).collect();
    taken.sort_unstable();
    taken.dedup();
    // a face other strips are deleted with holds no contact
    if taken.len() != strips.len()
        || strips
            .iter()
            .any(|s| taken.contains(&s.beyond) || taken.contains(&s.wall))
    {
        return Ok(None);
    }
    let without = match scx_local::delete_picks_alone(body, &taken, cx) {
        Ok(done) => done,
        Err(LocalError::Stopped) => return Err(InsertError::Stopped),
        // no body without them: the blend answers on this one
        Err(_) => return Ok(None),
    };
    budget.charge(without.report.work)?;
    let on = &without.body;
    let mut named: Named = Vec::new();
    for s in &strips {
        let Some(new) = in_place(body, on, s, &asked) else {
            return Ok(None);
        };
        named.push((new, s.edge));
    }
    // each asked edge as it is in the body without the strips
    let mut moved: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    for ask in asks {
        let mut edges: Vec<EdgeId> = Vec::with_capacity(ask.edges.len());
        for &e in &ask.edges {
            let own: Vec<EdgeId> = match named.iter().find(|(_, of)| *of == e) {
                Some(&(new, _)) => vec![new],
                None => without.changes.edges.kept(e),
            };
            if own.is_empty() {
                return Ok(None);
            }
            for e in own {
                if moved.iter().any(|a| a.edges.contains(&e)) {
                    return Ok(None);
                }
                if !edges.contains(&e) {
                    edges.push(e);
                }
            }
        }
        moved.push(BlendAsk {
            edges,
            ..ask.clone()
        });
    }
    for (s, &(new, _)) in strips.iter().zip(&named) {
        let Some(ask) = moved.iter().find(|a| a.edges.contains(&new)) else {
            return Ok(None);
        };
        let (Some(strip), Some(was), Some(now)) =
            (body.face(s.face), body.face(s.beyond), on.face(s.beyond))
        else {
            return Ok(None);
        };
        if !passes((body, strip, was), (on, now, new), ask, budget, cx)? {
            return Ok(None);
        }
    }
    // an edge asked itself keeps its name
    named.retain(|(new, _)| !asked.contains(new));
    Ok(Some((
        Merged {
            body: without.body,
            changes: without.changes,
            asks: moved,
            face,
        },
        named,
    )))
}

/// Whether `e` is neither a line nor a circle.
fn curved(body: &Brep, e: EdgeId) -> bool {
    let fine = 1e-3 * body.resolution().zone().mm();
    body.edge(e).is_some_and(|x| match x.shape() {
        EdgeShape::Curve { curve, interval } => {
            !matches!(curve, Curve::Circle(_))
                && crate::flat::line_of(curve, *interval, fine).is_none()
        }
        EdgeShape::Collapsed => false,
    })
}

/// The strips beside the open asked edge `e` rounded `r` (module docs), one a side at most.
fn beside(
    body: &Brep,
    e: EdgeId,
    r: f64,
    asked: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Strip>, InsertError> {
    let mut out = Vec::new();
    let Some(edge) = body.edge(e) else {
        return Ok(out);
    };
    let [start, end] = edge.ends();
    let (Some(mid), Some(own)) = (along(body, e, 0.5), turn(body, e, budget, cx)?) else {
        return Ok(out);
    };
    if start == end {
        return Ok(out);
    }
    // the contact's distance from the edge between two flat faces
    let reach = r * fmath::tan(0.5 * own.min(core::f64::consts::FRAC_PI_2 * 1.9));
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let &[f, g] = faces.as_slice() else {
        return Ok(out);
    };
    for (face, wall) in [(f, g), (g, f)] {
        let Some(strip) = body.face(face) else {
            continue;
        };
        let around: Vec<EdgeId> = strip.uses().map(|u| u.record().edge).collect();
        if face == wall
            || strip.loops().len() != 1
            || around.iter().any(|x| *x != e && asked.contains(x))
        {
            continue;
        }
        let mut found = None;
        for &far in around.iter().filter(|x| **x != e) {
            let near = (0..=SPANS)
                .filter_map(|i| along(body, far, f64::from(i) / f64::from(SPANS)))
                .any(|p| (p - mid).length() < reach);
            if !near {
                continue;
            }
            let Some(beyond) = across(body, far, face) else {
                continue;
            };
            if beyond == wall {
                continue;
            }
            match turn(body, far, budget, cx)? {
                Some(t) if t > CREASE && t < 0.5 * own => {}
                _ => continue,
            }
            // two such creases: which of them the contact passes is not told here
            if found.replace(beyond).is_some() {
                found = None;
                break;
            }
        }
        out.extend(found.map(|beyond| Strip {
            edge: e,
            face,
            wall,
            beyond,
        }));
    }
    Ok(out)
}

/// The least turn (radians) of a crease: across less, the faces run on smoothly and
/// [`crate::tangent_roll`] decides the roll.
const CREASE: f64 = 1e-3;

/// The face across `e` from `f`.
fn across(body: &Brep, e: EdgeId, f: FaceId) -> Option<FaceId> {
    body.edge(e)?.fins().map(|x| x.face).find(|&g| g != f)
}

/// The point the share `s` of the way along `e`'s interval.
fn along(body: &Brep, e: EdgeId, s: f64) -> Option<Point3> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(interval.min() + s * interval.length()))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The angle (radians) between the outward normals of `e`'s two faces at its middle.
fn turn(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let (Some(at), Some(edge)) = (along(body, e, 0.5), body.edge(e)) else {
        return Ok(None);
    };
    let mut normals: Vec<Vec3> = Vec::new();
    for fin in edge.fins() {
        let Some(n) = outward(body, fin.face, at, budget, cx)? else {
            return Ok(None);
        };
        normals.push(n);
    }
    let &[a, b] = normals.as_slice() else {
        return Ok(None);
    };
    Ok(Some(fmath::atan2(a.cross(b).length(), a.dot(b))))
}

/// The normal of `f` at the point of its surface nearest `p`, out of the material.
fn outward(
    body: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Some((uv, _)) = foot(face, p, budget, cx)? else {
        return Ok(None);
    };
    let n = face
        .surface()
        .normal(uv, [scx_nurbs::Approach::Above; 2])
        .map(UnitVec3::as_vec);
    let solid = face.shell(FaceSide::Front).region().is_solid();
    Ok(n.map(|n| if solid { n * -1.0 } else { n }))
}

/// The point of `face`'s surface nearest `p`, its parameters first; `None` where it is not found.
fn foot(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Point2, Point3)>, InsertError> {
    match face.surface().invert(p, None, None, budget, cx.stop) {
        Ok(found) => {
            let at = found.foot().at;
            Ok(Some((at, face.surface().point(at))))
        }
        Err(scx_surface::SurfaceError::Exhausted(x)) => Err(x.into()),
        Err(scx_surface::SurfaceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The one edge of `on`, the body without the strips, between the strip's wall and the face
/// beyond it; `None` where there is not one, or where `body` has an edge between the two that
/// is not asked, which that edge would take in.
fn in_place(body: &Brep, on: &Brep, s: &Strip, asked: &[EdgeId]) -> Option<EdgeId> {
    let between = |b: &Brep| -> Vec<EdgeId> {
        b.face(s.beyond).map_or_else(Vec::new, |f| {
            f.uses()
                .map(scx_brep::Use::edge)
                .filter(|e| e.fins().any(|fin| fin.face == s.wall))
                .map(Edge::id)
                .collect()
        })
    };
    if between(body).iter().any(|e| !asked.contains(e)) {
        return None;
    }
    match between(on).as_slice() {
        &[e] => Some(e),
        _ => None,
    }
}

/// One ball read along an edge.
struct Ball {
    centre: Point3,
    /// Its contacts on the face beyond the strip and on the wall.
    feet: [Point3; 2],
    /// How far the contacts may stand from the exact ones.
    bound: f64,
}

/// Whether the ball of `ask` along the edge `e` of `on`, the body without the strip, rolls past
/// `strip` of `body` on the face beyond it, `was` there and `now` in `on` (module docs).
fn passes(
    (body, strip, was): (&Brep, Face<'_>, Face<'_>),
    (on, now, e): (&Brep, Face<'_>, EdgeId),
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some(edge), Size::Radius(r)) = (on.edge(e), &ask.size) else {
        return Ok(false);
    };
    let Some(balls) = balls(on, now.id(), edge, ask, budget, cx)? else {
        return Ok(false);
    };
    Ok(on_old_face(was, (on, now, edge), &balls, budget, cx)?
        && clears((body, strip), &balls, r.mm(), budget, cx)?)
}

/// The balls of `ask` along `edge` of `on`, whose one contact is on the face `beyond`; `None`
/// where one of the sections is not read.
fn balls(
    on: &Brep,
    beyond: FaceId,
    edge: Edge<'_>,
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Ball>>, InsertError> {
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    let at: Vec<Option<f64>> = (0..=SPANS)
        .map(|i| Some(interval.min() + interval.length() * f64::from(i) / f64::from(SPANS)))
        .collect();
    let mut balls: Vec<Ball> = Vec::with_capacity(at.len());
    let owed = crate::trace::contacts_at(
        on,
        edge.id(),
        &ask.size,
        ask.section,
        cx.doc.resolution().approx(),
        &at,
        budget,
        cx.stop,
        |c| {
            let At::Contact(c) = c else {
                return false;
            };
            let feet: Option<Vec<Point3>> = c
                .faces
                .iter()
                .zip(c.station.uv())
                .map(|(f, uv)| Some(on.face(*f)?.surface().point(uv)))
                .collect();
            let (Some(k), Some(&[a, b])) =
                (c.faces.iter().position(|f| *f == beyond), feet.as_deref())
            else {
                return false;
            };
            balls.push(Ball {
                centre: c.station.centre(),
                feet: if k == 0 { [a, b] } else { [b, a] },
                bound: c.station.bound(),
            });
            true
        },
    );
    match owed {
        Ok(None) if balls.len() == at.len() => Ok(Some(balls)),
        Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// Whether each of `balls`, read along `edge` of `on`, touches the face beyond the strip where
/// that face, `was`, stood before it became `now`. A run of them at either end of the edge may
/// touch it past `now`'s own edge there instead.
fn on_old_face(
    was: Face<'_>,
    (on, now, edge): (&Brep, Face<'_>, Edge<'_>),
    balls: &[Ball],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = on.resolution().zone().mm();
    let mut inside: Vec<bool> = Vec::with_capacity(balls.len());
    for ball in balls {
        let p = ball.feet[0];
        let Some((uv, _)) = foot(now, p, budget, cx)? else {
            return Ok(false);
        };
        let within = side_told(now, uv) == Some(UvSide::Inside);
        inside.push(within);
        if !within {
            continue;
        }
        let Some((uv, there)) = foot(was, p, budget, cx)? else {
            return Ok(false);
        };
        if (there - p).length() > zone + ball.bound || side_told(was, uv) != Some(UvSide::Inside) {
            return Ok(false);
        }
    }
    // the run kept: two sections at least, and none between them off the face
    let (Some(first), Some(last)) = (
        inside.iter().position(|x| *x),
        inside.iter().rposition(|x| *x),
    ) else {
        return Ok(false);
    };
    if first == last || inside.iter().take(last).skip(first).any(|x| !x) {
        return Ok(false);
    }
    let around: Vec<EdgeId> = now.uses().map(|u| u.record().edge).collect();
    for (i, ball) in balls.iter().enumerate() {
        if (first..=last).contains(&i) {
            continue;
        }
        let [start, stop] = edge.ends();
        let end = if i < first { start } else { stop };
        let ends =
            |x: &EdgeId| *x != edge.id() && on.edge(*x).is_some_and(|x| x.ends().contains(&end));
        let (there, other): (Vec<EdgeId>, Vec<EdgeId>) = around.iter().partition(|x| ends(x));
        let p = ball.feet[0];
        let Some((there, _)) = nearest(on, &[], &there, p, budget, cx)? else {
            return Ok(false);
        };
        let nearer = nearest(on, &[], &other, p, budget, cx)?.is_some_and(|(d, _)| d < there);
        let Some((uv, on_net)) = foot(now, p, budget, cx)? else {
            return Ok(false);
        };
        // off the face, or past the end of its net; a point the region cannot place only where
        // it is on that end edge
        let off = side_told(now, uv) == Some(UvSide::Outside)
            || (on_net - p).length() > zone + ball.bound;
        if nearer || (!off && there > zone) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every ball stands clear of `strip`, all of it, and the strip lies in the corner the
/// balls round: short of the contact on the face beyond, and not past the last ball by more
/// than the balls stand apart.
fn clears(
    (body, strip): (&Brep, Face<'_>),
    balls: &[Ball],
    r: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let quadric = matches!(
        strip.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
    );
    let mut points: Vec<Point3> = Vec::new();
    for u in strip.uses() {
        let e = u.record().edge;
        points.extend((0..=SPANS).filter_map(|i| along(body, e, f64::from(i) / f64::from(SPANS))));
    }
    if !quadric {
        let Some(within) = strip.uv_box() else {
            return Ok(false);
        };
        for i in 0..GRID * GRID {
            let share = |k: u32| (f64::from(k) + 0.5) / f64::from(GRID);
            let uv = Point2::new(
                within.x_min() + share(i % GRID) * (within.x_max() - within.x_min()),
                within.y_min() + share(i / GRID) * (within.y_max() - within.y_min()),
            );
            if side_told(strip, uv) == Some(UvSide::Inside) {
                points.push(strip.surface().point(uv));
            }
        }
    }
    budget.charge(points.len() as u64)?;
    for ball in balls {
        let least = r - ball.bound;
        // (a quadric's least distance inside a face is at its foot, so the read is exact)
        let Some((d, _)) = nearest(body, &[strip.id()], &[], ball.centre, budget, cx)? else {
            return Ok(false);
        };
        // nor where the foot on its surface is too near and the region cannot place it
        let Some((uv, at)) = foot(strip, ball.centre, budget, cx)? else {
            return Ok(false);
        };
        if (at - ball.centre).length() < least && side_told(strip, uv).is_none() {
            return Ok(false);
        }
        if d < least || points.iter().any(|q| (*q - ball.centre).length() < least) {
            return Ok(false);
        }
    }
    let zone = body.resolution().zone().mm();
    for &q in &points {
        let Some((i, ball)) = balls
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| (q - a.centre).length().total_cmp(&(q - b.centre).length()))
        else {
            return Ok(false);
        };
        let [far, wall] = ball.feet.map(|f| f - ball.centre);
        let Some(across) = far.cross(wall).normalized().map(UnitVec3::as_vec) else {
            return Ok(false);
        };
        let to = q - ball.centre;
        // past the contact on the face beyond, seen from the centre
        if across.dot(far.cross(to)) < 0.0 {
            return Ok(false);
        }
        let next = match i {
            0 => balls.get(1),
            _ if i + 1 == balls.len() => balls.get(i - 1),
            _ => continue,
        };
        let Some(next) = next else {
            return Ok(false);
        };
        // past an end of the edge the ball is taken to run on straight
        let step = next.centre - ball.centre;
        let past = -to.dot(across) * step.dot(across).signum();
        if past > zone
            && (past > step.length() || (to - across * to.dot(across)).length() < r - ball.bound)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The points a strip that is no quadric is read at each way of its parameters.
const GRID: u32 = 16;

/// The least distance from `p` to `faces` and `edges` of `body`, and the point there; `None`
/// where it is not found.
fn nearest(
    body: &Brep,
    faces: &[FaceId],
    edges: &[EdgeId],
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(f64, Point3)>, InsertError> {
    match scx_bodyq::closest_to_point(body, faces, edges, p, budget, cx.stop) {
        Ok(found) => Ok(found.map(|n| (n.distance.mm(), n.point))),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(InsertError::Exhausted(Exhausted { limit }))
        }
        Err(scx_bodyq::BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_planar::{Region, Segment};

    use super::*;

    const LEAN: f64 = 20.0;

    fn unit(v: Vec3) -> Vec3 {
        v.normalized().unwrap().as_vec()
    }

    /// The half space's part `n . p > d` near the part.
    fn past(n: Vec3, d: f64, cx: &mut Cx<'_>) -> Brep {
        let x = Vec3::X - n * n.dot(Vec3::X);
        let o = Point3::new(0.0, 0.0, 0.0) + n * d;
        let y = n.cross(unit(x));
        let corner = o - unit(x) * 100.0 - y * 100.0;
        let frame = Frame::new(corner, n, x).unwrap();
        let size = [200.0, 200.0, 50.0].map(Length::from_mm);
        scx_make::block(&frame, size, cx).unwrap().body
    }

    /// The part of review 1272F over `-30 < x < 30`, `bow x^2 / 320000 < y < 5`: its roof is flat
    /// from the wall out to `y = w(x) = 0.98 + widens x` and falls off at 20 degrees from there.
    /// With the flat strip, and with the slope run on to the wall.
    fn roofs(widens: f64, bow: f64, cx: &mut Cx<'_>) -> [Brep; 2] {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let (h, l) = (bow * 900.0 / 320_000.0, 30.0);
        let outer = vec![
            Segment::Cubic {
                start: p(-l, h),
                c1: p(-l / 3.0, -h / 3.0),
                c2: p(l / 3.0, -h / 3.0),
                end: p(l, h),
            },
            Segment::line(p(l, h), p(l, 5.0)),
            Segment::line(p(l, 5.0), p(-l, 5.0)),
            Segment::line(p(-l, 5.0), p(-l, h)),
        ];
        let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
        let ground = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let span = scx_make::Span::new(Length::from_mm(-5.0), Length::from_mm(3.0));
        let prism = scx_make::extrude(&region, &ground, span, cx).unwrap().body;
        // z = (0.98 + widens x - y) tan 20
        let t = fmath::tan(LEAN.to_radians());
        let n = Vec3::new(-widens * t, t, 1.0);
        let slope = past(unit(n), 0.98 * t / n.length(), cx);
        let on = boolean(&prism, &slope, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let top = past(Vec3::Z, 0.0, cx);
        let body = boolean(&on, &top, BooleanOp::Subtract, cx).unwrap().body;
        [body, on]
    }

    /// The face of `b` through `p`.
    fn face(b: &Brep, p: [f64; 3], cx: &Cx<'_>) -> FaceId {
        let faces: Vec<FaceId> = b.faces().map(Face::id).collect();
        let p = Point3::new(p[0], p[1], p[2]);
        let near = |f: &FaceId| {
            nearest(b, &[*f], &[], p, &mut Budget::unlimited(), cx)
                .unwrap()
                .unwrap()
                .0
        };
        let found = faces.iter().copied().find(|f| near(f) < 1e-9);
        found.unwrap()
    }

    /// Whether the ball `r` is found to pass the strip, on the bodies before and after it is
    /// taken off, whatever a face deletion would make of it; `nets`: on their NURBS twins.
    fn passed(widens: f64, r: f64, bow: f64, nets: bool) -> bool {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut both = roofs(widens, bow, &mut cx);
        if nets {
            both = both.map(|b| scx_bodyq::nurbs_twin(&b, &[]).unwrap().body);
        }
        let [body, on] = both;
        let slope = [0.0, 3.0, (0.98 - 3.0) * fmath::tan(LEAN.to_radians())];
        let strip = face(&body, [0.0, 0.5, 0.0], &cx);
        let (was, now) = (face(&body, slope, &cx), face(&on, slope, &cx));
        let wall = face(&on, [0.0, 0.0, -2.0], &cx);
        let between = |e: &Edge<'_>| {
            let of: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            of.contains(&now) && of.contains(&wall)
        };
        let e = on.edges().find(between).unwrap().id();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        passes(
            (&body, body.face(strip).unwrap(), body.face(was).unwrap()),
            (&on, on.face(now).unwrap(), e),
            &ask,
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap()
    }

    /// Review 1272F: with a strip 0.68 to 1.28 wide the contact of the ball of radius 1 is on
    /// the slope all along, 1.34 out, and near the wide end the ball cuts the strip on its way
    /// there: at `x = 28` it stands 0.03 above it. The ball touches the flat strip at a width of
    /// `1 + tan 10 = 1.176`.
    #[test]
    fn a_ball_that_cuts_the_wide_end_of_a_strip_does_not_pass_it() {
        for nets in [false, true] {
            let passed = |widens: f64, r: f64| passed(widens, r, 1.0, nets);
            assert!(!passed(0.01, 1.0), "{nets}");
            assert!(!passed(-0.01, 1.0), "{nets}");
            // 1.19 wide at its end, and 1.16
            assert!(!passed(0.007, 1.0), "{nets}");
            assert!(passed(0.006, 1.0), "{nets}");
            assert!(passed(0.0, 1.0), "{nets}");
            // the contact is on the strip
            assert!(!passed(0.0, 0.5), "{nets}");
        }
    }

    /// A wall bowed the other way turns the last sections outward: their contacts on the slope
    /// are 0.0003 past the part's ends, where the round is trimmed. The rest are read as before.
    #[test]
    fn contacts_past_the_end_of_the_face_beyond_are_trimmed_away() {
        for nets in [false, true] {
            assert!(passed(0.0, 1.0, -1.0, nets), "{nets}");
            assert!(!passed(0.01, 1.0, -1.0, nets), "{nets}");
        }
    }
}
