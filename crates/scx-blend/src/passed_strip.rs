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
//! edge, none of its others asked, with a crease as above that crosses the section at the edge's
//! middle, on the face's side of the edge and nearer than the flat contact would be. A crease
//! that only comes near the middle does not make a strip: the one that ends at the edge's own
//! end is within a large enough ball's reach of the middle, and runs away behind it. One that
//! crosses within a resolution of where the flat contact would be makes none either: no side is
//! told there, and the body stays as it is. One of the edges beside a strip is neither a line nor a circle: the
//! round along those runs past the crease in closed form ([`crate::crease`]). On the body
//! without the strips the ball is solved along each new edge ([`crate::trace::contacts_at`])
//! and [`passes`] must show, at each section, that
//!
//! - the ball clears the strip itself, the whole face and not only its part in that section. A
//!   contact past the crease does not say so: a strip that widens stands farther into the
//!   corner than the face beyond run on, and the ball can cut it on its way there;
//! - the strip ends short of the contact, and lies beside the sections read;
//! - the contact is one the face beyond had before. Only at the edge's ends may a contact lie
//!   off the face beyond, past the edge that ends it there (that part is trimmed away) or past
//!   one the face had before. That last test is local: it asks only that some edge the face had
//!   lies within the resolution of the point the contact is past, not that the two edges are one
//!   along a stretch or have the material on one side.
//!
//! **A bite out of the strip** (row `PF13998`, issue #4726): a ball, a pocket or a groove cut into the
//! strip before the round puts more creases beside the edge. The round takes the whole bite where
//! it lies in the corner the ball rounds, so its faces are taken off with the strip and the two
//! faces it was cut from heal over it ([`bites`]). A bite is what is reached from the strip without
//! crossing the strip, the wall or the face beyond, with nothing of it beside the wall and no vertex
//! farther from the edge than twice the flat contact. It may run out on the face that ends the strip,
//! and may take the crease away at the middle: the crease is then told from its ends on either side. Each of its faces must pass the tests above
//! as the strip does, and lie under both faces it was cut from: a post on the strip is no bite. One
//! that reaches past the contact fails them.
//!
//! An opening that is no bite, a drill deep into the part or through it, keeps the strip on, and a
//! groove along the whole of it parts it from the crease, all along or in places. The ball rolls on
//! over what is left of the crease all the same, which [`cut_a_crease`] finds on the blend that cut
//! the round off there.
//!
//! Any other body, and any section not read, leaves the blend to the body as it is.
//!
//! **Sampled** (`Owed::RollSections`, stated on the result by the caller): the ball is read at
//! the edge's ends and at 63 sections between. A strip on a net is held against each ball at its
//! nearest boundary point and at a grid of its points.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, Shell, ShellId, UvSide,
};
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
    /// The faces of the bites out of the strip, taken off with it (module docs).
    bites: Vec<FaceId>,
}

impl Strip {
    /// The faces taken off: the strip and its bites.
    fn faces(&self) -> impl Iterator<Item = FaceId> + '_ {
        core::iter::once(self.face).chain(self.bites.iter().copied())
    }
}

/// `body` without the strips the balls of `asks` pass, blended in its place (module docs), and
/// each edge that took an asked edge's place with that edge; `None` where there are none.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a blend of an edge that is no line or circle reads, for each asked edge, the middles of
// its faces and 2 points of each of their straight edges, 65 and a halving for each crossing of
// any other; one with a strip pays a face deletion and 65 ball sections an edge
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
    let mut taken: Vec<FaceId> = strips.iter().flat_map(Strip::faces).collect();
    let all = taken.len();
    taken.sort_unstable();
    taken.dedup();
    // a face other strips are deleted with holds no contact
    if taken.len() != all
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
        let Some(now) = on.face(s.beyond) else {
            return Ok(None);
        };
        if !passes((body, s), (on, now, new), ask, budget, cx)? {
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
    for side in candidates(body, e, r, asked, budget, cx)? {
        let mut told = side.into_iter().filter(|c| c.told);
        // two faces that may each be the one beyond: no side is told
        if let (Some(one), None) = (told.next(), told.next()) {
            out.push(one.strip);
        }
    }
    Ok(out)
}

/// Whether a round of radius `r` along `e`, `made` from `body` with these `changes`, took a part of a crease it
/// should have rolled over: one where a face level with a face of `e` meets a face that falls away
/// in front of the edge, and turns less than half as much as `e` there. The ball rolls on over such a
/// crease, so a round that took it and is not tangent to the face beyond ends on it in a sharp
/// edge. For a round whose ball was held to the two faces of `e` continued past their ends
/// ([`crate::cone_wall`]), which is tangent to nothing beyond them.
///
/// The crease is asked where it was, not whether the faces still meet at the edge's middle: a
/// hole or a groove may have taken it away in any one place. Level is a face of the same shell of
/// material on the surface of the face of `e`, as the far side of a groove is. Not such a crease:
/// the rim of an opening in the level face, and one that runs more than 60 degrees off square to
/// the way from the edge, as where the part ends, and one to a face the ball comes nowhere near
/// resting on ([`NEAR`]): there the round ends where a flat strip's would, as before a steep drop.
///
/// Read at the ends of [`SPANS`] even spans of each edge the round took or cut: a shorter piece taken
/// between two of them is not seen.
// perf: for a round off its face only: a few feet on faces and edges at 65 points of each edge cut
pub(crate) fn cut_a_crease(
    body: &Brep,
    (e, r): (EdgeId, f64),
    (made, changes): (&Brep, &Changes),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let mut own = edge.fins().map(|f| f.face);
    let (Some(f), Some(g), None) = (own.next(), own.next(), own.next()) else {
        return Ok(false);
    };
    let zone = body.resolution().zone().mm();
    let lists = &changes.edges;
    let count = lists.removed.len() + lists.replaced.len() + lists.split.len();
    pay(count as u64, budget, cx)?;
    let cut: BTreeSet<EdgeId> = (lists.removed.iter().copied())
        .chain(lists.replaced.iter().map(|(x, _)| *x))
        .chain(lists.split.iter().map(|x| x.from))
        .filter(|x| *x != e)
        .collect();
    // the edges round each level face, those of its openings left out
    let mut around: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    // the faces on the surface of each face beyond
    let mut rests: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for c in cut {
        pay(1, budget, cx)?;
        let Some(crease) = body.edge(c) else {
            continue;
        };
        let mut two = crease.fins().map(|x| x.face);
        let (Some(a), Some(b), None) = (two.next(), two.next(), two.next()) else {
            continue;
        };
        if a == b || [a, b].contains(&f) && [a, b].contains(&g) {
            continue;
        }
        // what is left of it
        pay(
            (count + lists.created.len() + lists.merged.len()) as u64,
            budget,
            cx,
        )?;
        let left = lists.kept(c);
        let mut gone: Option<Vec<Point3>> = None;
        for (level, beyond) in [(a, b), (b, a)] {
            for (face, wall) in [(f, g), (g, f)] {
                if [level, beyond].contains(&wall) || beyond == face {
                    continue;
                }
                let (Some(top), Some(strip)) = (body.face(level), body.face(face)) else {
                    continue;
                };
                if level != face && material(top) != material(strip) {
                    continue;
                }
                let ring = match around.entry(level) {
                    Entry::Occupied(known) => known.into_mut(),
                    Entry::Vacant(new) => {
                        let mut ring = BTreeSet::new();
                        for u in top
                            .loops()
                            .next()
                            .into_iter()
                            .flat_map(scx_brep::Loop::uses)
                        {
                            pay(1, budget, cx)?;
                            ring.insert(u.record().edge);
                        }
                        new.insert(ring)
                    }
                };
                if !ring.contains(&c) {
                    continue;
                }
                let gone = match &mut gone {
                    Some(known) => known,
                    None => gone.insert(taken_points((body, c), (made, &left), zone, budget, cx)?),
                };
                for &q in &*gone {
                    let of = (face, wall, level, beyond);
                    if falls_ahead(body, e, of, (q, r), &mut rests, budget, cx)? {
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// The shell of `f` on the side of its material.
fn material(f: Face<'_>) -> Option<ShellId> {
    let sides = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s));
    sides
        .into_iter()
        .find(|s| s.region().is_solid())
        .map(Shell::id)
}

/// The points read on the edge `c` of `body` that are off every edge `left` of it on `made`.
fn taken_points(
    (body, c): (&Brep, EdgeId),
    (made, left): (&Brep, &[EdgeId]),
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Point3>, InsertError> {
    let mut out = Vec::new();
    for i in 0..=SPANS {
        pay(1, budget, cx)?;
        let Some(q) = along(body, c, f64::from(i) / f64::from(SPANS)) else {
            continue;
        };
        let near = if left.is_empty() {
            None
        } else {
            nearest(made, &[], left, q, budget, cx)?
        };
        if near.is_none_or(|(d, _)| d > zone) {
            out.push(q);
        }
    }
    Ok(out)
}

/// Whether at the point `q` of their crease the face `beyond` falls away from `level` in front of
/// the edge `e` between `face` and `wall`, as [`cut_a_crease`] has it. `rests`
/// keeps what [`alike`] found.
fn falls_ahead(
    body: &Brep,
    e: EdgeId,
    (face, wall, level, beyond): (FaceId, FaceId, FaceId, FaceId),
    (q, r): (Point3, f64),
    rests: &mut BTreeMap<FaceId, Vec<FaceId>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    let (Some(strip), Some(edge)) = (body.face(face), body.edge(e)) else {
        return Ok(false);
    };
    let (Some(here), Some(there)) = (
        outward(body, level, q, budget, cx)?,
        outward(body, beyond, q, budget, cx)?,
    ) else {
        return Ok(false);
    };
    if level != face {
        let (Some((_, at)), Some(n)) = (
            foot(strip, q, budget, cx)?,
            outward(body, face, q, budget, cx)?,
        ) else {
            return Ok(false);
        };
        if (q - at).dot(n).abs() > zone || (here - n).length() > CREASE {
            return Ok(false);
        }
    }
    let Some((_, p)) = nearest(body, &[], &[e], q, budget, cx)? else {
        return Ok(false);
    };
    // past the edge's end the part ends, and the round with it
    let ends = edge.ends();
    let mut ends = ends.iter().filter_map(|v| body.vertex(*v));
    if ends.any(|v| (v.point() - p).length() <= zone) {
        return Ok(false);
    }
    let (Some(n), Some(side), Some(ahead)) = (
        outward(body, face, p, budget, cx)?,
        outward(body, wall, p, budget, cx)?,
        (q - p).normalized().map(UnitVec3::as_vec),
    ) else {
        return Ok(false);
    };
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b));
    let fall = there - here;
    let turned = angle(here, there);
    if turned <= CREASE || turned >= 0.5 * angle(n, side) || fall.dot(ahead) <= 0.5 * fall.length()
    {
        return Ok(false);
    }
    // the ball on the wall and on the plane of the face beyond, in the section at `p`
    let Some(way) = n.cross(side).normalized().map(UnitVec3::as_vec) else {
        return Ok(false);
    };
    let det = side.dot(there.cross(way));
    let centre = (there.cross(way) * -r + way.cross(side) * (there.dot(q - p) - r)) * (1.0 / det);
    if !centre.length().is_finite() {
        return Ok(false);
    }
    let on = p + centre + there * r;
    let rests = match rests.entry(beyond) {
        Entry::Occupied(known) => known.into_mut(),
        Entry::Vacant(new) => new.insert(alike(body, beyond, on, budget, cx)?),
    };
    let near = nearest(body, rests, &[], on, budget, cx)?;
    Ok(near.is_some_and(|(d, _)| d <= NEAR * r))
}

/// `f` and the faces of its shell of material that go on in its surface, as seen near `p`: a groove
/// cuts one face in two.
// perf: a foot on each face of the body, once for each face beyond a crease the round took
fn alike(
    body: &Brep,
    f: FaceId,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out = vec![f];
    let zone = body.resolution().zone().mm();
    let (Some(face), Some(n)) = (body.face(f), outward(body, f, p, budget, cx)?) else {
        return Ok(out);
    };
    let Some((_, at)) = foot(face, p, budget, cx)? else {
        return Ok(out);
    };
    for other in body.faces() {
        pay(1, budget, cx)?;
        if other.id() == f || material(other) != material(face) {
            continue;
        }
        let (Some((_, q)), Some(m)) = (
            foot(other, p, budget, cx)?,
            outward(body, other.id(), p, budget, cx)?,
        ) else {
            continue;
        };
        if (q - at).dot(n).abs() <= zone && (m - n).length() <= CREASE {
            out.push(other.id());
        }
    }
    Ok(out)
}

/// How far, as a share of its radius, the ball's contact on the plane of a face beyond a crease may be
/// from the face, or from another on its
/// surface, for [`cut_a_crease`] to take it that the ball comes to rest there. The flank of a
/// hole countersunk in the strip ends long before. The face may be curved, or cut up where the
/// contact is, and a wrong round is worse than a refusal, so it is wide.
const NEAR: f64 = 0.25;

/// A strip with one face that may be the one beyond it.
struct Candidate {
    strip: Strip,
    /// Whether the crease to that face is seen to cross the section, or is bitten away there, no
    /// other but those of the bites does, and every opening in the strip is a bite.
    told: bool,
}

/// Each side of the open asked edge `e` rounded `r`, with every face that may be beyond its strip.
fn candidates(
    body: &Brep,
    e: EdgeId,
    r: f64,
    asked: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Vec<Candidate>>, InsertError> {
    let mut out = Vec::new();
    let Some(Across {
        mid,
        own,
        reach,
        faces: [f, g],
    }) = across_edge(body, e, r, budget, cx)?
    else {
        return Ok(out);
    };
    for (face, wall) in [(f, g), (g, f)] {
        let Some(strip) = body.face(face) else {
            continue;
        };
        if face == wall {
            continue;
        }
        let around = edges_of(strip, asked.len(), budget, cx)?;
        if around.iter().any(|x| *x != e && asked.contains(x)) {
            continue;
        }
        let Some(square) = square_to(strip, e, mid, budget, cx)? else {
            continue;
        };
        let of = (face, wall);
        let creases = creases(body, of, &around, (&square, own, reach), budget, cx)?;
        if creases.is_empty() {
            continue;
        }
        let mut across_them: Vec<FaceId> = creases.iter().map(|(f, _)| *f).collect();
        across_them.sort_unstable();
        across_them.dedup();
        let mut found: Vec<Candidate> = Vec::new();
        for beyond in across_them {
            // an opening that is no bite, a deep drill, keeps the strip
            let Some(bites) = bites(body, (strip, e), (wall, beyond), 2.0 * reach, budget, cx)?
            else {
                continue;
            };
            // one that may or may not be passed, or two: which the contact passes is not told here
            let others: Vec<&(FaceId, Meets)> =
                creases.iter().filter(|(f, _)| !bites.contains(f)).collect();
            let told = matches!(others.as_slice(), [(f, Meets::Inside)] if *f == beyond);
            found.push(Candidate {
                strip: Strip {
                    edge: e,
                    face,
                    wall,
                    beyond,
                    bites,
                },
                told,
            });
        }
        out.push(found);
    }
    Ok(out)
}

/// An open edge as a ball along it finds it.
struct Across {
    /// Its middle.
    mid: Point3,
    /// The turn of its two faces there.
    own: f64,
    /// How far from the edge the ball would touch two flat faces.
    reach: f64,
    /// Its two faces.
    faces: [FaceId; 2],
}

/// The open edge `e` under a ball of radius `r`; `None` where it is closed, collapsed or not
/// between two faces.
fn across_edge(
    body: &Brep,
    e: EdgeId,
    r: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Across>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let [start, end] = edge.ends();
    let (Some(mid), Some(own)) = (along(body, e, 0.5), turn(body, e, budget, cx)?) else {
        return Ok(None);
    };
    let mut fins = edge.fins().map(|f| f.face);
    let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(None);
    };
    Ok((start != end).then(|| Across {
        mid,
        own,
        reach: r * fmath::tan(0.5 * own.min(core::f64::consts::FRAC_PI_2 * 1.9)),
        faces: [f, g],
    }))
}

/// Each face but `wall` beyond a crease of `face`, one of the edges `around` it, that turns less
/// than half as much as `own` and may meet the section `square` within `reach`, with where.
fn creases(
    body: &Brep,
    (face, wall): (FaceId, FaceId),
    around: &[EdgeId],
    (square, own, reach): (&Square, f64, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(FaceId, Meets)>, InsertError> {
    let mut met: Vec<(EdgeId, FaceId, Meets)> = Vec::new();
    for &far in around {
        // (the strip's own edge has the wall across it)
        if let Some(beyond) = across(body, far, face).filter(|f| *f != wall) {
            met.push((far, beyond, square.crossed(body, far, reach, budget, cx)?));
        }
    }
    let inside = |m: &&(EdgeId, FaceId, Meets)| m.2 == Meets::Inside;
    let crossed: BTreeSet<FaceId> = met.iter().filter(inside).map(|m| m.1).collect();
    // a crease no edge of which is seen to cross may be bitten away at the section: it lies on
    // either side of it then, and counts once
    let mut bitten: BTreeMap<FaceId, bool> = BTreeMap::new();
    for &(_, beyond, _) in &met {
        if crossed.contains(&beyond) {
            continue;
        }
        if let Entry::Vacant(new) = bitten.entry(beyond) {
            new.insert(square.bridged(body, &met, beyond, reach, budget, cx)?);
        }
    }
    let mut creases: Vec<(FaceId, Meets)> = Vec::new();
    for &(far, beyond, at) in &met {
        let over = bitten.get(&beyond) == Some(&true);
        let counted = over && creases.iter().any(|(f, _)| *f == beyond);
        if (over || at != Meets::No) && !counted && folds(body, far, own, budget, cx)? {
            creases.push((beyond, if over { Meets::Inside } else { at }));
        }
    }
    Ok(creases)
}

/// Whether the faces of `far` meet at a crease that turns less than half as much as `own`.
fn folds(
    body: &Brep,
    far: EdgeId,
    own: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    Ok(turn(body, far, budget, cx)?.is_some_and(|t| t > CREASE && t < 0.5 * own))
}

/// The faces of the bites out of `strip` beside the edge `e`, a strip between `wall` and `beyond`: what
/// is reached from its other neighbours without crossing one of the three, each of its vertices
/// within `near` of the edge and none of it beside the wall. A bite may run out on a face that
/// ends the strip, one beside the wall that reaches farther, which stays. `None` where an opening in
/// the strip is no such bite.
fn bites(
    body: &Brep,
    (strip, e): (Face<'_>, EdgeId),
    (wall, beyond): (FaceId, FaceId),
    near: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<FaceId>>, InsertError> {
    let held = [strip.id(), wall, beyond];
    // the faces read, each with its neighbours where it may be a bite's
    let mut read: BTreeMap<FaceId, Part> = BTreeMap::new();
    let mut out: BTreeSet<FaceId> = BTreeSet::new();
    for (i, ring) in strip.loops().enumerate() {
        for u in ring.uses() {
            cx.stop.check()?;
            budget.charge(1)?;
            for from in u.edge().fins().map(|f| f.face) {
                if held.contains(&from) || out.contains(&from) {
                    continue;
                }
                let mut seen: BTreeSet<FaceId> = BTreeSet::new();
                let mut open = vec![from];
                let mut own = true;
                while let Some(f) = open.pop() {
                    cx.stop.check()?;
                    budget.charge(1)?;
                    if seen.contains(&f) {
                        continue;
                    }
                    let part = match read.entry(f) {
                        Entry::Occupied(known) => known.into_mut(),
                        Entry::Vacant(new) => {
                            new.insert(part_of(body, f, (e, wall), near, budget, cx)?)
                        }
                    };
                    match part {
                        Part::Bite(to) => {
                            budget.charge(to.len() as u64)?;
                            seen.insert(f);
                            open.extend(to.iter().filter(|x| !held.contains(x)));
                        }
                        Part::End if f != from => {}
                        _ => {
                            own = false;
                            break;
                        }
                    }
                }
                if own {
                    out.extend(seen);
                } else if i > 0 {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(out.into_iter().collect()))
}

/// What a face near a strip may be.
enum Part {
    /// A bite's: near the edge and not beside the wall, with the faces it borders.
    Bite(Vec<FaceId>),
    /// Beside the wall and reaching farther: it ends the strip, and a bite may run out on it.
    End,
    /// Neither.
    Other,
}

/// What `f` is to the strips beside `e` and across it from `wall`, `near` as in [`bites`].
fn part_of(
    body: &Brep,
    f: FaceId,
    (e, wall): (EdgeId, FaceId),
    near: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Part, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(Part::Other);
    };
    let (mut to, mut far, mut beside) = (Vec::new(), false, false);
    for u in face.uses() {
        cx.stop.check()?;
        budget.charge(1)?;
        for x in u.edge().fins().map(|x| x.face).filter(|x| *x != f) {
            beside |= x == wall;
            to.push(x);
        }
        if !far {
            let at = nearest(body, &[], &[e], u.end().point(), budget, cx)?;
            far = at.is_none_or(|(d, _)| d > near);
        }
        // nothing more can be told of it
        if far && beside {
            return Ok(Part::End);
        }
    }
    Ok(match (far, beside) {
        (false, false) => Part::Bite(to),
        _ => Part::Other,
    })
}

/// Where an edge meets a [`Square`] section, as far as lengths tell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Meets {
    /// Nowhere in front of the middle within reach.
    No,
    /// Within a resolution of the reach or of the middle's own plane, or the edge only comes within
    /// a resolution of the section and isn't seen to cross it: no side is told.
    Unsure,
    /// In front of the middle and within reach, by more than a resolution.
    Inside,
}

/// A point read on an edge.
#[derive(Clone, Copy)]
struct Seen {
    /// Its parameter.
    t: f64,
    /// Its offset from the section's middle.
    from: Vec3,
    /// How far it is off the section.
    off: f64,
}

/// The section square to an edge at its middle, seen from one of its faces.
struct Square {
    /// The edge's middle.
    mid: Point3,
    /// The edge's direction there.
    way: Vec3,
    /// The direction into the face, square to the edge.
    into: Vec3,
}

impl Square {
    /// Where the edge `far` meets the section: on the face's side of the middle and nearer to it
    /// than `reach`, or not. A straight edge's crossing is solved from its two ends. Any other
    /// edge is read at the ends of [`SPANS`] even spans, and a span whose ends are on two sides is
    /// halved until it is no longer than the resolution, then solved as a straight one: two
    /// crossings within one span are not seen, and how far the edge bows off that last chord is not
    /// bounded. A crossing found decides for the whole stretch within a resolution of the section
    /// that it lies in, so an end near the section does not overrule it. Such a stretch without a
    /// crossing, at an end or where the edge only comes near, is no side told unless all of it is
    /// out of reach or behind. Neither the edge's direction nor the section's turns the answer. Each
    /// point is paid for, and the stop polled, before it is read.
    fn crossed(
        &self,
        body: &Brep,
        far: EdgeId,
        reach: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Meets, InsertError> {
        let Some(edge) = body.edge(far) else {
            return Ok(Meets::No);
        };
        let [start, end] = edge.ends();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(Meets::No);
        };
        // a closed edge does not run from one end of a strip to the other
        if start == end {
            return Ok(Meets::No);
        }
        let zone = body.resolution().zone().mm();
        let fine = 1e-3 * zone;
        let mut pay = || -> Result<(), InsertError> {
            cx.stop.check()?;
            Ok(budget.charge(1)?)
        };
        let straight = curve.line_within_paid(*interval, fine, &mut pay)?.is_some();
        let mut read = |t: f64| -> Result<Seen, InsertError> {
            pay()?;
            let from = curve.point(t) - self.mid;
            let off = from.dot(self.way);
            Ok(Seen { t, from, off })
        };
        let spans = if straight { 1 } else { SPANS };
        let mut found = Meets::No;
        let mut before: Option<Seen> = None;
        // the last point read that is not on the section itself
        let mut told: Option<Seen> = None;
        // what the stretch near the section now read says by itself, and whether the edge was seen
        // to cross in it
        let (mut beside, mut crosses) = (Meets::No, false);
        for i in 0..=spans {
            let share = f64::from(i) / f64::from(spans);
            let now = read(interval.min() + share * interval.length())?;
            let on = now.off.abs() <= zone;
            if let Some(last) = before
                && (on || last.off.abs() <= zone)
            {
                beside = beside.max(self.near(last, now, reach, zone));
            }
            before = Some(now);
            if let Some(last) = told
                && now.off != 0.0
                && (last.off > 0.0) != (now.off > 0.0)
            {
                crosses = true;
                let whole = (now.from - last.from).length();
                let (mut a, mut b) = (last, now);
                while !straight && (b.from - a.from).length() > zone {
                    let half = a.t + 0.5 * (b.t - a.t);
                    // no number between the two
                    if half <= a.t || half >= b.t {
                        break;
                    }
                    let m = read(half)?;
                    if m.off != 0.0 && (m.off > 0.0) == (a.off > 0.0) {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                let step = b.from - a.from;
                let drop = a.off - b.off;
                // what the offsets' own error moves the crossing by along the edge
                let size = (self.mid - Point3::ORIGIN).length() + a.from.length() + b.from.length();
                let error = fine + 64.0 * f64::EPSILON * size;
                let mut slack = (error * step.length() / drop.abs()).min(whole);
                if !straight && step.length() > zone {
                    slack += step.length();
                }
                let at = a.from + step * (a.off / drop);
                found = found.max(self.side(at, reach, zone + slack));
            }
            if now.off != 0.0 {
                told = Some(now);
            }
            if !on || i == spans {
                if !crosses {
                    found = found.max(beside);
                }
                (beside, crosses) = (Meets::No, false);
            }
        }
        Ok(found)
    }

    /// Whether two edges of `lines` across to `beyond` have their nearest ends on either side of the
    /// section, and the line between those crosses it in front of the middle within `reach`: a
    /// crease bitten away there.
    fn bridged(
        &self,
        body: &Brep,
        lines: &[(EdgeId, FaceId, Meets)],
        beyond: FaceId,
        reach: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        // the nearest end on each side, and its edge
        let mut near: [Option<(f64, Vec3, EdgeId)>; 2] = [None; 2];
        for &(e, f, _) in lines {
            cx.stop.check()?;
            budget.charge(1)?;
            let Some(edge) = body.edge(e).filter(|_| f == beyond) else {
                continue;
            };
            // an edge is on the side its middle is on
            let Some(mid) = along(body, e, 0.5) else {
                continue;
            };
            let side = usize::from((mid - self.mid).dot(self.way) > 0.0);
            for p in edge.ends().iter().filter_map(|v| body.vertex(*v)) {
                let from = p.point() - self.mid;
                let off = from.dot(self.way).abs();
                if let Some(at) = near.get_mut(side)
                    && at.is_none_or(|(d, _, _)| off < d)
                {
                    *at = Some((off, from, e));
                }
            }
        }
        let [Some((d0, a, one)), Some((d1, b, other))] = near else {
            return Ok(false);
        };
        let whole = d0 + d1;
        let share = if whole > 0.0 { d0 / whole } else { 0.0 };
        let zone = body.resolution().zone().mm();
        Ok(one != other && self.side(a + (b - a) * share, reach, zone) == Meets::Inside)
    }

    /// What the part of the chord between `a` and `b` within `zone` of the section says where the
    /// edge isn't seen to cross there: nowhere if all of it is out of reach or behind the middle,
    /// else no side is told.
    fn near(&self, a: Seen, b: Seen, reach: f64, zone: f64) -> Meets {
        let clip = |p: Seen, q: Seen| {
            if p.off.abs() <= zone {
                return p.from;
            }
            let share = (p.off - zone.copysign(p.off)) / (p.off - q.off);
            p.from + (q.from - p.from) * share.clamp(0.0, 1.0)
        };
        let (p, q) = (clip(a, b), clip(b, a));
        let behind = |x: Vec3| x.dot(self.into) < -zone;
        if to_segment(p, q) > reach + zone || (behind(p) && behind(q)) {
            Meets::No
        } else {
            Meets::Unsure
        }
    }

    /// Where a point of the section, `from` its middle, stands, known to within `band`.
    fn side(&self, from: Vec3, reach: f64, band: f64) -> Meets {
        let (spare, front) = (reach - from.length(), from.dot(self.into));
        if spare < -band || front < -band {
            Meets::No
        } else if spare > band && front > band {
            Meets::Inside
        } else {
            Meets::Unsure
        }
    }
}

/// The distance of the segment between `a` and `b` from the origin of both.
fn to_segment(a: Vec3, b: Vec3) -> f64 {
    let d = b - a;
    let long = d.dot(d);
    let t = if long > 0.0 {
        (-a.dot(d) / long).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + d * t).length()
}

/// The section square to `e` at its middle `mid`, seen from its face `face`; `None` where the
/// edge or the face has no direction there, or the edge bounds the face twice.
fn square_to(
    face: Face<'_>,
    e: EdgeId,
    mid: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Square>, InsertError> {
    let mut on = face.uses().filter(|u| u.record().edge == e);
    let (Some(u), None) = (on.next(), on.next()) else {
        return Ok(None);
    };
    let edge = u.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (Some(way), Some(n)) = (
        curve
            .tangent_dir(interval.mid(), scx_nurbs::Approach::Above)
            .map(Vec3::from),
        front(face, mid, budget, cx)?,
    ) else {
        return Ok(None);
    };
    // a loop has its face to the left, seen against the surface's own normal
    let loop_way = if u.end().id() == edge.end().id() {
        way
    } else {
        -way
    };
    let into = n.cross(loop_way).normalized().map(UnitVec3::as_vec);
    Ok(into.map(|into| Square { mid, way, into }))
}

/// The least turn (radians) of a crease: across less, the faces run on smoothly and
/// [`crate::tangent_roll`] decides the roll.
const CREASE: f64 = 1e-3;

/// The edges of `face`, one a use. Each is paid for before it is read, with `more` steps the
/// caller spends on it.
fn edges_of(
    face: Face<'_>,
    more: usize,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut out = Vec::new();
    for u in face.uses() {
        cx.stop.check()?;
        budget.charge(1 + more as u64)?;
        out.push(u.record().edge);
    }
    Ok(out)
}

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
    let n = front(face, p, budget, cx)?;
    let solid = face.shell(FaceSide::Front).region().is_solid();
    Ok(n.map(|n| if solid { n * -1.0 } else { n }))
}

/// The normal of `face`'s surface at its point nearest `p`.
fn front(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    Ok(foot(face, p, budget, cx)?.and_then(|(uv, _)| {
        face.surface()
            .normal(uv, [scx_nurbs::Approach::Above; 2])
            .map(UnitVec3::as_vec)
    }))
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
/// the strip `s` of `body` and its bites on the face beyond it, `now` in `on` (module docs).
fn passes(
    (body, s): (&Brep, &Strip),
    (on, now, e): (&Brep, Face<'_>, EdgeId),
    ask: &BlendAsk,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some(edge), Size::Radius(r)) = (on.edge(e), &ask.size) else {
        return Ok(false);
    };
    let (Some(strip), Some(was)) = (body.face(s.face), body.face(s.beyond)) else {
        return Ok(false);
    };
    let Some(balls) = balls(on, now.id(), edge, ask, budget, cx)? else {
        return Ok(false);
    };
    let Some(kept) = on_old_face((body, was), (on, now, edge), &balls, budget, cx)? else {
        return Ok(false);
    };
    for f in s.faces() {
        let Some(face) = body.face(f) else {
            return Ok(false);
        };
        let under = (f != s.face).then_some([strip, was]);
        if !clears((body, face, under), &balls, kept, r.mm(), budget, cx)? {
            return Ok(false);
        }
    }
    Ok(true)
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

/// The first and the last of `balls`, read along `edge` of `on`, that touch the face beyond the
/// strip, where each of them and every one between does so where that face, `was` of `body`,
/// stood before it became `now`; `None` where one does not. A run of balls at either end of the
/// edge may touch its surface off `now` instead: past `now`'s own edge at that end, or past one
/// that `was` has too. Whether `was` has it is asked at one point, the edge's nearest to the
/// contact: a local test, which does not show that the edges or the material beside them agree
/// along a stretch.
fn on_old_face(
    (body, was): (&Brep, Face<'_>),
    (on, now, edge): (&Brep, Face<'_>, Edge<'_>),
    balls: &[Ball],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(usize, usize)>, InsertError> {
    let zone = on.resolution().zone().mm();
    let mut inside: Vec<bool> = Vec::with_capacity(balls.len());
    for ball in balls {
        let p = ball.feet[0];
        let Some((uv, _)) = foot(now, p, budget, cx)? else {
            return Ok(None);
        };
        let within = side_told(now, uv) == Some(UvSide::Inside);
        inside.push(within);
        if !within {
            continue;
        }
        let Some((uv, there)) = foot(was, p, budget, cx)? else {
            return Ok(None);
        };
        if (there - p).length() > zone + ball.bound || side_told(was, uv) != Some(UvSide::Inside) {
            return Ok(None);
        }
    }
    // the run kept: two sections at least, and none between them off the face
    let (Some(first), Some(last)) = (
        inside.iter().position(|x| *x),
        inside.iter().rposition(|x| *x),
    ) else {
        return Ok(None);
    };
    if first == last || inside.iter().take(last).skip(first).any(|x| !x) {
        return Ok(None);
    }
    let before = edges_of(was, 0, budget, cx)?;
    let around = edges_of(now, 0, budget, cx)?;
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
            return Ok(None);
        };
        // past another edge: one `was` has at that place too, and not the new edge itself
        let mut least = there;
        if let Some((d, q)) = nearest(on, &[], &other, p, budget, cx)?
            && d < there
        {
            let rim = nearest(on, &[], &[edge.id()], p, budget, cx)?;
            let had = nearest(body, &[], &before, q, budget, cx)?;
            if rim.is_none_or(|(rim, _)| rim <= d) || had.is_none_or(|(off, _)| off > zone) {
                return Ok(None);
            }
            least = d;
        }
        let Some((uv, on_net)) = foot(now, p, budget, cx)? else {
            return Ok(None);
        };
        // off the face, or past the end of its net; a point the region cannot place only where
        // it is on that end edge
        let off = side_told(now, uv) == Some(UvSide::Outside)
            || (on_net - p).length() > zone + ball.bound;
        if !off && least > zone {
            return Ok(None);
        }
    }
    Ok(Some((first, last)))
}

/// Whether every ball stands clear of `strip`, all of it, and the strip lies in the corner the
/// balls round: short of the contact on the face beyond, and not past the last sections read.
/// Only the balls `kept` (the first and the last of them) touch that face: past those the round
/// is trimmed away, and the ball rolls on straight.
///
/// `strip` is a face of a bite where `under` names the two faces bitten: then it is read at a grid of
/// its points whatever its surface is, and lies under both of them, as what is cut out of the
/// part does and a post on it does not.
fn clears(
    (body, strip, under): (&Brep, Face<'_>, Option<[Face<'_>; 2]>),
    balls: &[Ball],
    kept: (usize, usize),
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
        for i in 0..=SPANS {
            pay(1, budget, cx)?;
            points.extend(along(body, e, f64::from(i) / f64::from(SPANS)));
        }
    }
    if !quadric || under.is_some() {
        let Some(within) = strip.uv_box() else {
            return Ok(false);
        };
        for i in 0..GRID * GRID {
            pay(1, budget, cx)?;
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
    let zone = body.resolution().zone().mm();
    for top in under.iter().flatten() {
        for &q in &points {
            pay(1, budget, cx)?;
            let (Some((_, at)), Some(out)) = (
                foot(*top, q, budget, cx)?,
                outward(body, top.id(), q, budget, cx)?,
            ) else {
                return Ok(false);
            };
            if (q - at).dot(out) > zone {
                return Ok(false);
            }
        }
    }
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
        if d < least {
            return Ok(false);
        }
        for &q in &points {
            pay(1, budget, cx)?;
            if (q - ball.centre).length() < least {
                return Ok(false);
            }
        }
    }
    let (first, last) = kept;
    for &q in &points {
        // each ball is held against the point
        pay((last + 1).saturating_sub(first) as u64, budget, cx)?;
        let Some((i, ball)) = balls
            .iter()
            .enumerate()
            .take(last + 1)
            .skip(first)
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
        // a bite may reach down behind the contact on the wall too
        if under.is_some() && across.dot(to.cross(wall)) < 0.0 {
            return Ok(false);
        }
        let (next, end) = if i == first {
            (balls.get(i + 1), balls.first())
        } else if i == last {
            (balls.get(i - 1), balls.last())
        } else {
            continue;
        };
        let (Some(next), Some(end)) = (next, end) else {
            return Ok(false);
        };
        // past the last ball on the face the ball is taken to run on straight, as far as sections
        // were read
        let step = next.centre - ball.centre;
        let read = (end.centre - ball.centre).length() + step.length();
        let past = -to.dot(across) * step.dot(across).signum();
        if past > zone && (past > read || (to - across * to.dot(across)).length() < r - ball.bound)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Polls the stop and pays `n` steps, before they are taken.
fn pay(n: u64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    cx.stop.check()?;
    budget.charge(n)?;
    #[cfg(test)]
    tests::sets_the_stop(cx.stop);
    Ok(())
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

    use crate::past_opening::tests::{fail_after, fails_here, steps};

    use super::*;

    const LEAN: f64 = 20.0;

    fn unit(v: Vec3) -> Vec3 {
        v.normalized().unwrap().as_vec()
    }

    /// The half space's part `n . p > d` near the part, `wide` each way and half as deep.
    fn past(n: Vec3, d: f64, wide: f64, cx: &mut Cx<'_>) -> Brep {
        let x = Vec3::X - n * n.dot(Vec3::X);
        let o = Point3::new(0.0, 0.0, 0.0) + n * d;
        let y = n.cross(unit(x));
        let corner = o - unit(x) * wide - y * wide;
        let frame = Frame::new(corner, n, x).unwrap();
        let size = [2.0 * wide, 2.0 * wide, 0.5 * wide].map(Length::from_mm);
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
        let slope = past(unit(n), 0.98 * t / n.length(), 100.0, cx);
        let on = boolean(&prism, &slope, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let top = past(Vec3::Z, 0.0, 100.0, cx);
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
        let s = Strip {
            edge: e,
            face: strip,
            wall,
            beyond: was,
            bites: Vec::new(),
        };
        passes(
            (&body, &s),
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

    /// The one edge between the strip and the wall of [`roofs`]' first body.
    fn rim(body: &Brep, cx: &Cx<'_>) -> (EdgeId, FaceId) {
        let (strip, wall) = (
            face(body, [0.0, 0.5, 0.0], cx),
            face(body, [0.0, 0.0, -2.0], cx),
        );
        let on = |e: &Edge<'_>, f| e.fins().any(|x| x.face == f);
        let e = body.edges().find(|e| on(e, strip) && on(e, wall)).unwrap();
        (e.id(), strip)
    }

    /// The roof's strip is found where its crease, 0.98 from the wall, is nearer than the flat
    /// contact, and not for a smaller ball; the wall below is never one.
    #[test]
    fn a_strip_is_one_whose_crease_crosses_the_middle_s_section() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let [body, _] = roofs(0.0, 1.0, &mut cx);
        for body in [
            body.clone(),
            scx_bodyq::nurbs_twin(&body, &[]).unwrap().body,
        ] {
            let (e, strip) = rim(&body, &cx);
            let found = |r: f64| -> Vec<FaceId> {
                let b = &mut Budget::unlimited();
                let all = beside(&body, e, r, &[e], b, &cx).unwrap();
                all.iter().map(|s| s.face).collect()
            };
            assert_eq!(found(1.0), [strip]);
            assert_eq!(found(0.97), []);
        }
    }

    /// An edge that starts beside the middle, or behind the edge, or meets the section farther
    /// off, is not passed; the answer does not turn on which way the section is read.
    #[test]
    fn an_edge_near_the_middle_but_off_its_section_is_not_passed() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let size = [2.0, 1.0, 1.0].map(Length::from_mm);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = scx_make::block(&frame, size, &mut cx).unwrap().body;
        // the edge from (0, 1, 0) to (2, 1, 0)
        let far = body
            .edges()
            .find(|e| {
                e.ends().iter().all(|v| {
                    let p = body.vertex(*v).unwrap().point();
                    p.y == 1.0 && p.z == 0.0
                })
            })
            .unwrap()
            .id();
        for sign in [1.0, -1.0] {
            let crossed = |mid: [f64; 3], into: f64, reach: f64| {
                let square = Square {
                    mid: Point3::new(mid[0], mid[1], mid[2]),
                    way: Vec3::X * sign,
                    into: Vec3::Y * into,
                };
                let b = &mut Budget::unlimited();
                square.crossed(&body, far, reach, b, &cx).unwrap() == Meets::Inside
            };
            assert!(crossed([0.7, 0.0, 0.0], 1.0, 1.1));
            assert!(!crossed([0.7, 0.0, 0.0], 1.0, 0.9));
            assert!(!crossed([0.7, 0.0, 0.0], -1.0, 1.1));
            // its end 0.1 off the section, well within reach
            assert!(!crossed([-0.1, 0.5, 0.0], 1.0, 2.0));
            // and on it, where the edge isn't seen to cross: no side is told, unless the end is out
            // of reach or behind
            for x in [0.0, 2.0] {
                let met = |into: f64, reach: f64| {
                    let square = Square {
                        mid: Point3::new(x, 0.5, 0.0),
                        way: Vec3::X * sign,
                        into: Vec3::Y * into,
                    };
                    let b = &mut Budget::unlimited();
                    square.crossed(&body, far, reach, b, &cx).unwrap()
                };
                assert_eq!(met(1.0, 2.0), Meets::Unsure);
                assert_eq!(met(1.0, 0.4), Meets::No);
                assert_eq!(met(-1.0, 2.0), Meets::No);
            }
        }
    }

    /// Where the crease stands against a reach of 1: inside it by two resolutions and more, or
    /// not. At the reach itself no side is told, so it makes no strip.
    const PLACES: [(f64, Meets); 5] = [
        (0.999, Meets::Inside),
        (0.99998, Meets::Inside),
        (1.0, Meets::Unsure),
        (1.00002, Meets::No),
        (1.001, Meets::No),
    ];

    /// A block with a straight edge that runs from `from` to `to`, and that edge.
    fn lined(from: Point3, to: Point3, cx: &mut Cx<'_>) -> (Brep, EdgeId) {
        let frame = Frame::new(from, Vec3::Z, to - from).unwrap();
        let size = [(to - from).length(), 1.0, 1.0].map(Length::from_mm);
        let body = scx_make::block(&frame, size, cx).unwrap().body;
        let far = body.edges().map(Edge::id).find(|&e| {
            let at = |s| along(&body, e, s).unwrap();
            (at(0.0) - from).length() < 1e-6 && (at(1.0) - to).length() < 1e-6
        });
        let far = far.unwrap();
        (body, far)
    }

    /// Review 1437G: a line that crosses the section 1.1 off at a grazing angle, its end 0.5 off
    /// and `d` beside the section. Its crossing decides, however near the end is, drawn from
    /// either end, near the origin and far out.
    #[test]
    fn an_end_near_the_section_does_not_overrule_the_crossing() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        for d in [3e-6, 9e-6, 1e-5, 1.1e-5] {
            for x in [0.0, 1e5, 1e6, 9e6] {
                let a = Point3::new(x - d, 0.5, 0.0);
                let b = Point3::new(x + 3.0 * d, 2.9, 0.0);
                for (from, to) in [(a, b), (b, a)] {
                    let (body, far) = lined(from, to, &mut cx);
                    for sign in [1.0, -1.0] {
                        let square = Square {
                            mid: Point3::new(x, 0.0, 0.0),
                            way: Vec3::X * sign,
                            into: Vec3::Y,
                        };
                        for (reach, want) in [(1.0, Meets::No), (1.2, Meets::Inside)] {
                            let b = &mut Budget::unlimited();
                            let got = square.crossed(&body, far, reach, b, &cx).unwrap();
                            assert_eq!(got, want, "{d} at {x} from {from:?} {sign} {reach}");
                        }
                    }
                }
            }
        }
    }

    /// Review 1435Q: a straight edge 14142 long that crosses the section a quarter from its one
    /// end, at 45 degrees, drawn from either end; the section read either way.
    #[test]
    fn a_long_line_crosses_at_one_place_whichever_way_it_runs() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        for (d, want) in PLACES {
            let (a, b) = (
                Point3::new(-9999.75, d + 9999.75, 0.0),
                Point3::new(0.25, d - 0.25, 0.0),
            );
            for (from, to) in [(a, b), (b, a)] {
                let (body, far) = lined(from, to, &mut cx);
                for sign in [1.0, -1.0] {
                    let square = Square {
                        mid: Point3::ORIGIN,
                        way: Vec3::X * sign,
                        into: Vec3::Y,
                    };
                    let b = &mut Budget::unlimited();
                    let got = square.crossed(&body, far, 1.0, b, &cx).unwrap();
                    assert_eq!(got, want, "{d} from {from:?} {sign}");
                }
            }
        }
    }

    /// A cubic edge crossed away from its middle, as drawn and mirrored with its section, and
    /// each grant short of what it takes runs out.
    #[test]
    fn a_curved_edge_s_crossing_is_settled_to_the_resolution() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        for flip in [1.0, -1.0] {
            // (x, x^2 / 400) over -30..30, seen from a section at 45 degrees through x = 7.3
            let p = |x: f64, y: f64| Point2::new(flip * x, y);
            let (l, h) = (30.0, 2.25);
            let mut outer = vec![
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
            if flip < 0.0 {
                outer = vec![
                    Segment::Cubic {
                        start: p(l, h),
                        c1: p(l / 3.0, -h / 3.0),
                        c2: p(-l / 3.0, -h / 3.0),
                        end: p(-l, h),
                    },
                    Segment::line(p(-l, h), p(-l, 5.0)),
                    Segment::line(p(-l, 5.0), p(l, 5.0)),
                    Segment::line(p(l, 5.0), p(l, h)),
                ];
            }
            let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
            let ground = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
            let body = scx_make::extrude(&region, &ground, span, &mut cx)
                .unwrap()
                .body;
            let low = |e: &Edge<'_>| {
                let at = |s| along(&body, e.id(), s).unwrap();
                (at(0.5) - Point3::ORIGIN).length() < 1e-9 && (at(0.0) - at(1.0)).length() > 59.0
            };
            let far = body.edges().find(low).unwrap().id();
            let hit = Point3::new(flip * 7.3, 7.3 * 7.3 / 400.0, 0.0);
            let into = unit(Vec3::new(-flip, 1.0, 0.0));
            for (d, want) in PLACES {
                for sign in [1.0, -1.0] {
                    let square = Square {
                        mid: hit - into * d,
                        way: unit(Vec3::new(flip, 1.0, 0.0)) * sign,
                        into,
                    };
                    let ask = |b: &mut Budget| square.crossed(&body, far, 1.0, b, &cx);
                    let b = &mut Budget::new(u64::MAX);
                    assert_eq!(ask(b).unwrap(), want, "{d} {flip} {sign}");
                    // the scan, and no more halvings than bring a span of 1 to 1e-5
                    let used = b.used();
                    assert!((66..90).contains(&used), "{used}");
                    assert_eq!(ask(&mut Budget::new(used)).unwrap(), want);
                    for short in 0..used {
                        let got = ask(&mut Budget::new(short));
                        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{short}");
                    }
                }
            }
        }
    }

    /// A part over the outline of a shallow cubic wall, 0.5 long with its middle at the origin, and
    /// the corners `rest` from its one end round to its other, `low..3` high, cut back to
    /// `4 z <= d - k x - y` and `z <= 0`; `flip` -1 mirrors it in x. The strips found beside the
    /// wall's edge at `z = 0` for a radius of 1.
    fn strips_of_roof(
        rest: &[[f64; 2]],
        (d, k): (f64, f64),
        (low, wide): (f64, f64),
        flip: f64,
        cx: &mut Cx<'_>,
    ) -> usize {
        let p = Point2::new;
        let (l, h) = (0.25, 0.002);
        let wall = Segment::Cubic {
            start: p(-l, h),
            c1: p(-l / 3.0, -h / 3.0),
            c2: p(l / 3.0, -h / 3.0),
            end: p(l, h),
        };
        let mut round = vec![p(flip * l, h)];
        round.extend(rest.iter().map(|q| p(flip * q[0], q[1])));
        round.push(p(-flip * l, h));
        if flip < 0.0 {
            round.reverse();
        }
        let mut outer = vec![wall];
        outer.extend(round.windows(2).map(|w| Segment::line(w[0], w[1])));
        let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
        let ground = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = scx_make::Span::new(Length::from_mm(low), Length::from_mm(3.0));
        let mut body = scx_make::extrude(&region, &ground, span, cx).unwrap().body;
        let n = Vec3::new(flip * k, 1.0, 4.0);
        for (n, d) in [(unit(n), d / n.length()), (Vec3::Z, 0.0)] {
            let tool = past(n, d, wide, cx);
            body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        let rim = |&e: &EdgeId| {
            let at = |s| along(&body, e, s).unwrap();
            (at(0.5) - Point3::ORIGIN).length() < 1e-9 && (at(0.0) - at(1.0)).length() < 1.0
        };
        let e = body.edges().map(Edge::id).find(rim).unwrap();
        let b = &mut Budget::unlimited();
        beside(&body, e, 1.0, &[e], b, cx).unwrap().len()
    }

    /// Review 1435Q: a roof whose crease crosses the middle's section at 45 degrees, a quarter
    /// from the end of an edge 14142 long, and the same part mirrored.
    #[test]
    fn a_roof_and_its_mirror_have_the_same_strip() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let rest = [[0.25, 10002.0], [-9999.75, 10002.0], [-9999.75, 9998.0]];
        for (d, want) in PLACES {
            for flip in [1.0, -1.0] {
                let found = strips_of_roof(&rest, (d, 1.0), (-3000.0, 1e5), flip, &mut cx);
                assert_eq!(found, usize::from(want == Meets::Inside), "{d} {flip}");
            }
        }
    }

    /// Review 1437G: a roof whose crease, steep to the section, crosses it `d` off and ends `x` past
    /// it, and its mirror. At the reach, and 1.2 resolutions past it, the near end makes no strip;
    /// well inside it the crossing does.
    #[test]
    fn a_crease_that_ends_beside_the_section_counts_where_it_crosses() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (l, h, top) = (0.25, 0.002, 1.9);
        for x in [9e-6, 1.1e-5] {
            for (d, want) in [(0.999, 1), (1.0, 0), (1.000_012, 0), (1.001, 0)] {
                let u = l + (x - l) * (top - h) / (d - 3.0 * x - h);
                for flip in [1.0, -1.0] {
                    let rest = [[u, top], [-l, top]];
                    let found = strips_of_roof(&rest, (d, 3.0), (-2.0, 100.0), flip, &mut cx);
                    assert_eq!(found, want, "{d} {x} {flip}");
                }
            }
        }
    }

    /// The kind of step at which a test sets a call's stop: a payment of [`pay`].
    const STOP: &str = "stop at a strip";

    pub(super) fn sets_the_stop(stop: &scx_num::budget::Stop) {
        if fails_here(stop, STOP) {
            stop.set();
        }
    }

    /// The test of a strip with `n` pits in it against its balls: a grant short by one or more and
    /// a stop at the start or on the way come out as themselves, and four times the pits cost no
    /// more than four times the work.
    #[test]
    fn the_balls_past_a_strip_are_paid_and_stop() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut works = Vec::new();
        for n in [1_u32, 4] {
            let [mut body, on] = roofs(0.0, 1.0, &mut cx);
            for i in 0..n {
                let at = Point3::new(1.0 + f64::from(i), 0.3, -0.1);
                let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let size = [0.5, 0.3, 1.0].map(Length::from_mm);
                let pit = scx_make::block(&at, size, &mut cx).unwrap().body;
                body = boolean(&body, &pit, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
            }
            let (e, _) = rim(&body, &cx);
            let found = beside(&body, e, 1.0, &[e], &mut Budget::unlimited(), &cx).unwrap();
            let [s] = found.as_slice() else {
                panic!("{n}: {}", found.len());
            };
            assert_eq!(s.bites.len(), 5 * n as usize);
            let slope = [0.0, 3.0, (0.98 - 3.0) * fmath::tan(LEAN.to_radians())];
            let (now, wall) = (face(&on, slope, &cx), face(&on, [0.0, 0.0, -2.0], &cx));
            let between = |e: &Edge<'_>| {
                let of: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                of.contains(&now) && of.contains(&wall)
            };
            let new = on.edges().find(between).unwrap().id();
            let ask = BlendAsk {
                edges: vec![new],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            };
            let settings = scx_brep::op::Settings::new();
            let read = |grant: u64, after: Option<usize>| {
                let (mut scratch, stop) =
                    (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
                let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
                let _stops = after.map(|k| fail_after(&stop, (STOP, k)));
                let b = &mut Budget::new(grant);
                let of = (&on, on.face(now).unwrap(), new);
                let mut got = None;
                let taken = match after {
                    Some(_) => {
                        got = Some(passes((&body, s), of, &ask, b, &cx));
                        0
                    }
                    None => steps(&stop, STOP, || {
                        got = Some(passes((&body, s), of, &ask, b, &cx));
                    }),
                };
                (got.unwrap(), b.used(), taken)
            };
            let (got, used, taken) = read(u64::MAX, None);
            assert!(got.unwrap(), "{n}");
            assert!(read(used, None).0.unwrap());
            for short in (0..used).step_by((used / 40) as usize).chain([used - 1]) {
                let got = read(short, None).0;
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{short}");
            }
            // not at the last payment: nothing polls the stop after it
            for after in (0..taken - 1).step_by(taken / 40).chain([taken - 2]) {
                let (got, paid, _) = read(u64::MAX, Some(after));
                assert!(matches!(got, Err(InsertError::Stopped)), "{after}");
                assert!(paid < used, "{after}: {paid} of {used}");
            }
            works.push(used);
        }
        let &[one, four] = works.as_slice() else {
            panic!();
        };
        assert!(one < four && four <= 4 * one, "{one} {four}");
    }

    /// [`cut_a_crease`] on a strip with pits, and a block taken away from the wall on: past the
    /// crease it took one, short of it none, and a groove that parts the strip from the crease
    /// changes neither. A short grant and a stop, at the start or on the way, come out as
    /// themselves, and four times the pits cost no more than four times the work and a half.
    #[test]
    fn a_crease_cut_off_is_found_paid_for_and_stops() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut less = |b: &Brep, lo: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
            let tool = scx_make::block(&at, size.map(Length::from_mm), &mut cx);
            boolean(b, &tool.unwrap().body, BooleanOp::Subtract, &mut cx).unwrap()
        };
        let [plain_strip, _] = roofs(0.0, 1.0, &mut PlainCx::new().cx(&doc));
        let grooved = less(&plain_strip, [-40.0, 0.7, -0.1], [80.0, 0.1, 1.0]).body;
        let mut works = Vec::new();
        for (body, pits) in [(&plain_strip, 1_u32), (&plain_strip, 4), (&grooved, 1)] {
            let mut body = body.clone();
            for i in 0..pits {
                body = less(&body, [1.0 + f64::from(i), 0.3, -0.1], [0.5, 0.3, 1.0]).body;
            }
            let (e, _) = rim(&body, &PlainCx::new().cx(&doc));
            for (wide, want) in [(1.2, true), (0.9, false)] {
                let done = less(&body, [-40.0, -1.0, -0.2], [80.0, wide + 1.0, 1.0]);
                let settings = scx_brep::op::Settings::new();
                let read = |grant: u64, after: Option<usize>| {
                    let (mut scratch, stop) =
                        (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
                    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
                    let _stops = after.map(|k| fail_after(&stop, (STOP, k)));
                    let b = &mut Budget::new(grant);
                    let of = (&done.body, &done.changes);
                    let got = cut_a_crease(&body, (e, 1.0), of, b, &cx);
                    (got, b.used())
                };
                let (got, used) = read(u64::MAX, None);
                assert_eq!(got.unwrap(), want, "{pits} {wide}");
                assert_eq!(read(used, None).0.unwrap(), want);
                for short in (0..used)
                    .step_by((used / 40).max(1) as usize)
                    .chain([used - 1])
                {
                    let got = read(short, None).0;
                    assert!(matches!(got, Err(InsertError::Exhausted(_))), "{short}");
                }
                for after in [0, 1, 10, 50] {
                    let (got, paid) = read(u64::MAX, Some(after));
                    assert!(matches!(got, Err(InsertError::Stopped)), "{after}");
                    assert!(paid < used, "{after}: {paid} of {used}");
                }
                if !want {
                    works.push(used);
                }
            }
        }
        assert!(2 * works[1] <= 9 * works[0], "{works:?}");
    }

    /// The search for strips pays for what it reads, and a short grant and a stop come out as
    /// themselves. A pit too deep to be taken with the strip, or a groove along all of it, leaves
    /// no strip.
    #[test]
    fn the_search_for_strips_is_paid_and_stops() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let [body, _] = roofs(0.0, 1.0, &mut cx);
        // a pit in the strip, five faces; one too deep, and one through the part, 5 thick
        let mut pitted = |depth: f64| {
            let at = Frame::new(Point3::new(1.0, 0.3, -depth), Vec3::Z, Vec3::X).unwrap();
            let size = [0.5, 0.3, depth + 1.0].map(Length::from_mm);
            let pit = scx_make::block(&at, size, &mut cx).unwrap().body;
            let made = boolean(&body, &pit, BooleanOp::Subtract, &mut cx);
            made.unwrap().body
        };
        let [pit, deep, through] = [0.1, 4.0, 6.0].map(&mut pitted);
        // a groove along the whole strip, which parts it from the crease
        let at = Frame::new(Point3::new(-40.0, 0.6, -0.1), Vec3::Z, Vec3::X).unwrap();
        let size = [80.0, 0.2, 1.0].map(Length::from_mm);
        let groove = scx_make::block(&at, size, &mut cx).unwrap().body;
        let groove = boolean(&body, &groove, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let cases: [(&Brep, &[usize]); 5] = [
            (&body, &[0]),
            (&pit, &[5]),
            (&deep, &[]),
            (&through, &[]),
            (&groove, &[]),
        ];
        for (body, bites) in cases {
            paid_and_stopped(body, bites, &cx);
        }
    }

    fn paid_and_stopped(body: &Brep, bites: &[usize], cx: &Cx<'_>) {
        let doc = Document::default();
        let (e, _) = rim(body, cx);
        let with = |grant: u64, cx: &Cx<'_>| {
            let mut b = Budget::new(grant);
            let found = beside(body, e, 1.0, &[e], &mut b, cx)?;
            let with: Vec<usize> = found.iter().map(|s| s.bites.len()).collect();
            Ok::<_, InsertError>((with, b.used()))
        };
        let (found, used) = with(u64::MAX, cx).unwrap();
        let want = bites.to_vec();
        assert_eq!(found, want);
        // three straight edges besides, two points each
        assert!(used > 6, "{used}");
        assert_eq!(with(used, cx).unwrap().0, want);
        for short in 0..used {
            assert!(matches!(with(short, cx), Err(InsertError::Exhausted(_))));
        }
        let (settings, mut scratch) = (scx_brep::op::Settings::new(), scx_brep::op::Scratch::new());
        let stop = scx_num::budget::Stop::new();
        stop.set();
        let halted = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        assert!(matches!(with(u64::MAX, &halted), Err(InsertError::Stopped)));
    }
}
