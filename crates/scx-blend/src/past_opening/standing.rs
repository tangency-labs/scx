// Written for solidcorex. Apache-2.0.
//! What stands in a round opening that a blend passes over is not cut (row `PF13296`).
//!
//! A bore or a groove parts an edge, and the blend of its pieces passes beside the opening's wall
//! ([`super::parted_picks`]). Where something stands in the opening, a post on the groove's floor or a web
//! across it, the route that fills the opening steps aside, and the ordinary blend ran on over the gap
//! and cut into it without a word. Nobody picked it (Brett D133, D166), so such a body is refused, and the
//! refusal names a face of what it cut ([`InsertError::CutsStanding`]).
//!
//! **Held against the finished blend** ([`held`]), by Booleans and not by a reading of the shape: what
//! the part has within the opening's cylinder, a thousandth of its radius off the wall ([`RIM`]), less the
//! blended body, is what was taken there. What is taken nearer the wall than that is not seen.
//! So a post the blend only touches, or one between a round and its chord, changes nothing. Where a Boolean
//! does not tell, the body is refused too ([`BesideWhy::NotBuilt`]).
//!
//! Only a blend that takes material is looked at, and only between two picked pieces that face each other
//! across the opening: one in a corner gives material, and one piece alone stops at its end.
//!
//! **What still stands whole** is asked about too: the blend's end on the opening's wall may cross the post's foot,
//! a body whose wall crosses itself. That is refused as an end on a face another edge crosses is
//! ([`InsertError::EndFaceCrossed`]).
//!
//! **What another pick took** is not laid to the pair: a chamfer asked on the post itself, or another such pair, whose
//! cut reaches the column of this one far from its edge. Where something is gone and other edges were asked
//! too, all but the pair are blended ([`Others`]), and only what they leave standing is held against the result.
//! Where that is whole and another pair was among them, both may have cut the same thing, and each would be
//! excused by the other: the pair is blended alone too, and what it takes of what the picks of no pair leave
//! is its own. These blends are to compare with and are not held themselves ([`Earlier::compared`]), so nothing is
//! asked of subsets of subsets. One that is not built tells nothing, and names no face.
//!
//! **What may go.** A blind opening's floor is the part's own material under the edge, and the blend
//! takes it as it takes the rest. A piece taken is that floor where it has a face of the edge's own two and
//! none of it lies beside a wall of the opening, on any face of that cylinder, or reaches one farther in
//! ([`levels`]). A post that shares the part's top, or one in one piece with the floor, stands beside the wall;
//! a web across the opening which the blend takes through reaches the wall behind it. A web thicker than the
//! blend goes in is to it a floor, and is taken as one.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_boolean::BooleanOp;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EntityChanges, Face, FaceId, KeptIndex, Region, RegionId, VertexId};
use scx_num::vector3d::{Point3, Vec3};

use super::lone_piece::BesideWhy;
use super::lone_piece::level::wall_crossed;
use super::{
    FIND, Meter, OUTSIDE, Opened, Parted, Quadric, Step, border_paid, constant, edge_middle,
    faces_of, opened_at,
};
use crate::carry_on::stops;
use crate::fill_past_rim::{Halt, analytic_of};
use crate::insert::{Blended, InsertError, blend_past_slot};
use crate::plan::{Character, Earlier, character};
use crate::{Bend, BlendAsk, BlendOptions};

/// How far off the opening's wall what stands there is looked at, as a share of the wall's radius: the blend
/// may take the wall itself, and a column on it would meet the blend and the post's foot in one place.
const RIM: f64 = 1e-3;

/// An end of a picked edge on the wall of a round opening.
struct End<'a> {
    parted: Parted,
    opened: Opened,
    ask: &'a BlendAsk,
    reach: f64,
}

/// `made`, the blend `asks` of `body` by whatever route, refused where it took something that stands in a
/// round opening between two picked pieces of one edge (module docs). `before` is the scratch's count from which the
/// blend is charged.
///
/// perf: PF13296: every finished blend of two picks or more: the faces at their ends; at a pair that
/// faces each other across a cylinder the blend passes beside, a prism and a Boolean, and where something stands
/// there, its corners told against the blend and one Boolean more. Where something of it is gone and other
/// edges were asked, their blend and those steps again; with other pairs among them the pair's own blend and those
/// steps, and where it takes something and there are picks of no pair, theirs too. A blend of the same picks is made
/// once a call; with every one of `n` pairs so, that is up to `2 n + 1` blends. Where a piece with the edge's own face is gone, a read of
/// the faces and for each wall of the opening beside it a prism and a Boolean.
///
/// # Errors
///
/// As said; a spent budget and a stop; a step's defect.
pub(crate) fn held(
    body: &Brep,
    made: Blended,
    picks: (&[BlendAsk], &BlendOptions, Earlier<'_>),
    before: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if picks.0.iter().flat_map(|a| &a.edges).nth(1).is_none() {
        return Ok(made);
    }
    let charged = cx.scratch.charged().saturating_sub(before);
    let spent = charged.max(made.done.report.work);
    // refused, no report carries what of the blend's work the scratch has not
    held_from(body, made, picks, spent, cx)
        .inspect_err(|_| cx.scratch.note_unreported(spent - charged))
}

/// [`held`] of two picks or more, `spent` units gone.
fn held_from(
    body: &Brep,
    mut made: Blended,
    (asks, opts, earlier): (&[BlendAsk], &BlendOptions, Earlier<'_>),
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // one balance; a defect of a step is the answer, named on the wall it was met at
    let mut m = Meter::new(cx, spent, true, None)?;
    let pairs = pairs(body, asks, &mut m, cx)?;
    let mut others = Others::new(&pairs, (asks, opts, earlier));
    // where the faces of the part went, once something is seen to stand
    let mut kept: Option<KeptIndex<FaceId>> = None;
    // the first pair at which a step does not tell: the answer where no other pair's is certain
    let mut untold = None;
    for (edge, at, reach) in &pairs {
        let pair = *edge;
        let (edge, wall) = (edge[0], at.wall);
        m.wall = Some(wall);
        match cut_there(
            body,
            &made.done.body,
            (pair, at, *reach),
            &mut others,
            &mut m,
            cx,
        )? {
            Took::Nothing => {}
            Took::Whole => {
                if kept.is_none() {
                    kept = Some(index(&made.done.changes.faces, &mut m, cx)?);
                }
                if let Some(kept) = &kept
                    && crossed(&made.done.body, body, (wall, kept), &mut m, cx)?
                {
                    return Err(InsertError::EndFaceCrossed { edge, wall });
                }
            }
            Took::Some(face) => return Err(InsertError::CutsStanding { edge, wall, face }),
            Took::NotTold => {
                let why = BesideWhy::NotBuilt;
                untold.get_or_insert(InsertError::BesideOpening { edge, wall, why });
            }
        }
    }
    if let Some(e) = untold {
        return Err(e);
    }
    if m.used() > spent {
        made.done.report.work = m.used();
    }
    Ok(made)
}

/// Whether the blend's end on the opening's `wall` crosses what stands on it, a post's foot: the wall's loops cross,
/// and did not in `body` ([`wall_crossed`]).
///
/// # Errors
///
/// A spent budget and a stop.
fn crossed(
    out: &Brep,
    body: &Brep,
    (wall, kept): (FaceId, &KeptIndex<FaceId>),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let before = m.used();
    let crossed = wall_crossed(out, body, (wall, kept), &mut m.budget, cx);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    crossed
}

/// Two picked pieces of one edge, the one of the lower number first, the opening between them and how far the
/// blend goes.
type Pair = ([EdgeId; 2], Opened, f64);

/// The pairs of picked pieces that face each other across a round opening the blend passes beside, at a
/// convex edge, where it takes material. In the order of the walls and the edges, whatever the picks'.
///
/// # Errors
///
/// A spent budget and a stop.
fn pairs(
    body: &Brep,
    asks: &[BlendAsk],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<Pair>, InsertError> {
    // the ends of picked edges by the opening's wall: two that face each other are on one
    let mut ends: BTreeMap<FaceId, Vec<End<'_>>> = BTreeMap::new();
    for ask in asks {
        m.pay(1, cx)?;
        let Some(reach) = constant(&ask.size) else {
            continue;
        };
        for &e in &ask.edges {
            m.pay(1, cx)?;
            for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
                let Some(opened) = opened_paid(body, e, v, m, cx)? else {
                    continue;
                };
                let parted = Parted {
                    edge: e,
                    faces: opened.sides,
                    wall: opened.wall,
                    axis: (opened.base, opened.axis, opened.radius),
                    at: opened.end.0,
                    onward: opened.end.1,
                };
                ends.entry(opened.wall).or_default().push(End {
                    parted,
                    opened,
                    ask,
                    reach,
                });
            }
        }
    }
    let mut out = Vec::new();
    for mut on in ends.into_values() {
        on.sort_by_key(|x| x.parted.edge);
        while let Some(a) = on.pop() {
            let mut across = None;
            for (i, b) in on.iter().enumerate() {
                m.pay(1, cx)?;
                if a.parted.faces_across(&b.parted, body, a.reach.max(b.reach)) {
                    across = Some(i);
                    break;
                }
            }
            let Some(i) = across else {
                continue;
            };
            let b = on.remove(i);
            if takes(body, &a, m, cx)? && (beside(&a, body) || beside(&b, body)) {
                let reach = a.reach.max(b.reach);
                out.push(([b.parted.edge, a.parted.edge], b.opened, reach));
            }
        }
    }
    Ok(out)
}

/// Whether the blend asked at the end `a` of a convex edge passes beside the opening's wall.
fn beside(a: &End<'_>, body: &Brep) -> bool {
    a.parted.passes_beside_convex(body, &a.ask.size, a.reach)
}

/// [`opened_at`], the star at `v` paid for as it is read, and no further than to a second face past the edge's
/// own two, where there is no such end.
///
/// # Errors
///
/// A spent budget and a stop.
fn opened_paid(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Opened>, InsertError> {
    m.pay(1, cx)?;
    let [s0, s1] = faces_of(body, e)[..] else {
        return Ok(None);
    };
    let (mut wall, mut read) = (None, 0);
    for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        let fins = 1 + x.fins().len() as u64;
        m.pay(fins, cx)?;
        read += fins;
        for f in x.fins().map(|f| f.face) {
            if f != s0 && f != s1 && *wall.get_or_insert(f) != f {
                return Ok(None);
            }
        }
    }
    if wall.is_none() {
        return Ok(None);
    }
    // the star again
    m.pay(read, cx)?;
    Ok(opened_at(body, e, v))
}

/// Whether the blend at `a` takes material: at a sharp convex edge. In a corner it gives some, and cuts
/// nothing.
///
/// # Errors
///
/// A spent budget and a stop.
fn takes(body: &Brep, a: &End<'_>, m: &mut Meter, cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let before = m.used();
    let bend = character(body, a.parted.edge, a.reach, &mut m.budget, cx.stop);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    match bend {
        Err(cause) if stops(cause.kind()) => Err(InsertError::Plan(cause)),
        bend => Ok(matches!(bend, Ok(Character::Sharp(Bend::Convex)))),
    }
}

/// The part with some of the picks blended, to compare with; each made at the first question.
struct Others<'a> {
    asks: &'a [BlendAsk],
    opts: &'a BlendOptions,
    earlier: Earlier<'a>,
    /// The edges of the pairs.
    pairs: BTreeSet<EdgeId>,
    /// By the edges blended, in the order asked.
    made: BTreeMap<Vec<EdgeId>, Rc<Compared>>,
}

/// What some of the picks make.
enum Compared {
    /// Their blend is not built.
    NotBuilt,
    /// The part so blended.
    Made(Brep),
}

impl<'a> Others<'a> {
    fn new(
        pairs: &[Pair],
        (asks, opts, earlier): (&'a [BlendAsk], &'a BlendOptions, Earlier<'a>),
    ) -> Self {
        Self {
            asks,
            opts,
            earlier,
            pairs: pairs.iter().flat_map(|p| p.0).collect(),
            made: BTreeMap::new(),
        }
    }

    /// What the picks that `keep` holds of make of `body`; `None` where there are none.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop and a defect.
    fn blended(
        &mut self,
        body: &Brep,
        keep: impl Fn(&BTreeSet<EdgeId>, EdgeId) -> bool,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Rc<Compared>>, InsertError> {
        let (mut some, mut picks) = (Vec::new(), Vec::new());
        for ask in self.asks {
            let mut edges = Vec::new();
            for &e in &ask.edges {
                m.pay(1, cx)?;
                if keep(&self.pairs, e) {
                    edges.push(e);
                    picks.push(e);
                }
            }
            if !edges.is_empty() {
                let (size, section) = (ask.size.clone(), ask.section);
                some.push(BlendAsk {
                    edges,
                    size,
                    section,
                });
            }
        }
        if some.is_empty() {
            return Ok(None);
        }
        if let Some(made) = self.made.get(&picks) {
            return Ok(Some(Rc::clone(made)));
        }
        let earlier = Earlier {
            compared: true,
            // read of all the picks
            rims: None,
            beside: None,
            ..self.earlier
        };
        let made = m.run(
            cx,
            |cx| blend_past_slot(body, &some, self.opts, earlier, cx),
            |r| r.as_ref().map_or(0, |b| b.done.report.work),
        )?;
        let made = Rc::new(match made {
            Ok(made) => Compared::Made(made.done.body),
            Err(e) if m.hard_error(&e) => return Err(e),
            Err(_) => Compared::NotBuilt,
        });
        self.made.insert(picks, Rc::clone(&made));
        Ok(Some(made))
    }
}

/// What a blend took of what stands in an opening ([`cut_there`]).
enum Took {
    /// Nothing stands there.
    Nothing,
    /// None of what stands there.
    Whole,
    /// Some, of what has this face.
    Some(FaceId),
    /// A step does not tell.
    NotTold,
}

/// The part's material within an opening's column, and how it came from the part.
struct Standing {
    body: Brep,
    steps: Vec<Rc<KeptIndex<FaceId>>>,
}

impl Standing {
    /// `self` with `tool` by `how`.
    fn then(
        &self,
        tool: &Brep,
        how: BooleanOp,
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Step<(Brep, KeptIndex<FaceId>)> {
        step(&self.body, tool, how, m, cx)
    }

    /// What is left of it by a blend to compare with: `None` where that is not built or a step does not tell.
    fn left_by(&self, by: &Compared, m: &mut Meter, cx: &mut Cx<'_>) -> Step<Self> {
        let Compared::Made(by) = by else {
            return Ok(None);
        };
        let Some((body, kept)) = self.then(by, BooleanOp::Intersect, m, cx)? else {
            return Ok(None);
        };
        let mut steps = self.steps.clone();
        steps.push(Rc::new(kept));
        Ok(Some(Self { body, steps }))
    }
}

/// `a` with `tool` by `how`, and where its faces went.
fn step(
    a: &Brep,
    tool: &Brep,
    how: BooleanOp,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, KeptIndex<FaceId>)> {
    let Some(done) = m.op(a, tool, how, cx)? else {
        return Ok(None);
    };
    let kept = index(&done.changes.faces, m, cx)?;
    Ok(Some((done.body, kept)))
}

/// Where each face went by `changes`.
fn index(
    changes: &EntityChanges<FaceId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<KeptIndex<FaceId>, InsertError> {
    changes.kept_index(|n| m.pay(n as u64, cx))
}

/// What `out`, a blend of `body`, took of what stands in the opening `at` between the `pair`, other than what the
/// other picks take (module docs).
fn cut_there(
    body: &Brep,
    out: &Brep,
    (pair, at, reach): ([EdgeId; 2], &Opened, f64),
    others: &mut Others<'_>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Took, InsertError> {
    let Some(column) = column(body, at, reach, None, m, cx)? else {
        return Ok(Took::NotTold);
    };
    let Some((stands, kept)) = step(body, &column, BooleanOp::Intersect, m, cx)? else {
        return Ok(Took::NotTold);
    };
    let stands = Standing {
        body: stands,
        steps: vec![Rc::new(kept)],
    };
    let place = (at, reach);
    let took = taken_of(body, &stands, out, place, m, cx)?;
    if matches!(took, Took::Nothing | Took::Whole) {
        return Ok(took);
    }
    // what all the other picks leave
    let rest = others.blended(body, |_, e| !pair.contains(&e), m, cx)?;
    let left = match rest {
        None => return Ok(took),
        Some(rest) => stands.left_by(&rest, m, cx)?,
    };
    let Some(left) = left else {
        return Ok(Took::NotTold);
    };
    match taken_of(body, &left, out, place, m, cx)? {
        Took::Nothing | Took::Whole => {}
        took => return Ok(took),
    }
    // another pair may have cut the same: what this one takes alone
    if others.pairs.iter().all(|e| pair.contains(e)) {
        return Ok(Took::Whole);
    }
    let alone = others.blended(body, |_, e| pair.contains(&e), m, cx)?;
    let Some(Compared::Made(alone)) = alone.as_deref() else {
        return Ok(Took::NotTold);
    };
    let took = taken_of(body, &stands, alone, place, m, cx)?;
    if matches!(took, Took::Nothing | Took::Whole) {
        return Ok(Took::Whole);
    }
    // of what the picks of no pair leave
    let left = match others.blended(body, |pairs, e| !pairs.contains(&e), m, cx)? {
        None => return Ok(took),
        Some(free) => stands.left_by(&free, m, cx)?,
    };
    let Some(left) = left else {
        return Ok(Took::NotTold);
    };
    match taken_of(body, &left, alone, place, m, cx)? {
        Took::Nothing => Ok(Took::Whole),
        took => Ok(took),
    }
}

/// The cylinder of the opening `at`, [`RIM`] off its wall: over the `levels` along its axis, or past the part.
fn column(
    body: &Brep,
    at: &Opened,
    reach: f64,
    levels: Option<[f64; 2]>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Brep> {
    let within = at.radius * (1.0 - RIM);
    let Some((frame, profile, past)) = super::bore(body, at, within, reach, cx) else {
        return Ok(None);
    };
    let sides = profile.outer().segments().to_vec();
    m.prism(&frame, sides, Vec::new(), levels.unwrap_or(past), cx)
}

/// What `out` took of what `stands` in the opening `at`, a floor aside (module docs).
fn taken_of(
    body: &Brep,
    stands: &Standing,
    out: &Brep,
    (at, reach): (&Opened, f64),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Took, InsertError> {
    let now = &stands.body;
    if now.faces().next().is_none() {
        return Ok(Took::Nothing);
    }
    // a corner of what stands free of the edge's own faces, off the column's side and proved outside the blend,
    // was cut off: no Boolean is asked then
    let wall_side = at.radius * (1.0 - RIM) * (1.0 - FIND);
    let mut steps: Vec<&KeptIndex<FaceId>> = stands.steps.iter().map(Rc::as_ref).collect();
    let own = own_faces(at, &steps, m, cx)?;
    for lump in now.lumps() {
        let faces = faces_in(now, lump, m, cx)?;
        if !faces.is_disjoint(&own) {
            continue;
        }
        let mut asked = BTreeSet::new();
        for f in faces.iter().filter_map(|f| now.face(*f)) {
            border_paid(f, m, cx)?;
            for v in f.uses().flat_map(|u| u.edge().ends()) {
                let Some(p) = now.vertex(v).map(scx_brep::Vertex::point) else {
                    continue;
                };
                if asked.insert(v)
                    && (p - at.base).cross(at.axis).length() < wall_side
                    && m.class(out, p, cx)? == Some(OUTSIDE)
                {
                    let face = first_from(body, at, &steps, &faces, m, cx)?;
                    return Ok(Took::Some(face));
                }
            }
        }
    }
    let Some((taken, kept)) = stands.then(out, BooleanOp::Subtract, m, cx)? else {
        return Ok(Took::NotTold);
    };
    if taken.faces().next().is_none() {
        return Ok(Took::Whole);
    }
    steps.push(&kept);
    let own = own_faces(at, &steps, m, cx)?;
    let mut floors = false;
    for lump in taken.lumps() {
        let faces = faces_in(&taken, lump, m, cx)?;
        if faces.is_disjoint(&own) {
            let face = first_from(body, at, &steps, &faces, m, cx)?;
            return Ok(Took::Some(face));
        }
        floors = true;
    }
    if !floors {
        return Ok(Took::Whole);
    }
    // what is left has a face of the edge's own: a floor, where none of it lies beside a wall of the opening
    for span in levels(body, at, reach, m, cx)? {
        let Some(beside) = column(body, at, reach, Some(span), m, cx)? else {
            return Ok(Took::NotTold);
        };
        let Some((part, kept)) = step(&taken, &beside, BooleanOp::Intersect, m, cx)? else {
            return Ok(Took::NotTold);
        };
        if part.faces().next().is_some() {
            let steps: Vec<_> = steps.iter().copied().chain([&kept]).collect();
            let mut faces = BTreeSet::new();
            for f in part.faces().map(Face::id) {
                m.pay(1, cx)?;
                faces.insert(f);
            }
            let face = first_from(body, at, &steps, &faces, m, cx)?;
            return Ok(Took::Some(face));
        }
    }
    Ok(Took::Whole)
}

/// The levels along the axis, from the picked edge's end, that each wall of the opening `at` stands over: every face
/// of `body` on its cylinder. At an end where a face not of the edge's two closes the opening, a flat floor, as
/// far as the floor's plane leaves the cylinder all round, or, on another floor, as far as the lowest corner or
/// middle of the wall's edge with it; [`RIM`] of the radius short of that, but as much past it at the near end of
/// a wall farther in, so that what lies between two walls, a web, touches the second. What stands beside a
/// slanted floor, between its two ends, is not told from it.
///
/// # Errors
///
/// A spent budget and a stop.
fn levels(
    body: &Brep,
    at: &Opened,
    reach: f64,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Vec<[f64; 2]>, InsertError> {
    let (near, size) = (FIND * at.radius, 2.0 * at.radius + reach);
    let level = |p: Point3| (p - at.base).dot(at.axis);
    let hull = |a: [f64; 2], b: [f64; 2]| [a[0].min(b[0]), a[1].max(b[1])];
    let none = [f64::INFINITY, f64::NEG_INFINITY];
    m.pay(1, cx)?;
    let Some(own) = form(body, at.wall, m, cx)? else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for f in body.faces() {
        m.pay(1, cx)?;
        let id = f.id();
        if id != at.wall && !form(body, id, m, cx)?.is_some_and(|q| own.same(&q, near, size)) {
            continue;
        }
        border_paid(f, m, cx)?;
        // the levels of its edges, by the face past each
        let mut rims: BTreeMap<FaceId, [f64; 2]> = BTreeMap::new();
        let mut all = none;
        for e in f.uses().map(scx_brep::Use::edge) {
            let ends = e.ends().into_iter().filter_map(|v| body.vertex(v));
            let points = ends.map(scx_brep::Vertex::point);
            let span = points
                .chain(edge_middle(body, e.id()))
                .map(level)
                .fold(none, |a, h| hull(a, [h, h]));
            all = hull(all, span);
            for past in e.fins().map(|x| x.face).filter(|g| *g != id) {
                let rim = rims.entry(past).or_insert(none);
                *rim = hull(*rim, span);
            }
        }
        // the faces past it that are not the edge's own, but for one that runs along the axis: what may close it
        let mut closing = Vec::new();
        for (g, rim) in rims {
            if at.sides.contains(&g) {
                continue;
            }
            match form(body, g, m, cx)? {
                Some(Quadric::Plane { origin, normal }) => {
                    let lean: f64 = normal.dot(at.axis);
                    if lean.abs() > FIND {
                        let across: Vec3 = normal - at.axis * lean;
                        let mid = (origin - at.base).dot(normal) / lean;
                        let half = at.radius * across.length() / lean.abs();
                        closing.push((rim, [mid - half, mid + half]));
                    }
                }
                _ => closing.push((rim, rim)),
            }
        }
        // the end the way `sign` says, as a level that way
        let end = |sign: f64| {
            let turned = |[a, b]: [f64; 2]| if sign > 0.0 { [a, b] } else { [-b, -a] };
            let top = turned(all)[1];
            let mut floor: Option<f64> = None;
            for (rim, about) in &closing {
                if turned(*rim)[1] >= top - near {
                    let low = turned(*about)[0];
                    floor = Some(floor.map_or(low, |f| f.max(low)));
                }
            }
            // the end that lies nearer the pick closes what is between the two
            let nearer = turned(all).iter().all(|h| *h < -near);
            let off = RIM * at.radius * if nearer { -1.0 } else { 1.0 };
            sign * floor.map_or(top, |low| low - off)
        };
        let span = [end(-1.0), end(1.0)];
        if span[0] < span[1] {
            out.push(span);
        }
    }
    Ok(out)
}

/// The plane, cylinder or cone the face `f` lies on, a net where it is proved to lie on a plane or cylinder.
///
/// # Errors
///
/// A spent budget and a stop.
fn form(
    body: &Brep,
    f: FaceId,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<Option<Quadric>, InsertError> {
    if let Some(q) = Quadric::of(body, f) {
        return Ok(Some(q));
    }
    let before = m.used();
    let read = analytic_of(body, f, &mut m.budget, cx.stop);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    let read = read.map_err(|halt| match halt {
        Halt::Exhausted(e) => InsertError::Exhausted(e),
        Halt::Stopped => InsertError::Stopped,
    })?;
    Ok(read.as_ref().and_then(Quadric::from_surface))
}

/// The faces of the solid `lump`.
fn faces_in(
    body: &Brep,
    lump: RegionId,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let shells = body.region(lump).into_iter().flat_map(Region::shells);
    let mut out = BTreeSet::new();
    for (f, _) in shells.flat_map(scx_brep::Shell::faces) {
        m.pay(1, cx)?;
        out.insert(f.id());
    }
    Ok(out)
}

/// What is left of the edge's own two faces at the opening `at` after the `steps`.
fn own_faces(
    at: &Opened,
    steps: &[&KeptIndex<FaceId>],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in at.sides {
        out.extend(after(f, steps, m, cx)?);
    }
    Ok(out)
}

/// What is left of the face `f` after the `steps`.
fn after(
    f: FaceId,
    steps: &[&KeptIndex<FaceId>],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut now = BTreeSet::from([f]);
    for step in steps {
        let mut next = BTreeSet::new();
        for f in now {
            m.pay(1, cx)?;
            for g in step.of(f) {
                m.pay(1, cx)?;
                next.insert(g);
            }
        }
        now = next;
    }
    Ok(now)
}

/// The first face of `body` of which one of `faces` is left after the `steps`: not the wall of the opening
/// `at`, and one of the edge's own two only where there is no other.
fn first_from(
    body: &Brep,
    at: &Opened,
    steps: &[&KeptIndex<FaceId>],
    faces: &BTreeSet<FaceId>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<FaceId, InsertError> {
    let mut named = at.wall;
    for f in body.faces().map(Face::id) {
        m.pay(1, cx)?;
        if f == at.wall || after(f, steps, m, cx)?.is_disjoint(faces) {
            continue;
        }
        named = f;
        if !at.sides.contains(&f) {
            break;
        }
    }
    Ok(named)
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_surface::blend::Section;

    use super::super::tests::{fail_after, in_cx, steps};
    use super::*;
    use crate::{BlendOptions, Size};

    /// A block with a groove of radius 1 across its top edge, 10 deep, a post in it 7 behind the edge, its top 0.3
    /// lower from 15 on and a groove of 0.4 across the back edge there, and its edges through the `places`.
    fn post_out_of_reach(places: &[Point3]) -> (Brep, Vec<EdgeId>) {
        let mm = Length::from_mm;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        in_cx(|cx| {
            let mut block = |at: [f64; 3], by: [f64; 3]| {
                let f = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
                scx_make::block(&f, by.map(mm), cx).unwrap().body
            };
            let part = block([0.0; 3], [60.0, 30.0, 20.0]);
            let post = block([29.5, 7.0, 18.0], [1.0, 1.0, 2.0]);
            let step = block([-1.0, 15.0, 19.7], [62.0, 16.0, 3.0]);
            let f = Frame::new(Point3::new(30.0, -1.0, 20.0), y, x).unwrap();
            let groove = scx_make::cylinder(&f, mm(1.0), mm(11.0), cx).unwrap().body;
            let f = Frame::new(Point3::new(30.0, 20.0, 19.7), y, x).unwrap();
            let rear = scx_make::cylinder(&f, mm(0.4), mm(11.0), cx).unwrap().body;
            let mut op =
                |a: &Brep, b: &Brep, how| scx_boolean::boolean(a, b, how, cx).unwrap().body;
            let cut = op(&part, &groove, BooleanOp::Subtract);
            let body = op(&cut, &post, BooleanOp::Union);
            let body = op(&body, &step, BooleanOp::Subtract);
            let body = op(&body, &rear, BooleanOp::Subtract);
            let picks = places.iter().map(|p| {
                let near = |e: EdgeId| edge_middle(&body, e).unwrap().distance(*p) < 1e-9;
                body.edges().map(scx_brep::Edge::id).find(|e| near(*e))
            });
            let picks = picks.collect::<Option<_>>().unwrap();
            (body, picks)
        })
    }

    fn chamfer(edges: &[EdgeId], size: f64) -> BlendAsk {
        BlendAsk {
            edges: edges.to_vec(),
            size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(size))),
            section: Section::Chord,
        }
    }

    /// The look is on the blend's allowance, with and without a chamfer on the post itself and a second pair, for
    /// which some of the picks are blended to compare with: what it reports is enough for it, anything less is not, and a stop at its
    /// start or at any step of it comes out as a stop.
    #[test]
    fn the_look_at_what_stands_there_is_paid_for() {
        let at = |x, y| Point3::new(x, y, 20.0);
        let back = |x| Point3::new(x, 30.0, 19.7);
        let places = [
            at(14.5, 0.0),
            at(45.5, 0.0),
            at(30.0, 7.0),
            back(14.8),
            back(45.2),
        ];
        let (body, e) = post_out_of_reach(&places);
        let (pair, rear) = (chamfer(&e[..2], 2.5), chamfer(&e[3..], 1.5));
        for asks in [
            vec![pair.clone()],
            vec![pair.clone(), chamfer(&e[2..3], 0.15)],
            vec![pair, rear],
        ] {
            let opts = BlendOptions::default();
            let mut made = in_cx(|cx| crate::blend_with(&body, &asks, &opts, cx)).unwrap();
            made.done.report.work = 0;
            let look = |limit: Option<u64>, stop: &Stop| {
                let doc = Document::default();
                let mut settings = Settings::new();
                if let Some(limit) = limit {
                    settings = settings.with_budget(limit);
                }
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                let asked = (&asks[..], &opts, Earlier::default());
                let r = held(&body, made.clone(), asked, 0, cx).map(|b| b.done.report.work);
                (r, cx.scratch.charged())
            };
            let (work, charged) = look(None, &Stop::new());
            let work = work.unwrap();
            assert!(work > 0);
            // one balance: the scratch counts what the report does
            assert_eq!(charged, work);
            assert_eq!(look(Some(work), &Stop::new()).0.unwrap(), work);
            for limit in (0..8).map(|k| work * k / 8).chain([work - 1]) {
                let short = look(Some(limit), &Stop::new()).0.unwrap_err();
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{limit}: {short:?}");
            }
            let stop = Stop::new();
            stop.set();
            let stopped = look(None, &stop).0.unwrap_err();
            assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{stopped:?}");
            // 70 units of the blend are in its report alone: refused, they are told as in no report
            let (doc, settings) = (Document::default(), Settings::new());
            let mut scratch = Scratch::new();
            scratch.note_charged(30);
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut blend = made.clone();
            blend.done.report.work = 100;
            held(&body, blend, (&asks, &opts, Earlier::default()), 0, cx).unwrap_err();
            assert_eq!((cx.scratch.charged(), cx.scratch.unreported()), (30, 70));
            let stop = Stop::new();
            let all = steps(&stop, "pay", || drop(look(None, &stop)));
            assert!(all > 8, "{all}");
            for after in (0..8).map(|k| all * k / 8).chain([all - 1]) {
                let stop = Stop::new();
                let _at = fail_after(&stop, ("pay", after));
                let stopped = look(None, &stop).0.unwrap_err();
                assert_eq!(
                    stopped.kind(),
                    ErrorKind::Cancelled,
                    "{after} of {all}: {stopped:?}"
                );
            }
        }
    }

    /// At the tip of a pyramid no opening is: the star is read to the second face past the edge's own, however
    /// many sides it has.
    #[test]
    fn a_big_star_is_read_no_further_than_it_tells() {
        let mm = Length::from_mm;
        let tip = Point3::new(0.0, 0.0, 10.0);
        let read = |sides: u32| {
            let body = in_cx(|cx| {
                let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
                let f = Frame::new(Point3::new(-9.0, -9.0, 0.0), z, x).unwrap();
                let mut body = scx_make::block(&f, [mm(18.0), mm(18.0), mm(12.0)], cx)
                    .unwrap()
                    .body;
                for i in 0..sides {
                    let turn = core::f64::consts::TAU * f64::from(i) / f64::from(sides);
                    let (c, s) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
                    let out = Vec3::new(c, s, 0.5);
                    let along = Vec3::new(-s, c, 0.0);
                    let up = Vec3::new(-0.5 * c, -0.5 * s, 1.0);
                    let f = Frame::new(tip - along * 40.0 - up * 40.0, out, along).unwrap();
                    let off = scx_make::block(&f, [mm(80.0), mm(80.0), mm(40.0)], cx)
                        .unwrap()
                        .body;
                    body = scx_boolean::boolean(&body, &off, BooleanOp::Subtract, cx)
                        .unwrap()
                        .body;
                }
                body
            });
            let v = body
                .vertices()
                .find(|v| v.point().distance(tip) < 1e-6)
                .unwrap();
            assert_eq!(v.edges().count(), sides as usize);
            let e = v.edges().next().unwrap().id();
            in_cx(|cx| {
                let mut m = Meter::new(cx, 0, true, None).unwrap();
                assert!(opened_paid(&body, e, v.id(), &mut m, cx).unwrap().is_none());
                m.used()
            })
        };
        assert_eq!(read(8), read(32));
    }
}
