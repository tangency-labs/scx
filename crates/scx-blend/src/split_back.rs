// Written for solidcorex. Apache-2.0.
//! A split of one surface that ends on a corner's sharp edge within the blend's reach, taken
//! out for the blend and put back after (rows `PF2374`, `PF2375`, ruled 12-08).
//!
//! A split of one surface into two faces is not a feature of the solid: a blend of the split
//! body must be the blend of the body without it (the split suite, row `PF2350`). Where such a
//! split ends at a vertex of an edge not asked, on the way from a corner of the chain (a vertex
//! an asked edge ends at) to the edge's other end, within the reach of the blend asked there,
//! the corner's sharp edge is two edges and its side face two faces: a rail reaching the
//! lower piece leaves onto a face that does not hold the corner, and a turn's side edge is
//! the upper piece only. The pin, which traces on the surfaces and trims every face by the
//! blend's sheet, keeps the split and builds the corner as without it.
//!
//! **Here** ([`ahead`]), decided before any blend, from the body alone: the faces across the
//! split are merged on a copy and the edges left at its ends joined (the merge
//! [`crate::split_support`] makes, [`merged`]), the copy is blended once, and the split's own
//! curve is imprinted on what the merged face became ([`blend_put_back`],
//! [`scx_boolean::imprint_curves`]): its stretches the blend took are gone, the rest are as
//! the split body had them. The solid is the pin's; the pin's round is cut where its rail
//! crosses the split, scx's is one face (docs/04, 12-08 PF2374/PF2375).
//!
//! **When.** An asked edge's end `c`; an edge `E` at `c`, not asked, between faces on two
//! surfaces; `E`'s other end `v` of three edges: `E`, an edge not asked, and a split `S` (two
//! faces of one surface, [`splits_at`], not along that surface's own seam, [`on_seam`]) not
//! asked; `v` within the reach of the largest ask at `c` (its scale and the zone). `S`'s
//! other end is joined too where it is a vertex of the same kind (three edges, the other two
//! not asked).
//!
//! **A lens** (row `PF2357`, ruled 12-09). A face beside an asked edge whose one loop is
//! that edge and one split of its surface (not asked, not along its seam) ending at the edge's
//! two ends ([`lens_split`]): a chord that cuts a lens off a closed rim's top. The split is
//! merged out the same way, with no edges joined (the asked edge's pieces keep their
//! vertices), and its curve imprinted back. A chord wholly in the band puts nothing back: the
//! top is one face, as the pin's; the chamfer stays cut at the rim's vertices, three faces
//! where the pin has three too. A chord past the band is put back outside it.
//!
//! **A floor in pieces** (row `PF9587`). A flat face beside a whole asked circle, square to its
//! axis, cut into pieces by lines drawn on it, where the blend's band crosses a split
//! ([`floor_splits`]): a boss's foot rounded over the sides of a square drawn round it. The rail
//! leaves the piece it starts on and comes back to it at each line, and the solid has no edge
//! there. Every split the band crosses is merged out, and every edge that went is put back at
//! once, so lines that end on each other still do. The blend may leave the floor in several pieces: each takes the curves that
//! cut it.
//!
//! **Any other foot in pieces** (row `PF10768`). The same beside a foot asked whole that is no circle: a
//! square, a triangle, an oval. Its rounds are traced edge by edge and run on past the corners before
//! those are trimmed, so a line beyond the band stops them too. What is merged out is every split
//! within that reach ([`zone`]), told before any blend, on every floor at once ([`mod@floor`]). A
//! split that goes comes back as new edges, on the same line; one out of reach stays the edge it was,
//! but where it parts the same two pieces as one that goes: a merge takes all the two share. The size a
//! refusal names is read on the body without the lines, which are no part of the solid, and named only
//! where the blend builds at it with them ([`crate::insert::blend_run_parted`]).
//!
//! **Nothing to put back.** Where the split's curve cuts nothing of that face (the imprint's
//! certified [`CutRefusal::Misses`]: the whole split lay in what the blend took, or along its
//! rail), the blend stands as built, with no split, as [`crate::split_support`] leaves none.
//!
//! **Refused.** Where nothing is left of the merged face of a corner's split or a lens, or the imprint refuses
//! otherwise, as [`InsertError::SplitBack`] with the cause. Nothing falls back to the split
//! body.

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanRefusal, Cut, CutRefusal, NoItems, imprint_curves};
use scx_brep::op::{Cx, Done, Warning, carried, marked};
use scx_brep::seam::seam_frame;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, Entity, FaceId, Origin, Origins, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::corner::BlendOptions;
use crate::insert::{blend_placed, blend_run_out, reported, spend_units};
use crate::plan::BlendAsk;
use crate::split_support::{Crossed, Merged, merged, splits_at};
use crate::{Blended, InsertError};

/// The body with splits taken out, and their curves to put back.
pub(crate) struct PutBack {
    pub(crate) on: Merged,
    /// Each face pieces became, with the curves drawn on it.
    pub(crate) floors: Vec<(FaceId, Vec<Cut>)>,
    pub(crate) may_go: MayGo,
}

/// A split taken out: its edge, its curve and the part of it that was the edge, and the vertex at its other end
/// where that went with it.
pub(crate) struct Drawn {
    pub(crate) split: EdgeId,
    pub(crate) curve: Curve,
    pub(crate) interval: Extent1d,
    pub(crate) far: Option<(VertexId, Point3)>,
}

/// Whether the blend may take the whole of a face with curves to put back.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MayGo {
    No,
    /// A floor's ([`floor_splits`]).
    Yes,
    /// The level top's an end stops on ([`crate::crease::rising`]), or leave it as another face.
    Renamed,
}

/// Why a split taken out for the blend was not put back ([`InsertError::SplitBack`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BackError {
    /// The merged face became this many faces in the blend, not one.
    Pieces(usize),
    /// The faces beside the split are not on one surface to the rounding of their records, or could not
    /// be made one face.
    NotOne,
    /// The imprint of the split's curve refused or failed.
    Imprint(BooleanError),
}

impl BackError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Pieces(_) | Self::NotOne => ErrorKind::Unsupported,
            Self::Imprint(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for BackError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Pieces(n) => write!(f, "the merged face became {n} faces, not one"),
            Self::NotOne => f.write_str("the faces beside the split can't be made one"),
            Self::Imprint(e) => write!(f, "the split's curve is not imprinted: {e}"),
        }
    }
}

/// The edges at `v`.
fn edges_at(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .map(Edge::id)
        .collect()
}

/// Whether `e` lies between two faces on two surfaces: not a split of one surface, nor a
/// closed face's own seam.
fn sharp(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    matches!(faces.as_slice(), &[a, b] if a != b && surface(a) != surface(b))
}

/// Whether split `s` runs along the seam of its first face's closed surface ([`on_seam_of`]).
/// Such a split is the seam's own route's ([`crate::seam_pieces::off_seam_splits`], row
/// `PF2226`, or the rail handed across it, row `BL9o`); merged out here, its curve lies on the
/// merged face's seam and is not imprinted back (the cut dangles: the pin tests' lone round
/// over the lobes' seam and the capped tube's foot beside its cap's seam, and blend-track
/// 20980). Reads only.
fn on_seam(body: &Brep, s: Edge<'_>) -> bool {
    s.fins()
        .next()
        .is_some_and(|fin| on_seam_of(body, s, fin.face))
}

/// Whether edge `s` runs along the seam of face `f`'s closed surface (the `u = 0` half-plane
/// of [`seam_frame`], the axis included: a sphere's meridian to its pole): its two ends and its
/// curve's middle, each within its accuracy and the zone. Reads only.
pub(crate) fn on_seam_of(body: &Brep, s: Edge<'_>, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Ok(frame) = seam_frame(face.surface(), f) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let within =
        |acc: Option<&scx_num::cert::Recorded>| acc.map_or(zone, |a| a.acc.length().mm().max(zone));
    let (ruling, across) = (frame.x().as_vec(), frame.y().as_vec());
    let on = |p: Point3, w: f64| {
        let d = p - frame.origin();
        d.dot(ruling) >= -w && d.dot(across).abs() <= w
    };
    s.ends().iter().all(|&v| {
        body.vertex(v)
            .is_some_and(|x| on(x.point(), within(x.accuracy())))
    }) && on(curve.point(interval.mid()), within(s.accuracy()))
}

/// Whether `v` holds three edges: one split of one surface not asked, and two edges not
/// asked that are not splits. The split, if so. A split along its closed surface's own seam
/// ([`on_seam`]) is not one.
fn split_vertex(body: &Brep, v: VertexId, asked: &impl Fn(EdgeId) -> bool) -> Option<EdgeId> {
    let edges = edges_at(body, v);
    let splits: Vec<EdgeId> = splits_at(body, v)
        .filter(|&s| !on_seam(body, s))
        .map(Edge::id)
        .collect();
    (edges.len() == 3 && splits.len() == 1 && !edges.iter().any(|&e| asked(e)))
        .then(|| splits.first().copied())
        .flatten()
}

/// [`PutBack`] for `asks` on `body` (module docs); `None` where no split ends on a corner's
/// sharp edge within reach and none cuts a lens beside an asked edge, or the merge is not
/// made.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<PutBack> {
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    let zone = body.resolution().zone().mm();
    for ask in asks {
        for &a in &ask.edges {
            for c in body.edge(a)?.ends() {
                // the largest reach of the asks at the corner
                let reach = asks
                    .iter()
                    .filter(|b| {
                        b.edges
                            .iter()
                            .any(|&e| body.edge(e).is_some_and(|e| e.ends().contains(&c)))
                    })
                    .map(|b| b.size.scale().mm())
                    .fold(0.0, f64::max)
                    + zone;
                let at = body.vertex(c)?.point();
                for e in edges_at(body, c) {
                    if asked(e) || !sharp(body, e) {
                        continue;
                    }
                    let ends = body.edge(e)?.ends();
                    let Some(&v) = ends.iter().find(|&&v| v != c) else {
                        continue;
                    };
                    let Some(split) = split_vertex(body, v, &asked) else {
                        continue;
                    };
                    let d = (body.vertex(v)?.point() - at).length();
                    if d.is_nan() || d > reach {
                        continue;
                    }
                    let s = body.edge(split)?;
                    let EdgeShape::Curve { curve, interval } = s.shape() else {
                        continue;
                    };
                    let mut joins = vec![v];
                    if let Some(&w) = s.ends().iter().find(|&&w| w != v)
                        && split_vertex(body, w, &asked) == Some(split)
                    {
                        joins.push(w);
                    }
                    let crossed = [Crossed { split, joins }];
                    if let Some(on) = merged(body, asks, &crossed, asked, cx) {
                        return Some(PutBack {
                            floors: vec![(on.face, vec![Cut::over(curve.clone(), *interval)])],
                            on,
                            may_go: MayGo::No,
                        });
                    }
                }
            }
        }
    }
    // a lens beside an asked edge: a split of its face's surface that ends where the edge
    // ends (row PF2357)
    // perf: each asked edge's faces' loops read once; where it applies, a merge and one
    // imprint
    for ask in asks {
        for &a in &ask.edges {
            let Some(split) = lens_split(body, a, &asked) else {
                continue;
            };
            let s = body.edge(split)?;
            let EdgeShape::Curve { curve, interval } = s.shape() else {
                continue;
            };
            let crossed = [Crossed {
                split,
                joins: Vec::new(),
            }];
            if let Some(on) = merged(body, asks, &crossed, asked, cx) {
                return Some(PutBack {
                    floors: vec![(on.face, vec![Cut::over(curve.clone(), *interval)])],
                    on,
                    may_go: MayGo::No,
                });
            }
        }
    }
    None
}

/// Row `PF2357`: the split that, with asked edge `a`, bounds a face beside `a` (one loop of
/// the two): a split of the face's surface, not asked and not along its seam ([`on_seam`]),
/// that ends where `a` ends, as a chord cuts a lens off a closed rim's face. `None` where no
/// face beside `a` is one.
fn lens_split(body: &Brep, a: EdgeId, asked: &impl Fn(EdgeId) -> bool) -> Option<EdgeId> {
    let edge = body.edge(a)?;
    let mut ends = edge.ends();
    ends.sort_unstable();
    for fin in edge.fins() {
        let face = body.face(fin.face)?;
        if face.loops().len() != 1 {
            continue;
        }
        let uses: Vec<EdgeId> = face.uses().map(|u| u.record().edge).collect();
        let s = match *uses.as_slice() {
            [x, y] if x == a && y != a => y,
            [x, y] if y == a && x != a => x,
            _ => continue,
        };
        if asked(s) {
            continue;
        }
        let Some(split) = splits_at(body, ends[0]).find(|e| e.id() == s) else {
            continue;
        };
        let mut at = split.ends();
        at.sort_unstable();
        if at == ends && !on_seam(body, split) {
            return Some(s);
        }
    }
    None
}

/// The merged body blended as asked, the split's curve then imprinted on what the merged face
/// became, its changes told from `body`'s, `budget` charged.
///
/// # Errors
///
/// The blend's own; [`InsertError::SplitBack`] where the split is not put back; a spent
/// budget and a stop.
pub(crate) fn blend_put_back(
    back: PutBack,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let PutBack { on, floors, may_go } = back;
    restore(on.changes, (&floors, &[]), may_go, budget, cx, |cx| {
        // a floor's lines go out before the blend's other steps, so it goes through them all; a
        // corner's split goes out past them
        if may_go != MayGo::No {
            return blend_run_out(&on.body, &on.asks, opts, cx);
        }
        let earlier = crate::plan::Earlier::default();
        blend_placed(&on.body, &on.asks, opts, earlier, cx)
    })
}

/// Build on the joined faces and restore any surviving pieces of the splits.
/// Charge the imprints and report the changes from the body before the joins; what is left of each split of `old`
/// comes from its edge.
///
/// # Errors
///
/// The blend's own, a failed imprint, a spent budget or a stop.
pub(crate) fn restore(
    changes: Changes,
    (floors, old): (&[(FaceId, Vec<Cut>)], &[Drawn]),
    may_go: MayGo,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    build: impl FnOnce(&mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let before = cx.scratch.charged();
    let built = cx.metered(budget, build).and_then(|mut blended| {
        for (face, cuts) in floors.iter().rev() {
            blended = drawn_back(blended, *face, (cuts, may_go), budget, cx)?;
        }
        let Blended {
            done,
            made,
            corners,
            ends: _,
        } = blended;
        let corners = crate::made_corner::traced(corners, &changes);
        let mut changes = changes.then_by(
            done.changes,
            &done.body,
            |o| o,
            |n| spend_units(budget, cx.stop, n as u64),
        )?;
        for one in old {
            come_from(one, &mut changes, &done.body, budget, cx)?;
        }
        Ok(Blended::new(
            Done::new(done.body, changes, done.report),
            made,
            corners,
        ))
    });
    // the blend's work is in the scratch already; the reads before it and the imprints are not
    let blend = cx.scratch.charged().saturating_sub(before);
    let own = budget.used().saturating_sub(blend);
    match built {
        Ok(_) => cx.scratch.note_charged(own),
        Err(_) => cx.scratch.note_unreported(own),
    }
    built
}

/// Says in `changes`, which made `body`, that what was drawn again over the split `old` comes from its edge: the
/// edges made that are on its own curve within its part of it, and the vertex made where it ended. What a cut
/// draws past the split is on another curve or past that part.
fn come_from(
    old: &Drawn,
    changes: &mut Changes,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    // (a curve is compared span by span)
    let [a, b] = [old.interval.min(), old.interval.max()];
    let price = 1 + old.curve.spans_over(a, b) as u64;
    let zone = cx.doc.resolution().approx().mm();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for (e, from) in &mut changes.edges.created {
        spend_units(budget, cx.stop, price)?;
        let Some(edge) = body.edge(*e) else { continue };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if old.interval.contains_value(interval.mid(), 0.0) && *curve == old.curve {
            let mut all = from.as_slice().to_vec();
            all.push(Origin::Edge(old.split));
            *from = Origins::new(all);
            ends.extend(edge.ends());
        }
    }
    let Some((far, at)) = old.far else {
        return Ok(());
    };
    for (v, from) in &mut changes.vertices.created {
        spend_units(budget, cx.stop, 1)?;
        let there = |v: scx_brep::Vertex<'_>| (v.point() - at).length() <= zone;
        if ends.contains(v) && body.vertex(*v).is_some_and(there) {
            let mut all = from.as_slice().to_vec();
            all.push(Origin::Vertex(far));
            *from = Origins::new(all);
        }
    }
    Ok(())
}

/// `blended` with those of `cuts` that cut what its face `face` became drawn on it again, all it
/// said kept. The face may be gone where `may_go`.
///
/// # Errors
///
/// [`InsertError::SplitBack`], a spent `budget` and a stop.
fn drawn_back(
    blended: Blended,
    face: FaceId,
    (cuts, may_go): (&[Cut], MayGo),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blended;
    let became: Vec<FaceId> = match done.changes.faces.split_of(face) {
        Some(s) => s.pieces.clone(),
        None if done.body.face(face).is_some() => vec![face],
        None if may_go == MayGo::Renamed => done.changes.faces.kept(face),
        None => Vec::new(),
    };
    if became.is_empty() && may_go == MayGo::No {
        let cause = BackError::Pieces(0);
        return Err(InsertError::SplitBack { face, cause });
    }
    let mut changes = done.changes;
    let mut body = done.body;
    // what the blend says of an entity it used up (a pick) stands; the rest goes on to what the
    // imprints make of it
    let (mut said, mut of_body): (Vec<Warning>, Vec<Warning>) = done
        .report
        .warnings
        .into_iter()
        .partition(|w| gone(&body, w.entity));
    for onto in became {
        let imprinted =
            imprint_met(&body, onto, cuts.to_vec(), budget, cx).map_err(|e| match e {
                BooleanError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                BooleanError::Cancelled => InsertError::Stopped,
                e => InsertError::SplitBack {
                    face,
                    cause: BackError::Imprint(e),
                },
            })?;
        let Some(next) = imprinted else { continue };
        of_body = carried(&of_body, None, &next.changes, &next.body);
        of_body.extend(next.report.warnings);
        changes = changes.then_by(
            next.changes,
            &next.body,
            |o| o,
            |n| spend_units(budget, cx.stop, n as u64),
        )?;
        body = next.body;
    }
    let mut report = reported(&body, budget.used());
    said.append(&mut of_body);
    said.append(&mut report.warnings);
    said.sort();
    report.warnings = marked(said, &body);
    report.warnings.dedup();
    Ok(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    ))
}

/// Whether `body` no longer has the face, edge or vertex `entity`.
pub(crate) fn gone(body: &Brep, entity: Entity) -> bool {
    match entity {
        Entity::Face(f) => body.face(f).is_none(),
        Entity::Edge(e) => body.edge(e).is_none(),
        Entity::Vertex(v) => body.vertex(v).is_none(),
        Entity::Region(_) | Entity::Shell(_) => false,
    }
}

/// Those of `cuts` that cut the face `onto` of `body`, imprinted on it at once; `None` where none
/// does. One the imprint certifies cuts nothing of the face ([`CutRefusal::Misses`]) is left out: the
/// whole split lay in what the blend took (or along its rail) or on another piece, and nothing is
/// put back, as `crate::split_support` leaves none (not a second try: the blend is the one built).
/// Every reading comes off `budget`, one that ends at such a curve too.
///
/// # Errors
///
/// The imprint's other refusals, a spent `budget` and a stop.
// perf: PF9587: each curve left out costs the reading of the curves again
fn imprint_met(
    body: &Brep,
    onto: FaceId,
    mut cuts: Vec<Cut>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, BooleanError> {
    while !cuts.is_empty() {
        let since = cx.scratch.unreported();
        let made = cx.metered(budget, |cx| imprint_curves(body, onto, &cuts, cx));
        let work = match &made {
            Ok(i) => i.done.report.work,
            Err(_) => cx.scratch.take_unreported(since),
        };
        budget
            .charge(work)
            .map_err(|e| BooleanError::Exhausted { limit: e.limit })?;
        match made {
            Ok(i) => return Ok(Some(i.done)),
            Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(i))))
                if i < cuts.len() =>
            {
                cuts.remove(i);
            }
            Err(e) => return Err(e),
        }
    }
    Ok(None)
}

impl scx_brep::Located for BackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Imprint(c0) => c0.loci(),
            Self::Pieces(..) | Self::NotOne => Vec::new(),
        }
    }
}

mod floor;
mod nets;
mod zone;

pub(crate) use floor::{Meter, floor_splits};
pub(crate) use zone::{BLOCK, in_blocks};

#[cfg(test)]
mod tests;
