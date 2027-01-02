// Written for solidcorex. Apache-2.0.
//! The splits of one surface taken out where asked edges meet (row `PF898`, the pin's
//! `without_splits_at_picks`, pin #16654 and #23831): a Boolean leaves the
//! seams and cuts of its operands on a tube's cylinder, as edges between two faces on one
//! surface, and where such a split ends at a vertex of the chain the blend meets a corner the
//! solid does not have.
//!
//! **Where.** At a vertex two or more asked edges end at (a closed one ends there twice) whose
//! other edges are all splits, or a closed face's own seam. The splits there go and the faces
//! beside them become one ([`Draft::merge_faces`]); a vertex that leaves with two edges of one
//! curve goes too, and its two edges are one. A vertex three asked edges share stays, a corner
//! without its splits. A vertex with any other edge is a corner of the solid: its splits stay,
//! and so does a split that runs from it to a vertex whose splits go.
//!
//! **One surface** is two equal ones, two analytic records of one point set on other frames
//! ([`scx_surface::same_surface`], with the same side out: a revolve's collinear profile
//! pieces make two cones of one apex and half-angle, row `PF1290`), or a spline beside an
//! analytic one (pin #23831, its `cover_spline_by_analytic`): an operand's cylinder, refitted
//! over a piece of it. Where two analytic records are one, the second face is put on the
//! first's surface, its bound the rounding `same_surface` reads them within (one point set to
//! the records' own rounding, not within the zone: planes a near-straight kink apart stay two
//! faces), and the two asked
//! edges left at the vertex, two records of one line, join as copies
//! ([`Draft::join_curves_at`]). The spline
//! face goes onto the analytic surface where the whole of it is proved within the
//! approximation tolerance of it ([`on_analytic`]) and the two have the same side out. Its
//! pcurves are written again, exact or with their certified gap, and where one of its edges
//! records its accuracy, the record takes in the proved bound ([`farther`]). Where the proof
//! or a pcurve is refused, the two are not one and the split stays.
//!
//! **Two passes.** Whether a split can go is the merge's to say (two faces may share an edge
//! that is kept). A vertex that still has one after the first pass counts as a corner of the
//! solid, and a second pass, on the body as given, leaves its splits alone.
//!
//! **A closed face's own seam** (the face on both its sides) does not make a vertex a corner:
//! it is there for the surface, not for the solid, and it stays.
//!
//! **When not.** With a setback asked, or an ask for a chamfer or a size that varies; and where
//! two asked edges would be joined while the asks are not all of one size and section, since
//! the joined edge takes one. The body is then blended as given. The splits are not put back.
//!
//! **Equal chamfers on a split ruling** (ruling 12-07, PF1290's chamfer leaving the face):
//! taken out as a round's, decided up front from the chain, where every vertex asked edges
//! meet at holds two of them, collinear pieces of one line (to the records' rounding) on one
//! plane face, the faces on their other side cones, and every split there lies between two
//! cones that [`scx_surface::same_surface`] reads as one. The chamfer then meets one cone face
//! and one edge, as the round does (the cone wall's region, [`crate::cone_wall`], takes one
//! edge). The pin keeps the split for chamfers (two cone faces, the same volume): docs/12
//! `split-ruling-chamfer-one-cone-face`. Any other chamfer keeps the body as given.
//!
//! **A picked run split into pieces** (rows `PF9244`, `PF9245`, [`at_far_edges`]). Which edge a
//! blend keeps is a matter of the shape, never of how a line or circle is divided, and the rules
//! for a face's far edge are read on one picked edge ([`crate::outline`]). So where a blend comes
//! to a far edge beside such a run or passes it, the run is made one edge before anything counts
//! the picks: each vertex where two picks of one size and section meet and nothing else of the
//! solid does goes, with the splits of one surface that end there, for chamfers of every kind
//! too and also where the arcs of one circle are written as several records ([`circles_held`]). A
//! run that closes on itself is joined under either option. An open one is only where edges are
//! to be kept and it ends as one that keeps them does ([`crate::outline::ends_as_one_kept`]): any
//! other rolls past the same in its pieces, and a whole arc that runs on into straight sides may be
//! refused, or come out unsound, where its pieces build. A chamfer keeps no outer edge, so its
//! pieces stay there. A straight run that reaches none itself but stands across a face from a pick that
//! does is made one edge too ([`across_from_one`], row `PF13149`). A vertex that a setback, a corner's style or a turn's rule names is the
//! caller's, and stays; a setback on a piece at its other end goes on with the edge the piece goes
//! into. Elsewhere the body is left to the rules above.
//!
//! **Beside the seam steps** ([`crate::seam_pieces`]). This one takes out edges between two
//! faces on one surface, and runs first. The other two turn the own seam of a closed face,
//! which no merge can take out: one off a chain it splits, before the blend, the other off an
//! end that was refused, after it. Both work on the body this step leaves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, NotHonoured, Proofs, Warning, WarningKind};
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::circle_gap::one_circle;
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Cert, Claim, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::certificate::{Analytic, Proof, on_analytic};
use scx_surface::{Surface, SurfaceError};

use crate::corner::{BlendOptions, EdgeExtension, EdgeTurn, SetBack};
use crate::divided_strip::Strips;
use crate::flat::Halt;
use crate::made_merge::share;
use crate::plan::BlendAsk;
use crate::{Chamfer, InsertError, Size};

/// The pieces and points one spline face's proof and its pcurves may take of the caller's budget
/// ([`share`]): past it the face is not proved to be on the surface beside it, and the split stays.
pub(crate) const BUDGET: u64 = 1 << 20;

/// The body without the splits where its asks meet, its changes, and the asks on it.
pub(crate) struct Clean {
    /// The body without them.
    pub body: Brep,
    /// What taking them out changed.
    pub changes: Changes,
    /// The asks on it, without those whose every edge was joined into another ask's.
    pub asks: Vec<BlendAsk>,
    /// The place of each of `asks` among the asks given.
    pub places: Vec<usize>,
    /// The turn rules on it ([`BlendOptions::edge_turns`]): a joined edge's ends each keep
    /// the rule of the asked edge they were the end of ([`ends_keep_their_rules`]).
    pub turns: Vec<EdgeTurn>,
    /// What closes the ends of single rounds ([`BlendOptions::edge_extensions`]), carried as the turn
    /// rules are.
    pub extensions: Vec<EdgeExtension>,
    /// Whether the asks are of one size and section, or no edge went into another.
    one_size: bool,
    /// The joins made, in order: the edge left and the one that went into it.
    joins: Vec<(EdgeId, EdgeId)>,
}

impl Clean {
    /// The edge of [`Clean::body`] that `e` is part of.
    fn now(&self, e: EdgeId) -> EdgeId {
        self.joins
            .iter()
            .fold(e, |e, &(left, gone)| if e == gone { left } else { e })
    }

    /// `asked` on [`Clean::body`], each on the edge its own is part of now. Its vertex is an end of
    /// that edge too: a piece goes at no vertex a setback on it names ([`at_far_edges`]).
    pub(crate) fn setbacks(&self, asked: &[SetBack]) -> Vec<SetBack> {
        asked
            .iter()
            .map(|&s| SetBack {
                edge: self.now(s.edge),
                ..s
            })
            .collect()
    }

    /// Names in `warnings` each of the setbacks `asked` that is not honoured by the edge it was asked
    /// on, where that went into another.
    pub(crate) fn name_setbacks(&self, asked: &[SetBack], warnings: &mut [Warning]) {
        for s in asked {
            let (now, Some(at)) = (Entity::Edge(self.now(s.edge)), s.vertex) else {
                continue;
            };
            for w in warnings.iter_mut().filter(|w| w.entity == now) {
                if let WarningKind::PickNotHonoured {
                    why:
                        NotHonoured::SetbackAtRoundEnd { vertex }
                        | NotHonoured::SetbackAtJoin { vertex }
                        | NotHonoured::SetbackAtBridge { vertex }
                        | NotHonoured::SetbackAtSweptTurn { vertex },
                } = w.kind
                    && vertex == at
                {
                    w.entity = Entity::Edge(s.edge);
                }
            }
        }
    }
}

/// The relative rounding within which two analytic records of one surface agree (64 ulps
/// of the farthest coordinate): their numbers are each computed from one profile, by other
/// routes.
const ROUND_OFF: f64 = 64.0 * f64::EPSILON;

/// [`Clean`] for `asks` on `body`; `None` where no split comes out (module docs).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn out(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Clean>, InsertError> {
    let constant = |a: &BlendAsk| matches!(a.size, Size::Radius(_) | Size::ChordWidth(_));
    let chamfer = |a: &BlendAsk| matches!(a.size, Size::Chamfer(Chamfer::Equal(_)));
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let rounds = asks.iter().all(constant);
    if !rounds && !asks.iter().all(chamfer) {
        return Ok(None);
    }
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut ends: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &e in &picks {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        for v in edge.ends() {
            *ends.entry(v).or_default() += 1;
        }
    }
    ends.retain(|_, n| *n >= 2);
    // equal chamfers only on a ruling split in two (module docs), decided before any merge
    let cones = !rounds;
    if cones && !ends.keys().all(|&v| ruling_split(body, v, &picks)) {
        return Ok(None);
    }
    // the edges not asked at each, `None` where one of them is an edge of the solid
    let mut splits: BTreeMap<VertexId, Option<Vec<EdgeId>>> = BTreeMap::new();
    let mut covers = Covers::default();
    for &v in ends.keys() {
        let found = splits_at(body, v, &picks, cones, &mut covers, budget, cx)?;
        splits.insert(v, found);
    }
    let mut at: BTreeSet<VertexId> = splits
        .iter()
        .filter(|(_, s)| s.is_some())
        .map(|(v, _)| *v)
        .collect();
    for _ in 0..2 {
        let free = free_at(body, &splits, &at);
        if free.is_empty() {
            return Ok(None);
        }
        let Some(draft) = without(body, &free, &covers, budget, cx)? else {
            return Ok(None);
        };
        let held: Vec<VertexId> = at
            .iter()
            .copied()
            .filter(|v| {
                splits.get(v).into_iter().flatten().flatten().any(|e| {
                    free.contains(e) && draft.edge(*e).is_some_and(|e| !own_seam(e.fins()))
                })
            })
            .collect();
        if held.is_empty() {
            return Ok(joined(draft, asks, opts, (&at, true), cx).filter(|c| c.one_size));
        }
        for v in held {
            at.remove(&v);
        }
    }
    Ok(None)
}

/// [`Clean`] for `asks` on `body` where a run of picks split into pieces comes to a face's
/// far edge or passes it (rows `PF9244`, `PF9245`, module docs); `None` where no two picks meet, none
/// reaches one, or no vertex goes.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: the ends of the picks; where two meet at a vertex, `foot_beside` for each pick there up to
// the first that reaches a far edge; where one does, one edit of the body
pub(crate) fn at_far_edges(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Clean>, InsertError> {
    let mut ends: BTreeMap<VertexId, Vec<(EdgeId, usize)>> = BTreeMap::new();
    for (i, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            for v in body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec()) {
                ends.entry(v).or_default().push((e, i));
            }
        }
    }
    // a setback on a pick at its other end goes on with the edge the pick goes into
    // ([`Clean::setbacks`]); any other at an edge here holds the vertex
    let goes_on = |s: &SetBack, v: VertexId| {
        let Some(edge) = body.edge(s.edge) else {
            return true;
        };
        let on = edge.ends();
        !on.contains(&v)
            || s.vertex.is_some_and(|w| w != v && on.contains(&w))
                && asks.iter().any(|a| a.edges.contains(&s.edge))
    };
    let named = |v: VertexId| {
        opts.corner_at.iter().any(|c| c.vertex == v)
            || opts.edge_turns.iter().any(|t| t.vertex == Some(v))
            || opts
                .setbacks
                .iter()
                .any(|s| s.vertex == Some(v) || !goes_on(s, v))
    };
    ends.retain(|&v, at| {
        matches!(at.as_slice(), &[(e, i), (o, j)] if e != o
            && matches!((asks.get(i), asks.get(j)), (Some(a), Some(b))
                if a.size == b.size && a.section == b.section)
            && !named(v)
            && crate::outline::one_curve(body, e, o))
    });
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    let mut left: BTreeSet<VertexId> = ends.keys().copied().collect();
    while let Some(v) = left.pop_first() {
        let run = Run::of(body, v, &ends, &mut left);
        let whole = match run.ends {
            None => true,
            // an open run on its own: one that keeps its far edge asks for it, any other is
            // built in its pieces as it is whole
            Some(ends) => {
                opts.edge_overflow != crate::EdgeOverflow::RollPast
                    && crate::outline::ends_as_one_kept(body, ends, cx.promotes())
            }
        };
        if !whole {
            continue;
        }
        let mut reaches = false;
        for &(e, i) in &run.pieces {
            if let Some(ask) = asks.get(i)
                && crate::outline::reaches_far_edge(body, ask, e, budget, cx.stop)?
            {
                reaches = true;
                break;
            }
        }
        if reaches || across_from_one(body, asks, &run, budget, cx)? {
            at.extend(run.at);
        }
    }
    if at.is_empty() {
        return Ok(None);
    }
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut covers = Covers::default();
    let mut splits: BTreeMap<VertexId, Option<Vec<EdgeId>>> = BTreeMap::new();
    for &v in &at {
        let found = splits_at(body, v, &picks, false, &mut covers, budget, cx)?;
        splits.insert(v, found);
    }
    let at: BTreeSet<VertexId> = splits
        .iter()
        .filter(|(_, s)| s.is_some())
        .map(|(v, _)| *v)
        .collect();
    let free = free_at(body, &splits, &at);
    Ok(without(body, &free, &covers, budget, cx)?
        .and_then(|draft| joined(draft, asks, opts, (&at, false), cx))
        .filter(|c| c.body.edges().len() < body.edges().len())
        .map(|mut c| {
            // a chamfer's first face, where it went into another
            for a in &mut c.asks {
                if let Size::Chamfer(chamfer) = a.size {
                    a.size = Size::Chamfer(
                        chamfer
                            .with_along(|f| c.changes.faces.kept(f).first().copied().unwrap_or(f)),
                    );
                }
            }
            c
        }))
}

/// Whether a straight run of a round stands across a face from another round's parallel pick, and the
/// larger of the two comes to a far edge beside either (row `PF13149`): the two may be one corner
/// ([`crate::flat_corner::over_far_edge`]), which is read on whole edges.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13149: only for a run in pieces that comes to no far edge itself: the edges of its two faces, the
// asked edges, and the lines of those of them that are rounds on those faces, a spline by its poles
fn across_from_one(
    body: &Brep,
    asks: &[BlendAsk],
    run: &Run,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    use crate::flat_corner::{line_paid, two_faces};
    let tol = cx.doc.resolution().approx().mm();
    let round = |a: &BlendAsk| match (&a.size, a.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        _ => None,
    };
    let Some(&(e, place)) = run.pieces.first() else {
        return Ok(false);
    };
    let Some((own, r)) = asks.get(place).and_then(|a| Some((a, round(a)?))) else {
        return Ok(false);
    };
    let mut walk = crate::kept_first::Walk::new(budget, cx.stop);
    let Some((_, t, long)) = line_paid(body, e, tol, || walk.step())? else {
        return Ok(false);
    };
    let piece = |o: EdgeId| (run.pieces.range((o, 0)..).next()).is_some_and(|p| p.0 == o);
    let mut beside: BTreeSet<EdgeId> = BTreeSet::new();
    for f in two_faces(body, e).into_iter().flatten() {
        for l in body.face(f).into_iter().flat_map(Face::loops) {
            for u in l.uses() {
                walk.step()?;
                let o = u.edge().id();
                if !piece(o) {
                    beside.insert(o);
                }
            }
        }
    }
    let mut across: Vec<(EdgeId, &BlendAsk)> = Vec::new();
    for ask in asks {
        for &o in &ask.edges {
            walk.step()?;
            let Some(s) = round(ask).filter(|_| beside.contains(&o)) else {
                continue;
            };
            let parallel = line_paid(body, o, tol, || walk.step())?
                .is_some_and(|(_, u, far)| t.cross(u).length() * long.max(far) <= tol);
            if parallel {
                // the corner's round has the larger radius, and may pass the far edge of either side
                across.push((o, if s > r { ask } else { own }));
            }
        }
    }
    for (o, larger) in across {
        for x in [e, o] {
            if crate::outline::reaches_far_edge(body, larger, x, budget, cx.stop)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The pieces of one line or circle picked one after another.
struct Run {
    /// Each with the place of its ask.
    pieces: BTreeSet<(EdgeId, usize)>,
    /// The vertices between them.
    at: BTreeSet<VertexId>,
    /// The two pieces it ends with and where; `None` where it closes on itself.
    ends: Option<[(EdgeId, VertexId); 2]>,
}

impl Run {
    /// The run through `v`, `between` the two pieces that meet at each vertex of such a run; its
    /// vertices are taken out of `left`.
    fn of(
        body: &Brep,
        v: VertexId,
        between: &BTreeMap<VertexId, Vec<(EdgeId, usize)>>,
        left: &mut BTreeSet<VertexId>,
    ) -> Self {
        let (mut pieces, mut at) = (BTreeSet::new(), BTreeSet::from([v]));
        let mut ends = Vec::new();
        let mut next = vec![v];
        while let Some(v) = next.pop() {
            left.remove(&v);
            for &(e, i) in between.get(&v).into_iter().flatten() {
                if !pieces.insert((e, i)) {
                    continue;
                }
                for w in body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec()) {
                    if !between.contains_key(&w) {
                        ends.push((e, w));
                    } else if at.insert(w) {
                        next.push(w);
                    }
                }
            }
        }
        Self {
            pieces,
            at,
            ends: <[_; 2]>::try_from(ends).ok(),
        }
    }
}

/// `body` in edit with the splits `free` gone, the faces beside them put on the surfaces that
/// cover them; `None` where a face does not go on one or a merge fails.
///
/// # Errors
///
/// A spent budget or a stop.
fn without(
    body: &Brep,
    free: &BTreeSet<EdgeId>,
    covers: &Covers,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Draft>, InsertError> {
    let mut draft = body.edit();
    if free.is_empty() {
        return Ok(Some(draft));
    }
    let kept: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !free.contains(e))
        .collect();
    let beside: BTreeSet<FaceId> = free
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(|e| e.fins().map(|f| f.face))
        .collect();
    for (face, cover) in covers.on.iter().filter(|(f, _)| beside.contains(f)) {
        if !goes_on(&mut draft, *face, cover, covers.cap, budget, cx)? {
            return Ok(None);
        }
    }
    Ok(draft.merge_faces(&kept, cx.doc).is_ok().then_some(draft))
}

/// Whether `face` of `draft` goes on `cover` ([`put`]) within `cap` units of `budget`.
///
/// # Errors
///
/// Those of [`share`].
fn goes_on(
    draft: &mut Draft,
    face: FaceId,
    cover: &(Surface, Length),
    cap: u64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    share(budget, cap, cx.stop, |own| {
        put(draft, face, cover, own, cx).is_some()
    })
}

/// Whether the asked edges at `v` are two collinear pieces of one line, to the records'
/// rounding ([`ROUND_OFF`]), with one plane face beside both and a cone on the other side of
/// each (the module docs, equal chamfers on a split ruling).
fn ruling_split(body: &Brep, v: VertexId, picks: &BTreeSet<EdgeId>) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let asked: Vec<_> = vertex.edges().filter(|e| picks.contains(&e.id())).collect();
    let [a, b] = asked.as_slice() else {
        return false;
    };
    let line = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            let far = ends
                .iter()
                .map(|p| p.to_vec().length())
                .fold(1.0_f64, f64::max);
            let tol = ROUND_OFF * far;
            crate::flat::line_of(curve, *interval, tol).map(|l| (l, ends, tol))
        }
        EdgeShape::Collapsed => None,
    };
    let (Some(((p, d), _, ta)), Some((_, [q0, q1], tb))) = (line(a), line(b)) else {
        return false;
    };
    let off = |q: Point3| {
        let w = q - p;
        (w - d * w.dot(d)).length()
    };
    if off(q0) > ta.max(tb) || off(q1) > ta.max(tb) {
        return false;
    }
    let faces = |e: &scx_brep::Edge<'_>| e.fins().map(|f| f.face).collect::<Vec<_>>();
    let (fa, fb) = (faces(a), faces(b));
    let kind = |f: FaceId| body.face(f).map(|x| x.surface().clone());
    let plane = fa
        .iter()
        .find(|f| fb.contains(f) && matches!(kind(**f), Some(Surface::Plane(_))));
    let Some(&plane) = plane else {
        return false;
    };
    fa.len() == 2
        && fb.len() == 2
        && fa
            .iter()
            .chain(&fb)
            .filter(|&&f| f != plane)
            .all(|&f| matches!(kind(f), Some(Surface::Cone(_))))
}

/// The edges at `v` that are not asked and lie between two faces on one surface (between two
/// cones only, where `cones`); `None` where another edge not asked ends there that is not a
/// closed face's own seam.
///
/// # Errors
///
/// A spent budget or a stop.
fn splits_at(
    body: &Brep,
    v: VertexId,
    picks: &BTreeSet<EdgeId>,
    cones: bool,
    covers: &mut Covers,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let mut out = Vec::new();
    for e in vertex.edges() {
        if picks.contains(&e.id()) || own_seam(e.fins()) {
            continue;
        }
        let mut faces = e.fins().map(|f| body.face(f.face));
        let (Some(Some(a)), Some(Some(b)), None) = (faces.next(), faces.next(), faces.next())
        else {
            return Ok(None);
        };
        let cone = |f: &Face<'_>| matches!(f.surface(), Surface::Cone(_));
        if cones && !(cone(&a) && cone(&b)) {
            return Ok(None);
        }
        // an edge along the seam of either face's closed surface is no split the pin takes
        // out (its `is_topological`, cheap test 4: an iso-line of a closed direction on the
        // domain's boundary): the vertex is a corner of the solid (row PF2363). Kept here where
        // the seam runs on at its far end between two other faces, so each piece keeps a face
        // of its own beyond it, as in the pin; elsewhere it is taken out as before (a choice
        // past the pin: one face beyond both pieces, the twin a turned seam gives, #26811)
        if [a.id(), b.id()]
            .into_iter()
            .any(|f| crate::split_back::on_seam_of(body, e, f))
            && runs_on(body, e, v, [a.id(), b.id()])
        {
            return Ok(None);
        }
        if !covers.one(body, a, b, budget, cx)? {
            return Ok(None);
        }
        out.push(e.id());
    }
    Ok(Some(out))
}

/// Whether split `e` (between faces `pieces`), at its end away from `v`, meets two or more
/// faces other than its pieces: the split's line runs on between them. Reads only.
fn runs_on(body: &Brep, e: scx_brep::Edge<'_>, v: VertexId, pieces: [FaceId; 2]) -> bool {
    let Some(w) = e.ends().into_iter().find(|&w| w != v) else {
        return false;
    };
    let Some(vertex) = body.vertex(w) else {
        return false;
    };
    let mut others = BTreeSet::new();
    for x in vertex.edges() {
        others.extend(x.fins().map(|f| f.face).filter(|f| !pieces.contains(f)));
    }
    others.len() >= 2
}

/// The spline faces proved to lie on the analytic surface of the face beside them, each with
/// that surface and the proved bound of its distance from it (the module docs).
struct Covers {
    /// Each such face's surface and bound.
    on: BTreeMap<FaceId, (Surface, Length)>,
    /// What each proof and each move may take of the caller's budget ([`BUDGET`]).
    cap: u64,
}

impl Default for Covers {
    fn default() -> Self {
        Self {
            on: BTreeMap::new(),
            cap: BUDGET,
        }
    }
}

impl Covers {
    /// Whether the faces at a split are on one surface, each as it is or as covered; a cover
    /// found for that is kept. A proof that needs more than the cap is none, and its work is paid.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn one(
        &mut self,
        body: &Brep,
        a: Face<'_>,
        b: Face<'_>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let now = |f: Face<'_>| {
            self.on
                .get(&f.id())
                .map_or_else(|| f.surface(), |(s, _)| s)
                .clone()
        };
        let (sa, sb) = (now(a), now(b));
        if sa == sb {
            return Ok(true);
        }
        // two analytic records of one point set written on other frames (a revolve's collinear
        // profile pieces: two cones of one apex and half-angle, row PF1290): `b` is put on
        // `a`'s surface where the two have the same side out. One point set to the rounding
        // of the records' own numbers, not within the zone: two planes a near-straight kink
        // apart are two faces, and the kink stays an edge
        if let Some(round_off) = one_point_set(a, b, &sa, &sb)
            && share(budget, self.cap, cx.stop, |own| {
                side_alike(b, &sb, &sa, own, cx)
            })?
        {
            let cover = (sa.clone(), round_off.zone());
            if goes_on(&mut body.edit(), b.id(), &cover, self.cap, budget, cx)? {
                self.on.insert(b.id(), cover);
                return Ok(true);
            }
        }
        for (f, own, to) in [(a, &sa, &sb), (b, &sb, &sa)] {
            if !matches!(own, Surface::Nurbs(_)) {
                continue;
            }
            // what ends the reading is told apart by `share`: its own cap is no proof
            let proved = share(budget, self.cap, cx.stop, |own| lies_on_by(f, to, own, cx))?;
            let Ok(Some(bound)) = proved else {
                continue;
            };
            let cover = (to.clone(), bound);
            if goes_on(&mut body.edit(), f.id(), &cover, self.cap, budget, cx)? {
                self.on.insert(f.id(), cover);
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The rounding within which `sa` (face `a`'s surface, or the one it is to go on) and `sb`
/// (`b`'s) are two analytic records of one point set over the two faces' boxes, where they
/// are ([`scx_surface::same_surface`] at [`ROUND_OFF`] of the farthest coordinate): one point
/// set to the records' own rounding, not within the zone, so planes a near-straight kink
/// apart stay two faces.
pub(crate) fn one_point_set(
    a: Face<'_>,
    b: Face<'_>,
    sa: &Surface,
    sb: &Surface,
) -> Option<Resolution> {
    let (over, round_off) = round_off(a, b)?;
    scx_surface::same_surface(sa, sb, &over, round_off).then_some(round_off)
}

/// The box of two faces, and the rounding their records' numbers agree within
/// ([`ROUND_OFF`] of its farthest coordinate).
pub(crate) fn round_off(a: Face<'_>, b: Face<'_>) -> Option<(Extent3d, Resolution)> {
    let over = a.bounding_box()?.union(b.bounding_box()?);
    Some((over, rounding(&over)?))
}

/// The rounding numbers over the box `over` agree within ([`ROUND_OFF`] of its farthest
/// coordinate).
pub(crate) fn rounding(over: &Extent3d) -> Option<Resolution> {
    let far = over
        .max_distance_to_point(Point3::new(0.0, 0.0, 0.0))
        .max(1.0);
    Resolution::new(Length::from_mm(ROUND_OFF * far))
}

/// Whether face `f`, on `own`, has the same side out as `to` where `to` meets it: their
/// normals at the middle of `f`'s box and its foot on `to` point one way.
///
/// The work is charged to `budget`; where it runs out, `false`.
pub(crate) fn side_alike(
    f: Face<'_>,
    own: &Surface,
    to: &Surface,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> bool {
    let side = [Approach::Above; 2];
    let Some(mid) = f.uv_box().map(|r| r.evaluate(0.5, 0.5)) else {
        return false;
    };
    let Ok(foot) = to.invert(own.point(mid), None, None, budget, cx.stop) else {
        return false;
    };
    match (own.normal(mid, side), to.normal(foot.foot().at, side)) {
        (Some(n), Some(m)) => n.as_vec().dot(m.as_vec()) > 0.0,
        _ => false,
    }
}

/// The proved bound of the distance of spline face `f` from `to`, where it is within the
/// approximation tolerance of it and has the same side out. A NURBS face is read over its
/// `uv` box; a procedural one (a blend's net, row `PF5146`) by its net there, the gap of
/// its points from the net's ([`scx_surface::Procedural::net_pad`], 0 for a blend's placed
/// net) added to the bound. Any other kind, and a net that states an estimate: `None`.
///
/// On an allowance of its own, for a read that has no caller's budget ([`crate::kept()`]).
pub(crate) fn lies_on(f: Face<'_>, to: &Surface, cx: &Cx<'_>) -> Option<Length> {
    lies_on_by(f, to, &mut Budget::new(BUDGET), cx).ok()?
}

/// [`lies_on`] on the caller's `budget`: a reading that ends for want of it, or at a stop, is no answer.
///
/// # Errors
///
/// [`Halt`].
pub(crate) fn lies_on_by(
    f: Face<'_>,
    to: &Surface,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Length>, Halt> {
    let mut halt = None;
    let bound = lies_on_or(f, to, budget, &mut halt, cx);
    halt.map_or(Ok(bound), Err)
}

/// [`lies_on_by`], what ended it in `halt`.
fn lies_on_or(
    f: Face<'_>,
    to: &Surface,
    budget: &mut Budget,
    halt: &mut Option<Halt>,
    cx: &Cx<'_>,
) -> Option<Length> {
    let mut read = |e: &SurfaceError| match e {
        SurfaceError::Exhausted(e) => *halt = Some(Halt::Exhausted(*e)),
        SurfaceError::Stopped => *halt = Some(Halt::Stopped),
        _ => {}
    };
    let kind = Analytic::of(to)?;
    let region = f.uv_box()?;
    let (whole, pad) = match f.surface() {
        Surface::Nurbs(_) => (f.surface().clone(), 0.0),
        Surface::Procedural(p) => {
            // an estimate bounds nothing, in any mode (row PF7071): no caller asks of an offset
            if p.pad_is_estimate() {
                return None;
            }
            let (net, pad) = p.net_over(&region)?;
            (Surface::Nurbs(Arc::clone(net)), pad)
        }
        _ => return None,
    };
    let Surface::Nurbs(piece) = whole.restrict(region).ok()? else {
        return None;
    };
    let tol = Accuracy::new(cx.doc.resolution().approx())?;
    let Proof::Proved { bound } = on_analytic(&piece, &kind, tol, budget, cx.stop)
        .inspect_err(&mut read)
        .ok()?
    else {
        return None;
    };
    let bound = if pad > 0.0 {
        Length::from_mm(round_up(bound.mm() + pad))
    } else {
        bound
    };
    let (mid, side) = (region.evaluate(0.5, 0.5), [Approach::Above; 2]);
    let foot = to
        .invert(f.surface().point(mid), None, None, budget, cx.stop)
        .inspect_err(&mut read)
        .ok()?;
    let (n, m) = (
        f.surface().normal(mid, side)?,
        to.normal(foot.foot().at, side)?,
    );
    (n.as_vec().dot(m.as_vec()) > 0.0).then_some(bound)
}

/// Puts `face` on the surface that covers it in `draft`: its edges' records first (the
/// edges it has in `draft`), then its pcurves written again. `None`, with the draft part
/// changed, where an edge's curve stands off the surface by more than its reach, or `budget`,
/// charged with the pcurves' work, runs out.
pub(crate) fn put(
    draft: &mut Draft,
    face: FaceId,
    (surface, bound): &(Surface, Length),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Option<()> {
    put_by(draft, face, (surface, *bound), budget, cx).ok()?
}

/// [`put`], what ended it for want of `budget` or at a stop told.
///
/// # Errors
///
/// [`Halt`].
pub(crate) fn put_by(
    draft: &mut Draft,
    face: FaceId,
    cover: (&Surface, Length),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<()>, Halt> {
    let mut halt = None;
    let done = put_or(draft, face, cover, budget, &mut halt, cx);
    halt.map_or(Ok(done), Err)
}

/// [`put_by`], what ended it in `halt`.
fn put_or(
    draft: &mut Draft,
    face: FaceId,
    (surface, bound): (&Surface, Length),
    budget: &mut Budget,
    halt: &mut Option<Halt>,
    cx: &Cx<'_>,
) -> Option<()> {
    let limit = budget.limit();
    let mut read = |e: &scx_brep::PcurveWriteError| match e.kind() {
        ErrorKind::Exhausted => *halt = Some(Halt::Exhausted(Exhausted { limit })),
        ErrorKind::Cancelled => *halt = Some(Halt::Stopped),
        _ => {}
    };
    let edges: BTreeSet<EdgeId> = draft
        .face(face)?
        .uses()
        .filter_map(|u| u.edge().map(scx_brep::Edge::id))
        .collect();
    for e in edges {
        let geom = draft.edge_mut(e)?;
        if let Some(rec) = &geom.accuracy {
            geom.accuracy = Some(Arc::new(farther(rec, bound)?));
        }
    }
    draft.edit_face(face, |rec| rec.surface = surface.clone())?;
    let res = cx.doc.resolution();
    // on a net a blend's rail has no exact form, so its pcurve is fitted there, as the blend
    // writes it; an analytic surface takes its closed forms and projections. The move is
    // optional and wants a proved gap, so the fit is the certified one in both modes: a sampled
    // fit would leave the face split under Sample alone.
    let gaps: Vec<(EdgeId, f64)> = if matches!(surface, Surface::Nurbs(_)) {
        let fitted = draft
            .write_pcurves_fitting(face, cx.doc, Proofs::Prove, budget, cx.stop)
            .inspect_err(&mut read)
            .ok()?;
        // no pcurve whose gap is an estimate, and no edge's accuracy lowered
        if fitted
            .iter()
            .any(|f| f.deferred || !f.proved || f.raise.is_some())
        {
            return None;
        }
        fitted.iter().map(|f| (f.edge, f.bound)).collect()
    } else {
        draft
            .write_pcurves_projecting(face, cx.doc, res.approx(), budget, cx.stop)
            .inspect_err(&mut read)
            .ok()?
            .iter()
            .map(|p| (p.edge, p.gap.upper()))
            .collect()
    };
    gaps.iter()
        .all(|&(e, gap)| {
            let rec = draft.edge(e).and_then(scx_brep::Edge::accuracy);
            let reach = rec.map_or(0.0, |r| r.acc.length().mm());
            gap <= reach.max(res.zone().mm())
        })
        .then_some(())
}

/// What an edge's record says once one of its faces has moved by up to `by`: its curve is that
/// much farther from the face. How far it is from where the two surfaces now meet is no longer
/// known, so a proof of that is one of the distance from each surface.
pub(crate) fn farther(rec: &Recorded, by: Length) -> Option<Recorded> {
    let more = |l: Length| Length::from_mm(round_up(l.mm() + by.mm()));
    let moved = |c: Cert| Cert {
        claim: match c.claim {
            Claim::CurveToIntersection => Claim::CurveOnSurfaces,
            claim => claim,
        },
        bound: more(c.bound),
        ..c
    };
    Some(Recorded {
        acc: Accuracy::new(more(rec.acc.length()))?,
        basis: rec.basis.map_cert(moved),
    })
}

/// Whether the edge of `fins` has one face on both its sides.
fn own_seam(mut fins: impl Iterator<Item = scx_brep::Fin>) -> bool {
    matches!((fins.next(), fins.next(), fins.next()), (Some(a), Some(b), None) if a.face == b.face)
}

/// The splits at the vertices `at`, less those that run to a vertex asked edges meet at whose
/// splits stay.
fn free_at(
    body: &Brep,
    splits: &BTreeMap<VertexId, Option<Vec<EdgeId>>>,
    at: &BTreeSet<VertexId>,
) -> BTreeSet<EdgeId> {
    let stays = |v: &VertexId| splits.contains_key(v) && !at.contains(v);
    at.iter()
        .filter_map(|v| splits.get(v)?.as_ref())
        .flatten()
        .copied()
        .filter(|e| body.edge(*e).is_some_and(|e| !e.ends().iter().any(stays)))
        .collect()
}

/// `draft` with the vertices `at` gone that its merges left redundant, finished, and `asks` on
/// it; `None` where asked edges are joined that are not all of one size and section. Where `hold`,
/// the arcs of one circle written as several records stay apart ([`circles_held`]).
fn joined(
    mut draft: Draft,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (at, hold): (&BTreeSet<VertexId>, bool),
    cx: &Cx<'_>,
) -> Option<Clean> {
    let none = BTreeSet::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut joins = Vec::new();
    let mut turns = opts.edge_turns.clone();
    let mut extensions = opts.edge_extensions.clone();
    let held = if hold {
        circles_held(&draft, at)
    } else {
        BTreeSet::new()
    };
    for &v in at {
        if held.contains(&v) {
            continue;
        }
        let far = |draft: &Draft, e: EdgeId| {
            draft
                .edge(e)
                .and_then(|x| x.ends().into_iter().find(|&w| w != v))
        };
        let pair = draft.vertex(v).map(|x| {
            x.edges()
                .map(|e| (e.id(), far(&draft, e.id())))
                .collect::<Vec<_>>()
        });
        // a vertex that stays is refused, and the draft is as it was; two edges on one line
        // or conic written as two records (a revolve's collinear profile pieces, row PF1290)
        // join as the pin joins copied curves, within the edges' accuracy
        // ([`Draft::join_curves_at`])
        if let Ok(j) = draft
            .join_edges_at(v, &none, cx.doc)
            .or_else(|_| draft.join_curves_at(v, cx.doc))
        {
            gone.insert(j.absorbed);
            joins.push((j.survivor, j.absorbed));
            let end = |e: EdgeId| {
                pair.iter()
                    .flatten()
                    .find(|(x, _)| *x == e)
                    .and_then(|(_, w)| *w)
            };
            turns = ends_keep_their_rules(
                &turns,
                (j.survivor, end(j.survivor)),
                (j.absorbed, end(j.absorbed)),
                v,
            );
            let [s, a] = [j.survivor, j.absorbed].map(|e| (e, end(e)));
            extensions = (extensions.into_iter())
                .filter_map(|x| {
                    let (edge, vertex) = kept_end((x.edge, x.vertex), s, a, v)?;
                    Some(EdgeExtension { edge, vertex, ..x })
                })
                .collect();
        }
    }
    let one_size = gone.is_empty()
        || asks
            .windows(2)
            .all(|w| matches!(w, [a, b] if a.size == b.size && a.section == b.section));
    let (body, changes) = draft.finish(cx.doc).ok()?;
    let mut left = Vec::with_capacity(asks.len());
    let mut places = Vec::with_capacity(asks.len());
    for (i, a) in asks.iter().enumerate() {
        let edges: Vec<EdgeId> = a
            .edges
            .iter()
            .copied()
            .filter(|e| !gone.contains(e))
            .collect();
        // an ask of no edge is the plan's to refuse
        if edges.is_empty() && !a.edges.is_empty() {
            continue;
        }
        places.push(i);
        left.push(BlendAsk {
            edges,
            size: a.size.clone(),
            section: a.section,
        });
    }
    Some(Clean {
        body,
        changes,
        asks: left,
        places,
        turns,
        extensions,
        one_size,
        joins,
    })
}

/// The splits of one surface that bound the faces `beside`, and the vertices that part one
/// curve along them, taken out for a corner they stand in (row `PF7424`): an edge not asked
/// between two faces that are one point set to the records' rounding ([`one_point_set`]) with
/// one side out, and the vertices such an edge ends at or that hold two edges, but not one where
/// the crease between them turns over ([`turns_over`]). Two asked edges become one only within one
/// ask, so every ask keeps an edge and its place. `None` where nothing comes out.
///
/// Work: one comparison of two surfaces per edge of `beside` and of the pieces reached from them,
/// and one edit of the body; two edge readings at each vertex left with two edges. The proofs and the
/// readings are on `budget`, which the blend after them goes on with.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`] of those readings.
// perf: PF9744: under a flat corner only, the two readings a vertex
pub(crate) fn beside(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    beside: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Clean>, InsertError> {
    let Some((found, at)) = read_beside(body, asks, beside, budget, cx)? else {
        return Ok(None);
    };
    Ok(taken_out(
        body,
        asks,
        opts,
        (found.draft, &found.splits, &at),
        cx,
    ))
}

/// What [`beside`] reads: the splits, and which of the vertices along them go.
///
/// # Errors
///
/// A spent budget or a stop.
fn read_beside(
    body: &Brep,
    asks: &[BlendAsk],
    beside: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Beside, BTreeSet<VertexId>)>, InsertError> {
    let Some(found) = splits_beside(body, asks, beside, budget, cx)? else {
        return Ok(None);
    };
    let picked = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    let size = cx.doc.resolution().approx().mm();
    // a vertex whose edges, the splits gone, are two; not one between two asks, nor where the crease
    // turns over (row PF9744)
    let mut at = BTreeSet::new();
    for &v in &found.at {
        let left: Vec<EdgeId> = body
            .vertex(v)
            .into_iter()
            .flat_map(|x| x.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
            .filter(|e| !found.splits.contains(e))
            .collect();
        let &[a, b] = left.as_slice() else { continue };
        if picked(a) != picked(b) {
            continue;
        }
        if !turns_over(body, [a, b], size, budget, cx.stop)? {
            at.insert(v);
        }
    }
    Ok(Some((found, at)))
}

/// `body` with the divided flats `found` and the edges round them in one piece
/// ([`crate::divided_strip`], row `PF12093`): each face of [`Strips::onto`] put on its plane,
/// the splits out, then the vertices; `None` where a face does not go there or no edge comes out.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF12093: one edit of the body, only where two bands come together on a divided flat
pub(crate) fn strips_whole(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    found: &Strips,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Clean>, InsertError> {
    let edges = body.edges().len();
    crate::on_edge::walk(edges as u64, budget, cx.stop)?;
    let mut draft = body.edit();
    for (&f, plane) in &found.onto {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        let by = match face.surface() {
            own if own == plane => continue,
            Surface::Nurbs(_) => lies_on_by(face, plane, budget, cx)?,
            _ => round_off(face, face).map(|(_, by)| by.zone()),
        };
        let Some(by) = by else {
            return Ok(None);
        };
        if put_by(&mut draft, f, (plane, by), budget, cx)?.is_none() {
            return Ok(None);
        }
    }
    for (f, plane) in &found.ends {
        let Some(face) = body.face(*f) else { continue };
        // one that is not proved there stays the net it is
        let Some(by) = lies_on_by(face, plane, budget, cx)? else {
            continue;
        };
        if put_by(&mut draft, *f, (plane, by), budget, cx)?.is_none() {
            return Ok(None);
        }
    }
    let kept: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !found.splits.contains(e))
        .collect();
    if draft.merge_faces(&kept, cx.doc).is_err() {
        return Ok(None);
    }
    Ok(joined(draft, asks, opts, (&found.at, false), cx).filter(|c| c.body.edges().len() < edges))
}

/// What [`beside`] finds: the splits, every vertex on the faces' edges, and the faces of one
/// surface put on one record.
struct Beside {
    splits: BTreeSet<EdgeId>,
    at: BTreeSet<VertexId>,
    draft: Draft,
}

/// The splits of [`beside`] and the vertices along them, nothing yet taken out.
///
/// # Errors
///
/// A spent budget or a stop.
fn splits_beside(
    body: &Brep,
    asks: &[BlendAsk],
    beside: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Beside>, InsertError> {
    let picked = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    let mut splits: BTreeSet<EdgeId> = BTreeSet::new();
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    let mut draft = body.edit();
    // from piece to piece of one surface, each put on the record of the one it was reached from
    let mut seen: BTreeMap<FaceId, FaceId> = beside.iter().map(|&f| (f, f)).collect();
    let mut next: Vec<FaceId> = beside.to_vec();
    while let Some(f) = next.pop() {
        for id in crate::on_edge::face_edges(body, f) {
            let Some(edge) = body.edge(id) else {
                return Ok(None);
            };
            at.extend(edge.ends());
            let fins: Vec<FaceId> = edge.fins().map(|x| x.face).collect();
            let g = match fins.as_slice() {
                &[a, b] if a != b && (a == f || b == f) => {
                    if a == f {
                        b
                    } else {
                        a
                    }
                }
                _ => continue,
            };
            let (Some(a), Some(b)) = (body.face(f), body.face(g)) else {
                return Ok(None);
            };
            if picked(id).is_some()
                || splits.contains(&id)
                || one_point_set(a, b, a.surface(), b.surface()).is_none()
                || !share(budget, BUDGET, cx.stop, |own| {
                    side_alike(b, b.surface(), a.surface(), own, cx)
                })?
            {
                continue;
            }
            splits.insert(id);
            let Some(&from) = seen.get(&f) else {
                return Ok(None);
            };
            let to = *seen.get(&g).unwrap_or(&g);
            if from == to {
                continue;
            }
            // `g`'s own pieces, where it was reached before, go with it
            let moved: Vec<FaceId> = seen
                .iter()
                .filter(|(_, r)| **r == to)
                .map(|(x, _)| *x)
                .chain([g])
                .collect();
            let Some(onto) = draft.face(from).map(|f| f.surface().clone()) else {
                return Ok(None);
            };
            for x in moved.into_iter().collect::<BTreeSet<_>>() {
                let by = (body.face(from).zip(body.face(x)))
                    .and_then(|(a, b)| one_point_set(a, b, &onto, b.surface()));
                let Some(by) = by else {
                    return Ok(None);
                };
                let there = (onto.clone(), by.zone());
                if !goes_on(&mut draft, x, &there, BUDGET, budget, cx)? {
                    return Ok(None);
                }
                if seen.insert(x, from).is_none() {
                    next.push(x);
                }
            }
        }
    }
    Ok(Some(Beside { splits, at, draft }))
}

/// `draft` of `body` with `splits` and the vertices `at` taken out; `None` where nothing comes out.
fn taken_out(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    (mut draft, splits, at): (Draft, &BTreeSet<EdgeId>, &BTreeSet<VertexId>),
    cx: &Cx<'_>,
) -> Option<Clean> {
    if splits.is_empty() && at.is_empty() {
        return None;
    }
    let before = body.edges().len();
    let kept: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !splits.contains(e))
        .collect();
    draft.merge_faces(&kept, cx.doc).ok()?;
    let c = joined(draft, asks, opts, (at, true), cx)?;
    (c.body.edges().len() < before && c.asks.len() == asks.len()).then_some(c)
}

/// Whether the crease is seen to change its bend between `edges`: one is convex and the other concave where
/// [`crate::plan::character`] reads them, in the middle of each. Two tubes mitred meet in one ellipse whose
/// crease turns over where they are tangent, and the vertex there parts what a chamfer cuts from what
/// it fills. Joined, no blend can hold one side along the one edge. An edge whose bend is not
/// read says nothing of it, and counts as a change: the vertex stays.
///
/// # Errors
///
/// [`InsertError::Exhausted`] past `budget`; [`InsertError::Stopped`].
fn turns_over(
    body: &Brep,
    edges: [EdgeId; 2],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use crate::plan::Character;
    use crate::{PlanError, TraceError};
    // a bend read in closed form does not look at the stop
    stop.check().map_err(|_| InsertError::Stopped)?;
    let mut bends = [None; 2];
    for (bend, e) in bends.iter_mut().zip(edges) {
        *bend = match crate::plan::character(body, e, size, budget, stop) {
            Ok(Character::Sharp(b)) => Some(b),
            Ok(Character::Smooth) => None,
            Err(
                PlanError::Exhausted(x)
                | PlanError::Read {
                    cause: TraceError::Exhausted(x),
                    ..
                },
            ) => return Err(InsertError::Exhausted(x)),
            Err(
                PlanError::Stopped
                | PlanError::Read {
                    cause: TraceError::Stopped,
                    ..
                },
            ) => return Err(InsertError::Stopped),
            Err(_) => return Ok(true),
        };
    }
    let [p, q] = bends;
    Ok(p.is_some() && q.is_some() && p != q)
}

/// The vertices of `at` whose two edges stay apart because their arcs lie on one circle
/// written as more than one record (row PF4836): the arcs of all of `at`'s two-edge vertices
/// that are one point set to the records' rounding ([`ROUND_OFF`] of the farthest coordinate,
/// the rounding faces are put on one surface within, [`one_point_set`]; the kernel's test of
/// two circles being one, [`one_circle`]) are one group, and where a group holds two records
/// none of its arcs is joined. A rod's four rounds leave its end in four quarter arcs on two
/// circle records an ulp apart (corner minus radius, corner plus radius): joining only the
/// equal pairs made the half ball's pieces follow the primitives' order (three or two), and
/// putting all on one record makes the end one closed edge, whose round stands still on the
/// rod's axis and is refused. Kept apart, the end has the pin's four quarter arcs, a quarter
/// ball from each rod face (the pin's arcs are never at one parameter, its
/// `is_topological_vertex`, and its rod's rim holds its pieces, `seam_pieces`, solidcraft#26082).
/// One circle on one record (a tube's rim a Boolean split, #16654) joins as before.
fn circles_held(draft: &Draft, at: &BTreeSet<VertexId>) -> BTreeSet<VertexId> {
    let arc = |e: EdgeId| match draft.edge(e).and_then(|x| x.shape().cloned()) {
        Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        }) => Some((c, interval)),
        _ => None,
    };
    // each two-edge vertex's two arcs
    let mut pairs: Vec<(VertexId, [(Circle, Extent1d); 2])> = Vec::new();
    for &v in at {
        let Some(edges) = draft
            .vertex(v)
            .map(|x| x.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
        else {
            continue;
        };
        let &[e0, e1] = edges.as_slice() else {
            continue;
        };
        if let (Some(a), Some(b)) = (arc(e0), arc(e1))
            && e0 != e1
        {
            pairs.push((v, [a, b]));
        }
    }
    let one = |(a, ta): &(Circle, Extent1d), (b, tb): &(Circle, Extent1d)| {
        if a == b {
            return true;
        }
        let far = (a.frame().origin().to_vec().length() + a.radius().mm()).max(1.0);
        let normal = |c: &Circle| c.frame().z().as_vec() * c.sense().sign();
        normal(a).dot(normal(b)) > 0.0 && one_circle(a, *ta, b, *tb, ROUND_OFF * far)
    };
    // the groups of arcs on one circle, each with whether it holds two records
    let mut groups: Vec<(Vec<(Circle, Extent1d)>, bool)> = Vec::new();
    for arc in pairs.iter().flat_map(|(_, p)| p.iter()) {
        match groups
            .iter_mut()
            .find(|(g, _)| g.iter().any(|x| one(x, arc)))
        {
            Some((g, two)) => {
                *two |= g.iter().any(|x| x.0 != arc.0);
                g.push(*arc);
            }
            None => groups.push((vec![*arc], false)),
        }
    }
    pairs
        .iter()
        .filter(|(_, p)| {
            p.iter().any(|x| {
                groups
                    .iter()
                    .any(|(g, two)| *two && g.iter().any(|y| y.0 == x.0 && y.1 == x.1))
            })
        })
        .map(|(v, _)| *v)
        .collect()
}

/// The turn rules once `absorbed` is joined onto `survivor` at `v` (the pin's `EdgeEndTurns`
/// through `without_splits_with_ends`, #16654): the joined edge runs from the survivor's far
/// end `s` to the absorbed edge's far end `a`, and each end keeps the rules of the asked edge
/// it was the end of. A rule at `v` alone goes with `v`; a whole-edge rule holds at its edge's
/// far end. Rules of other edges are kept as they are.
fn ends_keep_their_rules(
    turns: &[EdgeTurn],
    survivor: (EdgeId, Option<VertexId>),
    absorbed: (EdgeId, Option<VertexId>),
    v: VertexId,
) -> Vec<EdgeTurn> {
    let kept = |&t: &EdgeTurn| {
        let (edge, vertex) = kept_end((t.edge, t.vertex), survivor, absorbed, v)?;
        Some(EdgeTurn { edge, vertex, ..t })
    };
    turns.iter().filter_map(kept).collect()
}

/// The edge and end that a rule of `edge` at `vertex` holds at once `absorbed` is joined onto
/// `survivor` at `v` ([`ends_keep_their_rules`]); `None` for one at `v` itself.
fn kept_end(
    (edge, vertex): (EdgeId, Option<VertexId>),
    (survivor, s): (EdgeId, Option<VertexId>),
    (absorbed, a): (EdgeId, Option<VertexId>),
    v: VertexId,
) -> Option<(EdgeId, Option<VertexId>)> {
    let far = if edge == survivor {
        s
    } else if edge == absorbed {
        a
    } else {
        return Some((edge, vertex));
    };
    (vertex != Some(v)).then_some((survivor, vertex.or(far)))
}

#[cfg(test)]
mod tests;
