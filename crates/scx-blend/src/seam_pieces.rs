// Written for solidcorex. Apache-2.0.
//! A blend's chain taken off the seam of a closed face where the chain splits the seam
//! (pin #24554, `blend/seam_pieces.rs`): a hole whose opening crosses a cylinder's seam
//! leaves the seam in pieces, the opening's edges between them, and where a piece of the
//! chain there is no longer than the blend reaches, or the chain is one closed edge that
//! the seam only touches, the blend's solvers either side of the seam vertex cannot meet
//! (a fold, or a loop on the face).
//!
//! The face's seam is turned into the middle of the widest gap its loops leave
//! ([`seam_room`] with [`Region::Loops`]) by [`turn_seam`], which carries the split seam
//! whole and joins the chain's edges at the old seam's vertices where they run on. The
//! asks are mapped onto the joined edges and blended on the turned body. The seam is not
//! put back, as in the pin: put back, it would split the blend's rail at the old seam's
//! line, as close to the corner as the piece was.
//!
//! **Which faces.** A face of an asked edge, on a surface with a seam, whose seam is in
//! two or more pieces of one curve, where an asked edge ends at a piece's end other than
//! the seam's two ends, and an asked edge there is closed or no longer than its ask's
//! largest size (proved: an upper bound on its length from its derivative's enclosure). Edges
//! joined are in one ask; a join that would run an asked edge on into one not asked, or
//! join two asks, leaves the body as it was and the blend runs as before.
//!
//! Asks on faces with no split seam cost one look at each asked edge's faces' surfaces.
//!
//! **A seam that touches the chain** (the pin's `seam_touch`, solidcore#3474, [`seam_touch`]):
//! a radial hole whose wall passes within the coincidence of a cylinder's seam has its
//! opening touch the seam, a vertex there splitting both the opening and the seam in two.
//! Where a cylinder's or cone's seam runs on through an asked edge's end (its two seam edges
//! there, the next piece of the opening between the same two faces and running on), the
//! face is turned whatever the pieces' length: blended across the touch, each side's blend
//! loops on the face. The next piece is asked at the same size and section, or the run-on
//! across seams' vertices (#2864) takes it into an ask of that size and section, and it is
//! asked so on the turned body; otherwise the seam stays (the pin's `apart`: the turn joins
//! the pieces at every vertex the seam ended at, and a joined edge takes one size).
//!
//! A seam split between two faces of one surface beside the chain (the pin's
//! `splits_beside`, solidcraft#20980) is not joined: the blend runs across the split as it
//! is, its rail handed across the split edge (`crate::handoff`, row `BL9o`). At an end of the
//! chain a split of the face the blend ends on, past a side edge no longer than the blend
//! reaches, is joined (the pin's same rule, solidcraft#21939, row `PF3897`,
//! [`split_beside_end`]): the end is then on one face, where the split left the rail's end
//! past a sliver's short edge, off the face it rolled on.
//!
//! **A seam that ends where an asked edge ends** (row `PF915`, [`off_crowded_ends`]). The
//! vertex then has one edge more than the solid needs there, and the blend's end would be
//! refused as crowded or as running out. Which ends are turned is decided before the blend
//! ([`seam_end_to_turn`]): a seam on no face of the asked edge (face identity) unless the end is
//! cut by its face's two sectors with the seam between them (row `PF5293`), a seam that runs
//! on from the asked edge, or a seam on the edge's cylinder where the round has no whole
//! section at the vertex (the pin's
//! `section_is_whole`, #19505: its contact on the end plane is on that face's boundary). The
//! seams that end there, and at the other such ends of the asks, are turned clear of their
//! faces' features ([`Region::Features`]) and the asks are blended on the turned body, once.
//! The seam stays turned here too. The pin builds a corner with the seam in it.
//!
//! **A seam that ends near a chain's end** (row `PF39`, [`off_near_ends`]): a closed face
//! round an end of the chain whose own seam ends within the ask's reach of it, not at an
//! asked edge's end (a notch cut down from a sphere's flat rim at its seam). The pin's band
//! runs across that seam, its section's parameter wrapped across it (#23810); scx turns the
//! seam into the widest gap of its face's features first, decided before the blend, and a
//! seam ending on the notch's wall moves off it onto the rim's arc.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::record::UseGeom;
use scx_brep::seam::{
    Hull, Region, SeamRoom, SeamSplit, cut_frame, join_across_seam, or_left, period_band,
    seam_room, seam_room_beside, seam_split, turn_seam, turn_seam_through,
};
use scx_brep::{
    Brep, Changes, Draft, Edge, EdgeId, EdgeJoin, EdgeShape, Entity, FaceId, Refusal, VertexId,
};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::closure::closed_exactly;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::PlanError;
use crate::Size;
use crate::corner::BlendOptions;
use crate::insert::InsertError;
use crate::plan::BlendAsk;
use crate::pole_fault::unfinished;

/// The body with the seams taken off the chains, its changes, and the asks on it.
pub(crate) struct Off {
    /// The turned body.
    pub body: Brep,
    /// What the turns changed.
    pub changes: Changes,
    /// The asks with each joined edge's survivor in place of its pieces.
    pub asks: Vec<BlendAsk>,
}

/// The parameter steps a piece's length is bounded over.
const PIECES: u32 = 16;

/// The relative margin on the length bound for the rounding of its sum.
const MARGIN: f64 = 1e-12;

/// [`Off`] for `asks` on `body`; `None` where no face's split seam meets a short piece of
/// the chain or touches it (module docs), no turn joined anything the asks can use, or the
/// turned draft does not finish: the blend then runs on the body as given.
///
/// # Errors
///
/// Those of reading the tangents at a touching seam ([`seam_touch`]) and of the run-on
/// across seams' vertices it may read ([`crate::insert::runs_on_across_seams`]).
pub(crate) fn off_split_seams(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Off>, InsertError> {
    let Split { faces, run_on } = split_seam_faces(body, asks)?;
    if faces.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut turned = false;
    let mut joins: Vec<EdgeJoin> = Vec::new();
    for f in faces {
        let Ok(room) = or_left(seam_room(body, f, &Region::Loops), cx.trace) else {
            continue;
        };
        let Ok(t) = or_left(turn_seam(&mut draft, f, &room, cx.doc), cx.trace) else {
            continue;
        };
        turned |= t.carried_whole();
        joins.extend_from_slice(t.joins());
    }
    if !turned {
        return Ok(None);
    }
    // the pieces past a touching seam the run-on across seams' vertices takes: the blend
    // covers them too, so they are asked as the edge they run on from
    let mut asks = asks.to_vec();
    for (k, n) in run_on {
        if let Some(a) = asks.get_mut(k)
            && !a.edges.contains(&n)
        {
            a.edges.push(n);
        }
    }
    Ok(mapped(draft, &joins, &asks, cx))
}

/// `draft` finished, and `asks` on it with the edges `joins` joined; `None` where a join
/// would change what is asked (module docs) or the draft does not finish.
fn mapped(draft: Draft, joins: &[EdgeJoin], asks: &[BlendAsk], cx: &Cx<'_>) -> Option<Off> {
    let back: BTreeMap<EdgeId, EdgeId> = joins.iter().map(|j| (j.absorbed, j.survivor)).collect();
    let survivor = |mut e: EdgeId| {
        while let Some(&s) = back.get(&e) {
            e = s;
        }
        e
    };
    // Which ask each edge is in, after the joins: one ask an edge, and no asked edge run on
    // into one not asked.
    let mut owner: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, a) in asks.iter().enumerate() {
        for &e in &a.edges {
            if *owner.entry(survivor(e)).or_insert(i) != i {
                return None;
            }
        }
    }
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    if back.iter().any(|(&gone, &kept)| asked(gone) != asked(kept)) {
        return None;
    }
    let out: Vec<BlendAsk> = asks
        .iter()
        .map(|a| {
            let mut edges: Vec<EdgeId> = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                let s = survivor(e);
                if !edges.contains(&s) {
                    edges.push(s);
                }
            }
            BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            }
        })
        .collect();
    let (body, changes) = draft.finish(cx.doc).ok()?;
    Some(Off {
        body,
        changes,
        asks: out,
    })
}

/// The end of an open asked edge where [`off_crowded_ends`] turns a closed face's own seam
/// before the blend (row `PF915`), decided from the body as given; `None` where there is none
/// and the blend runs on the body as given:
///
/// - the seam is on no face of the edge: it stands beside the blend's end, one edge more than
///   the solid needs there, and that end is refused as crowded with it in place. Not where the
///   end is cut by its face's two sectors, the seam between them ([`cut_across_seam`], row
///   `PF5293`): nothing is refused there, and the seam stays, as the pin leaves it;
/// - the seam is on a face of the edge and runs on from the edge at the vertex (within
///   `PARALLEL_ANGLE_RAD`, [`crate::runout`]'s `runs_on`): the round's end has no end face's
///   edge on that support for the seam to run on from, the pin's seam side (#2843), and is
///   refused as running out with it in place (a fin's root round whose side lies in a tube's
///   seam plane, #19505);
/// - the seam is on the edge's face `C`, and the round has no whole section at the vertex (the
///   pin's `rollover::section_is_whole`, #19505): the ask is a ball of constant radius `r`, the
///   edge's other face `E` stands square to `C` at the vertex (their normals there, within
///   `PARALLEL_ANGLE_RAD`: read from the surfaces as stored, so a cylinder on a plane and their
///   exact NURBS images answer alike, row PF6562), and the round's contact on `E`, `r` from the
///   vertex along `C`'s outward normal, is on `E`'s boundary: [`edge_or_vertex_at`](scx_bodyq::edge_or_vertex_at) puts it
///   on an edge or vertex of `E`, within coincidence. Such an end runs out at the seam (a fin
///   whose side lies in a tube's seam plane, #19505; a half-round foot whose ends lie on the
///   block's front plane). A contact inside `E` or off it keeps the seam: the blend builds
///   across it there, as the pin's whole section does.
///
/// # Errors
///
/// [`InsertError::Stopped`] and [`InsertError::Exhausted`] from the contact's classification;
/// a contact the classification cannot place is not on the boundary.
pub(crate) fn seam_end_to_turn(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<VertexId>, InsertError> {
    let mut budget = cx.budget();
    for ask in asks {
        for &e in &ask.edges {
            let Some(edge) = body.edge(e) else { continue };
            if edge.start().id() == edge.end().id() {
                continue;
            }
            let own: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            for v in edge.ends() {
                let seams = own_seams(body, v);
                if seams.is_empty() {
                    continue;
                }
                let Some(&c) = seams.iter().find(|f| own.contains(f)) else {
                    if cut_across_seam(body, asks, v) {
                        continue;
                    }
                    return Ok(Some(v));
                };
                // the seam runs on from the edge itself: the round's end there has no end face
                // edge on that support for the seam to run on from (`runout::end_face`)
                let into = crate::runout::own_seam(body, c, v)
                    .is_some_and(|seam| crate::runout::runs_on(body, e, seam.id(), v));
                if into || !whole_section(body, ask, &own, c, v, &mut budget, cx)? {
                    return Ok(Some(v));
                }
            }
        }
    }
    Ok(None)
}

/// Whether the one asked edge that ends at `v` ends on one closed face across that face's own
/// seam, cut by its two sectors with the seam in place ([`crate::corner::cut_by_two`], the
/// corner's own test of it), whatever the face's surface kind. Topology and one tangent test.
fn cut_across_seam(body: &Brep, asks: &[BlendAsk], v: VertexId) -> bool {
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let around = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
    let (ours, others): (Vec<EdgeId>, Vec<EdgeId>) = around.map(Edge::id).partition(|&e| asked(e));
    let &[e] = ours.as_slice() else {
        return false;
    };
    let faces: Vec<FaceId> = body
        .edge(e)
        .into_iter()
        .flat_map(|e| e.fins().map(|f| f.face))
        .collect();
    let Ok(supports) = <[FaceId; 2]>::try_from(faces) else {
        return false;
    };
    crate::corner::cut_by_two(body, &others, supports, e, v).is_some_and(|(_, [f, g])| f == g)
}

/// Whether the round `ask` of the edge with faces `own`, at its end `v` where the closed face
/// `c`'s seam ends, has a whole section there ([`seam_end_to_turn`]). Anything but a constant
/// ball between two faces square to each other at `v` is whole.
fn whole_section(
    body: &Brep,
    ask: &BlendAsk,
    own: &[FaceId],
    c: FaceId,
    v: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let (Some(r), Section::Circle) = (ask.size.radius(), &ask.section) else {
        return Ok(true);
    };
    let Some(&e) = own.iter().find(|&&f| f != c) else {
        return Ok(true);
    };
    let Some(at) = body.vertex(v) else {
        return Ok(true);
    };
    let p = at.point();
    let normal =
        |f, budget: &mut Budget| scx_bodyq::outward_normal_near(body, f, p, budget, cx.stop);
    let normals = normal(c, budget).and_then(|out| Ok((out, normal(e, budget)?)));
    let class = normals.and_then(|n| {
        let (Some(out), Some(other)) = n else {
            return Ok(None);
        };
        if out.dot(other).abs() > fmath::sin(PARALLEL_ANGLE_RAD) {
            return Ok(None);
        }
        // only the edges are asked for: no face is searched and no ray fired
        scx_bodyq::edge_or_vertex_at(body, p + out * r.mm(), budget, cx.stop).map(Some)
    });
    let class = match class {
        Ok(Some(class)) => class,
        Ok(None) => return Ok(true),
        Err(err) => {
            return match err.kind() {
                ErrorKind::Cancelled => Err(InsertError::Stopped),
                ErrorKind::Exhausted => Err(InsertError::Exhausted(Exhausted {
                    limit: budget.limit(),
                })),
                _ => Ok(true),
            };
        }
    };
    let on_e = |x: EdgeId| body.edge(x).is_some_and(|x| x.fins().any(|f| f.face == e));
    let on_rim = match class {
        Some(Entity::Edge(x)) => on_e(x),
        Some(Entity::Vertex(w)) => body
            .vertex(w)
            .is_some_and(|w| w.edges().any(|x| on_e(x.id()))),
        _ => false,
    };
    Ok(!on_rim)
}

/// [`Off`] for `asks` on `body`, refused at its end `vertex`: the own seam of each closed
/// face that ends there, and at every other crowded vertex where an asked edge ends, turned
/// clear of its face's features. `None` where no seam ends at `vertex` or it has nowhere to go:
///
/// - no gap that clears both the features of its face and the blend's own band, or an end the
///   turn cannot carry (its new place is another vertex's too), as [`seam_room_beside`] and
///   [`turn_seam`] refuse them. The band is what is within an ask's largest size, in angle
///   about the face's axis, of an asked edge that bounds the face, or of the end of one that
///   only ends on its boundary. A closed edge is left out, since the seam crosses it wherever
///   it is;
/// - a join that would change what is asked, or take an edge a setback of `opts` names.
pub(crate) fn off_crowded_ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    vertex: VertexId,
    cx: &Cx<'_>,
) -> Option<Off> {
    let mut seams = own_seams(body, vertex);
    if seams.is_empty() {
        return None;
    }
    let ends = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e));
    for v in ends.flat_map(Edge::ends) {
        // an end that has no seam has three edges
        if v != vertex
            && body.vertex(v).is_some_and(|v| v.edges().count() > 3)
            && !cut_across_seam(body, asks, v)
        {
            for f in own_seams(body, v) {
                if !seams.contains(&f) {
                    seams.push(f);
                }
            }
        }
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut turned: Vec<FaceId> = Vec::new();
    for f in seams {
        let Some(band) = band(body, f, asks, cx) else {
            continue;
        };
        let Ok(room @ SeamRoom::Turn { .. }) = or_left(seam_room_beside(body, f, &band), cx.trace)
        else {
            continue;
        };
        // a refused turn leaves the draft as it was
        if let Ok(t) = or_left(turn_seam(&mut draft, f, &room, cx.doc), cx.trace) {
            turned.push(f);
            joins.extend_from_slice(t.joins());
        }
    }
    if !own_seams(body, vertex).iter().any(|f| turned.contains(f))
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return None;
    }
    mapped(draft, &joins, asks, cx)
}

/// [`Off`] for `asks` on `body` where a closed face at the chain has its own seam end
/// near an end of the chain, before the blend (row `PF39`, the pin's #23810 case: a notch
/// cut down from a sphere's flat rim at its seam). A seam ends near an end where its
/// vertex, not itself an end of an asked edge, is within the ask's reach (the zone and its
/// largest size) of an asked edge's end, on a face round that end (the edge's own, or an
/// end face, as the notch's wall whose own seam stands beside the end): the blend's band would cross the seam
/// there, past the chain's end, where the pin wraps its section's parameter across the seam
/// and scx's trim of the edge beside the end meets the seam's vertex instead of the rail.
/// A seam vertex at the far end of an end face's side edge from the end, within the reach of
/// the asked edge itself, is near too ([`side_end_in_band`], row `PF1601`).
///
/// The chain is the asks run on across seams' vertices ([`crate::insert::runs_on_across_seams`]), and
/// where a seam is turned they stay so: one piece asked and all of them asked are one blend. Read
/// at the asked piece's own end, a seam inside the chain was turned, and the run-on ended at the bare
/// vertex it left (row `PF14546`: half a pipe's foot).
///
/// Each such seam is turned into the widest gap its face's features leave
/// ([`Region::Features`]): a seam ending on a notch's wall moves off it onto the rim's arc
/// there, splitting the arc, so the chain's ends keep only the notch's edges and the seam
/// meets the chain where a rim's seam always does. An asked arc's ask takes both its
/// pieces. The seam stays turned, as [`off_crowded_ends`] leaves it. `None` where no seam
/// ends so, none has room to go, a join would change what is asked or take an edge a
/// setback of `opts` names, or the draft does not finish: the blend then runs on the body as
/// given.
pub(crate) fn off_near_ends(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Result<Option<Off>, InsertError> {
    // the ends of what is blended, whichever pieces of it were asked: a seam the blend runs on
    // across is inside it and near no end
    // perf: PF14546: one walk more from both ends of each asked edge, a tangent test at each vertex
    // where only a seam ends
    let mut budget = cx.budget();
    let run = run_on_first(body, asks, &mut budget, cx)?;
    let asks = run.as_slice();
    let zone = body.resolution().zone().mm();
    let ends: Vec<VertexId> = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.clone()).collect();
    let mut seams: Vec<FaceId> = Vec::new();
    for a in asks {
        let reach = zone + a.size.scale().mm();
        for edge in a.edges.iter().filter_map(|&e| body.edge(e)) {
            for v in edge.ends().iter().filter_map(|&v| body.vertex(v)) {
                let p = v.point();
                // the faces round the end: the edge's own and its end faces
                for f in v.edges().flat_map(|x| x.fins().map(|fin| fin.face)) {
                    if seams.contains(&f) {
                        continue;
                    }
                    let mut near = false;
                    for w in seam_ends(body, f) {
                        if ends.contains(&w) {
                            continue;
                        }
                        let Some(q) = body.vertex(w).map(scx_brep::Vertex::point) else {
                            continue;
                        };
                        near = ((q - p).length() <= reach
                            || side_end_in_band(
                                body,
                                edge,
                                v.id(),
                                f,
                                w,
                                q,
                                reach,
                                &mut budget,
                                cx,
                            )?)
                            && !foot_beside(body, &asked, (v, f, w), reach, &mut budget, cx)?;
                        if near {
                            break;
                        }
                    }
                    if near {
                        seams.push(f);
                    }
                }
            }
        }
    }
    if seams.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut asks = asks.to_vec();
    let mut turned = false;
    for f in seams {
        let Ok(room @ SeamRoom::Turn { .. }) =
            or_left(seam_room(body, f, &Region::Features), cx.trace)
        else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = or_left(turn_seam(&mut draft, f, &room, cx.doc), cx.trace) else {
            continue;
        };
        turned = true;
        joins.extend_from_slice(t.joins());
        if let Some([arc, piece]) = t.split_arc() {
            for a in &mut asks {
                if let Some(i) = a.edges.iter().position(|&e| e == arc) {
                    a.edges.insert(i + 1, piece);
                }
            }
        }
    }
    if !turned
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return Ok(None);
    }
    Ok(mapped(draft, &joins, &asks, cx))
}

/// `asks` run on across the seams of `body` ([`crate::insert::runs_on_across_seams`]), for a turn of one
/// of them: the turn can leave a bare vertex where the seam ended, and there the run-on stops (row
/// `PF14546`). On the turned body the pieces beyond it would be left out without a word.
///
/// # Errors
///
/// A spent budget or a stop, and those of the run-on.
pub(crate) fn run_on_first(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<BlendAsk>, InsertError> {
    for a in asks {
        pay(a.edges.len(), budget, cx.stop)?;
    }
    let run = crate::insert::runs_on_across_seams(body, asks)?;
    let asks = run.unwrap_or_else(|| asks.to_vec());
    for a in &asks {
        pay(a.edges.len(), budget, cx.stop)?;
    }
    Ok(asks)
}

/// Whether the seam of `f` that ends at `w` stays where it is though `w` is near the asked edges' end
/// `v` (row `PF7144`): `w` stands on a side edge of `f` that runs on from `v`, and the seam runs
/// on beside an asked edge of `f` that ends at `v`, not only past its end. The rail along that
/// edge then lies across the seam, and the insert ends the seam there (rows `PF7121`,
/// `PF7087`); a turn could take it further into the round. `f` need not be a face of every asked edge at
/// `v`: at the corner of a cut across a post, the edge across the top has only its end on the wall.
/// Past the edge's end alone (a cone's seam in the notch cut down through its rim) what lies across the seam
/// is the corner's own edge, which the insert does not read, and the seam is turned.
///
/// Beside is read along the whole edge, at [`BESIDE`] equal stretches of it: some place inside it comes
/// within `reach` of the seam and nearer to it than both its ends do, so the edge comes nearest
/// to the seam inside its length and not at an end. The distances are proved, each by its foot on the
/// seam; a nearest place that falls between the places read is missed, and the seam is then
/// turned, as it was before that row.
// perf: PF7144: BESIDE + 1 feet on the seam for each asked edge of the face at such a corner
fn foot_beside(
    body: &Brep,
    asked: &[EdgeId],
    (v, f, w): (scx_brep::Vertex<'_>, FaceId, VertexId),
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let on = |x: &Edge<'_>| x.fins().any(|fin| fin.face == f);
    let (edges, sides): (Vec<Edge<'_>>, Vec<Edge<'_>>) =
        v.edges().filter(on).partition(|x| asked.contains(&x.id()));
    let runs_on = sides.iter().any(|x| {
        crate::chain::side_chain(body, x.id(), v.id())
            .is_ok_and(|steps| steps.iter().any(|s| s.at == w))
    });
    let seam = body.vertex(w).and_then(|w| {
        w.edges()
            .find(|x| x.fins().filter(|fin| fin.face == f).count() == 2)
    });
    let (true, Some(seam)) = (runs_on, seam) else {
        return Ok(false);
    };
    for edge in edges {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let mut away = |i: u32| -> Result<f64, InsertError> {
            let along = f64::from(i) / f64::from(BESIDE);
            let p = curve.point(interval.min() + along * interval.length());
            Ok(foot_on(seam, p, budget, cx)?.map_or(f64::INFINITY, |foot| foot.distance))
        };
        let mut nearest = f64::INFINITY;
        for i in 1..BESIDE {
            nearest = nearest.min(away(i)?);
        }
        if nearest <= reach && nearest < away(0)?.min(away(BESIDE)?) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How many stretches of an asked edge [`foot_beside`] looks between.
const BESIDE: u32 = 16;

/// The foot of `q` on `edge`, `None` where it has no curve.
///
/// # Errors
///
/// [`InsertError::Exhausted`] / [`InsertError::Stopped`] from the search,
/// [`InsertError::Foot`] where the curve cannot be inverted.
fn foot_on(
    edge: Edge<'_>,
    q: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<scx_curve::Foot>, InsertError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    match curve.invert_within(q, Some(interval), budget, cx.stop) {
        Ok(inv) => Ok(Some(curve.foot_within(interval, q, inv))),
        Err(scx_curve::CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => Err(InsertError::Stopped),
        Err(e) => Err(InsertError::Foot(crate::Unread::Curve(e))),
    }
}

/// Whether seam vertex `w` (at `q`) of end face `f` at asked `edge`'s end `v` lies within the
/// blend's band past that end (row `PF1601`, the pin's #21416 notch): `w` ends a side edge of
/// `f` that leaves `v` (`f` an end face, no face of `edge`), and lies within `reach` (the
/// zone and the ask's largest size, as for a seam vertex near the end) of `edge` itself. The
/// band's contact runs along the side edge until it is the ask's size from the edge, which
/// on a side edge leaving the end aslant lies farther from the end than the size (the notch's
/// floor rim leaves its corner at 58 degrees to the edge and curves on: the floor's rail meets
/// it 1.23 from the end for a size of 1), so a seam vertex on that side edge short of the rail's end is
/// within the size of the edge though not of the end. The end face's seam would then cross
/// the band's end curve, which scx's trim of the side edge cannot run on across (its rail
/// lies on the edge's face, not on `f`); the pin traces the end curve across the seam
/// (`on_across_closed_seam`), scx turns the seam off first, as for a seam near the end.
///
/// One foot on `edge`'s curve per such vertex: closed form on lines and circles, the
/// certified search on a NURBS edge.
///
/// # Errors
///
/// [`InsertError::Exhausted`] / [`InsertError::Stopped`] from the foot's search,
/// [`InsertError::Foot`] where `edge`'s curve cannot be inverted.
#[allow(clippy::too_many_arguments)]
fn side_end_in_band(
    body: &Brep,
    edge: Edge<'_>,
    v: VertexId,
    f: FaceId,
    w: VertexId,
    q: Point3,
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    if edge.fins().any(|fin| fin.face == f) {
        return Ok(false);
    }
    let side = body.vertex(v).is_some_and(|v| {
        v.edges().any(|x| {
            let [a, b] = x.ends();
            ((a == v.id() && b == w) || (a == w && b == v.id()))
                && x.fins().any(|fin| fin.face == f)
        })
    });
    if !side {
        return Ok(false);
    }
    Ok(foot_on(edge, q, budget, cx)?.is_some_and(|foot| foot.distance <= reach))
}

/// [`Off`] for `asks` on `body` where a closed face's own seam ends between two pieces of
/// the chain, one of them no longer than its ask reaches (the pin's
/// `seam_pieces::chain_off_short_seam_pieces`, SolidCraft #19691: a notch cut 0.0001 mm past
/// the seam of an extruded spline outline leaves a 0.0001 mm piece of the rim between the
/// seam and the notch, and the corner at the piece's other end cannot be built). The pieces
/// are taken as the pin's `pieces` takes them: an asked edge ending at a vertex of three
/// edges, the face's own seam and the next piece, the two pieces between the same two
/// faces (one rim, which only the seam splits) and asked at one size and section, and one
/// of them proved no longer than the ask's largest size.
///
/// Each such face's seam is turned into the widest gap its face's features leave
/// ([`Region::Features`]), its end sliding along the two pieces, which keep their ids:
/// neither is short after. A short piece the blend is estimated to leave some of keeps its seam
/// ([`taken_back`], row `PF11507`): where the blends at its far end run on past it, as at the mouth of a slot in a
/// post, it is blended where it is.
///
/// The pin moves the seam into the widest gap the chain leaves on the face instead (for #19691 the notch, the seam then ending on the notch's floor and
/// the two pieces joined), which a closed B-spline's turn does not carry (its seam ends on
/// the rims it ended on); the point set and the blend are the same. The seam stays turned,
/// as the pin leaves it. `None` where no piece is short, no seam has room to go, a join
/// would change what is asked or take an edge a setback of `opts` names, or the draft does
/// not finish: the blend then runs on the body as given.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn off_short_pieces(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Off>, InsertError> {
    let faces = short_piece_faces(body, asks, budget, cx)?;
    if faces.is_empty() {
        return Ok(None);
    }
    let mut asks = run_on_first(body, asks, budget, cx)?;
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut turned = false;
    for f in faces {
        let Ok(room @ SeamRoom::Turn { .. }) =
            or_left(seam_room(body, f, &Region::Features), cx.trace)
        else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = or_left(turn_seam(&mut draft, f, &room, cx.doc), cx.trace) else {
            continue;
        };
        turned = true;
        joins.extend_from_slice(t.joins());
        if let Some([arc, piece]) = t.split_arc() {
            for a in &mut asks {
                if let Some(i) = a.edges.iter().position(|&e| e == arc) {
                    a.edges.insert(i + 1, piece);
                }
            }
        }
    }
    if !turned
        || joins
            .iter()
            .any(|j| opts.setbacks.iter().any(|s| s.edge == j.absorbed))
    {
        return Ok(None);
    }
    Ok(mapped(draft, &joins, &asks, cx))
}

/// The faces whose own seam cuts off a short piece of the chain that the blends are estimated to take
/// back ([`off_short_pieces`]), in order.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF11507: for a short piece alone, a look at the edges at its far end and a foot of that
// end on each of its two faces
fn short_piece_faces(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, InsertError> {
    // every asked edge, listed for the first short piece
    let mut asked: Option<BTreeSet<EdgeId>> = None;
    let mut faces: Vec<FaceId> = Vec::new();
    let faces_of = |e: &Edge| {
        let mut on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on
    };
    for a in asks {
        let reach = a.size.scale().mm();
        for edge in a.edges.iter().filter_map(|&e| body.edge(e)) {
            for v in edge.ends().iter().filter_map(|&v| body.vertex(v)) {
                let at: Vec<Edge> = v.edges().collect();
                if at.len() != 3 {
                    continue;
                }
                let own = |x: &Edge| {
                    let mut fins = x.fins();
                    match (fins.next(), fins.next()) {
                        (Some(p), Some(q)) if p.face == q.face => Some(p.face),
                        _ => None,
                    }
                };
                let Some(f) = at.iter().find_map(own) else {
                    continue;
                };
                let Some(next) = at.iter().find(|x| x.id() != edge.id() && own(x).is_none()) else {
                    continue;
                };
                // the next piece asked at the same size and section: joined, they are one edge
                let alike = asks.iter().any(|b| {
                    b.edges.contains(&next.id()) && b.size == a.size && b.section == a.section
                });
                let one_rim = faces_of(&edge) == faces_of(next) && faces_of(&edge).contains(&f);
                if !(alike && one_rim) || faces.contains(&f) {
                    continue;
                }
                for piece in [&edge, next] {
                    if !no_longer_than(piece.shape(), reach) {
                        continue;
                    }
                    let asked = match &mut asked {
                        Some(asked) => asked,
                        none => {
                            for b in asks {
                                pay(b.edges.len(), budget, cx.stop)?;
                            }
                            none.insert(asks.iter().flat_map(|b| b.edges.clone()).collect())
                        }
                    };
                    if taken_back(body, asked, (piece, v.id()), reach, budget, cx.stop)? {
                        faces.push(f);
                        break;
                    }
                }
            }
        }
    }
    Ok(faces)
}

/// Whether the blends at the far end of the short piece `piece` of a rim are taken to reach back along
/// it as far as the seam's vertex `v` at its other end (row `PF11507`): an estimate by straight
/// sides and one size, the piece's own, whatever the neighbour's. Read at that far end, on each of its two
/// faces, by the angle between the piece and the face's other edge there:
///
/// - One asked too: the two rails meet the piece's `reach` times the half angle's cotangent back
///   along it, and past its end at a concave corner of the face
///   ([`crate::corner::concave_turn`]).
/// - One not asked, where the chain ends at the piece: the piece's rail ends on it, `reach` times
///   the angle's cotangent back, and not before the piece's end from a right angle on. At a corner
///   with another asked edge, the piece's blend goes on past the corner to that edge's, whatever
///   this face's rail does.
///
/// The way back is held against the straight distance between the piece's ends, no longer than the
/// piece. An end that cannot be read so (no other edge of the face there, several, no tangent, or
/// one the rim runs smoothly on through) is taken as taken. It chooses the route and proves nothing: the corner's own crossings decide.
///
/// # Errors
///
/// A spent budget or a stop.
fn taken_back(
    body: &Brep,
    asked: &BTreeSet<EdgeId>,
    (piece, v): (&Edge<'_>, VertexId),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let far = piece.ends().into_iter().find(|&w| w != v);
    let Some((from, end)) = body.vertex(v).zip(far.and_then(|w| body.vertex(w))) else {
        return Ok(true);
    };
    let w = end.id();
    let left = from.point().distance(end.point());
    let Some(along) = crate::runout::leaving(body, piece.id(), w) else {
        return Ok(true);
    };
    // the other edges at the far end, each with its faces
    let mut beside: Vec<(EdgeId, Vec<FaceId>)> = Vec::new();
    for x in end.edges() {
        pay(1, budget, stop)?;
        if x.id() != piece.id() {
            beside.push((x.id(), x.fins().map(|fin| fin.face).collect()));
        }
    }
    let corner = beside.iter().any(|(x, _)| asked.contains(x));
    for f in piece.fins().map(|fin| fin.face) {
        pay(beside.len(), budget, stop)?;
        let mut others = beside.iter().filter(|(_, on)| on.contains(&f));
        let (Some(&(other, _)), None) = (others.next(), others.next()) else {
            return Ok(true);
        };
        if corner && !asked.contains(&other) {
            continue;
        }
        let Some(beside) = crate::runout::leaving(body, other, w) else {
            return Ok(true);
        };
        let (cos, sin) = (along.dot(beside), along.cross(beside).length());
        if cos < 0.0 && sin <= crate::crease::SMOOTH {
            return Ok(true);
        }
        let back = if corner {
            let edges = [piece.id(), other];
            // the face's uses it walks, before it looks at one
            for l in body.face(f).iter().flat_map(|f| &f.record().loops) {
                pay(1 + l.uses.len(), budget, stop)?;
            }
            match crate::corner::concave_turn(body, f, w, edges, budget, stop) {
                Ok(Some(_)) => 0.0,
                Ok(None) => reach * sin / (1.0 - cos),
                Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            }
        } else {
            (reach * cos / sin).max(0.0)
        };
        // (one that is no number is not shown to be less)
        if back.is_nan() || back >= left {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `steps` units charged and the stop polled, before the walk they are for.
fn pay(steps: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(steps as u64)?)
}

/// The ends of `face`'s own seam edges (each with the face on both its sides), in order.
fn seam_ends(body: &Brep, face: FaceId) -> Vec<VertexId> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let mut out: Vec<VertexId> = Vec::new();
    for u in f.record().loops.iter().flat_map(|l| &l.uses) {
        let Some(x) = body.edge(u.edge) else { continue };
        if !x.fins().all(|fin| fin.face == face) {
            continue;
        }
        for v in x.ends() {
            if !out.contains(&v) {
                out.push(v);
            }
        }
    }
    out
}

/// The faces whose own seam (an edge with the face on both its sides) ends at `v`, in order.
fn own_seams(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        let mut fins = e.fins();
        if let (Some(a), Some(b)) = (fins.next(), fins.next())
            && a.face == b.face
            && !out.contains(&a.face)
        {
            out.push(a.face);
        }
    }
    out
}

/// The hull on `face`'s [`cut_frame`], or in turns of its period for a closed B-spline
/// ([`period_band`], whose widths are sampled: they choose the seam's place and prove no
/// clearance), of the band of `asks` ([`off_crowded_ends`]).
fn band(body: &Brep, face: FaceId, asks: &[BlendAsk], cx: &Cx<'_>) -> Option<Hull> {
    let f = body.face(face)?;
    let uses = || f.record().loops.iter().flat_map(|l| &l.uses);
    let corners: Vec<VertexId> = uses()
        .filter_map(|u| body.edge(u.edge))
        .flat_map(Edge::ends)
        .collect();
    let zone = body.resolution().zone().mm();
    // a closed B-spline has no axis to turn about: its band is in turns of its period
    let Ok((frame, spread)) = or_left(cut_frame(body, face), cx.trace) else {
        let (mut on, mut ends) = (Vec::new(), Vec::new());
        for a in asks {
            let reach = zone + a.size.scale().mm();
            for e in a.edges.iter().filter_map(|&e| body.edge(e)) {
                let [s, t] = e.ends();
                if !uses().any(|u| u.edge == e.id()) {
                    ends.extend(
                        [s, t]
                            .into_iter()
                            .filter(|v| corners.contains(v))
                            .map(|v| (v, reach)),
                    );
                } else if s != t {
                    on.push((e.id(), reach));
                }
            }
        }
        return period_band(body, face, &on, &ends);
    };
    let mut hull = Hull::new();
    for a in asks {
        let reach = zone + a.size.scale().mm() + spread.mm();
        for e in a.edges.iter().filter_map(|&e| body.edge(e)) {
            let ends = e.ends();
            if uses().any(|u| u.edge == e.id()) {
                if ends[0] != ends[1]
                    && let EdgeShape::Curve { curve, interval } = e.shape()
                {
                    hull.add_curve(&frame, curve, *interval, reach);
                }
                continue;
            }
            for v in ends.iter().filter(|v| corners.contains(v)) {
                hull.add_points(&frame, &[body.vertex(*v)?.point()], reach);
            }
        }
    }
    Some(hull)
}

/// The seams [`off_split_seams`] turns off the chain.
struct Split {
    /// Each face whose split seam meets a short piece of the chain, or touches it
    /// ([`seam_touch`]), in order.
    faces: Vec<FaceId>,
    /// Each piece past a touching seam that is not asked but that the run-on across seams'
    /// vertices adds to an ask, with that ask's place.
    run_on: Vec<(usize, EdgeId)>,
}

/// The faces whose split seam meets a short piece of the chain ([`short_split_faces`]) or
/// touches the chain at a vertex ([`seam_touch`]), as the pin's `seam_pieces::pieces` takes
/// them. Past a touch the next piece is asked at the same size and section, or the run-on
/// across seams' vertices ([`crate::insert::runs_on_across_seams`], pin #2864) adds it to an
/// ask of that size and section, the length of either piece aside: the face lies between
/// the two pieces on both sides of its seam there, and the blends on either side of the
/// vertex meet across the seam's edges at every size (solidcore#3474). A touch whose next
/// piece is asked at another size or section, or not reached, leaves its face's seam where
/// it is, as the pin's `apart` does: the turn joins the pieces at every vertex the seam
/// ended at, and a joined edge takes one size. The run-on is read once, and only where a
/// touch's next piece is not asked.
///
/// # Errors
///
/// As [`off_split_seams`].
fn split_seam_faces(body: &Brep, asks: &[BlendAsk]) -> Result<Split, InsertError> {
    let mut faces = short_split_faces(body, asks);
    let mut run_on: Vec<(usize, EdgeId)> = Vec::new();
    let mut apart: Vec<FaceId> = Vec::new();
    let mut run_ons: Option<Option<Vec<BlendAsk>>> = None;
    for (i, a) in asks.iter().enumerate() {
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for v in edge.ends() {
                let Some((n, f)) = seam_touch(body, e, v)
                    .map_err(|cause| InsertError::Plan(PlanError::Trace { ask: i, cause }))?
                else {
                    continue;
                };
                let alike = |b: &BlendAsk| b.size == a.size && b.section == a.section;
                let joined = if let Some(b) = asks.iter().find(|b| b.edges.contains(&n)) {
                    alike(b)
                } else {
                    if run_ons.is_none() {
                        run_ons = Some(crate::insert::runs_on_across_seams(body, asks)?);
                    }
                    let from = run_ons
                        .iter()
                        .flatten()
                        .flatten()
                        .position(|b| b.edges.contains(&n));
                    match from {
                        Some(k) if asks.get(k).is_some_and(alike) => {
                            if !run_on.contains(&(k, n)) {
                                run_on.push((k, n));
                            }
                            true
                        }
                        _ => false,
                    }
                };
                if !joined {
                    if !apart.contains(&f) {
                        apart.push(f);
                    }
                    continue;
                }
                if !faces.contains(&f) {
                    faces.push(f);
                }
            }
        }
    }
    faces.retain(|f| !apart.contains(f));
    Ok(Split { faces, run_on })
}

/// The pin's `seam_pieces::seam_touch` (solidcore#3474): asked edge `e` continued across its
/// end `v` where the seam of a face F on a cylinder or cone runs on through `v` instead of
/// ending there. `v`'s other edges are N and two seam edges of F (each with F on both its
/// sides; a cylinder or cone has one seam line, so they are one seam), `e` and N both open
/// and between F and one other face, and N [`runs_on`](crate::chain::runs_on) from `e` at
/// `v`. N and F; `None` otherwise. A torus's or a closed B-spline's u and v seams meeting
/// there are not read as a touch. Topology and one tangent test.
///
/// # Errors
///
/// Those of the tangent test.
fn seam_touch(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Result<Option<(EdgeId, FaceId)>, crate::TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let ends = edge.ends();
    if ends[0] == ends[1] || !ends.contains(&v) {
        return Ok(None);
    }
    let Some(vx) = body.vertex(v) else {
        return Ok(None);
    };
    let at: Vec<Edge> = vx.edges().collect();
    if at.len() != 4 {
        return Ok(None);
    }
    let mut seams: Vec<FaceId> = Vec::new();
    let mut next: Vec<EdgeId> = Vec::new();
    for x in at.iter().filter(|x| x.id() != e) {
        let mut fins = x.fins();
        match (fins.next(), fins.next(), fins.next()) {
            (Some(p), Some(q), None) if p.face == q.face => seams.push(p.face),
            _ => next.push(x.id()),
        }
    }
    let (&[f, g], &[n]) = (seams.as_slice(), next.as_slice()) else {
        return Ok(None);
    };
    if f != g {
        return Ok(None);
    }
    let Some(ne) = body.edge(n) else {
        return Ok(None);
    };
    if ne.ends()[0] == ne.ends()[1] {
        return Ok(None);
    }
    if !body
        .face(f)
        .is_some_and(|face| matches!(face.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
    {
        return Ok(None);
    }
    let faces_of = |x: &Edge| {
        let mut on: Vec<FaceId> = x.fins().map(|fin| fin.face).collect();
        on.sort_unstable();
        on
    };
    let (on_e, on_n) = (faces_of(&edge), faces_of(&ne));
    let two = matches!(on_e[..], [p, q] if p != q);
    if !two || on_e != on_n || !on_e.contains(&f) {
        return Ok(None);
    }
    Ok(crate::chain::runs_on(body, e, n, v)?.then_some((n, f)))
}

/// The faces whose split seam meets a short piece of the chain (module docs), in order.
fn short_split_faces(body: &Brep, asks: &[BlendAsk]) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = Vec::new();
    for a in asks {
        let reach = a.size.scale().mm();
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for fin in edge.fins() {
                if faces.contains(&fin.face) {
                    continue;
                }
                let Some(face) = body.face(fin.face) else {
                    continue;
                };
                if !matches!(
                    face.surface(),
                    Surface::Cylinder(_)
                        | Surface::Cone(_)
                        | Surface::Sphere(_)
                        | Surface::Torus(_)
                ) {
                    continue;
                }
                let inner = inner_seam_vertices(body, fin.face);
                let short = edge.ends().iter().any(|v| {
                    inner.contains(v)
                        && asks.iter().flat_map(|b| &b.edges).any(|&n| {
                            body.edge(n).is_some_and(|g| {
                                g.ends().contains(v)
                                    && (g.ends()[0] == g.ends()[1] || {
                                        no_longer_than(g.shape(), reach)
                                    })
                            })
                        })
                });
                if short {
                    faces.push(fin.face);
                }
            }
        }
    }
    faces
}

/// The ends of `face`'s seam pieces other than the seam's own two ends, where its seam is
/// in two or more pieces of one curve; empty otherwise.
fn inner_seam_vertices(body: &Brep, face: FaceId) -> Vec<VertexId> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let uses: Vec<EdgeId> = f
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let mut pieces: Vec<(f64, f64, [VertexId; 2])> = Vec::new();
    let mut curve = None;
    let mut seen: Vec<EdgeId> = Vec::new();
    for &e in &uses {
        if seen.contains(&e) || uses.iter().filter(|&&x| x == e).count() != 2 {
            continue;
        }
        seen.push(e);
        let Some(g) = body.edge(e) else {
            return Vec::new();
        };
        let EdgeShape::Curve { curve: c, interval } = g.shape() else {
            continue;
        };
        if g.ends()[0] == g.ends()[1] {
            continue;
        }
        match curve {
            None => curve = Some(c),
            Some(k) if k == c => {}
            Some(_) => return Vec::new(),
        }
        pieces.push((interval.min(), interval.max(), g.ends()));
    }
    if pieces.len() < 2 {
        return Vec::new();
    }
    pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Vec::new();
    };
    let ends = [first.2[0], last.2[1]];
    let mut inner: Vec<VertexId> = pieces
        .iter()
        .flat_map(|p| p.2)
        .filter(|v| !ends.contains(v))
        .collect();
    inner.sort_unstable();
    inner.dedup();
    inner
}

/// Whether the edge is proved no longer than `reach` (mm): over each of [`PIECES`] equal
/// parameter steps, the step times the largest speed the curve's derivative enclosure
/// allows there, summed with a margin for the rounding, is at most `reach`. A collapsed
/// edge has no length.
fn no_longer_than(shape: &EdgeShape, reach: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = shape else {
        return true;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(PIECES);
    let mut bound = 0.0;
    for k in 0..PIECES {
        let (a, b) = (at(k), at(k + 1));
        if b <= a {
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d;
        let [v] = d;
        let speed = fmath::hypot(fmath::hypot(v.x.mag(), v.y.mag()), v.z.mag());
        bound += (b - a) * speed;
    }
    bound.is_finite() && bound * (1.0 + MARGIN) <= reach
}

/// The least sine of the angle between two cylinders' normals at a vertex for them not to
/// touch there: the pin's `seam_pieces::TOUCH_SINE` (2 degrees, the fillet removal's
/// tangency).
const TOUCH_SINE: f64 = 0.034_899_496_702_500_97;

/// [`Off`] for `asks` on `body` where the asked edges are a half of a mitre between two
/// tubes (pin #27115, `seam_pieces::tip_turns`; the elbow of `tests/elbow_halves.rs`), or
/// where the seams of both faces of a chain end together at one of its vertices (the pin's
/// `across_seams`, `chain_end`): each cylinder's seam turned through one end of the half
/// (or of the chain) by [`turn_seam_through`], so that no seam splits the half and its
/// pieces are one edge, blended as one face. Decided from the body before the blend, as the
/// pin decides it in its chain set-up, before the run-on across seams' vertices
/// ([`crate::insert::runs_on_across_seams`]).
///
/// **The half.** Every asked edge lies between the same two cylinder faces, is open, and is
/// asked at one size and section; no vertex has more than two of them; the ends of the run
/// (its vertices of one asked edge, or of two where the cylinders touch and the crease turns over
/// ([`folds_over`]): both halves asked together) are two, and the cylinders touch at both (their
/// radials at the vertex within [`TOUCH_SINE`] of one line), as two tubes do where the mitre's
/// ellipse turns over. The pin reads a closed run (both halves) as no half; scx cuts it at the two touching vertices, so
/// both halves asked together are each one face too, as the pin's test asks
/// (`a_mitred_elbows_halves_are_blended_and_deleted_as_one_face_each`).
///
/// Where a seam of either face ends at a vertex of the run, each face whose seam does not
/// already end at the chosen end (the run's end a seam ends at, else its first) is turned
/// through it; the pieces the old seam end split are joined there, except at a touching end,
/// where the crease closes and the two halves stay two edges (the pin's
/// `seam_turn::crease_closes_at`). Vertices inside the run where only two of its pieces meet
/// (a Boolean left them) are joined too (the pin's `join_split_ends`).
///
/// **Seams ending together.** Otherwise, at an asked edge's end where its next piece (asked
/// alike, running on) and one seam of each of its two cylinder faces end, both seams are
/// turned through the chain's end that the two pieces reach ([`chain_end`]).
///
/// **A sphere's seam** (row PF6154, beyond the pin: the pin keeps the seam and makes the
/// extra face, docs/12 `pin-sphere-seam-adds-a-blend-face`). Otherwise, at an asked edge's
/// end where only its next piece (asked alike, running on) and the seam of one of the two
/// faces, a sphere, end, that seam is turned through the nearer far end of the two pieces
/// that is the convex corner of a feature standing out of the sphere ([`sphere_seam_plan`]):
/// a box standing on a sphere whose seam climbs to the box's foot has the seam end at a
/// corner of the foot, so the round along the side the seam met is one face. A groove's
/// tip, a vertex blend's corner or a corner where the chain leaves the sphere is no target,
/// and the seam stays. A sphere's NURBS twin (a B-spline face its net proves closed, row
/// PF6209) is turned alike, read in its parameter ([`SeamTurn::of`]), promotion on or off.
///
/// **The caller's rules** ([`rules_through`]): each joined edge's ends keep the turn rules
/// and setbacks of the asked edge they were the end of, so a rule at a corner holds whichever
/// piece of the chain it was asked on, as where the blend takes out its own splits
/// ([`crate::own_splits`], the pin's `EdgeEndTurns`). A turn rule or corner style at a vertex
/// a join takes away, where the pieces ran on, styles nothing and is dropped.
///
/// With the options on the turned body; `None` where none applies, a turn is refused, a join
/// would change what is asked or take a vertex a setback names, or the draft does not finish:
/// the blend then runs on the body as given.
pub(crate) fn off_mitre_tips(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<(Off, BlendOptions)> {
    let first = asks.first()?;
    if asks
        .iter()
        .any(|a| a.size != first.size || a.section != first.section)
    {
        return None;
    }
    let edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let plan = tip_turns(body, &edges)
        .or_else(|| across_seams_plan(body, &edges))
        .or_else(|| sphere_seam_plan(body, &edges))?;
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    for (face, keep) in &plan.turns {
        let left = seam_ends(body, *face)
            .into_iter()
            .find(|v| plan.on_chain.contains(v));
        let join = !left.is_some_and(|v| keep.contains(&v));
        let Ok(t) = or_left(
            turn_seam_through(&mut draft, *face, plan.target, join, cx.doc),
            cx.trace,
        ) else {
            return None;
        };
        joins.extend_from_slice(t.joins());
    }
    for &v in &plan.joins {
        if let Ok(j) = draft.join_edges_at_anew(v, cx.doc) {
            joins.push(j);
        }
    }
    if plan.turns.is_empty() && joins.is_empty() {
        return None;
    }
    let opts = rules_through(body, &joins, opts)?;
    Some((mapped(draft, &joins, asks, cx)?, opts))
}

/// A body whose asked edges are made whole ([`off_bare_vertices`]).
pub(crate) struct Whole {
    pub off: Off,
    /// The options carried onto the joined body ([`rules_through`]).
    pub opts: BlendOptions,
    /// The joins made, in order.
    joins: Vec<EdgeJoin>,
}

impl Whole {
    /// `warnings` of the blend of the joined body, with each pick not honoured that is a joined edge
    /// named for every asked edge joined into it: the joined edge has the id of one of them only.
    pub(crate) fn name_pieces(&self, warnings: &mut Vec<Warning>) {
        for j in self.joins.iter().rev() {
            let of_survivor = |w: &&Warning| {
                w.entity == Entity::Edge(j.survivor)
                    && matches!(w.kind, WarningKind::PickNotHonoured { .. })
            };
            let entity = Entity::Edge(j.absorbed);
            let of_absorbed = |w: &Warning| Warning { entity, ..*w };
            let more: Vec<Warning> = warnings
                .iter()
                .filter(of_survivor)
                .map(of_absorbed)
                .collect();
            warnings.extend(more);
        }
        warnings.sort();
        warnings.dedup();
    }
}

/// `asks` on `body` with each asked edge that only a bare vertex parts made one edge (row
/// `PF7705`), and `opts` carried onto it ([`rules_through`]); `None` where there is none.
///
/// A cut that takes the middle of a closed face's seam can leave a short end of the seam that
/// bounds nothing. The Boolean takes that end out, and the vertex it stood on stays between two
/// pieces of the cut's edge, each traced by itself. Nothing ends there: the pieces lie between the
/// same two faces, run on ([`crate::chain::seam_continuation`]) and are shown to be one curve
/// ([`one_curve`]), so they are one edge of the solid. Left apart, a piece shorter than the blend
/// reaches has no whole section of its own, and the corner at its other end is refused. So only
/// pieces of which one ends at a corner of the chain are joined: a smooth chain is built from its
/// pieces as they are, and pieces that would close into one edge stay apart.
///
/// No seam is moved: one that still ends on the edge keeps its vertex, and the vertex stays.
/// Both pieces are asked by one ask, not at a size that varies along the edge (its law is placed
/// on the edges as asked). A join the draft refuses leaves the two as they are.
///
/// # Errors
///
/// [`InsertError::Exhausted`] / [`InsertError::Stopped`] where `budget` or a stop cuts a read or a join
/// short: that is no refused join.
// perf: PF7705: the test counts the edges at each asked edge's ends; where one is bare, its
// pieces' curves are joined and their faces' pcurves written again
pub(crate) fn off_bare_vertices(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Whole>, InsertError> {
    let mut bare: Vec<VertexId> = Vec::new();
    for a in asks.iter().filter(|a| !matches!(a.size, Size::Law(_))) {
        for edge in a.edges.iter().filter_map(|&e| body.edge(e)) {
            for v in edge.ends() {
                if bare.contains(&v) || body.vertex(v).is_none_or(|v| v.edges().count() != 2) {
                    continue;
                }
                match crate::chain::seam_continuation(body, edge.id(), v) {
                    Ok(Some(next))
                        if a.edges.contains(&next) && one_curve(body, edge.id(), next, v) =>
                    {
                        // the pieces' far ends: a corner at one of them needs the whole edge
                        for (e, from) in [(edge.id(), v), (next, v)] {
                            if ends_at_corner(body, e, from, &a.edges)? {
                                bare.push(v);
                                break;
                            }
                        }
                    }
                    Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
                    // another ask's edge or none, or a direction that does not read: left apart
                    Ok(_) | Err(_) => {}
                }
            }
        }
    }
    if bare.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    for v in bare {
        cx.stop.check()?;
        match draft.join_curves_at_fitting(v, cx.doc, cx.settings.proofs, budget, cx.stop) {
            Ok(join) => joins.push(join),
            Err(Refusal::Exhausted(x)) => return Err(x.into()),
            Err(Refusal::Stopped) => return Err(InsertError::Stopped),
            Err(_) => {}
        }
    }
    budget.charge(0)?;
    if joins.is_empty() {
        return Ok(None);
    }
    let Some(opts) = rules_through(body, &joins, opts) else {
        return Ok(None);
    };
    let off = mapped(draft, &joins, asks, cx);
    // pieces that make the whole of a closed edge stay apart
    let closed = |off: &Off| {
        joins.iter().any(|j| {
            let ends = off.body.edge(j.survivor).map(Edge::ends);
            ends.is_some_and(|[a, b]| a == b)
        })
    };
    Ok(off
        .filter(|off| !closed(off))
        .map(|off| Whole { off, opts, joins }))
}

/// Whether the asked edge `e` turns a corner into another edge of `asked` at its end away from `v`: one
/// of them ends there, and no edge of `body` runs on from `e` there. Not at an open end of what is
/// asked, nor where a smooth edge goes on unasked, nor where a direction does not read.
fn ends_at_corner(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    asked: &[EdgeId],
) -> Result<bool, InsertError> {
    let ends = body.edge(e).map(Edge::ends);
    let Some(far) = ends.and_then(|ends| ends.into_iter().find(|&w| w != v)) else {
        return Ok(false);
    };
    let Some(there) = body.vertex(far) else {
        return Ok(false);
    };
    let others: Vec<EdgeId> = there.edges().map(Edge::id).filter(|&x| x != e).collect();
    for &x in &others {
        match crate::chain::runs_on(body, e, x, far) {
            Ok(false) => {}
            Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(true) | Err(_) => return Ok(false),
        }
    }
    Ok(others.iter().any(|x| asked.contains(x)))
}

/// Whether edges `a` and `b`, which run on at their common end `v` between the same two faces, are
/// one curve within the accuracy they state: two traced curves (each with its accuracy recorded), on
/// faces that cross in one curve near the place both end at ([`cross_once`]). Each edge lies on both
/// faces within its accuracy, so both follow that one curve, one each way from `v`. Two exact
/// edges on different curves may be a corner of the design: not shown to be one.
fn one_curve(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    let (Some(a), Some(b)) = (body.edge(a), body.edge(b)) else {
        return false;
    };
    let (EdgeShape::Curve { curve: ca, .. }, EdgeShape::Curve { curve: cb, .. }) =
        (a.shape(), b.shape())
    else {
        return false;
    };
    // pieces of one curve's record are the blend's own already (`own_splits`)
    if ca == cb || a.accuracy().is_none() || b.accuracy().is_none() {
        return false;
    }
    // where each edge's own pcurve on a face ends at the vertex
    let places = |x: &Edge<'_>| -> Vec<(FaceId, Point2)> {
        let from_start = x.start().id() == v;
        x.uses()
            .filter_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    let t = if from_start {
                        interval.min()
                    } else {
                        interval.max()
                    };
                    Some((u.face().id(), curve.point(t)))
                }
                UseGeom::Point(_) => None,
            })
            .collect()
    };
    let (pa, pb) = (places(&a), places(&b));
    let &[(f, fa), (g, ga)] = pa.as_slice() else {
        return false;
    };
    let on_b = |f: FaceId| match pb.iter().filter(|p| p.0 == f).collect::<Vec<_>>()[..] {
        [&(_, at)] => Some(at),
        _ => None,
    };
    let (Some(sf), Some(sg), Some(fb), Some(gb)) = (body.face(f), body.face(g), on_b(f), on_b(g))
    else {
        return false;
    };
    let gap = crate::chain::accuracy(body, a) + crate::chain::accuracy(body, b);
    f != g && cross_once([(sf.surface(), [fa, fb]), (sg.surface(), [ga, gb])], gap)
}

/// Whether two surfaces, each with the parameters two edges end at on it, are shown to cross in one
/// curve near there: on each the two are one place ([`one_place`]), the surface is smooth across it, the
/// two part there by more than what is left of a turn on either can undo, and one crossing alone runs
/// through what lies between and about the two ends, as far as `gap` mm along it ([`one_branch`]).
///
/// Two places farther apart than rounding show nothing, however near they are and however well their normals agree:
/// between them a surface may rise and fall, and each may lie on a crossing of its own.
///
/// The normals are read at both parameters from every side of a knot there, so on both edges' own
/// approaches and across a closed surface's seam: on one side of a knot alone a surface that turns
/// there may seem to cross the other. A surface is smooth where they stand within
/// [`PARALLEL_ANGLE_RAD`] of each other; the two cross where each of the one's stands more than four
/// times that from each of the other's. A normal that does not read shows nothing.
fn cross_once(on: [(&Surface, [Point2; 2]); 2], gap: f64) -> bool {
    let sides = [Approach::Below, Approach::Above];
    let normals = on.map(|(s, [p, q])| -> Option<Vec<Vec3>> {
        if !one_place(s, p, q) {
            return None;
        }
        let mut read = Vec::with_capacity(8);
        for at in [p, q] {
            for u in sides {
                for v in sides {
                    read.push(s.normal(at, [u, v])?.as_vec());
                }
            }
        }
        Some(read)
    });
    let [Some(m), Some(n)] = normals else {
        return false;
    };
    let smooth = |all: &[Vec3]| {
        all.iter().all(|a| {
            let one = |b: &Vec3| {
                a.dot(*b) > 0.0 && a.cross(*b).length() <= fmath::sin(PARALLEL_ANGLE_RAD)
            };
            all.iter().all(one)
        })
    };
    let most = fmath::sin(4.0 * PARALLEL_ANGLE_RAD);
    smooth(&m)
        && smooth(&n)
        && m.iter()
            .all(|a| n.iter().all(|b| a.cross(*b).length() > most))
        && one_branch(on, gap)
}

/// Whether two surfaces are proved to have one crossing alone between and about the parameters two edges
/// end at on each, `on` as [`cross_once`] takes them, as far as `gap` mm along it. The ends' own
/// readings do not show it: a net may rise and fall between two parameters next to each other.
///
/// Each surface is read over the box of its two parameters, the second put by whole periods beside the
/// first, on every knot span the box meets ([`Surface::jet1_over`]). Two points of the box are apart in
/// space by `du U + dv V`, `U` and `V` means of the partials along the segment between them, so in the
/// partials' enclosures, and so square to `U x V`, in the enclosed normal. Two crossings are so on both
/// surfaces, and stand apart along the cross product of a normal of each box. Where that keeps to one
/// side of a plane, every two crossings are one before the other along it: none lie side by side.
///
/// The secants need one continuous chart over the box. A period may be recorded of a net whose ends are a
/// rounding apart, and no partial holds that jump, so a box that meets the ends of a net's period is
/// read only where the net closes there to the bit ([`closed_exactly`]). A procedural surface has no such
/// reading: an offset or a drafted wall may jump at a corner of what it is made of. The analytic kinds
/// have no ends.
///
/// And the crossing does not leave the boxes on the way: along it `u` changes by at most `|V| / |N|` a mm
/// and `v` by `|U| / |N|`, and the boxes are grown by that over `gap` and the ends' distance.
fn one_branch(on: [(&Surface, [Point2; 2]); 2], gap: f64) -> bool {
    // `[p, q]` along one direction, `q` beside `p` by whole periods, and whether it was moved. The
    // period is a length rounded twice at most (a turn, times a radius)
    let beside = |a: f64, b: f64, period: Option<f64>| -> (Ivl, bool) {
        let turns = period.map_or(0.0, |p| ((b - a) / p).round());
        if turns == 0.0 {
            return (Ivl::new(a.min(b), a.max(b)), false);
        }
        let p = Ivl::from(period.unwrap_or(0.0));
        let p = p + Ivl::new(-1.0, 1.0) * Ivl::from(gamma(2)) * p;
        let b = Ivl::from(b) - Ivl::from(turns) * p;
        (Ivl::new(b.lo.min(a), b.hi.max(a)), true)
    };
    let ends = on.map(|(s, [p, q])| {
        let d = s.domain();
        [
            beside(p.x, q.x, d.u.period()),
            beside(p.y, q.y, d.v.period()),
        ]
    });
    // the way in space, with the rounding of the points read
    let way = on.iter().fold(Ivl::from(gap), |sum, (s, [p, q])| {
        let (p, q) = (s.point(*p).to_vec(), s.point(*q).to_vec());
        let read = Ivl::from(gamma(32)) * (Ivl::from(p.length()) + Ivl::from(q.length()));
        sum + (p.map(Ivl::from) - q.map(Ivl::from)).norm() + read
    });
    let way = way.hi;
    // the boxes grown by `by` along u and v of each, and how far the crossing may run in them
    let reach = |by: [[f64; 2]; 2]| -> Option<[[f64; 2]; 2]> {
        let read = |k: usize| -> Option<(Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>)> {
            let ((s, _), [u, v], [du, dv]) = (on.get(k)?, ends.get(k)?, by.get(k)?);
            // rounded outward, so grown by `du` and `dv` at least
            let wide = |x: Ivl, d: f64| x + Ivl::new(-d, d);
            let (bu, bv) = (wide(u.0, *du), wide(v.0, *dv));
            if !continuous(s, ParamAxis::U, bu, u.1) || !continuous(s, ParamAxis::V, bv, v.1) {
                return None;
            }
            let about = Extent2d::from_bounds(bu.lo, bv.lo, bu.hi, bv.hi)?;
            let jet = s.jet1_over(about)?;
            let (su, sv) = (jet.su, jet.sv);
            Some((su, sv, su.cross(sv)))
        };
        let (a, b) = (read(0)?, read(1)?);
        // the least part of `x` along its middle, over its own largest length or as it is
        let least = |x: Vec3<Ivl>| -> Option<f64> {
            let m = x.map(Ivl::mid);
            let along = x.dot(m.map(Ivl::from)) / m.map(Ivl::from).norm();
            (along.lo > 0.0 && along.hi.is_finite()).then_some(along.lo)
        };
        let line = a.2.cross(b.2);
        let slant = Ivl::from(least(line)?) / line.norm();
        let run = (Ivl::from(way) / Ivl::from(slant.lo)).hi;
        let rates = |(su, sv, n): (Vec3<Ivl>, Vec3<Ivl>, Vec3<Ivl>)| -> Option<[f64; 2]> {
            let n = Ivl::from(least(n)?);
            let over = |d: Vec3<Ivl>| (Ivl::from(run) * d.norm() / n).hi;
            Some([over(sv), over(su)])
        };
        let out = [rates(a)?, rates(b)?];
        out.iter().flatten().all(|x| x.is_finite()).then_some(out)
    };
    let Some(first) = reach([[0.0; 2]; 2]) else {
        return false;
    };
    let grown = first.map(|k| k.map(|x| 2.0 * x));
    reach(grown).is_some_and(|need| {
        let within = |(n, g): (&f64, &f64)| n <= g;
        need.iter()
            .flatten()
            .zip(grown.iter().flatten())
            .all(within)
    })
}

/// Whether `s`, an analytic surface or a net, is one continuous chart over `about` along `axis`
/// ([`one_branch`]): `moved` where a parameter of it was taken there by whole periods. A net is continuous
/// inside its domain, where its period starts and ends; `about` meets an end also where it only touches it.
fn continuous(s: &Surface, axis: ParamAxis, about: Ivl, moved: bool) -> bool {
    let Surface::Nurbs(n) = s else {
        return true;
    };
    let Some(period) = n.period(axis) else {
        return true;
    };
    let start = n.knot_vector(axis).domain().min();
    let end = (Ivl::from(start) + Ivl::from(period)).lo;
    let within = !moved && about.lo > start && about.hi < end;
    within || closed_exactly(n, axis).is_some()
}

/// Whether `p` and `q` are one place of `s`: the same parameters, or whole periods of `s` apart (a
/// period is the kind's own, or proved of the net), but for rounding, and the same point of space but
/// for the rounding that leaves and its own.
///
/// Along a direction with a period `P` a parameter was taken to its copy by the surface's inversion,
/// `from + (t - from).rem_euclid(P)`: three rounded operations (the two sums, and the period added to a
/// remainder below zero), each of numbers up to the larger of `P` and the parameters, so a parameter by
/// the seam carries the rounding of `P` though it is near zero itself. Two such, and the difference
/// taken here, are seven. Along a direction without a period only the parameters' own size rounds.
///
/// Such a place is a candidate only: what lies between the two parameters is [`one_branch`]'s to show.
fn one_place(s: &Surface, p: Point2, q: Point2) -> bool {
    let domain = s.domain();
    // how far apart rounding may leave the two along a direction, where they are no farther
    let apart = |a: f64, b: f64, period: Option<f64>| -> Option<f64> {
        let own = a.abs().max(b.abs());
        let (turn, rounding) = match period {
            Some(p) => (p * ((b - a) / p).round(), gamma(7) * own.max(p)),
            None => (0.0, 4.0 * f64::EPSILON * own),
        };
        ((b - a - turn).abs() <= rounding).then_some(rounding)
    };
    let (Some(du), Some(dv)) = (
        apart(p.x, q.x, domain.u.period()),
        apart(p.y, q.y, domain.v.period()),
    ) else {
        return false;
    };
    let jet = s.jet::<1>(p, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
        return false;
    };
    let (at, beside) = (s.point(p).to_vec(), s.point(q).to_vec());
    // `gamma_32` of a point's size for reading it, as `scx_num::tol::within_contact_tol` takes
    let read = gamma(32) * at.length().max(beside.length());
    (at - beside).length() <= du * su.length() + dv * sv.length() + read
}

/// `opts` on the body `joins` make of `body`, in order (the pin's `EdgeEndTurns` through
/// `without_splits_with_ends`, #16654, as [`crate::own_splits`] carries it): the joined edge
/// runs from the survivor's far end to the absorbed edge's, and each end keeps the turn rules
/// ([`BlendOptions::edge_turns`]) and setbacks ([`BlendOptions::setbacks`]) of the asked edge
/// it was the end of, their groups and distances as asked. A rule of both ends of a joined
/// piece holds at its far end only, since the vertex between is gone. A turn rule or corner
/// style ([`BlendOptions::corner_at`]) at a vertex a join takes away is dropped: the pieces run
/// on there, and the body as given builds the same with or without it. `None` where a setback
/// names such a vertex (named and left out before the blend gets here, `SetbackAtJoin`), or a
/// joined edge's ends cannot be read: the body is then blended as given. A joined piece closed on that vertex has no
/// far end to keep a rule at either. Options with no rules are returned as they are.
fn rules_through(body: &Brep, joins: &[EdgeJoin], opts: &BlendOptions) -> Option<BlendOptions> {
    let mut out = opts.clone();
    if joins.is_empty()
        || (opts.edge_turns.is_empty()
            && opts.setbacks.is_empty()
            && opts.corner_at.is_empty()
            && opts.edge_extensions.is_empty())
    {
        return Some(out);
    }
    let gone = |v: VertexId| joins.iter().any(|j| j.vertex == v);
    // a turn rule or corner style at the vertex between two joined pieces has no turn or
    // corner to style there on the body as given either (the pieces run on: it builds as
    // without it), and goes; a setback there is named and left out before this
    // (`SetbackAtJoin`, row PF3149), and any left keeps the body as given
    if opts.setbacks.iter().any(|s| s.vertex.is_some_and(gone)) {
        return None;
    }
    out.edge_turns.retain(|t| !t.vertex.is_some_and(gone));
    out.edge_extensions.retain(|x| !x.vertex.is_some_and(gone));
    out.corner_at.retain(|c| !gone(c.vertex));
    let mut ends: BTreeMap<EdgeId, [VertexId; 2]> = BTreeMap::new();
    for j in joins {
        let far = |e: EdgeId| -> Option<VertexId> {
            let two = if let Some(&two) = ends.get(&e) {
                two
            } else {
                let x = body.edge(e)?;
                [x.start().id(), x.end().id()]
            };
            two.into_iter().find(|&w| w != j.vertex)
        };
        let (s, a) = (far(j.survivor)?, far(j.absorbed)?);
        ends.insert(j.survivor, [s, a]);
        let kept = |edge: EdgeId, vertex: Option<VertexId>| {
            if edge == j.survivor {
                (j.survivor, vertex.or(Some(s)))
            } else if edge == j.absorbed {
                (j.survivor, vertex.or(Some(a)))
            } else {
                (edge, vertex)
            }
        };
        for t in &mut out.edge_turns {
            (t.edge, t.vertex) = kept(t.edge, t.vertex);
        }
        for x in &mut out.edge_extensions {
            (x.edge, x.vertex) = kept(x.edge, x.vertex);
        }
        for b in &mut out.setbacks {
            (b.edge, b.vertex) = kept(b.edge, b.vertex);
        }
    }
    Some(out)
}

/// The turns [`off_mitre_tips`] makes.
struct TipPlan {
    /// The end every seam is turned through.
    target: VertexId,
    /// Each face turned, with the vertices where its old seam end's pieces stay apart (the
    /// run's touching ends).
    turns: Vec<(FaceId, Vec<VertexId>)>,
    /// The vertices of the asked edges.
    on_chain: Vec<VertexId>,
    /// The vertices inside the run where only two of its pieces meet, joined.
    joins: Vec<VertexId>,
}

/// The faces of `edge`, sorted.
fn faces_of(edge: &Edge) -> Vec<FaceId> {
    let mut on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    on.sort_unstable();
    on
}

/// The axis of a cylinder face: its frame's origin and direction.
fn cylinder_axis(body: &Brep, f: FaceId) -> Option<(Point3, Vec3)> {
    match body.face(f)?.surface() {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    }
}

/// Whether cylinders about `a` and `b` touch at `p`: their radials there within
/// [`TOUCH_SINE`] of one line (the pin's test in `tip_turns`).
fn cylinders_touch_at(a: (Point3, Vec3), b: (Point3, Vec3), p: Point3) -> bool {
    let radial = |(o, d): (Point3, Vec3)| {
        let w = p - o;
        let r = w - d * w.dot(d);
        let n = r.length();
        (n > 0.0).then(|| r / n)
    };
    match (radial(a), radial(b)) {
        (Some(x), Some(y)) => x.cross(y).length() <= TOUCH_SINE,
        _ => false,
    }
}

/// Whether the crease between cylinders about `a` and `b` turns over at `v`, where the edges `e` and
/// `o` meet: the cross product of their radials passes through zero there, so it points one way a
/// little inside `e` and the other way inside `o`. A chamfer's edge cut where it starts to narrow
/// ([`crate::narrow_split`]) is cut near such a point, within [`TOUCH_SINE`] of it on a small
/// chamfer, and turns over nowhere at the cut (row `PF9401`).
fn folds_over(a: (Point3, Vec3), b: (Point3, Vec3), v: VertexId, [e, o]: [&Edge; 2]) -> bool {
    let bend = |x: &Edge| {
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            return None;
        };
        let part = if x.start().id() == v {
            FOLD_STEP
        } else {
            1.0 - FOLD_STEP
        };
        let p = curve.point(interval.evaluate(part));
        let radial = |(o, d): (Point3, Vec3)| (p - o) - d * (p - o).dot(d);
        Some(radial(a).cross(radial(b)))
    };
    matches!((bend(e), bend(o)), (Some(x), Some(y)) if x.dot(y) < 0.0)
}

/// How far inside each edge [`folds_over`] reads it, as a share of the edge.
const FOLD_STEP: f64 = 1e-2;

/// The pin's `seam_pieces::tip_turns` (module docs of [`off_mitre_tips`], "The half").
fn tip_turns(body: &Brep, edges: &[EdgeId]) -> Option<TipPlan> {
    let first = body.edge(*edges.first()?)?;
    let pair = faces_of(&first);
    let &[f, g] = pair.as_slice() else {
        return None;
    };
    if f == g {
        return None;
    }
    let mut count: Vec<(VertexId, usize)> = Vec::new();
    for &e in edges {
        let edge = body.edge(e)?;
        let ends = edge.ends();
        if faces_of(&edge) != pair || ends[0] == ends[1] {
            return None;
        }
        for v in ends {
            match count.iter_mut().find(|(w, _)| *w == v) {
                Some((_, n)) => *n += 1,
                None => count.push((v, 1)),
            }
        }
    }
    if count.iter().any(|&(_, n)| n > 2) {
        return None;
    }
    let (af, ag) = (cylinder_axis(body, f)?, cylinder_axis(body, g)?);
    let touch = |v: VertexId| {
        body.vertex(v)
            .is_some_and(|x| cylinders_touch_at(af, ag, x.point()))
    };
    let folds = |v: VertexId| {
        let at: Vec<Edge> = (edges.iter())
            .filter_map(|&e| body.edge(e))
            .filter(|e| e.ends().contains(&v))
            .collect();
        matches!(at.as_slice(), [e, o] if folds_over(af, ag, v, [e, o]))
    };
    let ends: Vec<VertexId> = count
        .iter()
        .filter(|&&(v, n)| n == 1 || (touch(v) && folds(v)))
        .map(|&(v, _)| v)
        .collect();
    let &[ta, tb] = ends.as_slice() else {
        return None;
    };
    if !(touch(ta) && touch(tb)) {
        return None;
    }
    let on_chain: Vec<VertexId> = count.iter().map(|&(v, _)| v).collect();
    let seam_at: Vec<(FaceId, Vec<VertexId>)> = [f, g]
        .into_iter()
        .map(|x| (x, seam_ends(body, x)))
        .collect();
    let joins: Vec<VertexId> = count
        .iter()
        .filter(|&&(v, n)| {
            n == 2 && !ends.contains(&v) && body.vertex(v).is_some_and(|x| x.edges().count() == 2)
        })
        .map(|&(v, _)| v)
        .collect();
    let touched = seam_at
        .iter()
        .any(|(_, at)| at.iter().any(|v| on_chain.contains(v)));
    if !touched && joins.is_empty() {
        return None;
    }
    let target = [ta, tb]
        .into_iter()
        .find(|t| seam_at.iter().any(|(_, at)| at.contains(t)))
        .unwrap_or(ta);
    let turns = if touched {
        seam_at
            .into_iter()
            .filter(|(_, at)| !at.is_empty() && !at.contains(&target))
            .map(|(x, _)| (x, vec![ta, tb]))
            .collect()
    } else {
        Vec::new()
    };
    Some(TipPlan {
        target,
        turns,
        on_chain,
        joins,
    })
}

/// The pin's `seam_pieces::across_seams` with `chain_end` (module docs of
/// [`off_mitre_tips`], "Seams ending together"): the first asked edge `e` whose end `v` has,
/// besides `e`, only its next piece N (asked, between the same two faces, open, running on
/// from `e` at `v`) and one seam of each of the two faces (each with the face on both its
/// sides), both faces cylinders; the plan turns both seams through the far end of `e` or of
/// N that no other asked edge ends at. `None` where there is none.
fn across_seams_plan(body: &Brep, edges: &[EdgeId]) -> Option<TipPlan> {
    let on_chain: Vec<VertexId> = edges
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    for &e in edges {
        let edge = body.edge(e)?;
        let ends = edge.ends();
        if ends[0] == ends[1] {
            continue;
        }
        let on_e = faces_of(&edge);
        let &[f, g] = on_e.as_slice() else { continue };
        if f == g {
            continue;
        }
        for v in ends {
            let Some(vx) = body.vertex(v) else { continue };
            let mut seams = [0_usize; 2];
            let mut next: Vec<EdgeId> = Vec::new();
            for x in vx.edges().filter(|x| x.id() != e) {
                let on = faces_of(&x);
                match on.as_slice() {
                    [p, q] if p == q && (*p == f || *p == g) => {
                        if let Some(s) = seams.get_mut(usize::from(*p == g)) {
                            *s += 1;
                        }
                    }
                    _ => next.push(x.id()),
                }
            }
            let (&[n], [1, 1]) = (next.as_slice(), seams) else {
                continue;
            };
            let Some(ne) = body.edge(n) else { continue };
            if !edges.contains(&n) || ne.ends()[0] == ne.ends()[1] || faces_of(&ne) != on_e {
                continue;
            }
            if !crate::chain::runs_on(body, e, n, v).unwrap_or(false) {
                continue;
            }
            if cylinder_axis(body, f).is_none() || cylinder_axis(body, g).is_none() {
                continue;
            }
            let Some(target) = chain_end(body, edges, e, n, v) else {
                continue;
            };
            return Some(TipPlan {
                target,
                turns: vec![(f, Vec::new()), (g, Vec::new())],
                on_chain,
                joins: Vec::new(),
            });
        }
    }
    None
}

/// A sphere's seam ending inside a chain (row PF6154, beyond the pin; module docs of
/// [`off_mitre_tips`], "A sphere's seam"): the first asked edge `e` whose end `v` has, besides
/// `e`, only its next piece N (asked, between the same two faces, open, running on from `e` at
/// `v`) and one seam of one of the two faces, a sphere (both the seam's sides on it; or a
/// B-spline its net proves closed, its turn read in `u`: [`SeamTurn`]). The
/// seam is the sphere's parameterisation, not a feature: left there it parts the chain at
/// `v`, and the blend's faces with it (a section across the round at `v`, one face more than
/// the same solid with its seam elsewhere). The plan turns the seam through the far end of
/// `e` or of N, whichever lies the lesser turn about the sphere's axis from the seam (`e`'s on
/// a tie), so the seam ends where the chain has a vertex of its own and the two pieces join.
/// A far end is a target only where the chain, on the sphere both sides, turns about one edge
/// it does not ask, and that edge is convex: the foot's corner of a feature standing out of
/// the sphere, where the rounds mitre and the seam ends at the mitre (row PF5718). A vertex
/// blend's corner (another asked edge), a concave one (a groove's tip, where its rims meet)
/// or one where the chain leaves the sphere (a notch in a cut sphere's rim) is passed over
/// for the other far end. `None` where there is none, neither far end is a target, or a far end is the
/// seam's own (a closed chain of the two pieces alone).
fn sphere_seam_plan(body: &Brep, edges: &[EdgeId]) -> Option<TipPlan> {
    let on_chain: Vec<VertexId> = edges
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    for &e in edges {
        let edge = body.edge(e)?;
        let ends = edge.ends();
        if ends[0] == ends[1] {
            continue;
        }
        let on_e = faces_of(&edge);
        let &[f, g] = on_e.as_slice() else { continue };
        if f == g {
            continue;
        }
        for v in ends {
            let Some(vx) = body.vertex(v) else { continue };
            let mut seam_of: Vec<(FaceId, EdgeId)> = Vec::new();
            let mut next: Vec<EdgeId> = Vec::new();
            for x in vx.edges().filter(|x| x.id() != e) {
                let on = faces_of(&x);
                match on.as_slice() {
                    [p, q] if p == q && (*p == f || *p == g) => {
                        seam_of.push((*p, x.id()));
                    }
                    _ => next.push(x.id()),
                }
            }
            let (&[n], &[(sphere, seam)]) = (next.as_slice(), seam_of.as_slice()) else {
                continue;
            };
            let Some(about) = SeamTurn::of(body, sphere, seam, v) else {
                continue;
            };
            let Some(ne) = body.edge(n) else { continue };
            if !edges.contains(&n) || ne.ends()[0] == ne.ends()[1] || faces_of(&ne) != on_e {
                continue;
            }
            if !crate::chain::runs_on(body, e, n, v).unwrap_or(false) {
                continue;
            }
            // the far end of each piece and its turn from the seam, in turns either way
            let turn = |w: VertexId| about.turn(body, sphere, w);
            let far = |piece: &Edge| {
                let [a, b] = piece.ends();
                if a == v { b } else { a }
            };
            let (fe, fn_) = (far(&edge), far(&ne));
            if fe == v || fn_ == v {
                continue;
            }
            // a target is a corner where the chain, on the sphere both sides, turns about one
            // edge it does not ask, convex (the foot of a feature standing out of the sphere:
            // its rounds mitre there and the seam ends at the mitre, row PF5718); not a vertex
            // blend's corner (another asked edge), a concave one (a groove's tip, its rims
            // meeting in a point), nor one where the chain leaves the sphere (a notch in a rim)
            let plain = |w: VertexId| {
                let Some(x) = body.vertex(w) else {
                    return false;
                };
                let (asked, other): (Vec<EdgeId>, Vec<EdgeId>) =
                    x.edges().map(Edge::id).partition(|y| edges.contains(y));
                let &[o] = other.as_slice() else {
                    return false;
                };
                asked.len() == 2
                    && asked
                        .iter()
                        .all(|&y| body.edge(y).is_some_and(|y| faces_of(&y).contains(&sphere)))
                    && matches!(
                        scx_bodyq::convex_mid(body, o, PARALLEL_ANGLE_RAD),
                        Ok(scx_bodyq::Convexity::Convex)
                    )
            };
            let (Some(a), Some(b)) = (turn(fe), turn(fn_)) else {
                continue;
            };
            let order = if b < a { [fn_, fe] } else { [fe, fn_] };
            let Some(&target) = order.iter().find(|&&w| plain(w)) else {
                continue;
            };
            return Some(TipPlan {
                target,
                turns: vec![(sphere, Vec::new())],
                on_chain,
                joins: Vec::new(),
            });
        }
    }
    None
}

/// How [`sphere_seam_plan`] measures a vertex's turn from a sphere face's seam: about the
/// sphere's axis, or, for a B-spline face its net proves closed in `u` (a sphere's NURBS
/// twin, row PF6209), in the net's `u` from the seam at the domain's start (the twin's `u`
/// is the sphere's angle about its axis, so either reads the same turn).
enum SeamTurn {
    /// An analytic sphere's frame.
    Axis(scx_num::frame::Frame),
    /// A closed B-spline's `u` domain start and period.
    Param { start: f64, period: f64 },
}

impl SeamTurn {
    /// The measure for face `f` of `body`: an analytic sphere; or a NURBS face its net
    /// proves closed in `u`, smooth across its cut (row PF6209: the pin reads a closed
    /// B-spline's seam from its net, `surface/spline_seam.rs` `spline_seam_at`; no
    /// recognition, so a sphere's NURBS twin is turned with geometry promotion disabled
    /// too, row PF6194), and its `seam` runs from `v` to a pole, a vertex no other edge with a
    /// curve ends at: a closed side from rim to rim (a cylinder's NURBS image) is no sphere's,
    /// and its seam is read where it is. `None` for any other face.
    fn of(body: &Brep, f: FaceId, seam: EdgeId, v: VertexId) -> Option<Self> {
        let face = body.face(f)?;
        let n = match face.surface() {
            Surface::Sphere(s) => return Some(Self::Axis(*s.frame())),
            Surface::Nurbs(n) => n,
            _ => return None,
        };
        let pole = body.edge(seam)?.ends().into_iter().find(|&w| w != v)?;
        let curved = |x: Edge<'_>| !matches!(x.shape(), EdgeShape::Collapsed);
        if body
            .vertex(pole)?
            .edges()
            .any(|x| x.id() != seam && curved(x))
        {
            return None;
        }
        // the period the net is proved to close with, smooth across its cut, as the seam's
        // move reads it (`scx_brep::seam`)
        let period = std::sync::Arc::clone(n)
            .with_smooth_periods()
            .period(ParamAxis::U)?;
        Some(Self::Param {
            start: n.domain().x_min(),
            period,
        })
    }

    /// The turn of vertex `w` from the seam of face `f`, in turns either way (`0..=0.5`).
    /// About the axis from the vertex's point; in `u` from the vertex's place on the face
    /// (a use of the face starting there). `None` where `w` is not on the face so.
    fn turn(&self, body: &Brep, f: FaceId, w: VertexId) -> Option<f64> {
        let t = match self {
            Self::Axis(frame) => {
                let p = body.vertex(w)?.point() - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                fmath::atan2(y, x) / core::f64::consts::TAU
            }
            Self::Param { start, period } => {
                let u = body
                    .face(f)?
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .find_map(|u| {
                        if u.start().id() != w {
                            return None;
                        }
                        let UseGeom::Pcurve { curve, interval } = u.geom() else {
                            return None;
                        };
                        let s = match u.sense() {
                            scx_num::frame::Sense::Forward => interval.min(),
                            scx_num::frame::Sense::Reversed => interval.max(),
                        };
                        Some(curve.point(s).x)
                    })?;
                (u - start) / period
            }
        }
        .rem_euclid(1.0);
        Some(t.min(1.0 - t))
    }
}

/// The pin's `seam_pieces::chain_end`: the far vertex of `e`, or else of `n` (two pieces of
/// the chain `edges` meeting at `at`), that no other chain edge ends at. `None` where the
/// chain runs on past both.
fn chain_end(
    body: &Brep,
    edges: &[EdgeId],
    e: EdgeId,
    n: EdgeId,
    at: VertexId,
) -> Option<VertexId> {
    for piece in [e, n] {
        let ends = body.edge(piece)?.ends();
        let far = if ends[0] == at { ends[1] } else { ends[0] };
        if far == at {
            continue;
        }
        let others = edges
            .iter()
            .filter(|&&x| x != piece)
            .filter_map(|&x| body.edge(x))
            .filter(|x| x.ends().contains(&far))
            .count();
        if others == 0 {
            return Some(far);
        }
    }
    None
}

/// The seam splits [`off_seam_splits`] joins, each read on the body as given.
fn seam_splits(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SeamSplit>, InsertError> {
    let owner = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    // joined, the pieces at each of the split's ends are one edge, which takes one ask (the
    // pin's `asked_at_one_size`)
    let one_ask = |body: &Brep, split: &SeamSplit| {
        split.ends.iter().all(|&w| {
            let mut at = body
                .vertex(w)
                .into_iter()
                .flat_map(|x| x.edges().map(Edge::id).collect::<Vec<_>>())
                .filter_map(owner);
            at.next().is_none_or(|k| at.all(|j| j == k))
        })
    };
    let mut splits: Vec<SeamSplit> = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let reach = a.size.scale().mm();
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for v in edge.ends() {
                // a split of the face an end of the chain ends on, beside it (#21939)
                for split in split_beside_end(body, (i, e, v), asks, reach, budget, stop)? {
                    if !splits.iter().any(|s| s.edge == split.edge) && one_ask(body, &split) {
                        splits.push(split);
                    }
                }
                let Some((n, split)) = across_seam_split(body, e, v)
                    .map_err(|cause| InsertError::Plan(PlanError::Trace { ask: i, cause }))?
                else {
                    continue;
                };
                if splits.iter().any(|s| s.edge == split.edge) {
                    continue;
                }
                // a piece not asked: the asked edge's curve runs on into it, split there by
                // the seam alone, and no blend ends in the middle of a smooth edge; an asked
                // piece: in the same ask (one size, one section), and one of the two no
                // longer than the blend reaches
                let join = match owner(n) {
                    None => true,
                    Some(j) if j == i => {
                        no_longer_than(edge.shape(), reach)
                            || body
                                .edge(n)
                                .is_some_and(|x| no_longer_than(x.shape(), reach))
                    }
                    Some(_) => false,
                };
                if join && one_ask(body, &split) {
                    splits.push(split);
                }
            }
        }
    }
    Ok(splits)
}

/// The pin's `seam_pieces::splits_beside` at an end of the chain, for a split of the face the
/// blend ends on (solidcraft#21939): where no other asked edge ends at `at`, each side edge S
/// at `at` (not asked, not closed) whose far end the blend reaches ([`reaches`]), and at S's
/// far end each seam split X ([`seam_split`]) between two faces of which one is S's face that
/// is not asked edge `e`'s: the face the blend's end runs on along, past S. A channel whose
/// seam lies 0.02 past where it leaves the face a socket's rim lies on is a sliver there, its
/// edge on the socket 0.025 long, and the rim's round runs on along the channel past it:
/// joined, the channel is one face again and S runs on to the next edge, so the round ends on
/// it. Where S runs on across such a split ([`across_seam_split`]), the same is asked of its
/// next piece at that piece's far end, at most [`SEAM_STEPS`](crate::chain::SEAM_STEPS)
/// pieces on (the pin's `SIDE_EDGE_CHAIN_STEPS`, #32757).
///
/// What the blend reaches is told from the distance, not from S's length (#32757,
/// solidcraft#32239): a side edge that leaves the chain at a slant is longer than its far end
/// is away.
///
/// The pin's other rules there are scx's by other routes: a split that narrows the face the
/// blend rolls on (at a corner of the chain, #20980, or running up to the chain, #26811) is
/// crossed by the rail as it is (`crate::handoff`, row `BL9o`). The pin also reads a sphere's
/// split here (its `sphere_seam_split`); [`seam_split`] reads cones and cylinders only, so a
/// sphere's split beside an end is left as it is. The pin's walk also passes the plain start
/// of a closed intersection curve on S (its `across_split_point`, #32757); scx's booleans
/// leave no vertex there, so S ends at a feature or a seam.
///
/// # Errors
///
/// Those of the tangent test at a split's vertex ([`across_seam_split`]) and of the foot on
/// `e`'s curve ([`reaches`]).
fn split_beside_end(
    body: &Brep,
    (ask, e, at): (usize, EdgeId, VertexId),
    asks: &[BlendAsk],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SeamSplit>, InsertError> {
    let asked = |x: EdgeId| asks.iter().any(|a| a.edges.contains(&x));
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let Some(vx) = body.vertex(at) else {
        return Ok(Vec::new());
    };
    let through: Vec<EdgeId> = vx.edges().map(Edge::id).collect();
    // a corner of the chain: the pin's other rule (scx: the rail handed across, BL9o)
    if through.iter().any(|&x| x != e && asked(x)) {
        return Ok(Vec::new());
    }
    let on_e = faces_of(e);
    let mut found = Vec::new();
    for first in through {
        if first == e {
            continue;
        }
        let (mut side, mut near) = (first, at);
        for _ in 0..crate::chain::SEAM_STEPS {
            let Some(s) = body.edge(side) else {
                break;
            };
            let [p, q] = s.ends();
            if asked(side) || p == q {
                break;
            }
            let far = if p == near { q } else { p };
            let on_side = faces_of(side);
            let Some(fv) = body.vertex(far) else {
                break;
            };
            let mut beside = Vec::new();
            for x in fv.edges().map(Edge::id) {
                if x == side || asked(x) {
                    continue;
                }
                let ends_on = faces_of(x)
                    .iter()
                    .any(|f| !on_e.contains(f) && on_side.contains(f));
                if !ends_on {
                    continue;
                }
                if let Some(split) = seam_split(body, x) {
                    beside.push(split);
                }
            }
            // perf: PF3897, PF4748: at each side edge at an end of the chain that ends on a seam
            // split of the face the blend ends on, one foot on the chain edge's curve and, where
            // that does not reach, one length enclosure of the side edge
            if beside.is_empty()
                || !reaches(body, (e, at), fv.point(), s.shape(), reach, budget, stop)?
            {
                break;
            }
            found.extend(beside);
            let Some((next, _)) = across_seam_split(body, side, far)
                .map_err(|cause| InsertError::Plan(PlanError::Trace { ask, cause }))?
            else {
                break;
            };
            (side, near) = (next, far);
        }
    }
    Ok(found)
}

/// The pin's `seam_pieces::reaches` (#32757, solidcraft#32239): whether a blend of asked edge
/// `e` that reaches `reach` from it reaches `v`, the far end of a side edge (of shape `side`)
/// at `e`'s end `at` or of a piece of it further on: `v` no farther than `reach` from `e`'s
/// curve (over the whole curve where it goes round, over the edge otherwise), or from the way
/// `e` runs on past `at` along its tangent there where its curve does not go round, as the
/// blend's rails run on; or the side edge proved no longer than `reach`. The pin takes the
/// foot by its sampled closest point; here it is the certified foot ([`Curve::invert_within`]).
///
/// # Errors
///
/// [`InsertError::Exhausted`] / [`InsertError::Stopped`] from the foot's search,
/// [`InsertError::Foot`] where `e`'s curve cannot be inverted.
fn reaches(
    body: &Brep,
    (e, at): (EdgeId, VertexId),
    v: Point3,
    side: &EdgeShape,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if let Some(edge) = body.edge(e)
        && let EdgeShape::Curve { curve, interval } = edge.shape()
    {
        let round = matches!(curve.domain(), ParamDomain::Periodic { .. });
        let within = if round { None } else { Some(interval) };
        let inv = match curve.invert_within(v, within, budget, stop) {
            Ok(inv) => inv,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(x) => return Err(InsertError::Foot(crate::Unread::Curve(x))),
        };
        let foot = if round {
            *inv.foot()
        } else {
            curve.foot_within(interval, v, inv)
        };
        if foot.distance <= reach {
            return Ok(true);
        }
        if !round && let (Some(t), Some(w)) = (crate::runout::leaving(body, e, at), body.vertex(at))
        {
            let d = v - w.point();
            let along = d.dot(t);
            if along <= 0.0 && (d - t * along).length() <= reach {
                return Ok(true);
            }
        }
    }
    Ok(no_longer_than(side, reach))
}

/// The pin's `seam_pieces::across_seam_split`: asked edge `e` continued across its end `at`
/// where a seam split ([`seam_split`]) cuts it. `at`'s only other edges are the split's edge
/// and N, `e` between one of the split's faces and a face P, N between the other and P, and
/// N [`runs_on`](crate::chain::runs_on) from `e` at `at`. N and the split; `None` otherwise,
/// and for a closed `e` or N.
///
/// # Errors
///
/// Those of the tangent test.
fn across_seam_split(
    body: &Brep,
    e: EdgeId,
    at: VertexId,
) -> Result<Option<(EdgeId, SeamSplit)>, crate::TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    if edge.ends()[0] == edge.ends()[1] {
        return Ok(None);
    }
    let Some(vx) = body.vertex(at) else {
        return Ok(None);
    };
    let at_edges: Vec<EdgeId> = vx.edges().map(Edge::id).collect();
    if at_edges.len() != 3 || !at_edges.contains(&e) {
        return Ok(None);
    }
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let on_e = faces_of(e);
    for &x in &at_edges {
        if x == e {
            continue;
        }
        let Some(&n) = at_edges.iter().find(|&&y| y != e && y != x) else {
            continue;
        };
        let Some(split) = seam_split(body, x) else {
            continue;
        };
        if body.edge(n).is_none_or(|g| g.ends()[0] == g.ends()[1]) {
            continue;
        }
        let [f, g] = split.faces;
        let on_n = faces_of(n);
        // the face beside `face` across an edge on `on`, neither of the split's faces
        let beside = |on: &[FaceId], face: FaceId| match *on {
            [p, q] if q == face && p != f && p != g => Some(p),
            [p, q] if p == face && q != f && q != g => Some(q),
            _ => None,
        };
        let across =
            |one, other| beside(&on_e, one).is_some_and(|p| beside(&on_n, other) == Some(p));
        if !(across(f, g) || across(g, f)) {
            continue;
        }
        if crate::chain::runs_on(body, e, n, at)? {
            return Ok(Some((n, split)));
        }
    }
    Ok(None)
}

/// [`Off`] for `asks` on `body` with each seam split an asked edge runs on across joined
/// (the pin's `chain_off_short_seam_pieces` over its splits, #23833, row `PF2226`): two faces
/// of one closed cylinder or cone that its seam splits apart, the split cutting an asked
/// edge where it runs on into the next piece ([`across_seam_split`]), and that next piece
/// either not asked (the asked edge is the whole edge, joined) or asked in the same ask with
/// one of the two no longer than the blend reaches. Joined
/// ([`scx_brep::seam::join_across_seam`]), the two faces are one face on the surface turned
/// into the widest gap they leave, and the pieces of each edge the split cut are one edge
/// again, as on scx's own body of the same part. Also a split of the face an end of the chain
/// ends on, beside that end ([`split_beside_end`], row `PF3897`). The asks name the joined
/// edges and faces.
/// `None` where no split is joined: the blend then runs on the body as given, the rail
/// handed across the split (`crate::handoff`, row `BL9o`).
///
/// A split whose join refuses is left as it is, as the pin leaves it (its join runs on a
/// copy, `Err(_) => continue`): the result then owes [`Owed::PinRetry`].
///
/// # Errors
///
/// Those of the tangent test at the split's vertex ([`across_seam_split`]);
/// [`InsertError::Finish`] where the joined draft does not finish.
pub(crate) fn off_seam_splits(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Off>, InsertError> {
    let mut budget = cx.budget();
    let splits = seam_splits(body, asks, &mut budget, cx.stop)?;
    if splits.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut faces: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for split in splits {
        if draft.edge(split.edge).is_none() || split.faces.iter().any(|&f| draft.face(f).is_none())
        {
            continue;
        }
        match join_across_seam(&mut draft, &split, cx.doc) {
            Ok(j) => {
                faces.insert(j.absorbed, j.survivor);
                for join in j.joins {
                    edges.insert(join.absorbed, join.survivor);
                }
            }
            // Retry, declared (RD84, PF2226; the pin's own: its join runs on a copy and a
            // refusal leaves the split, `Err(_) => continue`); the blend runs across the
            // split as it is
            Err(_) => cx.scratch.owe(Owed::PinRetry, None),
        }
    }
    if faces.is_empty() {
        return Ok(None);
    }
    let edge_now = |mut e: EdgeId| {
        while let Some(&s) = edges.get(&e) {
            e = s;
        }
        e
    };
    let face_now = |f: FaceId| faces.get(&f).copied().unwrap_or(f);
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|a| {
            let mut out: Vec<EdgeId> = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                let s = edge_now(e);
                if !out.contains(&s) {
                    out.push(s);
                }
            }
            BlendAsk {
                edges: out,
                size: match &a.size {
                    Size::Chamfer(c) => Size::Chamfer((*c).with_along(face_now)),
                    s => s.clone(),
                },
                section: a.section,
            }
        })
        .collect();
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    Ok(Some(Off {
        body,
        changes,
        asks,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, NotHonoured, PlainCx, Scratch, Settings};
    use scx_make::{block, cylinder};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn minus(a: &Brep, b: &Brep) -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
    }

    /// The post r 10, z 0 to 20, its seam at `seam` degrees.
    fn whole_post(seam: f64) -> Brep {
        let doc = Document::default();
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0));
        let post = cylinder(
            &frame.unwrap(),
            mm(10.0),
            mm(20.0),
            &mut PlainCx::new().cx(&doc),
        );
        post.unwrap().body
    }

    /// `post` less the cylinder r 10 along y through (10, *, 15) (case lab `post_cross_cut_seam`).
    fn cross_cut(post: &Brep) -> Brep {
        let doc = Document::default();
        let at = Frame::new(Point3::new(10.0, -15.0, 15.0), Vec3::Y, Vec3::X);
        let cut = cylinder(
            &at.unwrap(),
            mm(10.0),
            mm(30.0),
            &mut PlainCx::new().cx(&doc),
        );
        minus(post, &cut.unwrap().body)
    }

    /// `b` less four shallow slots in the post's wall near its foot, 90 degrees apart and 1 high or
    /// low in turn, so that every full-height ruling meets one and the seam has no gap to go to.
    fn slotted(mut b: Brep) -> Brep {
        let doc = Document::default();
        for (deg, z) in [(56.0_f64, 0.4), (146.0, 1.4), (236.0, 0.4), (326.0, 1.4)] {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            let out = Vec3::new(c, s, 0.0);
            // from the chord plane 7.01 from the axis, outward
            let from = Point3::new(0.0, 0.0, z) + out * 7.01 - Vec3::Z.cross(out) * 12.0;
            let at = Frame::new(from, Vec3::Z, out);
            let size = [mm(10.0), mm(24.0), mm(0.6)];
            let tool = block(&at.unwrap(), size, &mut PlainCx::new().cx(&doc));
            b = minus(&b, &tool.unwrap().body);
        }
        b
    }

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }
    }

    /// The slotted post with its seam at `seam` degrees, cut across, or its NURBS twin; the cut's four edges
    /// (the curve in three pieces and the line across the top) and the bare vertex the seam's short end
    /// left between two of them.
    fn ring(seam: f64, nets: bool) -> (Brep, Vec<EdgeId>, VertexId) {
        let b = cross_cut(&slotted(whole_post(seam)));
        // by the face they bound: a traced piece may stand off the cylinder by its accuracy
        let wall = |f: FaceId| {
            matches!(b.face(f).unwrap().surface(), Surface::Cylinder(c)
                if c.frame().z().as_vec().dot(Vec3::Y).abs() > 0.5)
        };
        let of_cut = |e: &Edge<'_>| e.uses().any(|u| wall(u.face().id()));
        let cut: Vec<EdgeId> = b.edges().filter(of_cut).map(Edge::id).collect();
        assert_eq!(cut.len(), 4, "{cut:?}");
        let mut bare: Vec<VertexId> = cut
            .iter()
            .flat_map(|&e| b.edge(e).unwrap().ends())
            .filter(|&v| b.vertex(v).unwrap().edges().count() == 2)
            .collect();
        bare.sort();
        bare.dedup();
        let &[bare] = &bare[..] else {
            panic!("one bare vertex: {bare:?}");
        };
        let b = if nets {
            scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
        } else {
            b
        };
        (b, cut, bare)
    }

    /// [`off_bare_vertices`] on `limit` units with `stop`, and what it spent.
    fn off(
        b: &Brep,
        asks: &[BlendAsk],
        limit: u64,
        stop: &Stop,
    ) -> (Result<Option<Whole>, InsertError>, u64) {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let mut budget = Budget::new(limit);
        let made = off_bare_vertices(b, asks, &BlendOptions::default(), &mut budget, &cx);
        (made, budget.used())
    }

    /// The post's seam at 83 degrees: the cut takes its middle, and the short end above goes and leaves
    /// a bare vertex on the cut's curve (row `PF7705`). The two pieces there are joined; the vertex the
    /// seam still ends at stays, and the seam with it. Pieces asked apart, one of them not asked, or
    /// both with no asked edge to turn into at a corner are left, and so are two edges of which one is
    /// exact.
    #[test]
    fn a_bare_vertex_goes_only_between_two_pieces_shown_to_be_one() {
        let (b, cut, bare) = ring(83.0, false);
        let off = |asks: &[BlendAsk]| off(&b, asks, u64::MAX, &Stop::new()).0.unwrap();
        let on = off(&[round(cut.clone(), 2.0)]).unwrap().off;
        assert_eq!(on.asks[0].edges.len(), 3);
        assert_eq!(on.body.edges().count(), b.edges().count() - 1);
        assert!(on.body.vertex(bare).is_none());
        let seams = |b: &Brep| {
            let own = |f: FaceId| (f, seam_ends(b, f));
            b.faces().map(|f| own(f.id())).collect::<Vec<_>>()
        };
        assert_eq!(seams(&on.body), seams(&b), "no seam is moved");

        let (at, rest): (Vec<EdgeId>, Vec<EdgeId>) = cut
            .iter()
            .partition(|&&e| b.edge(e).unwrap().ends().contains(&bare));
        assert!(one_curve(&b, at[0], at[1], bare) && one_curve(&b, at[1], at[0], bare));
        let apart = [vec![at[0]], [&[at[1]], &rest[..]].concat()];
        assert!(off(&apart.map(|e| round(e, 2.0))).is_none());
        assert!(off(&[round(vec![at[0]], 2.0)]).is_none());
        assert!(off(&[round(at.clone(), 2.0)]).is_none(), "open ends");
        let line = |e: &&EdgeId| b.edge(**e).unwrap().accuracy().is_none();
        let line = *rest.iter().find(line).unwrap();
        let corner = b.edge(line).unwrap().start().id();
        assert!(!one_curve(&b, line, at[0], corner));
    }

    /// Whichever seam the ring's post has, the two pieces are one: at 85 and 88 degrees their ends on the
    /// post's wall are a last bit apart where its parameter is zero.
    #[test]
    fn a_last_bit_at_the_seam_is_no_second_place() {
        for seam in [85.0, 88.0, 272.0, 276.0] {
            for nets in [false, true] {
                let (b, cut, _) = ring(seam, nets);
                let made = off(&b, &[round(cut, 2.0)], u64::MAX, &Stop::new());
                assert!(made.0.unwrap().is_some(), "seam {seam}, nets {nets}");
            }
        }
    }

    /// On the ring's NURBS twin the join fits pcurves. What that spends is the caller's; a budget that
    /// ends inside it, or a stop, is the answer and not a join left out.
    #[test]
    fn a_join_cut_short_is_said_and_its_work_counted() {
        let (b, cut, _) = ring(83.0, true);
        let asks = [round(cut, 2.0)];
        let (made, spent) = off(&b, &asks, u64::MAX, &Stop::new());
        assert!(made.unwrap().is_some());
        assert!(spent > 1, "{spent}");
        for limit in [1, spent / 2, spent - 1] {
            let (short, used) = off(&b, &asks, limit, &Stop::new());
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{limit} of {spent}, used {used}: {:?}",
                short.map(|w| w.is_some())
            );
        }
        assert!(off(&b, &asks, spent, &Stop::new()).0.unwrap().is_some());
        let stop = Stop::new();
        stop.set();
        let stopped = off(&b, &asks, u64::MAX, &stop).0;
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }

    /// The graph of `f(u) - v^4` over the square of half side 1, `f` of the control heights `z` on each
    /// side of a knot at `u = 0` the graph may turn at.
    fn graph(z: [f64; 5]) -> Surface {
        let ends = [-1.0, -0.5, 0.0, 0.5, 1.0];
        let quartic = [1.0, -1.0, 1.0, -1.0, 1.0];
        let mut net = Vec::new();
        for (x, z) in ends.into_iter().zip(z) {
            for (y, q) in ends.into_iter().zip(quartic) {
                net.push([x, y, z - q]);
            }
        }
        let u = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let v = [[-1.0; 5], [1.0; 5]].concat();
        let v = KnotVector::new(4, v);
        let net = Net::new(5, 5, net).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(u.unwrap(), v.unwrap(), net, None).unwrap(),
        ))
    }

    /// The plane z = 0 and the graph of `u^2 - v^4` for `u <= 0`, `u - v^4` for `u >= 0`: `u = -v^2` and
    /// `u = v^4` both lie on the two and run on into each other at the origin, but more than one curve
    /// passes there. Read above the knot alone the two cross at 45 degrees. With `u - v^4` on both sides
    /// they do cross in one curve. The same whichever piece comes first.
    #[test]
    fn faces_that_turn_at_a_knot_show_no_one_curve() {
        let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let flat = Surface::Plane(scx_surface::Plane::new(flat));
        let (at, beside) = (Point2::new(0.0, 0.0), Point2::new(0.0, 0.5));
        for (heights, one) in [
            ([1.0, 0.0, 0.0, 0.5, 1.0], false),
            ([-1.0, -0.5, 0.0, 0.5, 1.0], true),
        ] {
            let bent = graph(heights);
            for swap in [false, true] {
                let two = if swap { [&bent, &flat] } else { [&flat, &bent] };
                assert_eq!(cross_once(two.map(|s| (s, [at, at])), 1e-6), one);
                for places in [[at, beside], [beside, at]] {
                    assert!(!cross_once(two.map(|s| (s, places)), 1e-6), "two places");
                }
            }
        }
    }

    /// The plane z = 0 and a net of degree one along u that crosses it in two parallel lines a hair apart,
    /// at the same 45 degrees, and stands 0.0625 over it halfway: read at both lines all the normals of
    /// each face agree, and they are two curves. So too with the knots of both drawn together until the
    /// two lines are four roundings of their parameter apart. One line read twice is one, and so is one
    /// read a whole turn apart on a closed face, by rounding or not, but not one read 300 roundings off.
    #[test]
    fn two_crossings_a_hair_apart_are_no_one_curve() {
        let gap = 1e-7;
        // `d` and the knots at `at(u)`: as they come, and drawn together to four roundings about 1
        let wide = (5e-6, (|u| u) as fn(f64) -> f64);
        let close = (
            fmath::powi(2.0, -18),
            (|u| 1.0 + 4.0 * f64::EPSILON * u) as fn(f64) -> f64,
        );
        for (d, at) in [wide, close] {
            // the end spans run on straight past the two crossings, at u = 0 and 1
            let rise = [
                (-0.25, -d / 4.0),
                (0.0, 0.0),
                (0.25, d / 4.0),
                (0.5, 1.0 / 16.0),
                (0.75, -d / 4.0),
                (1.0, 0.0),
                (1.25, d / 4.0),
            ];
            let mut knots = vec![at(rise[0].0)];
            knots.extend(rise.map(|r| at(r.0)));
            knots.push(at(1.25));
            // the net, and the plane under it with the same parameters
            let net = |up: f64| {
                let rows = rise.map(|(u, h)| [-1.0, 1.0].map(|v| [d * u, v, up * h]));
                let net = NurbsSurface::new(
                    KnotVector::new(1, knots.clone()).unwrap(),
                    KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
                    Net::new(7, 2, rows.concat()).unwrap(),
                    None,
                );
                Surface::Nurbs(Arc::new(net.unwrap()))
            };
            let (risen, under) = (net(1.0), net(0.0));
            let crossed = |a: f64, b: f64| {
                let ends = [a, b].map(|u| Point2::new(at(u), 0.0));
                let one = cross_once([(&risen, ends), (&under, ends)], gap);
                assert_eq!(one, cross_once([(&under, ends), (&risen, ends)], gap));
                one
            };
            assert!(!crossed(0.0, 1.0) && !crossed(1.0, 0.0), "{d:e}");
            if d == wide.0 {
                assert!(crossed(0.0, 0.0) && crossed(1.0, 1.0));
                continue;
            }
            // near enough for `one_place`, and refused by what lies between
            let ends = [at(0.0), at(1.0)].map(|u| Point2::new(u, 0.0));
            assert!(one_place(&risen, ends[0], ends[1]) && one_place(&under, ends[0], ends[1]));
            assert!(!one_branch([(&risen, ends), (&under, ends)], gap));
        }

        // a post's wall and its top at height 3, a turn apart on the wall, whose u is a length
        let axis = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let wall = Surface::Cylinder(
            scx_surface::Cylinder::new(axis, mm(10.0), scx_num::frame::Sense::Forward).unwrap(),
        );
        let turn = wall.domain().u.period().unwrap();
        let top = Frame::new(Point3::new(0.0, 0.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let top = Surface::Plane(scx_surface::Plane::new(top));
        let (s, c) = fmath::sin_cos(0.03);
        let on_top = Point2::new(10.0 * c, 10.0 * s);
        let step = gamma(7) * turn;
        for (u, one) in [
            (0.3, true),
            (0.3 + turn, true),
            (0.3 + 300.0 * step, false),
            (0.3 + 300.0 * step + turn, false),
        ] {
            let on_wall = [Point2::new(0.3, 3.0), Point2::new(u, 3.0)];
            assert_eq!(
                cross_once([(&wall, on_wall), (&top, [on_top; 2])], gap),
                one
            );
        }
        // by the seam the rounding is the period's, not that of a parameter near zero
        let on_top = [Point2::new(10.0, 0.0); 2];
        for (u, one) in [
            (-f64::EPSILON, true),
            (turn - 2.0 * f64::EPSILON * turn, true),
            (300.0 * step, false),
            (turn - 300.0 * step, false),
        ] {
            let on_wall = [Point2::new(0.0, 3.0), Point2::new(u, 3.0)];
            assert_eq!(
                cross_once([(&wall, on_wall), (&top, on_top)], gap),
                one,
                "{u:e}"
            );
        }
        // along the wall's axis and on the top nothing wraps: no such allowance
        let off = [Point2::new(10.0, 0.0), Point2::new(10.0, step)];
        assert!(!cross_once(
            [(&wall, [Point2::new(0.0, 3.0); 2]), (&top, off)],
            gap
        ));
    }

    /// Two nets of degree one along u with a period of 1, extruded along y. The first is closed but for
    /// `2 d`, 7.6e-6, within what a recorded period allows, and crosses the second, which is closed to
    /// the bit, on either side of its cut, in two parallel lines `2 d` apart: no partial holds the jump
    /// between them, and they are two curves, read beside the cut or on it. With the first closed to the
    /// bit too it is one line.
    #[test]
    fn a_period_whose_ends_are_apart_shows_no_one_curve() {
        let (delta, size) = (f64::EPSILON, fmath::powi(2.0, 34));
        let (d, w) = (size * delta, fmath::powi(2.0, -32));
        let net = |rows: [[f64; 2]; 5]| {
            let rows = rows.map(|[x, z]| [-1.0, 1.0].map(|v| [x, 10000.0 + v, z]));
            let net = NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, w, 0.5, 1.0 - w, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, rows.concat()).unwrap(),
                None,
            );
            Surface::Nurbs(Arc::new(net.unwrap().with_period(ParamAxis::U).unwrap()))
        };
        let slanted = |d: f64| {
            net([
                [0.0, -d],
                [4.0, 4.0 - d],
                [0.0, 10.0],
                [-4.0, d - 4.0],
                [0.0, d],
            ])
        };
        let flat = net([
            [0.0, 0.0],
            [4.0, 0.0],
            [0.0, -10.0],
            [-4.0, 0.0],
            [0.0, 0.0],
        ]);
        let gap = 2e-5;
        for (apart, one) in [(d, false), (0.0, true)] {
            let slanted = slanted(apart);
            for (a, b) in [(delta, 1.0 - delta), (0.0, 1.0), (1.0, 0.0), (0.0, 0.0)] {
                for ends in [[a, b], [b, a]].map(|e| e.map(|u| Point2::new(u, 0.0))) {
                    for on in [[&slanted, &flat], [&flat, &slanted]] {
                        let on = on.map(|s| (s, ends));
                        assert_eq!(one_branch(on, gap), one, "{apart:e}: {a} {b}");
                        assert_eq!(cross_once(on, gap), one, "{apart:e}: {a} {b}");
                    }
                }
            }
            // away from the cut nothing jumps
            let mid = [Point2::new(w / 2.0, 0.0); 2];
            assert!(one_branch([(&flat, mid), (&slanted, mid)], 1e-9));
        }
    }

    /// The work of a join is in the blend's report and in what a caller metering its own budget
    /// ([`Cx::metered`]) counts, once in each: the blend of the ring's NURBS twin comes to that of the
    /// twin joined before, and the join.
    #[test]
    fn a_caller_s_own_budget_counts_a_join_s_work_once() {
        let (b, cut, _) = ring(83.0, true);
        let asks = [round(cut, 2.0)];
        let (whole, spent) = off(&b, &asks, u64::MAX, &Stop::new());
        let whole = whole.unwrap().unwrap().off;
        assert!(spent > 1, "{spent}");
        let blend = |b: &Brep, asks: &[BlendAsk]| {
            let doc = Document::default();
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let (stop, mut outer) = (Stop::new(), Budget::new(u64::MAX));
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = cx.metered(&mut outer, |cx| {
                crate::insert::blend_clean(
                    b,
                    asks,
                    &BlendOptions::default(),
                    crate::plan::Earlier::default(),
                    cx,
                )
            });
            let work = made.unwrap().done.report.work;
            (work, outer.used(), scratch.unreported())
        };
        let (apart, joined) = (blend(&b, &asks), blend(&whole.body, &whole.asks));
        let sum = (joined.0 + spent, joined.1 + spent, joined.2);
        assert_eq!(apart, sum);
    }

    /// What was spent before a blend ([`crate::insert::after_spending`]), a join made or none: where the
    /// blend builds it is in the report and in the enclosing meter once, and where it fails in the
    /// unreported work only.
    #[test]
    fn work_spent_before_a_blend_is_counted_once() {
        let doc = Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [mm(10.0); 3];
        let b = block(&frame, size, &mut PlainCx::new().cx(&doc));
        let b = b.unwrap().body;
        let edge = b.edges().next().unwrap().id();
        let asks = [round(vec![edge], 1.0)];
        let run = |spent: u64, builds: bool| {
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let (stop, mut outer) = (Stop::new(), Budget::new(u64::MAX));
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = cx.metered(&mut outer, |cx| {
                crate::insert::after_spending(spent, cx, |cx| {
                    let opts = BlendOptions::default();
                    let made = crate::insert::blend_whole(
                        &b,
                        &asks,
                        &opts,
                        crate::plan::Earlier::default(),
                        cx,
                    );
                    if builds {
                        made
                    } else {
                        Err(InsertError::Stopped)
                    }
                })
            });
            let work = made.ok().map(|m| m.done.report.work);
            (work, outer.used(), scratch.unreported())
        };
        let (free, paid) = (run(0, true), run(7, true));
        assert!(free.0.is_some());
        assert_eq!(paid, (free.0.map(|w| w + 7), free.1 + 7, free.2));
        let (free, paid) = (run(0, false), run(7, false));
        assert_eq!(paid, (None, free.1, free.2 + 7));
    }

    /// A pick the blend of the joined body names is named for each asked edge that is part of it; one
    /// the join does not touch, and what is said of the result's own edges, stay as they were.
    #[test]
    fn a_joined_pick_not_honoured_is_said_of_each_piece() {
        let (b, cut, bare) = ring(83.0, false);
        let made = off(&b, &[round(cut.clone(), 2.0)], u64::MAX, &Stop::new());
        let whole = made.0.unwrap().unwrap();
        let at = |e: &&EdgeId| b.edge(**e).unwrap().ends().contains(&bare);
        let pieces: Vec<EdgeId> = cut.iter().filter(at).copied().collect();
        let other = *cut.iter().find(|e| !pieces.contains(e)).unwrap();
        let said = |e: EdgeId| Warning {
            entity: Entity::Edge(e),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::TakenByRound { by: None },
            },
        };
        let kept = *pieces.iter().min().unwrap();
        let mut warnings = vec![said(other), said(kept)];
        whole.name_pieces(&mut warnings);
        let mut want = vec![said(other), said(pieces[0]), said(pieces[1])];
        want.sort();
        assert_eq!(warnings, want);
    }

    /// Review 1381X: the look for short pieces, before a blend, is paid from the blend's one budget and
    /// hears a stop, also where it finds nothing to turn: here the seam cuts the arc of a slot's floor 0.08
    /// beside its corner, and stays.
    #[test]
    fn the_look_for_short_pieces_and_the_blend_share_one_budget() {
        let doc = Document::default();
        let at = Frame::new(Point3::new(0.0, -3.0, 14.0), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(40.0), mm(6.0), mm(20.0)];
        let slot = block(&at, size, &mut PlainCx::new().cx(&doc)).unwrap().body;
        let b = minus(&whole_post(17.0), &slot);
        // the floor's arc in two pieces, and the uprights at its ends
        let mouth: Vec<EdgeId> = (b.edges())
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let p = curve.point(interval.mid());
                let wall = (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-6 && p.x > 0.0;
                wall && p.z > 14.0 - 1e-6 && p.z < 20.0 - 1e-6 && p.y.abs() < 3.0 + 1e-6
            })
            .map(Edge::id)
            .collect();
        assert_eq!(mouth.len(), 4);
        let asks = [round(mouth.clone(), 1.0)];

        let look = |limit: u64, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new(), Scratch::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let found = short_piece_faces(&b, &asks, &mut budget, &cx);
            (found, budget.used())
        };
        let (found, spent) = look(u64::MAX, &Stop::new());
        assert!(found.unwrap().is_empty());
        assert!(spent > 0);
        assert!(look(spent, &Stop::new()).0.is_ok());
        let short = look(spent - 1, &Stop::new()).0;
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");

        // a stop that comes after the edges are listed
        let piece = (mouth.iter().map(|&e| b.edge(e).unwrap()))
            .find(|e| no_longer_than(e.shape(), 1.0))
            .unwrap();
        let v = (piece.ends().into_iter())
            .find(|&v| (b.vertex(v).unwrap().point().y - 3.0).abs() > 1e-3)
            .unwrap();
        let asked: BTreeSet<EdgeId> = mouth.iter().copied().collect();
        let taken = |stop: &Stop| {
            let mut budget = Budget::unlimited();
            taken_back(&b, &asked, (&piece, v), 1.0, &mut budget, stop)
        };
        let stop = Stop::new();
        assert!(!taken(&stop).unwrap());
        stop.set();
        assert!(matches!(taken(&stop), Err(InsertError::Stopped)));

        // the blend's work is the look's and the build's, and what the look leaves is all it has
        let opts = BlendOptions::default();
        let blend = |whole: bool, limit: Option<u64>| {
            let (mut settings, mut scratch) = (Settings::new(), Scratch::new());
            if let Some(limit) = limit {
                settings.budget = limit;
            }
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let earlier = crate::plan::Earlier::default();
            let made = if whole {
                crate::insert::blend_whole(&b, &asks, &opts, earlier, &mut cx)
            } else {
                crate::insert::blend_supported(&b, &asks, &opts, earlier, &mut cx)
            };
            (made.map(|m| m.done.report.work), scratch.unreported())
        };
        let [whole, build] = [true, false].map(|w| blend(w, None).0.unwrap());
        assert_eq!(whole, build + spent);
        for limit in [spent - 1, spent] {
            let (made, unreported) = blend(true, Some(limit));
            assert!(made.is_err());
            assert!(unreported >= limit, "{unreported} of {limit}");
        }
    }
}
