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
//! is, its rail handed across the split edge (`crate::handoff`, row `BL9o`).
//!
//! **A seam that ends where an asked edge ends** (row `PF915`, [`off_crowded_ends`]). The
//! vertex then has one edge more than the solid needs there, and the blend's end would be
//! refused as crowded or as running out. Which ends are turned is decided before the blend
//! ([`seam_end_to_turn`]): a seam on no face of the asked edge (face identity), a seam that runs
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

use std::collections::BTreeMap;

use scx_bodyq::PointClass;
use scx_brep::op::Cx;
use scx_brep::seam::{
    Hull, Region, SeamRoom, SeamSplit, Turned, join_across_seam, seam_frame, seam_room,
    seam_room_beside, seam_split, turn_back, turn_seam, turn_seam_through,
};
use scx_brep::{Brep, Changes, Draft, Edge, EdgeId, EdgeJoin, EdgeShape, Entity, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::Owed;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::PlanError;
use crate::Size;
use crate::corner::BlendOptions;
use crate::insert::InsertError;
use crate::plan::BlendAsk;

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
        let Ok(room) = seam_room(body, f, &Region::Loops) else {
            continue;
        };
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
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
///   the solid needs there, and that end is refused as crowded with it in place. Face identity
///   only;
/// - the seam is on a face of the edge and runs on from the edge at the vertex (within
///   `PARALLEL_ANGLE_RAD`, [`crate::runout`]'s `runs_on`): the round's end has no end face's
///   edge on that support for the seam to run on from, the pin's seam side (#2843), and is
///   refused as running out with it in place (a fin's root round whose side lies in a tube's
///   seam plane, #19505);
/// - the seam is on the edge's face `C`, a cylinder, and the round has no whole section at the
///   vertex (the pin's `rollover::section_is_whole`, #19505): the ask is a ball of constant
///   radius `r`, the edge's other face `E` is a plane square to `C`'s axis (within
///   `PARALLEL_ANGLE_RAD`), and the round's contact on `E`, `r` from the vertex along `C`'s
///   outward normal, is on `E`'s boundary: [`classify_point`](scx_bodyq::classify_point) puts it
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

/// Whether the round `ask` of the edge with faces `own`, at its end `v` where cylinder `c`'s
/// seam ends, has a whole section there ([`seam_end_to_turn`]). Anything but a constant ball
/// between a cylinder and a plane square to its axis is whole: the pin asks no more.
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
    let (Some(cf), Some(ef), Some(at)) = (body.face(c), body.face(e), body.vertex(v)) else {
        return Ok(true);
    };
    let (Surface::Cylinder(cyl), Surface::Plane(plane)) = (cf.surface(), ef.surface()) else {
        return Ok(true);
    };
    let axis = Vec3::from(cyl.frame().z());
    let normal = Vec3::from(plane.frame().z());
    if axis.dot(normal).abs() < fmath::cos(PARALLEL_ANGLE_RAD) {
        return Ok(true);
    }
    let p = at.point();
    let class = scx_bodyq::face_uv(body, c, p, budget, cx.stop).and_then(|foot| {
        let Some(out) = scx_bodyq::outward_normal(body, c, foot.uv)? else {
            return Ok(None);
        };
        scx_bodyq::classify_point(body, p + out * r.mm(), budget, cx.stop).map(Some)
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
        PointClass::On(Entity::Edge(x)) => on_e(x),
        PointClass::On(Entity::Vertex(w)) => body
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
        if v != vertex && body.vertex(v).is_some_and(|v| v.edges().count() > 3) {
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
        let Some(band) = band(body, f, asks) else {
            continue;
        };
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room_beside(body, f, &band) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        if let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) {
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
    let zone = body.resolution().zone().mm();
    let ends: Vec<VertexId> = asks
        .iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    let mut budget = cx.budget();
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
                        near = (q - p).length() <= reach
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
                            )?;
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
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &Region::Features) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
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
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let inv = match curve.invert_within(q, Some(interval), budget, cx.stop) {
        Ok(inv) => inv,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => return Err(InsertError::Stopped),
        Err(e) => return Err(InsertError::Foot(crate::Unread::Curve(e))),
    };
    Ok(curve.foot_within(interval, q, inv).distance <= reach)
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
/// neither is short after. The pin moves the seam into the widest gap the chain leaves on
/// the face instead (for #19691 the notch, the seam then ending on the notch's floor and
/// the two pieces joined), which a closed B-spline's turn does not carry (its seam ends on
/// the rims it ended on); the point set and the blend are the same. The seam stays turned,
/// as the pin leaves it. `None` where no piece is short, no seam has room to go, a join
/// would change what is asked or take an edge a setback of `opts` names, or the draft does
/// not finish: the blend then runs on the body as given.
pub(crate) fn off_short_pieces(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<Off> {
    let faces = short_piece_faces(body, asks);
    if faces.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    let mut asks = asks.to_vec();
    let mut turned = false;
    for f in faces {
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &Region::Features) else {
            continue;
        };
        // a refused turn leaves the draft as it was
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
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
        return None;
    }
    mapped(draft, &joins, &asks, cx)
}

/// The faces whose own seam cuts off a short piece of the chain ([`off_short_pieces`]), in
/// order.
fn short_piece_faces(body: &Brep, asks: &[BlendAsk]) -> Vec<FaceId> {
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
                if alike
                    && one_rim
                    && !faces.contains(&f)
                    && (no_longer_than(edge.shape(), reach) || no_longer_than(next.shape(), reach))
                {
                    faces.push(f);
                }
            }
        }
    }
    faces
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

/// The turns a single open round takes before it is blended (pin #24782,
/// `chain_seams::seam_turns_for_open_round`): an End can carry the round's contact past the
/// boundary that meets its end, so each cylinder beside the round whose seam meets neither
/// the round's edge nor its ends has its seam turned into the widest gap the round's edge
/// leaves on it ([`Region::Band`] of that edge), unless the seam already lies in that gap's
/// middle ([`SeamRoom::Clear`]). The asks are those given: the turn joins nothing on the
/// chain. `None` for anything but one ask of one open edge, a circle section of a constant
/// radius and no setback, where no face is turned, or where the draft does not finish.
///
/// The pin's other conditions: no overflow stop (its `overflow` is set only on a pass of
/// more than one asked edge, or on a probe of one edge's overflow, which scx reads from the
/// plan and never blends), and no Roll-over step (not called on the Roll-over's second pass,
/// [`crate::insert::Entry::ConcaveChain`]; its `Classify` step marks only a pass of more than
/// one edge).
pub(crate) fn off_open_round(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<(Off, Vec<Turned>)> {
    let [ask] = asks else { return None };
    let [e] = ask.edges[..] else { return None };
    if ask.section != Section::Circle
        || !matches!(ask.size, Size::Radius(_))
        || !opts.setbacks.is_empty()
    {
        return None;
    }
    let edge = body.edge(e)?;
    let ends = edge.ends();
    if ends[0] == ends[1] {
        return None;
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for fin in edge.fins() {
        if !faces.contains(&fin.face) {
            faces.push(fin.face);
        }
    }
    let mut draft: Option<Draft> = None;
    let mut turned: Vec<Turned> = Vec::new();
    for f in faces {
        let face = body.face(f)?;
        if !matches!(face.surface(), Surface::Cylinder(_)) {
            continue;
        }
        let (mut seamed, mut seam_meets) = (false, false);
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let Some(x) = body.edge(u.edge) else { continue };
            if !x.fins().all(|fin| fin.face == f) {
                continue;
            }
            seamed = true;
            seam_meets |= u.edge == e || x.ends().iter().any(|v| ends.contains(v));
        }
        if !seamed || seam_meets {
            continue;
        }
        let band = Region::Band {
            edges: vec![e],
            margin: Length::ZERO,
        };
        let Ok(room @ SeamRoom::Turn { .. }) = seam_room(body, f, &band) else {
            continue;
        };
        let d = draft.get_or_insert_with(|| body.edit());
        // a refused turn leaves the draft as it was
        if let Ok(t) = turn_seam(d, f, &room, cx.doc) {
            turned.push(t);
        }
    }
    if turned.is_empty() {
        return None;
    }
    let (body, changes) = draft?.finish(cx.doc).ok()?;
    Some((
        Off {
            body,
            changes,
            asks: asks.to_vec(),
        },
        turned,
    ))
}

/// The seams `turned` ([`off_open_round`]) put back on the blended `body`, as the pin's
/// `chain_seams::seams_back` puts them back: each where [`turn_back`] finds it as the turn
/// left it (the blend moved none of its edges or vertices, and the input seam crosses no edge
/// of the face now), or, on a cylinder, across the holes its input ruling crosses now (the
/// cut's window, the round's rail on it), cut there as the pin's `turn_seam` back cuts it. A
/// seam whose rim the round's End took a piece of stays turned, as #24554's does: the pin
/// carries it back across the round's rail, which scx's turn does not.
/// `None` where none is put back, or the draft does not finish.
pub(crate) fn seams_back(body: &Brep, turned: &[Turned], cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let back = turn_back(&mut draft, turned, cx.doc).ok()?;
    if back.back.is_empty() {
        return None;
    }
    draft.finish(cx.doc).ok()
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

/// The hull on `face`'s [`seam_frame`] of the band of `asks` ([`off_crowded_ends`]).
fn band(body: &Brep, face: FaceId, asks: &[BlendAsk]) -> Option<Hull> {
    let f = body.face(face)?;
    let frame = seam_frame(f.surface(), face).ok()?;
    let uses = || f.record().loops.iter().flat_map(|l| &l.uses);
    let corners: Vec<VertexId> = uses()
        .filter_map(|u| body.edge(u.edge))
        .flat_map(Edge::ends)
        .collect();
    let zone = body.resolution().zone().mm();
    let mut hull = Hull::new();
    for a in asks {
        let reach = zone + a.size.scale().mm();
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
/// (its vertices of one asked edge, or of two where the cylinders touch: both halves asked
/// together) are two, and the cylinders touch at both (their radials at the vertex within
/// [`TOUCH_SINE`] of one line), as two tubes do where the mitre's ellipse turns over. The pin
/// reads a closed run (both halves) as no half; scx cuts it at the two touching vertices, so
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
/// `None` where neither applies, a turn is refused, a join would change what is asked, or the
/// draft does not finish: the blend then runs on the body as given.
pub(crate) fn off_mitre_tips(body: &Brep, asks: &[BlendAsk], cx: &Cx<'_>) -> Option<Off> {
    let first = asks.first()?;
    if asks
        .iter()
        .any(|a| a.size != first.size || a.section != first.section)
    {
        return None;
    }
    let edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let plan = tip_turns(body, &edges).or_else(|| across_seams_plan(body, &edges))?;
    let mut draft = body.edit();
    let mut joins: Vec<EdgeJoin> = Vec::new();
    for (face, keep) in &plan.turns {
        let left = seam_ends(body, *face)
            .into_iter()
            .find(|v| plan.on_chain.contains(v));
        let join = !left.is_some_and(|v| keep.contains(&v));
        let Ok(t) = turn_seam_through(&mut draft, *face, plan.target, join, cx.doc) else {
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
    mapped(draft, &joins, asks, cx)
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
    let ends: Vec<VertexId> = count
        .iter()
        .filter(|&&(v, n)| n == 1 || touch(v))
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
fn seam_splits(body: &Brep, asks: &[BlendAsk]) -> Result<Vec<SeamSplit>, InsertError> {
    let owner = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    let mut splits: Vec<SeamSplit> = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let reach = a.size.scale().mm();
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for v in edge.ends() {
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
                // joined, the pieces at each of the split's ends are one edge, which takes
                // one ask
                let one_ask = split.ends.iter().all(|&w| {
                    let mut at = body
                        .vertex(w)
                        .into_iter()
                        .flat_map(|x| x.edges().map(Edge::id).collect::<Vec<_>>())
                        .filter_map(owner);
                    at.next().is_none_or(|k| at.all(|j| j == k))
                });
                if join && one_ask {
                    splits.push(split);
                }
            }
        }
    }
    Ok(splits)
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
/// again, as on scx's own body of the same part. The asks name the joined edges and faces.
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
    let splits = seam_splits(body, asks)?;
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
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    Ok(Some(Off {
        body,
        changes,
        asks,
    }))
}
