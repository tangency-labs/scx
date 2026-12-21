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
use scx_brep::{
    Brep, Changes, Draft, Edge, EdgeId, EdgeJoin, EdgeShape, Entity, FaceId, Origin, VertexId,
};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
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

/// The turns an open round takes before it is blended (pin #24782,
/// `chain_seams::seam_turns_for_open_round`): an End can carry the round's contact past the
/// boundary that meets its end, so each cylinder beside the round whose seam meets neither
/// the round's edges nor their ends has its seam turned into the widest gap the round's
/// edges leave on it ([`Region::Band`] of the asked edges on it), unless the seam already
/// lies in that gap's middle ([`SeamRoom::Clear`]). The asks are those given: the turn joins
/// nothing on the chain. The round is `open`'s ([`open_round`]: asks of open edges, each a
/// circle section of one constant radius common to all, with no setback, and, for more than
/// one edge, one chain, [`one_chain`]: connected, unbranched, an open path or a closed cycle,
/// in any order and grouping of the asks); anything else (two radii, two pieces, a branch)
/// takes the blend's own route with its split and crowded-end checks. `None` where no face
/// is turned, or where the draft does not finish. The blend's caller puts each seam back
/// after only where [`seams_back`] finds its face's edges as the turn left them, and refuses
/// the round's trim where it does not clear one of these seams, turned or not ([`seams_clear`]).
///
/// **A chain of more than one edge** (row `PF6107`, case lab `post_cross_cut_seam`, the
/// post's seam a few degrees past where the cut's curved edge turns back). The pin builds
/// this turn set (its `chain_seam_turns` with the chain's end boundaries let in) for a
/// single open round only; for a longer chain it turns only cylinders none of whose other
/// edges meet the chain, and only after a pass that failed across the seam, so a post whose
/// top rim meets the chain keeps its seam in the band and is refused (docs/12
/// `seam-in-band-of-chain-status`). The seam meets no asked edge there, nothing splits the
/// rails at it, and a rail run across its edge with no vertex left the wall's loops
/// crossing. The post's chain is a closed cycle: the cut's curve on the wall and its line
/// across the top share both ends on the top rim. A seam is no feature: scx takes the open
/// round's turn set for one such chain too,
/// decided from the body before the blend, so the round runs on unsplit with the seam out
/// of its band wherever the seam was given. On a chain the seam goes to the middle of the
/// widest gap clear of both the chain's edges (widened by the radius) and the face's other
/// loops ([`seam_room_beside`], [`centred`]), not only into its middle third: the rail runs
/// far past the edges' hull where an edge turns back along the cylinder, and a turn into
/// another loop of the wall (a pocket in the gap's middle) is refused.
///
/// The pin's other conditions: no overflow stop (its `overflow` is set only on a pass of
/// more than one asked edge, or on a probe of one edge's overflow, which scx reads from the
/// plan and never blends), and no Roll-over step (not called on the Roll-over's second pass,
/// [`crate::insert::Entry::ConcaveChain`]; its `Classify` step marks only a pass of more than
/// one edge).
pub(crate) fn off_open_round(
    body: &Brep,
    open: &OpenRound,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Option<(Off, Vec<Turned>)> {
    let mut draft: Option<Draft> = None;
    let mut turned: Vec<Turned> = Vec::new();
    for &f in &open.faces {
        let room = if open.chain {
            // a chain's rail may reach far past its edges' hull: the seam goes to the middle
            // of the widest gap clear of the face's other loops as well (row PF6107)
            let Some(band) = band(body, f, asks) else {
                continue;
            };
            seam_room_beside(body, f, &band).ok().and_then(centred)
        } else {
            let band = Region::Band {
                edges: on_face(body, f, &open.asked),
                margin: Length::ZERO,
            };
            match seam_room(body, f, &band) {
                Ok(room @ SeamRoom::Turn { .. }) => Some(room),
                _ => None,
            }
        };
        let Some(room) = room else { continue };
        let d = draft.get_or_insert_with(|| body.edit());
        // a refused turn leaves the draft as it was, and the seam where it is: the blend's
        // trim is taken only where it clears it ([`seams_clear`])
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

/// The asked edges among `asked` that bound `face`.
fn on_face(body: &Brep, face: FaceId, asked: &[EdgeId]) -> Vec<EdgeId> {
    asked
        .iter()
        .copied()
        .filter(|&e| {
            body.edge(e)
                .is_some_and(|x| x.fins().any(|fin| fin.face == face))
        })
        .collect()
}

/// An open round [`off_open_round`] may turn seams for: its asked edges, whether they are a
/// chain of more than one, and the cylinders beside them whose own seam meets neither the
/// asked edges nor their ends.
pub(crate) struct OpenRound {
    asked: Vec<EdgeId>,
    chain: bool,
    faces: Vec<FaceId>,
}

impl OpenRound {
    /// The cylinders beside the round whose seam meets neither its edges nor their ends.
    pub(crate) fn faces(&self) -> &[FaceId] {
        &self.faces
    }
}

/// The [`OpenRound`] of `asks` ([`off_open_round`]'s conditions), `None` for anything else or
/// where no cylinder beside it has such a seam.
pub(crate) fn open_round(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Option<OpenRound> {
    let [first, ..] = asks else { return None };
    let Size::Radius(radius) = first.size else {
        return None;
    };
    if !opts.setbacks.is_empty()
        || asks
            .iter()
            .any(|a| a.section != Section::Circle || a.size != Size::Radius(radius))
    {
        return None;
    }
    let asked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut ends: Vec<VertexId> = Vec::new();
    let mut beside: Vec<FaceId> = Vec::new();
    for &e in &asked {
        let edge = body.edge(e)?;
        let [a, b] = edge.ends();
        if a == b {
            return None;
        }
        ends.extend([a, b]);
        for fin in edge.fins() {
            if !beside.contains(&fin.face) {
                beside.push(fin.face);
            }
        }
    }
    let chain = asked.len() > 1;
    if chain && !one_chain(&asked, &ends) {
        return None;
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for f in beside {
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
            seam_meets |= asked.contains(&u.edge) || x.ends().iter().any(|v| ends.contains(v));
        }
        if seamed && !seam_meets {
            faces.push(f);
        }
    }
    (!faces.is_empty()).then_some(OpenRound {
        asked,
        chain,
        faces,
    })
}

/// The trim of an open round's cylinders accepted only where it clears their seams (row
/// `PF6107`): on each face of `faces` ([`OpenRound::faces`]; kept, or a piece the edit made
/// from one, [`made_from`]) that `body` holds, each seam kept (an edge the face uses on both its sides) is tested against the
/// edges of the face `changes` made or changed (the rail, a trimmed rim, a split piece);
/// a seam the edit made or moved (turned, put back, split) against every other edge of the
/// face. `body` and `changes` are one step's intermediate, before the caller takes it: the
/// blend's or lead's body before its seams are put back ([`seams_back`]), and the put-back
/// itself. Only those pairs are read, each from its geometry ([`seam_meets`]): no other edge
/// of the face (another loop of the wall, a pocket apart from the band) and no other face.
///
/// Each pair costs one unit of `budget`, the operation's remaining one; the caller adds
/// what was spent to its report.
///
/// # Errors
///
/// [`InsertError::SeamCrossed`] where an edge is proved to cross or run along a seam with
/// no vertex of the seam there (the trim does not split the seam, and the face's loops
/// would cross), naming the face, the seam, the edge and the point;
/// [`InsertError::SeamUnresolved`] where a pair's clearance is not established;
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`] from `budget` and `stop`.
pub(crate) fn seams_clear(
    body: &Brep,
    changes: &Changes,
    faces: &[FaceId],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let changed = |e: EdgeId| {
        changes.edges.created.iter().any(|(c, _)| *c == e)
            || changes.edges.replaced.iter().any(|(c, _)| *c == e)
    };
    for f in made_from(changes, faces) {
        let Some(face) = body.face(f) else { continue };
        let Surface::Cylinder(cyl) = face.surface() else {
            continue;
        };
        let used: Vec<EdgeId> = face
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        // each edge's uses by the face, counted once
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for &e in &used {
            *uses.entry(e).or_insert(0) += 1;
        }
        let seams: Vec<EdgeId> = uses
            .iter()
            .filter(|(_, n)| **n == 2)
            .map(|(e, _)| *e)
            .collect();
        let others: Vec<EdgeId> = uses
            .iter()
            .filter(|(_, n)| **n != 2)
            .map(|(e, _)| *e)
            .collect();
        for &seam in &seams {
            let moved = changed(seam);
            for &edge in &others {
                if !moved && !changed(edge) {
                    continue;
                }
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                match seam_meets(body, cyl.frame(), seam, edge, zone) {
                    Meets::Clear => {}
                    Meets::At(at) => {
                        return Err(InsertError::SeamCrossed {
                            face: f,
                            seam,
                            edge,
                            at,
                        });
                    }
                    Meets::Unresolved => {
                        return Err(InsertError::SeamUnresolved {
                            face: f,
                            seam,
                            edge,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// `faces` and the faces `changes` made from any of them.
pub(crate) fn made_from(changes: &Changes, faces: &[FaceId]) -> Vec<FaceId> {
    let made = changes.faces.created.iter().filter(|(_, from)| {
        from.as_slice()
            .iter()
            .any(|o| matches!(o, Origin::Face(f) if faces.contains(f)))
    });
    faces.iter().copied().chain(made.map(|(f, _)| *f)).collect()
}

/// How an edge of a cylinder's face meets the face's seam ([`seam_meets`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Meets {
    /// Only at vertices they share, or not at all.
    Clear,
    /// Across or along the seam with no vertex of the seam there, at this point.
    At(Point3),
    /// Not established either way.
    Unresolved,
}

/// How `edge` meets the seam `seam` of a cylinder with frame `axis` ([`meets`] on the two
/// edges' geometry): nearness is the larger of the two edges' recorded accuracy and `zone`,
/// and an end of the edge that is a vertex of the seam is shared. A missing edge, or a seam
/// with no curve, is [`Meets::Unresolved`].
fn seam_meets(
    body: &Brep,
    axis: &scx_num::frame::Frame,
    seam: EdgeId,
    edge: EdgeId,
    zone: f64,
) -> Meets {
    let (Some(s), Some(e)) = (body.edge(seam), body.edge(edge)) else {
        return Meets::Unresolved;
    };
    let reach_of = |x: &Edge| x.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone));
    let reach = reach_of(&s).max(reach_of(&e));
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return Meets::Unresolved;
    };
    let seam_ends = [s.start().id(), s.end().id()];
    let shared = [e.start().id(), e.end().id()].map(|v| seam_ends.contains(&v));
    let other = match e.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    };
    meets(
        axis,
        Piece {
            curve: Some((curve, *interval)),
            ends: [s.start().point(), s.end().point()],
        },
        Piece {
            curve: other,
            ends: [e.start().point(), e.end().point()],
        },
        shared,
        reach,
    )
}

/// An edge's geometry for [`meets`]: its curve over its interval (`None` for a collapsed
/// edge) and its end points.
#[derive(Clone, Copy)]
struct Piece<'a> {
    curve: Option<(&'a scx_curve::Curve, scx_num::extent1d::Extent1d)>,
    ends: [Point3; 2],
}

/// How the edge `edge` meets the seam `seam` of a cylinder with frame `axis`, `shared` telling
/// which of the edge's ends are vertices of the seam, `reach` the nearness.
///
/// **The seam.** It is the segment between its ends, widened by `dev`, only where all of its
/// curve is proved there ([`ruling_deviation`]: a line; or a spline inside its domain, with
/// positive weights, every control point within `reach` of the line through the ends and
/// between the ends along it, so nothing overshoots the span), and that segment lies in the
/// ruling's half-plane: both ends on the plane through the axis and the seam's middle, both
/// on the seam's side of the axis, farther than `reach` (so is all the segment, being
/// convex). Anything else is [`Meets::Unresolved`].
///
/// **A known ruling** (a line or a spline whose hull, a line's own ends, stands off the
/// chord by no more than the rounding of its coordinates): where the edge crosses the ruling's
/// half-plane, taken through the chord itself and the radial direction at its middle (the
/// chord may lean across the ruling's own plane within `reach`)
/// ([`scx_brep::seam::crossings_off_ends`]: certified plane counts, each crossing
/// proved single, an end of the edge on the plane taken as its own), and where its ends lie.
/// An end of both is a shared vertex and allowed; a crossing or an end on the seam's span
/// anywhere else is [`Meets::At`] (a crossing near an end of the seam the edge does not end
/// at runs through the seam's vertex: no proper meeting either). A line lying along the
/// seam overlaps it unless it reaches no farther than a shared end.
///
/// **An approximate seam** (hull points off the chord by `dev` past rounding): a single
/// plane no longer tells the edge's sides of the seam (an edge can stay on one side of the
/// plane and cross the bowed seam twice, t2 1221zzPU). An end of the edge on the seam's span
/// is still [`Meets::At`]; otherwise the edge is [`Meets::Clear`] only where it is proved
/// never to enter the slab within `dev + reach` of the plane (no certified crossing of
/// either face of the slab, its start outside it), else [`Meets::Unresolved`].
fn meets(
    axis: &scx_num::frame::Frame,
    seam: Piece<'_>,
    edge: Piece<'_>,
    shared: [bool; 2],
    reach: f64,
) -> Meets {
    let Some((seam_curve, seam_iv)) = seam.curve else {
        return Meets::Unresolved;
    };
    let origin = seam.ends[0];
    let dir = seam.ends[1] - origin;
    let per = dir.length_squared();
    if !per.is_normal() {
        return Meets::Unresolved;
    }
    let along = |p: Point3| (p - origin).dot(dir) / per;
    let off_line = |p: Point3| (line_point(origin, dir, along(p)) - p).length();
    let s_reach = reach / per.sqrt();
    let on_span = |p: Point3| {
        let t = along(p);
        t >= -s_reach && t <= 1.0 + s_reach && off_line(p) <= reach
    };
    // the ruling half-plane: through the axis and the seam's middle
    let mid = line_point(origin, dir, 0.5);
    let (o, z) = (axis.origin(), axis.z().as_vec());
    let radial = (mid - o) - z * (mid - o).dot(z);
    let Some(frame) = scx_num::frame::Frame::new(o, z, radial) else {
        return Meets::Unresolved;
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    // the seam on the segment between its ends over its whole interval, else nothing is
    // established (an edge used twice by the face is no ruling by that alone)
    let Some(straight) = ruling_deviation(seam_curve, seam_iv, origin, dir, reach) else {
        return Meets::Unresolved;
    };
    let dev = straight.dev;
    let on_ruling = |p: Point3| (p - o).dot(y).abs() <= reach;
    // the segment in the ruling's half-plane: both ends on the plane and on the seam's side
    // of the axis, farther than `reach`
    if seam
        .ends
        .iter()
        .any(|&p| !on_ruling(p) || (p - o).dot(x) <= reach)
    {
        return Meets::Unresolved;
    }
    // the plane the decision reads: through the seam's own chord and the radial direction at
    // its middle (the chord within `reach` of the ruling's plane, but it may cross that plane
    // at an angle, and an edge on one side of it can cross the seam, t2 1221zzQX), its x side
    // the seam's side of the axis
    let own_mid = straight.from + straight.chord * 0.5;
    // its x the actual chord's middle off the axis (the vertices' middle would lose the
    // chord's sideways displacement and could leave the plane beside it, t2 1221zzRJ)
    let centre = o + z * (own_mid - o).dot(z);
    let Some(at) = scx_num::frame::Frame::new(centre, straight.chord, own_mid - centre) else {
        return Meets::Unresolved;
    };
    let (oo, yy) = (at.origin(), at.y().as_vec());
    let plane = |p: Point3| (p - oo).dot(yy).abs() <= reach;
    // an end on the seam's span that is no vertex of the seam
    for (&p, &at_seam) in edge.ends.iter().zip(&shared) {
        if !at_seam && on_span(p) {
            return Meets::At(p);
        }
    }
    // a collapsed edge is its vertex, read above
    let Some((curve, interval)) = edge.curve else {
        return Meets::Clear;
    };
    // a known ruling's deviation is the rounding of its stored coordinates
    let rounding = 4.0
        * f64::EPSILON
        * (straight.from - Point3::ORIGIN)
            .length()
            .max(straight.chord.length());
    if dev > rounding {
        let w = dev + reach;
        let outside = |p: Point3| curve.plane_crossings(interval, p, yy) == Some(0);
        let start = (curve.point(interval.min()) - oo).dot(yy).abs();
        return if start > w && outside(oo + yy * w) && outside(oo - yy * w) {
            Meets::Clear
        } else {
            Meets::Unresolved
        };
    }
    if let scx_curve::Curve::Line(_) = curve {
        let [p, q] = [curve.point(interval.min()), curve.point(interval.max())];
        if off_line(p) <= reach && off_line(q) <= reach {
            // along the seam: an overlap past any shared end
            let lo = along(p).min(along(q)).max(0.0);
            let hi = along(p).max(along(q)).min(1.0);
            return if hi - lo > 2.0 * s_reach {
                Meets::At(line_point(origin, dir, 0.5 * (lo + hi)))
            } else {
                Meets::Clear
            };
        }
    }
    let end_on = [
        plane(curve.point(interval.min())),
        plane(curve.point(interval.max())),
    ];
    let Some(found) = scx_brep::seam::crossings_off_ends(curve, interval, &at, reach, end_on)
    else {
        return Meets::Unresolved;
    };
    for t in found {
        let p = curve.point(t);
        if on_span(p) {
            return Meets::At(p);
        }
        let tt = along(p);
        if tt >= -s_reach && tt <= 1.0 + s_reach {
            // on the seam's stretch of the half-plane but off its ruling: not established
            return Meets::Unresolved;
        }
    }
    Meets::Clear
}

/// The seam `curve` over `over` as a straight piece: its own chord (its points at the ends
/// of `over`) and how far it stands off that chord, proved over all of it, where it lies
/// near the segment from `origin` to `origin + dir` (its vertices' chord). The points whose
/// hull holds the curve are a line's two ends over `over`, or a NURBS curve's control points
/// where `over` is inside its domain and its weights are positive; the deviation is their
/// largest distance from the own chord (the distance from a line is convex). `None` where
/// one of them stands farther than `reach` off the vertices' line, or past an end of the
/// segment by more than `reach` (so nothing reaches past the span), or for anything else.
fn ruling_deviation(
    curve: &scx_curve::Curve,
    over: scx_num::extent1d::Extent1d,
    origin: Point3,
    dir: Vec3,
    reach: f64,
) -> Option<Straight> {
    let per = dir.length_squared();
    let along = |p: Point3| (p - origin).dot(dir) / per;
    let off = |p: Point3| (line_point(origin, dir, along(p)) - p).length();
    let s_reach = reach / per.sqrt();
    let hull: Vec<Point3> = match curve {
        scx_curve::Curve::Line(_) => vec![curve.point(over.min()), curve.point(over.max())],
        scx_curve::Curve::Nurbs(n) => {
            let domain = n.domain();
            if over.min() < domain.min()
                || over.max() > domain.max()
                || !n.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0))
            {
                return None;
            }
            n.points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect()
        }
        _ => return None,
    };
    let (from, to) = (curve.point(over.min()), curve.point(over.max()));
    let chord = to - from;
    let cc = chord.length_squared();
    if !cc.is_normal() {
        return None;
    }
    let mut dev = 0.0_f64;
    for p in hull {
        let t = along(p);
        if off(p) > reach || t < -s_reach || t > 1.0 + s_reach {
            return None;
        }
        let own = (p - from).dot(chord) / cc;
        dev = dev.max((line_point(from, chord, own) - p).length());
    }
    Some(Straight { from, chord, dev })
}

/// A seam read as a straight piece ([`ruling_deviation`]): its own chord from `from` along
/// `chord`, and how far all of it stands off that chord.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Straight {
    from: Point3,
    chord: Vec3,
    dev: f64,
}

/// The point at parameter `t` of the line through `origin` along `dir`.
fn line_point(origin: Point3, dir: Vec3, t: f64) -> Point3 {
    origin + dir * t
}

/// `room`'s gap with the seam at its middle, the preference for a chain's seam: the turn to
/// the nearest sixty-fourth of a turn to the middle ([`CENTRE_STEP`], dyadic, as
/// [`SeamRoom::Turn`] takes it, so up to 2.8125 degrees off it), `None` where the seam is
/// there already. A chain's rail can reach far past its edges' hull where an edge turns back
/// along the cylinder (the post cut across, row PF6107: at r 4.8 from 90 to about 157.4
/// degrees, so a seam at 154 the middle third holds was crossed). The middle is no proof of
/// clearance, on an asymmetric chain least of all: the blend checks its rail against the seam
/// before its trim is taken ([`seams_clear`]).
fn centred(room: SeamRoom) -> Option<SeamRoom> {
    let gap = match room {
        SeamRoom::Clear { gap } | SeamRoom::Turn { gap, .. } => gap,
    };
    if gap.width() >= 1.0 {
        return None;
    }
    let mid = gap.start() + 0.5 * gap.width();
    let t = (mid / CENTRE_STEP).round() * CENTRE_STEP;
    if !gap.middle_third_holds(t) {
        return match room {
            SeamRoom::Turn { .. } => Some(room),
            SeamRoom::Clear { .. } => None,
        };
    }
    let by = t.rem_euclid(1.0);
    (by != 0.0).then_some(SeamRoom::Turn { by, gap })
}

/// The step [`centred`] turns a seam in: a sixty-fourth of a turn.
const CENTRE_STEP: f64 = 1.0 / 64.0;

/// Whether the asked edges, `ends` their ends in pairs (`ends[2 * i]`, `ends[2 * i + 1]` for
/// `asked[i]`), are one chain: no edge asked twice, no vertex the end of more than two of them
/// (no branch), and every edge reached from the first across shared ends (one connected
/// piece), an open path or a closed cycle, whatever the edges' order or the asks' grouping.
fn one_chain(asked: &[EdgeId], ends: &[VertexId]) -> bool {
    if asked
        .iter()
        .enumerate()
        .any(|(i, e)| asked.get(..i).is_some_and(|before| before.contains(e)))
    {
        return false;
    }
    if ends
        .iter()
        .any(|v| ends.iter().filter(|w| *w == v).count() > 2)
    {
        return false;
    }
    let at = |i: usize| [ends.get(2 * i).copied(), ends.get(2 * i + 1).copied()];
    let mut reached = vec![false; asked.len()];
    let mut stack = vec![0usize];
    while let Some(i) = stack.pop() {
        if reached.get(i).copied().unwrap_or(true) {
            continue;
        }
        if let Some(r) = reached.get_mut(i) {
            *r = true;
        }
        let mine = at(i);
        for j in 0..asked.len() {
            if !reached.get(j).copied().unwrap_or(true)
                && at(j)
                    .iter()
                    .flatten()
                    .any(|v| mine.iter().flatten().any(|w| w == v))
            {
                stack.push(j);
            }
        }
    }
    reached.iter().all(|&r| r)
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
/// **A sphere's seam** (row PF6154, beyond the pin: the pin keeps the seam and makes the
/// extra face, docs/12 `pin-sphere-seam-adds-a-blend-face`). Otherwise, at an asked edge's
/// end where only its next piece (asked alike, running on) and the seam of one of the two
/// faces, a sphere, end, that seam is turned through the nearer far end of the two pieces
/// that is the convex corner of a feature standing out of the sphere ([`sphere_seam_plan`]):
/// a box standing on a sphere whose seam climbs to the box's foot has the seam end at a
/// corner of the foot, so the round along the side the seam met is one face. A groove's
/// tip, a vertex blend's corner or a corner where the chain leaves the sphere is no target,
/// and the seam stays.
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
    let opts = rules_through(body, &joins, opts)?;
    Some((mapped(draft, &joins, asks, cx)?, opts))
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
        || (opts.edge_turns.is_empty() && opts.setbacks.is_empty() && opts.corner_at.is_empty())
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

/// A sphere's seam ending inside a chain (row PF6154, beyond the pin; module docs of
/// [`off_mitre_tips`], "A sphere's seam"): the first asked edge `e` whose end `v` has, besides
/// `e`, only its next piece N (asked, between the same two faces, open, running on from `e` at
/// `v`) and one seam of one of the two faces, a sphere (both the seam's sides on it). The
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
            let mut seam_of: Vec<FaceId> = Vec::new();
            let mut next: Vec<EdgeId> = Vec::new();
            for x in vx.edges().filter(|x| x.id() != e) {
                let on = faces_of(&x);
                match on.as_slice() {
                    [p, q] if p == q && (*p == f || *p == g) => seam_of.push(*p),
                    _ => next.push(x.id()),
                }
            }
            let (&[n], &[sphere]) = (next.as_slice(), seam_of.as_slice()) else {
                continue;
            };
            let Some(Surface::Sphere(s)) = body.face(sphere).map(|x| x.surface().clone()) else {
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
            let frame = *s.frame();
            let turn = |w: VertexId| {
                let p = body.vertex(w)?.point() - frame.origin();
                let (x, y) = (p.dot(frame.x().as_vec()), p.dot(frame.y().as_vec()));
                let t = (fmath::atan2(y, x) / core::f64::consts::TAU).rem_euclid(1.0);
                Some(t.min(1.0 - t))
            };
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
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    Ok(Some(Off {
        body,
        changes,
        asks,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_make::{block, cylinder};
    use scx_num::frame::Frame;

    use super::*;
    use crate::insert::Blended;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn with_cx<T>(f: impl FnOnce(&Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        f(&cx)
    }

    fn minus(a: &Brep, b: &Brep) -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
    }

    /// The post r 10, z 0 to 20, its seam at `seam` degrees, less the cut r 10 along y through
    /// (10, *, 15) (case lab `post_cross_cut_seam`), and where `pocket`, less the box x -2 to 2,
    /// y -12 to -8, z 2 to 6: a pocket in the wall at -90 degrees, below the cut, apart from it
    /// and from the middle of the gap the cut leaves (180 degrees).
    fn post(seam: f64, pocket: bool) -> Brep {
        let doc = Document::default();
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, s, 0.0),
        );
        let post = cylinder(
            &frame.unwrap(),
            mm(10.0),
            mm(20.0),
            &mut PlainCx::new().cx(&doc),
        );
        let cut_frame = Frame::new(
            Point3::new(10.0, -15.0, 15.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let cut = cylinder(
            &cut_frame.unwrap(),
            mm(10.0),
            mm(30.0),
            &mut PlainCx::new().cx(&doc),
        );
        let mut b = minus(&post.unwrap().body, &cut.unwrap().body);
        if pocket {
            let at = Frame::new(
                Point3::new(-2.0, -12.0, 2.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            );
            let size = [mm(4.0), mm(4.0), mm(4.0)];
            let tool = block(&at.unwrap(), size, &mut PlainCx::new().cx(&doc));
            b = minus(&b, &tool.unwrap().body);
        }
        b
    }

    /// The edges of `b` whose point a third along passes `keep`.
    fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
        b.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                keep(curve.point(interval.min() + 0.37 * (interval.max() - interval.min())))
            })
            .map(Edge::id)
            .collect()
    }

    /// The cut's two edges: on its cylinder.
    fn cut_edges(b: &Brep) -> Vec<EdgeId> {
        edges_where(b, |p| {
            (fmath::hypot(p.x - 10.0, p.z - 15.0) - 10.0).abs() < 1e-6
        })
    }

    /// The pocket's mouth: its four edges on the post's wall.
    fn mouth(b: &Brep) -> Vec<EdgeId> {
        edges_where(b, |p| {
            (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-6 && p.z > 1.0 && p.z < 7.0 && p.y < -9.0
        })
    }

    fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }
    }

    fn turns(b: &Brep, asks: &[BlendAsk]) -> bool {
        with_cx(|cx| {
            open_round(b, asks, &BlendOptions::default())
                .is_some_and(|o| off_open_round(b, &o, asks, cx).is_some())
        })
    }

    /// The cut's two edges share both their ends on the top rim: the post's chain is a closed
    /// cycle of two open edges. The turn is taken in either order and either grouping of the
    /// asks, and the pocket's mouth, a closed loop of four, is one chain too.
    #[test]
    fn the_turn_takes_one_chain_however_it_is_asked() {
        let b = post(100.0, true);
        let cut = cut_edges(&b);
        assert_eq!(cut.len(), 2);
        let ends = |e: EdgeId| b.edge(e).unwrap().ends();
        let [a0, a1] = ends(cut[0]);
        let mut other = ends(cut[1]);
        other.sort();
        let mut first = [a0, a1];
        first.sort();
        assert_eq!(first, other, "the cut's edges share both ends");
        let [e0, e1] = [cut[0], cut[1]];
        assert!(turns(&b, &[round(vec![e0, e1], 2.0)]));
        assert!(turns(&b, &[round(vec![e1, e0], 2.0)]));
        assert!(turns(&b, &[round(vec![e1], 2.0), round(vec![e0], 2.0)]));
        let m = mouth(&b);
        assert_eq!(m.len(), 4);
        let ends: Vec<VertexId> = m.iter().flat_map(|&e| ends(e)).collect();
        assert!(one_chain(&m, &ends));
        let mut back = m.clone();
        back.reverse();
        let ends: Vec<VertexId> = back
            .iter()
            .flat_map(|&e| b.edge(e).unwrap().ends())
            .collect();
        assert!(one_chain(&back, &ends));
    }

    /// Anything but one unbranched chain of one radius takes the blend's own route (its splits
    /// and crowded-end checks): the cut's edges at two radii, the cut and the pocket's mouth
    /// together (two pieces), the cut and the top rim's arc (a branch at the rim's vertices),
    /// and an edge asked twice.
    #[test]
    fn the_turn_leaves_anything_else_to_the_blend() {
        let b = post(100.0, true);
        let cut = cut_edges(&b);
        let [e0, e1] = [cut[0], cut[1]];
        assert!(!turns(&b, &[round(vec![e0], 2.0), round(vec![e1], 2.5)]));
        let mut apart = cut.clone();
        apart.push(mouth(&b)[0]);
        assert!(!turns(&b, &[round(apart, 2.0)]));
        // the top rim's piece from the cut's end towards the seam: a third edge at that end
        let cut_ends: Vec<VertexId> = cut
            .iter()
            .flat_map(|&e| b.edge(e).unwrap().ends())
            .collect();
        let rim = edges_where(&b, |p| {
            (p.z - 20.0).abs() < 1e-6 && (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-6
        });
        let branch = rim
            .into_iter()
            .find(|&e| {
                b.edge(e)
                    .unwrap()
                    .ends()
                    .iter()
                    .any(|v| cut_ends.contains(v))
            })
            .unwrap();
        assert!(!turns(&b, &[round(vec![e0, e1, branch], 2.0)]));
        assert!(!turns(
            &b,
            &[round(vec![e0, e1], 2.0), round(vec![e0], 2.0)]
        ));
    }

    /// The settings, scratch and stop of a test's [`Cx`], under Sample.
    fn sampled() -> (Settings, Scratch, Stop) {
        (
            Settings::new().with_proofs(scx_num::cert::Proofs::Sample),
            Scratch::new(),
            Stop::new(),
        )
    }

    /// The post with its seam at `seam`, its cut's two edges (`chain`) or only the one on the
    /// wall rounded r 2, blended by `by` with no seam turn (as a refused turn leaves the
    /// seam), and the [`OpenRound`] of that round.
    fn unturned(seam: f64, chain: bool, by: crate::insert::BlendBy) -> (Blended, OpenRound) {
        unturned_on(&post(seam, false), chain, by)
    }

    /// [`unturned`] on the post `b`.
    fn unturned_on(b: &Brep, chain: bool, by: crate::insert::BlendBy) -> (Blended, OpenRound) {
        let b = b.clone();
        let mut edges = cut_edges(&b);
        if !chain {
            edges.retain(|&e| !is_top(&b, e));
        }
        let asks = [round(edges, 2.0)];
        let open = open_round(&b, &asks, &BlendOptions::default()).unwrap();
        let doc = Document::default();
        let (settings, mut scratch, stop) = sampled();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = by(&b, &asks, &BlendOptions::default(), &mut cx).unwrap();
        (out, open)
    }

    /// Whether `e` lies on the post's top (the cut's line across it).
    fn is_top(b: &Brep, e: EdgeId) -> bool {
        let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
            return false;
        };
        (curve.point(0.5 * (interval.min() + interval.max())).z - 20.0).abs() < 1e-9
    }

    /// [`seams_clear`] on `out` with `units` and `stop`.
    fn cleared(
        out: &Blended,
        open: &OpenRound,
        units: u64,
        stop: &Stop,
    ) -> Result<u64, InsertError> {
        let mut budget = Budget::new(units);
        let zone = Document::default().resolution().zone().mm();
        seams_clear(
            &out.done.body,
            &out.done.changes,
            open.faces(),
            zone,
            &mut budget,
            stop,
        )
        .map(|()| budget.used())
    }

    /// The angle of `p` about z, in degrees in `[0, 360)`.
    fn angle(p: Point3) -> f64 {
        fmath::atan2(p.y, p.x).to_degrees().rem_euclid(360.0)
    }

    /// A seam left in the band, as a refused turn leaves it: the post's seam at 100 degrees,
    /// the round blended with no turn, runs its rail across the seam with no vertex; the trim
    /// is refused, naming the wall, its seam and the rail, at a point on the seam (100
    /// degrees, on the wall, between the rail's lowest reach on the seam and the top). With
    /// the seam at 180, clear of the rail, the trim is taken. Both blends, the one
    /// [`crate::insert::blend_clean`] takes and the one a Roll-over's lead takes
    /// ([`crate::insert::blend_once`]); the chain and its single edge on the wall alike.
    #[test]
    fn a_rail_across_a_seam_left_in_the_band_is_refused() {
        let bys: [crate::insert::BlendBy; 2] =
            [crate::insert::blend_placed, crate::insert::blend_once];
        for by in bys {
            for chain in [true, false] {
                for (seam, crossed) in [(100.0, true), (180.0, false)] {
                    let what = format!("seam {seam}, chain {chain}");
                    let (out, open) = unturned(seam, chain, by);
                    let got = cleared(&out, &open, u64::MAX, &Stop::new());
                    if !crossed {
                        assert!(got.is_ok(), "{what}: {got:?}");
                        continue;
                    }
                    let Err(InsertError::SeamCrossed {
                        face,
                        seam: s,
                        edge,
                        at,
                    }) = got
                    else {
                        panic!("{what}: {got:?}");
                    };
                    let body = &out.done.body;
                    assert!(open.faces().contains(&face), "{what}: the wall");
                    let ss = body.edge(s).unwrap();
                    assert!(ss.fins().all(|f| f.face == face), "{what}: its seam");
                    assert!(body.edge(edge).unwrap().fins().any(|f| f.face == face));
                    assert!(
                        (fmath::hypot(at.x, at.y) - 10.0).abs() < 1e-6,
                        "{what}: {at:?}"
                    );
                    assert!((angle(at) - seam).abs() < 1e-6, "{what}: {at:?}");
                    assert!(at.z > 5.0 && at.z < 20.0, "{what}: {at:?}");
                }
            }
        }
    }

    /// The test spends the operation's budget and stops with it: with no unit left (the
    /// blend's spend took them all) the crossed post's test is exhausted, not passed, and a
    /// stopped operation stops it; with what it needs, one unit for each pair it reads, it
    /// refuses. An undecided pair never lets the trim through.
    #[test]
    fn the_seam_test_is_exhausted_or_stopped_never_passed() {
        let (out, open) = unturned(100.0, true, crate::insert::blend_placed);
        let got = cleared(&out, &open, 0, &Stop::new());
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = cleared(&out, &open, u64::MAX, &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        // the clear post's test spends a few units, and passes with exactly those
        let (out, open) = unturned(180.0, true, crate::insert::blend_placed);
        let used = cleared(&out, &open, u64::MAX, &Stop::new()).unwrap();
        assert!(used > 0, "the trim's pairs are read");
        assert!(cleared(&out, &open, used, &Stop::new()).is_ok());
        assert!(matches!(
            cleared(&out, &open, used - 1, &Stop::new()),
            Err(InsertError::Exhausted(_))
        ));
    }

    /// A seam a turn moved too little (from 100 degrees by a 128th of a turn: still in the
    /// band, the rail reaching 104.48) and one nominally clear of the chain's edges
    /// (104, past the cut's turn-back at 90, not turned) are refused before the trim is
    /// taken; 106, past the rail, is taken.
    #[test]
    fn a_seam_turned_short_or_only_nominally_clear_is_refused() {
        let doc = Document::default();
        let b = post(100.0, false);
        let asks = [round(cut_edges(&b), 2.0)];
        let open = open_round(&b, &asks, &BlendOptions::default()).unwrap();
        let wall = open.faces()[0];
        let hull = band(&b, wall, &asks).unwrap();
        let (SeamRoom::Turn { gap, .. } | SeamRoom::Clear { gap }) =
            seam_room_beside(&b, wall, &hull).unwrap();
        let mut draft = b.edit();
        let short = SeamRoom::Turn {
            by: 1.0 / 128.0,
            gap,
        };
        let turned = turn_seam(&mut draft, wall, &short, &doc).unwrap();
        let (body, changes) = draft.finish(&doc).unwrap();
        let off = Off {
            body,
            changes,
            asks: asks.to_vec(),
        };
        let (settings, mut scratch, stop) = sampled();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = crate::insert::blend_turned_back(
            off,
            &[turned],
            &open,
            &BlendOptions::default(),
            crate::insert::blend_placed,
            &mut cx,
        );
        let Err(InsertError::SeamCrossed { at, .. }) = got else {
            panic!("turned short: {:?}", got.map(|_| ()));
        };
        // a 128th of a turn either way from 100 degrees
        assert!(((angle(at) - 100.0).abs() - 2.8125).abs() < 1e-6, "{at:?}");
        for (seam, crossed) in [(104.0, true), (106.0, false)] {
            let (out, open) = unturned(seam, true, crate::insert::blend_placed);
            let got = cleared(&out, &open, u64::MAX, &Stop::new());
            assert_eq!(
                matches!(got, Err(InsertError::SeamCrossed { .. })),
                crossed,
                "seam {seam}: {got:?}"
            );
            assert!(crossed || got.is_ok(), "seam {seam}: {got:?}");
        }
    }

    /// The post with its seam at `seam` less a pocket 2 wide, 2 deep and 1.5 tall at each of
    /// `at` (degrees), z 0.5 to 2: below the rail, apart from the band and from the gap's
    /// middle, loops of the wall the round does not touch.
    fn pocketed(seam: f64, at: &[f64]) -> Brep {
        let doc = Document::default();
        let mut b = post(seam, false);
        for &a in at {
            let (s, c) = fmath::sin_cos(a.to_radians());
            let (r, t) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
            let corner = Point3::ORIGIN + r * 12.0 - t * 1.0 + Vec3::new(0.0, 0.0, 0.5);
            let frame = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), t).unwrap();
            let tool = block(
                &frame,
                [mm(2.0), mm(4.0), mm(1.5)],
                &mut PlainCx::new().cx(&doc),
            );
            b = minus(&b, &tool.unwrap().body);
        }
        b
    }

    /// Other loops of the wall cost the test nothing where the seam stays: the post with four
    /// pockets apart from the round reads the same pairs as the plain post (seam 180), and
    /// is refused at the same seam (100).
    #[test]
    fn other_loops_of_the_wall_are_not_read() {
        let at = [-40.0, -20.0, 20.0, 40.0];
        for seam in [180.0, 100.0] {
            let (plain, open) = unturned(seam, true, crate::insert::blend_placed);
            let (holed, open_h) =
                unturned_on(&pocketed(seam, &at), true, crate::insert::blend_placed);
            let mut a = Budget::new(u64::MAX);
            let mut h = Budget::new(u64::MAX);
            let zone = Document::default().resolution().zone().mm();
            let stop = Stop::new();
            let ga = seams_clear(
                &plain.done.body,
                &plain.done.changes,
                open.faces(),
                zone,
                &mut a,
                &stop,
            );
            let gh = seams_clear(
                &holed.done.body,
                &holed.done.changes,
                open_h.faces(),
                zone,
                &mut h,
                &stop,
            );
            assert_eq!(ga.is_ok(), gh.is_ok(), "seam {seam}: {ga:?} {gh:?}");
            assert_eq!(a.used(), h.used(), "seam {seam}");
        }
    }

    /// The seam test on the post with 0 and 4 pockets, the seam left (180) and turned (the
    /// chain's turn to the gap's middle, from 100), each read `reps` times after one blend:
    /// its units printed. Run under `perf stat` at two `reps` for its instructions a call
    /// (local measurement, row PF6107).
    fn measure(reps: u32) {
        let zone = Document::default().resolution().zone().mm();
        for pockets in [&[][..], &[-40.0, -20.0, 20.0, 40.0][..]] {
            for (seam, turn) in [(180.0, false), (100.0, true)] {
                let b = pocketed(seam, pockets);
                let asks = [round(cut_edges(&b), 2.0)];
                let open = open_round(&b, &asks, &BlendOptions::default()).unwrap();
                let doc = Document::default();
                let (settings, mut scratch, stop) = sampled();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let opts = BlendOptions::default();
                let (out, changes) = if turn {
                    let (off, _) = off_open_round(&b, &open, &asks, &cx).unwrap();
                    let o = crate::insert::blend_placed(&off.body, &off.asks, &opts, &mut cx);
                    let o = o.unwrap();
                    let changes = off
                        .changes
                        .then(o.done.changes.clone(), &o.done.body, |x| x);
                    (o, changes)
                } else {
                    let o = crate::insert::blend_placed(&b, &asks, &opts, &mut cx).unwrap();
                    let c = o.done.changes.clone();
                    (o, c)
                };
                let mut used = 0;
                for _ in 0..reps {
                    let mut budget = Budget::new(u64::MAX);
                    let got = seams_clear(
                        &out.done.body,
                        &changes,
                        open.faces(),
                        zone,
                        &mut budget,
                        &stop,
                    );
                    assert!(got.is_ok(), "{got:?}");
                    used = budget.used();
                }
                println!(
                    "pockets {} seam {seam} turned {turn}: units {used}, blend work {}",
                    pockets.len(),
                    out.done.report.work
                );
            }
        }
    }

    #[test]
    #[ignore = "measurement"]
    fn measure_the_seam_test_0() {
        measure(0);
    }

    #[test]
    #[ignore = "measurement"]
    fn measure_the_seam_test_1000() {
        measure(1000);
    }

    /// The NURBS curve over `[0, 1]` of one Bezier piece with control points `points` and,
    /// where given, `weights`.
    fn bezier(points: Vec<[f64; 3]>, weights: Option<Vec<f64>>) -> scx_curve::Curve {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let n = points.len() - 1;
        let mut knots = vec![0.0; n + 1];
        knots.extend(vec![1.0; n + 1]);
        let knots = KnotVector::new(n, knots).unwrap();
        scx_curve::Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(knots, points, weights).unwrap(),
        ))
    }

    /// `c` over `unit` as a [`Piece`], its ends the curve's points there.
    fn piece_of(c: &scx_curve::Curve, unit: scx_num::extent1d::Extent1d) -> Piece<'_> {
        Piece {
            curve: Some((c, unit)),
            ends: [c.point(unit.min()), c.point(unit.max())],
        }
    }

    /// The product of two polynomials in power form (lowest degree first).
    fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        out
    }

    /// `C(s) = ((1 - u^2) / (1 + u^2), 2 u / (1 + u^2), 0.01 s)` on the unit cylinder about z,
    /// `u` the quadratic `u[0] + u[1] s + u[2] s^2`, as one rational Bezier of degree five
    /// (the four polynomials' Bernstein coefficients, the first three divided by the fourth):
    /// t2 1221zzPU's curves.
    fn on_unit_cylinder(u: [f64; 3]) -> scx_curve::Curve {
        on_cylinder(1.0, 0.01, u)
    }

    /// As [`on_unit_cylinder`] on the cylinder of radius `r` about z, `z = h s`.
    fn on_cylinder(r: f64, h: f64, u: [f64; 3]) -> scx_curve::Curve {
        let uu = times(&u, &u);
        let pad = |mut v: Vec<f64>| {
            v.resize(6, 0.0);
            v
        };
        let x = pad(vec![1.0 - uu[0], -uu[1], -uu[2], -uu[3], -uu[4]]);
        let y = pad(u.iter().map(|c| 2.0 * c).collect());
        let w = pad(vec![1.0 + uu[0], uu[1], uu[2], uu[3], uu[4]]);
        let z = pad(times(&[0.0, h], &w[..5]));
        // power to Bernstein, degree 5: b_i = sum over j <= i of C(i, j) / C(5, j) a_j
        let choose = |n: usize, k: usize| -> f64 {
            (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
        };
        let bern = |a: &[f64]| -> Vec<f64> {
            (0..6)
                .map(|i| (0..=i).map(|j| choose(i, j) / choose(5, j) * a[j]).sum())
                .collect()
        };
        let (bx, by, bz, bw) = (bern(&x), bern(&y), bern(&z), bern(&w));
        let points = (0..6)
            .map(|i| [r * bx[i] / bw[i], r * by[i] / bw[i], bz[i] / bw[i]])
            .collect();
        bezier(points, Some(bw))
    }

    /// A seam is taken as a ruling only where all of it is proved on the segment between its
    /// ends: a straight spline (degree one, and a cubic with collinear control points) and a
    /// line are, deviation 0; a cubic from (1, 0, 0) to (1, 0, 6) bowed sideways by its two
    /// inner control points, `y = 3 s (1 - s) (1 - 2 s) d` for `d` 0.4, its ends and middle on
    /// the line, is not (t2's first control); nor is the straight cubic read past its domain,
    /// nor one whose control points overshoot an end along the line.
    #[test]
    fn only_a_seam_proved_straight_is_a_ruling() {
        let (origin, dir) = (Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 6.0));
        let reach = 1e-5;
        let cubic = |d: f64, top: f64| {
            bezier(
                vec![
                    [1.0, 0.0, 0.0],
                    [1.0, d, top],
                    [1.0, -d, 4.0],
                    [1.0, 0.0, 6.0],
                ],
                None,
            )
        };
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let bowed = cubic(0.4, 2.0);
        let mid = bowed.point(0.5);
        assert!(
            (mid.y).abs() < 1e-12 && (mid.x - 1.0).abs() < 1e-12,
            "{mid:?}"
        );
        assert!(bowed.point(0.25).y.abs() > 0.1);
        assert_eq!(
            ruling_deviation(&bowed, unit, origin, dir, reach).map(|s| s.dev),
            None
        );
        assert_eq!(
            ruling_deviation(&cubic(0.0, 2.0), unit, origin, dir, reach).map(|s| s.dev),
            Some(0.0)
        );
        // a control point above the top: the hull reaches past the end
        assert_eq!(
            ruling_deviation(&cubic(0.0, 7.0), unit, origin, dir, reach).map(|s| s.dev),
            None
        );
        let past = scx_num::extent1d::Extent1d::new(0.0, 1.5).unwrap();
        assert_eq!(
            ruling_deviation(&cubic(0.0, 2.0), past, origin, dir, reach).map(|s| s.dev),
            None
        );
        let linear = bezier(vec![[1.0, 0.0, 0.0], [1.0, 0.0, 6.0]], None);
        assert_eq!(
            ruling_deviation(&linear, unit, origin, dir, reach).map(|s| s.dev),
            Some(0.0)
        );
        // a line whose own ends stand off the vertices' chord: read on its own ends
        let off: scx_curve::Curve = scx_curve::Line::new(origin + Vec3::new(0.0, 2e-6, 0.0), dir)
            .unwrap()
            .into();
        let got = ruling_deviation(&off, unit, origin, dir, reach).unwrap();
        assert!(got.dev.abs() < 1e-15, "{got:?}");
        assert!((got.from - origin - Vec3::new(0.0, 2e-6, 0.0)).length() < 1e-15);
        let line: scx_curve::Curve = scx_curve::Line::new(origin, dir).unwrap().into();
        assert_eq!(
            ruling_deviation(&line, unit, origin, dir, reach).map(|s| s.dev),
            Some(0.0)
        );
    }

    /// t2 1221zzPU's pair on the unit cylinder about z, reach 1e-5, four distinct ends: the
    /// seam `u = 0.000015 s (1 - s)` (control points within 0.000009 of its ends' line) and
    /// the rail `u = 0.000001 + 0.1 (2 s - 1)^2`, which stays on one side of the plane through
    /// the seam's ends (y > 0) yet crosses the bowed seam twice, near s 0.4974 and 0.5026.
    /// The pair is not let through: not proved clear of the seam's slab, it is unresolved.
    /// Controls: the straight degree-one seam crossed by a rail running round the cylinder
    /// is crossed at the ruling; a rail that keeps off it is clear.
    #[test]
    fn a_bowed_seam_crossed_twice_is_not_clear() {
        let axis = Frame::WORLD;
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let reach = 1e-5;
        let seam = on_unit_cylinder([0.0, 0.000_015, -0.000_015]);
        let rail = on_unit_cylinder([0.100_001, -0.4, 0.4]);
        for s in [0.497_378_027, 0.502_621_973] {
            let (p, q) = (seam.point(s), rail.point(s));
            assert!((p - q).length() < 1e-12, "s {s}: {p:?} {q:?}");
        }
        assert!(rail.point(0.5).y > 0.0 && rail.point(0.5).y < seam.point(0.5).y);
        let got = meets(
            &axis,
            piece_of(&seam, unit),
            piece_of(&rail, unit),
            [false, false],
            reach,
        );
        assert_eq!(got, Meets::Unresolved);
        // the straight seam at y 0, x 1, z 0 to 0.01
        let straight = bezier(vec![[1.0, 0.0, 0.0], [1.0, 0.0, 0.01]], None);
        let round = |z: f64, from: f64| {
            let f = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c: scx_curve::Curve =
                scx_curve::Circle::new(f, Length::from_mm(1.0), scx_num::frame::Sense::Forward)
                    .unwrap()
                    .into();
            (
                c,
                scx_num::extent1d::Extent1d::new(from, from + 1.0).unwrap(),
            )
        };
        let (across, iv) = round(0.005, -0.5);
        let crossing = Piece {
            curve: Some((&across, iv)),
            ends: [across.point(iv.min()), across.point(iv.max())],
        };
        let got = meets(
            &axis,
            piece_of(&straight, unit),
            crossing,
            [false, false],
            reach,
        );
        let Meets::At(at) = got else {
            panic!("{got:?}");
        };
        assert!(
            (at - Point3::new(1.0, 0.0, 0.005)).length() < 1e-9,
            "{at:?}"
        );
        let (apart, iv) = round(0.005, 0.5);
        let clear = Piece {
            curve: Some((&apart, iv)),
            ends: [apart.point(iv.min()), apart.point(iv.max())],
        };
        assert_eq!(
            meets(
                &axis,
                piece_of(&straight, unit),
                clear,
                [false, false],
                reach
            ),
            Meets::Clear
        );
    }

    /// t2 1221zzQX's pair on the cylinder of radius 512 about z, `z = s`, reach 1e-5, four
    /// distinct ends: the seam `u = k (2 s - 1)`, `k` 8e-9, straight along its own chord to
    /// rounding but crossing the ruling's plane at an angle (its ends at y = -/+8.192e-6),
    /// and the rail `u = k / 4 + 0.4 (s - 0.75)^2`, which keeps to y > 0 yet crosses the seam
    /// twice, near s 0.74993 and 0.75007. The decision plane runs through the seam's own chord,
    /// so the pair is met (or unresolved), never clear. The same rail against the true ruling
    /// `u = 0` is clear.
    #[test]
    fn a_seam_leaning_across_the_ruling_plane_is_read_on_its_chord() {
        let axis = Frame::WORLD;
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let reach = 1e-5;
        let k = 8e-9;
        let seam = on_cylinder(512.0, 1.0, [-k, 2.0 * k, 0.0]);
        let rail = on_cylinder(512.0, 1.0, [0.225 + k / 4.0, -0.6, 0.4]);
        for s in [0.749_929_309_319_052_9, 0.750_070_730_680_947_1] {
            let (p, q) = (seam.point(s), rail.point(s));
            assert!((p - q).length() < 1e-11, "s {s}: {p:?} {q:?}");
        }
        assert!(rail.point(0.75).y > 0.0 && rail.point(0.75).y < seam.point(0.75).y);
        let got = meets(
            &axis,
            piece_of(&seam, unit),
            piece_of(&rail, unit),
            [false, false],
            reach,
        );
        assert!(matches!(got, Meets::At(_) | Meets::Unresolved), "{got:?}");
        let ruling = on_cylinder(512.0, 1.0, [0.0, 0.0, 0.0]);
        assert_eq!(
            meets(
                &axis,
                piece_of(&ruling, unit),
                piece_of(&rail, unit),
                [false, false],
                reach,
            ),
            Meets::Clear
        );
    }

    /// t2 1221zzRJ's displaced seam on the unit cylinder about z, reach 1e-5: vertices at
    /// (1, 0, 0) and (1, 0, 1), the curve itself (a line, and a degree-one spline) running up
    /// z from `P = ((1 - u^2) / (1 + u^2), 2 u / (1 + u^2), 0)`, `u` 3e-6, 6e-6 off the
    /// vertices; the rail `u = 1e-6 + 0.4 (s - 0.5)^2` keeps to y > 0 yet crosses that curve
    /// twice, near s 0.49776 and 0.50224. The decision plane runs through the curve's own
    /// chord, so the pair is met (or unresolved), never clear. The rail against the true
    /// ruling through the vertices is clear.
    #[test]
    fn a_seam_displaced_off_its_vertices_is_read_where_it_runs() {
        let axis = Frame::WORLD;
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let reach = 1e-5;
        let u: f64 = 3e-6;
        let p = Point3::new((1.0 - u * u) / (1.0 + u * u), 2.0 * u / (1.0 + u * u), 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let vertices = [Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)];
        let rail = on_cylinder(1.0, 1.0, [0.100_001, -0.4, 0.4]);
        for s in [0.497_763_932_022_500_2, 0.502_236_067_977_499_8] {
            let q = rail.point(s);
            assert!(
                (q - Point3::new(p.x, p.y, s)).length() < 1e-12,
                "s {s}: {q:?}"
            );
        }
        let line: scx_curve::Curve = scx_curve::Line::new(p, up).unwrap().into();
        let linear = bezier(vec![[p.x, p.y, 0.0], [p.x, p.y, 1.0]], None);
        for seam in [&line, &linear] {
            let got = meets(
                &axis,
                Piece {
                    curve: Some((seam, unit)),
                    ends: vertices,
                },
                piece_of(&rail, unit),
                [false, false],
                reach,
            );
            assert!(matches!(got, Meets::At(_) | Meets::Unresolved), "{got:?}");
        }
        let ruling: scx_curve::Curve = scx_curve::Line::new(vertices[0], up).unwrap().into();
        assert_eq!(
            meets(
                &axis,
                Piece {
                    curve: Some((&ruling, unit)),
                    ends: vertices,
                },
                piece_of(&rail, unit),
                [false, false],
                reach,
            ),
            Meets::Clear
        );
    }
}
