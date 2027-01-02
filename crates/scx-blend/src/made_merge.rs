// Written for solidcorex. Apache-2.0.
//! The pass's faces on one surface across an edge become one face (rows `PF2302`, `PF2332`):
//! the pin's fillet finish runs `boolean_post_process` over every edge of the result
//! (`check_all_edges`, solidcore-blend `fillet_executive/session/finish.rs`
//! `finish_boolean_post_process`, over solidcore-kernel `boolean/merge/p1.rs`
//! `boolean_post_process_with_notifications`), and
//! deletes each edge whose two faces lie on one surface, then each vertex the deletion leaves
//! between two edges (`DeleteTopologicalVertex`, the two curves joined). Two in-line edges
//! chamfered together (a straight side drawn as two faces, so its top edge is two edges) make
//! two chamfer faces on one plane, which the pin leaves as one face with one rail along each
//! side.
//!
//! **Which edges.** As the pin's clean-up keeps them: an edge of the input left whole (its id
//! with the ends it had) stays, and so does an edge between two of the input's faces (or
//! faces merged from them). So an edge is looked at where one of its faces is the pass's own:
//! not an input face or a piece of one (the pin's kept faces, which carry the target's face
//! mark, split pieces too). That is the blend faces ([`MadeFace`]) and also the caps, corner
//! patches and fills (row `PF2332`): a round's end cap lying on the plane of the face it runs
//! out at is that face continued (4174, a boss's foot running out at a block's front face:
//! the pin keeps one front face).
//!
//! **Planes and nets.** Both faces planes, or one or both of them NURBS surfaces of which one,
//! run on, is proved to hold the other's whole face to the records' rounding (row `PF6007`): the
//! pin's test lets one surface cover the other where each is analytic or `is_planar`, and samples
//! the cover. A round's end cap on the NURBS twin of a block lies on its end face's net run on
//! past the old edge, and is that face continued as on the plane; the face kept stays NURBS, its
//! net run on over the cap ([`net_cover`]). The pin's test also refuses an edge along the seam
//! of a closed surface, so two rounds on one cylinder stay apart where its records put a seam on
//! the edge between them (#23551, a plate's full round: 18 faces); scx's records put seams
//! elsewhere, so curved faces are left as they are until that reading is ported (partial).
//!
//! **One surface.** Two faces whose records are equal, or two analytic records of one point
//! set to the records' own rounding ([`crate::own_splits::one_point_set`]: not within the
//! zone, so planes a near-straight kink apart stay two faces; the pin's
//! `is_topological_without_growth` merges within its plane tolerance), with the same side out.
//! The higher face id goes onto the lower one's surface ([`crate::own_splits::put`], its
//! pcurves written again) and the two are merged across the edge
//! ([`scx_brep::Draft::merge_faces_across`]); the survivor is the lower id, which keeps its
//! surface, so an input face merged with a blend face keeps its own. A put or a merge that is
//! refused leaves the two faces as they are and the draft as it was, as the pin's clean-up
//! leaves an edge that is not topological: decided per edge, not a retry of the blend.
//!
//! **The vertices left.** Each end of a removed edge left between two edges has the two joined
//! ([`scx_brep::Draft::join_curves_at`]); where a join is refused the vertex stays, as the
//! pin's does when `DeleteTopologicalVertex` fails.
//!
//! **Cost.** One pass over the blend faces' edges, comparing the two surfaces' parameters; a
//! second draft and finish only where a pair merges. Every candidate's work, a declined one's
//! too, is charged to the operation's budget ([`share`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Face, FaceId, KeptUses, Refusal, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::insert::{InsertError, MadeFace};
use crate::made_corner::MadeCorner;
use crate::own_splits::{BUDGET, farther, one_point_set, put, round_off, side_alike};
use crate::pole_fault::unfinished;

/// `out` (the pass's result from `input`, with `changes`) with its blend faces on one surface
/// merged across the edges between them (module docs), the changes carried on and `made`
/// naming each merged face by its survivor. Unchanged where no pair merges.
///
/// # Errors
///
/// [`InsertError::Finish`] where the merged draft does not finish, [`InsertError::Exhausted`]
/// where `budget`, the operation's, runs out, and [`InsertError::Stopped`].
pub(crate) fn merged(
    input: &Brep,
    out: Brep,
    changes: Changes,
    (made, corners): (&mut [MadeFace], &mut [MadeCorner]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), InsertError> {
    // the pass's own faces: every face of `out` that is not an input face or a piece of one
    // (the pin's kept faces carry the target's face mark, split pieces too): blend faces,
    // caps, corner patches and fills
    let kept = |f: FaceId| {
        input.face(f).is_some() || changes.faces.split.iter().any(|s| s.pieces.contains(&f))
    };
    let blend: BTreeSet<FaceId> = out.faces().map(Face::id).filter(|&f| !kept(f)).collect();
    let mut cands: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in &blend {
        let Some(face) = out.face(f) else {
            continue;
        };
        for u in face.uses() {
            let e = u.edge();
            // an input edge left whole stays (the pin's kept edges)
            let whole = input.edge(e.id()).is_some_and(|i| i.ends() == e.ends());
            let mut fins = e.fins();
            if let (Some(a), Some(b), None, false) = (fins.next(), fins.next(), fins.next(), whole)
                && a.face != b.face
            {
                cands.insert(e.id());
            }
        }
    }
    if cands.is_empty() {
        return Ok((out, changes));
    }
    let mut draft = out.edit();
    // the faces of this pass's blend, as merges leave them
    let mut ours = blend;
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // each merged face's surface, a flat NURBS one run on over the faces it took
    let mut grown: BTreeMap<FaceId, Surface> = BTreeMap::new();
    for e in cands {
        let Some((ends, a, b)) = draft.edge(e).and_then(|edge| {
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) => Some((edge.ends(), a, b)),
                _ => None,
            }
        }) else {
            continue;
        };
        let (lo, hi) = (a.face.min(b.face), a.face.max(b.face));
        if lo == hi || !(ours.contains(&lo) || ours.contains(&hi)) {
            continue;
        }
        // a live face keeps the surface it has in `out`: a survivor keeps its own
        let (Some(fl), Some(fh)) = (out.face(lo), out.face(hi)) else {
            continue;
        };
        let (sl, sh) = (fl.surface(), fh.surface());
        // planes only: the pin keeps two rounds on one cylinder apart where its seam test
        // (`is_topological`: no edge along a closed surface's seam) holds them, which turns on
        // where its records put their seams (#23551: a plate's full round, 18 faces); that
        // reading is not ported, so curved faces stay as they are (partial). A net that closes on
        // itself is left for the same reason; another may take a face proved to stand on it run
        // on (row `PF6007`)
        let (cover, bound) = match (sl, sh) {
            (Surface::Plane(_), Surface::Plane(_)) if sl == sh => (sl.clone(), None),
            (Surface::Plane(_), Surface::Plane(_)) => match one_point_set(fl, fh, sl, sh) {
                Some(round_off)
                    if share(budget, BUDGET, cx.stop, |own| {
                        side_alike(fh, sh, sl, own, cx)
                    })? =>
                {
                    (sl.clone(), Some(round_off.zone()))
                }
                _ => continue,
            },
            (Surface::Plane(_) | Surface::Nurbs(_), Surface::Plane(_) | Surface::Nurbs(_)) => {
                // the two as they stand in the draft, over what earlier merges gave them
                let now = [(lo, sl), (hi, sh)].map(|(f, s)| grown.get(&f).unwrap_or(s));
                let region = draft.face(hi).and_then(Face::uv_box);
                match net_cover([fl, fh], now, region, budget, cx)? {
                    Some((cover, bound)) => (cover, Some(bound)),
                    None => continue,
                }
            }
            _ => continue,
        };
        let before = draft.clone();
        // the lower face goes on its own surface run on over the other: the same points at the
        // same parameters, so its pcurves stand
        let put_on = draft
            .edit_face(lo, |rec| rec.surface = cover.clone())
            .is_some()
            && match bound {
                None => true,
                Some(by) => share(budget, BUDGET, cx.stop, |own| {
                    put(&mut draft, hi, &(cover.clone(), by), own, cx).is_some()
                })?,
            };
        let joined = put_on
            .then(|| draft.merge_faces_across(e, &BTreeSet::new(), cx.doc).ok())
            .flatten();
        let Some(m) = joined else {
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            draft = before;
            continue;
        };
        // a face merged with an input face is the input face continued (the pin's kept faces)
        if ours.contains(&m.survivor) && ours.contains(&m.absorbed) {
            ours.remove(&m.absorbed);
        } else {
            ours.remove(&m.survivor);
            ours.remove(&m.absorbed);
        }
        into.insert(m.absorbed, m.survivor);
        grown.insert(m.survivor, cover);
        for v in ends {
            if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
                let _kept = draft.join_curves_at(v, cx.doc);
            }
        }
    }
    if into.is_empty() {
        return Ok((out, changes));
    }
    survivors(&into, made, corners);
    let (body, next) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    let changes = changes.then(next, &body, |o| o);
    Ok((body, changes))
}

/// Every face of `made` and `corners` that a merge took named by the one it went `into`.
fn survivors(into: &BTreeMap<FaceId, FaceId>, made: &mut [MadeFace], corners: &mut [MadeCorner]) {
    let of_corners = corners.iter_mut().flat_map(|c| c.faces.iter_mut());
    for face in made.iter_mut().map(|m| &mut m.face).chain(of_corners) {
        while let Some(&s) = into.get(face) {
            *face = s;
        }
    }
}

/// What `work` gives on an allowance of its own: `cap` units, or what `budget` has left where
/// that is less. A merge is optional, so work that needs more than `cap` is the pair's to decline;
/// whatever it did, declined, stopped or not, is charged to `budget`, whose own end is the caller's. The
/// request that passes `cap` is for work not done, so where `budget` has more than `cap`, no more is charged.
///
/// # Errors
///
/// [`InsertError::Exhausted`] where `budget` runs out, [`InsertError::Stopped`] where `stop` is
/// set, also where both hold.
pub(crate) fn share<T>(
    budget: &mut Budget,
    cap: u64,
    stop: &Stop,
    work: impl FnOnce(&mut Budget) -> T,
) -> Result<T, InsertError> {
    let left = budget.remaining();
    let mut own = Budget::new(cap.min(left));
    let got = work(&mut own);
    // past what `budget` had left exactly where that, and not a smaller `cap`, ended the work
    let used = if cap < left {
        own.used().min(cap)
    } else {
        own.used()
    };
    // paid on every way out; the stop is the answer before the budget's end
    let paid = budget.charge(used);
    stop.check().map_err(|_| InsertError::Stopped)?;
    paid.map_err(InsertError::Exhausted)?;
    Ok(got)
}

/// The surface faces `lo` and `hi` of `out` go on where one of them is a NURBS surface (row
/// `PF6007`), and the proved bound of `hi`'s distance from it: `now`, the one `lo` is on, run on
/// over `region`, `hi`'s uv box on its own surface `over`
/// ([`Surface::continued_along`]). `None` where `over` is not proved to stand on it over that
/// whole region to three times the records' own rounding ([`round_off`]) with the same side out.
///
/// Both surfaces, and the region, are the ones the faces have in the draft, what earlier merges
/// gave them included, and the two are compared as they are: no plane is read off either (row
/// `PF6194`). Only a merge onto a face that is a plane already takes a net's face to an analytic
/// one, so it is asked under [`Cx::promotes`] alone.
///
/// # Errors
///
/// Those of [`share`].
fn net_cover(
    [lo, hi]: [Face<'_>; 2],
    [now, over]: [&Surface; 2],
    region: Option<Extent2d>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Surface, Length)>, InsertError> {
    if matches!(now, Surface::Plane(_)) && !cx.promotes() {
        return Ok(None);
    }
    let (Some((_, round_off)), Some(region)) = (round_off(lo, hi), region) else {
        return Ok(None);
    };
    let within = 3.0 * round_off.zone().mm();
    // not proved, or [`BUDGET`]'s work spent: the two stay two faces
    share(budget, BUDGET, cx.stop, |own| {
        let on = now.continued_along(over, &region, within, own, cx.stop);
        on.ok()
            .flatten()
            .map(|c| (c.surface, Length::from_mm(c.apart)))
    })
}

/// The share of the resolution two nets of one surface may be apart by, certified: what the body
/// layer moves an edge with no recorded accuracy by where it joins two curves of one place. The
/// bound counts the comparison's own rounding, a few hundred ulps of the farthest coordinate, so
/// the limit is not one in ulps.
const ONE_NET: f64 = 1e-3;

/// How far two nets of one surface may be apart (mm) in a body of the resolution `zone`.
pub(crate) fn one_net(zone: f64) -> f64 {
    ONE_NET * zone
}

/// How narrow, in shares of the move, a use's lift is searched where it straddles the room it has
/// to leave: a choice of method, the bound holds at any width.
const ROOM_WIDTH: f64 = 0.25;

/// Faces of a body on nets of one surface, and the one net that goes on over them all: the first
/// face's ([`OneNet::of`], row `PF7670`).
#[derive(Debug, Clone)]
pub struct OneNet {
    /// The first face's net, run on over the others' domains.
    net: Surface,
    /// How far, at most, each face's own net lies from it over the face.
    apart: BTreeMap<FaceId, f64>,
}

impl OneNet {
    /// The net of the first of `faces` run on over the others, where each face's own net, the
    /// first's too, is proved to be it at the same parameters over that whole face, to
    /// [`ONE_NET`] of the resolution ([`NurbsSurface::apart_over`]). Each is
    /// compared as `body` holds it, however many there are, so no move adds to another.
    ///
    /// `None` where that is not proved, or a use or an edge of the faces may have no room for the
    /// move: a record less than the resolution, or none, allows a trim a whole resolution, and its
    /// lift, measured, has to leave the move free. One that states more grows by the move instead.
    #[must_use]
    pub fn of(body: &Brep, faces: &[FaceId]) -> Option<Self> {
        let zone = body.resolution().zone().mm();
        let nets = faces
            .iter()
            .map(|&f| {
                let face = body.face(f)?;
                let Surface::Nurbs(n) = face.surface() else {
                    return None;
                };
                Some((face, n, face.uv_box()?))
            })
            .collect::<Option<Vec<_>>>()?;
        let (_, first, _) = nets.first()?;
        let to = nets
            .iter()
            .fold(first.domain(), |to, (_, n, _)| to.union(n.domain()));
        let net = first.extended(to).ok()?;
        let mut apart = BTreeMap::new();
        for (face, own, over) in nets {
            let gap = net.apart_over(own, over)?;
            if gap > one_net(zone) || !face.uses().all(|u| has_room_alone(u, gap, zone)) {
                return None;
            }
            apart.insert(face.id(), gap);
        }
        let net = Surface::Nurbs(Arc::new(net));
        Some(Self { net, apart })
    }

    /// `net` for `faces` of `body`, where each face's own net is proved to be it at the same
    /// parameters over that whole face, either's copies past a cut too, on [`OneNet::of`]'s terms;
    /// `None` where one is not (row `PF9081`).
    // perf: one comparison of nets a face, and one lift measured for each use that states no gap
    pub(crate) fn on(
        body: &Brep,
        net: &Arc<NurbsSurface<3>>,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> Option<Self> {
        let zone = body.resolution().zone().mm();
        let mut apart = BTreeMap::new();
        for f in faces {
            let face = body.face(f)?;
            let Surface::Nurbs(own) = face.surface() else {
                return None;
            };
            let gap = net.apart_repeating(own, reached(face)?)?;
            if gap > one_net(zone) || !face.uses().all(|u| has_room_alone(u, gap, zone)) {
                return None;
            }
            apart.insert(f, gap);
        }
        let net = Surface::Nurbs(Arc::clone(net));
        Some(Self { net, apart })
    }

    /// [`OneNet::on`] on the caller's `budget` and `stop`, each face compared over the box given with
    /// it, which holds the face and all of its uses' images. `None` too for a net with a period and for
    /// two nets that take too long to compare ([`apart_paid`]). A budget spent or a stop is an error, and
    /// not a face that is not proved to be on the net.
    ///
    /// # Errors
    ///
    /// A spent budget, for each face the comparison of the nets, and for each of its uses the points of
    /// its curves and what its lift takes to measure; and a stop.
    pub(crate) fn on_over(
        body: &Brep,
        net: &Arc<NurbsSurface<3>>,
        faces: &[(FaceId, Extent2d)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let zone = body.resolution().zone().mm();
        let mut apart = BTreeMap::new();
        for &(f, over) in faces {
            let Some(face) = body.face(f) else {
                return Ok(None);
            };
            let Surface::Nurbs(own) = face.surface() else {
                return Ok(None);
            };
            let gap = apart_paid([net, own], over, budget, stop)?;
            let Some(gap) = gap.filter(|&g| g <= one_net(zone)) else {
                return Ok(None);
            };
            for u in face.uses() {
                stop.check()?;
                budget.charge(1 + use_points(u))?;
                if !has_room(u, gap, zone, budget, stop)? {
                    return Ok(None);
                }
            }
            apart.insert(f, gap);
        }
        let net = Surface::Nurbs(Arc::clone(net));
        Ok(Some(Self { net, apart }))
    }

    /// The one net.
    #[must_use]
    pub const fn net(&self) -> &Surface {
        &self.net
    }

    /// The faces put on the one net in `draft`, an edit of the body they were read from: their
    /// pcurves stand, and what their uses' and edges' records state grows by the move. `None`,
    /// with the draft unchanged, where the draft no longer has them.
    #[must_use]
    pub fn put(&self, draft: &mut scx_brep::Draft) -> Option<()> {
        let mut trial = draft.clone();
        let put = self.put_in_place(&mut trial, |_| true, &mut |_| Ok(()));
        put.ok().flatten()?;
        *draft = trial;
        Some(())
    }

    /// [`OneNet::put`] for those of the faces that `which` holds of, on `draft` itself: where it is
    /// `None` or an error, the draft is part changed and is to be dropped. `pay` is told each step
    /// before it is taken.
    ///
    /// # Errors
    ///
    /// `pay`'s, for each face, each of its uses and each edge of theirs.
    pub(crate) fn put_in_place(
        &self,
        draft: &mut scx_brep::Draft,
        which: impl Fn(FaceId) -> bool,
        pay: &mut impl FnMut(u64) -> Result<(), InsertError>,
    ) -> Result<Option<()>, InsertError> {
        let mut edges: BTreeMap<EdgeId, f64> = BTreeMap::new();
        for (&f, &apart) in &self.apart {
            pay(1)?;
            if !which(f) {
                continue;
            }
            let Some(face) = draft.face(f) else {
                return Ok(None);
            };
            let loops = &face.record().loops;
            pay(loops.iter().map(|l| 1 + l.uses.len() as u64).sum())?;
            let mut loops = loops.clone();
            for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
                let Some(bound) = moved(u.bound.as_ref(), apart) else {
                    return Ok(None);
                };
                u.bound = bound;
                let most = edges.entry(u.edge).or_insert(0.0);
                *most = most.max(apart);
            }
            let put = draft.edit_face(f, |rec| {
                rec.surface = self.net.clone();
                rec.loops = loops;
            });
            if put.is_none() {
                return Ok(None);
            }
        }
        for (e, apart) in edges {
            pay(1)?;
            let Some(geom) = draft.edge_mut(e) else {
                return Ok(None);
            };
            let Some(accuracy) = moved(geom.accuracy.as_ref(), apart) else {
                return Ok(None);
            };
            geom.accuracy = accuracy;
        }
        Ok(Some(()))
    }
}

/// A box holding the face's region and all of every use's image in uv, whose records state a
/// distance from the net over the whole use: [`Face::uv_cover`], and on a side of it where a use is
/// not proved within ([`UseGeom::stays`]), that use's own enclosure.
// perf: the uses' stored numbers read once a side, an enclosure where they pass it
fn reached(face: Face<'_>) -> Option<Extent2d> {
    let cover = face.uv_cover()?;
    let mut all = cover;
    for u in face.uses() {
        let within = |axis, lo, hi| {
            let g = u.geom();
            g.stays(axis, lo, true) && g.stays(axis, hi, false)
        };
        if within(ParamAxis::U, cover.x_min(), cover.x_max())
            && within(ParamAxis::V, cover.y_min(), cover.y_max())
        {
            continue;
        }
        let image = match u.geom() {
            UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
            }
        }?;
        all = all.union(image);
    }
    Some(all)
}

/// A record once a face of its entity has moved by up to `apart`: what it states grows by that; one
/// that states nothing stays, and the allowance it leaves was shown to have the room
/// ([`has_room`]).
#[expect(clippy::option_option, reason = "no record, or no accuracy that wide")]
fn moved(rec: Option<&Arc<Recorded>>, apart: f64) -> Option<Option<Arc<Recorded>>> {
    match rec {
        Some(r) if r.stated().is_some() => {
            Some(Some(Arc::new(farther(r, Length::from_mm(apart))?)))
        }
        rec => Some(rec.cloned()),
    }
}

/// How far the net `b` lies from `a` at any parameter of `region`, at most
/// ([`NurbsSurface::apart_over`]), paid before it is read. `None` where there is no bound, and where the
/// grid the two nets' knots make together takes more than [`BUDGET`]'s work ([`comparison`]): a
/// comparison is not stopped once begun. The limit is on the priced common grid alone: the scan and the
/// sort of the knots and the comparison of lines have none, and grow with the nets.
///
/// # Errors
///
/// A spent `budget`, for the numbers of both nets and then for the comparison; and a stop.
pub(crate) fn apart_paid(
    [a, b]: [&NurbsSurface<3>; 2],
    region: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    stop.check()?;
    for n in [a, b] {
        let knots = n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len();
        budget.charge((n.points().points().len() + knots) as u64)?;
    }
    let Some(work) = comparison([a, b], region) else {
        return Ok(None);
    };
    budget.charge(work)?;
    Ok(a.apart_over(b, region))
}

/// The work of comparing two nets over `region`, a unit for each control point made; `None` for a grid
/// of more than [`BUDGET`].
///
/// Each net is cut into a patch for each cell of the grid that the knots of both make, whatever each has
/// of its own: `n` spans along u against `n` along v are `n^2` cells. Rational ones are multiplied, cell
/// by cell. Two polynomial ones with the same knots one way are compared line by line instead, in work
/// that grows as their own numbers do, so that is not limited.
fn comparison([a, b]: [&NurbsSurface<3>; 2], region: Extent2d) -> Option<u64> {
    let rational = a.is_rational() || b.is_rational();
    let (mut cells, mut patch, mut lines) = (1_u64, 1_u64, false);
    for (axis, over) in [
        (ParamAxis::U, region.x_interval()),
        (ParamAxis::V, region.y_interval()),
    ] {
        let [ka, kb] = [a, b].map(|n| inside(n.knots(axis), over));
        let degree = a.degree(axis).max(b.degree(axis)) as u64;
        // what each has at the ends of the region is the same there: both end at them
        if !rational && a.degree(axis) == b.degree(axis) && ka == kb {
            lines = true;
        }
        let mut breaks = [ka, kb].concat();
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        cells = cells.checked_mul(breaks.len() as u64 + 1)?;
        patch = patch.checked_mul(degree + 1)?;
    }
    let one = if rational {
        patch.checked_mul(patch.checked_add(4)?)?
    } else {
        patch
    };
    let grid = cells.checked_mul(one)?.checked_mul(2)?;
    (lines || grid <= BUDGET).then_some(grid)
}

/// The knots of a sorted run strictly inside `over`.
fn inside(knots: &[f64], over: Extent1d) -> &[f64] {
    let from = knots.partition_point(|&t| t <= over.min());
    let to = knots.partition_point(|&t| t < over.max());
    knots.get(from..to).unwrap_or(&[])
}

/// How many stored points the curves of the use `u` have, its own, seen through a chart or not, and its
/// edge's.
fn use_points(u: Use<'_>) -> u64 {
    let on = |c: &Curve| match c {
        Curve::Nurbs(n) => n.points().len(),
        _ => 0,
    };
    let edge = match u.edge().shape() {
        EdgeShape::Curve { curve, .. } => on(curve),
        EdgeShape::Collapsed => 0,
    };
    pcurve_points(u.geom()) + edge as u64
}

/// How many stored points the pcurve of a use has, its own or those of the curve seen through a chart.
pub(crate) fn pcurve_points(g: &UseGeom) -> u64 {
    let UseGeom::Pcurve { curve, .. } = g else {
        return 0;
    };
    let points = match curve {
        Curve2::Nurbs(n) => n.points().len(),
        Curve2::OnChart(c) => match c.curve() {
            Curve::Nurbs(n) => n.points().len(),
            _ => 0,
        },
        _ => 0,
    };
    points as u64
}

/// [`has_room`] on an allowance of its own: a use that is not decided in it has none.
fn has_room_alone(u: Use<'_>, apart: f64, zone: f64) -> bool {
    has_room(u, apart, zone, &mut Budget::new(BUDGET), &Stop::new()).unwrap_or(false)
}

/// Whether the use `u` still lies within what it and its edge are allowed once its face moves by up
/// to `apart` ([`room_for`]).
///
/// # Errors
///
/// Those of [`room_for`].
fn has_room(
    u: Use<'_>,
    apart: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let edge = u.edge();
    let states =
        [u.bound(), edge.accuracy()].map(|r| r.and_then(Recorded::stated).map(|a| a.length().mm()));
    let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
        (edge.shape(), u.geom())
    else {
        return Ok(apart == 0.0);
    };
    room_for(
        apart,
        zone,
        states,
        (u.face().surface(), pc, curve, interval),
        budget,
        stop,
    )
}

/// Whether a trim whose use and edge state `states` keeps within what each allows once its surface
/// moves by up to `apart`. A record of the resolution `zone` or more grows with the move
/// ([`moved`]); a smaller one, or none, allows a whole resolution before and after, and then the
/// lift itself has to leave the move free; one not measured in [`BUDGET`]'s work has no room.
///
/// # Errors
///
/// Those of [`share`]: `budget` spent before that, and a stop.
// perf: one lift measured for each use without such a record, on open net faces side by side alone.
fn room_for(
    apart: f64,
    zone: f64,
    states: [Option<f64>; 2],
    (surface, pcurve, curve, over): (&Surface, &Curve2, &Curve, &Extent1d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let grows = |a: Option<f64>| a.is_some_and(|a| a >= zone);
    if apart == 0.0 || states.into_iter().all(grows) {
        return Ok(true);
    }
    let aim = scx_surface::Aim::Decide {
        allowance: (zone - apart).max(0.0),
        width: ROOM_WIDTH * apart,
    };
    share(budget, BUDGET, stop, |own| {
        scx_surface::pcurve_edge_gap(surface, pcurve, curve, over, aim, own, stop)
            .is_ok_and(|lift| round_up(lift.upper() + apart) <= zone)
    })
}

/// Row `PF2489`: each plain Join's rib (an edge of `joined`) between two faces on one shared
/// net (geom's group, [`crate::geom`]: the same surface by construction, the one `Arc`, never
/// a comparison of records), or between two faces of one planar group on its one plane (row
/// `PF2540`: both faces name the group, `planar`) or of one round group on its one closed form
/// (row `PF7072`, named there too), removed, the two faces merged across it
/// ([`scx_brep::Draft::merge_faces_across`]) and each end of the rib left between two edges
/// joined, as [`merged`] does after its merges: on the curve the two share with the faces'
/// pcurves running on ([`scx_brep::Draft::join_edges_at`]) where they do, else with the
/// faces' pcurves written anew ([`scx_brep::Draft::join_curves_at`]); `made`
/// names each merged face by its survivor. The pass resolves each use of an edge it leaves
/// as it is once, and a joined curve's gap under the operation's proofs
/// ([`scx_brep::Draft::join_curves_at_kept`], row PF3842). A merge the draft refuses leaves
/// the two faces as they are (decided per rib, as the pin's clean-up leaves an edge it cannot
/// delete; not a retry of the blend), as does a join refused at a vertex, but for one the budget
/// does not cover.
pub(crate) fn across_shared_nets(
    draft: &mut scx_brep::Draft,
    joined: &[EdgeId],
    planar: &[(EdgeId, (usize, usize))],
    made: &mut [MadeFace],
    corners: &mut [MadeCorner],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    // each face's uses as the joins resolved them ([`scx_brep::Draft::join_curves_at_kept`])
    let mut kept: BTreeMap<FaceId, KeptUses> = BTreeMap::new();
    for &e in joined {
        if !seen.insert(e) {
            continue;
        }
        let Some((ends, a, b)) = draft.edge(e).and_then(|edge| {
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(a), Some(b), None) if a.face != b.face => Some((edge.ends(), a.face, b.face)),
                _ => None,
            }
        }) else {
            continue;
        };
        // a planar or round group's two faces (rows PF2540, PF7072): both ended on this rib,
        // as members of one group, each on the group's one surface
        let one_group = || {
            let mut of = planar.iter().filter(|(r, _)| *r == e).map(|(_, g)| *g);
            matches!((of.next(), of.next(), of.next()), (Some(x), Some(y), None) if x == y)
        };
        let one_net = match (
            draft.face(a).map(|f| f.surface().clone()),
            draft.face(b).map(|f| f.surface().clone()),
        ) {
            (Some(Surface::Procedural(p)), Some(Surface::Procedural(q))) => Arc::ptr_eq(&p, &q),
            (Some(p), Some(q)) => p == q && one_group(),
            _ => false,
        };
        if !one_net {
            continue;
        }
        let Ok(m) = draft.merge_faces_across(e, &BTreeSet::new(), cx.doc) else {
            continue;
        };
        into.insert(m.absorbed, m.survivor);
        // the survivor holds the absorbed face's uses on the same surface; the merge changes
        // no edge it keeps (row PF3842)
        if let Some(a) = kept.remove(&m.absorbed) {
            kept.entry(m.survivor)
                .or_insert_with(|| KeptUses::under(cx.settings.proofs))
                .put_back(a);
        }
        for v in ends {
            if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
                // perf: the pcurves running on are joined as they stand; only a join whose
                // pcurves do not (refused for that, the draft unchanged) writes the faces'
                // loops again, the one route the pin has, each use resolved once over the
                // pass where its edge stays as it is (row PF3842)
                if let Ok(j) = draft.join_edges_at(v, &BTreeSet::new(), cx.doc) {
                    for k in kept.values_mut() {
                        k.forget(j.survivor);
                        k.forget(j.absorbed);
                    }
                } else if let Err(Refusal::Exhausted(x)) =
                    draft.join_curves_at_kept(v, cx.doc, cx.settings.proofs, &mut kept, budget)
                {
                    return Err(InsertError::Exhausted(x));
                }
            }
        }
    }
    survivors(&into, made, corners);
    Ok(())
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod room_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_curve::{Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Plane;

    use super::*;

    /// A trim 9.997e-6 mm off its edge, allowed 1e-5 by no record, has no room for its face to
    /// move by 6e-9 mm: it would stand past what no record allows. One a little nearer has, and so
    /// has one whose use and edge both state more, as those grow.
    #[test]
    fn a_trim_near_its_allowance_has_no_room_to_move() {
        let (zone, apart) = (1e-5, 6e-9);
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(world));
        let trim = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let room = |lift: f64, states: [Option<f64>; 2]| {
            let edge = Curve::Line(Line::new(Point3::new(0.0, 0.0, lift), Vec3::X).unwrap());
            let on = (&plane, &trim, &edge, &over);
            // a halt is no answer
            let halted = |budget, stop: &Stop| {
                room_for(apart, zone, states, on, &mut Budget::new(budget), stop)
            };
            let stop = Stop::new();
            let room = halted(BUDGET, &stop).unwrap();
            if !states.iter().all(|a| a.is_some_and(|a| a >= zone)) {
                assert!(matches!(halted(0, &stop), Err(InsertError::Exhausted(_))));
                stop.set();
                assert!(matches!(halted(BUDGET, &stop), Err(InsertError::Stopped)));
            }
            room
        };
        assert!(!room(9.997e-6, [None, None]));
        assert!(room(9.99e-6, [None, None]));
        assert!(!room(9.997e-6, [Some(2e-5), None]));
        assert!(!room(9.997e-6, [Some(1e-6), Some(2e-5)]));
        assert!(room(9.997e-6, [Some(2e-5), Some(2e-5)]));
    }

    /// A face that passes the cut of its closed net a little, with the knots from `2^34` too, is
    /// compared with another net past the cut too: its uses run there, and what they state grows by
    /// the bound.
    #[test]
    fn a_face_a_little_past_the_cut_is_compared_over_all_its_uses() {
        use scx_nurbs_surface::NurbsSurface;
        let far = scx_num::fmath::powi(2.0, 34);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, far, -far] {
                let passing =
                    |past, bow| crate::own_plane::tests::passing([8.0; 3], axis, base, past, bow);
                let past = 1.0 / 128.0;
                let (flat, id) = passing(past, 0.0);
                let Surface::Nurbs(n) = flat.face(id).unwrap().surface() else {
                    panic!("a net")
                };
                let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).clone());
                let open = Arc::new(NurbsSurface::new(u, v, n.points().clone(), None).unwrap());
                let gap = |past, bow| {
                    let (body, id) = passing(past, bow);
                    let face = body.face(id).unwrap();
                    let Surface::Nurbs(own) = face.surface() else {
                        panic!("a net")
                    };
                    open.apart_repeating(own, reached(face).unwrap()).unwrap()
                };
                let what = format!("{axis:?} from {base}");
                assert!(gap(past, 0.0) < 1e-8, "{what}");
                assert!(gap(past, 1e-3) > 1e-4, "{what}, bowed");
            }
        }
    }
}
