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
//! **Beside the seam steps** ([`crate::seam_pieces`]). This one takes out edges between two
//! faces on one surface, and runs first. The other two turn the own seam of a closed face,
//! which no merge can take out: one off a chain it splits, before the blend, the other off an
//! end that was refused, after it. Both work on the body this step leaves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Cert, Claim, Recorded};
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::certificate::{Analytic, Proof, on_analytic};

use crate::corner::{BlendOptions, EdgeTurn};
use crate::plan::BlendAsk;
use crate::{Chamfer, Size};

/// The pieces and points one spline face's proof and its pcurves may take.
const BUDGET: u64 = 1 << 20;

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
}

/// The relative rounding within which two analytic records of one surface agree (64 ulps
/// of the farthest coordinate): their numbers are each computed from one profile, by other
/// routes.
const ROUND_OFF: f64 = 64.0 * f64::EPSILON;

/// [`Clean`] for `asks` on `body`; `None` where no split comes out (module docs).
pub(crate) fn out(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<Clean> {
    let constant = |a: &BlendAsk| matches!(a.size, Size::Radius(_) | Size::ChordWidth(_));
    let chamfer = |a: &BlendAsk| matches!(a.size, Size::Chamfer(Chamfer::Equal(_)));
    if !opts.setbacks.is_empty() {
        return None;
    }
    let rounds = asks.iter().all(constant);
    if !rounds && !asks.iter().all(chamfer) {
        return None;
    }
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut ends: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &e in &picks {
        for v in body.edge(e)?.ends() {
            *ends.entry(v).or_default() += 1;
        }
    }
    ends.retain(|_, n| *n >= 2);
    // equal chamfers only on a ruling split in two (module docs), decided before any merge
    let cones = !rounds;
    if cones && !ends.keys().all(|&v| ruling_split(body, v, &picks)) {
        return None;
    }
    // the edges not asked at each, `None` where one of them is an edge of the solid
    let mut splits: BTreeMap<VertexId, Option<Vec<EdgeId>>> = BTreeMap::new();
    let mut covers = Covers::default();
    for &v in ends.keys() {
        splits.insert(v, splits_at(body, v, &picks, cones, &mut covers, cx));
    }
    let mut at: BTreeSet<VertexId> = splits
        .iter()
        .filter(|(_, s)| s.is_some())
        .map(|(v, _)| *v)
        .collect();
    for _ in 0..2 {
        let free = free_at(body, &splits, &at);
        if free.is_empty() {
            return None;
        }
        let kept: BTreeSet<EdgeId> = body
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|e| !free.contains(e))
            .collect();
        let mut draft = body.edit();
        let beside: BTreeSet<FaceId> = free
            .iter()
            .filter_map(|e| body.edge(*e))
            .flat_map(|e| e.fins().map(|f| f.face))
            .collect();
        for (face, cover) in covers.0.iter().filter(|(f, _)| beside.contains(f)) {
            put(&mut draft, *face, cover, cx)?;
        }
        draft.merge_faces(&kept, cx.doc).ok()?;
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
            return joined(draft, asks, &opts.edge_turns, &at, cx);
        }
        for v in held {
            at.remove(&v);
        }
    }
    None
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
fn splits_at(
    body: &Brep,
    v: VertexId,
    picks: &BTreeSet<EdgeId>,
    cones: bool,
    covers: &mut Covers,
    cx: &Cx<'_>,
) -> Option<Vec<EdgeId>> {
    let mut out = Vec::new();
    for e in body.vertex(v)?.edges() {
        if picks.contains(&e.id()) || own_seam(e.fins()) {
            continue;
        }
        let mut faces = e.fins().map(|f| body.face(f.face));
        let (Some(Some(a)), Some(Some(b)), None) = (faces.next(), faces.next(), faces.next())
        else {
            return None;
        };
        let cone = |f: &Face<'_>| matches!(f.surface(), Surface::Cone(_));
        if cones && !(cone(&a) && cone(&b)) {
            return None;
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
            return None;
        }
        if !covers.one(body, a, b, cx) {
            return None;
        }
        out.push(e.id());
    }
    Some(out)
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
#[derive(Default)]
struct Covers(BTreeMap<FaceId, (Surface, Length)>);

impl Covers {
    /// Whether the faces at a split are on one surface, each as it is or as covered; a cover
    /// found for that is kept.
    fn one(&mut self, body: &Brep, a: Face<'_>, b: Face<'_>, cx: &Cx<'_>) -> bool {
        let now = |f: Face<'_>| {
            self.0
                .get(&f.id())
                .map_or_else(|| f.surface(), |(s, _)| s)
                .clone()
        };
        let (sa, sb) = (now(a), now(b));
        if sa == sb {
            return true;
        }
        // two analytic records of one point set written on other frames (a revolve's collinear
        // profile pieces: two cones of one apex and half-angle, row PF1290): `b` is put on
        // `a`'s surface where the two have the same side out. One point set to the rounding
        // of the records' own numbers, not within the zone: two planes a near-straight kink
        // apart are two faces, and the kink stays an edge
        if let Some(round_off) = one_point_set(a, b, &sa, &sb)
            && side_alike(b, &sb, &sa, cx)
        {
            let cover = (sa.clone(), round_off.zone());
            if put(&mut body.edit(), b.id(), &cover, cx).is_some() {
                self.0.insert(b.id(), cover);
                return true;
            }
        }
        for (f, own, to) in [(a, &sa, &sb), (b, &sb, &sa)] {
            if !matches!(own, Surface::Nurbs(_)) {
                continue;
            }
            let Some(bound) = lies_on(f, to, cx) else {
                continue;
            };
            let cover = (to.clone(), bound);
            if put(&mut body.edit(), f.id(), &cover, cx).is_some() {
                self.0.insert(f.id(), cover);
                return true;
            }
        }
        false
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
    let over = a.bounding_box()?.union(b.bounding_box()?);
    let far = over
        .max_distance_to_point(Point3::new(0.0, 0.0, 0.0))
        .max(1.0);
    let round_off = Resolution::new(Length::from_mm(ROUND_OFF * far))?;
    scx_surface::same_surface(sa, sb, &over, round_off).then_some(round_off)
}

/// Whether face `f`, on `own`, has the same side out as `to` where `to` meets it: their
/// normals at the middle of `f`'s box and its foot on `to` point one way.
pub(crate) fn side_alike(f: Face<'_>, own: &Surface, to: &Surface, cx: &Cx<'_>) -> bool {
    let side = [Approach::Above; 2];
    let Some(mid) = f.uv_box().map(|r| r.evaluate(0.5, 0.5)) else {
        return false;
    };
    let Ok(foot) = to.invert(
        own.point(mid),
        None,
        None,
        &mut Budget::new(BUDGET),
        cx.stop,
    ) else {
        return false;
    };
    match (own.normal(mid, side), to.normal(foot.foot().at, side)) {
        (Some(n), Some(m)) => n.as_vec().dot(m.as_vec()) > 0.0,
        _ => false,
    }
}

/// The proved bound of the distance of spline face `f` from `to`, where it is within the
/// approximation tolerance of it and has the same side out.
fn lies_on(f: Face<'_>, to: &Surface, cx: &Cx<'_>) -> Option<Length> {
    let kind = Analytic::of(to)?;
    let region = f.uv_box()?;
    let Surface::Nurbs(piece) = f.surface().restrict(region).ok()? else {
        return None;
    };
    let tol = Accuracy::new(cx.doc.resolution().approx())?;
    let mut budget = Budget::new(BUDGET);
    let Proof::Proved { bound } = on_analytic(&piece, &kind, tol, &mut budget, cx.stop).ok()?
    else {
        return None;
    };
    let (mid, side) = (region.evaluate(0.5, 0.5), [Approach::Above; 2]);
    let foot = to
        .invert(f.surface().point(mid), None, None, &mut budget, cx.stop)
        .ok()?;
    let (n, m) = (
        f.surface().normal(mid, side)?,
        to.normal(foot.foot().at, side)?,
    );
    (n.as_vec().dot(m.as_vec()) > 0.0).then_some(bound)
}

/// Puts `face` on the surface that covers it in `draft`: its edges' records first (the
/// edges it has in `draft`), then its pcurves written again. `None`, with the draft part
/// changed, where an edge's curve stands off the surface by more than its reach.
pub(crate) fn put(
    draft: &mut Draft,
    face: FaceId,
    (surface, bound): &(Surface, Length),
    cx: &Cx<'_>,
) -> Option<()> {
    let edges: BTreeSet<EdgeId> = draft
        .face(face)?
        .uses()
        .filter_map(|u| u.edge().map(scx_brep::Edge::id))
        .collect();
    for e in edges {
        let geom = draft.edge_mut(e)?;
        if let Some(rec) = &geom.accuracy {
            geom.accuracy = Some(Arc::new(farther(rec, *bound)?));
        }
    }
    draft.edit_face(face, |rec| rec.surface = surface.clone())?;
    let res = cx.doc.resolution();
    let off = draft
        .write_pcurves_projecting(
            face,
            cx.doc,
            res.approx(),
            &mut Budget::new(BUDGET),
            cx.stop,
        )
        .ok()?;
    off.iter()
        .all(|p| {
            let rec = draft.edge(p.edge).and_then(scx_brep::Edge::accuracy);
            let reach = rec.map_or(0.0, |r| r.acc.length().mm());
            p.gap.upper() <= reach.max(res.zone().mm())
        })
        .then_some(())
}

/// What an edge's record says once one of its faces has moved by up to `by`: its curve is that
/// much farther from the face. How far it is from where the two surfaces now meet is no longer
/// known, so a proof of that is one of the distance from each surface.
fn farther(rec: &Recorded, by: Length) -> Option<Recorded> {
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
        basis: match rec.basis {
            Basis::Certified(c) => Basis::Certified(moved(c)),
            Basis::Unproven(c) => Basis::Unproven(moved(c)),
            basis => basis,
        },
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
/// it; `None` where asked edges are joined that are not all of one size and section.
fn joined(
    mut draft: Draft,
    asks: &[BlendAsk],
    turns: &[EdgeTurn],
    at: &BTreeSet<VertexId>,
    cx: &Cx<'_>,
) -> Option<Clean> {
    let none = BTreeSet::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut turns = turns.to_vec();
    for &v in at {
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
            .join_edges_at(v, &none)
            .or_else(|_| draft.join_curves_at(v, cx.doc))
        {
            gone.insert(j.absorbed);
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
        }
    }
    let one = asks
        .windows(2)
        .all(|w| matches!(w, [a, b] if a.size == b.size && a.section == b.section));
    if !gone.is_empty() && !one {
        return None;
    }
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
    })
}

/// The turn rules once `absorbed` is joined onto `survivor` at `v` (the pin's `EdgeEndTurns`
/// through `without_splits_with_ends`, #16654): the joined edge runs from the survivor's far
/// end `s` to the absorbed edge's far end `a`, and each end keeps the rules of the asked edge
/// it was the end of. A rule at `v` alone goes with `v`; a whole-edge rule holds at its edge's
/// far end. Rules of other edges are kept as they are.
fn ends_keep_their_rules(
    turns: &[EdgeTurn],
    (survivor, s): (EdgeId, Option<VertexId>),
    (absorbed, a): (EdgeId, Option<VertexId>),
    v: VertexId,
) -> Vec<EdgeTurn> {
    turns
        .iter()
        .filter_map(|&t| {
            let far = if t.edge == survivor {
                s
            } else if t.edge == absorbed {
                a
            } else {
                return Some(t);
            };
            if t.vertex == Some(v) {
                return None;
            }
            Some(EdgeTurn {
                edge: survivor,
                vertex: t.vertex.or(far),
                ..t
            })
        })
        .collect()
}

#[cfg(test)]
mod tests;
