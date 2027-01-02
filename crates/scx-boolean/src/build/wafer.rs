// Written for solidcorex. Apache-2.0.
//! A wafer under the resolution closed (PF3434; the coordinator's 12-12 rulings on the tack
//! pole, tack-pole-2 Q1 (a), and Brett's 12-12 sub-resolution ruling: thinner than the
//! resolution is gone, with a warning, never refused).
//!
//! A plane face `f` of the draft whose one loop is the two runs below, a point inside it
//! standing under the zone off the NURBS face `D` its second run meets (a certified foot,
//! its search's gap added), bounds with `D` a solid thinner than the resolution: a weld tack's ellipsoid tip past a
//! plate's end face by 1e-9..1e-6 is cut by the plate's top face along an edge `AB` and
//! kept past the end face, the half-disc `f` on the end face its lid. Where `f`'s one loop
//! is a run of edges with one face `F1` of its own operand on a plane, from `A` to `B`, and a
//! run with `D` alone, from `B` back to `A`, the wafer is closed with `F1`'s plane continued
//! past `AB`: `D` is traced against that plane over `F1`'s box grown by `f`'s (an exact plane
//! holds over any window), the branch through `A` and `B` cut there to the arc `C` within
//! the zone of `f`'s plane, and `C` takes the place of the run `AB` in `F1` and of the run
//! with `D` in `D`, where the cap of `D` that goes (between that run and `C`) is proved
//! within the zone of `f`'s plane too: `D`'s certified range along the plane's normal over
//! the cap's uv box ([`Surface::range_along`]). `f` and both runs are removed, and the result is warned
//! ([`WarningKind::FeatureRemoved`], [`Removal::Opened`]: a solid between two voids) and
//! recorded: the wafer lies between `f` and `D`, within the zone of `f`'s plane, so its
//! volume is bounded as a lump's between the two, over `f`'s area (bounded over its uv box,
//! [`crate::removed::area_over`]) and the zone thick, walls that lean included
//! ([`crate::footprint::lump_volume`]).
//!
//! Anything else (more loops, more runs, a face across that is no plane, no branch through
//! both ends, an arc or a cap past the zone, a loop that does not write) leaves the draft as
//! it was.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Proofs, Removal, Warning, WarningKind};
use scx_brep::{
    Document, EdgeGeom, EdgeId, EdgeShape, Entity, ExactLoop, FaceId, Given, Origin, UseGeom,
    VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Debts, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;
use scx_surface::{Surface, SurfaceKind};

use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

/// Each live face of the draft with its operand and the operand's face it is a piece of, as
/// the build keeps them when the wafers are closed: a face split after classification is
/// there with its piece's owner (t2 1218zzHN).
pub(crate) type Owners = BTreeMap<FaceId, (Side, FaceId)>;

/// Closes every wafer of `m`'s draft as the module docs read it, and names each in a
/// [`WarningKind::FeatureRemoved`] warning on its lid; also the lids removed. The point's
/// height only picks the lid; what is proved under the zone is the arc `C` (its control
/// points off the lid's plane, the trace's bound added) and the cap of `D` it cuts off.
///
/// # Errors
///
/// The intersector's budget and stop, and a refusal of the plane against `D`
/// ([`BooleanError::of_ssi`]); a draft that does not hold its own entities (a defect).
pub(crate) fn close(
    ops: Operands<'_>,
    m: &mut Imprint,
    owner: &Owners,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Warning>, Vec<FaceId>), BooleanError> {
    let zone = doc.resolution().zone().mm();
    let mut warnings = Vec::new();
    let mut gone = Vec::new();
    let faces: Vec<FaceId> = m.draft.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        stop.check()?;
        let Some(height) = lid_height(m, owner, f, budget, stop)? else {
            continue;
        };
        // At or past the zone: a wall of the result, kept.
        if height >= zone {
            continue;
        }
        if let Some(w) = close_one(ops, m, owner, f, doc, budget, stop)? {
            warnings.push(w);
            gone.push(f);
        }
    }
    Ok((warnings, gone))
}

/// How far a point inside the plane face `f` stands off the surface of the NURBS face its
/// runs ([`runs`]) meet, past the gap the foot's search certified: `None` where `f` has no
/// such runs, the foot is not found, or it lies more along `f` than off it.
// perf: one certified foot per plane face of the draft with the two runs against a NURBS face.
fn lid_height(
    m: &Imprint,
    owner: &Owners,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let Some(face) = m.draft.face(f) else {
        return Ok(None);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(None);
    }
    let Some([_, rim]) = runs(m, owner, f) else {
        return Ok(None);
    };
    let Some(d) = rim.first().and_then(|u| m.draft.face(u.face)) else {
        return Ok(None);
    };
    let s = d.surface();
    if !matches!(s, Surface::Nurbs(_)) {
        return Ok(None);
    }
    let Some(uv) = face.inner_uv() else {
        return Ok(None);
    };
    // `D` is owned ([`runs`]): its operand's face is what a failed foot names
    let Some(&(side, g)) = owner.get(&d.id()) else {
        return Ok(None);
    };
    let q = face.surface().point(uv);
    let Some((foot, gap)) = s.invert_gapped(q, None, None, budget, stop).map_err(|e| {
        BooleanError::of_surface(e, side.operand(), g, crate::error::NurbsSite::SurfaceFoot)
    })?
    else {
        return Ok(None);
    };
    let foot = foot.into_foot();
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let n = plane.frame().z().as_vec();
    let to = foot.point - q;
    let up = to.dot(n);
    // `D` beside the point in the lid's own plane, not over it: the lid is the narrow end wall of a thin
    // lens between `D` and the plane across the other run, and no wafer lies on it (#1980).
    if (to - n * up).length() > up.abs() + gap {
        return Ok(None);
    }
    Ok(Some(foot.distance + gap))
}

/// One use of the lid's loop: its edge and sense, and the face across it.
#[derive(Clone, Copy)]
struct Across {
    edge: EdgeId,
    sense: Sense,
    face: FaceId,
}

/// The operand faces of the draft faces `[own, other]` (a lid's own side's, the other
/// side's) as `a`'s then `b`'s, with their surface kinds (`kinds`, in the draft faces' order)
/// in that order too: `None` unless both are owned, by opposite operands.
fn operand_pair(
    owner: &Owners,
    [own, other]: [FaceId; 2],
    [k_own, k_other]: [SurfaceKind; 2],
) -> Option<(FaceId, FaceId, [SurfaceKind; 2])> {
    match (owner.get(&own).copied()?, owner.get(&other).copied()?) {
        ((Side::A, fa), (Side::B, fb)) => Some((fa, fb, [k_own, k_other])),
        ((Side::B, fb), (Side::A, fa)) => Some((fa, fb, [k_other, k_own])),
        _ => None,
    }
}

/// The vertex use `u` of `m`'s draft starts at (`last`: ends at).
fn end(m: &Imprint, edge: EdgeId, sense: Sense, last: bool) -> Option<VertexId> {
    let [a, b] = m.draft.edge(edge)?.geometry().ends;
    Some(match (sense, last) {
        (Sense::Forward, false) | (Sense::Reversed, true) => a,
        (Sense::Forward, true) | (Sense::Reversed, false) => b,
    })
}

/// The lid `f`'s two runs, as the module docs read them: the run with its own operand's
/// plane face, then the run with the other operand's face; `None` for any other loop.
fn runs(m: &Imprint, owner: &Owners, f: FaceId) -> Option<[Vec<Across>; 2]> {
    let face = m.draft.face(f)?;
    let [lp] = face.record().loops.as_slice() else {
        return None;
    };
    let &(side, _) = owner.get(&f)?;
    let mut uses = Vec::with_capacity(lp.uses.len());
    for u in &lp.uses {
        let fins: Vec<FaceId> = m.draft.edge(u.edge)?.fins().map(|x| x.face).collect();
        let [p, q] = fins.as_slice() else {
            return None;
        };
        let g = match (*p == f, *q == f) {
            (true, false) => *q,
            (false, true) => *p,
            _ => return None,
        };
        uses.push(Across {
            edge: u.edge,
            sense: u.sense,
            face: g,
        });
    }
    // Rotated to start where the face across changes.
    let n = uses.len();
    let at = (0..n).find(|&i| {
        let prev = uses.get((i + n - 1) % n).map(|u| u.face);
        uses.get(i).map(|u| u.face) != prev
    })?;
    uses.rotate_left(at);
    let first = uses.first()?.face;
    let split = uses.iter().position(|u| u.face != first)?;
    let (a, b) = uses.split_at(split);
    let second = b.first()?.face;
    if b.iter().any(|u| u.face != second) {
        return None;
    }
    let own = |g: FaceId| owner.get(&g).is_some_and(|&(s, _)| s == side);
    // the other operand's: owned, and not by `f`'s (a face with no owner is neither)
    let other = |g: FaceId| owner.get(&g).is_some_and(|&(s, _)| s != side);
    let plane = |g: FaceId| {
        m.draft
            .face(g)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    match (own(first) && plane(first), own(second) && plane(second)) {
        (true, false) if other(second) => Some([a.to_vec(), b.to_vec()]),
        (false, true) if other(first) => Some([b.to_vec(), a.to_vec()]),
        _ => None,
    }
}

/// A face's loops as edge uses, with the pcurves given for the uses kept.
type Written = (Vec<Vec<(EdgeId, Sense)>>, Vec<Given>);

/// The face `g`'s loops with the run of edges `run` replaced by `(c, sense)`, its other uses
/// in their order: `None` where `run` is not one run of one loop.
fn replaced(
    m: &Imprint,
    g: FaceId,
    run: &BTreeSet<EdgeId>,
    c: EdgeId,
    sense: Sense,
) -> Option<Written> {
    let rec = m.draft.face(g)?.record();
    let mut loops = Vec::with_capacity(rec.loops.len());
    let mut held = 0;
    for lp in &rec.loops {
        let uses: Vec<(EdgeId, Sense)> = lp.uses.iter().map(|u| (u.edge, u.sense)).collect();
        let n = uses.len();
        let inside = |i: usize| uses.get(i).is_some_and(|u| run.contains(&u.0));
        if !(0..n).any(inside) {
            loops.push(uses);
            continue;
        }
        held += 1;
        let at = (0..n).find(|&i| inside(i) && !inside((i + n - 1) % n))?;
        let count = (0..n).filter(|&i| inside(i)).count();
        if count != run.len() || (0..count).any(|k| !inside((at + k) % n)) {
            return None;
        }
        let mut turned = Vec::with_capacity(n - count + 1);
        for (i, &u) in uses.iter().enumerate() {
            if i == at {
                turned.push((c, sense));
            } else if !inside(i) {
                turned.push(u);
            }
        }
        loops.push(turned);
    }
    if held != 1 {
        return None;
    }
    let given = rec.given_where(|e| !run.contains(&e));
    Some((loops, given))
}

/// A uv box of the cap of `d` that goes: the region between the pcurves of its uses of the
/// run `rim` (as drafted) and of `c` in its loops as written `w`. A bounded region of the
/// plane lies in the box of its boundary, and each pcurve's enclosure holds it; `None`
/// where a use has no pcurve or `c` is not in `w`.
fn cap_box(
    m: &Imprint,
    d: FaceId,
    rim: &BTreeSet<EdgeId>,
    c: EdgeId,
    w: &[ExactLoop],
) -> Option<Extent2d> {
    let rec = m.draft.face(d)?.record();
    let old = rec
        .loops
        .iter()
        .flat_map(|lp| lp.uses.iter())
        .filter(|u| rim.contains(&u.edge));
    let new = w
        .iter()
        .flat_map(|lp| lp.record().uses.iter())
        .filter(|u| u.edge == c);
    let mut out: Option<Extent2d> = None;
    let mut sides = [false; 2];
    for (k, u) in old.map(|u| (0, u)).chain(new.map(|u| (1, u))) {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return None;
        };
        let p = curve.enclose_over(interval.min(), interval.max());
        if !(p.x.lo.is_finite() && p.x.hi.is_finite() && p.y.lo.is_finite() && p.y.hi.is_finite()) {
            return None;
        }
        let b = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
        out = Some(out.map_or(b, |o| o.union(b)));
        if let Some(s) = sides.get_mut(k) {
            *s = true;
        }
    }
    sides.iter().all(|&s| s).then_some(out).flatten()
}

/// Closes the wafer of lid `f`, as the module docs read it; `None` where it is no such lid
/// or the closure does not write (the draft as it was).
#[allow(clippy::too_many_lines)]
fn close_one(
    ops: Operands<'_>,
    m: &mut Imprint,
    owner: &Owners,
    f: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Warning>, BooleanError> {
    let defect = super::defect;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let Some([cap, rim]) = runs(m, owner, f) else {
        return Ok(None);
    };
    let (Some(c0), Some(r0)) = (cap.first(), rim.first()) else {
        return Ok(None);
    };
    let (f1, d) = (c0.face, r0.face);
    // `A` and `B`: where the run with `F1` starts and ends along the lid's loop.
    let (Some(a), Some(b)) = (
        end(m, c0.edge, c0.sense, false),
        cap.last().and_then(|u| end(m, u.edge, u.sense, true)),
    ) else {
        return Ok(None);
    };
    if a == b {
        return Ok(None);
    }
    let (Some(lid), Some(f1_face), Some(d_face)) =
        (m.draft.face(f), m.draft.face(f1), m.draft.face(d))
    else {
        return Err(defect());
    };
    let Surface::Plane(lid_plane) = lid.surface().clone() else {
        return Ok(None);
    };
    let (Some(lid_box), Some(f1_box), Some(d_box)) =
        (lid.uv_box(), f1_face.uv_box(), d_face.uv_box())
    else {
        return Ok(None);
    };
    // The lid's plane is in lengths (a plane's uv is), so its box's size is a length: the
    // wafer lies within it of `AB`.
    let Some(window) = f1_box.expanded(lid_box.max_dimension()) else {
        return Ok(None);
    };
    let (plane, net) = (f1_face.surface().clone(), d_face.surface().clone());
    let acc = |x: Option<Accuracy>| x.unwrap_or(Accuracy::ZERO);
    // Each face's recorded accuracy, its operand face's.
    let of = |g: FaceId| {
        owner
            .get(&g)
            .and_then(|&(side, x)| ops.of(side).face(x))
            .and_then(scx_brep::Face::accuracy)
    };
    let accs = [acc(of(f1)), acc(of(d))];
    let (pa, pb) = match (m.draft.vertex(a), m.draft.vertex(b)) {
        (Some(x), Some(y)) => (x.record().point, y.record().point),
        _ => return Err(defect()),
    };
    let reach_of = |v: Option<&Recorded>| v.map_or(zone, |r| r.acc.length().mm().max(zone));
    let reaches = [
        reach_of(m.draft.vertex(a).and_then(scx_brep::Vertex::accuracy)),
        reach_of(m.draft.vertex(b).and_then(scx_brep::Vertex::accuracy)),
    ];
    let frame = *lid_plane.frame();
    let (o, n) = (frame.origin(), frame.z().as_vec());
    // The pair as the caller's operands hold it, for a failed trace: `a`'s face, then `b`'s,
    // each the operand face its live draft face is a piece of (`f1` on the lid's side, `d`
    // on the other's; PF5779, t2 1218zzHC and zzHN). A lid without two opposite owners is
    // not closed here. `SsiError` names a model-space point only, so the swap keeps its reading.
    let Some((fa, fb, kinds)) = operand_pair(
        owner,
        [f1, d],
        [SurfaceKind::of(&plane), SurfaceKind::of(&net)],
    ) else {
        return Ok(None);
    };
    // The wafer's own two faces, which its record is bounded by.
    let Some((la, lb, _)) =
        operand_pair(owner, [f, d], [SurfaceKind::Plane, SurfaceKind::of(&net)])
    else {
        return Ok(None);
    };
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    // perf: one plane-against-net trace per wafer lid under the zone.
    let traced = scx_ssi::general::intersect(
        &plane,
        &window,
        &net,
        &d_box,
        accs,
        res,
        res.approx(),
        budget,
        stop,
    )
    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?;
    // The branch through both ends, cut there to the arc within the zone of the lid's plane.
    let mut found = None;
    for br in &traced.branches {
        let curve = Curve::Nurbs(Arc::clone(&br.curve));
        let dom = br.curve.domain();
        let bound = br.certificate.curve.cert(Reads::NONE).bound.mm();
        let (ta, tb) = (
            *curve
                .invert_within(pa, Some(&dom), budget, stop)
                .map_err(|_| super::unanswered(budget, stop))?
                .foot(),
            *curve
                .invert_within(pb, Some(&dom), budget, stop)
                .map_err(|_| super::unanswered(budget, stop))?
                .foot(),
        );
        if ta.distance > reaches[0] + bound || tb.distance > reaches[1] + bound {
            continue;
        }
        let (lo, hi) = if ta.at <= tb.at {
            (ta.at, tb.at)
        } else {
            (tb.at, ta.at)
        };
        // Every point of the arc within the zone of the lid's plane: a branch is of degree 1,
        // so the arc lies in the hull of its ends and the control points between them, each
        // read off the plane, the rounding at the operands' size added.
        // The arc lies in the hull of its own control points (the branch split at both
        // ends; weights positive), each read off the plane.
        if br
            .curve
            .weights()
            .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
        {
            continue;
        }
        let whole = (*br.curve).clone();
        let right = if lo > dom.min() {
            whole.split(lo).ok().map(|(_, r)| r)
        } else {
            Some(whole)
        };
        let piece = right.and_then(|r| {
            if hi < dom.max() {
                r.split(hi).ok().map(|(mid, _)| mid)
            } else {
                Some(r)
            }
        });
        let Some(piece) = piece else {
            continue;
        };
        let off = |q: &[f64; 3]| (Point3::new(q[0], q[1], q[2]) - o).dot(n).abs();
        let far = piece.points().iter().map(off).fold(0.0_f64, f64::max);
        if far.is_nan() || far + rounding + bound >= zone {
            continue;
        }
        found = Some((curve, lo, hi, ta.at <= tb.at, br.certificate.curve));
        break;
    }
    let Some((curve, lo, hi, forward, cb)) = found else {
        return Ok(None);
    };
    let Some(acc) = Accuracy::new(cb.cert(Reads::NONE).bound) else {
        return Ok(None);
    };
    let ends = if forward { [a, b] } else { [b, a] };
    let Some(interval) = Extent1d::new(lo, hi) else {
        return Ok(None);
    };
    let mut geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends);
    // What the tracing owes, a node's arm that was read among it, the edge owes: its certificate
    // says how near the crossing it is, not that it is the branch there (row PF8202).
    let owes = traced.debts().fold(Debts::default(), |all, owed| {
        all.with(Debts::of(Basis::Sampled { owed }))
    });
    geom.accuracy = Some(Arc::new(Recorded {
        acc,
        basis: (owes.basis()).unwrap_or_else(|| Basis::Certified(cb.cert(Reads::NONE))),
    }));
    let c = m.draft.add_edge(geom).map_err(|_| defect())?;
    // Its origins, as a section's: the operand faces of `F1` and `D`, `a`'s as a face of
    // the draft's own, `b`'s as the tool's.
    for g in [f1, d] {
        let Some(&(side, x)) = owner.get(&g) else {
            continue;
        };
        let origin = match side {
            Side::A => Origin::Face(x),
            Side::B => Origin::Operand(Side::B.operand(), Entity::Face(x)),
        };
        m.draft.derive(c, origin).map_err(|_| defect())?;
    }
    // In the lid's loop the run with `F1` runs `A` to `B`, so `F1` runs it `B` to `A`, and
    // `D` runs its run `A` to `B`.
    let (in_f1, in_d) = if forward {
        (Sense::Reversed, Sense::Forward)
    } else {
        (Sense::Forward, Sense::Reversed)
    };
    let cap_edges: BTreeSet<EdgeId> = cap.iter().map(|u| u.edge).collect();
    let rim_edges: BTreeSet<EdgeId> = rim.iter().map(|u| u.edge).collect();
    let mut written = Vec::with_capacity(2);
    for (g, run, sense, surface) in [(f1, &cap_edges, in_f1, &plane), (d, &rim_edges, in_d, &net)] {
        let fitted = replaced(m, g, run, c, sense).and_then(|(loops, given)| {
            m.draft
                .fitted_loops_alone(surface, &loops, &given, &doc, Proofs::Prove, budget, stop)
                .ok()
                .filter(|(_, fitted)| fitted.iter().all(|u| u.proved))
        });
        let Some((w, _)) = fitted else {
            m.draft.remove_edge(c).ok_or_else(defect)?;
            return Ok(None);
        };
        written.push((g, w));
    }
    // The cap of `D` that goes, between its run with the lid and `C`, within the zone of the
    // lid's plane too: `D`'s certified range along the plane's normal over the cap's uv box.
    let cap_far = written
        .iter()
        .find(|(g, _)| *g == d)
        .and_then(|(_, w)| cap_box(m, d, &rim_edges, c, w))
        .and_then(|uv| net.range_along(n, uv))
        .map(|r| {
            let h = o.to_vec().dot(n);
            (r.hi - h).abs().max((r.lo - h).abs())
        });
    if !cap_far.is_some_and(|far| far + rounding < zone) {
        m.draft.remove_edge(c).ok_or_else(defect)?;
        return Ok(None);
    }
    for (g, w) in written {
        m.draft
            .edit_face(g, |rec| {
                for (lp, w) in rec.loops.iter_mut().zip(w) {
                    lp.uses = w.into_record().uses;
                }
            })
            .ok_or_else(defect)?;
    }
    let area = crate::removed::area_over(&Surface::Plane(lid_plane), lid_box);
    m.draft.remove_face(f).ok_or_else(defect)?;
    let mut inner = Vec::new();
    for &e in cap_edges.iter().chain(&rim_edges) {
        let (geom, _) = m.draft.remove_edge(e).ok_or_else(defect)?;
        inner.extend(geom.ends.into_iter().filter(|&v| v != a && v != b));
    }
    inner.sort_unstable();
    inner.dedup();
    for v in inner {
        if !m.draft.edges().any(|e| e.geometry().ends.contains(&v)) {
            m.draft.remove_vertex(v).ok_or_else(defect)?;
        }
    }
    // The walls beside it may lean (PF7598).
    let areas = match owner.get(&f) {
        Some((Side::B, _)) => [0.0, area],
        _ => [area, 0.0],
    };
    crate::footprint::lump_volume(ops, [la, lb], areas, zone).note(
        &mut m.draft,
        Removal::Opened,
        area,
    );
    Ok(Some(Warning {
        entity: Entity::Face(f),
        kind: WarningKind::FeatureRemoved {
            how: Removal::Opened,
        },
    }))
}

#[cfg(test)]
mod tests {
    use super::{Owners, operand_pair};
    use crate::geom::Side;
    use scx_brep::FaceId;
    use scx_surface::SurfaceKind;

    fn f(i: u32) -> FaceId {
        FaceId::from_raw(i)
    }

    /// The pair a failed trace names is `a`'s face then `b`'s, each the operand face its
    /// draft face is a piece of, the lid on either side; a face split after classification
    /// (draft `f9`, a piece of `b`'s `f7`) is named by its piece's owner; a face with no
    /// owner, or two of one operand, is not taken (t2 1218zzHN).
    #[test]
    fn a_lids_pair_is_named_by_its_operand_faces_either_way_round() {
        let (p, n) = (SurfaceKind::Plane, SurfaceKind::Nurbs);
        let owner: Owners = [
            (f(2), (Side::A, f(4))),
            (f(3), (Side::B, f(2))),
            (f(9), (Side::B, f(7))),
            (f(5), (Side::A, f(1))),
        ]
        .into_iter()
        .collect();
        // the lid on `a`
        assert_eq!(
            operand_pair(&owner, [f(2), f(9)], [p, n]),
            Some((f(4), f(7), [p, n]))
        );
        // the lid on `b` (the split face)
        assert_eq!(
            operand_pair(&owner, [f(9), f(2)], [p, n]),
            Some((f(4), f(7), [n, p]))
        );
        assert_eq!(
            operand_pair(&owner, [f(3), f(5)], [p, n]),
            Some((f(1), f(2), [n, p]))
        );
        assert_eq!(operand_pair(&owner, [f(2), f(5)], [p, n]), None);
        assert_eq!(operand_pair(&owner, [f(2), f(8)], [p, n]), None);
    }
}
