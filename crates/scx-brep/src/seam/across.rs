// Written for solidcorex. Apache-2.0.
//! A split seam put back across the face's holes: the inverse of [`super::chain`]. The turn
//! carried a seam that the face's own loops split as one edge, away from the holes it
//! crossed; the turn back puts the whole input ruling back and, where it crosses a hole, cuts
//! it there again, as the pin's `turn_seam` does when `seams_back` turns a seam to its input
//! ruling (`complete_merged_face_seam`: the crossed edges split, the seam's pieces inside the
//! hole dropped, the hole's loop merged into the seam's loop).
//!
//! Everything is decided from the draft before anything is written: the ruling's crossings
//! with the face's other edges are found by certified plane counts
//! ([`Curve::plane_crossings`]), each one proved single and transversal; every crossed edge
//! belongs to a hole (an inner loop) crossed exactly twice, strictly inside its edges and the
//! seam. A cylinder or a cone (row `PF2138`): on the plane through the axis and the seam, the
//! half on the seam's side holds the seam's ruling, and a crossing is taken only where it
//! lies on that ruling (a cone's other nappe, past its apex, may also meet the half-plane:
//! such a crossing leaves the put-back undecided). A sphere: the seam is a meridian, a half
//! circle from pole to pole on that half-plane, and a crossing is taken where it lies on the
//! meridian's arc (strictly between the poles, as every crossing is strictly inside the
//! seam).

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::SeamError;
use crate::draft::Draft;
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeShape, EdgeUse, LoopRecord};

/// Halvings of an edge's interval before a crossing count is given up.
const HALVINGS: u32 = 24;
/// Stretches searched for one edge before its crossings are given up.
const STRETCHES: usize = 4096;
/// Bisection steps for one proved crossing.
const ROOT_STEPS: u32 = 120;

/// Where `curve` over `over` crosses the ruling half-plane of `frame`: the plane through the
/// axis square to `y`, on the side of `x`, farther than `reach` from the axis. Each crossing
/// is proved single on its stretch (a certified count of 1 with the ends on opposite sides),
/// its parameter found by bisection. Sorted. `None` where a stretch's count is not proved
/// (a tangency, or a curve the count cannot enclose), a crossing lies at a stretch's end, or
/// one stands within `reach` of the axis.
pub fn crossings(
    curve: &Curve,
    over: Extent1d,
    frame: &Frame,
    reach: f64,
) -> Option<Vec<(f64, bool)>> {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let off = |t: f64| (curve.point(t) - o).dot(y);
    let side = |t: f64| (curve.point(t) - o).dot(x);
    let mut out: Vec<(f64, bool)> = Vec::new();
    let mut left = vec![(over, 0_u32)];
    let mut searched = 0_usize;
    while let Some((iv, depth)) = left.pop() {
        searched += 1;
        if searched > STRETCHES {
            return None;
        }
        let (a, b) = (iv.min(), iv.max());
        let count = curve.plane_crossings(iv, o, y);
        if count == Some(0) {
            continue;
        }
        // A stretch wholly behind the axis holds none of the ruling.
        if side(a) < 0.0 && curve.plane_crossings(iv, o, x) == Some(0) {
            continue;
        }
        if count == Some(1) {
            let (fa, fb) = (off(a), off(b));
            if fa == 0.0 || fb == 0.0 {
                return None;
            }
            if (fa > 0.0) == (fb > 0.0) {
                continue;
            }
            let t = root(off, a, b, fa > 0.0);
            let s = side(t);
            if s > reach {
                out.push((t, fb > 0.0));
            } else if s >= -reach {
                return None;
            }
            continue;
        }
        if depth >= HALVINGS {
            return None;
        }
        let m = 0.5 * (a + b);
        left.push((Extent1d::new(m, b)?, depth + 1));
        left.push((Extent1d::new(a, m)?, depth + 1));
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    Some(out)
}

/// The root of `f` on `[a, b]`, where `f(a)` and `f(b)` have opposite signs (`f(a) > 0` is
/// `above`), by bisection to the last bit or [`ROOT_STEPS`].
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, above: bool) -> f64 {
    for _ in 0..ROOT_STEPS {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        if (fm > 0.0) == above {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The crossings of `curve` over `over` with the ruling half-plane of `frame` that are not an
/// end on its plane (`end_on`): [`crossings`] between, and in each end's stretch proved to
/// cross the plane at most once, the one crossing found where it is farther than `zone` from
/// the end (nearer, it is the end's vertex). Sorted parameters; `None` where not proved
/// (row `PF2691`'s completed seam; row `PF6107`'s trim against a kept seam).
pub fn crossings_off_ends(
    curve: &Curve,
    over: Extent1d,
    frame: &Frame,
    zone: f64,
    end_on: [bool; 2],
) -> Option<Vec<f64>> {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let off = |t: f64| (curve.point(t) - o).dot(y);
    let (a, b) = (over.min(), over.max());
    let mid = 0.5 * (a + b);
    let mut out = Vec::new();
    let mut lo = a;
    let mut hi = b;
    for (k, &on) in end_on.iter().enumerate() {
        if !on {
            continue;
        }
        let end = if k == 0 { a } else { b };
        let mut reach = mid;
        let mut ok = false;
        for _ in 0..HALVINGS {
            let iv = if k == 0 {
                Extent1d::new(end, reach)?
            } else {
                Extent1d::new(reach, end)?
            };
            if matches!(curve.plane_crossings(iv, o, y), Some(0 | 1)) {
                ok = true;
                break;
            }
            reach = 0.5 * (end + reach);
        }
        if !ok {
            return None;
        }
        let (fe, fr) = (off(end), off(reach));
        if fr == 0.0 {
            return None;
        }
        // At most one crossing in the stretch, where `off` changes sign.
        if fe != 0.0 && (fe > 0.0) != (fr > 0.0) {
            let t = if end < reach {
                root(off, end, reach, fe > 0.0)
            } else {
                root(off, reach, end, fr > 0.0)
            };
            let p = curve.point(t);
            if p.distance(curve.point(end)) > zone {
                let s = (p - o).dot(x);
                if s.abs() <= zone {
                    return None;
                }
                if s > 0.0 {
                    out.push(t);
                }
            }
        }
        if k == 0 {
            lo = reach;
        } else {
            hi = reach;
        }
    }
    if lo < hi {
        let iv = Extent1d::new(lo, hi)?;
        out.extend(
            crossings(curve, iv, frame, zone)?
                .into_iter()
                .map(|(t, _)| t),
        );
    }
    out.sort_by(f64::total_cmp);
    Some(out)
}

/// The seam's parameter read from a point on it: a cylinder's or cone's ruling (a line), or
/// a sphere's meridian (a circle about the sphere's centre, its parameter the angle).
enum Along {
    Ruling {
        origin: Point3,
        dir: Vec3,
    },
    Meridian {
        frame: Frame,
        sign: f64,
        radius: f64,
        from: f64,
    },
}

impl Along {
    fn of(was: &Surface, seam: &Curve, interval: Extent1d) -> Option<Self> {
        match (was, seam) {
            (Surface::Cylinder(_) | Surface::Cone(_), Curve::Line(l)) => Some(Self::Ruling {
                origin: l.origin(),
                dir: l.direction(),
            }),
            (Surface::Sphere(_), Curve::Circle(c)) => Some(Self::Meridian {
                frame: *c.frame(),
                sign: c.sense().sign(),
                radius: c.radius().mm(),
                from: interval.min(),
            }),
            _ => None,
        }
    }

    /// The seam's parameter at `p`, a point on it: a meridian's angle taken within the turn
    /// from the seam's start.
    fn at(&self, p: Point3) -> f64 {
        match *self {
            Self::Ruling { origin, dir } => (p - origin).dot(dir) / dir.length_squared(),
            Self::Meridian {
                frame, sign, from, ..
            } => {
                let q = p - frame.origin();
                let a = fmath::atan2(sign * q.dot(frame.y().as_vec()), q.dot(frame.x().as_vec()));
                from + (a - from).rem_euclid(TAU)
            }
        }
    }

    /// How far the parameter runs along a unit of length on the seam.
    fn per_mm(&self) -> f64 {
        match *self {
            Self::Ruling { dir, .. } => 1.0 / dir.length(),
            Self::Meridian { radius, .. } => 1.0 / radius,
        }
    }
}

/// One crossing of the ruling with an edge of a hole.
#[derive(Debug, Clone, Copy)]
struct Cut {
    edge: EdgeId,
    /// The edge's parameter.
    t: f64,
    /// The seam's parameter.
    s: f64,
}

/// A hole the ruling crosses: its loop's index in the face and its two cuts, lower `s`
/// first.
#[derive(Debug, Clone)]
struct Hole {
    lp: usize,
    cuts: [Cut; 2],
}

/// The put-back of a split seam, decided: the seam edge, the loop that holds it, and the
/// holes it crosses in order along it.
#[derive(Debug, Clone)]
pub(super) struct Across {
    seam: EdgeId,
    outer: usize,
    holes: Vec<Hole>,
}

/// The put-back of `face`'s seam `seam` with input shape `input` on the input surface `was`
/// (a cylinder, a cone or a sphere), the face's loops as the draft holds them; `skip` are the edges the turn
/// moved (the seam and its rims), which the input ruling meets only at its ends. `None`
/// where it is not decided (module docs).
pub(super) fn plan(
    draft: &Draft,
    face: FaceId,
    was: &Surface,
    (seam, input): (EdgeId, &EdgeShape),
    skip: &[EdgeId],
    zone: f64,
) -> Option<Across> {
    let frame = match was {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        Surface::Sphere(c) => *c.frame(),
        _ => return None,
    };
    let EdgeShape::Curve {
        curve: seam_curve,
        interval,
    } = input
    else {
        return None;
    };
    let along = Along::of(was, seam_curve, *interval)?;
    let rec = draft.face(face)?.record();
    let reach_of = |id: EdgeId| {
        draft
            .edge(id)
            .and_then(|e| e.accuracy().map(|a| a.acc.length().mm()))
            .map_or(zone, |a| a.max(zone))
    };
    let seam_reach = reach_of(seam);
    let s_reach = seam_reach * along.per_mm();
    // The ruling: on the seam's side of the axis, in the plane square to `y`.
    let sm = 0.5 * (interval.min() + interval.max());
    let jet = seam_curve.jet::<1>(sm, Approach::Above);
    let mid = jet.point - frame.origin();
    if mid.dot(frame.x().as_vec()) <= seam_reach || mid.dot(frame.y().as_vec()).abs() > seam_reach {
        return None;
    }
    // The side of the forward seam use the face lies on, along `y`: the left of the use, the
    // face's normal across the seam's direction, both at the seam's middle.
    let normal = match was {
        Surface::Cylinder(c) => c
            .normal(Point2::new(0.0, mid.dot(frame.z().as_vec())))
            .as_vec(),
        // the cone's `v` is the height along its axis; `None` at the apex
        Surface::Cone(c) => {
            let v = (seam_curve.point(interval.min()) - frame.origin()).dot(frame.z().as_vec());
            c.normal(Point2::new(0.0, v))?.as_vec()
        }
        // radial, outward for a forward sphere
        Surface::Sphere(c) => mid * c.sense().sign(),
        _ => return None,
    };
    let left = normal.cross(jet.d[0]).dot(frame.y().as_vec());
    if left == 0.0 {
        return None;
    }
    let outer = rec
        .loops
        .iter()
        .position(|l| l.uses.iter().any(|u| u.edge == seam))?;
    let mut cuts: Vec<(Cut, usize, bool)> = Vec::new();
    let mut seen: Vec<EdgeId> = Vec::new();
    for (lp, l) in rec.loops.iter().enumerate() {
        for u in &l.uses {
            if u.edge == seam || skip.contains(&u.edge) {
                continue;
            }
            if seen.contains(&u.edge) {
                // An edge used twice by the face: no hole edge.
                if cuts.iter().any(|(c, _, _)| c.edge == u.edge) {
                    return None;
                }
                continue;
            }
            seen.push(u.edge);
            let e = draft.edge(u.edge)?;
            let EdgeShape::Curve {
                curve,
                interval: iv,
            } = e.shape()?
            else {
                continue;
            };
            let reach = reach_of(u.edge);
            let ends = [curve.point(iv.min()), curve.point(iv.max())];
            for (t, rising) in crossings(curve, *iv, &frame, reach)? {
                let p = curve.point(t);
                let s = along.at(p);
                // Strictly inside the edge and the seam, on the ruling.
                if ends.iter().any(|q| (*q - p).length() <= reach)
                    || s - interval.min() <= s_reach
                    || interval.max() - s <= s_reach
                    || (seam_curve.point(s) - p).length() > reach.max(seam_reach)
                {
                    return None;
                }
                // Which way the loop leaves the ruling here, along `y`.
                let heads = rising == (u.sense == Sense::Forward);
                cuts.push((Cut { edge: u.edge, t, s }, lp, heads));
            }
        }
    }
    cuts.sort_by(|a, b| a.0.s.total_cmp(&b.0.s));
    if !cuts.len().is_multiple_of(2) {
        return None;
    }
    let mut holes: Vec<Hole> = Vec::with_capacity(cuts.len() / 2);
    for [(lo, lp, heads), (hi, lp_hi, _)] in cuts.as_chunks::<2>().0 {
        // One hole per pair, crossed nowhere else; the loop leaves the lower cut toward the
        // forward use's side, so its run from there is the forward use's.
        if lp != lp_hi
            || *lp == outer
            || holes.iter().any(|h| h.lp == *lp)
            || *heads != (left > 0.0)
            || hi.s - lo.s <= 2.0 * s_reach
        {
            return None;
        }
        holes.push(Hole {
            lp: *lp,
            cuts: [*lo, *hi],
        });
    }
    if holes.is_empty() {
        return None;
    }
    Some(Across { seam, outer, holes })
}

/// The start and end vertices of `u` in its sense.
fn span(draft: &Draft, u: &EdgeUse) -> Option<[VertexId; 2]> {
    let [a, b] = draft.edge(u.edge)?.ends();
    Some(if u.sense == Sense::Forward {
        [a, b]
    } else {
        [b, a]
    })
}

/// The uses of `lp` from the one starting at `from` up to the one ending at `to`, and the
/// rest from `to` back to `from`.
fn arcs(
    draft: &Draft,
    lp: &LoopRecord,
    from: VertexId,
    to: VertexId,
) -> Option<(Vec<EdgeUse>, Vec<EdgeUse>)> {
    let start = lp
        .uses
        .iter()
        .position(|u| span(draft, u).is_some_and(|s| s[0] == from))?;
    let (head, tail) = lp.uses.split_at(start);
    let run: Vec<&EdgeUse> = tail.iter().chain(head).collect();
    let end = run
        .iter()
        .position(|u| span(draft, u).is_some_and(|s| s[1] == to))?;
    let (first, second) = run.split_at(end + 1);
    let second: Vec<EdgeUse> = second.iter().map(|u| (*u).clone()).collect();
    if second.is_empty() || span(draft, second.last()?)?[1] != from {
        return None;
    }
    Some((first.iter().map(|u| (*u).clone()).collect(), second))
}

/// Writes `a`'s put-back of the seam on `face`, whose records already hold the input seam
/// whole (its shape and ends) on the input surface: the crossed hole edges split at their
/// cuts, the seam split at the same places, its pieces inside the holes dropped and the
/// others ended on the holes' new vertices, and each hole's loop merged into the seam's
/// loop, its run from the lower cut to the upper one after the forward use's piece below it
/// and the rest after the reversed use's piece above it. The caller writes the pcurves.
///
/// # Errors
///
/// [`SeamError::Split`] where a table is full (the splits are decided inside their edges),
/// and [`SeamError::SeamShape`] where the loops the splits leave do not run as decided.
pub(super) fn write(draft: &mut Draft, face: FaceId, a: &Across) -> Result<(), SeamError> {
    let split = |cause| SeamError::Split { face, cause };
    let shape = || SeamError::SeamShape { face, edge: a.seam };
    // The holes' edges, each from its last cut back, so the edge keeps its first piece.
    let mut on_holes: Vec<(usize, Cut)> = a
        .holes
        .iter()
        .enumerate()
        .flat_map(|(k, h)| h.cuts.iter().enumerate().map(move |(j, c)| (2 * k + j, *c)))
        .collect();
    on_holes.sort_by(|p, q| p.1.edge.cmp(&q.1.edge).then(q.1.t.total_cmp(&p.1.t)));
    let mut at = vec![None; on_holes.len()];
    for (i, c) in on_holes {
        let (v, _) = draft.split_edge(c.edge, c.t).map_err(split)?;
        if let Some(slot) = at.get_mut(i) {
            *slot = Some(v);
        }
    }
    let at: Vec<VertexId> = at.into_iter().collect::<Option<_>>().ok_or_else(shape)?;
    // The seam from its last cut back: piece `i + 1` starts at cut `i`.
    let cuts: Vec<Cut> = a.holes.iter().flat_map(|h| h.cuts).collect();
    let mut pieces = vec![a.seam; cuts.len() + 1];
    let mut inner = Vec::with_capacity(cuts.len());
    for (i, c) in cuts.iter().enumerate().rev() {
        let (v, e) = draft.split_edge(a.seam, c.s).map_err(split)?;
        if let Some(p) = pieces.get_mut(i + 1) {
            *p = e;
        }
        inner.push(v);
    }
    let rec = draft.face(face).ok_or_else(shape)?.record().clone();
    let mut runs = Vec::with_capacity(a.holes.len());
    for (k, h) in a.holes.iter().enumerate() {
        let (lo, hi) = (at.get(2 * k), at.get(2 * k + 1));
        let (Some(&lo), Some(&hi), Some(lp)) = (lo, hi, rec.loops.get(h.lp)) else {
            return Err(shape());
        };
        runs.push(arcs(draft, lp, lo, hi).ok_or_else(shape)?);
    }
    let outer = rec.loops.get(a.outer).ok_or_else(shape)?;
    let template = outer
        .uses
        .iter()
        .find(|u| u.edge == a.seam)
        .ok_or_else(shape)?;
    let piece_use = |e: EdgeId, sense: Sense| {
        let mut u = template.clone();
        u.edge = e;
        u.sense = sense;
        u
    };
    let is_piece = |e: EdgeId| pieces.contains(&e);
    let mut merged: Vec<EdgeUse> = Vec::with_capacity(outer.uses.len() + 2 * cuts.len());
    let mut run: Option<Sense> = None;
    for u in &outer.uses {
        if !is_piece(u.edge) {
            run = None;
            merged.push(u.clone());
            continue;
        }
        if run == Some(u.sense) {
            continue;
        }
        run = Some(u.sense);
        let kept = pieces.iter().step_by(2).copied();
        if u.sense == Sense::Forward {
            for (k, p) in kept.enumerate() {
                merged.push(piece_use(p, Sense::Forward));
                if let Some((up, _)) = runs.get(k) {
                    merged.extend(up.iter().cloned());
                }
            }
        } else {
            let kept: Vec<EdgeId> = kept.collect();
            for (k, p) in kept.iter().enumerate().rev() {
                merged.push(piece_use(*p, Sense::Reversed));
                if let Some((_, down)) = k.checked_sub(1).and_then(|j| runs.get(j)) {
                    merged.extend(down.iter().cloned());
                }
            }
        }
    }
    // The seam loop starts where a run of pieces would wrap: one use of each sense, once.
    if merged.iter().filter(|u| u.edge == a.seam).count() != 2 {
        return Err(shape());
    }
    let loops: Vec<LoopRecord> = rec
        .loops
        .iter()
        .enumerate()
        .filter(|(i, _)| a.holes.iter().all(|h| h.lp != *i))
        .map(|(i, l)| {
            if i == a.outer {
                LoopRecord::new(merged.clone())
            } else {
                l.clone()
            }
        })
        .collect();
    draft.edit_face(face, |r| r.loops = loops);
    for (k, _) in a.holes.iter().enumerate() {
        let (Some(&below), Some(&dropped), Some(&above)) = (
            pieces.get(2 * k),
            pieces.get(2 * k + 1),
            pieces.get(2 * k + 2),
        ) else {
            return Err(shape());
        };
        let (Some(&lo), Some(&hi)) = (at.get(2 * k), at.get(2 * k + 1)) else {
            return Err(shape());
        };
        draft.remove_edge(dropped);
        if let Some(g) = draft.edge_mut(below) {
            g.ends[1] = lo;
        }
        if let Some(g) = draft.edge_mut(above) {
            g.ends[0] = hi;
        }
    }
    for v in inner {
        draft.remove_vertex(v);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Circle;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    /// A circle of radius `r` about `centre` in the plane square to `z`, starting toward
    /// `x`, over its whole period.
    fn circle(centre: Point3, x: Vec3, r: f64) -> (Curve, Extent1d) {
        let f = Frame::new(centre, Vec3::Z, x).unwrap();
        let c: Curve = Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        let period = c.domain().period().unwrap();
        (c, Extent1d::new(0.0, period).unwrap())
    }

    fn found(curve: &Curve, over: Extent1d) -> Option<Vec<(Point3, bool)>> {
        crossings(curve, over, &Frame::WORLD, 1e-6)
            .map(|v| v.into_iter().map(|(t, up)| (curve.point(t), up)).collect())
    }

    #[test]
    fn a_hole_across_the_ruling_is_crossed_twice_once_each_way() {
        // A circle about (10, 0, 0), starting off the plane: it crosses y = 0 at x 11 and 9.
        let (c, over) = circle(Point3::new(10.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0), 1.0);
        let got = found(&c, over).unwrap();
        assert_eq!(got.len(), 2, "{got:?}");
        let [(a, a_up), (b, b_up)] = got.as_slice() else {
            unreachable!()
        };
        assert!(a.y.abs() < 1e-12 && b.y.abs() < 1e-12, "{got:?}");
        assert!(
            (a.x - 9.0).abs() < 1e-9 && (b.x - 11.0).abs() < 1e-9,
            "{got:?}"
        );
        assert_ne!(a_up, b_up);
    }

    #[test]
    fn only_the_seams_half_of_the_plane_is_the_ruling() {
        // Behind the axis: none.
        let (c, over) = circle(Point3::new(-10.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0), 1.0);
        assert_eq!(found(&c, over).unwrap(), Vec::new());
        // About the axis: once, at x 10.
        let (c, over) = circle(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.0), 10.0);
        let got = found(&c, over).unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert!(
            got.iter().all(|(p, _)| (p.x - 10.0).abs() < 1e-9),
            "{got:?}"
        );
    }

    #[test]
    fn a_touch_or_a_crossing_at_an_end_is_not_proved() {
        // Touching y = 0 at (10, 0, 0): no count proves it single.
        let (c, over) = circle(Point3::new(10.0, 1.0, 0.0), Vec3::X, 1.0);
        assert_eq!(found(&c, over), None);
        // Starting on the plane.
        let (c, over) = circle(Point3::new(10.0, 0.0, 0.0), Vec3::X, 1.0);
        assert_eq!(found(&c, over), None);
    }
}
