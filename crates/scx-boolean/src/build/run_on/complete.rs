// Written for solidcorex. Apache-2.0.
//! A merged group that holds no seam, completed along its cylinder's own seam ruling: the
//! pin's `complete_merged_face_seam` (`split_at_seam` over the intervals `MergeIntervals`
//! finds) where the group has no seam at all to run on ([`super`] runs one on), row PF2691.
//!
//! A right- and a left-handed thread groove united: each groove's crest is one face on a
//! cylinder, a band that goes round it eight times without closing, so neither has a seam.
//! The two crests' pieces merge into one face that winds round the cylinder at its bottom and
//! at its top, so its loops cannot be written without a seam. The pin puts the surface's own
//! seam in: the ruling at the surface's angle 0, cut where it crosses the face's boundary, its
//! pieces inside the face kept as seam edges, the boundary edges it crosses split there. Here
//! the same ruling is cut into the same pieces, each piece a new line edge in the one face of
//! the group it lies in, which it cuts in two; the walk then keeps them both ways, as it keeps
//! [`super`]'s run-on. Edges inside the group that already lie along the ruling (the two
//! grooves' coincident end caps met the crests there) are followed, as [`super`] follows them.
//!
//! Everything is decided before the draft is touched, from the ruling's stops in order along
//! the axis: the vertices of the group's edges on the ruling (within the zone of its
//! half-plane), and the crossings of its edges with it, each proved single and transversal by
//! [`scx_brep::seam::crossings`] away from an edge's ends; near an end on the half-plane's plane,
//! a stretch is proved to cross that plane at most once (`Curve::plane_crossings`), so its one
//! crossing there is the end's vertex, or is found and taken as its own stop. Every two stops
//! lie farther than the zone apart. Between two stops the ruling runs along an edge of the
//! group, inside one face of it, or outside it (through a hole, or past the group): read at
//! each stop from the side the face lies on, the uses there turning about the face's normal
//! (a forward use has its face on its left), and the two readings agree. Each face is cut at
//! most once, along one of its loops through both stops; each edge is crossed at most once.
//! Anything else is not proved, and [`super::super::splice`] goes on to its slits, as it did
//! before this route.
//!
//! Only a cylinder: on a cone the half-plane also meets the other nappe past the apex, and a
//! sphere's or a torus's ruling is an arc; the pin completes those too (not built here yet).

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use scx_brep::{Document, EdgeId, EdgeShape, FaceId, PcurveWriteError, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Cut, Route, Ruling, piece};
use crate::build::{defect, inside};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// Halvings of an edge's interval toward an end on the plane before its stretch there is
/// given up.
const HALVINGS: u32 = 24;
/// Bisection steps for a crossing in an end's stretch.
const ROOT_STEPS: u32 = 120;

/// The completed seam of the group `faces` (module docs), `zone` the body's resolution.
pub(super) fn plan(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    zone: f64,
    doc: Document,
) -> Result<Route, BooleanError> {
    let Some(sh) = shape(m, faces, survivor) else {
        return Ok(Route::NotShape);
    };
    // Not proved: the slits are tried, as before this route (the draft is unchanged).
    match proved(m, faces, &sh, zone) {
        Some(found) => write(m, &sh, &found, doc).map(Route::Cut),
        None => Ok(Route::NotShape),
    }
}

/// The ruling's half-plane, through the axis on the side of the survivor's angle 0, and the
/// group's edges (`used`, those inside `inner`).
struct Shape {
    frame: Frame,
    used: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// The shape: the survivor on a cylinder, and no face of the group using an edge twice.
fn shape(m: &Imprint, faces: &[FaceId], survivor: FaceId) -> Option<Shape> {
    let Surface::Cylinder(cyl) = m.draft.face(survivor)?.surface() else {
        return None;
    };
    let axis = *cyl.frame();
    let mut used: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in m.draft.face(f)?.record().loops.iter().flat_map(|l| &l.uses) {
            used.insert(u.edge);
            if !once.insert(u.edge) {
                return None;
            }
        }
    }
    let frame = Frame::new(axis.origin(), axis.z().as_vec(), axis.x().as_vec())?;
    let inner = inside(m, faces).into_iter().collect();
    Some(Shape { frame, used, inner })
}

/// Where the ruling stops: a vertex on it, or a crossing of an edge at `t`.
#[derive(Clone, Copy, PartialEq)]
enum At {
    Vertex(VertexId),
    Cross { edge: EdgeId, t: f64 },
}

/// A stop, `h` its height along the axis.
#[derive(Clone, Copy)]
struct Stop {
    h: f64,
    at: At,
}

/// What [`proved`] decided: the edges inside the group the ruling runs along, the crossings
/// to split, and the pieces, each between two stops (by their index in `stops`) in a face and
/// one of its loops.
struct Found {
    along: Vec<EdgeId>,
    stops: Vec<Stop>,
    pieces: Vec<(usize, FaceId, usize)>,
}

/// The stops, the edges along the ruling and the pieces, each proved (module docs); `None`
/// where any is not.
fn proved(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Option<Found> {
    let frame = &sh.frame;
    let (o, x, y, z) = (
        frame.origin(),
        frame.x().as_vec(),
        frame.y().as_vec(),
        frame.z().as_vec(),
    );
    let on = |p: Point3| {
        let d = p - o;
        d.dot(y).abs() <= zone && d.dot(x) > zone
    };
    let height = |p: Point3| (p - o).dot(z);
    let point = |w: VertexId| m.draft.vertex(w).map(scx_brep::Vertex::point);
    let mut stops: Vec<Stop> = Vec::new();
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    let mut along: Vec<(EdgeId, [VertexId; 2])> = Vec::new();
    for &e in &sh.used {
        let view = m.draft.edge(e)?;
        let ends = view.ends();
        for w in ends {
            let p = point(w)?;
            if seen.insert(w) && on(p) {
                stops.push(Stop {
                    h: height(p),
                    at: At::Vertex(w),
                });
            }
        }
        let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
            return None;
        };
        let near = |t: f64| (curve.point(t) - o).dot(y).abs() <= zone;
        let end_on = [near(interval.min()), near(interval.max())];
        // A line with both ends on the ruling lies along it.
        if matches!(curve, Curve::Line(_)) && on(point(ends[0])?) && on(point(ends[1])?) {
            along.push((e, ends));
            continue;
        }
        for t in strict(curve, *interval, frame, zone, end_on)? {
            stops.push(Stop {
                h: height(curve.point(t)),
                at: At::Cross { edge: e, t },
            });
        }
    }
    stops.sort_by(|a, b| a.h.total_cmp(&b.h));
    if stops
        .windows(2)
        .any(|w| matches!(w, [a, b] if b.h - a.h <= zone))
    {
        return None;
    }
    // Each edge crossed once at most.
    let mut crossed: BTreeSet<EdgeId> = BTreeSet::new();
    for s in &stops {
        if let At::Cross { edge, .. } = s.at
            && !crossed.insert(edge)
        {
            return None;
        }
    }
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut runs: Vec<EdgeId> = Vec::new();
    let mut pieces: Vec<(usize, FaceId, usize)> = Vec::new();
    for (k, pair) in stops.windows(2).enumerate() {
        let [a, b] = pair else { return None };
        if let (At::Vertex(v), At::Vertex(w)) = (a.at, b.at)
            && let Some(&(e, _)) = along
                .iter()
                .find(|(_, ends)| *ends == [v, w] || *ends == [w, v])
        {
            if sh.inner.contains(&e) {
                runs.push(e);
            }
            continue;
        }
        let up = side(m, &members, a.at, z)?;
        let down = side(m, &members, b.at, -z)?;
        match (up, down) {
            (Enters::Nothing, Enters::Nothing) => {}
            (Enters::Face(f, lp), q) if q == Enters::Face(f, lp) => {
                if pieces.iter().any(|&(_, g, _)| g == f) {
                    return None;
                }
                pieces.push((k, f, lp));
            }
            _ => return None,
        }
    }
    // An edge along the ruling that no two neighbouring stops run along is not proved.
    if along
        .iter()
        .any(|(e, _)| sh.inner.contains(e) && !runs.contains(e))
    {
        return None;
    }
    Some(Found {
        along: runs,
        stops,
        pieces,
    })
}

/// What the ruling enters from a stop.
#[derive(Clone, Copy, PartialEq)]
enum Enters {
    /// No face of the group.
    Nothing,
    /// This face, its loop through the stop.
    Face(FaceId, usize),
}

/// The face of `members` and its loop that the ruling enters from the stop `at` in the
/// direction `dir`; `None` where that is not proved (two faces, a use along `dir`, a loop
/// through the vertex twice).
fn side(m: &Imprint, members: &BTreeSet<FaceId>, at: At, dir: Vec3) -> Option<Enters> {
    let mut found: Vec<(FaceId, usize)> = Vec::new();
    match at {
        At::Cross { edge, t } => {
            let view = m.draft.edge(edge)?;
            let Some(EdgeShape::Curve { curve, .. }) = view.shape() else {
                return None;
            };
            let p = curve.point(t);
            let d = curve.jet::<1>(t, Approach::Above).d[0];
            for fin in view.fins().filter(|f| members.contains(&f.face)) {
                let n = normal(m, fin.face, p)?;
                let travel = if fin.sense == Sense::Forward { d } else { -d };
                let left = n.cross(travel).dot(dir);
                if left == 0.0 {
                    return None;
                }
                if left > 0.0 {
                    let lp = m
                        .draft
                        .face(fin.face)?
                        .record()
                        .loops
                        .iter()
                        .position(|l| l.uses.iter().any(|u| u.edge == edge))?;
                    found.push((fin.face, lp));
                }
            }
        }
        At::Vertex(v) => {
            let p = m.draft.vertex(v)?.point();
            for &f in members {
                let n = normal(m, f, p)?;
                for (li, lp) in m.draft.face(f)?.record().loops.iter().enumerate() {
                    let len = lp.uses.len();
                    let mut through = 0;
                    for (i, u_in) in lp.uses.iter().enumerate() {
                        let g = m.draft.edge(u_in.edge)?;
                        if g.geometry().end(u_in.sense) != v {
                            continue;
                        }
                        through += 1;
                        let u_out = lp.uses.get((i + 1) % len)?;
                        // Both uses turned away from `v`, against the arrival and along the leaving.
                        let back = leaving(m, u_in.edge, flip(u_in.sense))?;
                        let ahead = leaving(m, u_out.edge, u_out.sense)?;
                        // The face lies counterclockwise about `n` from `ahead` round to `back`.
                        let angle =
                            |w: Vec3| scx_num::fmath::atan2(n.dot(dir.cross(w)), dir.dot(w));
                        let (a, c) = (angle(ahead), angle(back));
                        let ccw = |from: f64, to: f64| (to - from).rem_euclid(TAU);
                        let (to_dir, to_back) = (ccw(a, 0.0), ccw(a, c));
                        // Along a use, or a corner of no angle: not proved.
                        let round = ROUNDING * TAU;
                        if a.abs() <= round
                            || c.abs() <= round
                            || to_back <= round
                            || (to_dir - to_back).abs() <= round
                        {
                            return None;
                        }
                        if to_dir < to_back {
                            found.push((f, li));
                        }
                    }
                    if through > 1 {
                        return None;
                    }
                }
            }
        }
    }
    match found.as_slice() {
        [] => Some(Enters::Nothing),
        [(f, lp)] => Some(Enters::Face(*f, *lp)),
        _ => None,
    }
}

/// The relative rounding of an angle read from tangents by `atan2` (a few units of
/// `f64::EPSILON`), below which two of them are not told apart.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

const fn flip(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// The tangent of `edge` at the end it starts from when run in `sense`, pointing along it.
fn leaving(m: &Imprint, edge: EdgeId, sense: Sense) -> Option<Vec3> {
    let Some(EdgeShape::Curve { curve, interval }) = m.draft.edge(edge)?.shape() else {
        return None;
    };
    Some(match sense {
        Sense::Forward => curve.jet::<1>(interval.min(), Approach::Above).d[0],
        Sense::Reversed => -curve.jet::<1>(interval.max(), Approach::Below).d[0],
    })
}

/// The front normal of `face` (a cylinder's) at `p`.
fn normal(m: &Imprint, face: FaceId, p: Point3) -> Option<Vec3> {
    let Surface::Cylinder(c) = m.draft.face(face)?.surface() else {
        return None;
    };
    let f = c.frame();
    let d = p - f.origin();
    let radial = d - f.z().as_vec() * d.dot(f.z().as_vec());
    let len = radial.length();
    (len > 0.0).then(|| radial * (c.sense().sign() / len))
}

/// The crossings of `curve` over `over` with the ruling half-plane of `frame` that are not an
/// end on its plane (`end_on`): [`scx_brep::seam::crossings`] between, and in each end's
/// stretch proved to cross the plane at most once, the one crossing found where it is farther
/// than `zone` from the end (nearer, it is the end's vertex). `None` where not proved.
fn strict(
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
            let t = root(off, end, reach);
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
            scx_brep::seam::crossings(curve, iv, frame, zone)?
                .into_iter()
                .map(|(t, _)| t),
        );
    }
    out.sort_by(f64::total_cmp);
    Some(out)
}

/// The root of `f` between `a` and `b`, where `f` changes sign once, by bisection.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let above = f(a) > 0.0;
    for _ in 0..ROOT_STEPS {
        let m = 0.5 * (a + b);
        if m == a || m == b {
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

/// Splits the crossed edges and adds the pieces, each cutting its face's loop in two.
fn write(
    m: &mut Imprint,
    sh: &Shape,
    f: &Found,
    doc: Document,
) -> Result<Result<Cut, PcurveWriteError>, BooleanError> {
    let mut at: BTreeMap<usize, VertexId> = BTreeMap::new();
    for (k, s) in f.stops.iter().enumerate() {
        let v = match s.at {
            At::Vertex(v) => v,
            // `proved` found each `t` strictly inside its edge, each edge crossed once.
            At::Cross { edge, t } => m.draft.split_edge(edge, t).map_err(|_| defect())?.0,
        };
        at.insert(k, v);
    }
    let mut cut = Cut {
        faces: BTreeMap::new(),
        edges: f.along.clone(),
    };
    let ruling = Ruling::Line {
        dir: sh.frame.z().as_vec(),
    };
    for &(k, face, lp) in &f.pieces {
        let (Some(&v), Some(&c)) = (at.get(&k), at.get(&(k + 1))) else {
            return Err(defect());
        };
        match piece(
            m,
            (ruling, &sh.frame),
            (face, lp, None),
            sh.frame.origin(),
            [v, c],
            doc,
        )? {
            Ok((edge, loops)) => {
                cut.edges.push(edge);
                cut.faces.insert(face, loops);
            }
            Err(e) => return Ok(Err(e)),
        }
    }
    Ok(Ok(cut))
}
