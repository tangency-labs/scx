// Written for solidcorex. Apache-2.0.
//! Where the crease between two faces closes or turns over (PF2092, the pin's
//! `query::edge_turn::{crease_closings, cylinders_touch}`, PRs #27683 and the fillet work
//! before it). Two tubes mitred meet along an ellipse whose crease is convex on one side of
//! the points where the tubes are tangent and concave on the other: the edges on either side
//! of such a point are blended apart, and a tangent chain stops there
//! ([`ChainAngles::stop_where_creases_close`](crate::ChainAngles)).
//!
//! | pin | here |
//! |---|---|
//! | `edge_turn::faces_touch`: `Option<bool>`, a normal error read as `None` | [`faces_touch`] (crate-private): `Option<bool>`, errors other than a missing normal passed on |
//! | `edge_turn::crease_closings`: vertices in body order | [`crease_closings`]: vertices in id order (the pin's record order) |
//! | `edge_turn::cylinders_touch`: `Option<bool>` from frames and radii | [`cylinders_touch`]: `bool` from two [`Cylinder`]s, already valid |
//! | `tangent_edge::crease_turns`: `(t, point)`s; the f64 filter `crease_keeps_its_side` first; `Unsupported` past `MAX_POINTS` | [`crease_turns`]: [`CreaseTurns`] with [`Owed::CreaseTurns`]; no filter (one sampler); the samples charged to the caller's budget |
//!
//! **Not proofs.** As in the pin, the faces' normals are read at the middles of their
//! enclosures: [`crease_closings`] places a closing, it does not certify one. It only stops
//! a chain walk (no geometry is built from it), so no `Owed` is carried for it.
//! [`crease_turns`] places where an edge is to be cut (SolidCraft cuts the mitre there), so
//! its answer carries [`Owed::CreaseTurns`] whenever it sampled.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Cylinder;

use crate::along::{Edge, Faces, normals};
use crate::error::{BodyqError, BodyqRefusal};
use crate::joint::natural_normal;

/// Refuses an angle outside `(0, pi / 2)`.
fn angle_ok(angle: f64) -> Result<(), BodyqError> {
    if angle > 0.0 && angle < core::f64::consts::FRAC_PI_2 {
        Ok(())
    } else {
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    }
}

/// The distinct faces of `edge`'s fins, and how many fins it has.
fn faces_of(body: &Brep, edge: EdgeId) -> (Vec<FaceId>, usize) {
    let Some(e) = body.edge(edge) else {
        return (Vec::new(), 0);
    };
    let mut faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let fins = faces.len();
    faces.sort_unstable();
    faces.dedup();
    (faces, fins)
}

/// Whether the two faces of `edge` have normals within `angle` radians of one line at its
/// curve's parameter `t`, either way round: `|n_a x n_c| <= tan(angle) |n_a . n_c|`, from the
/// middles of the normals' enclosures (the pin's `faces_touch`). `None` for an edge not
/// between two faces (one fin, a seam, more than two), collapsed, or where a normal is not
/// enclosed.
///
/// # Errors
///
/// Those of the faces' readings other than a missing normal.
pub(crate) fn faces_touch(
    body: &Brep,
    edge: EdgeId,
    t: f64,
    angle: f64,
) -> Result<Option<bool>, BodyqError> {
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let fins: Vec<_> = e.fins().collect();
    let [fa, fc] = fins.as_slice() else {
        return Ok(None);
    };
    if fa.face == fc.face {
        return Ok(None);
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    // the jet from inside the edge: below its end, above anywhere else
    let side = if t >= interval.max() {
        Approach::Below
    } else {
        Approach::Above
    };
    let jet = curve.jet_over::<Ivl, 1>(Ivl::from(t), side);
    let p = Vec3::new(jet.point.x, jet.point.y, jet.point.z);
    let tangent = jet.d[0];
    let read = |fin: scx_brep::Fin| match natural_normal(body, edge, fin, p, tangent, t) {
        Ok(n) => Ok(n),
        // a face whose normal is not read there has none to compare (the pin's `None` for a
        // normal error)
        Err(BodyqError::Unsupported(_)) => Ok(None),
        Err(err) => Err(err),
    };
    let (Some(na), Some(nc)) = (read(*fa)?, read(*fc)?) else {
        return Ok(None);
    };
    let mid = |v: Vec3<Ivl>| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
    let (na, nc) = (mid(na), mid(nc));
    let (c, d) = (na.cross(nc).length(), na.dot(nc));
    if !(c.is_finite() && d.is_finite()) {
        return Ok(None);
    }
    Ok(Some(c <= fmath::tan(angle) * d.abs()))
}

/// The vertices where a crease closes: where exactly two edges meet that are each between two
/// faces (an edge on one face only, a seam, is passed by; any edge on more than two faces
/// rules the vertex out), the faces of the first (in id order) have normals within `angle`
/// radians of one line there ([`faces_touch`]), and the faces of one edge or the other part
/// by more than `angle` at its middle. Two tubes meeting at a mitre are tangent at two points
/// of the mitre's ellipse, and the edges on either side of such a point are a convex and a
/// concave edge, each blended on its own; an edge whose faces are tangent all along (a
/// round's side) has no crease to close. Each vertex once, in id order (the pin's
/// `crease_closings`).
///
/// The work is a normal reading on each face of the first edge at the vertex, then of both
/// edges at their middles, for each vertex with two such edges.
///
/// # Errors
///
/// Refused for an `angle` not in `(0, pi / 2)` ([`Tolerance`](BodyqRefusal::Tolerance));
/// Cancelled; those of the faces' readings other than a missing normal.
pub fn crease_closings(body: &Brep, angle: f64, stop: &Stop) -> Result<Vec<VertexId>, BodyqError> {
    angle_ok(angle)?;
    let mut out = Vec::new();
    for vertex in body.vertices() {
        stop.check()?;
        let v = vertex.id();
        let mut creases: Vec<EdgeId> = Vec::new();
        let mut other = false;
        let mut edges: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
        edges.sort_unstable();
        edges.dedup();
        for x in edges {
            let (faces, fins) = faces_of(body, x);
            match (faces.len(), fins) {
                (2, 2) => creases.push(x),
                (_, 0..=2) => {}
                _ => other = true,
            }
        }
        let [a, c] = creases[..] else {
            continue;
        };
        if other {
            continue;
        }
        let Some(edge) = body.edge(a) else {
            continue;
        };
        let [s, e] = edge.ends();
        if s == e {
            continue; // a closed edge: which end is meant is not said
        }
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            continue;
        };
        let t = if s == v {
            interval.min()
        } else {
            interval.max()
        };
        if faces_touch(body, a, t, angle)? != Some(true) {
            continue;
        }
        let mut crosses = false;
        for x in [a, c] {
            let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            let mid = 0.5 * (interval.min() + interval.max());
            crosses |= faces_touch(body, x, mid, angle)? == Some(false);
        }
        if crosses {
            out.push(v);
        }
    }
    Ok(out)
}

/// Whether two cylinders can touch: have parallel normals at a common point (the pin's
/// `cylinders_touch`). Both normals are square to both axes there, so for axes not parallel
/// the normal lies along their cross product `n`, and the cylinders touch only where their
/// axes lie `r1 + r2` or `|r1 - r2|` apart along `n` (two equal tubes whose axes meet, as at
/// a mitre, touch so). Within a ten-thousandth of the larger radius counts as touching (the
/// pin's constant). Two cylinders with parallel axes (`|z1 x z2| <= 1e-9`, the pin's) meet
/// along lines, each with one pair of normals all along it, and are given as not touching:
/// no crease between them turns over.
#[must_use]
pub fn cylinders_touch(a: &Cylinder, b: &Cylinder) -> bool {
    let (o1, z1, r1) = (a.frame().origin(), *a.frame().z(), a.radius().mm().abs());
    let (o2, z2, r2) = (b.frame().origin(), *b.frame().z(), b.radius().mm().abs());
    let n = z1.cross(z2);
    let Some(n) = n.normalized().filter(|_| n.length() > 1e-9) else {
        return false;
    };
    let n = Vec3::from(n);
    let apart = (o2 - o1).dot(n).abs();
    let tol = 1e-4 * r1.max(r2);
    (apart - (r1 + r2)).abs() <= tol || (apart - (r1 - r2).abs()).abs() <= tol
}

/// Points [`crease_turns`] samples on each piece of an edge between its curve's and its
/// pcurves' knots (the pin's `TURN_SAMPLES`).
const TURN_SAMPLES: usize = 16;

/// Halvings that place a turn of the crease to rounding (the pin's `TURN_HALVINGS`).
const TURN_HALVINGS: usize = 64;

/// Where an edge's crease turns over ([`crease_turns`]).
#[derive(Debug, Clone, PartialEq)]
pub struct CreaseTurns {
    /// Each turn strictly inside the edge: its curve's parameter and point there, in order.
    pub turns: Vec<(f64, Point3)>,
    /// [`Owed::CreaseTurns`] where the crease was sampled (the turns, and that there are no
    /// others, are not proved); `None` where the answer needed no sampling (two planes, or
    /// one surface oriented alike on both sides).
    pub owed: Option<Owed>,
}

/// The places strictly inside `edge` where its crease turns over, from convex to concave
/// (the pin's `tangent_edge::crease_turns`). Two tubes meeting at a mitre are tangent where
/// the mitre's ellipse crosses the plane square to their axes' plane, and the ellipse is
/// convex on one side of that point and concave on the other.
///
/// The crease's side at `t` is the sign of `(n_a x n_c) . C'(t)`, `n_a` and `n_c` the faces'
/// normals oriented coherently across the edge and `C'` the curve's derivative: both normals
/// are square to the edge, so their cross product runs along it and changes direction only
/// where they are parallel. A sample counts only where the faces part by more than `smooth`
/// radians, `|n_a x n_c| > sin(smooth) |n_a| |n_c|`: along a smooth edge, such as a round's
/// side, the sign is rounding. Each piece between the curve's and the pcurves' knots is
/// sampled at 16 points, and each change of sign between two counted samples is halved down
/// to rounding (64 halvings at most). The values are the middles of their enclosures: a turn
/// is placed, not proved ([`Owed::CreaseTurns`]). A turn within a millionth of the interval
/// of an end is a crease closing at a vertex, not a turn inside the edge (the pin's margin).
///
/// No turns, and nothing owed, for an edge between two planes or on one surface oriented
/// alike on both sides. The pin first reads every sample in f64 and skips the interval
/// sampler where all keep one clear side (`crease_keeps_its_side`, a speed filter); here the
/// one sampler runs.
///
/// The work is one normal pair per sample, charged to `budget` (the pin's `MAX_POINTS`
/// bound), and beside a face read through its use what is walked before the first: the uses up to
/// the edge's, the knots and pieces of its curve and pcurves.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed or one-sided edge and a `smooth`
/// not in `(0, pi / 2)` ([`Tolerance`](BodyqRefusal::Tolerance)); Unsupported for more than
/// two faces or a face read neither by a field nor through its use; Exhausted or Cancelled.
pub fn crease_turns(
    body: &Brep,
    edge: EdgeId,
    smooth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CreaseTurns, BodyqError> {
    angle_ok(smooth)?;
    let none = CreaseTurns {
        turns: Vec::new(),
        owed: None,
    };
    let (faces, _) = faces_of(body, edge);
    let planes = faces.iter().all(|&f| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), scx_surface::Surface::Plane(_)))
    });
    if planes {
        return Ok(none);
    }
    let run = Edge::metered(body, edge, budget, stop)?;
    let pieces = match &run.faces {
        Faces::Same => return Ok(none),
        Faces::Two(_) => run.pieces(),
        Faces::Uses { sides, .. } => run.pieces_with(sides.iter(), budget, stop)?,
    };
    let open = fmath::sin(smooth);
    // the crease's side at `t`, and whether the faces part by more than `smooth` there;
    // `None` where a normal or the derivative is not enclosed
    let side = |t: f64| -> Option<(f64, bool)> {
        let below = t >= run.hi;
        let jet = run.curve.jet_over::<Ivl, 1>(
            Ivl::from(t),
            if below {
                Approach::Below
            } else {
                Approach::Above
            },
        );
        let p = Vec3::new(jet.point.x, jet.point.y, jet.point.z);
        let dp = jet.d[0];
        let [na, nc] = match &run.faces {
            Faces::Same => return None,
            Faces::Two(f) => normals(f, p)?,
            Faces::Uses { sides, .. } => {
                let [a, c] = &**sides;
                [a.normal_at(p, dp, t)?, c.normal_at(p, dp, t)?]
            }
        };
        let mid = |v: Vec3<Ivl>| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
        let (na, nc, h) = (mid(na), mid(nc), mid(dp));
        let x = na.cross(nc);
        let along = x.dot(h);
        let parted = x.length() > open * na.length() * nc.length();
        along.is_finite().then_some((along, parted))
    };
    let mut samples: Vec<(f64, f64)> = Vec::new();
    for (s0, s1) in pieces {
        for j in 0..=TURN_SAMPLES {
            stop.check()?;
            budget.charge(1)?;
            #[allow(
                clippy::cast_precision_loss,
                reason = "a sample's place on a piece: j <= TURN_SAMPLES = 16"
            )]
            let t = s0 + (s1 - s0) * (j as f64 / TURN_SAMPLES as f64);
            if let Some((along, true)) = side(t) {
                samples.push((t, along));
            }
        }
    }
    let (t0, t1) = (run.lo, run.hi);
    let margin = (t1 - t0).abs() * 1e-6;
    let mut turns: Vec<(f64, Point3)> = Vec::new();
    for w in samples.windows(2) {
        let &[(a, sa), (z, sz)] = w else {
            continue;
        };
        if sa * sz >= 0.0 {
            continue;
        }
        let (mut lo, mut hi, mut s_lo) = (a, z, sa);
        for _ in 0..TURN_HALVINGS {
            let m = 0.5 * (lo + hi);
            if !(m > lo && m < hi) {
                break;
            }
            stop.check()?;
            budget.charge(1)?;
            match side(m) {
                Some((s, _)) if (s > 0.0) == (s_lo > 0.0) => {
                    lo = m;
                    s_lo = s;
                }
                Some(_) => hi = m,
                None => break,
            }
        }
        let t = 0.5 * (lo + hi);
        if t > t0 + margin && t < t1 - margin && turns.last().is_none_or(|(p, _)| t - p > margin) {
            turns.push((t, run.curve.point(t)));
        }
    }
    Ok(CreaseTurns {
        turns,
        owed: Some(Owed::CreaseTurns),
    })
}
