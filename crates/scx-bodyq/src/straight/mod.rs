// Written for solidcorex. Apache-2.0.
//! The direction faces run straight along, and the direction into a face from its edge (pin
//! #22066, PF14): [`face_straying`] bounds how far a face strays across a direction,
//! [`face_run`] gives the band of directions a plane or cylinder face runs along within the
//! zone, [`straight_candidates`] the directions a set of faces may run along, and
//! [`straight_direction`] proves one for them all; [`edge_inward`] is the unit direction into a
//! face from the middle of its edge.
//!
//! | pin | here |
//! |---|---|
//! | `face_straying(k, b, f, d) -> Option<f64>` | [`face_straying`]: a missing face and a `d` of no length refused, a box that runs out of budget an error; `None` where no bound is proved |
//! | the zone from the session (`zone_tolerance`) | the document's resolution's zone, or the caller's for [`face_run`] |
//! | `wall_error(.., reach)` | its `reach = false` form only: `prism_section` has its own wall test |
//! | `Straight` (ops), `straight_direction(&[(&Body, &Order, usize)])` | [`Straight`], [`straight_direction`] over `(&Brep, FaceId)`; each face's surface and size read once |
//! | `edge_inward` (binormal of the face use) | [`edge_inward`]: the natural normal crossed with the fin's run, the loops being about the natural normal |

mod search;

pub use search::{FaceRun, StraightBy, StraightCandidates, inside, straight_candidates};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId};
use scx_num::budget::Budget;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Definition, Surface};

use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::ABOVE;
use crate::tight::tight_box_charged;

/// The direction a set of faces runs straight along, as [`straight_direction`] finds it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Straight {
    /// Every face runs straight along the unit `direction` within the zone ([`face_straying`]).
    /// `direction` is in a canonical sense (its largest component positive); `by` says which
    /// faces gave it (indices into the faces passed).
    Along {
        /// The unit direction, in its canonical sense.
        direction: UnitVec3,
        /// Which faces gave it.
        by: StraightBy,
    },
    /// The faces give no direction: no two planes among them are proved apart, and none is a
    /// cylinder.
    Undetermined,
    /// Face `face` (an index into the faces passed) strays across the first direction tried by
    /// more than the zone, and it is proved that no direction is one [`face_straying`] accepts
    /// for every plane and cylinder among the faces. A face with no band (a spline net) that
    /// strays while some candidate is inside every band proves nothing, and gives
    /// [`Straight::Undecided`] instead.
    NotStraight {
        /// The face, as an index into the faces passed.
        face: usize,
    },
    /// No bound is proved for face `face` (an index into the faces passed) along the first
    /// direction tried (a surface kind [`face_straying`] does not cover), and no other
    /// candidate proves every face straight.
    Unproved {
        /// The face, as an index into the faces passed.
        face: usize,
    },
    /// No candidate proves every face straight, and the search for a direction inside every
    /// band was not decided: there may be a direction that does. Not a refusal of the faces.
    Undecided,
}

/// How a face's surface strays across a direction.
#[derive(Clone, Copy)]
enum Wall<'a> {
    /// A plane, by its unit normal.
    Plane(UnitVec3),
    /// A cylinder, by its unit axis.
    Axis(UnitVec3),
    /// A surface ruled straight along a unit direction (an extrusion, whatever its profile).
    Ruled(UnitVec3),
    /// A spline net: positive weights make its hull a bound on the surface.
    Net(&'a NurbsSurface<3>),
    /// None proved.
    None,
}

/// What [`face_straying`] reads of a face, read once.
#[derive(Clone, Copy)]
struct Facts<'a> {
    wall: Wall<'a>,
    /// The diagonal of the face's tight box; `None` where no bound is proved for want of it.
    size: Option<f64>,
    /// The distance of a procedural surface's net from its definition (0 for others).
    definition: f64,
}

/// Face `face`'s [`Facts`]: the box is read only for a surface a bound is proved for.
fn facts<'a>(
    body: &'a Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Facts<'a>, BodyqError> {
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let origin = Point2::new(0.0, 0.0);
    let (wall, definition) = match f.surface() {
        Surface::Plane(p) => (Wall::Plane(p.normal(origin)), 0.0),
        Surface::Cylinder(c) => (Wall::Axis(c.frame().z()), 0.0),
        Surface::Nurbs(n) => (Wall::Net(n), 0.0),
        Surface::Procedural(p) => match p.definition() {
            // ruled along its direction exactly: the face is the definition
            Definition::Extrusion(x) => (
                x.along()
                    .length_and_unit()
                    .map_or(Wall::None, |(_, a)| Wall::Ruled(a)),
                0.0,
            ),
            // the bound promised is proved: a sampled net's estimate is not one (row PF7071)
            _ if p.pad_is_estimate() => (
                Wall::Net(p.net()),
                p.proved_gap(budget, cx.stop)
                    .map_err(|e| BodyqError::of_surface(e, face))?,
            ),
            _ => (Wall::Net(p.net()), p.bound()),
        },
        _ => (Wall::None, 0.0),
    };
    let proved = !matches!(wall, Wall::None) && definition >= 0.0 && definition.is_finite();
    let size = if proved {
        let b = tight_box_charged(body, Entity::Face(face), cx.scratch, budget, cx.stop)?;
        let (lo, hi) = (b.min(), b.max());
        let size = Vec3::new(hi.x - lo.x, hi.y - lo.y, hi.z - lo.z).length();
        size.is_finite().then_some(size)
    } else {
        None
    };
    Ok(Facts {
        wall,
        size,
        definition,
    })
}

/// The unit `d`, made unit at any finite length; refused for one of no length or not finite.
fn unit(d: Vec3) -> Result<UnitVec3, BodyqError> {
    d.length_and_unit()
        .map(|(_, u)| u)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoDirection))
}

/// A whole bound on how far face `face` of `body` strays across the direction `d`: the face lies
/// within the bound of a surface swept along `d`. A plane by its normal against `d`, a cylinder
/// by its axis, an extrusion by its direction, a spline net (a procedural surface's among them)
/// by its rows, however far they run along `d`, each over the face's own size: the diagonal of
/// its tight box, curved edges included. A procedural surface's net adds its distance from the
/// definition. A face whose bound is within the zone runs straight along `d`.
///
/// `None` where no bound is proved: a cone, sphere or torus; a net of fewer than two rows or
/// columns or more than 16 384 points, with a point or weight not finite, a weight not
/// positive, or the least weight under 1e-6 of the largest; a size or definition distance not
/// finite.
///
/// # Errors
///
/// Refused for a face the body does not have or a `d` of no length or not finite; the tight
/// box's errors, running out of budget among them.
pub fn face_straying(
    body: &Brep,
    face: FaceId,
    d: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<f64>, BodyqError> {
    let d = unit(d)?;
    let mut budget = cx.budget();
    let f = facts(body, face, cx, &mut budget)?;
    straying(&f, d, &mut budget)
}

/// [`face_straying`] of a face's [`Facts`].
fn straying(f: &Facts<'_>, d: UnitVec3, budget: &mut Budget) -> Result<Option<f64>, BodyqError> {
    let Some(size) = f.size else {
        return Ok(None);
    };
    let d = *d;
    let wall = match f.wall {
        Wall::Plane(n) => {
            let error = 1024.0
                * f64::EPSILON
                * ((n.x * d.x).abs() + (n.y * d.y).abs() + (n.z * d.z).abs() + 1.0);
            Some((n.dot(d).abs() + error) * size * 2.0)
        }
        Wall::Axis(a) | Wall::Ruled(a) => {
            Some((a.cross(d).length() + 1024.0 * f64::EPSILON) * size * 4.0)
        }
        Wall::Net(n) => net_error(n, d, budget)?,
        Wall::None => None,
    };
    Ok(wall.map(|w| w + f.definition))
}

/// How far a spline net's surface strays from its first row's (or column's) curve swept along
/// the unit `d`: twice the furthest any point of a row strays across `d` from the row's first,
/// with the weights' distance from rank one (positive weights keep the normalised convex
/// coefficients, their error bounded by the least weight), the better of rows and columns.
fn net_error(
    net: &NurbsSurface<3>,
    d: Vec3,
    budget: &mut Budget,
) -> Result<Option<f64>, BodyqError> {
    let points = net.points();
    let weights = net.weights();
    let (rows, cols) = (points.nrows(), points.ncols());
    let Some(count) = rows.checked_mul(cols) else {
        return Ok(None);
    };
    if rows < 2 || cols < 2 || count > 16_384 {
        return Ok(None);
    }
    budget.charge(u64::try_from(count).unwrap_or(u64::MAX))?;
    let at = |i: usize, j: usize| -> Option<(Vec3, f64)> {
        let [x, y, z] = *points.get(i, j)?;
        let w = match weights {
            Some(w) => *w.get(i, j)?,
            None => 1.0,
        };
        Some((Vec3::new(x, y, z), w))
    };
    let mut max_w: f64 = 0.0;
    let mut magnitude: f64 = 1.0;
    for i in 0..rows {
        for j in 0..cols {
            let Some((p, w)) = at(i, j) else {
                return Ok(None);
            };
            if !(p.is_finite() && w.is_finite() && w > 0.0) {
                return Ok(None);
            }
            max_w = max_w.max(w);
            magnitude = magnitude.max(p.length());
        }
    }
    let mut min_w: f64 = 1.0;
    for i in 0..rows {
        for j in 0..cols {
            if let Some((_, w)) = at(i, j) {
                min_w = min_w.min(w / max_w);
            }
        }
    }
    if min_w < 1e-6 {
        return Ok(None);
    }
    let mut best = f64::INFINITY;
    for transpose in [false, true] {
        let get = |i: usize, j: usize| if transpose { at(j, i) } else { at(i, j) };
        let (groups, length) = if transpose {
            (cols, rows)
        } else {
            (rows, cols)
        };
        let (mut variation, mut rank_error): (f64, f64) = (0.0, 0.0);
        let Some((_, w00)) = get(0, 0) else {
            return Ok(None);
        };
        for i in 0..groups {
            let Some((base, bw)) = get(i, 0) else {
                return Ok(None);
            };
            for j in 0..length {
                let (Some((point, w)), Some((_, w0j))) = (get(i, j), get(0, j)) else {
                    return Ok(None);
                };
                variation = variation.max((point - base).cross(d).length());
                let lhs = w / max_w * (w00 / max_w);
                let rhs = bw / max_w * (w0j / max_w);
                rank_error = rank_error.max((lhs - rhs).abs());
            }
        }
        let square = min_w * min_w;
        let error = 2.0 * variation
            + 8.0 * magnitude * rank_error / square
            + 2048.0 * f64::EPSILON * magnitude / square;
        best = best.min(error);
    }
    Ok(best.is_finite().then_some(best))
}

/// [`FaceRun`] of face `face` of `body`, its band for the zone `zone`: [`face_straying`]'s plane
/// or cylinder term solved for the direction, with a margin, so that a unit `d` inside the band
/// is one along which [`face_straying`] is within the zone.
///
/// - A plane strays by `(|n · d| + 1024ε (Σ|nᵢ dᵢ| + 1)) · 2 · size`: `Σ|nᵢ dᵢ| < 2` takes 3072ε,
///   the dot product and `d`'s rounding 8ε more, and `1 + 1e-12` the normal's length, so
///   `slope = (room / (2 size) - 3080ε) / (1 + 1e-12)`.
/// - A cylinder strays by `(|a × d| + 1024ε) · 4 · size`:
///   `slope = (room / (4 size) - 1032ε) / (1 + 1e-12)`.
///
/// `room` is the zone less the definition's distance, rounded down. A band of no width (a face
/// too large for the zone) is kept: nothing is inside it. Any other surface, or a size not
/// found, is [`FaceRun::Other`].
///
/// # Errors
///
/// Refused for a face the body does not have; the tight box's errors.
pub fn face_run(
    body: &Brep,
    face: FaceId,
    zone: Length,
    cx: &mut Cx<'_>,
) -> Result<FaceRun, BodyqError> {
    let mut budget = cx.budget();
    let f = facts(body, face, cx, &mut budget)?;
    Ok(run_of(&f, zone.mm()))
}

/// [`face_run`] of a face's [`Facts`].
fn run_of(f: &Facts<'_>, zone: f64) -> FaceRun {
    let Some(size) = f.size else {
        return FaceRun::Other;
    };
    // rounded down: the difference within an ulp of the larger
    let room = zone - f.definition - f64::EPSILON * zone.abs().max(f.definition.abs());
    match f.wall {
        Wall::Plane(normal) => FaceRun::Plane {
            normal,
            slope: (room / (2.0 * size) - 3080.0 * f64::EPSILON) / (1.0 + 1e-12),
        },
        Wall::Axis(axis) => FaceRun::Axis {
            axis,
            slope: (room / (4.0 * size) - 1032.0 * f64::EPSILON) / (1.0 + 1e-12),
        },
        Wall::Ruled(_) | Wall::Net(_) | Wall::None => FaceRun::Other,
    }
}

/// The direction a set of `faces` (each with its body: the faces may be of several bodies)
/// runs straight along within the document's zone, proved.
///
/// The candidates are [`straight_candidates`]': first the cross product of the two plane
/// normals furthest from parallel; when that one is outside a band, a direction inside every
/// band; then each cylinder axis. Each is tried in turn, and the first along which every face
/// strays by no more than the zone ([`face_straying`]) is the answer. Faces of other kinds give
/// no candidate and no band, but are proved along one when [`face_straying`] covers them; so
/// extrusions and parallel planes alone are [`Straight::Undetermined`]. When no candidate
/// proves every face and the search for a direction inside every band was not decided, the
/// answer is [`Straight::Undecided`]; so is it when the first face to stray has no band and a
/// candidate is inside every band (a review on #22066).
///
/// # Errors
///
/// Refused for a face its body does not have; the tight boxes' errors, running out of budget
/// among them.
pub fn straight_direction(
    faces: &[(&Brep, FaceId)],
    cx: &mut Cx<'_>,
) -> Result<Straight, BodyqError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut budget = cx.budget();
    let mut read = Vec::with_capacity(faces.len());
    for &(body, face) in faces {
        read.push(facts(body, face, cx, &mut budget)?);
    }
    let runs: Vec<FaceRun> = read.iter().map(|f| run_of(f, zone)).collect();
    let candidates = straight_candidates(&runs);
    let mut first = None;
    for &(d, by) in &candidates.directions {
        let mut failed = None;
        for (i, f) in read.iter().enumerate() {
            match straying(f, d, &mut budget)? {
                None => failed = Some(Straight::Unproved { face: i }),
                Some(e) if e > zone => failed = Some(Straight::NotStraight { face: i }),
                Some(_) => {}
            }
            if failed.is_some() {
                break;
            }
        }
        match failed {
            None => return Ok(Straight::Along { direction: d, by }),
            Some(f) => {
                first.get_or_insert(f);
            }
        }
    }
    if !candidates.complete {
        return Ok(Straight::Undecided);
    }
    if let Some(Straight::NotStraight { face }) = first {
        let unbanded = matches!(runs.get(face), Some(FaceRun::Other));
        if unbanded && candidates.directions.iter().any(|&(d, _)| inside(d, &runs)) {
            return Ok(Straight::Undecided);
        }
    }
    Ok(first.unwrap_or(Straight::Undetermined))
}

/// The unit direction into face `face` from the middle of its edge `edge`'s interval: in the
/// face's tangent plane there, square to the edge, pointing into the face. It is the face's
/// natural normal crossed with the edge's tangent as the face's loop runs along it (the loops
/// run about the natural normal), so the side comes from the loop, not from where the face's
/// points lie. Rounded, not certified.
///
/// # Errors
///
/// Refused for an edge the body does not have, an edge that does not bound the face
/// ([`NotOnFace`](BodyqRefusal::NotOnFace)), a seam of the face, which has the face on both
/// sides ([`Seam`](BodyqRefusal::Seam)), a collapsed edge, or a middle where the face has no
/// normal ([`Singular`](BodyqRefusal::Singular)); the foot's errors.
pub fn edge_inward(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<UnitVec3, BodyqError> {
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let mut fins = e.fins().filter(|fin| fin.face == face);
    let fin = fins
        .next()
        .ok_or(BodyqError::Refused(BodyqRefusal::NotOnFace { edge, face }))?;
    if fins.next().is_some() {
        return Err(BodyqError::Refused(BodyqRefusal::Seam { edge, face }));
    }
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    // halves first: no overflow for a huge finite interval
    let t = 0.5 * interval.min() + 0.5 * interval.max();
    if !t.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let jet = curve.jet::<1>(t, Approach::Above);
    let tangent = jet.d[0];
    let s = f.surface();
    let mut budget = cx.budget();
    budget.charge(1)?;
    let foot = s
        .invert(jet.point, None, None, &mut budget, cx.stop)
        .map_err(|err| BodyqError::of_surface(err, face))?
        .foot()
        .at;
    let j = s.jet::<1>(foot, ABOVE);
    let singular = BodyqError::Refused(BodyqRefusal::Singular { face });
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(singular);
    };
    let run = if fin.sense == Sense::Forward {
        tangent
    } else {
        -tangent
    };
    let (_, nat) = su.cross(sv).length_and_unit().ok_or(singular)?;
    nat.cross(run)
        .length_and_unit()
        .map(|(_, u)| u)
        .ok_or(singular)
}
