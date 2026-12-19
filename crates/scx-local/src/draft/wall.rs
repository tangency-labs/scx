// Written for solidcorex. Apache-2.0.
//! The draft of a NURBS face swept straight along the pull (the side of an extruded spline
//! outline), about a neutral plane the pull crosses: a port of the pin's `drafted_extrusion`
//! and `wall_of` (row `PF866`, research 88 "offset port slice 6 as built").
//!
//! The face's surface must be such a sweep: degree 1 with two columns in one direction (the
//! straight one), every row's two points one vector `e` apart, `e` along the pull and the
//! same for every row, and every row's first point at one height along the pull, all to the
//! zone. Its section on the neutral plane, `G(u)` (the rows' first points moved along the
//! pull onto the plane: a parallel projection, so the same knots and weights), is the
//! generator of a [`DraftWall`]: each point of the section moves along the face's outward
//! normal by `-h tan(theta)` at height `h` along the pull, so every ruling turns by the
//! angle about the section's tangent, `S(u, h) = G(u) + h (p - tan(theta) n(u))`. That is
//! the pin's wall; the pin fits it from two certified offsets of the source and certifies
//! the ruled net between them, scx builds it from its definition ([`DraftWall`]'s fold
//! check, then its certified net, [`Procedural::new`]) and puts that net on the face. The
//! wall stands past the face's heights by [`WALL_MARGIN`] of their span at each end, as the
//! pin's does, so the faces beside it meet it inside the net.
//!
//! A drafted wall beside another drafted wall, plane, cylinder or cone along a ruling, tangent
//! there
//! (a smooth outline), has no transverse section with it: their edge is given
//! ([`given_edges`]), the line through the ruling's point on the neutral plane along both
//! faces' new ruling there, as an offset's smooth edge is (row `PF81`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{DraftWall, Fold, NetProof, Procedural, ProceduralError, Surface, SurfaceError};

use super::{DraftRefusal, DraftUnsupported, Move, PULL_ACROSS_PLANE, Pull};
use crate::error::{LocalDefect, LocalError};

/// How far past the face's own span of heights the wall is built, as a fraction of that
/// span, at each end (the pin's `WALL_MARGIN`).
pub(super) const WALL_MARGIN: f64 = 0.125;

/// The drafted wall's net is certified within this fraction of the zone of the wall (the
/// pin's `wall_target`, `0.1 * zone_tol_3d`). A wall is a face's own surface after the draft,
/// held as its net, so the net's distance from the drafted surface is what the drafted
/// body's measures miss by (row `PF2557`).
pub(super) const WALL_TARGET: f64 = 0.1;

/// How a drafted face's rulings stand, for the smooth edges between it and a drafted wall
/// ([`given_edges`]).
pub(super) enum Lean {
    /// A drafted wall: its generator, the generator's range and the slope `t` of
    /// `S_v = p + t n(u)`, `n` the generator's left normal looking down the pull.
    Wall {
        generator: Curve,
        range: Extent1d,
        slope: f64,
    },
    /// A drafted plane: its rulings square to its hinge, scaled to rise 1 along the pull.
    Plane { dir: Vec3 },
    /// A drafted cylinder or cone `O + (r + k v) D(u) + v Z`: its origin, `Z` (the frame's
    /// z times the sense) and `k`; its ruling through a point is `Z + k D`.
    Round {
        origin: Point3,
        axis: Vec3,
        slope: f64,
    },
}

impl Lean {
    /// A drafted plane's lean ([`Lean::Plane`]): `x` its new frame's x axis (the hinge) and
    /// `z` its normal; `None` for rulings square to the pull.
    pub(super) fn plane(x: Vec3, z: Vec3, p: Vec3) -> Option<Self> {
        let dir = x.cross(z);
        let rise = dir.dot(p);
        (rise != 0.0 && rise.is_finite()).then(|| Self::Plane { dir: dir / rise })
    }

    /// A drafted cylinder's or cone's lean ([`Lean::Round`]).
    pub(super) const fn round(origin: Point3, axis: Vec3, slope: f64) -> Self {
        Self::Round {
            origin,
            axis,
            slope,
        }
    }

    /// The new ruling through the face's edge at `at` on the neutral plane: its point and
    /// direction (rising 1 along the pull). A wall's is at its generator's end within `zone`
    /// of `at` (`None` where neither end is there); a plane's, cylinder's or cone's is
    /// through `at` itself (`None` at a cone's axis or for a ruling square to the pull).
    fn ruling(&self, at: Point3, p: Vec3, zone: f64) -> Option<(Point3, Vec3)> {
        let (generator, range, slope) = match self {
            Self::Plane { dir } => return Some((at, *dir)),
            &Self::Round {
                origin,
                axis,
                slope,
            } => {
                let q = at - origin;
                let radial = (q - axis * q.dot(axis)).normalized()?.as_vec();
                let dir = axis + radial * slope;
                let rise = dir.dot(p);
                return (rise != 0.0 && rise.is_finite()).then(|| (at, dir / rise));
            }
            Self::Wall {
                generator,
                range,
                slope,
            } => (generator, range, *slope),
        };
        [
            (range.min(), Approach::Above),
            (range.max(), Approach::Below),
        ]
        .into_iter()
        .find_map(|(u, side)| {
            let g = generator.point(u);
            if g.distance(at) > zone {
                return None;
            }
            let d = *generator.jet::<1>(u, side).d.first()?;
            let n = p.cross(d).normalized()?.as_vec();
            Some((g, p + n * slope))
        })
    }

    const fn is_wall(&self) -> bool {
        matches!(self, Self::Wall { .. })
    }
}

/// The drafted wall of a face on `net` (module docs), its outward sense `out` (+1 where the
/// net's normal points out of the material): the wall's certified net as the new surface,
/// how it moved, its lean, and the net's certified bound from the wall (the replace's fit
/// accuracy, as an offset's net carries its bound from the exact offset, row `PF2557`;
/// `None` for a bound of 0).
///
/// # Errors
///
/// [`DraftRefusal::NotSweptAlongPull`] for a net that is not such a sweep,
/// [`DraftRefusal::PullInNeutralPlane`], [`DraftRefusal::WallFolds`] where the wall folds
/// over its heights; [`DraftUnsupported::WallUndecided`] where the fold check does not decide
/// and [`DraftUnsupported::WallNotCertified`] where the net is not certified within its aim;
/// the wall's other errors as [`LocalDefect::Surface`].
pub(super) fn wall_draft(
    net: &NurbsSurface<3>,
    out: f64,
    d: &Pull,
    face: FaceId,
    res: Resolution,
) -> Result<(Surface, Move, Lean, Option<Accuracy>), LocalError> {
    let (wall, lean) = wall_checked(net, out, d, face, res)?;
    let surface = Procedural::new(wall).map_err(|e| wall_error(e, face))?;
    let NetProof::Certified { bound } = surface.proof() else {
        return Err(DraftUnsupported::WallNotCertified { face }.into());
    };
    Ok((
        Surface::Nurbs(Arc::clone(surface.shared_net())),
        Move::Wall,
        lean,
        Accuracy::new(Length::from_mm(bound)),
    ))
}

/// [`wall_draft`] up to its net: the face read as a sweep along the pull and its drafted
/// wall stated, its fold checked, and the wall's lean; no net is fitted. Whether the face has
/// a drafted surface at all is decided here (row `PF3130`): what the fit alone refuses
/// ([`DraftRefusal::WallNet`], [`DraftUnsupported::WallNotCertified`]) is a limit of the net,
/// not of the wall.
///
/// # Errors
///
/// [`wall_draft`]'s, but those of the net's fit.
pub(super) fn wall_checked(
    net: &NurbsSurface<3>,
    out: f64,
    d: &Pull,
    face: FaceId,
    res: Resolution,
) -> Result<(DraftWall, Lean), LocalError> {
    let not_swept = || LocalError::from(DraftRefusal::NotSweptAlongPull { face });
    let straight = |axis| net.degree(axis) == 1 && net.knots(axis).len() == 4;
    let swapped = if straight(ParamAxis::V) {
        false
    } else if straight(ParamAxis::U) {
        true
    } else {
        return Err(not_swept());
    };
    let across = if swapped { ParamAxis::V } else { ParamAxis::U };
    let pts = net.points();
    let weights = net.weights();
    // The rows' pairs (first point, second point) along the section, with their weights.
    let count = if swapped { pts.ncols() } else { pts.nrows() };
    let at = |i: usize, j: usize| {
        let (r, c) = if swapped { (j, i) } else { (i, j) };
        let p = pts.get(r, c).copied();
        let w = weights.map_or(Some(1.0), |w| w.get(r, c).copied());
        p.zip(w)
    };
    let mut rows = Vec::with_capacity(count);
    for i in 0..count {
        let (Some((a, wa)), Some((b, wb))) = (at(i, 0), at(i, 1)) else {
            return Err(not_swept());
        };
        if !(wa > 0.0 && wa == wb) {
            return Err(not_swept());
        }
        rows.push((Point3::from(a), Point3::from(b), wa));
    }
    let zone = res.zone().mm();
    let p = d.dir;
    let &(a0, b0, _) = rows.first().ok_or_else(not_swept)?;
    let e0 = b0 - a0;
    for &(a, b, _) in &rows {
        let e = b - a;
        let lateral = e - p * e.dot(p);
        if !((e - e0).length() <= zone && lateral.length() <= zone && (a - a0).dot(p).abs() <= zone)
        {
            return Err(not_swept());
        }
    }
    let lambda = e0.dot(p);
    if lambda.abs() <= zone {
        return Err(not_swept());
    }
    let normal_across = p.dot(d.normal);
    if normal_across.abs() < PULL_ACROSS_PLANE {
        return Err(DraftRefusal::PullInNeutralPlane { face }.into());
    }
    // Heights along the pull above the neutral plane; the section is the rows' first points
    // moved down to it.
    let height = |x: Point3| (x - d.origin).dot(d.normal) / normal_across;
    let generator_points: Vec<[f64; 3]> = rows
        .iter()
        .map(|&(a, _, _)| (a - p * height(a)).to_array())
        .collect();
    let generator_weights = weights.map(|_| rows.iter().map(|&(_, _, w)| w).collect());
    let knots =
        KnotVector::new(net.degree(across), net.knots(across).to_vec()).map_err(|_| not_swept())?;
    let generator = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, generator_points, generator_weights).map_err(|_| not_swept())?,
    ));
    let ks = net.knots(across);
    let (Some(&u0), Some(&u1)) = (ks.first(), ks.last()) else {
        return Err(not_swept());
    };
    let range = Extent1d::new(u0, u1).ok_or_else(not_swept)?;
    // The face's heights lie within its control points' (positive weights: the hull).
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(a, b, _) in &rows {
        for x in [a, b] {
            lo = lo.min(height(x));
            hi = hi.max(height(x));
        }
    }
    let span = hi - lo;
    let heights = Extent1d::new(lo - WALL_MARGIN * span, hi + WALL_MARGIN * span)
        .filter(|h| h.max() > h.min())
        .ok_or_else(not_swept)?;
    // The net's normal against the generator's left normal `n = p x G'`: `G' x e` is
    // `-lambda n` with the straight direction as v, `+lambda n` as u. The outward normal is
    // `sigma n`, and `t n = -tan(theta) sigma n`.
    let sigma = -out * lambda.signum() * if swapped { -1.0 } else { 1.0 };
    let slope = -scx_num::fmath::tan(d.angle) * sigma;
    let folds = |e: ProceduralError| wall_error(e, face);
    let wall = DraftWall::new(
        &generator,
        range,
        p,
        slope,
        heights,
        res.zone() * WALL_TARGET,
    )
    .map_err(folds)?;
    if let Fold::Undecided { .. } = wall.fold() {
        return Err(DraftUnsupported::WallUndecided { face }.into());
    }
    Ok((
        wall,
        Lean::Wall {
            generator,
            range,
            slope,
        },
    ))
}

/// A drafted wall's procedural error for `face`: its fold is [`DraftRefusal::WallFolds`]; what
/// the wall's shape refuses (a row with no proved fit, a generator tangent along the pull, a
/// net past its budget or aim) keeps its own kind as [`DraftRefusal::WallNet`] or
/// [`DraftUnsupported::WallNet`] (row `PF2645`: a refusal stays a refusal); a cancelled fit is
/// [`LocalError::Stopped`]; anything else (arguments this module built and checked) is a
/// defect.
fn wall_error(e: ProceduralError, face: FaceId) -> LocalError {
    match e {
        ProceduralError::SelfIntersecting { .. } => DraftRefusal::WallFolds { face }.into(),
        ProceduralError::DraftRow(_)
        | ProceduralError::NoNormal { .. }
        | ProceduralError::TooFine { .. }
        | ProceduralError::NotWithin { .. }
        | ProceduralError::Fit(_) => match e.kind() {
            ErrorKind::Refused => DraftRefusal::WallNet { face, cause: e }.into(),
            ErrorKind::Unsupported | ErrorKind::Exhausted => {
                DraftUnsupported::WallNet { face, cause: e }.into()
            }
            ErrorKind::Cancelled => LocalError::Stopped,
            ErrorKind::Defect => LocalDefect::Surface(SurfaceError::Procedural(e)).into(),
        },
        e => LocalDefect::Surface(SurfaceError::Procedural(e)).into(),
    }
}

/// A common ruling between analytic walls of an extrusion (#97). The
/// cylinder's radius is held where its axis meets the neutral plane, so
/// require that plane square to the pull. Compare the original outward
/// normals directly: even a crease can have two nearly coincident rulings
/// when the requested draft angle is very small.
fn smooth(body: &Brep, [a, b]: [FaceId; 2], d: &Pull, w: Vec3, foot: Point3) -> bool {
    const ROUND_OFF: f64 = 64.0 * f64::EPSILON;
    let p = d.dir;
    // A line's direction is its velocity, so compare angles independently of its speed.
    if a == b
        || d.normal.cross(p).length() > ROUND_OFF
        || w.cross(p).length() > ROUND_OFF * w.length()
    {
        return false;
    }
    let normal = |id| {
        let (n, noise) = match body.face(id)?.surface() {
            Surface::Cylinder(c) => {
                let z = c.frame().z().as_vec();
                if z.cross(p).length() > ROUND_OFF {
                    return None;
                }
                let q = foot - c.frame().origin();
                // Each point loses precision on the scale of its coordinates.
                // Normalizing their radial difference divides that error by
                // the radius. Only this part of the test depends on position.
                let scale = foot.max_dimension().max(c.frame().origin().max_dimension());
                let noise = 4. * f64::EPSILON * scale / c.radius().mm();
                (
                    (q - z * q.dot(z)).normalized()?.as_vec() * c.sense().sign(),
                    noise,
                )
            }
            Surface::Plane(q) if q.frame().z().as_vec().dot(p).abs() <= ROUND_OFF => {
                (q.frame().z().as_vec(), 0.)
            }
            _ => return None,
        };
        Some((n * super::out_sign(body, id).ok()?, noise))
    };
    let (Some((u, du)), Some((v, dv))) = (normal(a), normal(b)) else {
        return false;
    };
    // Never open the test past the angular scale at which the dot
    // product of two unit vectors can resolve a crease.
    let tol = (ROUND_OFF + du + dv).min(f64::EPSILON.sqrt());
    (u - v).length() <= tol
}

/// The common line along drafted faces' agreeing rulings, oriented as
/// the old edge. Two cones (or cone and plane) can touch along it just
/// as two drafted spline walls do. There is no transverse section there.
pub(super) fn given_edges(
    body: &Brep,
    leans: &BTreeMap<FaceId, Lean>,
    d: &Pull,
) -> BTreeMap<EdgeId, Curve> {
    let zone = body.resolution().zone().mm();
    let p = d.dir;
    let mut out = BTreeMap::new();
    let edges: BTreeSet<EdgeId> = leans
        .keys()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    for e in edges {
        let Some(edge) = body.edge(e) else { continue };
        let faces: Vec<FaceId> = edge.fins().map(|x| x.face).collect();
        let [fa, fb] = faces[..] else { continue };
        let (Some(la), Some(lb)) = (leans.get(&fa), leans.get(&fb)) else {
            continue;
        };
        let analytic = !(la.is_wall() || lb.is_wall());
        if matches!((la, lb), (Lean::Plane { .. }, Lean::Plane { .. })) {
            continue;
        }
        // The point on a wall's generator where there is one.
        let (la, lb) = if la.is_wall() { (la, lb) } else { (lb, la) };
        let EdgeShape::Curve {
            curve: Curve::Line(old),
            ..
        } = edge.shape()
        else {
            continue;
        };
        let w = old.direction();
        let wn = w.dot(d.normal);
        if wn == 0.0 {
            continue;
        }
        let foot = old.origin() + w * ((d.origin - old.origin()).dot(d.normal) / wn);
        if analytic && !smooth(body, [fa, fb], d, w, foot) {
            continue;
        }
        let (Some((ga, da)), Some((_, db))) = (la.ruling(foot, p, zone), lb.ruling(foot, p, zone))
        else {
            continue;
        };
        let reach = [edge.start(), edge.end()]
            .iter()
            .map(|v| (v.point() - foot).dot(p).abs())
            .fold(0.0_f64, f64::max);
        if (da - db).length() * reach > zone {
            continue;
        }
        let dir = if da.dot(w) < 0.0 { -da } else { da };
        if let Ok(line) = Line::new(ga, dir) {
            out.insert(e, Curve::Line(line));
        }
    }
    out
}
