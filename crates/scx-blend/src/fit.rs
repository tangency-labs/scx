// Written for solidcorex. Apache-2.0.
//! The size that fits a blend refused as too large for its faces: the pin's per-cause fits
//! (`blend::fillet_executive::session::fit_size`, the fork's `sm_BallThrough` and
//! `SmFilletSolver::LargestSizeOnItsFaces`), read from the blend's own geometry and not by
//! building the blend again at trial sizes.
//!
//! - [`ball_through`]: the radius of the ball that touches one face's surface at a given
//!   point and the other face's surface (the pin's `ball_through_at`).
//! - [`largest_size_on_its_faces`]: the least such radius over the boundary of the faces
//!   the blend rolls on, past which a rail leaves its face (the pin's
//!   `largest_size_on_its_faces`).
//!
//! Each is the pin's search, with the pin's counts ([`STEPS`] steps, then a bisection or a
//! golden-section search of [`BISECTIONS`] or [`GOLDEN`] steps): the fit it names is the
//! pin's, read to the same sampling. A refusal carries only the number, but a caller
//! rebuilds at it, so the fits are sampled ([`FIT_BASIS`], owed [`Owed::FitSize`]); the blend
//! asked again at that size is traced and judged as any other.
//!
//! Deviations: the pin drops points on each base surface's domain extended as its offset
//! surface is ([`scx_surface::Surface::invert`] finds the nearest point over the whole
//! surface, which for the analytic kinds is the same and for a NURBS surface is its own
//! domain).
//!
//! A rail rolled over a smooth far edge of its face the whole length (the pin's
//! `rolled_faces`, scx's [`crate::tangent_roll`]) rolls on the face beyond, and is sized on
//! that face's boundary ([`Rolled`], the pin's solidcore-native branch of
//! `largest_size_on_its_faces`).

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Side;
use scx_surface::{Surface, SurfaceError};

use crate::TraceError;
use crate::insert::{FitSite, InsertError};

/// The basis of every fit named here: the pin's searches at stations, which a meeting
/// between two stations escapes. Owed: an enclosure of the touching radius.
pub const FIT_BASIS: Basis = Basis::Sampled {
    owed: Owed::FitSize,
};

/// The pin's `lSteps` (`fit_size.rs` `STEPS`): the stations along a boundary edge, and the
/// steps of a ball's search for its radius.
const STEPS: usize = 32;

/// The pin's bisection of a ball's radius between the step that keeps its centre on the
/// other face's side and the one that does not (`ball_through_at`).
const BISECTIONS: usize = 60;

/// The pin's golden-section steps about the least station of a boundary edge
/// (`largest_size_on_its_faces`).
const GOLDEN: usize = 60;

/// The pin's bound on a station's parameter at an end of the blended edge, as a share of its
/// interval (`ball_through_at`: `1e-9 (1 + length)`).
const AT_END: f64 = 1.0e-9;

/// What a fit sizes (the pin's `FitKind`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FitKind {
    /// The ball's radius.
    Radius,
    /// The chord between the ball's feet.
    Chord,
    /// The factor both offsets are scaled by.
    Scale,
}

/// The ball a blend rolls between the surfaces of an edge's two faces: what [`ball_through`]
/// reads.
pub(crate) struct Ball<'a> {
    /// The faces, in the order of the edge's fins.
    pub(crate) faces: [FaceId; 2],
    /// Their surfaces.
    pub(crate) surfaces: [&'a Surface; 2],
    /// The side of each the ball lies on.
    pub(crate) sides: [Side; 2],
    /// The blended edge's curve and interval, and whether it closes.
    pub(crate) spine: (&'a Curve, Extent1d, bool),
    /// The body's zone tolerance (mm): a point no further than this from the other face's
    /// surface lies on it ([`ball_through`]).
    pub(crate) zone: f64,
}

/// A ball through a point: its radius (or the factor of its offsets), the chord between its
/// feet, and the blended edge's parameter its centre lies square to.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Through {
    pub(crate) rho: f64,
    pub(crate) chord: f64,
    /// The blended edge's parameter the ball's centre lies square to.
    pub(crate) t: f64,
}

/// A stop or a spent budget, the only failures a fit answers with; anything else is no fit.
fn surface_stop(e: SurfaceError) -> Option<InsertError> {
    match e {
        SurfaceError::Exhausted(x) => Some(InsertError::Exhausted(x)),
        SurfaceError::Stopped => Some(InsertError::Stopped),
        _ => None,
    }
}

/// As [`surface_stop`], for a curve.
fn curve_stop(e: CurveError) -> Option<InsertError> {
    match e {
        CurveError::Exhausted(x) => Some(InsertError::Exhausted(x)),
        CurveError::Stopped => Some(InsertError::Stopped),
        _ => None,
    }
}

/// The nearest point of `surface` to `p`, from `near`: its parameters, or `None` where the
/// search fails (a stop or spent budget is the error).
pub(crate) fn foot(
    surface: &Surface,
    p: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, InsertError> {
    budget.charge(1)?;
    match surface.invert(p, near, None, budget, stop) {
        Ok(found) => Ok(Some(found.foot().at)),
        Err(e) => surface_stop(e).map_or(Ok(None), Err),
    }
}

/// The pin's `Toward`: the point of `surface` at `uv` and the unit normal there toward the
/// ball (on `side`).
fn toward(surface: &Surface, side: Side, uv: Point2) -> Option<(Point3, Vec3)> {
    let n = surface.normal(uv, [Approach::Above; 2])?;
    Some((surface.point(uv), Vec3::from(n) * side.sign()))
}

/// The pin's `ball_through_at` (`sm_BallThrough`): the least radius `rho` in `(0, max]` of
/// the ball that touches face `k`'s surface at `q` and the other face's surface, its
/// offsets `rho` times `ratio` (both 1 for a ball), with the chord between its two feet;
/// `None` where none does (`q` not on the ball's side of the other surface, a drop that
/// finds no foot), or where its centre lies square to the blended edge past one of its ends.
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn ball_through(
    ball: &Ball<'_>,
    k: usize,
    q: Point3,
    max: f64,
    ratio: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Through>, InsertError> {
    let j = 1 - k.min(1);
    let (Some(&sk), Some(&sj)) = (ball.surfaces.get(k), ball.surfaces.get(j)) else {
        return Ok(None);
    };
    let (Some(&side_k), Some(&side_j)) = (ball.sides.get(k), ball.sides.get(j)) else {
        return Ok(None);
    };
    let (Some(&ratio_k), Some(&ratio_j)) = (ratio.get(k), ratio.get(j)) else {
        return Ok(None);
    };
    let Some(uv) = foot(sk, q, None, budget, stop)? else {
        return Ok(None);
    };
    let Some((_, n)) = toward(sk, side_k, uv) else {
        return Ok(None);
    };
    // h(rho) = <c - f, n'> - rho: `None` where the centre drops on no point of the other
    // surface; with the foot, the next drop's start
    let mut guess: Option<Point2> = None;
    let mut h = |rho: f64, budget: &mut Budget| -> Result<Option<(f64, Point3)>, InsertError> {
        let c = q + n * (rho * ratio_k);
        let Some(uv) = foot(sj, c, guess, budget, stop)? else {
            return Ok(None);
        };
        guess = Some(uv);
        let Some((f, nj)) = toward(sj, side_j, uv) else {
            return Ok(None);
        };
        Ok(Some(((c - f).dot(nj) - rho * ratio_j, f)))
    };
    // `q` on the ball's side of the other surface and off it: a `q` on it (where the two faces
    // meet again, as a sliced cylinder's flat face meets its side at both of its long edges)
    // is touched only by the empty ball, rho 0, never a blend's; the pin reads `h0 > 0`
    // exactly, so its rounding decides there (PF1922, docs/12
    // `fit-empty-ball-where-faces-meet-again`); scx decides it within the body's zone
    match h(0.0, budget)? {
        Some((h0, _)) if h0 > ball.zone => {}
        _ => return Ok(None),
    }
    let mut lo = 0.0;
    for i in 1..=STEPS {
        #[allow(clippy::cast_precision_loss)] // i <= STEPS, exact
        let hi = max * i as f64 / STEPS as f64;
        let Some((h_hi, _)) = h(hi, budget)? else {
            return Ok(None);
        };
        if h_hi > 0.0 {
            lo = hi;
            continue;
        }
        let (mut a, mut b) = (lo, hi);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (a + b);
            let Some((h_mid, _)) = h(mid, budget)? else {
                return Ok(None);
            };
            if h_mid > 0.0 {
                a = mid;
            } else {
                b = mid;
            }
        }
        let rho = 0.5 * (a + b);
        let Some((_, f)) = h(rho, budget)? else {
            return Ok(None);
        };
        // the ball's centre square to the blended edge within it, not past an end
        let (curve, interval, closed) = ball.spine;
        let centre = q + n * (rho * ratio_k);
        budget.charge(1)?;
        let t = match curve.invert_within(centre, Some(&interval), budget, stop) {
            Ok(found) => found.foot().at,
            Err(e) => return curve_stop(e).map_or(Ok(None), Err),
        };
        let ends = AT_END * (1.0 + (interval.max() - interval.min()));
        let inside = closed || (t > interval.min() + ends && t < interval.max() - ends);
        return Ok(inside.then_some(Through {
            rho,
            chord: (q - f).length(),
            t,
        }));
    }
    Ok(None)
}

/// How far the other face's surface lies beyond the ball of radius `rho` that touches face
/// `k`'s surface at `q` (its parameters there `at`, where known), along that surface's normal at its foot: `(c - f) . n' - rho` for
/// the centre `c` and its foot `f` on the other surface, as [`ball_through`]'s `h` reads it;
/// at most 0 where a ball through `q` no larger than `rho` touches both, which is where
/// [`ball_through`]'s radius is at most `rho`. `None` where it names none: `q` not on the
/// ball's side of the other surface, a drop that finds no foot, or the centre square to the
/// blended edge past one of its ends.
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn ball_gap(
    ball: &Ball<'_>,
    k: usize,
    q: Point3,
    at: Option<Point2>,
    rho: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let j = 1 - k.min(1);
    let (Some(&sk), Some(&sj)) = (ball.surfaces.get(k), ball.surfaces.get(j)) else {
        return Ok(None);
    };
    let (Some(&side_k), Some(&side_j)) = (ball.sides.get(k), ball.sides.get(j)) else {
        return Ok(None);
    };
    let uv = match at {
        Some(uv) => uv,
        None => match foot(sk, q, None, budget, stop)? {
            Some(uv) => uv,
            None => return Ok(None),
        },
    };
    let Some((_, n)) = toward(sk, side_k, uv) else {
        return Ok(None);
    };
    // q on the ball's side of the other surface, as the search starts
    let Some(at_q) = foot(sj, q, None, budget, stop)? else {
        return Ok(None);
    };
    match toward(sj, side_j, at_q) {
        Some((f, nj)) if (q - f).dot(nj) > 0.0 => {}
        _ => return Ok(None),
    }
    let c = q + n * rho;
    let Some(uv) = foot(sj, c, Some(at_q), budget, stop)? else {
        return Ok(None);
    };
    let Some((f, nj)) = toward(sj, side_j, uv) else {
        return Ok(None);
    };
    // the ball's centre square to the blended edge within it, not past an end
    let (curve, interval, closed) = ball.spine;
    budget.charge(1)?;
    let t = match curve.invert_within(c, Some(&interval), budget, stop) {
        Ok(found) => found.foot().at,
        Err(e) => return curve_stop(e).map_or(Ok(None), Err),
    };
    let ends = AT_END * (1.0 + (interval.max() - interval.min()));
    let inside = closed || (t > interval.min() + ends && t < interval.max() - ends);
    Ok(inside.then_some((c - f).dot(nj) - rho))
}

/// A ball whose rails rolled over a smooth far edge of their faces the whole length
/// ([`crate::tangent_roll`], the pin's `rolled_faces`): the ball's faces and surfaces are the
/// faces it rolls on, and this says which it rolled off, with what [`rolls_through`] reads.
pub(crate) struct Rolled {
    /// For each rail, the face it rolled off, where it rolled.
    pub(crate) off: [Option<FaceId>; 2],
    /// The ball's radius as asked (the smoothness of the edges rolled over is read at it).
    pub(crate) radius: f64,
    /// The 3D tolerance a contact is matched within (the pin's solver `approx_tol_3d`).
    pub(crate) tolerance: f64,
    /// The blended edge's accuracy: a section settles to a share of it.
    pub(crate) accuracy: f64,
}

/// The pin's `largest_size_on_its_faces` (`SmFilletSolver::LargestSizeOnItsFaces`): the
/// least size of the blend's ball, or of its two offsets scaled together, that touches one
/// face at a point of that face's boundary (an edge neither the blended one nor at its ends)
/// and the other face, with the face and the boundary point where it is least: past it a
/// rail leaves its face. `kind` says what is sized, `own` the blend's own size of that kind
/// (the search runs to twice it, the fork's 5e8c9c1; twenty times for a chord), `ratio` its
/// offsets' ratio ([`FitKind::Scale`]) or `[1, 1]`. `None` where no boundary point bounds it.
/// With the size, where it is least (#24997): the face and the point of its boundary.
///
/// A rail rolled over a smooth far edge (`rolled`, the pin's solidcore-native branch) rolls
/// on the face beyond, which is the ball's face for it: that face's boundary bounds it, less
/// the edges it rolled over (those it shares with the face rolled off that are smooth), whose
/// vertices are taken as the rail's ends, as the blended edge's are. The face rolled off lies
/// inside the band and does not bound it. With a rolled rail, each boundary point sizes the
/// ball only where the blend's own ball of that size touches it, or where that cannot be told
/// ([`rolls_through`]): the ball through it may touch the surface rolled onto on another
/// sheet (beyond a boss, against the other face's surface extended), where the blend's ball
/// never rolls. Only a ball's radius is sized so ([`FitKind::Radius`]; `None` otherwise).
///
/// With `only` (the pin's `pOnly`), only the rail on that face is sized: the rails stay on
/// that face (the pin's `NoteFitOnFace`, a crease across a tangent edge off that face).
///
/// A seam of the face (both its fins on the face) bounds nothing: the face runs on across it
/// and so does the rail (row `PF2896`). The pin sizes its seams as boundary points too, which
/// it never meets where a seam is whole (it ends at the rail's vertex or at a pole the band
/// takes); a sphere's seam cut by a hole, its piece from the hole to a pole inside the band,
/// read as a boundary, gave a size of 0 at the pole.
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // the pin's inputs, each read
pub(crate) fn largest_size_on_its_faces(
    body: &Brep,
    edge: EdgeId,
    ball: &Ball<'_>,
    kind: FitKind,
    own: f64,
    ratio: [f64; 2],
    rolled: Option<&Rolled>,
    only: Option<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, FitSite)>, InsertError> {
    let Some(blended) = body.edge(edge) else {
        return Ok(None);
    };
    if rolled.is_some() && kind != FitKind::Radius {
        // the confirmation rolls the blend's ball: a rolled rail of another kind is not sized
        return Ok(None);
    }
    let ends = [blended.start().id(), blended.end().id()];
    let max = match kind {
        FitKind::Radius => 2.0 * own,
        FitKind::Chord => 20.0 * own,
        FitKind::Scale => 2.0,
    };
    // the supports of the confirming sections, shared by every trial radius
    let supports = rolled.map(|_| ball.surfaces.map(|s| std::sync::Arc::new(s.clone())));
    let mut found: Option<(f64, FitSite)> = None;
    for (rail, &face) in ball.faces.iter().enumerate() {
        if only.is_some_and(|o| o != face) {
            continue;
        }
        let Some(f) = body.face(face) else {
            continue;
        };
        // the edges the rail rolled over, and the rail's ends: the blended edge's and theirs
        let mut over: Vec<EdgeId> = Vec::new();
        let mut rail_ends: Vec<VertexId> = ends.to_vec();
        if let Some((r, off)) = rolled.and_then(|r| Some((r, r.off.get(rail).copied().flatten()?)))
        {
            for u in f.uses() {
                let e = u.edge();
                if over.contains(&e.id()) || !e.fins().any(|fin| fin.face == off) {
                    continue;
                }
                if smooth(body, e.id(), r.radius, budget, stop)? {
                    rail_ends.extend([e.start().id(), e.end().id()]);
                    over.push(e.id());
                }
            }
        }
        let chained = side_chains(body, f, edge, &rail_ends)?;
        let mut seen: Vec<EdgeId> = Vec::new();
        for u in f.uses() {
            let e = u.edge();
            if e.id() == edge || seen.contains(&e.id()) || over.contains(&e.id()) {
                continue;
            }
            seen.push(e.id());
            // the face's own seam: no boundary (PF2896)
            if e.fins().all(|fin| fin.face == face) {
                continue;
            }
            // a side edge at an end of the rail, or one continuing it across a seam's
            // vertex: the rail ends on it
            if rail_ends.contains(&e.start().id())
                || rail_ends.contains(&e.end().id())
                || chained.contains(&e.id())
            {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |s: f64| {
                curve.point(interval.min() + (interval.max() - interval.min()) * s.clamp(0.0, 1.0))
            };
            let mut size_at = |s: f64, budget: &mut Budget| -> Result<f64, InsertError> {
                let q = at(s);
                let Some(through) = ball_through(ball, rail, q, max, ratio, budget, stop)? else {
                    return Ok(f64::INFINITY);
                };
                if let (Some(r), Some(supports)) = (rolled, &supports) {
                    // no bound where the blend's own ball does not touch q; kept where its
                    // section is not found
                    let rolls = rolls_through(ball, supports, rail, q, through, r, budget, stop)?;
                    return Ok(if rolls == Some(false) {
                        f64::INFINITY
                    } else {
                        through.rho
                    });
                }
                Ok(if kind == FitKind::Chord {
                    through.chord
                } else {
                    through.rho
                })
            };
            let (least, s) = least_along(&mut size_at, budget)?;
            if least.is_finite() && found.is_none_or(|(f, _)| least < f) {
                let site = FitSite {
                    face,
                    at: Some(at(s)),
                };
                found = Some((least, site));
            }
        }
    }
    Ok(found)
}

/// The edges of face `f` that continue a side edge at a rail's end (an edge of `f` other than
/// the blended `edge` with a vertex in `rail_ends`) from its far end across seams' vertices
/// ([`crate::chain::side_chain`], the pin's `side_edge_chain_to`, row `PF2610`). The side
/// curve between the same two faces runs on there, split only by the seam of one of them
/// (a torus groove's seam ending on the wall beside a rim's end), so the rail ends on those
/// pieces as on the side edge itself, as it does where the curve is one edge. A side edge
/// whose walk does not read is left out (its continuation is sized, as before the walk).
///
/// # Errors
///
/// A stop or a spent budget.
fn side_chains(
    body: &Brep,
    f: scx_brep::Face<'_>,
    edge: EdgeId,
    rail_ends: &[VertexId],
) -> Result<Vec<EdgeId>, InsertError> {
    let mut chained = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        if e.id() == edge {
            continue;
        }
        for v in e.ends() {
            if !rail_ends.contains(&v) {
                continue;
            }
            match crate::chain::side_chain(body, e.id(), v) {
                Ok(steps) => chained.extend(steps.iter().map(|s| s.next)),
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => {}
            }
        }
    }
    Ok(chained)
}

/// The pin's `largest_round_reaching_its_face` (#18506): the largest radius of the ball that
/// touches face `rail` of `ball` at a point of one of that face's side edges (an edge of it
/// other than the blended `edge`, at an end of `edge`) and the other face ([`ball_through`],
/// up to twice `own`), with the face and that point: below it the ball's contact comes back
/// onto the face across those edges. Each side edge is read at [`STEPS`] + 1 even stations,
/// then [`GOLDEN`] golden-section steps about the largest, as the pin reads it. `None` where
/// no point has such a ball.
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn largest_reaching_face(
    body: &Brep,
    edge: EdgeId,
    ball: &Ball<'_>,
    rail: usize,
    own: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, FitSite)>, InsertError> {
    let (Some(blended), Some(&face)) = (body.edge(edge), ball.faces.get(rail)) else {
        return Ok(None);
    };
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let ends = [blended.start().id(), blended.end().id()];
    let max = 2.0 * own;
    let mut found: Option<(f64, FitSite)> = None;
    let mut seen: Vec<EdgeId> = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        if e.id() == edge || seen.contains(&e.id()) {
            continue;
        }
        seen.push(e.id());
        if !(ends.contains(&e.start().id()) || ends.contains(&e.end().id())) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |s: f64| {
            curve.point(interval.min() + (interval.max() - interval.min()) * s.clamp(0.0, 1.0))
        };
        // the largest radius is the least of its negative; no ball is no bound
        let mut less_size = |s: f64, budget: &mut Budget| -> Result<f64, InsertError> {
            Ok(
                ball_through(ball, rail, at(s), max, [1.0, 1.0], budget, stop)?
                    .map_or(f64::INFINITY, |through| -through.rho),
            )
        };
        let (least, s) = least_along(&mut less_size, budget)?;
        let rho = -least;
        if rho.is_finite() && rho > 0.0 && found.is_none_or(|(r, _)| rho > r) {
            let site = FitSite {
                face,
                at: Some(at(s)),
            };
            found = Some((rho, site));
        }
    }
    Ok(found)
}

/// One of the two constant balls [`corner_leaves_face`] reads: its blended edge and its ball.
pub(crate) struct Round<'a> {
    /// The blended edge.
    pub(crate) edge: EdgeId,
    /// The ball rolled on it.
    pub(crate) ball: Ball<'a>,
}

/// The pin's `corner_leaves_face` (`fit_size.rs`, #20314): the radius at which the corner of
/// two constant balls `a` and `b` that roll on one face, meeting at `corner`, leaves that
/// face: the ball of that radius touching the face at a point of its boundary (an edge not at
/// the corner, nor blended) and the other face of each ([`ball_through`] of each through that
/// point, equal there), the least over the boundary, with the face and the point. It is the
/// corner's own contact with the face, placed on the face's boundary;
/// [`largest_size_on_its_faces`] sizes each rail alone and skips the side edges at its ends,
/// which this contact runs onto. Each boundary edge is read at [`STEPS`] stations, and each
/// change of sign of the two radii's difference bisected [`BISECTIONS`] times (the pin's
/// counts; sampled, as every fit here, [`FIT_BASIS`]). `None` where the two do not share a
/// face, or no boundary point holds the two balls as one. The search runs to twice `radius`,
/// the blends' own, as for a rail alone.
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn corner_leaves_face(
    body: &Brep,
    a: &Round<'_>,
    b: &Round<'_>,
    corner: VertexId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, FitSite)>, InsertError> {
    let shared = a.ball.faces.iter().enumerate().find_map(|(ra, f)| {
        let rb = b.ball.faces.iter().position(|g| g == f)?;
        Some((*f, ra, rb))
    });
    let Some((face, ra, rb)) = shared else {
        return Ok(None);
    };
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let max = 2.0 * radius;
    let blended = [a.edge, b.edge];
    let mut found: Option<(f64, Point3)> = None;
    let mut seen: Vec<EdgeId> = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        if blended.contains(&e.id()) || seen.contains(&e.id()) {
            continue;
        }
        seen.push(e.id());
        if e.start().id() == corner || e.end().id() == corner {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |s: f64| {
            curve.point(interval.min() + (interval.max() - interval.min()) * s.clamp(0.0, 1.0))
        };
        // the two balls through the boundary point at s: their radii's difference and mean
        let gap = |s: f64, budget: &mut Budget| -> Result<Option<(f64, f64)>, InsertError> {
            let q = at(s);
            let x = ball_through(&a.ball, ra, q, max, [1.0, 1.0], budget, stop)?;
            let y = ball_through(&b.ball, rb, q, max, [1.0, 1.0], budget, stop)?;
            Ok(x.zip(y)
                .map(|(x, y)| (x.rho - y.rho, 0.5 * (x.rho + y.rho))))
        };
        let mut previous: Option<(f64, f64)> = None;
        for j in 0..=STEPS {
            #[allow(clippy::cast_precision_loss)] // j <= STEPS, exact
            let s = j as f64 / STEPS as f64;
            let here = gap(s, budget)?.map(|(d, _)| (s, d));
            if let (Some((s0, d0)), Some((s1, d1))) = (previous, here)
                && (d0 == 0.0 || d0.signum() != d1.signum())
            {
                // bisect the change of sign: there the two balls are one
                let (mut lo, mut hi, mut dlo) = (s0, s1, d0);
                let mut rho = None;
                for _ in 0..BISECTIONS {
                    let mid = 0.5 * (lo + hi);
                    let Some((d, mean)) = gap(mid, budget)? else {
                        break;
                    };
                    rho = Some((mean, at(mid)));
                    if d == 0.0 {
                        break;
                    }
                    if d.signum() == dlo.signum() {
                        lo = mid;
                        dlo = d;
                    } else {
                        hi = mid;
                    }
                }
                if let Some((rho, q)) = rho
                    && found.is_none_or(|(r, _)| rho < r)
                {
                    found = Some((rho, q));
                }
            }
            previous = here;
        }
    }
    Ok(found.map(|(rho, q)| (rho, FitSite { face, at: Some(q) })))
}

/// Whether edge `e` is smooth at a ball of `radius` (the pin's
/// `test_manifold_tangent_rollover`, scx's [`crate::plan::character`]); a stop or a spent
/// budget is the error, and an edge that does not read is not smooth.
fn smooth(
    body: &Brep,
    e: EdgeId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use crate::PlanError;
    use crate::plan::{Character, character};
    match character(body, e, radius, budget, stop) {
        Ok(c) => Ok(c == Character::Smooth),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The pin's `rolls_through` (solidcore-native, its tangent roll-over): whether the blend's
/// own ball of radius `through.rho`, in its section at the blended edge's `through.t`,
/// touches the face of rail `rail` at `q`, within the tolerance; `None` where that cannot be
/// told (no section found). A ball through a boundary point that touches the other face's
/// surface ([`ball_through`]) is not always the blend's: past a boss a rail rolled onto, it
/// may touch that surface on the boss's far side and the other face's surface extended
/// beyond the face, where the blend's ball never rolls. The section is solved from the
/// edge's point dropped on each surface, unproved as the pin's is, and one that does not
/// settle to a share of the edge's accuracy is not found.
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // the pin's inputs, each read
fn rolls_through(
    ball: &Ball<'_>,
    supports: &[std::sync::Arc<Surface>; 2],
    rail: usize,
    q: Point3,
    through: Through,
    rolled: &Rolled,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let section = section_at(
        ball,
        supports,
        through.t,
        through.rho,
        rolled.accuracy,
        budget,
        stop,
    )?;
    Ok(section
        .and_then(|feet| feet.get(rail).copied())
        .map(|on| (on - q).length() <= rolled.tolerance))
}

/// The feet of the ball of radius `rho` on `supports` (the ball's surfaces, its sides) in its
/// section at the blended edge's `t`, solved from the edge's point dropped on each surface,
/// unproved as the pin's are; `None` where the section does not settle to a share of
/// `accuracy` (the pin's `ball_section_at` and `is_ball_at`).
///
/// # Errors
///
/// A stop or a spent budget.
fn section_at(
    ball: &Ball<'_>,
    supports: &[std::sync::Arc<Surface>; 2],
    t: f64,
    rho: f64,
    accuracy: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, InsertError> {
    use scx_curve::{Curve2, Line2};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_surface::blend::{Blend, Section, Size, Support};
    let (curve, _, _) = ball.spine;
    // the supports' rails are not read: the section is solved from its own seed
    let Ok(line) = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)) else {
        return Ok(None);
    };
    let [s0, s1] = supports;
    let [side0, side1] = ball.sides;
    let Ok(blend) = Blend::new(
        [
            Support::new(s0.clone(), side0, Curve2::Line(line)),
            Support::new(s1.clone(), side1, Curve2::Line(line)),
        ],
        curve.clone(),
        Size::Constant(Length::from_mm(rho)),
        Section::Circle,
    ) else {
        return Ok(None);
    };
    let p = curve.point(t);
    let mut seed = [Point2::ORIGIN; 2];
    for (slot, surface) in seed.iter_mut().zip(ball.surfaces) {
        match foot(surface, p, None, budget, stop)? {
            Some(uv) => *slot = uv,
            None => return Ok(None),
        }
    }
    budget.charge(1)?;
    Ok(match blend.feet_from(t, seed) {
        Ok(n) if n.residual <= crate::trace::SETTLED * accuracy => Some(n.feet),
        _ => None,
    })
}

/// The pin's sections of `untraced_round_leaves_its_face`: at each edge parameter strictly
/// between the blended edge's ends at this many even steps, the ball's section is judged.
const UNTRACED_STEPS: usize = 8;

/// The pin's judge in `untraced_round_leaves_its_face` (#18506): whether the ball of radius
/// `own` on `ball`'s surfaces has its contact on face `rail` off that face at every section
/// judged, at [`UNTRACED_STEPS`] even steps strictly inside the blended edge
/// ([`section_at`], within a share of `accuracy`); a section not found is not judged, and at
/// least one must be. `false` where any judged contact is on the face or near its boundary,
/// or where the face cannot tell.
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn wholly_off_face(
    body: &Brep,
    ball: &Ball<'_>,
    rail: usize,
    own: f64,
    accuracy: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use scx_brep::UvSide;
    let (Some(&face), Some(&surface)) = (ball.faces.get(rail), ball.surfaces.get(rail)) else {
        return Ok(false);
    };
    let Some(f) = body.face(face) else {
        return Ok(false);
    };
    let supports = ball.surfaces.map(|s| std::sync::Arc::new(s.clone()));
    let (_, interval, _) = ball.spine;
    let mut judged = false;
    for step in 1..UNTRACED_STEPS {
        #[allow(clippy::cast_precision_loss)] // step < UNTRACED_STEPS, small
        let share = step as f64 / UNTRACED_STEPS as f64;
        let t = interval.min() + (interval.max() - interval.min()) * share;
        let Some(feet) = section_at(ball, &supports, t, own, accuracy, budget, stop)? else {
            continue;
        };
        let Some(&on) = feet.get(rail) else {
            continue;
        };
        let Some(uv) = foot(surface, on, None, budget, stop)? else {
            return Ok(false);
        };
        judged = true;
        if f.contains_uv(uv) != Some(UvSide::Outside) {
            return Ok(false);
        }
    }
    Ok(judged)
}

/// The least of `f` over `[0, 1]` and where it is, as the pin finds it: at the [`STEPS`] + 1
/// even stations, then by [`GOLDEN`] steps of a golden-section search in the steps either
/// side of the least station. Infinite where no station has a value.
fn least_along(
    f: &mut impl FnMut(f64, &mut Budget) -> Result<f64, InsertError>,
    budget: &mut Budget,
) -> Result<(f64, f64), InsertError> {
    #[allow(clippy::cast_precision_loss)] // STEPS is small
    let steps = STEPS as f64;
    let (mut least, mut at) = (f64::INFINITY, 0.0);
    for j in 0..=STEPS {
        #[allow(clippy::cast_precision_loss)] // j <= STEPS
        let s = j as f64 / steps;
        let v = f(s, budget)?;
        if v < least {
            (least, at) = (v, s);
        }
    }
    if !least.is_finite() {
        return Ok((least, at));
    }
    let step = 1.0 / steps;
    let (mut a, mut b) = ((at - step).max(0.0), (at + step).min(1.0));
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = b - golden * (b - a);
    let mut x2 = a + golden * (b - a);
    let mut f1 = f(x1, budget)?;
    let mut f2 = f(x2, budget)?;
    for _ in 0..GOLDEN {
        if f1 < f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - golden * (b - a);
            f1 = f(x1, budget)?;
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + golden * (b - a);
            f2 = f(x2, budget)?;
        }
    }
    if f1 < least {
        (least, at) = (f1, x1);
    }
    if f2 < least {
        (least, at) = (f2, x2);
    }
    Ok((least, at))
}

/// The pin's golden-section steps about the least station of the blended edge, and its
/// bisection of the radius where the bands meet (`bands_meet_at`).
const MEET_STEPS: usize = 40;

/// The pin's floor on the halving of the radius where the bands meet, a share of the
/// blends' radius (`bands_meet_at`: `1e-6 own`).
const MEET_FLOOR: f64 = 1.0e-6;

/// A blend that rolls a ball, for [`bands_meet_at`]: its ball and its supports' surfaces,
/// shared by the sections at each trial radius.
pub(crate) struct Rolling<'a> {
    /// The ball.
    pub(crate) ball: Ball<'a>,
    /// Its faces' surfaces, in the ball's order.
    pub(crate) supports: [std::sync::Arc<Surface>; 2],
    /// Its edge's accuracy.
    pub(crate) accuracy: f64,
}

/// The pin's `bands_meet_at` (`SmFilletExecutive::BandsMeetAt`): the radius below which the
/// band `this` takes off a face it shares with `other` (its face `mine`, the other's
/// `theirs`) clears the other's, both balls of that radius; `None` where they do not meet
/// at their own radius `own`, or no radius below it clears them. At a radius, each of
/// [`STEPS`] stations of this blend's edge (then [`MEET_STEPS`] golden-section steps about
/// the least) solves this ball's section there and asks the other's ball through its foot
/// on the shared face ([`ball_through`]): the bands meet where that ball is no larger than
/// the radius. The radius is halved from `own` until they clear, then bisected
/// [`MEET_STEPS`] times. Two blends between the same two faces, the ball on the same sides,
/// name none: there the other's ball through the foot is this one's own at every radius, so
/// the pin's halving never clears (#24995's notch: the two side edges between the drum and
/// the notch's wall).
///
/// Deviations: each section is solved from the edge's point dropped on each surface, else
/// from the station before (the pin's guess), unproved (the pin's solve is not proved
/// either), and one that does not settle is no station, as one the pin's solve does not find. At a station the pin searches the other's
/// radius through the foot ([`ball_through`]) and reads it less the trial radius; scx reads
/// the other's ball of the trial radius itself ([`ball_gap`]): the same sign, so the same
/// meeting, with two drops in place of the search's ninety, and a value at every station.
/// The pin's search, bounded by the trial radius, has no value at a station where the
/// bands clear, so where they meet only between stations every station reads clear and the
/// radius it names is too large (`bug:bands-meet-between-stations`: two hole rims 9.5
/// apart, rounds of 2, meet at 1.75 and the pin's search names 1.773).
///
/// # Errors
///
/// A stop or a spent budget.
pub(crate) fn bands_meet_at(
    this: &Rolling<'_>,
    other: &Ball<'_>,
    mine: usize,
    theirs: usize,
    own: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    use scx_curve::{Curve2, Line2};
    use scx_num::math::BIG_DOUBLE;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_surface::blend::{Blend, Section, Size, Support};
    // Both blends between the same two faces, the ball on the same side of each: the other's
    // ball through any foot of this one's is this one's own, so the gap is nothing at every
    // station and every radius, and the halving below finds no radius at which they clear:
    // the pin's search names none in exact arithmetic, and only the sections' residue would
    // name one here.
    let same = |k: usize, j: usize| {
        this.ball.faces.get(k) == other.faces.get(j) && this.ball.sides.get(k) == other.sides.get(j)
    };
    if same(mine, theirs) && same(1 - mine.min(1), 1 - theirs.min(1)) {
        return Ok(None);
    }
    let (curve, interval, _) = this.ball.spine;
    let (lo_t, hi_t) = (interval.min(), interval.max());
    let at = |s: f64| lo_t + (hi_t - lo_t) * s;
    // the least, over the edge, of the other's ball through this one's foot less the radius
    let least_at = |rho: f64, budget: &mut Budget| -> Result<f64, InsertError> {
        // the supports' rails are not read: every section is solved from its own seed
        let Ok(rail) = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)) else {
            return Ok(BIG_DOUBLE);
        };
        let [s0, s1] = &this.supports;
        let [side0, side1] = this.ball.sides;
        let supports = [
            Support::new(s0.clone(), side0, Curve2::Line(rail)),
            Support::new(s1.clone(), side1, Curve2::Line(rail)),
        ];
        let Ok(blend) = Blend::new(
            supports,
            curve.clone(),
            Size::Constant(Length::from_mm(rho)),
            Section::Circle,
        ) else {
            return Ok(BIG_DOUBLE);
        };
        let mut near: Option<[Point2; 2]> = None;
        let mut g = |t: f64, budget: &mut Budget| -> Result<f64, InsertError> {
            let p = curve.point(t);
            let mut seed = [Point2::ORIGIN; 2];
            let before = near.map_or([None; 2], |n: [Point2; 2]| n.map(Some));
            for ((slot, surface), before) in seed.iter_mut().zip(this.ball.surfaces).zip(before) {
                match foot(surface, p, before, budget, stop)?.or(before) {
                    Some(uv) => *slot = uv,
                    None => return Ok(BIG_DOUBLE),
                }
            }
            budget.charge(1)?;
            // the section unproved, as the trace's own sampling reads it: settled to a share
            // of the edge's accuracy, or no station
            let section = match blend.feet_from(t, seed) {
                Ok(n) if n.residual <= crate::trace::SETTLED * this.accuracy => n,
                _ => return Ok(BIG_DOUBLE),
            };
            near = Some(section.uv);
            let Some(&q) = section.feet.get(mine) else {
                return Ok(BIG_DOUBLE);
            };
            // the foot's parameters are the shared face's own
            let at = section.uv.get(mine).copied();
            Ok(ball_gap(other, theirs, q, at, rho, budget, stop)?.unwrap_or(BIG_DOUBLE))
        };
        #[allow(clippy::cast_precision_loss)] // STEPS is small
        let steps = STEPS as f64;
        let (mut least, mut best) = (BIG_DOUBLE, 0.0);
        for j in 0..STEPS {
            #[allow(clippy::cast_precision_loss)] // j < STEPS
            let t = at((j as f64 + 0.5) / steps);
            let v = g(t, budget)?;
            if v < least {
                (least, best) = (v, t);
            }
        }
        if least.partial_cmp(&BIG_DOUBLE) != Some(core::cmp::Ordering::Less) {
            return Ok(least);
        }
        let step = (hi_t - lo_t) / steps;
        let (mut a, mut b) = (lo_t.max(best - step), hi_t.min(best + step));
        let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut x1 = b - golden * (b - a);
        let mut x2 = a + golden * (b - a);
        let mut f1 = g(x1, budget)?;
        let mut f2 = g(x2, budget)?;
        for _ in 0..MEET_STEPS {
            if f1 < f2 {
                b = x2;
                x2 = x1;
                f2 = f1;
                x1 = b - golden * (b - a);
                f1 = g(x1, budget)?;
            } else {
                a = x1;
                x1 = x2;
                f1 = f2;
                x2 = a + golden * (b - a);
                f2 = g(x2, budget)?;
            }
        }
        Ok(least.min(f1).min(f2))
    };
    // the bands meet at the blends' own radius, or nothing is named
    if !matches!(
        least_at(own, budget)?.partial_cmp(&0.0),
        Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
    ) {
        return Ok(None);
    }
    let (mut lo, mut hi) = (0.0, own);
    let mut tr = 0.5 * own;
    while tr > MEET_FLOOR * own {
        if least_at(tr, budget)? > 0.0 {
            lo = tr;
            break;
        }
        hi = tr;
        tr *= 0.5;
    }
    if lo <= 0.0 {
        return Ok(None);
    }
    for _ in 0..MEET_STEPS {
        let mid = 0.5 * (lo + hi);
        if least_at(mid, budget)? > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // the largest radius found clear, not the pin's middle of the last bracket: that may
    // lie past where the bands touch, so the size named would not build
    Ok(Some(lo))
}

#[cfg(test)]
mod tests;
