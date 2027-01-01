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

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, DecisionSite, Licence, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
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
    /// surface lies on it ([`ball_through`]), and a ball touches it within this.
    pub(crate) zone: f64,
    /// What the balls' drops owe so far ([`FitOwes`]), noted by the caller holding `cx`.
    pub(crate) owes: Owing,
    /// Whether a centre on a NURBS or procedural surface is dropped from its last foot
    /// ([`DropRoute::of`], owing [`FitOwes`]); else every drop is the nearest, the certified
    /// search, which owes nothing: for a caller with no `cx` to note owes on (the conic
    /// preflight, [`crate::insert::room_on_asked_faces`]; row PF5557).
    pub(crate) sheets: bool,
}

impl Ball<'_> {
    /// Whether either surface is NURBS or procedural, whose nearest points can lie on other
    /// sheets ([`DropRoute::Sheet`], row PF5557).
    pub(crate) fn has_sheets(&self) -> bool {
        self.surfaces
            .iter()
            .any(|s| DropRoute::of(s) == DropRoute::Sheet)
    }
}

/// A ball through a point found by [`ball_through`]: one whose last drop confirms it touches
/// the other face's surface, or one the search ended on that it does not (its bisection
/// closed on a jump of the touching function, or the foot at a domain end lies off the ball):
/// unresolved; or none found because a drop failed (row PF5557: no evidence that no ball
/// touches). An unknown carries the earliest reliable bound below any touching ball's
/// radius: the touching function read above 0 with every drop the nearest point, before the
/// first drop that followed a sheet from its last foot (t2's review 1218zz69: a foot followed
/// on its sheet is a local nearest only, and the radius an unresolved search ends on can lie
/// above the touching ball's).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Touch {
    /// A touching ball.
    Ball(Through),
    /// A ball found but not shown to touch: the earliest reliable bound below any touching
    /// ball's radius.
    Unresolved(f64),
    /// A drop failed (no foot, or none with a normal) before a ball was found: the earliest
    /// reliable bound below any touching ball's radius.
    Lost(f64),
}

impl Touch {
    /// The ball shown to touch; `None` where it is not shown (row PF5557: an unknown is no
    /// number).
    pub(crate) const fn shown(self) -> Option<Through> {
        match self {
            Self::Ball(t) => Some(t),
            Self::Unresolved(_) | Self::Lost(_) => None,
        }
    }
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
    foot_by(Feet::Proved, surface, p, near, budget, stop)
}

/// How a fit's ball finds the nearest point of a surface ([`foot_by`], row PF3745): the
/// certified search ([`Surface::invert`]), or in the sampled arm of decision site
/// `FitFoot` ([`DecisionSite::FitFoot`], [`fit_feet`]) the pin's global point solve
/// (`Surface::global_point_solve`, its `drop_point`), within the body's zone as the pin's
/// drop takes its face's tolerance ([`Surface::invert_in_arm`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Feet<'l, 'f> {
    /// The certified search.
    Proved,
    /// The pin's seeds and Newton under the arm's licence, within the zone (mm).
    Sampled(&'l Licence<'f>, f64),
}

/// [`foot`] found as `feet` says.
fn foot_by(
    feet: Feet<'_, '_>,
    surface: &Surface,
    p: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, InsertError> {
    budget.charge(1)?;
    let found = match feet {
        Feet::Proved => surface.invert(p, near, None, budget, stop),
        Feet::Sampled(licence, zone) => {
            surface.invert_in_arm(licence, p, near, None, zone, budget, stop)
        }
    };
    match found {
        Ok(found) => Ok(Some(found.foot().at)),
        Err(e) => surface_stop(e).map_or(Ok(None), Err),
    }
}

/// What a fit's drops owe (row PF5557), gathered on its [`Ball`] as the search runs and noted
/// on the operation by the caller that holds `cx` ([`FitOwes::noted`]).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FitOwes {
    /// A ball's centre was dropped on the continuing sheet from its last foot
    /// ([`Owed::FitSheet`]).
    pub(crate) sheet: bool,
    /// A local drop from the last foot was refused, or moved, and the search answered
    /// ([`Owed::PinRetry`], the pin's `drop_point_from`).
    pub(crate) retried: bool,
}

impl FitOwes {
    /// Both owed.
    const fn and(self, other: Self) -> Self {
        Self {
            sheet: self.sheet || other.sheet,
            retried: self.retried || other.retried,
        }
    }

    /// Noted on `cx`'s operation (recorded on its result when it finishes).
    pub(crate) fn noted(self, cx: &mut Cx<'_>) {
        if self.sheet {
            cx.scratch.owe(Owed::FitSheet, None);
        }
        if self.retried {
            cx.scratch.owe(Owed::PinRetry, None);
        }
    }
}

/// What a [`Ball`]'s drops owe so far ([`FitOwes`]), gathered through a shared reference.
#[derive(Debug, Default)]
pub(crate) struct Owing {
    sheet: std::sync::atomic::AtomicBool,
    retried: std::sync::atomic::AtomicBool,
}

impl Owing {
    /// `owes` added.
    fn add(&self, owes: FitOwes) {
        use std::sync::atomic::Ordering::Relaxed;
        self.sheet.fetch_or(owes.sheet, Relaxed);
        self.retried.fetch_or(owes.retried, Relaxed);
    }

    /// What is owed so far.
    pub(crate) fn get(&self) -> FitOwes {
        use std::sync::atomic::Ordering::Relaxed;
        FitOwes {
            sheet: self.sheet.load(Relaxed),
            retried: self.retried.load(Relaxed),
        }
    }

    /// What is owed so far, cleared.
    pub(crate) fn take(&self) -> FitOwes {
        use std::sync::atomic::Ordering::Relaxed;
        FitOwes {
            sheet: self.sheet.swap(false, Relaxed),
            retried: self.retried.swap(false, Relaxed),
        }
    }
}

/// How the centre of a ball on the other face's surface is dropped, chosen before the search
/// from that surface's kind (row PF5557): from the last foot on a NURBS or procedural
/// surface, whose nearest point can lie on another sheet ([`foot_from`]); else the nearest,
/// in closed form or by the search ([`foot_by`]), the pin's fast drop.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DropRoute {
    /// From the last foot.
    Sheet,
    /// The nearest.
    Nearest,
}

impl DropRoute {
    /// The route for `surface`.
    const fn of(surface: &Surface) -> Self {
        if matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_)) {
            Self::Sheet
        } else {
            Self::Nearest
        }
    }
}

/// The pin's drop with a guess (`Surface::drop_point` with `guess_uv`, `drop_point_from`,
/// pin 6ead6f50ca `surface/surface/p5.rs:1217-1305`) of `p` on `surface` from `guess`, the
/// foot of a nearby centre, on the route [`DropRoute::Sheet`]: Newton from `guess` alone
/// ([`Surface::point_near`], the pin's `local_point_solve`), its foot judged by
/// [`verdict`] (the pin's `drop_result_verdict`):
/// - [`Verdict::Foot`]: the answer, the ball's foot on the sheet it touched at the last
///   radius ([`FitOwes::sheet`]): the nearest point can jump to another sheet (a ball near
///   one flank of a blade nearer the blade's tip past some radius), where the touching
///   function is not continuous and its sign change is no touching ball;
/// - [`Verdict::Moved`] (the pin's `MovedFoot`, a foot at a bounded end of the domain away
///   from `guess`): a candidate; the search ([`foot_by`]) answers, the candidate kept where
///   the search finds none or the candidate is nearer (the pin's `keep_moved`);
/// - [`Verdict::Refused`], or no foot: the search answers.
///
/// Retried ([`Owed::PinRetry`], [`FitOwes::retried`]): the search after a local drop not
/// taken is the pin's own fall-back to its global solve in `drop_point_from` (row RD106), triggered as
/// the pin's is (the local solve not converged, or its verdict not `Foot`). A stop or a
/// spent budget of either solve is the answer. The search's foot is the pin's global answer:
/// the nearest point, of whose copies across a seam the one nearest `guess` is taken
/// ([`copy_nearest`], row PF5599); like the pin's, it is the nearest point, so where the
/// nearest lies on another sheet the ball changes sheet there.
fn foot_from(
    feet: Feet<'_, '_>,
    surface: &Surface,
    p: Point3,
    guess: Point2,
    owes: &mut FitOwes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, InsertError> {
    budget.charge(1)?;
    let local = match surface.point_near(p, guess, budget, stop) {
        Ok(found) => found,
        Err(e) => match surface_stop(e) {
            Some(stopped) => return Err(stopped),
            None => None,
        },
    };
    // a foot Newton left past an end is snapped onto it, and read and returned there
    let moved = match local.map(|uv| {
        let uv = in_domain(surface, uv);
        (uv, verdict(surface, p, guess, uv))
    }) {
        Some((uv, Verdict::Foot)) => {
            owes.sheet = true;
            return Ok(Some(uv));
        }
        Some((uv, Verdict::Moved)) => Some(uv),
        Some((_, Verdict::Refused)) | None => None,
    };
    owes.retried = true;
    let found = foot_by(feet, surface, p, Some(guess), budget, stop)?
        .map(|uv| copy_nearest(surface, p, uv, guess));
    let gap = |uv: Point2| p.distance(surface.point(uv));
    Ok(match (found, moved) {
        (Some(g), Some(m)) if gap(m) < gap(g) => {
            owes.sheet = true;
            Some(m)
        }
        (None, Some(m)) => {
            owes.sheet = true;
            Some(m)
        }
        (found, _) => found,
    })
}

/// The pin's choice among its global drop's answers (`drop_point_from`, pin ca90a33b45
/// `surface/surface/p5.rs:1338-1420`: with a guess, the solution nearest it in parameters, the
/// first of the nearest in the solve's order): the global solve answers a minimise with one
/// foot, the nearest point, and its copies across each seam it lies on
/// (`SurfPtGlobalSolver::check_seams`, `surface_point_solve/p2.rs:849`), so the choice is
/// among the copies of the nearest point, never another foot. A closed direction is periodic
/// here (the pin's `is_closed`, [`scx_nurbs_surface::NurbsSurface::with_period`]); along
/// each, `uv` (taken into its base period) within `0.001` of the domain's diagonal of an end
/// lies on the seam: it is moved onto that end where the distance there is no greater (the
/// pin's "right on is better"), and the other end is a copy (the pin's error-norm test holds,
/// the two ends being one curve). The copy nearest `guess` is the answer, the lower parameter
/// on a tie (the solve's sorted order). A bounded direction has no copies.
fn copy_nearest(surface: &Surface, p: Point3, uv: Point2, guess: Point2) -> Point2 {
    use scx_num::domain::ParamDomain;
    let domain = surface.domain();
    let length = |d: &ParamDomain| match d {
        ParamDomain::Periodic { period, .. } => *period,
        ParamDomain::Bounded(e) => e.max() - e.min(),
        // no length: the pin's domains are finite (a natural domain)
        _ => 0.0,
    };
    let near_seam = 0.001 * scx_num::fmath::hypot(length(&domain.u), length(&domain.v));
    let gap = |uv: Point2| p.distance(surface.point(uv));
    // each direction's values: the foot's own (or moved onto the seam) and its copy across it
    let copies = |d: &ParamDomain, x: f64, onto: &dyn Fn(f64) -> Point2| -> [f64; 2] {
        let (&ParamDomain::Periodic { period, base, .. }, Some(k)) = (d, d.turns(x)) else {
            return [x, x];
        };
        let x = x - k * period;
        let (near, far) = if x < base + 0.5 * period {
            (base, base + period)
        } else {
            (base + period, base)
        };
        if (x - near).abs() > near_seam {
            return [x, x];
        }
        let x = if gap(onto(near)) <= gap(onto(x)) {
            near
        } else {
            x
        };
        [x.min(far), x.max(far)]
    };
    let us = copies(&domain.u, uv.x, &|u| Point2::new(u, uv.y));
    let mut best = uv;
    let mut best_d = f64::INFINITY;
    for u in us {
        let vs = copies(&domain.v, uv.y, &|v| Point2::new(u, v));
        for v in vs {
            let c = Point2::new(u, v);
            let (du, dv) = (c.x - guess.x, c.y - guess.y);
            let d = du * du + dv * dv;
            if d < best_d {
                best = c;
                best_d = d;
            }
        }
    }
    best
}

/// `uv` clamped into `surface`'s bounded parameter ranges: a foot Newton leaves past an end
/// is that end's point, read ([`verdict`]) and returned there.
fn in_domain(surface: &Surface, uv: Point2) -> Point2 {
    use scx_num::domain::ParamDomain;
    let domain = surface.domain();
    let clamp = |d: &ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        _ => x,
    };
    Point2::new(clamp(&domain.u, uv.x), clamp(&domain.v, uv.y))
}

/// How a local foot was found ([`verdict`], the pin's `DropVerdict`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// A foot: the answer.
    Foot,
    /// A foot at a bounded end of the domain away from its guess: a candidate, the search
    /// decides.
    Moved,
    /// Not a foot: the search answers.
    Refused,
}

/// The pin's `drop_result_verdict` (`surface/surface/p7.rs:3376-3457`) of a local foot `uv`
/// of `p` found from `guess`: a [`Verdict::Foot`] where it lies on `p`, or where it lies no
/// more than half the domain's length from `guess` in each parameter and `p` lies square to
/// the surface there (the gradient of the distance within the pin's tight tolerance,
/// `EFF_ZERO (1 + |p|)`); else, where at a bounded end of the domain in a parameter `p`
/// points out of it (square in the other), a [`Verdict::Moved`], or a foot where that is
/// `guess` itself; anything else [`Verdict::Refused`].
///
/// Beyond the pin (docs/12 `drop-verdict-takes-a-saddle`): a foot or a moved candidate only
/// where the distance is least there along each parameter whose first derivative vanishes,
/// at a bounded end of the domain too (the distance's second derivatives,
/// `S_i . S_j - (p - S) . S_ij`, not negative past `EFF_ZERO` of their scale); the pin takes
/// a saddle or a farthest point (on `S = (u, u^2, v)`, `p = (0, 1, 0)` from `(0, 0)` its
/// foot is `(0, 0)` at distance 1, the nearest `(sqrt(1/2), 0)` at `sqrt(3/4)`; the same
/// with u from 0, at the domain's end; and `p = (0, 1, 1.5)` from `(0, 1)`, held at the end
/// v = 1 but free along u), which is refused here, for the search. On an internal knot line
/// each feasible direction is read on its own piece, in both parameters (row PF5557, t2's
/// review 1218zz69): across a knot where only the tangent is continuous the distance can rise
/// one way and fall the other (`S = (u, y(u), v)`, `y = u^2` below 0 and 0 above, `p = (0, 1,
/// 0)` at `(0, 0)`: least to the right, `1 - u^2 + u^4` to the left), and a direction along
/// which it falls refuses the foot and the moved candidate alike.
///
/// `uv` lies in the surface's domain ([`in_domain`]); it is at a bounded end in a parameter
/// only where it equals that end.
fn verdict(surface: &Surface, p: Point3, guess: Point2, uv: Point2) -> Verdict {
    use scx_num::domain::ParamDomain;
    use scx_num::math::EFF_ZERO;
    let on = surface.point(uv);
    if (p - on).length() < EFF_ZERO {
        return Verdict::Foot;
    }
    let domain = surface.domain();
    let span = |d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        _ => None,
    };
    let (su, sv) = (span(&domain.u), span(&domain.v));
    let far = |s: Option<(f64, f64)>, step: f64| s.is_some_and(|(a, b)| step.abs() > 0.5 * (b - a));
    if far(su, uv.x - guess.x) || far(sv, uv.y - guess.y) {
        return Verdict::Refused;
    }
    let gap = p - on;
    let tight = EFF_ZERO * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
    // the feasible directions along each parameter, with the piece each is read on: inward
    // only at a bounded end of the domain (where the gap pointing out of it holds the point to
    // first order), both ways inside, each on its own side of a knot line (row PF5557, t2's
    // C1 knot: the tangent can be continuous across it while the second derivative jumps)
    // An end is one the point lies on (row PF5557, t2's review 1218zz94: an absolute strip
    // made a point inside a domain 2^-39 long an end in both parameters, read on one quadrant
    // only); a point inside keeps both directions.
    let dirs = |s: Option<(f64, f64)>, x: f64| -> &'static [(f64, Approach)] {
        match s {
            Some((a, _)) if x <= a => &[(1.0, Approach::Above)],
            Some((_, b)) if x >= b => &[(-1.0, Approach::Below)],
            _ => &[(1.0, Approach::Above), (-1.0, Approach::Below)],
        }
    };
    let (du, dv) = (dirs(su, uv.x), dirs(sv, uv.y));
    // each feasible quadrant read on its own piece: two pieces agreeing (even the two
    // diagonal ones) say nothing of the others where C0 knot lines cross (row PF5557, t2's
    // review 1218zz86: a bilinear patch raised at one corner only)
    // perf: up to four jet reads per verdict (two at a bounded end in one parameter, one at a
    // corner of the domain), where the pin reads one
    let mut square = true;
    for &(sign_u, side_u) in du {
        for &(sign_v, side_v) in dv {
            let jet = surface.jet::<2>(uv, [side_u, side_v]);
            let (Some(ju), Some(jv)) = (jet.get(1, 0), jet.get(0, 1)) else {
                return Verdict::Refused;
            };
            let (Some(eu), Some(ev)) = (ju.normalized(), jv.normalized()) else {
                return Verdict::Refused;
            };
            let (fu, fv) = (gap.dot(eu.as_vec()), gap.dot(ev.as_vec()));
            // the distance's first derivative along the direction is `-sign f`: it may not
            // fall past the tight tolerance
            let rises = |sign: f64, f: f64| sign * f <= tight;
            // where it vanishes the second decides, at a bounded end too where moving inward
            // is feasible (t2's boundary saddles)
            let level = [fu.abs() <= tight, fv.abs() <= tight];
            if !(rises(sign_u, fu)
                && rises(sign_v, fv)
                && least_along_free(&jet, gap, level, sign_u * sign_v))
            {
                return Verdict::Refused;
            }
            square &= fu.abs() + fv.abs() < tight;
        }
    }
    // square to the surface on every piece: a foot; held at an end, a foot only at its guess
    if square || uv == guess {
        Verdict::Foot
    } else {
        Verdict::Moved
    }
}

/// Whether the distance from `p` (`gap = p - S`) is least at the surface's point along the
/// parameters `free` (those its first derivative vanishes along, [`verdict`]), moving into one
/// quadrant (`cross` the product of its two directions' signs): the Hessian of half the squared
/// distance, `S_i . S_j - gap . S_ij`, not negative there along each free parameter (its
/// diagonal) and, where both are free, over the quadrant's directions `(a, b)`, `a, b >= 0`
/// (`huu a^2 + 2 cross huv a b + hvv b^2`: least where the determinant is not negative, or
/// where `cross huv` is not negative and both diagonals are positive past `EFF_ZERO` of their
/// scale; with a diagonal zero, the mixed term proves nothing, since along that axis the
/// higher orders decide), past `EFF_ZERO` of its scale. Over the four quadrants of one smooth
/// piece this is the Hessian not negative; on a quadrant alone, as where C0 knot lines cross
/// (t2's review 1218zz86, row PF5557), its opposite quadrants' directions do not count. A jet
/// without the second derivatives is taken as least (the pin's test alone).
fn least_along_free(
    jet: &scx_num::jet::SurfaceJet<Vec3, 2>,
    gap: Vec3,
    free: [bool; 2],
    cross: f64,
) -> bool {
    use scx_num::math::EFF_ZERO;
    let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
        jet.get(1, 0),
        jet.get(0, 1),
        jet.get(2, 0),
        jet.get(1, 1),
        jet.get(0, 2),
    ) else {
        return true;
    };
    let huu = su.dot(su) - gap.dot(suu);
    let hvv = sv.dot(sv) - gap.dot(svv);
    let huv = su.dot(sv) - gap.dot(suv);
    let (uu, vv) = (su.dot(su), sv.dot(sv));
    let ok_u = !free[0] || huu >= -EFF_ZERO * uu;
    let ok_v = !free[1] || hvv >= -EFF_ZERO * vv;
    // the mixed term may settle the quadrant only where both axes rise strictly: a zero along
    // an axis leaves the higher orders undecided (row PF5557, t2's review 1218zz94: `(u, u^2/2
    // + u^3 - 2 u v, v)` from `(0, 1, 0)` at its corner, Hessian `[[0, 2], [2, 1]]`, falls
    // along `v = 0` at third order)
    let ok_both = !(free[0] && free[1])
        || (huu > EFF_ZERO * uu && hvv > EFF_ZERO * vv && cross * huv >= 0.0)
        || huu * hvv - huv * huv >= -EFF_ZERO * uu * vv;
    ok_u && ok_v && ok_both
}

/// A fit over balls of `body`'s edges whose feet are found as [`Feet`] says, run through
/// decision site `FitFoot` (row PF3745, research 105): under `Proofs::Sample` and where
/// one of `balls`' surfaces (read before the fit) is NURBS, `fit` with the
/// sampled feet, the fit's answer marked on `cx` at body level ([`Cx::settle`]); otherwise
/// `fit` with the certified feet, nothing marked. Every other kind's foot is its closed form
/// either way, so the gate, decided up front from the surfaces, is a route and not a retry.
/// What the balls' drops owe ([`FitOwes`], row PF5557) is noted on `cx` after the fit, in
/// every mode.
///
/// Sampled ([`Owed::FitFoot`]): a foot of the pin's seeds and Newton may be a local
/// nearest only. Proof owed: the certified search's gap ([`Surface::invert`]). Pin method:
/// `solidcore::surface::surface::p4::Surface::global_point_solve` (through the fit's
/// `drop_point`, `solidcore::blend::fillet_executive::session::fit_size::ball_touching`).
///
/// # Errors
///
/// `fit`'s.
pub(crate) fn fit_feet<T>(
    cx: &mut Cx<'_>,
    balls: &[&Ball<'_>],
    zone: f64,
    fit: impl FnOnce(Feet<'_, '_>, &mut Cx<'_>) -> Result<T, InsertError>,
) -> Result<T, InsertError> {
    let nurbs = balls
        .iter()
        .flat_map(|b| b.surfaces)
        .any(|s| matches!(s, Surface::Nurbs(_)));
    let d = cx.fork_decision_when(
        DecisionSite::FitFoot,
        fit,
        |_, _| Ok(nurbs),
        |cx, fit| fit(Feet::Proved, cx),
        |cx, licence, fit| sampled::fit(licence, zone, cx, fit),
    );
    balls
        .iter()
        .fold(FitOwes::default(), |o, b| o.and(b.owes.get()))
        .noted(cx);
    Ok(cx.settle(d?, None))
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
/// `None` where none does (`q` not on the ball's side of the other surface), or where its
/// centre lies square to the blended edge past one of its ends; [`Touch::Lost`] where a drop
/// finds no foot or no normal there, at `q` too, and from radius 0 where the other surface has
/// no normal at q's foot and `q` lies off it (row PF5557: q's side unknown).
/// Its feet are found as `feet` says ([`Feet`]); the centres' drops after the first as
/// [`DropRoute::of`] the other surface chooses before the search (row PF5557: from the last foot,
/// [`foot_from`], on a NURBS or procedural surface), what they owe gathered on `ball`. The
/// ball found is [`Touch::Ball`] only where its centre lies its offset from its last foot,
/// within the zone (the distance itself, which at a domain end is not along the normal).
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // each read
pub(crate) fn ball_through(
    feet: Feet<'_, '_>,
    ball: &Ball<'_>,
    k: usize,
    q: Point3,
    max: f64,
    ratio: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Touch>, InsertError> {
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
    // the pin's far test (#27610, solidcore#3553): a ball of radius rho touching face k's
    // surface at q and the other surface has its feet at most rho (ratio_k + ratio_j) apart,
    // so q's foot on the other surface (the drop `h` makes at rho 0) lies no further than
    // that for any rho up to `max`; past twice that (the pin's factor, clear of the other
    // surface's extension past its face, which the search's feet can reach) and the zone, no
    // ball up to `max` touches both: none, after this one drop instead of the search's (up to
    // STEPS + 62); a geometric bound decided before the search, not a retry
    // a drop that fails is no evidence that no ball touches (row PF5557)
    let Some(at_q) = foot_by(feet, sj, q, None, budget, stop)? else {
        return Ok(Some(Touch::Lost(0.0)));
    };
    let f_q = sj.point(at_q);
    let n_q = toward(sj, side_j, at_q).map(|(_, n_q)| n_q);
    let reach = max * (ratio_k.abs() + ratio_j.abs());
    if q.distance(f_q) > 2.0 * reach + ball.zone {
        return Ok(None);
    }
    let Some(uv) = foot_by(feet, sk, q, None, budget, stop)? else {
        return Ok(Some(Touch::Lost(0.0)));
    };
    // no normal at q's own foot: no direction for the centre, and no evidence that no ball
    // touches (t2's review 1218zz69)
    let Some((_, n)) = toward(sk, side_k, uv) else {
        return Ok(Some(Touch::Lost(0.0)));
    };
    // h(rho) = <c - f, n'> - rho: `None` where the centre drops on no point of the other
    // surface; with the foot, the next drop's start (at rho 0, q's own foot above)
    // `q` on the ball's side of the other surface and off it: a `q` on it (where the two faces
    // meet again, as a sliced cylinder's flat face meets its side at both of its long edges)
    // is touched only by the empty ball, rho 0, never a blend's; the pin reads `h0 > 0`
    // exactly, so its rounding decides there (PF1922, docs/12
    // `fit-empty-ball-where-faces-meet-again`); scx decides it within the body's zone. Where
    // the other surface has no normal at q's foot (its parameter lines meet there, as the back
    // `(30 u, 2, 10 - 10 v^2)` at v = 0) q's side is unknown: a `q` on the surface is still
    // touched only by the empty ball, but off it the ball is lost from radius 0 (row PF5557,
    // t2's ruling A, review 1218zz86). A missing normal is no evidence that no ball touches,
    // and a search from a `q` whose side is not read can find a later contact from the wrong
    // side (t2's `z = -v|v|` wall with offsets in ratio 2 : 1, a ball at 0.488 where the same
    // surface written regularly has none)
    let Some(n_q) = n_q else {
        return Ok((q.distance(f_q) > ball.zone).then_some(Touch::Lost(0.0)));
    };
    if (q - f_q).dot(n_q) <= ball.zone {
        return Ok(None);
    }
    let route = if ball.sheets {
        DropRoute::of(sj)
    } else {
        DropRoute::Nearest
    };
    let mut owes = FitOwes::default();
    let mut guess: Point2 = at_q;
    let mut h = |rho: f64,
                 owes: &mut FitOwes,
                 budget: &mut Budget|
     -> Result<Option<(f64, Point3)>, InsertError> {
        let c = q + n * (rho * ratio_k);
        let dropped = match route {
            DropRoute::Sheet => foot_from(feet, sj, c, guess, owes, budget, stop)?,
            DropRoute::Nearest => foot_by(feet, sj, c, Some(guess), budget, stop)?,
        };
        let Some(uv) = dropped else {
            return Ok(None);
        };
        guess = uv;
        let Some((f, nj)) = toward(sj, side_j, uv) else {
            return Ok(None);
        };
        Ok(Some(((c - f).dot(nj) - rho * ratio_j, f)))
    };
    let found = search(&mut h, &mut owes, max, budget);
    ball.owes.add(owes);
    let (rho, f, sure) = match found? {
        Searched::Root(rho, f, sure) => (rho, f, sure),
        Searched::Above => return Ok(None),
        Searched::Lost(sure) => return Ok(Some(Touch::Lost(sure))),
    };
    // the ball's centre square to the blended edge within it, not past an end
    let (curve, interval, closed) = ball.spine;
    let centre = q + n * (rho * ratio_k);
    budget.charge(1)?;
    let t = match curve.invert_within(centre, Some(&interval), budget, stop) {
        Ok(found) => found.foot().at,
        // not read square to the edge: no evidence that the ball is past an end
        Err(e) => return curve_stop(e).map_or(Ok(Some(Touch::Lost(sure))), Err),
    };
    let ends = AT_END * (1.0 + (interval.max() - interval.min()));
    let inside = closed || (t > interval.min() + ends && t < interval.max() - ends);
    if !inside {
        return Ok(None);
    }
    // its last foot its offset from the centre: the distance, not along the normal, which
    // at a domain end is no distance (row PF5557); a negative offset's centre lies past the
    // other face, as far from its foot (a conic in an acute wedge, row PF4358)
    let touches = (centre.distance(f) - rho * ratio_j.abs()).abs() <= ball.zone;
    Ok(Some(if touches {
        Touch::Ball(Through {
            rho,
            chord: (q - f).length(),
            t,
        })
    } else {
        Touch::Unresolved(sure)
    }))
}

/// What [`search`] found.
#[derive(Debug, Clone, Copy)]
enum Searched {
    /// The least root: the radius, the last foot there, and the earliest reliable bound
    /// ([`Touch`]).
    Root(f64, Point3, f64),
    /// `h` above 0 at every step up to the search's end.
    Above,
    /// A drop found no foot (`h` names nothing): the earliest reliable bound ([`Touch`]). A
    /// failed drop is no exclusion (row PF5557).
    Lost(f64),
}

/// [`ball_through`]'s search of its touching function `h` (the pin's steps and bisection,
/// `ball_touching`) for its least root in `(0, max]` ([`Searched`]). `sure` is the radius up
/// to which `h` was read above 0 before any drop followed a sheet (`owes.sheet`, fresh at the
/// start): past that a read above 0 shows no more than that the ball misses the sheet
/// followed.
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::type_complexity)] // h's own signature
fn search(
    h: &mut impl FnMut(f64, &mut FitOwes, &mut Budget) -> Result<Option<(f64, Point3)>, InsertError>,
    owes: &mut FitOwes,
    max: f64,
    budget: &mut Budget,
) -> Result<Searched, InsertError> {
    let (mut lo, mut sure) = (0.0, 0.0);
    for i in 1..=STEPS {
        #[allow(clippy::cast_precision_loss)] // i <= STEPS, exact
        let hi = max * i as f64 / STEPS as f64;
        let Some((h_hi, _)) = h(hi, owes, budget)? else {
            return Ok(Searched::Lost(sure));
        };
        if h_hi > 0.0 {
            lo = hi;
            if !owes.sheet {
                sure = lo;
            }
            continue;
        }
        let (mut a, mut b) = (lo, hi);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (a + b);
            let Some((h_mid, _)) = h(mid, owes, budget)? else {
                return Ok(Searched::Lost(sure));
            };
            if h_mid > 0.0 {
                a = mid;
                if !owes.sheet {
                    sure = a;
                }
            } else {
                b = mid;
            }
        }
        let rho = 0.5 * (a + b);
        return Ok(match h(rho, owes, budget)? {
            Some((_, f)) => Searched::Root(rho, f, sure),
            None => Searched::Lost(sure),
        });
    }
    Ok(Searched::Above)
}

/// How far the other face's surface lies beyond the ball of radius `rho` that touches face
/// `k`'s surface at `q` (its parameters there `at`, where known), along that surface's normal at its foot: `(c - f) . n' - rho` for
/// the centre `c` and its foot `f` on the other surface, as [`ball_through`]'s `h` reads it;
/// at most 0 where a ball through `q` no larger than `rho` touches both, which is where
/// [`ball_through`]'s radius is at most `rho`; below 0 too where `q` lies past the other
/// surface, off the ball's side (row `PF4208`: the band through `q` reaches across the
/// other's edge). `None` where it names none: a drop that finds no foot, or the centre
/// square to the blended edge past one of its ends.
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
    // q on the ball's side of the other surface, as the search starts; past it (row
    // PF4208), the band through q reaches across the other ball's own edge, where that
    // surface leaves the face both share: the bands meet there at any radius, and the gap
    // is read as q's depth past the surface less the radius (below 0). The pin's
    // `ball_through` finds no ball there and its `bands_meet_at` reads the station clear, so
    // a band wider than the face both share names no fit (the 2 mm slot's floor rounds at
    // 2, docs/12 `bands-past-the-other-edge-read-clear`)
    let Some(at_q) = foot(sj, q, None, budget, stop)? else {
        return Ok(None);
    };
    match toward(sj, side_j, at_q) {
        Some((f, nj)) if (q - f).dot(nj) > 0.0 => {}
        Some((f, nj)) => return Ok(Some((q - f).dot(nj) - rho)),
        None => return Ok(None),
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

/// How a ball's fit is confirmed on the blend's own section ([`rolls_through`]), and which of
/// its rails rolled over a smooth far edge of their faces the whole length
/// ([`crate::tangent_roll`], the pin's `rolled_faces`): the ball's faces and surfaces are the
/// faces it rolls on, and this says which it rolled off (none for a ball that rolls on the
/// faces it was asked on, confirmed all the same: row PF5557).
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

impl Rolled {
    /// Whether a rail rolled over onto the face beyond.
    pub(crate) fn rolls(&self) -> bool {
        self.off.iter().any(Option::is_some)
    }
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
/// inside the band and does not bound it. With `rolled` (every ball's radius, rolled or
/// not: row PF5557), each boundary point sizes the ball only where the blend's own ball of
/// that size touches it, or where that cannot be told ([`rolls_through`]): the ball through
/// it may touch the surface rolled onto on another sheet (beyond a boss, against the other
/// face's surface extended), or touch both faces' surfaces where the blend's ball never
/// rolls (a blade's ball through its tip, touching the bore beneath it). The pin confirms
/// only a rolled rail's. Only a ball's radius is sized so ([`FitKind::Radius`]; `None`
/// otherwise).
///
/// With `only` (the pin's `pOnly`), only the rail on that face is sized: the rails stay on
/// that face (the pin's `NoteFitOnFace`, a crease across a tangent edge off that face).
///
/// A point sizes the ball only where shown to (row PF5557): its ball touches the other face
/// ([`Touch::Ball`]) and, with `rolled`, the blend's section there is found and touches it; a
/// section found not to touch bounds nothing; any other point is unresolved, and where one
/// lies below the least bound shown the size is [`Sized::Withheld`] (the pin takes such a
/// point as a bound, and confirms no unrolled ball).
///
/// A seam of the face (both its fins on the face) bounds nothing: the face runs on across it
/// and so does the rail (row `PF2896`). The pin sizes its seams as boundary points too, which
/// it never meets where a seam is whole (it ends at the rail's vertex or at a pole the band
/// takes); a sphere's seam cut by a hole, its piece from the hole to a pole inside the band,
/// read as a boundary, gave a size of 0 at the pole.
///
/// With [`Walls::Under`] (a chamfer cut under the walls beside it, row PF4948), a concave edge
/// between planes ([`cut_under`]) bounds nothing: past it the rail runs under the wall that
/// stands there, and the chamfer is cut there as well. The pin names the size at that edge, which
/// is not the largest it builds. The walls that stopped the refused rail ([`Stopped`]) are sized
/// in the same search and kept apart ([`OnFaces::walled`]).
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // the pin's inputs, each read
pub(crate) fn largest_size_on_its_faces(
    feet: Feet<'_, '_>,
    body: &Brep,
    edge: EdgeId,
    ball: &Ball<'_>,
    kind: FitKind,
    own: f64,
    ratio: [f64; 2],
    rolled: Option<&Rolled>,
    only: Option<FaceId>,
    walls: Walls,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnFaces, InsertError> {
    let Some(blended) = body.edge(edge) else {
        return Ok(OnFaces::default());
    };
    if rolled.is_some() && kind != FitKind::Radius {
        // the confirmation rolls the blend's ball: a rolled rail of another kind is not sized
        return Ok(OnFaces::default());
    }
    let ends = [blended.start().id(), blended.end().id()];
    let max = match kind {
        FitKind::Radius => 2.0 * own,
        FitKind::Chord => 20.0 * own,
        FitKind::Scale => 2.0,
    };
    // the supports of the confirming sections, shared by every trial radius
    let supports = rolled.map(|_| ball.surfaces.map(|s| std::sync::Arc::new(s.clone())));
    // what bounds the rails, and what does with the walls that stopped the refused rail
    let (mut bounds, mut walled) = (Bounds::default(), Bounds::default());
    // row PF6138: each face's least size, and whether the face is used up at it
    // ([`Bound::UsedUp`], [`strip_used_up`]): proved only for a ball of a radius or a chord
    // (one size in mm; the offsets' factor of [`FitKind::Scale`] stays open) rolling unrolled
    // between two planes about an exact line, whose size through a point is then the same at
    // every point of a line parallel to the edge (the ball's section moves along it unchanged)
    let accuracy = crate::chain::accuracy(body, blended);
    let along = exact_line(blended).filter(|_| {
        kind != FitKind::Scale
            && rolled.is_none_or(|r| !r.rolls())
            && ball.surfaces.iter().all(|s| matches!(s, Surface::Plane(_)))
    });
    for (rail, &face) in ball.faces.iter().enumerate() {
        if only.is_some_and(|o| o != face) {
            continue;
        }
        let Some(f) = body.face(face) else {
            continue;
        };
        // this face's edges sized, with their least sizes
        let (mut on_face, mut on_walled) = (Vec::new(), Vec::new());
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
            // the face's own seam: no boundary (PF2896). A sheet's free edge (one fin) is a
            // boundary: the pin sizes every edge of the face (`largest_size_on_its_faces`),
            // so a rail off an L sheet's free edge names the fit there (row PF4427)
            if e.fins().len() == 2 && e.fins().all(|fin| fin.face == face) {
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
            let under = match walls {
                Walls::Under(by) if along.is_some() && cut_under(body, e, own, budget, stop)? => {
                    if !by.is_some_and(|by| by.at(edge, face, e.id())) {
                        continue;
                    }
                    true
                }
                _ => false,
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |s: f64| {
                curve.point(interval.min() + (interval.max() - interval.min()) * s.clamp(0.0, 1.0))
            };
            // a point's size where it is shown to bound; one not shown to bound or not is
            // kept apart (`unresolved`, row PF5557), a miss bounds nothing
            let mut unresolved = f64::INFINITY;
            let mut size_at = |s: f64, budget: &mut Budget| -> Result<f64, InsertError> {
                let q = at(s);
                let Some(touch) = ball_through(feet, ball, rail, q, max, ratio, budget, stop)?
                else {
                    return Ok(f64::INFINITY);
                };
                let through = match touch {
                    Touch::Ball(t) => t,
                    // not shown: withheld from the earliest reliable bound (t2's review
                    // 1218zz69: the radius an unresolved search ends on can lie above the
                    // touching ball's); a radius bounds it below, a chord nothing
                    Touch::Unresolved(below) | Touch::Lost(below) => {
                        let below = if kind == FitKind::Chord { 0.0 } else { below };
                        unresolved = unresolved.min(below);
                        return Ok(f64::INFINITY);
                    }
                };
                let mut shown = true;
                if let (Some(r), Some(supports)) = (rolled, &supports) {
                    // a bound only where the blend's own ball of that size touches q, none
                    // where it does not; unresolved where its section is not found (the pin
                    // takes that as a bound): the touching ball's size bounds it below
                    match rolls_through(ball, supports, rail, q, through, r, budget, stop)? {
                        Some(true) => {}
                        Some(false) => return Ok(f64::INFINITY),
                        None => shown = false,
                    }
                }
                let size = if kind == FitKind::Chord {
                    through.chord
                } else {
                    through.rho
                };
                if shown {
                    Ok(size)
                } else {
                    unresolved = unresolved.min(size);
                    Ok(f64::INFINITY)
                }
            };
            let (least, s) = least_along(&mut size_at, budget)?;
            let site = FitSite {
                face,
                at: Some(at(s)),
                from: None,
            };
            on_walled.push((e.id(), least));
            walled.point(least, site, unresolved);
            if !under {
                on_face.push((e.id(), least));
                bounds.point(least, site, unresolved);
            }
        }
        for (to, sized) in [(&mut bounds, &on_face), (&mut walled, &on_walled)] {
            to.face(sized, |on| {
                along.is_some_and(|d| strip_used_up(f, blended, on, d))
            });
        }
    }
    Ok(OnFaces {
        fit: bounds.sized(accuracy),
        walled: walled.sized(accuracy),
    })
}
/// How a blend takes the walls that stand on its faces ([`largest_size_on_its_faces`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Walls {
    /// Their feet bound its rails, as any edge does.
    Bound,
    /// It is cut under them ([`cut_under`]): they bound nothing, but for the size read apart where
    /// the blend was refused at one.
    Under(Option<Stopped>),
}

/// What a refused blend's own cause shows stopped its rail (row PF4948, t2 1222qU): a wall
/// elsewhere may be cut under as asked, whatever failed here.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Stopped {
    /// The rail of `edge`'s blend is off `face`.
    Off {
        /// The blended edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// A rail leaves its face across this edge.
    Across(EdgeId),
}

impl Stopped {
    /// Whether the edge `foot` of `face` may be what stopped the rail of `blended` on it.
    fn at(self, blended: EdgeId, face: FaceId, foot: EdgeId) -> bool {
        match self {
            Self::Off { edge, face: f } => edge == blended && f == face,
            Self::Across(e) => e == foot,
        }
    }
}

/// The fits of one edge's blend on its faces ([`largest_size_on_its_faces`]).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct OnFaces {
    /// The fit; `None` where no boundary point bounds it.
    pub(crate) fit: Option<Sized>,
    /// The same with the feet of the walls that stopped the refused rail ([`Stopped`]) read as
    /// bounds too.
    pub(crate) walled: Option<Sized>,
}

/// The bounds one search of [`largest_size_on_its_faces`] finds.
struct Bounds {
    /// The least size shown to bound, and where.
    found: Option<(f64, FitSite)>,
    /// The least size at a boundary point not shown to bound or not (row PF5557).
    unresolved: f64,
    /// Each face's least size, and whether the face is used up at it ([`strip_used_up`]).
    faces_at: Vec<(f64, bool)>,
}

impl Default for Bounds {
    fn default() -> Self {
        Self {
            found: None,
            unresolved: f64::INFINITY,
            faces_at: Vec::new(),
        }
    }
}

impl Bounds {
    /// An edge's least size, where, and the least it leaves unresolved.
    fn point(&mut self, least: f64, site: FitSite, unresolved: f64) {
        self.unresolved = self.unresolved.min(unresolved);
        if least.is_finite() && self.found.is_none_or(|(f, _)| least < f) {
            self.found = Some((least, site));
        }
    }

    /// A face's edges sized, and whether it is used up at the least.
    fn face(&mut self, sized: &[(EdgeId, f64)], used_up: impl Fn(&[(EdgeId, f64)]) -> bool) {
        let least = sized.iter().map(|(_, l)| *l).fold(f64::INFINITY, f64::min);
        if least.is_finite() {
            self.faces_at.push((least, used_up(sized)));
        }
    }

    /// The fit, `accuracy` the edge's. An unresolved point below the least bound shown could be
    /// the bound: the size is withheld (row PF5557).
    fn sized(self, accuracy: f64) -> Option<Sized> {
        match self.found {
            Some((least, _)) if self.unresolved < least => Some(Sized::Withheld(self.unresolved)),
            None if self.unresolved.is_finite() => Some(Sized::Withheld(self.unresolved)),
            Some((least, site)) => {
                // used up where every face bounding at the least (within the edge's accuracy) is
                // used up there: one face reached at a point is enough to leave the bound open
                let used_up = self
                    .faces_at
                    .iter()
                    .filter(|(at, _)| *at <= least + accuracy)
                    .all(|(_, used_up)| *used_up);
                let bound = if used_up { Bound::UsedUp } else { Bound::Open };
                Some(Sized::Fit(least, site, bound))
            }
            None => None,
        }
    }
}

/// A fit on a blend's faces ([`largest_size_on_its_faces`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Sized {
    /// The least size shown to bound, where, and whether the bound itself builds.
    Fit(f64, FitSite, Bound),
    /// A boundary point not shown to bound or not (its ball not shown to touch, or the
    /// blend's section there not found) lies below every bound shown: the size is not named.
    /// The least such point's size: no bound lies below it.
    Withheld(f64),
}

/// The unit direction of `e` where its curve is an exact line ([`Curve::Line`]; a NURBS
/// within a tolerance of one is not taken: row PF6138, t2 1221zzMO).
fn exact_line(e: scx_brep::Edge<'_>) -> Option<Vec3> {
    match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } => {
            let d = l.direction();
            let n = d.length();
            (n > 0.0 && n.is_finite()).then(|| d / n)
        }
        _ => None,
    }
}

/// Whether the far edge of a strip is the blended edge moved by one exact translation: its two
/// ends `sides` (each side edge's (blended end, far end), [`strip_used_up`]) differ from the
/// blended edge's by the same vector, exactly, each coordinate compared as the exact sums
/// `p1 + n2` and `p2 + n1` ([`scx_num::eft::two_sum`]: the rounded sum and its error agree
/// exactly when the exact sums do). That is positive evidence the strip keeps one width from end
/// to end. A width found equal only to a rounding bound is not: a drift under the bound reads as
/// none (t2 1221zzNU: 2e-8 over 25,000,000 mm and 1e-6 over 1,000,000,000 mm under a bound of
/// `gamma(16)` of the length named a size that was then refused past the end face), and a
/// direction agreeing to its rounding still drifts in place over a long edge (t2 1221zzNE). A
/// strip whose ends do not show it (one rotated off the axes by a rounded angle, say) stays
/// open.
fn translated(sides: [(Point3, Point3); 2]) -> bool {
    let [(n1, p1), (n2, p2)] = sides;
    let same = |a: f64, b: f64, c: f64, d: f64| {
        let (s, e) = scx_num::eft::two_sum(a, b);
        let (t, f) = scx_num::eft::two_sum(c, d);
        s.is_finite() && s == t && e == f
    };
    same(p1.x, n2.x, p2.x, n1.x) && same(p1.y, n2.y, p2.y, n1.y) && same(p1.z, n2.z, p2.z, n1.z)
}

/// Whether face `f` of a blend of `blended` (an exact line of unit direction `d`, the ball
/// between two planes: [`largest_size_on_its_faces`]) is used up at its bound: a strip whose
/// one loop is the blended edge, one far edge (`sized`: the only edge sized on it) and two side
/// edges, each joining an end of the blended edge to an end of the far edge, the far edge an
/// exact line parallel to `d` to the rounding of their stored directions (the sine between them
/// no more than [`scx_num::math::EFF_ZERO`]). The rail at the bound then lies on
/// the far edge from one side edge to the other: the face goes whole, its far edge, both its
/// joins and both its ends with it. Anything else (a far boundary of several edges meeting at
/// a vertex, a far edge drifting within the zone, a hole) is not shown used up: open (t2
/// 1221zzMO: a ridge 9e-6 off parallel built a coincident edge at the bound). Its ends must
/// show the far edge the blended edge exactly translated ([`translated`]), its width the same
/// at both ends.
fn strip_used_up(
    f: scx_brep::Face<'_>,
    blended: scx_brep::Edge<'_>,
    sized: &[(EdgeId, f64)],
    d: Vec3,
) -> bool {
    let [(far_id, least)] = sized else {
        return false;
    };
    if !least.is_finite() || f.loops().len() != 1 {
        return false;
    }
    let mut edges: Vec<scx_brep::Edge<'_>> = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        if !edges.iter().any(|x| x.id() == e.id()) {
            edges.push(e);
        }
    }
    let Some(far) = edges.iter().copied().find(|e| e.id() == *far_id) else {
        return false;
    };
    if edges.len() != 4 || !edges.iter().any(|e| e.id() == blended.id()) {
        return false;
    }
    let parallel = exact_line(far).is_some_and(|u| u.cross(d).length() <= scx_num::math::EFF_ZERO);
    let ends = |e: scx_brep::Edge<'_>| [e.start().id(), e.end().id()];
    let (near, away) = (ends(blended), ends(far));
    if !parallel {
        return false;
    }
    // each side edge as (its end on the blended edge, its end on the far edge)
    let mut sides: Vec<(scx_brep::Vertex<'_>, scx_brep::Vertex<'_>)> = Vec::new();
    for e in edges
        .iter()
        .filter(|e| e.id() != blended.id() && e.id() != far.id())
    {
        let (a, b) = (e.start(), e.end());
        if near.contains(&a.id()) && away.contains(&b.id()) {
            sides.push((a, b));
        } else if near.contains(&b.id()) && away.contains(&a.id()) {
            sides.push((b, a));
        } else {
            return false;
        }
    }
    let [(n1, p1), (n2, p2)] = sides.as_slice() else {
        return false;
    };
    n1.id() != n2.id()
        && p1.id() != p2.id()
        && translated([(n1.point(), p1.point()), (n2.point(), p2.point())])
}

/// Whether a blend at its bound on its faces ([`Sized::Fit`]) still has every face it rolls on
/// (row `PF6138`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Bound {
    /// At the bound a rail reaches its face's boundary at a point and leaves a piece of the face
    /// pinched there: the bound is open, and the size named is a margin under it (the pin's fit
    /// margin, [`crate::plan::FIT_MARGIN`]).
    Open,
    /// At the bound every rail that reaches its face's boundary runs along the whole of it: the
    /// face, a strip whose one far edge is the rail's line ([`strip_used_up`]), is used up
    /// exactly and the blend at the bound is the one just under it with that face gone, so
    /// the bound is named itself.
    UsedUp,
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
/// no point has such a ball, or where a ball read is not shown to touch ([`Touch::shown`],
/// row PF5557: its radius known only from below, it could be the largest).
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // each read
pub(crate) fn largest_reaching_face(
    feet: Feet<'_, '_>,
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
    let mut unknown = false;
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
        // the largest radius is the least of its negative; no ball is no bound. A ball not
        // shown to touch (or none read) is a radius known only from below: any could be the
        // largest, so none is named (row PF5557)
        let mut less_size = |s: f64, budget: &mut Budget| -> Result<f64, InsertError> {
            Ok(
                match ball_through(feet, ball, rail, at(s), max, [1.0, 1.0], budget, stop)? {
                    Some(Touch::Ball(t)) => -t.rho,
                    Some(Touch::Unresolved(_) | Touch::Lost(_)) => {
                        unknown = true;
                        f64::INFINITY
                    }
                    None => f64::INFINITY,
                },
            )
        };
        let (least, s) = least_along(&mut less_size, budget)?;
        let rho = -least;
        if rho.is_finite() && rho > 0.0 && found.is_none_or(|(r, _)| rho > r) {
            let site = FitSite {
                face,
                at: Some(at(s)),
                from: None,
            };
            found = Some((rho, site));
        }
    }
    // withheld: no size named where a ball not shown to touch could be the largest
    Ok(if unknown { None } else { found })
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
/// the blends' own, as for a rail alone. `None`, no estimate, for two links on the same two
/// faces (row PF7410; the pin sizes them), nor for two balls on opposite sides of the shared
/// face (row PF7374: a concave edge's round and a convex one's): no ball is both, and the first
/// round goes past the other, whose rail rolls on over it. `None` too where a ball read is not shown to touch
/// ([`Touch::shown`], row PF5557).
///
/// # Errors
///
/// A stop or a spent budget.
#[allow(clippy::too_many_arguments)] // each read
pub(crate) fn corner_leaves_face(
    feet: Feet<'_, '_>,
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
    // two links on the same two faces: no size is estimated (row PF7410). Where a seam parts
    // them the two radii are equal at every point, and a change of sign between them is
    // rounding, not a corner leaving the face. The faces being the same does not prove that
    // one round runs smoothly on past the vertex (their intersection can be singular there);
    // it only withholds the estimate
    if a.ball.faces.iter().all(|f| b.ball.faces.contains(f)) {
        return Ok(None);
    }
    // one in the material and one outside it at the face they share: equal radii through one
    // point of its boundary are two balls, not the corner's one
    if a.ball.sides.get(ra) != b.ball.sides.get(rb) {
        return Ok(None);
    }
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let max = 2.0 * radius;
    let blended = [a.edge, b.edge];
    let mut found: Option<(f64, Point3)> = None;
    let mut unknown = false;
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
        // the two balls through the boundary point at s: their radii's difference and mean. A
        // ball not shown to touch (or none read) could move a change of sign or hide one: the
        // corner names no size (row PF5557)
        let mut gap = |s: f64, budget: &mut Budget| -> Result<Option<(f64, f64)>, InsertError> {
            let q = at(s);
            let mut shown = |t: Option<Touch>| match t {
                Some(Touch::Ball(t)) => Some(t),
                Some(Touch::Unresolved(_) | Touch::Lost(_)) => {
                    unknown = true;
                    None
                }
                None => None,
            };
            let x = shown(ball_through(
                feet,
                &a.ball,
                ra,
                q,
                max,
                [1.0, 1.0],
                budget,
                stop,
            )?);
            let y = shown(ball_through(
                feet,
                &b.ball,
                rb,
                q,
                max,
                [1.0, 1.0],
                budget,
                stop,
            )?);
            Ok(x.zip(y)
                .map(|(x, y)| (x.rho - y.rho, 0.5 * (x.rho + y.rho))))
        };
        if let Some((rho, s)) = least_meeting(|s| gap(s, budget))?
            && found.is_none_or(|(r, _)| rho < r)
        {
            found = Some((rho, at(s)));
        }
    }
    if unknown {
        return Ok(None);
    }
    Ok(found.map(|(rho, q)| {
        (
            rho,
            FitSite {
                face,
                at: Some(q),
                from: None,
            },
        )
    }))
}

/// The least mean radius at which the two balls of [`corner_leaves_face`] are one along one
/// boundary edge, and where (its parameter over `[0, 1]`): `gap(s)` reads the two radii's
/// difference and mean at `s`, at [`STEPS`] stations; a station where the difference is zero
/// is a meeting itself, and each change of sign between two others is bisected
/// [`BISECTIONS`] times. `None` where no station's difference is zero or changes sign; a
/// bracket whose bisection meets a point that does not read is no meeting, as a station that
/// does not read brackets nothing.
fn least_meeting(
    mut gap: impl FnMut(f64) -> Result<Option<(f64, f64)>, InsertError>,
) -> Result<Option<(f64, f64)>, InsertError> {
    let mut found: Option<(f64, f64)> = None;
    let mut keep = |rho: f64, s: f64| {
        if found.is_none_or(|(r, _)| rho < r) {
            found = Some((rho, s));
        }
    };
    let mut previous: Option<(f64, f64)> = None;
    for j in 0..=STEPS {
        #[allow(clippy::cast_precision_loss)] // j <= STEPS, exact
        let s = j as f64 / STEPS as f64;
        let here = gap(s)?;
        // row PF5608 (as PF5563's `led_arc`): a station where the two balls are one is the
        // meeting, a bracket of no width, and others bracket by their signs alone. Read by
        // `signum` (`0.0`'s is `+`, `-0.0`'s `-`) the interval starting at a zero was
        // bracketed too, and where the next station has the zero's sign its bisection ran to
        // that station, where the two balls are not one, and kept its mean (the pin's
        // `corner_leaves_face` alike, docs/12 `fit-corner-zero-station-bracket`)
        if let Some((d, mean)) = here
            && d == 0.0
        {
            keep(mean, s);
        } else if let (Some((s0, d0)), Some((d1, _))) = (previous, here)
            && d0 != 0.0
            && (d0 < 0.0) != (d1 < 0.0)
        {
            // bisect the change of sign: there the two balls are one
            let (mut lo, mut hi, mut dlo) = (s0, s, d0);
            let mut rho = None;
            for _ in 0..BISECTIONS {
                let mid = 0.5 * (lo + hi);
                // row PF5614: a midpoint that does not read breaks the bracket as a station
                // that does not read does (it brackets nothing), so no reading of it is a
                // meeting; the last midpoint read is not one (the pin's `corner_leaves_face`
                // kept it, docs/12 `fit-corner-interrupted-bisection`)
                let Some((d, mean)) = gap(mid)? else {
                    rho = None;
                    break;
                };
                rho = Some((mean, mid));
                if d == 0.0 {
                    break;
                }
                if (d < 0.0) == (dlo < 0.0) {
                    lo = mid;
                    dlo = d;
                } else {
                    hi = mid;
                }
            }
            if let Some((rho, s)) = rho {
                keep(rho, s);
            }
        }
        previous = here.map(|(d, _)| (s, d));
    }
    Ok(found)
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

/// Whether `e` is a straight concave edge between two planes: a wall standing on the face a
/// chamfer of size `own` runs over, which is cut under where the rail passes it.
fn cut_under(
    body: &Brep,
    e: scx_brep::Edge<'_>,
    own: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    use crate::PlanError;
    use crate::plan::{Character, character};
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if exact_line(e).is_none() || !e.fins().all(|x| plane(x.face)) {
        return Ok(false);
    }
    match character(body, e.id(), own, budget, stop) {
        Ok(c) => Ok(c == Character::Sharp(crate::Bend::Concave)),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Err(e) if e.kind() == ErrorKind::Defect => Err(InsertError::Plan(e)),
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

/// The largest distance, up to `to`, at which both feet of an equal chamfer of edge `e` still run on
/// as the edge does (row `PF11519`), and where the first to stop stands: held `d` from the edge along
/// its face's section in the plane square to it, a foot `F(d)` moves on at the rate `1 - (F - C) . K`,
/// `K` the edge's curvature vector at `C` (`Tracer::folds`). Where that is zero it stands still, and
/// past it the foot's line folds over itself. On a plane that is the edge's radius of curvature in
/// it. The least over the edge and both faces; `None` where every foot runs on up to `to`.
///
/// Sampled as every fit's scan is ([`least_along`]): it names a size of a refusal already made.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn bend_fit(
    body: &Brep,
    e: EdgeId,
    to: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, FitSite)>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (lo, hi) = (interval.min(), interval.max());
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let mut found: Option<(f64, FitSite)> = None;
    for (k, &face) in faces.iter().enumerate() {
        let Some(f) = body.face(face) else { continue };
        let Some(beside) = faces.get(1 - k.min(1)).and_then(|&g| body.face(g)) else {
            continue;
        };
        // the face lies to the left of its loop's way ([`crate::corner::into_face`])
        let mut at = None;
        for u in f.uses() {
            crate::insert::spend(budget, stop)?;
            if u.edge().id() == e {
                at = Some(u);
                break;
            }
        }
        let Some(u) = at else {
            continue;
        };
        let left = if u.sense() == Sense::Forward {
            1.0
        } else {
            -1.0
        };
        let rests = |s: f64, budget: &mut Budget| -> Result<Option<(f64, Point3)>, InsertError> {
            let j = curve.jet::<1>(lo + s * (hi - lo), Approach::Above);
            let [d1] = j.d;
            let mut on = |surface: &Surface| match surface.invert(j.point, None, None, budget, stop)
            {
                Ok(inv) => Ok(Some(inv.foot().at)),
                Err(SurfaceError::Exhausted(x)) => Err(x.into()),
                Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
                Err(_) => Ok(None),
            };
            let (Some(start), Some(other)) = (on(f.surface())?, on(beside.surface())?) else {
                return Ok(None);
            };
            let Some(way) = d1.normalized().map(|d| d.as_vec() * left) else {
                return Ok(None);
            };
            let Some(bend) = meeting_bend([(f.surface(), start), (beside.surface(), other)], way)
            else {
                return Ok(None);
            };
            // the march's steps, and as many of the secant rule at its end
            budget.charge(2 * REST_STEPS as u64)?;
            Ok(at_rest(f.surface(), start, way, bend, to))
        };
        let (least, s) = least_along(
            &mut |s, budget| {
                crate::insert::spend(budget, stop)?;
                Ok(rests(s, budget)?.map_or(f64::INFINITY, |(d, _)| d))
            },
            budget,
        )?;
        if least.is_finite()
            && found.is_none_or(|(d, _)| least < d)
            && let Some((d, at)) = rests(s, budget)?
        {
            let at = Some(at);
            found = Some((
                d,
                FitSite {
                    face,
                    at,
                    from: None,
                },
            ));
        }
    }
    Ok(found)
}

/// The curvature vector of the curve two surfaces meet in, at the place `on` each, its unit tangent
/// `along`: across the tangent, its part on each surface's normal is that surface's normal
/// curvature. Not read from the edge's own curve, which holds its place to the tolerance and its
/// second derivative to no bound: it was 0.35 % off on row `PF11519`'s rim. `None` where a surface
/// has no curvature there or the two are tangent.
fn meeting_bend(on: [(&Surface, Point2); 2], along: Vec3) -> Option<Vec3> {
    let [a, b] = on.map(|(surface, uv)| {
        let side = [Approach::Above; 2];
        let n = surface.normal(uv, side)?.as_vec();
        Some((n, surface.normal_curvature(uv, side, along)?.along))
    });
    let ((n, k), (m, l)) = (a?, b?);
    let c = n.dot(m);
    let v = (n * (k - c * l) + m * (l - c * k)) / (1.0 - c * c);
    v.length_squared().is_finite().then_some(v)
}

/// The steps [`at_rest`] marches a foot in: at a sixteenth of a chamfer's size each, the section's
/// turn in one is small, and the fourth order's error far below the fit margin.
const REST_STEPS: usize = 16;

/// How far from the point at `start` along the section of `surface` square to the unit `way`, on its
/// left, the foot `F` first has `(F - C) . bend = 1`, and where; `None` where it has not by `to` or
/// the surface has no tangent plane on the way. The section is marched in the surface's parameters
/// by the fourth-order rule at even steps, the last one shortened by the secant rule.
fn at_rest(
    surface: &Surface,
    start: Point2,
    way: Vec3,
    bend: Vec3,
    to: f64,
) -> Option<(f64, Point3)> {
    let c = surface.point(start);
    // the parameters' rate at `uv` along the section at unit speed
    let rate = |uv: Point2| {
        let j = surface.jet::<1>(uv, [Approach::Above; 2]);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let n = su.cross(sv);
        let dir = n.cross(way).normalized()?.as_vec();
        let nn = n.length_squared();
        let r = Vec2::new(dir.cross(sv).dot(n) / nn, su.cross(dir).dot(n) / nn);
        (r.x.is_finite() && r.y.is_finite()).then_some(r)
    };
    let step = |uv: Point2, h: f64| {
        let k1 = rate(uv)?;
        let k2 = rate(uv + k1 * (0.5 * h))?;
        let k3 = rate(uv + k2 * (0.5 * h))?;
        let k4 = rate(uv + k3 * h)?;
        Some(uv + (k1 + (k2 + k3) * 2.0 + k4) * (h / 6.0))
    };
    let past = |uv: Point2| (surface.point(uv) - c).dot(bend) - 1.0;
    #[allow(clippy::cast_precision_loss)] // REST_STEPS is small
    let h = to / REST_STEPS as f64;
    let (mut uv, mut g) = (start, -1.0);
    for k in 0..REST_STEPS {
        let next = step(uv, h)?;
        let g1 = past(next);
        if g1 >= 0.0 {
            let ([mut a, mut b], [mut ga, mut gb]) = ([0.0, h], [g, g1]);
            for _ in 0..REST_STEPS {
                let m = a + (b - a) * (-ga / (gb - ga)).clamp(0.01, 0.99);
                let gm = past(step(uv, m)?);
                if gm >= 0.0 {
                    (b, gb) = (m, gm);
                } else {
                    (a, ga) = (m, gm);
                }
            }
            #[allow(clippy::cast_precision_loss)] // k < REST_STEPS
            let done = k as f64 * h;
            return Some((done + a, surface.point(step(uv, a)?)));
        }
        (uv, g) = (next, g1);
    }
    None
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

mod sampled;
#[cfg(test)]
mod tests;
