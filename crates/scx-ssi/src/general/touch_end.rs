// Written for solidcorex. Apache-2.0.
//! A candidate node where the field path or the survey leaves the intersection unresolved
//! because the two surfaces touch there, classified before the march runs (row PF1102,
//! #21215).
//!
//! The offsets of two rounds that are both tangent to one plane (a tube's round and a
//! flare's, each tangent to the side the tube and the flare share) cross along curves that
//! pass where both touch the plane's offset: the surfaces are tangent there. The field path
//! cannot resolve the square around it, the survey's critical solve cannot isolate it, and
//! the march, which steps along `n_A x n_B`, cannot step onto it. The pin marches from its
//! transverse seeds (it skips a seed whose normals lie within 5 degrees, per seed) and ends
//! the trace where it stops. Here the point is first proved a common tangency, then
//! classified by the relative second fundamental form (the difference of the two surfaces'
//! shape operators in the common tangent plane), certified by interval enclosure
//! ([`Contact`], 12-05 ruling):
//!
//! - indefinite ([`Contact::Crossing`]): two branches cross there. The march traces the
//!   branches into it from both sides and joins them at a crossing node; it never ends a
//!   branch there;
//! - definite ([`Contact::Point`]): an isolated point contact, no curve passes;
//! - anything else ([`Contact::Undecided`]): a semi-definite form has a zero eigenvalue,
//!   which no enclosure proves, so it is never decided here, and the refusal stands.
//!
//! The point is found by Newton from the feet of the unresolved square's middle on each
//! surface: the feet's difference and the unit normals' difference have no part across the
//! common normal (four equations in the four parameters; a simple root wherever the two
//! surfaces' curvatures differ there, as they do where two tangent lines cross). Alternating
//! projection does not find it: where the two surfaces stay within the coincidence of each
//! other over a wide patch, it stops wherever it starts. The proof, at the point `P`
//! between the feet found (each inside its extent):
//!
//! - the surfaces are in contact: the gap's enclosure (the feet's distance, widened by the
//!   rounding of the points, the march's own allowance of `1024 eps` of their size) lies
//!   within the resolution (12-05 ruling: #21215's gaps of 4e-10 at a resolution of 1e-5
//!   are contact). An enclosure above the resolution is no contact and one straddling it is
//!   not decided: either way no touch is made, and the caller's refusal stands, as on main;
//! - the node's reach `r` covers the whole square: `P`'s distance from the square's middle
//!   plus the square's size, at least the resolution (the tangency need not lie inside the
//!   square: where the surfaces part only quadratically about it, the field path leaves a
//!   square anywhere in the patch within the coincidence of both), and at most the reach of
//!   a touch, the square root of the resolution times the points' size (the march's own
//!   bound beside a node);
//! - the normals at the feet are parallel to within the resolution over `r`:
//!   `|n_A x n_B| r` plus the rounding of the cross product is within the resolution, so
//!   the two tangent planes part by no more than it anywhere within the reach.
//!
//! The node's distance to the intersection is then `r`.

use scx_algo::krawczyk::{Invert, krawczyk_region, solve4};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::SurfaceError;

use crate::error::SsiError;

use super::cover::{Chart, chart_box};
use super::loops::Judged;
use super::march::{FIT, PIN_ON_CURVE, THETA_MAX};
use super::sampled::{Turn, turn};

mod corner;
mod parting;
mod sides;
mod strip;

pub(crate) use corner::{Arm, Clear, Corner, Hairpin};
pub(crate) use parting::{both_part, parting};
pub(crate) use strip::Strip;

/// The most Newton steps the finder takes: it stops earlier once a step moves the feet no
/// less than the one before (it has reached the rounding).
const STEPS: usize = 8;

/// The pin's `BOUNDED_CURVE_TOL_DIVISOR`: a curve may turn on a radius down to its size over this.
const PIN_BEND: f64 = 1e4;

/// How a curve of a crossing goes by a contact the surfaces do not quite touch at ([`bend`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Bend {
    /// How far off it passes.
    pub(crate) off: f64,
    /// The radius it turns on there.
    pub(crate) radius: f64,
}

/// The radius, in coincidences, under which a neck is a corner to the resolution ([`Bend::is_corner`]).
///
/// On a bend of radius `r` a step of the march is `h = THETA_MAX r` long, for it turns the tangent by
/// [`THETA_MAX`]. The trace may lie [`FIT`] of a coincidence off the curve on either side ([`FIT`] is the
/// room a step's span is sized for), so a step's own direction is known to `2 FIT tol / h` only. Where that
/// is more than the step turns, the trace does not say how the branch bends, nor which way it goes on:
/// `2 FIT tol / (THETA_MAX r) > THETA_MAX`, so `r < 2 FIT / THETA_MAX^2` coincidences, 69 of them.
///
/// That is derived for the shape of the branches alone. On such necks the survey's solves may also end
/// undecided at the resolution, and the touch, kept as an end, answers for the squares by it: for those
/// the bound is only measured to be enough (docs/research/88, row PF9974).
const CORNER: f64 = 2.0 * FIT / (THETA_MAX * THETA_MAX);

impl Bend {
    /// Whether the march cannot tell the bend at the coincidence `tol` ([`CORNER`]): the two curves of
    /// the neck are then read as meeting at the point.
    pub(crate) fn is_corner(self, tol: f64) -> bool {
        self.radius < CORNER * tol
    }
}

/// What the height between two walls at a point is known to, `scale` the point's largest coordinate: a
/// touch's gap is proved past this much only.
#[must_use]
pub fn height_rounding(scale: f64) -> f64 {
    1024.0 * f64::EPSILON * scale
}

/// Whether two surfaces that stand `height` apart over a point where they are parallel, the first over
/// the second along the normal, go by each other there on a bend that is a corner at `tol`
/// (row `PF9974`): the tracer then ends their curves in one node, and a caller that knows of crossings
/// beside it reads them as that node. `form` is the first surface's second fundamental form less the
/// second's (`xx`, `xy`, `yy` in the tangent plane), indefinite.
pub fn neck_is_corner(height: f64, form: [f64; 3], tol: f64) -> bool {
    bend(height, form.map(Ivl::from)).is_corner(tol)
}

/// A proved common tangency of the two surfaces, a crossing node the march's branches
/// arrive at.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct TouchEnd {
    /// The point, between the feet on the two surfaces.
    pub(crate) point: Point3,
    /// The feet's parameters on each surface, in the march's order.
    pub(crate) uv: [Point2; 2],
    /// The node's distance to the intersection: its reach.
    pub(crate) err: f64,
    /// Its accuracy: how far from it the curve may pass, at least `err`. More only at a stated
    /// node ([`stated_node`]), whose nets' gap turns the curve aside; it bounds the spans that
    /// end there and is no reach: what the end owns, and where a walk has arrived, is `err`.
    pub(crate) by: f64,
    /// Within this distance of `point` the two surfaces are proved within the resolution of each
    /// other ([`passes`]): a crossing of an extent's side there is where the curve passes this
    /// end, and a span from it to the end lies on both. Its rim crosses the surfaces' curves four
    /// times, once by each arm ([`four_ways`]). Only at a stated node, 0 elsewhere.
    pub(crate) held: f64,
    /// The uv boxes that hold every point over that disc ([`chart_box`]), where no side of the
    /// extents crosses it but those the end stands on, and every end the curves have on these is
    /// counted: a square of the survey over them may be left to the end ([`Self::takes`]).
    pub(crate) chart: Option<[Extent2d; 2]>,
    /// The uv boxes of the two sheets the end is proved on: they hold every point of those within
    /// `held` and within the end's reach ([`super::march::NEAR`]) of it, whatever sides cross there,
    /// with room for a curve's own error, and none of another sheet that near: each is a chart
    /// ([`Chart::over`]). Only at a stated node, `None` elsewhere.
    pub(crate) sheets: Option<[Extent2d; 2]>,
    /// That count ([`sides::ends`]), 0 where there is no chart.
    pub(crate) crossed: usize,
    /// Whether a square was: the march then finds each of the end's arms, or refuses
    /// ([`SsiError::NodeArms`]).
    pub(crate) owes: bool,
    /// How a curve of the crossing goes by the point; `None` where the gap there is within the
    /// rounding of the points (the curves meet at it) and at a corner pair of both nets.
    pub(crate) bend: Option<Bend>,
    /// The one line the curves leave along, into the extents, at a [`parting`]; `None` elsewhere.
    pub(crate) along: Option<Vec3>,
}

impl TouchEnd {
    /// Whether a curve of the crossing goes by the point, over the extents `e` of `s`, and so no
    /// branch ends there: it passes further off than the pin's widest on-curve reach at the
    /// coincidence `tol` (the march's test of a survey node, `Owed::NodeNotCrossing`), and its bend
    /// there is one a curve may have. The pin refuses a curve that turns on a radius under a
    /// ten-thousandth of its size (`bounded_radius_tol`); the curve lies on both patches, so its size is
    /// read as the smaller one's. A tighter bend is a corner, and the branches end at the point.
    pub(crate) fn is_passed_by(&self, s: [&Surface; 2], e: [&Extent2d; 2], tol: f64) -> bool {
        self.bend.is_some_and(|by| {
            by.off > PIN_ON_CURVE * tol && {
                let [x, y] = [(s[0], e[0]), (s[1], e[1])]
                    .map(|(s, e)| s.box_over(*e).map(|b| b.size().length()));
                x.zip(y)
                    .is_some_and(|(x, y)| by.radius > x.min(y) / PIN_BEND)
            }
        })
    }

    /// Whether two crossings the caller has proved stand by the point, so that no branch ends there
    /// whatever its bend (row `PF9974`): the curves pass it off the coincidence `tol`, and two of the
    /// places `met`, each on both surfaces, are within the touch's own reach (or twice as far as the
    /// curves pass) and more than `tol` apart. Joined at the point, the branches would lose both. Not so
    /// at a corner ([`Bend::is_corner`]), unless the caller has decided that they part there (the flag
    /// beside each place, [`super::RimCrossing`]).
    pub(crate) fn is_between(&self, met: &[(Point3, bool)], tol: f64) -> bool {
        self.bend.is_some_and(|by| {
            let reach = self.err.max(2.0 * by.off);
            let corner = by.is_corner(tol);
            let by_it: Vec<Point3> = met
                .iter()
                .filter(|(p, parted)| (*parted || !corner) && (*p - self.point).length() <= reach)
                .map(|(p, _)| *p)
                .collect();
            by.off > tol
                && by_it
                    .iter()
                    .enumerate()
                    .any(|(i, p)| by_it.iter().skip(i + 1).any(|q| (*q - *p).length() > tol))
        })
    }

    /// The same end for the surfaces the other way round.
    pub(crate) const fn swapped(self) -> Self {
        Self {
            uv: [self.uv[1], self.uv[0]],
            chart: match self.chart {
                Some([a, b]) => Some([b, a]),
                None => None,
            },
            sheets: match self.sheets {
                Some([a, b]) => Some([b, a]),
                None => None,
            },
            ..self
        }
    }

    /// Whether `p`, the point of both surfaces at `uv`, is as near this end as what is the end's own
    /// and yet none of it: on another sheet than the end is proved on. A curve through it there is
    /// none of the end's, so no nearness to the end answers for it. Never so of an end the caller
    /// did not state, which has no sheets proved.
    pub(crate) fn is_beside(&self, surfaces: [&Surface; 2], uv: [Point2; 2], p: Point3) -> bool {
        (p - self.point).length() <= self.reach() && !self.is_over(surfaces, uv)
    }

    /// Whether `p`, the point of both surfaces at `uv`, lies in this end's proved disc on the sheets
    /// the disc is proved on.
    pub(crate) fn holds(&self, surfaces: [&Surface; 2], uv: [Point2; 2], p: Point3) -> bool {
        (p - self.point).length() <= self.held
            && (self.chart.as_ref()).is_some_and(|c| in_charts(surfaces, c, uv))
    }

    /// Whether the pieces over `uv` meet none of the sheets a stated end is proved on, on one surface or
    /// the other, whole periods allowed: no point of theirs is the end's, however near it stands.
    pub(crate) fn is_off(&self, [a, b]: [&Surface; 2], [ua, ub]: [Extent2d; 2]) -> bool {
        let apart = |s: &Surface, sheet: &Extent2d, piece: &Extent2d| {
            let by = nearest(s, sheet, piece.mid()) - piece.mid();
            let (lo, hi) = (piece.min() + by, piece.max() + by);
            hi.x < sheet.x_min()
                || lo.x > sheet.x_max()
                || hi.y < sheet.y_min()
                || lo.y > sheet.y_max()
        };
        (self.sheets.as_ref()).is_some_and(|[sa, sb]| apart(a, sa, &ua) || apart(b, sb, &ub))
    }

    /// How near the end a point is the end's own, on its sheets.
    pub(crate) fn reach(&self) -> f64 {
        self.held.max(super::march::NEAR * self.err)
    }

    /// Whether a point at `uv` lies over the sheets the end is proved on; so it is taken to at an end
    /// the caller did not state.
    pub(crate) fn is_over(&self, surfaces: [&Surface; 2], uv: [Point2; 2]) -> bool {
        (self.sheets.as_ref()).is_none_or(|sheets| in_charts(surfaces, sheets, uv))
    }

    /// Whether this end answers for the undecided square of middle `at` and size `size` in the pair
    /// of pieces over `uv`, in the boxes `space`: only where the whole pair lies over the end's
    /// proved disc, on the sheets the disc is proved on. A pair that holds more is halved first, and
    /// what of it lies outside the disc is searched as any other.
    ///
    /// A curve over the disc is no loop, since the relative form keeps a direction of either sign
    /// there ([`passes`]): both its ends are on the disc's rim or on the sides the end stands on. The
    /// rim's four are the arms'; those on the sides are counted ([`Self::crossed`]), as a side may cut a
    /// piece out of a curve with both its ends there. The march answers for each arm that leads into
    /// the extents and for each of that count ([`Self::owes`]), so for every curve over the disc.
    pub(crate) fn takes(
        &self,
        [a, b]: [&Surface; 2],
        [ua, ub]: [Extent2d; 2],
        space: [Extent3d; 2],
        at: Point3,
        size: f64,
    ) -> Judged {
        let Some([ca, cb]) = self.chart else {
            return Judged::Refused;
        };
        if (self.point - at).length() + size > self.held {
            return Judged::Refused;
        }
        // the piece's corners, whole periods on where a seam lies between it and the end
        let over = |s: &Surface, chart: &Extent2d, piece: &Extent2d| {
            in_extent(s, chart, piece.min())
                .is_some_and(|p| chart.contains_point(p + (piece.max() - piece.min()), 0.0))
        };
        let near = |x: &Extent3d| x.max_distance_to_point(self.point) <= self.held;
        if over(a, &ca, &ua) && over(b, &cb, &ub) && space.iter().all(near) {
            Judged::Node
        } else {
            Judged::Halve
        }
    }
}

/// Whether no stated end of `ends` tells the points `p` and `q`, each with its parameters, apart: one
/// beside it on another sheet ([`TouchEnd::is_beside`]) and the other not.
pub(crate) fn on_one_sheet(
    surfaces: [&Surface; 2],
    ends: &[TouchEnd],
    (p, up): (Point3, [Point2; 2]),
    (q, uq): (Point3, [Point2; 2]),
) -> bool {
    (ends.iter()).all(|t| t.is_beside(surfaces, up, p) == t.is_beside(surfaces, uq, q))
}

/// Whether the point at `uv` lies in both of `charts`, on each surface as it is or whole periods on.
fn in_charts([a, b]: [&Surface; 2], [ca, cb]: &[Extent2d; 2], [ua, ub]: [Point2; 2]) -> bool {
    in_extent(a, ca, ua).is_some() && in_extent(b, cb, ub).is_some()
}

/// The refusal `e` of a pair whose stated ends `ends` still owe their arms: [`SsiError::NodeArms`] at the
/// first of them, so that an answer read in the pair's place is held to them ([`super::by_arms`]),
/// whatever it was that kept the march from finding them. The budget and the stop stay what they are.
pub(super) fn owing<'t>(e: SsiError, ends: impl IntoIterator<Item = &'t TouchEnd>) -> SsiError {
    match (e, ends.into_iter().next()) {
        (SsiError::Budget(_) | SsiError::Stopped | SsiError::NodeArms { .. }, _) | (_, None) => e,
        (_, Some(t)) => SsiError::NodeArms { at: t.point },
    }
}

/// A crossing of the rim of a stated end's disc by a curve found, from the end.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct AtRim {
    /// A point by it.
    out: Vec3,
    /// How far from that the crossing is at most.
    near: f64,
    /// The curve's parameter about it.
    pub(crate) t: f64,
}

impl AtRim {
    /// The crossing on a piece of a curve whose control points, from the end, are `points`: in their
    /// hull, so in any ball that holds them all. Its parameter is the caller's to say.
    pub(crate) fn within(points: &[[Ivl; 3]]) -> Option<Self> {
        let (first, last) = (points.first()?, points.last()?);
        let mid = |p: &[Ivl; 3]| Vec3::from(p.map(Ivl::mid));
        let out = (mid(first) + mid(last)) * 0.5;
        let near = (points.iter())
            .map(|[x, y, z]| {
                let d = [(*x, out.x), (*y, out.y), (*z, out.z)]
                    .map(|(x, o)| (x - Ivl::from(o)).square());
                (d[0] + d[1] + d[2]).sqrt().hi
            })
            .fold(0.0, f64::max);
        Some(Self { out, near, t: 0.0 })
    }

    /// The same crossing, about the curve's parameter `t`.
    pub(crate) const fn at(self, t: f64) -> Self {
        Self { t, ..self }
    }

    /// The direction of `dirs` nearest the crossing, wherever within its reach it is; `None` where a
    /// line halfway between two of them comes that near: whose it is is then not decided.
    pub(crate) fn arm(&self, dirs: &[Vec3; 4]) -> Option<Vec3> {
        let first = (dirs.iter()).max_by(|x, y| x.dot(self.out).total_cmp(&y.dot(self.out)))?;
        let nearer = |w: &Vec3| {
            let by = *first - *w;
            w == first || by.dot(self.out) > by.length() * self.near
        };
        dirs.iter().all(nearer).then_some(*first)
    }
}

/// The common tangency at the unresolved square of middle `at` and size `size`, and how the
/// surfaces meet there, at resolution `res` (module docs); `None` where no contact is proved.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`] from the feet's inversions: the answer
/// never depends on the budget, so they are passed up, not read as "no contact".
pub(crate) fn touch_end(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(TouchEnd, Contact)>, SsiError> {
    touch_past([a, b], [ae, be], at, size, res, Past::Slack, budget, stop)
}

/// How far past an extent's side a tangency is still read on it ([`on_extent`]).
#[derive(Clone, Copy, Debug)]
enum Past {
    /// The slack every side is read with ([`super::field::slack`]): one for both parameters, by the
    /// surface's greatest partial over the whole extent, so far less than the resolution along the
    /// parameter that stretches less. For a touch of the survey's, whose node covers its whole
    /// undecided square: read on the side a resolution past it, such a node takes the place of a
    /// trace that needs none, and an edge ends with the square's size for its accuracy (row
    /// PF7109: 1.4e-2 for the round of 8 on a cone's rim that a flat touches).
    Slack,
    /// The resolution, along each parameter by itself: for a node the caller states, whose reach is
    /// no more than that.
    Resolution,
}

/// [`touch_end`], a tangency past a side read on it as `past` has it.
#[allow(clippy::too_many_arguments)]
fn touch_past(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
    past: Past,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(TouchEnd, Contact)>, SsiError> {
    if !(size.is_finite() && res > 0.0) {
        return Ok(None);
    }
    // A touch on a crease corner of both nets is that corner pair, decided from the knots
    // before any Newton step (row PF2542, [`corner`]).
    // perf: a scan of both nets' crease knots per call (501 calls over the scx-ssi,
    // scx-boolean and scx-offset suites, 3 corner pairs), counted, not timed.
    if let Some(c) = corner::corner_pair([a, b], [ae, be], at, size, res)
        && let Some(t) = corner_at([a, b], at, size, res, c)
    {
        return Ok(Some(t));
    }
    let Some(feet) = feet([a, b], [ae, be], at, budget, stop)? else {
        return Ok(None);
    };
    let found = contact_at([a, b], [ae, be], at, size, res, past, feet);
    // A touch whose reach holds a crease corner pair of both nets is that corner, proved at
    // the corner itself as above (row PF2568): which square of the survey meets it first
    // does not change the end.
    // perf: a scan of both nets' crease knots per touch found from the feet.
    if let Some((t, _)) = &found
        && let Some(c) = corner::corner_pair([a, b], [ae, be], t.point, t.err, res)
        && let Some(k) = Corner::new([a, b], c)
        && let Some(end) = corner_at([a, b], k.point, res, res, c)
    {
        return Ok(Some(end));
    }
    Ok(found)
}

/// The feet of `at` on the two surfaces; `None` where one has none.
fn feet(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, SsiError> {
    let mut foot = |s: &Surface, e: &Extent2d| match s.invert(at, None, Some(e), budget, stop) {
        Ok(f) => Ok(Some(f.into_foot().at)),
        Err(SurfaceError::Exhausted(x)) => Err(SsiError::Budget(x)),
        Err(SurfaceError::Stopped) => Err(SsiError::Stopped),
        // No foot: no contact is proved there (a decided answer, not the budget's).
        Err(_) => Ok(None),
    };
    let (Some(fa), Some(fb)) = (foot(a, ae)?, foot(b, be)?) else {
        return Ok(None);
    };
    Ok(Some([fa, fb]))
}

/// The crossing node a caller states at `at` ([`super::RimCrossing::Node`]), as the march's end:
/// the crossing [`touch_end`] proves from there, where it is within `res` of `at`; else `at`
/// itself, where it is on both surfaces within `res`. Either only where it is proved one contact
/// with the tangency at that resolution, all the way to where the curve passes, which is the
/// end's accuracy ([`passes`]).
/// `None` where that is not proved.
///
/// The tangency of two nets is not where that of the surfaces they were fitted to is: normals
/// off by `t` move it by `t` over the curvature by which the two part (row PF7109: 1.9e-5 for
/// nets 4e-7 off a round of radius 0.25 and a torus). The branches then end at the point stated,
/// which the caller's edges share.
pub(crate) fn stated_node(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    at: Point3,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TouchEnd>, SsiError> {
    stated_in(s, e, at, res, &[], &[1.0], false, budget, stop)
}

/// How many times the least disc ([`passes_by`]) the disc of a touch two curves cross through is
/// asked for, the widest first ([`stated_touch`]).
const ROOM: [f64; 3] = [4.0, 2.0, 1.0];

/// [`stated_node`] for a touch the caller tells of ([`super::RimCrossing::Touch`]), where two curves
/// cross and each is to run on along its own line, in a wider disc where one is proved.
///
/// The least disc's rim is a quarter past where the curves pass the end. There they are still turning
/// from one arm onto the other, by up to a right angle, and may stand on the far side of a seam or
/// of a knot line from the arm they belong to: no one span leads from such a point to the end within a
/// cell of both surfaces (row PF13366: 1.8e-3 about a touch passed at 1.5e-3). At `n` times as far
/// a hyperbola is off its arm's direction by about the inverse square of `n`. The surfaces are within
/// the resolution of each other all over the disc, whichever it is. A disc is taken only where every end
/// of the curves in it is counted, where it is clear of `others`, the other points told, and where a
/// vertex at the end can hold the last span's run in its accuracy: no more than
/// [`MAX_ACCURACY_RATIO`](scx_num::consts::MAX_ACCURACY_RATIO) times the resolution.
///
/// The end is the point told, not the surfaces' own tangency within the resolution of it, as a node's
/// is: the caller's edges meet there.
// perf: the disc's proof up to three times, only at a touch told, beside which the survey ended.
pub(crate) fn stated_touch(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    at: Point3,
    res: f64,
    others: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TouchEnd>, SsiError> {
    stated_in(s, e, at, res, others, &ROOM, true, budget, stop)
}

/// [`stated_node`] in the first of the discs `room` times the least that is proved, counted and clear
/// of `others`; the last of them is taken as it is. With `to_point` the end is `at` itself wherever
/// both surfaces reach it, however near it their own tangency is.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, the point and the work"
)]
fn stated_in(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    at: Point3,
    res: f64,
    others: &[Point3],
    room: &[f64],
    to_point: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TouchEnd>, SsiError> {
    let Some((t, Contact::Crossing)) =
        touch_past(s, e, at, 0.0, res, Past::Resolution, budget, stop)?
    else {
        return Ok(None);
    };
    // The nets' own tangency within `res` is a node's end. It is a touch's only where the point told
    // is not on both surfaces: an end beside the vertex leaves a check of the corner no room (row
    // PF13766, 8e-6 at a resolution of 1e-5).
    let near = (t.point - at).length() <= res;
    let end = if near && !to_point {
        t
    } else {
        let uv = feet(s, e, at, budget, stop)?.filter(|&[ua, ub]| {
            let rounding = 1024.0 * f64::EPSILON * at.x.abs().max(at.y.abs()).max(at.z.abs());
            let off = (s[0].point(ua) - at)
                .length()
                .max((s[1].point(ub) - at).length());
            off + rounding <= res
        });
        match uv {
            Some(uv) => TouchEnd { point: at, uv, ..t },
            None if near => t,
            None => return Ok(None),
        }
    };
    // How the curves pass it is proved here, and the caller's edges end at it: no curve goes by.
    let end = TouchEnd { bend: None, ..end };
    let disc = |over: Over| {
        // The disc's own boxes, or those over the end's reach where that is wider.
        // perf: one more box a surface only there.
        let near = super::march::NEAR * end.err;
        let wide = |s: &Surface, uv: Point2| chart_box(s, uv, near, over.frame).map(|c| c.over);
        let sheets = (near > over.held)
            .then(|| Some([wide(s[0], end.uv[0])?, wide(s[1], end.uv[1])?]))
            .flatten()
            .unwrap_or_else(|| over.charts.map(|c| c.over));
        let end = TouchEnd {
            sheets: Some(sheets),
            by: end.err.max(over.by),
            held: over.held,
            ..end
        };
        let ([a, b], [ae, be], [ca, cb]) = (s, e, &over.charts);
        let alone = end.held > 0.0
            && sides_at_end(a, ae, &ca.holds, &end)
            && sides_at_end(b, be, &cb.holds, &end);
        let crossed = if alone {
            sides::ends(&over.disc, s, e, &over.charts, &end, res)
        } else {
            None
        };
        TouchEnd {
            chart: crossed.map(|_| over.charts.map(|c| c.holds)),
            crossed: crossed.unwrap_or(0),
            ..end
        }
    };
    for (i, &wide) in room.iter().enumerate() {
        let last = i + 1 == room.len();
        let Some(end) = passes(s, &t, end.point, res, wide, budget, stop)?.map(disc) else {
            continue;
        };
        budget.charge(others.len() as u64)?;
        stop.check()?;
        // the ball about the end its last span lies in, with the end's error and the span's
        let node = end.held + end.err + res;
        let fits = node <= scx_num::consts::MAX_ACCURACY_RATIO * res;
        let clear = |p: &Point3| {
            let away = (*p - end.point).length();
            away <= super::march::NEAR * end.err || away > 2.0 * end.held
        };
        if last || (end.held > 0.0 && end.chart.is_some() && fits && others.iter().all(clear)) {
            return Ok(Some(end));
        }
    }
    Ok(None)
}

/// Whether each side of the extent `e` of `s` that crosses the box `chart` passes the end `t`,
/// within the reach a side is read at ([`super::march::NEAR`]).
fn sides_at_end(s: &Surface, e: &Extent2d, chart: &Extent2d, t: &TouchEnd) -> bool {
    let foot = e.clamp_point(chart.mid());
    let near = |uv: Point2| (s.point(uv) - t.point).length() <= super::march::NEAR * t.err;
    let u = [e.x_min(), e.x_max()]
        .iter()
        .all(|&x| x <= chart.x_min() || x >= chart.x_max() || near(Point2::new(x, foot.y)));
    let v = [e.y_min(), e.y_max()]
        .iter()
        .all(|&y| y <= chart.y_min() || y >= chart.y_max() || near(Point2::new(foot.x, y)));
    u && v
}

/// What is proved of the surfaces about a stated end ([`passes`]).
struct Over {
    /// How far from the end the surfaces' curve passes at most.
    by: f64,
    /// How far about it the surfaces are proved within the resolution of each other.
    held: f64,
    /// The parameters of both over that disc.
    charts: [Chart; 2],
    /// The tangent plane's axes and its normal, which the charts are over.
    frame: [Vec3; 3],
    /// The difference of their heights over it.
    disc: sides::Disc,
}

/// How far from `at` the surfaces' curve passes at most, by the crossing tangency `t` beside it,
/// how far about `at` the surfaces are proved within `res` of each other, the uv boxes that
/// hold all of both over that disc, and the surfaces' difference there; `None` where they are not proved within `res` of each other
/// over the whole of that distance about `t`, or a term is not enclosed.
///
/// Over the common tangent plane at `t` the heights differ by `f`: `f = g` there, `g` at most the
/// gap, its gradient at most `m`, the tangent of the planes' angle, and its Hessian the relative
/// second fundamental form `H`, enclosed over everything within `d` ([`height_hessian`]). `H` has
/// a direction of either sign, `w^T H w` at least `l` in size over the enclosure, so along the one
/// against `g` it holds that `|f|` would be under `g + m x - l x^2 / 2`, and `f` changes sign by
/// `x = (m + sqrt(m^2 + 2 l g)) / l`: the curve passes there, on a hyperbola where `g` is not 0.
/// `f` is at most `g + m d + |H| d^2 / 2` over the whole disc. `b`'s foot may stand the gap aside
/// of `a`'s, which moves its height and slope by its own form over the gap.
///
/// The forms are enclosed over uv boxes proved to hold all of either surface over the disc
/// ([`chart_box`]), and the disc is none where the surfaces' curves are not proved to cross its rim
/// four times ([`four_ways`]).
///
/// Each form is enclosed over the disc in pieces ([`pieces`]) and hulled: over the whole of it at
/// once the partials' turn alone, 0.055 either way on a round of radius 0.25, widens a curvature
/// of 4 by 0.7, where the two surfaces' differ by 0.54 and the form itself moves by 1e-3.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`].
fn passes(
    s: [&Surface; 2],
    t: &TouchEnd,
    at: Point3,
    res: f64,
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Over>, SsiError> {
    let mut ended = None;
    let over = passes_by(s, t, at, res, room, &mut |work| {
        budget
            .charge(work)
            .map_err(SsiError::from)
            .and_then(|()| stop.check().map_err(SsiError::from))
            .map_err(|e| ended = Some(e))
            .ok()
    });
    ended.map_or(Ok(over), Err)
}

/// [`passes`], `go` asked for the work of each disc before it is tried, and of the pieces its forms are
/// enclosed in: `None` from it ends the search with none. The disc
/// is `room` times the least one, `None` where that is not proved.
fn passes_by(
    [a, b]: [&Surface; 2],
    t: &TouchEnd,
    at: Point3,
    res: f64,
    room: f64,
    go: &mut dyn FnMut(u64) -> Option<()>,
) -> Option<Over> {
    let (ta, tb) = (turn(a, t.uv[0])?, turn(b, t.uv[1])?);
    let e1 = Vec3::from(ta.su.normalized()?);
    let frame = [e1, ta.n.cross(e1), ta.n];
    let scale = at.x.abs().max(at.y.abs()).max(at.z.abs());
    let (one, two) = (Ivl::from(1.0), Ivl::from(2.0));
    let gap = Ivl::from((ta.p - tb.p).length()) + Ivl::from(1024.0 * f64::EPSILON * scale);
    let sin = Ivl::from(ta.n.cross(tb.n).length() + 16.0 * f64::EPSILON);
    let slope = sin / (one - sin * sin).sqrt();
    let off = Ivl::from((at - t.point).length()) + gap;
    // The boxes over the disc of `d` about the tangency, each foot up to the gap aside of it.
    let charts = |d: f64| {
        let reach = (Ivl::from(d) + gap).hi;
        Some([
            chart_box(a, t.uv[0], reach, frame)?,
            chart_box(b, t.uv[1], reach, frame)?,
        ])
    };
    // The forms over such boxes, each in `n` pieces: `a`'s, `b`'s and their difference.
    let forms = |[ca, cb]: &[Chart; 2], [na, nb]: [[u32; 2]; 2]| {
        let ha = hessian_in_pieces(a, ca.over, na, frame)?;
        let hb = hessian_in_pieces(b, cb.over, nb, frame)?;
        Some((ha, hb, [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]]))
    };
    // The least size of `w^T H w` along the principal directions of `h`, where they differ in
    // sign, and the distance by which `f` has then changed sign, `h` holding over it.
    let turned = |h: [Ivl; 3], slope: Ivl| {
        let [p, _, q] = along_its_axes(h);
        let least = p.lo.min(-q.hi);
        (least > 0.0).then(|| {
            let l = Ivl::from(least);
            let gap = gap * (one + slope);
            let by = (slope + (slope * slope + two * l * gap).sqrt()) / l;
            (least, by.hi)
        })
    };
    let most = |[m11, m12, m22]: [Ivl; 3]| {
        let [m11, m12, m22] = [m11, m12, m22].map(|m| Ivl::from(m.mag()));
        Ivl::from((m11 + m12).hi.max((m12 + m22).hi))
    };
    // Where to enclose them: a quarter past what the forms at the tangency give, a guess that
    // the enclosure there then proves or does not.
    let (ha, hb, h) = forms(&charts(off.hi)?, [[1; 2]; 2])?;
    // Over the disc of `d` about the tangency, by the form `h` and the slope `m` there: whether the
    // rim about `at` of what of it lies about `at` is crossed four times. About `at`, `off` from
    // where the terms are read; the rim's points, on the surfaces, stand over the plane's between
    // 0.98 of its size and that.
    let crossed = |d: f64, h: [Ivl; 3], slope: Ivl| {
        let held = (Ivl::from(d) - off).lo.max(0.0);
        let m = slope + most(h) * off;
        let g = gap * (one + slope) + m * off;
        four_ways(h, g, m, 0.98 * held).then_some(held)
    };
    // The most the heights differ by over it.
    let part = |d: f64, h: [Ivl; 3], slope: Ivl| {
        let wide = Ivl::from(d);
        gap * (one + slope) + slope * wide + most(h) * wide * wide / two
    };
    let tilt = slope + most(hb) * gap;
    let (least, by) = turned(h, tilt)?;
    // The least doubling of what the curve passes within that is crossed so. A point stated off the
    // tangency is on the rim of that itself: so is one between two tangencies the nets have where
    // the surfaces have one (row PF9740: 1.1e-4 to either side of it, for nets 4e-11 apart).
    // perf: up to the logarithm of the resolution's disc over it, of a test of 256 directions.
    let first = off.hi.max(1.25 * by);
    let (mut d, mut wide) = (first, first);
    while part(wide, h, tilt).hi <= res {
        go(1)?;
        if crossed(wide, h, tilt).is_some() {
            d = wide;
            break;
        }
        wide *= 2.0;
    }
    if room > 1.0 {
        go(1)?;
        d *= room;
        crossed(d, h, tilt)?;
        if part(d, h, tilt).hi > res {
            return None;
        }
    }
    // Half as wide as `pieces` makes them for a sign alone: at a disc a tenth past where the curve
    // passes, four_ways has to tell a sign of `f` from none within a tenth of `least`.
    // perf: up to `PIECES` enclosures a parameter of each surface per stated node: 20 or so of a
    // round of radius 0.25, one where a surface turns little over the disc.
    let over = charts(d)?;
    let n = [
        pieces(&ta, over[0].over, most(ha).hi, 0.5 * least),
        pieces(&tb, over[1].over, most(hb).hi, 0.5 * least),
    ];
    let of = |[u, v]: [u32; 2]| u64::from(u) * u64::from(v);
    go(of(n[0]) + of(n[1]))?;
    let (own, other, h) = forms(&over, n)?;
    let slope = slope + most(other) * gap;
    let (_, by) = turned(h, slope).filter(|(_, by)| *by <= d)?;
    let (wide, x) = (Ivl::from(d), Ivl::from(by));
    let part = part(d, h, slope);
    // from `at` to the curve's point: across the plane, and up `a` over it
    let far = off + x + most(own) * x * x / two;
    let low = (slope + most(own) * wide).hi <= 0.19;
    let held = crossed(d, h, slope).filter(|_| low).unwrap_or(0.0);
    if part.hi > res || part.hi.is_nan() {
        return None;
    }
    let disc = sides::Disc::new([a, b], t.uv, (ta.p, frame), [own, other], h)?;
    Some(Over {
        by: far.hi,
        held,
        charts: over,
        frame,
        disc,
    })
}

/// The form `h` read along the principal directions of its middle, a turn of the plane's axes: any two
/// square to each other hold, and along these its cross term is about 0.
fn along_its_axes(h: [Ivl; 3]) -> [Ivl; 3] {
    let [m11, m12, m22] = h.map(Ivl::mid);
    let angle = 0.5 * fmath::atan2(2.0 * m12, m11 - m22);
    let (c, s) = (Ivl::from(fmath::cos(angle)), Ivl::from(fmath::sin(angle)));
    let (zero, two) = (Ivl::from(0.0), Ivl::from(2.0));
    let size = c * c + s * s;
    let along = |c: Ivl, s: Ivl| (h[0] * c * c + two * h[1] * c * s + h[2] * s * s) / size;
    let across = ((h[2] - h[0]) * c * s + h[1] * (c * c - s * s)) / size;
    [along(c, s), across, along(zero - s, c)]
}

/// Whether the zeros of a function `f` over the plane cross every circle about the origin from `r`
/// to any farther one in the disc exactly four times: `f` is at most `g` at the origin, its gradient at most `m`, and
/// its Hessian in `h` over the disc. Read along `h`'s own axes ([`along_its_axes`]), where `f` is
/// farthest from 0 and an enclosure of it over a range of directions tightest.
///
/// Round the square of directions `(1, t)`, `(-t, 1)`, `(-1, -t)`, `(t, -1)`, over each short range
/// of `t` either `f` has one sign, or it only grows or only falls along the circle. Between two
/// ranges of a sign it then has one zero where the signs differ and none where they do not.
fn four_ways(h: [Ivl; 3], g: Ivl, m: Ivl, r: f64) -> bool {
    const SIDE: u32 = 64;
    if r.is_nan() || r <= 0.0 {
        return false;
    }
    let [h11, h12, h22] = along_its_axes(h);
    let sign = |x: Ivl| i32::from(x.lo > 0.0) - i32::from(x.hi < 0.0);
    let (zero, one, half, r) = (Ivl::from(0.0), Ivl::from(1.0), Ivl::from(0.5), Ivl::from(r));
    let within = |x: Ivl| Ivl {
        lo: -x.hi,
        hi: x.hi,
    };
    let knot = |k: u32| 2.0 * f64::from(k) / f64::from(SIDE) - 1.0;
    // each range's sign of `f`, and of its derivative along the circle, 0 where not proved
    let mut round = Vec::new();
    for turn in 0..4 {
        for k in 0..SIDE {
            let t = Ivl {
                lo: knot(k),
                hi: knot(k + 1),
            };
            let (x, y) = match turn {
                0 => (one, t),
                1 => (zero - t, one),
                2 => (zero - one, zero - t),
                _ => (t, zero - one),
            };
            let (xx, yy, xy) = (x.square(), y.square(), x * y);
            let size = one + t.square();
            let f = half * (h11 * xx + h22 * yy) + h12 * xy + within((g / (r * r) + m / r) * size);
            let along = (h22 - h11) * xy + h12 * (xx - yy) + within(m / r * size);
            round.push((sign(f), sign(along)));
        }
    }
    let Some(start) = round.iter().position(|(f, _)| *f != 0) else {
        return false;
    };
    round.rotate_left(start);
    let first = round.first().map_or(0, |(f, _)| *f);
    let (mut last, mut way, mut changes) = (first, 0, 0);
    for (f, along) in round.into_iter().skip(1).chain([(first, 0)]) {
        if f == 0 {
            if along == 0 || way == -along {
                return false;
            }
            way = along;
        } else {
            changes += u32::from(f != last);
            (last, way) = (f, 0);
        }
    }
    changes == 4
}

/// The most pieces along a parameter that [`pieces`] asks for: a normal that needs more turns too
/// far within the disc for the two surfaces to be told apart there at any fair cost.
const PIECES: u32 = 32;

/// How many pieces along each parameter to enclose a surface's height Hessian over `bx` in, so
/// that it is no wider than an eighth of `least` either way: over a piece its normal turns by
/// `phi` either way (as fast as at `t`, the box's middle), and the frame's two factors and the
/// second partial by as much each, so a form of size `most` widens by `3 phi most`. A guess: what
/// the pieces enclose holds whatever their number.
fn pieces(t: &Turn, bx: Extent2d, most: f64, least: f64) -> [u32; 2] {
    let along = |turn: f64, wide: f64| {
        let n = (8.0 * 3.0 * most * turn * 0.5 * wide / least).ceil();
        (1..PIECES).find(|&k| f64::from(k) >= n).unwrap_or(PIECES)
    };
    [
        along(t.nu.length(), bx.x_length()),
        along(t.nv.length(), bx.y_length()),
    ]
}

/// [`height_hessian_over`] `bx` as the hull of its enclosures over `nu` by `nv` equal pieces, whose
/// sides are shared to the bit, each cut where the surface's own pieces meet
/// ([`Surface::jets_over`]); `None` where one has none.
fn hessian_in_pieces(
    s: &Surface,
    bx: Extent2d,
    [nu, nv]: [u32; 2],
    frame: [Vec3; 3],
) -> Option<[Ivl; 3]> {
    let side = |lo: f64, hi: f64, k: u32, n: u32| {
        if k == n {
            hi
        } else {
            lo + (hi - lo) * (f64::from(k) / f64::from(n))
        }
    };
    let (u, v) = (
        |k| side(bx.x_min(), bx.x_max(), k, nu),
        |k| side(bx.y_min(), bx.y_max(), k, nv),
    );
    let mut out: Option<[Ivl; 3]> = None;
    for i in 0..nu {
        for j in 0..nv {
            let piece = Extent2d::from_bounds(u(i), v(j), u(i + 1), v(j + 1))?;
            for jet in s.jets_over(piece)? {
                let h = height_hessian_of(&jet, frame)?;
                out = Some(match out {
                    Some([p, q, r]) => {
                        let [x, y, z] = h;
                        [p.hull(x), q.hull(y), r.hull(z)]
                    }
                    None => h,
                });
            }
        }
    }
    out
}

/// [`touch_end`] from the feet of `at` on the two surfaces.
fn contact_at(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
    past: Past,
    feet: [Point2; 2],
) -> Option<(TouchEnd, Contact)> {
    let (ua, ub) = tangency([a, b], feet)?;
    // A tangency on a periodic side's seam is found on either side of it by Newton's
    // rounding (row PF2510: a tube round's cylinder touching a flare's offset on its seam,
    // found a rounding below `u = 0`); it is the same point a period on, in the extent. One
    // a rounding past a plain side is read on the side (row PF2513, [`on_extent`]).
    let ua = on_extent(a, ae, ua, res, past)?;
    let ub = on_extent(b, be, ub, res, past)?;
    let (pa, pb) = (a.point(ua), b.point(ub));
    let p = pa + (pb - pa) * 0.5;
    let scale = [pa, pb]
        .iter()
        .map(|q| q.x.abs().max(q.y.abs()).max(q.z.abs()))
        .fold(0.0_f64, f64::max);
    let rounding = height_rounding(scale);
    // Contact only where the gap's enclosure lies within the resolution.
    let gap_hi = (pa - pb).length() + rounding;
    // The node covers the whole square, wherever in it the tangency lies.
    let reach = res.max((p - at).length() + size);
    if gap_hi > res || reach > (res * scale).sqrt() {
        return None;
    }
    let na = a.normal(ua, [Approach::Above; 2])?;
    let nb = b.normal(ub, [Approach::Above; 2])?;
    let turn = na.as_vec().cross(nb.as_vec()).length() + 16.0 * f64::EPSILON;
    if turn * reach > res {
        return None;
    }
    let form = relative_form([a, b], [ua, ub]);
    let gap = (pa - pb).length() - rounding;
    let end = TouchEnd {
        point: p,
        uv: [ua, ub],
        err: reach,
        by: reach,
        held: 0.0,
        chart: None,
        sheets: None,
        crossed: 0,
        owes: false,
        bend: form.filter(|_| gap > 0.0).map(|(m, n)| {
            let height = gap.copysign((pa - pb).dot(n));
            bend(height, m)
        }),
        along: None,
    };
    Some((end, form.map_or(Contact::Undecided, |(m, _)| judged(m))))
}

/// How the curves of a crossing go by a contact where the first surface stands `height` over the
/// second: the surfaces part as `height + D(x) |x|^2 / 2` about it, `D` the relative form `m`. With
/// `across` the eigenvalue of the other sign than `height` and `along` the other one, the curves are
/// the hyperbola `|across| x^2 - |along| y^2 = 2 |height|`, which turns nearest the point.
fn bend(height: f64, m: [Ivl; 3]) -> Bend {
    let [a, b, c] = m.map(Ivl::mid);
    let (half, r) = (0.5 * (a + c), (0.25 * (a - c) * (a - c) + b * b).sqrt());
    let (across, along) = if height > 0.0 {
        (half - r, half + r)
    } else {
        (half + r, half - r)
    };
    let off = (2.0 * height.abs() / across.abs()).sqrt();
    Bend {
        off,
        radius: off * (across / along).abs(),
    }
}

/// [`touch_end`] at the corner pair `c` of both nets ([`corner`]): the node covers the
/// square where the one-sided jets prove the nets within the resolution of each other over
/// it, or else, as at a smooth tangency, where the reach is within the cap and the tangent
/// planes (each quadrant's) part by no more than the resolution over it. `None` where
/// neither holds; the caller then tries the Newton path.
fn corner_at(
    [a, b]: [&Surface; 2],
    at: Point3,
    size: f64,
    res: f64,
    c: [Point2; 2],
) -> Option<(TouchEnd, Contact)> {
    let k = Corner::new([a, b], c)?;
    let p = k.point;
    let reach = res.max((p - at).length() + size);
    if !(k.covers(at, size, res) || k.planes_within(reach, res)) {
        return None;
    }
    let end = TouchEnd {
        point: p,
        uv: c,
        err: reach,
        by: reach,
        held: 0.0,
        chart: None,
        sheets: None,
        crossed: 0,
        owes: false,
        bend: None,
        along: None,
    };
    Some((end, k.contact(reach)))
}

/// The square of middle `at` and size `size` lies where a proved corner end `end` covers
/// it ([`Corner::covers`]): the judge's test for a refusal beside such an end,
/// which no touch of its own resolves (the surfaces within the resolution of each other
/// along a near-tangent arm past the end's reach).
pub(crate) fn covered(
    [a, b]: [&Surface; 2],
    end: &TouchEnd,
    at: Point3,
    size: f64,
    res: f64,
) -> bool {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return false;
    }
    Corner::new([a, b], end.uv).is_some_and(|k| k.covers(at, size, res))
}

/// The crossing corner end that covers the square of middle `at` and size `size`
/// ([`covered`]) wherever it lies, found from the knots: the crease corner pair of both nets
/// nearest `at`, proved a crossing at the corner itself as the judge proves it there (row
/// PF2567). `None` where there is no such pair, it is no crossing, or it does not cover the
/// square.
// perf: a scan of both nets' crease knots, and a corner's form where they meet, per survey
// refusal that neither a touch nor a found end resolves.
pub(crate) fn covering_corner(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
) -> Option<TouchEnd> {
    let c = corner::corner_pair([a, b], [ae, be], at, f64::INFINITY, res)?;
    let p = Corner::new([a, b], c)?.point;
    let (end, contact) = corner_at([a, b], p, res, res, c)?;
    (contact == Contact::Crossing && covered([a, b], &end, at, size, res)).then_some(end)
}

/// The arms a crossing corner end `end` (a corner pair of both nets) has, the directions
/// its branches run out of it along ([`corner`]'s, row PF2546); empty for any other end.
pub(crate) fn arms([a, b]: [&Surface; 2], end: &TouchEnd) -> Vec<Arm> {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return Vec::new();
    }
    Corner::new([a, b], end.uv).map_or_else(Vec::new, |k| k.arms())
}

/// The wedges about a crossing corner end `end` proved clear of the curve within `reach`
/// ([`corner`]'s, row PF2533); empty for any other end.
#[cfg(test)]
pub(crate) fn clear([a, b]: [&Surface; 2], end: &TouchEnd, reach: f64, res: f64) -> Vec<Clear> {
    corner_of([a, b], end).map_or_else(Vec::new, |k| k.clear(reach, res))
}

/// The corner pair a crossing-corner end `end` is ([`corner`]'s, row PF2533), for the
/// brackets of the spans beside it; `None` for any other end.
pub(crate) fn corner_of<'s>([a, b]: [&'s Surface; 2], end: &TouchEnd) -> Option<Corner<'s>> {
    if !(corner::is_corner(a, end.uv[0]) && corner::is_corner(b, end.uv[1])) {
        return None;
    }
    Corner::new([a, b], end.uv)
}

/// `uv` on `s` inside the extent `e`: as it is, or moved by whole periods along a periodic
/// direction of `s` to where it lies in `e` (the same point of the surface); `None` where no
/// such move puts it there.
fn in_extent(s: &Surface, e: &Extent2d, uv: Point2) -> Option<Point2> {
    let d = s.domain();
    let along = |x: f64, lo: f64, hi: f64, axis: ParamDomain| -> Option<f64> {
        if lo <= x && x <= hi {
            return Some(x);
        }
        let p = axis.period()?;
        // The whole periods that may carry `x` into `[lo, hi]`: either rounding of the step.
        let k = (lo - x) / p;
        [k.floor(), k.ceil()]
            .into_iter()
            .map(|k| x + k * p)
            .find(|y| lo <= *y && *y <= hi)
    };
    Some(Point2::new(
        along(uv.x, e.x_min(), e.x_max(), d.u)?,
        along(uv.y, e.y_min(), e.y_max(), d.v)?,
    ))
}

/// `uv` on `s` moved by whole periods along each periodic direction of `s` to its place nearest
/// the middle of `e`: the same point of the surface.
pub(super) fn nearest(s: &Surface, e: &Extent2d, uv: Point2) -> Point2 {
    let d = s.domain();
    let along = |x: f64, mid: f64, axis: ParamDomain| {
        axis.period().map_or(x, |p| x + p * ((mid - x) / p).round())
    };
    let mid = e.mid();
    Point2::new(along(uv.x, mid.x, d.u), along(uv.y, mid.y, d.v))
}

/// The places in the extent `e` of the point of `s` at `uv`: `uv`, and each place at an end of `e`
/// where `s` closes there along a parameter it records no period of (a net, a blend's surface): the
/// point at the end across the extent, where that is the one at `uv` within `res`. A part of the
/// surface there meets at the point as the parts beside `uv` do.
pub(super) fn places(s: &Surface, e: &Extent2d, uv: Point2, res: f64) -> Vec<Point2> {
    let (d, at, mid) = (s.domain(), s.point(uv), e.mid());
    let across = |x: f64, mid: f64, [lo, hi]: [f64; 2]| if x < mid { hi } else { lo };
    let mut out = vec![uv];
    if d.u.period().is_none() {
        let x = across(uv.x, mid.x, [e.x_min(), e.x_max()]);
        out.push(Point2::new(x, uv.y));
    }
    if d.v.period().is_none() {
        let y = across(uv.y, mid.y, [e.y_min(), e.y_max()]);
        let there: Vec<Point2> = out.iter().map(|q| Point2::new(q.x, y)).collect();
        out.extend(there);
    }
    out.retain(|&q| q == uv || (s.point(q) - at).length() <= res);
    out
}

/// The tangency's parameters `uv` on `s` as a point of the extent `e`: `uv` itself inside
/// it or moved there by whole periods ([`in_extent`]), else `uv` clamped onto it where it lies past
/// a side by no more than `past` allows; `None` past that. At [`Past::Slack`] that is the slack of
/// a part of no width, as an extent side is read elsewhere (row PF2008); at [`Past::Resolution`]
/// the resolution by `s`'s own partials at the clamped point (row PF7109: a round's `u` at 240 mm a
/// unit leaves its `v`, at 0.12, a slack of 5e-9 mm, and a stated tangency 2e-6 mm past the rail was
/// out). A crossing node on the rim of an
/// extent (row PF2513: 26766's outer round and fillet, tangent at their shared corner on the
/// fillet's `v = 5` side, where the face's box ends `1.1e-10` short of the side) is found
/// there to the rounding of the Newton steps, either side of the rim. The clamped feet are
/// what the caller measures: their gap and the reach are read at them.
fn on_extent(s: &Surface, e: &Extent2d, uv: Point2, res: f64, past: Past) -> Option<Point2> {
    if let Some(uv) = in_extent(s, e, uv) {
        return Some(uv);
    }
    let on = e.clamp_point(uv);
    let near = match past {
        Past::Slack => {
            let slack = super::field::slack(s, e, res);
            slack > 0.0 && e.contains_point(uv, slack)
        }
        Past::Resolution => {
            let t = turn(s, on)?;
            (t.su * (uv.x - on.x) + t.sv * (uv.y - on.y)).length() <= res
        }
    };
    near.then_some(on)
}

/// How the two surfaces meet at a common tangency, by their relative second fundamental
/// form (the difference of their shape operators in the common tangent plane).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Contact {
    /// Definite: an isolated point contact, no curve passes.
    Point,
    /// Indefinite: two branches cross there.
    Crossing,
    /// Neither sign is proved at the tangency (a semi-definite form among them).
    Undecided,
}

/// The relative second fundamental form's kind at the feet `uv`, certified at the proved
/// common tangency (module docs). The tangency is first proved in a small box about the
/// feet ([`proved_tangency`]): the one root there of the tangency system. Over that box on
/// each surface, the height of the surface over the common tangent plane at the feet
/// (frame `e1, e2, n` there) has its Hessian in the plane's coordinates enclosed from the
/// surface's certified partials ([`Surface::jet_over`]); at the true common tangency, which
/// lies in both boxes, that Hessian is the surface's second fundamental form. The
/// difference's determinant is then proved positive (definite: [`Contact::Point`]), proved
/// negative (indefinite: [`Contact::Crossing`]), or neither ([`Contact::Undecided`]). A
/// semi-definite form has a zero eigenvalue, which no enclosure proves (its tangency
/// system is singular there too, so no box is proved), so it is undecided.
///
/// The box is the tangency's own, not the node's reach (row PF1894): the reach covers the
/// unresolved square, which may lie far along a quadratic parting from the tangency, and
/// over a box that wide the enclosure of a surface near its focal distance (an offset
/// within its radius of curvature, #21215 at 6) is not proved a chart.
fn relative_form([a, b]: [&Surface; 2], uv: [Point2; 2]) -> Option<([Ivl; 3], Vec3)> {
    let ta = turn(a, uv[0])?;
    let e1 = ta.su.normalized().map(Vec3::from)?;
    let (n, e2) = (ta.n, ta.n.cross(e1));
    let [ba, bb] = proved_tangency([a, b], uv, &[e1, e2, n])?;
    let ha = height_hessian_over(a, ba, [e1, e2, n])?;
    let hb = height_hessian_over(b, bb, [e1, e2, n])?;
    Some(([ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]], n))
}

/// The contact of a relative form ([`relative_form`]), by its determinant's sign.
fn judged(m: [Ivl; 3]) -> Contact {
    let det = m[0] * m[2] - m[1] * m[1];
    if det.lo > 0.0 {
        Contact::Point
    } else if det.hi < 0.0 {
        Contact::Crossing
    } else {
        Contact::Undecided
    }
}

/// The uv boxes over which the intersection within `reach` of the crossing `t` is proved to be
/// the crossing's own four arms and nothing else (row PF7255); `None` where it is not proved.
///
/// Over the common tangent plane at `t` the two heights differ by `f`: at most the gap there, its
/// gradient at most the tangent of the planes' angle and what the crease knot lines in the boxes
/// add to it ([`corner::creased`]), its Hessian the relative second form, enclosed over boxes proved
/// to hold all of both sheets over the disc ([`chart_box`]). The boxes returned are the wider ones
/// each sheet has one point over a place of the plane in, so what lies in them within `reach` is
/// over the disc.
///
/// From some distance on, where the form outweighs the gap and the slope, every
/// circle about `t` has four zeros of `f` ([`four_ways`]): four arcs, each a graph over the distance
/// from `t`. Nearer than that a zero curve is no loop, since the form keeps a direction of either
/// sign over the disc and a loop would hold an extreme of `f`, so it is one of the four going on.
/// Where creases turn the slope by `j` in all, `f` may have an extreme, but no loop about it is wider
/// than `2 j / l` along the direction of its sign, `l` the form's least part (its slope falls by `l`
/// a length and only `j` takes it back): that is held within the resolution `res`.
///
/// The forms are enclosed over each box in pieces ([`pieces`]) and hulled: an enclosure is wider than
/// the forms' own range in proportion to its box. None is tried where that would take the most pieces
/// there are: the ball is then too wide for the form.
pub(super) fn alone(
    [a, b]: [&Surface; 2],
    t: &TouchEnd,
    reach: f64,
    res: f64,
) -> Option<[Extent2d; 2]> {
    let (ta, tb) = (turn(a, t.uv[0])?, turn(b, t.uv[1])?);
    let e1 = Vec3::from(ta.su.normalized()?);
    let frame = [e1, ta.n.cross(e1), ta.n];
    let one = Ivl::from(1.0);
    let gap = Ivl::from((ta.p - tb.p).length()) + Ivl::from(rounding(t.point));
    let sin = Ivl::from(ta.n.cross(tb.n).length() + 16.0 * f64::EPSILON);
    let slope = sin / (one - sin * sin).sqrt();
    let less = |x: [Ivl; 3], y: [Ivl; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    let part = |h: [Ivl; 3]| {
        let [p, _, q] = along_its_axes(h);
        Some(p.lo.min(-q.hi)).filter(|l| *l > 0.0)
    };
    // Where the circles start: the gap and the slope are then an eighth of the form's least part.
    let starts = |l: f64, g: Ivl, m: Ivl| (4.0 * (g.hi / l).sqrt()).max(16.0 * m.hi / l);
    // Over the end's reach, not nearer: a net's second partials over a box of 1e-11 mm are all
    // rounding.
    let at = |s: &Surface, uv| hessian_in_pieces(s, ball_box(s, uv, t.err)?, [1; 2], frame);
    let (ha, hb) = (at(a, t.uv[0])?, at(b, t.uv[1])?);
    let own = part(less(ha, hb))?;
    let least = starts(own, gap, slope);
    // The circles are about `a`'s foot: the parts' points are `reach` from the end at most.
    let off = Ivl::from((ta.p - t.point).length()) + gap;
    let wide = (Ivl::from(reach.max(2.0 * least)) + off).hi;
    let [ca, cb] = [
        chart_box(a, t.uv[0], wide, frame)?,
        chart_box(b, t.uv[1], (Ivl::from(wide) + gap).hi, frame)?,
    ];
    // The size of a form over the unit circle, at most.
    let most = |h: [Ivl; 3]| (h[0].mag() + h[1].mag()).max(h[1].mag() + h[2].mag());
    let na = pieces(&ta, ca.holds, most(ha), own);
    let nb = pieces(&tb, cb.holds, most(hb), own);
    if na.iter().chain(&nb).any(|n| *n >= PIECES) {
        return None;
    }
    // perf: `na` and `nb` pieces' enclosures a ball asked for, 1 to some 30 along the way a normal
    // turns; a part it holds is spared the critical solve, hundreds of boxes there.
    let ha = hessian_in_pieces(a, ca.holds, na, frame)?;
    let hb = hessian_in_pieces(b, cb.holds, nb, frame)?;
    let h = less(ha, hb);
    // Each crease's jump is read once, not in parts: at a smooth joint it is rounding alone over any
    // length ([`Surface::joint_fold`]), and a joint that turns by more than the bound below asks for is
    // refused however finely it is read.
    let creased = |s: &Surface, bx: Extent2d| corner::creased(s, bx, ta.n, f64::INFINITY);
    let jump = Ivl::from(creased(a, ca.holds)?) + Ivl::from(creased(b, cb.holds)?);
    // `b`'s foot may stand the gap aside of `a`'s, which moves its slope by its own form.
    let m = slope + Ivl::from(most(hb)) * gap + jump;
    let g = gap * (one + m);
    let l = part(h)?;
    let from = starts(l, g, m);
    let small = 2.0 * jump.hi <= l * res;
    (small && from <= wide && four_ways(h, g, m, from)).then_some([ca.over, cb.over])
}

/// The uv boxes on `a` and `b` of the one common tangency near the feet `uv`, proved by
/// Krawczyk's test ([`krawczyk_region`]) on the tangency system in the four parameters:
/// with `d = A - B` and `N = A_u x A_v`,
///
/// `d . A_u = d . A_v = 0` (the feet's difference across `A`'s tangent plane) and
/// `N . B_u = N . B_v = 0` (`B`'s tangent plane square to `A`'s normal),
///
/// polynomial in the surfaces' partials, its Jacobian enclosed from their certified jets
/// ([`Surface::jet_over`]) over each box. Its root is the pair of feet [`tangency`] finds:
/// the feet's difference along the common normal (the gap) and the normals parallel. The
/// system is regular there exactly where the relative second fundamental form is (a crossing
/// or a point contact); `None` where the test proves no box (a semi-definite contact, or a
/// jet that cannot be enclosed). The jets are read along `frame`, the tangent plane's at the feet
/// ([`Surface::jet_over_along`], row PF9740): the seam of a cylinder at the contact, turned out of the
/// axes, else widens the Jacobian past any proof.
fn proved_tangency(
    [a, b]: [&Surface; 2],
    uv: [Point2; 2],
    frame: &[Vec3; 3],
) -> Option<[Extent2d; 2]> {
    let boxes = |y: &[Ivl; 4]| {
        Some([
            Extent2d::from_bounds(y[0].lo, y[1].lo, y[0].hi, y[1].hi)?,
            Extent2d::from_bounds(y[2].lo, y[3].lo, y[2].hi, y[3].hi)?,
        ])
    };
    let jets = |y: [Ivl; 4]| {
        let [ba, bb] = boxes(&y)?;
        Some((a.jet_over_along(ba, frame)?, b.jet_over_along(bb, frame)?))
    };
    let system = |y: [Ivl; 4]| {
        let (ja, jb) = jets(y)?;
        let d = ja.p - jb.p;
        let nrm = ja.su.cross(ja.sv);
        Some([d.dot(ja.su), d.dot(ja.sv), nrm.dot(jb.su), nrm.dot(jb.sv)])
    };
    // Columns: the partials of the four equations in `u_a, v_a, u_b, v_b`.
    let columns = |y: [Ivl; 4]| {
        let (ja, jb) = jets(y)?;
        let d = ja.p - jb.p;
        let nrm = ja.su.cross(ja.sv);
        let nu = ja.suu.cross(ja.sv) + ja.su.cross(ja.suv);
        let nv = ja.suv.cross(ja.sv) + ja.su.cross(ja.svv);
        let zero = Ivl::from(0.0);
        Some([
            [
                ja.su.dot(ja.su) + d.dot(ja.suu),
                ja.su.dot(ja.sv) + d.dot(ja.suv),
                nu.dot(jb.su),
                nu.dot(jb.sv),
            ],
            [
                ja.sv.dot(ja.su) + d.dot(ja.suv),
                ja.sv.dot(ja.sv) + d.dot(ja.svv),
                nv.dot(jb.su),
                nv.dot(jb.sv),
            ],
            [
                zero - jb.su.dot(ja.su),
                zero - jb.su.dot(ja.sv),
                nrm.dot(jb.suu),
                nrm.dot(jb.suv),
            ],
            [
                zero - jb.sv.dot(ja.su),
                zero - jb.sv.dot(ja.sv),
                nrm.dot(jb.suv),
                nrm.dot(jb.svv),
            ],
        ])
    };
    let mid = [uv[0].x, uv[0].y, uv[1].x, uv[1].y];
    let c = columns(mid.map(Ivl::from))?
        .map(|col| col.map(Ivl::mid))
        .inverse_of_columns()?;
    let value = |y: [Ivl; 4]| -> Result<_, ()> { Ok(system(y)) };
    let jacobian = |y: [Ivl; 4]| -> Result<_, ()> { Ok(columns(y)) };
    let proved = krawczyk_region(mid, c, value, jacobian).ok()??;
    boxes(&proved.root)
}

/// The rounding allowed a computed point `p` (the march's allowance, as the contact test's).
pub(crate) fn rounding(p: Point3) -> f64 {
    1024.0 * f64::EPSILON * p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The sectors about a crossing node of `a` and `b` that hold one branch each (row PF7503):
/// the quadrants between two axes of the common tangent plane, along the first of which the
/// height of `a` over `b` curves up and along the second down, everywhere within a reach.
struct Sectors {
    axes: [Vec3; 2],
    /// The least curvature along either axis, a lower bound.
    least: f64,
    /// The most the height's slope is off the form's along a ray from the node: the common
    /// normals' own turn and each surface's jumps at the knot lines within the reach.
    slope: f64,
    /// The most the two heights are apart over the node's point, their rounding with it.
    gap: f64,
    /// The uv box on each surface that is a chart of it over the reach.
    charts: [Extent2d; 2],
}

impl Sectors {
    /// The sectors about `end` within `reach`, `None` where they are not proved, to be read
    /// from `nearest` outward.
    ///
    /// The relative second fundamental form is enclosed over all of both surfaces within the
    /// reach, each knot piece by its own formula ([`Surface::jet_over`]'s hull): the axes'
    /// signs so hold in every pair of pieces that meets there, not in the one the node was
    /// found from. That form bounds the height between pieces but for the jump of its gradient
    /// across their knot line, which is bounded from both pieces and kept (`slope`).
    ///
    /// The box read on each surface ([`ball_box`]'s, a guess from the partials at the node
    /// alone) must be proved a chart of the surface over the whole disc of the reach about the
    /// node ([`covers`]): a piece past a knot whose parameter runs slower would reach beyond
    /// the box, and what it does there would go unread. Where it is not, none is proved.
    /// A box cut by a side of its extent would leave pieces past a seam unread: none is
    /// proved. A node on a seam stays refused for its branches too: those that reach it from
    /// the seam's far side would be cut there as seam ends beside the node.
    fn of(
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        end: &TouchEnd,
        reach: f64,
        nearest: f64,
    ) -> Option<Self> {
        let [ua, ub] = end.uv;
        let t = turn(a, ua)?;
        let e1 = Vec3::from(t.su.normalized()?);
        let frame @ [_, e2, _] = [e1, t.n.cross(e1), t.n];
        let around = |s: &Surface, e: &Extent2d, uv: Point2| {
            ball_box(s, uv, reach).filter(|bx| bx.is_contained_by(e, 0.0))
        };
        let (ba, bb) = (around(a, ae, ua)?, around(b, be, ub)?);
        // The feet lie off the node's point by this in the plane.
        let feet = [a.point(ua), b.point(ub)];
        let slack = rounding(end.point);
        let aside = |p: Point3| {
            let d = p - end.point;
            fmath::hypot(d.dot(e1), d.dot(e2))
        };
        let off = aside(feet[0]).max(aside(feet[1])) + slack;
        if !(covers(a, ba, ua, frame, reach + off) && covers(b, bb, ub, frame, reach + off)) {
            return None;
        }
        let ha = height_hessian_over(a, ba, frame)?;
        let hb = height_hessian_over(b, bb, frame)?;
        let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
        // The middle form's own axes.
        let [m0, m1, m2] = m.map(Ivl::mid);
        let turned = 0.5 * fmath::atan2(2.0 * m1, m0 - m2);
        let (c, s) = (fmath::cos(turned), fmath::sin(turned));
        let along = |x: f64, y: f64| {
            let (x, y) = (Ivl::from(x), Ivl::from(y));
            x * x * m[0] + Ivl::from(2.0) * x * y * m[1] + y * y * m[2]
        };
        let (up, down) = (along(c, s), along(-s, c));
        let least = up.lo.min(-down.hi);
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let want = least * nearest / 64.0;
        let normal = |s: &Surface, uv: Point2| s.normal(uv, [Approach::Above; 2]);
        // Two unit normals' heights differ in gradient by at most this in the plane across
        // `t.n` ([`corner::creased`]'s jump).
        let apart = |p: Vec3, q: Vec3| {
            let den = (p.dot(t.n) * q.dot(t.n)).abs();
            (den > 0.0).then(|| p.cross(q).length() / den + 64.0 * f64::EPSILON)
        };
        let (na, nb) = (normal(a, ua)?.as_vec(), normal(b, ub)?.as_vec());
        // The gradients are the feet's: over the node's point each is off by its form's most
        // over that step, and the heights by the slopes'.
        let most = |h: [Ivl; 3]| h[0].mag() + 2.0 * h[1].mag() + h[2].mag();
        let slope = apart(na, nb)?
            + (most(ha) + most(hb)) * off
            + corner::creased(a, ba, t.n, want)?
            + corner::creased(b, bb, t.n, want)?;
        let gap = (feet[0] - feet[1]).length()
            + slack
            + off * (apart(na, t.n)? + apart(nb, t.n)? + slope);
        Some(Self {
            axes: [e1 * c + e2 * s, e2 * c - e1 * s],
            least,
            slope,
            gap,
            charts: [ba, bb],
        })
    }

    /// The sector the vector `d` from the node lies in, `None` where one within `err` of it
    /// may lie on an axis.
    fn holds(&self, d: Vec3, err: f64) -> Option<[bool; 2]> {
        let x = self.axes.map(|a| d.dot(a));
        x.iter().all(|x| x.abs() > err).then(|| x.map(|x| x > 0.0))
    }

    /// The distance from the node past which no curve crosses an axis: along one the height
    /// is `least r^2 / 2` at least, less the gap and the slope the node was proved within.
    fn clear(&self) -> f64 {
        (self.slope + (self.slope * self.slope + 2.0 * self.least * self.gap).sqrt()) / self.least
    }
}

/// Whether the uv box `bx` about `uv` on `s` is a chart of `s` over the whole disc of radius
/// `r` about `s(uv)` in the plane of `frame`'s first two axes: every point of the disc is
/// under one point of `s` with parameters in the box.
///
/// Over the box the plane's coordinates have the Jacobian `A`, enclosed over every piece at
/// once. Between any two parameters of the box they differ by a mean of it, a matrix of that
/// enclosure whichever knot lines lie between, and all of those are regular
/// ([`plane_inverse`]): no two share a place. A place within `r` of the node's is a step
/// `A^-1` of it away in the parameters, bounded here short of every side: the box's boundary
/// lies off the disc, so the disc, which holds the node's place, lies in the box's image.
fn covers(s: &Surface, bx: Extent2d, uv: Point2, frame: [Vec3; 3], r: f64) -> bool {
    let Some(inv) = s.jet_over(bx).and_then(|j| plane_inverse(&j, frame)) else {
        return false;
    };
    let step = |x: Ivl, y: Ivl| r * fmath::hypot(x.mag(), y.mag()) * (1.0 + 16.0 * f64::EPSILON);
    let within = |x: f64, lo: f64, hi: f64, step: f64| step < (x - lo).min(hi - x);
    within(uv.x, bx.x_min(), bx.x_max(), step(inv[0], inv[2]))
        && within(uv.y, bx.y_min(), bx.y_max(), step(inv[1], inv[3]))
}

/// A point of an arm of a node ([`one_each`]): its parameters on the first surface, its place
/// and its distance bound to the intersection.
pub(crate) type ArmPoint = (Point2, Point3, f64);

/// Whether the curves `arms`, each its points outward from the crossing node `end` with
/// their bounds, are its four branches: one in each of the four sectors about it
/// ([`Sectors`]). An arm is told by its first point past the crowd (`far`) and past the
/// distance the node's own gap leaves its branches unparted, where it is surely in one
/// sector; the sectors are then proved out to the farthest such point. The arm must run on
/// the two sheets they are proved for: its parameters lie in the first surface's chart up to
/// that point, and the point's foot on the second lies in that one's, within its bound. (A
/// sheet of either surface that passes the same place elsewhere holds other curves.)
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`] from the feet's inversions.
pub(crate) fn one_each(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    end: &TouchEnd,
    far: f64,
    arms: &[Vec<ArmPoint>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let slack = rounding(end.point);
    let Some(near) = Sectors::of(s, e, end, end.err, end.err) else {
        return Ok(false);
    };
    let from = far.max(near.clear());
    // Each arm up to its witness, that point the last.
    let first = |a: &Vec<ArmPoint>| {
        let k = a.iter().position(|&(_, p, err)| {
            let (d, err) = (p - end.point, err + slack);
            d.length() > from + err && near.holds(d, err).is_some()
        })?;
        a.get(..=k).map(<[ArmPoint]>::to_vec)
    };
    let Some(runs) = arms.iter().map(first).collect::<Option<Vec<_>>>() else {
        return Ok(false);
    };
    let witnesses: Vec<ArmPoint> = runs.iter().filter_map(|r| r.last().copied()).collect();
    let points: Vec<(Vec3, f64)> = (witnesses.iter())
        .map(|&(_, p, err)| (p - end.point, err + slack))
        .collect();
    let reach = (points.iter()).fold(far, |m, (d, err)| m.max(d.length() + err));
    let nearest = (points.iter()).fold(reach, |m, (d, err)| m.min(d.length() - err));
    let Some(whole) = Sectors::of(s, e, end, reach, nearest) else {
        return Ok(false);
    };
    let [ca, cb] = whole.charts;
    let on_first = (runs.iter().flatten()).all(|&(uv, _, _)| ca.contains_point(uv, 0.0));
    if !(nearest > whole.clear() && four(&whole, &points) && on_first) {
        return Ok(false);
    }
    for (_, p, err) in witnesses {
        let foot = match s[1].invert(p, None, Some(e[1]), budget, stop) {
            Ok(f) => f.into_foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(SsiError::Budget(x)),
            Err(SurfaceError::Stopped) => return Err(SsiError::Stopped),
            // No foot: the arm is not shown to run on the sheet.
            Err(_) => return Ok(false),
        };
        let near = (s[1].point(foot) - p).length() <= err + slack;
        if !(near && cb.contains_point(foot, 0.0)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `points`, vectors from the node with their bounds, are four, one a sector.
fn four(sectors: &Sectors, points: &[(Vec3, f64)]) -> bool {
    let held: Option<Vec<[bool; 2]>> = (points.iter())
        .map(|&(d, err)| sectors.holds(d, err))
        .collect();
    held.is_some_and(|mut held| {
        held.sort_unstable();
        held == [[false; 2], [false, true], [true, false], [true; 2]]
    })
}

/// A uv box about `uv` on `s` that holds every point of the surface within `reach` of
/// `s(uv)`, from the first form `G` of the parameters there: to first order the steps that
/// move the point by at most `reach` are the ellipse `dᵀ G d <= reach²`, whose box has the
/// half sides `reach sqrt(g22 / det G)` along `u` and `reach sqrt(g11 / det G)` along `v`;
/// twice those for the second order over the box. `None` where `s` has no normal at `uv`.
/// It is a guess: a surface whose parameters slow down by more than half on the way out leaves it
/// ([`chart_box`] proves its own box).
///
/// Each half side is at most `reach / least`, `least` the parameters' least stretch (the
/// ellipse's longest half axis), which an earlier square box took along both: on a surface
/// stretched far more one way than the other (a cone's `u`, radius times angle, against
/// its slant `v`) that square spanned most of a turn in `u`, no chart over the tangent
/// plane, where the ellipse's box spans `2 reach / radius` (row `PF2297`).
#[must_use]
pub fn ball_box(s: &Surface, uv: Point2, reach: f64) -> Option<Extent2d> {
    let t = turn(s, uv)?;
    let (g11, g12, g22) = (t.su.dot(t.su), t.su.dot(t.sv), t.sv.dot(t.sv));
    let det = g11 * g22 - g12 * g12;
    // NaN partials fail this too, so this also refuses them.
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (wu, wv) = (
        2.0 * reach * (g22 / det).sqrt(),
        2.0 * reach * (g11 / det).sqrt(),
    );
    if !(wu.is_finite() && wv.is_finite()) {
        return None;
    }
    Extent2d::from_bounds(uv.x - wu, uv.y - wv, uv.x + wu, uv.y + wv)
}

/// The Hessian `[h_11, h_12, h_22]` of `s`'s height along `n` over the plane of `e1, e2`,
/// in that plane's coordinates, enclosed over a uv box about `uv` proved to hold every point of
/// its sheet over the disc of radius `reach` about `s(uv)` ([`chart_box`]); `None` where the box or its
/// partials cannot be had, or the plane's coordinates are not proved a chart of the surface
/// over it.
///
/// With `x_k = S . e_k` and `h = S . n` over `(u, v)`, `A = [dx_k/du_i]`: the gradient
/// `y = A^-1 (S_i . n)` and the Hessian `A^-1 (S_ij . n - y_k S_ij . e_k) A^-T`.
#[must_use]
pub fn height_hessian(s: &Surface, uv: Point2, reach: f64, frame: [Vec3; 3]) -> Option<[Ivl; 3]> {
    height_hessian_over(s, chart_box(s, uv, reach, frame)?.over, frame)
}

/// [`height_hessian`] over the uv box `bx` as given: the Hessian `[h_11, h_12, h_22]` of
/// `s`'s height along `n` over the plane of `e1, e2`, enclosed over every `(u, v)` in `bx`;
/// `None` where the partials cannot be enclosed there or the plane's coordinates are not
/// proved a chart of the surface over it. A caller that needs only some of the surface's
/// points (a face's, whose parameters all lie in its own uv box) passes [`ball_box`] cut to
/// where those parameters lie: the box stays convex, so a chart proved over it holds for
/// them, and it keeps the enclosure off parameters outside a patch's domain.
#[must_use]
pub fn height_hessian_over(s: &Surface, bx: Extent2d, frame: [Vec3; 3]) -> Option<[Ivl; 3]> {
    // read along the frame, and the form then along its axes
    height_hessian_of(&s.jet_over_along(bx, &frame)?, [Vec3::X, Vec3::Y, Vec3::Z])
}

/// A vector as intervals.
fn over(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The inverse of `A = [[S_u . e1, S_u . e2], [S_v . e1, S_v . e2]]`, row by row, over the
/// enclosed jet `j`; `None` where a matrix of the enclosure may be singular.
fn plane_inverse(j: &scx_surface::patch::Jet, [e1, e2, _]: [Vec3; 3]) -> Option<[Ivl; 4]> {
    let (e1, e2) = (over(e1), over(e2));
    let (a11, a12, a21, a22) = (j.su.dot(e1), j.su.dot(e2), j.sv.dot(e1), j.sv.dot(e2));
    let det = a11 * a22 - a12 * a21;
    if !(det.lo > 0.0 || det.hi < 0.0) {
        return None;
    }
    Some([
        a22 / det,
        Ivl::from(0.0) - a12 / det,
        Ivl::from(0.0) - a21 / det,
        a11 / det,
    ])
}

/// [`height_hessian_over`] from the enclosed jet `j` of a surface over a box (one piece's
/// polynomial continued past it, [`scx_surface::patch::Patch::jet`], as well as the
/// surface's own).
pub(crate) fn height_hessian_of(
    j: &scx_surface::patch::Jet,
    frame @ [e1, e2, n]: [Vec3; 3],
) -> Option<[Ivl; 3]> {
    let inv = plane_inverse(j, frame)?;
    let (e1, e2, n) = (over(e1), over(e2), over(n));
    let (gu, gv) = (j.su.dot(n), j.sv.dot(n));
    let y1 = inv[0] * gu + inv[1] * gv;
    let y2 = inv[2] * gu + inv[3] * gv;
    let sec = |d: Vec3<Ivl>| d.dot(n) - y1 * d.dot(e1) - y2 * d.dot(e2);
    let (q11, q12, q22) = (sec(j.suu), sec(j.suv), sec(j.svv));
    // H = B Q B^T with B = A^-1.
    let (b11, b12, b21, b22) = (inv[0], inv[1], inv[2], inv[3]);
    let row = |p: Ivl, q: Ivl| [p * q11 + q * q12, p * q12 + q * q22];
    let (r1, r2) = (row(b11, b12), row(b21, b22));
    Some([
        r1[0] * b11 + r1[1] * b12,
        r1[0] * b21 + r1[1] * b22,
        r2[0] * b21 + r2[1] * b22,
    ])
}

/// The feet of the common tangency nearest `uv` by Newton (module docs), or `None` where a
/// surface has no normal.
#[must_use]
pub fn tangency([a, b]: [&Surface; 2], mut uv: [Point2; 2]) -> Option<(Point2, Point2)> {
    let mut frame: Option<(Vec3, Vec3, f64)> = None;
    let mut last = f64::INFINITY;
    for _ in 0..STEPS {
        let [ta, tb] = [turn(a, uv[0])?, turn(b, uv[1])?];
        let (e1, e2, same) = if let Some(f) = frame {
            f
        } else {
            let e1 = Vec3::from(ta.su.normalized()?);
            let f = (
                e1,
                ta.n.cross(e1),
                if ta.n.dot(tb.n) < 0.0 { -1.0 } else { 1.0 },
            );
            *frame.insert(f)
        };
        let d = ta.p - tb.p;
        let off = ta.n - tb.n * same;
        let row = |e: Vec3| [ta.su.dot(e), ta.sv.dot(e), -tb.su.dot(e), -tb.sv.dot(e)];
        let bend = |e: Vec3| {
            [
                ta.nu.dot(e),
                ta.nv.dot(e),
                -same * tb.nu.dot(e),
                -same * tb.nv.dot(e),
            ]
        };
        let j = [row(e1), row(e2), bend(e1), bend(e2)];
        let r = [-d.dot(e1), -d.dot(e2), -off.dot(e1), -off.dot(e2)];
        // Singular where the surfaces touch along a line (the curvatures agree across it):
        // every foot pair on the line is a tangency, and the feet stay where they are.
        let Ok([du, dv, ds, dt]) = solve4(&j, &r) else {
            break;
        };
        let moved = (ta.su * du + ta.sv * dv)
            .length()
            .max((tb.su * ds + tb.sv * dt).length());
        if moved.is_nan() || moved >= last {
            break;
        }
        last = moved;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
    }
    Some((uv[0], uv[1]))
}

#[cfg(test)]
mod tests {
    //! The proof and the classes against closed forms: a cylinder resting on a plane touches
    //! it along a line (semi-definite: undecided), a sphere resting on it at a point
    //! (definite), and the saddle `z = xy` crosses it along two lines through the origin
    //! (indefinite), each off the origin (the reach is capped by the points' size). A cylinder lifted by three resolutions and a plane crossing at 10
    //! degrees are no contact.
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Cone, Cylinder, Plane, Sphere};

    const RES: f64 = 1e-6;

    fn ground() -> Surface {
        Surface::Plane(Plane::new(Frame::WORLD))
    }

    fn plane_extent() -> Extent2d {
        Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap()
    }

    /// The net `z = x^2 - y^2 (1 - 2 y)` over `[-1, 1]^2` crosses the ground along
    /// `x = +-y sqrt(1 - 2 y)`: four arms at the origin, the two over `y > 0` closing on each
    /// other at `(0, 1/2)`. So a ball short of that holds four arms alone and one that reaches it
    /// does not (row PF7255).
    #[test]
    fn a_crossing_is_alone_short_of_where_its_arms_close() {
        let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        // The cubic Bernstein coefficients of t, t^2 and t^3 over [-1, 1].
        let (t1, t2, t3) = (
            [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0],
            [1.0, -1.0 / 3.0, -1.0 / 3.0, 1.0],
            [-1.0, 1.0, -1.0, 1.0],
        );
        let mut points = Vec::new();
        for (x, xx) in t1.iter().zip(t2) {
            for (y, (yy, yyy)) in t1.iter().zip(t2.iter().zip(t3)) {
                points.push([*x, *y, xx - yy + 2.0 * yyy]);
            }
        }
        let net = NurbsSurface::new(knots(), knots(), Net::new(4, 4, points).unwrap(), None);
        let (net, flat) = (Surface::Nurbs(Arc::new(net.unwrap())), ground());
        let uv = [Point2::new(0.5, 0.5), Point2::ORIGIN];
        let t = TouchEnd {
            point: Point3::ORIGIN,
            uv,
            err: RES,
            by: RES,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        };
        let alone = |r: f64| alone([&net, &flat], &t, r, RES).is_some();
        assert!(alone(1e-3) && alone(0.1));
        assert!(!alone(0.5) && !alone(0.7));
    }

    /// `z = x^2 - y^2 + h(y)` over `-1 <= x, y <= 1`, `y = v - 1`, closed smoothly into a net of period 4 in
    /// `v`. `h` is 0 but, with `teeth`, for two of them past `y = d = 1/64`: `8 d^2` at `2 d` and
    /// `32 d^2` at `4 d`, straight between and to 0 at `d`, `3 d` and `5 d`. Each keeps the
    /// surface off the ground all across, and between them it dips through at `x = +-3 d`: a loop.
    fn toothed(teeth: bool) -> Surface {
        let d = 1.0 / 64.0;
        let h = [0.0, 8.0, 0.0, 32.0, 0.0].map(|h| if teeth { h * d * d } else { 0.0 });
        let mut at = vec![(-1.0, 0.0)];
        at.extend((1..).zip(h).map(|(k, h)| (f64::from(k) * d, h)));
        at.push((1.0, 0.0));
        // (y, z - x^2) along v, a piece's three, its last the next one's first
        let mut row = vec![[-1.0, -1.0]];
        let mut vs = vec![0.0; 3];
        for w in at.windows(2) {
            let &[(y0, h0), (y1, h1)] = w else { panic!() };
            row.push([0.5 * (y0 + y1), 0.5 * (h0 + h1) - y0 * y1]);
            row.push([y1, h1 - y1 * y1]);
            vs.extend([y1 + 1.0; 2]);
        }
        row.extend([[1.5, -2.0], [0.0, -2.0], [-1.5, -2.0], [-1.0, -1.0]]);
        vs.extend([3.0, 3.0, 4.0, 4.0, 4.0]);
        let points = [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)]
            .iter()
            .flat_map(|(x, xx)| row.iter().map(move |[y, z]| [*x, *y, xx + z]))
            .collect();
        let us = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, row.len(), points).unwrap();
        let net = NurbsSurface::new(us, KnotVector::new(2, vs).unwrap(), net, None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()))
    }

    fn crossing(uv: [Point2; 2]) -> TouchEnd {
        TouchEnd {
            point: Point3::ORIGIN,
            uv,
            err: RES,
            by: RES,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        }
    }

    /// A loop inside the ball is not proved away on any copy of the net, in either order, and the
    /// crossing without it is proved alone on each (review 1279E of row PF7255: on the next copy no
    /// knot line was counted).
    #[test]
    fn a_loop_beside_a_crossing_is_seen_on_every_copy_of_a_net() {
        let flat = ground();
        for v in [-3.0, 1.0, 5.0] {
            let uv = Point2::new(0.0, v);
            for teeth in [false, true] {
                let net = toothed(teeth);
                for (s, uv) in [
                    ([&net, &flat], [uv, Point2::ORIGIN]),
                    ([&flat, &net], [Point2::ORIGIN, uv]),
                ] {
                    let proved = alone(s, &crossing(uv), 0.125, RES).is_some();
                    assert_eq!(proved, !teeth, "{v} {teeth}");
                }
            }
        }
    }

    /// The sectors about a crossing keep the same slope on every copy: that of the five turns of the
    /// teeth (8, 16, 40, 64 and 32 times `d`) at least.
    #[test]
    fn a_node_s_slope_counts_the_creases_on_every_copy() {
        let (net, flat) = (toothed(true), ground());
        let e = Extent2d::from_bounds(-1.0, -10.0, 1.0, 10.0).unwrap();
        let g = Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap();
        let slope = |v: f64| {
            let end = crossing([Point2::new(0.0, v), Point2::ORIGIN]);
            Sectors::of([&net, &flat], [&e, &g], &end, 0.125, 0.1).map(|s| s.slope)
        };
        let own = slope(1.0).unwrap();
        assert!(own >= 160.0 / 64.0, "{own}");
        for v in [-3.0, 5.0] {
            assert!((slope(v).unwrap() - own).abs() < 1e-6 * own, "{v}");
        }
    }

    /// The place where one copy meets the next is a crease: smooth here, and a ridge where the net
    /// closes at an angle.
    #[test]
    fn the_join_of_two_copies_is_a_crease() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let over = |v: f64| Extent2d::from_bounds(0.2, v - 0.01, 0.4, v + 0.01).unwrap();
        let smooth = toothed(false);
        // a tent: y runs out to 1 and back on the other side of z = 0, closing at a right angle
        let row = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0], [1.0, -1.0], [0.0, 0.0]];
        let points = [0.0, 1.0]
            .iter()
            .flat_map(|x| row.map(|[y, z]| [*x, y, z]))
            .collect();
        let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let ring = NurbsSurface::new(us, vs, Net::new(2, 5, points).unwrap(), None).unwrap();
        let ring = Surface::Nurbs(Arc::new(ring.with_period(ParamAxis::V).unwrap()));
        let toward = Vec3::new(0.0, 1.0, 0.0);
        for v in [-4.0, 0.0, 4.0, 8.0] {
            let jump = corner::creased(&smooth, over(v), up, f64::INFINITY).unwrap();
            assert!(jump < 1e-9, "{v}: {jump}");
            // over the plane across y each side's height leaves at 45 degrees: 2 between them
            let jump = corner::creased(&ring, over(v), toward, 1e-3).unwrap();
            assert!((2.0..2.0 + 1e-6).contains(&jump), "{v}: {jump}");
        }
    }

    /// Where two of a cylinder's arcs meet its curvature is read as closely as anywhere: each arc
    /// by itself, though their second partials differ there (row PF7255).
    #[test]
    fn a_curvature_across_two_arcs_is_the_cylinder_s() {
        let s = roller(1.0);
        for turn in 0..4 {
            let uv = Point2::new(f64::from(turn) * core::f64::consts::FRAC_PI_2, 0.3);
            let t = turn_of(&s, uv);
            let bx = ball_box(&s, uv, 1e-5).unwrap();
            let [h11, h12, h22] = hessian_in_pieces(&s, bx, [1; 2], t).unwrap();
            let sum = h11 + h22;
            assert!((sum.lo.abs() - 1.0).abs() < 1e-3 && (sum.hi.abs() - 1.0).abs() < 1e-3);
            assert!(h12.mag() < 1e-3, "{h12:?}");
        }
    }

    fn turn_of(s: &Surface, uv: Point2) -> [Vec3; 3] {
        let t = turn(s, uv).unwrap();
        let e1 = Vec3::from(t.su.normalized().unwrap());
        [e1, t.n.cross(e1), t.n]
    }

    /// The cylinder of radius 1 along x, its axis at height `h`.
    fn roller(h: f64) -> Surface {
        let f = Frame::new(
            Point3::new(0.0, 0.0, h),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    fn on_ground(b: &Surface, be: &Extent2d, at: Point3) -> Option<(TouchEnd, Contact)> {
        touch_end(
            [&ground(), b],
            [&plane_extent(), be],
            at,
            1e-5,
            RES,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn turn_extent() -> Extent2d {
        Extent2d::from_bounds(0.0, -5.0, core::f64::consts::TAU, 5.0).unwrap()
    }

    #[test]
    fn a_cylinder_resting_on_a_plane_touches_it_along_an_undecided_line() {
        let at = Point3::new(0.3, 2e-6, 1e-7);
        let (t, c) = on_ground(&roller(1.0), &turn_extent(), at).unwrap();
        // Within the reach of the line of contact (y = 0, z = 0), on the plane.
        assert!(t.point.y.abs() < 1e-5 && t.point.z.abs() < 1e-9, "{t:?}");
        assert!((t.point.x - 0.3).abs() < 1e-5);
        // The reach covers the square: its size past the point's distance from its middle.
        assert!((t.err - 1e-5 - (t.point - at).length()).abs() < 1e-18);
        assert_eq!(t.swapped().swapped(), t);
        // Semi-definite: one curvature is zero, which no enclosure proves.
        assert_eq!(c, Contact::Undecided);
    }

    #[test]
    fn a_sphere_resting_on_a_plane_is_a_point_contact() {
        // Radius 1 about (3, 2, 1), its axis along x so that the contact is off its poles.
        let f = Frame::new(
            Point3::new(3.0, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
        let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (t, c) = on_ground(&ball, &e, Point3::new(3.0 + 2e-6, 2.0 - 1e-6, 0.0)).unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        assert_eq!(c, Contact::Point);
    }

    /// A sphere resting on the plane at its seam (its `u = 0` meridian through the contact):
    /// the tangency Newton finds lies on the seam within its rounding, on either side of it.
    /// One a period on is the same point; it is kept in the extent and the contact proved
    /// (row PF2510: a cylinder's seam tangency found at `u = -6e-14` was refused outside its
    /// extent `[0, 2 pi r]`). Main refused some of these squares.
    #[test]
    fn a_contact_on_a_sphere_s_seam_is_found_on_either_side_of_it() {
        // Radius 1 about (3, 2, 1), its axis along y and its seam (x axis) pointing down.
        let f = Frame::new(
            Point3::new(3.0, 2.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
        let e = Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU, 1.0).unwrap();
        for k in -20..=20 {
            let at = Point3::new(3.0 + f64::from(k) * 1e-7, 2.0 + 3e-7, 0.0);
            let (t, c) = on_ground(&ball, &e, at).unwrap_or_else(|| panic!("{k}: no contact"));
            assert!(e.contains_point(t.uv[1], 0.0), "{t:?}");
            assert!(
                (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
                "{t:?}"
            );
            assert_eq!(c, Contact::Point);
        }
    }

    #[test]
    fn a_saddle_crosses_its_tangent_plane() {
        // z = (x - 3)(y - 2) over [2, 4] x [1, 3]: a bilinear patch is an exact saddle.
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [2.0, 1.0, 1.0],
                [2.0, 3.0, -1.0],
                [4.0, 1.0, -1.0],
                [4.0, 3.0, 1.0],
            ],
        )
        .unwrap();
        let saddle = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (t, c) = on_ground(&saddle, &e, Point3::new(3.0 + 3e-6, 2.0 + 1e-6, 0.0)).unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        assert_eq!(c, Contact::Crossing);
    }

    /// The contact is classified at the proved tangency, not over the node's reach (row
    /// PF1894, #21215 at 6). The patch `(3 + x(u), 2 + v, u v)`, `x(u) = u + 1000 u^2`, is
    /// the saddle `z = (x - 3)(y - 2)` to first order at its tangency with the ground (the
    /// origin of `u, v`), and folds at `u = -1/2000`: the square refused 1e-3 off the
    /// tangency gives a reach whose ball box crosses the fold, over which no chart is
    /// proved. The tangency's own box is far inside it: the saddle crosses.
    #[test]
    fn a_saddle_beside_a_fold_crosses_at_its_proved_tangency() {
        // u over [-1e-4, 1] as t over [0, 1]; v over [-1, 1] as s over [0, 1].
        let (u0, h, c) = (-1e-4, 1.0 + 1e-4, 1000.0);
        let x = |u: f64| u + c * u * u;
        let dx = |u: f64| 1.0 + 2.0 * c * u;
        // Quadratic Bézier controls in t of x(u(t)) and of u(t).
        let xs = [x(u0), x(u0) + 0.5 * h * dx(u0), x(u0 + h)];
        let us = [u0, u0 + 0.5 * h, u0 + h];
        let mut pts = Vec::new();
        for i in 0..3 {
            for v in [-1.0, 1.0] {
                pts.push([3.0 + xs[i], 2.0 + v, us[i] * v]);
            }
        }
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, pts).unwrap();
        let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let at = Point3::new(3.0, 2.0 + 1e-3, 0.0);
        let (t, c) = touch_end(
            [&ground(), &patch],
            [&plane_extent(), &e],
            at,
            1e-5,
            RES,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert!(
            (t.point - Point3::new(3.0, 2.0, 0.0)).length() < 1e-9,
            "{t:?}"
        );
        // The reach's ball box crosses the fold: no chart there.
        let frame = [Vec3::X, Vec3::Y, Vec3::Z];
        assert_eq!(height_hessian(&patch, t.uv[1], t.err, frame), None);
        assert_eq!(c, Contact::Crossing);
    }

    /// The saddle `z = k x y` over `|x|, |y| <= 1` in four bilinear pieces that meet at the
    /// node, the one over `x, y > 0` with the slope `bend` in place of `k`.
    fn pieced_saddle(k: f64, bend: f64) -> Surface {
        let mut pts = Vec::new();
        for x in [-1.0, 0.0, 1.0] {
            for y in [-1.0, 0.0, 1.0] {
                let k = if x > 0.0 && y > 0.0 { bend } else { k };
                pts.push([x, y, k * x * y]);
            }
        }
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 3, pts).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// Row PF7503: the four branches of a crossing node lie one in each sector its form
    /// gives, the sectors read in every knot piece that meets there. The section of the
    /// saddle `z = x y` with the ground is the two axes. A missing arm, a fifth, or two in
    /// one sector are no such four, and nor is any where one piece bends the other way:
    /// `z = -x y` there, which the piece the node is found from does not show.
    #[test]
    fn a_node_s_branches_lie_one_in_each_sector_of_every_piece() {
        let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let end = TouchEnd {
            point: Point3::new(0.0, 0.0, 0.0),
            uv: [Point2::new(0.5, 0.5), Point2::new(0.0, 0.0)],
            err: RES,
            by: RES,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        };
        let arm = |x: f64, y: f64| {
            let at = |t: f64| {
                let (x, y) = (x * t, y * t);
                let uv = Point2::new(0.5 * (x + 1.0), 0.5 * (y + 1.0));
                (uv, Point3::new(x, y, 0.0), 1e-9)
            };
            vec![at(0.0), at(1e-7), at(1e-3), at(1e-2)]
        };
        let judged = |bend: f64, arms: &[Vec<ArmPoint>]| {
            one_each(
                [&pieced_saddle(1.0, bend), &ground()],
                [&e, &plane_extent()],
                &end,
                1e-7,
                arms,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        let four = [arm(1.0, 0.0), arm(0.0, 1.0), arm(-1.0, 0.0), arm(0.0, -1.0)];
        assert!(judged(1.0, &four));
        assert!(!judged(1.0, &four[..3]), "a branch missing");
        let mut five = four.to_vec();
        five.push(arm(1.0, 0.1));
        assert!(!judged(1.0, &five), "a fifth");
        let mut twice = four.to_vec();
        twice[3] = arm(1.0, 0.1);
        assert!(!judged(1.0, &twice), "two in one sector");
        assert!(!judged(-1.0, &four), "a piece that bends the other way");
        // The same places reached at parameters far from the node's: another sheet's.
        let mut away = four;
        for (uv, _, _) in &mut away[0] {
            uv.x += 0.4;
        }
        assert!(!judged(1.0, &away), "an arm on another sheet");
    }

    /// `S(u, v) = (x(u), v, g(x(u)) v)` over `|u|, |v| <= 1` in bilinear pieces, `x = u` for
    /// `u >= 0` and `speed u` below; `g(x) = x` down to `x = bend_at`, and on from there with
    /// the slope `then`.
    fn two_speeds(speed: f64, bend_at: f64, then: f64) -> Surface {
        let mut pts = Vec::new();
        for x in [-speed, bend_at, 0.0, 1.0] {
            let g = if x < bend_at {
                bend_at + then * (x - bend_at)
            } else {
                x
            };
            pts.extend([-1.0, 1.0].map(|v| [x, v, g * v]));
        }
        let us = KnotVector::new(1, vec![-1.0, -1.0, bend_at / speed, 0.0, 1.0, 1.0]).unwrap();
        let vs = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(4, 2, pts).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()))
    }

    /// The sectors are read over a uv box that must hold the whole reach on the surface. The
    /// saddle `z = g(x) y` runs at 3/8 the speed past its knot line through the node, and
    /// `g` turns back at `x = -0.007875`, so the section with the ground has a second
    /// crossing at `x = -0.008859375`, within the reach of witnesses 0.01 out. The box made
    /// from the partials on the node's fast side is 0.02 to each side, short of `u = -0.021`
    /// where `g` turns: it shows neither the turn nor that it stops short. The join is
    /// withheld, for a `g` that goes on straight as well, whose box shows the same. Where the
    /// box holds the reach (one speed, or 0.8 of it) the turn is read, and the plain saddle's
    /// four branches are taken.
    #[test]
    fn a_node_s_sectors_are_read_over_the_whole_reach_past_a_change_of_speed() {
        let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let end = TouchEnd {
            point: Point3::ORIGIN,
            uv: [Point2::new(0.0, 0.0); 2],
            err: RES,
            by: RES,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        };
        let judged = |speed: f64, then: f64| {
            let s = two_speeds(speed, -0.007_875, then);
            let arm = |x: f64, y: f64| {
                let at = |t: f64| {
                    let (x, y) = (x * t, y * t);
                    let u = if x < 0.0 { x / speed } else { x };
                    let p = Point3::new(x, y, 0.0);
                    assert!((s.point(Point2::new(u, y)) - p).length() < 0.02);
                    (Point2::new(u, y), p, 1e-9)
                };
                vec![at(0.0), at(1e-7), at(0.01)]
            };
            one_each(
                [&s, &ground()],
                [&e, &plane_extent()],
                &end,
                1e-7,
                &[arm(1.0, 0.0), arm(0.0, 1.0), arm(-1.0, 0.0), arm(0.0, -1.0)],
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(!judged(0.375, -8.0), "a second crossing past the box");
        assert!(!judged(0.375, 1.0), "a box not shown to hold the reach");
        assert!(!judged(1.0, -8.0), "a second crossing in the box");
        assert!(!judged(0.8, -8.0), "a second crossing in the box");
        assert!(judged(1.0, 1.0));
        assert!(judged(0.8, 1.0));
        // The box alone withholds them, before any arm is looked at.
        let read = |speed: f64| {
            let s = two_speeds(speed, -0.007_875, 1.0);
            let e = [&e, &plane_extent()];
            Sectors::of([&s, &ground()], e, &end, 0.01, 0.01).is_some()
        };
        assert!(read(0.8) && !read(0.375));
    }

    /// The roof `z = max(0, u)` on a net sheared into a zigzag, `x = u + w(v)` with `w`
    /// turning between -0.1 and 0.1 at every knot: its ridge `u = 0` crosses the straight
    /// line `x = 0` once in each of its pieces. The slope of the height along that line jumps
    /// at each of them and at the knots between, and [`corner::creased`] bounds all of it.
    #[test]
    fn a_zigzag_ridge_jumps_the_slope_once_a_piece() {
        const TURNS: usize = 8;
        let vs: Vec<f64> = (0..=TURNS).map(|k| k as f64 / TURNS as f64).collect();
        let shear = |k: usize| if k.is_multiple_of(2) { -0.1 } else { 0.1 };
        let mut pts = Vec::new();
        for u in [-1.0_f64, 0.0, 1.0] {
            pts.extend((vs.iter().enumerate()).map(|(k, v)| [u + shear(k), *v, u.max(0.0)]));
        }
        let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = |v: &[f64]| [&[0.0], v, &[1.0]].concat();
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                us,
                KnotVector::new(1, ends(&vs)).unwrap(),
                Net::new(3, TURNS + 1, pts).unwrap(),
                None,
            )
            .unwrap(),
        ));
        // The height over (0, v): z = max(0, -w(v)), a tooth of slope 0.2 TURNS a piece.
        let slope = 0.2 * TURNS as f64;
        let teeth = |v: f64| {
            let t = v * TURNS as f64;
            let k = (t.floor() as usize).min(TURNS - 1);
            let w = shear(k) + (t - k as f64) * (shear(k + 1) - shear(k));
            (-w).max(0.0)
        };
        let n = 1000 * TURNS;
        let at = |i: usize| teeth(i as f64 / n as f64);
        let jumps: f64 = (1..n)
            .map(|i| (at(i + 1) - 2.0 * at(i) + at(i - 1)).abs() * n as f64)
            .sum();
        assert!(jumps > slope * TURNS as f64, "{jumps}");
        let bx = Extent2d::from_bounds(-0.5, 0.0, 0.5, 1.0).unwrap();
        let bound = corner::creased(&s, bx, Vec3::new(0.0, 0.0, 1.0), 1e-3).unwrap();
        assert!(bound >= jumps, "{bound} for {jumps}");
    }

    /// Two planes of slopes 0 and 1 that meet along a knot line: the height's slope jumps by
    /// 1 there, where the sine of the normals' turn is 0.707.
    #[test]
    fn a_ridge_s_jump_is_its_slopes_difference() {
        let pts = [-1.0_f64, 0.0, 1.0]
            .iter()
            .flat_map(|x| [[*x, 0.0, x.max(0.0)], [*x, 1.0, x.max(0.0)]])
            .collect();
        let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, pts).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()));
        let bx = Extent2d::from_bounds(-0.5, 0.0, 0.5, 1.0).unwrap();
        let jump = corner::creased(&s, bx, Vec3::new(0.0, 0.0, 1.0), 1e-3).unwrap();
        assert!((1.0..1.0 + 1e-9).contains(&jump), "{jump}");
    }

    /// At a patch's domain corner the ball's box lies mostly past the domain, where the
    /// patch's extension folds: `x(u) = u + u^2` read past `u = 0` turns back at
    /// `u = -1/2`, so the xy plane is no chart over the whole box. Cut to the domain (as a
    /// face's uv box cuts it), the chart is proved and the Hessian holds the closed form:
    /// the patch is the plane `z = y`, height Hessian `[0, 0, 0]`.
    #[test]
    fn a_ball_box_cut_to_the_domain_charts_a_patch_at_its_corner() {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // x(u) = 2 (0.5 (1 - u) u) + 2 u^2 = u + u^2, x'(u) = 1 + 2u.
        let mut pts = Vec::new();
        for x in [0.0, 0.5, 2.0] {
            for y in [0.0, 1.0] {
                pts.push([x, y, y]);
            }
        }
        let net = Net::new(3, 2, pts).unwrap();
        let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let corner = Point2::new(0.0, 0.0);
        let frame = [Vec3::X, Vec3::Y, Vec3::Z];
        let domain = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let bx = ball_box(&patch, corner, 0.5).unwrap();
        assert!(bx.min().x < -0.5, "{bx:?}");
        assert_eq!(height_hessian(&patch, corner, 0.5, frame), None);
        let h = height_hessian_over(&patch, bx.intersect(domain).unwrap(), frame).unwrap();
        for got in h {
            assert!(
                got.lo <= 0.0 && 0.0 <= got.hi && got.hi - got.lo < 1e-9,
                "{h:?}"
            );
        }
    }

    #[test]
    fn a_lifted_cylinder_and_a_crossing_plane_are_no_contact() {
        let at = Point3::new(0.3, 0.0, 0.0);
        assert_eq!(
            on_ground(&roller(1.0 + 3.0 * RES), &turn_extent(), at),
            None
        );
        let (s, c) = fmath::sin_cos(10f64.to_radians());
        let tilted = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, -s, c),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        assert_eq!(on_ground(&tilted, &plane_extent(), at), None);
    }

    /// On a cone of radius about 50 with `u` in turns and `v` its height, the parameters are
    /// square and `u` is stretched about 280 times more than `v`. The box holding the points
    /// within 2 mm spans `2 x 2 x 2` over each stretch, the first order ellipse's box twice
    /// over (row `PF2297`): an eighth of a radian round the axis, over which the tangent plane
    /// is a chart and the height's Hessian is enclosed. A square of the least stretch's side
    /// spanned more than a turn in `u`, where no plane is a chart.
    #[test]
    fn a_cone_s_ball_box_is_as_narrow_in_its_angle_as_its_radius_makes_it() {
        let cone = Surface::Cone(
            Cone::new(
                Frame::WORLD,
                Length::from_mm(50.0),
                fmath::atan(0.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let at = Point2::new(0.3, 0.0);
        let t = turn(&cone, at).unwrap();
        let (su, sv) = (t.su.length(), t.sv.length());
        assert!(t.su.dot(t.sv).abs() < 1e-9 && su > 250.0 * sv, "{su} {sv}");
        let bx = ball_box(&cone, at, 2.0).unwrap();
        let (wu, wv) = (bx.x_length(), bx.y_length());
        assert!((wu - 8.0 / su).abs() < 1e-12, "{bx:?}");
        assert!((wv - 8.0 / sv).abs() < 1e-12, "{bx:?}");
        assert!(8.0 / sv > 1.0);
        let e1 = Vec3::from(t.su.normalized().unwrap());
        let frame = [e1, t.n.cross(e1), t.n];
        assert!(height_hessian(&cone, at, 2.0, frame).is_some());
    }
}
