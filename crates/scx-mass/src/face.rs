// Written for solidcorex. Apache-2.0.
//! One face's boundary integral, the pin's method (`boundary_properties`): Green's theorem in
//! the face's uv turns `∫∫ F du dv` into `∮ -G(u, v) du` with `G(u, v) = ∫_base^v F(u, s) ds`
//! and `base` the loops' lowest `v`, or the break line it is a rounding below
//! ([`base_v`]).
//!
//! - The outer integral runs over each trim piece by the 7-point Kronrod rule, split at the
//!   trim's own knots and where it crosses a break line of the surface; the inner one by the
//!   15-point rule (a span at most [`SHORT`] of the face's `v` range by the 3-point one, its
//!   error the same two rules' difference and rounding), split at the surface's `v` breaks inside `(base, v)`. Both are held to a
//!   tenth of the accuracy asked.
//! - On a plane both levels are polynomial: the inner integrand of degree 3 at most in `v`,
//!   and along a straight piece (a segment, a line, a NURBS of degree 1 with no weights) the
//!   outer one of degree 4 at most in `t`. Each takes one piece of the 3-point Gauss rule,
//!   exact to degree 5 ([`G3`], the pin's `polynomial_iso_lines` and `gauss3_integrate`,
//!   #23863). scx's planes are unbounded and its faces have no thickness, so the pin's
//!   domain and thickness conditions do not arise.
//! - Where `du/dt` is exactly zero (a seam, a meridian) the integrand is zero and the inner
//!   integral is not taken.
//! - The integrand carries `du/dt`, which beside a sphere's pole or a cone's apex may do all its
//!   turning between two nodes. `u`'s run over a piece is known from the piece's ends, so off a
//!   plane each piece's own sum of `du/dt` is held to it ([`Travel`], PF8596).
//! - The outer loop runs counter-clockwise in uv seen from the front and the inner loops
//!   clockwise (`scx_brep::record`), so the sum is the integral over the face, its
//!   orientation the natural normal's `S_u x S_v`.
//! - A use's pcurve runs over the edge's interval, min to max, whatever the use's sense; a
//!   reversed use is integrated over the same interval and negated.
//! - Consecutive pieces of a loop meet where the next starts: a pole (a point use) is
//!   closed by the straight path between the pcurves either side, along the pole's line;
//!   a jump by whole periods (a loop crossing a seam) is no path at all, the seam's `du`
//!   being zero. A gap left after that is closed by a straight path ([`join`]); where
//!   either use has a recorded accuracy, the corner also gets its fan of the gap closure
//!   ([`crate::closure`]), and each such use its strip.
//! - Each face is integrated about its own reference ([`reference`]), so its subdivision and
//!   rounding depend on the face alone; the caller shifts the result.
//! - A face crossing twelve or more of its surface's `v` breaks is taken in bands between them
//!   ([`crate::bands`]): `base` is then the floor of the piece's own band, and each band's full
//!   height under the trims is integrated once along `u`, not at every sample above it.
//! - A trim beside a pole turns `u` half a round in about its distance from it, and its own `u`
//!   there is known no better than the coordinates' rounding over that distance. `G` from a base
//!   far off is a whole meridian's flux, so it carries that rounding into the integral, however
//!   fine the steps. Where that is over the accuracy asked, `G` beside a pole over the trims is taken
//!   from it ([`pole_over`]): it goes to nothing with the distance, and the turn no longer counts
//!   (PF11784). Beside a pole under them it does from the lowest trim already.

use scx_brep::pcurve::gap_work;
use scx_brep::{EdgeShape, Entity, Face, FaceId, UseGeom};
use scx_curve::{Chart, Curve, Curve2, OnChart};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::eft::two_sum_error;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary as Side, NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Definition, GapError, IsoU, NetProof, Short, Surface, SurfaceJets, pcurve_edge_gap,
};
use std::collections::VecDeque;
use std::sync::Arc;

use crate::bands::Bands;
use crate::breaks::{
    Dir, Extent, SHORT, base_v, cell_lines, cell_lines_paid, crossing_samples, crossings,
    curve_breaks, excursions, in_span, short_spans, strip_lines, surface_breaks,
};
use crate::closure::{self, EdgeRail, FaceRail, Strip};
use crate::enclose::{BLOCK, Toll, numbers, span_area, walked};
use crate::error::{MassDefect, MassError, MassUnsupported};
use crate::hidden::{At, Least, Over, search};
use crate::integrand::{Set, monomial};
use crate::kronrod::{
    self, Fail, G3, K3, K5, K7, K15, MAX_COMPONENTS, Meter, Nodes, Noise, Rule, Tol, Travel,
};
use crate::narrow::{self, Reading};
use crate::patch::short_of;
use crate::rounding::{gamma, larger};
use crate::turn::{self, End, One, Watch};

/// The samples a piece is read at to find its crossings, its extent and its length.
const SAMPLES: u32 = 16;

/// The most golden sections a trim is looked at by about a sample for how near it passes a pole: past
/// a double's digits the two ends are one.
const SECTIONS: u32 = 75;

/// The part of a range a golden section keeps.
const GOLDEN: f64 = 0.618_033_988_749_894_9;

/// A face's integral about its reference: [`Set`]-ordered values and error estimates.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceIntegral {
    pub(crate) reference: Point3,
    pub(crate) value: [f64; MAX_COMPONENTS],
    pub(crate) error: [f64; MAX_COMPONENTS],
    /// What the edges' standing off the surface may move the area by ([`crate::Mass::area_edges`]);
    /// zero for a set with no area.
    pub(crate) edges: f64,
    /// Whether every gap the closure rests on is proved ([`crate::Mass::gaps_proved`]).
    pub(crate) gaps_proved: bool,
    /// The area of the strips between the trims and the edges, each as wide as its gap is recorded
    /// or was seen ([`crate::axial::strip_area`]).
    pub(crate) strips: f64,
    /// [`Owed::StripArea`] where a strip's area error is no bound ([`crate::Mass::area_owed`]).
    pub(crate) area_owed: Option<Owed>,
    /// [`Owed::ScxRetry`] where [`integrate`]'s second attempt made the integral:
    /// the first gave up (`StepControl`) and the face was integrated again on looser terms.
    pub(crate) owed: Option<Owed>,
}

impl scx_brep::op::Weigh for FaceIntegral {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// What a piece of a loop runs along.
#[derive(Clone, Copy)]
pub(crate) enum Path<'a> {
    /// A pcurve, forward or negated.
    Curve {
        curve: &'a Curve2,
        sign: f64,
        /// The same use before [`local_trim`], only on the edge's own interval.
        original: Option<&'a UseGeom>,
    },
    /// A straight path `a + t d`, `t` in `[0, 1]`.
    Segment { a: Point2, d: Vec2 },
}

/// A piece of a loop: a path over `[lo, hi]`.
#[derive(Clone, Copy)]
pub(crate) struct Piece<'a> {
    pub(crate) path: Path<'a>,
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    /// The edge to close onto, for a use with a recorded accuracy.
    pub(crate) strip: Option<Strip<'a>>,
}

/// A corner between two consecutive pieces, at least one with a recorded accuracy.
#[derive(Clone, Copy)]
pub(crate) struct Corner<'a> {
    pub(crate) from: Piece<'a>,
    pub(crate) to: Piece<'a>,
}

impl Piece<'_> {
    /// The gap is measured against the original surface and edge. Undo the exact change of
    /// frame for this search alone, on precisely the interval that supplied the moved trim.
    /// The surface's gap search still checks the chart, parameter shift and spline itself.
    fn for_gap(&self) -> Self {
        if let Path::Curve {
            original: Some(UseGeom::Pcurve { curve, interval }),
            sign,
            ..
        } = self.path
            && self.lo == interval.min()
            && self.hi == interval.max()
        {
            return Self {
                path: Path::Curve {
                    curve,
                    sign,
                    original: None,
                },
                ..*self
            };
        }
        *self
    }

    /// The point and the derivative along the loop's direction at `t`.
    fn at(&self, t: f64) -> (Point2, Vec2) {
        match self.path {
            Path::Curve { curve, sign, .. } => {
                let j = curve.jet::<1>(t, Approach::Above);
                let [d] = j.d;
                (j.point, d * sign)
            }
            Path::Segment { a, d } => (a + d * t, d),
        }
    }

    /// The derivative in the path's own parameter at `t`, read from `side`.
    fn slope(&self, t: f64, side: Approach) -> Vec2 {
        match self.path {
            Path::Curve { curve, .. } => {
                let [d] = curve.jet::<1>(t, side).d;
                d
            }
            Path::Segment { d, .. } => d,
        }
    }

    /// The sign the path's derivative is taken with: a negated pcurve's `-1`.
    fn sign(&self) -> f64 {
        match self.path {
            Path::Curve { sign, .. } => sign,
            Path::Segment { .. } => 1.0,
        }
    }

    /// Whether the path is affine in its parameter between its breaks: a straight path, a
    /// line, or a NURBS curve of degree 1 with no weights (the pin's `straight`).
    fn straight(&self) -> bool {
        match self.path {
            Path::Segment { .. }
            | Path::Curve {
                curve: Curve2::Line(_),
                ..
            } => true,
            Path::Curve {
                curve: Curve2::Nurbs(c),
                ..
            } => c.degree() == 1 && c.weights().is_none(),
            Path::Curve { .. } => false,
        }
    }

    /// Pays for [`Piece::read`] of the path cut in `pieces`.
    fn pay_read(&self, pieces: usize, meter: &mut Meter<'_>) -> Result<(), Fail> {
        match self.path {
            Path::Curve { curve, .. } => narrow::pay_trim(curve, pieces, meter),
            Path::Segment { .. } => Ok(()),
        }
    }

    /// How the path is read over a piece of it, on a face of `extent` in uv, to lose no more than
    /// `share` ([`narrow::trim`]).
    fn read(
        &self,
        range: (f64, f64),
        (extent, share): (Vec2, f64),
        meter: &mut Meter<'_>,
    ) -> Result<Reading<Curve2>, Fail> {
        match self.path {
            Path::Curve { curve, .. } => narrow::trim(curve, range, (extent, share), meter),
            Path::Segment { .. } => Ok(Reading::AsIs(0.0)),
        }
    }

    /// `near`, one of its pieces counted from its start and `length` long, run as the piece is.
    fn along<'c>(&self, near: &'c Curve2, length: f64) -> Piece<'c> {
        Piece {
            path: Path::Curve {
                curve: near,
                sign: self.sign(),
                original: None,
            },
            lo: 0.0,
            hi: length,
            strip: None,
        }
    }

    fn point(&self, t: f64) -> Point2 {
        match self.path {
            Path::Curve { curve, .. } => curve.point(t),
            Path::Segment { a, d } => a + d * t,
        }
    }

    /// The parameter where the loop enters the piece, and where it leaves it.
    pub(crate) fn params(&self) -> (f64, f64) {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => (self.hi, self.lo),
            _ => (self.lo, self.hi),
        }
    }

    /// The size the piece's points are summed from, where it is a conic: [`conic_size`].
    fn build(&self) -> f64 {
        match self.path {
            Path::Curve { curve, .. } => conic_size(curve),
            Path::Segment { .. } => 0.0,
        }
    }

    /// As [`Self::build`], for the point's `u` and for its `v`: [`conic_sizes`].
    fn builds(&self) -> [f64; 2] {
        match self.path {
            Path::Curve { curve, .. } => conic_sizes(curve),
            Path::Segment { .. } => [0.0; 2],
        }
    }

    /// Where the loop enters the piece.
    pub(crate) fn start(&self) -> Point2 {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => self.point(self.hi),
            _ => self.point(self.lo),
        }
    }

    /// Where the loop leaves it.
    pub(crate) fn end(&self) -> Point2 {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => self.point(self.lo),
            _ => self.point(self.hi),
        }
    }

    /// Tells `bands` that the piece passes from one band to another at `t`, as `t` rises.
    fn pass(&self, bands: &mut Bands, (from, to): (usize, usize), t: f64) {
        if from == to {
            return;
        }
        let q = self.point(t);
        let off = point_rounding(q, self.build());
        // The loop runs a reversed use the other way, so it leaves a band where `t` enters it.
        let reversed = matches!(self.path, Path::Curve { sign, .. } if sign < 0.0);
        let (from, to) = if reversed { (to, from) } else { (from, to) };
        bands.pass(from, to, q.x, off);
    }

    /// A bound of how far the rounding of the path's `u` at `lo` and `hi`, and of its
    /// derivative at the `nodes` between them, can part `u`'s run from the derivative's sum.
    fn run_rounding(&self, build: f64, (lo, hi): (f64, f64), nodes: Nodes<'_>) -> f64 {
        let plain = |t: f64| point_rounding(self.point(t), build);
        let own = plain(lo) + plain(hi);
        match self.path {
            Path::Curve {
                curve: Curve2::OnChart(c),
                ..
            } => own + ChartNoise::run(c, (lo, hi), nodes),
            Path::Curve {
                curve: Curve2::Nurbs(c),
                ..
            } => own + derivative_rounding(c, lo, hi) * (hi - lo),
            _ => own,
        }
    }

    /// Whether `t` is one of the path's own spline's knots: what is read there is the next span.
    fn ends_at(&self, t: f64) -> bool {
        let Path::Curve { curve, .. } = self.path else {
            return false;
        };
        let has = |knots: &[f64]| knots.binary_search_by(|k| k.total_cmp(&t)).is_ok();
        match curve {
            Curve2::Nurbs(n) => has(n.knots()),
            Curve2::OnChart(c) => matches!(c.curve(), Curve::Nurbs(n) if has(n.knots())),
            _ => false,
        }
    }

    /// Its own breaks inside `(lo, hi)`.
    fn breaks(&self) -> Vec<f64> {
        match self.path {
            Path::Curve { curve, .. } => curve_breaks(curve, self.lo, self.hi),
            Path::Segment { .. } => Vec::new(),
        }
    }
}

/// The surface's periods: `u`, then `v`.
type Periods = (Option<f64>, Option<f64>);

/// A face's boundary as its integral reads it ([`pieces`]).
pub(crate) struct Boundary<'a> {
    pub(crate) pieces: Vec<Piece<'a>>,
    /// The corners closed by a fan.
    pub(crate) corners: Vec<Corner<'a>>,
    /// The joins along `v` alone that no piece runs, their lengths in `v` summed: `du` is zero
    /// there, so the integral has nothing to read, but the boundary does run along them.
    pub(crate) unread: f64,
}

/// `x` less the whole multiple of `period` nearest it.
fn reduce(x: f64, period: Option<f64>) -> f64 {
    match period {
        Some(p) => x - (x / p).round() * p,
        None => x,
    }
}

/// The surface's pole over all the trims, whose highest is at `top`, if one passes so close by it
/// that the rounding of its own `u` there is over the accuracy `held`: `u` is an angle about the pole
/// read from coordinates of the size `far`, so it rounds at theirs over the distance. A trim through a
/// pole is not beside it: the loop ends there and starts anew. Nor is one farther off than a sample's
/// step of the face's `size`: its turn is spread over the samples like any other, and where the
/// accuracy asked is about the rounding itself the band to the pole would only add its own.
///
/// Whether it is named moves only where the work falls ([`crate::bands`]).
// perf: with a curved trim alone: a net's two end rows, and on a surface with a pole a point at each
// of the trim's samples, more only where it may come near the pole between two of them.
fn pole_over(
    surface: &Surface,
    pieces: &[Piece<'_>],
    sampled: &[(Vec<(f64, Point2)>, f64)],
    top: f64,
    (far, size, held): (f64, f64, f64),
    meter: &mut Meter<'_>,
) -> Result<Option<f64>, Fail> {
    let near = (gamma(PCURVE_ROUNDINGS) * far / held).min(size / f64::from(SAMPLES));
    if pieces.iter().all(Piece::straight) {
        return Ok(None);
    }
    if let Some(net) = net_of(surface) {
        let row = net.knot_vector(ParamAxis::U).point_count();
        let across = net.knot_vector(ParamAxis::V).degree() + 1;
        meter.charge_aside(2 * row.saturating_mul(across) as u64)?;
    }
    for (v, point) in pole_points(surface).into_iter().flatten() {
        if v < top {
            continue;
        }
        for (p, (pts, _)) in pieces.iter().zip(sampled) {
            if !p.straight() && beside_pole(surface, p, pts, point, near, meter)? {
                return Ok(Some(v));
            }
        }
    }
    Ok(None)
}

/// The path of a ball's collapsed edge that runs level beside its pole, on the pole's own line: the
/// edge is that point, however far off its pcurve was laid (a Boolean lays it through a vertex that
/// stands within the resolution of the pole, and the disc between them is the face's). `None` where it
/// is on the line.
///
/// Only where the edge's vertex is within its own accuracy, no less than the body's resolution, of the
/// pole: a short piece of any level line is collapsed too, and has nothing to do with a pole. No other
/// surface: a net can narrow under the resolution at an end that is no pole, and such an end stays where
/// it is.
fn on_the_pole<'a>(
    face: Face<'_>,
    vertex: scx_brep::Vertex<'_>,
    p: &Piece<'a>,
) -> Option<Piece<'a>> {
    let Surface::Sphere(ball) = face.surface() else {
        return None;
    };
    let (s, e) = (p.start(), p.end());
    if s.y != e.y || s.x == e.x {
        return None;
    }
    let at = vertex.point();
    let own = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let far = at.x.abs().max(at.y.abs()).max(at.z.abs());
    let reach = face.resolution()?.zone().mm().max(own) + rounding_of_copies(far).mm();
    let [low, high] = ball.poles();
    let pole = if s.y < 0.5 * (low.v + high.v) {
        low
    } else {
        high
    };
    (pole.v != s.y && pole.point.distance(at) <= reach).then_some(Piece {
        path: Path::Segment {
            a: Point2::new(s.x, pole.v),
            d: Vec2::new(e.x - s.x, 0.0),
        },
        lo: 0.0,
        hi: 1.0,
        strip: None,
    })
}

/// The `v` and the place of each of the surface's collapsed `v` lines.
fn pole_points(surface: &Surface) -> [Option<(f64, Point3)>; 2] {
    if let Some(net) = net_of(surface) {
        let (lo, hi) = ends_of(net, ParamAxis::V);
        let (u, _) = ends_of(net, ParamAxis::U);
        return [(Side::VMin, lo), (Side::VMax, hi)].map(|(side, v)| {
            (surface.collapsed_side(side)).then(|| (v, surface.point(Point2::new(u, v))))
        });
    }
    surface.pole_lines().map(|p| p.map(|p| (p.v, p.point)))
}

/// Whether the piece `p`, read at `pts`, comes within `near` of the `pole` without running into it.
/// About each sample nearer than its neighbours it is looked at between them too: a screen for where to
/// take the flux from, no proof. A pass it misses leaves the same integral, from the farther base.
fn beside_pole(
    surface: &Surface,
    p: &Piece<'_>,
    pts: &[(f64, Point2)],
    pole: Point3,
    near: f64,
    meter: &mut Meter<'_>,
) -> Result<bool, Fail> {
    let away = |t: f64| surface.point(p.point(t)).distance(pole);
    meter.charge_aside(pts.len() as u64)?;
    let reads: Vec<(f64, f64)> = (pts.iter())
        .map(|(t, q)| (*t, surface.point(*q).distance(pole)))
        .collect();
    let within = |d: f64| 0.0 < d && d <= near;
    if reads.iter().any(|(_, d)| within(*d)) {
        return Ok(true);
    }
    for (i, &(at, d)) in reads.iter().enumerate() {
        let beside = [i.checked_sub(1), Some(i + 1)].map(|j| j.and_then(|j| reads.get(j)).copied());
        let [below, above] = beside.map(|x| x.unwrap_or((at, d)));
        if [below.1, d, above.1].contains(&0.0) || below.1 < d || above.1 < d {
            continue;
        }
        // The least distance about a sample nearer than its neighbours, by golden sections.
        let (mut a, mut b) = (below.0, above.0);
        let place = |a: f64, b: f64, part: f64| a + (b - a) * part;
        let (mut s, mut t) = (place(a, b, 1.0 - GOLDEN), place(a, b, GOLDEN));
        meter.charge_aside(2)?;
        let (mut ds, mut dt) = (away(s), away(t));
        for _ in 0..SECTIONS {
            if within(ds) || within(dt) {
                return Ok(true);
            }
            // A trim that ran no farther than twice its chord between the two would come no nearer.
            meter.charge_aside(2)?;
            let (p, q) = (surface.point(p.point(a)), surface.point(p.point(b)));
            if p.distance(pole) + q.distance(pole) - 2.0 * p.distance(q) > 2.0 * near {
                break;
            }
            meter.charge_aside(1)?;
            if ds < dt {
                (b, t, dt) = (t, s, ds);
                s = place(a, b, 1.0 - GOLDEN);
                ds = away(s);
            } else {
                (a, s, ds) = (s, t, dt);
                t = place(a, b, GOLDEN);
                dt = away(t);
            }
        }
    }
    Ok(false)
}

/// The path that closes a loop from `from` (where a piece ends) to `to` (where the next
/// starts), once whole periods are dropped: none where it runs along `v` alone, whose `du`
/// is zero. Exact pcurves meet at their vertex, so this closes only a pole and the rounding
/// of a pcurve's end. A use with a recorded accuracy is closed onto its edge's curve by
/// [`crate::closure`], with a fan at this corner ([`pieces`] records it).
fn join<'a>(from: Point2, to: Point2, periods: Periods) -> (Vec2, Option<Piece<'a>>) {
    let gap = to - from;
    let d = Vec2::new(reduce(gap.x, periods.0), reduce(gap.y, periods.1));
    let piece = (d.x != 0.0).then_some(Piece {
        path: Path::Segment { a: from, d },
        lo: 0.0,
        hi: 1.0,
        strip: None,
    });
    (d, piece)
}

/// With the seam removed, a spherical face can have a whole pole as
/// a loop of just one point. There are no neighbouring pcurves to
/// join, but the boundary in the unit sphere chart still runs once
/// along that parallel, keeping the domain to the left. Omitting both
/// such loops loses the flux of a whole sphere. Ordinary interior
/// point contacts, and poles already on a trim, add no such turn.
pub(crate) fn pole_turn(face: Face<'_>, lp: scx_brep::Loop<'_>) -> Option<(Point2, Vec2)> {
    let mut uses = lp.uses();
    if uses.len() != 1 || !matches!(face.surface(), Surface::Sphere(_)) {
        return None;
    }
    let u = uses.next()?;
    let (UseGeom::Point(p), EdgeShape::Collapsed) = (u.geom(), u.edge().shape()) else {
        return None;
    };
    // Sphere::domain is periodic with period one in u, v in [0,1].
    match p.y {
        0.0 => Some((Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0))),
        1.0 => Some((Point2::new(1.0, 1.0), Vec2::new(-1.0, 0.0))),
        _ => None,
    }
}

/// Whether `face` meets another face, or itself, along an edge: two boundaries that are each
/// stored to the rounding of their coordinates, and no closer to each other than that.
pub(crate) fn meets(face: Face<'_>) -> bool {
    let along = |u: scx_brep::Use<'_>| matches!(u.edge().shape(), EdgeShape::Curve { .. });
    face.uses().any(along)
}

/// How far a neighbour's boundary may stand off `face`'s because each is stored to the rounding
/// of its coordinates, times that boundary's length: the area that may be open between them.
/// An estimate, no bound (row PF10375): the length is that of [`SAMPLES`] chords a piece and the
/// farthest coordinate the largest read at their ends, and between two reads either may be more.
/// The coordinates' rounding only; a wider gap has a record, which the face's integral reads.
/// Its evaluations are charged, a piece's before they are made, and the stop flag is asked.
pub(crate) fn rim(face: Face<'_>, meter: &mut Meter<'_>) -> Result<f64, MassError> {
    let at = Entity::from(face.id());
    let surface = face.surface();
    let domain = surface.domain();
    let periods = (domain.u.period(), domain.v.period());
    let boundary = pieces_over(face, periods, &[], strip, |_| Ok(()))?;
    let (mut far, mut length) = (0.0_f64, 0.0);
    for p in &boundary.pieces {
        meter
            .charge_aside(u64::from(SAMPLES) + 1)
            .map_err(|f| fail(at, f))?;
        let mut last: Option<Point3> = None;
        for i in 0..=SAMPLES {
            let t = p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(SAMPLES);
            let here = surface.point(p.point(t));
            far = far.max((here - Point3::ORIGIN).length());
            length += last.map_or(0.0, |l| (here - l).length());
            last = Some(here);
        }
    }
    Ok(far * gamma(ORIGIN_ROUNDINGS) * length)
}

/// The face's loops as pieces, joined; refuses the windings the integral cannot close. The
/// trims are the face's own, or `trims`' where one is moved ([`local_trims`]). `count` is told of
/// each use before it is taken up and of each two ends before they are read, and its error ends the
/// walk. `strip` gives what a use is closed onto, which walks its edge's uses and all points of its
/// curve, uncounted.
fn pieces_over<'a>(
    face: Face<'a>,
    periods: Periods,
    trims: &'a [Option<Curve2>],
    strip: impl Fn(scx_brep::Use<'a>) -> Option<Strip<'a>>,
    mut count: impl FnMut(usize) -> Result<(), MassError>,
) -> Result<Boundary<'a>, MassError> {
    let mut trims = trims.iter();
    let id = face.id();
    let mut out = Vec::new();
    let mut corners = Vec::new();
    let mut unread = 0.0;
    let mut net_u = 0.0;
    for lp in face.loops() {
        if let Some((a, d)) = pole_turn(face, lp) {
            out.push(Piece {
                path: Path::Segment { a, d },
                lo: 0.0,
                hi: 1.0,
                strip: None,
            });
            net_u += d.x;
            continue;
        }
        let mut curves: Vec<Piece<'_>> = Vec::new();
        for u in lp.uses() {
            count(1)?;
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let moved = trims.next().and_then(Option::as_ref);
            let original = moved.and_then(|_| match u.edge().shape() {
                EdgeShape::Curve { interval: over, .. } if over == interval => Some(u.geom()),
                _ => None,
            });
            let piece = Piece {
                path: Path::Curve {
                    curve: moved.unwrap_or(curve),
                    original,
                    sign: match u.sense() {
                        Sense::Forward => 1.0,
                        Sense::Reversed => -1.0,
                    },
                },
                lo: interval.min(),
                hi: interval.max(),
                strip: strip(u),
            };
            let level = match u.edge().shape() {
                EdgeShape::Collapsed => on_the_pole(face, u.start(), &piece),
                EdgeShape::Curve { .. } => None,
            };
            curves.push(level.unwrap_or(piece));
        }
        let (mut wind_u, mut wind_v) = (0.0, 0.0);
        for (i, p) in curves.iter().enumerate() {
            count(2)?;
            let next = curves.get((i + 1) % curves.len()).unwrap_or(p);
            let (s, e) = (p.start(), p.end());
            let (d, closing) = join(e, next.start(), periods);
            wind_u += (e.x - s.x) + d.x;
            wind_v += (e.y - s.y) + d.y;
            out.push(*p);
            if closing.is_none() {
                unread += d.y.abs();
            }
            out.extend(closing);
            if p.strip.is_some() || next.strip.is_some() {
                corners.push(Corner {
                    from: *p,
                    to: *next,
                });
            }
        }
        if let Some(pv) = periods.1
            && wind_v.abs() > 0.5 * pv
        {
            return Err(MassError::Unsupported(MassUnsupported::VWrap { face: id }));
        }
        net_u += wind_u;
    }
    if let Some(pu) = periods.0
        && net_u.abs() > 0.5 * pu
    {
        return Err(MassError::Unsupported(MassUnsupported::NetWinding {
            face: id,
        }));
    }
    Ok(Boundary {
        pieces: out,
        corners,
        unread,
    })
}

/// The face's loops as pieces, its trims read in the world ([`pieces_over`]).
pub(crate) fn pieces(face: Face<'_>, periods: Periods) -> Result<Boundary<'_>, MassError> {
    pieces_over(face, periods, &[], strip, |_| Ok(()))
}

/// The paths of the face's loops and of their joins alone, with the same windings refused: no strip
/// is made, so no edge's curve is read. What is counted is paid before a refusal too.
fn paths<'a, P: FnMut(u64) -> Result<(), MassError>>(
    face: Face<'a>,
    periods: Periods,
    toll: &mut Toll<'_, P>,
) -> Result<Vec<Piece<'a>>, MassError> {
    let read = pieces_over(face, periods, &[], |_| None, |n| toll.add(n));
    Ok(refused_once_paid(read, toll)?.pieces)
}

/// `read`, with what `toll` still counts paid first where it is a refusal: a stop or a short grant is
/// then told in its place. An error of the toll's own goes out as it is.
fn refused_once_paid<T, P: FnMut(u64) -> Result<(), MassError>>(
    read: Result<T, MassError>,
    toll: &mut Toll<'_, P>,
) -> Result<T, MassError> {
    if matches!(read, Err(MassError::Unsupported(_))) {
        toll.settle()?;
    }
    read
}

/// The points a strip's least bend is read at ([`least_bend`]), and the most parts it is first
/// enclosed over, each alone ([`first_parts`]).
const STRIP_PARTS: usize = 4;

/// The halvings a strip is given while a part's share is over what is asked: a quarter
/// turn's partials, or a net's hulled over a knot line, hold zero in their box though
/// none of them is near it, and over a small enough part of it they do not.
const STRIP_HALVINGS: u32 = 8;

/// The parts one strip is read over at most: past them each part left states what it showed.
const MOST_PARTS: usize = 128;

/// A part that can't reach its share is halved no more once its bend is enclosed within this many
/// times the bend at its middle.
const NEAR_LEAST: f64 = 4.0;

/// A gap whose record a sample contradicts is searched for to this part of the sample: the volume's
/// error goes with its square, and to the sample itself it was stated half as wide again as it is
/// (`seam_in_lens` `the_lens_closes_past_a_45_degree_chamfer`: 7.1e-6 for 4.9e-6 sampled).
const CONTRADICTED: f64 = 16.0;

/// A strip's error figures: [`strip_error`].
struct StripError {
    /// What the closed area may be off by along it; zero for a set with no area.
    off: f64,
    /// The edge is no longer than this.
    length: f64,
    /// The gap is no wider than this.
    wide: f64,
    /// Whether the length and the width are bounds.
    proved: bool,
    /// Whether `off` is one of what a gap that wide leaves out: the surface beside the strip was
    /// proved to turn too little to fold in it ([`closure::StripRead::covered`]).
    covered: bool,
}

/// What the strip along `p` onto `strip`'s edge may be off by. `ends` cuts the piece at its pcurve's
/// and its edge's knots, `found` is the widest gap sampled, and `asked` the area error it may
/// state unquestioned (`None` for a set with no area).
///
/// The width is the recorded gap, a bound where the record is one. Two things have the gap itself
/// searched for ([`pcurve_edge_gap`]): a sample past the record, which is then no bound, and a
/// record that states more than `asked` and is far past what was sampled (an edge scaled up
/// records the resolution with it). What was sampled only sets how finely it is searched.
// perf: one gap search for such a strip (row PF7143), beside `strip_bend`'s enclosures
fn strip_error(
    surface: &Surface,
    (p, ends): (&Piece<'_>, &[f64]),
    strip: &Strip<'_>,
    found: f64,
    asked: Option<f64>,
    meter: &mut Meter<'_>,
) -> Result<StripError, Fail> {
    let length = whole_length(strip.edge, ends);
    let noise = CONTRADICTS * strip.terms.noise(strip.edge.point(p.lo));
    let clash = found > strip.tol + noise;
    let points = spared_work(p, strip.edge);
    let mut wide = strip.tol.max(found);
    let mut proved = strip.proved && !clash;
    if clash
        && let Some(gap) = proved_gap(
            surface,
            p,
            strip.edge,
            Aim::Width(found / CONTRADICTED),
            points,
            meter,
        )?
    {
        (wide, proved) = (gap.most.max(found), true);
    }
    let Some(asked) = asked else {
        return Ok(StripError {
            off: 0.0,
            length,
            wide,
            proved,
            covered: true,
        });
    };
    // perf: at most RECORD_POINTS points for a strip whose record nobody proved (row PF8739): 1.03 of
    // the STEP write's time at the median of 154 lab bodies, 1.01 of the total, 1.56 at most. Not on
    // a net, which costs more and proves little (1.08 at the median for 4 more bodies), and not for a
    // volume alone, which the operations read and whose record's proof none of them asks
    let analytic = !matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_));
    if !proved && !clash && analytic {
        let aim = Aim::Against(wide);
        if let Some(gap) = proved_gap(surface, p, strip.edge, aim, RECORD_POINTS, meter)? {
            if gap.most <= wide {
                proved = true;
            } else if gap.least > wide || gap.most * length <= asked {
                // a proved bound past the record: the gap is wider than that, or the bound is so
                // narrow that the whole strip is within what is asked (a record of zero, whose gap
                // is its points' rounding)
                (wide, proved) = (gap.most, true);
            }
        }
    }
    let bend = |wide: f64| strip_bend(surface, (p, ends), strip.edge, (wide, length), asked);
    let search = !clash && wide > NARROWS * found;
    // the recorded width can't reach what is asked wherever its curvature is enclosed: the gap is
    // searched for first, and the strip read once
    let least = if search {
        least_bend(surface, p, wide) * length
    } else {
        0.0
    };
    let mut read = (least <= asked).then(|| bend(wide));
    if search && read.as_ref().is_none_or(|r| r.off > asked || !r.covered) {
        // what is stated goes with the width's square: no finer a gap than half of what brings
        // it to what is asked; a strip the surface may fold in is read as narrow as can be
        let enough = match &read {
            Some(r) if !r.covered => 0.0,
            Some(r) => 0.5 * wide * (asked / r.off).sqrt(),
            None => 0.5 * wide * (asked / least).sqrt(),
        };
        let least = found.max(wide / FINEST).max(enough);
        let proof = p.for_gap();
        if let Some(gap) = proved_gap(
            surface,
            &proof,
            strip.edge,
            Aim::Width(least),
            points,
            meter,
        )? {
            // a record no proof stood behind is proved by one, or gives way to it; but a search that
            // ran out of points on both sides of the record says nothing of it, and it stays
            let gives_way = !proved && (gap.ended || gap.least > wide);
            if gap.most < wide || gives_way {
                read = Some(bend(gap.most));
                if !proved {
                    (wide, proved) = (gap.most, true);
                }
            }
        }
    }
    let read = read.unwrap_or_else(|| bend(wide));
    Ok(StripError {
        off: read.off,
        length,
        wide,
        proved: proved && read.enclosed,
        covered: read.covered,
    })
}

/// The mean over a strip's parts of the least [`closure::area_off`] can state at the middle of each.
fn least_bend(surface: &Surface, p: &Piece<'_>, width: f64) -> f64 {
    let Path::Curve { curve, .. } = p.path else {
        return 0.0;
    };
    if matches!(surface, Surface::Plane(_)) {
        return 0.0;
    }
    let step = (p.hi - p.lo) / STRIP_PARTS as f64;
    let at = |i: usize| curve.point(p.lo + step * (i as f64 + 0.5));
    (0..STRIP_PARTS)
        .map(|i| closure::least_off(surface, at(i), width))
        .sum::<f64>()
        / STRIP_PARTS as f64
}

/// A sample past a record by more than this many of the edge's own point roundings contradicts it.
const CONTRADICTS: f64 = 8.0;

/// A record this many times what was sampled is worth a search for the gap itself.
const NARROWS: f64 = 4.0;

/// The gap is searched to what was sampled, and no finer than the record over this: what the area is
/// off by goes with the width's square.
const FINEST: f64 = 64.0;

/// The points a search for a gap is given fewer than a maker's ([`gap_work`]: 4096 and 8 a knot),
/// whose record is read many times. One that ends short still gives a bound.
const GAP_POINTS_SPARED: u64 = 3584;

/// The points a search is given to prove a record nobody has ([`strip_error`]): a closed form (an
/// exact curve on its own surface) needs one a span, and a gap well within its record few more. Of 154
/// lab bodies 4 prove none more, 8 prove 32, 16 one more than that and 64 no other.
const RECORD_POINTS: u64 = 8;

/// The poles of a spline read whole for one point of a search's budget ([`spline_reading`]). Reading
/// this many takes about 4,600 instructions and bounding a cubic span 77,000 to 200,000, so the
/// charge is on the high side, and still under a hundredth of the 8 points a knot that such a
/// search is given ([`gap_work`]). A spline of fewer poles is read for nothing.
const POLES_A_POINT: u64 = 128;

/// The points a gap's search is charged for reading the edge's spline before it bounds a span: on an
/// analytic surface it compares a charted trim's spline with the edge's and gathers its points
/// whole, however short the trim is and whether or not the two agree.
fn spline_reading(surface: &Surface, curve: &Curve2, edge: &Curve) -> u64 {
    match (curve, edge) {
        (Curve2::OnChart(_), Curve::Nurbs(c)) if surface.chart().is_some() => {
            c.points().len() as u64 / POLES_A_POINT
        }
        _ => 0,
    }
}

/// Whether `surface` is read through a fitted net whose distance from its definition is a sampled
/// estimate ([`NetProof::Deferred`]), which [`pcurve_edge_gap`] takes for a bound.
fn on_an_estimate(surface: &Surface) -> bool {
    let Surface::Procedural(p) = surface else {
        return false;
    };
    let base = match p.definition() {
        Definition::Offset(o) => on_an_estimate(o.base()),
        _ => false,
    };
    base || p.exact_net().is_none() && matches!(p.proof(), NetProof::Deferred { .. })
}

/// The gap a search proved ([`proved_gap`]).
#[derive(Clone, Copy, Debug)]
struct GapFound {
    /// The gap is no narrower.
    least: f64,
    /// The gap is no wider.
    most: f64,
    /// Whether the search got within the width it was asked for, not only out of points.
    ended: bool,
}

/// The points a search for a strip's gap to a width is given.
fn spared_work(p: &Piece<'_>, edge: &Curve) -> u64 {
    match p.path {
        Path::Curve { curve, .. } => gap_work(curve, edge).saturating_sub(GAP_POINTS_SPARED),
        Path::Segment { .. } => 0,
    }
}

/// Proved bounds of the gap between `p`'s pcurve and `edge`, to `aim` where the search gets so far
/// on `points` points; `None` where it bounds nothing, or would rest on an estimate. What reading
/// the splines takes is charged before they are read ([`spline_reading`]), and the search gets no
/// more points than `meter` has left.
///
/// # Errors
///
/// [`Fail::Exhausted`] where `meter` ends before `points` do and the search needed more.
fn proved_gap(
    surface: &Surface,
    p: &Piece<'_>,
    edge: &Curve,
    aim: Aim,
    points: u64,
    meter: &mut Meter<'_>,
) -> Result<Option<GapFound>, Fail> {
    let (Path::Curve { curve, .. }, Some(over)) = (p.path, Extent1d::new(p.lo, p.hi)) else {
        return Ok(None);
    };
    if on_an_estimate(surface) {
        return Ok(None);
    }
    meter.charge_aside(spline_reading(surface, curve, edge))?;
    let given = points.min(meter.remaining());
    let mut budget = Budget::new(given);
    let gap = pcurve_edge_gap(surface, curve, edge, &over, aim, &mut budget, meter.stop());
    meter.charge_aside(budget.used())?;
    let ran_out = |why: &Short| matches!(why, Short::Exhausted(_));
    if given < points && matches!(&gap, Err(GapError::Undecided { why, .. }) if ran_out(why)) {
        // it was the meter that ended, whether or not the search charged the point it lacked
        meter.charge_aside(meter.remaining().saturating_add(1))?;
    }
    let (gap, ended) = match gap {
        Ok(gap) => (gap, true),
        Err(GapError::Undecided { reached, .. }) => (reached, false),
        Err(_) => return Ok(None),
    };
    Ok(gap.upper().is_finite().then(|| GapFound {
        least: gap.lower(),
        most: gap.upper(),
        ended,
    }))
}

/// The most `edge` is long between the first and the last of `ends`, which hold its knots there:
/// between two of them no longer than its largest speed takes it.
fn edge_length(edge: &Curve, ends: &[f64]) -> f64 {
    spans(ends)
        .map(|(a, b)| closure::speed_of(edge, a, b) * (b - a))
        .sum()
}

fn spans(ends: &[f64]) -> impl Iterator<Item = (f64, f64)> + '_ {
    ends.windows(2).filter_map(|w| match *w {
        [a, b] if a < b => Some((a, b)),
        _ => None,
    })
}

/// The most `edge` is long over all of `ends`: a spline no longer than its control polygon.
fn whole_length(edge: &Curve, ends: &[f64]) -> f64 {
    let polygon = match edge {
        Curve::Nurbs(c) => polygon_length(c, ends),
        _ => None,
    };
    polygon.unwrap_or_else(|| edge_length(edge, ends))
}

/// The length of the control polygon that acts on `ends`' range: no curve with weights above zero
/// is longer than it (every plane cuts the curve no more often than its polygon). `None` where a
/// weight is not above zero, or the range runs past the knots.
fn polygon_length<const D: usize>(c: &NurbsCurve<D>, ends: &[f64]) -> Option<f64> {
    let (&lo, &hi) = (ends.first()?, ends.last()?);
    let (d, knots) = (c.domain(), c.knots());
    if lo < d.min() || hi > d.max() || c.weights().is_some_and(|w| w.iter().any(|&w| w <= 0.0)) {
        return None;
    }
    let first = knots.partition_point(|&k| k <= lo).checked_sub(1)?;
    let last = knots.partition_point(|&k| k < hi).checked_sub(1)?;
    let most = c.points().len().checked_sub(1)?;
    let from = first.min(most).checked_sub(c.degree())?;
    let points = c.points().get(from..=last.min(most))?;
    let sum: f64 = (points.windows(2))
        .filter_map(|w| match w {
            [a, b] => Some(a.iter().zip(b).map(|(a, b)| (b - a) * (b - a)).sum::<f64>()),
            _ => None,
        })
        .map(f64::sqrt)
        .sum();
    // the few plain operations above round by far less than this
    sum.is_finite().then_some(sum * (1.0 + 1e-9))
}

/// The most a pcurve runs in uv between the first and the last of `ends`.
fn uv_run(curve: &Curve2, ends: &[f64]) -> f64 {
    let polygon = match curve {
        Curve2::Nurbs(c) => polygon_length(c, ends),
        _ => None,
    };
    polygon.unwrap_or_else(|| {
        spans(ends)
            .map(|(a, b)| {
                let [d] = curve.enclose_jet_over(a, b).d;
                (d.x * d.x + d.y * d.y).sqrt().hi * (b - a)
            })
            .sum::<f64>()
            * (1.0 + 1e-12)
    })
}

/// The parts, 1, 2 or 4, a strip along `curve` over `[lo, hi]` is first enclosed over: the fewest
/// along each of which neither of the surface's partials is seen to turn far or to change much in
/// length. A box over which one turns further holds zero in it, and is halved for nothing. What
/// is seen decides only the first cut, never a bound.
fn first_parts(surface: &Surface, curve: &Curve2, (lo, hi): (f64, f64)) -> usize {
    let seen: Vec<_> = (0..=STRIP_PARTS)
        .map(|i| {
            let t = lo + (hi - lo) * i as f64 / STRIP_PARTS as f64;
            let j = surface.jet::<1>(curve.point(t), [Approach::Above; 2]);
            [j.get(1, 0), j.get(0, 1)]
        })
        .collect();
    let near = |a: Option<Vec3>, b: Option<Vec3>| {
        a.zip(b).is_some_and(|(a, b)| {
            let (la, lb) = (a.length(), b.length());
            a.dot(b) >= 0.8 * la * lb && la <= 2.0 * lb && lb <= 2.0 * la
        })
    };
    let still = |part: &[[Option<Vec3>; 2]]| {
        part.first()
            .is_some_and(|&[u, v]| part.iter().all(|&[pu, pv]| near(u, pu) && near(v, pv)))
    };
    [1, 2]
        .into_iter()
        .find(|n| {
            let step = STRIP_PARTS / n;
            seen.windows(step + 1).step_by(step).all(still)
        })
        .unwrap_or(STRIP_PARTS)
}

/// The end `i` of `n` equal parts of `[lo, hi]`, the last at `hi` itself: `lo + (hi - lo)` rounds, and
/// may end short of a whole knot span.
fn part_end((lo, hi): (f64, f64), i: usize, n: usize) -> f64 {
    if i >= n {
        hi
    } else {
        lo + (hi - lo) * i as f64 / n as f64
    }
}

/// What [`strip_bend`] states of a strip.
struct Bend {
    /// What the closed area may be off by.
    off: f64,
    /// Whether every length in it is enclosed.
    enclosed: bool,
    /// Whether every part of the strip is [`closure::StripRead::covered`].
    covered: bool,
}

/// What the area closed by the strip along `p` onto `edge` may be off by for the surface's bend
/// ([`closure::area_off`]), `width` the strip's and `length` the most its edge is long.
///
/// Every part has the surface beside it enclosed, whatever is asked: only that says the surface does
/// not fold within the gap, and past a sharp fold the area left out is more than the strip's whole.
/// A part whose share is past what is asked is halved, where a narrower one could state less; one
/// the surface is not proved flat enough over is halved too, until one shows that it can't be. That one
/// states the whole of its strip, an estimate, and the strip is not covered.
///
/// A length along the strip is the longer of the edge and the pcurve's image, and the image is no
/// longer than the pcurve's run in uv times the surface's fastest over it ([`closure::speed_over`]).
// perf: one bound of the surface's speed from its control points, and 1 to 128 enclosures of
// its jet for every strip closed on a curved surface (row PF7143)
fn strip_bend(
    surface: &Surface,
    (p, ends): (&Piece<'_>, &[f64]),
    edge: &Curve,
    (width, length): (f64, f64),
    asked: f64,
) -> Bend {
    let flat = Bend {
        off: 0.0,
        enclosed: true,
        covered: true,
    };
    let Path::Curve { curve, .. } = p.path else {
        return flat;
    };
    if width == 0.0 || matches!(surface, Surface::Plane(_)) {
        return flat;
    }
    let box_over = |a: f64, b: f64| {
        let on = curve.enclose_over(a, b);
        Extent2d::from_bounds(on.x.lo, on.y.lo, on.x.hi, on.y.hi)
    };
    let fastest = box_over(p.lo, p.hi)
        .and_then(|uv| closure::speed_over(surface, uv))
        .filter(|s| s.is_finite());
    let along = |edge: f64, run: f64| fastest.map_or(edge, |speed| edge.max(speed * run));
    // the surface bends too much at the part's middle for any part about it to reach its share, and
    // what was enclosed is near that already
    let settled = |mid: Point2, off: f64, long: f64, enough: f64| {
        let least = closure::least_off(surface, mid, width);
        least * long > enough && off <= NEAR_LEAST * least
    };
    // how many parts pay is read only where one could be over its share
    let first = if width * along(length, uv_run(curve, ends)) <= asked {
        1
    } else {
        first_parts(surface, curve, (p.lo, p.hi))
    };
    let at = |i: usize| part_end((p.lo, p.hi), i, first);
    let mut left: VecDeque<(f64, f64, u32)> = (0..first)
        .map(|i| (at(i), at(i + 1), STRIP_HALVINGS))
        .collect();
    let mut out = flat;
    let mut parts = first;
    while let Some((a, b, halvings)) = left.pop_front() {
        let mut cut = vec![a];
        cut.extend(ends.iter().copied().filter(|&t| a < t && t < b));
        cut.push(b);
        let own = edge_length(edge, &cut);
        let run = uv_run(curve, &cut);
        let long = along(own, run);
        let enough = asked * (b - a) / (p.hi - p.lo);
        let read = box_over(a, b).map_or_else(
            || closure::StripRead::whole(width, None),
            |uv| closure::area_off(surface, uv, width),
        );
        let near = (read.speed)
            .filter(|s| s.is_finite())
            .map(|speed| own.max(speed * run));
        let here = read.off
            * match (near, fastest) {
                (Some(near), Some(_)) => near.min(long),
                (Some(near), None) => near,
                (None, _) => long,
            };
        let mid = f64::midpoint(a, b);
        let halves = halvings > 0 && parts < MOST_PARTS && a < mid && mid < b;
        if halves
            && !read.covered
            && out.covered
            && closure::least_off(surface, curve.point(mid), width) < width
        {
            // first of all, down to the smallest: one part that stays so settles it for the strip
            parts += 2;
            left.push_front((mid, b, halvings - 1));
            left.push_front((a, mid, halvings - 1));
        } else if halves && here > enough && !settled(curve.point(mid), read.off, long, enough) {
            parts += 2;
            left.extend([(a, mid, halvings - 1), (mid, b, halvings - 1)]);
            // a part not covered comes here where no part of it can be, or the strip is known not to be
            out.covered &= read.covered;
        } else {
            out.off += here;
            out.enclosed &= near.is_some() || fastest.is_some();
            out.covered &= read.covered;
        }
    }
    out
}

/// The face's unit normal at a corner `uv`, or `None` where its partials' rounding could turn
/// it: at a pole one partial is nothing but rounding, and its direction with it.
fn corner_normal(surface: &Surface, uv: Point2) -> Option<Vec3> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let s = j.point();
    if let (_, Some((du, dv))) = Terms::of(surface).rounding(s, su, sv) {
        let turned = su.length() * dv.length() + sv.length() * du.length();
        if su.cross(sv).length() * SMALL <= turned {
            return None;
        }
    }
    closure::facing(su, sv)
}

/// The distance within which `u` is closed onto its edge: the largest of the bounds recorded
/// on the edge's uses and on the edge itself, or `None` where none is recorded (every pcurve
/// and the curve exact, nothing to close).
///
/// The edge decides, not the use: closing some of its uses and not the others is right only
/// if those others are exact, and a body from a writer that left an inexact one unrecorded
/// (or a file from before 01 §2.1) would leak more than with none closed. An exact use's
/// strip is zero to its rounding.
///
/// An edge's own record counts as well (PF1581): a Sampled curve's deviation is recorded on
/// its edge alone and covers both its pcurves' images (`BO40a`), which lie on their surfaces
/// but up to that deviation from the curve and from each other, so the faces leak through
/// the gap as if the uses had recorded it.
pub(crate) fn closing(u: scx_brep::Use<'_>) -> Option<f64> {
    let edge = u.edge();
    edge.uses()
        .filter_map(scx_brep::Use::bound)
        .chain(edge.accuracy())
        .map(|r| r.acc.length().mm())
        .reduce(f64::max)
}

/// The edge a use is closed onto ([`closing`]); `None` for a collapsed edge's.
fn strip(u: scx_brep::Use<'_>) -> Option<Strip<'_>> {
    let edge = u.edge();
    let tol = closing(u)?;
    let proved = edge
        .uses()
        .filter_map(scx_brep::Use::bound)
        .chain(edge.accuracy())
        .all(|r| matches!(r.basis, Basis::Certified(_)));
    let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
        return None;
    };
    Some(Strip {
        edge: curve,
        tol,
        proved,
        start: u.start().point(),
        end: u.end().point(),
        terms: closure::EdgeTerms::of(curve),
    })
}

/// `2^floor(log2 d)` for a finite `d > 0` in the normal range; 1 otherwise.
fn binade(d: f64) -> f64 {
    if d.is_normal() && d > 0.0 {
        f64::from_bits(d.to_bits() & 0x7ff0_0000_0000_0000)
    } else {
        1.0
    }
}

/// A box's middle rounded to the power-of-two grid a sixteenth of the box's binade, so it
/// is exact and moves only with the box: the face's (or body's) reference.
pub(crate) fn reference(mid: Point3, size: f64) -> Point3 {
    let g = binade(size) / 16.0;
    let r = |x: f64| (x / g).round() * g;
    Point3::new(r(mid.x), r(mid.y), r(mid.z))
}

/// The coordinates' rounding (`eps` of the largest, over the size) a piece's difference of
/// rules cannot go below, times a margin. Measured: sweeping the accuracy over the generated
/// kinds at 1e4, 1e6 and 1e8, the step control gave up at a tenth of the accuracy up to 0.32
/// of `eps far / size` and converged from 1.0; 8 is eight times the largest seen.
const COORD_ROUNDINGS: f64 = 8.0;

/// The largest coordinate of the box `min`..`max`.
fn reachable_far(min: Point3, max: Point3) -> f64 {
    [min.x, min.y, min.z, max.x, max.y, max.z]
        .into_iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()))
}

/// The relative accuracy the coordinates of a thing in the box `min`..`max`, of longest side
/// `size`, can give: their rounding over the size. Zero for a box at the origin.
pub(crate) fn reachable(min: Point3, max: Point3, size: f64) -> f64 {
    let far = reachable_far(min, max);
    if size > 0.0 && far.is_finite() {
        COORD_ROUNDINGS * f64::EPSILON * far / size
    } else {
        0.0
    }
}

/// The same, for a surface that sums its points from a frame's origin and local terms: the
/// rounding is of the terms' size, so the far coordinate is also the origin's and the
/// box's corners' distance from it. A flat face of a huge cylinder is small and near the
/// world's origin, but its points are a radius from the cylinder's own, and carry that
/// radius's rounding; so the answer does not depend on where the body sits.
///
/// On a plane the face's `uv` are its points' distances from the frame's origin along the
/// frame's two axes, so a pcurve's coordinates round at that distance, and an inner
/// integral's ends at a `v` (or `u`) between two of them cancel down to the face's width
/// across that axis, not its largest extent. Over a thin face whose plane's origin lies far
/// off, the coordinates' rounding is read over that width: the box's extent across the
/// narrower of the two axes (PF1187: a shell's cavity face 1e-3 wide, its plane's origin
/// 400 away, made by a far half-space block).
fn reachable_on(surface: &Surface, pcurve_far: f64, min: Point3, max: Point3, size: f64) -> f64 {
    let plain = reachable(min, max, size);
    let size = match surface {
        Surface::Plane(p) => {
            let d = max - min;
            let across = |a: Vec3| a.x.abs() * d.x + a.y.abs() * d.y + a.z.abs() * d.z;
            let (x, y) = (p.frame().x().as_vec(), p.frame().y().as_vec());
            size.min(across(x).min(across(y)))
        }
        _ => size,
    };
    let mut far = pcurve_far;
    let Terms::Frame { origin, .. } = Terms::of(surface) else {
        return plain.max(far_noise(far, size));
    };
    far = far
        .max(origin.x.abs())
        .max(origin.y.abs())
        .max(origin.z.abs());
    for x in [min.x, max.x] {
        for y in [min.y, max.y] {
            for z in [min.z, max.z] {
                far = far
                    .max((x - origin.x).abs())
                    .max((y - origin.y).abs())
                    .max((z - origin.z).abs());
            }
        }
    }
    plain.max(far_noise(far, size))
}

/// How far out, in multiples of its own extent, a net may sit before it is evaluated
/// about its own origin ([`Local`]). Its control points then round at up to this times its
/// size, and a rational net's derivatives amplify that by its weights' change, which the
/// integrator's rounding model does not follow (bench fillets `far`, 74 `MR1t` as built).
/// Below it, every body the corpus builds in place is left as it was, to the bit.
const LOCAL_REACH: f64 = 1024.0;

/// The net a face on `surface` is evaluated from: a NURBS surface's own, or a blend's face
/// read as its net (74 §89.2); `None` for every other kind.
fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => Some(b.net()),
            _ => None,
        },
        _ => None,
    }
}

/// A net face evaluated about a local origin (74 `MR1t` as built).
///
/// A NURBS net's point and partials are sums of its control points, so they round at the
/// size of those points: a net a million units out gives partials whose rounding (`eps` of
/// the distance, times the weights' change for a rational net, `(A' - w' S) / w`) is far
/// above anything their own size tells; the step control can then neither meet the
/// accuracy nor see why. Moved to `c`, its points are of the net's own size wherever it
/// sits, and its integrals round as they do in place.
///
/// An analytic surface is moved by [`Near`], its frame's origin alone: its axes and sizes are
/// its own, to the bit.
///
/// `c` is the middle of the net's extent truncated to a multiple of `4 s`, `s` the least
/// power of two at least that extent, as the general intersector's local frame (74 §85.2):
/// each coordinate is then within a few `s` of a multiple of `s` no smaller than its own
/// last place, so a polynomial net's move is exact as a rule. A rational net's is not:
/// its surface is that of its stored numerators `w P`, which are moved themselves
/// ([`NurbsSurface::less`]), not formed again from the moved points (that is another surface, by
/// the world's rounding of `w P`: PF7347). What the move rounds is carried, whichever net it is.
struct Local {
    /// The local origin, in the world.
    c: Vec3,
    /// The net moved by `-c`, on the same `uv` (a blend's face read as its net).
    net: Surface,
    /// Its largest moved control-point coordinate: what its points round at.
    far: f64,
    /// How far at most a point of it lies from its exact place.
    off: f64,
}

impl Local {
    /// The local frame of a face on `surface` with reference `reference`: a NURBS surface or
    /// a blend's face read as its net (74 §89.2). `None` for every other kind, for a net
    /// within [`LOCAL_REACH`] times its extent of the origin (in place: its world points are
    /// already of its size) and where the reference would not move exactly.
    fn of(surface: &Surface, reference: Point3) -> Option<Self> {
        let net = net_of(surface)?;
        let b = Extent3d::hull(net.points().points().iter().map(|&p| Point3::from(p)))?;
        let extent = b.max_length();
        if !(extent.is_finite() && extent > 0.0) {
            return None;
        }
        if b.max_dimension() <= LOCAL_REACH * extent {
            return None;
        }
        let s = binade(extent);
        let step = 4.0 * if s < extent { 2.0 * s } else { s };
        let snap = |x: Extent1d| ((0.5 * x.min() + 0.5 * x.max()) / step).trunc() * step;
        let c = [b.x_interval(), b.y_interval(), b.z_interval()].map(snap);
        if c == [0.0; 3] || !c.iter().all(|x| x.is_finite()) {
            return None;
        }
        // The face's reference moves with it, exactly.
        let r = [reference.x, reference.y, reference.z];
        if !r.iter().zip(&c).all(|(x, c)| {
            let y = x - c;
            y.is_finite() && two_sum_error(*x, -c, y) == 0.0
        }) {
            return None;
        }
        let (moved, off) = net.less(c).ok()?;
        if !off.is_finite() {
            return None;
        }
        let far = moved
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, y| larger(y.abs(), m));
        Some(Self {
            c: Vec3::new(c[0], c[1], c[2]),
            net: Surface::Nurbs(Arc::new(moved)),
            far,
            off,
        })
    }

    /// The relative accuracy the moved net's coordinates can give ([`reachable_on`] in the
    /// local frame): its box less `c`, its moved control points, and its pcurves.
    fn reachable(&self, pcurve_far: f64, min: Point3, max: Point3, size: f64) -> f64 {
        let (min, max) = (min - self.c, max - self.c);
        reachable_on(&self.net, pcurve_far.max(self.far), min, max, size)
    }
}

/// A charted spline trim read in its chart's own frame, where its move there is exact.
///
/// An [`OnChart`] trim's uv is its chart's inverse of the 3-D curve's point less the frame's
/// origin. A spline's point is summed in the world, so it rounds at its distance from the
/// world's origin before that origin is taken off: along a cylinder's seam its angle then
/// falls on either side of the seam from one sample to the next, by more than halving can
/// resolve. A line, a circle and an ellipse are already read about the chart's origin
/// ([`OnChart::jet_over`]); this is the spline's turn. Its stored numerators are moved once,
/// so its samples round at their distance from the axis.
///
/// Each axis of the frame's origin is taken off alone, where no control point's move along it
/// rounds ([`NurbsCurve::less`]) and the largest of their coordinates does not grow. It stays
/// in the chart otherwise, to be taken off each sample as before. So the trim is the same
/// curve, with no displacement error to state: a displacement, however small, has no bound here, as the chart stretches it
/// by the surface's radius over the trim's own distance from the axis.
///
/// `None` for any other trim, and where no axis moves.
fn local_trim(curve: &Curve2) -> Option<Curve2> {
    let Curve2::OnChart(on) = curve else {
        return None;
    };
    let Curve::Nurbs(spline) = on.curve() else {
        return None;
    };
    let chart = on.chart();
    let frame = chart.frame();
    let mut origin = frame.origin().to_array();
    let mut local: Option<NurbsCurve<3>> = None;
    for axis in 0..3 {
        let mut by = [0.0; 3];
        let (Some(by_axis), Some(left)) = (by.get_mut(axis), origin.get_mut(axis)) else {
            continue;
        };
        if *left == 0.0 {
            continue;
        }
        *by_axis = *left;
        let from = local.as_ref().unwrap_or(&**spline);
        let Ok((moved, off)) = from.less(by) else {
            continue;
        };
        let size = |c: &NurbsCurve<3>| {
            let along = c.points().iter().filter_map(|p| p.get(axis));
            along.fold(0.0_f64, |m, x| larger(x.abs(), m))
        };
        if off == 0.0 && size(&moved) <= size(from) {
            // the axis is taken off whole, so the origin moves exactly too
            *left = 0.0;
            local = Some(moved);
        }
    }
    let moved = Curve::Nurbs(Arc::new(local?));
    let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
    let frame = Frame::from_axes(Point3::from_array(origin), x, z).ok()?;
    let chart = Chart::new(frame, chart.sense(), chart.kind()).ok()?;
    let carried = on.carried(moved, chart, |uv| uv).ok()?;
    Some(Curve2::OnChart(Arc::new(carried)))
}

/// The face's trims in the order [`pieces`] reads them, each where it moves ([`local_trim`]);
/// empty where none does.
fn local_trims(face: Face<'_>) -> Vec<Option<Curve2>> {
    let trims: Vec<Option<Curve2>> = face
        .uses()
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(local_trim(curve)),
            UseGeom::Point(_) => None,
        })
        .collect();
    if trims.iter().all(Option::is_none) {
        return Vec::new();
    }
    trims
}

/// How a face is read about its reference, decided from where it lies before it is integrated:
/// one reading for every attempt.
struct Near {
    /// The face's net moved, for its integral and its closure.
    net: Option<Local>,
    /// An analytic surface moved by the face's reference, for its integral and its closure, and
    /// how far the move rounded its points.
    surface: Option<(Surface, Vec3)>,
    /// Whether the closure is read about the reference: its edges' curves moved, and `surface`.
    edges: bool,
    /// The face's charted spline trims in their charts' frames ([`local_trims`]).
    trims: Vec<Option<Curve2>>,
}

impl Near {
    /// Everything read in the world.
    const WORLD: Self = Self {
        net: None,
        surface: None,
        edges: false,
        trims: Vec::new(),
    };

    /// The reading of `face`, of longest side `size`: an analytic surface's integral and the
    /// closure are read about `reference` where that lies more than [`LOCAL_REACH`] sizes out.
    fn of(face: Face<'_>, set: Set, reference: Point3, size: f64) -> Self {
        let surface = face.surface();
        let shift = reference - Point3::new(0.0, 0.0, 0.0);
        let far = max_abs(shift) > LOCAL_REACH * size;
        Self {
            net: Local::of(surface, reference),
            surface: far
                .then(|| closure::surface_about(surface, shift))
                .flatten(),
            edges: far && set != Set::Area,
            trims: local_trims(face),
        }
    }

    /// The relative accuracy the coordinates `face` is read from can give ([`reachable_on`]
    /// where its surface is read), its box `min`..`max` of longest side `size`. An analytic
    /// surface moves with its reference `shift`, its trims' curves only as [`local_trim`] says:
    /// one still read in the world rounds there.
    fn reachable(
        &self,
        face: Face<'_>,
        shift: Vec3,
        (min, max): (Point3, Point3),
        size: f64,
    ) -> f64 {
        let far = pcurve_far(face);
        match (&self.net, &self.surface) {
            (Some(l), _) => l.reachable(far, min, max, size),
            (None, Some((moved, _))) => {
                let far = far.max(self.trims_far(face, reachable_far(min, max)));
                reachable_on(moved, far, min - shift, max - shift, size)
            }
            (None, None) => reachable_on(face.surface(), far, min, max, size),
        }
    }

    /// The largest coordinate a charted trim's curve is summed at as it is read: a spline's
    /// control points', moved or not; `world` for a kind read there. A line, a circle and an
    /// ellipse are read about their chart's origin ([`OnChart::jet_over`]).
    fn trims_far(&self, face: Face<'_>, world: f64) -> f64 {
        let curves = face.uses().filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(curve),
            UseGeom::Point(_) => None,
        });
        curves.enumerate().fold(0.0_f64, |m, (i, own)| {
            let read = self.trims.get(i).and_then(Option::as_ref).unwrap_or(own);
            let Curve2::OnChart(on) = read else {
                return m;
            };
            let far = match on.curve() {
                Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => 0.0,
                Curve::Nurbs(c) => c
                    .points()
                    .iter()
                    .flatten()
                    .fold(0.0_f64, |m, x| larger(x.abs(), m)),
                _ => world,
            };
            larger(far, m)
        })
    }

    /// The surface as the closure reads it, `shift` the face's reference.
    fn rail<'a>(&'a self, surface: &'a Surface, shift: Vec3) -> FaceRail<'a> {
        let still = Vec3::new(0.0, 0.0, 0.0);
        let read = match (&self.net, &self.surface) {
            // the reference moves exactly ([`Local::of`] checks it)
            (Some(l), _) => Some((&l.net, shift - l.c, Vec3::new(l.off, l.off, l.off))),
            (None, Some((s, off))) if self.edges => Some((s, still, *off)),
            _ => None,
        };
        FaceRail::of(surface, shift, read)
    }
}

/// The rounding of coordinates up to `far`, over `size`.
fn far_noise(far: f64, size: f64) -> f64 {
    if size > 0.0 && far.is_finite() {
        COORD_ROUNDINGS * f64::EPSILON * far / size
    } else {
        0.0
    }
}

/// The size a conic pcurve's point is summed from: its centre's larger coordinate and its
/// radius. A flat arc of a huge circle runs near the origin but is a radius from its
/// centre, and its points carry that radius's rounding; a line or a NURBS curve's are of
/// the point's own size (see [`Piece::build`]). An angle wave's `v` is summed from its mean
/// and amplitudes: where a plane runs nearly along a cylinder's axis they are about the
/// radius over the slope and cancel to the face's own `v` near the wave's turn, and its
/// points carry their rounding (a rod's sliver over a block, 2 / 3e-6: 88 `PF3959`).
fn conic_size(curve: &Curve2) -> f64 {
    match curve {
        Curve2::Circle(c) => {
            let o = c.frame().origin();
            o.x.abs().max(o.y.abs()) + c.radius().mm()
        }
        Curve2::Ellipse(e) => {
            let o = e.frame().origin();
            o.x.abs().max(o.y.abs()) + e.semi_x().mm().max(e.semi_y().mm())
        }
        Curve2::AngleWave(w) => {
            let (c, d) = w.amplitudes();
            w.mean().abs() + c.abs() + d.abs()
        }
        _ => 0.0,
    }
}

/// As [`conic_size`], what each coordinate of the point is summed from: a circle small in `u` and far
/// out in `v` rounds little in `u`. An angle wave's `u` is its angle's, of its own size.
fn conic_sizes(curve: &Curve2) -> [f64; 2] {
    let about = |frame: &Frame2, a: f64, b: f64| {
        let (o, x, y) = (frame.origin(), frame.x(), frame.y());
        [
            o.x.abs() + a * x.x.abs() + b * y.x.abs(),
            o.y.abs() + a * x.y.abs() + b * y.y.abs(),
        ]
    };
    match curve {
        Curve2::Circle(c) => about(c.frame(), c.radius().mm(), c.radius().mm()),
        Curve2::Ellipse(e) => about(e.frame(), e.semi_x().mm(), e.semi_y().mm()),
        Curve2::AngleWave(_) => [0.0, conic_size(curve)],
        _ => [0.0; 2],
    }
}

/// The largest [`conic_size`] of the face's pcurves.
fn pcurve_far(face: Face<'_>) -> f64 {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(conic_size(curve)),
            UseGeom::Point(_) => None,
        })
        .fold(0.0, f64::max)
}

/// The pin's area estimate of a box: half its surface, the larger of a face's projections.
fn area_estimate(sides: Vec3) -> f64 {
    let a = sides.x * sides.y + sides.y * sides.z + sides.z * sides.x;
    if a > 0.0 {
        a
    } else {
        let d = sides.x.max(sides.y).max(sides.z);
        d * d
    }
}

/// Maps the integrator's failure at `face` to the error it is.
pub(crate) fn fail(at: Entity, f: Fail) -> MassError {
    match f {
        // (a cut is answered by [`turn::integrate`]; none comes here)
        Fail::Step | Fail::Cut => MassError::Defect(MassDefect::StepControl { at }),
        Fail::NotFinite => MassError::Defect(MassDefect::IntegrandNotFinite { at }),
        Fail::Exhausted(limit) => MassError::Exhausted { limit },
        Fail::Cancelled => MassError::Cancelled,
    }
}

/// A piece's `u` and its `v` where its crossings are searched, each `(t, coordinate)`: at the
/// samples of [`crossing_samples`] and, on a net, where it passes a line those do not show.
struct Searched {
    us: Vec<(f64, f64)>,
    vs: Vec<(f64, f64)>,
}

impl Searched {
    fn of(samples: &[At]) -> Self {
        Self {
            us: samples.iter().map(|(t, q)| (*t, q[0])).collect(),
            vs: samples.iter().map(|(t, q)| (*t, q[1])).collect(),
        }
    }
}

/// The samples of [`crossing_samples`] of a piece, in order.
fn crossing_places(p: &Piece<'_>) -> Vec<At> {
    let curve = match p.path {
        Path::Curve { curve, .. } => Some(curve),
        Path::Segment { .. } => None,
    };
    let samples = crossing_samples(curve, (p.lo, p.hi), SAMPLES, |t| p.point(t));
    samples.iter().map(|(t, q)| (*t, [q.x, q.y])).collect()
}

/// The part of what a face's pieces are held to that the lines passed unseen may hide: a thousandth.
const UNSEEN: f64 = 1.0 / 1024.0;
/// How many times the face's mean the integrand is taken to be there, in what is stated for it: an
/// estimate that no bound of the integrand stands behind. A net with a cell far steeper than the rest
/// of it, under the very place, hides more than this says.
const STEEP: f64 = 16.0;

/// Where a face's trims run over the lines of its surface.
struct Passed {
    /// Each piece's on a net, whose reach they are all read for; none on any other surface, where each
    /// piece's are made as it is read.
    pieces: Vec<Searched>,
    /// The ranges the lines are looked for in: the trims' at [`SAMPLES`] of each, and as far as they
    /// are searched where they pass a knot line of a net beyond that.
    reach: [(f64, f64); 2],
    /// At most the area between the trims and the lines they pass unseen, in `u v`, as far as they
    /// were enclosed.
    unseen: f64,
    /// The area of `seen` for each trim that was not enclosed all along. It is an allowance and bounds
    /// nothing: such a trim may leave the ranges its samples have.
    unknown: f64,
    /// Whether a search ended with a place that can hide more than asked, or that has no finite
    /// enclosure.
    open: bool,
}

/// Where the `pieces` of a face, `seen` over these ranges at [`SAMPLES`] of each, pass the lines of
/// `surface`, to `part` of the area of the ranges.
///
/// On a net every line a trim passes has to be known, and where. The inner integral is cut at the
/// lines it is given, and across one it is not its rule reads two spans as one; the outer one is
/// cut where the trim crosses them, and a bump of the trim over a line that no node falls on is in
/// no value and in no error. The samples show most of them, and [`hidden`] finds the others from
/// the trim's enclosures (PF9549: a ball's net whose rim runs over the knot at `v = 0.8642` as far
/// as 0.8658, and at 16 samples as far as 0.8558). A fitted trim along a knot line wanders over it
/// by its own error everywhere: what that hides is told instead of being cut out bend by bend. The
/// lines of the other kinds are places to cut at, with the same formula on either side
/// ([`surface_breaks`]).
///
/// Where no line is passed that the samples do not show, the ranges are `seen` to the bit, and
/// every sum with them.
///
/// A trim with no finite enclosure over the whole of it is enclosed in shorter stretches. Where one
/// has none however short, or the search is given up, the face says so ([`Passed::open`]).
///
/// perf: one enclosure of a trim that goes one way, and of one that does not a few for each of its
/// turns: charged, one unit for each and for 64 samples it runs over, and one for 256 knots gone over
/// for the lines in its range.
fn passed(
    surface: &Surface,
    seen: [(f64, f64); 2],
    part: f64,
    pieces: &[Piece<'_>],
    meter: &mut Meter<'_>,
) -> Result<Passed, Fail> {
    if surface.net().is_none() {
        return Ok(Passed {
            pieces: Vec::new(),
            reach: seen,
            unseen: 0.0,
            unknown: 0.0,
            open: false,
        });
    }
    let wide = seen.map(|(lo, hi)| hi - lo);
    let most = part * wide[0] * wide[1];
    let least = Least {
        far: seen.map(|(lo, hi)| gamma(PCURVE_ROUNDINGS) * larger(lo.abs(), hi.abs())),
        area: most / pieces.len().max(1) as f64,
    };
    let (mut unseen, mut unknown, mut open) = (0.0, 0.0, false);
    let mut all = Vec::with_capacity(pieces.len());
    for p in pieces {
        let point = |t| {
            let q = p.point(t);
            [q.x, q.y]
        };
        let mut samples = crossing_places(p);
        if let (Path::Curve { curve, .. }, false) = (&p.path, p.straight()) {
            let over = |a: f64, b: f64| {
                let j = curve.enclose_jet_over(a, b);
                let [d] = j.d;
                Over {
                    at: [j.point.x, j.point.y],
                    slope: [d.x, d.y],
                }
            };
            let mut pay = |work: u64| meter.charge_aside(work);
            let found = search(
                &samples,
                |d, x, pay| {
                    let dir = if d == 0 { Dir::U } else { Dir::V };
                    cell_lines_paid(surface, dir, (x.lo, x.hi), pay)
                },
                (least, wide[0] * wide[1]),
                over,
                point,
                &mut pay,
            )?;
            open |= found.open;
            unseen += found.unseen;
            unknown += found.unknown;
            if !found.at.is_empty() {
                samples.extend(found.at);
                samples.sort_by(|x, y| x.0.total_cmp(&y.0));
            }
        }
        all.push(Searched::of(&samples));
    }
    let mut reach = seen;
    // How far past `at` the trims pass a line beyond it, `line` being the first there: they do
    // where that is more than is left unseen.
    let mut beyond = |line: Option<f64>, to: f64, far: f64, across: f64| {
        let Some(line) = line else { return false };
        let deep = (to - line).abs();
        if deep <= far {
            return false;
        }
        if deep * across > most {
            return true;
        }
        unseen += deep * across;
        false
    };
    let grow = |(lo, hi): (f64, f64), &(_, c): &(f64, f64)| (lo.min(c), hi.max(c));
    let us = all.iter().flat_map(|s| &s.us).fold(seen[0], grow);
    let vs = all.iter().flat_map(|s| &s.vs).fold(seen[1], grow);
    let [u, v] = &mut reach;
    for (dir, own, to, far, across) in [
        (Dir::U, u, us, least.far[0], wide[1]),
        (Dir::V, v, vs, least.far[1], wide[0]),
    ] {
        let mut lines = |over| cell_lines_paid(surface, dir, over, &mut |n| meter.charge_aside(n));
        if to.0 < own.0 && beyond(lines((to.0, own.0))?.last().copied(), to.0, far, across) {
            own.0 = to.0;
        }
        if own.1 < to.1 && beyond(lines((own.1, to.1))?.first().copied(), to.1, far, across) {
            own.1 = to.1;
        }
    }
    Ok(Passed {
        pieces: all,
        reach,
        unseen,
        unknown,
        open,
    })
}

/// What the inner integral reads.
struct Inner<'n> {
    /// The surface whose jets are read on the cell's side of each knot.
    surface: &'n Surface,
    set: Set,
    reference: Vec3,
    /// What its points and derivatives are summed from.
    terms: Terms,
    /// Whether the integrand along `v` is a low polynomial: a plane's or a ruled quadric's.
    low: bool,
    /// Whether every component is a polynomial of degree 5 at most along `v`, so one piece of
    /// the 3-point Gauss rule ([`G3`]) integrates it exactly, as on a plane: a volume request
    /// on a procedural surface affine along `v` ([`Surface::affine_along_v`]). Its point is
    /// affine in `v`, and so are `S_u` and the normal `S_u x S_v` (`S_v` is constant along
    /// the line), so `n_z` and `z n_z` are of degree 2 at most. The pin takes the rule on
    /// planes only (#23863); truth over pin (12-08, SD221). The area terms `|n|` are the
    /// root of a quadratic along the line and keep the face's rule and estimate.
    flux_exact: bool,
    /// The widest span taken by the 3-point rule.
    short: f64,
    accuracy: f64,
    /// Per component, the floor per unit of `u` times `v`.
    density: [f64; MAX_COMPONENTS],
    /// The surface's `v` breaks inside the face's `v` range. None on a procedural surface
    /// affine along `v` ([`Surface::affine_along_v`]), read from its definition: its point
    /// is a polynomial along `v`, so its fitted net's `v` knots (the fit's, not the
    /// definition's) break nothing it integrates, and neither the inner integrals nor the
    /// trims are cut there (12-09, SD221). A net read in place of it ([`Local`]) keeps its
    /// knots, which are its own.
    v_breaks: Vec<f64>,
    /// A plane's origin and axes, read once: its sample is then `O + X u + Y v` with the
    /// axes themselves as derivatives, the arithmetic of `Plane::point` and `Plane::jet`
    /// without recomputing `Y = Z x X` at each sample.
    plane: Option<PlaneAxes>,
    /// Whether the samples' reported rounding bounds their noise ([`Terms::with_polygon`]):
    /// then a piece whose rules differ by no more than it passes, the rounding added to
    /// its error, as the outer rule does for a pcurve's polygon (74 `MR2a` as built).
    counted: bool,
    /// A moved net, or one read in place by a stuck face's last attempt: its terms where each
    /// sample reads it, in place of `terms`. The one in place has its `u` slope bounded over the
    /// span at each inner integral's `u` alone, not the face's whole `u` range, so one short span
    /// (a blend's net ending a station gap short of its run) states its own noise and no other's
    /// (88 `PF99`).
    net: Option<NetRead<'n>>,
    /// An exact offset read by a stuck face's last attempt (row `PF2951`): its rounding at
    /// each sample bounded by the offset's own enclosure there ([`Terms::Enclosed`]), in
    /// place of its fitted net's polygon, which is not what is evaluated.
    offset: Option<&'n scx_surface::Offset>,
    /// An exact offset's rough spans, in its first attempt; none where it has none.
    rough: Option<Rough<'n>>,
    /// How the integrals along `v` and along `u` are watched for the normal turning over: not
    /// at all on a plane, cylinder, cone, sphere or torus, nor for a volume.
    along_v: Watch,
    along_u: Watch,
}

/// The spans between an exact offset's break lines on which its samples round by more than a
/// face's first attempt holds a piece to, and by far more than on the others ([`ROUGH`]). The first
/// partials of an offset are read from its base's second, and those round at the base's polygon over
/// the knot gap twice: on a net carried on past its end by a span of 2e-6 the rules of an inner
/// integral differ by that however it is cut, and it halved 100,000 times before the face was given
/// up and integrated again.
///
/// On such a span the samples' enclosed rounding is read too, and a piece that misses its accuracy
/// by no more than it passes and states it ([`Tol::noise`]). A span not told is integrated as before,
/// its face going to the last attempt if it is stuck.
struct Rough<'n> {
    offset: &'n scx_surface::Offset,
    /// The `u` lines ([`cell_lines`]), and whether the cell below each, and past the last, is rough.
    lines: &'n [f64],
    cells: Vec<bool>,
    /// Whether the span below each of [`Inner::v_breaks`], and past the last, is rough.
    spans: Vec<bool>,
}

/// The normals an outer integral's sample reads for [`turn`]: at the two ends of each inner
/// window, each times the half of its window it stands for.
#[derive(Default)]
struct Reads {
    places: Vec<Place>,
    normals: Vec<Vec3>,
}

/// An end of an inner window.
struct Place {
    v: f64,
    /// Into the window.
    side: Approach,
    half: f64,
    /// Whether it is the inner integral's own end, which moves along a trim, not a line the
    /// surface is cut at.
    moves: bool,
}

impl Reads {
    /// Into `row` the normals on the line `u` read from `side` at the last sample's places, an
    /// end that moves at `v`, each times `scale` too.
    #[allow(clippy::too_many_arguments)]
    fn again(
        &self,
        surface: &Surface,
        jets: &mut SurfaceJets<'_, 1>,
        (u, side): (f64, Approach),
        v: f64,
        scale: f64,
        row: &mut Vec<Vec3>,
        meter: &mut Meter<'_>,
    ) -> Result<(), Fail> {
        meter.charge(self.places.len() as u64)?;
        let (u, side) = in_span(surface, ParamAxis::U, u, side);
        let mut line = jets.iso_u(u, side);
        for p in &self.places {
            let at = if p.moves { v } else { p.v };
            row.push(normal_on(surface, &mut line, at, p.side)? * (p.half * scale));
        }
        Ok(())
    }
}

/// The side a range's `end` is read from.
fn inside(end: End) -> Approach {
    match end {
        End::Stop => Approach::Below,
        End::Start | End::Inside => Approach::Above,
    }
}

/// `S_u x S_v` on a line at `v`, read from `side`.
// Out of line: the few reads of a normal alone leave the samples' own evaluation inlined.
#[inline(never)]
fn normal_on(
    surface: &Surface,
    line: &mut IsoU<'_, '_, 1>,
    v: f64,
    side: Approach,
) -> Result<Vec3, Fail> {
    let (v, side) = in_span(surface, ParamAxis::V, v, side);
    let j = line.jet(v, side);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(Fail::NotFinite);
    };
    Ok(su.cross(sv))
}

/// A plane's origin and its `x` and `y` axes.
#[derive(Clone, Copy)]
struct PlaneAxes {
    origin: Point3,
    x: Vec3,
    y: Vec3,
}

impl PlaneAxes {
    fn of(surface: &Surface) -> Option<Self> {
        let Surface::Plane(k) = surface else {
            return None;
        };
        let frame = k.frame();
        Some(Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
        })
    }
}

/// The largest of an inner integrand and of its change along `u`, per component, over the
/// nodes of one `G(u, v)`.
#[derive(Clone, Copy)]
struct Peaks {
    f: [f64; MAX_COMPONENTS],
    du: [f64; MAX_COMPONENTS],
    /// The part of the last `G`'s stated error that comes from its rough spans ([`Rough`]).
    noise: [f64; MAX_COMPONENTS],
}

impl Peaks {
    const ZERO: Self = Self {
        f: [0.0; MAX_COMPONENTS],
        du: [0.0; MAX_COMPONENTS],
        noise: [0.0; MAX_COMPONENTS],
    };
}

/// The cell between two of the surface's `u` break lines that one trim window runs in. A
/// window is cut at every crossing of a line the search finds, so its samples lie in one
/// cell; but a trim that touches a line without crossing it (a fitted seam pcurve tangent
/// to the period line, PF1779) has samples that round onto the line or a few roundings past
/// it. Read there from the line's far side, the integrand takes the next piece of the
/// surface (across the period line, the other end of a closed net, whose partials need not
/// match), and jumps back and forth at the rounding's scale, which halving never resolves
/// (SD139: the coil wire's two seam windows took 865,000 of 905,000 evaluations). Such a
/// sample is read on the line from the window's own side: the same point within the
/// sample's own rounding, which its error already carries.
#[derive(Clone, Copy)]
struct Cell {
    lo: f64,
    hi: f64,
}

impl Cell {
    /// The cell of `lines` (ascending) holding `u`, unbounded past the outermost lines.
    fn of(lines: &[f64], u: f64) -> Self {
        let i = lines.partition_point(|&k| k <= u);
        Self {
            lo: i
                .checked_sub(1)
                .and_then(|j| lines.get(j))
                .copied()
                .unwrap_or(f64::NEG_INFINITY),
            hi: lines.get(i).copied().unwrap_or(f64::INFINITY),
        }
    }

    /// The cell as [`Self::of`], of a window of a face of extent `(start, end)`.
    ///
    /// The face's extent `(start, end)` may pass its first or last line by a rounding of `u`
    /// alone: a trim that starts on the line and is stored a rounding below it. A window in
    /// that sliver is in the face's first (last) cell, and its samples are read on the line
    /// from the face's side, never from the net's span past it (PF2692: a thread's groove
    /// flank, its trim one ulp below the radial law's knot where the face starts, was read
    /// from the span below, and `G` jumped by 7.5e-4 of itself where `u` reached the knot).
    fn within(lines: &[f64], u: f64, (start, end): (f64, f64)) -> Self {
        let sliver = |line: f64, at: f64| (line - at).abs() <= gamma(PCURVE_ROUNDINGS) * at.abs();
        let u = match (lines.first(), lines.last()) {
            (Some(&first), _) if u < first && sliver(first, start) => first,
            (_, Some(&last)) if u >= last && last < end && sliver(last, end) => last.next_down(),
            _ => u,
        };
        Self::of(lines, u)
    }

    /// The cell as [`Self::within`], for a window of a strip beside a trim whose `lines` are taken
    /// past the face's extent: the line nearest an end of the extent and within `du` of it is that
    /// end, whichever side of it the end rounds to, and the window is in the face's own cell. So a
    /// strip along the crease a face ends on is never read past it. A line on the end to the bit is
    /// the nearest, whatever other knot stands a rounding from it; of two as near, the outer one.
    fn beside(lines: &[f64], u: f64, (start, end): (f64, f64), du: f64) -> Self {
        let near = |at: f64, outer_below: bool| {
            let i = lines.partition_point(|&k| k < at);
            let below = i.checked_sub(1).and_then(|j| lines.get(j)).copied();
            let line = match (below, lines.get(i).copied()) {
                (Some(a), Some(b)) => {
                    let (to_a, to_b) = (at - a, b - at);
                    let a_first = to_a < to_b || (to_a <= to_b && outer_below);
                    Some(if a_first { a } else { b })
                }
                (a, b) => a.or(b),
            };
            line.filter(|k| (k - at).abs() <= du)
        };
        let u = match (near(start, true), near(end, false)) {
            (Some(first), _) if u < first => first,
            (_, Some(last)) if u >= last => last.next_down(),
            _ => u,
        };
        Self::of(lines, u)
    }

    /// Where and from which side the surface is read for a sample at `u` with rounding `du`.
    /// Within `du` of the cell's upper line, from below, at the line where `u` lies past it;
    /// within `du` of its lower line, from above, at that line where `u` lies below it;
    /// elsewhere `u` from above (a farther sample is a crossing the search missed, left as
    /// it is). A sample on the upper line itself is the window's end rounded onto it, and the
    /// window lies below: read from above, where the knot is a crease of the net, `G` jumps
    /// there and halving never passes it. So at a face's last knot (PF2015: by 6e-6 of itself)
    /// and at an inner one (PF6898: the join of two trims at a corner, a few roundings long and
    /// ending on the knot). A sample inside the cell keeps its place, so
    /// the integrand stays smooth along the window; only the side it is read from turns to
    /// the cell's, which on a closed surface keeps a sample a rounding below the period line
    /// on its own copy of the net.
    fn read(self, u: f64, du: f64) -> (f64, Approach) {
        if (u - self.hi).abs() <= du {
            (u.min(self.hi), Approach::Below)
        } else if (u - self.lo).abs() <= du {
            (u.max(self.lo), Approach::Above)
        } else {
            (u, Approach::Above)
        }
    }
}

/// The roundings a curved analytic surface's point is taken to carry, of its local terms'
/// size per axis: the local point's own (a radius times a cosine and its trigonometry's),
/// its products by the axes, and the additions after them (72 §14.31).
pub(crate) const POINT_ROUNDINGS: u32 = 8;
/// A plane's point `(O + X u) + Y v` per axis: a product and two additions on the `u` term,
/// one less on the `v` term. Its derivatives are its axes, stored: no rounding.
const PLANE_ROUNDINGS: u32 = 3;
/// The roundings of the frame's origin in an analytic surface's point: the jets add it
/// last (one), the plane's point after its `u` term (two). Far from the world's origin it
/// is most of the point, and of its rounding.
const ORIGIN_ROUNDINGS: u32 = 2;
/// The roundings each of an analytic surface's first derivatives is taken to carry, of its
/// terms' size per axis.
const DERIVATIVE_ROUNDINGS: u32 = 8;
/// The roundings a pcurve's point and derivative are taken to carry, of their size: a line
/// or a circle's centre and radius terms, or a cubic's de Boor steps.
const PCURVE_ROUNDINGS: u32 = 8;

/// A bound of the rounding of a pcurve's point `q`, summed from terms of the size `build`
/// ([`conic_size`]).
fn point_rounding(q: Point2, build: f64) -> f64 {
    gamma(PCURVE_ROUNDINGS) * q.x.abs().max(q.y.abs()).max(build)
}

/// As [`point_rounding`], of one coordinate `x` of the point alone, `build` its own of
/// [`conic_sizes`]: the other coordinate may be larger by any factor.
fn coordinate_rounding(x: f64, build: f64) -> f64 {
    gamma(PCURVE_ROUNDINGS) * larger(x.abs(), build)
}

/// The knot lines the strips beside a net's trims are read by, found once for all of a face's strips.
/// A strip is read from its window's own side of a line, as the trims' integrals are ([`Cell`]): a
/// wall that cuts a face along its crease leaves a trim that rounds to either side of the line
/// (PF11304).
struct Across {
    /// Per axis the lines ([`strip_lines`]) and the face's extent.
    axes: [(Vec<f64>, (f64, f64)); 2],
}

impl Across {
    /// The lines of `surface` over the extent `u` by `v`, for pieces of up to `builds`
    /// ([`Piece::builds`]).
    fn of<E>(
        surface: &Surface,
        [u, v]: [(f64, f64); 2],
        builds: [f64; 2],
        mut pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut along = |dir, extent: (f64, f64), build| {
            let past = Self::past(extent, build);
            let over = (extent.0 - past, extent.1 + past);
            strip_lines(surface, dir, over, &mut pay).map(|lines| (lines, extent))
        };
        let [bu, bv] = builds;
        Ok(Self {
            axes: [along(Dir::U, u, bu)?, along(Dir::V, v, bv)?],
        })
    }

    /// How far an end of the extent may stand off the line it is on, along one axis.
    fn past((lo, hi): (f64, f64), build: f64) -> f64 {
        coordinate_rounding(larger(lo.abs(), hi.abs()), build)
    }

    /// The cells of a window about `mid`, of a piece of the sizes `builds`.
    fn cells(&self, mid: Point2, builds: [f64; 2]) -> [Beside; 2] {
        let [(us, u), (vs, v)] = &self.axes;
        let [bu, bv] = builds;
        [
            Beside::of(us, mid.x, *u, Self::past(*u, bu)),
            Beside::of(vs, mid.y, *v, Self::past(*v, bv)),
        ]
    }

    /// Where, and from which sides, a sample `q` of such a window is read.
    fn read([u, v]: [Beside; 2], q: Point2) -> [StripPlace; 2] {
        [u.read(q.x), v.read(q.y)]
    }
}

/// The cell a strip's window runs in along one axis.
#[derive(Clone, Copy)]
struct Beside {
    cell: Cell,
    /// The face's extent.
    extent: (f64, f64),
    /// How far a sample may stand off a line by rounding: by the extent's, for near the parameter 0
    /// its own size says nothing of it.
    past: f64,
}

impl Beside {
    /// Of the window at `u` of a face of `extent`, whose ends may stand `past` off a line.
    fn of(lines: &[f64], u: f64, extent: (f64, f64), past: f64) -> Self {
        Self {
            cell: Cell::beside(lines, u, extent, past),
            extent,
            past,
        }
    }

    /// The place of a sample at `x`: its own, on the cell's upper line and past it read from below,
    /// else from above. One a rounding outside the cell has the line it left too: where the face ends
    /// on that line to the bit, the sample is on it, and elsewhere it may be ([`StripPlace::line`]).
    fn read(self, x: f64) -> StripPlace {
        let Cell { lo, hi } = self.cell;
        let (side, left) = if x > hi {
            (Approach::Below, Some((hi, self.extent.1)))
        } else if x < lo {
            (Approach::Above, Some((lo, self.extent.0)))
        } else if x >= hi {
            (Approach::Below, None)
        } else {
            (Approach::Above, None)
        };
        match left.filter(|(line, _)| (x - line).abs() <= self.past) {
            Some((line, end)) if line.to_bits() == end.to_bits() => StripPlace::at(line, side),
            Some((line, _)) => StripPlace {
                x,
                side,
                line: Some(line),
            },
            None => StripPlace::at(x, side),
        }
    }
}

/// Where a strip's sample is read along one axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct StripPlace {
    /// The parameter, and the side it is read from.
    pub(crate) x: f64,
    pub(crate) side: Approach,
    /// The line a rounding away that the sample may stand for, where the surface is the same there
    /// to rounding: only the surface can tell ([`FaceRail::on_line`]).
    pub(crate) line: Option<f64>,
}

impl StripPlace {
    /// At `x` read from `side`, and nowhere else.
    pub(crate) const fn at(x: f64, side: Approach) -> Self {
        Self {
            x,
            side,
            line: None,
        }
    }
}

/// The part of its face a span of a trim runs over, or of its edge a span of a strip, below
/// which the 5-point rule is tried first. A trim cut into thousands of spans by its own knots
/// has as many pieces whatever the accuracy, each far smoother than the larger rule needs.
const SMALL: f64 = 1.0 / 256.0;

/// How many times the least of the spans in its direction an enclosed rounding is where its span is
/// rough ([`Rough`]), which is also more than what a first attempt holds a piece to. Far from the
/// origin the rounding is the coordinates' on every span, and no short one is what stops a face:
/// 100 m out it was at most 630 times the least. The shelled panels' short spans were 3.5 million
/// times and more, and others of theirs, which stop nothing, up to 140,000.
const ROUGH: f64 = 5e5;

/// The evaluations an offset's enclosure at a point is charged as.
const ENCLOSED_WORK: u64 = 8;

/// The rules of a trim's span, `small` as [`SMALL`] says.
const fn outer(small: bool) -> &'static [&'static Rule] {
    if small { &[&K5, &K7] } else { &[&K7] }
}

/// The share of the asked accuracy a band's cells are held to: they are few beside the trims'
/// samples, so holding them closer costs little and keeps their estimates out of the sum.
const CELL: f64 = 0.1;

/// The roundings of a component's own evaluation from the point and normal: the powers,
/// the products, the normal's length.
pub(crate) const EVAL_ROUNDINGS: u32 = 10;

/// A bound of the rounding of a NURBS pcurve's derivative over `[a, b]`, from its control
/// polygon (research 75 §13.77).
///
/// The derivative is the sum `Σ N'_i P_i` (over `w` and less `w' C` for a rational curve).
/// Its terms are of the polygon's size over the knot gaps, not of the derivative's: where
/// the points are close together and far from the origin they cancel, and the sum's rounding
/// is that of the terms. On a span `Σ |N'_i| <= 2 p / g`, `g` the least gap
/// `U[j + p] - U[j]` of the degree `p - 1` functions there; each term carries the basis
/// recurrences' and the sum's roundings, `4 p + 8` in all. A rational curve's
/// numerator and weight derivatives are bounded alike, and the quotient adds the point's
/// rounding times the weight's derivative: each over the least weight. The largest over
/// the spans `[a, b]` meets.
fn derivative_rounding<const D: usize>(curve: &NurbsCurve<D>, a: f64, b: f64) -> f64 {
    derivative_error(curve, (a, b), 0.0)
}

/// The control points of the spans of `curve` that `[a, b]` meets, found by search as
/// [`derivative_error`] finds its first.
fn window_points(curve: &NurbsCurve<3>, a: f64, b: f64) -> &[[f64; 3]] {
    let (p, knots, points) = (curve.degree(), curve.knots(), curve.points());
    let first = p.max(knots.partition_point(|&k| k <= a).saturating_sub(1));
    let last = knots.partition_point(|&k| k < b).saturating_sub(1);
    let last = last.clamp(p, points.len().saturating_sub(1));
    points.get(first.min(last) - p..=last).unwrap_or(points)
}

/// A bound of the rounding of a spline's point over `[a, b]`, per axis: the sum `Σ N_i P_i` has
/// terms of its control points' size, which its basis functions, not negative and one in sum, share
/// out, and each carries the roundings [`derivative_rounding`] counts. A rational curve's weights
/// share it out alike, and its quotient carries the weights' own sum's too. Without bound where the
/// roundings overflow a count.
fn spline_point_rounding(curve: &NurbsCurve<3>, a: f64, b: f64) -> f64 {
    let Ok(rounds) = u32::try_from(4 * curve.degree() + 8) else {
        return f64::INFINITY;
    };
    let points = window_points(curve, a, b).iter().flatten();
    let size = points.fold(0.0_f64, |m, x| larger(x.abs(), m));
    let sums = if curve.weights().is_some() { 2.0 } else { 1.0 };
    sums * gamma(rounds) * size
}

/// [`derivative_rounding`] of a curve moved with its control points each off by up to `off`
/// ([`NurbsCurve::less`]): as [`Polygon::moved`], over the same spans.
fn derivative_error<const D: usize>(curve: &NurbsCurve<D>, (a, b): (f64, f64), off: f64) -> f64 {
    let p = curve.degree();
    let knots = curve.knots();
    let points = curve.points();
    let weights = curve.weights();
    let Ok(rounds) = u32::try_from(4 * p + 8) else {
        return f64::INFINITY;
    };
    let domain = curve.domain();
    let (a, b) = (a.max(domain.min()), b.min(domain.max()));
    let (mut most, mut moved) = (0.0_f64, 0.0_f64);
    // The knots do not fall, so the spans `[a, b]` meets start at the last knot not past
    // `a` and stop at the first not before `b`: found by search, not by a walk from the
    // first span, so a pcurve of many spans cut into many windows costs each window its
    // own spans only.
    let first = p.max(knots.partition_point(|&k| k <= a).saturating_sub(1));
    for s in first..points.len() {
        let (Some(&lo), Some(&hi)) = (knots.get(s), knots.get(s + 1)) else {
            break;
        };
        if lo.partial_cmp(&b) != Some(core::cmp::Ordering::Less) {
            break;
        }
        if !(lo < hi && hi > a) {
            continue;
        }
        let gap = (s + 1 - p..=s)
            .filter_map(|j| Some(knots.get(j + p)? - knots.get(j)?))
            .fold(f64::INFINITY, f64::min);
        let Some(near) = points.get(s - p..=s) else {
            continue;
        };
        let reach = 2.0 * p as f64 / gap;
        let size = near
            .iter()
            .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
        let bound = match weights.and_then(|w| w.get(s - p..=s)) {
            None => {
                moved = moved.max(off * reach);
                reach * size
            }
            Some(w) => {
                let (least, largest) = w
                    .iter()
                    .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
                let weighted = near.iter().zip(w).fold(0.0_f64, |m, (q, x)| {
                    q.iter().fold(m, |m, c| m.max((c * x).abs()))
                });
                moved = moved.max(2.0 * off * reach * (1.0 + largest / least));
                reach * (weighted + size * largest) * (1.0 + largest / least) / least
            }
        };
        most = most.max(bound);
    }
    gamma(rounds) * most + moved
}

/// [`derivative_error`] at the one place `t`, read from above.
pub(crate) fn derivative_error_at<const D: usize>(curve: &NurbsCurve<D>, t: f64, off: f64) -> f64 {
    let d = curve.domain();
    derivative_error(curve, beside((d.min(), d.max()), t, Approach::Above), off)
}

/// The rounding of an exact pcurve's `u` derivative ([`OnChart`]: a 3-D curve through an
/// analytic surface's chart inverse) over one window of the trim, where its 3-D curve is a
/// NURBS curve (88 `PF1140`).
///
/// The chart is exact, but the 3-D curve's derivative carries its polygon's rounding
/// ([`derivative_rounding`]): a fitted edge curve whose knots are close together has
/// derivatives far below its terms, and their rounding, taken through the chart, makes the
/// pcurve's `u` derivative noisy far above its own size (a trimmed torus face's edges at
/// 1e-12, the trim's derivative noisy at 1e-11 of itself). At a point the chart's first
/// derivative is linear in the 3-D curve's, so a derivative off by up to `r` on each axis
/// moves `u'` by up to `r` times the sum of `|u'|` the chart gives each axis's unit vector:
/// the inverse Jacobian's `u` row, read at the sample. A NURBS pcurve's own polygon
/// rounding is [`derivative_rounding`] alone.
///
/// A line's, a circle's or an ellipse's (a closed form's) is read only in a stuck face's last
/// attempt ([`InnerError::Noise`]; PF4430): its point and derivative round at their terms'
/// size about the chart's origin (the centre's offset and the radius or semi-axes,
/// [`PCURVE_ROUNDINGS`] each), and near a ball's pole the chart magnifies that. There `u`
/// turns about the axis at the rate of the point's distance `rho` from it, so a point off by
/// `r` moves `u` by `r` times the Jacobian's row (`~ 1 / rho`) and `u'` by `r` times the
/// chart's second derivative along the tangent (`~ |C'| / rho^2`): a weld's circle passing
/// 2.8e-5 from a ball's pole at R 20, in a frame turned off the world's axes, has samples of
/// `u'` noisy at 2e-10 of themselves, which halving never resolves at 1e-10. The second
/// derivative's row is read by polarisation, `H(C', e) = (Q(C' + s e) - Q(C' - s e)) / 4 s`
/// with `Q(v)` the chart's second derivative along `v` (a zero acceleration) and `s = |C'|`,
/// exact in exact arithmetic. A face that converges never reaches that attempt: its result is
/// the same bits as without it.
///
/// A NURBS curve's point is read there too (PF10296): it rounds at its control points' size
/// ([`spline_point_rounding`]). The section of a ball of 10 and a post passing 1e-5 from the
/// ball's pole, both turned off the world's axes, has the same noise as the weld's circle.
struct ChartNoise<'c> {
    curve: &'c OnChart,
    /// [`derivative_rounding`] of the 3-D curve over the window, at its own parameter; a
    /// closed form's derivative's rounding per axis.
    rounding: f64,
    /// The curve's point's rounding per axis about the chart's origin; zero for a NURBS curve
    /// outside a stuck face's last attempt (88 `PF1140` reads its derivative alone).
    point: f64,
}

impl<'c> ChartNoise<'c> {
    /// `None` where the 3-D curve is not a NURBS curve (or, with `exact`, a line, a circle
    /// or an ellipse) or its bound is not finite.
    fn of(curve: &'c OnChart, a: f64, b: f64, exact: bool) -> Option<Self> {
        let shift = curve.shift();
        let (ca, cb) = (shift.unapply(a), shift.unapply(b));
        let o = curve.chart().frame().origin();
        let far = |c: Point3| max_abs(c - o);
        let g = gamma(PCURVE_ROUNDINGS);
        let (rounding, point) = match curve.curve() {
            Curve::Nurbs(c) => {
                let point = if exact {
                    spline_point_rounding(c, ca.min(cb), ca.max(cb))
                        + g * max_abs(o - Point3::new(0.0, 0.0, 0.0))
                } else {
                    0.0
                };
                (derivative_rounding(c, ca.min(cb), ca.max(cb)), point)
            }
            Curve::Circle(c) if exact => {
                let r = c.radius().mm();
                (g * r, g * (far(c.frame().origin()) + r))
            }
            Curve::Ellipse(e) if exact => {
                let r = e.semi_x().mm().max(e.semi_y().mm());
                (g * r, g * (far(e.frame().origin()) + r))
            }
            Curve::Line(l) if exact => {
                let d = max_abs(l.direction());
                (g * d, g * (far(l.origin()) + d * ca.abs().max(cb.abs())))
            }
            _ => return None,
        };
        (rounding.is_finite() && rounding > 0.0 && point.is_finite()).then_some(Self {
            curve,
            rounding,
            point,
        })
    }

    /// The control points [`Self::of`] walks over `[a, b]`, twice at most: none on a closed form.
    fn work(curve: &OnChart, a: f64, b: f64) -> u64 {
        let shift = curve.shift();
        let (ca, cb) = (shift.unapply(a), shift.unapply(b));
        match curve.curve() {
            Curve::Nurbs(c) => 2 * window_points(c, ca.min(cb), ca.max(cb)).len() as u64,
            _ => 0,
        }
    }

    /// A bound of how far an exact pcurve's roundings can part its `u`'s run over `[lo, hi]` from
    /// the sum of `u'` at the `nodes`: the point's at the two ends, and the derivative's at each
    /// node by its weight. Beside a pole the derivative's is far larger at an end than at any
    /// node, and could excuse a run that is missing. The 3-D curve's point is taken to round
    /// at its size about the world's origin and the chart's, whatever its kind.
    fn run(curve: &'c OnChart, (lo, hi): (f64, f64), nodes: Nodes<'_>) -> f64 {
        // A spline's point is read at its own size below, as it was before the last attempt read it.
        let own = Self::of(curve, lo, hi, !matches!(curve.curve(), Curve::Nurbs(_)));
        let o = curve.chart().frame().origin();
        let g = gamma(PCURVE_ROUNDINGS);
        let read = |t: f64| {
            let c = curve
                .curve()
                .jet_over::<f64, 1>(curve.shift().unapply(t), Approach::Above);
            let [d] = c.d;
            let size = max_abs(c.point - o) + max_abs(o - Point3::new(0.0, 0.0, 0.0));
            let (rounding, point) = own.as_ref().map_or((0.0, 0.0), |n| (n.rounding, n.point));
            let noise = Self {
                curve,
                rounding: larger(g * max_abs(d), rounding),
                point: larger(g * size, point),
            };
            let (_, _, along, moved) = noise.at(t);
            (along, moved)
        };
        read(lo).1 + read(hi).1 + nodes.map(|(t, w)| w * read(t).0).sum::<f64>()
    }

    /// The pcurve's point and derivative at `t`, the same bits as its own jet, and the bound
    /// of `u'`'s rounding there: the 3-D curve's jet is evaluated once, then taken through
    /// the chart with its derivative and with each axis's unit vector. The bound is `0`
    /// where the chart's map is not finite (on a turn's axis), which adds nothing.
    ///
    /// Also the bound of the uv point's rounding there, from the 3-D curve's point's
    /// ([`Self::point`]).
    fn at(&self, t: f64) -> (Point2, Vec2, f64, f64) {
        let mut seen = None;
        let j = self.curve.jet_through::<f64, 1>(t, Approach::Above, |at| {
            let c = self.curve.curve().jet_over::<f64, 1>(at, Approach::Above);
            seen = Some(c);
            c
        });
        // A closed form's own jet is taken about the chart's origin, not in place less it:
        // the pcurve's samples elsewhere are those bits.
        let j = if self.point > 0.0 {
            self.curve.jet::<1>(t, Approach::Above)
        } else {
            j
        };
        let [d] = j.d;
        let Some(CurveJet {
            point,
            d: [tangent],
        }) = seen
        else {
            return (j.point, d, 0.0, 0.0);
        };
        let axes = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let (mut reach, mut reach_v) = (0.0, 0.0);
        for e in axes {
            let [w] = self
                .curve
                .jet_through::<f64, 1>(t, Approach::Above, |_| CurveJet { point, d: [e] })
                .d;
            reach += w.x.abs();
            reach_v += w.y.abs();
        }
        let mut r = reach * self.rounding;
        let mut moved = 0.0;
        // The jets scale the `k`-th derivative by the shift's stretch to the `k`.
        let k = self.curve.shift().stretch();
        let s = tangent.length();
        // perf: in a stuck face's last attempt only, per sample that reads
        // its rounding: one more first-order jet and six second-order chart jets.
        if self.point > 0.0 && s > 0.0 && k > 0.0 {
            let zero = Vec3::new(0.0, 0.0, 0.0);
            let q = |v: Vec3| {
                let [_, w] = self
                    .curve
                    .jet_through::<f64, 2>(t, Approach::Above, |_| CurveJet {
                        point,
                        d: [v, zero],
                    })
                    .d;
                w.x
            };
            let bend = axes.iter().fold(0.0, |m, &e| {
                m + (q(tangent + e * s) - q(tangent - e * s)).abs() / (4.0 * s * k)
            });
            r += bend * self.point;
            moved = reach.max(reach_v) / k * self.point;
        }
        let finite = |x: f64| if x.is_finite() { x } else { 0.0 };
        (j.point, d, finite(r), finite(moved))
    }
}

/// A bound of the rounding of a net's first derivative along `axis`, on every axis, over
/// the spans `[lo, hi]` meets (74 `MR2a` as built): [`derivative_rounding`]'s for a surface.
///
/// The derivative is `Σ N'_i(u) N_j(v) P_ij` (over `w` and less `w_u S` for a rational
/// net). The `v` basis sums to one, so along `u` the terms are of the polygon's size times
/// `Σ |N'_i| <= 2 p / g`, `g` the least gap `U[i + p] - U[i]` of the degree `p - 1`
/// functions on those spans. A net traced in many short spans (a blend's net far out,
/// stations a floor apart) has derivatives far below those terms, so the sum rounds at the
/// terms' size, which the plain model (`gamma` of the derivative's own size) misses. Each
/// term carries both directions' basis recurrences and the sums, `4 (p + q) + 8`
/// roundings; a rational net's quotient adds the point's rounding times the weight's
/// derivative, each over the least weight. The polygon's largest point and weight stand
/// for every span's (a bound, not the least one).
fn polygon_rounding(net: &NurbsSurface<3>, axis: ParamAxis, range: (f64, f64)) -> f64 {
    Polygon::of(net).along(net, axis, range)
}

/// The place `x` read from `side`, as a range inside the one span of `[first, last]` it is read
/// on: the end span at or past either end.
fn beside((first, last): (f64, f64), x: f64, side: Approach) -> (f64, f64) {
    if x >= last {
        (last.next_down(), last)
    } else if x <= first {
        (first, first.next_up())
    } else if side == Approach::Below {
        (x.next_down(), x)
    } else {
        (x, x.next_up())
    }
}

/// The ends of `net`'s domain along `axis`.
fn ends_of(net: &NurbsSurface<3>, axis: ParamAxis) -> (f64, f64) {
    let d = net.domain();
    match axis {
        ParamAxis::U => (d.min().x, d.max().x),
        ParamAxis::V => (d.min().y, d.max().y),
    }
}

/// Where along `axis` a line of `net` at `u` read from `side` is evaluated, as a range for
/// [`Polygon::along`]: taken into the domain where the net repeats, then just above `u`, or just
/// below it read from below, and at or past either end of the domain the end span, which the line
/// reads there. No span lies past an end, and over none the bound would read nothing: the last
/// attempt then stopped at a blend net's end at 1e-12, the rounding of its short spans' partials
/// unread. A line read from below on a knot is the span that ends there (`Cell::read`): read from
/// above it took the next span's gap, and a sliver span below (a shrunk fold's cut 3e-8 short of a
/// knot, PF3666) rounded at its own polygon over its gap unread, its inner rules apart by that to
/// the piece bound.
fn read_span(net: &NurbsSurface<3>, axis: ParamAxis, u: f64, side: Approach) -> (f64, f64) {
    let (u, side) = net.home(axis, u, side);
    beside(ends_of(net, axis), u, side)
}

/// What [`polygon_rounding`] reads of a whole net, once: its roundings and its polygon's
/// largest point and weights. Only the reach over the knot gaps depends on the spans.
#[derive(Clone, Copy)]
struct Polygon {
    /// `gamma` of each term's roundings.
    g: f64,
    /// The largest control-point coordinate.
    size: f64,
    /// A rational net's `weighted + size * largest`, `1 + largest / least`, `least`, and
    /// `largest / least` rounded up.
    rational: Option<(f64, f64, f64, f64)>,
}

impl Polygon {
    /// Without bound where the roundings overflow a count.
    fn of(net: &NurbsSurface<3>) -> Self {
        let rounds = u32::try_from(4 * (net.degree(ParamAxis::U) + net.degree(ParamAxis::V)) + 8);
        let size = net
            .points()
            .points()
            .iter()
            .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
        let rational = match (net.weights(), net.weighted_points()) {
            (Some(w), Some(wp)) => {
                let (least, largest) = w
                    .points()
                    .iter()
                    .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
                let weighted = wp
                    .points()
                    .iter()
                    .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
                let ratio = largest / least;
                Some((
                    weighted + size * largest,
                    1.0 + ratio,
                    least,
                    ratio.next_up(),
                ))
            }
            _ => None,
        };
        Self {
            g: rounds.map_or(f64::INFINITY, gamma),
            size,
            rational,
        }
    }

    /// The most `Σ |N'_i|` along `axis` is over the spans `[lo, hi]` meets: `2 p / g`, `g` their
    /// least gap; zero where it meets none.
    fn reach(net: &NurbsSurface<3>, axis: ParamAxis, (lo, hi): (f64, f64)) -> f64 {
        let p = net.degree(axis);
        let knots = net.knots(axis);
        if p == 0 {
            return 0.0;
        }
        let first = p.max(knots.partition_point(|&k| k <= lo).saturating_sub(1));
        let mut gap = f64::INFINITY;
        for s in first..knots.len().saturating_sub(p + 1) {
            let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
                break;
            };
            if a.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
                break;
            }
            if !(a < b && b > lo) {
                continue;
            }
            gap = (s + 1 - p..=s)
                .filter_map(|j| Some(knots.get(j + p)? - knots.get(j)?))
                .fold(gap, f64::min);
        }
        if gap == f64::INFINITY {
            return 0.0;
        }
        2.0 * p as f64 / gap
    }

    /// The bound along `axis` over the spans `range` meets.
    fn along(self, net: &NurbsSurface<3>, axis: ParamAxis, range: (f64, f64)) -> f64 {
        let reach = Self::reach(net, axis, range);
        if reach == 0.0 {
            return 0.0;
        }
        let bound = match self.rational {
            Some((a, b, least, _)) => reach * a * b / least,
            None => reach * self.size,
        };
        self.g * bound
    }

    /// How far the first derivative along `axis` moves over the spans `range` meets, each point
    /// the control points stand for (`P`, or `w P` over `w`) off by up to `off` per axis.
    ///
    /// The surface moves by `D`, the net's own mean of those errors `e`: `|D| <= off`. So its
    /// derivative `Σ N'_i N_j e_ij` is at most `off Σ |N'_i|`, and a rational net's,
    /// `Σ N'_i N_j w_ij (e_ij - D) / w`, at most `2 off Σ |N'_i|` times the largest weight over
    /// the least.
    fn moved(self, net: &NurbsSurface<3>, axis: ParamAxis, range: (f64, f64), off: f64) -> f64 {
        if off == 0.0 {
            return 0.0;
        }
        let weights = self.rational.map_or(1.0, |(_, b, ..)| 2.0 * b);
        off * Self::reach(net, axis, range) * weights
    }
}

/// No range at all: every line is read on its own span.
const NOWHERE: (f64, f64) = (f64::INFINITY, f64::NEG_INFINITY);

/// A net's terms where it is read. They are bounded over the face's sampled extent once, and at a
/// place outside it over the span read there too: a trim may run past its samples' extent between
/// two of them, and on a knot at the extent's end a sample may be read from the span beyond. Such
/// a span may be a millionth of the others, and its derivatives' errors a million times theirs
/// (PF7347).
#[derive(Clone, Copy)]
pub(crate) struct NetRead<'n> {
    net: &'n NurbsSurface<3>,
    polygon: Polygon,
    /// How far the net's move put its points off.
    off: f64,
    /// The terms over `within`, the extent in `u` and in `v` inside the net's domain.
    terms: Terms,
    within: [(f64, f64); 2],
}

impl<'n> NetRead<'n> {
    /// `net`, its points off by up to `off`, over the extent `u` by `v` ([`NOWHERE`]: at each
    /// line's own span).
    fn of(net: &'n NurbsSurface<3>, off: f64, u: (f64, f64), v: (f64, f64)) -> Self {
        let inside = |axis, (lo, hi): (f64, f64)| {
            let (first, last) = ends_of(net, axis);
            (lo.max(first), hi.min(last))
        };
        Self {
            net,
            polygon: Polygon::of(net),
            off,
            terms: Terms::hull(net)
                .with_polygon(net, u, v)
                .with_move(net, u, v, off),
            within: [inside(ParamAxis::U, u), inside(ParamAxis::V, v)],
        }
    }

    /// The net of `surface`, where it has one, its points off by up to `off`: each place bounded
    /// over its own span.
    pub(crate) fn on(surface: &'n Surface, off: f64) -> Option<Self> {
        net_of(surface).map(|n| Self::of(n, off, NOWHERE, NOWHERE))
    }

    /// The net's largest control-point coordinate.
    pub(crate) const fn size(&self) -> f64 {
        self.polygon.size
    }

    /// The terms at `uv` read from `sides`.
    pub(crate) fn at(&self, uv: Point2, [from, up]: [Approach; 2]) -> Terms {
        self.on_line(self.line(uv.x, from), uv.y, up)
    }

    /// The terms on the line at `u` read from `side`, and how far past the net's end it lies.
    fn line(&self, u: f64, side: Approach) -> (Terms, f64) {
        self.over(self.terms, ParamAxis::U, u, side)
    }

    /// The terms at `v`, read from `side`, on a [`Self::line`].
    fn on_line(&self, (terms, past_u): (Terms, f64), v: f64, side: Approach) -> Terms {
        let (terms, past_v) = self.over(terms, ParamAxis::V, v, side);
        if past_u == 0.0 && past_v == 0.0 {
            return terms;
        }
        let (point, slope) = self.growth(past_u, past_v);
        terms.grown(point, slope)
    }

    /// `terms` with the slope along `axis` bounded over the span read at `x` from `side` too, and
    /// how far `x` lies past the net's end, of its end span.
    fn over(&self, terms: Terms, axis: ParamAxis, x: f64, side: Approach) -> (Terms, f64) {
        let (x, side) = self.net.home(axis, x, side);
        let [u, v] = self.within;
        let (lo, hi) = match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        };
        let covered = match side {
            Approach::Below => lo < x && x <= hi,
            Approach::Above => lo <= x && x < hi,
        };
        if covered {
            return (terms, 0.0);
        }
        let ends = ends_of(self.net, axis);
        let span = read_span(self.net, axis, x, side);
        let slope = self.polygon.along(self.net, axis, span)
            + self.polygon.moved(self.net, axis, span, self.off);
        let terms = terms.with_slope(axis, slope);
        let out = (ends.0 - x).max(x - ends.1);
        if out > 0.0 {
            let span = self.end_span(axis, x >= ends.1).next_down();
            (terms, (out.next_up() / span).next_up())
        } else {
            (terms, 0.0)
        }
    }

    /// The width of the net's last (or first) span along `axis`.
    fn end_span(&self, axis: ParamAxis, last: bool) -> f64 {
        let knots = self.net.knots(axis);
        let (first, end) = ends_of(self.net, axis);
        let other = if last {
            knots.partition_point(|&k| k < end).checked_sub(1)
        } else {
            Some(knots.partition_point(|&k| k <= first))
        };
        match other.and_then(|i| knots.get(i)) {
            Some(&k) if last => end - k,
            Some(&k) => k - first,
            None => 0.0,
        }
    }

    /// The most the terms grow where the net's end pieces run on past its ends, by the parts `u`
    /// and `v` of their spans: the point's and its move's, and the first derivatives'. Infinite
    /// (no bound) where the weight read there is not certainly positive.
    ///
    /// Each de Boor step's two shares leave `[0, 1]` by at most `past`, so the shares sum to 1,
    /// the negative ones to at most `n` in size and all to at most `a = 1 + 2 n`. `n` is summed
    /// itself, rounded up: taken from `a` it is lost below a rounding of 1, where weights far
    /// apart still make it count. With `r` the largest weight over the least, the weight is at
    /// least `low = 1 - n (r - 1)` of the least one, and the weighted shares' sizes sum to at
    /// most `m = 1 + 2 n r / low` times it. So the weight read is off by at most `lost = g a m`
    /// of itself, `g` its roundings (a knot difference summed from its two parts rounds at up
    /// to `a` times its size). A mean of errors is at most `m` times them; a quotient takes the
    /// weight's error at a point itself up to `m` times the polygon's size; and a slope is
    /// divided by the weight once more, `low` of the least one its terms are over.
    fn growth(&self, u: f64, v: f64) -> (f64, f64) {
        let (p, q) = (self.net.degree(ParamAxis::U), self.net.degree(ParamAxis::V));
        let steps = std::iter::repeat_n(u, p).chain(std::iter::repeat_n(v, q));
        let n = steps.fold(0.0_f64, |n, past| {
            (n + (past * (1.0 + 2.0 * n).next_up()).next_up()).next_up()
        });
        let a = (1.0 + 2.0 * n).next_up();
        let Some((_, _, _, r)) = self.polygon.rational else {
            return (a * a, a * a);
        };
        let low = (1.0 - (n * (r - 1.0).next_up()).next_up()).next_down();
        if low.is_nan() || low <= 0.0 {
            return (f64::INFINITY, f64::INFINITY);
        }
        let m = (1.0 + 2.0 * ((n * r).next_up() / low).next_up()).next_up();
        // per step six for a share and its sum, and the net's own sums
        let g = u32::try_from(8 * (p + q) + 8).map_or(f64::INFINITY, gamma);
        let kept = (1.0 - ((g * a).next_up() * m).next_up()).next_down();
        if kept.is_nan() || kept <= 0.0 {
            return (f64::INFINITY, f64::INFINITY);
        }
        let by = a * a * m * m / kept;
        (by, by / (low * kept))
    }
}

impl Terms {
    /// [`Terms::enclosed`] where the enclosure is there and finite, else `None`: the rounding of
    /// [`Terms::Unknown`] is a size like any other and no bound.
    fn bounded(
        offset: &scx_surface::Offset,
        u: (f64, Approach),
        v: f64,
        reads: (Vec3, Vec3, Vec3),
    ) -> Option<Self> {
        let terms = Self::enclosed(offset, u, v, reads);
        (!matches!(terms, Self::Unknown)).then_some(terms)
    }

    /// An exact offset's errors at `(u, v)`, `u` read from `side`, of the readings `s`,
    /// `su`, `sv` (row `PF2951`): [`Terms::Enclosed`] from the offset's enclosure there
    /// ([`scx_surface::Offset::partials_enclosed`], the piece `side` picks at a break).
    /// [`Terms::Unknown`] where an enclosure is not finite: no bound.
    ///
    /// An offset of a net continued by a short span past a knot (the pin's Ruled
    /// continuation, `8e-5`) has derivatives that round at its polygon's size over that span,
    /// far above their own: the plain model missed it, and no piece of a sliver read there
    /// met its floor (the pin's railed-loft shell, 88 `PF2951`).
    fn enclosed(
        offset: &scx_surface::Offset,
        (u, side): (f64, Approach),
        v: f64,
        (s, su, sv): (Vec3, Vec3, Vec3),
    ) -> Self {
        let j = offset.partials_enclosed(Point2::new(u, v), [side, Approach::Above]);
        let far = |at: Option<[Ivl; 3]>, x: Vec3| -> Option<Vec3> {
            let [a, b, c] = at?;
            let e = |i: Ivl, x: f64| (x - i.lo).abs().max((i.hi - x).abs());
            let d = Vec3::new(e(a, x.x), e(b, x.y), e(c, x.z));
            (d.x.is_finite() && d.y.is_finite() && d.z.is_finite()).then_some(d)
        };
        match (
            far(j.get(0, 0), s),
            far(j.get(1, 0), su),
            far(j.get(0, 1), sv),
        ) {
            (Some(point), Some(du), Some(dv)) => Self::Enclosed { point, du, dv },
            _ => Self::Unknown,
        }
    }
}

fn max_abs(v: Vec3) -> f64 {
    v.x.abs().max(v.y.abs()).max(v.z.abs())
}

pub(crate) fn abs3(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

/// What a surface's point and first derivatives are summed from, per axis: the size their
/// rounding is relative to (72 §14.31).
#[derive(Clone, Copy)]
pub(crate) enum Terms {
    /// An analytic kind: its frame's origin plus a local point along the three axes, the
    /// local point's `x` and `y` a radius by a cosine and a sine (or a plane's `u`, `v`) and
    /// its `z` along the axis, each rounded relative to its own size.
    Frame {
        /// `gamma` of the local terms' roundings in the point, and in the derivatives.
        point: f64,
        derivative: f64,
        origin: Vec3,
        axes: [Vec3; 3],
        /// Per world axis, `|x_i| + |y_i|`, `|z_i|` and `|origin_i|`.
        radial: Vec3,
        along: Vec3,
        at: Vec3,
        /// How far the surface lies from its exact place per axis, where it is moved ([`Near`]).
        off: Vec3,
    },
    /// A NURBS surface: a convex combination of its control points, per axis the largest
    /// control point's size, and the roundings of its de Boor steps and division; and,
    /// where [`Terms::with_polygon`] set them, the rounding of its first derivatives from
    /// its control polygon over the knot gaps (`0` otherwise).
    Hull {
        size: Vec3,
        rounds: u32,
        du: f64,
        dv: f64,
        /// How far a point of it lies from its exact place, the net moved ([`Local`]).
        off: f64,
    },
    /// A kind this crate does not know: the point's largest axis, on every axis.
    Unknown,
    /// The point's and first derivatives' errors per axis, proved at the sample: each the
    /// distance from the value read to the far end of the surface's own enclosure of it
    /// there, which holds the exact value, so the reading's rounding is in it
    /// ([`Terms::enclosed`]).
    Enclosed { point: Vec3, du: Vec3, dv: Vec3 },
}

impl Terms {
    pub(crate) fn of(surface: &Surface) -> Self {
        let curved = (gamma(POINT_ROUNDINGS), gamma(DERIVATIVE_ROUNDINGS));
        let ((point, derivative), frame) = match surface {
            Surface::Plane(k) => ((gamma(PLANE_ROUNDINGS), 0.0), k.frame()),
            Surface::Cylinder(k) => (curved, k.frame()),
            Surface::Cone(k) => (curved, k.frame()),
            Surface::Sphere(k) => (curved, k.frame()),
            Surface::Torus(k) => (curved, k.frame()),
            Surface::Nurbs(n) => return Self::hull(n),
            _ => return Self::Unknown,
        };
        let origin = frame.origin() - Point3::new(0.0, 0.0, 0.0);
        let (x, y, z) = (*frame.x(), *frame.y(), *frame.z());
        Self::Frame {
            point,
            derivative,
            origin,
            axes: [x, y, z],
            radial: abs3(x) + abs3(y),
            along: abs3(z),
            at: abs3(origin),
            off: Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// What an analytic surface's origin rounds at where it is stored, per axis.
    fn stored(self) -> Vec3 {
        match self {
            Self::Frame { at, .. } => at * gamma(ORIGIN_ROUNDINGS),
            _ => Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// The terms of an analytic surface whose points lie within `by` of their exact place;
    /// other terms as they are.
    fn displaced(mut self, by: Vec3) -> Self {
        if let Self::Frame { off, .. } = &mut self {
            *off = by;
        }
        self
    }

    /// A NURBS net's terms: per axis its largest control point, and the roundings of its de
    /// Boor steps and division.
    fn hull(n: &NurbsSurface<3>) -> Self {
        let size = n
            .points()
            .points()
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |m: Vec3, p| {
                let [x, y, z] = *p;
                Vec3::new(m.x.max(x.abs()), m.y.max(y.abs()), m.z.max(z.abs()))
            });
        let degrees = n.degree(ParamAxis::U) + n.degree(ParamAxis::V);
        // Each de Boor step is two products and a sum; a rational one divides.
        let rounds = u32::try_from(3 * degrees + 4).unwrap_or(u32::MAX);
        Self::Hull {
            size,
            rounds,
            du: 0.0,
            dv: 0.0,
            off: 0.0,
        }
    }

    /// A net's terms with its first derivatives' rounding bounded from its control polygon
    /// over `[u_lo, u_hi] x [v_lo, v_hi]` ([`polygon_rounding`]); other terms as they are.
    fn with_polygon(self, net: &NurbsSurface<3>, u: (f64, f64), v: (f64, f64)) -> Self {
        match self {
            Self::Hull {
                size, rounds, off, ..
            } => Self::Hull {
                size,
                rounds,
                du: polygon_rounding(net, ParamAxis::U, u),
                dv: polygon_rounding(net, ParamAxis::V, v),
                off,
            },
            terms => terms,
        }
    }

    /// A moved net's terms ([`Terms::with_polygon`]) with its move's rounding `off` in its point
    /// and, by [`Polygon::moved`], in its first derivatives over the same spans.
    fn with_move(self, net: &NurbsSurface<3>, u: (f64, f64), v: (f64, f64), by: f64) -> Self {
        match self {
            Self::Hull {
                size,
                rounds,
                du,
                dv,
                off,
            } => {
                let slope = |axis, over| Polygon::of(net).moved(net, axis, over, by);
                Self::Hull {
                    size,
                    rounds,
                    du: du + slope(ParamAxis::U, u),
                    dv: dv + slope(ParamAxis::V, v),
                    off: off + by,
                }
            }
            terms => terms,
        }
    }

    /// The terms with the first derivative along `axis` off by at least `slope`
    /// ([`Terms::Hull`] only).
    fn with_slope(mut self, axis: ParamAxis, slope: f64) -> Self {
        if let Self::Hull { du, dv, .. } = &mut self {
            let d = match axis {
                ParamAxis::U => du,
                ParamAxis::V => dv,
            };
            *d = d.max(slope);
        }
        self
    }

    /// The terms, the point's and its move's `by` times as large and the first derivatives'
    /// `slope` times ([`Terms::Hull`] only). An infinite `by` leaves no bound of any, also of
    /// those that are 0.
    fn grown(mut self, by: f64, slope: f64) -> Self {
        if let Self::Hull {
            size, du, dv, off, ..
        } = &mut self
        {
            if !(by.is_finite() && slope.is_finite()) {
                *size = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
                [*du, *dv, *off] = [f64::INFINITY; 3];
                return self;
            }
            *size *= by;
            *off *= by;
            *du *= slope;
            *dv *= slope;
        }
        self
    }

    /// Per axis, the rounding of the point `s` and of the derivatives `su`, `sv`; `None`
    /// for derivatives that are exact.
    pub(crate) fn rounding(self, s: Vec3, su: Vec3, sv: Vec3) -> (Vec3, Option<(Vec3, Vec3)>) {
        match self {
            Self::Frame {
                point,
                derivative,
                origin,
                axes: [x, y, z],
                radial,
                along,
                at,
                off,
            } => {
                // A local vector's terms per world axis: its radial part (`x`, `y`) along
                // both radial axes, its `z` part along the axis.
                let terms = |v: Vec3| {
                    let (vx, vy) = (v.dot(x), v.dot(y));
                    radial * (vx * vx + vy * vy).sqrt() + along * v.dot(z).abs()
                };
                let at = at * gamma(ORIGIN_ROUNDINGS) + terms(s - origin) * point + off;
                let derivatives =
                    (derivative != 0.0).then(|| (terms(su) * derivative, terms(sv) * derivative));
                (at, derivatives)
            }
            Self::Hull {
                size,
                rounds,
                du,
                dv,
                off,
            } => {
                let g = gamma(rounds);
                let s = abs3(s);
                let point = Vec3::new(size.x.max(s.x), size.y.max(s.y), size.z.max(s.z)) * g
                    + Vec3::new(off, off, off);
                let (a, b) = ((max_abs(su) * g).max(du), (max_abs(sv) * g).max(dv));
                (point, Some((Vec3::new(a, a, a), Vec3::new(b, b, b))))
            }
            Self::Enclosed { point, du, dv } => (point, Some((du, dv))),
            Self::Unknown => {
                let g = gamma(POINT_ROUNDINGS);
                let (p, a, b) = (max_abs(s) * g, max_abs(su) * g, max_abs(sv) * g);
                (
                    Vec3::new(p, p, p),
                    Some((Vec3::new(a, a, a), Vec3::new(b, b, b))),
                )
            }
        }
    }
}

/// Which spans of `lo..hi` between `lines` are rough ([`ROUGH`]), `read` giving what the samples at
/// a span's middle round by over what a piece is held to: the span below each line, and past the
/// last. Each reading is paid for, and the stop asked, before it is made. A span whose middle has no
/// bound is not rough: its noise could take nothing there.
fn look(
    lines: &[f64],
    (lo, hi): (f64, f64),
    meter: &mut Meter<'_>,
    mut read: impl FnMut(f64) -> Option<f64>,
) -> Result<Vec<bool>, Fail> {
    let mut all = Vec::with_capacity(lines.len() + 1);
    let mut least = f64::INFINITY;
    for i in 0..=lines.len() {
        let below = i.checked_sub(1).and_then(|i| lines.get(i));
        let (a, b) = (below.unwrap_or(&lo), lines.get(i).unwrap_or(&hi));
        // a line on the range's end leaves no span there
        let mid = 0.5 * (a + b);
        all.push(if *a < mid && mid < *b {
            meter.charge(ENCLOSED_WORK)?;
            let rounds = read(mid);
            least = least.min(rounds.unwrap_or(f64::INFINITY));
            rounds.unwrap_or(0.0)
        } else {
            0.0
        });
    }
    let bar = larger(ROUGH * least, 1.0);
    Ok(all.iter().map(|rounds| *rounds > bar).collect())
}

impl Rough<'_> {
    /// Whether the cell that `u` is read in from `side` is rough.
    fn cell(&self, u: f64, side: Approach) -> bool {
        let below = match side {
            Approach::Above => self.lines.partition_point(|&k| k <= u),
            Approach::Below => self.lines.partition_point(|&k| k < u),
        };
        self.cells.get(below).copied().unwrap_or(false)
    }
}

impl Inner<'_> {
    /// The most a component's samples at `(u, v)` of `offset` may round by, over the accuracy's
    /// share of its density; `None` where that has no bound.
    fn rounds_at(&self, offset: &scx_surface::Offset, (u, v): (f64, f64)) -> Option<f64> {
        let mut jets = self.surface.jets::<1>();
        let mut line = jets.iso_u(u, Approach::Above);
        let mut noise = Noise::default();
        let at = ((u, Approach::Above), (v, Approach::Above));
        if !self.enclosed_noise(offset, &mut line, at, &mut noise) {
            return None;
        }
        let parts = noise.rounds.iter().zip(&self.density).take(self.set.len());
        Some(parts.fold(0.0, |most, (r, d)| larger(r / (self.accuracy * d), most)))
    }

    /// Raises `noise` to the worst the sample of `offset` at `(u, v)` rounds by, `line` at that `u`;
    /// `false` where that has no bound ([`Terms::bounded`]).
    fn enclosed_noise(
        &self,
        offset: &scx_surface::Offset,
        line: &mut IsoU<'_, '_, 1>,
        (u, (v, up)): ((f64, Approach), (f64, Approach)),
        noise: &mut Noise,
    ) -> bool {
        let j = line.jet(v, up);
        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
            return false;
        };
        let s = j.point();
        let Some(terms) = Terms::bounded(offset, u, v, (s, su, sv)) else {
            return false;
        };
        let (mut rounds, mut along) = ([0.0; MAX_COMPONENTS], [0.0; MAX_COMPONENTS]);
        let n = self.set.len();
        let (Some(r), Some(a)) = (rounds.get_mut(..n), along.get_mut(..n)) else {
            return false;
        };
        self.sample_rounding(terms, (s, s - self.reference), (su, sv), su.cross(sv), r, a);
        if !r.iter().chain(a.iter()).all(|x| x.is_finite()) {
            return false;
        }
        for (m, x) in noise.rounds.iter_mut().zip(rounds) {
            *m = larger(x, *m);
        }
        for (m, x) in noise.along.iter_mut().zip(along) {
            *m = larger(x, *m);
        }
        true
    }

    /// The rough spans of `offset` between `lines` across `u` and [`Inner::v_breaks`]: each span
    /// looked at in its middle, half way over the other range.
    fn rough_spans<'l>(
        &self,
        offset: &'l scx_surface::Offset,
        lines: &'l [f64],
        [us, vs]: [(f64, f64); 2],
        meter: &mut Meter<'_>,
    ) -> Result<Option<Rough<'l>>, Fail> {
        let (mid_u, mid_v) = (0.5 * (us.0 + us.1), 0.5 * (vs.0 + vs.1));
        let cells = look(lines, us, meter, |u| self.rounds_at(offset, (u, mid_v)))?;
        let spans = look(&self.v_breaks, vs, meter, |v| {
            self.rounds_at(offset, (mid_u, v))
        })?;
        let any = cells.iter().chain(&spans).any(|r| *r);
        Ok(any.then_some(Rough {
            offset,
            lines,
            cells,
            spans,
        }))
    }

    /// The rounding of the components at the surface point `s` (`p` about the reference)
    /// with normal `n = su x sv`, into `error`, and their change per unit `u` through the
    /// point, into `along`: the point's rounding and the reference's subtraction, the
    /// derivatives' carried through the cross product and its own, moved through each
    /// component ([`Set::rounding`]), and the components' evaluation.
    fn sample_rounding(
        &self,
        terms: Terms,
        (s, p): (Vec3, Vec3),
        (su, sv): (Vec3, Vec3),
        n: Vec3,
        error: &mut [f64],
        along: &mut [f64],
    ) {
        let (point, derivatives) = terms.rounding(s, su, sv);
        let dp = point + abs3(p) * gamma(1);
        let (a, b) = (abs3(su), abs3(sv));
        // Each axis of `su x sv` is two products less one another: their rounding, and the
        // derivatives' carried through them, their errors' own product with them: on a short
        // span both may be above the derivatives they are of. Exact derivatives (a plane's stored axes)
        // carry nothing, and their zero terms are left out: every term is a finite size,
        // so adding `+0` would leave the same bits.
        let g2 = gamma(2);
        let own = Vec3::new(
            g2 * (a.y * b.z + a.z * b.y),
            g2 * (a.z * b.x + a.x * b.z),
            g2 * (a.x * b.y + a.y * b.x),
        );
        let dn = match derivatives {
            None => own,
            Some((du, dv)) => {
                Vec3::new(
                    own.x + du.y * b.z + a.y * dv.z + du.z * b.y + a.z * dv.y,
                    own.y + du.z * b.x + a.z * dv.x + du.x * b.z + a.x * dv.z,
                    own.z + du.x * b.y + a.x * dv.y + du.y * b.x + a.y * dv.x,
                ) + closure::cross_sizes(du, dv)
            }
        };
        // read at the far end of the move, where a component changes most
        let far = (abs3(p) + dp, abs3(n) + dn);
        self.set
            .rounding(far, (dp, dn), su, gamma(EVAL_ROUNDINGS), error, along);
    }

    /// `G(u, v) = ∫_base^v F(u, s) ds` into `g` and its error into `ge`, and into `peak` the
    /// largest of the integrand (`f`) and of its change along `u` through the point (`du`) at
    /// the nodes: what an error in `v` or in `u` moves `G` by, per unit. The surface is read
    /// at `u` from `side` ([`Cell::read`]). With `reads`, the normals [`Reads`] says.
    #[allow(clippy::too_many_arguments)]
    fn at(
        &self,
        (u, side): (f64, Approach),
        (base, v): (f64, f64),
        jets: &mut SurfaceJets<'_, 1>,
        g: &mut [f64],
        ge: &mut [f64],
        peak: &mut Peaks,
        mut reads: Option<&mut Reads>,
        meter: &mut Meter<'_>,
    ) -> Result<(), Fail> {
        if let Some(r) = reads.as_deref_mut() {
            r.places.clear();
            r.normals.clear();
        }
        peak.noise = [0.0; MAX_COMPONENTS];
        let (lo, hi, sign) = if v >= base {
            (base, v, 1.0)
        } else {
            (v, base, -1.0)
        };
        // NaN ends integrate nothing, as an empty interval.
        if lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Less) {
            return Ok(());
        }
        let n = self.set.len();
        // (u is fixed here: a turned kind's axes and trig at u are built once, XT13)
        let (u, side) = in_span(self.surface, ParamAxis::U, u, side);
        let mut line = jets.iso_u(u, side);
        let on_net = self.net.map(|n| (n, n.line(u, side)));
        let mut ends = Vec::new();
        ends.push(lo);
        let first = self.v_breaks.partition_point(|&b| b <= lo);
        let above = self.v_breaks.iter().skip(first);
        ends.extend(above.copied().take_while(|&b| b < hi));
        ends.push(hi);
        let rough = self.rough.as_ref().map(|r| (r, r.cell(u, side)));
        for (i, w) in ends.windows(2).enumerate() {
            let [a, b] = *w else { continue };
            let rough = rough
                .filter(|(r, cell)| *cell || r.spans.get(first + i).copied().unwrap_or(false))
                .map(|(r, _)| r.offset);
            meter.take_noise();
            let read = |nodes: Nodes<'_>, noise: &mut Noise, meter: &mut Meter<'_>| {
                let Some(offset) = rough else {
                    return Ok(false);
                };
                let mut jets = self.surface.jets::<1>();
                let mut line = jets.iso_u(u, side);
                for (s, _) in nodes {
                    meter.charge(ENCLOSED_WORK)?;
                    let at = in_span(self.surface, ParamAxis::V, s, Approach::Above);
                    if !self.enclosed_noise(offset, &mut line, ((u, side), at), noise) {
                        return Ok(false);
                    }
                }
                Ok(true)
            };
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, d) in floor.iter_mut().zip(&self.density) {
                *f = d * (b - a);
            }
            let tol = Tol {
                accuracy: self.accuracy,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: self.counted,
                noise: rough.is_some().then_some(&read),
                travel: None,
            };
            // A trim that runs along the base or a break leaves a span of a few roundings.
            // A plane's integrand along `v` is a polynomial of degree 3 at most (its point
            // affine in `(u, v)`, its normal constant, the monomials of degree 3 at most):
            // one piece of the 3-point Gauss rule, exact to degree 5 (pin #23863). So is a
            // volume's along a surface affine along `v` ([`Inner::flux_exact`]).
            let rules: &[&Rule] = if self.plane.is_some() || self.flux_exact {
                &[&G3]
            } else if b - a <= self.short {
                &[&K3]
            } else if self.low {
                &[&K5, &K15]
            } else {
                &[&K15]
            };
            let (first, last) = turn::integrate(
                rules,
                (a, b),
                tol,
                self.along_v,
                g.get_mut(..n).unwrap_or_default(),
                ge.get_mut(..n).unwrap_or_default(),
                meter,
                &mut line,
                |line, s, out, row: Option<&mut One>, _| {
                    let (s, up) = in_span(self.surface, ParamAxis::V, s, Approach::Above);
                    let (point, su, sv) = if let Some(a) = &self.plane {
                        ((a.origin + a.x * u + a.y * s).to_vec(), a.x, a.y)
                    } else {
                        let j = line.jet(s, up);
                        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                            return Err(Fail::NotFinite);
                        };
                        (j.point(), su, sv)
                    };
                    let p = point - self.reference;
                    let nrm = su.cross(sv);
                    if let Some(row) = row {
                        row.set(nrm);
                    }
                    self.set.eval(p, nrm, out.value);
                    for (f, v) in peak.f.iter_mut().zip(out.value.iter()) {
                        *f = larger(v.abs(), *f);
                    }
                    if out.rounds {
                        let mut along = [0.0; MAX_COMPONENTS];
                        let along = along.get_mut(..out.rounding.len()).unwrap_or_default();
                        let at = (point, p);
                        let terms = match (self.offset, &on_net) {
                            (Some(o), _) => Terms::enclosed(o, (u, side), s, (point, su, sv)),
                            (None, Some((n, line))) => n.on_line(*line, s, up),
                            (None, None) => self.terms,
                        };
                        self.sample_rounding(terms, at, (su, sv), nrm, out.rounding, along);
                        for (d, a) in peak.du.iter_mut().zip(along.iter()) {
                            *d = larger(*a, *d);
                        }
                    }
                    Ok(())
                },
                |line, s, end, row, meter| {
                    meter.charge(1)?;
                    row.set(normal_on(self.surface, line, s, inside(end))?);
                    Ok(())
                },
            )?;
            if rough.is_some() {
                let stated = meter.take_noise();
                for (x, s) in peak.noise.iter_mut().zip(stated.rounds) {
                    *x += s;
                }
                for (d, a) in peak.du.iter_mut().zip(stated.along) {
                    *d = larger(a, *d);
                }
            }
            if let Some(r) = reads.as_deref_mut() {
                for (n, at, side) in [(first, a, Approach::Above), (last, b, Approach::Below)] {
                    let n = if let Some(n) = n {
                        n.get()
                    } else {
                        meter.charge(1)?;
                        normal_on(self.surface, &mut line, at, side)?
                    };
                    let half = 0.5 * (b - a);
                    r.places.push(Place {
                        v: at,
                        side,
                        half,
                        moves: at == v,
                    });
                    r.normals.push(n * half);
                }
            }
        }
        if sign < 0.0 {
            for x in g.iter_mut().take(n) {
                *x = -*x;
            }
        }
        Ok(())
    }
}

/// The evaluations a first attempt may take where the coordinates' rounding may be what
/// stops it: a face that converges takes at most tens of thousands (the costliest in the
/// tests, a sphere's lunes at 1e-9, 50,000 in all, a body of ten faces), the nested bisection of one that does
/// not is bounded only by 100,000 pieces a call, two deep (see [`integrate`]).
pub(crate) const FIRST_WORK: u64 = 200_000;

/// The evaluations any first attempt may take: four times the costliest one seen to converge, a
/// loft's wall of 840 knots (2.4 million). Past it the inner integrals' error is what stops it
/// ([`InnerError::Noise`]): such a wall took 486 million to give up, and half a million after.
const ANY_FIRST_WORK: u64 = 50 * FIRST_WORK;

/// The face's `set` integrals about its reference, each piece held to `accuracy / 10`.
///
/// Where the coordinates' own rounding (`eps` of the distance from the origin, over the
/// face's size: [`reachable`]) is above that, the integration may be unable to meet it: a
/// piece's difference of rules is the rounding's, however it is cut. Then the first attempt
/// is made as always but with a bound on the work it may take; if it gives up
/// (`StepControl`) the face goes to the second and last attempt, each piece held to the
/// rounding, and the rounding times the face's scale is added to the stated error.
///
/// There is no attempt between the two, held to the rounding with the inner integrals' error
/// left out: it had no bound on its work, ran 64 million evaluations on a small sphere's face
/// far out before it gave up, and every piece it passes the last attempt passes too (88
/// `PF10174`).
///
/// A net or analytic face far out ([`LOCAL_REACH`]) is first moved to its own origin ([`Local`],
/// [`Near`]), what that rounds stated, and the test is made on the moved coordinates: it then
/// integrates as it does in place (74 `MR1t` as built, 88 `PF10174`). Every other face is
/// evaluated where it is.
///
/// Where the first attempt gives up, or takes more work than any face that converges
/// ([`ANY_FIRST_WORK`]), the face is integrated once more with the inner
/// integrals' stated error read as the outer samples' noise ([`InnerError::Noise`]). Each
/// `G(u, v)` is its own adaptive integral, and where its cuts change with `u` it steps by up
/// to its error: the outer rule sees a jump whose difference of rules shrinks with the piece
/// as its share of the floor does, so halving never passes it (a thin wall round a corner,
/// radius 1e-3 a few units out, at 1e-12: 88 `PF38`). The jump is within what the inner
/// errors already state, and the piece's error gains it. The pin passes the same pieces by
/// holding each to the whole face's scale, at least 1e-12 absolute; scx keeps the per-piece
/// share and states the inner noise instead. On a net in place (a blend's face) that attempt
/// also reads the net's polygon rounding over the span at each inner integral's `u`, as a
/// moved net does over its whole range: one short span at a net's end has partials that
/// round at its polygon's size over its gap, far above their own, and its inner rules can
/// then differ by that however they cut (88 `PF99`). A face that converges never reaches
/// this attempt: its result is the same bits as without it.
pub(crate) fn integrate(
    face: Face<'_>,
    set: Set,
    accuracy: f64,
    meter: &mut Meter<'_>,
) -> Result<FaceIntegral, MassError> {
    integrate_on(face, set, accuracy, meter, None)
}

/// Read an analytic patch in its own frame when the body takes flux along its
/// axis. Its trims are unchanged and there are no strips in world coordinates.
/// The scale of the rule, like its samples, must be independent of the pose.
pub(crate) fn integrate_on(
    face: Face<'_>,
    set: Set,
    accuracy: f64,
    meter: &mut Meter<'_>,
    native: Option<(&Surface, f64)>,
) -> Result<FaceIntegral, MassError> {
    let Some(b) = face.bounding_box() else {
        return attempt(
            face,
            set,
            accuracy / 10.0,
            0.0,
            &Near::WORLD,
            native,
            InnerError::Carried,
            meter,
        );
    };
    let (min, max, size) = (b.min(), b.max(), b.max_length());
    // A net or analytic face far out is evaluated about its own origin, where its terms round
    // at its size; then only what that frame still cannot give is the coordinates'.
    let reference = reference(b.mid(), size);
    let near = &if native.is_some() {
        Near::WORLD
    } else {
        Near::of(face, set, reference, size)
    };
    let shift = reference - Point3::new(0.0, 0.0, 0.0);
    let noise = if native.is_some() {
        0.0
    } else {
        near.reachable(face, shift, (min, max), size)
    };
    let held = accuracy / 10.0;
    let carried = InnerError::Carried;
    let (first, held, reported) = if noise <= held {
        meter.allow(Some(ANY_FIRST_WORK));
        let first = attempt(face, set, held, 0.0, near, native, carried, meter);
        meter.allow(None);
        (first, held, 0.0)
    } else {
        meter.allow(Some(FIRST_WORK));
        let first = attempt(face, set, held, 0.0, near, native, carried, meter);
        meter.allow(None);
        (first, noise, noise)
    };
    let done = match first {
        Err(MassError::Defect(MassDefect::StepControl { .. })) => {
            let rule = InnerError::Noise;
            attempt(face, set, held, reported, near, native, rule, meter).map(retried)
        }
        done => done,
    };
    let mut integral = done?;
    let at = Entity::from(face.id());
    let pay = |work| meter.charge(work).map_err(|f| fail(at, f));
    passed_by(face, set, (max - min).length(), &mut integral.error, pay)?;
    Ok(integral)
}

/// The part of its face's range that a span of a net is looked at up to ([`passed_by`]), or
/// [`INSIDE`] floats of the greatest parameter that the face reaches or the net has, whichever is
/// longer: far from zero a span of one float is no small part of the range, and a face near zero can
/// read a copy of a net that lies far out, at the net's own floats. Where the net's copies there
/// cannot be told apart the face is refused.
const PASSED: f64 = 1e-6;

/// The nominal spacings of doubles, at the greatest parameter, that a span has inside from which on what
/// the places' rounding hides of it is left to the rules: at this length the bound's own term is about
/// `5e-13` of a full traversal, and a trim's placement and its repeated crossings come on top, so this
/// is a scale for the estimate and no limit on the error. Longer spans are left to the rules; one between this
/// and [`PASSED`] is counted as the shorter are, but refuses nothing. Without it a wall ten million
/// floats wide was read `3e-6` off with `2e-10` stated.
///
/// perf: a net with such spans pays for a look at each: 26,110 units a measure for a ball screw, a
/// fifth of its area at 1e-3; none of the other 138 STEP files of the repository has one.
const LEFT: f64 = 8_796_093_022_208.0;

/// The most short spans that a face's error counts ([`passed_by`]).
const MOST_SHORT: usize = 1 << 20;

/// Adds to `error` what the samples can pass by of a net's shortest spans, `size` the face's.
///
/// Two knots can be a float apart, and the surface can have a wall between them. No sample then
/// reads the wall's inside, and the rules' difference, zero there, does not show it (PF11244: a
/// volume of 0.61125 was 0.580231 with an error of 1.5e-8). The same floats decide where a trim's
/// integral is cut at the wall. So the wall's area, a bound over the span ([`span_area`]), counts
/// for the part of the span that the roundings of the places can hide, times the size as often as
/// each component has it.
///
/// It is an estimate, as the integral's own error is, and no proof that every such miss is in it: how
/// often a trim crosses a span is read at its samples and from the enclosures between them.
pub(crate) fn passed_by(
    face: Face<'_>,
    set: Set,
    size: f64,
    error: &mut [f64],
    mut pay: impl FnMut(u64) -> Result<(), MassError>,
) -> Result<(), MassError> {
    let surface = face.surface();
    let at = Entity::from(face.id());
    let knots = net_of(surface).map_or(0, |n| {
        n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len()
    });
    if knots == 0 {
        return Ok(());
    }
    // perf: every other net's work ends here, a walk over its knots.
    let mut toll = Toll::new(&mut pay);
    let mut least = |axis: ParamAxis| -> Result<f64, MassError> {
        let (mut least, mut before) = (f64::INFINITY, None);
        for block in net_of(surface)
            .map_or(&[][..], |n| n.knots(axis))
            .chunks(BLOCK)
        {
            toll.add(block.len())?;
            for &k in block {
                if let Some(a) = before.replace(k).filter(|&a| a < k) {
                    least = least.min(k - a);
                }
            }
        }
        Ok(least)
    };
    let least = [least(ParamAxis::U)?, least(ParamAxis::V)?];
    toll.settle()?;
    if least == [f64::INFINITY; 2] {
        return Ok(());
    }
    let domain = surface.domain();
    let far = [ParamAxis::U, ParamAxis::V].map(|axis| {
        net_of(surface).map_or(0.0, |n| {
            let (a, b) = n.knot_vector(axis).ends();
            a.abs().max(b.abs())
        })
    });
    // Up to where a span is counted, and up to where it refuses the face if it cannot be.
    let short = |[u, v]: [(f64, f64); 2]| {
        let of = |(lo, hi): (f64, f64), far: f64| {
            let float = lo.abs().max(hi.abs()).max(far) * f64::EPSILON;
            let must = (PASSED * (hi - lo)).max(INSIDE * float);
            (must.max(LEFT * float), must)
        };
        let short = [of(u, far[0]), of(v, far[1])];
        (least[0] <= short[0].0 || least[1] <= short[1].0).then_some(short)
    };
    let refuses = |short: [(f64, f64); 2]| least[0] <= short[0].1 || least[1] <= short[1].1;
    let whole = |d: ParamDomain| match d {
        ParamDomain::Bounded(d) => (d.min(), d.max()),
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    };
    // No less than the loops' range below, and read already. A face without one is refused below if
    // its net's own copy has such spans.
    let about = match face.uv_uncut() {
        Some(b) => [(b.x_min(), b.x_max()), (b.y_min(), b.y_max())],
        None => [whole(domain.u), whole(domain.v)],
    };
    let Some(known) = short(about) else {
        return Ok(());
    };
    // The range of the loops with what of them runs past an open end, and their pieces below: their
    // uses and numbers are paid block by block, before and while they are read.
    let mut toll = Toll::new(&mut pay);
    for u in face.uses() {
        toll.add(1 + numbers(u.geom()))?;
    }
    toll.settle()?;
    let uv = face.uv_reach_by(|n| toll.add(usize::try_from(n).unwrap_or(usize::MAX)))?;
    toll.settle()?;
    // Without a range no wall is known to be read.
    let Some(uv) = uv else {
        return if refuses(known) {
            Err(MassError::Defect(MassDefect::StepControl { at }))
        } else {
            Ok(())
        };
    };
    let ranges = [(uv.x_min(), uv.x_max()), (uv.y_min(), uv.y_max())];
    let Some(short) = short(ranges) else {
        return Ok(());
    };
    // The trims as they are stored: the attempts' may be moved to the net's origin.
    let periods = (domain.u.period(), domain.v.period());
    let pieces = paths(face, periods, &mut toll)?;
    let samples = usize::try_from(SAMPLES).unwrap_or(usize::MAX) + 1;
    let mut trims = Vec::with_capacity(pieces.len());
    for p in &pieces {
        // Its samples, and an enclosure between each two, which reads the whole curve.
        toll.add(2 * samples + path_numbers(&p.path).saturating_mul(samples))?;
        trims.push(Trim::of(p));
    }
    toll.settle()?;
    let mut area = 0.0_f64;
    for (dir, range, over, short) in [
        (Dir::U, ranges[0], ranges[1], short[0]),
        (Dir::V, ranges[1], ranges[0], short[1]),
    ] {
        // As far as the copies cannot be told apart, or with too many, no wall is known to be read.
        let (short, must) = short;
        let mut spans = short_spans(surface, dir, range, short, MOST_SHORT, |n| pay(walked(n)))?;
        if spans.is_none() && must < short {
            spans = short_spans(surface, dir, range, must, MOST_SHORT, |n| pay(walked(n)))?;
        }
        let spans = spans.ok_or(MassError::Defect(MassDefect::StepControl { at }))?;
        for (place, [a, b]) in spans {
            pay(1)?;
            let own = a.abs().max(b.abs()) * f64::EPSILON;
            let mut hidden = 0.0;
            let mut toll = Toll::new(&mut pay);
            // Each trim integrates on its own from the base to where it is.
            for trim in &trims {
                toll.add(2 * samples)?;
                hidden += match dir {
                    Dir::U => trim.across(place, b - a, own),
                    Dir::V => trim.along(place, b - a, own, over),
                };
            }
            toll.settle()?;
            if hidden > 0.0 {
                let wall = span_area(surface, dir, [a, b], over, &mut pay)?;
                // A longer one that has no bound is no wall of its own: the face's size stands for it.
                area += hidden
                    * if b - a > must && !wall.is_finite() {
                        size * size
                    } else {
                        wall
                    };
            }
        }
    }
    if area == 0.0 {
        return Ok(());
    }
    if !area.is_finite() {
        return Err(MassError::Defect(MassDefect::StepControl { at }));
    }
    for (e, p) in error.iter_mut().zip(set.powers()).take(set.len()) {
        *e += area * (0..p).fold(1.0, |x, _| x * size);
    }
    Ok(())
}

/// How many numbers a piece's path is read from.
fn path_numbers(p: &Path<'_>) -> usize {
    match p {
        Path::Segment { .. } => 0,
        Path::Curve { curve, .. } => match curve {
            Curve2::Nurbs(n) => n.points().len().saturating_mul(2),
            Curve2::OnChart(c) => match c.curve() {
                Curve::Nurbs(n) => n.points().len().saturating_mul(2),
                _ => 0,
            },
            _ => 0,
        },
    }
}

/// A piece of a face's boundary as [`passed_by`] looks at it.
struct Trim {
    /// Its place at even samples.
    at: Vec<Point2>,
    /// The range of its `u` between each two samples; without an end where it is not known.
    between: Vec<Ivl>,
    /// How far a place on it can be off: a float of its parameter, and its own rounding.
    off: f64,
}

impl Trim {
    fn of(p: &Piece<'_>) -> Self {
        let step = (p.hi - p.lo) / f64::from(SAMPLES);
        let t = |i: u32| p.lo + step * f64::from(i);
        let at: Vec<Point2> = (0..=SAMPLES).map(|i| p.point(t(i))).collect();
        let ends = at.windows(2).zip(0..SAMPLES);
        let between = ends.map(|(w, i)| match (&p.path, w) {
            (Path::Segment { .. }, [a, b]) => Ivl::from(a.x).hull(Ivl::from(b.x)),
            (Path::Curve { curve, .. }, _) => {
                let next = if i + 1 == SAMPLES { p.hi } else { t(i + 1) };
                curve.enclose_over(t(i), next).x
            }
            _ => Ivl::whole(),
        });
        let between = between.collect();
        let fast = (at.windows(2)).fold(0.0_f64, |m, w| match w {
            [a, b] => m.max((b.x - a.x).abs().max((b.y - a.y).abs())),
            _ => m,
        });
        let far = p.lo.abs().max(p.hi.abs());
        let float = if step > 0.0 {
            fast / step * far * f64::EPSILON
        } else {
            0.0
        };
        let build = p.build();
        let place = (at.iter()).fold(0.0_f64, |m, &q| m.max(point_rounding(q, build)));
        Self {
            at,
            between,
            off: 4.0 * (float + place),
        }
    }

    /// The part of a span across `u` at `place`, `wide`, that the roundings hide from the trim's
    /// integral: for each time it crosses, or comes as near as its rounding. Between two samples on
    /// one side of the span it can pass it and come back where its range there meets the span: two
    /// times more. `own` is a float of the net's own knots there: the net is read at its own copy,
    /// whatever copy the trim is on.
    fn across(&self, place: f64, wide: f64, own: f64) -> f64 {
        let off = self.off + 4.0 * own;
        let side = |q: &Point2| q.x < place + 0.5 * wide;
        let turns: u32 = (self.at.windows(2).zip(&self.between))
            .map(|(w, x)| match w {
                [p, q] if side(p) != side(q) => 1,
                _ if x.hi < place || place + wide < x.lo => 0,
                _ => 2,
            })
            .sum();
        let near = |q: &Point2| (q.x - place).abs() <= off + wide;
        let turns = turns.max(u32::from(self.at.iter().any(near)));
        f64::from(turns) * (off / wide).min(1.0)
    }

    /// The part of a span across `v` at `place`, `wide`, that a rule along the trim can pass by, for
    /// the part of the face's range `over` that the trim goes along; `own` as in [`Trim::across`].
    fn along(&self, place: f64, wide: f64, own: f64, over: (f64, f64)) -> f64 {
        let (lo, hi) = (self.at.iter()).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), q| {
            (l.min(q.x), h.max(q.x))
        });
        // A rule's last nodes round onto the span's ends where it is few floats long.
        let here = place.abs().max((place + wide).abs()) * f64::EPSILON;
        let floats = wide / here.max(own);
        let part = if floats < INSIDE { 1.0 } else { 4.0 / floats };
        let whole = over.1 - over.0;
        part * if whole > 0.0 { (hi - lo) / whole } else { 1.0 }
    }
}

/// The floats a span has inside from which on every node of a rule over it lies strictly inside
/// ([`passed_by`]): the first of 15 nodes is `0.0021` of the span from its end.
const INSIDE: f64 = 512.0;

/// The debt a measure names of two: a missed run's before a retry's, since its stated error is an
/// estimate there; else the first.
pub(crate) fn debt(a: Option<Owed>, b: Option<Owed>) -> Option<Owed> {
    match (a, b) {
        (_, Some(Owed::MissedRun)) => b,
        _ => a.or(b),
    }
}

/// An integral made by [`integrate`]'s second attempt, owing [`Owed::ScxRetry`]
/// (PF1222): scx's own retry chain, which the pin does not have (it holds each piece to the
/// face's scale up front). The first attempt, each piece held to `accuracy / 10` (with a bound
/// on its work where the coordinates' rounding is above that), gave up with `StepControl`,
/// and the face was integrated again with the inner integrals' stated error read as the outer
/// samples' noise, held to the rounding where that is above. Kept: holding to the rounding up front
/// loosens the stated error of faces the first attempt meets (retry-fix1). The caller that
/// holds the operation's scratch owes it on the result.
fn retried(mut integral: FaceIntegral) -> FaceIntegral {
    integral.owed = debt(Some(Owed::ScxRetry), integral.owed);
    integral
}

/// How the outer rule reads the inner integrals' stated error.
#[derive(Clone, Copy, PartialEq, Eq)]
enum InnerError {
    /// Beside the value only: the outer rule resolves `G` as if exact.
    Carried,
    /// Also as the outer samples' noise: a piece whose rules differ by no more than the
    /// inner errors can make them passes, and its error gains that ([`integrate`]).
    Noise,
}

/// Adds the fan at `corner` to the face's `value`, and to its `error` the fan's own and the
/// closure's model of a corner. The ends are read as the strips beside it read them: the
/// surface on `rail`, each edge's curve about the reference `shift` and moved there where
/// `edges` says. So the fan and a strip bound one exact point, each within what it states.
fn close_corner(
    set: Set,
    Corner { from, to }: &Corner<'_>,
    (surface, rail): (&Surface, &FaceRail<'_>),
    (shift, edges): (Vec3, bool),
    size: f64,
    value: &mut [f64],
    error: &mut [f64],
) -> Result<(), Fail> {
    let (_, leave) = from.params();
    let (enter, _) = to.params();
    let on_face = |q: Point2, p: &Piece<'_>| rail.point(q, point_rounding(q, p.build()));
    let on_edge = |p: &Piece<'_>, t: f64| p.strip.map(|s| EdgeRail::of(&s, shift, edges).point(t));
    let q_end = on_face(from.end(), from)?;
    let q_start = on_face(to.start(), to)?;
    let e_end = on_edge(from, leave).unwrap_or(q_end);
    let e_start = on_edge(to, enter).unwrap_or(q_start);
    let Some(vertex) = from
        .strip
        .map(|s| s.end)
        .or_else(|| to.strip.map(|s| s.start))
    else {
        return Ok(());
    };
    let vertex = closure::vertex_about(vertex, shift);
    let tol = from
        .strip
        .iter()
        .chain(&to.strip)
        .fold(0.0_f64, |m, s| m.max(s.tol));
    let tol = [
        (q_end, e_end),
        (q_start, e_start),
        (e_end, vertex),
        (e_start, vertex),
    ]
    .iter()
    .fold(tol, |m, (a, b)| m.max((a.0 - b.0).length()));
    let polygon = [q_end, e_end, vertex, e_start, q_start];
    let (points, off) = (polygon.map(|p| p.0), polygon.map(|p| p.1));
    let n = set.len();
    let mut fan = [0.0; MAX_COMPONENTS];
    let facing = if set.area_terms() > 0 {
        corner_normal(surface, from.end()).or_else(|| corner_normal(surface, to.start()))
    } else {
        None
    };
    let unseen = closure::fan(set, facing, &points, &mut fan);
    // the exact points' fan is larger than this one by no more than their roundings along its five
    // triangles, each at most 12 of the corner's `tol` round
    let moved = off.iter().fold(0.0_f64, |m, d| m.max(d.length()));
    closure::area_error(set, unseen + 40.0 * moved * (tol + moved), size, error);
    if set != Set::Area {
        closure::fan_rounding(set, &points, &off, error);
    }
    for ((v, e), f) in value.iter_mut().zip(error.iter_mut()).zip(&fan).take(n) {
        *v += f;
        *e += gamma(1) * v.abs();
    }
    closure::model_error(
        set,
        4.0 / 3.0 * std::f64::consts::PI * tol * tol * tol,
        size,
        error,
    );
    Ok(())
}

/// What a wall `place` off its own place adds to the flux through a patch read in its own frame:
/// the wall's area below the trim, its height the trim's. Read on the chords between the trims'
/// samples, so an estimate, as [`rim`] is.
fn walls_off(
    surface: &Surface,
    trims: impl Iterator<Item = impl Iterator<Item = Point2>>,
    set: Set,
    (place, size): (f64, f64),
    error: &mut [f64; MAX_COMPONENTS],
) {
    let mut wall = 0.0;
    for trim in trims {
        let points: Vec<Point3> = trim.map(|q| surface.point(q)).collect();
        for w in points.windows(2) {
            if let [p, q] = w {
                wall += p.z.abs().max(q.z.abs()) * p.distance(*q);
            }
        }
    }
    let powers = set.powers();
    for (e, k) in error.iter_mut().zip(powers).skip(set.volume_start()) {
        if k > 0 {
            *e += (1..k).fold(place * wall, |a, _| a * size);
        }
    }
}

/// The size, reference and sides of a patch read in its own frame, from its box there over the
/// `uv` the rules run on: the same in every pose. Its floor and walls carry no flux only while `z`
/// is read from the frame's origin, so the reference moves along `x` and `y` alone and the size
/// is no less than the farthest `z`. `most` stands in for a box that cannot be enclosed.
fn local_scale(surface: &Surface, most: f64, [u, v]: [(f64, f64); 2]) -> (f64, Point3, Vec3) {
    let uv = Extent2d::from_bounds(u.0, v.0, u.1, v.1);
    let Some(b) = uv.and_then(|uv| surface.box_over_whole_arcs(uv)) else {
        return (most, Point3::ORIGIN, Vec3::new(most, most, most));
    };
    let (lo, hi) = (b.min(), b.max());
    let size = b.max_length().max(lo.z.abs()).max(hi.z.abs());
    let mid = reference(b.mid(), size);
    (size, Point3::new(mid.x, mid.y, 0.0), hi - lo)
}

/// Scale of the axial volume integral over a cone band, and the rounding of
/// the radius at its trim. In the native frame the field vanishes at z = 0.
/// The projection of a full turn is an annulus. Form its width directly,
/// since subtracting the two radii can lose the entire width (#2463).
fn cone_band(c: &scx_surface::Cone, lo: f64, hi: f64) -> (f64, f64) {
    let (r, k) = (c.radius().mm(), c.slope());
    let radius = |v: f64| (r + k * v).abs();
    let height = |v: f64| (c.frame().origin().z + c.sense().sign() * v).abs();
    let width = k.abs() * (hi - lo);
    let area = std::f64::consts::PI * (radius(lo) + radius(hi)) * width;
    // At a shared rim the wall can differ from r + k v by the product's
    // and sum's rounding even when the frame stands at the world origin.
    let radial = gamma(2) * (r + k.abs() * lo.abs().max(hi.abs()));
    (area * height(lo).max(height(hi)), radial)
}

/// One attempt of [`integrate`]: each piece held to `held`, `reported` times the scale added
/// to the error, the surface evaluated about `near`'s net where there is one and the closure as
/// it says, the inner integrals' error read by the outer rule as `inner_error` says.
#[expect(
    clippy::too_many_lines,
    reason = "one attempt at the integral: samples, rules and error all read the same pieces"
)]
fn attempt(
    face: Face<'_>,
    set: Set,
    held: f64,
    reported: f64,
    near: &Near,
    native: Option<(&Surface, f64)>,
    inner_error: InnerError,
    meter: &mut Meter<'_>,
) -> Result<FaceIntegral, MassError> {
    let local = near.net.as_ref();
    // (an attempt that gave up may have left its own)
    meter.take_missed();
    let id: FaceId = face.id();
    let at = Entity::from(id);
    let bbox = face
        .bounding_box()
        .ok_or(MassError::Unsupported(MassUnsupported::NoBox { at }))?;
    let surface = match native {
        Some((s, _)) => s,
        None => face.surface(),
    };
    let domain = surface.domain();
    let periods = (domain.u.period(), domain.v.period());
    let Boundary {
        pieces, corners, ..
    } = pieces_over(
        face,
        periods,
        &near.trims,
        // In its own frame a patch is read to its trims alone: what its recorded gaps can carry
        // there is in its error ([`crate::axial`]), and the edges stand in the world.
        |u| native.is_none().then(|| strip(u)).flatten(),
        |_| Ok(()),
    )?;
    let corners = if native.is_none() {
        corners
    } else {
        Vec::new()
    };

    // Each piece's samples: the extents, the base, the lengths and the crossings.
    let mut sampled = Vec::with_capacity(pieces.len());
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut total = 0.0;
    for p in &pieces {
        let pts: Vec<(f64, Point2)> = (0..=SAMPLES)
            .map(|i| {
                let t = p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(SAMPLES);
                (t, p.point(t))
            })
            .collect();
        let mut len = 0.0;
        for w in pts.windows(2) {
            if let [(_, a), (_, b)] = w {
                len += (*b - *a).length();
            }
        }
        for (_, q) in &pts {
            u_lo = u_lo.min(q.x);
            u_hi = u_hi.max(q.x);
            v_lo = v_lo.min(q.y);
            v_hi = v_hi.max(q.y);
        }
        total += len;
        sampled.push((pts, len));
    }
    let mut value = [0.0; MAX_COMPONENTS];
    let mut error = [0.0; MAX_COMPONENTS];
    let mut edges = 0.0;
    let mut gaps_proved = true;
    let mut strips = 0.0;
    let mut area_owed = None;
    if pieces.is_empty() || !(u_lo <= u_hi && v_lo <= v_hi) {
        return Ok(FaceIntegral {
            reference: match native {
                Some(_) => Point3::ORIGIN,
                None => reference(bbox.mid(), bbox.max_length()),
            },
            value,
            error,
            edges: 0.0,
            gaps_proved: true,
            strips: 0.0,
            area_owed: None,
            owed: None,
        });
    }
    let extents: Vec<Extent> = sampled
        .iter()
        .map(|(pts, _)| Extent::of(pts.iter().map(|(_, q)| *q)))
        .collect();
    let base = base_v(surface, &extents);
    let far = reachable_far(bbox.min(), bbox.max());
    let over = pole_over(
        surface,
        &pieces,
        &sampled,
        v_hi,
        (far, bbox.max_length(), held),
        meter,
    )
    .map_err(|f| fail(at, f))?;
    // The inner integrals run from the pole, so the face's range does.
    let v_hi = over.map_or(v_hi, |v| v_hi.max(v));
    // The crossings are searched span by span (the pin's `trim_curve_breaks`); the pieces'
    // extents and lengths keep the samples above.
    let seen = [(u_lo, u_hi), (v_lo, v_hi)];
    let passed = passed(surface, seen, held * UNSEEN, &pieces, meter).map_err(|f| fail(at, f))?;
    let [u_reach, v_reach] = passed.reach;
    let (size, reference, sides) = if let Some((s, d)) = native {
        local_scale(s, d, [(u_lo, u_hi), (v_lo.min(base), v_hi.max(base))])
    } else {
        let size = bbox.max_length();
        (size, reference(bbox.mid(), size), bbox.max() - bbox.min())
    };
    let place = match native {
        Some(_) => Terms::of(face.surface()).stored().length(),
        None => 0.0,
    };
    let area = area_estimate(sides);
    let powers = set.powers();
    let mut scale = [0.0; MAX_COMPONENTS];
    for (s, &p) in scale.iter_mut().zip(&powers) {
        *s = area * (0..p).fold(1.0, |a, _| a * size);
    }
    let extent = Vec2::new(u_hi - u_lo, v_hi - v_lo);
    let uv_area = extent.x * extent.y;
    let uv_area = if uv_area > 0.0 { uv_area } else { 1.0 };
    let mut density = [0.0; MAX_COMPONENTS];
    for (d, s) in density.iter_mut().zip(&scale) {
        *d = s / uv_area;
    }
    // The box of a thin ring includes the empty bore. Using its volume as
    // the outer rule's floor can accept a whole arc with a large rule
    // difference. Tighten only the z flux, keeping the inner density and
    // the checks on travel along a trim independent of this estimate.
    let mut trim_scale = scale;
    let mut wall_place = place;
    if let Some((Surface::Cone(c), _)) = native {
        let (flux, radial) = cone_band(c, v_lo.min(base), v_hi.max(base));
        wall_place += radial;
        let volume = match set {
            Set::Volume => Some(1),
            Set::Full => Some(monomial([0, 0, 1])),
            Set::Area => None,
        };
        if let Some(s) = volume.and_then(|i| trim_scale.get_mut(i)) {
            *s = s.min(flux);
        }
    }
    if wall_place > 0.0 {
        let read = sampled.iter().map(|(pts, _)| pts.len() as u64).sum();
        meter.charge(read).map_err(|f| fail(at, f))?;
        let trims = sampled.iter().map(|(pts, _)| pts.iter().map(|(_, q)| *q));
        walls_off(surface, trims, set, (wall_place, size), &mut error);
    }
    for (e, d) in error.iter_mut().zip(&density) {
        *e += STEEP * d * (passed.unseen + passed.unknown);
    }
    if passed.open {
        meter.miss();
    }
    // About `c`, the reference is `reference - c`, exact ([`Local::of`] checks it); what the net's
    // own move rounds is in its terms ([`NetRead`]).
    // An analytic surface is moved by the reference itself. Its terms hold what the move rounds
    // and, as in the world, what its origin rounds at where it is stored: neighbouring faces
    // each round there, so the body they bound is known no better.
    let world = Point3::new(0.0, 0.0, 0.0);
    let still = Vec3::new(0.0, 0.0, 0.0);
    let (evaluated, origin, off) = match (local, &near.surface) {
        (Some(l), _) => (&l.net, world + l.c, still),
        (None, Some((moved, off))) => (moved, reference, *off + Terms::of(surface).stored()),
        // Read in its own frame, a patch is known no better for it: the body's faces are each
        // stored where the body lies.
        (None, None) => (surface, world, Vec3::new(place, place, place)),
    };
    // A moved net's derivatives are bounded from its polygon, and its inner rule reads that
    // bound (74 `MR2a` as built). A net in place does so only in a stuck face's last
    // attempt, its `u` bound taken per inner integral (88 `PF99`); every other face in place
    // integrates as before, to the bit.
    let offset = match (local, inner_error, surface) {
        (None, InnerError::Noise, Surface::Procedural(p)) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let in_place = match (local, inner_error) {
        (None, InnerError::Noise) if offset.is_none() => net_of(surface),
        _ => None,
    };
    let net = match (local, in_place) {
        (Some(l), _) => {
            net_of(evaluated).map(|n| NetRead::of(n, l.off, (u_lo, u_hi), (v_lo, v_hi)))
        }
        (None, Some(n)) => Some(NetRead::of(n, 0.0, NOWHERE, (v_lo, v_hi))),
        (None, None) => None,
    };
    // The normal of a net of degrees `(p, q)` is a polynomial of degrees `2p - 1` and `2q - 1`.
    let along = |axis: ParamAxis| Watch {
        areas: match evaluated {
            Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => 0,
            _ => set.volume_start(),
        },
        // the reference is in the face's box
        size: 2.0 * size,
        degree: net_of(evaluated)
            .filter(|n| !n.is_rational())
            .map(|n| (2 * n.degree(axis)).saturating_sub(1)),
    };
    let mut inner = Inner {
        surface: evaluated,
        along_v: along(ParamAxis::V),
        along_u: along(ParamAxis::U),
        set,
        reference: reference - origin,
        terms: Terms::of(evaluated).displaced(off),
        counted: local.is_some() || in_place.is_some() || offset.is_some(),
        net,
        offset,
        rough: None,
        plane: PlaneAxes::of(evaluated),
        low: matches!(
            evaluated,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        ),
        flux_exact: set == Set::Volume && evaluated.affine_along_v(),
        short: SHORT * (v_hi - v_lo),
        accuracy: held,
        density,
        v_breaks: if evaluated.affine_along_v() {
            Vec::new()
        } else {
            surface_breaks(surface, Dir::V, v_reach.0, v_reach.1)
        },
    };
    // An angle rounds at the size of what it is summed from, a turn or a lift by turns, however
    // near zero it comes out: at each end of a piece.
    let turning = 2.0
        * gamma(PCURVE_ROUNDINGS)
        * larger(periods.0.unwrap_or(0.0), larger(u_lo.abs(), u_hi.abs()));
    // The inner integrals hold `u` and share their nodes in `v` between the surface's
    // breaks: a NURBS surface's bases are computed once per parameter.
    let mut jets = evaluated.jets::<1>();
    let u_lines = surface_breaks(surface, Dir::U, u_reach.0, u_reach.1);
    let cell_lines = cell_lines(surface, Dir::U, u_reach.0, u_reach.1);
    if let (None, InnerError::Carried, Surface::Procedural(p)) = (local, inner_error, surface)
        && let Definition::Offset(o) = p.definition()
    {
        inner.rough = inner
            .rough_spans(o, &cell_lines, [u_reach, v_reach], meter)
            .map_err(|f| fail(at, f))?;
    }
    let inner = inner;
    let bands = Bands::new(base, &inner.v_breaks);
    let mut bands = match over {
        Some(v) => bands.with_pole(v),
        None => bands,
    };
    let n = set.len();
    let total = if total > 0.0 { total } else { 1.0 };
    let shift = reference - Point3::new(0.0, 0.0, 0.0);
    // Far out the closure is read about the reference (a net as the face reads it), so a strip
    // is the gap and not the coordinates' rounding (PF7347).
    let rail = pieces
        .iter()
        .any(|p| p.strip.is_some())
        .then(|| near.rail(surface, shift));
    let across = if rail.is_some() {
        let strips = pieces.iter().filter(|p| p.strip.is_some());
        let builds = strips.fold([0.0; 2], |[a, b], p| {
            let [u, v] = p.builds();
            [larger(a, u), larger(b, v)]
        });
        let extent = [u_reach, v_reach];
        let lines = Across::of(surface, extent, builds, |work| meter.charge_aside(work));
        Some(lines.map_err(|f| fail(at, f))?)
    } else {
        None
    };
    for (i, (p, (_, len))) in pieces.iter().zip(&sampled).enumerate() {
        let own;
        let Searched { us, vs } = if let Some(s) = passed.pieces.get(i) {
            s
        } else {
            own = Searched::of(&crossing_places(p));
            &own
        };
        let mut ends = vec![p.lo, p.hi];
        ends.extend(p.breaks());
        ends.extend(
            crossings(us, &u_lines, |t| p.point(t).x)
                .iter()
                .map(|c| c.at),
        );
        ends.extend(
            crossings(vs, &inner.v_breaks, |t| p.point(t).y)
                .iter()
                .map(|c| c.at),
        );
        if let Some(split) = bands.split() {
            let found = crossings(vs, &[split], |t| p.point(t).y);
            ends.extend(found.iter().map(|c| c.at));
        }
        // perf: SD139. The excursion pass looks at every sample pair against its nearest
        // lines and finds nothing on most trims: +2.9% on a trim of 8,192 spans
        // (`a_trim_of_tiny_spans_measures_as_one_of_few`), against the coil wire's 1e-8 run
        // falling to a fifth.
        ends.extend(excursions(
            us,
            &u_lines,
            |t, side| p.slope(t, side).x,
            |t| p.point(t).x,
        ));
        ends.extend(excursions(
            vs,
            &inner.v_breaks,
            |t, side| p.slope(t, side).y,
            |t| p.point(t).y,
        ));
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let width = p.hi - p.lo;
        let build = p.build();
        let whole = p;
        let mut band = 0;
        p.pay_read(ends.len(), meter).map_err(|f| fail(at, f))?;
        for w in ends.windows(2) {
            let [a, b] = *w else { continue };
            // Where the trim's own parameter has too few floats, its piece counted from `a`; what
            // is lost where it is read as it is goes into the error ([`narrow`]).
            let part = 1.0 / (ends.len() * pieces.len()) as f64;
            let read = p
                .read((a, b), (extent, held * part), meter)
                .map_err(|f| fail(at, f))?;
            let counted = match &read {
                Reading::Counted(c) => Some(p.along(c, b - a)),
                Reading::AsIs(lost) => {
                    for (e, s) in error.iter_mut().zip(&scale) {
                        *e += lost * s;
                    }
                    None
                }
            };
            let (at_a, at_b) = (a, b);
            let (p, a, b) = match &counted {
                Some(c) => (c, c.lo, c.hi),
                None => (p, a, b),
            };
            // A node that rounds onto the piece's end is read before it.
            let own_end = whole.ends_at(at_b);
            let place = |t: f64| if own_end { short_of(t, a, b) } else { t };
            let within = bands.of(p.point(place(0.5 * (a + b))).y);
            whole.pass(&mut bands, (band, within), at_a);
            band = within;
            let base = bands.floor(band);
            let share = read.floor(len / total * (b - a) / width, part);
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, s) in floor.iter_mut().zip(&trim_scale) {
                *f = s * share;
            }
            let tol = Tol {
                accuracy: held,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: true,
                noise: None,
                travel: None,
            };
            let noise = match p.path {
                Path::Curve {
                    curve: Curve2::Nurbs(c),
                    ..
                } => derivative_rounding(c, a, b),
                _ => 0.0,
            };
            let chart = match p.path {
                Path::Curve {
                    curve: Curve2::OnChart(c),
                    ..
                } => {
                    // perf: a stuck face's last attempt alone is charged for the walk of its
                    // spline's window; every other attempt walks and is charged as before.
                    let last = inner_error == InnerError::Noise;
                    if last {
                        let work = ChartNoise::work(c, a, b);
                        meter.charge_aside(work).map_err(|f| fail(at, f))?;
                    }
                    ChartNoise::of(c, a, b, last)
                }
                _ => None,
            };
            // How far `u` runs over a piece is known from its ends, where a chart can make it
            // run fast enough for the rule to miss (a pole, an apex: PF8596). A plane's cannot.
            // perf: two points a piece, and its roundings where the two differ by more than the
            // piece's estimate.
            let along = |t: f64| {
                let q = p.point(t);
                (q.x * p.sign(), q.y - base)
            };
            let rounding = |a: f64, b: f64, nodes: Nodes<'_>| p.run_rounding(build, (a, b), nodes);
            let there = |x: f64, reach: f64, out: &mut [f64], meter: &mut Meter<'_>| {
                let mut peak = Peaks::ZERO;
                inner.at(
                    (x * p.sign(), Approach::Above),
                    (base, base + reach),
                    &mut evaluated.jets::<1>(),
                    out,
                    &mut [0.0; MAX_COMPONENTS],
                    &mut peak,
                    None,
                    meter,
                )
            };
            let tol = Tol {
                travel: (inner.plane.is_none() && !p.straight()).then_some(Travel {
                    at: &along,
                    least: turning,
                    noise: &rounding,
                    size: density.get(..n).unwrap_or_default(),
                    g: &there,
                }),
                ..tol
            };
            let (from, to) = (p.point(a), p.point(b));
            let cell = Cell::within(&cell_lines, p.point(0.5 * (a + b)).x, u_reach);
            let small = (to.x - from.x).abs() <= SMALL * (u_hi - u_lo)
                && (to.y - from.y).abs() <= SMALL * (v_hi - v_lo);
            // On a plane `G` is a polynomial of degree 4 at most in `(u, v)`, and along a
            // straight piece `(u, v)` is affine in `t`: the integrand `-G du/dt` is one of
            // degree 4 at most in `t`, one 3-point Gauss piece, exact (pin #23863).
            let rules = if inner.plane.is_some() && p.straight() {
                &[&G3][..]
            } else {
                outer(small)
            };
            // the trim's speed along `u` belongs to the integrand, so its normals' degree is not
            // the net's
            let watch = Watch {
                degree: None,
                ..inner.along_u
            };
            turn::integrate(
                rules,
                (a, b),
                tol,
                watch,
                value.get_mut(..n).unwrap_or_default(),
                error.get_mut(..n).unwrap_or_default(),
                meter,
                // the trim's speed along `u` at the last sample beside what it read
                &mut (&mut jets, Reads::default(), 0.0),
                |(jets, reads, speed), t, out, row: Option<&mut Vec<Vec3>>, meter| {
                    let t = place(t);
                    // Where the sample's rounding is read on an exact pcurve, its point and
                    // derivative come with their chart rounding from one curve jet.
                    let (q, d, chart_noise, chart_moved) = match &chart {
                        Some(c) if out.rounds => {
                            let (q, d, r, m) = c.at(t);
                            (q, d * p.sign(), r, m)
                        }
                        _ => {
                            let (q, d) = p.at(t);
                            (q, d, 0.0, 0.0)
                        }
                    };
                    *out.speed = d.x;
                    *out.reach = q.y - base;
                    if d.x == 0.0 {
                        return Ok(());
                    }
                    let dq = point_rounding(q, build);
                    let mut g = [0.0; MAX_COMPONENTS];
                    let mut ge = [0.0; MAX_COMPONENTS];
                    let mut peak = Peaks::ZERO;
                    inner.at(
                        cell.read(q.x, dq),
                        (base, q.y),
                        jets,
                        &mut g,
                        &mut ge,
                        &mut peak,
                        row.is_some().then_some(&mut *reads),
                        meter,
                    )?;
                    if let Some(row) = row {
                        *speed = d.x.abs();
                        row.extend(reads.normals.iter().map(|n| *n * *speed));
                    }
                    // The pcurve's rounding (72 §14.31): a point off by `dq` in `v` moves
                    // `G` by the integrand there times `dq`, and in `u` by `G`'s change
                    // along `u`, at most the integrand's over the span from the base; the
                    // derivative off by its own rounding; the product's. A conic's point is
                    // summed from its centre and radius, an angle wave's from its mean and
                    // amplitudes ([`conic_size`]): where these are far above the point, its
                    // rounding is noise from sample to sample that halving never resolves (a
                    // rod's sliver over a block: 88 `PF3959`). So on a conic it is read as
                    // the sample's rounding, as the step control reads it, and counted there
                    // once instead of in the sample's error.
                    let dd = gamma(PCURVE_ROUNDINGS) * d.x.abs().max(d.y.abs());
                    let span = (q.y - base).abs();
                    let dx = d.x.abs();
                    let (dq_error, dq_rounding) = if build > 0.0 { (0.0, dq) } else { (dq, 0.0) };
                    let reads = g.iter().zip(&ge).zip(peak.f.iter().zip(&peak.du));
                    for ((v, e), ((gv, gerr), (pf, pu))) in
                        out.value.iter_mut().zip(out.error.iter_mut()).zip(reads)
                    {
                        *v = -gv * d.x;
                        *e = gerr * dx
                            + gamma(1) * (gv * d.x).abs()
                            + gv.abs() * dd
                            + (pf + span * pu) * dq_error * dx;
                    }
                    // A NURBS pcurve's derivative also carries its polygon's rounding, which
                    // may be far above its own size: a rounding, as the step control reads it.
                    // So does an exact pcurve's, its 3-D curve's polygon rounding carried
                    // through the chart (88 `PF1140`).
                    let noise = noise + chart_noise;
                    let shifts = g.iter().zip(peak.f.iter().zip(&peak.du));
                    for (r, (gv, (pf, pu))) in out.rounding.iter_mut().zip(shifts) {
                        *r = gv.abs() * noise + (pf + span * pu) * (dq_rounding + chart_moved) * dx;
                    }
                    // Where the inner rule passes on its samples' rounding (a moved net),
                    // `G` is off by up to its stated error however the outer rule cuts:
                    // that too is a rounding, as the step control reads it (74 `MR2a`). So
                    // it is where `G`'s own cuts made the outer rule give up (88 `PF38`).
                    if inner.counted || inner_error == InnerError::Noise {
                        for (r, gerr) in out.rounding.iter_mut().zip(&ge) {
                            *r += gerr * dx;
                        }
                    } else if inner.rough.is_some() {
                        for (r, noise) in out.rounding.iter_mut().zip(&peak.noise) {
                            *r += noise * dx;
                        }
                    }
                    Ok(())
                },
                |(jets, reads, speed), t, _, row, meter| {
                    let q = p.point(place(t));
                    let at = cell.read(q.x, point_rounding(q, build));
                    reads.again(evaluated, jets, at, q.y, *speed, row, meter)
                },
            )
            .map_err(|f| fail(at, f))?;
        }
        p.pass(&mut bands, (band, 0), p.hi);
        if let (Some(strip), Some(rail), Some(across)) = (p.strip, &rail, &across) {
            let sign = match p.path {
                Path::Curve { sign, .. } => sign,
                Path::Segment { .. } => 1.0,
            };
            let edge = EdgeRail::of(&strip, shift, near.edges);
            let builds = p.builds();
            let mut ends = ends.clone();
            if let Curve::Nurbs(c) = strip.edge {
                ends.extend(c.knots().iter().copied().filter(|&k| p.lo < k && k < p.hi));
                ends.sort_by(f64::total_cmp);
                ends.dedup();
            }
            p.pay_read(ends.len(), meter).map_err(|f| fail(at, f))?;
            narrow::pay_edge(edge.curve(), ends.len(), meter).map_err(|f| fail(at, f))?;
            // the widest the strip is where it was sampled
            let mut found = 0.0_f64;
            // the farthest the edge stands off the surface
            let mut stands = 0.0_f64;
            for w in ends.windows(2) {
                let [a, b] = *w else { continue };
                // As the trim's: the trim and the edge are each counted from `a` where they are
                // splines, and read at `a` and the count otherwise.
                // What the trim loses as it is was stated with its own integral.
                let part = 1.0 / (ends.len() * pieces.len()) as f64;
                let spline = match p
                    .read((a, b), (extent, held * part), meter)
                    .map_err(|f| fail(at, f))?
                {
                    Reading::Counted(c) => Some(c),
                    Reading::AsIs(_) => None,
                };
                let whole = (bbox.max_length(), held * part);
                let own_edge = match narrow::edge(edge.curve(), (a, b), whole, meter)
                    .map_err(|f| fail(at, f))?
                {
                    Reading::Counted(c) => Some(edge.along(c)),
                    Reading::AsIs(lost) => {
                        for (e, s) in error.iter_mut().zip(&scale) {
                            *e += lost * s;
                        }
                        None
                    }
                };
                let count = spline.is_some() || own_edge.is_some();
                let (from, to) = (a, b);
                let (a, b) = if count { (0.0, b - a) } else { (a, b) };
                let read = |counted: bool| {
                    move |t: f64| {
                        if counted {
                            t
                        } else if count {
                            short_of(from + t, from, to)
                        } else {
                            short_of(t, from, to)
                        }
                    }
                };
                let (on_trim, on_edge) = (read(spline.is_some()), read(own_edge.is_some()));
                let edge = own_edge.as_ref().unwrap_or(&edge);
                let p = &spline.as_ref().map_or(*p, |c| p.along(c, b));
                let cells = across.cells(p.point(on_trim(0.5 * (a + b))), builds);
                let share = len / total * (b - a) / width;
                let share = if count { larger(share, part) } else { share };
                let mut floor = [0.0; MAX_COMPONENTS];
                for (f, s) in floor.iter_mut().zip(&scale) {
                    *f = s * share;
                }
                // The strip's samples round at its points' size, which halving cannot
                // resolve where the pcurve's image runs a few roundings from the edge: a
                // piece within it passes, its rounding added to its error (88 `PF99`).
                let tol = Tol {
                    accuracy: held,
                    floor: floor.get(..n).unwrap_or_default(),
                    within_rounding: true,
                    noise: None,
                    travel: None,
                };
                // the most a sample read on a crease for one beside it is off by
                let mut apart = [0.0_f64; MAX_COMPONENTS];
                kronrod::integrate(
                    outer(b - a <= SMALL * width),
                    (a, b),
                    tol,
                    value.get_mut(..n).unwrap_or_default(),
                    error.get_mut(..n).unwrap_or_default(),
                    meter,
                    |t, out, _| {
                        let rounding = out.rounds.then_some(out.rounding);
                        let (q, d) = p.at(on_trim(t));
                        let at = (Across::read(cells, q), d);
                        let (w, off) = closure::strip_at(
                            set,
                            (rail, edge),
                            sign,
                            at,
                            on_edge(t),
                            (out.value, &mut apart),
                            rounding,
                        )?;
                        found = found.max(w);
                        stands = stands.max(off);
                        Ok(())
                    },
                )
                .map_err(|f| fail(at, f))?;
                // held by its largest over the window, for it comes and goes with the rounding
                for (e, d) in error.iter_mut().zip(&apart).take(n) {
                    *e += d * (b - a).next_up();
                }
            }
            // a share of the asked accuracy, as the cells have
            let asked = (set.area_terms() > 0)
                .then(|| held * CELL * scale.first().copied().unwrap_or(0.0) * len / total);
            let StripError {
                off,
                length,
                wide,
                proved,
                covered,
            } = strip_error(surface, (p, &ends), &strip, found, asked, meter)
                .map_err(|f| fail(at, f))?;
            gaps_proved &= proved;
            strips += crate::axial::strip_area(wide, length);
            if !covered {
                area_owed = Some(Owed::StripArea);
            }
            if set.area_terms() > 0 {
                edges += stands * length;
                closure::area_error(set, off, size, &mut error);
            }
            closure::model_error(
                set,
                std::f64::consts::PI * wide * wide * length,
                size,
                &mut error,
            );
        }
    }
    // perf: a band's cells read one set of nodes in `v` at every `u`, and a table of bases keeps the
    // first ones it reads: the trims' samples, most of them read once, had filled it.
    let mut jets = evaluated.jets::<1>();
    for band in bands.full(&u_lines) {
        let (lo, hi) = band.v;
        let mut widest = Peaks::ZERO;
        for cell in &band.cells {
            let (a, b) = cell.u;
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, d) in floor.iter_mut().zip(&density) {
                *f = d * (b - a) * (hi - lo);
            }
            let tol = Tol {
                accuracy: held * CELL,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: true,
                noise: None,
                travel: None,
            };
            // Two trims that meet on a floor leave a cell of a few roundings between them.
            let rule = if b - a <= SHORT * (u_hi - u_lo) {
                &K3
            } else {
                &K7
            };
            let count = f64::from(cell.count);
            turn::integrate(
                &[rule],
                (a, b),
                tol,
                inner.along_u,
                value.get_mut(..n).unwrap_or_default(),
                error.get_mut(..n).unwrap_or_default(),
                meter,
                &mut (&mut jets, Reads::default()),
                |(jets, reads), u, out, row: Option<&mut Vec<Vec3>>, meter| {
                    inner.at(
                        (u, Approach::Above),
                        (lo, hi),
                        jets,
                        out.value,
                        out.error,
                        &mut widest,
                        row.is_some().then_some(&mut *reads),
                        meter,
                    )?;
                    if let Some(row) = row {
                        row.extend(reads.normals.iter().map(|n| *n * count.abs()));
                    }
                    for (v, e) in out.value.iter_mut().zip(out.error.iter_mut()) {
                        *v *= count;
                        *e = *e * count.abs() + gamma(1) * v.abs();
                    }
                    // (read as the trim's samples' is, above)
                    if inner.counted || inner_error == InnerError::Noise {
                        for (r, e) in out.rounding.iter_mut().zip(out.error.iter()) {
                            *r += e;
                        }
                    } else if inner.rough.is_some() {
                        for (r, noise) in out.rounding.iter_mut().zip(&widest.noise) {
                            *r += noise * count.abs();
                        }
                    }
                    Ok(())
                },
                |(jets, reads), u, end, row, meter| {
                    let at = (u, inside(end));
                    reads.again(evaluated, jets, at, hi, count.abs(), row, meter)
                },
            )
            .map_err(|f| fail(at, f))?;
        }
        if band.cells.is_empty() {
            // Its ends cancel: only their rounding is left, and no cell has read `G` there.
            let mut g = [0.0; MAX_COMPONENTS];
            let mut ge = [0.0; MAX_COMPONENTS];
            inner
                .at(
                    (band.end, Approach::Above),
                    (lo, hi),
                    &mut jets,
                    &mut g,
                    &mut ge,
                    &mut widest,
                    None,
                    meter,
                )
                .map_err(|f| fail(at, f))?;
        }
        // The ends' `u` rounds: each moves the band by `G` there times that, `G` at most the
        // largest integrand read times the height.
        for (e, f) in error.iter_mut().zip(&widest.f).take(n) {
            *e += f * (hi - lo) * band.off;
        }
    }
    if let Some(rail) = &rail {
        for corner in &corners {
            close_corner(
                set,
                corner,
                (surface, rail),
                (shift, near.edges),
                size,
                &mut value,
                &mut error,
            )
            .map_err(|f| fail(at, f))?;
        }
    }
    if reported > 0.0 {
        for (e, s) in error.iter_mut().zip(&scale).take(n) {
            *e += reported * s;
        }
    }
    let missed = meter.take_missed();
    Ok(FaceIntegral {
        reference,
        value,
        error,
        edges,
        gaps_proved,
        strips,
        area_owed,
        owed: missed.then_some(Owed::MissedRun),
    })
}

#[cfg(test)]
mod closure_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleAxis, AngleLine2, Circle};
    use scx_num::Proofs;
    use scx_num::fmath;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Sphere;

    /// Where an offset has no finite enclosure the terms read are unknown, and their rounding is
    /// finite all the same: a size, and no bound. So none is given there, and one is given on the
    /// net. An offset whose enclosure fails on its own net is refused when it is made, in every shape
    /// tried, so the missing one is read far past the net, where its sums overflow.
    #[test]
    fn a_missing_enclosure_gives_no_bound() {
        use scx_nurbs_surface::NurbsSurface;

        let at = |z: f64| {
            let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let square = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let rows = [0.0, 1.0].map(|u| [[u, 0.0, z], [u, 0.5, z], [u, 1.0, z]]);
            let net = Net::new(2, 3, rows.concat()).unwrap();
            NurbsSurface::new(line, square, net, None).unwrap()
        };
        let offset = scx_surface::Offset::from_net(
            Surface::Nurbs(Arc::new(at(0.0))),
            Length::from_mm(1.0),
            at(1.0),
            1e-6,
            &mut Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        let u = (0.3, Approach::Above);
        let (s, su, sv) = (
            Vec3::new(0.3, 0.5, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let unknown = Terms::enclosed(&offset, u, 1e300, (s, su, sv));
        assert!(matches!(unknown, Terms::Unknown));
        let (point, partials) = unknown.rounding(s, su, sv);
        let (du, dv) = partials.unwrap();
        assert!([point, du, dv].iter().all(|d| max_abs(*d).is_finite()));
        assert!(Terms::bounded(&offset, u, 1e300, (s, su, sv)).is_none());
        assert!(Terms::bounded(&offset, u, 0.5, (s, su, sv)).is_some());
    }

    /// The look for rough spans ([`look`]) reads each span once at its middle, pays for a reading
    /// before it makes it, and a stop set during the third is heard before the fourth. A span is
    /// rough that is above what a piece is held to and far above the least rough one.
    #[test]
    fn the_look_pays_first_and_hears_a_stop_in_the_middle() {
        let lines: Vec<f64> = (1..10).map(f64::from).collect();
        let run = |(low, high): (f64, f64), grant: u64, stop_at: usize| {
            let (stop, mut read) = (scx_num::budget::Stop::new(), Vec::new());
            let mut budget = Budget::new(grant);
            let mut meter = Meter::new(&mut budget, &stop);
            let out = look(&lines, (0.0, 10.0), &mut meter, |at| {
                read.push(at);
                if read.len() == stop_at {
                    stop.set();
                }
                Some(if at > 8.0 { high } else { low })
            });
            (out, read)
        };
        let whole = 10 * ENCLOSED_WORK;
        let short = (1e-3, 1e4);
        let (out, read) = run(short, whole, usize::MAX);
        assert_eq!(out.ok(), Some([vec![false; 8], vec![true; 2]].concat()));
        assert_eq!(
            read,
            (0..10).map(|i| f64::from(i) + 0.5).collect::<Vec<_>>()
        );
        // all alike, within what a piece is held to, and not far above the others
        for none in [(1e6, 1e6), (1e-9, 0.9), (1e2, 1e6)] {
            let (out, _) = run(none, whole, usize::MAX);
            assert_eq!(out.ok(), Some(vec![false; 10]), "{none:?}");
        }
        let (out, read) = run(short, whole - 1, usize::MAX);
        assert!(matches!(out, Err(Fail::Exhausted(_))));
        assert_eq!(read.len(), 9);
        let (out, read) = run(short, whole, 3);
        assert!(matches!(out, Err(Fail::Cancelled)));
        assert_eq!(read.len(), 3);
    }

    /// `points` as a spline of one span with `weights`, a trim of the cylinder of radius `r`
    /// about the z axis through `centre`, its uv from `ends`' first to its last.
    fn charted(
        (centre, r): ([f64; 3], f64),
        points: Vec<[f64; 3]>,
        weights: Option<Vec<f64>>,
        ends: [Point2; 2],
    ) -> Curve2 {
        use scx_curve::ChartKind;

        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let axis = Frame::from_axes(Point3::from_array(centre), x, z).unwrap();
        let radius = Length::from_mm(r);
        let chart = Chart::new(axis, Sense::Forward, ChartKind::Cylinder { radius }).unwrap();
        let degree = points.len() - 1;
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let knots = KnotVector::new(degree, knots).unwrap();
        let spline = NurbsCurve::new(knots, points, weights).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let trim = OnChart::new(Curve::Nurbs(Arc::new(spline)), chart, over, ends).unwrap();
        Curve2::OnChart(Arc::new(trim))
    }

    /// The rational quarter circle of radius 1 from angle 0 on the cylinder about the z axis
    /// through `centre`, its points lifted by `rise`.
    fn charted_quarter(centre: [f64; 3], rise: f64) -> Curve2 {
        let [x, y, z] = centre;
        let points = vec![
            [x + 1.0, y, z + rise],
            [x + 1.0, y + 1.0, z + rise],
            [x, y + 1.0, z + rise],
        ];
        let weights = vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0];
        let ends = [0.0, core::f64::consts::FRAC_PI_2].map(|u| Point2::new(u, rise));
        charted((centre, 1.0), points, Some(weights), ends)
    }

    fn chart_origin(curve: &Curve2) -> Point3 {
        let Curve2::OnChart(on) = curve else {
            panic!("a charted trim");
        };
        on.chart().frame().origin()
    }

    /// A rational quarter circle starts at the seam of a translated cylinder.
    /// A small positive angle gets lost if the world point rounds onto the seam
    /// before subtracting the chart origin.
    #[test]
    fn a_charted_spline_keeps_the_side_of_a_far_cylinder_seam() {
        let curve = charted_quarter([0.0, -262_144.0, 0.0], 0.0);
        let Curve2::OnChart(trim) = &curve else {
            panic!("a charted trim");
        };
        let lifted = Curve2::OnChart(Arc::new(trim.shifted([1.0, 0.0]).unwrap()));
        let local = local_trim(&curve).unwrap();
        let t = 1e-12;
        let expected = core::f64::consts::FRAC_PI_2;
        // read in the world the angle is lost: a unit in the last place there is 5.8e-11
        assert!((curve.point(t).x - expected * t).abs() > 0.5 * expected * t);
        let jet = local.jet::<1>(t, Approach::Above);
        assert!((jet.point.x - expected * t).abs() < f64::EPSILON, "{jet:?}");
        assert!((jet.d[0].x - expected).abs() < 1e-10);
        assert_eq!(jet.point.y, 0.0);
        let shifted = local_trim(&lifted).unwrap();
        let turn = shifted.point(0.5).x - local.point(0.5).x;
        assert!((turn - core::f64::consts::TAU).abs() < 1e-14);
    }

    /// Only an axis whose move is exact is taken off. Along y a radius a little above 1e-5
    /// away, `h - (h / 4 - d)` rounds by `d`, and the trim stands at 1.25 h from the axis of a
    /// cylinder of 3.5 h: its image would move by 2.24 d, more than the point itself. The trim is
    /// read as it was; with the axis at `h / 4` the same trim moves, and with it off along x as
    /// well x moves alone.
    #[test]
    fn a_charted_spline_moves_only_where_the_move_is_exact() {
        let h = fmath::powi(2.0, -18);
        let d = h * fmath::powi(2.0, -55);
        let on = |centre: [f64; 3]| {
            let [x, y, _] = centre;
            let u = 3.5 * h * fmath::atan2(h - y, h - x);
            let points = vec![[h, h, 0.0], [h, h, 1.0]];
            let ends = [Point2::new(u, 0.0), Point2::new(u, 1.0)];
            charted((centre, 3.5 * h), points, None, ends)
        };
        let y = h / 4.0 - d;
        assert_ne!(two_sum_error(h, -y, h - y), 0.0);
        assert!(local_trim(&on([0.0, y, 0.0])).is_none());
        let exact = local_trim(&on([0.0, h / 4.0, 0.0])).unwrap();
        assert_eq!(chart_origin(&exact), Point3::ORIGIN);
        let one = local_trim(&on([h / 2.0, y, 0.0])).unwrap();
        assert_eq!(chart_origin(&one), Point3::new(0.0, y, 0.0));
    }

    /// An axis whose coordinates the move would enlarge stays in the chart: a trim near the
    /// world's origin on a cylinder whose frame sits far down its axis. The uv is the same.
    #[test]
    fn a_charted_spline_keeps_an_axis_its_chart_is_far_along() {
        let down = -262_144.0;
        let far = charted_quarter([0.0, -4096.0, down], -down);
        let local = local_trim(&far).unwrap();
        assert_eq!(chart_origin(&local), Point3::new(0.0, 0.0, down));
        for i in 0..=8 {
            let t = f64::from(i) / 8.0;
            assert!((local.point(t) - far.point(t)).length() < 1e-11);
        }
        // and nothing moves where every axis stays
        assert!(local_trim(&charted_quarter([0.0, 0.0, down], -down)).is_none());
    }

    /// PF2015: a face whose trim reaches a crease knot at its extent's end (the thickened hood
    /// corner's offset face, along its net's last knot `u = 1`) bounds its windows' cell with
    /// that knot, and a sample on it is read from the face's side: from above it would take
    /// the next span's `S_u`, and `G` jumped by 6e-6 of itself across one rounding of `u`.
    #[test]
    fn a_sample_on_a_crease_knot_at_the_faces_end_is_read_from_the_face() {
        // degree 1 in `u`: the knot at 1 is a crease, the net turns there
        let points: Vec<[f64; 3]> = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]]
            .iter()
            .flat_map(|[x, z]| (0..2).map(move |j| [*x, f64::from(j), *z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        // the face's trim spans `u` in [0, 1]: the knot at 1 is no break inside it, but it
        // bounds the cell
        assert!(surface_breaks(&surface, Dir::U, 0.0, 1.0).is_empty());
        let lines = cell_lines(&surface, Dir::U, 0.0, 1.0);
        assert_eq!(lines, vec![0.0, 1.0]);
        let cell = Cell::within(&lines, 0.5, (0.0, 1.0));
        let (u, side) = cell.read(1.0, 1e-15);
        assert_eq!((u, side), (1.0, Approach::Below));
        let su = |side| {
            let jet = surface.jet::<1>(Point2::new(u, 0.5), [side, Approach::Above]);
            jet.get(1, 0).unwrap().z
        };
        // the face's own slope, not the span past the crease
        assert_eq!(su(side), 0.0);
        assert_eq!(su(Approach::Above), 1.0);
    }

    /// PF11304: a strip beside a trim that runs along the crease its face ends on is read from the
    /// face's side, the end on the line to the bit or a rounding to either side of it, at the upper
    /// end and at the lower, along `u` and along `v`.
    #[test]
    fn a_strip_on_the_crease_its_face_ends_on_is_read_from_the_face() {
        let bent = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // the height falls at 1 up to the crease at 1 and is level past it
        let height = [1.0, 0.0, 0.0];
        for dir in [Dir::U, Dir::V] {
            let along_u = matches!(dir, Dir::U);
            let mut points = Vec::new();
            let (rows, cols) = if along_u { (3_u8, 2_u8) } else { (2, 3) };
            for i in 0..rows {
                for j in 0..cols {
                    let k = usize::from(if along_u { i } else { j });
                    points.push([f64::from(i), f64::from(j), height[k]]);
                }
            }
            let net = Net::new(usize::from(rows), usize::from(cols), points).unwrap();
            let (ku, kv) = if along_u {
                (&bent, &line)
            } else {
                (&line, &bent)
            };
            let net = NurbsSurface::new(ku.clone(), kv.clone(), net, None).unwrap();
            let surface = Surface::Nurbs(Arc::new(net));
            let slope = |(t, side): (f64, Approach)| {
                let (at, sides) = if along_u {
                    (Point2::new(t, 0.5), [side, Approach::Above])
                } else {
                    (Point2::new(0.5, t), [Approach::Above, side])
                };
                let jet = surface.jet::<1>(at, sides);
                let d = if along_u {
                    jet.get(1, 0)
                } else {
                    jet.get(0, 1)
                };
                d.unwrap().z
            };
            let du = point_rounding(Point2::new(2.0, 1.0), 0.0);
            let knot = 1.0_f64;
            for end in [knot.next_down(), knot, knot.next_up()] {
                for (extent, own) in [((0.0, end), -1.0), ((end, 2.0), 0.0)] {
                    let over = (extent.0 - du, extent.1 + du);
                    let lines = strip_lines(&surface, dir, over, |_| Ok::<(), ()>(())).unwrap();
                    let cell = Beside::of(&lines, end, extent, du);
                    let zero = Vec3::new(0.0, 0.0, 0.0);
                    let rail = FaceRail::of(&surface, zero, None);
                    for t in [end.next_down(), end, end.next_up()] {
                        let other = StripPlace::at(0.5, Approach::Above);
                        let (at, along) = (cell.read(t), usize::from(!along_u));
                        let places = if along_u { [at, other] } else { [other, at] };
                        let at = Point2::new(places[0].x, places[1].x);
                        let uv = rail.on_line(places).unwrap_or(at);
                        let read = (if along_u { uv.x } else { uv.y }, places[along].side);
                        assert_eq!(slope(read), own, "{end:?} {extent:?} {t:?}");
                    }
                }
            }
        }
    }

    /// The roof `(i, height i)` over the knots `bent` of `dir`, its rows across weighing `weights`, level
    /// along the other direction, whose parameter runs from 1 to 2: how the face up to `end`, or from
    /// it, reads a sample at `t` of the strip along `end`. The point's place across the roof, its slope
    /// there, and how far its parameters were moved.
    fn weighed_read(
        (bent, weights): (&[f64], Option<&[f64]>),
        dir: Dir,
        (extent, end): ((f64, f64), f64),
        t: f64,
    ) -> (f64, f64, f64) {
        let bent = KnotVector::new(1, bent.to_vec()).unwrap();
        let line = KnotVector::new(1, vec![1.0, 1.0, 2.0, 2.0]).unwrap();
        let along_u = matches!(dir, Dir::U);
        let n = bent.knots().len() - 2;
        let pole = |i: usize, j: usize| [i as f64, j as f64, if i == 0 { 1.0 } else { 0.0 }];
        let weight = |i: usize| weights.map_or(1.0, |w| w[i]);
        let (rows, cols) = if along_u { (n, 2) } else { (2, n) };
        let across = |a: usize, b: usize| if along_u { (a, b) } else { (b, a) };
        let each = |of: &dyn Fn(usize, usize) -> [f64; 4]| -> Vec<[f64; 4]> {
            (0..rows)
                .flat_map(|a| (0..cols).map(move |b| (a, b)))
                .map(|(a, b)| {
                    let (i, j) = across(a, b);
                    of(i, j)
                })
                .collect()
        };
        let all = each(&|i, j| {
            let [x, y, z] = pole(i, j);
            [x, y, z, weight(i)]
        });
        let points = all.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
        let points = Net::new(rows, cols, points).unwrap();
        let weights = weights.map(|_| {
            let w = all.iter().map(|&[.., w]| w).collect();
            Net::new(rows, cols, w).unwrap()
        });
        let (ku, kv) = if along_u { (bent, line) } else { (line, bent) };
        let net = NurbsSurface::new(ku, kv, points, weights).unwrap();
        let surface = Surface::Nurbs(Arc::new(net));
        let place = |t: f64| {
            if along_u {
                Point2::new(t, 1.5)
            } else {
                Point2::new(1.5, t)
            }
        };
        let whole = if along_u {
            [extent, (1.0, 2.0)]
        } else {
            [(1.0, 2.0), extent]
        };
        let none = [0.0; 2];
        let across = Across::of(&surface, whole, none, |_| Ok::<(), ()>(())).unwrap();
        let rail = FaceRail::of(&surface, Vec3::new(0.0, 0.0, 0.0), None);
        let places = Across::read(across.cells(place(end), none), place(t));
        let own = Point2::new(places[0].x, places[1].x);
        let uv = rail.on_line(places).unwrap_or(own);
        let (sides, moved) = (places.map(|p| p.side), uv - own);
        let jet = surface.jet::<1>(uv, sides);
        let d = if along_u {
            jet.get(1, 0)
        } else {
            jet.get(0, 1)
        };
        (jet.point().x, d.unwrap().z, moved.length())
    }

    /// [`weighed_read`] of the roof without weights, less how far the sample was moved.
    fn roof_read(bent: &[f64], dir: Dir, face: ((f64, f64), f64), t: f64) -> (f64, f64) {
        let (x, slope, _) = weighed_read((bent, None), dir, face, t);
        (x, slope)
    }

    /// PF11304: a rounding of the parameter is no rounding of the point where the weights or a tiny
    /// span stretch the surface: such a sample is read where it is, and one beside a crease the
    /// surface is level to is on it.
    #[test]
    fn a_sample_is_moved_no_farther_than_the_surface_allows() {
        let hair = f64::EPSILON;
        for dir in [Dir::U, Dir::V] {
            // a weight of 2^40 or 2^20 past a crease at 0, the face's end one float of 1 past it
            for power in [40, 20] {
                let k = 1.0 / 4096.0;
                let (a, w) = (hair / k, (1_u64 << power) as f64);
                let x = 1.0 + a * w / (1.0 - a + a * w);
                let bent = [-1.0, -1.0, 0.0, k, k];
                let weights = [1.0, 1.0, w];
                let face = ((-1.0, hair), hair);
                let got = weighed_read((&bent, Some(&weights)), dir, face, hair);
                assert!((got.0 - x).abs() < 1e-14 * x, "2^{power} {dir:?}: {got:?}");
                assert_eq!(got.2, 0.0, "2^{power} {dir:?}");
            }
            // spans of 2^-49 round 1 and, the same roof, round 0
            let k = 1.0 / (1_u64 << 49) as f64;
            for at in [1.0, 0.0] {
                let bent = [at - k, at - k, at, at + k, at + k];
                let end = at + k / 8.0;
                let got = weighed_read((&bent, None), dir, ((at - k, end), end), end);
                assert_eq!(got, (1.125, 0.0, 0.0), "at {at} {dir:?}");
            }
            // a span one float long at the face's start, inside it
            let one = 1.0_f64;
            let bent = [0.0, 0.0, one, one.next_up(), 2.0, 2.0];
            assert_eq!(roof_read(&bent, dir, ((one, 2.0), one), one), (1.0, 0.0));
            // moved
            let bent = [-1.0, -1.0, 0.0, 1.0, 1.0];
            let got = weighed_read((&bent, None), dir, ((-1.0, hair), hair), hair);
            assert_eq!((got.0, got.1), (1.0, -1.0), "{dir:?}");
            assert_eq!(got.2, hair, "{dir:?}: {got:?}");
        }
    }

    /// PF11304: how far a sample may be moved onto a line is told per coordinate. A face whose `u` is
    /// tiny beside its `v` ends an eighth of a span past a crease, less than `v`'s rounding: its strip
    /// is read where it is, as the same roof over even knots.
    #[test]
    fn a_strip_is_not_moved_by_the_other_coordinates_rounding() {
        for k in [1.0, 1.0 / (1_u64 << 48) as f64] {
            let knots = [0.0, 0.0, k, 2.0 * k, 2.0 * k];
            for dir in [Dir::U, Dir::V] {
                let up = 9.0 * k / 8.0;
                for t in [up.next_down(), up, up.next_up()] {
                    let (x, slope) = roof_read(&knots, dir, ((0.0, up), up), t);
                    assert!((x - 1.125).abs() < 1e-12, "{k:e} {dir:?}: {x}");
                    assert_eq!(slope, 0.0, "{k:e} {dir:?}");
                }
                let down = 7.0 * k / 8.0;
                for t in [down.next_down(), down, down.next_up()] {
                    let (x, slope) = roof_read(&knots, dir, ((down, 2.0 * k), down), t);
                    assert!((x - 0.875).abs() < 1e-12, "{k:e} {dir:?}: {x}");
                    assert_eq!(slope * k, -1.0, "{k:e} {dir:?}");
                }
            }
        }
    }

    /// PF11304: on a crease at the parameter 0 a sample has no size of its own to round by. One off by
    /// the rounding of the face's extent is read from the window's side, on the line. An eighth of a
    /// tiny span past it is as little: a face that ends on the line has that sample on it, and one that
    /// ends at the sample has it where it is.
    #[test]
    fn a_sample_beside_the_parameter_0_rounds_as_the_faces_extent() {
        let off = f64::EPSILON;
        for dir in [Dir::U, Dir::V] {
            let knots = [-1.0, -1.0, 0.0, 1.0, 1.0];
            for t in [-off, 0.0, off] {
                for (extent, slope) in [((-1.0, 0.0), -1.0), ((0.0, 1.0), 0.0)] {
                    assert_eq!(roof_read(&knots, dir, (extent, 0.0), t).1, slope, "{t:e}");
                }
            }
            let k = 8.0 * off;
            let knots = [-1.0, -1.0, 0.0, k, 1.0, 1.0];
            let past = k / 8.0;
            let on = roof_read(&knots, dir, ((-1.0, 0.0), 0.0), past);
            assert_eq!(on, (1.0, -1.0), "{dir:?}");
            let (x, slope) = roof_read(&knots, dir, ((-1.0, past), past), past);
            assert!((x - 1.125).abs() < 1e-12 && slope == 0.0, "{dir:?}: {x}");
        }
    }

    /// PF11304: a knot a rounding past the crease a face ends on to the bit is not taken for that end:
    /// the span between the two is outside the face, and here the roof runs a whole unit across it.
    #[test]
    fn a_knot_a_rounding_past_the_crease_is_not_the_faces_end() {
        let one = 1.0_f64;
        for dir in [Dir::U, Dir::V] {
            let after = [0.0, 0.0, 1.0, one.next_up(), 2.0, 2.0];
            for t in [one.next_down(), one, one.next_up()] {
                let (x, slope) = roof_read(&after, dir, ((0.0, one), one), t);
                assert!((x - 1.0).abs() < 1e-12, "{dir:?} {t:?}: {x}");
                assert_eq!(slope, -1.0, "{dir:?} {t:?}");
            }
            let before = [0.0, 0.0, one.next_down(), 1.0, 2.0, 2.0];
            for t in [one.next_down(), one, one.next_up()] {
                let (x, slope) = roof_read(&before, dir, ((one, 2.0), one), t);
                assert!((x - 2.0).abs() < 1e-12, "{dir:?} {t:?}: {x}");
                assert_eq!(slope, 0.0, "{dir:?} {t:?}");
            }
        }
    }

    /// PF11304: a strip has no lines along a direction with a period, whose two ends may be a gap
    /// apart, and keeps the creases of the other. A dense net's knots are paid for block by block,
    /// those in the range alone, and a refusal ends the walk.
    #[test]
    fn a_strips_lines_are_of_open_directions_and_paid() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 2e-5]];
        let points = ring.map(|[x, y]| [0.0, 1.0, 3.0].map(|z| [x, y, 1e6 + z]));
        let net = Net::new(5, 3, points.concat()).unwrap();
        let net = NurbsSurface::new(u, v, net, None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        assert!(net.cut_gap(ParamAxis::U).unwrap() > 0.0);
        let closed = Surface::Nurbs(Arc::new(net));
        let free = |_| Ok::<(), ()>(());
        let lines = |dir, over| strip_lines(&closed, dir, over, free).unwrap();
        assert_eq!(lines(Dir::U, (0.5, 4.5)), Vec::<f64>::new());
        assert_eq!(lines(Dir::V, (0.0, 1.0)), vec![0.0, 0.5, 1.0]);

        let many = 20_000_u32;
        let mut knots = vec![0.0];
        knots.extend((0..many).map(f64::from));
        knots.push(f64::from(many - 1));
        let points = (0..many).flat_map(|i| [0.0, 1.0].map(|y| [f64::from(i), y, 0.0]));
        let net = Net::new(many as usize, 2, points.collect()).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let dense = NurbsSurface::new(KnotVector::new(1, knots).unwrap(), line, net, None);
        let dense = Surface::Nurbs(Arc::new(dense.unwrap()));
        let paid = |over, grant: u64| {
            let (mut spent, mut calls) = (0, 0);
            let found = strip_lines(&dense, Dir::U, over, |work| {
                (spent, calls) = (spent + work, calls + 1);
                if spent > grant { Err(()) } else { Ok(()) }
            });
            (found.map(|l| l.len()), spent, calls)
        };
        assert_eq!(paid((-1.0, 3e4), 1000), (Ok(20_000), 16 * 4 + 14, 5));
        assert_eq!(paid((-1.0, 3e4), 20), (Err(()), 32, 2));
        assert_eq!(paid((9_000.5, 9_010.5), 0), (Ok(10), 0, 1));
        // the meter it is paid from: a grant too short, and a stop
        let stop = scx_num::budget::Stop::new();
        let mut budget = Budget::new(20);
        let mut meter = Meter::new(&mut budget, &stop);
        let walk = |m: &mut Meter<'_>| {
            strip_lines(&dense, Dir::U, (-1.0, 3e4), |work| m.charge_aside(work))
        };
        assert!(matches!(walk(&mut meter), Err(Fail::Exhausted(_))));
        stop.set();
        assert!(matches!(walk(&mut meter), Err(Fail::Cancelled)));
    }

    /// A long trim beside a long list of knots: what is gone over for the lines it passes is paid
    /// for, the knots too, so a grant too short for any part of it ends it, and a stop does.
    #[test]
    fn a_long_trim_beside_many_knots_is_paid() {
        let many = 20_000_u32;
        let mut knots = vec![0.0];
        knots.extend((0..many).map(f64::from));
        knots.push(f64::from(many - 1));
        let points = (0..many).flat_map(|i| [0.0, 1.0].map(|y| [f64::from(i), y, 0.0]));
        let net = Net::new(many as usize, 2, points.collect()).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let dense = NurbsSurface::new(KnotVector::new(1, knots).unwrap(), line, net, None);
        let dense = Surface::Nurbs(Arc::new(dense.unwrap()));

        let stop = scx_num::budget::Stop::new();
        let mut budget = Budget::unlimited();
        let mut calls = 0;
        let mut meter = Meter::new(&mut budget, &stop);
        let lines = cell_lines_paid(&dense, Dir::U, (-1.0, 3e4), &mut |work| {
            calls += 1;
            meter.charge_aside(work)
        });
        assert_eq!(lines.unwrap(), cell_lines(&dense, Dir::U, -1.0, 3e4));
        assert_eq!((calls, budget.used()), (5, 16 * 4 + 14));
        // stopped before the third block of them
        let mut meter = Meter::new(&mut budget, &stop);
        let mut calls = 0;
        let lines = cell_lines_paid(&dense, Dir::U, (-1.0, 3e4), &mut |work| {
            calls += 1;
            if calls == 3 {
                stop.set();
            }
            meter.charge_aside(work)
        });
        assert!(matches!(lines, Err(Fail::Cancelled)) && calls == 3);

        // to and fro in both coordinates, over every knot
        let spans = 500_u32;
        let mut knots = vec![0.0; 2];
        knots.extend((0..=spans).map(f64::from));
        knots.extend([f64::from(spans); 2]);
        let step = f64::from(many - 1) / f64::from(spans + 1);
        let points = (0..spans + 2).map(|i| {
            let to_and_fro = if i % 2 == 0 { 0.0 } else { 1.0 };
            let u = f64::from(i) * step + 100.0 * to_and_fro;
            [u.min(f64::from(many - 1)), to_and_fro]
        });
        let trim = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points.collect(), None);
        let trim = Curve2::Nurbs(Arc::new(trim.unwrap()));
        let piece = Piece {
            path: Path::Curve {
                curve: &trim,
                sign: 1.0,
                original: None,
            },
            lo: 0.0,
            hi: f64::from(spans),
            strip: None,
        };
        let seen = [(0.0, f64::from(many - 1)), (0.0, 1.0)];
        let run = |grant: u64, stop: &scx_num::budget::Stop| {
            let mut budget = Budget::new(grant);
            let mut meter = Meter::new(&mut budget, stop);
            let found = passed(&dense, seen, 1e-9, &[piece], &mut meter);
            (
                found.map(|p| ((p.unseen + p.unknown).to_bits(), p.open)),
                budget.used(),
            )
        };
        let free = scx_num::budget::Stop::new();
        let (found, cost) = run(u64::MAX, &free);
        assert!(matches!(found, Ok((_, false))) && cost > 78, "{cost}");
        for grant in [0, 1, 40, 78, cost / 2, cost - 1] {
            let (found, _) = run(grant, &free);
            assert!(matches!(found, Err(Fail::Exhausted(_))), "{grant}");
        }
        assert!(matches!(run(cost, &free).0, Ok((_, false))));
        assert!(matches!(run(u64::MAX, &stop).0, Err(Fail::Cancelled)));
    }

    /// A trim read on a cylinder's chart from a line through the axis: it turns half round at the axis,
    /// and no stretch that holds the axis has a finite slope. The allowance for a trim not enclosed is
    /// told, though no line of the net lies beside the part that is; a face of the same net whose trim
    /// is enclosed tells nothing.
    #[test]
    fn a_trim_not_enclosed_all_along_is_told() {
        let line = |a: [f64; 2]| {
            let points = [0.0, 1.0].map(|t| [a[0] + t * (a[1] - a[0]), 0.0, t]);
            let curve = NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                points.to_vec(),
                None,
            );
            let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            let axis = Frame::from_axes(Point3::from_array([0.0; 3]), x, z).unwrap();
            let radius = Length::from_mm(1.0);
            let kind = scx_curve::ChartKind::Cylinder { radius };
            let chart = Chart::new(axis, Sense::Forward, kind).unwrap();
            let end = |x: f64| if x < 0.0 { std::f64::consts::PI } else { 0.0 };
            let ends = [Point2::new(end(a[0]), 0.0), Point2::new(end(a[1]), 1.0)];
            let over = Extent1d::new(0.0, 1.0).unwrap();
            OnChart::new(Curve::Nurbs(Arc::new(curve.unwrap())), chart, over, ends)
        };
        let through = Curve2::OnChart(Arc::new(line([-1.0, 1.0]).unwrap()));
        let beside = Curve2::OnChart(Arc::new(line([1.0, 2.0]).unwrap()));
        // its knots lie far from the trim
        let knots = vec![0.0, 0.0, 90.0, 100.0, 100.0];
        let points = [0.0, 90.0, 100.0].map(|x| [0.0, 1.0].map(|y| [x, y, 0.0]));
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, points.concat()).unwrap(),
            None,
        );
        let net = Surface::Nurbs(Arc::new(net.unwrap()));
        let stop = scx_num::budget::Stop::new();
        for (trim, open) in [(&through, true), (&beside, false)] {
            let mut budget = Budget::unlimited();
            let mut meter = Meter::new(&mut budget, &stop);
            let piece = Piece {
                path: Path::Curve {
                    curve: trim,
                    sign: 1.0,
                    original: None,
                },
                lo: 0.0,
                hi: 1.0,
                strip: None,
            };
            let seen = [(0.0, 4.0), (0.0, 1.0)];
            let found = passed(&net, seen, 1e-9, &[piece], &mut meter);
            let found = found.map_err(|_| "it was paid").unwrap();
            let want = if open { 4.0 } else { 0.0 };
            assert_eq!((found.open, found.unknown), (open, want));
        }
    }

    /// PF2692: a face that starts on a crease knot (a thread groove's flank, on the radial
    /// law's knot where the face begins) and whose trim is stored a rounding below it has a
    /// window in that sliver; it lies in the face's first cell and its samples are read on the
    /// knot from above, the face's own slope, not the span below. The same at the face's end
    /// from below. A face that truly runs past a line keeps the cell it is in.
    #[test]
    fn a_trim_a_rounding_past_the_faces_first_line_is_read_from_the_face() {
        // degree 1 in `u`: the knot at 1 is a crease, the net turns there
        let points: Vec<[f64; 3]> = [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0]]
            .iter()
            .flat_map(|[x, z]| (0..2).map(move |j| [*x, f64::from(j), *z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        // the face spans `u` in [1, 2], its trim's lowest sample one ulp below the knot
        let start = 1.0_f64.next_down();
        let lines = cell_lines(&surface, Dir::U, start, 2.0);
        assert_eq!(lines, vec![1.0, 2.0]);
        let du = point_rounding(Point2::new(start, 0.5), 0.0);
        let cell = Cell::within(&lines, start, (start, 2.0));
        assert_eq!((cell.lo, cell.hi), (1.0, 2.0));
        let (u, side) = cell.read(start, du);
        assert_eq!((u, side), (1.0, Approach::Above));
        let su = |u, side| {
            let jet = surface.jet::<1>(Point2::new(u, 0.5), [side, Approach::Above]);
            jet.get(1, 0).unwrap().z
        };
        // the face's own slope; the cell below would read the span past the crease
        assert_eq!(su(u, side), 0.0);
        let below = Cell::of(&lines, start).read(start, du);
        assert_eq!(su(below.0, below.1), -1.0);
        // the end, mirrored: a face on [0, 1] whose trim reaches one ulp past the knot
        let end = 1.0_f64.next_up();
        let lines = cell_lines(&surface, Dir::U, 0.0, end);
        assert_eq!(lines, vec![0.0, 1.0]);
        let cell = Cell::within(&lines, end, (0.0, end));
        assert_eq!((cell.lo, cell.hi), (0.0, 1.0));
        assert_eq!(cell.read(end, du), (1.0, Approach::Below));
        // a face that runs well below its first line keeps the cell it is in
        let cell = Cell::within(&[1.0, 2.0], 0.5, (0.0, 2.0));
        assert_eq!((cell.lo, cell.hi), (f64::NEG_INFINITY, 1.0));
    }

    /// PF1779, SD139: a sample within its rounding of its cell's line is read from the cell's
    /// side, on the line where it lies past it, never across it; elsewhere at itself.
    #[test]
    fn a_sample_by_its_cells_line_is_read_from_inside_the_cell() {
        let lines = [-1.0, 0.0, 1.0];
        let cell = Cell::of(&lines, 0.5);
        assert_eq!((cell.lo, cell.hi), (0.0, 1.0));
        let du = 1e-15;
        // Past a line or on it: on it, from the cell's side, whether the face ends there
        // (PF2015) or runs on past it (PF6898).
        assert_eq!(cell.read(1.0_f64.next_up(), du), (1.0, Approach::Below));
        assert_eq!(cell.read(1.0, du), (1.0, Approach::Below));
        for end in [1.0, 1.5] {
            let cell = Cell::within(&lines, 0.5, (0.0, end));
            assert_eq!(cell.read(1.0, du), (1.0, Approach::Below), "{end}");
        }
        for u in [-1e-16, 0.0] {
            assert_eq!(cell.read(u, du), (0.0, Approach::Above), "{u:e}");
        }
        // Inside, by a line: its own place, from the cell's side.
        assert_eq!(cell.read(1.0 - 1e-16, du), (1.0 - 1e-16, Approach::Below));
        assert_eq!(cell.read(1e-16, du), (1e-16, Approach::Above));
        assert_eq!(cell.read(0.5, du), (0.5, Approach::Above));
        // A sample farther past the line is left as it is.
        assert_eq!(cell.read(1.0 + 1e-14, du), (1.0 + 1e-14, Approach::Above));
        // Past the outermost lines a cell is unbounded on that side.
        let out = Cell::of(&lines, 2.0);
        assert_eq!((out.lo, out.hi), (1.0, f64::INFINITY));
        assert_eq!(out.read(1e300, du), (1e300, Approach::Above));
        assert_eq!(Cell::of(&lines, -2.0).lo, f64::NEG_INFINITY);
    }

    /// PF1187: a plane face 1e-3 wide and 0.12 long whose frame's origin lies 400 away. Its
    /// pcurves' coordinates round at 400 and an inner integral's ends cancel down to its
    /// width, so the reachable accuracy is read over the 1e-3, not over the 0.12: eight
    /// roundings of 400 over 1e-3, above the 1e-13 a piece is held to, so the integration
    /// takes the rounding's floor rather than failing to meet the 1e-13.
    #[test]
    fn a_thin_plane_face_far_from_its_frames_origin_reads_its_rounding_over_its_width() {
        use scx_num::frame::Frame;
        let frame = Frame::new(
            Point3::new(-264.0, -294.0, 25.5),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let (min, max) = (
            Point3::new(29.5, -0.06, 25.5),
            Point3::new(29.501, 0.06, 25.5),
        );
        // The largest coordinate from the origin: y, from -294 out to 0.06.
        let far = 294.06;
        let got = reachable_on(&plane, 0.0, min, max, 0.12);
        let want = COORD_ROUNDINGS * f64::EPSILON * far / 1e-3;
        assert!(
            (got - want).abs() <= 1e-3 * want,
            "{got:e} against {want:e}"
        );
        assert!(got > 1e-13);
        // Square to the frame's axes the face is as wide as it is long: its extent stands.
        let square = (
            Point3::new(29.5, -0.06, 25.5),
            Point3::new(29.62, 0.06, 25.5),
        );
        let wide = reachable_on(&plane, 0.0, square.0, square.1, 0.12);
        assert!(wide <= 1e-3 / 0.12 * got * (1.0 + 1e-9), "{wide:e}");
    }

    /// A cubic Bezier pcurve `A + D t` far from the origin and short: its derivative is the
    /// difference of points of the polygon's size, and its rounding is that size's, far above
    /// the derivative's own (the squeezed ridge, research 75 §13.77). The polygon bound covers
    /// what the evaluation misses by; the derivative's own size would not.
    #[test]
    fn a_short_pcurve_far_out_has_its_polygons_rounding() {
        let (a, d) = ([5.0, 7.071_067_811_865_476], [1e-4, 0.0]);
        let points: Vec<[f64; 2]> = (0..4)
            .map(|i| {
                let s = f64::from(i) / 3.0;
                [a[0] + d[0] * s, a[1] + d[1] * s]
            })
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = NurbsCurve::new(knots, points, None).unwrap();
        let bound = derivative_rounding(&curve, 0.0, 1.0);
        // The polygon's own rounding moves the exact derivative `3 (P[1] - P[0])` and its
        // kind by at most a few roundings of the points.
        let placed = 6.0 * f64::EPSILON * 8.0;
        let mut worst = 0.0_f64;
        for i in 1..1000 {
            let t = f64::from(i) / 1000.0;
            let (_, [dt]) = curve.jet::<1>(t, Approach::Above).unwrap();
            worst = worst.max((dt[0] - d[0]).abs()).max((dt[1] - d[1]).abs());
        }
        assert!(worst <= bound + placed, "{worst} against {bound}");
        assert!(worst > gamma(PCURVE_ROUNDINGS) * d[0], "{worst}");
        assert!(bound > 1000.0 * gamma(PCURVE_ROUNDINGS) * d[0], "{bound}");
    }

    /// An exact pcurve on a torus over a short cubic edge curve beside the tube (88 `PF1140`):
    /// the 3-D derivative is a difference of polygon points of the tube's size, rounding far
    /// above its own size, and the chart carries that into the pcurve's `u'`. The bound
    /// covers what the evaluation misses by, where the pcurve's own size (all a non-NURBS
    /// pcurve had before) does not.
    #[test]
    fn an_exact_pcurve_carries_its_curves_polygon_rounding() {
        use scx_curve::{Chart, ChartKind};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        let frame = Frame::from_axes(
            Point3::new(10.0, -1.0, 7.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let chart = Chart::new(
            frame,
            Sense::Forward,
            ChartKind::Torus {
                major: Length::from_mm(7.0),
            },
        )
        .unwrap();
        let (a, d) = ([16.3, 2.1, 7.6], [-3e-4, 7e-4, 1e-4]);
        let points: Vec<[f64; 3]> = (0..4)
            .map(|i| {
                let s = f64::from(i) / 3.0;
                [a[0] + d[0] * s, a[1] + d[1] * s, a[2] + d[2] * s]
            })
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let q = OnChart::new(curve, chart, over, [Point2::new(0.0, 0.0); 2]).unwrap();
        let reference =
            OnChart::new(q.curve().clone(), chart, over, [q.point(0.0), q.point(1.0)]).unwrap();
        let noise = ChartNoise::of(&reference, 0.0, 1.0, false).unwrap();
        let exact = Vec3::new(d[0], d[1], d[2]);
        let mut worst = 0.0_f64;
        let mut size = 0.0_f64;
        for i in 1..1000 {
            let t = f64::from(i) / 1000.0;
            let [got] = reference.jet::<1>(t, Approach::Above).d;
            let [want] = reference
                .jet_through::<f64, 1>(t, Approach::Above, |at| CurveJet {
                    point: reference.curve().point(at),
                    d: [exact],
                })
                .d;
            let off = (got.x - want.x).abs();
            let (q, dq, bound, _) = noise.at(t);
            assert_eq!((q, dq), (reference.point(t), got), "{t}");
            assert!(
                off <= bound + 4.0 * f64::EPSILON * want.x.abs(),
                "{t}: {off}"
            );
            worst = worst.max(off);
            size = size.max(want.x.abs());
        }
        assert!(
            worst > gamma(PCURVE_ROUNDINGS) * size,
            "{worst} against {size}"
        );
    }

    /// PF4430: a weld's circle (R 20 balls overlapping 1e-9) passing 2.8e-5 from a ball's
    /// pole, in a frame turned off the world's axes. Read through the sphere's chart its `u'`
    /// is noisy far above its own size: the circle's point rounds at its terms about the
    /// chart's origin (its centre's offset, 12 or so), and near the axis the chart magnifies a
    /// point's move by `1 / rho` and `u'`'s by `|C'| / rho^2`. The closed form's chart bound
    /// is read only with `exact` (a stuck face's last attempt), gives the pcurve's own bits,
    /// and holds what moving the point by a few roundings of its size on any axis does to
    /// `u'`, which is far above the pcurve's own size.
    #[test]
    fn an_exact_circle_beside_a_pole_carries_the_charts_rounding() {
        use scx_curve::{Chart, ChartKind, Circle};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        // The case's frames less the ball's centre (exact differences): the chart's origin
        // at the world's, so a point moved by a rounding of its size about it is moved.
        let sphere = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(
                0.300_586_716_705_200_54,
                -0.500_977_861_175_334_3,
                0.811_584_135_104_041_5,
            ),
            Vec3::new(0.857_492_925_712_544_2, 0.514_495_755_427_526_6, 0.0),
        )
        .unwrap();
        let chart = Chart::new(sphere, Sense::Forward, ChartKind::Sphere).unwrap();
        let frame = Frame::new(
            Point3::new(
                737.323_884_466_185_3 - 731.3,
                -422.712_263_723_285_7 + 412.7,
                272.131_678_627_099_23 - 255.9,
            ),
            Vec3::new(
                0.301_194_223_316_796_5,
                -0.500_613_186_176_798,
                0.811_583_931_375_25,
            ),
            Vec3::new(
                0.953_562_813_788_683_6,
                0.158_124_664_272_071_53,
                -0.256_348_494_647_916_6,
            ),
        )
        .unwrap();
        let circle = Circle::new(
            frame,
            Length::from_mm(0.014_142_845_510_626_67),
            Sense::Forward,
        )
        .unwrap();
        // The circle's stretch beside the pole: its nearest point is at about 3.5948.
        let over = Extent1d::new(3.5, 3.6).unwrap();
        let q = OnChart::new(
            Curve::Circle(circle),
            chart,
            over,
            [Point2::new(0.0, 0.0); 2],
        )
        .unwrap();
        let reference =
            OnChart::new(q.curve().clone(), chart, over, [q.point(3.5), q.point(3.6)]).unwrap();
        assert!(ChartNoise::of(&reference, 3.5, 3.6, false).is_none());
        let noise = ChartNoise::of(&reference, 3.5, 3.6, true).unwrap();
        let o = sphere.origin();
        let (mut worst, mut own) = (0.0_f64, 0.0_f64);
        for i in 0..=2000 {
            let t = 3.59 + 1e-5 * f64::from(i);
            let [got] = reference.jet::<1>(t, Approach::Above).d;
            let (_, dq, bound, moved) = noise.at(t);
            assert_eq!(dq, got, "{t}");
            assert!(moved > 0.0, "{t}");
            let c = reference.curve().jet_over::<f64, 1>(t, Approach::Above);
            let step = 4.0 * f64::EPSILON * max_abs(c.point - o);
            let at = |e: Vec3| {
                let [w] = reference
                    .jet_through::<f64, 1>(t, Approach::Above, |_| CurveJet {
                        point: c.point + e,
                        d: c.d,
                    })
                    .d;
                w.x
            };
            let here = at(Vec3::new(0.0, 0.0, 0.0));
            for e in [
                Vec3::new(step, 0.0, 0.0),
                Vec3::new(0.0, step, 0.0),
                Vec3::new(0.0, 0.0, step),
            ] {
                let off = (at(e) - here).abs().max((at(-e) - here).abs());
                assert!(off <= bound, "{t}: {off:e} against {bound:e}");
                worst = worst.max(off);
            }
            own = own.max(gamma(PCURVE_ROUNDINGS) * got.x.abs());
        }
        assert!(worst > 1e3 * own, "{worst:e} against {own:e}");
    }

    /// PF10296: a spline beside a ball's pole, as the circle above: the section of a ball of 10 and
    /// a post, 1e-5 from the pole, in a frame turned off the world's axes. Its point's rounding is
    /// read with `exact` alone, leaves the pcurve's bits, and holds what a move of the point by
    /// roundings of its size does to `u'`.
    #[test]
    fn a_spline_beside_a_pole_carries_the_charts_rounding() {
        use scx_curve::{Chart, ChartKind};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        let z = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
        let x = Vec3::new(3.0, 0.0, -1.0).normalized().unwrap().as_vec();
        let y = z.cross(x);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
        let chart = Chart::new(frame, Sense::Forward, ChartKind::Sphere).unwrap();
        // past the pole `10 z` at 1e-5, along `y`
        let points: Vec<[f64; 3]> = [-3e-3, -1e-3, 1e-3, 3e-3]
            .into_iter()
            .map(|s| (z * 10.0 + x * 1e-5 + y * s).to_array())
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let q = OnChart::new(curve, chart, over, [Point2::new(0.0, 0.0); 2]).unwrap();
        let read = |t: f64| q.point(t);
        let on = OnChart::new(q.curve().clone(), chart, over, [read(0.0), read(1.0)]).unwrap();
        assert_eq!(ChartNoise::of(&on, 0.0, 1.0, false).unwrap().point, 0.0);
        let noise = ChartNoise::of(&on, 0.0, 1.0, true).unwrap();
        let (mut worst, mut own) = (0.0_f64, 0.0_f64);
        for i in 0..=2000 {
            let t = 0.49 + 1e-5 * f64::from(i);
            let [got] = on.jet::<1>(t, Approach::Above).d;
            let (_, dq, bound, moved) = noise.at(t);
            assert_eq!(dq, got, "{t}");
            assert!(moved > 0.0, "{t}");
            let c = on.curve().jet_over::<f64, 1>(t, Approach::Above);
            let at = |e: Vec3| {
                let [w] = on
                    .jet_through::<f64, 1>(t, Approach::Above, |_| CurveJet {
                        point: c.point + e,
                        d: c.d,
                    })
                    .d;
                w.x
            };
            let (here, step) = (at(Vec3::ZERO), 4.0 * f64::EPSILON * 10.0);
            for e in [Vec3::X, Vec3::Y, Vec3::Z] {
                let off = (at(e * step) - here)
                    .abs()
                    .max((at(e * -step) - here).abs());
                assert!(off <= bound, "{t}: {off:e} against {bound:e}");
                worst = worst.max(off);
            }
            own = own.max(gamma(PCURVE_ROUNDINGS) * got.x.abs());
        }
        assert!(worst > 1e3 * own, "{worst:e} against {own:e}");
    }

    /// A line read at or past either end of a net is evaluated on the end span, and the
    /// polygon bound is read there: over the range just above the upper end it would read no
    /// span and bound nothing, as it did at a blend net's end (a box's rounded corner whose
    /// foot is rounded on, at 1e-12).
    #[test]
    fn a_line_at_a_nets_end_reads_its_end_span() {
        let points: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| (0..2).map(move |j| [5.0 + 1e-4 * f64::from(i), f64::from(j), 3.3]))
            .collect();
        let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(4, 2, points).unwrap();
        let surface = NurbsSurface::new(ku, kv, net, None).unwrap();
        let whole = polygon_rounding(&surface, ParamAxis::U, (0.0, 1.0));
        assert!(whole > 0.0);
        assert_eq!(
            polygon_rounding(&surface, ParamAxis::U, (1.0, 1.0_f64.next_up())),
            0.0
        );
        for u in [
            0.0_f64.next_down(),
            0.0,
            0.5,
            1.0_f64.next_down(),
            1.0,
            1.0_f64.next_up(),
        ] {
            for side in [Approach::Above, Approach::Below] {
                let span = read_span(&surface, ParamAxis::U, u, side);
                assert_eq!(polygon_rounding(&surface, ParamAxis::U, span), whole, "{u}");
            }
        }
    }

    /// PF3666: a line read from below on a knot is the span that ends there. A net with a
    /// sliver span `3e-8` wide below its knot at `0.5` (a fold shrunk 3e-8 short of it) reads,
    /// from below at `0.5`, the sliver's gap: its polygon bound is the sliver's, ten million
    /// times the next span's, which reading from above took.
    #[test]
    fn a_line_read_from_below_on_a_knot_reads_the_span_that_ends_there() {
        let lo = 0.5 - 3e-8;
        let points: Vec<[f64; 3]> = (0..5)
            .flat_map(|i| (0..2).map(move |j| [10.0 + 0.1 * f64::from(i), f64::from(j), 7.8]))
            .collect();
        let ku = KnotVector::new(2, vec![lo, lo, lo, 0.5, 0.5, 0.75, 0.75, 0.75]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 2, points).unwrap();
        let surface = NurbsSurface::new(ku, kv, net, None).unwrap();
        let below = polygon_rounding(
            &surface,
            ParamAxis::U,
            read_span(&surface, ParamAxis::U, 0.5, Approach::Below),
        );
        let above = polygon_rounding(
            &surface,
            ParamAxis::U,
            read_span(&surface, ParamAxis::U, 0.5, Approach::Above),
        );
        assert!(below >= 1e6 * above, "{below} against {above}");
        let sliver = polygon_rounding(&surface, ParamAxis::U, (lo, 0.5));
        assert_eq!(below, sliver);
    }

    /// A net of short spans far out (a blend's net traced at the floor): its `u` derivative
    /// is far below its control points over the knot gap, so the evaluation rounds at the
    /// terms' size, many times the plain model's (74 `MR2a` as built). The polygon bound
    /// covers what the evaluation misses by, and is the larger by the terms' ratio.
    #[test]
    fn a_net_of_short_spans_has_its_polygons_rounding() {
        let (a, d) = ([5.0, 7.071_067_811_865_476, 3.3], 1e-4);
        let mut points = Vec::new();
        for i in 0..4 {
            for j in 0..2 {
                let s = f64::from(i) / 3.0;
                points.push([a[0] + d * s, a[1] + f64::from(j), a[2]]);
            }
        }
        let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(4, 2, points).unwrap();
        let surface = NurbsSurface::new(ku, kv, net, None).unwrap();
        let bound = polygon_rounding(&surface, ParamAxis::U, (0.0, 1.0));
        let placed = 6.0 * f64::EPSILON * 8.0;
        let mut worst = 0.0_f64;
        for i in 1..200 {
            for k in 0..5 {
                let uv = [f64::from(i) / 200.0, f64::from(k) / 4.0];
                let jet = surface.jet::<1>(uv, [Approach::Above; 2]).unwrap();
                let su = jet.get(1, 0).unwrap();
                worst = worst
                    .max((su[0] - d).abs())
                    .max(su[1].abs())
                    .max(su[2].abs());
            }
        }
        let rounds = 3 * (3 + 1) + 4;
        assert!(worst <= bound + placed, "{worst} against {bound}");
        assert!(worst > gamma(rounds) * d, "{worst}");
        assert!(bound > 1000.0 * gamma(rounds) * d, "{bound}");
        // The `v` derivative's terms are of its own size: no gap shrinks it.
        let v = polygon_rounding(&surface, ParamAxis::V, (0.0, 1.0));
        assert!(v < 100.0 * gamma(32) * 8.0, "{v}");
    }

    /// A rational curve's bound is at least its polynomial one, and a window past its domain
    /// is held to the end spans.
    #[test]
    fn the_bound_covers_weights_and_ends() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0]];
        let plain = NurbsCurve::new(knots.clone(), points.clone(), None).unwrap();
        let rational = NurbsCurve::new(knots, points, Some(vec![1.0, 0.5, 2.0, 1.0])).unwrap();
        let b = derivative_rounding(&plain, 0.0, 1.0);
        assert!(b > 0.0 && b.is_finite());
        assert!(derivative_rounding(&rational, 0.0, 1.0) >= b);
        assert_eq!(derivative_rounding(&plain, -1.0, 2.0), b);
        assert!(derivative_rounding(&plain, 0.0, 0.25) <= b);
    }

    /// #2385. A short tangent to the torus leaves a real gap. Its own chart can enclose it
    /// in one span. The world edge and the locally moved spline no longer compare equal.
    #[test]
    fn narrowing_a_moved_torus_trim_charges_one_span() {
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::new(5.0, 0.0, 8.0), Vec3::Z, Vec3::X).unwrap();
        let torus = Surface::Torus(
            scx_surface::Torus::new(frame, mm(12.0), mm(2.0), Sense::Forward).unwrap(),
        );
        let chart = torus.chart().unwrap();
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[19.0, 0.0, 8.0], [19.0, 0.001, 8.0]];
        let edge = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let ends = [0.0, 1.0].map(|t| chart.inverse(edge.point(t)));
        let on = OnChart::new(edge.clone(), chart, interval, ends).unwrap();
        let curve = Curve2::OnChart(on.into());
        let local = local_trim(&curve).unwrap();
        let original = UseGeom::Pcurve { curve, interval };
        let strip = Strip {
            edge: &edge,
            tol: 6.4e-5,
            proved: true,
            start: edge.point(0.0),
            end: edge.point(1.0),
            terms: closure::EdgeTerms::of(&edge),
        };
        let stop = scx_num::budget::Stop::new();
        let piece = Piece {
            path: Path::Curve {
                curve: &local,
                sign: -1.0,
                original: Some(&original),
            },
            lo: 0.0,
            hi: 1.0,
            strip: Some(strip),
        };
        let narrow = |meter: &mut Meter<'_>| {
            strip_error(
                &torus,
                (&piece, &[0.0, 1.0]),
                &strip,
                4e-8,
                Some(1e-17),
                meter,
            )
        };
        let mut budget = Budget::new(1);
        let mut meter = Meter::new(&mut budget, &stop);
        narrow(&mut meter).unwrap();
        assert_eq!(meter.used(), 1);
        assert!(matches!(narrow(&mut meter), Err(Fail::Exhausted(1))));

        let proof = piece.for_gap();
        assert_eq!(proof.sign(), -1.0);
        let mut budget = Budget::unlimited();
        let mut meter = Meter::new(&mut budget, &stop);
        let gap = proved_gap(
            &torus,
            &proof,
            &edge,
            Aim::Width(1e-6),
            spared_work(&piece, &edge),
            &mut meter,
        )
        .unwrap()
        .unwrap();
        // At t = 1 the outer radius has grown by sqrt(14² + 0.001²) - 14.
        let actual = 1e-6 / ((196.0_f64 + 1e-6).sqrt() + 14.0);
        assert!(
            gap.ended && actual <= gap.most && gap.most <= 1e-6,
            "{gap:?}"
        );
        stop.set();
        assert!(matches!(narrow(&mut meter), Err(Fail::Cancelled)));
    }

    /// Review 1384P. A trim of one span on a spline of 100,000: the search reads the whole spline
    /// before it bounds the span, so that reading is charged first, on what the caller has left,
    /// also where the edge turns out to be another spline at its last pole.
    #[test]
    fn a_short_trim_on_a_long_spline_is_charged_for_reading_it() {
        const SPANS: usize = 100_000;
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::new(5.0, 0.0, 8.0), Vec3::Z, Vec3::X).unwrap();
        let torus = Surface::Torus(
            scx_surface::Torus::new(frame, mm(12.0), mm(2.0), Sense::Forward).unwrap(),
        );
        let chart = torus.chart().unwrap();
        // the tangent of the test above, run on past the first of its spans
        let tangent = |last: f64| {
            let mut knots = vec![0.0];
            knots.extend((0..=SPANS).map(|i| i as f64));
            knots.push(SPANS as f64);
            let mut points: Vec<[f64; 3]> =
                (0..=SPANS).map(|i| [19.0, 0.001 * i as f64, 8.0]).collect();
            points[SPANS][0] += last;
            let knots = KnotVector::new(1, knots).unwrap();
            Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
        };
        let (edge, late) = (tangent(0.0), tangent(1.0));
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let ends = [0.0, 1.0].map(|t| chart.inverse(edge.point(t)));
        let on = OnChart::new(edge.clone(), chart, interval, ends).unwrap();
        let curve = Curve2::OnChart(on.into());
        let local = local_trim(&curve).unwrap();
        let original = UseGeom::Pcurve { curve, interval };
        let piece = Piece {
            path: Path::Curve {
                curve: &local,
                sign: 1.0,
                original: Some(&original),
            },
            lo: 0.0,
            hi: 1.0,
            strip: None,
        };
        // the area the strip may be off by, on a budget of `grant` points, and the points charged
        let read = |edge: &Curve, asked: f64, grant: u64, stop: &scx_num::budget::Stop| {
            let strip = Strip {
                edge,
                tol: 6.4e-5,
                proved: true,
                start: edge.point(0.0),
                end: edge.point(1.0),
                terms: closure::EdgeTerms::of(edge),
            };
            let mut budget = Budget::new(grant);
            let mut meter = Meter::new(&mut budget, stop);
            let over = (&piece, &[0.0, 1.0][..]);
            let found = strip_error(&torus, over, &strip, 4e-8, Some(asked), &mut meter);
            (found.map(|e| e.off), meter.used())
        };
        let narrow =
            |edge: &Curve, grant: u64, stop: &scx_num::budget::Stop| read(edge, 1e-17, grant, stop);
        let on = scx_num::budget::Stop::new();
        let reading = (SPANS as u64 + 1) / POLES_A_POINT;
        assert_eq!(reading, 781);
        // the recorded width does where little is asked; else the gap is searched for, and what
        // is stated goes with the square of a width sixty times less
        let (recorded, used) = read(&edge, 1.0, 0, &on);
        assert_eq!(used, 0);
        let (found, used) = narrow(&edge, reading + 1, &on);
        assert_eq!(used, reading + 1);
        assert!(found.unwrap() < 1e-2 * recorded.unwrap());
        for edge in [&edge, &late] {
            for grant in [0, 1, reading - 1] {
                let short = narrow(edge, grant, &on);
                assert_eq!(short, (Err(Fail::Exhausted(grant)), reading));
            }
            // the reading fits, and nothing is left to bound the span with
            assert_eq!(narrow(edge, reading, &on).0, Err(Fail::Exhausted(reading)));
        }
        let stopped = scx_num::budget::Stop::new();
        stopped.set();
        for edge in [&edge, &late] {
            let grant = 2 * reading;
            assert_eq!(narrow(edge, grant, &stopped), (Err(Fail::Cancelled), 0));
        }
    }

    /// Trimming either end, even by one representable step, keeps the integration curve.
    #[test]
    fn a_different_gap_interval_keeps_the_local_trim() {
        let curve = charted_quarter([0.0, -4096.0, 0.0], 0.0);
        let local = local_trim(&curve).unwrap();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let original = UseGeom::Pcurve { curve, interval };
        for (lo, hi) in [(0.0_f64.next_up(), 1.0), (0.0, 1.0_f64.next_down())] {
            let piece = Piece {
                path: Path::Curve {
                    curve: &local,
                    sign: 1.0,
                    original: Some(&original),
                },
                lo,
                hi,
                strip: None,
            };
            let Path::Curve { curve, .. } = piece.for_gap().path else {
                panic!("a charted trim");
            };
            assert_eq!(curve, &local);
        }
    }

    /// Row PF7143: a net fitted to an offset under Sample stands off it by an estimate, so a gap
    /// found through the net is no bound and none is given; the same offset proved gives one.
    #[test]
    fn a_gap_on_an_estimated_net_is_not_called_proved() {
        let ends = |d: usize| {
            let knots = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
            KnotVector::new(d, knots).unwrap()
        };
        let points = [[-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]]
            .iter()
            .flat_map(|&[x, y]| [0.0, 5.0].map(|z| [x, y, z]))
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let base = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ends(2), ends(1), net, None).unwrap(),
        ));
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let side = NurbsCurve::<2>::new(ends(1), vec![[0.5, 0.0], [0.5, 1.0]], None).unwrap();
        let side = Curve2::Nurbs(side.into());
        let stop = scx_num::budget::Stop::new();
        let bounded = [Proofs::Prove, Proofs::Sample].map(|proofs| {
            let off = scx_surface::Offset::regular_on(
                base.clone(),
                Length::from_mm(2.0),
                whole,
                (whole, &scx_surface::WholeBox),
                (1e-5, proofs),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let on = scx_surface::Procedural::new(off).unwrap();
            let on = Surface::Procedural(Arc::new(on));
            let [a, b] = [0.0, 1.0].map(|v| on.point(Point2::new(0.5, v)));
            let ends_3d = vec![[a.x, a.y, a.z], [b.x, b.y, b.z]];
            let edge = NurbsCurve::<3>::new(ends(1), ends_3d, None).unwrap();
            let edge = Curve::Nurbs(edge.into());
            let piece = Piece {
                path: Path::Curve {
                    original: None,
                    curve: &side,
                    sign: 1.0,
                },
                lo: 0.0,
                hi: 1.0,
                strip: None,
            };
            let mut budget = Budget::unlimited();
            let mut meter = Meter::new(&mut budget, &stop);
            proved_gap(
                &on,
                &piece,
                &edge,
                Aim::Width(1e-6),
                spared_work(&piece, &edge),
                &mut meter,
            )
            .unwrap()
        });
        assert!(bounded[0].is_some_and(|gap| gap.most < 1e-4), "{bounded:?}");
        assert!(bounded[1].is_none(), "{bounded:?}");
    }

    /// Row PF7143: a whole circle that runs by a ball's pole, exact on the chart, its record not proved.
    /// The search for the gap runs out wider than the record there, as it does on a ball's circle of
    /// `groove_tip_in_sphere` `chamfer_runs_round` (4.3e-4 where 1e-8 is recorded, 3 mm2 stated of
    /// 1322): the record stays, and is still not called proved.
    #[test]
    fn a_search_that_runs_out_past_the_record_does_not_take_its_place() {
        use scx_curve::{Chart, ChartKind};
        let (r, lean, open) = (10.0, 0.5_f64, 0.499_f64);
        let mm = Length::from_mm;
        let ball = Surface::Sphere(Sphere::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let (s, c) = (fmath::sin(lean), fmath::cos(lean));
        let axis = Vec3::new(s, 0.0, c);
        let mid = Point3::new(0.0, 0.0, 0.0) + axis * (r * fmath::cos(open));
        let frame = Frame::new(mid, axis, Vec3::new(c, 0.0, -s)).unwrap();
        let round = mm(r * fmath::sin(open));
        let edge = Curve::Circle(Circle::new(frame, round, Sense::Forward).unwrap());
        let turn = 2.0 * std::f64::consts::PI;
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Sphere).unwrap();
        let over = Extent1d::new(0.0, turn).unwrap();
        let on = OnChart::new(edge.clone(), chart, over, [Point2::new(0.0, 0.0); 2]).unwrap();
        let on = Curve2::OnChart(on.into());
        let piece = Piece {
            path: Path::Curve {
                original: None,
                curve: &on,
                sign: 1.0,
            },
            lo: 0.0,
            hi: turn,
            strip: None,
        };
        let tol = 1e-8;
        let strip = Strip {
            edge: &edge,
            tol,
            proved: false,
            start: edge.point(0.0),
            end: edge.point(turn),
            terms: closure::EdgeTerms::of(&edge),
        };
        let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
        let mut meter = Meter::new(&mut budget, &stop);
        let gap = proved_gap(
            &ball,
            &piece,
            &edge,
            Aim::Width(1e-10),
            spared_work(&piece, &edge),
            &mut meter,
        )
        .unwrap();
        assert!(
            gap.is_some_and(|gap| !gap.ended && gap.least <= tol && gap.most > tol),
            "{gap:?}: no such case"
        );
        let ends = [0.0, turn];
        let asked = Some(1e-12);
        let e = strip_error(&ball, (&piece, &ends), &strip, 1e-15, asked, &mut meter).unwrap();
        assert!(e.wide <= tol, "{:e}", e.wide);
        assert!(!e.proved);
        assert!(e.off < 1e-4, "{:e}", e.off);
    }

    /// Row PF7143 (t2 1268W): a strip's last part ends where the strip does, however few there are.
    #[test]
    fn a_strip_s_parts_end_where_it_does() {
        let hi = fmath::powi(2.0, -54);
        assert_eq!(-1.0 + (hi - -1.0), 0.0);
        for n in [1, 2, 4] {
            assert_eq!(part_end((-1.0, hi), n, n), hi);
            assert_eq!(part_end((-1.0, hi), 0, n), -1.0);
        }
    }

    /// A missed run is named before a retry, whichever face or attempt it comes from.
    #[test]
    fn a_missed_run_is_named_before_a_retry() {
        let (run, retry) = (Some(Owed::MissedRun), Some(Owed::ScxRetry));
        assert_eq!(
            [debt(run, retry), debt(retry, run), debt(None, run)],
            [run; 3]
        );
        assert_eq!([debt(retry, None), debt(None, retry)], [retry; 2]);
        assert_eq!(debt(None, None), None);
    }

    /// Row PF7143 (t2 1260K): a retry's debt is beside the area's, not in its place.
    #[test]
    fn a_retry_keeps_the_areas_own_debt() {
        let once = FaceIntegral {
            reference: Point3::ORIGIN,
            value: [0.0; MAX_COMPONENTS],
            error: [0.0; MAX_COMPONENTS],
            edges: 0.0,
            gaps_proved: true,
            strips: 0.0,
            area_owed: Some(Owed::StripArea),
            owed: None,
        };
        let again = retried(once);
        assert_eq!(again.owed, Some(Owed::ScxRetry));
        assert_eq!(again.area_owed, Some(Owed::StripArea));
    }

    /// Row PF7143 (t2 1260K): a sheet flat for `0.8 b` past its trim and then turned back over by more than
    /// a right angle, up to the edge `0.6 b` above the trim. The strip read along the trim's normal gives
    /// nothing, the sheet up to the edge `1.8 b` a unit of length, twice what the whole of the gap
    /// charges: whatever is asked, the figure is called no bound. With the trim past the fold, on
    /// the slope, it is one.
    #[test]
    fn a_strip_the_surface_folds_in_has_no_area_bound() {
        use scx_curve::Line;
        use scx_curve::Line2;
        let (b, long) = (8e-6, 100.0);
        let rows = [
            [-1.0, 0.0],
            [0.8 * b, 0.0],
            [0.0, 0.6 * b],
            [-0.8, 0.6 * b + 0.6],
        ];
        let points = [0.0, long]
            .iter()
            .flat_map(|&x| rows.map(|[y, z]| [x, y, z]))
            .collect();
        let v = vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
        let sheet = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, v).unwrap(),
            Net::new(2, 4, points).unwrap(),
            None,
        )
        .unwrap();
        let sheet = Surface::Nurbs(Arc::new(sheet));
        let line = |z: f64| Line::new(Point3::new(0.0, 0.0, z), Vec3::new(long, 0.0, 0.0));
        let edge = Curve::Line(line(0.6 * b).unwrap());
        let read = |v: f64, tol: f64, asked: f64| {
            let on = Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap();
            let on = Curve2::Line(on);
            let piece = Piece {
                path: Path::Curve {
                    original: None,
                    curve: &on,
                    sign: 1.0,
                },
                lo: 0.0,
                hi: 1.0,
                strip: None,
            };
            let strip = Strip {
                edge: &edge,
                tol,
                proved: true,
                start: edge.point(0.0),
                end: edge.point(1.0),
                terms: closure::EdgeTerms::of(&edge),
            };
            let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let ends = [0.0, 1.0];
            strip_error(
                &sheet,
                (&piece, &ends),
                &strip,
                0.0,
                Some(asked),
                &mut meter,
            )
            .unwrap()
        };
        let flat = 1.0 / (1.0 + 0.8 * b);
        for asked in [1.0, 1e-3, 1e-9] {
            let e = read(flat, 0.625 * b, asked);
            assert!(!e.covered && e.proved, "{asked:e}: {:e}", e.off);
            assert!(e.off < 1.8 * b * long, "{asked:e}: no such case");
            let e = read(1.99, 0.1 * b, asked);
            assert!(e.covered, "{asked:e}: {:e}", e.off);
        }
    }

    /// Row PF7143 (t2 1230K): the equator of a ball and a circle `w / sqrt 2` above it and as much
    /// farther out. The band of the ball up to the circle's feet is `r^2 sin(latitude)` of the turn,
    /// and the strip read along the equator's normal is not: the error stated holds the difference,
    /// whatever of the gap the samples saw.
    #[test]
    fn a_gap_the_samples_miss_is_in_the_area_error() {
        let (r, turn) = (5.0, 1.0);
        let mm = Length::from_mm;
        let ball = Sphere::new(Frame::WORLD, mm(r), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        // the equator by its angle, as the circle runs
        let (turns, along) = (Arcs::turn(1.0), AngleAxis::U);
        let on = AngleLine2::new(turns, along, 0.0, Sense::Forward, 0.5, 0.0).unwrap();
        let on = Curve2::AngleLine(on);
        for w in [1e-2, 1e-4] {
            let s = w * std::f64::consts::FRAC_1_SQRT_2;
            let up = Frame::new(Point3::new(0.0, 0.0, s), Vec3::Z, Vec3::X).unwrap();
            let edge = Curve::Circle(Circle::new(up, mm(r + s), Sense::Forward).unwrap());
            let gap = (edge.point(0.4) - ball.point(on.point(0.4))).length();
            assert!((gap - w).abs() < 1e-9, "{gap:e}");
            let piece = Piece {
                path: Path::Curve {
                    original: None,
                    curve: &on,
                    sign: 1.0,
                },
                lo: 0.0,
                hi: turn,
                strip: None,
            };
            let band = r * r * turn * s / fmath::hypot(r + s, s);
            let missed = (s * turn * (r + 0.5 * s) - band).abs();
            assert!(missed > 0.7 * w * w * turn);
            let asked = 1e-3 * missed;
            // (what is recorded, whether as proved, what was seen), and what that is worth
            for (tol, proved, found, sound) in [
                (w, true, 0.0, true),
                (w, true, 0.1 * w, true),
                (100.0 * w, true, 0.0, true),
                (w, false, 0.0, true),
                (0.01 * w, true, w, true),
                (0.01 * w, false, w, true),
            ] {
                let what = format!("{w:e}: recorded {tol:e}, seen {found:e}");
                let strip = Strip {
                    edge: &edge,
                    tol,
                    proved,
                    start: edge.point(0.0),
                    end: edge.point(turn),
                    terms: closure::EdgeTerms::of(&edge),
                };
                let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
                let mut meter = Meter::new(&mut budget, &stop);
                let ends = [0.0, turn];
                let e = strip_error(
                    &ball,
                    (&piece, &ends),
                    &strip,
                    found,
                    Some(asked),
                    &mut meter,
                )
                .unwrap();
                assert!(e.off >= missed, "{what}: {:e} of {missed:e}", e.off);
                assert!(e.wide >= w * (1.0 - 1e-9), "{what}: {:e}", e.wide);
                assert!(e.length >= turn * (r + s), "{what}: {}", e.length);
                assert_eq!(e.proved, sound, "{what}");
                assert!(e.covered, "{what}");
                // and no more than a few times what a record of the gap itself gives
                assert!(e.off <= 40.0 * missed, "{what}: {:e} of {missed:e}", e.off);
            }
        }
    }

    /// A trim near zero that reads a copy of a net far out, over a wall one float of the net's own
    /// wide: no place is read inside the wall, however many floats there are on the trim's copy. The
    /// whole wall counts for a trim across it, and the trim's share for one along it.
    #[test]
    fn a_wall_one_float_wide_on_a_far_net_counts_whole_for_a_trim_near_zero() {
        let trim = |a: [f64; 2], b: [f64; 2]| {
            let (a, b) = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
            Trim::of(&Piece {
                path: Path::Segment { a, d: b - a },
                lo: 0.0,
                hi: 1.0,
                strip: None,
            })
        };
        for base in [8_589_934_592.0_f64, -8_589_934_593.0] {
            let (a, b) = (base + 0.625, (base + 0.625).next_up());
            let wide = b - a;
            assert_eq!(wide, 1.0 / 524_288.0);
            let own = a.abs().max(b.abs()) * f64::EPSILON;
            let across = trim([0.3125, 0.0], [0.875, 0.0]);
            assert_eq!(across.across(0.625, wide, own), 1.0, "{base}");
            assert!(across.across(0.625, wide, 0.0) < 1e-6);
            assert_eq!(across.across(0.25, wide, own), 0.0);
            let along = trim([0.25, 0.3125], [0.75, 0.3125]);
            assert_eq!(along.along(0.625, wide, own, (0.0, 1.0)), 0.5, "{base}");
            assert!(along.along(0.625, wide, 0.0, (0.0, 1.0)) < 1e-6);
        }
    }

    /// The paths that the look for short spans reads have no strip, though every edge has a record
    /// and the integral's own have one each: no point of an edge's curve is read for them. They are
    /// the same paths else.
    #[test]
    fn the_paths_alone_read_no_edge_curve() {
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use scx_testkit::bodies::{Kind, generate};
        let doc = scx_brep::Document::default();
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let b = generate(Kind::Block, 0, 1).unwrap().draft;
        let b = b.finish(&doc).map_err(|u| u.cause).unwrap().0;
        for e in b.edges() {
            d.edge_mut(e.id()).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(1e-6)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        for face in b.faces() {
            let all = pieces(face, (None, None)).unwrap();
            assert!(all.pieces.len() == 4 && all.pieces.iter().all(|p| p.strip.is_some()));
            let mut paid = 0;
            let mut pay = |work: u64| {
                paid += work;
                Ok(())
            };
            let mut toll = Toll::new(&mut pay);
            let alone = paths(face, (None, None), &mut toll).unwrap();
            toll.settle().unwrap();
            assert_eq!(paid, walked(4 + 2 * 4));
            assert_eq!(alone.len(), 4);
            for (p, q) in all.pieces.iter().zip(&alone) {
                assert!(q.strip.is_none());
                assert_eq!((p.start(), p.end()), (q.start(), q.end()));
            }
        }
    }

    /// A winding is refused after what was looked at is paid: a stop there is told in its place. An
    /// error of the payment itself goes out with no other asked.
    #[test]
    fn a_winding_is_refused_once_its_look_is_paid() {
        use scx_testkit::bodies::{Kind, generate};
        let face = generate(Kind::Block, 0, 1)
            .unwrap()
            .draft
            .finish(&scx_brep::Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
            .faces()
            .next()
            .unwrap()
            .id();
        let after = |refused: MassError, halt: bool| {
            let mut paid = Vec::new();
            let mut pay = |work: u64| {
                paid.push(work);
                if halt {
                    return Err(MassError::Cancelled);
                }
                Ok(())
            };
            let mut toll = Toll::new(&mut pay);
            toll.add(100).unwrap();
            let done = refused_once_paid::<(), _>(Err(refused), &mut toll).unwrap_err();
            (done, paid)
        };
        for winding in [
            MassUnsupported::VWrap { face },
            MassUnsupported::NetWinding { face },
        ] {
            let (done, paid) = after(MassError::Unsupported(winding), false);
            assert!(matches!(done, MassError::Unsupported(w) if w == winding));
            assert_eq!(paid, [walked(100)]);
            let (done, paid) = after(MassError::Unsupported(winding), true);
            assert!(matches!(done, MassError::Cancelled) && paid.len() == 1);
        }
        let (done, paid) = after(MassError::Cancelled, false);
        assert!(matches!(done, MassError::Cancelled) && paid.is_empty());
    }
}
