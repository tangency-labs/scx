// Written for solidcorex. Apache-2.0.
//! The layout of a plate laid over members meeting at a joint, in the plate's plane with the
//! joint at the origin (PF5076, research 107 slice S10; SolidCraft's `cad_geom::plate_layout`):
//! its outline round the members' ends, the stretches of its edge on the members, the members'
//! side edges under it, where hole centres may go, and the parts of it on a member.
//!
//! A member's body is a [`Strip`]: a band about a line, from its start out, or running both ways.
//! A finished outline is a [`Plate`], a checked [`Region`] of one loop of lines and arcs, so
//! every question asked of it is asked of a simple, closed, counter-clockwise boundary. Strips,
//! arms and rules are checked where they are given; nothing here answers for a number that is
//! not finite.
//!
//! | SolidCraft (`cad_geom::plate_layout`) | here |
//! |---|---|
//! | `Strip`, `strip_point`, `strip_distance`, `strip_lines` | [`Strip`], its direction a [`UnitVec2`] |
//! | `Arm`, `CornerCut`, `OutlineShape`, `OutlineLimits` | the same; no cut is `None`, not a cut-back of 0 |
//! | `plate_outline`, `cut_corners`, `arc_circle`, `circle_fit`, `onto_circle` | [`plate_outline`] |
//! | `clip_half_plane`, `strip_contact`, `packer_pieces` | [`Plate::contact`], [`Plate::packers`]; two parts are two regions, not one loop |
//! | `boundary_runs`, `overhang_pieces` | [`Plate::runs`], [`Plate::overhangs`] |
//! | `hole_point_valid`, `hole_runs` | [`Plate::hole_fits`], [`Plate::hole_runs`] |
//! | `seg_length`, `seg_piece`, `seg_distance`, `line_crossings` | [`Segment::length`], [`Segment::part`], [`Segment::distance_to`], [`carrier_crossings`] |
//! | `circle_loops` | [`Segment::circle`], a hole of the plate's [`Region`] |
//!
//! The lines the members come from are in [`crate::joint_lines`].
//!
//! The circle of arc edges is Kåsa's: I. Kåsa, "A circle fitting procedure and its error
//! analysis", IEEE Trans. Instrum. Meas. 25(1), 1976.

use core::f64::consts::{PI, TAU};

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::{
    PlanarError, Region, Segment, SegmentKind, carrier_crossings, loop_signed_area, loop_winding,
};

use crate::gusset::MAX_SIZE;

/// How far (mm) a hole centre may fall short of a distance asked of it: the rounding of a place
/// laid out exactly at that distance (the pin's `EPS`).
pub const HOLE_SLACK: f64 = 1e-9;
/// How far past a whole turn the corners round the circle of arc edges may add up to: their
/// angles' rounding (the pin's).
const TURN_SLACK: f64 = 1e-9;
/// The least determinant of the circle fit's equations over the scale of their terms: under it
/// the corners are on one line (the pin's).
const FIT_SINGULAR: f64 = 1e-12;

/// Two lines are parallel when their directions' cross product is under this (the pin's).
pub(crate) const PARALLEL: f64 = 1e-9;

/// A number a layout is given.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Number {
    /// [`Strip`]'s offset from the origin.
    Side,
    /// [`Strip`]'s width.
    Width,
    /// [`Strip`]'s start.
    Start,
    /// [`Arm::reach`].
    Reach,
    /// [`OutlineShape::setback`].
    Setback,
    /// [`CornerCut::cutback`].
    Cutback,
    /// [`CornerCut::max_angle`].
    CutAngle,
    /// [`CornerCut::share`].
    CutShare,
    /// [`OutlineLimits::max_reach`].
    MaxReach,
    /// [`OutlineLimits::arc_tolerance`].
    ArcTolerance,
    /// [`OutlineLimits::open`].
    OpenGap,
    /// [`OutlineLimits::min_gap`].
    LeastGap,
    /// The distance [`Plate::overhangs`] keeps from the plate's edge.
    OverhangClear,
    /// [`HoleRoom::edge`].
    HoleEdge,
    /// [`HoleRoom::clear`].
    HoleClear,
    /// [`HoleLine::across`].
    Across,
    /// [`HoleLine::from`], or where a member's body begins, given to [`Plate::packers`].
    From,
    /// [`HoleLine::step`].
    Step,
    /// Where a member's body ends, given to [`Plate::packers`].
    To,
}

impl Number {
    /// Its name in a message.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Side => "side",
            Self::Width => "width",
            Self::Start => "start",
            Self::Reach => "reach",
            Self::Setback => "set-back",
            Self::Cutback => "cut-back",
            Self::CutAngle => "widest cut angle",
            Self::CutShare => "cut share",
            Self::MaxReach => "largest reach",
            Self::ArcTolerance => "arc tolerance",
            Self::OpenGap => "open gap",
            Self::LeastGap => "least gap",
            Self::OverhangClear => "overhang clearance",
            Self::HoleEdge => "hole edge distance",
            Self::HoleClear => "hole clearance",
            Self::Across => "hole line offset",
            Self::From => "start along the member",
            Self::Step => "hole line step",
            Self::To => "body's end",
        }
    }
}

/// Why a plate was not laid out.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PlateError {
    /// A number is not finite, past [`MAX_SIZE`], or outside what it may be.
    Number {
        /// Which.
        which: Number,
        /// Its value.
        value: f64,
    },
    /// Fewer than two member ends: they have no gap to cover.
    TooFewEnds {
        /// How many there are.
        ends: usize,
    },
    /// Two member ends point within [`OutlineLimits::min_gap`] of each other.
    TooClose {
        /// The arms they are ends of.
        arms: [usize; 2],
    },
    /// The gaps on both sides of a member end are open, as for two members in line: the plate
    /// would lie on neither side of it.
    OpenBothSides {
        /// The arm it is an end of.
        arm: usize,
    },
    /// What the members and the set-back leave bounds no area.
    NoPlate,
    /// The set-back cuts the plate into this many parts.
    Split {
        /// How many.
        parts: usize,
    },
    /// The outline is no region: it crosses or touches itself, or an edge is within the
    /// resolution of a point.
    Outline(PlanarError),
    /// A plate is one loop, and the region has holes.
    Holes,
    /// The region's segment is not a line, an arc or a circle.
    Curve {
        /// Its index in the outer loop.
        segment: usize,
    },
    /// The work ran out of its budget.
    Exhausted(Exhausted),
    /// The work was stopped.
    Stopped,
}

impl PlateError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Number { .. }
            | Self::TooFewEnds { .. }
            | Self::TooClose { .. }
            | Self::OpenBothSides { .. }
            | Self::NoPlate
            | Self::Split { .. }
            | Self::Holes
            | Self::Curve { .. } => ErrorKind::Refused,
            Self::Outline(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => Stopped.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Number { .. } => "plate_number",
            Self::TooFewEnds { .. } => "plate_too_few_ends",
            Self::TooClose { .. } => "plate_ends_too_close",
            Self::OpenBothSides { .. } => "plate_end_open_both_sides",
            Self::NoPlate => "plate_no_area",
            Self::Split { .. } => "plate_split",
            Self::Outline(_) => "plate_outline",
            Self::Holes => "plate_holes",
            Self::Curve { .. } => "plate_curve",
            Self::Exhausted(_) => "plate_exhausted",
            Self::Stopped => "plate_stopped",
        }
    }
}

impl core::fmt::Display for PlateError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Number { which, value } => {
                write!(f, "the {} {value} is out of range", which.name())
            }
            Self::TooFewEnds { ends } => write!(f, "{ends} member ends make no plate"),
            Self::TooClose { arms: [a, b] } => {
                write!(f, "ends of members {a} and {b} point the same way")
            }
            Self::OpenBothSides { arm } => {
                write!(f, "the plate covers neither side of an end of member {arm}")
            }
            Self::NoPlate => f.write_str("the members leave no plate"),
            Self::Split { parts } => write!(f, "the set-back leaves the plate in {parts} parts"),
            Self::Outline(e) => write!(f, "the plate's outline is no region: {e}"),
            Self::Holes => f.write_str("a plate's region has no holes"),
            Self::Curve { segment } => {
                write!(f, "segment {segment} of the plate is not a line or an arc")
            }
            Self::Exhausted(e) => write!(f, "laying out the plate: {e}"),
            Self::Stopped => write!(f, "laying out the plate: {Stopped}"),
        }
    }
}

impl core::error::Error for PlateError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Outline(e) => Some(e),
            Self::Exhausted(e) => Some(e),
            _ => None,
        }
    }
}

impl From<PlanarError> for PlateError {
    fn from(e: PlanarError) -> Self {
        Self::Outline(e)
    }
}

impl From<Exhausted> for PlateError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for PlateError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// `value`, if it is at most [`MAX_SIZE`] in size and `ok` holds. A NaN is in no range.
fn number(which: Number, value: f64, ok: bool) -> Result<f64, PlateError> {
    if value.abs() <= MAX_SIZE && ok {
        Ok(value)
    } else {
        Err(PlateError::Number { which, value })
    }
}

/// A member's body in the plate's plane: the band of a width about a line, beginning at a start
/// along it or running both ways.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Strip {
    dir: UnitVec2,
    side: f64,
    width: f64,
    start: Option<f64>,
}

/// One edge of a strip, or of what is kept of a plate: a point on its line, and the way out.
#[derive(Debug, Clone, Copy)]
struct Edge {
    at: Point2,
    out: UnitVec2,
}

impl Edge {
    fn line(&self) -> Segment {
        Segment::line(self.at, self.at + self.out.perp().as_vec())
    }

    /// How far out of it `p` is.
    fn past(&self, p: Point2) -> f64 {
        (p - self.at).dot(self.out.as_vec())
    }
}

impl Strip {
    /// The band of `width` along `dir` (away from the joint), its middle `side` from the origin
    /// along `dir`'s left normal, beginning `start` along `dir` (`None`: running both ways).
    ///
    /// # Errors
    ///
    /// [`PlateError::Number`] for a number not finite or past [`MAX_SIZE`], or a width not
    /// above 0.
    pub fn new(
        dir: UnitVec2,
        side: f64,
        width: f64,
        start: Option<f64>,
    ) -> Result<Self, PlateError> {
        Ok(Self {
            dir,
            side: number(Number::Side, side, true)?,
            width: number(Number::Width, width, width > 0.0)?,
            start: start.map(|s| number(Number::Start, s, true)).transpose()?,
        })
    }

    /// The direction away from the joint.
    #[must_use]
    pub const fn dir(&self) -> UnitVec2 {
        self.dir
    }

    /// How far its middle is from the origin, along the direction's left normal.
    #[must_use]
    pub const fn side(&self) -> f64 {
        self.side
    }

    /// Its width.
    #[must_use]
    pub const fn width(&self) -> f64 {
        self.width
    }

    /// Where it begins along its direction; `None` when it runs both ways.
    #[must_use]
    pub const fn start(&self) -> Option<f64> {
        self.start
    }

    /// The point `along` its direction from the origin and `across` its middle line, to its left.
    #[must_use]
    pub fn point(&self, along: f64, across: f64) -> Point2 {
        at(self.dir, along, self.side + across)
    }

    /// How far `p` is from it: 0 on it.
    #[must_use]
    pub fn distance(&self, p: Point2) -> f64 {
        let v = p.to_vec();
        let across = v.dot(self.dir.perp().as_vec()) - self.side;
        let before = self
            .start
            .map_or(0.0, |s| (s - v.dot(self.dir.as_vec())).max(0.0));
        fmath::hypot(before, (across.abs() - 0.5 * self.width).max(0.0))
    }

    /// Its two sides, from right to left across it.
    fn sides(&self) -> [f64; 2] {
        let half = 0.5 * self.width;
        [self.side - half, self.side + half]
    }

    /// Its side edges, left first, then its start.
    fn edges(&self) -> Vec<Edge> {
        let left = self.dir.perp();
        let [lo, hi] = self.sides();
        let mut edges = vec![
            Edge {
                at: at(self.dir, 0.0, hi),
                out: left,
            },
            Edge {
                at: at(self.dir, 0.0, lo),
                out: -left,
            },
        ];
        edges.extend(self.start.map(|s| Edge {
            at: at(self.dir, s, 0.0),
            out: -self.dir,
        }));
        edges
    }
}

/// The point `along` `dir` from the origin and `left` along its left normal.
fn at(dir: UnitVec2, along: f64, left: f64) -> Point2 {
    (dir.as_vec() * along + dir.perp().as_vec() * left).to_point()
}

/// A member the outline goes round: its body and how far the plate reaches along it (both ways,
/// for a strip that runs both ways).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Arm {
    /// The member's body.
    pub strip: Strip,
    /// How far from the joint the plate's corner is, along the strip.
    pub reach: f64,
}

/// How the corners of an outline are cut back.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CornerCut {
    /// Each cut runs between the points `cutback / cos(angle / 2)` along the outline either
    /// side of a corner of that interior angle.
    pub cutback: f64,
    /// The widest interior angle (radians, under a half turn) that is cut.
    pub max_angle: f64,
    /// The most of the outline between two cut corners that each of their cuts takes: under a
    /// half, so cuts never meet.
    pub share: f64,
}

/// How an outline is drawn.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutlineShape {
    /// Whether covered gaps follow one circle through the corners, instead of straight edges.
    pub arc: bool,
    /// How far the outside edges stand inside the members' own.
    pub setback: f64,
    /// The corner cut, if any.
    pub cut: Option<CornerCut>,
}

/// The limits an outline is drawn within.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutlineLimits {
    /// How far from the joint a corner may be: the outside edges of an open gap that meet
    /// farther than this and the widest strip's width run straight from corner to corner.
    pub max_reach: f64,
    /// How far a corner may stand off the circle that arc edges follow.
    pub arc_tolerance: f64,
    /// A gap (radians, up to a half turn) between neighbouring ends at least this wide is open:
    /// the plate stops at the members beside it.
    pub open: f64,
    /// The least angle (radians) between two member ends.
    pub min_gap: f64,
}

/// A plate's outline, and what was changed from what was asked.
#[derive(Debug, Clone)]
pub struct PlateOutline {
    /// The plate.
    pub plate: Plate,
    /// Arc edges were asked for, but the corners are not on one circle: they are straight.
    pub arc_refused: bool,
    /// A short edge limited a corner cut.
    pub cutback_limited: bool,
}

/// One member end round the joint.
struct End {
    /// Its angle, in `[0, 2 pi)`.
    angle: f64,
    dir: UnitVec2,
    arm: usize,
}

/// The ends of `arms`, one of each with a start and two of each without, by angle.
fn ends(arms: &[Arm]) -> Vec<End> {
    let end = |dir: UnitVec2, arm: usize| {
        let angle = dir.as_vec().angle().rem_euclid(TAU);
        End {
            // a tiny negative angle rounds up to the whole turn
            angle: if angle < TAU { angle } else { 0.0 },
            dir,
            arm,
        }
    };
    let mut ends = Vec::with_capacity(2 * arms.len());
    for (i, a) in arms.iter().enumerate() {
        ends.push(end(a.strip.dir, i));
        if a.strip.start.is_none() {
            ends.push(end(-a.strip.dir, i));
        }
    }
    ends.sort_by(|a, b| a.angle.total_cmp(&b.angle));
    ends
}

fn check(arms: &[Arm], shape: &OutlineShape, limits: &OutlineLimits) -> Result<(), PlateError> {
    for a in arms {
        number(Number::Reach, a.reach, a.reach > 0.0)?;
    }
    number(Number::Setback, shape.setback, shape.setback >= 0.0)?;
    if let Some(c) = shape.cut {
        number(Number::Cutback, c.cutback, c.cutback > 0.0)?;
        number(
            Number::CutAngle,
            c.max_angle,
            c.max_angle > 0.0 && c.max_angle < PI,
        )?;
        number(Number::CutShare, c.share, c.share > 0.0 && c.share < 0.5)?;
    }
    let l = limits;
    number(Number::MaxReach, l.max_reach, l.max_reach >= 0.0)?;
    number(Number::ArcTolerance, l.arc_tolerance, l.arc_tolerance > 0.0)?;
    number(Number::OpenGap, l.open, l.open > 0.0 && l.open <= PI)?;
    number(Number::LeastGap, l.min_gap, l.min_gap > 0.0)?;
    Ok(())
}

/// Where the line through `p` along `u` meets the line through `q` along `v`; `None` when they
/// are parallel.
pub(crate) fn meet(p: Point2, u: UnitVec2, q: Point2, v: UnitVec2) -> Option<Point2> {
    let d = u.cross(v.as_vec());
    (d.abs() >= PARALLEL).then(|| p + u.as_vec() * ((q - p).cross(v.as_vec()) / d))
}

/// Kåsa's least-squares circle through `points`: its centre and radius. `None` for points on one
/// line, or fewer than three.
fn circle_fit(points: &[Point2]) -> Option<(Point2, f64)> {
    // About the points' mean, where the first moments vanish but for their rounding.
    let n = points.iter().fold(0.0, |n, _| n + 1.0);
    let mean = points.iter().fold(Vec2::ZERO, |s, p| s + p.to_vec()) * (1.0 / n);
    let [
        mut sx,
        mut sy,
        mut sxx,
        mut syy,
        mut sxy,
        mut sxz,
        mut syz,
        mut sz,
    ] = [0.0; 8];
    for p in points {
        let p = p.to_vec() - mean;
        let z = p.length_squared();
        sx += p.x;
        sy += p.y;
        sxx += p.x * p.x;
        syy += p.y * p.y;
        sxy += p.x * p.y;
        sxz += p.x * z;
        syz += p.y * z;
        sz += z;
    }
    // x^2 + y^2 + d x + e y + f = 0, by Cramer's rule on the rows' columns.
    let det3 = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| {
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    let (x, y, one) = ([sxx, sxy, sx], [sxy, syy, sy], [sx, sy, n]);
    let rhs = [-sxz, -syz, -sz];
    let det = det3(x, y, one);
    if !(det.abs() > FIT_SINGULAR * (sxx + syy) * (sxx + syy) * n) {
        return None;
    }
    let (d, e, f) = (
        det3(rhs, y, one) / det,
        det3(x, rhs, one) / det,
        det3(x, y, rhs) / det,
    );
    let r = (0.25 * (d * d + e * e) - f).max(0.0).sqrt();
    Some(((mean - Vec2::new(d, e) * 0.5).to_point(), r))
}

/// `p` moved along `u` to the nearer place where that line crosses the circle; `None` when it
/// misses it.
fn along_onto_circle(centre: Point2, radius: f64, p: Point2, u: UnitVec2) -> Option<Point2> {
    // |w + t u| = r: t^2 + 2 b t + q = 0.
    let w = p - centre;
    let (b, q) = (w.dot(u.as_vec()), w.dot(w) - radius * radius);
    let disc = b * b - q;
    if !(disc >= 0.0) {
        return None;
    }
    // The root nearest 0 is q over the other, which has no cancellation.
    let far = -b - disc.sqrt().copysign(b);
    let t = if far == 0.0 { 0.0 } else { q / far };
    Some(p + u.as_vec() * t)
}

/// The centre of the circle arc edges follow and the corners moved onto it: a corner covered on
/// both sides (`open` false) straight out from the centre, one on an outside edge along that
/// edge. The circle is centred where the ends' lines meet for two corners, and Kåsa's for more.
/// `None` when a corner stands `tolerance` or more off it, an edge misses it, the circle is no
/// larger than the tolerance or past [`MAX_SIZE`], or the moved corners do not go once
/// counter-clockwise round its centre.
fn on_one_circle(
    ends: &[End],
    corners: &[Point2],
    open: &[bool],
    tolerance: f64,
) -> Option<(Point2, Vec<Point2>)> {
    let (centre, radius) = match (ends, corners) {
        ([e0, e1], [a, b]) => {
            let c = meet(*a, e0.dir, *b, e1.dir)?;
            (c, a.distance(c))
        }
        _ => circle_fit(corners)?,
    };
    let fits = radius > tolerance
        && radius <= MAX_SIZE
        && corners
            .iter()
            .all(|p| (p.distance(centre) - radius).abs() < tolerance);
    if !fits {
        return None;
    }
    let moved = ends
        .iter()
        .zip(corners)
        .zip(open)
        .map(|((e, &p), &open)| {
            if open {
                along_onto_circle(centre, radius, p, e.dir)
            } else {
                let out = (p - centre).normalized()?;
                Some(centre + out.as_vec() * radius)
            }
        })
        .collect::<Option<Vec<_>>>()?;
    let angle = |p: &Point2| (*p - centre).angle();
    let turn: f64 = moved
        .iter()
        .zip(moved.iter().cycle().skip(1))
        .map(|(a, b)| (angle(b) - angle(a)).rem_euclid(TAU))
        .sum();
    (turn <= TAU + TURN_SLACK).then_some((centre, moved))
}

/// The plate's outline round `arms`, at the resolution `res`.
///
/// Each arm has an end where it leaves the joint, two for a strip that runs both ways. The gap
/// from one end round to the next is covered when it is under `limits.open` and open otherwise.
/// An end's corner sits on the strip's middle line where the plate covers both sides of it, and
/// on its outside edge where a gap beside it is open. A covered gap is one straight edge or, with
/// arc edges, an arc of the one circle through the corners: a corner covered on both sides moves
/// straight out onto it, one on an outside edge slides along that edge. An open gap follows both
/// strips' outside edges to where they meet, or runs straight from corner to corner when the
/// edges are parallel or meet farther out than `limits.max_reach` and the widest strip's width.
/// Corners that are not on one circle keep straight edges, and `arc_refused` says so.
///
/// A set-back cuts the plate along each open gap's two outside edges, moved inward by it. A cut
/// then takes each convex corner no wider than [`CornerCut::max_angle`] by a line between the
/// points `cutback / cos(angle / 2)` along the outline either side of it, limited to
/// [`CornerCut::share`] of the outline to the next cut corner either way.
///
/// # Errors
///
/// [`PlateError::Number`] for a number out of range, a cut-back no larger than the resolution
/// included; [`PlateError::TooFewEnds`], [`PlateError::TooClose`] and
/// [`PlateError::OpenBothSides`] for ends no plate goes round; [`PlateError::NoPlate`] when
/// nothing is left, [`PlateError::Split`] when the set-back leaves it in parts;
/// [`PlateError::Outline`] for an outline that crosses or touches itself once it is set back and
/// its corners are cut.
pub fn plate_outline(
    arms: &[Arm],
    shape: &OutlineShape,
    limits: &OutlineLimits,
    res: Resolution,
) -> Result<PlateOutline, PlateError> {
    check(arms, shape, limits)?;
    let zone = res.zone().mm();
    if let Some(c) = shape.cut {
        number(Number::Cutback, c.cutback, c.cutback > zone)?;
    }
    let ends = ends(arms);
    if ends.len() < 2 {
        return Err(PlateError::TooFewEnds { ends: ends.len() });
    }
    let mut open_after = Vec::with_capacity(ends.len());
    for (a, b) in ends.iter().zip(ends.iter().cycle().skip(1)) {
        let gap = (b.angle - a.angle).rem_euclid(TAU);
        if gap < limits.min_gap {
            return Err(PlateError::TooClose {
                arms: [a.arm, b.arm],
            });
        }
        open_after.push(gap >= limits.open);
    }

    let mut corners = Vec::with_capacity(ends.len());
    let mut on_edge = Vec::with_capacity(ends.len());
    let mut widest = 0.0f64;
    let before = open_after.iter().cycle().skip(ends.len() - 1);
    for ((e, &after), &before) in ends.iter().zip(&open_after).zip(before) {
        let Some(arm) = arms.get(e.arm) else {
            continue;
        };
        let s = &arm.strip;
        widest = widest.max(s.width);
        let middle = e.dir.as_vec() * arm.reach + s.dir.perp().as_vec() * s.side;
        let out = e.dir.perp().as_vec() * (0.5 * s.width);
        corners.push(
            match (before, after) {
                (true, true) => return Err(PlateError::OpenBothSides { arm: e.arm }),
                (true, false) => middle - out,
                (false, true) => middle + out,
                (false, false) => middle,
            }
            .to_point(),
        );
        on_edge.push(before || after);
    }

    let circle = if shape.arc {
        on_one_circle(&ends, &corners, &on_edge, limits.arc_tolerance)
    } else {
        None
    };
    let arc_refused = shape.arc && circle.is_none();
    let centre = circle.map(|(centre, moved)| {
        corners = moved;
        centre
    });

    let mut segments = Vec::with_capacity(ends.len() + 1);
    let mut outside = Vec::new();
    let next = ends.iter().zip(&corners).cycle().skip(1);
    for (((e, &a), &open), (f, &b)) in ends.iter().zip(&corners).zip(&open_after).zip(next) {
        if open {
            outside.push(Edge {
                at: a,
                out: e.dir.perp(),
            });
            outside.push(Edge {
                at: b,
                out: -f.dir.perp(),
            });
            // Nearly parallel edges meet far away: no spike, one edge as if they were parallel.
            let x = meet(a, e.dir, b, f.dir)
                .filter(|x| x.to_vec().length() <= limits.max_reach + widest);
            match x {
                Some(x) => segments.extend([Segment::line(a, x), Segment::line(x, b)]),
                None => segments.push(Segment::line(a, b)),
            }
        } else if let Some(centre) = centre {
            segments.push(Segment::arc(centre, a, b, Sense::Forward));
        } else {
            segments.push(Segment::line(a, b));
        }
    }
    // Edges that meet at a corner leave none between them.
    segments.retain(|s| s.start().distance(s.end()) > zone);
    if !(loop_signed_area(&segments).0 > 0.0) {
        return Err(PlateError::NoPlate);
    }
    // Members near each other can cross near the joint where the set-back then cuts: the outline
    // is judged when it is finished.
    let mut parts = vec![segments];
    if shape.setback > 0.0 {
        for e in outside {
            let at = e.at - e.out.as_vec() * shape.setback;
            let kept = Edge { at, out: e.out };
            parts = parts.iter().flat_map(|p| clip(p, &kept, zone)).collect();
        }
    }
    let mut cutback_limited = false;
    let mut outline = match (parts.pop(), parts.len()) {
        (None, _) => return Err(PlateError::NoPlate),
        (Some(one), 0) => one,
        (Some(_), more) => return Err(PlateError::Split { parts: more + 1 }),
    };
    if let Some(cut) = &shape.cut {
        (outline, cutback_limited) = cut_corners(outline, cut, zone);
    }
    let region = Region::new(outline, Vec::new(), res)?;
    if region.outer_reversed() {
        return Err(PlateError::NoPlate);
    }
    Ok(PlateOutline {
        plate: Plate::new(region)?,
        arc_refused,
        cutback_limited,
    })
}

/// Where `s` crosses the line of `edge`, as its parameters, ascending, each more than `zone` along
/// it from both its ends.
fn crossings(s: &Segment, edge: &Edge, zone: f64) -> Vec<f64> {
    let mut ts: Vec<f64> = if s.kind() == SegmentKind::Line {
        let (a, b) = (edge.past(s.start()), edge.past(s.end()));
        if (a < -zone && b > zone) || (a > zone && b < -zone) {
            vec![a / (a - b)]
        } else {
            Vec::new()
        }
    } else {
        // a crossing off an arc gives one of its ends
        carrier_crossings(s, &edge.line())
            .unwrap_or_default()
            .into_iter()
            .filter_map(|p| s.closest_param(p))
            .collect()
    };
    if ts.is_empty() {
        return ts;
    }
    let len = length(s, zone);
    ts.retain(|&t| t * len > zone && (1.0 - t) * len > zone);
    ts.sort_by(f64::total_cmp);
    ts
}

/// The parts of the loop `edge` (lines and arcs, counter-clockwise) that are not out past `line`,
/// each a loop: none where nothing over `zone` thick is left. A loop wholly inside comes back as
/// it is.
///
/// This is the pin's `clip_half_plane`: each segment is cut where it crosses the line, and the
/// runs of kept pieces are joined along it. The pin joins each run to the next one round the
/// outline, which makes one loop of two lobes; here each place the outline leaves by is joined to
/// the place it comes back by next along the line, which keeps the lobes apart.
fn clip(edge: &[Segment], line: &Edge, zone: f64) -> Vec<Vec<Segment>> {
    // Every piece in order, `None` for one that is dropped: past the line, or along it (the
    // joins put back what of it bounds a part).
    let mut pieces = Vec::with_capacity(edge.len() + 2);
    for s in edge {
        let ts = crossings(s, line, zone);
        let from = [0.0].into_iter().chain(ts.iter().copied());
        let to = ts.iter().copied().chain([1.0]);
        for (t0, t1) in from.zip(to) {
            // A piece is on one side, but an arc may touch the line at one point: of three
            // places, two are off it.
            let points = s.points();
            let [a, b, c] = [0.25, 0.5, 0.75].map(|f| line.past(points.point(t0 + (t1 - t0) * f)));
            let kept = a.max(b).max(c) <= zone && a.min(b).min(c) < -zone;
            pieces.push(if kept { s.part(t0, t1) } else { None });
        }
    }
    let Some(gap) = pieces.iter().position(Option::is_none) else {
        return vec![edge.to_vec()];
    };
    // The runs of kept pieces, from one gap round to it again.
    pieces.rotate_left(gap);
    let runs: Vec<Vec<Segment>> = pieces
        .split(Option::is_none)
        .filter(|run| !run.is_empty())
        .map(|run| run.iter().copied().flatten().collect())
        .collect();
    // Inside is to the left along the line, so the outline of a part leaves by the lower place.
    let along = line.out.perp().as_vec();
    let order = |place: fn(&[Segment]) -> Option<Point2>| {
        let mut places: Vec<(f64, usize)> = runs
            .iter()
            .enumerate()
            .filter_map(|(i, run)| Some(((place(run)? - line.at).dot(along), i)))
            .collect();
        places.sort_by(|a, b| a.0.total_cmp(&b.0));
        places
    };
    let leaves = order(|run| run.last().map(Segment::end));
    let enters = order(|run| run.first().map(Segment::start));
    let mut next = vec![0; runs.len()];
    for (&(_, from), &(_, to)) in leaves.iter().zip(&enters) {
        if let Some(n) = next.get_mut(from) {
            *n = to;
        }
    }

    let mut taken = vec![false; runs.len()];
    let mut parts = Vec::new();
    for first in 0..runs.len() {
        let mut part: Vec<Segment> = Vec::new();
        let mut i = first;
        while let (Some(run), Some(taken)) = (runs.get(i), taken.get_mut(i)) {
            if core::mem::replace(taken, true) {
                break;
            }
            join(&mut part, run.first().map(Segment::start), zone);
            part.extend(run);
            i = next.get(i).copied().unwrap_or(first);
        }
        let start = part.first().map(Segment::start);
        join(&mut part, start, zone);
        // A sliver along the line bounds nothing.
        let around: f64 = part.iter().map(|s| length(s, zone)).sum();
        if loop_signed_area(&part).0.abs() > zone * around {
            parts.push(part);
        }
    }
    parts
}

/// Carries `part` straight on to `to`, where it does not end there already.
fn join(part: &mut Vec<Segment>, to: Option<Point2>, zone: f64) {
    if let (Some(from), Some(to)) = (part.last().map(Segment::end), to)
        && from.distance(to) > zone
    {
        part.push(Segment::line(from, to));
    }
}

/// The parts of the loop `edge` inside every one of `lines`.
fn clip_all(edge: &[Segment], lines: &[Edge], zone: f64) -> Vec<Vec<Segment>> {
    lines.iter().fold(vec![edge.to_vec()], |parts, line| {
        parts.iter().flat_map(|p| clip(p, line, zone)).collect()
    })
}

/// A distance from the origin no point of the region is past.
fn radius_about_origin(region: &Region) -> Result<f64, PlateError> {
    let mut r = 0.0f64;
    for (i, s) in region.outer().segments().iter().enumerate() {
        let b = s.bounds().ok_or(PlateError::Curve { segment: i })?;
        let (lo, hi) = (b.min(), b.max());
        r = r.max(fmath::hypot(
            lo.x.abs().max(hi.x.abs()),
            lo.y.abs().max(hi.y.abs()),
        ));
    }
    Ok(r)
}

/// A segment's length.
fn length(s: &Segment, zone: f64) -> f64 {
    // a line's and an arc's are closed forms, their bounds rounding only
    s.length(zone).map_or(0.0, |l| l.mid())
}

/// The outline with its corners cut ([`plate_outline`]), and whether a cut was limited.
fn cut_corners(segs: Vec<Segment>, cut: &CornerCut, zone: f64) -> (Vec<Segment>, bool) {
    let n = segs.len();
    let mut per = 0.0;
    // Where each segment begins along the outline, and its length.
    let mut spans = Vec::with_capacity(n);
    for s in &segs {
        let l = length(s, zone);
        spans.push((per, l));
        per += l;
    }
    let mut corners = Vec::new();
    let before = segs.iter().cycle().skip(n.saturating_sub(1));
    for ((s0, s1), &(place, _)) in before.zip(&segs).zip(&spans) {
        let u = s0.points().derivative(1.0).normalized();
        let v = s1.points().derivative(0.0).normalized();
        let (Some(u), Some(v)) = (u, v) else {
            continue;
        };
        let angle = fmath::acos((-u.dot(v.as_vec())).clamp(-1.0, 1.0));
        if u.cross(v.as_vec()) > PARALLEL && angle <= cut.max_angle {
            corners.push((place, angle));
        }
    }
    if corners.is_empty() {
        return (segs, false);
    }

    // One corner's neighbour either way is itself, the whole outline round.
    let round = |x: f64| {
        let x = x.rem_euclid(per);
        if x > 0.0 { x } else { per }
    };
    let mut limited = false;
    let mut cuts = Vec::with_capacity(corners.len());
    let prev = corners.iter().cycle().skip(corners.len() - 1);
    let next = corners.iter().cycle().skip(1);
    for ((&(p, angle), &(prev, _)), &(next, _)) in corners.iter().zip(prev).zip(next) {
        let most = cut.share * round(p - prev).min(round(next - p));
        let d = cut.cutback / fmath::cos(0.5 * angle);
        limited |= d > most;
        let d = d.min(most);
        cuts.push((p - d, p + d));
    }

    // A place along the outline as a segment and its parameter, a segment's start when it is
    // within the resolution of one.
    let locate = |s: f64| {
        let s = s.rem_euclid(per);
        // Past the last segment's end by rounding is the outline's start again.
        let found = spans.iter().enumerate().find(|&(_, &(p, l))| s < p + l);
        let Some((i, &(p, l))) = found else {
            return (0, 0.0);
        };
        if s - p <= zone {
            (i, 0.0)
        } else if p + l - s <= zone {
            ((i + 1) % n, 0.0)
        } else {
            (i, (s - p) / l)
        }
    };
    let mut out = Vec::with_capacity(n + cuts.len());
    for (&(a, b), &(next, _)) in cuts.iter().zip(cuts.iter().cycle().skip(1)) {
        let ((ia, ta), (ib, tb), (ic, tc)) = (locate(a), locate(b), locate(next));
        if let (Some(sa), Some(sb)) = (segs.get(ia), segs.get(ib)) {
            out.push(Segment::line(sa.points().point(ta), sb.points().point(tb)));
        }
        // From this cut on to the next. A piece that cannot be made leaves the outline open,
        // which the region refuses.
        if (ib, tb) == (ic, tc) {
            continue;
        }
        if ib == ic && tb < tc {
            out.extend(segs.get(ib).and_then(|s| s.part(tb, tc)));
            continue;
        }
        out.extend(segs.get(ib).and_then(|s| s.part(tb, 1.0)));
        let mut i = (ib + 1) % n;
        while i != ic {
            out.extend(segs.get(i));
            i = (i + 1) % n;
        }
        if tc > 0.0 {
            out.extend(segs.get(ic).and_then(|s| s.part(0.0, tc)));
        }
    }
    (out, limited)
}

/// A plate's outline: a region of one loop, counter-clockwise, of lines and arcs.
#[derive(Debug, Clone, PartialEq)]
pub struct Plate {
    region: Region,
    /// No point of it is farther from the origin.
    radius: f64,
}

/// A stretch of a plate's edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgePiece {
    /// The stretch.
    pub segment: Segment,
    /// The first strip it lies on, if any.
    pub on: Option<usize>,
}

/// A stretch of a member's side edge under a plate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Overhang {
    /// The strip whose side edge it is.
    pub strip: usize,
    /// The stretch, a line along the strip's direction.
    pub segment: Segment,
}

/// The room a hole centre keeps, each distance with [`HOLE_SLACK`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoleRoom<'a> {
    /// The least distance from the plate's edge.
    pub edge: f64,
    /// The least distance from each of `others`.
    pub clear: f64,
    /// The strips it keeps clear of.
    pub others: &'a [Strip],
}

impl HoleRoom<'_> {
    fn check(&self) -> Result<(), PlateError> {
        number(Number::HoleEdge, self.edge, self.edge >= 0.0)?;
        number(Number::HoleClear, self.clear, self.clear >= 0.0)?;
        Ok(())
    }
}

/// A line of places along a strip, tried for hole centres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoleLine {
    /// How far the line is from the strip's middle line, to its left.
    pub across: f64,
    /// The first place, along the strip from the origin.
    pub from: f64,
    /// The distance from one place to the next.
    pub step: f64,
    /// How many places.
    pub samples: usize,
}

impl Plate {
    /// The plate of `region`.
    ///
    /// # Errors
    ///
    /// [`PlateError::Holes`] for a region with holes, [`PlateError::Curve`] for one with a
    /// segment that is not a line, an arc or a circle.
    pub fn new(region: Region) -> Result<Self, PlateError> {
        if !region.holes().is_empty() {
            return Err(PlateError::Holes);
        }
        let curve = region.outer().segments().iter().position(|s| {
            !matches!(
                s.kind(),
                SegmentKind::Line | SegmentKind::Arc | SegmentKind::Circle
            )
        });
        if let Some(segment) = curve {
            return Err(PlateError::Curve { segment });
        }
        let radius = radius_about_origin(&region)?;
        Ok(Self { region, radius })
    }

    /// Its region.
    #[must_use]
    pub const fn region(&self) -> &Region {
        &self.region
    }

    /// Its region, taken.
    #[must_use]
    pub fn into_region(self) -> Region {
        self.region
    }

    fn edge(&self) -> &[Segment] {
        self.region.outer().segments()
    }

    fn zone(&self) -> f64 {
        self.region.resolution().zone().mm()
    }

    /// Whether `p`, a point off its edge, is inside it.
    fn holds(&self, p: Point2) -> bool {
        loop_winding(self.edge(), p).is_some_and(|w| w != 0)
    }

    /// How far `p`, on the plate or off it, is from its edge, as computed: no slack is in it, where
    /// [`Plate::hole_fits`] has [`HOLE_SLACK`]. `None` for a point that is not finite.
    #[must_use]
    pub fn edge_distance(&self, p: Point2) -> Option<f64> {
        self.edge()
            .iter()
            .try_fold(f64::INFINITY, |least, s| Some(least.min(s.distance_to(p)?)))
    }

    /// Its edge cut where it crosses the edges of `strips`, in order round it, each piece with
    /// the first strip its middle lies on, within the resolution. A piece no longer than the
    /// resolution is left out.
    #[must_use]
    pub fn runs(&self, strips: &[Strip]) -> Vec<EdgePiece> {
        let zone = self.zone();
        let lines: Vec<Segment> = strips
            .iter()
            .flat_map(Strip::edges)
            .map(|e| e.line())
            .collect();
        let mut pieces = Vec::new();
        for s in self.edge() {
            let ts = lines
                .iter()
                .flat_map(|l| carrier_crossings(s, l).unwrap_or_default())
                // a crossing off the segment gives one of its ends
                .filter_map(|p| s.closest_param(p))
                .collect();
            for (t0, t1) in cuts(ts, length(s, zone), zone) {
                let middle = s.points().point(0.5 * (t0 + t1));
                let on = strips.iter().position(|q| q.distance(middle) <= zone);
                pieces.extend(s.part(t0, t1).map(|segment| EdgePiece { segment, on }));
            }
        }
        pieces
    }

    /// The stretches of the strips' side edges under it, more than `clear` from its edge and off
    /// every other strip: strip by strip, the left side edge first, each along the strip's
    /// direction.
    ///
    /// Each side edge is cut where it crosses the plate's edge and the other strips' edges, and
    /// a piece is kept when its middle passes; kept pieces next to each other are one stretch.
    ///
    /// # Errors
    ///
    /// [`PlateError::Number`] for a `clear` that is negative or not finite.
    pub fn overhangs(&self, strips: &[Strip], clear: f64) -> Result<Vec<Overhang>, PlateError> {
        number(Number::OverhangClear, clear, clear >= 0.0)?;
        let zone = self.zone();
        // past the plate, both ways
        let end = 2.0 * self.radius;
        let mut out = Vec::new();
        for (i, m) in strips.iter().enumerate() {
            let from = m.start.map_or(-end, |s| s.max(-end));
            if from >= self.radius {
                continue;
            }
            let others = || {
                strips
                    .iter()
                    .enumerate()
                    .filter_map(move |(j, q)| (j != i).then_some(q))
            };
            let [lo, hi] = m.sides();
            for side in [hi, lo] {
                let line = Segment::line(at(m.dir, from, side), at(m.dir, end, side));
                let mut places: Vec<Point2> = others()
                    .flat_map(Strip::edges)
                    .flat_map(|e| carrier_crossings(&line, &e.line()).unwrap_or_default())
                    .collect();
                for s in self.edge() {
                    let on = |p: &Point2| s.distance_to(*p).is_some_and(|d| d <= zone);
                    places.extend(
                        carrier_crossings(&line, s)
                            .unwrap_or_default()
                            .into_iter()
                            .filter(on),
                    );
                    // an edge of the plate along the line crosses nothing
                    places.extend(
                        [s.start(), s.end()].into_iter().filter(|p| {
                            (p.to_vec().dot(m.dir.perp().as_vec()) - side).abs() <= zone
                        }),
                    );
                }
                let ts = places
                    .into_iter()
                    .filter_map(|p| line.closest_param(p))
                    .collect();
                let mut stretch: Option<(f64, f64)> = None;
                let mut kept = Vec::new();
                for (t0, t1) in cuts(ts, end - from, zone) {
                    let p = line.points().point(0.5 * (t0 + t1));
                    if self.edge_distance(p).is_some_and(|d| d > clear)
                        && others().all(|q| q.distance(p) > zone)
                        && self.holds(p)
                    {
                        stretch = Some((stretch.map_or(t0, |(from, _)| from), t1));
                    } else {
                        kept.extend(stretch.take());
                    }
                }
                kept.extend(stretch);
                out.extend(kept.into_iter().filter_map(|(t0, t1)| {
                    let segment = line.part(t0, t1)?;
                    Some(Overhang { strip: i, segment })
                }));
            }
        }
        Ok(out)
    }

    /// Whether a hole centre `p` keeps `room`: on the plate, and its distances from the edge and
    /// from the other strips kept.
    ///
    /// # Errors
    ///
    /// [`PlateError::Number`] for a distance that is negative or not finite.
    pub fn hole_fits(&self, p: Point2, room: &HoleRoom<'_>) -> Result<bool, PlateError> {
        room.check()?;
        Ok(self.fits(p, room))
    }

    fn fits(&self, p: Point2, room: &HoleRoom<'_>) -> bool {
        // No distance to a point that is not finite.
        let Some(d) = self.edge_distance(p) else {
            return false;
        };
        d >= room.edge - HOLE_SLACK
            && room
                .others
                .iter()
                .all(|q| q.distance(p) >= room.clear - HOLE_SLACK)
            && (d <= HOLE_SLACK || self.holds(p))
    }

    /// The runs of hole centres along `strip` that keep `room`, each from its first place to its
    /// last: of the places of `line`, those that [`Plate::hole_fits`], next to each other in one
    /// run, ascending. Only the places are asked about: a notch between two of them is not
    /// seen, so a centre laid anywhere else in a run is to be asked about again. The work is a
    /// budget unit a place.
    ///
    /// # Errors
    ///
    /// [`PlateError::Number`] for a number of `room` or `line` that is not finite or past
    /// [`MAX_SIZE`], a negative distance or a step not above 0; [`PlateError::Exhausted`] or
    /// [`PlateError::Stopped`] when the work runs out or is stopped.
    pub fn hole_runs(
        &self,
        strip: &Strip,
        line: &HoleLine,
        room: &HoleRoom<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, PlateError> {
        room.check()?;
        number(Number::Across, line.across, true)?;
        number(Number::From, line.from, true)?;
        number(Number::Step, line.step, line.step > 0.0)?;
        let mut runs = Vec::new();
        let mut run: Option<[f64; 2]> = None;
        for i in 0..line.samples {
            budget.charge(1)?;
            stop.check()?;
            #[allow(clippy::cast_precision_loss, reason = "a count of places")]
            let along = line.from + i as f64 * line.step;
            if self.fits(strip.point(along, line.across), room) {
                run = Some([run.map_or(along, |[first, _]| first), along]);
            } else {
                runs.extend(run.take());
            }
        }
        runs.extend(run);
        Ok(runs)
    }

    /// The part of it on `strip`, as disjoint regions: none where it is off the strip, or on no
    /// more than a sliver of it as thick as the resolution; more than one where the strip crosses
    /// a notch.
    ///
    /// # Errors
    ///
    /// [`PlateError::Outline`] for a part with a neck no wider than the resolution.
    pub fn contact(&self, strip: &Strip) -> Result<Vec<Region>, PlateError> {
        self.regions(clip_all(self.edge(), &strip.edges(), self.zone()))
    }

    fn regions(&self, parts: Vec<Vec<Segment>>) -> Result<Vec<Region>, PlateError> {
        let res = self.region.resolution();
        let region = |part| Ok(Region::new(part, Vec::new(), res)?);
        parts.into_iter().map(region).collect()
    }

    /// The part of it on `own`, from `along[0]` to `along[1]` along it (the member's body, which may
    /// end short of the plate), and on none of `nearer`, as regions that share no area.
    ///
    /// For each of `nearer` in turn every part is cut into what lies past its left side, past
    /// its right side, and behind its start between its sides; parts are listed in that order, none
    /// of them empty. Up to `3^n` of them for `n` strips: the work is a budget unit for each
    /// segment and each line it is cut by, the member's own first. A part is one region, convex
    /// where the plate is; one of more regions is what the plate's own notches leave of it.
    ///
    /// # Errors
    ///
    /// Those of [`Plate::contact`]; [`PlateError::Number`] for an `along` not finite or past
    /// [`MAX_SIZE`]; [`PlateError::Exhausted`] or [`PlateError::Stopped`] when the work runs out or
    /// is stopped.
    pub fn packers(
        &self,
        own: &Strip,
        along: [f64; 2],
        nearer: &[Strip],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Vec<Region>>, PlateError> {
        let [first, last] = along;
        number(Number::From, first, true)?;
        number(Number::To, last, true)?;
        let zone = self.zone();
        let mut body = own.edges();
        body.extend([(first, -own.dir), (last, own.dir)].map(|(x, out)| Edge {
            at: at(own.dir, x, 0.0),
            out,
        }));
        stop.check()?;
        budget.charge((self.edge().len() * body.len()) as u64)?;
        let mut parts = vec![clip_all(self.edge(), &body, zone)];
        for q in nearer {
            let mut outside = Vec::with_capacity(3);
            let mut sides = q.edges();
            sides.truncate(2);
            for side in &sides {
                outside.push(vec![Edge {
                    at: side.at,
                    out: -side.out,
                }]);
            }
            if let Some(start) = q.start {
                sides.push(Edge {
                    at: at(q.dir, start, 0.0),
                    out: q.dir,
                });
                outside.push(sides);
            }
            let mut left = Vec::new();
            for part in &parts {
                stop.check()?;
                for lines in &outside {
                    let segments: usize = part.iter().map(Vec::len).sum();
                    budget.charge((segments * lines.len()) as u64)?;
                    let cut = part.iter().flat_map(|p| clip_all(p, lines, zone));
                    left.push(cut.collect());
                }
            }
            left.retain(|part: &Vec<_>| !part.is_empty());
            parts = left;
        }
        parts.retain(|part| !part.is_empty());
        parts.into_iter().map(|part| self.regions(part)).collect()
    }
}

/// The parameter ranges of a segment of length `len` cut at `ts`, those longer than `zone`.
fn cuts(mut ts: Vec<f64>, len: f64, zone: f64) -> Vec<(f64, f64)> {
    ts.retain(|&t| t * len > zone && (1.0 - t) * len > zone);
    ts.sort_by(f64::total_cmp);
    let mut ranges = Vec::with_capacity(ts.len() + 1);
    let mut from = 0.0;
    for to in ts.into_iter().chain([1.0]) {
        if (to - from) * len > zone {
            ranges.push((from, to));
            from = to;
        }
    }
    // The last cut stands more than `zone` from the end, so the ranges reach it.
    ranges
}
