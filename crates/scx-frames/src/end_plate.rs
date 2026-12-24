// Written for solidcorex. Apache-2.0.
//! What a scan of the wall behind an end plate is asked about (PF5076, research 107 slice S10;
//! SolidCraft's `cad_geom::plate_samples`): the plate's holes, a grid over it, lines across it
//! and its outline, in the plate's plane.
//!
//! | SolidCraft (`cad_geom::plate_samples`) | here |
//! |---|---|
//! | `plate: [f64; 4]`, `chamfer` | [`EndPlate`], checked when made |
//! | `PlateHole { centre, ends, vertical }` and the slot's length | [`PlateHole`]: its two ends say the first three |
//! | `plate_samples` | [`EndPlate::samples`] |
//!
//! These are places to look, not a proof: a wall's hole between them is not seen.

use core::f64::consts::TAU;
use core::ops::Range;

use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

use crate::gusset::MAX_SIZE;

/// Points round each hole's rim.
const RIM: usize = 16;
/// The farthest apart the points along a slot's straight sides lie (mm).
const SIDE_STEP: f64 = 5.0;
/// How far inside the hole's edge its rim points lie (mm, at most half its radius), so a hole of
/// exactly its size in the wall reads open and is not grazed.
const RIM_INSET: f64 = 0.05;
/// The widest spacing of the grid over the plate (mm).
const GRID_SPACING: f64 = 20.0;
/// The most grid intervals along each side of the plate.
const GRID: usize = 15;
/// The plate's scan lines each way.
const LINES: usize = 4;

/// Why an end plate was not made or sampled.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EndPlateError {
    /// The plate has no width or height past its coordinates' rounding, or reaches past
    /// [`MAX_SIZE`].
    Size,
    /// The chamfer is negative, not finite, or more than half the plate's shorter side.
    Chamfer(f64),
    /// The holes' radius is not above 0, or is past [`MAX_SIZE`].
    Radius(f64),
    /// An end of a hole is not finite or is past [`MAX_SIZE`].
    Hole {
        /// The hole.
        hole: usize,
    },
    /// A hole's length is below 0, or not the distance between its ends, to their coordinates'
    /// rounding.
    Length {
        /// The hole.
        hole: usize,
    },
}

impl EndPlateError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Size => "end_plate_size",
            Self::Chamfer(_) => "end_plate_chamfer",
            Self::Radius(_) => "end_plate_radius",
            Self::Hole { .. } => "end_plate_hole",
            Self::Length { .. } => "end_plate_hole_length",
        }
    }
}

impl core::fmt::Display for EndPlateError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Size => f.write_str("the end plate has no size, or is out of range"),
            Self::Chamfer(c) => write!(f, "a corner chamfer of {c} does not fit the end plate"),
            Self::Radius(r) => write!(f, "a hole radius of {r} is out of range"),
            Self::Hole { hole } => write!(f, "hole {hole} of the end plate is out of range"),
            Self::Length { hole } => {
                write!(
                    f,
                    "the ends of hole {hole} of the end plate are not its length apart"
                )
            }
        }
    }
}

impl core::error::Error for EndPlateError {}

/// A rectangular plate along the axes, its four corners cut by one chamfer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndPlate {
    bounds: Extent2d,
    chamfer: f64,
}

/// A round hole, its ends one point, or a slot between the centres of its two round ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlateHole {
    /// The centres of its round ends.
    pub ends: [Point2; 2],
    /// How far apart they are as the slot was asked for, 0 for a round hole. The distance between
    /// `ends` as stored is not it to the last digit, and changes with where the slot lies. A slot
    /// so short that its ends are stored as one point has no direction: it is asked about as a
    /// round hole.
    pub length: f64,
}

impl PlateHole {
    /// Whether `length` is 0 or more, and what its ends are apart, by all the two ends, their
    /// distance and the length's own halves can have rounded.
    fn length_holds(&self) -> bool {
        let [a, b] = self.ends;
        let far = [a.x, a.y, b.x, b.y]
            .into_iter()
            .fold(0.0, |far: f64, v| far.max(v.abs()));
        self.length >= 0.0 && (a.distance(b) - self.length).abs() <= 16.0 * f64::EPSILON * far
    }
}

/// The places [`EndPlate::samples`] asks about.
#[derive(Debug, Clone, PartialEq)]
pub struct WallSamples {
    /// Per hole its centre, its rim and its slot's sides; then the grid.
    pub points: Vec<Point2>,
    /// Each hole's points, a range of `points`.
    pub holes: Vec<Range<usize>>,
    /// The grid's points, a range of `points`.
    pub grid: Range<usize>,
    /// The plate's corners, counter-clockwise, its chamfers cut.
    pub outline: Vec<Point2>,
    /// Lines across the plate, then up it, from edge to edge.
    pub lines: Vec<[Point2; 2]>,
}

/// What the coordinates of a plate over `bounds`, a chamfer added to or taken from them, are
/// rounded by: each of the few sums that place two corners rounds by at most half this.
fn rounding(bounds: Extent2d) -> f64 {
    let (lo, hi) = (bounds.min(), bounds.max());
    let far = [lo.x, lo.y, hi.x, hi.y]
        .into_iter()
        .fold(0.0, |far: f64, v| far.max(v.abs()));
    4.0 * f64::EPSILON * far
}

fn in_range(p: Point2) -> bool {
    p.x.abs() <= MAX_SIZE && p.y.abs() <= MAX_SIZE
}

#[allow(clippy::cast_precision_loss, reason = "a small count")]
fn share(i: usize, n: usize) -> f64 {
    i as f64 / n as f64
}

impl EndPlate {
    /// The plate over `bounds` with its corners cut by `chamfer` along each side (0 for none). A
    /// chamfer past half the shorter side by no more than the coordinates' rounding is that half.
    ///
    /// # Errors
    ///
    /// [`EndPlateError::Size`] and [`EndPlateError::Chamfer`].
    pub fn new(bounds: Extent2d, chamfer: f64) -> Result<Self, EndPlateError> {
        let size = bounds.size();
        let least = rounding(bounds);
        let sized = size.x > least && size.y > least;
        if !(sized && in_range(bounds.min()) && in_range(bounds.max())) {
            return Err(EndPlateError::Size);
        }
        let half = 0.5 * size.x.min(size.y);
        if !(chamfer >= 0.0 && chamfer <= half + least) {
            return Err(EndPlateError::Chamfer(chamfer));
        }
        Ok(Self {
            bounds,
            chamfer: chamfer.min(half),
        })
    }

    /// The places to ask the wall about, for holes of `radius`. Per hole its centre, 16 points
    /// round its rim, a little inside it, and for a slot the points of its straight sides at most
    /// 5 mm apart, as many as its `length` asks for wherever it lies; then a grid at most 20 mm apart, or 15 intervals each way on a plate past
    /// 300 mm, its outer rows on the plate's edges and the cut corners left out; and four lines
    /// each way, evenly through the plate.
    ///
    /// `cap` bounds what the slots' sides add: they are sampled sparser, every hole alike, so
    /// that `points` holds at most `cap`, or the centres, rims and grid alone where those are
    /// more already (17 a hole and 256).
    ///
    /// # Errors
    ///
    /// [`EndPlateError::Radius`], [`EndPlateError::Hole`] and [`EndPlateError::Length`].
    pub fn samples(
        &self,
        holes: &[PlateHole],
        radius: f64,
        cap: usize,
    ) -> Result<WallSamples, EndPlateError> {
        if !(radius > 0.0 && radius <= MAX_SIZE) {
            return Err(EndPlateError::Radius(radius));
        }
        if let Some(hole) = holes
            .iter()
            .position(|h| !h.ends.iter().copied().all(in_range))
        {
            return Err(EndPlateError::Hole { hole });
        }
        if let Some(hole) = holes.iter().position(|h| !h.length_holds()) {
            return Err(EndPlateError::Length { hole });
        }
        let rim = radius - RIM_INSET.min(0.5 * radius);
        let fixed = holes.len() * (1 + RIM) + (GRID + 1) * (GRID + 1);
        // points along one side of one slot
        let per_side = cap.saturating_sub(fixed) / (2 * holes.len()).max(1);
        let mut points = Vec::new();
        let mut ranges = Vec::with_capacity(holes.len());
        for h in holes {
            let from = points.len();
            hole_points(h, rim, per_side, &mut points);
            ranges.push(from..points.len());
        }
        let from = points.len();
        self.grid(&mut points);
        Ok(WallSamples {
            grid: from..points.len(),
            points,
            holes: ranges,
            outline: self.outline(),
            lines: self.lines(),
        })
    }

    fn grid(&self, points: &mut Vec<Point2>) {
        let (lo, hi, size) = (self.bounds.min(), self.bounds.max(), self.bounds.size());
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a positive size of at most 2 MAX_SIZE"
        )]
        let steps = |span: f64| ((span / GRID_SPACING).ceil() as usize).clamp(1, GRID);
        let (nx, ny) = (steps(size.x), steps(size.y));
        // The last row stands on the far edge itself.
        let place = |lo: f64, hi: f64, i: usize, n: usize| {
            if i == n {
                hi
            } else {
                lo + (hi - lo) * share(i, n)
            }
        };
        for i in 0..=nx {
            for j in 0..=ny {
                let p = Point2::new(place(lo.x, hi.x, i, nx), place(lo.y, hi.y, j, ny));
                let to_side = (p.x - lo.x).min(hi.x - p.x);
                let to_end = (p.y - lo.y).min(hi.y - p.y);
                if to_side + to_end >= self.chamfer {
                    points.push(p);
                }
            }
        }
    }

    fn lines(&self) -> Vec<[Point2; 2]> {
        let (lo, hi) = (self.bounds.min(), self.bounds.max());
        let place = |lo: f64, hi: f64, i: usize| lo + (hi - lo) * share(2 * i + 1, 2 * LINES);
        // How far the chamfers cut into the line at `s` between `lo` and `hi`.
        let cut = |lo: f64, hi: f64, s: f64| (self.chamfer - (s - lo).min(hi - s)).max(0.0);
        let across = (0..LINES).map(|i| {
            let y = place(lo.y, hi.y, i);
            let k = cut(lo.y, hi.y, y);
            [Point2::new(lo.x + k, y), Point2::new(hi.x - k, y)]
        });
        let up = (0..LINES).map(|i| {
            let x = place(lo.x, hi.x, i);
            let k = cut(lo.x, hi.x, x);
            [Point2::new(x, lo.y + k), Point2::new(x, hi.y - k)]
        });
        across.chain(up).collect()
    }

    /// The corners, none two within the coordinates' rounding of each other: no chamfer leaves
    /// the plate's own four, and chamfers that meet leave the middle of the side.
    fn outline(&self) -> Vec<Point2> {
        let (lo, hi, c) = (self.bounds.min(), self.bounds.max(), self.chamfer);
        let least = rounding(self.bounds);
        if c <= least {
            return vec![lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)];
        }
        // Where a side begins and ends between its chamfers.
        let side = |lo: f64, hi: f64| {
            let (a, b) = (lo + c, hi - c);
            if b - a > least {
                vec![a, b]
            } else {
                vec![0.5 * (lo + hi)]
            }
        };
        let (across, up) = (side(lo.x, hi.x), side(lo.y, hi.y));
        let bottom = across.iter().map(|&x| Point2::new(x, lo.y));
        let right = up.iter().map(|&y| Point2::new(hi.x, y));
        let top = across.iter().rev().map(|&x| Point2::new(x, hi.y));
        let left = up.iter().rev().map(|&y| Point2::new(lo.x, y));
        bottom.chain(right).chain(top).chain(left).collect()
    }
}

/// A hole's centre, its rim and, with at most `per_side` points on each, its slot's sides.
fn hole_points(h: &PlateHole, rim: f64, per_side: usize, points: &mut Vec<Point2>) {
    let [a, b] = h.ends;
    let slot = (b - a).normalized();
    // A round hole's rim is all about its one centre.
    let dir = slot.unwrap_or(UnitVec2::X).as_vec();
    points.push(a.midpoint(b));
    for i in 0..RIM {
        let (s, c) = fmath::sin_cos(TAU * share(i, RIM));
        let out = Vec2::new(c, s);
        // The half circle round the slot end the direction points to.
        let end = if out.dot(dir) >= 0.0 { b } else { a };
        points.push(end + out * rim);
    }
    if slot.is_none() {
        return;
    }
    // The rim has the sides' ends. The spans are told from the length as asked: the stored ends
    // round apart by more or less than it from one place to the next.
    let spans = (h.length / SIDE_STEP).ceil().max(2.0);
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "a positive length of at most 3 MAX_SIZE over 5"
    )]
    let spans = (spans as usize).min(per_side.saturating_add(1));
    let side = dir.perp() * rim;
    for i in 1..spans {
        let on = a.lerp(b, share(i, spans));
        points.push(on + side);
        points.push(on - side);
    }
}
