// Written for solidcorex. Apache-2.0.
//! The lattice cell planner: hexagon, square, triangle, circle and polygon cells laid over a
//! field, each cell kept whole, trimmed to the field, or snapped to the lattice (research 86
//! IN11).
//!
//! A [`Lattice`] is the cell shape, its size, the web between neighbours, and where the grid
//! sits (an anchor and an angle). [`plan`] lays it over a field given as [`Region`]s: each
//! region's outer loop bounds the field and its holes are keep-outs (an island is another
//! region). A cell clear of every boundary is kept whole when its centre lies in the field.
//! A cell a boundary reaches is settled by the [`Clip`] of the loops that reach it, the
//! strictest winning (whole, then free, then snap):
//!
//! - [`Clip::Whole`] drops it; a margin drops the cells nearer to those loops than it too.
//! - [`Clip::Free`] keeps the cell trimmed to the field: [`boolean`] of the cell and the field.
//! - [`Clip::Snap`] moves the loop's straight edges outwards from the material onto the
//!   lattice lines first (fields shrink, keep-outs grow, `inset` more lines further), so a
//!   cell the snapped boundary crosses only along lattice lines is cut exactly into a union
//!   of its tiles ([`CellKind::Exact`]); a cell another boundary reaches keeps its largest
//!   single-line piece clear of it ([`CellKind::Fallback`]). Circle and polygon lattices have
//!   no lines to snap to, so snap acts as whole there.
//!
//! The lattice is integer-indexed: cell `(i, j)` has its centre at `anchor + R(angle) c(i, j)`
//! with `c` a closed form of the indices, so a field moved by a lattice vector gets the same
//! cells moved, and nothing accumulates along a row. Every test of a cell against the
//! boundary is certified ([`contact`](crate::contact)): a cell is whole when its outline
//! shrunk by twice the resolution is proved clear (so a field edge along a cell's side keeps
//! the cell), or, with a margin, when its outline is proved more than the margin from the
//! loop. The work is one [`Budget`] unit per lattice cell the field's box reaches, charged
//! up front, plus the Booleans' own.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `CellGridSpec` with `shape`, `sides`, `dot_grid` all present | [`CellShape`] carries the sides and grid only where they mean something |
//! | `margin` and `snap_inset` beside the clips, checked against them | [`Clip::Whole`]`{ margin }`, [`Clip::Snap`]`{ inset }` |
//! | `MAX_CELLS = 100_000`, `MAX_COORD`, `MIN_SIZE` | the [`Budget`]; the size against the resolution |
//! | loops nested by depth into fields, keep-outs and islands | [`Region`]s: their outer loops and holes |
//! | a spline flattened at `FLATTEN_TOL` and measured on its chords | every curve measured exactly by the certified contact; [`Clip::Free`] over an ellipse arc or a cubic is the Boolean's typed refusal |
//! | `warnings: Vec<String>` | [`Note`] |
//! | a circle cell is a 64-gon | a circle |
//! | a polygon's pitch from its widths along the neighbour directions | the least pitch that keeps every neighbour exactly a web clear ([`Lattice::pitch`]) |
//! | snapping keeps an arc and moves its ends onto the snapped edges | a loop with a curve is kept as drawn ([`SnapRefusal::Curved`]) |

use core::f64::consts::{FRAC_PI_3, FRAC_PI_4, FRAC_PI_6, PI, SQRT_2};
use core::fmt;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::line::{nearest_on_segment_2d, segment_point_distance_2d};
use scx_num::polygon::{convex_hull, signed_area};
use scx_num::predicates::orient2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::boolean::{RegionBooleanError, RegionOp, boolean};
use crate::contact::{Contact, Shape, Zone, contact};
use crate::error::{LoopId, PlanarError};
use crate::region::{Place, Region};
use crate::segment::Segment;

const SQRT3: f64 = 1.732_050_807_568_877_2;

/// The largest coordinate, size or web the planner takes, as the regions do.
pub const MAX_COORD: f64 = 1e9;
/// The most sides a polygon cell may have.
pub const MAX_SIDES: u32 = 64;
/// The most lattice lines a snap may move an edge past its first.
pub const MAX_INSET: u32 = 1000;
/// The largest grid angle in radians, beyond which its sine loses the lattice.
pub const MAX_ANGLE: f64 = 1e6;
/// How near an edge's direction must be to a lattice direction, in radians, to snap.
pub const ANGLE_TOL: f64 = 1e-7;
/// A cell must be this many resolutions across or more.
const MIN_SIZE_ZONES: f64 = 16.0;

/// How dot cells (circles, polygons) are arranged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DotGrid {
    /// Rows and columns.
    Square,
    /// Every second column shifted half a pitch: six neighbours a pitch away.
    Hexagonal,
}

/// The shape of a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CellShape {
    /// A flat-bottomed hexagon `size` across its flats, tiling with a web between cells.
    Hexagon,
    /// An axis-aligned square of side `size`.
    Square,
    /// Equilateral triangles with inscribed diameter `size`, alternating up and down in
    /// rows.
    Triangle,
    /// A circle of diameter `size`.
    Circle {
        /// The arrangement.
        grid: DotGrid,
    },
    /// A regular polygon with inscribed diameter `size` and a horizontal bottom edge.
    Polygon {
        /// Its sides, 3 to [`MAX_SIDES`].
        sides: u32,
        /// The arrangement.
        grid: DotGrid,
    },
}

/// How a cell that a loop reaches is settled.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Clip {
    /// Only cells clear of the loop are kept: more than `margin` from it when the margin
    /// is above zero.
    Whole {
        /// The clearance, at least zero.
        margin: f64,
    },
    /// The cell is trimmed to the field.
    Free,
    /// The loop's straight edges move onto lattice lines first, `inset` lines past the
    /// nearest one on the material's side.
    Snap {
        /// How many lattice lines further, at most [`MAX_INSET`].
        inset: u32,
    },
}

impl Clip {
    /// Whole with no margin.
    pub const WHOLE: Self = Self::Whole { margin: 0.0 };

    const fn strictness(self) -> u8 {
        match self {
            Self::Whole { .. } => 2,
            Self::Free => 1,
            Self::Snap { .. } => 0,
        }
    }
}

/// The clips of the field's outer loops and of its keep-outs (holes).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Clips {
    /// For the regions' outer loops.
    pub field: Clip,
    /// For the regions' holes.
    pub keepout: Clip,
}

/// Why a lattice or a plan is refused, or failed.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CellGridError {
    /// The cell size is not a finite number above zero and at most [`MAX_COORD`].
    Size(f64),
    /// The web is not a finite number of at least zero and at most [`MAX_COORD`].
    Web(f64),
    /// A polygon cell's sides are not 3 to [`MAX_SIDES`].
    Sides(u32),
    /// The angle is not finite or exceeds [`MAX_ANGLE`].
    Angle(f64),
    /// The anchor is not finite or exceeds [`MAX_COORD`].
    Anchor(Point2),
    /// A margin is not a finite number of at least zero and at most [`MAX_COORD`].
    Margin(f64),
    /// A snap inset exceeds [`MAX_INSET`].
    Inset(u32),
    /// The cell is less than 16 resolutions across.
    SizeUnderResolution {
        /// The cell size.
        size: f64,
        /// The resolution.
        zone: f64,
    },
    /// A region of the field is at another resolution than the plan's.
    Resolution {
        /// The region.
        region: usize,
    },
    /// A cell or a piece of one is no region at the resolution.
    Cell(PlanarError),
    /// A point test against the field failed.
    Classify(PlanarError),
    /// A trim failed.
    Boolean(RegionBooleanError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was raised.
    Stopped,
}

impl CellGridError {
    /// [`ErrorKind::Exhausted`] and [`ErrorKind::Cancelled`] for the budget and the stop,
    /// the trim's or the point test's own kind for theirs, else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Cell(e) | Self::Classify(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Size(_) => "cell_grid_size",
            Self::Web(_) => "cell_grid_web",
            Self::Sides(_) => "cell_grid_sides",
            Self::Angle(_) => "cell_grid_angle",
            Self::Anchor(_) => "cell_grid_anchor",
            Self::Margin(_) => "cell_grid_margin",
            Self::Inset(_) => "cell_grid_inset",
            Self::SizeUnderResolution { .. } => "cell_grid_size_under_resolution",
            Self::Resolution { .. } => "cell_grid_resolution",
            Self::Cell(_) => "cell_grid_cell",
            Self::Classify(_) => "cell_grid_classify",
            Self::Boolean(_) => "cell_grid_boolean",
            Self::Exhausted(_) => "budget_exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for CellGridError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Size(s) => write!(f, "the cell size {s} is not in (0, {MAX_COORD}]"),
            Self::Web(w) => write!(f, "the web {w} is not in [0, {MAX_COORD}]"),
            Self::Sides(n) => write!(f, "a polygon cell has 3 to {MAX_SIDES} sides, not {n}"),
            Self::Angle(a) => write!(f, "the angle {a} is not finite within {MAX_ANGLE}"),
            Self::Anchor(p) => write!(
                f,
                "the anchor ({}, {}) is not finite within {MAX_COORD}",
                p.x, p.y
            ),
            Self::Margin(m) => write!(f, "the margin {m} is not in [0, {MAX_COORD}]"),
            Self::Inset(n) => write!(f, "the snap inset {n} exceeds {MAX_INSET}"),
            Self::SizeUnderResolution { size, zone } => {
                write!(f, "the cell size {size} is under 16 resolutions of {zone}")
            }
            Self::Resolution { region } => {
                write!(f, "region {region} is at another resolution than the plan")
            }
            Self::Cell(e) => write!(f, "a cell is no region: {e}"),
            Self::Classify(e) => write!(f, "a point test failed: {e}"),
            Self::Boolean(e) => write!(f, "a trim failed: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for CellGridError {}

impl From<RegionBooleanError> for CellGridError {
    fn from(e: RegionBooleanError) -> Self {
        Self::Boolean(e)
    }
}

/// The lattice: the cells' shape, size and spacing, and where the grid sits.
#[derive(Debug, Clone, PartialEq)]
pub struct Lattice {
    shape: CellShape,
    size: f64,
    web: f64,
    angle: f64,
    anchor: Point2,
    cos: f64,
    sin: f64,
    pitch: f64,
    kind: Kind,
    /// The outlines at the origin in the lattice frame, by key (triangles: up, down); empty
    /// for a circle.
    outlines: Vec<Vec<Point2>>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Hex { h: f64, r: f64 },
    Square,
    Triangle { rt: f64, l: f64, ht: f64 },
    Dot { grid: DotGrid },
}

/// Offsets of one direction's lattice lines: `period` apart from each phase.
#[derive(Debug, Clone, Copy)]
struct Family {
    period: f64,
    phases: [f64; 2],
    n: usize,
}

impl Family {
    fn phases(&self) -> &[f64] {
        self.phases.get(..self.n).unwrap_or(&[])
    }
}

/// The regular `n`-gon with apothem `a`, counter-clockwise about the origin, its bottom
/// edge horizontal at `y = -a`.
fn regular_polygon(a: f64, n: u32) -> Vec<Point2> {
    let nf = f64::from(n);
    let rc = a / fmath::cos(PI / nf);
    let a0 = -PI / 2.0 + PI / nf;
    (0..n)
        .map(|k| {
            let (s, c) = fmath::sin_cos(a0 + 2.0 * PI * f64::from(k) / nf);
            Point2::new(rc * c, rc * s)
        })
        .collect()
}

fn cross(a: (f64, f64), b: (f64, f64)) -> f64 {
    a.0 * b.1 - a.1 * b.0
}

/// The part of the convex polygon `poly` where `n . x <= c`.
fn clip_halfplane(poly: &[Point2], n: (f64, f64), c: f64) -> Vec<Point2> {
    let mut out = Vec::new();
    let len = poly.len();
    for k in 0..len {
        let (Some(&p), Some(&q)) = (poly.get(k), poly.get((k + 1) % len)) else {
            continue;
        };
        let (dp, dq) = (n.0 * p.x + n.1 * p.y - c, n.0 * q.x + n.1 * q.y - c);
        if dp <= 0.0 {
            out.push(p);
        }
        if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
            let t = dp / (dp - dq);
            out.push(Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)));
        }
    }
    out
}

/// The convex polygon `poly` (counter-clockwise) with every edge moved in by `d`.
fn shrink(poly: &[Point2], d: f64) -> Vec<Point2> {
    let n = poly.len();
    // Each edge's line, moved in: a point on it and its direction.
    let lines: Vec<(Point2, (f64, f64))> = (0..n)
        .filter_map(|k| {
            let (p, q) = (poly.get(k)?, poly.get((k + 1) % n)?);
            let u = (q.x - p.x, q.y - p.y);
            let len = fmath::hypot(u.0, u.1);
            let inward = (-u.1 / len, u.0 / len);
            Some((Point2::new(p.x + d * inward.0, p.y + d * inward.1), u))
        })
        .collect();
    (0..n)
        .filter_map(|k| {
            let (p, u) = *lines.get((k + n - 1) % n)?;
            let (q, w) = *lines.get(k)?;
            meet(p, u, q, w)
        })
        .collect()
}

/// Where the lines through `p` along `u` and through `q` along `w` meet; `None` when they
/// are parallel.
fn meet(p: Point2, u: (f64, f64), q: Point2, w: (f64, f64)) -> Option<Point2> {
    let den = cross(u, w);
    if den == 0.0 {
        return None;
    }
    let t = cross((q.x - p.x, q.y - p.y), w) / den;
    let x = Point2::new(p.x + t * u.0, p.y + t * u.1);
    (x.x.is_finite() && x.y.is_finite()).then_some(x)
}

/// The least `t` for which `t u` lies at least `web` outside the convex polygon `d`
/// (counter-clockwise, about the origin), by bisection on its signed distance, which grows
/// along the ray.
fn clear_along(d: &[Point2], u: (f64, f64), web: f64, hi: f64) -> f64 {
    let signed = |x: Point2| {
        let n = d.len();
        let mut inside = true;
        let mut best = f64::INFINITY;
        for k in 0..n {
            let (Some(&a), Some(&b)) = (d.get(k), d.get((k + 1) % n)) else {
                continue;
            };
            let e = (b.x - a.x, b.y - a.y);
            let ax = (x.x - a.x, x.y - a.y);
            if cross(e, ax) < 0.0 {
                inside = false;
            }
            let (_, t) = nearest_on_segment_2d(x, a, b);
            best = best.min(fmath::hypot(ax.0 - t * e.0, ax.1 - t * e.1));
        }
        if inside { -best } else { best }
    };
    let (mut lo, mut hi) = (0.0, hi);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if signed(Point2::new(mid * u.0, mid * u.1)) >= web {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

/// The lattice vectors, in pitches, of a dot grid that can be a polygon's nearest
/// neighbours: every one shorter than 2.5 pitches, one of each opposite pair.
fn grid_vectors(grid: DotGrid) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for i in -3_i32..=3 {
        for j in -3_i32..=3 {
            let (fi, fj) = (f64::from(i), f64::from(j));
            let v = match grid {
                DotGrid::Square => (fi, fj),
                DotGrid::Hexagonal => (fi * SQRT3 / 2.0, fi / 2.0 + fj),
            };
            let len = fmath::hypot(v.0, v.1);
            if len > 0.0 && len < 2.5 && (i > 0 || (i == 0 && j > 0)) {
                out.push(v);
            }
        }
    }
    out
}

/// The least pitch of `grid` that keeps every pair of copies of the convex `poly` at least
/// `web` apart: copies a lattice vector `v` apart are `web` apart exactly when `v` lies
/// `web` outside the difference body `poly - poly`.
fn polygon_pitch(poly: &[Point2], grid: DotGrid, web: f64) -> f64 {
    let diffs = poly
        .iter()
        .flat_map(|a| poly.iter().map(move |b| Point2::new(a.x - b.x, a.y - b.y)));
    let d = convex_hull(diffs, |p| p);
    let reach = d.iter().map(|q| fmath::hypot(q.x, q.y)).fold(0.0, f64::max);
    grid_vectors(grid)
        .into_iter()
        .map(|u| {
            let len = fmath::hypot(u.0, u.1);
            clear_along(&d, u, web, 2.0 * (reach + web) / len + 1.0)
        })
        .fold(0.0, f64::max)
}

impl Lattice {
    /// The lattice of `shape` cells `size` across with `web` between neighbours, turned by
    /// `angle` (radians, counter-clockwise) about `anchor`, where cell `(0, 0)` is centred.
    ///
    /// # Errors
    ///
    /// [`CellGridError::Size`], [`CellGridError::Web`], [`CellGridError::Sides`],
    /// [`CellGridError::Angle`] and [`CellGridError::Anchor`] for numbers out of range.
    pub fn new(
        shape: CellShape,
        size: f64,
        web: f64,
        angle: f64,
        anchor: Point2,
    ) -> Result<Self, CellGridError> {
        if !(size.is_finite() && size > 0.0 && size <= MAX_COORD) {
            return Err(CellGridError::Size(size));
        }
        if !(web.is_finite() && (0.0..=MAX_COORD).contains(&web)) {
            return Err(CellGridError::Web(web));
        }
        if !(angle.is_finite() && angle.abs() <= MAX_ANGLE) {
            return Err(CellGridError::Angle(angle));
        }
        if !(anchor.x.is_finite()
            && anchor.y.is_finite()
            && anchor.x.abs() <= MAX_COORD
            && anchor.y.abs() <= MAX_COORD)
        {
            return Err(CellGridError::Anchor(anchor));
        }
        let a = size / 2.0;
        let p = size + web;
        let (kind, pitch, outlines) = match shape {
            CellShape::Hexagon => (
                Kind::Hex {
                    h: p * SQRT3 / 2.0,
                    r: size / SQRT3,
                },
                p,
                vec![regular_polygon(a, 6)],
            ),
            CellShape::Square => (Kind::Square, p, vec![regular_polygon(a, 4)]),
            CellShape::Triangle => {
                let rt = a + web / 2.0;
                let up = regular_polygon(a, 3);
                let down = up.iter().map(|q| Point2::new(-q.x, -q.y)).collect();
                (
                    Kind::Triangle {
                        rt,
                        l: 2.0 * SQRT3 * rt,
                        ht: 3.0 * rt,
                    },
                    2.0 * SQRT3 * rt,
                    vec![up, down],
                )
            }
            CellShape::Circle { grid } => (Kind::Dot { grid }, p, Vec::new()),
            CellShape::Polygon { sides, grid } => {
                if !(3..=MAX_SIDES).contains(&sides) {
                    return Err(CellGridError::Sides(sides));
                }
                let poly = regular_polygon(a, sides);
                let pitch = polygon_pitch(&poly, grid, web);
                (Kind::Dot { grid }, pitch, vec![poly])
            }
        };
        let (sin, cos) = fmath::sin_cos(angle);
        Ok(Self {
            shape,
            size,
            web,
            angle,
            anchor,
            cos,
            sin,
            pitch,
            kind,
            outlines,
        })
    }

    /// The cell shape.
    #[must_use]
    pub const fn shape(&self) -> CellShape {
        self.shape
    }

    /// The cell size.
    #[must_use]
    pub const fn size(&self) -> f64 {
        self.size
    }

    /// The web.
    #[must_use]
    pub const fn web(&self) -> f64 {
        self.web
    }

    /// The angle, radians.
    #[must_use]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// The anchor: cell `(0, 0)`'s centre.
    #[must_use]
    pub const fn anchor(&self) -> Point2 {
        self.anchor
    }

    /// The distance between neighbouring centres: `size + web` for the tilings' and the
    /// circles' rows, the triangle tiling's edge `2 sqrt(3) (size + web) / 2` along a row,
    /// and for a polygon the least pitch at which every neighbour is at least the web away
    /// (exactly the web for the nearest).
    #[must_use]
    pub const fn pitch(&self) -> f64 {
        self.pitch
    }

    /// Whether the cells tile the plane with lattice lines to snap to (hexagons, squares,
    /// triangles).
    #[must_use]
    pub const fn is_tiling(&self) -> bool {
        !matches!(self.kind, Kind::Dot { .. })
    }

    /// A whole cell's area, in closed form: `n a^2 tan(pi / n)` for a regular `n`-gon of
    /// apothem `a = size / 2`, `pi a^2` for a circle.
    #[must_use]
    pub fn cell_area(&self) -> f64 {
        let a = self.size / 2.0;
        match self.shape {
            CellShape::Hexagon => 2.0 * SQRT3 * a * a,
            CellShape::Square => 4.0 * a * a,
            CellShape::Triangle => 3.0 * SQRT3 * a * a,
            CellShape::Circle { .. } => PI * a * a,
            CellShape::Polygon { sides, .. } => {
                let n = f64::from(sides);
                n * a * a * fmath::tan(PI / n)
            }
        }
    }

    /// Cell `(i, j)`'s centre in the lattice frame.
    #[allow(
        clippy::cast_precision_loss,
        reason = "lattice indices are far below 2^53"
    )]
    fn local_centre(&self, i: i64, j: i64) -> Point2 {
        let (fi, fj) = (i as f64, j as f64);
        let p = self.pitch;
        match self.kind {
            Kind::Hex { h, .. } => Point2::new(fi * h, fi * p / 2.0 + fj * p),
            Kind::Triangle { rt, l, ht } => Point2::new(
                fi * l / 2.0,
                fj * ht + if (i ^ j) & 1 == 1 { rt } else { 0.0 },
            ),
            Kind::Square
            | Kind::Dot {
                grid: DotGrid::Square,
            } => Point2::new(fi * p, fj * p),
            Kind::Dot {
                grid: DotGrid::Hexagonal,
            } => Point2::new(fi * p * SQRT3 / 2.0, fi * p / 2.0 + fj * p),
        }
    }

    fn to_world(&self, q: Point2) -> Point2 {
        Point2::new(
            self.anchor.x + self.cos * q.x - self.sin * q.y,
            self.anchor.y + self.sin * q.x + self.cos * q.y,
        )
    }

    fn to_local(&self, p: Point2) -> Point2 {
        let (x, y) = (p.x - self.anchor.x, p.y - self.anchor.y);
        Point2::new(self.cos * x + self.sin * y, -self.sin * x + self.cos * y)
    }

    fn rotate(&self, v: (f64, f64)) -> (f64, f64) {
        (
            self.cos * v.0 - self.sin * v.1,
            self.sin * v.0 + self.cos * v.1,
        )
    }

    /// Cell `(i, j)`'s centre.
    #[must_use]
    pub fn centre(&self, i: i64, j: i64) -> Point2 {
        self.to_world(self.local_centre(i, j))
    }

    fn key(&self, i: i64, j: i64) -> usize {
        match self.kind {
            Kind::Triangle { .. } => usize::from((i ^ j) & 1 == 1),
            _ => 0,
        }
    }

    /// Cell `(i, j)`'s outline in the lattice frame, about the origin; empty for a circle.
    fn local_outline(&self, i: i64, j: i64) -> &[Point2] {
        self.outlines.get(self.key(i, j)).map_or(&[], Vec::as_slice)
    }

    /// Cell `(i, j)`'s polygon (counter-clockwise), or `None` for a circle cell.
    #[must_use]
    pub fn polygon(&self, i: i64, j: i64) -> Option<Vec<Point2>> {
        let c = self.local_centre(i, j);
        let outline = self.local_outline(i, j);
        (!outline.is_empty()).then(|| {
            outline
                .iter()
                .map(|q| self.to_world(Point2::new(c.x + q.x, c.y + q.y)))
                .collect()
        })
    }

    /// Cell `(i, j)`'s boundary: its polygon's edges, or its circle, counter-clockwise.
    #[must_use]
    pub fn cell(&self, i: i64, j: i64) -> Vec<Segment> {
        self.polygon(i, j).map_or_else(
            || {
                vec![Segment::circle(
                    self.centre(i, j),
                    self.size / 2.0,
                    Sense::Forward,
                )]
            },
            |poly| polygon_segments(&poly),
        )
    }

    /// The circumradius of a cell.
    fn reach(&self) -> f64 {
        self.outlines.first().map_or(self.size / 2.0, |o| {
            o.iter().map(|q| fmath::hypot(q.x, q.y)).fold(0.0, f64::max)
        })
    }

    // --- lattice lines, in the lattice frame ---

    /// The angle between consecutive lattice directions, and how many there are before
    /// they repeat reversed.
    fn step(&self) -> (f64, usize) {
        match self.kind {
            Kind::Hex { .. } => (FRAC_PI_6, 6),
            Kind::Square => (FRAC_PI_4, 4),
            Kind::Triangle { .. } => (FRAC_PI_3, 3),
            Kind::Dot { .. } => (FRAC_PI_6, 0),
        }
    }

    /// `k` in `0..2 ndir` for a lattice-frame direction within [`ANGLE_TOL`] of `k step`.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "k is rounded and reduced into 0..2 ndir"
    )]
    fn direction_index(&self, angle: f64) -> Option<usize> {
        let (step, ndir) = self.step();
        if ndir == 0 {
            return None;
        }
        let k = (angle / step).round();
        if !(k.is_finite() && (angle - k * step).abs() <= ANGLE_TOL) {
            return None;
        }
        let m = (2 * ndir) as f64;
        Some(k.rem_euclid(m) as usize)
    }

    /// The left normal of lattice direction `k`, in the lattice frame.
    #[allow(clippy::cast_precision_loss, reason = "k < 12")]
    fn normal(&self, k: usize) -> (f64, f64) {
        let (s, c) = fmath::sin_cos(k as f64 * self.step().0);
        (-s, c)
    }

    fn family(&self, k: usize) -> Family {
        let (_, ndir) = self.step();
        let one = |period, a| Family {
            period,
            phases: [a, 0.0],
            n: 1,
        };
        let two = |period, a, b| Family {
            period,
            phases: [a, b],
            n: 2,
        };
        let base = k.checked_rem(ndir).unwrap_or(0);
        let fam = match self.kind {
            Kind::Hex { h, r } => {
                if base % 2 == 0 {
                    one(self.pitch / 2.0, 0.0)
                } else {
                    two(h, r / 2.0, -r / 2.0)
                }
            }
            Kind::Square => {
                if base % 2 == 0 {
                    two(self.pitch, self.size / 2.0, -self.size / 2.0)
                } else {
                    one(self.pitch / SQRT_2, 0.0)
                }
            }
            Kind::Triangle { rt, ht, .. } => {
                let t = if base == 1 { rt } else { -rt };
                two(ht, t - self.web / 2.0, t + self.web / 2.0)
            }
            Kind::Dot { .. } => one(self.pitch, 0.0),
        };
        if k >= ndir {
            Family {
                phases: [-fam.phases[0], -fam.phases[1]],
                ..fam
            }
        } else {
            fam
        }
    }

    /// The least lattice-line offset of direction `k` at least `c - tol`.
    fn snap_up(&self, k: usize, c: f64, tol: f64) -> f64 {
        let fam = self.family(k);
        fam.phases()
            .iter()
            .map(|&ph| ph + fam.period * ((c - ph - tol) / fam.period).ceil())
            .fold(f64::INFINITY, f64::min)
    }

    /// Whether offset `c` of direction `k` is within `tol` of a lattice line.
    fn on_line(&self, k: usize, c: f64, tol: f64) -> bool {
        let fam = self.family(k);
        fam.phases()
            .iter()
            .any(|&ph| (ph + ((c - ph) / fam.period).round() * fam.period - c).abs() <= tol)
    }

    /// The single-line pieces of cell `(i, j)` in the world: the cell cut in two by each
    /// lattice line crossing its interior, largest first (a stable sort, so equal pieces
    /// keep the lines' order).
    #[allow(
        clippy::cast_possible_truncation,
        reason = "offsets are bounded by the coordinates over the period"
    )]
    fn pieces(&self, i: i64, j: i64, tol: f64) -> Vec<Vec<Point2>> {
        let (_, ndir) = self.step();
        let c = self.local_centre(i, j);
        let outline = self.local_outline(i, j);
        let mut out = Vec::new();
        for k in 0..ndir {
            let n = self.normal(k);
            let fam = self.family(k);
            let (lo, hi) = outline
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), q| {
                    let t = n.0 * q.x + n.1 * q.y;
                    (l.min(t), h.max(t))
                });
            let base = n.0 * c.x + n.1 * c.y;
            for &ph in fam.phases() {
                let first = ((base + lo - ph) / fam.period).ceil() as i64;
                let last = ((base + hi - ph) / fam.period).floor() as i64;
                for m in first..=last {
                    #[allow(clippy::cast_precision_loss, reason = "m is a small index")]
                    let rel = ph + m as f64 * fam.period - base;
                    if rel > lo + tol && rel < hi - tol {
                        for part in [
                            clip_halfplane(outline, n, rel),
                            clip_halfplane(outline, (-n.0, -n.1), -rel),
                        ] {
                            // A line through a vertex leaves that vertex twice (once as a
                            // corner, once as the crossing): keep one.
                            let part = drop_near_repeats(part, tol);
                            if part.len() >= 3 {
                                out.push(part);
                            }
                        }
                    }
                }
            }
        }
        out.sort_by(|a, b| signed_area(b).total_cmp(&signed_area(a)));
        out.into_iter()
            .map(|part| {
                part.iter()
                    .map(|q| self.to_world(Point2::new(c.x + q.x, c.y + q.y)))
                    .collect()
            })
            .collect()
    }
}

/// `poly` without a point within `tol` of the one kept before it (cyclically).
fn drop_near_repeats(poly: Vec<Point2>, tol: f64) -> Vec<Point2> {
    let mut out: Vec<Point2> = Vec::with_capacity(poly.len());
    for q in poly {
        if out
            .last()
            .is_none_or(|l| fmath::hypot(q.x - l.x, q.y - l.y) > tol)
        {
            out.push(q);
        }
    }
    while out.len() > 1
        && matches!((out.first(), out.last()), (Some(a), Some(b)) if fmath::hypot(a.x - b.x, a.y - b.y) <= tol)
    {
        out.pop();
    }
    out
}

/// The distance from `p` to the segment `a`-`b`.
fn point_segment_gap(p: Point2, a: Point2, b: Point2) -> f64 {
    segment_point_distance_2d(a, b, p).0
}

/// The distance from `p` to the boundary of the convex counter-clockwise polygon `poly`,
/// and whether `p` is inside it.
fn point_polygon_gap(poly: &[Point2], p: Point2) -> (f64, bool) {
    let n = poly.len();
    let mut gap = f64::INFINITY;
    let mut inside = true;
    for k in 0..n {
        let (Some(&a), Some(&b)) = (poly.get(k), poly.get((k + 1) % n)) else {
            continue;
        };
        gap = gap.min(point_segment_gap(p, a, b));
        inside &= cross((b.x - a.x, b.y - a.y), (p.x - a.x, p.y - a.y)) >= 0.0;
    }
    (gap, inside)
}

/// Whether the segments `a`-`b` and `c`-`d` cross or touch, decided exactly ([`orient2d`]): the
/// ends of each lie strictly on either side of the other's line, or an end of one lies on the
/// other. Two that lie apart on one line do not meet.
fn segments_meet(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let splits = |p: Point2, q: Point2, r: Point2, s: Point2| {
        let side = orient2d(p, q, r);
        side.is_ne() && orient2d(p, q, s) == side.reverse()
    };
    let within = |p: f64, q: f64, r: f64| p.min(q) <= r && r <= p.max(q);
    let holds = |p: Point2, q: Point2, r: Point2| {
        within(p.x, q.x, r.x) && within(p.y, q.y, r.y) && orient2d(p, q, r).is_eq()
    };
    (splits(a, b, c, d) && splits(c, d, a, b))
        || holds(a, b, c)
        || holds(a, b, d)
        || holds(c, d, a)
        || holds(c, d, b)
}

/// The distance between the segment `a`-`b` and the convex counter-clockwise polygon
/// `poly`: zero when they meet or `a` is inside. Apart from that it is the least distance of an
/// end of one from the other, rounded: by more than a fine resolution where a segment is very long,
/// which is why a touch is not left to it.
fn segment_polygon_gap(poly: &[Point2], a: Point2, b: Point2) -> f64 {
    let n = poly.len();
    if point_polygon_gap(poly, a).1 {
        return 0.0;
    }
    let mut gap = point_polygon_gap(poly, a)
        .0
        .min(point_polygon_gap(poly, b).0);
    for k in 0..n {
        let (Some(&c), Some(&d)) = (poly.get(k), poly.get((k + 1) % n)) else {
            continue;
        };
        if segments_meet(a, b, c, d) {
            return 0.0;
        }
        gap = gap.min(point_segment_gap(c, a, b));
    }
    gap
}

/// What one straight boundary edge does to a convex cell.
enum LineTrim {
    /// The cell is on the field's side.
    All,
    /// The cell is off the field's side.
    Nothing,
    /// The part of the cell on the field's side, counter-clockwise.
    Piece(Vec<Point2>),
}

/// The convex counter-clockwise polygon `poly` cut by the line `a`-`b`, keeping the left
/// side (the field's). `None` when a vertex lies in the band between "on the line"
/// (within half the resolution) and "off it" (beyond `band`), where the general
/// Boolean decides what the resolution makes of it.
fn trim_by_line(poly: &[Point2], a: Point2, b: Point2, zone: f64, band: f64) -> Option<LineTrim> {
    let len = fmath::hypot(b.x - a.x, b.y - a.y);
    if len <= 0.0 {
        return None;
    }
    let d = ((b.x - a.x) / len, (b.y - a.y) / len);
    let n = poly.len();
    let mut dist = Vec::with_capacity(n);
    let (mut ins, mut outs) = (0usize, 0usize);
    for q in poly {
        let s = cross(d, (q.x - a.x, q.y - a.y));
        if s > band {
            ins += 1;
        } else if s < -band {
            outs += 1;
        } else if s.abs() > 0.5 * zone {
            return None;
        }
        dist.push(s);
    }
    if outs == 0 {
        return Some(LineTrim::All);
    }
    if ins == 0 {
        return Some(LineTrim::Nothing);
    }
    let mut out = Vec::with_capacity(n + 2);
    for k in 0..n {
        let (Some(&p), Some(&q), Some(&sp), Some(&sq)) = (
            poly.get(k),
            poly.get((k + 1) % n),
            dist.get(k),
            dist.get((k + 1) % n),
        ) else {
            continue;
        };
        if sp >= -band {
            out.push(p);
        }
        if (sp > band && sq < -band) || (sp < -band && sq > band) {
            let t = sp / (sp - sq);
            out.push(Point2::new(p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)));
        }
    }
    let len = out.len();
    (len >= 3 && drop_near_repeats(out.clone(), zone).len() == len).then_some(LineTrim::Piece(out))
}

fn polygon_segments(poly: &[Point2]) -> Vec<Segment> {
    let n = poly.len();
    (0..n)
        .filter_map(|k| Some(Segment::line(*poly.get(k)?, *poly.get((k + 1) % n)?)))
        .collect()
}

/// How a planned cell came out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CellKind {
    /// The whole cell.
    Whole,
    /// A snapped cell cut exactly along lattice lines: a union of its tiles.
    Exact,
    /// A snapped cell another boundary reaches: its largest single-line piece clear of it.
    Fallback,
    /// A cell trimmed to the field.
    Free,
}

/// One planned cell.
#[derive(Debug, Clone, PartialEq)]
pub struct Cell {
    /// Its lattice index.
    pub i: i64,
    /// Its lattice index.
    pub j: i64,
    /// How it came out.
    pub kind: CellKind,
    /// The lattice cell's centre (also for a piece).
    pub centre: Point2,
    /// What is kept of it: one region for a whole cell or a fallback piece, the trim's
    /// regions otherwise.
    pub regions: Vec<Region>,
    /// The kept area.
    pub area: f64,
}

/// Why a loop was not snapped and stays as drawn.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SnapRefusal {
    /// It has an arc, a circle, an ellipse arc or a cubic.
    Curved,
    /// Two of its edges would cross over, or it narrows to nothing.
    Collapses,
    /// It would turn the other way round.
    Flips,
    /// The snapped loops are no region together.
    NotRegion(PlanarError),
}

/// Something the plan did that the caller may want to tell the user.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Note {
    /// A loop asked to snap is kept as drawn (a region whose snapped loops are no region
    /// is kept as drawn whole, `in_loop` its outer loop).
    NotSnapped {
        /// The region, by its index in the field.
        region: usize,
        /// The loop.
        in_loop: LoopId,
        /// Why.
        why: SnapRefusal,
    },
    /// A snap clip on a circle or polygon lattice, which has no lines: it acts as whole.
    SnapActsAsWhole,
}

/// The plan: the cells kept, in lattice order (`i`, then `j`), and the notes.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Plan {
    /// The cells.
    pub cells: Vec<Cell>,
    /// The notes.
    pub notes: Vec<Note>,
}

impl Plan {
    /// The whole cells.
    #[must_use]
    pub fn whole(&self) -> usize {
        self.count(CellKind::Whole)
    }

    /// The cells cut along lattice lines or trimmed to the field.
    #[must_use]
    pub fn partial(&self) -> usize {
        self.count(CellKind::Exact) + self.count(CellKind::Free)
    }

    /// The fallback pieces.
    #[must_use]
    pub fn fallback(&self) -> usize {
        self.count(CellKind::Fallback)
    }

    /// The cells of one kind.
    #[must_use]
    pub fn count(&self, kind: CellKind) -> usize {
        self.cells.iter().filter(|c| c.kind == kind).count()
    }

    /// The kept area of every cell.
    #[must_use]
    pub fn open_area(&self) -> f64 {
        self.cells.iter().map(|c| c.area).sum()
    }
}

/// Distance, in resolutions, within which a cell corner and a boundary line are decided by the
/// general Boolean rather than by a plain cut.
const LINE_BAND_ZONES: f64 = 8.0;

/// One boundary segment of the working field.
struct Edge {
    shape: Shape,
    start: Point2,
    /// The end of a line; `None` for a curve.
    end: Option<Point2>,
    keepout: bool,
    /// A line along a lattice line.
    on_lattice: bool,
}

/// What a cell's test against the boundary found.
#[derive(Default)]
struct Hits {
    field: bool,
    keepout: bool,
    off_lattice: bool,
}

impl Hits {
    const fn any(&self) -> bool {
        self.field || self.keepout
    }
}

fn check_clip(c: Clip) -> Result<(), CellGridError> {
    match c {
        Clip::Whole { margin } if !(margin.is_finite() && (0.0..=MAX_COORD).contains(&margin)) => {
            Err(CellGridError::Margin(margin))
        }
        Clip::Snap { inset } if inset > MAX_INSET => Err(CellGridError::Inset(inset)),
        _ => Ok(()),
    }
}

/// Lays `lattice` over `field` and settles each cell by `clips` (see the module docs).
///
/// Deterministic: the cells come in lattice order and every test is certified.
///
/// # Errors
///
/// [`CellGridError::Margin`] and [`CellGridError::Inset`] for clips out of range;
/// [`CellGridError::SizeUnderResolution`] for cells too small for `res`;
/// [`CellGridError::Resolution`] for a region at another resolution;
/// [`CellGridError::Exhausted`] when the cells the field reaches exceed the budget (before
/// any is planned) or the trims do; [`CellGridError::Stopped`];
/// [`CellGridError::Boolean`] when a trim fails ([`RegionBooleanError::GeneralCurve`] for a
/// [`Clip::Free`] or snapped cell over an ellipse arc or a cubic).
pub fn plan(
    field: &[Region],
    lattice: &Lattice,
    clips: Clips,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, CellGridError> {
    check_clip(clips.field)?;
    check_clip(clips.keepout)?;
    let zone = res.zone().mm();
    if lattice.size < MIN_SIZE_ZONES * zone {
        return Err(CellGridError::SizeUnderResolution {
            size: lattice.size,
            zone,
        });
    }
    if let Some(region) = field.iter().position(|r| r.resolution() != res) {
        return Err(CellGridError::Resolution { region });
    }
    let mut notes = Vec::new();
    let mut clips = clips;
    if !lattice.is_tiling() {
        for c in [&mut clips.field, &mut clips.keepout] {
            if matches!(c, Clip::Snap { .. }) {
                *c = Clip::WHOLE;
                if notes.is_empty() {
                    notes.push(Note::SnapActsAsWhole);
                }
            }
        }
    }
    let work: Vec<Region> = field
        .iter()
        .enumerate()
        .map(|(n, r)| snap_region(n, r, lattice, clips, res, &mut notes))
        .collect();
    let edges = edges_of(&work, lattice, zone);
    if edges.is_empty() {
        return Ok(Plan {
            cells: Vec::new(),
            notes,
        });
    }
    let boxes: Vec<Extent2d> = edges
        .iter()
        .filter_map(|e| {
            let b = e.shape.bbox(zone);
            Extent2d::from_bounds(b[0], b[2], b[1], b[3])
        })
        .collect();
    let tree = BoxTree::new(&boxes);
    let margin = |c: Clip| match c {
        Clip::Whole { margin } => margin,
        _ => 0.0,
    };
    let grow = lattice.reach() + margin(clips.field).max(margin(clips.keepout)) + 4.0 * zone;
    let range = index_range(lattice, &boxes, grow);
    budget
        .charge(range.count)
        .map_err(CellGridError::Exhausted)?;
    let refs: Vec<&Region> = work.iter().collect();
    let mut planner = Planner {
        lattice,
        clips,
        res,
        zone,
        edges: &edges,
        tree: &tree,
        space: Overlaps::new(),
        field: &refs,
        budget,
        stop,
        checked: [false; 2],
    };
    let mut cells = Vec::new();
    for i in range.i.0..=range.i.1 {
        stop.check().map_err(|_| CellGridError::Stopped)?;
        let mut prev: Option<(Point2, bool)> = None;
        let (jlo, jhi) = range.j_for(lattice, i);
        for j in jlo..=jhi {
            let local = lattice.local_centre(i, j);
            if local.x < range.local[0]
                || local.x > range.local[1]
                || local.y < range.local[2]
                || local.y > range.local[3]
            {
                continue;
            }
            let (cell, inside) = planner.settle(i, j, prev)?;
            prev = inside.map(|v| (lattice.centre(i, j), v));
            cells.extend(cell);
        }
    }
    Ok(Plan { cells, notes })
}

struct IndexRange {
    i: (i64, i64),
    /// The field's box in the lattice frame, grown by the reach: `[ulo, uhi, vlo, vhi]`.
    local: [f64; 4],
    count: u64,
}

impl IndexRange {
    #[allow(
        clippy::cast_possible_truncation,
        reason = "bounded by the charged count"
    )]
    #[allow(
        clippy::cast_precision_loss,
        reason = "lattice indices are far below 2^53"
    )]
    fn j_for(&self, lattice: &Lattice, i: i64) -> (i64, i64) {
        let [_, _, vlo, vhi] = self.local;
        let p = lattice.pitch;
        match lattice.kind {
            Kind::Hex { .. }
            | Kind::Dot {
                grid: DotGrid::Hexagonal,
            } => {
                let off = i as f64 * p / 2.0;
                (
                    ((vlo - off) / p).ceil() as i64,
                    ((vhi - off) / p).floor() as i64,
                )
            }
            Kind::Triangle { rt, ht, .. } => {
                (((vlo - rt) / ht).ceil() as i64, (vhi / ht).floor() as i64)
            }
            Kind::Square
            | Kind::Dot {
                grid: DotGrid::Square,
            } => ((vlo / p).ceil() as i64, (vhi / p).floor() as i64),
        }
    }
}

/// The cells whose centres lie in the field's box, in the lattice frame, grown by `grow`.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the count saturates; the indices are bounded by it before use"
)]
fn index_range(lattice: &Lattice, boxes: &[Extent2d], grow: f64) -> IndexRange {
    let mut b = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for e in boxes {
        let (lo, hi) = (e.min(), e.max());
        for (x, y) in [(lo.x, lo.y), (hi.x, lo.y), (lo.x, hi.y), (hi.x, hi.y)] {
            let q = lattice.to_local(Point2::new(x, y));
            b = [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)];
        }
    }
    let local = [b[0] - grow, b[1] + grow, b[2] - grow, b[3] + grow];
    let (dx, dy) = match lattice.kind {
        Kind::Hex { h, .. } => (h, lattice.pitch),
        Kind::Dot {
            grid: DotGrid::Hexagonal,
        } => (lattice.pitch * SQRT3 / 2.0, lattice.pitch),
        Kind::Triangle { l, ht, .. } => (l / 2.0, ht),
        Kind::Square
        | Kind::Dot {
            grid: DotGrid::Square,
        } => (lattice.pitch, lattice.pitch),
    };
    let ni = ((local[1] - local[0]) / dx).floor() + 1.0;
    let nj = ((local[3] - local[2]) / dy).floor() + 2.0;
    let estimate = ni * nj;
    let count = if estimate.is_finite() && estimate < 1.8e19 {
        estimate.max(0.0) as u64
    } else {
        u64::MAX
    };
    IndexRange {
        i: (
            (local[0] / dx).ceil() as i64,
            (local[1] / dx).floor() as i64,
        ),
        local,
        count,
    }
}

/// The working field's boundary segments, each marked by its loop kind and whether it lies
/// on a lattice line.
fn edges_of(work: &[Region], lattice: &Lattice, zone: f64) -> Vec<Edge> {
    let mut out = Vec::new();
    for r in work {
        let loops = core::iter::once((r.outer(), false)).chain(r.holes().iter().map(|h| (h, true)));
        for (l, keepout) in loops {
            for s in l.segments() {
                let on_lattice = match *s {
                    Segment::Line { start, end } => {
                        line_on_lattice(lattice, start, end, zone).is_some_and(|(_, _, on)| on)
                    }
                    _ => false,
                };
                out.push(Edge {
                    shape: Shape::new(s),
                    start: s.start(),
                    end: match *s {
                        Segment::Line { end, .. } => Some(end),
                        _ => None,
                    },
                    keepout,
                    on_lattice,
                });
            }
        }
    }
    out
}

/// A line's lattice direction `k`, its offset along that direction's normal from the
/// anchor, and whether it lies on a lattice line; `None` off the lattice directions.
fn line_on_lattice(
    lattice: &Lattice,
    start: Point2,
    end: Point2,
    zone: f64,
) -> Option<(usize, f64, bool)> {
    let d = (end.x - start.x, end.y - start.y);
    let k = lattice.direction_index(fmath::atan2(d.1, d.0) - lattice.angle)?;
    let n = lattice.rotate(lattice.normal(k));
    let mid = Point2::new(
        0.5 * (start.x + end.x) - lattice.anchor.x,
        0.5 * (start.y + end.y) - lattice.anchor.y,
    );
    let c = n.0 * mid.x + n.1 * mid.y;
    Some((k, c, lattice.on_line(k, c, zone)))
}

/// The region with its snapping loops snapped, or as drawn (with a note) where they cannot.
fn snap_region(
    n: usize,
    r: &Region,
    lattice: &Lattice,
    clips: Clips,
    res: Resolution,
    notes: &mut Vec<Note>,
) -> Region {
    let zone = res.zone().mm();
    let mut changed = false;
    let mut take = |segs: &[Segment], clip: Clip, in_loop: LoopId, notes: &mut Vec<Note>| {
        let Clip::Snap { inset } = clip else {
            return segs.to_vec();
        };
        match snap_loop(segs, lattice, inset, zone) {
            Ok(s) => {
                changed |= s != segs;
                s
            }
            Err(why) => {
                notes.push(Note::NotSnapped {
                    region: n,
                    in_loop,
                    why,
                });
                segs.to_vec()
            }
        }
    };
    let outer = take(r.outer().segments(), clips.field, LoopId::Outer, notes);
    let holes: Vec<Vec<Segment>> = r
        .holes()
        .iter()
        .enumerate()
        .map(|(h, l)| take(l.segments(), clips.keepout, LoopId::Hole(h), notes))
        .collect();
    if !changed {
        return r.clone();
    }
    match Region::new(outer, holes, res) {
        Ok(s) => s,
        Err(e) => {
            notes.push(Note::NotSnapped {
                region: n,
                in_loop: LoopId::Outer,
                why: SnapRefusal::NotRegion(e),
            });
            r.clone()
        }
    }
}

/// A loop edge's line while snapping: a point on it, its direction, and its original
/// direction.
#[derive(Clone, Copy)]
struct Carrier {
    at: Point2,
    dir: (f64, f64),
    /// The lattice direction and snapped offset, for merging edges onto one line.
    line: Option<(usize, f64)>,
}

/// The loop `segs` (material on its left) with every straight edge along a lattice
/// direction moved onto the nearest lattice line on the material's side, then `inset`
/// lines further; edges off the lattice directions keep their lines. Each vertex is where
/// its two edges' lines meet; an edge that shrinks to nothing goes, and its neighbours
/// meet instead.
fn snap_loop(
    segs: &[Segment],
    lattice: &Lattice,
    inset: u32,
    zone: f64,
) -> Result<Vec<Segment>, SnapRefusal> {
    let mut edges = Vec::with_capacity(segs.len());
    for s in segs {
        let Segment::Line { start, end } = *s else {
            return Err(SnapRefusal::Curved);
        };
        let dir = (end.x - start.x, end.y - start.y);
        let carrier = match line_on_lattice(lattice, start, end, zone) {
            Some((k, c, _)) => {
                let mut c = lattice.snap_up(k, c, zone);
                for _ in 0..inset {
                    c = lattice.snap_up(k, c + 3.0 * zone, zone);
                }
                let n = lattice.rotate(lattice.normal(k));
                Carrier {
                    at: Point2::new(lattice.anchor.x + c * n.0, lattice.anchor.y + c * n.1),
                    // The normal is the direction turned a quarter turn counter-clockwise.
                    dir: (n.1, -n.0),
                    line: Some((k, c)),
                }
            }
            None => Carrier {
                at: start,
                dir,
                line: None,
            },
        };
        edges.push((carrier, dir));
    }
    for _ in 0..=segs.len() {
        merge_same_lines(&mut edges, zone);
        let n = edges.len();
        if n < 3 {
            return Err(SnapRefusal::Collapses);
        }
        let mut verts = Vec::with_capacity(n);
        for k in 0..n {
            let (Some(a), Some(b)) = (edges.get((k + n - 1) % n), edges.get(k)) else {
                return Err(SnapRefusal::Collapses);
            };
            verts.push(meet(a.0.at, a.0.dir, b.0.at, b.0.dir).ok_or(SnapRefusal::Collapses)?);
        }
        let mut vanished = None;
        for k in 0..n {
            let (Some(p), Some(q), Some(e)) = (verts.get(k), verts.get((k + 1) % n), edges.get(k))
            else {
                return Err(SnapRefusal::Collapses);
            };
            let d = (q.x - p.x, q.y - p.y);
            if fmath::hypot(d.0, d.1) <= zone {
                vanished = Some(k);
                break;
            }
            if d.0 * e.1.0 + d.1 * e.1.1 < 0.0 {
                return Err(SnapRefusal::Collapses);
            }
        }
        if let Some(k) = vanished {
            edges.remove(k);
            continue;
        }
        let out = polygon_segments(&verts);
        if (signed_area(&verts) > 0.0) != (crate::winding::signed_area(segs).0 > 0.0) {
            return Err(SnapRefusal::Flips);
        }
        return Ok(out);
    }
    Err(SnapRefusal::Collapses)
}

/// Merges neighbouring edges snapped onto one lattice line, round the ring.
fn merge_same_lines(edges: &mut Vec<(Carrier, (f64, f64))>, zone: f64) {
    let same = |a: &Carrier, b: &Carrier| match (a.line, b.line) {
        (Some((ka, ca)), Some((kb, cb))) => ka == kb && (ca - cb).abs() <= zone,
        _ => false,
    };
    let mut k = 0;
    while edges.len() > 1 && k < edges.len() {
        let next = (k + 1) % edges.len();
        let (Some(a), Some(b)) = (edges.get(k), edges.get(next)) else {
            break;
        };
        if same(&a.0, &b.0) {
            edges.remove(next);
            if next < k {
                k -= 1;
            }
        } else {
            k += 1;
        }
    }
}

struct Planner<'a> {
    lattice: &'a Lattice,
    clips: Clips,
    res: Resolution,
    zone: f64,
    edges: &'a [Edge],
    tree: &'a BoxTree<Extent2d>,
    space: Overlaps,
    field: &'a [&'a Region],
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// Whether a cell of each outline (the up and down triangles; one for the rest) has
    /// been checked by [`Region::new`].
    checked: [bool; 2],
}

/// What a boundary test is run against: a polygon or a circle.
enum Probe {
    Polygon(Vec<Point2>),
    Circle(Point2, f64),
}

impl Probe {
    fn segments(&self) -> Vec<Segment> {
        match self {
            Self::Polygon(p) => polygon_segments(p),
            Self::Circle(c, r) => vec![Segment::circle(*c, *r, Sense::Forward)],
        }
    }

    fn contains(&self, x: Point2) -> bool {
        match self {
            Self::Polygon(p) => {
                let n = p.len();
                (0..n).all(|k| match (p.get(k), p.get((k + 1) % n)) {
                    (Some(a), Some(b)) => {
                        cross((b.x - a.x, b.y - a.y), (x.x - a.x, x.y - a.y)) >= 0.0
                    }
                    _ => true,
                })
            }
            Self::Circle(c, r) => fmath::hypot(x.x - c.x, x.y - c.y) <= *r,
        }
    }

    fn bbox(&self) -> [f64; 4] {
        match self {
            Self::Polygon(p) => Self::bbox_of(p),
            Self::Circle(c, r) => [c.x - r, c.x + r, c.y - r, c.y + r],
        }
    }

    /// `[xmin, xmax, ymin, ymax]` of `p`.
    fn bbox_of(p: &[Point2]) -> [f64; 4] {
        p.iter().fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
        )
    }
}

impl Planner<'_> {
    /// The probes of a cell outline for the field's loops and the keep-outs: the outline
    /// itself with the margin as the tolerance, or with no margin the outline shrunk by
    /// twice the resolution, the tolerance the resolution.
    fn probes(&self, poly: Option<&[Point2]>, centre: Point2) -> [(Probe, f64); 2] {
        let make = |clip: Clip| {
            let margin = match clip {
                Clip::Whole { margin } => margin,
                _ => 0.0,
            };
            let (d, tol) = if margin > 0.0 {
                (0.0, margin.max(self.zone))
            } else {
                (2.0 * self.zone, self.zone)
            };
            let probe = match poly {
                Some(p) => Probe::Polygon(if d > 0.0 { shrink(p, d) } else { p.to_vec() }),
                None => Probe::Circle(centre, self.lattice.size / 2.0 - d),
            };
            (probe, tol)
        };
        [make(self.clips.field), make(self.clips.keepout)]
    }

    /// Whether a boundary segment's box comes near the cell's box: the probes lie in the
    /// cell and reach at most `max(margin, resolution)` beyond it, so a cell with no
    /// segment within that (plus the resolution, as [`Self::hits`] pads) has no hit and
    /// needs no probe built. Most cells of a large field are such.
    fn near_boundary(&mut self, poly: Option<&[Point2]>, centre: Point2) -> bool {
        let b = poly.map_or_else(
            || {
                let r = self.lattice.size / 2.0;
                [centre.x - r, centre.x + r, centre.y - r, centre.y + r]
            },
            Probe::bbox_of,
        );
        let margin = |c: Clip| match c {
            Clip::Whole { margin } => margin,
            _ => 0.0,
        };
        let pad = margin(self.clips.field)
            .max(margin(self.clips.keepout))
            .max(self.zone)
            + self.zone;
        Extent2d::from_bounds(b[0], b[2], b[1], b[3]).is_none_or(|q| {
            !self
                .tree
                .overlapping_in(&q, pad, &mut self.space)
                .is_empty()
        })
    }

    /// The boundary segments that reach the probes.
    fn hits(&mut self, probes: &[(Probe, f64); 2]) -> Hits {
        let mut hits = Hits::default();
        let [b0, b1] = [probes[0].0.bbox(), probes[1].0.bbox()];
        let pad = probes[0].1.max(probes[1].1) + self.zone;
        let Some(q) = Extent2d::from_bounds(
            b0[0].min(b1[0]),
            b0[2].min(b1[2]),
            b0[1].max(b1[1]),
            b0[3].max(b1[3]),
        ) else {
            hits.field = true;
            hits.off_lattice = true;
            return hits;
        };
        let mut shapes: Option<[Vec<Shape>; 2]> = None;
        for &e in self.tree.overlapping_in(&q, pad, &mut self.space) {
            let Some(edge) = self.edges.get(e) else {
                continue;
            };
            let which = usize::from(edge.keepout);
            // A line clearly apart from a convex polygon probe, or clearly meeting it,
            // needs no contact test (the margins are far wider than rounding).
            let mut reached = None;
            if let (Some((Probe::Polygon(poly), tol)), Some(end)) = (probes.get(which), edge.end)
                && poly.len() >= 3
            {
                let gap = segment_polygon_gap(poly, edge.start, end);
                if gap > 2.0 * *tol {
                    continue;
                }
                if gap <= 0.5 * *tol {
                    reached = Some(true);
                }
            }
            if reached == Some(true) {
                if edge.keepout {
                    hits.keepout = true;
                } else {
                    hits.field = true;
                }
                hits.off_lattice |= !edge.on_lattice;
                continue;
            }
            let shapes = shapes.get_or_insert_with(|| {
                [
                    probes[0].0.segments().iter().map(Shape::new).collect(),
                    probes[1].0.segments().iter().map(Shape::new).collect(),
                ]
            });
            let (Some((probe, tol)), Some(sh)) = (probes.get(which), shapes.get(which)) else {
                continue;
            };
            let reached = probe.contains(edge.start)
                || sh
                    .iter()
                    .any(|s| contact(s, &edge.shape, &[], &Zone::sharp(*tol)) != Contact::Apart);
            if reached {
                if edge.keepout {
                    hits.keepout = true;
                } else {
                    hits.field = true;
                }
                hits.off_lattice |= !edge.on_lattice;
            }
        }
        hits
    }

    /// Whether `p` lies in the field.
    fn inside(&self, p: Point2) -> Result<bool, CellGridError> {
        for r in self.field {
            if r.classify(p).map_err(CellGridError::Classify)? == Place::Inside {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the segment from `a` to `b` is proved clear of the boundary.
    fn link_clear(&mut self, a: Point2, b: Point2) -> bool {
        let Some(q) = Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
        else {
            return false;
        };
        let link = Shape::new(&Segment::line(a, b));
        let zone = self.zone;
        let edges = self.edges;
        self.tree
            .overlapping_in(&q, zone, &mut self.space)
            .iter()
            .all(|&e| {
                edges.get(e).is_some_and(|edge| {
                    contact(&link, &edge.shape, &[], &Zone::sharp(zone)) == Contact::Apart
                })
            })
    }

    fn region(&self, segs: Vec<Segment>) -> Result<Region, CellGridError> {
        Region::new(segs, Vec::new(), self.res).map_err(CellGridError::Cell)
    }

    /// Cell `(i, j)` as a region. The first cell of each outline is checked in full; the
    /// rest are the same outline moved by a lattice vector (rotation and size are shared),
    /// so they are valid too and are built without the check, which costs more than the
    /// rest of a whole cell's planning. The first cell lies near the others (in the field's
    /// box), so the rounding of a move is the same order for all of them.
    fn cell_region(&mut self, i: i64, j: i64) -> Result<Region, CellGridError> {
        let segs = self.lattice.cell(i, j);
        let key = self.lattice.key(i, j).min(1);
        match self.checked.get_mut(key) {
            Some(true) => Ok(Region::proved(segs, self.res)),
            Some(done) => {
                *done = true;
                self.region(segs)
            }
            None => self.region(segs),
        }
    }

    /// Cell `(i, j)`: what is kept of it, and for a cell clear of the boundary whether its
    /// centre is in the field (for the next cell's reuse).
    fn settle(
        &mut self,
        i: i64,
        j: i64,
        prev: Option<(Point2, bool)>,
    ) -> Result<(Option<Cell>, Option<bool>), CellGridError> {
        let lattice = self.lattice;
        let centre = lattice.centre(i, j);
        let poly = lattice.polygon(i, j);
        let hits = if self.near_boundary(poly.as_deref(), centre) {
            let probes = self.probes(poly.as_deref(), centre);
            self.hits(&probes)
        } else {
            Hits::default()
        };
        let whole = |me: &mut Self| -> Result<Cell, CellGridError> {
            Ok(Cell {
                i,
                j,
                kind: CellKind::Whole,
                centre,
                regions: vec![me.cell_region(i, j)?],
                area: lattice.cell_area(),
            })
        };
        if !hits.any() {
            let inside = match prev {
                Some((p, v)) if self.link_clear(p, centre) => v,
                _ => self.inside(centre)?,
            };
            let cell = if inside { Some(whole(self)?) } else { None };
            return Ok((cell, Some(inside)));
        }
        let clip = match (hits.field, hits.keepout) {
            (true, true) => {
                if self.clips.field.strictness() >= self.clips.keepout.strictness() {
                    self.clips.field
                } else {
                    self.clips.keepout
                }
            }
            (true, false) => self.clips.field,
            _ => self.clips.keepout,
        };
        let cell = match clip {
            Clip::Whole { .. } => None,
            Clip::Free => self.trim(i, j, centre, CellKind::Free)?,
            Clip::Snap { .. } if !hits.off_lattice => self.trim(i, j, centre, CellKind::Exact)?,
            Clip::Snap { .. } => self.fallback(i, j, centre)?,
        };
        Ok((cell, None))
    }

    /// The cell trimmed to the field; the whole cell when nothing is trimmed away.
    fn trim(
        &mut self,
        i: i64,
        j: i64,
        centre: Point2,
        kind: CellKind,
    ) -> Result<Option<Cell>, CellGridError> {
        let full = self.lattice.cell_area();
        let (regions, area) = match self.one_line(i, j) {
            Some(LineTrim::All) => {
                return Ok(Some(Cell {
                    i,
                    j,
                    kind: CellKind::Whole,
                    centre,
                    regions: vec![self.cell_region(i, j)?],
                    area: full,
                }));
            }
            Some(LineTrim::Nothing) => return Ok(None),
            Some(LineTrim::Piece(piece)) => {
                let area = signed_area(&piece);
                (
                    vec![Region::proved(polygon_segments(&piece), self.res)],
                    area,
                )
            }
            None => {
                let cell = self.cell_region(i, j)?;
                let pieces = boolean(
                    &[&cell],
                    self.field,
                    RegionOp::Intersect,
                    self.res,
                    self.budget,
                    self.stop,
                )?;
                if pieces.is_empty() {
                    return Ok(None);
                }
                let area: f64 = pieces.iter().map(|p| p.region.area()).sum();
                (pieces.into_iter().map(|p| p.region).collect(), area)
            }
        };
        let kind = if (full - area).abs() <= 1e-9 * full {
            CellKind::Whole
        } else {
            kind
        };
        Ok(Some(Cell {
            i,
            j,
            kind,
            centre,
            regions,
            area,
        }))
    }

    /// What the field's one straight edge near polygon cell `(i, j)` makes of it, when the
    /// cell has exactly one edge reaching it, that edge is a line running past the cell on
    /// both ends, and the cell's corners are clear of the line (or on it) at the
    /// resolution: the cell is then cut by one line, with no Boolean. `None` for a circle
    /// cell, a curved edge, a corner of the field, several edges or a corner the
    /// resolution would decide.
    fn one_line(&mut self, i: i64, j: i64) -> Option<LineTrim> {
        let poly = self.lattice.polygon(i, j)?;
        let b = Probe::bbox_of(&poly);
        let q = Extent2d::from_bounds(b[0], b[2], b[1], b[3])?;
        let band = LINE_BAND_ZONES * self.zone;
        let edges = self.edges;
        let mut found: Option<(Point2, Point2)> = None;
        for &e in self.tree.overlapping_in(&q, band, &mut self.space) {
            let edge = edges.get(e)?;
            let end = edge.end?;
            if segment_polygon_gap(&poly, edge.start, end) > band {
                continue;
            }
            if found.replace((edge.start, end)).is_some() {
                return None;
            }
        }
        let (a, c) = found?;
        for p in [a, c] {
            let (gap, inside) = point_polygon_gap(&poly, p);
            if inside || gap <= band {
                return None;
            }
        }
        trim_by_line(&poly, a, c, self.zone, band)
    }

    /// The largest single-line piece of the cell clear of the boundary and in the field.
    fn fallback(&mut self, i: i64, j: i64, centre: Point2) -> Result<Option<Cell>, CellGridError> {
        for piece in self.lattice.pieces(i, j, self.zone) {
            let shrunk = shrink(&piece, 2.0 * self.zone);
            let probes = [
                (Probe::Polygon(shrunk.clone()), self.zone),
                (Probe::Polygon(shrunk), self.zone),
            ];
            if self.hits(&probes).any() {
                continue;
            }
            let twice = 2.0 * signed_area(&piece);
            let n = piece.len();
            #[allow(clippy::cast_precision_loss, reason = "a handful of vertices")]
            let mid = piece.iter().fold(Point2::new(0.0, 0.0), |m, q| {
                Point2::new(m.x + q.x / n as f64, m.y + q.y / n as f64)
            });
            if !self.inside(mid)? {
                continue;
            }
            return Ok(Some(Cell {
                i,
                j,
                kind: CellKind::Fallback,
                centre,
                regions: vec![self.region(polygon_segments(&piece))?],
                area: twice / 2.0,
            }));
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A square of side 5 and segments beside it, along its lower side's line and through it,
    /// turned by 24 angles: the gap is the one of the unturned places, in both directions.
    #[test]
    fn the_gap_to_a_segment_on_a_side_s_line_is_the_way_along_it() {
        let square = [(0.0, 0.0), (5.0, 0.0), (5.0, 5.0), (0.0, 5.0)];
        let cases = [
            ("apart, past the side's end", (6.2, 0.0), (9.0, 0.0), 1.2),
            ("apart, before its start", (-4.0, 0.0), (-1.0, 0.0), 1.0),
            ("touching its end", (5.0, 0.0), (9.0, 0.0), 0.0),
            ("touching its start", (-3.0, 0.0), (0.0, 0.0), 0.0),
            ("overlapping it", (4.0, 0.0), (9.0, 0.0), 0.0),
            ("inside it", (1.0, 0.0), (3.0, 0.0), 0.0),
            ("the side itself", (0.0, 0.0), (5.0, 0.0), 0.0),
            ("the side inside it", (-2.0, 0.0), (7.0, 0.0), 0.0),
            ("across the square", (-1.0, 2.0), (6.0, 3.0), 0.0),
            ("through two corners", (-1.0, -1.0), (6.0, 6.0), 0.0),
            ("ending in the square", (-1.0, 2.0), (2.0, 2.0), 0.0),
            ("beside it", (-1.0, -2.0), (6.0, -2.0), 2.0),
        ];
        for k in 0..24 {
            let (sin, cos) = fmath::sin_cos(f64::from(k) * PI / 12.0);
            let turned = |(x, y): (f64, f64)| {
                Point2::new(12.3 + cos * x - sin * y, -7.7 + sin * x + cos * y)
            };
            let poly = square.map(turned);
            for (name, from, to, want) in cases {
                let (a, b) = (turned(from), turned(to));
                for (a, b) in [(a, b), (b, a)] {
                    let gap = segment_polygon_gap(&poly, a, b);
                    assert!(
                        (gap - want).abs() <= 1e-12,
                        "{name}, turned by {k} twelfths of pi: {gap}, not {want}"
                    );
                }
            }
        }
    }

    /// A unit square whose lower side lies on a segment 2e7 long, or only touches it: the gap is
    /// 0 itself, where the foot of an end on so long a segment is off by 4e-10.
    #[test]
    fn a_touch_of_a_very_long_segment_is_no_gap_at_all() {
        let (l, r) = (0.099_999_999_999_999_87, 1.1);
        let p = Point2::new;
        let square = [p(l, 0.0), p(r, 0.0), p(r, 1.0), p(l, 1.0)];
        for (name, a, b) in [
            ("along the side", p(-1e7, 0.0), p(1e7, 0.0)),
            ("from the side's end on", p(r, 0.0), p(1e7, 0.0)),
            ("up to the side's start", p(-1e7, 0.0), p(l, 0.0)),
            ("a point on the side", p(0.5, 0.0), p(0.5, 0.0)),
        ] {
            for (a, b) in [(a, b), (b, a)] {
                assert!(segment_polygon_gap(&square, a, b) == 0.0, "{name}: {a:?}");
            }
        }
        // Through the corner (2, 0) alone.
        let other = [p(1.0, 0.0), p(2.0, 0.0), p(2.0, 1.0), p(1.0, 1.0)];
        let (a, b) = (p(2.0 - 1e7, -1e7), p(2.0 + 1e7, 1e7));
        for (a, b) in [(a, b), (b, a)] {
            let gap = segment_polygon_gap(&other, a, b);
            assert!(gap == 0.0, "through a corner: {gap}");
        }
        // Apart on the side's line, by 0.9 and by 1.1: measured.
        for (a, b, want) in [
            (p(2.0, 0.0), p(3.0, 0.0), 0.9),
            (p(-3.0, 0.0), p(l - 1.1, 0.0), 1.1),
            (p(2.0, 0.0), p(2.0, 0.0), 0.9),
        ] {
            for (a, b) in [(a, b), (b, a)] {
                let gap = segment_polygon_gap(&square, a, b);
                assert!((gap - want).abs() < 1e-12, "{gap}, not {want}");
            }
        }
    }
}
