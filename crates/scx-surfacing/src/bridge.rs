// Written for solidcorex. Apache-2.0.
//! Bridges, boundary patches and boundary surfaces: the face-level entries of the pin's
//! kernel crate `bridge`, `boundary`, `boundary_network` and `loft_blend` (research 88 PT37).
//!
//! These make *sheets* (one B-spline face), not closed solids, so they return the sheet as
//! [`scx_make::Made`] and do not pass through [`exit`](crate::exit), whose contract is a
//! closed outward body. The surfaces come from the core: [`scx_make::section_blend`] holds
//! the Hermite rows (position, tangent, curvature, change of curvature at a section's end) and
//! the skin across sections, [`scx_make::coons`] and [`scx_make::gordon`] the patches through
//! curves, [`scx_make::sheet_blend`]'s frame builders the support face's shape along an edge
//! chain, and [`scx_stitch::stitch`] the sewing. This module adds what those lack: the
//! entries over boundaries and edge chains with the pin's refusals typed.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `bridge::bridge`, `bridge::section`, `third_derivative` | [`boundary_patch`] over [`scx_make::section_blend`] (replaced by scx design, MK12: the skin along the stations, `Edge::Held` Hermite ends, instead of a cubic through each station's cross-section Bézier) |
//! | `bridge::Frame` | [`scx_make::SectionFrame`] |
//! | `bridge::frames`, `frames_across`, `frames_on`, `Support`, `shape` | [`scx_make::section_frames`] (`Leave::Along`), [`scx_make::section_frames_across`] (`Leave::Across`, the unaligned blend's) and [`scx_make::section_frames_outward`] (duplicate: the frame reading exists in `MK12b`) |
//! | `bridge::chain`, `ChainLine` stations | the caller's `EdgeId` chain, [`scx_make::section_frames`] stations (the pin picked edges by points: app level) |
//! | `bridge::pair_with` | `pair` (private): the pin's pairing rule over stations |
//! | `bridge::support_faces` (a face per edge) | [`scx_make::section_frames`]'s one support face bounding every chain edge (partial: a chain along several faces is Open) |
//! | `bridge::blend_between` | [`blend_between`] and [`stitch_blend`] |
//! | `bridge::bridge_round` (closed) | [`scx_make::section_blend_closed`]: the periodic cubic along closed chains (#3458) |
//! | `bridge::boundary_gap` | [`Between::through`]: the certified miss of the stations, not the pin's sampled distance to the chain (partial) |
//! | `boundary::boundary_patch`, `check_input`, `boundary_length` | [`boundary_patch`] (whole) |
//! | `loft_blend::loft_blend` | [`loft_blend`] over [`scx_make::section_blend`] (replaced by scx design: interior sections are interpolated by the skin, not given finite-difference rows) |
//! | `loft_blend::section_frames` | [`scx_make::section_frames`] (duplicate) |
//! | `boundary_network::boundary_surface` | [`boundary_surface`]: Coons (two curves each way) and Gordon (more), G0; a loft through curves in one direction is `scx_make::loft_curves`, its first and last curve held G1 or G2 against an edge's face `scx_make::loft_curves_across` (row `PT37c`, Sampled [`Owed::BoundaryContinuity`](scx_num::cert::Owed::BoundaryContinuity)); an edge chain is `scx_make::chain_side`; a network's first and last curves held G1 or G2 `scx_make::gordon_across` (row `PT37d`, the cross curves kept exact; held both ways G1, #23840) |
//! | `boundary_network::boundary_join` | [`boundary_join`] |
//! | `boundary_network::{SketchChain, EdgeChain, EdgeFaces, cuts_on, face_of, input_gap}` | not ported: [`CurveSource`] takes curves as [`scx_make::PatchSide`] and the patch's own certificate replaces `input_gap` |
//! | `nurbs::network::sources::Polyline::new`, `resample` | `side_of` on [`CurveSource::Points`] (a cubic through them by chord length, repeated points dropped, past [`MAX_WIRE_POINTS`] resampled) and `resample` whole |
//!
//! Every surface is the core's, certified to its stations ([`Bridged::through`]); only a loft
//! held against a face owes a proof ([`Owed::BoundaryContinuity`](scx_num::cert::Owed::BoundaryContinuity), its continuity is the
//! fit's at samples). The pairing of two closed chains is a choice
//! among stations, not an accuracy.

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_curve::plane_of::plane_of;
use scx_make::{
    AcrossFace, BlendError, Blended, EndOrder, Made, MakeError, PatchError, PatchSide,
    SectionFrame, SheetBlendError, nurbs_sheet, section_blend, section_blend_closed,
    section_frames, section_frames_across,
};

use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs_surface::NurbsSurface;
use scx_planar::{CurveRegionsError, region_of_curves};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::partials_flat;

/// The most stations a boundary of a patch may carry (the pin's `MAX_SAMPLES`).
pub const MAX_SAMPLES: usize = 512;
/// The fewest and most stations a blend between chains takes.
pub const BETWEEN_STATIONS: core::ops::RangeInclusive<usize> = 5..=401;
/// The crown range every bridge takes.
pub const CROWN: core::ops::RangeInclusive<f64> = -0.9..=3.0;
/// The share of the direction towards the other boundary a support face must hold at a
/// chain's edge (the pin's `support_faces` threshold).
pub const MIN_IN_PLANE: f64 = 0.2;

/// What a bridge or boundary construction refuses, as data.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BridgeError {
    /// Not 2 to 4 boundaries.
    BoundaryCount(usize),
    /// A patch needs 2 to [`MAX_SAMPLES`] stations per boundary.
    Samples(usize),
    /// The crown is outside [`CROWN`].
    Crown(f64),
    /// A boundary carries a different number of stations from the patch's.
    StationCount {
        /// The boundary.
        boundary: usize,
        /// Its stations.
        count: usize,
        /// The patch's.
        samples: usize,
    },
    /// A boundary has a station that is not finite.
    NotFinite {
        /// The boundary.
        boundary: usize,
    },
    /// A boundary has a station with no leave direction.
    NoLeave {
        /// The boundary.
        boundary: usize,
    },
    /// A boundary of no length (a single point).
    NoLength {
        /// The boundary.
        boundary: usize,
    },
    /// The boundaries of a loop of three or four do not run on into one another.
    LoopGap {
        /// The boundary that ends apart from the next.
        boundary: usize,
        /// How far apart.
        gap: f64,
    },
    /// A blend takes 5 to 401 stations.
    BetweenStations(usize),
    /// `align` or `seam` is not finite, or `align` sits on the boundary.
    AlignSeam,
    /// A closed chain blends only to a closed chain, and an open one to an open one.
    ClosedOpen,
    /// The two chains coincide: there is nothing to blend.
    Coincide,
    /// The boundary surface's sides are not 2 and 2 or at least 2 each way.
    Curves {
        /// The u curves.
        us: usize,
        /// The v curves.
        vs: usize,
    },
    /// A curve's points are not finite, or fewer than two distinct ones.
    Points {
        /// The curve.
        curve: usize,
    },
    /// The two surfaces share no edge.
    NoSharedEdge,
    /// A curve held G1 or G2 is not an edge or an edge chain: there is no face to hold it
    /// against (the pin's "has no face").
    NoFace {
        /// The curve.
        curve: usize,
    },
    /// A curve held G1 or G2 lies inside the network or the loft: continuity applies only to
    /// a first or last curve (the pin's "continuity applies only to a boundary curve").
    InnerHeld {
        /// The curve.
        curve: usize,
    },
    /// A curve not held G1 or G2 has a tangent strength other than 1 (the pin's "a tangent
    /// strength applies only to a curve with G1 or G2").
    StrengthUnheld {
        /// The curve.
        curve: usize,
    },
    /// A boundary u-curve and a boundary v-curve of a network meet tangent to each other at
    /// `at`, so a surface through them has its two directions parallel there (a flat corner,
    /// which the check refuses: the pin's `Bad Surf FlatCorner`), and the network is not a
    /// loop of curves in one plane, whose face is the plane region inside it.
    FlatCorner {
        /// The u-curve.
        u: usize,
        /// The v-curve (the u-curves counted first).
        v: usize,
        /// The corner.
        at: Point3,
    },
    /// The plane loop of a network with a flat corner bounds no region.
    Region(CurveRegionsError),
    /// The input is valid and this build does not make it; names the pin's case.
    Unsupported(BridgeUnsupported),
    /// The frames of an edge chain were refused.
    Frames(SheetBlendError),
    /// The blend was refused.
    Blend(BlendError),
    /// The patch was refused.
    Patch(PatchError),
    /// The sheet was refused.
    Make(MakeError),
    /// The stitch was refused.
    Stitch(StitchError),
    /// A curve fit through points failed.
    Fit(scx_nurbs::fit::FitError),
}

/// What the pin builds and this port does not yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BridgeUnsupported {
    /// A patch through three or four boundaries (the pin refuses it too: it needs a
    /// Gregory-type corner, issue 763).
    GregoryCorner {
        /// The boundaries.
        sides: usize,
    },
}

impl BridgeError {
    /// The cause's kind: the caller's input, or a method's limit.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Frames(e) => e.kind(),
            Self::Blend(e) => e.kind(),
            Self::Patch(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::Region(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for BridgeUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GregoryCorner { sides } => write!(
                f,
                "a patch through {sides} boundaries needs a Gregory-type corner"
            ),
        }
    }
}

impl fmt::Display for BridgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BoundaryCount(n) => write!(f, "a patch takes 2 to 4 boundaries, not {n}"),
            Self::Samples(n) => write!(
                f,
                "a patch needs 2 to {MAX_SAMPLES} stations per boundary, not {n}"
            ),
            Self::Crown(c) => write!(
                f,
                "the crown {c} is outside {} to {}",
                CROWN.start(),
                CROWN.end()
            ),
            Self::StationCount { count, samples, .. } => write!(
                f,
                "a boundary carries {count} stations where the patch's carry {samples}"
            ),
            Self::NotFinite { .. } => f.write_str("a boundary has a station that is not finite"),
            Self::NoLeave { .. } => f.write_str("a boundary has a station with no leave direction"),
            Self::NoLength { .. } => f.write_str("a boundary has no length"),
            Self::LoopGap { gap, .. } => write!(
                f,
                "a boundary ends {gap} mm from the start of the next of the loop"
            ),
            Self::BetweenStations(n) => write!(
                f,
                "a blend takes {} to {} stations, not {n}",
                BETWEEN_STATIONS.start(),
                BETWEEN_STATIONS.end()
            ),
            Self::AlignSeam => {
                f.write_str("the align or seam is not finite, or the align sits on the boundary")
            }
            Self::ClosedOpen => f.write_str(
                "a closed chain blends only to a closed chain, and an open one to an open one",
            ),
            Self::Coincide => f.write_str("the two chains coincide: there is nothing to blend"),
            Self::Curves { us, vs } => write!(
                f,
                "a boundary surface takes 2 and 2 or at least 2 curves each way, not {us} and {vs}"
            ),
            Self::Points { .. } => {
                f.write_str("a curve's points are not finite or are fewer than two distinct points")
            }
            Self::NoSharedEdge => f.write_str("the two surfaces share no edge"),
            Self::NoFace { .. } => f.write_str(
                "a curve held for continuity is not an edge or an edge chain: it has no face",
            ),
            Self::InnerHeld { .. } => {
                f.write_str("a curve held for continuity lies inside the network or the loft")
            }
            Self::StrengthUnheld { .. } => {
                f.write_str("a tangent strength applies only to a curve held G1 or G2")
            }
            Self::FlatCorner { at, .. } => write!(
                f,
                "two sides meet tangent to each other at ({}, {}, {}), so the surface's two \
                 directions run parallel there; give sides that meet at an angle at every \
                 corner, or a loop of curves in one plane",
                at.x, at.y, at.z
            ),
            Self::Region(e) => write!(f, "the plane loop: {e}"),
            Self::Unsupported(u) => write!(f, "not built: {u}"),
            Self::Frames(e) => write!(f, "the chain's frames: {e}"),
            Self::Blend(e) => write!(f, "the blend: {e}"),
            Self::Patch(e) => write!(f, "the patch: {e}"),
            Self::Make(e) => write!(f, "the sheet: {e}"),
            Self::Stitch(e) => write!(f, "the stitch: {e}"),
            Self::Fit(e) => write!(f, "the fit: {e}"),
        }
    }
}

impl core::error::Error for BridgeError {}

impl From<BlendError> for BridgeError {
    fn from(e: BlendError) -> Self {
        Self::Blend(e)
    }
}
impl From<MakeError> for BridgeError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}
impl From<SheetBlendError> for BridgeError {
    fn from(e: SheetBlendError) -> Self {
        Self::Frames(e)
    }
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

fn point_ok(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// One boundary of a patch: the stations along it, and how much of the surface it was taken
/// from the patch repeats there.
#[derive(Debug, Clone)]
pub struct Boundary {
    /// The stations along the boundary, in the order they run: the end of one boundary meets
    /// the start of the next, and the last meets the first.
    pub frames: Vec<SectionFrame>,
    /// How much of the neighbouring surface the patch repeats at this boundary.
    pub order: EndOrder,
}

/// The length of a run of stations.
fn boundary_length(frames: &[SectionFrame]) -> f64 {
    frames
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(a.p.distance(b.p)),
            _ => None,
        })
        .sum()
}

/// Everything a patch refuses, before any geometry is built (the pin's `check_input`).
fn check_input(boundaries: &[Boundary], crown: f64, samples: usize) -> Result<(), BridgeError> {
    let n = boundaries.len();
    if !(2..=4).contains(&n) {
        return Err(BridgeError::BoundaryCount(n));
    }
    if !(2..=MAX_SAMPLES).contains(&samples) {
        return Err(BridgeError::Samples(samples));
    }
    if !(crown.is_finite() && CROWN.contains(&crown)) {
        return Err(BridgeError::Crown(crown));
    }
    for (i, b) in boundaries.iter().enumerate() {
        if b.frames.len() != samples {
            return Err(BridgeError::StationCount {
                boundary: i,
                count: b.frames.len(),
                samples,
            });
        }
        for f in &b.frames {
            if !(point_ok(f.p) && finite(f.leave) && finite(f.bend) && finite(f.bend_change)) {
                return Err(BridgeError::NotFinite { boundary: i });
            }
            if f.leave.normalized().is_none() {
                return Err(BridgeError::NoLeave { boundary: i });
            }
        }
        if boundary_length(&b.frames) <= 1e-9 {
            return Err(BridgeError::NoLength { boundary: i });
        }
    }
    // Two boundaries are the two sides of a bridge, which do not meet; three or four would run
    // round a loop, so each one would have to end where the next one begins.
    if n >= 3 {
        let scale = boundaries
            .iter()
            .map(|b| boundary_length(&b.frames))
            .fold(1.0_f64, f64::max);
        let tol = scale * 1e-4 + 1e-9;
        for i in 0..n {
            let (Some(a), Some(b)) = (boundaries.get(i), boundaries.get((i + 1) % n)) else {
                continue;
            };
            if let (Some(end), Some(start)) = (a.frames.last(), b.frames.first()) {
                let gap = end.p.distance(start.p);
                if gap > tol {
                    return Err(BridgeError::LoopGap { boundary: i, gap });
                }
            }
        }
    }
    Ok(())
}

/// A bridge sheet and what is known of it.
#[derive(Debug, Clone)]
pub struct Bridged {
    /// The surface: boundary 0 at `u = 0`, boundary 1 at `u = 1`, the stations along `v`.
    pub surface: NurbsSurface<3>,
    /// The one-face sheet on it, or why there is none (a surface closed in both parameters,
    /// `Unsupported::NurbsFace`; a tube closed in one has its seam edge used twice).
    pub made: Result<Made<FaceId>, MakeError>,
    /// A certified bound of the surface's miss of its boundaries' stations
    /// ([`scx_make::Blended::through`]).
    pub through: f64,
}

fn sheet(blended: Blended, cx: &mut Cx<'_>) -> Bridged {
    let made = nurbs_sheet(blended.surface.clone(), None, cx);
    Bridged {
        surface: blended.surface,
        made,
        through: blended.through,
    }
}

/// A two-sided patch: one face that meets boundary `i` at the continuity its order asks for
/// (G0 up to G3), with `samples` stations every boundary must carry and `crown` shaping the
/// middle of the patch without touching any boundary condition (0 the plain blend, up to 3
/// fuller, down to -0.9 flatter). This is also the pin's `bridge`: the bridge between two
/// boundaries of frames. Three or four boundaries are refused as the pin refuses them
/// ([`BridgeUnsupported::GregoryCorner`]).
///
/// # Errors
///
/// [`BridgeError`]: the counts, crown, stations, lengths and loop gaps of `check_input`;
/// [`BridgeError::Unsupported`] for three or four boundaries; the blend's and the sheet's
/// refusals.
pub fn boundary_patch(
    boundaries: &[Boundary],
    crown: f64,
    samples: usize,
    cx: &mut Cx<'_>,
) -> Result<Bridged, BridgeError> {
    check_input(boundaries, crown, samples)?;
    if boundaries.len() > 2 {
        return Err(BridgeError::Unsupported(BridgeUnsupported::GregoryCorner {
            sides: boundaries.len(),
        }));
    }
    let (Some(a), Some(b)) = (boundaries.first(), boundaries.get(1)) else {
        return Err(BridgeError::BoundaryCount(boundaries.len()));
    };
    let orders = [a.order, b.order];
    let blended = section_blend(
        &[a.frames.clone(), b.frames.clone()],
        orders,
        [crown, crown],
    )?;
    Ok(sheet(blended, cx))
}

/// A multi-section blend (the pin's `loft_blend`): one face through `sections` (each with the
/// same number of stations) that leaves the first and the last as `orders` ask, with the
/// crown `crown` at each end. The interior sections are interpolated.
///
/// # Errors
///
/// [`BridgeError::Blend`] for the blend's refusals; [`BridgeError::Make`] for the sheet's.
pub fn loft_blend(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Bridged, BridgeError> {
    let blended = section_blend(sections, orders, crown)?;
    Ok(sheet(blended, cx))
}

/// One side of a blend between chains.
#[derive(Debug, Clone, Copy)]
pub struct ChainSide<'a> {
    /// The body.
    pub body: &'a Brep,
    /// The chain of its edges, each running on from the one before.
    pub chain: &'a [EdgeId],
    /// What the blend holds against the body's face along the chain.
    pub order: EndOrder,
    /// A point the blend leaves towards on this side (the pin's `align`): the direction is
    /// from the chain's middle to it, projected into the support face. `None`: square to the
    /// chain in the support face, on the side of the other chain's middle (the pin's
    /// unaligned blend), so the blend carries the face on past its edge.
    pub align: Option<Point3>,
    /// A point on the chain where the stations start (the pin's `seam`).
    pub seam: Option<Point3>,
}

/// A blend between two edge chains.
#[derive(Debug, Clone)]
pub struct Between {
    /// The blend sheet and its bounds.
    pub blend: Bridged,
    /// Whether the chains are closed.
    pub closed: bool,
}

fn middle(frames: &[SectionFrame], closed: bool) -> Option<Point3> {
    let n = frames.len();
    if !closed {
        let (a, b) = (frames.get((n - 1) / 2)?, frames.get(n / 2)?);
        return Some(Point3::new(
            0.5 * (a.p.x + b.p.x),
            0.5 * (a.p.y + b.p.y),
            0.5 * (a.p.z + b.p.z),
        ));
    }
    // a closed chain's middle is its centroid: the stations are even in arc length, the last
    // is the first again
    let ring = frames.get(..n.saturating_sub(1))?;
    #[allow(clippy::cast_precision_loss)]
    let k = ring.len() as f64;
    let sum = ring
        .iter()
        .fold([0.0; 3], |s, f| [s[0] + f.p.x, s[1] + f.p.y, s[2] + f.p.z]);
    Some(Point3::new(sum[0] / k, sum[1] / k, sum[2] / k))
}

/// The vector area of a closed ring of points (half the sum of the cross products of
/// neighbours about the first point).
fn loop_area(ring: &[SectionFrame]) -> Vec3 {
    let Some(o) = ring.first().map(|f| f.p) else {
        return Vec3::new(0.0, 0.0, 0.0);
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for w in ring.windows(2) {
        if let [a, b] = w {
            sum += (a.p - o).cross(b.p - o);
        }
    }
    sum * 0.5
}

fn nearest(frames: &[SectionFrame], p: Point3) -> usize {
    frames
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.p.distance(p).total_cmp(&b.p.distance(p)))
        .map_or(0, |(i, _)| i)
}

/// A chain's stations as an ordered ring (closed) or run (open), put to start at `seam` and
/// run the way `backwards` says.
fn arranged(
    frames: &[SectionFrame],
    closed: bool,
    start: usize,
    backwards: bool,
) -> Vec<SectionFrame> {
    if !closed {
        let mut out = frames.to_vec();
        if backwards {
            out.reverse();
        }
        return out;
    }
    let ring: Vec<SectionFrame> = frames
        .get(..frames.len().saturating_sub(1))
        .map_or_else(Vec::new, <[SectionFrame]>::to_vec);
    let n = ring.len();
    let mut out: Vec<SectionFrame> = (0..n)
        .filter_map(|k| {
            let i = if backwards {
                (start + n - k % n) % n
            } else {
                (start + k) % n
            };
            ring.get(i).copied()
        })
        .collect();
    if let Some(first) = out.first().copied() {
        out.push(first);
    }
    out
}

fn cost(a: &[SectionFrame], b: &[SectionFrame]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x.p.distance(y.p)).sum()
}

/// The second chain's stations arranged to pair with the first's station by station (the
/// pin's `pair_with`, on the stations: an open chain runs from the end `seam` is nearer, or
/// else the way that puts its ends nearer their partners; a closed chain runs round the same
/// way as the first by their area vectors, the nearer pairing where they stand almost at
/// right angles, from the station nearest `seam` or else the start that puts each station
/// closest to its partner).
fn pair(
    a: &[SectionFrame],
    b: &[SectionFrame],
    closed: bool,
    seam: Option<Point3>,
) -> Vec<SectionFrame> {
    if !closed {
        let backwards = match seam {
            Some(p) => nearest(b, p) > b.len() / 2,
            None => cost(a, &arranged(b, false, 0, true)) < cost(a, &arranged(b, false, 0, false)),
        };
        return arranged(b, false, 0, backwards);
    }
    let ring_a = a.get(..a.len().saturating_sub(1)).unwrap_or_default();
    let ring_b = b.get(..b.len().saturating_sub(1)).unwrap_or_default();
    let (area_a, area_b) = (loop_area(ring_a), loop_area(ring_b));
    let agree = area_a.dot(area_b);
    let sure = agree.abs() > 0.2 * area_a.length() * area_b.length();
    let starts = ring_b.len();
    let best = |directions: &[bool]| {
        let mut best = (0usize, false, f64::INFINITY);
        for &backwards in directions {
            for s in 0..starts {
                let c = cost(a, &arranged(b, true, s, backwards));
                if c < best.2 {
                    best = (s, backwards, c);
                }
            }
        }
        (best.0, best.1)
    };
    let (start, backwards) = if sure {
        let backwards = agree < 0.0;
        match seam {
            Some(p) => (nearest(ring_b, p), backwards),
            None => (best(&[backwards]).0, backwards),
        }
    } else {
        let (s, backwards) = best(&[false, true]);
        (seam.map_or(s, |p| nearest(ring_b, p)), backwards)
    };
    arranged(b, true, start, backwards)
}

/// A blend between two chains of edges of two bodies (the pin's `blend_between`): each side
/// leaves the face its chain bounds, repeating that face up to its requested continuity, and
/// the two sides blend station to station. Each side leaves its face square to the chain, on
/// the side towards the other chain's middle ([`scx_make::section_frames_across`]), so the
/// blend carries the face on past its edge and its ends meet faces that run square to the
/// chains without a corner; a side given an `align` point leaves towards it instead, projected
/// into the face ([`scx_make::section_frames`]). The support face's tangent plane must hold at
/// least [`MIN_IN_PLANE`] of the direction towards the other chain (or the `align` point).
/// Two closed chains pair from their seams, or by the pairing that keeps the blend from
/// twisting, and their blend is closed along the chains without a crease at its seam
/// ([`scx_make::section_blend_closed`]); a closed chain does not blend to an open one.
///
/// The stations are even in arc length along each chain; a closed chain's seam and pairing
/// are chosen among them (the pin refines the start continuously between stations).
///
/// # Errors
///
/// [`BridgeError`]: the stations count, `align` and `seam`, chains of different closure, the
/// chains' frames, the blend's and the sheet's refusals.
pub fn blend_between(
    a: &ChainSide<'_>,
    b: &ChainSide<'_>,
    crown: [f64; 2],
    samples: usize,
    cx: &mut Cx<'_>,
) -> Result<Between, BridgeError> {
    if !BETWEEN_STATIONS.contains(&samples) {
        return Err(BridgeError::BetweenStations(samples));
    }
    for p in [a.align, a.seam, b.align, b.seam].into_iter().flatten() {
        if !point_ok(p) {
            return Err(BridgeError::AlignSeam);
        }
    }
    // the chains' own points, for their closure and middles: the leave directions need them
    // before the frames can be read
    let (pa, closed_a) = chain_points(a.body, a.chain, samples)?;
    let (pb, closed_b) = chain_points(b.body, b.chain, samples)?;
    if closed_a != closed_b {
        return Err(BridgeError::ClosedOpen);
    }
    let closed = closed_a;
    let mid = |p: &[Point3]| -> Option<Point3> {
        let fs: Vec<SectionFrame> = p.iter().copied().map(SectionFrame::at).collect();
        middle(&fs, closed)
    };
    let (ma, mb) = (
        mid(&pa).ok_or(BridgeError::Coincide)?,
        mid(&pb).ok_or(BridgeError::Coincide)?,
    );
    let leave_of =
        |own: Point3, other: Point3, align: Option<Point3>| -> Result<Vec3, BridgeError> {
            match align {
                Some(p) => (p - own)
                    .normalized()
                    .map(Vec3::from)
                    .ok_or(BridgeError::AlignSeam),
                None => (other - own)
                    .normalized()
                    .map(Vec3::from)
                    .ok_or(BridgeError::Coincide),
            }
        };
    let (la, lb) = (leave_of(ma, mb, a.align)?, leave_of(mb, ma, b.align)?);
    // the pin's `Leave::Along` for an aligned side, `Leave::Across` otherwise
    let frames = |s: &ChainSide<'_>, leave: Vec3| match s.align {
        Some(_) => section_frames(s.body, s.chain, leave, samples, MIN_IN_PLANE),
        None => section_frames_across(s.body, s.chain, leave, samples, MIN_IN_PLANE),
    };
    let (fa, fb) = (frames(a, la)?, frames(b, lb)?);
    let (start_a, back_a) = match (a.seam, closed) {
        (Some(p), true) => (nearest(&fa, p), false),
        (Some(p), false) => (0, nearest(&fa, p) > fa.len() / 2),
        (None, _) => (0, false),
    };
    let fa = arranged(&fa, closed, start_a, back_a);
    let fb = pair(&fa, &fb, closed, b.seam);
    let orders = [a.order, b.order];
    let blended = if closed {
        section_blend_closed(&[fa, fb], orders, crown)?
    } else {
        section_blend(&[fa, fb], orders, crown)?
    };
    Ok(Between {
        blend: sheet(blended, cx),
        closed,
    })
}

/// The points of an edge chain at `count` stations of even parameter along each edge in turn,
/// each edge run on from the one before (the first into the second), and whether the chain
/// closes: every vertex it touches is an end of two of its edges. A read for the chain's
/// closure and middle only; the frames are read by [`scx_make::section_frames`].
fn chain_points(
    body: &Brep,
    chain: &[EdgeId],
    count: usize,
) -> Result<(Vec<Point3>, bool), BridgeError> {
    let edge_of = |e: EdgeId| body.edge(e).ok_or(BridgeError::Coincide);
    let mut incidence: Vec<(scx_brep::VertexId, usize)> = Vec::new();
    let mut at: Option<scx_brep::VertexId> = None;
    let mut out = Vec::new();
    for &e in chain {
        let edge = edge_of(e)?;
        let [s, t] = edge.ends();
        for v in [s, t] {
            match incidence.iter_mut().find(|(w, _)| *w == v) {
                Some((_, n)) => *n += 1,
                None => incidence.push((v, 1)),
            }
        }
        let backwards = match at {
            Some(v) if v == s => false,
            Some(v) if v == t => true,
            Some(_) => return Err(BridgeError::Coincide),
            None => match chain.get(1) {
                Some(&next) => {
                    let [ns, nt] = edge_of(next)?.ends();
                    !(t == ns || t == nt)
                }
                None => false,
            },
        };
        at = Some(if backwards { s } else { t });
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(BridgeError::Coincide);
        };
        for k in 0..count {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / (count - 1) as f64;
            let f = if backwards { 1.0 - f } else { f };
            out.push(curve.point(interval.min() + (interval.max() - interval.min()) * f));
        }
    }
    let closed = incidence.iter().all(|&(_, n)| n == 2);
    Ok((out, closed))
}

/// The blend sewn to the two bodies it leaves, where their edges meet its boundaries (the
/// pin's `stitch` option of `blend_between`): [`scx_stitch::stitch`] of `[a, b, blend]` as
/// sheets. The pin sews within the blend's sampled gap; here the edges meet within the zone,
/// which the blend's boundary does to its [`Bridged::through`].
///
/// # Errors
///
/// [`BridgeError::Stitch`].
pub fn stitch_blend(
    a: &Brep,
    b: &Brep,
    blend: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Brep, BridgeError> {
    stitch(&[a, b, blend], Want::Sheets, cx)
        .map(|s| s.done.body)
        .map_err(BridgeError::Stitch)
}

/// Where a curve of a boundary surface comes from.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum CurveSource {
    /// A curve over an interval of it (the pin's sketch segments, built by the caller).
    Side(PatchSide),
    /// Points followed smoothly through (a cubic through them, chord-length parameters).
    Points(Vec<Point3>),
    /// A single edge of a body, over its interval.
    Edge {
        /// The body.
        body: Brep,
        /// The edge.
        edge: EdgeId,
    },
    /// An edge chain of one or several edges (chained into one curve: `scx_make::chain_side`).
    Chain {
        /// The body.
        body: Brep,
        /// The edges.
        edges: Vec<EdgeId>,
    },
    /// A side collapsed to a point: the apex of a three-sided patch (two curves each way, one a
    /// point, make a Coons patch).
    Point(Point3),
}

/// A curve of a boundary surface: where it comes from and its continuity with the face beside
/// it (G1 and G2 for the first and last curve of a loft, an edge or a chain; G0 otherwise).
#[derive(Debug, Clone)]
pub struct BoundaryCurve {
    /// The curve's source.
    pub source: CurveSource,
    /// The continuity with the face beside it, for an edge.
    pub order: EndOrder,
    /// The tangent strength across it, for a curve held G1 or G2 (1 otherwise): a factor on
    /// the length of the surface's tangent across the curve
    /// ([`scx_make::AcrossFace::strength`]).
    pub strength: f64,
}

/// Most points a curve through points follows; a longer list is resampled (the pin's
/// `sources::MAX_WIRE_POINTS`).
pub const MAX_WIRE_POINTS: usize = 400;

/// At most `max` points evenly along the polyline `pts` by arc length, its ends kept (the
/// pin's `sources::resample`).
fn resample(pts: &[Point3], max: usize) -> Vec<Point3> {
    if pts.len() <= max || max < 2 {
        return pts.to_vec();
    }
    let mut cum = Vec::with_capacity(pts.len());
    cum.push(0.0);
    let mut total = 0.0;
    for w in pts.windows(2) {
        if let [a, b] = w {
            total += a.distance(*b);
            cum.push(total);
        }
    }
    (0..max)
        .filter_map(|i| {
            let at = total * i as f64 / (max - 1) as f64;
            let j = cum
                .partition_point(|c| *c <= at)
                .saturating_sub(1)
                .min(pts.len().saturating_sub(2));
            let (c0, c1) = (*cum.get(j)?, *cum.get(j + 1)?);
            let w = if c1 > c0 {
                ((at - c0) / (c1 - c0)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let (p, q) = (*pts.get(j)?, *pts.get(j + 1)?);
            Some(p + (q - p) * w)
        })
        .collect()
}

fn side_of(k: usize, c: &BoundaryCurve, doc: Document) -> Result<PatchSide, BridgeError> {
    match &c.source {
        CurveSource::Side(s) => Ok(s.clone()),
        CurveSource::Points(pts) => {
            // The pin's `Polyline::new`: points within 1e-9 of the one before dropped (the
            // pin's constant), a long list resampled to `MAX_WIRE_POINTS`.
            if !pts.iter().all(|p| point_ok(*p)) {
                return Err(BridgeError::Points { curve: k });
            }
            let mut clean: Vec<Point3> = Vec::with_capacity(pts.len());
            for &p in pts {
                if clean.last().is_none_or(|q| q.distance(p) > 1e-9) {
                    clean.push(p);
                }
            }
            let pts = resample(&clean, MAX_WIRE_POINTS);
            if pts.len() < 2 {
                return Err(BridgeError::Points { curve: k });
            }
            let data: Vec<[f64; 3]> = pts.iter().map(|p| [p.x, p.y, p.z]).collect();
            let t = parameters(&data, Param::ChordLength).map_err(BridgeError::Fit)?;
            let degree = 3.min(data.len() - 1);
            let spline = interpolate(&data, &t, degree, &End::Point, &End::Point)
                .map_err(BridgeError::Fit)?;
            let curve = spline
                .into_curve()
                .map_err(|_| BridgeError::Points { curve: k })?;
            let interval = Extent1d::new(0.0, 1.0).ok_or(BridgeError::Points { curve: k })?;
            Ok(PatchSide::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                interval,
            ))
        }
        CurveSource::Edge { body, edge } => {
            let e = body.edge(*edge).ok_or(BridgeError::Points { curve: k })?;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Err(BridgeError::Points { curve: k });
            };
            Ok(PatchSide::new(curve.clone(), *interval))
        }
        CurveSource::Chain { edges, body } => {
            // The edges chained into one curve: each turned to run on from the one before.
            let sides: Vec<PatchSide> = edges
                .iter()
                .map(|e| {
                    side_of(
                        k,
                        &BoundaryCurve {
                            source: CurveSource::Edge {
                                body: body.clone(),
                                edge: *e,
                            },
                            order: EndOrder::G0,
                            strength: 1.0,
                        },
                        doc,
                    )
                })
                .collect::<Result<_, _>>()?;
            scx_make::chain_side(&sides, &doc).map_err(BridgeError::Patch)
        }
        CurveSource::Point(p) => {
            // A side collapsed to a point: a curve of two equal points, the apex of a three-sided
            // patch (a Coons patch with one side a point).
            if !point_ok(*p) {
                return Err(BridgeError::Points { curve: k });
            }
            let kv = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
                .map_err(|_| BridgeError::Points { curve: k })?;
            let at = [p.x, p.y, p.z];
            let curve = scx_nurbs::NurbsCurve::<3>::new(kv, vec![at, at], None)
                .map_err(|_| BridgeError::Points { curve: k })?;
            let interval = Extent1d::new(0.0, 1.0).ok_or(BridgeError::Points { curve: k })?;
            Ok(PatchSide::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                interval,
            ))
        }
    }
}

/// A boundary surface's face and what its continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundaryFace {
    /// The face.
    pub face: FaceId,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` for a loft held G1 or G2
    /// against a face (`scx_make::loft_curves_across`); `None` for G0, every curve proved on
    /// the face.
    pub basis: Option<Basis>,
}

/// The face a held loft curve runs against: its edges.
fn across_of(k: usize, c: &BoundaryCurve) -> Result<Option<(&Brep, Vec<EdgeId>)>, BridgeError> {
    if c.order == EndOrder::G0 {
        return Ok(None);
    }
    match &c.source {
        CurveSource::Edge { body, edge } => Ok(Some((body, vec![*edge]))),
        CurveSource::Chain { body, edges } => Ok(Some((body, edges.clone()))),
        _ => Err(BridgeError::NoFace { curve: k }),
    }
}

/// One B-spline face through curves `u` and `v`: two each way is a Coons patch, more is a
/// Gordon surface through the network (the pin's `network_surface`), one curve across two or
/// more is `scx_make::gordon`'s family of one curve. Curves in one direction only (`u`, or `v`
/// with `u` empty) are a loft (`scx_make::loft_curves`), whose first and last curve may be
/// held G1 or G2 against the face beside its edge (`scx_make::loft_curves_across`, Sampled).
/// The first and last curves of a network may be held likewise (`scx_make::gordon_across`,
/// Sampled, two each way included; both ways G1 only), and a family of one held curve with
/// curves across it starting on it, or one curve across held curves (row PF1825); with only
/// the `v` curves held
/// the families are swapped, so the patch's per-curve refusals count the `v` curves first.
/// A sheet; its face and edges are new.
///
/// # Errors
///
/// [`BridgeError::Curves`] for no curve in a direction with curves in the other, one curve
/// with none, or one curve each way not held;
/// [`BridgeError::NoFace`] for a held curve that is not an edge or a chain;
/// [`BridgeError::InnerHeld`] for a held curve that is neither first nor last;
/// [`BridgeError::StrengthUnheld`] for a strength other than 1 on a curve not held;
/// the patch's refusals ([`BridgeError::Patch`]).
pub fn boundary_surface(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    let doc = cx.doc;
    let plain = |face: FaceId| BoundaryFace { face, basis: None };
    if let Some(curve) = u
        .iter()
        .chain(v)
        .position(|c| c.strength != 1.0 && c.order == EndOrder::G0)
    {
        return Err(BridgeError::StrengthUnheld { curve });
    }
    if v.is_empty() && u.len() >= 2 {
        // Curves in one direction: the skin through them (the pin's `network_surface` with no
        // cross curves, `S = P_u`), its first and last curve held against their faces.
        let sides: Vec<PatchSide> = u
            .iter()
            .enumerate()
            .map(|(k, c)| side_of(k, c, *doc))
            .collect::<Result<_, _>>()?;
        let (Some((first, rest)), Some(end)) = (u.split_first(), u.last()) else {
            return Err(BridgeError::Curves { us: u.len(), vs: 0 });
        };
        let inner = rest.len().saturating_sub(1);
        if let Some(k) = rest
            .iter()
            .take(inner)
            .position(|c| c.order != EndOrder::G0)
        {
            return Err(BridgeError::InnerHeld { curve: k + 1 });
        }
        let held = [
            (across_of(0, first)?, first.order, first.strength),
            (across_of(u.len() - 1, end)?, end.order, end.strength),
        ];
        if held.iter().all(|(h, ..)| h.is_none()) {
            let m = scx_make::loft_curves(&sides, cx).map_err(BridgeError::Patch)?;
            return Ok(Made {
                body: m.body,
                faces: plain(m.faces.face),
            });
        }
        let across = held.each_ref().map(|(h, order, strength)| {
            h.as_ref().map(|(body, edges)| AcrossFace {
                body,
                edges,
                order: *order,
                strength: *strength,
            })
        });
        let m = scx_make::loft_curves_across(&sides, across, cx).map_err(BridgeError::Patch)?;
        return Ok(Made {
            body: m.body,
            faces: BoundaryFace {
                face: m.faces.face,
                basis: m.faces.basis,
            },
        });
    }
    // Curves given only as `v`: the loft through them (the pin swaps the families so the
    // u-curves are the two or more).
    if u.is_empty() && v.len() >= 2 {
        return boundary_surface(v, u, cx);
    }
    let count = BridgeError::Curves {
        us: u.len(),
        vs: v.len(),
    };
    if u.is_empty() || v.is_empty() {
        return Err(count);
    }
    let is_held = |c: &BoundaryCurve| c.order != EndOrder::G0;
    if u.iter().chain(v).any(is_held) {
        // a family of one curve, held or across a held one, is `scx_make::gordon_across`'s
        // (row PF1825)
        return held_network(u, v, cx);
    }
    // One curve each way is no surface (the pin's `OneCurve`); one curve across two or more
    // is `scx_make::gordon`'s family of one curve.
    if u.len() < 2 && v.len() < 2 {
        return Err(count);
    }
    let us: Vec<PatchSide> = u
        .iter()
        .enumerate()
        .map(|(k, c)| side_of(k, c, *doc))
        .collect::<Result<_, _>>()?;
    let vs: Vec<PatchSide> = v
        .iter()
        .enumerate()
        .map(|(k, c)| side_of(u.len() + k, c, *doc))
        .collect::<Result<_, _>>()?;
    if let Some(corner) = flat_corner(&us, &vs, doc.resolution().zone().mm()) {
        return flat_loop(&us, &vs, corner, cx);
    }
    if let ([u0, u1], [v0, v1]) = (us.as_slice(), vs.as_slice()) {
        let sides = [u0.clone(), v1.clone(), u1.clone(), v0.clone()];
        let m = scx_make::coons(&sides, cx).map_err(BridgeError::Patch)?;
        return Ok(Made {
            body: m.body,
            faces: plain(m.faces.face),
        });
    }
    let m = scx_make::gordon(&us, &vs, cx).map_err(BridgeError::Patch)?;
    Ok(Made {
        body: m.body,
        faces: plain(m.faces.face),
    })
}

/// Where a boundary u-curve and a boundary v-curve of a network meet tangent to each other: a
/// corner of the network's patch, whose two partials there are the two curves' tangents (each
/// side runs over the patch's whole parameter, so its derivative is the curve's times its
/// interval's length). The first corner whose partials make it flat by the surface check's own
/// test ([`partials_flat`], the pin's `Bad Surf FlatCorner`), decided from the sides before any
/// surface is built: its u-curve and v-curve (the u-curves counted first) and its point. Ends
/// meet within the `zone`; a side collapsed to a point has no tangent, so no corner of it is
/// flat.
fn flat_corner<'s>(
    us: &'s [PatchSide],
    vs: &'s [PatchSide],
    zone: f64,
) -> Option<(usize, usize, Point3)> {
    let ends = |s: &PatchSide| {
        let (t0, t1) = (s.interval.min(), s.interval.max());
        let len = t1 - t0;
        [(t0, Approach::Above), (t1, Approach::Below)].map(|(t, side)| {
            let j = s.curve.jet::<1>(t, side);
            (j.point, j.d[0] * len)
        })
    };
    // each family's first and last curve (one, for a family of one), by index
    let boundary = |cs: &'s [PatchSide], at: usize| -> Vec<(usize, &'s PatchSide)> {
        let last = cs.len().saturating_sub(1);
        cs.iter()
            .enumerate()
            .filter(|(k, _)| *k == 0 || *k == last)
            .map(|(k, s)| (at + k, s))
            .collect()
    };
    for (iu, su) in boundary(us, 0) {
        for (iv, sv) in boundary(vs, us.len()) {
            for (pu, du) in ends(su) {
                for (pv, dv) in ends(sv) {
                    if pu.distance(pv) <= zone && partials_flat(du, dv) {
                        return Some((iu, iv, pu));
                    }
                }
            }
        }
    }
    None
}

/// The face of a network with a flat corner (`corner`, from [`flat_corner`]): where the network
/// is only its boundary (two curves each way, a side collapsed to a point allowed, no curve
/// inside) and its curves lie in one plane, the plane region they bound ([`region_of_curves`],
/// [`scx_make::sheet`]), exact: every curve lies in the plane, so the network's surface is that
/// region whatever its corners (SolidCraft's `flat_loop`, #23407). Any other network with such a
/// corner has no surface here: no four-sided surface through those sides has a corner the check
/// accepts.
///
/// The face's normal is the one the patch route gives the same sides: the right-hand rule about
/// the loop `u0, v1, u1, v0` run from `u0` towards `v1`, as the patch maker orders it
/// ([`loop_runs`]), so a network's normal does not turn over with whether a corner is tangent.
fn flat_loop(
    us: &[PatchSide],
    vs: &[PatchSide],
    (u, v, at): (usize, usize, Point3),
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    let refused = BridgeError::FlatCorner { u, v, at };
    let ([u0, u1], [v0, v1]) = (us, vs) else {
        return Err(refused);
    };
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let sides = [u0, v1, u1, v0];
    let runs = loop_runs(&sides, zone).ok_or_else(|| refused.clone())?;
    // a side collapsed to a point (the apex of a three-sided loop) is no piece: the sides
    // beside it meet there. The first piece is run the way the loop runs: the region's frame
    // takes its normal by the right-hand rule about the first piece's loop.
    let mut pieces: Vec<(Curve, Extent1d)> = Vec::with_capacity(sides.len());
    for (s, forward) in sides.iter().zip(runs) {
        if is_point(s, zone) {
            continue;
        }
        let piece = if pieces.is_empty() && !forward {
            let back = Extent1d::new(-s.interval.max(), -s.interval.min())
                .ok_or_else(|| refused.clone())?;
            (s.curve.reversed(), back)
        } else {
            (s.curve.clone(), s.interval)
        };
        pieces.push(piece);
    }
    let refs: Vec<(&Curve, Extent1d)> = pieces.iter().map(|(c, e)| (c, *e)).collect();
    if !matches!(plane_of(&refs, zone), Ok(Some(_))) {
        return Err(refused);
    }
    let found = region_of_curves(&pieces, doc.resolution(), &mut cx.budget(), cx.stop)
        .map_err(BridgeError::Region)?;
    let [one] = found.regions.as_slice() else {
        return Err(refused);
    };
    let m = scx_make::sheet(core::slice::from_ref(&one.region), &found.frame, cx)?;
    let [face] = m.faces.faces.as_slice() else {
        return Err(refused);
    };
    Ok(Made {
        body: m.body,
        faces: BoundaryFace {
            face: *face,
            basis: None,
        },
    })
}

/// A side collapsed to a point within the `zone`: its ends and its middle meet.
fn is_point(s: &PatchSide, zone: f64) -> bool {
    let (a, b) = (s.interval.min(), s.interval.max());
    s.curve.point(a).distance(s.curve.point(b)) <= zone
        && s.curve.point(0.5 * (a + b)).distance(s.curve.point(a)) <= zone
}

/// Whether each of the loop's `sides` is run as it is given (`true`) or the other way, as the
/// patch maker chains them (`scx_make::coons`): the first runs towards an end of the second,
/// each next one on from where the one before it ends. `None` where an end meets nothing within
/// the `zone` (the loop does not close).
fn loop_runs(sides: &[&PatchSide; 4], zone: f64) -> Option<[bool; 4]> {
    let ends = |s: &PatchSide| {
        [
            s.curve.point(s.interval.min()),
            s.curve.point(s.interval.max()),
        ]
    };
    let [first, second, ..] = *sides;
    let ([a0, a1], [b0, b1]) = (ends(first), ends(second));
    let near = |q: Point3| q.distance(b0).min(q.distance(b1));
    let first_runs = near(a1) <= zone;
    if !first_runs && near(a0) > zone {
        return None;
    }
    let mut prev = if first_runs { a1 } else { a0 };
    let mut runs = [first_runs; 4];
    for (s, run) in sides.iter().zip(runs.iter_mut()).skip(1) {
        let [p, q] = ends(s);
        if p.distance(prev) <= zone {
            (*run, prev) = (true, q);
        } else if q.distance(prev) <= zone {
            (*run, prev) = (false, p);
        } else {
            return None;
        }
    }
    Some(runs)
}

/// A network with a first or last curve held G1 or G2 (`scx_make::gordon_across`, row
/// `PT37d`), its inner curves refused if held. Held in one direction, that direction is taken
/// as the u-curves (the pin swaps the families likewise); held both ways, as given (#23840).
fn held_network(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    let doc = *cx.doc;
    let held = |cs: &[BoundaryCurve]| cs.iter().any(|c| c.order != EndOrder::G0);
    // (curves, index of its first curve) of the first direction, then of the other.
    let ((hu, hu0), (hv, hv0)) = if held(v) && !held(u) {
        ((v, u.len()), (u, 0))
    } else {
        ((u, 0), (v, u.len()))
    };
    let sides = |cs: &[BoundaryCurve], at: usize| -> Result<Vec<PatchSide>, BridgeError> {
        cs.iter()
            .enumerate()
            .map(|(k, c)| side_of(at + k, c, doc))
            .collect()
    };
    let (us, vs) = (sides(hu, hu0)?, sides(hv, hv0)?);
    let faces = [held_ends(hu, hu0, u, v)?, held_ends(hv, hv0, u, v)?];
    let order = |cs: &[BoundaryCurve], e: usize| {
        let c = if e == 0 { cs.first() } else { cs.last() };
        c.map_or(EndOrder::G0, |c| c.order)
    };
    let strength = |cs: &[BoundaryCurve], e: usize| {
        let c = if e == 0 { cs.first() } else { cs.last() };
        c.map_or(1.0, |c| c.strength)
    };
    let mut across: [[Option<AcrossFace<'_>>; 2]; 2] = [[None, None], [None, None]];
    for ((f, cs), slots) in faces.iter().zip([hu, hv]).zip(&mut across) {
        for (e, (h, slot)) in f.iter().zip(slots.iter_mut()).enumerate() {
            *slot = h.as_ref().map(|(body, edges)| AcrossFace {
                body,
                edges,
                order: order(cs, e),
                strength: strength(cs, e),
            });
        }
    }
    let m = scx_make::gordon_across(&us, &vs, across, cx).map_err(BridgeError::Patch)?;
    Ok(Made {
        body: m.body,
        faces: BoundaryFace {
            face: m.faces.face,
            basis: m.faces.basis,
        },
    })
}

/// The faces held at the first and last of `cs` (curve `at` the first), refusing a held inner
/// curve; `u` and `v` for the count refusal.
#[allow(clippy::type_complexity)]
fn held_ends<'c>(
    cs: &'c [BoundaryCurve],
    at: usize,
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
) -> Result<[Option<(&'c Brep, Vec<EdgeId>)>; 2], BridgeError> {
    let last = cs.len().saturating_sub(1);
    if let Some(k) = cs
        .iter()
        .enumerate()
        .position(|(k, c)| k != 0 && k != last && c.order != EndOrder::G0)
    {
        return Err(BridgeError::InnerHeld { curve: at + k });
    }
    let (Some(first), Some(end)) = (cs.first(), cs.last()) else {
        return Err(BridgeError::Curves {
            us: u.len(),
            vs: v.len(),
        });
    };
    Ok([across_of(at, first)?, across_of(at + last, end)?])
}

/// `made` sewn into `target` along the edges they share (the pin's `boundary_join`): one body,
/// refused when they share no edge.
///
/// # Errors
///
/// [`BridgeError::Stitch`]; [`BridgeError::NoSharedEdge`] when the stitch joined nothing.
pub fn boundary_join(target: &Brep, made: &Brep, cx: &mut Cx<'_>) -> Result<Brep, BridgeError> {
    let s = stitch(&[target, made], Want::Sheets, cx).map_err(BridgeError::Stitch)?;
    if s.report.joined.is_empty() && s.report.identified.is_empty() {
        return Err(BridgeError::NoSharedEdge);
    }
    Ok(s.done.body)
}
