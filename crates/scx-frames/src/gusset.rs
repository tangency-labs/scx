// Written for solidcorex. Apache-2.0.
//! Gussets (research 86 §4, task FR4): a plate fixed across the joint of two support faces.
//!
//! A gusset is a triangle (or a clipped, relieved polygon) in the cross-section of the joint
//! line where two support planes meet, extruded along the joint by the plate's thickness. Two
//! contact strips, one on each support, are where the plate is welded; a gusset is only
//! returned when both strips lie entirely on their support's material.
//!
//! **Supports** ([`Support`]): a face's plane as a [`Frame`] (its `z` is the normal) and the
//! material in the frame's own `x, y` coordinates, as [`Region`]s. Regions of one support may
//! overlap or share boundary: the support is their union (the planar Boolean's own rule), so
//! split coplanar faces need no merge step. [`coplanar`] says whether two faces are in one
//! plane.
//!
//! **The joint**: the line where the planes meet, `d = n1 × n2`. Its point nearest the
//! frames' origins is solved by `(h1 (n2 × d) + h2 (d × n1)) / |d|²`, which has no
//! cancellation as the planes near parallel. The plate sits at the middle of the span the two
//! supports share along `d`, moved by the caller's offset. The first leg runs along support 1
//! towards the side `n2` leans to, the second along support 2 towards the side `n1` leans to.
//!
//! **Typestate** ([`plan`], [`Plan::prove`], [`Gusset`]): [`plan`] computes the outline, the
//! levels and the two strips from numbers alone. Only [`Plan::prove`] makes a [`Gusset`], and
//! it does so only when `strip \ material` is empty to the resolution on both supports, so a
//! `Gusset` is a proof, not a flag to remember (the pin's `prepare` returned an outline and
//! left the caller to ask).
//!
//! **Cover rule**: a strip is covered when what is left of it after the support's material is
//! subtracted is no larger than a sliver of the resolution's width all round its edge,
//! `zone × perimeter`. The pin's allowance was `area × 1e-6 + 1e-8`, a relative number with
//! no geometric meaning.
//!
//! | Rust                         | The pin's (`solidcore-ops` `frame_gusset`, kernel `prism::gusset`) |
//! |------------------------------|-----------------------------------------------------------------|
//! | [`Support`]                  | `Face`, `Support`, `SupportData`, `SupportFrames` (no source-body transforms) |
//! | [`coplanar`]                 | `same_plane`, `support_plane`                                    |
//! | [`Support::pick`]            | `support_pick`                                                   |
//! | [`plan`]                     | `plan`                                                           |
//! | [`Plan::prove`], [`prepare`] | `prepare` and its contact test                                   |
//! | [`Gusset::body`]             | the app's extrusion of `Prepared`                                |
//!
//! Not ported: the source/author frame pair and `to_source`/`to_author` (a support's regions are
//! in its own frame; the caller places them), `chain` and the support's loop assembly (scx-planar's
//! `join` chains loose pieces and [`Region::new`] takes holes), the Bézier extents (scx-planar
//! has lines and arcs only), and the record twins (86 R23).

use core::f64::consts::TAU;
use scx_brep::{Brep, Changes};
use std::borrow::Cow;

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_make::{ExtrudeFaces, MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{PlanarError, Region, RegionBooleanError, RegionOp, Segment, boolean};

use crate::member::NoItems;

/// Largest size, offset or distance (mm) a gusset's numbers may have.
pub const MAX_SIZE: f64 = 1e6;

/// Which dimension.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Dim {
    /// The length on the first support.
    Leg1,
    /// The length on the second support.
    Leg2,
    /// The plate's thickness.
    Thickness,
    /// The inner corner relief.
    Relief,
    /// The outer tip clip.
    Clip,
    /// The offset along the joint.
    Offset,
}

impl Dim {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Leg1 => "leg1",
            Self::Leg2 => "leg2",
            Self::Thickness => "thickness",
            Self::Relief => "relief",
            Self::Clip => "clip",
            Self::Offset => "offset",
        }
    }
}

/// Why a gusset was not planned, proved or made: one typed cause.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GussetError {
    /// A support has no material.
    NoMaterial,
    /// Two regions of a support, or the two supports, were built at different resolutions.
    Resolution {
        /// The first.
        first: Resolution,
        /// The one that differs.
        other: Resolution,
    },
    /// A support's frame or a point is not finite.
    NotFinite,
    /// A dimension is not finite, is beyond [`MAX_SIZE`], is negative where it may not be,
    /// or is a leg or thickness not above the resolution.
    Dimension {
        /// Which.
        which: Dim,
        /// Its value.
        value: f64,
    },
    /// Relief and clip leave a leg no longer than the resolution on its support.
    Consumed {
        /// The leg, 1 or 2.
        leg: u8,
        /// What is left of it (mm).
        left: f64,
    },
    /// The clip is as long as the diagonal between the legs' ends: no outline is left.
    ClipTooLong {
        /// The clip (mm).
        clip: f64,
        /// The diagonal's length (mm).
        diagonal: f64,
    },
    /// The supports are parallel: they have no joint line.
    Parallel {
        /// The sine of the angle between their normals (zero).
        sine: f64,
    },
    /// The joint is not within [`MAX_SIZE`] of the supports' frames: nearly parallel planes.
    JointFar {
        /// How far (mm).
        distance: f64,
    },
    /// The two supports share no more than the resolution along the joint.
    NoCommonSpan {
        /// The span they share, negative where they do not meet (mm).
        shared: f64,
    },
    /// Two faces claimed to be one plane are not: the worst distance between them over the
    /// size asked (mm).
    NotCoplanar {
        /// The distance.
        deviation: f64,
    },
    /// The outline or a strip is not a region the planar layer accepts.
    Profile(PlanarError),
    /// A strip is not covered by its support's material.
    Uncovered {
        /// The support, 0 or 1.
        support: usize,
        /// The area of the strip left over (mm²).
        area: f64,
    },
    /// The planar Boolean could not decide.
    Region(RegionBooleanError),
    /// The plate's extrusion refused or failed.
    Make(MakeError),
}

impl GussetError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoMaterial
            | Self::Resolution { .. }
            | Self::NotFinite
            | Self::Dimension { .. }
            | Self::Consumed { .. }
            | Self::ClipTooLong { .. }
            | Self::Parallel { .. }
            | Self::JointFar { .. }
            | Self::NoCommonSpan { .. }
            | Self::NotCoplanar { .. }
            | Self::Uncovered { .. } => ErrorKind::Refused,
            Self::Profile(e) => e.kind(),
            Self::Region(e) => e.kind(),
            Self::Make(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoMaterial => "no_material",
            Self::Resolution { .. } => "resolution",
            Self::NotFinite => "not_finite",
            Self::Dimension { .. } => "dimension",
            Self::Consumed { .. } => "consumed",
            Self::ClipTooLong { .. } => "clip_too_long",
            Self::Parallel { .. } => "parallel",
            Self::JointFar { .. } => "joint_far",
            Self::NoCommonSpan { .. } => "no_common_span",
            Self::NotCoplanar { .. } => "not_coplanar",
            Self::Profile(e) => e.name(),
            Self::Uncovered { .. } => "uncovered",
            Self::Region(_) => "region",
            Self::Make(e) => e.name(),
        }
    }
}

impl core::fmt::Display for GussetError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoMaterial => write!(f, "the support has no material"),
            Self::Resolution { .. } => write!(f, "the regions were built at different resolutions"),
            Self::NotFinite => write!(f, "a support's frame is not finite"),
            Self::Dimension { which, value } => {
                write!(f, "the gusset's {} {value} is out of range", which.name())
            }
            Self::Consumed { leg, left } => write!(
                f,
                "relief and clip leave {left} of leg {leg}, no more than the resolution"
            ),
            Self::ClipTooLong { clip, diagonal } => write!(
                f,
                "a clip of {clip} consumes the outline's diagonal of {diagonal}"
            ),
            Self::Parallel { .. } => write!(f, "the supports are parallel and have no joint"),
            Self::JointFar { distance } => {
                write!(f, "the joint is {distance} from the supports' frames")
            }
            Self::NoCommonSpan { shared } => write!(
                f,
                "the supports share {shared} along the joint, no more than the resolution"
            ),
            Self::NotCoplanar { deviation } => {
                write!(f, "the faces are {deviation} apart, not one plane")
            }
            Self::Profile(e) => write!(f, "the gusset's outline or a strip: {e}"),
            Self::Uncovered { support, area } => write!(
                f,
                "support {support}'s material leaves {area} of the contact strip uncovered"
            ),
            Self::Region(e) => write!(f, "the contact test: {e}"),
            Self::Make(e) => write!(f, "the plate: {e}"),
        }
    }
}

impl core::error::Error for GussetError {}

impl From<PlanarError> for GussetError {
    fn from(e: PlanarError) -> Self {
        Self::Profile(e)
    }
}

impl From<RegionBooleanError> for GussetError {
    fn from(e: RegionBooleanError) -> Self {
        Self::Region(e)
    }
}

impl From<MakeError> for GussetError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

/// A support: a face's plane and the material on it.
#[derive(Debug, Clone)]
pub struct Support {
    frame: Frame,
    regions: Vec<Region>,
}

impl Support {
    /// The support with material `regions` placed in `frame`'s `x, y` plane; the normal is
    /// the frame's `z`.
    ///
    /// # Errors
    ///
    /// [`GussetError::NotFinite`] for a frame with a coordinate not finite;
    /// [`GussetError::NoMaterial`] for no regions; [`GussetError::Resolution`] when the
    /// regions were not all built at one resolution.
    pub fn new(frame: Frame, regions: Vec<Region>) -> Result<Self, GussetError> {
        if !frame.origin().is_finite() {
            return Err(GussetError::NotFinite);
        }
        let first = regions.first().ok_or(GussetError::NoMaterial)?.resolution();
        if let Some(r) = regions.iter().find(|r| r.resolution() != first) {
            return Err(GussetError::Resolution {
                first,
                other: r.resolution(),
            });
        }
        Ok(Self { frame, regions })
    }

    /// The support's frame.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The material.
    #[must_use]
    pub fn regions(&self) -> &[Region] {
        &self.regions
    }

    /// The resolution its regions were built at.
    #[must_use]
    pub fn resolution(&self) -> Resolution {
        self.regions
            .first()
            .map_or(Resolution::DEFAULT, Region::resolution)
    }

    /// `at` moved square onto the support's plane (the pin's `support_pick`).
    #[must_use]
    pub fn pick(&self, at: Point3) -> Point3 {
        let n = self.frame.z().as_vec();
        at - n * n.dot(at - self.frame.origin())
    }

    /// A point of the support's plane in the frame's own coordinates.
    fn local(&self, p: Point3) -> Point2 {
        let d = p - self.frame.origin();
        Point2::new(
            d.dot(self.frame.x().as_vec()),
            d.dot(self.frame.y().as_vec()),
        )
    }

    /// The least and greatest of `d · p` over the material, `d` a unit vector in the plane.
    fn span_along(&self, d: Vec3) -> (f64, f64) {
        let e = (
            d.dot(self.frame.x().as_vec()),
            d.dot(self.frame.y().as_vec()),
        );
        let k = d.dot(self.frame.origin().to_vec());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for region in &self.regions {
            for s in region.outer().segments() {
                let (a, b) = segment_extent(s, e);
                lo = lo.min(a);
                hi = hi.max(b);
            }
        }
        (lo + k, hi + k)
    }
}

/// The least and greatest of `e · p` over the segment: a line's at its ends, an arc's also
/// where its tangent is square to `e` (at `centre ± r e/|e|`) when that lies on the arc.
fn segment_extent(s: &Segment, e: (f64, f64)) -> (f64, f64) {
    let dot = |p: Point2| p.x * e.0 + p.y * e.1;
    let (a, b) = (dot(s.start()), dot(s.end()));
    let (mut lo, mut hi) = (a.min(b), a.max(b));
    let norm = fmath::hypot(e.0, e.1);
    match *s {
        Segment::Circle { centre, radius, .. } => {
            lo = dot(centre) - radius * norm;
            hi = dot(centre) + radius * norm;
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = centre.distance(start);
            let angle = |p: Point2| fmath::atan2(p.y - centre.y, p.x - centre.x);
            let (a0, a1) = (angle(start), angle(end));
            // Angle travelled from `a0` in the arc's sense, to the end and to a direction.
            let from_start = |t: f64| match sense {
                Sense::Forward => (t - a0).rem_euclid(TAU),
                Sense::Reversed => (a0 - t).rem_euclid(TAU),
            };
            let sweep = from_start(a1);
            let up = fmath::atan2(e.1, e.0);
            for t in [up, up + core::f64::consts::PI] {
                if from_start(t) <= sweep {
                    let v = dot(centre) + r * norm * if t == up { 1.0 } else { -1.0 };
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
        }
        // A line, which has no extreme between its ends.
        _ => {}
    }
    (lo, hi)
}

/// Whether the face on plane `other` lies in the plane `first`, to the resolution, over a
/// disc of radius `size` about `other`'s origin: the offset of the origin plus the tilt times
/// the radius (the sine of the angle between the normals, whichever way they point).
///
/// # Errors
///
/// [`GussetError::NotCoplanar`] naming the worst distance when it exceeds the resolution.
pub fn coplanar(
    first: &Frame,
    other: &Frame,
    size: f64,
    res: Resolution,
) -> Result<(), GussetError> {
    let (n, m) = (first.z().as_vec(), other.z().as_vec());
    let deviation = n.dot(other.origin() - first.origin()).abs() + n.cross(m).length() * size;
    if deviation <= res.zone().mm() {
        Ok(())
    } else {
        Err(GussetError::NotCoplanar { deviation })
    }
}

/// The gusset's dimensions (mm).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dimensions {
    /// Length on the first support, from the joint.
    pub leg1: f64,
    /// Length on the second support.
    pub leg2: f64,
    /// Plate thickness along the joint.
    pub thickness: f64,
    /// Inner corner relief: the corner is cut across at this distance along each leg
    /// (zero: none).
    pub relief: f64,
    /// Outer tip clip: each leg's end is cut back, and the diagonal's, by this (zero: none).
    pub clip: f64,
    /// Signed offset of the plate along the joint from the middle of the supports' shared
    /// span.
    pub offset: f64,
}

/// The plate's side of the joint plane.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Placement {
    /// Half the thickness on either side.
    Centre,
    /// All the thickness on the positive side (along the joint direction `n1 × n2`).
    Positive,
    /// All the thickness on the negative side.
    Negative,
}

/// A plan: the outline, the levels and the two strips, from numbers alone, not yet proved
/// against the supports' material.
#[derive(Debug, Clone)]
pub struct Plan {
    frame: Frame,
    profile: Region,
    levels: [f64; 2],
    strips: [Region; 2],
    resolution: Resolution,
}

impl Plan {
    /// The outline's frame: `z` along the joint, `x` along the first leg.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The plate's outline, in [`Plan::frame`]'s `x, y`.
    #[must_use]
    pub const fn profile(&self) -> &Region {
        &self.profile
    }

    /// The two heights along the joint the plate runs between.
    #[must_use]
    pub const fn levels(&self) -> [f64; 2] {
        self.levels
    }

    /// The strip each support must cover, in that support's own frame.
    #[must_use]
    pub const fn strips(&self) -> &[Region; 2] {
        &self.strips
    }

    /// The proof that both strips lie on their supports' material.
    ///
    /// One planar Boolean per support, `strip \ material`: covered when the remainder is no
    /// larger than a sliver of the resolution's width round the strip's edge (module docs).
    /// The work is the Booleans' own.
    ///
    /// # Errors
    ///
    /// [`GussetError::Uncovered`] naming the support and the area left; the Boolean's own
    /// cause ([`GussetError::Region`]: undecided, budget, stop).
    pub fn prove(self, supports: [&Support; 2], cx: &mut Cx<'_>) -> Result<Gusset, GussetError> {
        let mut budget = cx.budget();
        let zone = self.resolution.zone().mm();
        for (i, (support, strip)) in supports.iter().zip(&self.strips).enumerate() {
            let material: Vec<&Region> = support.regions.iter().collect();
            let left = boolean(
                &[strip],
                &material,
                RegionOp::Subtract,
                self.resolution,
                &mut budget,
                cx.stop,
            )?;
            let area: f64 = left.iter().map(|p| p.region.area()).sum();
            let perimeter = 2.0 * (strip_extent(strip));
            if !(area <= zone * perimeter) {
                return Err(GussetError::Uncovered { support: i, area });
            }
        }
        Ok(Gusset {
            frame: self.frame,
            profile: self.profile,
            levels: self.levels,
            work: budget.used(),
        })
    }
}

/// Half a strip's perimeter: its box's width plus height (the strips are rectangles).
fn strip_extent(strip: &Region) -> f64 {
    let ends = (strip.outer().segments().iter()).flat_map(|s| [s.start(), s.end()]);
    Extent2d::hull(ends).map_or(0.0, |b| b.x_length() + b.y_length())
}

/// A gusset proved to rest on both supports: its outline, frame and levels.
#[derive(Debug, Clone)]
pub struct Gusset {
    frame: Frame,
    profile: Region,
    levels: [f64; 2],
    work: u64,
}

/// A plate made: the operation's result and its faces by role.
#[derive(Debug, Clone)]
pub struct Plated {
    /// The body, its changes (none: a new body, 72 S6) and the report.
    pub done: Done<NoItems>,
    /// The extrusion's caps and walls.
    pub faces: ExtrudeFaces,
}

impl Outcome for Plated {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

impl Gusset {
    /// The outline's frame: `z` along the joint, `x` along the first leg.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The plate's outline, in [`Gusset::frame`]'s `x, y`.
    #[must_use]
    pub const fn profile(&self) -> &Region {
        &self.profile
    }

    /// The two heights along the joint the plate runs between (`start < end`).
    #[must_use]
    pub const fn levels(&self) -> [f64; 2] {
        self.levels
    }

    /// The work the proof cost.
    #[must_use]
    pub const fn work(&self) -> u64 {
        self.work
    }

    /// The plate: the outline extruded along the joint between the levels. The caller runs
    /// the result contract (86 R19).
    ///
    /// # Errors
    ///
    /// [`GussetError::Make`] when the extrusion refuses (an outline built at another
    /// resolution than the document's) or fails.
    pub fn body(&self, cx: &mut Cx<'_>) -> Result<Plated, GussetError> {
        let [start, end] = self.levels;
        let made = extrude(
            &self.profile,
            &self.frame,
            Span::new(Length::from_mm(start), Length::from_mm(end)),
            cx,
        )?;
        Ok(Plated {
            done: Done::new(made.body, Changes::default(), Report::empty(self.work)),
            faces: made.faces,
        })
    }
}

fn check(dims: &Dimensions, zone: f64) -> Result<(), GussetError> {
    let all = [
        (Dim::Leg1, dims.leg1, true),
        (Dim::Leg2, dims.leg2, true),
        (Dim::Thickness, dims.thickness, true),
        (Dim::Relief, dims.relief, false),
        (Dim::Clip, dims.clip, false),
        (Dim::Offset, dims.offset, false),
    ];
    for (which, value, size) in all {
        let low = match (size, which) {
            (true, _) => value > zone,
            (false, Dim::Offset) => true,
            (false, _) => value >= 0.0,
        };
        if !(value.is_finite() && value.abs() <= MAX_SIZE && low) {
            return Err(GussetError::Dimension { which, value });
        }
    }
    for (leg, length) in [(1u8, dims.leg1), (2, dims.leg2)] {
        let left = length - dims.relief - dims.clip;
        if !(left > zone) {
            return Err(GussetError::Consumed { leg, left });
        }
    }
    Ok(())
}

/// The strip a leg makes on its support: from `from` to `to` along `leg` from the joint point
/// `origin`, between the plate's levels along `d`, in the support's own coordinates.
fn strip(
    support: &Support,
    origin: Point3,
    leg: Vec3,
    d: Vec3,
    along: [f64; 2],
    levels: [f64; 2],
) -> Result<Region, GussetError> {
    let at = |s: f64, h: f64| support.local(origin + leg * s + d * h);
    let p = [
        at(along[0], levels[0]),
        at(along[1], levels[0]),
        at(along[1], levels[1]),
        at(along[0], levels[1]),
    ];
    Ok(Region::new(polygon(&p), Vec::new(), support.resolution())?)
}

fn polygon(points: &[Point2]) -> Vec<Segment> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect()
}

/// The gusset the supports, dimensions and placement ask for, from numbers alone (module
/// docs): the outline, the levels and the two strips. [`Plan::prove`] checks it against the
/// material.
///
/// # Errors
///
/// [`GussetError::Resolution`] for supports at different resolutions;
/// [`GussetError::Dimension`], [`GussetError::Consumed`] and [`GussetError::ClipTooLong`] for
/// numbers that cannot make a gusset; [`GussetError::Parallel`], [`GussetError::JointFar`] and
/// [`GussetError::NoCommonSpan`] for supports with no usable joint;
/// [`GussetError::Profile`] for an outline or strip the planar layer refuses.
pub fn plan(
    supports: [&Support; 2],
    dims: Dimensions,
    placement: Placement,
) -> Result<Plan, GussetError> {
    let [a, b] = supports;
    let res = a.resolution();
    if b.resolution() != res {
        return Err(GussetError::Resolution {
            first: res,
            other: b.resolution(),
        });
    }
    let zone = res.zone().mm();
    check(&dims, zone)?;
    let Dimensions {
        leg1: l1,
        leg2: l2,
        thickness: t,
        relief: r,
        clip: c,
        offset,
    } = dims;

    let (n1, n2) = (a.frame.z().as_vec(), b.frame.z().as_vec());
    let d = n1.cross(n2);
    let sine2 = d.length_squared();
    let Some(dir) = d.normalized().map(UnitVec3::as_vec) else {
        return Err(GussetError::Parallel { sine: sine2.sqrt() });
    };
    // The legs: in each support's plane, square to the joint, towards the other's normal.
    let u = n2 - n1 * n1.dot(n2);
    let v = n1 - n2 * n1.dot(n2);
    let (Some(u), Some(v)) = (u.normalized(), v.normalized()) else {
        return Err(GussetError::Parallel { sine: sine2.sqrt() });
    };
    let (u, v) = (u.as_vec(), v.as_vec());

    // The joint's point on both planes, with no cancellation as they near parallel.
    let (h1, h2) = (
        n1.dot(a.frame.origin().to_vec()),
        n2.dot(b.frame.origin().to_vec()),
    );
    let mut origin = ((n2.cross(d)) * h1 + d.cross(n1) * h2) / sine2;
    let far = (origin - a.frame.origin().to_vec()).length();
    if !(far <= MAX_SIZE) {
        return Err(GussetError::JointFar { distance: far });
    }
    let (ia, ib) = (a.span_along(dir), b.span_along(dir));
    let (lo, hi) = (ia.0.max(ib.0), ia.1.min(ib.1));
    if !(hi - lo > zone) {
        return Err(GussetError::NoCommonSpan { shared: hi - lo });
    }
    origin = origin + dir * ((lo + hi) * 0.5 - origin.dot(dir) + offset);
    let origin = origin.to_point();
    let levels = match placement {
        Placement::Centre => [-t / 2.0, t / 2.0],
        Placement::Positive => [0.0, t],
        Placement::Negative => [-t, 0.0],
    };
    let strips = [
        strip(a, origin, u, dir, [r, l1 - c], levels)?,
        strip(b, origin, v, dir, [r, l2 - c], levels)?,
    ];

    // The outline, in the frame with z along the joint and x along the first leg.
    let frame = Frame::new(origin, dir, u).ok_or(GussetError::NotFinite)?;
    let (fx, fy) = (frame.x().as_vec(), frame.y().as_vec());
    let at = |p: Vec3| Point2::new(p.dot(fx), p.dot(fy));
    let (p1, p2) = (u * l1, v * l2);
    let diagonal = p2 - p1;
    let length = diagonal.length();
    if !(length > 2.0 * c) {
        return Err(GussetError::ClipTooLong {
            clip: c,
            diagonal: length,
        });
    }
    let mut points = vec![u * r];
    if c > 0.0 {
        points.extend([
            p1 - u * c,
            p1 + diagonal * (c / length),
            p2 - diagonal * (c / length),
            p2 - v * c,
        ]);
    } else {
        points.extend([p1, p2]);
    }
    if r > 0.0 {
        points.push(v * r);
    }
    let points: Vec<Point2> = points.into_iter().map(at).collect();
    let profile = Region::new(polygon(&points), Vec::new(), res)?;
    Ok(Plan {
        frame,
        profile,
        levels,
        strips,
        resolution: res,
    })
}

/// [`plan`] then [`Plan::prove`]: a gusset proved to rest on both supports.
///
/// # Errors
///
/// Those of [`plan`] and [`Plan::prove`].
pub fn prepare(
    supports: [&Support; 2],
    dims: Dimensions,
    placement: Placement,
    cx: &mut Cx<'_>,
) -> Result<Gusset, GussetError> {
    plan(supports, dims, placement)?.prove(supports, cx)
}

impl scx_brep::Located for GussetError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Make(c0) => c0.loci(),
            Self::NoMaterial
            | Self::Resolution { .. }
            | Self::NotFinite
            | Self::Dimension { .. }
            | Self::Consumed { .. }
            | Self::ClipTooLong { .. }
            | Self::Parallel { .. }
            | Self::JointFar { .. }
            | Self::NoCommonSpan { .. }
            | Self::NotCoplanar { .. }
            | Self::Profile(..)
            | Self::Uncovered { .. }
            | Self::Region(..) => Vec::new(),
        }
    }
}
