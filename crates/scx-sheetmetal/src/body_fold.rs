// Written for solidcorex. Apache-2.0.
//! A flat region folded into a one-face sheet on its development's surface ([`fold_region`]), and
//! several sewn into one sheet ([`fold_sew`]) (ported from the pin's ops `develop.rs`, PF1903).
//!
//! | pin (`solidcore-ops/src/develop.rs`) | here |
//! |---|---|
//! | `fold(development, region, at, tolerance) -> Body` | [`fold_region`]`(&Laid, &Region, at, cx) -> Brep`: the bend's fits are within the resolution's approximation, so no tolerance is asked |
//! | the plane's arm: `flat_frame`, then `sweep::planar_faces` of the region's curves | [`flat_frame`], then [`scx_make::face`] of the region on the plane of that frame (the flat's coordinates are the plane's uv) |
//! | the cylinder's arm: `fold_face`, then `sheet_record` and `canonical` (a record written by hand: vertices, edges and their uses, NURBS forms, pcurves fitted) | the region laid on the plane its chart's points lie in, in the frame of the bend that folds the chart (`ChartBend`), as one sheet ([`scx_make::face`]), then that bend of the sheet ([`scx_deform::deform`]): a ruling folds to a line, a parallel to a circle and a slanted line to its helix, the bend's certified fit within the resolution with its pcurve on the folded cylinder; an arc to the bend's fit of its image |
//! | `placeholder` (a dummy pcurve before the fit) | not needed: the deformation writes the pcurves |
//! | `fold_sew(pieces, at, tolerance) -> Sewn` | [`fold_sew`]: the pieces folded, joined ([`compound`]) and sewn within `tolerance` ([`sew_within`], [`Want::Sheets`]) |
//! | `at_face` naming a piece | [`FoldError::Piece`] |
//!
//! The pin wrote the folded face's record with its own sides (a shell entry used against the
//! surface's normal for a mirrored development); an scx sheet's face bounds the outside on
//! both sides, so the folded face is the region's on its surface's uv, outer loop
//! counter-clockwise ([`Region::new`] orients it).

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, PartError, compound};
use scx_deform::{DeformError, deform};
use scx_make::{Bound, MakeError, face};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Loop, Region};
use scx_stitch::{Sewn, StitchError, Want, sew_within};
use scx_surface::{Plane, Surface};

use crate::face_chart::{ChartRefusal, FaceChart};
use crate::folded::{ChartBend, FoldRefusal, flat_frame, mirror};
use crate::laid::Laid;

/// Why a flat region is not folded into a sheet, or the pieces not sewn.
#[derive(Debug)]
#[non_exhaustive]
pub enum FoldError {
    /// `at` not finite, or the sewing's `tolerance` not finite and above 0.
    NotFinite,
    /// No piece to fold.
    NoPieces,
    /// The development's surface has no chart.
    Chart(ChartRefusal),
    /// The kernel's fold refuses (a surface with no fold, a depth past the axis).
    Fold(FoldRefusal),
    /// scx-make refuses the face.
    Make(MakeError),
    /// The bend of the flat sheet onto the cylinder refuses (a region past half a turn either
    /// way of its middle, an image not fitted within the resolution).
    Deform(DeformError),
    /// Piece `piece` of [`fold_sew`] refuses.
    Piece {
        /// The piece.
        piece: usize,
        /// Why.
        why: Box<FoldError>,
    },
    /// The folded pieces are not joined into one body.
    Join(PartError),
    /// The sewing refuses.
    Sew(StitchError),
}

impl fmt::Display for FoldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a depth or a tolerance is not finite"),
            Self::NoPieces => f.write_str("no piece to fold"),
            Self::Chart(r) => write!(f, "the surface has no chart: {r}"),
            Self::Fold(r) => write!(f, "the fold refuses: {r}"),
            Self::Make(r) => write!(f, "the folded face is not made: {r}"),
            Self::Deform(r) => write!(f, "the flat sheet is not bent onto the cylinder: {r}"),
            Self::Piece { piece, why } => write!(f, "piece {piece}: {why}"),
            Self::Join(r) => write!(f, "the folded pieces are not joined: {r}"),
            Self::Sew(r) => write!(f, "the folded pieces are not sewn: {r}"),
        }
    }
}

impl core::error::Error for FoldError {}

/// The flat `region` (in the flat frame) folded onto `laid`'s surface `at` along its natural
/// normal, as a one-face sheet. A plane's flat lies on one frame ([`flat_frame`]). A cylinder's
/// is the bend of the chart ([`ChartBend`], turned to the region's angles where it must be): the
/// region is laid as one sheet on the plane its chart's points lie in, in the bend's frame, and
/// bent ([`deform`]). Each edge is its bend's image: a ruling a line, a parallel a circle, a
/// slanted line its helix and any other curve the bend's certified fit within the resolution,
/// each fit's bound recorded on its edge. Any other surface is refused
/// ([`FoldRefusal::NoExactImage`]).
///
/// # Errors
/// [`FoldError::NotFinite`]; [`FoldError::Chart`] for a surface with no chart at the
/// development's depth; [`FoldError::Fold`] for a depth past the axis or a surface with no
/// fold; [`FoldError::Make`] where the flat sheet is refused; [`FoldError::Deform`] where the
/// bend refuses it (a region past half a turn either way of its middle, an image not fitted).
pub fn fold_region(
    laid: &Laid,
    region: &Region,
    at: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, FoldError> {
    if !at.is_finite() {
        return Err(FoldError::NotFinite);
    }
    let chart = FaceChart::of(&laid.surface, laid.depth).map_err(FoldError::Chart)?;
    let (placement, mirrored) = (&laid.placement, laid.mirrored);
    let cylinder = match &laid.surface {
        Surface::Plane(_) => {
            let frame = flat_frame(&chart, placement, mirrored, at).map_err(FoldError::Fold)?;
            let plane = Surface::Plane(Plane::new(frame));
            return face(&plane, &Bound::Region(region.clone()), cx)
                .map(|m| m.body)
                .map_err(FoldError::Make);
        }
        Surface::Cylinder(c) => c,
        _ => return Err(FoldError::Fold(FoldRefusal::NoExactImage)),
    };
    // The bend carries it through more places than its flat's, which alone are asked about (PF10945).
    region
        .stands_unrounded()
        .map_err(|e| FoldError::Make(e.into()))?;
    let sense = cylinder.sense().sign();
    let neutral = cylinder.radius().mm() + sense * chart.depth();
    let r_at = cylinder.radius().mm() + sense * at;
    // The flat's points in the chart: the placement undone, then mirrored.
    let inv = placement.inverse();
    let to_chart = |p: Point2| mirror(inv.point(p), mirrored);
    let (lo, hi) = core::iter::once(region.outer())
        .chain(region.holes())
        .flat_map(Loop::segments)
        .flat_map(|s| [s.start(), s.end()])
        .map(|p| to_chart(p).x)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
    if !(lo.is_finite() && hi.is_finite()) {
        return Err(FoldError::NotFinite);
    }
    let fold = ChartBend::new(
        cylinder,
        neutral,
        r_at,
        ChartBend::mid_for(lo / neutral, hi / neutral),
    )
    .map_err(FoldError::Fold)?;
    // The flat frame's origin and axes in the bend's frame: the flat's coordinates are the
    // plane's uv there.
    let axis = |v: Vec2| fold.along(mirror(inv.vector(v).to_point(), mirrored).to_vec());
    let (ax, ay) = (axis(Vec2::new(1.0, 0.0)), axis(Vec2::new(0.0, 1.0)));
    let origin = fold.local(to_chart(Point2::ORIGIN));
    let frame = Frame::new(origin, ax.cross(ay), ax).ok_or(FoldError::NotFinite)?;
    let flat = face(
        &Surface::Plane(Plane::new(frame)),
        &Bound::Region(region.clone()),
        cx,
    )
    .map_err(FoldError::Make)?;
    deform(&flat.body, &fold.map, cx)
        .map(|d| d.body)
        .map_err(FoldError::Deform)
}

/// The pieces, each folded ([`fold_region`]), joined into one body and sewn within `tolerance`:
/// ends and open edges of different pieces that close are one ([`sew_within`],
/// [`Want::Sheets`]). A piece's refusal names it.
///
/// # Errors
/// [`FoldError::NotFinite`] for `at` not finite or `tolerance` not finite and above 0;
/// [`FoldError::NoPieces`]; [`FoldError::Piece`] with [`fold_region`]'s refusal;
/// [`FoldError::Join`] and [`FoldError::Sew`] for the join's and the sewing's.
pub fn fold_sew(
    pieces: &[(Laid, Region)],
    at: f64,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Sewn, FoldError> {
    if !(at.is_finite() && tolerance.is_finite() && tolerance > 0.0) {
        return Err(FoldError::NotFinite);
    }
    if pieces.is_empty() {
        return Err(FoldError::NoPieces);
    }
    let mut bodies = Vec::with_capacity(pieces.len());
    for (piece, (laid, region)) in pieces.iter().enumerate() {
        bodies.push(
            fold_region(laid, region, at, cx).map_err(|why| FoldError::Piece {
                piece,
                why: Box::new(why),
            })?,
        );
    }
    let refs: Vec<&Brep> = bodies.iter().collect();
    let (joined, _) = compound(&refs, cx.doc).map_err(FoldError::Join)?;
    sew_within(&joined, Length::from_mm(tolerance), Want::Sheets, cx).map_err(FoldError::Sew)
}

impl scx_brep::Located for FoldError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Make(c0) => c0.loci(),
            Self::Deform(c0) => c0.loci(),
            Self::Piece { why, .. } => why.loci(),
            Self::Join(c0) => c0.loci(),
            Self::Sew(c0) => c0.loci(),
            Self::NotFinite | Self::NoPieces | Self::Chart(..) | Self::Fold(..) => Vec::new(),
        }
    }
}
