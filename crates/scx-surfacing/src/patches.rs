// Written for solidcorex. Apache-2.0.
//! [`patch_sheet`]: tensor patches laid side by side in one parameter plane, such as a
//! T-spline's Bézier elements, as one sewn open sheet (row KC-5; SolidCraft's kernel crate
//! `tspline_sheet` / `patch_faces`, `crates/kernel/src/tspline.rs`).
//!
//! Each patch is a face on its own surface over its whole domain, which is its box in the
//! shared parameter plane. A side that a neighbour's corner lands on (a T-junction) is cut
//! there, so both faces bound the same pieces: every edge is an exact iso-curve of its patch
//! (scx-brep's iso-line writer) and every pcurve the side's segment. The faces are then joined
//! by [`stitch`], which makes the coincident corners one vertex and the coincident pieces one
//! edge, proved; a pair it cannot prove is left open and reported, never guessed.
//!
//! | SolidCraft | here |
//! |---|---|
//! | `tspline_sheet`: a regular T-mesh as one tensor face | the caller's choice: [`scx_make::nurbs_sheet`] of its tensor surface (the T-spline type is the app's) |
//! | `patch_faces`: corners keyed by their parameter bits, sides split at neighbours' corners, edges shared by key | the same keys and splits; the sharing by [`stitch`] |
//! | `bezier_segment` edges, `uv_line` pcurves | iso-curves of each patch (knot insertion), the segment as pcurve |
//! | tolerance `max(1e-6 diagonal, 1e-5)` | the document's resolution |

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::sync::Arc;

use scx_brep::Brep;
use scx_brep::iso_face::iso_sheet;
use scx_brep::op::Cx;
use scx_make::MakeError;
use scx_num::error::ErrorKind;
use scx_num::key_bits;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::NurbsSurface;
use scx_stitch::{StitchError, Stitched, Want, stitch};
use scx_surface::Surface;

/// Why [`patch_sheet`] made no sheet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PatchSheetError {
    /// No patches were given.
    Empty,
    /// A patch's face was not made (its writer's refusal or limit).
    Patch {
        /// The patch, an index into those given.
        patch: usize,
        /// Why.
        error: MakeError,
    },
    /// The faces were not joined.
    Stitch(StitchError),
}

impl PatchSheetError {
    /// The cause's kind: the caller's input, or a method's limit.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Empty => ErrorKind::Refused,
            Self::Patch { error, .. } => error.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }
}

impl fmt::Display for PatchSheetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("no patches were given"),
            Self::Patch { patch, error } => write!(f, "patch {patch}: {error}"),
            Self::Stitch(e) => write!(f, "the patches were not joined: {e}"),
        }
    }
}

impl std::error::Error for PatchSheetError {}

/// The sheet of `patches`, each over its whole domain, its box in one parameter plane they
/// share: a face per patch, a side cut where another patch's corner lies on it, the faces
/// stitched into one sheet. The front of each face is the side of its surface's normal.
///
/// # Errors
///
/// [`PatchSheetError::Empty`] for no patches; [`PatchSheetError::Patch`] for a patch whose
/// face the iso-line writer does not make (as [`scx_make::nurbs_sheet`]); the stitch's
/// refusals and limits as [`PatchSheetError::Stitch`].
pub fn patch_sheet(
    patches: &[NurbsSurface<3>],
    cx: &mut Cx<'_>,
) -> Result<Stitched, PatchSheetError> {
    if patches.is_empty() {
        return Err(PatchSheetError::Empty);
    }
    // Corner values on each line of constant t (their s) and of constant s (their t).
    let mut on_t: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    let mut on_s: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
    for p in patches {
        let d = p.domain();
        let (s, t) = (d.x_interval(), d.y_interval());
        for sv in [s.min(), s.max()] {
            for tv in [t.min(), t.max()] {
                on_t.entry(key_bits(tv)).or_default().insert(key_bits(sv));
                on_s.entry(key_bits(sv)).or_default().insert(key_bits(tv));
            }
        }
    }
    let mut sheets: Vec<Brep> = Vec::with_capacity(patches.len());
    for (i, p) in patches.iter().enumerate() {
        cx.stop.check().map_err(|e| PatchSheetError::Patch {
            patch: i,
            error: MakeError::from(e),
        })?;
        let d = p.domain();
        let ([s0, s1], [t0, t1]) = (
            [d.x_interval().min(), d.x_interval().max()],
            [d.y_interval().min(), d.y_interval().max()],
        );
        // The four sides counter-clockwise in (s, t): t = t0 rising, s = s1 rising, t = t1
        // falling, s = s0 falling; each cut at the corners on its line.
        let mut segs: Vec<[Point2; 2]> = Vec::new();
        for (along_s, fixed, from, to) in [
            (true, t0, s0, s1),
            (false, s1, t0, t1),
            (true, t1, s1, s0),
            (false, s0, t1, t0),
        ] {
            let line = if along_s {
                on_t.get(&key_bits(fixed))
            } else {
                on_s.get(&key_bits(fixed))
            };
            let (lo, hi) = (from.min(to), from.max(to));
            let mut cuts: Vec<f64> = line
                .into_iter()
                .flatten()
                .map(|&b| f64::from_bits(b))
                .filter(|&x| x > lo && x < hi)
                .collect();
            // The line has them by their bits, in which every negative number comes after the
            // positive ones, and -2 after -1.
            cuts.sort_by(f64::total_cmp);
            if from > to {
                cuts.reverse();
            }
            let mut at = from;
            for x in cuts.into_iter().chain([to]) {
                let pt = |w: f64| {
                    if along_s {
                        Point2::new(w, fixed)
                    } else {
                        Point2::new(fixed, w)
                    }
                };
                segs.push([pt(at), pt(x)]);
                at = x;
            }
        }
        let surface = Surface::Nurbs(Arc::new(p.clone()));
        let (body, _) = iso_sheet(&surface, p, vec![segs], false, &mut cx.budget(), *cx.doc)
            .map_err(|e| PatchSheetError::Patch {
                patch: i,
                error: MakeError::from(e),
            })?;
        sheets.push(body);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    stitch(&refs, Want::Sheets, cx).map_err(PatchSheetError::Stitch)
}

impl scx_brep::Located for PatchSheetError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Patch { error, .. } => error.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::Empty => Vec::new(),
        }
    }
}
