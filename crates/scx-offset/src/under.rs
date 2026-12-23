// Written for solidcorex. Apache-2.0.
//! Where an emboss on a freeform face offsets it (pin #23360, SolidCraft #21347): only the part
//! of the face under the profiles' boxes, so a pole elsewhere on the face is never offset and
//! a large face is not offset whole (PF4953, PF5307).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `cad_geom::emboss_patch::patch_outline` | [`patch_outline`] (whole) |
//! | `cad_geom::emboss_patch::picked_pieces` | [`picked_pieces`] (whole) |
//! | `solidcore_ops::emboss::pieces_of` | [`pieces_of`] (whole: a point inside each face of the cut by `Face::inner_point`, the pin's `CalculateAnInternalPoint`; on the face by [`scx_bodyq::face_contains`] at the body's coincidence, where the pin reads the two records' tolerance) |
//! | `solidcore_ops::emboss::joined_groups` | [`joined_groups`] (whole) |
//! | `solidcore_ops::emboss::reaches_pole` | [`reaches_pole`] (whole: a vertex's uv by [`scx_bodyq::face_uv`], the pole by [`Surface::collapse`], the pin's `pole_within`) |
//! | SolidCraft's `emboss_slab_under` (kernel-solidcore `surfaces.rs`) | [`slab_under`]: the same steps in scx's calls (below) |
//!
//! Here, not in `scx-plastic` beside the emboss: the slab is an offset of the part of a face
//! under boxes, built from the core crates' calls alone, and a family crate may depend on no
//! other family crate in any table, so an emboss on a swept wall (`scx-paths`) could not be
//! tested where the emboss lives.
//!
//! `slab_under` follows the pin's steps: each profile's outline boxed by [`patch_outline`]
//! with the slab's reach; the boxes extruded along the sketch normal through the body; the
//! body cut down to them (an intersection); the cut's pieces of the face ([`pieces_of`]),
//! grouped ([`joined_groups`]) and picked ([`picked_pieces`]) by their distance from the
//! pick; a pole refused ([`reaches_pole`]); the picked pieces offset to `lo`
//! ([`offset_sheets`]) and thickened by `hi - lo` ([`thicken`]).
//! pin-shape: the box's heights come from the body's bounding box, which holds the body as the
//! pin's exact bounds do (the extrusion only has to run through the body); the sheet is
//! thickened in one call where the pin thickens each lump and joins them (scx's thicken takes a
//! sheet of several pieces).

use scx_bodyq::{BodyqError, closest_to_point, face_contains, face_uv};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::{Join, OffsetError, OffsetSheetsError, Thicken, offset_sheets, thicken};

/// Samples a segment of a profile's outline is read at for its box (the pin reads the outline
/// as a polyline within 1e-4; a box of lines is read exactly at its corners either way).
const SAMPLES: usize = 64;

/// Why [`slab_under`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SlabUnderError {
    /// No profiles, `lo` and `hi` not finite or not in order, a profile with no box, or a body
    /// with no box.
    Params,
    /// The boxes' extrusion was refused.
    Make(scx_make::MakeError),
    /// A Boolean (the boxes joined, the body cut to them) was refused.
    Boolean(scx_boolean::BooleanError),
    /// Reading the pieces of the cut face was refused.
    Query(BodyqError),
    /// The collapse test of a piece's surface was refused ([`reaches_pole`]).
    Surface(scx_surface::SurfaceError),
    /// The offset of the picked pieces was refused.
    Sheets(OffsetSheetsError),
    /// The thicken of their offset was refused.
    Thicken(OffsetError),
}

impl SlabUnderError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Params => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Query(e) => e.kind(),
            Self::Surface(e) => e.kind(),
            Self::Sheets(e) => e.kind(),
            Self::Thicken(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for SlabUnderError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let lead = "the slab under the emboss's profiles";
        match self {
            Self::Params => write!(
                f,
                "{lead}: no profiles, a depth not in order, or a profile or body with no box"
            ),
            Self::Make(e) => write!(f, "{lead}: the profiles' boxes could not be built: {e}"),
            Self::Boolean(e) => write!(f, "{lead}: the body could not be cut to the boxes: {e}"),
            Self::Query(e) => write!(f, "{lead}: the face's pieces could not be read: {e}"),
            Self::Surface(e) => {
                write!(
                    f,
                    "{lead}: a piece's surface could not be tested for a pole: {e}"
                )
            }
            Self::Sheets(e) => write!(f, "{lead}: the pieces could not be offset: {e}"),
            Self::Thicken(e) => write!(f, "{lead}: the offset could not be thickened: {e}"),
        }
    }
}

impl core::error::Error for SlabUnderError {}

/// A profile's outline sampled: the points of every segment of the outer loop.
fn outline(region: &Region) -> Vec<Point2> {
    let mut out = Vec::new();
    for s in region.outer().segments() {
        for k in 0..SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            out.push(s.point_at(k as f64 / SAMPLES as f64));
        }
    }
    out
}

/// The outline, on the sketch plane, of the box an emboss cuts its face down to: the bounds of
/// the profiles' `points`, widened by `reach`, the farthest any point of the emboss's slab lies
/// from the face. Counter-clockwise from the lowest corner; `None` for no points, a point or a
/// reach that is not finite, or a negative reach (the pin's `patch_outline`).
#[must_use]
pub fn patch_outline(points: &[Point2], reach: f64) -> Option<[Point2; 4]> {
    if !(reach.is_finite() && reach >= 0.0)
        || points.iter().any(|p| !(p.x.is_finite() && p.y.is_finite()))
    {
        return None;
    }
    let (first, rest) = points.split_first()?;
    let (mut lo, mut hi) = (*first, *first);
    for p in rest {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let (lo, hi) = (
        Point2::new(lo.x - reach, lo.y - reach),
        Point2::new(hi.x + reach, hi.y + reach),
    );
    Some([lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)])
}

/// Of the pieces of a face inside boxes from [`patch_outline`] on the sketch plane `frame`,
/// each given by a point `inside` it, the `group` of pieces joined edge to edge it belongs to
/// and its `distance` from the pick, those an emboss raises: under each set of boxes that meet
/// (within `tol`), which are cut as one outline, the group nearest the pick. The pieces on the
/// far side of a closed body are left out. Indices into `inside`, ascending, each once; `None`
/// where two groups under a set are as near the pick, within `tol` (the pin's
/// `picked_pieces`).
#[must_use]
pub fn picked_pieces(
    frame: &Frame,
    boxes: &[[Point2; 4]],
    inside: &[Point3],
    group: &[usize],
    distance: &[f64],
    tol: f64,
) -> Option<Vec<usize>> {
    let (origin, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
    let group_distance = |g: usize| {
        (0..inside.len())
            .filter(|j| group.get(*j) == Some(&g))
            .filter_map(|j| distance.get(j).copied())
            .fold(f64::INFINITY, f64::min)
    };
    let meet = |[a_lo, _, a_hi, _]: &[Point2; 4], [b_lo, _, b_hi, _]: &[Point2; 4]| {
        a_lo.x - tol <= b_hi.x
            && b_lo.x - tol <= a_hi.x
            && a_lo.y - tol <= b_hi.y
            && b_lo.y - tol <= a_hi.y
    };
    // Each box's set: the lowest index among the boxes it meets, directly or through others.
    let mut set: Vec<usize> = (0..boxes.len()).collect();
    let mut changed = true;
    while changed {
        changed = false;
        for (i, a) in boxes.iter().enumerate() {
            for (j, b) in boxes.iter().enumerate() {
                let lower = set.get(j).copied().filter(|_| meet(a, b));
                if let (Some(lower), Some(label)) = (lower, set.get_mut(i))
                    && lower < *label
                {
                    *label = lower;
                    changed = true;
                }
            }
        }
    }
    let mut out = Vec::new();
    for root in 0..boxes.len() {
        // A label that is not its own set's root has no boxes and takes nothing.
        let mut under: Vec<(f64, usize)> = inside
            .iter()
            .enumerate()
            .filter(|(_, p)| {
                let w = **p - origin;
                let (u, v) = (w.dot(x), w.dot(y));
                boxes.iter().zip(&set).any(|([lo, _, hi, _], s)| {
                    *s == root
                        && (lo.x - tol..=hi.x + tol).contains(&u)
                        && (lo.y - tol..=hi.y + tol).contains(&v)
                })
            })
            .filter_map(|(i, _)| group.get(i).copied())
            .map(|g| (group_distance(g), g))
            .collect();
        under.sort_by(|a, b| a.0.total_cmp(&b.0));
        under.dedup_by_key(|(_, g)| *g);
        match under.as_slice() {
            [] => {}
            [(first, _), (second, _), ..] if second - first <= tol => return None,
            [(_, g), ..] => out.extend((0..inside.len()).filter(|j| group.get(*j) == Some(g))),
        }
    }
    out.sort_unstable();
    out.dedup();
    Some(out)
}

/// The faces of `cut`, a cut of `body`, that are pieces of `body`'s face `face`: those on
/// the same kind of surface with a point inside them on `face`, each with that point (the
/// pin's `pieces_of`). A face of the cut with no interior point is no piece.
///
/// # Errors
///
/// [`scx_bodyq::face_contains`]'s: a face `body` does not have, an inversion not taken,
/// Exhausted or Cancelled.
pub fn pieces_of(
    body: &Brep,
    face: FaceId,
    cut: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, Point3)>, BodyqError> {
    let Some(kind) = body
        .face(face)
        .map(|f| core::mem::discriminant(f.surface()))
    else {
        // face_contains names the absent face
        face_contains(body, face, Point3::ORIGIN, budget, stop)?;
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for f in cut.faces() {
        if core::mem::discriminant(f.surface()) != kind {
            continue;
        }
        let Some(p) = f.inner_point() else { continue };
        if face_contains(body, face, p, budget, stop)? {
            out.push((f.id(), p));
        }
    }
    Ok(out)
}

/// For each of `faces` of `body`, the group of them it is joined to edge to edge: the
/// position in `faces` of the first of its group (the pin's `joined_groups`).
#[must_use]
pub fn joined_groups(body: &Brep, faces: &[FaceId]) -> Vec<usize> {
    let mut group: Vec<usize> = (0..faces.len()).collect();
    let mut changed = true;
    while changed {
        changed = false;
        for edge in body.edges() {
            let on: Vec<usize> = edge
                .uses()
                .filter_map(|u| faces.iter().position(|&f| f == u.face().id()))
                .collect();
            let Some(least) = on.iter().filter_map(|&i| group.get(i).copied()).min() else {
                continue;
            };
            for &i in &on {
                if let Some(g) = group.get_mut(i)
                    && *g != least
                {
                    *g = least;
                    changed = true;
                }
            }
        }
    }
    group
}

/// Whether any of `faces` of `body` has a vertex at a pole of its surface, within the
/// vertex's accuracy and the body's coincidence. Only a pole at a vertex is found (a revolved
/// face carries its pole as one); a pole inside a face is not (the pin's `reaches_pole`).
///
/// # Errors
///
/// [`SlabUnderError::Query`]: [`scx_bodyq::face_uv`]'s for a face the body does not have or a
/// vertex the inversion does not place; [`SlabUnderError::Surface`]: the collapse test's.
pub fn reaches_pole(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SlabUnderError> {
    let zone = body.resolution().zone().mm();
    for &id in faces {
        let Some(face) = body.face(id) else {
            // face_uv names the absent face
            face_uv(body, id, Point3::ORIGIN, budget, stop).map_err(SlabUnderError::Query)?;
            continue;
        };
        for u in face.uses() {
            let v = u.start();
            let reach = v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone));
            let foot = face_uv(body, id, v.point(), budget, stop).map_err(SlabUnderError::Query)?;
            let collapse = face
                .surface()
                .may_collapse(foot.uv, reach)
                .map_err(SlabUnderError::Surface)?;
            if collapse {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Why an emboss on a freeform face has no slab of only the part of the face under its
/// profiles ([`slab_under`]); the caller refuses or offsets the whole face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoCroppedSlab {
    /// A piece of the face under the profiles reaches a pole, where the face is not offset.
    Pole,
    /// The pick is as near two sides of the body under a profile.
    TwoSides,
    /// No piece of the face was found under the profiles.
    NoPiece,
}

/// The slab between offsets `lo` and `hi` of the part of face `face` of `body` under the
/// boxes of the profiles `regions` (on the sketch plane `plane`, run through the body), on the
/// side picked at `at`, so a pole elsewhere on a freeform face is not offset and a large face
/// is not offset whole (SolidCraft's `emboss_slab_under`, pin #23360). The inner answer says
/// why there is no such slab, for the emboss to refuse or to offset the whole face instead.
///
/// # Errors
///
/// [`SlabUnderError::Params`] for no profiles, `lo` and `hi` not finite or not in order;
/// [`SlabUnderError::Make`] for the boxes' extrusion; [`SlabUnderError::Boolean`] for the
/// cut; [`SlabUnderError::Query`] and [`SlabUnderError::Surface`] for reading the pieces;
/// [`SlabUnderError::Sheets`] and [`SlabUnderError::Thicken`] for the offset and the thicken.
#[allow(clippy::too_many_arguments)]
pub fn slab_under(
    body: &Brep,
    face: FaceId,
    at: Point3,
    plane: &Frame,
    regions: &[Region],
    lo: f64,
    hi: f64,
    cx: &mut Cx<'_>,
) -> Result<Result<Brep, NoCroppedSlab>, SlabUnderError> {
    let params = || SlabUnderError::Params;
    if regions.is_empty() || !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return Err(params());
    }
    let reach = hi - lo;
    let outlines = regions
        .iter()
        .map(|r| patch_outline(&outline(r), reach).ok_or_else(params))
        .collect::<Result<Vec<_>, _>>()?;
    let res = cx.doc.resolution();
    let mut boxes = Vec::with_capacity(outlines.len());
    for o in &outlines {
        let segs = o
            .iter()
            .zip(o.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        boxes.push(Region::new(segs, Vec::new(), res).map_err(|e| SlabUnderError::Make(e.into()))?);
    }
    // The boxes run through the body: from below its box to above it, along the normal.
    let bounds = body.bounding_box().ok_or(SlabUnderError::Params)?;
    let (o, n) = (plane.origin(), Vec3::from(plane.z()));
    let (h0, h1) = bounds
        .corners()
        .iter()
        .map(|p| (*p - o).dot(n))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
            (l.min(x), h.max(x))
        });
    let span = Span::new(Length::from_mm(h0 - reach), Length::from_mm(h1 + reach));
    let mut hull: Option<Brep> = None;
    for b in &boxes {
        let prism = extrude(b, plane, span, cx)
            .map_err(SlabUnderError::Make)?
            .body;
        hull = Some(match hull {
            None => prism,
            Some(h) => {
                boolean(&h, &prism, BooleanOp::Union, cx)
                    .map_err(SlabUnderError::Boolean)?
                    .body
            }
        });
    }
    let hull = hull.ok_or_else(params)?;
    let crop = boolean(body, &hull, BooleanOp::Intersect, cx)
        .map_err(SlabUnderError::Boolean)?
        .body;
    if crop.faces().len() == 0 {
        return Ok(Err(NoCroppedSlab::NoPiece));
    }
    let query = SlabUnderError::Query;
    let mut budget = cx.budget();
    let found = pieces_of(body, face, &crop, &mut budget, cx.stop).map_err(query)?;
    let faces: Vec<FaceId> = found.iter().map(|(f, _)| *f).collect();
    let inside: Vec<Point3> = found.iter().map(|(_, p)| *p).collect();
    let group = joined_groups(&crop, &faces);
    let mut distance = Vec::with_capacity(faces.len());
    for f in &faces {
        let near = closest_to_point(&crop, &[*f], &[], at, &mut budget, cx.stop)
            .map_err(query)?
            .ok_or(SlabUnderError::Params)?;
        distance.push(near.distance.mm());
    }
    let tol = res.zone().mm();
    let Some(picked) = picked_pieces(plane, &outlines, &inside, &group, &distance, tol) else {
        return Ok(Err(NoCroppedSlab::TwoSides));
    };
    let pieces: Vec<FaceId> = picked
        .iter()
        .filter_map(|&i| faces.get(i).copied())
        .collect();
    if pieces.is_empty() {
        return Ok(Err(NoCroppedSlab::NoPiece));
    }
    if reaches_pole(&crop, &pieces, &mut budget, cx.stop)? {
        return Ok(Err(NoCroppedSlab::Pole));
    }
    // the pin's offset tolerance: a ten-millionth of the body's size, at least 1e-7
    let aim = (bounds.size().length() * 1e-7).max(1e-7);
    let asks: Vec<(FaceId, Length)> = pieces.iter().map(|&f| (f, Length::from_mm(lo))).collect();
    let sheet = offset_sheets(&crop, &asks, aim, cx).map_err(SlabUnderError::Sheets)?;
    let slab = thicken(
        &sheet.done.body,
        Thicken::Out(Length::from_mm(reach)),
        Join::Extend,
        cx,
    )
    .map_err(SlabUnderError::Thicken)?;
    Ok(Ok(slab.body))
}

impl scx_brep::Located for SlabUnderError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Query(c0) => c0.loci(),
            Self::Sheets(c0) => c0.loci(),
            Self::Thicken(c0) => c0.loci(),
            Self::Params | Self::Make(..) | Self::Boolean(..) | Self::Surface(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::{patch_outline, picked_pieces};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};

    fn p2(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn sq(lo: (f64, f64), hi: (f64, f64)) -> [Point2; 4] {
        [
            p2(lo.0, lo.1),
            p2(hi.0, lo.1),
            p2(hi.0, hi.1),
            p2(lo.0, hi.1),
        ]
    }

    fn xy() -> Frame {
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
    }

    /// The pin's `under_each_box_the_piece_nearest_the_pick_is_kept`.
    #[test]
    fn under_each_box_the_piece_nearest_the_pick_is_kept() {
        let boxes = [sq((-2.0, -2.0), (2.0, 2.0)), sq((8.0, -2.0), (12.0, 2.0))];
        let inside = [
            Point3::new(0.0, 0.0, 5.0),
            Point3::new(0.0, 0.0, -5.0),
            Point3::new(10.0, 0.0, -5.0),
            Point3::new(30.0, 0.0, 5.0),
            Point3::new(1.0, 1.0, 5.0),
        ];
        let group = [0, 1, 2, 3, 0];
        let above = [4.0, 14.0, 14.0, 4.0, 4.0];
        let below = [14.0, 4.0, 4.0, 14.0, 14.0];
        let f = xy();
        assert_eq!(
            picked_pieces(&f, &boxes, &inside, &group, &above, 1e-6),
            Some(vec![0, 2, 4])
        );
        assert_eq!(
            picked_pieces(&f, &boxes, &inside, &group, &below, 1e-6),
            Some(vec![1, 2])
        );
        let level = [4.0; 5];
        assert_eq!(
            picked_pieces(&f, &boxes, &inside, &group, &level, 1e-6),
            None
        );
    }

    /// The pin's `overlapping_boxes_keep_one_side_together`.
    #[test]
    fn overlapping_boxes_keep_one_side_together() {
        let boxes = [sq((-2.0, -2.0), (2.0, 2.0)), sq((1.0, -2.0), (5.0, 2.0))];
        for inside in [
            [Point3::new(-1.0, 0.0, 5.0), Point3::new(4.0, 0.0, -5.0)],
            [Point3::new(4.0, 0.0, 5.0), Point3::new(-1.0, 0.0, -5.0)],
        ] {
            assert_eq!(
                picked_pieces(&xy(), &boxes, &inside, &[0, 1], &[4.0, 14.0], 1e-6),
                Some(vec![0])
            );
        }
    }

    /// The pin's `the_outline_is_the_points_bounds_widened_by_the_reach`.
    #[test]
    fn the_outline_is_the_points_bounds_widened_by_the_reach() {
        let got = patch_outline(&[p2(-3.0, 8.0), p2(3.0, 12.0), p2(0.0, 10.0)], 1.5);
        assert_eq!(got, Some(sq((-4.5, 6.5), (4.5, 13.5))));
    }

    /// The pin's `no_points_or_a_bad_reach_have_no_outline`.
    #[test]
    fn no_points_or_a_bad_reach_have_no_outline() {
        assert_eq!(patch_outline(&[], 1.0), None);
        assert_eq!(patch_outline(&[p2(0.0, 0.0)], -1.0), None);
        assert_eq!(patch_outline(&[p2(0.0, f64::NAN)], 1.0), None);
    }
}
