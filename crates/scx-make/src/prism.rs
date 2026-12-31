// Written for solidcorex. Apache-2.0.
//! The prism of several planar regions: each region extruded between the same two heights
//! as a solid of its own, all in one body (research 75 MK14; the pin's
//! `extrude_planar_regions`).
//!
//! - **One solid per region.** Each region has its own solid region and shell, so the body
//!   has as many solids as regions, side by side. When no two regions meet, region `i` of
//!   the input is solid `i` of the record. A region lying in another's hole, or beside it,
//!   is an island and is kept (the pin's `retains_islands`).
//! - **Regions that meet are united first** (the pin's `extrude_planar_regions`, which
//!   unites the regions in the plane before it extrudes). Whether any two meet is decided
//!   up front, pair by pair, as before; only then are all of them united by
//!   [`scx_planar::boolean_chorded`] (exact for lines and arcs; an ellipse arc or a cubic
//!   gives a [`CHORDED`](scx_planar::CHORDED) union, reported in [`PrismFaces::basis`]). The
//!   union's pieces are the solids, in the union's order, each with the input regions it
//!   holds ([`PrismFaces::regions`]). Pieces of the union that still touch, at a point or
//!   along a stretch of boundary, would share an edge or a vertex between two solids: the
//!   pin refuses them, and so does this, as [`Unsupported::RegionsTouch`].
//! - **Built as [`extrude`](crate::extrude) builds.** The same writer, one solid at a time,
//!   so each solid is exactly what `extrude` makes of its region.

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::op::Cx;
use scx_num::cert::Basis;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_planar::{
    Place, PlanarError, Region, RegionBooleanError, RegionOp, Segment, boolean_chorded,
};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{ExtrudeFaces, Place as Placement, Span, extrude_into};

/// The faces of a prism, by region.
#[derive(Debug, Clone, PartialEq)]
pub struct PrismFaces {
    /// The solid of each region, in the order the regions were given; of each piece of
    /// their union, in its order, when regions met.
    pub solids: Vec<ExtrudeFaces>,
    /// For each solid, the input regions it holds (by index, ascending): one each when no
    /// two regions met.
    pub regions: Vec<Vec<usize>>,
    /// `None` where the solids' sections are exact; the union's basis where regions met
    /// and an ellipse arc or a cubic was cut as chords to unite them.
    pub basis: Option<Basis>,
}

/// Extrudes each of `regions`, placed in `frame`'s `x, y` plane, along `frame`'s z axis from
/// `span.start` to `span.end`, as one body with a solid for each.
///
/// # Errors
///
/// - [`Refusal::NoRegions`] for none.
/// - Those of [`extrude`](crate::extrude) for any region and the span.
/// - [`Unsupported::RegionsTouch`] when pieces of the regions united touch;
///   [`Unsupported::RegionUnion`] when the union is undecided, [`Defect::RegionUnion`]
///   when its pieces do not close, and [`MakeError::Stopped`].
/// - A [`Defect`](crate::Defect) when the body does not finish, or [`MakeError::Full`].
pub fn prism(
    regions: &[Region],
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<PrismFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(MakeError::Refused(Refusal::Span { start, end, floor }));
    }
    let united = united(regions, doc.resolution(), cx)?;
    let (lo, hi) = if start < end {
        (start, end)
    } else {
        (end, start)
    };
    crate::stands_at(&united.pieces, frame, [lo, hi], cx)?;
    let place = Placement::of(frame);
    let mut asm = Assembly::new(doc)?;
    let mut solids = Vec::with_capacity(regions.len());
    for (i, region) in united.pieces.iter().enumerate() {
        cx.stop.check()?;
        if i > 0 {
            asm.begin_solid()?;
        }
        let faces = extrude_into(
            &mut asm,
            region,
            &[],
            crate::extrude::Arcs::AsGiven,
            &place,
            [lo, hi],
            start < end,
        )
        .map_err(|e| crate::pieces::error_of_region(e, region))?;
        solids.push(crate::pieces::faces_of_region(region, faces)?);
    }
    Ok(Made {
        body: asm.finish()?,
        faces: PrismFaces {
            solids,
            regions: united.regions,
            basis: united.basis,
        },
    })
}

/// A prism's sections: the regions as given, or their union where two meet.
struct United {
    pieces: Vec<Region>,
    regions: Vec<Vec<usize>>,
    basis: Option<Basis>,
}

/// `regions` checked as [`sheet`](crate::sheet) checks them but for meeting, then united
/// in the plane where any two meet (module docs), with pieces that touch refused.
fn united(
    regions: &[Region],
    resolution: Resolution,
    cx: &mut Cx<'_>,
) -> Result<United, MakeError> {
    resolutions(regions, resolution)?;
    let Some(_) = first_meeting(regions)? else {
        return Ok(United {
            pieces: regions.to_vec(),
            regions: (0..regions.len()).map(|i| vec![i]).collect(),
            basis: None,
        });
    };
    let all: Vec<&Region> = regions.iter().collect();
    let mut budget = cx.budget();
    let pieces = boolean_chorded(&all, &[], RegionOp::Union, resolution, &mut budget, cx.stop)
        .map_err(|e| match e {
            RegionBooleanError::Stopped => MakeError::Stopped(scx_num::budget::Stopped),
            RegionBooleanError::Defect => MakeError::Defect(Defect::RegionUnion),
            other => MakeError::Unsupported(Unsupported::RegionUnion(other)),
        })?;
    let basis = pieces.iter().find_map(|p| p.basis);
    // A region bounds the piece it lies in where some of its boundary is the piece's
    // ([`scx_planar::RegionPiece::left`]); one lying wholly in another's material bounds
    // none, and is placed by a point of its boundary, which is inside that piece.
    let mut held: Vec<Vec<usize>> = pieces.iter().map(|p| p.left[0].clone()).collect();
    for (i, r) in regions.iter().enumerate() {
        if held.iter().any(|h| h.contains(&i)) {
            continue;
        }
        let Some(at) = r.outer().segments().first().map(Segment::start) else {
            continue;
        };
        for (k, p) in pieces.iter().enumerate() {
            let place = p
                .region
                .classify(at)
                .map_err(|e| MakeError::Unsupported(Unsupported::Profile(e)))?;
            if place != Place::Outside {
                if let Some(h) = held.get_mut(k) {
                    h.push(i);
                }
                break;
            }
        }
    }
    let regions: Vec<Vec<usize>> = held
        .into_iter()
        .map(|mut r| {
            r.sort_unstable();
            r.dedup();
            r
        })
        .collect();
    let pieces: Vec<Region> = pieces.into_iter().map(|p| p.region).collect();
    if let Some((i, j)) = first_meeting(&pieces)? {
        let least = |k: usize| regions.get(k).and_then(|r| r.first().copied()).unwrap_or(k);
        return Err(MakeError::Unsupported(Unsupported::RegionsTouch {
            first: least(i),
            second: least(j),
        }));
    }
    Ok(United {
        pieces,
        regions,
        basis,
    })
}

/// The checks `prism` and [`sheet`](crate::sheet) share: some regions, each at the
/// document's resolution.
fn resolutions(regions: &[Region], resolution: Resolution) -> Result<(), MakeError> {
    if regions.is_empty() {
        return Err(MakeError::Refused(Refusal::NoRegions));
    }
    for r in regions {
        if r.resolution() != resolution {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: r.resolution(),
                document: resolution,
            }));
        }
    }
    Ok(())
}

/// [`sheet`](crate::sheet)'s check: some regions, each at the document's resolution, none
/// meeting another.
pub(crate) fn check(regions: &[Region], resolution: Resolution) -> Result<(), MakeError> {
    resolutions(regions, resolution)?;
    match first_meeting(regions)? {
        Some((first, second)) => Err(MakeError::Unsupported(Unsupported::RegionsMeet {
            first,
            second,
        })),
        None => Ok(()),
    }
}

/// The first pair of `regions` (by index) that overlap, touch or cross. Only pairs whose boxes
/// come within a few resolutions of each other are read. [`Segment::bounds`] holds the whole
/// segment and a region lies in the box of its outer loop, so the others are further apart than
/// that, side by side.
fn first_meeting(regions: &[Region]) -> Result<Option<(usize, usize)>, MakeError> {
    let Some(first) = regions.first() else {
        return Ok(None);
    };
    let near = 8.0 * first.resolution().zone().mm();
    // (a region's holes lie in its outer loop's box)
    let boxes: Option<Vec<Extent2d>> = regions.iter().map(|r| loop_box(r.outer())).collect();
    let tree = boxes.as_deref().map(BoxTree::new);
    let mut space = Overlaps::new();
    // Region by region, so that the first pair that meets ends it and no list of pairs is held.
    for (i, a) in regions.iter().enumerate() {
        let meets = |j: usize| regions.get(j).map_or(Ok(false), |b| meet(a, b));
        let own = boxes.as_ref().and_then(|b| b.get(i));
        if let (Some(tree), Some(own)) = (&tree, own) {
            for &j in tree.overlapping_in(own, near, &mut space) {
                if j > i && meets(j)? {
                    return Ok(Some((i, j)));
                }
            }
        } else {
            // a loop with no box: every pair
            for j in i + 1..regions.len() {
                if meets(j)? {
                    return Ok(Some((i, j)));
                }
            }
        }
    }
    Ok(None)
}

/// A box that holds the loop ([`Segment::bounds`]), `None` where a segment has none.
fn loop_box(l: &scx_planar::Loop) -> Option<Extent2d> {
    let mut boxes = l.segments().iter().map(Segment::bounds);
    let first = boxes.next()??;
    boxes.try_fold(first, |a, b| Some(a.union(b?)))
}

/// Whether two regions of one resolution overlap, touch or cross.
///
/// Their boundaries are tested together as one probe region (`a`'s outer loop with every
/// other loop as a hole), whose check of every pair of segments within the resolution of
/// each other names a crossing or a touch before it looks at nesting. If the boundaries
/// are apart, the regions are either side by side, one inside the other's hole, or one in
/// the other's material; a vertex of each decides which.
fn meet(a: &Region, b: &Region) -> Result<bool, MakeError> {
    let segments = |l: &scx_planar::Loop| -> Vec<Segment> { l.segments().to_vec() };
    let holes: Vec<Vec<Segment>> = a
        .holes()
        .iter()
        .chain(core::iter::once(b.outer()))
        .chain(b.holes())
        .map(segments)
        .collect();
    match Region::new(segments(a.outer()), holes, a.resolution()) {
        // held apart by the rounding of their numbers alone, which no body of the two is asked about
        Ok(both) if both.told_by_rounding() > a.told_by_rounding() + b.told_by_rounding() => {
            return Ok(true);
        }
        Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => return Ok(true),
        Err(PlanarError::HoleOutside { .. } | PlanarError::HoleInHole { .. }) | Ok(_) => {}
        Err(e) => return Err(MakeError::Unsupported(Unsupported::Profile(e))),
    }
    for (x, y) in [(a, b), (b, a)] {
        let Some(s) = y.outer().segments().first() else {
            continue;
        };
        match x
            .classify(s.start())
            .map_err(|e| MakeError::Unsupported(Unsupported::Profile(e)))?
        {
            Place::Outside => {}
            Place::Inside | Place::Boundary => return Ok(true),
        }
    }
    Ok(false)
}
