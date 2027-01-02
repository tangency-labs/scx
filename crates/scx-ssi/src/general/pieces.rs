// Written for solidcorex. Apache-2.0.
//! Pieces, pairs and the proof of apartness (research 73 §4.3, row SM4).
//!
//! A surface over its extent is cut into its **pieces**: the cells of its Bézier form (the
//! knot-span rectangles of a NURBS surface, the arc-break rectangles of an analytic kind's
//! rational image, [`Surface::to_nurbs`]), each with a certified box
//! ([`Surface::box_over`]: outward interval arithmetic, never samples). The pieces of the two
//! surfaces are paired by [`BoxTree::pairs`], and a pair is dropped only by a proof, each with
//! its rounding bounded from the arithmetic it uses (no pad and no `acos` slack):
//!
//! 1. **Boxes**: the certified boxes are more than the coincidence apart on an axis. The box
//!    tree's own test is `a.min > b.max + tol`, so it is given `tol` grown by the rounding of
//!    that sum ([`box_tolerance`]); pairs it drops are then apart by more than `tol` in the
//!    reals. A child pair made by halving is tested by subtracting in interval arithmetic.
//! 2. **Slabs**: along the unit normal of either piece at its middle, the ranges of the two
//!    pieces ([`Surface::range_along`], certified) are apart by more than `tol` times the
//!    direction's length (an interval upper bound). A NURBS piece's range is a mean-value
//!    form, second order in its size, so a flat piece seen along its normal is a thin slab.
//!
//! A pair neither proof drops **survives**. [`Candidates::halve`] splits one of its pieces in
//! two on the side that shrinks its box most (a certified box for each half) and returns the
//! children that survive. Halving ends at the resolution: a pair whose pieces are all no
//! larger than the resolution, or cannot be split in `f64`, is [`SsiError::Unresolved`] where
//! it lies, which is the one place where the resolution enters as a size.
//!
//! 3. **Field sign** (73 §4.3, item 3, row SM6a): where a side has an implicit form `f`, the
//!    polynomial `g = f(x)` over the other piece's rational Bernstein form, past the bound
//!    `|grad f|` times the coincidence (and the forms' rounding), has one strict sign: no
//!    point of that piece is within the coincidence of the side's surface
//!    ([`field::apart`](super::field::apart)).
//! 4. **Side ranges** (row `PF965`), only for a pair of NURBS pieces whose normals may be
//!    parallel, before its critical solve: `Candidates::apart_square`.

use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{AlongPart, Hull, Hulls, Surface};

use super::field;
use super::implicit::Implicit;
use super::local::Room;
use super::net::Net;
use super::patch::ByBox;
use crate::error::SsiError;

mod sides;
mod slivers;

#[cfg(test)]
pub(super) use sides::{Part, Stretch};

/// Where [`Candidates::leave_found`] and the survey's split (`loops::halves`, row PF961) cut a piece, as a fraction of its side. Not the middle: a
/// Where [`Candidates::leave_found`] cuts a piece, as a fraction of its side. Not the middle: a
/// curve that runs along a cut is on a side of the pieces each way, and the survey refuses it
/// where rounding puts it outside both. Curves along a patch's middle or quarters are common,
/// along this fraction and its products they are not.
pub(super) const OFF_MIDDLE: f64 = 0.4846;

/// The pin's smallest side of a surface cache leaf, as a part of the same side of the
/// surface's uv domain (`min_side_length_ratio_uv`, `surface_cache/p1.rs`): a side under it
/// is not cut ([`Candidates::split_longer`]).
const LEAF_SIDE: f64 = 0.001;

/// The pin's side, as a part of the domain's, above which a leaf's other side is cut instead
/// of a side under [`LEAF_SIDE`] (`uv_size / 100.0`, `surface_cache/p2.rs`).
const LEAF_OTHER: f64 = 0.01;

/// The most pairs [`Candidates::one_sided`] halves for one choice of directions: a limit of
/// effort, not of proof. The most a sweep needs is about 43000 (a disc round a tight stadium).
const MOST_SIDED: usize = 1 << 16;

/// The most flat pairs [`Candidates::one_sided`] looks at: a limit of effort, not of proof.
const MOST_FLAT: usize = 1 << 12;

/// The most pairs beside each other, counted from either, in a region of [`Candidates::one_sided`],
/// and the most directions a pair is tried along: limits of effort, not of proof. The sweeps' pairs
/// have up to 67 directions.
const MOST_NEAR: usize = 1 << 18;
const MOST_WAYS: usize = 1 << 8;

/// How far [`Candidates::one_sided`] has got with one choice of directions in a region.
struct SideLook {
    /// For each pair of the region the directions along which the second surface is not to stand
    /// over the first there: its own and those of the pairs beside it.
    ups: Vec<Vec<Vec3>>,
    /// The pairs not yet proved, each with its place in `ups`, the next one last.
    left: Vec<(PiecePair, usize)>,
}

/// One piece of a surface: a uv rectangle on one Bézier cell (or a part of one) and the
/// certified box of the surface over it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Piece {
    /// The piece's uv rectangle, inside the surface's extent.
    pub uv: Extent2d,
    /// A box holding the surface over `uv` ([`Surface::box_over`]).
    pub bbox: Extent3d,
    /// The slab across the piece, with its own range along it, computed once.
    slabs: [Option<Slab>; 2],
    /// The index of the piece's Bézier hull in its surface's [`Hulls`], when it is a whole
    /// patch of a NURBS surface.
    cell: Option<usize>,
    /// The piece's range along a direction with the direction left out, when it has no hull
    /// and is one NURBS part ([`Surface::along_form`]): worked out once, where a piece is
    /// asked along its own slab axes, the other piece's and its middle normal, again for
    /// each part a cut leaves it beside (row PF1763).
    along: Option<AlongPart>,
    /// The index of the piece in its side's cells ([`SideCells`]) when it is a whole cell:
    /// where the cell's Bernstein net is kept for every pair that reads it.
    whole: Option<usize>,
}

/// A cell of a surface's Bézier form over its extent with its certified box, before its
/// slabs are worked out ([`SideCells::new`]).
#[derive(Clone, Copy, Debug)]
struct CellBox {
    uv: Extent2d,
    bbox: Extent3d,
    /// As [`Piece::cell`].
    cell: Option<usize>,
}

/// One surface's cells over an extent, as [`Candidates::new`] reads them: its hulls there,
/// its cells with their boxes and the box tree over those boxes. They depend on the surface
/// and the extent alone (not on the other surface, the accuracies or the resolution), so a
/// pair on the same surface over the same extent reads the same bits from a kept copy
/// ([`CellStore`], row PF3428).
#[derive(Debug)]
pub(crate) struct SideCells {
    /// The Bézier hulls of the surface over its extent's knot spans, when it is a NURBS
    /// surface with certified weights.
    hulls: Option<Hulls>,
    /// The cells, u-major, with the tree over their boxes; `None` where a cell's box cannot
    /// be enclosed.
    cells: Option<(Vec<CellBox>, BoxTree<Extent3d>)>,
    /// The units the cells charged: one per cell up to and with the one whose box failed.
    charged: usize,
    /// The largest coordinate magnitude of the cells' boxes (0 where there are none).
    reach: f64,
    /// The longest side of the box round all the cells' boxes (0 where there are none).
    length: f64,
    /// Each cell's rational Bernstein net ([`Net::of`]), made at the first field-sign proof
    /// that reads the cell and kept for every later one, in this pair or a later pair on the
    /// same surface over the same extent (row PF4238: the net of a kept cell was made again
    /// for every pair, about half of the field proof's cost). It depends on the surface and
    /// the cell's uv alone, so the bits are those of a net made afresh.
    nets: Vec<OnceLock<Option<Net>>>,
    /// Each cell's range form ([`Surface::along_form`], one NURBS part), where it has no
    /// hull, made at its first piece and kept likewise (row PF4238).
    alongs: Vec<OnceLock<Option<AlongPart>>>,
}

type HullKey = ([SideId; 2], [u64; 4], u64);

/// Each surface's [`SideCells`] over an extent, kept for later pairs (row PF3428): by the
/// surface's [`SideId`] and the extent's bits.
#[derive(Debug, Default)]
pub(crate) struct CellStore {
    cells: BTreeMap<(SideId, [u64; 4]), Arc<SideCells>>,
    /// Each NURBS surface's net cut to an extent as the boundary plane test reads it
    /// ([`plane::Cut`](super::plane)), by the same key, `None` where the cut is refused (row
    /// PF4238: a face's cut was made again for every pair it is in).
    pub(super) cuts: BTreeMap<(SideId, [u64; 4]), Option<Arc<super::plane::Cut>>>,
    /// Each NURBS surface's extent moved onto its knot lines ([`onto_knots`]), by the
    /// surface's place (`SideId::at`), the extent's bits and the accuracy's (row PF3625: a
    /// face's asks repeat the same extent against each box of the other face, and the strip
    /// bound over a dense net was worked out again for each). It depends on the surface, the
    /// extent and the accuracy alone, so the bits are those made afresh.
    pub(super) knotted: BTreeMap<(usize, [u64; 4], u64), Extent2d>,
    /// Each surface moved into a pair's local frame ([`Local::surface`](super::local)), by
    /// its [`SideId`] (its place and the frame's bits), `None` where the move is refused (row
    /// PF3625: a dense net was copied and moved again for every ask of a pair). The
    /// same move gives the same bits. With each, how far it stands
    /// off its exact place ([`Local::asked`](super::local)).
    pub(super) moved: BTreeMap<SideId, Option<super::local::Asked>>,
    /// Each NURBS surface's box over an extent ([`Surface::box_over`]), by the surface's place and
    /// the extent's bits, `None` where it has none (issue #1855: every ask of a round's strip
    /// against a piece of its neighbour boxed the whole strip again). It depends on the surface
    /// and the extent alone, so the bits are those made afresh.
    pub(super) boxes: BTreeMap<(usize, [u64; 4]), Option<Extent3d>>,
    /// How far each surface can be moved exactly ([`Room`]), by its place; `None` for a kind that
    /// is not moved.
    pub(super) rooms: BTreeMap<usize, Option<Room>>,
    /// Each NURBS surface's proved plane over an extent ([`Implicit::planar`]), by the same key as
    /// the cells, `None` where it is not flat (row PF7284: a face's pieces are each asked against
    /// many pieces of the other face, and whether each is flat was half the cost of those
    /// asks). It depends on the surface and the extent alone, so the bits are those made afresh.
    planes: BTreeMap<(SideId, [u64; 4]), Option<Implicit>>,
    /// The net's control hull against an analytic form, by both placed
    /// sides (net first), the net extent and the tolerance, all bitwise.
    pub(super) hulls: BTreeMap<HullKey, bool>,
}

impl CellStore {
    /// How many surface-and-extent entries of cells are kept.
    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.cells.len()
    }

    /// How many surface-and-extent entries of planes are kept, and how many of them are flat.
    #[cfg(test)]
    pub(crate) fn planes(&self) -> (usize, usize) {
        let flat = self.planes.values().filter(|p| p.is_some());
        (self.planes.len(), flat.count())
    }

    /// Each net and range form kept with the cells, as its side's id, its cell's uv and its
    /// `Debug` text (the bits of its coefficients and bounds), a range form's after `along `.
    #[cfg(test)]
    pub(crate) fn nets(&self) -> Vec<(SideId, Extent2d, String)> {
        let mut out = Vec::new();
        for ((id, _), side) in &self.cells {
            let Some((cells, _)) = &side.cells else {
                continue;
            };
            for ((c, net), along) in cells.iter().zip(&side.nets).zip(&side.alongs) {
                if let Some(net) = net.get() {
                    out.push((*id, c.uv, format!("{net:?}")));
                }
                if let Some(along) = along.get() {
                    out.push((*id, c.uv, format!("along {along:?}")));
                }
            }
        }
        out
    }
}

/// A surface as a [`CellStore`] keys it: where it lives, borrowed for as long as the store
/// (`KeptCells`), and the frame it is moved into (the bits of the local origin, zero where
/// it is not moved: the moved copy is the same bits for the same move).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct SideId {
    pub(crate) at: usize,
    pub(crate) frame: [u64; 3],
}

/// Where [`Candidates::new_kept`] keeps and finds each side's cells: the store and the two
/// sides' ids, in the order of the surfaces; `None` to keep nothing.
pub(crate) type Keep<'k> = Option<(&'k mut CellStore, [SideId; 2])>;

/// `keep` for the surfaces in the other order.
pub(crate) fn turned(keep: Keep<'_>) -> Keep<'_> {
    keep.map(|(store, [i, j])| (store, [j, i]))
}

/// [`Implicit::planar`] of side `side`, `s` over `e`, from `keep` where it is kept there (and kept
/// there where it is not), made afresh without a store.
pub(super) fn kept_plane(
    keep: &mut Keep<'_>,
    side: usize,
    s: &Surface,
    e: &Extent2d,
) -> Option<Implicit> {
    let kept = keep
        .as_mut()
        .and_then(|(st, ids)| Some((st, *ids.get(side)?)));
    match kept {
        Some((st, id)) => (st.planes)
            .entry((id, extent_bits(e)))
            .or_insert_with(|| Implicit::planar(s, e))
            .clone(),
        None => Implicit::planar(s, e),
    }
}

/// The bits of an extent's bounds, as a key.
pub(super) fn extent_bits(e: &Extent2d) -> [u64; 4] {
    [e.x_min(), e.y_min(), e.x_max(), e.y_max()].map(f64::to_bits)
}

impl SideCells {
    /// Surface `s`'s hulls and cells over `extent`: the cells of its Bézier form with their
    /// certified boxes, u-major (their slabs are worked out by
    /// [`Candidates::piece_of_cell`]), and the tree over the boxes. The extent itself is the
    /// one cell when the form cannot be built (the box then is still certified, by the
    /// surface). No cells when a box cannot be enclosed. One unit a cell, charged before it
    /// is enclosed, and `stop` polled.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    fn new(
        s: &Surface,
        extent: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        // Only the patches over the extent (SD47): the pieces never leave them.
        let hulls = s.hulls_over(extent);
        let mut charged = 0;
        let cells = cells(s, hulls.as_ref(), extent, &mut || {
            charged += 1;
            budget.charge(1)?;
            stop.check()?;
            Ok(())
        })?;
        let reach = cells.as_ref().map_or(0.0, |cs| {
            cs.iter().fold(0.0_f64, |m, c| m.max(magnitude(&c.bbox)))
        });
        let length = cells.as_ref().map_or(0.0, |cs| {
            let all = cs.iter().map(|c| c.bbox).reduce(Extent3d::union);
            all.map_or(0.0, |b| b.max_length())
        });
        let cells = cells.map(|cs| {
            let boxes: Vec<Extent3d> = cs.iter().map(|c| c.bbox).collect();
            let tree = BoxTree::new(&boxes);
            (cs, tree)
        });
        let count = cells.as_ref().map_or(0, |(cs, _)| cs.len());
        Ok(Self {
            hulls,
            cells,
            charged,
            reach,
            length,
            nets: (0..count).map(|_| OnceLock::new()).collect(),
            alongs: (0..count).map(|_| OnceLock::new()).collect(),
        })
    }

    /// Charges the units [`SideCells::new`] charged, polling `stop` after each as it did.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    fn charge(&self, budget: &mut Budget, stop: &Stop) -> Result<(), SsiError> {
        for _ in 0..self.charged {
            budget.charge(1)?;
            stop.check()?;
        }
        Ok(())
    }
}

/// Surface `s`'s cells over `extent` ([`SideCells::new`]), `charge` called before each cell is
/// enclosed. `None` when a box cannot be enclosed or the lines between them cannot be told.
///
/// # Errors
///
/// What `charge` returns.
fn cells(
    s: &Surface,
    hulls: Option<&Hulls>,
    extent: &Extent2d,
    charge: &mut dyn FnMut() -> Result<(), SsiError>,
) -> Result<Option<Vec<CellBox>>, SsiError> {
    let image = match s {
        // A NURBS surface is its own form, on any copy of a closed net (PF826): its knot
        // lines are read there, where its image over a box past its knots is refused.
        Surface::Nurbs(n) => Ok(std::borrow::Cow::Borrowed(&**n)),
        _ => s.to_nurbs(extent).map(std::borrow::Cow::Owned),
    };
    let (us, vs) = match image {
        Ok(n) => (
            breaks(
                &n,
                ParamAxis::U,
                extent.x_interval().min(),
                extent.x_interval().max(),
            ),
            breaks(
                &n,
                ParamAxis::V,
                extent.y_interval().min(),
                extent.y_interval().max(),
            ),
        ),
        Err(_) => (
            Some(vec![extent.x_min(), extent.x_max()]),
            Some(vec![extent.y_min(), extent.y_max()]),
        ),
    };
    let (Some(us), Some(vs)) = (us, vs) else {
        return Ok(None);
    };
    let mut out = Vec::with_capacity(us.len().saturating_sub(1) * vs.len().saturating_sub(1));
    for u in us.windows(2) {
        for v in vs.windows(2) {
            charge()?;
            let (Some(&[u0, u1]), Some(&[v0, v1])) = (u.first_chunk(), v.first_chunk()) else {
                return Ok(None);
            };
            let Some(uv) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                return Ok(None);
            };
            // The hull serves a piece that is a whole patch; a part of one is enclosed
            // by the surface (tighter than the patch's hull).
            let cell = hulls
                .and_then(|h| h.containing(&uv))
                .filter(|(_, h)| h.uv() == uv)
                .map(|(k, _)| k);
            let hull = cell.and_then(|k| hulls?.get(k));
            let Some(bbox) = hull.and_then(Hull::bbox).or_else(|| s.box_over(uv)) else {
                return Ok(None);
            };
            out.push(CellBox { uv, bbox, cell });
        }
    }
    Ok(Some(out))
}

/// A direction across a piece with the piece's own certified range along it and the
/// coincidence scaled by an upper bound of the direction's length.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Slab {
    axis: Vec3,
    own: Ivl,
    tol: f64,
}

/// A piece of the first surface with a piece of the second whose boxes and slabs do not
/// prove them apart: the surfaces may meet there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PiecePair {
    /// The piece of the first surface.
    pub a: Piece,
    /// The piece of the second surface.
    pub b: Piece,
    /// The piece [`Candidates::halve`] splits first (0 for `a`, 1 for `b`): the one whose
    /// range along the best slab axis is wider, which is what keeps the proof from closing.
    next: usize,
    /// The axis that hint came from: halving shrinks the piece's range along it fastest.
    axis: Option<Vec3>,
}

impl PiecePair {
    /// The pair of two pieces, to be halved on the one with the larger box first.
    #[must_use]
    pub fn new(a: Piece, b: Piece) -> Self {
        Self {
            a,
            b,
            next: usize::from(a.bbox.max_length() < b.bbox.max_length()),
            axis: None,
        }
    }

    /// The region the pair holds: the overlap of its boxes, or their union when rounding
    /// leaves no overlap (the pair survived by the coincidence alone).
    #[must_use]
    pub fn region(&self) -> Extent3d {
        self.a
            .bbox
            .intersect(self.b.bbox)
            .unwrap_or_else(|| self.a.bbox.union(self.b.bbox))
    }

    /// The pair as the refusal that names it: [`SsiError::Unresolved`] at the middle of its
    /// [`region`](Self::region), of that region's longest side.
    #[must_use]
    pub fn unresolved(&self) -> SsiError {
        let r = self.region();
        SsiError::Unresolved {
            at: r.mid(),
            size: Length::from_mm(r.max_length()),
        }
    }

    /// The refusal of a survey that reached its own limit of work at this pair.
    pub(super) fn ceiling(&self) -> SsiError {
        let r = self.region();
        SsiError::Ceiling {
            at: r.mid(),
            size: Length::from_mm(r.max_length()),
        }
    }
}

/// The surviving pairs of two surfaces over their extents, with what is needed to halve
/// them. Built by [`Candidates::new`]; the pairs are in the ascending order of their pieces'
/// indices (a surface's cells in u-major order), so the answer depends on nothing else.
#[derive(Debug)]
pub struct Candidates<'s> {
    surfaces: [&'s Surface; 2],
    /// Each surface's hulls and cells over its extent, worked out for this pair or kept from
    /// an earlier one ([`CellStore`]).
    sides: [Arc<SideCells>; 2],
    /// The coincidence, `coincident(res, acc_a, acc_b)`, in mm.
    tol: f64,
    /// The resolution, in mm: pieces no larger are not halved.
    floor: f64,
    /// The extent of each surface the pairs are over: the domain of the pin's leaf rule
    /// ([`Self::split_longer`]).
    extents: [Extent2d; 2],
    /// The implicit form of each surface, when it is an analytic kind.
    forms: [Option<Implicit>; 2],
    /// The pairs the proofs of the cells left, in order.
    pairs: Vec<PiecePair>,
    /// The pieces made by [`Candidates::piece_of_a`] and [`Candidates::piece_of_b`], by surface
    /// and box: the survey halves a piece in each pair it is in, so the same half is asked for
    /// again and again (row PF2824), and it is the same piece each time.
    made: ByBox<Piece>,
}

impl<'s> Candidates<'s> {
    /// The cell pairs of `a` over `ae` and `b` over `be` that boxes and slabs leave.
    ///
    /// Charges one unit for the construction, one per cell of each surface before its box is
    /// enclosed, and one per pair the box tree reports (whose cells' slabs are then worked
    /// out, once a cell), polling `stop` after each charge (the budget first, as the global
    /// solver). A net of many knot spans costs as many units (PF2125: a Full check asked a
    /// small window of a plane against all 640 cells of a 1925-knot net, 111 times, with no
    /// unit charged for the cells: 80 s on 33k units).
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]; and [`SsiError::Unresolved`] over the
    /// whole of both extents (as [`whole_pair`]) when a cell's box cannot be enclosed (a
    /// value not finite).
    pub fn new(
        a: &'s Surface,
        ae: &Extent2d,
        b: &'s Surface,
        be: &Extent2d,
        acc: [Accuracy; 2],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        Self::new_kept(a, ae, b, be, acc, res, None, budget, stop)
    }

    /// [`Candidates::new`], each side's cells and box tree taken from `keep` where an earlier
    /// pair worked them out for the same surface over the same extent, and kept there
    /// otherwise (row PF3428). The cells' units are charged and `stop` polled as when they
    /// are worked out, so the answer, the work charged and where a cut falls are the same.
    ///
    /// # Errors
    ///
    /// As [`Candidates::new`].
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_kept(
        a: &'s Surface,
        ae: &Extent2d,
        b: &'s Surface,
        be: &Extent2d,
        acc: [Accuracy; 2],
        res: Resolution,
        mut keep: Keep<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        budget.charge(1)?;
        stop.check()?;
        let tol = coincident(res, acc[0], acc[1]).mm();
        let ids = keep.as_ref().map(|&(_, ids)| ids);
        let mut side = |id: Option<SideId>, s: &Surface, e: &Extent2d| match (keep.as_mut(), id) {
            (Some((store, _)), Some(id)) => {
                let key = (id, extent_bits(e));
                if let Some(kept) = store.cells.get(&key) {
                    kept.charge(budget, stop)?;
                    return Ok(Arc::clone(kept));
                }
                let made = Arc::new(SideCells::new(s, e, budget, stop)?);
                store.cells.insert(key, Arc::clone(&made));
                Ok(made)
            }
            _ => SideCells::new(s, e, budget, stop).map(Arc::new),
        };
        let sides = [
            side(ids.map(|[i, _]| i), a, ae)?,
            side(ids.map(|[_, j]| j), b, be)?,
        ];
        let mut out = Self {
            surfaces: [a, b],
            sides,
            tol,
            floor: res.zone().mm(),
            extents: [*ae, *be],
            forms: [Implicit::of(a), Implicit::of(b)],
            pairs: Vec::new(),
            made: ByBox::default(),
        };
        let [sa, sb] = &out.sides;
        let (Some((ca, tree_a)), Some((cb, tree_b))) = (sa.cells.as_ref(), sb.cells.as_ref())
        else {
            return Err(whole_pair(a, ae, b, be));
        };
        let reach = sa.reach.max(sb.reach);
        let mut found = tree_a.pairs(tree_b, box_tolerance(tol, reach));
        // perf: cells long beside the other side's are cut once, not in each of so many pairs
        // ([`slivers`]).
        let mut parts = None;
        if found.len() > slivers::CROWD
            && let Some((cut, fewer)) =
                slivers::cut([a, b], [ca, cb], tol, found.len(), budget, stop)?
        {
            (parts, found) = (Some(cut), fewer);
        }
        let whole = parts.is_none();
        let (ca, cb) = (parts.as_ref()).map_or((&ca[..], &cb[..]), |[a, b]| (&a[..], &b[..]));
        // A cell's slabs are worked out only once a pair the box tree reports holds it: a
        // cell whose box meets nothing of the other surface is never asked about (PF2125: a
        // small window of one face against the whole of a 640-cell net).
        let (mut pa, mut pb): (Vec<Option<Piece>>, Vec<Option<Piece>>) =
            (vec![None; ca.len()], vec![None; cb.len()]);
        let mut kept = Vec::new();
        for (i, j) in found {
            budget.charge(1)?;
            stop.check()?;
            let (Some(p), Some(q)) = (
                out.piece_of_cell(0, (ca, whole), &mut pa, i),
                out.piece_of_cell(1, (cb, whole), &mut pb, j),
            ) else {
                continue;
            };
            let pair = PiecePair::new(p, q);
            if let Some((next, axis)) = out.prove(&pair) {
                kept.push(PiecePair { next, axis, ..pair });
            }
        }
        out.pairs = kept;
        Ok(out)
    }

    /// The pairs the cells' proofs left, in order.
    #[must_use]
    pub fn pairs(&self) -> &[PiecePair] {
        &self.pairs
    }

    /// The piece of the first surface over `uv`, with its certified box and slabs (as the
    /// pieces of [`Candidates::pairs`] have them). `None` when a box cannot be enclosed.
    #[must_use]
    pub fn piece_of_a(&self, uv: Extent2d) -> Option<Piece> {
        self.made_piece(0, uv)
    }

    /// The piece of the second surface over `uv` (see [`Candidates::piece_of_a`]).
    #[must_use]
    pub fn piece_of_b(&self, uv: Extent2d) -> Option<Piece> {
        self.made_piece(1, uv)
    }

    /// The piece of surface `side` over `uv`, made once and kept ([`Candidates::piece`] with
    /// no cell): the same bits each time it is asked.
    fn made_piece(&self, side: usize, uv: Extent2d) -> Option<Piece> {
        self.made.get_or(side, &uv, || self.piece(side, uv, None))
    }

    /// The extent of surface `side` (0 or 1) the pairs are over.
    #[must_use]
    pub fn extent(&self, side: usize) -> Option<&Extent2d> {
        self.extents.get(side)
    }

    /// The longest side of the box round either surface's cells, the longer of the two, in mm: how
    /// long a surface is over its extent, however many pieces it is cut in.
    pub(super) fn length(&self) -> f64 {
        let [a, b] = &self.sides;
        a.length.max(b.length)
    }

    /// The coincidence the proofs use, in mm.
    #[must_use]
    pub const fn tolerance(&self) -> f64 {
        self.tol
    }

    /// Whether the two pieces of `pair` are proved apart by more than the coincidence: by
    /// their boxes, then by the slab across either's normal, then by the sign of either
    /// side's implicit field over the other's piece (an analytic side's). `false` is "not
    /// proved", never "meet".
    #[must_use]
    pub fn apart(&self, pair: &PiecePair) -> bool {
        self.prove(pair).is_none()
    }

    /// `None` when the pair is proved apart (boxes, then the slab across either piece's unit
    /// normal at its middle, then the field sign); else the piece to halve next, from the axis along which the
    /// ranges overlap least (a heuristic, never a proof).
    fn prove(&self, pair: &PiecePair) -> Option<(usize, Option<Vec3>)> {
        if boxes_apart(&pair.a.bbox, &pair.b.bbox, self.tol) {
            return None;
        }
        // The best axis so far: its overlap (negative: a gap) and the wider piece.
        let mut best: Option<(f64, usize, Vec3)> = None;
        for (k, (p, q)) in [(&pair.a, &pair.b), (&pair.b, &pair.a)]
            .into_iter()
            .enumerate()
        {
            for slab in p.slabs.into_iter().flatten() {
                let Some(other) = self.range(1 - k, q, slab.axis) else {
                    continue;
                };
                let (ra, rb) = if k == 0 {
                    (slab.own, other)
                } else {
                    (other, slab.own)
                };
                // The gap along the axis is at most the distance when its length is at most
                // 1: the tolerance is scaled by an upper bound of that length.
                let gap_up = Ivl::from(rb.lo) - Ivl::from(ra.hi);
                let gap_down = Ivl::from(ra.lo) - Ivl::from(rb.hi);
                if gap_up.lo > slab.tol || gap_down.lo > slab.tol {
                    return None;
                }
                let overlap = ra.hi.min(rb.hi) - ra.lo.max(rb.lo);
                let wider = usize::from(rb.hi - rb.lo > ra.hi - ra.lo);
                if overlap.is_finite() && best.is_none_or(|(o, _, _)| overlap < o) {
                    best = Some((overlap, wider, slab.axis));
                }
            }
        }
        for (f, form) in self.forms.iter().enumerate() {
            let (Some(form), Some(s)) = (form, self.surfaces.get(1 - f)) else {
                continue;
            };
            let piece = if f == 0 { &pair.b } else { &pair.a };
            let made;
            let net = if let Some(kept) = self.kept_net(1 - f, piece) {
                kept.as_ref()
            } else {
                made = Net::of(s, &piece.uv);
                made.as_ref()
            };
            if net.is_some_and(|net| field::apart(form, net, &piece.bbox, self.tol)) {
                return None;
            }
        }
        Some(best.map_or((pair.next, None), |(_, w, n)| (w, Some(n))))
    }

    /// Whether the two pieces of `pair` are apart by more than the coincidence along `axis`
    /// (any direction, not only a piece's normal): their certified ranges along it, as the
    /// slab proof compares them, with the coincidence scaled by an upper bound of the axis's
    /// length. `false` is "not proved".
    pub(crate) fn apart_along(&self, pair: &PiecePair, axis: Vec3) -> bool {
        let (Some(ra), Some(rb)) = (self.range(0, &pair.a, axis), self.range(1, &pair.b, axis))
        else {
            return false;
        };
        self.ranges_apart(ra, rb, axis)
    }

    /// Whether the two pieces of `pair`, both of NURBS (or procedural) surfaces, are proved apart
    /// by more than the coincidence along a direction square to one of their sides: at the
    /// middle of each side, in the surface's tangent plane there and square to the side (the
    /// module's fourth proof). `false` is "not proved".
    ///
    /// The ranges are those of the control points of the pieces themselves, cut from their
    /// patches with the cuts' rounding carried ([`BezierPatch::clipped`]). Along that
    /// direction a straight side of a net is one point, and the net lies to one side of it, so
    /// the range ends at the side to within rounding, where [`Surface::range_along`] goes past it by
    /// the square of the piece's size.
    pub(crate) fn apart_square(&self, pair: &PiecePair) -> bool {
        let (Some(ha), Some(hb)) = (self.cut(0, &pair.a), self.cut(1, &pair.b)) else {
            return false;
        };
        let pieces = [&pair.a, &pair.b];
        self.surfaces.iter().zip(pieces).any(|(s, p)| {
            // Any direction proves: these need no certificate.
            square_to_sides(s, p)
                .into_iter()
                .flatten()
                .any(|t| self.ranges_apart(ha.range_along(t), hb.range_along(t), t))
        })
    }

    /// The hull of surface `side`'s control points over the piece `p` alone; `None` for an
    /// analytic surface, for a piece over more than one patch, and where a weight of the cut is not
    /// provably positive.
    fn cut(&self, side: usize, p: &Piece) -> Option<Hull> {
        let (s, hulls) = (self.surfaces.get(side)?, self.hulls(side)?);
        let (_, hull) = hulls.containing(&p.uv)?;
        // The one patch the piece is in, not the whole net's: a net of 16000 patches was
        // decomposed for every ask that came here, to cut a few of them (row PF6367).
        let patch = s.bezier_patch_holding(&hull.uv())?;
        patch.clipped(&p.uv)?.hull()
    }

    /// Whether the ranges `ra` and `rb` along `axis` are further apart than the coincidence,
    /// scaled by an upper bound of the axis's length.
    fn ranges_apart(&self, ra: Ivl, rb: Ivl, axis: Vec3) -> bool {
        let len = Vec3::new(Ivl::from(axis.x), Ivl::from(axis.y), Ivl::from(axis.z))
            .norm()
            .hi;
        let tol = (Ivl::from(self.tol) * Ivl::from(len)).hi;
        let gap_up = Ivl::from(rb.lo) - Ivl::from(ra.hi);
        let gap_down = Ivl::from(ra.lo) - Ivl::from(rb.hi);
        gap_up.lo > tol || gap_down.lo > tol
    }

    /// The resolution, in mm: pieces no larger are not halved.
    pub(crate) const fn floor(&self) -> f64 {
        self.floor
    }

    /// A certified range of surface `side` over `p` along `dir`: the Bézier hull of its
    /// patch when `p` is one, else [`Surface::range_along`] (the same bits from the piece's
    /// own form where it has one).
    fn range(&self, side: usize, p: &Piece, dir: Vec3) -> Option<Ivl> {
        if let (Some(h), Some(k)) = (self.hulls(side), p.cell)
            && let Some(hull) = h.get(k)
        {
            return Some(hull.range_along(dir));
        }
        if let Some(form) = &p.along {
            return Some(form.range_along(dir));
        }
        self.surfaces.get(side)?.range_along(dir, p.uv)
    }

    /// The piece of surface `side` over `uv` with its box and slab; `cell` is the index of
    /// its patch's hull when the piece is the whole patch.
    fn piece(&self, side: usize, uv: Extent2d, cell: Option<usize>) -> Option<Piece> {
        let s = *self.surfaces.get(side)?;
        let hull = cell.and_then(|k| self.hulls(side)?.get(k));
        let bbox = match hull.and_then(Hull::bbox) {
            Some(b) => b,
            None => s.box_over(uv)?,
        };
        self.piece_in(side, uv, bbox, cell, None)
    }

    /// [`Self::piece`] with the box given; `whole` is the piece's index in its side's cells
    /// when it is a whole cell, whose range form is then kept there ([`SideCells::alongs`]).
    fn piece_in(
        &self,
        side: usize,
        uv: Extent2d,
        bbox: Extent3d,
        cell: Option<usize>,
        whole: Option<usize>,
    ) -> Option<Piece> {
        let s = *self.surfaces.get(side)?;
        let hull = cell.and_then(|k| self.hulls(side)?.get(k));
        let made = || {
            s.along_form(uv)
                .as_ref()
                .and_then(scx_surface::AlongForm::single)
        };
        let along = if hull.is_some() {
            None
        } else if let Some(kept) = whole.and_then(|k| self.sides.get(side)?.alongs.get(k)) {
            *kept.get_or_init(made)
        } else {
            made()
        };
        let mut piece = Piece {
            uv,
            bbox,
            slabs: [None; 2],
            cell,
            along,
            whole,
        };
        let normal = s
            .normal(uv.mid(), [Approach::Above; 2])
            .map(UnitVec3::as_vec);
        let axes = [hull.and_then(Hull::axis).or(normal), normal];
        let slab = |axis: Option<Vec3>| {
            let n = axis?;
            let own = self.range(side, &piece, n)?;
            let len = Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z))
                .norm()
                .hi;
            Some(Slab {
                axis: n,
                own,
                tol: (Ivl::from(self.tol) * Ivl::from(len)).hi,
            })
        };
        // The second slab is the surface's normal at the middle, when the net's own differs.
        let second = if axes[0] == axes[1] { None } else { axes[1] };
        piece.slabs = [slab(axes[0]), slab(second)];
        Some(piece)
    }

    /// The children of `pair` that survive the proofs: its larger piece (by box) halved on
    /// the side that shrinks it most, each half paired with the other piece. Zero children
    /// is a proof that the pair holds no meeting.
    ///
    /// Charges one unit per child pair and polls `stop` after each charge.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where `pair` lies when it cannot be halved (every piece no
    /// larger than the resolution, or not splittable in `f64`); [`SsiError::Budget`] and
    /// [`SsiError::Stopped`].
    pub fn halve(
        &self,
        pair: &PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PiecePair>, SsiError> {
        self.divide(pair, |side, p| self.split(side, p, pair.axis), budget, stop)
    }

    /// [`Self::halve`] with `split` for a side's piece in two.
    fn divide(
        &self,
        pair: &PiecePair,
        split: impl Fn(usize, &Piece) -> Option<[Piece; 2]>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PiecePair>, SsiError> {
        let Some(halves) = self.halves(pair, split) else {
            return Err(pair.unresolved());
        };
        let mut out = Vec::with_capacity(2);
        for child in halves {
            budget.charge(1)?;
            stop.check()?;
            if let Some((next, axis)) = self.prove(&child) {
                out.push(PiecePair {
                    next,
                    axis,
                    ..child
                });
            }
        }
        Ok(out)
    }

    /// `pair` with one of its pieces in two by `split`: the hinted piece, or the other where that
    /// cannot be split. `None` where neither can (no larger than the resolution, or not
    /// splittable in `f64`).
    fn halves(
        &self,
        pair: &PiecePair,
        split: impl Fn(usize, &Piece) -> Option<[Piece; 2]>,
    ) -> Option<[PiecePair; 2]> {
        let order = if pair.next == 0 { [0, 1] } else { [1, 0] };
        order.into_iter().find_map(|which| {
            let piece = if which == 0 { &pair.a } else { &pair.b };
            if piece.bbox.max_length() <= self.floor {
                return None;
            }
            Some(split(which, piece)?.map(|h| {
                if which == 0 {
                    PiecePair::new(h, pair.b)
                } else {
                    PiecePair::new(pair.a, h)
                }
            }))
        })
    }

    /// Whether the two patches are proved to have no crossing that would cut either: they do
    /// not pass through each other by more than the coincidence `tol` anywhere inside both, and no side of the
    /// one meets the other but on a rim of both ([`Self::sides_on_sides`]). What meeting they have is
    /// a touch inside both, which this does not exclude, or lies on a rim of both (row
    /// PF4788: a sweep's wall resting on the next one's along the rim they share, tangent there).
    /// `false` is "not proved".
    ///
    /// The second condition is asked first. What follows it shows nothing where one patch ends on
    /// the other's inside: it is on one side of it then, and the patch that goes on from that side may be on
    /// the other, the crossing between the two being this pair's to give (t2's control: a square
    /// that ends on another it stands across).
    ///
    /// The surviving pairs are cut until both pieces are flat ([`Self::flat_pairs`]) and taken by
    /// **region**, the pairs joined by a chain of pairs each **beside** the next: whose boxes meet
    /// on both surfaces. Each pair of a region is given a direction, the normal of its piece of
    /// one surface, turned so that the directions of any two pairs beside each other are
    /// within a right angle: one side of that surface over the whole region. Then along the
    /// direction of each pair the second surface is shown never to stand over the first by more than
    /// `tol` on that pair and all those beside it: none of them holds points `a`, `b` with
    /// `b - a = t n` and `t > tol` ([`Self::not_over`]).
    ///
    /// That excludes a crossing inside both patches. Where the surfaces meet there at `(p, q)`, every pair that holds
    /// `(p, q)` survives and they are beside each other, so along one direction the
    /// surfaces keep their order on whole flat pieces all round `p` and `q`. Surfaces that cross
    /// there have differences `b - a` in every direction, of any length up to what those pieces
    /// reach past the crossing. A side read for each piece by its own normal alone shows no
    /// such thing: two pieces either side of a crossing may each be on the same side by their own.
    /// Nor do pieces cut down to the coincidence, which are within it on both sides: so pieces are
    /// cut here only until they are flat, and what is cut further to prove a pair keeps every
    /// part of it, those apart from the other surface too.
    ///
    /// Tried are the normals of the one surface and of the other, each both ways, in turn, a
    /// halving each.
    ///
    /// perf: up to [`MOST_SIDED`] halvings for each of four choices in a region, depth
    /// first; a choice that shows nothing mostly ends at the first few, where a point is seen to
    /// breach it ([`Self::seen_over`]); and a test of boxes for each two flat pairs of a region.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub(crate) fn one_sided(&self, budget: &mut Budget, stop: &Stop) -> Result<bool, SsiError> {
        if !self.sides_on_sides(budget, stop)? {
            return Ok(false);
        }
        let Some(mut left) = self.flat_pairs(budget, stop)? else {
            return Ok(false);
        };
        while let Some(first) = left.pop() {
            let mut region = vec![first];
            let mut next = 0;
            while let Some(&at) = region.get(next) {
                budget.charge(1)?;
                stop.check()?;
                region.extend(left.extract_if(.., |p| beside(&at, p)));
                next += 1;
            }
            if !self.region_one_sided(&region, budget, stop)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// A piece in two across its longer side in space.
    fn halved(&self, side: usize, p: &Piece) -> Option<[Piece; 2]> {
        let s = *self.surfaces.get(side)?;
        let chosen = parts(s, p, longer_along_u(s, p), |a, b| 0.5 * (a + b))?;
        self.pieces_in(side, chosen)
    }

    /// Whether the two pieces of `pair` are proved apart by more than the coincidence along a direction
    /// square to a side of one of them in its surface, at the side's middle. `false` is "not
    /// proved". A net's piece is read by its own control points where they can be cut
    /// ([`Self::cut`], as [`Self::apart_square`] does): a straight side is one point then.
    fn apart_sideways(&self, pair: &PiecePair) -> bool {
        let [a, b] = self.surfaces;
        let ways = [square_to_sides(a, &pair.a), square_to_sides(b, &pair.b)];
        self.apart_by(pair, ways.as_flattened())
    }

    /// Whether the two pieces of `pair` are proved apart by more than the coincidence along one of `ways`, any
    /// directions: these need no certificate. `false` is "not proved".
    fn apart_by(&self, pair: &PiecePair, ways: &[Option<Vec3>]) -> bool {
        let cut = [self.cut(0, &pair.a), self.cut(1, &pair.b)];
        let range = |side: usize, p: &Piece, m: Vec3| match cut.get(side) {
            Some(Some(hull)) => Some(hull.range_along(m)),
            _ => self.range(side, p, m),
        };
        ways.iter()
            .flatten()
            .any(|&m| match (range(0, &pair.a, m), range(1, &pair.b, m)) {
                (Some(ra), Some(rb)) => self.ranges_apart(ra, rb, m),
                _ => false,
            })
    }

    /// The surviving pairs cut until both pieces are flat ([`Self::is_flat`]), those proved apart
    /// left out. `None` where a piece can be cut no further before it is, or there are more than
    /// [`MOST_FLAT`].
    pub(super) fn flat_pairs(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<PiecePair>>, SsiError> {
        let (mut stack, mut out) = (self.pairs.clone(), Vec::new());
        while let Some(pair) = stack.pop() {
            budget.charge(1)?;
            stop.check()?;
            let next = match [self.is_flat(0, &pair.a), self.is_flat(1, &pair.b)] {
                [true, true] => {
                    if out.len() >= MOST_FLAT {
                        return Ok(None);
                    }
                    out.push(pair);
                    continue;
                }
                [flat, _] => usize::from(flat),
            };
            let split = |side, p: &Piece| self.split_longer(side, p);
            match self.divide(&PiecePair { next, ..pair }, split, budget, stop) {
                Ok(parts) if out.len() + stack.len() + parts.len() > MOST_FLAT => return Ok(None),
                Ok(parts) => stack.extend(parts),
                Err(SsiError::Unresolved { .. }) => return Ok(None),
                Err(e) => return Err(e),
            }
        }
        Ok(Some(out))
    }

    /// The directions of `region`'s pairs along the normals of surface `side`, turned one way over
    /// the whole region, the first pair's as it stands or `turned`; for each pair its own and
    /// then those of the pairs beside it. `None` where a piece has no normal or two pairs beside
    /// each other come to directions not within a right angle, or a pair has more than
    /// [`MOST_WAYS`]. Charges a unit for each pair and each beside it, and polls `stop`.
    fn directions(
        &self,
        region: &[PiecePair],
        near: &[Vec<usize>],
        side: usize,
        turned: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<Vec3>>>, SsiError> {
        let mut looked = || -> Result<(), SsiError> {
            budget.charge(1)?;
            stop.check()?;
            Ok(())
        };
        let Some(s) = self.surfaces.get(side) else {
            return Ok(None);
        };
        let mut normals: Vec<Vec3> = Vec::with_capacity(region.len());
        for p in region {
            looked()?;
            let uv = if side == 0 { p.a.uv } else { p.b.uv };
            let Some(n) = s.normal(uv.mid(), [Approach::Above; 2]) else {
                return Ok(None);
            };
            normals.push(n.as_vec());
        }
        let mut ups: Vec<Option<Vec3>> = vec![None; region.len()];
        let (Some(&first), Some(slot)) = (normals.first(), ups.first_mut()) else {
            return Ok(None);
        };
        *slot = Some(if turned { -first } else { first });
        let mut stack = vec![0];
        while let Some(k) = stack.pop() {
            let (Some(&Some(up)), Some(beside)) = (ups.get(k), near.get(k)) else {
                return Ok(None);
            };
            for &j in beside {
                looked()?;
                let (Some(&n), Some(slot)) = (normals.get(j), ups.get_mut(j)) else {
                    return Ok(None);
                };
                match slot {
                    Some(other) if up.dot(*other) > 0.0 => {}
                    Some(_) => return Ok(None),
                    None => {
                        *slot = Some(if up.dot(n) > 0.0 { n } else { -n });
                        stack.push(j);
                    }
                }
            }
        }
        // perf: pairs along a ruling have the same normal, which is kept once for each pair.
        let mut out = Vec::with_capacity(region.len());
        for (k, beside) in near.iter().enumerate() {
            let mut all: Vec<Vec3> = Vec::new();
            for &j in core::iter::once(&k).chain(beside) {
                looked()?;
                let Some(&Some(up)) = ups.get(j) else {
                    return Ok(None);
                };
                if !all.contains(&up) {
                    if all.len() >= MOST_WAYS {
                        return Ok(None);
                    }
                    all.push(up);
                }
            }
            out.push(all);
        }
        Ok(Some(out))
    }

    /// Whether one choice of directions is shown for `region` ([`Self::one_sided`]).
    fn region_one_sided(
        &self,
        region: &[PiecePair],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let (mut near, mut count) = (Vec::with_capacity(region.len()), 0);
        for (k, p) in region.iter().enumerate() {
            budget.charge(1)?;
            stop.check()?;
            let mut by = Vec::new();
            for (j, q) in region.iter().enumerate() {
                if j == k || !beside(p, q) {
                    continue;
                }
                count += 1;
                if count > MOST_NEAR {
                    return Ok(false);
                }
                by.push(j);
            }
            near.push(by);
        }
        let mut looks = Vec::with_capacity(4);
        for (side, turned) in [(0, false), (0, true), (1, false), (1, true)] {
            let Some(ups) = self.directions(region, &near, side, turned, budget, stop)? else {
                continue;
            };
            let left = self.not_proved(region.iter().copied().zip(0..), &ups, budget, stop)?;
            if left.is_empty() {
                return Ok(true);
            }
            let look = SideLook { ups, left };
            looks.push(look);
        }
        for _ in 0..MOST_SIDED {
            let mut open = Vec::with_capacity(looks.len());
            for mut look in looks {
                match self.look_on(&mut look, budget, stop)? {
                    Some(true) => return Ok(true),
                    Some(false) => {}
                    None => open.push(look),
                }
            }
            if open.is_empty() {
                return Ok(false);
            }
            looks = open;
        }
        Ok(false)
    }

    /// `look` taken on by a halving: `Some(true)` where no pair is left, so that its directions
    /// are shown, `Some(false)` where they are not to be, `None` where pairs are left.
    ///
    /// perf: a pair that a point shows to breach them ([`Self::seen_over`]) ends it at once.
    /// That rests on a sampled point, but only `true` is a proof here.
    fn look_on(
        &self,
        look: &mut SideLook,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, SsiError> {
        let Some((pair, k)) = look.left.pop() else {
            return Ok(Some(true));
        };
        if let Some(&up) = look.ups.get(k).and_then(|u| u.first())
            && self.seen_over(&pair, up)
        {
            return Ok(Some(false));
        }
        let Some(halves) = self.halves(&pair, |side, p| self.split(side, p, pair.axis)) else {
            return Ok(Some(false));
        };
        let open = self.not_proved(halves.map(|h| (h, k)), &look.ups, budget, stop)?;
        look.left.extend(open);
        Ok(look.left.is_empty().then_some(true))
    }

    /// Those of `pairs`, each with its place in `ups`, that are not proved
    /// ([`Self::not_over`]), the one where the second surface may reach furthest over the first
    /// last. Charges one unit a pair and polls `stop` after each.
    fn not_proved(
        &self,
        pairs: impl IntoIterator<Item = (PiecePair, usize)>,
        ups: &[Vec<Vec3>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(PiecePair, usize)>, SsiError> {
        let mut open = Vec::new();
        for (pair, k) in pairs {
            budget.charge(1)?;
            stop.check()?;
            let ups = ups.get(k).map_or(&[][..], Vec::as_slice);
            if let Some((reach, pair)) = self.not_over(&pair, ups) {
                open.push((reach, (pair, k)));
            }
        }
        open.sort_by(|(p, _), (q, _)| p.total_cmp(q));
        Ok(open.into_iter().map(|(_, open)| open).collect())
    }

    /// Whether the second surface is seen to stand over the first along `up` by more than twice the
    /// coincidence, at the middle of either piece. A sample: neither answer is a proof.
    fn seen_over(&self, pair: &PiecePair, up: Vec3) -> bool {
        let [a, b] = self.surfaces;
        let (p, q) = (pair.a.uv, pair.b.uv);
        let far = |t: Option<f64>| t.is_some_and(|t| t > 2.0 * self.tol);
        far(self.reach_from(a, p, b.point(q.mid()), up))
            || far(self.reach_from(b, q, a.point(p.mid()), -up))
    }

    /// The `t` with `s(uv) + t up = q` for a place `uv` of the part `over` of `s`, by Newton's steps
    /// from its middle; `None` where they leave it or do not come within half the coincidence.
    fn reach_from(&self, s: &Surface, over: Extent2d, q: Point3, up: Vec3) -> Option<f64> {
        let mut uv = over.mid();
        for _ in 0..6 {
            let jet = s.jet::<1>(uv, [Approach::Above; 2]);
            let (su, sv, to) = (jet.get(1, 0)?, jet.get(0, 1)?, q - s.point(uv));
            // `su du + sv dv + t up = to`
            let n = su.cross(sv);
            let det = n.dot(up);
            let t = to.dot(n) / det;
            if (to - up * t).length() <= 0.5 * self.tol {
                return Some(t);
            }
            uv = Point2::new(
                uv.x + to.cross(sv).dot(up) / det,
                uv.y + su.cross(to).dot(up) / det,
            );
            let (lo, hi) = (over.min(), over.max());
            if !(lo.x <= uv.x && uv.x <= hi.x && lo.y <= uv.y && uv.y <= hi.y) {
                return None;
            }
        }
        None
    }

    /// `None` where no points `a`, `b` of the two pieces of `pair` have `b - a = s up / |up|` with a
    /// distance `s` over the coincidence, for any `up` of `ups`; else the most `s` may be there and
    /// the pair with what to halve next. Such an `s` runs from the coincidence to the most that `b`
    /// reaches over `a` along `up`, over `|up|`: `(b - a) . up = s |up|`. Along any
    /// direction `m` `(b - a) . m` is then `s (up . m) / |up|`, so one `m` whose certified ranges allow no
    /// such value proves it: either piece's own slab axes, which part pieces that lie along each
    /// other, and the direction square to the first `up` from the one piece to the other, which
    /// parts those beside each other. A direction is a unit vector to rounding only: its length is
    /// enclosed, and every bound taken outward.
    pub(super) fn not_over(&self, pair: &PiecePair, ups: &[Vec3]) -> Option<(f64, PiecePair)> {
        let open = Some((f64::INFINITY, *pair));
        let ranges = |m: Vec3| Some([self.range(0, &pair.a, m)?, self.range(1, &pair.b, m)?]);
        let ups: Option<Vec<(Vec3, Ivl)>> = ups
            .iter()
            .map(|&up| {
                let long = exact(up).norm();
                (long.lo > 0.0 && long.hi.is_finite()).then_some((up, long))
            })
            .collect();
        let Some(ups) = ups else {
            return open;
        };
        let Some(&(own, _)) = ups.first() else {
            return open;
        };
        let to = pair.b.bbox.mid() - pair.a.bbox.mid();
        let across = (to - own * to.dot(own)).normalized().map(UnitVec3::as_vec);
        let slabs = pair.a.slabs.iter().chain(&pair.b.slabs).flatten();
        // Each `m` with whether it guides the next cut, the ranges and `up . m / |up|`. Pieces that share a
        // side overlap by nothing along the direction across it however small they are cut,
        // so that one proves and does not say where to cut.
        let axes = slabs.map(|s| (s.axis, true));
        let axes: Vec<_> = axes
            .chain(across.map(|m| (m, false)))
            .filter_map(|(m, guides)| {
                let cos = ups.iter().map(|&(up, long)| exact(up).dot(exact(m)) / long);
                Some((m, guides, ranges(m)?, cos.reduce(Ivl::hull)?))
            })
            .collect();
        let proves = |most: f64| {
            axes.iter().any(|&(_, _, [a, b], cos)| {
                let (has, needs) = (b - a, Ivl::new(self.tol, most) * cos);
                has.hi < needs.lo || needs.hi < has.lo
            })
        };
        // perf: no `s` is longer than the diagonal of the two boxes' union, which mostly proves as much
        // as the ranges along every `up` would.
        let all = pair.a.bbox.union(pair.b.bbox);
        let (lo, hi) = (exact(all.min().to_vec()), exact(all.max().to_vec()));
        let longest = (hi - lo).norm().hi.max(self.tol);
        if !longest.is_finite() {
            return open;
        }
        if proves(longest) {
            return None;
        }
        let mut most = f64::NEG_INFINITY;
        for &(up, long) in &ups {
            match ranges(up).map(|[a, b]| (Ivl::from((b - a).hi) / long).hi) {
                Some(reach) if reach.is_finite() => most = most.max(reach),
                _ => return open,
            }
        }
        if most <= self.tol || proves(most) {
            return None;
        }
        let mut best: Option<(f64, usize, Vec3)> = None;
        for &(m, guides, [a, b], cos) in &axes {
            let (has, needs) = (b - a, Ivl::new(self.tol, most) * cos);
            let overlap = has.hi.min(needs.hi) - has.lo.max(needs.lo);
            let wider = usize::from(b.hi - b.lo > a.hi - a.lo);
            if guides && overlap.is_finite() && best.is_none_or(|(o, _, _)| overlap < o) {
                best = Some((overlap, wider, m));
            }
        }
        let next = best.map_or(*pair, |(_, next, m)| PiecePair {
            next,
            axis: Some(m),
            ..*pair
        });
        Some((most, next))
    }

    /// Halves `pair` and its survivors, round by round, until none survives (`Ok(None)`:
    /// the pair is proved to hold no meeting) or one cannot be halved or the surviving front
    /// holds more than `front` pairs, which names the first such pair (`Ok(Some(pair))`: not
    /// proved either way). The width limit is a policy of effort, not of proof: a pair that
    /// is apart by a small margin keeps a narrow front, and one the surfaces cross keeps
    /// widening it. The same inputs give the same pair.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub fn settle(
        &self,
        pair: PiecePair,
        front: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<PiecePair>, SsiError> {
        let mut now = vec![pair];
        while !now.is_empty() {
            if now.len() > front {
                return Ok(now.into_iter().next());
            }
            let mut next = Vec::new();
            for p in &now {
                match self.halve(p, budget, stop) {
                    Ok(children) => next.extend(children),
                    // The floor: this pair is undecided where it lies.
                    Err(SsiError::Unresolved { .. }) => return Ok(Some(*p)),
                    Err(e) => return Err(e),
                }
            }
            now = next;
        }
        Ok(None)
    }
}

/// A vector's coordinates as the points they are.
fn exact(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The sides of the extent `whole` that `uv`, a part of it, reaches, each over that part: low and high `u`,
/// low and high `v`.
fn sides_of(uv: &Extent2d, whole: &Extent2d) -> [Option<Extent2d>; 4] {
    let (lo, hi, l, h) = (uv.min(), uv.max(), whole.min(), whole.max());
    [
        (lo.x <= l.x, [lo.x, lo.y, lo.x, hi.y]),
        (hi.x >= h.x, [hi.x, lo.y, hi.x, hi.y]),
        (lo.y <= l.y, [lo.x, lo.y, hi.x, lo.y]),
        (hi.y >= h.y, [lo.x, hi.y, hi.x, hi.y]),
    ]
    .map(|(on, [a, b, c, d])| Extent2d::from_bounds(a, b, c, d).filter(|_| on))
}

/// Whether two pairs are beside each other: their pieces' boxes meet on both surfaces. Pieces
/// that share a point of their surface have boxes that meet, across a seam or at a pole too.
fn beside(p: &PiecePair, q: &PiecePair) -> bool {
    !boxes_apart(&p.a.bbox, &q.a.bbox, 0.0) && !boxes_apart(&p.b.bbox, &q.b.bbox, 0.0)
}

/// Whether a pair is near what is found, told whether both its pieces are flat, charging
/// its work to the budget ([`Candidates::leave_found`]).
pub(super) type Met<'m> =
    dyn FnMut(&PiecePair, bool, &mut Budget, &Stop) -> Result<bool, SsiError> + 'm;

impl Candidates<'_> {
    /// Keeps the pairs, or the parts of them, that could hold a curve not found yet (row
    /// PF693): `met` says whether a pair is near something already found, told
    /// whether both its pieces are flat.
    ///
    /// The rule is the pin's (`find_interior_curves_from_node_pairs`), on its flat leaves: a
    /// pair near what is found is dropped once both its pieces are flat ([`Self::is_flat`]) or
    /// no larger than the resolution, and cut until then ([`Self::split_longer`]); a pair away
    /// from it is kept whole. A second curve within a flat pair's width of one already found is
    /// therefore not seen: an answer that rests on this is sampled, never a proof.
    ///
    /// Charges one unit per pair looked at and one per part; `met` charges its own work to
    /// the same budget and polls the same stop.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`], and any error of `met`.
    pub(super) fn leave_found(
        &mut self,
        met: &mut Met<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SsiError> {
        let mut kept = Vec::new();
        for pair in core::mem::take(&mut self.pairs) {
            // Each pair with what is known of its pieces' flatness: a cut leaves one piece
            // whole, and its flatness with it (row PF1763).
            let mut stack = vec![(pair, [None; 2])];
            while let Some((pair, known)) = stack.pop() {
                budget.charge(1)?;
                stop.check()?;
                let flat_of = |side: usize, p: &Piece, known: Option<bool>| match known {
                    Some(f) => f,
                    None => self.is_flat(side, p),
                };
                let flat = [flat_of(0, &pair.a, known[0]), flat_of(1, &pair.b, known[1])];
                if !met(&pair, flat == [true; 2], budget, stop)? {
                    kept.push(pair);
                    continue;
                }
                let next = match flat {
                    [true, true] => continue,
                    [true, false] => 1,
                    [false, true] => 0,
                    [false, false] => pair.next,
                };
                let pair = PiecePair { next, ..pair };
                let split = |side, p: &Piece| self.split_longer(side, p);
                match self.divide(&pair, split, budget, stop) {
                    Ok(parts) => stack.extend(parts.into_iter().rev().map(|c| {
                        let known = [
                            (c.a == pair.a).then_some(flat[0]),
                            (c.b == pair.b).then_some(flat[1]),
                        ];
                        (c, known)
                    })),
                    Err(SsiError::Unresolved { .. }) => {}
                    Err(e) => return Err(e),
                }
            }
        }
        self.pairs = kept;
        Ok(())
    }

    /// Whether a piece is as flat as a leaf of the pin's surface cache (`cache_tolerances`):
    /// its width across its middle normal at most 1/40 of its size, and its corners' normals
    /// within 20 degrees of the middle's (1/15 and 40 degrees on a surface of degree at most 2
    /// both ways). A rule of effort, not of proof.
    fn is_flat(&self, side: usize, p: &Piece) -> bool {
        let Some(&s) = self.surfaces.get(side) else {
            return false;
        };
        let low = match s {
            Surface::Nurbs(n) => [ParamAxis::U, ParamAxis::V]
                .iter()
                .all(|&axis| n.knot_vector(axis).degree() <= 2),
            _ => true,
        };
        let (flat, turn) = if low { (15.0, 40.0_f64) } else { (40.0, 20.0) };
        let at = |x: f64, y: f64| {
            Point2::new(p.uv.x_interval().evaluate(x), p.uv.y_interval().evaluate(y))
        };
        let normal = |uv: Point2| s.normal(uv, [Approach::Above; 2]);
        let Some(n) = normal(p.uv.mid()) else {
            return false;
        };
        let mid = s.point(p.uv.mid());
        let size = 0.5
            * [(0.0, 0.0), (1.0, 1.0), (0.9, 0.1), (0.1, 0.9)]
                .iter()
                .map(|&(x, y)| (s.point(at(x, y)) - mid).length())
                .sum::<f64>();
        // A corner with no normal (a pole) turns nothing.
        let turns = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
            .iter()
            .filter_map(|&(x, y)| normal(at(x, y)))
            .any(|c| c.as_vec().dot(n.as_vec()) < fmath::cos(turn.to_radians()));
        !turns
            && self
                .range(side, p, n.as_vec())
                .is_some_and(|r| r.hi - r.lo <= size / flat)
    }
}

/// The refusal of a pair left undecided over the whole of both extents: `Unresolved` at
/// the middle of the overlap of the surfaces' certified boxes (or of their union when they
/// do not overlap), of that box's longest side. A box that cannot be enclosed (a value not
/// finite) is an undecided region of unbounded size, named at the middle of the two
/// extents' middle points.
pub(crate) fn whole_pair(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> SsiError {
    if let (Some(xa), Some(xb)) = (a.box_over(*ae), b.box_over(*be)) {
        let region = xa.intersect(xb).unwrap_or_else(|| xa.union(xb));
        SsiError::Unresolved {
            at: region.mid(),
            size: Length::from_mm(region.max_length()),
        }
    } else {
        let (pa, pb) = (a.point(ae.mid()), b.point(be.mid()));
        SsiError::Unresolved {
            at: pa + (pb - pa) * 0.5,
            size: Length::from_mm(f64::INFINITY),
        }
    }
}

/// The largest coordinate magnitude of a box.
fn magnitude(b: &Extent3d) -> f64 {
    [
        b.x_min(),
        b.y_min(),
        b.z_min(),
        b.x_max(),
        b.y_max(),
        b.z_max(),
    ]
    .iter()
    .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The tolerance to give [`BoxTree::pairs`] so that every pair it drops is apart by more than
/// `tol` in the reals. Its test is `a.min > b.max + t`, and the rounded sum differs from the
/// real one by at most `2^-53 (|b.max| + t)`; with `reach` the largest coordinate of any box
/// and `EPSILON = 2^-52`, `t = tol + 4 EPSILON (reach + tol)` (rounded up) exceeds `tol` by
/// more than that error, so `a.min > fl(b.max + t)` gives `a.min > b.max + tol`. The same
/// holds for `b.min - t`.
fn box_tolerance(tol: f64, reach: f64) -> f64 {
    let pad = (Ivl::from(4.0 * f64::EPSILON) * (Ivl::from(reach) + Ivl::from(tol))).hi;
    (Ivl::from(tol) + Ivl::from(pad)).hi
}

/// Whether two boxes are apart by more than `tol` on some axis, by interval subtraction
/// (the difference rounded down, compared with `tol`).
pub(crate) fn boxes_apart(a: &Extent3d, b: &Extent3d, tol: f64) -> bool {
    let gap = |lo: f64, hi: f64| (Ivl::from(lo) - Ivl::from(hi)).lo > tol;
    gap(a.x_min(), b.x_max())
        || gap(a.y_min(), b.y_max())
        || gap(a.z_min(), b.z_max())
        || gap(b.x_min(), a.x_max())
        || gap(b.y_min(), a.y_max())
        || gap(b.z_min(), a.z_max())
}

impl Candidates<'_> {
    /// The Bézier hulls of surface `side` over its extent's knot spans, when it is a NURBS
    /// surface with certified weights.
    fn hulls(&self, side: usize) -> Option<&Hulls> {
        self.sides.get(side)?.hulls.as_ref()
    }

    /// The piece of cell `k` of surface `side` ([`SideCells::new`]), its slabs worked out at its
    /// first ask and kept in `done`; `whole` where `cells` are the side's own, and no parts of them
    /// ([`slivers`]). `None` for an index past the cells.
    fn piece_of_cell(
        &self,
        side: usize,
        (cells, whole): (&[CellBox], bool),
        done: &mut [Option<Piece>],
        k: usize,
    ) -> Option<Piece> {
        let slot = done.get_mut(k)?;
        if slot.is_none() {
            let c = cells.get(k)?;
            *slot = self.piece_in(side, c.uv, c.bbox, c.cell, whole.then_some(k));
        }
        *slot
    }

    /// The net of surface `side` over the whole cell `p`, made at its first ask and kept in the
    /// side's cells ([`SideCells::nets`]); `None` for a piece that is not a whole cell (made
    /// by the caller, not kept).
    fn kept_net(&self, side: usize, p: &Piece) -> Option<&Option<Net>> {
        let (k, s) = (p.whole?, *self.surfaces.get(side)?);
        let slot = self.sides.get(side)?.nets.get(k)?;
        Some(slot.get_or_init(|| Net::of(s, &p.uv)))
    }

    /// A piece's two halves on the uv side that narrows them most, each with its certified
    /// box: by their range along `axis` where there is one (the direction the proof that is
    /// failing looks along), else by their boxes' longest side. `None` when no side splits
    /// (a middle equal to an end) or a box cannot be enclosed. The first half is the lower.
    fn split(&self, side: usize, p: &Piece, axis: Option<Vec3>) -> Option<[Piece; 2]> {
        let s = *self.surfaces.get(side)?;
        let worst = |h: &[(Extent2d, Extent3d); 2]| {
            let width = |&(uv, bbox): &(Extent2d, Extent3d)| {
                axis.and_then(|n| s.range_along(n, uv))
                    .map_or_else(|| bbox.max_length(), |r| r.hi - r.lo)
            };
            width(&h[0]).max(width(&h[1]))
        };
        let middle = |a: f64, b: f64| 0.5 * (a + b);
        let chosen = match (parts(s, p, true, middle), parts(s, p, false, middle)) {
            (Some(u), Some(v)) => Some(if worst(&v) < worst(&u) { v } else { u }),
            (Some(h), None) | (None, Some(h)) => Some(h),
            (None, None) => None,
        }?;
        self.pieces_in(side, chosen)
    }

    /// A piece cut across the uv side it is longer along in space, at [`OFF_MIDDLE`] of it.
    /// [`Self::split`] narrows what a proof looks at, and where neither cut narrows that it
    /// may cut one side for ever. Here the longer side goes down by about half each time, so
    /// both do: the piece becomes flat, or its box no larger than the resolution, after about
    /// `log2(size / resolution)` cuts of each side. [`Self::divide`] stops there.
    ///
    /// `None` too for a leaf of the pin's surface cache (row PF1053): a side under
    /// [`LEAF_SIDE`] of the extent's is not cut, the other side instead when it is over
    /// [`LEAF_OTHER`] of the extent's, else nothing is. Without it, two surfaces that lie
    /// within the coincidence of each other along a strip are cut down to the resolution
    /// all along it, millions of pairs, where the pin stops at its leaves.
    fn split_longer(&self, side: usize, p: &Piece) -> Option<[Piece; 2]> {
        let s = *self.surfaces.get(side)?;
        let e = self.extents.get(side)?;
        let longer = longer_along_u(s, p);
        let (x, y) = (p.uv.x_length(), p.uv.y_length());
        let small = [x < LEAF_SIDE * e.x_length(), y < LEAF_SIDE * e.y_length()];
        let big = [x > LEAF_OTHER * e.x_length(), y > LEAF_OTHER * e.y_length()];
        // The longer side; else the other when the longer is too small and it is not.
        let u = match (longer, small, big) {
            (true, [false, _], _) | (false, [_, true], [true, _]) => true,
            (false, [_, false], _) | (true, [true, _], [_, true]) => false,
            _ => return None,
        };
        let at = |a: f64, b: f64| (1.0 - OFF_MIDDLE) * a + OFF_MIDDLE * b;
        let chosen = parts(s, p, u, at)?;
        self.pieces_in(side, chosen)
    }

    /// The two parts of a piece as pieces.
    fn pieces_in(&self, side: usize, parts: [(Extent2d, Extent3d); 2]) -> Option<[Piece; 2]> {
        let [a, b] = parts;
        Some([
            self.piece_in(side, a.0, a.1, None, None)?,
            self.piece_in(side, b.0, b.1, None, None)?,
        ])
    }
}

/// At the middle of each side of a piece the direction in the surface's tangent plane there square
/// to the side, one of its two ways; `None` where there is none.
fn square_to_sides(s: &Surface, p: &Piece) -> [Option<Vec3>; 4] {
    let (lo, hi, m) = (p.uv.min(), p.uv.max(), p.uv.mid());
    [
        (Point2::new(lo.x, m.y), false),
        (Point2::new(hi.x, m.y), false),
        (Point2::new(m.x, lo.y), true),
        (Point2::new(m.x, hi.y), true),
    ]
    .map(|(at, along_u)| {
        let jet = s.jet::<1>(at, [Approach::Above; 2]);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let side = if along_u { su } else { sv };
        su.cross(sv).cross(side).normalized().map(UnitVec3::as_vec)
    })
}

/// Whether a piece is at least as long along `u` as along `v` in space, across its middle.
fn longer_along_u(s: &Surface, p: &Piece) -> bool {
    let mid = p.uv.mid();
    let length = |along_u: bool| -> f64 {
        let at = |i: u8| {
            let f = 0.25 * f64::from(i);
            s.point(if along_u {
                Point2::new(p.uv.x_interval().evaluate(f), mid.y)
            } else {
                Point2::new(mid.x, p.uv.y_interval().evaluate(f))
            })
        };
        (0..4).map(|i| (at(i + 1) - at(i)).length()).sum()
    };
    length(true) >= length(false)
}

/// The two parts of a piece cut across `u` (else `v`) at `at(low, high)` of that side, the
/// lower first, each with its certified box. `None` when the side does not split (the cut equal
/// to an end) or a box cannot be enclosed.
fn parts(
    s: &Surface,
    p: &Piece,
    across_u: bool,
    at: fn(f64, f64) -> f64,
) -> Option<[(Extent2d, Extent3d); 2]> {
    let (lo, hi) = (p.uv.min(), p.uv.max());
    let (a, b) = if across_u { (lo.x, hi.x) } else { (lo.y, hi.y) };
    let m = at(a, b);
    if !(m > a && m < b) {
        return None;
    }
    let (e0, e1) = if across_u {
        (
            Extent2d::from_bounds(lo.x, lo.y, m, hi.y)?,
            Extent2d::from_bounds(m, lo.y, hi.x, hi.y)?,
        )
    } else {
        (
            Extent2d::from_bounds(lo.x, lo.y, hi.x, m)?,
            Extent2d::from_bounds(lo.x, m, hi.x, hi.y)?,
        )
    };
    Some([(e0, s.box_over(e0)?), (e1, s.box_over(e1)?)])
}

/// [`onto_knots`], from `store` where an earlier ask made it for the same surface (by its
/// place), extent and accuracy, and kept there otherwise (row PF3625); made afresh without a
/// store.
pub(super) fn kept_onto_knots(
    store: Option<&mut CellStore>,
    s: &Surface,
    extent: &Extent2d,
    acc: Accuracy,
) -> Extent2d {
    let (Some(store), Surface::Nurbs(_)) = (store, s) else {
        return onto_knots(s, extent, acc);
    };
    let key = (
        std::ptr::from_ref(s).addr(),
        extent_bits(extent),
        acc.length().mm().to_bits(),
    );
    *store
        .knotted
        .entry(key)
        .or_insert_with(|| onto_knots(s, extent, acc))
}

/// `s`'s box over `extent` ([`Surface::box_over`]), a NURBS surface's kept in `store`.
pub(super) fn kept_box(
    store: Option<&mut CellStore>,
    s: &Surface,
    extent: &Extent2d,
) -> Option<Extent3d> {
    let (Some(store), Surface::Nurbs(_)) = (store, s) else {
        return s.box_over(*extent);
    };
    let key = (std::ptr::from_ref(s).addr(), extent_bits(extent));
    *(store.boxes)
        .entry(key)
        .or_insert_with(|| s.box_over(*extent))
}

/// `extent` with each end of a NURBS side moved in onto a knot line that lies inside it
/// within the face's accuracy (row `PF1241`).
///
/// A face's window is read from its pcurves, which are only within the face's accuracy of
/// its edges: an end a hair past a knot (a pcurve's `-4.4e-16` beside the knot at `0`, or
/// `10 + 2.2e-13` beside the knot at `10`) is that knot as far as the face can tell. Left
/// as it is, the knot cuts a sliver off the window. Where the other surface holds that knot
/// line (a plane through a wall's knot), the whole sliver is within the coincidence, has no
/// area to be a coincident patch, and its zero set cannot be told from its rim, so the pair
/// stalls (`AlongRim`). Moved onto the knot, the line is the window's rim and is traced as
/// one.
///
/// The strip left out is proved within `acc` of the knot line: its width in 3D is at most
/// its width in the parameter times the certified bound of `|S_v|` (or `|S_u|`) over it
/// (the mean value theorem, in interval arithmetic). `acc` is the face's own recorded
/// accuracy, no new tolerance; an exact face (`acc` zero) has no strip moved. Other kinds of
/// surface are returned as they are.
///
/// A strip whose two sides are seen farther apart than `acc` is not thin, and is told so
/// without the bound ([`apart_across`], PF2311): the same answer, as the bound times the
/// width is at least that distance.
pub(super) fn onto_knots(s: &Surface, extent: &Extent2d, acc: Accuracy) -> Extent2d {
    let Surface::Nurbs(n) = s else {
        return *extent;
    };
    let acc = acc.length().mm();
    let degree = n.degree(ParamAxis::U) + n.degree(ParamAxis::V) + 2;
    let domain = n.domain();
    // Whether the strip of `extent` between `a` and `b` on `axis` is within `acc` of its
    // sides: its parameter width times the bound of the partial across it.
    let thin = |axis: ParamAxis, a: f64, b: f64| -> bool {
        let (p, q) = match axis {
            ParamAxis::U => (
                Point2::new(a, extent.y_min()),
                Point2::new(b, extent.y_min()),
            ),
            ParamAxis::V => (
                Point2::new(extent.x_min(), a),
                Point2::new(extent.x_min(), b),
            ),
        };
        if domain.contains_point(p, 0.0)
            && domain.contains_point(q, 0.0)
            && apart_across(s, p, q, degree, acc)
        {
            return false;
        }
        let strip = match axis {
            ParamAxis::U => Extent2d::from_bounds(a, extent.y_min(), b, extent.y_max()),
            ParamAxis::V => Extent2d::from_bounds(extent.x_min(), a, extent.x_max(), b),
        };
        let Some(jet) = strip.and_then(|e| s.jet1_over(e)) else {
            return false;
        };
        let across = match axis {
            ParamAxis::U => jet.su,
            ParamAxis::V => jet.sv,
        };
        (across.norm() * (Ivl::from(b) - Ivl::from(a))).hi <= acc
    };
    let snap = |axis: ParamAxis, lo: f64, hi: f64| -> (f64, f64) {
        // where the lines cannot be told, nothing is taken off
        let knots: Vec<f64> = (n.knot_lines(axis, lo, hi).into_iter().flatten())
            .map(|k| k.at)
            .collect();
        let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
            return (lo, hi);
        };
        let lo2 = if thin(axis, lo, first) { first } else { lo };
        let hi2 = if thin(axis, last, hi) { last } else { hi };
        if lo2 < hi2 { (lo2, hi2) } else { (lo, hi) }
    };
    let (u0, u1) = snap(ParamAxis::U, extent.x_min(), extent.x_max());
    let (v0, v1) = snap(ParamAxis::V, extent.y_min(), extent.y_max());
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(*extent)
}

/// Whether the exact points of the NURBS surface `s` at `p` and `q` (in its domain, on one
/// side of a strip) lie more than `acc` apart: their evaluated distance less the rounding of
/// the two points (the pin's `evaluation_rounding`, [`point_rounding`] at `degree` and each
/// point's largest coordinate) and of the distance itself (`gamma(8)` of it). Then the strip's
/// certified bound of the partial across it, times its width, exceeds `acc` too (it is at
/// least the exact distance, by the mean value theorem), so [`onto_knots`] reads the strip
/// as not thin without the bound (PF2311: the bound was a quarter of the Full check on 968).
///
/// The mean value argument: `p` and `q` end a segment across the strip, inside it and free
/// of knots (the strip runs from a window end to the first or last knot), so `S(q) - S(p)`
/// is the integral of the partial across along it, and `|S(q) - S(p)| <= sup |S_a| (b - a)`
/// with the sup over the strip. The certified bound's upper end is at least that sup, and its
/// product with the width is rounded outward: seen apart, the bound's test fails too.
fn apart_across(s: &Surface, p: Point2, q: Point2, degree: usize, acc: f64) -> bool {
    let (a, b) = (s.point(p), s.point(q));
    let size = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
    let rounding = point_rounding(degree, size(a)) + point_rounding(degree, size(b));
    let d = (a - b).length();
    d * (1.0 - gamma(8)) - rounding > acc
}

/// The distinct knots of a direction strictly inside `[lo, hi]`, on whichever copy of a closed
/// net the range lies ([`NurbsSurface::knot_lines`](scx_nurbs_surface::NurbsSurface::knot_lines)),
/// with `lo` and `hi` themselves as the ends. `None` where they cannot be told.
pub(super) fn breaks(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    axis: ParamAxis,
    lo: f64,
    hi: f64,
) -> Option<Vec<f64>> {
    let mut out = vec![lo];
    out.extend(n.knot_lines(axis, lo, hi)?.map(|k| k.at));
    out.push(hi);
    Some(out)
}
