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

use std::cell::OnceCell;

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{AlongPart, BezierPatch, Hull, Hulls, Surface};

use super::field;
use super::implicit::Implicit;
use super::patch::ByBox;
use crate::error::SsiError;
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
}

/// A cell of a surface's Bézier form over its extent with its certified box, before its
/// slabs are worked out ([`Candidates::cells`]).
#[derive(Clone, Copy, Debug)]
struct CellBox {
    uv: Extent2d,
    bbox: Extent3d,
    /// As [`Piece::cell`].
    cell: Option<usize>,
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
}

/// The surviving pairs of two surfaces over their extents, with what is needed to halve
/// them. Built by [`Candidates::new`]; the pairs are in the ascending order of their pieces'
/// indices (a surface's cells in u-major order), so the answer depends on nothing else.
#[derive(Debug)]
pub struct Candidates<'s> {
    surfaces: [&'s Surface; 2],
    /// The Bézier hulls of each surface over its extent's knot spans, when it is a NURBS
    /// surface with certified weights.
    hulls: [Option<Hulls>; 2],
    /// The same patches (the same spans, in the same order), to be cut to a piece ([`Candidates::apart_square`]): made at the first
    /// use, which few pairs come to.
    patches: [OnceCell<Vec<BezierPatch>>; 2],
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
        budget.charge(1)?;
        stop.check()?;
        let tol = coincident(res, acc[0], acc[1]).mm();
        let mut out = Self {
            surfaces: [a, b],
            // Only the patches over the extents (SD47): the pieces never leave them.
            hulls: [a.hulls_over(ae), b.hulls_over(be)],
            patches: [OnceCell::new(), OnceCell::new()],
            tol,
            floor: res.zone().mm(),
            extents: [*ae, *be],
            forms: [Implicit::of(a), Implicit::of(b)],
            pairs: Vec::new(),
            made: ByBox::default(),
        };
        let (Some(ca), Some(cb)) = (
            out.cells(0, ae, budget, stop)?,
            out.cells(1, be, budget, stop)?,
        ) else {
            return Err(whole_pair(a, ae, b, be));
        };
        let boxes = |cs: &[CellBox]| cs.iter().map(|c| c.bbox).collect::<Vec<_>>();
        let (ba, bb) = (boxes(&ca), boxes(&cb));
        let reach = ba
            .iter()
            .chain(&bb)
            .fold(0.0_f64, |m, x| m.max(magnitude(x)));
        let tree_a = BoxTree::new(&ba);
        let tree_b = BoxTree::new(&bb);
        let found = tree_a.pairs(&tree_b, box_tolerance(tol, reach));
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
                out.piece_of_cell(0, &ca, &mut pa, i),
                out.piece_of_cell(1, &cb, &mut pb, j),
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
            if field::apart(form, s, &piece.uv, &piece.bbox, self.tol) {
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
            let (lo, hi, m) = (p.uv.min(), p.uv.max(), p.uv.mid());
            [
                (Point2::new(lo.x, m.y), false),
                (Point2::new(hi.x, m.y), false),
                (Point2::new(m.x, lo.y), true),
                (Point2::new(m.x, hi.y), true),
            ]
            .into_iter()
            .any(|(at, along_u)| {
                let jet = s.jet::<1>(at, [Approach::Above; 2]);
                let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
                    return false;
                };
                let side = if along_u { su } else { sv };
                // Any direction proves: this one needs no certificate.
                let Some(t) = su.cross(sv).cross(side).normalized() else {
                    return false;
                };
                let t = t.as_vec();
                self.ranges_apart(ha.range_along(t), hb.range_along(t), t)
            })
        })
    }

    /// The hull of surface `side`'s control points over the piece `p` alone; `None` for an
    /// analytic surface, for a piece over more than one patch, and where a weight of the cut is not
    /// provably positive.
    fn cut(&self, side: usize, p: &Piece) -> Option<Hull> {
        let (s, hulls) = (self.surfaces.get(side)?, self.hulls.get(side)?.as_ref()?);
        let (k, _) = hulls.containing(&p.uv)?;
        let patches = self.patches.get(side)?.get_or_init(|| {
            self.extents
                .get(side)
                .and_then(|e| s.bezier_patches_over(e))
                .unwrap_or_default()
        });
        // `clipped` cuts a line of the net at the rounded share `(t - a) / (b - a)` of the patch's
        // side, off by at most `1.5 eps` of it, and the second cut of a direction carries the first
        // one's error: together under `6 eps` of the larger end. Cutting this much outside `p`
        // keeps all of it.
        let patch = patches.get(k)?;
        let all = patch.uv()?;
        let slack = |a: f64, b: f64| 16.0 * f64::EPSILON * a.abs().max(b.abs());
        let (lo, hi) = (all.min(), all.max());
        let (du, dv) = (slack(lo.x, hi.x), slack(lo.y, hi.y));
        let (lo, hi) = (p.uv.min(), p.uv.max());
        let wide = Extent2d::from_bounds(lo.x - du, lo.y - dv, hi.x + du, hi.y + dv)?;
        patch.clipped(&wide)?.hull()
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
        if let (Some(h), Some(k)) = (self.hulls.get(side)?.as_ref(), p.cell)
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
        let hull = cell.and_then(|k| self.hulls.get(side)?.as_ref()?.get(k));
        let bbox = match hull.and_then(Hull::bbox) {
            Some(b) => b,
            None => s.box_over(uv)?,
        };
        self.piece_in(side, uv, bbox, cell)
    }

    /// [`Self::piece`] with the box given.
    fn piece_in(
        &self,
        side: usize,
        uv: Extent2d,
        bbox: Extent3d,
        cell: Option<usize>,
    ) -> Option<Piece> {
        let s = *self.surfaces.get(side)?;
        let hull = cell.and_then(|k| self.hulls.get(side)?.as_ref()?.get(k));
        let along = match hull {
            Some(_) => None,
            None => s
                .along_form(uv)
                .as_ref()
                .and_then(scx_surface::AlongForm::single),
        };
        let mut piece = Piece {
            uv,
            bbox,
            slabs: [None; 2],
            cell,
            along,
        };
        let normal = s
            .normal(uv.mid(), [Approach::Above; 2])
            .map(scx_num::vector3d::UnitVec3::as_vec);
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
        // The hinted piece first; the other when it cannot be split.
        let order = if pair.next == 0 { [0, 1] } else { [1, 0] };
        for which in order {
            let piece = if which == 0 { &pair.a } else { &pair.b };
            if piece.bbox.max_length() <= self.floor {
                continue;
            }
            let Some(halves) = split(which, piece) else {
                continue;
            };
            let mut out = Vec::with_capacity(2);
            for h in halves {
                budget.charge(1)?;
                stop.check()?;
                let child = if which == 0 {
                    PiecePair::new(h, pair.b)
                } else {
                    PiecePair::new(pair.a, h)
                };
                if let Some((next, axis)) = self.prove(&child) {
                    out.push(PiecePair {
                        next,
                        axis,
                        ..child
                    });
                }
            }
            return Ok(out);
        }
        Err(pair.unresolved())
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
    /// Surface `side`'s cells over `extent`: the cells of its Bézier form with their
    /// certified boxes, u-major (their slabs are worked out by [`Self::piece_of_cell`]). The extent itself as the one cell when the form cannot be
    /// built (the box then is still certified, by the surface). `None` when a box cannot be
    /// enclosed. One unit a cell, charged before it is enclosed, and `stop` polled.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    fn cells(
        &self,
        side: usize,
        extent: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<CellBox>>, SsiError> {
        let Some(&s) = self.surfaces.get(side) else {
            return Ok(None);
        };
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
                vec![extent.x_min(), extent.x_max()],
                vec![extent.y_min(), extent.y_max()],
            ),
        };
        let hulls = self.hulls.get(side).and_then(Option::as_ref);
        let mut out = Vec::with_capacity(us.len().saturating_sub(1) * vs.len().saturating_sub(1));
        for u in us.windows(2) {
            for v in vs.windows(2) {
                budget.charge(1)?;
                stop.check()?;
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

    /// The piece of cell `k` of surface `side` ([`Self::cells`]), its slabs worked out at its
    /// first ask and kept in `done`. `None` for an index past the cells.
    fn piece_of_cell(
        &self,
        side: usize,
        cells: &[CellBox],
        done: &mut [Option<Piece>],
        k: usize,
    ) -> Option<Piece> {
        let slot = done.get_mut(k)?;
        if slot.is_none() {
            let c = cells.get(k)?;
            *slot = self.piece_in(side, c.uv, c.bbox, c.cell);
        }
        *slot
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
        let longer = length(true) >= length(false);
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
            self.piece_in(side, a.0, a.1, None)?,
            self.piece_in(side, b.0, b.1, None)?,
        ])
    }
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
        let knots: Vec<f64> = n.knot_lines(axis, lo, hi).map(|k| k.at).collect();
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
/// with `lo` and `hi` themselves as the ends.
pub(super) fn breaks(
    n: &scx_nurbs_surface::NurbsSurface<3>,
    axis: ParamAxis,
    lo: f64,
    hi: f64,
) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(n.knot_lines(axis, lo, hi).map(|k| k.at));
    out.push(hi);
    out
}
