// Written for solidcorex. Apache-2.0.
//! The proofs that one ask of a pair holds no crossing, tried before the intersector (module doc of
//! [`cross`](crate::cross), "Asks apart").

use std::collections::BTreeMap;

use scx_brep::{CellSides, UvSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;

use crate::cross::meeting::{Ended, Meeting};
use crate::cross::trace::asking::Asking;
use crate::cross::{
    BoxKey, apart_across_meridian, apart_along_axis, box_key, corner, hulls, parted, span_of_box,
};
use crate::gaps::Found;

/// What those proofs keep from one ask of a pair to the next, each face's piece being in many.
pub(in crate::cross) struct Clearing<'b> {
    /// How far apart two pieces are that hold no common point.
    reach: f64,
    /// Whether each piece of either face holds nothing to find.
    spent: [BTreeMap<BoxKey, bool>; 2],
    ranges: BTreeMap<BoxKey, Option<Ivl>>,
    /// Which side of either face's trims a piece lies.
    pub(in crate::cross) sides: [CellSides<'b>; 2],
    /// Whether the two surfaces run on into each other at the one vertex the faces share.
    runs_on: bool,
    /// The balls about the corners where a common point is no crossing then.
    held: Vec<(Point3, f64)>,
    pieces: hulls::Pieces,
}

impl<'b> Clearing<'b> {
    /// Nothing kept yet, for a pair that shares the vertices `at_corners` and no edge, or none.
    pub(in crate::cross) fn of(
        asking: &Asking<'_, '_, 'b>,
        at_corners: &[VertexId],
        check_contact: bool,
        reach: f64,
    ) -> Self {
        let &Meeting { a, b, allowed, .. } = asking.meeting;
        let meeting = asking.meeting;
        let (charted, pads) = (asking.charted, asking.nets.pads);
        let refused_at_once = asking.refused_at_once;
        // Chosen from the topology and the two normals before anything is asked. A common point
        // of the faces within `allowed - gap` of a shared vertex is within the allowance of an
        // edge's end there, on one face or the other, so no crossing.
        let runs_on = !check_contact && !refused_at_once && pads == [0.0; 2] && {
            let [box_a, box_b] = meeting.boxes;
            let span = span_of_box(box_a).min(span_of_box(box_b));
            at_corners
                .iter()
                .any(|&v| corner::runs_on([a, b], charted, v, span, allowed))
        };
        let held: Vec<(Point3, f64)> = if runs_on {
            (meeting.corners().iter())
                .filter(|k| k.gap < allowed)
                .map(|k| (k.at, allowed - k.gap))
                .collect()
        } else {
            Vec::new()
        };
        Self {
            reach,
            spent: Default::default(),
            ranges: BTreeMap::new(),
            sides: [a.cell_sides(), b.cell_sides()],
            runs_on,
            held,
            pieces: hulls::Pieces::default(),
        }
    }

    /// Whether the ask of `ea` and `eb` holds no crossing, `balls` the corners'.
    pub(in crate::cross) fn clears(
        &mut self,
        asking: &Asking<'_, '_, 'b>,
        balls: &[(Point3, f64)],
        (ea, eb): (Extent2d, Extent2d),
        budget: &mut Budget,
        stop: &Stop,
        out: &mut Found,
    ) -> Result<bool, Ended> {
        let &Meeting { a, b, .. } = asking.meeting;
        let (meeting, bands) = (asking.meeting, &asking.banding.bands);
        let &Asking {
            surfaces: [sa, sb],
            charted,
            refused_at_once,
            ..
        } = asking;
        let reach = self.reach;
        // A box whose image lies in a proved ball (module doc, "Corners decided first"),
        // or that holds no point of its face (module doc, "Outside the face"), leaves no
        // common point to find.
        // perf: an image enclosure per piece and ball, and a cell's side per piece (row
        // PF2378, docs/research/88 "split-gaps-1 slice 2").
        let mut spent = |k: usize, bx: Extent2d| {
            let (Some(kept), Some(side), Some(&s)) =
                (self.spent.get_mut(k), self.sides.get_mut(k), charted.get(k))
            else {
                return false;
            };
            *kept.entry(box_key(bx)).or_insert_with(|| {
                balls.iter().any(|&(at, r)| corner::within(s, bx, at, r))
                    || side.side_of(bx) == Some(UvSide::Outside)
            })
        };
        if !refused_at_once && (spent(0, ea) || spent(1, eb)) {
            return Ok(true);
        }
        // Two surfaces that run on into each other at the one vertex their faces share
        // (module doc, "Surfaces that run on past a shared vertex", row PF8567).
        // perf: PF8567: up to `parted::PAIRS` pairs of cells an ask, only on such a pair; an
        // ask they do not part is asked as before.
        if self.runs_on {
            match parted::parted(
                [a, b],
                [ea, eb],
                &self.held,
                reach,
                parted::PAIRS,
                budget,
                stop,
            ) {
                Ok(true) => return Ok(true),
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        if !bands.is_empty() {
            match apart_along_axis([sa, sb], [ea, eb], reach, &mut self.ranges, budget, stop) {
                Ok(true) => return Ok(true),
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
            // perf: the net's clipped hulls once more for each ask left between a net and
            // a cone (row PF1992)
            match apart_across_meridian([sa, sb], [ea, eb], reach, budget, stop) {
                Ok(true) => return Ok(true),
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        // Two pieces of nets with a plane between them (module doc, "Asks apart").
        // perf: PF7284: each piece's patches once a pair of faces, and up to 64 pairs of them an ask;
        // it takes the place of the intersector's ask where it proves the pair.
        if !refused_at_once {
            match self.pieces.apart([sa, sb], [ea, eb], reach, budget, stop) {
                Ok(true) => return Ok(true),
                Ok(false) => {}
                Err(h) => return meeting.halt(h, out),
            }
        }
        Ok(false)
    }
}
