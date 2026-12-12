// Written for solidcorex. Apache-2.0.
//! What a part has past the ends of a picked round face, and the faces that make it: the
//! readings of `scx_bodyq::round_face` asked of the exact body, their probes answered here
//! by the Boolean (the pin's `feature-shaft-spline/src/ops/round_face.rs`).
//!
//! A probe is a plain ring or disc about the seat's axis over a stretch along it: it is
//! extruded, intersected with the part (a copy: the part is only read), and what it met is
//! handed back as its exact box in the seat's frame. A probe whose tool or intersection
//! cannot be made is [`Met::Unread`]; an end read through it is then shut, as the pin's is:
//! the cuts stop at it.

use scx_bodyq::{End, Extent, Met, Near, Probe, SeatFrame};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// A part read about a seat: the seat, the part's extent in its frame, and the coincidence.
pub(crate) struct Reading<'b> {
    body: &'b Brep,
    seat: SeatFrame,
    into: Affine,
    extent: Extent,
    near: Near,
}

impl<'b> Reading<'b> {
    /// The part read about `seat`; none where its extent in the seat's frame cannot be read
    /// (every end is then shut, as the pin's unread body).
    pub(crate) fn new(body: &'b Brep, seat: &SeatFrame, cx: &mut Cx<'_>) -> Option<Self> {
        let into = scx_bodyq::into_seat(seat).ok()?;
        let extent = scx_bodyq::extent_in(body, seat, cx).ok()?;
        let near = Near::of(
            cx.doc.resolution(),
            Accuracy::ZERO,
            Accuracy::ZERO,
            Length::from_mm(seat.room),
        )
        .ok()?;
        Some(Self {
            body,
            seat: *seat,
            into,
            extent,
            near,
        })
    }

    /// What lies past the seat's free end of a round face of `radius` (a bore's when `bore`);
    /// `reach` is the radius the cuts reach. Shut where a probe is not read.
    pub(crate) fn past_end(&self, radius: f64, bore: bool, reach: f64, cx: &mut Cx<'_>) -> End {
        let mut probe = |p: &Probe| self.met(p, cx);
        scx_bodyq::past_end(
            &self.seat,
            radius,
            bore,
            reach,
            &self.extent,
            &self.near,
            &mut probe,
        )
        .map_or_else(|_| End::shut(radius), |e| self.exact_end(e))
    }

    /// The end with the body's own end where it lies on a plane face of the part square to
    /// the axis: the reading's `end` comes from a certified box, which encloses the end by
    /// the edges' tolerances (about a coincidence past it), and a tool that stops there
    /// would leave or add a sliver that thin. The plane's own height is exact; it is taken
    /// where it lies within two coincidences inside the reading (the pin reads exact bounds).
    fn exact_end(&self, mut e: End) -> End {
        if e.end <= 0.0 {
            return e;
        }
        let c = self.near.coincidence().mm();
        let k = self.seat.plane.z().as_vec();
        let o = self.seat.plane.origin();
        let sign = self.seat.inward.sign();
        let reach = self.extent.across.max(c);
        // The box is outer: the plane lies at or inside the reading, by the edges' tolerance
        // (at most a coincidence) and the box's own rounding (within another).
        let within = |slack: f64| slack >= -c && slack <= 2.0 * c;
        let exact = self.body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let square = n.cross(k).length() * reach <= c;
                let past = -(p.frame().origin() - o).dot(k) * sign;
                (square && within(e.end - past) && past > 0.0).then_some(past)
            }
            _ => None,
        });
        if let Some(end) = exact {
            if e.through == e.end {
                e.through = end;
            }
            e.end = end;
        }
        e
    }

    /// The largest radius the part reaches in the stretch `from..to` (from the free end into
    /// the face) outside `above`; none where it cannot be read.
    pub(crate) fn stands_over(
        &self,
        radius: f64,
        above: f64,
        [from, to]: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Option<f64> {
        let mut probe = |p: &Probe| self.met(p, cx);
        scx_bodyq::stands_over(
            &self.seat,
            radius,
            &self.extent,
            above,
            from,
            to,
            &self.near,
            &mut probe,
        )
        .ok()
    }

    /// Whether the part leaves the stretch just past the end empty within `within` of the
    /// axis; false where it cannot be read.
    pub(crate) fn beside_clear(&self, radius: f64, within: f64, cx: &mut Cx<'_>) -> bool {
        let mut probe = |p: &Probe| self.met(p, cx);
        scx_bodyq::beside_clear(&self.seat, radius, within, &self.near, &mut probe).unwrap_or(false)
    }

    /// The faces of the part on the round face of `radius` over the seat's stretch.
    pub(crate) fn band_faces(&self, radius: f64) -> Vec<FaceId> {
        scx_bodyq::band_faces(self.body, &self.seat, radius, &self.near).unwrap_or_default()
    }

    /// The part's extent in the seat's frame.
    pub(crate) const fn extent(&self) -> &Extent {
        &self.extent
    }

    /// The probe answered on the part.
    fn met(&self, p: &Probe, cx: &mut Cx<'_>) -> Met {
        let Some(ring) = ring(p, cx) else {
            return Met::Unread;
        };
        let Ok(common) = boolean(self.body, &ring, BooleanOp::Intersect, cx) else {
            return Met::Unread;
        };
        if common.body.faces().len() == 0 {
            return Met::Nothing;
        }
        let Ok(b) = scx_bodyq::tight_body_box(&common.body, cx) else {
            return Met::Unread;
        };
        match self.into.transformed_box(b) {
            Some(s) => Met::Piece {
                min: [s.x_min(), s.y_min(), s.z_min()],
                max: [s.x_max(), s.y_max(), s.z_max()],
            },
            None => Met::Unread,
        }
    }
}

/// A circle about the origin, counter-clockwise.
pub(crate) fn circle(radius: f64) -> Segment {
    Segment::circle(
        Point2::new(0.0, 0.0),
        radius,
        scx_num::frame::Sense::Forward,
    )
}

/// The probe's ring (a disc where it has no hole) extruded over its stretch.
fn ring(p: &Probe, cx: &mut Cx<'_>) -> Option<Brep> {
    let holes = p.inner.map_or_else(Vec::new, |r| vec![vec![circle(r)]]);
    let region = Region::new(vec![circle(p.outer)], holes, cx.doc.resolution()).ok()?;
    scx_make::extrude(
        &region,
        &p.plane,
        scx_make::Span::new(Length::from_mm(p.from), Length::from_mm(p.to)),
        cx,
    )
    .ok()
    .map(|m| m.body)
}
