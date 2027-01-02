// Written for solidcorex. Apache-2.0.
//! scx as the kernel of `scx-gears`: [`Scx`] implements [`scx_gears::Kernel`] over scx's
//! bodies and operations (ruling D49, 12-17; research 107 §9.6 step 2).
//!
//! `scx-gears` holds every gear feature's plan and composition and reaches a kernel only
//! through its own trait. This crate is where that trait meets scx: an extrusion is
//! [`scx_make::extrude`], a Boolean [`scx_boolean::boolean`], a face offset
//! [`scx_offset::offset_faces`] (faces' neighbours carried on, [`Join::Extend`]), the readings
//! of a round face [`scx_bodyq`]'s, and the contract at a feature's exit [`scx_check`]'s with
//! [`Contacts::Refused`]. A gear feature on scx is the feature with this kernel named:
//!
//! ```ignore
//! let made = scx_gears::gear::<Scx>(&gear, cx)?;
//! ```

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoSkips, OwedMark, Report};
use scx_brep::{Brep, Changes, FaceId};
use scx_check::{Contacts, ContractError, Featured};
use scx_gears::{Combine, Kernel, KernelError};
use scx_make::{MakeError, Span, Turn, extrude, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_offset::{Join, OffsetError, PastEnd, offset_faces_with};
use scx_planar::{PlanarError, Region};
use scx_surface::Surface;

/// scx, as the kernel a gear feature runs on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Scx;

/// The steps of a feature on one part, one after another, as one edit of the part.
#[derive(Debug)]
pub struct Edit {
    body: Brep,
    changes: Option<Changes>,
    /// Every step's report, composed (row `PF3482`: what a step says reaches the result).
    report: Report<NoItems>,
    /// Where the edit's notes begin: those of readings taken after it began are the result's
    /// too (row PF3476).
    mark: OwedMark,
}

impl Edit {
    fn push<C: NoSkips>(&mut self, done: Done<C>) {
        self.report.extend(done.report.kind());
        self.changes = Some(match self.changes.take() {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, |o| o),
        });
        self.body = done.body;
    }
}

fn op(c: Combine) -> BooleanOp {
    match c {
        Combine::Union => BooleanOp::Union,
        Combine::Subtract => BooleanOp::Subtract,
        Combine::Intersect => BooleanOp::Intersect,
    }
}

impl Kernel for Scx {
    type Cx<'a> = Cx<'a>;
    type Body = Brep;
    type Face = FaceId;
    type Done = Done<NoItems>;
    type Edit = Edit;
    type Featured = Featured<NoItems>;
    type MakeError = MakeError;
    type BooleanError = BooleanError;
    type OffsetError = OffsetError;
    type ContractError = ContractError;

    fn resolution(cx: &Cx<'_>) -> Resolution {
        cx.doc.resolution()
    }

    fn budget(cx: &Cx<'_>) -> Budget {
        *cx.budget()
    }

    fn stop<'s>(cx: &'s Cx<'_>) -> &'s Stop {
        cx.stop
    }

    fn classify(e: KernelError<'_, Self>) -> (ErrorKind, &'static str) {
        match e {
            KernelError::Make(e) => (e.kind(), e.name()),
            KernelError::Boolean(e) => (e.kind(), e.name()),
            KernelError::Offset(e) => (e.kind(), e.name()),
            KernelError::Contract(e) => (e.kind(), e.name()),
        }
    }

    fn region_error(e: PlanarError) -> MakeError {
        MakeError::from(e)
    }

    fn extrude(
        region: &Region,
        frame: &Frame,
        [from, to]: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Result<Brep, MakeError> {
        extrude(
            region,
            frame,
            Span::new(Length::from_mm(from), Length::from_mm(to)),
            cx,
        )
        .map(|m| m.body)
    }

    fn revolve(region: &Region, frame: &Frame, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
        revolve(region, frame, Turn::Full, cx).map(|m| m.body)
    }

    fn boolean(
        a: &Brep,
        b: &Brep,
        c: Combine,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, BooleanError> {
        boolean(a, b, op(c), cx)
    }

    fn done_body(done: &Done<NoItems>) -> &Brep {
        &done.body
    }

    fn edit(body: &Brep, cx: &mut Cx<'_>) -> Edit {
        Edit {
            body: body.clone(),
            changes: None,
            report: Report::empty(0),
            mark: cx.scratch.owed_mark(),
        }
    }

    fn edit_body(edit: &Edit) -> &Brep {
        &edit.body
    }

    fn edit_boolean(
        edit: &mut Edit,
        tool: &Brep,
        c: Combine,
        cx: &mut Cx<'_>,
    ) -> Result<bool, BooleanError> {
        let done = boolean(&edit.body, tool, op(c), cx)?;
        let unchanged = done.changes.is_empty();
        edit.push(done);
        Ok(unchanged)
    }

    fn edit_offset(
        edit: &mut Edit,
        faces: &[FaceId],
        by: f64,
        cx: &mut Cx<'_>,
    ) -> Result<(), OffsetError> {
        let asks: Vec<_> = faces.iter().map(|f| (*f, Length::from_mm(by))).collect();
        // A step of the gear's own, no move that a user asked for.
        let done = offset_faces_with(&edit.body, &asks, Join::Extend, PastEnd::AsBefore, cx)?;
        edit.push(done);
        Ok(())
    }

    fn rejoin(
        edit: &mut Edit,
        input: &Brep,
        tool: &Brep,
        part: Edit,
        cx: &mut Cx<'_>,
    ) -> Result<(), BooleanError> {
        let rest = boolean(input, tool, BooleanOp::Subtract, cx)?;
        let joined = boolean(&rest.body, &part.body, BooleanOp::Union, cx)?;
        // The step, as one edit of the input: what is past, then joined; the stretch's own
        // history is that of the tool's operand.
        let changes = rest.changes.then(joined.changes, &joined.body, |o| o);
        let report = part.report.then(rest.report).then(joined.report);
        edit.push(Done::<NoItems>::new(joined.body, changes, report));
        Ok(())
    }

    fn prove_made(
        body: Brep,
        work: u64,
        cx: &mut Cx<'_>,
    ) -> Result<Featured<NoItems>, ContractError> {
        let changes = Changes::made(&body);
        let done = Done::new(body, changes, Report::empty(work));
        Featured::prove(done, cx, Contacts::Refused)
    }

    fn prove_edit(
        edit: Edit,
        base: &Brep,
        cx: &mut Cx<'_>,
    ) -> Result<Featured<NoItems>, ContractError> {
        let changes = edit.changes.unwrap_or_else(|| Changes::made(&edit.body));
        let mut done = Done::new(edit.body, changes, edit.report);
        done.settle(cx.scratch, edit.mark);
        Featured::prove_since(base, done, cx, Contacts::Refused)
    }

    fn box_in(body: &Brep, map: &Affine, cx: &mut Cx<'_>) -> Option<Extent3d> {
        let mut draft = body.edit();
        draft.transform(map, cx.doc).ok()?;
        let (moved, _) = draft.finish(cx.doc).ok()?;
        scx_bodyq::tight_body_box(&moved, cx).ok()
    }

    fn tight_box(body: &Brep, cx: &mut Cx<'_>) -> Option<Extent3d> {
        scx_bodyq::tight_body_box(body, cx).ok()
    }

    fn is_empty(body: &Brep) -> bool {
        body.faces().len() == 0
    }

    fn plane_frames(body: &Brep) -> Vec<Frame> {
        body.faces()
            .filter_map(|f| match f.surface() {
                Surface::Plane(p) => Some(*p.frame()),
                _ => None,
            })
            .collect()
    }

    fn band_faces(
        body: &Brep,
        seat: &scx_bodyq::SeatFrame,
        radius: f64,
        near: &scx_bodyq::Near,
    ) -> Vec<FaceId> {
        scx_bodyq::band_faces(body, seat, radius, near).unwrap_or_default()
    }

    fn whole_band(
        body: &Brep,
        seat: &scx_bodyq::SeatFrame,
        radius: f64,
        near: &scx_bodyq::Near,
    ) -> bool {
        matches!(
            scx_bodyq::whole_band(body, seat, radius, near),
            Ok(scx_bodyq::Band::Whole)
        )
    }
}
