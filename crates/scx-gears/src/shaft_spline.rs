// Written for solidcorex. Apache-2.0.
//! [`shaft_spline`] and [`spline_body`]: a splined shaft or hub, cut into a part that is there
//! or made new, over `scx-teeth`'s plan (research 86 §3.6, task `FE4`; the pin's
//! `O/shaft_spline.rs` cut and body).
//!
//! The plan ([`scx_teeth::shaft_spline::plan`]) holds the exact outlines of the shaft and its
//! hub. A cut is one tool and one subtraction, then the contract: on a shaft the tool is a ring
//! out to just past the shaft's surface with the shaft's outline as its hole (what it removes
//! is the tooth spaces); in a bore it is the hub's opening as a plug. A body is the outline
//! extruded (the hub with its outside circle).
//!
//! What is done is [`Fit`]: the plan's size is the shaft's own where the caller left it out,
//! and the feature says so, never silently. Not built here, each refused with a named
//! [`Unbuilt`]: a master spline, a cutter that ends the spaces, the spline's own chamfers, and
//! involute teeth cut into a part. Every kind's body extrudes exactly: lines and arcs as
//! planes and cylinders, the cubic spans of involute flanks as exact NURBS walls
//! (`scx_make::extrude`); the subtraction of an involute tool from a round part is not yet
//! certified where the flank walls meet the round face at the tips.

use scx_bodyq::End;
use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes};
use scx_check::Contacts;
use scx_make::{MakeError, Span, Turn, extrude, revolve};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_planar::{Region, Segment};
use scx_teeth::Outline;
use scx_teeth::ViewError;
use scx_teeth::seat::{RoundFace, SeatFrame};
use scx_teeth::section::{
    ChamferRefusal, ChamferSection, EndChamfer, chamfer_plane, chamfer_section, outline_loop,
};
use scx_teeth::shaft_spline::tool_margin;
use scx_teeth::shaft_spline::{
    ChamferSize, PlanError, SplineForm, SplineMake, SplineMaster, SplineNumbers, SplinePlan,
    asked_major_radius, fit_to_shaft_within, plan, same_size,
};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit, exit_since};
use crate::params::Feature;
use crate::round_end::{Reading, circle};
use crate::spline_record::Spline;
use crate::toothed::{Fill, SolidError, solid};

/// A round face of the part and where the teeth start on it.
#[derive(Debug, Clone, Copy)]
pub struct Seat {
    /// The shaft's cylinder or the bore's.
    pub face: RoundFace,
    /// The plane at the free end and the side the face runs on to.
    pub frame: SeatFrame,
}

/// Where a spline is cut.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum Place {
    /// The tooth spaces cut into a shaft, from the seat's free end for the spline's length.
    Shaft(Seat),
    /// The hub's opening cut into a bore.
    Bore(Seat),
}

/// What the plan did with the size the caller gave.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Fit {
    /// The numbers were used as given.
    Exact,
    /// The numbers left out the size, or gave the shaft's own to a few places: the shaft's
    /// radius was used. Radii of the spline's tips, in mm.
    Adjusted {
        /// The radius the numbers asked for; `None` where they left the size out.
        asked: Option<f64>,
        /// The radius used: the shaft's own.
        used: f64,
    },
}

/// What a spline feature does not build yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Unbuilt {
    /// Involute teeth cut into a part ([`shaft_spline`]): the subtraction does not yet
    /// certify the flanks' exact NURBS walls where they meet the part's round face at the
    /// tips. [`spline_body`] builds involute bodies.
    InvoluteWalls,
    /// A master spline.
    Master,
    /// A cutter diameter that ends the tooth spaces.
    Cutter,
}

/// Why a spline feature gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SplineCause {
    /// The numbers make no plan; [`PlanError::change`] names the number.
    Plan(PlanError),
    /// An outline did not become a profile.
    Outline(ViewError),
    /// Not built yet: see [`Unbuilt`]. [`ErrorKind::Unsupported`].
    Unbuilt(Unbuilt),
    /// The teeth run past the round face's length. [`ErrorKind::Refused`].
    TooLong {
        /// The face's length.
        room: f64,
    },
    /// The shaft's round face was not moved out to the spline's major diameter, with the
    /// offset's own cause.
    Resize(OffsetError),
    /// No face of the part lies on the picked round face's cylinder over its stretch, or
    /// the part's size about it could not be read. [`ErrorKind::Refused`].
    NoBand,
    /// One of the spline's own chamfers has no tool's section (it would reach the axis, or
    /// leaves no corner). [`ErrorKind::Refused`].
    Chamfer(ChamferRefusal),
    /// The bore is wider than the tips of the hub's teeth. [`ErrorKind::Refused`].
    BoreTooWide {
        /// The bore's radius.
        bore: f64,
        /// The radius of the tips of the hub's teeth.
        tips: f64,
    },
    /// The numbers make a part the place does not cut (a hub's numbers for a shaft's seat is
    /// fine; a `make` that names no shaft or no hub for a body is not).
    /// [`ErrorKind::Refused`].
    NoPart,
    /// The seat's frame has no usable axes. [`ErrorKind::Refused`].
    Frame,
    /// The tool was not made, with the constructor's own cause.
    Make(MakeError),
    /// The Boolean subtraction failed, with its own cause.
    Boolean(BooleanError),
    /// The tool does not meet the body: the cut would remove nothing. [`ErrorKind::Refused`].
    Misses,
}

impl Caused for SplineCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Plan(e) => e.kind(),
            Self::Outline(e) => e.kind(),
            Self::Unbuilt(_) => ErrorKind::Unsupported,
            Self::TooLong { .. }
            | Self::NoBand
            | Self::Chamfer(_)
            | Self::BoreTooWide { .. }
            | Self::NoPart
            | Self::Frame
            | Self::Misses => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Resize(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Plan(_) => "plan",
            Self::Outline(_) => "outline",
            Self::Unbuilt(Unbuilt::InvoluteWalls) => "involute_walls",
            Self::Unbuilt(Unbuilt::Master) => "master",
            Self::Unbuilt(Unbuilt::Cutter) => "cutter",
            Self::TooLong { .. } => "too_long",
            Self::Resize(_) => "resize",
            Self::NoBand => "no_band",
            Self::Chamfer(_) => "chamfer",
            Self::BoreTooWide { .. } => "bore_too_wide",
            Self::NoPart => "no_part",
            Self::Frame => "frame",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
        }
    }
}

type Error = FeatureError<SplineCause>;

fn fail(stage: Stage, cause: SplineCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::ShaftSpline, stage),
        cause,
    }
}

/// What the feature builds, refused before any work.
fn check_built(n: &SplineNumbers) -> Result<(), Error> {
    let un = |u| Err(fail(Stage::Params, SplineCause::Unbuilt(u)));
    if n.master != SplineMaster::None {
        return un(Unbuilt::Master);
    }
    if n.cutter_diameter.is_some() {
        return un(Unbuilt::Cutter);
    }
    Ok(())
}

fn planned(n: &SplineNumbers, cx: &Cx<'_>) -> Result<SplinePlan, Error> {
    let mut budget = cx.budget();
    plan(n, &mut budget, cx.stop).map_err(|e| fail(Stage::Params, SplineCause::Plan(e)))
}

/// The outline's closed loop as segments, counter-clockwise.
fn loop_of(outline: &Outline, cx: &Cx<'_>) -> Result<Vec<Segment>, Error> {
    let mut budget = cx.budget();
    let within = cx.doc.resolution().approx().mm();
    outline_loop(outline, 0.0, within, &mut budget, cx.stop)
        .map(|l| l.segments)
        .map_err(|e| fail(Stage::Make, SplineCause::Outline(e)))
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, cx: &Cx<'_>) -> Result<Region, Error> {
    Region::new(outer, holes, cx.doc.resolution())
        .map_err(|e| fail(Stage::Make, SplineCause::Make(MakeError::from(e))))
}

fn tool(
    region: &Region,
    plane: &Frame,
    [from, to]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, Error> {
    extrude(
        region,
        plane,
        Span::new(Length::from_mm(from), Length::from_mm(to)),
        cx,
    )
    .map(|m| m.body)
    .map_err(|e| fail(Stage::Make, SplineCause::Make(e)))
}

/// The steps of a cut, one after another, as one edit of the part.
struct Steps {
    body: Brep,
    changes: Option<Changes>,
    work: u64,
}

impl Steps {
    fn new(body: &Brep) -> Self {
        Self {
            body: body.clone(),
            changes: None,
            work: 0,
        }
    }

    fn push<C>(&mut self, done: Done<C>) {
        self.work += done.report.work;
        self.changes = Some(match self.changes.take() {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, |o| o),
        });
        self.body = done.body;
    }

    /// The part `op` the tool. A tool that changes nothing is
    /// [`SplineCause::Misses`] where `must` says the step must change the part.
    fn boolean(
        &mut self,
        tool: &Brep,
        op: BooleanOp,
        must: bool,
        cx: &mut Cx<'_>,
    ) -> Result<(), Error> {
        let done = boolean(&self.body, tool, op, cx)
            .map_err(|e| fail(Stage::Boolean, SplineCause::Boolean(e)))?;
        if must && done.changes.is_empty() {
            return Err(fail(Stage::Boolean, SplineCause::Misses));
        }
        self.push(done);
        Ok(())
    }

    /// The contract on the whole edit of `base`.
    fn exit(self, base: &Brep, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, Error> {
        let changes = self.changes.unwrap_or_else(|| Changes::made(&self.body));
        let done = Done::new(self.body, changes, Report::empty(self.work));
        exit_since(Feature::ShaftSpline, base, done, cx, Contacts::Refused)
    }
}

/// A round region about the axis: the circle `outer`, with the circle `inner` as its hole.
fn ring_region(outer: f64, inner: Option<f64>, cx: &Cx<'_>) -> Result<Region, Error> {
    region(
        vec![circle(outer)],
        inner.map_or_else(Vec::new, |r| vec![vec![circle(r)]]),
        cx,
    )
}

/// A seat seen from its far end; the seat itself where it has none (a seat of no finite
/// length, refused before this by the plan's own length).
fn far_seat(seat: &SeatFrame) -> SeatFrame {
    scx_bodyq::far_end(seat).unwrap_or(*seat)
}

/// Heights along the seat plane's normal of the stretch `from..to` measured into the face.
fn span_of(seat: &SeatFrame, from: f64, to: f64) -> [f64; 2] {
    if seat.inward.sign() > 0.0 {
        [from, to]
    } else {
        [-to, -from]
    }
}

/// The tool of a chamfer at the end of `seat`: its section turned once about the axis from
/// the angle `seam` (in a tooth space, so no tooth's chamfer is in two faces).
fn chamfer_tool(
    seat: &SeatFrame,
    section: &ChamferSection,
    seam: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, Error> {
    let sense = if seat.inward.sign() > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let plane = chamfer_plane(&seat.plane, sense, seam)
        .map_err(|_| fail(Stage::Params, SplineCause::Frame))?;
    let pts = &section.points;
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let r = region(segs, Vec::new(), cx)?;
    revolve(&r, &plane, Turn::Full, cx)
        .map(|m| m.body)
        .map_err(|e| fail(Stage::Make, SplineCause::Make(e)))
}

/// The spline's own chamfer of `size` on the end `e` of a round face that is now `radius`,
/// where one can be cut: at an end the body ends at, or at a step. None at a shoulder, and
/// at an end that runs on with no corner (the pin's `own_chamfer`).
fn own_chamfer(e: &End, radius: f64, size: ChamferSize, outside: bool) -> Option<EndChamfer> {
    if !e.open {
        return None;
    }
    let (radial, axial) = (size.radial, size.axial);
    if e.free || e.end > 0.0 {
        return Some(EndChamfer {
            radius,
            radial,
            axial,
            past: e.end,
            flush: None,
        });
    }
    if !e.step {
        return None;
    }
    if outside {
        // A neck as large as the shaft leaves no corner.
        (e.neck < radius - same_size(radius)).then_some(EndChamfer {
            radius,
            radial,
            axial,
            past: 0.0,
            flush: Some(e.neck),
        })
    } else {
        Some(EndChamfer {
            radius,
            radial,
            axial,
            past: 0.0,
            flush: Some(f64::INFINITY),
        })
    }
}

/// The ends of a seat as the part has them before the feature: the free end and the far end.
struct Ends {
    near: End,
    far: End,
    far_seat: SeatFrame,
}

/// The two ends of the seat, read off the part; the far end only where `want_far`, else
/// shut. An end that cannot be read is shut.
// perf: each end costs an extent read and a few probe Booleans (ring against the part), the
// pin's own reading; +0.1-0.2% instructions on a plain cut, +5.5% on a two-ended shaft.
fn read_ends(
    body: &Brep,
    seat: &SeatFrame,
    radius: f64,
    bore: bool,
    reach: f64,
    want_far: bool,
    cx: &mut Cx<'_>,
) -> Ends {
    let far_seat = far_seat(seat);
    let near = Reading::new(body, seat, cx).map_or_else(
        || End::shut(radius),
        |r| r.past_end(radius, bore, reach, cx),
    );
    let far = if want_far {
        Reading::new(body, &far_seat, cx).map_or_else(
            || End::shut(radius),
            |r| r.past_end(radius, bore, reach, cx),
        )
    } else {
        End::shut(radius)
    };
    Ends {
        near,
        far,
        far_seat,
    }
}

/// `body` with the spline cut, then the contract. Returns what the numbers came to as
/// [`Fit`].
///
/// On a shaft whose radius is not the spline's major radius, the shaft follows the spline
/// first (the pin's `cut_shaft`): turned down by a ring over the whole round face, or built
/// up by moving the face out ([`scx_offset::offset_faces`]) so what opens in it stays open;
/// where a larger part (a collar) stands next to an end, the face is grown on its own
/// stretch of the part, then joined on again. A plain chamfer the shaft had on an end keeps
/// its size. Then the spline's own end chamfer, then the spaces: one ring tool from just
/// past the free end (from the face itself where something stands past it) for the length,
/// out through an open far end where the teeth run the whole face. In a bore the hub's
/// opening is cut as a plug the same way, with its entry chamfer.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`SplineCause`]: the plan's refusal, a feature not built
/// ([`Unbuilt`]), a length past the face, a bore wider than the hub's tips at
/// [`Stage::Params`]; a tool's at [`Stage::Make`] (the shaft's face not moved:
/// [`SplineCause::Resize`]); a subtraction's at [`Stage::Boolean`], where a cut that removes
/// nothing is [`SplineCause::Misses`]. [`FeatureError::Contract`] when the result fails the
/// contract.
pub fn shaft_spline(
    body: &Brep,
    spline: &Spline,
    place: Place,
    cx: &mut Cx<'_>,
) -> Result<(Featured<NoItems>, Fit), Error> {
    let numbers = spline.numbers;
    if matches!(numbers.form, SplineForm::Involute(_)) {
        return Err(fail(
            Stage::Params,
            SplineCause::Unbuilt(Unbuilt::InvoluteWalls),
        ));
    }
    check_built(&numbers)?;
    match place {
        Place::Shaft(seat) => {
            let radius = seat.face.radius();
            let fitted = fit_to_shaft_within(&numbers, radius);
            let fit = if fitted == numbers {
                Fit::Exact
            } else {
                Fit::Adjusted {
                    asked: asked_major_radius(&numbers),
                    used: radius,
                }
            };
            let p = planned(&fitted, cx)?;
            let f = cut_shaft(body, &fitted, &p, &seat, cx)?;
            Ok((f, fit))
        }
        Place::Bore(seat) => {
            let p = planned(&numbers, cx)?;
            let f = cut_bore(body, &numbers, &p, &seat, cx)?;
            Ok((f, Fit::Exact))
        }
    }
}

fn check_room(seat: &Seat, length: f64) -> Result<(), Error> {
    let room = seat.frame.room;
    if length > room + same_size(seat.face.radius()) {
        return Err(fail(Stage::Params, SplineCause::TooLong { room }));
    }
    Ok(())
}

/// The spline cut into a shaft (the pin's `cut_shaft`, without a cutter: refused before).
fn cut_shaft(
    body: &Brep,
    n: &SplineNumbers,
    p: &SplinePlan,
    seat: &Seat,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, Error> {
    let (root, top) = (
        p.made.shaft_minor_diameter / 2.0,
        p.made.shaft_major_diameter / 2.0,
    );
    let length = n.length;
    check_room(seat, length)?;
    let old = seat.face.radius();
    let tol = same_size(old);
    let depth = (top - root).max(0.0);
    let margin = tool_margin(depth);
    let resized = (top - old).abs() > tol;
    let teeth_end = length >= seat.frame.room - tol;
    let ends = read_ends(
        body,
        &seat.frame,
        old,
        false,
        root,
        resized || teeth_end,
        cx,
    );
    let (near, far) = (ends.near, ends.far);
    let fs = ends.far_seat;
    let mut steps = Steps::new(body);
    if resized && top > old {
        // The round face moves out to the major diameter, every face next to it carried on
        // on its own surface: what opens in it stays open. A larger part standing next to an
        // end (a collar) is passed by growing the face on its own stretch.
        let reach = top - old + margin;
        let passes = [(&near, &seat.frame), (&far, &fs)]
            .into_iter()
            .any(|(e, at)| {
                !e.open
                    && Reading::new(body, at, cx)
                        .and_then(|r| r.stands_over(old, old, [-reach, 0.0], cx))
                        .is_some_and(|r| r > old + tol && r < top + tol)
            });
        if passes {
            grow_stretch(
                &mut steps,
                seat,
                top - old,
                [near.run_past(margin), far.run_past(margin)],
                cx,
            )?;
        } else {
            let base = steps.body.clone();
            move_face(&mut steps, &base, &seat.frame, old, top - old, cx)?;
        }
        for (e, at) in [(&near, &seat.frame), (&far, &fs)] {
            // A plain chamfer on an end went with the moved face along its own cone: the end
            // is built up square again, and the chamfer cut again below at its own size.
            if !(e.end > 0.0 && e.cone && old > e.rim) {
                continue;
            }
            let carried = e.carried(old, top);
            let inner = e.rim - margin;
            let r = ring_region(top, (inner > 0.0).then_some(inner), cx)?;
            let t = tool(&r, &at.plane, span_of(at, -e.end, carried), cx)?;
            steps.boolean(&t, BooleanOp::Union, false, cx)?;
        }
    } else if resized {
        // Turned down: a plain ring over the whole face, on past an end the body ends at
        // and through what the shaft has on its end; at a shoulder or a neck it stops.
        let r = ring_region(old + depth + margin, Some(top), cx)?;
        let s = span_of(
            &seat.frame,
            -near.run_past(margin),
            seat.frame.room + far.run_past(margin),
        );
        let t = tool(&r, &seat.frame.plane, s, cx)?;
        steps.boolean(&t, BooleanOp::Subtract, false, cx)?;
    }
    let seam = p.shaft_seam;
    if resized {
        // A plain chamfer the shaft had on an end keeps its size on the resized shaft.
        for (e, at) in [(&near, &seat.frame), (&far, &fs)] {
            if !(e.end > 0.0 && e.cone) {
                continue;
            }
            let c = EndChamfer {
                radius: top,
                radial: old - e.rim,
                axial: e.end,
                past: e.end,
                flush: None,
            };
            let Ok(section) = chamfer_section(&c, margin, true) else {
                continue;
            };
            let t = chamfer_tool(at, &section, seam, cx)?;
            steps.boolean(&t, BooleanOp::Subtract, false, cx)?;
        }
    }
    // The spline's own chamfer on the ends of the teeth, cut on the round shaft before the
    // spaces: on the free end, and the far end where the teeth run the whole face.
    if let Some(size) = p.end_chamfer {
        for (e, at, at_far) in [(&near, &seat.frame, false), (&far, &fs, true)] {
            if at_far && !teeth_end {
                continue;
            }
            let Some(c) = own_chamfer(e, top, size, true) else {
                continue;
            };
            let section = chamfer_section(&c, margin, true)
                .map_err(|r| fail(Stage::Params, SplineCause::Chamfer(r)))?;
            let t = chamfer_tool(at, &section, seam, cx)?;
            steps.boolean(&t, BooleanOp::Subtract, false, cx)?;
        }
    }
    // The spaces: from past the free end (from the face at a shoulder) for the length, out
    // through an open far end where the teeth run the whole face.
    let before = if near.open {
        -(near.run_out() + margin)
    } else {
        0.0
    };
    let stop = if teeth_end && far.out {
        seat.frame.room + far.run_out() + margin
    } else {
        length
    };
    let segs = loop_of(&p.shaft, cx)?;
    let r = region(vec![circle(top.max(old) + depth + margin)], vec![segs], cx)?;
    let t = tool(
        &r,
        &seat.frame.plane,
        span_of(&seat.frame, before, stop),
        cx,
    )?;
    steps.boolean(&t, BooleanOp::Subtract, true, cx)?;
    steps.exit(body, cx)
}

/// Moves the faces of the round face of `radius` on `seat` out by `by` on the current part
/// (the pin's `move_round_face`, the kernel's face offset): every face next to it carried on
/// or cut back on its own surface. `read` is the part the faces are found on.
fn move_face(
    steps: &mut Steps,
    read: &Brep,
    seat: &SeatFrame,
    radius: f64,
    by: f64,
    cx: &mut Cx<'_>,
) -> Result<(), Error> {
    let faces = Reading::new(read, seat, cx).map_or_else(Vec::new, |r| r.band_faces(radius));
    if faces.is_empty() {
        return Err(fail(Stage::Make, SplineCause::NoBand));
    }
    let asks: Vec<_> = faces.iter().map(|f| (*f, Length::from_mm(by))).collect();
    let done = offset_faces(&steps.body, &asks, Join::Extend, cx)
        .map_err(|e| fail(Stage::Make, SplineCause::Resize(e)))?;
    steps.push(done);
    Ok(())
}

/// Grows a shaft's round face by `by` on its own stretch of the part (the pin's
/// `grow_stretch`): the stretch is taken out with a round block reaching `before` past the
/// free end and `after` past the far end, its face moved, and joined on to what lies past.
fn grow_stretch(
    steps: &mut Steps,
    seat: &Seat,
    by: f64,
    [before, after]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<(), Error> {
    let radius = seat.face.radius();
    let input = steps.body.clone();
    let extent = Reading::new(&input, &seat.frame, cx)
        .map(|r| *r.extent())
        .ok_or_else(|| fail(Stage::Params, SplineCause::NoBand))?;
    let block = scx_bodyq::grow_block(&seat.frame, radius, &extent, by, before, after)
        .map_err(|_| fail(Stage::Params, SplineCause::NoBand))?;
    let slab = ring_region(block.radius, None, cx)?;
    let t = tool(&slab, &block.plane, [block.from, block.to], cx)?;
    // The stretch alone, its face moved.
    let mut part = Steps::new(&input);
    part.boolean(&t, BooleanOp::Intersect, true, cx)?;
    let stretch = part.body.clone();
    move_face(&mut part, &stretch, &seat.frame, radius, by, cx)?;
    // What lies past the stretch, joined on again.
    let rest = boolean(&input, &t, BooleanOp::Subtract, cx)
        .map_err(|e| fail(Stage::Boolean, SplineCause::Boolean(e)))?;
    let work = part.work + rest.report.work;
    let joined = boolean(&rest.body, &part.body, BooleanOp::Union, cx)
        .map_err(|e| fail(Stage::Boolean, SplineCause::Boolean(e)))?;
    // The step, as one edit of the input: what is past, then joined; the stretch's own
    // history is that of the tool's operand.
    let changes = rest.changes.then(joined.changes, &joined.body, |o| o);
    steps.push(Done::<NoItems>::new(
        joined.body,
        changes,
        Report::empty(work + joined.report.work),
    ));
    Ok(())
}

/// The hub's opening cut into a bore (the pin's `cut_bore`, for a bore no wider than the
/// tips of the hub's teeth).
fn cut_bore(
    body: &Brep,
    n: &SplineNumbers,
    p: &SplinePlan,
    seat: &Seat,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, Error> {
    let (minor, major) = (
        p.made.hub_minor_diameter / 2.0,
        p.made.hub_major_diameter / 2.0,
    );
    let length = n.length;
    check_room(seat, length)?;
    let radius = seat.face.radius();
    let tol = same_size(radius);
    if radius > minor + same_size(minor) {
        return Err(fail(
            Stage::Params,
            SplineCause::BoreTooWide {
                bore: radius,
                tips: minor,
            },
        ));
    }
    let margin = tool_margin(major - minor);
    let teeth_end = length >= seat.frame.room - tol;
    let ends = read_ends(body, &seat.frame, radius, true, major, teeth_end, cx);
    let (near, far) = (ends.near, ends.far);
    let fs = ends.far_seat;
    let mut steps = Steps::new(body);
    let seam = p.hub_seam;
    if let Some(size) = p.entry_chamfer {
        for (e, at, at_far) in [(&near, &seat.frame, false), (&far, &fs, true)] {
            if at_far && !teeth_end {
                continue;
            }
            let Some(c) = own_chamfer(e, minor, size, false) else {
                continue;
            };
            // At a step into a counterbore, a chamfer wider than the ledge would cut in
            // under the wall.
            if c.flush.is_some() && !beside_clear(body, at, minor, minor + size.radial, cx) {
                continue;
            }
            let section = chamfer_section(&c, margin, false)
                .map_err(|r| fail(Stage::Params, SplineCause::Chamfer(r)))?;
            let t = chamfer_tool(at, &section, seam, cx)?;
            steps.boolean(&t, BooleanOp::Subtract, false, cx)?;
        }
    }
    // The plug: from past the free end (from the face at the bottom of a blind bore) for the
    // length, out through an open far end where the teeth run the whole bore.
    let before = if near.open {
        -(near.run_out() + margin)
    } else {
        0.0
    };
    let stop = if teeth_end && far.out {
        seat.frame.room + far.run_out() + margin
    } else {
        length
    };
    let segs = loop_of(&p.hub, cx)?;
    let r = region(segs, Vec::new(), cx)?;
    let t = tool(
        &r,
        &seat.frame.plane,
        span_of(&seat.frame, before, stop),
        cx,
    )?;
    steps.boolean(&t, BooleanOp::Subtract, true, cx)?;
    steps.exit(body, cx)
}

/// Whether the part leaves the stretch just past the seat's end empty within `within` of
/// the axis; false where it cannot be read (the pin's `beside_clear`).
fn beside_clear(body: &Brep, seat: &SeatFrame, radius: f64, within: f64, cx: &mut Cx<'_>) -> bool {
    let Some(r) = Reading::new(body, seat, cx) else {
        return false;
    };
    r.beside_clear(radius, within, cx)
}

/// The new parts a spline makes.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct SplineBody {
    /// The splined shaft, where the numbers make one.
    pub shaft: Option<Featured<NoItems>>,
    /// The hub, where the numbers make one.
    pub hub: Option<Featured<NoItems>>,
}

/// The new shaft and/or hub the numbers make, from `z = 0` to the length along `z`, at the
/// origin: the shaft's outline extruded, the hub's outside circle extruded with the opening
/// as its hole.
///
/// # Errors
///
/// As [`shaft_spline`]; [`SplineCause::NoPart`] for `make` naming a hub whose diameter the
/// plan does not give back.
pub fn spline_body(spline: &Spline, cx: &mut Cx<'_>) -> Result<SplineBody, Error> {
    let n = spline.numbers;
    check_built(&n)?;
    let p = planned(&n, cx)?;
    let plane = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or_else(|| fail(Stage::Params, SplineCause::Frame))?;
    let within = cx.doc.resolution().approx().mm();
    // The one toothed-solid builder (`toothed::solid`), shared with `gear`.
    let part =
        |outline: &Outline, fill: Fill, cx: &mut Cx<'_>| -> Result<Featured<NoItems>, Error> {
            let (body, _, _, work) =
                solid(outline, fill, &plane, [n.length, within], cx).map_err(|e| match e {
                    SolidError::View(e) => fail(Stage::Make, SplineCause::Outline(e)),
                    SolidError::Make(e) => fail(Stage::Make, SplineCause::Make(e)),
                })?;
            let changes = Changes::made(&body);
            exit(
                Feature::ShaftSpline,
                Done::new(body, changes, Report::empty(work)),
                cx,
                Contacts::Refused,
            )
        };
    let shaft = if matches!(n.make, SplineMake::Shaft | SplineMake::Both { .. }) {
        Some(part(&p.shaft, Fill::Within { bore: None }, cx)?)
    } else {
        None
    };
    let hub = match n.make.hub_diameter() {
        Some(od) => Some(part(&p.hub, Fill::Around { outer: od / 2.0 }, cx)?),
        None => None,
    };
    if shaft.is_none() && hub.is_none() {
        return Err(fail(Stage::Params, SplineCause::NoPart));
    }
    Ok(SplineBody { shaft, hub })
}
