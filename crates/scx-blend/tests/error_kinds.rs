// Written for solidcorex. Apache-2.0.
//! Row `PF3727`: each trace cause's kind, and the plan's and insert's name and row of one.
//!
//! The rule the row audited every cause against: [`ErrorKind::Refused`] where the input
//! cannot be built as asked (the answer stands, the caller changes the input),
//! [`ErrorKind::Unsupported`] only where scx lacks the route or the proof (the pin or another
//! kernel would build it). A plan or insert refused by a trace cause names the cause itself
//! (`trace_*`), not the plan's step, and the row that builds it where the cause has one.

use scx_blend::{InsertError, PlanError, SizeError, TraceError};
use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{RailError, StationError};

fn edge() -> EdgeId {
    EdgeId::from_raw(3)
}

fn face() -> FaceId {
    FaceId::from_raw(1)
}

/// Every trace cause but the wrapped ones (a blend definition's, a support's, a foot's),
/// with the kind row `PF3727` gives it.
fn causes() -> Vec<(TraceError, ErrorKind)> {
    let (e, f) = (edge(), face());
    let v = VertexId::from_raw(2);
    let at = Point3::new(0.0, 0.0, 30.0);
    vec![
        // the caller's ask
        (TraceError::EmptyChain, ErrorKind::Refused),
        (TraceError::NoEdge { edge: e }, ErrorKind::Refused),
        (TraceError::Repeated { edge: e }, ErrorKind::Refused),
        (TraceError::Gap { edge: e }, ErrorKind::Refused),
        (TraceError::SeveralEdges { edge: e }, ErrorKind::Refused),
        (TraceError::NotSmooth { vertex: v }, ErrorKind::Refused),
        (
            TraceError::Size {
                edge: e,
                cause: SizeError::NotPositive {
                    size: Length::from_mm(-1.0),
                },
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::ContinuesTangentially {
                edge: e,
                boundary: e,
                next: e,
            },
            ErrorKind::Refused,
        ),
        // the input's geometry: no blend of the asked size or kind there
        (TraceError::Collapsed { edge: e }, ErrorKind::Refused),
        (TraceError::NotTwoFaces { edge: e }, ErrorKind::Refused),
        (TraceError::Smooth { edge: e }, ErrorKind::Refused),
        (TraceError::Osculating { edge: e }, ErrorKind::Refused),
        (TraceError::KnifeEdge { edge: e }, ErrorKind::Refused),
        (
            TraceError::StartsOutside { edge: e, face: f },
            ErrorKind::Refused,
        ),
        (
            TraceError::TooTight {
                edge: e,
                face: f,
                offset: 3.0,
                fits: 2.0,
                below: None,
                sampled: None,
                bend: None,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::BallFolds {
                edge: e,
                radius: 3.0,
                fits: None,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::OffsetCollapses {
                edge: e,
                face: f,
                fits: 1.0,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::StandsStill { edge: e, face: f },
            ErrorKind::Refused,
        ),
        (
            TraceError::RollsPastEnd {
                edge: e,
                at,
                fits: None,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::RailBelowResolution {
                edge: e,
                chord: 1e-6,
                resolution: 2e-5,
                fits: 0.0,
                point_size: 1.0,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::RailPastAxis { edge: e, fits: 0.0 },
            ErrorKind::Refused,
        ),
        (
            TraceError::ChordCrosses {
                edge: e,
                face: Some(f),
                t: 0.5,
                fits: None,
            },
            ErrorKind::Refused,
        ),
        (
            TraceError::LeavesWedge {
                edge: e,
                t: [0.0, 1.0],
                turns: true,
            },
            ErrorKind::Refused,
        ),
        // scx's route or proof: the pin or another kernel builds it
        (
            TraceError::RoundFades { edge: e, at },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::LeavesWedge {
                edge: e,
                t: [0.0, 1.0],
                turns: false,
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::NoFoot { edge: e, face: f },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::RegionUnproved { face: f },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Station {
                edge: e,
                cause: StationError::Undecided {
                    t: 0.5,
                    residual: None,
                },
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Rail {
                edge: e,
                cause: RailError::NoBox { t: [0.0, 1.0] },
            },
            ErrorKind::Unsupported,
        ),
        (TraceError::Procedural { face: f }, ErrorKind::Unsupported),
        (
            TraceError::NoCrossing { edge: e, face: f },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Grazing {
                edge: e,
                boundary: e,
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Undecided {
                edge: e,
                boundary: e,
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Stalled {
                edge: e,
                t: 0.2,
                step: 1e-13,
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::TangentEnd { edge: e, t: 1.0 },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::AtSeam { edge: e, face: f },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Folds { edge: e, t: 0.5 },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::Rim {
                edge: e,
                cause: scx_surface::blend::RimError::Strays { by: 0.5 },
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::EndBall { edge: e, t: 0.5 },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::WedgeUnbounded { edge: e },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::JoinUncrossed { edge: e, vertex: v },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::RollOn {
                edge: e,
                boundary: e,
                face: f,
            },
            ErrorKind::Unsupported,
        ),
        (
            TraceError::CreaseOnClosed {
                edge: e,
                boundary: e,
                face: f,
                gap: 2e-5,
                zone: 1e-5,
            },
            ErrorKind::Unsupported,
        ),
        // the caller's limits
        (
            TraceError::Exhausted(Exhausted { limit: 10 }),
            ErrorKind::Exhausted,
        ),
        (TraceError::Stopped, ErrorKind::Cancelled),
    ]
}

#[test]
fn each_trace_cause_has_the_kind_of_what_stops_it() {
    for (cause, kind) in causes() {
        assert_eq!(cause.kind(), kind, "{cause:?}");
    }
}

/// A plan, and an insert, refused by a trace cause carries the cause's kind, name and row.
#[test]
fn a_plan_refused_by_a_trace_cause_names_it() {
    for (cause, kind) in causes() {
        for plan in [
            PlanError::Trace { ask: 0, cause },
            PlanError::Read {
                edge: edge(),
                cause,
            },
        ] {
            assert_eq!(plan.kind(), kind, "{plan:?}");
            assert_eq!(plan.name(), cause.name(), "{plan:?}");
            assert!(plan.name().starts_with("trace_"), "{plan:?}");
            assert_eq!(plan.row(), cause.row(), "{plan:?}");
            let insert = InsertError::Plan(plan);
            assert_eq!(insert.kind(), kind, "{insert:?}");
            assert_eq!(insert.name(), cause.name(), "{insert:?}");
            assert_eq!(insert.row(), cause.row(), "{insert:?}");
        }
    }
}

/// The rows that build the unsupported causes that name one; a refusal of the input names
/// none.
#[test]
fn an_unsupported_trace_cause_names_the_row_that_builds_it() {
    let (e, f) = (edge(), face());
    let crease = |gap| TraceError::CreaseOnClosed {
        edge: e,
        boundary: e,
        face: f,
        gap,
        zone: 1e-5,
    };
    for (cause, row) in [
        (TraceError::AtSeam { edge: e, face: f }, Some("BL45f")),
        (
            TraceError::RollOn {
                edge: e,
                boundary: e,
                face: f,
            },
            Some("BL47b"),
        ),
        (crease(2e-5), Some("PF2115")),
        (crease(5e-6), None),
    ] {
        assert_eq!(cause.row(), row, "{cause:?}");
    }
    for (cause, kind) in causes() {
        if kind == ErrorKind::Refused {
            assert_eq!(cause.row(), None, "{cause:?}");
        }
    }
}

/// The plan's own causes keep their names and name no row.
#[test]
fn the_plan_s_own_causes_keep_their_names() {
    let e = edge();
    for (plan, name) in [
        (PlanError::NoEdges { ask: 0 }, "plan_no_edges"),
        (PlanError::Twice { edge: e }, "plan_twice"),
        (PlanError::NoBend { edge: e }, "plan_no_bend"),
        (
            PlanError::HoldUndecided {
                face: face(),
                edge: e,
            },
            "plan_hold_undecided",
        ),
        (PlanError::Stopped, "plan_stopped"),
    ] {
        assert_eq!(plan.name(), name);
        assert_eq!(plan.row(), None);
        assert_eq!(plan.kind() == ErrorKind::Cancelled, name == "plan_stopped");
    }
}
