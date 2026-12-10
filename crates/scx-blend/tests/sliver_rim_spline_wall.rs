// Written for solidcorex. Apache-2.0.
//! Rows PF2631 and PF2639: SolidCraft's sliver rim along a round on an extended spline wall
//! (`blend_fit::a_sliver_rim_along_a_round_on_an_extended_spline_wall_is_certified`, PF2590
//! case a; the pin builds it). The r 2 round on edges 49, 45, 46 and 52 has its rails on the
//! floor plane crossing edge 31, a cubic spline in the plane, where the extended wall meets
//! the floor in a G1 seam: the leave's square system has a near-double root there, and the
//! crossing is proved across the spline's swept fence (PF2631). The roll-on piece past the
//! crossing is traced (PF2639, its first knot routed as `BB1b`); the insert then refuses the
//! piece's kept rail on face 24, whose two ends land on one vertex (WIP).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, ChamferCorner, InsertError, PlanError, Size, TraceError, TurnChoice,
    blend_with,
};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_num::units::Length;
use scx_surface::blend::{NetFit, Section};

/// SolidCraft's operand (its capture, in scx record text).
fn body() -> Brep {
    let text = include_str!("data/sliver_rim_spline_wall.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// SolidCraft's call: the r 2 round on the four edges, exact fit, under its budget.
fn round() -> Result<scx_blend::Blended, InsertError> {
    let asks = [BlendAsk {
        edges: [49, 45, 46, 52].map(EdgeId::from_raw).to_vec(),
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        setbacks: vec![],
        fit: NetFit::Exact,
        chamfer_corner: ChamferCorner::Mitre,
        turn: TurnChoice::Auto,
        edge_turns: vec![],
    };
    let doc = Document::default();
    let mut pc = PlainCx::with_budget(1_073_741_824);
    blend_with(&body(), &asks, &opts, &mut pc.cx(&doc))
}

/// PF2631: the rails' crossings of edge 31 are proved; before, the call refused there as
/// undecided (edge 46, boundary 31).
// perf: about 20 s in the test profile, the trace march's rail knots on the wall's
// 554-knot net (88, "rail-crossing-1 slice 1 as built").
#[test]
fn the_rails_crossing_of_the_spline_seam_is_proved() {
    let r = round();
    let undecided = matches!(
        &r,
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::Undecided { .. },
            ..
        }))
    );
    assert!(!undecided, "{r:?}");
}

/// PF2639: the round builds, as the pin's does (refused today in the insert: the roll-on
/// piece's kept rail on face 24 has both ends on one vertex, `InsertError::Loop`).
#[test]
#[ignore = "PF2639: the insert refuses the roll-on piece's kept rail (Loop, face 24)"]
fn the_sliver_rim_round_builds() {
    round().unwrap();
}
