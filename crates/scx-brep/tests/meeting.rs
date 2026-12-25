// Written for solidcorex. Apache-2.0.
//! The curves a body keeps of its edges' faces' meetings (`Brep::edge_meeting`, row `PF5548`).

#![allow(clippy::unwrap_used)]

use scx_brep::{Document, EdgeMeeting};
use scx_num::frame::Frame;
use scx_num::units::Length;

/// A meeting is found by the body it was kept on and by its clones, only for the span and the
/// depth it was asked for, the last asked standing in for the one before; a body an edit
/// made has none.
#[test]
fn a_meeting_is_kept_for_what_was_asked_and_not_past_an_edit() {
    let body = scx_testkit::bodies::made::block(
        &Frame::WORLD,
        [Length::from_mm(2.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let twin = body.clone();
    let e = body.edges().next().unwrap().id();
    let asked = |depth: f64| EdgeMeeting {
        over: [0.0, 1.0],
        depth,
        curve: None,
        off: None,
        work: 7,
    };
    assert!(body.edge_meeting(e, [0.0, 1.0], 2.0).is_none());
    body.keep_edge_meeting(e, asked(2.0));
    assert_eq!(twin.edge_meeting(e, [0.0, 1.0], 2.0).unwrap().work, 7);
    assert!(body.edge_meeting(e, [0.0, 1.0], 3.0).is_none());
    assert!(body.edge_meeting(e, [0.0, 0.5], 2.0).is_none());
    body.keep_edge_meeting(e, asked(3.0));
    assert!(body.edge_meeting(e, [0.0, 1.0], 2.0).is_none());
    assert!(body.edge_meeting(e, [0.0, 1.0], 3.0).is_some());
    let (edited, _) = body.edit().finish(&Document::default()).unwrap();
    assert!(edited.edge_meeting(e, [0.0, 1.0], 3.0).is_none());
}
