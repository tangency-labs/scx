// Written for solidcorex. Apache-2.0.
//! A Boolean that fails once the space of a notch's end is chosen: its error is the answer of every
//! entry, and nothing else is built (review 1325G). The failure is put in at [`super::Tip::with`],
//! as no notch is known whose own Boolean fails.

use std::sync::Mutex;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::direct::move_faces;
use crate::{Join, offset_faces};

/// The call (its stop, by address) whose Booleans of a tip are counted, the error they fail with, and
/// how many ran: the tests running beside it read as they are.
static ARMED: Mutex<Option<Armed>> = Mutex::new(None);

struct Armed {
    stop: usize,
    fails: Option<BooleanError>,
    runs: u32,
}

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop) as usize
}

/// The hook after a tip's Boolean: the error set, where one is.
pub(super) fn or<K>(
    made: Result<Done<K>, BooleanError>,
    stop: &Stop,
) -> Result<Done<K>, BooleanError> {
    let Ok(mut armed) = ARMED.lock() else {
        return made;
    };
    let Some(a) = armed.as_mut().filter(|a| a.stop == key(stop)) else {
        return made;
    };
    a.runs += 1;
    a.fails.map_or(made, Err)
}

/// A block 20 by 20 by 17 less a notch 0.5 wide and 0.3 high along an edge, to the plane
/// `y = 0.2 x - 0.05`, and that end.
#[allow(clippy::unwrap_used)]
fn notched() -> (Brep, FaceId) {
    let mut plain = PlainCx::new();
    let d = Document::default();
    let cx = &mut plain.cx(&d);
    let mm = Length::from_mm;
    let on = Frame::new(Point3::new(-20., -20., 0.), Vec3::Z, Vec3::X).unwrap();
    let stock = scx_make::block(&on, [mm(20.), mm(20.), mm(17.)], cx)
        .unwrap()
        .body;
    let section = [[-0.5, -1.], [1., -1.], [1., 0.3], [-0.5, 0.3]];
    let near = section.map(|[x, z]| Point3::new(x, -25., z));
    let far = section.map(|[x, z]| Point3::new(x, 0.2 * x - 0.05, z));
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [1, 0, 4, 5],
        [2, 1, 5, 6],
        [3, 2, 6, 7],
        [0, 3, 7, 4],
    ];
    let tool = scx_make::polyhedron(&[near, far].concat(), &rings, cx).unwrap();
    let body = boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let n = Vec3::new(0.2, -1., 0.) * (1. / 1.04_f64.sqrt());
    let end = body
        .faces()
        .find(|f| f.outward_flat().is_some_and(|(_, m)| m.dot(n) > 0.999_999))
        .unwrap()
        .id();
    (body, end)
}

/// Out past the block's side, where the end stops on it.
#[test]
#[allow(clippy::unwrap_used)]
fn a_failed_boolean_of_the_chosen_space_is_the_answer() {
    let d = Document::default();
    let (body, end) = notched();
    let by = Length::from_mm(0.1);
    let refusal = BooleanError::Refused(BooleanRefusal::ShorterThanResolution);
    for (fails, kind) in [
        (None, None),
        (Some(refusal), Some(ErrorKind::Refused)),
        (Some(BooleanError::Cancelled), Some(ErrorKind::Cancelled)),
    ] {
        for entry in ["move", "offset"] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            *ARMED.lock().unwrap() = Some(Armed {
                stop: key(&stop),
                fails,
                runs: 0,
            });
            let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let made = if entry == "move" {
                move_faces(&body, &[end], Motion::Offset(by), cx).map(|_| ())
            } else {
                offset_faces(&body, &[(end, by)], Join::Extend, cx).map(|_| ())
            };
            let armed = ARMED.lock().unwrap().take().unwrap();
            assert_eq!(armed.runs, 1, "{entry}: one Boolean");
            assert_eq!(made.err().map(|e| e.kind()), kind, "{entry}");
        }
    }
}
