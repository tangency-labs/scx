// Written for solidcorex. Apache-2.0.
//! A bent sheet's face moved into the sheet: the bend's inside round follows it, the outside round
//! stays, and the sheet left is thinner on one side of the bend (solidcore's
//! `offset_bent_sheet.rs`, #37215 and #37279; row PF7800). Until the inside round is back, the
//! sharp corner in its place may reach past the outside one.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc_b12::{block, counts, fillet, offset_at, rel, union, vol, with_cx};

/// How wide the sheets are.
const WIDTH: f64 = 50.0;

/// A sheet `t` thick, 60 long and 30 high, bent square with the rounds `inside` and `outside`.
fn bent(t: f64, inside: f64, outside: f64) -> Brep {
    let b = union(
        &block([0.0; 3], [60.0, WIDTH, t]),
        &block([60.0 - t, 0.0, 0.0], [t, WIDTH, 30.0]),
    );
    let b = fillet(&b, &[[60.0 - t, 25.0, t]], inside);
    fillet(&b, &[[60.0, 25.0, 0.0]], outside)
}

/// `b` with its face at `at` moved `d`, against the volume `want` and `b`'s number of faces: what
/// is wrong.
fn moved(b: &Brep, at: [f64; 3], d: f64, want: f64) -> Option<String> {
    let made = match offset_at(b, &[(at, d)]) {
        Ok(b) => b,
        Err(e) => return Some(format!("{e:?}")),
    };
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    let faces = (counts(&made)[0], counts(b)[0]);
    (rel(vol(&made), want) > 1e-9 || faces.0 != faces.1)
        .then(|| format!("{} against {want}, faces {faces:?}", vol(&made)))
}

/// The top and the inside round move together, so the section between where they were and where
/// they are is `d` high all along the sheet's inside length `60 - t`: `50 (60 - t) d` is added.
#[test]
fn a_bent_sheets_face_moves_in_past_where_its_sharp_corner_leaves_the_outside_round() {
    let mut wrong = Vec::new();
    for (t, r) in [
        (1.0_f64, 1.0_f64),
        (2.5, 2.5),
        (3.0, 3.0),
        (2.0, 6.0),
        (4.0, 1.0),
    ] {
        let b = bent(t, r, r + t);
        for share in [-0.9, -0.8, -0.5, 0.4] {
            let d = share * t;
            let want = vol(&b) + WIDTH * (60.0 - t) * d;
            if let Some(e) = moved(&b, [10.0, 25.0, t], d, want) {
                wrong.push(format!("{t} thick, round {r}, by {d}: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same off every coordinate plane.
#[test]
fn a_turned_bent_sheets_face_moves_in_past_where_its_sharp_corner_leaves_the_outside_round() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let doc = scx_brep::Document::default();
    let mut draft = bent(2.5, 2.5, 5.0).edit();
    draft.transform(&turn, &doc).unwrap();
    let b = draft.finish(&doc).unwrap().0;
    let at = turn.apply(Point3::new(10.0, 25.0, 2.5));
    for d in [-2.25, -2.0, -1.25, 1.0] {
        let want = vol(&b) + WIDTH * 57.5 * d;
        assert_eq!(moved(&b, [at.x, at.y, at.z], d, want), None, "by {d}");
    }
}

/// The same with rounds that are not concentric.
#[test]
fn a_walled_plates_top_moves_in_with_rounds_that_are_not_concentric() {
    let mut wrong = Vec::new();
    for (inside, outside) in [(1.0, 4.0), (0.5, 5.0)] {
        let b = bent(2.5, inside, outside);
        for d in [1.5, 1.9, 2.0] {
            let want = vol(&b) - WIDTH * 57.5 * d;
            if let Some(e) = moved(&b, [10.0, 25.0, 2.5], -d, want) {
                wrong.push(format!("rounds {inside} and {outside}, by {d}: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// With an inside round of 0.3 the finished sheet would cross itself: moved in 2, that round
/// reaches `hypot(2.2, 4.2) + 0.3 = 5.04` from the outside round's axis, past its radius 5.
#[test]
fn a_plate_whose_inside_round_would_leave_the_outside_one_is_refused() {
    let b = bent(2.5, 0.3, 5.0);
    let made = offset_at(&b, &[([10.0, 25.0, 2.5], -2.0)]);
    assert!(made.is_err(), "{}", vol(&made.unwrap()));
}

/// A sheet flat for 40, bent up at one end and down at the other: the up bend's inside round and
/// the down bend's outside round go with the top.
#[test]
fn the_top_of_a_sheet_bent_up_and_down_moves_in_by_most_of_its_thickness() {
    let mut wrong = Vec::new();
    for (t, r) in [(2.0_f64, 2.0_f64), (2.5, 2.5), (3.0, 3.0), (2.0, 3.0)] {
        let up = union(
            &block([0.0; 3], [40.0, WIDTH, t]),
            &block([40.0 - t, 0.0, 0.0], [t, WIDTH, 20.0]),
        );
        let b = union(&up, &block([0.0, 0.0, t - 20.0], [t, WIDTH, 20.0]));
        let b = fillet(&b, &[[40.0 - t, 25.0, t], [t, 25.0, 0.0]], r);
        let b = fillet(&b, &[[40.0, 25.0, 0.0], [0.0, 25.0, t]], r + t);
        // each bend's two rounds leave the section the same
        let whole = WIDTH * (40.0 * t + 2.0 * t * (20.0 - t));
        let corners = 2.0 * WIDTH * (1.0 - PI / 4.0) * (r * r - (r + t) * (r + t));
        assert!(rel(vol(&b), whole + corners) < 1e-9);
        for share in [0.3, 0.6, 0.8, 0.9] {
            let d = share * t;
            let want = vol(&b) - WIDTH * (40.0 - t) * d;
            if let Some(e) = moved(&b, [20.0, 25.0, t], -d, want) {
                wrong.push(format!("{t} thick, round {r}, by {d}: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
