// Written for solidcorex. Apache-2.0.
//! Drafted shapes reported against another kernel, built here from their sizes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
mod issue_kit;

use core::f64::consts::PI;

use issue_kit::{BOTH, Kit, Wrong, X, Z, circle, frame, misses, p, polygon, short, volume, world};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::Proofs;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::fmath::tan;
use scx_num::frame::{Frame, Sense};
use scx_planar::Segment;
use scx_taper::{Corner, Span, Taper, extrude};

/// `outer` in the plane of `f` extruded `h`, its walls leaning in by `draft` degrees.
fn drafted(k: Kit, f: &Frame, outer: Vec<Segment>, h: f64, draft: f64) -> Brep {
    let (region, span) = (
        k.region(outer),
        Span::new(issue_kit::mm(0.0), issue_kit::mm(h)),
    );
    let taper = Taper::new(draft.to_radians(), Corner::Extend);
    k.cx(|cx| extrude(&region, f, span, taper, cx).unwrap().body)
}

/// A pocket whose sides lean out until its floor meets the block's side face in a line, and a
/// second cut down from that floor (#93).
#[test]
fn a_leaning_pockets_floor_ends_in_the_blocks_side_face() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let tool = drafted(
            k,
            &frame([10.0, 6.0, 0.0], [0.0, 0.0, -1.0], X),
            polygon(&[[-2.0, -1.0], [2.0, -1.0], [2.0, 1.0], [-2.0, 1.0]]),
            3.0,
            -45.0,
        );
        let block = k.block([0.0, 0.0, -10.0], [20.0, 10.0, 10.0]);
        let r = k.join(&block, &tool, BooleanOp::Subtract);
        // 2000 less the integral of (4 + 2t)(2 + 2t) from 0 to 3
        if let Some(b) = wrong.solid(("first", k), r, (2000.0 - 114.0, 1e-8), None) {
            let below = k.block([5.0, 2.0, -6.0], [10.0, 8.0, 3.0]);
            let r = k.join(&b, &below, BooleanOp::Subtract);
            wrong.solid(("second", k), r, (1886.0 - 240.0, 1e-8), None);
        }
    }
    wrong.done();
}

/// A circle lofted to a slot, and a cone from the same circle joined to it (#20). The union is
/// the two less what they have in common. The cone has a closed form; the common part has none
/// and is built apart, by the same kernel's intersection, so the union is held to that body and
/// not to a volume worked out by hand.
#[test]
fn a_cone_joins_a_loft_from_its_own_circle() {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let slot = vec![
        Segment::line(p(-300.0, -40.0), p(300.0, -40.0)),
        Segment::arc(
            p(300.0, 0.0),
            p(300.0, -40.0),
            p(300.0, 40.0),
            Sense::Forward,
        ),
        Segment::line(p(300.0, 40.0), p(-300.0, 40.0)),
        Segment::arc(
            p(-300.0, 0.0),
            p(-300.0, 40.0),
            p(-300.0, -40.0),
            Sense::Forward,
        ),
    ];
    let sections = [
        Section::new(world(), circle(100.0)),
        Section::new(frame([0.0, 0.0, 300.0], Z, X), slot),
    ];
    let a = k.cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    let c = drafted(k, &world(), circle(100.0), 600.0, 6.0);
    let top = 100.0 - 600.0 * tan(6f64.to_radians());
    let cone = PI * 200.0 * (1e4 + 100.0 * top + top * top);
    if misses(volume(&c), cone, 1e-3) {
        wrong.say("cone", k, format!("{}, not {cone}", volume(&c)));
    }
    let both = k.join(&a, &c, BooleanOp::Intersect).map(|b| volume(&b));
    match both {
        Ok(both) => {
            let r = k.join(&a, &c, BooleanOp::Union).map_err(|e| short(&e));
            wrong.solid(("union", k), r, (volume(&a) + cone - both, 1.0), None);
        }
        Err(e) => wrong.say("common part", k, e),
    }
    wrong.done();
}
