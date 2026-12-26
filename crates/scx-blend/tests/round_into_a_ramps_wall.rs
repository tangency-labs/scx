// Written for solidcorex. Apache-2.0.

//! Row `PF9238`: a round between a cylinder and a B-spline ramp whose two ends run into the square
//! wall they share (`tangency-labs/solidcraft#4143`). Past the wall the round's sections come to a
//! limit point, and the run on past each end stalls there. Its spans up to the stall were dropped
//! where the stall was told by the steps' creep and kept where it was told by the sections' fold, so
//! the net ended on the rails' ends, the wall's cut left the net, and the corner was refused
//! `RibNeedsGeneral`. They are kept either way, as far
//! as the wall's cut.
//!
//! The part is a plate, `x` from -28 to 28, extruded from a profile whose top is the cubic Bezier
//! curve on (60, 10), (49.5, 10), (49.5, 5), (39, 5) in `y`, `z`; a slot of 30 is cut in it from
//! `y` 50, and a half round of radius 5 about (0, 50) from there.
//!
//! The volume the round takes is integrated on its own ([`TRUTHS`]): between the ramp and the ball's
//! surface, over the angle about the notch and along the ball's section, up to the wall. Gauss' rule
//! of 16 and of 28 points a side agree to 1e-9.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    chain, circle, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, rect, sound, vol,
};

/// The part's own volume: the profile by 56, less the slot and the half round under the ramp.
const SHARP: f64 = 27_603.900_382_285_5;

/// Each radius and what its round takes.
const TRUTHS: [(f64, f64); 5] = [
    (1.0, 5.545_045_447),
    (2.0, 21.968_118_217),
    (3.0, 49.078_800_397),
    (4.0, 86.843_367_787),
    (5.0, 135.342_386_764),
];

fn part() -> Brep {
    // the profile's x is the world's y, its y the world's z, extruded along x
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let [start, c1, c2, end] =
        [[60.0, 10.0], [49.5, 10.0], [49.5, 5.0], [39.0, 5.0]].map(Point2::from);
    let ramp = Segment::Cubic { start, c1, c2, end };
    let profile = vec![
        line([-39.0, 0.0], [60.0, 0.0]),
        line([60.0, 0.0], [60.0, 10.0]),
        ramp,
        line([39.0, 5.0], [-39.0, 5.0]),
        line([-39.0, 5.0], [-39.0, 0.0]),
    ];
    let plate = extrude_in(&f, profile, vec![], -28.0, 28.0);
    let slotted = cut(
        &plate,
        &extrude_xy(rect([-15.0, 50.0], [15.0, 70.0]), vec![], -1.0, 11.0),
    );
    cut(
        &slotted,
        &extrude_xy(circle([0.0, 50.0], 5.0), vec![], -1.0, 11.0),
    )
}

/// `b`'s notch rim rounded at every radius: clean under the full check, and the integral's volume.
/// The round is within 1e-5, the resolution, of the ball's surface, and no larger than its longest
/// rail by its longest arc, under `10 pi 5 pi`: 494 mm2.
fn rounds(what: &str, b: &Brep, proofs: Proofs) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    for (r, takes) in TRUTHS {
        let what = format!("{what}, r {r}");
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: chain(b, &[edge_at(b, [0.0, 45.0, 5.715_995_280])]),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let out = blend_with(b, &asks, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        sound(&what, &out);
        assert_eq!(out.faces().count(), b.faces().count() + 1, "{what}");
        let (got, want) = (vol(&out), SHARP - takes);
        assert!((got - want).abs() < 494.0 * 1e-5, "{what}: {got}, {want}");
    }
}

#[test]
fn a_notch_rim_on_a_ramp_rounds_into_its_wall() {
    let b = part();
    assert!((vol(&b) - SHARP).abs() < 1e-7, "{}", vol(&b));
    rounds("cylinder, proved", &b, Proofs::Prove);
    rounds("cylinder, sampled", &b, Proofs::Sample);
}

#[test]
fn a_notch_rim_on_a_ramp_rounds_into_its_wall_on_nets() {
    let twin = scx_bodyq::nurbs_twin(&part(), &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        rounds(&format!("net, {proofs:?}"), &twin, proofs);
    }
}
