// Written for solidcorex. Apache-2.0.
//! A plate with a spline side that lies in the plane of the tool's face over whole spans and
//! leaves it slowly past the last of them (PF7486; the pin's #36480 and its two tests,
//! `a_spline_side_partly_flush_with_the_tool_cuts_exactly` and
//! `a_spline_side_combines_whichever_way_its_contact_reads`).
//!
//! The side is `y = s(x)` for a cubic spline whose control heights are 0 but near its ends, so
//! it is in the plane `y = 0` exactly over the spans whose four heights are 0. The box has a
//! face on that plane and lies below it. Every area is the exact integral of the cubic pieces,
//! `y dx`:
//! - one end: heights 0, 0, 0, 0, 0, 0, -1, -1 at `x = 0..7` on uniform knots: in the plane over
//!   the parameters 0 to 3, then `7/96 + 689/480 = 181/120` below it, and `3 * 7` above;
//! - through: knots -0.05 and 0.05 inside [-10, 10], the ends at 1 and -1: `((|x| - 0.05) /
//!   9.95)^3` past the flat piece, `9.95 / 4` of area on each side of the plane;
//! - both ends down: the same with -1 at both ends, `9.95 / 2` below the plane.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, block, extrude_joined};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_testkit::relations::{moved, turned};

/// The plate between `y = top` and the spline, `height` thick from `z = 0`; the box one wider
/// on each side and one taller above and below, from `y = -top` to 0.
struct Case {
    name: &'static str,
    points: Vec<[f64; 2]>,
    knots: Vec<f64>,
    top: f64,
    height: f64,
    /// The plate's area above the plane, and below it.
    above: f64,
    below: f64,
}

fn one_end() -> Case {
    let heights = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -1.0];
    Case {
        name: "one end",
        points: (0..8_u32)
            .zip(heights)
            .map(|(x, y)| [f64::from(x), y])
            .collect(),
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0],
        top: 3.0,
        height: 2.0,
        above: 21.0,
        below: 181.0 / 120.0,
    }
}

fn flat_middle(name: &'static str, ends: [f64; 2], above: f64, below: f64) -> Case {
    let knots = vec![
        -10.0, -10.0, -10.0, -10.0, -0.05, 0.05, 10.0, 10.0, 10.0, 10.0,
    ];
    // The control points stand over the means of three knots in a row: `x` is the parameter.
    let points = [ends[0], 0.0, 0.0, 0.0, 0.0, ends[1]]
        .iter()
        .zip(knots[1..].windows(3))
        .map(|(&y, k)| [(k[0] + k[1] + k[2]) / 3.0, y])
        .collect();
    Case {
        name,
        points,
        knots,
        top: 15.0,
        height: 10.0,
        above,
        below,
    }
}

fn cases() -> [Case; 3] {
    let quarter = 9.95 / 4.0;
    [
        one_end(),
        flat_middle("through", [1.0, -1.0], 300.0 - quarter, quarter),
        flat_middle("both ends down", [-1.0, -1.0], 300.0, 2.0 * quarter),
    ]
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn plate(c: &Case) -> Brep {
    let spline = NurbsCurve::new(
        KnotVector::new(3, c.knots.clone()).unwrap(),
        c.points.clone(),
        None,
    )
    .unwrap();
    let mut outline = nurbs_segments(&spline).unwrap();
    let spans = outline.len();
    let (first, last) = (c.points[0], c.points[c.points.len() - 1]);
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let round = [last, [last[0], c.top], [first[0], c.top], first];
    outline.extend(round.windows(2).map(|w| Segment::line(at(w[0]), at(w[1]))));
    let joins: Vec<bool> = (0..outline.len()).map(|i| 0 < i && i < spans).collect();
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(c.height));
    let made = with_cx(Proofs::Prove, |cx| {
        extrude_joined(&region, &[joins], &Frame::WORLD, span, cx).unwrap()
    });
    // The spline side is one wall.
    assert_eq!(made.body.faces().len(), 6, "{}", c.name);
    made.body
}

fn tool(c: &Case) -> Brep {
    let (x0, x1) = (c.points[0][0], c.points[c.points.len() - 1][0]);
    let corner = Point3::new(x0 - 1.0, -c.top, -1.0);
    let frame = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let sides = [x1 - x0 + 2.0, c.top, c.height + 2.0].map(Length::from_mm);
    with_cx(Proofs::Prove, |cx| block(&frame, sides, cx).unwrap().body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `a op b`, whose volume is `want`; `None` when it is built, clean under
/// the full check with nothing undecided, and has that volume.
fn fault(a: &Brep, b: &Brep, op: BooleanOp, want: f64, proofs: Proofs) -> Option<String> {
    let done = match with_cx(proofs, |cx| boolean(a, b, op, cx)) {
        Ok(d) => d.body,
        Err(e) => return Some(format!("refused: {e}")),
    };
    let found = with_cx(proofs, |cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    if !found.is_clean() {
        return Some(format!(
            "found {:?}, undecided {:?}",
            found.list, found.undecided
        ));
    }
    if proofs == Proofs::Prove && !found.unchecked.is_empty() {
        return Some(format!("unproved {:?}", found.unchecked));
    }
    let got = volume(&done);
    ((got - want).abs() > 1e-7 * want).then(|| {
        let faces = done.faces().len();
        format!("volume {got}, not {want}; {faces} faces")
    })
}

/// Every operation, in both orders of the operands and both modes, on the pair and on its
/// turned copy.
fn check(c: &Case) {
    let (p, t) = (plate(c), tool(c));
    let map = turned();
    let pairs = [
        ("as drawn", p.clone(), t.clone()),
        ("turned", moved(&p, &map).unwrap(), moved(&t, &map).unwrap()),
    ];
    let (above, below) = (c.above * c.height, c.below * c.height);
    let width = c.points[c.points.len() - 1][0] - c.points[0][0] + 2.0;
    let whole = width * c.top * (c.height + 2.0);
    let mut faults = Vec::new();
    for (at, p, t) in &pairs {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (what, a, b, op, want) in [
                ("plate - box", p, t, BooleanOp::Subtract, above),
                ("box - plate", t, p, BooleanOp::Subtract, whole - below),
                ("plate & box", p, t, BooleanOp::Intersect, below),
                ("box & plate", t, p, BooleanOp::Intersect, below),
                ("plate + box", p, t, BooleanOp::Union, whole + above),
                ("box + plate", t, p, BooleanOp::Union, whole + above),
            ] {
                if let Some(f) = fault(a, b, op, want, proofs) {
                    faults.push(format!("{}, {at}, {proofs:?}, {what}: {f}", c.name));
                }
            }
        }
    }
    assert!(faults.is_empty(), "\n{}", faults.join("\n"));
}

#[test]
fn a_spline_side_partly_flush_with_the_tool_cuts_exactly() {
    check(&cases()[0]);
}

#[test]
fn a_spline_side_through_the_tools_plane_with_a_flat_piece_cuts_exactly() {
    check(&cases()[1]);
}

#[test]
fn a_spline_side_down_on_both_sides_of_a_flat_piece_cuts_exactly() {
    check(&cases()[2]);
}
