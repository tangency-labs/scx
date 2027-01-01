// Written for solidcorex. Apache-2.0.
//! Where a block's straight edge meets an arc that turns off the block's top by a small angle.
#![allow(clippy::unwrap_used)]

use scx_brep::{Brep, Document, EdgeShape};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, extrude};

use super::*;

const REACH: f64 = 1e-5;

/// The block 8 wide and 2 high, 40 long along y about the origin.
fn low() -> Brep {
    let f = Frame::new(Point3::new(0.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let size = [8.0, 40.0, 2.0].map(Length::from_mm);
    block(&f, size, &Document::default()).unwrap().body
}

/// A bar along x whose shoulder at height `2 + lift` ends at y = 8 in the arc about `(8 + d, 5 + d + lift)`.
fn ramp(d: f64, lift: f64) -> Brep {
    let p = |y: f64, z: f64| Point2::new(y, z + lift);
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 2.0)),
        Segment::line(p(10.0, 2.0), p(8.0, 2.0)),
        Segment::arc(
            p(8.0 + d, 5.0 + d),
            p(8.0, 2.0),
            p(5.0, 5.0),
            Sense::Reversed,
        ),
        Segment::line(p(5.0, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    let f = Frame::new(Point3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
    extrude(&region, &f, span, &doc).unwrap().body
}

/// The y at which the block's top edge over x = 8 is given to meet the arc, the block first or second.
fn asked(
    d: f64,
    lift: f64,
    first: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BooleanError> {
    let (low, ramp) = (low(), ramp(d, lift));
    let (ops, side) = if first {
        (Operands { a: &low, b: &ramp }, Side::A)
    } else {
        (Operands { a: &ramp, b: &low }, Side::B)
    };
    let at = |p: Point3| (p.x - 8.0).abs() < 1e-9 && (p.z - 2.0).abs() < 1e-9;
    let (edge, line, over) = low
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            } if at(l.point(interval.min())) && at(l.point(interval.max())) => {
                Some((e, l, *interval))
            }
            _ => None,
        })
        .unwrap();
    let arc = ramp
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let Surface::Cylinder(k) = arc.surface() else {
        return Ok(Vec::new());
    };
    let wall = (k, &arc.uv_box().unwrap());
    let ts = met_at(
        ops,
        (side, edge),
        (line, over),
        arc,
        wall,
        REACH,
        budget,
        stop,
    )?;
    Ok(ts.into_iter().map(|t| line.point(t).y).collect())
}

fn free(d: f64, lift: f64, first: bool) -> Vec<f64> {
    asked(d, lift, first, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// At the arc's end, whichever body is first, over the whole range of angles that dip by less than the
/// resolution past it. Where the dip is deeper the two crossings are contacts already, and an edge
/// farther off than the resolution touches nothing.
#[test]
fn an_edge_on_a_shoulder_meets_the_arc_at_its_end() {
    for first in [true, false] {
        for d in [1.1e-5, 1e-4, 1e-3, 7.7e-3] {
            let ys = free(d, 0.0, first);
            assert!(
                matches!(ys[..], [y] if (y - 8.0).abs() < 1e-9),
                "{d:e}: {ys:?}"
            );
        }
        assert_eq!(free(1.0, 0.0, first), Vec::<f64>::new());
        for lift in [-1e-3, 1e-3] {
            assert_eq!(free(1e-3, lift, first), Vec::<f64>::new(), "{lift:e}");
        }
    }
}

/// Each flat wall is paid before it is read, and so is each line of its section: the least grant that is
/// enough is what an unlimited run charges, every smaller one ends in `Exhausted`, and a stop comes out as itself.
#[test]
fn the_walls_are_paid_and_a_stop_is_heard() {
    let mut all = Budget::unlimited();
    let ys = asked(1e-3, 0.0, true, &mut all, &Stop::new()).unwrap();
    assert_eq!(ys.len(), 1);
    let whole = all.used();
    // two walls and one line
    assert!(whole >= 3, "{whole}");
    assert_eq!(
        asked(1e-3, 0.0, true, &mut Budget::new(whole), &Stop::new()).unwrap(),
        ys
    );
    for short in 0..whole {
        let got = asked(1e-3, 0.0, true, &mut Budget::new(short), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{short}: {got:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = asked(1e-3, 0.0, true, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}
