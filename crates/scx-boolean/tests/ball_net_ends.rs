// Written for solidcorex. Apache-2.0.
//! A dome on a net that ends at its rim, its pole one point by rounding only (row `PF8809`): it is taken for
//! its sphere with the pole made a point where all of the face is on the net, and keeps the net where its trim
//! runs past the net's end: what the net's proofs say, they say up to that end. A rounding past the pole is
//! let by, the trim ended at the pole, and past the seam of a net that closes on itself, for the net goes on
//! there as it began.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, Repair, boolean, with_analytics_repaired};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, UseGeom};
use scx_check::Scope;
use scx_curve::{AngleAxis, AngleLine2, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, sphere};

/// The upper half of a ball of radius 5, its round face, and the least latitude its uses' curves have.
fn dome() -> (Brep, FaceId, f64) {
    cut(-9.0)
}

/// The part of a ball of radius 5 above its middle and past `from` along both other axes.
fn cut(from: f64) -> (Brep, FaceId, f64) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let at = |x: f64, z: f64| Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at(0.0, 0.0), mm(5.0), &doc).unwrap().body;
    let over = block(&at(from, 0.0), [18.0, 18.0, 9.0].map(mm), &doc)
        .unwrap()
        .body;
    let settings = Settings::new();
    let (mut s, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
    let half = boolean(&ball, &over, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let round = half
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap();
    let low = round
        .uses()
        .flat_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => (0..=64)
                .map(|i| {
                    curve
                        .point(interval.min() + interval.length() * f64::from(i) / 64.0)
                        .y
                })
                .collect::<Vec<_>>(),
            UseGeom::Point(p) => vec![p.y],
        })
        .fold(f64::INFINITY, f64::min);
    let id = round.id();
    (half, id, low)
}

/// `b` with `face` on its sphere's net from the latitude `from` to the pole.
fn on_net(b: &Brep, face: FaceId, from: f64) -> Brep {
    on_net_to(b, face, from, 1.0)
}

/// `b` with `face` on its sphere's net from the latitude `from` to the pole, `to` of a turn round.
fn on_net_to(b: &Brep, face: FaceId, from: f64, to: f64) -> Brep {
    let over = Extent2d::from_bounds(0.0, from, to, 1.0).unwrap();
    let net = b.face(face).unwrap().surface().to_nurbs(&over).unwrap();
    let mut draft = b.edit();
    draft
        .edit_face(face, |r| r.surface = Surface::Nurbs(Arc::new(net)))
        .unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// The repairs the reading of `b` made, and whether `face` is on a sphere after it.
fn read(b: &Brep, face: FaceId) -> (Vec<(FaceId, Repair)>, bool) {
    let (doc, stop) = (Document::default(), Stop::new());
    let budget = &mut Budget::unlimited();
    match with_analytics_repaired(b, &doc, Proofs::Prove, budget, &stop).unwrap() {
        None => (Vec::new(), false),
        Some((made, repairs)) => {
            let on = matches!(made.face(face).unwrap().surface(), Surface::Sphere(_));
            (repairs, on)
        }
    }
}

/// `b` with each angle line `turned` gives one for on `face` in that one's place, and how many.
fn with_lines(
    b: &Brep,
    face: FaceId,
    turned: impl Fn(&AngleLine2) -> Option<AngleLine2>,
) -> (Brep, usize) {
    let (mut draft, mut n) = (b.edit(), 0);
    draft
        .edit_face(face, |r| {
            for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if let UseGeom::Pcurve { curve, .. } = &mut u.geom
                    && let Curve2::AngleLine(line) = curve
                    && let Some(to) = turned(line)
                {
                    *curve = Curve2::AngleLine(to);
                    n += 1;
                }
            }
        })
        .unwrap();
    (draft.finish(&Document::default()).unwrap().0, n)
}

/// `line` with its angle on by `by`, and its other coordinate by `beside`.
fn on_by(line: &AngleLine2, by: f64, beside: f64) -> AngleLine2 {
    let (start, other) = (line.start() + by, line.other() + beside);
    AngleLine2::new(
        line.arcs(),
        line.axis(),
        start,
        line.sense(),
        other,
        line.rate(),
    )
    .unwrap()
}

/// How far past `end` along `axis` an enclosure of a use of `face` reaches, at most.
fn padded(b: &Brep, face: FaceId, axis: AngleAxis, end: f64) -> f64 {
    let far = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Pcurve { curve, interval } => {
            let p = curve.enclose_over(interval.min(), interval.max());
            match axis {
                AngleAxis::U => p.x.hi - end,
                AngleAxis::V => p.y.hi - end,
            }
        }
        UseGeom::Point(_) => 0.0,
    };
    b.face(face).unwrap().uses().map(far).fold(0.0, f64::max)
}

/// What is said of the dome on its net where each angle line along `axis` is `by` on.
fn within(b: &Brep, face: FaceId, axis: AngleAxis, by: f64) -> Option<f64> {
    let (b, n) = with_lines(b, face, |l| (l.axis() == axis).then(|| on_by(l, by, 0.0)));
    assert!(n > 0);
    let (repairs, on) = read(&b, face);
    assert_eq!(on, repairs.len() == 1);
    repairs.first().map(|r| r.1.within)
}

/// The meridians of a dome end at the pole, their enclosures past it: the sphere, and nothing said of the
/// padding. A true step of a rounding past it: the sphere still, the step in what is said. Further past,
/// the net. The same step past the rim, where the net ends too and is no point: the net.
#[test]
fn a_meridian_past_the_pole_is_ended_there_by_a_rounding_alone() {
    let (half, face, low) = dome();
    let b = on_net(&half, face, low);
    assert!(padded(&b, face, AngleAxis::V, 1.0) > 0.0);
    let said = |by: f64| within(&b, face, AngleAxis::V, by);
    let still = said(0.0).unwrap();
    // two units in the last place of pi / 2, whose number is less than it by a quarter of one: `5 step` mm
    let step = 2.0 * f64::EPSILON;
    let far = said(step).unwrap();
    assert!(
        far > still + 3.0 * step && far < still + 1e-12,
        "{far} of {still}"
    );
    assert_eq!(said(1e-12), None);
    assert_eq!(said(-step), None);
    // with net left below the rim, that step passes no end, and nothing is said of it
    let longer = on_net(&half, face, low - 1e-3);
    let said = |by: f64| within(&longer, face, AngleAxis::V, by).unwrap();
    assert_eq!(said(-step), said(0.0));
}

/// A dome's rim is a full turn: a rounding past the net's seam it is on the sphere still, the step in what is
/// said of it; further past, the net.
#[test]
fn a_rim_a_rounding_past_the_seam_is_put_on_the_sphere() {
    let (half, face, low) = dome();
    let b = on_net(&half, face, low);
    let within = |by: f64| within(&b, face, AngleAxis::U, by);
    let still = within(0.0).unwrap();
    // an angle of `step` is `5 step` mm of the rim
    let step = 8.0 * f64::EPSILON;
    for by in [step, -step] {
        let far = within(by).unwrap();
        assert!(
            far > still + 4.9 * step && far < still + 1e-12,
            "{by}: {far} of {still}"
        );
    }
    for by in [1e-12, -1e-12] {
        assert_eq!(within(by), None, "{by}");
    }
}

/// A quarter of a dome on a net that ends at its sides and does not close: a side one step past is no seam,
/// and keeps the net.
#[test]
fn a_side_one_step_past_an_end_that_is_no_seam_keeps_the_net() {
    let (part, face, low) = cut(0.0);
    let b = on_net_to(&part, face, low, 0.25);
    assert!(read(&b, face).1);
    let (past, n) = with_lines(&b, face, |l| {
        (l.axis() == AngleAxis::V && l.other() == 0.25).then(|| on_by(l, 0.0, f64::EPSILON / 4.0))
    });
    assert_eq!(n, 1);
    assert_eq!(read(&past, face), (Vec::new(), false));
}

#[test]
fn a_dome_whose_box_alone_is_past_its_net_s_end_is_put_on_its_sphere() {
    let (half, face, low) = dome();
    let b = on_net(&half, face, low);
    // the case: a use's enclosure is past the end, its curve is not
    let past = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Pcurve { curve, interval } => {
            curve.enclose_over(interval.min(), interval.max()).y.lo < low
        }
        UseGeom::Point(_) => false,
    };
    assert!(b.face(face).unwrap().uses().any(past));
    let (repairs, on) = read(&b, face);
    assert!(on);
    assert!(matches!(repairs[..], [(f, r)] if f == face && r.within < 1e-9));
}

#[test]
fn a_dome_whose_trim_runs_past_its_net_s_end_keeps_the_net() {
    let (half, face, low) = dome();
    // a parameter is under 16 mm here: the rim is up to 1.6e-8 mm past the end, which the check allows
    for past in [1e-9, 1e-12] {
        let b = on_net(&half, face, low + past);
        let doc = Document::default();
        let settings = Settings::new();
        let (mut s, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut s, &stop, &NoTrace);
        assert!(scx_check::check(&b, cx, Scope::Full).unwrap().is_clean());
        assert_eq!(read(&b, face), (Vec::new(), false), "{past}");
    }
}
