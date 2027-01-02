// Written for solidcorex. Apache-2.0.
//! The straight-outline truths of `scx_gears::toothed`, the one builder behind `gear` and
//! FE4's `spline_body`, on scx (moved from `scx-gears`' own unit tests when the crate went
//! onto its `Kernel` trait, ruling D49): the exact area of lines and arcs times the width,
//! the teeth in the faces, either fill, and every refusal naming its cause.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_gears::{Feature, FeatureError, Fill, Measure, Stage, ToothedBody, ToothedCause, toothed};
use scx_gears_scx::Scx;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_teeth::straight::{Serration, StraightHub, StraightSpline, TipCorner};
use scx_teeth::{Outline, Piece};

/// A straight outline's body through the shared builder, as FE4 and `gear` reach it.
#[derive(Clone, Copy)]
struct SplineBody<'a> {
    outline: &'a Outline,
    fill: Fill,
    frame: Frame,
    width: f64,
    within: f64,
}

fn spline_body(s: &SplineBody<'_>, cx: &mut Cx<'_>) -> Out {
    toothed::<Scx>(
        Feature::SplineBody,
        s.outline,
        s.fill,
        &s.frame,
        [s.width, s.within],
        cx,
    )
}

type Out = Result<ToothedBody<Scx>, FeatureError<Scx, ToothedCause<Scx>>>;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(125.0, -212.0, 60.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

/// The result run twice, the same body both times.
fn twice(f: impl Fn(&mut Cx<'_>) -> Out) -> Out {
    let (a, b) = (run(&f), run(&f));
    if let (Ok(a), Ok(b)) = (&a, &b) {
        assert!(a.body.body.body().same_content(b.body.body.body()));
        assert_eq!(a.bound, b.bound);
    }
    a
}

fn volume(b: &Brep, about: Point3) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(about);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.error.volume)
}

/// `1/2 integral (x dy - y dx)` along an exact line or arc, counter-clockwise positive.
fn green(s: &Segment) -> f64 {
    match *s {
        Segment::Line { start, end } => 0.5 * (start.x * end.y - start.y * end.x),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, w) = (
                (start.x - centre.x, start.y - centre.y),
                (end.x - centre.x, end.y - centre.y),
            );
            let r = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(w.0, w.1));
            let (ta, tb) = (fmath::atan2(u.1, u.0), fmath::atan2(w.1, w.0));
            let mut sweep = sense.sign() * (tb - ta);
            if sweep < 0.0 {
                sweep += 2.0 * PI;
            }
            let sweep = sense.sign() * sweep;
            0.5 * (r * r * sweep
                + r * (centre.x * (fmath::sin(ta + sweep) - fmath::sin(ta))
                    - centre.y * (fmath::cos(ta + sweep) - fmath::cos(ta))))
        }
        _ => panic!("not a line or an arc"),
    }
}

/// The exact area of an outline of lines and arcs: the tooth's Green integral, turned `z`
/// times (the integral is invariant under the turn).
fn exact_area(o: &Outline) -> f64 {
    let tooth: f64 = o
        .tooth()
        .iter()
        .map(|p| match p {
            Piece::Segment(s) => green(s),
            _ => panic!("a curved piece"),
        })
        .sum();
    f64::from(o.teeth()) * tooth
}

fn circle_area(r: f64) -> f64 {
    PI * r * r
}

/// Counts of the body's faces by what they are on, and the total.
fn faces_by(b: &Brep) -> (usize, usize, usize, usize) {
    let (mut plane, mut cyl, mut other, mut all) = (0, 0, 0, 0);
    for f in b.faces() {
        all += 1;
        match f.surface() {
            Surface::Plane(_) => plane += 1,
            Surface::Cylinder(_) => cyl += 1,
            _ => other += 1,
        }
    }
    (plane, cyl, other, all)
}

fn straight() -> StraightSpline {
    StraightSpline {
        teeth: 6,
        major_diameter: 20.0,
        minor_diameter: 16.0,
        tooth_width: 3.0,
        root_round: 0.5,
        tip: TipCorner::Round { radius: 0.4 },
    }
}

/// A straight spline's body: its area is the exact Green integral, so the volume is that
/// times the width; the tooth count is the faces over the walls of a tooth.
#[test]
fn a_straight_spline_body_has_the_exact_area_and_its_teeth_in_its_faces() {
    let outline = straight().outline().unwrap();
    let area = exact_area(&outline);
    let per_tooth = outline.tooth().len();
    for (frame, bore) in [(plain(), None), (tilted(), Some(3.0))] {
        let width = 7.5;
        let made = twice(|cx| {
            spline_body(
                &SplineBody {
                    outline: &outline,
                    fill: Fill::Within { bore },
                    frame,
                    width,
                    within: 1e-6,
                },
                cx,
            )
        })
        .unwrap();
        assert!(
            made.bound < 1e-12,
            "lines and arcs are exact: {}",
            made.bound
        );
        let truth = (area - bore.map_or(0.0, circle_area)) * width;
        let (v, err) = volume(made.body.body.body(), frame.origin());
        let far = 8.0 * f64::EPSILON * (frame.origin() - Point3::ORIGIN).length() * area;
        assert!(
            (v - truth).abs() <= 1e-9 * truth + err + far,
            "{v} against {truth}"
        );
        assert_eq!(made.teeth, 6);
        assert_eq!(made.segments, per_tooth);
        let (plane, cyl, other, all) = faces_by(made.body.body.body());
        assert_eq!(other, 0, "no curved flank: lines and arcs only");
        let bored = usize::from(bore.is_some());
        assert_eq!(all, 2 + 6 * per_tooth + bored);
        assert_eq!(
            (all - 2 - bored) / made.segments,
            6,
            "the teeth, from the faces"
        );
        let lines = outline
            .tooth()
            .iter()
            .filter(|p| matches!(p, Piece::Segment(Segment::Line { .. })))
            .count();
        assert_eq!(plane, 2 + 6 * lines);
        assert_eq!(cyl, 6 * (per_tooth - lines) + bored);
    }
}

/// A serration, and a hub: the part outside its opening, out to a circle, is the circle's
/// area less the opening's.
#[test]
fn a_serration_and_a_hub_fill_either_side() {
    let shaft = Serration {
        teeth: 12,
        major_diameter: 30.0,
        minor_diameter: 26.0,
        flank_angle: 40.0,
        tip: TipCorner::Chamfer { size: 0.4 },
        root_round: 0.0,
    }
    .outline()
    .unwrap();
    let a = exact_area(&shaft);
    let made = twice(|cx| {
        spline_body(
            &SplineBody {
                outline: &shaft,
                fill: Fill::Within { bore: None },
                frame: plain(),
                width: 4.0,
                within: 1e-6,
            },
            cx,
        )
    })
    .unwrap();
    let (v, e) = volume(made.body.body.body(), Point3::ORIGIN);
    assert!((v - 4.0 * a).abs() <= 1e-9 * v + e);
    assert_eq!((faces_by(made.body.body.body()).3 - 2) / made.segments, 12);

    let hub = StraightHub {
        teeth: 6,
        major_diameter: 20.2,
        minor_diameter: 16.0,
        space_width: 3.2,
        root_round: 0.3,
        tip_round: 0.2,
    }
    .outline()
    .unwrap();
    let opening = exact_area(&hub);
    let made = twice(|cx| {
        spline_body(
            &SplineBody {
                outline: &hub,
                fill: Fill::Around { outer: 15.0 },
                frame: tilted(),
                width: 12.0,
                within: 1e-6,
            },
            cx,
        )
    })
    .unwrap();
    let (v, e) = volume(made.body.body.body(), tilted().origin());
    let truth = 12.0 * (circle_area(15.0) - opening);
    assert!(
        (v - truth).abs() <= 1e-9 * truth + e + 1e-9,
        "{v} against {truth}"
    );
    let (_, _, other, all) = faces_by(made.body.body.body());
    assert_eq!(other, 0);
    assert_eq!(
        all,
        2 + 6 * made.segments + 1,
        "the outer circle is one wall"
    );
}

/// Every refusal by its cause and its stage.
#[test]
fn refusals_name_their_cause() {
    let outline = straight().outline().unwrap();
    let go = |fill, width: f64, within: f64| {
        run(|cx| {
            spline_body(
                &SplineBody {
                    outline: &outline,
                    fill,
                    frame: plain(),
                    width,
                    within,
                },
                cx,
            )
        })
    };
    let size = |r: Out, what: Measure| match r {
        Err(FeatureError::Op {
            step,
            cause: ToothedCause::Size { what: w, .. },
        }) => {
            assert_eq!(w, what);
            assert_eq!(step.stage, Stage::Params);
        }
        other => panic!("{other:?}"),
    };
    let ok = Fill::Within { bore: None };
    size(go(ok, 0.0, 1e-6), Measure::Width);
    size(go(ok, f64::NAN, 1e-6), Measure::Width);
    size(go(ok, -1.0, 1e-6), Measure::Width);
    size(go(ok, 1.0, 0.0), Measure::Within);
    size(go(ok, 1.0, f64::INFINITY), Measure::Within);
    size(
        go(Fill::Within { bore: Some(0.0) }, 1.0, 1e-6),
        Measure::Bore,
    );
    size(
        go(Fill::Around { outer: f64::NAN }, 1.0, 1e-6),
        Measure::Outer,
    );
    // A bore wider than the roots, and a rim inside the tips: the planar layer's refusal.
    for fill in [
        Fill::Within { bore: Some(9.0) },
        Fill::Around { outer: 9.0 },
    ] {
        match go(fill, 1.0, 1e-6) {
            Err(FeatureError::Op {
                step,
                cause: ToothedCause::Make(e),
            }) => {
                assert_eq!(step.stage, Stage::Make);
                assert_eq!(e.kind(), ErrorKind::Refused);
            }
            other => panic!("{other:?}"),
        }
    }
}
