// Written for solidcorex. Apache-2.0.

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Fullness, LeadIn, Section, SmoothOrder};
use scx_testkit::bodies::made;

use super::read;
use crate::insert::InsertError;
use crate::{BlendAsk, GeomError, PlanError, Size, TraceError};

/// Every size a refusal of a round names is the circle's, also where it names none that fits: a
/// ball of 3.82 was asked as a circle of 2, and one of half that fits is a circle of 1.
#[test]
fn a_refusal_names_the_circle_and_not_its_ball() {
    let side = Length::from_mm(10.0);
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [side; 3], &doc).unwrap().body;
    let edge = body.edges().next().unwrap();
    let (face, edge) = (body.faces().next().unwrap().id(), edge.id());
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Touches(Length::from_mm(2.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::LeadIn(LeadIn::USUAL),
        },
    }];
    let read = read(&asks, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    let ball = LeadIn::USUAL.ball(Length::from_mm(2.0)).mm();
    let half = 0.5 * ball;
    let at = Point3::ORIGIN;
    let folds = |radius: f64, fits: Option<f64>| TraceError::BallFolds { edge, radius, fits };
    let ends = |fits: f64| TraceError::RollsPastEnd {
        edge,
        at,
        fits: Some(fits),
    };
    let lies = |fits: f64| TraceError::OffsetCollapses { edge, face, fits };
    for (of_ball, of_circle) in [
        (folds(ball, None), folds(2.0, None)),
        (folds(ball, Some(half)), folds(2.0, Some(1.0))),
        (ends(half), ends(1.0)),
        (lies(half), lies(1.0)),
    ] {
        let of = |cause: TraceError| PlanError::Trace { ask: 0, cause };
        assert_eq!(
            format!("{:?}", read.plan_refused(of(of_ball))),
            format!("{:?}", of(of_circle))
        );
    }
    let grazes = |fits: f64| InsertError::Geom {
        chain: 0,
        cause: GeomError::Grazes {
            edge,
            face,
            gap: 0.5,
            fits,
        },
    };
    let got = read.refused(grazes(half));
    assert_eq!(format!("{got:?}"), format!("{:?}", grazes(1.0)));
}
