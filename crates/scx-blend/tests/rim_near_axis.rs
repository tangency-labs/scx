// Written for solidcorex. Apache-2.0.
//! A cylinder's top rim rounded at nearly the cylinder's radius (row `PF1077`): the round is
//! a spindle torus, its rail on the top face circling the axis at `R - r`. Since row
//! `PF1080b` it is the pin's exact circle class (`ExactRound::Spindle`): its run is the
//! closed-form ring run, so nothing is traced or sampled at any radius (before, the
//! certified march's step shrank with `R - r` and at 4.999 the run was the sampled trace,
//! [`Owed::TraceContraction`]).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 5.0;
const H: f64 = 10.0;

fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A cylinder of radius `R` and height `H` on the world's xy plane, its rims two half circles.
fn cylinder() -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let c = q(0.0, 0.0);
    let segs = vec![
        Segment::arc(c, q(R, 0.0), q(-R, 0.0), Sense::Forward),
        Segment::arc(c, q(-R, 0.0), q(R, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn top_rim(body: &Brep) -> Vec<scx_brep::EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - H).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn mass(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// What a round of `r` takes off the rim: the corner's section outside the ball, revolved
/// about the axis (Pappus), its centroid `r (5/6 - pi/4) / (1 - pi/4)` in from the rim.
fn off(r: f64) -> f64 {
    let area = r * r * (1.0 - FRAC_PI_4);
    let inset = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    2.0 * PI * (R - inset) * area
}

/// Just short of the cylinder's radius the rim builds a solid, what it takes off the
/// revolved corner's to rounding, the rail on the top face as near as 1e-3 to the axis: the
/// spindle band's run is closed form (row `PF1080b`), so nothing is sampled at 4.9, 4.99 or
/// 4.999.
#[test]
fn a_rim_round_just_short_of_the_cylinder_s_radius_builds() {
    let body = cylinder();
    let rim = top_rim(&body);
    assert_eq!(rim.len(), 2);
    for (r, sampled) in [(4.9, false), (4.99, false), (4.999, false)] {
        let ask = BlendAsk {
            edges: rim.clone(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let out = within(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
        within(|cx| {
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "r{r}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
        });
        let owed: Vec<_> = sampled_warnings(&out).into_iter().map(|w| w.kind).collect();
        // the sampled trace owes its march and where its rails meet at the rim's joins
        let traced = WarningKind::Sampled {
            owed: Owed::TraceContraction,
        };
        let meetings = WarningKind::Sampled {
            owed: Owed::RailMeetings,
        };
        if sampled {
            assert!(
                owed.contains(&traced) && owed.iter().all(|w| *w == traced || *w == meetings),
                "r{r}: {owed:?}"
            );
        } else {
            // only which ball its ends hold, where it was grown from the edge (row `PF7410`)
            let grown = WarningKind::Sampled {
                owed: Owed::EndBallGrown,
            };
            assert!(owed.iter().all(|w| *w == grown), "r{r}: {owed:?}");
        }
        let got = mass(&body) - mass(&out);
        // the sampled trace's rails stand within the part's accuracy of the round's: 9e-8 of
        // the part's volume more comes off at 4.999; the certified march's round is the
        // revolved corner to rounding
        let band = if sampled { 2e-7 } else { 1e-12 };
        let v = mass(&body);
        assert!(
            (got - off(r)).abs() <= band * v,
            "r{r}: {got} vs {}",
            off(r)
        );
    }
}
