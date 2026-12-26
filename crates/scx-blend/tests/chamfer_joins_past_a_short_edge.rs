// Written for solidcorex. Apache-2.0.
//! A chamfer along a rim whose short straight edge runs into an arc, over a side edge that reads
//! sharp by a fold far under every tolerance. The top leans along the rim, so the section the two
//! faces share there stands past the vertex, on the other face's length of the rim.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The bar's length, its short edge, the radius of the round after it and the chamfer.
const LONG: f64 = 20.0;
const SHORT: f64 = 0.6;
const R: f64 = 3.2;
const D: f64 = 0.9;
/// How far off tangent the round's wall meets the short one, each way.
const FOLDS: [f64; 4] = [2e-8, 3e-7, -3e-7, 6e-6];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(segs: Vec<Segment>, frame: &Frame, long: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(0.0), mm(long)), &doc)
        .unwrap()
        .body
}

/// The bar: in plan a corner, `SHORT` straight, a quarter round of `R` met `fold` off tangent,
/// then straight; its top climbs by `lean` along the short edge.
fn bar(fold: f64, lean: f64) -> Brep {
    let p = Point2::new;
    let c = p(LONG - R * fmath::cos(fold), SHORT + R * fmath::sin(fold));
    let back = c.y + R;
    let plan = vec![
        Segment::line(p(0.0, 0.0), p(LONG, 0.0)),
        Segment::line(p(LONG, 0.0), p(LONG, SHORT)),
        Segment::arc(c, p(LONG, SHORT), p(c.x, back), Sense::Forward),
        Segment::line(p(c.x, back), p(0.0, back)),
        Segment::line(p(0.0, back), p(0.0, 0.0)),
    ];
    let up = |y: f64| 10.0 + y * fmath::tan(lean);
    let under = vec![
        Segment::line(p(-5.0, -5.0), p(12.0, -5.0)),
        Segment::line(p(12.0, -5.0), p(12.0, up(12.0))),
        Segment::line(p(12.0, up(12.0)), p(-5.0, up(-5.0))),
        Segment::line(p(-5.0, up(-5.0)), p(-5.0, -5.0)),
    ];
    let side = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let (doc, mut cx) = (Document::default(), PlainCx::new());
    let tall = prism(plan, &Frame::WORLD, 20.0);
    boolean(
        &tall,
        &prism(under, &side, 40.0),
        BooleanOp::Intersect,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body
}

/// The top's edges from the corner round to the far end.
fn rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let mid = curve.point(interval.mid());
                let high = |t| curve.point(t).z > 5.0;
                high(interval.min()) && high(interval.max()) && mid.y > 1e-6 && mid.x > 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// What the chamfer takes off the bar, a clean solid left.
fn taken(fold: f64, lean: f64) -> f64 {
    let b = bar(fold, lean);
    let edges = rim(&b);
    assert_eq!(edges.len(), 3);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(D))),
        section: Section::Chord,
    };
    let (doc, mut cx) = (Document::default(), PlainCx::new());
    let made = blend(&b, &[ask], &mut cx.cx(&doc))
        .unwrap_or_else(|e| panic!("fold {fold:e}, lean {lean}: {e}"));
    let report = scx_check::check(&made.done.body, &mut cx.cx(&doc), Scope::Full).unwrap();
    assert_eq!(
        (report.class, report.list.len()),
        (Class::Solid, 0),
        "fold {fold:e}, lean {lean}"
    );
    let vol = |b: &Brep| {
        let accuracy = RelAccuracy::new(1e-11).unwrap();
        let (mut budget, mut scratch) = (Budget::new(100_000_000), Scratch::new());
        volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
            .unwrap()
            .value
    };
    vol(&b) - vol(&made.done.body)
}

/// Each face stops on the one section they share, whichever the top leans to: the short edge
/// carried on straight misses it by `(D lean)^2 / 2R`, here 4.6e-6, 6.2e-6 and 5.1e-5.
#[test]
fn a_chamfer_reaches_the_section_it_shares_past_a_short_edge() {
    // on a level top, the triangle swept along the straights and, by Pappus, round the arc
    let level = 0.5 * D * D * (SHORT + LONG - R + FRAC_PI_2 * (R - D / 3.0));
    for lean in [0.006, 0.007, 0.02, -0.007, -0.02] {
        // the same bar with no fold, one smooth rim; the lean changes what is taken by its square
        let smooth = taken(0.0, lean);
        assert!(
            (smooth / level - 1.0).abs() < lean * lean,
            "{lean}: {smooth}"
        );
        for fold in FOLDS {
            // the fold lets the far wall out by `R fold`, and the chamfer there with it
            let took = taken(fold, lean) - smooth;
            let more = 0.5 * D * D * R * fold;
            assert!((took - more).abs() < 1e-6, "{lean} {fold:e}: {took} {more}");
        }
    }
}

/// A fold leaves the chamfer whole whichever way it turns, where the top leans down along the
/// short edge: the section stands `D lean` past the vertex, and the short edge carried on
/// straight to it misses the arc by 1.3e-7 at a lean of 0.001 and by 6.2e-6 at 0.007.
#[test]
fn a_fold_either_way_leaves_the_chamfer_clean() {
    let mut open = Vec::new();
    for lean in [-0.001, -0.004, -0.007] {
        for fold in [-6e-6, 6e-6, -1e-5, 1e-5] {
            let b = bar(fold, lean);
            let ask = BlendAsk {
                edges: rim(&b),
                size: Size::Chamfer(Chamfer::Equal(mm(D))),
                section: Section::Chord,
            };
            let (doc, mut cx) = (Document::default(), PlainCx::new());
            let made = blend(&b, &[ask], &mut cx.cx(&doc))
                .unwrap_or_else(|e| panic!("fold {fold:e}, lean {lean}: {e}"));
            let report = scx_check::check(&made.done.body, &mut cx.cx(&doc), Scope::Full).unwrap();
            if report.class != Class::Solid
                || !report.list.is_empty()
                || !report.undecided.is_empty()
            {
                open.push(format!(
                    "fold {fold:e}, lean {lean}: {:?}, found {:?}, undecided {:?}",
                    report.class, report.list, report.undecided
                ));
            }
        }
    }
    assert!(open.is_empty(), "{}", open.join("\n"));
}
