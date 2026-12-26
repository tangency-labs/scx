// Written for solidcorex. Apache-2.0.
//! Row `PF8440`: the corner where a block's straight round meets the round about a post that
//! leans.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let mut budget = Budget::unlimited();
    let rel = RelAccuracy::new(1e-10).unwrap();
    volume(b, rel, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A block 20 by 30 by 10 with a post of radius 7 up the middle of its side `x = 0`, leaning
/// `lean` along that side, its seam `seam` round from x.
fn sharp(lean: f64, seam: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(0., -15., 0.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [mm(20.), mm(30.), mm(10.)], cx)
        .unwrap()
        .body;
    let way = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.);
    let foot = Point3::new(0., -7. * lean, 3.);
    let axis = Frame::new(foot, Vec3::new(0., lean, 1.), way).unwrap();
    let post = scx_make::cylinder(&axis, mm(7.), mm(11.), cx).unwrap().body;
    boolean(&block, &post, BooleanOp::Union, cx).unwrap().body
}

/// The foot of the post on the top, and the top's edge along the side at the least y.
fn picked(e: &Edge) -> bool {
    let b = e.bounding_box().unwrap();
    let top = b.min().z > 9.99 && b.max().z < 10.01;
    let foot = b.max().x > 0.1 && b.min().y > -7.5 && b.max().y < 7.5;
    top && (foot || (b.max().x < 0.01 && b.max().y < 0.))
}

/// The body with those edges rounded at 0.5, mitred where they turn, under the Full check.
fn rounded(sharp: &Brep, cx: &mut Cx<'_>) -> Brep {
    let ask = BlendAsk {
        edges: sharp.edges().filter(|e| picked(e)).map(Edge::id).collect(),
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let body = blend_with(sharp, &[ask], &options, cx).unwrap().done.body;
    let full = scx_check::check(&body, cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{full:?}");
    body
}

/// What the rounds add to a post leaning `lean`, whose seam stands `seam` round from x.
fn added(lean: f64, seam: f64, cx: &mut Cx<'_>) -> f64 {
    let sharp = sharp(lean, seam, cx);
    vol(&rounded(&sharp, cx)) - vol(&sharp)
}

/// The round about a post that leans is a rolling blend, so its rail on the side is a fitted
/// curve, no line or circle. The corner was refused `CornerSolve`, no crossing found.
///
/// **Truth.** The corner patch has no closed form. What the rounds add is smooth in the lean,
/// and its mean over a lean and the opposite one is even in it: `a + b lean^2 + ..`. So the
/// means at 0.025 and 0.05 give the upright post's `a` to the fourth order, and that post's
/// round is an exact torus, met by the route that was there before (solidcore's volume there is
/// within 4e-6 of it). solidcore's own leaning volumes miss its own upright one by 1.6e-3 that
/// way, so they are held to 2e-3 alone.
#[test]
fn a_round_about_a_leaning_post_meets_the_side_s_round() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let back = core::f64::consts::PI;
    let mut mean = |lean: f64| 0.5 * (added(lean, back, cx) + added(-lean, back, cx));
    let (upright, near, far) = (mean(0.), mean(0.025), mean(0.05));
    let limit = (4. * near - far) / 3.;
    assert!((limit - upright).abs() < 5e-6, "{limit} {upright}");

    for (lean, solidcore) in [(0.05, 7_154.638_426), (0.2, 7_144.712_899)] {
        // The post's seam ends on the edge at 0 and at 0.4, and stands off it at the back: the
        // round is one face wherever it is (row PF7705).
        let whole = rounded(&sharp(lean, back, cx), cx);
        assert_eq!((whole.faces().len(), whole.edges().len()), (12, 29));
        assert!((vol(&whole) - solidcore).abs() < 2e-3, "{}", vol(&whole));
        for seam in [0., 0.4] {
            let cut = rounded(&sharp(lean, seam, cx), cx);
            let counts = (cut.faces().len(), cut.edges().len());
            assert_eq!(counts, (12, 29), "lean {lean}, seam {seam}");
            assert!((vol(&cut) - vol(&whole)).abs() < 1e-6, "{}", vol(&cut));
        }
    }
}
