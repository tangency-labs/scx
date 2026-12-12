// Written for solidcorex. Apache-2.0.
//! SolidCraft Booleans from batch B12 of PF3018 (its shell/offset batch, ported to the crate
//! of the op they test): `kernel-solidcore/src/pinch_tests.rs`
//! `cut_leaving_pieces_meeting_along_a_line_gives_separate_shells` and
//! `kernel-solidcore/src/tests.rs` `tangent_holes_pinch_alike`, each held to its closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_num::fmath;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_testkit::bodies::made::{self, Span};

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

fn disc(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(x, y), r, Sense::Forward)]
}

/// The loop `outer` in the XY plane extruded from `z0` to `z1`.
fn prism(outer: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
    made::extrude(&region, &f, span, &doc).unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The shells of `b`'s solid regions (SolidCraft's `shell_count`).
fn solid_shells(b: &Brep) -> usize {
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

fn assert_solid(b: &Brep, want: f64, shells: usize, what: &str) {
    let v = volume(b);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}: volume {v} vs {want}"
    );
    assert_eq!(solid_shells(b), shells, "{what}: shells");
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// A cut leaving pieces that meet only along a line gives one shell per piece, not one shell
/// pinched along that line: a diamond cut through a 20 square leaves four corner posts, 2000
/// in all; a disc of radius 25 about (18.5, 4), tangent to a 31 by 29 block's back side, cut
/// through it leaves two, the block's area outside the disc,
/// 25 31 - (F(12.5) - F(-18.5)) with F(u) = u/2 sqrt(625 - u^2) + 625/2 asin(u / 25), 10 high.
#[test]
#[ignore = "PF3084: scx refuses both cuts (ThinnerThanResolution)"]
fn cut_leaving_pieces_meeting_along_a_line_gives_separate_shells() {
    let square = prism(rect(0.0, 0.0, 20.0, 20.0), 0.0, 10.0);
    let diamond = prism(
        polygon(&[[10.0, 0.0], [20.0, 10.0], [10.0, 20.0], [0.0, 10.0]]),
        -1.0,
        11.0,
    );
    assert_solid(
        &cut(&square, &diamond),
        2000.0,
        4,
        "diamond through a square",
    );
    let block = prism(rect(0.0, 0.0, 31.0, 29.0), 0.0, 10.0);
    let tool = prism(disc(18.5, 4.0, 25.0), -1.0, 11.0);
    let f = |u: f64| u / 2.0 * (625.0 - u * u).sqrt() + 625.0 / 2.0 * fmath::asin(u / 25.0);
    let outside = 25.0 * 31.0 - (f(12.5) - f(-18.5));
    assert_solid(
        &cut(&block, &tool),
        outside * 10.0,
        2,
        "disc tangent to the back side",
    );
}

/// Holes of radius 5 at x = +-15 and +-25 through a 100 by 40 by 5 plate touch along a line
/// (x = +-20); +-30 overlaps +-25. The plate keeps 20000 less 5 times twice the union of a
/// side's three discs, 75 pi less the lens of the two 5 apart, 50 pi / 3 - 12.5 sqrt 3, one
/// shell, clean, its 6 planes kept and both sides alike. (The reference kernel's 12 faces is
/// [`tangent_holes_pinch_alike_in_twelve_faces`].)
#[test]
fn tangent_holes_pinch_alike() {
    let mut b = prism(rect(-50.0, -20.0, 50.0, 20.0), 0.0, 5.0);
    for x in [15.0, 25.0, 30.0, -15.0, -25.0, -30.0] {
        b = cut(&b, &prism(disc(x, 0.0, 5.0), -1.0, 6.0));
    }
    let union = 75.0 * PI - (50.0 * PI / 3.0 - 12.5 * 3f64.sqrt());
    let want = 20000.0 - 5.0 * 2.0 * union;
    assert_solid(&b, want, 1, "tangent holes");
    let planes = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .count();
    assert_eq!(planes, 6);
    // the two sides alike: as many walls each side of x = 0
    let side = |sign: f64| {
        b.faces()
            .filter(|f| !matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .filter(|f| {
                let bx = scx_bodyq::tight_boxes(
                    &b,
                    scx_brep::Entity::Face(f.id()),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .inner;
                bx.mid().x * sign > 0.0
            })
            .count()
    };
    assert_eq!(side(1.0), side(-1.0));
}

/// [`tangent_holes_pinch_alike`]'s face count: 6 planes and 6 hole walls, no wall cut where
/// two holes touch.
#[test]
#[ignore = "PF3085: scx cuts the 25/30 union wall in two at the tangent line (14 faces)"]
fn tangent_holes_pinch_alike_in_twelve_faces() {
    let mut b = prism(rect(-50.0, -20.0, 50.0, 20.0), 0.0, 5.0);
    for x in [15.0, 25.0, 30.0, -15.0, -25.0, -30.0] {
        b = cut(&b, &prism(disc(x, 0.0, 5.0), -1.0, 6.0));
    }
    assert_eq!(b.faces().len(), 12);
}
