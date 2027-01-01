// Written for solidcorex. Apache-2.0.
//! SolidCraft Booleans from batch B12 of PF3018 (its shell/offset batch, ported to the crate
//! of the op they test): `kernel-solidcore/src/pinch_tests.rs`
//! `cut_leaving_pieces_meeting_along_a_line_gives_separate_shells` and
//! `kernel-solidcore/src/tests.rs` `tangent_holes_pinch_alike`, each held to its closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_num::fmath;

use scx_base::union_find;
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

/// SolidCraft's `a_hole_wider_than_the_part_says_it_removes_all_of_it`
/// (`engine/tests/unit/hole_face_tests.rs`, #10702), restated as the cut it makes: a hole of
/// radius 20 about (10, 10) through a 40 by 30 by 10 plate touches the plate's side y = 30
/// from inside along x = 10, leaving two pieces meeting only along that line, one edge of
/// four fins (`PF3057`). With `t = y - 10` and
/// `G(t) = (t sqrt(400 - t^2) + 400 asin(t / 20)) / 2`, the right piece is
/// `900 - (G(20) - G(-10))` in area and the left `10 (20 - sqrt 300) - (G(20) - G(sqrt 300))`,
/// 10 deep.
#[test]
fn a_hole_touching_a_side_from_inside_leaves_two_pieces() {
    let plate = prism(rect(0.0, 0.0, 40.0, 30.0), 0.0, 10.0);
    let hole = prism(disc(10.0, 10.0, 20.0), -1.0, 11.0);
    let g = |t: f64| 0.5 * (t * (400.0 - t * t).sqrt() + 400.0 * fmath::asin(t / 20.0));
    let start = 300.0f64.sqrt();
    let right = 900.0 - (g(20.0) - g(-10.0));
    let left = 10.0 * (20.0 - start) - (g(20.0) - g(start));
    let res = cut(&plate, &hole);
    assert_solid(&res, 10.0 * (right + left), 2, "hole touching a side");
    assert_eq!(
        res.edges().filter(|e| e.fins().len() == 4).count(),
        1,
        "hole touching a side: one edge of four fins"
    );
}

/// A hole of radius 5 along y through a 20 by 2 by 10 wall, its axis at x = 15, z = 5, touches
/// the wall's end x = 20 and its top and bottom exactly: three pieces (the wall round the hole
/// and the two corners at its end) meeting only along the three lines, `400 - 50 pi`. Each
/// line parts its two pieces once the others are read apart too, so all three stay edges of
/// four fins, nothing opened: the exact result, as the pin keeps it (`PF3057`). The top line
/// lies on the hole's seam, an edge of the cylinder, not a section.
#[test]
fn a_hole_touching_a_walls_end_top_and_bottom_leaves_three_pieces_at_edges_of_four_fins() {
    let wall = prism(rect(0.0, 0.0, 20.0, 2.0), 0.0, 10.0);
    let f = Frame::new(
        Point3::new(15.0, -1.0, 5.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let hole = made::cylinder(
        &f,
        Length::from_mm(5.0),
        Length::from_mm(4.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let res = cut(&wall, &hole);
    assert_solid(&res, 400.0 - 50.0 * PI, 3, "hole touching three sides");
    assert_eq!(
        res.edges().filter(|e| e.fins().len() == 4).count(),
        3,
        "hole touching three sides: three edges of four fins"
    );
    assert!(
        res.removed().is_empty(),
        "hole touching three sides: nothing opened"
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

/// [`tangent_holes_pinch_alike`]'s face count as the pin counts it (row PF3085): its test
/// asserts `merged.faces == 12`, SolidCraft's `topo::merged_topology` (faces on one surface
/// next to each other across an edge are one face, as a kernel of periodic faces counts them;
/// where two tangent holes touch along a line, the four faces there merge by surface). So: 6
/// planes and 6 hole walls. scx's raw count is 14: each 25 wall's remainder is cut in two at
/// the line the 15 hole touches it along; the pin's test reads only the merged count (#307),
/// whose bodies hold a whole cylinder in pieces too.
#[test]
fn tangent_holes_pinch_alike_in_twelve_faces() {
    let mut b = prism(rect(-50.0, -20.0, 50.0, 20.0), 0.0, 5.0);
    for x in [15.0, 25.0, 30.0, -15.0, -25.0, -30.0] {
        b = cut(&b, &prism(disc(x, 0.0, 5.0), -1.0, 6.0));
    }
    assert_eq!(
        b.faces().len(),
        14,
        "raw: the 25 walls cut at the tangent lines"
    );
    assert_eq!(merged_faces(&b), 12);
}

/// The faces of `b` with faces on one surface that share an edge counted once (the pin's
/// `merged_topology` face count, by exact surfaces, not its mesh).
fn merged_faces(b: &Brep) -> usize {
    let ids: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let mut root: Vec<usize> = (0..ids.len()).collect();
    let at = |f| ids.iter().position(|&g| g == f).unwrap();
    for e in b.edges() {
        let fs: Vec<_> = e.fins().map(|f| f.face).collect();
        for (i, &x) in fs.iter().enumerate() {
            for &y in &fs[i + 1..] {
                let same = b.face(x).unwrap().surface() == b.face(y).unwrap().surface();
                if same {
                    union_find::join(&mut root, at(x), at(y));
                }
            }
        }
    }
    (0..ids.len())
        .filter(|&i| union_find::root(&mut root, i) == i)
        .count()
}
