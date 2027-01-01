// Written for solidcorex. Apache-2.0.
//! Rounds on the corner seams of a loft from a square of concave arcs to a circle, the square's
//! loop started on each side and run either way (row `PF6126`, Brett's design
//! `concave_square_loft`, its sides unsplit): the square 20 x 20 at z 0, each side one arc of
//! sag 2 (radius 26), lofted to the circle of radius 5 at z 20, leaving the square at 15
//! degrees and the circle at 30, strength 1; the four seams from the square's corners rounded
//! 2, under sampled proofs as SolidCraft builds them.
//!
//! **Same solid.** The loop's start and sense only parameterise the same loft another way, so
//! the eight orders give one body. Each round's rails leave the loft's walls through their base
//! rim, where each wall meets the ruled extension the round is traced over (a crease of the
//! support). The sampled rails' rate was a difference of feet solved either side of a station,
//! which read across that crease and carried each root's error: on four of the eight orders
//! the march's last step fell a hair (`1.6e-6` along the spine) before the exit, and the
//! Hermite of that cut span hooked (the trim check: sharp, radius `1e-3` in uv against
//! `2e-3`). The rate is now the station's equations' own (`J x' = -F_t` at the feet), as the
//! pin reads its trace points' tangents at the point, and every order is Full clean.
//!
//! **Volume.** The seams lie far apart and alike, so each round takes away the same: a ball of
//! radius 2 rolled along the seam, 30.285762960 by an integral from the walls' control nets alone
//! (row `PF6184`), off the loft that holds its asked angles at every point of both ends
//! (5177.184734). That is [`DESIGN`]; scx's rounds lie `1e-5` inside it on every order. The pin
//! rounds a loft that turns its control points only, up to 7.5 degrees off the angles.
//!
//! **The base rim after the seams** (row `PF6129`) is measured on the loft of a design saved before
//! 2026-12-24 ([`LeaveRule::ControlPoints`], the pin's loft; seamed 5168.781119), which both
//! kernels build. The base's eight edges (the four arcs' long
//! pieces and the four seam rounds' ends) rounded `r` after the seams. A ball rolling on the
//! base keeps its centre in `z = r`, so what it takes off is an integral over the walls alone:
//! along the centres' path, in the upright plane across it, between the wall and the ball,
//! `(1 + kappa p) dp dz` at `p` out from the path. The wall there is the body's own face: beside a
//! seam round's narrow end the plane passes, below the contact, from the wall onto the round.
//! (Taking the wall's own surface run on past the side edge instead is off by `1.5e-3` at `r` 1.)
//! Worked by Gauss quadrature on the walls of the pin's seamed body, exported (16 x 32 stations a
//! span, the same to `3e-6` at 12 x 20), it is [`BASE_LOST`]; the pin's rounds take off the same to
//! `8e-7` at each (5168.247446, 5166.621108 and 5159.908923 from its 5168.779839).
//!
//! **As drawn** Brett's square has each side in two pieces, joined smoothly at its middle: eight
//! walls, another loft in a design saved before 2026-12-30 (`LoftRules::as_saved`, row `PF6127`),
//! so the pin's volume is no measure of it. What the rim takes
//! off it is [`DRAWN_LOST`]: the flux of `(0, 0, z)` through the region's own boundary, which is the
//! wall below the contacts and the ball's envelope (the base lies in `z = 0`), Gauss over the
//! exported walls and seam rounds of scx's seamed loft; no rim round is read. The two halves of a
//! side meet a few hundredths of a degree off smooth, so the envelope is cut at the plane between
//! them (`2.2e-4`). The section integral above gives 10.991080 on the same walls.
//!
//! **On the loft that holds its angles** (the default) the same flux over the walls and seam rounds
//! of scx's seamed loft gives [`HELD_LOST`], unsplit and split. A new loft of the split sides is the
//! unsplit one (issue 1497); by `LoftRules::as_saved` the split sides meet smoothly, and
//! nothing is cut at their middles. scx's rounds take off `2.1e-5` less unsplit and the same to
//! `2e-8` split. The section integral gives 11.099750 unsplit.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Leave, LeaveRule, Loft, LoftEnd, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::Segment;

/// Half the square's side.
const H: f64 = 10.0;
/// How far each side bows in at its middle.
const SAG: f64 = 2.0;
/// The circle's radius.
const R: f64 = 5.0;
/// The circle's height.
const TOP: f64 = 20.0;
/// The loft with its four seams rounded 2, by the ball's own integral (module docs), mm^3.
const DESIGN: f64 = 5_056.041_682_571;
/// The base rim's round and what it takes off the seamed loft (module docs), mm and mm^3.
const BASE_LOST: [(f64, f64); 3] = [
    (0.25, 0.532_393_756),
    (0.5, 2.158_731_309),
    (1.0, 8.870_916_448),
];
/// What the base rim's round of 1 takes off the seamed loft of the split square (module docs), mm^3.
const DRAWN_LOST: f64 = 10.991_074_009;
/// What the base rim's round of 1 takes off the seamed loft that holds its angles, its sides
/// whole and split (module docs), mm^3.
const HELD_LOST: [f64; 2] = [11.099_390_523, 11.097_942_145];
/// The loft that leaves only the square at its angle, its seams rounded 2, by the ball's own
/// integral over that loft's walls, mm^3 (row `PF6184`).
const LEAVES_FIRST: f64 = 4_010.443_399_752;
/// How far a sampled round may lie off the ball's own surface on the whole, mm: a tenth of the
/// `1e-5` its rails are traced to anywhere (the rounds here stand `2e-7` off).
const ROUND_FIT: f64 = 1e-6;

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The square of concave arcs, one per side, counter-clockwise from (-H, -H) (the -y side),
/// its loop started at side `start` and, with `cw`, run the other way (as the lab case's
/// `arcs` orders it). With `split` each side is two pieces, joined at its middle.
fn square(start: usize, cw: bool, split: bool) -> Vec<Segment> {
    let r = (H * H + SAG * SAG) / (2.0 * SAG);
    let corners = [(-H, -H), (H, -H), (H, H), (-H, H)];
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let mut out = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let m = ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0);
        let len = fmath::hypot(m.0, m.1);
        let (ux, uy) = (m.0 / len, m.1 / len);
        let c = Point2::new(m.0 - ux * SAG + ux * r, m.1 - uy * SAG + uy * r);
        let middle = (m.0 - ux * SAG, m.1 - uy * SAG);
        let pieces = if split {
            vec![(a, middle), (middle, b)]
        } else {
            vec![(a, b)]
        };
        out.extend(pieces.into_iter().map(|(a, b)| {
            if cw {
                Segment::arc(c, p(b), p(a), Sense::Forward)
            } else {
                Segment::arc(c, p(a), p(b), Sense::Reversed)
            }
        }));
    }
    out.rotate_left(start);
    if cw {
        out.reverse();
    }
    out
}

fn lofted(start: usize, cw: bool) -> Brep {
    lofted_by(NEW, start, cw, false, true)
}

/// The rules of a new loft.
const NEW: (LeaveRule, LoftRules) = (
    LeaveRule::AlongEnd,
    LoftRules::as_saved().with_whole_curves(true),
);

/// The loft from side 0 as a design saved before 2026-12-24 has it.
fn saved(split: bool) -> Brep {
    let rules = (LeaveRule::ControlPoints, LoftRules::as_saved());
    lofted_by(rules, 0, false, split, true)
}

/// The loft leaving the square at its angle, and the circle at its own only with `both`, by the
/// rules for the angles and for the sections.
fn lofted_by(
    (angles, read): (LeaveRule, LoftRules),
    start: usize,
    cw: bool,
    split: bool,
    both: bool,
) -> Brep {
    let sections = [
        Profile::new(level(0.0), square(start, cw, split)),
        Profile::new(
            level(TOP),
            vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        ),
    ];
    let leave = |deg: f64| {
        LoftEnd::Leave(Leave {
            angle: deg.to_radians(),
            strength: 1.0,
        })
    };
    let last = if both { leave(30.0) } else { LoftEnd::Free };
    let how = Loft::new(read)
        .with_ends(leave(15.0), last)
        .with_leave_rule(angles);
    cx_run(|cx| loft(&sections, &how, cx)).unwrap().body
}

/// The seams from the square's corners up to the circle.
fn seams(b: &Brep) -> Vec<EdgeId> {
    let corner = |p: Point3| {
        p.z.abs() < 1e-9 && (p.x.abs() - H).abs() < 1e-9 && (p.y.abs() - H).abs() < 1e-9
    };
    let top = |p: Point3| (p.z - TOP).abs() < 1e-9;
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, c) = (curve.point(interval.min()), curve.point(interval.max()));
                (corner(a) && top(c)) || (corner(c) && top(a))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The loft with the section's loop started at side `start`, run the other way with `cw`:
/// the four seams rounded 2 are Full clean (no sharp trim at the rails' exits through the
/// base rim), at the ball's own integral within the rounds' fit over their faces (at most a
/// half turn of the radius wide, on seams shorter than 25).
fn order_rounds_clean(start: usize, cw: bool) {
    let out = seamed(&lofted(start, cw));
    clean(&out);
    let v = vol(&out);
    let within = ROUND_FIT * PI * 2.0 * 25.0 * 4.0;
    assert!((v - DESIGN).abs() < within, "{v}, {within}");
}

/// The loft that leaves the square at 15 degrees and meets the circle freely (the lab's
/// `leave_first`): its seams rounded 2 are Full clean, at the ball's own integral.
#[test]
fn the_seams_of_a_loft_that_leaves_only_its_base_at_an_angle_round_clean() {
    let out = seamed(&lofted_by(NEW, 0, false, false, false));
    clean(&out);
    let v = vol(&out);
    assert!((v - LEAVES_FIRST).abs() < 1e-4, "{v}");
}

/// `loft` with its four seams rounded 2.
fn seamed(loft: &Brep) -> Brep {
    let s = seams(loft);
    assert_eq!(s.len(), 4);
    rounded(loft, s, 2.0)
}

/// `body` with `edges` rounded `r`.
fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    cx_run(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

/// `body` is one solid with nothing found and nothing left undecided at Full scope.
fn clean(body: &Brep) {
    let report = cx_run(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
}

// one test an order, so they run side by side (about 35 s each)
#[test]
fn the_loop_from_side_0_rounds_the_seams_clean() {
    order_rounds_clean(0, false);
}
#[test]
fn the_loop_from_side_1_rounds_the_seams_clean() {
    order_rounds_clean(1, false);
}
#[test]
fn the_loop_from_side_2_rounds_the_seams_clean() {
    order_rounds_clean(2, false);
}
#[test]
fn the_loop_from_side_3_rounds_the_seams_clean() {
    order_rounds_clean(3, false);
}
#[test]
fn the_reversed_loop_from_side_0_rounds_the_seams_clean() {
    order_rounds_clean(0, true);
}
#[test]
fn the_reversed_loop_from_side_1_rounds_the_seams_clean() {
    order_rounds_clean(1, true);
}
#[test]
fn the_reversed_loop_from_side_2_rounds_the_seams_clean() {
    order_rounds_clean(2, true);
}
#[test]
fn the_reversed_loop_from_side_3_rounds_the_seams_clean() {
    order_rounds_clean(3, true);
}

/// The edges of the base rim (all of each in `z = 0`).
fn base_rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (l, h) = (interval.min(), interval.max());
                [l, 0.5 * (l + h), h]
                    .iter()
                    .all(|&t| curve.point(t).z.abs() < 1e-7)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Row PF6129: the seams rounded 2 and then the base rim `BASE_LOST[i]`: a face for each of
/// its eight edges, Full clean, and off comes what the ball's own integral gives (module
/// docs), within the rounds' fit over their faces (at most a half turn of `r` wide, on a rim
/// shorter than the square's 80).
fn base_rounds_clean(i: usize) {
    let (r, lost) = BASE_LOST[i];
    base_rounds_to(&seamed(&saved(false)), r, lost);
}

/// `body`'s base rim rounded `r`: a face an edge, Full clean, and `lost` comes off.
fn base_rounds_to(body: &Brep, r: f64, lost: f64) {
    let rim = base_rim(body);
    let faces = body.faces().count() + rim.len();
    let out = rounded(body, rim, r);
    clean(&out);
    assert_eq!(out.faces().count(), faces);
    let (took, within) = (vol(body) - vol(&out), ROUND_FIT * PI * r * 80.0);
    assert!((took - lost).abs() < within, "{took} of {lost}, {within}");
}

#[test]
fn the_base_rim_after_the_seams_rounds_a_quarter() {
    base_rounds_clean(0);
}
#[test]
fn the_base_rim_after_the_seams_rounds_a_half() {
    base_rounds_clean(1);
}
#[test]
fn the_base_rim_after_the_seams_rounds_one() {
    base_rounds_clean(2);
}

/// Brett's design as drawn, its sides in two pieces: the seams rounded 2, then the base's
/// twelve edges rounded 1, a face an edge. The round of a half side ends at the side's middle in a
/// corner, and at one end of each corner's arc its last 0.145 mm was once a face of its own (row
/// `PF8683`); it is one face since a piece that ends at a corner shares its neighbour's net (row
/// `PF7705`, `geom/groups.rs`). 26 faces, as solidcore's.
#[test]
fn the_base_rim_of_the_loft_as_drawn_rounds_one() {
    let body = seamed(&saved(true));
    assert_eq!(base_rim(&body).len(), 12);
    base_rounds_to(&body, 1.0, DRAWN_LOST);
}

/// The same rounds on the loft that holds its angles, its sides whole: the lab's `seams_base`.
#[test]
fn the_base_rim_of_the_loft_that_holds_its_angles_rounds_one() {
    base_rounds_to(&seamed(&lofted(0, false)), 1.0, HELD_LOST[0]);
}

/// The design as drawn on that loft, the lab's `design_base`: a face an edge, none apart. The rim
/// loses what it does with the sides whole, and by the rule of a design saved before 2026-12-30
/// what it did then.
#[test]
fn the_base_rim_of_the_drawn_loft_that_holds_its_angles_rounds_one() {
    let before = (LeaveRule::AlongEnd, LoftRules::as_saved());
    for (rules, lost) in [(NEW, HELD_LOST[0]), (before, HELD_LOST[1])] {
        let body = seamed(&lofted_by(rules, 0, false, true, true));
        assert_eq!(base_rim(&body).len(), 12);
        base_rounds_to(&body, 1.0, lost);
    }
}
