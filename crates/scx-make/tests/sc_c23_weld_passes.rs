// Written for solidcorex. Apache-2.0.
//! More of SolidCraft's groove and sketch-path welds (#35311, PF6460): seams of rolled and folded
//! sheet, fillets on grooves, a drifting wall, a fillet's passes, and welds between parts read
//! back from a record. Closed forms and the full check, as in `sc_c23_groove_weld`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Path, PathFrame, Piece, Shape, Span, Turn, extrude, revolve, sweep};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::fill::{Channel, Contour, FillError, FillOptions, fill};
use scx_planar::{Region, Segment};
use scx_record::{Limits, decode, encode, read_text, write_text};

use crate::sc_c23_groove_weld::{
    LONG, P, Step, along, filled, flush, joined, moments, moved, near, pappus, plate, polygon,
    polygon_ccw, pt, run, segment, solid, straight, tan, turned, united, volume, wall,
};

fn region(sides: Vec<Segment>) -> Region {
    Region::new(sides, vec![], Document::default().resolution()).unwrap()
}

/// The lines through `points` in turn, open.
fn lines(points: &[P]) -> Vec<Segment> {
    points
        .windows(2)
        .map(|w| Segment::line(pt(w[0]), pt(w[1])))
        .collect()
}

// ---- seams of sheet --------------------------------------------------------------------

/// `a_butt_weld_on_a_rolled_tube_s_seam_is_not_taken_for_a_notched_corner`: a square tube 40 wide
/// of 2 sheet, its ends 1 apart outside and 0.96 inside; the weld closes it.
#[test]
fn a_square_rolled_tube_s_seam_is_closed_by_its_weld() {
    let tube = plate(&[
        (0.5, -20.0),
        (20.0, -20.0),
        (20.0, 20.0),
        (-20.0, 20.0),
        (-20.0, -20.0),
        (-0.5, -20.0),
        (-0.48, -18.0),
        (-18.0, -18.0),
        (-18.0, 18.0),
        (18.0, 18.0),
        (18.0, -18.0),
        (0.48, -18.0),
    ]);
    let left = wall(&[(0.5, -20.0), (0.48, -18.0)]);
    let right = wall(&[(-0.5, -20.0), (-0.48, -18.0)]);
    let section = filled(left, right, (0.0, -1.0), Contour::Flat, None);
    let weld = straight(&section, 0.0, LONG);
    solid(&weld, 1.96 * LONG, "the slit");
    let all = joined(&tube, &weld, BooleanOp::Union);
    solid(&all, (1600.0 - 1296.0) * LONG, "the closed tube");
    assert_eq!(all.faces().len(), 10, "the closed tube");
}

/// `a_butt_weld_on_a_round_rolled_tube_s_seam_fills_the_slit`: radius 32 outside and 30 inside, the
/// ends 1.066 and 1 apart. The weld is flat on its chords, so the closed tube is the ring less
/// the outer chord's segment and with the inner one's.
#[test]
fn a_round_rolled_tube_s_seam_is_closed_by_its_weld() {
    let (h, k) = (0.533f64, 0.5f64);
    let (xo, xi) = ((32.0f64 * 32.0 - h * h).sqrt(), (900.0 - k * k).sqrt());
    let o = pt((0.0, 0.0));
    let arc = |a: P, b: P, s: Sense| Segment::arc(o, pt(a), pt(b), s);
    let tube = straight(
        &region(vec![
            arc((xo, h), (-32.0, 0.0), Sense::Forward),
            arc((-32.0, 0.0), (xo, -h), Sense::Forward),
            Segment::line(pt((xo, -h)), pt((xi, -k))),
            arc((xi, -k), (-30.0, 0.0), Sense::Reversed),
            arc((-30.0, 0.0), (xi, k), Sense::Reversed),
            Segment::line(pt((xi, k)), pt((xo, h))),
        ]),
        0.0,
        LONG,
    );
    let (left, right) = (wall(&[(xo, h), (xi, k)]), wall(&[(xo, -h), (xi, -k)]));
    let section = filled(left, right, (1.0, 0.0), Contour::Flat, None);
    let weld = straight(&section, 0.0, LONG);
    solid(&weld, (h + k) * (xo - xi) * LONG, "the slit");
    let ring = PI * (1024.0 - 900.0) - segment(2.0 * h, 32.0 - xo) + segment(1.0, 30.0 - xi);
    let all = joined(&tube, &weld, BooleanOp::Union);
    solid(&all, ring * LONG, "the closed tube");
}

/// `a_square_butt_weld_on_a_box_s_mitre_fills_the_slit`: two flanges of 2 sheet, 13 wide, their
/// mitred ends 0.1 apart; with the slit filled they are one L.
#[test]
fn a_mitre_s_slit_is_filled_into_one_l() {
    let e = 0.05 * 2f64.sqrt();
    let a = polygon(&[(e, 0.0), (40.0, 0.0), (40.0, 13.0), (13.0 + e, 13.0)]);
    let b = polygon(&[(0.0, e), (13.0, 13.0 + e), (13.0, 40.0), (0.0, 40.0)]);
    let slit = polygon(&[
        (0.0, 0.0),
        (e, 0.0),
        (13.0 + e, 13.0),
        (13.0, 13.0),
        (13.0, 13.0 + e),
        (0.0, e),
    ]);
    let [a, b, slit] = [a, b, slit].map(|r| straight(&r, 0.0, 2.0));
    solid(&slit, 26.0 * e * 2.0, "the slit");
    let all = united(&[&a, &slit, &b]);
    solid(&all, (2.0 * 520.0 - 169.0) * 2.0, "one L");
    assert_eq!(all.faces().len(), 8, "one L");
}

/// A channel's section: 60 wide, 40 high, of 2 sheet bent round 3 outside and 1 inside.
fn channel() -> Region {
    let arc = |c: P, a: P, b: P, s: Sense| Segment::arc(pt(c), pt(a), pt(b), s);
    let mut s = lines(&[(3.0, 0.0), (57.0, 0.0)]);
    s.push(arc((57.0, 3.0), (57.0, 0.0), (60.0, 3.0), Sense::Forward));
    s.extend(lines(&[
        (60.0, 3.0),
        (60.0, 40.0),
        (58.0, 40.0),
        (58.0, 3.0),
    ]));
    s.push(arc((57.0, 3.0), (58.0, 3.0), (57.0, 2.0), Sense::Reversed));
    s.extend(lines(&[(57.0, 2.0), (3.0, 2.0)]));
    s.push(arc((3.0, 3.0), (3.0, 2.0), (2.0, 3.0), Sense::Reversed));
    s.extend(lines(&[(2.0, 3.0), (2.0, 40.0), (0.0, 40.0), (0.0, 3.0)]));
    s.push(arc((3.0, 3.0), (0.0, 3.0), (3.0, 0.0), Sense::Forward));
    region(s)
}

/// `a_butt_weld_between_two_channels_end_to_end_runs_round_their_bends` and
/// `a_butt_weld_between_two_channels_lips_fills_the_gap_whatever_order_their_faces_come_in`: the
/// channel's own section 1 long between two of them; and two channels lip to lip, 0.2 apart.
#[test]
fn channels_end_to_end_and_lip_to_lip_are_welded_into_one() {
    let area = 2.0 * 2.0 * 37.0 + 2.0 * 54.0 + 4.0 * PI;
    let section = channel();
    near(section.area(), area, "the channel's section");
    let [a, weld, b] =
        [(0.0, 60.0), (60.0, 61.0), (61.0, 121.0)].map(|(from, to)| straight(&section, from, to));
    let all = united(&[&a, &weld, &b]);
    solid(&all, area * 121.0, "end to end");
    assert_eq!(all.faces().len(), 14, "one channel");

    let lower = straight(&section, 0.0, LONG);
    let over = Affine::rotation(Point3::new(30.0, 40.1, 0.0), Vec3::Z, PI).unwrap();
    let upper = moved(&lower, &over);
    // each bead's wall on the left, seen from outside the box, then the one on the right
    let bead = |toe: f64, root: f64, left: f64, right: f64| {
        let lip = |y: f64| wall(&[(toe, y), (root, y)]);
        let out = ((toe - root).signum(), 0.0);
        let section = filled(lip(left), lip(right), out, Contour::Flat, None);
        straight(&section, 0.0, LONG)
    };
    let (l, r) = (bead(0.0, 2.0, 40.0, 40.2), bead(60.0, 58.0, 40.2, 40.0));
    solid(&l, 0.4 * LONG, "a lip's bead");
    solid(&r, 0.4 * LONG, "a lip's bead");
    let all = united(&[&lower, &l, &upper, &r]);
    solid(&all, (2.0 * area + 0.8) * LONG, "lip to lip");
    assert_eq!(all.faces().len(), 18, "one closed box");
}

// ---- marks, ends, fillets on grooves ---------------------------------------------------

/// `square_ends_touching_with_a_step_are_no_groove_their_mark_following_it` and
/// `butt_plates_offset_misaligned_keep_both_seam_marks`: touching plates 6 thick, one 1 lower, and
/// the marks 6 wide and 0.2 high on both sides, each with the triangle its 45 degree slope adds.
#[test]
fn a_mark_over_a_step_adds_the_slope_s_triangle() {
    let left = plate(&[(-40.0, -6.0), (0.0, -6.0), (0.0, 0.0), (-40.0, 0.0)]);
    let right = plate(&[(0.0, -7.0), (40.0, -7.0), (40.0, -1.0), (0.0, -1.0)]);
    let over = [
        (-3.0, 0.0),
        (0.0, 0.0),
        (0.0, -1.0),
        (3.0, -1.0),
        (3.0, -0.8),
        (1.0, -0.8),
        (0.0, 0.2),
        (-3.0, 0.2),
    ];
    // the other side's is the same turned half round the wall's middle, (0, -3.5)
    let under = over.map(|(x, y)| (-x, -7.0 - y));
    near(moments(&over).0, 1.7, "the mark's section");
    let (over, under) = (plate(&over), plate(&under));
    solid(&over, 1.7 * LONG, "the mark");
    let all = united(&[&left, &over, &right, &under]);
    solid(&all, (480.0 + 3.4) * LONG, "the marked plates");
}

/// `plate_ends_not_square_to_the_joint_give_the_stretch_where_the_groove_is_whole` and
/// `a_plate_with_one_end_square_reads_its_section_from_that_end`: a plate whose ends lean 30
/// degrees, welded where its wall is whole.
#[test]
fn a_plate_with_leaning_ends_is_welded_where_its_wall_is_whole() {
    let lean = 8.0 * tan(30.0);
    let left = plate(&[(-40.0, -8.0), (-0.5, -8.0), (-0.5, 0.0), (-40.0, 0.0)]);
    // the frame's normal is the world's x, its x the world's y and so its y the world's z
    let side = Frame::new(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(39.5));
    let section = flush(&[(-0.5, 0.0), (-0.5, -8.0)], &[(0.5, 0.0), (0.5, -8.0)]);
    for near_end in [0.0, lean] {
        let wall = [
            (-8.0, lean),
            (0.0, 0.0),
            (0.0, LONG),
            (-8.0, LONG - near_end),
        ];
        let right = run(|cx| extrude(&polygon_ccw(&wall), &side, span, cx))
            .unwrap()
            .body;
        let (from, to) = (lean, LONG - near_end);
        let weld = straight(&section, from, to);
        solid(&weld, 8.0 * (to - from), "the stretch");
        let all = united(&[&left, &weld, &right]);
        let want = 39.5 * 8.0 * LONG + 8.0 * (to - from) + moments(&wall).0 * 39.5;
        solid(&all, want, "the plates welded over the stretch");
    }
}

/// `a_gap_that_steps_along_the_joint_is_refused_with_its_two_stretches_each_of_which_builds` and
/// `a_square_end_read_in_two_pieces_still_gives_the_wall_its_section`: a gap of 1 to the middle and
/// 2 from there on, a weld in each; and a wall whose end is two edges in line. Both fill to a block.
#[test]
fn a_stepped_gap_and_a_split_end_are_welded_into_a_block() {
    let left = plate(&[(-40.0, -8.0), (-0.5, -8.0), (-0.5, 0.0), (-40.0, 0.0)]);
    let to = |x: f64| polygon(&[(x, -8.0), (40.0, -8.0), (40.0, 0.0), (x, 0.0)]);
    let half = LONG / 2.0;
    let right = joined(
        &straight(&to(0.5), 0.0, half),
        &straight(&to(1.5), half, LONG),
        BooleanOp::Union,
    );
    let bead = |x: f64, from: f64, to: f64| {
        let section = flush(&[(-0.5, 0.0), (-0.5, -8.0)], &[(x, 0.0), (x, -8.0)]);
        straight(&section, from, to)
    };
    let (one, two) = (bead(0.5, 0.0, half), bead(1.5, half, LONG));
    solid(&one, 8.0 * half, "the gap of 1");
    solid(&two, 16.0 * half, "the gap of 2");
    let block = |all: Brep, what: &str| {
        solid(&all, 640.0 * LONG, what);
        assert_eq!(all.faces().len(), 6, "{what}");
    };
    block(united(&[&left, &one, &right, &two]), "a stepped gap");
    // the frame's normal is the world's x, its x the world's y and so its y the world's z
    let side = Frame::new(Point3::new(0.5, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(39.5));
    let split = polygon_ccw(&[
        (-8.0, 0.0),
        (-4.0, 0.0),
        (0.0, 0.0),
        (0.0, LONG),
        (-8.0, LONG),
    ]);
    let right = run(|cx| extrude(&split, &side, span, cx)).unwrap().body;
    block(
        united(&[&left, &bead(0.5, 0.0, LONG), &right]),
        "a split end",
    );
}

/// `a_bevel_groove_with_an_added_fillet_builds_the_fillet_on_it_addedfillet`,
/// `a_fillet_on_both_sides_of_a_k_bevelled_t_sits_on_each_groove` and
/// `a_stem_flush_with_a_chamfered_edge_of_its_through_plate_is_filled`: fillets of throat 5 on the
/// bevels under a stem 12 thick, and a bevel at the edge of a chamfered plate.
#[test]
fn fillets_sit_on_the_bevels_under_a_stem() {
    let leg = 5.0 * 2f64.sqrt();
    let base = plate(&[(-40.0, -12.0), (52.0, -12.0), (52.0, 0.0), (-40.0, 0.0)]);
    // one bevel, 10 in and 11.9 up, its groove and its fillet one bead
    let up = 11.917_535_9;
    let stem = plate(&[
        (10.0, 0.0),
        (12.0, 0.0),
        (12.0, 60.0),
        (0.0, 60.0),
        (0.0, up),
    ]);
    let bead = plate(&[(-leg, 0.0), (10.0, 0.0), (0.0, up), (0.0, leg)]);
    let one = 5.0 * up + 25.0;
    solid(&bead, one * LONG, "the groove and its fillet");
    let whole = 92.0 * 12.0 + 720.0;
    let all = united(&[&base, &bead, &stem]);
    solid(&all, (whole + 25.0) * LONG, "one bevel");
    // a K: a root face from 5 to 7, bevels up to 6, a groove bead and a fillet on each side
    let stem = plate(&[
        (5.0, 0.0),
        (7.0, 0.0),
        (12.0, 6.0),
        (12.0, 60.0),
        (0.0, 60.0),
        (0.0, 6.0),
    ]);
    let grooves = [
        plate(&[(7.0, 0.0), (12.0, 0.0), (12.0, 6.0)]),
        plate(&[(0.0, 0.0), (5.0, 0.0), (0.0, 6.0)]),
    ];
    let fillets = [
        plate(&[(12.0, 0.0), (12.0 + leg, 0.0), (12.0, leg)]),
        plate(&[(-leg, 0.0), (0.0, 0.0), (0.0, leg)]),
    ];
    for f in &fillets {
        solid(f, 25.0 * LONG, "a fillet");
    }
    let all = united(&[
        &base,
        &stem,
        &grooves[0],
        &grooves[1],
        &fillets[0],
        &fillets[1],
    ]);
    solid(&all, (whole + 50.0) * LONG, "a K");
    // the plate's top ends under the stem's side in a chamfer
    let base = plate(&[(-8.0, -8.0), (40.0, -8.0), (40.0, 0.0), (0.0, 0.0)]);
    let stem = plate(&[
        (6.0, 0.0),
        (14.0, 0.0),
        (14.0, 60.0),
        (0.0, 60.0),
        (0.0, 6.0),
    ]);
    let bead = plate(&[(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)]);
    for order in [[&base, &bead, &stem], [&stem, &bead, &base]] {
        solid(&united(&order), (352.0 + 840.0) * LONG, "at a chamfer");
    }
}

/// `convex_and_concave_faces_add_and_take_their_segment`, concave: legs of 6 with a face 1 deep.
#[test]
fn a_concave_face_takes_its_segment() {
    let h = 0.5f64.sqrt();
    let concave = Contour::Concave { depth: 1.0 };
    let (left, right) = ([(0.0, 6.0), (0.0, 0.0)], [(6.0, 0.0), (0.0, 0.0)]);
    let section = filled(wall(&left), wall(&right), (h, h), concave, None);
    let want = 18.0 - segment(72f64.sqrt(), 1.0);
    solid(&straight(&section, 0.0, LONG), want * LONG, "concave");
}

/// `a_concave_face_too_deep_is_refused_with_the_depth_that_builds` and
/// `a_fill_the_groove_cannot_take_is_refused_with_the_size_that_builds`: between legs of 6 the
/// deepest arc is the one tangent to them at the toes, `(c / 2) tan 22.5`; in a Y groove a depth of
/// 50 is refused too. Both refusals name a depth, and it builds.
#[test]
fn a_concave_face_too_deep_is_refused_with_the_depth_that_builds() {
    let h = 0.5f64.sqrt();
    let top = 0.5 + 7.0 * tan(30.0);
    let side = |x: f64| wall(&[(x * top, 0.0), (x * 0.5, -7.0), (x * 0.5, -8.0)]);
    let legs = [
        wall(&[(0.0, 6.0), (0.0, 0.0)]),
        wall(&[(6.0, 0.0), (0.0, 0.0)]),
    ];
    let cases = [
        (legs, (h, h), 2.0, 18.0, 72f64.sqrt()),
        (
            [side(-1.0), side(1.0)],
            (0.0, 1.0),
            50.0,
            8.0 + 49.0 * tan(30.0),
            2.0 * top,
        ),
    ];
    for (i, ([left, right], out, deep, area, chord)) in cases.into_iter().enumerate() {
        let channel = Channel {
            left: left.clone(),
            right: right.clone(),
            depth_normal: Some(Vec2::new(out.0, out.1)),
        };
        let options = FillOptions {
            face: Contour::Concave { depth: deep },
            second_face: None,
            depth: None,
            run_out: None,
        };
        let Err(FillError::Refused { fit: Some(fit), .. }) =
            fill(&channel, &options, Document::default().resolution())
        else {
            panic!("a face {deep} deep")
        };
        if i == 0 {
            let touch = chord / 2.0 * tan(22.5);
            assert!(fit <= touch + 1e-9 && fit > touch - 0.01, "{fit}, {touch}");
        }
        let section = filled(left, right, out, Contour::Concave { depth: fit }, None);
        let want = area - segment(chord, fit);
        assert!(
            (section.area() - want).abs() < 1e-6 * area,
            "{fit}: {}",
            section.area()
        );
        let bead = straight(&section, 0.0, LONG);
        solid(&bead, section.area() * LONG, "as deep as it goes");
    }
}

/// `a_wall_drifting_past_the_tolerance_is_lofted_end_to_end_with_a_notice`: a Y groove whose right
/// wall drifts 4 over the 120. The section grows evenly, so the volume is the middle one's.
#[test]
fn a_drifting_wall_s_weld_is_lofted_from_end_to_end() {
    let top = 0.5 + 7.0 * tan(30.0);
    let at = |z: f64, poly: &[P]| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let mut closed = poly.to_vec();
        closed.push(poly[0]);
        Section::new(frame, lines(&closed))
    };
    let lofted = |a: &[P], b: &[P]| {
        run(|cx| {
            loft(
                &[at(0.0, a), at(LONG, b)],
                &Loft::new(LoftRules::as_saved()),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let weld = |s: f64| {
        [
            (-top, 0.0),
            (-0.5, -7.0),
            (-0.5, -8.0),
            (0.5 + s, -8.0),
            (0.5 + s, -7.0),
            (top + s, 0.0),
        ]
    };
    let right = |s: f64| {
        [
            (top + s, 0.0),
            (0.5 + s, -7.0),
            (0.5 + s, -8.0),
            (40.0, -8.0),
            (40.0, 0.0),
        ]
    };
    let left = plate(&[
        (-40.0, 0.0),
        (-40.0, -8.0),
        (-0.5, -8.0),
        (-0.5, -7.0),
        (-top, 0.0),
    ]);
    let bead = lofted(&weld(0.0), &weld(4.0));
    solid(&bead, moments(&weld(2.0)).0 * LONG, "the lofted weld");
    let all = united(&[&left, &bead, &lofted(&right(0.0), &right(4.0))]);
    solid(&all, 640.0 * LONG, "the plates and the lofted weld");
}

/// `a_butt_weld_between_a_pipe_and_an_elbow_marks_the_seam_round_it_pipeelbowbutt`: a pipe on the
/// end of an elbow turned about the bend, and the flat mark round the seam, 3.9 wide and 0.2 high.
#[test]
fn a_pipe_and_an_elbow_are_one_and_their_mark_is_a_ring() {
    let ring = |x: f64| {
        let circle = |r: f64| Segment::circle(pt((x, 0.0)), r, Sense::Forward);
        let res = Document::default().resolution();
        Region::new(vec![circle(30.15)], vec![vec![circle(26.25)]], res).unwrap()
    };
    let q = FRAC_PI_2;
    let pipe = straight(&ring(76.2), 0.0, 60.0);
    // turning about y takes the ring at x = 76.2 towards -z
    let turn = Turn::Partial { from: 0.0, to: q };
    let elbow = run(|cx| revolve(&ring(76.2), &Frame::WORLD, turn, cx))
        .unwrap()
        .body;
    let area = PI * (30.15 * 30.15 - 26.25 * 26.25);
    solid(&elbow, area * 76.2 * q, "the elbow");
    let all = joined(&pipe, &elbow, BooleanOp::Union);
    solid(&all, area * (60.0 + 76.2 * q), "pipe and elbow");
    let w = 1.95;
    let mark = [(30.15, -w), (30.35, -w), (30.35, w), (30.15, w)];
    solid(
        &turned(&polygon(&mark)),
        2.0 * PI * 30.25 * 0.78,
        "the mark",
    );
}

// ---- a fillet's passes -----------------------------------------------------------------

/// A fillet of legs 12, its corner at the origin.
const BEAD: [P; 3] = [(0.0, 0.0), (12.0, 0.0), (0.0, 12.0)];

/// Its root pass, legs 6, and the two of the layer over it, parted on the bisector.
fn passes() -> [Vec<P>; 3] {
    [
        vec![(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)],
        vec![(6.0, 0.0), (12.0, 0.0), (6.0, 6.0), (3.0, 3.0)],
        vec![(0.0, 6.0), (3.0, 3.0), (6.0, 6.0), (0.0, 12.0)],
    ]
}

/// The passes are sound, add up to the bead and unite into it.
fn add_up(laid: &[Brep], areas: &[f64], bead: &Brep, what: &str) {
    let mut total = 0.0;
    for (pass, &want) in laid.iter().zip(areas) {
        solid(pass, want, what);
        total += want;
    }
    near(total, volume(bead), what);
    solid(&united(&laid.iter().collect::<Vec<_>>()), total, what);
}

/// `a_straight_fillet_past_the_single_pass_size_is_laid_in_passes` and
/// `fillets_in_lengths_on_both_sides_or_round_a_rod_are_laid_in_passes`: legs 12 laid 1, 2, cut out
/// of the bead along a line and round a rod of radius 10.
#[test]
fn a_fillet_s_passes_cut_from_its_bead_add_up_to_it() {
    let root = [(-5.0, -5.0), (11.0, -5.0), (-5.0, 11.0)];
    let low = [(-5.0, -5.0), (20.0, -5.0), (20.0, 20.0)];
    let out = |poly: &[P], r: f64| poly.iter().map(|p| (p.0 + r, p.1)).collect::<Vec<P>>();
    for round in [false, true] {
        let what = if round { "round a rod" } else { "along a line" };
        let body = |poly: &[P]| {
            if round {
                turned(&polygon(&out(poly, 10.0)))
            } else {
                plate(poly)
            }
        };
        let (bead, root, low) = (body(&BEAD), body(&root), body(&low));
        let rest = joined(&bead, &root, BooleanOp::Subtract);
        let laid = [
            joined(&bead, &root, BooleanOp::Intersect),
            joined(&rest, &low, BooleanOp::Intersect),
            joined(&rest, &low, BooleanOp::Subtract),
        ];
        let want = passes().map(|p| {
            if round {
                pappus(&out(&p, 10.0))
            } else {
                moments(&p).0 * LONG
            }
        });
        add_up(&laid, &want, &bead, what);
    }
}

/// `a_fillet_all_around_a_foot_with_its_corners_wrapped_is_laid_in_passes` and
/// `a_fillet_along_an_open_curved_run_is_laid_in_passes_swept_along_it`: the passes swept outside a
/// foot of sides 14 and corners of radius 3, all round it, and round one corner and on by 14.
#[test]
fn a_fillet_s_passes_swept_round_a_foot_add_up_to_its_bead() {
    let q = FRAC_PI_2;
    let corner = Step::Arc(3.0, q);
    let (half, side) = (Step::Line(7.0), Step::Line(14.0));
    let foot = [half, corner, side, corner, side, corner, side, corner, half];
    let runs: [(&str, &[Step], f64, f64); 2] = [
        ("all round", &foot, 56.0, 4.0 * q),
        ("round a corner", &[corner, side], 14.0, q),
    ];
    for (what, steps, length, turn) in runs {
        // outside a loop run to the left is on the right of it
        let swept = |poly: &[P]| {
            let laid: Vec<P> = poly.iter().map(|p| (-p.0, p.1)).collect();
            along(&polygon_ccw(&laid), steps)
        };
        let want = |poly: &[P]| {
            let (area, c) = moments(poly);
            area * (length + (3.0 + c.0) * turn)
        };
        let bead = swept(&BEAD);
        solid(&bead, want(&BEAD), what);
        let laid = passes().map(|p| swept(&p));
        add_up(&laid, &passes().map(|p| want(&p)), &bead, what);
    }
}

/// `a_fillet_with_tapered_or_rounded_ends_is_laid_in_passes_cut_to_its_ends`, tapered: a ramp at 45
/// degrees through the root's end takes the area times its centroid's way out of the root.
#[test]
fn a_tapered_fillet_s_passes_end_as_the_bead_does() {
    let h = 0.5f64.sqrt();
    // across the bead: x out of the root along the bisector, y the world's z
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(h, -h, 0.0), Vec3::new(h, h, 0.0)).unwrap();
    let span = Span::new(Length::from_mm(-30.0), Length::from_mm(30.0));
    let ramps = [
        [(-5.0, -10.0), (20.0, -10.0), (20.0, 20.0), (-5.0, -5.0)],
        [(-5.0, 105.0), (20.0, 80.0), (20.0, 110.0), (-5.0, 110.0)],
    ]
    .map(|r| {
        run(|cx| extrude(&polygon(&r), &frame, span, cx))
            .unwrap()
            .body
    });
    let ended = |poly: &[P]| {
        let whole = straight(&polygon(poly), 0.0, 100.0);
        let one = joined(&whole, &ramps[0], BooleanOp::Subtract);
        joined(&one, &ramps[1], BooleanOp::Subtract)
    };
    let want = |poly: &[P]| {
        let (area, c) = moments(poly);
        area * (100.0 - 2.0 * (c.0 + c.1) * h)
    };
    let bead = ended(&BEAD);
    solid(&bead, want(&BEAD), "the tapered bead");
    let laid = passes().map(|p| ended(&p));
    add_up(&laid, &passes().map(|p| want(&p)), &bead, "tapered");
}

/// `a_fillet_with_tapered_or_rounded_ends_is_laid_in_passes_cut_to_its_ends`, rounded: each end a
/// quarter turn down over a leg's length, `z = 12 (1 - sqrt(1 - (d / h)^2))` at `d` out of the root
/// of a face `h` out. SolidCraft draws this bead whole, its kernel not cutting the passes.
///
/// `2 d dd` of section lies `d` out, so the ends take `24 h^2 (t^2 + 2 ((1 - t^2)^1.5 - 1) / 3)` off
/// what lies within `t h`: a third of 24 times the area of the bead, and the two passes of the
/// second layer share alike what the root pass leaves.
#[test]
fn a_rounded_fillet_s_passes_end_as_the_bead_does() {
    let (leg, long) = (12.0, 100.0);
    let r = 0.5f64.sqrt();
    let h = leg * r;
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(r, -r, 0.0), Vec3::new(r, r, 0.0)).unwrap();
    let span = Span::new(Length::from_mm(-30.0), Length::from_mm(30.0));
    // x out of the root along the bisector, y the world's z; a quarter ellipse is a rational
    // quadratic of middle weight sqrt(1/2)
    let end = |from: P, apex: P, to: P| Segment::conic(pt(from), pt(apex), pt(to), r).unwrap();
    let side = region(vec![
        end((0.0, 0.0), (h, 0.0), (h, leg)),
        Segment::line(pt((h, leg)), pt((h, long - leg))),
        end((h, long - leg), (h, long), (0.0, long)),
        Segment::line(pt((0.0, long)), pt((0.0, 0.0))),
    ]);
    let rounded = run(|cx| extrude(&side, &frame, span, cx)).unwrap().body;
    let wedge = straight(
        &polygon(&[(0.0, 0.0), (20.0, 0.0), (0.0, 20.0)]),
        -5.0,
        105.0,
    );
    let bead = joined(&rounded, &wedge, BooleanOp::Intersect);
    let within = |t: f64| {
        let ends = t * t + 2.0 * ((1.0 - t * t) * (1.0 - t * t).sqrt() - 1.0) / 3.0;
        h * h * (t * t * long - 2.0 * leg * ends)
    };
    solid(&bead, within(1.0), "the rounded bead");
    let tool = |poly: &[P]| straight(&polygon(poly), -5.0, 105.0);
    let root = tool(&[(-5.0, -5.0), (11.0, -5.0), (-5.0, 11.0)]);
    let low = tool(&[(-5.0, -5.0), (20.0, -5.0), (20.0, 20.0)]);
    let rest = joined(&bead, &root, BooleanOp::Subtract);
    let laid = [
        joined(&bead, &root, BooleanOp::Intersect),
        joined(&rest, &low, BooleanOp::Intersect),
        joined(&rest, &low, BooleanOp::Subtract),
    ];
    let second = (within(1.0) - within(0.5)) / 2.0;
    add_up(&laid, &[within(0.5), second, second], &bead, "rounded");
}

// ---- out of the plane, and read back ---------------------------------------------------

/// `a_3d_corner_out_of_the_section_s_plane_is_carried_round_with_a_notice`, turning up, and
/// `along_a_3d_arc_in_a_tilted_plane_the_weld_is_its_section_turned`: legs of 6 inside a bend out of
/// the sketch's plane overlap by 72; round an arc of 50 about a tilted axis, Pappus.
#[test]
fn a_fillet_turns_up_out_of_its_plane_and_round_a_tilted_arc() {
    let section = polygon(&[(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)]);
    let swept = |frame: &Frame, pieces: &[Piece]| {
        let path = Path::new(pieces, Document::default().resolution()).unwrap();
        run(|cx| sweep(&section, frame, &path, &PathFrame::Shaped(Shape::PLAIN), cx))
            .unwrap()
            .body
    };
    let corner = Point3::new(30.0, 0.0, 0.0);
    let up = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: corner,
        },
        Piece::Line {
            from: corner,
            to: Point3::new(30.0, 0.0, 20.0),
        },
    ];
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    solid(&swept(&frame, &up), 18.0 * 50.0 - 72.0, "turning up");
    let (centre, axis) = (Point3::new(5.0, 6.0, 7.0), Vec3::new(0.6, 0.0, 0.8));
    let start = centre + Vec3::new(0.0, 50.0, 0.0);
    let arc = [Piece::Arc {
        centre,
        axis: axis.normalized().unwrap(),
        start,
        angle: FRAC_PI_2,
    }];
    // off along axis x radius, the section's x towards the centre and its y along the axis
    let way = Vec3::new(-0.8, 0.0, 0.6);
    let frame = Frame::new(start, way, Vec3::new(0.0, -1.0, 0.0)).unwrap();
    solid(
        &swept(&frame, &arc),
        18.0 * 48.0 * FRAC_PI_2,
        "a tilted arc",
    );
}

/// `a_smooth_path_s_solid_has_a_face_a_side`, a round face: a quarter disc of 6, its centroid
/// `8 / pi` in, along a line, a quarter turn of 50 and a line, and round a whole circle.
#[test]
fn a_quarter_disc_follows_a_smooth_path_and_a_ring() {
    let o = (0.0, 0.0);
    let section = region(vec![
        Segment::line(pt(o), pt((6.0, 0.0))),
        Segment::arc(pt(o), pt((6.0, 0.0)), pt((0.0, 6.0)), Sense::Forward),
        Segment::line(pt((0.0, 6.0)), pt(o)),
    ]);
    let (area, r, q) = (9.0 * PI, 50.0 - 8.0 / PI, FRAC_PI_2);
    let steps = [Step::Line(50.0), Step::Arc(50.0, q), Step::Line(50.0)];
    solid(&along(&section, &steps), area * (100.0 + r * q), "open");
    let ring = along(&section, &[Step::Arc(50.0, 2.0 * PI)]);
    solid(&ring, area * r * 2.0 * PI, "a ring");
}

/// `a_length_of_a_path_and_shaped_ends_build_as_on_parts`, a tapered end on an arc: a fillet of legs
/// 6 inside an arc of 50 grows from a twentieth of its size to all of it over a leg's length, its
/// root on the arc, and runs on. A section of size `k` sweeps `18 k^2 (50 - 2 k)` a radian.
/// (A straight one's ends are `a_tapered_fillet_s_passes_...` and `a_rounded_fillet_s_passes_...`.)
#[test]
fn a_fillet_tapers_in_along_an_arc() {
    let (floor, over) = (0.05, 6.0 / 50.0);
    let at = |t: f64| {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        let out = Vec3::new(c, s, 0.0);
        let way = Vec3::new(-s, c, 0.0);
        Frame::new(Point3::ORIGIN + out * 50.0, way, -out).unwrap()
    };
    let legs = |k: f64| [(0.0, 0.0), (6.0 * k, 0.0), (0.0, 6.0 * k), (0.0, 0.0)];
    let sections: Vec<Section> = (0..10)
        .map(|i| f64::from(i) / 9.0)
        .map(|u| Section::new(at(over * u), lines(&legs(floor + (1.0 - floor) * u))))
        .collect();
    let end = run(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body;
    let arc = [Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start: at(over).origin(),
        angle: FRAC_PI_2 - over,
    }];
    let path = Path::new(&arc, Document::default().resolution()).unwrap();
    let section = polygon(&legs(1.0)[..3]);
    let rest = run(|cx| {
        let how = PathFrame::Shaped(Shape::PLAIN);
        sweep(&section, &at(over), &path, &how, cx)
    })
    .unwrap()
    .body;
    // the means of k^2 and k^3 over the end
    let cube = floor * floor * floor;
    let squares = (1.0 - cube) / (3.0 * (1.0 - floor));
    let cubes = (1.0 - cube * floor) / (4.0 * (1.0 - floor));
    let want = 18.0 * (over * (50.0 * squares - 2.0 * cubes) + 48.0 * (FRAC_PI_2 - over));
    let all = joined(&end, &rest, BooleanOp::Union);
    let got = volume(&all);
    assert!((got - want).abs() <= 1e-6 * want, "got {got}, want {want}");
    solid(&all, got, "a tapered end on an arc");
}

/// `body` written and read, by the binary record and by the text one.
fn read_back(body: &Brep) -> Brep {
    let doc = Document::default();
    let bytes = encode(body).unwrap();
    let back = decode(&bytes, &doc, Limits::DEFAULT).unwrap();
    let text = write_text(&back).unwrap();
    let again = read_text(&text, &doc, Limits::DEFAULT).unwrap();
    assert_eq!(encode(&again).unwrap(), bytes, "the record is its own");
    again
}

/// `a_groove_on_a_backing_strip_follows_its_three_parts_read_back`,
/// `a_groove_s_passes_build_from_its_record`, `a_flare_v_groove_weld_builds_from_its_record`'s way
/// and `a_groove_weld_follows_its_parts_when_they_move`: parts and welds moved, written and read are
/// the same volume, sound, and join as the ones they were.
#[test]
fn welds_and_parts_read_back_from_a_record_join_as_they_did() {
    let turn = Affine::rotation(
        Point3::new(10.0, -5.0, 3.0),
        Vec3::new(1.0, 2.0, 3.0),
        37f64.to_radians(),
    )
    .unwrap();
    let by = Affine::translation(Vec3::new(1.0, 1.0, 1.0)) * turn;
    let square = flush(&[(-0.5, 0.0), (-0.5, -8.0)], &[(0.5, 0.0), (0.5, -8.0)]);
    let strip = [(-10.0, -13.0), (10.0, -13.0), (10.0, -8.0), (-10.0, -8.0)];
    let mut laid = vec![plate(&[
        (-20.0, -2.0),
        (30.0, -2.0),
        (30.0, 0.0),
        (-20.0, 0.0),
    ])];
    laid.extend(passes().map(|p| plate(&p)));
    let tubes = [
        [(40.0, -40.0), (48.0, -40.0), (48.0, -1.0), (40.0, -1.0)],
        [(40.0, -1.0), (48.0, -1.0), (48.0, 1.0), (40.0, 1.0)],
        [(40.0, 1.0), (48.0, 1.0), (48.0, 40.0), (40.0, 40.0)],
    ];
    let sets = [
        (
            "on a strip",
            vec![
                plate(&[(-40.0, -8.0), (-0.5, -8.0), (-0.5, 0.0), (-40.0, 0.0)]),
                plate(&[(0.5, -8.0), (40.0, -8.0), (40.0, 0.0), (0.5, 0.0)]),
                straight(&square, 0.0, LONG),
                plate(&strip),
            ],
            740.0 * LONG,
        ),
        ("passes on a plate", laid, (100.0 + 72.0) * LONG),
        (
            "tubes",
            tubes.map(|p| turned(&polygon(&p))).to_vec(),
            PI * (48.0 * 48.0 - 1600.0) * 80.0,
        ),
    ];
    for (what, bodies, whole) in sets {
        let back: Vec<Brep> = bodies.iter().map(|b| read_back(&moved(b, &by))).collect();
        for (a, b) in bodies.iter().zip(&back) {
            solid(b, volume(a), what);
        }
        solid(&united(&back.iter().collect::<Vec<_>>()), whole, what);
    }
}
