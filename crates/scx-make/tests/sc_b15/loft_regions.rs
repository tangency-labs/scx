// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/loft_region_tests.rs` (3ca17ff6e4, #2435): lofts
//! through sections with holes, restated on scx-make's pieces of SolidCraft's
//! `loft_regions`: [`pair_holes`] pairs the holes by position, [`loft_capped_loops`] lofts each
//! loop through its sections and caps the ends. (The planar-wall cases of the same file are
//! `loft_walls.rs`'s; the tapered round passage is `loft_capped.rs::a_loft_through_rings_keeps_its_passage`.)

use core::f64::consts::{PI, TAU};

use scx_brep::op::PlainCx;
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    HoledSection, LoftError, LoftRefusal, LoftRules, MAX_HOLES, loft_capped_loops, pair_holes,
};
use scx_make::{MakeError, PatchSide};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::{close, doc, p2, p3, plane, polygon, solid, volume, xy};

fn res() -> f64 {
    doc().resolution().zone().mm()
}

/// SolidCraft's `square(half)`: counter-clockwise about the origin.
fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn circle_at(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(p2(x, y), r, Sense::Forward)]
}

/// A loop of lines and whole circles drawn in `frame`, as the curves in space the loft takes.
pub(super) fn sides(frame: &Frame, segs: &[Segment]) -> Vec<PatchSide> {
    let at = |q: scx_num::vector2d::Point2| frame.to_world(Point3::new(q.x, q.y, 0.0));
    segs.iter()
        .map(|s| match *s {
            Segment::Line { start, end } => {
                let (a, b) = (at(start), at(end));
                let c = Line::new(a, b - a).unwrap();
                PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
            }
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            } => {
                let f = Frame::new(at(centre), *frame.z(), *frame.x()).unwrap();
                let c = Circle::new(f, Length::from_mm(radius), sense).unwrap();
                PatchSide::new(Curve::Circle(c), Extent1d::new(0.0, TAU).unwrap())
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let f = Frame::new(at(centre), *frame.z(), *frame.x()).unwrap();
                let r = (start - centre).length();
                let c = Circle::new(f, Length::from_mm(r), sense).unwrap();
                let angle = |q: scx_num::vector2d::Point2| {
                    let t = scx_num::fmath::atan2(q.y - centre.y, q.x - centre.x);
                    if sense == Sense::Forward { t } else { -t }
                };
                let (a, mut b) = (angle(start), angle(end));
                while b <= a {
                    b += TAU;
                }
                PatchSide::new(Curve::Circle(c), Extent1d::new(a, b).unwrap())
            }
            ref other => panic!("not a line, arc or circle: {other:?}"),
        })
        .collect()
}

/// The sections' loops in space, holes in the order [`pair_holes`] pairs them.
fn paired_loops(sections: &[HoledSection]) -> Vec<Vec<Vec<PatchSide>>> {
    let order = pair_holes(sections, res()).unwrap();
    sections
        .iter()
        .zip(&order)
        .map(|(s, o)| {
            let mut loops = vec![sides(&s.frame, &s.outer)];
            loops.extend(o.iter().map(|&k| sides(&s.frame, &s.holes[k])));
            loops
        })
        .collect()
}

fn holed(frame: Frame, outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> HoledSection {
    HoledSection {
        frame,
        outer,
        holes,
    }
}

/// `loft_regions_smooth_inner_and_outer_walls_together`: square rings of half-widths 20, 10
/// and 20 at z 0, 20 and 40, the hole half as wide, lofted through all three at degree 2. The
/// half-width is `10 + 10 (2t - 1)^2`, so the material's section is `3 h^2` and its integral
/// over 40 is `40 x 3 x (100 + 200/3 + 100/5)` = 22400; four outer walls, four inner, two caps,
/// either way along. (`loft_capped.rs` holds the 20, 12, 20 rings; this is SolidCraft's own
/// case, whose middle control row of the hole lies on the axis.)
#[test]
fn loft_regions_smooth_inner_and_outer_walls_together() {
    let ring = |z: f64, h: f64| holed(xy(z), square(h), vec![square(h / 2.0)]);
    let secs = [ring(0.0, 20.0), ring(20.0, 10.0), ring(40.0, 20.0)];
    let back: Vec<HoledSection> = secs.iter().rev().cloned().collect();
    for secs in [secs.to_vec(), back] {
        let m = loft_capped_loops(
            &paired_loops(&secs),
            2,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        close(volume(&m.body), 22400.0, 1e-9, "volume");
        assert_eq!(
            m.body.faces().count(),
            10,
            "four outer walls, four inner, two caps"
        );
    }
}

/// `loft_regions_match_holes_in_opposite_curve_orders_and_facing_planes`: a 40 square with
/// round holes of radius 3 at x = -8 and 5 at x = 8, and 20 up the same holes drawn on a plane
/// facing down (its x mirrored, so drawn at -8 r 5 and 8 r 3): the holes pair by place, so the
/// solid is the prism `(1600 - 34 pi) 20`, either way along.
#[test]
fn loft_regions_match_holes_in_opposite_curve_orders_and_facing_planes() {
    let a = holed(
        xy(0.0),
        square(20.0),
        vec![circle_at(-8.0, 0.0, 3.0), circle_at(8.0, 0.0, 5.0)],
    );
    let down = plane(p3(0.0, 0.0, 20.0), -Vec3::X, Vec3::Y);
    let b = holed(
        down,
        square(20.0),
        vec![circle_at(-8.0, 0.0, 5.0), circle_at(8.0, 0.0, 3.0)],
    );
    assert_eq!(
        pair_holes(&[a.clone(), b.clone()], res()).unwrap(),
        vec![vec![0, 1], vec![1, 0]]
    );
    for secs in [vec![a.clone(), b.clone()], vec![b.clone(), a.clone()]] {
        let m = loft_capped_loops(
            &paired_loops(&secs),
            1,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        solid(&m.body);
        close(volume(&m.body), (1600.0 - PI * 34.0) * 20.0, 1e-9, "volume");
        assert_eq!(m.faces.holes.len(), 2);
    }
}

fn refusal(sections: &[HoledSection]) -> LoftRefusal {
    match pair_holes(sections, res()) {
        Err(LoftError::Refused(r)) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// `loft_regions_refuse_missing_holes_and_hostile_sections`: no section or one, a hole the
/// other section lacks, more than [`MAX_HOLES`] holes, and a hole not finite are refused by
/// name. (SolidCraft's 51 sections were its own cap; scx has none for a loft's sections.)
#[test]
fn loft_regions_refuse_missing_holes_and_hostile_sections() {
    let a = holed(xy(0.0), square(20.0), vec![square(10.0)]);
    let b = holed(xy(20.0), square(20.0), vec![]);
    assert!(matches!(
        refusal(&[]),
        LoftRefusal::TooFewSections { count: 0 }
    ));
    assert!(matches!(
        refusal(core::slice::from_ref(&a)),
        LoftRefusal::TooFewSections { count: 1 }
    ));
    assert!(
        matches!(refusal(&[a.clone(), b]), LoftRefusal::Loops { .. }),
        "a missing hole"
    );
    let many = |z: f64| {
        let holes = (0..=MAX_HOLES)
            .map(|i| {
                square(0.1)
                    .iter()
                    .map(|s| {
                        s.translated(scx_num::vector2d::Vec2::new(-15.0 + 0.2 * i as f64, 0.0))
                    })
                    .collect()
            })
            .collect();
        holed(xy(z), square(20.0), holes)
    };
    assert!(matches!(
        refusal(&[many(0.0), many(20.0)]),
        LoftRefusal::TooManyHoles { .. }
    ));
    let bad = holed(xy(20.0), square(20.0), vec![circle_at(0.0, 0.0, f64::NAN)]);
    let e = refusal(&[a, bad]);
    assert!(!matches!(e, LoftRefusal::HolesAmbiguous { .. }), "{e:?}");
}

/// `loft_regions_refuse_ambiguous_hole_pairings_in_any_draw_order`: holes of radius 1 at
/// x = -5 and 5, against a section whose holes are at y = -5 and 5 (each tied) or at x = 4 and
/// 10 (both nearest the one at 4): refused whichever order the holes and the sections come in.
#[test]
fn loft_regions_refuse_ambiguous_hole_pairings_in_any_draw_order() {
    let ring = |z: f64, c: [[f64; 2]; 2]| {
        holed(
            xy(z),
            square(20.0),
            c.iter().map(|q| circle_at(q[0], q[1], 1.0)).collect(),
        )
    };
    let a = ring(0.0, [[-5.0, 0.0], [5.0, 0.0]]);
    for c in [[[0.0, -5.0], [0.0, 5.0]], [[4.0, 0.0], [10.0, 0.0]]] {
        for c in [c, [c[1], c[0]]] {
            let b = ring(20.0, c);
            for secs in [[a.clone(), b.clone()], [b.clone(), a.clone()]] {
                let r = refusal(&secs);
                assert!(
                    matches!(r, LoftRefusal::HolesAmbiguous { .. }),
                    "{c:?}: {r:?}"
                );
            }
        }
    }
}

/// `loft_regions_bound_segments_after_matching`: a hole drawn as 10001 arcs in one section and
/// 2 in the next, and the other hole the other way round. SolidCraft resampled both to a common
/// count and refused the product before making the topology. scx's capped loft takes each loop
/// with as many curves in every section and refuses a loop that is not (`Count`) or one past
/// [`scx_make::loft::MAX_SECTION_CURVES`] (`TooManyCurves`) by name, before any skin; were it
/// built it would be the prism `(1600 - 2 pi) 20`.
#[test]
fn loft_regions_bound_segments_after_matching() {
    let split = |x: f64, n: usize| -> Vec<Segment> {
        (0..n)
            .map(|i| {
                let a = i as f64 * TAU / n as f64;
                let b = (i + 1) as f64 * TAU / n as f64;
                let at = |t: f64| {
                    let (s, c) = scx_num::fmath::sin_cos(t);
                    p2(x + c, s)
                };
                Segment::arc(p2(x, 0.0), at(a), at(b), Sense::Forward)
            })
            .collect()
    };
    let a = holed(
        xy(0.0),
        square(20.0),
        vec![split(-8.0, 10_001), split(8.0, 2)],
    );
    let b = holed(
        xy(20.0),
        square(20.0),
        vec![split(-8.0, 2), split(8.0, 10_001)],
    );
    match loft_capped_loops(
        &paired_loops(&[a, b]),
        1,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&doc()),
    ) {
        Err(MakeError::Loft(LoftError::Refused(r))) => {
            assert!(
                matches!(
                    r,
                    LoftRefusal::TooManyCurves { .. } | LoftRefusal::Count { .. }
                ),
                "{r:?}"
            );
        }
        Err(e) => panic!("{e:?}"),
        Ok(m) => {
            solid(&m.body);
            close(volume(&m.body), (1600.0 - 2.0 * PI) * 20.0, 1e-9, "volume");
        }
    }
}
