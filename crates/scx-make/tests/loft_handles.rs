// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-ops/tests/sweep.rs`
// (`loft_end_frames_read_the_free_skin_at_its_ends`) and
// `solidcore-sweep/src/sweep/loft_sections.rs`
// (`the_skin_pairs_a_sides_middle_with_the_circles_cardinal_point`).
// Upstream record: none (not in SMLib).
// Changes: the frames and pairs of further lofts and sheets against the pin's, the points and
// profiles, and both sides of every refusal are new. A point on an arc is the fraction of its
// sweep, as every loft section's point is; the pin's end frames read an arc at its curve's own
// parameter, so the rings below are read at the pin's foot.
//! The readers a loft's handles are drawn with (`PF123`): end frames of the free loft and sheet,
//! the points the skin pairs, a point in space on a section, and a profile read at a fraction.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, TAU};

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_curve::{Curve, Line};
use scx_make::loft::{
    EndFrame, Loft, LoftError, LoftRefusal, LoftRules, Section, SectionPoint, loft_end_frames,
    loft_paired_points, loft_section_point, loft_sheet_end_frames, profile_fraction, profile_point,
};
use scx_make::{MakeError, PatchSide};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(z: f64, p: &[(f64, f64)], close: bool) -> Section {
    let n = p.len();
    let m = if close { n } else { n - 1 };
    let sides = (0..m)
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % n]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect();
    Section::new(level(z), sides)
}

/// The 100 by 100 square on z = `z`, counter-clockwise from `(50, -50)`.
fn square(z: f64) -> Section {
    polygon(
        z,
        &[(50.0, -50.0), (50.0, 50.0), (-50.0, 50.0), (-50.0, -50.0)],
        true,
    )
}

fn circle(z: f64, r: f64) -> Section {
    let c = Segment::circle(p2(0.0, 0.0), r, Sense::Forward);
    Section::new(level(z), vec![c])
}

fn cx_doc() -> Document {
    Document::default()
}

fn frames(sections: &[Section], at: [SectionPoint; 2]) -> Result<[EndFrame; 2], MakeError> {
    loft_end_frames(
        sections,
        &Loft::new(LoftRules::as_saved()),
        at,
        &mut PlainCx::new().cx(&cx_doc()),
    )
}

fn paired(
    sections: &[Section],
    section: usize,
    point: SectionPoint,
) -> Result<Option<Vec<SectionPoint>>, MakeError> {
    loft_paired_points(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &[],
        section,
        point,
        &mut PlainCx::new().cx(&cx_doc()),
    )
}

fn refusal<T: core::fmt::Debug>(r: Result<T, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(why))) => why,
        other => panic!("not a refusal: {other:?}"),
    }
}

fn at(segment: usize, fraction: f64) -> SectionPoint {
    SectionPoint { segment, fraction }
}

fn near(a: Vec3, b: [f64; 3], tol: f64) -> bool {
    (a - Vec3::from_array(b)).length() <= tol
}

/// The pin's frame: the foot, leaving, speed, tangent, normal and outward normal.
type PinFrame = ([f64; 3], [f64; 3], f64, [f64; 3], [f64; 3], [f64; 3]);

/// A frame against the pin's.
fn assert_frame(f: &EndFrame, pin: PinFrame) {
    let (foot, leaving, speed, tangent, normal, outward) = pin;
    let tol = 1e-9;
    assert!(near(f.foot.to_vec(), foot, tol * 100.0), "{f:?}");
    assert!(near(f.leaving.as_vec(), leaving, tol), "{f:?}");
    assert!((f.speed - speed).abs() <= tol * speed, "{f:?}");
    assert!(near(f.tangent.as_vec(), tangent, tol), "{f:?}");
    assert!(near(f.normal.unwrap().as_vec(), normal, tol), "{f:?}");
    assert!(near(f.outward.unwrap().as_vec(), outward, tol), "{f:?}");
}

/// The frames the angle and strength of a loft act on, for the 100 x 100 square on z = 0 lofted
/// to the circle of radius 30 at height 80 (four arcs from -45 degrees, each over one side):
/// at the middle of the side x = 50 the ruled wall leaves towards the circle's point (30, 0,
/// 80) at the speed of that chord, square to the plane's normal +Z and the side's outward
/// normal +X; at that circle point it leaves back down the same chord, the normal -Z (the pin's
/// `loft_end_frames_read_the_free_skin_at_its_ends`).
#[test]
fn loft_end_frames_read_the_free_skin_at_its_ends() {
    let arcs = (0..4)
        .map(|q| {
            let a = -FRAC_PI_4 + f64::from(q) * FRAC_PI_2;
            let on = |t: f64| p2(30.0 * fmath::cos(t), 30.0 * fmath::sin(t));
            Segment::arc(p2(0.0, 0.0), on(a), on(a + FRAC_PI_2), Sense::Forward)
        })
        .collect();
    let sections = [square(0.0), Section::new(level(80.0), arcs)];
    let [bottom, top] = frames(&sections, [at(0, 0.5); 2]).unwrap();
    let chord = (20.0f64 * 20.0 + 80.0 * 80.0).sqrt();
    let up = [-20.0 / chord, 0.0, 80.0 / chord];
    assert!(
        near(bottom.foot.to_vec(), [50.0, 0.0, 0.0], 1e-9),
        "{bottom:?}"
    );
    assert!(near(bottom.leaving.as_vec(), up, 1e-9), "{bottom:?}");
    // The wall is ruled between a line (weights 1) and a rational quarter arc, whose weight at
    // its middle is (1 + cos 45°) / 2. A ruled rational wall leaves its first section at the
    // chord times the far weight over the near one.
    let weight = 0.5 * (1.0 + FRAC_1_SQRT_2);
    assert!((bottom.speed - chord * weight).abs() < 1e-9, "{bottom:?}");
    assert!((bottom.tangent.y.abs() - 1.0).abs() < 1e-9, "{bottom:?}");
    assert!(near(bottom.normal.unwrap().as_vec(), [0.0, 0.0, 1.0], 1e-9));
    assert!(near(
        bottom.outward.unwrap().as_vec(),
        [1.0, 0.0, 0.0],
        1e-9
    ));
    assert!(near(top.foot.to_vec(), [30.0, 0.0, 80.0], 1e-9), "{top:?}");
    assert!(
        near(top.leaving.as_vec(), [-up[0], 0.0, -up[2]], 1e-9),
        "{top:?}"
    );
    assert!(near(top.normal.unwrap().as_vec(), [0.0, 0.0, -1.0], 1e-9));
    assert!(near(top.outward.unwrap().as_vec(), [1.0, 0.0, 0.0], 1e-9));
}

/// The fraction of a full circle's sweep at the point `(x, y)` of it.
fn turn_at(x: f64, y: f64) -> f64 {
    fmath::atan2(y, x).rem_euclid(TAU) / TAU
}

/// Rings of radius 5 and 3, 10 apart, and three of 20, 10 and 20 at heights 0, 5 and 40: the
/// frames at the pin's feet are the pin's.
#[test]
fn end_frames_of_rings_are_the_pins() {
    let rings = [circle(0.0, 5.0), circle(10.0, 3.0)];
    let foot = (-1.469_059_688_557_940_6, 4.779_316_230_534_871);
    let f = turn_at(foot.0, foot.1);
    let [a, b] = frames(&rings, [at(0, f); 2]).unwrap();
    let out = [-0.293_811_937_711_588, 0.955_863_246_106_974_3, 0.0];
    let tangent = [-0.955_863_246_106_974_2, -0.293_811_937_711_587_9, 0.0];
    let leaving = [
        0.057_621_261_681_457_52,
        -0.187_460_205_547_138_58,
        0.980_580_675_690_920_1,
    ];
    let speed = 10.198_039_027_185_57;
    assert_frame(
        &a,
        (
            [foot.0, foot.1, 0.0],
            leaving,
            speed,
            tangent,
            [0.0, 0.0, 1.0],
            out,
        ),
    );
    assert_frame(
        &b,
        (
            [-0.881_435_813_134_764_4, 2.867_589_738_320_923, 10.0],
            leaving.map(|x| -x),
            speed,
            tangent,
            [0.0, 0.0, -1.0],
            out,
        ),
    );
    let waist = [circle(0.0, 20.0), circle(5.0, 10.0), circle(40.0, 20.0)];
    let (f0, f1) = (
        (16.276_520_721_021_498, 11.622_171_622_298_382),
        (-16.276_520_721_021_495, -11.622_171_622_298_383),
    );
    let [a, b] = frames(
        &waist,
        [at(0, turn_at(f0.0, f0.1)), at(0, turn_at(f1.0, f1.1))],
    )
    .unwrap();
    assert_frame(
        &a,
        (
            [f0.0, f0.1, 0.0],
            [
                -0.792_075_244_760_685_1,
                -0.565_577_532_825_758_8,
                0.229_649_430_654_701_86,
            ],
            53.817_659_019_142_96,
            [-0.581_108_581_114_919_1, 0.813_826_036_051_074_8, 0.0],
            [0.0, 0.0, 1.0],
            [0.813_826_036_051_074_8, 0.581_108_581_114_919_1, 0.0],
        ),
    );
    assert_frame(
        &b,
        (
            [f1.0, f1.1, 40.0],
            [
                0.498_275_172_618_832_25,
                0.355_790_999_229_163_3,
                -0.790_654_549_863_077_8,
            ],
            85.550_390_191_011_57,
            [0.581_108_581_114_919_1, -0.813_826_036_051_074_7, 0.0],
            [0.0, 0.0, -1.0],
            [-0.813_826_036_051_074_8, -0.581_108_581_114_919_3, 0.0],
        ),
    );
}

fn line(a: [f64; 3], b: [f64; 3]) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The pin's sheet: three open polylines of two lines each, 5 apart.
fn pins_sheet() -> Vec<Vec<PatchSide>> {
    [1.0, 3.0, 1.0]
        .iter()
        .zip([0.0, 5.0, 10.0])
        .map(|(&y, z)| {
            let p = [[0.0, 0.0, z], [5.0, y, z], [10.0, 0.0, z]];
            p.windows(2).map(|w| line(w[0], w[1])).collect()
        })
        .collect()
}

/// The frames of the pin's sheet at degree 2, at the middle of the first section's first line
/// and a quarter along the last section's second, are the pin's.
#[test]
fn a_sheets_end_frames_are_the_pins() {
    let [a, b] = loft_sheet_end_frames(
        &pins_sheet(),
        2,
        [at(0, 0.5), at(1, 0.25)],
        &mut PlainCx::new().cx(&cx_doc()),
    )
    .unwrap();
    let t = [0.980_580_675_690_920_2, 0.196_116_135_138_184_04, 0.0];
    assert_frame(
        &a,
        (
            [2.5, 0.5, 0.0],
            [0.0, 0.371_390_676_354_103_67, 0.928_476_690_885_259_2],
            10.770_329_614_269_01,
            t,
            [0.0, 0.0, 1.0],
            [t[1], -t[0], 0.0],
        ),
    );
    assert_frame(
        &b,
        (
            [6.25, 0.75, 10.0],
            [0.0, 0.514_495_755_427_526_2, -0.857_492_925_712_544_3],
            11.661_903_789_690_6,
            [t[0], -t[1], 0.0],
            [0.0, 0.0, -1.0],
            [t[1], t[0], 0.0],
        ),
    );
}

/// A point not on its end section is refused, naming the section: a segment that is not there,
/// a fraction past 1; a sheet's curve that is not there, a fraction below 0. The same sections
/// with points on them give frames (above).
#[test]
fn an_end_point_off_its_section_is_refused() {
    let rings = [circle(0.0, 5.0), circle(10.0, 3.0)];
    assert_eq!(
        refusal(frames(&rings, [at(1, 0.5), at(0, 0.5)])),
        LoftRefusal::PointOffSection { section: 0 }
    );
    assert_eq!(
        refusal(frames(&rings, [at(0, 0.5), at(0, 1.5)])),
        LoftRefusal::PointOffSection { section: 1 }
    );
    let sheet = |at: [SectionPoint; 2]| {
        loft_sheet_end_frames(&pins_sheet(), 2, at, &mut PlainCx::new().cx(&cx_doc()))
    };
    assert_eq!(
        refusal(sheet([at(2, 0.5), at(0, 0.5)])),
        LoftRefusal::PointOffSection { section: 0 }
    );
    assert_eq!(
        refusal(sheet([at(0, 0.5), at(0, -0.1)])),
        LoftRefusal::PointOffSection { section: 2 }
    );
    assert!(sheet([at(1, 1.0), at(0, 0.0)]).is_ok());
}

/// The skin of a square (z = 0) lofted to a circle (z = 80) pairs the middle of a side with the
/// circle's point over it, the cardinal point (30, 0) (the pin's
/// `the_skin_pairs_a_sides_middle_with_the_circles_cardinal_point`), and a point 0.3 along the
/// next side with the pin's point of the circle.
#[test]
fn the_skin_pairs_a_sides_middle_with_the_circles_cardinal_point() {
    let sections = [square(0.0), circle(80.0, 30.0)];
    let middle = at(0, 0.5);
    let pair = paired(&sections, 0, middle).unwrap().unwrap();
    assert_eq!(pair.len(), 2);
    assert_eq!(pair[0], middle);
    let q = sections[1].segments[pair[1].segment].point_at(pair[1].fraction);
    assert!(q.distance(p2(30.0, 0.0)) < 1e-6, "{q:?}");
    let pair = paired(&sections, 0, at(1, 0.3)).unwrap().unwrap();
    assert_eq!(pair[1].segment, 0);
    let pin = 0.197_735_488_906_732_07;
    assert!((pair[1].fraction - pin).abs() < 1e-9, "{pair:?}");
    // And back: the circle's point pairs with the square's.
    let back = paired(&sections, 1, pair[1]).unwrap().unwrap();
    assert_eq!(back[0].segment, 1);
    assert!((back[0].fraction - 0.3).abs() < 1e-9, "{back:?}");
}

/// Open sections pair along the sheet [`loft_open`](scx_make::loft::loft_open) makes: a quarter
/// along the first line of each, as the pin pairs them.
#[test]
fn open_sections_pair_as_the_open_loft_does() {
    let sections = [
        polygon(0.0, &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)], false),
        polygon(
            10.0,
            &[(0.0, 0.0), (4.0, 1.0), (8.0, 3.0), (9.0, 12.0)],
            false,
        ),
    ];
    let pair = paired(&sections, 0, at(0, 0.25)).unwrap().unwrap();
    assert_eq!(pair[1].segment, 0);
    assert!((pair[1].fraction - 0.25).abs() < 1e-9, "{pair:?}");
}

/// A point not on the sections is refused: a section, a segment or a fraction not there. The
/// same point on its section pairs (above).
#[test]
fn a_paired_point_off_the_sections_is_refused() {
    let sections = [square(0.0), circle(80.0, 30.0)];
    for (section, point) in [(2, at(0, 0.5)), (0, at(4, 0.5)), (1, at(0, f64::NAN))] {
        assert_eq!(
            refusal(paired(&sections, section, point)),
            LoftRefusal::PointOffSection { section },
        );
    }
}

/// A point in space is the point of a section nearest it, its distance off the plane counted:
/// 3 above the square's first side and 10 outside the circle, as the pin places them.
#[test]
fn a_point_in_space_is_placed_on_its_section() {
    let (got, gap) = loft_section_point(&square(0.0), 0, Point3::new(50.0, 10.0, 3.0))
        .unwrap()
        .unwrap();
    assert_eq!(got.segment, 0);
    assert!((got.fraction - 0.6).abs() < 1e-12 && (gap - 3.0).abs() < 1e-12);
    let (got, gap) = loft_section_point(&circle(80.0, 30.0), 1, Point3::new(0.0, 40.0, 80.0))
        .unwrap()
        .unwrap();
    assert_eq!(got.segment, 0);
    assert!((got.fraction - 0.25).abs() < 1e-12 && (gap - 10.0).abs() < 1e-12);
    assert_eq!(
        loft_section_point(&square(0.0), 0, Point3::new(f64::NAN, 0.0, 0.0)).unwrap_err(),
        LoftError::Refused(LoftRefusal::NotFinite { section: 0 })
    );
}

/// A profile of a line, a quarter arc and a cubic, each a third of it: a fraction read as a
/// point and back is itself, on every piece or on its own; a fraction outside 0 to 1 is
/// refused.
#[test]
fn a_profile_is_read_at_a_fraction_and_back() {
    let profile = [
        Segment::line(p2(0.0, 0.0), p2(10.0, 0.0)),
        Segment::arc(p2(10.0, 5.0), p2(10.0, 0.0), p2(15.0, 5.0), Sense::Forward),
        Segment::cubic(p2(15.0, 5.0), p2(15.0, 9.0), p2(20.0, 12.0), p2(25.0, 10.0)),
    ];
    for f in [0.0, 0.1, 1.0 / 3.0, 0.5, 0.8, 1.0] {
        let p = profile_point(&profile, f).unwrap();
        let (back, gap) = profile_fraction(&profile, p, None).unwrap().unwrap();
        assert!((back - f).abs() < 1e-9 && gap < 1e-9, "{f}: {back} {gap}");
    }
    let quarter = profile_point(&profile, 0.5).unwrap();
    let r = quarter - p2(10.0, 5.0);
    assert!((r.length() - 5.0).abs() < 1e-12, "{quarter:?}");
    assert!((r - Vec2::new(5.0, -5.0) * FRAC_1_SQRT_2).length() < 1e-12);
    // Held to one piece: the nearest point of the line to a point beside the arc.
    let (on_line, _) = profile_fraction(&profile, p2(15.0, 5.0), Some(0))
        .unwrap()
        .unwrap();
    assert!((on_line - 1.0 / 3.0).abs() < 1e-12, "{on_line}");
    for f in [-0.1, 1.1, f64::NAN] {
        assert_eq!(
            profile_point(&profile, f).unwrap_err(),
            LoftError::Refused(LoftRefusal::PointOffSection { section: 0 })
        );
    }
    assert_eq!(profile_fraction(&[], p2(0.0, 0.0), None), Ok(None));
}

/// Lines that are not joined, each from `(0, k)` to `(10, k)`: the end of one and the start of the
/// next are different places, and each is named by a number that reads back as it, with its own
/// distance. Held to one line, a point past its end is that end.
#[test]
fn the_ends_at_an_open_joint_are_told_apart() {
    for n in [2_u32, 3, 7, 49, 100] {
        let line = |k: u32| {
            let y = f64::from(k);
            Segment::line(p2(0.0, y), p2(10.0, y))
        };
        let lines: Vec<Segment> = (0..n).map(line).collect();
        for k in 0..n {
            let y = f64::from(k);
            for (from, on) in [
                (p2(0.0, y), p2(0.0, y)),
                (p2(10.0, y), p2(10.0, y)),
                (p2(11.0, y), p2(10.0, y)),
            ] {
                for hint in [None, Some(k as usize)] {
                    let (f, gap) = profile_fraction(&lines, from, hint).unwrap().unwrap();
                    let back = profile_point(&lines, f).unwrap();
                    assert!(back.distance(on) < 1e-12, "{n} {k}: {back:?} for {from:?}");
                    assert!((gap - from.distance(on)).abs() < 1e-12, "{n} {k}: {gap}");
                }
            }
        }
    }
}

/// Two lines that miss each other by 2^-16 at a joint 2^32 out, the last two of 128: that miss is
/// far less than the lines' own rounding allows for, and still each end is named on its own line,
/// with the distance of the point its number reads as. With the second line started at the very
/// end of the first, the joint's one number stands for both.
#[test]
fn a_small_gap_far_out_is_still_a_gap() {
    let far = f64::from(1_u32 << 31) * 2.0;
    let profile = |miss: f64| {
        let mut lines: Vec<Segment> = (0..126)
            .map(|k| Segment::line(p2(0.0, -1e3 - f64::from(k)), p2(10.0, -1e3 - f64::from(k))))
            .collect();
        lines.push(Segment::line(p2(0.0, 0.0), p2(far, 0.0)));
        lines.push(Segment::line(p2(far, miss), p2(far + 1.0, miss)));
        lines
    };
    let miss = 1.0 / 65_536.0;
    let open = profile(miss);
    for (from, segment) in [(p2(far, 0.0), 126_u32), (p2(far, miss), 127)] {
        for hint in [None, Some(segment as usize)] {
            let (f, gap) = profile_fraction(&open, from, hint).unwrap().unwrap();
            assert!(
                (f * 128.0).floor() == f64::from(segment),
                "{f} for {segment}"
            );
            let back = profile_point(&open, f).unwrap();
            assert!(back.y == from.y, "{back:?} for {from:?}");
            assert!(gap == back.distance(from) && gap < 1e-3, "{gap}");
        }
    }
    let joined = profile(0.0);
    for hint in [None, Some(126), Some(127)] {
        let found = profile_fraction(&joined, p2(far, 0.0), hint);
        assert_eq!(found, Ok(Some((127.0 / 128.0, 0.0))));
    }
}

/// Among 20,000 lines the last number before the joint at 17,000 is 2^-38 of a line short of it,
/// more than is answered for: the end of the line before is refused where the next starts
/// elsewhere, and is the joint where it starts there.
#[test]
fn an_end_no_number_holds_is_refused() {
    let lines = |step: f64| -> Vec<Segment> {
        (0..20_000)
            .map(|k| {
                let (x, y) = (f64::from(k % 2) * 1e3, step * f64::from(k % 3));
                Segment::line(p2(x, y), p2(1e3 - x, y))
            })
            .collect()
    };
    let end = |lines: &[Segment]| lines[16_999].end();
    let open = lines(1.0);
    let found = profile_fraction(&open, end(&open), Some(16_999));
    assert!(
        matches!(
            found,
            Err(LoftError::Refused(LoftRefusal::PointNotHeld {
                section: 0,
                segment: 16_999
            }))
        ),
        "{found:?}"
    );
    let shut = lines(0.0);
    let (f, gap) = profile_fraction(&shut, end(&shut), Some(16_999))
        .unwrap()
        .unwrap();
    assert!(gap == 0.0, "{gap}");
    assert_eq!(profile_point(&shut, f), Ok(end(&shut)));
}

/// The same squares with no connector pair every point with its like. A connector from the
/// first square's first corner to the other's third folds the walls, so the pairing is refused
/// as the loft is (the pin refuses it too, `WallsFold { section: 0 }`, since #27055).
///
/// Why they fold: the connector's wall line runs from `A = (50, -50, 0)` to `B = (-50, 50, 10)`,
/// `D = B - A = (-100, 100, 10)`. The first square leaves `A` along its first side, `A' = (0, 1,
/// 0)`; the second leaves `B` along its third, `B' = (0, -1, 0)`, the opposite way. So
/// `A' x D = (10, 0, 100)` and `B' x D = (-10, 0, -100)`: the wall's normal `(1 - v) A' x D +
/// v B' x D` vanishes half way up that line and turns over, and the wall passes through itself.
#[test]
fn a_connector_that_folds_the_walls_is_refused_and_plain_squares_pair_alike() {
    let sections = [square(0.0), square(10.0)];
    let how = Loft::new(LoftRules::as_saved()).with_connectors(vec![vec![at(0, 0.0), at(2, 0.0)]]);
    let doc = cx_doc();
    let pairs = |how: &Loft, section: usize, point: SectionPoint| {
        loft_paired_points(
            &sections,
            how,
            &[],
            section,
            point,
            &mut PlainCx::new().cx(&doc),
        )
    };
    // No connector: a side's middle pairs with the middle of the same side.
    let plain = pairs(&Loft::new(LoftRules::as_saved()), 0, at(0, 0.5))
        .unwrap()
        .unwrap();
    assert_eq!(plain[1].segment, 0, "{plain:?}");
    assert!((plain[1].fraction - 0.5).abs() < 1e-9, "{plain:?}");
    // With it, every point's pairing is refused, from either section.
    for (section, point) in [
        (0, at(0, 0.0)),
        (1, at(2, 0.0)),
        (0, at(1, 0.0)),
        (0, at(0, 0.5)),
    ] {
        let got = pairs(&how, section, point);
        let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold { section: 0, .. }))) =
            got
        else {
            panic!("{section} {point:?}: {got:?}");
        };
    }
}

/// A straight rail from the first circle's point at 0 (50, 0) to the second's point a quarter
/// of the way round, (0, 25) (the circles of radii 50 and 25), lies on the skin: the rail
/// turns the circles' pairing, so it pairs those two points, and back.
#[test]
fn a_rail_pairs_the_points_it_runs_between() {
    let sections = [
        circle(0.0, 50.0).with_joins(vec![true]),
        circle(10.0, 25.0).with_joins(vec![true]),
    ];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rail = NurbsCurve::new(knots, vec![[50.0, 0.0, 0.0], [0.0, 25.0, 10.0]], None).unwrap();
    let doc = cx_doc();
    let pairs = |rails: &[NurbsCurve<3>], section: usize, point: SectionPoint| {
        loft_paired_points(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            rails,
            section,
            point,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .unwrap()
    };
    let rails = core::slice::from_ref(&rail);
    // Without the rail the circles pair at equal fractions.
    let plain = pairs(&[], 0, at(0, 0.0));
    assert!(plain[1].fraction.abs() < 1e-6, "{plain:?}");
    let pair = pairs(rails, 0, at(0, 0.0));
    assert_eq!(pair[1].segment, 0, "{pair:?}");
    assert!((pair[1].fraction - 0.25).abs() < 1e-6, "{pair:?}");
    let back = pairs(rails, 1, at(0, 0.25));
    assert!(back[0].fraction.abs() < 1e-6 || (1.0 - back[0].fraction).abs() < 1e-6);
}

/// The frame at a corner of a square, which the section's two sides meet at: the skin's
/// tangent there is read from above (the start of the side that begins at the corner), so at
/// the first side's start it is the side's direction +Y and the outward normal the winding's, +X;
/// a loft of two equal squares leaves straight up at the chord, 10.
#[test]
fn a_frame_at_a_squares_corner_reads_the_tangent_from_above() {
    let sections = [square(0.0), square(10.0)];
    let [a, b] = frames(&sections, [at(0, 0.0), at(0, 0.0)]).unwrap();
    for f in [&a, &b] {
        assert!(near(f.tangent.as_vec(), [0.0, 1.0, 0.0], 1e-9), "{f:?}");
        assert!(near(f.outward.unwrap().as_vec(), [1.0, 0.0, 0.0], 1e-9));
        assert!((f.speed - 10.0).abs() < 1e-9, "{f:?}");
    }
    assert!(near(a.foot.to_vec(), [50.0, -50.0, 0.0], 1e-9), "{a:?}");
    assert!(near(a.leaving.as_vec(), [0.0, 0.0, 1.0], 1e-9), "{a:?}");
    assert!(near(b.leaving.as_vec(), [0.0, 0.0, -1.0], 1e-9), "{b:?}");
    // The same corner as the end of the side before it: the point is one, so is the frame.
    let [c, _] = frames(&sections, [at(3, 1.0), at(0, 0.0)]).unwrap();
    assert!(near(c.foot.to_vec(), [50.0, -50.0, 0.0], 1e-9), "{c:?}");
    assert!(near(c.tangent.as_vec(), [0.0, 1.0, 0.0], 1e-9), "{c:?}");
}

/// A sheet whose first section has a point out of its plane has no normal there, so no angle
/// can be asked of it and its outward normal is none too; the sections in their planes have
/// both (the sheet of `loft_leave`'s refusal, lifted 3 and not).
#[test]
fn a_twisted_sheets_end_has_no_normal() {
    let open =
        |at_: &[[f64; 3]]| -> Vec<PatchSide> { at_.windows(2).map(|w| line(w[0], w[1])).collect() };
    let sheet = |lift: f64| {
        vec![
            open(&[
                [0.0, 0.0, 0.0],
                [5.0, 1.0, 0.0],
                [10.0, 0.0, 0.0],
                [12.0, 2.0, lift],
            ]),
            open(&[
                [0.0, 0.0, 5.0],
                [5.0, 3.0, 5.0],
                [10.0, 0.0, 5.0],
                [12.0, 2.0, 5.0],
            ]),
            open(&[
                [0.0, 0.0, 10.0],
                [5.0, 1.0, 10.0],
                [10.0, 0.0, 10.0],
                [12.0, 2.0, 10.0],
            ]),
        ]
    };
    let doc = cx_doc();
    let ends = |lift: f64| {
        loft_sheet_end_frames(
            &sheet(lift),
            2,
            [at(0, 0.5), at(0, 0.5)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
    };
    let [flat_first, flat_last] = ends(0.0);
    assert!(flat_first.normal.is_some() && flat_first.outward.is_some());
    assert!(flat_last.normal.is_some() && flat_last.outward.is_some());
    let [first, last] = ends(3.0);
    assert!(
        first.normal.is_none() && first.outward.is_none(),
        "{first:?}"
    );
    assert!(last.normal.is_some() && last.outward.is_some(), "{last:?}");
    // The frame is otherwise the same: the skin's end is the section whatever its plane.
    assert!(first.foot.distance(flat_first.foot) < 1e-9, "{first:?}");
}
