// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel tests of bodies made and joined that scx held no case of (rows PF6481
//! and PF6484), judged against closed forms:
//!
//! - a loft cut from a block that leaves a slab touching the rest round a pocket (`crates/smlib`
//!   `export/tests.rs`);
//! - a cover and a flap stitched to a cube (`core/merge_tests.rs`, `core/measure_tests.rs`);
//! - a profile with two arcs of nearly one circle extruded, a half circle in two arcs revolved,
//!   and a small profile swept round a closed path (`sweeps_tests.rs`);
//! - a sheet lofted through two bent lines, and a sheet parted by a plane that touches it
//!   (`crates/kernel-solidcore` `loft_rails_tests.rs`, `surface_trim.rs`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, Tool, TrimRefusal, boolean, trim_by};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_make::loft::{Loft, LoftRules, OpenSection, Section, SpaceSection, loft, loft_open_space};
use scx_make::{PatchSide, Path, PathFrame, Piece, Shape, Span, Turn};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Polycurve, Region, Segment};
use scx_stitch::{StitchError, StitchRefusal, Want, gather, stitch};
use scx_surface::{Plane, Surface};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The frame at `o` with normal `z` and x axis `x`.
fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(o), z, x).unwrap()
}

fn level(z: f64) -> Frame {
    frame([0.0, 0.0, z], Vec3::Z, Vec3::X)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(lo, Vec3::Z, Vec3::X),
        size.map(mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % p.len()])))
        .collect()
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs(), "{got} vs {want}");
}

/// `b` checks (Full) as `class` with nothing found.
#[track_caller]
fn clean(b: &Brep, class: Class) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, class);
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// SolidCraft's `solids_touching_round_a_pocket_have_one_shell_each_and_no_void`: a
/// 100 x 60 x 30 block less the loft from its whole outline at z = 20 down to a 10 square at
/// z = 11. The slab above z = 20 is cut loose and touches the rest along the outline's four
/// edges, round the pocket. The loft's section is linear in z along both sides, so its volume
/// is `9 (100 + 4 (55 x 35) + 6000) / 6`.
#[test]
fn a_cut_that_leaves_solids_touching_round_a_pocket_gives_two_solids() {
    let pad = polygon(&[[2.0, 2.0], [12.0, 2.0], [12.0, 12.0], [2.0, 12.0]]);
    let top = polygon(&[[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]]);
    let tool = loft(
        &[
            Section::new(level(11.0), pad),
            Section::new(level(20.0), top),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let cavity = 1.5 * (100.0 + 4.0 * 55.0 * 35.0 + 6000.0);
    near(measure(&tool).volume, cavity, 1e-10);
    let b = boolean(
        &block([0.0; 3], [100.0, 60.0, 30.0]),
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    clean(&b, Class::Solid);
    near(measure(&b).volume, 180_000.0 - cavity, 1e-10);
    let mut each: Vec<usize> = b
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect();
    each.sort_unstable();
    assert_eq!(each, [1, 1]);
    // the slab's six faces; the rest's floor, four sides, the loft's four walls and its end
    assert_eq!(b.faces().len(), 16);
}

/// A cover over the 10 cube's top: the height field over `[0, 10]^2` of `degree` and uniform
/// `spans`, its control points over their Greville abscissae at z = 10, the middle one at 19.
fn cover(degree: usize, spans: usize) -> Brep {
    let n = spans + degree;
    let step = 10.0 / spans as f64;
    let mut knots = vec![0.0; degree];
    knots.extend((0..=spans).map(|k| step * k as f64));
    knots.extend(vec![10.0; degree]);
    let greville = |i: usize| knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
    let net = (0..n * n)
        .map(|k| {
            let (i, j) = (k / n, k % n);
            let raised = 2 * i + 1 == n && 2 * j + 1 == n;
            [greville(i), greville(j), if raised { 19.0 } else { 10.0 }]
        })
        .collect();
    let k = || KnotVector::new(degree, knots.clone()).unwrap();
    let s = NurbsSurface::new(k(), k(), Net::new(n, n, net).unwrap(), None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cube() -> Brep {
    block([0.0; 3], [10.0; 3])
}

/// The square `[x, x + 10] x [0, 10]` of the plane `at`.
fn square(at: &Frame, x: f64) -> Brep {
    let ring = polygon(&[[x, 0.0], [x + 10.0, 0.0], [x + 10.0, 10.0], [x, 10.0]]);
    let r = Region::new(ring, vec![], doc().resolution()).unwrap();
    scx_make::sheet(&[r], at, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The cube's bottom and four sides, each its own sheet.
fn open_cube() -> Vec<Brep> {
    [
        level(0.0),
        frame([0.0; 3], Vec3::X, Vec3::Y),
        frame([10.0, 0.0, 0.0], Vec3::X, Vec3::Y),
        frame([0.0; 3], Vec3::Y, Vec3::Z),
        frame([0.0, 10.0, 0.0], Vec3::Y, Vec3::Z),
    ]
    .iter()
    .map(|f| square(f, 0.0))
    .collect()
}

/// SolidCraft's covers over a 10 cube, on the cube's other five faces: sewn, they close it into
/// a solid of six faces. The cover stands off the top by its middle control point's 9 times
/// that point's two basis functions, whose integrals are `10 / 3` for the biquadratic of one
/// span and a quarter of its four spans of 1.25 for the bicubic of eight: 100 and `9 x 1.25^2`
/// over the cube's 1000.
#[test]
fn a_cover_sewn_onto_an_open_cube_closes_it() {
    for (degree, spans, over) in [(2, 1, 100.0), (3, 8, 14.0625)] {
        let mut sheets = open_cube();
        sheets.push(cover(degree, spans));
        let sheets: Vec<&Brep> = sheets.iter().collect();
        for want in [Want::Solid, Want::Closed] {
            let s = stitch(&sheets, want, &mut PlainCx::new().cx(&doc()))
                .unwrap_or_else(|e| panic!("degree {degree} {want:?}: {e:?}"));
            let b = &s.done.body;
            clean(b, Class::Solid);
            assert_eq!((b.faces().len(), solids(b)), (6, 1), "degree {degree}");
            near(measure(b).volume, 1000.0 + over, 1e-10);
        }
    }
}

/// The biquadratic cover on the whole cube, its top still under it: the top goes and the cover
/// closes the other five faces, as the pin answers (6 faces, 1100; row PF6547).
#[test]
fn a_cover_on_a_whole_cube_takes_its_tops_place() {
    for want in [Want::Solid, Want::Closed] {
        let s = stitch(
            &[&cube(), &cover(2, 1)],
            want,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{want:?}: {e:?}"));
        let b = &s.done.body;
        clean(b, Class::Solid);
        assert_eq!((b.faces().len(), solids(b)), (6, 1), "{want:?}");
        near(measure(b).volume, 1100.0, 1e-10);
    }
}

/// SolidCraft's `a_cover_lying_on_the_cube_is_refused`: the bicubic cover on the whole cube
/// lies on its top for 2.5 in from every edge, so no sector is left at the rim to join it in.
#[test]
fn a_cover_lying_on_a_cubes_top_is_refused() {
    for want in [Want::Sheets, Want::Closed] {
        let got = stitch(
            &[&cube(), &cover(3, 8)],
            want,
            &mut PlainCx::new().cx(&doc()),
        );
        assert!(
            matches!(
                got,
                Err(StitchError::Refused(StitchRefusal::RegionsMeet { .. }))
            ),
            "{want:?}: {got:?}"
        );
    }
}

/// SolidCraft's `a_sheet_hung_on_a_solid_counts_in_the_area` and
/// `a_flap_on_a_cube_edge_stays_beside_it`: a 10 square sheet on from the cube's top edge at
/// `x = 10`, gathered or stitched with it: seven faces, the cube's volume, and the area of
/// both, 600 and 100.
#[test]
fn a_flap_on_a_cubes_edge_stays_beside_it_and_counts_in_the_area() {
    let (cube, flap) = (cube(), square(&level(10.0), 10.0));
    let mut bodies = vec![
        gather(&[&cube, &flap], &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body,
    ];
    for want in [Want::Sheets, Want::Closed] {
        let s = stitch(&[&cube, &flap], want, &mut PlainCx::new().cx(&doc()));
        bodies.push(s.unwrap_or_else(|e| panic!("{want:?}: {e:?}")).done.body);
    }
    for b in &bodies {
        let m = measure(b);
        assert_eq!((b.faces().len(), solids(b)), (7, 1));
        near(m.volume, 1000.0, 1e-12);
        near(m.area, 700.0, 1e-12);
    }
}

/// SolidCraft's `an_extrusion_of_arcs_of_nearly_one_circle_is_valid` (#29629): two arcs in a row
/// of nearly one circle (centres 6.4e-6 apart, radii 0.5 and 0.5000059) and three lines,
/// extruded 100. The area is the corners' shoelace sum and each arc's segment.
#[test]
fn a_profile_with_two_arcs_of_nearly_one_circle_extrudes() {
    let circles = [
        (
            [-5.930_429_996_274_423, -22.470_640_001_543_07],
            0.499_999_986_872_422_5,
            [314.999_999_823_154_8f64, 359.999_998_969_371_63],
        ),
        (
            [-5.930_435_892_062_919, -22.470_642_463_827_772],
            0.500_005_882_666_937_1,
            [0.000_281_123_106_837_249_97, 52.775_691_578_052_836],
        ),
    ];
    let on = |i: usize, k: usize| {
        let (c, r, a) = circles[i];
        let t = a[k].to_radians();
        p2(c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t))
    };
    let arc = |i: usize| {
        let c = circles[i].0;
        Segment::arc(p2(c[0], c[1]), on(i, 0), on(i, 1), Sense::Forward)
    };
    let corners = [
        p2(-5.627_963_834_513, -22.072_501_110_659_005),
        p2(-7.824_19, -20.576_88),
        p2(-10.573_654_433_848, -23.326_345_566_151),
        p2(-5.576_876_616_055, -22.824_193_383_945),
    ];
    let mut segs = vec![arc(0), arc(1)];
    segs.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    let region = Region::new(segs, vec![], doc().resolution());
    let region = region.unwrap_or_else(|e| panic!("region: {e:?}"));
    for joined in [true, false] {
        let mut plain = PlainCx::new();
        let d = doc();
        let mut cx = plain.cx(&d);
        let span = Span::new(mm(-50.0), mm(50.0));
        let made = if joined {
            scx_make::extrude_arcs_joined(&region, &[], &Frame::WORLD, span, &mut cx)
        } else {
            scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
        };
        let b = made
            .unwrap_or_else(|e| panic!("joined {joined}: {e:?}"))
            .body;
        clean(&b, Class::Solid);
        near(measure(&b).volume, 705.561_254_926_500_4, 1e-6);
        assert_eq!(
            b.faces().len(),
            if joined { 6 } else { 7 },
            "joined {joined}"
        );
    }
}

/// SolidCraft's `a_revolved_arc_split_into_pieces_keeps_one_spherical_wall` (#18537): a half
/// circle of radius 5 drawn as two arcs and closed along the axis turns into the ball with one
/// wall, whichever piece comes first, and a quarter turn into a quarter of it with two caps.
#[test]
fn a_half_circle_in_two_arcs_revolves_into_one_sphere() {
    let on = |t: f64| p2(5.0 * fmath::sin(t), 5.0 * fmath::cos(t));
    let (top, cut, foot) = (p2(0.0, 5.0), on(PI / 3.0), p2(0.0, -5.0));
    let mut segs = vec![
        Segment::arc(Point2::ORIGIN, top, cut, Sense::Reversed),
        Segment::arc(Point2::ORIGIN, cut, foot, Sense::Reversed),
        Segment::line(foot, top),
    ];
    let ball = 4.0 / 3.0 * PI * 125.0;
    for first in 0..3 {
        let region = Region::new(segs.clone(), vec![], doc().resolution()).unwrap();
        let quarter = Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        };
        for (turn, share, faces) in [(Turn::Full, 1.0, 1), (quarter, 0.25, 3)] {
            let b = scx_make::revolve(&region, &Frame::WORLD, turn, &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body;
            clean(&b, Class::Solid);
            assert_eq!(b.faces().len(), faces, "first {first}, {turn:?}");
            near(measure(&b).volume, share * ball, 1e-10);
            let balls = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                .count();
            assert_eq!(balls, 1, "first {first}, {turn:?}");
        }
        segs.rotate_left(1);
    }
}

/// SolidCraft's `small_closed_rounded_sweep_absolute_offset_does_not_drift`: the closed
/// 40 x 20 rectangle with R2 corners at a scale `s` down to a thousandth, swept by a rectangle
/// of half width `w` and height `s` about it. Pappus: the section's area by the path's length,
/// its centroid on the path. SolidCraft's own `w = 2 s - 0.00001` leaves the inner corners a
/// radius of 0.00001, the resolution: a corner may come out sharp there, which leaves out
/// `(1 - pi / 4) 1e-10` of its square, `s` high.
#[test]
fn a_small_closed_rounded_sweep_keeps_its_volume() {
    for s in [1.0, 1e-1, 1e-2, 1e-3] {
        for (inner, corners) in [(1e-5, 4.0), (4e-5, 0.0)] {
            let what = format!("scale {s}, inner radius {inner}");
            let w = 2.0 * s - inner;
            let b = small_sweep(s, w);
            clean(&b, Class::Solid);
            let want = 2.0 * w * s * (104.0 + 4.0 * PI) * s;
            let got = measure(&b).volume;
            let sharp = corners * (1.0 - PI / 4.0) * inner * inner * s;
            let slack = 1e-10 * want;
            assert!(
                got <= want + slack && got >= want - sharp - slack,
                "{what}: {got} vs {want}"
            );
        }
    }
}

/// The closed rounded rectangle at the scale `s` swept by the `2 w x s` rectangle.
fn small_sweep(s: f64, w: f64) -> Brep {
    let at = |x: f64, y: f64| Point3::new(x * s, y * s, 0.0);
    let line = |a, b| Piece::Line { from: a, to: b };
    let arc = |centre, start| Piece::Arc {
        centre,
        axis: UnitVec3::Z,
        start,
        angle: FRAC_PI_2,
    };
    let pieces = [
        line(at(-18.0, -10.0), at(18.0, -10.0)),
        arc(at(18.0, -8.0), at(18.0, -10.0)),
        line(at(20.0, -8.0), at(20.0, 8.0)),
        arc(at(18.0, 8.0), at(20.0, 8.0)),
        line(at(18.0, 10.0), at(-18.0, 10.0)),
        arc(at(-18.0, 8.0), at(-18.0, 10.0)),
        line(at(-20.0, 8.0), at(-20.0, -8.0)),
        arc(at(-18.0, -8.0), at(-20.0, -8.0)),
    ];
    let section = polygon(&[[-w, 0.0], [w, 0.0], [w, s], [-w, s]]);
    let region = Region::new(section, vec![], doc().resolution()).unwrap();
    scx_make::sweep(
        &region,
        &Frame::new(at(-18.0, -10.0), Vec3::X, Vec3::Y).unwrap(),
        &Path::new(&pieces, doc().resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_or_else(|e| panic!("scale {s}, half width {w}: {e:?}"))
    .body
}

/// SolidCraft's `loft_sheet_space_without_rails_follows_the_sections_exactly` (#32055): two
/// bent lines `(0, 0)`, `(10, 10)`, `(20, 0)` 30 apart loft into the two flat strips between
/// them, each 30 by the root of 200. (Its flat strips are refused as
/// `loft_strip_without_area_finds_curves_on_one_line` in `loft_sheet.rs` holds.)
#[test]
fn a_sheet_lofted_through_two_bent_lines_is_the_two_flat_strips_between_them() {
    let bent = |z: f64| drawn(&[[0.0, 0.0, z], [10.0, 10.0, z], [20.0, 0.0, z]]);
    let b = loft_open_space(&[bent(0.0), bent(30.0)], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    clean(&b, Class::Sheet);
    assert_eq!(b.faces().len(), 2);
    near(measure(&b).area, 60.0 * f64::sqrt(200.0), 1e-12);
    for v in b.vertices() {
        let p = v.point();
        let on = [[0.0, 0.0], [10.0, 10.0], [20.0, 0.0]]
            .iter()
            .any(|q| (p.x - q[0]).abs() < 1e-12 && (p.y - q[1]).abs() < 1e-12);
        assert!(on && (p.z == 0.0 || p.z == 30.0), "{p:?}");
    }
}

/// The polyline through `p` as a section in space.
fn drawn(p: &[[f64; 3]]) -> OpenSection {
    let sides = p.windows(2).map(|w| {
        let [a, b] = [w[0], w[1]].map(Point3::from_array);
        PatchSide::new(
            Curve::Line(Line::new(a, b - a).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
    });
    OpenSection::Space(SpaceSection::new(sides.collect()))
}

/// The end of the same SolidCraft test: a zigzag of 4097 pieces, one more than its exact loft
/// takes, 10 above its copy. Every strip between them is flat, 10 by the root of 2.
#[test]
fn a_sheet_lofted_through_two_zigzags_of_4097_pieces_has_a_strip_for_each() {
    let zigzag = |z: f64| {
        let p: Vec<[f64; 3]> = (0..=4097)
            .map(|i| [f64::from(i), f64::from(i % 2), z])
            .collect();
        drawn(&p)
    };
    let b = loft_open_space(&[zigzag(0.0), zigzag(10.0)], &mut PlainCx::new().cx(&doc()))
        .unwrap_or_else(|e| panic!("{e:?}: {e}"))
        .body;
    assert_eq!(b.faces().len(), 4097);
    near(measure(&b).area, 40_970.0 * f64::sqrt(2.0), 1e-10);
}

/// SolidCraft's `a_surface_ending_on_a_tool_uses_its_exact_boundary`: a strip of the cylinder of
/// radius 5, half a radian either side of its line at `x = 5`, and the plane `x = 5`, which
/// touches it along that line. It does not pass through the strip, so it does not cut it,
/// wherever the pick is (PF6582); the pin's `trim_sheet` keeps half (docs/12
/// `trim-cuts-at-a-touch`). SolidCraft keeps the whole strip.
#[test]
fn a_plane_that_touches_a_cylinders_strip_does_not_cut_it() {
    let (s, c) = (5.0 * fmath::sin(0.5), 5.0 * fmath::cos(0.5));
    let arc = Segment::arc(Point2::ORIGIN, p2(c, -s), p2(c, s), Sense::Forward);
    let strip = scx_make::extrude_sheet(
        &Polycurve::new(vec![arc], doc().resolution()).unwrap(),
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let plane = Surface::Plane(Plane::new(frame([5.0, 0.0, 0.0], Vec3::X, Vec3::Y)));
    let kept = |a: f64| {
        let pick = Point3::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), 5.0);
        let tool = Tool::Surface(&plane);
        trim_by(&strip, tool, &[pick], &mut PlainCx::new().cx(&doc()))
    };
    for a in [0.3, -0.3, 0.0] {
        let got = kept(a);
        assert!(
            matches!(
                got,
                Err(BooleanError::Refused(BooleanRefusal::Trim(
                    TrimRefusal::OnlyTouches
                )))
            ),
            "{got:?}"
        );
    }
}
