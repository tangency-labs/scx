// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-ops/tests/sweep.rs`
// (`a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`) and the refusals of
// `solidcore-ops/src/sweep.rs` (`leave_refused`).
// Upstream record: none (not in SMLib).
// Changes: an angle holds at every point of an end of lines and circular arcs, where the pin
// turns the control points only (`bug:loft-leave-creases-circles`, PF980), so those bodies
// are held to the wall's own integral, not to the pin. The default leave against the free
// loft, both sides of every refusal and the plain-only refusals are new.
//! End angles and strengths of lofts (`PF123`, [`LoftEnd::Leave`]): a default leave is the free
//! loft, an angle holds along the whole end, and every refusal has both sides.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, RegionId};
use scx_curve::{Curve, Line};
use scx_make::loft::{
    End, EndFrame, Guides, LEAVE_MOST_ANGLE, LEAVE_STRENGTH_BELOW, Leave, LeaveRule, Leaves, Loft,
    LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, LoftSheet, RailNode, Section,
    SectionPoint, Spiral, Swell, Wire, WireAt, loft, loft_end_frames, loft_guided, loft_rails,
    loft_sheet, loft_sheet_end_frames, loft_spirals, loft_to_point, loft_uncapped,
};
use scx_make::{Made, MakeError, PatchSide, RailFit};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn circle(z: f64, r: f64) -> Section {
    let c = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
    Section::new(level(z), vec![c])
}

/// The rectangle of half-sides `a` and `b` about `(d, 0)` in z = `z`, counter-clockwise from
/// its corner `(d - a, -b)`.
fn rect(z: f64, a: f64, b: f64, d: f64) -> Section {
    let p = [(d - a, -b), (d + a, -b), (d + a, b), (d - a, b)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    Section::new(level(z), sides)
}

/// A loft against the pin's: what, the sections, the leaves, the volume and the area.
type Case = (&'static str, Vec<Section>, [Leave; 2], f64, f64);

fn leave(degrees: f64, strength: f64) -> Leave {
    Leave {
        angle: degrees.to_radians(),
        strength,
    }
}

fn leaving(sections: &[Section], ends: [Leave; 2]) -> Result<Made<LoftFaces>, MakeError> {
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
    loft(sections, &how, &mut PlainCx::new().cx(&Document::default()))
}

fn free(sections: &[Section]) -> Brep {
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn refusal<T: core::fmt::Debug>(r: Result<T, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(why))) => why,
        other => panic!("not a refusal: {other:?}"),
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn ar(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    area(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// A leave of angle 0 and strength 1 at both ends is the free loft, bit for bit: through two
/// circles (the frustum of radii 5 and 3 over 10, `π h (R² + R r + r²) / 3`), two squares and
/// three squares.
#[test]
fn a_default_leave_is_the_free_loft() {
    let frustum = [circle(0.0, 5.0), circle(10.0, 3.0)];
    let squares = [rect(0.0, 5.0, 5.0, 0.0), rect(10.0, 3.0, 3.0, 0.0)];
    let three = [
        rect(0.0, 5.0, 5.0, 0.0),
        rect(2.0, 4.0, 4.0, 0.0),
        rect(10.0, 5.0, 5.0, 0.0),
    ];
    for sections in [&frustum[..], &squares[..], &three[..]] {
        let left = leaving(sections, [Leave::default(); 2]).unwrap().body;
        let was = free(sections);
        assert_eq!(vol(&left), vol(&was));
        assert_eq!(ar(&left), ar(&was));
    }
    let left = leaving(&frustum, [Leave::default(); 2]).unwrap().body;
    assert_near(vol(&left), PI * 10.0 * 49.0 / 3.0, "frustum");
}

/// Volumes and areas of turned and stretched lofts. With no angle on a curved end the pin's
/// (its sections matched, then `loft_leaving`): strengths alone on circles and on three
/// squares, an angle on squares. With one (the square to the circle, the circles at 20 and -10
/// degrees) the wall whose tangent plane is the free wall's turned by the angle at every point
/// of the end, integrated apart from the kernel from the sections' own arcs and lines; the
/// pin's, turned at the control points, are 577891.478766 and 538.514649.
#[test]
fn leaves_give_the_pins_bodies() {
    let frustum = [circle(0.0, 5.0), circle(10.0, 3.0)];
    let cases: [Case; 5] = [
        (
            "square of side 100 to the circle of radius 30 80 above, 30 degrees at the square",
            vec![rect(0.0, 50.0, 50.0, 0.0), circle(80.0, 30.0)],
            [leave(30.0, 1.0), Leave::default()],
            577_645.421_940_966,
            39_894.535_780_868_6,
        ),
        (
            "circles at 20 and -10 degrees",
            frustum.to_vec(),
            [leave(20.0, 1.0), leave(-10.0, 1.3)],
            541.452_202_777_568_7,
            370.643_916_119_216_5,
        ),
        (
            "circles at strengths 1.5 and 0.7",
            frustum.to_vec(),
            [leave(0.0, 1.5), leave(0.0, 0.7)],
            513.126_800_086_332_9,
            363.118_826_132_678_5,
        ),
        (
            "squares at 30 degrees",
            vec![rect(0.0, 5.0, 5.0, 0.0), rect(10.0, 3.0, 3.0, 0.0)],
            [leave(30.0, 1.0), Leave::default()],
            809.368_889_828_815_9,
            503.141_029_198_736_4,
        ),
        (
            "three squares at strength 2",
            vec![
                rect(0.0, 5.0, 5.0, 0.0),
                rect(2.0, 4.0, 4.0, 0.0),
                rect(10.0, 5.0, 5.0, 0.0),
            ],
            [leave(0.0, 2.0); 2],
            692.645_385_248_707_6,
            550.788_088_050_483_5,
        ),
    ];
    for (what, sections, ends, v, a) in cases {
        let b = leaving(&sections, ends).unwrap().body;
        assert_valid(&b);
        assert_near(vol(&b), v, what);
        assert_near(ar(&b), a, what);
    }
}

/// Two circles of radius 0.8, 2 apart, both ends turned 80 degrees inward at strength 2.9: the
/// walls bulge past the axis and turn over, and the loft is refused naming both ends (the pin's
/// `a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`); at 20 degrees and
/// strength 1.2 it builds the solid of revolution of its cubic, the volume and area integrated
/// apart from the kernel (the pin's body, creased at the circle's knots, has 2.930674 and
/// 12.778637; PF980).
#[test]
fn a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused() {
    let rings = [circle(0.0, 0.8), circle(2.0, 0.8)];
    assert_eq!(
        refusal(leaving(&rings, [leave(-80.0, 2.9); 2])),
        LoftRefusal::LeaveFolds {
            first: true,
            last: true
        }
    );
    let mild = leaving(&rings, [leave(-20.0, 1.2); 2]).unwrap().body;
    assert_valid(&mild);
    assert_near(vol(&mild), 2.816_973_984_785_65, "mild rings");
    assert_near(ar(&mild), 12.634_588_509_918_4, "mild rings");
}

/// A sheet through three open polylines, quadratic across, turned 20 degrees and stretched 1.5
/// at its first section and eased to 0.8 at its last: the pin's area (its
/// `loft_sheet_leaving`).
#[test]
fn a_sheets_leaves_give_the_pins_sheet() {
    let b = sheet_loft(&pins_sheet(), 2, [leave(20.0, 1.5), leave(0.0, 0.8)])
        .unwrap()
        .body;
    assert_near(ar(&b), 113.190_519_059_891_2, "sheet");
}

fn sheet_loft(
    sections: &[Vec<PatchSide>],
    degree: usize,
    leaves: [Leave; 2],
) -> Result<Made<LoftSheet>, MakeError> {
    loft_sheet(
        sections,
        degree,
        leaves,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn line(a: [f64; 3], b: [f64; 3]) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn open(at: &[[f64; 3]]) -> Vec<PatchSide> {
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

/// The pin's sheet: three open polylines of two lines each, 5 apart.
fn pins_sheet() -> Vec<Vec<PatchSide>> {
    [1.0, 3.0, 1.0]
        .iter()
        .zip([0.0, 5.0, 10.0])
        .map(|(&y, z)| open(&[[0.0, 0.0, z], [5.0, y, z], [10.0, 0.0, z]]))
        .collect()
}

/// The three sections of the sheet, the first's last point lifted by `lift` out of its plane.
fn sheet(lift: f64) -> Vec<Vec<PatchSide>> {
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
}

/// Strengths and angles out of range are refused by end, the edges of the range built; an
/// angle or strength beside a square end is refused, a free end beside a square is not.
#[test]
fn leaves_out_of_range_are_refused_by_end() {
    let rings = [circle(0.0, 5.0), circle(10.0, 5.0)];
    for bad in [0.0, -1.0, LEAVE_STRENGTH_BELOW, f64::NAN] {
        let why = refusal(leaving(&rings, [Leave::default(), leave(0.0, bad)]));
        assert!(matches!(why, LoftRefusal::LeaveStrength { .. }), "{why:?}");
    }
    leaving(&rings, [leave(0.0, 2.99), leave(0.0, 0.01)]).unwrap();
    let most = LEAVE_MOST_ANGLE.to_degrees();
    for bad in [most + 0.1, -most - 0.1, f64::NAN, f64::INFINITY] {
        let why = refusal(leaving(&rings, [leave(bad, 1.0), Leave::default()]));
        assert!(matches!(why, LoftRefusal::LeaveAngle { .. }), "{why:?}");
    }
    leaving(&rings, [leave(10.0, 1.0), Leave::default()]).unwrap();
    let doc = Document::default();
    let squared = Loft::new(LoftRules::as_saved()).with_ends(
        LoftEnd::Square {
            weight: 1.0,
            order: 1,
        },
        LoftEnd::Leave(leave(10.0, 1.0)),
    );
    assert_eq!(
        refusal(loft(&rings, &squared, &mut PlainCx::new().cx(&doc))),
        LoftRefusal::LeaveBesideSquare
    );
    let beside = Loft::new(LoftRules::as_saved()).with_ends(
        LoftEnd::Square {
            weight: 1.0,
            order: 1,
        },
        LoftEnd::Free,
    );
    loft(&rings, &beside, &mut PlainCx::new().cx(&doc)).unwrap();
}

/// An angle that turns a wall into its section's plane is refused by end: the waist of three
/// circles (radii 20, 10, 20) turned 15 degrees in at the first, and three squares shifted
/// sideways turned at both ends. The same sections with no angle build. (Shifted 7 and 8,
/// the squares' chord-length skin comes back through the first, and the loft is refused,
/// `LoftRefusal::BackThroughEnd`.)
#[test]
fn an_angle_into_the_sections_plane_is_refused() {
    let waist = [circle(0.0, 20.0), circle(5.0, 10.0), circle(40.0, 20.0)];
    assert!(matches!(
        refusal(leaving(&waist, [leave(-15.0, 1.2), leave(15.0, 0.8)])),
        LoftRefusal::LeaveTurnedFlat { .. }
    ));
    leaving(&waist, [leave(0.0, 1.2), Leave::default()]).unwrap();
    let shifted = [
        rect(0.0, 5.0, 5.0, 0.0),
        rect(2.0, 4.0, 4.0, 6.0),
        rect(10.0, 5.0, 5.0, 9.0),
    ];
    leaving(&shifted, [Leave::default(); 2]).unwrap();
    assert!(matches!(
        refusal(leaving(&shifted, [leave(10.0, 1.0), leave(-25.0, 1.6)])),
        LoftRefusal::LeaveTurnedFlat { .. }
    ));
}

/// A sheet: an angle at a section out of its plane is refused, the same section in its plane
/// builds; a leave on a sheet lofted below the cubic its sections allow is refused, at the
/// degree they allow it builds.
#[test]
fn a_sheets_leaves_need_a_flat_end_and_the_full_degree() {
    let turned = [leave(20.0, 1.0), Leave::default()];
    assert!(matches!(
        refusal(sheet_loft(&sheet(3.0), 2, turned)),
        LoftRefusal::LeaveOffPlane { .. }
    ));
    sheet_loft(&sheet(0.0), 2, turned).unwrap();
    assert_eq!(
        refusal(sheet_loft(&sheet(0.0), 1, turned)),
        LoftRefusal::LeaveDegree {
            degree: 1,
            sections: 3
        }
    );
    sheet_loft(&sheet(0.0), 1, [Leave::default(); 2]).unwrap();
}

struct Corner(Vec<NurbsCurve<3>>);

impl Guides for Corner {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.0
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let t = match wire.at {
            WireAt::Section(k) => k as f64,
            WireAt::Station { span, f } => span as f64 + f,
        };
        Ok(vec![RailNode { t, u: 0.0 }])
    }

    fn station(
        &self,
        _span: usize,
        _f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// Rails, guides, spirals and a loft to a point take no angle or strength, by name; with the
/// default leave they are not refused for it.
#[test]
fn only_a_plain_loft_takes_a_leave() {
    let sections = [rect(0.0, 1.0, 1.0, 0.0), rect(5.0, 1.0, 1.0, 0.0)];
    let rail = {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, vec![[-1.0, -1.0, 0.0], [-1.0, -1.0, 5.0]], None).unwrap()
    };
    let spirals: Vec<Spiral> = [-0.75, -0.25, 0.25, 0.75]
        .iter()
        .map(|q: &f64| Spiral {
            axis: level(0.0),
            radius: [2f64.sqrt(); 2],
            angle: [q * PI, q * PI + 1e-3],
            height: [0.0, 5.0],
        })
        .collect();
    let tol = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let doc = Document::default();
    for ends in [[leave(10.0, 1.0), Leave::default()], [Leave::default(); 2]] {
        let how = Loft::new(LoftRules::as_saved())
            .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
        let plain = ends == [Leave::default(); 2];
        let results = [
            loft_rails(
                &sections,
                &how,
                core::slice::from_ref(&rail),
                RailFit::Scale,
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_guided(
                &sections,
                &how,
                &Corner(vec![rail.clone()]),
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_spirals(
                &sections,
                &how,
                &spirals,
                RailFit::Scale,
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_to_point(
                &sections[..1],
                Point3::new(0.0, 0.0, 5.0),
                LoftEnd::Leave(ends[0]),
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
        ];
        for (k, r) in results.into_iter().enumerate() {
            let not_plain = matches!(
                r,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::LeaveNotPlain
                )))
            );
            assert_eq!(not_plain, !plain, "loft {k} with {ends:?}: {r:?}");
        }
    }
}

/// The closed polyline through `at`.
fn ring(at: &[[f64; 3]]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The faces' sources, section `s` curve `c` as `4 s + c`.
fn traced(m: &Made<LoftSheet>) -> Vec<Vec<usize>> {
    let faces = m.faces.faces.iter();
    faces
        .map(|f| f.sources.iter().map(|s| s.section * 4 + s.curve).collect())
        .collect()
}

/// Under leaves a closed section keeps its start (the pin's `skinned_sheet` with `matched`,
/// ruling 12-05): a square above another that runs back against it and starts a corner on is
/// turned round, not restarted, so its walls twist a quarter turn. With no leaves it is
/// restarted at the corner nearest the one below, as `loft_sheet` always has.
#[test]
fn a_sheets_leaves_keep_a_closed_sections_start() {
    let sections = [
        ring(&[
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ]),
        ring(&[
            [0.0, 10.0, 10.0],
            [10.0, 10.0, 10.0],
            [10.0, 0.0, 10.0],
            [0.0, 0.0, 10.0],
        ]),
    ];
    let free = sheet_loft(&sections, 1, [Leave::default(); 2]).unwrap();
    assert_eq!(traced(&free), [[0, 6], [1, 5], [2, 4], [3, 7]]);
    let left = sheet_loft(&sections, 1, [leave(0.0, 1.5); 2]).unwrap();
    assert_eq!(traced(&left), [[0, 7], [1, 6], [2, 5], [3, 4]]);
}

/// A section in the plane tilted `degrees` about x through `offset`, the closed polygon of
/// `corners` (frame coordinates) from the first corner given.
fn tilted_polygon(degrees: f64, offset: [f64; 3], corners: [[f64; 2]; 4]) -> Section {
    let (c, s) = (
        fmath::cos(degrees.to_radians()),
        fmath::sin(degrees.to_radians()),
    );
    let frame = Frame::new(
        Point3::from_array(offset),
        Vec3::new(0.0, -s, c),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let p = corners.map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    Section::new(frame, sides)
}

/// The pin's `matched_sections_on_turned_planes_keep_their_starts_through_the_skin` (PF1814): a
/// square on z = 0 from its corner (10, -10, 0) and a square on a plane tilted about x, wound the
/// same way and given from the corner a quarter turn on, tilted 30 degrees above the first square
/// and 40 degrees beside it. The pin's `loft_leaving` keeps the starts of the sections it is handed
/// (its contract: sections the match has already paired); its test hands it these as drawn, which
/// no match gives, and gets the corners joined 0, 1, 2, 3. scx's [`loft`] is the pin's app route:
/// the match (`match_loft_sections`, `match_loft_section_runs` with a connector) and then the skin
/// that keeps the match's starts. Run on the pin at 303f928276, that route joins the first square's
/// corners to the second's 3, 0, 1, 2 (30 degrees: the corner nearest) and 0, 3, 2, 1 (40: the
/// second loop turned round, it faces back from the step), with a default leave, a strength and the
/// free loft alike; a connector through both squares' first corners joins 0, -, 1, 2 at 30 degrees
/// (the match cuts both squares at a lone vertex) and changes nothing at 40. These joins, and the
/// pin's volumes, are what this holds scx to.
#[test]
fn squares_on_turned_planes_join_as_the_pins_match_and_skin_join_them() {
    use scx_make::loft::SectionPoint;
    // (degrees, offset, joins and volume without the connector, joins and volume with it), the
    // pin's figures.
    let cases = [
        (
            30.0f64,
            [0.0, 0.0, 20.0],
            [Some(3), Some(0), Some(1), Some(2)],
            6135.110453162178,
            [Some(0), None, Some(1), Some(2)],
            5677.503678819661,
        ),
        (
            40.0,
            [0.0, 40.0, 6.0],
            [Some(0), Some(3), Some(2), Some(1)],
            4047.979631719682,
            [Some(0), Some(3), Some(2), Some(1)],
            4047.979631719682,
        ),
    ];
    for (degrees, offset, plain, plain_vol, through, through_vol) in cases {
        let first = tilted_polygon(
            0.0,
            [0.0; 3],
            [[10.0, -10.0], [10.0, 10.0], [-10.0, 10.0], [-10.0, -10.0]],
        );
        let second = tilted_polygon(
            degrees,
            offset,
            [[8.0, 8.0], [-8.0, 8.0], [-8.0, -8.0], [8.0, -8.0]],
        );
        let (c, s) = (
            fmath::cos(degrees.to_radians()),
            fmath::sin(degrees.to_radians()),
        );
        let at = |x: f64, y: f64| Point3::new(x + offset[0], y * c + offset[1], y * s + offset[2]);
        let corners = [(10.0, -10.0), (10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0)]
            .map(|(x, y)| Point3::new(x, y, 0.0));
        let given = [at(8.0, 8.0), at(-8.0, 8.0), at(-8.0, -8.0), at(8.0, -8.0)];
        // For each corner of the first square, the corner of the second an edge joins it to.
        let joins = |b: &Brep| {
            corners.map(|from| {
                (0..4).find(|&j| {
                    b.edges().any(|e| {
                        let (a, z) = (e.start().point(), e.end().point());
                        (a.distance(from) < 1e-6 && z.distance(given[j]) < 1e-6)
                            || (a.distance(given[j]) < 1e-6 && z.distance(from) < 1e-6)
                    })
                })
            })
        };
        let sections = [first, second];
        let start = SectionPoint {
            segment: 0,
            fraction: 0.0,
        };
        let held = [
            LoftEnd::Leave(Leave::default()),
            LoftEnd::Leave(leave(0.0, 1.2)),
        ];
        for (connectors, want, pin_vol) in [
            (Vec::new(), plain, plain_vol),
            (vec![vec![start; 2]], through, through_vol),
        ] {
            let base = Loft::new(LoftRules::as_saved()).with_connectors(connectors.clone());
            for how in [base.clone()]
                .into_iter()
                .chain(held.map(|e| base.clone().with_ends(e, e)))
            {
                let what = format!("tilted {degrees}, {:?}, {:?}", how.ends, how.connectors);
                let made = loft(
                    &sections,
                    &how,
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body;
                assert_valid(&made);
                assert_eq!(joins(&made), want, "{what}");
                let v = vol(&made);
                assert!(
                    (v - pin_vol).abs() < 1e-9 * pin_vol,
                    "{what}: {v} against the pin's {pin_vol}"
                );
            }
        }
    }
}

/// The 20 x 20 square about the z axis in z = `z` whose four sides are arcs sagging in by `sag`
/// at their middles (radius `(100 + sag²) / 2 sag`), counter-clockwise from `(-10, -10)`: its
/// corners close to `90° - 4 atan(sag / 10)`, 0.825° at sag 4.1 and 0.042° at 4.14.
fn concave_square(z: f64, sag: f64) -> Section {
    concave_square_cut(z, sag, false)
}

/// [`concave_square`], each side cut at its middle with `split`: the same curve, with a
/// smooth vertex in the middle of each arc.
fn concave_square_cut(z: f64, sag: f64, split: bool) -> Section {
    Section::new(level(z), concave_sides(sag, split))
}

/// The sides of [`concave_square_cut`] in the section's own plane.
fn concave_sides(sag: f64, split: bool) -> Vec<Segment> {
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => Point2::new(x, y),
        1 => Point2::new(-y, x),
        2 => Point2::new(-x, -y),
        _ => Point2::new(y, -x),
    };
    let radius = (100.0 + sag * sag) / (2.0 * sag);
    let ends: &[[f64; 2]] = if split {
        &[[-10.0, -10.0], [0.0, -10.0 + sag], [10.0, -10.0]]
    } else {
        &[[-10.0, -10.0], [10.0, -10.0]]
    };
    (0..4)
        .flat_map(|k| {
            ends.windows(2).map(move |e| {
                Segment::arc(
                    turn(k, 0.0, -10.0 + sag - radius),
                    turn(k, e[0][0], e[0][1]),
                    turn(k, e[1][0], e[1][1]),
                    Sense::Reversed,
                )
            })
        })
        .collect()
}

/// The farthest the walls of `turned` are off those of `free` turned by `angles` about the
/// sections' tangents, in degrees, at the two ends in turn: read on the bodies' faces, 64 places
/// a wall. `n` is the first section's normal, towards the last; the sections run
/// counter-clockwise about it.
fn off_angle(free: &Brep, turned: &Brep, n: Vec3, angles: [f64; 2]) -> [f64; 2] {
    let walls = |b: &Brep| -> Vec<Arc<NurbsSurface<3>>> {
        let of = |s: &Surface| match s {
            Surface::Nurbs(net) => Some(net.clone()),
            _ => None,
        };
        b.faces().filter_map(|f| of(f.surface())).collect()
    };
    let (free, turned) = (walls(free), walls(turned));
    assert!(!free.is_empty() && free.len() == turned.len());
    let mut most = [0.0_f64; 2];
    for (f, t) in free.iter().zip(&turned) {
        let dom = f.domain();
        for i in 0..=64 {
            let u = dom.x_min() + (dom.x_max() - dom.x_min()) * f64::from(i) / 64.0;
            for (end, v) in [dom.y_min(), dom.y_max()].into_iter().enumerate() {
                let side = if end == 0 {
                    Approach::Above
                } else {
                    Approach::Below
                };
                // the point, the section's tangent and the way into the loft
                let read = |s: &NurbsSurface<3>| {
                    let along = if i == 64 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let row = s.iso(ParamAxis::V, v).unwrap();
                    let [p, d] = row.derivs::<2>(u, along).unwrap().map(Vec3::from_array);
                    let up = s.iso(ParamAxis::U, u).unwrap();
                    let [_, l] = up.derivs::<2>(v, side).unwrap().map(Vec3::from_array);
                    (p, d / d.length(), if end == 0 { l } else { l * -1.0 })
                };
                let ((p, tangent, l), (q, _, got)) = (read(f), read(t));
                assert!((p - q).length() < 1e-9 * (1.0 + p.length()), "{p:?} {q:?}");
                let (into, out) = (if end == 0 { n } else { n * -1.0 }, tangent.cross(n));
                let (sin, cos) = fmath::sin_cos(angles[end].to_radians());
                let (a, h) = (l.dot(out), l.dot(into));
                let want = out * (a * cos + h * sin) + into * (h * cos - a * sin);
                let got = got - tangent * got.dot(tangent);
                let off = fmath::atan2(want.cross(got).length(), want.dot(got)).to_degrees();
                most[end] = most[end].max(off);
            }
        }
    }
    most
}

/// Both walls beside every point of both ends stand at the asked angle off the free loft's, read
/// on the finished bodies' faces: the concave square to the circle at 15 and 30 degrees, its sides
/// whole and cut at their middles (rows of degree 13 along the sections, which the proof that a
/// skin is regular did not take), about the origin and far off it on a turned plane. The pin's walls
/// are up to 7.5 degrees off.
#[test]
fn the_angle_holds_with_smooth_vertices_and_away_from_the_origin() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let n = Vec3::new(2.0, -1.0, 2.0) / 3.0;
    let x = Vec3::new(1.0, 2.0, 0.0);
    let away = Vec3::new(1200.0, -700.0, 350.0);
    for (at, n, x, within) in [
        (
            Vec3::ZERO,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            1e-9,
        ),
        (away, n, x, 1e-7),
    ] {
        let on = |z: f64| Frame::new(Point3::from_array((at + n * z).to_array()), n, x).unwrap();
        for split in [false, true] {
            let disc = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
            let sections = [
                Section::new(on(0.0), concave_sides(2.0, split)),
                Section::new(on(20.0), vec![disc]),
            ];
            let turned = leaving(&sections, ends).unwrap().body;
            assert_valid(&turned);
            let off = off_angle(&free(&sections), &turned, n, [15.0, 30.0]);
            assert!(
                off.iter().all(|&d| d < within),
                "split {split} at {at:?}: {off:?}"
            );
        }
    }
}

/// Issue 1497 (`bug:loft-changes-at-a-smooth-split`): a smooth vertex in the middle of a
/// section's side is where a face ends and nothing of the shape. The concave square (sag 2) lofted
/// to a circle r 5 at z 20, the four sides whole or each cut at its middle. Left free: the ruled
/// skin of the exact arcs, integrated apart from both kernels to 3539.690247847. Leaving at 15° and
/// arriving at 30°, the wall that holds both angles at every point of its ends, integrated apart
/// from the kernel: 5177.184734. A loft saved before keeps its shape by `LoftRules::as_saved`
/// (PF6127): cut, the pin's 3548.631142 left free, and 5158.620948 at the angles (integrated apart
/// too, from the points of that free loft).
#[test]
fn a_smooth_split_in_a_section_keeps_the_loft() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let whole = [3_539.690_247_847, 5_177.184_734_411];
    let cut = [3_548.631_142, 5_158.620_948];
    for (split, faces, rule, [left_free, held]) in [
        (
            false,
            6,
            LoftRules::as_saved().with_whole_curves(true),
            whole,
        ),
        (
            true,
            10,
            LoftRules::as_saved().with_whole_curves(true),
            whole,
        ),
        (false, 6, LoftRules::as_saved(), whole),
        (true, 10, LoftRules::as_saved(), cut),
    ] {
        let sections = [concave_square_cut(0.0, 2.0, split), circle(20.0, 5.0)];
        for (how, want) in [
            (
                Loft::new(LoftRules::as_saved().with_whole_curves(true)),
                left_free,
            ),
            (
                Loft::new(LoftRules::as_saved().with_whole_curves(true))
                    .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1])),
                held,
            ),
        ] {
            let how = how.with_rules(rule);
            let b = loft(
                &sections,
                &how,
                &mut PlainCx::new().cx(&Document::default()),
            );
            let b = b.unwrap().body;
            assert_eq!(b.faces().count(), faces, "split {split}");
            assert_valid(&b);
            let v = vol(&b);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "split {split}, {rule:?}: {v} vs {want}"
            );
        }
    }
}

/// PF6329: at a corner the turned walls of its two sides meet along one line, which closes
/// onto the sides as the corner closes to a cusp. The concave square lofted to a circle r 5
/// at z 20, leaving at 15° and arriving at 30°: at sag 4.14 (corner 0.042°) the corner's
/// leave runs within the surface check's half degree of a side, the wall there has the
/// check's flat corner (no normal), and the end is refused, at whichever end the square is
/// (the pin refuses it too, as not proved regular).
#[test]
fn a_leave_turning_a_near_cusp_corner_along_its_side_is_refused() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let near = [concave_square(0.0, 4.14), circle(20.0, 5.0)];
    assert!(matches!(
        refusal(leaving(&near, ends)),
        LoftRefusal::LeaveAlongSide { end: End::Start }
    ));
    let last = [circle(0.0, 5.0), concave_square(20.0, 4.14)];
    assert!(matches!(
        refusal(leaving(&last, [ends[1], ends[0]])),
        LoftRefusal::LeaveAlongSide { end: End::End }
    ));
}

/// With the angle held at every point of the end, the two walls at a sharp corner of bent
/// sides go through each other just past the end: the part of the corner's common vector that
/// runs back along a side follows that side's tangent, which has turned away from the corner's
/// own. The concave square lofted to a circle r 5 at z 20, leaving at 15° and arriving at 30°,
/// at whichever end the square is: at sag 2 and 3 (corners 44.8° and 23.2°) it builds and Full
/// finds nothing; from 3.5 to 4.125 (12.8° to 0.34°) the walls cross at the corner's rail, as
/// near the end as 1e-4 of the way up it, and the loft is refused, with the swell limited too
/// (the pin builds these, its walls up to 66° off the angle). The refusal suggests an angle at
/// the square, and it builds (PF8730). At sag 3.5 with 8° there it builds.
#[test]
fn walls_that_cross_at_a_sharp_corner_of_bent_sides_are_refused() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let lofts = |sag: f64, first: Leave| {
        let how = |a: Leave, b: Leave| {
            Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Leave(a), LoftEnd::Leave(b))
        };
        [
            (
                [concave_square(0.0, sag), circle(20.0, 5.0)],
                how(first, ends[1]),
            ),
            (
                [circle(0.0, 5.0), concave_square(20.0, sag)],
                how(ends[1], first),
            ),
        ]
    };
    let doc = Document::default();
    for (sag, first) in [(2.0, ends[0]), (3.0, ends[0]), (3.5, leave(8.0, 1.0))] {
        for (sections, how) in lofts(sag, first) {
            let b = loft(&sections, &how, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let found =
                scx_check::check(&b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "sag {sag}: {:?} {:?}",
                found.list,
                found.undecided
            );
        }
    }
    // What the walls take at the square (PF8730), the circle's end as asked, read apart from the
    // kernel off this loft's own cubic between its two arcs: 8.85, 0.827, 0.171, 0.123 and 0.0587
    // degrees. The refusal suggests it rounded toward 0, and that loft builds, at the volume of the
    // same integral.
    for (sag, most, volume) in [
        (3.5, 8.8, 4_310.886_348),
        (4.0, 0.82, 3_613.367_556),
        (4.1, 0.17, 3_504.856_483),
        (4.11, 0.12, 3_491.936_981),
        (4.125, 0.058, 3_474.864_311),
    ] {
        for (at_last, (sections, how)) in lofts(sag, ends[0]).into_iter().enumerate() {
            let square = [End::Start, End::End][at_last];
            for how in [how.clone(), how.with_limited_swell()] {
                let what = format!("sag {sag} {square:?} {:?}", how.swell);
                let e = loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap_err();
                let said = e.to_string();
                let LoftRefusal::WallsCross { place, apart, .. } = refusal::<()>(Err(e)) else {
                    panic!("{what}: {said}");
                };
                // The square's corners are on the diagonals, and so is the rail of each.
                let off = (place.x.abs() - place.y.abs()).abs();
                assert!(off < 1e-9 && place.x.abs() > 1.0, "{what}: {place:?}");
                let apart = apart.unwrap_or_else(|| panic!("{what}: suggests no angle"));
                assert_eq!(apart.end, square, "{what}");
                let named = apart.angle.to_degrees();
                assert!((named - most).abs() < 1e-9, "{what}: {named}");
                let words = format!("try {most} degrees at the loft's");
                assert!(said.contains(&words), "{what}: {said}");
                let mut again = how.clone();
                again.ends[at_last] = LoftEnd::Leave(Leave {
                    angle: apart.angle,
                    strength: 1.0,
                });
                let b = loft(&sections, &again, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .body;
                assert_eq!((b.faces().count(), b.edges().count()), (6, 12), "{what}");
                if how.swell == Swell::AsAsked {
                    assert_near(vol(&b), volume, &what);
                }
            }
        }
    }
    // At the angle suggested, within a fiftieth of the most, the walls beside the corner are too near
    // each other for Full to tell: it finds nothing and leaves only the corners' pairs (four
    // at most), within 1e-5 of the corner. A little lower it is clean.
    for (sag, angle, clean) in [
        (4.0, 0.82, false),
        (4.1, 0.17, false),
        (4.125, 0.058, false),
        (4.0, 0.8, true),
        (4.1, 0.14, true),
        (4.125, 0.04, true),
    ] {
        let [(sections, how), _] = lofts(sag, leave(angle, 1.0));
        let b = loft(&sections, &how, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let found =
            scx_check::check(&b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "sag {sag} {angle}: {:?}", found.list);
        let open = &found.undecided;
        assert!(open.len() <= 4, "sag {sag} {angle}: {open:?}");
        if clean {
            assert!(open.is_empty(), "sag {sag} {angle}: {open:?}");
        }
        for u in open {
            let scx_check::Undecided::SsiRefused {
                cause: scx_ssi::SsiError::Unresolved { at, .. },
                ..
            } = u
            else {
                panic!("sag {sag} {angle}: {u:?}");
            };
            let off = Vec3::new(at.x.abs() - 10.0, at.y.abs() - 10.0, at.z).length();
            assert!(off < 1e-5, "sag {sag} {angle}: {u:?}");
        }
    }
}

/// The rhombus of half diagonals `a` along x and `b` along y in z = `z`, counter-clockwise
/// from `(-a, 0)`.
fn rhombus(z: f64, a: f64, b: f64) -> Section {
    let p = [(-a, 0.0), (0.0, -b), (a, 0.0), (0.0, b)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    Section::new(level(z), sides)
}

/// The farthest a point of `b`'s edges lies from the z axis along x or y.
fn edge_reach(b: &Brep) -> f64 {
    let mut most = 0.0_f64;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("an edge with no curve");
        };
        for i in 0..=2000 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 2000.0);
            most = most.max(p.x.abs()).max(p.y.abs());
        }
    }
    most
}

/// PF6128 (`bug:loft-swells-at-a-narrow-corner`): a corner's common vector is
/// `1 / sin(θ/2)` long, and by default the corner's seam swings out with it. A rhombus of half
/// diagonals 10 and `b` lofted to a circle r 1 at z 20, 15° and 30°: straight sides, so the
/// walls hold the angle at any corner. With [`Loft::with_limited_swell`] the walls stay within
/// a third of the corner's way to the circle of the free loft. The default lofts' volumes are
/// the wall's own, integrated apart from the kernel; at `b` 1.5 (corners 17°) the limit asks
/// nothing and the loft is the default one, at 0.5 (5.7°) it draws the seam in from 23.14.
/// The concave square at sag 2 and 3 is within the limit as turned.
#[test]
fn a_limited_swell_keeps_a_sharp_cornered_loft_near_its_sections() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let way = |across: f64| (across * across + 400.0).sqrt() / 3.0;
    let square = 2f64.sqrt() * (10.0 - 5.0 / 2f64.sqrt());
    let cases = [
        (
            concave_square(0.0, 2.0),
            5.0,
            way(square),
            5_177.184_734_411,
            10.2185,
            false,
        ),
        (
            concave_square(0.0, 3.0),
            5.0,
            way(square),
            4_816.910_040_839,
            11.2784,
            false,
        ),
        (
            rhombus(0.0, 10.0, 1.5),
            1.0,
            way(9.0),
            1_190.064_604_480,
            13.1132,
            false,
        ),
        (
            rhombus(0.0, 10.0, 0.5),
            1.0,
            way(9.0),
            1_570.728_366_637,
            23.1398,
            true,
        ),
    ];
    for (k, (first, r, within, volume, reach, drawn)) in cases.into_iter().enumerate() {
        let sections = [first, circle(20.0, r)];
        let how = Loft::new(LoftRules::as_saved())
            .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
        for how in [how.clone(), how.with_limited_swell()] {
            let what = format!("case {k} {:?}", how.swell);
            let doc = Document::default();
            let made = loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
            let b = made.body;
            let found =
                scx_check::check(&b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{what}: {:?} {:?}",
                found.list,
                found.undecided
            );
            assert_eq!((b.faces().count(), b.edges().count()), (6, 12), "{what}");
            let far = edge_reach(&b);
            let limited = made.faces.certificate.limited;
            if how.swell == Swell::AsAsked || !drawn {
                assert_near(vol(&b), volume, &what);
                assert!((far - reach).abs() < 1e-4 * reach, "{what}: {far} {reach}");
            } else {
                assert!(far < 0.75 * reach && vol(&b) > 0.0, "{what}: {far}");
            }
            match limited {
                None => assert_eq!(how.swell, Swell::AsAsked, "{what}"),
                Some(l) => {
                    assert_eq!(how.swell, Swell::Limited, "{what}");
                    assert_near(l.within, within, &what);
                    assert_eq!(l.drawn_back, drawn, "{what}");
                }
            }
        }
    }
}

/// PF6128: examples where the limited loft is refused as the default is (regularity is checked on
/// the walls chosen, so neither rule's successes are shown to include the other's). From sag 4.13 the corner's leave runs
/// along a side. (Past `10 (√2 − 1)`, 4.142, the sides cross at the corner: no section, which the
/// case lab's `arcs` refuses before any loft.)
#[test]
fn a_limited_swell_is_refused_along_a_side_as_the_default_is() {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)].map(LoftEnd::Leave);
    for sag in [4.13, 4.14, 4.142] {
        let sections = [concave_square(0.0, sag), circle(20.0, 5.0)];
        let how = Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]);
        let [asked, limited] = [how.clone(), how.with_limited_swell()].map(|how| {
            let doc = Document::default();
            refusal(loft(&sections, &how, &mut PlainCx::new().cx(&doc)))
        });
        assert_eq!(asked, limited, "sag {sag}");
        assert_eq!(asked, LoftRefusal::LeaveAlongSide { end: End::Start });
    }
}

/// PF6128: the walls alone ([`loft_uncapped`]) are limited as the solid's are, and a loft with
/// no leave has nothing to limit.
#[test]
fn a_limited_swell_holds_for_the_walls_alone_and_asks_nothing_of_a_free_loft() {
    let sections = [rhombus(0.0, 10.0, 0.5), circle(20.0, 1.0)];
    let limited = Loft::new(LoftRules::as_saved()).with_limited_swell();
    let doc = Document::default();
    let free = loft(&sections, &limited, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(free.faces.certificate.limited, None);
    // (nor has one whose leaves ask what the free loft does)
    let same = LoftEnd::Leave(Leave::default());
    let how = limited.clone().with_ends(same, same);
    let idle = loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(idle.faces.certificate.limited, None);
    let how = limited.with_ends(
        LoftEnd::Leave(leave(15.0, 1.0)),
        LoftEnd::Leave(leave(30.0, 1.0)),
    );
    let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
    assert!(walls.faces.certificate.limited.unwrap().drawn_back);
    // (as turned its seams reach 23.14)
    let far = edge_reach(&walls.body);
    assert!(far < 17.0, "{far}");
}

/// PF6128, [`Swell::Limited`]: a 10 x 10 square lofted to an equal one 10 up, turned
/// steeply at the first, is the loft as turned at every angle. Its side at `t` is
/// `10 + 20 h sin α` for `h = t (1 − t)²`, its height `10 (t + h (cos α − 1))`; as `h` is 0 at
/// both ends the volume is `10 ∫ (10 + 20 h sin α)² dt = 1000 + 1000 s / 3 + 4000 s² / 105`,
/// `s = sin α`, more for more turn.
#[test]
fn a_limited_swell_leaves_a_steep_square_as_it_is() {
    let mut last = 0.0;
    for degrees in [45.0, 60.0, 65.0, 75.0, 85.0] {
        let s = fmath::sin(f64::to_radians(degrees));
        let want = 1000.0 + 1000.0 * s / 3.0 + 4000.0 * s * s / 105.0;
        let how = Loft::new(LoftRules::as_saved()).with_ends(
            LoftEnd::Leave(leave(degrees, 1.0)),
            LoftEnd::Leave(leave(0.0, 1.0)),
        );
        for how in [how.clone(), how.with_limited_swell()] {
            let sections = [rect(0.0, 5.0, 5.0, 0.0), rect(10.0, 5.0, 5.0, 0.0)];
            let doc = Document::default();
            let b = loft(&sections, &how, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            assert_near(vol(&b), want, &format!("{degrees} {:?}", how.swell));
        }
        assert!(want > last);
        last = want;
    }
}

/// FNV-1a over the bits of `b` as it is made: its counts, every vertex, nine places on every
/// edge and every net, its knots and weights, in the body's own order.
fn bits(b: &Brep) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    let mut add = |x: f64| {
        for byte in x.to_bits().to_le_bytes() {
            h = (h ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
        }
    };
    for v in b.vertices() {
        v.point().to_array().into_iter().for_each(&mut add);
    }
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=8 {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                curve.point(t).to_array().into_iter().for_each(&mut add);
            }
        }
    }
    for f in b.faces() {
        add(1.0);
        if let Surface::Nurbs(net) = f.surface() {
            let axes = [ParamAxis::U, ParamAxis::V];
            for a in axes {
                net.knot_vector(a)
                    .knots()
                    .iter()
                    .copied()
                    .for_each(&mut add);
            }
            let points = net.points();
            for i in 0..points.nrows() {
                for j in 0..points.ncols() {
                    points.get(i, j).unwrap().iter().copied().for_each(&mut add);
                    if let Some(w) = net.weights() {
                        add(*w.get(i, j).unwrap());
                    }
                }
            }
        }
    }
    h
}

/// The bits of `f`, a frame.
fn frame_bits(f: &EndFrame) -> Vec<u64> {
    let unit = |v: scx_num::vector3d::UnitVec3| v.as_vec().to_array().to_vec();
    let mut all = f.foot.to_array().to_vec();
    all.push(f.speed);
    all.extend(
        [Some(f.leaving), Some(f.tangent), f.normal, f.outward]
            .into_iter()
            .flatten()
            .flat_map(unit),
    );
    all.into_iter().map(f64::to_bits).collect()
}

/// A hash of two frames, to hold them by.
fn frames_hash(frames: &[EndFrame; 2]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for byte in frames
        .iter()
        .flat_map(frame_bits)
        .flat_map(u64::to_le_bytes)
    {
        h = (h ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
    h
}

fn ellipse(z: f64, a: f64, b: f64) -> Section {
    let (at, seam) = (Point2::new(0.0, 0.0), Point2::new(a, 0.0));
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(at, seam - at, b / a, [from, to], Sense::Forward)
    };
    let far = Point2::new(-a, 0.0);
    Section::new(level(z), vec![half(seam, far), half(far, seam)])
}

/// An arc of a sheet's section in z = `z`: half the circle of radius `r`, from +x to -x over +y,
/// then the line on to `(-r - 4, 0)`.
fn arc_and_line(z: f64, r: f64) -> Vec<PatchSide> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = [[r, 0.0], [r, r], [0.0, r], [-r, r], [-r, 0.0]];
    let c = 0.5f64.sqrt();
    let half = NurbsCurve::new(
        knots,
        points.iter().map(|&[x, y]| [x, y, z]).collect(),
        Some(vec![1.0, c, 1.0, c, 1.0]),
    );
    vec![
        PatchSide::new(
            Curve::Nurbs(Arc::new(half.unwrap())),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        line([-r, 0.0, z], [-r - 4.0, 0.0, z]),
    ]
}

/// A solid loft held to what it was before [`LeaveRule::AlongEnd`]: what, its sections, its
/// leaves, whether its swell is limited, its volume and its [`bits`].
type Kept = (&'static str, Vec<Section>, [Leave; 2], bool, f64, u64);

/// The lofts of [`the_rule_of_before_gives_the_lofts_of_before`], recorded from the kernel at
/// 0f3b10e3ba, the last without the new rule.
fn kept() -> Vec<Kept> {
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let bowed =
        |sag: f64, split: bool| vec![concave_square_cut(0.0, sag, split), circle(20.0, 5.0)];
    let rings = vec![circle(0.0, 5.0), circle(10.0, 3.0)];
    let three = vec![
        rect(0.0, 5.0, 5.0, 0.0),
        circle(6.0, 4.0),
        circle(14.0, 5.0),
    ];
    vec![
        (
            "whole sides, bow 2",
            bowed(2.0, false),
            ends,
            false,
            5_278.116_014_024_605,
            0x2d7f_a225_de45_bf91,
        ),
        (
            "split sides, bow 2",
            bowed(2.0, true),
            ends,
            false,
            5_105.401_227_435_682,
            0xf998_0f17_e4f0_bd93,
        ),
        (
            "whole sides, bow 4",
            bowed(4.0, false),
            ends,
            false,
            21_135.135_311_333_87,
            0x7a87_e446_1d10_9a4c,
        ),
        (
            "split sides, bow 4",
            bowed(4.0, true),
            ends,
            false,
            6_703.821_065_354_511,
            0xeb7a_d7c2_9880_b9e0,
        ),
        (
            "whole sides, bow 4, limited",
            bowed(4.0, false),
            ends,
            true,
            5_279.921_828_564_869,
            0xa3e9_2d89_76c2_8e0e,
        ),
        (
            "circles",
            rings,
            [leave(20.0, 1.0), leave(-10.0, 1.3)],
            false,
            538.514_649_160_739_6,
            0x08cd_fb7d_0fe3_f9a1,
        ),
        (
            "three sections, one end",
            three,
            [leave(25.0, 1.4), Leave::default()],
            false,
            911.633_407_204_592,
            0xe7c5_dda6_badc_e533,
        ),
        (
            "an ellipse",
            vec![ellipse(0.0, 12.0, 7.0), circle(21.0, 5.0)],
            [leave(20.0, 1.0), leave(10.0, 1.0)],
            false,
            4_334.555_287_538_589,
            0xac63_8180_e319_c26b,
        ),
    ]
}

/// Under [`LeaveRule::ControlPoints`] and `LoftRules::as_saved` a loft is the one built before the
/// angle was held along the whole end, bit for bit, solid and sheet, and nothing is said of its
/// angle; without them the loft is another one, or refused.
#[test]
fn the_rule_of_before_gives_the_lofts_of_before() {
    let doc = Document::default();
    for (what, sections, [a, b], limited, volume, was) in kept() {
        let mut how =
            Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Leave(a), LoftEnd::Leave(b));
        if limited {
            how = how.with_limited_swell();
        }
        let old = (how.clone()).with_leave_rule(LeaveRule::ControlPoints);
        let old = loft(&sections, &old, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_valid(&old.body);
        assert_near(vol(&old.body), volume, what);
        assert_eq!(bits(&old.body), was, "{what}");
        assert_eq!(old.faces.warnings, [], "{what}");
        let new = loft(&sections, &how, &mut PlainCx::new().cx(&doc));
        assert!(
            new.is_err() || new.is_ok_and(|n| bits(&n.body) != was),
            "{what}"
        );
    }
    let sheets = [
        (
            "lines",
            pins_sheet(),
            2,
            [leave(20.0, 1.5), leave(0.0, 0.8)],
            113.190_519_059_891_2,
            0x2431_68b2_d07d_2f06,
        ),
        (
            "arcs",
            vec![arc_and_line(0.0, 5.0), arc_and_line(9.0, 7.0)],
            1,
            [leave(20.0, 1.0), leave(-10.0, 1.2)],
            216.255_631_325_452,
            0x3092_eb05_2284_599a,
        ),
    ];
    for (what, sections, degree, leaves, size, was) in sheets {
        let old = Leaves::from(leaves).with_rule(LeaveRule::ControlPoints);
        let old = loft_sheet(&sections, degree, old, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_near(ar(&old.body), size, what);
        assert_eq!(bits(&old.body), was, "{what}");
        assert_eq!(old.faces.warnings, [], "{what}");
    }
}

/// With both angles 0 the two rules give one loft, bit for bit, solid and sheet, whatever the
/// strengths. With one angle 0 that end leaves as the free loft does under both.
#[test]
fn the_rules_differ_only_where_an_angle_is_asked() {
    let doc = Document::default();
    let both = |sections: &[Section], [a, b]: [Leave; 2]| {
        [LeaveRule::AlongEnd, LeaveRule::ControlPoints].map(|rule| {
            let how =
                Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Leave(a), LoftEnd::Leave(b));
            loft(
                sections,
                &how.with_leave_rule(rule),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
        })
    };
    let sections = [concave_square(0.0, 2.0), circle(20.0, 5.0)];
    let oval = [ellipse(0.0, 12.0, 7.0), circle(21.0, 5.0)];
    let sheets = [arc_and_line(0.0, 5.0), arc_and_line(9.0, 7.0)];
    for strengths in [[1.5, 0.7], [1.0, 2.0], [0.4, 1.0]] {
        let leaves = strengths.map(|s| leave(0.0, s));
        for sections in [&sections, &oval] {
            let [along, points] = both(sections, leaves);
            assert_eq!(bits(&along.body), bits(&points.body), "{strengths:?}");
            assert_eq!(along.faces.warnings, []);
        }
        let [along, points] = [LeaveRule::AlongEnd, LeaveRule::ControlPoints].map(|rule| {
            let leaves = Leaves::from(leaves).with_rule(rule);
            loft_sheet(&sheets, 1, leaves, &mut PlainCx::new().cx(&doc)).unwrap()
        });
        assert_eq!(bits(&along.body), bits(&points.body), "sheet {strengths:?}");
    }
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (leaves, degrees) in [
        ([leave(15.0, 1.0), leave(0.0, 1.5)], [15.0, 0.0]),
        ([leave(0.0, 0.8), leave(30.0, 1.0)], [0.0, 30.0]),
    ] {
        let zero = usize::from(degrees[1] == 0.0);
        let [along, points] = both(&sections, leaves);
        assert_ne!(bits(&along.body), bits(&points.body));
        let was = free(&sections);
        let off = |b: &Brep| off_angle(&was, b, up, degrees);
        assert!(
            off(&along.body).iter().all(|&d| d < 1e-9),
            "{:?}",
            off(&along.body)
        );
        assert!(off(&points.body)[zero] < 1e-9 && off(&points.body)[1 - zero] > 1.0);
    }
}

/// An end that cannot be held to its angle all along is built as before and says how far off it
/// was seen to be: an ellipse left at 20 degrees, on the solid's end face and, for a sheet, on the
/// body as a whole.
#[test]
fn an_end_off_its_angle_says_so() {
    let sections = [ellipse(0.0, 12.0, 7.0), circle(21.0, 5.0)];
    let made = leaving(&sections, [leave(20.0, 1.0), leave(10.0, 1.0)]).unwrap();
    assert_valid(&made.body);
    let [w] = made.faces.warnings[..] else {
        panic!("{:?}", made.faces.warnings);
    };
    assert_eq!(Some(w.entity), made.faces.start.map(Entity::Face));
    let WarningKind::LeaveAngleOff {
        last: false,
        by,
        at,
    } = w.kind
    else {
        panic!("{w:?}");
    };
    let [x, y, z] = at.map(scx_brep::op::Mm::mm);
    assert!((x * x / 144.0 + y * y / 49.0 - 1.0).abs() < 1e-9 && z == 0.0);
    // The same angle, read on the body at that place against the free loft's frame there.
    let turn = fmath::atan2(y / 7.0, x / 12.0);
    let place = SectionPoint {
        segment: usize::from(turn < 0.0),
        fraction: turn.rem_euclid(PI) / PI,
    };
    let feet = [
        place,
        SectionPoint {
            segment: 0,
            fraction: 0.3,
        },
    ];
    let doc = Document::default();
    let frames = loft_end_frames(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        feet,
        &mut PlainCx::new().cx(&doc),
    );
    let frames = frames.unwrap();
    let off = stands_off(&made.body, &frames[0], 20.0, false);
    assert!((by.rad() - off).abs() < 1e-7, "{by:?} {off}");
    assert!(off > 3f64.to_radians(), "{off}");
    let held = stands_off(&made.body, &frames[1], 10.0, true);
    assert!(held < 1e-7, "{held}");

    let bent = |z: f64, lift: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [
            [0.0, 0.0, z],
            [3.0, lift, z],
            [9.0, -lift, z],
            [14.0, 0.0, z],
        ];
        let c = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
        vec![PatchSide::new(
            Curve::Nurbs(Arc::new(c)),
            Extent1d::new(0.0, 1.0).unwrap(),
        )]
    };
    let made = sheet_loft(
        &[bent(0.0, 6.0), bent(12.0, 4.0)],
        1,
        [Leave::default(), leave(20.0, 1.0)],
    );
    let made = made.unwrap();
    let [w] = made.faces.warnings[..] else {
        panic!("{:?}", made.faces.warnings);
    };
    assert_eq!(w.entity, Entity::Region(RegionId::OUTSIDE));
    assert!(
        matches!(w.kind, WarningKind::LeaveAngleOff { last: true, by, .. } if by.rad() > 0.01),
        "{w:?}"
    );
}

/// The frames an application draws the angles in are the loft's without angles, whatever the
/// loft asks, as they were (recorded at 0f3b10e3ba); and the built wall leaves in the frame
/// turned by the angle, at a place between the control points.
#[test]
fn the_end_frames_are_the_free_lofts_and_the_wall_leaves_in_them_turned() {
    let doc = Document::default();
    let at = [0.3, 0.7].map(|fraction| SectionPoint {
        segment: 0,
        fraction,
    });
    let sections = [concave_square(0.0, 2.0), circle(20.0, 5.0)];
    let ends = [leave(15.0, 1.0), leave(30.0, 1.0)];
    let asked = Loft::new(LoftRules::as_saved())
        .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
    let frames = [
        Loft::new(LoftRules::as_saved()),
        asked.clone(),
        asked.with_leave_rule(LeaveRule::ControlPoints),
    ]
    .map(|how| loft_end_frames(&sections, &how, at, &mut PlainCx::new().cx(&doc)).unwrap());
    let sheets = [arc_and_line(0.0, 5.0), arc_and_line(9.0, 7.0)];
    let sheet = loft_sheet_end_frames(&sheets, 1, at, &mut PlainCx::new().cx(&doc)).unwrap();
    let seen = [
        frames_hash(&frames[0]),
        frames_hash(&frames[1]),
        frames_hash(&frames[2]),
        frames_hash(&sheet),
    ];
    let solid = 0xc89f_46af_0a8c_f740;
    assert_eq!(
        seen,
        [solid, solid, solid, 0x00c9_285c_74c0_4fd4],
        "{seen:x?}"
    );

    // The wall's direction at each foot, square to the section's tangent there.
    let solid = leaving(&sections, ends).unwrap().body;
    let turned = Leaves::from([leave(20.0, 1.0), leave(-10.0, 1.2)]);
    let walls = loft_sheet(&sheets, 1, turned, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for (body, frames, angles) in [
        (&solid, &frames[0], [15.0, 30.0]),
        (&walls, &sheet, [20.0, -10.0]),
    ] {
        for (end, (f, angle)) in frames.iter().zip(angles).enumerate() {
            let off = stands_off(body, f, angle, end == 1);
            assert!(off < 1e-7, "end {end} at {angle}: {off}");
        }
    }
}

/// The angle (radians) the wall of `b` stands off the one that leaves in the frame `f` turned by
/// `degrees` about the section's tangent, at the frame's foot.
fn stands_off(b: &Brep, f: &EndFrame, degrees: f64, last: bool) -> f64 {
    let got = wall_leaves(b, f.foot.to_vec(), last);
    let (n, out) = (f.normal.unwrap().as_vec(), f.outward.unwrap().as_vec());
    let (t, l) = (f.tangent.as_vec(), f.leaving.as_vec());
    let (a, h) = (l.dot(out), l.dot(n));
    let (sin, cos) = fmath::sin_cos(degrees.to_radians());
    let want = out * (a * cos + h * sin) + n * (h * cos - a * sin);
    let got = got - t * got.dot(t);
    fmath::atan2(want.cross(got).length(), want.dot(got))
}

/// The way into the loft a wall of `b` leaves its first section by (its last, with `last`) at the
/// point `foot` of it: found on the walls' rows by halving about the nearest of 1000 places.
fn wall_leaves(b: &Brep, foot: Vec3, last: bool) -> Vec3 {
    let mut best = (f64::INFINITY, Vec3::ZERO);
    for f in b.faces() {
        let Surface::Nurbs(net) = f.surface() else {
            continue;
        };
        let dom = net.domain();
        let (v, side, sign) = if last {
            (dom.y_max(), Approach::Below, -1.0)
        } else {
            (dom.y_min(), Approach::Above, 1.0)
        };
        let row = net.iso(ParamAxis::V, v).unwrap();
        let far = |u: f64| {
            (Vec3::from_array(row.derivs::<1>(u, Approach::Above).unwrap()[0]) - foot).length()
        };
        let step = (dom.x_max() - dom.x_min()) / 1000.0;
        let near = (1..1000).map(|i| dom.x_min() + step * f64::from(i));
        let mut u = near.min_by(|a, b| far(*a).total_cmp(&far(*b))).unwrap();
        let mut by = step;
        for _ in 0..60 {
            by *= 0.5;
            let next = [u - by, u, u + by]
                .into_iter()
                .min_by(|a, b| far(*a).total_cmp(&far(*b)));
            u = next.unwrap();
        }
        if far(u) < best.0 {
            let [_, l] = net
                .iso(ParamAxis::U, u)
                .unwrap()
                .derivs::<2>(v, side)
                .unwrap();
            best = (far(u), Vec3::from_array(l) * sign);
        }
    }
    assert!(best.0 < 1e-6, "{best:?}");
    best.1
}
