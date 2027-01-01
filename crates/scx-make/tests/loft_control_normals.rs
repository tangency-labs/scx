// Written for solidcorex. Apache-2.0.
// Upstream record: none (not in SMLib). No test of solidcore's is ported here.
//! [`LeaveRule::ControlNormals`]: the rule a saved loft with an end angle asks for where solidcore
//! 0.72.0 or later made it. The volumes and areas are those of the rule written out by hand apart
//! from the kernel: each piece of a section three weighted points, the walls the cubic between two
//! such rows in homogeneous space, integrated by 40 Gauss points each way.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_make::loft::{
    Leave, LeaveRule, Leaves, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section,
    loft, loft_sheet,
};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

/// An outline in its own plane, counter-clockwise.
type Outline = Vec<Segment>;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn circle(r: f64) -> Outline {
    vec![Segment::circle(at(0.0, 0.0), r, Sense::Forward)]
}

/// The square of side `side`, each side an arc bowed in by `sag` (a line at 0).
fn square(side: f64, sag: f64) -> Outline {
    let h = side / 2.0;
    let turn = |k: usize, x: f64, y: f64| match k {
        0 => at(x, y),
        1 => at(-y, x),
        2 => at(-x, -y),
        _ => at(y, -x),
    };
    (0..4)
        .map(|k| {
            let (from, to) = (turn(k, -h, -h), turn(k, h, -h));
            if sag == 0.0 {
                return Segment::line(from, to);
            }
            let radius = (h * h + sag * sag) / (2.0 * sag);
            Segment::arc(turn(k, 0.0, sag - h - radius), from, to, Sense::Reversed)
        })
        .collect()
}

/// Two half circles of radius `r` joined by lines `long` long.
fn slot(long: f64, r: f64) -> Outline {
    let h = long / 2.0;
    vec![
        Segment::line(at(-h, -r), at(h, -r)),
        Segment::arc(at(h, 0.0), at(h, -r), at(h, r), Sense::Forward),
        Segment::line(at(h, r), at(-h, r)),
        Segment::arc(at(-h, 0.0), at(-h, r), at(-h, -r), Sense::Forward),
    ]
}

fn oval(a: f64, b: f64) -> Outline {
    let half = |from: f64| {
        let ends = [at(from, 0.0), at(-from, 0.0)];
        Segment::ellipse(
            at(0.0, 0.0),
            Point2::new(a, 0.0) - at(0.0, 0.0),
            b / a,
            ends,
            Sense::Forward,
        )
    };
    vec![half(a), half(-a)]
}

fn leave(degrees: f64, strength: f64) -> Leave {
    Leave {
        angle: degrees.to_radians(),
        strength,
    }
}

/// `z` up the axis, and the same loft leaning away from the origin with its seams turned by 0.6131.
fn places() -> [impl Fn(f64) -> Frame; 2] {
    let level = (
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        Point3::ORIGIN,
    );
    let axis = Vec3::new(2.0, -1.0, 2.0) / 3.0;
    let side = Vec3::new(1.0, 2.0, 0.0) / 5f64.sqrt();
    let (sin, cos) = scx_num::fmath::sin_cos(0.6131);
    let leaning = (
        axis,
        side * cos + axis.cross(side) * sin,
        Point3::new(31.0, -12.0, 7.0),
    );
    [level, leaning]
        .map(|(axis, x, foot)| move |z: f64| Frame::new(foot + axis * z, axis, x).unwrap())
}

fn made(
    sections: &[Section],
    ends: [Leave; 2],
    rule: LeaveRule,
    proofs: Proofs,
) -> Result<Made<LoftFaces>, MakeError> {
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]))
        .with_leave_rule(rule);
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    loft(
        sections,
        &how,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got}, not {want}"
    );
}

/// What, the two outlines, how far apart, the two leaves, the volume by the rule and by the older one.
type Case = (&'static str, [Outline; 2], f64, [Leave; 2], f64, f64);

fn cases() -> Vec<Case> {
    let bowed = || [square(26.0, 3.0), circle(8.0)];
    let circles = || [circle(9.0), circle(4.0)];
    vec![
        (
            "bowed square to circle, outward",
            bowed(),
            17.0,
            [leave(12.0, 1.0), leave(25.0, 1.0)],
            7_276.214_517_287_348,
            7_086.202_373_142_043,
        ),
        (
            "bowed square to circle, inward",
            bowed(),
            17.0,
            [leave(-10.0, 1.0), leave(-20.0, 1.0)],
            4_553.841_266_886_715,
            4_607.438_065_852_794,
        ),
        (
            "square to circle, the circle's end alone",
            [square(18.0, 0.0), circle(6.5)],
            15.0,
            [leave(0.0, 1.0), leave(35.0, 1.0)],
            4_209.410_026_148_269,
            3_938.509_372_991_447,
        ),
        (
            "circles, unequal strengths",
            circles(),
            14.0,
            [leave(-15.0, 1.3), leave(40.0, 0.7)],
            1_955.021_055_437_531,
            1_953.804_833_185_825,
        ),
        (
            "circles at the largest angle",
            circles(),
            14.0,
            [leave(85.0, 0.3), leave(-85.0, 0.2)],
            2_076.514_489_907_702,
            2_065.767_139_208_944,
        ),
        (
            "slots, whose lines run on into arcs",
            [slot(12.0, 5.0), slot(7.2, 3.0)],
            16.0,
            [leave(20.0, 1.0), leave(15.0, 1.0)],
            2_742.965_934_943_172,
            2_671.736_765_004_823,
        ),
        (
            "slots, one end at 80 degrees",
            [slot(12.0, 5.0), slot(7.2, 3.0)],
            16.0,
            [leave(80.0, 0.2), leave(0.0, 1.0)],
            2_296.947_547_648_887,
            2_273.065_708_959_726,
        ),
        (
            "ovals",
            [oval(14.0, 9.0), oval(8.0, 6.0)],
            20.0,
            [leave(18.0, 1.0), leave(-12.0, 1.0)],
            5_528.330_883_083_263,
            5_517.507_943_619_533,
        ),
    ]
}

/// Each case has the volume of the rule by hand, and the older rule its own; with both outlines
/// run the other way round, from the last section to the first, and somewhere else, in both proof
/// modes; and the full check finds nothing in it.
#[test]
fn walls_leave_by_the_normals_of_the_control_points() {
    for (what, [a, b], high, ends, volume, older) in cases() {
        for (place, on) in places().iter().enumerate() {
            let sections = |back: bool| {
                [(&a, 0.0), (&b, high)].map(|(outline, z)| {
                    let mut o = outline.clone();
                    if back {
                        o = o.iter().rev().map(Segment::reversed).collect();
                    }
                    Section::new(on(z), o)
                })
            };
            for (back, turned) in [(false, false), (true, false), (false, true)] {
                let (mut sections, mut ends) = (sections(back), ends);
                if turned {
                    sections.reverse();
                    ends.reverse();
                }
                let what = format!("{what}, place {place}, back {back}, turned {turned}");
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let m = made(&sections, ends, LeaveRule::ControlNormals, proofs).unwrap();
                    near(vol(&m.body), volume, &what);
                    assert_eq!(m.faces.warnings, [], "{what}");
                    if (back, turned) == (false, false) {
                        clean(&m.body, proofs, &what);
                    }
                }
                let m = made(&sections, ends, LeaveRule::ControlPoints, Proofs::Sample).unwrap();
                near(vol(&m.body), older, &what);
            }
        }
    }
}

/// Three circles of radius 8 on one axis, 10 apart, both ends leaving at 30 degrees with a strength of
/// sec 30: by symmetry the wall is level at the middle one, and its radius over the first half is
/// 8 + A t (1 - t)^2 with A = 10 tan 30, so the volume is 20 pi (64 + 4 A / 3 + A^2 / 105).
#[test]
fn a_loft_through_three_circles_leaves_at_both_ends() {
    let strength = 1.0 / scx_num::fmath::cos(30f64.to_radians());
    let ends = [leave(30.0, strength); 2];
    for (place, on) in places().iter().enumerate() {
        for back in [false, true] {
            for turned in [false, true] {
                let mut sections = [0.0, 10.0, 20.0].map(|z| {
                    let mut o = circle(8.0);
                    if back {
                        o = o.iter().rev().map(Segment::reversed).collect();
                    }
                    Section::new(on(z), o)
                });
                if turned {
                    sections.reverse();
                }
                let what = format!("place {place}, back {back}, turned {turned}");
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let m = made(&sections, ends, LeaveRule::ControlNormals, proofs).unwrap();
                    near(vol(&m.body), 4_524.865_047_080_186, &what);
                    clean(&m.body, proofs, &what);
                }
            }
        }
    }
}

fn clean(b: &Brep, proofs: Proofs, what: &str) {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let doc = Document::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    let open = proofs == Proofs::Prove || full.undecided.is_empty();
    assert!(full.list.is_empty() && open, "{what}, {proofs:?}: {full:?}");
}

/// Every number of the body's vertices and walls, bit for bit.
fn bits(b: &Brep) -> Vec<u64> {
    let mut all: Vec<f64> = b.vertices().flat_map(|v| v.point().to_array()).collect();
    for f in b.faces() {
        if let scx_surface::Surface::Nurbs(net) = f.surface() {
            for i in 0..net.points().nrows() {
                for j in 0..net.points().ncols() {
                    all.extend(net.points().get(i, j).unwrap());
                    all.extend(net.weights().and_then(|w| w.get(i, j)));
                }
            }
        }
    }
    all.into_iter().map(f64::to_bits).collect()
}

fn sections(outlines: &[Outline; 2], high: f64) -> [Section; 2] {
    let [on, _] = places();
    let [a, b] = outlines.clone();
    [Section::new(on(0.0), a), Section::new(on(high), b)]
}

/// Where the turned end's weights are all alike the two rules at the control points give one loft,
/// bit for bit: squares turned at both ends, and a square under a circle that is not turned. So they
/// do at angle 0, whatever the weights.
#[test]
fn equal_weights_give_the_older_rules_loft_bit_for_bit() {
    let cases = [
        (
            [square(18.0, 0.0), square(11.0, 0.0)],
            [leave(20.0, 1.0), leave(-15.0, 1.4)],
        ),
        (
            [square(18.0, 0.0), circle(6.5)],
            [leave(25.0, 1.0), leave(0.0, 1.0)],
        ),
        (
            [square(26.0, 3.0), circle(8.0)],
            [leave(0.0, 1.5), leave(0.0, 0.7)],
        ),
    ];
    for (outlines, ends) in cases {
        let sections = sections(&outlines, 15.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let [points, normals] = [LeaveRule::ControlPoints, LeaveRule::ControlNormals]
                .map(|rule| bits(&made(&sections, ends, rule, proofs).unwrap().body));
            assert_eq!(points, normals, "{ends:?}");
        }
    }
}

/// Between circles on one axis the rule holds the angle all round, so the loft is that of
/// [`LeaveRule::AlongEnd`].
#[test]
fn circles_on_one_axis_keep_the_angle_all_round() {
    let sections = sections(&[circle(9.0), circle(4.0)], 14.0);
    let ends = [leave(-15.0, 1.3), leave(40.0, 0.7)];
    let [along, normals] = [LeaveRule::AlongEnd, LeaveRule::ControlNormals]
        .map(|rule| vol(&made(&sections, ends, rule, Proofs::Sample).unwrap().body));
    near(normals, along, "circles");
}

/// An angle that turns the wall under the end's plane is refused at that end, as by the older
/// rule: a circle of 4 reached from one of 9 leans in, so 85 degrees outward there is past it.
#[test]
fn a_wall_turned_under_its_plane_is_refused() {
    let sections = sections(&[circle(9.0), circle(4.0)], 14.0);
    for rule in [LeaveRule::ControlPoints, LeaveRule::ControlNormals] {
        let ends = [leave(0.0, 1.0), leave(85.0, 0.2)];
        let why = made(&sections, ends, rule, Proofs::Sample).unwrap_err();
        assert!(
            matches!(
                why,
                MakeError::Loft(LoftError::Refused(LoftRefusal::LeaveTurnedFlat {
                    end: scx_make::loft::End::End
                }))
            ),
            "{why:?}"
        );
    }
}

/// The swell can be limited under it: corners of 4.3 degrees thrown far out are drawn back, and the
/// loft is smaller than the one as asked.
#[test]
fn its_swell_can_be_limited() {
    let sections = sections(&[square(26.0, 5.1), circle(8.0)], 17.0);
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(
            LoftEnd::Leave(leave(15.0, 1.0)),
            LoftEnd::Leave(leave(25.0, 1.0)),
        )
        .with_leave_rule(LeaveRule::ControlNormals);
    let doc = Document::default();
    let [asked, limited] = [how.clone(), how.with_limited_swell()]
        .map(|how| loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap());
    assert!(limited.faces.certificate.limited.unwrap().drawn_back);
    assert!(vol(&limited.body) < vol(&asked.body));
    clean(&limited.body, Proofs::Sample, "limited");
}

/// Half a circle of radius `r` in z = `z` from +x over +y, then a line on, 4 long.
fn strip(z: f64, r: f64) -> Vec<PatchSide> {
    let c = 0.5f64.sqrt();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let half = [[r, 0.0], [r, r], [0.0, r], [-r, r], [-r, 0.0]].map(|[x, y]| [x, y, z]);
    let half = NurbsCurve::new(knots, half.to_vec(), Some(vec![1.0, c, 1.0, c, 1.0]));
    let on = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let on = NurbsCurve::new(on, vec![[-r, 0.0, z], [-r - 4.0, 0.0, z]], None);
    [half, on]
        .map(|c| {
            PatchSide::new(
                Curve::Nurbs(Arc::new(c.unwrap())),
                Extent1d::new(0.0, 1.0).unwrap(),
            )
        })
        .to_vec()
}

/// A sheet between two open sections, each an arc and a line with a corner between, has the area
/// of the rule by hand, and the older rule its own.
#[test]
fn a_sheet_leaves_by_the_normals_of_the_control_points() {
    let doc = Document::default();
    for (rule, want) in [
        (LeaveRule::ControlNormals, 321.281_732_691_420_1),
        (LeaveRule::ControlPoints, 319.836_901_193_669_4),
    ] {
        let leaves = Leaves::from([leave(25.0, 1.1), leave(15.0, 0.8)]).with_rule(rule);
        let sections = [strip(0.0, 6.0), strip(11.0, 9.0)];
        let b = loft_sheet(&sections, 1, leaves, &mut PlainCx::new().cx(&doc)).unwrap();
        let acc = RelAccuracy::new(1e-11).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let got = area(&b.body, acc, &mut scratch, &mut budget, &Stop::new()).unwrap();
        near(got.value, want, "sheet");
        assert_eq!(b.faces.warnings, []);
    }
}
