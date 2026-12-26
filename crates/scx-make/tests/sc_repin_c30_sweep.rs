// Written for solidcorex. Apache-2.0.
//! Solidcore's swept volume tests of repin-c30, each against a volume found without a kernel
//! (its derivation beside it): #36980 a rod lying across the turn's axis, #37009 a box with an
//! edge on the axis and prisms a hair off it, #36449 a ring slid past its hole and hollow
//! tools, #33444 a bar screwed two turns, #35650 whole turns the other way.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Mm, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Finding, Scope};
use scx_make::{
    Motion, Span, SweepSolidError, SweepSolidUnsupported, Swept, Turn, block, cylinder, extrude,
    revolve, sweep_solid, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(o), z, x).unwrap()
}

fn sweep(body: &Brep, motion: &Motion) -> Result<Swept, SweepSolidError> {
    sweep_solid(body, motion, &mut PlainCx::new().cx(&Document::default()))
}

fn slide(x: f64, y: f64, z: f64) -> Motion {
    Motion::Translate(Vec3::new(x, y, z))
}

fn turn_at(o: [f64; 3], up: f64, angle: f64) -> Motion {
    Motion::Turn {
        origin: Point3::from_array(o),
        axis: Vec3::new(0.0, 0.0, up),
        angle,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The sweeps asked for and what is wrong with each: refused, a finding of the full check, or
/// another volume. What the check leaves undecided is no finding, and passes.
#[derive(Default)]
struct Tally(Vec<String>);

impl Tally {
    fn ask(&mut self, what: &str, body: &Brep, motion: &Motion, want: f64, rel: f64) {
        let made = match sweep(body, motion) {
            Ok(made) => made,
            Err(e) => return self.0.push(format!("{what}: refused: {e:?}")),
        };
        let got = volume(&made.body);
        let full = scx_check::check(
            &made.body,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        if !full.list.is_empty() {
            self.0.push(format!(
                "{what}: {:?}, {got}, want {want}: {:?}",
                made.route,
                full.list.first()
            ));
        } else if (got - want).abs() > rel * want {
            self.0
                .push(format!("{what}: {:?}, {got}, want {want}", made.route));
        }
    }

    #[track_caller]
    fn none(self) {
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

fn rod_across(from: f64) -> Brep {
    cylinder(
        &at([from, 0.0, 0.0], Vec3::X, Vec3::Y),
        mm(3.0),
        mm(8.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// #36980: a cylinder of radius 3 and length 8 lying across the z axis, its near end `from` it,
/// turned about it. The rims of its ends run along the turn at their top and bottom, where the
/// walls they sweep fold; those walls lie on spheres about the origin. The volumes are the
/// integral over the height and the radius of the angle the turned cylinder covers there.
#[test]
fn a_cylinder_lying_across_the_axis_is_turned() {
    let mut wrong = Tally::default();
    for (from, degrees, want) in [
        (10.0, 30.0_f64, 590.995_923_6),
        (10.0, 90.0, 1_313.562_233_9),
        (10.0, 120.0, 1_674.845_389_1),
        (30.0, 120.0, 3_683.618_993_2),
        (10.0, 200.0, 2_638.267_136_2),
    ] {
        for up in [1.0, -1.0] {
            wrong.ask(
                &format!("{from} from the axis, {degrees} degrees, {up}"),
                &rod_across(from),
                &turn_at([0.0; 3], up, degrees.to_radians()),
                want,
                1e-8,
            );
        }
    }
    wrong.none();
}

/// #37009: a box 10 x 6 x 4 with an edge on the z axis, turned about it by `t`. Every radius up
/// to the far corner's, `r^2 = 10^2 + 6^2`, is covered over one arc, `t` longer than the box's
/// own: the volume is the box's and `t r^2 / 2` over the height.
#[test]
fn a_box_with_an_edge_on_the_axis_is_turned() {
    let mut wrong = Tally::default();
    let tool = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    for degrees in [30.0_f64, 90.0, 120.0, 180.0, 200.0, 270.0] {
        let want = 4.0 * (60.0 + 0.5 * degrees.to_radians() * 136.0);
        for up in [1.0, -1.0] {
            let motion = turn_at([0.0; 3], up, degrees.to_radians());
            wrong.ask(
                &format!("{degrees} degrees, {up}"),
                &tool,
                &motion,
                want,
                1e-9,
            );
        }
    }
    wrong.none();
}

fn prism(corners: &[[f64; 2]], height: f64) -> Brep {
    let next = corners.iter().cycle().skip(1);
    let sides = corners
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(height));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// #37009: two four-sided prisms with a side a hair off the axis, and off it by more than the
/// tolerance: that side sweeps a wall of its own. The turn by `t` lengthens the arc of each
/// circle about the axis in the section by `t`, from the nearest corner at `q` to the farthest
/// at `R`: the section's area and `t (R^2 - q^2) / 2`. In the first, the foot of the axis on the
/// side from (9.593, 0) is on that side, `d` = 8.985 away, and the turn closes the gap over it,
/// up to the corner at `r` = 9.593: a circle's segment more, `r^2 (f - sin f) / 2` for
/// `f = 2 acos(d / r)`.
#[test]
fn a_prism_a_hair_off_the_axis_is_turned() {
    let mut wrong = Tally::default();
    for (section, height, degrees, up, want) in [
        (
            [[1e-4, 0.0], [9.593, 0.0], [6.294, 8.817], [1e-4, 4.323]],
            11.288,
            120.0_f64,
            1.0,
            2_049.130_857_797,
        ),
        (
            [[2e-5, 0.0], [4.83, 0.0], [9.891, 4.75], [2e-5, 2.19]],
            8.656,
            102.841,
            -1.0,
            1_128.314_871_179,
        ),
    ] {
        let motion = turn_at([0.0; 3], up, degrees.to_radians());
        let tool = prism(&section, height);
        wrong.ask(&format!("{degrees} degrees"), &tool, &motion, want, 1e-10);
    }
    wrong.none();
}

fn ring(big: f64, small: f64, axis: Vec3, x: Vec3) -> Brep {
    torus(
        &at([0.0; 3], axis, x),
        mm(big),
        mm(small),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// What a ring of radii `big` and `small` slid `l` in its own plane fills, `l` shorter than its
/// hole is wide everywhere: each slice's outer disc met by its move, a stadium, less the lens
/// the hole's disc shares with itself moved by `l`. Over `z = small sin a`, where it is smooth
/// (Simpson, 2000 steps).
fn slid_short(big: f64, small: f64, l: f64) -> f64 {
    let slice = |w: f64| {
        let (out, hole) = (big + small * w, big - small * w);
        let lens = 2.0 * hole * hole * acos(l / (2.0 * hole))
            - l / 2.0 * (4.0 * hole * hole - l * l).sqrt();
        PI * out * out + 2.0 * out * l - lens
    };
    let n = 2000;
    let step = PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|k| {
            let c = sin(step * f64::from(k));
            let weight = f64::from(if k == 0 || k == n { 1 } else { 2 + 2 * (k % 2) });
            weight * slice(c) * c
        })
        .sum();
    sum * small * step / 3.0
}

/// #36449: a ring slid past its hole in its own plane fills each height's stadium:
/// `4 R r L + pi r^2 L + pi (2 R^2 r + pi R r^2 + 4 r^3 / 3)`; along its axis, itself and
/// `4 pi R r L`.
#[test]
fn a_torus_carried_along_a_line_keeps_its_holes_track() {
    let whole = |big: f64, r: f64, l: f64| {
        4.0 * big * r * l
            + PI * r * r * l
            + PI * (2.0 * big * big * r + PI * big * r * r + 4.0 / 3.0 * r * r * r)
    };
    let axial = |big: f64, r: f64, l: f64| 4.0 * PI * big * r * l + 2.0 * PI * PI * big * r * r;
    let mut wrong = Tally::default();
    for (big, r, by, want, rel) in [
        (3.0, 1.0, [9.0, 0.0, 0.0], whole(3.0, 1.0, 9.0), 1e-9),
        (3.0, 1.0, [0.0, -9.0, 0.0], whole(3.0, 1.0, 9.0), 1e-9),
        (3.0, 1.0, [-5.4, 7.2, 0.0], whole(3.0, 1.0, 9.0), 1e-9),
        (
            1.862,
            0.514,
            [3.84, 0.0, 0.0],
            whole(1.862, 0.514, 3.84),
            1e-9,
        ),
        (3.0, 1.0, [2.5, 0.0, 0.0], 117.962_854_036_691_8, 1e-6),
        (3.0, 1.0, [-1.5, 2.0, 0.0], 117.962_854_036_691_8, 1e-6),
        (3.0, 1.0, [5.0, 0.0, 0.0], 165.925_114_690_665_9, 1e-6),
        (40.0, 15.0, [60.0, 0.0, 0.0], 439_048.525_831_718_9, 1e-6),
        (3.0, 1.0, [0.0, 0.0, 4.0], axial(3.0, 1.0, 4.0), 1e-9),
        (3.0, 1.0, [0.0, 0.0, -0.5], axial(3.0, 1.0, 0.5), 1e-9),
        (10.0, 1.0, [0.5, 0.0, 0.0], 237.389_825_574_840_1, 1e-6),
    ] {
        let tool = ring(big, r, Vec3::Z, Vec3::X);
        let motion = slide(by[0], by[1], by[2]);
        wrong.ask(&format!("{big} / {r} by {by:?}"), &tool, &motion, want, rel);
    }
    wrong.none();
}

/// A ring of radii `big` and `r` standing on its edge, its seam along `x`, moved by `by`.
fn stood(wrong: &mut Tally, big: f64, r: f64, x: Vec3, by: [f64; 3]) {
    let l = Vec3::from_array(by).length();
    let what = format!("{big} / {r}, seam {x:?}, by {by:?}");
    let motion = slide(by[0], by[1], by[2]);
    let tool = ring(big, r, Vec3::X, x);
    wrong.ask(&what, &tool, &motion, slid_short(big, r, l), 1e-6);
}

/// #36449 and #36739: a ring standing on its edge, moved a little in its own plane, its seam
/// ahead of the move, square to it and between.
#[test]
fn a_standing_ring_moved_a_little_is_whole() {
    let known = slid_short(3.0, 1.0, 0.3);
    assert!((known - 66.415_574_118).abs() < 1e-8, "{known}");
    let mut wrong = Tally::default();
    for (big, r, x, by) in [
        (3.0, 1.0, Vec3::Y, [0.0, 1.0, 0.0]),
        (3.0, 1.0, Vec3::Z, [0.0, 1.5, 2.0]),
        (2.0, 0.419, Vec3::Y, [0.0, 0.0, -0.4]),
        (3.0, 1.128, Vec3::Z, [0.0, 0.0, 0.6]),
    ] {
        stood(&mut wrong, big, r, x, by);
    }
    wrong.none();
}

/// #36739's own rings, moved a hundredth of their size: the two walls of what the hole keeps
/// lie close beside each other, and the three sweeps with their Full checks take 25 s on CI
/// (PF8280). Not here: the ring of radii 3 and 1.172, its seam along y, moved by
/// (0, 0.02154, 0.02872), refused since two of its tori's walls are left unresolved (PF8279).
#[test]
#[ignore = "several minutes in a debug build (three sweeps and their Full checks): CI's slow tier"]
fn a_standing_ring_moved_a_hundredth_is_whole() {
    let mut wrong = Tally::default();
    for (big, r, x, by) in [
        (3.0, 0.898, Vec3::Y, [0.0, 0.032, 0.0]),
        (2.0, 0.865, Vec3::Z, [0.0, 0.0, -0.0276]),
        (3.0, 1.0, Vec3::Z, [0.0, 0.1, 0.0]),
    ] {
        stood(&mut wrong, big, r, x, by);
    }
    wrong.none();
}

/// A ring of radii 0.2 and 0.05 slid 0.3, just as far as its hole is wide at the middle: the hole
/// is wider at every other height, so a pit is left open above and one below, and they touch at
/// the middle of the slide. The solid touches itself there and says so; nothing else is wrong
/// with it.
#[test]
fn a_ring_slid_by_the_width_of_its_hole_touches_itself_at_a_point() {
    let made = sweep(&ring(0.2, 0.05, Vec3::X, Vec3::Y), &slide(0.0, 0.3, 0.0)).unwrap();
    let want = slid_short(0.2, 0.05, 0.3);
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-6 * want, "{got}, want {want}");
    let full = scx_check::check(
        &made.body,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    let [Finding::VertexNotManifold { vertex, pieces: 2 }] = full.list[..] else {
        panic!("{:?}", full.list);
    };
    let said: Vec<_> = made
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Pinched { at } => Some((w.entity, at.map(Mm::mm))),
            _ => None,
        })
        .collect();
    let [(Entity::Vertex(v), at)] = said[..] else {
        panic!("{said:?}");
    };
    assert_eq!(v, vertex);
    let off = Point3::from_array(at).distance(Point3::new(0.0, 0.15, 0.0));
    assert!(off < 1e-5, "{at:?}");
}

/// The same drum with one straight lip: its step falls outwards by 2^-14, six zones, from the
/// bore's edge to radius 1.125 and is level from there. Refused where it stands about the z axis
/// and as far as 2^27 along x, which no height depends on.
#[test]
fn a_stepped_bore_with_a_lip_is_refused_wherever_it_stands() {
    let low = 1.0 - 1.0 / 16_384.0;
    let lip = [
        [1.0, 0.0],
        [5.0, 0.0],
        [5.0, 2.0],
        [4.0, 2.0],
        [4.0, low],
        [1.125, low],
        [1.0, 1.0],
    ];
    for x in [0.0, 134_217_728.0] {
        let drum = turned(lines(&lip), &at([x, 0.0, 0.0], -Vec3::Y, Vec3::X));
        let made = sweep(&drum, &slide(2.5, 0.0, 0.0)).map(|m| volume(&m.body));
        assert!(
            matches!(
                made,
                Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap))
            ),
            "at x = {x}: {made:?}"
        );
    }
}

/// The profile `corners` (radius, height) turned whole about the z axis.
fn upright(corners: &[[f64; 2]]) -> Brep {
    turned(lines(corners), &at([0.0; 3], -Vec3::Y, Vec3::X))
}

/// The closed outline through `corners`.
fn lines(corners: &[[f64; 2]]) -> Vec<Segment> {
    let next = corners.iter().cycle().skip(1);
    corners
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// The profile `sides` in `plane` turned whole about its y axis.
fn turned(sides: Vec<Segment>, plane: &Frame) -> Brep {
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    revolve(&region, plane, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A drum of radius 5 and height 2 with a bore of radius 1 to half its height and 4 above, slid
/// 2.5: the narrow half is filled, the wide one keeps its lens open. With the step not level but
/// falling outwards in twenty arcs, 0.0004 along and 0.000008 down each, less than the zone but
/// 16 zones in all, the drum has a lip: at a height just under the bore's edge the hollow is a
/// disc and a ring about it, and what the slide leaves open is not what the hollow shares with
/// itself moved. That is refused.
#[test]
fn a_stepped_bore_is_slid_and_one_whose_step_falls_in_small_arcs_is_refused() {
    let lens = 32.0 * acos(2.5 / 8.0) - 1.25 * (64.0_f64 - 6.25).sqrt();
    let want = 2.0 * (25.0 * PI + 25.0) - lens;
    let step = [
        [1.0, 0.0],
        [5.0, 0.0],
        [5.0, 2.0],
        [4.0, 2.0],
        [4.0, 1.0],
        [1.0, 1.0],
    ];
    let level = at([0.0; 3], -Vec3::Y, Vec3::X);
    // The y axis leans (0, 0.6, 0.8), away from the origin.
    let leaning = at([70.0, -30.0, 20.0], Vec3::new(0.0, -0.8, 0.6), Vec3::X);
    let by = slide(2.5, 0.0, 0.0);
    let mut wrong = Tally::default();
    wrong.ask("level", &turned(lines(&step), &level), &by, want, 1e-9);
    wrong.ask("leaning", &turned(lines(&step), &leaning), &by, want, 1e-9);
    wrong.none();

    let (along, down) = (0.0004, 0.000_008);
    let r = (along * along + down * down) / (2.0 * down);
    let top = |k: i32| Point2::new(1.0 + along * f64::from(k), 1.0 - down * f64::from(k));
    let mut sides = lines(&step);
    sides.truncate(3);
    sides.push(Segment::line(
        Point2::new(4.0, 2.0),
        Point2::new(4.0, top(20).y),
    ));
    sides.push(Segment::line(Point2::new(4.0, top(20).y), top(20)));
    for k in (0..20).rev() {
        let centre = Point2::new(top(k).x, top(k).y - r);
        sides.push(Segment::arc(centre, top(k + 1), top(k), Sense::Forward));
    }
    sides.push(Segment::line(top(0), Point2::new(1.0, 0.0)));
    let made = sweep(&turned(sides, &level), &by);
    assert!(
        matches!(
            made,
            Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap))
        ),
        "{:?}",
        made.map(|m| (volume(&m.body), want))
    );
}

/// #36449: convex tools slid level and aslant: the tool and its silhouette along the path times
/// the path's length. A drum of radius 1 and height 2 is `2 pi`; across, 4 a unit; for each unit
/// of fall, `pi`. A cone of radius 2 and height 3 is `4 pi`; across, 6; straight down, `4 pi`.
#[test]
fn convex_tools_carried_along_a_line() {
    let drum = upright(&[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]]);
    let cone = upright(&[[0.0, 0.0], [2.0, 0.0], [0.0, 3.0]]);
    let mut wrong = Tally::default();
    for (name, tool, by, want) in [
        ("drum", &drum, [3.0, 4.0, 0.0], 2.0 * PI + 20.0),
        ("drum", &drum, [0.3, 0.4, 0.0], 2.0 * PI + 2.0),
        ("drum", &drum, [0.0, 0.0, 5.0], 7.0 * PI),
        ("drum", &drum, [10.0, 0.0, -1.0], 3.0 * PI + 40.0),
        ("cone", &cone, [3.0, 4.0, 0.0], 4.0 * PI + 30.0),
        ("cone", &cone, [0.0, 0.0, -5.0], 24.0 * PI),
    ] {
        let motion = slide(by[0], by[1], by[2]);
        wrong.ask(&format!("{name} by {by:?}"), tool, &motion, want, 1e-9);
    }
    wrong.none();
}

/// #36449: tools with a hole, a hollow or a notch the move covers only in part. A slice across a
/// hole of radius `h` moved by `L` keeps the lens `2 h^2 acos(L / 2h) - L/2 sqrt(4 h^2 - L^2)`
/// of it open. A tube of radii 3 and 2, height 4; a cup of it, its floor 1 thick; a block 6 by 4
/// by 3 with a hole of radius 1 through it; a channel, 6 by 4 with a notch 2 wide and 2 deep, 3
/// long.
#[test]
fn hollow_tools_carried_a_little_or_a_lot() {
    let lens =
        |h: f64, l: f64| 2.0 * h * h * acos(l / (2.0 * h)) - l / 2.0 * (4.0 * h * h - l * l).sqrt();
    let doc = Document::default();
    let boxed = |o: [f64; 3], size: [f64; 3]| {
        block(
            &at(o, Vec3::Z, Vec3::X),
            size.map(mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let cut = |a: &Brep, b: &Brep| {
        boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let tube = upright(&[[2.0, 0.0], [3.0, 0.0], [3.0, 4.0], [2.0, 4.0]]);
    let cup = upright(&[
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 4.0],
        [2.0, 4.0],
        [2.0, 1.0],
        [0.0, 1.0],
    ]);
    let hole = cylinder(
        &at([0.0, 0.0, -1.0], Vec3::Z, Vec3::X),
        mm(1.0),
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let drilled = cut(&boxed([-3.0, -2.0, 0.0], [6.0, 4.0, 3.0]), &hole);
    let channel = cut(
        &boxed([0.0; 3], [6.0, 4.0, 3.0]),
        &boxed([2.0, 2.0, -1.0], [2.0, 3.0, 5.0]),
    );
    // The quarter turn's track: the disc of radius 3 and a quarter of the ring from 7 to 13.
    let quarter = turn_at([10.0, 0.0, 0.0], 1.0, FRAC_PI_2);
    let turned = 4.0 * (9.0 * PI + 30.0 * PI);
    let (long, little) = (36.0 * PI + 216.0, 36.0 * PI + 24.0);
    let mut wrong = Tally::default();
    for (name, tool, motion, want) in [
        ("tube far", &tube, slide(9.0, 0.0, 0.0), long),
        (
            "tube near",
            &tube,
            slide(0.6, 0.8, 0.0),
            little - 4.0 * lens(2.0, 1.0),
        ),
        ("tube up", &tube, slide(0.0, 0.0, 2.0), 30.0 * PI),
        ("tube turned", &tube, quarter, turned),
        ("cup far", &cup, slide(9.0, 0.0, 0.0), long),
        (
            "cup near",
            &cup,
            slide(0.6, 0.8, 0.0),
            little - 3.0 * lens(2.0, 1.0),
        ),
        ("cup up", &cup, slide(0.0, 0.0, 2.0), 42.0 * PI),
        ("cup down", &cup, slide(0.0, 0.0, -2.0), 42.0 * PI),
        ("cup turned", &cup, quarter, turned),
        ("drilled far", &drilled, slide(8.0, 0.0, 0.0), 168.0),
        (
            "drilled near",
            &drilled,
            slide(1.0, 0.0, 0.0),
            84.0 - 3.0 * lens(1.0, 1.0),
        ),
        (
            "drilled up",
            &drilled,
            slide(0.0, 0.0, 2.0),
            5.0 * (24.0 - PI),
        ),
        ("channel near", &channel, slide(1.0, 0.0, 0.0), 78.0),
        ("channel far", &channel, slide(5.0, 0.0, 0.0), 132.0),
        ("channel deep", &channel, slide(0.0, 1.0, 0.0), 78.0),
    ] {
        wrong.ask(name, tool, &motion, want, 1e-9);
    }
    wrong.none();
}

/// #33444: the bar 4.5 <= x <= 12, -8 <= y <= 8, -0.45 <= z <= 0.45 turned a half turn about the
/// z axis and lowered 0.5, then screwed about the z axis rising 1 a turn.
///
/// Once the screw has carried the bar round about once, every further turn adds the same volume.
/// Write `s = z - a / 2 pi` for the height along the screw. At radius `r` the bar spans the
/// angles `|a| <= W(r) / 2` (from x >= 4.5 or |y| <= 8; past r = 12, two arcs whose shadows
/// overlap as one), so its shadow along `s` is `0.9 + W / 2 pi` long, capped at the pitch 1. It
/// reaches the cap past `c = 4.5 / cos(0.1 pi)`. A turn adds
/// `2 pi` times the integral of `r min(1, 0.9 + W / 2 pi)`, that is `pi (208 - c^2)`, `0.9 pi
/// (c^2 - 4.5^2)` and twice `r^2 / 2 acos(4.5 / r) - 2.25 sqrt(r^2 - 4.5^2)` from 4.5 to `c`:
/// 589.6161219862865.
#[test]
fn a_bar_screwed_two_turns_grows_by_its_shadow_each_turn() {
    let bar = block(
        &at([-12.0, -8.0, -0.95], Vec3::Z, Vec3::X),
        [mm(7.5), mm(16.0), mm(0.9)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let swept = |turns: f64| {
        let motion = Motion::Screw {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            angle: TAU * turns,
            pitch: 1.0,
        };
        sweep(&bar, &motion).map(|s| volume(&s.body))
    };
    let a = 4.5;
    let c = a / cos(0.1 * PI);
    let f = |r: f64| r * r / 2.0 * acos(a / r) - a / 2.0 * (r * r - a * a).sqrt();
    let per_turn = PI * (208.0 - c * c) + TAU * 0.45 * (c * c - a * a) + 2.0 * (f(c) - f(a));
    assert!(
        (per_turn - 589.616_121_986_286_5).abs() < 1e-9,
        "{per_turn}"
    );
    let made = [1.9, 2.0, 2.1, 2.5].map(swept);
    let [Ok(v19), Ok(v20), Ok(v21), Ok(v25)] = made else {
        panic!("{made:?}");
    };
    for (what, grown, turns) in [
        ("1.9 to 2.0", v20 - v19, 0.1),
        ("2.0 to 2.1", v21 - v20, 0.1),
        ("2.0 to 2.5", v25 - v20, 0.5),
    ] {
        let want = turns * per_turn;
        assert!(
            (grown - want).abs() <= 1e-7 * v25,
            "{what}: grown {grown}, want {want}"
        );
    }
}

/// #35650: the square 2 to 4 by 0 to 2 turned a whole turn or more either way is
/// `2 pi 3 x 4 = 24 pi` (Pappus). `revolve` has no angle for a whole turn ([`Turn::Full`]), so
/// solidcore's negative whole turn cannot be asked of it; one asked as a part is refused, and the
/// box's whole turn by a motion is the same both ways.
#[test]
fn a_whole_turn_either_way_is_one_ring() {
    let square = upright(&[[2.0, 0.0], [4.0, 0.0], [4.0, 2.0], [2.0, 2.0]]);
    assert!((volume(&square) - 24.0 * PI).abs() < 1e-9);
    // A box from 3 to 4 by -1 to 1 and 2 high: the ring from 3 to sqrt 17, `2 pi 8`.
    let tool = block(
        &at([3.0, -1.0, 0.0], Vec3::Z, Vec3::X),
        [mm(1.0), mm(2.0), mm(2.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let mut wrong = Tally::default();
    for degrees in [360.0_f64, -360.0, -400.0] {
        let motion = turn_at([0.0; 3], 1.0, degrees.to_radians());
        wrong.ask(&format!("{degrees}"), &tool, &motion, 16.0 * PI, 1e-9);
    }
    wrong.none();
}
