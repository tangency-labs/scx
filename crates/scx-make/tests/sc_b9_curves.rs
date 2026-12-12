// Written for solidcorex. Apache-2.0.
//! SolidCraft's Split Face by curves in space (`crates/kernel-solidcore/src/
//! split_curves3d_tests.rs`, #22414; PF3018 batch B9), restated on scx: the curve swept along
//! its direction (`scx_boolean::curve_sweep`), each strip written as a sheet, the faces split
//! by them (`split_faces`). SolidCraft's tool picks the direction from the faces under the
//! curve; here the feet are given in closed form, the faces' own normals at the curve.
//!
//! The scratch sheet is SolidCraft's, turned so its axis runs along z: the cylinder of radius
//! 29 about the z axis through `(20, -21)`, from `(0, 0)` to `(40, 0)` across, `z` in
//! `[0, 30]` (SolidCraft's `(x, y, z)` is `(x + 20, z, y)` here). The box is `40 x 30 x 20`.
//! Each piece is judged against its closed form.
//!
//! SolidCraft's `an_arc_on_the_sheet_halves_it` is `split_strip.rs`'s
//! `a_curved_sheet_split_by_its_own_section_arc_is_halved`.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::curve_sweep::{
    Foot, Piece, Sample, SweepError, SweepRefusal, Swept, loop_turn, sweep, sweep_direction,
};
use scx_boolean::{BooleanError, NoItems, Tool, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::{Bound, Made, block, face};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Cylinder, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const R: f64 = 29.0;

/// The half angle of the sheet's arc, `asin(20 / 29)`.
fn half() -> f64 {
    fmath::asin(20.0 / R)
}

/// The whole sheet: the arc's length `29 * 2 asin(20 / 29)` times 30.
fn whole() -> f64 {
    R * 2.0 * half() * 30.0
}

/// The scratch sheet: one face, its front outward.
fn scratch(cx: &mut Cx<'_>) -> Made<FaceId> {
    let frame = Frame::new(Point3::new(20.0, -21.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(R), Sense::Forward).unwrap();
    let (a0, a1) = (fmath::atan2(21.0, 20.0), fmath::atan2(21.0, -20.0));
    let u = |t: f64| cyl.from_step(Point2::new(t, 0.0)).x;
    let b = Extent2d::from_bounds(u(a0), 0.0, u(a1), 30.0).unwrap();
    face(&Surface::Cylinder(cyl), &Bound::Box(b), cx).unwrap()
}

/// The sheet's outward normal over the point `at` (any height).
fn sheet_normal(at: Point3) -> Vec3 {
    Vec3::new(at.x - 20.0, at.y + 21.0, 0.0)
}

/// The block `[0, s.x] x [0, s.y] x [0, s.z]`.
fn the_block(s: [f64; 3], cx: &mut Cx<'_>) -> Made<scx_make::BlockFaces> {
    let mm = Length::from_mm;
    block(&Frame::WORLD, [mm(s[0]), mm(s[1]), mm(s[2])], cx).unwrap()
}

/// A box past everything here: `[-100, 140]` on each axis.
fn reach() -> Extent3d {
    Extent3d::from_bounds(-100.0, -100.0, -100.0, 140.0, 140.0, 140.0).unwrap()
}

/// The line from `a` to `b`.
fn line(a: [f64; 3], b: [f64; 3]) -> Piece {
    let (pa, pb) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    Piece {
        curve: Curve::Line(Line::through(pa, pb).unwrap()),
        span: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// The arc of radius `r` about `c` in the plane square to `axis`, from `c + r x` over
/// `0..angle` (right-handed about `axis`).
fn arc(c: [f64; 3], axis: Vec3, x: Vec3, r: f64, angle: f64) -> Piece {
    let frame = Frame::new(Point3::new(c[0], c[1], c[2]), axis, x).unwrap();
    Piece {
        curve: Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        span: Extent1d::new(0.0, angle).unwrap(),
    }
}

/// Samples of the chain, each with the one foot `foot` gives.
fn samples(pieces: &[Piece], foot: impl Fn(Point3) -> Option<Foot>) -> Vec<Sample> {
    pieces
        .iter()
        .flat_map(|p| {
            (0..=8).map(|i| {
                let t = p.span.min() + (p.span.max() - p.span.min()) * f64::from(i) / 8.0;
                p.curve.point(t)
            })
        })
        .map(|at| Sample {
            at,
            feet: foot(at).into_iter().collect(),
        })
        .collect()
}

/// The foot on a flat top at height `z`, over `[0, x] x [0, y]`.
fn top_foot(x: f64, y: f64, z: f64) -> impl Fn(Point3) -> Option<Foot> {
    move |at: Point3| {
        let on = Point3::new(at.x.clamp(0.0, x), at.y.clamp(0.0, y), z);
        Some(Foot {
            at: on,
            normal: Vec3::Z,
        })
    }
}

/// `faces` of `body` split by the chain swept along `dir`, each strip a sheet as the pin
/// writes it (`split_strip.rs`'s `strip_sheet`).
fn split_by(
    body: &Brep,
    faces: &[FaceId],
    pieces: &[Piece],
    dir: UnitVec3,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, String> {
    let strips = sweep(pieces, dir, &reach()).map_err(|e| format!("{e:?}"))?;
    let sheets: Vec<Made<FaceId>> = strips
        .iter()
        .map(|s| {
            let (u, v) = (
                s.u.unwrap_or_else(|| along_past(s, 0)),
                s.v.unwrap_or_else(|| along_past(s, 1)),
            );
            let b = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
            face(&s.surface, &Bound::Box(b), cx).unwrap()
        })
        .collect();
    let tools: Vec<Tool<'_>> = sheets
        .iter()
        .map(|m| Tool::Sheet {
            sheet: &m.body,
            facing: m.faces,
        })
        .collect();
    split_faces(body, faces, &tools, cx).map_err(|e: BooleanError| format!("{e:?}"))
}

/// A strip's run without end (its parameter `k`, a straight run along the sweep) closed where
/// it has passed the whole of [`reach`]: about the box's middle by its diagonal, the middle
/// taken along that run from the strip's origin as the pin's writer bounds it by the box.
fn along_past(s: &Swept, k: usize) -> Extent1d {
    let other = if k == 0 { s.v } else { s.u };
    let at = other.map_or(0.0, |e| e.min());
    let uv = |t: f64| {
        if k == 0 {
            Point2::new(t, at)
        } else {
            Point2::new(at, t)
        }
    };
    let (o, step) = (s.surface.point(uv(0.0)), s.surface.point(uv(1.0)));
    let axis = step - o;
    let r = reach();
    let mid = (r.mid() - o).dot(axis) / axis.dot(axis);
    let half = (r.max() - r.min()).length() / axis.length();
    Extent1d::new(mid - half, mid + half).unwrap()
}

fn area(b: &Brep, f: FaceId) -> f64 {
    face_area(
        b.face(f).unwrap(),
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pieces of `from` (itself if not cut), their areas ascending.
fn pieces(done: &Done<NoItems>, from: FaceId) -> Vec<f64> {
    let ids = done
        .changes
        .faces
        .split_of(from)
        .map_or_else(|| vec![from], |s| s.pieces.clone());
    let mut a: Vec<f64> = ids.iter().map(|&f| area(&done.body, f)).collect();
    a.sort_by(f64::total_cmp);
    a
}

fn near(got: &[f64], want: &[f64], rel: f64) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= rel * w.abs(), "{got:?} vs {want:?}");
    }
}

fn clean(b: &Brep, class: Class, cx: &mut Cx<'_>) {
    let found = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, class);
}

/// The chain's points along it, for [`loop_turn`].
fn polyline(pieces: &[Piece], n: u32) -> Vec<Point3> {
    pieces
        .iter()
        .flat_map(|p| {
            (0..n).map(move |i| {
                let t = p.span.min() + (p.span.max() - p.span.min()) * f64::from(i) / f64::from(n);
                p.curve.point(t)
            })
        })
        .collect()
}

/// SolidCraft's `the_scratch_sheet_is_what_the_tests_say`: one face of `29 * 2 asin(20/29) * 30`.
#[test]
fn the_scratch_sheet_is_what_the_tests_say() {
    with_cx(|cx| {
        let s = scratch(cx);
        assert_eq!(s.body.faces().len(), 1);
        near(&[area(&s.body, s.faces)], &[whole()], 1e-12);
        clean(&s.body, Class::Sheet, cx);
    });
}

/// SolidCraft's `a_straight_line_on_the_sheet_splits_along_itself`: a line on the sheet along
/// its length (SolidCraft's `x = 10`), swept along the sheet's normal there (the default
/// direction): the radial plane, which meets the sheet in the line. The piece past it spans
/// the angle from `asin(10 / 29)` to `asin(20 / 29)`.
#[test]
fn a_straight_line_on_the_sheet_splits_along_itself() {
    with_cx(|cx| {
        let s = scratch(cx);
        let y = (R * R - 100.0).sqrt() - 21.0;
        let chain = [line([30.0, y, 0.0], [30.0, y, 30.0])];
        let feet = samples(&chain, |at| {
            Some(Foot {
                at,
                normal: sheet_normal(at),
            })
        });
        let dir = sweep_direction(&feet, None).unwrap();
        let normal = Vec3::new(10.0, y + 21.0, 0.0) * (1.0 / R);
        assert!((dir.as_vec() - normal).length() < 1e-12, "{dir:?}");
        let done = split_by(&s.body, &[s.faces], &chain, dir, cx).unwrap();
        assert_eq!(done.body.faces().len(), 2);
        let side = R * (half() - fmath::asin(10.0 / R)) * 30.0;
        near(&pieces(&done, s.faces), &[side, whole() - side], 1e-9);
        clean(&done.body, Class::Sheet, cx);
    });
}

/// SolidCraft's `a_closed_circle_cuts_a_disc_out_of_a_top`: a closed circle of radius 5 on the
/// box's top, swept along the top's normal (the default): the disc `25 pi` and the rest, seven
/// faces. The loop turns forward about the sweep, so its inside is each strip's front (the
/// curve's left), the disc's side.
#[test]
fn a_closed_circle_cuts_a_disc_out_of_a_top() {
    with_cx(|cx| {
        let b = the_block([40.0, 30.0, 20.0], cx);
        let top = b.faces.top;
        let chain = [arc([20.0, 15.0, 20.0], Vec3::Z, Vec3::X, 5.0, TAU)];
        let dir = sweep_direction(&samples(&chain, top_foot(40.0, 30.0, 20.0)), None).unwrap();
        assert!((dir.as_vec() - Vec3::Z).length() < 1e-15);
        let done = split_by(&b.body, &[top], &chain, dir, cx).unwrap();
        assert_eq!(done.body.faces().len(), 7);
        near(&pieces(&done, top), &[25.0 * PI, 1200.0 - 25.0 * PI], 1e-9);
        assert_eq!(
            loop_turn(&polyline(&chain, 64), Vec3::Z),
            Some(Sense::Forward)
        );
        clean(&done.body, Class::Solid, cx);
    });
}

/// SolidCraft's `a_small_closed_circle_is_inside_either_way_round`: a circle of radius 0.005 on
/// the top of a `0.04 x 0.03 x 0.02` box cuts a disc of `0.005^2 pi` out of it whichever way
/// round it is drawn; the loop's turn names the disc's side inside either way.
#[test]
fn a_small_closed_circle_is_inside_either_way_round() {
    with_cx(|cx| {
        let b = the_block([0.04, 0.03, 0.02], cx);
        let top = b.faces.top;
        for (axis, sense) in [(Vec3::Z, Sense::Forward), (-Vec3::Z, Sense::Reversed)] {
            let chain = [arc([0.02, 0.015, 0.02], axis, Vec3::X, 0.005, TAU)];
            let dir = sweep_direction(&samples(&chain, top_foot(0.04, 0.03, 0.02)), None).unwrap();
            let done = split_by(&b.body, &[top], &chain, dir, cx).unwrap();
            let disc = 0.005 * 0.005 * PI;
            near(&pieces(&done, top), &[disc, 0.0012 - disc], 1e-9);
            assert_eq!(loop_turn(&polyline(&chain, 64), Vec3::Z), Some(sense));
        }
    });
}

/// SolidCraft's `a_loop_crossing_itself_along_the_sweep_names_no_inside`: the closed loop
/// `(10, 5, 20)`, `(30, 25, 20)`, `(10, 25, 22)`, `(30, 5, 22)` swept along +z is, seen along the
/// sweep, a bow tie crossing itself at `(20, 15)`: its lobes the triangles of 100 above and
/// below that point, turning opposite ways. The top splits into the two lobes and the rest,
/// 1000, and the loop names no inside.
#[test]
fn a_loop_crossing_itself_along_the_sweep_names_no_inside() {
    with_cx(|cx| {
        let b = the_block([40.0, 30.0, 20.0], cx);
        let top = b.faces.top;
        let p = [
            [10.0, 5.0, 20.0],
            [30.0, 25.0, 20.0],
            [10.0, 25.0, 22.0],
            [30.0, 5.0, 22.0],
        ];
        let chain: Vec<Piece> = (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect();
        let done = split_by(&b.body, &[top], &chain, UnitVec3::Z, cx).unwrap();
        near(&pieces(&done, top), &[100.0, 100.0, 1000.0], 1e-9);
        assert_eq!(loop_turn(&polyline(&chain, 1), Vec3::Z), None);
        clean(&done.body, Class::Solid, cx);
    });
}

/// SolidCraft's `a_steep_line_runs_on_across_the_sweep`: a line rising steeply over the top, from
/// `(20, 15, 20)` to `(20.01, 15, 30)`, swept along +z: its strip is the plane `y = 15`, and its
/// ends, run on until they pass the top across the sweep, halve it: 600 and 600.
#[test]
fn a_steep_line_runs_on_across_the_sweep() {
    with_cx(|cx| {
        let b = the_block([40.0, 30.0, 20.0], cx);
        let top = b.faces.top;
        let chain = [line([20.0, 15.0, 20.0], [20.01, 15.0, 30.0])];
        let done = split_by(&b.body, &[top], &chain, UnitVec3::Z, cx).unwrap();
        assert_eq!(done.body.faces().len(), 7);
        near(&pieces(&done, top), &[600.0, 600.0], 1e-9);
    });
}

/// SolidCraft's `a_clockwise_open_arc_runs_on_along_its_travel`: the clockwise quarter arc of
/// radius 5 about `(20, 15)` from `(25, 15)` to `(20, 10)` on the top, run on along its travel
/// (before its start toward +y, after its end toward -x). The piece holding the corner
/// `(0, 30)` is `25 x 20` less the `5 x 5` corner the arc rounds plus the quarter disc,
/// `475 + 25 pi / 4`; the other the rest of 1200.
#[test]
fn a_clockwise_open_arc_runs_on_along_its_travel() {
    with_cx(|cx| {
        let b = the_block([40.0, 30.0, 20.0], cx);
        let top = b.faces.top;
        let chain = [arc([20.0, 15.0, 20.0], -Vec3::Z, Vec3::X, 5.0, FRAC_PI_2)];
        let end = chain[0].curve.point(FRAC_PI_2);
        assert!(
            end.distance(Point3::new(20.0, 10.0, 20.0)) < 1e-12,
            "{end:?}"
        );
        let dir = sweep_direction(&samples(&chain, top_foot(40.0, 30.0, 20.0)), None).unwrap();
        let done = split_by(&b.body, &[top], &chain, dir, cx).unwrap();
        assert_eq!(done.body.faces().len(), 7);
        let corner = 475.0 + 25.0 * PI / 4.0;
        near(&pieces(&done, top), &[corner, 1200.0 - corner], 1e-9);
        clean(&done.body, Class::Solid, cx);
    });
}

/// SolidCraft's `a_sweep_along_the_face_and_a_curve_that_misses_are_refused`: a direction in the
/// top's plane, given or along the curve itself, runs along the face; a zero direction is
/// none; a line standing up through the top swept along itself has no area (its ends run
/// along the sweep, refused first); a curve beside
/// the sheet with no direction has no face under it, and along +y its strip misses the sheet
/// (scx leaves the face as it was, SolidCraft's error naming it is its own); an empty chain
/// is refused. More than a turn of an arc in the sweep's plane: SolidCraft refuses it, scx
/// cuts along its plane.
#[test]
fn a_sweep_along_the_face_and_a_curve_that_misses_are_refused() {
    let feet = samples(
        &[line([5.0, 15.0, 20.0], [35.0, 15.0, 20.0])],
        top_foot(40.0, 30.0, 20.0),
    );
    assert_eq!(
        sweep_direction(&feet, Some(Vec3::Y)),
        Err(SweepRefusal::AlongFace)
    );
    assert_eq!(
        sweep_direction(&feet, Some(Vec3::ZERO)),
        Err(SweepRefusal::NoDirection)
    );
    assert_eq!(
        sweep_direction(&feet, Some(Vec3::X)),
        Err(SweepRefusal::AlongFace)
    );
    let upright = [line([20.0, 15.0, 10.0], [20.0, 15.0, 30.0])];
    assert_eq!(
        sweep(&upright, UnitVec3::Z, &reach()),
        Err(SweepError::Refused(SweepRefusal::EndAlongSweep(0)))
    );
    let beside = [line([50.0, 0.0, 0.0], [50.0, 0.0, 30.0])];
    assert_eq!(
        sweep_direction(&samples(&beside, |_| None), None),
        Err(SweepRefusal::NoFace)
    );
    assert_eq!(
        sweep(&[], UnitVec3::Y, &reach()),
        Err(SweepError::Refused(SweepRefusal::NoPieces))
    );
    with_cx(|cx| {
        let s = scratch(cx);
        let done = split_by(&s.body, &[s.faces], &beside, UnitVec3::Y, cx).unwrap();
        assert!(done.changes.is_empty(), "the strip misses the sheet");
        // More than a turn of the sheet's section circle, swept in its own plane: its strips
        // are pieces of the plane z = 15, lapping over themselves. SolidCraft refuses it; scx
        // cuts where that plane cuts, halving the sheet, the one answer the point set has.
        let lapped = [arc(
            [20.0, -21.0, 15.0],
            Vec3::Z,
            Vec3::new(-20.0, 21.0, 0.0),
            R,
            FRAC_PI_2 * 5.0,
        )];
        let done = split_by(&s.body, &[s.faces], &lapped, UnitVec3::Y, cx).unwrap();
        near(
            &pieces(&done, s.faces),
            &[whole() / 2.0, whole() / 2.0],
            1e-9,
        );
    });
}

/// SolidCraft's `sketch_arc_splits_exactly_and_misses_are_named` (`crates/kernel-solidcore/src/
/// splitface.rs`): a quarter arc of radius 6 about the corner `(0, 0)` drawn on the top of a
/// `10 x 20 x 30` box, swept along the sketch's normal: the top splits into the quarter disc
/// `9 pi` and the rest, cut along a circle edge, and each new face comes from the top. (The
/// misses half is `split_faces.rs`'s `sc_a_tool_that_misses_is_an_error`.)
#[test]
fn sketch_arc_splits_exactly_and_misses_are_named() {
    with_cx(|cx| {
        let b = the_block([10.0, 20.0, 30.0], cx);
        let top = b.faces.top;
        let chain = [arc([0.0, 0.0, 30.0], Vec3::Z, Vec3::X, 6.0, FRAC_PI_2)];
        let done = split_by(&b.body, &[top], &chain, UnitVec3::Z, cx).unwrap();
        assert_eq!(done.body.faces().len(), 7);
        let quarter = 9.0 * PI;
        near(&pieces(&done, top), &[quarter, 200.0 - quarter], 1e-9);
        let split = done.changes.faces.split_of(top).unwrap();
        assert_eq!(split.pieces.len(), 2);
        assert!(
            done.body.edges().any(|e| matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )),
            "a circle edge"
        );
        clean(&done.body, Class::Solid, cx);
    });
}
