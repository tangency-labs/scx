// Written for solidcorex. Apache-2.0.
//! Inward shells, the top open, of drafted prisms with rounded corners (rows `PF12068`,
//! `PF12069`, `PF12072`), and of a plate under such a boss (row `PF12073`, #2993): a wall tangent to its corner's cone at any draft, a corner that the wall
//! uses up on the way or whole, and a wall exactly as thick as the corner's radius. Every volume is
//! held to its integral over the height, whose sections are polygons with rounded or sharp corners;
//! the boss, whose foot and top are rounded, to the volumes its issue gives.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use core::ops::RangeInclusive;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope, check};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc_b11;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A convex polygon, counter-clockwise, its corners rounded by `r`.
struct Outline {
    corners: Vec<[f64; 2]>,
    r: f64,
}

impl Outline {
    fn rectangle(a: f64, b: f64, r: f64) -> Self {
        let (x, y) = (0.5 * a, 0.5 * b);
        let corners = vec![[-x, -y], [x, -y], [x, y], [-x, y]];
        Self { corners, r }
    }

    /// The outline moved by `(x, y)`.
    fn at(mut self, x: f64, y: f64) -> Self {
        for c in &mut self.corners {
            *c = [c[0] + x, c[1] + y];
        }
        self
    }

    /// The outline turned by `degrees` about the origin.
    fn turned(mut self, degrees: f64) -> Self {
        let (sn, cs) = fmath::sin_cos(degrees * (PI / 180.0));
        for c in &mut self.corners {
            *c = [cs * c[0] - sn * c[1], sn * c[0] + cs * c[1]];
        }
        self
    }

    /// Its base `a` along x, `b` high.
    fn triangle(a: f64, b: f64, r: f64) -> Self {
        let corners = vec![[-0.5 * a, 0.0], [0.5 * a, 0.0], [0.0, b]];
        Self { corners, r }
    }

    /// The unit direction of side `i`.
    fn along(&self, i: usize) -> [f64; 2] {
        let n = self.corners.len();
        let (a, b) = (self.corners[i % n], self.corners[(i + 1) % n]);
        let d = [b[0] - a[0], b[1] - a[1]];
        let l = fmath::hypot(d[0], d[1]);
        [d[0] / l, d[1] / l]
    }

    /// The tangent of half the turn at corner `i`.
    fn half_turn(&self, i: usize) -> f64 {
        let (e, f) = (self.along(i + self.corners.len() - 1), self.along(i));
        let turn = fmath::atan2(e[0] * f[1] - e[1] * f[0], e[0] * f[0] + e[1] * f[1]);
        fmath::tan(0.5 * turn)
    }

    fn region(&self) -> Region {
        let n = self.corners.len();
        let ends: Vec<[Point2; 3]> = (0..n)
            .map(|i| {
                let (e, f, v) = (self.along(i + n - 1), self.along(i), self.corners[i]);
                let l = self.r * self.half_turn(i);
                let a = [v[0] - e[0] * l, v[1] - e[1] * l];
                [
                    Point2::new(a[0], a[1]),
                    Point2::new(v[0] + f[0] * l, v[1] + f[1] * l),
                    Point2::new(a[0] - e[1] * self.r, a[1] + e[0] * self.r),
                ]
            })
            .collect();
        let mut sides = Vec::new();
        for (i, &[a, b, centre]) in ends.iter().enumerate() {
            sides.push(Segment::arc(centre, a, b, Sense::Forward));
            sides.push(Segment::line(b, ends[(i + 1) % n][0]));
        }
        Region::new(sides, Vec::new(), Document::default().resolution()).unwrap()
    }

    /// The volume from `z0` to `z1` of the outline whose sides stand `d + g z` out at the height
    /// `z`: a corner keeps the radius `r + d + g z` while that is above zero, and is sharp past it.
    fn volume(&self, [d, g]: [f64; 2], [z0, z1]: [f64; 2]) -> f64 {
        let n = self.corners.len();
        let (mut area, mut around, mut turns) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let (p, q) = (self.corners[i], self.corners[(i + 1) % n]);
            area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            around += fmath::hypot(q[0] - p[0], q[1] - p[1]);
            turns += self.half_turn(i);
        }
        let section = |z: f64| {
            let (out, left) = (d + g * z, self.r + d + g * z);
            let rounds = if left > 0.0 { left * left } else { 0.0 };
            area + around * out + turns * out * out - (turns - PI) * rounds
        };
        let simpson = |a: f64, b: f64| {
            (b - a) / 6.0 * (section(a) + 4.0 * section(0.5 * (a + b)) + section(b))
        };
        let used_up = -(self.r + d) / g;
        if used_up > z0 && used_up < z1 {
            simpson(z0, used_up) + simpson(used_up, z1)
        } else {
            simpson(z0, z1)
        }
    }

    /// The shell, `wall` thick and the top open, of the outline extruded `h`, its walls leaning
    /// out by `degrees` on the way up.
    fn shelled(
        &self,
        h: f64,
        degrees: f64,
        wall: f64,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Shelled>, OffsetError> {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(h));
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        let made = extrude(&self.region(), &frame, span, taper, cx).unwrap();
        let wall = Length::from_mm(-wall);
        shell(&made.body, &made.faces.ends, wall, Join::Extend, cx)
    }

    /// The volume of [`Self::shelled`]: a wall `t` thick along its normal stands `t / cos` off
    /// across the height.
    fn shell_volume(&self, h: f64, degrees: f64, wall: f64) -> f64 {
        let angle = degrees * (PI / 180.0);
        let g = fmath::tan(angle);
        let inside = [-wall / fmath::cos(angle), g];
        self.volume([0.0, g], [0.0, h]) - self.volume(inside, [wall, h])
    }

    /// [`Self::shelled`] in both modes: a clean solid of its integral's volume and `faces` faces.
    fn holds(&self, values: [f64; 3], faces: usize) {
        self.holds_told(values, faces..=faces, false);
    }

    /// [`Self::holds`], with a word on the body where `told`.
    fn holds_told(&self, [h, degrees, wall]: [f64; 3], faces: RangeInclusive<usize>, told: bool) {
        let want = self.shell_volume(h, degrees, wall);
        for proofs in MODES {
            let case = format!("{degrees} degrees, wall {wall}, {proofs:?}");
            with_cx(proofs, |cx| {
                let done = self.shelled(h, degrees, wall, cx);
                let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert_eq!(
                    !done.report.warnings.is_empty(),
                    told,
                    "{case}: {:?}",
                    done.report
                );
                let body = done.body;
                let report = check(&body, cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{case}: {report:?}"
                );
                let (acc, stop) = (RelAccuracy::new(1e-11).unwrap(), Stop::new());
                let got = volume(
                    &body,
                    acc,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                );
                let got = got.unwrap().value;
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{case}: {got} for {want}"
                );
                let made = body.faces().count();
                assert!(faces.contains(&made), "{case}: {made} faces");
            });
        }
    }
}

/// The drafts at which the sine and the tangent of the angle round to either side of one another:
/// every wall still meets its corner's cone along the one line they touch on (row `PF12068`).
#[test]
fn a_drafted_rounded_box_is_shelled_at_every_draft() {
    let outline = Outline::rectangle(30.0, 22.0, 4.0);
    for degrees in [
        1.0, 1.5, 2.0, 2.5, 3.0, 4.9, 5.0, 5.1, 7.0, 8.9, 9.0, 9.1, 10.0, 13.0, 15.0, 18.0, 21.0,
    ] {
        outline.holds([9.0, degrees, 1.0], 19);
    }
    for degrees in [
        -1.0, -1.5, -2.0, -2.5, -3.0, -4.9, -5.0, -5.1, -7.0, -8.9, -9.0, -9.1, -10.0,
    ] {
        outline.holds([9.0, degrees, 1.0], 19);
    }
}

/// Leaning in, a corner of radius 3 has 0.88 left at the top: less than the wall, so inside it runs
/// out to a point on the way up, and above that the walls meet in an edge (row `PF12069`).
#[test]
fn a_corner_that_runs_out_inside_the_wall_ends_in_a_point() {
    let outline = Outline::rectangle(28.0, 18.0, 3.0);
    outline.holds([12.0, -10.0, 1.0], 19);
    outline.holds([12.0, -5.0, 2.5], 19);
    Outline::triangle(40.0, 30.0, 3.0).holds([12.0, -5.0, 2.5], 15);
}

/// What is read of a drafted box to see whether the wall uses its corners up is paid for with the shell, also
/// where it does not and the shell is made by another way.
#[test]
fn a_corner_looked_at_for_nothing_is_paid_for_with_the_shell() {
    for (outline, degrees) in [
        (Outline::rectangle(30.0, 22.0, 4.0), 5.0),
        (Outline::rectangle(28.0, 18.0, 3.0), -10.0),
    ] {
        let doc = Document::default();
        let mut p = scx_brep::op::PlainCx::new();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(12.0));
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        let made = extrude(&outline.region(), &frame, span, taper, &mut p.cx(&doc)).unwrap();
        crate::shell_covered_pick::told_whole(&made.body, &made.faces.ends);
        crate::shell_covered_pick::only_paid_in_full(&made.body, &made.faces.ends);
    }
}

/// Leaning out, the corner is used up at the floor and comes back above it.
#[test]
fn a_corner_that_begins_above_the_floor_begins_in_a_point() {
    Outline::rectangle(28.0, 18.0, 3.0).holds([20.0, 9.0, 4.0], 19);
}

/// A wall thicker than the corner is all the way up leaves none of it inside, as in a straight box.
#[test]
fn a_corner_used_up_all_the_way_up_is_sharp_inside() {
    let outline = Outline::rectangle(28.0, 18.0, 3.0);
    outline.holds([12.0, -5.0, 4.0], 15);
    outline.holds([12.0, 5.0, 5.0], 15);
}

/// The tapers and volumes of issue #3069, a corner of the outline's frame at the origin: a wall's
/// touch with its corner's cone was lost there, and which angles were hit hung on the place.
#[test]
fn a_tapered_box_beside_the_origin_is_shelled_at_the_reported_angles() {
    for ([a, b, r, h], degrees, want) in [
        ([20.0, 14.0, 3.0, 12.0], -9.0, 859.821_015),
        ([20.0, 14.0, 3.0, 12.0], 5.0, 973.649_791),
        ([20.0, 14.0, 3.0, 12.0], 9.0, 1_013.856_997),
        ([20.0, 14.0, 3.0, 12.0], 13.0, 1_059.161_223),
        ([60.0, 40.0, 6.0, 20.0], -13.0, 5_686.469_788),
        ([60.0, 40.0, 6.0, 20.0], 13.0, 6_324.274_151),
        ([80.0, 50.0, 5.0, 20.0], -5.0, 8_592.466_709),
        ([80.0, 50.0, 5.0, 20.0], 5.0, 8_834.633_856),
        ([80.0, 50.0, 5.0, 20.0], 5.1, 8_837.806_951),
        ([80.0, 50.0, 5.0, 20.0], 9.0, 8_974.744_871),
    ] {
        let outline = Outline::rectangle(a, b, r).at(0.5 * a, 0.5 * b);
        let integral = outline.shell_volume(h, degrees, 1.0);
        assert!((integral - want).abs() < 1e-6, "{degrees}: {integral}");
        outline.holds([h, degrees, 1.0], 19);
    }
}

/// Every tenth of a degree of taper from 0.1 to 30, both ways, at two places of the outline
/// (#3069): beside the origin as drawn, and turned and moved.
#[test]
fn a_taper_is_walked_from_a_tenth_to_thirty_degrees_at_two_places() {
    let near = Outline::rectangle(20.0, 14.0, 3.0).at(10.0, 7.0);
    let away = Outline::rectangle(20.0, 14.0, 3.0)
        .turned(35.128)
        .at(17.3, -41.9);
    for tenths in 1..=300_i32 {
        let degrees = f64::from(tenths) / 10.0;
        for outline in [&near, &away] {
            outline.holds([4.0, degrees, 1.0], 19);
            outline.holds([4.0, -degrees, 1.0], 19);
        }
    }
}

/// A wall as thick as the corner's radius uses the corner up exactly, however sharp the corner: the
/// radius of an arc given by its ends is off the number written by its rounding (row `PF12072`).
#[test]
fn a_wall_as_thick_as_a_triangle_s_corner_leaves_it_sharp_inside() {
    for (a, b, r) in [
        (24.0, 20.0, 1.0),
        (24.0, 20.0, 2.5),
        (40.0, 35.0, 3.0),
        (18.0, 32.0, 2.0),
    ] {
        Outline::triangle(a, b, r).holds([12.0, 0.0, r], 12);
    }
}

/// A hair before the corner is used up, where the round left of one corner is within the zone of its
/// sharp edge and the next corner's is not: no corner is sharpened alone. The rounds left are shorter
/// than the resolution, so each has a face of its own or none.
#[test]
fn a_wall_a_hair_under_a_triangle_s_corners_leaves_them_all_round() {
    Outline::triangle(24.0, 20.0, 2.5).holds_told([12.0, 0.0, 2.499_994_3], 12..=15, true);
    Outline::triangle(14.0, 40.0, 2.0).holds_told([12.0, 0.0, 1.999_998], 12..=15, true);
}

/// A drafted box 56 by 42 with corners of 8, 12 high, its walls leaning in by 1 in 2, cut off by a
/// plane that meets the height `z` at `x = 10 + b z`, where `b = -0.5 + h / 12`: the wall there
/// leans `h` more than the others over the height. On the far side in x where `far`, which changes
/// the order its faces come in. With its top.
fn trimmed(h: f64, far: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let sign = if far { -1.0 } else { 1.0 };
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(12.0));
    let taper = Taper::new(fmath::atan2(0.5, 1.0), Corner::Extend);
    let region = Outline::rectangle(56.0, 42.0, 8.0).region();
    let whole = extrude(&region, &frame, span, taper, cx).unwrap().body;
    let out = Vec3::new(sign, 0.0, 0.5 - h / 12.0);
    let on = Point3::new(sign * 10.0, 0.0, 0.0);
    let past = Frame::new(on, out, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let corner = on - past.x().as_vec() * 100.0 - past.y().as_vec() * 100.0;
    let past = Frame::new(corner, out, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let size = [200.0, 200.0, 100.0].map(Length::from_mm);
    let off = block(&past, size, cx).unwrap().body;
    let cut = boolean(&whole, &off, BooleanOp::Subtract, cx).unwrap().body;
    let mut tops = cut.faces().filter(|f| {
        let mut on = f.uses().map(|u| u.start().point().z);
        on.all(|z| (z - 12.0).abs() < 1e-6)
    });
    let top = tops.next().unwrap().id();
    assert!(tops.next().is_none());
    drop(tops);
    (cut, top)
}

/// How far the inner wall behind the cut of [`trimmed`] stands from the wall `t` within it, along
/// its normal at the top's height, where the cavity opens.
fn miss(body: &Brep, h: f64, far: bool, t: f64) -> f64 {
    let sign = if far { -1.0 } else { 1.0 };
    let b = -0.5 + h / 12.0;
    let (long, asked) = (fmath::hypot(1.0, b), 10.0 + 12.0 * b);
    let walls = body.faces().filter_map(|f| {
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
        // its place on the axis' plane y = 0 at the top's height
        let x = o.x - n.z * (12.0 - o.z) / n.x + n.y * o.y / n.x;
        let along = (n.x * sign).abs() > 0.8 && n.y.abs() < 1e-6;
        (along && sign * x > -1.0 && sign * x < 9.0).then_some(sign * x)
    });
    let inner = walls.fold(f64::INFINITY, f64::min);
    (inner - (asked - t * long)) / long
}

/// One side leans a little otherwise than the rest (row `PF12069`). The cavity's walls are its
/// faces' own offsets, or the shell is refused by name: a drafted extrusion with one slope for all
/// would put that wall 1.15e-5 from its place at the top, within the tolerance half way up. Off by a
/// millionth it is declined too: where a corner runs out hangs on the walls many times over.
#[test]
fn a_side_that_leans_otherwise_keeps_its_own_offset() {
    for (proofs, far) in MODES.into_iter().flat_map(|m| [(m, false), (m, true)]) {
        for h in [
            0.0, 1.0e-9, -1.0e-9, 1.0e-6, -1.0e-6, 1.98e-5, -1.98e-5, 2.1e-5, 1.0e-3,
        ] {
            let case = format!("{h}, far {far}, {proofs:?}");
            with_cx(proofs, |cx| {
                let (body, top) = trimmed(h, far, cx);
                let wall = Length::from_mm(-4.0);
                match shell(&body, &[top], wall, Join::Extend, cx) {
                    Ok(done) => {
                        let off = miss(&done.body, h, far, 4.0).abs();
                        assert!(off <= 1.0e-8, "{case}: {off}");
                        assert!(h.abs() < 1.0e-8, "{case}: built");
                        let report = check(&done.body, cx, Scope::Full).unwrap();
                        assert!(report.is_clean(), "{case}: {report:?}");
                    }
                    Err(e) => {
                        assert!(h.abs() > 1.0e-8, "{case}: {e:?}");
                        assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e:?}");
                    }
                }
                // What the declined route read is told, whichever way it went on.
                assert!(h.abs() < 1.0e-8 || cx.scratch.unreported() > 0, "{case}");
            });
        }
    }
}

/// Every step of the drafted cavity is on one budget: a grant that ends in the reading, the
/// sections, the extrusion or the cut is spent, not a refusal of the shape; and the whole of it, as
/// the report tells it, is enough for the shell with as much again for the parts given a share.
#[test]
fn a_short_grant_ends_the_drafted_cavity_wherever_it_runs_out() {
    let outline = Outline::rectangle(28.0, 18.0, 3.0);
    let doc = Document::default();
    let made = with_cx(Proofs::Prove, |cx| {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(12.0));
        let taper = Taper::new(PI / 18.0, Corner::Extend);
        extrude(&outline.region(), &frame, span, taper, cx).unwrap()
    });
    let run = |limit: u64, stop: &Stop| {
        let (mut scratch, short) = (Scratch::new(), Settings::new().with_budget(limit));
        let mut cx = Cx::new(&doc, &short, &mut scratch, stop, &NoTrace);
        let wall = Length::from_mm(-1.0);
        shell(&made.body, &made.faces.ends, wall, Join::Extend, &mut cx).map(|d| d.report.work)
    };
    let going = Stop::new();
    let work = run(u64::MAX, &going).unwrap();
    assert!(work > 100, "{work}");
    for part in 0..40 {
        let limit = work * part / 40;
        let e = run(limit, &going).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}");
    }
    assert!(run(2 * work, &going).is_ok());
    let stop = Stop::new();
    stop.set();
    let e = run(u64::MAX, &stop).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// A plate 60 by 50, 10 thick, and on it a boss 10 high on `outline`, its walls leaning out by
/// `degrees`; the boss' foot rounded by 1.2 and its top by 1.
fn plate_with_boss(outline: &Region, side: f64, degrees: f64) -> Brep {
    let boss = with_cx(Proofs::Prove, |cx| {
        let frame = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(10.0));
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        extrude(outline, &frame, span, taper, cx).unwrap().body
    });
    let plate = sc_b11::block([-30.0, -25.0, 0.0], [60.0, 50.0, 10.0]);
    let whole = sc_b11::union(&plate, &boss);
    let whole = sc_b11::fillet(&whole, &[[0.0, -side, 10.0]], 1.2);
    let top = side + 10.0 * fmath::tan(degrees * (PI / 180.0));
    sc_b11::fillet(&whole, &[[0.0, -top, 20.0]], 1.0)
}

/// The volume of [`plate_with_boss`] shelled 0.8, open below, and a clean solid.
fn boss_shell_volume(outline: &Region, side: f64, degrees: f64, proofs: Proofs) -> f64 {
    let case = format!("{degrees} degrees, {proofs:?}");
    let body = plate_with_boss(outline, side, degrees);
    let open = sc_b11::face_at(&body, [0.0, 0.0, 0.0]);
    let made = with_cx(proofs, |cx| {
        let wall = Length::from_mm(-0.8);
        shell(&body, &[open], wall, Join::Extend, cx).map(|d| d.body)
    });
    let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sc_b11::sound(&case, &made);
    sc_b11::vol(&made)
}

/// The shell under a tapered boss builds at the angles where its cones were refused, and at every
/// angle beside them (row `PF12073`, #2993, by `PF12068`'s cure).
#[test]
fn a_plate_is_shelled_under_a_boss_at_every_draft() {
    let boss = Outline::rectangle(24.0, 18.0, 4.0).region();
    let (left, right, r) = (Point2::new(-8.0, 0.0), Point2::new(8.0, 0.0), 7.0);
    let at = |c: Point2, y: f64| Point2::new(c.x, y);
    let sides = vec![
        Segment::line(at(left, -r), at(right, -r)),
        Segment::arc(right, at(right, -r), at(right, r), Sense::Forward),
        Segment::line(at(right, r), at(left, r)),
        Segment::arc(left, at(left, r), at(left, -r), Sense::Forward),
    ];
    let slot = Region::new(sides, Vec::new(), Document::default().resolution()).unwrap();
    for (outline, side, degrees, want) in [
        (&boss, 9.0, 5.0, 4599.8699),
        (&boss, 9.0, -5.0, 4479.6907),
        (&boss, 9.0, 9.0, 4654.9149),
        (&slot, 7.0, 5.0, 4590.8881),
        (&slot, 7.0, -5.0, 4471.9641),
    ] {
        for proofs in MODES {
            let got = boss_shell_volume(outline, side, degrees, proofs);
            assert!((got - want).abs() < 1e-4, "{degrees}: {got} for {want}");
        }
    }
    // the more it leans out, the more it holds
    for (outline, side) in [(&boss, 9.0), (&slot, 7.0)] {
        let mut last = 0.0;
        for degrees in [
            -15.0, -11.0, -9.1, -9.0, -8.9, -5.1, -5.0, -4.9, -1.0, 1.0, 4.9, 5.0, 5.1, 8.9, 9.0,
            9.1, 11.0, 15.0,
        ] {
            let got = boss_shell_volume(outline, side, degrees, Proofs::Sample);
            assert!(got > last, "{degrees}: {got} after {last}");
            last = got;
        }
    }
}
