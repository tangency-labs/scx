// Written for solidcorex. Apache-2.0.
//! Inward shells of tapered parts whose hollow closes on the way, or whose corners run out (#2680, row
//! `PF12184`). Every volume is held to the integral of the sections over the height: a polygon whose
//! sides have moved, each corner rounded by what is left of its radius.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, NotHonoured, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_taper::{Span, Taper, TaperFaces, extrude};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Loops of corners, each with its radius, the material on the left of every loop.
#[derive(Clone)]
struct Outline(Vec<Vec<([f64; 2], f64)>>);

/// A corner: the sides' directions before and after it, half its turn, its place and its radius.
type At = ([f64; 2], [f64; 2], f64, [f64; 2], f64);

fn round(r: f64, corners: &[[f64; 2]]) -> Vec<([f64; 2], f64)> {
    corners.iter().map(|&c| (c, r)).collect()
}

fn rectangle(a: f64, b: f64, r: f64) -> Outline {
    let (x, y) = (0.5 * a, 0.5 * b);
    Outline(vec![round(r, &[[-x, -y], [x, -y], [x, y], [-x, y]])])
}

fn triangle(a: f64, b: f64, r: f64) -> Outline {
    Outline(vec![round(r, &[[-0.5 * a, 0.0], [0.5 * a, 0.0], [0.0, b]])])
}

impl Outline {
    fn with(mut self, inner: Vec<([f64; 2], f64)>) -> Self {
        self.0.push(inner);
        self
    }

    fn corners(ring: &[([f64; 2], f64)]) -> Vec<At> {
        let n = ring.len();
        let along = |i: usize| {
            let (a, b) = (ring[i % n].0, ring[(i + 1) % n].0);
            let d = [b[0] - a[0], b[1] - a[1]];
            let l = fmath::hypot(d[0], d[1]);
            [d[0] / l, d[1] / l]
        };
        let at = |i: usize| {
            let (e, f) = (along(i + n - 1), along(i));
            let turn = fmath::atan2(e[0] * f[1] - e[1] * f[0], e[0] * f[0] + e[1] * f[1]);
            (e, f, 0.5 * turn, ring[i].0, ring[i].1)
        };
        (0..n).map(at).collect()
    }

    fn region(&self) -> Region {
        let mut rings = self.0.iter().map(|ring| {
            let all = Self::corners(ring);
            let ends: Vec<[Point2; 2]> = (all.iter())
                .map(|&(e, f, half, v, r)| {
                    let l = r * fmath::tan(half.abs());
                    let a = Point2::new(v[0] - e[0] * l, v[1] - e[1] * l);
                    [a, Point2::new(v[0] + f[0] * l, v[1] + f[1] * l)]
                })
                .collect();
            let mut sides = Vec::new();
            for (i, &(e, _, half, _, r)) in all.iter().enumerate() {
                let [a, b] = ends[i];
                if r > 0.0 {
                    let (s, way) = if half > 0.0 {
                        (r, Sense::Forward)
                    } else {
                        (-r, Sense::Reversed)
                    };
                    let c = Point2::new(a.x - e[1] * s, a.y + e[0] * s);
                    sides.push(Segment::arc(c, a, b, way));
                }
                sides.push(Segment::line(b, ends[(i + 1) % ends.len()][0]));
            }
            sides
        });
        let outer = rings.next().unwrap();
        Region::new(outer, rings.collect(), Document::default().resolution()).unwrap()
    }

    /// Its area with every side moved out by `d`: a corner keeps what is left of its radius, and is
    /// sharp past that. Only while no side runs out.
    fn area(&self, d: f64) -> f64 {
        let mut area = 0.0;
        for ring in &self.0 {
            for (i, &(_, _, half, p, r)) in Self::corners(ring).iter().enumerate() {
                let q = ring[(i + 1) % ring.len()].0;
                let t = fmath::tan(half);
                area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
                area += fmath::hypot(q[0] - p[0], q[1] - p[1]) * d + t * d * d;
                if r > 0.0 {
                    let left = (r + d * half.signum()).max(0.0);
                    area -= (t - half) * left * left;
                }
            }
        }
        area
    }

    /// The volume from `z0` to `z1` with the sides `d + g z` out at the height `z`.
    fn volume(&self, [d, g]: [f64; 2], [z0, z1]: [f64; 2]) -> f64 {
        let mut stops = vec![z0, z1];
        for ring in &self.0 {
            for (_, _, half, _, r) in Self::corners(ring) {
                stops.push((-r * half.signum() - d) / g);
            }
        }
        stops.retain(|z| z.is_finite() && *z >= z0 && *z <= z1);
        stops.sort_by(f64::total_cmp);
        // A quadratic between two of them.
        let part = |w: &[f64]| {
            let at = |z: f64| self.area(d + g * z);
            (w[1] - w[0]) / 6.0 * (at(w[0]) + 4.0 * at(0.5 * (w[0] + w[1])) + at(w[1]))
        };
        stops.windows(2).map(part).sum()
    }

    /// Extruded `h` along `up` from the origin, leaning out by `degrees` on the way.
    fn body(&self, h: f64, degrees: f64, cx: &mut Cx<'_>) -> (Brep, TaperFaces) {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(h));
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        let made = extrude(&self.region(), &frame, span, taper, cx).unwrap();
        (made.body, made.faces)
    }
}

/// The caps asked open: the one drawn, the other.
type Open = [bool; 2];

fn open_of(faces: &TaperFaces, [start, end]: Open) -> Vec<FaceId> {
    let ends = faces.ends.iter().copied().filter(|_| end);
    start
        .then_some(faces.start)
        .into_iter()
        .chain(ends)
        .collect()
}

/// The shell of `outline` extruded `h` at `degrees`.
fn shelled(
    outline: &Outline,
    [h, degrees, wall]: [f64; 3],
    open: Open,
    cx: &mut Cx<'_>,
) -> (Vec<FaceId>, Result<Done<Shelled>, OffsetError>) {
    let (body, faces) = outline.body(h, degrees, cx);
    let open = open_of(&faces, open);
    let made = shell(&body, &open, Length::from_mm(-wall), Join::Extend, cx);
    (open, made)
}

fn measured(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-11).unwrap();
    let budget = &mut Budget::unlimited();
    let v = scx_mass::volume(b, acc, &mut Scratch::new(), budget, &Stop::new());
    v.unwrap().value
}

/// The volume of the shell whose hollow runs from `z0` to `z1`.
fn shell_volume(outline: &Outline, [h, degrees, wall]: [f64; 3], hollow: [f64; 2]) -> f64 {
    let angle = degrees * (PI / 180.0);
    let g = fmath::tan(angle);
    let inside = [-wall / fmath::cos(angle), g];
    outline.volume([0.0, g], [0.0, h]) - outline.volume(inside, hollow)
}

fn plain(corners: &[[f64; 2]], r: f64) -> Outline {
    Outline(vec![round(r, corners)])
}

/// A rectangle 24 by 15 with a radius for each corner.
fn uneven(r: [f64; 4]) -> Outline {
    let corners = [[0.0, 0.0], [24.0, 0.0], [24.0, 15.0], [0.0, 15.0]];
    Outline(vec![corners.into_iter().zip(r).collect()])
}

/// An outline with one inside corner.
fn ell(r: f64) -> Outline {
    let corners = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 12.0],
        [14.0, 12.0],
        [14.0, 26.0],
        [0.0, 26.0],
    ];
    plain(&corners, r)
}

/// An outline with two.
fn tee(r: f64) -> Outline {
    let corners = [
        [-6.0, 0.0],
        [6.0, 0.0],
        [6.0, 14.0],
        [18.0, 14.0],
        [18.0, 26.0],
        [-18.0, 26.0],
        [-18.0, 14.0],
        [-6.0, 14.0],
    ];
    plain(&corners, r)
}

/// A box 40 by 34 with a square hole 10 wide, its corners rounded by `r`.
fn holed(r: f64) -> Outline {
    let hole = [[-5.0, -5.0], [-5.0, 5.0], [5.0, 5.0], [5.0, -5.0]];
    rectangle(40.0, 34.0, 3.0).with(round(r, &hole))
}

const NONE: Open = [false; 2];
const DRAWN: Open = [true, false];
const OTHER: Open = [false, true];
const BOTH: Open = [true; 2];

/// A shell to be made: its sizes, which ends are asked open and which of them stay shut, and the volume.
struct Want {
    sizes: [f64; 3],
    open: Open,
    shut: Open,
    volume: f64,
}

/// The shell of `outline` in both modes and with the picks in either order: a clean solid of that volume,
/// the very body of the shell without the picks that stay shut, each of which is named.
fn holds(outline: &Outline, want: &Want) {
    let Want {
        sizes,
        open,
        shut,
        volume,
    } = *want;
    for proofs in MODES {
        let case = format!("{sizes:?}, {open:?} open, {proofs:?}");
        with_cx(proofs, |cx| {
            let (body, faces) = outline.body(sizes[0], sizes[1], cx);
            let wall = Length::from_mm(-sizes[2]);
            let asked = open_of(&faces, open);
            let covered = open_of(&faces, shut);
            let back: Vec<FaceId> = asked.iter().rev().copied().collect();
            for picks in [&asked, &back] {
                let made = shell(&body, picks, wall, Join::Extend, cx);
                let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                let report = check(&made.body, cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{case}: {report:?}"
                );
                let got = measured(&made.body);
                assert!(
                    (got - volume).abs() <= 1e-9 * volume,
                    "{case}: {got} for {volume}"
                );
                let mut named: Vec<Entity> = covered.iter().map(|&f| Entity::Face(f)).collect();
                named.sort();
                let mut said: Vec<Entity> = Vec::new();
                for w in &made.report.warnings {
                    let sealed = WarningKind::PickNotHonoured {
                        why: NotHonoured::ShellSealed,
                    };
                    assert_eq!(w.kind, sealed, "{case}");
                    said.push(w.entity);
                }
                said.sort();
                assert_eq!(said, named, "{case}");
                if !covered.is_empty() {
                    let left: Vec<FaceId> = (picks.iter().copied())
                        .filter(|f| !covered.contains(f))
                        .collect();
                    let plain = shell(&body, &left, wall, Join::Extend, cx).unwrap();
                    assert_eq!(
                        format!("{:?}", made.body),
                        format!("{:?}", plain.body),
                        "{case}: not the shell without the pick"
                    );
                }
            }
        });
    }
}

/// [`holds`] for a hollow from `hollow[0]` to `hollow[1]`, by the integral.
fn built(outline: &Outline, sizes: [f64; 3], [open, shut]: [Open; 2], hollow: [f64; 2]) {
    let volume = shell_volume(outline, sizes, hollow);
    holds(
        outline,
        &Want {
            sizes,
            open,
            shut,
            volume,
        },
    );
}

/// The height at which the walls of the hollow meet, `inner` the radius of the largest circle in the
/// outline's sharp sides.
fn meet(inner: f64, [_, degrees, wall]: [f64; 3]) -> f64 {
    let angle = degrees * (PI / 180.0);
    (wall / fmath::cos(angle) - inner) / fmath::tan(angle)
}

/// The box of #2680: 20 by 14 with corners of 3, 12 high, leaning in by 10 degrees, wall 5. Its hollow
/// closes at 10.905, under the top. Asked open there, the top stays closed and has its whole wall, so the
/// hollow ends at 7: 2498.818992. (solidcore lets it run up to its ridge and leaves 1.095 of stock over
/// it: 2480.216346.)
#[test]
fn a_hollow_that_closes_under_the_top_leaves_it_a_whole_wall() {
    let outline = rectangle(20.0, 14.0, 3.0);
    let sizes = [12.0, -10.0, 5.0];
    let ridge = meet(7.0, sizes);
    assert!((ridge - 10.905_120).abs() < 1e-6, "{ridge}");
    let to_the_ridge = shell_volume(&outline, sizes, [5.0, ridge]);
    assert!(
        (to_the_ridge - 2_480.216_346).abs() < 1e-6,
        "{to_the_ridge}"
    );
    let whole = shell_volume(&outline, sizes, [5.0, 7.0]);
    assert!((whole - 2_498.818_992).abs() < 1e-6, "{whole}");
    built(&outline, sizes, [OTHER, OTHER], [5.0, 7.0]);
    built(&outline, sizes, [BOTH, OTHER], [0.0, 7.0]);
    // a thicker wall, and the top so low that the ridge is a hair over it: open
    built(&outline, [12.0, -10.0, 5.5], [OTHER, OTHER], [5.5, 6.5]);
    built(&outline, [10.9, -10.0, 5.0], [OTHER, NONE], [5.0, 10.9]);
}

/// A taller part: the hollow ends in its own ridge, or in a point, under the wall of the top, whether
/// that is asked open or not. Leaning out it closes over the floor.
#[test]
fn a_hollow_ends_where_its_walls_meet() {
    let triangle_inner = 1200.0 / (40.0 + 2.0 * fmath::hypot(20.0, 30.0));
    for (outline, inner, sizes) in [
        (rectangle(20.0, 14.0, 3.0), 7.0, [16.0, -10.0, 5.0]),
        (rectangle(14.0, 14.0, 3.0), 7.0, [16.0, -10.0, 5.0]),
        (
            triangle(40.0, 30.0, 6.0),
            triangle_inner,
            [33.0, -10.0, 6.0],
        ),
    ] {
        let end = meet(inner, sizes);
        assert!(end < sizes[0] - sizes[2], "{end}");
        built(&outline, sizes, [NONE, NONE], [sizes[2], end]);
        built(&outline, sizes, [OTHER, OTHER], [sizes[2], end]);
        built(&outline, sizes, [DRAWN, NONE], [0.0, end]);
        built(&outline, sizes, [BOTH, OTHER], [0.0, end]);
    }
    let (outline, sizes) = (rectangle(20.0, 14.0, 3.0), [30.0, 10.0, 8.0]);
    let end = meet(7.0, sizes);
    assert!(end > 0.0 && end < 8.0, "{end}");
    built(&outline, sizes, [DRAWN, DRAWN], [8.0, 22.0]);
}

/// A five-sided part whose hollow loses a side on the way up, where the formula ends. The volumes are
/// another integral's, of the sides' half planes clipped one by one at 40,000 heights.
#[test]
fn a_hollow_that_loses_a_side_on_the_way_is_right() {
    let corners = [
        [0.0, 0.0],
        [22.0, 0.0],
        [26.0, 14.0],
        [10.0, 24.0],
        [-6.0, 12.0],
    ];
    let outline = plain(&corners, 4.0);
    for (open, shut, clipped) in [
        (NONE, NONE, 8_166.202_4),
        (OTHER, OTHER, 8_166.202_4),
        (DRAWN, NONE, 8_098.495_2),
    ] {
        for proofs in MODES {
            with_cx(proofs, |cx| {
                let (asked, made) = shelled(&outline, [22.0, -10.0, 9.0], open, cx);
                let made = made.unwrap();
                assert!(check(&made.body, cx, Scope::Full).unwrap().is_clean());
                let got = measured(&made.body);
                assert!(
                    (got - clipped).abs() < 1e-4,
                    "{open:?}: {got} for {clipped}"
                );
                let told = made.report.warnings.len();
                assert_eq!(told, if shut == NONE { 0 } else { asked.len() });
            });
        }
    }
}

/// The same part with corners so small that they run out on the part too, and a hollow that loses a side but
/// stays open at the top. The volumes are the clipped half planes' again, at 300 Gauss points.
#[test]
fn a_hollow_loses_a_side_where_the_parts_corners_run_out() {
    let corners = [
        [0.0, 0.0],
        [22.0, 0.0],
        [26.0, 14.0],
        [10.0, 24.0],
        [-6.0, 12.0],
    ];
    let outline = plain(&corners, 2.0);
    for (sizes, open, clipped) in [
        ([29.0, -10.0, 5.7], NONE, 8_873.911_0),
        ([29.0, -10.0, 4.3], OTHER, 7_677.662_1),
        ([13.0, -25.0, 5.7], DRAWN, 3_544.140_9),
    ] {
        for proofs in MODES {
            with_cx(proofs, |cx| {
                let made = shelled(&outline, sizes, open, cx).1;
                let made = made.unwrap_or_else(|e| panic!("{sizes:?}, {open:?}: {e:?}"));
                assert!(check(&made.body, cx, Scope::Full).unwrap().is_clean());
                assert!(made.report.warnings.is_empty());
                let got = measured(&made.body);
                assert!(
                    (got - clipped).abs() < 1e-6 * clipped,
                    "{got} for {clipped}"
                );
            });
        }
    }
}

/// Inside corners and holes: a corner of the hollow runs out on the way, or the wall uses it up whole.
#[test]
fn a_corner_runs_out_beside_inside_corners_and_holes() {
    for outline in [ell(3.0), tee(3.0), holed(2.0), holed(0.0)] {
        for [degrees, wall] in [[-10.0, 1.0], [-5.0, 2.5], [5.0, 3.5], [-5.0, 4.0]] {
            let sizes = [12.0, degrees, wall];
            built(&outline, sizes, [NONE, NONE], [wall, 12.0 - wall]);
            built(&outline, sizes, [DRAWN, NONE], [0.0, 12.0 - wall]);
            built(&outline, sizes, [OTHER, NONE], [wall, 12.0]);
            built(&outline, sizes, [BOTH, NONE], [0.0, 12.0]);
        }
    }
}

/// A corner that runs out on the part itself, under its end: its cone ends in its tip there.
#[test]
fn an_outer_corner_that_runs_out_leaves_the_hollow_its_walls() {
    for outline in [
        triangle(20.0, 18.0, 2.0),
        rectangle(20.0, 14.0, 1.5),
        ell(1.5),
        // one that runs out, two that don't and a sharp one
        uneven([1.0, 4.0, 2.5, 0.0]),
    ] {
        for wall in [0.2, 1.0, 2.0] {
            let sizes = [12.0, -10.0, wall];
            built(&outline, sizes, [NONE, NONE], [wall, 12.0 - wall]);
            built(&outline, sizes, [DRAWN, NONE], [0.0, 12.0 - wall]);
            built(&outline, sizes, [OTHER, NONE], [wall, 12.0]);
        }
    }
}

/// Leaning out, it is the part's own inside corners that run out, those of a hole too. The hollow's have the
/// wall more of radius. Where the wall is so thin that they run out as well, the shell is refused.
#[test]
fn an_inside_corner_of_the_part_that_runs_out_leaves_the_hollow_its_walls() {
    for outline in [ell(1.5), tee(1.0), holed(2.0)] {
        for wall in [2.2, 3.5] {
            let sizes = [13.0, 10.0, wall];
            built(&outline, sizes, [NONE, NONE], [wall, 13.0 - wall]);
            built(&outline, sizes, [DRAWN, NONE], [0.0, 13.0 - wall]);
            built(&outline, sizes, [OTHER, NONE], [wall, 13.0]);
        }
    }
    for proofs in MODES {
        with_cx(proofs, |cx| {
            let made = shelled(&tee(1.0), [13.0, 10.0, 1.0], DRAWN, cx).1;
            assert_eq!(made.unwrap_err().kind(), ErrorKind::Refused);
        });
    }
}

/// The triangle of #2680, its wall 0.00001 thinner than its corners.
#[test]
fn a_wall_just_thinner_than_a_triangle_s_corners_is_built() {
    let outline = triangle(24.0, 20.0, 2.5);
    for wall in [2.499_9, 2.499_985, 2.499_99, 2.499_995, 2.5] {
        for (open, hollow) in [
            (NONE, [wall, 12.0 - wall]),
            (DRAWN, [0.0, 12.0 - wall]),
            (OTHER, [wall, 12.0]),
        ] {
            let sizes = [12.0, 0.0, wall];
            let want = shell_volume(&outline, sizes, hollow);
            for proofs in MODES {
                with_cx(proofs, |cx| {
                    let made = shelled(&outline, sizes, open, cx).1;
                    let made = made.unwrap_or_else(|e| panic!("{wall}, {open:?}: {e:?}"));
                    assert!(check(&made.body, cx, Scope::Full).unwrap().is_clean());
                    let got = measured(&made.body);
                    // rounds under the resolution may go: 3 of them, 12 high
                    assert!((got - want).abs() < 1e-8 * want, "{wall}: {got} for {want}");
                });
            }
        }
    }
}

/// `b` with every face on the spline image of its surface, a cone's no further than its tip; its ids
/// stay.
fn splined(b: &Brep) -> Brep {
    let mut d = b.clone().into_draft();
    for f in b.faces() {
        let mut on = f.uv_box().unwrap();
        if let Surface::Cone(c) = f.surface() {
            let tip = -c.radius().mm() / fmath::tan(c.half_angle());
            let (lo, hi) = (on.min(), on.max());
            let v = if c.half_angle() > 0.0 {
                [lo.y.max(tip), hi.y]
            } else {
                [lo.y, hi.y.min(tip)]
            };
            on = Extent2d::from_bounds(lo.x, v[0], hi.x, v[1]).unwrap();
        }
        let image = f.surface().to_nurbs(&on).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    let made = d.finish_unoriented(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// Turned in space and far off, and every wall a spline on its own plane or cone: the same volumes. The last
/// part has corners that end in a tip and is only turned: a spline that ends there isn't read as its cone.
#[test]
fn the_place_and_the_writing_of_the_walls_change_nothing() {
    let turn = Affine::rotation(
        Point3::new(310.0, -70.0, 11.0),
        Vec3::new(1.0, 2.0, 3.0),
        0.7,
    )
    .unwrap();
    for (outline, sizes, open, hollow, tip) in [
        (
            rectangle(20.0, 14.0, 3.0),
            [12.0, -10.0, 5.0],
            OTHER,
            [5.0, 7.0],
            false,
        ),
        (ell(3.0), [12.0, -5.0, 2.5], OTHER, [2.5, 12.0], false),
        (holed(2.0), [12.0, -5.0, 2.5], DRAWN, [0.0, 9.5], false),
        (
            rectangle(20.0, 14.0, 1.5),
            [12.0, -10.0, 2.0],
            OTHER,
            [2.0, 12.0],
            true,
        ),
    ] {
        let want = shell_volume(&outline, sizes, hollow);
        for proofs in MODES {
            with_cx(proofs, |cx| {
                let (body, faces) = outline.body(sizes[0], sizes[1], cx);
                let open = open_of(&faces, open);
                let mut moved = body.edit();
                moved.transform(&turn, &Document::default()).unwrap();
                let moved = moved.finish(&Document::default()).unwrap().0;
                let splines = (!tip).then(|| splined(&body));
                let copies = splines.iter().map(|b| ("splines", b));
                for (name, b) in copies.chain([("turned", &moved)]) {
                    let made = shell(b, &open, Length::from_mm(-sizes[2]), Join::Extend, cx);
                    let made = made.unwrap_or_else(|e| panic!("{name} {sizes:?}: {e:?}"));
                    assert!(check(&made.body, cx, Scope::Full).unwrap().is_clean());
                    let got = measured(&made.body);
                    assert!((got - want).abs() < 1e-7 * want, "{name}: {got} for {want}");
                }
            });
        }
    }
}

/// Where the hollow would part at a neck on the way up, it isn't made this way: whatever is built is
/// right, and a refusal is one by name.
#[test]
fn a_neck_that_closes_on_the_way_gives_no_wrong_body() {
    let corners = [
        [0.0, 0.0],
        [16.0, 0.0],
        [16.0, 5.0],
        [26.0, 5.0],
        [26.0, 0.0],
        [42.0, 0.0],
        [42.0, 16.0],
        [26.0, 16.0],
        [26.0, 11.0],
        [16.0, 11.0],
        [16.0, 16.0],
        [0.0, 16.0],
    ];
    let outline = plain(&corners, 1.5);
    for proofs in MODES {
        with_cx(proofs, |cx| {
            let e = shelled(&outline, [12.0, -5.0, 2.2], OTHER, cx)
                .1
                .unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
        });
    }
}

/// Each way is on one budget: what is told is what was paid, and one unit less is a spent budget.
#[test]
fn the_ways_are_paid_for_in_full() {
    let runs_out = ell(2.0);
    for (outline, degrees) in [(rectangle(8.0, 7.0, 1.0), -10.0), (runs_out, -5.0)] {
        let (body, faces) = with_cx(Proofs::Prove, |cx| outline.body(12.0, degrees, cx));
        crate::shell_covered_pick::told_whole(&body, &faces.ends);
        crate::shell_covered_pick::only_paid_in_full(&body, &faces.ends);
    }
}
