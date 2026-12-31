// Written for solidcorex. Apache-2.0.
//! An open bent sheet thickened toward its bend's axis by the bend's radius or more (row
//! `PF5727`, SolidCraft's `a_surface_thickened_past_its_bends_radius_fills_behind_the_bend`,
//! solidcraft#13704): a floor 10 long, a quarter-cylinder bend of radius 2 and a wall 10 long,
//! all 8 wide. The bend's offset collapses; the floor's and the wall's offsets are mated across
//! it (they meet behind the bend), and each open end of the bend closes on that meeting, the
//! apex (the pin's `side_walls_to_apexes`). Each is held to its closed form: the section is the
//! two strips `t` wide, which overlap in a square of side `t - 2` behind the bend, and the
//! quarter disc of radius 2 about the bend's axis, `8 (20 t - (t - 2)^2 + pi)`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// SolidCraft's bent sheet, its section in the xz plane run 8 along y: the floor z = 0 for
/// x in [-10, 0], the quarter cylinder of radius 2 about the line x = 0, z = 2 from (0, 0) to
/// (2, 2), and the wall x = 2 for z in [2, 12].
fn bent() -> Brep {
    sheet(Up::Away, Section::Line)
}

/// Which way the sheet's natural normal points: toward the bend's axis or away from it.
#[derive(Clone, Copy)]
enum Up {
    Axis,
    Away,
}

/// The sheet past the bend: the wall x = 2, or the cubic from (2, 2) to (3, 12) tangent to it
/// at the bend, bending away from the axis (control points (2, 2), (2, 5), (2.5, 9), (3, 12)).
#[derive(Clone, Copy)]
enum Section {
    Line,
    Cubic,
}

/// The cubic wall's control points in the xz plane.
const CUBIC: [[f64; 2]; 4] = [[2.0, 2.0], [2.0, 5.0], [2.5, 9.0], [3.0, 12.0]];

/// The cubic wall: the cubic of [`CUBIC`] in the xz plane run 8 along y, u along the cubic.
fn cubic_wall() -> Brep {
    let net = CUBIC
        .iter()
        .flat_map(|p| [[p[0], 0.0, p[1]], [p[0], 8.0, p[1]]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, net).unwrap(),
        None,
    )
    .unwrap();
    on_box(&Surface::Nurbs(Arc::new(s)), 0.0, 0.0, 1.0, 1.0)
}

/// The bent sheet past the bend `section`, its natural normal `up` (with the plane wall: the
/// stitch turns the floor to agree with the bend and the wall).
fn sheet(up: Up, section: Section) -> Brep {
    let floor = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let floor = on_box(&Surface::Plane(floor), -10.0, 0.0, 0.0, 8.0);
    // u (arc length) 0 at (2, 2) and pi (a quarter turn of radius 2) at (0, 0): the frame's y
    // is -z
    // reversed, the cylinder's v runs against its axis
    let (sense, v) = match up {
        Up::Axis => (Sense::Reversed, [-8.0, 0.0]),
        Up::Away => (Sense::Forward, [0.0, 8.0]),
    };
    let c = Cylinder::new(
        frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(2.0),
        sense,
    )
    .unwrap();
    let bend = on_box(&Surface::Cylinder(c), 0.0, v[0], PI, v[1]);
    let wall = match section {
        Section::Line => {
            // its frame's y is z turned with its normal
            let (x, z) = match up {
                Up::Axis => (-1.0, [-12.0, -2.0]),
                Up::Away => (1.0, [2.0, 12.0]),
            };
            let wall = Plane::new(frame([2.0, 0.0, 0.0], [x, 0.0, 0.0], [0.0, 1.0, 0.0]));
            on_box(&Surface::Plane(wall), 0.0, z[0], 8.0, z[1])
        }
        Section::Cubic => cubic_wall(),
    };
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The section's area thickened by `t` toward the bend's axis: under the radius the two strips
/// and the quarter ring between the radii `2 - t` and 2; at or past it the two strips less the
/// square they share and the quarter disc.
fn section(t: f64) -> f64 {
    if t < 2.0 {
        20.0 * t + PI / 4.0 * (4.0 - (2.0 - t) * (2.0 - t))
    } else {
        20.0 * t - (t - 2.0) * (t - 2.0) + PI
    }
}

/// The solid's area at or past the radius: the sheet (160 + 8 pi), the moved floor and wall
/// (each `12 - t` long), the two side walls (the section) and the two end walls (`t` by 8).
fn area_past(t: f64) -> f64 {
    160.0 + 8.0 * PI + 16.0 * (12.0 - t) + 2.0 * section(t) + 16.0 * t
}

fn thickened(t: f64) -> Brep {
    let sheet = bent();
    // a point inside the bend's corner: the sheet's point nearest it is on the wall, whose
    // side toward it is the bend's axis's side
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(t),
    };
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
        .body
}

fn held(t: f64) {
    let made = thickened(t);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(t));
    let a = area(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(a, area_past(t));
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "by {t}: {report:?}");
    // the bend is gone from the moved layer: the sheet's three faces, the floor's and the
    // wall's offsets, two side walls and two end walls
    assert_eq!(made.faces().count(), 9, "by {t}");
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&thickened(t)).unwrap()
    );
}

#[test]
fn a_bent_sheet_thickened_by_its_bends_radius_closes_on_the_axis() {
    // SolidCraft's 8 (40 + pi)
    close(8.0 * section(2.0), 8.0 * (40.0 + PI));
    held(2.0);
}

#[test]
fn a_bent_sheet_thickened_past_its_bends_radius_fills_behind_the_bend() {
    // SolidCraft's 8 (60 - 1 + pi)
    close(8.0 * section(3.0), 8.0 * (59.0 + PI));
    held(3.0);
}

#[test]
fn a_bent_sheet_thickened_under_its_bends_radius_keeps_its_bend() {
    // SolidCraft's 8 (20 + 3 pi / 4)
    close(8.0 * section(1.0), 8.0 * (20.0 + 0.75 * PI));
    let made = thickened(1.0);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(1.0));
}

/// The section's area on the side away from the bend's axis, `t` thick: the two strips and the
/// quarter ring between the radii 2 and `2 + t`.
fn outer(t: f64) -> f64 {
    20.0 * t + PI / 4.0 * ((2.0 + t) * (2.0 + t) - 4.0)
}

/// The volume and area of `made`, and that it is a solid with no finding.
fn measured(made: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.is_clean(), "{report:?}");
    (v, a)
}

/// The bent sheet, its natural normal `up`, thickened `toward` on the bend's axis's side and
/// `away` on the other (row `PF5777`).
fn both_ways(up: Up, toward: f64, away: f64) -> Brep {
    let how = match up {
        Up::Axis => Thicken::Both {
            out: mm(toward),
            inside: mm(away),
        },
        Up::Away => Thicken::Both {
            out: mm(away),
            inside: mm(toward),
        },
    };
    let sheet = sheet(up, Section::Line);
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("by {toward} and {away}: {e:?}"))
        .body
}

/// Row `PF5777`: the bent sheet grown both ways, by its bend's radius or more on the axis's
/// side. Whichever way the sheet's normal points, the axis's side is mated across the bend and
/// the other keeps it, a quarter ring of radius `2 + away`: the section is `section(toward) +
/// outer(away)`. The area: the far layer's floor, bend and wall (`160 + 4 pi (2 + away)`), the
/// near layer's floor and wall (`12 - toward` long), the two side walls and the two end walls
/// (`toward + away` by 8). The pin (6589c047a1) gives the same volumes by 4 and 6 symmetric, at
/// either sign.
#[test]
fn a_bent_sheet_grown_both_ways_past_its_bends_radius_fills_behind_it_either_way_up() {
    close(8.0 * (section(2.0) + outer(2.0)), 740.530964914873);
    close(8.0 * (section(3.0) + outer(3.0)), 1109.079632679490);
    for up in [Up::Axis, Up::Away] {
        for (toward, away) in [(2.0, 2.0), (3.0, 3.0), (3.0, 1.0), (2.5, 0.5)] {
            let made = both_ways(up, toward, away);
            let (v, a) = measured(&made);
            close(v, 8.0 * (section(toward) + outer(away)));
            let far = 160.0 + 4.0 * PI * (2.0 + away);
            let near = 16.0 * (12.0 - toward);
            let walls = 2.0 * (section(toward) + outer(away)) + 16.0 * (toward + away);
            close(a, far + near + walls);
            // the far layer's three faces, the near layer's two, two side and two end walls
            assert_eq!(made.faces().count(), 9, "by {toward} and {away}");
        }
    }
}

/// The section of the sheet with the cubic wall thickened by `t` toward the bend's axis, past
/// its radius: the polygon round the sheet's section (floor, quarter circle, cubic), the cubic
/// moved `t` along its normal back to where it meets the floor moved `t` up, and that line,
/// each curve sampled at `n` points (the chords' area converges as `1 / n^2`).
fn cubic_section(t: f64, n: u32) -> f64 {
    let at = |s: f64| {
        let r = 1.0 - s;
        let w = [r * r * r, 3.0 * s * r * r, 3.0 * s * s * r, s * s * s];
        let p = |k: usize| (0..4).map(|i| w[i] * CUBIC[i][k]).sum::<f64>();
        let d = [r * r, 2.0 * s * r, s * s];
        let q = |k: usize| {
            (0..3)
                .map(|i| d[i] * 3.0 * (CUBIC[i + 1][k] - CUBIC[i][k]))
                .sum::<f64>()
        };
        let len = hypot(q(0), q(1));
        // its normal toward the axis: the tangent turned a quarter turn left
        ([p(0), p(1)], [p(0) - t * q(1) / len, p(1) + t * q(0) / len])
    };
    // where the moved cubic meets z = t
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if at(mid).1[1] < t {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let meet = 0.5 * (lo + hi);
    let k = f64::from(n);
    let mut pts = vec![[-10.0, 0.0], [0.0, 0.0]];
    for i in 1..n {
        let a = -PI / 2.0 + PI / 2.0 * f64::from(i) / k;
        pts.push([2.0 * cos(a), 2.0 + 2.0 * sin(a)]);
    }
    pts.extend((0..=n).map(|i| at(f64::from(i) / k).0));
    pts.extend((0..=n).map(|i| at(1.0 - (1.0 - meet) * f64::from(i) / k).1));
    pts.push([-10.0, t]);
    let twice: f64 = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            p[0] * q[1] - q[0] * p[1]
        })
        .sum();
    twice.abs() / 2.0
}

/// Row `PF5777`: the bent sheet with a cubic wall past the bend (a spline neighbour of the
/// collapsed bend) thickened toward the bend's axis by its radius and past it: the floor's and
/// the cubic's offsets are mated across the bend and its open ends close on their meet, as with
/// the plane wall. The volume is 8 times the section (`cubic_section`, its chords' relative
/// error under 1e-8 at 20000 points; an independent Simpson integral gives 428.461937915048
/// at 2.5 and 504.553804203881 at 3). scx's fitted offset and the pin's (`thicken(sheet, -3)`:
/// 504.553817257304) are each within 3e-8 relative of it, 9 faces. By the radius exactly (row
/// `PF5879`, the pin's 348.731135516341 at 2) the floor's offset meets the cubic's on the
/// cubic's first ruling, the two square there: a crossing at the offset's end, not a tangency.
#[test]
fn a_bent_sheet_with_a_spline_wall_thickened_past_its_bend_fills_behind_it() {
    let sheet = sheet(Up::Away, Section::Cubic);
    for (t, pin) in [
        (2.0, 348.731_135_516_341),
        (2.5, 0.0),
        (3.0, 504.553817257304),
    ] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 4.0, 6.0),
            thickness: mm(t),
        };
        let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
            .body;
        let (v, _) = measured(&made);
        let truth = 8.0 * cubic_section(t, 20_000);
        assert!((v - truth).abs() <= 3e-8 * truth, "by {t}: {v} != {truth}");
        if pin > 0.0 {
            assert!((pin - truth).abs() <= 3e-8 * truth, "by {t}: pin {pin}");
        }
        assert_eq!(made.faces().count(), 9, "by {t}");
    }
}

/// The bend of [`net_bent`] alone: the rational quadratic net with control points (0, 0),
/// (2 + `delta`, 0), (2 + `delta`, 2) in the xz plane weighted 1, `1 / sqrt 2`, 1, run 8 along
/// y (a quarter circle at `delta` 0).
fn quarter_net(delta: f64) -> Brep {
    let arc = [[0.0, 0.0], [2.0 + delta, 0.0], [2.0 + delta, 2.0]];
    let net = arc
        .iter()
        .flat_map(|p| [[p[0], 0.0, p[1]], [p[0], 8.0, p[1]]])
        .collect();
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, net).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    on_box(&Surface::Nurbs(Arc::new(s)), 0.0, 0.0, 1.0, 1.0)
}

/// The bent sheet (its natural normal away from the axis) whose bend is the rational quadratic
/// net of the quarter circle, control points (0, 0), (2, 0), (2, 2) in the xz plane weighted 1,
/// `1 / sqrt 2`, 1, run 8 along y: the cylinder of [`sheet`] as a NURBS face, the wall of
/// `section`.
fn net_bent(section: Section) -> Brep {
    let floor = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let floor = on_box(&Surface::Plane(floor), -10.0, 0.0, 0.0, 8.0);
    let bend = quarter_net(0.0);
    let wall = match section {
        Section::Line => {
            let wall = Plane::new(frame([2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
            on_box(&Surface::Plane(wall), 0.0, 2.0, 8.0, 12.0)
        }
        Section::Cubic => cubic_wall(),
    };
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// Row `PF5878`: the bent sheet whose bend is a NURBS face, the rational net of its quarter
/// circle ([`net_bent`]), thickened toward the bend's axis by its radius and past it. The net is
/// read as its cylinder (the pin's thicken reads its input through `CopyAndAddAnalytics`), which
/// collapses whole and is mated across as the cylinder of [`bent`] is: the same closed forms,
/// `8 (40 + pi)` at 2 and `8 (59 + pi)` at 3, as the pin gives on this net
/// (345.132741228718 and 497.132741228718, 9 faces, 21 edges, 14 vertices). Under the radius
/// the bend is kept: its quarter ring, `8 (20 + 3 pi / 4)` at 1.
#[test]
fn a_bent_sheet_whose_bend_is_a_net_thickened_past_its_radius_fills_behind_it() {
    let sheet = net_bent(Section::Line);
    for (t, pin) in [
        (2.0, 345.132_741_228_718),
        (3.0, 497.132_741_228_718),
        (1.0, 0.0),
    ] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 4.0, 6.0),
            thickness: mm(t),
        };
        let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
            .body;
        let (v, a) = measured(&made);
        close(v, 8.0 * section(t));
        if pin > 0.0 {
            close(pin, 8.0 * section(t));
            close(a, area_past(t));
            assert_eq!(
                [
                    made.faces().count(),
                    made.edges().count(),
                    made.vertices().count()
                ],
                [9, 21, 14],
                "by {t}"
            );
        }
    }
}

/// Row `PF5878` with geometry promotion disabled (PF6194): thicken does not read the net bend
/// as its cylinder, so under the radius the bend is offset as the net it is, the same quarter
/// ring `8 (20 + 3 pi / 4)` at 1, and no face of the result is a cylinder.
#[test]
fn without_promotion_a_net_bend_is_thickened_as_its_net() {
    let sheet = net_bent(Section::Line);
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(1.0),
    };
    let d = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = thicken(&sheet, how, Join::Extend, &mut cx).unwrap().body;
    let (v, _) = measured(&made);
    close(v, 8.0 * section(1.0));
    assert!(
        !made
            .faces()
            .any(|f| matches!(f.surface(), Surface::Cylinder(_))),
        "the bend keeps its net"
    );
}

/// Row `PF5878`: the net bend of [`net_bent`] beside the cubic wall, thickened toward the
/// bend's axis by its radius and past it. The net is read as its cylinder and collapses; the
/// edge it shares with the cubic is carried by the cubic's net. The volume is the cubic wall's
/// section's, as with the cylinder bend; the pin gives the same on this net (348.731135516341
/// at 2, 504.553817257304 at 3, 9 faces).
#[test]
fn a_net_bend_beside_a_spline_wall_thickened_past_its_radius_fills_behind_it() {
    let sheet = net_bent(Section::Cubic);
    for (t, pin) in [(2.0, 348.731_135_516_341), (3.0, 504.553_817_257_304)] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 4.0, 6.0),
            thickness: mm(t),
        };
        let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
            .body;
        let (v, _) = measured(&made);
        let truth = 8.0 * cubic_section(t, 20_000);
        assert!((v - truth).abs() <= 3e-8 * truth, "by {t}: {v} != {truth}");
        assert!((pin - truth).abs() <= 3e-8 * truth, "by {t}: pin {pin}");
        assert_eq!(made.faces().count(), 9, "by {t}");
    }
}

/// The section of the sheet with the cubic wall thickened by `t` toward the bend's axis under
/// its radius: the polygon round the sheet's section (floor, quarter circle, cubic), the cubic
/// moved `t` along its normal, the quarter circle of radius `2 - t` and the floor moved `t`
/// up, each curve sampled at `n` points.
fn cubic_section_under(t: f64, n: u32) -> f64 {
    let at = |s: f64| {
        let r = 1.0 - s;
        let w = [r * r * r, 3.0 * s * r * r, 3.0 * s * s * r, s * s * s];
        let p = |k: usize| (0..4).map(|i| w[i] * CUBIC[i][k]).sum::<f64>();
        let d = [r * r, 2.0 * s * r, s * s];
        let q = |k: usize| {
            (0..3)
                .map(|i| d[i] * 3.0 * (CUBIC[i + 1][k] - CUBIC[i][k]))
                .sum::<f64>()
        };
        let len = hypot(q(0), q(1));
        ([p(0), p(1)], [p(0) - t * q(1) / len, p(1) + t * q(0) / len])
    };
    let k = f64::from(n);
    let mut pts = vec![[-10.0, 0.0], [0.0, 0.0]];
    for i in 1..n {
        let a = -PI / 2.0 + PI / 2.0 * f64::from(i) / k;
        pts.push([2.0 * cos(a), 2.0 + 2.0 * sin(a)]);
    }
    pts.extend((0..=n).map(|i| at(f64::from(i) / k).0));
    pts.extend((0..=n).map(|i| at(1.0 - f64::from(i) / k).1));
    let r = 2.0 - t;
    for i in 1..n {
        let a = -PI / 2.0 * f64::from(i) / k;
        pts.push([r * cos(a), 2.0 + r * sin(a)]);
    }
    pts.push([0.0, t]);
    pts.push([-10.0, t]);
    let twice: f64 = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            p[0] * q[1] - q[0] * p[1]
        })
        .sum();
    twice.abs() / 2.0
}

/// Row `PF5878`: the net bend beside the cubic wall thickened by 1, under its radius: the bend
/// is kept, its quarter ring between radii 1 and 2 (10 faces, 24 edges, 16 vertices).
#[test]
fn a_net_bend_beside_a_spline_wall_thickened_under_its_radius_keeps_its_bend() {
    let sheet = net_bent(Section::Cubic);
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(1.0),
    };
    let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap()
        .body;
    let (v, _) = measured(&made);
    let truth = 8.0 * cubic_section_under(1.0, 20_000);
    assert!((v - truth).abs() <= 3e-8 * truth, "{v} != {truth}");
    assert_eq!(
        [
            made.faces().count(),
            made.edges().count(),
            made.vertices().count()
        ],
        [10, 24, 16]
    );
}

/// Row `PF5878`: the bend beside the cubic wall (as a cylinder and as its net) thickened to
/// within a few millionths of its radius 2. The bend is kept while its rim arcs moved onto
/// the offset (radius `r = 2 - t`, a quarter turn) are edges at the zone 1e-5: their ends,
/// `sqrt 2 r` apart, part first, at `t` = 1.999992929. Kept, the solid is clean under Full
/// (to 1.9999928); past that it is never a solid with degenerate rims: the floor's and the
/// cubic's offsets are mated across the bend (9 faces) or, where that mate cannot be built
/// (`refused`), the bend's collapse is refused by name. Built sides meet the section truth.
#[test]
fn a_bent_sheet_with_a_spline_wall_thickened_by_nearly_its_radius_keeps_or_mates_its_bend() {
    for sheet in [sheet(Up::Away, Section::Cubic), net_bent(Section::Cubic)] {
        for (t, faces) in [
            (1.999_989, Some(10)),
            (1.999_991, Some(10)),
            (1.999_992_8, Some(10)),
            (1.999_993, None),
            (1.999_994, None),
            (1.999_995, Some(9)),
            (1.999_999, Some(9)),
            (2.0, Some(9)),
        ] {
            let how = Thicken::Toward {
                point: Point3::new(1.0, 4.0, 6.0),
                thickness: mm(t),
            };
            let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx));
            let Some(faces) = faces else {
                let e = made.map(|_| ()).unwrap_err();
                assert!(format!("{e:?}").contains("Collapses"), "by {t}: {e:?}");
                continue;
            };
            let made = made.unwrap_or_else(|e| panic!("by {t}: {e:?}")).body;
            let (v, _) = measured(&made);
            // Under the radius the mated solid differs from the kept one only by the sliver
            // between the bend's offset arc and the corner the mate makes,
            // `(1 - pi / 4) (2 - t)^2` a section (below 1e-10 here): one truth for both.
            let truth = 8.0
                * if t < 2.0 {
                    cubic_section_under(t, 20_000)
                } else {
                    cubic_section(t, 20_000)
                };
            assert!((v - truth).abs() <= 3e-8 * truth, "by {t}: {v} != {truth}");
            assert_eq!(made.faces().count(), faces, "by {t}");
        }
    }
}

/// Row `PF5878`: the net bend is checked against the operation's document before it is read
/// as its cylinder: a sheet made at the default resolution, thickened in a document of twice
/// it, is of another document (as the cylinder bend is).
#[test]
fn a_net_bend_of_another_document_is_refused_before_it_is_read() {
    let doc = Document::with_resolution(Resolution::new(mm(2e-5)).unwrap());
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(3.0),
    };
    for sheet in [net_bent(Section::Line), net_bent(Section::Cubic), bent()] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = thicken(&sheet, how, Join::Extend, &mut cx).unwrap_err();
        assert!(matches!(e, OffsetError::OtherDocument), "{e:?}");
        let e = scx_boolean::with_analytics(
            &sheet,
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_err();
        assert!(
            matches!(
                e,
                scx_boolean::BooleanError::Refused(
                    scx_boolean::BooleanRefusal::OtherDocument { .. }
                )
            ),
            "{e:?}"
        );
    }
}

/// Whether `thicken` of `sheet` by 3 builds within the budget `limit`; `false` where it runs
/// out.
fn builds_within(sheet: &Brep, limit: u64) -> bool {
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(3.0),
    };
    let d = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_budget(limit),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    match thicken(sheet, how, Join::Extend, &mut cx) {
        Ok(_) => true,
        // a run out of budget may surface as the face pair it left undecided
        Err(e) if format!("{e:?}").contains("Exhausted") => false,
        Err(e) => panic!("at {limit}: {e:?}"),
    }
}

/// The least budget `thicken` of `sheet` by 3 builds within (a bisection: a smaller limit
/// runs out).
fn least_budget(sheet: &Brep) -> u64 {
    let (mut lo, mut hi) = (0_u64, 1_u64);
    while !builds_within(sheet, hi) {
        lo = hi;
        hi *= 2;
    }
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if builds_within(sheet, mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

/// The work `thicken` of `sheet` by 3 charges a caller metering its own budget across it
/// ([`Cx::metered`]).
fn metered_work(sheet: &Brep) -> u64 {
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(3.0),
    };
    let mut outer = Budget::unlimited();
    with_cx(|cx| cx.metered(&mut outer, |inner| thicken(sheet, how, Join::Extend, inner))).unwrap();
    outer.used()
}

/// Row `PF5878`: the reading of the net bend as its cylinder, the thicken and its gate draw
/// on one budget: the raw sheet needs exactly the prepared (already read) sheet's least limit
/// plus the reading's own work, and charges a caller metering across it that much more, once.
#[test]
fn a_net_bend_is_read_and_thickened_within_one_budget() {
    let raw = net_bent(Section::Line);
    let mut budget = Budget::unlimited();
    let prepared = scx_boolean::with_analytics(
        &raw,
        &Document::default(),
        Proofs::Prove,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let read = budget.used();
    assert!(read > 0);
    let (r, p) = (least_budget(&raw), least_budget(&prepared));
    assert_eq!(r, p + read, "raw {r}, prepared {p}, read {read}");
    let (wr, wp) = (metered_work(&raw), metered_work(&prepared));
    assert_eq!(wr, wp + read, "raw {wr}, prepared {wp}, read {read}");
}

/// Row `PF5878`: the reading is bounded: a net a little off its quarter circle (its corner
/// pole moved `delta` out) is not its cylinder and keeps its net; on the circle it is read.
#[test]
fn a_net_bend_off_its_circle_keeps_its_net() {
    for (delta, read) in [(0.0, true), (1e-5, false), (1e-2, false)] {
        let bend = quarter_net(delta);
        let made = scx_boolean::with_analytics(
            &bend,
            &Document::default(),
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(made.is_some(), read, "delta {delta}");
        if let Some(b) = made {
            assert!(
                b.faces()
                    .all(|f| matches!(f.surface(), Surface::Cylinder(_))),
                "delta {delta}"
            );
        }
    }
}

/// The net bend beside the spline wall, thickened past its radius on budgets up to one that is enough: each short
/// one says that it ran out, in the feet the wall's meet with the floor is looked for from too, and none that the
/// bend's offset collapses.
#[test]
fn a_net_bend_past_its_radius_short_of_budget_says_so() {
    let sheet = net_bent(Section::Cubic);
    let doc = Document::default();
    let run = |limit| {
        let mut plain = PlainCx::with_budget(limit);
        thicken(
            &sheet,
            Thicken::Out(mm(2.5)),
            Join::Extend,
            &mut plain.cx(&doc),
        )
        .map(|d| d.body)
    };
    let whole = measured(&run(u64::MAX).unwrap()).0;
    let (mut limit, mut wrong) = (0, Vec::new());
    let made = loop {
        match run(limit) {
            Ok(body) => break body,
            Err(e) if e.kind() == ErrorKind::Exhausted => {}
            Err(e) => wrong.push((limit, e)),
        }
        limit += 1 + limit / 200;
        assert!(limit < 1_000_000);
    };
    let (first, last) = (wrong.first(), wrong.last());
    assert!(
        wrong.is_empty(),
        "{} below {limit}, {first:?} to {last:?}",
        wrong.len()
    );
    assert_eq!(measured(&made).0.to_bits(), whole.to_bits());
}
