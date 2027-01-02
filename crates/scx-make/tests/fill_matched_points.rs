// Written for solidcorex. Apache-2.0.
//! [`fill_matched`] through points (row PF1797), the pin's general fill tests
//! (`fill_general_tests.rs`) carried to the height field:
//!
//! - an L-shaped hexagon in `z = 0`, G1 to neighbours whose normal is `z`, fills with its
//!   plane; at G0 through a point 3 above the inside of the L, the surface passes through it
//!   (the fill's own measure, and the surface evaluated at the point's plane coordinates);
//! - a tube's end (a circle, one side) at G0 through a point raised over its middle;
//! - hostile specs refused by name: tolerances not positive (the curvature tolerance may be
//!   tolerance, points not finite or more than [`MAX_FILL_POINTS`], a point outside the loop.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_curve::Line;
use scx_make::{
    MAX_FILL_POINTS, MatchedAcross, MatchedFill, MatchedSpec, MatchedStation, PatchError,
    PatchRefusal, fill_matched,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

const TOL: f64 = 1e-5;
const ANGLE: f64 = 0.05 * core::f64::consts::PI / 180.0;

fn spec(points: &[Point3]) -> MatchedSpec<'_> {
    MatchedSpec {
        tol: TOL,
        angle_tol: ANGLE,
        curvature_tol: f64::INFINITY,
        points,
        crown: 0.0,
    }
}

/// The L's corners, counter-clockwise about `z`.
const L: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 10.0],
    [10.0, 10.0],
    [10.0, 20.0],
    [0.0, 20.0],
];

/// The L's stations: G1 (`g1`) to a neighbour whose normal is `z`, leaving inwards, or G0.
fn l_stations(g1: bool) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> {
    move |k, ts| {
        let (a, b) = (L[k], L[(k + 1) % 6]);
        let t = Vec3::new(b[0] - a[0], b[1] - a[1], 0.0)
            .normalized()
            .unwrap()
            .as_vec();
        let inward = Vec3::new(0.0, 0.0, 1.0).cross(t);
        Ok(ts
            .iter()
            .map(|&s| MatchedStation {
                point: Point3::new(a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s, 0.0),
                across: g1.then_some(MatchedAcross {
                    leave: inward,
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    bend: None,
                    jet: None,
                }),
                corner: s == 0.0,
                clash: false,
            })
            .collect())
    }
}

/// A loop's stations, side by side.
type Stations<'a> = dyn FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> + 'a;

fn run(
    sides: usize,
    stations: &mut Stations<'_>,
    spec: &MatchedSpec<'_>,
) -> Result<MatchedFill, PatchError> {
    fill_matched(
        sides,
        stations,
        spec,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The fill's point over `p`: its surface at `p`'s plane coordinates.
fn over(f: &MatchedFill, p: Point3) -> Point3 {
    let d = p - f.origin;
    let [x, y, z] = f
        .surface
        .point([d.dot(f.axes[0]), d.dot(f.axes[1])], [Approach::Above; 2])
        .unwrap();
    Point3::new(x, y, z)
}

#[test]
fn a_planar_polygon_is_its_plane_and_a_point_lifts_it() {
    let f = run(6, &mut l_stations(true), &spec(&[])).unwrap();
    let mut off = 0.0f64;
    for i in 1..20 {
        for j in 1..20 {
            let (x, y) = (f64::from(i), f64::from(j));
            if x > 10.0 && y > 10.0 {
                continue;
            }
            off = off.max(over(&f, Point3::new(x, y, 0.0)).z.abs());
        }
    }
    eprintln!("L: {:?} spans, the plane within {off:e}", f.spans);
    assert!(off < 1e-8, "{off}");
    assert!(f.point_deviation <= 0.0, "{}", f.point_deviation);
    // G0 with a point 3 above the inside of the L: the surface passes through it.
    let point = Point3::new(5.0, 5.0, 3.0);
    let f = run(6, &mut l_stations(false), &spec(&[point])).unwrap();
    let at = over(&f, point);
    eprintln!(
        "L through a point: {:?} spans, off the loop {:e}, off the point {:e} ({at:?})",
        f.spans, f.deviation, f.point_deviation
    );
    assert!(f.deviation <= TOL && f.point_deviation <= TOL);
    assert!((at - point).length() <= TOL, "{at:?}");
}

/// A circle of radius 10 in `z = 0`, one side, G0.
#[allow(clippy::unnecessary_wraps)]
fn tube_end(_: usize, ts: &[f64]) -> Result<Vec<MatchedStation>, PatchError> {
    Ok(ts
        .iter()
        .map(|t| {
            let a = t * core::f64::consts::TAU;
            MatchedStation {
                point: Point3::new(10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0),
                across: None,
                corner: false,
                clash: false,
            }
        })
        .collect())
}

#[test]
fn a_tube_end_rises_through_a_point_over_its_middle() {
    let point = Point3::new(1.0, -2.0, 4.0);
    let f = run(1, &mut tube_end, &spec(&[point])).unwrap();
    assert!(f.deviation <= TOL && f.point_deviation <= TOL, "{f:?}");
    assert!((over(&f, point) - point).length() <= TOL);
}

/// Every limit short of a fill's work ends as `Exhausted`, and at its work the fill is the one
/// without a limit.
#[test]
fn a_fill_short_of_its_work_is_exhausted() {
    let points = [Point3::new(1.0, -2.0, 4.0)];
    let at = |limit: u64| {
        let mut budget = Budget::new(limit);
        let made = fill_matched(1, &mut tube_end, &spec(&points), &mut budget, &Stop::new());
        (made.map(|f| format!("{f:?}")), budget.charged())
    };
    let (free, cost) = at(u64::MAX);
    assert!(free.is_ok(), "{free:?}");
    assert_eq!(at(cost), (free, cost));
    for limit in (0..20).map(|k| cost * k / 20).chain([cost - 1]) {
        let made = at(limit).0;
        assert!(
            matches!(made, Err(PatchError::Exhausted(_))),
            "{limit} of {cost}: {made:?}"
        );
    }
}

#[test]
fn hostile_specs_and_points_are_refused() {
    let refused = |s: &MatchedSpec<'_>| run(1, &mut tube_end, s).unwrap_err();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        for s in [
            MatchedSpec {
                tol: bad,
                ..spec(&[])
            },
            MatchedSpec {
                angle_tol: bad,
                ..spec(&[])
            },
        ] {
            assert_eq!(refused(&s), PatchError::Refused(PatchRefusal::MatchSpec));
        }
    }
    // The curvature tolerance may be infinite (no G2 asked), not otherwise unbounded.
    for bad in [0.0, -1.0, f64::NAN] {
        let s = MatchedSpec {
            curvature_tol: bad,
            ..spec(&[])
        };
        assert_eq!(refused(&s), PatchError::Refused(PatchRefusal::MatchSpec));
    }
    let nan = [Point3::new(f64::NAN, 0.0, 0.0)];
    assert_eq!(
        refused(&spec(&nan)),
        PatchError::Refused(PatchRefusal::MatchPoints { given: 1 })
    );
    let many = vec![Point3::new(0.0, 0.0, 1.0); MAX_FILL_POINTS + 1];
    assert_eq!(
        refused(&spec(&many)),
        PatchError::Refused(PatchRefusal::MatchPoints {
            given: MAX_FILL_POINTS + 1
        })
    );
    // A point not over the inside of the loop (the pin's "a point off the far side").
    let out = [Point3::new(0.0, 0.0, 1.0), Point3::new(30.0, 0.0, 0.0)];
    assert_eq!(
        refused(&spec(&out)),
        PatchError::Refused(PatchRefusal::PointOutside(1))
    );
}

/// The hexagon of radius 10 lifted onto the dome `z = 3 - 0.02 (x^2 + y^2)`: G0 stations.
fn dome_stations() -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> {
    let hex: Vec<[f64; 2]> = (0..6)
        .map(|k| f64::from(k) * core::f64::consts::TAU / 6.0)
        .map(|a| [10.0 * fmath::cos(a), 10.0 * fmath::sin(a)])
        .collect();
    move |k, ts| {
        let (a, b) = (hex[k], hex[(k + 1) % 6]);
        Ok(ts
            .iter()
            .map(|&s| {
                let (x, y) = (a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s);
                MatchedStation {
                    point: Point3::new(x, y, 3.0 - 0.02 * (x * x + y * y)),
                    across: None,
                    corner: s == 0.0,
                    clash: false,
                }
            })
            .collect())
    }
}

/// The pin's `a_crown_fills_the_middle_of_a_patch_and_leaves_its_loop_alone` (row PF1848):
/// positions only and no points is the pin's plain fill (`fill::fill_loop`), its net the
/// pin's (16 x 14 spans on the hexagon's dome at 2e-5); a crown leaves that fit as it is,
/// raises the domain's middle by `crown` times the domain's diagonal (the bubble is 1 there)
/// and lowers it as much for `-crown`, and the loop's stations stay where they were.
#[test]
fn a_crown_fills_the_middle_of_a_patch_and_leaves_its_loop_alone() {
    let with = |crown| MatchedSpec {
        tol: 2e-5,
        crown,
        ..spec(&[])
    };
    let plain = run(6, &mut dome_stations(), &with(0.0)).unwrap();
    assert_eq!((plain.crowned, plain.spans), (0, [16, 14]));
    let dom = plain.surface.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let mid = [0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y)];
    let size = fmath::hypot(hi.x - lo.x, hi.y - lo.y);
    let at = |f: &MatchedFill| {
        let p = f.surface.point(mid, [Approach::Above; 2]).unwrap();
        Vec3::new(p[0], p[1], p[2]).dot(plain.normal)
    };
    for crown in [0.25, -0.25] {
        let full = run(6, &mut dome_stations(), &with(crown)).unwrap();
        assert!(full.crowned > 0, "the crown needs room inside the loop");
        assert_eq!(
            full.deviation, plain.deviation,
            "the crown must not touch the fit"
        );
        let bump = at(&full) - at(&plain);
        assert!(
            (bump - crown * size).abs() < 1e-9 * size,
            "crown {crown}: the middle moved {bump}, not {}",
            crown * size
        );
        let mut stations = dome_stations();
        for k in 0..6 {
            for s in stations(k, &[0.0, 0.3, 0.7]).unwrap() {
                let off = |f: &MatchedFill| (over(f, s.point) - s.point).length();
                assert!(
                    off(&full) <= off(&plain) + 1e-9,
                    "the crowned fill left the loop"
                );
            }
        }
    }
}

/// Issue #4935: a crowned fill rises along the fill's normal, and on a plane at 45 degrees two of
/// its parts tie. At the last tilt that still counts as 45 and at the first that does not, a
/// rectangle has one normal from each of its lines and both ways round, each line stored once and
/// read from its other end where the loop runs back: the corners then come from the other line,
/// and may differ in the last bit.
#[test]
fn a_crowned_fill_has_one_side_where_the_tie_ends() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let asked = MatchedSpec {
        crown: 0.25,
        ..spec(&[])
    };
    let up = |ox: f64, e: f64, start: usize, back: bool| {
        let n = Vec3::new(1.0, -1.0 - e, 0.0).normalized().unwrap();
        let y = n.as_vec().cross(Vec3::Z);
        let at = corners.map(|[a, b]| Point3::new(ox, -1.3, 2.9) + Vec3::Z * a + y * b);
        let lines = [0, 1, 2, 3].map(|k: usize| Line::new(at[k], at[(k + 1) % 4] - at[k]).unwrap());
        let mut stations = |k: usize, ts: &[f64]| {
            let read = |&t: &f64| MatchedStation {
                point: if back {
                    lines[(start + 7 - k) % 4].point(1.0 - t)
                } else {
                    lines[(start + k) % 4].point(t)
                },
                across: None,
                corner: t == 0.0,
                clash: false,
            };
            Ok(ts.iter().map(read).collect())
        };
        run(4, &mut stations, &asked).unwrap().normal.x > 0.0
    };
    let mut wrong = Vec::new();
    for ox in [-66.3, 3.7, 812.9, 9e6] {
        let (mut near, mut off) = (0.0, 1e-8);
        assert!(up(ox, near, 0, false) && !up(ox, off, 0, false), "{ox}");
        loop {
            let e = 0.5 * (near + off);
            if e <= near || e >= off {
                break;
            }
            if up(ox, e, 0, false) {
                near = e;
            } else {
                off = e;
            }
        }
        for (e, side) in [(near, true), (off, false)] {
            for (start, back) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
                if up(ox, e, start, back) != side {
                    wrong.push(format!("{ox} {e:e} from {start}, back {back}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}
