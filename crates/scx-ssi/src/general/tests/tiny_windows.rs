// Written for solidcorex. Apache-2.0.
//! Row PF7642: two flat sheets at an angle, asked in windows so small that each lies within the
//! coincidence of the other's plane whatever the angle between them. They cross, or pass each
//! other; they are no coincident piece. From plain values, and the four asks of a pleated loft
//! (`booleans ladder/04-spline-profiles/011-crossing-pleated-loft-skins-joined`) that showed it.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{Traced, intersect};

/// The bilinear net through four corners, row by row, over `0..1` by `v..v + 1`.
fn sheet(v: f64, corners: [[f64; 3]; 4]) -> Surface {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![v, v, v + 1.0, v + 1.0]).unwrap();
    let net = Net::new(2, 2, corners.to_vec()).unwrap();
    Surface::from(NurbsSurface::new(ku, kv, net, None).unwrap())
}

/// The unit square about `(100.5, 100.5, up)` turned `degrees` about the x direction.
fn turned(degrees: f64, up: f64) -> Surface {
    let angle = degrees.to_radians();
    let (s, c) = (fmath::sin(angle), fmath::cos(angle));
    let at = |u: f64, v: f64| [100.0 + u, 100.5 + (v - 0.5) * c, up + (v - 0.5) * s];
    sheet(
        0.0,
        [at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
    )
}

fn window(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
    Extent2d::from_bounds(a, b, c, d).unwrap()
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Traced {
    let (mut budget, stop) = (Budget::new(20_000), Stop::new());
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let within = Length::from_mm(6.25e-7);
    intersect(
        a,
        ae,
        b,
        be,
        [Accuracy::ZERO; 2],
        res,
        within,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
}

/// What an answer holds: branches, touches, coincident pieces.
fn counts(t: &Traced) -> [usize; 3] {
    [t.branches.len(), t.touches.len(), t.coincident.len()]
}

/// The distance between the ends of the one branch of `t`.
fn long(t: &Traced) -> f64 {
    let c = &t.branches[0].curve;
    let d = c.domain();
    let at = |x: f64| c.point(x, scx_nurbs::Approach::Above).unwrap();
    let (p, q) = (at(d.min()), at(d.max()));
    Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
}

/// Two squares through the line `y = 100.5` at 1 to 90 degrees. In windows 2e-6 wide, under the
/// resolution, the crossing is one point; as long as the windows and past the resolution it is a
/// curve of that length, however near the sheets stay to each other across it.
#[test]
fn sheets_that_cross_at_an_angle_in_a_small_window_are_no_coincident_piece() {
    let mut wrong = Vec::new();
    for degrees in [1.0, 10.0, 45.0, 88.0, 90.0] {
        for (half_u, half_v) in [(1e-6, 1e-6), (1e-4, 1e-6), (0.5, 1e-6)] {
            let e = window(0.5 - half_u, 0.5 - half_v, 0.5 + half_u, 0.5 + half_v);
            let (flat, lean) = (turned(0.0, 0.0), turned(degrees, 0.0));
            for swapped in [false, true] {
                let (a, b) = if swapped {
                    (&lean, &flat)
                } else {
                    (&flat, &lean)
                };
                let t = ask(a, &e, b, &e);
                let want = if half_u > 5e-6 { [1, 0, 0] } else { [0, 1, 0] };
                let ok = counts(&t) == want
                    && (want[0] == 0 || (long(&t) - 2.0 * half_u).abs() < 1e-6)
                    && t.touches
                        .iter()
                        .all(|x| x.point.distance(Point3::new(100.5, 100.5, 0.0)) <= 2e-6);
                if !ok {
                    wrong.push((degrees, half_u, swapped, counts(&t)));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The same crossing in windows whose far sides stand 0.3, 0.7 and 3 coincidences (half the
/// resolution, 5e-6) off the other sheet. The first two lie within the coincidence whole: the
/// first is read as a piece whose places follow the other's; the second is not, its corners being
/// over half the coincidence off, and was answered as a region in both faces.
#[test]
fn a_strip_that_reaches_the_coincidence_at_an_angle_is_a_crossing() {
    let mut wrong = Vec::new();
    for degrees in [1.0_f64, 10.0, 45.0, 88.0, 90.0] {
        for high in [1.5e-6, 3.5e-6, 1.5e-5] {
            let half = high / fmath::sin(degrees.to_radians());
            let e = window(0.4, 0.5 - half, 0.6, 0.5 + half);
            let (flat, lean) = (turned(0.0, 0.0), turned(degrees, 0.0));
            for swapped in [false, true] {
                let (a, b) = if swapped {
                    (&lean, &flat)
                } else {
                    (&flat, &lean)
                };
                let t = ask(a, &e, b, &e);
                if counts(&t) != [1, 0, 0] || (long(&t) - 0.2).abs() > 1e-6 {
                    wrong.push((degrees, high, swapped, counts(&t)));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The angle that tells a piece from a crossing is the one two directions are read as parallel
/// within, half a degree: just under it a window within the coincidence is one piece, as it is
/// at no angle, and just past it the crossing it holds.
#[test]
fn half_a_degree_tells_a_piece_from_a_crossing() {
    let e = window(0.4, 0.5 - 1e-6, 0.6, 0.5 + 1e-6);
    for (degrees, together) in [(0.49, true), (0.51, false)] {
        for swapped in [false, true] {
            let (flat, lean) = (turned(0.0, 0.0), turned(degrees, 0.0));
            let (a, b) = if swapped {
                (&lean, &flat)
            } else {
                (&flat, &lean)
            };
            let got = counts(&ask(a, &e, b, &e));
            let ok = if together {
                got[0] + got[1] == 0 && got[2] > 0
            } else {
                got == [1, 0, 0]
            };
            assert!(ok, "{degrees}, {swapped}: {got:?}");
        }
    }
}

/// The same squares one above the other's window: the crossing line lies outside both windows, a
/// window's width off, and nothing is shared.
#[test]
fn sheets_that_pass_at_an_angle_in_a_small_window_are_no_coincident_piece() {
    let mut wrong = Vec::new();
    for degrees in [1.0_f64, 10.0, 45.0, 88.0, 90.0] {
        let h = 1e-6;
        let e = window(0.5 - h, 0.5 - h, 0.5 + h, 0.5 + h);
        let up = 4.0 * h * fmath::sin(degrees.to_radians());
        let (flat, lean) = (turned(0.0, 0.0), turned(degrees, up));
        for swapped in [false, true] {
            let (a, b) = if swapped {
                (&lean, &flat)
            } else {
                (&flat, &lean)
            };
            let t = ask(a, &e, b, &e);
            if counts(&t) != [0, 0, 0] {
                wrong.push((degrees, swapped, counts(&t)));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// Sheets that do lie together stay coincident, and nothing else, in windows of any size (in one
/// piece or several, which is not told here): in one plane,
/// and leaning by less than the angle two directions are read as parallel within.
#[test]
fn sheets_that_lie_together_in_a_small_window_are_coincident() {
    for degrees in [0.0, 0.1] {
        for h in [1e-6, 1e-3] {
            let e = window(0.5 - h, 0.5 - h, 0.5 + h, 0.5 + h);
            let t = ask(&turned(0.0, 0.0), &e, &turned(degrees, 0.0), &e);
            let [branches, touches, pieces] = counts(&t);
            assert!(
                branches + touches == 0 && pieces > 0,
                "{degrees} degrees, {h}: {:?}",
                counts(&t)
            );
        }
    }
}

/// One side of a loft's ask: its first `v` knot, its corners and its window.
type Side = (f64, [[f64; 3]; 4], [f64; 4]);

/// The loft's asks, 88.6 degrees between the sheets: two cross along 1.1e-8 mm, two miss by
/// 7.4e-8 mm.
const LOFT: [(bool, [Side; 2]); 4] = [
    (
        true,
        [
            (
                34.0,
                [
                    [-43.4265, -104.8409, -1.0],
                    [-29.969899999999996, -111.8493, -1.0],
                    [-5.3967, -13.0287, 88.3],
                    [-3.7244, -13.8997, 88.3],
                ],
                [
                    0.007839046471314717,
                    34.9999974927665,
                    0.007839071365931705,
                    34.99999823706838,
                ],
            ),
            (
                35.0,
                [
                    [-29.6204, -110.5448, -1.0],
                    [-14.6392, -111.196, -1.0],
                    [-31.0583, -115.9111, 6.0],
                    [-15.3499, -116.5939, 6.0],
                ],
                [
                    0.1000038284145661,
                    35.000000000212,
                    0.10000438632910279,
                    35.00000012131595,
                ],
            ),
        ],
    ),
    (
        true,
        [
            (
                46.0,
                [
                    [104.8409, -43.4265, -1.0],
                    [111.8493, -29.969899999999996, -1.0],
                    [13.0287, -5.3967, 88.3],
                    [13.8997, -3.7244, 88.3],
                ],
                [
                    0.007839046471311216,
                    46.999997492766475,
                    0.007839071365927038,
                    46.9999982370684,
                ],
            ),
            (
                47.0,
                [
                    [110.5448, -29.6204, -1.0],
                    [111.196, -14.6392, -1.0],
                    [115.9111, -31.0583, 6.0],
                    [116.5939, -15.3499, 6.0],
                ],
                [
                    0.10000382841447868,
                    47.000000000212,
                    0.10000438632919023,
                    47.000000121315935,
                ],
            ),
        ],
    ),
    (
        false,
        [
            (
                46.0,
                [
                    [104.8528, -43.4314, -2.0],
                    [111.8836, -29.9791, -2.0],
                    [10.9843, -4.5499, 89.3],
                    [11.7403, -3.1458, 89.3],
                ],
                [
                    0.012374913476145347,
                    46.99999937747804,
                    0.01237491809409412,
                    46.99999999977822,
                ],
            ),
            (
                47.0,
                [
                    [110.5448, -29.6204, -1.0],
                    [111.196, -14.6392, -1.0],
                    [115.9111, -31.0583, 6.0],
                    [116.5939, -15.3499, 6.0],
                ],
                [
                    0.018545029674537562,
                    47.00000085168639,
                    0.018547453444131536,
                    47.999999999777906,
                ],
            ),
        ],
    ),
    (
        false,
        [
            (
                10.0,
                [
                    [43.4314, 104.8528, -2.0],
                    [29.9791, 111.8836, -2.0],
                    [4.5499, 10.9843, 89.3],
                    [3.1458, 11.7403, 89.3],
                ],
                [
                    0.012374918094093986,
                    10.999999502158847,
                    0.012374922712042746,
                    10.999999999778222,
                ],
            ),
            (
                11.0,
                [
                    [29.6204, 110.5448, -1.0],
                    [14.6392, 111.196, -1.0],
                    [31.0583, 115.9111, 6.0],
                    [15.3499, 116.5939, 6.0],
                ],
                [
                    0.01854502967453643,
                    11.000000851686387,
                    0.01854745344412918,
                    11.99999999977791,
                ],
            ),
        ],
    ),
];

/// The pairs that cross within the resolution are one touch on both sheets; those that miss are
/// nothing, or a touch at the near miss. None is a coincident piece, or a curve.
#[test]
fn a_loft_s_strips_beside_a_pleat_are_no_coincident_piece() {
    let mut wrong = Vec::new();
    for (k, (meet, sides)) in LOFT.iter().enumerate() {
        let [(a, ae), (b, be)] =
            sides.map(|(v, corners, [x, y, z, w])| (sheet(v, corners), window(x, y, z, w)));
        for swapped in [false, true] {
            let t = if swapped {
                ask(&b, &be, &a, &ae)
            } else {
                ask(&a, &ae, &b, &be)
            };
            let [branches, touches, pieces] = counts(&t);
            let (s, e) = if swapped {
                ([&b, &a], [be, ae])
            } else {
                ([&a, &b], [ae, be])
            };
            let on = t.touches.iter().all(|x| {
                (0..2).all(|k| {
                    e[k].contains_point(x.uv[k], 0.0)
                        && s[k].point(x.uv[k]).distance(x.point) <= 1e-5
                })
            });
            if branches + pieces > 0 || touches > 1 || (*meet && touches == 0) || !on {
                wrong.push((k, swapped, counts(&t), on));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}
