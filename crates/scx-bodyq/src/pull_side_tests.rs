// Written for solidcorex. Apache-2.0. Cases ported from solidcore's `query/pull_side.rs` tests.
//! Which surfaces touch and which planes are one, on the surfaces alone.
#![allow(clippy::unwrap_used)]

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use super::{
    FARTHEST, Floors, Given, Lie, PAIRS, Strips, dot, grouped, is_on_ruling, length_above, lie,
    lifts, longest, one_plane, ruling_gap, square_to, tangent,
};

const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn vec([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

fn at([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let across = if z[0].abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at(o), vec(z), across).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cylinder(o: [f64; 3], axis: [f64; 3], r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(frame(o, axis), mm(r), Sense::Forward).unwrap())
}

fn torus(o: [f64; 3], major: f64, minor: f64) -> Surface {
    Surface::Torus(Torus::new(frame(o, Z), mm(major), mm(minor), Sense::Forward).unwrap())
}

fn flat(n: [f64; 3], o: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

/// A box of half size `half` about `c`.
fn around(c: [f64; 3], half: f64) -> Extent3d {
    let h = Vec3::new(half, half, half);
    Extent3d::from_corners(at(c) - h, at(c) + h).unwrap()
}

fn plane(n: [f64; 3], o: [f64; 3]) -> (Point3, Vec3) {
    let n = vec(n);
    (at(o), n * (1.0 / n.length()))
}

/// `2^e`, for `e` within `-1022..=1023`.
fn two_to(e: i32) -> f64 {
    f64::from_bits(u64::from((1023 + e).unsigned_abs()) << 52)
}

/// A cylinder and a plane along its side, a torus and the coaxial cylinder its tube meets, and a
/// torus and a square plane its tube touches are tangent, either way round; moved by a
/// thousandth, or turned, none is.
#[test]
fn a_round_touches_a_plane_and_a_torus_what_its_tube_meets() {
    let side = cylinder([0.0; 3], Z, 3.0);
    let ring = torus([0.0, 0.0, 5.0], 2.0, 1.0);
    for (a, b, touch) in [
        (&side, flat([1.0, 0.0, 0.0], [3.0, 7.0, 0.0]), true),
        (&side, flat([1.0, 0.0, 0.0], [3.001, 7.0, 0.0]), false),
        (&side, flat([1.0, 0.0, 0.001], [3.0, 7.0, 0.0]), false),
        (&ring, cylinder([0.0; 3], Z, 3.0), true),
        (&ring, cylinder([0.0; 3], Z, 1.0), true),
        (&ring, cylinder([0.0; 3], Z, 2.0), false),
        (&ring, cylinder([0.001, 0.0, 0.0], Z, 3.0), false),
        (&ring, cylinder([0.0; 3], [0.0, 0.001, 1.0], 3.0), false),
        (&ring, flat(Z, [0.0, 0.0, 6.0]), true),
        (&ring, flat(Z, [9.0, 0.0, 4.0]), true),
        (&ring, flat(Z, [0.0, 0.0, 5.0]), false),
        (&side, flat(Z, [0.0, 0.0, 3.0]), false),
    ] {
        assert_eq!(tangent(a, &b), touch, "{a:?} {b:?}");
        assert_eq!(tangent(&b, a), touch, "{b:?} {a:?}");
    }
}

/// Two planes are one where they lie within the tolerance all over the box: near the origin and
/// far from it, and tilted by 5e-7 rad, which 5e-4 mm holds over 2 m and 5e-6 mm over 20 mm.
/// Points far from the box make them one only at a tolerance their rounding allows.
#[test]
fn planes_are_one_within_a_tolerance_all_over_the_box() {
    let small = around([0.0, 0.0, 6.0], 10.0);
    let (level, tilted) = (
        plane(Z, [0.0, 0.0, 6.0]),
        plane([5e-7, 0.0, 1.0], [0.0, 0.0, 6.0]),
    );
    let wide = around([0.0, 0.0, 6.0], 1000.0);
    let far = 1e8;
    let distant = around([0.0, 0.0, far], 10.0);
    let foot = plane(Z, [-1e9, 0.0, 6.0]);
    let other = plane(Z, [0.0, 1e9, 6.0]);
    let corner = [1.0, 1.0, 0.0];
    let slant = [1.0, 1.0, 1.0];
    for (a, b, tol, bx, one) in [
        (
            level,
            plane([0.0, 0.0, -1.0], [4.0, 2.0, 6.0]),
            1e-6,
            &small,
            true,
        ),
        (level, plane(Z, [0.0, 0.0, 5.0]), 1e-6, &small, false),
        (
            plane(Z, [0.0, 0.0, far]),
            plane(Z, [3.0, 1.0, far]),
            1e-6,
            &distant,
            true,
        ),
        (
            plane(Z, [0.0, 0.0, far]),
            plane(Z, [0.0, 0.0, far + 1.0]),
            1e-6,
            &distant,
            false,
        ),
        (level, tilted, 5.1e-4, &wide, true),
        (level, tilted, 4.9e-4, &wide, false),
        (level, tilted, 5.1e-6, &small, true),
        (level, tilted, 4.9e-6, &small, false),
        (foot, other, 1e-4, &small, true),
        (foot, other, 1e-6, &small, false),
        // about 1.08e-5 mm and 4.1e-7 mm apart
        (
            plane(corner, [0.0; 3]),
            plane(corner, [1e11, -99_999_999_999.999_98, 0.0]),
            3.46e-6,
            &around([0.0; 3], 10.0),
            false,
        ),
        (
            plane(slant, [1e10, -1.25e9, -8.75e9]),
            plane(slant, [1e10, -1_249_999_999.999_999_3, -8.75e9]),
            3.46e-7,
            &around([0.0; 3], 1.0),
            false,
        ),
    ] {
        assert_eq!(one_plane(a, b, tol, bx), one, "{a:?} {b:?} at {tol}");
        assert_eq!(one_plane(b, a, tol, bx), one, "{b:?} {a:?} at {tol}");
    }
}

/// Every plane of a group lies on its first: three 0, 0.75 and 1.5 tolerances up make two groups
/// in that order, and one with the middle one first.
#[test]
fn a_group_of_planes_is_within_the_tolerance_of_its_first() {
    let (tol, bx) = (1e-3, around([0.0; 3], 5.0));
    let up = |t: f64| Some(plane(Z, [0.0, 0.0, t * tol]));
    let groups = |p: &[_]| grouped(p, tol, &bx);
    assert_eq!(
        groups(&[up(0.0), up(0.75), up(1.5)]),
        [Some(0), Some(0), Some(2)]
    );
    assert_eq!(groups(&[up(0.75), up(0.0), up(1.5)]), [Some(0); 3]);
    assert_eq!(groups(&[None, up(0.0), None]), [None, Some(1), None]);
}

/// Strips no wider than the coincidence are contact; two of 0.8 side by side, the halves of one
/// floor 1.6 wide cut at a split, are not, one way across the pull or the other. A strip along
/// each way crosses in no wide square.
#[test]
fn strips_side_by_side_are_no_contact() {
    let long = [0.0, 50.0];
    for turned in [false, true] {
        let way = |s: [f64; 2]| if turned { [long, s] } else { [s, long] };
        let mut halves = Strips::default();
        assert!(halves.takes(way([3.0, 3.8]), 1.0));
        assert!(halves.are_narrow(1.0));
        assert!(halves.takes(way([3.8, 4.6]), 1.0));
        assert!(!halves.are_narrow(1.0));
        let mut apart = Strips::default();
        assert!(apart.takes(way([3.0, 3.8]), 1.0) && apart.takes(way([3.9, 4.6]), 1.0));
        assert!(apart.takes([[0.0, 0.5], [0.0, 0.5]], 1.0) && apart.are_narrow(1.0));
        assert!(!apart.takes([long, long], 1.0));
    }
    let mut cross = Strips::default();
    assert!(cross.takes([[0.0, 1.0], long], 1.0) && cross.takes([long, [0.0, 1.0]], 1.0));
    assert!(cross.are_narrow(1.0));
    assert!(longest(&mut []) <= 0.0);
}

/// Every turn of a ruling that comes within the range is given, the ends included, on either
/// side of zero and far from it.
#[test]
fn a_ruling_is_looked_for_at_every_turn() {
    let of = |u: f64, range: [f64; 2]| lifts(u, range, 10.0).unwrap().1.collect::<Vec<_>>();
    assert_eq!(of(3.0, [0.0, 10.0]), [3.0]);
    assert_eq!(of(0.0, [0.0, 10.0]), [0.0, 10.0]);
    assert_eq!(of(3.0, [-28.0, -4.0]), [-27.0, -17.0, -7.0]);
    assert_eq!(of(3.0, [4.0, 12.0]), [0.0; 0]);
    let far = 10.0 * two_to(30);
    for a in [far, -far] {
        assert_eq!(of(0.0, [a - 1.0, a + 21.0]), [a, a + 10.0, a + 20.0]);
    }
}

/// Turns that floats do not tell apart, of either sign, more of them than are read, and ends or
/// turns that are no number give no list, which would pass for a whole one.
#[test]
fn turns_that_cannot_be_counted_are_no_list() {
    let none = |u: f64, range: [f64; 2], turn: f64| lifts(u, range, turn).is_none();
    let far = 10.0 * two_to(54);
    for a in [far, -far] {
        assert!(none(0.0, [a, a + 64.0], 10.0), "{a}");
    }
    let most = 10.0 * PAIRS as f64;
    assert!(none(0.0, [0.0, most], 10.0) && !none(0.0, [0.0, most - 30.0], 10.0));
    for bad in [f64::INFINITY, f64::NAN] {
        assert!(none(0.0, [0.0, bad], 10.0) && none(0.0, [-bad, 0.0], 10.0));
        assert!(none(bad, [0.0, 10.0], 10.0) && none(0.0, [0.0, 10.0], bad));
    }
    assert!(none(0.0, [0.0, 10.0], 0.0));
}

/// A place counts as on the ruling only where the whole of the way there, with the error of the
/// turn, is within the coincidence.
#[test]
fn a_place_is_on_a_ruling_to_the_error_of_its_turn() {
    let near = 1e-5;
    assert!(is_on_ruling(3.0, 3.0, 1e-14, near));
    assert!(is_on_ruling(3.0, 3.0 + 0.9 * near, 1e-14, near));
    assert!(!is_on_ruling(3.0, 3.0 + near, 1e-14, near));
    assert!(!is_on_ruling(3.0, 3.0 + 0.5 * near, 0.5 * near, near));
    let far = 10.0 * two_to(33);
    for a in [far, -far] {
        let (slack, all) = lifts(0.0, [a - 1.0, a + 1.0], 10.0).unwrap();
        assert_eq!(all.collect::<Vec<_>>(), [a]);
        assert!(!is_on_ruling(a, a, slack, near), "{slack}");
    }
}

/// A length just over the coincidence whose difference rounds to it is over it; one equal to it
/// is not. Of strips one way or the other, of strips joined, and of the height from a floor to a
/// face.
#[test]
#[allow(clippy::float_cmp)] // the roundings are what is tested
fn a_length_that_rounds_to_the_coincidence_is_over_it() {
    let near = 1e-5;
    let hair = -two_to(-71);
    assert_eq!(near - hair, near);
    assert!(length_above(hair, near) > near && length_above(0.0, near) == near);
    let long = [0.0, 50.0];
    for turned in [false, true] {
        let way = |s: [f64; 2]| if turned { [long, s] } else { [s, long] };
        assert!(!Strips::default().takes(way([hair, near]), near));
        assert!(Strips::default().takes(way([0.0, near]), near));
    }
    assert!(longest(&mut [[hair, 0.0], [0.0, near]]) > near);
    assert!(longest(&mut [[0.0, 0.5 * near], [0.5 * near, near]]) <= near);

    let floors = Floors {
        axes: [Vec3::X, Vec3::Y, Vec3::Z],
        drift: [0.0; 2],
        base: Ivl::from(0.0),
        all: Vec::new(),
    };
    let pull = Given {
        origin: Point3::ORIGIN,
        p: Vec3::Z,
        on_plane: 0.0,
    };
    let wide = Ivl::new(0.0, 1.0);
    let meets = |floor: f64, face: f64| {
        let at = |z: f64| [wide, wide, Ivl::from(z)];
        floors.meet(&at(face), &at(floor), &pull, near).is_some()
    };
    let floor = 2.0 - near;
    assert!(length_above(floor, 2.0) > near && meets(floor, 2.0));
    assert!(!meets(floor.next_up(), 2.0));
    let half = two_to(-17);
    let even = |floor: f64| {
        let at = |z: f64| [wide, wide, Ivl::from(z)];
        floors.meet(&at(2.0), &at(floor), &pull, half).is_some()
    };
    assert!(!even(2.0 - half) && even((2.0 - half).next_down()));
}

/// The directions across a pull are square to it to rounding, from a wall's normal a little off
/// square.
#[test]
fn the_directions_across_are_square_to_the_pull() {
    let p = Vec3::new(5e-7, 5e-7, 1.0);
    let p = p * (1.0 / p.length());
    for v in [Vec3::X, Vec3::Y, Vec3::new(1.0, 1.0, 1.0)] {
        let x = square_to(v, p);
        assert!(dot(x, p).mag() < 1e-15 && (x.length() - 1.0).abs() < 1e-15);
    }
}

/// The straight way from a place on a cylinder of radius 4 to the ruling against the pull holds
/// the chord of the angle between them, wherever on its quarter the frame puts the ruling and
/// at a turn far off; and no place within a chord is farther in `u` than the turns are looked
/// for. 9.8e-6 past a quarter's end is 8.8231e-6 mm, though 1.06 mm for one of `u` is over 1e-5.
#[test]
fn a_ruling_s_gap_is_the_straight_way_in_every_frame() {
    let r = 4.0;
    let c = Cylinder::new(frame([0.0; 3], Z), mm(r), Sense::Forward).unwrap();
    let turn = c.arcs().length();
    let toward = |u: f64| {
        let q = c.point(Point2::new(u, 0.0));
        Vec3::new(-q.x / r, -q.y / r, 0.0)
    };
    for lift in [0.0, 0.03, 0.125, 0.2, 0.25, 0.7].map(|part| part * turn) {
        let p = toward(lift);
        for off in [1e-6, 9.8e-6, 1e-2, 1.0, 0.49 * turn] {
            for u in [lift + off, lift - off] {
                let gap = ruling_gap(&c, p, u, 0.0);
                let angle = c.arcs().angle(u) - c.arcs().angle(lift);
                let chord = 2.0 * r * fmath::sin(0.5 * angle).abs();
                assert!(
                    gap.lo - 1e-14 <= chord && chord <= gap.hi + 1e-14,
                    "{lift} {off}"
                );
                assert!(gap.hi - gap.lo < 1e-13, "{lift} {off}: {gap:?}");
                assert!(off <= FARTHEST * gap.lo, "{lift} {off}: {gap:?}");
            }
        }
    }
    let near = 1e-5;
    let end = ruling_gap(&c, toward(0.0), 9.8e-6, 0.0);
    assert!((end.mid() - 8.823_104e-6).abs() < 1e-12, "{end:?}");
    assert!(!is_on_ruling(9.8e-6, 0.0, 0.0, near) && end.hi <= near);
    let (far, slack) = (turn * two_to(20), 1e-6);
    let there = ruling_gap(&c, toward(0.0), far + 9.8e-6, slack);
    assert!(
        there.lo < end.lo - slack && end.hi + slack < there.hi,
        "{there:?}"
    );
}

/// How each kind of surface lies against the pull `z` from the plane `z = 0`: with its normal or
/// axis along the pull, across it in the plane and off it, and at a slant (the pin's
/// `rounds_lie_along_the_pull_cut_through_their_axis_or_across`, and a cone and a torus). Along
/// and across end at 1e-6 of it, and in the plane at `on_plane`.
#[test]
fn a_surface_lies_along_across_or_cut_through_its_axis() {
    type Make<'a> = &'a dyn Fn([f64; 3], [f64; 3]) -> Surface;
    let pull = Given {
        origin: at([7.0, -3.0, 0.0]),
        p: Vec3::Z,
        on_plane: 1e-3,
    };
    let cone = |o, z| {
        let c = Cone::new(frame(o, z), mm(3.0), 0.2, Sense::Forward);
        Surface::Cone(c.unwrap())
    };
    let ring = |o, z| {
        let t = Torus::new(frame(o, z), mm(5.0), mm(1.0), Sense::Forward);
        Surface::Torus(t.unwrap())
    };
    let ball = |o, z| Surface::Sphere(Sphere::new(frame(o, z), mm(2.0), Sense::Forward).unwrap());
    let (level, high, x) = ([4.0, 1.0, 0.0], [4.0, 1.0, 5.0], [1.0, 0.0, 0.0]);
    let slant = [0.6, 0.0, 0.8];
    let of = |s: &Surface| lie(s, &pull);
    let round = |o, z| cylinder(o, z, 3.0);
    let plane = |o, z| flat(z, o);
    // along the pull, across it in the plane, across it off the plane, at a slant
    let kinds: [(Make<'_>, [Lie; 4]); 5] = [
        (&plane, [Lie::Across, Lie::Along, Lie::Along, Lie::Other]),
        (
            &round,
            [
                Lie::Along,
                Lie::CutThroughAxis,
                Lie::RoundAcross,
                Lie::Other,
            ],
        ),
        (
            &cone,
            [Lie::Along, Lie::CutThroughAxis, Lie::Other, Lie::Other],
        ),
        (
            &ring,
            [Lie::Other, Lie::CutThroughAxis, Lie::Other, Lie::Other],
        ),
        (
            &ball,
            [
                Lie::CutThroughAxis,
                Lie::CutThroughAxis,
                Lie::Other,
                Lie::CutThroughAxis,
            ],
        ),
    ];
    for (k, (make, [up, cut, off, tilted])) in kinds.into_iter().enumerate() {
        assert_eq!(of(&make(level, Z)), up, "{k}");
        assert_eq!(of(&make(level, [0.0, 0.0, -1.0])), up, "{k}");
        assert_eq!(of(&make(level, x)), cut, "{k}");
        assert_eq!(of(&make(high, x)), off, "{k}");
        assert_eq!(of(&make(level, slant)), tilted, "{k}");
        // a little off the pull and off square to it, just within 1e-6 and just past
        for (t, within) in [(0.999e-6, true), (1.001e-6, false)] {
            for t in [t, -t] {
                let pick = |near| if within { near } else { tilted };
                assert_eq!(of(&make(level, [t, 0.0, 1.0])), pick(up), "{k} {t}");
                assert_eq!(of(&make(level, [1.0, 0.0, t])), pick(cut), "{k} {t}");
            }
        }
        for (z, there) in [(0.999e-3, cut), (1.001e-3, off)] {
            assert_eq!(of(&make([4.0, 1.0, z], x)), there, "{k} {z}");
            assert_eq!(of(&make([4.0, 1.0, -z], x)), there, "{k} {z}");
        }
    }
    let net = flat(Z, level);
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let net = net.to_nurbs(&over).unwrap();
    assert_eq!(of(&Surface::Nurbs(net.into())), Lie::Other);
}

/// A cone with its axis square to the pull within 1e-6 is placed by its apex, whichever circle
/// it is stored at, whichever way its frame looks along the axis and whichever its sense (the
/// taper's sign turns with each) and on either side of its apex. With a slope of 0.001 and the axis 5e-7 off square, the
/// circles of radius 3 and 6 are 0.0015 and 0.003 higher or lower than the apex, so at an
/// `on_plane` of 0.001 the apex is in the plane with the frame's origin off it, and the other
/// way round.
#[test]
fn a_cone_lies_by_its_apex_whichever_circle_it_is_stored_at() {
    let half = fmath::atan(0.001);
    let within = 1e-3;
    let from = at([7.0, -3.0, 2.0]);
    // the pull and a direction square to it
    let pulls = [
        (Vec3::Z, Vec3::X),
        (vec([1.0, 2.0, 2.0]) * (1.0 / 3.0), vec([0.0, 0.6, -0.6])),
    ];
    let (mut apex_only, mut origin_only) = (0, 0);
    for (p, side) in pulls {
        let pull = Given {
            origin: from,
            p,
            on_plane: within,
        };
        let side = side * (1.0 / side.length());
        for off in [5e-7, -5e-7, 0.0] {
            let axis = side + p * off;
            for height in [0.0, 0.999e-3, 1.001e-3, 1.5e-3, 3e-3] {
                for height in [height, -height] {
                    let apex = from + side * 40.0 + p * height;
                    let in_plane = height.abs() <= within;
                    let want = if in_plane {
                        Lie::CutThroughAxis
                    } else {
                        Lie::Other
                    };
                    for r in [0.0, 3.0, 6.0] {
                        // the nappe along the axis and the one against it, each read both ways
                        for (nappe, turn) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                            let o = apex + axis * (nappe * r / 0.001);
                            let z = axis * turn;
                            let f = Frame::new(o, z, p).unwrap();
                            for sense in [Sense::Forward, Sense::Reversed] {
                                let taper = half * nappe * turn * sense.sign();
                                let c = Cone::new(f, mm(r), taper, sense).unwrap();
                                assert!((c.pole().point - apex).length() < 1e-9);
                                let case = (off, height, r, nappe, turn, sense);
                                assert_eq!(lie(&Surface::Cone(c), &pull), want, "{case:?}");
                            }
                            let origin_in = pull.height(o).abs() <= within;
                            apex_only += usize::from(in_plane && !origin_in);
                            origin_only += usize::from(!in_plane && origin_in);
                        }
                    }
                }
            }
        }
    }
    assert!(
        apex_only > 0 && origin_only > 0,
        "{apex_only} {origin_only}"
    );
}

/// A cone's apex exactly `on_plane` from the plane is in it and the next double past it is not,
/// where the origin's height and the way to the apex cancel; and the smallest tapers and the
/// widest, whose products with a length leave the doubles or drown it, are told the same way.
#[test]
fn a_cone_s_apex_at_the_bound_is_in_the_plane_and_a_bit_past_it_is_not() {
    let bound = two_to(-10);
    let pull = Given {
        origin: at([0.0; 3]),
        p: Vec3::Z,
        on_plane: bound,
    };
    let of = |f: Frame, r: f64, half: f64| {
        let c = Cone::new(f, mm(r), half, Sense::Forward).unwrap();
        lie(&Surface::Cone(c), &pull) == Lie::CutThroughAxis
    };
    // the axis 2^-21 off square, and the apex 1024 along it from the origin, exactly
    let lean = two_to(-21);
    let axis = [(1.0 - lean * lean).sqrt(), 0.0, lean];
    assert_eq!(frame([0.0; 3], axis).z().as_vec().z, lean);
    for half in [0.2, 0.001, 1e-9, 1.5, 0.7] {
        for half in [half, -half] {
            let k = fmath::tan(half);
            let r = k.abs() * 1024.0;
            // the apex is at the height z - 1024 lean where the cone opens along the axis
            let way = 1024.0 * lean * k.signum();
            for (edge, out) in [(bound, 1.0), (-bound, -1.0)] {
                let z = edge + way;
                assert_eq!(z - way, edge);
                let (up, down) = (z.next_up(), z.next_down());
                let (past, before) = if out > 0.0 { (up, down) } else { (down, up) };
                let is_in = |z| of(frame([4.0, 1.0, z], axis), r, half);
                assert!(is_in(z) && is_in(before), "{half} {edge}");
                assert!(!is_in(past), "{half} {edge}");
            }
        }
    }
    let widest = core::f64::consts::FRAC_PI_2.next_down();
    for half in [5e-324, 1e-300, 1e-12, widest] {
        for half in [half, -half] {
            for (z, want) in [(0.0, true), (bound, true), (bound.next_up(), false)] {
                let level = frame([4.0, 1.0, z], [1.0, 0.0, 0.0]);
                assert_eq!(of(level, 3.0, half), want, "{half} {z}");
            }
            // a lean carries the far apex off the plane, and the near one nowhere
            let near = half.abs() == widest;
            assert_eq!(of(frame([4.0, 1.0, 0.0], axis), 3.0, half), near, "{half}");
        }
    }
}

/// A mirrored cone's axis runs against its frame's z, so its apex is on the other side of the
/// frame's origin from the forward one's. With the frame's z 2^-21 off square and the apex 1024
/// along the axis from the origin, an origin 2^-11 above the plane has the forward apex in the
/// plane and the reversed one 2^-10 above it; 2^-11 below, the other way round. Reversing the
/// sense and the taper together on one frame is the same cone.
#[test]
fn a_mirrored_cone_lies_by_the_apex_on_its_own_axis() {
    let pull = Given {
        origin: at([0.0; 3]),
        p: Vec3::Z,
        on_plane: two_to(-12),
    };
    let lean = two_to(-21);
    let axis = [(1.0 - lean * lean).sqrt(), 0.0, lean];
    let half = 0.2;
    let r = 1024.0 * fmath::tan(half);
    for (z, forward, reversed) in [
        (two_to(-11), Lie::CutThroughAxis, Lie::Other),
        (-two_to(-11), Lie::Other, Lie::CutThroughAxis),
    ] {
        let of = |half, sense| {
            let c = Cone::new(frame([0.0, 0.0, z], axis), mm(r), half, sense).unwrap();
            lie(&Surface::Cone(c), &pull)
        };
        assert_eq!(of(half, Sense::Forward), forward, "{z}");
        assert_eq!(of(half, Sense::Reversed), reversed, "{z}");
        assert_eq!(of(-half, Sense::Reversed), forward, "{z}");
        assert_eq!(of(-half, Sense::Forward), reversed, "{z}");
    }
}
