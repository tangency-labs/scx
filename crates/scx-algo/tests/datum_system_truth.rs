// Written for solidcorex. Apache-2.0.
//! Truth tests for the datum system. The counts are the ranks of the equations for a small motion
//! that keeps the references in place, worked out in whole numbers with no rounding and no
//! tolerance, over every list of one to three references from a catalogue of planes, axes and
//! points in the positions that matter: parallel, square, slanted, coincident, crossing, missing
//! each other, on and off. Then the relations that need no reference: other points and signs for
//! the same planes and axes, one rigid motion of them all, and numbers of any size.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use scx_algo::geom::datum::{DatumError, Line, Tolerances, extent, plane_from_normal, plane_new};
use scx_algo::geom::datum_system::{
    DatumReference, DatumSystem, DatumSystemError, Motion, Motions, PLACE_COS, datum_system,
};
use scx_base::hash::Rng;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::{Affine, Point3};
use scx_num::vector3d::{Axis, Vec3};
use scx_num::{Length, Resolution};

/// A plane or an axis by a point and a direction, or a point: whole numbers.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Whole {
    Plane([i128; 3], [i128; 3]),
    Axis([i128; 3], [i128; 3]),
    Point([i128; 3]),
}
use Whole::{Axis as A, Plane as P, Point as Q};

const CATALOGUE: [Whole; 32] = [
    // planes: parallel and facing, square, slanted
    P([0, 0, 0], [0, 0, 1]),
    P([4, 4, 5], [0, 0, -1]),
    P([0, 0, 0], [1, 0, 0]),
    P([10, 0, 3], [1, 0, 0]),
    P([0, 20, 0], [0, 1, 0]),
    P([0, 0, 0], [0, 1, 1]),
    P([1, 2, 3], [1, -2, 2]),
    P([0, 5, 0], [3, 0, 4]),
    P([0, 0, 0], [1, 1, 0]),
    // axes: along z through several places, along x and y, slanted, some crossing
    A([0, 0, 0], [0, 0, 1]),
    A([10, 20, 0], [0, 0, 1]),
    A([10, 20, 8], [0, 0, -1]),
    A([60, 20, 7], [0, 0, -1]),
    A([0, 0, 0], [1, 0, 0]),
    A([0, 0, 5], [1, 0, 0]),
    A([0, 20, 5], [1, 0, 0]),
    A([10, 0, 0], [0, 1, 0]),
    A([0, 0, 0], [0, 1, 1]),
    A([0, 0, 0], [0, 1, -1]),
    A([10, 20, 0], [0, 1, 5]),
    A([60, 20, 0], [1, 0, 7]),
    A([1, 2, 3], [1, -2, 2]),
    A([3, 1, 0], [1, -2, 2]),
    A([10, 20, 0], [3, 0, 4]),
    // points: on several of them, on one line, off
    Q([0, 0, 0]),
    Q([0, 0, 9]),
    Q([10, 20, 0]),
    Q([10, 20, 30]),
    Q([60, 20, 0]),
    Q([1, 2, 3]),
    Q([2, 0, 5]),
    Q([3, 4, 0]),
];

fn cross(a: [i128; 3], b: [i128; 3]) -> [i128; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The rows of `d × ·`: `rows[i] · w = (d × w)[i]`.
fn cross_rows(d: [i128; 3]) -> [[i128; 3]; 3] {
    [[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]]
}

/// The equations a small motion `(v, w)` meets when it keeps the reference in place, a point `r`
/// moving by `v + w × r`: rows of six coefficients, of v and then of w.
fn equations(reference: Whole) -> Vec<[i128; 6]> {
    let mut rows = Vec::new();
    let mut row = |v: [i128; 3], w: [i128; 3]| rows.push([v[0], v[1], v[2], w[0], w[1], w[2]]);
    match reference {
        // its point does not leave it, n · (v + w × q) = 0, and its normal does not turn
        P(q, n) => {
            row(n, cross(q, n));
            for a in cross_rows(n) {
                row([0; 3], a);
            }
        }
        // its point moves along it only, d × (v + w × q) = 0, and its direction does not turn:
        // each row a of `d ×` gives a · v + (q × a) · w = 0
        A(q, d) => {
            for a in cross_rows(d) {
                row(a, cross(q, a));
                row([0; 3], a);
            }
        }
        // it does not move, v + w × q = 0
        Q(q) => {
            for a in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
                row(a, cross(q, a));
            }
        }
    }
    rows
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

/// The rank, by elimination in whole numbers: each row is divided by its common factor.
fn rank(mut rows: Vec<[i128; 6]>) -> usize {
    let mut rank = 0;
    for column in 0..6 {
        let Some(pivot) = (rank..rows.len()).find(|&i| rows[i][column] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        let top = rows[rank];
        for row in &mut rows[rank + 1..] {
            let (a, b) = (top[column], row[column]);
            for (r, t) in row.iter_mut().zip(top) {
                *r = *r * a - t * b;
            }
            let common = row.iter().fold(0, |g, &x| gcd(g, x)).max(1);
            row.iter_mut().for_each(|x| *x /= common);
        }
        rank += 1;
    }
    rank
}

fn float(a: [i128; 3]) -> Vec3 {
    Vec3::new(a[0] as f64, a[1] as f64, a[2] as f64)
}

fn reference(of: Whole) -> DatumReference {
    match of {
        P(q, n) => DatumReference::Plane(plane_from_normal(float(q).to_point(), float(n)).unwrap()),
        A(q, d) => DatumReference::Axis(Line::new(float(q).to_point(), float(d)).unwrap()),
        Q(q) => DatumReference::Point(float(q).to_point()),
    }
}

/// Every list of one to three references of the catalogue.
fn lists() -> impl Iterator<Item = Vec<Whole>> {
    let one = CATALOGUE.iter().map(|&a| vec![a]);
    let two = CATALOGUE
        .iter()
        .flat_map(|&a| CATALOGUE.iter().map(move |&b| vec![a, b]));
    let three = CATALOGUE.iter().flat_map(|&a| {
        CATALOGUE
            .iter()
            .flat_map(move |&b| CATALOGUE.iter().map(move |&c| vec![a, b, c]))
    });
    one.chain(two).chain(three)
}

fn tol() -> Tolerances {
    Tolerances::of_model(Resolution::DEFAULT, Length::from_mm(50.0))
}

/// The lists that have a system, with it.
fn systems() -> impl Iterator<Item = (Vec<DatumReference>, DatumSystem)> {
    lists().filter_map(|list| {
        let list: Vec<DatumReference> = list.into_iter().map(reference).collect();
        datum_system(&list, &tol()).ok().map(|s| (list, s))
    })
}

fn index(axis: Axis) -> usize {
    Axis::ALL.iter().position(|a| *a == axis).unwrap()
}

/// A motion of `system` at unit speed: the velocity of the world's origin, and the turn.
fn twist(system: &DatumSystem, motion: Motion) -> (Vec3, Vec3) {
    let f = &system.frame;
    let axes = [*f.x(), *f.y(), *f.z()];
    match motion {
        Motion::Shift(a) => (axes[index(a)], Vec3::ZERO),
        Motion::Turn(a) => {
            let w = axes[index(a)];
            (-w.cross(f.origin().to_vec()), w)
        }
    }
}

/// How far a motion is from keeping a reference: the largest residual of its equations, each
/// divided by the largest coefficient they have.
fn moves(of: Whole, (v, w): (Vec3, Vec3)) -> f64 {
    let (v, w) = (v.to_array(), w.to_array());
    let motion = [v[0], v[1], v[2], w[0], w[1], w[2]];
    let rows = equations(of);
    let size = rows.iter().flatten().map(|x| x.abs()).max().unwrap() as f64;
    rows.iter()
        .map(|row| {
            let sum: f64 = row.iter().zip(motion).map(|(&a, m)| a as f64 * m).sum();
            sum.abs() / size
        })
        .fold(0.0, f64::max)
}

/// Each count is the rank a reference adds, a list is refused exactly where a reference adds
/// none, by that reference, and the motions named are the ones meant: what is left keeps every
/// reference in place, and what a reference takes keeps the ones before it and moves it.
#[test]
fn the_counts_are_the_ranks_of_the_equations() {
    let (mut built, mut refused) = (0, 0);
    let mut left: Vec<Motions> = Vec::new();
    for list in lists() {
        let mut rows = Vec::new();
        let mut ranks = vec![0];
        for &r in &list {
            rows.extend(equations(r));
            ranks.push(rank(rows.clone()));
        }
        let adds: Vec<usize> = ranks.windows(2).map(|w| w[1] - w[0]).collect();
        let references: Vec<DatumReference> = list.iter().map(|&r| reference(r)).collect();
        let got = datum_system(&references, &tol());
        if let Some(reference) = adds.iter().position(|&n| n == 0) {
            refused += 1;
            assert_eq!(
                got,
                Err(DatumSystemError::TakesNothing { reference }),
                "{list:?}"
            );
            continue;
        }
        built += 1;
        let system = got.unwrap_or_else(|e| panic!("{list:?}: {e}"));
        let counts: Vec<usize> = system.taken.iter().map(|m| m.count()).collect();
        assert_eq!(counts, adds, "{list:?}");
        assert_eq!(system.left.count(), 6 - ranks[list.len()], "{list:?}");
        for motion in system.left.iter() {
            for &r in &list {
                let off = moves(r, twist(&system, motion));
                assert!(off <= 1e-13, "{list:?}: {motion:?} moves {r:?} by {off:e}");
            }
        }
        for (i, taken) in system.taken.iter().enumerate() {
            for motion in taken.iter() {
                let twist = twist(&system, motion);
                for &r in &list[..i] {
                    let off = moves(r, twist);
                    assert!(off <= 1e-13, "{list:?}: {motion:?} moves {r:?} by {off:e}");
                }
                let off = moves(list[i], twist);
                assert!(off >= 1e-3, "{list:?}: {motion:?} keeps {:?}", list[i]);
            }
        }
        if !left.contains(&system.left) {
            left.push(system.left);
        }
    }
    let n = CATALOGUE.len();
    assert_eq!(built + refused, n + n * n + n * n * n);
    assert!(built > 10_000 && refused > 5_000, "{built} {refused}");
    // each row of the module's table of what may be left
    use Motion::{Shift, Turn};
    let (x, y, z) = (Axis::X, Axis::Y, Axis::Z);
    let rows: [&[Motion]; 8] = [
        &[Shift(x), Shift(y), Turn(z)],
        &[Shift(z), Turn(z)],
        &[Turn(x), Turn(y), Turn(z)],
        &[Turn(z)],
        &[Shift(z)],
        &[Shift(x)],
        &[Shift(y)],
        &[],
    ];
    assert_eq!(left.len(), rows.len(), "{left:?}");
    assert!(
        rows.iter().all(|r| left.contains(&Motions::of(r))),
        "{left:?}"
    );
}

/// The frame stands on the first reference: its origin in the plane, on the axis or at the
/// point, and z the normal or direction as given.
#[test]
fn the_frame_stands_on_the_first_reference() {
    for (list, system) in systems() {
        let f = system.frame;
        let (off, z) = match list[0] {
            DatumReference::Plane(p) => ((f.origin() - p.origin()).dot(*p.z()), Some(p.z())),
            DatumReference::Axis(l) => {
                let off = (f.origin() - l.origin).cross(*l.direction).length();
                (off, Some(l.direction))
            }
            DatumReference::Point(p) => (f.origin().distance(p), None),
        };
        assert!(off.abs() <= 1e-12, "{list:?}: {off:e}");
        if let Some(z) = z {
            assert!((*f.z() - *z).length() <= 1e-15, "{list:?}");
        }
        let square = [f.x().dot(*f.y()), f.y().dot(*f.z()), f.z().dot(*f.x())];
        assert!(square.iter().all(|c| c.abs() <= 1e-15), "{list:?}");
    }
}

/// Whether two frames have the same origin and axes within `eps`, the axes `lines` names
/// compared as lines, either way round.
fn same_lines(a: &DatumSystem, b: &DatumSystem, eps: f64, lines: impl Fn(Axis) -> bool) -> bool {
    let axes = |s: &DatumSystem| [*s.frame.x(), *s.frame.y(), *s.frame.z()];
    a.frame.origin().distance(b.frame.origin()) <= eps
        && Axis::ALL
            .into_iter()
            .zip(axes(a).into_iter().zip(axes(b)))
            .filter(|(axis, _)| lines(*axis))
            .all(|(_, (u, v))| u.cross(v).length() <= eps)
}

/// Turning normals and directions round changes no count and no free motion: the same names,
/// about and along the same lines.
#[test]
fn turned_round_references_leave_the_same_motions() {
    for (list, system) in systems() {
        for turned in 1..1 << list.len() {
            let other: Vec<DatumReference> = list
                .iter()
                .enumerate()
                .map(|(i, r)| match *r {
                    DatumReference::Plane(f) if turned >> i & 1 == 1 => {
                        DatumReference::Plane(f.half_turn_about_x())
                    }
                    DatumReference::Axis(l) if turned >> i & 1 == 1 => DatumReference::Axis(Line {
                        direction: -l.direction,
                        ..l
                    }),
                    r => r,
                })
                .collect();
            let got = datum_system(&other, &tol()).unwrap();
            assert_eq!(got.taken, system.taken, "{list:?}");
            assert_eq!(got.left, system.left, "{list:?}");
            let free = |axis| {
                let left = system.left;
                left.is_empty()
                    || left.contains(Motion::Shift(axis))
                    || left.contains(Motion::Turn(axis))
            };
            assert!(same_lines(&got, &system, 1e-12, free), "{list:?}");
        }
    }
}

/// Where nothing is left free the frame is the references' alone: other points and other x axes
/// for the same planes and axes give the same frame. So they do where each direction leans by a
/// little that the tolerance does not see.
#[test]
fn a_fixed_frame_does_not_depend_on_the_points_given() {
    let mut rng = Rng::new(0xda7a);
    let mut fixed = 0;
    let exact = systems().filter(|(_, s)| s.left.is_empty());
    let exact: Vec<_> = exact.collect();
    // two directions differ by at most 3.5e-8, and 1e-5 over 230, past any extent here, is 4.3e-8
    let leaning: Vec<_> = exact
        .iter()
        .map(|(list, _)| {
            let mut lean = |v: Vec3| {
                let [a, b, c] = [0; 3].map(|_| 1e-8 * rng.next_signed_unit());
                v + Vec3::new(a, b, c)
            };
            let list: Vec<DatumReference> = list
                .iter()
                .map(|r| match *r {
                    DatumReference::Plane(f) => {
                        DatumReference::Plane(plane_new(f.origin(), lean(*f.z()), *f.x()).unwrap())
                    }
                    DatumReference::Axis(l) => {
                        DatumReference::Axis(Line::new(l.origin, lean(*l.direction)).unwrap())
                    }
                    point => point,
                })
                .collect();
            let system = datum_system(&list, &tol()).unwrap();
            (list, system)
        })
        .collect();
    for ((_, a), (list, b)) in exact.iter().zip(&leaning) {
        assert_eq!(a.taken, b.taken, "{list:?}");
    }
    for (list, system) in exact.into_iter().chain(leaning) {
        fixed += 1;
        let other: Vec<DatumReference> = list
            .iter()
            .map(|r| {
                let [s, t, a, b] = [0; 4].map(|_| 40.0 * rng.next_signed_unit());
                match *r {
                    DatumReference::Plane(f) => {
                        let origin = f.to_world(Point3::new(s, t, 0.0));
                        let x = f.dir_to_world(Vec3::new(a, b, 0.0));
                        DatumReference::Plane(plane_new(origin, *f.z(), x).unwrap())
                    }
                    DatumReference::Axis(l) => DatumReference::Axis(Line {
                        origin: l.origin + *l.direction * s,
                        ..l
                    }),
                    point => point,
                }
            })
            .collect();
        let got = datum_system(&other, &tol()).unwrap();
        assert_eq!(got.taken, system.taken, "{list:?}");
        let near = |u: Vec3, v: Vec3| (u - v).length() <= 1e-12;
        assert!(
            near(*got.frame.x(), *system.frame.x())
                && near(*got.frame.z(), *system.frame.z())
                && got.frame.origin().distance(system.frame.origin()) <= 1e-11,
            "{list:?}: {got:?} is not {system:?}"
        );
    }
    assert!(fixed > 20_000, "{fixed}");
}

/// Moving every reference by one rigid motion changes no count and moves the frame by it. Only a
/// turn left free with no plane in the list to read it from leaves the frame's x, and a lone
/// point's z, to a pick; the free axis and the origin move with the rest.
#[test]
fn a_rigid_motion_moves_the_frame_with_it() {
    let mut rng = Rng::new(0x0525);
    let mut whole = 0;
    for (list, system) in systems() {
        let mut coordinate = |size: f64| size * rng.next_signed_unit();
        let about = Vec3::new(coordinate(1.0), coordinate(1.0), 1.0);
        let turn = Affine::rotation(Point3::ORIGIN, about, coordinate(3.1)).unwrap();
        let shift = Vec3::new(coordinate(90.0), coordinate(90.0), coordinate(90.0));
        let at = |p: Point3| turn.apply(p) + shift;
        let along = |v: Vec3| turn.apply_vec(v);
        let moved: Vec<DatumReference> = list
            .iter()
            .map(|r| match *r {
                DatumReference::Plane(f) => {
                    let plane = plane_new(at(f.origin()), along(*f.z()), along(*f.x()));
                    DatumReference::Plane(plane.unwrap())
                }
                DatumReference::Axis(l) => {
                    DatumReference::Axis(Line::new(at(l.origin), along(*l.direction)).unwrap())
                }
                DatumReference::Point(p) => DatumReference::Point(at(p)),
            })
            .collect();
        let got = datum_system(&moved, &tol()).unwrap();
        assert_eq!(got.taken, system.taken, "{list:?}");
        assert_eq!(got.left, system.left, "{list:?}");
        let near = |u: Vec3, v: Vec3| (u - along(v)).length() <= 1e-12;
        let off = got.frame.origin().distance(at(system.frame.origin()));
        assert!(off <= 1e-10, "{list:?}: {off:e}");
        let has_plane = list.iter().any(|r| matches!(r, DatumReference::Plane(_)));
        let turns = system.left.contains(Motion::Turn(Axis::Z));
        if !system.left.contains(Motion::Turn(Axis::X)) {
            assert!(near(*got.frame.z(), *system.frame.z()), "{list:?}");
        }
        if has_plane || !turns {
            whole += 1;
            assert!(near(*got.frame.x(), *system.frame.x()), "{list:?}");
        }
    }
    assert!(whole > 10_000, "{whole}");
}

/// Far from the world's origin nothing changes but the rounding of the coordinates themselves:
/// the same counts, the same axes to the bit, and the origin moved by the shift within one step
/// between two numbers at that distance.
#[test]
fn a_part_far_away_has_the_same_system() {
    // whole numbers, so every given point is exact there; the steps are 2^-12, 2^-13 and 2^-11
    let shift = Vec3::new(1_099_511_627_776.0, -824_633_720_832.0, 2_199_023_255_552.0);
    let steps = [-12, -13, -11].map(|power| fmath::powi(2.0, power));
    for (list, system) in systems() {
        let far: Vec<DatumReference> = list
            .iter()
            .map(|r| match *r {
                DatumReference::Plane(f) => DatumReference::Plane(
                    Frame::from_axes(f.origin() + shift, *f.x(), *f.z()).unwrap(),
                ),
                DatumReference::Axis(l) => DatumReference::Axis(Line {
                    origin: l.origin + shift,
                    ..l
                }),
                DatumReference::Point(p) => DatumReference::Point(p + shift),
            })
            .collect();
        let got = datum_system(&far, &tol()).unwrap();
        assert_eq!((&got.taken, got.left), (&system.taken, system.left));
        let axes = |s: &DatumSystem| (*s.frame.x(), *s.frame.z());
        assert_eq!(axes(&got), axes(&system), "{list:?}");
        let off = got.frame.origin() - (system.frame.origin() + shift);
        assert!(
            off.to_array().iter().zip(steps).all(|(o, s)| o.abs() <= s),
            "{list:?}: {off:?}"
        );
    }
}

/// Coordinates of any size, near and far, give a finite frame with every motion counted once or
/// a refusal by name: never a panic, never a number that is not finite.
#[test]
fn numbers_of_any_size_give_a_system_or_a_named_refusal() {
    let mut rng = Rng::new(0xbad);
    let (mut built, mut named) = (0, 0);
    for _ in 0..8_000 {
        let mut number = || {
            let power = [-300, -160, -12, -5, 0, 2, 7, 15, 150, 300, 308];
            let power = power[(rng.next_u64() % 11) as usize];
            fmath::powi(10.0, power) * rng.next_signed_unit()
        };
        let mut triple = |zeros: bool| {
            let pick = if zeros { number() } else { 1.0 };
            let [x, y, z] = [0; 3].map(|_| number());
            if pick < 0.0 { [x, 0.0, 0.0] } else { [x, y, z] }
        };
        let list: Vec<DatumReference> = (0..3)
            .filter_map(|i| {
                let (at, d) = (Point3::from_array(triple(true)), triple(true));
                let d = Vec3::from_array(d);
                match (i + built + named) % 3 {
                    0 => plane_from_normal(at, d).ok().map(DatumReference::Plane),
                    1 => Line::new(at, d).ok().map(DatumReference::Axis),
                    _ => Some(DatumReference::Point(at)),
                }
            })
            .collect();
        match datum_system(&list, &tol()) {
            Ok(s) => {
                built += 1;
                assert!(s.frame.origin().is_finite(), "{list:?}");
                assert!((s.frame.x().length() - 1.0).abs() <= 1e-15, "{list:?}");
                let taken: usize = s.taken.iter().map(|m| m.count()).sum();
                assert_eq!(taken + s.left.count(), 6, "{list:?}");
                assert!(s.taken.iter().all(|m| !m.is_empty()), "{list:?}");
            }
            Err(e) => {
                named += 1;
                assert!(!e.name().is_empty() && !e.to_string().is_empty());
            }
        }
    }
    assert!(built > 1_000 && named > 1_000, "{built} {named}");
}

/// `list` with each reference changed by `at` (its place) and `along` (its directions).
fn changed(
    list: &[DatumReference],
    at: impl Fn(Point3) -> Point3,
    mut along: impl FnMut(Vec3) -> Vec3,
) -> Vec<DatumReference> {
    list.iter()
        .map(|r| match *r {
            DatumReference::Plane(f) => {
                let plane = plane_new(at(f.origin()), along(*f.z()), *f.x());
                DatumReference::Plane(plane.unwrap())
            }
            DatumReference::Axis(l) => {
                DatumReference::Axis(Line::new(at(l.origin), along(*l.direction)).unwrap())
            }
            DatumReference::Point(p) => DatumReference::Point(at(p)),
        })
        .collect()
}

/// A list and its tolerances in another unit give the same system in that unit, also in one so
/// small or so large that `f64` holds no square of a length.
#[test]
fn the_unit_of_length_changes_nothing() {
    for (list, system) in systems() {
        for power in [-900, 900] {
            let by = fmath::powi(2.0, power);
            let scaled = |p: Point3| (p.to_vec() * by).to_point();
            let tolerances = Tolerances {
                linear: tol().linear * by,
                reach: tol().reach * by,
            };
            let got = datum_system(&changed(&list, scaled, |v| v), &tolerances).unwrap();
            assert_eq!((&got.taken, got.left), (&system.taken, system.left));
            let near = |u: Vec3, v: Vec3| (u - v).length() <= 1e-14;
            assert!(near(*got.frame.x(), *system.frame.x()), "{list:?}");
            assert!(near(*got.frame.z(), *system.frame.z()), "{list:?}");
            let back = (got.frame.origin().to_vec() / by).to_point();
            let off = back.distance(system.frame.origin());
            assert!(off <= 1e-13, "{list:?}: {off:e}");
        }
    }
}

/// A lean of every direction by up to a tenth of what the tolerance allows changes no count and no
/// refusal, and moves the frame by no more than such a lean does.
#[test]
fn a_lean_within_the_tolerance_changes_no_count() {
    let mut rng = Rng::new(0x0532);
    let mut worst = (0.0_f64, 0.0_f64);
    for list in lists() {
        let list: Vec<DatumReference> = list.into_iter().map(reference).collect();
        let points: Vec<Point3> = list.iter().map(DatumReference::given_point).collect();
        let lean = 0.1 * tol().linear.mm() / extent(&points, &tol());
        let leaning = changed(
            &list,
            |p| p,
            |v| {
                let mut c = || lean / 2.0 * rng.next_signed_unit();
                v + Vec3::new(c(), c(), c())
            },
        );
        match (datum_system(&list, &tol()), datum_system(&leaning, &tol())) {
            (Ok(a), Ok(b)) => {
                assert_eq!((&a.taken, a.left), (&b.taken, b.left), "{list:?}");
                let (a, left) = (a.frame, a.left);
                worst.0 = worst.0.max(a.origin().distance(b.frame.origin()));
                if left.is_empty() {
                    let off = (*a.x() - *b.frame.x()).length();
                    worst.1 = worst.1.max(off.max((*a.z() - *b.frame.z()).length()));
                }
            }
            (Err(a), Err(b)) => assert_eq!(a, b, "{list:?}"),
            (a, b) => panic!("{list:?}: {a:?}, leaning {b:?}"),
        }
    }
    // The origin is where slanted references meet, which carries a lean as far as 100 mm.
    assert!(worst.0 <= 1e-4 && worst.1 <= 1e-6, "{worst:?}");
}

/// The plane z = 0 given by a point 2^40 along it, and two points 5e-5 apart, five
/// tolerances, that turn x by 45 degrees or give it. Subtracting that point from each loses what
/// is between them. So for an axis given 2^40 along itself.
#[test]
fn a_far_given_point_does_not_turn_the_frame() {
    let far = fmath::powi(2.0, 40);
    let tol = Tolerances {
        linear: Length::from_mm(1e-5),
        reach: Length::from_mm(100.0),
    };
    let point = |x, y, z| DatumReference::Point(Point3::new(x, y, z));
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for at in [0.0, far, -far] {
        let plane =
            DatumReference::Plane(plane_from_normal(Point3::new(at, 0.0, 0.0), Vec3::Z).unwrap());
        let axis = DatumReference::Axis(Line::new(Point3::new(0.0, 0.0, at), Vec3::Z).unwrap());
        let (a, b) = (point(1.0, 0.0, 0.0), point(1.00005, 0.00005, 0.0));
        let (c, zero) = (point(0.00005, 0.0, 0.0), point(0.0, 0.0, 0.0));
        let x = Vec3::new(half, half, 0.0);
        for (list, counts, origin, x) in [
            ([plane, a, b], [3, 2, 1], Vec3::X, x),
            ([plane, c, zero], [3, 2, 1], Vec3::X * 0.00005, -Vec3::X),
            ([axis, zero, a], [4, 1, 1], Vec3::ZERO, Vec3::X),
            ([axis, zero, c], [4, 1, 1], Vec3::ZERO, Vec3::X),
            ([a, plane, b], [3, 2, 1], Vec3::X, x),
            ([plane, axis, c], [3, 2, 1], Vec3::ZERO, Vec3::X),
        ] {
            let s = datum_system(&list, &tol).unwrap();
            let taken: Vec<usize> = s.taken.iter().map(|m| m.count()).collect();
            assert_eq!(taken, counts, "{list:?}");
            assert!((*s.frame.x() - x).length() <= 1e-11, "{list:?}: {s:?}");
            assert!((s.frame.origin().to_vec() - origin).length() <= 1e-15);
        }
    }
}

/// `list` with the given point of each plane, or of each axis, moved by `steps` along it, in whole
/// numbers.
fn slid(list: &[Whole], planes: bool, steps: i128) -> Vec<DatumReference> {
    let along = |q: [i128; 3], way: [i128; 3]| [0, 1, 2].map(|i| q[i] + steps * way[i]);
    let one = |of: &Whole| match *of {
        // a way in the plane, one of the world's axes where there is one
        P(q, n) if planes => {
            let way = match n {
                [0, _, _] => [1, 0, 0],
                [_, 0, _] => [0, 1, 0],
                [_, _, 0] => [0, 0, 1],
                _ => cross(n, [1, 0, 0]),
            };
            P(along(q, way), n)
        }
        A(q, d) if !planes => A(along(q, d), d),
        other => other,
    };
    list.iter().map(|of| reference(one(of))).collect()
}

/// The given points of the planes, then of the axes, moved far along them, in every list. At 2^20
/// the answer is the one of the near points. At 2^40 it is that or, where the rounding of a slanted
/// direction hides the place, a refusal that says so: never another system, and never a reference
/// that wrongly takes nothing or something. Directions along the world's axes are never refused so.
#[test]
fn a_far_given_point_gives_the_same_system_or_says_that_it_is_lost() {
    let (mut same, mut lost) = (0, 0);
    for list in lists() {
        let near = datum_system(
            &list.iter().copied().map(reference).collect::<Vec<_>>(),
            &tol(),
        );
        let is_square = list.iter().all(|of| match of {
            P(_, d) | A(_, d) => d.iter().filter(|c| **c != 0).count() == 1,
            Q(_) => true,
        });
        for (planes, power) in [(true, 20), (false, 20), (true, 40), (false, 40)] {
            let far = datum_system(&slid(&list, planes, 1 << power), &tol());
            match (&near, &far) {
                (
                    _,
                    Err(DatumSystemError::Reference {
                        cause: DatumError::PlaceLost,
                        ..
                    }),
                ) => {
                    assert!(power == 40 && !is_square, "{list:?} {planes}: {far:?}");
                    lost += 1;
                }
                (Ok(a), Ok(b)) => {
                    same += 1;
                    assert_eq!((&a.taken, a.left), (&b.taken, b.left), "{list:?}");
                    if a.left.is_empty() {
                        let off = [
                            (*a.frame.x() - *b.frame.x()).length(),
                            (*a.frame.z() - *b.frame.z()).length(),
                            a.frame.origin().distance(b.frame.origin()),
                        ];
                        // a slanted direction's rounding over the distance
                        let most = if is_square { 1e-13 } else { 1e-6 };
                        assert!(
                            off.iter().all(|o| *o <= most),
                            "{list:?} {planes} {power}: {off:?}"
                        );
                    }
                }
                (Err(a), Err(b)) => {
                    same += 1;
                    assert_eq!(a, b, "{list:?}");
                }
                _ => panic!("{list:?} {planes} {power}: {near:?}, far {far:?}"),
            }
        }
    }
    assert!(same > 100_000 && lost > 10_000, "{same} {lost}");
}

/// At exactly [`PLACE_COS`] a third axis goes by its direction, just above it by its place.
#[test]
fn a_third_axis_at_the_place_cosine_goes_by_its_direction() {
    let up = |cos: f64| {
        let sin = (1.0 - cos * cos).sqrt();
        // unit as written, so the cosine is read back to the bit
        let direction = Vec3::new(0.0, sin, cos).normalized().unwrap();
        assert_eq!(direction.z, cos);
        let third = Line {
            origin: Point3::new(10.0, 0.0, 0.0),
            direction,
        };
        let list = [
            reference(P([0, 0, 0], [0, 0, 1])),
            reference(Q([0, 0, 0])),
            DatumReference::Axis(third),
        ];
        *datum_system(&list, &tol()).unwrap().frame.x()
    };
    assert!((up(PLACE_COS) - Vec3::Y).length() <= 1e-15);
    assert!((up(PLACE_COS.next_up()) - Vec3::X).length() <= 1e-15);
}
