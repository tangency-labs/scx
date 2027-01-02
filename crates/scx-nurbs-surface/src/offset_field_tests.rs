// Written for solidcorex. Apache-2.0.
//! The pin's `nurbs/offset_field_tests.rs`, ported: a field made on a surface gives back its
//! moved net exactly, follows the surface onto another net and another box, keeps each locked
//! side to its order and no more, refuses held points, a rational surface on another net and
//! bad parts, and moves a rational net's points with their weights.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::*;

/// A wing-like panel: a bicubic sheet, 7 x 7 points, swept along y (span) with an
/// airfoil-like camber across x (chord) that thins and twists toward the tip, on non-uniform
/// knots each way (the pin's `wing`).
fn wing() -> NurbsSurface<3> {
    let (rows, cols) = (7_u32, 7_u32);
    let mut pts = Vec::new();
    for i in 0..rows {
        let chord = f64::from(i) / f64::from(rows - 1);
        for j in 0..cols {
            let span = f64::from(j) / f64::from(cols - 1);
            let scale = 1.0 - 0.45 * span;
            let camber = 0.12 * scx_num::fmath::sin(core::f64::consts::PI * chord) * scale;
            let twist = 0.08 * span * (chord - 0.3);
            pts.push([
                100.0 * chord * scale + 20.0 * span,
                300.0 * span,
                100.0 * (camber + twist),
            ]);
        }
    }
    let u = vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.45, 0.7, 1.0, 1.0, 1.0, 1.0];
    let v = vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0];
    NurbsSurface::new(
        KnotVector::new(3, u).unwrap(),
        KnotVector::new(3, v).unwrap(),
        Net::new(7, 7, pts).unwrap(),
        None,
    )
    .unwrap()
}

const ABOVE: [Approach; 2] = [Approach::Above; 2];

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> [f64; 3] {
    s.point([u, v], ABOVE).unwrap()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

fn len(a: [f64; 3]) -> f64 {
    dist(a, [0.0; 3])
}

/// The partial `S^(k, l)` at `(u, v)`, `k, l <= 2`.
fn partial(s: &NurbsSurface<3>, u: f64, v: f64, k: usize, l: usize) -> [f64; 3] {
    s.jet::<4>([u, v], ABOVE).unwrap().get(k, l).unwrap()
}

fn grid() -> impl Iterator<Item = (f64, f64)> {
    (0..=10_u32).flat_map(|a| (0..=10_u32).map(move |b| (f64::from(a) / 10.0, f64::from(b) / 10.0)))
}

/// A displacement of the free points: a bump of up to 6 mm, mostly along z (the pin's `bump`).
fn bump(s: &NurbsSurface<3>, locks: Locks) -> Vec<(Index, [f64; 3])> {
    let dims = (s.points().nrows(), s.points().ncols());
    let mut moves = Vec::new();
    for i in 0..dims.0 {
        for j in 0..dims.1 {
            if !locks.holds((i, j), dims) {
                let k = [0.0, 1.0, 2.0, 3.0, 4.0][(i * 7 + j * 3) % 5];
                moves.push(((i, j), [0.4 * k, -0.3, 6.0 - k]));
            }
        }
    }
    moves
}

#[test]
fn a_field_made_on_a_surface_gives_back_its_moved_net_exactly() {
    let s = wing();
    let moves = [((3, 2), [0.0, 0.0, 5.0]), ((2, 1), [1.0, -2.0, 0.5])];
    let field = OffsetField::from_moves(&s, &moves, Locks::default()).unwrap();
    assert!(field.on_net(&s));
    let out = field.apply(&s).unwrap();
    for a in AXES {
        assert_eq!(out.knots(a), s.knots(a), "no knot or degree is added");
    }
    for i in 0..7 {
        for j in 0..7 {
            let (a, b) = (
                s.points().get(i, j).unwrap(),
                out.points().get(i, j).unwrap(),
            );
            let by = moves
                .iter()
                .filter(|(p, _)| *p == (i, j))
                .fold([0.0; 3], |acc, (_, d)| {
                    [acc[0] + d[0], acc[1] + d[1], acc[2] + d[2]]
                });
            for k in 0..3 {
                assert!((b[k] - a[k] - by[k]).abs() < 1e-12, "({i}, {j}) axis {k}");
            }
        }
    }
}

/// The field follows the surface when the surface's own net changes upstream: applied to the
/// surface refined and raised (another net, the same shape) and to the surface moved and on
/// another box, the result is still `S(u, v) + D(u, v)` at every point.
#[test]
fn a_field_follows_the_surface_after_its_net_changes_upstream() {
    let s = wing();
    let held = Locks::all(Lock::G0);
    let field = OffsetField::from_moves(&s, &bump(&s, held), held).unwrap();
    let displaced = field.apply(&s).unwrap();
    // the same shape on another net: extra knots along u, one degree higher in v
    let other = s
        .insert_knot(ParamAxis::U, 0.33, 1)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.8, 1)
        .unwrap()
        .elevate(ParamAxis::V, 1)
        .unwrap();
    assert!(!field.on_net(&other));
    let again = field.apply(&other).unwrap();
    for (u, v) in grid() {
        assert!(
            dist(at(&again, u, v), at(&displaced, u, v)) < 1e-9,
            "({u}, {v})"
        );
    }
    // the surface on the sum's net is the surface still, and the net's size was told before
    let [still, sum] = field.apply_on_joint_net(&other).unwrap();
    assert_eq!(sum, again);
    for (u, v) in grid() {
        assert!(dist(at(&still, u, v), at(&s, u, v)) < 1e-9, "({u}, {v})");
    }
    for surface in [&s, &other] {
        let [a, b] = field.apply_on_joint_net(surface).unwrap();
        let dims = [b.points().nrows(), b.points().ncols()];
        assert_eq!(dims, [a.points().nrows(), a.points().ncols()]);
        assert_eq!(field.joint_dims(surface), Some(dims));
    }
    // a changed shape upstream (a point of the surface moved) on another box, [2, 7] by
    // [-1, 3]: the field is added in that box's own normalised parameters
    let mut net = s.points().clone();
    net.row_mut(4).unwrap()[3][2] += 9.0;
    let onto = |a: ParamAxis, [lo, hi]: [f64; 2]| {
        let k = s.knot_vector(a);
        KnotVector::new(
            k.degree(),
            k.knots().iter().map(|t| lo + t * (hi - lo)).collect(),
        )
        .unwrap()
    };
    let moved = NurbsSurface::new(
        onto(ParamAxis::U, [2.0, 7.0]),
        onto(ParamAxis::V, [-1.0, 3.0]),
        net,
        None,
    )
    .unwrap();
    let alone = {
        let own = AXES.map(|a| field.knots(a).to_vec());
        let [u, v] = own;
        field.surface_on(u, v).unwrap()
    };
    let out = field.apply(&moved).unwrap();
    for (a, b) in grid() {
        let (u, v) = (2.0 + 5.0 * a, -1.0 + 4.0 * b);
        let (m, d) = (at(&moved, u, v), at(&alone, a, b));
        let expected = [m[0] + d[0], m[1] + d[1], m[2] + d[2]];
        assert!(dist(at(&out, u, v), expected) < 1e-9, "({a}, {b})");
    }
}

/// Locked sides keep the surface's boundary curves and its continuity with the faces beyond
/// them: with every side held to G2, every partial to order 2 each way is the surface's along
/// all four sides, while the inside moved.
#[test]
fn a_wing_edited_with_g2_locked_sides_keeps_its_border_continuity() {
    let s = wing();
    let locks = Locks::all(Lock::G2);
    let out = OffsetField::from_moves(&s, &bump(&s, locks), locks)
        .unwrap()
        .apply(&s)
        .unwrap();
    assert!(
        dist(at(&out, 0.5, 0.5), at(&s, 0.5, 0.5)) > 1.0,
        "the inside moved"
    );
    for t in (0..=20_u32).map(|k| f64::from(k) / 20.0) {
        for (u, v) in [(0.0, t), (1.0, t), (t, 0.0), (t, 1.0)] {
            for k in 0..=2 {
                for l in 0..=2 {
                    let (a, b) = (partial(&s, u, v, k, l), partial(&out, u, v, k, l));
                    assert!(
                        dist(a, b) < 1e-9 * (1.0 + len(a)),
                        "d{k}{l} at ({u}, {v}): {a:?} vs {b:?}"
                    );
                }
            }
        }
    }
}

/// A G1 lock keeps the boundary and its tangents but lets curvature across it change; a G0
/// lock keeps only the boundary.
#[test]
fn each_lock_keeps_its_own_order_and_no_more() {
    let s = wing();
    for (lock, kept) in [(Lock::G0, 0), (Lock::G1, 1)] {
        let locks = Locks {
            u_min: lock,
            ..Locks::default()
        };
        let out = OffsetField::from_moves(&s, &bump(&s, locks), locks)
            .unwrap()
            .apply(&s)
            .unwrap();
        let mut changed_next = false;
        for v in (0..=20_u32).map(|k| f64::from(k) / 20.0) {
            for k in 0..=kept {
                let (a, b) = (partial(&s, 0.0, v, k, 0), partial(&out, 0.0, v, k, 0));
                assert!(
                    dist(a, b) < 1e-9 * (1.0 + len(a)),
                    "{lock:?}: d{k}0 at v = {v}"
                );
            }
            let (a, b) = (
                partial(&s, 0.0, v, kept + 1, 0),
                partial(&out, 0.0, v, kept + 1, 0),
            );
            changed_next |= dist(a, b) > 1e-6;
        }
        assert!(changed_next, "{lock:?} holds only its own order");
    }
}

#[test]
fn moves_of_held_points_rational_surfaces_and_bad_input_are_refused() {
    let s = wing();
    let locks = Locks::all(Lock::G1);
    let up = [0.0, 0.0, 1.0];
    for p in [
        (0, 2),
        (1, 2),
        (6, 2),
        (5, 2),
        (3, 0),
        (3, 1),
        (3, 6),
        (3, 5),
    ] {
        assert_eq!(
            OffsetField::from_moves(&s, &[(p, up)], locks),
            Err(FieldError::Held {
                row: p.0,
                column: p.1
            }),
            "{p:?} is held"
        );
    }
    assert!(OffsetField::from_moves(&s, &[((3, 3), up)], locks).is_ok());
    let past = OffsetField::from_moves(&s, &[((7, 0), up)], Locks::default());
    assert_eq!(past, Err(FieldError::OutsideNet { row: 7, column: 0 }));
    assert!(past.unwrap_err().to_string().contains("outside the net"));
    assert_eq!(
        OffsetField::from_moves(&s, &[((3, 2), [f64::NAN, 0.0, 1.0])], Locks::default()),
        Err(FieldError::NotFinite)
    );
    // a rational surface takes a field only on the net it was made on: here the wing with unit
    // weights refined once along u, so its counts differ
    let ones = Net::new(7, 7, vec![1.0; 49]).unwrap();
    let rational = NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        s.points().clone(),
        Some(ones),
    )
    .unwrap();
    let refined = rational.insert_knot(ParamAxis::U, 0.6, 1).unwrap();
    let field = OffsetField::from_moves(&rational, &[((3, 2), up)], Locks::default()).unwrap();
    assert_eq!(
        field.apply(&refined),
        Err(FieldError::OtherNet),
        "another net"
    );
    // parts that are not a net on their knots
    let field = OffsetField::from_moves(&s, &[((3, 2), up)], Locks::default()).unwrap();
    let parts = |drop_knot: bool, count: [usize; 2]| {
        let mut u = field.knots(ParamAxis::U).to_vec();
        if drop_knot {
            u.pop();
        }
        OffsetField::new(
            field.degrees(),
            [u, field.knots(ParamAxis::V).to_vec()],
            count,
            field.vectors().points(),
        )
    };
    // the plain parts hold no range; with the field's own given too it is the field again
    let again = parts(false, [7, 7]).unwrap();
    assert_eq!(again.range(), None);
    assert_eq!(
        again.with_range(field.range().unwrap()).as_ref(),
        Ok(&field),
        "its own parts make it again"
    );
    assert_eq!(parts(true, [7, 7]), Err(FieldError::Shape), "a knot short");
    assert_eq!(
        parts(false, [7, 6]),
        Err(FieldError::Shape),
        "a count that is not its vectors'"
    );
    assert!(
        OffsetField::from_moves(&s, &[], Locks::default())
            .unwrap()
            .is_zero()
    );
}

/// A quarter of a cylinder of radius 10 and height 20 on its exact rational form (degree 2
/// round, 1 along the axis). Its top row moved out from the axis by half the radius is exactly
/// a quarter of a cone's rim of radius 15: each control point moved, its weight kept, so the
/// rim is still a circle; the bottom row is where it was, and the sides read back: the rim and
/// the two straight sides moved.
#[test]
fn a_rational_net_takes_its_points_moved_with_their_weights() {
    let (r, h, k) = (10.0, 20.0, 1.5);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let round = [(r, 0.0, 1.0), (r, r, w), (0.0, r, 1.0)];
    let pts: Vec<[f64; 3]> = round
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, h]])
        .collect();
    let weights: Vec<f64> = round.iter().flat_map(|&(_, _, wt)| [wt, wt]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, pts).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    let moves: Vec<(Index, [f64; 3])> = round
        .iter()
        .enumerate()
        .map(|(i, &(x, y, _))| ((i, 1), [(k - 1.0) * x, (k - 1.0) * y, 0.0]))
        .collect();
    let field = OffsetField::from_moves(
        &s,
        &moves,
        Locks {
            v_min: Lock::G0,
            ..Locks::default()
        },
    )
    .unwrap();
    assert!(field.on_net(&s));
    let edited = field.apply(&s).unwrap();
    assert!(edited.is_rational());
    let r2 = |p: [f64; 3]| p[0] * p[0] + p[1] * p[1];
    for i in 0..=20_u32 {
        let u = f64::from(i) / 20.0;
        let (bottom, top) = (at(&edited, u, 0.0), at(&edited, u, 1.0));
        assert!(
            (r2(bottom) - r * r).abs() < 1e-10 && bottom[2].abs() < 1e-12,
            "{bottom:?}"
        );
        assert!(
            (r2(top) - k * k * r * r).abs() < 1e-10 && (top[2] - h).abs() < 1e-12,
            "{top:?}"
        );
        let was = at(&s, u, 1.0);
        assert!(
            (top[0] - k * was[0]).abs() < 1e-12 && (top[1] - k * was[1]).abs() < 1e-12,
            "the rim scaled about the axis"
        );
    }
    // the two straight sides lean out with the rim; the bottom stays
    assert_eq!(moved_sides(&s, &edited).unwrap(), [true, true, false, true]);
}

/// A flat cubic patch 30 x 30 with 4 x 4 control points 10 apart, its four inner points lifted by 1,
/// 0.5, 0.5 and 0.25: each weighs 9/64 at the middle, so it rises by 2.25 x 9/64 there. In one call
/// or two, and on top of an earlier move; and a move made again with its sign turned is gone.
#[test]
fn points_moved_by_their_weights_add_up() {
    let step = [0.0, 10.0, 20.0, 30.0];
    let pts = step
        .iter()
        .flat_map(|&x| step.map(|y| [x, y, 0.0]))
        .collect();
    let ends = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(4, 4, pts).unwrap();
    let flat = NurbsSurface::new(ends(), ends(), net, None).unwrap();
    let still = OffsetField::from_moves(&flat, &[], Locks::default()).unwrap();
    let (up, free) = ([0.0, 0.0, 1.0], Locks::default());
    let weights = [((1, 1), 1.0), ((1, 2), 0.5), ((2, 1), 0.5), ((2, 2), 0.25)];
    let height = |f: &OffsetField| at(&f.apply(&flat).unwrap(), 0.5, 0.5)[2];

    let one = still.plus(&weights, up, free).unwrap();
    assert!(
        (height(&one) - 0.316_406_25).abs() < 1e-15,
        "{}",
        height(&one)
    );
    let two = still.plus(&weights[..2], up, free).unwrap();
    assert_eq!(two.plus(&weights[2..], up, free).unwrap(), one);
    assert_eq!(one.plus(&[], up, free).unwrap(), one);

    // on top of a corner lifted by 6.4, which weighs 1/64
    let first = OffsetField::from_moves(&flat, &[((0, 0), [0.0, 0.0, 6.4])], Locks::default());
    let both = first.unwrap().plus(&weights, up, free).unwrap();
    assert!(
        (height(&both) - 0.416_406_25).abs() < 1e-15,
        "{}",
        height(&both)
    );
    assert!(
        one.plus(&weights, [0.0, 0.0, -1.0], free)
            .unwrap()
            .is_zero()
    );

    for (bad, by, why) in [
        (
            vec![((4, 0), 1.0)],
            up,
            FieldError::OutsideNet { row: 4, column: 0 },
        ),
        (
            vec![((0, 9), 1.0)],
            up,
            FieldError::OutsideNet { row: 0, column: 9 },
        ),
        (
            vec![((1, 1), 1.0), ((1, 1), 0.5)],
            up,
            FieldError::Twice { row: 1, column: 1 },
        ),
        (vec![((1, 1), f64::NAN)], up, FieldError::NotFinite),
        (
            vec![((1, 1), 1.0)],
            [0.0, f64::INFINITY, 0.0],
            FieldError::NotFinite,
        ),
        (
            vec![((1, 1), 1e300)],
            [0.0, 0.0, 1e300],
            FieldError::NotFinite,
        ),
    ] {
        assert_eq!(still.plus(&bad, by, free), Err(why), "{bad:?}");
    }

    // a locked side's points stay, at any weight; the points it leaves free move
    let locks = Locks {
        u_min: Lock::G0,
        ..Locks::default()
    };
    for weight in [1.0, 0.0] {
        let held = one.plus(&[((1, 1), 1.0), ((0, 2), weight)], up, locks);
        assert_eq!(held, Err(FieldError::Held { row: 0, column: 2 }));
    }
    assert_eq!(still.plus(&weights, up, locks).unwrap(), one);
}

/// A flat sheet of degree 1 both ways on the knots `u` and `v` (ends once), one point for each.
fn flat(u: &[f64], v: &[f64]) -> NurbsSurface<3> {
    let clamped = |k: &[f64]| {
        let k = [&k[..1], k, &k[k.len() - 1..]].concat();
        KnotVector::new(1, k).unwrap()
    };
    let points = (0..u.len()).flat_map(|i| (0..v.len()).map(move |j| [i as f64, j as f64, 0.0]));
    let net = Net::new(u.len(), v.len(), points.collect()).unwrap();
    NurbsSurface::new(clamped(u), clamped(v), net, None).unwrap()
}

/// The net's size is told as it is built, also where a whole group of knots lies within their
/// rounding of an end: a range 5e-13 long, and a range of 1 with every inner knot in its first
/// 5e-13. None of these knots is put in from the other net, but each net has its own.
#[test]
fn the_size_of_a_net_counts_the_knots_within_rounding_of_an_end() {
    let even = |n: usize| move |k: usize| k as f64 / (n - 1) as f64;
    let evenly = |n: usize| (0..n).map(even(n)).collect::<Vec<f64>>();
    let other = |n: usize| {
        let mut k = evenly(n);
        k[n / 2 - 1] += 1e-4;
        k
    };
    let short = |n: usize| evenly(n).iter().map(|t| 5e-13 * t).collect::<Vec<f64>>();
    let bunched = |n: usize| {
        let mut k: Vec<f64> = (0..n).map(|k| 5e-13 * even(n)(k)).collect();
        k[n - 1] = 1.0;
        k
    };
    let field = |u: &[f64], v: &[f64]| {
        OffsetField::from_moves(&flat(u, v), &[((1, 1), [0.0, 0.0, 1.0])], Locks::default())
            .unwrap()
    };
    let large = flat(&other(1024), &short(1024));
    let on = field(&evenly(1024), &evenly(1024));
    assert_eq!(on.joint_dims(&large), Some([1025, 1024]));
    for (base, on, dims) in [
        (
            flat(&other(32), &short(32)),
            field(&evenly(32), &evenly(32)),
            [33, 32],
        ),
        (
            flat(&evenly(2), &bunched(512)),
            field(&evenly(3), &bunched(512)),
            [3, 512],
        ),
    ] {
        assert_eq!(on.joint_dims(&base), Some(dims));
        let built = on.apply(&base).unwrap();
        assert_eq!([built.points().nrows(), built.points().ncols()], dims);
        // and with one of them raised first
        let raised = base.elevate(ParamAxis::V, 2).unwrap();
        let built = on.apply(&raised).unwrap();
        let dims = [built.points().nrows(), built.points().ncols()];
        assert_eq!(on.joint_dims(&raised), Some(dims));
    }
}

/// Another range is told in units of its width, wherever it lies and however narrow it is, and an
/// end that is off by its rounding alone is no other range.
#[test]
fn another_range_is_told_by_its_width() {
    let on = |v: [f64; 2]| flat(&[0.0, 1.0], &v);
    // one rounding step at 1e12
    let h = 1e12_f64.next_up() - 1e12;
    for (was, now, changed) in [
        ([0.0, 1.0], [0.0, 1.5], true),
        ([1e12, 1e12 + 1.0], [1e12, 1e12 + 1.5], true),
        ([1e12, 1e12 + 1.0], [1e12, 1e12 + 1.0], false),
        ([1e12, 1e12 + 1.0], [1e12 + 1.0, 1e12 + 2.0], true),
        ([0.0, 1e-13], [0.0, 1.5e-13], true),
        ([0.0, 1e-13], [0.0, 1e-13], false),
        ([1e4, 10001.0], [1e4, 10001.0_f64.next_up()], false),
        ([1e4, 10001.0], [1e4_f64.next_down(), 10001.0], false),
        ([1e4, 10001.0], [1e4, 10001.0 + 1e-9], true),
        ([1e4, 10001.0], [1e4 + 1e-9, 10001.0], true),
        ([3.0, 5.0], [3.0, 5.0 + 1e-12], false),
        ([1e12, 1e12 + h * 8.0], [1e12, 1e12 + h * 8.0], false),
        ([1e12, 1e12 + h * 8.0], [1e12, 1e12 + h * 9.0], true),
        ([1e12, 1e12 + h * 8.0], [1e12, 1e12 + h * 10.0], true),
        ([3.0, 5.0], [3.0, 5.0 + 4e-12], true),
    ] {
        let moves = [((0, 0), [0.0, 0.0, 1.0])];
        let field = OffsetField::from_moves(&on(was), &moves, Locks::default()).unwrap();
        assert_eq!(field.range_changed(&on(now)), changed, "{was:?} {now:?}");
    }
}

/// The displacement `field` holds at the fractions `x`, `y`.
fn held(field: &OffsetField, x: f64, y: f64) -> [f64; 3] {
    let [u, v] = AXES.map(|a| field.knots(a).to_vec());
    at(&field.surface_on(u, v).unwrap(), x, y)
}

/// The most `field` on `base` is off `S + D`, over 61 by 7 places read in fractions as they are, or
/// `None` where it is refused as [`FieldError::Merge`]. The net's size is the one told.
fn off(field: &OffsetField, base: &NurbsSurface<3>) -> Option<f64> {
    let sum = match field.apply(base) {
        Ok(sum) => sum,
        Err(FieldError::Merge) => {
            assert_eq!(field.joint_dims(base), None);
            return None;
        }
        Err(other) => panic!("{other:?}"),
    };
    let dims = [sum.points().nrows(), sum.points().ncols()];
    assert_eq!(field.joint_dims(base), Some(dims));
    let ends = AXES.map(|a| [base.knots(a)[0], base.knots(a)[base.knots(a).len() - 1]]);
    let mut most = 0.0_f64;
    for i in 0..=60_u32 {
        for j in 0..=6_u32 {
            let [u, v] = [(i, 60.0, ends[0]), (j, 6.0, ends[1])]
                .map(|(i, n, [a, b])| (a + f64::from(i) / n * (b - a)).clamp(a, b));
            let [x, y] = [(u, ends[0]), (v, ends[1])].map(|(t, [a, b])| (t - a) / (b - a));
            let (s, d, got) = (at(base, u, v), held(field, x, y), at(&sum, u, v));
            most = most.max(dist(got, [s[0] + d[0], s[1] + d[1], s[2] + d[2]]));
        }
    }
    Some(most)
}

/// Knots that differ stay apart on a narrow range: on ranges from 1 down to 1e-13 long, a field whose
/// inner knot is at 0.4 on a sheet with its own at 0.41 holds both, and moves each place by what it
/// holds for it.
#[test]
fn knots_apart_on_a_narrow_range_stay_apart() {
    for width in [1.0, 1e-6, 1e-10, 1e-12, 1e-13] {
        let on = |inner: f64| flat(&[0.0, inner * width, width], &[0.0, 1.0]);
        let moves = [((1, 1), [1.0, 2.0, -3.0])];
        let field = OffsetField::from_moves(&on(0.4), &moves, Locks::default()).unwrap();
        assert_eq!(field.joint_dims(&on(0.41)), Some([4, 2]), "{width}");
        assert!(off(&field, &on(0.41)).unwrap() < 1e-12, "{width}");
    }
}

/// A range made longer or shorter leaves a net its own, though one knot in ten comes out a rounding
/// off its fraction: no row is added, and each place moves by what was saved. Far from 0 a shared knot
/// may be held twice; each place moves as saved still, or the edit is refused.
#[test]
fn a_net_on_a_range_made_longer_is_the_same_net() {
    let inner: Vec<f64> = (0..=41).map(|k| f64::from(k) / 41.0).collect();
    let on = |from: f64, width: f64| {
        let knots: Vec<f64> = inner.iter().map(|t| from + t * width).collect();
        flat(&knots, &[0.0, 1.0])
    };
    let moves = [((20, 1), [1.0, 2.0, -3.0]), ((21, 0), [0.0, -4.0, 1.0])];
    let field = OffsetField::from_moves(&on(0.0, 10.0), &moves, Locks::default()).unwrap();
    for (from, width) in [
        (0.0, 12.3),
        (0.0, 7.7),
        (0.0, 1e-9),
        (0.0, 1e9),
        (-3.0, 11.1),
    ] {
        let now = on(from, width);
        assert!(field.on_net(&now), "{from} {width}");
        assert_eq!(field.joint_dims(&now), Some([42, 2]), "{from} {width}");
        assert!(off(&field, &now).unwrap() < 1e-9, "{from} {width}");
    }
    for (from, width, made) in [
        (1e3, 1e-3, true),
        (1e4, 1.0, true),
        (-1e4, 1.0, true),
        (1e6, 1e-3, false),
        (1e12, 1.0, false),
    ] {
        let by = off(&field, &on(from, width));
        assert_eq!(by.is_some(), made, "{from} {width}");
        assert!(by.is_none_or(|by| by < 1e-6), "{from} {width}: {by:?}");
    }
}

/// A short span in a long range: a tent at 4 on `[0, 1e12]`, saved and added to a sheet with its knot
/// at 4.5, stands 1 high at 4 and half as high at 2, at degree 1 and on the same knots held twice and
/// three times at degree 2 and 3.
#[test]
fn a_short_span_in_a_long_range_keeps_its_knots() {
    for p in 1..=3_usize {
        let on = |knot: f64| {
            let k = [vec![0.0; p + 1], vec![knot; p], vec![1e12; p + 1]].concat();
            let n = 2 * p + 1;
            let pts = (0..n).flat_map(|i| [0.0, 1.0].map(|y| [i as f64, y, 0.0]));
            let net = Net::new(n, 2, pts.collect()).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(KnotVector::new(p, k).unwrap(), v, net, None).unwrap()
        };
        let moves = [((p, 0), [0.0, 0.0, 1.0]), ((p, 1), [0.0, 0.0, 1.0])];
        let field = OffsetField::from_moves(&on(4.0), &moves, Locks::default()).unwrap();
        let sum = field.apply(&on(4.5)).unwrap();
        let dims = [sum.points().nrows(), sum.points().ncols()];
        assert_eq!(field.joint_dims(&on(4.5)), Some(dims));
        assert!((at(&sum, 4.0, 0.5)[2] - 1.0).abs() < 1e-9, "{p}");
        let half = [0.5, 0.25, 0.125][p - 1];
        assert!((at(&sum, 2.0, 0.5)[2] - half).abs() < 1e-9, "{p}");
    }
}

/// A rational net is the field's own only where its knots are, to what the displacement takes: the
/// tent's net with its knot at 4.5 is another one.
#[test]
fn a_rational_net_with_another_knot_in_a_long_range_is_another_net() {
    let on = |knot: f64, by: f64| {
        let u = KnotVector::new(1, vec![0.0, 0.0, knot, by, by]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = (0..3).flat_map(|i| [0.0, 1.0].map(|y| [f64::from(i), y, 0.0]));
        let w = Net::new(3, 2, vec![1.0, 1.0, 2.0, 2.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(3, 2, pts.collect()).unwrap(), Some(w)).unwrap()
    };
    let moves = [((1, 0), [0.0, 0.0, 1.0])];
    let field = OffsetField::from_moves(&on(4.0, 1e12), &moves, Locks::default()).unwrap();
    assert!(field.apply(&on(4.0, 1e12)).is_ok());
    assert_eq!(
        field.apply(&on(4.5, 1e12)).unwrap_err(),
        FieldError::OtherNet
    );
    let field = OffsetField::from_moves(&on(0.7, 3.0), &moves, Locks::default()).unwrap();
    assert!(field.apply(&on(0.7 * 1.23, 3.0 * 1.23)).is_ok());
}

/// A sheet of degree 1 both ways on the knots `u` over its range (the ends once), its points on the
/// plane from 0 to 20 in x whatever the knots are.
fn even_plane(u: &[f64]) -> NurbsSurface<3> {
    let (a, b) = (u[0], u[u.len() - 1]);
    let sheet = flat(u, &[0.0, 1.0]);
    let x = |k: f64| 20.0 * ((k - a) / (b - a));
    let points = u
        .iter()
        .flat_map(|&k| [0.0, 1.0].map(|y| [x(k), y, 0.0]))
        .collect();
    sheet
        .with_points(Net::new(u.len(), 2, points).unwrap())
        .unwrap()
}

/// Two knots that read as the same fraction of the range are two still. A tent 1 high at 0 on
/// `[-1, 1]`, 2^-40 to either side, stands 1 high at 0 on a sheet with its knot at 1e-16, with and
/// without another knot; made on that sheet, its fractions say 0, and it is refused.
#[test]
fn two_knots_that_read_as_one_fraction_stay_apart() {
    let s = 1.0 / (1_u64 << 40) as f64;
    for more in [None, Some(-0.5)] {
        let on = |k: f64| {
            let knots = [Some(-1.0), more, Some(-s), Some(k), Some(s), Some(1.0)];
            even_plane(&knots.into_iter().flatten().collect::<Vec<_>>())
        };
        let (zero, other) = (on(0.0), on(1e-16));
        assert_eq!(
            normalised(zero.knots(ParamAxis::U)),
            normalised(other.knots(ParamAxis::U))
        );
        let row = 2 + usize::from(more.is_some());
        let tent = [0, 1].map(|j| ((row, j), [0.0, 0.0, 1.0]));
        let field = OffsetField::from_moves(&zero, &tent, Locks::default()).unwrap();
        assert!(field.on_net(&zero) && !field.on_net(&other));
        // and from its plain parts, which hold no range
        let count = [field.vectors().nrows(), field.vectors().ncols()];
        let knots = AXES.map(|a| field.knots(a).to_vec());
        let parts =
            OffsetField::new(field.degrees(), knots, count, field.vectors().points()).unwrap();
        for field in [&field, &parts] {
            for (base, rows) in [(&zero, 0), (&other, 1)] {
                let sum = field.apply(base).unwrap();
                let dims = [sum.points().nrows(), sum.points().ncols()];
                assert_eq!(dims, [base.points().nrows() + rows, 2]);
                assert_eq!(field.joint_dims(base), Some(dims));
                for (u, z) in [
                    (0.0, 1.0),
                    (1e-16, 1.0 - 1e-16 / s),
                    (-0.5 * s, 0.5),
                    (0.5 * s, 0.5),
                    (s, 0.0),
                ] {
                    let got = at(&sum, u, 0.5);
                    let want = [at(base, u, 0.5)[0], 0.5, z];
                    assert!(dist(got, want) < 1e-9, "{u}: {got:?}");
                }
            }
        }
        let made = OffsetField::from_moves(&other, &tent, Locks::default());
        assert_eq!(made.unwrap_err(), FieldError::Merge);
    }
}

/// On `[0, 1.8e12]` two numbers next to each other at 1e12 read as the same fraction, and neither lies
/// at it. A tent there 1 to either side is refused as it is made, and from its plain parts on either
/// sheet; one 1e6 to either side, which that place is close enough for, is added to both.
#[test]
fn a_fraction_that_names_no_number_is_refused_where_it_matters() {
    let (b, k) = (1.8e12, 1e12_f64);
    for more in [None, Some(2.5e11)] {
        for (s, fits) in [(1.0, false), (1e6, true)] {
            let on = |at: f64| {
                let knots = [Some(0.0), more, Some(k - s), Some(at), Some(k + s), Some(b)];
                even_plane(&knots.into_iter().flatten().collect::<Vec<_>>())
            };
            let (saved, other) = (on(k), on(k.next_up()));
            let read = normalised(saved.knots(ParamAxis::U)).unwrap();
            assert_eq!(Some(&read), normalised(other.knots(ParamAxis::U)).as_ref());
            let row = 2 + usize::from(more.is_some());
            let n = saved.points().nrows();
            let tent = [0, 1].map(|j| ((row, j), [0.0, 0.0, 1.0]));
            let made = OffsetField::from_moves(&saved, &tent, Locks::default());
            let mut vectors = vec![[0.0; 3]; 2 * n];
            vectors[2 * row][2] = 1.0;
            vectors[2 * row + 1][2] = 1.0;
            let v = vec![0.0, 0.0, 1.0, 1.0];
            let parts = OffsetField::new([1, 1], [read, v], [n, 2], &vectors).unwrap();
            if !fits {
                assert_eq!(made.unwrap_err(), FieldError::Merge);
                for base in [&saved, &other] {
                    assert_eq!(parts.apply(base).unwrap_err(), FieldError::Merge);
                    assert_eq!(parts.joint_dims(base), None);
                }
                continue;
            }
            for field in [&made.unwrap(), &parts] {
                for base in [&saved, &other] {
                    let sum = field.apply(base).unwrap();
                    assert_eq!(sum.points().nrows(), n);
                    for (u, z) in [(k, 1.0), (k - 0.5 * s, 0.5), (k + 0.5 * s, 0.5)] {
                        assert!((at(&sum, u, 0.5)[2] - z).abs() < 1e-6, "{u}");
                    }
                }
            }
        }
    }
}

/// An edit on short spans is made where the fractions of the range say closely enough where its knots
/// are, and is added to its own sheet again: on `[1e12, 1e12 + 1]` these are exact. On `[0, 10]` they
/// are rounded, which spans of 0.001 take and spans of 1e-9 don't.
#[test]
fn an_edit_on_short_spans_is_made_where_its_fractions_hold_it() {
    for (a, b, k, s, made) in [
        (1e12, 1e12 + 1.0, 1e12 + 0.5, 1.0 / 4096.0, true),
        (0.0, 10.0, 9.0, 1e-3, true),
        (0.0, 10.0, 9.0, 1e-9, false),
    ] {
        let base = even_plane(&[a, k - s, k, k + s, b]);
        let tent = [0, 1].map(|j| ((2, j), [0.0, 0.0, 10.0]));
        let field = OffsetField::from_moves(&base, &tent, Locks::default());
        if !made {
            assert_eq!(field.unwrap_err(), FieldError::Merge);
            continue;
        }
        let sum = field.unwrap().apply(&base).unwrap();
        assert_eq!(sum.knots(ParamAxis::U), base.knots(ParamAxis::U));
        assert!((at(&sum, k, 0.5)[2] - 10.0).abs() < 1e-12, "{a}");
    }
}

/// A saved knot has one place, whichever net is read. Here the fraction's place is a number below the
/// knot it was read from, and the other sheet has its knot there. A tent about 5,000 numbers to either
/// side can't be held: it is refused as it is made, and on both sheets from its plain parts, with
/// their range and without. One 0.1 to either side is the same on both.
#[test]
fn a_saved_knot_has_one_place_on_every_net() {
    let (a, b) = (-4.573_505_711_489_387, 15.549_611_411_902_852);
    let k = 4.964_100_361_721_147_f64;
    let near = k.next_down();
    let (l, r) = (4.964_100_361_716_706_5, 4.964_100_361_725_588);
    let tent = [0, 1].map(|j| ((2, j), [0.0, 0.0, 1.0]));
    let on = |l: f64, k: f64, r: f64| even_plane(&[a, l, k, r, b]);

    let (orig, other) = (on(l, k, r), on(l, near, r));
    let made = OffsetField::from_moves(&orig, &tent, Locks::default());
    assert_eq!(made.unwrap_err(), FieldError::Merge);
    let mut vectors = vec![[0.0; 3]; 10];
    vectors[4][2] = 1.0;
    vectors[5][2] = 1.0;
    let read = normalised(orig.knots(ParamAxis::U)).unwrap();
    let v = vec![0.0, 0.0, 1.0, 1.0];
    let parts = OffsetField::new([1, 1], [read, v], [5, 2], &vectors).unwrap();
    let ranged = parts.clone().with_range([[a, b], [0.0, 1.0]]).unwrap();
    for field in [&parts, &ranged] {
        for sheet in [&orig, &other] {
            assert_eq!(field.apply(sheet).unwrap_err(), FieldError::Merge);
        }
    }

    let (orig, other) = (on(k - 0.1, k, k + 0.1), on(k - 0.1, near, k + 0.1));
    let field = OffsetField::from_moves(&orig, &tent, Locks::default()).unwrap();
    for sheet in [&orig, &other] {
        let sum = field.apply(sheet).unwrap();
        for (u, z) in [(k, 1.0), (near, 1.0), (k - 0.05, 0.5), (k + 0.05, 0.5)] {
            assert!((at(&sum, u, 0.5)[2] - z).abs() < 1e-9, "{u}");
        }
    }
}
