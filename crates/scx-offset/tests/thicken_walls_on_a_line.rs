// Written for solidcorex. Apache-2.0.
//! `thicken` of walls that meet in one line, none of them running on into another (row `PF12774`):
//! neighbours pair into bends, each with its mitre, and what the bends share is counted once. Every
//! volume is by hand: each wall's cross-section is a four-sided figure from the mitre to the wall's
//! end, and the union of those is their areas less what two of them share, cut out side by side
//! ([`section`]). Nothing of the kernel is in it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_check::{Class, Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan2, cos, sin, tan};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{OffsetError, OffsetUnsupported, SharedWhy, SheetWhy, Thicken};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::blunt_end::with;
use crate::sc_b11::{frame, mm, polygon, solid_shells, vol, with_cx};
use crate::thicken_mixed::flat;
use crate::thicken_shared_edge::{BOTH, arc, both, granted, made, rect, stitched};
use crate::touching_hollows::splined;

pub type P = [f64; 2];

/// An upright wall from the z axis: its direction in degrees, and its length.
pub type Wall = (f64, f64);

fn dir(deg: f64) -> P {
    let a = deg.to_radians();
    [cos(a), sin(a)]
}

fn standing((deg, long): Wall, high: f64) -> Brep {
    let [x, y] = dir(deg);
    rect([0.0; 3], [x * long, y * long, 0.0], [0.0, 0.0, high])
}

fn sheet(walls: &[Wall], order: &[usize], high: f64) -> Brep {
    let all: Vec<Brep> = order.iter().map(|&i| standing(walls[i], high)).collect();
    stitched(&all)
}

/// Twice the signed area.
fn turn(a: P, b: P, c: P) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn area(p: &[P]) -> f64 {
    p.iter()
        .zip(p.iter().skip(1))
        .map(|(b, c)| turn(p[0], *b, *c))
        .sum::<f64>()
        / 2.0
}

/// What two convex figures share: `a` cut along each side of `b`.
fn shared(a: &[P], b: &[P]) -> Vec<P> {
    let mut left = a.to_vec();
    for (i, &s) in b.iter().enumerate() {
        let e = b[(i + 1) % b.len()];
        let was = std::mem::take(&mut left);
        for (j, &p) in was.iter().enumerate() {
            let q = was[(j + 1) % was.len()];
            let (u, v) = (turn(s, e, p), turn(s, e, q));
            if u >= 0.0 {
                left.push(p);
            }
            if (u > 0.0 && v < 0.0) || (u < 0.0 && v > 0.0) {
                let w = u / (u - v);
                left.push([p[0] + w * (q[0] - p[0]), p[1] + w * (q[1] - p[1])]);
            }
        }
    }
    left
}

/// The area of the figures `rest`, within `on` where given: a bend's two lie side by side, and what several
/// bends share counts once.
fn joined(rest: &[[Vec<P>; 2]], on: Option<&[P]>) -> f64 {
    let mut sum = 0.0;
    for (k, bend) in rest.iter().enumerate() {
        for p in bend {
            let p = on.map_or_else(|| p.clone(), |on| shared(on, p));
            if p.len() > 2 {
                sum += area(&p) - joined(&rest[k + 1..], Some(&p));
            }
        }
    }
    sum
}

/// The two walls of the bend `pair` between `lo` and `hi` from the sheet, inside positive.
fn mitred(walls: &[Wall], [i, j]: [usize; 2], [lo, hi]: [f64; 2]) -> [Vec<P>; 2] {
    [(i, j), (j, i)].map(|(a, b)| {
        let ((from, long), (to, _)) = (walls[a], walls[b]);
        // from this wall to the other, the short way
        let mut open = (to - from).rem_euclid(360.0);
        if open > 180.0 {
            open -= 360.0;
        }
        let d = dir(from);
        let n = dir(from + 90.0_f64.copysign(open));
        let back = 1.0 / tan(open.abs().to_radians() / 2.0);
        let at = |along: f64, up: f64| [d[0] * along + n[0] * up, d[1] * along + n[1] * up];
        let mut p = vec![
            at(lo * back, lo),
            at(long, lo),
            at(long, hi),
            at(hi * back, hi),
        ];
        if area(&p) < 0.0 {
            p.reverse();
        }
        p
    })
}

/// The area of the bends' walls between `lo` and `hi` from the sheet, inside positive: `pairs` names
/// the walls of each.
fn section(walls: &[Wall], pairs: &[[usize; 2]], [lo, hi]: [f64; 2]) -> f64 {
    let figures: Vec<[Vec<P>; 2]> = (pairs.iter())
        .map(|&pair| mitred(walls, pair, [lo, hi]))
        .collect();
    joined(&figures, None)
}

fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut all = Vec::new();
    for o in orders(n - 1) {
        for at in 0..n {
            let mut o = o.clone();
            o.insert(at, n - 1);
            all.push(o);
        }
    }
    all
}

/// The issue's four walls.
fn issue() -> [Wall; 4] {
    let deg = |x: f64, y: f64| atan2(y, x).to_degrees();
    [
        (-90.0, 13.557),
        (deg(0.358_521_479, 0.933_521_478), 20.212),
        (deg(-0.179_951_113, 0.983_675_555), 19.976),
        (180.0, 28.624),
    ]
}

/// The three walls of thickness `t`, with their spans, inside positive.
fn ways(t: f64) -> [(Thicken, [f64; 2]); 3] {
    [
        (Thicken::Out(mm(t)), [0.0, t]),
        (Thicken::In(mm(t)), [-t, 0.0]),
        (both(t / 2.0), [-t / 2.0, t / 2.0]),
    ]
}

/// What is wrong with `sheet` thickened `how`, held to `right` mm3 and `solids` that touch along the
/// line at most.
pub fn wrong(name: &str, sheet: &Brep, how: Thicken, right: f64, solids: usize) -> Vec<String> {
    let mut found = Vec::new();
    for proofs in BOTH {
        let done = match made(sheet, how, proofs) {
            Ok(done) => done,
            Err(e) => {
                found.push(format!("{name} {proofs:?} {how:?}: {e:.300?}"));
                continue;
            }
        };
        let b = &done.body;
        let report = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
        let got = vol(b);
        if !(report.is_clean()
            && report.class == Class::Solid
            && b.regions().count() == 1 + solids
            && solid_shells(b) == solids
            && (got - right).abs() <= 1e-8 * right.max(1.0))
        {
            found.push(format!(
                "{name} {proofs:?} {how:?}: {got} for {right}, {} faces, {} regions, {} shells, {report:.300?}",
                b.faces().len(),
                b.regions().count(),
                solid_shells(b),
            ));
        }
    }
    found
}

pub fn none(found: &[String]) {
    let few: Vec<&str> = found.iter().take(12).map(String::as_str).collect();
    assert!(
        found.is_empty(),
        "{} wrong\n{}",
        found.len(),
        few.join("\n")
    );
}

#[test]
fn four_walls_are_two_bends_in_every_order() {
    let (walls, high) = (issue(), 10.929);
    let mut found = Vec::new();
    for (k, (how, span)) in ways(0.5).into_iter().enumerate() {
        let right = high * section(&walls, &[[0, 3], [1, 2]], span);
        if let Some(said) = [437.645_150, 453.516_719].get(k) {
            assert!((right - said).abs() < 1e-6, "{right} for {said}");
        }
        for order in orders(4) {
            let name = format!("{order:?}");
            found.extend(wrong(
                &name,
                &sheet(&walls, &order, high),
                how,
                right,
                if k == 0 { 2 } else { 1 },
            ));
        }
    }
    none(&found);
}

/// A quarter turn of radius `r` from the z axis, leaving it at `deg` and bending to the left.
fn bent(deg: f64, r: f64, high: f64) -> Brep {
    let ([x, y], [u, v]) = (dir(deg + 90.0), dir(deg - 90.0));
    arc(
        [r * x, r * y, 0.0],
        [0.0, 0.0, 1.0],
        [u, v, 0.0],
        r,
        [0.0, FRAC_PI_2],
        high,
    )
}

/// The angles are those at the line. By the walls' far ends the second would pair with the third.
#[test]
fn a_curved_wall_pairs_by_its_direction_at_the_line() {
    let (r, high) = (15.0, 8.0);
    let flat = [(0.0, 20.0), (170.0, 12.0), (250.0, 14.0)];
    let walls = [
        standing(flat[0], high),
        bent(80.0, r, high),
        standing(flat[1], high),
        standing(flat[2], high),
    ];
    let mut found = Vec::new();
    for t in [0.05, 0.5, 2.0] {
        // the flat bend inside, and the first two: along the flat wall, back to the mitre, out on the
        // wall's inside, back on the wall
        let level = section(&flat, &[[1, 2]], [0.0, t]);
        let [cx, cy] = dir(170.0).map(|c| r * c);
        let mitre = cx + ((r + t) * (r + t) - (t - cy) * (t - cy)).sqrt();
        let (from, start) = (atan2(t - cy, mitre - cx), (-10.0_f64).to_radians());
        let steps = 200_000;
        let on = |r: f64, a: f64, b: f64| {
            (0..=steps).map(move |k| {
                let a = a + (b - a) * f64::from(k) / f64::from(steps);
                [cx + r * cos(a), cy + r * sin(a)]
            })
        };
        let end = start + FRAC_PI_2;
        let mut outline = vec![[0.0, 0.0], [20.0, 0.0], [20.0, t]];
        outline.extend(on(r + t, from, end));
        outline.extend(on(r, end, start));
        let inside = high * (level + area(&outline));
        // the other two overlap: they are held to the bends thickened alone and joined
        let joined = |how: &dyn Fn(&Brep) -> Thicken| {
            let [a, b] = [[0, 1], [2, 3]].map(|pair| {
                let bend = stitched(&pair.map(|i| walls[i].clone()));
                made(&bend, how(&bend), BOTH[0]).unwrap().body
            });
            vol(&with_cx(|cx| boolean(&a, &b, BooleanOp::Union, cx))
                .unwrap()
                .body)
        };
        let back = |bend: &Brep| {
            // outside is the larger of a bend's two sides
            let [out, inner] = [Thicken::Out(mm(t)), Thicken::In(mm(t))]
                .map(|how| vol(&made(bend, how, BOTH[0]).unwrap().body));
            if out > inner {
                Thicken::Out(mm(t))
            } else {
                Thicken::In(mm(t))
            }
        };
        let (outside, middle) = (joined(&back), joined(&|_| both(t / 2.0)));
        for order in orders(4) {
            let all: Vec<Brep> = order.iter().map(|&i| walls[i].clone()).collect();
            let sheet = stitched(&all);
            let name = format!("{order:?}");
            found.extend(wrong(&name, &sheet, Thicken::Out(mm(t)), inside, 2));
            found.extend(wrong(&name, &sheet, Thicken::In(mm(t)), outside, 1));
            found.extend(wrong(&name, &sheet, both(t / 2.0), middle, 1));
        }
    }
    none(&found);
}

/// Drawn numbers in [0, 1).
fn draw(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*seed >> 33) as f64 / (1u64 << 31) as f64
}

/// `count` fans of `n` walls, their angles, lengths and height drawn, each in two orders.
fn fans(n: usize, count: usize, scale: f64, mut seed: u64) -> Vec<String> {
    let (mut found, mut done) = (Vec::new(), 0);
    let all = orders(n);
    while done < count {
        let mut at: Vec<f64> = (0..n).map(|_| draw(&mut seed) * 360.0).collect();
        at.sort_by(f64::total_cmp);
        let gap = |i: usize| (at[(i + 1) % n] - at[i]).rem_euclid(360.0);
        let on = |a: f64| {
            at.iter()
                .any(|b| ((a - b).rem_euclid(360.0) - 180.0).abs() < 1.0)
        };
        let even: f64 = (0..n).step_by(2).map(gap).sum();
        if at.iter().any(|a| on(*a)) || (0..n).any(|i| gap(i) < 8.0) || (even - 180.0).abs() < 1.0 {
            continue;
        }
        done += 1;
        let long = |seed: &mut u64| scale * (12.0 + 20.0 * draw(seed));
        let walls: Vec<Wall> = at.iter().map(|a| (*a, long(&mut seed))).collect();
        let first = usize::from(even > 180.0);
        let pairs: Vec<[usize; 2]> = (first..n).step_by(2).map(|i| [i, (i + 1) % n]).collect();
        let high = scale * (3.0 + 20.0 * draw(&mut seed));
        for t in [0.05, 0.5, 3.0].map(|t| t * scale) {
            // inside, a mitre must end before the shorter wall does
            let fits = pairs.iter().all(|&[i, j]| {
                t / tan(gap(i).to_radians() / 2.0) + 0.1 * scale < walls[i].1.min(walls[j].1)
            });
            for (k, (how, span)) in ways(t).into_iter().enumerate().filter(|_| fits) {
                let right = high * section(&walls, &pairs, span);
                for order in [
                    &all[(done * 5) % all.len()],
                    &all[(done * 5 + 7) % all.len()],
                ] {
                    let name = format!("{walls:.3?} {high:.3} {order:?}");
                    let solids = if k == 0 { n / 2 } else { 1 };
                    found.extend(wrong(
                        &name,
                        &sheet(&walls, order, high),
                        how,
                        right,
                        solids,
                    ));
                }
            }
        }
    }
    found
}

#[test]
fn drawn_fans_of_four_and_six_walls_have_the_volume_of_their_section() {
    let mut found = Vec::new();
    for (n, count, scale, seed) in [
        (4, 6, 1.0, 11),
        (4, 4, 0.01, 12),
        (4, 4, 100.0, 13),
        (6, 4, 1.0, 14),
    ] {
        found.extend(fans(n, count, scale, seed));
    }
    none(&found);
}

#[test]
fn the_side_does_not_go_by_the_way_the_walls_look() {
    let (walls, high) = (issue(), 10.929);
    let mut found = Vec::new();
    // the third is more to one side than to the other
    let uneven = Thicken::Both {
        out: mm(0.7),
        inside: mm(0.3),
    };
    let cases = [
        (Thicken::Out(mm(0.5)), [0.0, 0.5], 2),
        (Thicken::In(mm(0.5)), [-0.5, 0.0], 1),
        (uneven, [-0.3, 0.7], 1),
    ];
    for (how, span, solids) in cases {
        let right = high * section(&walls, &[[0, 3], [1, 2]], span);
        for turned in 0..16_usize {
            let all: Vec<Brep> = (walls.iter().enumerate())
                .map(|(i, &(deg, long))| {
                    let [x, y] = dir(deg);
                    let (along, up) = ([x * long, y * long, 0.0], [0.0, 0.0, high]);
                    if (turned >> i) & 1 == 1 {
                        rect([0.0; 3], up, along)
                    } else {
                        rect([0.0; 3], along, up)
                    }
                })
                .collect();
            let name = format!("turned {turned:04b}");
            found.extend(wrong(&name, &stitched(&all), how, right, solids));
        }
    }
    none(&found);
}

/// Two bends of one height each: what goes on past the lower one is one bend, and it stays one
/// below, by whatever angle.
#[test]
fn bends_of_two_heights_are_built() {
    let walls = [(0.0, 20.0), (80.0, 15.0), (170.0, 12.0), (230.0, 14.0)];
    let mut found = Vec::new();
    for (tall, low) in [([0, 1], [2, 3]), ([2, 3], [0, 1]), ([1, 2], [3, 0])] {
        let high = |i: usize| if tall.contains(&i) { 10.0 } else { 6.0 };
        for order in orders(4) {
            let all: Vec<Brep> = order.iter().map(|&i| standing(walls[i], high(i))).collect();
            let sheet = stitched(&all);
            for (k, (how, span)) in ways(1.0).into_iter().enumerate() {
                let right = 6.0 * section(&walls, &[tall, low], span)
                    + 4.0 * section(&walls, &[tall], span);
                let solids = if k == 0 { 2 } else { 1 };
                found.extend(wrong(
                    &format!("{tall:?} {order:?}"),
                    &sheet,
                    how,
                    right,
                    solids,
                ));
            }
        }
    }
    none(&found);
}

/// An L whose crease has a vertex on its way (row `PF10683`) is the L whose crease has none.
#[test]
fn a_crease_in_two_edges_thickens_as_one() {
    let mut found = Vec::new();
    for (long, short, high, at) in [(30.0, 25.0, 20.0, 10.0), (30.0, 20.0, 10.0, 5.0)] {
        for deg in [40.0, 90.0, 150.0] {
            let walls = [(0.0, long), (deg, short)];
            // the crease's side of the first wall has a corner at `at`
            let first = with_cx(|cx| {
                let outline = polygon(&[
                    [0.0, 0.0],
                    [long, 0.0],
                    [long, high],
                    [0.0, high],
                    [0.0, at],
                ]);
                let r = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
                let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
                scx_make::sheet(&[r], &on, cx).unwrap().body
            });
            let sheet = stitched(&[first, standing(walls[1], high)]);
            assert_eq!(sheet.edges().filter(|e| e.fins().len() == 2).count(), 2);
            // one bend looks as the first wall does, so either side may be the inside
            let sides = [[0.0, 1.0], [-1.0, 0.0]].map(|s| high * section(&walls, &[[0, 1]], s));
            let out = made(&sheet, Thicken::Out(mm(1.0)), BOTH[0]).map(|d| vol(&d.body));
            let inner = out.is_ok_and(|v| (v - sides[0]).abs() < (v - sides[1]).abs());
            let [out, back] = if inner { sides } else { [sides[1], sides[0]] };
            let middle = high * section(&walls, &[[0, 1]], [-0.5, 0.5]);
            for (how, right) in [
                (Thicken::Out(mm(1.0)), out),
                (Thicken::In(mm(1.0)), back),
                (both(0.5), middle),
            ] {
                found.extend(wrong(&format!("{high} high, {deg}"), &sheet, how, right, 1));
            }
        }
    }
    none(&found);
}

/// Two lines with a wall between them, which bends to one side at the first and to the other at the
/// second: both sides are the same there, one side is not said.
#[test]
fn a_part_that_opens_to_two_sides_is_thickened_to_both_alone() {
    let walls = [(0.0, 20.0), (60.0, 10.0), (150.0, 9.0), (230.0, 8.0)];
    let high = 5.0;
    let mut all: Vec<Brep> = walls.iter().map(|&w| standing(w, high)).collect();
    all.extend(walls.iter().skip(1).map(|&(deg, long)| {
        let [x, y] = dir(deg + 180.0);
        rect(
            [20.0, 0.0, 0.0],
            [x * long, y * long, 0.0],
            [0.0, 0.0, high],
        )
    }));
    let sheet = stitched(&all);
    // the wall between the lines is in the section at each
    let one = section(&walls, &[[0, 1], [2, 3]], [-0.5, 0.5]);
    none(&wrong(
        "two lines",
        &sheet,
        both(0.5),
        high * (2.0 * one - 20.0),
        1,
    ));
    for how in [Thicken::Out(mm(0.5)), Thicken::In(mm(0.5))] {
        assert_eq!(why(&sheet, how), Some(SharedWhy::SideNotSaid));
    }
}

/// Why `sheet` is not joined at its edge, the same under both proofs.
fn why(sheet: &Brep, how: Thicken) -> Option<SharedWhy> {
    let [a, b] = BOTH.map(|proofs| match made(sheet, how, proofs) {
        Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Shared { edge, why }))) => {
            assert!(sheet.edge(edge).unwrap().fins().len() > 2);
            Some(why)
        }
        _ => None,
    });
    assert_eq!(a, b);
    a
}

#[test]
fn walls_that_do_not_pair_are_refused_by_name() {
    let fan = |at: &[f64], high: &[f64]| {
        let each = at.iter().zip(high.iter().cycle());
        stitched(
            &each
                .map(|(&a, &h)| standing((a, 12.0), h))
                .collect::<Vec<_>>(),
        )
    };
    let level: &[f64] = &[8.0];
    let toward = Thicken::Toward {
        point: Point3::new(3.0, 1.0, 4.0),
        thickness: mm(0.5),
    };
    for (at, high, how, right) in [
        (
            &[0.0, 100.0, 220.0][..],
            level,
            Some(Thicken::Out(mm(0.5))),
            Some(SharedWhy::SideNotSaid),
        ),
        (
            &[0.0, 70.0, 140.0, 215.0, 290.0],
            level,
            Some(Thicken::Out(mm(0.5))),
            Some(SharedWhy::SideNotSaid),
        ),
        // 60 + 120 and 90 + 90, and as far from that as the angle tolerance and past it
        (
            &[0.0, 60.0, 150.0, 270.0],
            level,
            None,
            Some(SharedWhy::PairsAlike),
        ),
        (
            &[0.0, 59.8, 150.0, 270.0],
            level,
            None,
            Some(SharedWhy::PairsAlike),
        ),
        (&[0.0, 59.6, 150.0, 270.0], level, None, None),
        // a plain cross runs on both ways: as before, one side is not said
        (
            &[0.0, 90.0, 180.0, 270.0],
            level,
            None,
            Some(SharedWhy::SideNotSaid),
        ),
        (
            &[0.0, 80.0, 170.0, 230.0],
            level,
            Some(toward),
            Some(SharedWhy::SideNotSaid),
        ),
        // the two tall walls are one bend above, and no two neighbours below
        (
            &[0.0, 80.0, 170.0, 230.0],
            &[8.0, 5.0],
            None,
            Some(SharedWhy::OnItself),
        ),
        (
            &[0.0, 80.0, 170.0, 230.0],
            &[8.0, 5.0, 8.0, 8.0],
            Some(Thicken::Out(mm(0.5))),
            Some(SharedWhy::SideNotSaid),
        ),
    ] {
        let sheet = fan(at, high);
        let hows = how.map_or_else(|| ways(0.5).map(|(h, _)| h).to_vec(), |h| vec![h]);
        for how in hows {
            // a cross to both sides alike is two sheets that cross
            if right == Some(SharedWhy::SideNotSaid) && matches!(how, Thicken::Both { .. }) {
                continue;
            }
            assert_eq!(why(&sheet, how), right, "{at:?} {high:?} {how:?}");
        }
    }
}

/// A wall that twists from 80 degrees at its foot to 125 at its top: the foot pairs it with the first
/// wall, 140 degrees in all against 220, and the top with the third, 175 against 185.
#[test]
fn a_twisted_wall_that_pairs_two_ways_is_not_clear() {
    let ([a, b], [c, d], high) = (dir(80.0), dir(125.0), 8.0);
    let twisted = flat([
        [0.0; 3],
        [12.0 * a, 12.0 * b, 0.0],
        [0.0, 0.0, high],
        [12.0 * c, 12.0 * d, high],
    ]);
    let walls = [(0.0, 20.0), (170.0, 12.0), (230.0, 14.0)].map(|w| standing(w, high));
    for order in orders(4) {
        let all = order.iter().map(|&i| walls.get(i).unwrap_or(&twisted));
        let sheet = stitched(&all.cloned().collect::<Vec<_>>());
        for (how, _) in ways(0.5) {
            assert_eq!(why(&sheet, how), Some(SharedWhy::Unclear), "{order:?}");
        }
    }
}

/// A wall `half` to each side of its sheet with a square end at the line, in two halves.
fn stands((deg, long): Wall, half: f64) -> [Vec<P>; 2] {
    let (d, n) = (dir(deg), dir(deg + 90.0));
    let at = |along: f64, up: f64| [d[0] * along + n[0] * up, d[1] * along + n[1] * up];
    [[-half, 0.0], [0.0, half]]
        .map(|[lo, hi]| vec![at(0.0, lo), at(long, lo), at(long, hi), at(0.0, hi)])
}

/// Three and five walls on one line, none running on: each with a square end on the line, but the two
/// more than a half turn apart, which are a bend. The section is by hand, in every order.
#[test]
fn an_odd_number_of_walls_stand_on_their_line() {
    let high = 8.0;
    for (at, bend) in [
        (&[0.0, 120.0, 240.0][..], None),
        (&[0.0, 100.0, 220.0], None),
        (&[0.0, 70.0, 140.0, 215.0, 290.0], None),
        (&[0.0, 80.0, 170.0], Some([2, 0])),
        (&[0.0, 30.0, 75.0], Some([2, 0])),
        (&[0.0, 40.0, 85.0, 120.0, 165.0], Some([4, 0])),
    ] {
        let walls: Vec<Wall> = (at.iter().zip([12.0, 15.0, 13.0, 14.0, 11.0]))
            .map(|(&a, long)| (a, long))
            .collect();
        let n = walls.len();
        for half in [0.25, 1.0] {
            let mut figures: Vec<[Vec<P>; 2]> = Vec::new();
            for (k, &w) in walls.iter().enumerate() {
                if bend.is_none_or(|b| !b.contains(&k)) {
                    figures.push(stands(w, half));
                }
            }
            figures.extend(bend.map(|b| mitred(&walls, b, [-half, half])));
            let right = high * joined(&figures, None);
            if at == [0.0, 120.0, 240.0] {
                let by_hand = high * (2.0 * half * 40.0 - half * half * 3f64.sqrt());
                assert!((right - by_hand).abs() < 1e-9, "{right} {by_hand}");
            }
            let all = orders(n);
            // every order of three, a few of five
            for order in all.iter().step_by(all.len().div_ceil(6)) {
                let sheet = sheet(&walls, order, high);
                for proofs in BOTH {
                    let name = format!("{at:?} {half} {order:?} {proofs:?}");
                    let done = made(&sheet, both(half), proofs)
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    let b = &done.body;
                    let report = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
                    assert!(report.is_clean(), "{name}: {report:?}");
                    assert_eq!((report.class, solid_shells(b)), (Class::Solid, 1), "{name}");
                    let got = vol(b);
                    assert!((got - right).abs() < 1e-7, "{name}: {got} for {right}");
                }
            }
        }
    }
}

/// The three walls of the issue (scx#1410), 40 x 20, as spline copies of their planes: the volume of
/// the flat ones, 2400 - 5 √3 for 1 thick, in every order.
#[test]
fn three_walls_as_spline_copies_have_the_flat_ones_volume() {
    let walls: [Wall; 3] = [(0.0, 40.0), (120.0, 40.0), (240.0, 40.0)];
    let right = 20.0 * joined(&walls.map(|w| stands(w, 0.5)), None);
    let by_hand = 2400.0 - 5.0 * 3f64.sqrt();
    assert!((right - by_hand).abs() < 1e-9, "{right} {by_hand}");
    for order in orders(3) {
        let flat = sheet(&walls, &order, 20.0);
        let copies: Vec<Brep> = order
            .iter()
            .map(|&i| splined(&standing(walls[i], 20.0)))
            .collect();
        let copies = stitched(&copies);
        assert!(
            copies
                .faces()
                .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
        );
        for (name, sheet) in [("flat", &flat), ("copies", &copies)] {
            let found = wrong(&format!("{name} {order:?}"), sheet, both(0.5), right, 1);
            assert!(found.is_empty(), "{found:#?}");
        }
    }
}

/// Two neighbours just under a half turn apart stand on the line, just over they are a bend: down to
/// 0.6 degrees either way.
#[test]
fn neighbours_just_under_and_just_over_a_half_turn() {
    for off in [5.0, 1.0, 0.6] {
        for (far, bend) in [(180.0 - off, false), (180.0 + off, true)] {
            // the first and the last are `far` apart, the second is on the other side
            let walls: [Wall; 3] = [(0.0, 12.0), (180.0 - far / 2.0, 15.0), (360.0 - far, 13.0)];
            let figures: Vec<[Vec<P>; 2]> = if bend {
                vec![mitred(&walls, [2, 0], [-0.5, 0.5]), stands(walls[1], 0.5)]
            } else {
                walls.map(|w| stands(w, 0.5)).to_vec()
            };
            let right = 8.0 * joined(&figures, None);
            for order in orders(3) {
                let sheet = sheet(&walls, &order, 8.0);
                let found = wrong(&format!("{far} {order:?}"), &sheet, both(0.5), right, 1);
                assert!(found.is_empty(), "{found:#?}");
            }
        }
    }
}

/// One bend joins the walls of another edge: below, the walls at 0 and 100 degrees are more than a
/// half turn apart, and above, beside a third wall on their other side, they are not. Whichever edge
/// is read first they are a bend at both.
#[test]
fn a_bend_at_one_edge_is_one_at_the_next() {
    let walls: [Wall; 4] = [(0.0, 12.0), (100.0, 15.0), (50.0, 13.0), (230.0, 14.0)];
    let half = 0.5;
    let beside = |k: usize| {
        let bend = mitred(&walls, [0, 1], [-half, half]);
        joined(&[bend, stands(walls[k], half)], None)
    };
    let right = 5.0 * beside(2) + 5.0 * beside(3);
    let between = |k: usize, [lo, hi]: [f64; 2]| {
        let [x, y] = dir(walls[k].0);
        let long = walls[k].1;
        rect(
            [0.0, 0.0, lo],
            [x * long, y * long, 0.0],
            [0.0, 0.0, hi - lo],
        )
    };
    let all = [
        between(0, [0.0, 10.0]),
        between(1, [0.0, 10.0]),
        between(2, [0.0, 5.0]),
        between(3, [5.0, 10.0]),
    ];
    for order in orders(4) {
        let sheet = stitched(&order.iter().map(|&i| all[i].clone()).collect::<Vec<_>>());
        assert_eq!(sheet.edges().filter(|e| e.fins().len() == 3).count(), 2);
        let done = made(&sheet, both(half), BOTH[1]).unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        let b = &done.body;
        let report = with(BOTH[1], |cx| check(b, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{order:?}: {report:?}");
        let got = vol(b);
        assert!((got - right).abs() < 1e-7, "{order:?}: {got} for {right}");
    }
}

/// Four walls below and three above, two of them one part by the bends below: the bend with one
/// wall that ends lower has its mitre as far as that goes, and is not taken apart again.
#[test]
fn four_walls_below_three_have_a_mitre_up_to_the_lower_one() {
    let high = [8.0, 5.0, 8.0, 8.0];
    let walls: [Wall; 4] = [(0.0, 12.0), (80.0, 12.0), (170.0, 12.0), (230.0, 12.0)];
    let half = 0.5;
    let above = joined(
        &[
            mitred(&walls, [2, 3], [-half, half]),
            stands(walls[0], half),
        ],
        None,
    );
    let right = 5.0 * section(&walls, &[[0, 1], [2, 3]], [-half, half]) + 3.0 * above;
    for order in orders(4) {
        let all: Vec<Brep> = order.iter().map(|&i| standing(walls[i], high[i])).collect();
        let found = wrong(&format!("{order:?}"), &stitched(&all), both(half), right, 1);
        assert!(found.is_empty(), "{found:#?}");
    }
}

/// Two of three walls go on higher than the third: they are one part above it, so a bend beside it too.
#[test]
fn two_of_three_walls_go_on_higher() {
    let walls: [Wall; 3] = [(0.0, 12.0), (120.0, 15.0), (240.0, 13.0)];
    let half = 0.5;
    let mitre = |pair| mitred(&walls, pair, [-half, half]);
    let low = joined(&[mitre([0, 1]), stands(walls[2], half)], None);
    let right = 6.0 * low + 4.0 * joined(&[mitre([0, 1])], None);
    // the bend is 27 long and 1 wide, and takes sqrt(3) / 4 of the third wall's 13
    let by_hand = 10.0 * 27.0 + 6.0 * (13.0 - 3f64.sqrt() / 4.0);
    assert!((right - by_hand).abs() < 1e-9, "{right} {by_hand}");
    for order in orders(3) {
        let high = [10.0, 10.0, 6.0];
        let all: Vec<Brep> = order.iter().map(|&i| standing(walls[i], high[i])).collect();
        let sheet = stitched(&all);
        for proofs in BOTH {
            let done =
                made(&sheet, both(half), proofs).unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
            let b = &done.body;
            let report = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
            assert!(report.is_clean(), "{order:?}: {report:?}");
            let got = vol(b);
            assert!((got - right).abs() < 1e-7, "{order:?}: {got} for {right}");
        }
    }
}

/// Two walls of different heights on one line (scx#3623): a mitre as far as both go, and the square end
/// of the higher one above.
#[test]
fn two_walls_of_different_heights_have_a_mitre_and_a_square_end() {
    for (deg, order) in [
        (90.0, [0, 1]),
        (90.0, [1, 0]),
        (60.0, [0, 1]),
        (130.0, [1, 0]),
    ] {
        let walls: [Wall; 2] = [(0.0, 20.0), (deg, 15.0)];
        let high = [10.0, 6.0];
        let all: Vec<Brep> = order.iter().map(|&i| standing(walls[i], high[i])).collect();
        let sheet = stitched(&all);
        // the walls' solids to the side inside the bend and to the other
        let want = |[lo, hi]: [f64; 2]| {
            6.0 * section(&walls, &[[0, 1]], [lo, hi]) + 4.0 * 20.0 * (hi - lo)
        };
        let [inside, outside] = [want([0.0, 1.0]), want([-1.0, 0.0])];
        if deg == 90.0 {
            assert!((inside - 284.0).abs() < 1e-9 && (outside - 296.0).abs() < 1e-9);
        }
        let name = format!("{deg} {order:?}");
        let both = wrong(&name, &sheet, both(0.5), want([-0.5, 0.5]), 1);
        assert!(both.is_empty(), "{both:#?}");
        // which side is out is the stitched sheet's to say
        let read = |out: f64, inner: f64| {
            let mut found = wrong(&name, &sheet, Thicken::Out(mm(1.0)), out, 1);
            found.extend(wrong(&name, &sheet, Thicken::In(mm(1.0)), inner, 1));
            found
        };
        let (one, other) = (read(inside, outside), read(outside, inside));
        assert!(one.is_empty() || other.is_empty(), "{one:#?} {other:#?}");
    }
}

/// Two floors side by side, an upright wall on each long edge of the second (scx#3623): each bend ends
/// where the first floor carries the second one on. Half each way every wall is its area times the
/// thickness.
#[test]
fn a_floor_that_goes_on_past_its_walls_in_another_floor() {
    let floor = |x: f64| rect([x, 0.0, 0.0], [50.0, 0.0, 0.0], [0.0, 50.0, 0.0]);
    let wall = |y: f64| rect([50.0, y, 0.0], [50.0, 0.0, 0.0], [0.0, 0.0, 20.0]);
    let all = [floor(0.0), floor(50.0), wall(0.0), wall(50.0)];
    for order in orders(4) {
        let sheet = stitched(&order.iter().map(|&i| all[i].clone()).collect::<Vec<_>>());
        let found = wrong(&format!("{order:?}"), &sheet, both(1.0), 14_000.0, 1);
        assert!(found.is_empty(), "{found:#?}");
    }
    // to one side: the walls stand on the floor's middle plane, so the side they are on has the
    // floor's 100 x 50 and, above it, two walls 19 high; the other has mitres outside them
    let sheet = stitched(&all);
    let inside = 1.0 * (5000.0 + 2.0 * 19.0 * 50.0);
    let outside = 1.0 * (5000.0 + 2.0 * 21.0 * 50.0);
    let read = |out: f64, inner: f64| {
        let mut found = wrong("out", &sheet, Thicken::Out(mm(1.0)), out, 1);
        found.extend(wrong("in", &sheet, Thicken::In(mm(1.0)), inner, 1));
        found
    };
    let (one, other) = (read(inside, outside), read(outside, inside));
    assert!(one.is_empty() || other.is_empty(), "{one:#?} {other:#?}");
}

/// Two walls that are uneven at both ends of their bend: the one past the other at both, or each at
/// one. Along the line they have the mitre where both are and a square end where one is alone.
#[test]
fn walls_uneven_at_both_ends_of_their_bend() {
    // where on the line each wall is
    let along = [
        [[0.0, 10.0], [2.0, 8.0]],
        [[2.0, 8.0], [0.0, 10.0]],
        [[0.0, 10.0], [4.0, 14.0]],
    ];
    for deg in [90.0, 60.0, 130.0] {
        let walls: [Wall; 2] = [(0.0, 20.0), (deg, 15.0)];
        for [a, b] in along {
            let all: Vec<Brep> = (walls.iter().zip([a, b]))
                .map(|(&(d, long), [from, to])| {
                    let [x, y] = dir(d);
                    rect(
                        [0.0, 0.0, from],
                        [x * long, y * long, 0.0],
                        [0.0, 0.0, to - from],
                    )
                })
                .collect();
            let sheet = stitched(&all);
            let shared = f64::min(a[1], b[1]) - f64::max(a[0], b[0]);
            let want = |[lo, hi]: [f64; 2]| {
                let alone = (a[1] - a[0] - shared) * 20.0 + (b[1] - b[0] - shared) * 15.0;
                shared * section(&walls, &[[0, 1]], [lo, hi]) + alone * (hi - lo)
            };
            let name = format!("{deg} {a:?} {b:?}");
            let mut found = wrong(&name, &sheet, both(0.5), want([-0.5, 0.5]), 1);
            let [inside, outside] = [want([0.0, 1.0]), want([-1.0, 0.0])];
            let read = |out: f64, inner: f64| {
                let mut found = wrong(&name, &sheet, Thicken::Out(mm(1.0)), out, 1);
                found.extend(wrong(&name, &sheet, Thicken::In(mm(1.0)), inner, 1));
                found
            };
            let (one, other) = (read(inside, outside), read(outside, inside));
            if !one.is_empty() && !other.is_empty() {
                found.extend(one);
                found.extend(other);
            }
            assert!(found.is_empty(), "{found:#?}");
        }
    }
}

/// The lower wall's top rises from the bend, 6 high there and 9 at its end, 15 off. Inside the bend the
/// two slabs share the corner, 1 x 1 and 6.1 high in the mean: 200 + 112.5 - 6.1. Outside, each
/// wall runs on to the mitre under the top's line: a strip `h` wide at `h` off, of `6 h - h² / 10`,
/// which is 3 - 1 / 30 a wall.
#[test]
fn a_lower_wall_with_a_sloped_top() {
    let sloped = with_cx(|cx| {
        let outline = polygon(&[[0.0, 0.0], [15.0, 0.0], [15.0, 9.0], [0.0, 6.0]]);
        let r = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        scx_make::sheet(&[r], &on, cx).unwrap().body
    });
    let sheet = stitched(&[standing((0.0, 20.0), 10.0), sloped]);
    let inside = 200.0 + 112.5 - 6.1;
    let outside = 200.0 + 112.5 + 2.0 * (3.0 - 1.0 / 30.0);
    let read = |out: f64, inner: f64| {
        let mut found = wrong("sloped", &sheet, Thicken::Out(mm(1.0)), out, 1);
        found.extend(wrong("sloped", &sheet, Thicken::In(mm(1.0)), inner, 1));
        found
    };
    let (one, other) = (read(inside, outside), read(outside, inside));
    assert!(one.is_empty() || other.is_empty(), "{one:#?} {other:#?}");
}

/// Four walls round a square of 20, 6 high, the first `high` at its ends.
fn ring(high: [f64; 2]) -> Brep {
    let wall = |at: [f64; 3], u: [f64; 3]| rect(at, u, [0.0, 0.0, 6.0]);
    let first = with_cx(|cx| {
        let outline = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, high[1]], [0.0, high[0]]]);
        let r = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::sheet(&[r], &on, cx).unwrap().body
    });
    stitched(&[
        first,
        wall([20.0, 0.0, 0.0], [0.0, 20.0, 0.0]),
        wall([20.0, 20.0, 0.0], [-20.0, 0.0, 0.0]),
        wall([0.0, 20.0, 0.0], [0.0, -20.0, 0.0]),
    ])
}

/// A ring of walls, one of them 10 high: its two uneven bends part it from the rest. Up to 6 the ring's
/// own section, 76 inside and 84 outside; above, 20 of the one wall.
#[test]
fn a_ring_with_one_higher_wall_is_built() {
    let sheet = ring([10.0; 2]);
    let mut found = wrong("both", &sheet, both(0.5), 6.0 * 80.0 + 80.0, 1);
    let [inside, outside] = [6.0 * 76.0 + 80.0, 6.0 * 84.0 + 80.0];
    let read = |out: f64, inner: f64| {
        let mut found = wrong("out", &sheet, Thicken::Out(mm(1.0)), out, 1);
        found.extend(wrong("in", &sheet, Thicken::In(mm(1.0)), inner, 1));
        found
    };
    let (one, other) = (read(inside, outside), read(outside, inside));
    if !one.is_empty() && !other.is_empty() {
        found.extend(one);
        found.extend(other);
    }
    assert!(found.is_empty(), "{found:#?}");
}

/// The first wall's top falls to the others' on its way round, so one bend alone is uneven, and its two
/// walls hang together round the ring: refused at the bend's end.
#[test]
fn a_ring_with_one_uneven_bend_is_refused_at_its_corner() {
    let sheet = ring([6.0, 10.0]);
    for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(0.5)] {
        for proofs in BOTH {
            let made = made(&sheet, how, proofs);
            let Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Corner {
                vertex,
            }))) = made
            else {
                panic!("{how:?} {proofs:?}: {:?}", made.map(|m| vol(&m.body)));
            };
            let at = sheet.vertex(vertex).unwrap().point();
            assert!(at.distance(Point3::new(20.0, 0.0, 6.0)) < 1e-9, "{at:?}");
        }
    }
}

/// The lower wall is shorter than the higher one is thick: its end would be inside the higher one's, or
/// that one's square end stand out past it. Refused at the bend's end; 3 long it is built.
#[test]
fn a_wall_shorter_than_the_other_is_thick_is_refused_at_the_corner() {
    for deg in [60.0, 90.0, 130.0] {
        let sheet =
            |long: f64| stitched(&[standing((0.0, 20.0), 10.0), standing((deg, long), 6.0)]);
        for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(1.0)] {
            for proofs in BOTH {
                let short = made(&sheet(0.9), how, proofs);
                let corner = matches!(
                    short,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                        SheetWhy::Corner { .. }
                    )))
                );
                assert!(corner, "{deg} {how:?}: {:?}", short.map(|m| vol(&m.body)));
                made(&sheet(3.0), how, proofs).unwrap_or_else(|e| panic!("{deg} {how:?}: {e:?}"));
            }
        }
    }
}

/// A caller's meter reads what the parts took, however the thicken ends, and a grant that is too small
/// ends it by name: never as the refusal of the corner.
#[test]
fn an_uneven_bend_tells_its_work_and_ends_with_its_grant() {
    let sheet = stitched(&[standing((0.0, 20.0), 10.0), standing((60.0, 15.0), 6.0)]);
    let how = Thicken::Out(mm(1.0));
    let (whole, told) = granted(&sheet, how, u64::MAX);
    let whole = vol(&whole.unwrap().body);
    let mut ended = 0;
    for part in 0..=40 {
        let grant = told * part / 40;
        let (made, spent) = granted(&sheet, how, grant);
        match made {
            Ok(done) => assert!((vol(&done.body) - whole).abs() < 1e-9, "{grant}"),
            Err(e) if e.kind() == ErrorKind::Exhausted => ended += 1,
            Err(e) => panic!("{grant} of {told}: {e:?}"),
        }
        assert!(spent <= grant + told / 10, "{grant} of {told}: {spent}");
        assert!(part < 20 || spent > told / 10, "{grant} of {told}: {spent}");
    }
    assert!(ended > 20, "{ended}");
}

/// A rim that leaves the bend's end just under, at and just over the half degree up to which it runs on
/// along the line, on the wall that ends or on the one that goes on. The cut gives the other wall a rim at
/// the same angle, which may read on the other side of that limit: the thicken ends all the same.
#[test]
fn a_rim_at_the_limit_of_running_on_ends() {
    let half = 0.5_f64.to_radians();
    let wall = |outline: &[P], y: [f64; 3], normal: [f64; 3]| {
        with_cx(|cx| {
            let r = Region::new(polygon(outline), vec![], cx.doc.resolution()).unwrap();
            scx_make::sheet(&[r], &frame([0.0; 3], normal, y), cx)
                .unwrap()
                .body
        })
    };
    let mut seen = Vec::new();
    for off in [
        -1e-3, -1e-9, -1e-13, -1e-15, -2e-16, 0.0, 2e-16, 1e-15, 1e-13, 1e-9, 1e-3,
    ] {
        let lean = 3.0 * tan(half + off);
        // up from 6 to 9, `lean` off the line there
        let leaning = |long: f64| {
            [
                [0.0, 0.0],
                [long, 0.0],
                [long, 9.0],
                [lean, 9.0],
                [0.0, 6.0],
            ]
        };
        let plain = |long: f64, high: f64| [[0.0, 0.0], [long, 0.0], [long, high], [0.0, high]];
        let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        for (name, a, b) in [
            ("ends", plain(20.0, 10.0).to_vec(), leaning(15.0).to_vec()),
            ("goes on", leaning(20.0).to_vec(), plain(15.0, 6.0).to_vec()),
        ] {
            let sheet = stitched(&[wall(&a, x, [0.0, -1.0, 0.0]), wall(&b, y, [1.0, 0.0, 0.0])]);
            let flat = area(&a) + area(&b);
            for proofs in BOTH {
                let got = match made(&sheet, both(0.01), proofs) {
                    Ok(done) => {
                        let b = &done.body;
                        let report = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
                        assert!(report.is_clean(), "{name} {off}: {report:?}");
                        let v = vol(&done.body);
                        // the mitre and the square ends take or add less than the wall squared
                        assert!((v - 0.02 * flat).abs() < 0.01, "{name} {off}: {v} {flat}");
                        "built"
                    }
                    Err(OffsetError::Unsupported(_)) => "refused",
                    Err(e) => panic!("{name} {off}: {e:?}"),
                };
                seen.push((name, off, got));
            }
        }
    }
    for (name, off, got) in seen {
        // clear of the limit it is an uneven bend with a slanted rim, or no such bend: then the wall that
        // goes on is a bend with a sloped top, and one that ends up to the line's own direction is none
        if off.abs() >= 1e-9 {
            let built = name == "goes on" || off > 0.0;
            assert_eq!(got == "built", built, "{name} {off}");
        }
    }
}

/// One bent face that comes back to its own edge like a drop, and a wall standing on that edge: the face is
/// there twice. It is one part with itself, and alone its crease isn't built, so neither is this.
#[test]
fn a_drop_with_a_wall_on_its_edge_is_refused_by_name() {
    let ring = [[0.0, 0.0], [20.0, 30.0], [-20.0, 30.0], [0.0, 0.0]];
    let points = ring.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 10.0]]);
    let drop = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points.collect()).unwrap(),
        None,
    )
    .unwrap();
    let drop = with_cx(|cx| scx_make::nurbs_sheet(drop.clone(), None, cx).unwrap().body);
    let sheet = stitched(&[drop, standing((270.0, 15.0), 10.0)]);
    let three = sheet.edges().filter(|e| e.fins().len() == 3).count();
    assert_eq!((three, sheet.faces().len()), (1, 2));
    for how in [Thicken::Out(mm(0.5)), Thicken::In(mm(0.5)), both(0.5)] {
        for proofs in BOTH {
            match made(&sheet, how, proofs) {
                Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                    SheetWhy::Crease { .. } | SheetWhy::Shared { .. },
                ))) => {}
                other => panic!("{how:?} {proofs:?}: {:?}", other.map(|m| vol(&m.body))),
            }
        }
    }
}

/// An upright wall over `outline` (off the z axis, and up), at `deg`.
pub fn cut_wall(deg: f64, outline: &[P], holes: Vec<Vec<Segment>>) -> Brep {
    let [x, y] = dir(deg);
    with_cx(|cx| {
        let r = Region::new(polygon(outline), holes, cx.doc.resolution()).unwrap();
        let on = frame([0.0; 3], [y, -x, 0.0], [x, y, 0.0]);
        scx_make::sheet(&[r], &on, cx).unwrap().body
    })
}

/// Whether `sheet` is refused at a corner, with proofs and without.
pub fn cornered(sheet: &Brep, how: Thicken) -> bool {
    BOTH.iter().all(|&proofs| {
        matches!(
            made(sheet, how, proofs),
            Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                SheetWhy::Corner { .. }
            )))
        )
    })
}

/// `sheet` to both sides alike and to one, by 1 in all, against the volume `want` gives for a wall
/// between two distances from the sheet, inside the bend positive.
fn both_ways(name: &str, sheet: &Brep, want: impl Fn([f64; 2]) -> f64) -> Vec<String> {
    let mut found = wrong(name, sheet, both(0.5), want([-0.5, 0.5]), 1);
    found.extend(one_sided(name, sheet, [[0.0, 1.0], [-1.0, 0.0]].map(want)));
    found
}

/// [`wrong`] for 1 to each side, `inside` the bend and `outside`, whichever way the sheet's front is.
pub fn one_sided(name: &str, sheet: &Brep, [inside, outside]: [f64; 2]) -> Vec<String> {
    let read = |out: f64, inner: f64| {
        let mut found = wrong(name, sheet, Thicken::Out(mm(1.0)), out, 1);
        found.extend(wrong(name, sheet, Thicken::In(mm(1.0)), inner, 1));
        found
    };
    let (one, other) = (read(inside, outside), read(outside, inside));
    if one.is_empty() || other.is_empty() {
        return Vec::new();
    }
    [one, other].concat()
}

/// The volume of the walls [`gusset`] makes: at each height the higher wall with its square end, and
/// the bend with its mitre as far off the line as the falling top is there.
fn gusset_volume(deg: f64, long: f64, [lo, hi]: [f64; 2]) -> f64 {
    let walls: [Wall; 2] = [(0.0, 20.0), (deg, 40.0)];
    let slab = |deg: f64, from: f64, to: f64, [lo, hi]: [f64; 2], turn: f64| -> Vec<P> {
        let (d, n) = (dir(deg), dir(deg + 90.0 * turn));
        let at = |s: f64, t: f64| [d[0] * s + n[0] * t, d[1] * s + n[1] * t];
        let mut p = vec![at(from, lo), at(to, lo), at(to, hi), at(from, hi)];
        if area(&p) < 0.0 {
            p.reverse();
        }
        p
    };
    let at = |z: f64| {
        let far = long * (1.0 - z / 6.0);
        let mut pieces: Vec<Vec<P>> = Vec::new();
        if z < 10.0 {
            pieces.push(slab(0.0, 0.0, 20.0, [lo, hi], 1.0));
        }
        let whole = mitred(&walls, [0, 1], [lo, hi]);
        let mut near = |k: usize, deg: f64, turn: f64| {
            let p = shared(&whole[k], &slab(deg, -9.0, far, [lo - 1.0, hi + 1.0], turn));
            if p.len() > 2 && area(&p).abs() > 1e-14 {
                pieces.push(p);
            }
        };
        near(0, 0.0, 1.0);
        near(1, deg, -1.0);
        union_area(&pieces)
    };
    simpson(&at, [0.0, 12.0], 1e-10)
}

/// The integral of `f`, halved where Simpson's rule on the halves differs by more than `within`.
fn simpson(f: &impl Fn(f64) -> f64, [a, b]: [f64; 2], within: f64) -> f64 {
    let rule = |a: f64, b: f64| (b - a) / 6.0 * (f(a) + 4.0 * f((a + b) / 2.0) + f(b));
    let m = (a + b) / 2.0;
    let halves = rule(a, m) + rule(m, b);
    // not on the first few: a corner may lie so that they agree by chance
    if b - a < 1e-9 || (b - a < 0.1 && (halves - rule(a, b)).abs() <= within * (b - a)) {
        halves
    } else {
        simpson(f, [a, m], within) + simpson(f, [m, b], within)
    }
}

/// The area of the union of convex figures, by what every choice of them shares.
fn union_area(p: &[Vec<P>]) -> f64 {
    let mut sum = 0.0;
    for of in 1_u32..(1 << p.len()) {
        let mut some = (0..p.len()).filter(|k| of >> k & 1 == 1);
        let mut left = p[some.next().unwrap()].clone();
        for k in some {
            left = if left.len() > 2 {
                shared(&left, &p[k])
            } else {
                vec![]
            };
        }
        if left.len() > 2 {
            let sign = if of.count_ones() % 2 == 1 { 1.0 } else { -1.0 };
            sum += sign * area(&left);
        }
    }
    sum
}

/// The lower wall is a triangle, 6 high at the bend and nothing `long` off it.
fn gusset(deg: f64, long: f64) -> Brep {
    let fall = cut_wall(deg, &[[0.0, 0.0], [long, 0.0], [0.0, 6.0]], vec![]);
    stitched(&[standing((0.0, 20.0), 10.0), fall])
}

/// A lower wall whose top falls from the bend to nothing. At a right angle by hand: inside, 200 + 18 less
/// the 5.5 they share; outside, 200 + 18 and twice 3 + 1/6 at the mitre.
#[test]
fn a_gusset_beside_a_higher_wall() {
    let right = |w| gusset_volume(90.0, 6.0, w);
    assert!((right([0.0, 1.0]) - 212.5).abs() < 1e-8);
    assert!((right([-1.0, 0.0]) - (218.0 + 19.0 / 3.0)).abs() < 1e-8);
    let mut found = Vec::new();
    for deg in [90.0, 130.0] {
        let read = both_ways(&format!("{deg}"), &gusset(deg, 6.0), |w| {
            match (deg == 90.0, w) {
                (true, [0.0, _]) => 212.5,
                (true, [_, 0.0]) => 218.0 + 19.0 / 3.0,
                _ => gusset_volume(deg, 6.0, w),
            }
        });
        found.extend(read);
    }
    // sharp: both sides alike and the outside are built, the inside would leave a gap over the falling top
    let sharp = gusset(60.0, 6.0);
    let want = gusset_volume(60.0, 6.0, [-0.5, 0.5]);
    found.extend(wrong("60", &sharp, both(0.5), want, 1));
    let ways = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))];
    let (refused, built): (Vec<_>, Vec<_>) =
        ways.into_iter().partition(|&how| cornered(&sharp, how));
    assert_eq!((refused.len(), built.len()), (1, 1), "{built:?}");
    let outside = gusset_volume(60.0, 6.0, [-1.0, 0.0]);
    found.extend(wrong("60 outside", &sharp, built[0], outside, 1));
    assert!(found.is_empty(), "{found:#?}");
}

/// A top that falls 4 for each 1 off the bend. Outside, the mitre rises above the bend's end by 4 times the
/// thickness, as that of two such tops alike does.
#[test]
fn a_steep_gusset_has_the_mitre_of_two_alike() {
    let sheet = gusset(90.0, 1.5);
    let wants = [([0.0, 0.5], 101.0), ([-0.5, 0.0], 100.0 + 2.25 + 5.0 / 3.0)];
    for (w, by_hand) in wants {
        assert!(
            (gusset_volume(90.0, 1.5, w) - by_hand).abs() < 1e-8,
            "{w:?}"
        );
    }
    let [inside, outside] = wants.map(|w| w.1);
    let ways = [Thicken::Out(mm(0.5)), Thicken::In(mm(0.5))];
    let read = |right: [f64; 2]| -> Vec<String> {
        let each = ways.iter().zip(right);
        each.flat_map(|(&how, right)| wrong("steep", &sheet, how, right, 1))
            .collect()
    };
    let (one, other) = (read([inside, outside]), read([outside, inside]));
    assert!(one.is_empty() || other.is_empty(), "{one:#?} {other:#?}");
    // a wall 7 high, so that what rises past it shows, and the bend of two tops alike
    let fall = |deg| cut_wall(deg, &[[0.0, 0.0], [1.5, 0.0], [0.0, 6.0]], vec![]);
    let lower = stitched(&[standing((0.0, 20.0), 7.0), fall(90.0)]);
    let alike = stitched(&[fall(0.0), fall(90.0)]);
    let mut tops = ways.map(|how| {
        [&lower, &alike].map(|sheet| {
            let made = made(sheet, how, BOTH[0]).unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
            made.body.bounding_box().unwrap().z_max()
        })
    });
    tops.sort_by(|a, b| a[1].total_cmp(&b[1]));
    for (got, want) in tops.as_flattened().iter().zip([7.0, 6.0, 8.0, 8.0]) {
        assert!((got - want).abs() < 1e-4, "{tops:?}");
    }
}

/// The lower wall bends on by 60 degrees at its far end (clear-3's case): the bend's own solid must not reach
/// through the third wall there. Inside by hand: 6 (45 - 1 - cot 30) + 80.
#[test]
fn a_lower_wall_that_bends_on_sharply() {
    let third = rect([0.0, 15.0, 0.0], [75f64.sqrt(), -5.0, 0.0], [0.0, 0.0, 6.0]);
    let sheet = stitched(&[
        standing((0.0, 20.0), 10.0),
        standing((90.0, 15.0), 6.0),
        third,
    ]);
    let found = both_ways("on", &sheet, |[lo, hi]| {
        // a mitre takes `t^2` times the half angle's cotangent off the walls inside and adds it
        // outside: 1 at the first bend and the root of 3 at the second
        let mitres = (hi * hi - lo * lo) * (1.0 + 3f64.sqrt());
        6.0 * (45.0 * (hi - lo) - mitres) + 80.0 * (hi - lo)
    });
    assert!(found.is_empty(), "{found:#?}");
}

/// A curved lower wall: with the same wall to both sides it is built, else refused, as the higher wall's
/// square end would stand out behind it.
#[test]
fn a_curved_lower_wall_is_built_to_both_sides_alike() {
    let curved = arc(
        [10.0, 0.0, 0.0],
        [0.0, 0.0, -1.0],
        [-1.0, 0.0, 0.0],
        10.0,
        [0.0, FRAC_PI_2],
        6.0,
    );
    let curved = with_cx(|cx| {
        let mut d = curved.edit();
        d.transform(&Affine::translation(Vec3::new(0.0, 0.0, 6.0)), cx.doc)
            .unwrap();
        d.finish(cx.doc).unwrap().0
    });
    let sheet = stitched(&[standing((0.0, 20.0), 10.0), curved]);
    assert_eq!(sheet.edges().filter(|e| e.fins().len() == 2).count(), 1);
    for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))] {
        assert!(cornered(&sheet, how), "{how:?}");
    }
    // The walls' lengths by their thickness, less what the two share inside (the curved one's side is a
    // circle of 9.5 there) and with the mitre's corner outside (one of 10.5).
    let inside = simpson(&|y| 10.0 - (90.25 - y * y).sqrt(), [0.0, 0.5], 1e-12);
    let corner = simpson(&|y| (110.25 - y * y).sqrt() - 10.0, [0.0, 0.5], 1e-12);
    let right = 6.0 * (20.0 + 10.0 * FRAC_PI_2 - inside + corner) + 80.0;
    let found = wrong("curved", &sheet, both(0.5), right, 1);
    assert!(found.is_empty(), "{found:#?}");
}

/// A round hole of radius 1 in the lower wall, its middle `off` the bend: nearer than the wall is thick it is
/// refused, farther off it is a hole.
#[test]
fn a_hole_beside_an_uneven_bend() {
    let sheet = |off: f64, high: f64| {
        let hole = vec![Segment::circle(Point2::new(off, 3.0), 1.0, Sense::Forward)];
        let outline = [[0.0, 0.0], [15.0, 0.0], [15.0, 6.0], [0.0, 6.0]];
        stitched(&[
            standing((0.0, 20.0), high),
            cut_wall(90.0, &outline, vec![hole]),
        ])
    };
    let ways = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(1.0)];
    for how in ways {
        assert!(cornered(&sheet(1.5, 10.0), how), "{how:?}");
    }
    let found = both_ways("hole", &sheet(6.0, 10.0), |[lo, hi]| {
        let walls: [Wall; 2] = [(0.0, 20.0), (90.0, 15.0)];
        6.0 * section(&walls, &[[0, 1]], [lo, hi]) + (80.0 - core::f64::consts::PI) * (hi - lo)
    });
    assert!(found.is_empty(), "{found:#?}");
}

/// The higher wall, 20 by 10, a lower one of 15 by 6 at a right angle to it, and `third` at the far
/// edge of that, `deg` from it on the higher one's side, its top corner at the first of its outline.
fn on_into(deg: f64, third: &[P]) -> [Brep; 3] {
    let [x, y] = dir(deg - 90.0);
    let third = with_cx(|cx| {
        let r = Region::new(polygon(third), vec![], cx.doc.resolution()).unwrap();
        let on = frame([0.0, 15.0, 0.0], [y, -x, 0.0], [x, y, 0.0]);
        scx_make::sheet(&[r], &on, cx).unwrap().body
    });
    [
        standing((0.0, 20.0), 10.0),
        standing((90.0, 15.0), 6.0),
        third,
    ]
}

/// The lower wall bends on into a third one whose top falls from 6 to nothing at 6 off. By hand, with `c`
/// the cotangent of half the second bend's angle: each bend has or lacks 6 times the thickness squared
/// times its cotangent, and the falling top adds `c^2 / 6`. To both sides alike the bends cancel and the
/// falling top adds `c^2 / 24`, with the higher wall and without.
#[test]
fn a_lower_wall_that_bends_on_into_a_falling_one() {
    for (deg, c) in [(90.0, 1.0), (60.0, 3f64.sqrt())] {
        let walls = on_into(deg, &[[0.0, 0.0], [6.0, 0.0], [0.0, 6.0]]);
        let sheet = stitched(&walls);
        assert_eq!(sheet.edges().filter(|e| e.fins().len() == 2).count(), 2);
        let [inside, outside] = [-1.0, 1.0].map(|s| 308.0 + s * 6.0 * (1.0 + c) + c * c / 6.0);
        let found = one_sided("three", &sheet, [inside, outside]);
        assert!(found.is_empty(), "{deg}: {found:#?}");
        let mut found = wrong(
            "two",
            &stitched(&walls[1..]),
            both(0.5),
            108.0 + c * c / 24.0,
            1,
        );
        found.extend(wrong("three", &sheet, both(0.5), 308.0 + c * c / 24.0, 1));
        assert!(found.is_empty(), "{deg}: {found:#?}");
    }
}

/// The third wall is shorter than half the thickness, at 120 degrees: whole, the lower wall's square end would
/// stand out past it, by 6 times a triangle of 0.008.
#[test]
fn a_lower_wall_that_bends_on_into_a_short_one() {
    let walls = on_into(120.0, &[[0.0, 0.0], [0.35, 0.0], [0.35, 6.0], [0.0, 6.0]]);
    let mut found = wrong("two", &stitched(&walls[1..]), both(0.5), 92.1, 1);
    found.extend(wrong("three", &stitched(&walls), both(0.5), 292.1, 1));
    assert!(found.is_empty(), "{found:#?}");
}

/// A wall whose direction at the line swings about the half turn from the wall at 0 degrees: past it
/// between the foot, the middle and the top, where it is not. Square ends would leave a notch there, a
/// mitre would be wrong at the three. Swung by a further 14 degrees it stays on one side, and each wall
/// stands on the line with nothing open round it.
#[test]
fn a_wall_that_passes_the_half_turn_between_its_ends_is_not_clear() {
    let zs = [0.0, 2.5, 7.5, 12.5, 17.5, 20.0];
    let knots = vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0];
    let waved = |by: f64| {
        let far = [-1.05, 3.15, -1.05, -1.05, 3.15, -1.05].map(|y| y + by);
        let rows = (zs.iter().zip(far)).flat_map(|(&z, y)| [[0.0, 0.0, z], [-12.0, y, z]]);
        let s = NurbsSurface::new(
            KnotVector::new(2, knots.clone()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(6, 2, rows.collect()).unwrap(),
            None,
        );
        with_cx(|cx| scx_make::nurbs_sheet(s.unwrap(), None, cx).unwrap().body)
    };
    let flat = [(0.0, 12.0), (90.0, 12.0)].map(|w| standing(w, 20.0));
    for (by, clear) in [(0.0, false), (-3.0, true)] {
        let walls = [&flat[0], &waved(by), &flat[1]].map(Brep::clone);
        for order in orders(3) {
            let sheet = stitched(&order.iter().map(|&i| walls[i].clone()).collect::<Vec<_>>());
            if !clear {
                for half in [0.1, 0.5] {
                    assert_eq!(
                        why(&sheet, both(half)),
                        Some(SharedWhy::Unclear),
                        "{order:?}"
                    );
                }
                continue;
            }
            let b = made(&sheet, both(0.1), BOTH[1]).unwrap().body;
            for z in [2.0, 5.0, 10.0, 15.0, 18.0] {
                for k in 0..90 {
                    let [x, y] = dir(4.0 * f64::from(k) + 0.37).map(|c| 0.097 * c);
                    let p = Point3::new(x, y, z);
                    let at = classify_point(&b, p, &mut Budget::unlimited(), &Stop::new());
                    let PointClass::In(r) = at.unwrap() else {
                        panic!("{order:?} {p:?} is on the body")
                    };
                    assert!(b.region(r).unwrap().is_solid(), "{order:?} {p:?} is open");
                }
            }
        }
    }
}
