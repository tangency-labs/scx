// Written for solidcorex. Apache-2.0.
//! SolidCraft's corner tests on the arc part (`crates/kernel-solidcore/src/curvecorner_tests.rs`
//! at 3ca17ff6e4): a 41⅙ × 21 rectangle and, beside it, the corner a circle of radius 21 about
//! (CX, −21) leaves against the top line it touches (its arc square to the front, a knife edge at
//! the tip), extruded 10. Rounds and chamfers of size 2 meet at its top front corner and at the
//! knife-edge tip; each truth is what the blends take off alone, less what both would take twice,
//! integrated over the corner (midpoint rule, as SolidCraft integrates it; its own formulas).
//! The same part, and these integrals, serve the #851 tests ([`super::knife`]).

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_num::fmath;

use scx_brep::Brep;
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_planar::{Segment, Sense};

use super::{chamfer, extrude_on, fillet, full_clean, p2, p3, vol};

/// The left end of the arc: the rectangle's width.
pub const X0: f64 = 41.0 + 1.0 / 6.0;
/// The arc's axis (and the knife-edge tip's x).
pub const CX: f64 = X0 + 21.0;

/// The arc part, extruded from its outline (SolidCraft's `arc_part`).
pub fn arc_part() -> Brep {
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(0.0, -21.0)),
        Segment::line(p2(0.0, -21.0), p2(X0, -21.0)),
        Segment::arc(p2(CX, -21.0), p2(X0, -21.0), p2(CX, 0.0), Sense::Reversed),
        Segment::line(p2(CX, 0.0), p2(0.0, 0.0)),
    ];
    extrude_on(&Frame::WORLD, outer, vec![], 0.0, 10.0)
}

/// The long front edge's top.
pub fn long() -> Point3 {
    p3(20.0, -21.0, 10.0)
}

/// The arc's top edge, half way round.
pub fn arc_top() -> Point3 {
    p3(
        CX - 21.0 * fmath::cos(FRAC_PI_4),
        -21.0 + 21.0 * fmath::sin(FRAC_PI_4),
        10.0,
    )
}

/// The back edge's top.
pub fn back() -> Point3 {
    p3(30.0, 0.0, 10.0)
}

/// The upright between the front and the arc.
pub fn upright() -> Point3 {
    p3(X0, -21.0, 5.0)
}

/// The upright at the tip (a knife edge).
pub fn tip() -> Point3 {
    p3(CX, 0.0, 5.0)
}

/// The part's material at `(x, y, z)`.
fn in_part(x: f64, y: f64, z: f64) -> bool {
    (0.0..=CX).contains(&x)
        && (-21.0..=0.0).contains(&y)
        && (0.0..=10.0).contains(&z)
        && (x <= X0 || fmath::hypot(x - CX, y + 21.0) >= 21.0)
}

/// What the long edge's round alone takes off about the top front corner of the arc.
pub fn off_long(x: f64, y: f64, z: f64) -> bool {
    in_part(x, y, z) && y < -19.0 && z > 8.0 && fmath::hypot(y + 19.0, z - 8.0) > 2.0
}

/// The upright's ball's x: 2 from the front and 23 from the arc's axis.
fn upright_centre() -> f64 {
    CX - (23.0f64 * 23.0 - 4.0).sqrt()
}

/// What the upright's round alone takes off about the corner.
pub fn off_upright(x: f64, y: f64, z: f64) -> bool {
    let (dx, dy) = (x - upright_centre(), y + 19.0);
    let a = fmath::atan2(dy, dx);
    in_part(x, y, z)
        && a >= -FRAC_PI_2
        && a <= fmath::atan2(-2.0f64, CX - upright_centre())
        && fmath::hypot(dx, dy) > 2.0
}

/// What the arc's top round alone takes off about the corner.
pub fn off_arc(x: f64, y: f64, z: f64) -> bool {
    let rho = fmath::hypot(x - CX, y + 21.0);
    in_part(x, y, z)
        && y >= -21.0
        && rho < 23.0
        && z > 8.0
        && fmath::hypot(rho - 23.0, z - 8.0) > 2.0
}

/// Kept when all three are rounded and the corner with them: within 2 of a ball centre 2 from
/// all three faces (z ≤ 8, y ≥ −19, 23 from the arc's axis), the nearest on a face, an edge or
/// the corner of that region.
fn kept_by_balls(x: f64, y: f64, z: f64) -> bool {
    let c = [upright_centre(), -19.0, 8.0];
    let inside = |q: [f64; 3]| {
        q[2] <= 8.0 + 1e-12
            && q[1] >= -19.0 - 1e-12
            && fmath::hypot(q[0] - CX, q[1] + 21.0) >= 23.0 - 1e-12
    };
    let mut near = vec![
        c,
        [x.min(c[0]), -19.0, 8.0],
        [c[0], -19.0, z.min(8.0)],
        [x, y, 8.0],
        [x, -19.0, z],
    ];
    let (dx, dy) = (x - CX, y + 21.0);
    let d = fmath::hypot(dx, dy);
    if d > 1e-9 {
        let (ux, uy) = (dx / d, dy / d);
        near.push([CX + ux * 23.0, -21.0 + uy * 23.0, z]);
        near.push([CX + ux * 23.0, -21.0 + uy * 23.0, 8.0]);
    }
    let dist = |q: [f64; 3]| {
        (fmath::powi(q[0] - x, 2) + fmath::powi(q[1] - y, 2) + fmath::powi(q[2] - z, 2)).sqrt()
    };
    in_part(x, y, z) && (inside([x, y, z]) || near.iter().any(|q| inside(*q) && dist(*q) <= 2.0))
}

/// What all three rounds and their corner take off about the corner.
pub fn off_all_three(x: f64, y: f64, z: f64) -> bool {
    in_part(x, y, z) && !kept_by_balls(x, y, z)
}

/// Volume of the points of the box about the top front corner of the arc where `f` holds
/// (midpoint rule, steps of 0.02).
pub fn corner_volume(f: impl Fn(f64, f64, f64) -> bool) -> f64 {
    let h = 0.02;
    let (lo, hi) = ([38.0, -21.0, 7.5], [42.5, -17.5, 10.0]);
    let n = |a: f64, b: f64| ((b - a) / h).round() as usize;
    let mut count = 0usize;
    for i in 0..n(lo[0], hi[0]) {
        let x = lo[0] + (i as f64 + 0.5) * h;
        for j in 0..n(lo[1], hi[1]) {
            let y = lo[1] + (j as f64 + 0.5) * h;
            for k in 0..n(lo[2], hi[2]) {
                if f(x, y, lo[2] + (k as f64 + 0.5) * h) {
                    count += 1;
                }
            }
        }
    }
    count as f64 * h * h * h
}

/// What a blend (radius or distance 2) of the edges at `pts` takes off the arc part.
fn removed(round: bool, pts: &[Point3]) -> f64 {
    let body = arc_part();
    let b = if round {
        fillet(&body, pts, 2.0)
    } else {
        chamfer(&body, pts, 2.0)
    }
    .unwrap_or_else(|e| panic!("{pts:?}: {e:?}"));
    full_clean(&b, &format!("{pts:?}"));
    vol(&body) - vol(&b)
}

/// `curvecorner_tests.rs::rounds_meeting_at_a_corner_of_an_arc_wall`. Two or three of the edges
/// at the arc's top front corner rounded together: the strips cut each other in a crease, and
/// with all three a piece of the ball touching the three faces fills the corner. What they take
/// off: each round alone, less what each alone takes in a box about the corner, plus what they
/// take there together. SolidCraft held its display meshes' volumes to 0.03; the exact volumes
/// are held to the same (the midpoint rule's own error).
#[test]
fn rounds_meeting_at_a_corner_of_an_arc_wall() {
    type Off = fn(f64, f64, f64) -> bool;
    let offs: [(Point3, Off); 3] = [
        (long(), off_long),
        (arc_top(), off_arc),
        (upright(), off_upright),
    ];
    let alone: Vec<f64> = offs
        .iter()
        .map(|(p, f)| removed(true, &[*p]) - corner_volume(f))
        .collect();
    for which in [vec![0, 2], vec![0, 1], vec![1, 2], vec![0, 1, 2]] {
        let pts: Vec<Point3> = which.iter().map(|i| offs[*i].0).collect();
        let fs: Vec<Off> = which.iter().map(|i| offs[*i].1).collect();
        let together = if which.len() == 3 {
            corner_volume(off_all_three)
        } else {
            corner_volume(|x, y, z| fs.iter().any(|f| f(x, y, z)))
        };
        let want = which.iter().map(|i| alone[*i]).sum::<f64>() + together;
        let got = removed(true, &pts);
        assert!(
            (got - want).abs() < 0.03,
            "{which:?}: removed {got} vs {want}"
        );
    }
}

/// The ball at the knife-edge tip: 2 below the top line and 23 from the arc's axis.
fn tip_ball() -> (f64, f64) {
    (CX - (23.0f64 * 23.0 - 19.0 * 19.0).sqrt(), -2.0)
}

/// Integral over the cusp between the arc and the top line (midpoint rule, the last cell of
/// each column cut at the top line), from `x0` to the tip.
fn over_cusp(x0: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let (hx, hy) = (0.001, 0.0002);
    let mut sum = 0.0;
    let mut x = x0 + hx / 2.0;
    while x < CX {
        let lo = -21.0 + (441.0 - (x - CX) * (x - CX)).max(0.0).sqrt();
        let n = ((0.0 - lo) / hy).ceil().max(0.0) as usize;
        sum += (0..n)
            .map(|j| {
                let (y0, y1) = (lo + j as f64 * hy, (lo + (j + 1) as f64 * hy).min(0.0));
                f(x, (y0 + y1) * 0.5) * (y1 - y0)
            })
            .sum::<f64>()
            * hx;
        x += hx;
    }
    sum
}

/// Whether the tip's round takes off (x, y), all the way up: the cusp beyond the ball, on the
/// tip's side of its contacts.
fn off_tip(x: f64, y: f64) -> bool {
    let (kx, ky) = tip_ball();
    let a = fmath::atan2(y - ky, x - kx);
    fmath::hypot(x - kx, y - ky) > 2.0 && a >= fmath::atan2(-21.0 - ky, CX - kx) && a <= FRAC_PI_2
}

/// `curvecorner_tests.rs::rounds_meeting_at_a_knife_edge_tip`. The tip's round with the arc's
/// or the back edge's at the top, where all three meet: each alone less what both would take
/// twice, over the tip's corner region the other's (above 8 + √(4 − d²), d across from its
/// ball's path).
#[test]
fn rounds_meeting_at_a_knife_edge_tip() {
    let (kx, _) = tip_ball();
    let tip_alone = removed(true, &[tip()]);
    let arc_d = |x: f64, y: f64| 23.0 - fmath::hypot(x - CX, y + 21.0);
    let back_d = |_: f64, y: f64| y + 2.0;
    for (edge, d) in [
        (arc_top(), &arc_d as &dyn Fn(f64, f64) -> f64),
        (back(), &back_d),
    ] {
        let both = over_cusp(kx - 1.0, |x, y| {
            let d = d(x, y);
            if off_tip(x, y) && d > 0.0 && d < 2.0 {
                2.0 - (4.0 - d * d).sqrt()
            } else {
                0.0
            }
        });
        let want = tip_alone + removed(true, &[edge]) - both;
        let got = removed(true, &[edge, tip()]);
        assert!(
            (got - want).abs() < want * 1e-3,
            "{edge:?}: removed {got} vs {want}"
        );
    }
}

/// `curvecorner_tests.rs::chamfers_meeting_at_a_corner_of_an_arc_wall`. Chamfers of the long
/// top edge and the arc's top edge meeting at the front corner: their planes (the arc's a cone)
/// cut each other. Each alone, less what both take: over the top's corner, 10 − z above both
/// 8 + d (d across from the front face, or from the arc toward its axis).
#[test]
fn chamfers_meeting_at_a_corner_of_an_arc_wall() {
    let both = chamfer_overlap();
    let want = removed(false, &[long()]) + removed(false, &[arc_top()]) - both;
    let got = removed(false, &[long(), arc_top()]);
    assert!((got - want).abs() < want * 1e-3, "removed {got} vs {want}");
}

/// What the long edge's and the arc's chamfers (distance 2) would both take, over the top's
/// corner (midpoint rule, steps of 0.002).
pub fn chamfer_overlap() -> f64 {
    let h = 0.002;
    let mut both = 0.0;
    for i in 0..((44.0 - 36.0) / h) as usize {
        for j in 0..(3.0 / h) as usize {
            let (x, y) = (36.0 + (i as f64 + 0.5) * h, -21.0 + (j as f64 + 0.5) * h);
            let rho = fmath::hypot(x - CX, y + 21.0);
            if in_part(x, y, 9.99) && y < -19.0 && rho < 23.0 {
                both += (2.0 - (y + 21.0).max(rho - 21.0)).max(0.0) * h * h;
            }
        }
    }
    both
}

/// `curvecorner_tests.rs::rounds_together_in_any_order`. Edges rounded together come out the
/// same in any order: a round made first doesn't carry the next one on along its arc into
/// edges nobody selected.
#[test]
fn rounds_together_in_any_order() {
    let body = arc_part();
    for (a, b) in [(upright(), long()), (tip(), arc_top()), (tip(), back())] {
        let v = |x: &[Point3]| {
            let made = fillet(&body, x, 2.0).unwrap_or_else(|e| panic!("{x:?}: {e:?}"));
            full_clean(&made, &format!("{x:?}"));
            vol(&made)
        };
        let (ab, ba) = (v(&[a, b]), v(&[b, a]));
        assert!((ab - ba).abs() < 1e-3, "{a:?} + {b:?}: {ab} vs {ba}");
    }
}

/// The arc part's volume: the rectangle and the corner the circle leaves, 10 high.
pub fn arc_part_volume() -> f64 {
    10.0 * (X0 * 21.0 + 21.0 * 21.0 * (1.0 - PI / 4.0))
}
