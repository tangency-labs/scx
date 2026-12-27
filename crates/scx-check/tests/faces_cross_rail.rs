// Written for solidcorex. Apache-2.0.
//! Row `PF9421`: a rail fitted to nearly its whole allowance.
//!
//! The edge is the line `(10 u, 0, 0)`. The sheet `(10 u, -4 v, v^2 / 2)` holds it. The wall's side
//! along it is `(10 u, 0, 0) + g(u) d`, `d` a unit vector across it and `g` a polynomial that is 0 at every eighth of the edge, where a
//! band's sizing samples it, and [`WEAVE`] at its farthest between two of them. The wall's use
//! states [`GAP`], the sheet's [`EDGE`]: the shares a shelled round's rail stated.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::{Brep, Document, Draft, EdgeId, FaceId};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};

use crate::faces_cross_flat_net::{Sewing, along, clear, crossed, each_place};

const WEAVE: f64 = 4.95e-6;
const GAP: f64 = 9.83e-6;
const EDGE: f64 = 4.85e-6;
/// The pair's allowance: the resolution.
const ALLOWED: f64 = 1e-5;

/// `u (u - 1/8) ... (u - 1)` in Bernstein form, scaled to [`WEAVE`] at its farthest.
fn weave() -> Vec<f64> {
    let mut c = vec![1.0];
    for k in 0..=8 {
        // times `u - r`, `-r` at 0 and `1 - r` at 1
        let (r, n) = (f64::from(k) / 8.0, c.len());
        c = (0..=n)
            .map(|i| {
                let s = i as f64 / n as f64;
                let below = if i > 0 { c[i - 1] } else { 0.0 };
                let here = if i < n { c[i] } else { 0.0 };
                s * (1.0 - r) * below - (1.0 - s) * r * here
            })
            .collect();
    }
    let far = (0..=8000).fold(0.0, |m: f64, k| {
        m.max(read(&c, f64::from(k) / 8000.0).abs())
    });
    c.iter().map(|x| x * WEAVE / far).collect()
}

fn read(c: &[f64], u: f64) -> f64 {
    let mut c = c.to_vec();
    while c.len() > 1 {
        c = c.windows(2).map(|p| p[0] + u * (p[1] - p[0])).collect();
    }
    c[0]
}

/// Up from the sheet.
const UP: [f64; 2] = [0.0, 1.0];

/// The sheet, and the wall from its rail over the control points `wall` (`y`, `z`) across it. The
/// rail stands off the edge along `off`.
fn body(rail: &[f64], off: [f64; 2], wall: &[[f64; 2]], m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let at = |x: f64, [y, z]: [f64; 2]| [x, y, z];
    let near = [0.0, 10.0].map(|x| s.vertex(at(x, [0.0; 2])));
    let shared = s.line(near);
    let across = [[0.0, 0.0], [-2.0, 0.0], [-4.0, 0.5]];
    let back = [0.0, 10.0].map(|x| s.vertex(at(x, across[2])));
    let side = |s: &mut Sewing<'_>, k: usize, over: &[[f64; 2]], far| {
        let x = [0.0, 10.0][k];
        let points: Vec<_> = over.iter().map(|&p| at(x, p)).collect();
        s.bezier(&points, [near[k], far])
    };
    let (left, right) = (
        side(&mut s, 0, &across, back[0]),
        side(&mut s, 1, &across, back[1]),
    );
    let uses = vec![
        (shared, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (right, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (s.line(back), Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (left, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    let grid = [0.0, 10.0].map(|x| across.map(|p| at(x, p)));
    let sheet = ([1, 2], grid.concat(), None, uses);

    let over: Vec<_> = core::iter::once([0.0; 2])
        .chain(wall.iter().copied())
        .collect();
    let far = [0.0, 10.0].map(|x| s.vertex(at(x, wall[wall.len() - 1])));
    let (left, right) = (
        side(&mut s, 0, &over, far[0]),
        side(&mut s, 1, &over, far[1]),
    );
    // The wall's chart runs back along `x`, so that its loop goes the edge the other way.
    let n = rail.len() - 1;
    let grid = (0..=n).rev().flat_map(|i| {
        let x = 10.0 * i as f64 / n as f64;
        let mut column: Vec<_> = over.iter().map(|&p| at(x, p)).collect();
        column[0][1] = rail[i] * off[0];
        column[0][2] = rail[i] * off[1];
        column
    });
    let uses = vec![
        (shared, Sense::Reversed, along([1.0, 0.0], [-1.0, 0.0])),
        (left, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (s.line(far), Sense::Forward, along([1.0, 1.0], [-1.0, 0.0])),
        (right, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    let wall = ([n, wall.len()], grid.collect(), None, uses);
    let b = s.body(vec![sheet, wall], turned_round);
    // The sheet comes first unless they are turned round; the first edge made is the shared one.
    let of = usize::from(turned_round);
    let stated = [(of, EDGE), (1 - of, GAP)];
    let mut d = b.clone().into_draft();
    for (face, mm) in stated {
        let face = b.faces().map(scx_brep::Face::id).nth(face).unwrap();
        state(&mut d, face, mm);
    }
    d.finish(&Document::with_resolution(b.resolution()))
        .unwrap()
        .0
}

fn state(d: &mut Draft, face: FaceId, mm: f64) {
    let loops = &mut d.face_mut(face).unwrap().loops;
    for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
        if u.edge == EdgeId::from_raw(0) {
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                basis: Basis::Measured,
            }));
        }
    }
}

/// The weave is 0 at each eighth, and as far as stated between.
#[test]
fn the_rail_stands_on_the_edge_at_its_eighths() {
    let c = weave();
    for k in 0..=8 {
        assert!(read(&c, f64::from(k) / 8.0).abs() < 1e-12);
    }
    let least = (0..=8000).fold(0.0, |m: f64, k| m.min(read(&c, f64::from(k) / 8000.0)));
    assert!(least < -0.99 * WEAVE, "{least:e}");
}

/// The wall runs on from the sheet, level at the rail, and bends up. It has nothing of the sheet
/// before it but what the rail's own gap laps over it.
#[test]
fn a_wall_running_on_from_a_rail_that_uses_its_allowance_is_clear() {
    for off in [UP, [1.0, 0.0], [0.6, 0.8], [0.6, -0.8]] {
        for rise in [0.05, 0.5, 2.0] {
            each_place(
                |m, round| body(&weave(), off, &[[2.0, 0.0], [4.0, rise]], m, round),
                |name, f| clear(&format!("{off:?}, {rise}, {name}"), f),
            );
        }
    }
}

/// The product of two polynomials in Bernstein form.
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (n, m) = (a.len() - 1, b.len() - 1);
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let mut out = vec![0.0; n + m + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(n, i) * choose(m, j) / choose(n + m, i + j);
        }
    }
    out
}

/// A rail under the edge all along: 0.4 [`WEAVE`] at the eighths and [`WEAVE`] at its farthest.
fn sunk() -> Vec<f64> {
    let c = weave();
    (times(&c, &c).iter())
        .map(|x| -0.4 * WEAVE - 0.6 / WEAVE * x)
        .collect()
}

/// The wall leans back over the sheet from a rail under the edge, rising at `slope`: it comes up
/// through the sheet at `y = g / slope`, 2.5 and 5 times the allowance from the sheet's side at its
/// farthest. A crossing within twice the allowance of the edge all along is read as the edge's own,
/// here as on any pair (`cross`, "Followed edges").
#[test]
fn a_wall_that_comes_up_through_the_sheet_beside_its_rail_crosses_it() {
    let c = sunk();
    assert!((0..=8).all(|k| (read(&c, f64::from(k) / 8.0) + 0.4 * WEAVE).abs() < 1e-12));
    for past in [2.5, 5.0] {
        let slope = WEAVE / (past * ALLOWED);
        each_place(
            |m, round| body(&c, UP, &[[-1.0, slope]], m, round),
            |name, f| crossed(&format!("{past}, {name}"), f),
        );
    }
}

/// The same wall where the rail weaves, under the edge at its farthest between two eighths alone.
/// The search stops unresolved beside the edge, and says so: the bands do not clear it.
#[test]
fn a_wall_that_comes_up_through_the_sheet_where_its_rail_weaves_is_not_clear() {
    each_place(
        |m, round| body(&weave(), UP, &[[-1.0, 0.44]], m, round),
        |name, f| {
            assert!(
                !f.list.is_empty() || !f.undecided.is_empty(),
                "{name}: {f:?}"
            );
        },
    );
}
