// Written for solidcorex. Apache-2.0.
//! `scx-nurbs-surface`'s net edits against the pin's (row PT22):
//! [`seam_twins`](scx_nurbs_surface::net_edit::seam_twins) of two surfaces' rows along a
//! shared side (`nurbs::srf_seam`), [`net_ties`](scx_nurbs_surface::NurbsSurface::net_ties)
//! of closed and pole nets (`BSplineSurface::net_ties`) and
//! [`displace`](scx_nurbs_surface::NurbsSurface::displace) (`Surface::displace_cpts`).
//!
//! Seam cases pair a surface's side with another surface whose side row is that one, run
//! either way, on knots mapped affinely, and with one thing changed: a point moved off, the
//! degree, the knot count, a knot. Each result is the pairs, or the mismatch as its kind, its
//! numbers and its gap, or `None` where the call is refused.

use crate::diff;
use crate::harness::{Gen, SplitMix64};
use crate::t_nurbs_surface::{Raw, Read};

use scx_base::hash::Rng;

/// The sides, in the pin's order: `u_min`, `u_max`, `v_min`, `v_max`.
const SIDES: usize = 4;

/// The tolerance seams and ties are read within.
const TOL: f64 = 1e-9;

/// Two surfaces and a side of each.
#[derive(Clone, Debug)]
pub struct Pair {
    pub a: Raw,
    pub side_a: usize,
    pub b: Raw,
    pub side_b: usize,
}

/// A surface whose net may close or meet at a pole.
#[derive(Clone, Debug)]
pub struct Closed {
    pub s: Raw,
}

/// A surface, points with shares, and a delta.
#[derive(Clone, Debug)]
pub struct Shove {
    pub s: Raw,
    pub moves: Vec<((usize, usize), f64)>,
    pub delta: [f64; 3],
}

/// A clamped knot vector of degree `p` for `count` points on `[lo, hi]`, its inner knots
/// random or even.
fn knots(r: &mut Rng, p: usize, count: usize, even: bool, lo: f64, hi: f64) -> Vec<f64> {
    let inner = count - p - 1;
    let mut mid: Vec<f64> = if even {
        (1..=inner).map(|i| i as f64 / (inner + 1) as f64).collect()
    } else {
        (0..inner)
            .map(|_| 0.5 + 0.45 * r.next_signed_unit())
            .collect()
    };
    mid.sort_by(f64::total_cmp);
    let mut k = vec![lo; p + 1];
    k.extend(mid.into_iter().map(|t| lo + t * (hi - lo)));
    k.extend(vec![hi; p + 1]);
    k
}

fn grid(r: &mut Rng, (pu, pv): (usize, usize), (nu, nv): (usize, usize), even: bool) -> Raw {
    let mut points = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let x = i as f64 / (nu - 1) as f64;
            let y = j as f64 / (nv - 1) as f64;
            points.push([x, y, 0.3 * r.next_signed_unit()]);
        }
    }
    Raw {
        edit: "as generated",
        degrees: (pu, pv),
        knots_u: knots(r, pu, nu, even, 0.0, 1.0),
        knots_v: knots(r, pv, nv, even, 0.0, 1.0),
        cols: nv,
        points,
        weights: None,
    }
}

/// The indices of side `side`'s row of a `rows` by `cols` net, in order.
fn row_of(side: usize, rows: usize, cols: usize) -> Vec<(usize, usize)> {
    match side {
        0 => (0..cols).map(|j| (0, j)).collect(),
        1 => (0..cols).map(|j| (rows - 1, j)).collect(),
        2 => (0..rows).map(|i| (i, 0)).collect(),
        _ => (0..rows).map(|i| (i, cols - 1)).collect(),
    }
}

/// The degree and knots along side `side` of `s`.
fn along(s: &Raw, side: usize) -> (usize, Vec<f64>) {
    if side < 2 {
        (s.degrees.1, s.knots_v.clone())
    } else {
        (s.degrees.0, s.knots_u.clone())
    }
}

/// How the second surface differs from a twin of the first along the seam.
#[derive(Clone, Copy)]
enum Change {
    None,
    Point,
    Degree,
    KnotCount,
    Knot,
}

/// A surface whose side `side_b` row is `a`'s side `side_a` row (`reversed`, its knots
/// mapped onto `[2, 5]`), with `change` made.
fn twin(r: &mut Rng, a: &Raw, side_a: usize, side_b: usize, reversed: bool, change: Change) -> Raw {
    let (rows_a, cols_a) = (a.rows(), a.cols);
    let mut row: Vec<[f64; 3]> = row_of(side_a, rows_a, cols_a)
        .into_iter()
        .map(|(i, j)| a.points[i * cols_a + j])
        .collect();
    let (mut deg, k) = along(a, side_a);
    let (k0, k1) = (k[0], k[k.len() - 1]);
    let mut kb: Vec<f64> = k
        .iter()
        .map(|&t| 2.0 + 3.0 * (t - k0) / (k1 - k0))
        .collect();
    if reversed {
        row.reverse();
        kb = kb.iter().rev().map(|&t| 7.0 - t).collect();
    }
    match change {
        Change::None => {}
        Change::Point => {
            let m = row.len() / 2;
            row[m][2] += 1e-3;
        }
        Change::Degree if deg > 1 => {
            // the same points on one degree less: one knot more inside
            deg -= 1;
            kb = knots(r, deg, row.len(), true, 2.0, 5.0);
        }
        Change::Degree => {
            deg += 1;
            row.push(row[row.len() - 1]);
            kb = knots(r, deg, row.len(), true, 2.0, 5.0);
        }
        Change::KnotCount => {
            let last = row[row.len() - 1];
            row.push(last);
            kb = knots(r, deg, row.len(), true, 2.0, 5.0);
        }
        Change::Knot => {
            kb = knots(r, deg, row.len(), false, 2.0, 5.0);
        }
    }
    let n = row.len();
    let across_deg = 2;
    let across = 3;
    let (rows, cols) = if side_b < 2 { (across, n) } else { (n, across) };
    let mut points = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        for j in 0..cols {
            points.push([3.0 + i as f64, 1.0 + j as f64, 0.5 * r.next_signed_unit()]);
        }
    }
    for ((i, j), p) in row_of(side_b, rows, cols).into_iter().zip(row) {
        points[i * cols + j] = p;
    }
    let other = knots(r, across_deg, across, true, 0.0, 1.0);
    let (degrees, knots_u, knots_v) = if side_b < 2 {
        ((across_deg, deg), other, kb)
    } else {
        ((deg, across_deg), kb, other)
    };
    Raw {
        edit: "a twin",
        degrees,
        knots_u,
        knots_v,
        cols,
        points,
        weights: None,
    }
}

impl Gen for Pair {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut r = Rng::new(rng.next_u64());
        let mut out = Vec::new();
        for (degrees, counts, even) in [
            ((1, 2), (2, 3), true),
            ((2, 3), (4, 5), false),
            ((3, 2), (5, 4), true),
        ] {
            let a = grid(&mut r, degrees, counts, even);
            for side_a in 0..SIDES {
                for side_b in 0..SIDES {
                    let reversed = (side_a + side_b) % 2 == 1;
                    for change in [
                        Change::None,
                        Change::Point,
                        Change::Degree,
                        Change::KnotCount,
                        Change::Knot,
                    ] {
                        let b = twin(&mut r, &a, side_a, side_b, reversed, change);
                        out.push(Pair {
                            a: a.clone(),
                            side_a,
                            b,
                            side_b,
                        });
                    }
                }
            }
        }
        out
    }
}

/// `s` with its row `last` set to its row `first` (`axis` 0: rows of u, 1: of v).
fn close(s: &mut Raw, axis: usize) {
    let (rows, cols) = (s.rows(), s.cols);
    if axis == 0 {
        for j in 0..cols {
            s.points[(rows - 1) * cols + j] = s.points[j];
        }
    } else {
        for i in 0..rows {
            s.points[i * cols + cols - 1] = s.points[i * cols];
        }
    }
}

/// `s` with side `side`'s row one point, its first.
fn pole(s: &mut Raw, side: usize) {
    let (rows, cols) = (s.rows(), s.cols);
    let at = row_of(side, rows, cols);
    let p = s.points[at[0].0 * cols + at[0].1];
    for (i, j) in at {
        s.points[i * cols + j] = p;
    }
}

impl Gen for Closed {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut r = Rng::new(rng.next_u64());
        let mut out = Vec::new();
        for (degrees, counts, even) in [((2, 2), (3, 4), true), ((3, 2), (5, 4), false)] {
            for shape in 0..8 {
                let mut s = grid(&mut r, degrees, counts, even);
                match shape {
                    0 => {}
                    1 => close(&mut s, 0),
                    2 => close(&mut s, 1),
                    3 => {
                        close(&mut s, 0);
                        close(&mut s, 1);
                    }
                    4 => pole(&mut s, 2),
                    5 => {
                        close(&mut s, 0);
                        pole(&mut s, 2);
                        pole(&mut s, 3);
                    }
                    6 => {
                        pole(&mut s, 0);
                        pole(&mut s, 1);
                    }
                    _ => {
                        close(&mut s, 1);
                        pole(&mut s, 0);
                    }
                }
                s.edit = "closed or poled";
                out.push(Closed { s });
            }
        }
        out
    }
}

impl Gen for Shove {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut r = Rng::new(rng.next_u64());
        let mut out = Vec::new();
        for (degrees, counts) in [((1, 1), (2, 2)), ((2, 3), (4, 5))] {
            let s = grid(&mut r, degrees, counts, false);
            for k in 0..6_usize {
                let moves = (0..=k)
                    .map(|m| {
                        let i = (m * 7 + k) % (counts.0 + usize::from(k == 5));
                        let j = (m * 3 + k) % counts.1;
                        ((i, j), r.next_signed_unit())
                    })
                    .collect();
                let delta = [
                    r.next_signed_unit(),
                    r.next_signed_unit(),
                    r.next_signed_unit(),
                ];
                out.push(Shove {
                    s: s.clone(),
                    moves,
                    delta,
                });
            }
        }
        out
    }
}

/// A seam's twins, or its mismatch as (kind, two numbers, the gap's bits or zero).
pub type Twins = Option<Result<Vec<((usize, usize), (usize, usize))>, (usize, usize, usize, f64)>>;

pub type Ties = Option<Vec<Vec<(usize, usize)>>>;

pub type Shoved = Option<Read>;

pub mod x {
    use super::{Closed, Pair, Shove, Shoved, TOL, Ties, Twins};
    use crate::t_nurbs_surface::x::read;
    use crate::t_nurbs_surface_edit::x::build;
    use scx_nurbs_surface::Boundary;
    use scx_nurbs_surface::net_edit::{Seam, SeamMismatch, seam_twins};

    fn side(i: usize) -> Boundary {
        Boundary::ALL[i]
    }

    pub fn twins(c: &Pair) -> Twins {
        let seam = seam_twins(
            &build(&c.a),
            side(c.side_a),
            &build(&c.b),
            side(c.side_b),
            TOL,
        )
        .ok()?;
        Some(match seam {
            Seam::Tied(p) => Ok(p),
            Seam::Mismatched(m) => Err(match m {
                SeamMismatch::Unclamped { first } => (0, usize::from(first), 0, 0.0),
                SeamMismatch::Degree { a, b } => (1, a, b, 0.0),
                SeamMismatch::KnotCount { a, b } => (2, a, b, 0.0),
                SeamMismatch::Knots { index } => (3, index, 0, 0.0),
                SeamMismatch::Weights { index } => (4, index, 0, 0.0),
                SeamMismatch::Points { index, gap } => (5, index, 0, gap),
                _ => (9, 0, 0, 0.0),
            }),
        })
    }

    pub fn ties(c: &Closed) -> Ties {
        build(&c.s).net_ties(TOL).ok()
    }

    pub fn displace(c: &Shove) -> Shoved {
        Some(read(&build(&c.s).displace(&c.moves, c.delta).ok()?))
    }
}

#[cfg(scx_pin_recorder)]
pub mod s {
    use super::{Closed, Pair, Shove, Shoved, TOL, Ties, Twins};
    use crate::t_nurbs_surface_edit::s::{build, read};
    use solidcore::math::Vec3;
    use solidcore::nurbs::b_spline_surface::BSplineSurface;
    use solidcore::nurbs::crv_basic::Boundary;
    use solidcore::nurbs::srf_seam::{Seam, SeamMismatch, seam_twins};

    fn side(i: usize) -> Boundary {
        [
            Boundary::Left,
            Boundary::Right,
            Boundary::Bottom,
            Boundary::Top,
        ][i]
    }

    pub fn twins(c: &Pair) -> Twins {
        let seam = seam_twins(
            &build(&c.a)?,
            side(c.side_a),
            &build(&c.b)?,
            side(c.side_b),
            TOL,
        )
        .ok()?;
        Some(match seam {
            Seam::Tied(p) => Ok(p),
            Seam::Mismatched(m) => Err(match m {
                SeamMismatch::Unclamped { a } => (0, usize::from(a), 0, 0.0),
                SeamMismatch::Degree { a, b } => (1, a, b, 0.0),
                SeamMismatch::KnotCount { a, b } => (2, a, b, 0.0),
                SeamMismatch::Knots { index } => (3, index, 0, 0.0),
                SeamMismatch::Weights { index } => (4, index, 0, 0.0),
                SeamMismatch::Points { index, gap } => (5, index, 0, gap),
                _ => (9, 0, 0, 0.0),
            }),
        })
    }

    pub fn ties(c: &Closed) -> Ties {
        BSplineSurface::from_gw_nurb(&build(&c.s)?)
            .net_ties(TOL)
            .ok()
    }

    pub fn displace(c: &Shove) -> Shoved {
        let mut s = build(&c.s)?;
        let [x, y, z] = c.delta;
        s.displace_cpts(&c.moves, Vec3::new(x, y, z)).ok()?;
        Some(read(&s))
    }
}

diff!(
    nurbs_surface_seam_twins,
    recorded,
    |c: Pair| x::twins(&c),
    s::twins(&c)
);
diff!(
    nurbs_surface_net_ties,
    recorded,
    |c: Closed| x::ties(&c),
    s::ties(&c)
);
diff!(
    nurbs_surface_displace,
    recorded,
    |c: Shove| x::displace(&c),
    s::displace(&c)
);

crate::diff_recorder!(
    nurbs_surface_seam_twins,
    nurbs_surface_net_ties,
    nurbs_surface_displace
);
