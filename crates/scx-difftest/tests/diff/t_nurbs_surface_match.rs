// Written for solidcorex. Apache-2.0.
//! `scx-nurbs-surface`'s boundary matching against the pin's (`nurbs::srf_match`, row PT21):
//! [`match_boundary`](scx_nurbs_surface::matching::match_boundary) of one side of a surface to
//! one side of a target at G0, G1 and G2, and
//! [`match_plane`](scx_nurbs_surface::matching::match_plane) of one side to its mirror in a
//! plane, on polynomial clamped surfaces of several degrees and knot kinds, every side.
//!
//! Each result is the matched surface read back as in `t_nurbs_surface` (degrees, knots, the
//! net row-major) and the largest move of rows 0 to 2, or `None` where it is refused. The
//! seam bounds are not compared: after a match they are rounding, whose digits differ.

use crate::diff;
use crate::harness::{Gen, Item, RecBetter, SplitMix64, Verdict, want};
use crate::t_nurbs_surface::{Raw, Read};

use scx_base::hash::Rng;
use scx_testkit::sample::Knots;

/// The sides, in the pin's order: `u_min`, `u_max`, `v_min`, `v_max`.
pub const SIDES: usize = 4;

/// A surface, a side of it, a target, a side of the target, an order and the rows that move.
#[derive(Clone, Debug)]
pub struct Case {
    pub s: Raw,
    pub side: usize,
    pub t: Raw,
    pub target_side: usize,
    pub order: usize,
    pub rows: usize,
}

/// A surface, a side of it, a mirror plane (origin, normal), an order and the rows that move.
#[derive(Clone, Debug)]
pub struct Mirror {
    pub s: Raw,
    pub side: usize,
    pub plane: [[f64; 3]; 2],
    pub order: usize,
    pub rows: usize,
}

/// A clamped knot vector of degree `p` for `count` points on [0, 1].
fn knots(r: &mut Rng, p: usize, count: usize, kind: Knots) -> Vec<f64> {
    let inner = count - p - 1;
    let mut mid: Vec<f64> = match kind {
        Knots::Uniform => (1..=inner).map(|i| i as f64 / (inner + 1) as f64).collect(),
        Knots::Multiple => (1..=inner)
            .map(|i| (i.div_ceil(2)) as f64 / (inner.div_ceil(2) + 1) as f64)
            .collect(),
        _ => (0..inner)
            .map(|_| 0.05 + 0.9 * (0.5 + 0.5 * r.next_signed_unit()))
            .collect(),
    };
    mid.sort_by(f64::total_cmp);
    let mut k = vec![0.0; p + 1];
    k.extend(mid);
    k.extend(vec![1.0; p + 1]);
    k
}

/// A graph-like surface over [x0, x0 + 1] x [0, 1]: control points on a grid, a random height.
fn grid(
    r: &mut Rng,
    (pu, pv): (usize, usize),
    (nu, nv): (usize, usize),
    kind: Knots,
    x0: f64,
) -> Raw {
    let mut points = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let x = x0 + i as f64 / (nu - 1) as f64;
            let y = j as f64 / (nv - 1) as f64;
            points.push([x, y, 0.3 * r.next_signed_unit()]);
        }
    }
    Raw {
        edit: "as generated",
        degrees: (pu, pv),
        knots_u: knots(r, pu, nu, kind),
        knots_v: knots(r, pv, nv, kind),
        cols: nv,
        points,
        weights: None,
    }
}

/// The (order, rows) pairs: G0 with rows spread, G1 with its fewest rows and one spread,
/// G2 (record size: each case is a whole net).
const HOW: [(usize, usize); 3] = [(0, 3), (1, 2), (2, 3)];

impl Gen for Case {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut r = Rng::new(rng.next_u64());
        let mut out = Vec::new();
        let mut k = 0usize;
        for (degrees, counts) in [((1, 1), (2, 3)), ((2, 3), (3, 5)), ((3, 3), (5, 7))] {
            for (tdeg, tcount) in [((1, 1), (2, 2)), ((3, 2), (4, 3))] {
                for kind in [Knots::Random, Knots::Multiple] {
                    let s = grid(&mut r, degrees, counts, kind, 1.0);
                    let t = grid(&mut r, tdeg, tcount, kind, 0.0);
                    for side in 0..SIDES {
                        let target_side = (side + k) % SIDES;
                        k += 1;
                        for (order, rows) in HOW {
                            out.push(Case {
                                s: s.clone(),
                                side,
                                t: t.clone(),
                                target_side,
                                order,
                                rows,
                            });
                        }
                    }
                }
            }
        }
        out
    }
}

impl Gen for Mirror {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut r = Rng::new(rng.next_u64());
        let mut out = Vec::new();
        for (degrees, counts) in [((1, 1), (2, 3)), ((3, 3), (5, 7))] {
            for kind in [Knots::Random] {
                let s = grid(&mut r, degrees, counts, kind, 1.0);
                for side in 0..SIDES {
                    // a plane square to the side's direction across it, a little off it
                    let n = if side < 2 {
                        [1.0, 0.0, 0.1]
                    } else {
                        [0.0, 2.0, 0.0]
                    };
                    let o = [
                        [0.9, 0.0, 0.0],
                        [2.1, 0.0, 0.0],
                        [0.0, -0.1, 0.0],
                        [0.0, 1.1, 0.0],
                    ][side];
                    for (order, rows) in HOW {
                        out.push(Mirror {
                            s: s.clone(),
                            side,
                            plane: [o, n],
                            order,
                            rows,
                        });
                    }
                }
            }
        }
        out
    }
}

/// The result read back: the surface and the largest moves of rows 0 to 2.
pub type Got = Option<(Read, [f64; 3])>;

/// The blend factor of every case.
const BLEND: f64 = 0.5;

/// scx's side.
pub mod x {
    use super::{BLEND, Case, Got, Mirror};
    use crate::t_nurbs_surface::x::read;
    use crate::t_nurbs_surface_edit::x::build;
    use scx_nurbs_surface::Boundary;
    use scx_nurbs_surface::matching::{
        MatchOrder, MatchRows, Matched, match_boundary, match_plane,
    };

    fn side(i: usize) -> Boundary {
        Boundary::ALL[i]
    }

    fn order(i: usize) -> MatchOrder {
        [MatchOrder::G0, MatchOrder::G1, MatchOrder::G2][i]
    }

    fn got(m: Matched) -> Got {
        Some((read(&m.surface), m.moved))
    }

    pub fn boundary(c: &Case) -> Got {
        let how = MatchRows {
            rows: c.rows,
            blend: BLEND,
        };
        got(match_boundary(
            &build(&c.s),
            side(c.side),
            &build(&c.t),
            side(c.target_side),
            order(c.order),
            how,
        )
        .ok()?)
    }

    pub fn plane(m: &Mirror) -> Got {
        let how = MatchRows {
            rows: m.rows,
            blend: BLEND,
        };
        got(match_plane(
            &build(&m.s),
            side(m.side),
            m.plane[0],
            m.plane[1],
            order(m.order),
            how,
        )
        .ok()?)
    }
}

/// The pin's side.
#[cfg(scx_pin_recorder)]
pub mod s {
    use super::{BLEND, Case, Got, Mirror};
    use crate::t_nurbs_surface_edit::s::{build, read};
    use solidcore::math::Vec3;
    use solidcore::nurbs::crv_basic::Boundary;
    use solidcore::nurbs::srf_match::{
        MatchOrder, MatchRows, Matched, match_boundary, match_plane,
    };

    fn side(i: usize) -> Boundary {
        [
            Boundary::Left,
            Boundary::Right,
            Boundary::Bottom,
            Boundary::Top,
        ][i]
    }

    fn order(i: usize) -> MatchOrder {
        [MatchOrder::G0, MatchOrder::G1, MatchOrder::G2][i]
    }

    fn got(m: Matched) -> Got {
        Some((read(&m.surface), m.moved))
    }

    fn v(a: [f64; 3]) -> Vec3 {
        Vec3::new(a[0], a[1], a[2])
    }

    pub fn boundary(c: &Case) -> Got {
        let how = MatchRows {
            rows: c.rows,
            blend: BLEND,
        };
        got(match_boundary(
            &build(&c.s)?,
            side(c.side),
            &build(&c.t)?,
            side(c.target_side),
            order(c.order),
            how,
        )
        .ok()?)
    }

    pub fn plane(m: &Mirror) -> Got {
        let how = MatchRows {
            rows: m.rows,
            blend: BLEND,
        };
        got(match_plane(
            &build(&m.s)?,
            side(m.side),
            v(m.plane[0]),
            v(m.plane[1]),
            order(m.order),
            how,
        )
        .ok()?)
    }
}

/// Where scx and the pin disagree past `Tol::DEFAULT` on a match: the same refusal or the
/// same shape (degrees, knot and point counts, the same text), and every number within
/// `1e-12` of the result's scale (its largest magnitude, at least 1), the tolerance
/// `pin_defects::nurbs_surface_elevate` holds a net to. The two interpolate the same stations
/// with different solvers; a coordinate near 0 by cancellation then differs past the relative
/// tolerance by rounding of the net's size.
pub fn rounding_of_the_net() -> RecBetter<(Case,), Got> {
    RecBetter {
        reason: "the station solve's rounding, at the net's scale",
        check: |_, x, pin| {
            let x = want(x);
            if x.text != pin.text || x.bits.len() != pin.bits.len() {
                return Err("a different refusal or shape".into());
            }
            let f = |i: &Item| match i {
                Item::F(b) => Some(f64::from_bits(*b)),
                _ => None,
            };
            let scale = x
                .bits
                .iter()
                .chain(&pin.bits)
                .filter_map(f)
                .fold(1.0, |m, v| if v.abs() > m { v.abs() } else { m });
            for (a, b) in x.bits.iter().zip(&pin.bits) {
                match (f(a), f(b)) {
                    (Some(a), Some(b)) if (a - b).abs() <= 1e-12 * scale => {}
                    (None, None) if a == b => {}
                    _ => return Err(format!("{a:?} against the pin's {b:?}")),
                }
            }
            Ok(Verdict::Labelled(
                "the station solve's rounding, at the net's scale",
            ))
        },
    }
}

diff!(
    nurbs_surface_match_boundary,
    recorded,
    better = rounding_of_the_net,
    |c: Case| x::boundary(&c),
    s::boundary(&c)
);
diff!(
    nurbs_surface_match_plane,
    recorded,
    |m: Mirror| x::plane(&m),
    s::plane(&m)
);

crate::diff_recorder!(nurbs_surface_match_boundary, nurbs_surface_match_plane);
