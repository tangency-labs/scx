// Written for solidcorex. Apache-2.0.
//! Two edges between the same two vertices that run alongside each other within a
//! tolerance, matched in order ([`alongside`], the pin's `edges_alongside`): the pair test of
//! a lens, a face bounded by two such edges and nothing else, which is no face at that
//! tolerance but the one line its two edges are. Shared by the STEP read's lens collapse (the
//! pin's `collapse_coincident_pairs`) and the Boolean's (PF2204), so both decide a lens by
//! one test.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_surface::{Aim, curve_curve_gap};

/// The pieces [`alongside`] cuts an edge into to match it in order with another, and
/// the most times it halves a piece whose proof fails (the pin's `ORDER_PIECES` and
/// `ORDER_HALVINGS`, ported as written).
const ORDER_PIECES: usize = 16;
const ORDER_HALVINGS: u32 = 4;

/// An edge as it runs: its curve, the interval between its vertices' feet (increasing) and
/// whether it runs the curve's way from its first vertex.
#[derive(Debug, Clone)]
pub struct Run {
    curve: Curve,
    over: [f64; 2],
    same: bool,
}

impl Run {
    /// The edge on `curve` over `over` (increasing), the curve's way from its first vertex
    /// where `same`; `None` where `over` is not increasing.
    #[must_use]
    pub fn new(curve: Curve, over: [f64; 2], same: bool) -> Option<Self> {
        (over[0] < over[1]).then_some(Self { curve, over, same })
    }

    /// The curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The interval between the vertices' feet, increasing.
    #[must_use]
    pub const fn over(&self) -> [f64; 2] {
        self.over
    }

    /// The parameter `k` (0 to 1) of the way along from the edge's first vertex.
    fn at(&self, k: f64) -> f64 {
        let [s, t] = self.over;
        if self.same {
            s + (t - s) * k
        } else {
            t - (t - s) * k
        }
    }

    /// How far along from the edge's first vertex (0 to 1) parameter `x` is.
    fn along(&self, x: f64) -> f64 {
        let [s, t] = self.over;
        if self.same {
            (x - s) / (t - s)
        } else {
            (t - x) / (t - s)
        }
    }

    /// The interval between the parameters `k` and `l` of the way along.
    fn piece(&self, k: f64, l: f64) -> Option<Extent1d> {
        let (a, b) = (self.at(k), self.at(l));
        Extent1d::new(a.min(b), a.max(b))
    }
}

/// Whether `a` and `b`, between the same two vertices (`b` running from `a`'s end where
/// `against`), run alongside each other within `tol` (the pin's `edges_alongside`): not only
/// does each lie within `tol` of the other as a set (two halves of one small circle do), but
/// the two are matched in order. `a` is cut into [`ORDER_PIECES`] equal pieces of its
/// parameter; each cut's foot on `b` must lie within `tol` of it, strictly inside `b`, and
/// strictly further along `b` than the cut before's; and each piece of `a` must be certified
/// within `tol` of the piece of `b` between its ends' feet, both ways ([`curve_curve_gap`]).
/// A piece whose proof fails is halved, at most [`ORDER_HALVINGS`] times, its middle matched
/// the same way; a piece out of order or still not proved keeps the face.
///
/// `false` also where `budget` or `stop` ended a search, and then says nothing of the pair. Both
/// stay as they are then, a budget spent and a stop set, so the caller asks them (a charge of no
/// units and a check) before it goes by a `false`.
#[must_use]
pub fn alongside(
    a: &Run,
    b: &Run,
    against: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let Some(b_over) = Extent1d::new(b.over[0], b.over[1]) else {
        return false;
    };
    // How far along `b` from `a`'s first vertex its parameter `x` is, and back.
    let along = |x: f64| {
        let u = b.along(x);
        if against { 1.0 - u } else { u }
    };
    let on_b = |u: f64| b.at(if against { 1.0 - u } else { u });
    let matched = |k: f64, budget: &mut Budget| -> Option<f64> {
        let p = a.curve.point(a.at(k));
        let foot = match b.curve.invert_within(p, Some(&b_over), budget, stop).ok()? {
            scx_num::invert::Inversion::Inside(f) => f,
            scx_num::invert::Inversion::Outside(_) => return None,
        };
        let u = along(foot.at);
        (foot.distance <= tol && 0.0 < u && u < 1.0).then_some(u)
    };
    let mut cuts: Vec<(f64, f64)> = vec![(0.0, 0.0)];
    for i in 1..ORDER_PIECES {
        let k = i as f64 / ORDER_PIECES as f64;
        let Some(u) = matched(k, budget) else {
            return false;
        };
        cuts.push((k, u));
    }
    cuts.push((1.0, 1.0));
    if !cuts
        .windows(2)
        .all(|w| matches!(w, [(_, u), (_, v)] if u < v))
    {
        return false;
    }
    let mut pieces: Vec<(f64, f64, f64, f64, u32)> = cuts
        .windows(2)
        .filter_map(|w| match w {
            [(k, u), (l, v)] => Some((*k, *u, *l, *v, 0)),
            _ => None,
        })
        .collect();
    while let Some((k, u, l, v, halvings)) = pieces.pop() {
        let (Some(pa), Some(pb)) = (
            a.piece(k, l),
            Extent1d::new(on_b(u).min(on_b(v)), on_b(u).max(on_b(v))),
        ) else {
            return false;
        };
        let mut within = |x: &Curve, xi: &Extent1d, y: &Curve, yi: &Extent1d| {
            curve_curve_gap(x, xi, y, yi, Aim::Against(tol), budget, stop)
                .ok()
                .and_then(|g| g.exceeds(tol))
                == Some(false)
        };
        if within(&a.curve, &pa, &b.curve, &pb) && within(&b.curve, &pb, &a.curve, &pa) {
            continue;
        }
        if halvings >= ORDER_HALVINGS {
            return false;
        }
        let m = 0.5 * (k + l);
        match matched(m, budget) {
            Some(w) if u < w && w < v => {
                pieces.push((k, u, m, w, halvings + 1));
                pieces.push((m, w, l, v, halvings + 1));
            }
            _ => return false,
        }
    }
    true
}
