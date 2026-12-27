// Derived from solidcore `solidcore/crates/solidcore/src/teeth/involute.rs` (`Cut::crossing`) at
// commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; involute.rs's first module-doc paragraph, verbatim):
// Involute splines: the teeth of the shaft and the tooth spaces of its hub.
// Changes: the pin scanned the fillet in 4,096 steps for its first point outside the
// involute (by the point's angle against the tooth's half angle at its radius), bisected 200
// times and accepted the flank's point within `1e-9 (1 + r)`; here the crossing is the root
// of the 2 x 2 system `fillet(phi) - flank(v) = 0`, found by subdividing the box of every
// angle of the fillet and every height of the flank its radii reach, cutting each box to the
// heights where the flank's radius is one the fillet reaches over its angles (the flank's
// height at a radius in closed form) and dropping it where the polar angles cannot agree,
// excluding boxes whose enclosure misses zero and proving the root with Krawczyk's operator
// (`scx-algo`). The
// least angle's root is the join, proved unique in its box; `NoJoin` only when every box is
// excluded. The work is the caller's budget, one unit per evaluation of a piece.
//! The crossing of an undercut tooth's root fillet with its flank.

use scx_algo::krawczyk::{Invert, contraction, k_operator};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_nurbs::fit::CurveFn;

use crate::error::{Proof, TeethError, TeethRefusal, refused};
use crate::piece::{Fillet, Flank};

/// A box of the unknowns: the fillet's angle of rolling and the flank's height.
type Box2 = [Ivl; 2];

/// The most times a proved root's box is tightened by Krawczyk's operator about its middle.
const TIGHTEN: usize = 16;

/// Where a tooth's root fillet meets its flank.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Join {
    /// The fillet runs into the flank smoothly at the rack flank's tangent point: the
    /// fillet's angle of rolling `phi` and the flank's height `v` there, in closed form (`v`
    /// raised to the base circle's height where rounding cannot show it below that).
    Tangent {
        /// The fillet's angle of rolling.
        phi: f64,
        /// The flank's height in the rack.
        v: f64,
    },
    /// The fillet of an undercut tooth crosses the flank: the middle of `proved`, the box
    /// (angle, height) proved to hold the one root of `fillet(phi) = flank(v)` in it.
    Crossing {
        /// The fillet's angle of rolling.
        phi: f64,
        /// The flank's height in the rack.
        v: f64,
        /// The box proved to hold the crossing.
        proved: [Ivl; 2],
    },
}

impl Join {
    /// The fillet's angle of rolling and the flank's height at the join.
    #[must_use]
    pub const fn at(&self) -> (f64, f64) {
        match *self {
            Self::Tangent { phi, v } | Self::Crossing { phi, v, .. } => (phi, v),
        }
    }
}

/// The crossing found: the fillet's angle and the flank's height, and the box proved to hold
/// the one root of `fillet(phi) = flank(v)` there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) phi: f64,
    pub(crate) v: f64,
    pub(crate) proved: Box2,
}

/// A root proved: `root = K(Y) ∩ Y` holds it, and it is the only root in `region = Y`.
#[derive(Clone, Copy, Debug)]
struct Proved {
    root: Box2,
    region: Box2,
}

/// `a ⊂ b`.
fn within(a: Box2, b: Box2) -> bool {
    a.iter().zip(&b).all(|(x, y)| x.lo >= y.lo && x.hi <= y.hi)
}

/// `a ∩ b`, `None` where empty.
fn meet(a: Box2, b: Box2) -> Option<Box2> {
    let mut out = a;
    for (o, y) in out.iter_mut().zip(&b) {
        let (lo, hi) = (o.lo.max(y.lo), o.hi.min(y.hi));
        if lo > hi {
            return None;
        }
        *o = Ivl::new(lo, hi);
    }
    Some(out)
}

fn width(x: Ivl) -> f64 {
    x.hi - x.lo
}

/// The search: the system over boxes, charging the budget one unit per evaluation of a
/// piece.
struct Search<'a> {
    fillet: &'a Fillet,
    flank: &'a Flank,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// What one Krawczyk step over a box `Y` shows.
enum Step {
    /// `F(Y)` misses zero, or `K(Y) ∩ Y` is empty: no root in `Y`.
    Empty,
    /// `K(Y)` lies strictly inside `Y`.
    Proved(Proved),
    /// Neither: the roots in `Y` lie in `K(Y) ∩ Y`, with the system's columns over `Y` (the
    /// sizes of their images, to choose where to halve).
    Open(Box2, [f64; 2]),
}

impl Search<'_> {
    fn charge(&mut self, work: u64) -> Result<(), TeethError> {
        self.stop.check()?;
        self.budget.charge(work)?;
        Ok(())
    }

    /// The system at the point `(phi, v)`, enclosed.
    fn at(&mut self, phi: f64, v: f64) -> Result<Box2, TeethError> {
        self.charge(2)?;
        let [fx, fy] = self.fillet.eval(Ivl::from(phi));
        let [gx, gy] = self.flank.eval(Ivl::from(v));
        Ok([fx - gx, fy - gy])
    }

    /// `b` cut to the heights where the flank's radius is one the fillet reaches over its
    /// angles, `None` where none is, or where the polar angles of the two pieces' points
    /// over it differ by no multiple of a turn.
    fn narrow(&mut self, b: Box2) -> Result<Option<Box2>, TeethError> {
        self.charge(2)?;
        let (q, angle) = self.fillet.polar(b[0]);
        let (d, height) = self.flank.height_at(q);
        if d.hi < 0.0 {
            return Ok(None);
        }
        let Some(v) = b[1].meet(height) else {
            return Ok(None);
        };
        let (_, flank_angle) = self.flank.polar(v);
        // Where the points meet, the angles differ by a whole number of turns; no multiple
        // of `2 pi` but zero lies strictly between 0 and 6, on either side.
        let apart = angle - flank_angle;
        if (apart.lo > 0.0 && apart.hi < 6.0) || (apart.hi < 0.0 && apart.lo > -6.0) {
            return Ok(None);
        }
        Ok(Some([b[0], v]))
    }

    /// Krawczyk's operator over `y` about its middle.
    fn step(&mut self, y: Box2) -> Result<Step, TeethError> {
        self.charge(2)?;
        let [fx, fy] = self.fillet.eval(Jet2::variable(y[0]));
        let [gx, gy] = self.flank.eval(Jet2::variable(y[1]));
        let value = [fx.f - gx.f, fy.f - gy.f];
        if value.iter().any(|g| g.lo > 0.0 || g.hi < 0.0) {
            return Ok(Step::Empty);
        }
        // The partials over `y`, by rows: the equation `k`'s in the unknown `j`.
        let rows = [[fx.d1, -gx.d1], [fy.d1, -gy.d1]];
        let image = [
            fx.d1.mag().max(fy.d1.mag()) * width(y[0]),
            gx.d1.mag().max(gy.d1.mag()) * width(y[1]),
        ];
        let mid = y.map(Ivl::mid);
        let columns = [[fx.d1.mid(), fy.d1.mid()], [-gx.d1.mid(), -gy.d1.mid()]];
        let Some(c) = columns.inverse_of_columns() else {
            return Ok(Step::Open(y, image));
        };
        let at = self.at(mid[0], mid[1])?;
        let (cm, _) = contraction(&c, &rows);
        let k = k_operator(&mid, &c, &at, &cm, &y);
        if !k.iter().all(|x| x.is_finite()) {
            return Ok(Step::Open(y, image));
        }
        if k.iter().zip(&y).all(|(a, b)| a.lo > b.lo && a.hi < b.hi) {
            return Ok(Step::Proved(Proved { root: k, region: y }));
        }
        Ok(match meet(k, y) {
            Some(kept) => Step::Open(kept, image),
            None => Step::Empty,
        })
    }

    /// The proved root's box, tightened by Krawczyk's operator over it (it holds every root
    /// in it, so the one root stays inside) until a step no longer shrinks it, at most
    /// [`TIGHTEN`] steps.
    fn tighten(&mut self, mut root: Box2) -> Result<Box2, TeethError> {
        for _ in 0..TIGHTEN {
            let next = match self.step(root)? {
                Step::Proved(p) => meet(p.root, root),
                Step::Open(kept, _) => meet(kept, root),
                Step::Empty => None,
            };
            let Some(next) = next else { break };
            let shrunk = next.iter().zip(&root).any(|(a, b)| width(*a) < width(*b));
            root = next;
            if !shrunk {
                break;
            }
        }
        Ok(root)
    }
}

/// `x` widened by an eighth of its width on each side, so a root on an edge of a box is
/// inside the box its proof runs on.
fn widened(x: Box2) -> Box2 {
    x.map(|e| {
        let pad = width(e) / 8.0;
        Ivl::new(e.lo - pad, e.hi + pad)
    })
}

/// The root of `fillet(phi) = flank(v)` with the least angle in `phi_range × v_range`.
///
/// A stack of boxes, starting with the whole, the box of least angle taken first. Each is
/// first cut to the flank's heights at the radii the fillet reaches over its angles, and
/// dropped where none is or the two pieces' polar angles cannot agree; then it is widened by an eighth on each side (`Y`) and Krawczyk's operator `K` is formed over `Y`
/// about its middle, the preconditioner the inverse of the middle of the system's partials
/// over `Y`: a box where `F(Y)` misses zero, or `K(Y) ∩ Y` is empty, holds no root and is
/// dropped; one with `K(Y)` strictly inside `Y` holds exactly one root in `Y`, in
/// `K(Y) ∩ Y`, kept when that lies inside the whole box; another is cut to `K(Y) ∩ Y` when
/// that halves it, else halved where the system's image over it is larger. Once a root is
/// kept, a box above its angle or inside its `Y` is dropped. The kept root's box is
/// tightened by the operator, and the join is its middle.
///
/// # Errors
/// [`TeethRefusal::NoJoin`] when every box is dropped with no root;
/// [`TeethError::NotProved`] ([`Proof::Join`]) when a box cannot be halved, or a root's box
/// meets the edge of the whole, or two roots cannot be ordered by angle;
/// [`TeethError::Exhausted`] and [`TeethError::Stopped`] from the budget and the stop.
pub(crate) fn crossing(
    fillet: &Fillet,
    flank: &Flank,
    phi_range: Extent1d,
    v_range: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossing, TeethError> {
    let unproved = TeethError::NotProved(Proof::Join);
    let whole = [
        Ivl::new(phi_range.min(), phi_range.max()),
        Ivl::new(v_range.min(), v_range.max()),
    ];
    let mut search = Search {
        fillet,
        flank,
        budget,
        stop,
    };
    let mut best: Option<Proved> = None;
    let mut waiting = vec![whole];
    while let Some(b) = waiting.pop() {
        let Some(b) = search.narrow(b)? else { continue };
        if best.is_some_and(|p| b[0].lo > p.root[0].hi || within(b, p.region)) {
            continue;
        }
        let image = match search.step(widened(b))? {
            Step::Empty => continue,
            Step::Proved(p) => {
                if !within(p.root, whole) {
                    if meet(p.root, whole).is_some() {
                        return Err(unproved);
                    }
                    continue;
                }
                best = match best {
                    None => Some(p),
                    Some(q) if within(p.root, q.region) || within(q.root, p.region) => {
                        // One root, by its uniqueness in each region: keep the tighter box.
                        Some(if width(p.root[0]) < width(q.root[0]) {
                            p
                        } else {
                            q
                        })
                    }
                    Some(q) if p.root[0].hi < q.root[0].lo => Some(p),
                    Some(q) if p.root[0].lo > q.root[0].hi => Some(q),
                    Some(_) => return Err(unproved),
                };
                continue;
            }
            Step::Open(kept, image) => {
                let halved =
                    |c: &Box2| width(c[0]) <= 0.5 * width(b[0]) && width(c[1]) <= 0.5 * width(b[1]);
                if let Some(cut) = meet(kept, b).filter(halved) {
                    waiting.push(cut);
                    continue;
                }
                image
            }
        };
        let (mut low, mut high) = (b, b);
        let (lo_e, hi_e) = if image[1] > image[0] {
            (&mut low[1], &mut high[1])
        } else {
            (&mut low[0], &mut high[0])
        };
        let e = *lo_e;
        let m = e.mid();
        if !(m > e.lo && m < e.hi) {
            return Err(unproved);
        }
        *lo_e = Ivl::new(e.lo, m);
        *hi_e = Ivl::new(m, e.hi);
        // The box of least angle is popped first.
        waiting.push(high);
        waiting.push(low);
    }
    let found = best.ok_or_else(|| refused(TeethRefusal::NoJoin))?;
    let proved = search.tighten(found.root)?;
    Ok(Crossing {
        phi: proved[0].mid(),
        v: proved[1].mid(),
        proved,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ext(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap_or_else(|| panic!("{lo} > {hi}"))
    }

    #[test]
    fn no_join_only_when_every_box_is_excluded() {
        // A fillet about a pitch circle of 10 and a flank of a pitch circle of 1: the flank's
        // points over these heights lie within radius 2 of the axis, the fillet's beyond 9.
        let fillet = Fillet::new(10.0, 1.0, -0.5, 0.2, ext(0.1, 0.3));
        let flank = Flank::new(1.0, 1.0, 0.5, 0.75_f64.sqrt(), ext(-0.25, 0.5));
        let mut budget = Budget::unlimited();
        let got = crossing(
            &fillet,
            &flank,
            ext(0.1, 0.3),
            ext(-0.25, 0.5),
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got, Err(refused(TeethRefusal::NoJoin)));
        assert!(budget.used() > 0);
    }

    #[test]
    fn a_spent_budget_or_a_stop_ends_the_search() {
        let fillet = Fillet::new(10.0, 1.0, -0.5, 0.2, ext(0.1, 0.3));
        let flank = Flank::new(1.0, 1.0, 0.5, 0.75_f64.sqrt(), ext(-0.25, 0.5));
        let mut budget = Budget::new(1);
        let got = crossing(
            &fillet,
            &flank,
            ext(0.1, 0.3),
            ext(-0.25, 0.5),
            &mut budget,
            &Stop::new(),
        );
        assert!(matches!(got, Err(TeethError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = crossing(
            &fillet,
            &flank,
            ext(0.1, 0.3),
            ext(-0.25, 0.5),
            &mut Budget::unlimited(),
            &stop,
        );
        assert!(matches!(got, Err(TeethError::Stopped(_))), "{got:?}");
    }
}
