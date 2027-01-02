// Written for solidcorex. Apache-2.0.
//! The hairpin a clear wedge forces, proved resolved (row PF2533, ruled 12-10).
//!
//! A clear wedge ([`super::Clear`]) proves that no strand reaches the corner through its lobe.
//! The two arms' strands meet in a hairpin past the wedge's `far` radius instead. The march
//! walks on past the corner only where that hairpin is resolved:
//! - on an arc about the corner beyond `far`, the two strands' sign changes of the height
//!   difference `f` are proved more than the resolution apart;
//! - every place in the annulus out to that arc where a zero of `f` may lie (a piece whose
//!   sign is not proved) is proved more than the resolution off every knot ray of both
//!   nets. On a knot ray the one-sided jets differ, so a zero there cannot be shown to
//!   belong to one strand.
//!
//! Where a run of pieces whose sign is not proved comes within the resolution of a knot ray,
//! the hairpin is read by the run's sides (ruled 12-10, fallback (c)), sampled
//! ([`Hairpin::Sampled`]), and the answer owes [`scx_num::cert::Owed::KnotRayStrand`]:
//! - opposite proved signs on its two sides (at a lobe's end, the arm beyond, across which
//!   `f` changes sign): an odd number of crossings, taken as one strand, as the pin's march
//!   takes it; the test goes on;
//! - the same sign on both sides: a tip by the ray, [`Hairpin::Open`].
//!
//! A lobe whose proved signs stay one sign out to the reach, apart from runs that each hold
//! a strand by that test, forces no hairpin there, and is walked across sampled too.
//!
//! Where no arc shows the strands apart, the walls stay within the resolution of each other
//! past the corner, and the branch ends at the corner (a touch at resolution). This is
//! decided from the enclosures before the walk continues.
//!
//! Over a piece of the lobe (angles `t0` to `t1`), `f` at radius `r` is
//! `f(0) + r L + r^2 Q / 2`, as the wedge proof reads it ([`Corner::piece`]): `L` from the
//! quadrants' one-sided gradients and `Q` from their Hessians enclosed over the boxes of
//! reach, each enclosed over the piece's directions, and `|f(0)|` plus the shift of each net's
//! expansion to its own corner at most `c`. So `f` has a proved sign over radii `ra` to `rb`
//! where `r L + r^2 Q / 2` stays more than `c` from zero there, for every pair of quadrants
//! the piece may lie in.

use scx_num::certified::gamma;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;

use super::{Cone, Corner, arc_box, linear_term};

/// How finely the arcs beyond `far` are spaced: each radius is this times the last.
const ARC_STEP: f64 = 1.189_207_115_002_721; // 2^(1/4)

/// How the hairpin a clear wedge forces is resolved ([`Corner::hairpin`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Hairpin {
    /// Proved: the strands apart on an arc, every possible zero before it off every knot ray.
    Proved,
    /// The strands proved apart on an arc, but a possible zero before it lies within the
    /// resolution of a knot ray (module docs): the pin's walk-on, sampled.
    Sampled,
    /// No arc within the reach shows the strands apart: the branch ends at the corner.
    Open,
}

/// One piece of a lobe with its enclosed terms ([`Corner::forms`]).
struct Piece {
    t0: f64,
    t1: f64,
    /// For every pair of quadrants the piece may lie in: `L` and `Q` over its directions.
    pairs: Vec<(Ivl, Ivl)>,
    c: f64,
}

impl Piece {
    /// The proved sign of `f` over the piece at radii `ra` to `rb` (module docs); `None`
    /// where it is not proved.
    fn sign(&self, ra: f64, rb: f64) -> Option<f64> {
        let mut sign = 0.0_f64;
        for &(l, q) in &self.pairs {
            // `g(r) = a r + b r^2` at its least or most over `[ra, rb]`: at an end, or at
            // the vertex where it lies inside.
            let ext = |a: f64, b: f64, most: bool| {
                let g = |r: f64| a * r + b * r * r;
                let mut v = [g(ra), g(rb)];
                if b != 0.0 {
                    let x = -a / (2.0 * b);
                    if x > ra && x < rb {
                        v[0] = if most { v[0].max(g(x)) } else { v[0].min(g(x)) };
                    }
                }
                if most { v[0].max(v[1]) } else { v[0].min(v[1]) }
            };
            let round = gamma(16) * (l.mag() * rb + q.mag() * rb * rb);
            let c = self.c + round;
            let here = if ext(l.lo, 0.5 * q.lo, false) > c {
                1.0
            } else if ext(l.hi, 0.5 * q.hi, true) < -c {
                -1.0
            } else {
                return None;
            };
            if sign != 0.0 && here != sign {
                return None;
            }
            sign = here;
        }
        (sign != 0.0).then_some(sign)
    }
}

impl Corner<'_> {
    /// The terms of `f` over the piece `t0` to `t1` within `reach` (module docs); `None`
    /// where an enclosure fails.
    fn forms(&self, t0: f64, t1: f64, reach: f64) -> Option<Piece> {
        let x = arc_box(t0, t1);
        let cone = Cone::Between(Vec2::new(cos(t0), sin(t0)), Vec2::new(cos(t1), sin(t1)));
        let [na, nb] = &self.nets;
        let qa = self.continued(na, &cone, reach)?;
        let qb = self.continued(nb, &cone, reach)?;
        let mut pairs = Vec::new();
        let mut hmag = 0.0_f64;
        for (ia, ha) in &qa {
            for (ib, hb) in &qb {
                let l = linear_term(na.quads.get(*ia)?.grad, nb.quads.get(*ib)?.grad, x);
                let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
                let q = m[0] * x[0].square()
                    + Ivl::from(2.0) * m[1] * x[0] * x[1]
                    + m[2] * x[1].square();
                pairs.push((l, q));
                for h in ha.iter().chain(hb) {
                    hmag = hmag.max(h.mag());
                }
            }
        }
        let gap = self.gap;
        let c = gap * (1.0 + 2.0 * self.slope) + (2.0 * reach + gap) * gap * hmag;
        (c.is_finite() && !pairs.is_empty()).then_some(Piece { t0, t1, pairs, c })
    }

    /// The hairpin the clear wedge of the lobe from angle `from` through `span` forces
    /// past radius `far`, read within `reach` at the resolution `res` (module docs).
    pub(super) fn hairpin(&self, from: f64, span: f64, far: f64, reach: f64, res: f64) -> Hairpin {
        // A piece of no width (two rays at one angle) holds one direction its neighbours'
        // boxes already hold, and its sign would split a run that lies across it.
        let cuts: Vec<(f64, f64)> = self
            .pieces(from, span)
            .into_iter()
            .filter(|&(t0, t1)| t1 > t0)
            .collect();
        let rays: Vec<f64> = self
            .nets
            .iter()
            .flat_map(|n| n.quads.iter().flat_map(|q| q.rays))
            .map(|v| atan2(v.y, v.x))
            .collect();
        // Shell by shell outward from `far`, each read over the boxes of its own outer
        // radius: every piece of a shell where a zero may lie is off every knot ray by more
        // than `res` (else the answer is sampled), until an arc on which the two strands are
        // proved apart.
        // perf: per lobe of a clear wedge, the lobe's pieces' terms per shell (a Hessian
        // enclosure per held quadrant per piece), until the arc is found.
        let mut inner = far;
        let mut near_ray = false;
        // No proved sign change inside the lobe so far: no hairpin within the reach yet. A run
        // off every ray may hold zeros as (a) allows; one by a ray is read by its sides.
        let mut one_signed = true;
        loop {
            let r = inner * ARC_STEP;
            if r.partial_cmp(&reach) != Some(core::cmp::Ordering::Less) {
                // Owed::KnotRayStrand: a lobe of one sign out to the reach, but for runs that
                // each hold a strand by the lobe's own sign test, forces no hairpin there; the
                // pin's march walks on across it (ruled 12-10).
                return if one_signed {
                    Hairpin::Sampled
                } else {
                    Hairpin::Open
                };
            }
            let Some(pieces): Option<Vec<Piece>> =
                cuts.iter().map(|&(t0, t1)| self.forms(t0, t1, r)).collect()
            else {
                return Hairpin::Open;
            };
            let signs: Vec<Option<f64>> = pieces.iter().map(|p| p.sign(inner, r)).collect();
            let shell = runs(&signs);
            if shell.lobe_changes {
                one_signed = false;
            }
            for run in &shell.unproved {
                let near = pieces.get(run.from..run.to).is_some_and(|ps| {
                    ps.iter().any(|p| {
                        !self.zero_free_near_rays(p.t0, p.t1, inner, r, &rays, res, SPLITS)
                    })
                });
                if near {
                    // Owed::KnotRayStrand (ruled 12-10, fallback (c)): a run where a zero may
                    // lie within `res` of a knot ray is not told apart from the ray. With
                    // opposite proved signs on its two sides it holds an odd number of
                    // crossings, taken as one strand as the pin's march takes it; the same
                    // sign on both sides is a tip by the ray, and the branch ends at the
                    // corner.
                    if !run.one_strand {
                        return Hairpin::Open;
                    }
                    near_ray = true;
                }
            }
            if apart(&pieces, r, res) {
                return if near_ray {
                    Hairpin::Sampled
                } else {
                    Hairpin::Proved
                };
            }
            inner = r;
        }
    }
}

/// The pieces of one shell whose sign is not proved, in runs ([`runs`]).
struct Shell {
    unproved: Vec<Run>,
    /// Two proved pieces of the lobe have opposite signs.
    lobe_changes: bool,
}

/// A run of neighbouring pieces `from..to` of a shell whose sign is not proved.
struct Run {
    from: usize,
    to: usize,
    /// The proved signs on its two sides are opposite: it holds an odd number of crossings,
    /// taken as one strand. At an end of the lobe the side beyond is the arm's, where `f`
    /// changes sign ([`Corner::arms`]): such a run is taken as the arm's strand, and a run
    /// over the whole lobe as its two arms' strands (an even count, as with no hairpin).
    one_strand: bool,
}

/// The runs of `signs` (each piece's proved sign over a shell, `None` where not proved).
fn runs(signs: &[Option<f64>]) -> Shell {
    let proved: Vec<f64> = signs.iter().flatten().copied().collect();
    let lobe_changes = proved.windows(2).any(|w| matches!(w, [a, b] if a != b));
    let mut unproved = Vec::new();
    let mut i = 0;
    while i < signs.len() {
        if signs.get(i).is_some_and(Option::is_some) {
            i += 1;
            continue;
        }
        let from = i;
        while signs.get(i).is_some_and(Option::is_none) {
            i += 1;
        }
        let before = from
            .checked_sub(1)
            .and_then(|k| signs.get(k).copied().flatten());
        let after = signs.get(i).copied().flatten();
        let one_strand = match (before, after) {
            (Some(a), Some(b)) => a != b,
            // At the lobe's end: the arm beyond.
            (None, Some(_)) => from == 0,
            (Some(_), None) => i == signs.len(),
            // The whole lobe: its two arms' strands, as a lobe forcing no hairpin has them.
            (None, None) => from == 0 && i == signs.len(),
        };
        unproved.push(Run {
            from,
            to: i,
            one_strand,
        });
    }
    Shell {
        unproved,
        lobe_changes,
    }
}

impl Corner<'_> {
    /// Over the piece of angles `t0` to `t1` and radii `ra` to `rb`, every place where a
    /// zero of `f` may lie is more than `res` off every knot ray in `rays`: where the sign is
    /// not proved and the piece comes that near a ray, it is halved in angle and radius, at
    /// most `depth` times.
    #[allow(clippy::too_many_arguments)]
    fn zero_free_near_rays(
        &self,
        t0: f64,
        t1: f64,
        ra: f64,
        rb: f64,
        rays: &[f64],
        res: f64,
        depth: usize,
    ) -> bool {
        let Some(p) = self.forms(t0, t1, rb) else {
            return false;
        };
        if p.sign(ra, rb).is_some() {
            return true;
        }
        let off = off_rays(&p, rays);
        if off >= 0.5 * core::f64::consts::PI || ra * sin(off) * (1.0 - gamma(16)) > res {
            return true;
        }
        if depth == 0 {
            return false;
        }
        let (tm, rm) = (0.5 * (t0 + t1), 0.5 * (ra + rb));
        [(t0, tm), (tm, t1)].iter().all(|&(a, b)| {
            [(ra, rm), (rm, rb)]
                .iter()
                .all(|&(r0, r1)| self.zero_free_near_rays(a, b, r0, r1, rays, res, depth - 1))
        })
    }
}

/// How many times a piece beside a knot ray is halved before a zero is taken to lie near
/// the ray ([`Corner::zero_free_near_rays`]).
const SPLITS: usize = 4;

/// The least angle from any of `rays` (angles) to the directions of the piece `p`; zero
/// where a ray lies on it.
fn off_rays(p: &Piece, rays: &[f64]) -> f64 {
    let tau = 2.0 * core::f64::consts::PI;
    rays.iter().fold(core::f64::consts::PI, |m, &ray| {
        let into = |t: f64| (t - ray).rem_euclid(tau);
        let (a, b) = (into(p.t0), into(p.t1));
        // `a > b`: the piece spans the ray.
        m.min(if a > b { 0.0 } else { a.min(tau - b) })
    })
}

/// On the arc of radius `r` the pieces' proved signs change exactly twice, and the proved
/// run between the changes is more than `res` long: the two strands are proved more than
/// `res` apart there.
fn apart(pieces: &[Piece], r: f64, res: f64) -> bool {
    let mut runs: Vec<(f64, f64, f64)> = Vec::new();
    for p in pieces {
        let Some(s) = p.sign(r, r) else { continue };
        match runs.last_mut() {
            Some(last) if last.0 == s => last.2 = p.t1,
            _ => runs.push((s, p.t0, p.t1)),
        }
    }
    match runs.as_slice() {
        // The chord between the run's ends: the zeros lie outside it.
        [_, (_, a, b), _] => 2.0 * r * sin(0.5 * (b - a)) * (1.0 - gamma(16)) > res,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::runs;

    /// The sign test on a synthetic lobe (ruled 12-10): an interior run between opposite proved
    /// signs holds one strand; between the same sign it is a tip and is not; a run at a lobe's
    /// end is the arm's strand; a run over the whole lobe is its two arms' strands.
    #[test]
    fn a_run_s_sides_tell_a_strand_from_a_tip() {
        let (p, m) = (Some(1.0), Some(-1.0));
        // + + ? ? - -: one strand.
        let s = runs(&[p, p, None, None, m, m]);
        assert_eq!(s.unproved.len(), 1);
        assert!(
            s.unproved
                .iter()
                .all(|r| r.one_strand && (r.from, r.to) == (2, 4))
        );
        // - - ? ? ? - -: the same sign both sides, a tip by the ray: not one strand.
        let s = runs(&[m, m, None, None, None, m, m]);
        assert!(!s.lobe_changes);
        assert!(
            s.unproved
                .iter()
                .all(|r| !r.one_strand && (r.from, r.to) == (2, 5))
        );
        // ? - - - ?: each end run is its arm's strand.
        let s = runs(&[None, m, m, m, None]);
        assert_eq!(s.unproved.len(), 2);
        assert!(s.unproved.iter().all(|r| r.one_strand));
        // ? ? ? ?: the whole lobe, its two arms' strands.
        let s = runs(&[None; 4]);
        assert!(!s.lobe_changes);
        assert!(
            s.unproved
                .iter()
                .all(|r| r.one_strand && (r.from, r.to) == (0, 4))
        );
        assert_eq!(s.unproved.len(), 1);
        // + ? + ? -: the proved signs change inside the lobe.
        assert!(runs(&[p, None, p, None, m]).lobe_changes);
    }

    /// Two gradients that agree to within their rounding margin (`64 * EPSILON * (|ga| + |gb|)`)
    /// must not prove a sign in [`Piece::sign`], while well-separated gradients still do.
    #[test]
    fn nearly_tangent_gradients_within_rounding_margin_do_not_prove_sign() {
        use super::{Piece, arc_box, linear_term};
        use scx_num::interval::Ivl;
        use scx_num::vector2d::Vec2;

        let x = arc_box(-0.01, 0.01);
        let ga = Vec2::new(1.0 + 32.0 * f64::EPSILON, 0.0);
        let gb = Vec2::new(1.0, 0.0);
        let p = Piece {
            t0: -0.01,
            t1: 0.01,
            pairs: vec![(linear_term(ga, gb, x), Ivl::from(0.0))],
            c: 0.0,
        };
        assert_eq!(p.sign(0.1, 1.0), None);

        let ga_far = Vec2::new(1.0 + 1e-6, 0.0);
        let p_far = Piece {
            t0: -0.01,
            t1: 0.01,
            pairs: vec![(linear_term(ga_far, gb, x), Ivl::from(0.0))],
            c: 0.0,
        };
        assert_eq!(p_far.sign(0.1, 1.0), Some(1.0));
    }
}
