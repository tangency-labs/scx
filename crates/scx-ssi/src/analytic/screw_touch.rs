// Written for solidcorex. Apache-2.0.
//! Where a screw-swept wall's profile touches a cylinder on the screw's axis (row `PF7888`): the
//! pin's `procedural_sweep::cylinder_section::touch` (#36481, #37001), its reading made up front
//! from the profile alone.
//!
//! The wall stands as far from the axis along a row of its net as the profile does at that row
//! ([`super::screw`]), so the wall touches the cylinder where the profile's distance from the axis
//! has an extremum at the radius. A profile that lies along the radius for a length is no touch
//! (a coil with a straight side on a rod: the two share a strip), and one that passes the radius
//! crosses it. The three are told apart by two polynomials on each Bezier piece, held in Bernstein
//! form in intervals ([`NurbsCurve::radial_gap`](scx_nurbs::NurbsCurve::radial_gap)): the squared
//! distance `d` from the axis less the radius's square, times the squared weight,
//! `f = w^2 (d^2 - R^2)`, whose sign is that of `d - R`; and `g = f' w - 2 f w'`, `w^3` times the
//! rate of `d^2`, whose sign is that of `d`'s own rate. The convexity of `f` tells nothing of `d`'s
//! extrema where the weight changes, so those are read from `g`. The window is halved until each
//! stretch is one of
//!
//! - **clear**: `f` of one sign and farther from the radius than [`Asked::clear`], the error of
//!   the surfaces and the tolerance together;
//! - **one way**: `g` of one strict sign, so `d` only grows, or only falls, along it;
//! - **turning**: `g`'s own rate of one strict sign, that which turns `d` back toward the side the
//!   profile is on, so `d` has at most one extremum in it and that one is nearest the radius.
//!
//! A stretch within that distance of the radius that is neither of the last two is a strip. The
//! place of each stretch nearest the radius is then known, and which ways `d` runs from it, so the
//! stretches in order part into valleys, each with one lowest place ([`Valleys`]). Two
//! valleys are two only where the profile is clear of the radius between them. A valley's lowest
//! place is the touch, where it is within the distance. A turn inside a stretch is placed by
//! bisection of the profile's own derivative, to a rounded parameter: where the profile stands
//! within the distance there it is the touch, and how far it stands from the radius is the curve's
//! deviation; else the stretch is no touch only where all of it is proved clear, and the profile
//! is not told where that fails. So a profile that comes within error and tolerance of the radius, from either side,
//! touches it, and one that passes by more crosses it.
//!
//! | pin | here |
//! |---|---|
//! | `ContactReading::Exact`: the caller asks for the helix, runs its check, and asks again without it | no second try: the profile alone decides |
//! | one band, no wider than the tolerance allows, inside the window | each band its touch; one at the window's end too, where the wall ends (a circle's own start), the same place at both ends once |
//! | the band is no strip: the profile's angle at half way is at least a quarter of that at its ends, sampled | `g`'s differences of one strict sign wherever `d` turns |

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::binomial;
use scx_nurbs::{Approach, NurbsCurve};

use super::screw::{Asked, MIN_SINE, Root};

/// The most halvings of a piece.
pub(super) const DEPTH: u32 = 48;

/// Bisection steps to an extremum: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// A sine that is rounding: the profile runs square to the radius there.
const LEVEL: f64 = 1e-12;

/// A stretch of the profile's parameter with `f`'s Bernstein coefficients and the weight's.
struct Stretch {
    v: [f64; 2],
    gap: Vec<Ivl>,
    weight: Vec<Ivl>,
    depth: u32,
}

/// What a stretch shows by itself.
enum Reads {
    /// Farther from the radius than the clearance, on this side of it.
    Clear(f64),
    /// The distance from the axis only grows along it (`1`), or only falls (`-1`).
    OneWay(f64),
    /// The distance has at most one extremum in it, a least one (`1`) or a most (`-1`), and passes
    /// the radius to the other side by no more than the clearance.
    Turns(f64),
    /// Within the clearance all along and neither of those, or not to be told.
    Strip,
    /// Neither: its halves tell.
    Halve,
}

/// The sign every number of `x` has, 0 where there is none.
fn strict(x: impl IntoIterator<Item = Ivl>) -> f64 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for x in x {
        (lo, hi) = (lo.min(x.lo), hi.max(x.hi));
    }
    if lo > 0.0 && lo <= hi {
        1.0
    } else if hi < 0.0 && lo <= hi {
        -1.0
    } else {
        0.0
    }
}

impl Stretch {
    fn reads(&self, radius: f64, clear: f64) -> Reads {
        let (r, c) = (Ivl::from(radius), Ivl::from(clear));
        let w = |pick: fn(f64, f64) -> f64, from: f64| {
            let end = |x: &Ivl| if from > 0.0 { x.lo } else { x.hi };
            Ivl::from(self.weight.iter().map(end).fold(from, pick)).square()
        };
        // `|d^2 - R^2| > 2 R c + c^2` puts `d` farther than `c` from the radius; under
        // `2 R c - c^2` it is within `c`.
        let (w_most, w_least) = (w(f64::max, 0.0), w(f64::min, f64::INFINITY));
        let past = ((Ivl::from(2.0) * r * c + c * c) * w_most).hi;
        let within = ((Ivl::from(2.0) * r * c - c * c) * w_least).lo;
        let sign = strict(self.gap.iter().copied());
        if sign != 0.0 && self.gap.iter().all(|x| x.mig() > past) {
            return Reads::Clear(sign);
        }
        let Some(rate) = self.rate() else {
            return Reads::Strip;
        };
        let way = strict(rate.iter().copied());
        if way != 0.0 {
            return Reads::OneWay(way);
        }
        let turn = strict(rate.windows(2).filter_map(|c| match c {
            &[a, b] => Some(b - a),
            _ => None,
        }));
        let least = |x: &Ivl| if turn > 0.0 { x.lo } else { -x.hi };
        if turn != 0.0 && self.gap.iter().map(least).all(|x| x >= -within) {
            return Reads::Turns(turn);
        }
        if self.gap.iter().all(|x| x.mag() <= within) || self.depth >= DEPTH {
            return Reads::Strip;
        }
        Reads::Halve
    }

    /// The Bernstein coefficients of `g = f' w - 2 f w'` over the stretch (module docs), its rates
    /// by the stretch's own fraction: of degree `3 p - 1` for a weight of degree `p`. `None` for a
    /// degree whose binomials are no doubles.
    fn rate(&self) -> Option<Vec<Ivl>> {
        let rise = |c: &[Ivl]| -> Vec<Ivl> {
            let n = Ivl::from((c.len().max(1) - 1) as f64);
            let steps = c.windows(2);
            steps
                .filter_map(|c| match c {
                    &[a, b] => Some((b - a) * n),
                    _ => None,
                })
                .collect()
        };
        let own = product(&rise(&self.gap), &self.weight)?;
        let weights = product(&self.gap, &rise(&self.weight))?;
        let two = Ivl::from(2.0);
        Some(
            own.iter()
                .zip(&weights)
                .map(|(&a, &b)| a - two * b)
                .collect(),
        )
    }

    /// Its halves, the first first; `None` where its parameters have no middle. They are parted at
    /// the parameter the middle rounds to, not at half the stretch: over a few units in the last
    /// place the two are far apart.
    fn halve(&self) -> Option<[Self; 2]> {
        let [a, b] = self.v;
        let mid = 0.5 * a + 0.5 * b;
        if !(a < mid && mid < b) {
            return None;
        }
        let at = (Ivl::from(mid) - Ivl::from(a)) / (Ivl::from(b) - Ivl::from(a));
        let ((g0, g1), (w0, w1)) = (parted(&self.gap, at), parted(&self.weight, at));
        let part = |v, gap, weight| Self {
            v,
            gap,
            weight,
            depth: self.depth + 1,
        };
        Some([part([a, mid], g0, w0), part([mid, b], g1, w1)])
    }

    /// Whether it is proved farther from the radius than the clearance on `side` of it all along:
    /// halved until each part shows it. `false` where one does not.
    fn clears(self, side: f64, radius: f64, clear: f64) -> bool {
        // perf: a turn past the clearance leaves a part or two open at each halving.
        let mut stack = vec![self];
        while let Some(s) = stack.pop() {
            match s.reads(radius, clear) {
                Reads::Clear(sign) if sign == side => {}
                Reads::Clear(_) | Reads::Strip => return false,
                _ if s.depth >= DEPTH => return false,
                _ => match s.halve() {
                    Some(parts) => stack.extend(parts),
                    None => return false,
                },
            }
        }
        true
    }
}

/// The Bernstein coefficients of the product of two polynomials given by theirs, none of them
/// empty.
fn product(a: &[Ivl], b: &[Ivl]) -> Option<Vec<Ivl>> {
    let (m, n) = (a.len().checked_sub(1)?, b.len().checked_sub(1)?);
    let mut out = vec![Ivl::from(0.0); m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            let c = Ivl::from(binomial(m, i)?) * Ivl::from(binomial(n, j)?)
                / Ivl::from(binomial(m + n, i + j)?);
            let to = out.get_mut(i + j)?;
            *to = *to + c * x * y;
        }
    }
    Some(out)
}

/// The Bernstein coefficients of a polynomial piece on both sides of the place `at` of its own
/// fraction, enclosed.
pub(super) fn parted(c: &[Ivl], at: Ivl) -> (Vec<Ivl>, Vec<Ivl>) {
    let before = Ivl::from(1.0) - at;
    let mut row = c.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        left.push(a);
        right.push(b);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                &[x, y] => Some(x * before + y * at),
                _ => None,
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The profile asked for its touches.
pub(super) struct Profile<'a> {
    pub(super) n: &'a NurbsCurve<3>,
    pub(super) at: &'a Asked,
}

impl Profile<'_> {
    pub(super) fn point(&self, v: f64, from: Approach) -> Option<Point3> {
        self.n.point(v, from).ok().map(Point3::from_array)
    }

    /// How much farther than the radius it stands from the axis at `v`.
    pub(super) fn off(&self, v: f64, from: Approach) -> Option<f64> {
        let q = self.point(v, from)? - self.at.o;
        let off = (q - self.at.k * q.dot(self.at.k)).length() - self.at.radius;
        off.is_finite().then_some(off)
    }

    /// The sine of its angle with the circle of its own distance from the axis at `v`, positive
    /// where that grows.
    pub(super) fn sine(&self, v: f64, from: Approach) -> Option<f64> {
        let [p, d] = self.n.derivs::<2>(v, from).ok()?;
        let q = Point3::from_array(p) - self.at.o;
        let (q, d) = (q - self.at.k * q.dot(self.at.k), Vec3::from_array(d));
        let sine = q.dot(d) / (q.length() * d.length());
        sine.is_finite().then_some(sine)
    }

    /// About the place in `[a, b]`, a stretch that turns toward `side` ([`Reads::Turns`]), nearest
    /// the radius: as near as the parameters there tell, which may be an end of it far from the
    /// turn. `None` where it runs level at both ends: the place is not told.
    fn turn(&self, [a, b]: [f64; 2], side: f64) -> Option<f64> {
        let sine = |v, from| Some(side * self.sine(v, from)?);
        let (at_a, at_b) = (sine(a, Approach::Above)?, sine(b, Approach::Below)?);
        match [at_a.abs() <= LEVEL, at_b.abs() <= LEVEL] {
            [true, true] => return None,
            [true, false] => return Some(a),
            [false, true] => return Some(b),
            [false, false] => {}
        }
        // The rate only grows to that side, so one that leaves already at the start does all
        // along, and one that still nears at the end did.
        if at_a > 0.0 {
            return Some(a);
        }
        if at_b < 0.0 {
            return Some(b);
        }
        let (mut a, mut b) = (a, b);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * a + 0.5 * b;
            if !(a < mid && mid < b) {
                break;
            }
            if sine(mid, Approach::Above)? < 0.0 {
                a = mid;
            } else {
                b = mid;
            }
        }
        Some(0.5 * a + 0.5 * b)
    }
}

/// The valleys of the profile's distance from the radius on its side, over stretches read in
/// order: each a run of them along which it falls to one lowest place and grows from there.
struct Valleys<'a> {
    of: &'a Profile<'a>,
    side: f64,
    /// The valley the last stretch ran in: its lowest place, and whether the profile leaves
    /// from it already.
    open: Option<(f64, bool)>,
    lowest: Vec<f64>,
}

impl Valleys<'_> {
    /// A stretch over `[a, b]` with its place nearest the radius, `least`. `None` where the profile
    /// falls again after it left and is not clear of the radius between: no single touch.
    fn take(&mut self, [a, b]: [f64; 2], least: f64) -> Option<()> {
        let (falls, leaves) = (least > a, least < b);
        self.open = match self.open {
            Some((v, true)) if !falls => Some((v, true)),
            Some((_, true)) => {
                if !(self.side * self.of.off(a, Approach::Above)? > self.of.at.clear) {
                    return None;
                }
                self.close();
                Some((least, leaves))
            }
            Some((v, false)) if !falls => Some((v, leaves)),
            Some((_, false)) | None => Some((least, leaves)),
        };
        Some(())
    }

    fn close(&mut self) {
        self.lowest.extend(self.open.take().map(|(v, _)| v));
    }
}

/// Where the profile `n` passes the radius in its window when its distance from the axis is proved to
/// run one way wherever it comes near (row `PF11534`): once, or not at all. A thread's flank moved off
/// is such a profile, a cubic one, for which [`super::screw`] has no closed form. `None` for a profile
/// that turns near the radius or runs along it ([`touches`]), and for one that grazes it
/// ([`MIN_SINE`]).
///
/// The stretches are read as [`touches`] reads them. Between two that are clear the distance only grows,
/// or only falls, the same way in all, so it passes the radius no second time. An end of the window
/// within the clearance of the radius is the crossing where the profile does not reach it.
///
/// None of this, nor the sine at the one place, says how far the crossing moves when the surfaces stand
/// off the profile by their rounding ([`Asked::surfaces`]): on a steep profile many times that.
/// [`Root::stray`] bounds it. A point of the surfaces on both is at a parameter where the profile is
/// within the rounding of the radius; those are one stretch about the crossing, for the distance runs
/// one way there, and the profile's speed over it times its length is how far it gets. Twice the
/// rounding is taken, which leaves room for the distance's own.
pub(super) fn crosses_once(n: &NurbsCurve<3>, at: &Asked) -> Option<Vec<Root>> {
    let [lo, hi] = at.window;
    if !(lo < hi && at.clear > 0.0 && at.clear < at.radius) {
        return None;
    }
    let x = at.k.normalized()?.any_perp().as_vec();
    let y = at.k.cross(x);
    let profile = Profile { n, at };
    let inner = n.knot_vector().breakpoints().map(|(k, _)| k);
    let mut cuts = vec![lo];
    cuts.extend(inner.filter(|&k| k > lo && k < hi));
    cuts.push(hi);
    let mut way = 0.0;
    for w in cuts.windows(2) {
        let &[a, b] = w else { return None };
        let (gap, weight) = n.radial_gap(a, b, at.o, x, y, at.radius)?;
        let mut stack = vec![Stretch {
            v: [a, b],
            gap,
            weight,
            depth: 0,
        }];
        while let Some(s) = stack.pop() {
            match s.reads(at.radius, at.clear) {
                Reads::Clear(_) => {}
                Reads::OneWay(w) if way == 0.0 || way == w => way = w,
                Reads::Halve => stack.extend(s.halve()?),
                Reads::OneWay(_) | Reads::Turns(_) | Reads::Strip => return None,
            }
        }
    }
    if way == 0.0 {
        // Clear of the radius all along.
        return Some(Vec::new());
    }
    let ahead = |v, from| Some(way * profile.off(v, from)?);
    let (first, last) = (ahead(lo, Approach::Above)?, ahead(hi, Approach::Below)?);
    if first > at.clear || last < -at.clear {
        return Some(Vec::new());
    }
    // The neighbouring parameters, or the one end, where the distance passes `level`.
    let passes = |level: f64| -> Option<[f64; 2]> {
        if first >= level {
            return Some([lo; 2]);
        }
        if last <= level {
            return Some([hi; 2]);
        }
        let (mut a, mut b) = (lo, hi);
        loop {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                return Some([a, b]);
            }
            if ahead(m, Approach::Above)? < level {
                a = m;
            } else {
                b = m;
            }
        }
    };
    let [_, v] = passes(0.0)?;
    let off = 2.0 * at.surfaces;
    if !(off <= at.clear) {
        return None;
    }
    let ([from, _], [_, to]) = (passes(-off)?, passes(off)?);
    // It gets to one side or the other.
    let mut sides = [off; 2];
    for w in cuts.windows(2) {
        let &[a, b] = w else { return None };
        for (side, [p, q]) in sides.iter_mut().zip([[from, v], [v, to]]) {
            let over = q.min(b) - p.max(a);
            if over > 0.0 {
                *side += n.piece_bounds(a, b)?.speed.hi * over;
            }
        }
    }
    let stray = sides[0].max(sides[1]) * (1.0 + 8.0 * f64::EPSILON);
    let side = if v >= hi {
        Approach::Below
    } else {
        Approach::Above
    };
    (profile.sine(v, side)?.abs() > MIN_SINE).then_some(())?;
    Some(vec![Root {
        v,
        at: profile.point(v, side)?,
        side,
        touch: false,
        stray,
    }])
}

/// Where the profile `n` touches the cylinder of [`Asked::radius`] in the window, each place a
/// helix the surfaces are tangent along (module docs); none for a profile farther than
/// [`Asked::clear`] from the radius everywhere. `None` for any other: one that crosses the
/// radius, lies along it, or meets it at a crease or at an angle at its end.
pub(super) fn touches(n: &NurbsCurve<3>, at: &Asked) -> Option<Vec<Root>> {
    let [lo, hi] = at.window;
    if !(lo < hi && at.clear > 0.0 && at.clear < at.radius) {
        return None;
    }
    let x = at.k.normalized()?.any_perp().as_vec();
    let y = at.k.cross(x);
    let profile = Profile { n, at };
    // The profile's side of the radius where it is clear of it.
    let mut side = 0.0;
    let agrees = |side: &mut f64, s: f64| {
        let same = *side == 0.0 || *side == s;
        *side = s;
        same
    };
    // perf: a profile whose ends stand on two sides of the radius is a crossing at once.
    for off in [
        profile.off(lo, Approach::Above)?,
        profile.off(hi, Approach::Below)?,
    ] {
        if off.abs() > at.clear && !agrees(&mut side, off.signum()) {
            return None;
        }
    }
    let mut cuts = vec![lo];
    cuts.extend(
        n.knot_vector()
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    cuts.push(hi);
    let mut stretches: Vec<(Stretch, Reads)> = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else { return None };
        let (gap, weight) = n.radial_gap(a, b, at.o, x, y, at.radius)?;
        let mut stack = vec![Stretch {
            v: [a, b],
            gap,
            weight,
            depth: 0,
        }];
        // The first half is taken first, so the stretches come in order.
        while let Some(s) = stack.pop() {
            let reads = s.reads(at.radius, at.clear);
            match reads {
                Reads::Clear(sign) | Reads::Turns(sign) => {
                    if !agrees(&mut side, sign) {
                        return None;
                    }
                }
                Reads::OneWay(_) => {
                    // Farthest from the radius at an end of it.
                    let off = profile.off(s.v[1], Approach::Below)?;
                    if off.abs() > at.clear && !agrees(&mut side, off.signum()) {
                        return None;
                    }
                }
                Reads::Strip => return None,
                Reads::Halve => {
                    let [first, second] = s.halve()?;
                    stack.push(second);
                    stack.push(first);
                    continue;
                }
            }
            stretches.push((s, reads));
        }
    }
    if side == 0.0 {
        // Within the clearance all along: a strip.
        return None;
    }
    let mut valleys = Valleys {
        of: &profile,
        side,
        open: None,
        lowest: Vec::new(),
    };
    for (s, reads) in stretches {
        let v = s.v;
        let least = match reads {
            Reads::Clear(_) => {
                valleys.close();
                continue;
            }
            Reads::OneWay(way) if way == side => v[0],
            Reads::OneWay(_) => v[1],
            Reads::Turns(_) => {
                // The turn's parameter is a rounded one, and over a short stretch the profile may
                // go far within a rounding. A place within the clearance is a touch wherever the
                // turn is, as the stretch passes the radius by no more than that (`Reads::Turns`)
                // and rises from the place no higher. Any other says nothing of the turn, and the
                // stretch is clear only where that is proved of all of it.
                let near = profile.turn(v, side).filter(|&t| {
                    let from = if t >= v[1] {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let off = profile.off(t, from);
                    off.is_some_and(|off| side * off <= at.clear)
                });
                let Some(t) = near else {
                    if !s.clears(side, at.radius, at.clear) {
                        return None;
                    }
                    valleys.close();
                    continue;
                };
                t
            }
            Reads::Strip | Reads::Halve => return None,
        };
        valleys.take(v, least)?;
    }
    valleys.close();
    let mut out: Vec<Root> = Vec::new();
    for v in valleys.lowest {
        let from = if v >= hi {
            Approach::Below
        } else {
            Approach::Above
        };
        let off = side * profile.off(v, from)?;
        if off > at.clear {
            continue;
        }
        if !(off >= -at.clear && square(&profile, v)) {
            return None;
        }
        let p = profile.point(v, from)?;
        // A closed profile that starts at its touch ends there too: one place.
        if v >= hi
            && out
                .first()
                .is_some_and(|r| r.v <= lo && r.at.distance(p) <= at.clear)
        {
            continue;
        }
        out.push(Root {
            v,
            at: p,
            side: from,
            touch: true,
            stray: 0.0,
        });
    }
    Some(out)
}

/// Whether the profile runs square to the radius at `v`, on each side of it the window has: it
/// does not where it turns there at a crease, or meets the radius at an angle at the window's end.
fn square(profile: &Profile<'_>, v: f64) -> bool {
    let level = |from| profile.sine(v, from).is_some_and(|s| s.abs() <= MIN_SINE);
    let [lo, hi] = profile.at.window;
    (v <= lo || level(Approach::Below)) && (v >= hi || level(Approach::Above))
}
