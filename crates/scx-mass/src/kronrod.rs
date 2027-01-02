// Written for solidcorex. Apache-2.0.
//! Adaptive Gauss-Kronrod quadrature, the pin's rules and step control (`mass/integrator/
//! properties.rs`, `kronrod_integrate_with`), with an error estimate kept beside each value.
//!
//! - The pin's two rules: the 7-point Kronrod rule with its embedded 3-point Gauss rule (exact
//!   to degree 10 and 5) and the 15-point rule with its embedded 7-point Gauss rule (22 and
//!   13), their nodes and weights the pin's literals (72 §9's Gauss-Kronrod row), not
//!   re-derived. And two of ours for short pieces: the 3-point Gauss rule with its midpoint
//!   ([`K3`], 5 and 1) and the 5-point Kronrod rule with its 2-point Gauss rule ([`K5`], 7
//!   and 3). And the pin's fixed piece for an integrand shown polynomial of degree 5 at most
//!   ([`G3`], pin #23863): the 3-point Gauss rule alone, one piece, no estimate to judge.
//! - A caller names the rules from the cheapest: each but the last is tried once, on the whole
//!   range, and where its estimate is not accepted the next starts over. The last is the one
//!   that halves.
//! - A piece's error estimate is `|K - G|`, the error of the Gauss value; the Kronrod value
//!   kept is far more accurate on a smooth integrand, so the estimate bounds it with room.
//! - Each rule is summed about its centre value `c` as `half (2 c + sum w (f - c))`, so a
//!   constant integrand is integrated exactly whatever the weights' rounding (pin #15021).
//! - No node lies at a piece's end, so a piece that ends on a knot never reads across it. On a
//!   piece a few floats wide a node can round onto the end: the callers that read a spline there
//!   see to it ([`crate::narrow`]). Between a net's own knots so close the rules may differ or may
//!   agree on a wrong value; what is known of that is stated by `face::passed_by`.
//! - A piece is accepted when, per component, its estimate is within `accuracy` of the
//!   larger of its own value and its width's share of the component's floor, or within a few
//!   roundings of the integrand's own size. Otherwise it is halved, at most
//!   [`MAX_DEPTH`] times and [`MAX_PIECES`] pieces in one call. A piece too narrow to halve
//!   (its nodes round onto its ends) is taken whole, its samples' size added to its error.
//! - Every piece charges its node count to the budget and checks the stop flag first.

use scx_num::budget::{Budget, Stop};

use crate::rounding::{Sums, U, gamma, larger};

/// One rule: the nodes on `[0, 1)` (the centre first, then each `±x`), the Kronrod
/// weights and the embedded Gauss weights (zero off the Gauss nodes).
pub(crate) struct Rule {
    nodes: &'static [f64],
    kronrod: &'static [f64],
    gauss: &'static [f64],
    /// Whether a sample's rounding is read at the centre and the outermost nodes only, not
    /// at every node (see [`Sample::rounds`]).
    sparse: bool,
}

impl Rule {
    /// The integrand evaluations a piece takes.
    pub(crate) const fn evaluations(&self) -> u64 {
        (2 * self.nodes.len() - 1) as u64
    }

    /// The roundings in the rule's sum of differences from the centre: each difference,
    /// its product by a weight, the weight's own rounding, and the additions.
    const fn sum_roundings(&self) -> u32 {
        (2 * self.nodes.len() + 1) as u32
    }

    /// Whether the node at index `i` of [`Rule::nodes`] reads the sample's rounding.
    fn rounds_at(&self, i: usize) -> bool {
        !self.sparse || i == 0 || i + 1 == self.nodes.len()
    }

    /// How far past the outermost node a piece's end lies, as a fraction of the half width.
    pub(crate) fn past_last_node(&self) -> f64 {
        1.0 - self.nodes.last().copied().unwrap_or(0.0)
    }

    /// The nodes on the piece about `mid`, each with its Kronrod weight there.
    fn on(&self, mid: f64, half: f64) -> impl Iterator<Item = (f64, f64)> {
        let sides = |x: f64| [Some(-x), (x > 0.0).then_some(x)].into_iter().flatten();
        self.nodes
            .iter()
            .zip(self.kronrod)
            .flat_map(move |(&x, &w)| sides(x).map(move |x| (mid + x * half, w * half)))
    }

    /// The node nearest the centre, as a fraction of the half width.
    fn nearest(&self) -> f64 {
        self.nodes.get(1).copied().unwrap_or(1.0)
    }
}

/// The 3-point rule with its embedded midpoint (the 3-point Gauss rule is the midpoint's
/// Kronrod extension): exact to degree 5 and 1. For a piece so short that the integrand is
/// all but constant on it, where the larger rules resolve nothing more.
pub(crate) const K3: Rule = Rule {
    nodes: &[0.0, 0.774_596_669_241_483_377_035_853_079_956_480],
    kronrod: &[8.0 / 9.0, 5.0 / 9.0],
    gauss: &[2.0, 0.0],
    sparse: false,
};

/// The 3-point Gauss rule alone, its own estimate (pin #23863, `gauss3_integrate`): exact
/// to degree 5, and its estimate zero by construction, so one piece is accepted whole and
/// never halved. Only for an integrand shown polynomial of degree 5 at most on the range; its
/// rounding is counted as every rule's is.
pub(crate) const G3: Rule = Rule {
    nodes: &[0.0, 0.774_596_669_241_483_377_035_853_079_956_480],
    kronrod: &[8.0 / 9.0, 5.0 / 9.0],
    gauss: &[8.0 / 9.0, 5.0 / 9.0],
    sparse: false,
};

/// The 5-point Gauss-Kronrod rule on `[-1, 1]`: the nodes `0`, `±1/sqrt(3)` (the 2-point Gauss
/// rule's) and `±sqrt(6/7)`. For a piece most likely smooth enough for it, before a larger
/// rule: the 2-point value that its estimate is judged by is exact to degree 3 only, so a piece
/// it passes is all but a cubic.
pub(crate) const K5: Rule = Rule {
    nodes: &[
        0.0,
        0.577_350_269_189_625_764_509_148_780_501_957,
        0.925_820_099_772_551_461_566_566_776_583_999,
    ],
    kronrod: &[28.0 / 45.0, 27.0 / 55.0, 98.0 / 495.0],
    gauss: &[0.0, 1.0, 0.0],
    sparse: true,
};

/// The 7-point Gauss-Kronrod rule on `[-1, 1]`: the nodes `0, ±x1, ±x2, ±x3`
/// (`x2 = sqrt(3/5)`, a Gauss node), the Kronrod weights and the 3-point Gauss weights.
pub(crate) const K7: Rule = Rule {
    nodes: &[
        0.0,
        0.434_243_749_346_802_558_002_071_502_844_628,
        0.774_596_669_241_483_377_035_853_079_956_480,
        0.960_491_268_708_020_283_423_507_092_629_080,
    ],
    kronrod: &[
        0.450_916_538_658_474_142_345_110_087_045_571,
        0.401_397_414_775_962_222_905_051_818_618_432,
        0.268_488_089_868_333_440_728_569_280_666_710,
        0.104_656_226_026_467_265_193_823_857_192_073,
    ],
    gauss: &[8.0 / 9.0, 0.0, 5.0 / 9.0, 0.0],
    sparse: false,
};

/// The 15-point Gauss-Kronrod rule on `[-1, 1]` and its embedded 7-point Gauss rule.
pub(crate) const K15: Rule = Rule {
    nodes: &[
        0.0,
        0.207_784_955_007_898_467_600_689_403_773_245,
        0.405_845_151_377_397_166_906_606_412_076_961,
        0.586_087_235_467_691_130_294_144_845_693_013,
        0.741_531_185_599_394_439_863_864_773_280_788,
        0.864_864_423_359_769_072_789_712_788_640_926,
        0.949_107_912_342_758_524_526_189_684_047_851,
        0.991_455_371_120_812_639_206_854_697_526_329,
    ],
    kronrod: &[
        0.209_482_141_084_727_828_012_999_174_891_714,
        0.204_432_940_075_298_892_414_161_999_234_649,
        0.190_350_578_064_785_409_913_256_402_421_014,
        0.169_004_726_639_267_902_826_583_426_598_550,
        0.140_653_259_715_525_918_745_189_590_510_238,
        0.104_790_010_322_250_183_839_876_322_541_518,
        0.063_092_092_629_978_553_290_700_663_189_204,
        0.022_935_322_010_529_224_963_732_008_058_970,
    ],
    gauss: &[
        0.417_959_183_673_469_387_755_102_040_816_327,
        0.0,
        0.381_830_050_505_118_944_950_369_775_488_975,
        0.0,
        0.279_705_391_489_276_667_901_467_771_423_780,
        0.0,
        0.129_484_966_168_869_693_270_611_432_679_082,
        0.0,
    ],
    sparse: true,
};

/// The most bisections of one piece.
pub(crate) const MAX_DEPTH: u32 = 48;
/// The most pieces one call evaluates.
pub(crate) const MAX_PIECES: u32 = 100_000;
/// The most components an integrand has.
pub(crate) const MAX_COMPONENTS: usize = 24;
/// A piece whose estimate is within this many roundings of its integrand's size passes:
/// there is nothing left to resolve.
const ROUNDING_PASS: f64 = 64.0 * f64::EPSILON;
/// A piece whose rules differ by no more than their samples' reported rounding can make
/// them differ passes too: the rules' weights sum to `2` each on `[-1, 1]`, so samples each
/// off by at most `m` move the difference by at most `4 m` times the half width. Halving
/// cannot resolve it, and the rounding is added to the piece's error (research 75 §13.77).
const SAMPLE_PASS: f64 = 4.0;

/// Why an integral stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Fail {
    /// The step control gave up: the depth or the piece bound.
    Step,
    /// The integrand was not finite.
    NotFinite,
    /// The budget ran out.
    Exhausted(u64),
    /// The stop flag was set.
    Cancelled,
    /// The integrand asked for its range to be cut first ([`crate::turn`], which answers it: no
    /// caller of its own sees it).
    Cut,
}

/// The budget and stop flag one measurement charges and checks, and the evaluations it took.
pub(crate) struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The evaluations a first attempt may take before it gives up, and what it has taken.
    allowance: Option<u64>,
    spent: u64,
    /// Whether a run was still missing where an integral stopped looking for it ([`Travel`]).
    missed: bool,
    noise: Noise,
}

/// The worst an integrand's samples round by, far above what they report and, most often, above
/// what they do round by, where [`Tol::noise`] reads it. A piece that meets its accuracy is taken
/// and it is not read. One that does not, its rules differing by no more than this can make them
/// ([`SAMPLE_PASS`]), is taken too, and then its error holds this for every component. The error is
/// estimated even so, as every piece's is: the nodes are bounded, and nothing between them.
#[derive(Default)]
pub(crate) struct Noise {
    /// The largest at the nodes read or, of a whole integral, the error of the pieces taken for it
    /// alone.
    pub(crate) rounds: [f64; MAX_COMPONENTS],
    /// The largest change of the integrand along the outer coordinate at those nodes.
    pub(crate) along: [f64; MAX_COMPONENTS],
}

/// Reads into a [`Noise`] the largest over a rule's nodes, every one of them, each paid for before
/// it is read; `false` where one has no bound, and then the noise takes nothing.
pub(crate) type ReadNoise<'f> =
    dyn Fn(Nodes<'_>, &mut Noise, &mut Meter<'_>) -> Result<bool, Fail> + 'f;

impl<'a> Meter<'a> {
    pub(crate) fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            allowance: None,
            spent: 0,
            missed: false,
            noise: Noise::default(),
        }
    }

    /// Lets the work from now on take at most `work` evaluations before it gives up with
    /// [`Fail::Step`]; `None` lifts the limit.
    pub(crate) fn allow(&mut self, work: Option<u64>) {
        self.allowance = work;
        self.spent = 0;
    }

    /// The budget's use so far: what a memo entry records as its fill's work.
    pub(crate) const fn used(&self) -> u64 {
        self.budget.used()
    }

    /// The budget's units left: what a search with a budget of its own may take at most.
    pub(crate) const fn remaining(&self) -> u64 {
        self.budget.remaining()
    }

    /// Whether an integral since the last call stated a missed run by its estimate alone
    /// ([`Owed::MissedRun`](scx_num::cert::Owed::MissedRun)).
    pub(crate) fn take_missed(&mut self) -> bool {
        std::mem::take(&mut self.missed)
    }

    /// States that a trim may pass a line of its surface where no search showed it, and that the
    /// error holds that by an estimate alone, as [`Meter::take_missed`] tells.
    pub(crate) const fn miss(&mut self) {
        self.missed = true;
    }

    /// What the pieces taken for their noise alone state since the last call.
    pub(crate) fn take_noise(&mut self) -> Noise {
        std::mem::take(&mut self.noise)
    }

    /// The stop flag, for a search with a budget of its own.
    pub(crate) const fn stop(&self) -> &'a Stop {
        self.stop
    }

    /// Checks the stop flag, for a walk that does no work to charge.
    pub(crate) fn poll(&self) -> Result<(), Fail> {
        self.stop.check().map_err(|_| Fail::Cancelled)
    }

    /// Charges `work` to the budget alone: no part of what an attempt's step control took.
    pub(crate) fn charge_aside(&mut self, work: u64) -> Result<(), Fail> {
        self.stop.check().map_err(|_| Fail::Cancelled)?;
        self.budget
            .charge(work)
            .map_err(|e| Fail::Exhausted(e.limit))
    }

    /// Charges `work` after checking the stop flag.
    pub(crate) fn charge(&mut self, work: u64) -> Result<(), Fail> {
        self.stop.check().map_err(|_| Fail::Cancelled)?;
        self.spent = self.spent.saturating_add(work);
        if self.allowance.is_some_and(|a| self.spent > a) {
            return Err(Fail::Step);
        }
        self.budget
            .charge(work)
            .map_err(|e| Fail::Exhausted(e.limit))
    }
}

/// What an integrand writes at one point: its values and, for each, a bound of their own
/// error (an inner integral's estimate), integrated beside the values but not judged; and,
/// where `rounds` is set, a bound of their rounding.
///
/// The rounding is read at every node of [`K3`] and [`K7`] and at the centre and the two
/// outermost nodes of [`K5`] and [`K15`] (whose integrand is the costly inner one), and a piece's is its width
/// times the largest read: the rounding bound is a smooth size (the terms' absolute
/// values), not a value to resolve, and so is held by its largest over the piece's reach
/// (72 §14.31).
pub(crate) struct Sample<'s> {
    pub(crate) value: &'s mut [f64],
    pub(crate) error: &'s mut [f64],
    pub(crate) rounding: &'s mut [f64],
    pub(crate) rounds: bool,
    /// How fast the integrand's own coordinate runs here, where [`Tol::travel`] asks.
    pub(crate) speed: &'s mut f64,
    /// How far the point stands from where `G` is integrated from, with its sign, where
    /// [`Tol::travel`] asks.
    pub(crate) reach: &'s mut f64,
}

/// What is known without a rule of an integrand `G(x(t)) x'(t)`: how far `x` runs over a
/// piece, `x(hi) - x(lo)` from its ends.
///
/// The rules see `x'` at their nodes alone. A trim that passes a sphere's pole at a distance
/// `e` turns half a round within about `e` of it, and where the turn falls between a piece's end
/// and its outermost node both rules read only its tail: they agree, and the turn is left out
/// (PF8596). The Kronrod sum of `x'` then falls short of the known run by what was left out,
/// so a piece's is compared with it.
#[derive(Clone, Copy)]
pub(crate) struct Travel<'f> {
    /// `x(t)`, and how far the point there stands from where `G` is integrated from, signed.
    pub(crate) at: &'f dyn Fn(f64) -> (f64, f64),
    /// The part of `noise`'s bound that is the same on every piece, apart from it.
    pub(crate) least: f64,
    /// A bound of how far the rounding of `x` at the ends of a piece, and of `x'` at the nodes
    /// read, each given with its weight, can part the two, beside `least`.
    pub(crate) noise: &'f dyn Fn(f64, f64, Nodes<'_>) -> f64,
    /// A size of each component of `G` over its reach, far above it for a thin or cancelling body:
    /// where what is missed is nothing by this either, `g` is not read.
    pub(crate) size: &'f [f64],
    /// `G(x, reach)`'s components, for what is missed: at some `x` of the run, as far out as the
    /// piece's nodes and ends stand.
    pub(crate) g: &'f ReadG<'f>,
}

/// Reads `G`'s components at an `x` and a reach ([`Travel::g`]).
pub(crate) type ReadG<'f> = dyn Fn(f64, f64, &mut [f64], &mut Meter<'_>) -> Result<(), Fail> + 'f;

/// The nodes of a rule on a piece, each with its Kronrod weight there.
pub(crate) type Nodes<'n> = &'n mut dyn Iterator<Item = (f64, f64)>;

/// Where a piece is accepted: `accuracy` relative to the piece's value or to its width's
/// share of `floor` (per component, the size the component is held to over the whole range);
/// and, where `within_rounding` is set, wherever the rules differ by no more than the
/// samples' reported rounding can make them ([`SAMPLE_PASS`]).
#[derive(Clone, Copy)]
pub(crate) struct Tol<'f> {
    pub(crate) accuracy: f64,
    pub(crate) floor: &'f [f64],
    /// Whether the samples' reported rounding is a bound of their noise that halving cannot
    /// resolve: a pcurve's polygon rounding (research 75 §13.77). An inner integrand's is a
    /// smooth size held by its largest, far above the noise of its values, and is not.
    pub(crate) within_rounding: bool,
    /// Reads the worst the samples round by at a rule's nodes ([`Noise`]), for a piece its accuracy
    /// does not take.
    pub(crate) noise: Option<&'f ReadNoise<'f>>,
    /// The run a piece's rule must account for, where it is known.
    pub(crate) travel: Option<Travel<'f>>,
}

/// Adds `∫_a^b f` to `value` and its error estimate to `error`, per component (the first
/// `value.len()`), by the first of `rules` that is accepted on the whole range, or the last,
/// halving.
pub(crate) fn integrate<F>(
    rules: &[&Rule],
    range: (f64, f64),
    tol: Tol<'_>,
    value: &mut [f64],
    error: &mut [f64],
    meter: &mut Meter<'_>,
    f: F,
) -> Result<(), Fail>
where
    F: FnMut(f64, Sample<'_>, &mut Meter<'_>) -> Result<(), Fail>,
{
    let n = value.len().min(error.len()).min(MAX_COMPONENTS);
    // The component loops run over a length known when compiled, so they are straight
    // line; the components past `n` are zero throughout and never written out.
    match n {
        0 | 1 => integrate_n::<1, F>(rules, range, tol, (value, error), n, meter, f),
        2 => integrate_n::<2, F>(rules, range, tol, (value, error), n, meter, f),
        _ => integrate_n::<MAX_COMPONENTS, F>(rules, range, tol, (value, error), n, meter, f),
    }
}

/// [`integrate`] over `N >= n` components.
fn integrate_n<const N: usize, F>(
    rules: &[&Rule],
    (a, b): (f64, f64),
    tol: Tol<'_>,
    (value, error): (&mut [f64], &mut [f64]),
    n: usize,
    meter: &mut Meter<'_>,
    mut f: F,
) -> Result<(), Fail>
where
    F: FnMut(f64, Sample<'_>, &mut Meter<'_>) -> Result<(), Fail>,
{
    let width = b - a;
    if width.is_nan() || width <= 0.0 {
        return Ok(());
    }
    let mut floor = [0.0; N];
    for (f, t) in floor.iter_mut().zip(tol.floor.iter().take(n)) {
        *f = *t;
    }
    let Some((mut rule, mut rest)) = rules.split_first() else {
        return Err(Fail::Step);
    };
    let mut stack = vec![(a, b, 0_u32)];
    let mut pieces = 0_u32;
    let mut reached: Option<(f64, (f64, f64))> = None;
    let mut sought = 0_u32;
    let mut sums = Sums::<N>::ZERO;
    let mut rounded = [0.0; N];
    let mut centre = [0.0; N];
    let mut centre_err = [0.0; N];
    let mut at = [0.0; N];
    let mut at_err = [0.0; N];
    let mut at_round = [0.0; N];
    while let Some((lo, hi, depth)) = stack.pop() {
        pieces += 1;
        if pieces > MAX_PIECES {
            return Err(Fail::Step);
        }
        meter.charge(rule.evaluations())?;
        let w0 = rule.kronrod.first().copied().unwrap_or(0.0);
        let mid = 0.5 * (lo + hi);
        let half = 0.5 * (hi - lo);
        let mut kron = [0.0; N];
        let mut gauss = [0.0; N];
        let mut size = [0.0; N];
        let mut inner = [0.0; N];
        let mut spread = [0.0; N];
        let mut jump = [0.0; N];
        let mut read = (&mut centre, &mut centre_err, &mut at_round);
        let moves = sample(&mut f, mid, n, &mut read, true, meter)?;
        let mut most = at_round;
        let mut run = Run::<N>::default();
        if tol.travel.is_some() {
            run.add(w0, moves, &centre);
        }
        for ((s, i), (v, e)) in size
            .iter_mut()
            .zip(inner.iter_mut())
            .zip(centre.iter().zip(&centre_err))
        {
            *s = w0 * v.abs();
            *i = w0 * e;
        }
        for (i, &x) in rule.nodes.iter().enumerate().skip(1) {
            let wk = rule.kronrod.get(i).copied().unwrap_or(0.0);
            let wg = rule.gauss.get(i).copied().unwrap_or(0.0);
            let rounds = rule.rounds_at(i);
            for side in [-1.0, 1.0] {
                let mut read = (&mut at, &mut at_err, &mut at_round);
                let moves = sample(&mut f, mid + side * x * half, n, &mut read, rounds, meter)?;
                if tol.travel.is_some() {
                    run.add(wk, moves, &at);
                }
                if rounds {
                    for (m, r) in most.iter_mut().zip(&at_round) {
                        *m = larger(*r, *m);
                    }
                }
                // Off the Gauss nodes the Gauss weight is zero: its product adds a zero
                // to a sum that is never `-0`, which leaves it as it is (a non-finite
                // sample is refused by the size sums either way).
                if wg != 0.0 {
                    for ((g, v), c) in gauss.iter_mut().zip(&at).zip(&centre) {
                        *g += wg * (v - c);
                    }
                }
                let sums = kron.iter_mut().zip(size.iter_mut()).zip(inner.iter_mut());
                let reads = at.iter().zip(&at_err).zip(&centre);
                let abs = spread.iter_mut().zip(jump.iter_mut());
                for (((k, s), inn), (((v, e), c), (sp, j))) in sums.zip(reads.zip(abs)) {
                    let off = v - c;
                    *k += wk * off;
                    *s += wk * v.abs();
                    *inn += wk * e;
                    *sp += wk * off.abs();
                    *j = larger(off.abs(), *j);
                }
            }
        }
        // A sample's value or error that is not finite makes its size or error sum so.
        if !size
            .iter()
            .zip(&inner)
            .fold(true, |ok, (s, i)| ok & s.is_finite() & i.is_finite())
        {
            return Err(Fail::NotFinite);
        }
        let share = (hi - lo) / width;
        // A piece too narrow to halve (at most two roundings wide, as where a trim crosses a
        // knot a rounding past it) has nodes that round onto its ends or past them, across
        // the break that may bound it: its rules cannot be told apart and halving cannot
        // help. It is taken whole, its estimate widened by twice its samples' size, which
        // bounds its integral from either side of the break.
        let narrow = !(lo < mid && mid < hi);
        let mut accepted = true;
        for (((((k, g), c), s), fl), m) in kron
            .iter_mut()
            .zip(gauss.iter_mut())
            .zip(&centre)
            .zip(&size)
            .zip(&floor)
            .zip(&most)
        {
            let kv = half * (2.0 * c + *k);
            let gv = half * (2.0 * c + *g);
            *k = kv;
            let estimate = if narrow {
                (kv - gv).abs() + 2.0 * half * s
            } else {
                (kv - gv).abs()
            };
            *g = estimate;
            let floor = fl * share;
            let held = tol.accuracy * kv.abs().max(floor);
            let rounding = ROUNDING_PASS * half * s;
            let own = if tol.within_rounding {
                SAMPLE_PASS * half * m
            } else {
                0.0
            };
            if estimate.is_nan()
                || (!narrow && estimate > held && estimate > rounding && estimate > own)
            {
                accepted = false;
            }
        }
        // perf: asked only of a piece not taken, so no other integral pays for it.
        if let (false, Some(read)) = (accepted, tol.noise) {
            let piece = (&kron, &gauss, &size, &floor);
            accepted = within_noise(
                (tol, read),
                (rule, mid, half, share),
                piece,
                &mut most,
                meter,
            )?;
        }
        if let (true, Some(travel)) = (accepted, tol.travel) {
            // The pieces come in order, each from where the last one accepted ended.
            let from = match reached {
                Some((t, x)) if t == lo => x,
                _ => (travel.at)(lo),
            };
            let to = (travel.at)(hi);
            reached = Some((hi, to));
            run.stand(from.1);
            run.stand(to.1);
            let missed = to.0 - from.0 - half * run.sum;
            let least = travel.least + gamma(RUN_ROUNDINGS) * half * run.abs;
            // perf: most pieces differ by no more than `least`, or by nothing at `G`'s size; the
            // rest of the noise is read off the chart at every node, and `G` at three more points.
            let rough = |i: usize| {
                let size = travel.size.get(i).copied().unwrap_or(0.0) * run.reach.abs();
                missed.abs() * larger(size, run.most.get(i).copied().unwrap_or(0.0))
            };
            let matters = missed.abs() > least
                && gauss.iter().take(n).enumerate().any(|(i, g)| rough(i) > *g)
                && missed.abs() > least + (travel.noise)(lo, hi, &mut rule.on(mid, half));
            if matters {
                // Where the run is missing the nodes stand away from the turn, and `G` may all but
                // vanish at every one of them: it is read along the run too.
                for part in ALONG_RUN {
                    let mut there = [0.0; N];
                    let x = from.0 + part * (to.0 - from.0);
                    let g = there.get_mut(..n).unwrap_or(&mut []);
                    (travel.g)(x, run.reach, g, meter)?;
                    for (m, v) in run.most.iter_mut().zip(&there) {
                        *m = larger(v.abs(), *m);
                    }
                }
                let parts = gauss.iter_mut().zip(&kron).zip(&size).zip(&floor);
                for ((((g, k), s), fl), m) in parts.zip(&run.most).take(n) {
                    let lost = missed.abs() * m;
                    if lost.partial_cmp(g) != Some(std::cmp::Ordering::Greater) {
                        continue;
                    }
                    // What the nodes did not see is in the error, and is looked for where it is
                    // more than the piece may be off by. At the last halving it is stated as it is.
                    *g = lost;
                    let held = tol.accuracy * k.abs().max(fl * share);
                    if lost > held && lost > ROUNDING_PASS * half * s {
                        if !narrow && depth < MAX_DEPTH && sought < MOST_SOUGHT {
                            accepted = false;
                        } else {
                            meter.missed = true;
                        }
                    }
                }
            }
            sought += u32::from(!accepted);
        }
        if accepted {
            // The piece's rounding (72 §14.31): the samples' own, the centre's doubling, the
            // sum and the half width's product (`gamma(3)` of the value), the rule's sum of
            // differences, and where the nodes fall. A node lands within `place` of where
            // the rule puts it on `[lo, hi]` (the centre's and half width's rounding, the
            // product's and the sum's) and moves its sample by the slope there times that:
            // to first order the slope at a node is its difference from the centre over
            // their distance, and at the centre the largest such, each at most over the
            // nearest node's distance. The half width's own rounding is the value's.
            let place = 2.0 * U * (mid.abs() + half);
            let g_sum = gamma(rule.sum_roundings());
            let nearest = rule.nearest();
            sums.add(&kron);
            let reads = kron.iter().zip(&spread).zip(most.iter().zip(&jump));
            for (r, ((k, sp), (m, j))) in rounded.iter_mut().zip(reads) {
                let rounding = 2.0 * half * m
                    + gamma(3) * k.abs()
                    + half * g_sum * sp
                    + place * (sp + w0 * j) / nearest;
                *r += rounding;
            }
            for (e, (g, i)) in error.iter_mut().zip(gauss.iter().zip(&inner)) {
                *e += g + half * i;
            }
            continue;
        }
        if let Some((next, after)) = rest.split_first() {
            (rule, rest) = (next, after);
            pieces = 0;
            stack.push((lo, hi, depth));
            continue;
        }
        if depth >= MAX_DEPTH {
            return Err(Fail::Step);
        }
        stack.push((mid, hi, depth + 1));
        stack.push((lo, mid, depth + 1));
    }
    // The pieces' compensated sum is added once: its bound, and the addition's rounding.
    let pieces = sums.each().zip(&rounded);
    for ((v, e), ((sum, bound), r)) in value.iter_mut().zip(error.iter_mut()).zip(pieces) {
        *v += sum;
        *e += r + bound + gamma(1) * v.abs();
    }
    Ok(())
}

/// Whether every component of a piece the accuracy does not take, of half width `half` and `share`
/// of the whole, has rules that differ by no more than its samples' noise can make them
/// ([`Noise`]), or passes without it. The piece is its value, its estimate, its samples' size and
/// the floor. The noise is read at every node of `rule`, those the rules' difference comes from, and
/// not at the few that report their rounding: between them it may peak. Where the piece is taken,
/// `most` is raised to the noise, for the error to hold.
#[cold]
#[inline(never)]
fn within_noise<const N: usize>(
    (tol, read): (Tol<'_>, &ReadNoise<'_>),
    (rule, mid, half, share): (&Rule, f64, f64, f64),
    (value, estimate, size, floor): (&[f64; N], &[f64; N], &[f64; N], &[f64; N]),
    most: &mut [f64; N],
    meter: &mut Meter<'_>,
) -> Result<bool, Fail> {
    let mut noise = Noise::default();
    if !read(&mut rule.on(mid, half), &mut noise, meter)? {
        return Ok(false);
    }
    let parts = value.iter().zip(estimate).zip(size.iter().zip(floor));
    let taken = parts
        .zip(most.iter().zip(&noise.rounds))
        .all(|(((v, e), (s, fl)), (m, x))| {
            let own = if tol.within_rounding { *m } else { 0.0 };
            *e <= tol.accuracy * v.abs().max(fl * share)
                || *e <= ROUNDING_PASS * half * s
                || *e <= SAMPLE_PASS * half * larger(*x, own)
        });
    if taken {
        for (m, x) in most.iter_mut().zip(&noise.rounds) {
            *m = larger(*x, *m);
        }
        for (all, a) in meter.noise.along.iter_mut().zip(&noise.along) {
            *all = larger(*a, *all);
        }
        for (all, (e, m)) in meter
            .noise
            .rounds
            .iter_mut()
            .zip(estimate.iter().zip(&*most))
        {
            *all += e + 2.0 * half * m;
        }
    }
    Ok(taken)
}

/// The halvings one integral makes for a missed run alone ([`Travel`]): a turn is found in at most
/// [`MAX_DEPTH`] of them, and a trim has few. Past them what is missed is stated, so that the
/// comparison never makes an integral give up.
const MOST_SOUGHT: u32 = 4 * MAX_DEPTH;

/// Where along a missing run `G` is read: off the middle and the ends, where a component that turns
/// with `x` may vanish.
const ALONG_RUN: [f64; 3] = [0.15, 0.45, 0.8];

/// The roundings of a piece's sum of speeds: each weighed, and the sum's.
const RUN_ROUNDINGS: u32 = 16;

/// A piece's Kronrod sum of the speeds [`Tol::travel`] is held to.
struct Run<const N: usize> {
    sum: f64,
    abs: f64,
    /// The largest of each component of `G` read.
    most: [f64; N],
    /// The farthest a node or an end stands from where `G` is integrated from, signed.
    reach: f64,
}

impl<const N: usize> Default for Run<N> {
    fn default() -> Self {
        Self {
            sum: 0.0,
            abs: 0.0,
            most: [0.0; N],
            reach: 0.0,
        }
    }
}

impl<const N: usize> Run<N> {
    fn add(&mut self, weight: f64, (speed, reach): (f64, f64), value: &[f64; N]) {
        self.sum += weight * speed;
        self.abs += weight * speed.abs();
        self.stand(reach);
        if speed == 0.0 {
            return;
        }
        for (m, v) in self.most.iter_mut().zip(value) {
            *m = larger((v / speed).abs(), *m);
        }
    }

    /// A node or an end that stands `reach` from where `G` is integrated from.
    fn stand(&mut self, reach: f64) {
        if reach.abs() > self.reach.abs() {
            self.reach = reach;
        }
    }
}

/// The value, error and rounding one sample is read into.
type Read<'r, const N: usize> = (&'r mut [f64; N], &'r mut [f64; N], &'r mut [f64; N]);

/// `f` at `x` into `read`, cleared first and checked finite; its rounding only if `rounds`.
/// Its speed and reach are returned.
fn sample<const N: usize, F>(
    f: &mut F,
    x: f64,
    n: usize,
    (value, error, rounding): &mut Read<'_, N>,
    rounds: bool,
    meter: &mut Meter<'_>,
) -> Result<(f64, f64), Fail>
where
    F: FnMut(f64, Sample<'_>, &mut Meter<'_>) -> Result<(), Fail>,
{
    // Whole arrays, so the clearing is straight-line; past `n` stays zero.
    value.fill(0.0);
    error.fill(0.0);
    if rounds {
        rounding.fill(0.0);
    }
    let (mut speed, mut reach) = (0.0, 0.0);
    let out = Sample {
        value: value.get_mut(..n).unwrap_or(&mut []),
        error: error.get_mut(..n).unwrap_or(&mut []),
        rounding: rounding.get_mut(..n).unwrap_or(&mut []),
        rounds,
        speed: &mut speed,
        reach: &mut reach,
    };
    f(x, out, meter)?;
    // The values and errors are checked by the piece's sums of their sizes (see
    // [`integrate`]); a rounding is read only where it is reported.
    if !rounds || rounding.iter().all(|v| v.is_finite()) {
        Ok((speed, reach))
    } else {
        Err(Fail::NotFinite)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;

    fn run(rule: &Rule, (a, b): (f64, f64), acc: f64, f: impl Fn(f64) -> f64) -> (f64, f64, u64) {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut meter = Meter::new(&mut budget, &stop);
        let (mut v, mut e) = ([0.0], [0.0]);
        let tol = Tol {
            accuracy: acc,
            floor: &[0.0],
            within_rounding: false,
            noise: None,
            travel: None,
        };
        integrate(
            &[rule],
            (a, b),
            tol,
            &mut v,
            &mut e,
            &mut meter,
            |x, s, _| {
                if let Some(y) = s.value.first_mut() {
                    *y = f(x);
                }
                Ok(())
            },
        )
        .map_or((f64::NAN, f64::NAN, 0), |()| (v[0], e[0], budget.used()))
    }

    /// Each rule integrates monomials exactly to its degree, in one piece (the pin's
    /// `kronrod_rules_are_exact_to_their_degrees`).
    #[test]
    fn rules_are_exact_to_their_degrees() {
        for (rule, degree) in [(&K3, 5_i32), (&G3, 5), (&K5, 7), (&K7, 10), (&K15, 22)] {
            for p in 0..=degree {
                let exact = 2.0 / f64::from(p + 1) * f64::from(i32::from(p % 2 == 0));
                let (v, _, work) = run(rule, (-1.0, 1.0), 1.0, |x| fmath::powi(x, p));
                assert!(
                    (v - exact).abs() <= 1e-14,
                    "degree {p}: {v} against {exact}"
                );
                assert_eq!(work, rule.evaluations());
            }
        }
    }

    /// A constant is integrated exactly, whatever the weights' rounding (pin #15021), and
    /// its stated error is the few roundings of the arithmetic's size that the rules'
    /// difference cannot see (research 72 §14.31): no longer zero, on purpose.
    #[test]
    fn a_constant_is_exact() {
        for rule in [&K3, &G3, &K5, &K7, &K15] {
            let (v, e, _) = run(rule, (0.0, 100.0), 1e-12, |_| 200.0);
            assert_eq!(v, 20000.0);
            assert!(e > 0.0 && e <= 8.0 * f64::EPSILON * v, "{e}");
        }
    }

    /// [`G3`]'s one piece integrates `x^n` exactly to degree 5, to rounding (three terms of
    /// at most `(b - a) M^n` in size, `M` the larger end's size, through fewer than 16
    /// roundings each), with no halving at any accuracy, and misses degree 6 by its error
    /// term `(b - a)^7 f^(6) / 2016000` (about 0.22 here): it is kept to integrands shown of
    /// degree 5 at most (the pin's `the_fixed_gauss_piece_is_exact_to_degree_five`).
    #[test]
    fn the_fixed_gauss_piece_is_exact_to_degree_five() {
        let (a, b) = (-0.5_f64, 2.0_f64);
        for n in 0..=6 {
            let (v, e, work) = run(&G3, (a, b), 1e-15, |x| fmath::powi(x, n));
            let exact = (fmath::powi(b, n + 1) - fmath::powi(a, n + 1)) / f64::from(n + 1);
            let err = (v - exact).abs();
            assert_eq!(work, G3.evaluations(), "degree {n}: one piece");
            if n <= 5 {
                let bound = gamma(32) * (b - a) * fmath::powi(b.abs().max(a.abs()), n);
                assert!(err <= bound, "degree {n}: {v} against {exact}");
                assert!(e <= bound, "degree {n}: error {e}");
            } else {
                assert!(err > 0.1, "degree {n}: {v} against {exact}");
            }
        }
        for c in [1.0, 100.0, 20_000.0, -50.0, 1.0 / 3.0] {
            let (v, _, _) = run(&G3, (a, b), 1e-15, |_| c);
            assert_eq!(v, (b - a) * c, "{c}");
        }
    }

    /// A smooth integrand is held to the accuracy asked, and the estimate covers the error.
    #[test]
    fn the_estimate_covers_the_error() {
        for acc in [1e-3, 1e-6, 1e-9, 1e-12] {
            let (v, e, _) = run(&K7, (0.0, 3.0), acc, fmath::exp);
            let exact = fmath::exp(3.0) - 1.0;
            assert!((v - exact).abs() <= acc * exact, "{acc}: {v}");
            assert!(
                (v - exact).abs() <= e.max(4.0 * f64::EPSILON * exact),
                "{acc}: {e}"
            );
        }
    }

    /// An integrand whose samples carry noise above the accuracy asked, and report a bound
    /// of it as their rounding, is refused by the step control unless the rounding is a
    /// noise bound to pass within; then it is accepted, and the stated error covers the
    /// noise's effect (research 75 §13.77).
    #[test]
    fn noise_within_the_reported_rounding_passes() {
        // A smooth integrand plus a deterministic noise of amplitude `NOISE`, which no
        // halving resolves: its rules differ by about the noise times the width at any depth.
        const NOISE: f64 = 1e-9;
        let noisy = |x: f64| {
            let bits = (x.to_bits() ^ (x.to_bits() >> 29)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            let unit = (bits >> 11) as f64 / (1_u64 << 53) as f64;
            1.0 + x + NOISE * (2.0 * unit - 1.0)
        };
        for within_rounding in [false, true] {
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut meter = Meter::new(&mut budget, &stop);
            let (mut v, mut e) = ([0.0], [0.0]);
            let tol = Tol {
                accuracy: 1e-14,
                floor: &[1.0],
                within_rounding,
                noise: None,
                travel: None,
            };
            let r = integrate(
                &[&K7],
                (0.0, 1.0),
                tol,
                &mut v,
                &mut e,
                &mut meter,
                |x, s, _| {
                    s.value.fill(noisy(x));
                    s.rounding.fill(NOISE);
                    Ok(())
                },
            );
            if within_rounding {
                assert_eq!(r, Ok(()));
                assert!((v[0] - 1.5).abs() <= e[0], "{} against 1.5, {}", v[0], e[0]);
                assert!(e[0] <= 16.0 * NOISE, "{}", e[0]);
            } else {
                assert_eq!(r, Err(Fail::Step));
            }
        }
    }

    /// The noise `f` gives at each node, each read paid one; `None` is a node with no bound.
    fn noise_of(
        f: impl Fn(f64) -> Option<f64>,
    ) -> impl Fn(Nodes<'_>, &mut Noise, &mut Meter<'_>) -> Result<bool, Fail> {
        move |nodes, noise, meter| {
            for (x, _) in nodes {
                meter.charge(1)?;
                let Some(r) = f(x) else { return Ok(false) };
                noise.rounds[0] = larger(r, noise.rounds[0]);
            }
            Ok(true)
        }
    }

    /// Noise ([`Noise`]) takes a piece only where its accuracy does not: a smooth integrand's result
    /// and error are the same bits with it, however large it is, and it is not read. One that does
    /// round so is taken, its error holding the noise. Noise too small to explain what the rules
    /// differ by takes nothing, nor does one with no bound at a single node, the first read or the
    /// last or one between.
    #[test]
    fn noise_is_stated_only_where_a_piece_is_taken_for_it() {
        const NOISE: f64 = 1e-9;
        let run = |rough: bool, read: Option<&ReadNoise<'_>>| {
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut meter = Meter::new(&mut budget, &stop);
            let (mut v, mut e) = ([0.0], [0.0]);
            let tol = Tol {
                accuracy: 1e-14,
                floor: &[1.0],
                within_rounding: false,
                noise: read,
                travel: None,
            };
            let r = integrate(
                &[&K15],
                (0.0, 1.0),
                tol,
                &mut v,
                &mut e,
                &mut meter,
                |x, s, _| {
                    let bits =
                        (x.to_bits() ^ (x.to_bits() >> 29)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
                    let unit = (bits >> 11) as f64 / (1_u64 << 53) as f64;
                    let off = if rough {
                        NOISE * (2.0 * unit - 1.0)
                    } else {
                        0.0
                    };
                    s.value.fill(1.0 + x + off);
                    Ok(())
                },
            );
            (r, v[0], e[0], meter.take_noise().rounds[0], budget.used())
        };
        let plain = run(false, None);
        for noise in [Some(1e-20), Some(NOISE), Some(1.0), None] {
            let with = run(false, Some(&noise_of(|_| noise)));
            assert_eq!(with.0, Ok(()));
            assert_eq!(with.1.to_bits(), plain.1.to_bits());
            assert_eq!(with.2.to_bits(), plain.2.to_bits());
            assert_eq!((with.3, with.4), (0.0, plain.4));
        }
        let (r, v, e, stated, used) = run(true, Some(&noise_of(|_| Some(NOISE))));
        assert_eq!((r, used), (Ok(()), 30));
        assert!(
            (v - 1.5).abs() <= e && (NOISE..=16.0 * NOISE).contains(&e),
            "{v} {e}"
        );
        assert!(stated >= NOISE && stated <= e, "{stated} of {e}");
        assert_eq!(run(true, None).0, Err(Fail::Step));
        let small = noise_of(|_| Some(NOISE * 1e-4));
        assert_eq!(run(true, Some(&small)).0, Err(Fail::Step));
        // one node in every piece without a bound
        for node in 0..15 {
            let missing = |nodes: Nodes<'_>, noise: &mut Noise, _: &mut Meter<'_>| {
                for (i, _) in nodes.enumerate() {
                    if i == node {
                        return Ok(false);
                    }
                    noise.rounds[0] = NOISE;
                }
                Ok(true)
            };
            assert_eq!(run(true, Some(&missing)).0, Err(Fail::Step), "{node}");
        }
    }

    /// Noise that peaks between the centre and the outermost nodes, where the samples report none of
    /// it: it is read at all fifteen, and the error holds the miss. Read at those three alone the
    /// piece stated 2.6e-12 and was off by 2.1e-11. The reads are paid: one unit less than they take
    /// runs out as itself, and a stop in the middle of them is heard.
    #[test]
    fn noise_that_peaks_between_the_reporting_nodes_is_read_there() {
        let g = |x: f64| 10_578_479.0 * x * x * ((1.0 - x * x) * (1.0 - x * x));
        let run = |grant: u64, stop_at: f64| {
            let mut budget = Budget::new(grant);
            let stop = Stop::new();
            let (mut v, mut e) = ([0.0], [0.0]);
            let read = noise_of(|x| {
                if x == stop_at {
                    stop.set();
                }
                Some(3e-16 * g(x) + 5e-16)
            });
            let tol = Tol {
                accuracy: 1e-13,
                floor: &[1.0],
                within_rounding: false,
                noise: Some(&read),
                travel: None,
            };
            let r = integrate(
                &[&K15],
                (-1.0, 1.0),
                tol,
                &mut v,
                &mut e,
                &mut Meter::new(&mut budget, &stop),
                |x, s, _| {
                    let y = 1.0 + 4.73e-8 * fmath::powi(x, 14);
                    s.value.fill((g(x) + y) - g(x));
                    s.rounding.fill(5e-16);
                    Ok(())
                },
            );
            (r, v[0], e[0], budget.used())
        };
        let (r, v, e, used) = run(1000, f64::NAN);
        let off = (v - (2.0 + 2.0 * 4.73e-8 / 15.0)).abs();
        assert_eq!((r, used), (Ok(()), 30));
        assert!(
            off > 1e-11 && off <= e && e < 1e-9,
            "off {off:e}, stated {e:e}"
        );
        assert!(matches!(run(29, f64::NAN).0, Err(Fail::Exhausted(_))));
        let fifth = K15.on(0.0, 1.0).nth(4).unwrap().0;
        let (r, .., used) = run(1000, fifth);
        assert_eq!((r, used), (Err(Fail::Cancelled), 20));
    }

    /// A non-finite integrand is reported, not bisected to the depth bound.
    #[test]
    fn a_non_finite_integrand_is_named() {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut meter = Meter::new(&mut budget, &stop);
        let (mut v, mut e) = ([0.0], [0.0]);
        let tol = Tol {
            accuracy: 1e-6,
            floor: &[0.0],
            within_rounding: false,
            noise: None,
            travel: None,
        };
        let r = integrate(
            &[&K7],
            (0.0, 1.0),
            tol,
            &mut v,
            &mut e,
            &mut meter,
            |_, s, _| {
                s.value.fill(f64::NAN);
                Ok(())
            },
        );
        assert_eq!(r, Err(Fail::NotFinite));
    }

    /// A piece one rounding wide, ending on a break the integrand jumps across (a trim
    /// crossing a knot a rounding past it, `crashes/2992`), is taken whole: its nodes round
    /// onto its ends or past them, so its rules disagree by the jump and halving cannot help.
    /// The estimate is widened by twice the samples' size: it covers the true integral, and
    /// is a few times the larger side's integral over the piece.
    #[test]
    fn a_piece_too_narrow_to_halve_is_taken_whole() {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut meter = Meter::new(&mut budget, &stop);
        let (mut v, mut e) = ([0.0], [0.0]);
        let tol = Tol {
            accuracy: 1e-12,
            floor: &[0.0],
            within_rounding: false,
            noise: None,
            travel: None,
        };
        let (a, b) = (16.0, 16.0_f64.next_up());
        let r = integrate(
            &[&K15],
            (a, b),
            tol,
            &mut v,
            &mut e,
            &mut meter,
            |x, s, _| {
                s.value.fill(if x < 16.0 { 1e6 } else { 1.0 });
                Ok(())
            },
        );
        assert_eq!(r, Ok(()));
        let truth = b - a;
        assert!(
            (v[0] - truth).abs() <= e[0],
            "{} against {truth}, {}",
            v[0],
            e[0]
        );
        assert!(e[0] <= 8.0 * 1e6 * truth, "{}", e[0]);
    }

    /// A stop flag set before the call cancels it; a spent budget exhausts it.
    #[test]
    fn stop_and_budget_are_checked_per_piece() {
        let tol = Tol {
            accuracy: 1e-6,
            floor: &[0.0],
            within_rounding: false,
            noise: None,
            travel: None,
        };
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let mut meter = Meter::new(&mut budget, &stop);
        let (mut v, mut e) = ([0.0], [0.0]);
        let r = integrate(
            &[&K7],
            (0.0, 1.0),
            tol,
            &mut v,
            &mut e,
            &mut meter,
            |_, _, _| Ok(()),
        );
        assert_eq!(r, Err(Fail::Cancelled));
        let stop = Stop::new();
        let mut budget = Budget::new(10);
        let mut meter = Meter::new(&mut budget, &stop);
        let r = integrate(
            &[&K15],
            (0.0, 1.0),
            tol,
            &mut v,
            &mut e,
            &mut meter,
            |_, _, _| Ok(()),
        );
        assert_eq!(r, Err(Fail::Exhausted(10)));
    }

    /// A rule before the last is tried once, on the whole range: accepted, only its nodes are
    /// taken; refused, what it read is left out and the result is the last rule's, bit for bit.
    #[test]
    fn a_smaller_rule_is_tried_once() {
        let of = |rules: &[&Rule], f: &dyn Fn(f64) -> f64| {
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let mut meter = Meter::new(&mut budget, &stop);
            let (mut v, mut e) = ([0.0], [0.0]);
            let tol = Tol {
                accuracy: 1e-9,
                floor: &[0.0],
                within_rounding: false,
                noise: None,
                travel: None,
            };
            let range = (0.0, 2.0);
            integrate(rules, range, tol, &mut v, &mut e, &mut meter, |x, s, _| {
                if let Some(y) = s.value.first_mut() {
                    *y = f(x);
                }
                Ok(())
            })
            .unwrap();
            (v, e, budget.used())
        };
        let cubic = |x: f64| x * x * x;
        let (v, e, work) = of(&[&K5, &K7], &cubic);
        assert!((v[0] - 4.0).abs() <= e[0] && e[0] <= 1e-13, "{v:?} {e:?}");
        assert_eq!(work, 5);
        let (v, e, work) = of(&[&K5, &K7], &fmath::exp);
        let (v7, e7, work7) = of(&[&K7], &fmath::exp);
        assert_eq!((v, e, work), (v7, e7, work7 + 5));
    }

    /// `G(x) x'` along a path that turns by a quarter round within `e` of its end (a trim beside
    /// a sphere's pole, PF8596): `x = atan(t / e)`, `G` a multiple of `cos x`, which falls to nothing
    /// where the nodes lie, so both rules read next to nothing and agree. Held to the path's known run, the piece is
    /// halved until the turn is read.
    #[test]
    fn a_turn_between_the_nodes_and_the_end_is_not_left_out() {
        let e = 1e-5;
        let at = |t: f64| fmath::atan2(t, e);
        // Small beside what the piece is held to away from the turn, as the tail is.
        let g = |x: f64| 1e-3 * fmath::cos(x);
        let want = 1e-3 * fmath::sin(at(1.0));
        let run = |held: bool| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let (mut value, mut error) = ([0.0], [0.0]);
            let noise = |_: f64, _: f64, _: Nodes<'_>| 1e-15;
            integrate(
                &[&K7],
                (0.0, 1.0),
                Tol {
                    accuracy: 1e-9,
                    floor: &[100.0],
                    within_rounding: true,
                    noise: None,
                    travel: held.then_some(Travel {
                        at: &|t| (at(t), 1.0),
                        least: 0.0,
                        noise: &noise,
                        size: &[1e-3],
                        g: &|x, _, out, _| {
                            out.fill(g(x));
                            Ok(())
                        },
                    }),
                },
                &mut value,
                &mut error,
                &mut meter,
                |t, out, _| {
                    let speed = e / (e * e + t * t);
                    *out.speed = speed;
                    if let Some(v) = out.value.first_mut() {
                        *v = g(at(t)) * speed;
                    }
                    Ok(())
                },
            )
            .unwrap();
            assert!(!meter.take_missed());
            ((value[0] - want).abs(), error[0])
        };
        let (off, stated) = run(false);
        assert!(off > 9e-4 && stated < 1e-7, "{off:e}, {stated:e}");
        let (off, stated) = run(true);
        assert!(off <= 1e-7 && off <= stated, "{off:e}, {stated:e}");
    }

    /// A path that jumps, which no halving resolves: the run left out is in the stated error,
    /// and nothing is refused. `G` all but vanishes wherever it is read (PF8596: 0.06 read, 56 in
    /// the turn), so it is weighed by its size over the path's reach; and along the line `G` is
    /// integrated from, where it is zero, nothing is stated.
    #[test]
    fn a_jump_no_halving_resolves_is_stated() {
        for reach in [1.0, 0.0] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            let (mut value, mut error) = ([0.0], [0.0]);
            let (at, noise) = (
                |t: f64| (f64::from(t > 0.3), reach),
                |_: f64, _: f64, _: Nodes<'_>| 1e-15,
            );
            integrate(
                &[&K7],
                (0.0, 1.0),
                Tol {
                    accuracy: 1e-9,
                    floor: &[1.0],
                    within_rounding: true,
                    noise: None,
                    travel: Some(Travel {
                        at: &at,
                        least: 0.0,
                        noise: &noise,
                        size: &[2.0],
                        g: &|_, reach, out, _| {
                            out.fill(2.0 * reach);
                            Ok(())
                        },
                    }),
                },
                &mut value,
                &mut error,
                &mut meter,
                |_, out, _| {
                    (*out.speed, *out.reach) = (1e-12, reach);
                    if let Some(v) = out.value.first_mut() {
                        *v = 1e-15 * reach;
                    }
                    Ok(())
                },
            )
            .unwrap();
            assert!((value[0] - 1e-15 * reach).abs() < 1e-20, "{value:?}");
            let stated = 2.0 * reach..=2.1 * reach;
            assert!(stated.contains(&error[0]), "{reach}: {error:?}");
            assert_eq!(meter.take_missed(), reach > 0.0);
        }
    }

    /// A run that falls short on every piece, however small (its ends rounded far above the
    /// noise given for them), is not halved without end: the integral is taken, right, and
    /// what the ends showed is stated.
    #[test]
    fn a_run_short_everywhere_is_stated_and_not_refused() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut meter = Meter::new(&mut budget, &stop);
        let (mut value, mut error) = ([0.0], [0.0]);
        // `x = t` in steps of 1e-6.
        let (at, noise) = (
            |t: f64| ((t * 1e6).floor() * 1e-6, 1.0),
            |_: f64, _: f64, _: Nodes<'_>| 0.0,
        );
        integrate(
            &[&K7],
            (0.0, 1.0 / 3.0),
            Tol {
                accuracy: 1e-12,
                floor: &[1.0],
                within_rounding: true,
                noise: None,
                travel: Some(Travel {
                    at: &at,
                    least: 0.0,
                    noise: &noise,
                    size: &[1.0],
                    g: &|_, _, out, _| {
                        out.fill(1.0);
                        Ok(())
                    },
                }),
            },
            &mut value,
            &mut error,
            &mut meter,
            |_, out, _| {
                *out.speed = 1.0;
                if let Some(v) = out.value.first_mut() {
                    *v = 1.0;
                }
                Ok(())
            },
        )
        .unwrap();
        assert!((value[0] - 1.0 / 3.0).abs() < 1e-14, "{value:?}");
        assert!(error[0] > 1e-8 && error[0] < 1e-3, "{error:?}");
        assert!(meter.take_missed() && !meter.take_missed());
        assert!(budget.used() < 20_000, "{}", budget.used());
    }
}
