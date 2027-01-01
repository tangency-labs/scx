// Written for solidcorex. Apache-2.0.
//! The two ends of a screw wall's profile at the radius of a cylinder on the axis, for the forms
//! that read the profile's crossings inside its window ([`super::screw::quadratic_crossings`],
//! [`super::sampled`]).
//!
//! An end within [`Asked::clear`] of the radius is on it as far as the tolerance tells. Which way
//! the profile runs there says what it is:
//!
//! - **It heads for the radius and ends:** the wall reaches the cylinder at its edge, a helix
//!   there, though the distance never changes its sign. One that cannot be held within the
//!   tolerance [`super::screw::helices`] sends the general way. Farther off than
//!   [`Asked::told`] there is none, also nearer than [`Asked::clear`]: the profile is the
//!   definition's own and exact, and only its net may come nearer. (Such an end with nothing else
//!   near the radius goes the general way in the callers: caution, not another answer.) Where the
//!   roundings show a crossing close by too that runs the same way, the two are one.
//! - **It comes from the radius, or runs level:** followed inward it crosses close by, and that
//!   crossing is the helix. Without one it turns back within the tolerance: a touch, for the
//!   general way.
//! - **Both ends are one point** (a closed profile): it runs on through its seam, so there is one
//!   crossing by the seam, wherever that lies. Where it turns back at the seam it only touches.
//!
//! **Close by** is the next crossing along the profile and no later one, reached without leaving the
//! radius by more than the tolerance on the way ([`Profile::beside`]): a profile that goes out and
//! crosses afterwards has two places at the radius, and the first needs its own answer. How near the
//! parameters are does not say it: a short knot span may hold any length of the profile, so two
//! parameters a rounding apart are one place only by the profile between them ([`Profile::one`]). Nor
//! does an equal parameter, where a rounding of it is a long way: a crossing found between two
//! neighbouring numbers is taken at one of them only where that is the same place
//! ([`Profile::held`]), and else the pair goes the general way. So the crossings read here are at
//! their parameters, and an equal one says one place.
//!
//! Two answers can't be right whatever the ends are, and go the general way: a profile within the
//! tolerance all along (a strip), and two crossings in a row that run the same way, where one
//! between them was passed over ([`alternate`]).

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use super::screw::{Asked, MAX_ROOTS, MIN_SINE, Root};
use super::screw_touch::{DEPTH, Profile, parted};

/// An end within [`Asked::clear`] of the radius: how far past the radius it stands, and the sine
/// of the profile's angle with the circle there, positive where its distance from the axis grows.
struct End {
    v: f64,
    from: Approach,
    at: Point3,
    off: f64,
    sine: f64,
}

impl End {
    /// Whether the profile heads for the radius as it leaves the window here, `outward` the sign
    /// of the parameter's way out.
    fn heads_out(&self, outward: f64) -> bool {
        self.off * self.sine * outward < 0.0
    }

    fn root(&self) -> Crossing {
        let root = Root {
            v: self.v,
            at: self.at,
            side: self.from,
            touch: false,
            stray: 0.0,
        };
        (root, self.sine)
    }
}

/// A crossing of the radius, and a number with the sign of the distance's slope there.
pub(super) type Crossing = (Root, f64);

/// Whether each crossing runs the other way than the one before it, round a `closed` profile's seam
/// too, as they do where none is missing.
fn alternate(roots: &[Crossing], closed: bool) -> bool {
    let seam = roots.last().filter(|_| closed).into_iter();
    let before = seam.chain(roots);
    let after = roots.iter().skip(usize::from(!closed));
    before.zip(after).all(|((_, a), (_, b))| a * b < 0.0)
}

/// The way along the profile from a place to its next crossing.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Way {
    Back,
    On,
}

/// For each of the profile's places ([`Profile::places`]) the crossing next to it on either side,
/// by its index, where the profile stays by the radius all the way to it.
pub(super) struct Beside {
    back: Vec<Option<usize>>,
    on: Vec<Option<usize>>,
}

impl Beside {
    pub(super) fn next(&self, place: usize, way: Way) -> Option<usize> {
        let of = match way {
            Way::Back => &self.back,
            Way::On => &self.on,
        };
        of.get(place).copied().flatten()
    }
}

impl Profile<'_> {
    /// The window's ends and the breaks between them, in order.
    pub(super) fn places(&self) -> Vec<f64> {
        let [lo, hi] = self.at.window;
        let breaks = self.n.knot_vector().breakpoints().map(|(k, _)| k);
        let mut places = vec![lo];
        places.extend(breaks.filter(|&k| k > lo && k < hi));
        places.push(hi);
        places
    }

    /// How far from the radius a place that stands `off` it may get on the way to its crossing: the
    /// tolerance, or for one between that and the net's distance ([`Asked::clear`]) the latter.
    pub(super) fn band(&self, off: f64) -> f64 {
        if off.abs() <= self.at.told {
            self.at.told
        } else {
            self.at.clear
        }
    }

    /// Whether the profile stays within `band` of the radius over `[a, b]`, a part of one knot
    /// span. Proved for any degree: the squared distance from the axis less the square of each side
    /// of the band, times the squared weight, is a polynomial, and its Bernstein form is halved in
    /// intervals until every part shows its sign. `false` too where the roundings decide.
    fn stays(&self, [a, b]: [f64; 2], band: f64) -> bool {
        let at = self.at;
        if !(a < b) {
            return a == b;
        }
        let Some(k) = at.k.normalized().filter(|_| band < at.radius) else {
            return false;
        };
        let x = k.any_perp().as_vec();
        let y = at.k.cross(x);
        let half = Ivl::from(0.5);
        [(at.radius + band, true), (at.radius - band, false)]
            .into_iter()
            .all(|(side, under)| {
                let Some((past, _)) = self.n.radial_gap(a, b, at.o, x, y, side) else {
                    return false;
                };
                let holds = |c: &Ivl| if under { c.hi <= 0.0 } else { c.lo >= 0.0 };
                let fails = |c: &Ivl| if under { c.lo > 0.0 } else { c.hi < 0.0 };
                // perf: a part that shows no sign at the last depth ends the search, so a few
                // parts for each halving.
                let mut stack = vec![(past, 0)];
                while let Some((c, depth)) = stack.pop() {
                    if c.iter().all(holds) {
                        continue;
                    }
                    let ends = [c.first(), c.last()];
                    if depth >= DEPTH || ends.into_iter().flatten().any(fails) {
                        return false;
                    }
                    let (first, second) = parted(&c, half);
                    stack.push((first, depth + 1));
                    stack.push((second, depth + 1));
                }
                true
            })
    }

    /// Whether `a` and `b`, in one knot span, are one place: the points are within the tolerance, and
    /// the profile stays so by the radius all the way between them. `false` where that is not told.
    pub(super) fn held(&self, a: f64, b: f64) -> bool {
        let told = self.at.told;
        let [p, q] = [a, b].map(|v| self.point(v, Approach::Above));
        a == b
            || p.zip(q).is_some_and(|(p, q)| p.distance(q) <= told)
                && self.stays([a.min(b), a.max(b)], told)
    }

    /// Whether the crossing `r` is at the parameter `v` to within its rounding: the parameters are,
    /// the points are within the tolerance, and so is the profile all the way between them, over
    /// the breaks in `places` ([`Self::places`]). `false` where that is not told.
    pub(super) fn one(&self, places: &[f64], r: &Root, v: f64) -> bool {
        if r.v == v {
            return true;
        }
        let told = self.at.told;
        let near = (r.v - v).abs() <= 1e-12 * (1.0 + v.abs())
            && self
                .point(v, Approach::Above)
                .is_some_and(|p| r.at.distance(p) <= told);
        if !near {
            return false;
        }
        let (a, b) = (r.v.min(v), r.v.max(v));
        let from = places.partition_point(|&k| k <= a);
        let breaks = places.iter().skip(from).copied().take_while(|&k| k < b);
        // perf: only the breaks between the two are read.
        let mut last = a;
        breaks.chain([b]).all(|k| {
            let part = [last, k];
            last = k;
            self.stays(part, told)
        })
    }

    /// Each place's next crossing on either side, of `roots` in order, where the profile stays
    /// within `band` of the radius on the way. A `closed` profile goes on through its seam.
    ///
    /// perf: each span is walked once from either side (twice for a closed profile), and only
    /// from a crossing on, as far as the profile stays.
    pub(super) fn beside(
        &self,
        places: &[f64],
        roots: &[Crossing],
        band: f64,
        closed: bool,
    ) -> Beside {
        // The crossing at each place, and the first and last inside the span before it.
        let mut held: Vec<(Option<usize>, Option<[usize; 2]>)> = Vec::with_capacity(places.len());
        let mut rest = roots.iter().enumerate().peekable();
        for &k in places {
            let (mut here, mut inside) = (None, None);
            while let Some((i, (r, _))) = rest.next_if(|(_, (r, _))| r.v <= k) {
                if r.v == k {
                    here = here.or(Some(i));
                } else {
                    inside = Some([inside.map_or(i, |[first, _]: [usize; 2]| first), i]);
                }
            }
            held.push((here, inside));
        }
        let place = |i: usize| places.get(i).copied();
        let walk = |way: Way| -> Vec<Option<usize>> {
            let n = places.len();
            let mut out = vec![None; n];
            let mut next: Option<usize> = None;
            for round in 0..=usize::from(closed) {
                if round > 0 && next.is_none() {
                    break;
                }
                for step in 0..n {
                    let (i, span) = match way {
                        Way::Back => (step, step),
                        Way::On => (n - 1 - step, n - step),
                    };
                    if step > 0 {
                        let inside = held.get(span).and_then(|h| h.1);
                        let from = match (inside, way) {
                            (Some([_, r]), Way::Back) | (Some([r, _]), Way::On) => {
                                next = Some(r);
                                roots.get(r).map(|(r, _)| r.v)
                            }
                            (None, Way::Back) => place(i - 1),
                            (None, Way::On) => place(i + 1),
                        };
                        next = next.filter(|_| {
                            from.zip(place(i))
                                .is_some_and(|(a, b)| self.stays([a.min(b), a.max(b)], band))
                        });
                    }
                    next = held.get(i).and_then(|h| h.0).or(next);
                    if let Some(o) = out.get_mut(i) {
                        *o = next;
                    }
                }
            }
            out
        };
        Beside {
            back: walk(Way::Back),
            on: walk(Way::On),
        }
    }

    /// Whether the crossing `r` next to the point `p` ([`Self::beside`]), where the profile has the
    /// sine `sine`, is close enough to be that point's own: a curve that slows down or
    /// speeds up evenly gets there within twice the way it would take straight on at the steeper of
    /// the two ends. Where both are as good as level ([`MIN_SINE`]) that is not told.
    pub(super) fn leads(&self, (p, sine): (Point3, f64), r: &Root) -> bool {
        let there = [Approach::Above, Approach::Below].map(|from| self.sine(r.v, from));
        let steepest = there
            .iter()
            .flatten()
            .fold(sine.abs(), |m, s| m.max(s.abs()));
        steepest > MIN_SINE && r.at.distance(p) * steepest <= 2.0 * self.at.clear
    }
}

/// `roots`, the crossings of the radius by the profile inside the window in order, and the
/// helices at the window's ends (module docs); and that slope at each end within
/// [`Asked::clear`] of the radius. `None` (the general way) for an end that touches the radius,
/// or meets it at a grazing angle ([`MIN_SINE`]), for a profile that crosses itself on the radius,
/// and for more crossings than any caller takes.
pub(super) fn with_ends(
    profile: &Profile<'_>,
    places: &[f64],
    mut roots: Vec<Crossing>,
) -> Option<(Vec<Crossing>, [Option<f64>; 2])> {
    let at: &Asked = profile.at;
    // One more than are taken, for a closed profile's at both its ends.
    if roots.len() > MAX_ROOTS + 1 {
        return None;
    }
    let read = |v: f64, from: Approach| -> Option<(Point3, Option<End>)> {
        let (p, off) = (profile.point(v, from)?, profile.off(v, from)?);
        if off.abs() > at.clear {
            return Some((p, None));
        }
        let end = End {
            v,
            from,
            at: p,
            off,
            sine: profile.sine(v, from)?,
        };
        Some((p, Some(end)))
    };
    let [lo, hi] = at.window;
    let (p_lo, first) = read(lo, Approach::Above)?;
    let (p_hi, last) = read(hi, Approach::Below)?;
    // A profile through one point of the radius twice, other than at its seam, crosses itself there:
    // whether that is one helix or two is for the general way.
    let closed = p_lo.distance(p_hi) <= at.clear;
    let again = |(i, (r, _)): (usize, &Crossing)| {
        let seam = |j: usize| closed && i == 0 && j + 1 == roots.len();
        let mut after = roots.iter().enumerate().skip(i + 1);
        after.any(|(j, (q, _))| q.at == r.at && !seam(j))
    };
    if roots.iter().enumerate().any(again) {
        return None;
    }
    let within = |end: &Option<End>| end.as_ref().is_some_and(|e| e.off.abs() <= at.told);
    if within(&first) && within(&last) {
        // perf: one more walk, for a profile near the radius at both its ends alone; it stops at the
        // first span that leaves.
        if places
            .windows(2)
            .all(|w| matches!(w, &[a, b] if profile.stays([a, b], at.told)))
        {
            return None;
        }
    }
    let slope = |end: &Option<End>| end.as_ref().map(|e| e.sine).filter(|s| s.abs() > MIN_SINE);
    let slopes = [slope(&first), slope(&last)];
    // The crossing next to an end inside the window, where it is that end's own.
    let next = |end: &Option<End>, way: Way| -> Option<usize> {
        let end = end.as_ref()?;
        // perf: one found at the end's own parameter needs no walk.
        let at_end = |i: usize| roots.get(i).filter(|(r, _)| r.v == end.v).map(|_| i);
        if let Some(i) = at_end(0).or_else(|| at_end(roots.len().checked_sub(1)?)) {
            return Some(i);
        }
        let place = match way {
            Way::On => 0,
            Way::Back => places.len() - 1,
        };
        let beside = profile.beside(places, &roots, profile.band(end.off), false);
        let i = beside.next(place, way)?;
        let (r, _) = roots.get(i)?;
        profile.leads((end.at, end.sine), r).then_some(i)
    };
    let (after, before) = (next(&first, Way::On), next(&last, Way::Back));
    if (first.is_some() || last.is_some()) && closed {
        let ([Some(from), Some(to)], Some(first), Some(last)) = (slopes, first, last) else {
            return None;
        };
        let here = match (after, before) {
            (None, None) => 0,
            (Some(a), Some(b)) if a != b => 2,
            _ => 1,
        };
        let twice = roots
            .first()
            .is_some_and(|(r, _)| profile.one(places, r, first.v))
            && roots
                .last()
                .is_some_and(|(r, _)| profile.one(places, r, last.v));
        if !(from * to > 0.0) || !(here == 1 || here == 2 && twice) {
            return None;
        }
        if here == 2 {
            roots.pop();
        }
        return alternate(&roots, true).then_some((roots, slopes));
    }
    // Whether the end is a helix of its own, by whether the crossing next to it is at it and the
    // slope there; `None` where it cannot be told.
    let own = |end: &End, slope: Option<f64>, outward: f64, next: Option<(bool, f64)>| {
        if next.is_some_and(|(at_end, _)| at_end) {
            return slope.map(|_| false);
        }
        if slope.is_some() && end.heads_out(outward) {
            // Two crossings in a row run opposite ways. One close by that runs the same way is this
            // one: the roundings put it short of the end, and the end short of the radius.
            if next.is_some_and(|(_, way)| way * end.sine > 0.0) {
                return Some(false);
            }
            return Some(end.off.abs() <= at.told);
        }
        next.is_some().then_some(false)
    };
    let of = |end: &Option<End>, i: Option<usize>| {
        let ((r, way), end) = (roots.get(i?)?, end.as_ref()?);
        Some((r.v == end.v, *way))
    };
    let (after, before) = (of(&first, after), of(&last, before));
    if let Some(end) = first
        && own(&end, slopes[0], -1.0, after)?
    {
        roots.insert(0, end.root());
    }
    if let Some(end) = last
        && own(&end, slopes[1], 1.0, before)?
    {
        roots.push(end.root());
    }
    alternate(&roots, closed).then_some((roots, slopes))
}
