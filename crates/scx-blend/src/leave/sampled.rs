// Written for solidcorex. Apache-2.0.
//! The Sample arm of the decision site `LeaveCross` (row PF3955, Owed 214): where a rail
//! leaves its face, solved as the pin's rail classification finds it
//! (`solidcore::query::face::p2::curve_on_classify_cached`, through `classify_rail`): in
//! `f64`, no proof.
//!
//! - The rail's foot at `t` is [`Blend::feet_settled_from`]'s (the certified station's
//!   Newton root without its proof, run on while the system falls), its rate along the
//!   rail [`Blend::feet_jet`]'s.
//! - An analytic face across (or a fence, or an iso line) is crossed in the window the
//!   certified path brackets: its ends' signs are proved, as they decide which boundaries
//!   the rail crosses at all (a rail running in the surface across, a smooth seam's double
//!   root, proves no sign change, and the `f64` feet would show one from rounding). Only the
//!   narrowing is sampled: regula falsi on the form's value at the `f64` feet (the Illinois
//!   step, a bisection where a step gains less than half) to a few ulps of `t`, in place of
//!   halving to a proved slope and interval Newton on certified stations and knots.
//! - A NURBS or procedural face across is crossed at the root Newton finds of the square
//!   system ([`super::patch`]) from the rail's `f64` feet and their rate; Krawczyk's test
//!   about that root is kept, as it decides where the crossing is a smooth seam's double
//!   root (read across the edge's fence), and a proved root's point and bound are the
//!   certified ones.
//! - Where that test proves nothing and no fence, iso line or graph reads the edge, the side
//!   of the edge itself the `f64` feet lie on is read ([`Leaver::beyond_edge`], row PF9706), at
//!   even stations. A rail that goes over the edge and comes back between two of them is not
//!   seen, so the boundary taken as the first may not be the first.
//!
//! A sampled crossing's bound is measured, not proved: the farthest the foot moves over
//! the root's window. The candidates, fences, seams, the screen and the first along the
//! march are the certified path's own code ([`super::leave_read`]). The proof owed is the
//! certified narrowing (a proved slope, interval Newton on certified stations), which scx
//! has under Prove: a re-run under `Proofs::Prove` settles it.

use core::convert::Infallible;

use scx_algo::krawczyk::Linearised;
use scx_brep::Brep;
use scx_curve::{CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::FeetNear;

use super::patch::{point_jet, soft};
use super::{Best, Candidate, Gauge, Leave, Leaver, Root, Unsettled, leave_read, seed, up};
use crate::{Run, TraceError};

/// The most steps narrowing a window: each Illinois step at least halves it within two, so
/// this is far past what a root of `f64` takes.
const STEPS: u32 = 128;

/// The last places of a rail's point as its `f64` feet read it, per unit of `1 + |p|`.
const PLACES: f64 = 16.0 * f64::EPSILON;

/// The Sample arm of [`super::leave_fenced`]: its read with each crossing narrowed at the
/// rail's `f64` feet, the leave recorded owing the site ([`Leave::owed`]); it does not fail
/// (`Infallible`), its errors are the read's.
// the fork's arm returns a `Result`; the read's errors are the leave's, not the fork's
#[allow(clippy::too_many_arguments, clippy::unnecessary_wraps)]
pub(super) fn leave(
    licence: &Licence<'_>,
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    flags: (bool, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Leave, TraceError>>, Infallible> {
    let owed = licence.site().owed();
    let read = leave_read(
        body,
        run,
        j,
        end,
        bracket,
        flags,
        Some(licence),
        budget,
        stop,
    );
    Ok(licence.unproved(read.map(|l| Leave {
        owed: Some(owed),
        ..l
    })))
}

impl Leaver<'_, '_> {
    /// The rail's feet at `t` without a proof (Newton from the run's spans, run on while the
    /// station's system still falls, as the pin's solve iterates to its residual:
    /// [`Blend::feet_settled_from`]), charged as a station.
    pub(super) fn feet(
        &self,
        _licence: &Licence<'_>,
        t: f64,
        budget: &mut Budget,
    ) -> Result<FeetNear, TraceError> {
        budget.charge(1)?;
        self.blend()
            .feet_settled_from(t, seed(self.run.spans(), t))
            .map_err(|cause| TraceError::Station {
                edge: self.run.lead(),
                cause,
            })
    }

    /// `F` and its columns at `y` ([`super::patch`]'s system) from the rail's feet and
    /// their rate along it in `f64`; `None` where the feet or a patch fail.
    pub(super) fn linearised_sampled(
        &self,
        licence: &Licence<'_>,
        across: &Surface,
        home: Point2,
        y: [f64; 3],
        budget: &mut Budget,
    ) -> Result<Linearised<3>, TraceError> {
        // the feet settled first, the jet's Newton then started on them
        let Some(settled) = soft(self.feet(licence, y[0], budget))? else {
            return Ok(None);
        };
        let jet = self
            .blend()
            .feet_jet(y[0], settled.uv, Approach::Above)
            .map_err(|cause| TraceError::Station {
                edge: self.run.lead(),
                cause,
            });
        let Some((uvs, rates)) = soft(jet)? else {
            return Ok(None);
        };
        let j = self.j;
        let (Some(&u), Some(&v), Some(&du), Some(&dv)) = (
            uvs.get(2 * j),
            uvs.get(2 * j + 1),
            rates.get(2 * j),
            rates.get(2 * j + 1),
        ) else {
            return Ok(None);
        };
        let uv = Point2::new(u, v);
        let Some((x, su, sv)) = point_jet(self.surface, uv, uv) else {
            return Ok(None);
        };
        let Some((p, na, nb)) = point_jet(across, home, Point2::new(y[1], y[2])) else {
            return Ok(None);
        };
        let dx = su * du + sv * dv;
        let f = x - p;
        let cols = [dx, na * -1.0, nb * -1.0].map(|w| [w.x, w.y, w.z]);
        let out = ([f.x, f.y, f.z], cols);
        let finite = out
            .0
            .iter()
            .chain(out.1.iter().flatten())
            .all(|w| w.is_finite());
        Ok(finite.then_some(out))
    }

    /// `g` at the feet `f`: the form's value at the rail's foot, or the foot's parameter less
    /// the iso line's; `None` where not finite.
    fn value_sampled(&self, licence: &Licence<'_>, gauge: Gauge<'_>, f: &FeetNear) -> Option<f64> {
        let g = match gauge {
            Gauge::Form(form) => {
                let p = f.feet.get(self.j)?;
                form.value(Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)))
                    .mid()
            }
            Gauge::Iso { axis, at } => {
                let uv = f.uv.get(self.j)?;
                band_value(licence, if axis == 0 { uv.x } else { uv.y }, at)
            }
            Gauge::Graph(b) => {
                let uv = f.uv.get(self.j)?;
                let (held, other) = if b.axis == 0 {
                    (uv.x, uv.y)
                } else {
                    (uv.y, uv.x)
                };
                b.side_at(held, other)?
            }
        };
        g.is_finite().then_some(g)
    }

    /// Row PF4311: whether `gauge` changes sign between the rail's `f64` feet at `ta` and
    /// `tb` (each read nonzero), where the proved boxes leave its sign undecided over the
    /// widest window: the pin's rail classification reads the crossing so
    /// (`curve_on_classify_cached`), and F21's round of 130 leaves the chamfer F53 over its
    /// smooth seam with the next chamfer where the station's proved box is wider than the
    /// window (its `u` within 3.2e-4 about a crossing the trace bracketed to 4.5e-6).
    pub(super) fn crosses_sampled(
        &self,
        licence: &Licence<'_>,
        gauge: Gauge<'_>,
        [ta, tb]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let Some(a) = soft(self.feet(licence, ta, budget))? else {
            return Ok(false);
        };
        let Some(b) = soft(self.feet(licence, tb, budget))? else {
            return Ok(false);
        };
        Ok(
            match (
                self.value_sampled(licence, gauge, &a),
                self.value_sampled(licence, gauge, &b),
            ) {
                (Some(ga), Some(gb)) => ga != 0.0 && gb != 0.0 && (ga > 0.0) != (gb > 0.0),
                _ => false,
            },
        )
    }

    /// Row `PF5771`: the first stretch from `from` towards `to` over which `gauge` changes
    /// sign at the rail's `f64` feet, read at [`SCAN`] even steps ([`first_change`]): the
    /// window [`Self::root_sampled`] narrows, the crossing nearest the inside end. A graph's
    /// value is zero only on the pcurve (t2 1218zzGM: never a whole band read as zero).
    pub(super) fn first_change_sampled(
        &self,
        licence: &Licence<'_>,
        gauge: Gauge<'_>,
        [from, to]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Option<[f64; 2]>, TraceError> {
        first_change(licence, [from, to], SCAN, |t| {
            Ok(soft(self.feet(licence, t, budget))?
                .and_then(|f| self.value_sampled(licence, gauge, &f)))
        })
    }

    /// The crossing [`Self::narrowed`] closes to, with the end of the rail's run read beside it
    /// ([`Self::beside`]).
    pub(super) fn root_sampled(
        &self,
        licence: &Licence<'_>,
        c: &Candidate<'_>,
        gauge: Gauge<'_>,
        window: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Root, TraceError> {
        let root = self.narrowed(licence, c, window, budget, |f, _| {
            Ok(self.value_sampled(licence, gauge, f))
        })?;
        let beside = self.beside(licence, c, &root, budget, stop)?;
        Ok(Root { beside, ..root })
    }

    /// Where the rail's run ends just outside the window of the crossing `root` with `c`, and how
    /// far the rail's point there stands from the crossing's (row `PF6966`): at the edge's own
    /// end on a knot of the spine, or at a turn of the rail, as [`crate::geom`]'s `leaves_at`
    /// takes them inside a window. `None` where neither is so near.
    ///
    /// `g` is read at `f64` feet, so the window it closes to may stand beside the crossing by
    /// their rounding. A crossing at the spine's end was closed to `[1.4000000000000004,
    /// 1.400000000000002]`, the end at `1.4000000000000001` outside it: the rail's edge then ran
    /// past the end, where its wall is carried on and it turns.
    ///
    /// The reach along the spine (the last places of the point, [`PLACES`], over the spine's
    /// speed) only proposes a place: the rail is read there from the run's side, and it is
    /// taken where its point is the crossing's to its bound and those places, and on the
    /// candidate's edge ([`end_beside`]). The crossing itself is not widened, and where the reach
    /// or the point's foot on the edge cannot be read there is no proposal: the crossing stands.
    fn beside(
        &self,
        licence: &Licence<'_>,
        c: &Candidate<'_>,
        root: &Root,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, TraceError> {
        let spine = self.run.blend().spine();
        // a pair's ends are its outer ones, on the parameter its spine runs in (row PF7118)
        let (_, [t0, t1]) = self.run.along(self.body)?.curve(self.body)?;
        let own = if self.inward == Approach::Above {
            t0
        } else {
            t1
        };
        let own = crate::geom::has_knot(spine, own).then_some(own);
        let turns = crate::geom::rail_turns(self.run, self.j);
        let places = PLACES * (1.0 + (root.point - Point3::ORIGIN).length());
        let speed = spine.jet::<1>(root.t.mid(), self.inward).d[0].length();
        let Some(reach) = reach_at(licence, places, speed) else {
            return Ok(None);
        };
        let within = up(root.bound + places);
        let from = seed(self.run.spans(), root.t.mid());
        let Some(near) = nearest_beside(
            licence,
            [root.t.lo, root.t.hi],
            reach,
            own.into_iter().chain(turns),
        ) else {
            return Ok(None);
        };
        let rail = |t: f64| {
            budget.charge(1)?;
            let feet = self
                .blend()
                .feet_settled_on_side(t, from, self.inward)
                .map_err(|cause| TraceError::Station {
                    edge: self.run.lead(),
                    cause,
                });
            Ok(soft(feet)?.and_then(|f| f.feet.get(self.j).copied()))
        };
        let Some((point, moved)) = end_beside(licence, near, root.point, within, rail)? else {
            return Ok(None);
        };
        budget.charge(1)?;
        let domain = Extent1d::new(c.interval[0], c.interval[1]);
        let foot = c.curve.invert_within(point, domain.as_ref(), budget, stop);
        let Some(foot) = foot_or_none(licence, foot).map_err(|err| self.no_foot(err, c))? else {
            return Ok(None);
        };
        let room = within + c.accuracy;
        let on = match foot {
            Inversion::Inside(f) => up(f.distance) <= room,
            Inversion::Outside(_) => c
                .ends
                .iter()
                .any(|(_, p)| up((*p - point).length()) <= room),
        };
        Ok(on.then_some((near[1], moved)))
    }

    /// Row `PF9706`: whether the rail goes over candidate `c`'s edge, read on the edge itself: the
    /// side of it the rail's `f64` feet lie on ([`Self::off_edge`]), where the square system is
    /// undecided and no fence, iso line or graph reads the edge. The pin classifies its rail on
    /// the face so (`curve_on_classify_cached`), whatever the face across.
    ///
    /// A rail that goes over is seen on one side before and on the other after, each time farther
    /// from the edge than the edge's own accuracy ([`first_over`]): a rail that touches the edge,
    /// or runs along it, never is, and nor is a smooth seam's double root taken for one, as the
    /// surface across is not read. The crossing is then narrowed between those two feet on the
    /// distances as they are, the accuracy left out.
    ///
    /// Where no side changes, every foot read over the march's bracket is on one side, on the edge,
    /// or past the edge's end: the edge is passed over as an analytic face whose form keeps its sign
    /// is. A foot not found, or no side read for it, before a change leaves the crossing undecided.
    ///
    /// This rests on the feet read, not on a proof (Owed 214): an excursion over the edge and back
    /// between two stations escapes, and with it the first boundary the rail leaves over can be
    /// another than the one taken.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn beyond_edge(
        &self,
        licence: &Licence<'_>,
        (k, c): (usize, &Candidate<'_>),
        (seams, bracket, end): (bool, [f64; 2], usize),
        best: &mut Option<Best>,
        (fenced, kinked): (&mut Vec<usize>, &mut Vec<usize>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unsettled, TraceError> {
        let [t_in, _] = bracket;
        let scale = self.station(t_in, budget)?.offsets();
        let scale = scale[0].abs().max(scale[1].abs());
        let smooth = match crate::sides(self.body, c.edge, scale, budget, stop) {
            Err(TraceError::Smooth { .. }) => true,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Ok(_) => false,
            Err(_) => return Ok(Unsettled::Refused),
        };
        if smooth && !seams {
            // read in the pass that reads seams, as an iso line's
            return Ok(Unsettled::Passed);
        }
        let Some(&rail) = self.run.rails().get(self.j) else {
            return Ok(Unsettled::Refused);
        };
        let over = first_over(licence, bracket, rail, c.accuracy, |t| {
            Ok::<_, TraceError>(match soft(self.feet(licence, t, budget))? {
                Some(f) => self.off_edge(licence, c, &f, budget, stop)?,
                None => Beside::Unread,
            })
        })?;
        let window = match over {
            Over::At(window) => window,
            Over::Not => return Ok(Unsettled::Passed),
            Over::Undecided => return Ok(Unsettled::Refused),
        };
        let root = match self.narrowed(licence, c, window, budget, |f, budget| {
            Ok(match self.off_edge(licence, c, f, budget, stop)? {
                Beside::Off(g) => Some(g),
                Beside::PastEnd | Beside::Unread => None,
            })
        }) {
            // a foot between the two sides without a side of its own
            Err(TraceError::Grazing { .. }) => return Ok(Unsettled::Refused),
            root => root?,
        };
        let beside = self.beside(licence, c, &root, budget, stop)?;
        if !self.offer(best, k, c, Root { beside, ..root }, end, budget, stop)? {
            return Ok(Unsettled::Refused);
        }
        if smooth {
            fenced.push(k);
        } else {
            kinked.push(k);
        }
        Ok(Unsettled::Read)
    }

    /// Where the rail's foot `f` lies from candidate `c`'s edge on the support: its distance from
    /// the edge's nearest point across the edge, along `T x N` (`T` the edge's tangent there, `N`
    /// the support's normal at the foot), one sign on each side.
    fn off_edge(
        &self,
        _licence: &Licence<'_>,
        c: &Candidate<'_>,
        f: &FeetNear,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Beside, TraceError> {
        let (Some(&p), Some(&uv)) = (f.feet.get(self.j), f.uv.get(self.j)) else {
            return Ok(Beside::Unread);
        };
        budget.charge(1)?;
        let domain = Extent1d::new(c.interval[0], c.interval[1]);
        let on = match c.curve.invert_within(p, domain.as_ref(), budget, stop) {
            Ok(Inversion::Inside(on)) => on,
            Ok(Inversion::Outside(_)) => return Ok(Beside::PastEnd),
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Ok(Beside::Unread),
        };
        let Some((_, su, sv)) = point_jet(self.surface, uv, uv) else {
            return Ok(Beside::Unread);
        };
        let tangent = c.curve.jet::<1>(on.at, Approach::Above).d[0];
        let Some(across) = tangent.cross(su.cross(sv)).normalized() else {
            return Ok(Beside::Unread);
        };
        let g = (p - on.point).dot(across.as_vec());
        Ok(if g.is_finite() {
            Beside::Off(g)
        } else {
            Beside::Unread
        })
    }

    /// The crossing of `g` between the feet `a` and `b`, whose signs differ: regula falsi
    /// with the Illinois step (a bisection where the window did not halve over the last
    /// step), to a few ulps of `t` or a foot where `g` is zero. Its point is the foot at the
    /// last step, its bound the farther of the window's end feet from it.
    fn narrowed(
        &self,
        licence: &Licence<'_>,
        c: &Candidate<'_>,
        [ta, tb]: [f64; 2],
        budget: &mut Budget,
        mut g_at: impl FnMut(&FeetNear, &mut Budget) -> Result<Option<f64>, TraceError>,
    ) -> Result<Root, TraceError> {
        let grazing = TraceError::Grazing {
            edge: self.run.lead(),
            boundary: c.edge,
        };
        let mut a = self.feet(licence, ta, budget)?;
        let mut b = self.feet(licence, tb, budget)?;
        let mut ga = g_at(&a, budget)?.ok_or(grazing)?;
        let mut gb = g_at(&b, budget)?.ok_or(grazing)?;
        // the bracket's signs are proved opposite; at `f64` feet an end within rounding of
        // the crossing may read zero or the other side, where the end itself is the root
        if (ga > 0.0) == (gb > 0.0) || ga == 0.0 || gb == 0.0 {
            let (f, o) = if ga.abs() <= gb.abs() { (a, b) } else { (b, a) };
            let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
            let other = o.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
            return Ok(Root::at(
                Ivl::new(ta.min(tb), ta.max(tb)),
                point,
                up((other - point).length()),
            ));
        }
        // which end the last step kept (-1 `a`, 1 `b`), for the Illinois halving
        let mut kept = 0_i8;
        let mut halve = false;
        let mut last: Option<FeetNear> = None;
        for _ in 0..STEPS {
            let w = b.t - a.t;
            if !(w > 4.0 * f64::EPSILON * (1.0 + a.t.abs().max(b.t.abs()))) {
                break;
            }
            let falsi = (a.t * gb - b.t * ga) / (gb - ga);
            let t = if !halve && a.t < falsi && falsi < b.t {
                falsi
            } else {
                0.5 * (a.t + b.t)
            };
            let f = self.feet(licence, t, budget)?;
            let g = g_at(&f, budget)?.ok_or(grazing)?;
            if g == 0.0 {
                let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
                return Ok(Root::at(Ivl::from(t), point, 0.0));
            }
            if (g > 0.0) == (ga > 0.0) {
                a = f;
                ga = g;
                if kept == -1 {
                    gb *= 0.5;
                }
                kept = -1;
            } else {
                b = f;
                gb = g;
                if kept == 1 {
                    ga *= 0.5;
                }
                kept = 1;
            }
            halve = b.t - a.t > 0.5 * w;
            last = Some(f);
        }
        let f = last.unwrap_or(a);
        let point = f.feet.get(self.j).copied().ok_or_else(|| self.unproved())?;
        let far = [a, b]
            .iter()
            .filter_map(|e| e.feet.get(self.j))
            .fold(0.0_f64, |m, q| m.max((*q - point).length()));
        Ok(Root::at(Ivl::new(a.t, b.t), point, up(far)))
    }
}

/// Where a rail's foot lies from an edge of its face ([`Leaver::off_edge`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Beside {
    /// How far across the edge, signed by the side.
    Off(f64),
    /// Its nearest point on the edge's curve is past the edge's ends: it is not beside the edge.
    PastEnd,
    /// The foot, the edge's nearest point or a direction there is not read.
    Unread,
}

/// What a rail's feet show of an edge of its face ([`first_over`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Over {
    /// It goes over between these two parameters, low to high: the rail is on one side of the
    /// edge at one and on the other at the other, farther from it than its accuracy at both.
    At([f64; 2]),
    /// No foot read is on another side than the rest.
    Not,
    /// A foot that could show an earlier crossing is not read.
    Undecided,
}

/// The first place the rail goes over an edge, from the inside end `t_in` of its march's bracket
/// to the outside end `t_out`, by where its foot lies from the edge at [`SCAN`] even steps
/// (`read`).
///
/// A foot within `accuracy` of the edge has no side. It is no crossing either: the crossing is
/// between the last foot that has one side and the first that has the other, however many lie
/// within the accuracy between them.
///
/// The bracket is left only where its end is itself within the accuracy, and then only as far as
/// the first foot that is not ([`side_past`]): the rail stays on the edge all the way there, so
/// a crossing in that stretch is still this stop's. An end that has its side is never
/// widened past, as a crossing found there would be another's. The inside end's side is read
/// before any change, as a crossing there comes before every other; the outside end's only where
/// the bracket shows none.
///
/// The inside end is read on backwards only short of the middle of the run of the `rail`, in
/// either sense: from there on a crossing is the other end's. An inside end at the middle, or
/// past it (a rail stopped partway), has no room and is not read back from at all, unlike the
/// window of [`Leaver::by_forms`]: the edge is then read from the inside end on alone.
///
/// The first foot that is not read before a change is found ends the search undecided, wherever
/// it stands: the rail may have gone over there. So do two sides on either hand of feet past the
/// edge's end, where the rail went round the end or over the edge beside it.
///
/// # Errors
///
/// `read`'s.
fn first_over<E>(
    licence: &Licence<'_>,
    [t_in, t_out]: [f64; 2],
    rail: [f64; 2],
    accuracy: f64,
    mut read: impl FnMut(f64) -> Result<Beside, E>,
) -> Result<Over, E> {
    let on_edge = |at: Beside| matches!(at, Beside::Off(g) if g.abs() <= accuracy);
    let width = t_out - t_in;
    let middle = 0.5 * (rail[0] + rail[1]);
    // the last foot with a side, and whether feet past the edge's end followed it
    let mut last: Option<(f64, f64, bool)> = None;
    let mut at = read(t_in)?;
    if on_edge(at) {
        match side_past(licence, t_in, -width, Some(middle), on_edge, &mut read)? {
            Some((t, Beside::Off(g))) => last = Some((t, g, false)),
            Some((_, Beside::Unread)) => return Ok(Over::Undecided),
            Some((_, Beside::PastEnd)) | None => {}
        }
    }
    for i in 0..=SCAN + 1 {
        #[allow(clippy::cast_precision_loss)]
        let mut t = t_in + width * (i as f64 / SCAN as f64);
        if i == SCAN {
            t = t_out;
        }
        if i > SCAN {
            // past the outside end, where that end has no side
            if !on_edge(at) {
                break;
            }
            match side_past(licence, t_out, width, None, on_edge, &mut read)? {
                Some(next) => (t, at) = next,
                None => break,
            }
        } else if i > 0 {
            at = read(t)?;
        }
        match at {
            Beside::Unread => return Ok(Over::Undecided),
            Beside::PastEnd => last = last.map(|(t, g, _)| (t, g, true)),
            Beside::Off(g) if g.abs() <= accuracy => {}
            Beside::Off(g) => {
                if let Some((before, side, round)) = last
                    && (side > 0.0) != (g > 0.0)
                {
                    return Ok(if round {
                        Over::Undecided
                    } else {
                        Over::At([before.min(t), before.max(t)])
                    });
                }
                last = Some((t, g, false));
            }
        }
    }
    Ok(Over::Not)
}

/// The first foot past the bracket's end `from` that is not on the edge, looked for over a
/// stretch of the bracket's signed width `step` and then up to [`super::WIDEN`] doublings of it,
/// short of `limit`; `None` where every foot read is on the edge, or `from` is itself at the limit
/// or past it.
///
/// # Errors
///
/// `read`'s.
fn side_past<E>(
    _licence: &Licence<'_>,
    from: f64,
    step: f64,
    limit: Option<f64>,
    on_edge: impl Fn(Beside) -> bool,
    mut read: impl FnMut(f64) -> Result<Beside, E>,
) -> Result<Option<(f64, Beside)>, E> {
    let (mut near, mut far) = (0.0, step);
    for _ in 0..super::WIDEN {
        for i in 1..=SCAN {
            #[allow(clippy::cast_precision_loss)]
            let t = from + near + (far - near) * (i as f64 / SCAN as f64);
            if limit.is_some_and(|l| (t - l) * step >= 0.0) {
                return Ok(None);
            }
            let at = read(t)?;
            if !on_edge(at) {
                return Ok(Some((t, at)));
            }
        }
        near = far;
        far *= 2.0;
    }
    Ok(None)
}

/// The reach along the spine of `places` in space, at the spine's `speed`; `None` where the speed
/// is not positive or the reach not finite, which would propose a place at any distance.
fn reach_at(_licence: &Licence<'_>, places: f64, speed: f64) -> Option<f64> {
    let reach = places / speed;
    (speed > 0.0 && reach.is_finite()).then_some(reach)
}

/// The foot of a proposed point, or `None` where it cannot be read: a proposal is optional, and
/// its failure never costs the crossing it stands beside.
///
/// # Errors
///
/// A stop and a spent budget, which end the whole trace.
fn foot_or_none<T>(
    _licence: &Licence<'_>,
    foot: Result<T, CurveError>,
) -> Result<Option<T>, CurveError> {
    match foot {
        Ok(foot) => Ok(Some(foot)),
        Err(err @ (CurveError::Exhausted(_) | CurveError::Stopped)) => Err(err),
        Err(_) => Ok(None),
    }
}

/// Of the places `proposed`, the one nearest the window `[lo, hi]` outside it, no farther than
/// `reach` (the first of two as near), with the window's end on its side: `[that end, the
/// place]`. `None` where there is none, or where one is in the window, which holds the rail's
/// end itself then.
fn nearest_beside(
    _licence: &Licence<'_>,
    [lo, hi]: [f64; 2],
    reach: f64,
    proposed: impl Iterator<Item = f64>,
) -> Option<[f64; 2]> {
    let mut near: Option<[f64; 2]> = None;
    for x in proposed {
        let from = x.clamp(lo, hi);
        let off = (x - from).abs();
        if off == 0.0 {
            return None;
        }
        if off <= reach && near.is_none_or(|[f, y]| off < (y - f).abs()) {
            near = Some([from, x]);
        }
    }
    near
}

/// The rail's point at `x` and how far it stands from the crossing's point `at`, both there and
/// halfway from the window's end `from`; `None` where that is more than `within` or the rail is
/// not read. The rail may run at any multiple of the spine's speed, so how far it moves is
/// measured on it, never taken from the step along the spine.
fn end_beside(
    _licence: &Licence<'_>,
    [from, x]: [f64; 2],
    at: Point3,
    within: f64,
    mut rail: impl FnMut(f64) -> Result<Option<Point3>, TraceError>,
) -> Result<Option<(Point3, f64)>, TraceError> {
    let mut end = None;
    for t in [0.5 * (from + x), x] {
        let Some(p) = rail(t)? else {
            return Ok(None);
        };
        let moved = up((p - at).length());
        if !(moved <= within) {
            return Ok(None);
        }
        end = Some((p, moved));
    }
    Ok(end)
}

/// How many steps [`first_change`] reads a window in.
const SCAN: usize = 16;

/// The first of `steps` even steps from `from` towards `to` over which `g` changes sign, low
/// to high; `None` where no step does or `g` is read at no step.
///
/// A sign is read only off zero. Zeros read between two readings of opposite sides are the
/// crossing: one zero is its own window, more are the window from the last side before them
/// to the first after. Zeros between readings of the same side are a touch, and the scan goes
/// on past them (row PF5771, t2 1218zzIL: a rail that touches the seam and stays on its face
/// is no exit). Zeros with no side read on one hand (the window's end, or a missing reading)
/// decide nothing. A step `g` cannot read (no foot, or off the finite graph) is never bridged:
/// the sides on either hand of it are not paired.
///
/// # Errors
///
/// `g`'s.
pub(super) fn first_change<E>(
    _licence: &Licence<'_>,
    [from, to]: [f64; 2],
    steps: usize,
    mut g: impl FnMut(f64) -> Result<Option<f64>, E>,
) -> Result<Option<[f64; 2]>, E> {
    // the last side read, and the zeros read since it (the first and the last, and how many)
    let mut last: Option<(f64, f64)> = None;
    let mut zeros: Option<([f64; 2], usize)> = None;
    for i in 0..=steps {
        #[allow(clippy::cast_precision_loss)]
        let t = if i == steps {
            to
        } else {
            from + (to - from) * (i as f64 / steps as f64)
        };
        let Some(v) = g(t)? else {
            last = None;
            zeros = None;
            continue;
        };
        if v == 0.0 {
            zeros = Some(match zeros {
                Some(([z0, _], n)) => ([z0, t], n + 1),
                None => ([t, t], 1),
            });
            continue;
        }
        if let Some((tp, vp)) = last
            && (vp > 0.0) != (v > 0.0)
        {
            return Ok(Some(match zeros {
                Some(([z, _], 1)) => [z, z],
                _ => [tp.min(t), tp.max(t)],
            }));
        }
        last = Some((t, v));
        zeros = None;
    }
    Ok(None)
}

/// The iso gauge's value at a foot's parameter `x` against the line's value `at` (one value, or
/// a band, row `PF5771`): its side read outside the band only. A foot inside reads zero, never
/// a side, so two readings inside the band are no crossing, and a narrowing that reaches the
/// band stops there, the crossing kept in its window (t2 1218zzFY).
fn band_value(_licence: &Licence<'_>, x: f64, at: Ivl) -> f64 {
    if x > at.hi {
        x - at.hi
    } else if x < at.lo {
        x - at.lo
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::convert::Infallible;
    use scx_num::cert::{DecisionSite, Proofs};

    /// `f` run as the Sample arm of the leave's crossing site, with its licence.
    fn sampled<T>(f: impl for<'f> FnOnce(&Licence<'f>) -> T) -> T {
        let d = Proofs::Sample.fork_decision(
            DecisionSite::LeaveCross,
            &mut 0_u8,
            (),
            |_, ()| -> Result<_, Infallible> { unreachable!("Sample runs its arm") },
            |_, licence, ()| Ok(licence.unproved(f(licence))),
        );
        let d = d.unwrap_or_else(|e| match e {});
        assert!(d.is_sampled());
        d.settle_with(|_| {})
    }

    /// [`first_over`] with an accuracy of 1e-5 of the rail at `g` across the edge, read in both
    /// senses: `[0, 1]` from 0, and its mirror image from 1, each with its rail's middle 100 back.
    /// Each window is given in `g`'s own `t`.
    fn over(g: impl Fn(f64) -> Beside) -> [Over; 2] {
        sampled(|l| {
            let run = |ends, rail, at: &dyn Fn(f64) -> f64| {
                first_over(l, ends, rail, 1e-5, |t| Ok::<_, Infallible>(g(at(t))))
                    .unwrap_or_else(|e| match e {})
            };
            let back = match run([1.0, 0.0], [0.0, 202.0], &|t| 1.0 - t) {
                Over::At([a, b]) => Over::At([1.0 - b, 1.0 - a]),
                other => other,
            };
            [run([0.0, 1.0], [-201.0, 1.0], &|t| t), back]
        })
    }

    /// Row `PF9706` (t2 1322K): a foot within the accuracy is not the crossing. Of the readings
    /// -33, -8 and +17 millionths at 7/16, 8/16 and 9/16 the middle one has no side, and was
    /// taken as the root, 0.02 from it at 0.52.
    #[test]
    fn a_foot_on_the_edge_is_not_the_crossing() {
        for sign in [1.0, -1.0] {
            let found = over(|t| Beside::Off(sign * 4e-4 * (t - 0.52)));
            assert_eq!(found, [Over::At([0.4375, 0.5625]); 2]);
        }
        // the same edge met from its other end, by the bracket read downwards
        let down = sampled(|l| {
            let g = |t: f64| Ok::<_, Infallible>(Beside::Off(4e-4 * (t - 0.52)));
            first_over(l, [1.0, 0.0], [0.0, 202.0], 1e-5, g).unwrap_or_else(|e| match e {})
        });
        assert_eq!(down, Over::At([0.4375, 0.5625]));
    }

    /// Row `PF9706` (t2 1322K): ends that have their side are not widened past. The crossing at
    /// -1/16, outside the bracket, is another stop's, and came out as this one's.
    #[test]
    fn a_crossing_outside_a_settled_bracket_is_not_this_stops() {
        for sign in [1.0, -1.0] {
            assert_eq!(over(|t| Beside::Off(sign * (t + 0.0625))), [Over::Not; 2]);
            assert_eq!(over(|t| Beside::Off(sign * (t - 1.0625))), [Over::Not; 2]);
        }
    }

    /// An end on the edge is read on to the first foot off it, and no farther: a crossing beside
    /// the end is found, one past a foot that has its side is not.
    #[test]
    fn an_end_on_the_edge_is_read_to_its_first_side() {
        // over at the end itself, inside and outside
        for (at, near) in [(0.0, [-0.0625, 0.0625]), (1.0, [0.9375, 1.0625])] {
            assert_eq!(over(|t| Beside::Off(t - at)), [Over::At(near); 2], "{at}");
        }
        // a touch at the inside end: the rail stays on its side, and goes over only at -0.5
        let touch = |t: f64| Beside::Off(t * t * (t + 0.5));
        assert_eq!(over(touch), [Over::Not; 2]);
        // on the edge all along
        assert_eq!(over(|_| Beside::Off(1e-6)), [Over::Not; 2]);
        // over at the inside end, and again at 0.5: the first is taken
        let twice = |t: f64| Beside::Off(t * (0.5 - t));
        assert_eq!(over(twice), [Over::At([-0.0625, 0.0625]); 2]);
    }

    /// Row `PF9706` (t2 1324D): an inside end on the edge is read back short of the rail's middle
    /// alone, in both senses. With the end at the middle itself the bracket read upwards had no
    /// limit, and took its side from the rail's other half; read downwards it had one.
    #[test]
    fn an_inside_end_is_read_back_short_of_the_rails_middle() {
        // over at `-d / 2`, back from the inside end 0; every foot up to 2.5 from there is on
        // the edge
        let found = |d: f64, rail: [f64; 2]| {
            sampled(|l| {
                let g = |t: f64| Ok::<_, Infallible>(Beside::Off(4e-6 * (d * t + 0.5)));
                first_over(l, [0.0, d], rail, 1e-5, g).unwrap_or_else(|e| match e {})
            })
        };
        // the middle at the inside end, ahead of it, and short of the first foot with a side
        for (a, b) in [(-1.0, 1.0), (1.0, 3.0), (-7.0, 1.0)] {
            assert_eq!(found(1.0, [a, b]), Over::Not, "{a} {b}");
            assert_eq!(found(-1.0, [-b, -a]), Over::Not, "{a} {b}");
        }
        // with room
        assert_eq!(found(1.0, [-19.0, 1.0]), Over::At([-3.125, 2.0625]));
        assert_eq!(found(-1.0, [-1.0, 19.0]), Over::At([-2.0625, 3.125]));
    }

    /// Row `PF9706` (t2 1322K): a foot not read before a change may hide the first crossing,
    /// whether the feet beside it agree or not, and also where it stands past an end that has no
    /// side. One after the change hides nothing.
    #[test]
    fn a_foot_not_read_before_the_change_leaves_it_undecided() {
        let gap = |lost: f64, g: &dyn Fn(f64) -> f64, t: f64| {
            if (t - lost).abs() < 0.01 {
                Beside::Unread
            } else {
                Beside::Off(g(t))
            }
        };
        let line = |t: f64| t - 0.53;
        for lost in [0.0, 0.25, 0.5, 0.5625] {
            assert_eq!(
                over(|t| gap(lost, &line, t)),
                [Over::Undecided; 2],
                "{lost}"
            );
        }
        assert_eq!(over(|t| gap(0.75, &line, t)), [Over::At([0.5, 0.5625]); 2]);
        // no change at all, one foot lost
        assert_eq!(over(|t| gap(0.75, &|_| 1.0, t)), [Over::Undecided; 2]);
        // past either end, itself on the edge
        assert_eq!(over(|t| gap(-0.0625, &|t| t, t)), [Over::Undecided; 2]);
        assert_eq!(over(|t| gap(1.0625, &|t| t - 1.0, t)), [Over::Undecided; 2]);
    }

    /// A rail past the edge's end is beside no part of it. The same side after says nothing went
    /// over; the other side does not say whether it went round the end or over the edge.
    #[test]
    fn sides_are_not_paired_round_the_edges_end() {
        let round = |after: f64| {
            move |t: f64| match t {
                t if t < 0.3 => Beside::Off(-1.0),
                t if t < 0.7 => Beside::PastEnd,
                _ => Beside::Off(after),
            }
        };
        assert_eq!(over(round(-1.0)), [Over::Not; 2]);
        assert_eq!(over(round(1.0)), [Over::Undecided; 2]);
        assert_eq!(over(|_| Beside::PastEnd), [Over::Not; 2]);
    }

    /// Row `PF6966`: a speed that is not positive, or a reach past every number, proposes nothing.
    #[test]
    fn a_spine_that_stands_still_proposes_no_end() {
        sampled(|l| {
            assert_eq!(reach_at(l, 1e-15, 2.0), Some(5e-16));
            for speed in [0.0, -0.0, -1.0, f64::NAN, f64::MIN_POSITIVE * f64::EPSILON] {
                assert_eq!(reach_at(l, 1e-15, speed), None, "{speed}");
            }
            assert_eq!(reach_at(l, f64::INFINITY, 1.0), None);
            assert_eq!(reach_at(l, f64::NAN, 1.0), None);
        });
    }

    /// Row `PF6966`: a proposed end whose foot on the edge cannot be read is declined; a stop and
    /// a spent budget still end the trace.
    #[test]
    fn a_proposed_end_without_a_foot_is_declined() {
        sampled(|l| {
            assert_eq!(foot_or_none(l, Ok(1.5)).unwrap(), Some(1.5));
            let line = Extent1d::new(0.0, 1.0).unwrap();
            let ordinary = CurveError::OutsideDomain {
                extent: line,
                domain: line,
            };
            assert_eq!(foot_or_none::<f64>(l, Err(ordinary)).unwrap(), None);
            let stop = foot_or_none::<f64>(l, Err(CurveError::Stopped));
            assert!(matches!(stop, Err(CurveError::Stopped)));
            let spent = CurveError::Exhausted(scx_num::budget::Exhausted { limit: 1 });
            let spent = foot_or_none::<f64>(l, Err(spent));
            assert!(matches!(spent, Err(CurveError::Exhausted(_))));
        });
    }

    /// Row `PF5771`: two feet on either side of a wide band's middle, both inside it, read no
    /// side (before, each read the side of the middle, a crossing the band does not prove);
    /// feet outside read their side, and a single value reads as before.
    /// Row `PF5771` (t2 1218zzGM, Sample): the pcurve `u = w v^2` (controls `u` 0, 0, w/3,
    /// w) and the rail `(w (1.25 t - 0.125), t)`, `w` 1e-6, cross once, at 0.1096. The band
    /// read every foot inside it as zero, and the first falsi step at 0.5 stopped there; read
    /// on the graph at the rail's `f64` feet, the value there is a side, and the first change
    /// of sign from the inside end brackets the crossing.
    #[test]
    fn a_rail_inside_the_band_is_read_against_the_pcurve_at_its_feet() {
        let w = 1e-6;
        let band = super::super::iso::Band::of(
            &super::super::tests::pcurve([0.0, 0.0, w / 3.0, w]),
            [0.0, 1.0],
        )
        .unwrap();
        let g = |t: f64| w * (1.25 * t - 0.125) - band.held_at(t).unwrap();
        assert!(g(0.5) > 0.2 * w, "{}", g(0.5));
        let found = sampled(|l| {
            first_change(l, [0.01, 0.99], SCAN, |t| Ok::<_, ()>(Some(g(t))))
                .unwrap()
                .unwrap()
        });
        let root = 0.109_611_796_8;
        assert!(found[0] <= root && root <= found[1], "{found:?}");
        assert!(found[1] < 0.5);
    }

    /// Row `PF5771` (t2 1218zzIL, Sample): the pcurve `u = w v^2` (`w` 2^-20) and the rail
    /// `(w (t^2 + 4096 (t - 5/16)^2 (t - 11/16)), t)`, scanned over [1/8, 7/8] in [`SCAN`]
    /// steps: the rail touches the graph at 5/16, a sample, and stays on its side, and crosses
    /// it only at 11/16. A zero read at a sample was taken as the crossing, the exit read at
    /// 0.3125; the touch is passed and the exit is 0.6875.
    #[test]
    fn a_touch_at_a_sample_is_not_the_exit() {
        let w = 1.0 / 1_048_576.0;
        let band = super::super::iso::Band::of(
            &super::super::tests::pcurve_quadratic([0.0, 0.0, w]),
            [0.0, 1.0],
        )
        .unwrap();
        let rail = |t: f64| w * (t * t + 4096.0 * (t - 0.3125) * (t - 0.3125) * (t - 0.6875));
        let g = |t: f64| rail(t) - band.held_at(t).unwrap();
        assert!(g(0.25) < 0.0 && g(0.375) < 0.0 && g(0.3125) == 0.0);
        let found = sampled(|l| {
            first_change(l, [0.125, 0.875], SCAN, |t| Ok::<_, ()>(Some(g(t))))
                .unwrap()
                .unwrap()
        });
        assert!(found[0] <= 0.6875 && 0.6875 <= found[1], "{found:?}");
    }

    /// Row `PF5771` (t2 1218zzIL): a crossing exactly at a sample is read there, its window
    /// that one parameter; a missing reading beside it is not bridged, and a zero at the
    /// window's end with no side past it decides nothing.
    #[test]
    fn a_crossing_at_a_sample_is_its_own_window() {
        sampled(|l| {
            let at = |g: &dyn Fn(f64) -> Option<f64>| {
                first_change(l, [0.0, 1.0], 8, |t| Ok::<_, ()>(g(t))).unwrap()
            };
            assert_eq!(at(&|t| Some(t - 0.5)), Some([0.5, 0.5]));
            assert_eq!(at(&|t| Some(0.5 - t)), Some([0.5, 0.5]));
            // two zeros between opposite sides: the window from side to side
            let flat = |t: f64| {
                Some(if (t - 0.5625).abs() < 0.1 {
                    0.0
                } else {
                    t - 0.5625
                })
            };
            assert_eq!(at(&flat), Some([0.375, 0.75]));
            // a touch, then nothing
            assert_eq!(at(&|t| Some((t - 0.5) * (t - 0.5))), None);
            // a missing reading between opposite sides
            assert_eq!(at(&|t| (t != 0.5).then_some(t - 0.5)), None);
            // a zero at the window's end
            assert_eq!(at(&|t| Some(t - 1.0)), None);
        });
    }

    /// Row `PF6966`: a sampled crossing at the spine's end, its window a few last places past it
    /// (1 to 5 bending in, NURBS twin). The end is proposed and taken, the rail's point there
    /// the crossing's to its last places. Nothing is proposed beside a window that holds an end or
    /// a turn itself, or for one out of reach.
    #[test]
    fn a_crossing_a_few_places_past_the_spines_end_ends_on_it() {
        sampled(|l| {
            let end = 1.400_000_000_000_000_1;
            let window = [1.400_000_000_000_000_4, 1.400_000_000_000_002];
            let reach = PLACES * 30.0 / 20.0;
            let near = nearest_beside(l, window, reach, [end, 0.7].into_iter());
            assert_eq!(near, Some([window[0], end]));
            let rail = |t: f64| Ok(Some(Point3::new(20.0 * t, 0.0, 10.0)));
            let at = Point3::new(20.0 * window[1], 0.0, 10.0);
            let (p, moved) = end_beside(l, near.unwrap(), at, PLACES * 31.0, rail)
                .unwrap()
                .unwrap();
            assert_eq!(p, Point3::new(20.0 * end, 0.0, 10.0));
            assert!(moved >= (p - at).length() && moved < 1e-13, "{moved}");
            let none = |w, x: &[f64]| nearest_beside(l, w, reach, x.iter().copied());
            assert_eq!(none([1.3, 1.5], &[end]), None);
            assert_eq!(none(window, &[end, window[1]]), None);
            assert_eq!(none(window, &[1.4 + 1e-12]), None);
        });
    }

    /// Row `PF6966` (t2 1293Y): a rail that runs four times as fast as its spine, 2^30 from the
    /// origin, where the point's last places are 3.8e-6 long. Two exits stand 1e-6 apart along the
    /// spine, less than those places: each keeps its own one-parameter window, so the first stays
    /// the first. A turn 3e-6 along is in reach by the spine's speed but 1.2e-5 away on the rail,
    /// past the places: neither exit is moved to it. One 5e-7 along is 2e-6 away: it is taken, with
    /// the distance the rail moved, not the spine's.
    #[test]
    fn a_fast_rail_far_from_the_origin_is_moved_by_its_own_length() {
        sampled(|l| {
            let far = 1_073_741_824.0;
            let rail = |t: f64| Ok(Some(Point3::new(far, 4.0 * (t - 1.0), 0.0)));
            let places = PLACES * (1.0 + far);
            let exit = |t: f64| Root::at(Ivl::from(t), rail(t).unwrap().unwrap(), 0.0);
            let (first, next) = (exit(1.0), exit(1.0 + 1e-6));
            assert!(1e-6 < places && first.t.hi < next.t.lo);
            let read = |r: &Root, turn: f64| {
                nearest_beside(l, [r.t.lo, r.t.hi], places, [turn].into_iter())
                    .map(|near| end_beside(l, near, r.point, up(r.bound + places), rail).unwrap())
            };
            for r in [&first, &next] {
                assert_eq!(read(r, 1.0 + 3e-6), Some(None), "in reach, not on the rail");
            }
            let (_, moved) = read(&first, 1.0 + 5e-7).unwrap().unwrap();
            assert!((moved - 2e-6).abs() < 1e-12, "{moved}");
        });
    }

    /// Row `PF6966`: a spine that nearly stands still proposes a place far off. The rail that
    /// has come back there by the time it is read has been away between, so it is not the same
    /// place.
    #[test]
    fn a_rail_that_comes_back_to_the_crossing_is_not_beside_it() {
        sampled(|l| {
            let out_and_back = |t: f64| Ok(Some(Point3::new(4.0 * t * (1.0 - t), 0.0, 0.0)));
            let near = nearest_beside(l, [0.0, 0.0], 2.0, [1.0].into_iter()).unwrap();
            let read = end_beside(l, near, Point3::ORIGIN, 1e-14, out_and_back);
            assert_eq!(read, Ok(None));
        });
    }

    #[test]
    fn feet_inside_a_band_read_no_side() {
        sampled(|l| {
            let band = Ivl::new(0.0, 1.0);
            assert_eq!(band_value(l, 0.3, band), 0.0);
            assert_eq!(band_value(l, 0.7, band), 0.0);
            assert!(band_value(l, -0.1, band) < 0.0);
            assert!(band_value(l, 1.1, band) > 0.0);
            let line = Ivl::from(0.5);
            assert!(band_value(l, 0.3, line) < 0.0 && band_value(l, 0.7, line) > 0.0);
        });
    }
}
