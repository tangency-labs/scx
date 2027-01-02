// Written for solidcorex. Apache-2.0.
//! Rows of points about a side of the chart that is one point of the surface (#4788).
//!
//! Where a face closes on a point, a chord down it stands off the surface by as much however near
//! the point it is, while the face's width there goes to nothing: beside a round that closes
//! quadratically (a ring's quarter whose tube touches the axis) the chord between two samples of
//! a side edge is off by a fixed share of the radius at every scale. A triangle whose corners are
//! at three distances from the point leans by that share, and a point put inside it is off in its
//! turn. Between two rows, each at one distance, the chords of all columns stand off alike and no
//! triangle leans. So the inner points near the point are laid in rows at the side edges' own
//! samples, one in each column of the samples of the collapsed side.
//!
//! Chosen once, at the face's first triangulation and from its shape ([`choose`]): a side that
//! is one point, two sides leaving it that can carry the rows, and triangles of that first
//! triangulation that fail or lean and reach the point. Every other face is meshed without.

use scx_brep::UseGeom;
use scx_curve::Curve2;
use scx_num::budget::Stop;

use super::sections::missing;
use super::{Budget, Face, Point2, Points, Split, Surface, TessError};

/// How near the last row, as a share of the step before it, an inner point past it may be.
const CLEAR: f64 = 0.25;
/// How far off a side its two samples may be read, as a share of the way between them.
const ON_SIDE: f64 = 1e-6;

/// What the walks here draw on: each takes its work off the budget, and reads the caller's stop,
/// before it is done, and ends by a `None` where either has run out.
pub(super) struct Pay<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    ended: Option<TessError>,
}

impl Pay<'_> {
    /// Takes `work` units before they are done.
    pub(super) fn take(&mut self, work: usize) -> Option<()> {
        let paid = self.stop.check().map_err(TessError::from);
        let paid = paid.and_then(|()| Ok(self.budget.charge(work as u64)?));
        paid.map_err(|e| self.ended = Some(e)).ok()
    }

    /// `out`, unless the walk that gave it ran out.
    fn done<T>(self, out: T) -> Result<T, TessError> {
        self.ended.map_or(Ok(out), Err)
    }
}

/// A collapsed side, and the two sides that leave it.
struct Point {
    /// The collapsed side's samples, in loop order.
    line: Vec<u32>,
    /// The samples of the side before it and of the side after it, from it outwards.
    rails: [Vec<u32>; 2],
    /// Whether the collapsed side runs along `v`.
    upright: bool,
    /// Its place along the other parameter, and the way from it into the face.
    at: f64,
    way: f64,
}

impl Point {
    /// How far `p` is from the collapsed side, along the chart.
    fn along(&self, p: Point2) -> f64 {
        self.way * (if self.upright { p.x } else { p.y } - self.at)
    }

    /// The side on `ring` whose samples are `from..to` of it, counted round it.
    fn of(s: &Points, ring: &[u32], from: usize, to: usize, pay: &mut Pay<'_>) -> Option<Self> {
        let n = ring.len();
        // the collapsed side, and round the rest from either end of it
        pay.take(2 * n)?;
        let on = |k: usize| ring.get(k % n).copied();
        let uv = |i: u32| s.uv.get(i as usize).copied();
        let line: Vec<u32> = (from..to).map(on).collect::<Option<_>>()?;
        let (p, q) = (uv(*line.first()?)?, uv(*line.last()?)?);
        let upright = p.x == q.x;
        if upright == (p.y == q.y) {
            return None;
        }
        let place = |p: Point2| if upright { p.x } else { p.y };
        let at = place(p);
        for &i in &line {
            if place(uv(i)?) != at {
                return None;
            }
        }
        let next = place(uv(on(to)?)?);
        let mut side = Self {
            line,
            rails: [Vec::new(), Vec::new()],
            upright,
            at,
            way: if next < at { -1.0 } else { 1.0 },
        };
        // Each side as far as it leads away from the point. One that ends on another collapsed
        // side is left to that one from its middle on.
        let rest = n.checked_sub(side.line.len())?;
        for (k, rail) in [[from + n, 0], [to, 1]].map(|[a, b]| (a, b)) {
            let mut out = vec![
                *(if rail == 0 {
                    side.line.first()
                } else {
                    side.line.last()
                })?,
            ];
            let mut last = 0.0;
            for step in 0..rest {
                let i = on(if rail == 0 { k - 1 - step } else { k + step })?;
                let here = side.along(uv(i)?);
                if *s.pole.get(i as usize)? {
                    out.truncate(out.len().div_ceil(2));
                    break;
                }
                if here <= last {
                    break;
                }
                last = here;
                out.push(i);
            }
            *side.rails.get_mut(rail)? = out;
        }
        Some(side)
    }

    /// Every collapsed side of the face's loops.
    fn all(s: &Points, pay: &mut Pay<'_>) -> Option<Vec<Self>> {
        let mut found = Vec::new();
        for &(from, to) in &s.rings {
            let ring = s.order.get(from..to)?;
            let n = ring.len();
            pay.take(n)?;
            let on = |k: usize| -> Option<u32> {
                let i = *ring.get(k % n)? as usize;
                if *s.pole.get(i)? {
                    *s.mesh.get(i)?
                } else {
                    None
                }
            };
            for k in 0..n {
                let here = on(k);
                if here.is_none() || on(k + n - 1) == here {
                    continue;
                }
                let run = (k..k + n).take_while(|&j| on(j) == here).count();
                if run > 1 {
                    found.extend(Self::of(s, ring, k, k + run, pay));
                    if pay.ended.is_some() {
                        return None;
                    }
                }
            }
        }
        Some(found)
    }
}

/// Whether a face is to have its points in rows about each point it closes on, as far as `bent`
/// reaches, the triangles of its first triangulation that lean or fail; if so they are laid.
/// Where the two sides that leave the point have different samples, and the edges may be cut,
/// the samples are asked for ([`Points::stations`]) and the face is chosen for again on the
/// edges cut; where they may not, those sides cannot carry rows. `None` for an index out of
/// range.
pub(super) fn choose<'t>(
    s: &mut Points,
    face: Face<'_>,
    bent: impl ExactSizeIterator<Item = &'t [u32; 3]>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Laid>, TessError> {
    stop.check()?;
    budget.charge(bent.len() as u64)?;
    let Some(bent) = bent.map(|t| uv_of(s, *t)).collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let pace = |p, q, at, up, pay: &mut Pay<'_>| paced(face, p, q, at, up, pay);
    let laid = lay(s, &bent, zone, face.surface(), &pace, budget, stop)?;
    Ok(laid.map(|laid| match laid {
        Laid::Uneven(asked) if s.cut_folds => {
            s.stations.extend_from_slice(&asked);
            s.awaiting.push(face.id());
            Laid::Uneven(asked)
        }
        Laid::Uneven(_) => Laid::Nothing,
        laid => laid,
    }))
}

/// The corners of `t` in the chart.
fn uv_of(s: &Points, t: [u32; 3]) -> Option<[Point2; 3]> {
    let [a, b, c] = t.map(|i| s.uv.get(i as usize).copied());
    Some([a?, b?, c?])
}

/// The share of a side's parameter at a share of the way between two of its samples, along `u` where
/// the last is set and along `v` else.
/// `None` where the search has run out.
type Pace<'a> = &'a dyn Fn(Point2, Point2, f64, bool, &mut Pay<'_>) -> Option<f64>;

/// How often a side's interval is halved to find a place on it: to the last bit of its parameter.
const HALVINGS: usize = 60;
/// How many places [`paced`] searches a side for: its two samples and the one between them.
const PLACES: usize = 3;
/// What else it reads of a side: its two ends, and the two samples found, to check them.
const CHECKS: usize = 4;

/// [`Pace`] on the edges of `face`: an edge is cut at a share of its own parameter, and a circle's
/// angle, say, does not run as evenly as the chart of the net beside it. The share as it is for a
/// side that is a line, and for one not found. Each side looked at is paid for, and a search of one
/// by the points it may read.
fn paced(
    face: Face<'_>,
    p: Point2,
    q: Point2,
    at: f64,
    along_u: bool,
    pay: &mut Pay<'_>,
) -> Option<f64> {
    let along = |p: Point2| if along_u { p.x } else { p.y };
    for u in face.uses() {
        pay.take(1)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        if matches!(curve, Curve2::Line(_)) {
            continue;
        }
        pay.take(PLACES * HALVINGS + CHECKS)?;
        let (from, to) = (interval.min(), interval.max());
        let x = |t: f64| along(curve.point(t));
        let rises = x(from) < x(to);
        let find = |want: f64| {
            let (mut lo, mut hi) = (from, to);
            for _ in 0..HALVINGS {
                let middle = lo.midpoint(hi);
                if (x(middle) < want) == rises {
                    lo = middle;
                } else {
                    hi = middle;
                }
            }
            lo.midpoint(hi)
        };
        let (a, b) = (find(along(p)), find(along(q)));
        // A side that turns back along the chart, or another side, does not come by both samples.
        let off = (curve.point(a) - p).length() + (curve.point(b) - q).length();
        if a == b || off > ON_SIDE * (q - p).length() {
            continue;
        }
        let share = (find(along(p) + at * (along(q) - along(p))) - a) / (b - a);
        if share > 0.0 && share < 1.0 {
            return Some(share);
        }
    }
    Some(at)
}

/// What [`lay`] did.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Laid {
    /// No triangle that leans or fails reaches a collapsed side that two sides leave.
    Nothing,
    /// The points about one collapsed side at least are in rows.
    Rows,
    /// The two sides of one have different samples: those to add. No point was moved.
    Uneven(Vec<Split>),
}

/// Lays the points about each collapsed side in rows as far out as the triangles `bent` reach
/// from it. A sample that one side lacks is asked for at the place `pace` gives. `None` for an index
/// out of range.
pub(super) fn lay(
    s: &mut Points,
    bent: &[[Point2; 3]],
    zone: f64,
    surface: &Surface,
    pace: Pace<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Laid>, TessError> {
    let mut pay = Pay {
        budget,
        stop,
        ended: None,
    };
    let laid = lay_paid(s, bent, zone, surface, pace, &mut pay);
    pay.done(laid)
}

/// [`lay`], its work taken off `pay`; `None` too where that has run out.
fn lay_paid(
    s: &mut Points,
    bent: &[[Point2; 3]],
    zone: f64,
    surface: &Surface,
    pace: Pace<'_>,
    pay: &mut Pay<'_>,
) -> Option<Laid> {
    let sides = Point::all(s, pay)?;
    // Every side's rows are found, and the samples they lack, before any point is moved.
    let mut found = Vec::with_capacity(sides.len());
    let mut lacking = Vec::new();
    for mut side in sides {
        if !side.reach(s, bent, pay)? {
            continue;
        }
        let along = |p| side.along(p);
        let [a, b] = &side.rails;
        let pace =
            |p: Point2, q: Point2, at: f64, pay: &mut Pay<'_>| pace(p, q, at, side.upright, pay);
        match missing(s, [a, b], zone, along, &pace, &|pay| pay.take(1), pay) {
            None if pay.ended.is_some() => return None,
            None => {}
            Some(cuts) if cuts.is_empty() => found.push(side),
            Some(cuts) => lacking.extend(cuts),
        }
    }
    if !lacking.is_empty() {
        return Some(Laid::Uneven(lacking));
    }
    for side in &found {
        side.put(s, surface, pay)?;
    }
    Some(if found.is_empty() {
        Laid::Nothing
    } else {
        Laid::Rows
    })
}

impl Point {
    /// Cuts the two sides off at the first sample each has past every triangle of `bent` that
    /// reaches the collapsed side's first samples, by itself or over others, and short of any
    /// other part of the boundary. `false` where no triangle does, or a side has no sample left.
    fn reach(&mut self, s: &Points, bent: &[[Point2; 3]], pay: &mut Pay<'_>) -> Option<bool> {
        pay.take(bent.len())?;
        let along = |i: u32| Some(self.along(*s.uv.get(i as usize)?));
        let firsts = self.rails.each_ref().map(|r| r.get(1).copied());
        let [Some(a), Some(b)] = firsts else {
            return Some(false);
        };
        let mut far = along(a)?.min(along(b)?);
        let spans = bent.iter().map(|t| {
            let [a, b, c] = t.map(|p| self.along(p));
            (a.min(b).min(c), a.max(b).max(c))
        });
        let mut spans: Vec<_> = spans.collect();
        spans.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        if spans.first().is_none_or(|t| t.0 > far) {
            return Some(false);
        }
        for (lo, hi) in spans {
            if lo > far {
                break;
            }
            far = hi.max(far);
        }
        // The rest of the boundary, and any crease, stays outside the last row.
        pay.take(s.uv.len() + s.segments.len() + s.point_loops.len())?;
        let mut ours = vec![false; s.uv.len()];
        for &i in self.rails.iter().flatten().chain(&self.line) {
            *ours.get_mut(i as usize)? = true;
        }
        let mut free = f64::INFINITY;
        for &i in s.segments.iter().flatten().chain(&s.point_loops) {
            if !*ours.get(i as usize)? {
                free = free.min(along(i)?);
            }
        }
        let places = self.rails.each_ref().map(|r| {
            let at = r.iter().map(|&i| along(i));
            at.collect::<Option<Vec<f64>>>()
        });
        let [Some(a), Some(b)] = places else {
            return None;
        };
        for r in [&a, &b] {
            // None before it where another loop touches the point: there is no room for a row.
            let Some(k) = r.partition_point(|&x| x < free).checked_sub(1) else {
                return Some(false);
            };
            far = far.min(*r.get(k)?);
        }
        let most = [a, b].map(|r| r.partition_point(|&x| x < far) + 1);
        for (rail, n) in self.rails.iter_mut().zip(most) {
            rail.truncate(n);
        }
        Some(most.iter().all(|&n| n > 1))
    }

    /// Takes the inner points out as far as the last samples of the two sides, and puts a row
    /// in between every two of them, a point in each column of the collapsed side's samples.
    /// Each row is paid for before it is laid.
    fn put(&self, s: &mut Points, surface: &Surface, pay: &mut Pay<'_>) -> Option<()> {
        let uv = |s: &Points, i: u32| s.uv.get(i as usize).copied();
        let [a, _] = &self.rails;
        pay.take(a.len() + self.line.len())?;
        let mut ends = Vec::new();
        for (&a, &b) in self.rails[0].iter().zip(&self.rails[1]) {
            ends.push(((a, b), (uv(s, a)?, uv(s, b)?)));
        }
        let out = |&(_, (p, q)): &(_, (Point2, Point2))| self.along(p).max(self.along(q));
        let last = out(ends.last()?);
        let past = last + CLEAR * (last - out(ends.get(ends.len().checked_sub(2)?)?));
        let across = |p: Point2| if self.upright { p.y } else { p.x };
        let (_, (from, to)) = *ends.first()?;
        let (from, to) = (across(from), across(to));
        let inner = self.line.get(1..self.line.len() - 1)?;
        let columns = inner
            .iter()
            .map(|&i| Some((across(uv(s, i)?) - from) / (to - from)))
            .collect::<Option<Vec<f64>>>()?;
        let first = s.uv.len();
        let mut pieces = Vec::with_capacity(ends.len() * (columns.len() + 1));
        for ((a, b), (p, q)) in ends.into_iter().skip(1) {
            pay.take(columns.len() + 1)?;
            let mut from = a;
            for &t in &columns {
                let at = Point2::new(p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t);
                let i = u32::try_from(s.uv.len()).ok()?;
                s.push(at, surface.point(at), None, false);
                pieces.push([from, i]);
                from = i;
            }
            pieces.push([from, b]);
        }
        // The boundary's points come first and are none of them taken out: they keep their
        // places, for the next collapsed side too.
        pay.take(s.uv.len() + s.segments.len() + s.point_loops.len())?;
        let mut gone: Vec<bool> = (0..s.uv.len())
            .map(|i| i < first && s.uv.get(i).is_some_and(|p| self.along(*p) < past))
            .collect();
        for &i in s.segments.iter().flatten().chain(&s.point_loops) {
            *gone.get_mut(i as usize)? = false;
        }
        // Twice each, as a crease's: the face is on both sides of them.
        for p in pieces {
            s.segments.extend([p, p]);
        }
        s.drop(&gone)
    }
}
