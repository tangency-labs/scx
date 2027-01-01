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
//! Asked only of a face that neither more points nor the mends of its folds
//! ([`super::unfold`]) brought to an end: every other one is meshed as it was.

use scx_brep::UseGeom;
use scx_curve::Curve2;

use super::sections::missing;
use super::{Budget, Face, Point2, Point3, Points, Split, Surface, TessError};

/// How near the last row, as a share of the step before it, an inner point past it may be.
const CLEAR: f64 = 0.25;
/// How far off a side its two samples may be read, as a share of the way between them.
const ON_SIDE: f64 = 1e-6;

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
    fn of(s: &Points, ring: &[u32], from: usize, to: usize) -> Option<Self> {
        let n = ring.len();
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
    fn all(s: &Points) -> Option<Vec<Self>> {
        let mut found = Vec::new();
        for &(from, to) in &s.rings {
            let ring = s.order.get(from..to)?;
            let n = ring.len();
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
                    found.extend(Self::of(s, ring, k, k + run));
                }
            }
        }
        Some(found)
    }
}

/// A face's points and segments before the first round that changed them, and the corners of its
/// triangles of that round that lean or fail. perf: a copy of them once, on a face that closes
/// on a point and has such a triangle.
pub(super) struct Start {
    points: Lists,
    bent: Vec<[Point2; 3]>,
}

/// The lists of [`Points`] that a round or a mend changes.
struct Lists {
    uv: Vec<Point2>,
    at: Vec<Point3>,
    mesh: Vec<Option<u32>>,
    pole: Vec<bool>,
    segments: Vec<[u32; 2]>,
    creases: Vec<[u32; 2]>,
    order: Vec<u32>,
    point_loops: Vec<u32>,
    guides: Vec<Vec<u32>>,
    leaned: Vec<Split>,
}

impl Lists {
    /// Trades them for those of `s`.
    fn trade(&mut self, s: &mut Points) {
        use core::mem::swap;
        swap(&mut self.uv, &mut s.uv);
        swap(&mut self.at, &mut s.at);
        swap(&mut self.mesh, &mut s.mesh);
        swap(&mut self.pole, &mut s.pole);
        swap(&mut self.segments, &mut s.segments);
        swap(&mut self.creases, &mut s.creases);
        swap(&mut self.order, &mut s.order);
        swap(&mut self.point_loops, &mut s.point_loops);
        swap(&mut self.guides, &mut s.guides);
        swap(&mut self.leaned, &mut s.leaned);
    }
}

impl Start {
    /// `None` for an index out of range.
    pub(super) fn of<'t>(s: &Points, bent: impl Iterator<Item = &'t [u32; 3]>) -> Option<Self> {
        Some(Self {
            points: Lists {
                uv: s.uv.clone(),
                at: s.at.clone(),
                mesh: s.mesh.clone(),
                pole: s.pole.clone(),
                segments: s.segments.clone(),
                creases: s.creases.clone(),
                order: s.order.clone(),
                point_loops: s.point_loops.clone(),
                guides: s.guides.clone(),
                leaned: Vec::new(),
            },
            bent: bent.map(|t| uv_of(s, *t)).collect::<Option<_>>()?,
        })
    }

    /// Lays the points of the start in rows about each point the face closes on, as far as the
    /// triangles of the start and those of `more` reach. Where the two sides that leave it have
    /// different samples and the edges may be cut, they are asked for and the face stays as it
    /// is till then; where nothing is to be laid it stays too. `None` for an index out of range.
    pub(super) fn in_rows(
        mut self,
        s: &mut Points,
        face: Face<'_>,
        more: &[[u32; 3]],
        zone: f64,
        budget: &mut Budget,
    ) -> Result<Option<Laid>, TessError> {
        for &t in more {
            let Some(t) = uv_of(s, t) else {
                return Ok(None);
            };
            self.bent.push(t);
        }
        self.points.trade(s);
        let Some(laid) = lay(
            s,
            &self.bent,
            zone,
            face.surface(),
            &|p, q, at, up| paced(face, p, q, at, up),
            budget,
        )?
        else {
            return Ok(None);
        };
        if laid == Laid::Rows {
            return Ok(Some(laid));
        }
        let asked = core::mem::take(&mut s.leaned);
        self.points.trade(s);
        if laid == Laid::Uneven && s.cut_folds {
            s.stations.extend(asked);
            s.awaiting.push(face.id());
            return Ok(Some(laid));
        }
        Ok(Some(Laid::Nothing))
    }
}

/// The corners of `t` in the chart.
fn uv_of(s: &Points, t: [u32; 3]) -> Option<[Point2; 3]> {
    let [a, b, c] = t.map(|i| s.uv.get(i as usize).copied());
    Some([a?, b?, c?])
}

/// The share of a side's parameter at a share of the way between two of its samples, along `u` where
/// the last is set and along `v` else.
type Pace<'a> = &'a dyn Fn(Point2, Point2, f64, bool) -> f64;

/// How often a side's interval is halved to find a place on it: to the last bit of its parameter.
const HALVINGS: usize = 60;

/// [`Pace`] on the edges of `face`: an edge is cut at a share of its own parameter, and a circle's
/// angle, say, does not run as evenly as the chart of the net beside it. The share as it is for a
/// side that is a line, and for one not found.
fn paced(face: Face<'_>, p: Point2, q: Point2, at: f64, along_u: bool) -> f64 {
    let along = |p: Point2| if along_u { p.x } else { p.y };
    for u in face.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            continue;
        };
        if matches!(curve, Curve2::Line(_)) {
            continue;
        }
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
            return share;
        }
    }
    at
}

/// What [`lay`] did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Laid {
    /// No triangle that leans or fails reaches a collapsed side that two sides leave.
    Nothing,
    /// The points about one collapsed side at least are in rows.
    Rows,
    /// The two sides of one have different samples: those to add are in [`Points::leaned`].
    Uneven,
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
) -> Result<Option<Laid>, TessError> {
    let Some(sides) = Point::all(s) else {
        return Ok(None);
    };
    // Every side's rows are found, and the samples they lack, before any point is moved.
    let mut found = Vec::with_capacity(sides.len());
    let mut uneven = false;
    for mut side in sides {
        let Some(near) = side.reach(s, bent) else {
            return Ok(None);
        };
        if !near {
            continue;
        }
        let along = |p| side.along(p);
        let [a, b] = &side.rails;
        let pace = |p: Point2, q: Point2, at: f64| pace(p, q, at, side.upright);
        match missing(s, [a, b], zone, along, &pace, &mut || Some(())) {
            None => {}
            Some(cuts) if cuts.is_empty() => found.push(side),
            Some(cuts) => {
                // perf: a few hundred points of its edge for each place one side lacks
                budget.charge(cuts.len() as u64)?;
                uneven = true;
                s.leaned.extend(cuts);
            }
        }
    }
    if uneven {
        return Ok(Some(Laid::Uneven));
    }
    for side in &found {
        let [a, _] = &side.rails;
        budget.charge((a.len() * side.line.len()) as u64)?;
        if side.put(s, surface).is_none() {
            return Ok(None);
        }
    }
    Ok(Some(if found.is_empty() {
        Laid::Nothing
    } else {
        Laid::Rows
    }))
}

impl Point {
    /// Cuts the two sides off at the first sample each has past every triangle of `bent` that
    /// reaches the collapsed side's first samples, by itself or over others, and short of any
    /// other part of the boundary. `false` where no triangle does, or a side has no sample left.
    fn reach(&mut self, s: &Points, bent: &[[Point2; 3]]) -> Option<bool> {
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
    fn put(&self, s: &mut Points, surface: &Surface) -> Option<()> {
        let uv = |s: &Points, i: u32| s.uv.get(i as usize).copied();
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
