// Written for solidcorex. Apache-2.0.
//! Whole sections of a round opening quadratically from a single vertex (#700).
//!
//! A pole's many parameters name one vertex. Their spacing is for a
//! triangulation in the chart. Carrying it down the whole round can multiply
//! the number of points, and inserting a centroid into a failed triangle
//! leaves its long diagonal in place. Instead join consecutive sections
//! directly. Only the real end arc determines the number of fan triangles.
//! All of them still go through the ordinary triangle reader.

use super::{Budget, Point2, Points, Split, Surface, TessError, TessUnsupported};
use crate::shape::cuttable;

/// How many zones apart two stations on a segment may be and still be one: past the one zone
/// within which a straight edge takes no second point (`Straight::slot` in `crate::face`), as
/// the distance is read off the chord.
const NEAR: f64 = 2.0;

/// The same in units in the last place of the parameter: past what a curved edge takes for one
/// of its samples ([`crate::edge::station_slack`]).
const ULPS: f64 = 512.0;

/// The most units one face's sections may take in all, whatever the caller's grant: each
/// pass's triangles and the walks that prepare it, a decline's too ([`Share`]). Past it the
/// face is refused by name, where it can before the cuts for the pass that would go over are
/// asked of the wire ([`Sections::next_pass`]). The rest of a drawing is then still made out
/// of the common budget. The most seen to build takes a quarter of it (0.01 mm on 100 at a turn of 0.2);
/// at a turn of 0.05 that round asks for over eight times it.
pub(crate) const MOST_WORK: u64 = 1 << 20;

/// How many points or triangles go by between two looks at the caller's stop.
pub(super) const BLOCK: usize = 1024;

/// Reads the caller's stop once every [`BLOCK`] steps of a walk, and keeps what it said.
pub(crate) struct Poll<'a> {
    check: &'a dyn Fn() -> Result<(), TessError>,
    left: usize,
    ended: Option<TessError>,
}

impl<'a> Poll<'a> {
    pub(crate) fn new(check: &'a dyn Fn() -> Result<(), TessError>) -> Self {
        Self {
            check,
            left: 0,
            ended: None,
        }
    }

    /// One step: `None` once the caller has stopped ([`Poll::done`] says so).
    fn tick(&mut self) -> Option<()> {
        if self.left == 0 {
            self.left = BLOCK;
            self.ended = (self.check)().err();
        }
        self.left -= 1;
        self.ended.is_none().then_some(())
    }

    /// `out`, unless the walk that gave it was stopped.
    fn done<T>(&mut self, out: T) -> Result<T, TessError> {
        self.ended.take().map_or(Ok(out), Err)
    }

    /// One step of a walk that ends in an error.
    fn step(&mut self) -> Result<(), TessError> {
        self.tick();
        self.done(())
    }
}

/// The common budget as one face's sections draw on it: every charge is held to what is left
/// of the face's own [`MOST_WORK`] before it is taken.
pub(crate) struct Share<'a> {
    budget: &'a mut Budget,
    took: u64,
    over: TessUnsupported,
}

impl<'a> Share<'a> {
    /// `took` units were taken before; `over` is the refusal past the share.
    pub(crate) fn new(budget: &'a mut Budget, took: u64, over: TessUnsupported) -> Self {
        Self { budget, took, over }
    }

    /// The units taken in all, those before this share's among them.
    pub(crate) fn took(&self) -> u64 {
        self.took
    }

    /// Takes `work` units off both. One too many for the face alone is not taken and refuses
    /// the face; where the common budget has less left than the face, its end is the answer.
    fn charge(&mut self, work: u64) -> Result<(), TessError> {
        let left = MOST_WORK.saturating_sub(self.took);
        if work > left && self.budget.remaining() >= left {
            return Err(TessError::Unsupported(self.over));
        }
        self.budget.charge(work)?;
        self.took = self.took.saturating_add(work);
        Ok(())
    }

    /// Refuses the face where `work` units still to come go past its share: no budget however
    /// large would make it, so what the common one has left is not read.
    pub(crate) fn allows(&self, work: u64) -> Result<(), TessError> {
        if self.took.saturating_add(work) > MOST_WORK {
            return Err(TessError::Unsupported(self.over));
        }
        Ok(())
    }
}

/// Local indices on both rails, from the tip out, and along the far arc
/// from the first rail to the second. The pole runs the same way as the arc.
pub(crate) struct Sections {
    rails: [Vec<u32>; 2],
    arc: Vec<u32>,
    pole: Vec<u32>,
    reverse: bool,
    /// How many creases [`Sections::hold`] was asked for.
    creases: usize,
}

impl Sections {
    /// The three real polylines, in loop order starting after the
    /// collapsed edge. Gather omits the last point of each use. The
    /// number of intervals, not a pcurve's representation or bounding
    /// box, therefore locates the corners. Only the two rails need an
    /// affine parameter, and only to request a missing station.
    pub(crate) fn on_wire(
        face: scx_brep::Face<'_>,
        mesh: &super::Mesh,
        lines: &super::Lines<'_>,
        s: &Points,
        zone: f64,
        share: &mut Share<'_>,
        poll: &mut Poll<'_>,
    ) -> Result<Option<(Self, Vec<Split>)>, TessError> {
        use scx_brep::{EdgeShape, UseGeom};
        use scx_curve::Curve2;

        let mut uses = face.uses().take(5).collect::<Vec<_>>();
        let Some(i) = uses
            .iter()
            .position(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        else {
            return Ok(None);
        };
        uses.rotate_left(i);
        let [_, a, end, b] = uses.as_slice() else {
            return Ok(None);
        };
        let count = |u: &scx_brep::Use<'_>| {
            if !matches!(u.edge().shape(), EdgeShape::Curve { .. })
                || !matches!(u.geom(), UseGeom::Pcurve { .. })
            {
                return None;
            }
            let line = *lines.line_of.get(u.edge().id().index())?;
            mesh.edges.get(line)?.points.len().checked_sub(1)
        };
        let (Some(a_count), Some(width), Some(b_count)) = (count(a), count(end), count(b)) else {
            return Ok(None);
        };
        let Some(r) = Self::of(s, [a_count, width, b_count], share, poll)? else {
            return Ok(None);
        };
        let Some(cuts) = r.align(s, zone, share, poll)? else {
            return Ok(None);
        };
        if !cuts.is_empty()
            && ![a, b].iter().all(|u| {
                matches!(
                    u.geom(),
                    UseGeom::Pcurve {
                        curve: Curve2::Line(_),
                        ..
                    }
                )
            })
        {
            return Ok(None);
        }
        Ok(Some((r, cuts)))
    }

    /// Walk one unbroken, unconstrained ring. Keep all its points,
    /// including a trimmed end section, in their original order.
    /// The end must run strictly across the two rails and stay wholly
    /// beyond the last interior row. Any other face is filled, or refused, as before.
    ///
    /// A unit a point of the ring, the collapsed edge's too, is paid before the first is
    /// read, whatever the answer: that edge's points do not count in [`Sections::join`]'s.
    pub(super) fn of(
        s: &Points,
        intervals: [usize; 3],
        share: &mut Share<'_>,
        poll: &mut Poll<'_>,
    ) -> Result<Option<Self>, TessError> {
        share.charge(s.uv.len() as u64)?;
        let found = Self::walk(s, intervals, poll);
        poll.done(found)
    }

    /// [`Sections::of`], paid; `None` too once `poll` has been stopped.
    fn walk(s: &Points, intervals: [usize; 3], poll: &mut Poll<'_>) -> Option<Self> {
        let n = s.uv.len();
        if intervals.contains(&0)
            || s.rings.as_slice() != [(0, n)]
            || s.segments.len() != n
            || s.shape.is_some()
            || s.fan.is_some()
            || !s.guides.is_empty()
            || !s.fans.is_empty()
            || !s.creases.is_empty()
            || !s.strips.is_empty()
            || !s.apart.is_empty()
            || !s.across.is_empty()
        {
            return None;
        }
        for (i, &[a, b]) in s.segments.iter().enumerate() {
            poll.tick()?;
            if a as usize != i || b as usize != (i + 1) % n {
                return None;
            }
        }
        let [a, width, b] = intervals;
        let far = a.checked_add(width)?;
        let last = far.checked_add(b)?;
        if last >= n || s.pole.len() != n {
            return None;
        }
        let mut start = 0;
        while !(s.pole.get(start)? & !s.pole.get((start + 1) % n)?) {
            poll.tick()?;
            start += 1;
        }
        let mut indices = Vec::with_capacity(n + 1);
        for k in 0..=n {
            poll.tick()?;
            indices.push(u32::try_from((start + k) % n).ok()?);
        }
        let point = |i: u32| s.uv.get(i as usize).copied();
        let tip = s.uv.get(start)?.x;
        let vertex = s.mesh.get(start)?.as_ref()?;
        for (k, &i) in indices.iter().enumerate() {
            poll.tick()?;
            let on = k == 0 || k >= last;
            if *s.pole.get(i as usize)? != on
                || (on && (point(i)?.x != tip || s.mesh.get(i as usize)?.as_ref()? != vertex))
            {
                return None;
            }
        }
        let mut bottom = indices.get(..=a)?.to_vec();
        let mut top = indices.get(far..=last)?.to_vec();
        top.reverse();
        let mut arc = indices.get(a..=far)?.to_vec();
        let mut pole = indices.get(last..)?.to_vec();
        pole.reverse();
        if point(*pole.first()?)?.y > point(*pole.last()?)?.y {
            std::mem::swap(&mut bottom, &mut top);
            arc.reverse();
            pole.reverse();
        }
        let reverse = point(*bottom.last()?)?.x < tip;
        let along = |p: Point2| if reverse { -p.x } else { p.x };
        // The far corner can be gathered from the end pcurve, with
        // a last-bit difference from the rail. Never snap that point.
        // Keep the interior v levels strictly between the two rails.
        let low = point(*bottom.first()?)?.y;
        let high = point(*top.first()?)?.y;
        let noise = 32.0 * f64::EPSILON * low.abs().max(high.abs());
        if high - low <= 2.0 * noise
            || (width > 1
                && (point(*arc.get(1)?)?.y <= low + noise
                    || point(*arc.get(width - 1)?)?.y >= high - noise))
        {
            return None;
        }
        let mut before = along(*s.uv.get(start)?);
        for rail in [&bottom, &top] {
            let v = point(*rail.first()?)?.y;
            for pair in rail.windows(2) {
                poll.tick()?;
                let &[i, j] = pair else { return None };
                let (p, q) = (point(i)?, point(j)?);
                if (q.y - v).abs() > noise || along(p) >= along(q) {
                    return None;
                }
                before = before.max(along(p));
            }
        }
        for side in [&pole, &arc] {
            for pair in side.windows(2) {
                poll.tick()?;
                let &[i, j] = pair else { return None };
                if point(i)?.y >= point(j)?.y {
                    return None;
                }
            }
        }
        for &i in &arc {
            poll.tick()?;
            if along(point(i)?) <= before {
                return None;
            }
        }
        Some(Self {
            rails: [bottom, top],
            arc,
            pole,
            reverse,
            creases: 0,
        })
    }

    /// Whether each of `creases` (its `v`, and how near a point is on it) runs through a sample
    /// of the end arc between its ends, so a side of the strip lies along it from the first
    /// section on and no triangle crosses it: a fan triangle's foot is at the middle of its own
    /// arc segment. Those samples are put on the crease, as [`crate::grid::Grid::constrain`]
    /// puts them. A unit is paid for each sample read, those of every crease ahead of all.
    pub(crate) fn hold(
        &mut self,
        s: &mut Points,
        creases: &[(f64, f64)],
        share: &mut Share<'_>,
        poll: &mut Poll<'_>,
    ) -> Result<bool, TessError> {
        let inner = self.arc.get(1..self.arc.len() - 1).unwrap_or(&[]);
        share.charge((inner.len() as u64).saturating_mul(creases.len() as u64))?;
        self.creases = creases.len();
        let mut on = Vec::with_capacity(creases.len());
        for &(v, tol) in creases {
            let mut hit = None;
            for &i in inner {
                poll.step()?;
                let near = s.uv.get(i as usize).is_some_and(|p| (p.y - v).abs() <= tol);
                if near && hit.replace(i).is_some() {
                    return Ok(false);
                }
            }
            let Some(i) = hit else {
                return Ok(false);
            };
            on.push((i, v));
        }
        for (i, v) in on {
            if let Some(p) = s.uv.get_mut(i as usize) {
                p.y = v;
            }
        }
        Ok(true)
    }

    /// One rail can have an extra sample from the face on its other
    /// side. On straight pcurves only, the fraction in u is also the
    /// fraction of the edge parameter. Request the missing stations
    /// on the shared wire first. A station near the sample beside it
    /// ([`NEAR`], [`ULPS`]) is that sample's: the wire refuses some of
    /// those, and one asked for again and never put in uses up every
    /// other face's rounds of cuts. The bound here is the wider: it also
    /// takes as one a few the wire would have put in. No endpoint moves.
    /// A unit is paid for each rail sample before the first is read.
    pub(crate) fn align(
        &self,
        s: &Points,
        zone: f64,
        share: &mut Share<'_>,
        poll: &mut Poll<'_>,
    ) -> Result<Option<Vec<Split>>, TessError> {
        let [a, b] = &self.rails;
        share.charge((a.len() + b.len()) as u64)?;
        let cuts = self.stations(s, zone, poll);
        poll.done(cuts)
    }

    /// [`Sections::align`], paid; `None` too once `poll` has been stopped.
    fn stations(&self, s: &Points, zone: f64, poll: &mut Poll<'_>) -> Option<Vec<Split>> {
        let [a, b] = &self.rails;
        let along = |p: Point2| if self.reverse { -p.x } else { p.x };
        // both rails are lines ([`Self::on_wire`]), whose parameter is as even as the chart
        missing(
            s,
            [a, b],
            zone,
            along,
            &|_, _, at, _| Some(at),
            &Poll::tick,
            poll,
        )
    }

    /// One point at each interior crossing, and at most one new
    /// parameter on the collapsed edge per arc segment.
    pub(crate) fn needed(&self) -> f64 {
        let sections = self.rails[0].len() - 2;
        let width = self.arc.len() - 2;
        sections as f64 * width as f64 + (width + 1) as f64
    }

    /// The triangles of one pass on `rows` rail segments and `columns` arc segments: one a
    /// column on the first strip, two thereafter. `None` past every count.
    fn triangles(rows: usize, columns: usize) -> Option<usize> {
        rows.checked_mul(2)?.checked_sub(1)?.checked_mul(columns)
    }

    /// The units still to come once the wire has the cuts `ends` (sorted, each its mesh
    /// points the lesser first, one entry a point put in): the next pass's triangles and,
    /// where there are cuts, the walks before it ([`Sections::of`], [`Sections::align`],
    /// [`Sections::hold`]). This one's triangles where there are none. Both rails end with the
    /// stations of either, so the more cut one counts for the triangles. A further round that
    /// only lines the rails up is not counted: [`Share::charge`] holds it when it comes.
    pub(crate) fn next_pass(
        &self,
        s: &Points,
        ends: &[[u32; 2]],
        poll: &mut Poll<'_>,
    ) -> Result<u64, TessError> {
        let mut put = |line: &[u32]| {
            let mut put = 0;
            if ends.is_empty() {
                return Ok(put);
            }
            for w in line.windows(2) {
                poll.step()?;
                let &[a, b] = w else { continue };
                let mesh = |i: u32| s.mesh.get(i as usize).copied().flatten();
                let (Some(a), Some(b)) = (mesh(a), mesh(b)) else {
                    continue;
                };
                let key = [a.min(b), a.max(b)];
                let from = ends.partition_point(|e| *e < key);
                put += ends
                    .get(from..)
                    .map_or(0, |e| e.partition_point(|e| *e == key));
            }
            Ok::<_, TessError>(put)
        };
        let [a, b] = &self.rails;
        let (a, b) = (a.len() + put(a)?, b.len() + put(b)?);
        let arc = self.arc.len() + put(&self.arc)?;
        let mut work = Self::triangles(a.max(b) - 1, arc - 1).map_or(u64::MAX, |n| n as u64);
        if !ends.is_empty() {
            // The ring's points: each of its four sides counts its last as the next one's.
            let ring = (a + b + arc + self.pole.len() - 4) as u64;
            let held = (arc as u64 - 2).saturating_mul(self.creases as u64);
            work = work
                .saturating_add(ring + (a + b) as u64)
                .saturating_add(held);
        }
        Ok(work)
    }

    /// Charge the complete strip ([`Sections::triangles`]) before reserving any product of the
    /// counts.
    pub(super) fn join(
        &self,
        s: &mut Points,
        surface: &Surface,
        share: &mut Share<'_>,
        poll: &mut Poll<'_>,
        lost: &dyn Fn() -> TessError,
    ) -> Result<Vec<[u32; 3]>, TessError> {
        let [bottom, top] = &self.rails;
        if bottom.len() != top.len() {
            return Err(lost());
        }
        let (nu, nv) = (bottom.len() - 1, self.arc.len() - 1);
        let count = Self::triangles(nu, nv).ok_or_else(lost)?;
        share.charge(count as u64)?;
        poll.step()?;
        let uv = |i: u32| s.uv.get(i as usize).copied().ok_or_else(lost);
        let mut v = |&i: &u32| {
            poll.step()?;
            Ok(uv(i)?.y)
        };
        let vs = self
            .arc
            .iter()
            .map(&mut v)
            .collect::<Result<Vec<_>, TessError>>()?;
        let poles = self
            .pole
            .iter()
            .map(&mut v)
            .collect::<Result<Vec<_>, TessError>>()?;
        let mut tris = Vec::with_capacity(count);
        let mut prev = Vec::new();
        let mut row = Vec::new();
        let mut add = |s: &Points, a: u32, b: u32, c: u32| {
            let t = if self.reverse { [a, c, b] } else { [a, b, c] };
            let [Some(x), Some(y), Some(z)] = t.map(|i| s.uv.get(i as usize).copied()) else {
                return Err(lost());
            };
            if !scx_num::predicates::orient2d(x, y, z).is_gt() {
                return Err(lost());
            }
            tris.push(t);
            Ok(())
        };
        for (k, (&a, &b)) in bottom.iter().zip(top).enumerate().skip(1) {
            row.clear();
            if k == nu {
                row.extend_from_slice(&self.arc);
            } else {
                let p = *s.uv.get(a as usize).ok_or_else(lost)?;
                let q = *s.uv.get(b as usize).ok_or_else(lost)?;
                row.push(a);
                for &y in vs.iter().skip(1).take(nv - 1) {
                    poll.step()?;
                    let x = p.x + (q.x - p.x) * ((y - p.y) / (q.y - p.y));
                    let uv = Point2::new(x, y);
                    row.push(u32::try_from(s.uv.len()).map_err(|_| lost())?);
                    s.push(uv, surface.point(uv), None, false);
                }
                row.push(b);
            }
            for (j, w) in row.windows(2).enumerate() {
                poll.step()?;
                let &[c, d] = w else { return Err(lost()) };
                if k == 1 {
                    // The limit normal is taken at the mean v of the
                    // two off-pole corners. Read the bound through the
                    // same foot. Rounding to a fixed pole sample would
                    // leave a non-shrinking side after a cut of the arc.
                    let y =
                        s.uv.get(c as usize)
                            .ok_or_else(lost)?
                            .y
                            .midpoint(s.uv.get(d as usize).ok_or_else(lost)?.y);
                    let foot = if let Ok(i) = poles.binary_search_by(|p| p.total_cmp(&y)) {
                        *self.pole.get(i).ok_or_else(lost)?
                    } else {
                        let tip = *bottom.first().ok_or_else(lost)? as usize;
                        let p = *s.uv.get(tip).ok_or_else(lost)?;
                        let at = *s.at.get(tip).ok_or_else(lost)?;
                        let mesh = *s.mesh.get(tip).ok_or_else(lost)?;
                        let k = u32::try_from(s.uv.len()).map_err(|_| lost())?;
                        s.push(Point2::new(p.x, y), at, mesh, true);
                        k
                    };
                    add(s, foot, c, d)?;
                } else {
                    let a = *prev.get(j).ok_or_else(lost)?;
                    let b = *prev.get(j + 1).ok_or_else(lost)?;
                    add(s, a, c, d)?;
                    add(s, a, d, b)?;
                }
            }
            std::mem::swap(&mut prev, &mut row);
        }
        Ok(tris)
    }

    /// The two rail segments and the end segment spanning a failed panel.
    /// Cutting them on the wire keeps both incident faces in agreement.
    pub(super) fn cuts(
        &self,
        s: &Points,
        triangle: usize,
        zone: f64,
    ) -> impl Iterator<Item = [u32; 2]> {
        let n = self.arc.len() - 1;
        let (i, j) = if triangle < n {
            (0, triangle)
        } else {
            let cell = (triangle - n) / 2;
            (1 + cell / n, cell % n)
        };
        [(&self.rails[0], i), (&self.rails[1], i), (&self.arc, j)]
            .into_iter()
            .filter_map(move |(line, k)| cuttable(s, *line.get(k)?, *line.get(k + 1)?, zone))
    }
}

/// The stations of either of `rails` that the other has none at, to be cut into it. `along` says
/// how far along them a point is, and each of them runs up it; `pace` turns a share of the way
/// along a segment between two points into that share of its edge's parameter; either it or
/// `tick`, one step of the walk, ends it by a `None`, and both take what they use off `pay`.
/// `None` too where a segment to be cut is too short, or the rails differ in number of points and
/// not in any station.
pub(super) fn missing<P>(
    s: &Points,
    rails: [&[u32]; 2],
    zone: f64,
    along: impl Fn(Point2) -> f64,
    pace: &dyn Fn(Point2, Point2, f64, &mut P) -> Option<f64>,
    tick: &dyn Fn(&mut P) -> Option<()>,
    pay: &mut P,
) -> Option<Vec<Split>> {
    let [a, b] = rails;
    let mut cuts = Vec::new();
    let x = |k: u32| s.uv.get(k as usize).map(|p| along(*p));
    let noise = ULPS * f64::EPSILON * x(*a.first()?)?.abs().max(x(*a.last()?)?.abs());
    for (src, dst) in [(a, b), (b, a)] {
        let mut j = 0;
        for &k in src.iter().skip(1).take(src.len() - 2) {
            tick(pay)?;
            let u = x(k)?;
            while x(*dst.get(j + 1)?)? < u {
                tick(pay)?;
                j += 1;
            }
            let (i, l) = (*dst.get(j)?, *dst.get(j + 1)?);
            let (lo, hi) = (x(i)?, x(l)?);
            let at = (u - lo) / (hi - lo);
            let long = (*s.at.get(l as usize)? - *s.at.get(i as usize)?).length();
            if at.min(1.0 - at) * long <= NEAR * zone || u - lo <= noise || hi - u <= noise {
                continue;
            }
            cuttable(s, i, l, zone)?;
            let ends = [
                s.mesh.get(i as usize).copied()??,
                s.mesh.get(l as usize).copied()??,
            ];
            let at = pace(*s.uv.get(i as usize)?, *s.uv.get(l as usize)?, at, pay)?;
            cuts.push(Split { ends, at });
        }
    }
    (a.len() == b.len() || !cuts.is_empty()).then_some(cuts)
}
