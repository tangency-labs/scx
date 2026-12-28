// Written for solidcorex. Apache-2.0.
//! Preview a radial graph on a helical grid about the z axis.
//!
//! The caller supplies the phase stations, not a radius profile. Each
//! station is a helix clipped at both ends. The angular partition includes
//! every crossing of a station with an end plane, so even a short last
//! turn shares its boundary with both cap fans.

use super::{Mesh, MeshError, Work};
use scx_field::{Error, Field, Vec3, charge};
use scx_num::{
    budget::{Budget, Stop},
    eft::two_sum,
    expansion::Expansion,
    fmath::sin_cos,
};

/// Sampling controls, in millimetres except for counts and phases.
#[derive(Debug, Clone, Copy)]
pub struct Screw<'a> {
    /// Increasing bottom and top z coordinates.
    pub ends: [f64; 2],
    /// Signed axial advance per counterclockwise turn, nonzero.
    pub pitch: f64,
    /// Strictly increasing fractions in [0,1) of the absolute pitch above
    /// the bottom on the positive x ray. Include intermediate stations
    /// wherever a curved flank needs more than one straight segment.
    pub phases: &'a [f64],
    /// At least three. Angular gaps are at most one turn divided by this.
    pub sectors: u32,
    /// Increasing nonnegative radial bracket, inside then strictly outside.
    pub radii: [f64; 2],
    /// Maximum final bisection width, positive. Not a surface error bound.
    pub width: f64,
    /// Limit on returned vertices, including both cap centres.
    pub max_vertices: u32,
}

struct Sampler<'a> {
    field: &'a dyn Field,
    budget: &'a mut Budget,
    stop: &'a Stop,
    mesh: Mesh,
}

// Rounding in a phase or a difference of two, in turns.
const PHASE_ROUNDING: f64 = 16. * f64::EPSILON;
// The largest part of the closest phase spacing by which a crossing may
// move in all: with the turn count and into the station it shares.
const MAX_SHIFT: f64 = 1e-6;

// The number of turns, `whole + part`. `part` is in [0, 1).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Turns {
    whole: i64,
    part: f64,
    // At most how far this lies from the exact quotient of the stored length
    // and pitch, and how far a crossing may move in all.
    moved: f64,
    limit: f64,
}

// An angle in turns. A line that meets a cap exactly here is named by the
// index of its phase, so a clamped row never depends on a rounded compare.
#[derive(Clone, Copy, Default)]
struct Station {
    at: f64,
    bottom: Option<usize>,
    top: Option<usize>,
}

// A line crosses the bottom at minus its phase and the top at the turn
// count less its phase, up to whole turns.
#[derive(Clone, Copy)]
enum Crossing {
    Bottom(usize),
    Top(usize),
}

impl Crossing {
    // Its distance along the turn from an angle, either way round. The sum
    // keeps its rounding errors, which matter beside zero and a whole turn.
    fn offset(self, turns: Turns, phases: &[f64], at: f64) -> Result<f64, Error> {
        let (part, i) = match self {
            Self::Bottom(i) => (0., i),
            Self::Top(i) => (turns.part, i),
        };
        let (angle, e) = two_sum(part, -*phases.get(i).ok_or(Error::Defect)?);
        let (gap, f) = two_sum(angle, -at);
        Ok(((gap - gap.round()) + f + e).abs())
    }
}

impl Station {
    // Take in a crossing that differs from this very angle by rounding alone,
    // and by a negligible part of the phase spacing. Says whether it did.
    fn join(
        &mut self,
        crossing: Crossing,
        turns: Turns,
        phases: &[f64],
        rounding: f64,
    ) -> Result<bool, Error> {
        let offset = crossing.offset(turns, phases, self.at)?;
        let (slot, i, moved) = match crossing {
            Crossing::Bottom(i) => (&mut self.bottom, i, 0.),
            Crossing::Top(i) => (&mut self.top, i, turns.moved),
        };
        if offset > rounding || offset + moved > turns.limit {
            return Ok(false);
        }
        // Two lines cannot cross one cap at the same angle.
        if slot.replace(i).is_some() {
            return Err(Error::Unknown);
        }
        Ok(true)
    }
}

struct Column {
    bottom: u32,
    top: u32,
    rows: Vec<u32>,
    direction: [f64; 2],
}

impl Screw<'_> {
    // Check the controls and count the turns. A length of 0.3 at pitch 0.1
    // is three turns, though the quotient falls just short of three. Only a
    // crossing of one cap against a crossing of the other, or against the
    // cut at angle zero, depends on this count. On one cap it cancels
    // between two phases. So take the count at which the nearest such pair
    // coincides, if that lies within the rounding of the count.
    // The rounded quotient only finds that count: how far the choice lies
    // from the stored ends is measured on its own.
    fn turns(self, budget: &mut Budget, stop: &Stop) -> Result<Turns, Error> {
        let [a, b] = self.ends;
        let [r, s] = self.radii;
        if !(a.is_finite()
            && b.is_finite()
            && a < b
            && self.pitch.is_finite()
            && self.pitch != 0.
            && 0. <= r
            && r < s
            && s.is_finite()
            && self.width > 0.
            && self.width < s - r
            && self.sectors >= 3)
        {
            return Err(Error::Invalid);
        }
        let (Some(first), Some(last)) = (self.phases.first(), self.phases.last()) else {
            return Err(Error::Invalid);
        };
        let turns = (b - a) / self.pitch.abs();
        let limit = f64::from(self.max_vertices);
        if turns <= 0. {
            return Err(Error::Unknown);
        }
        if turns > limit
            || 2. * f64::from(self.sectors) + 2. > limit
            || self.phases.len() > self.max_vertices as usize
        {
            return Err(Error::Limit);
        }
        let mut spacing = first + (1. - last);
        let mut previous = -1.;
        for &p in self.phases {
            charge(budget, stop, 1)?;
            if !(p > previous && (0.0..1.0).contains(&p)) {
                return Err(Error::Invalid);
            }
            spacing = spacing.min(p - previous);
            previous = p;
        }
        // An angle is only known to within about an epsilon of a turn.
        let limit = MAX_SHIFT * spacing;
        if limit < f64::EPSILON {
            return Err(Error::Unknown);
        }
        let mut best = (turns.floor(), turns.fract());
        let mut shift = 8. * f64::EPSILON * ((a.abs() + b.abs()) / self.pitch.abs() + 1.);
        let mut near = false;
        let search = u64::from(self.phases.len().ilog2() + 1);
        // The cut counts as a line of phase zero.
        for &p in [0.].iter().chain(self.phases) {
            charge(budget, stop, search)?;
            let line = (turns.fract() + p).fract();
            let k = self.phases.partition_point(|&q| q < line);
            let below = k.checked_sub(1).and_then(|k| self.phases.get(k));
            for &q in [below, self.phases.get(k), Some(first), Some(last)]
                .into_iter()
                .flatten()
            {
                let part = if q < p { 1. + (q - p) } else { q - p };
                let whole = (turns - part).round();
                // Take the integer off first. The rest is of the size of
                // `part`, so the difference is not rounded away.
                let (rest, e) = two_sum(turns, -whole);
                let off = ((rest - part) + e).abs();
                if off < shift || (off == shift && !near) {
                    best = (whole, part);
                    (shift, near) = (off, true);
                }
            }
        }
        let (whole, part) = best;
        let moved = self.miscount(whole, part);
        // Rounding this large could take one line's crossing for another's.
        if (whole == 0. && part == 0.) || whole < 0. || moved > limit {
            return Err(Error::Unknown);
        }
        Ok(Turns {
            whole: whole as i64,
            part,
            moved,
            limit,
        })
    }

    // An upper bound on |(b - a) / |pitch| - (whole + part)|. The length less
    // the counted turns is exact, and only its quotient rounds.
    fn miscount(self, whole: f64, part: f64) -> f64 {
        let [a, b] = self.ends;
        let pitch = Expansion::of(self.pitch.abs());
        let count = Expansion::of(whole).add(&Expansion::of(part));
        let rest = Expansion::difference(b, a).sub(&pitch.mul(&count));
        if rest.sign() == 0 {
            return 0.;
        }
        // The quotient is right to a few units in its last place.
        (rest.quotient(&pitch).abs() * (1. + 16. * f64::EPSILON)).next_up()
    }

    // The cut and every crossing of a line with a cap, in order. Within
    // each interval between them the set of interior rows stays fixed.
    fn stations(
        self,
        turns: Turns,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Station>, Error> {
        let mut events = Vec::with_capacity(2 * self.phases.len());
        for (i, &p) in self.phases.iter().enumerate() {
            charge(budget, stop, 1)?;
            events.push((1. - p, Crossing::Bottom(i)));
            let t = turns.part - p;
            events.push((if t < 0. { 1. + t } else { t }, Crossing::Top(i)));
        }
        charge(
            budget,
            stop,
            events.len() as u64 * u64::from(events.len().ilog2() + 1),
        )?;
        events.sort_unstable_by(|(s, _), (t, _)| s.total_cmp(t));
        // Compare with the angle a crossing would really get, never with the
        // crossing before it: a chain of small steps can add up.
        let mut cut = Station::default();
        let mut stations: Vec<Station> = Vec::with_capacity(events.len() + 1);
        for (at, crossing) in events {
            if cut.join(crossing, turns, self.phases, PHASE_ROUNDING)? {
                continue;
            }
            let previous = stations.last_mut();
            let low = previous.as_ref().map_or(0., |s| s.at);
            if let Some(station) = previous
                && station.join(crossing, turns, self.phases, PHASE_ROUNDING)?
            {
                continue;
            }
            // A line of its own needs an angle of its own.
            let mut own = Station {
                at,
                ..Station::default()
            };
            if !(low < at && at < 1. && own.join(crossing, turns, self.phases, f64::EPSILON)?) {
                return Err(Error::Unknown);
            }
            stations.push(own);
        }
        stations.insert(0, cut);
        Ok(stations)
    }

    /// Sample a closed preview and orient it outwards.
    ///
    /// Call only for a solid filling each radial ray continuously from
    /// the axis up to a single positive radius. The nonpositive set on a
    /// cap must likewise be the filled disc up to that ray's boundary:
    /// a field clipped by the two end planes may be zero on its caps.
    /// Between stations the radius may vary. Neither uniqueness nor
    /// geometric fidelity between samples is proved by this operation.
    ///
    /// Rejects missing brackets and indistinguishable stations. A crossing
    /// with one cap and a crossing with the other share a station when they
    /// differ only by rounding. Different phases on the same cap never do.
    /// Returns Unknown if rounding moves a crossing by more than a millionth
    /// of the closest phase spacing, if that spacing is under about 2e-10 of
    /// a turn, or if two rows get the same height. Checks
    /// triangle links and closure, not self-contact. There are no octree
    /// cells, so both cell counters in the preview are empty. All
    /// provider calls use the caller's shared work and cancellation.
    pub fn preview(
        self,
        field: &dyn Field,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Mesh, Error> {
        charge(budget, stop, 0)?;
        let [a, b] = self.ends;
        let turns = self.turns(budget, stop)?;
        let stations = self.stations(turns, budget, stop)?;
        let mut run = Sampler {
            field,
            budget,
            stop,
            mesh: Mesh::default(),
        };
        let caps = [
            run.vertex([0., 0., a], self)?,
            run.vertex([0., 0., b], self)?,
        ];
        let (cut, rest) = stations.split_first().ok_or(Error::Defect)?;
        let first = run.column(self, turns, *cut)?;
        let mut prev = None;
        let mut low = cut.at;
        for next in rest.iter().map(Some).chain([None]) {
            let high = next.map_or(1., |s| s.at);
            let n = ((high - low) * f64::from(self.sectors)).ceil().max(1.) as u32;
            let between = (1..n).map(|i| Station {
                at: low + (high - low) * (f64::from(i) / f64::from(n)),
                ..Station::default()
            });
            for station in between.chain(next.copied()) {
                let col = run.column(self, turns, station)?;
                run.connect(self, caps, prev.as_ref().unwrap_or(&first), &col, 0)?;
                prev = Some(col);
            }
            low = high;
        }
        // At one turn, helix k becomes helix k+1 on the first ray.
        run.connect(
            self,
            caps,
            prev.as_ref().ok_or(Error::Unknown)?,
            &first,
            self.phases.len(),
        )?;
        run.mesh
            .check_closed(&mut Work::Shared(run.budget, run.stop))
            .map_err(|e| match e {
                MeshError::Field(cause) => cause,
                _ => Error::Unknown,
            })?;
        charge(run.budget, run.stop, 0)?;
        Ok(run.mesh)
    }
}

impl Sampler<'_> {
    fn vertex(&mut self, p: Vec3, spec: Screw<'_>) -> Result<u32, Error> {
        let id = u32::try_from(self.mesh.vertices.len()).map_err(|_| Error::Limit)?;
        if id >= spec.max_vertices {
            return Err(Error::Limit);
        }
        self.mesh.vertices.push(p);
        Ok(id)
    }

    fn root(&mut self, spec: Screw<'_>, [c, s]: [f64; 2], z: f64, cap: bool) -> Result<u32, Error> {
        let point = |r: f64| [r * c, r * s, z];
        let mut value = |r| {
            charge(self.budget, self.stop, 1)?;
            let result = self.field.sample_with(point(r), self.budget, self.stop);
            if matches!(result, Ok(_) | Err(Error::Unknown | Error::Unsupported)) {
                charge(self.budget, self.stop, 0)?;
            }
            let v = result?;
            if !v.is_finite() {
                return Err(Error::Invalid);
            }
            Ok(v)
        };
        let [mut a, mut b] = spec.radii;
        let inside = |v: f64| v < 0. || (cap && v == 0.);
        if (a > 0. && !inside(value(0.)?)) || !inside(value(a)?) || value(b)? <= 0. {
            return Err(Error::Unknown);
        }
        while b - a > spec.width {
            let m = a.midpoint(b);
            if !(a < m && m < b) {
                return Err(Error::Unknown);
            }
            if value(m)? <= 0. { a = m } else { b = m }
        }
        let p = point(a.midpoint(b));
        if p[0] == 0. && p[1] == 0. {
            return Err(Error::Unknown);
        }
        self.vertex(p, spec)
    }

    fn column(&mut self, spec: Screw<'_>, turns: Turns, station: Station) -> Result<Column, Error> {
        let (s, c) = sin_cos(core::f64::consts::TAU * station.at);
        let direction = [c, s * spec.pitch.signum()];
        let [a, b] = spec.ends;
        let bottom = self.root(spec, direction, a, true)?;
        let top = self.root(spec, direction, b, true)?;
        let mut rows = Vec::new();
        let mut previous = a;
        // Include extra pitches at each end for clamping and the wrap.
        for k in -2..=turns.whole + 2 {
            for (i, &p) in spec.phases.iter().enumerate() {
                charge(self.budget, self.stop, 1)?;
                // Turns above the bottom and below the top. A line named by
                // the station is a whole number of turns from that cap.
                // Any other row keeps the rounding of its sums: the station
                // can lie a single step beside its crossing.
                let (rise, e) = two_sum(station.at, p);
                let (fall, f) = two_sum(turns.part, -rise);
                let named = |line, sum: f64, rest| {
                    if line == Some(i) {
                        (sum.round(), 0.)
                    } else {
                        (sum, rest)
                    }
                };
                let (over, rest) = named(station.bottom, rise, e);
                let up = (k as f64 + over) + rest;
                let (under, rest) = named(station.top, fall, f - e);
                let down = ((turns.whole - k) as f64 + under) + rest;
                rows.push(if up <= 0. {
                    bottom
                } else if down <= 0. {
                    top
                } else {
                    let z = if up < down {
                        a + up * spec.pitch.abs()
                    } else {
                        b - down * spec.pitch.abs()
                    };
                    if !(previous < z && z < b) {
                        return Err(Error::Unknown);
                    }
                    previous = z;
                    self.root(spec, direction, z, false)?
                });
            }
        }
        Ok(Column {
            bottom,
            top,
            rows,
            direction,
        })
    }

    fn connect(
        &mut self,
        spec: Screw<'_>,
        caps: [u32; 2],
        l: &Column,
        r: &Column,
        skip: usize,
    ) -> Result<(), Error> {
        let det = l.direction[0] * r.direction[1] - l.direction[1] * r.direction[0];
        if det * spec.pitch.signum() <= 0. {
            return Err(Error::Unknown);
        }
        let mut tri = |mut v: [u32; 3]| {
            if spec.pitch < 0. {
                v.swap(1, 2);
            }
            self.mesh.triangles.push(v);
        };
        tri([caps[0], r.bottom, l.bottom]);
        tri([caps[1], l.top, r.top]);
        for (left, right) in l.rows.windows(2).zip(r.rows.windows(2).skip(skip)) {
            charge(self.budget, self.stop, 1)?;
            let (&[a, d], &[b, c]) = (left, right) else {
                return Err(Error::Defect);
            };
            // A clipped edge is a single indexed cap point.
            if b != c {
                tri([a, b, c]);
            }
            if a != d {
                tri([a, c, d]);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
