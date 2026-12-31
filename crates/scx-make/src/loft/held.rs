// Written for solidcorex. Apache-2.0.
// A port of solidcore #30579 (after the pin commit the derivation records name, so no file there to
// derive from): `solidcore-sweep/src/sweep/loft_rails/held.rs` (`HeldSections`, `shares`,
// `monotone_slope`, `only_shifted`; upstream: none, SMLib has no loft along rails), read at
// a892a8b7eac7c8bf391b524506b186589d496e39. Changes: the control points' slopes make one surface, whose
// rows the stations are, where the pin evaluates each point; a rational section's points go across in
// homogeneous space with the derivatives the pin's place and weight have at the sections. The skin
// through the stations keeps the equal spans too ([`HeldSections::skin`]).

//! The plain loft across sections some of whose neighbours are one shape, only shifted (PF10908).
//!
//! Across more than two sections the plain loft takes each control point along one curve through its
//! counterparts in every section. A section far along then moves the loft everywhere: between two
//! equal sections it narrows or widens, though both ask for the same shape (a wing whose root and
//! middle are equal, with a smaller tip).
//!
//! [`HeldSections`] is the loft for sections like that: each control point goes from section to
//! section on a cubic of its own, whose slope at a section comes from that section and its two
//! neighbours alone. Between two equal sections every control point moves alike, so the shape is
//! kept, and the loft has one tangent through every section. The first and the last section have a
//! neighbour on one side only: the loft ends there straight, as a natural cubic does, so a bend that
//! ends the loft goes on turning up to its last section. Where no two neighbours are equal, or all
//! are, there is nothing to hold and the one curve stays: round a bend it follows the bend more
//! closely.
//!
//! So is a leg, a span that the one rail runs straight along beside one it turns in
//! ([`rail_turns`](super::rail_turns)), though the loft grows along it: the sections where a bend begins and
//! ends are close together, and one curve through them all would bow the leg beside them. Beside an equal
//! span too the leg's way is the one at the section between them, as equal sections round a bend go the
//! bend's way there. The loft comes into a corner straight along a leg, whatever it does on the other side.
//!
//! On the inside of a bend whose axis is close to the sections the points hardly go on. With the speed they have
//! on the leg, or in a wider bend, beside it they would shoot past the next section and come back, and the loft
//! pass through itself. So beside a leg or a bend no point goes through a section at more than [`STEEPEST`] times
//! the speed it has on either side ([`Way::slowed`]): its way on a leg is a line at any speed. At the next section
//! of that leg it has the leg's speed again, or one curve on through both would swing back and forth there.

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::CompatibleCurves;
use scx_nurbs_surface::skin::{Across, Joint, Skinned, skin_hermite, skin_joined};

use super::build::MAX_DEGREE;
use super::error::{LoftDefect, LoftError};
use super::guide::{paid, pay};

/// How far two equal sections' control points may be from one shift, relative to the sections'
/// coordinates: the rounding of placing one drawn shape on two planes, a few sums and products of
/// coordinates that size (the pin's `PLACED`).
const PLACED: f64 = 64.0 * f64::EPSILON;

/// [`PLACED`] for sections that were turned back into parallel planes too, one turn after another
/// ([`rolled`](super::rolled)).
pub(super) const LAID: f64 = 1024.0 * f64::EPSILON;

/// How many times as fast as from a section to the next a point may leave it: a cubic whose slopes at its ends
/// are no steeper than this times the slope from end to end does not turn back between them.
const STEEPEST: f64 = 3.0;

/// What a span asks of the loft; the one that asks for more has the way at a section between two.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Hold {
    Free,
    /// Its two sections are equal.
    Equal,
    /// It is a leg.
    Leg,
}

/// The plain loft across sections with equal neighbours (the [module](self)).
pub(super) struct HeldSections {
    /// The derivatives of each section's control points in homogeneous space, as the loft comes in
    /// and as it leaves.
    slopes: Vec<[Across<3>; 2]>,
    /// Of each span, whether it runs straight between two equal sections, or on a leg.
    straight: Vec<bool>,
    holds: Vec<Hold>,
    /// The sections it turns a corner at, each with its share.
    corners: Vec<(usize, f64)>,
}

/// The way a loft comes into a section and the way it leaves it.
type Sides = [Way; 2];

/// One section's control points and weights.
type Row<'a> = (&'a [[f64; 3]], Option<&'a [f64]>);

impl HeldSections {
    /// The loft through `sections` at `v` that turns at each of `corners` the share given with it
    /// ([`skin_turned`](scx_nurbs_surface::skin::skin_turned)'s: 1 comes in and leaves straight).
    /// The spans `legs` run straight, between unequal sections too. `None` where there are none, and no two
    /// neighbours are equal and only shifted or all of them are.
    pub(super) fn of(
        sections: &CompatibleCurves<3>,
        v: &[f64],
        corners: &[(usize, f64)],
        legs: &[bool],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        Self::within(sections, v, corners, legs, PLACED, budget, stop)
    }

    /// [`HeldSections::of`] of sections whose equal ones are equal within `placed` of their coordinates.
    /// A row's control points are paid for each time they are gone over.
    pub(super) fn within(
        sections: &CompatibleCurves<3>,
        v: &[f64],
        corners: &[(usize, f64)],
        legs: &[bool],
        placed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let rows = rows(sections);
        let width = sections.knot_vector().point_count();
        let mut holds = Vec::with_capacity(rows.len());
        for (span, w) in rows.windows(2).enumerate() {
            pay(width, budget, stop)?;
            holds.push(if legs.get(span) == Some(&true) {
                Hold::Leg
            } else if matches!(w, [a, b] if only_shifted(a, b, placed)) {
                Hold::Equal
            } else {
                Hold::Free
            });
        }
        let all = |hold: Hold| holds.iter().all(|h| *h == hold);
        if all(Hold::Free) || all(Hold::Equal) {
            return Ok(None);
        }
        let (ways, mut sides) = ways_through(&rows, v, &holds, corners, budget, stop)?;
        let size = rows.iter().flat_map(|r| r.0).flatten();
        let moved = placed * size.fold(0.0_f64, |m, x| m.max(x.abs()));
        let straight = ways
            .iter()
            .zip(&holds)
            .zip(sides.windows(2))
            .map(|((way, &hold), w)| {
                // (the ways of two legs through a section are one but for where its points are rounded to)
                let moved = if hold == Hold::Leg { moved } else { 0.0 };
                let along = |side: &Way| side.along(way, moved);
                hold > Hold::Free && matches!(w, [[_, a], [b, _]] if along(a) && along(b))
            })
            .collect();
        slowed(&mut sides, &ways, &holds, corners);
        Ok(Some(Self {
            slopes: sides
                .iter()
                .zip(&rows)
                .map(|(sides, row)| sides.each_ref().map(|way| way.homogeneous(row)))
                .collect(),
            straight,
            holds,
            corners: corners.to_vec(),
        }))
    }

    /// The loft's surface through its `sections` at `v`.
    pub(super) fn plain(
        &self,
        sections: &CompatibleCurves<3>,
        v: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Skinned<3>, LoftError> {
        pay(sections.points().len(), budget, stop)?;
        Ok(skin_hermite(sections, v, &self.slopes)?)
    }

    /// The skin through `wires`, the sections and the stations between them, at `v`: straight across
    /// every span between equal sections whose stations, if any, lie on it within `zone`, and beside
    /// it a skin of its own that leaves it by its tangent. It turns a corner at each of the wires
    /// `corners`. `places` are the wires' spans and shares of them ([`Start`](super::guide::Start)).
    /// `None` where no span runs straight.
    ///
    /// A span with no station has the plain loft's own derivatives at its two sections, so its shape is the
    /// one its stations are read from. Through its sections alone the skin would be of a lower degree: a
    /// taper after an equal span was a parabola, 1.8 % too small, until the rail asked for a station
    /// (PF11442).
    ///
    /// The wires are paid for as they are looked at, the sections twice for a span without a station, and
    /// all of the wires again for the skin.
    #[allow(clippy::too_many_arguments)] // the wires, where they are and the run's
    pub(super) fn skin(
        &self,
        wires: &CompatibleCurves<3>,
        v: &[f64],
        corners: &[usize],
        places: &[(usize, f64)],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Skinned<3>>, LoftError> {
        let rows = rows(wires);
        let last = rows.len().saturating_sub(1);
        // The wire that is section `k`.
        let wire = |k: usize| {
            let at = places.partition_point(|&(s, share)| s < k || (s == k && share < 0.0));
            if places.get(at) == Some(&(k, 0.0)) {
                at
            } else {
                last
            }
        };
        // How the skin comes into each wire and leaves it, where that is given.
        let mut given: Vec<[Option<Way>; 2]> = vec![[None, None]; rows.len()];
        let mut runs = vec![false; self.straight.len()];
        let mut lines: Vec<(usize, usize, Way)> = Vec::new();
        for (span, _) in self.straight.iter().enumerate().filter(|(_, s)| **s) {
            let (a, b) = (wire(span), wire(span + 1));
            let (Some(from), Some(to), Some(&va), Some(&vb)) =
                (rows.get(a), rows.get(b), v.get(a), v.get(b))
            else {
                continue;
            };
            let way = paid(from.0.len(), budget, stop, || Way::of(from, to, vb - va))?;
            let mut on = true;
            for (k, (row, v)) in rows.iter().zip(v).enumerate().take(b + 1).skip(a) {
                // (the first is paid for with the way)
                if k > a {
                    pay(from.0.len(), budget, stop)?;
                }
                on = way.meets(from, row, v - va, zone);
                if !on {
                    break;
                }
            }
            if !on {
                continue;
            }
            if let Some(runs) = runs.get_mut(span) {
                *runs = true;
            }
            for (k, side) in [(a, 1), (b, 0)] {
                if corners.binary_search(&k).is_err()
                    && let Some(to) = given.get_mut(k).and_then(|sides| sides.get_mut(side))
                {
                    *to = Some(way.clone());
                }
            }
            lines.push((a, b, way));
        }
        if !runs.contains(&true) {
            return Ok(None);
        }
        // The spans that bend and have no station.
        let at: Vec<usize> = (0..=self.straight.len()).map(wire).collect();
        let bare: Vec<(usize, usize, usize)> = at
            .windows(2)
            .zip(&runs)
            .enumerate()
            .filter_map(|(span, (w, runs))| match w {
                &[a, b] if !runs && a + 1 == b => Some((span, a, b)),
                _ => None,
            })
            .collect();
        if !bare.is_empty() {
            let bad = LoftError::Defect(LoftDefect::Matching);
            let sections: Vec<Row<'_>> = at.iter().filter_map(|&k| rows.get(k).copied()).collect();
            let v: Vec<f64> = at.iter().filter_map(|&k| v.get(k).copied()).collect();
            let (ways, mut sides) =
                ways_through(&sections, &v, &self.holds, &self.corners, budget, stop)?;
            slowed(&mut sides, &ways, &self.holds, &self.corners);
            for (span, a, b) in bare {
                let (Some([_, on]), Some([into, _])) = (sides.get(span), sides.get(span + 1))
                else {
                    return Err(bad);
                };
                for (k, side, way) in [(a, 1, on), (b, 0, into)] {
                    let to = given.get_mut(k).and_then(|sides| sides.get_mut(side));
                    *to.ok_or(bad)? = Some(way.clone());
                }
            }
        }
        let round = self.holds.contains(&Hold::Leg);
        // The way from wire `k` to the next: on a bend its first station or its last.
        let beside = |k: usize| {
            let (from, to) = (rows.get(k)?, rows.get(k + 1)?);
            Some(Way::of(from, to, v.get(k + 1)? - v.get(k)?))
        };
        // How the loft goes through each wire but the corners where that is asked, and whether it is slowed there.
        let mut through: Vec<Option<(Way, bool)>> = vec![None; rows.len()];
        for (k, (([into, on], row), to)) in given.iter().zip(&rows).zip(&mut through).enumerate() {
            let plain = k > 0 && k < last && corners.binary_search(&k).is_err();
            if !plain || section_runs(&at, &runs, k) {
                continue;
            }
            let bends = if round && at.binary_search(&k).is_ok() {
                pay(row.0.len().saturating_mul(4), budget, stop)?;
                [beside(k - 1), beside(k)]
            } else {
                [None, None]
            };
            // (between two bends it is free where they go on about as fast)
            let way = into
                .as_ref()
                .or(on.as_ref())
                .cloned()
                .or_else(|| match &bends {
                    [Some(a), Some(b)] if a.steeper(b) || b.steeper(a) => {
                        Some(Way::through(a, b, shares(a, b)))
                    }
                    _ => None,
                });
            *to = way.map(|way| {
                let bends = || bends.iter().flatten();
                let slow = bends().any(|bend| way.steeper(bend));
                (bends().fold(way, |way, bend| way.slowed(bend)), slow)
            });
        }
        // The wire of a leg next to one it is slowed at.
        for (a, b, way) in lines {
            for (k, next) in [(a, a + 1), (b, b.saturating_sub(1))] {
                let slow = matches!(through.get(k), Some(Some((_, true))));
                let plain = next > 0 && next < last && corners.binary_search(&next).is_err();
                if slow
                    && plain
                    && let Some(to @ None) = through.get_mut(next)
                {
                    pay(way.points.len(), budget, stop)?;
                    *to = Some((way.clone(), false));
                }
            }
        }
        let mut joints: Vec<(usize, Joint<3>)> = Vec::new();
        let mut ends = [None, None];
        for (k, (([into, on], through), row)) in
            given.into_iter().zip(through).zip(&rows).enumerate()
        {
            let across = |way: Option<Way>| way.map(|way| way.homogeneous(row));
            if k == 0 {
                ends[0] = across(on);
            } else if k == last {
                ends[1] = across(into);
            } else if corners.binary_search(&k).is_ok() {
                joints.push((k, Joint::Corner([across(into), across(on)])));
            } else if let Some((way, _)) = through {
                joints.push((k, Joint::Tangent(way.homogeneous(row))));
            }
        }
        pay(wires.points().len(), budget, stop)?;
        Ok(Some(skin_joined(wires, v, MAX_DEGREE, &joints, &ends)?))
    }
}

/// Whether wire `k` is a section, one of `at`, between two spans that run straight (`runs`): the skin is
/// one piece there.
fn section_runs(at: &[usize], runs: &[bool], k: usize) -> bool {
    at.binary_search(&k)
        .ok()
        .and_then(|s| runs.get(s.checked_sub(1)?..=s))
        .is_some_and(|r| r.iter().all(|&r| r))
}

/// The straight ways between the sections `rows` at `v`, and the ways the loft comes into and leaves each
/// by, whose spans ask for `holds` and that turns the shares `corners` of a corner. The rows are
/// paid for twice.
fn ways_through(
    rows: &[Row<'_>],
    v: &[f64],
    holds: &[Hold],
    corners: &[(usize, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Way>, Vec<Sides>), LoftError> {
    let width = rows.first().map_or(0, |r| r.0.len());
    let ways: Vec<Way> = paid(width * rows.len(), budget, stop, || {
        rows.windows(2)
            .zip(v.windows(2))
            .filter_map(|(r, v)| Some(Way::of(r.first()?, r.get(1)?, v.get(1)? - v.first()?)))
            .collect()
    })?;
    let bad = LoftError::Defect(LoftDefect::Matching);
    let inner = |k: usize| -> Result<Way, LoftError> {
        let (a, b) = (ways.get(k - 1).ok_or(bad)?, ways.get(k).ok_or(bad)?);
        let part = match (holds.get(k - 1), holds.get(k)) {
            (Some(a), Some(b)) if a > b => [1.0, 0.0],
            (Some(a), Some(b)) if a < b => [0.0, 1.0],
            _ => shares(a, b),
        };
        Ok(Way::through(a, b, part))
    };
    // As the loft comes into inner section `k`, and as it leaves it.
    let sides = |k: usize| -> Result<Sides, LoftError> {
        let through = inner(k)?;
        let turned = corners.binary_search_by_key(&k, |&(c, _)| c).ok();
        Ok(match turned.and_then(|i| corners.get(i)) {
            Some(&(_, s)) => {
                // (a leg is straight up to the corner)
                let side = |span: usize| {
                    let leg = holds.get(span) == Some(&Hold::Leg);
                    let way = ways.get(span).ok_or(bad)?;
                    Ok::<_, LoftError>(through.toward(way, if leg { 1.0 } else { s }))
                };
                [side(k - 1)?, side(k)?]
            }
            None => [through.clone(), through],
        })
    };
    let last = rows.len().saturating_sub(1);
    let mut out = Vec::with_capacity(rows.len());
    for k in 0..rows.len() {
        pay(width, budget, stop)?;
        // The one span at an end ends straight there, as a natural cubic does.
        out.push(if k == 0 {
            let [beside, _] = sides(1)?;
            let end = ways.first().ok_or(bad)?.natural(&beside);
            [end.clone(), end]
        } else if k == last {
            let [_, beside] = sides(last - 1)?;
            let end = ways.last().ok_or(bad)?.natural(&beside);
            [end.clone(), end]
        } else {
            sides(k)?
        });
    }
    Ok((ways, out))
}

/// Slows the ways `sides` at the inner sections of a loft with legs, `ways` the straight ones beside them
/// ([`Way::slowed`]). At a corner the two sides have a way each.
fn slowed(sides: &mut [Sides], ways: &[Way], holds: &[Hold], corners: &[(usize, f64)]) {
    if !holds.contains(&Hold::Leg) {
        return;
    }
    let inner = (1..).zip(sides.iter_mut().skip(1)).zip(ways.windows(2));
    for ((k, sides), beside) in inner {
        if corners.binary_search_by_key(&k, |&(c, _)| c).is_err() {
            for way in &mut *sides {
                *way = beside
                    .iter()
                    .fold(way.clone(), |way, bend| way.slowed(bend));
            }
        }
    }
}

/// The rows of `sections`.
fn rows(sections: &CompatibleCurves<3>) -> Vec<Row<'_>> {
    let n = sections.knot_vector().point_count();
    sections
        .points()
        .chunks_exact(n)
        .enumerate()
        .map(|(k, p)| {
            (
                p,
                sections.weights().and_then(|w| w.get(k * n..(k + 1) * n)),
            )
        })
        .collect()
}

/// The derivatives of a row's control points, and their weights', across the loft.
#[derive(Clone)]
struct Way {
    /// How far on the span it is over reaches (unused of one through a section).
    width: f64,
    points: Vec<Vec3>,
    weights: Vec<f64>,
}

impl Way {
    /// The straight way from row `a` to row `b`, `width` on.
    fn of(a: &Row<'_>, b: &Row<'_>, width: f64) -> Self {
        let place = |p: &[f64; 3]| Point3::from_array(*p);
        let weights = match (a.1, b.1) {
            (Some(a), Some(b)) => a.iter().zip(b).map(|(a, b)| (b - a) / width).collect(),
            _ => Vec::new(),
        };
        Self {
            width,
            points: a
                .0
                .iter()
                .zip(b.0)
                .map(|(a, b)| (place(b) - place(a)) / width)
                .collect(),
            weights,
        }
    }

    /// The way through a section between the ways `a` and `b`, by `part` of each; the weights' takes
    /// neither side past a section.
    fn through(a: &Self, b: &Self, part: [f64; 2]) -> Self {
        Self {
            width: 0.0,
            points: a
                .points
                .iter()
                .zip(&b.points)
                .map(|(&p, &q)| p * part[0] + q * part[1])
                .collect(),
            weights: a
                .weights
                .iter()
                .zip(&b.weights)
                .map(|(&l, &r)| monotone_slope((l, a.width), (r, b.width)))
                .collect(),
        }
    }

    /// The way at the free end of the span with this straight way that has `inner` at its other end:
    /// with no bend there. The weights' stays straight.
    fn natural(&self, inner: &Self) -> Self {
        Self {
            width: 0.0,
            points: self
                .points
                .iter()
                .zip(&inner.points)
                // (a span that only shifts stays straight to the last digit)
                .map(|(&s, &i)| if s == i { s } else { s * 1.5 - i * 0.5 })
                .collect(),
            weights: self.weights.clone(),
        }
    }

    /// `share` of the way from this one to `to`.
    fn toward(&self, to: &Self, share: f64) -> Self {
        if share == 1.0 {
            return to.clone();
        }
        Self {
            width: 0.0,
            points: self
                .points
                .iter()
                .zip(&to.points)
                .map(|(&a, &b)| a + (b - a) * share)
                .collect(),
            weights: self
                .weights
                .iter()
                .zip(&to.weights)
                .map(|(a, b)| a + (b - a) * share)
                .collect(),
        }
    }

    /// Whether a point of this way is more than [`STEEPEST`] times as fast as on `other`.
    fn steeper(&self, other: &Self) -> bool {
        let steeper = |(a, b): (&Vec3, &Vec3)| a.length() > STEEPEST * b.length();
        self.points.iter().zip(&other.points).any(steeper)
    }

    /// This way with no point of it faster than [`STEEPEST`] times what it is on `bend`.
    fn slowed(&self, bend: &Self) -> Self {
        let slow = |(&way, on): (&Vec3, &Vec3)| {
            let (fast, most) = (way.length(), STEEPEST * on.length());
            if fast > most {
                way * (most / fast)
            } else {
                way
            }
        };
        Self {
            width: self.width,
            points: self.points.iter().zip(&bend.points).map(slow).collect(),
            weights: self.weights.clone(),
        }
    }

    /// Whether this way is `other`, to rounding, or leads no farther than `moved` from it over its span.
    fn along(&self, other: &Self, moved: f64) -> bool {
        let size = other.points.iter().fold(0.0_f64, |m, d| m.max(d.length()));
        let near = |(a, b): (&Vec3, &Vec3)| {
            let apart = (*a - *b).length();
            apart <= 16.0 * f64::EPSILON * size || apart * other.width <= moved
        };
        self.points.iter().zip(&other.points).all(near)
    }

    /// Whether `row`, `on` past `from` along this way, is where it leads within `zone`, with `from`'s
    /// weights to rounding.
    fn meets(&self, from: &Row<'_>, row: &Row<'_>, on: f64, zone: f64) -> bool {
        let place = |p: &[f64; 3]| Point3::from_array(*p);
        let near = |((a, b), d): ((&[f64; 3], &[f64; 3]), &Vec3)| {
            (place(b) - (place(a) + *d * on)).length() <= zone
        };
        from.0.iter().zip(row.0).zip(&self.points).all(near) && same_weights(from, row)
    }

    /// The derivatives of `row`'s homogeneous control points: `(w P)' = w' P + w P'`.
    fn homogeneous(&self, row: &Row<'_>) -> Across<3> {
        let Some(weights) = row.1 else {
            return (self.points.iter().map(|d| d.to_array()).collect(), None);
        };
        let points = self
            .points
            .iter()
            .zip(row.0)
            .zip(weights.iter().zip(&self.weights))
            .map(|((d, p), (&w, &dw))| (Point3::from_array(*p).to_vec() * dw + *d * w).to_array())
            .collect();
        (points, Some(self.weights.clone()))
    }
}

/// How much of the way before and of the way after a section is the loft's there. Taken over all
/// control points at once, a way is one long vector: none where one side does not move or the two
/// point apart, or the weighted mean of the two directions at the harmonic mean of the two lengths.
fn shares(before: &Way, after: &Way) -> [f64; 2] {
    let (mut ll, mut rr, mut lr) = (0.0, 0.0, 0.0);
    for (&l, &r) in before.points.iter().zip(&after.points) {
        ll += l.dot(l);
        rr += r.dot(r);
        lr += l.dot(r);
    }
    if ll > 0.0 && rr > 0.0 && lr >= 0.0 {
        let l = (2.0 * after.width + before.width) / ll.sqrt();
        let r = (after.width + 2.0 * before.width) / rr.sqrt();
        [l / (l + r), r / (l + r)]
    } else {
        [0.0; 2]
    }
}

/// The slope a weight has at a section, from the slope and the width on each side: none where it
/// turns, else their weighted harmonic mean, which overshoots neither side.
fn monotone_slope((dl, hl): (f64, f64), (dr, hr): (f64, f64)) -> f64 {
    if dl * dr <= 0.0 {
        return 0.0;
    }
    let (l, r) = (2.0 * hr + hl, hr + 2.0 * hl);
    (l + r) / (l / dl + r / dr)
}

/// Whether `b` is `a` shifted: every control point by the same way, within `placed`, and of the
/// same weight.
fn only_shifted(a: &Row<'_>, b: &Row<'_>, placed: f64) -> bool {
    let place = |p: &[f64; 3]| Point3::from_array(*p);
    let pairs = || a.0.iter().zip(b.0).map(|(p, q)| (place(p), place(q)));
    let Some(shift) = pairs().next().map(|(p, q)| q - p) else {
        return false;
    };
    let size = pairs().fold(0.0_f64, |m, (p, q)| {
        m.max(p.to_vec().length()).max(q.to_vec().length())
    });
    pairs().all(|(p, q)| (q - p - shift).length() <= placed * size) && same_weights(a, b)
}

/// Whether two rows have the same weights, to the rounding of placing them.
fn same_weights(a: &Row<'_>, b: &Row<'_>) -> bool {
    match (a.1, b.1) {
        (Some(a), Some(b)) => a
            .iter()
            .zip(b)
            .all(|(p, q)| (p - q).abs() <= PLACED * p.abs().max(q.abs())),
        _ => true,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_nurbs::{Approach, KnotVector};

    use super::*;

    /// A row of control points and their one weight.
    type Ring = (Vec<[f64; 3]>, f64);

    /// A step that pays as it goes.
    type Ask<'a> = dyn Fn(&mut Budget, &Stop) -> Result<bool, LoftError> + 'a;

    /// The corners of the square from -7 to 7, times `scale`, moved by `to`, the first again last.
    fn square(scale: f64, to: [f64; 3]) -> Ring {
        let corner = |x: f64, y: f64| [scale * x + to[0], scale * y + to[1], to[2]];
        let [a, b, c, d] = [(7.0, 7.0), (-7.0, 7.0), (-7.0, -7.0), (7.0, -7.0)];
        let ring = [a, b, c, d, a].map(|(x, y)| corner(x, y));
        (ring.to_vec(), 1.0)
    }

    fn sections(rings: &[Ring]) -> CompatibleCurves<3> {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let points = rings.iter().flat_map(|r| r.0.clone()).collect();
        let weights = rings.iter().flat_map(|r| [r.1; 5]).collect();
        CompatibleCurves::new(knots, rings.len(), points, Some(weights)).unwrap()
    }

    fn held(rings: &[Ring], v: &[f64]) -> Option<Skinned<3>> {
        let s = sections(rings);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let held = HeldSections::of(&s, v, &[], &[], budget, stop).unwrap()?;
        Some(held.plain(&s, v, budget, stop).unwrap())
    }

    fn placed(loft: &Skinned<3>, u: f64, v: f64) -> Point3 {
        Point3::from_array(loft.surface.point([u, v], [Approach::Above; 2]).unwrap())
    }

    /// The largest distance between the corners of the loft at `v` and `ring`.
    fn off(loft: &Skinned<3>, v: f64, ring: &Ring) -> f64 {
        ring.0.iter().zip(0..).fold(0.0, |m, (p, i)| {
            let u = f64::from(i) / 4.0;
            m.max(placed(loft, u, v).distance(Point3::from_array(*p)))
        })
    }

    // Finding the equal sections, the plain loft and a round's skin over the wires each pay for the rows
    // they go over: with one unit less, or stopped, each says so.
    #[test]
    fn the_rows_gone_over_are_charged_and_polled() {
        let at = |z: f64| square(1.0, [0.0, 0.0, z]);
        let s = sections(&[at(0.0), at(63.0), square(0.7, [11.0, 0.0, 82.0])]);
        let v = [0.0, 0.75, 1.0];
        let free = (&mut Budget::unlimited(), &Stop::new());
        let held = HeldSections::of(&s, &v, &[], &[], free.0, free.1)
            .unwrap()
            .unwrap();
        let find: &Ask = &|b, stop| Ok(HeldSections::of(&s, &v, &[], &[], b, stop)?.is_some());
        let plain: &Ask = &|b, stop| held.plain(&s, &v, b, stop).map(|_| true);
        let places = [(0, 0.0), (1, 0.0), (1, 1.0)];
        let skin: &Ask = &|b, stop| Ok(held.skin(&s, &v, &[], &places, 1e-5, b, stop)?.is_some());
        // Rows of 5: two pairs, three rows, three rows; three rows; two wires, three rows twice for the
        // span without a station, three rows.
        for (ask, rows) in [(find, 8), (plain, 3), (skin, 11)] {
            let mut budget = Budget::new(1 << 20);
            assert_eq!(ask(&mut budget, &Stop::new()), Ok(true));
            assert_eq!(budget.used(), 5 * rows);
            let short = ask(&mut Budget::new(5 * rows - 1), &Stop::new());
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&mut Budget::new(1 << 20), &stop);
            assert!(matches!(stopped, Err(LoftError::Stopped(_))), "{stopped:?}");
        }
    }

    // What reads rows is not begun before they are paid for: with no grant, or stopped, it does not run.
    #[test]
    fn nothing_is_read_before_it_is_paid_for() {
        let stop = Stop::new();
        stop.set();
        for (grant, stop, runs) in [(5, Stop::new(), 1), (0, Stop::new(), 0), (5, stop, 0)] {
            let mut ran = 0;
            let got = paid(5, &mut Budget::new(grant), &stop, || ran += 1);
            assert_eq!((got.is_ok(), ran), (runs == 1, runs), "{grant}");
        }
    }

    // Squares 0, 10, 12 and 30 along z, the middle two 2 apart and half as large: held as legs the first and
    // the last span are ruled, from square to square, and the way between them goes on from both. Nothing is
    // held of the same squares with no leg, for no two neighbours are equal.
    #[test]
    fn a_leg_is_ruled_though_its_sections_differ() {
        let rings = [(1.0, 0.0), (0.5, 10.0), (0.4, 12.0), (1.0, 30.0)];
        let rings = rings.map(|(k, z)| square(k, [0.0, 0.0, z]));
        let (s, v) = (sections(&rings), [0.0, 1.0 / 3.0, 0.4, 1.0]);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        assert!(
            HeldSections::of(&s, &v, &[], &[], budget, stop)
                .unwrap()
                .is_none()
        );
        let legs = [true, false, true];
        let held = HeldSections::of(&s, &v, &[], &legs, budget, stop)
            .unwrap()
            .unwrap();
        let loft = held.plain(&s, &v, budget, stop).unwrap();
        for i in 0..=4 {
            let t = f64::from(i) / 4.0;
            let first = square(1.0 - 0.5 * t, [0.0, 0.0, 10.0 * t]);
            assert!(off(&loft, v[1] * t, &first) < 1e-12, "{t}");
            let last = square(0.4 + 0.6 * t, [0.0, 0.0, 12.0 + 18.0 * t]);
            assert!(off(&loft, v[2] + (1.0 - v[2]) * t, &last) < 1e-12, "{t}");
        }
    }

    // Beside two equal squares, that would go on straight themselves, the leg's way is the one at the square
    // between them; and at a corner a leg goes straight up to it, by whatever share the rail turns there.
    #[test]
    fn a_leg_goes_before_equal_sections_and_up_to_a_corner() {
        let rings = [(1.0, 0.0), (0.5, 10.0), (0.5, 20.0)].map(|(k, z)| square(k, [0.0, 0.0, z]));
        let (s, v) = (sections(&rings), [0.0, 0.5, 1.0]);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let half = square(0.75, [0.0, 0.0, 5.0]);
        for (legs, corners, ruled) in [
            (&[true, false][..], &[][..], true),
            (&[true, false], &[(1, 0.3)], true),
            (&[], &[], false),
            (&[], &[(1, 0.3)], false),
        ] {
            let held = HeldSections::of(&s, &v, corners, legs, budget, stop)
                .unwrap()
                .unwrap();
            let loft = held.plain(&s, &v, budget, stop).unwrap();
            assert_eq!(
                off(&loft, 0.25, &half) < 1e-12,
                ruled,
                "{legs:?}, {corners:?}"
            );
        }
    }

    // solidcore `sweep/loft_rails/held.rs`, `equal_sections_stay_equal_before_a_taper`: two equal
    // squares 63 apart, then one of 0.7 their size, 19 further on and 11 aside. The first span only
    // shifts. In the second, `t` of the way across, the path starts with the first span's slope, none
    // in x and y and 84 a unit along z (63 over the 0.75 before), 21 over this 0.25, and ends with no
    // bend: the cubic is `(3 t² - t³) / 2` of the change in x and y, and `63 + 21 t - 3 t² + t³` in z.
    #[test]
    fn equal_sections_stay_equal_before_a_taper() {
        let at = |z: f64| square(1.0, [0.0, 0.0, z]);
        let rings = [at(0.0), at(63.0), square(0.7, [11.0, 0.0, 82.0])];
        let there = held(&rings, &[0.0, 0.75, 1.0]).unwrap();
        let [a, b, c] = rings;
        let back = held(&[c, b, a], &[0.0, 0.25, 1.0]).unwrap();
        for step in 0..=8 {
            let t = f64::from(step) / 8.0;
            let s = t * t * (3.0 - t) / 2.0;
            let taper = square(1.0 - 0.3 * s, [11.0 * s, 0.0, 63.0 + 21.0 * t - 2.0 * s]);
            for (v, ring) in [(0.75 * t, at(63.0 * t)), (0.75 + 0.25 * t, taper)] {
                assert!(off(&there, v, &ring) < 1e-11, "{v}");
                assert!(off(&back, 1.0 - v, &ring) < 1e-11, "{v} back");
            }
        }
    }

    // `a_taper_between_two_runs_of_equal_sections`: between two runs of equal sections the loft leaves
    // the first and meets the second with their slope, none in the size: half way it is of the mean
    // size, and a quarter of the way `3/16 - 2/64 = 5/32` of the change is done.
    #[test]
    fn a_taper_between_two_runs_of_equal_sections() {
        let at = |scale: f64, z: f64| square(scale, [0.0, 0.0, z]);
        let rings = [at(1.0, 0.0), at(1.0, 9.0), at(0.6, 18.0), at(0.6, 27.0)];
        let loft = held(&rings, &[0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]).unwrap();
        for (t, scale) in [(0.0, 1.0), (0.25, 1.0 - 0.4 * 5.0 / 32.0), (0.5, 0.8)] {
            let ring = at(scale, 9.0 + 9.0 * t);
            assert!(off(&loft, (1.0 + t) / 3.0, &ring) < 1e-11, "{t}");
        }
        assert!(off(&loft, 5.0 / 6.0, &at(0.6, 22.5)) < 1e-11);
    }

    // `a_section_between_two_others_has_one_tangent`, and its weights, 1, 1, 2 and 5, which go through
    // every section and never turn.
    #[test]
    fn a_section_between_two_others_has_one_tangent() {
        let at = |scale: f64, z: f64, w: f64| (square(scale, [0.0, 0.0, z]).0, w);
        let rings = [
            at(1.0, 0.0, 1.0),
            at(1.0, 60.0, 1.0),
            at(1.2, 160.0, 2.0),
            at(1.5, 190.0, 5.0),
        ];
        let v = [0.0, 0.25, 0.55, 1.0];
        let loft = held(&rings, &v).unwrap();
        for (ring, v) in rings.iter().zip(v) {
            assert!(off(&loft, v, ring) < 1e-11, "{v}");
        }
        // 1.4 over 0.3 before the third and 2.1 over 0.45 after it: 14/3 a unit in x and y; z has the
        // mean of the two directions, weighted 1.2 to 1.05, at the harmonic mean of the lengths.
        let aside = 14.0 / 3.0;
        let length = |up: f64| (2.0 * aside * aside + up * up).sqrt();
        let (before, after) = (100.0 / 0.3, 30.0 / 0.45);
        let (l, r) = (1.2 / length(before), 1.05 / length(after));
        let right = Vec3::new(aside, aside, (l * before + r * after) / (l + r));
        let h = 1e-6;
        let at = |d: f64| placed(&loft, 0.0, 0.55 + d);
        for slope in [at(h) - at(0.0), at(0.0) - at(-h)] {
            assert!((slope / h - right).length() < 1e-2, "{slope:?}");
        }
        let net = loft.surface.weights().unwrap();
        let first = net.rows().next().unwrap();
        assert!(first.windows(2).all(|w| w[0] <= w[1] + 1e-12), "{first:?}");
    }

    // `sections_with_nothing_to_hold`: none where no neighbours are equal, where all are, or where
    // equal sections are not neighbours; far from the origin equal is equal but for the rounding.
    #[test]
    fn sections_with_nothing_to_hold() {
        let at = |scale: f64, x: f64, z: f64| square(scale, [x, 0.0, z]);
        let holds = |rings: [Ring; 3]| held(&rings, &[0.0, 0.5, 1.0]).is_some();
        assert!(!holds([
            at(1.0, 0.0, 0.0),
            at(0.9, 0.0, 9.0),
            at(0.8, 0.0, 23.0)
        ]));
        assert!(!holds([
            at(1.0, 0.0, 0.0),
            at(1.0, 2.0, 9.0),
            at(1.0, 0.0, 23.0)
        ]));
        assert!(!holds([
            at(1.0, 0.0, 0.0),
            at(0.9, 0.0, 9.0),
            at(1.0, 0.0, 23.0)
        ]));
        assert!(holds([
            at(1.0, 0.0, 0.0),
            at(1.0, 2.0, 9.0),
            at(0.9, 0.0, 23.0)
        ]));
        let far = |z: f64| square(1.0, [1.0e5 + 0.1 * z, -3.0e5 + 0.3 * z, z]);
        assert!(holds([far(0.0), far(7.0), at(0.9, 1.0e5, 23.0)]));
        let heavier = (at(1.0, 0.0, 9.0).0, 1.5);
        assert!(!holds([at(1.0, 0.0, 0.0), heavier, at(0.8, 0.0, 23.0)]));
    }
}
