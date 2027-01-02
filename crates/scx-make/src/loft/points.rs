// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections/points.rs`
// (`section_point_nearest`, `share`, `profile_point`, `profile_fraction`, `nearest_on_curve`,
// `paired_points`) and `solidcore-ops/src/sweep.rs` (`loft_section_point`,
// `profile_curve_point`, `profile_curve_fraction`, `loft_paired_points`).
// Upstream record (verbatim from the first): Points of loft sections: a point in space as a
// point of a section, a curve drawn as pieces of equal share read at a fraction and back, and
// the points the loft's skin pairs with a point.
// Changes: a segment's nearest point is the loft's own (`section::nearest`: exact on lines and
// arcs, chords polished by Newton on ellipse arcs and cubics) instead of the pin's 64 samples
// and golden sections; the pairing reads the skin's own section curves (piece or run `j` on
// `[j, j + 1]`, the same `u` on every section) instead of rebuilding the runs as curves; a
// point not on its section is a typed refusal where the pin answered `None` for some ways of
// missing and refused others. Errors are typed.
//! Points of loft sections, for an application's handles (task `PF123`): a point in space as a
//! point of a section ([`loft_section_point`]), a curve drawn as pieces of equal share read at a
//! fraction and back ([`profile_point`], [`profile_fraction`]), and the points the loft's skin
//! pairs with a point of one section ([`loft_paired_points`]).
//!
//! The skin pairs what its sections' curves hold at one parameter: piece or run `j` of every
//! section lies on `[j, j + 1]` of its curve ([`super::nurbs`]), and the skin's row at each
//! section is that curve. So a point's partners are found by its parameter on its own section's
//! curve, read on every other section's curve and back onto that section as it was given.

use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_planar::Segment;

use super::build::Loft;
use super::connect::SectionPoint;
use super::error::{LoftError, LoftRefusal};
use super::nurbs;
use super::rails::crossed;
use super::section::{
    Holds, MIN_EDGE, Piece, Section, Way, closed, matched, nearest, on_piece, pieces_in, stations,
};
use super::sheet::open_curves;
use crate::error::MakeError;

/// How near two points are the same place, as a share of the largest coordinate: what a spline's
/// search for its nearest point answers to ([`scx_curve::Curve::invert_within`]).
pub(super) const NEAR: f64 = 1e-12;
/// Points tried on each knot span of a section's curve before the golden sections (the pin's
/// nine).
const SPAN_SAMPLES: u32 = 8;
/// Golden-section steps after the samples (the pin's).
const GOLDEN_STEPS: usize = 80;

/// The point of `section` (number `index` among the loft's, for its refusals) nearest `point`
/// in space: which segment and the fraction of that segment's own parameter, and how far it is
/// (off the section's plane included). `None` for a section with no segments.
///
/// # Errors
///
/// [`LoftRefusal::NotFinite`] for a point that is not finite; [`LoftRefusal::Degenerate`] for a
/// segment of no length.
pub fn loft_section_point(
    section: &Section,
    index: usize,
    point: Point3,
) -> Result<Option<(SectionPoint, f64)>, LoftError> {
    if !point.is_finite() {
        return Err(LoftError::Refused(LoftRefusal::NotFinite {
            section: index,
        }));
    }
    Ok(nearest_on_section(section, index, point, None)?
        .map(|(segment, fraction, gap)| (SectionPoint { segment, fraction }, gap)))
}

/// The segment of `section` (or segment `only`) nearest `point`, the fraction of its parameter
/// and how far it is, off the section's plane included.
fn nearest_on_section(
    section: &Section,
    index: usize,
    point: Point3,
    only: Option<usize>,
) -> Result<Option<(usize, f64, f64)>, LoftError> {
    let frame = &section.frame;
    let (x, y) = (*frame.x(), *frame.y());
    let pieces = pieces_in(index, frame, &section.segments, x, y)?;
    let d = point - frame.origin();
    let height = d.dot(*frame.z());
    let near = nearest_piece(&pieces, Point2::new(d.dot(x), d.dot(y)), only);
    Ok(near.map(|(i, fraction, gap)| (i, fraction, (gap * gap + height * height).sqrt())))
}

/// The fraction of segment `segment` of `section` nearest `point`, and how far it is.
pub(super) fn nearest_on_piece(
    section: &Section,
    index: usize,
    segment: usize,
    point: Point3,
) -> Result<Option<(f64, f64)>, LoftError> {
    let near = nearest_on_section(section, index, point, Some(segment))?;
    Ok(near.map(|(_, fraction, gap)| (fraction, gap)))
}

/// The point at `fraction` (0 to 1) of a curve drawn as `segments` of equal share: segment
/// `⌊fraction n⌋` at the rest of `fraction n` of its own parameter (the last takes 1).
///
/// # Errors
///
/// [`LoftRefusal::PointOffSection`] (section 0) for no segments or a fraction not in `[0, 1]`;
/// [`LoftRefusal::NotFinite`] for a point that is not finite.
pub fn profile_point(segments: &[Segment], fraction: f64) -> Result<Point2, LoftError> {
    let off = LoftError::Refused(LoftRefusal::PointOffSection { section: 0 });
    if !(0.0..=1.0).contains(&fraction) {
        return Err(off);
    }
    let (piece, t) = share(segments.len(), fraction);
    let p = segments.get(piece).ok_or(off)?.point_at(t);
    if p.x.is_finite() && p.y.is_finite() {
        Ok(p)
    } else {
        Err(LoftError::Refused(LoftRefusal::NotFinite { section: 0 }))
    }
}

/// The fraction (0 to 1) of a curve drawn as `segments` of equal share nearest `point`, and how
/// far the point at that fraction is ([`profile_point`] reads it as the nearest point): on every
/// segment, or on segment `hint` alone where it is one of them. `None` for no segments.
///
/// The fraction names the segment the point was found on. The one exception is a joint, whose
/// fraction is the start of the segment after it: it stands for the end of the one before only
/// where that end and that start are given as the same point. At any other joint the end is given
/// by a number that still names its own segment.
///
/// # Errors
///
/// [`LoftRefusal::NotFinite`] for a point that is not finite; [`LoftRefusal::Degenerate`] for a
/// segment of no length; [`LoftRefusal::PointNotHeld`] where none of the numbers tried reads back
/// as the nearest point within [`NEAR`] times the largest of 1 and the distances from the origin of
/// it, of `point` and of the segment (its ends and its parameter midpoint): among thousands of
/// segments the numbers are that far apart.
pub fn profile_fraction(
    segments: &[Segment],
    point: Point2,
    hint: Option<usize>,
) -> Result<Option<(f64, f64)>, LoftError> {
    if !(point.x.is_finite() && point.y.is_finite()) {
        return Err(LoftError::Refused(LoftRefusal::NotFinite { section: 0 }));
    }
    let world = Frame::WORLD;
    let pieces = pieces_in(0, &world, segments, *world.x(), *world.y())?;
    let hint = hint.filter(|h| *h < pieces.len());
    #[allow(clippy::cast_precision_loss)] // a count of segments
    let n = pieces.len() as f64;
    let Some((segment, t, _)) = nearest_piece(&pieces, point, hint) else {
        return Ok(None);
    };
    #[allow(clippy::cast_precision_loss)] // an index among them
    let guess = (segment as f64 + t) / n;
    let not_held = LoftError::Refused(LoftRefusal::PointNotHeld {
        section: 0,
        segment,
    });
    let own = segments.get(segment).ok_or(not_held)?;
    let on = own.point_at(t);
    let size = [on, point, own.start(), own.point_at(0.5), own.end()]
        .iter()
        .fold(1.0, |most: f64, p| most.max(p.to_vec().length()));
    // Whether the segment after this one starts at the very point this one ends at.
    let joined = segments
        .get(segment + 1)
        .is_some_and(|next| next.start() == own.end());
    let mut best: Option<(f64, f64, f64)> = None;
    for f in beside(guess) {
        let (named, along) = share(segments.len(), f);
        let joint = joined && named == segment + 1 && along == 0.0;
        if !(named == segment || joint) {
            continue;
        }
        let read = profile_point(segments, f)?;
        let off = read.distance(on);
        if off <= NEAR * size && best.is_none_or(|b| off < b.0) {
            best = Some((off, f, read.distance(point)));
        }
    }
    let (_, f, gap) = best.ok_or(not_held)?;
    Ok(Some((f, gap)))
}

/// `guess` and the two doubles on each side of it, kept in 0 to 1: a joint belongs to one of its
/// two sides, and a rounding can cross it.
pub(super) fn beside(guess: f64) -> [f64; 5] {
    let (down, up) = (guess.next_down(), guess.next_up());
    [guess, down, up, down.next_down(), up.next_up()].map(|f| f.clamp(0.0, 1.0))
}

/// The points the skin of the loft through `sections` pairs with `point` on section `section`:
/// one on every section as given, in loft order (`point` itself on its own). Closed sections
/// are matched as [`loft`](super::loft) (and [`loft_rails`](super::loft_rails) along `rails`)
/// matches them with `how`'s connectors, open ones as [`loft_open_by`](super::loft_open_by)
/// does by `how`'s rules.
/// `None` where the point is farther than [`MIN_EDGE`] (relative to its size) from its
/// section's curve as the skin takes it.
///
/// # Errors
///
/// [`LoftRefusal::PointOffSection`] for a section, segment or fraction not there; those of the
/// matching ([`loft_connectors`](super::loft_connectors), [`super::open_connectors`]) and of
/// [`loft_section_point`].
pub fn loft_paired_points(
    sections: &[Section],
    how: &Loft,
    rails: &[NurbsCurve<3>],
    section: usize,
    point: SectionPoint,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<SectionPoint>>, MakeError> {
    how.rules.check()?;
    let off = || LoftError::Refused(LoftRefusal::PointOffSection { section });
    let own = sections.get(section).ok_or_else(off)?;
    let segment = own.segments.get(point.segment).ok_or_else(off)?;
    if !(0.0..=1.0).contains(&point.fraction) {
        return Err(off().into());
    }
    let res = cx.doc.resolution().zone().mm();
    let round = sections
        .iter()
        .enumerate()
        .all(|(k, s)| closed(k, &s.segments, res).is_ok());
    let curves: Vec<NurbsCurve<3>> = if round {
        let rails = crossed(rails);
        let to = Holds {
            unguided: false,
            apex: None,
            connectors: &how.connectors,
            corners: &[],
            motions: &[],
            rails: &rails,
            way: Way::Step,
            within: 0.0,
            piecewise: false,
            uncapped: false,
            again: false,
            rules: how.rules,
        };
        let mut budget = cx.budget();
        let made = matched(sections, to, res, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        let made = made?;
        for &owed in &made.owed {
            cx.scratch.owe(owed, None);
        }
        let (wires, _) = nurbs::walled(&made.placed, made.joins.as_deref(), None, res)?;
        (0..wires.count()).filter_map(|k| wires.curve(k)).collect()
    } else {
        open_curves(sections, &how.connectors, how.rules, cx)?
    };
    let p2 = segment.point_at(point.fraction);
    let frame = &own.frame;
    let at = frame.origin() + *frame.x() * p2.x + *frame.y() * p2.y;
    let Some((u, gap)) = curves.get(section).and_then(|c| nearest_on_curve(c, at)) else {
        return Ok(None);
    };
    if gap.is_nan() || gap > MIN_EDGE * at.to_vec().length().max(1.0) {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(sections.len());
    for (k, (s, c)) in sections.iter().zip(&curves).enumerate() {
        if k == section {
            out.push(point);
            continue;
        }
        let q = Point3::from_array(c.point(u, side(c, u)).map_err(LoftError::from)?);
        match loft_section_point(s, k, q)? {
            Some((p, _)) => out.push(p),
            None => return Ok(None),
        }
    }
    Ok(Some(out))
}

/// The piece of `pieces` (or piece `only`) nearest `q`: its index, the fraction of its own
/// parameter and how far it is; the first of equal ones.
fn nearest_piece(pieces: &[Piece], q: Point2, only: Option<usize>) -> Option<(usize, f64, f64)> {
    let mut best: Option<(usize, f64, f64)> = None;
    for (i, piece) in pieces.iter().enumerate() {
        if only.is_some_and(|o| o != i) {
            continue;
        }
        let one = core::slice::from_ref(piece);
        let (before, _) = stations(one);
        let Some((_, share)) = on_piece(one, &before, nearest(one, &before, q, 0.0)) else {
            continue;
        };
        let gap = piece.point(share).distance(q);
        if best.is_none_or(|b| gap < b.2) {
            best = Some((i, piece.fraction_at(share), gap));
        }
    }
    best
}

/// The segment and its own parameter at `fraction` of a curve of `n` segments of equal share:
/// segment `⌊fraction n⌋`, the rest of `fraction n` its parameter (the last segment takes 1).
pub(super) fn share(n: usize, fraction: f64) -> (usize, f64) {
    #[allow(clippy::cast_precision_loss)] // a count of segments
    let nf = n as f64;
    // (max and min, not clamp: they never panic)
    let at = (fraction * nf).max(0.0).min(nf);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // in [0, n]
    let piece = (at.floor() as usize).min(n.saturating_sub(1));
    #[allow(clippy::cast_precision_loss)] // below n
    let t = (at - piece as f64).clamp(0.0, 1.0);
    (piece, t)
}

/// The side a curve is read from at `u`: above, but below at its last knot.
pub(super) fn side(c: &NurbsCurve<3>, u: f64) -> Approach {
    match c.knot_vector().knots().last() {
        Some(&last) if u >= last => Approach::Below,
        _ => Approach::Above,
    }
}

/// The parameter of the point of `c` nearest `p` and how far it is: the nearest of nine points
/// on each knot span, refined by golden sections on each side of it by itself, to the next point
/// there, which may be on a span of a very different width (the pin's search is one over both
/// sides; a fixed amount of work). `None` for a curve with no span or no finite point.
pub(super) fn nearest_on_curve(c: &NurbsCurve<3>, p: Point3) -> Option<(f64, f64)> {
    nearest_within(c, [f64::NEG_INFINITY, f64::INFINITY], p)
}

/// How much nearer to a direction (the cosine between them) another place of a curve must go to be
/// the pass that is meant.
pub(super) const CLEARLY: f64 = 1e-6;

/// How much farther from `p` than the nearest place another may be and be as near.
pub(super) fn tie(p: Point3) -> f64 {
    NEAR * p.to_vec().length().max(1.0)
}

/// The unit direction of `point_at` at `t`, by the points a little either side, held to `[from,
/// to]`; `None` where they are one point.
pub(super) fn heading_at(
    [from, to]: [f64; 2],
    t: f64,
    point_at: impl Fn(f64) -> Option<Point3>,
) -> Option<Vec3> {
    let h = (to - from) * 1e-6;
    let way = point_at((t + h).min(to))? - point_at((t - h).max(from))?;
    way.normalized().map(Vec3::from)
}

/// The place `found` (parameter and gap) of `p` on a curve whose points are `point_at` over `on`,
/// or the other place where the curve passes `p` as near, going more nearly along `along`:
/// a curve that crosses itself is at one point twice, and only its direction there tells which
/// pass is meant, either way round (the pin's `same_pass`, solidcore #38429). `found` where no
/// other place goes clearly nearer that way.
///
/// As near is within [`NEAR`] of `p`'s size, the rounding of the points: the pin takes any place
/// within the bar a partner is accepted at, 1e-5 of that size, and far out a worse place
/// then takes an exact one's (0.14 off at 32768, review 1289J).
///
/// The passes are the least gaps of `32 spans` even samples, each narrowed by golden section, as
/// the pin's: two passes nearer each other than a sample are read as one.
// perf: another `32 spans` points of each curve paired, and 80 narrowings for each least gap.
pub(super) fn same_pass(
    found: (f64, f64),
    on: [f64; 2],
    spans: usize,
    p: Point3,
    along: Option<Vec3>,
    point_at: impl Fn(f64) -> Option<Point3>,
) -> (f64, f64) {
    let Some(along) = along else { return found };
    let [from, to] = on;
    let gap = |t: f64| point_at(t).map_or(f64::INFINITY, |q| q.distance(p));
    let share = |t: f64| heading_at(on, t, &point_at).map_or(0.0, |d| d.dot(along).abs());
    let count = 32 * u32::try_from(spans.max(1)).unwrap_or(u32::MAX / 64);
    let step = (to - from) / f64::from(count);
    let at = |i: u32| (from + step * f64::from(i)).min(to);
    let gaps: Vec<f64> = (0..=count).map(|i| gap(at(i))).collect();
    let mut best = (found, share(found.0));
    for (i, k) in (0..=count).zip(0_usize..) {
        let Some(&d) = gaps.get(k) else { break };
        let before = k.checked_sub(1).and_then(|k| gaps.get(k));
        if before.is_some_and(|&b| b < d) || gaps.get(k + 1).is_some_and(|&a| a < d) {
            continue;
        }
        let (mut lo, mut hi) = (at(i.saturating_sub(1)), at(i + 1));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if gap(x) < gap(y) {
                hi = y;
            } else {
                lo = x;
            }
        }
        let t = 0.5 * (lo + hi);
        let (d, s) = (gap(t), share(t));
        if d <= found.1 + tie(p) && s > best.1 + CLEARLY {
            best = ((t, d), s);
        }
    }
    best.0
}

/// [`nearest_on_curve`] over the knot spans of `c` inside `within`.
pub(super) fn nearest_within(c: &NurbsCurve<3>, within: [f64; 2], p: Point3) -> Option<(f64, f64)> {
    let gap = |t: f64| {
        c.point(t, side(c, t))
            .map_or(f64::INFINITY, |q| Point3::from_array(q).distance(p))
    };
    let [from, to] = within;
    let mut breaks: Vec<f64> = c.knot_vector().knots().to_vec();
    breaks.retain(|&t| t >= from && t <= to);
    breaks.dedup();
    let mut samples = vec![*breaks.first()?];
    for pair in breaks.windows(2) {
        let &[a, b] = pair else { continue };
        if b > a {
            let step = (b - a) / f64::from(SPAN_SAMPLES);
            samples.extend((1..SPAN_SAMPLES).map(|i| a + step * f64::from(i)));
            samples.push(b);
        }
    }
    let mut best: Option<(usize, f64)> = None;
    for (i, &t) in samples.iter().enumerate() {
        let d = gap(t);
        if best.is_none_or(|b| d < b.1) {
            best = Some((i, d));
        }
    }
    let (i, least) = best?;
    let &t = samples.get(i)?;
    let mut near = (t, least);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    // perf: PF8052: two searches where the pin runs one over both sides, 8 to 10% of a planar
    // pairing.
    // Each side by itself: beside a very short span the two differ in width by more than the
    // refining narrows, and the point may be on either, or the sample itself.
    let before = i.checked_sub(1).and_then(|i| samples.get(i));
    for &beyond in [before, samples.get(i + 1)].into_iter().flatten() {
        let (mut lo, mut hi) = (t.min(beyond), t.max(beyond));
        for _ in 0..GOLDEN_STEPS {
            let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if gap(x) < gap(y) {
                hi = y;
            } else {
                lo = x;
            }
        }
        let mid = 0.5 * (lo + hi);
        let d = gap(mid);
        if d < near.1 {
            near = (mid, d);
        }
    }
    near.1.is_finite().then_some(near)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;

    /// Solidcore's `the_nearest_point_beside_a_very_short_span_is_found_on_the_wide_one`
    /// (#36133). A line of 20 along x whose knots leave a very short span at its middle, as a
    /// tangent joint can: the point at 10.4 is on the wide span after it, though the sample
    /// nearest it is the short span's end. It is found there, at its share of that span.
    #[test]
    fn the_nearest_point_beside_a_very_short_span_is_found_on_the_wide_one() {
        let c = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.500_001, 1.0, 1.0]).unwrap(),
            [0.0, 10.0, 10.000_01, 20.0].map(|x| [x, 0.0, 0.0]).to_vec(),
            None,
        )
        .unwrap();
        for (x, t) in [
            (10.4, 0.500_001 + 0.499_999 * (0.399_99 / 9.999_99)),
            (9.6, 0.48),
        ] {
            let (at, gap) = nearest_on_curve(&c, Point3::new(x, 0.0, 0.0)).unwrap();
            assert!(
                gap < 1e-9 && (at - t).abs() < 1e-9,
                "{at} for {t}, {gap} off"
            );
        }
    }

    /// A line of 20 along x whose first half is a span of 2^-62: a sample at its end is nearest
    /// both points beside that end, 9.9 on the short span at 0.99 of it and 10.1 on the long one
    /// at 0.01 of it, and 10 is the end itself. Each is found at its own span's scale.
    #[test]
    fn the_nearest_point_is_found_on_the_short_side_of_a_sample_and_on_it() {
        let e = 1.0 / f64::from(1u32 << 31) / f64::from(1u32 << 31);
        let c = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, e, 1.0, 1.0]).unwrap(),
            [0.0, 10.0, 20.0].map(|x| [x, 0.0, 0.0]).to_vec(),
            None,
        )
        .unwrap();
        for (x, t, off) in [
            (9.9, 0.99 * e, 1e-9 * e),
            (10.1, 0.01, 1e-9),
            (10.0, e, 0.0),
        ] {
            let (at, gap) = nearest_on_curve(&c, Point3::new(x, 0.0, 0.0)).unwrap();
            assert!(
                gap <= 1e-9 && (at - t).abs() <= off,
                "{x}: {at} for {t}, {gap} off"
            );
        }
    }
}
