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
use scx_num::vector3d::Point3;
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
    let frame = &section.frame;
    let (x, y) = (*frame.x(), *frame.y());
    let pieces = pieces_in(index, frame, &section.segments, x, y)?;
    let d = point - frame.origin();
    let height = d.dot(*frame.z());
    Ok(
        nearest_piece(&pieces, Point2::new(d.dot(x), d.dot(y)), None).map(
            |(segment, fraction, gap)| {
                (
                    SectionPoint { segment, fraction },
                    (gap * gap + height * height).sqrt(),
                )
            },
        ),
    )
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
/// far it is: on every segment, or on segment `hint` alone where it is one of them. `None` for
/// no segments.
///
/// # Errors
///
/// [`LoftRefusal::NotFinite`] for a point that is not finite; [`LoftRefusal::Degenerate`] for a
/// segment of no length.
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
    Ok(nearest_piece(&pieces, point, hint).map(|(i, t, gap)| {
        #[allow(clippy::cast_precision_loss)] // an index among them
        let at = (i as f64 + t) / n;
        (at, gap)
    }))
}

/// The points the skin of the loft through `sections` pairs with `point` on section `section`:
/// one on every section as given, in loft order (`point` itself on its own). Closed sections
/// are matched as [`loft`](super::loft) (and [`loft_rails`](super::loft_rails) along `rails`)
/// matches them with `how`'s connectors, open ones as [`loft_open`](super::loft_open) does.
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
            apex: None,
            connectors: &how.connectors,
            corners: &[],
            rails: &rails,
            way: Way::Step,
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
        open_curves(sections, &how.connectors, cx)?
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
fn share(n: usize, fraction: f64) -> (usize, f64) {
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
/// on each knot span, refined by golden sections beside it (the pin's search, a fixed amount of
/// work). `None` for a curve with no span or no finite point.
pub(super) fn nearest_on_curve(c: &NurbsCurve<3>, p: Point3) -> Option<(f64, f64)> {
    let gap = |t: f64| {
        c.point(t, side(c, t))
            .map_or(f64::INFINITY, |q| Point3::from_array(q).distance(p))
    };
    let mut breaks: Vec<f64> = c.knot_vector().knots().to_vec();
    breaks.dedup();
    let mut best: Option<(f64, f64, f64)> = None;
    for pair in breaks.windows(2) {
        let &[a, b] = pair else { continue };
        if b.is_nan() || a.is_nan() || b <= a {
            continue;
        }
        let step = (b - a) / f64::from(SPAN_SAMPLES);
        for i in 0..=SPAN_SAMPLES {
            let t = a + step * f64::from(i);
            let d = gap(t);
            if best.is_none_or(|x| d < x.1) {
                best = Some((t, d, step));
            }
        }
    }
    let (t, _, step) = best?;
    let (first, last) = (*breaks.first()?, *breaks.last()?);
    let (mut lo, mut hi) = ((t - step).max(first), (t + step).min(last));
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..GOLDEN_STEPS {
        let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if gap(x) < gap(y) {
            hi = y;
        } else {
            lo = x;
        }
    }
    let t = 0.5 * (lo + hi);
    let d = gap(t);
    d.is_finite().then_some((t, d))
}
