// Written for solidcorex. Apache-2.0.
//! A planar NURBS curve as the profile segments it is, span by span, exactly.
//!
//! The pin's profile sweeps (`ops::sweep::extrude` and the rest) take a profile piece as a
//! NURBS curve. The curves SolidCraft hands them are runs of its sketch pieces (`Seg2`: line,
//! arc, cubic, conic, Bézier up to [`MAX_BEZIER_DEGREE`]) joined into one B-spline by the
//! pin's `ops::sweep::join_profile_pieces`: every inner knot at full multiplicity, so cutting
//! the curve at its knots gives back exactly the pieces it was joined from. scx carries no
//! general NURBS segment; [`nurbs_segments`] cuts the curve into its Bézier spans and reads
//! each as the segment kind that holds it, and the caller marks the spans as one run
//! (`scx_make::extrude_joined`), which joins them back into the one wall the pin makes.
//!
//! A curve whose inner knots are not at full multiplicity is cut by knot insertion
//! ([`scx_nurbs::bezier::bezier_spans`]): the same curve, its spans' control points rounded
//! once each.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_nurbs::NurbsCurve;

use crate::Segment;
use scx_profile::MAX_BEZIER_DEGREE;

/// Why a NURBS curve is not read as segments.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NurbsSegmentsError {
    /// The curve is not clamped (its ends are not its first and last control points), or its
    /// degree is 0.
    NotClamped,
    /// A polynomial degree past [`MAX_BEZIER_DEGREE`], which no segment kind holds (the pin's
    /// `Seg2::Bezier` stops there too).
    Degree {
        /// The curve's degree.
        degree: usize,
    },
    /// A rational curve of degree past 2: no segment kind holds a rational span other than a
    /// conic (the pin's sketch reading refuses it too, `prism::read::free_form`).
    Rational {
        /// The curve's degree.
        degree: usize,
    },
    /// A span that is no segment: a rational quadratic whose weight is too near 1 for its
    /// ellipse to be certified, or a control point not finite.
    Span {
        /// The span's index, from the curve's start.
        index: usize,
    },
}

impl NurbsSegmentsError {
    /// Always [`ErrorKind::Refused`]: the curve given is no run of segments.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotClamped => "nurbs_segments_not_clamped",
            Self::Degree { .. } => "nurbs_segments_degree",
            Self::Rational { .. } => "nurbs_segments_rational",
            Self::Span { .. } => "nurbs_segments_span",
        }
    }
}

impl fmt::Display for NurbsSegmentsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotClamped => f.write_str("a profile NURBS curve is not clamped"),
            Self::Degree { degree } => write!(
                f,
                "a profile NURBS curve's degree is at most {MAX_BEZIER_DEGREE}, {degree} given"
            ),
            Self::Rational { degree } => write!(
                f,
                "a rational profile NURBS curve is a line or a conic (degree 1 or 2), degree \
                 {degree} given"
            ),
            Self::Span { index } => {
                write!(f, "span {index} of a profile NURBS curve is no segment")
            }
        }
    }
}

impl std::error::Error for NurbsSegmentsError {}

/// The planar NURBS curve `curve` as its Bézier spans, in order from its start, each the
/// segment kind that holds it exactly:
///
/// - degree 1: a [`Segment::Line`] (a rational one too: its weights only reparametrise it);
/// - polynomial degree 2 or 3: the [`Segment::Cubic`] it is (a quadratic raised exactly,
///   or its line, as [`Segment::conic`] has it, where its middle control is on its chord);
/// - polynomial degree 4 to [`MAX_BEZIER_DEGREE`]: the [`Segment::Bezier`] it is;
/// - rational degree 2: the conic arc it is ([`Segment::conic`] of the span's middle weight
///   over its end weights' geometric mean, the pin's `Seg2::Conic`).
///
/// Each span starts exactly where the one before ends (the cut curve shares the point), so the
/// segments make one chain from the curve's start to its end. A polynomial span whose tangent
/// turns a half turn or more is halved, up to four times, until each part turns less (a
/// [`Region`](crate::Region) refuses a general segment that does not, `Degenerate::Turns`);
/// otherwise a curve of one span is one segment. Weights that are all equal make a polynomial
/// curve.
///
/// # Errors
///
/// [`NurbsSegmentsError`]: not clamped, a degree past [`MAX_BEZIER_DEGREE`], rational past
/// degree 2, or a span no segment holds.
pub fn nurbs_segments(curve: &NurbsCurve<2>) -> Result<Vec<Segment>, NurbsSegmentsError> {
    let degree = curve.degree();
    let rational = curve
        .weights()
        .is_some_and(|w| w.iter().any(|&x| Some(&x) != w.first()));
    if rational && degree > 2 {
        return Err(NurbsSegmentsError::Rational { degree });
    }
    if degree > MAX_BEZIER_DEGREE {
        return Err(NurbsSegmentsError::Degree { degree });
    }
    let spans = scx_nurbs::bezier::bezier_spans(curve).ok_or(NurbsSegmentsError::NotClamped)?;
    let mut out = Vec::with_capacity(spans.len());
    for (index, span) in spans.iter().enumerate() {
        let pts: Vec<Point2> = span
            .iter()
            .map(|&(h, w)| Point2::new(h[0] / w, h[1] / w))
            .collect();
        let seg = span_segment(span, &pts, rational).ok_or(NurbsSegmentsError::Span { index })?;
        // A polynomial span whose tangent turns a half turn or more (a U-turn drawn as one
        // cubic, which the pin takes as one curve) is halved until each part turns less, as
        // a Region takes a general segment; its parts are spans of the same curve.
        crate::profiles::halves(seg, crate::profiles::HALVINGS, &mut out);
    }
    Ok(out)
}

/// One Bézier span (homogeneous control points `span`, Euclidean `pts`) as its segment.
fn span_segment(span: &[([f64; 2], f64)], pts: &[Point2], rational: bool) -> Option<Segment> {
    if !pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
        return None;
    }
    match (pts, rational) {
        (&[a, b], _) => Some(Segment::line(a, b)),
        (&[a, apex, b], true) => {
            let [(_, w0), (_, w1), (_, w2)] = *span else {
                return None;
            };
            // The end weights' product at a small common factor of the three keeps too few digits,
            // or none, and at a large one overflows: their roots' does not.
            let product = w0 * w2;
            let mean = if product.is_normal() {
                product.sqrt()
            } else {
                w0.sqrt() * w2.sqrt()
            };
            Segment::conic(a, apex, b, w1 / mean)
        }
        (&[a, apex, b], false) => Segment::conic(a, apex, b, 1.0),
        (&[a, c1, c2, b], false) => Some(Segment::cubic(a, c1, c2, b)),
        (_, false) => Segment::bezier(pts),
        (_, true) => None,
    }
}
