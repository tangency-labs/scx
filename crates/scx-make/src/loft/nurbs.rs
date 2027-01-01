// Written for solidcorex. Apache-2.0.
//! The matched sections as curves of one form: piece `j` of every section on `u` in
//! `[j, j + 1]`, so that the skin's wall `j` is its restriction there.
//!
//! Sections of lines only are of degree 1, a control point at each vertex. Otherwise every
//! section is a rational quadratic with a double knot at each vertex: a line is the quadratic
//! of its ends and middle (unit weights), an arc is cut into equal arcs of at most a quarter
//! turn, each the conic of its ends and the meeting point of their tangents, of weight the
//! cosine of half its turn (The NURBS Book §7.5); an ellipse arc likewise, as the affine image
//! of a circular arc, and a hyperbola arc is one conic span of weight `cosh` of half its
//! hyperbolic turn. When a piece of any section is a Bézier every section is of the highest
//! Bézier's degree, a knot of that multiplicity at each span's end: a Bézier of that degree is
//! itself, and lines, conic spans and lower Béziers are raised (task PF19-a3; degrees past 3,
//! swap seg2). Each piece starts where the one before ends, the last ending at the first's
//! start, bit for bit.

use core::f64::consts::FRAC_PI_2;

use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};

use super::error::LoftError;
use super::free::Free;
use super::runs::{RunSection, moved, section_runs, whole};
use super::section::{Piece, Placed};

/// The sections as compatible curves: of degree 1 when every piece is a line, else the
/// rational quadratics, or of the highest Bézier's degree when a piece is one. Given an `apex`, the last section is then collapsed onto it (task
/// `CO32b`, the pin's `loft_to_point_through`): the last curve with every control point on the
/// apex, its knots and weights kept, so a skin's row there is the point and each wall's
/// rulings run straight to it where the skin is of degree 1 across.
pub(super) fn curves(
    placed: &[Placed],
    apex: Option<Point3>,
) -> Result<CompatibleCurves<3>, LoftError> {
    let mut out = plain(placed)?;
    out.extend(tip(out.last(), apex)?);
    Ok(CompatibleCurves::from_curves(&out)?)
}

/// The sections as the skin takes them, and how many walls there are: [`curves`], or with
/// `joins` [`runs`].
pub(super) fn walled(
    placed: &[Placed],
    joins: Option<&[bool]>,
    apex: Option<Point3>,
    gap: f64,
) -> Result<(CompatibleCurves<3>, usize), LoftError> {
    let (out, count) = written(placed, joins, apex, gap)?;
    Ok((CompatibleCurves::from_curves(&out)?, count))
}

/// The sections as [`walled`] writes them before they are made compatible: each on its own
/// knots (a drafted end's rider is built on them, [`draft`](super::draft)). And how many
/// walls there are.
pub(super) fn written(
    placed: &[Placed],
    joins: Option<&[bool]>,
    apex: Option<Point3>,
    gap: f64,
) -> Result<(Vec<NurbsCurve<3>>, usize), LoftError> {
    if let Some(joins) = joins {
        return runs(placed, joins, apex, gap);
    }
    let mut out = plain(placed)?;
    out.extend(tip(out.last(), apex)?);
    Ok((out, placed.first().map_or(0, |p| p.pieces.len())))
}

/// The closed sections as [`curves`] writes them, with their pieces in the runs `joins` gives: run
/// `j` of every section on `[j, j + 1]` ([`section_runs`]), each on its own knots. And how many
/// runs there are. Pieces meet within `gap`.
fn runs(
    placed: &[Placed],
    joins: &[bool],
    apex: Option<Point3>,
    gap: f64,
) -> Result<(Vec<NurbsCurve<3>>, usize), LoftError> {
    let sections = placed
        .iter()
        .map(|p| {
            Ok(RunSection {
                pieces: each(p, Ends::Meet)?,
                joins: joins.to_vec(),
            })
        })
        .collect::<Result<Vec<_>, LoftError>>()?;
    let runs = section_runs(&sections, true, gap)?;
    let count = runs.first().map_or(0, Vec::len);
    let mut out = runs
        .into_iter()
        .map(|r| whole(r.into_iter().map(|r| r.curve), true, gap))
        .collect::<Result<Vec<_>, _>>()?;
    out.extend(tip(out.last(), apex)?);
    Ok((out, count))
}

fn plain(placed: &[Placed]) -> Result<Vec<NurbsCurve<3>>, LoftError> {
    let lines = placed
        .iter()
        .all(|p| p.pieces.iter().all(|q| matches!(q, Piece::Line { .. })));
    let degree = placed
        .iter()
        .flat_map(|p| p.pieces.iter().map(piece_degree))
        .fold(2, usize::max);
    placed
        .iter()
        .map(|p| {
            if lines {
                linear(p, Ends::Meet)
            } else {
                rational(p, degree, Ends::Meet)
            }
        })
        .collect()
}

/// The section `last` collapsed onto the `apex`, if there is one.
fn tip(
    last: Option<&NurbsCurve<3>>,
    apex: Option<Point3>,
) -> Result<Option<NurbsCurve<3>>, LoftError> {
    apex.zip(last)
        .map(|(a, last)| moved(last, |_| Some(a)))
        .transpose()
}

/// The open section `p` as one curve, piece `j` over `[j, j + 1]`, written as [`curves`]
/// writes a closed one.
pub(super) fn open(p: &Placed) -> Result<NurbsCurve<3>, LoftError> {
    if p.pieces.iter().all(|q| matches!(q, Piece::Line { .. })) {
        linear(p, Ends::Apart)
    } else {
        rational(
            p,
            p.pieces.iter().map(piece_degree).fold(2, usize::max),
            Ends::Apart,
        )
    }
}

/// The degree of a piece's exact form: a line 1, a circular or conic arc 2, a Bézier its own.
fn piece_degree(q: &Piece) -> usize {
    match *q {
        Piece::Line { .. } => 1,
        Piece::Arc { .. } => 2,
        Piece::Free { ref f, .. } => f.degree(),
    }
}

/// The pieces of the section `p`, whose last one ends at `ends`, each as a curve over `[0, 1]`: a
/// line of degree 1, an arc the rational quadratic and a cubic itself. Each ends where the next
/// one starts.
pub(super) fn each(p: &Placed, ends: Ends) -> Result<Vec<NurbsCurve<3>>, LoftError> {
    let next = p.pieces.iter().skip(1).map(Piece::start);
    p.pieces
        .iter()
        .zip(next.chain(ends.last(p)))
        .map(|(q, end)| {
            let mut q = *q;
            match &mut q {
                Piece::Line { b, .. } | Piece::Arc { b, .. } | Piece::Free { b, .. } => *b = end,
            }
            open(&Placed {
                pieces: vec![q],
                ..*p
            })
        })
        .collect()
}

/// Where a section's last piece ends.
#[derive(Clone, Copy)]
pub(super) enum Ends {
    /// At the first one's start: a closed section.
    Meet,
    /// At its own end: an open one.
    Apart,
}

impl Ends {
    /// Where the pieces end, the last one's end shared with the first's start when they meet.
    fn last(self, p: &Placed) -> Option<Point2> {
        match self {
            Self::Meet => p.pieces.first().map(Piece::start),
            Self::Apart => p.pieces.last().map(Piece::end),
        }
    }
}

fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The section of lines as a degree 1 curve.
fn linear(p: &Placed, ends: Ends) -> Result<NurbsCurve<3>, LoftError> {
    let n = p.pieces.len();
    let mut knots = Vec::with_capacity(n + 3);
    knots.push(0.0);
    knots.extend((0..=n).map(|j| j as f64));
    knots.push(n as f64);
    let mut points: Vec<[f64; 3]> = p.pieces.iter().map(|q| xyz(p.world(q.start()))).collect();
    points.extend(ends.last(p).map(|q| xyz(p.world(q))));
    Ok(NurbsCurve::new(KnotVector::new(1, knots)?, points, None)?)
}

/// The section as a rational curve of `degree` 2 or more (the highest Bézier's degree when a
/// piece of any section is one): each piece's Bézier spans, a knot of multiplicity `degree` at
/// each span's end. At degree 3 a line is its cubic of its ends and thirds, and a conic span
/// `P0, P1, P2` of middle weight `w` is raised to `P0, (P0 + 2w P1) / (1 + 2w),
/// (2w P1 + P2) / (1 + 2w), P2` of weights `1, (1 + 2w) / 3, (1 + 2w) / 3, 1` (The NURBS
/// Book §5.5); past 3, every span of a lower degree is raised by `Spans::raised`.
fn rational(p: &Placed, degree: usize, ends: Ends) -> Result<NurbsCurve<3>, LoftError> {
    let mut b = Spans {
        degree,
        knots: vec![0.0; degree + 1],
        points: Vec::new(),
        weights: Vec::new(),
    };
    for (j, piece) in p.pieces.iter().enumerate() {
        let next = p
            .pieces
            .get(j + 1)
            .map(Piece::start)
            .or_else(|| ends.last(p))
            .unwrap_or_else(|| piece.end());
        let j = j as f64;
        match *piece {
            Piece::Line { a, b: end } => {
                let d = end - a;
                match b.degree {
                    2 => b.polynomial(p, &[a, a + d * 0.5], j + 1.0),
                    3 => b.polynomial(p, &[a, a + d / 3.0, a + d * (2.0 / 3.0)], j + 1.0),
                    _ => b.raised(p, &[(a, 1.0), (end, 1.0)], j + 1.0)?,
                }
            }
            Piece::Arc {
                c,
                r,
                from,
                sweep,
                a,
                ..
            } => {
                // Equal arcs of at most a quarter turn, the count from the turn's size.
                let m = quarters(sweep);
                let step = sweep / m;
                let half = step / 2.0;
                let w = fmath::cos(half);
                let count = m as usize;
                for k in 0..count {
                    let t0 = from + step * k as f64;
                    let start = if k == 0 { a } else { at(c, r, t0) };
                    // The span's end is needed only to raise it to degree 3.
                    let end = if b.degree == 2 || k + 1 == count {
                        next
                    } else {
                        at(c, r, t0 + step)
                    };
                    let (s, co) = fmath::sin_cos(t0 + half);
                    let apex = Point2::new(c.x + r / w * co, c.y + r / w * s);
                    b.conic(p, [start, apex, end], w, span_end(j, k, m))?;
                }
            }
            Piece::Free {
                f:
                    Free::Ellipse {
                        c,
                        u,
                        v,
                        from,
                        sweep,
                    },
                a,
                ..
            } => {
                // As an arc: the ellipse is the circle's affine image, weights and all.
                let m = quarters(sweep);
                let step = sweep / m;
                let half = step / 2.0;
                let w = fmath::cos(half);
                let count = m as usize;
                for k in 0..count {
                    let t0 = from + step * k as f64;
                    let start = if k == 0 {
                        a
                    } else {
                        Free::ellipse_at(c, u, v, t0)
                    };
                    let end = if b.degree == 2 || k + 1 == count {
                        next
                    } else {
                        Free::ellipse_at(c, u, v, t0 + step)
                    };
                    let (s, co) = fmath::sin_cos(t0 + half);
                    let apex = c + (u * co + v * s) / w;
                    b.conic(p, [start, apex, end], w, span_end(j, k, m))?;
                }
            }
            Piece::Free {
                f: Free::Rational { apex, w, .. },
                a,
                ..
            } => {
                // One conic span: the held conic's own rational quadratic (the pin's).
                b.conic(p, [a, apex, next], w, j + 1.0)?;
            }
            Piece::Free {
                f: Free::Bezier(k),
                a,
                ..
            } => {
                // The span of the Bézier's controls, its first put at `a`; raised to the
                // section's degree when that is higher.
                let mut q = k.points().iter().map(|&q| (q, 1.0)).collect::<Vec<_>>();
                if let Some(first) = q.first_mut() {
                    first.0 = a;
                }
                if q.len() == b.degree + 1 {
                    let inner = q.len().saturating_sub(1);
                    let head: Vec<Point2> = q.iter().take(inner).map(|&(q, _)| q).collect();
                    b.polynomial(p, &head, j + 1.0);
                } else {
                    b.raised(p, &q, j + 1.0)?;
                }
            }
        }
    }
    // The end knot of multiplicity `degree` is the clamp's: one more.
    let Spans {
        mut knots,
        mut points,
        mut weights,
        ..
    } = b;
    knots.push(p.pieces.len() as f64);
    if let Some(last) = ends.last(p) {
        points.push(xyz(p.world(last)));
        weights.push(1.0);
    }
    Ok(NurbsCurve::new(
        KnotVector::new(degree, knots)?,
        points,
        Some(weights),
    )?)
}

/// A section's spans as they are laid down: each span's control points but its last (the
/// next span's first), their weights, and its end knot `degree` times.
struct Spans {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

impl Spans {
    /// A polynomial span ending at knot `u`: its control points but the last, unit weights.
    fn polynomial(&mut self, p: &Placed, q: &[Point2], u: f64) {
        self.points.extend(q.iter().map(|&q| xyz(p.world(q))));
        self.weights.extend(q.iter().map(|_| 1.0));
        self.knots.extend(q.iter().map(|_| u));
    }

    /// The rational span of the control points and weights `q`, ending at knot `u`, raised to
    /// the section's degree (`scx_nurbs::bezier::elevate` on its homogeneous points): its
    /// control points but the last.
    fn raised(&mut self, p: &Placed, q: &[(Point2, f64)], u: f64) -> Result<(), LoftError> {
        let homogeneous: Vec<[f64; 3]> = q.iter().map(|&(c, w)| [c.x * w, c.y * w, w]).collect();
        let times = (self.degree + 1).saturating_sub(q.len());
        let up = scx_nurbs::bezier::elevate(&homogeneous, times)?;
        let inner = up.len().saturating_sub(1);
        for &[x, y, w] in up.iter().take(inner) {
            self.points.push(xyz(p.world(Point2::new(x / w, y / w))));
            self.weights.push(w);
            self.knots.push(u);
        }
        Ok(())
    }

    /// The conic span `[start, apex, end]` of middle weight `w` ending at knot `u`, raised to
    /// the section's degree when that is higher.
    fn conic(
        &mut self,
        p: &Placed,
        [start, apex, end]: [Point2; 3],
        w: f64,
        u: f64,
    ) -> Result<(), LoftError> {
        if self.degree > 3 {
            return self.raised(p, &[(start, 1.0), (apex, w), (end, 1.0)], u);
        }
        if self.degree == 3 {
            let k = 1.0 + 2.0 * w;
            let lean =
                |q: Point2| Point2::new((q.x + 2.0 * w * apex.x) / k, (q.y + 2.0 * w * apex.y) / k);
            self.points
                .extend([start, lean(start), lean(end)].map(|q| xyz(p.world(q))));
            self.weights.extend([1.0, k / 3.0, k / 3.0]);
            self.knots.extend([u; 3]);
        } else {
            self.points.extend([start, apex].map(|q| xyz(p.world(q))));
            self.weights.extend([1.0, w]);
            self.knots.extend([u; 2]);
        }
        Ok(())
    }
}

/// How many equal conic spans of at most a quarter turn an arc of `sweep` is cut into.
pub(super) fn quarters(sweep: f64) -> f64 {
    (sweep.abs() / FRAC_PI_2 - 1e-9).ceil().max(1.0)
}

/// The knot ending span `k` of `m` of piece `j`.
fn span_end(j: f64, k: usize, m: f64) -> f64 {
    if k + 1 == m as usize {
        j + 1.0
    } else {
        j + (k + 1) as f64 / m
    }
}

fn at(c: Point2, r: f64, t: f64) -> Point2 {
    let (s, co) = fmath::sin_cos(t);
    Point2::new(c.x + r * co, c.y + r * s)
}
