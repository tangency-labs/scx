// Written for solidcorex. Apache-2.0.
//! A curve's image on the screen, exactly: a parallel view is an affine map, so a line's
//! image is a line and a conic arc's image is the conic arc of the projected control points
//! with the same weights (research 74 §37).
//!
//! Each piece carries the map from its image's Bézier parameter `s` in `[0, 1]` back to the
//! curve's own parameter `t`, so a crossing found on the screen splits the curve where it
//! is:
//!
//! - a line: `t = t0 + s (t1 - t0)`;
//! - a circle or ellipse arc of half-sweep `h` about `m` (at most a quarter turn, so the
//!   control triangle is well shaped): the rational quadratic of weight `cos h`, for which
//!   `tan((t - m) / 2) = tan(h / 2) (2 s - 1)`;
//! - a circle or ellipse whose plane holds the direction of sight (seen edge-on, within
//!   [`crate::PARALLEL`]): its image is a segment the curve runs along and back, so it is cut
//!   at its two turning points and each part is a [`Curve2::Line`], `s` the distance along
//!   it: with the image `c + R cos(t - φ) L`, `s = (cos(t - φ) - cos(t0 - φ)) /
//!   (cos(t1 - φ) - cos(t0 - φ))`;
//! - a parabola arc (research 74 §47): its own quadratic Bézier, weight 1, the apex where
//!   the end tangents meet, `t = t0 + s (t1 - t0)`;
//! - a hyperbola arc of half-span `h` about `m` (at most 1, so the weight stays near 1):
//!   the rational quadratic of weight `cosh h` and apex `o + (a cosh m x + b sinh m y) /
//!   cosh h`, for which `tanh((t - m) / 2) = tanh(h / 2) (2 s - 1)`.
//!
//! A parabola or hyperbola seen edge-on (its plane holding the direction of sight) and a
//! NURBS curve have no image here yet ([`NoImage::Pending`]).

use core::f64::consts::{FRAC_PI_2, PI};

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Curve2;

use crate::contour::TorusContour;
use crate::tolerance::PARALLEL;
use crate::view::View;

/// A curve hidden lines draw: a kernel curve, or a torus's contour, which has a closed-form
/// point at each meridian angle but is no kernel curve (its image is the spine ellipse's
/// image offset by the minor radius, not rational).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Drawn {
    /// A kernel curve (an edge, or a silhouette that is a line, circle or traced spline).
    Curve(Curve),
    /// A branch of a torus's contour, by its meridian angle.
    Torus(TorusContour),
}

impl Drawn {
    /// The point at parameter `t`.
    pub(crate) fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Curve(c) => c.point(t),
            Self::Torus(c) => c.point(t),
        }
    }
}

/// A body's view: its local view (the world view's axes in the body's coordinates) and the
/// screen and depth of its frame's origin, measured from the scene's centre.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Lens {
    pub(crate) frame: Frame,
    pub(crate) local: View,
    offset: [f64; 3],
}

impl Lens {
    /// The lens of a body placed by `frame`, with screen coordinates measured from
    /// `origin`; `None` when the view cannot be carried into the frame.
    pub(crate) fn new(view: &View, frame: Frame, origin: Point3) -> Option<Self> {
        let local = view.in_frame(&frame)?;
        let o = frame.origin() - origin;
        Some(Self {
            frame,
            local,
            offset: [o.dot(*view.x()), o.dot(*view.y()), o.dot(*view.d())],
        })
    }

    /// The screen point and depth of the body point `p`.
    pub(crate) fn image(&self, p: Point3) -> (Point2, f64) {
        let r = p.to_vec();
        (
            Point2::new(
                self.offset[0] + r.dot(*self.local.x()),
                self.offset[1] + r.dot(*self.local.y()),
            ),
            self.offset[2] + r.dot(*self.local.d()),
        )
    }

    /// The world point of the body point `p`.
    pub(crate) fn world(&self, p: Point3) -> Point3 {
        crate::view::place_point(&self.frame, p)
    }

    /// The body point of the world point `p`.
    pub(crate) fn body(&self, p: Point3) -> Point3 {
        let r = p - self.frame.origin();
        Point3::new(
            r.dot(*self.frame.x()),
            r.dot(*self.frame.y()),
            r.dot(*self.frame.z()),
        )
    }

    /// The body direction of the world direction `v`.
    pub(crate) fn body_vec(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            v.dot(*self.frame.x()),
            v.dot(*self.frame.y()),
            v.dot(*self.frame.z()),
        )
    }
}

/// How an image piece's parameter maps back to the curve's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Map {
    /// `t = t0 + s (t1 - t0)`.
    Linear { t0: f64, t1: f64 },
    /// `t = m + 2 atan(k (2 s - 1))`, `k = tan(h / 2)`.
    Arc { m: f64, k: f64 },
    /// `t = m + 2 atanh(k (2 s - 1))`, `k = tanh(h / 2)`.
    Hyperbolic { m: f64, k: f64 },
    /// `t = base + dir acos(g0 + s (g1 - g0))`.
    EdgeOn {
        base: f64,
        dir: f64,
        g0: f64,
        g1: f64,
    },
}

impl Map {
    /// The curve's parameter at the image's `s`.
    pub(crate) fn t(&self, s: f64) -> f64 {
        let s = s.clamp(0.0, 1.0);
        match *self {
            Self::Linear { t0, t1 } => t0 + s * (t1 - t0),
            Self::Arc { m, k } => m + 2.0 * fmath::atan(k * (2.0 * s - 1.0)),
            Self::Hyperbolic { m, k } => {
                // `|k (2 s - 1)| <= tanh(1/2)`: `atanh` is well inside its domain.
                m + 2.0 * fmath::atanh(k * (2.0 * s - 1.0))
            }
            Self::EdgeOn { base, dir, g0, g1 } => {
                base + dir * fmath::acos((g0 + s * (g1 - g0)).clamp(-1.0, 1.0))
            }
        }
    }

    /// The image's `s` at the curve's parameter `t` (the inverse of [`Map::t`]), within
    /// `[0, 1]`; `None` for a map with no length (no such piece is made).
    pub(crate) fn s(&self, t: f64) -> Option<f64> {
        let (num, den) = match *self {
            Self::Linear { t0, t1 } => (t - t0, t1 - t0),
            // `k (2 s - 1) = tan((t - m) / 2)`
            Self::Arc { m, k } => (fmath::tan(0.5 * (t - m)) + k, 2.0 * k),
            // `k (2 s - 1) = tanh((t - m) / 2)`
            Self::Hyperbolic { m, k } => (fmath::tanh(0.5 * (t - m)) + k, 2.0 * k),
            // `g0 + s (g1 - g0) = cos(t - base)`, whichever way the branch runs
            Self::EdgeOn { base, g0, g1, .. } => (fmath::cos(t - base) - g0, g1 - g0),
        };
        (den != 0.0).then(|| (num / den).clamp(0.0, 1.0))
    }
}

/// One piece of a curve's image.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Piece {
    /// The image.
    pub(crate) image: Curve2,
    /// Back to the curve's parameter.
    pub(crate) map: Map,
    /// The curve's parameters the piece covers.
    pub(crate) t: [f64; 2],
    /// The image's box `[x_min, y_min, x_max, y_max]`, from its control points (a rational
    /// Bézier of positive weights lies in their hull).
    pub(crate) bounds: [f64; 4],
    /// The depths of the control points, least and greatest.
    pub(crate) depth: [f64; 2],
    /// How far the curve may lie from `image` on the screen: 0 for an exact image, a chord's
    /// bound for a spline's ([`chorded`]).
    pub(crate) sag: f64,
}

/// Why a curve has no exact image here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NoImage {
    /// A NURBS curve, or a parabola or hyperbola seen edge-on: waits on step 5's planar
    /// widening.
    Pending,
    /// The curve runs along the direction of sight: its image is a point.
    Point,
}

/// The image pieces of `curve` over `[t0, t1]` under `lens`.
pub(crate) fn pieces(curve: &Curve, t0: f64, t1: f64, lens: &Lens) -> Result<Vec<Piece>, NoImage> {
    match curve {
        Curve::Line(l) => line(l.point(t0), l.point(t1), t0, t1, lens),
        Curve::Circle(c) => {
            let r = c.radius().mm();
            Ok(conic(
                c.frame(),
                r,
                r * c.sense().sign(),
                curve,
                t0,
                t1,
                lens,
            ))
        }
        Curve::Ellipse(e) => Ok(conic(
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
            curve,
            t0,
            t1,
            lens,
        )),
        Curve::Parabola(c) => {
            if c.frame().z().dot(*lens.local.d()).abs() <= PARALLEL {
                return Err(NoImage::Pending);
            }
            Ok(vec![parabola(curve, t0, t1, lens)])
        }
        Curve::Hyperbola(c) => {
            if c.frame().z().dot(*lens.local.d()).abs() <= PARALLEL {
                return Err(NoImage::Pending);
            }
            Ok(hyperbola(
                c.frame(),
                c.semi_x().mm(),
                c.semi_y().mm() * c.sense().sign(),
                curve,
                t0,
                t1,
                lens,
            ))
        }
        _ => Err(NoImage::Pending),
    }
}

/// The piece of a parabola over `[t0, t1]`: a quadratic polynomial, so its own Bézier.
fn parabola(curve: &Curve, t0: f64, t1: f64, lens: &Lens) -> Piece {
    let start = curve.jet::<1>(t0, scx_nurbs::Approach::Above);
    let end = curve.point(t1);
    let apex = start.point + start.d[0] * (0.5 * (t1 - t0));
    let (ps, ds) = lens.image(start.point);
    let (pe, de) = lens.image(end);
    let (pa, dapex) = lens.image(apex);
    Piece {
        image: Curve2::Conic {
            start: flush(ps),
            apex: flush(pa),
            end: flush(pe),
            weight: 1.0,
        },
        map: Map::Linear { t0, t1 },
        t: [t0, t1],
        bounds: hull([ps, pa, pe]),
        depth: [ds.min(de).min(dapex), ds.max(de).max(dapex)],
        sag: 0.0,
    }
}

/// The pieces of the hyperbola branch `o + a cosh t x + b sinh t y` over `[t0, t1]`, each
/// of half-span at most 1.
fn hyperbola(
    frame: &Frame,
    a: f64,
    b: f64,
    curve: &Curve,
    t0: f64,
    t1: f64,
    lens: &Lens,
) -> Vec<Piece> {
    let (x, y) = (*frame.x(), *frame.y());
    let o = frame.origin();
    let n = (0.5 * (t1 - t0)).ceil().max(1.0);
    // `n` is a whole number below 710 (a branch overflows past `|t| ~ 710`).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = n as usize;
    let step = (t1 - t0) / n;
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let lo = if i == 0 { t0 } else { t0 + (i as f64) * step };
        let hi = if i + 1 == count {
            t1
        } else {
            t0 + ((i + 1) as f64) * step
        };
        let (h, m) = (0.5 * (hi - lo), 0.5 * (lo + hi));
        let w = fmath::cosh(h);
        let (sm, cm) = fmath::sinh_cosh(m);
        let apex = o + (x * (a * cm) + y * (b * sm)) * (1.0 / w);
        let (ps, ds) = lens.image(curve.point(lo));
        let (pe, de) = lens.image(curve.point(hi));
        let (pa, dapex) = lens.image(apex);
        out.push(Piece {
            image: Curve2::Conic {
                start: flush(ps),
                apex: flush(pa),
                end: flush(pe),
                weight: w,
            },
            map: Map::Hyperbolic {
                m,
                k: fmath::tanh(0.5 * h),
            },
            t: [lo, hi],
            bounds: hull([ps, pa, pe]),
            depth: [ds.min(de).min(dapex), ds.max(de).max(dapex)],
            sag: 0.0,
        });
    }
    out
}

fn line(a: Point3, b: Point3, t0: f64, t1: f64, lens: &Lens) -> Result<Vec<Piece>, NoImage> {
    let (pa, da) = lens.image(a);
    let (pb, db) = lens.image(b);
    // Seen end on, within rounding of its length: a point, not a line.
    if (pb - pa).length() <= PARALLEL * (b - a).length() {
        return Err(NoImage::Point);
    }
    Ok(vec![Piece {
        image: Curve2::Line {
            start: flush(pa),
            end: flush(pb),
        },
        map: Map::Linear { t0, t1 },
        t: [t0, t1],
        bounds: hull([pa, pb]),
        depth: [da.min(db), da.max(db)],
        sag: 0.0,
    }])
}

/// The pieces of the conic `o + a cos t x + b sin t y` (the frame's axes) over `[t0, t1]`.
fn conic(
    frame: &Frame,
    a: f64,
    b: f64,
    curve: &Curve,
    t0: f64,
    t1: f64,
    lens: &Lens,
) -> Vec<Piece> {
    let (x, y) = (*frame.x(), *frame.y());
    let o = frame.origin();
    let d = *lens.local.d();
    // Seen edge on: the plane holds the direction of sight.
    if frame.z().dot(d).abs() <= PARALLEL {
        return edge_on(frame, a, b, curve, t0, t1, lens);
    }
    let n = ((t1 - t0) / FRAC_PI_2).ceil().max(1.0);
    // `n` is a small whole number: at most four pieces a turn over a finite range.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = n as usize;
    let step = (t1 - t0) / n;
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let lo = if i == 0 { t0 } else { t0 + (i as f64) * step };
        let hi = if i + 1 == count {
            t1
        } else {
            t0 + ((i + 1) as f64) * step
        };
        let (h, m) = (0.5 * (hi - lo), 0.5 * (lo + hi));
        let w = fmath::cos(h);
        let apex = o + (x * (a * fmath::cos(m)) + y * (b * fmath::sin(m))) * (1.0 / w);
        let (ps, ds) = lens.image(curve.point(lo));
        let (pe, de) = lens.image(curve.point(hi));
        let (pa, dapex) = lens.image(apex);
        out.push(Piece {
            image: Curve2::Conic {
                start: flush(ps),
                apex: flush(pa),
                end: flush(pe),
                weight: w,
            },
            map: Map::Arc {
                m,
                k: fmath::tan(0.5 * h),
            },
            t: [lo, hi],
            bounds: hull([ps, pa, pe]),
            depth: [ds.min(de).min(dapex), ds.max(de).max(dapex)],
            sag: 0.0,
        });
    }
    out
}

/// The pieces of a conic seen edge-on: lines between its turning points.
fn edge_on(
    frame: &Frame,
    a: f64,
    b: f64,
    curve: &Curve,
    t0: f64,
    t1: f64,
    lens: &Lens,
) -> Vec<Piece> {
    let (lx, ly) = (lens.local.x(), lens.local.y());
    // The image's direction: the larger of the axes' images.
    let ax = (*frame.x()) * a;
    let ay = (*frame.y()) * b;
    let img = |v: Vec3| [v.dot(*lx), v.dot(*ly)];
    let (ix, iy) = (img(ax), img(ay));
    let len = |p: [f64; 2]| fmath::hypot(p[0], p[1]);
    let dir = if len(ix) >= len(iy) { ix } else { iy };
    let dl = len(dir);
    // `f(t) = A cos t + B sin t` along the image direction, `R cos(t - φ)`.
    let ca = (ix[0] * dir[0] + ix[1] * dir[1]) / dl;
    let cb = (iy[0] * dir[0] + iy[1] * dir[1]) / dl;
    let phi = fmath::atan2(cb, ca);
    // The turning points `φ + jπ` inside the range.
    let mut cuts = vec![t0];
    let first = ((t0 - phi) / PI).floor() + 1.0;
    let mut j = first;
    while phi + j * PI < t1 {
        let c = phi + j * PI;
        if c > t0 {
            cuts.push(c);
        }
        j += 1.0;
    }
    cuts.push(t1);
    let mut out = Vec::with_capacity(cuts.len() - 1);
    for w in cuts.windows(2) {
        let &[lo, hi] = w else {
            continue;
        };
        if hi <= lo {
            continue;
        }
        let pl = curve.point(lo);
        let ph = curve.point(hi);
        let (ps, ds) = lens.image(pl);
        let (pe, de) = lens.image(ph);
        if (pe - ps).length() <= PARALLEL * (ph - pl).length() {
            continue;
        }
        // Which half turn of `t - φ` the piece is in, and the branch of `acos` there.
        let half = ((0.5 * (lo + hi) - phi) / PI).floor();
        let (base, sign) = if half.rem_euclid(2.0) == 0.0 {
            (phi + half * PI, 1.0)
        } else {
            (phi + (half + 1.0) * PI, -1.0)
        };
        let g = |t: f64| fmath::cos(t - phi);
        out.push(Piece {
            image: Curve2::Line {
                start: flush(ps),
                end: flush(pe),
            },
            map: Map::EdgeOn {
                base,
                dir: sign,
                g0: g(lo),
                g1: g(hi),
            },
            t: [lo, hi],
            bounds: hull([ps, pe]),
            depth: [ds.min(de), ds.max(de)],
            sag: 0.0,
        });
    }
    out
}

/// A point of a chorded curve: its parameter, its image and its depth.
type Sample = (f64, Point2, f64);

/// The chords a spline's image starts from on each of its knot spans (the pin's
/// `screen_samples`: 32 a span).
const CHORDS_PER_SPAN: usize = 32;
/// The halvings a spline's chords get at most (the pin's 12 passes).
const HALVINGS: usize = 12;
/// The most points a spline's image takes; past it no chord is halved (the pin's `1 << 16`).
const MOST_POINTS: usize = 1 << 16;

/// The image pieces of `curve` over `[t0, t1]` under `lens` as [`pieces`] gives them, a NURBS
/// curve's as chords between its exact points (the pin's `screen_samples`, solidcore-kernel
/// `hlr.rs`): cut at its knots, 32 chords a span, each halved (at most 12 times, at most
/// 65 536 points) until the curve's part lies within `target` of it on the screen. A chord's
/// [`Piece::sag`] is that distance's bound: the larger of the part's middle and of its
/// Bézier control points (a rational Bézier of positive weights lies in their hull, so the
/// bound holds everywhere on the part); a span whose weights are not all positive is bounded
/// by its middle alone, as the pin does, and so is a curve of another kind with no exact
/// image (a parabola or hyperbola whose plane is seen edge on), and so is a torus's contour
/// (the pin's `Rev::silhouette` polylines, [`scx_num::cert::Owed::TorusChords`]). Chords
/// whose image is a point (the curve runs along the sight there) are left out.
pub(crate) fn chorded(
    curve: &Drawn,
    t0: f64,
    t1: f64,
    lens: &Lens,
    target: f64,
) -> Result<Vec<Piece>, NoImage> {
    // A NURBS curve's Bézier spans bound its chords; any other kind with no exact image (a
    // parabola or hyperbola whose plane is seen edge on) is chorded by its middles alone, as
    // the pin chords a curve with no control points.
    let spans = match curve {
        Drawn::Curve(Curve::Nurbs(n)) => Some(Spans::of(n)),
        Drawn::Curve(c) => match pieces(c, t0, t1, lens) {
            Err(NoImage::Pending) => None,
            got => return got,
        },
        Drawn::Torus(_) => None,
    };
    let mut ts: Vec<f64> = spans.as_ref().map_or_else(Vec::new, |s| {
        s.breaks
            .iter()
            .copied()
            .filter(|&k| k > t0 && k < t1)
            .collect()
    });
    ts.push(t0);
    ts.push(t1);
    ts.sort_by(f64::total_cmp);
    let mut params = Vec::with_capacity(ts.len() * CHORDS_PER_SPAN);
    for w in ts.windows(2) {
        let &[a, b] = w else { continue };
        for i in 0..CHORDS_PER_SPAN {
            params.push(a + (b - a) * (i as f64) / (CHORDS_PER_SPAN as f64));
        }
    }
    params.push(t1);
    let at = |t: f64| lens.image(curve.point(t));
    let mut samples: Vec<Sample> = params
        .into_iter()
        .map(|t| {
            let (p, d) = at(t);
            (t, p, d)
        })
        .collect();
    // (sag, depth range, middle sample) of the chord between two samples
    let bound = |a: &Sample, b: &Sample| -> (f64, [f64; 2], Sample) {
        let m = 0.5 * (a.0 + b.0);
        let (q, dq) = at(m);
        let mut sag = point_segment(q, a.1, b.1);
        let mut depth = [a.2.min(b.2).min(dq), a.2.max(b.2).max(dq)];
        if let Some(h) = spans.as_ref().and_then(|s| s.hull([a.0, b.0])) {
            for x in h {
                let (p, d) = lens.image(x);
                sag = sag.max(point_segment(p, a.1, b.1));
                depth = [depth[0].min(d), depth[1].max(d)];
            }
        }
        (sag, depth, (m, q, dq))
    };
    // A chord's ends never move, so its bound is found once, when it is made, and its middle
    // is the sample a halving adds.
    let mut bounds: Vec<(f64, [f64; 2], Sample)> = samples
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(bound(a, b)),
            _ => None,
        })
        .collect();
    for _ in 0..HALVINGS {
        let mut next = Vec::with_capacity(2 * samples.len());
        let mut next_bounds = Vec::with_capacity(2 * bounds.len());
        let mut split = false;
        for (w, bd) in samples.windows(2).zip(&bounds) {
            let [a, b] = w else { continue };
            next.push(*a);
            if bd.0 > target && next.len() < MOST_POINTS {
                let m = bd.2;
                next.push(m);
                next_bounds.push(bound(a, &m));
                next_bounds.push(bound(&m, b));
                split = true;
            } else {
                next_bounds.push(*bd);
            }
        }
        if let Some(last) = samples.last() {
            next.push(*last);
        }
        samples = next;
        bounds = next_bounds;
        if !split {
            break;
        }
    }
    let mut out = Vec::with_capacity(samples.len());
    for (w, &(sag, depth, _)) in samples.windows(2).zip(&bounds) {
        let [a, b] = w else { continue };
        // a chord whose image is a point: the curve runs along the sight there, or leaves the
        // point and comes back within the chord's sag; its neighbours meet whatever crosses it
        if flush(a.1) == flush(b.1)
            || ((b.1 - a.1).length() <= PARALLEL * curve.point(a.0).distance(curve.point(b.0))
                && sag == 0.0)
        {
            continue;
        }
        let mut bounds = hull([a.1, b.1]);
        bounds = [
            bounds[0] - sag,
            bounds[1] - sag,
            bounds[2] + sag,
            bounds[3] + sag,
        ];
        out.push(Piece {
            image: Curve2::Line {
                start: flush(a.1),
                end: flush(b.1),
            },
            map: Map::Linear { t0: a.0, t1: b.0 },
            t: [a.0, b.0],
            bounds,
            depth,
            sag,
        });
    }
    Ok(out)
}

/// `n` chords of a chorded piece's curve between its ends (the pin's `sub`, in the crossing
/// search): where two chords within their sags of each other miss, finer chords of the exact
/// curves are crossed instead. An exact piece is its own.
pub(crate) fn finer(curve: &Drawn, piece: &Piece, lens: &Lens, n: usize) -> Vec<Piece> {
    if piece.sag == 0.0 || n < 2 {
        return vec![piece.clone()];
    }
    let [t0, t1] = piece.t;
    let pts: Vec<(f64, Point2)> = (0..=n)
        .map(|i| {
            let t = t0 + (t1 - t0) * (i as f64) / (n as f64);
            (t, lens.image(curve.point(t)).0)
        })
        .collect();
    pts.windows(2)
        .filter_map(|w| {
            let [a, b] = w else { return None };
            if flush(a.1) == flush(b.1) {
                return None;
            }
            Some(Piece {
                image: Curve2::Line {
                    start: flush(a.1),
                    end: flush(b.1),
                },
                map: Map::Linear { t0: a.0, t1: b.0 },
                t: [a.0, b.0],
                bounds: hull([a.1, b.1]),
                depth: piece.depth,
                sag: piece.sag,
            })
        })
        .collect()
}

/// A NURBS curve's knot breaks and Bézier spans (homogeneous control points), for the hull of
/// a part of it (the pin's `C3::Spline` pieces and `C3::hull`).
struct Spans {
    breaks: Vec<f64>,
    /// Each span's parameters and homogeneous control points `[x w, y w, z w, w]`; empty when
    /// the curve could not be split.
    spans: Vec<([f64; 2], Vec<[f64; 4]>)>,
}

impl Spans {
    fn of(n: &scx_nurbs::NurbsCurve<3>) -> Self {
        let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
        let spans = scx_nurbs::bezier::bezier_spans(n)
            .filter(|s| s.len() + 1 == breaks.len())
            .map_or_else(Vec::new, |s| {
                s.into_iter()
                    .zip(breaks.windows(2))
                    .filter_map(|(ctrl, w)| {
                        let &[a, b] = w else { return None };
                        Some((
                            [a, b],
                            ctrl.into_iter()
                                .map(|(p, w)| [p[0], p[1], p[2], w])
                                .collect(),
                        ))
                    })
                    .collect()
            });
        Self { breaks, spans }
    }

    /// Points whose hull holds the curve over `r`: the control points of its Bézier spans cut
    /// to `r` (de Casteljau); `None` when no span holds any of `r` or a weight is not positive.
    fn hull(&self, r: [f64; 2]) -> Option<Vec<Point3>> {
        let first = self.spans.partition_point(|(s, _)| s[1] <= r[0]);
        let mut out = Vec::new();
        for (span, ctrl) in self.spans.get(first..)? {
            if span[0] >= r[1] {
                break;
            }
            let (a, b) = (r[0].max(span[0]), r[1].min(span[1]));
            let len = span[1] - span[0];
            if !(b > a && len > 0.0) {
                continue;
            }
            let (fa, fb) = (
                ((a - span[0]) / len).clamp(0.0, 1.0),
                ((b - span[0]) / len).clamp(0.0, 1.0),
            );
            if fb <= fa {
                continue;
            }
            let (left, _) = scx_nurbs::bezier::split(ctrl, fb).ok()?;
            let (_, part) = scx_nurbs::bezier::split(&left, fa / fb).ok()?;
            for q in part {
                if q[3] <= 0.0 || !q[3].is_finite() {
                    return None;
                }
                out.push(Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]));
            }
        }
        (!out.is_empty()).then_some(out)
    }
}

/// The distance from `p` to the segment from `a` to `b`.
pub(crate) fn point_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    p.distance(scx_num::line::nearest_on_segment_2d(p, a, b).0)
}

/// The distance between the segments `a0 a1` and `b0 b1` (0 when they cross).
pub(crate) fn segment_gap(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> f64 {
    let side = |p: Point2, q: Point2, r: Point2| {
        let (u, v) = (q - p, r - p);
        u.x * v.y - u.y * v.x
    };
    let (d1, d2) = (side(a0, a1, b0), side(a0, a1, b1));
    let (d3, d4) = (side(b0, b1, a0), side(b0, b1, a1));
    if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
        return 0.0;
    }
    point_segment(a0, b0, b1)
        .min(point_segment(a1, b0, b1))
        .min(point_segment(b0, a0, a1))
        .min(point_segment(b1, a0, a1))
}

/// A coordinate below `1e-100` in size is rounding noise around 0, which `scx_planar`'s
/// exact predicates refuse: it is written as 0 (a move of under `1e-100` mm).
pub(crate) fn flush(p: Point2) -> Point2 {
    let f = |v: f64| if v.abs() < 1e-100 { 0.0 } else { v };
    Point2::new(f(p.x), f(p.y))
}

/// The box `[x0, y0, x1, y1]` of `points`; of none it is inside out, and meets no
/// finite box.
pub(crate) fn hull(points: impl IntoIterator<Item = Point2>) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in points {
        b[0] = b[0].min(p.x);
        b[1] = b[1].min(p.y);
        b[2] = b[2].max(p.x);
        b[3] = b[3].max(p.y);
    }
    b
}

/// Whether two boxes meet, each grown by `pad`.
pub(crate) fn meet(a: &[f64; 4], b: &[f64; 4], pad: f64) -> bool {
    a[0] <= b[2] + pad && b[0] <= a[2] + pad && a[1] <= b[3] + pad && b[1] <= a[3] + pad
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use core::f64::consts::TAU;
    use scx_curve::Circle;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn bezier(c: &Curve2, s: f64) -> Point2 {
        match *c {
            Curve2::Line { start, end } => start + (end - start) * s,
            Curve2::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let (b0, b1, b2) = ((1.0 - s) * (1.0 - s), 2.0 * s * (1.0 - s) * weight, s * s);
                let w = b0 + b1 + b2;
                Point2::new(
                    (b0 * start.x + b1 * apex.x + b2 * end.x) / w,
                    (b0 * start.y + b1 * apex.y + b2 * end.y) / w,
                )
            }
            _ => unreachable!(),
        }
    }

    fn check(view: View, curve: &Curve, t0: f64, t1: f64) {
        let lens = Lens::new(&view, Frame::WORLD, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let ps = pieces(curve, t0, t1, &lens).unwrap();
        assert!(!ps.is_empty());
        for p in &ps {
            for i in 0..=16 {
                let s = f64::from(i) / 16.0;
                let t = p.map.t(s);
                assert!(t >= p.t[0] - 1e-12 && t <= p.t[1] + 1e-12);
                let want = lens.image(curve.point(t)).0;
                let got = bezier(&p.image, s);
                assert!((want - got).length() < 1e-12, "{want:?} {got:?} at s {s}");
            }
        }
    }

    #[test]
    fn an_arc_image_maps_back_to_its_angle() {
        let f = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.2, -0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(2.5), Sense::Reversed).unwrap());
        let view = View::new(Vec3::new(1.0, -2.0, 0.5), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        check(view, &c, 0.0, TAU);
        check(view, &c, 1.0, 2.2);
    }

    #[test]
    fn open_conic_images_map_back_to_their_parameters() {
        let f = Frame::new(
            Point3::new(-1.0, 0.5, 2.0),
            Vec3::new(0.3, 0.1, 1.0),
            Vec3::new(1.0, -0.2, 0.0),
        )
        .unwrap();
        let view = View::new(Vec3::new(0.4, -1.0, -2.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let p = Curve::Parabola(
            scx_curve::Parabola::new(f, Length::from_mm(0.7), Sense::Reversed).unwrap(),
        );
        check(view, &p, -3.0, 2.0);
        check(view, &p, 0.25, 0.5);
        let h = Curve::Hyperbola(
            scx_curve::Hyperbola::new(
                f,
                Length::from_mm(1.5),
                Length::from_mm(0.6),
                Sense::Forward,
            )
            .unwrap(),
        );
        check(view, &h, -2.5, 3.0);
        check(view, &h, 0.1, 0.2);
        // Seen edge-on, they wait.
        let flat = View::new(*f.x(), *f.z()).unwrap();
        let lens = Lens::new(&flat, Frame::WORLD, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert_eq!(pieces(&p, 0.0, 1.0, &lens), Err(NoImage::Pending));
        // and are drawn as chords by their middles (the pin's `screen_samples`)
        for (c, t0, t1) in [(&p, -3.0, 2.0), (&h, -2.5, 3.0)] {
            let ps = chorded(&Drawn::Curve(c.clone()), t0, t1, &lens, 1e-6).unwrap();
            assert!(!ps.is_empty());
            for q in &ps {
                let Curve2::Line { start, end } = q.image else {
                    panic!("a chord")
                };
                for i in 0..=8 {
                    let t = q.t[0] + (q.t[1] - q.t[0]) * f64::from(i) / 8.0;
                    let at = lens.image(c.point(t)).0;
                    assert!(point_segment(at, start, end) <= q.sag + 1e-9, "{t}");
                }
            }
        }
    }

    #[test]
    fn an_edge_on_circle_maps_back_along_its_segment() {
        let f = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.3, 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap());
        let view = View::new(Vec3::new(1.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        check(view, &c, 0.0, TAU);
        check(view, &c, -1.0, 4.0);
    }

    /// The pin's `spline_points_and_hulls_come_from_their_own_knot_spans` (repeated inner
    /// knots, a knot span of its own at an end) and `chords_of_a_racing_circle_stay_within_
    /// their_stated_deviation`, on scx's chords: every chord starts and ends on the curve's
    /// image, each piece's curve lies within its sag of its chord, and the chords run end to
    /// end over the whole part, cut at the knots.
    #[test]
    fn spline_chords_hold_the_curve_within_their_sags() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let knots = vec![0., 0., 0., 0., 0.2, 0.2, 0.5, 0.5, 0.5, 0.8, 1., 1., 1., 1.];
        let points: Vec<[f64; 3]> = (0..10)
            .map(|i| [f64::from(i), f64::from((i * 7) % 5), f64::from(i % 3)])
            .collect();
        let curve = Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::<3>::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap(),
        ));
        let view = View::new(Vec3::new(0.3, -1.0, 0.5), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let lens = Lens::new(&view, Frame::WORLD, Point3::new(0.0, 0.0, 0.0)).unwrap();
        for (t0, t1) in [(0.0, 1.0), (0.3, 0.31), (0.5, 1.0), (0.1, 0.6)] {
            let target = 1e-6;
            let ps = chorded(&Drawn::Curve(curve.clone()), t0, t1, &lens, target).unwrap();
            assert!(!ps.is_empty());
            assert!((ps[0].t[0] - t0).abs() < 1e-12 && (ps[ps.len() - 1].t[1] - t1).abs() < 1e-12);
            for w in ps.windows(2) {
                assert!(
                    (w[0].t[1] - w[1].t[0]).abs() < 1e-12,
                    "{:?} {:?}",
                    w[0].t,
                    w[1].t
                );
            }
            for k in [0.2, 0.5, 0.8] {
                if (t0..=t1).contains(&k) {
                    assert!(
                        ps.iter().any(|p| (p.t[0] - k).abs() < 1e-12),
                        "no cut at {k}"
                    );
                }
            }
            for p in &ps {
                let Curve2::Line { start, end } = p.image else {
                    panic!("a chord")
                };
                assert!(p.sag <= target, "{p:?}");
                for (t, at) in [(p.t[0], start), (p.t[1], end)] {
                    assert!((lens.image(curve.point(t)).0 - at).length() < 1e-12);
                }
                for i in 0..=16 {
                    let t = p.t[0] + (p.t[1] - p.t[0]) * f64::from(i) / 16.0;
                    let q = lens.image(curve.point(t)).0;
                    assert!(point_segment(q, start, end) <= p.sag + 1e-12, "{t}: {p:?}");
                }
            }
        }
    }

    #[test]
    fn a_box_of_points_holds_them_and_one_of_none_meets_no_finite_box() {
        let points = [[1.0, 5.0], [-2.0, 3.0], [0.5, 7.0]].map(Point2::from_array);
        assert_eq!(hull(points), [-2.0, 3.0, 1.0, 7.0]);
        let none = hull([]);
        assert!(!meet(&none, &[-1e300, -1e300, 1e300, 1e300], 1.0));
    }
}
