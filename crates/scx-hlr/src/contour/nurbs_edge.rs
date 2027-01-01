// Written for solidcorex. Apache-2.0.
//! Where a torus face's NURBS boundary edge crosses the torus's contour.
//!
//! The torus of frame `(o; e1, e2, a)`, radii `R` and `r`, is the zero set of
//! `F(x) = (|x|² + R² − r²)² − 4R² (x1² + x2²)` in its frame, and its normal is along
//! `∇F(x) = 4 (|x|² + R² − r²) x − 8R² (x1, x2, 0)`. The contour is where `∇F · d = 0`. On an
//! edge `x(t) = P(t) / w(t)` (a rational Bézier span, its points in the torus's frame), with
//! `w > 0`,
//!
//! ```text
//! N(t) = w³ ∇F(P / w) · d = 4 (|P|² + (R² − r²) w²) (P · d) − 8R² w² (P1 d1 + P2 d2)
//! ```
//!
//! is a polynomial of three times the edge's degree with the sign of `∇F · d`. It is built
//! in Bernstein form with its rounding bounded ([`Bounded`]), as is its derivative `N'`.
//! Each span is halved until a piece is strictly signed past its bound (no crossing), or
//! `N'` is strictly signed on it (`N` is monotone there, so it has at most one root) and
//! its points lie within the edge's `near` of one another. A piece that gets that small
//! with `N'` not signed (the contour touching the edge, or a double crossing) is not
//! decided. Adjacent monotone pieces, across knots too, form runs; a run whose pieces do
//! not all turn the same way is not decided. A run then holds exactly one root when `N`
//! has strict opposite signs at its two ends, and none when the signs agree. Its crossing
//! is its middle, which needs the run to be no longer than `near`: every crossing found is
//! a proved root of `N` with a sign change, within `near`. A run ending at the edge's end
//! with `N` within its rounding there lies within `near` of the edge's vertex, where the
//! edge is split already, and is passed over. Any other run with an end within rounding,
//! a longer run with a root, and a piece whose `N` is within its rounding everywhere (the
//! edge running along the contour) are not decided.
//!
//! One kind of those is decided: a touch. Seen across its axis or along it, a torus's contour
//! is circles, and an edge may touch one: two bent pipes joined in the plane where their
//! bends begin have a seam that starts at such a point. `N` has a double root there, or a
//! triple one at a corner, where two of the circles cross, and the edge's own accuracy may
//! split it into several or none, so no sign can be asked for. Where such a piece is proved to
//! lie within `near` of one of the circles ([`Form::touches`]) none needs to be: wherever that
//! circle leaves the face there, it leaves it within `near` of the edge. Another of the
//! circles can cross the piece only by a corner. So a run that holds such pieces gives as
//! crossings its two ends, the middles of the pieces by a corner and those of its monotone
//! pieces, but for what lies at the edge's own end, a vertex. More of them than there are
//! crossings do no harm: an extra split of the contour changes nothing.
//!
//! The pieces are kept in their span's own parameter, `0` to `1`, and what is told is a
//! parameter of the edge. On a span whose knots lie few roundings apart, neighbouring
//! parameters lie far from each other on the curve. So each parameter told is evaluated as the
//! caller will, and its distance from the point the search meant is part of the `near` it
//! must keep ([`miss`]), at the edge's ends too. Where it does not keep it, the edge is not
//! decided.
//!
//! The edge lies on the torus within its own accuracy, so the field is read a little off
//! the torus: the crossings move by as much, as the planes' crossings of the closed-form
//! edges do.

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::bezier::bezier_spans;
use scx_surface::Torus;

use crate::error::HlrError;
use crate::silhouette::{Rim, Undecided};
use crate::view::View;

/// The deepest halving of a span: past it the piece is not decided.
const MAX_DEPTH: u32 = 52;

/// The parameters on `rim`, a NURBS edge of a face on `torus`, near which the torus's
/// contour under `view` crosses it (module docs): every crossing within `rim.near` of one.
/// Charges one unit of the budget per piece.
///
/// # Errors
///
/// [`HlrError::Exhausted`] and [`HlrError::Stopped`]. An edge that is not NURBS, or one
/// whose crossings are not decided, is `Ok(Err(_))`.
pub(crate) fn crossings(
    rim: &Rim<'_>,
    torus: &Torus,
    view: &View,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<f64>, Undecided>, HlrError> {
    let undecided = Ok(Err(Undecided::NurbsEdge { edge: rim.edge }));
    let Curve::Nurbs(c) = rim.curve else {
        return Ok(Err(Undecided::TorusEdge { edge: rim.edge }));
    };
    let Some(spans) = bezier_spans(c) else {
        return undecided;
    };
    let knots: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
    if knots.len() != spans.len() + 1 {
        return undecided;
    }
    let f = torus.frame();
    let (major, minor) = (torus.major().mm(), torus.minor().mm());
    let d = *view.d();
    let sight = [d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z())];
    let o = f.origin();
    let axes = [*f.x(), *f.y(), *f.z()];
    let (lo, hi) = (rim.interval.min(), rim.interval.max());
    let mut leaves: Vec<Leaf> = Vec::new();
    for (n, (span, (&k0, &k1))) in spans
        .iter()
        .zip(knots.iter().zip(knots.iter().skip(1)))
        .enumerate()
    {
        if k1 <= lo || k0 >= hi || k1 <= k0 {
            continue;
        }
        // The span's part on the edge, in its own parameter.
        let (s0, s1) = (
            ((lo.max(k0) - k0) / (k1 - k0)).clamp(0.0, 1.0),
            ((hi.min(k1) - k0) / (k1 - k0)).clamp(0.0, 1.0),
        );
        let Some(form) = Form::of(span, o, axes, sight, major, minor) else {
            return undecided;
        };
        let Some(found) = form.search(s0, s1, rim.near, budget, stop)? else {
            return undecided;
        };
        let at = |s: f64| {
            if s == s0 {
                lo.max(k0)
            } else if s == s1 {
                hi.min(k1)
            } else {
                k0 + (k1 - k0) * s
            }
        };
        leaves.extend(found.into_iter().map(|p| Leaf {
            a: at(p.s[0]),
            b: at(p.s[1]),
            first: k0 <= lo && p.s[0] == s0,
            last: k1 >= hi && p.s[1] == s1,
            span: n,
            piece: p,
        }));
    }
    let near = rim.near;
    // How far the edge's point at `t` lies from the one meant, at `s` of a leaf's span.
    let miss = |l: &Leaf, s: f64, t: f64| {
        spans
            .get(l.span)
            .map_or(f64::INFINITY, |span| miss(span, s, rim.curve.point(t)))
    };
    let mut out = Vec::new();
    let mut rest = leaves.as_slice();
    while !rest.is_empty() {
        // A run: leaves meeting end to end, across knots too.
        let n = 1 + rest
            .windows(2)
            .take_while(|w| matches!(w, [x, y] if x.meets(y)))
            .count();
        let (run, more) = rest.split_at(n.min(rest.len()));
        rest = more;
        match crossing(run, lo, hi, near, &miss) {
            Holds::One(t) => out.push(t),
            Holds::Touch(found) => out.extend(found.into_iter().filter(|&t| t != lo && t != hi)),
            Holds::Nothing => {}
            Holds::Undecided => return undecided,
        }
    }
    Ok(Ok(out))
}

/// How far `p` lies from the point of `span` at `s`, at most: the point by de Casteljau's
/// steps, whose sums are of positive weights, with the rounding of its three coordinates.
fn miss(span: &[([f64; 3], f64)], s: f64, p: Point3) -> f64 {
    let mut c: Vec<[f64; 4]> = span.iter().map(|&([x, y, z], w)| [x, y, z, w]).collect();
    let deg = c.len().saturating_sub(1);
    let sum = |v: &[f64; 4]| v[0].abs() + v[1].abs() + v[2].abs();
    let big = c.iter().map(sum).fold(0.0_f64, f64::max);
    for n in (1..=deg).rev() {
        for k in 0..n {
            let (Some(&x), Some(&y)) = (c.get(k), c.get(k + 1)) else {
                return f64::INFINITY;
            };
            if let Some(z) = c.get_mut(k) {
                *z = core::array::from_fn(|i| {
                    let (x, y) = (x.get(i).copied(), y.get(i).copied());
                    (1.0 - s) * x.unwrap_or(f64::NAN) + s * y.unwrap_or(f64::NAN)
                });
            }
        }
    }
    let Some(&[x, y, z, w]) = c.first() else {
        return f64::INFINITY;
    };
    let q = Point3::new(x / w, y / w, z / w);
    let off = q.distance(p) + gamma(8 * deg + 16) * (big / w + sum(&[p.x, p.y, p.z, 0.0]));
    // not a number: a weight that is not positive, or no finite point
    if off >= 0.0 { off } else { f64::INFINITY }
}

/// A piece of a span on which `N` is monotone and may vanish, or that touches the contour
/// (module docs), over `s` in the span's own parameter.
#[derive(Clone, Copy, Debug)]
struct Part {
    s: [f64; 2],
    /// Whether `N` rises there; `None` where that is not known and the piece touches the
    /// contour instead ([`Form::touches`]).
    turn: Option<bool>,
    /// `N`'s strict sign at each end, `None` within its rounding.
    left: Option<bool>,
    right: Option<bool>,
    /// A bound of the distance between any two of its points.
    size: f64,
    /// How far any of its points may lie from the contour: a touching piece's from the circle
    /// it lies along, a monotone one's from its root.
    off: f64,
    /// How far any of its points may lie from what crosses the edge in it, when something may:
    /// a corner of the contour, or a monotone piece's root.
    split: Option<f64>,
}

/// A [`Part`] on the edge, between the edge's parameters `a` and `b`, which may be one where
/// the span is short.
#[derive(Clone, Copy, Debug)]
struct Leaf {
    a: f64,
    b: f64,
    /// Whether it starts, or ends, where the edge does.
    first: bool,
    last: bool,
    span: usize,
    piece: Part,
}

impl Leaf {
    /// Whether `next` starts where this one ends, on its span or across the knot. Asked of
    /// the spans' own parameters: the edge's may round different ones to one.
    fn meets(&self, next: &Self) -> bool {
        if self.span == next.span {
            self.piece.s[1] == next.piece.s[0]
        } else {
            self.span + 1 == next.span && self.piece.s[1] == 1.0 && next.piece.s[0] == 0.0
        }
    }

    /// The span's parameter for the edge's `t` between `a` and `b`, evenly between the ends.
    fn local(&self, t: f64) -> f64 {
        let [s0, s1] = self.piece.s;
        let f = if self.b > self.a {
            ((t - self.a) / (self.b - self.a)).clamp(0.0, 1.0)
        } else {
            0.5
        };
        (s0 + (s1 - s0) * f).clamp(s0, s1)
    }
}

/// What a run of leaves holds (module docs).
enum Holds {
    /// The one root, within `near` of this parameter.
    One(f64),
    /// The edge touches the contour, and may cross it by these parameters only.
    Touch(Vec<f64>),
    /// No root, or one within `near` of the edge's end at `lo` or `hi`.
    Nothing,
    /// Not decided.
    Undecided,
}

/// What `run` holds (module docs), with how far the edge's point at a parameter lies from the
/// one at a leaf's own parameter ([`miss`]).
fn crossing(
    run: &[Leaf],
    lo: f64,
    hi: f64,
    near: f64,
    miss: &dyn Fn(&Leaf, f64, f64) -> f64,
) -> Holds {
    let (Some(first), Some(last)) = (run.first(), run.last()) else {
        return Holds::Undecided;
    };
    if run.iter().any(|l| l.piece.turn.is_none()) {
        // Each place to tell: a leaf, where on it, and how far that may be from what is meant.
        let ends = [
            (first, first.piece.s[0], first.a, first.piece.off),
            (last, last.piece.s[1], last.b, last.piece.off),
        ];
        let inner = run.iter().filter_map(|l| {
            let off = l.piece.split?;
            let [s0, s1] = l.piece.s;
            Some(if l.first {
                (l, s0, lo, off)
            } else if l.last {
                (l, s1, hi, off)
            } else {
                (l, 0.5 * (s0 + s1), 0.5 * (l.a + l.b), off)
            })
        });
        let mut found = Vec::new();
        for (l, s, t, off) in ends.into_iter().chain(inner) {
            if off + miss(l, s, t) > near {
                return Holds::Undecided;
            }
            found.push(t);
        }
        return Holds::Touch(found);
    }
    if run.iter().any(|l| l.piece.turn != first.piece.turn) {
        return Holds::Undecided;
    }
    // `N` is monotone over the run, so its strict signs at the leaves' ends change at most
    // once, and its one root (if any) lies where they do.
    let signs: Vec<(usize, bool)> = core::iter::once(first.piece.left)
        .chain(run.windows(2).map(|w| match w {
            [x, y] => x.piece.right.or(y.piece.left),
            _ => None,
        }))
        .chain(core::iter::once(last.piece.right))
        .enumerate()
        .filter_map(|(i, s)| s.map(|s| (i, s)))
        .collect();
    // The distance bound over leaves `i..j`.
    let size = |i: usize, j: usize| {
        run.get(i..j).map_or(f64::INFINITY, |r| {
            r.iter().map(|l| l.piece.size).sum::<f64>()
        })
    };
    let change = signs.windows(2).find_map(|w| match w {
        [(i, x), (j, y)] if x != y => Some((*i, *j)),
        _ => None,
    });
    if let Some((i, j)) = change {
        let held = run.get(i..j).unwrap_or_default();
        let (Some(x), Some(y)) = (held.first(), held.last()) else {
            return Holds::Undecided;
        };
        let t = 0.5 * (x.a + y.b);
        // the leaf that holds `t`: its point there is on the run, so within its size of the root
        let on = held.iter().find(|l| t <= l.b).unwrap_or(y);
        return if size(i, j) + miss(on, on.local(t), t) <= near {
            Holds::One(t)
        } else {
            Holds::Undecided
        };
    }
    // No change: a root, if any, lies past the strict signs, within rounding of an end.
    let (Some(&(i0, _)), Some(&(i1, _))) = (signs.first(), signs.last()) else {
        return Holds::Undecided;
    };
    let low = i0 == 0 || (first.first && size(0, i0) + miss(first, first.piece.s[0], lo) <= near);
    let high = i1 == run.len()
        || (last.last && size(i1, run.len()) + miss(last, last.piece.s[1], hi) <= near);
    if low && high {
        Holds::Nothing
    } else {
        Holds::Undecided
    }
}

/// One span's field `N` and its homogeneous points, in the torus's frame.
struct Form {
    n: Bounded,
    dn: Bounded,
    p: [Bernstein2; 3],
    w: Bernstein2,
    /// The torus's radii and the sight in its frame.
    major: f64,
    minor: f64,
    sight: [f64; 3],
    /// The rounding bound of the coordinates in `p`.
    err: f64,
}

impl Form {
    fn of(
        span: &[([f64; 3], f64)],
        o: Point3,
        axes: [scx_num::vector3d::Vec3; 3],
        sight: [f64; 3],
        major: f64,
        minor: f64,
    ) -> Option<Self> {
        let deg = span.len().checked_sub(1)?;
        let mut cs: [Vec<f64>; 3] = Default::default();
        let mut ws = Vec::with_capacity(span.len());
        // Each coordinate is `(Pw - w o) · e`: three products and five sums.
        let mut big = 0.0_f64;
        for (pw, w) in span {
            if w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
            let rel = [pw[0] - w * o.x, pw[1] - w * o.y, pw[2] - w * o.z];
            big = big.max(
                pw[0].abs() + pw[1].abs() + pw[2].abs() + w * (o.x.abs() + o.y.abs() + o.z.abs()),
            );
            for (c, e) in cs.iter_mut().zip(axes) {
                c.push(rel[0] * e.x + rel[1] * e.y + rel[2] * e.z);
            }
            ws.push(*w);
        }
        let err = gamma(8) * big;
        let p = cs
            .map(|c| Bernstein2::new(deg, 0, c).ok())
            .map(|b| b.map(|f| Bounded { f, err }));
        let [Some(p1), Some(p2), Some(p3)] = p else {
            return None;
        };
        let w = Bounded::exact(Bernstein2::new(deg, 0, ws).ok()?);
        let [d1, d2, da] = sight;
        let pp = p1
            .mul(&p1)
            .ok()?
            .add(&p2.mul(&p2).ok()?)
            .ok()?
            .add(&p3.mul(&p3).ok()?)
            .ok()?;
        let ww = w.mul(&w).ok()?;
        let k = major * major - minor * minor;
        let pd = p1
            .scale(d1)
            .add_scaled(&p2, d2)
            .ok()?
            .add_scaled(&p3, da)
            .ok()?;
        let flat = p1.scale(d1).add_scaled(&p2, d2).ok()?;
        let first = pp.add_scaled(&ww, k).ok()?.mul(&pd).ok()?.scale(4.0);
        let second = ww.mul(&flat).ok()?.scale(8.0 * major * major);
        let n = first.sub(&second).ok()?;
        let dn = n.deriv_u();
        (n.is_finite() && dn.is_finite()).then_some(Self {
            n,
            dn,
            p: [p1.f, p2.f, p3.f],
            w: w.f,
            major,
            minor,
            sight,
            err,
        })
    }

    /// The leaves in `[s0, s1]` (module docs), in order, or `None` where they are not
    /// decided.
    fn search(
        &self,
        s0: f64,
        s1: f64,
        near: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Part>>, HlrError> {
        // Pieces left to look at, and the leaves found. A leaf is no longer than half of
        // `near`, so a root at a leaf's end lies in two leaves within `near`.
        let mut todo = vec![(s0, s1, 0_u32)];
        let mut leaves: Vec<Part> = Vec::new();
        while let Some((a, b, depth)) = todo.pop() {
            budget.charge(1)?;
            stop.check()?;
            let (lo, hi, err) = range(&self.n, a, b);
            if lo > err || hi < -err {
                continue;
            }
            // Within its rounding everywhere: along the contour, or not resolved.
            let lost = lo >= -err && hi <= err;
            let size = self.size(a, b);
            if lost || size <= 0.5 * near {
                let (dlo, dhi, derr) = range(&self.dn, a, b);
                let turn = if lost {
                    None
                } else if dlo > derr {
                    Some(true)
                } else if dhi < -derr {
                    Some(false)
                } else {
                    None
                };
                let (off, split) = if turn.is_some() {
                    (size, Some(size))
                } else if let Some(t) = self.touches(a, b, size, near) {
                    t
                } else {
                    // `N` may touch zero here, or cross it more than once.
                    return Ok(None);
                };
                // By a corner the pieces are halved on, to tell where it is.
                if turn.is_some() || split.is_none() || size <= 0.125 * near {
                    let (left, right) = if turn.is_some() {
                        self.ends(a, b)
                    } else {
                        (None, None)
                    };
                    leaves.push(Part {
                        s: [a, b],
                        turn,
                        left,
                        right,
                        size,
                        off,
                        split,
                    });
                    continue;
                }
            }
            if depth >= MAX_DEPTH {
                return Ok(None);
            }
            let m = 0.5 * (a + b);
            todo.push((m, b, depth + 1));
            todo.push((a, m, depth + 1));
        }
        // Popped left half first, so the leaves are in order.
        Ok(Some(leaves))
    }

    /// `Some` where every point of the span over `[a, b]` is proved within `near` of one of the
    /// contour's circles, for a sight across the torus's axis or along it, to rounding; and
    /// how far; then, if the piece may come within an eighth of `near` of a corner of the
    /// contour, where a meridian of it crosses the top or the bottom circle (`ρ̂ · d = 0` and
    /// `ρ = R`), how far any point of the piece, `size` long, may lie from it.
    ///
    /// With `θ` the angle about the axis, `φ` the one about the tube and `m` the part of the
    /// sight `d` square to the axis, the contour is where `cos φ (ρ̂(θ) · d) + sin φ da = 0`.
    ///
    /// - Across the axis (`da = 0`) it is the top and bottom circles `φ = ±π/2` and the two
    ///   meridians with `ρ̂(θ) · d = 0`. With a `da` of rounding, a point of one of those
    ///   circles has a contour point where `|ρ̂ · d|` is brought to `√|da|` at least and `φ`
    ///   then follows, both turned by about `√|da| / m`: within `2 (R + r) √|da| / m`.
    /// - Along the axis (`m = 0`) it is the equators `φ = 0, π`; with an `m` of rounding
    ///   `|tan φ| ≤ m / |da|`, so within `2 r m / |da|`.
    ///
    /// A point's distance from the top or bottom circle is at most `||h| − r| + |ρ − R|`. A
    /// point of the torus `x` off a meridian's plane, or off the equators', is turned onto
    /// the circle by a move of at most `2 x`. The coordinates are bounded by the control
    /// points' (the weights are positive): `h` and the distance from a plane are linear, `ρ` is
    /// at most their greatest and at least their least reach along one radial direction.
    ///
    /// By a corner, `|ρ̂ · d| ρ` and `|ρ − R|` are at most `x` at every point of the piece, `x`
    /// the reach asked and `size` together. The corner lies `x` along the sight, `x` and at most
    /// `x² / ρ` along the radius, and `x² / r` along the axis from it: for `x` up to a
    /// twentieth of the radii within `1.5 x`.
    fn touches(&self, a: f64, b: f64, size: f64, near: f64) -> Option<(f64, Option<f64>)> {
        let w = self.w.restrict(a, b, 0.0, 1.0);
        let [x, y, h] = self.p.each_ref().map(|p| {
            let p = p.restrict(a, b, 0.0, 1.0);
            let over = p.coefficients().iter().zip(w.coefficients());
            over.map(|(c, w)| c / w).collect::<Vec<f64>>()
        });
        let [d1, d2, da] = self.sight;
        let m = fmath::hypot(d1, d2);
        let most = |v: &mut dyn Iterator<Item = f64>| v.fold(0.0_f64, |s, x| s.max(x.abs()));
        // the rounding of the points' coordinates, and of the restriction and the sums here
        let deg = w.degrees().0;
        let whole = self.major + self.minor;
        let least = w.min_coefficient();
        let slack = 4.0 * (self.err / least + gamma(6 * deg + 32) * whole);
        if m > da.abs() {
            let slack = slack + 2.0 * whole * da.abs().sqrt() / m;
            let off = x.iter().zip(&y).map(|(x, y)| (x * d1 + y * d2) / m);
            let off: Vec<f64> = off.collect();
            let (x0, y0) = (*x.first()?, *y.first()?);
            let rho0 = fmath::hypot(x0, y0);
            if rho0 <= 0.0 {
                return None;
            }
            // `ρ` at most and at least
            let (mut out, mut inward) = (0.0_f64, f64::INFINITY);
            for (x, y) in x.iter().zip(&y) {
                out = out.max(fmath::hypot(*x, *y));
                inward = inward.min((x * x0 + y * y0) / rho0);
            }
            let round = (out - self.major).max(self.major - inward).max(0.0);
            let on_top = |top: f64| most(&mut h.iter().map(|h| h - top)) + round;
            let along = (2.0 * most(&mut off.iter().copied()))
                .min(on_top(self.minor))
                .min(on_top(-self.minor));
            let by = 0.125 * near + slack;
            let corner = off.iter().any(|&v| v <= by)
                && off.iter().any(|&v| v >= -by)
                && inward <= self.major + by
                && out >= self.major - by;
            let x = by + size;
            let split = corner.then_some(if 20.0 * x <= self.minor.min(self.major) {
                1.5 * x
            } else {
                f64::INFINITY
            });
            (along + slack <= near).then_some((along + slack, split))
        } else {
            let slack = slack + 2.0 * self.minor * m / da.abs();
            let along = 2.0 * most(&mut h.iter().copied()) + slack;
            (along <= near).then_some((along, None))
        }
    }

    /// The strict signs of `N` at `a` and `b`: the restriction's end coefficients are its
    /// values there, each within [`bound`].
    fn ends(&self, a: f64, b: f64) -> (Option<bool>, Option<bool>) {
        let f = self.n.f.restrict(a, b, 0.0, 1.0);
        let err = bound(&self.n);
        let sign = |x: f64| {
            if x > err {
                Some(true)
            } else if x < -err {
                Some(false)
            } else {
                None
            }
        };
        let c = f.coefficients();
        (
            c.first().copied().and_then(sign),
            c.last().copied().and_then(sign),
        )
    }

    /// A bound of the distance between any two points of the span over `[a, b]`: the
    /// diagonal of its control points' box (the weights are positive), padded for rounding.
    fn size(&self, a: f64, b: f64) -> f64 {
        let w = self.w.restrict(a, b, 0.0, 1.0);
        let ps = self.p.each_ref().map(|p| p.restrict(a, b, 0.0, 1.0));
        let mut s = 0.0;
        let mut big = 0.0_f64;
        for p in &ps {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (x, wi) in p.coefficients().iter().zip(w.coefficients()) {
                let x = x / wi;
                lo = lo.min(x);
                hi = hi.max(x);
            }
            s += (hi - lo) * (hi - lo);
            big = big.max(hi.abs()).max(lo.abs());
        }
        let deg = w.degrees().0;
        let size = s.sqrt() + gamma(6 * deg + 16) * big;
        if size.is_finite() {
            size
        } else {
            f64::INFINITY
        }
    }
}

/// The extremes of `g` over `[a, b]` and their rounding bound: the restriction's
/// coefficients, each within [`bound`].
fn range(g: &Bounded, a: f64, b: f64) -> (f64, f64, f64) {
    let f = g.f.restrict(a, b, 0.0, 1.0);
    (f.min_coefficient(), f.max_coefficient(), bound(g))
}

/// The bound of a restriction's coefficients of `g`: its own bound plus two de Casteljau
/// passes.
fn bound(g: &Bounded) -> f64 {
    let (deg, _) = g.f.degrees();
    g.err + gamma(6 * deg + 6) * g.f.max_abs_coefficient()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use core::f64::consts::TAU;
    use std::sync::Arc;

    use scx_brep::EdgeId;
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const R: f64 = 5.0;
    const SMALL: f64 = 2.0;
    const NEAR: f64 = 1e-7;

    fn torus() -> Torus {
        let f = Frame::new(
            Point3::new(0.3, -1.2, 0.7),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, -0.4, 0.1),
        )
        .unwrap();
        Torus::new(
            f,
            Length::from_mm(R),
            Length::from_mm(SMALL),
            Sense::Forward,
        )
        .unwrap()
    }

    fn sights() -> Vec<Vec3> {
        vec![
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(-0.7, 0.2, 0.25),
        ]
    }

    /// The circle as a NURBS curve over its whole turn.
    fn nurbs(c: Circle) -> Curve {
        let whole = Extent1d::new(0.0, TAU).unwrap();
        Curve::Nurbs(Arc::new(Curve::Circle(c).nurbs_over(whole).unwrap()))
    }

    /// Every truth point within `NEAR` of a crossing found, and every crossing found
    /// within `NEAR` of a truth point.
    fn check(edge: &Curve, torus: &Torus, d: Vec3, truth: &[Point3]) {
        let Curve::Nurbs(n) = edge else { panic!() };
        let rim = Rim {
            edge: EdgeId::from_raw(0),
            curve: edge,
            interval: n.domain(),
            near: NEAR,
        };
        let view = View::new(d, Vec3::new(0.3, 0.9, -0.2)).unwrap();
        let got = crossings(&rim, torus, &view, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let pts: Vec<Point3> = got.iter().map(|&t| edge.point(t)).collect();
        for q in truth {
            let best = pts
                .iter()
                .map(|p| p.distance(*q))
                .fold(f64::INFINITY, f64::min);
            assert!(best <= NEAR, "{d:?} {q:?}: {best} of {pts:?}");
        }
        for p in &pts {
            let best = truth
                .iter()
                .map(|q| p.distance(*q))
                .fold(f64::INFINITY, f64::min);
            assert!(best <= NEAR, "{d:?} {p:?}: {best}");
        }
    }

    /// A parallel at minor angle `v0`, as a NURBS edge: the contour crosses it where
    /// `cos v0 (ρ̂(θ) · d) + sin v0 (a · d) = 0`, the closed form [`super::super::candidates`]
    /// takes for a circle edge.
    #[test]
    fn a_nurbs_parallel_is_crossed_where_the_closed_form_says() {
        let t = torus();
        let f = *t.frame();
        for d in sights() {
            let (d1, d2, da) = (d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z()));
            for v0 in [0.3, 1.2, 2.5, -0.7, -2.9] {
                let (c, s) = (fmath::cos(v0), fmath::sin(v0));
                let rho = R + SMALL * c;
                let frame = Frame::new(f.origin() + *f.z() * (SMALL * s), *f.z(), *f.x()).unwrap();
                let circle = Circle::new(frame, Length::from_mm(rho), Sense::Forward).unwrap();
                let m = fmath::hypot(d1, d2);
                let q = -da * s / (m * c);
                let mut truth = Vec::new();
                if q.abs() < 1.0 {
                    let phi = fmath::atan2(d2, d1);
                    let g = fmath::acos(q);
                    for th in [phi + g, phi - g] {
                        let radial = *f.x() * fmath::cos(th) + *f.y() * fmath::sin(th);
                        truth.push(f.origin() + radial * rho + *f.z() * (SMALL * s));
                    }
                }
                check(&nurbs(circle), &t, d, &truth);
            }
        }
    }

    /// A meridian at major angle `θ0`, as a NURBS edge: the contour crosses it at the minor
    /// angles `φ` with `cos φ (ρ̂ · d) + sin φ (a · d) = 0`.
    #[test]
    fn a_nurbs_meridian_is_crossed_where_the_closed_form_says() {
        let t = torus();
        let f = *t.frame();
        for d in sights() {
            for th in [0.0, 0.9, 2.2, 4.0] {
                let radial = *f.x() * fmath::cos(th) + *f.y() * fmath::sin(th);
                let centre = f.origin() + radial * R;
                let frame = Frame::new(centre, radial.cross(*f.z()), radial).unwrap();
                let circle = Circle::new(frame, Length::from_mm(SMALL), Sense::Forward).unwrap();
                let phi = fmath::atan2(radial.dot(d), -d.dot(*f.z()));
                let truth: Vec<Point3> = [phi, phi + core::f64::consts::PI]
                    .into_iter()
                    .map(|p| centre + (radial * fmath::cos(p) + *f.z() * fmath::sin(p)) * SMALL)
                    .collect();
                check(&nurbs(circle), &t, d, &truth);
            }
        }
    }

    /// The section of the torus by the plane at `R` from its axis, on the top side, over
    /// `[from, 1]` along the plane, `up` off the torus: 100 cubics a unit, each with the
    /// section's ends and slopes. It touches the top circle at 0, and is
    /// `u^2 / 2R` off it at `u`. The seam of two pipes mirrored where their bends
    /// begin is this curve.
    fn seam(from: i32, up: f64) -> Curve {
        let f = *torus().frame();
        let at = |u: f64| {
            let rho = fmath::hypot(R, u);
            let h = (SMALL * SMALL - (rho - R) * (rho - R)).sqrt();
            let slope = -(rho - R) / h * u / rho;
            (
                f.origin() + *f.x() * R + *f.y() * u + *f.z() * (h + up),
                (*f.y() + *f.z() * slope) * (0.01 / 3.0),
            )
        };
        let mut points = vec![at(f64::from(from)).0.to_array()];
        let mut knots = vec![f64::from(from); 4];
        for k in 100 * from..100 {
            let (u0, u1) = (0.01 * f64::from(k), 0.01 * f64::from(k + 1));
            let ((p, a), (q, b)) = (at(u0), at(u1));
            points.extend([(p + a).to_array(), (q - b).to_array(), q.to_array()]);
            knots.extend([u1; 3]);
        }
        knots.push(knots[knots.len() - 1]);
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// An edge that touches a circle of the contour is decided, seen square to the plane it
    /// lies in, along it (two circles of the contour cross at the touch), and along either with
    /// a rounding of the axis in the sight; in the middle of the edge or at its end. All it
    /// gives lies by the touch. A little off the torus it crosses the contour twice or not at
    /// all, by the closed form.
    #[test]
    fn an_edge_that_touches_the_contour_is_decided() {
        let t = torus();
        let f = *t.frame();
        let ask = |edge: &Curve, d: Vec3| {
            let Curve::Nurbs(n) = edge else { panic!() };
            let rim = Rim {
                edge: EdgeId::from_raw(0),
                curve: edge,
                interval: n.domain(),
                near: 1e-6,
            };
            let view = View::new(d, *f.z() + *f.y() * 0.5).unwrap();
            crossings(&rim, &t, &view, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        for lean in [0.0, 1e-17, -1e-16] {
            for d in [*f.x(), -*f.x(), *f.y(), -*f.y()] {
                for from in [-1, 0] {
                    let got = ask(&seam(from, 0.0), d + *f.z() * lean).unwrap();
                    // within `near` of the circle: `u^2 / 2R <= near`
                    let reach = (2.0 * R * 1e-6_f64).sqrt();
                    assert!(
                        got.iter().all(|u| u.abs() <= reach),
                        "{d:?} {from}: {got:?}"
                    );
                    // along the plane the meridian crosses the edge at 0, by the corner there
                    if from == -1 && d.dot(*f.y()).abs() > 0.5 {
                        assert!(got.iter().any(|u| u.abs() <= 1e-6), "{got:?}");
                    }
                }
            }
        }
        // off the torus by `up`, `N` is zero where `u^2 = -2 r up`
        let off = 1e-5;
        assert_eq!(ask(&seam(-1, off), *f.x()).unwrap(), Vec::<f64>::new());
        let two = ask(&seam(-1, -off), *f.x()).unwrap();
        let u = (2.0 * SMALL * off).sqrt();
        assert_eq!(two.len(), 2, "{two:?}");
        for (got, want) in two.iter().zip([-u, u]) {
            assert!((got - want).abs() < 1e-5, "{got} {want}");
        }
    }

    /// An arc of a torus's meridian from 30 to 120 degrees over the knots `[1, 1 + n 2^-52]`,
    /// and a second span on to 3: for `more` the arc goes on to 150 degrees, a little out of
    /// its plane at the end, and else the span is a line. The torus is of radii 5 and 2 about
    /// the world's z.
    fn arc_over(n: u64, more: bool, back: bool) -> (Curve, f64) {
        #[allow(clippy::cast_precision_loss)]
        let b = 1.0 + n as f64 * f64::EPSILON;
        let turned = |deg: f64, w: f64| {
            let a = deg.to_radians();
            [5.0 + 2.0 * fmath::cos(a) / w, 0.0, 2.0 * fmath::sin(a) / w]
        };
        let (w, v) = (0.5_f64.sqrt(), fmath::cos(15.0_f64.to_radians()));
        let mut points = vec![turned(30.0, 1.0), turned(75.0, w), turned(120.0, 1.0)];
        let mut weights = vec![1.0, w, 1.0, 1.0, 1.0];
        if more {
            points.extend([turned(135.0, v), turned(150.0, 1.0)]);
            points[4][1] += 1e-4;
            weights[3] = v;
        } else {
            points.extend([[3.0, 1.0, 1.0], [2.0, 1.0, 1.0]]);
        }
        let mut knots = vec![1.0, 1.0, 1.0, b, b, 3.0, 3.0, 3.0];
        if back {
            points.reverse();
            weights.reverse();
            knots = knots.iter().rev().map(|k| -k).collect();
        }
        let knots = KnotVector::new(2, knots).unwrap();
        let curve = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        (Curve::Nurbs(Arc::new(curve)), b)
    }

    /// A crossing that is found is where the curve is at the parameter given for it: over a
    /// span so short that the parameters next to each other lie farther apart on the curve than
    /// `near`, none may be told, and the edge is not decided. Over a long span it is, either way
    /// round, for a part of the curve and for the whole of it.
    #[test]
    fn a_corner_that_no_parameter_reaches_is_not_told() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let world = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let t = Torus::new(
            world,
            Length::from_mm(5.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let view = View::new(Vec3::new(0.0, 1.0, 0.0), z).unwrap();
        // the top circle crosses the arc here
        let top = Point3::new(5.0, 0.0, 2.0);
        let near = 1e-5;
        for n in [1 << 52, 1 << 32, 1 << 24, 16_384, 1_024, 32, 2, 1] {
            for (more, back) in [(false, false), (false, true), (true, false), (true, true)] {
                let (curve, b) = arc_over(n, more, back);
                let end = if more { 3.0 } else { b };
                let (lo, hi) = if back { (-end, -1.0) } else { (1.0, end) };
                let rim = Rim {
                    edge: EdgeId::from_raw(0),
                    curve: &curve,
                    interval: Extent1d::new(lo, hi).unwrap(),
                    near,
                };
                let got =
                    crossings(&rim, &t, &view, &mut Budget::unlimited(), &Stop::new()).unwrap();
                if let Ok(found) = &got {
                    let off = found.iter().map(|&t| curve.point(t).distance(top));
                    let off = off.fold(f64::INFINITY, f64::min);
                    assert!(off <= near, "{n} {more} {back}: {off}");
                }
                assert_eq!(got.is_ok(), n >= 1 << 24, "{n} {more} {back}: {got:?}");
            }
        }
    }

    /// Only the edge's own interval is searched.
    #[test]
    fn only_the_edges_interval_is_searched() {
        let t = torus();
        let f = *t.frame();
        let frame = Frame::new(f.origin(), *f.z(), *f.x()).unwrap();
        let circle = nurbs(Circle::new(frame, Length::from_mm(R + SMALL), Sense::Forward).unwrap());
        let Curve::Nurbs(n) = &circle else { panic!() };
        let d = *f.x();
        // The outer equator seen along x is crossed at θ = ±π/2.
        let whole = n.domain();
        let half = Extent1d::new(whole.min(), 0.5 * (whole.min() + whole.max())).unwrap();
        let view = View::new(d, *f.z()).unwrap();
        let rim = |interval| Rim {
            edge: EdgeId::from_raw(0),
            curve: &circle,
            interval,
            near: NEAR,
        };
        let all = crossings(
            &rim(whole),
            &t,
            &view,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let some = crossings(
            &rim(half),
            &t,
            &view,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(all.len(), 2, "{all:?}");
        assert_eq!(some.len(), 1, "{some:?}");
        assert!(some.iter().all(|&s| half.min() <= s && s <= half.max()));
    }
}
