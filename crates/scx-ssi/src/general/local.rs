// Written for solidcorex. Apache-2.0.
//! The local frame the general intersector works in (74 §85.2).
//!
//! The intersector's interval sums (the field's coefficients, the march's residuals, the
//! Krawczyk test's `f`) round at the size of the coordinates they read, and near a tangency
//! the certificate multiplies that rounding by the inverse of a near-singular Jacobian. So a
//! pair one unit across placed `1e6` from the origin certified ten to a hundred times looser
//! than the same pair at the origin, and was refused `Uncertified` there while it built in
//! place (bench `grazing-cylinders`, moved). The cause is a world-frame quantity in a test
//! that should not depend on where the pair sits.
//!
//! The fix is to work where the pair is: both surfaces are moved by `-c` before the call and
//! every point of the answer by `+c` after it. `c` is the middle of the pair's boxes rounded
//! to a multiple of four times a power of two `s` at least their size, and zero (no move)
//! while the pair sits within `4s` of the origin. Then:
//!
//! - the move in is exact: each coordinate `x` lies within a few `s` of a multiple of `s`
//!   no smaller than its own last place, so `x - c` is representable (Sterbenz' lemma where
//!   `c` is near `x`, a shorter significand on the same grid otherwise). The moved
//!   surfaces are the exact images, their uv unchanged (a translation maps a kind to the same
//!   kind with the same parameters);
//! - the move out rounds once per coordinate, and that rounding is measured exactly (the
//!   error of `fl(x + c)` by Knuth's two-sum) and added to every bound it touches, so no
//!   certificate claims more than it proved;
//! - inside, every coordinate is within `5s` of the origin, so the rounding the
//!   certificates carry is relative to the pair's size wherever it is placed: the test is
//!   frame-invariant at the source, and no bound is loosened.

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::{Surface, UvMap};

use super::net::up;
use super::traced::{Away, Definitions, OnSurface, Traced};
use crate::error::SsiError;

/// The move from the world into the pair's local frame: `-c` in, `+c` out.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Local {
    /// The local origin, in the world.
    c: Vec3,
}

impl Local {
    /// The local frame of `a` over `ae` and `b` over `be`, or `None` where the pair needs
    /// no move (within `4s` of the origin) or its boxes cannot be enclosed.
    pub(super) fn of(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Option<Self> {
        let boxes = a.box_over(*ae)?.union(b.box_over(*be)?);
        let size = boxes.max_length();
        if !(size.is_finite() && size > 0.0) {
            return None;
        }
        // The least power of two at least the size, and the grid four of them apart.
        let step = 4.0 * pow2_at_least(size);
        let m = boxes.mid();
        let snap = |x: f64| (x / step).trunc() * step;
        let c = Vec3::new(snap(m.x), snap(m.y), snap(m.z));
        (c != Vec3::ZERO && c.x.is_finite() && c.y.is_finite() && c.z.is_finite())
            .then_some(Self { c })
    }

    /// `s` moved into the frame, or `None` when the move is not an exact image on the same
    /// parameters (a procedural surface, refused by the caller before this, or a kind
    /// whose transform re-parametrizes).
    pub(super) fn surface(&self, s: &Surface) -> Option<Surface> {
        let (moved, map) = s.transformed(&Affine::translation(-self.c)).ok()?;
        (map == UvMap::IDENTITY).then_some(moved)
    }

    /// A point of the frame, back in the world (rounded once; [`Self::traced`] bounds it).
    pub(super) fn point(&self, p: Point3) -> Point3 {
        p + self.c
    }

    /// The error's place, back in the world.
    pub(super) fn error(&self, e: SsiError) -> SsiError {
        match e {
            SsiError::Unresolved { at, size } => SsiError::Unresolved {
                at: self.point(at),
                size,
            },
            SsiError::Stalled { at, step } => SsiError::Stalled {
                at: self.point(at),
                step,
            },
            SsiError::Singular { at, kind } => SsiError::Singular {
                at: self.point(at),
                kind,
            },
            SsiError::Uncertified { at } => SsiError::Uncertified { at: self.point(at) },
            SsiError::Untraced { at } => SsiError::Untraced { at: self.point(at) },
            other => other,
        }
    }

    /// The answer back in the world: every curve's control points and every node and touch
    /// moved by `+c`, and each curve's bounds grown by the exact rounding of its move (a
    /// rational curve lies in its control points' hull, so it moves by no more than the
    /// largest of theirs). The uv is unchanged.
    pub(super) fn traced(&self, mut t: Traced) -> Result<Traced, SsiError> {
        for b in &mut t.branches {
            let (curve, moved) = self.curve(&b.curve).ok_or_else(|| SsiError::Uncertified {
                at: self.point(Point3::from(
                    b.curve.points().first().copied().unwrap_or_default(),
                )),
            })?;
            b.curve = Arc::new(curve);
            let grow = |l: Length| Length::from_mm(up(l.mm() + moved));
            b.certificate.curve = b.certificate.curve.map(grow);
            // The pieces' boxes move with the curve too: by `+c`, the rounding of the move and
            // the curve's own move added (row PF2656).
            b.certificate.definitions = b
                .certificate
                .definitions
                .as_ref()
                .map(|d| self.definitions(d, moved));
            // A ball about a node moves with the curve: its centre by `+c` (rounded, the
            // rounding added to its radius) and its radius grown by the curve's own move, so a
            // moved point outside it stands for a point outside the ball before (row PF2451).
            b.certificate.away = b.certificate.away.map(|a| {
                let balls = a.balls.map(|ball| {
                    ball.map(|(at, r)| {
                        let (q, off) = self.moved_point(at);
                        (q, Length::from_mm(up(up(r.mm() + moved) + off)))
                    })
                });
                Away {
                    balls,
                    ..a.map(grow)
                }
            });
            for o in &mut b.certificate.on_surface {
                if let OnSurface::Within(w) = o {
                    *w = grow(*w);
                }
            }
        }
        for n in &mut t.nodes {
            n.point = self.point(n.point);
        }
        for p in &mut t.touches {
            p.point = self.point(p.point);
        }
        Ok(t)
    }

    /// `d`'s claims back in the world (row PF2656): each box's corners moved by `+c`, grown
    /// by the larger corner's rounding and by `moved` (the curve's own move), each bound
    /// grown by `moved`.
    fn definitions(&self, d: &Definitions, moved: f64) -> Definitions {
        let pieces = d
            .pieces
            .iter()
            .map(|&(lo, hi, l)| {
                let ((a, ea), (b, eb)) = (self.moved_point(lo), self.moved_point(hi));
                let g = up(up(ea.max(eb)) + moved);
                (
                    Point3::new(
                        (a.x - g).next_down(),
                        (a.y - g).next_down(),
                        (a.z - g).next_down(),
                    ),
                    Point3::new(
                        (b.x + g).next_up(),
                        (b.y + g).next_up(),
                        (b.z + g).next_up(),
                    ),
                    Length::from_mm(up(l.mm() + moved)),
                )
            })
            .collect();
        Definitions {
            within: Length::from_mm(up(d.within.mm() + moved)),
            pieces,
        }
    }

    /// `p` moved by `+c`, with its distance from its exact image (rounded up).
    fn moved_point(&self, p: Point3) -> (Point3, f64) {
        let q = p + self.c;
        let sq = [
            (p.x, self.c.x, q.x),
            (p.y, self.c.y, q.y),
            (p.z, self.c.z, q.z),
        ]
        .iter()
        .fold(0.0_f64, |sq, &(x, d, y)| {
            let e = two_sum_error(x, d, y);
            up(sq + up(e * e))
        });
        (q, up(sq.sqrt()))
    }

    /// `c` moved by `+c`, with the largest distance any control point moved from its exact
    /// image (rounded up).
    fn curve(&self, c: &NurbsCurve<3>) -> Option<(NurbsCurve<3>, f64)> {
        let shift = [self.c.x, self.c.y, self.c.z];
        let mut worst = 0.0_f64;
        let mut points = Vec::with_capacity(c.points().len());
        for p in c.points() {
            let mut q = [0.0; 3];
            let mut sq = 0.0_f64;
            for ((y, &x), &d) in q.iter_mut().zip(p).zip(&shift) {
                *y = x + d;
                let e = two_sum_error(x, d, *y);
                sq = up(sq + up(e * e));
            }
            worst = worst.max(up(sq.sqrt()));
            points.push(q);
        }
        let weights = c.weights().map(<[f64]>::to_vec);
        let moved = NurbsCurve::new(c.knot_vector().clone(), points, weights).ok()?;
        Some((moved, worst))
    }
}

/// The least power of two at least `x` (a positive normal number).
fn pow2_at_least(x: f64) -> f64 {
    let below = f64::from_bits(x.to_bits() & 0xfff0_0000_0000_0000);
    if below < x { 2.0 * below } else { below }
}

/// The exact error `(x + d) - y` of `y = fl(x + d)` (Knuth's two-sum).
fn two_sum_error(x: f64, d: f64, y: f64) -> f64 {
    let dd = y - x;
    let xx = y - dd;
    (x - xx) + (d - dd)
}
