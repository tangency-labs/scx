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
//! - the move in is exact, their uv unchanged (a translation maps a kind to the same kind with
//!   the same parameters), so what is proved in the frame is proved of the surfaces given. A
//!   distance added to the answer could not repair a proof that two surfaces cross, or do not
//!   (row PF7345). What lies in the boxes moves exactly to that `c`, but not every number a
//!   surface is stored by: the origin of an analytic kind's frame or a control point outside the
//!   boxes may lie nearer the world's origin than `c`, with a last place finer than the
//!   difference has room for, and a rational net's numerators carry the weights' last places.
//!   Along such an axis `c` is taken on the first coarser grid (twice the step, and again) that
//!   both surfaces move to exactly ([`Room`]), which is the world's own 0 where there is none. A pair with a
//!   side written as one point keeps the first grid where that rounds, and its answer carries the
//!   displacement ([`super::restated`], row `PF7605`);
//! - the move out rounds once per coordinate, and that rounding is measured exactly (the
//!   error of `fl(x + c)` by Knuth's two-sum) and added to every bound it touches, so no
//!   certificate claims more than it proved;
//! - inside, every coordinate of the pair along an axis moved by the first grid is within `5s`
//!   of the origin, so the rounding the certificates carry is relative to the pair's size
//!   wherever it is placed: the test is frame-invariant at the source, and no bound is loosened.
//!   On a coarser grid the pair lies further out, and along an axis that is not moved where it
//!   is given; the certificates count what they read, whichever it is.
//!
//! `5s` is still too far out for a large pair near a tangency (issue #774). Two surfaces of size
//! `s` that pass within the coincidence `tol` of tangent may cross at an angle as small as
//! `sqrt(tol / s)`, and the certificate divides the rounding at `4s` by it. Where that comes to
//! the bar a branch is proved to, the march splits its spans down to the last depth and may still
//! not prove them: a torus 51 m across cut 230 m out took ten times as long as at the origin, or was
//! refused. So where it comes to more than [`ROUNDING_SHARE`] of `tol`, two analytic surfaces take
//! the grid of `s / 4` ([`step`]). A smaller pair keeps the grid of `4s`, where its rounding is
//! nothing to the proof, and so does one with a NURBS side, all of whose control points would
//! have to move exactly.
//!
//! The finer grid is not better for every pair: where two surfaces touch almost exactly, the answer
//! depends on the frame's place at any size, and a small such pair could claim more on it than on the
//! grid of `4s`.
//!
//! Nor does it end the trouble at every size. Past about 150 m the rounding at the pair's own size,
//! over so small an angle, is near that bar by itself: a pair 2e-5 from tangent may be refused there
//! in any frame, at the origin too, and which one is depends on the frame. Two pipes 200 m long built
//! on the grid of `4s` in one order and are refused on this one; many more are the other way round.

use std::sync::Arc;

use scx_num::eft::two_sum_error;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::norm3_upper;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::{Surface, UvMap};

use super::net::up;
use super::traced::{Away, Definitions, OnSurface, Traced};
use crate::error::SsiError;

/// The part of the coincidence that the rounding in a frame of the coarse grid may come to, divided
/// by the least angle a pair may cross at: half the eighth a branch is proved to
/// (`field::PROVED_SHARE`).
const ROUNDING_SHARE: f64 = 1.0 / 16.0;

/// The move from the world into the pair's local frame: `-c` in, `+c` out.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Local {
    /// The local origin, in the world.
    c: Vec3,
}

/// A surface moved into the frame ([`Local::asked`]).
#[derive(Clone, Debug)]
pub(super) struct Asked {
    /// The surface there.
    pub(super) surface: Arc<Surface>,
    /// How far at most a point of it lies from its exact place, at the same uv (mm).
    pub(super) off: f64,
    /// A side written as one point was moved as that point.
    pub(super) pole: bool,
}

impl Local {
    /// The local frame of `a` over `ae` and `b` over `be` at the coincidence `tol`, into which both
    /// move exactly (`rooms`, [`Room::of`] each; the first grid where none is given), or `None`
    /// where the pair needs no move (within one [`step`] of the origin), has none, or its boxes
    /// cannot be enclosed.
    pub(super) fn of(
        a: &Surface,
        ae: &Extent2d,
        b: &Surface,
        be: &Extent2d,
        tol: f64,
        rooms: &[Room],
    ) -> Option<Self> {
        let boxes = [a.box_over(*ae)?, b.box_over(*be)?];
        Self::in_boxes([a, b], boxes, tol, rooms)
    }

    /// [`Local::of`] with the two sides' boxes given.
    pub(super) fn in_boxes(
        [a, b]: [&Surface; 2],
        [box_a, box_b]: [Extent3d; 2],
        tol: f64,
        rooms: &[Room],
    ) -> Option<Self> {
        let boxes = box_a.union(box_b);
        let analytic = frame(a).is_some() && frame(b).is_some();
        Self::within(boxes, analytic.then_some(tol), rooms)
    }

    /// The local frame of what lies in `boxes`, or `None` where it needs no move.
    pub(super) fn about(boxes: Extent3d) -> Option<Self> {
        Self::within(boxes, None, &[])
    }

    /// The local frame of what lies in `boxes`, its origin on each axis the nearest the middle on
    /// the finest grid from which every surface of `rooms` moves exactly: the grid of [`step`]
    /// (`analytic`, the coincidence of a pair of analytic surfaces), or the first of its doublings,
    /// down to the world's own 0, which every surface has room for.
    fn within(boxes: Extent3d, analytic: Option<f64>, rooms: &[Room]) -> Option<Self> {
        let size = boxes.max_length();
        if !(size.is_finite() && size > 0.0) {
            return None;
        }
        let step = step(size, analytic);
        let m = boxes.mid();
        let snap = |axis: usize, x: f64| {
            let mut step = step;
            loop {
                let c = (x / step).trunc() * step;
                // 0, or not a number: a middle or a grid past the range
                if c == 0.0 || c.is_nan() {
                    return 0.0;
                }
                if rooms.iter().all(|r| r.takes(axis, c, step)) {
                    return c;
                }
                step *= 2.0;
            }
        };
        let c = Vec3::new(snap(0, m.x), snap(1, m.y), snap(2, m.z));
        (c != Vec3::ZERO && c.x.is_finite() && c.y.is_finite() && c.z.is_finite())
            .then_some(Self { c })
    }

    /// `s` moved into the frame on the same parameters, and how far at most a point of it lies
    /// from its exact place: 0 where every number it is stored by moved exactly. A NURBS
    /// surface keeps its stored numerators ([`NurbsSurface::less`]); an analytic kind moves its
    /// frame's origin alone. `None` for a procedural surface (refused by the intersector) and
    /// where the image is another kind of move.
    ///
    /// [`NurbsSurface::less`]: scx_nurbs_surface::NurbsSurface::less
    pub(super) fn surface(&self, s: &Surface) -> Option<(Surface, f64)> {
        let c = [self.c.x, self.c.y, self.c.z];
        if let Surface::Nurbs(n) = s {
            let (moved, off) = n.less(c).ok()?;
            return off.is_finite().then(|| (moved.into(), off));
        }
        let (moved, map) = s.transformed(&Affine::translation(-self.c)).ok()?;
        let (was, now) = (frame(s)?, frame(&moved)?);
        let kept = map == UvMap::IDENTITY && was.x() == now.x() && was.z() == now.z();
        let at = |f: &Frame| [f.origin().x, f.origin().y, f.origin().z];
        let (o, to) = (at(was), at(now));
        let off = norm3_upper(core::array::from_fn(|i| {
            let (Some(o), Some(c), Some(to)) = (o.get(i), c.get(i), to.get(i)) else {
                return f64::NAN;
            };
            two_sum_error(*o, -c, *to)
        }));
        (kept && off.is_finite()).then_some((moved, off))
    }

    /// `s` moved into the frame as the intersector asks it: [`Self::surface`], a NURBS side
    /// written as one point kept one ([`NurbsSurface::less_with_poles`], row `PF7605`: beside a
    /// pole that parted by the rounding of its far coordinates the walls' normals turn over, and
    /// the search was left undecided there). With it, how far a point of it lies from its exact
    /// place, which a pair with such a side carries into its answer ([`super::restated`]); a
    /// pair with none is asked only where that is 0 (module doc).
    ///
    /// [`NurbsSurface::less_with_poles`]: scx_nurbs_surface::NurbsSurface::less_with_poles
    pub(super) fn asked(&self, s: &Surface) -> Option<Asked> {
        let (surface, off, pole) = if let Surface::Nurbs(n) = s {
            let (moved, off, pole) = n.less_with_poles([self.c.x, self.c.y, self.c.z]).ok()?;
            (moved.into(), off, pole)
        } else {
            let (moved, off) = self.surface(s)?;
            (moved, off, false)
        };
        off.is_finite().then(|| Asked {
            surface: Arc::new(surface),
            off,
            pole,
        })
    }

    /// `c` moved into the frame, and how far at most a point of it lies from its exact place
    /// ([`NurbsCurve::less`]).
    pub(super) fn curve_in(&self, c: &NurbsCurve<3>) -> Option<(NurbsCurve<3>, f64)> {
        let (moved, off) = c.less([self.c.x, self.c.y, self.c.z]).ok()?;
        off.is_finite().then_some((moved, off))
    }

    /// A point of the frame, back in the world (rounded once; [`Self::traced`] bounds it).
    pub(super) fn point(&self, p: Point3) -> Point3 {
        p + self.c
    }

    /// A point of the world in the frame, rounded at most once, at the size of the frame's
    /// coordinates or of the point's own.
    pub(super) fn point_in(&self, p: Point3) -> Point3 {
        p - self.c
    }

    /// The local origin, in the world.
    pub(super) const fn shift(&self) -> Vec3 {
        self.c
    }

    /// The bits of the local origin, as a key of the moved copies (the same move gives the
    /// same bits of a moved surface).
    pub(super) fn bits(&self) -> [u64; 3] {
        [self.c.x, self.c.y, self.c.z].map(f64::to_bits)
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
            SsiError::Refuted { at, gap } => SsiError::Refuted {
                at: self.point(at),
                gap,
            },
            SsiError::Untraced { at } => SsiError::Untraced { at: self.point(at) },
            SsiError::NodeArms { at } => SsiError::NodeArms { at: self.point(at) },
            SsiError::Ceiling { at, size } => SsiError::Ceiling {
                at: self.point(at),
                size,
            },
            other @ (SsiError::Procedural { .. } | SsiError::Budget(_) | SsiError::Stopped) => {
                other
            }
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
            // The spans proved against the walls move with the curve: their end points by
            // `+c`, as its control points are (so they still name its knots), their bounds
            // grown by the curve's own move (row PF3006: a pair moved far off kept none, and
            // its loose branch was refitted through the strip as if unproved there).
            b.certificate.walls = b.certificate.walls.as_ref().map(|w| {
                w.iter()
                    .map(|&([p, q], d)| ([self.point(p), self.point(q)], up(d + moved)))
                    .collect()
            });
            for o in &mut b.certificate.on_surface {
                if let OnSurface::Within(w) = o {
                    *w = grow(*w);
                }
            }
            // what the pin's span test read moves with the curve too (row PF3824)
            if let Some(r) = &mut b.certificate.read {
                r.curve = grow(r.curve);
                r.on_surface = r.on_surface.map(grow);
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

/// How far a surface can be moved exactly along each axis: the origins `c` for which every number
/// it is stored by less `c` (a net's numerators `w P` less `c w`, an analytic kind's origin less
/// `c`) is a double. A difference of doubles is a multiple of the lower of their last places, and
/// is a double where it is at most 2^53 of those.
///
/// It decides which frame is proposed. That the move is exact is read of the move itself
/// ([`Asked::off`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Room {
    /// The origins the last places of the stored numbers allow.
    origin: [[f64; 2]; 3],
    /// The control points' own extent, and how many of the origin's grid steps one may stand from
    /// it: `c w` has the last place of the weight times the grid, and a weight of 53 bits allows
    /// one to two.
    points: [[f64; 2]; 3],
    steps: f64,
}

impl Room {
    /// The room of `s`; `None` for a kind that is not moved.
    pub(super) fn of(s: &Surface) -> Option<Self> {
        let all = [f64::NEG_INFINITY, f64::INFINITY];
        let mut room = Self {
            origin: [all; 3],
            points: [[f64::INFINITY, f64::NEG_INFINITY]; 3],
            steps: f64::INFINITY,
        };
        if let Surface::Nurbs(n) = s {
            match (n.weights(), n.weighted_points()) {
                (Some(w), Some(h)) => {
                    for (&h, &w) in h.points().iter().zip(w.points()) {
                        room.read(h, w);
                    }
                }
                _ => n.points().points().iter().for_each(|&p| room.read(p, 1.0)),
            }
        } else {
            let o = frame(s)?.origin();
            room.read([o.x, o.y, o.z], 1.0);
        }
        Some(room)
    }

    /// Takes in the stored numerators `h` of a point of weight `w`.
    fn read(&mut self, h: [f64; 3], w: f64) {
        self.steps = self.steps.min(whole(w) / w.abs());
        for ((origin, points), h) in self.origin.iter_mut().zip(&mut self.points).zip(h) {
            let (p, r) = (h / w, whole(h) / w.abs());
            let [lo, hi] = *origin;
            *origin = [lo.max(p - r), hi.min(p + r)];
            let [lo, hi] = *points;
            *points = [lo.min(p), hi.max(p)];
        }
    }

    /// Whether the surface moves exactly along `axis` to an origin at `c`, on a grid of `step`.
    fn takes(&self, axis: usize, c: f64, step: f64) -> bool {
        let (Some([lo, hi]), Some([a, b])) = (self.origin.get(axis), self.points.get(axis)) else {
            return false;
        };
        let reach = self.steps * step;
        *lo <= c && c <= *hi && b - c <= reach && c - a <= reach
    }
}

/// 2^53 of the last place `x` has a bit set in: every multiple of that place up to it is a
/// double. Infinite for 0.
fn whole(x: f64) -> f64 {
    if x == 0.0 {
        return f64::INFINITY;
    }
    let bits = x.to_bits();
    let (e, m) = ((bits >> 52) & 0x7ff, bits & 0x000f_ffff_ffff_ffff);
    let (e, m) = if e == 0 { (1, m) } else { (e, m | (1 << 52)) };
    // the place is 2^(e - 1075 + zeros)
    let zeros = m.trailing_zeros();
    let e = i32::try_from(e).unwrap_or(i32::MAX) - 1022 + zeros.cast_signed();
    scx_num::fmath::powi(2.0, e)
}

/// The frame of an analytic surface.
const fn frame(s: &Surface) -> Option<&Frame> {
    match s {
        Surface::Plane(k) => Some(k.frame()),
        Surface::Cylinder(k) => Some(k.frame()),
        Surface::Cone(k) => Some(k.frame()),
        Surface::Sphere(k) => Some(k.frame()),
        Surface::Torus(k) => Some(k.frame()),
        _ => None,
    }
}

/// The first grid's step for a pair of the size `size`: four of the least power of two `s` at
/// least the size, or a quarter of it for a pair of analytic surfaces at the coincidence
/// `analytic` that is so large that the rounding at `4s`, over the least angle the pair may cross
/// at, comes to more than [`ROUNDING_SHARE`] of the coincidence (module doc).
fn step(size: f64, analytic: Option<f64>) -> f64 {
    let s = pow2_at_least(size);
    let coarse = 4.0 * s;
    let fine =
        analytic.is_some_and(|tol| f64::EPSILON * coarse * (s / tol).sqrt() > ROUNDING_SHARE * tol);
    if fine { 0.25 * s } else { coarse }
}

/// The least power of two at least `x` (a positive normal number).
fn pow2_at_least(x: f64) -> f64 {
    let below = f64::from_bits(x.to_bits() & 0xfff0_0000_0000_0000);
    if below < x { 2.0 * below } else { below }
}

#[cfg(test)]
mod tests {
    use scx_curve::Curve2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::traced::{Branch, Certificate, CurveBound, Ends};
    use super::*;

    /// Row PF7345: the origin of a frame is on the finest grid both surfaces move to exactly.
    /// Windows about `(1003, 0, 0)`, 1.5 wide: the first grid is of 8, and puts it at 1000.
    /// - Plain points out to 0 along x: whole numbers move to 1000. `0.1` has room for a quarter
    ///   either way only, and the pair is not moved.
    /// - Weights of `0.7`, whose last place is 2^-52: a point may stand `2 / 0.7 = 2.86` steps from
    ///   the origin. The net's far end at 1043 is 43 from 1000 (5.4 steps of 8) and 51 from 992 (3.2
    ///   of 16, 1.6 of 32), so 992 is taken, on the grid of 32.
    #[test]
    fn a_frame_is_on_the_finest_grid_its_surfaces_move_to_exactly() {
        let net = |xs: [f64; 2], w: Option<f64>| {
            let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64, y: f64| [x, y, 0.0];
            let [a, b] = xs;
            let points = vec![at(a, -0.75), at(a, 0.75), at(b, -0.75), at(b, 0.75)];
            let weights = w.map(|w| Net::new(2, 2, vec![w; 4]).unwrap());
            let points = Net::new(2, 2, points).unwrap();
            Surface::from(NurbsSurface::new(kv(), kv(), points, weights).unwrap())
        };
        let boxes = Extent3d::from_corners(
            Point3::new(1002.25, -0.75, 0.0),
            Point3::new(1003.75, 0.75, 0.0),
        )
        .unwrap();
        let ask = |xs, w| {
            let s = net(xs, w);
            let l = Local::within(boxes, None, &[Room::of(&s).unwrap()]);
            // what the room promises, the move itself reads
            assert!(
                l.is_none_or(|l| l.asked(&s).is_some_and(|x| x.off == 0.0)),
                "{xs:?} {w:?}"
            );
            l.map_or(0.0, |l| l.c.x)
        };
        assert_eq!(ask([0.0, 1003.75], None), 1000.0);
        assert_eq!(ask([0.1, 1003.75], None), 0.0);
        assert_eq!(ask([1002.25, 1003.75], Some(0.7)), 1000.0);
        assert_eq!(ask([1002.25, 1043.0], Some(0.7)), 992.0);
    }

    /// Issue #774: the grid is a quarter of the size only for a pair of analytic surfaces so large
    /// that its rounding on the coarse one could reach the proof, and finer coincidences reach it
    /// at smaller sizes.
    #[test]
    fn only_a_large_analytic_pair_takes_the_fine_grid() {
        assert_eq!(step(16_000.0, Some(1e-5)), 65_536.0);
        assert_eq!(step(32_000.0, Some(1e-5)), 8_192.0);
        assert_eq!(step(80_000.0, Some(1e-5)), 32_768.0);
        assert_eq!(step(80_000.0, None), 524_288.0);
        assert_eq!(step(80_000.0, Some(1e-3)), 524_288.0);
        assert_eq!(step(4_000.0, Some(1e-6)), 1_024.0);
    }

    /// Row PF3006 (wedge-open-18): a branch's spans proved against the walls name the
    /// curve's knots by their end points, so they move out of the local frame with the
    /// curve: a pair moved far off kept none of them, and its loose branch was refitted
    /// through the crossing strip as if unproved there (built in place, refused moved).
    #[test]
    fn the_walls_spans_move_out_of_the_frame_with_the_curve() {
        let local = Local {
            c: Vec3::new(1024.0, -512.0, 2048.0),
        };
        let pts = vec![
            [0.1, 0.2, 0.3],
            [0.4, 0.25, 0.3],
            [0.7, 0.3, 0.31],
            [1.0, 0.35, 0.3],
        ];
        let knots = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat());
        let curve = NurbsCurve::new(knots(3).unwrap(), pts.clone(), None).unwrap();
        let uv = NurbsCurve::new(knots(1).unwrap(), vec![[0.0, 0.0], [1.0, 0.0]], None).unwrap();
        let uv = Curve2::Nurbs(Arc::new(uv));
        let ends = [Point3::from(pts[0]), Point3::from(pts[3])];
        let branch = Branch {
            curve: Arc::new(curve),
            pcurves: [uv.clone(), uv],
            ends: Ends::Closed,
            certificate: Certificate {
                curve: CurveBound::ToIntersection(Length::from_mm(1e-7)),
                on_surface: [OnSurface::Exact; 2],
                away: None,
                definitions: None,
                walls: Some(vec![(ends, 1e-9)].into()),
                read: None,
                displaced: false,
                at_cut: false,
                stretch: None,
            },
        };
        let moved = local
            .traced(Traced {
                branches: vec![branch],
                ..Traced::default()
            })
            .unwrap();
        let b = &moved.branches[0];
        let walls = b.certificate.walls.as_deref().unwrap();
        let ps = b.curve.points();
        // The same bits as the moved curve's points at its knots, the bound not shrunk.
        assert_eq!(walls[0].0, [Point3::from(ps[0]), Point3::from(ps[3])]);
        assert!(walls[0].1 >= 1e-9);
        assert!(walls[0].0[0].distance(ends[0] + local.c) <= 1e-12);
    }
}
