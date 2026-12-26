// Written for solidcorex. Apache-2.0.
//! A rail run's closing piece at a tangent end (research 80, `BL52c`).
//!
//! Where an edge ends at a point where its two faces meet tangentially, the station's
//! system turns singular: the two offset surfaces touch there, their intersection crosses
//! itself, and Krawczyk's test stops proving boxes a little short of the end (2e-7 on the
//! tee calls, 4e-5 on the peg calls; research 80, `BL52b`). No forward certificate can
//! cover that last gap from floating-point data: the end is a root of six equations in five
//! unknowns (the feet, the spine parameter), so its exactness is not provable, and on a
//! perturbed model the crossing is an avoided one whose branch through the gap is not
//! defined to within the model's own error.
//!
//! The closing piece is certified the other way round, by its backward error. Its feet run
//! in each support's parameters from the last certified knot's feet to the end's feet along
//! the parabola that leaves the knot along the knot's own feet's derivative (row PF5223): the
//! feet's second-order closure toward a tangent end, where a straight piece is out by the
//! rails' curvature and certifies only from a knot so near the end that its section is
//! narrower than the surface check's pole zone. The spine parameter runs straight from the
//! knot's to the end's. Every pair of feet on it
//! is a pair of points on the supports; the ball of the round's size about either offset
//! point `v_k = f_k + r_k m_k` is tangent to its own support at `f_k`. The piece is proved to
//! keep `|v_1 - v_2|` at most `gap` everywhere along it, by the station's system in the
//! centred form along the piece over cells of its parameter, each cut in halves while its
//! bound is above the tolerance (the form keeps that both feet move with the one piece
//! parameter; a box's own enclosure would bound only by the cell's width). So the ball about
//! the offset points' middle stands
//! within `gap / 2` of tangent to both supports at every station of the piece: the piece is
//! a round within `gap / 2`, whichever branch the exact system would take through the gap.
//! A chamfer held from the edge has no such bound ([`Blend::held_close`]): its piece is read at
//! samples, and its `gap` is the largest distance found there.

use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use super::rail::{RailError, RailKnot};
use super::station::{self, Miss};
use super::{Blend, Size, Support};

/// How many times a piece of the chord is cut in half before its bound stands: at most
/// `2^CUTS` cells.
const CUTS: u32 = 6;

/// A rail run's closing piece at a tangent end ([`Blend::tangent_close`]): both rails
/// parabolas in their supports' parameters from a certified knot's feet, leaving them along
/// the knot's derivative, to the end's, with a certified bound on how far its balls stand
/// from tangent to both supports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TangentClose {
    t: [f64; 2],
    /// Each rail's quadratic Bezier controls in the piece's parameter `s` in `[0, 1]`
    /// (`t = t0 + s (t1 - t0)`): the knot's feet, the tangents' meeting point, the end's.
    rails: [[Point2; 3]; 2],
    gap: f64,
    tol: f64,
}

impl TangentClose {
    /// The piece's spine parameters: the knot's, then the end's.
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// The feet's parameters at the knot, on each support.
    #[must_use]
    pub const fn from(&self) -> [Point2; 2] {
        let [[a0, _, _], [a1, _, _]] = self.rails;
        [a0, a1]
    }

    /// The feet's parameters at the end, on each support.
    #[must_use]
    pub const fn to(&self) -> [Point2; 2] {
        let [[_, _, b0], [_, _, b1]] = self.rails;
        [b0, b1]
    }

    /// The rails' points at the spine parameter `t` (past the ends, the parabolas'
    /// extensions).
    #[must_use]
    pub fn at(&self, t: f64) -> [Point2; 2] {
        let [t0, t1] = self.t;
        self.at_s((t - t0) / (t1 - t0))
    }

    /// The rails' points at the piece's parameter `s` (`0` at the knot, `1` at the end).
    #[must_use]
    pub fn at_s(&self, s: f64) -> [Point2; 2] {
        self.rails.map(|[a, m, b]| {
            let r = 1.0 - s;
            Point2::new(
                r * r * a.x + 2.0 * r * s * m.x + s * s * b.x,
                r * r * a.y + 2.0 * r * s * m.y + s * s * b.y,
            )
        })
    }

    /// Each rail's quadratic Bezier controls over the piece's parameters `[s0, s1]`: its
    /// points there and its tangents' meeting point (the sub-piece lies in their hull).
    #[must_use]
    pub fn controls_over(&self, s0: f64, s1: f64) -> [[Point2; 3]; 2] {
        let [p0, q0] = self.at_s(s0);
        let [p1, q1] = self.at_s(s1);
        let h = 0.5 * (s1 - s0);
        let [[a0, m0, b0], [a1, m1, b1]] = self.rails;
        // the derivative along `s` at `s0`: 2 ((1 - s) (m - a) + s (b - m))
        let slope = |a: Point2, m: Point2, b: Point2| (m - a) * (1.0 - s0) + (b - m) * s0;
        [
            [p0, p0 + slope(a0, m0, b0) * (2.0 * h), p1],
            [q0, q0 + slope(a1, m1, b1) * (2.0 * h), q1],
        ]
    }

    /// The feet's parameters `[u1, v1, u2, v2]` enclosed over the piece's parameters `s`
    /// (within `[0, 1]`), cut to the controls' hull, and their derivatives along the spine
    /// parameter `t` there (row PF5223: the closing net's certificate).
    #[must_use]
    pub fn over(&self, s: Ivl) -> ([Ivl; 4], [Ivl; 4]) {
        let [t0, t1] = self.t;
        let dt = Ivl::from(t1) - Ivl::from(t0);
        let coords = |p: Point2| [p.x, p.y];
        let mut x = [Ivl::from(0.0); 4];
        let mut d = [Ivl::from(0.0); 4];
        for (k, [a, m, b]) in self.rails.iter().enumerate() {
            for i in 0..2 {
                let (p, q, r) = (at2(coords(*a), i), at2(coords(*m), i), at2(coords(*b), i));
                let c1 = Ivl::from(2.0) * (Ivl::from(q) - Ivl::from(p));
                let c2 = Ivl::from(p) - Ivl::from(2.0) * Ivl::from(q) + Ivl::from(r);
                let v = Ivl::from(p) + s * (c1 + s * c2);
                let (lo, hi) = (p.min(q).min(r), p.max(q).max(r));
                if let (Some(xs), Some(ds)) = (x.get_mut(2 * k + i), d.get_mut(2 * k + i)) {
                    *xs = Ivl::new(v.lo.max(lo), v.hi.min(hi));
                    *ds = (c1 + Ivl::from(2.0) * s * c2) / dt;
                }
            }
        }
        (x, d)
    }

    /// Each rail as one cubic Bezier over the whole piece (the parabola raised a degree).
    #[must_use]
    pub fn cubic(&self) -> [[Point2; 4]; 2] {
        self.rails.map(|[a, m, b]| {
            let two_thirds = 2.0 / 3.0;
            [a, a + (m - a) * two_thirds, b + (m - b) * two_thirds, b]
        })
    }

    /// For a round, a certified upper bound, at every point of the piece, on the distance between the two
    /// offset points `f_k + r_k m_k` of its feet: the ball about their middle stands within
    /// half of it of tangent to each support. For a chamfer held from the edge no bound but
    /// the largest distance read at samples.
    #[must_use]
    pub const fn gap(&self) -> f64 {
        self.gap
    }

    /// The tolerance the piece was asked within ([`Blend::tangent_close`]'s `tol`): its gap
    /// is at most it, and the net run on over it stands within it of the true envelope (row
    /// PF5223).
    #[must_use]
    pub const fn tol(&self) -> f64 {
        self.tol
    }
}

impl Blend {
    /// The closing piece from the certified knot `from` to the spine parameter `t_end`,
    /// where the feet's parameters are `end` (the edge's end point on each support), proved
    /// to hold its balls within `tol / 2` of tangent to both supports ([`TangentClose`], the
    /// module docs of research 80 `BL52c`). Each rail is the parabola from the knot's feet,
    /// leaving them along the knot's derivative of the feet ([`RailKnot::velocity`]), to the
    /// end's (row PF5223). The end's feet are taken as they are given: `gap` bounds how far
    /// apart the two offset points stand, not where along the edge the feet are, so a foot
    /// moved here would not show in it (row PF6047). A foot read a rounding past the knot line
    /// it stands on is placed by the caller, who knows the end's point
    /// ([`Blend::end_on_line`]).
    ///
    /// # Errors
    ///
    /// [`RailError::Order`] where `t_end`, `end` or the knot's derivative is not finite, or
    /// `t_end` is the knot's; [`RailError::KnotLine`] where a cell of the piece cut [`CUTS`]
    /// times still leaves a NURBS support's home piece; [`RailError::Open`] where a cell cut
    /// as often still encloses an offset gap above `tol` (or none at all).
    pub fn tangent_close(
        &self,
        from: &RailKnot,
        t_end: f64,
        end: [Point2; 2],
        tol: f64,
    ) -> Result<TangentClose, RailError> {
        let t0 = from.t();
        let a = from.x();
        let [e0, e1] = end;
        let b = [e0.x, e0.y, e1.x, e1.y];
        let span = [t0.min(t_end), t0.max(t_end)];
        // the tangents' meeting point: half the run along the knot's derivative
        let dt = t_end - t0;
        let v = from.velocity();
        let m: [f64; 4] = core::array::from_fn(|i| at(a, i) + 0.5 * dt * at(v, i));
        if !(t_end.is_finite() && b.iter().chain(&m).all(|x| x.is_finite()) && t_end != t0) {
            return Err(RailError::Order { t: span });
        }
        if self.held_along() {
            return self.held_close(t0, t_end, [a, m, b], tol);
        }
        // the parabola `a + s c1 + s^2 c2` per unknown, its enclosures over `s` cut to the
        // hull of its controls: the exact point lies in it, so a run ending on a knot line (a
        // vertex on its support's seam, #31207) reads on its home piece up to the line, not a
        // rounding past it
        let c1: [Ivl; 4] =
            core::array::from_fn(|i| Ivl::from(2.0) * (Ivl::from(at(m, i)) - Ivl::from(at(a, i))));
        let c2: [Ivl; 4] = core::array::from_fn(|i| {
            Ivl::from(at(a, i)) - Ivl::from(2.0) * Ivl::from(at(m, i)) + Ivl::from(at(b, i))
        });
        let hull: [(f64, f64); 4] = core::array::from_fn(|i| {
            let (p, q, r) = (at(a, i), at(m, i), at(b, i));
            (p.min(q).min(r), p.max(q).max(r))
        });
        let along = |s: Ivl| -> [Ivl; 4] {
            core::array::from_fn(|i| {
                let (lo, hi) = hull.get(i).copied().unwrap_or((f64::NAN, f64::NAN));
                let (k1, k2) = (pick(&c1, i), pick(&c2, i));
                let x = Ivl::from(at(a, i)) + s * (k1 + s * k2);
                Ivl::new(x.lo.max(lo), x.hi.min(hi))
            })
        };
        let ts_of = |s: Ivl| {
            let x = Ivl::from(t0) + s * (Ivl::from(t_end) - Ivl::from(t0));
            Ivl::new(x.lo.max(span[0]), x.hi.min(span[1]))
        };
        let mut worst = 0.0_f64;
        let mut cells = vec![(0.0_f64, 1.0_f64, 0_u32)];
        while let Some((s0, s1, depth)) = cells.pop() {
            let s = Ivl::new(s0, s1);
            let ts = ts_of(s);
            let y = along(s);
            let sm = 0.5 * (s0 + s1);
            let mid = along(Ivl::from(sm));
            // the derivative along `s` over the cell: `c1 + 2 s c2`
            let d: [Ivl; 4] =
                core::array::from_fn(|i| pick(&c1, i) + Ivl::from(2.0) * s * pick(&c2, i));
            let steps = s - Ivl::from(sm);
            match station::gap_along(self, ts, y.map(Ivl::mid), mid, y, d, steps) {
                Ok(g) if g <= tol => worst = worst.max(g),
                _ if depth < CUTS => {
                    cells.push((sm, s1, depth + 1));
                    cells.push((s0, sm, depth + 1));
                }
                Err(Miss::KnotLine) => return Err(RailError::KnotLine { t: span }),
                Err(Miss::NoBox) => {
                    return Err(RailError::Open {
                        t: span,
                        gap: f64::INFINITY,
                    });
                }
                Ok(g) => return Err(RailError::Open { t: span, gap: g }),
            }
        }
        let point = |[u1, v1, u2, v2]: [f64; 4]| [Point2::new(u1, v1), Point2::new(u2, v2)];
        let ([a0, a1], [m0, m1], [b0, b1]) = (point(a), point(m), point(b));
        Ok(TangentClose {
            t: [t0, t_end],
            rails: [[a0, m0, b0], [a1, m1, b1]],
            gap: worst,
            tol,
        })
    }
}

impl Blend {
    /// The feet's parameters near an end where the faces turn tangent, at the spine parameter
    /// `t`, of a chamfer held from the edge that narrows into that end (row `PF1992`, ruling
    /// D75), by the narrowing's limit there: `end` are the end point's parameters on the
    /// supports. The seed of the first station away from the end.
    ///
    /// The station's equations hold at zero width too, at every parameter, so Newton started
    /// from the chord toward a far station's feet, held at their full size and so much narrower
    /// than the limit is wide, falls to that root. In the limit the two faces are their second
    /// fundamental forms `h_1`, `h_2` over the one tangent plane, alike along the edge. At `X`
    /// along the edge from the end and `e` across it the feet stand `d_1 w e` and `-d_2 w e`
    /// from the edge, and the chord touching face 1 at its foot gives
    ///
    /// `w (h_1 d_1^2 / 2 + h_1 d_1 d_2 + h_2 d_2^2 / 2) = -d_2 (b_1 - b_2)`
    ///
    /// with `h_k` the forms at `(e, e)` and `b_k` at `(X, e)`; touching face 2 the same with the
    /// two exchanged. The narrower of the two is the chamfer's, never more than its asked size.
    /// `None` for any other size, where a face has no curvature or normal at the end, or where
    /// the faces do not bend away from the chord: nothing narrows it there.
    #[must_use]
    pub fn narrowing_seed(&self, t_end: f64, end: [Point2; 2], t: f64) -> Option<[Point2; 2]> {
        let Size::Chords([d1, d2]) = self.size() else {
            return None;
        };
        let asked = [d1.mm(), d2.mm()];
        let [s1, s2] = self.supports();
        let [p1, p2] = end;
        let faces = [EndFace::at(s1, p1)?, EndFace::at(s2, p2)?];
        let point = |t: f64| self.spine().jet::<0>(t, scx_nurbs::Approach::Above).point;
        let along = point(t) - point(t_end);
        let [f1, f2] = &faces;
        let n = f1.normal;
        let along = along - n * along.dot(n);
        let across = n.cross(along).normalized()?.as_vec();
        // the way across on which face 1 stands on the chord's side of face 2
        let turn = f1.bend(along, across)? - f2.bend(along, across)?;
        let (across, turn) = if turn < 0.0 {
            (-across, -turn)
        } else {
            (across, turn)
        };
        let (h1, h2) = (f1.bend(across, across)?, f2.bend(across, across)?);
        let width = |[a, b]: [f64; 2], [ha, hb]: [f64; 2]| {
            let q = 0.5 * ha * a * a + ha * a * b + 0.5 * hb * b * b;
            let w = -b * turn / q;
            (w > 0.0 && w.is_finite()).then_some(w)
        };
        let [a, b] = asked;
        let w = match (width([a, b], [h1, h2]), width([b, a], [h2, h1])) {
            (Some(x), Some(y)) => x.min(y),
            (x, y) => x.or(y)?,
        };
        let w = w.min(1.0);
        Some([
            p1 + f1.toward(along + across * (a * w))?,
            p2 + f2.toward(along - across * (b * w))?,
        ])
    }
}

/// A support at an end where the two faces of the edge turn tangent
/// ([`Blend::narrowing_seed`]): its first two orders there, the normal toward the chamfer.
struct EndFace {
    su: Vec3,
    sv: Vec3,
    /// The second fundamental form on `su`, `sv`: at `(u, u)`, `(u, v)`, `(v, v)`.
    form: [f64; 3],
    normal: Vec3,
}

impl EndFace {
    fn at(support: &Support, uv: Point2) -> Option<Self> {
        let j = support
            .surface()
            .jet::<2>(uv, [scx_nurbs::Approach::Above; 2]);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let normal = su.cross(sv).normalized()?.as_vec() * support.side().sign();
        let form = [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?].map(|d| d.dot(normal));
        Some(Self {
            su,
            sv,
            form,
            normal,
        })
    }

    /// The step in the face's parameters whose image is `w`, a vector of its tangent plane.
    fn toward(&self, w: Vec3) -> Option<Vec2> {
        let (a, b, c) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let (x, y) = (w.dot(self.su), w.dot(self.sv));
        let det = a * c - b * b;
        let step = Vec2::new((x * c - y * b) / det, (y * a - x * b) / det);
        (step.x.is_finite() && step.y.is_finite()).then_some(step)
    }

    /// The second fundamental form at `(v, w)`.
    fn bend(&self, v: Vec3, w: Vec3) -> Option<f64> {
        let (p, q) = (self.toward(v)?, self.toward(w)?);
        let [uu, uv, vv] = self.form;
        Some(uu * p.x * q.x + uv * (p.x * q.y + p.y * q.x) + vv * p.y * q.y)
    }
}

/// How many parts [`Blend::held_close`] reads a closing piece in.
const HELD_NODES: u32 = 16;

impl Blend {
    /// [`Blend::tangent_close`] for a chamfer held from the edge on a bending face (row
    /// `PF5703`): such a run is traced sampled in every mode (`Owed::ChamferAlong`, its held
    /// lengths read in `f64`), and its station names no offset points whose distance the
    /// certified piece bounds (a chord reads only its feet, both offset points the spine's).
    /// So the piece is read as its stations are solved: at each of the [`HELD_NODES`] - 1
    /// inner nodes of the parabola (`a`, `m`, `b`: the knot's feet, the tangents' meeting
    /// point, the end's feet) the station there by Newton from the parabola's feet, and the
    /// piece's `gap` is the farthest either foot stands from its station's. The held chamfer
    /// limited by the wedge (Brett's ruling D75) closes to its tangent end linearly in the
    /// spine, so the parabola's own error falls as the cube of the run (3.6e-7 a run of
    /// 0.0114 of the inner elbow half's angle at 0.5, 1.8e-9 at 0.00195).
    /// `// perf:` `HELD_NODES - 1` station solves per piece tried.
    ///
    /// # Errors
    ///
    /// [`RailError::Open`] where a station is not solved (gap infinite) or the gap is above
    /// `tol`.
    fn held_close(
        &self,
        t0: f64,
        t_end: f64,
        [a, m, b]: [[f64; 4]; 3],
        tol: f64,
    ) -> Result<TangentClose, RailError> {
        let span = [t0.min(t_end), t0.max(t_end)];
        let point = |[u1, v1, u2, v2]: [f64; 4]| [Point2::new(u1, v1), Point2::new(u2, v2)];
        let mut worst = 0.0_f64;
        for k in 1..HELD_NODES {
            let s = f64::from(k) / f64::from(HELD_NODES);
            let x: [f64; 4] = core::array::from_fn(|i| {
                (1.0 - s) * (1.0 - s) * at(a, i) + 2.0 * s * (1.0 - s) * at(m, i) + s * s * at(b, i)
            });
            let t = t0 + s * (t_end - t0);
            let open = RailError::Open {
                t: span,
                gap: f64::INFINITY,
            };
            let near = station::feet_from(self, t, x).map_err(|_| open)?;
            for ((support, uv), foot) in self.supports().iter().zip(point(x)).zip(near.feet) {
                let on = support
                    .surface()
                    .jet::<0>(uv, [scx_nurbs::Approach::Above; 2])
                    .get(0, 0)
                    .ok_or(open)?;
                worst = farther(worst, (foot - (Point3::ORIGIN + on)).length()).ok_or(open)?;
            }
        }
        if worst > tol {
            return Err(RailError::Open {
                t: span,
                gap: worst,
            });
        }
        let ([a0, a1], [m0, m1], [b0, b1]) = (point(a), point(m), point(b));
        Ok(TangentClose {
            t: [t0, t_end],
            rails: [[a0, m0, b0], [a1, m1, b1]],
            gap: worst,
            tol,
        })
    }
}

/// The larger of `most` and the distance `d`; `None` where `d` is no finite number, which a
/// maximum would pass over.
fn farther(most: f64, d: f64) -> Option<f64> {
    d.is_finite().then(|| most.max(d))
}

fn at(v: [f64; 4], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

fn at2(v: [f64; 2], i: usize) -> f64 {
    v.get(i).copied().unwrap_or(f64::NAN)
}

fn pick(v: &[Ivl; 4], i: usize) -> Ivl {
    v.get(i).copied().unwrap_or_else(Ivl::whole)
}

#[cfg(test)]
mod tests;
