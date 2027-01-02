// Written for solidcorex. Apache-2.0.
//! The implicit forms of the analytic kinds (research 73 §4.5, row `SM6a`), and the field
//! `g = f(x)` of one of them over another surface's [`Net`].
//!
//! Each kind is `O + a X + b Y + c Z` for a canonical shape in `(a, b, c)`, its frame's axes
//! `X`, `Y` and `Z` (with `Z` its frame's z times its sense, as the kinds place points). In
//! the local coordinates `y = M (x - O)`, `M` the matrix of rows `X`, `Y`, `Z`:
//!
//! | kind | `f0(y)` | degree |
//! |---|---|---|
//! | plane | `y3` | 1 |
//! | cylinder | `y1^2 + y2^2 - r^2` | 2 |
//! | cone | `y1^2 + y2^2 - (r + k y3)^2`, `k = tan(half_angle)` (the kind's stored slope) | 2 |
//! | sphere | `abs(y)^2 - r^2` | 2 |
//! | torus | `(abs(y)^2 + R^2 - r^2)^2 - 4 R^2 (y1^2 + y2^2)` | 4 |
//!
//! Over a net `x = H / W`, the field is the polynomial `G = W^k f0(M (H - O W) / W)`, of
//! degree `k` times the net's in each parameter, built in [`Bounded`] arithmetic so its
//! coefficients carry a bound of their distance from the exact ones.
//!
//! The axes are unit and orthogonal only to rounding, so `M` is not exactly orthonormal and
//! the zero set of `f_used(x) = f0(M (x - O))` is not exactly the kind's surface. With
//! `eta = |M M^T - I|` (the largest entry, enclosed), the two lie within [`Implicit::shift`]
//! of each other in space ([`Implicit::shift`] has the argument).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::certified::gamma;
use scx_num::eft;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::{Ivl, cmax};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::algebraic::{Fitted, PROOF};
use super::axial::Axial;
use super::difference::{Difference, SpindlePair};
use super::net::{Held, Net, scale_inexact, up};

/// The canonical shape, in local coordinates.
#[derive(Clone, Debug, PartialEq)]
enum Shape {
    Plane,
    Cylinder {
        r: f64,
    },
    Cone {
        r: f64,
        k: f64,
    },
    Sphere {
        r: f64,
    },
    Torus {
        big: f64,
        small: f64,
    },
    /// A form fitted to a NURBS patch (row PT600), in coordinates `y / length` (the frame
    /// is the world's, moved to the fit's centre); `shift` is the distance its zero set is
    /// taken to lie within of the patch, sampled (`Owed::FittedForm`).
    Fitted {
        form: Arc<Fitted>,
        shift: f64,
    },
    /// The difference of two spindle tori's forms over the first ([`Difference`], rows PF7135,
    /// PF7136), whose zeros on the first are the second's; the frame is the world's, moved
    /// to the first's centre, and the form's `slack` is how far the net side may lie from
    /// the first.
    Difference(Arc<Difference>),
}

/// The implicit form of an analytic surface: a canonical shape in the kind's frame (module
/// docs). [`Implicit::value`] and [`Implicit::grad`] enclose `f_used` and its gradient over a
/// box in space; its zero set lies within [`Implicit::shift`] of the kind's surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Implicit {
    origin: [f64; 3],
    /// The rows `X`, `Y`, `Z` of `M`.
    rows: [[f64; 3]; 3],
    shape: Shape,
    /// `|M M^T - I|`, the largest entry, an upper bound.
    eta: f64,
    /// How far the surface the form stands for may lie from the form's zero set, proved: a
    /// planar NURBS patch's control points' distance from its plane ([`Implicit::planar`],
    /// row PF2068); 0 for the analytic kinds.
    slack: f64,
    /// Whether the patch is a plane only by what its points' rounding can add, not by its shape
    /// alone ([`Implicit::planar`], row PF7345).
    by_rounding: bool,
}

impl Implicit {
    /// The form as an [`Axial`]: a cylinder or cone about its frame's sensed z row, a sphere
    /// about its origin; `None` for a plane, a torus or a fitted form.
    #[must_use]
    pub fn axial(&self) -> Option<Axial> {
        let [ox, oy, oz] = self.origin;
        let [zx, zy, zz] = self.rows[2];
        let (origin, axis) = (Vec3::new(ox, oy, oz), Vec3::new(zx, zy, zz));
        match &self.shape {
            &Shape::Cylinder { r } => Some(Axial::Cone {
                origin,
                axis,
                radius: r,
                slope: 0.0,
            }),
            &Shape::Cone { r, k } => Some(Axial::Cone {
                origin,
                axis,
                radius: r,
                slope: k,
            }),
            &Shape::Sphere { r } => Some(Axial::Sphere {
                centre: origin,
                radius: r,
            }),
            Shape::Plane | Shape::Torus { .. } | Shape::Fitted { .. } | Shape::Difference(_) => {
                None
            }
        }
    }
}

/// The most cells [`leans_under`] reads: a bound on the work, not a tolerance. A patch not
/// decided within them is not taken as planar.
const LEAN_CELLS: usize = 256;

/// The most control points [`Implicit::planar_paid`] reads between two asks of its `pay`.
const BLOCK: usize = 256;

/// Whether every normal of `s` over `e` is proved within 45 degrees of the third axis of
/// `axes`, on one side of the plane of the other two: with the partials read along the axes,
/// `S_u = (a, b, p)` and `S_v = (c, d, q)`, the normal's part along the third is `a d - b c`
/// and the rest at most `|p| |(c, d)| + |q| |(a, b)|`. Each is enclosed over the patch
/// ([`Surface::along_form`], the surface's own partials, not the clipped net's differences,
/// which are rounding on a strip a few ulps wide), and over quarters where that does not
/// settle a cell.
///
/// `pay` is asked before each cell is read.
///
/// # Errors
///
/// `pay`'s, at once.
fn leans_under<E>(
    s: &Surface,
    e: Extent2d,
    axes: [Vec3; 3],
    pay: &mut dyn FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    let mut up = None;
    let mut read = 0;
    let mut cells = vec![e];
    while let Some(cell) = cells.pop() {
        read += 1;
        if read > LEAN_CELLS {
            return Ok(false);
        }
        pay()?;
        let Some(form) = s.along_form(cell) else {
            return Ok(false);
        };
        let [Some(x), Some(y), Some(z)] = axes.map(|d| form.along(d)) else {
            return Ok(false);
        };
        let j = x.du * y.dv - y.du * x.dv;
        let size = |p: Ivl, q: Ivl| (p * p + q * q).sqrt();
        let lean =
            Ivl::from(z.du.mag()) * size(x.dv, y.dv) + Ivl::from(z.dv.mag()) * size(x.du, y.du);
        let least = j.lo.max(-j.hi);
        if least > 0.0 && lean.hi <= least {
            if *up.get_or_insert(j.lo > 0.0) != (j.lo > 0.0) {
                return Ok(false);
            }
            continue;
        }
        let (u, v) = (
            0.5 * (cell.x_min() + cell.x_max()),
            0.5 * (cell.y_min() + cell.y_max()),
        );
        let (us, vs) = (
            [cell.x_min(), u, cell.x_max()],
            [cell.y_min(), v, cell.y_max()],
        );
        for us in us.windows(2) {
            for vs in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (us, vs) else {
                    return Ok(false);
                };
                let Some(part) =
                    Extent2d::from_bounds(u0, v0, u1, v1).filter(|_| u0 < u1 && v0 < v1)
                else {
                    return Ok(false);
                };
                cells.push(part);
            }
        }
    }
    Ok(true)
}

/// The last of `points` whose `size` no other exceeds, `pay` asked before each [`BLOCK`] of them.
fn farthest<E>(
    points: &[Vec3],
    size: impl Fn(Vec3) -> f64,
    pay: &mut dyn FnMut(u64) -> Result<(), E>,
) -> Result<Option<Vec3>, E> {
    let mut most: Option<(f64, Vec3)> = None;
    for block in points.chunks(BLOCK) {
        pay(block.len() as u64)?;
        for &p in block {
            let d = size(p);
            if most.is_none_or(|(m, _)| m.total_cmp(&d).is_le()) {
                most = Some((d, p));
            }
        }
    }
    Ok(most.map(|(_, p)| p))
}

impl Implicit {
    /// The form of an analytic kind; `None` for a NURBS surface (no form is proved for one)
    /// or a frame too far from orthonormal for [`Self::shift`]'s bound (`eta` above
    /// `1e-6`, which no frame the kinds build reaches).
    #[must_use]
    pub fn of(s: &Surface) -> Option<Self> {
        let (frame, sign, shape) = match s {
            Surface::Plane(p) => (p.frame(), 1.0, Shape::Plane),
            Surface::Cylinder(c) => (
                c.frame(),
                c.sense().sign(),
                Shape::Cylinder { r: c.radius().mm() },
            ),
            Surface::Cone(c) => (
                c.frame(),
                c.sense().sign(),
                Shape::Cone {
                    r: c.radius().mm(),
                    k: fmath::tan(c.half_angle()),
                },
            ),
            Surface::Sphere(c) => (
                c.frame(),
                c.sense().sign(),
                Shape::Sphere { r: c.radius().mm() },
            ),
            Surface::Torus(t) => (
                t.frame(),
                t.sense().sign(),
                Shape::Torus {
                    big: t.major().mm(),
                    small: t.minor().mm(),
                },
            ),
            _ => return None,
        };
        let o = frame.origin();
        let (x, y, z) = (*frame.x(), *frame.y(), *frame.z() * sign);
        let rows = [[x.x, x.y, x.z], [y.x, y.y, y.z], [z.x, z.y, z.z]];
        let mut eta = 0.0_f64;
        for (i, a) in rows.iter().enumerate() {
            for (j, b) in rows.iter().enumerate() {
                let d = a.iter().zip(b).fold(Ivl::from(0.0), |s, (p, q)| {
                    s + Ivl::from(*p) * Ivl::from(*q)
                });
                let d = if i == j { d - Ivl::from(1.0) } else { d };
                eta = eta.max(d.mag());
            }
        }
        (eta <= 1e-6).then_some(Self {
            origin: [o.x, o.y, o.z],
            rows,
            shape,
            eta,
            slack: 0.0,
            by_rounding: false,
        })
    }

    /// The plane of a NURBS patch over `e` whose control points all lie in one plane, to the
    /// pin's fit check (row PF2068): the pin fits a degree-1 form to every pair of NURBS
    /// patches up front (`patches::algebraic`, taken at a residual within [`PROOF`] of the
    /// patch's scale), which scx takes only on the Sampled tier (`Owed::FittedForm`). A plane
    /// is proved here instead: every weight is positive and finite (else `None`, up front),
    /// so each point of the patch is a convex combination of its control points, and lies no
    /// farther from the plane than the farthest of them; that distance, enclosed, is the
    /// form's [`slack`](Self::shift). The plane passes through the control points' centre,
    /// spanned by the one farthest from it and the one farthest off that line.
    ///
    /// The distance is held to [`PROOF`] of the patch's size and what the rounding of its
    /// clipped points can add ([`Net::delta`], row PF7345), so a flat sheet is one in a window
    /// of any size, wherever it stands. That says which patches are taken. The slack carried is a
    /// bound of the surface's own distance from the plane, read of its stored numbers over the
    /// window ([`Held`]): the clipped points are another net's, by what cancelled in the clip, and
    /// a patch whose bound is past what an unclipped net of its size rounds to is not taken.
    ///
    /// `None` too for a patch with a side collapsed to a point (the field path finds a field
    /// side's pole from its period, which a NURBS patch has not: `algebraic::wraps`), and
    /// where the control points span no plane.
    ///
    /// `None` as well unless every normal of the patch is proved nearer the plane's normal than
    /// the plane ([`leans_under`], row PF6943). Points near a plane say where the patch lies,
    /// not which way it faces: a wall's strip a few ulps wide is a planar curve, and the plane
    /// holding it stands across the wall. That form's zero set leaves the wall at once, and a
    /// branch traced on it carried a bound of 6e-7 mm at 0.07 mm from the wall. With the
    /// normals bounded so, where a point of the plane has its nearest point of the patch inside
    /// the patch, the step between them is along the patch's normal there, and its part along
    /// the plane's normal is at most the slack: the point lies within `slack / cos 45`, under
    /// `1.5 slack`, of the patch.
    ///
    /// Taken up front as the field side's form for a pair of NURBS patches
    /// (the field path's `field_side`, row PF2114), whose answer on it owes nothing; and by a blend rail's crossing of a flat NURBS face across a boundary edge,
    /// and its fence there (row PF4778: a plane's NURBS twin is crossed as the plane is).
    #[must_use]
    pub fn planar(s: &Surface, e: &Extent2d) -> Option<Self> {
        let read = Self::planar_paid(s, e, &mut |_| Ok::<_, core::convert::Infallible>(()));
        match read {
            Ok(form) => form,
            Err(never) => match never {},
        }
    }

    /// [`Self::planar`] for a caller that pays for the read or may stop it: `pay` is asked for the
    /// control points of each walk over the net before they are read, by blocks of a few hundred,
    /// by the patch and by the cell. Only the net's copy over `e`, and the one more where its
    /// rounding has to be read, are each paid whole.
    ///
    /// # Errors
    ///
    /// `pay`'s, at once.
    pub fn planar_paid<E>(
        s: &Surface,
        e: &Extent2d,
        pay: &mut dyn FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let Surface::Nurbs(own) = s else {
            return Ok(None);
        };
        let all = own.points().points().len() as u64;
        pay(all)?;
        let Ok(n) = s.to_nurbs(e) else {
            return Ok(None);
        };
        if let Some(w) = n.weights() {
            for block in w.points().chunks(BLOCK) {
                pay(block.len() as u64)?;
                if !block.iter().all(|&w| w.is_finite() && w > 0.0) {
                    return Ok(None);
                }
            }
        }
        let mut points: Vec<Vec3> = Vec::with_capacity(n.points().points().len());
        for block in n.points().points().chunks(BLOCK) {
            pay(block.len() as u64)?;
            for p in block {
                let p = Vec3::new(p[0], p[1], p[2]);
                if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
                    return Ok(None);
                }
                points.push(p);
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let count = points.len() as f64;
        let mut centre = Vec3::new(0.0, 0.0, 0.0);
        for block in points.chunks(BLOCK) {
            pay(block.len() as u64)?;
            centre = block.iter().fold(centre, |c, p| c + *p / count);
        }
        let Some(a) = farthest(&points, |p| (p - centre).length(), pay)?.map(|p| p - centre) else {
            return Ok(None);
        };
        let length = a.length();
        if !(length.is_finite() && length > 0.0) {
            return Ok(None);
        }
        let b = farthest(&points, |p| a.cross(p - centre).length(), pay)?.map(|p| p - centre);
        let axes = b.and_then(|b| {
            let z = a.cross(b).normalized()?.as_vec();
            let x = a.normalized()?.as_vec();
            let y = z.cross(x).normalized()?.as_vec();
            Some((y.cross(z), y, z))
        });
        let Some((x, y, z)) = axes else {
            return Ok(None);
        };
        let rows = [[x.x, x.y, x.z], [y.x, y.y, y.z], [z.x, z.y, z.z]];
        let mut eta = 0.0_f64;
        for (i, r) in rows.iter().enumerate() {
            for (j, q) in rows.iter().enumerate() {
                let d = r.iter().zip(q).fold(Ivl::from(0.0), |s, (p, q)| {
                    s + Ivl::from(*p) * Ivl::from(*q)
                });
                let d = if i == j { d - Ivl::from(1.0) } else { d };
                eta = eta.max(d.mag());
            }
        }
        // The distance of each control point from the zero set of `z . (x - centre)`: that
        // value over `|z|`, at least `1 - eta`.
        let zi = [Ivl::from(z.x), Ivl::from(z.y), Ivl::from(z.z)];
        let mut off = 0.0_f64;
        for block in points.chunks(BLOCK) {
            pay(block.len() as u64)?;
            for p in block {
                let d = zi[0] * (Ivl::from(p.x) - Ivl::from(centre.x))
                    + zi[1] * (Ivl::from(p.y) - Ivl::from(centre.y))
                    + zi[2] * (Ivl::from(p.z) - Ivl::from(centre.z));
                off = cmax(off, d.mag());
            }
        }
        let norm = Ivl::from(1.0) - Ivl::from(eta);
        let slack = (Ivl::from(off) / norm).hi;
        // Beside the patch's own size, what the rounding of its clipped points can add (row
        // PF7345): on a window a few 1e-6 mm wide 100 mm out, the last places of the points
        // stand past `PROOF` of the window, and a flat sheet was not taken as one.
        // perf: one net more for a patch past `PROOF` of its size.
        let by_shape = slack <= PROOF * length;
        if !(slack.is_finite() && norm.lo > 0.0 && eta <= 1e-6) {
            return Ok(None);
        }
        if !by_shape {
            pay(all)?;
            if !Net::of(s, e).is_some_and(|net| slack <= PROOF * length + net.delta) {
                return Ok(None);
            }
        }
        // The surface's own distance: over a patch, no more than the most of `z . (H - c W) / W`
        // over its coefficients. Never read from the clipped points, which round apart from it.
        // perf: one more reading of the window's spans for a patch taken as a plane.
        let c = [centre.x, centre.y, centre.z].map(Ivl::from);
        let (mut own_off, mut far, mut lean) = (0.0_f64, 0.0_f64, 1.0_f64);
        let Some(patches) = Held::over_paid(own, e, pay)? else {
            return Ok(None);
        };
        for held in patches {
            pay(held.net.len() as u64)?;
            for (h, w) in &held.net {
                let d = h
                    .iter()
                    .zip(&c)
                    .zip(&zi)
                    .fold(Ivl::from(0.0), |s, ((h, c), z)| s + *z * (*h - *c * *w));
                own_off = cmax(own_off, (d / *w).mag());
                far = h.iter().fold(far, |m, h| cmax(m, (*h / *w).mag()));
                lean = cmax(lean, cmax(w.hi, 1.0 / w.lo));
            }
        }
        let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        let rounds = up(gamma(64 + 16 * (p + q)) * far * lean * lean);
        let own_slack = (Ivl::from(own_off) / norm).hi;
        let room = PROOF * length + rounds;
        if !own_slack.is_finite() || !room.is_finite() || own_slack > room {
            return Ok(None);
        }
        let slack = cmax(slack, own_slack);
        if !leans_under(s, *e, [x, y, z], &mut || pay(all))? || super::algebraic::wraps(s, e, slack)
        {
            return Ok(None);
        }
        Ok(Some(Self {
            origin: [centre.x, centre.y, centre.z],
            rows,
            shape: Shape::Plane,
            eta,
            slack,
            by_rounding: !by_shape,
        }))
    }

    /// Whether the form is the plane of a patch so small that only the rounding of its points keeps
    /// it from being one by its shape ([`Self::planar`]).
    pub(super) const fn by_rounding(&self) -> bool {
        self.by_rounding
    }

    /// A plane form's plane, a point of it and its unit normal (the frame's third row), with
    /// the distance within which its zero set holds the surface (the plane's
    /// [`Self::shift`]); `None` for any other kind.
    #[must_use]
    pub fn plane(&self) -> Option<(Point3, Vec3, f64)> {
        let Shape::Plane = self.shape else {
            return None;
        };
        let (o, [.., z]) = (self.origin, self.rows);
        Some((
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            self.shift(0.0),
        ))
    }

    /// The form `form` fitted to `s` over `e` (row PT600): its zero set lies
    /// within a sampled distance of the patch (the patch's largest `|F|` the fit met over the
    /// least `|grad F|` at a 9 by 9 grid of the patch's points), which [`Self::shift`] adds.
    /// Only the Sampled tier takes it (`Owed::FittedForm`).
    pub(crate) fn fitted(form: Fitted, s: &Surface, e: &Extent2d) -> Option<Self> {
        let mut least = f64::INFINITY;
        let mut size = 0.0_f64;
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    e.x_min() + (e.x_max() - e.x_min()) * f64::from(i) / 8.0,
                    e.y_min() + (e.y_max() - e.y_min()) * f64::from(j) / 8.0,
                );
                let p = s.point(uv);
                let (f, g, terms) = form.value([p.x, p.y, p.z]);
                least = least.min(g);
                size = size.max(terms).max(f.abs());
            }
        }
        let shift = form.residual * size / least;
        let center = form.center;
        (shift.is_finite() && least > 0.0).then(|| Self {
            origin: center,
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shape: Shape::Fitted {
                form: Arc::new(form),
                shift,
            },
            eta: 0.0,
            slack: 0.0,
            by_rounding: false,
        })
    }

    /// The difference of `pair`'s two forms, the net side's torus its first: the form of the
    /// crossing over that side ([`Difference`]). `None` where there is none: one torus twice.
    pub(crate) fn difference(pair: &SpindlePair) -> Option<Self> {
        let form = Difference::with_nodes(pair)?;
        let (origin, off) = pair.centre();
        let slack = up(form.net_off() + off);
        Some(Self {
            origin,
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shape: Shape::Difference(Arc::new(form)),
            eta: 0.0,
            slack,
            by_rounding: false,
        })
    }

    /// How far the surface the form stands for may lie from its zero set.
    pub(super) const fn slack(&self) -> f64 {
        self.slack
    }

    /// The place in the world the form's own coordinates are read from.
    pub(super) const fn origin(&self) -> [f64; 3] {
        self.origin
    }

    /// The difference form this is, if it is one.
    pub(super) fn divided(&self) -> Option<&Difference> {
        match &self.shape {
            Shape::Difference(d) => Some(d),
            _ => None,
        }
    }

    /// The degree `k` of the form: 1 for a plane, 2 for a quadric, 4 for a torus, the fit's
    /// for a fitted one.
    pub(crate) fn degree(&self) -> usize {
        match &self.shape {
            Shape::Plane => 1,
            Shape::Cylinder { .. } | Shape::Cone { .. } | Shape::Sphere { .. } => 2,
            Shape::Torus { .. } => 4,
            Shape::Fitted { form, .. } => form.degree,
            Shape::Difference(_) => Difference::DEGREE,
        }
    }

    /// The field `G = W^k f0(M (H - O W) / W)` over `net`, with its rounding bound (module
    /// docs). `None` when a degree passes the Bernstein limit or a value is not finite.
    pub(crate) fn field(&self, net: &Net) -> Option<Bounded> {
        let w = Bounded::exact(net.w.clone());
        let mut d = Vec::with_capacity(3);
        for (h, o) in net.h.iter().zip(self.origin) {
            d.push(Bounded::exact(h.clone()).add_scaled(&w, -o).ok()?);
        }
        let [d0, d1, d2] = <[Bounded; 3]>::try_from(d).ok()?;
        let local = |m: &[f64; 3]| -> Option<Bounded> {
            let [a, b, c] = *m;
            d0.scale(a).add_scaled(&d1, b).ok()?.add_scaled(&d2, c).ok()
        };
        let [mx, my, mz] = &self.rows;
        let (lx, ly, lz) = (local(mx)?, local(my)?, local(mz)?);
        let sq = |b: &Bounded| b.mul(b).ok();
        let radial = || sq(&lx)?.add(&sq(&ly)?).ok();
        let g = match &self.shape {
            Shape::Plane => lz,
            &Shape::Cylinder { r } => {
                let r2 = r * r;
                radial()?
                    .sub(&scale_inexact(&sq(&w)?, r2, gamma(1) * r2))
                    .ok()?
            }
            &Shape::Cone { r, k } => {
                let rho = w.scale(r).add_scaled(&lz, k).ok()?;
                radial()?.sub(&sq(&rho)?).ok()?
            }
            &Shape::Sphere { r } => {
                let r2 = r * r;
                radial()?
                    .add(&sq(&lz)?)
                    .ok()?
                    .sub(&scale_inexact(&sq(&w)?, r2, gamma(1) * r2))
                    .ok()?
            }
            &Shape::Torus { big, small } => {
                let w2 = sq(&w)?;
                let c = big * big - small * small;
                let c_err = gamma(2) * (big * big + small * small);
                let rad = radial()?;
                let s = rad
                    .add(&sq(&lz)?)
                    .ok()?
                    .add(&scale_inexact(&w2, c, c_err))
                    .ok()?;
                let four = 4.0 * big * big;
                let t = scale_inexact(&rad.mul(&w2).ok()?, four, gamma(1) * four);
                sq(&s)?.sub(&t).ok()?
            }
            Shape::Fitted { form, .. } => composed(form, [&lx, &ly, &lz, &w])?,
            Shape::Difference(d) => {
                let centre = [(); 3].map(|()| Expansion::default());
                d.about(&[lx, ly, lz], &w, &centre)?
            }
        };
        g.is_finite().then_some(g)
    }

    /// A bound of the exact coefficients of a plane's [`Self::field`] over `net` along the
    /// net's edge `k` (`s = 0`, `s = 1`, `t = 0`, `t = 1`, a cell's numbering), rounded up
    /// (row PF1858): each is `Z . (H - O W)` at one control point of that edge, summed
    /// exactly ([`Expansion`]), so it carries none of the field's rounding, which is of the
    /// size of the net's coordinates. Where the edge lies in the plane it is the net's own
    /// distance from the plane there (0 where its control points lie on it exactly).
    /// `None` for a form other than a plane, or a value not finite.
    pub(crate) fn plane_edge(&self, net: &Net, k: usize) -> Option<f64> {
        if self.shape != Shape::Plane || k > 3 {
            return None;
        }
        let (du, dv) = net.w.degrees();
        if net.h.iter().any(|h| h.degrees() != (du, dv)) {
            return None;
        }
        let at = |i: usize, j: usize| i * (dv + 1) + j;
        let index: Vec<usize> = match k {
            0 => (0..=dv).map(|j| at(0, j)).collect(),
            1 => (0..=dv).map(|j| at(du, j)).collect(),
            2 => (0..=du).map(|i| at(i, 0)).collect(),
            _ => (0..=du).map(|i| at(i, dv)).collect(),
        };
        let z = self.rows[2];
        let mut most = 0.0_f64;
        for x in index {
            let w = Expansion::of(*net.w.coefficients().get(x)?);
            let mut s = Expansion::default();
            for ((h, o), a) in net.h.iter().zip(self.origin).zip(z) {
                let d = Expansion::of(*h.coefficients().get(x)?).sub(&Expansion::of(o).mul(&w));
                s = s.add(&d.mul(&Expansion::of(a)));
            }
            // The double nearest the exact value, to a few units in its last place.
            let v = s.quotient(&Expansion::of(1.0)).abs();
            most = most.max(up(v * (1.0 + gamma(4))));
        }
        most.is_finite().then_some(most)
    }

    /// The field of [`Self::field`] over `net`, expanded about the point `p` (row `PF2043`):
    /// with `c = M (p - O)` and `Z = M (H - p W)`, so that `y W = c W + Z` exactly,
    ///
    /// `G = sum_j W^(k-j) T_j(Z)`, `T_j` the `j`-th Taylor term of `f0` at `c`.
    ///
    /// It is the same polynomial as [`Self::field`]'s, but its rounding is of the size of
    /// its own coefficients, not the form's: [`Self::field`] cancels terms of the size of
    /// `r^2` (a sphere's `|y|^2 - r^2 W^2`), whose rounding at the tangent node of a sphere
    /// and a cylinder (Viviani's curve) spans 2.7e-6 about the node (research 73 §26.2
    /// decision 7). Here `H - p W` is one fused multiply-add per coefficient, small where
    /// the net lies near `p`, and the Taylor coefficients at `c` (`f0(c)`, its gradient and
    /// the higher terms') are computed exactly ([`Expansion`]) and each enclosed to a few
    /// units in its last place. `None` for a fitted form, past the Bernstein limit or where
    /// a value is not finite.
    pub(crate) fn field_about(&self, net: &Net, p: [f64; 3]) -> Option<Bounded> {
        let w = Bounded::exact(net.w.clone());
        let (du, dv) = net.w.degrees();
        let mut d = Vec::with_capacity(3);
        for (h, o) in net.h.iter().zip(p) {
            if h.degrees() != (du, dv) {
                return None;
            }
            let c: Vec<f64> = h
                .coefficients()
                .iter()
                .zip(net.w.coefficients())
                .map(|(x, w)| eft::fma(-o, *w, *x))
                .collect();
            let f = Bernstein2::new(du, dv, c).ok()?;
            let err = up(gamma(1) * f.max_abs_coefficient());
            d.push(Bounded { f, err });
        }
        let [d0, d1, d2] = <[Bounded; 3]>::try_from(d).ok()?;
        let local = |m: &[f64; 3]| -> Option<Bounded> {
            let [a, b, c] = *m;
            d0.scale(a).add_scaled(&d1, b).ok()?.add_scaled(&d2, c).ok()
        };
        let [mx, my, mz] = &self.rows;
        let z = [local(mx)?, local(my)?, local(mz)?];
        // `c = M (p - O)`, exactly.
        let c = self.rows.map(|m| {
            m.iter()
                .zip(p.iter().zip(self.origin))
                .fold(Expansion::default(), |s, (a, (x, o))| {
                    s.add(&Expansion::difference(*x, o).mul(&Expansion::of(*a)))
                })
        });
        if let Shape::Difference(d) = &self.shape {
            return d.about(&z, &w, &c);
        }
        let k = self.degree();
        let mut wp = vec![Bounded::exact(Bernstein2::constant(1.0)), w.clone()];
        for _ in 2..=k {
            let next = wp.last()?.mul(&w).ok()?;
            wp.push(next);
        }
        let power = |j: usize| wp.get(j);
        let sq = |b: &Bounded| b.mul(b).ok();
        let sum = |terms: &[Bounded]| -> Option<Bounded> {
            let (first, rest) = terms.split_first()?;
            rest.iter().try_fold(first.clone(), |s, t| s.add(t).ok())
        };
        // `sum_i x_i Z_i` for exact `x_i`.
        let dot = |x: &[Expansion; 3]| -> Option<Bounded> {
            let [a, b, e] = x;
            let [z1, z2, z3] = &z;
            sum(&[times(z1, a)?, times(z2, b)?, times(z3, e)?])
        };
        let [z1, z2, z3] = &z;
        let radial = || sq(z1)?.add(&sq(z2)?).ok();
        let ex = Expansion::of;
        let two = ex(2.0);
        let [c1, c2, c3] = &c;
        let c_radial = c1.mul(c1).add(&c2.mul(c2));
        // `f0(c)`, `grad f0(c)` and the term of order 2 and up.
        let (f0, grad, higher) = match &self.shape {
            Shape::Plane => (c3.clone(), [ex(0.0), ex(0.0), ex(1.0)], None),
            &Shape::Cylinder { r } => (
                c_radial.sub(&ex(r).mul(&ex(r))),
                [two.mul(c1), two.mul(c2), ex(0.0)],
                Some(radial()?),
            ),
            &Shape::Sphere { r } => (
                c_radial.add(&c3.mul(c3)).sub(&ex(r).mul(&ex(r))),
                [two.mul(c1), two.mul(c2), two.mul(c3)],
                Some(radial()?.add(&sq(z3)?).ok()?),
            ),
            &Shape::Cone { r, k: slope } => {
                let rho = ex(r).add(&ex(slope).mul(c3));
                let k2 = ex(slope).mul(&ex(slope));
                let quad = radial()?.sub(&times(&sq(z3)?, &k2)?).ok()?;
                (
                    c_radial.sub(&rho.mul(&rho)),
                    [
                        two.mul(c1),
                        two.mul(c2),
                        two.mul(&ex(slope)).mul(&rho).neg(),
                    ],
                    Some(quad),
                )
            }
            &Shape::Torus { big, small } => {
                // f0 = s^2 - 4 R^2 rho, s = |y|^2 + R^2 - r^2, rho = y1^2 + y2^2; at y = c + z,
                // s = s_c + 2 c.z + |z|^2: the terms of order 2, 3 and 4 in z.
                let r2 = ex(big).mul(&ex(big));
                let s_c = c_radial
                    .add(&c3.mul(c3))
                    .add(&r2)
                    .sub(&ex(small).mul(&ex(small)));
                let four_r2 = ex(4.0).mul(&r2);
                let four_s = ex(4.0).mul(&s_c);
                let eight_r2 = ex(8.0).mul(&r2);
                let grad = [
                    four_s.mul(c1).sub(&eight_r2.mul(c1)),
                    four_s.mul(c2).sub(&eight_r2.mul(c2)),
                    four_s.mul(c3),
                ];
                let cz = dot(&c)?;
                let zz = radial()?.add(&sq(z3)?).ok()?;
                let order2 = sum(&[
                    times(&zz, &two.mul(&s_c))?,
                    sq(&cz)?.scale(4.0),
                    times(&radial()?, &four_r2.neg())?,
                ])?
                .mul(power(2)?)
                .ok()?;
                let order3 = cz.mul(&zz).ok()?.scale(4.0).mul(power(1)?).ok()?;
                let order4 = sq(&zz)?;
                let f0 = s_c.mul(&s_c).sub(&four_r2.mul(&c_radial));
                (f0, grad, Some(sum(&[order2, order3, order4])?))
            }
            Shape::Fitted { .. } | Shape::Difference(_) => return None,
        };
        let order0 = times(power(k)?, &f0)?;
        let order1 = dot(&grad)?.mul(power(k - 1)?).ok()?;
        let g = match higher {
            Some(h) => sum(&[order0, order1, h])?,
            None => order0.add(&order1).ok()?,
        };
        g.is_finite().then_some(g)
    }

    /// A bound of the distance, in space, between the zero set of `f_used` and the kind's
    /// surface, over points within `rho` of the origin: `4 eta rho`, rounded up.
    ///
    /// With `y = M (x - O)` and the kind's point `x = O + M^T y_c` (`f0(y_c) = 0`), `M M^T =
    /// I + E`, `|E|` at most `eta` per entry: the point `x' = O + M^-1 y_c` has `f_used(x') = 0`
    /// and `x' - x = M^T ((I + E)^-1 - I) y_c`, of length at most `|M| 3 eta / (1 - 3 eta)
    /// |y_c|`, and `|y_c|` is at most `|M^-1| rho`; both norms are below `1 + 2 eta`, so for
    /// `eta <= 1e-6` the length is below `4 eta rho` (the other way is the same argument).
    #[must_use]
    pub fn shift(&self, rho: f64) -> f64 {
        let fit = match &self.shape {
            Shape::Fitted { shift, .. } => *shift,
            _ => 0.0,
        };
        up(up(up(4.0 * self.eta * rho) * 3.0 + fit) + self.slack)
    }

    /// The largest distance from the origin to a point of `b`, an upper bound.
    #[must_use]
    pub fn reach(&self, b: &Extent3d) -> f64 {
        let [ox, oy, oz] = self.origin;
        let far = |lo: f64, hi: f64, o: f64| {
            (Ivl::from(lo) - Ivl::from(o))
                .mag()
                .max((Ivl::from(hi) - Ivl::from(o)).mag())
        };
        let v = Vec3::new(
            Ivl::from(far(b.x_min(), b.x_max(), ox)),
            Ivl::from(far(b.y_min(), b.y_max(), oy)),
            Ivl::from(far(b.z_min(), b.z_max(), oz)),
        );
        v.norm().hi
    }

    /// `y = M (x - O)` over the box `x`, each component widened by `widen`.
    fn local(&self, x: Vec3<Ivl>, widen: f64) -> [Ivl; 3] {
        let [ox, oy, oz] = self.origin;
        let d = [
            x.x - Ivl::from(ox),
            x.y - Ivl::from(oy),
            x.z - Ivl::from(oz),
        ];
        self.rows.map(|m| {
            let s = d
                .iter()
                .zip(m)
                .fold(Ivl::from(0.0), |s, (x, c)| s + *x * Ivl::from(c));
            s + Ivl::new(-widen, widen)
        })
    }

    /// The gradient of `f0` at the local `y`, enclosed.
    fn local_gradient(&self, [y1, y2, y3]: [Ivl; 3]) -> Vec3<Ivl> {
        let two = Ivl::from(2.0);
        match &self.shape {
            Shape::Plane => Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(1.0)),
            Shape::Cylinder { .. } => Vec3::new(two * y1, two * y2, Ivl::from(0.0)),
            &Shape::Cone { r, k } => {
                let k = Ivl::from(k);
                Vec3::new(
                    two * y1,
                    two * y2,
                    Ivl::from(0.0) - two * k * (Ivl::from(r) + k * y3),
                )
            }
            Shape::Sphere { .. } => Vec3::new(two * y1, two * y2, two * y3),
            &Shape::Torus { big, small } => {
                let (bi, si) = (Ivl::from(big), Ivl::from(small));
                let c = bi * bi - si * si;
                let s = y1 * y1 + y2 * y2 + y3 * y3 + c;
                let four = Ivl::from(4.0);
                let eight = Ivl::from(8.0) * bi * bi;
                Vec3::new(
                    four * s * y1 - eight * y1,
                    four * s * y2 - eight * y2,
                    four * s * y3,
                )
            }
            Shape::Fitted { form, .. } => form.interval_gradient([y1, y2, y3]),
            Shape::Difference(d) => d.gradient([y1, y2, y3]),
        }
    }

    /// `f_used(x) = f0(M (x - O))` over the box `x` in space, enclosed: its sign tells the
    /// side of the zero set, which lies within [`Self::shift`] of the kind's surface.
    #[must_use]
    pub fn value(&self, x: Vec3<Ivl>) -> Ivl {
        self.local_value(self.local(x, 0.0))
    }

    /// The local coordinates `M (p - O)` of the point `p`, enclosed.
    pub(crate) fn local_point(&self, p: [f64; 3]) -> [Ivl; 3] {
        let [x, y, z] = p.map(Ivl::from);
        self.local(Vec3::new(x, y, z), 0.0)
    }

    /// `f0` over the box `y` in local coordinates, enclosed ([`Self::value`] in space).
    pub(crate) fn local_value(&self, [y1, y2, y3]: [Ivl; 3]) -> Ivl {
        let radial = y1.square_ulp() + y2.square_ulp();
        match &self.shape {
            Shape::Plane => y3,
            &Shape::Cylinder { r } => radial - Ivl::from(r) * Ivl::from(r),
            &Shape::Cone { r, k } => {
                let rho = Ivl::from(r) + Ivl::from(k) * y3;
                radial - rho * rho
            }
            &Shape::Sphere { r } => radial + y3.square_ulp() - Ivl::from(r) * Ivl::from(r),
            &Shape::Torus { big, small } => {
                let (bi, si) = (Ivl::from(big), Ivl::from(small));
                let s = radial + y3.square_ulp() + bi * bi - si * si;
                s * s - Ivl::from(4.0) * bi * bi * radial
            }
            Shape::Fitted { form, .. } => form.interval([y1, y2, y3]),
            Shape::Difference(d) => d.value([y1, y2, y3]),
        }
    }

    /// The local coordinates `M (x - O)` of `net`'s control points, row by row, each a box
    /// about what the net states. `None` when a weight is not positive: the points' hull then
    /// does not hold the patch.
    pub(crate) fn local_points(&self, net: &Net) -> Option<Vec<[Ivl; 3]>> {
        let [hx, hy, hz] = &net.h;
        hx.coefficients()
            .iter()
            .zip(hy.coefficients())
            .zip(hz.coefficients())
            .zip(net.w.coefficients())
            .map(|(((x, y), z), w)| {
                if !w.is_finite() || *w <= 0.0 {
                    return None;
                }
                let w = Ivl::from(*w);
                let p = Vec3::new(Ivl::from(*x) / w, Ivl::from(*y) / w, Ivl::from(*z) / w);
                Some(self.local(p, 0.0))
            })
            .collect()
    }

    /// How much a distance in space grows as a local coordinate: a row of `M` is no longer
    /// than `sqrt(1 + eta)`.
    pub(crate) fn local_length(&self, r: f64) -> f64 {
        up(r * (1.0 + 2.0 * self.eta))
    }

    /// The local coordinates `M (x - O)` of every point within `r` of `net`'s patch, as a
    /// box: the hull of its control points' images, each component grown by `r (1 + 2 eta)`.
    /// A rational patch with positive weights lies in its control points' hull, `M (x - O)`
    /// is affine, so it maps that hull onto the hull of the images, and a row of `M` is no
    /// longer than `sqrt(1 + eta)`. The image of the piece's world box is this box only when
    /// the kind's axes run along the world's (74 §85.3): turned, the world box's corners and
    /// the map's wrapping take in points the piece is nowhere near, such as a cylinder's
    /// axis, where the gradient vanishes. `None` when not finite or a weight is not positive.
    pub(crate) fn local_hull(&self, net: &Net, r: f64) -> Option<[Ivl; 3]> {
        let out = self
            .local_points(net)?
            .into_iter()
            .reduce(|[a1, a2, a3], [b1, b2, b3]| [a1.hull(b1), a2.hull(b2), a3.hull(b3)]);
        let grow = self.local_length(r);
        let out = out?.map(|c| c + Ivl::new(-grow, grow));
        out.iter()
            .all(|c| c.lo.is_finite() && c.hi.is_finite())
            .then_some(out)
    }

    /// The gradient of `f_used` over the box `x` in space, `M^T grad f0`, enclosed.
    #[must_use]
    pub fn grad(&self, x: Vec3<Ivl>) -> Vec3<Ivl> {
        let g = self.local_gradient(self.local(x, 0.0));
        let [mx, my, mz] = self.rows;
        let col = |i: usize| {
            let c = |m: [f64; 3]| Ivl::from(m.get(i).copied().unwrap_or(0.0));
            g.x * c(mx) + g.y * c(my) + g.z * c(mz)
        };
        Vec3::new(col(0), col(1), col(2))
    }

    /// Bounds of `|grad f_used|` over the box `b` (a world box), as `(sup, inf)`: the
    /// gradient of `f0` in interval arithmetic over the box's local coordinates, widened by
    /// [`Self::shift`], times `1 + 2 eta` (the norm of `M^T`) for the upper bound and
    /// divided by it for the lower. `None` when not finite.
    ///
    /// `hull`, when given, is another enclosure of the same points in local coordinates
    /// ([`Self::local_hull`]); the bounds are taken over the two boxes' common part, which
    /// does not depend on how the points are turned against the world's axes.
    pub(crate) fn gradient(&self, b: &Extent3d, hull: Option<[Ivl; 3]>) -> Option<(f64, f64)> {
        let grad = self.local_gradient(self.spread(b, hull));
        let n = grad.norm();
        if !n.is_finite() {
            return None;
        }
        let m = 1.0 + 2.0 * self.eta;
        Some((up(n.hi * m), (n.lo / m) * (1.0 - gamma(4))))
    }

    /// The box in local coordinates [`Self::gradient`] is taken over.
    pub(crate) fn spread(&self, b: &Extent3d, hull: Option<[Ivl; 3]>) -> [Ivl; 3] {
        let x = Vec3::new(
            Ivl::new(b.x_min(), b.x_max()),
            Ivl::new(b.y_min(), b.y_max()),
            Ivl::new(b.z_min(), b.z_max()),
        );
        let widen = self.shift(self.reach(b));
        let mut y = self.local(x, widen);
        if let Some(h) = hull {
            let pad = Ivl::new(-widen, widen);
            let met = |a: Ivl, c: Ivl| {
                let c = c + pad;
                let (lo, hi) = (a.lo.max(c.lo), a.hi.min(c.hi));
                if lo <= hi { Ivl::new(lo, hi) } else { a }
            };
            let ([a1, a2, a3], [h1, h2, h3]) = (y, h);
            y = [met(a1, h1), met(a2, h2), met(a3, h3)];
        }
        y
    }
}

/// The most Newton steps [`Implicit::common_point`] takes (the pin's `COMMON_POINT_STEPS`): a
/// bound on the loop; convergence is checked at each step, never assumed.
const COMMON_POINT_STEPS: usize = 32;

impl Implicit {
    /// The common point of the three forms nearest `start`, by Newton's method on their
    /// equations (the pin's `common_point`, #3062): each step solves `g_i . dx = -f_i` by
    /// Cramer's rule at the point. `None` where the gradients do not span space at a step
    /// (their triple product at most `1e-12` of their lengths' product), or the
    /// steps do not settle within rounding of `start`'s size in [`COMMON_POINT_STEPS`]. A
    /// point already there to rounding (within 8 epsilon of its size) is `start` itself, bit
    /// for bit, as the pin leaves a vertex the crossing placed exactly.
    ///
    /// The zero sets are the kinds' surfaces to within [`Implicit::shift`], and the point is
    /// on them to the rounding of the last step: a solve, not a proof.
    #[must_use]
    pub fn common_point(forms: [&Self; 3], start: Point3) -> Option<Point3> {
        let size = 1.0 + start.max_dimension();
        let mut x = start;
        for _ in 0..COMMON_POINT_STEPS {
            let at = Vec3::new(Ivl::from(x.x), Ivl::from(x.y), Ivl::from(x.z));
            let row = |f: &Self| {
                let g = f.grad(at);
                (
                    f.value(at).mid(),
                    Vec3::new(g.x.mid(), g.y.mid(), g.z.mid()),
                )
            };
            let [(f0, g0), (f1, g1), (f2, g2)] = forms.map(row);
            let det = g0.dot(g1.cross(g2));
            let scale = g0.length() * g1.length() * g2.length();
            // the pin's `EFF_ZERO` against the lengths' product
            if det.is_nan() || det.abs() <= scx_num::math::EFF_ZERO * scale {
                return None;
            }
            let dx = (g1.cross(g2) * -f0 + g2.cross(g0) * -f1 + g0.cross(g1) * -f2) * (1.0 / det);
            x += dx;
            if dx.length() <= 4.0 * f64::EPSILON * size {
                let moved = (x - start).length();
                return Some(if moved <= 8.0 * f64::EPSILON * size {
                    start
                } else {
                    x
                });
            }
        }
        None
    }
}

/// `W^k F(H / W)` over a net, `F` a fitted form, from the local coordinates `H - c W` and `W`
/// (the frame the world's): each homogeneous monomial built a coordinate at a time, each of
/// one degree from one of the degree below, in [`Bounded`] arithmetic with the fit's
/// coefficients taken as exact (the form is the one the field is of).
fn composed(form: &Fitted, [lx, ly, lz, w]: [&Bounded; 4]) -> Option<Bounded> {
    let inv = 1.0 / form.length;
    let err = gamma(1) * inv;
    let base = [
        scale_inexact(lx, inv, err),
        scale_inexact(ly, inv, err),
        scale_inexact(lz, inv, err),
        w.clone(),
    ];
    let mut level: BTreeMap<[usize; 4], Bounded> =
        BTreeMap::from([([0; 4], Bounded::exact(Bernstein2::constant(1.0)))]);
    for _ in 0..form.degree {
        let mut next = BTreeMap::new();
        for (e, b) in &level {
            let last = e.iter().rposition(|&x| x > 0).unwrap_or(0);
            for (i, c) in base.iter().enumerate().skip(last) {
                let mut raised = *e;
                *raised.get_mut(i)? += 1;
                next.insert(raised, b.mul(c).ok()?);
            }
        }
        level = next;
    }
    let k = form.degree;
    let mut sum: Option<Bounded> = None;
    for (&[a, b, c], &coef) in form.monomials.iter().zip(&form.coef) {
        let term = level.get(&[a, b, c, k.checked_sub(a + b + c)?])?;
        sum = Some(match sum {
            None => term.scale(coef),
            Some(s) => s.add_scaled(term, coef).ok()?,
        });
    }
    sum
}

/// `x b` for an exact `x`: the double nearest it, within a few units in its last place
/// ([`Expansion::quotient`]), the rest carried into the bound. `None` where it is not finite.
pub(super) fn times(b: &Bounded, x: &Expansion) -> Option<Bounded> {
    let v = x.quotient(&Expansion::of(1.0));
    let rad = up(gamma(4) * v.abs());
    (v.is_finite() && rad.is_finite()).then(|| scale_inexact(b, v, rad))
}
