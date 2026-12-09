// Written for solidcorex. Apache-2.0.
//! The morph's map enclosed over a box of points (the pin's #22231 `enclose_box` and
//! `enclose_jet`): the images of every point of the box, and the map's Jacobian over it,
//! in rounded intervals. The fit certificates ([`super::certify_surface`],
//! [`super::certify_curve`]) bound a fit against the map by them in mean-value form.
//!
//! **The base parameter.** On a plane base it is closed form: the raw parameter is linear
//! in the point (the nearest point's normal equations, or the direction's two across-line
//! components), clamped into the base domain. Elsewhere a Krawczyk box about the seed the
//! map itself finds (`F = ((S - X) . S_u, (S - X) . S_v)` for the nearest point,
//! `((S - X) . e1, (S - X) . e2)` along a direction) proves one foot for every point of the
//! box; the box must lie strictly inside the base domain, and the domain outside it is cut
//! until every piece is proved to hold no competing foot (farther than the foot, off every
//! line through the box, without a point meeting the nearest point's conditions, or by
//! Krawczyk's operator without a zero of the system but the root), so the foot is the
//! map's for every point. That cut holds for every box inside the one it was made for, so a
//! certificate's cell hands it to the cells it is cut into ([`Sole`]), which seed by Newton
//! from it and prove only their own Krawczyk box. The pin proves the nearest point's by distance alone and takes
//! the direction's on the seed alone.
//!
//! **The clamp's slack.** Where a plane base's raw parameter leaves the domain over the
//! box, the clamp is the raw value plus a term in `[-over, under]` at each point, so two
//! points' parameters differ by the gradient's part plus a term in `[-(over + under),
//! over + under]`: the slack. The pin adds `[-over, under]` once, which holds one point's
//! clamp but not a difference of two.

use scx_algo::krawczyk::{contraction, k_operator, krawczyk_region};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::patch::{Jet, Jet1, Patch};

use super::{Carry, MorphError, Projection, SurfaceMorph, across};

/// Why the map was not enclosed over a box.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Lack {
    /// A foot on a curved base lies on the base domain's rim, where it need not be a zero
    /// of the foot's system: no cut of the box proves it.
    Rim,
    /// Not proved over this box; a smaller one may be.
    Unproved,
}

/// An interval vector.
pub(super) type V = Vec3<Ivl>;

const ZERO: Ivl = Ivl::new(0.0, 0.0);
const VZ: V = Vec3::new(ZERO, ZERO, ZERO);
const ONE: Ivl = Ivl::new(1.0, 1.0);
const EYE: [V; 3] = [
    Vec3::new(ONE, ZERO, ZERO),
    Vec3::new(ZERO, ONE, ZERO),
    Vec3::new(ZERO, ZERO, ONE),
];

/// The most pieces the proof that the Krawczyk foot is the map's cuts the base domain into
/// (the pin's 512).
const PIECES: usize = 512;

/// The most Newton steps [`SurfaceMorph::newton_foot`] takes.
const NEWTON_STEPS: usize = 8;

/// A proof that on a curved base, for every point of the box `x`, the base domain holds no
/// foot outside `region` but the one zero of the foot's system in it ([`SurfaceMorph::only_foot`]
/// and [`SurfaceMorph::unique_box`] over `x`). Each part of the proof holds for every point of
/// `x`, so it holds for any box inside `x`: a cell's proof serves the cells it is cut into
/// and the point at its middle, which then prove only their own Krawczyk box, inside
/// `region`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sole {
    x: V,
    region: Extent2d,
}

impl Sole {
    /// Whether the proof serves the box `x` whose Krawczyk box is `yu x yv`.
    fn serves(&self, x: V, yu: Ivl, yv: Ivl) -> bool {
        let inside = |a: Ivl, b: Ivl| a.lo >= b.lo && a.hi <= b.hi;
        let (r0, r1) = (self.region.min(), self.region.max());
        inside(x.x, self.x.x)
            && inside(x.y, self.x.y)
            && inside(x.z, self.x.z)
            && yu.lo >= r0.x
            && yu.hi <= r1.x
            && yv.lo >= r0.y
            && yv.hi <= r1.y
    }
}

/// The base parameter over a box of points: its enclosure, its gradient in the point, and
/// the clamp's slack (module docs).
struct Base {
    u: Ivl,
    v: Ivl,
    gu: V,
    gv: V,
    rho_u: Ivl,
    rho_v: Ivl,
    /// On a curved base, the base's jet over `u x v`, which the Krawczyk foot evaluated.
    jet: Option<Jet>,
}

impl Base {
    /// The base's point and partials over `u x v`.
    fn jet1(&self, s: &Surface) -> Option<Jet1> {
        match &self.jet {
            Some(j) => Some(Jet1 {
                p: j.p,
                su: j.su,
                sv: j.sv,
            }),
            None => s.jet1_over(extent(self.u, self.v)?),
        }
    }

    /// The base's jet over `u x v`.
    fn jet(&self, s: &Surface) -> Option<Jet> {
        match self.jet {
            Some(j) => Some(j),
            None => s.jet_over(extent(self.u, self.v)?),
        }
    }
}

/// The map's Jacobian over a box: `rows[i]` the gradient of the image's `i`th coordinate,
/// and the slack the clamp adds to a difference of two images (module docs).
pub(super) struct Jacobian {
    pub(super) rows: [V; 3],
    pub(super) slack: V,
}

impl Jacobian {
    /// `J w`.
    pub(super) fn times(&self, w: V) -> V {
        let [a, b, c] = self.rows;
        Vec3::new(a.dot(w), b.dot(w), c.dot(w))
    }
}

/// The point `p` lifted to intervals.
pub(super) fn lift(p: Point3) -> V {
    Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z))
}

fn finite(v: V) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// The point and first partials of `s` at `(u, v)`, enclosed.
pub(super) fn jet1_at(s: &Surface, u: f64, v: f64) -> Option<Jet1> {
    Patch::at(s, Point2::new(u, v))?.jet1(Ivl::from(u), Ivl::from(v))
}

/// The box `u x v`.
fn extent(u: Ivl, v: Ivl) -> Option<Extent2d> {
    Extent2d::from_corners(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi))
}

/// The inverse (rows) of the middles of a Jacobian's rows, `None` where singular.
fn preconditioner(m: [[Ivl; 2]; 2]) -> Option<[[f64; 2]; 2]> {
    let [[a, b], [c, d]] = m.map(|r| r.map(Ivl::mid));
    let det = a * d - b * c;
    let inv = [[d / det, -b / det], [-c / det, a / det]];
    (det != 0.0 && inv.iter().flatten().all(|x| x.is_finite())).then_some(inv)
}

/// The inverse of the interval matrix `m` (rows), `None` where its determinant may vanish.
fn inverse2(m: [[Ivl; 2]; 2]) -> Option<[[Ivl; 2]; 2]> {
    let [[a, b], [c, d]] = m;
    let det = a * d - b * c;
    if !det.is_finite() || (det.lo <= 0.0 && det.hi >= 0.0) {
        return None;
    }
    let k = Ivl::from(1.0) / det;
    let out = [[d * k, (ZERO - b) * k], [(ZERO - c) * k, a * k]];
    out.iter().flatten().all(|x| x.is_finite()).then_some(out)
}

/// `raw` clamped into `[lo, hi]` with its gradient and slack (module docs).
fn clamp(raw: Ivl, g: V, lo: f64, hi: f64) -> (Ivl, V, Ivl) {
    // Inside the domain nothing is clamped: no slack (the pin's #27527; `round_up(0.0)`
    // would add a tiny non-zero one to every certificate's bound).
    if raw.lo >= lo && raw.hi <= hi {
        return (raw, g, ZERO);
    }
    if raw.hi <= lo {
        return (Ivl::from(lo), VZ, ZERO);
    }
    if raw.lo >= hi {
        return (Ivl::from(hi), VZ, ZERO);
    }
    let under = round_up((lo - raw.lo).max(0.0));
    let over = round_up((raw.hi - hi).max(0.0));
    let r = round_up(under + over);
    (Ivl::new(raw.lo.max(lo), raw.hi.min(hi)), g, Ivl::new(-r, r))
}

/// The unit normal over a jet, outward when `forward`.
fn unit_normal(su: V, sv: V, forward: bool) -> Option<(V, Ivl)> {
    let raw = su.cross(sv);
    let raw = if forward { raw } else { -raw };
    let len2 = raw.dot(raw);
    if !(len2.is_finite() && len2.lo > 1e-24) {
        return None;
    }
    let inv = Ivl::from(1.0) / len2.sqrt();
    let n = raw * inv;
    finite(n).then_some((n, inv))
}

/// The unit normal over a jet and its partials, outward when `forward`.
fn normal_jet(j: &Jet, forward: bool) -> Option<(V, V, V)> {
    let (n, inv) = unit_normal(j.su, j.sv, forward)?;
    let sign = |x: V| if forward { x } else { -x };
    let nu = sign(j.suu.cross(j.sv) + j.su.cross(j.suv));
    let nv = sign(j.suv.cross(j.sv) + j.su.cross(j.svv));
    let nu = (nu - n * n.dot(nu)) * inv;
    let nv = (nv - n * n.dot(nv)) * inv;
    (finite(nu) && finite(nv)).then_some((n, nu, nv))
}

impl SurfaceMorph {
    /// The two across-line directions of a directional projection, lifted.
    fn frame(&self) -> Option<(V, V)> {
        match self.projection {
            Projection::Normal => None,
            Projection::Along { direction, .. } => {
                let (e1, e2) = across(direction.as_vec());
                Some((e1.map(Ivl::from), e2.map(Ivl::from)))
            }
        }
    }

    /// The image of every point of `x`, enclosed; `None` where the base parameter cannot
    /// be proved (module docs). `sole`: a [`Sole`] proof over a box holding `x`, if any.
    ///
    /// # Errors
    ///
    /// The seed's budget and stop.
    pub(super) fn enclose_point(
        &self,
        x: V,
        sole: Option<Sole>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<V>, MorphError> {
        if !finite(x) {
            return Ok(None);
        }
        if self.scale == 0.0 {
            return Ok(Some(x));
        }
        let mut sole = sole;
        Ok(self
            .enclose_base(x, &mut sole, budget, stop)?
            .ok()
            .and_then(|base| self.point_from(x, &base)))
    }

    /// [`SurfaceMorph::enclose_point`] from the base parameter's enclosure.
    fn point_from(&self, x: V, base: &Base) -> Option<V> {
        let (uc, vc, _) = self.control_uv_over(base.u, base.v)?;
        let jb = base.jet1(&self.base.surface)?;
        let jc = self.control.surface.jet1_over(extent(uc, vc)?)?;
        let delta = jc.p - jb.p;
        let disp = match self.carry {
            Carry::Translate => delta,
            Carry::NormalToNormal => {
                let (nc, _) = unit_normal(jc.su, jc.sv, self.control.forward)?;
                let w = match self.frame_direction() {
                    Some(d) => d,
                    None => unit_normal(jb.su, jb.sv, self.base.forward)?.0,
                };
                delta + (nc - w) * (x - jb.p).dot(w)
            }
        };
        let out = x + disp * Ivl::from(self.scale);
        finite(out).then_some(out)
    }

    /// The direction of a directional projection, lifted.
    fn frame_direction(&self) -> Option<V> {
        match self.projection {
            Projection::Normal => None,
            Projection::Along { direction, .. } => Some(direction.as_vec().map(Ivl::from)),
        }
    }

    /// The map's Jacobian over `x` (the pin's `enclose_jet`), or why it is not enclosed.
    /// `sole`: a [`Sole`] proof over a box holding `x`, if any; replaced by the one proved
    /// over `x` where that one does not serve.
    ///
    /// # Errors
    ///
    /// The seed's budget and stop.
    pub(super) fn enclose_jet(
        &self,
        x: V,
        sole: &mut Option<Sole>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Jacobian, Lack>, MorphError> {
        if !finite(x) {
            return Ok(Err(Lack::Unproved));
        }
        if self.scale == 0.0 {
            return Ok(Ok(Jacobian {
                rows: EYE,
                slack: VZ,
            }));
        }
        Ok(self
            .enclose_base(x, sole, budget, stop)?
            .and_then(|base| self.jet_from(x, &base).ok_or(Lack::Unproved)))
    }

    /// [`SurfaceMorph::enclose_jet`] from the base parameter's enclosure.
    fn jet_from(&self, x: V, base: &Base) -> Option<Jacobian> {
        let eye = EYE;
        let (uc, vc, [[a, b], [c, d]]) = self.control_uv_over(base.u, base.v)?;
        let s = Ivl::from(self.scale);
        let bv = extent(uc, vc)?;
        let (dp, du, dv) = match self.carry {
            Carry::Translate => {
                let jb = base.jet1(&self.base.surface)?;
                let jc = self.control.surface.jet1_over(bv)?;
                let (cu, cv) = (jc.su * a + jc.sv * c, jc.su * b + jc.sv * d);
                (eye, (cu - jb.su) * s, (cv - jb.sv) * s)
            }
            Carry::NormalToNormal => {
                let jb = base.jet(&self.base.surface)?;
                let jc = self.control.surface.jet_over(bv)?;
                let (cu, cv) = (jc.su * a + jc.sv * c, jc.su * b + jc.sv * d);
                let (nc, ncu, ncv) = normal_jet(&jc, self.control.forward)?;
                let (nu, nv) = (ncu * a + ncv * c, ncu * b + ncv * d);
                let (w, wu, wv) = match self.frame_direction() {
                    Some(d) => (d, VZ, VZ),
                    None => normal_jet(&jb, self.base.forward)?,
                };
                let r = x - jb.p;
                let h = r.dot(w);
                let m = nc - w;
                let hu = r.dot(wu) - jb.su.dot(w);
                let hv = r.dot(wv) - jb.sv.dot(w);
                let mu = nu - wu;
                let mv = nv - wv;
                let row = |mi: Ivl, e: V| e + w * (s * mi);
                (
                    [row(m.x, eye[0]), row(m.y, eye[1]), row(m.z, eye[2])],
                    (cu - jb.su + m * hu + mu * h) * s,
                    (cv - jb.sv + m * hv + mv * h) * s,
                )
            }
        };
        let du_a = [du.x, du.y, du.z];
        let dv_a = [dv.x, dv.y, dv.z];
        let mut rows = dp;
        for (row, (&pu, &pv)) in rows.iter_mut().zip(du_a.iter().zip(&dv_a)) {
            *row = *row + base.gu * pu + base.gv * pv;
            if !finite(*row) {
                return None;
            }
        }
        // Nothing clamped, no slack: the rounded products of a zero would widen it.
        let slack = if base.rho_u == ZERO && base.rho_v == ZERO {
            VZ
        } else {
            du * base.rho_u + dv * base.rho_v
        };
        finite(slack).then_some(Jacobian { rows, slack })
    }

    /// The pin's `map_uv_ivl`: [`SurfaceMorph::control_uv`] over a box, and its Jacobian
    /// (rows: `u_c`, `v_c`; columns: `u_b`, `v_b`).
    fn control_uv_over(&self, u: Ivl, v: Ivl) -> Option<(Ivl, Ivl, [[Ivl; 2]; 2])> {
        let (b0, b1) = (self.base.domain.min(), self.base.domain.max());
        let (c0, c1) = (self.control.domain.min(), self.control.domain.max());
        let (bu, bv) = (
            Ivl::from(b1.x) - Ivl::from(b0.x),
            Ivl::from(b1.y) - Ivl::from(b0.y),
        );
        if !(bu.lo > 0.0 && bv.lo > 0.0) {
            return None;
        }
        let unit = |x: Ivl| Ivl::new(x.lo.clamp(0.0, 1.0), x.hi.clamp(0.0, 1.0));
        let mut nu = unit((u - Ivl::from(b0.x)) / bu);
        let mut nv = unit((v - Ivl::from(b0.y)) / bv);
        let one = Ivl::from(1.0);
        let mut gu = [one / bu, ZERO];
        let mut gv = [ZERO, one / bv];
        if self.uv.swap {
            core::mem::swap(&mut nu, &mut nv);
            core::mem::swap(&mut gu, &mut gv);
        }
        let neg = |g: [Ivl; 2]| g.map(|x| ZERO - x);
        if self.uv.flip_u {
            nu = one - nu;
            gu = neg(gu);
        }
        if self.uv.flip_v {
            nv = one - nv;
            gv = neg(gv);
        }
        let (cu, cv) = (
            Ivl::from(c1.x) - Ivl::from(c0.x),
            Ivl::from(c1.y) - Ivl::from(c0.y),
        );
        let uc = Ivl::from(c0.x) + nu * cu;
        let vc = Ivl::from(c0.y) + nv * cv;
        let uc = Ivl::new(uc.lo.max(c0.x), uc.hi.min(c1.x));
        let vc = Ivl::new(vc.lo.max(c0.y), vc.hi.min(c1.y));
        let jac = [gu.map(|g| cu * g), gv.map(|g| cv * g)];
        (uc.is_finite() && vc.is_finite()).then_some((uc, vc, jac))
    }

    /// The base parameter over `x` (module docs).
    fn enclose_base(
        &self,
        x: V,
        sole: &mut Option<Sole>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Base, Lack>, MorphError> {
        if let Surface::Plane(pl) = &self.base.surface {
            let f = pl.frame();
            let (au, av) = (f.x().map(Ivl::from), f.y().map(Ivl::from));
            return Ok(self
                .base_on_plane(x, lift(f.origin()), au, av)
                .ok_or(Lack::Unproved));
        }
        let mid = Point3::new(x.x.mid(), x.y.mid(), x.z.mid());
        // Under an inherited proof, a seed by Newton from its region first: the proof, not
        // the seed, makes the foot the map's, so the global search is needed only where
        // that seed's Krawczyk box is not proved inside the region.
        if let (Some(s), Projection::Normal) = (*sole, self.projection)
            && let Some(seed) = self.newton_foot(mid, s.region.mid())
            && let Ok(base) = self.base_by_krawczyk(x, seed, sole)
        {
            return Ok(Ok(base));
        }
        let seed = match self.projection {
            Projection::Normal => self.base_uv(mid, &mut None, budget, stop),
            Projection::Along { direction, within } => self.along(mid, direction, within),
        };
        match seed {
            Ok(seed) => Ok(self.base_by_krawczyk(x, seed, sole)),
            Err(e @ (MorphError::Exhausted { .. } | MorphError::Cancelled)) => Err(e),
            Err(_) => Ok(Err(Lack::Unproved)),
        }
    }

    /// A zero of the nearest point's system for `p` by Newton's method from `start`, inside
    /// the base domain; `None` where the steps leave the domain or do not settle.
    fn newton_foot(&self, p: Point3, start: Point2) -> Option<Point2> {
        let d = &self.base.domain;
        let tol = 1e-13 * d.size().x.abs().max(d.size().y.abs());
        let mut uv = start;
        for _ in 0..NEWTON_STEPS {
            let j = self.base.surface.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(s), Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                j.get(0, 0),
                j.get(1, 0),
                j.get(0, 1),
                j.get(2, 0),
                j.get(1, 1),
                j.get(0, 2),
            ) else {
                return None;
            };
            let r = s - p.to_vec();
            let (f1, f2) = (r.dot(su), r.dot(sv));
            let (a, b) = (su.dot(su) + r.dot(suu), su.dot(sv) + r.dot(suv));
            let c = sv.dot(sv) + r.dot(svv);
            let det = a * c - b * b;
            if !(det.is_finite() && det != 0.0) {
                return None;
            }
            let (du, dv) = ((c * f1 - b * f2) / det, (a * f2 - b * f1) / det);
            uv = Point2::new(uv.x - du, uv.y - dv);
            let (lo, hi) = (d.min(), d.max());
            if !(uv.x > lo.x && uv.x < hi.x && uv.y > lo.y && uv.y < hi.y) {
                return None;
            }
            if du.abs().max(dv.abs()) <= tol {
                return Some(uv);
            }
        }
        None
    }

    /// The pin's `enclose_base_plane`: the plane `o + u au + v av`.
    fn base_on_plane(&self, x: V, o: V, au: V, av: V) -> Option<Base> {
        let (r1, r2, m) = match self.frame() {
            None => (au, av, [[au.dot(au), au.dot(av)], [av.dot(au), av.dot(av)]]),
            Some((e1, e2)) => (e1, e2, [[au.dot(e1), av.dot(e1)], [au.dot(e2), av.dot(e2)]]),
        };
        let [[i11, i12], [i21, i22]] = inverse2(m)?;
        let rel = x - o;
        let (q1, q2) = (rel.dot(r1), rel.dot(r2));
        let (ru, rv) = (i11 * q1 + i12 * q2, i21 * q1 + i22 * q2);
        if !(ru.is_finite() && rv.is_finite()) {
            return None;
        }
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        let clamped = ru.lo < lo.x || ru.hi > hi.x || rv.lo < lo.y || rv.hi > hi.y;
        let (u, gu, rho_u) = clamp(ru, r1 * i11 + r2 * i12, lo.x, hi.x);
        let (v, gv, rho_v) = clamp(rv, r1 * i21 + r2 * i22, lo.y, hi.y);
        // Along a direction a clamped foot must still be within reach of every line.
        if let (Projection::Along { within, .. }, Some((e1, e2))) = (self.projection, self.frame())
            && clamped
        {
            let r = o + au * u + av * v - x;
            let (f1, f2) = (r.dot(e1), r.dot(e2));
            let miss = (f1 * f1 + f2 * f2).sqrt();
            if !(miss.is_finite() && miss.hi <= within.mm()) {
                return None;
            }
        }
        Some(Base {
            u,
            v,
            gu,
            gv,
            rho_u,
            rho_v,
            jet: None,
        })
    }

    /// The foot's system at a jet: `F` (the nearest point's normal equations, or the
    /// across-line components along a direction) and its Jacobian (rows), for every point
    /// of `x`.
    fn system(&self, x: V, j: &Jet) -> ([Ivl; 2], [[Ivl; 2]; 2]) {
        let r = j.p - x;
        match self.frame() {
            Some((e1, e2)) => (
                [r.dot(e1), r.dot(e2)],
                [[j.su.dot(e1), j.sv.dot(e1)], [j.su.dot(e2), j.sv.dot(e2)]],
            ),
            None => (
                [r.dot(j.su), r.dot(j.sv)],
                [
                    [j.su.dot(j.su) + r.dot(j.suu), j.sv.dot(j.su) + r.dot(j.suv)],
                    [j.su.dot(j.sv) + r.dot(j.suv), j.sv.dot(j.sv) + r.dot(j.svv)],
                ],
            ),
        }
    }

    /// The base jet over the box `u x v`.
    fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        self.base.surface.jet_over(extent(u, v)?)
    }

    /// The pin's Krawczyk foot on a curved base: the box about `seed` proved to hold the
    /// only zero of the system for every point of `x`, strictly inside the base domain, and
    /// no competing foot elsewhere ([`Self::only_foot`]).
    fn base_by_krawczyk(&self, x: V, seed: Point2, sole: &mut Option<Sole>) -> Result<Base, Lack> {
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        if seed.x <= lo.x || seed.x >= hi.x || seed.y <= lo.y || seed.y >= hi.y {
            return Err(Lack::Rim);
        }
        let (base, proof) = self.krawczyk_foot(x, seed, *sole).ok_or(Lack::Unproved)?;
        *sole = Some(proof);
        Ok(base)
    }

    /// [`Self::base_by_krawczyk`] from a seed inside the domain, and the [`Sole`] proof it
    /// rests on: `sole` where that serves `x`, else one proved over `x`.
    fn krawczyk_foot(&self, x: V, seed: Point2, sole: Option<Sole>) -> Option<(Base, Sole)> {
        let at = self.jet(Ivl::from(seed.x), Ivl::from(seed.y))?;
        let (f, jac) = self.system(x, &at);
        let inv = preconditioner(jac)?;
        // The value is asked for at the seed, whose jet is `at`.
        let at_seed = [Ivl::from(seed.x), Ivl::from(seed.y)];
        let proved = krawczyk_region::<(), _, _, 2>(
            [seed.x, seed.y],
            inv,
            |y| {
                Ok(if y == at_seed {
                    Some(f)
                } else {
                    let [u, v] = y;
                    self.jet(u, v).map(|j| self.system(x, &j).0)
                })
            },
            |[u, v]| {
                Ok(self.jet(u, v).map(|j| {
                    let [[a, b], [c, d]] = self.system(x, &j).1;
                    [[a, c], [b, d]]
                }))
            },
        )
        .ok()??;
        let [yu, yv] = proved.region;
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        // Strictly inside: a nearest point on the domain's rim need not be a zero of F.
        if yu.lo <= lo.x || yu.hi >= hi.x || yv.lo <= lo.y || yv.hi >= hi.y {
            return None;
        }
        let [u, v] = proved.root;
        let root = self.jet(u, v)?;
        let proof = if let Some(s) = sole.filter(|s| s.serves(x, yu, yv)) {
            s
        } else {
            // The wide box first, else the root's own region: refinement, not a retry (rf2
            // ruling, 12-05): 1. both are proved by the same Krawczyk operator, with no looser
            // terms; 2. the boxes are stated up front and bounded (a sixteenth, a sixty-fourth
            // and a 256th of the domain, then the root's region); 3. neither leaves the base
            // domain or drops the root: each is strictly inside the domain and holds the root
            // box (checked above for the root's region, by `serves_root` for the wide ones).
            let region = self.unique_box(x, proved.root).or_else(|| extent(yu, yv))?;
            if !self.only_foot(x, &root, region) {
                return None;
            }
            Sole { x, region }
        };
        let [[i11, i12], [i21, i22]] = inverse2(self.system(x, &root).1)?;
        let (r1, r2) = self.frame().unwrap_or((root.su, root.sv));
        let base = Base {
            u,
            v,
            gu: r1 * i11 + r2 * i12,
            gv: r1 * i21 + r2 * i22,
            rho_u: ZERO,
            rho_v: ZERO,
            jet: Some(root),
        };
        Some((base, proof))
    }

    /// Whether no part of the base domain outside `region` (a box holding the root as the
    /// system's only zero) holds a competing foot for a point of `x` (the pin's
    /// `prove_global_closest_in_box`, which drops a piece only by distance). The domain is
    /// cut in quarters, at most [`PIECES`] pieces; a piece is dropped when it lies inside
    /// `region`, or holds no competitor:
    ///
    /// - its box is farther than the foot `root` (nearest point), or off every line
    ///   through `x` (along a direction);
    /// - it holds no point where the nearest point's conditions on the domain can hold
    ///   ([`Self::no_minimum`]);
    /// - off the domain's rim, Krawczyk's operator over it meets it only inside `region`
    ///   (every zero of the system in a box lies in the operator's image of it).
    fn only_foot(&self, x: V, root: &Jet, region: Extent2d) -> bool {
        let frame = self.frame();
        let reach = (x - root.p).norm().hi;
        if !reach.is_finite() {
            return false;
        }
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        let within = |e: &Extent2d, r: &Extent2d| {
            let (a, b, r0, r1) = (e.min(), e.max(), r.min(), r.max());
            a.x >= r0.x && b.x <= r1.x && a.y >= r0.y && b.y <= r1.y
        };
        let mut work = vec![self.base.domain];
        let mut cut = 0;
        while let Some(e) = work.pop() {
            if within(&e, &region) {
                continue;
            }
            let Some(bx) = self.base.surface.box_over(e) else {
                return false;
            };
            let (b0, b1) = (bx.min(), bx.max());
            let piece = Vec3::new(
                Ivl::new(b0.x, b1.x),
                Ivl::new(b0.y, b1.y),
                Ivl::new(b0.z, b1.z),
            );
            let r = piece - x;
            let apart = match frame {
                None => r.norm().lo > reach || self.no_minimum(x, e),
                Some((e1, e2)) => {
                    let (f1, f2) = (r.dot(e1), r.dot(e2));
                    f1.lo > 0.0 || f1.hi < 0.0 || f2.lo > 0.0 || f2.hi < 0.0
                }
            };
            let (a, b) = (e.min(), e.max());
            let rim = a.x <= lo.x || b.x >= hi.x || a.y <= lo.y || b.y >= hi.y;
            if apart || (!rim && self.zeros_within(x, e, &region)) {
                continue;
            }
            cut += 4;
            if cut > PIECES {
                return false;
            }
            let m = e.mid();
            for (u0, u1) in [(a.x, m.x), (m.x, b.x)] {
                for (v0, v1) in [(a.y, m.y), (m.y, b.y)] {
                    match Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1)) {
                        Some(q) => work.push(q),
                        None => return false,
                    }
                }
            }
        }
        true
    }

    /// Whether the piece `e` of the base domain holds no point that could be nearest to a
    /// point of `x`: none where the gradient of the squared distance, `(S - x) . S_u` and
    /// `(S - x) . S_v`, vanishes in each coordinate or points out of the domain at its rim
    /// (the box-constrained minimum's conditions). A component of one sign over the piece
    /// rules it out unless the piece reaches the rim that sign allows.
    fn no_minimum(&self, x: V, e: Extent2d) -> bool {
        let Some(j) = self.base.surface.jet1_over(e) else {
            return false;
        };
        let r = j.p - x;
        let (fu, fv) = (r.dot(j.su), r.dot(j.sv));
        let (a, b) = (e.min(), e.max());
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        let off =
            |f: Ivl, at_lo: bool, at_hi: bool| (f.lo > 0.0 && !at_lo) || (f.hi < 0.0 && !at_hi);
        off(fu, a.x <= lo.x, b.x >= hi.x) || off(fv, a.y <= lo.y, b.y >= hi.y)
    }

    /// Krawczyk's operator over the box `e` about its middle, for every point of `x`: every
    /// zero of the system in `e` lies in it, and one strictly inside `e` proves the zero
    /// there unique.
    fn k_over(&self, x: V, e: Extent2d) -> Option<[Ivl; 2]> {
        let m = e.mid();
        let (eu, ev) = (
            Ivl::new(e.min().x, e.max().x),
            Ivl::new(e.min().y, e.max().y),
        );
        let jm = self.jet(Ivl::from(m.x), Ivl::from(m.y))?;
        let je = self.jet(eu, ev)?;
        let (g, jac) = self.system(x, &jm);
        let y = preconditioner(jac)?;
        let (c, _) = contraction(&y, &self.system(x, &je).1);
        let k = k_operator(&[m.x, m.y], &y, &g, &c, &[eu, ev]);
        k.iter().all(|k| k.is_finite()).then_some(k)
    }

    /// Whether every zero of the system in the piece `e`, for every point of `x`, lies in
    /// `region` ([`Self::k_over`]).
    fn zeros_within(&self, x: V, e: Extent2d, region: &Extent2d) -> bool {
        let Some([ku, kv]) = self.k_over(x, e) else {
            return false;
        };
        let (a, b, r0, r1) = (e.min(), e.max(), region.min(), region.max());
        let meet = |k: Ivl, lo: f64, hi: f64| (k.lo.max(lo), k.hi.min(hi));
        let ((u0, u1), (v0, v1)) = (meet(ku, a.x, b.x), meet(kv, a.y, b.y));
        u0 > u1 || v0 > v1 || (u0 >= r0.x && u1 <= r1.x && v0 >= r0.y && v1 <= r1.y)
    }

    /// A box about the root box `at`, strictly inside the base domain, proved by Krawczyk's
    /// operator to hold the system's only zero for every point of `x` (so the root's):
    /// [`Self::only_foot`]'s region, wider than the root's own proof so that the pieces
    /// about it need few cuts. Tried at a sixteenth of the domain and smaller.
    fn unique_box(&self, x: V, at: [Ivl; 2]) -> Option<Extent2d> {
        let (lo, hi) = (self.base.domain.min(), self.base.domain.max());
        let [ru, rv] = at;
        let (mu, mv) = (ru.mid(), rv.mid());
        [16.0, 64.0, 256.0].into_iter().find_map(|k| {
            let (du, dv) = ((hi.x - lo.x) / k, (hi.y - lo.y) / k);
            let b = Extent2d::from_corners(
                Point2::new(mu - du, mv - dv),
                Point2::new(mu + du, mv + dv),
            )?;
            let (b0, b1) = (b.min(), b.max());
            let [ku, kv] = self.k_over(x, b)?;
            let strictly = ku.lo > b0.x && ku.hi < b1.x && kv.lo > b0.y && kv.hi < b1.y;
            (serves_root(b, &self.base.domain, at) && strictly).then_some(b)
        })
    }
}

/// Whether box `b` lies strictly inside `domain` and strictly holds the root box `at`
/// ([`SurfaceMorph::unique_box`]): a wide box never answers outside the domain or away from
/// the root it was asked about.
fn serves_root(b: Extent2d, domain: &Extent2d, at: [Ivl; 2]) -> bool {
    let (lo, hi) = (domain.min(), domain.max());
    let (b0, b1) = (b.min(), b.max());
    let [ru, rv] = at;
    let inside = b0.x > lo.x && b1.x < hi.x && b0.y > lo.y && b1.y < hi.y;
    let holds = ru.lo > b0.x && ru.hi < b1.x && rv.lo > b0.y && rv.hi < b1.y;
    inside && holds
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bx(x0: f64, y0: f64, x1: f64, y1: f64) -> Option<Extent2d> {
        Extent2d::from_corners(Point2::new(x0, y0), Point2::new(x1, y1))
    }

    /// The wide box is taken only strictly inside the domain and strictly about the root
    /// (rf2 ruling condition 3): one reaching the rim, or one missing the root, is not.
    #[test]
    fn a_wide_box_never_leaves_the_domain_or_the_root() {
        let (Some(domain), Some(b), Some(rim), Some(off)) = (
            bx(0.0, 0.0, 1.0, 1.0),
            bx(0.25, 0.25, 0.75, 0.75),
            bx(0.0, 0.25, 0.5, 0.75),
            bx(0.6, 0.6, 0.9, 0.9),
        ) else {
            unreachable!("finite corners")
        };
        let at = [Ivl::new(0.4, 0.5), Ivl::new(0.4, 0.5)];
        assert!(serves_root(b, &domain, at));
        assert!(!serves_root(rim, &domain, at));
        assert!(!serves_root(off, &domain, at));
    }

    /// The pin's `directional_projection_encloses_a_box_inside_the_domain` (#27527), its
    /// enclosures: along `+z` onto a plane, a box well inside the domain is enclosed, point
    /// and Jacobian, and inside the domain the clamp adds no slack at all.
    #[test]
    fn along_a_direction_a_box_inside_the_domain_has_no_slack() {
        use super::super::{Reference, UvMatch, direction};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_surface::Plane;

        let (Some(dom), Some(d)) = (
            Extent2d::from_bounds(0.0, 0.0, 10.0, 10.0),
            direction(Vec3::new(0.0, 0.0, 1.0)),
        ) else {
            unreachable!("finite bounds and direction")
        };
        let Some(frame) = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ) else {
            unreachable!("orthogonal axes")
        };
        let plane = || Reference::new(Surface::Plane(Plane::new(frame)), dom, true);
        let (Ok(base), Ok(control)) = (plane(), plane()) else {
            unreachable!("a wide domain")
        };
        let along = Projection::Along {
            direction: d,
            within: Length::from_mm(1e-4),
        };
        let Ok(map) = SurfaceMorph::new(base, control, along, Carry::Translate, UvMatch::SAME, 1.0)
        else {
            unreachable!("a finite scale")
        };
        let cell = Vec3::new(Ivl::new(2.0, 3.0), Ivl::new(2.0, 3.0), Ivl::new(0.0, 1.0));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let point = map.enclose_point(cell, None, &mut budget, &stop);
        assert!(matches!(point, Ok(Some(_))), "point enclosure {point:?}");
        let jet = map.enclose_jet(cell, &mut None, &mut budget, &stop);
        let Ok(Ok(jac)) = jet else {
            panic!("jet enclosure {:?}", jet.map(Result::err))
        };
        assert_eq!(jac.slack, VZ, "no clamp, no slack");
    }
}
