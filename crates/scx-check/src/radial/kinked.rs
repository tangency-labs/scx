// Written for solidcorex. Apache-2.0.
//! Test bodies for the centred form across a NURBS face's `C^0` knot line (weld-review-5
//! F1): a block edge whose two planar faces are bumped so they truly cross along it (the
//! bump of `tests/radial_order.rs`, `w = c g(s) h(t)` with `g(s) = s^2 (1 - s)^2 (s - A)`,
//! `h(t) = t (1 - t)^2`, `c` scaled by `K`), and face `a` then reparameterised along the
//! edge piecewise linearly: its Bezier net split at `tau` and joined again at `beta`, a
//! knot of full multiplicity, the same point set (the face `G^1` there, its partial along
//! the edge jumping), its pcurves kinked to match. The 3-D edge and the truth are those of
//! the plain bump: the faces cross where `K |g(s)| = 1`.

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// One body's bump.
#[derive(Clone, Copy, Debug)]
pub(super) struct Cfg {
    /// The tilt's scale `K`.
    pub(super) k: f64,
    /// `g`'s root inside the edge, `A`.
    pub(super) a: f64,
    /// Where, as a fraction of the side, face `a`'s parameter is broken (`tau`) and where
    /// the break sits in the new parameter (`beta`); `None`: not reparameterised.
    pub(super) kink: Option<(f64, f64)>,
}

/// Where face `a` is reparameterised: whether the edge runs along `u`, the side's range
/// along the edge, the old break `u*` and the new `uk`.
#[derive(Clone, Copy)]
struct Kink {
    along_u: bool,
    lo: f64,
    hi: f64,
    ustar: f64,
    uk: f64,
}

impl Kink {
    /// An old along-coordinate in the new parameter.
    fn map(self, x: f64) -> f64 {
        if x <= self.ustar {
            self.lo + (x - self.lo) * (self.uk - self.lo) / (self.ustar - self.lo)
        } else {
            self.uk + (x - self.ustar) * (self.hi - self.uk) / (self.hi - self.ustar)
        }
    }
}

/// The draft's body.
pub(super) fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Power coefficients to Bernstein coefficients of degree `n` on `[0, 1]`.
fn bernstein(power: &[f64], n: usize) -> Vec<f64> {
    let choose = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    (0..=n)
        .map(|i| {
            (0..=i)
                .map(|j| choose(i, j) / choose(n, j) * power.get(j).copied().unwrap_or(0.0))
                .sum::<f64>()
        })
        .collect()
}

/// De Casteljau's split of a Bezier polygon at `t`: the left and the right polygon.
fn split(p: &[[f64; 3]], t: f64) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let lerp = |a: [f64; 3], b: [f64; 3]| {
        [
            a[0] + t * (b[0] - a[0]),
            a[1] + t * (b[1] - a[1]),
            a[2] + t * (b[2] - a[2]),
        ]
    };
    let mut cur = p.to_vec();
    let mut l = vec![cur[0]];
    let mut r = vec![*cur.last().unwrap()];
    while cur.len() > 1 {
        cur = cur.windows(2).map(|w| lerp(w[0], w[1])).collect();
        l.push(cur[0]);
        r.push(*cur.last().unwrap());
    }
    r.reverse();
    (l, r)
}

/// The bumped NURBS for planar `face`, tilting it at `edge` toward `toward`, reparameterised
/// along the edge where `cfg` says.
fn bumped(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    toward: Point3,
    cfg: Cfg,
) -> (Surface, Option<Kink>) {
    let f = body.face(face).unwrap();
    let s = f.surface().clone();
    let bx = f.uv_box().unwrap();
    let (u0, u1) = (bx.x_interval().min(), bx.x_interval().max());
    let (v0, v1) = (bx.y_interval().min(), bx.y_interval().max());
    let e = body.edge(edge).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a curve edge");
    };
    let use_ = e.uses().find(|u| u.face().id() == face).unwrap();
    let UseGeom::Pcurve { curve: pc, .. } = use_.geom() else {
        panic!("a pcurve");
    };
    let (q0, q1) = (pc.point(interval.min()), pc.point(interval.max()));
    let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
    let along_u = close(q0.y, q1.y);
    let (a0, a1) = if along_u { (q0.x, q1.x) } else { (q0.y, q1.y) };
    let at_low_side = if along_u {
        close(q0.y, v0)
    } else {
        close(q0.x, u0)
    };
    let a = cfg.a;
    let mut gb = bernstein(&[0.0, 0.0, -a, 1.0 + 2.0 * a, -2.0 - a, 1.0], 5);
    let mut hb = bernstein(&[0.0, 1.0, -2.0, 1.0], 3);
    if a0 > a1 {
        gb.reverse();
    }
    if !at_low_side {
        hb.reverse();
    }
    let p = |u: f64, v: f64| s.point(Point2::new(u, v));
    let normal = s
        .normal(Point2::new(u0, v0), [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let across = if along_u {
        (p(u0, v1) - p(u0, v0)).length()
    } else {
        (p(u1, v0) - p(u0, v0)).length()
    };
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let c = -(toward - mid).dot(normal).signum() * cfg.k * across;
    let (lo_a, hi_a, lo_c, hi_c) = if along_u {
        (u0, u1, v0, v1)
    } else {
        (v0, v1, u0, u1)
    };
    // `ctrl[i along][j across]`.
    let ctrl: Vec<Vec<[f64; 3]>> = (0..6u8)
        .map(|i| {
            (0..4u8)
                .map(|j| {
                    let ta = lo_a + (hi_a - lo_a) * f64::from(i) / 5.0;
                    let tc = lo_c + (hi_c - lo_c) * f64::from(j) / 3.0;
                    let (u, v) = if along_u { (ta, tc) } else { (tc, ta) };
                    let q = p(u, v) + normal * (c * gb[usize::from(i)] * hb[usize::from(j)]);
                    [q.x, q.y, q.z]
                })
                .collect()
        })
        .collect();
    let clamp = |d: usize, lo: f64, hi: f64| {
        let mut k = vec![lo; d + 1];
        k.extend(vec![hi; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let (along_knots, ctrl, kink) = match cfg.kink {
        None => (clamp(5, lo_a, hi_a), ctrl, None),
        Some((tau, beta)) => {
            // Each column along the edge split at `tau`: the left net's six rows, then the
            // right's past their shared first.
            let mut rows: Vec<Vec<[f64; 3]>> = vec![Vec::new(); 11];
            for j in 0..4 {
                let col: Vec<[f64; 3]> = ctrl.iter().map(|r| r[j]).collect();
                let (l, r) = split(&col, tau);
                for (row, x) in rows
                    .iter_mut()
                    .zip(l.into_iter().chain(r.into_iter().skip(1)))
                {
                    row.push(x);
                }
            }
            let uk = lo_a + beta * (hi_a - lo_a);
            let mut k = vec![lo_a; 6];
            k.extend(vec![uk; 5]);
            k.extend(vec![hi_a; 6]);
            let kink = Kink {
                along_u,
                lo: lo_a,
                hi: hi_a,
                ustar: lo_a + tau * (hi_a - lo_a),
                uk,
            };
            (KnotVector::new(5, k).unwrap(), rows, Some(kink))
        }
    };
    let na = ctrl.len();
    let across_knots = clamp(3, lo_c, hi_c);
    let n = if along_u {
        let pts = ctrl.iter().flatten().copied().collect();
        NurbsSurface::new(
            along_knots,
            across_knots,
            Net::new(na, 4, pts).unwrap(),
            None,
        )
    } else {
        let pts = (0..4)
            .flat_map(|j| ctrl.iter().map(move |r| r[j]))
            .collect();
        NurbsSurface::new(
            across_knots,
            along_knots,
            Net::new(4, na, pts).unwrap(),
            None,
        )
    };
    (Surface::Nurbs(Arc::new(n.unwrap())), kink)
}

/// The middle of `face`'s uv box, on its surface.
fn centre(body: &Brep, face: FaceId) -> Point3 {
    let f = body.face(face).unwrap();
    let b = f.uv_box().unwrap();
    f.surface().point(Point2::new(
        0.5 * (b.x_interval().min() + b.x_interval().max()),
        0.5 * (b.y_interval().min() + b.y_interval().max()),
    ))
}

/// `body` with the faces of `edge`'s first two fins bumped toward each other, the first
/// reparameterised as `cfg` says.
pub(super) fn swapped(body: &Brep, edge: EdgeId, cfg: Cfg) -> Brep {
    let e = body.edge(edge).unwrap();
    let faces: Vec<FaceId> = e.fins().map(|f| f.face).take(2).collect();
    let (fa, fb) = (faces[0], faces[1]);
    let (sa, kink) = bumped(body, fa, edge, centre(body, fb), cfg);
    let (sb, _) = bumped(body, fb, edge, centre(body, fa), Cfg { kink: None, ..cfg });
    let mut d = body.clone().into_draft();
    let rec = d.face_mut(fa).unwrap();
    rec.surface = sa;
    if let Some(kk) = kink {
        let along = |q: Point2| if kk.along_u { q.x } else { q.y };
        let at = |q: Point2, x: f64| if kk.along_u { [x, q.y] } else { [q.x, x] };
        for lp in &mut rec.loops {
            for u in &mut lp.uses {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    continue;
                };
                let (t0, t1) = (interval.min(), interval.max());
                let (p0, p1) = (curve.point(t0), curve.point(t1));
                let (x0, x1) = (along(p0), along(p1));
                let (knots, pts) = if (x1 - x0).abs() < 1e-12 {
                    (
                        vec![t0, t0, t1, t1],
                        vec![at(p0, kk.map(x0)), at(p1, kk.map(x0))],
                    )
                } else {
                    // A side along the edge, kinked where it crosses `u*`.
                    let tk = t0 + (kk.ustar - x0) / (x1 - x0) * (t1 - t0);
                    assert!(tk > t0 && tk < t1);
                    (
                        vec![t0, t0, tk, t1, t1],
                        vec![at(p0, kk.map(x0)), at(p0, kk.uk), at(p1, kk.map(x1))],
                    )
                };
                let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap();
                u.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: *interval,
                };
            }
        }
    }
    d.face_mut(fb).unwrap().surface = sb;
    finish(d)
}
