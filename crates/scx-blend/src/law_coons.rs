// Written for solidcorex. Apache-2.0.
//! Three rolling-ball law rounds at a convex corner whose end balls differ (row `PF1244`,
//! ruled 12-06: each round keeps the law as asked up to its trim; the corner is the pin's
//! Coons patch).
//!
//! Between planes along a line each linear law makes its round a cone
//! ([`scx_surface::blend::law_cone`]), a constant radius beside them a cylinder (the cone of
//! slope 0, [`crate::law_ball::Leg`]), whose rails are lines: the feet of its balls on its two
//! supports, `V + s d + r(s) (w - n)` at the station `s` along its edge (`w` from the
//! supports' inward normals, `n_f . w = n_g . w = 1`). Each two rounds share a support, and
//! their rails cross there at one station of each, solved from the asked laws (one 2 x 2
//! linear solve per face). As the pin's setback corner (`make_convex_nxn_corner_topology`,
//! `is_set_back`), each round ends at its section through the farther of its two crossings,
//! the section being the cone's parallel through its feet there (the touch circle of its
//! ball, square to the cone's axis). Where a round's two crossings are its end on both faces
//! the three end balls are one ([`crate::law_ball`], the sphere). This module takes the next
//! shape, the pin's four-sided corner: one round `K` ends on both its crossings (its feet
//! there are the crossings `fa`, `fb`), the other two, `A` and `B`, end on their crossings
//! with `K`, past their own crossing `X` on their shared support `T`, so on `T` their rails
//! end apart at `ta`, `tb` (the pin's `Mate` and `Setback` vertices) and the pin's
//! rail-rail interpolation closes the gap (`FilletEdgeType::RailRailInterpolation`,
//! `interpolate_endpts_and_tangents`): the parabola from `tb` to `ta` tangent to both rails,
//! its middle control point `X` where they meet. On the two other supports the pin's
//! interpolation degenerates to the crossing (its `Mate` and `Setback` vertices coincide).
//! Other shapes (two supports with a gap, a crossing outside an edge) are not built here and
//! keep the vertex blend's refusal (`SizeNotRadius`).
//!
//! The corner face is the pin's (`create_corner_patch_default` with four edges,
//! `corner_blend_4`, then WR-547): the bicubically blended Coons patch of `K`'s, `A`'s and
//! `B`'s parallel arcs (exact rational quadratics) and the parabola, each side's cross
//! tangent the pin's tangent field, made tangent to the sides by WR-547's row projection
//! ([`crate::mixed::concave_nxn::pin_fill`], [`crate::mixed::tangent_sides`], one
//! implementation with the Mixed corner's). The rounds' curvatures differ where the arcs
//! meet, so no twist makes the patch exactly tangent there: it is G1 to the rounds and `T`
//! only to the fields' fit and WR-547's angle, and its ribs are Sampled
//! ([`Owed::MixedCorner`], the same proof owed: tangency of a Coons corner along sides of
//! different curvature). Its sides are exact: the patch meets every round on its exact arc.
//!
//! Not the pin's: the pin holds each law at its vertex value while it finds the corner and
//! stretches it over the trimmed round (`bug:variable-law-corner-stretched-law`), so its
//! crossings, ends and corner differ; here the laws are as asked and every point is the
//! asked laws' closed form.
//!
//! Work: three 2 x 2 solves and the choice of `T` (a few dozen flops) before any trace; at
//! the solve six rail trims, one Coons patch, WR-547's refinements (at most four), three
//! ribs' and one contact's pcurves.

// `!(gap <= reach)` refuses a NaN gap too
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::{Brep, FaceId, VertexId};
use scx_curve::Curve;
use scx_curve::{Curve2, Line2};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Surface, pcurve_of};

use crate::BlendAsk;
use crate::corner::{
    At, Contact, CornerError, CornerFace, SidesFrom, ask_of, end_on, ends_at, face_at,
};
use crate::geom::{FaceEnd, Rib};
use crate::law_ball::{Leg, leg};
use crate::mixed::algebra::{self, Crv};
use crate::mixed::concave_nxn::{FieldFit, FillBlend, NetEnd, net_patch, pin_fill};
use crate::mixed::round::{patch_of, to_curve};
use crate::mixed::tangent_sides::{On, tangent_to_sides};
use crate::plan::{Bend, Corner, CornerKind, Plan};

/// Pieces of each side's tangent-field fit (`pin_fill`; the pin's `approximate_tangent_field`
/// is adaptive). Measured on the block corner of a circle among G2 rounds (row `PF2327`): the
/// volume is `1.4e-3` off the 64-piece fill at 4 pieces (the Mixed corner's
/// `FIELD_PIECES`) and `7e-6` off at 8; the pin's own fit leaves it `1e-4` off.
const FIELD_PIECES: usize = 8;

/// One round's end: the station along its edge, its ball's centre there and its cone's unit
/// axis (the centre line's direction).
#[derive(Debug, Clone, Copy)]
struct End {
    centre: Point3,
    axis: Vec3,
}

/// The four-sided corner's points from the asked laws (module docs): `k`, `a`, `b` index the
/// corner's blended edges; `fa` and `fb` are `K`'s crossings with `A` and `B`, `ta` and `tb`
/// `A`'s and `B`'s rail ends on `T`, `x` their rails' crossing on `T`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Layout {
    k: usize,
    a: usize,
    b: usize,
    fa: Point3,
    fb: Point3,
    ta: Point3,
    tb: Point3,
    x: Point3,
    ends: [End; 3],
    /// `K`'s crossings are at two stations (rounds of unlike sections, row `PF2327`): its
    /// side runs across its round from `fa` to `fb`, the pin's cross section between two
    /// `RailXRail` vertices, not a parallel.
    across: bool,
}

/// The three legs of a convex corner of linear rolling-ball law rounds (or a constant radius
/// beside them) between planes, read from the asks and the edges: each leg's supports'
/// inward normals, its centre-line offset `w` and its rails' crossings with the others on
/// their shared supports (one 2 x 2 linear solve per support), each crossing inside both
/// edges. One reader for the four-sided corner ([`layout`]) and the law hole
/// ([`crate::law_hole`]).
pub(crate) struct Legs {
    pub(crate) rounds: [Leg; 3],
    /// The inward normal of the support between the other two legs, by the third leg's
    /// index.
    normals: [Vec3; 3],
    w: [Vec3; 3],
    /// Each pair's stations at their crossing: (0, 1), (1, 2), (0, 2).
    pairs: [(f64, f64); 3],
    pub(crate) vertex: Point3,
    pub(crate) tol: f64,
}

impl Legs {
    /// The legs at `corner` (module docs); `None` where it is not a convex meet of three such
    /// rounds, at least one a law, between planes, or a crossing is not inside its edges.
    pub(crate) fn read(
        body: &Brep,
        plan: &Plan,
        asks: &[BlendAsk],
        corner: &Corner,
    ) -> Option<Self> {
        if corner.kind()
            != (CornerKind::Meet {
                bend: Some(Bend::Convex),
            })
            || !corner.others().is_empty()
        {
            return None;
        }
        let v = corner.vertex();
        let [e0, e1, e2] = corner.blended() else {
            return None;
        };
        let legs = [*e0, *e1, *e2].map(|e| leg(body, plan, asks, e, v));
        let [Some(l0), Some(l1), Some(l2)] = legs else {
            return None;
        };
        let legs = [l0, l1, l2];
        // three radii of one kind are the constant-radius corner's (the setback route); of
        // unlike kinds, a circle among Gⁿ rounds, the pin sets none back
        // (`classify_setback`: one kind or none) and the corner is its convex N x N one
        // (row `PF2327`). A law has circle sections only ([`leg`]).
        let smooth = legs.iter().filter(|l| l.smooth).count();
        let law = legs.iter().any(|l| l.law);
        if !(law || (smooth > 0 && smooth < legs.len())) {
            return None;
        }
        let vertex = body.vertex(v)?.point();
        let tol = body.resolution().approx().mm();
        // the inward normal of the support through legs i and j, toward the third
        let normal = |i: usize, j: usize| -> Option<Vec3> {
            let (li, lj, lk) = (legs.get(i)?, legs.get(j)?, legs.get(3 - i - j)?);
            let n = li.dir.cross(lj.dir).normalized()?.as_vec();
            let side = n.dot(lk.dir);
            (side.abs() > 1e-9).then(|| if side > 0.0 { n } else { -n })
        };
        let normals = [normal(1, 2)?, normal(0, 2)?, normal(0, 1)?];
        let mut out = Self {
            rounds: legs,
            normals,
            w: [Vec3::new(0.0, 0.0, 0.0); 3],
            pairs: [(0.0, 0.0); 3],
            vertex,
            tol,
        };
        // w_i = (n_f + n_g) / (1 + n_f . n_g) over leg i's two supports
        for i in 0..3 {
            let (nf, ng) = (out.n(i, (i + 1) % 3)?, out.n(i, (i + 2) % 3)?);
            *out.w.get_mut(i)? = (nf + ng) * (1.0 / (1.0 + nf.dot(ng)));
        }
        out.pairs = [out.cross(0, 1)?, out.cross(1, 2)?, out.cross(0, 2)?];
        Some(out)
    }

    /// The inward normal of the support between legs `i` and `j`.
    pub(crate) fn n(&self, i: usize, j: usize) -> Option<Vec3> {
        self.normals.get(3 - i - j).copied()
    }

    /// Leg `i`'s asked radius at station `s`.
    pub(crate) fn radius(&self, i: usize, s: f64) -> Option<f64> {
        let l = self.rounds.get(i)?;
        Some(l.at_vertex + l.slope * s)
    }

    /// Leg `i`'s foot on the support of inward normal `nf` at station `s`.
    pub(crate) fn foot(&self, i: usize, nf: Vec3, s: f64) -> Option<Point3> {
        let l = self.rounds.get(i)?;
        Some(self.vertex + l.dir * s + (*self.w.get(i)? - nf) * self.radius(i, s)?)
    }

    /// Leg `i`'s rail on the support of inward normal `nf`: its direction per unit station,
    /// away from the vertex (the derivative of [`Self::foot`], the same at every station:
    /// a linear law's rail on a plane is a line).
    pub(crate) fn rail(&self, i: usize, nf: Vec3) -> Option<Vec3> {
        let l = self.rounds.get(i)?;
        Some(l.dir + (*self.w.get(i)? - nf) * l.slope)
    }

    /// Leg `i`'s ball centre at station `s` and its cone's unit axis (the centre line's
    /// direction).
    pub(crate) fn centre_line(&self, i: usize, s: f64) -> Option<(Point3, Vec3)> {
        let (l, wi) = (self.rounds.get(i)?, *self.w.get(i)?);
        Some((
            self.vertex + l.dir * s + wi * self.radius(i, s)?,
            (l.dir + wi * l.slope).normalized()?.as_vec(),
        ))
    }

    /// How far leg `i`'s ball centre moves per unit station along its edge: `|d + k w|`.
    pub(crate) fn speed(&self, i: usize) -> Option<f64> {
        let l = self.rounds.get(i)?;
        Some((l.dir + *self.w.get(i)? * l.slope).length())
    }

    /// The stations of legs `i` and `j` where their rails cross on their shared support,
    /// each inside its edge with a radius above the tolerance.
    fn cross(&self, i: usize, j: usize) -> Option<(f64, f64)> {
        let nf = self.n(i, j)?;
        let (li, lj) = (self.rounds.get(i)?, self.rounds.get(j)?);
        let (ui, uj) = (*self.w.get(i)? - nf, *self.w.get(j)? - nf);
        // s (d_i + k_i u_i) - t (d_j + k_j u_j) = a_j u_j - a_i u_i, in the face's plane
        let p = li.dir + ui * li.slope;
        let q = -(lj.dir + uj * lj.slope);
        let rhs = uj * lj.at_vertex - ui * li.at_vertex;
        let det = p.cross(q).dot(nf);
        if !(det.abs() > 1e-12) {
            return None;
        }
        let s = rhs.cross(q).dot(nf) / det;
        let t = p.cross(rhs).dot(nf) / det;
        let tol = self.tol;
        let inside = |l: &Leg, s: f64| s > 0.0 && s < l.length && l.at_vertex + l.slope * s > tol;
        (inside(li, s) && inside(lj, t)).then_some((s, t))
    }

    /// Leg `i`'s station at its crossing with leg `j`.
    pub(crate) fn st(&self, i: usize, j: usize) -> Option<f64> {
        let (slot, first) = match (i, j) {
            (0, 1) => (0, true),
            (1, 0) => (0, false),
            (1, 2) => (1, true),
            (2, 1) => (1, false),
            (0, 2) => (2, true),
            (2, 0) => (2, false),
            _ => return None,
        };
        let (s, t) = *self.pairs.get(slot)?;
        Some(if first { s } else { t })
    }
}

/// The layout of the convex corner `corner` of three linear rolling-ball law rounds between
/// planes, where exactly the four-sided shape holds (module docs); `None` otherwise (also
/// where the three end balls are one, [`crate::law_ball`]'s).
pub(crate) fn layout(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<Layout> {
    let g = Legs::read(body, plan, asks, corner)?;
    let tol = g.tol;
    // constant radii of unlike sections (row `PF2327`): `K` may meet `A` and `B` at two
    // stations, the pin's convex N x N corner without a setback, its side the cross section
    // between the two crossings
    let constant = !g.rounds.iter().any(|l| l.law);
    let n = |i: usize, j: usize| g.n(i, j);
    let foot = |i: usize, nf: Vec3, s: f64| g.foot(i, nf, s);
    let st = |i: usize, j: usize| g.st(i, j);
    let mut found = None;
    for (a, b) in [(0, 1), (1, 2), (0, 2)] {
        let k = 3 - a - b;
        let (n_ak, n_t) = (n(a, k)?, n(a, b)?);
        // K ends on both its crossings (its feet there on one parallel); A and B end on
        // theirs with K, past their own on T
        let k_both = foot(k, n_ak, st(k, a)?)?.distance(foot(k, n_ak, st(k, b)?)?) <= tol;
        let past = |i: usize, j: usize| -> Option<bool> {
            let (end, own) = (st(i, k)?, st(i, j)?);
            Some(end > own && foot(i, n_t, end)?.distance(foot(i, n_t, own)?) > tol)
        };
        if (k_both || constant) && past(a, b)? && past(b, a)? {
            if found.is_some() {
                return None;
            }
            found = Some((k, a, b));
        }
    }
    let (k, a, b) = found?;
    let (n_ak, n_bk, n_t) = (n(a, k)?, n(b, k)?, n(a, b)?);
    let across = !(foot(k, n_ak, st(k, a)?)?.distance(foot(k, n_ak, st(k, b)?)?) <= tol);
    let (sk, sa, sb) = (0.5 * (st(k, a)? + st(k, b)?), st(a, k)?, st(b, k)?);
    let (fa, fb) = if across {
        (foot(k, n_ak, st(k, a)?)?, foot(k, n_bk, st(k, b)?)?)
    } else {
        (foot(k, n_ak, sk)?, foot(k, n_bk, sk)?)
    };
    // A's and B's feet there are K's (the crossings), to the tolerance
    if !(foot(a, n_ak, sa)?.distance(fa) <= tol) || !(foot(b, n_bk, sb)?.distance(fb) <= tol) {
        return None;
    }
    let ta = foot(a, n_t, sa)?;
    let tb = foot(b, n_t, sb)?;
    let x = foot(a, n_t, st(a, b)?)?;
    let end = |i: usize, s: f64| -> Option<End> {
        let (centre, axis) = g.centre_line(i, s)?;
        Some(End { centre, axis })
    };
    let mut ends = [end(k, sk)?; 3];
    for (i, s) in [(k, sk), (a, sa), (b, sb)] {
        *ends.get_mut(i)? = end(i, s)?;
    }
    Some(Layout {
        k,
        a,
        b,
        fa,
        fb,
        ta,
        tb,
        x,
        ends,
        across,
    })
}

/// Whether `corner` is the four-sided law corner ([`layout`]).
pub(crate) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    layout(body, plan, asks, corner).is_some()
}

/// The exact rational quadratic of the circle arc about `centre` from `p` to `q` (less than
/// a half turn), over `[0, 1]`, in homogeneous coordinates.
pub(crate) fn arc_crv(centre: Point3, p: Point3, q: Point3) -> Result<Crv, CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let rr = wp.dot(wp);
    let cos = wp.dot(wq) / rr;
    // cos of the half angle, the middle weight
    let half = (0.5 * (1.0 + cos)).sqrt();
    if !(half > 1e-6) {
        return Err(CornerError::Wide);
    }
    let mid = (wp + wq) * 0.5;
    let middle = centre + mid * (1.0 / (half * half));
    Ok(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            algebra::point(p, 1.0),
            algebra::point(middle, half),
            algebra::point(q, 1.0),
        ]],
    })
}

/// A side on a round and, on a net round, its own patch and its pcurve there (row
/// `PF2327`).
struct Side {
    crv: Crv,
    /// On a net round: the net's patch the side lies on, as a surface, and the side's
    /// pcurve, the line in the net's parameters (the same on the net itself).
    net: Option<(Arc<Surface>, Curve2)>,
}

/// A net round's side from rail end `from` to rail end `to` (row `PF2327`, as the concave
/// corner's on a net round, row `PF1717`): the line between the two points' parameters on
/// the net ([`net_patch`]) composed with the net's patch exactly ([`algebra::compose`]), so
/// the side lies on the round, its pcurve that line. Between two rail ends at one station
/// it is the net's own section there (constant `u`); between `K`'s two crossings it is the
/// pin's cross section between two `RailXRail` vertices (`calc_cross_section`,
/// `create_uv_curve_on_face`, which lifts the line in the round's parameters by a fit).
fn net_side(
    f: &crate::BlendFace,
    from: (FaceId, Point3),
    to: (FaceId, Point3),
    reach: f64,
) -> Result<Side, CornerError> {
    let (srf, p0, p1) =
        net_patch(f, from, NetEnd::At(to.0, to.1), reach).ok_or(CornerError::Patch)?;
    let line = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![[p0[0], p0[1], 0.0, 1.0], [p1[0], p1[1], 0.0, 1.0]]],
    };
    let crv = algebra::compose(&srf, &line).map_err(|_| CornerError::Patch)?;
    let patch = algebra::srf_to_bspline(&srf).map_err(|_| CornerError::Patch)?;
    let pc = Line2::new(
        Point2::new(p0[0], p0[1]),
        Vec2::new(p1[0] - p0[0], p1[1] - p0[1]),
    )
    .map_err(|_| CornerError::Patch)?;
    Ok(Side {
        crv,
        net: Some((Arc::new(Surface::Nurbs(Arc::new(patch))), Curve2::Line(pc))),
    })
}

/// `K`'s side across its cylinder from `p` to `q` (row `PF2327`): the line between the two
/// points' parameters on its exact rational Bezier patch ([`patch_of`]), `u` the height
/// along the axis, `v` 0 at `p`'s rail and 1 at `q`'s, composed with the patch exactly.
fn cylinder_across(f: &crate::BlendFace, p: Point3, q: Point3) -> Result<Crv, CornerError> {
    let Surface::Cylinder(c) = &f.surface else {
        return Err(CornerError::Faces);
    };
    let srf = patch_of(&f.surface, f.lead(), p, q).map_err(|_| CornerError::Patch)?;
    let fr = c.frame();
    let h = |x: Point3| (x - fr.origin()).dot(fr.z().as_vec());
    let line = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![[h(p), 0.0, 0.0, 1.0], [h(q), 1.0, 0.0, 1.0]]],
    };
    algebra::compose(&srf, &line).map_err(|_| CornerError::Patch)
}

/// Solves the four-sided law corner at `v` ([`layout`]): each round trimmed at its parallel
/// through its end feet and ended on that parallel's arc, the parabola on `T` between `A`'s
/// and `B`'s rail ends a contact, and the pin's Coons patch between the four. `None` where
/// the corner is not such a one.
///
/// # Errors
///
/// [`CornerError::Faces`] for a face end that is not a cone's or rails not on the layout's
/// supports; [`CornerError::Apart`] where a trimmed rail end stands off the layout's point by
/// more than `reach`; [`CornerError::Patch`] where the Coons patch is not made;
/// [`CornerError::Trim`], [`CornerError::Wide`] and [`CornerError::Pcurve`] as the ball
/// corner's.
pub(crate) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<Option<CornerFace>, CornerError> {
    let Some(corner) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return Ok(None);
    };
    let Some(lay) = layout(body, plan, asks, corner) else {
        return Ok(None);
    };
    let blended = corner.blended().to_vec();
    let at: Vec<At> = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    // each round's face end, by its blended edge's index
    let mut xs: [Option<At>; 3] = [None; 3];
    for &x in &at {
        let edge = face_at(all, x)?.at_vertex(body, v);
        let i = blended
            .iter()
            .position(|&e| e == edge)
            .ok_or(CornerError::Faces)?;
        let slot = xs.get_mut(i).ok_or(CornerError::Faces)?;
        if slot.is_some() {
            return Err(CornerError::Faces);
        }
        *slot = Some(x);
    }
    let [Some(x0), Some(x1), Some(x2)] = xs else {
        return Err(CornerError::Faces);
    };
    let xs = [x0, x1, x2];
    let (k, a, b) = (lay.k, lay.a, lay.b);
    // each round's two end feet
    let feet = |i: usize| -> [Point3; 2] {
        if i == k {
            [lay.fa, lay.fb]
        } else if i == a {
            [lay.fa, lay.ta]
        } else {
            [lay.fb, lay.tb]
        }
    };
    // whether each round's section is a Gⁿ one (row `PF2327`): its face is a net
    let smooth = |i: usize| -> Result<bool, CornerError> {
        let e = *blended.get(i).ok_or(CornerError::Faces)?;
        let ask = ask_of(plan, asks, e).ok_or(CornerError::Faces)?;
        Ok(matches!(ask.section, Section::Smooth { .. }))
    };
    // each round's parallel's centre, its surface and its trimmed rail ends on their faces
    let mut arcs: Vec<Option<(Point3, Arc<Surface>)>> = vec![None, None, None];
    let mut ends_on: Vec<Vec<(FaceId, Point3)>> = vec![Vec::new(); 3];
    let mut top = None;
    for i in 0..3 {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let f = face_at(all, x)?;
        // a cone, or a constant radius's cylinder (slope 0); a Gⁿ round's net
        if !smooth(i)? && !matches!(f.surface, Surface::Cone(_) | Surface::Cylinder(_)) {
            return Err(CornerError::Faces);
        }
        let (surface, edge) = (f.surface.clone(), f.lead());
        let end = *lay.ends.get(i).ok_or(CornerError::Faces)?;
        let [p0, p1] = feet(i);
        // the parallel's centre: on the axis, level with the feet
        let h = 0.5 * ((p0 - end.centre).dot(end.axis) + (p1 - end.centre).dot(end.axis));
        let centre = end.centre + end.axis * h;
        let mut trimmed = Vec::with_capacity(2);
        for r in &mut f.rails {
            // `K` across its round: each rail at its own crossing, the one its line runs
            // through
            let at = if i == k && lay.across {
                // a line, or a Gⁿ round's straight rail run at its proved rate
                let o = r.curve.point(r.over.min());
                let rate = crate::corner::straight_rate(&r.curve, r.over, res.zone().mm());
                let near = |q: Point3| match rate {
                    Some(u) => (q - o).cross(u).length() / u.length(),
                    None => f64::INFINITY,
                };
                if near(p0) <= near(p1) { p0 } else { p1 }
            } else {
                centre
            };
            let p = crate::corner::trim_rail(body, &surface, r, x.2, at, end.axis, res, edge)?;
            trimmed.push((r.face, p));
        }
        for &want in &[p0, p1] {
            let gap = trimmed
                .iter()
                .map(|(_, p)| p.distance(want))
                .fold(f64::INFINITY, f64::min);
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        // T: the face A's rail ends on at ta (and B's at tb)
        if i == a || i == b {
            let want = if i == a { lay.ta } else { lay.tb };
            let on = trimmed
                .iter()
                .find(|(_, p)| p.distance(want) <= reach)
                .map(|(f, _)| *f)
                .ok_or(CornerError::Faces)?;
            match top {
                None => top = Some(on),
                Some(t) if t == on => {}
                Some(_) => return Err(CornerError::Faces),
            }
        }
        if let Some(slot) = arcs.get_mut(i) {
            *slot = Some((centre, Arc::new(surface)));
        }
        if let Some(slot) = ends_on.get_mut(i) {
            *slot = trimmed;
        }
    }
    let top = top.ok_or(CornerError::Faces)?;
    let support = body.face(top).ok_or(CornerError::Faces)?.surface().clone();
    if !matches!(support, Surface::Plane(_)) {
        return Err(CornerError::Faces);
    }
    let centre_of = |i: usize| -> Result<(Point3, Arc<Surface>), CornerError> {
        arcs.get(i)
            .and_then(Option::as_ref)
            .map(|(c, s)| (*c, Arc::clone(s)))
            .ok_or(CornerError::Faces)
    };
    let (ck, sk) = centre_of(k)?;
    let (ca, sa) = centre_of(a)?;
    let (cb, sb) = centre_of(b)?;
    // round i's side from p to q: its parallel's arc; on a Gⁿ round's net the line between
    // the two rail ends in its parameters ([`net_side`]); `K` crossed at two stations the
    // cross section between them
    let mut side = |i: usize, centre: Point3, p: Point3, q: Point3| -> Result<Side, CornerError> {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let rails = ends_on.get(i).ok_or(CornerError::Faces)?;
        let face_of = |want: Point3| -> Result<FaceId, CornerError> {
            rails
                .iter()
                .find(|(_, at)| at.distance(want) <= reach)
                .map(|(f, _)| *f)
                .ok_or(CornerError::Faces)
        };
        let f = face_at(all, x)?;
        if smooth(i)? {
            return net_side(f, (face_of(p)?, p), (face_of(q)?, q), reach);
        }
        let crv = if i == k && lay.across {
            cylinder_across(f, p, q)?
        } else {
            arc_crv(centre, p, q)?
        };
        Ok(Side { crv, net: None })
    };
    // the sides as the Mixed corner orders them: K fb to fa (v = 0), T tb to ta (v = 1),
    // B fb to tb (u = 0), A fa to ta (u = 1)
    let side_k = side(k, ck, lay.fb, lay.fa)?;
    let side_a = side(a, ca, lay.fa, lay.ta)?;
    let side_b = side(b, cb, lay.fb, lay.tb)?;
    let conic = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            algebra::point(lay.tb, 1.0),
            algebra::point(lay.x, 1.0),
            algebra::point(lay.ta, 1.0),
        ]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(CornerError::Patch)?;
    let nurbs = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(|_| CornerError::Patch)?,
        )))
    };
    let (curve_k, curve_t, curve_b, curve_a) = (
        nurbs(&side_k.crv)?,
        nurbs(&conic)?,
        nurbs(&side_b.crv)?,
        nurbs(&side_a.crv)?,
    );
    let support = Arc::new(support);
    let uv = |c: &Curve, s: &Surface| pcurve_of(c, s, unit, res).map_err(CornerError::Pcurve);
    // each side's support and its pcurve there: a net round's own patch and line
    let on_round = |side: &Side, curve: &Curve, s: &Arc<Surface>| match &side.net {
        Some((patch, pc)) => Ok(Some((Arc::clone(patch), pc.clone()))),
        None => Ok::<_, CornerError>(Some((Arc::clone(s), uv(curve, s)?))),
    };
    let on: On = [
        on_round(&side_k, &curve_k, &sk)?,
        Some((Arc::clone(&support), uv(&curve_t, &support)?)),
        on_round(&side_b, &curve_b, &sb)?,
        on_round(&side_a, &curve_a, &sa)?,
    ];
    let srf = pin_fill(
        [&side_k.crv, &conic, &side_b.crv, &side_a.crv],
        on.clone(),
        FieldFit::Even(FIELD_PIECES),
        FillBlend::Euclidean,
    )
    .map_err(|_| CornerError::Patch)?;
    // perf: on a circle among Gn rounds the corner costs 1.7x to 3.9x the pin's op, most of it
    // the interval enclosures of this patch and the nets downstream (row `SD241`)
    let face = Surface::Nurbs(Arc::new(
        tangent_to_sides(&srf, &on, crate::MixedPatch::Current).map_err(|_| CornerError::Patch)?,
    ));
    // tangent to the rounds and T only to the fields' fit and WR-547's angle (module docs)
    let acc = Accuracy::new(Length::from_mm(reach)).ok_or(CornerError::Patch)?;
    let sampled = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let mut ribs = Vec::with_capacity(3);
    // each rib the side itself over [0, 1] (exact: the arc as a rational quadratic), so its
    // pcurve on the patch is a side of the patch's domain; on a net round its pcurve there
    // is the side's line in the net's parameters (row `PF2327`)
    let sides = [
        (k, &curve_k, &side_k),
        (a, &curve_a, &side_a),
        (b, &curve_b, &side_b),
    ];
    for (slot, (i, curve, side)) in sides.into_iter().enumerate() {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        match &side.net {
            None => end_on(all, x, v, slot, curve, unit, &face, res, &mut ribs)?,
            Some((_, pc)) => {
                let on_corner = pcurve_of(curve, &face, unit, res).map_err(CornerError::Pcurve)?;
                ribs.push((slot, on_corner));
                if let Some(end) = face_at(all, x)?.ends.get_mut(x.2) {
                    *end = FaceEnd::Rounded {
                        vertex: v,
                        slot,
                        rib: Rib {
                            curve: curve.clone(),
                            over: unit,
                            on_blend: pc.clone(),
                            on_face: None,
                            sampled: None,
                            grown: None,
                            stands: None,
                            standoff: None,
                            corner: None,
                        },
                    };
                }
            }
        }
        if let Some(FaceEnd::Rounded { rib, .. }) = face_at(all, x)?.ends.get_mut(x.2) {
            rib.sampled = Some(Arc::clone(&sampled));
        }
    }
    // the parabola tb to ta on T
    let contact = Contact {
        on_face_stands: None,
        face: top,
        on_corner: pcurve_of(&curve_t, &face, unit, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve_t, &support, unit, res).map_err(CornerError::Pcurve)?,
        curve: curve_t,
        over: unit,
    };
    let like = *xs.get(a).ok_or(CornerError::Faces)?;
    Ok(Some(CornerFace {
        vertex: v,
        surface: face,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: false,
    }))
}
