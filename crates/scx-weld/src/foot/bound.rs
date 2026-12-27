// Written for solidcorex. Apache-2.0.
//! The bound on a bead's sagitta over a joint, enclosed rather than sampled (the pin's
//! `bound_over`, `least_bound`, `part_bound` and `toe_bound_over`, #15129).
//!
//! The joint's span is cut into pieces at both sides' toes, as the feet's proof cuts it
//! ([`Joint::side_pieces`]), and each foot proved over each piece ([`Joint::prove_piece`],
//! no chains), a piece not proved halved [`PROOF_HALVINGS`] times at most. Over each part,
//! the leader, both feet and the supports' normals are enclosed in intervals: the leader's
//! jet over the part, and each foot's parameters on its piece's path, the piece's middle
//! plus its slope times `t − t̃` plus its held box, through the support's point and
//! partials there ([`proof::jet1`]). The bound at
//! each toe is composed from them as [`Joint::station_bound`] reads it at a station. A part
//! is halved at a new pair of toes and its feet proved again over each half, so the held
//! boxes shrink with it. The pin encloses the feet as Taylor models over its supports'
//! NURBS forms and polishes them over the part; scx re-proves the halves in plain
//! intervals instead.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::taylor_model::TmN;
use scx_num::vector3d::Vec3;

use super::proof::{self, LegLaw, PROOF_HALVINGS, PiecePath, Toe};
use super::{Joint, Support};
use crate::error::BeadError;

/// How close below the least bound over a span [`Joint::bound_over`] comes, as a share of
/// it, where no limit runs out (the pin's `BOUND_SHARE`).
const BOUND_SHARE: f64 = 1e-4;

/// The most times a part of a span is halved (the pin's `BOUND_HALVINGS`).
pub(super) const BOUND_HALVINGS: usize = 12;

/// The most parts per proved part a span is enclosed over before the halving stops: the
/// pin's `BOUND_PARTS` (16) for each eighth of the leg along the joint. Proved parts start at a
/// quarter of the leg since #33999, half as many as before, and the pin's Taylor models still
/// close on the least bound within that limit; these plain-interval enclosures took 16 parts an
/// eighth, so 32 a quarter keeps them the parts they had per length of joint (with 16 the fit
/// named past a rod's sagitta bound fell 5e-4 below it).
const BOUND_PARTS: usize = 32;

/// Which bound a toe gives (the pin's `ArcBound`): a concave arc, `(c / 2) tan(β / 2)`, or
/// a convex arc's overhang bound, `(c / 2) tan((π / 2 − β) / 2)`.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ArcBound {
    Concave,
    Overhang,
}

/// Why no lower end is enclosed over a span.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum BoundMiss {
    /// A side's toe is not made at the legs, or its feet are not proved over a piece.
    NotProved,
    /// A part is not enclosed after [`BOUND_HALVINGS`] halvings, or the span has no part.
    NotEnclosed,
}

/// A part of a span both sides' feet are proved over: its ends' toes on each side and each
/// foot's path.
#[derive(Clone, Copy)]
pub(super) struct Part {
    pub(super) ends: [[Toe; 2]; 2],
    pub(super) paths: [PiecePath; 2],
}

impl Part {
    /// The part's parameters, in order.
    pub(super) fn span(&self) -> (f64, f64) {
        let [[a, _], [b, _]] = &self.ends;
        (a.t.min(b.t), a.t.max(b.t))
    }
}

/// A part enclosed in [`Joint::least_bound`]'s queue, the least lower end first: `kept`
/// where it holds the lower end of the part it was cut from, its own not enclosed.
struct Open {
    lower: f64,
    part: Part,
    depth: usize,
    kept: bool,
}

impl Open {
    const fn new(lower: f64, part: &Part, depth: usize, kept: bool) -> Self {
        Self {
            lower,
            part: *part,
            depth,
            kept,
        }
    }
}

impl PartialEq for Open {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Open {}

impl PartialOrd for Open {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Open {
    /// Reversed, so the heap's greatest is the least lower end.
    fn cmp(&self, other: &Self) -> Ordering {
        other.lower.total_cmp(&self.lower)
    }
}

impl Joint<'_> {
    /// A lower end of the bound on `|sagitta|` ([`Joint::station_bound`], on `sagitta`'s
    /// side) over every parameter of `span`, at the legs `legs`, and the middle of the part
    /// it was found on (the pin's `bound_over`). Within [`BOUND_SHARE`] of `upper` where the
    /// least bound is near it and no limit runs out; further below otherwise, and still a
    /// lower end. `upper` is the least bound read at the check stations, no less than the
    /// least bound over the span.
    ///
    /// # Errors
    ///
    /// Budget and stop.
    pub(super) fn bound_over(
        &self,
        legs: [f64; 2],
        sagitta: f64,
        span: [f64; 2],
        upper: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(f64, f64), BoundMiss>, BeadError> {
        let law = LegLaw::whole(legs);
        let [a, b] = span;
        // both sides on one partition, their parameters matched
        let Some(paired) = self.paired_pieces(law, a, b, budget, cx)? else {
            return Ok(Err(BoundMiss::NotProved));
        };
        let mut work: Vec<([[Toe; 2]; 2], usize)> =
            paired.into_iter().map(|ends| (ends, 0)).collect();
        let mut parts = Vec::with_capacity(work.len());
        while let Some((ends, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            if let Some(part) = self.prove_part(&ends, legs) {
                parts.push(part);
                continue;
            }
            if depth >= PROOF_HALVINGS {
                return Ok(Err(BoundMiss::NotProved));
            }
            let Some(mid) = self.middle_toes(&ends, legs, budget, cx)? else {
                return Ok(Err(BoundMiss::NotProved));
            };
            let [from, to] = ends;
            work.push(([mid, to], depth + 1));
            work.push(([from, mid], depth + 1));
        }
        let arc = if sagitta < 0.0 {
            ArcBound::Concave
        } else {
            ArcBound::Overhang
        };
        self.least_bound(&parts, arc, upper, budget, cx)
    }

    /// Both sides' feet proved over the piece between the toes `ends`, at the legs `legs`.
    pub(super) fn prove_part(&self, ends: &[[Toe; 2]; 2], legs: [f64; 2]) -> Option<Part> {
        let [from, to] = ends;
        let mut paths = [None; 2];
        for (i, path) in paths.iter_mut().enumerate() {
            let (a, b, &z) = (from.get(i)?, to.get(i)?, legs.get(i)?);
            *path = Some(self.prove_piece(i, a, b, Ivl::from(z))?);
        }
        let [Some(one), Some(two)] = paths else {
            return None;
        };
        Some(Part {
            ends: *ends,
            paths: [one, two],
        })
    }

    /// Both sides' toes at the middle of the piece between `ends`, each from its toe at the
    /// piece's start; `None` where one is not made.
    pub(super) fn middle_toes(
        &self,
        ends: &[[Toe; 2]; 2],
        legs: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[Toe; 2]>, BeadError> {
        let [from, to] = ends;
        let mut out = *from;
        for (i, toe) in out.iter_mut().enumerate() {
            let (Some(a), Some(b), Some(&z)) = (from.get(i), to.get(i), legs.get(i)) else {
                return Ok(None);
            };
            let m = 0.5 * (a.t + b.t);
            match self.side_toe(i, m, z, Some(a), budget, cx)? {
                Ok(s) => *toe = s,
                Err(_) => return Ok(None),
            }
        }
        Ok(Some(out))
    }

    /// The least lower end over `parts` and the middle of the part it was found on (the
    /// pin's `least_bound`). Each part is enclosed first, a part not enclosed halved
    /// [`BOUND_HALVINGS`] times at most and refused after. Then the part of the least lower
    /// end is halved and its halves enclosed again, the least first, until that least is
    /// within [`BOUND_SHARE`] of `upper`, its part was halved [`BOUND_HALVINGS`] times, or
    /// [`BOUND_PARTS`] parts a proved part are enclosed: it is then the least lower end over
    /// the span. A half not enclosed keeps the lower end of the part it was cut from, which
    /// holds over it, and is not halved again. The pin halves every part not yet near in
    /// each round; the least first spends the same limit where the least bound is, so the
    /// parts' plain-interval enclosures close on it as the pin's Taylor models do.
    fn least_bound(
        &self,
        parts: &[Part],
        arc: ArcBound,
        upper: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(f64, f64), BoundMiss>, BeadError> {
        let legs = self.legs();
        let mut enclosed = 0_usize;
        let mut open: BinaryHeap<Open> = BinaryHeap::new();
        // every part enclosed first, halved where it is not
        let mut work: Vec<(Part, usize)> = parts.iter().map(|&p| (p, 0)).collect();
        while let Some((part, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            enclosed += 1;
            if let Some(lower) = self.part_bound(&part, arc) {
                open.push(Open::new(lower, &part, depth, false));
                continue;
            }
            if depth >= BOUND_HALVINGS {
                return Ok(Err(BoundMiss::NotEnclosed));
            }
            let Some([a, b]) = self.halves(&part, legs, budget, cx)? else {
                return Ok(Err(BoundMiss::NotEnclosed));
            };
            work.push((b, depth + 1));
            work.push((a, depth + 1));
        }
        let limit = BOUND_PARTS * parts.len();
        while let Some(least) = open.pop() {
            cx.stop.check()?;
            let (from, to) = least.part.span();
            let near = !upper.is_finite() || least.lower >= upper - BOUND_SHARE * upper.abs();
            let halves = if least.kept || near || least.depth >= BOUND_HALVINGS || enclosed >= limit
            {
                None
            } else {
                self.halves(&least.part, legs, budget, cx)?
            };
            let Some(halves) = halves else {
                return Ok(Ok((least.lower, 0.5 * (from + to))));
            };
            for half in halves {
                budget.charge(1)?;
                enclosed += 1;
                // (no lower than the part it was cut from, whose lower end holds here too)
                open.push(match self.part_bound(&half, arc) {
                    Some(lower) => Open::new(lower.max(least.lower), &half, least.depth + 1, false),
                    None => Open::new(least.lower, &half, least.depth + 1, true),
                });
            }
        }
        Ok(Err(BoundMiss::NotEnclosed))
    }

    /// `part` halved at new toes, each half's feet proved again; `None` where a toe is not
    /// made or a half's feet not proved.
    fn halves(
        &self,
        part: &Part,
        legs: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<[Part; 2]>, BeadError> {
        let Some(mid) = self.middle_toes(&part.ends, legs, budget, cx)? else {
            return Ok(None);
        };
        let [from, to] = part.ends;
        Ok(self
            .prove_part(&[from, mid], legs)
            .zip(self.prove_part(&[mid, to], legs))
            .map(|(a, b)| [a, b]))
    }

    /// A lower end of the bound over `part` (the pin's `part_bound`): the least of the two
    /// toes' ([`toe_bound_over`]). `None` where any of it is not enclosed.
    ///
    /// The leader, each foot and its support's normal are models of degree 2 in `τ` over
    /// `[-1, 1]`, `t = t̃ + h τ` the part's parameter: the leader by its jet at `t̃` and its
    /// next derivative over the part, and each foot polished from its piece's path
    /// ([`foot_over`]). The leader's rates are read over the part's inside, on one of
    /// its spans (the pin cuts its parts at the leader's knots and reads the span at the
    /// part's start; the bound reads the tangent's direction only, continuous at a knot).
    fn part_bound(&self, part: &Part, arc: ArcBound) -> Option<f64> {
        let (root, tangent, [(f1, n1), (f2, n2)]) = self.feet_models(part)?;
        let one = toe_bound_over(f1, f2, n1, root, tangent, arc)?;
        let two = toe_bound_over(f2, f1, n2, root, tangent, arc)?;
        let lower = one.min(two);
        lower.is_finite().then_some(lower)
    }

    /// The leader, its derivative, and each foot with its support's normal over `part`, as
    /// [`Joint::part_bound`] says. `None` where a foot is not enclosed.
    pub(super) fn feet_models(&self, part: &Part) -> Option<PartModels> {
        let (from, to) = part.span();
        let tm = 0.5 * (from + to);
        let h = Ivl::from(0.5 * (to - from));
        let at = self.curve.enclose_derivs_over::<2>(Ivl::from(tm));
        let over = self
            .curve
            .enclose_derivs_over::<3>(Ivl::new(from.next_up(), to.next_down()));
        let ([e1, e2], [_, e2o, e3o]) = (at.d, over.d);
        let half = Ivl::from(0.5) * h * h;
        let root = series([at.point.to_vec(), e1 * h, e2o * half]);
        let tangent = series([e1, e2 * h, e3o * half]);
        let [s1, s2] = &self.supports;
        let [p1, p2] = &part.paths;
        let one = foot_over(s1, p1, h, root, tangent)?;
        let two = foot_over(s2, p2, h, root, tangent)?;
        Some((root, tangent, [one, two]))
    }
}

/// The leader's point and derivative over a part, and each foot with its support's normal
/// ([`Joint::feet_models`]).
pub(super) type PartModels = (Vec3<Model>, Vec3<Model>, [(Vec3<Model>, Vec3<Model>); 2]);

/// A model of degree 2 in the part's `τ` ([`Joint::part_bound`]).
pub(super) type Model = TmN<3>;

/// The steps of Newton's method [`foot_over`] takes for the foot's polynomial (the pin's
/// `TUBE_POLISH`).
const TUBE_POLISH: usize = 3;

/// The steps of Krawczyk's operator [`foot_over`] narrows the foot's tube by (the pin's
/// `TUBE_STEPS`).
const TUBE_STEPS: usize = 3;

/// The vector of models with the coefficients `c` (each an enclosure), no remainder.
pub(super) fn series(c: [Vec3<Ivl>; 3]) -> Vec3<Model> {
    let [a, b, d] = c;
    let one = |x: Ivl, y: Ivl, z: Ivl| Model::from_poly(&[x, y, z], Ivl::from(0.0));
    Vec3::new(one(a.x, b.x, d.x), one(a.y, b.y, d.y), one(a.z, b.z, d.z))
}

/// `v m`, component by component.
fn times(v: Vec3<Ivl>, m: Model) -> Vec3<Model> {
    Vec3::new(m.scale(v.x), m.scale(v.y), m.scale(v.z))
}

/// Support `sup`'s point and first partials at the parameters `(u, v)`, models about the
/// point `mid` (the pin's `nurbs_partials_tm`, by Taylor's theorem with the remainder over
/// the box the models reach): the point to order 2 and the partials to order 1 from `mid`,
/// the last order's partials over the box that holds `mid` and the models' ranges, so over
/// every segment from `mid` to them.
fn surface_at(
    sup: &Support<'_>,
    mid: [f64; 2],
    u: Model,
    v: Model,
) -> Option<(Vec3<Model>, Vec3<Model>, Vec3<Model>)> {
    let [m0, m1] = mid.map(Ivl::from);
    let [n0, n1] = mid.map(|m| Ivl::from(-m));
    let (du, dv) = (u.add_ivl(n0), v.add_ivl(n1));
    let at = proof::jet2(sup, m0, m1)?;
    let over = proof::jet2(sup, u.range().hull(m0), v.range().hull(m1))?;
    let half = Ivl::from(0.5);
    let p = constant(at.p)
        + times(at.su, du)
        + times(at.sv, dv)
        + times(over.suu * half, du * du)
        + times(over.suv, du * dv)
        + times(over.svv * half, dv * dv);
    let su = constant(at.su) + times(over.suu, du) + times(over.suv, dv);
    let sv = constant(at.sv) + times(over.suv, du) + times(over.svv, dv);
    Some((p, su, sv))
}

/// The constant vector `v` as models.
fn constant(v: Vec3<Ivl>) -> Vec3<Model> {
    Vec3::new(
        Model::constant(v.x),
        Model::constant(v.y),
        Model::constant(v.z),
    )
}

/// Support `sup`'s foot over a part and its normal `S_u × S_v` there, models in the part's
/// `τ` (the pin's `foot_on_cell`), `h` the part's half width, `root` and `tangent` the
/// leader's: `None` where nothing is enclosed.
///
/// The piece's proof holds the foot within `held` of its straight path at every parameter.
/// The foot is a root of `w·e′ = 0`, `|w|² = z²` with `w = S − e`. A polynomial `P` near
/// it is taken by [`TUBE_POLISH`] of Newton's steps from the path (on the models'
/// middles). Then, with `Y` the Jacobian's inverse at the part's middle and `R` a box
/// with the foot in `P + R`, by the mean value the foot is in `P + (D + C R)`, `D` the
/// range of `−Y G(P)` over the part and `C` that of `I − Y J` over the part and the box
/// `R` with 0; `R` starts as the proved box about the path and is narrowed so
/// [`TUBE_STEPS`] times. No existence is claimed here: the piece's proof gives it.
pub(super) fn foot_over(
    sup: &Support<'_>,
    path: &PiecePath,
    h: Ivl,
    root: Vec3<Model>,
    tangent: Vec3<Model>,
) -> Option<(Vec3<Model>, Vec3<Model>)> {
    let [m0, m1] = path.mid;
    let [s0, s1] = path.slope.map(|s| Ivl::from(s) * h);
    let zero = Ivl::from(0.0);
    let line_u = Model::from_poly(&[Ivl::from(m0), s0], zero);
    let line_v = Model::from_poly(&[Ivl::from(m1), s1], zero);
    let zz = Ivl::from(sup.leg) * Ivl::from(sup.leg);
    let (two, minus) = (Ivl::from(2.0), Ivl::from(-1.0));
    let equations = |p: Vec3<Model>| {
        let w = p - root;
        [w.dot(tangent), w.dot(w).add_ivl(minus * zz)]
    };
    let jacobian = |p: Vec3<Model>, su: Vec3<Model>, sv: Vec3<Model>| {
        let w = p - root;
        [
            [su.dot(tangent), sv.dot(tangent)],
            [w.dot(su).scale(two), w.dot(sv).scale(two)],
        ]
    };
    let (p, su, sv) = surface_at(sup, path.mid, line_u.mid_poly(), line_v.mid_poly())?;
    let middle = |m: Model| m.c.first().map_or(f64::NAN, |c| c.mid());
    let [[a, b], [c, d]] = jacobian(p, su, sv).map(|row| row.map(middle));
    let det = a * d - b * c;
    if !(det.is_finite() && det != 0.0) {
        return None;
    }
    let [[y11, y12], [y21, y22]] =
        [[d / det, -b / det], [-c / det, a / det]].map(|row| row.map(Ivl::from));
    // -Y g
    let step = |g: [Model; 2]| {
        let [g1, g2] = g;
        [
            (g1.scale(y11) + g2.scale(y12)).scale(minus),
            (g1.scale(y21) + g2.scale(y22)).scale(minus),
        ]
    };
    let mut poly = [line_u.mid_poly(), line_v.mid_poly()];
    for _ in 0..TUBE_POLISH {
        let [pu, pv] = poly;
        let (p, ..) = surface_at(sup, path.mid, pu, pv)?;
        let [du, dv] = step(equations(p));
        poly = [(pu + du).mid_poly(), (pv + dv).mid_poly()];
    }
    let [pu, pv] = poly;
    let (p, ..) = surface_at(sup, path.mid, pu, pv)?;
    let [du, dv] = step(equations(p)).map(|m| m.range());
    let [held_u, held_v] = path.held;
    let mut tube = [
        (line_u - pu).range() + held_u,
        (line_v - pv).range() + held_v,
    ];
    let meet = |k: Ivl, x: Ivl| {
        let (lo, hi) = (k.lo.max(x.lo), k.hi.min(x.hi));
        (lo <= hi).then_some(Ivl::new(lo, hi))
    };
    let one = Model::constant(Ivl::from(1.0));
    // the box with 0: the mean value's Jacobian is taken between `P` and the root
    let with_zero = |r: Ivl| Ivl::new(r.lo.min(0.0), r.hi.max(0.0));
    for _ in 0..TUBE_STEPS {
        let [ru, rv] = tube;
        let (p, su, sv) = surface_at(
            sup,
            path.mid,
            pu.with_rem(with_zero(ru)),
            pv.with_rem(with_zero(rv)),
        )?;
        let [[j11, j12], [j21, j22]] = jacobian(p, su, sv);
        // I - Y J over the tube
        let c11 = (one - (j11.scale(y11) + j21.scale(y12))).range();
        let c12 = (j12.scale(y11) + j22.scale(y12)).scale(minus).range();
        let c21 = (j11.scale(y21) + j21.scale(y22)).scale(minus).range();
        let c22 = (one - (j12.scale(y21) + j22.scale(y22))).range();
        tube = [
            meet(du + c11 * ru + c12 * rv, ru)?,
            meet(dv + c21 * ru + c22 * rv, rv)?,
        ];
    }
    let [ru, rv] = tube;
    let (p, su, sv) = surface_at(sup, path.mid, pu.with_rem(ru), pv.with_rem(rv))?;
    Some((p, su.cross(sv)))
}

/// A lower end of the bound `arc` on `|sagitta|` at the toe `foot` (the pin's
/// `toe_bound_over`), `other` the other toe, `normal` its support's normal at the toe,
/// `root` and `tangent` the leader's point and derivative, all models over one part:
/// with `cos β` the chord's cosine to the face's direction towards the root in the
/// station's plane, `tan²(β / 2) = (1 − cos β) / (1 + cos β)` and `tan((π / 2 − β) / 2) =
/// (1 − tan(β / 2)) / (1 + tan(β / 2))`. `None` where the other toe is not enclosed off
/// the toe's tangent plane (the arc is bounded so only there, [`Joint::arc_unproved`]), or
/// that direction's side or the result is not enclosed.
fn toe_bound_over(
    foot: Vec3<Model>,
    other: Vec3<Model>,
    normal: Vec3<Model>,
    root: Vec3<Model>,
    tangent: Vec3<Model>,
    arc: ArcBound,
) -> Option<f64> {
    let chord = other - foot;
    let off = chord.dot(normal).range();
    if !(off.lo > 0.0 || off.hi < 0.0) {
        return None;
    }
    let along = normal.cross(tangent);
    let side = along.dot(root - foot).range();
    let towards = if side.lo > 0.0 {
        Ivl::from(1.0)
    } else if side.hi < 0.0 {
        Ivl::from(-1.0)
    } else {
        return None;
    };
    let cc = chord.dot(chord);
    let lengths = (cc * along.dot(along)).sqrt_tm();
    let cos = (chord.dot(along) / lengths).scale(towards);
    let one = Model::constant(Ivl::from(1.0));
    let half = cc.sqrt_tm().scale(Ivl::from(0.5));
    let tan_half = ((one - cos) / (one + cos)).sqrt_tm();
    let bound = match arc {
        ArcBound::Concave => half * tan_half,
        ArcBound::Overhang => half * ((one - tan_half) / (one + tan_half)),
    }
    .range();
    bound.lo.is_finite().then_some(bound.lo)
}
