// Written for solidcorex. Apache-2.0.
//! Certified boxes of a surface over a uv box (research 63 §6.9, BR4): [`Surface::box_over`].
//!
//! Each analytic kind is evaluated in intervals over parts of the box: cut at its arc breaks
//! (each arc is its own rational formula, so a part never crosses one) and each arc in
//! quarters, the parts' hull taken. A NURBS surface is cut at its knot lines, each part's
//! polynomial piece enclosed ([`NurbsSurface::partials_over_piece`]) and, where the box lies
//! in the domain, met with the control points that act on it (the convex-hull property).
//! Never a sampled box: every point of the surface over the box lies in the result, for any
//! box, inside the domain or past it where the kind continues.

use core::ops::{Add, Div, Mul, Sub};
use scx_curve::arcs::Arcs;
use scx_num::budget::Budget;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use std::collections::BTreeMap;

use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{
    About, EnclosureCause, Expansion, NurbsSurface, NurbsSurfaceError, ParamAxis,
};

use crate::patch::{Jet, Jet1, Met, Patch};
use crate::procedural::dual::D1;
use crate::surface::Surface;
use crate::{
    Definition, DraftWall, Generator, InVolume, Motion, Procedural, VolumeMap, cone, sphere, torus,
};

/// The parts each arc is cut into. An interval form's excess shrinks with the part's width
/// (first order); on a full turn of a tilted unit cylinder a quarter arc whole gives sides
/// 1.6 to 1.9 times the exact ones, in quarters 1.1 to 1.24 for about four times the cost
/// (63 §6.9 has the table, and why not Taylor models).
const PER_ARC: usize = 4;

/// The parts a cone's height is cut into: `v` appears twice in its formula (the radius
/// and the height), so the interval form widens with the height's width.
const CONE_HEIGHT: usize = 2;

/// The most knot-span patches a NURBS box encloses one by one; past it the control points
/// alone bound it when they may (a fine net), else every patch is still enclosed.
const MAX_PATCHES: usize = 64;

/// The bisections a patch whose weights the form cannot prove positive is given.
const BISECT: u32 = 6;

/// The most knot-span parts of a box over which one read also takes the partials less the
/// surface's travel ([`Surface::partial_across`], [`Surface::normal_less_travel_over`]): the
/// callers pay one unit a read, whatever it spans, so what is added to it is a fixed amount. A
/// box over more parts reads as it always did, chosen from the knots before anything is
/// enclosed; its pieces come under the count as they are cut. On 18 rounds of 0.003 to 0.02 on
/// nets of long spans the check proves none with 2 and all with 4 (row `PF10743`): twice that.
const LESS_PARTS: usize = 8;

impl Surface {
    /// A box holding `S(u, v)` for every `(u, v)` in `uv`, certified: interval arithmetic
    /// on the kind's own formulas, rounded outward, never samples. Past the domain it holds
    /// the kind's continuation (a NURBS surface's end pieces, a sphere's end arcs).
    ///
    /// `None` when the box cannot be enclosed: a value not finite, or a periodic range of
    /// over a thousand turns.
    #[must_use]
    pub fn box_over(&self, uv: Extent2d) -> Option<Extent3d> {
        self.box_cut(uv, BISECT)
    }

    /// [`Self::box_over`] with a net's patch bisected at most `cuts` times.
    pub(crate) fn box_cut(&self, uv: Extent2d, cuts: u32) -> Option<Extent3d> {
        match self {
            Self::Nurbs(n) => nurbs(n, uv, cuts),
            Self::Procedural(p) => procedural(p, uv, cuts),
            _ => self.box_in_parts(uv, PER_ARC, CONE_HEIGHT),
        }
    }

    /// [`Self::box_over`] with each arc of an analytic kind enclosed whole, one part per
    /// arc (and a cone's height whole): as certified, wider by the excess `PER_ARC`
    /// trims (1.6 to 1.9 times the exact sides on a quarter arc whole, against 1.1 to 1.24),
    /// for a fraction of the cost. For a test whose margin is wide, asked before the
    /// finer box (PF4907: a box straddling an arc break by a rounding gets four parts on
    /// each sliver, sixteen evaluations for one hairline crossing in each direction).
    /// A NURBS or procedural surface's box is [`Self::box_over`]'s.
    #[must_use]
    pub fn box_over_whole_arcs(&self, uv: Extent2d) -> Option<Extent3d> {
        self.box_in_parts(uv, 1, 1)
    }

    /// How much stored data [`Self::box_over`] reads over `uv`, for a caller that pays for the
    /// call before it makes it: the numbers held (knots, control points, path pieces, stations)
    /// under the surface and the volume maps applied, each as often as the box evaluates what holds it, up to a fixed factor
    /// for the degree and the bisections. A net counts once. A definition counts for every part it
    /// is enclosed over, with the generator, path or base under it, a base's own definition too.
    ///
    /// 0 for an analytic kind, whose box is a fixed number of closed forms however wide `uv` is
    /// (over two turns are one), and where the box is `None` before anything is read.
    #[must_use]
    pub fn box_work(&self, uv: Extent2d) -> usize {
        match self {
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => 0,
            Self::Nurbs(n) => numbers(n),
            Self::Procedural(p) => procedural_work(p, uv),
        }
    }

    /// [`Self::box_over`] with each arc in `per_arc` parts and a cone's height in `height`.
    fn box_in_parts(&self, uv: Extent2d, per_arc: usize, height: usize) -> Option<Extent3d> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        match self {
            Self::Plane(s) => analytic(u, v, (None, 1), (None, 1), |a, b, n| s.eval(a, b, n)),
            Self::Cylinder(s) => analytic(u, v, (Some(s.arcs()), per_arc), (None, 1), |a, b, n| {
                s.eval(a, b, n)
            }),
            Self::Cone(s) => analytic(u, v, (Some(cone::U), per_arc), (None, height), |a, b, n| {
                s.eval(a, b, n)
            }),
            Self::Sphere(s) => revolved_box(
                u,
                v,
                [sphere::U, sphere::V],
                per_arc,
                s.axes(),
                |b, near| s.meridian(b, near),
            ),
            Self::Torus(s) => revolved_box(
                u,
                v,
                [torus::TURN, torus::TURN],
                per_arc,
                s.axes(),
                |b, near| s.meridian(b, near),
            ),
            Self::Nurbs(n) => nurbs(n, uv, BISECT),
            Self::Procedural(p) => procedural(p, uv, BISECT),
        }
    }

    /// The lines strictly inside `lo..hi` across `axis` where the surface's formula changes:
    /// an analytic kind's arc breaks (a cylinder's, cone's, sphere's or torus's quarter arcs
    /// round a turn, a sphere's half turn in `v`) and a NURBS surface's knots (on each copy of a
    /// closed net, with the places one copy meets the next). None for a
    /// plane or a procedural surface, and none across an axis with no arcs (a cylinder's or
    /// cone's height). A box cut at them lies on one formula each, as [`crate::patch::Patch`]
    /// reads a box's formula from the piece that holds it: a box over more than one arc
    /// reads the arc's rational quadratic past its own arc, where its weight may vanish.
    ///
    /// `None` when `lo..hi` is not a finite range, or a periodic range of over a few
    /// thousand turns.
    #[must_use]
    pub fn piece_breaks(&self, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<f64>> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return None;
        }
        let u = axis == ParamAxis::U;
        let arcs = match self {
            Self::Plane(_) | Self::Procedural(_) => None,
            Self::Cylinder(s) => u.then(|| s.arcs()),
            Self::Cone(_) => u.then_some(cone::U),
            Self::Sphere(_) => Some(if u { sphere::U } else { sphere::V }),
            Self::Torus(_) => Some(torus::TURN),
            // A closed net's other copies have their own knots, and one copy meets the
            // next at its cut (PF826).
            Self::Nurbs(n) if n.period(axis).is_some() => {
                return Some(n.knot_lines(axis, lo, hi)?.map(|k| k.at).collect());
            }
            Self::Nurbs(n) => {
                let parts = knot_parts(n.knot_vector(axis), lo, hi)?;
                return Some(parts.iter().skip(1).map(|&(a, ..)| a).collect());
            }
        };
        match arcs {
            Some(a) => a.breaks(lo, hi),
            None => Some(Vec::new()),
        }
    }

    /// Whether some path on the surface from `S(p)` to `S(q)` is proved no longer than `most`:
    /// along `u` and then `v`, from whichever of the two comes first by `u`, so the answer is
    /// the same with `p` and `q` swapped. Each leg is cut at the surface's knots and arc
    /// breaks, and each piece counts its width times an upper bound of the partial along it,
    /// rounded up. A short path says the two parameters are one place of the surface, which a
    /// short chord does not: a surface that closes or winds passes one point many times.
    ///
    /// A net's period is proved with a gap allowed between its two ends, so a line across the
    /// cut steps there, and the partials on either side say nothing of the step. The path then
    /// has a straight bridge at the cut, counted at the most the ends are apart
    /// ([`NurbsSurface::cut_gap`]): nothing where they meet to the bit. An end of the path on the
    /// cut counts it too, as the surface there is read from either side. Parameters are taken
    /// into the net's domain as its evaluation takes them, so whole periods between `p` and `q`
    /// are no way. Elsewhere the pieces meet: a net or a profile curve has no inner knot of more
    /// than its degree, and the arcs of a turn meet as the circle's.
    ///
    /// `false` is no proof of a long way. It is also the answer where a partial has no
    /// enclosure, or one that holds zero (a pole's line of parameters is one point, however
    /// far apart they are).
    #[must_use]
    pub fn within_reach(&self, p: Point2, q: Point2, most: f64) -> bool {
        let (p, q) = if (q.x, q.y) < (p.x, p.y) {
            (q, p)
        } else {
            (p, q)
        };
        self.leg(ParamAxis::U, [p.x, q.x], p.y, 0.0, most)
            .and_then(|gone| self.leg(ParamAxis::V, [p.y, q.y], q.x, gone, most))
            .is_some()
    }

    /// `gone` and an upper bound of the length of the surface's line along `axis` between the
    /// parameters `ends`, the other parameter `at`; `None` as soon as that is over `most`, or
    /// where a piece's partial is not kept off zero.
    fn leg(&self, axis: ParamAxis, ends: [f64; 2], at: f64, gone: f64, most: f64) -> Option<f64> {
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        if lo == hi {
            return Some(gone);
        }
        let exact = self.exact();
        let mut sum = Ivl::from(gone);
        let (stretches, at) = match &*exact {
            Self::Nurbs(n) => {
                let (own, bridges) = own_stretches(n, axis, lo, hi);
                if bridges > 0 {
                    sum = sum + Ivl::from(bridges as f64) * Ivl::from(n.cut_gap(axis)?);
                }
                let across = match axis {
                    ParamAxis::U => ParamAxis::V,
                    ParamAxis::V => ParamAxis::U,
                };
                (own, n.home(across, at, Approach::Above).0)
            }
            _ => ([(lo, hi), (hi, hi)], at),
        };
        let mut pieces = Vec::new();
        for (from, to) in stretches {
            if from == to {
                continue;
            }
            let mut start = from;
            for cut in exact.piece_breaks(axis, from, to)? {
                pieces.push((start, cut));
                start = cut;
            }
            pieces.push((start, to));
        }
        for (from, to) in pieces {
            let corner = |x: f64| match axis {
                ParamAxis::U => Point2::new(x, at),
                ParamAxis::V => Point2::new(at, x),
            };
            let cell = Extent2d::from_corners(corner(from), corner(to))?;
            let (su, sv) = if matches!(*exact, Self::Procedural(_)) {
                exact.swept_jet_over(cell).map(|j| (j.su, j.sv))?
            } else {
                exact.jet1_over(cell).map(|j| (j.su, j.sv))?
            };
            let d = if axis == ParamAxis::U { su } else { sv };
            let d = [d.x, d.y, d.z];
            if d.iter().all(|c| c.lo <= 0.0 && 0.0 <= c.hi) {
                return None;
            }
            let speed = Ivl::from(scx_num::interval::norm3_upper(d.map(Ivl::mag)));
            sum = sum + speed * (Ivl::from(to) - Ivl::from(from));
            if sum.hi.is_nan() || sum.hi > most {
                return None;
            }
        }
        (sum.hi <= most).then_some(sum.hi)
    }

    /// Certified boxes of the pieces of `uv`: a NURBS surface's cut at its knot lines (each
    /// piece's box as [`Surface::box_over`] gives it, so met with the control points that act
    /// on it), any other kind's the one box over the whole. Their union holds the surface
    /// over `uv`, and a bound read piece by piece (a radial range about an axis, say) is
    /// tighter than one read from the union.
    ///
    /// `None` when a piece cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn piece_boxes(&self, uv: Extent2d) -> Option<Vec<Extent3d>> {
        let Self::Nurbs(n) = self else {
            return Some(vec![self.box_over(uv)?]);
        };
        let us = knot_parts(n.knot_vector(ParamAxis::U), uv.min().x, uv.max().x)?;
        let vs = knot_parts(n.knot_vector(ParamAxis::V), uv.min().y, uv.max().y)?;
        let mut out = Vec::with_capacity(us.len() * vs.len());
        for &(u0, u1, _) in &us {
            for &(v0, v1, _) in &vs {
                let cell = Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))?;
                out.push(self.box_over(cell)?);
            }
        }
        Some(out)
    }

    /// An interval holding `dir . S(u, v)` for every `(u, v)` in `uv`, certified as
    /// [`Surface::box_over`] is (outward interval arithmetic, never samples): the range of
    /// the surface along a direction, for proofs that two pieces lie on opposite sides of a
    /// plane across `dir`. `dir` is any vector, taken as given (the range scales with its
    /// length).
    ///
    /// Each part of the box (cut at the arc breaks of an analytic kind, whole between them,
    /// and at the knot lines of a NURBS surface) is the mean-value form `dir . S(m) + (dir . S_u) [-hu, hu] + (dir . S_v) [-hv, hv]`
    /// about the part's middle `m`, with the partials enclosed over the part (an analytic
    /// kind's by the same formulas in a ring of values with their two partials, a NURBS
    /// surface's by [`NurbsSurface::partials_over_piece`]), met with the natural range of
    /// the part. A piece seen along its normal then has a width second order in its size.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn range_along(&self, dir: Vec3, uv: Extent2d) -> Option<Ivl> {
        self.along(dir, uv).map(|a| a.range)
    }

    /// [`Surface::range_along`] with the enclosures of the two partials of `dir . S` over
    /// the same box: where either excludes 0, `dir . S` has no critical point in `uv`, so
    /// over a region its extremes are on the region's boundary. A partial is the hull over
    /// the parts of the box (a NURBS surface's knot lines among them, so across a knot
    /// where it is only continuous the partial holds both sides' values).
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]).
    #[must_use]
    pub fn along(&self, dir: Vec3, uv: Extent2d) -> Option<Along> {
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        self.along_d(d, uv, BISECT)
    }

    /// The box a search asks [`Surface::along`] of for its cell `cell` of `region`, where it
    /// drops a cell whose partial excludes 0: the cell, its far side in a direction moved one
    /// `f64` on where that side lies on a line inside `region` across which a first partial may
    /// step. A partial of one sign over the box then holds on both sides of the line.
    ///
    /// Without it such a search is unsound. A coordinate rising to a ridge from both sides is
    /// monotone over each of the two cells that meet there, so each is dropped for the other and
    /// the ridge is in neither (PF10912). A line belongs to the cell below it, so of cells that
    /// cover a region, sharing their sides, one holds each point of a line with both its sides.
    /// A side on `region`'s own end stays: that end is the boundary, which such a search reads by
    /// itself.
    ///
    /// The lines are a net's knots of its degree or more, where it is only continuous. (A knot of
    /// less has one partial, whatever the control points, a rational net's too.) An analytic kind
    /// has none, nor a line or a conic revolved or extruded. Of any other procedural surface nothing
    /// is claimed (an offset steps where its base is only once smooth), and every side is moved.
    ///
    /// In a direction with a period every side inside `region` is moved, whatever line it lies on:
    /// a line of another copy need not be looked up then. Its cut is a line too, and the surface
    /// itself may step there, as a period is proved with a gap allowed. Two slopes of one sign then
    /// do not say which side is the higher, so a box that touches such a cut says so
    /// ([`PastSteps::told`]).
    #[must_use]
    pub fn past_steps(&self, cell: Extent2d, region: Extent2d) -> PastSteps {
        let (lo, hi, end) = (cell.min(), cell.max(), region.max());
        let side = |axis, lo: f64, hi: f64, end: f64| {
            let past = if hi < end && self.may_step(axis, hi) {
                hi.next_up()
            } else {
                hi
            };
            (past, self.touches_open_cut(axis, lo, past))
        };
        let (u, open_u) = side(ParamAxis::U, lo.x, hi.x, end.x);
        let (v, open_v) = side(ParamAxis::V, lo.y, hi.y, end.y);
        PastSteps {
            uv: Extent2d::from_bounds(lo.x, lo.y, u, v).unwrap_or(cell),
            open: [open_u, open_v],
        }
    }

    /// Whether a first partial may step across the line `at` of `axis` ([`Surface::past_steps`]);
    /// taken to, in a direction with a period.
    fn may_step(&self, axis: ParamAxis, at: f64) -> bool {
        let full = |n: &NurbsSurface<3>| {
            let k = n.knot_vector(axis);
            n.period(axis).is_some() || k.multiplicity(at) >= k.degree()
        };
        match self {
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => false,
            Self::Nurbs(n) => full(n),
            Self::Procedural(p) => match p.exact_net() {
                Some(n) => full(n),
                None => p.closed_form().is_none(),
            },
        }
    }

    /// Whether `[lo, hi]` may touch a cut of `axis` at which the surface may step. A procedural
    /// surface that is neither its net nor a closed form is taken to step there.
    fn touches_open_cut(&self, axis: ParamAxis, lo: f64, hi: f64) -> bool {
        let of_net = |n: &NurbsSurface<3>| {
            n.steps_at_cut(axis)
                && !clear_of_cuts(
                    n.param_domain(axis),
                    Some(n.knot_vector(axis).ends()),
                    lo,
                    hi,
                )
        };
        match self {
            Self::Plane(_)
            | Self::Cylinder(_)
            | Self::Cone(_)
            | Self::Sphere(_)
            | Self::Torus(_) => false,
            Self::Nurbs(n) => of_net(n),
            Self::Procedural(p) => match p.exact_net() {
                Some(n) => of_net(n),
                None if p.closed_form().is_some() => false,
                None => {
                    let d = self.domain();
                    let d = if axis == ParamAxis::U { d.u } else { d.v };
                    matches!(d, ParamDomain::Periodic { .. }) && !clear_of_cuts(d, None, lo, hi)
                }
            },
        }
    }

    /// [`Surface::along`] over `uv` with what does not depend on the direction worked out
    /// once: for a NURBS surface each part's middle point, partials and box, for an analytic
    /// kind each part's middle point, partials and natural enclosure, so the range along any
    /// direction is then a few dot products ([`AlongForm::along`] gives the same bits as
    /// [`Surface::along`]); a procedural surface's as its [`Surface::along`] reads it (its
    /// exact net's, or its closed form's as an analytic kind's), else its own formula per
    /// direction. For a
    /// caller that asks the same box along several directions.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::along`] along every direction).
    #[must_use]
    pub fn along_form(&self, uv: Extent2d) -> Option<AlongForm<'_>> {
        self.form_cut(uv, BISECT)
    }

    /// [`Surface::along_form`] with no patch of a net cut in two where its weights are not proved
    /// positive whole, by the form or by a later reading of it along a direction: a net's form is
    /// then one part for each of [`Surface::along_patches`], so a caller knows the work before it
    /// asks. `None` too where such a patch would have been cut; an offset's base is read there by
    /// its control points alone, which hold it.
    #[must_use]
    pub fn along_form_uncut(&self, uv: Extent2d) -> Option<AlongForm<'_>> {
        self.form_cut(uv, 0)
    }

    /// [`Surface::along_form`] with a net's patch bisected at most `cuts` times.
    fn form_cut(&self, uv: Extent2d, cuts: u32) -> Option<AlongForm<'_>> {
        Some(match self {
            Self::Nurbs(n) => AlongForm::Parts(nurbs_form(n, uv, cuts)?),
            Self::Procedural(p) => {
                if let Some(n) = p.exact_net()
                    && p.net_over(&uv).is_some()
                {
                    AlongForm::Parts(nurbs_form(n, uv, cuts)?)
                } else if let Some(c) = p.closed_form() {
                    let (cu, cv) = p.cuts(1);
                    AlongForm::Analytic(along_parts(
                        (uv.min().x, uv.max().x),
                        (uv.min().y, uv.max().y),
                        cu,
                        cv,
                        |a, b, n| c.eval(a, b, n),
                        |a, b, n| c.eval(a, b, n),
                    )?)
                } else {
                    AlongForm::Kind(self, uv, cuts)
                }
            }
            _ => AlongForm::Analytic(self.kind_form(uv)?),
        })
    }

    /// The partial of the surface along the parameter `across` over `uv`, enclosed:
    /// [`Surface::along`]'s along the three axes, met on a rational net with the enclosure
    /// that takes the surface's travel along the other parameter out before the quotient
    /// ([`scx_nurbs_surface::Expansion::partial_less_travel`]), so a long narrow box's partial
    /// across is widened less by the box's length. Both are taken for every part of the box,
    /// from one expansion, where it has at most [`LESS_PARTS`]; over a box of more, and on any
    /// other surface, this is [`Surface::along`]'s, the same bits.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::along_form`]).
    #[must_use]
    pub fn partial_across(&self, across: ParamAxis, uv: Extent2d) -> Option<Vec3<Ivl>> {
        let net = match self {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) if p.net_over(&uv).is_some() => p.exact_net(),
            _ => None,
        };
        if let Some(n) = net.filter(|n| n.is_rational() && few_parts(n, uv)) {
            return nurbs_across(n, across, uv).map(|[x, y, z]| Vec3::new(x, y, z));
        }
        let form = self.along_form(uv)?;
        let read = |d: Vec3| {
            let a = form.along(d)?;
            Some(if across == ParamAxis::U { a.du } else { a.dv })
        };
        Some(Vec3::new(
            read(Vec3::new(1.0, 0.0, 0.0))?,
            read(Vec3::new(0.0, 1.0, 0.0))?,
            read(Vec3::new(0.0, 0.0, 1.0))?,
        ))
    }

    /// How many knot-span patches [`Surface::along_form`] reads over `uv`: those of a NURBS
    /// surface's net, or of a procedural surface's exact one. A procedural surface with neither
    /// that nor a closed form is read per direction, from the net fitted to it and from its
    /// definition: there it is the fitted net's patches, with the base's own where the definition
    /// is over another surface (an offset, a surface in a volume) and its generator's spans where it
    /// is a drafted wall, and stands for the work of one direction. 1 for any other surface. `None`
    /// for more than `most`, or a box whose parts cannot be told.
    ///
    /// `None` too, at once, where the patches do not bound the reading of a definition, or of one
    /// it is over: a sweep along a path, whose every leg is looked at wherever the box lies; one of
    /// a meridian section, whose source has spans of its own; and a surface in a volume carried by
    /// a chain of maps, or carried again from another volume. No control point is read, and at most `most` spans are counted in each
    /// range of a direction.
    ///
    /// A patch [`Surface::along_form`] cuts where its weights vary is more parts than one, which
    /// are not counted; [`Surface::along_form_uncut`] cuts none.
    #[must_use]
    pub fn along_patches(&self, uv: Extent2d, most: usize) -> Option<usize> {
        match self {
            Self::Nurbs(n) => patches_over(n, uv, most),
            Self::Procedural(p) => {
                if let Some(n) = p.exact_net() {
                    return patches_over(n, uv, most);
                }
                if p.closed_form().is_some() {
                    return Some(1);
                }
                let under = match p.definition() {
                    Definition::Sweep(s)
                        if matches!(s.motion(), Motion::Path(_)) || s.section_bound().is_some() =>
                    {
                        return None;
                    }
                    Definition::InVolume(s) if !carried_once(s) => return None,
                    Definition::Offset(o) => {
                        let (base, over) = o.on_base(uv)?;
                        base.along_patches(over, most)?
                    }
                    Definition::InVolume(s) => {
                        let (base, over) = s.on_base(uv)?;
                        base.along_patches(over, most)?
                    }
                    Definition::DraftWall(w) => draft_spans(w, p.domain(), uv, most)?,
                    _ => 0,
                };
                patches_over(p.net(), uv, most)?
                    .checked_add(under)
                    .filter(|&k| k <= most)
            }
            _ => Some(1),
        }
    }

    /// [`Surface::along`] along `d`, its components as intervals, a net's patch bisected at most
    /// `cuts` times.
    fn along_d(&self, d: [Ivl; 3], uv: Extent2d, cuts: u32) -> Option<Along> {
        match self {
            Self::Nurbs(n) => nurbs_along(n, d, uv, cuts),
            Self::Procedural(p) => procedural_along(p, d, uv, cuts),
            _ => along_kind(&self.kind_form(uv)?, d),
        }
    }

    /// An analytic kind's [`along_parts`] terms over `uv` with the direction left out; `None`
    /// for a NURBS or procedural surface and where the box's arcs cannot be cut.
    fn kind_form(&self, uv: Extent2d) -> Option<Vec<KindPart>> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        // The kind's own formula twice, in the ring of values with partials and in intervals.
        macro_rules! form {
            ($s:expr, $cu:expr, $cv:expr) => {{
                let s = $s;
                along_parts(
                    u,
                    v,
                    $cu,
                    $cv,
                    |a, b, n| s.eval(a, b, n),
                    |a, b, n| s.eval(a, b, n),
                )
            }};
        }
        match self {
            Self::Plane(s) => form!(s, (None, 1), (None, 1)),
            Self::Cylinder(s) => form!(s, (Some(s.arcs()), 1), (None, 1)),
            Self::Cone(s) => form!(s, (Some(cone::U), 1), (None, 1)),
            Self::Sphere(s) => form!(s, (Some(sphere::U), 1), (Some(sphere::V), 1)),
            Self::Torus(s) => form!(s, (Some(torus::TURN), 1), (Some(torus::TURN), 1)),
            Self::Nurbs(_) | Self::Procedural(_) => None,
        }
    }

    /// A box holding the normal vector `S_u x S_v` (not unit: its length is the area
    /// element) for every `(u, v)` in `uv`, certified as [`Surface::box_over`] is (outward
    /// interval arithmetic, never samples). Its direction is [`Surface::normal`]'s wherever
    /// that is defined; where the surface is degenerate (a cone's apex, a sphere's pole) the
    /// box holds the zero vector.
    ///
    /// Each part of the box (cut at the arc breaks of an analytic kind, at the knot lines of
    /// a NURBS surface) has its two partials enclosed over the part, an analytic kind's by
    /// its own formulas in a ring of values with their two partials, a NURBS surface's by
    /// [`NurbsSurface::partials_over_piece`]; the result is the hull over the parts, so
    /// across a knot where the surface is only continuous it holds both sides' normals.
    ///
    /// A procedural surface that is exactly its net
    /// ([`Procedural::exact_net`](crate::Procedural::exact_net), a blend's) reads the net; a
    /// revolution or an extrusion its definition: a line or conic generator's closed form,
    /// a NURBS generator's interval jet turned about the axis or moved along the direction;
    /// a sweep (along a screw or a path) or a drafted wall its definition's two partials.
    ///
    /// `None` when the box cannot be enclosed (as [`Surface::box_over`]) and for any other
    /// procedural surface (a drafted meridian section, an in-volume surface, an offset, a blend that is
    /// not exactly its net), whose partials have no enclosure yet.
    #[must_use]
    pub fn normal_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        self.normal_cut(uv, BISECT)
    }

    /// [`Surface::normal_over`] with a net's patch bisected at most `cuts` times.
    pub(crate) fn normal_cut(&self, uv: Extent2d, cuts: u32) -> Option<Vec3<Ivl>> {
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        macro_rules! normal {
            ($s:expr, $cu:expr, $cv:expr) => {{
                let s = $s;
                normal_parts(u, v, $cu, $cv, |a, b, n| s.eval(a, b, n))
            }};
        }
        match self {
            Self::Plane(s) => normal!(s, (None, 1), (None, 1)),
            Self::Cylinder(s) => normal!(s, (Some(s.arcs()), 1), (None, 1)),
            Self::Cone(s) => normal!(s, (Some(cone::U), 1), (None, 1)),
            Self::Sphere(s) => normal!(s, (Some(sphere::U), 1), (Some(sphere::V), 1)),
            Self::Torus(s) => normal!(s, (Some(torus::TURN), 1), (Some(torus::TURN), 1)),
            Self::Nurbs(n) => nurbs_normal(n, uv, cuts, patch_normal),
            Self::Procedural(p) => procedural_normal(p, uv, cuts),
        }
    }

    /// [`Surface::normal_over`], on a rational net with each partial met with its enclosure
    /// less the surface's travel along the other parameter ([`Surface::partial_across`]'s):
    /// inside that box, and on a long narrow part (a small round's, along its rim) far
    /// narrower. Over a box of more than [`LESS_PARTS`] parts, and on any other surface, this
    /// is [`Surface::normal_over`]'s, the same bits.
    ///
    /// `None` as [`Surface::normal_over`].
    // perf: two more Taylor sums and quotients a part, at most `LESS_PARTS` parts a read.
    #[must_use]
    pub fn normal_less_travel_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        let net = match self {
            Self::Nurbs(n) => Some(&**n),
            Self::Procedural(p) => p.exact_net(),
            _ => None,
        };
        match net.filter(|n| n.is_rational() && few_parts(n, uv)) {
            Some(n) => nurbs_normal(n, uv, BISECT, patch_normal_less_travel),
            None => self.normal_over(uv),
        }
    }

    /// A box holding, for every `(u, v)` in `uv`, a positive multiple of the surface's normal
    /// `S_u x S_v`: [`Surface::normal_over`]'s, or an offset's read from its base
    /// ([`Offset`](crate::Offset)), whose own length is not the offset's. For what asks only
    /// which way the normal points.
    ///
    /// `None` as [`Surface::normal_over`], and for an offset past the box it was made over or
    /// not proved free of folds.
    #[must_use]
    pub fn normal_direction_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        match self {
            Self::Procedural(p) => match p.definition() {
                Definition::Offset(o) => o.normal_direction_over(uv),
                _ => self.normal_over(uv),
            },
            _ => self.normal_over(uv),
        }
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified: the hull
    /// of [`Patch::jet_tight`] over the parts of the box cut at an analytic kind's arc breaks
    /// and a NURBS surface's knot lines, each part on its own piece's formula (a NURBS piece's
    /// Taylor form met with its Bernstein form, PF1554). Across a knot
    /// line where the surface is only continuous it holds both sides' partials (a
    /// mean-value form over the box still holds, [`Jet::hull`]).
    ///
    /// `None` when a part cannot be enclosed (as [`Patch::jet`]), and for a procedural
    /// surface, whose partials have no enclosure yet.
    #[must_use]
    pub fn jet_over(&self, uv: Extent2d) -> Option<Jet> {
        self.over_pieces(uv, false, Patch::jet_tight, |a, b| a.hull(&b))
    }

    /// Whether [`Surface::jet_over`] cuts `uv` into no more than `most` parts at a net's knot lines
    /// ([`Surface::jet_parts`]).
    #[must_use]
    pub fn jet_parts_within(&self, uv: Extent2d, most: usize) -> bool {
        self.jet_parts(uv, most).is_some()
    }

    /// How many parts [`Surface::jet_over`] cuts `uv` into at a net's knot lines, each copy of a
    /// period that `uv` reaches counted: told by a search of the knots, at most `most` steps of it
    /// each way, before any part is made. One for any other surface, whose arcs are few; `None` for
    /// more than `most`, and where a net's copies cannot be told, and it has no jet either.
    #[must_use]
    pub fn jet_parts(&self, uv: Extent2d, most: usize) -> Option<usize> {
        match self {
            Self::Nurbs(n) => net_parts(n, uv, most),
            _ => Some(1),
        }
    }

    /// How many pieces [`Surface::normal_over`] reads `uv` from: a net's patches, each copy of a
    /// period counted, or the definition's own pieces, a generator's spans and a path's legs. Told
    /// by a search before any is read. `None` for more than `most`, and where the pieces cannot be
    /// told.
    ///
    /// An estimate of the work, not the parts themselves: a knot of a generator that repeats may
    /// count each time, and a patch whose weights are not proved positive is read again in halves,
    /// to a fixed depth, which is not counted. `Some` does not promise an enclosure: an offset has
    /// a count, and [`Surface::normal_over`] none for it.
    #[must_use]
    pub fn normal_pieces(&self, uv: Extent2d, most: usize) -> Option<usize> {
        if let Some(n) = self.exact_net() {
            return net_parts(n, uv, most);
        }
        let Self::Procedural(p) = self else {
            return Some(1).filter(|&pieces| pieces <= most);
        };
        let (u, v) = ((uv.min().x, uv.max().x), (uv.min().y, uv.max().y));
        let home = match p.definition() {
            Definition::DraftWall(_) => off_period(p.domain(), uv),
            _ => None,
        };
        let [us, vs] = match home {
            Some(at) => at?,
            None => [vec![u], vec![v]],
        };
        let (cu, cv) = p.cuts(1);
        let mut count = 0_usize;
        for &u in &us {
            for &v in &vs {
                // each arc's part reads no more pieces than the whole box
                let arcs = parts(u, cu)?.len().saturating_mul(parts(v, cv)?.len());
                let each = p.pieces_over(Ivl::new(u.0, u.1), Ivl::new(v.0, v.1));
                count = count.saturating_add(arcs.saturating_mul(each));
            }
        }
        Some(count).filter(|&pieces| pieces <= most)
    }

    /// [`Surface::jet_over`]'s parts, not hulled: each piece's jet over its own part of the box.
    /// What is the surface's own and not its parameters' (a normal, a curvature) is read from each
    /// and hulled after: an analytic kind's arcs meet with the same normal and curvature but not
    /// the same second partials, and a hull of the jets mixes one arc's with the other's (a
    /// cylinder's curvature a fifth off either way over any box across the break, row PF7255).
    #[must_use]
    pub fn jets_over(&self, uv: Extent2d) -> Option<Vec<Jet>> {
        self.over_pieces(
            uv,
            false,
            |p, u, v| Some(vec![p.jet_tight(u, v)?]),
            |mut a, b| {
                a.extend(b);
                a
            },
        )
    }

    /// The jet over `uv` of the surface mapped by the linear map `m` (row `i` of the image is
    /// `m[i] . S`), hulled over the knot pieces as [`Surface::jet_over`]: each piece's from
    /// the Bernstein form of its mapped coordinates ([`Patch::jet_mapped`]), so a map that
    /// turns the box's own frame onto the axes keeps a partial along one direction narrow in
    /// the others. A NURBS surface's only; `None` for any other kind.
    #[must_use]
    pub fn jet_over_mapped(&self, uv: Extent2d, m: &[[f64; 3]; 3]) -> Option<Jet> {
        self.over_pieces(
            uv,
            false,
            |p, u, v| p.jet_mapped(u, v, m),
            |a, b| a.hull(&b),
        )
    }

    /// [`Surface::jet_over`] read along `frame`: each part's jet is mapped ([`Jet::mapped`]) before the
    /// parts are hulled. Where a partial jumps across a break, as every arc of a circle's second one
    /// does along its tangent, the hull is wide along the axes the jump lies along: along the
    /// tangent alone in a frame that has it for an axis, along all three in any other.
    #[must_use]
    pub fn jet_over_along(&self, uv: Extent2d, frame: &[Vec3; 3]) -> Option<Jet> {
        self.over_pieces(
            uv,
            false,
            |p, u, v| p.jet_tight(u, v).map(|j| j.mapped(frame)),
            |a, b| a.hull(&b),
        )
    }

    /// [`Surface::jet_over`], and also for a revolution or an extrusion (not one that is
    /// exactly its net), read from its definition ([`Patch::jet`]) over the parts of the box
    /// cut at its arcs ([`Procedural::near_arcs`]), as [`Surface::normal_over`] reads its
    /// normal. A separate entry so that [`Surface::jet_over`]'s readers, which take `None`
    /// for every procedural surface, are not changed.
    #[must_use]
    pub fn swept_jet_over(&self, uv: Extent2d) -> Option<Jet> {
        self.over_pieces(uv, true, Patch::jet_tight, |a, b| a.hull(&b))
    }

    /// The two partials `S_u` and `S_v` over `uv`, certified: [`Surface::swept_jet_over`]'s, a
    /// blend's from the net it is exactly, and a sweep's and a drafted wall's from its
    /// definition, as [`Surface::normal_over`] reads its normal. For what needs the partials
    /// apart: how far a way on the surface goes in the parameters.
    ///
    /// `None` as [`Surface::normal_over`].
    #[must_use]
    pub fn partials_over(&self, uv: Extent2d) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
        if let Self::Procedural(p) = self {
            if let Some(net) = p.exact_shared_net() {
                return Self::Nurbs(net.clone()).partials_over(uv);
            }
            if matches!(
                p.definition(),
                Definition::Sweep(_) | Definition::DraftWall(_)
            ) {
                let both = |su, sv| Some((finite_vec(su)?, finite_vec(sv)?));
                let hull = |(a, b), (c, d)| (vec_hull(a, c), vec_hull(b, d));
                // a wall that closes is read on its own turn, as its normal is
                if let Definition::DraftWall(_) = p.definition()
                    && let Some(at) = off_period(p.domain(), uv)
                {
                    return over_parts(at, |e| self.partials_over(e), hull);
                }
                return over_slopes(p, uv, both, hull);
            }
        }
        self.swept_jet_over(uv).map(|j| (j.su, j.sv))
    }

    /// What [`Surface::partials_over`] of `uv` is paid with, told without reading it: for a net, or a
    /// blend's, one unit for each 16 control points of each patch between the knots `uv` spans (all
    /// of the knots where it reaches past them). Any other kind is read in at most five parts along
    /// either parameter, the quarter arcs of a turn.
    #[must_use]
    pub fn partials_units(&self, uv: Extent2d) -> u64 {
        let net = match self {
            Self::Nurbs(n) => n,
            Self::Procedural(p) => match p.exact_shared_net() {
                Some(n) => n,
                None => return 25,
            },
            _ => return 25,
        };
        let along = |axis, lo: f64, hi: f64| {
            let k = net.knot_vector(axis);
            let knots = k.knots();
            let spans = match (knots.first(), knots.last()) {
                (Some(a), Some(b)) if *a <= lo && hi <= *b => {
                    let from = knots.partition_point(|x| *x <= lo);
                    1 + knots.partition_point(|x| *x < hi).saturating_sub(from)
                }
                _ => knots.len(),
            };
            (spans as u64, k.degree() as u64 + 1)
        };
        let (nu, ou) = along(ParamAxis::U, uv.min().x, uv.max().x);
        let (nv, ov) = along(ParamAxis::V, uv.min().y, uv.max().y);
        nu.saturating_mul(nv).saturating_mul((ou * ov).div_ceil(16))
    }

    /// The ranges `[lo, hi]` along `axis` is read at: a net's own knots, as evaluation reads it
    /// ([`NurbsSurface::parts_read`]), or another kind's base period
    /// ([`ParamDomain::wrapped`](scx_num::domain::ParamDomain::wrapped)); the range itself where
    /// it lies there, or along a direction with no period. `None` where a net's copies cannot be
    /// told: nothing is shown of the surface there.
    #[must_use]
    pub fn parts_read(&self, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<(f64, f64)>> {
        if let Self::Nurbs(n) = self {
            return parts_read(n, axis, lo, hi);
        }
        let d = self.domain();
        let d = match axis {
            ParamAxis::U => d.u,
            ParamAxis::V => d.v,
        };
        Some(d.wrapped(lo, hi).unwrap_or_else(|| vec![(lo, hi)]))
    }

    /// The point and first partials over `uv`, as [`Surface::jet_over`] encloses them, at
    /// about a third of its cost ([`Patch::jet1_tight`]).
    #[must_use]
    pub fn jet1_over(&self, uv: Extent2d) -> Option<Jet1> {
        self.over_pieces(uv, false, Patch::jet1_tight, |a, b| a.hull(&b))
    }

    /// The most the surface steps between two points of `uv`, which no partial counts: at the cut
    /// of a net with a period, by as much as its period's proof left its two ends apart
    /// ([`NurbsSurface::cut_gap`]), a point on the cut read from above included. So two points of
    /// the box are no further apart than [`Surface::jet1_over`]'s partials along the way and this.
    /// Nothing for any other surface, for a box clear of the cut and for ends equal to the bit.
    /// `None` where the steps have no bound.
    #[must_use]
    pub fn step_over(&self, uv: Extent2d) -> Option<f64> {
        let (lo, hi) = (uv.min(), uv.max());
        let ends = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
        let met = Met::as_read(self, ends, &mut Budget::unlimited()).ok()?;
        met?.step()
    }

    /// At least the distance between the surface's points at `from` and `to`: the length of
    /// `S_u du + S_v dv`, the partials enclosed over the box between them (the mean value form),
    /// and a step ([`NurbsSurface::cut_gap`]) for each cut of a closed net the straight segment
    /// between them meets, an end of it on the cut too, as the surface there is read from either
    /// side ([`steps`]). The segment is taken as given: whole periods between the two are gone
    /// round, not left out. On another copy of a closed net no less than [`apart_at_home`], as
    /// taking the two into the net's own rounds. `None` where the partials have no enclosure or
    /// a step no bound.
    #[must_use]
    pub fn displacement(&self, from: Point2, to: Point2) -> Option<f64> {
        let jet = self.jet1_over(Extent2d::hull([from, to])?)?;
        let du = Ivl::from(to.x) - Ivl::from(from.x);
        let dv = Ivl::from(to.y) - Ivl::from(from.y);
        let mut far = Ivl::from(moved(&jet, du, dv));
        let Self::Nurbs(n) = self else {
            return Some(far.hi);
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            far = far + Ivl::from(steps(n, axis, from, to)?);
        }
        let read = [from, to].map(|p| {
            let home = |axis, t| n.home(axis, t, Approach::Above).0;
            Point2::new(home(ParamAxis::U, p.x), home(ParamAxis::V, p.y))
        });
        if read == [from, to] {
            return Some(far.hi);
        }
        Some(far.hi.max(self.apart_at_home(n, read)?))
    }

    /// At least the distance between the points of the closed net `n`, this surface, at two
    /// parameters of its own domain, as it reads them ([`NurbsSurface::home`], from above), the
    /// shorter way in each direction: inside the domain, or over its ends with a step. `None` as
    /// [`Self::displacement`].
    fn apart_at_home(&self, n: &NurbsSurface<3>, [from, to]: [Point2; 2]) -> Option<f64> {
        let way = |axis: ParamAxis, a: f64, b: f64, across: [f64; 2]| {
            let (lo, hi) = (a.min(b), a.max(b));
            let direct = Ivl::from(b) - Ivl::from(a);
            if n.period(axis).is_none_or(|p| hi - lo <= 0.5 * p) {
                return Some((vec![(lo, hi)], direct, 0.0));
            }
            let (first, last) = n.knot_vector(axis).ends();
            // on past the last knot and in from the first, or the other way
            let round = (Ivl::from(last) - Ivl::from(hi)) + (Ivl::from(lo) - Ivl::from(first));
            let round = if a > b { round } else { -round };
            Some((vec![(first, lo), (hi, last)], round, step(n, axis, across)?))
        };
        let (us, du, over_u) = way(ParamAxis::U, from.x, to.x, [from.y, to.y])?;
        let (vs, dv, over_v) = way(ParamAxis::V, from.y, to.y, [from.x, to.x])?;
        let mut jet: Option<Jet1> = None;
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                let own = self.jet1_over(Extent2d::from_bounds(u0, v0, u1, v1)?)?;
                jet = Some(jet.map_or(own, |j| j.hull(&own)));
            }
        }
        Some((Ivl::from(moved(&jet?, du, dv)) + Ivl::from(over_u) + Ivl::from(over_v)).hi)
    }

    /// [`Surface::jet1_over`], unless `fails` holds of the hull of the parts read so far:
    /// then `None`, as where a part cannot be enclosed. For a test that holds of every
    /// enclosure wider than one it holds of (a bound worked out from the jet in outward
    /// interval arithmetic, which is inclusion isotone), `None` from a part of the hull
    /// is the answer the whole hull gives, so the parts left are not enclosed. The parts are
    /// [`Surface::jet1_over`]'s, read ends first, then each run's middle in turn, so two
    /// far-apart parts are read early: on a box over thousands of knot spans of a dense net
    /// (row PF3774, a crease proof's boxes along a tube of 888 spans) a partial whose sign
    /// changes along it shows in the first few. The hull is a min and max, so a hull that
    /// passes is [`Surface::jet1_over`]'s, bit for bit.
    pub fn jet1_over_unless(&self, uv: Extent2d, fails: impl Fn(&Jet1) -> bool) -> Option<Jet1> {
        let Self::Nurbs(n) = self else {
            return self.jet1_over(uv).filter(|j| !fails(j));
        };
        let mut parts = Vec::new();
        nurbs_jet_parts(n, uv, &mut parts)?;
        let mut out: Option<Jet1> = None;
        for k in spread(parts.len()) {
            let &(u, v) = parts.get(k)?;
            let r = Patch::at(self, Point2::new(u.lo, v.lo))?.jet1_tight(u, v)?;
            let h = out.map_or(r, |o| o.hull(&r));
            if fails(&h) {
                return None;
            }
            out = Some(h);
        }
        out
    }

    /// The point and partials to total order 4 over `uv`, as [`Surface::jet_over`] encloses
    /// them to order 2 ([`Patch::jet4`]), the parts' hull.
    #[must_use]
    pub fn jet4_over(&self, uv: Extent2d) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        self.over_pieces(uv, false, Patch::jet4, |a, b| {
            SurfaceJet::from_fn(|i, k| match (a.get(i, k), b.get(i, k)) {
                (Some([a0, a1, a2]), Some([b0, b1, b2])) => [a0.hull(b0), a1.hull(b1), a2.hull(b2)],
                _ => [Ivl::whole(); 3],
            })
        })
    }

    /// `each` over the parts of `uv` (module docs: arc breaks, knot lines), joined; with
    /// `swept`, a revolution's or extrusion's too, at its arcs. A periodic NURBS surface's
    /// range past its period is taken into it by whole periods first, as [`Surface::box_over`]
    /// takes it (review chart-review-4 F3): the end span's polynomial read on past the
    /// period's end is not the surface there, so a jet and a box over one range enclose one
    /// map.
    fn over_pieces<'s, R>(
        &'s self,
        uv: Extent2d,
        swept: bool,
        each: impl Fn(&Patch<'s>, Ivl, Ivl) -> Option<R>,
        join: impl Fn(R, R) -> R,
    ) -> Option<R> {
        self.over_pieces_by(uv, swept, &each, &join)
    }

    /// [`Surface::over_pieces`] with its readers borrowed, so a periodic range's parts are
    /// read by the same ones.
    fn over_pieces_by<'s, R, F, J>(
        &'s self,
        uv: Extent2d,
        swept: bool,
        each: &F,
        join: &J,
    ) -> Option<R>
    where
        F: Fn(&Patch<'s>, Ivl, Ivl) -> Option<R>,
        J: Fn(R, R) -> R,
    {
        if let Self::Nurbs(n) = self
            && let Some(at) = off_knots(n, uv)
        {
            return over_parts(at, |e| self.over_pieces_by(e, swept, each, join), join);
        }
        let u = (uv.min().x, uv.max().x);
        let v = (uv.min().y, uv.max().y);
        let cut = |arcs_u: Option<Arcs>, arcs_v: Option<Arcs>| {
            Some((parts(u, (arcs_u, 1))?, parts(v, (arcs_v, 1))?))
        };
        let knots = |n: &NurbsSurface<3>| {
            let ends = |k: Vec<(f64, f64, usize)>| k.into_iter().map(|(a, b, _)| (a, b)).collect();
            Some((
                ends(knot_parts(n.knot_vector(ParamAxis::U), u.0, u.1)?),
                ends(knot_parts(n.knot_vector(ParamAxis::V), v.0, v.1)?),
            ))
        };
        let (us, vs): (Vec<Span>, Vec<Span>) = match self {
            Self::Plane(_) => cut(None, None)?,
            Self::Cylinder(s) => cut(Some(s.arcs()), None)?,
            Self::Cone(_) => cut(Some(cone::U), None)?,
            Self::Sphere(_) => cut(Some(sphere::U), Some(sphere::V))?,
            Self::Torus(_) => cut(Some(torus::TURN), Some(torus::TURN))?,
            Self::Nurbs(n) => knots(n)?,
            Self::Procedural(p)
                if swept
                    && p.exact_net().is_none()
                    && matches!(
                        p.definition(),
                        Definition::Revolution(_) | Definition::Extrusion(_)
                    ) =>
            {
                let [cu, cv] = p.near_arcs();
                cut(cu, cv)?
            }
            Self::Procedural(_) => return None,
        };
        let mut out: Option<R> = None;
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                let patch = Patch::at(self, Point2::new(u0, v0))?;
                let r = each(&patch, Ivl::new(u0, u1), Ivl::new(v0, v1))?;
                out = Some(match out {
                    None => r,
                    Some(o) => join(o, r),
                });
            }
        }
        out
    }
}

/// A part's ends in one parameter.
type Span = (f64, f64);

/// At least what the straight segment between `from` and `to` steps at the cuts of `n` across
/// `axis`, which no partial counts: a cut's gap for each it passes or ends on, a rounding from one
/// counted as on it, and twice that for a segment along a cut, which may be read from the other
/// side at both its ends. Nothing for a net with no period there or with no gap. `None` where the
/// gap has no bound, or is asked past the net's own end across, where the bound does not hold.
fn steps(n: &NurbsSurface<3>, axis: ParamAxis, from: Point2, to: Point2) -> Option<f64> {
    let Some(period) = n.period(axis) else {
        return Some(0.0);
    };
    let ([a, b], ends) = match axis {
        ParamAxis::U => ([from.x, to.x], [from.y, to.y]),
        ParamAxis::V => ([from.y, to.y], [from.x, to.x]),
    };
    if from == to {
        return Some(0.0);
    }
    let base = Ivl::from(n.knot_vector(axis).ends().0);
    let turns = |x: f64| (Ivl::from(x) - base) / Ivl::from(period);
    let met = turns(a.max(b)).hi.floor() - turns(a.min(b)).lo.ceil() + 1.0;
    let count = if a == b { 2.0 * met } else { met };
    if count <= 0.0 {
        return Some(0.0);
    }
    let gap = step(n, axis, ends)?;
    count
        .is_finite()
        .then(|| (Ivl::from(count) * Ivl::from(gap)).hi)
}

/// The gap at the cut of `n` across `axis` ([`NurbsSurface::cut_gap`]), between the parameters
/// `ends` the other way. `None` where it has no bound: past the net's own end there too, unless
/// it is nothing.
fn step(n: &NurbsSurface<3>, axis: ParamAxis, ends: [f64; 2]) -> Option<f64> {
    let across = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    n.cut_gap(axis)
        .filter(|&gap| gap == 0.0 || ends.iter().all(|&x| n.param_domain(across).holds(x)))
}

/// The longest `S_u du + S_v dv` may be for partials in `jet`.
fn moved(jet: &Jet1, du: Ivl, dv: Ivl) -> f64 {
    let along = |a: Ivl, b: Ivl| a * du + b * dv;
    let d = Vec3::new(
        along(jet.su.x, jet.sv.x),
        along(jet.su.y, jet.sv.y),
        along(jet.su.z, jet.sv.z),
    );
    d.norm().hi
}

/// The stretches of `n`'s own domain that join its lines at `lo` and `hi` of `axis`, each taken
/// into the domain as evaluation takes it, and how many times the way passes the cut or an end
/// of it is on the cut. The shorter way round, by the parameter: inside the domain, or out over
/// both its ends. Either is a way between the two lines, so a rounding in the choice only makes
/// it longer. The second stretch is of no width where there is one.
fn own_stretches(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> ([Span; 2], usize) {
    let sides = |t: f64| [Approach::Above, Approach::Below].map(|side| n.home(axis, t, side).0);
    let ([x, below], [above, y]) = (sides(lo), sides(hi));
    let on_cut = usize::from(x != below) + usize::from(above != y);
    let (first, last) = (x.min(y), x.max(y));
    match n.period(axis) {
        Some(p) if last - first > 0.5 * p => {
            let (a, b) = n.knot_vector(axis).ends();
            ([(a, first), (last, b)], on_cut + 1)
        }
        _ => ([(first, last), (last, last)], on_cut),
    }
}

/// The componentwise hull of two interval vectors.
fn vec_hull(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// `Some(n)` when every component of `n` is finite.
fn finite_vec(n: Vec3<Ivl>) -> Option<Vec3<Ivl>> {
    (n.x.is_finite() && n.y.is_finite() && n.z.is_finite()).then_some(n)
}

/// The hull over the parts of `u x v` of `S_u x S_v` (see [`Surface::normal_over`]):
/// `eval_g` is the kind's formula in [`Grad`], each part with the arc that holds its start.
fn normal_parts(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval_g: impl Fn(Grad, Grad, Point2) -> Point3<Grad>,
) -> Option<Vec3<Ivl>> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let one = Ivl::from(1.0);
    let zero = Ivl::from(0.0);
    let mut out: Option<Vec3<Ivl>> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let g = eval_g(
                Grad {
                    f: Ivl::new(u0, u1),
                    u: one,
                    v: zero,
                },
                Grad {
                    f: Ivl::new(v0, v1),
                    u: zero,
                    v: one,
                },
                Point2::new(u0, v0),
            );
            let su = Vec3::new(g.x.u, g.y.u, g.z.u);
            let sv = Vec3::new(g.x.v, g.y.v, g.z.v);
            let n = finite_vec(su.cross(sv))?;
            out = Some(out.map_or(n, |o| vec_hull(o, n)));
        }
    }
    out
}

/// `S_u x S_v` of a procedural surface over `uv` ([`Surface::normal_over`]): its exact net's,
/// a sweep's or a drafted wall's from its definition's partials ([`slopes_normal`]), or a
/// revolution's or an extrusion's from its definition. A revolution's turn cuts `u` as
/// a torus's does; an extrusion's generator runs along `u` and `v` is straight. A line or
/// conic generator is its closed form in [`Grad`], cut at its own arcs; a NURBS generator's
/// point and first derivative over each part are enclosed by the curve's interval jet
/// ([`NurbsCurve::jet_over`](scx_nurbs::NurbsCurve::jet_over), the hull of both sides across
/// a knot) and lifted to [`Grad`]:
///
/// - a revolution's with `G_u = 0` and `G_v = G'`, then turned: the product rule in [`Grad`]
///   gives `S_u = theta'(u) Z x (S - O)` and `S_v = Rot(u) G'(v)`;
/// - an extrusion's with `G_u = G'` and `G_v = 0`, then moved by `v` along its direction:
///   `S_u = G'(u)` and `S_v = along`.
fn procedural_normal(p: &Procedural, uv: Extent2d, cuts: u32) -> Option<Vec3<Ivl>> {
    if let Some(n) = p.exact_net() {
        return nurbs_normal(n, uv, cuts, patch_normal);
    }
    if matches!(
        p.definition(),
        Definition::Sweep(_) | Definition::DraftWall(_)
    ) {
        return slopes_normal(p, uv);
    }
    if !matches!(
        p.definition(),
        Definition::Revolution(_) | Definition::Extrusion(_)
    ) {
        return None;
    }
    let u = (uv.min().x, uv.max().x);
    let v = (uv.min().y, uv.max().y);
    let (cu, cv) = p.cuts(1);
    if let Some(c) = p.closed_form() {
        return normal_parts(u, v, cu, cv, |a, b, n| c.eval(a, b, n));
    }
    let zero = Ivl::from(0.0);
    match p.definition() {
        Definition::Revolution(r) => {
            let Generator::Nurbs(g) = r.generator() else {
                return None;
            };
            normal_parts(u, v, cu, cv, |a, b, n| {
                let ([px, py, pz], [[dx, dy, dz]]) = g.jet_over::<Ivl, 1>(b.f, Approach::Above);
                let at = |f: Ivl, dv: Ivl| Grad {
                    f,
                    u: zero,
                    v: dv * b.v,
                };
                r.turned(a, n.x, Point3::new(at(px, dx), at(py, dy), at(pz, dz)))
            })
        }
        Definition::Extrusion(e) => {
            let Generator::Nurbs(g) = e.generator() else {
                return None;
            };
            normal_parts(u, v, cu, cv, |a, b, _| {
                let ([px, py, pz], [[dx, dy, dz]]) = g.jet_over::<Ivl, 1>(a.f, Approach::Above);
                let at = |f: Ivl, du: Ivl| Grad {
                    f,
                    u: du * a.u,
                    v: zero,
                };
                e.at(b, Point3::new(at(px, dx), at(py, dy), at(pz, dz)))
            })
        }
        _ => None,
    }
}

/// `S_u x S_v` of a sweep (a screw's or a path's) or a drafted wall over `uv`: the box cut
/// where [`Procedural::cuts`] cuts it (a sweep's `v` at the generator's arcs, a wall's `u`),
/// and over each part the two partials [`definition_slopes`] encloses from the definition
/// (a screw's by [`Screw::partials_over`](crate::Screw), a path's by its motion in [`D1`]
/// over [`Ivl`], joined over the path's pieces `u` meets, a wall's by its line), crossed;
/// the hull over the parts. `None` where a part's partials are not enclosed (a drafted
/// meridian section) or their cross is not finite (PF2477; a NURBS generator's interval jet over a
/// part too wide to keep its tangent from zero leaves a drafted wall's turning normal with
/// no enclosure, as [`definition_along`] says).
fn slopes_normal(p: &Procedural, uv: Extent2d) -> Option<Vec3<Ivl>> {
    if let Definition::DraftWall(_) = p.definition()
        && let Some(at) = off_period(p.domain(), uv)
    {
        return over_parts(at, |e| slopes_normal(p, e), vec_hull);
    }
    over_slopes(p, uv, |su, sv| finite_vec(su.cross(sv)), vec_hull)
}

/// `each` of the two partials [`definition_slopes`] encloses over each part of `uv` (the box
/// cut where [`Procedural::cuts`] cuts it), joined.
fn over_slopes<R>(
    p: &Procedural,
    uv: Extent2d,
    each: impl Fn(Vec3<Ivl>, Vec3<Ivl>) -> Option<R>,
    join: impl Fn(R, R) -> R,
) -> Option<R> {
    let (cu, cv) = p.cuts(1);
    let us = parts((uv.min().x, uv.max().x), cu)?;
    let vs = parts((uv.min().y, uv.max().y), cv)?;
    let mut out: Option<R> = None;
    for &(v0, v1) in &vs {
        for &(u0, u1) in &us {
            let near = Point2::new(u0, v0);
            let (su, sv) = definition_slopes(p, Ivl::new(u0, u1), Ivl::new(v0, v1), near)?;
            let r = each(su, sv)?;
            out = Some(match out {
                None => r,
                Some(o) => join(o, r),
            });
        }
    }
    out
}

/// A generator's point and first derivative enclosed over `t` (a conic's `t` in turns, on
/// one quarter arc: [`Procedural::cuts`] cuts there).
fn generator_jet(g: &Generator, t: Ivl) -> (Point3<Ivl>, Vec3<Ivl>) {
    match g {
        Generator::Line { origin, direction } => {
            let d = direction.map(Ivl::from);
            (origin.map(Ivl::from) + d * t, d)
        }
        Generator::Conic { origin, a, b } => {
            // the profile's turn parameter: the quarter arcs' rational form, carried in
            // [`Grad`] along `v` for its derivative
            let g = Grad {
                f: t,
                u: Ivl::from(0.0),
                v: Ivl::from(1.0),
            };
            let (c, s) = torus::TURN.cos_sin(g, torus::TURN.piece(t.lo, Approach::Above));
            let (a, b) = (a.map(Ivl::from), b.map(Ivl::from));
            (origin.map(Ivl::from) + a * c.f + b * s.f, a * c.v + b * s.v)
        }
        Generator::Nurbs(n) => {
            let ([px, py, pz], [[dx, dy, dz]]) = n.jet_over::<Ivl, 1>(t, Approach::Above);
            (Point3::new(px, py, pz), Vec3::new(dx, dy, dz))
        }
        // a section is read with its screw ([`Procedural::section_over`]); alone it holds
        // anywhere
        Generator::Meridian { .. } => {
            let w = Ivl::whole();
            (Point3::new(w, w, w), Vec3::new(w, w, w))
        }
    }
}

/// The hull of `S_u x S_v` of a NURBS surface over its knot-span parts of `uv`.
fn nurbs_normal(
    n: &NurbsSurface<3>,
    uv: Extent2d,
    cuts: u32,
    patch: impl Fn(&NurbsSurface<3>, [usize; 2], [Ivl; 2], u32) -> Option<Vec3<Ivl>> + Copy,
) -> Option<Vec3<Ivl>> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| nurbs_normal(n, e, cuts, patch), vec_hull);
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let mut out: Option<Vec3<Ivl>> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let r = patch(n, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], cuts)?;
            out = Some(out.map_or(r, |o| vec_hull(o, r)));
        }
    }
    out
}

/// [`patch_normal`] from the partials less their travel ([`met`]); a part it bisects is
/// [`patch_normal`]'s from there on, so a part adds one pair of partials at most.
fn patch_normal_less_travel(
    n: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
) -> Option<Vec3<Ivl>> {
    let over = n.expansion_over::<1>(span, uv, About::Middle);
    match over.and_then(|e| Ok((e.partials_over(uv)?, e))) {
        Ok((j, e)) => {
            let su = met(&e, &j, ParamAxis::U, uv)?;
            let sv = met(&e, &j, ParamAxis::V, uv)?;
            finite_vec(Vec3::from(su).cross(Vec3::from(sv)))
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let [a, b] = halves(n, span, uv);
            Some(vec_hull(
                patch_normal(n, span, a, depth - 1)?,
                patch_normal(n, span, b, depth - 1)?,
            ))
        }
        Err(_) => None,
    }
}

/// `S_u x S_v` of the piece on `span` over `uv`, bisected where the form cannot prove its
/// weights positive, `depth` times at most.
fn patch_normal(
    n: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
) -> Option<Vec3<Ivl>> {
    match n.partials_over_piece::<1>(span, uv, About::Middle) {
        Ok(j) => {
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            finite_vec(Vec3::from(su).cross(Vec3::from(sv)))
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let halves = halves(n, span, uv);
            let a = patch_normal(n, span, halves[0], depth - 1)?;
            let b = patch_normal(n, span, halves[1], depth - 1)?;
            Some(vec_hull(a, b))
        }
        Err(_) => None,
    }
}

/// The range of `dir . S` over a box and the ranges of its two partials there (see
/// [`Surface::along`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Along {
    /// Holds `dir . S(u, v)` over the box.
    pub range: Ivl,
    /// Holds `dir . S_u` over the box.
    pub du: Ivl,
    /// Holds `dir . S_v` over the box.
    pub dv: Ivl,
}

impl Along {
    /// The hull of two.
    fn hull(self, b: Self) -> Self {
        Self {
            range: self.range.hull(b.range),
            du: self.du.hull(b.du),
            dv: self.dv.hull(b.dv),
        }
    }
}

/// A value with its two partials, each an enclosure over the same box: the ring the kinds'
/// formulas are evaluated in to enclose their partials (forward-mode differentiation in
/// interval arithmetic). A quotient by a value that holds 0 is the whole line.
#[derive(Clone, Copy)]
struct Grad {
    f: Ivl,
    u: Ivl,
    v: Ivl,
}

impl Add for Grad {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
        }
    }
}

impl Sub for Grad {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
        }
    }
}

impl Mul for Grad {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            f: self.f * b.f,
            u: self.u * b.f + self.f * b.u,
            v: self.v * b.f + self.f * b.v,
        }
    }
}

impl Div for Grad {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        if !(b.f.lo > 0.0 || b.f.hi < 0.0) {
            let w = Ivl::whole();
            return Self { f: w, u: w, v: w };
        }
        // q = a / b, and (a / b)' = (a' - q b') / b.
        let q = self.f / b.f;
        Self {
            f: q,
            u: (self.u - q * b.u) / b.f,
            v: (self.v - q * b.v) / b.f,
        }
    }
}

impl Ring for Grad {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Ivl::from(0.0),
            v: Ivl::from(0.0),
        }
    }
}

/// An analytic kind's terms over each part of `u × v` (cut at its arcs' breaks), the
/// direction left out: [`along_kind`] takes the dot products, the range along a direction
/// the hull of the parts' mean-value ranges met with the natural enclosure. `None` where the
/// arcs cannot be cut.
fn along_parts(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval_g: impl Fn(Grad, Grad, Point2) -> Point3<Grad>,
    eval_i: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
) -> Option<Vec<KindPart>> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let mut out = Vec::with_capacity(us.len() * vs.len());
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let (ui, vi) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
            let near = Point2::new(u0, v0);
            let (mu, mv) = (ui.mid(), vi.mid());
            let one = Ivl::from(1.0);
            let zero = Ivl::from(0.0);
            let g = eval_g(
                Grad {
                    f: ui,
                    u: one,
                    v: zero,
                },
                Grad {
                    f: vi,
                    u: zero,
                    v: one,
                },
                near,
            );
            out.push(KindPart {
                // The kind's formula in intervals over the part: tight where it is monotone
                // per arc.
                natural: eval_i(ui, vi, near),
                su: Point3::new(g.x.u, g.y.u, g.z.u),
                sv: Point3::new(g.x.v, g.y.v, g.z.v),
                mid: eval_i(Ivl::from(mu), Ivl::from(mv), near),
                hu: ivl_half(ui, mu),
                hv: ivl_half(vi, mv),
            });
        }
    }
    Some(out)
}

/// One part of an analytic kind's [`along_parts`]: the point enclosed over it, its two
/// partials over it, the point at its middle and `|x - m|` along each side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KindPart {
    natural: Point3<Ivl>,
    su: Point3<Ivl>,
    sv: Point3<Ivl>,
    mid: Point3<Ivl>,
    hu: f64,
    hv: f64,
}

/// [`Surface::along`] along `d` from an analytic kind's parts: the hull over the parts of
/// each one's mean-value range met with its natural enclosure; `None` when a part's range is
/// not finite (or there is no part).
fn along_kind(parts: &[KindPart], d: [Ivl; 3]) -> Option<Along> {
    let mut out: Option<Along> = None;
    for p in parts {
        let natural = dot_ivl(d, p.natural);
        let su = dot_ivl(d, p.su);
        let sv = dot_ivl(d, p.sv);
        let m = dot_ivl(d, p.mid);
        let mean = m + su * Ivl::new(-p.hu, p.hu) + sv * Ivl::new(-p.hv, p.hv);
        let r = mean.narrowed(natural);
        if !r.is_finite() {
            return None;
        }
        let a = Along {
            range: r,
            du: su,
            dv: sv,
        };
        out = Some(out.map_or(a, |o| o.hull(a)));
    }
    out
}

/// `d . p` in interval arithmetic.
fn dot_ivl(d: [Ivl; 3], p: Point3<Ivl>) -> Ivl {
    d[0] * p.x + d[1] * p.y + d[2] * p.z
}

/// The range along `d` of a NURBS surface over `uv`: the hull over its knot-span parts of
/// each part's mean-value range (see [`Surface::range_along`]).
fn nurbs_along(n: &NurbsSurface<3>, d: [Ivl; 3], uv: Extent2d, cuts: u32) -> Option<Along> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| nurbs_along(n, d, e, cuts), Along::hull);
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let mut out: Option<Along> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let r = patch_along(n, d, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], cuts)?;
            out = Some(out.map_or(r, |o| o.hull(r)));
        }
    }
    out
}

/// The mean-value range along `d` of the piece on `span` over `uv`, bisected where the
/// form cannot prove its weights positive, `depth` times at most.
fn patch_along(
    n: &NurbsSurface<3>,
    d: [Ivl; 3],
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
) -> Option<Along> {
    let dot = |a: [Ivl; 3]| d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
    let [u, v] = uv;
    let (mu, mv) = (u.mid(), v.mid());
    match whole_and_middle(n, span, uv) {
        Ok((j, m)) => {
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                return None;
            };
            // |x - m| over the part, each end rounded outward.
            let hu = Ivl::new(-ivl_half(u, mu), ivl_half(u, mu));
            let hv = Ivl::new(-ivl_half(v, mv), ivl_half(v, mv));
            let mean = dot(m) + dot(su) * hu + dot(sv) * hv;
            let boxed = dot(j.point());
            let (du, dv) = (dot(su), dot(sv));
            Some(Along {
                range: mean.narrowed(boxed),
                du,
                dv,
            })
        }
        Err(e) if depth > 0 && is_unproved(&e) => {
            let halves = halves(n, span, [u, v]);
            let a = patch_along(n, d, span, halves[0], depth - 1)?;
            let b = patch_along(n, d, span, halves[1], depth - 1)?;
            Some(a.hull(b))
        }
        _ => None,
    }
}

/// A surface's [`Surface::along`] over one box with the direction left out
/// ([`Surface::along_form`]).
#[derive(Debug, Clone)]
pub enum AlongForm<'s> {
    /// A NURBS surface's parts, each [`patch_along`]'s terms before the dot product.
    Parts(Vec<AlongPart>),
    /// An analytic kind's parts, each [`along_parts`]'s terms before the dot product.
    Analytic(Vec<KindPart>),
    /// A procedural surface without a closed form or exact net over the box, worked out per
    /// direction, a patch of its nets bisected at most so many times.
    Kind(&'s Surface, Extent2d, u32),
}

/// One part of a NURBS surface's [`AlongForm`]: the point at its middle, the partials and
/// the point enclosed over it, and `|x - m|` along each side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlongPart {
    mid: [Ivl; 3],
    su: [Ivl; 3],
    sv: [Ivl; 3],
    hu: Ivl,
    hv: Ivl,
    boxed: [Ivl; 3],
}

impl AlongPart {
    /// [`Surface::along`] along `dir` over the part, the same bits.
    #[must_use]
    pub fn along(&self, dir: Vec3) -> Along {
        self.along_d([Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)])
    }

    /// [`Surface::range_along`] along `dir` over the part, the same bits.
    #[must_use]
    pub fn range_along(&self, dir: Vec3) -> Ivl {
        self.along(dir).range
    }

    /// [`patch_along`]'s mean-value range along `d`.
    fn along_d(&self, d: [Ivl; 3]) -> Along {
        let dot = |a: [Ivl; 3]| d[0] * a[0] + d[1] * a[1] + d[2] * a[2];
        let mean = dot(self.mid) + dot(self.su) * self.hu + dot(self.sv) * self.hv;
        Along {
            range: mean.narrowed(dot(self.boxed)),
            du: dot(self.su),
            dv: dot(self.sv),
        }
    }
}

impl AlongForm<'_> {
    /// [`Surface::along`] along `dir` over the form's box, the same bits.
    #[must_use]
    pub fn along(&self, dir: Vec3) -> Option<Along> {
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        match self {
            Self::Parts(parts) => parts.iter().map(|p| p.along_d(d)).reduce(Along::hull),
            Self::Analytic(parts) => along_kind(parts, d),
            Self::Kind(s, uv, cuts) => s.along_d(d, *uv, *cuts),
        }
    }

    /// [`Surface::range_along`] along `dir` over the form's box, the same bits.
    #[must_use]
    pub fn range_along(&self, dir: Vec3) -> Option<Ivl> {
        self.along(dir).map(|a| a.range)
    }

    /// How many parts each direction is read over.
    #[must_use]
    pub const fn parts(&self) -> usize {
        match self {
            Self::Parts(parts) => parts.len(),
            Self::Analytic(parts) => parts.len(),
            Self::Kind(..) => 1,
        }
    }

    /// The form when it is one NURBS part (a box within one knot span whose weights the
    /// form proves positive whole), which a caller may keep by value.
    #[must_use]
    pub fn single(&self) -> Option<AlongPart> {
        match self {
            Self::Parts(parts) => match parts.as_slice() {
                [one] => Some(*one),
                _ => None,
            },
            Self::Analytic(_) | Self::Kind(..) => None,
        }
    }
}

/// [`Surface::along`] over many boxes of one surface, along any directions (a proof's cells,
/// halved in turn, against each plane the face is paired with): each whole knot span of a
/// NURBS surface that a box covers is kept as its [`AlongPart`]s ([`patch_form`]'s, with the
/// direction left out), so a span two boxes share is enclosed once. A part cut by a box's side is
/// kept while the same box is asked, as a proof asks one box along several directions, and is
/// let go at the next box. A proof that halves the cells of two faces in turn asks a face's cell
/// again for each half of the other's: [`Self::over_halves`] keeps the cut parts from box to box,
/// until [`MOST_CUT_PARTS`] are held. [`AlongPart::along`] is [`patch_along`]'s
/// range bit for bit and the hull over the parts is the same min and max, so every answer
/// is [`Surface::along`]'s, bit for bit; any other kind is asked each time.
///
/// **Cost.** One lookup a whole span, against [`whole_and_middle`]'s expansion a span: a
/// box covering `k` spans asks about all of them, and its halves ask the same ones again.
/// Memory: the whole spans asked, a few hundred bytes each, at most the net's span count, and as
/// much for each cut one: those of one box, and [`MOST_CUT_PARTS`] more over halves.
#[derive(Debug)]
pub struct AlongKept<'s> {
    surface: &'s Surface,
    spans: BTreeMap<[usize; 2], Option<Vec<AlongPart>>>,
    cuts: Cuts,
}

/// A part of a box: its span, and its bounds' bits.
type CutSpan = ([usize; 2], [u64; 4]);

/// How many cut parts are held before a new box lets them go ([`AlongKept::over_halves`]).
const MOST_CUT_PARTS: usize = 1024;

/// The parts that the sides of boxes cut ([`AlongKept`]), `of` the box asked last. A new box lets
/// them go where more than `most` are held.
#[derive(Debug)]
struct Cuts {
    of: Option<[u64; 4]>,
    most: usize,
    parts: BTreeMap<CutSpan, Option<Vec<AlongPart>>>,
}

impl<'s> AlongKept<'s> {
    /// `surface`, nothing kept yet.
    #[must_use]
    pub const fn new(surface: &'s Surface) -> Self {
        Self::holding(surface, 0)
    }

    /// [`Self::new`] for a proof that asks the same box again after others: the cut parts are kept
    /// from box to box too. Where each box is asked once, keeping them only costs.
    #[must_use]
    pub const fn over_halves(surface: &'s Surface) -> Self {
        Self::holding(surface, MOST_CUT_PARTS)
    }

    const fn holding(surface: &'s Surface, most: usize) -> Self {
        Self {
            surface,
            spans: BTreeMap::new(),
            cuts: Cuts {
                of: None,
                most,
                parts: BTreeMap::new(),
            },
        }
    }

    /// [`Surface::along`] along `dir` over `uv`, the same bits.
    pub fn along(&mut self, dir: Vec3, uv: Extent2d) -> Option<Along> {
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        match self.surface {
            Surface::Nurbs(n) => {
                let of = [uv.min().x, uv.min().y, uv.max().x, uv.max().y].map(f64::to_bits);
                if self.cuts.of != Some(of) {
                    self.cuts.of = Some(of);
                    if self.cuts.parts.len() > self.cuts.most {
                        self.cuts.parts.clear();
                    }
                }
                kept_nurbs_along(n, d, uv, &mut self.spans, &mut self.cuts)
            }
            s => s.along_d(d, uv, BISECT),
        }
    }
}

/// The parts [`Surface::over_pieces_by`] cuts `uv` into on the NURBS surface `n`, pushed onto
/// `out`: taken into its periods, then cut at its knot lines. `None` where it cannot cut.
pub(crate) fn nurbs_jet_parts(
    n: &NurbsSurface<3>,
    uv: Extent2d,
    out: &mut Vec<(Ivl, Ivl)>,
) -> Option<()> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| nurbs_jet_parts(n, e, out), |(), ()| ());
    }
    let us = knot_parts(n.knot_vector(ParamAxis::U), uv.min().x, uv.max().x)?;
    let vs = knot_parts(n.knot_vector(ParamAxis::V), uv.min().y, uv.max().y)?;
    for &(u0, u1, _) in &us {
        for &(v0, v1, _) in &vs {
            out.push((Ivl::new(u0, u1), Ivl::new(v0, v1)));
        }
    }
    Some(())
}

/// `0..m` ends first, then the middle of each run left between read ones, breadth first.
fn spread(m: usize) -> Vec<usize> {
    let mut out = Vec::with_capacity(m);
    let Some(last) = m.checked_sub(1) else {
        return out;
    };
    out.push(0);
    if last > 0 {
        out.push(last);
    }
    let mut runs = std::collections::VecDeque::from([(0, last)]);
    while let Some((a, b)) = runs.pop_front() {
        if b - a > 1 {
            let mid = a + (b - a) / 2;
            out.push(mid);
            runs.push_back((a, mid));
            runs.push_back((mid, b));
        }
    }
    out
}

/// [`nurbs_along`] with each whole knot span read from `spans`, each other part from `cuts`
/// ([`AlongKept`]).
fn kept_nurbs_along(
    n: &NurbsSurface<3>,
    d: [Ivl; 3],
    uv: Extent2d,
    spans: &mut BTreeMap<[usize; 2], Option<Vec<AlongPart>>>,
    cuts: &mut Cuts,
) -> Option<Along> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| kept_nurbs_along(n, d, e, spans, cuts), Along::hull);
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    // Whether `(a, b)` is the whole span `s` of `k`.
    let whole = |k: &KnotVector, a: f64, b: f64, s: usize| {
        let kn = k.knots();
        kn.get(s) == Some(&a) && kn.get(s + 1) == Some(&b)
    };
    let mut out: Option<Along> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let uv = [Ivl::new(u0, u1), Ivl::new(v0, v1)];
            let form = || {
                let mut parts = Vec::new();
                patch_form(n, [su, sv], uv, BISECT, &mut parts).map(|()| parts)
            };
            let parts = if whole(ku, u0, u1, su) && whole(kv, v0, v1, sv) {
                spans.entry([su, sv]).or_insert_with(form)
            } else {
                let at = [u0, u1, v0, v1].map(f64::to_bits);
                cuts.parts.entry(([su, sv], at)).or_insert_with(form)
            };
            let r = parts
                .as_ref()?
                .iter()
                .map(|p| p.along_d(d))
                .reduce(Along::hull)?;
            out = Some(out.map_or(r, |o| o.hull(r)));
        }
    }
    out
}

/// [`Surface::along_patches`] of the net `n`.
fn patches_over(n: &NurbsSurface<3>, uv: Extent2d, most: usize) -> Option<usize> {
    let at = |lo: Point2, hi: Point2| -> Option<usize> {
        let us = spans_within(n.knot_vector(ParamAxis::U), [lo.x, hi.x], most)?;
        let vs = spans_within(n.knot_vector(ParamAxis::V), [lo.y, hi.y], most)?;
        us.checked_mul(vs).filter(|&k| k <= most)
    };
    let Some(home) = off_knots(n, uv) else {
        return at(uv.min(), uv.max());
    };
    let [us, vs] = home?;
    let mut all = 0_usize;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let k = at(Point2::new(u0, v0), Point2::new(u1, v1))?;
            all = all.checked_add(k).filter(|&k| k <= most)?;
        }
    }
    Some(all)
}

/// Whether a surface in a volume is one map of a surface that is not itself in a volume. A chain
/// is not looked into: it may be any length, and hold chains.
fn carried_once(s: &InVolume) -> bool {
    let again = matches!(s.base(), Surface::Procedural(b)
        if matches!(b.definition(), Definition::InVolume(_)));
    !again && !matches!(s.map(), VolumeMap::Chain(_))
}

/// How many spans of a drafted wall's generator are read over `uv`: none of a line or conic.
/// `None` for more than `most`, and for a meridian section.
fn draft_spans(w: &DraftWall, d: UvDomain, uv: Extent2d, most: usize) -> Option<usize> {
    let n = match w.generator() {
        Generator::Line { .. } | Generator::Conic { .. } => return Some(0),
        Generator::Meridian { .. } => return None,
        Generator::Nurbs(n) => n,
    };
    let us = match off_period(d, uv) {
        Some(home) => home?[0].clone(),
        None => vec![(uv.min().x, uv.max().x)],
    };
    us.into_iter().try_fold(0_usize, |all, (lo, hi)| {
        all.checked_add(spans_within(n.knot_vector(), [lo, hi], most)?)
            .filter(|&k| k <= most)
    })
}

/// How many parts [`knot_parts`] cuts `[lo, hi]` into; `None` for more than `most`.
fn spans_within(k: &KnotVector, [lo, hi]: [f64; 2], most: usize) -> Option<usize> {
    let mut rest = k.knots();
    let mut count = 1_usize;
    let mut from = lo;
    loop {
        rest = rest.get(rest.partition_point(|&x| x <= from)..)?;
        if count > most {
            return None;
        }
        match rest.first() {
            Some(&x) if x < hi => (from, count) = (x, count + 1),
            _ => return Some(count),
        }
    }
}

/// [`nurbs_along`]'s parts with the direction left out, in its order, each patch bisected at most
/// `cuts` times.
fn nurbs_form(n: &NurbsSurface<3>, uv: Extent2d, cuts: u32) -> Option<Vec<AlongPart>> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(
            at,
            |e| nurbs_form(n, e, cuts),
            |mut a, b| {
                a.extend(b);
                a
            },
        );
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let mut out = Vec::new();
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let part = [Ivl::new(u0, u1), Ivl::new(v0, v1)];
            patch_form(n, [su, sv], part, cuts, &mut out)?;
        }
    }
    (!out.is_empty()).then_some(out)
}

/// [`Surface::partial_across`] of a rational net: the hull over its knot-span parts.
fn nurbs_across(n: &NurbsSurface<3>, across: ParamAxis, uv: Extent2d) -> Option<[Ivl; 3]> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| nurbs_across(n, across, e), hull_each);
    }
    let us = knot_parts(n.knot_vector(ParamAxis::U), uv.min().x, uv.max().x)?;
    let vs = knot_parts(n.knot_vector(ParamAxis::V), uv.min().y, uv.max().y)?;
    let mut out: Option<[Ivl; 3]> = None;
    for &(u0, u1, su) in &us {
        for &(v0, v1, sv) in &vs {
            let part = [Ivl::new(u0, u1), Ivl::new(v0, v1)];
            let d = patch_across(n, across, [su, sv], part, BISECT, true)?;
            out = Some(out.map_or(d, |o| hull_each(o, d)));
        }
    }
    out
}

/// The hull of two boxes, axis by axis.
fn hull_each([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> [Ivl; 3] {
    [ax.hull(bx), ay.hull(by), az.hull(bz)]
}

/// [`nurbs_across`] of the piece on `span` over `uv`, bisected where the form cannot prove
/// its weights positive, `depth` times at most (as [`patch_along`]). The enclosure less the
/// travel is taken where `less` asks, never on the halves: a part adds one at most.
fn patch_across(
    n: &NurbsSurface<3>,
    across: ParamAxis,
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
    less: bool,
) -> Option<[Ivl; 3]> {
    let over = n.expansion_over::<1>(span, uv, About::Middle);
    match over.and_then(|e| Ok((e.partials_over(uv)?, e))) {
        Ok((j, e)) if less => met(&e, &j, across, uv),
        Ok((j, _)) => partial_of(&j, across),
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let [a, b] = halves(n, span, uv);
            Some(hull_each(
                patch_across(n, across, span, a, depth - 1, false)?,
                patch_across(n, across, span, b, depth - 1, false)?,
            ))
        }
        Err(_) => None,
    }
}

/// The partial along `across` in the expansion's enclosure `j` over `uv`, met with the one
/// less the travel along the other parameter ([`Expansion::partial_less_travel`]) where that
/// is read; `None` where `j` does not hold it.
fn met(
    e: &Expansion<'_, 3, 1>,
    j: &SurfaceJet<[Ivl; 3], 1>,
    across: ParamAxis,
    uv: [Ivl; 2],
) -> Option<[Ivl; 3]> {
    let [x, y, z] = partial_of(j, across)?;
    Some(match e.partial_less_travel(across, uv) {
        Ok(Some([lx, ly, lz])) => [x.narrowed(lx), y.narrowed(ly), z.narrowed(lz)],
        Ok(None) | Err(_) => [x, y, z],
    })
}

/// The first partial along `across` in `j`.
fn partial_of(j: &SurfaceJet<[Ivl; 3], 1>, across: ParamAxis) -> Option<[Ivl; 3]> {
    if across == ParamAxis::U {
        j.get(1, 0)
    } else {
        j.get(0, 1)
    }
}

/// Whether `uv` lies over at most [`LESS_PARTS`] knot-span parts of `n`, the parts of a box
/// past a closed net's cut counted together. Read from the knots alone, no further than the
/// first part past the count.
fn few_parts(n: &NurbsSurface<3>, uv: Extent2d) -> bool {
    let count = |e: Extent2d, most: usize| {
        let along = |axis, lo, hi| spans_over(n.knot_vector(axis), lo, hi, most);
        along(ParamAxis::U, e.min().x, e.max().x) * along(ParamAxis::V, e.min().y, e.max().y)
    };
    let mut left = LESS_PARTS;
    let mut take = |e: Extent2d| {
        left = left.checked_sub(count(e, LESS_PARTS))?;
        Some(())
    };
    match off_knots(n, uv) {
        Some(at) => over_parts(at, take, |(), ()| ()),
        None => take(uv),
    }
    .is_some()
}

/// The knot spans `[lo, hi]` lies over ([`knot_parts`]' count), or `most + 1` where more.
fn spans_over(k: &KnotVector, lo: f64, hi: f64, most: usize) -> usize {
    let knots = k.knots();
    let mut at = knots.partition_point(|&x| x <= lo);
    let mut spans = 1;
    while spans <= most {
        let Some(&x) = knots.get(at).filter(|&&x| x < hi) else {
            break;
        };
        spans += 1;
        at += knots
            .get(at..)
            .unwrap_or_default()
            .partition_point(|&y| y <= x);
    }
    spans
}

/// [`patch_along`]'s parts with the direction left out, pushed onto `out` in its order.
fn patch_form(
    n: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
    depth: u32,
    out: &mut Vec<AlongPart>,
) -> Option<()> {
    let [u, v] = uv;
    let (mu, mv) = (u.mid(), v.mid());
    match whole_and_middle(n, span, uv) {
        Ok((j, m)) => {
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                return None;
            };
            out.push(AlongPart {
                mid: m,
                su,
                sv,
                hu: Ivl::new(-ivl_half(u, mu), ivl_half(u, mu)),
                hv: Ivl::new(-ivl_half(v, mv), ivl_half(v, mv)),
                boxed: j.point(),
            });
            Some(())
        }
        Err(e) if depth > 0 && is_unproved(&e) => {
            let halves = halves(n, span, [u, v]);
            patch_form(n, span, halves[0], depth - 1, out)?;
            patch_form(n, span, halves[1], depth - 1, out)
        }
        _ => None,
    }
}

/// The partials to order 1 of the piece on `span` over `uv` and its point at the middle
/// `(u.mid(), v.mid())`, both about that middle: `partials_over_piece::<1>` over `uv` and
/// `partials_over_piece::<0>` at the middle, bit for bit, from one expansion at the middle
/// (the homogeneous partials there, which both take; the middle's point is their order
/// `(0, 0)` with no Taylor term, over the same weight and point subtracted). Both sum the
/// net along `u` first unless `uv` is one point wide along `v` alone; there, and where the
/// expansion is refused (a range not finite, a span not a piece), each is asked as before,
/// so the bits are theirs. The error is a weight not proved positive where either has that one,
/// for a caller halves such a box, else the first of theirs.
///
/// **Cost.** One expansion and two Taylor sums, against two expansions: the middle's
/// basis derivatives and net sum are not taken again. Where the weight is not proved positive
/// over `uv`, its own sums at most ([`NurbsSurface::expansion_over`]).
fn whole_and_middle(
    n: &NurbsSurface<3>,
    span: [usize; 2],
    uv: [Ivl; 2],
) -> Result<(SurfaceJet<[Ivl; 3], 1>, [Ivl; 3]), NurbsSurfaceError> {
    let [u, v] = uv;
    let middle = [Ivl::from(u.mid()), Ivl::from(v.mid())];
    // One point wide along `v` alone, the expansion sums `v`'s direction first and the
    // middle's own `u`'s: their points' roundings differ.
    let v_first = u.lo != u.hi && v.lo == v.hi;
    let found = if v_first {
        None
    } else {
        n.expansion_over::<1>(span, uv, About::Middle)
            .and_then(|e| Ok((e.partials_over(uv)?, e)))
            .map_or_else(
                |e| is_unproved(&e).then_some(Err(e)),
                |(whole, e)| Some(e.partials_over(middle).map(|m| (whole, m.point()))),
            )
    };
    found.unwrap_or_else(|| {
        let whole = n.partials_over_piece::<1>(span, uv, About::Middle);
        let at = n.partials_over_piece::<0>(span, middle, About::Middle);
        match (whole, at) {
            (Err(e), _) | (_, Err(e)) if is_unproved(&e) => Err(e),
            (whole, at) => Ok((whole?, at?.point())),
        }
    })
}

/// Whether `e` is the error of a box whose weight is not proved positive.
const fn is_unproved(e: &NurbsSurfaceError) -> bool {
    matches!(
        e,
        NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })
    )
}

/// The distance from `m` to the far end of `t`, rounded up: `|x - m| <= this` over `t`.
fn ivl_half(t: Ivl, m: f64) -> f64 {
    let a = Ivl::from(t.hi) - Ivl::from(m);
    let b = Ivl::from(m) - Ivl::from(t.lo);
    a.hi.max(b.hi)
}

/// A sphere or torus has two independent arc coordinates. Evaluate each
/// longitude and meridian interval once, then combine them in the same
/// order as [`analytic`]. Keep each cell separate until after the frame
/// transform so the enclosure has exactly the same endpoints.
fn revolved_box(
    u: (f64, f64),
    v: (f64, f64),
    [turn, profile]: [Arcs; 2],
    per_arc: usize,
    axes: crate::common::Axes,
    meridian: impl Fn(Ivl, f64) -> (Ivl, Ivl),
) -> Option<Extent3d> {
    let us = parts(u, (Some(turn), per_arc))?;
    let rows = map_parts(v, (Some(profile), per_arc), |a, b| {
        meridian(Ivl::new(a, b), a)
    })?;
    let mut out: Option<Extent3d> = None;
    for (a, b) in us {
        let cs = turn.cos_sin(Ivl::new(a, b), turn.piece(a, Approach::Above));
        for &(radius, height) in &rows {
            let cell = ivl_box(axes.at_in(cs, radius, height))?;
            out = Some(match out {
                Some(prev) => prev.union(cell),
                None => cell,
            });
        }
    }
    out
}

/// The hull of `eval` over the parts of `u × v`, each evaluated with the formula of the arc
/// that holds its start (its own arc: a part ends at the next break).
fn analytic(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
) -> Option<Extent3d> {
    analytic_with(u, v, cut_u, cut_v, eval, ivl_box, Extent3d::union)
}

/// [`analytic`] with the finish of each part (`fin`) and the join of the parts' results.
fn analytic_with<R>(
    u: (f64, f64),
    v: (f64, f64),
    cut_u: (Option<Arcs>, usize),
    cut_v: (Option<Arcs>, usize),
    eval: impl Fn(Ivl, Ivl, Point2) -> Point3<Ivl>,
    fin: impl Fn(Point3<Ivl>) -> Option<R>,
    join: impl Fn(R, R) -> R,
) -> Option<R> {
    let us = parts(u, cut_u)?;
    let vs = parts(v, cut_v)?;
    let mut out: Option<R> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let b = fin(eval(
                Ivl::new(u0, u1),
                Ivl::new(v0, v1),
                Point2::new(u0, v0),
            ))?;
            out = Some(match out {
                None => b,
                Some(o) => join(o, b),
            });
        }
    }
    out
}

/// `[lo, hi]` cut at the breaks of `arcs` strictly inside it, and each piece in `per` equal
/// parts, consecutive parts sharing their ends bit for bit. A range over more than two
/// turns gives way to one whole turn (the surface over it is the same set). `None` when
/// the range is not finite or spans over a thousand turns.
fn parts(span: (f64, f64), cut: (Option<Arcs>, usize)) -> Option<Vec<(f64, f64)>> {
    map_parts(span, cut, |a, b| (a, b))
}

/// Collect a value per part directly, without a second allocation for the rows.
fn map_parts<T>(
    (lo, hi): (f64, f64),
    (arcs, per): (Option<Arcs>, usize),
    map: impl Fn(f64, f64) -> T,
) -> Option<Vec<T>> {
    let mut cuts = vec![lo];
    if let Some(a) = arcs {
        let breaks = a.breaks(lo, hi)?;
        if breaks.len() > 8 {
            // Breaks 0..=4 bound one whole turn.
            cuts = breaks.get(..5)?.to_vec();
        } else {
            cuts.extend(breaks);
            cuts.push(hi);
        }
    } else {
        cuts.push(hi);
    }
    let mut out = Vec::with_capacity((cuts.len() - 1) * per);
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        let n = if b > a { per } else { 1 };
        let mut prev = a;
        for i in 1..=n {
            let x = if i == n {
                b
            } else {
                (a + (b - a) * (i as f64 / n as f64)).clamp(prev, b)
            };
            out.push(map(prev, x));
            prev = x;
        }
    }
    Some(out)
}

/// The box of an interval point, `None` when a bound is not finite.
fn ivl_box(p: Point3<Ivl>) -> Option<Extent3d> {
    Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
}

/// How many knots and control points a net holds.
fn numbers(n: &NurbsSurface<3>) -> usize {
    let knots = |axis| n.knot_vector(axis).knots().len();
    knots(ParamAxis::U) + knots(ParamAxis::V) + n.points().points().len()
}

/// [`Surface::box_work`] of [`procedural`].
fn procedural_work(p: &Procedural, uv: Extent2d) -> usize {
    let on_net = p.proved_net_over(&uv).map(|(n, _)| numbers(n));
    if let (Some(net), Some(_)) = (on_net, p.exact_net()) {
        return net;
    }
    if on_net.is_none()
        && let Some(at) = off_period(p.domain(), uv)
    {
        let part = |e| Some(procedural_work(p, e));
        return over_parts(at, part, usize::saturating_add).unwrap_or(0);
    }
    let (cu, cv) = p.cuts(PER_ARC);
    let count = |(lo, hi), cut| parts((lo, hi), cut).map_or(0, |all| all.len());
    let evals = count((uv.min().x, uv.max().x), cu) * count((uv.min().y, uv.max().y), cv);
    let mut work = evals.saturating_mul(p.reads());
    if let (None, Definition::Offset(o)) = (on_net, p.definition()) {
        // The base's box, and its normal's.
        let base = (o.on_base(uv)).map_or(0, |(base, over)| base.box_work(over));
        work = work.saturating_add(base.saturating_mul(2));
    }
    work.saturating_add(on_net.unwrap_or(0))
}

/// [`Procedural::reads`] of a definition being made: the lists its evaluation goes through,
/// and for a base the count the base keeps.
pub(crate) fn numbers_read(def: &Definition) -> usize {
    let generator = |g: Generator| match g {
        Generator::Line { .. } | Generator::Conic { .. } => 1,
        Generator::Nurbs(n) => n.knots().len() + n.points().len(),
        Generator::Meridian { source, .. } => source.knots().len() + source.points().len(),
    };
    let base = |s: &Surface| match s {
        Surface::Nurbs(n) => numbers(n),
        Surface::Procedural(p) => p.reads(),
        _ => 1,
    };
    match def {
        Definition::Revolution(r) => generator(r.generator()),
        Definition::Extrusion(e) => generator(e.generator()),
        Definition::DraftWall(w) => generator(w.generator()),
        Definition::Sweep(s) => {
            let along = match s.motion() {
                Motion::Path(m) => m.pieces(),
                Motion::Screw(m) => m.stations().len() + m.law().map_or(0, |l| l.angles().len()),
            };
            generator(s.generator()) + along
        }
        Definition::InVolume(v) => base(v.base()).saturating_add(v.map().steps()),
        // A smooth pole of the base is read on its factor.
        Definition::Offset(o) => {
            (o.pole_factors()).fold(base(o.base()), |n, f| n.saturating_add(numbers(f)))
        }
        Definition::Blend(b) => numbers(b.net()),
    }
}

/// A procedural surface's box: inside its net's box, the net's box (its control points
/// read, as a NURBS surface's are) widened outward by the net's bound, and for a net that
/// is a fit (bound above 0) where that box meets the definition's interval form; past it, and
/// for an offset whose net's pad is an estimate and no bound ([`Procedural::proved_net_over`],
/// row PF7055), interval arithmetic on the definition, cut at the arc breaks of each turn as a
/// torus is, an offset's met with its base's box moved ([`Offset::moved_box`]).
///
/// [`Offset::moved_box`]: crate::procedural::Offset::moved_box
#[inline(never)]
fn procedural(p: &Procedural, uv: Extent2d, cuts: u32) -> Option<Extent3d> {
    if let Some((n, bound)) = p.proved_net_over(&uv) {
        let b = nurbs(n, uv, cuts)?;
        let (lo, hi) = (b.min(), b.max());
        let r = Ivl::new(-bound, bound);
        let w = |x: f64| Ivl::from(x) + r;
        let (l, h) = (
            Point3::new(w(lo.x), w(lo.y), w(lo.z)),
            Point3::new(w(hi.x), w(hi.y), w(hi.z)),
        );
        let fit = Extent3d::from_bounds(l.x.lo, l.y.lo, l.z.lo, h.x.hi, h.y.hi, h.z.hi)?;
        // row PF5769: a net that is a fit holds the surface only to its bound, however small
        // `uv` is (a twisted wall's screw sweep, 3.2e-6: a foot's box past a ball centre's
        // 5e-6 aim, so no centre on that wall was ever established); the definition's own
        // interval form holds it too, at a foot to its rounding, and the box is where both do
        if bound > 0.0 {
            let (cu, cv) = p.cuts(PER_ARC);
            let own = analytic(
                (uv.min().x, uv.max().x),
                (uv.min().y, uv.max().y),
                cu,
                cv,
                |a, b, n| p.eval(a, b, n),
            );
            if let Some(both) = own.and_then(|o| o.intersect(fit)) {
                return Some(both);
            }
        }
        return Some(fit);
    }
    // A periodic direction's range brought into the period the net covers: the surface
    // over it is the same set, and a face's box past the seam by a rounding (a seam
    // pcurve at `-1e-16`) is then the net's, not the definition's interval form, which a
    // NURBS generator's spans make far wider or not finite.
    if let Some(at) = off_period(p.domain(), uv) {
        return over_parts(at, |e| procedural(p, e, cuts), Extent3d::union);
    }
    let (cu, cv) = p.cuts(PER_ARC);
    let u = (uv.min().x, uv.max().x);
    let v = (uv.min().y, uv.max().y);
    let own = analytic(u, v, cu, cv, |a, b, n| p.eval(a, b, n));
    let Definition::Offset(o) = p.definition() else {
        return own;
    };
    // The form reads the base and its normal over the whole box at once, wide on a face of
    // many spans; the base's own box is as tight as its net.
    match (own, o.moved_box(uv, cuts)) {
        // Both hold the surface, so they meet; were rounding to part them, the form stands.
        (Some(f), Some(m)) => Some(f.intersect(m).unwrap_or(f)),
        (f, m) => f.or(m),
    }
}

/// A procedural surface's range along `d`: for one that is exactly its net (a blend's), the
/// net's, partials included; for a line or conic generator, the mean-value
/// form on the definition's closed form (as an analytic kind's); for a NURBS generator, the
/// net's range widened by its bound (inside its box) or the definition's interval range
/// (past it, and where the net's pad is an estimate: [`Procedural::proved_net_over`]), with the
/// partials left unbounded (the net's partials are not within the bound of the definition's).
#[inline(never)]
fn procedural_along(p: &Procedural, d: [Ivl; 3], uv: Extent2d, cuts: u32) -> Option<Along> {
    // A surface that is exactly its net (a blend's) has the net's points and so its partials:
    // the net's along, partials included, as `procedural_normal` reads it. Without the
    // partials a search for an interior extreme (scx-bodyq's tight face box) can never prove
    // a cell monotone and halves the whole face near its extreme (PF1504).
    if let Some(n) = p.exact_net()
        && p.net_over(&uv).is_some()
    {
        return nurbs_along(n, d, uv, cuts);
    }
    // A wall that closes is read on its own turn, each side of its seam apart: the
    // definition's partials below are the generator's as it is stored there (row PF8949).
    if let Definition::DraftWall(_) = p.definition()
        && let Some(at) = off_period(p.domain(), uv)
    {
        return over_parts(at, |e| procedural_along(p, d, e, cuts), Along::hull);
    }
    let u = (uv.min().x, uv.max().x);
    let v = (uv.min().y, uv.max().y);
    let (cu, cv) = p.cuts(1);
    if let Some(c) = p.closed_form() {
        let parts = along_parts(
            u,
            v,
            cu,
            cv,
            |a, b, n| c.eval(a, b, n),
            |a, b, n| c.eval(a, b, n),
        )?;
        return along_kind(&parts, d);
    }
    let range = if let Some((n, bound)) = p.proved_net_over(&uv) {
        let r = net_range_along(n, d, uv, cuts)?;
        let m = |x: Ivl| Ivl::from(x.mag());
        let pad = (m(d[0]) + m(d[1]) + m(d[2])) * Ivl::from(bound);
        r + Ivl::new(-pad.hi, pad.hi)
    } else if let Definition::Offset(_) = p.definition() {
        // the offset's box ([`procedural`]) along `d`
        let b = procedural(p, uv, cuts)?;
        let (lo, hi) = (b.min(), b.max());
        d[0] * Ivl::new(lo.x, hi.x) + d[1] * Ivl::new(lo.y, hi.y) + d[2] * Ivl::new(lo.z, hi.z)
    } else {
        analytic_with(
            u,
            v,
            cu,
            cv,
            |a, b, n| p.eval(a, b, n),
            |q| {
                let r = d[0] * q.x + d[1] * q.y + d[2] * q.z;
                r.is_finite().then_some(r)
            },
            Ivl::hull,
        )?
    };
    // The partials are enclosed from the definition, read once in a dual number over
    // intervals (as an offset reads its base): the mean-value form about each part's middle,
    // met with the range above, falls as the square of the part where the net's range stops
    // at its bound, and the partials let a search prove a part monotone (PF1689: a coil's
    // tight box halved every cell near its extremes down to the depth cap).
    if let Some(slopes) = definition_along(p, d, uv) {
        let mut range = range.narrowed(slopes.range);
        // An offset's base moved by its distance, which the two above may be wider than: the
        // net's range by its bound however small the part is, the mean-value form by the
        // partials of the normal's length. On an offset of a flat net it is the height itself,
        // and without it a search for the box halved the whole face (#1593).
        if let Definition::Offset(o) = p.definition()
            && let Some(b) = o.moved_box(uv, cuts)
        {
            let (lo, hi) = (b.min(), b.max());
            let r = d[0] * Ivl::new(lo.x, hi.x)
                + d[1] * Ivl::new(lo.y, hi.y)
                + d[2] * Ivl::new(lo.z, hi.z);
            range = range.narrowed(r);
        }
        return Some(Along { range, ..slopes });
    }
    Some(Along {
        range,
        du: Ivl::whole(),
        dv: Ivl::whole(),
    })
}

/// A procedural surface's [`Along`] over `uv` from its definition: over each part (cut at
/// [`Procedural::cuts`]) the partials `d . S_u` and `d . S_v` ([`definition_slopes`]) and the
/// mean-value range `d . S(m) + (d . S_u) [-hu, hu] + (d . S_v) [-hv, hv]` about the part's
/// middle `m`, the point `S(m)` enclosed by the definition in intervals; the hull over the
/// parts. A partial whose enclosure is not finite (a generator's jet over a wide part can hold
/// a zero tangent, so a drafted wall's turning normal has none) is whole, the other kept, and
/// the range then whole too (the caller meets it with its own): a search can still prove the
/// part monotone the other way, and halve the way it cannot bound (PF1689). `None` where a
/// kind has no slopes, or neither partial is finite.
fn definition_along(p: &Procedural, d: [Ivl; 3], uv: Extent2d) -> Option<Along> {
    let (cu, cv) = p.cuts(1);
    let us = parts((uv.min().x, uv.max().x), cu)?;
    let vs = parts((uv.min().y, uv.max().y), cv)?;
    let mut out: Option<Along> = None;
    for &(v0, v1) in &vs {
        let vi = Ivl::new(v0, v1);
        for &(u0, u1) in &us {
            let ui = Ivl::new(u0, u1);
            let near = Point2::new(u0, v0);
            let (su, sv) = definition_slopes(p, ui, vi, near)?;
            let du = dot_ivl(d, Point3::new(su.x, su.y, su.z));
            let dv = dot_ivl(d, Point3::new(sv.x, sv.y, sv.z));
            let (mu, mv) = (ui.mid(), vi.mid());
            let at = dot_ivl(d, p.eval(Ivl::from(mu), Ivl::from(mv), near));
            let (hu, hv) = (ivl_half(ui, mu), ivl_half(vi, mv));
            if !(du.is_finite() || dv.is_finite()) {
                return None;
            }
            let range = at + du * Ivl::new(-hu, hu) + dv * Ivl::new(-hv, hv);
            let whole = |x: Ivl| if x.is_finite() { x } else { Ivl::whole() };
            let a = Along {
                range: whole(range),
                du: whole(du),
                dv: whole(dv),
            };
            out = Some(out.map_or(a, |o| o.hull(a)));
        }
    }
    out
}

/// Enclosures of `S_u` and `S_v` over `ui x vi` (one part: within one arc of each cut) from
/// the definition, the generator's point and derivatives over the part read from its interval
/// jet. A screw sweep's partials are [`Screw::partials_over`](crate::Screw)'s (as
/// `slopes_normal` reads them); a drafted wall's are its line's ([`DraftWall::column_over`],
/// a conic generator's too, row PF7883); any other kind's are its placing formula
/// ([`Procedural::placed`]) read in [`D1`] over [`Ivl`], the generator's point carrying its
/// derivative. (Not the definition's own evaluation in [`D1`]: a NURBS generator over several
/// spans and a screw's turn are enclosed from their ends or control points, which pass no
/// partials.) An offset's are [`Offset::slopes_over`](crate::procedural::Offset)'s (PF5291).
/// `None` for a drafted meridian section, an in-volume surface and a blend.
fn definition_slopes(
    p: &Procedural,
    ui: Ivl,
    vi: Ivl,
    near: Point2,
) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    let zero = Ivl::from(0.0);
    if let Definition::Offset(o) = p.definition() {
        return o.slopes_over(Extent2d::from_bounds(ui.lo, vi.lo, ui.hi, vi.hi)?);
    }
    if let Definition::DraftWall(w) = p.definition() {
        let (g, w_line) = match w.generator() {
            Generator::Line { .. } | Generator::Conic { .. } => w.closed_column_over(ui, near.x),
            Generator::Nurbs(n) => {
                let (g, [g1, g2]) = n.jet_over::<Ivl, 2>(ui, Approach::Above);
                w.column_over(
                    Point3::from_array(g),
                    Vec3::from_array(g1),
                    Vec3::from_array(g2),
                )
            }
            Generator::Meridian { .. } => return None,
        };
        let s = w.at(g, w_line, D1::v(vi));
        return Some((s.map(|c| c.du).to_vec(), s.map(|c| c.dv).to_vec()));
    }
    let (g, axis) = p.generator_along()?;
    let on_u = axis == ParamAxis::U;
    let t = if on_u { ui } else { vi };
    let (pt, dp) = p.section_over(t).unwrap_or_else(|| generator_jet(&g, t));
    if let Definition::Sweep(s) = p.definition()
        && let Motion::Screw(m) = s.motion()
    {
        return Some(m.partials_over(ui, pt, dp));
    }
    // the generator's point, its derivative along the axis it runs in
    let dual = |v: Ivl, dv: Ivl| D1 {
        v,
        du: if on_u { dv } else { zero },
        dv: if on_u { zero } else { dv },
    };
    let g = Point3::new(dual(pt.x, dp.x), dual(pt.y, dp.y), dual(pt.z, dp.z));
    let s = p.placed(D1::u(ui), D1::v(vi), g, near)?;
    Some((s.map(|c| c.du).to_vec(), s.map(|c| c.dv).to_vec()))
}

/// The parts of a box in u and in v where its places are read, as [`over_parts`] takes them;
/// `None` within where they cannot be told.
type HomeParts = Option<[Vec<(f64, f64)>; 2]>;

/// `f` over the parts `at` of a box ([`off_period`], [`off_knots`]), joined by `join`; `None`
/// when a part had none. The parts hold every parameter of the box where the surface reads it, so
/// an enclosure over them holds the surface's values over the box.
fn over_parts<T>(
    at: HomeParts,
    mut f: impl FnMut(Extent2d) -> Option<T>,
    join: impl Fn(T, T) -> T,
) -> Option<T> {
    let [us, vs] = at?;
    let mut out: Option<T> = None;
    for &(u0, u1) in &us {
        for &(v0, v1) in &vs {
            let b = Extent2d::from_bounds(u0, v0, u1, v1).and_then(&mut f)?;
            out = Some(match out {
                Some(o) => join(o, b),
                None => b,
            });
        }
    }
    out
}

/// `uv` taken by whole periods into `d`'s base period in each periodic direction; `None` when no
/// direction needs it: the caller works on `uv` itself.
fn off_period(d: UvDomain, uv: Extent2d) -> Option<HomeParts> {
    let (us, vs) = (
        d.u.wrapped(uv.min().x, uv.max().x),
        d.v.wrapped(uv.min().y, uv.max().y),
    );
    (us.is_some() || vs.is_some()).then(|| {
        Some([
            us.unwrap_or_else(|| vec![(uv.min().x, uv.max().x)]),
            vs.unwrap_or_else(|| vec![(uv.min().y, uv.max().y)]),
        ])
    })
}

/// `uv` taken onto `n`'s own knots along each direction its period was proved in
/// ([`NurbsSurface::parts_read`]); `None` when no direction needs it: the caller works on `uv`
/// itself.
fn off_knots(n: &NurbsSurface<3>, uv: Extent2d) -> Option<HomeParts> {
    let ranges = [
        (ParamAxis::U, uv.min().x, uv.max().x),
        (ParamAxis::V, uv.min().y, uv.max().y),
    ];
    if (ranges.iter()).all(|&(axis, lo, hi)| n.read_in_place(axis, lo, hi)) {
        return None;
    }
    let [us, vs] = ranges.map(|(axis, lo, hi)| parts_read(n, axis, lo, hi));
    Some(us.zip(vs).map(|(us, vs)| [us, vs]))
}

/// The parts of `n`'s own knots `[lo, hi]` along `axis` is read at ([`NurbsSurface::parts_read`]),
/// the range itself where it is read in place.
fn parts_read(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<(f64, f64)>> {
    if n.read_in_place(axis, lo, hi) {
        return Some(vec![(lo, hi)]);
    }
    let parts = n.parts_read(axis, Ivl::new(lo, hi))?;
    Some(parts.into_iter().map(|t| (t.lo, t.hi)).collect())
}

/// How many patches of `n`, each copy of a period counted, `uv` meets: [`Surface::jet_parts`].
fn net_parts(n: &NurbsSurface<3>, uv: Extent2d, most: usize) -> Option<usize> {
    let count = |axis: ParamAxis, lo: f64, hi: f64| {
        let knots = n.knot_vector(axis).knots();
        let mut count = 0_usize;
        for (lo, hi) in parts_read(n, axis, lo, hi)? {
            count += 1;
            let mut next = knots.partition_point(|&x| x <= lo);
            while let Some(&k) = knots.get(next).filter(|&&k| k < hi) {
                count += 1;
                if count > most {
                    return None;
                }
                next = knots.partition_point(|&x| x <= k);
            }
        }
        Some(count)
    };
    let (lo, hi) = (uv.min(), uv.max());
    let us = count(ParamAxis::U, lo.x, hi.x)?;
    let vs = count(ParamAxis::V, lo.y, hi.y)?;
    Some(us.saturating_mul(vs)).filter(|&parts| parts <= most)
}

/// The range of `d . S` over `uv` on a procedural surface's net, as [`nurbs`] boxes it: past
/// [`MAX_PATCHES`] patches the control hull's range alone (its points dotted with `d`, a
/// min and max of exact products rounded outward), else [`nurbs_along`]'s range met with it.
/// Only the range is read, so a wide cell (a whole coil wall, hundreds of patches) does not
/// enclose every patch's partials (PF1689: a millisecond per cell).
fn net_range_along(n: &NurbsSurface<3>, d: [Ivl; 3], uv: Extent2d, cuts: u32) -> Option<Ivl> {
    let hull = control_hull(n, uv).map(|h| {
        let (lo, hi) = (h.min(), h.max());
        d[0] * Ivl::new(lo.x, hi.x) + d[1] * Ivl::new(lo.y, hi.y) + d[2] * Ivl::new(lo.z, hi.z)
    });
    let patches = || -> Option<usize> {
        let us = knot_parts(n.knot_vector(ParamAxis::U), uv.min().x, uv.max().x)?;
        let vs = knot_parts(n.knot_vector(ParamAxis::V), uv.min().y, uv.max().y)?;
        Some(us.len().saturating_mul(vs.len()))
    };
    if let Some(h) = hull
        && h.is_finite()
        && patches().is_some_and(|k| k > MAX_PATCHES)
    {
        return Some(h);
    }
    let r = nurbs_along(n, d, uv, cuts)?.range;
    Some(match hull {
        Some(h) if h.is_finite() => r.narrowed(h),
        _ => r,
    })
}

/// A NURBS surface's box: the meet of two enclosures, the union of the box's knot-span
/// patches each enclosed on its piece, and the control hull. Either stands alone where the
/// other has none: a box past the domain has no control hull, and a patch whose weights the
/// form cannot prove positive has no form. The hull alone past [`MAX_PATCHES`].
fn nurbs(n: &NurbsSurface<3>, uv: Extent2d, cuts: u32) -> Option<Extent3d> {
    if let Some(at) = off_knots(n, uv) {
        return over_parts(at, |e| nurbs(n, e, cuts), Extent3d::union);
    }
    let ku = n.knot_vector(ParamAxis::U);
    let kv = n.knot_vector(ParamAxis::V);
    let us = knot_parts(ku, uv.min().x, uv.max().x)?;
    let vs = knot_parts(kv, uv.min().y, uv.max().y)?;
    let hull = control_hull(n, uv);
    if us.len().saturating_mul(vs.len()) > MAX_PATCHES
        && let Some(h) = hull
    {
        return Some(h);
    }
    let forms = || -> Option<Extent3d> {
        let mut out: Option<Extent3d> = None;
        for &(u0, u1, su) in &us {
            for &(v0, v1, sv) in &vs {
                let b = patch(n, [su, sv], [Ivl::new(u0, u1), Ivl::new(v0, v1)], cuts)?;
                out = Some(out.map_or(b, |o| o.union(b)));
            }
        }
        out
    };
    match (forms(), hull) {
        // Both hold the surface, so they meet; were rounding to part them, the enclosure stands.
        (Some(f), Some(h)) => Some(f.intersect(h).unwrap_or(f)),
        // The form cannot prove a weight function positive over a patch whose weights differ
        // by a hundred (a near-cusp loft end, PF6345: weights 0.71 to 87 enclose to
        // [-18, 130]); the control points bound the surface there as everywhere.
        // perf: such a patch spends its bisections before its form is given up.
        (f, h) => f.or(h),
    }
}

/// Whether `[lo, hi]` is surely strictly inside one copy of the periodic direction `d`, so holds no
/// cut and touches none. `ends` are a net's stored first and last knot: the last may stand a rounding
/// off the base and the period, and the nearer of the two is the cut then.
///
/// The turns only propose the copy, for near a cut their count can be one off. The range is moved back
/// by them, rounded outward, and has to stand clear of both ends by the rounding a place is itself
/// taken home with ([`NurbsSurface::home`]). In doubt the answer is `false`.
fn clear_of_cuts(d: ParamDomain, ends: Option<(f64, f64)>, lo: f64, hi: f64) -> bool {
    let ParamDomain::Periodic { period, base, .. } = d else {
        return true;
    };
    let last = base + period;
    let (a, b) = ends.unwrap_or((base, last));
    let Some(turns) = d.turns(0.5 * (lo + hi)) else {
        return false;
    };
    let at = d.turned_back(Ivl::new(lo, hi), turns);
    let off = 4.0 * f64::EPSILON * (a.abs() + b.abs() + lo.abs() + hi.abs());
    a.max(base) + off < at.lo && at.hi < b.min(last) - off
}

/// What [`Surface::past_steps`] gives a search that drops a cell by a slope.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PastSteps {
    /// The box to read the partials over.
    pub uv: Extent2d,
    /// Whether the box touches, along u and along v, a cut the surface may step at.
    pub open: [bool; 2],
}

impl PastSteps {
    /// The slope `d` along `axis` as far as it says where the surface is higher: everything where
    /// the box touches a cut the surface may step at.
    #[must_use]
    pub const fn told(&self, axis: ParamAxis, d: Ivl) -> Ivl {
        let [u, v] = self.open;
        let open = match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        };
        if open { Ivl::whole() } else { d }
    }
}

/// `[lo, hi]` cut at the distinct knots strictly inside it, each part with the span whose
/// piece holds it (past an end, the end span: the surface continues it). `None` when the
/// range is not finite.
fn knot_parts(k: &KnotVector, lo: f64, hi: f64) -> Option<Vec<(f64, f64, usize)>> {
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    let knots = k.knots();
    let (a, b) = (
        knots.partition_point(|&x| x <= lo),
        knots.partition_point(|&x| x < hi),
    );
    // `a > b` for a range of zero width on a knot: none lie strictly inside.
    let inner = knots.get(a..b.max(a)).unwrap_or_default();
    let mut cuts = vec![lo];
    for &x in inner {
        if cuts.last() != Some(&x) {
            cuts.push(x);
        }
    }
    cuts.push(hi);
    cuts.iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| Some((a, b, k.span(a, Approach::Above).ok()?)))
        .collect()
}

/// The test watching one thread's readings: the thread, and how often [`halves`] cut a patch.
#[cfg(test)]
static WATCH: std::sync::Mutex<Option<(std::thread::ThreadId, usize)>> =
    std::sync::Mutex::new(None);

/// Runs `f` on the watch's count, if this thread is watched.
#[cfg(test)]
fn watched(f: impl FnOnce(&mut usize)) {
    let mut w = WATCH
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some((_, cuts)) = w.as_mut().filter(|w| w.0 == std::thread::current().id()) {
        f(cuts);
    }
}

/// `uv` cut in two across the side that is wider relative to its knot span, so a net whose
/// spans differ in length (a spine parametrised over `-5..5` against a section over `0..1`)
/// is split where its form is coarse, not where its parameter happens to run longer. Equal
/// spans cut exactly as by raw width.
fn halves(n: &NurbsSurface<3>, span: [usize; 2], uv: [Ivl; 2]) -> [[Ivl; 2]; 2] {
    #[cfg(test)]
    watched(|cuts| *cuts += 1);
    let width = |axis, s: usize| {
        let k = n.knot_vector(axis).knots();
        match (k.get(s), k.get(s + 1)) {
            (Some(a), Some(b)) if b > a => b - a,
            _ => 1.0,
        }
    };
    let [u, v] = uv;
    let ru = (u.hi - u.lo) / width(ParamAxis::U, span[0]);
    let rv = (v.hi - v.lo) / width(ParamAxis::V, span[1]);
    if ru >= rv {
        let m = u.mid();
        [[Ivl::new(u.lo, m), v], [Ivl::new(m, u.hi), v]]
    } else {
        let m = v.mid();
        [[u, Ivl::new(v.lo, m)], [u, Ivl::new(m, v.hi)]]
    }
}

/// The box of the piece on `span` over `uv`, bisected (the wider side first) where the
/// form cannot prove its weights positive, `depth` times at most.
fn patch(n: &NurbsSurface<3>, span: [usize; 2], uv: [Ivl; 2], depth: u32) -> Option<Extent3d> {
    match n.partials_over_piece::<0>(span, uv, About::Middle) {
        Ok(j) => {
            let p = j.point();
            Extent3d::from_bounds(p[0].lo, p[1].lo, p[2].lo, p[0].hi, p[1].hi, p[2].hi)
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let halves = halves(n, span, uv);
            let a = patch(n, span, halves[0], depth - 1)?;
            let b = patch(n, span, halves[1], depth - 1)?;
            Some(a.union(b))
        }
        Err(_) => None,
    }
}

/// The box of the control points acting on `uv` (spans `span(lo) - p ..= span(hi)` each
/// way), which holds the surface there when every weight among them is positive (the
/// convex-hull property); `None` when `uv` leaves the domain (the continuation past it is
/// not in the hull), a weight is not positive or a point is not bounded. A polynomial net's
/// points are its stored values: an exact min and max. A rational net's surface is made of
/// its stored homogeneous points and weights, whose quotients [`NurbsSurface::points`] holds
/// rounded, so each is enclosed: a box of the rounded ones can miss the surface's own corner
/// by a rounding.
fn control_hull(n: &NurbsSurface<3>, uv: Extent2d) -> Option<Extent3d> {
    let d = n.domain();
    let inside = d.min().x <= uv.min().x
        && uv.max().x <= d.max().x
        && d.min().y <= uv.min().y
        && uv.max().y <= d.max().y;
    if !inside {
        return None;
    }
    let range = |axis: ParamAxis, lo: f64, hi: f64| -> Option<(usize, usize)> {
        let k = n.knot_vector(axis);
        let (a, p) = (k.span(lo, Approach::Above).ok()?, k.degree());
        let b = k.span(hi, Approach::Below).ok()?;
        let first = a.checked_sub(p)?;
        if lo == hi {
            // at a knot as often as the degree one row alone carries the surface
            let at = |i: usize| k.knots().get(i) == Some(&lo);
            if at(first + 1) {
                return Some((first, first));
            }
            if a <= b && at(b + p) {
                return Some((b, b));
            }
        }
        Some((first, b.max(a)))
    };
    let (i0, i1) = range(ParamAxis::U, uv.min().x, uv.max().x)?;
    let (j0, j1) = range(ParamAxis::V, uv.min().y, uv.max().y)?;
    let none = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    let hold = |[lo, hi]: &mut [[f64; 3]; 2], p: [f64; 3]| {
        for ((lo, hi), x) in lo.iter_mut().zip(hi).zip(p) {
            (*lo, *hi) = (lo.min(x), hi.max(x));
        }
    };
    // The coordinates known exactly, and those that are a rounded quotient. A quotient is
    // within half an ulp of the exact one (among subnormals too, an ulp there the least one),
    // and an ulp's step keeps their order, so the least and greatest of them moved an ulp
    // outward hold every exact one.
    // perf: rounded once, at the end: an interval quotient per coordinate (`Ivl::div_ulp`)
    // gives the same bounds at 2.4 times a 16-patch torus net's whole box.
    let (mut exact, mut rounded) = (none, none);
    match n.weights().zip(n.weighted_points()) {
        Some((weights, weighted)) => {
            for i in i0..=i1 {
                for j in j0..=j1 {
                    let (w, a) = (*weights.get(i, j)?, *weighted.get(i, j)?);
                    if w.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                        return None;
                    }
                    if w == 1.0 {
                        hold(&mut exact, a);
                    } else {
                        hold(&mut rounded, a.map(|a| a / w));
                    }
                }
            }
        }
        None => {
            for i in i0..=i1 {
                for j in j0..=j1 {
                    hold(&mut exact, *n.points().get(i, j)?);
                }
            }
        }
    }
    let ([mut lo, mut hi], [rlo, rhi]) = (exact, rounded);
    for (lo, r) in lo.iter_mut().zip(rlo) {
        *lo = lo.min(r.next_down());
    }
    for (hi, r) in hi.iter_mut().zip(rhi) {
        *hi = hi.max(r.next_up());
    }
    // A quotient past the range of `f64` bounds nothing.
    if !lo.iter().chain(&hi).all(|x| x.is_finite()) {
        return None;
    }
    Extent3d::from_bounds(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cone, Cylinder, Plane, Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use std::sync::Arc;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// [`ring_from`] on the knots 0 to 4, 1 mm wide.
    fn ring(gap: f64) -> Surface {
        ring_from(0.0, 1.0, gap)
    }

    /// A net 1 mm high on the knots `a` to `a + 4`, whose section, `wide` along x, repeats, but
    /// for a last point `gap` off the first along y.
    fn ring_from(a: f64, wide: f64, gap: f64) -> Surface {
        let u = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0].map(|k| a + k);
        let u = KnotVector::new(1, u.to_vec()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, gap]];
        let points = at
            .map(|[x, y]| [0.0, 1.0].map(|z| [wide * x, y, 1e6 + z]))
            .concat();
        let points = scx_nurbs_surface::Net::new(5, 2, points).unwrap();
        let net = NurbsSurface::new(u, v, points, None).unwrap();
        Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
    }

    /// No surface is read from fewer pieces than one, so none keeps to a limit of 0.
    #[test]
    fn the_pieces_of_a_normal_keep_to_their_limit() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let uv = Extent2d::from_bounds(0.25, 0.25, 0.75, 0.5).unwrap();
        for s in [plane, ring(0.0)] {
            assert_eq!(
                [0, 1].map(|most| s.normal_pieces(uv, most)),
                [None, Some(1)]
            );
        }
    }

    /// Row PF9787: the parts are counted over the knots and over each copy the box reaches, a
    /// repeated knot once.
    #[test]
    fn the_parts_of_a_jet_are_counted_before_they_are_made() {
        let s = ring(0.0);
        let over = |lo: f64, hi: f64| Extent2d::from_bounds(lo, 0.25, hi, 0.5).unwrap();
        for (lo, hi, parts) in [
            (0.25, 0.75, 1),
            (1.0, 2.0, 1),
            (0.5, 1.5, 2),
            (0.0, 4.0, 4),
            // across the cut, and on another copy
            (3.5, 4.5, 2),
            (2.5, 5.5, 4),
            (8.5, 10.5, 3),
        ] {
            assert!(s.jet_parts_within(over(lo, hi), parts), "{lo} {hi}");
            assert!(!s.jet_parts_within(over(lo, hi), parts - 1), "{lo} {hi}");
            assert_eq!(s.jet_parts(over(lo, hi), 64), Some(parts), "{lo} {hi}");
            let made = s.jets_over(over(lo, hi)).unwrap().len();
            assert_eq!(made, parts, "{lo} {hi}");
        }
    }

    /// PF10912: a cell's far side is moved past a knot of full multiplicity inside the region and
    /// past no other line; in a direction with a period every side inside it is (PF11373).
    #[test]
    fn a_cell_is_read_past_a_line_its_slope_may_step_on() {
        let net = |u: Vec<f64>, degree: usize| {
            let u = KnotVector::new(degree, u).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let n = u.point_count();
            let points = (0..n)
                .flat_map(|i| [0.0, 1.0].map(|y| [i as f64, y, 0.0]))
                .collect();
            let points = scx_nurbs_surface::Net::new(n, 2, points).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, points, None).unwrap()))
        };
        let region = Extent2d::from_bounds(0.0, 0.0, 4.0, 1.0).unwrap();
        let far = |s: &Surface, hi: f64| {
            let cell = Extent2d::from_bounds(0.5, 0.0, hi, 1.0).unwrap();
            let read = s.past_steps(cell, region);
            assert_eq!((read.uv.min(), read.uv.max().y), (cell.min(), 1.0));
            assert_eq!(read.open, [false; 2]);
            read.uv.max().x
        };
        // degree 2: the knot 1 twice, 2 once
        let s = net(vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 4.0, 4.0, 4.0], 2);
        assert_eq!(far(&s, 1.0), 1.0_f64.next_up());
        for at in [0.75, 2.0, 3.0, 4.0] {
            assert_eq!(far(&s, at), at);
        }
        let open = net(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0], 1);
        assert_eq!(far(&open, 2.0), 2.0_f64.next_up());
        // a closed net: every side inside the region, on every copy
        let (shut, stepped) = (ring(0.0), ring(2e-5));
        for at in [1.0, 2.0, 2.5] {
            assert_eq!(far(&shut, at), at.next_up());
        }
        let round = Extent2d::from_bounds(-9.0, 0.0, 9.0, 1.0).unwrap();
        let over = |s: &Surface, lo: f64, hi: f64| {
            s.past_steps(Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap(), round)
        };
        assert_eq!(over(&shut, 3.5, 4.0).uv.max().x, 4.0_f64.next_up());
        // a step at the cut is told on every copy, and nowhere else
        for (lo, hi, open) in [
            (3.5, 4.5, true),
            (3.5, 4.0, true),
            (4.0, 4.5, true),
            (-0.5, 0.5, true),
            (7.5, 8.5, true),
            (0.5, 3.5, false),
            (4.5, 7.5, false),
        ] {
            let (a, b) = (over(&stepped, lo, hi), over(&shut, lo, hi));
            assert_eq!(a.open, [open, false], "{lo} {hi}");
            assert_eq!(b.open, [false; 2], "{lo} {hi}");
            let d = Ivl::new(1.0, 2.0);
            assert_eq!(a.told(ParamAxis::U, d).is_finite(), !open);
            assert_eq!(a.told(ParamAxis::V, d), d);
        }
    }

    /// PF11373: a cut is told where a count of the turns is one off beside it (a net from -4 to 0, and one
    /// over `2^44`), and where the period rounded, at the last knot and at the period's end, on every
    /// copy. Well inside a copy none is.
    #[test]
    fn a_cut_that_the_turns_miss_is_told() {
        let stepped = |knots: [f64; 7]| {
            let u = KnotVector::new(1, knots.to_vec()).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 2e-5]];
            let points = at
                .map(|[x, y]| [0.0, 1.0].map(|z| [x, y, 1e6 + z]))
                .concat();
            let points = scx_nurbs_surface::Net::new(5, 2, points).unwrap();
            let net = NurbsSurface::new(u, v, points, None).unwrap();
            Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()))
        };
        let open = |s: &Surface, lo: f64, hi: f64, end: f64| {
            let of = |hi| Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
            s.past_steps(of(hi), of(end)).open[0]
        };
        let moved = stepped([-4.0, -4.0, -3.0, -2.0, -1.0, 0.0, 0.0]);
        let hair = f64::EPSILON;
        for end in [0.0, hair, 0.5] {
            assert!(open(&moved, -0.5, end, end), "{end:e}");
        }
        assert!(open(&moved, -4.0, -3.5, 0.0) && open(&moved, (-4.0_f64).next_down(), -3.5, 0.0));
        assert!(!open(&moved, -3.5, -0.5, 0.0) && !open(&moved, 0.5, 3.5, 4.0));
        let far = 1.0 / hair / 256.0;
        assert_eq!(far, 17_592_186_044_416.0);
        let wide = stepped([-far, -far, 1.0 - far, -2.0, -1.0, 0.0, 0.0]);
        for end in [0.0, 1.0 / 409.6, 0.5] {
            assert!(open(&wide, -0.5, end, end), "{end:e}");
        }
        assert!(!open(&wide, -1.5, -0.5, 0.0));
        // periods that round: the last knot is not the first and the period
        let mut parted = 0;
        for k in 1..40_u8 {
            let a = -0.1 * f64::from(k);
            let b = 3.3 - a;
            let s = stepped([a, a, a + 1.0, a + 2.0, a + 3.0, b, b]);
            let last = a + (b - a);
            parted += u8::from(last != b);
            for turn in [-2.0, -1.0, 0.0, 1.0, 2.0] {
                let by = turn * (b - a);
                for cut in [a + by, b + by, last + by] {
                    for cut in [cut.next_down(), cut, cut.next_up()] {
                        assert!(open(&s, cut - 0.5, cut, cut), "{a} {turn}");
                        assert!(open(&s, cut, cut + 0.5, cut + 0.5), "{a} {turn}");
                    }
                }
                assert!(!open(&s, a + by + 0.5, b + by - 0.5, b + by), "{a} {turn}");
            }
        }
        assert!(parted > 0);
    }

    /// Row PF9223, t2 1312E: the displacement counts the step at a closed net's cut, both ways,
    /// on any copy, for a segment that ends on the cut or runs along it, and once a turn; it is
    /// never less than the points are apart. A ring that meets itself has none.
    #[test]
    fn a_displacement_counts_the_step_at_a_cut() {
        let (open, shut) = (ring(2e-5), ring(0.0));
        let at = |u: f64| Point2::new(u, 0.5);
        let far = |s: &Surface, a: Point2, b: Point2| {
            let d = s.displacement(a, b).unwrap();
            assert_eq!(Some(d), s.displacement(b, a));
            // the points' own rounding aside
            let apart = s.point(a).distance(s.point(b));
            assert!(d >= apart - 1e-12, "{a:?} {b:?}: {d}, not {apart}");
            d
        };
        for cut in [0.0, 4.0, -4.0, 8.0] {
            let (before, after) = (at(cut - 1e-8), at(cut + 1e-8));
            assert!((2e-5..3e-5).contains(&far(&open, before, after)));
            assert!(far(&shut, before, after) < 3e-8);
            for beside in [before, after] {
                assert!((2e-5..3e-5).contains(&far(&open, beside, at(cut))));
                assert!(far(&shut, beside, at(cut)) < 3e-8);
            }
            let up = Point2::new(cut, 0.5 + 1e-8);
            assert!((4e-5..5e-5).contains(&far(&open, at(cut), up)));
            assert!(far(&open, at(cut), at(cut)) < 1e-100);
        }
        // off the cut nothing is added, and a whole turn is gone round, not left out
        assert!(far(&open, at(1.5 - 1e-8), at(1.5 + 1e-8)) < 3e-8);
        assert!(far(&shut, at(0.5), at(4.5)) > 3.9);
        assert!(far(&open, at(3.5), at(8.5)) > far(&shut, at(3.5), at(8.5)) + 3.9e-5);
        // past the net's end across, the gap has no bound
        let past = |u: f64| Point2::new(u, 1.0 + 1e-8);
        assert_eq!(open.displacement(past(4.0 - 1e-8), past(4.0 + 1e-8)), None);
        assert!(
            shut.displacement(past(4.0 - 1e-8), past(4.0 + 1e-8))
                .is_some()
        );
    }

    /// Row PF9223, t2 1313M: far from 0 a parameter on the next copy rounds as it is taken into
    /// the net's own: onto the cut, with both of the two short of it as given, or, on one
    /// straight piece, twice as far from its neighbour.
    #[test]
    fn a_displacement_holds_for_the_parameters_the_net_reads() {
        let apart = |s: &Surface, hi: f64| {
            let (a, b) = (Point2::new(hi.next_down(), 0.5), Point2::new(hi, 0.5));
            let far = s.point(a).distance(s.point(b));
            for d in [s.displacement(a, b), s.displacement(b, a)] {
                assert!(d.unwrap() >= far - 1e-12, "{hi}: {d:?}, not {far}");
            }
            far
        };
        for e in [20, 26, 30] {
            let a = -f64::from(1_u32 << e) - 6.0;
            let onto = apart(&ring_from(a, 1.0, 2e-5), (a + 8.0).next_down());
            assert!(onto > 1.9e-5, "2^{e}: {onto}");
        }
        let a = -f64::from(1_u32 << 30) - 6.0;
        let hi = (a + 8.5).next_down();
        let twice = apart(&ring_from(a, 60.0, 0.0), hi);
        assert!(twice > 1.9 * 60.0 * (hi - hi.next_down()), "{twice}");
    }

    /// Every sampled point (with a relative slack for the f64 evaluation's own rounding)
    /// lies in the box.
    fn holds(s: &Surface, uv: Extent2d) -> Extent3d {
        holds_by(s, uv, Surface::box_over)
    }

    /// [`holds`] for the box `by` makes.
    fn holds_by(
        s: &Surface,
        uv: Extent2d,
        by: impl Fn(&Surface, Extent2d) -> Option<Extent3d>,
    ) -> Extent3d {
        let b = by(s, uv).unwrap_or_else(|| panic!("no box for {uv:?}"));
        let n = 40;
        for i in 0..=n {
            for j in 0..=n {
                let t = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                let p = s.point(Point2::new(
                    t(uv.min().x, uv.max().x, i),
                    t(uv.min().y, uv.max().y, j),
                ));
                let slack = 1e-12 * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
                let grown = b.expanded(slack).unwrap_or(b);
                assert!(
                    grown.contains_point(p, 0.0),
                    "{p:?} outside {b:?} over {uv:?}"
                );
            }
        }
        b
    }

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.3, -0.2, 0.9),
            Vec3::new(1.0, 0.1, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"))
    }

    fn uv(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
        Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("box"))
    }

    #[test]
    fn reusing_arc_intervals_keeps_each_box_bit_for_bit() {
        let bits =
            |b: Extent3d| [b.min(), b.max()].map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]);
        for sense in [Sense::Forward, Sense::Reversed] {
            let ball = Sphere::new(frame(), mm(2.), sense).unwrap_or_else(|e| panic!("{e}"));
            let ring = Torus::new(frame(), mm(3.), mm(1.), sense).unwrap_or_else(|e| panic!("{e}"));
            for (s, u, v) in [
                (Surface::Sphere(ball), sphere::U, sphere::V),
                (Surface::Torus(ring), torus::TURN, torus::TURN),
            ] {
                for b in [
                    uv(0., 0., 1., 1.),
                    uv(0.25, 0.5, 0.25, 0.5),
                    uv(-0.3, 0.5, 1.1, 0.5),
                    uv(-0.01, 0.49999999999999994, 0.26, 0.5000000000000001),
                    uv(-2.3, -0.02, 1.9, 1.05),
                    uv(0., 0., 1200., 0.5),
                ] {
                    for n in [1, PER_ARC] {
                        let expected = analytic(
                            (b.min().x, b.max().x),
                            (b.min().y, b.max().y),
                            (Some(u), n),
                            (Some(v), n),
                            |x, y, near| match &s {
                                Surface::Sphere(t) => t.eval(x, y, near),
                                Surface::Torus(t) => t.eval(x, y, near),
                                _ => unreachable!(),
                            },
                        );
                        assert_eq!(s.box_in_parts(b, n, 1).map(bits), expected.map(bits));
                    }
                }
            }
        }
    }

    #[test]
    fn analytic_boxes_hold_the_surface() {
        let f = frame();
        let kinds: Vec<(Surface, Extent2d)> = vec![
            (Plane::new(f).into(), uv(-2.0, -1.0, 3.0, 0.5)),
            (
                Cylinder::new(f, mm(1.5), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.3, -1.0, 7.9, 2.0),
            ),
            (
                Cone::new(f, mm(1.0), 0.4, Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.1, 0.0, 0.8, 2.0),
            ),
            (
                Sphere::new(f, mm(2.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.1, 0.05, 0.6, 0.95),
            ),
            (
                Torus::new(f, mm(3.0), mm(1.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.2, 0.3, 0.45, 1.2),
            ),
        ];
        for (s, b) in &kinds {
            holds(s, *b);
            // A point box holds as well.
            holds(s, uv(b.min().x, b.min().y, b.min().x, b.min().y));
        }
    }

    /// PF4907: the box with each arc whole holds the surface too, on every analytic kind,
    /// over boxes across several breaks and over one straddling a break by a rounding (a
    /// use's enclosure, as the body check's pole test asks).
    #[test]
    fn whole_arc_boxes_hold_the_surface() {
        let f = frame();
        let hair = 4.0 * f64::EPSILON;
        let kinds: Vec<(Surface, Vec<Extent2d>)> = vec![
            (Plane::new(f).into(), vec![uv(-2.0, -1.0, 3.0, 0.5)]),
            (
                Cylinder::new(f, mm(1.5), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                vec![uv(0.3, -1.0, 7.9, 2.0)],
            ),
            (
                Cone::new(f, mm(1.0), 0.4, Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                vec![uv(-0.1, 0.0, 0.8, 2.0), uv(-hair, 0.5, 0.25 + hair, 0.5)],
            ),
            (
                Sphere::new(f, mm(2.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                vec![
                    uv(0.1, 0.05, 0.6, 0.95),
                    // a ring and a meridian of a quarter, each straddling its ends' breaks
                    uv(-hair, 0.25 - hair, 0.25 + hair, 0.25 + hair),
                    uv(0.25 - hair, 0.25 - hair, 0.25 + hair, 0.75 + hair),
                ],
            ),
            (
                Torus::new(f, mm(3.0), mm(1.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                vec![uv(-0.2, 0.3, 0.45, 1.2)],
            ),
        ];
        for (s, boxes) in &kinds {
            for b in boxes {
                let whole = holds_by(s, *b, Surface::box_over_whole_arcs);
                // the finer box holds the same surface: the two overlap
                let fine = holds(s, *b);
                assert!(whole.intersect(fine).is_some(), "{whole:?} {fine:?}");
            }
        }
    }

    /// The normal box over `uv` holds the point normal at every sample, and the point normal
    /// (a point box's) is along the kind's own unit normal, same way.
    fn normal_holds(s: &Surface, uv: Extent2d) {
        let wide = s
            .normal_over(uv)
            .unwrap_or_else(|| panic!("no normal box for {uv:?}"));
        let n = 12;
        for i in 0..=n {
            for j in 0..=n {
                let t = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                let q = Point2::new(t(uv.min().x, uv.max().x, i), t(uv.min().y, uv.max().y, j));
                let at = s
                    .normal_over(
                        Extent2d::from_bounds(q.x, q.y, q.x, q.y).unwrap_or_else(|| panic!("box")),
                    )
                    .unwrap_or_else(|| panic!("no point normal at {q:?}"));
                let m = Vec3::new(at.x.mid(), at.y.mid(), at.z.mid());
                let len = m.length();
                let slack = 1e-9 * (1.0 + len);
                for (c, w) in [(m.x, wide.x), (m.y, wide.y), (m.z, wide.z)] {
                    assert!(
                        w.lo - slack <= c && c <= w.hi + slack,
                        "{m:?} outside {wide:?} at {q:?}"
                    );
                }
                let unit = s
                    .normal(q, [Approach::Above, Approach::Above])
                    .unwrap_or_else(|| panic!("no normal at {q:?}"));
                let cross = m.cross(unit.as_vec()).length();
                assert!(
                    cross <= 1e-9 * (1.0 + len),
                    "{m:?} not along {unit:?} at {q:?}"
                );
                assert!(
                    m.dot(unit.as_vec()) > 0.0,
                    "{m:?} against {unit:?} at {q:?}"
                );
            }
        }
    }

    #[test]
    fn normal_boxes_hold_the_normal() {
        let f = frame();
        let t = Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let tn: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let kinds: Vec<(Surface, Extent2d)> = vec![
            (Plane::new(f).into(), uv(-2.0, -1.0, 3.0, 0.5)),
            (
                Cylinder::new(f, mm(1.5), Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.3, -1.0, 7.9, 2.0),
            ),
            (
                Cone::new(f, mm(1.0), 0.4, Sense::Reversed)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(-0.1, 0.0, 0.8, 2.0),
            ),
            (
                Sphere::new(f, mm(2.0), Sense::Forward)
                    .unwrap_or_else(|e| panic!("{e}"))
                    .into(),
                uv(0.1, 0.05, 0.6, 0.95),
            ),
            (t.into(), uv(-0.2, 0.3, 0.45, 1.2)),
            (tn.clone(), uv(0.1, 0.2, 0.3, 0.9)),
            (tn, uv(0.0, 0.0, 1.0, 1.0)),
        ];
        for (s, b) in &kinds {
            normal_holds(s, *b);
        }
    }

    /// A procedural revolution's normal box (from its definition: the closed form of a line
    /// or conic generator, the interval jet of a NURBS one) holds its normal: a skew line (a
    /// hyperboloid of one sheet), a circle off the axis (a torus's part) and a non-planar cubic,
    /// over a part of a turn, a whole turn and a box past the seam.
    #[test]
    fn procedural_revolution_normal_boxes_hold_the_normal() {
        use crate::Revolution;
        use scx_curve::{Circle, Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::NurbsCurve;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let skew = Curve::Line(
            Line::through(Point3::new(1.0, -1.0, -1.0), Point3::new(1.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let cf = Frame::new(
            Point3::new(4.0, 1.0, 2.0),
            Vec3::new(0.2, 1.0, 0.1),
            Vec3::X,
        )
        .unwrap_or_else(|| panic!("frame"));
        let circle = Curve::Circle(
            Circle::new(cf, mm(1.0), Sense::Reversed).unwrap_or_else(|e| panic!("{e}")),
        );
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let pts = vec![
            [2.0, 0.0, 0.0],
            [2.5, 0.4, 0.5],
            [3.2, -0.2, 1.7],
            [2.7, 0.3, 3.0],
        ];
        let cubic = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let o = Point3::new(0.5, -0.2, 0.1);
        let z = Vec3::new(0.1, 0.2, 1.0);
        for (g, range, vs) in [
            (&skew, ext(0.0, 1.0), (0.0, 1.0)),
            (
                &circle,
                ext(-core::f64::consts::FRAC_PI_2, core::f64::consts::PI),
                (-0.25, 0.5),
            ),
            (&cubic, ext(0.0, 1.0), (0.0, 1.0)),
        ] {
            let r = Revolution::new(g, range, o, z).unwrap_or_else(|e| panic!("{e}"));
            let s: Surface = Procedural::new(r).unwrap_or_else(|e| panic!("{e}")).into();
            let (v0, v1) = vs;
            let mid = 0.5 * (v0 + v1);
            for b in [
                uv(0.1, v0, 0.35, mid),
                uv(0.0, mid, 1.0, v1),
                uv(0.8, v0, 1.15, v1),
                uv(0.3, mid, 0.3, mid),
            ] {
                normal_holds(&s, b);
            }
        }
    }

    /// A procedural extrusion's normal box (its closed form for a line or conic generator,
    /// the interval jet of a NURBS one, the direction along `v`) holds its normal: a line, an
    /// circle arc and a non-planar cubic, each along a slanted direction, over
    /// boxes inside, across the whole range and over a point.
    #[test]
    fn procedural_extrusion_normal_boxes_hold_the_normal() {
        use crate::Extrusion;
        use scx_curve::{Circle, Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::NurbsCurve;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let line = Curve::Line(
            Line::through(Point3::new(1.0, -1.0, 0.0), Point3::new(2.0, 1.0, 0.5))
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let circle = Curve::Circle(
            Circle::new(frame(), mm(2.0), Sense::Reversed).unwrap_or_else(|e| panic!("{e}")),
        );
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let pts = vec![
            [2.0, 0.0, 0.0],
            [2.5, 0.4, 0.5],
            [3.2, -0.2, 1.7],
            [2.9, 1.1, 2.2],
            [2.7, 0.3, 3.0],
        ];
        let cubic = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let along = Vec3::new(0.3, 0.9, -0.4);
        for (g, range) in [
            (&line, ext(0.0, 1.0)),
            (
                &circle,
                ext(-core::f64::consts::FRAC_PI_2, core::f64::consts::PI),
            ),
            (&cubic, ext(0.0, 1.0)),
        ] {
            let e =
                Extrusion::new(g, range, along, ext(-1.0, 2.0)).unwrap_or_else(|e| panic!("{e}"));
            let s: Surface = Procedural::new(e).unwrap_or_else(|e| panic!("{e}")).into();
            let (u0, u1) = (range.min(), range.max());
            let mid = 0.5 * (u0 + u1);
            for b in [
                uv(u0, -1.0, mid, 0.5),
                uv(u0, -1.0, u1, 2.0),
                uv(0.3 * u0 + 0.7 * u1, 0.25, u1, 1.0),
                uv(mid, 0.5, mid, 0.5),
            ] {
                normal_holds(&s, b);
            }
        }
    }

    /// A screw sweep's normal box (PF523: the screw's partials over each station span, the
    /// generator's closed form or interval jet) holds its normal and points its way: a line
    /// (a thread flank), a circle arc and a non-planar cubic, swept one and a half turns of
    /// pitch 6, without and with a radial law; over a part of a span, many spans, the turn's
    /// ends and a point.
    #[test]
    fn procedural_screw_sweep_normal_boxes_hold_the_normal() {
        use crate::{RadialLaw, Screw, Sweep};
        use scx_curve::{Circle, Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Resolution;
        use scx_nurbs::NurbsCurve;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let flank = Curve::Line(
            Line::through(Point3::new(47.0, 0.0, -2.5), Point3::new(50.0, 0.0, -0.4))
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let cf = Frame::new(Point3::new(4.0, 0.0, 0.0), Vec3::Y, Vec3::X)
            .unwrap_or_else(|| panic!("frame"));
        let circle = Curve::Circle(
            Circle::new(cf, mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}")),
        );
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let pts = vec![
            [2.0, 0.0, 0.0],
            [2.5, 0.4, 0.5],
            [3.2, -0.2, 1.7],
            [2.7, 0.3, 3.0],
        ];
        let cubic = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let turn = ext(0.0, 3.0 * core::f64::consts::PI);
        let law = RadialLaw::new(Vec3::X, vec![0.0, 2.0, 5.0], vec![0.0, 0.3, -0.2])
            .unwrap_or_else(|e| panic!("{e}"));
        for law in [None, Some(law)] {
            let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 6.0, turn, law, Resolution::DEFAULT)
                .unwrap_or_else(|e| panic!("{e}"));
            let st = screw.stations().to_vec();
            // a conic's range in radians, its `v` in turns
            for (g, range, (v0, v1)) in [
                (&flank, ext(0.0, 1.0), (0.0, 1.0)),
                (
                    &circle,
                    ext(-core::f64::consts::FRAC_PI_2, core::f64::consts::PI),
                    (-0.25, 0.5),
                ),
                (&cubic, ext(0.0, 1.0), (0.0, 1.0)),
            ] {
                let sw = Sweep::new(g, range, screw.clone()).unwrap_or_else(|e| panic!("{e}"));
                let s: Surface = Procedural::new(sw).unwrap_or_else(|e| panic!("{e}")).into();
                let mid = 0.5 * (v0 + v1);
                let (t0, t1) = (turn.min(), turn.max());
                let a = st[1];
                for b in [
                    uv(t0 + 0.1 * a, v0, t0 + 0.6 * a, mid),
                    uv(0.4, mid, 4.0, v1),
                    uv(t0, v0, t0 + 0.2 * a, v1),
                    uv(t1 - 0.2 * a, v0, t1, v1),
                    uv(2.0, mid, 2.0, mid),
                ] {
                    normal_holds(&s, b);
                    // and points the surface's way, not only along it
                    let q = Point2::new(b.min().x, b.min().y);
                    let at = s
                        .normal_over(
                            Extent2d::from_bounds(q.x, q.y, q.x, q.y)
                                .unwrap_or_else(|| panic!("box")),
                        )
                        .unwrap_or_else(|| panic!("no point normal at {q:?}"));
                    let unit = s
                        .normal(q, [Approach::Above, Approach::Above])
                        .unwrap_or_else(|| panic!("no normal at {q:?}"))
                        .as_vec();
                    let m = Vec3::new(at.x.mid(), at.y.mid(), at.z.mid());
                    assert!(m.dot(unit) > 0.0, "{m:?} against {unit:?} at {q:?}");
                }
            }
        }
    }

    /// A path sweep's and a drafted wall's normal boxes (PF2477: the definition's partials,
    /// a path's motion in a dual number over intervals joined over the pieces a box meets, a
    /// wall's line) hold the normal and point its way: a line twisted a third of a turn along
    /// a line then a quarter arc, over each piece, across the joint, whole and at a point;
    /// a two-span cubic drafted up `z`, over parts of its spans, across the knot and at a
    /// point (parts narrow enough for the generator's interval jet to keep its tangent from
    /// zero).
    #[test]
    fn path_sweep_and_drafted_wall_normal_boxes_hold_the_normal() {
        use crate::frames::{Path, Piece};
        use crate::{DraftWall, PathMotion, Sweep};
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Resolution;
        use scx_num::vector3d::UnitVec3;
        use scx_nurbs::NurbsCurve;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let res = Resolution::new(mm(1e-3)).unwrap_or_else(|| panic!("res"));
        let side = Curve::Line(
            Line::through(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, -1.0, 0.0))
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let path = Path::new(
            &[
                Piece::Line {
                    from: Point3::ORIGIN,
                    to: Point3::new(0.0, 0.0, 10.0),
                },
                Piece::Arc {
                    centre: Point3::new(5.0, 0.0, 10.0),
                    axis: UnitVec3::Y,
                    start: Point3::new(0.0, 0.0, 10.0),
                    angle: core::f64::consts::FRAC_PI_2,
                },
            ],
            res,
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let m = PathMotion::new(path, core::f64::consts::TAU / 3.0, 1.0, res)
            .unwrap_or_else(|e| panic!("{e}"));
        let swept = Sweep::new(&side, ext(0.0, 1.0), m).unwrap_or_else(|e| panic!("{e}"));
        let s: Surface = Procedural::new(swept)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        // the line is 10 long, the arc 5 pi / 2
        let end = 10.0 + 2.5 * core::f64::consts::PI;
        for b in [
            uv(1.0, 0.0, 9.0, 0.5),
            uv(10.5, 0.2, end, 1.0),
            uv(9.0, 0.0, 11.0, 1.0),
            uv(0.0, 0.0, end, 1.0),
            uv(12.0, 0.3, 12.0, 0.3),
        ] {
            normal_holds(&s, b);
        }
        let flat = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0])
                    .unwrap_or_else(|e| panic!("{e}")),
                vec![
                    [10.0, 0.0, 0.0],
                    [10.0, 4.0, 0.0],
                    [7.0, 9.0, 0.0],
                    [2.0, 10.0, 0.0],
                    [0.0, 10.0, 0.0],
                ],
                None,
            )
            .unwrap_or_else(|e| panic!("{e}")),
        ));
        let wall = Procedural::new(
            DraftWall::new(
                &flat,
                ext(0.0, 1.0),
                Vec3::Z,
                0.2,
                ext(0.0, 3.0),
                res.approx(),
            )
            .unwrap_or_else(|e| panic!("{e}")),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        // the generators knot at the middle of the walls u
        let e = wall.net().domain();
        let (u0, v0, u1, v1) = (e.min().x, e.min().y, e.max().x, e.max().y);
        let at = |a: f64, b: f64| (u0 + a * (u1 - u0), v0 + b * (v1 - v0));
        let wall: Surface = wall.into();
        for ((a, b), (c, d)) in [
            (at(0.05, 0.0), at(0.06, 0.5)),
            (at(0.98, 0.3), at(1.0, 1.0)),
            (at(0.495, 0.0), at(0.505, 1.0)),
            (at(0.3, 0.6), at(0.3, 0.6)),
        ] {
            normal_holds(&wall, uv(a, b, c, d));
        }
    }

    /// PF7883: a drafted ellipse's normal and partials are held by their boxes, across its
    /// quarter arcs and turned about a leaning direction too, and a small box is no wider than
    /// the normal's own change by more than its share.
    #[test]
    fn a_drafted_conics_normal_boxes_hold_its_normal() {
        use crate::DraftWall;
        use scx_curve::{Curve, Ellipse};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Resolution;
        let res = Resolution::new(mm(1e-3)).unwrap_or_else(|| panic!("res"));
        let ellipse = Ellipse::new(frame(), mm(15.0), mm(10.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap_or_else(|| panic!("range"));
        let heights = Extent1d::new(0.0, 8.0).unwrap_or_else(|| panic!("heights"));
        let up = frame().z().as_vec();
        for (slope, up) in [
            (0.1, up),
            (-0.3, up),
            (0.1, up + frame().x().as_vec() * 0.05),
        ] {
            let wall = DraftWall::new(
                &Curve::Ellipse(ellipse),
                turn,
                up,
                slope,
                heights,
                res.approx(),
            )
            .and_then(Procedural::new)
            .unwrap_or_else(|e| panic!("{e}"));
            let e = wall.net().domain();
            let (u0, u1) = (e.min().x, e.max().x);
            let s: Surface = wall.into();
            let at = |t: f64| u0 + t * (u1 - u0);
            for (a, b, v0, v1) in [
                (0.01, 0.03, 0.0, 8.0),
                (0.24, 0.26, 1.0, 5.0),
                (0.74, 0.7401, 8.0, 8.0),
                (0.4, 0.4, 3.0, 3.0),
            ] {
                let b = uv(at(a), v0, at(b), v1);
                normal_holds(&s, b);
                partials_hold(&s, b);
                along_holds(&s, Vec3::new(0.3, -0.5, 0.8), b);
            }
            let width = |h: f64| {
                let n = s
                    .normal_over(uv(at(0.1), 4.0, at(0.1 + h), 4.0 + h))
                    .unwrap_or_else(|| panic!("no box"));
                (n.x.hi - n.x.lo).max(n.y.hi - n.y.lo).max(n.z.hi - n.z.lo)
            };
            let ratio = width(1e-3) / width(1e-4);
            assert!((9.0..11.0).contains(&ratio), "{ratio}");
        }
    }

    /// The two boxes of [`Surface::partials_over`] hold the surface's partials at every sample.
    fn partials_hold(s: &Surface, b: Extent2d) {
        let (su, sv) = s
            .partials_over(b)
            .unwrap_or_else(|| panic!("no partials over {b:?}"));
        for i in 0..=12_u32 {
            for j in 0..=12_u32 {
                let at = |i: u32| f64::from(i) / 12.0;
                let q = b.evaluate(at(i), at(j));
                let jet = s.jet::<1>(q, [Approach::Above; 2]);
                for (d, b) in [(jet.get(1, 0), su), (jet.get(0, 1), sv)] {
                    let d = d.unwrap_or_else(|| panic!("no partial at {q:?}"));
                    for (c, b) in [(d.x, b.x), (d.y, b.y), (d.z, b.z)] {
                        let slack = 1e-9 * (1.0 + c.abs());
                        assert!(
                            b.lo - slack <= c && c <= b.hi + slack,
                            "{d:?} outside at {q:?}"
                        );
                    }
                }
            }
        }
    }

    /// `along` over each box holds `d . S` and both partials `d . S_u`, `d . S_v` at every
    /// sample (with a relative slack for the f64 evaluation's own rounding), and returns the
    /// range's width and the sampled values' spread.
    fn along_holds(s: &Surface, d: Vec3, b: Extent2d) -> (f64, f64) {
        let a = s
            .along(d, b)
            .unwrap_or_else(|| panic!("no along over {b:?}"));
        let n = 12;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..=n {
            for j in 0..=n {
                let t = |x: f64, y: f64, k: usize| x + (y - x) * (k as f64 / n as f64);
                let q = Point2::new(t(b.min().x, b.max().x, i), t(b.min().y, b.max().y, j));
                let jet = s.jet::<1>(q, [Approach::Above; 2]);
                let read = |i: usize, j: usize| {
                    jet.get(i, j)
                        .unwrap_or_else(|| panic!("no partial {i} {j}"))
                };
                let p = s.point(q);
                (lo, hi) = (lo.min(d.dot(p.to_vec())), hi.max(d.dot(p.to_vec())));
                for (x, r, what) in [
                    (d.dot(p.to_vec()), a.range, "point"),
                    (d.dot(read(1, 0)), a.du, "du"),
                    (d.dot(read(0, 1)), a.dv, "dv"),
                ] {
                    let slack = 1e-9 * (1.0 + x.abs());
                    assert!(
                        r.lo - slack <= x && x <= r.hi + slack,
                        "{what} {x} outside {r:?} at {q:?} over {b:?}"
                    );
                }
            }
        }
        (a.range.hi - a.range.lo, hi - lo)
    }

    /// A procedural wall's slopes come from its definition (PF1689): a screw sweep, a twisted
    /// path sweep, a cubic revolution and a drafted cubic wall. Over a box they hold the
    /// partials, so a search can prove a box monotone, and over a small box the range is
    /// the surface's own spread to first order, where the net's range widened by its
    /// certified bound never falls below twice that bound.
    #[test]
    fn a_walls_slopes_hold_and_its_range_closes_below_the_net_bound() {
        use crate::frames::{Path, Piece};
        use crate::{DraftWall, PathMotion, Revolution, Screw, Sweep};
        use scx_curve::{Circle, Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Resolution;
        use scx_nurbs::NurbsCurve;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let res = Resolution::new(mm(1e-3)).unwrap_or_else(|| panic!("res"));
        // the coil: a 2 mm circle 20 mm out in XZ, about Z at pitch 8 for three turns
        let cf = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Y, Vec3::X)
            .unwrap_or_else(|| panic!("frame"));
        let circle = Curve::Circle(
            Circle::new(cf, mm(2.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}")),
        );
        let tau = core::f64::consts::TAU;
        let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 8.0, ext(0.0, 3.0 * tau), None, res)
            .unwrap_or_else(|e| panic!("{e}"));
        let coil = Sweep::new(&circle, ext(0.0, tau), screw).unwrap_or_else(|e| panic!("{e}"));
        // a square's side swept along a line with a quarter turn of twist
        let side = Curve::Line(
            Line::through(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, -1.0, 0.0))
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let path = Path::new(
            &[Piece::Line {
                from: Point3::ORIGIN,
                to: Point3::new(0.0, 0.0, 10.0),
            }],
            res,
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let m = PathMotion::new(path, 0.5 * core::f64::consts::PI, 1.0, res)
            .unwrap_or_else(|e| panic!("{e}"));
        let twisted = Sweep::new(&side, ext(0.0, 1.0), m).unwrap_or_else(|e| panic!("{e}"));
        // a two-span cubic revolved about Z and drafted up Z
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let pts = vec![
            [10.0, 0.0, 0.0],
            [10.0, 4.0, 1.0],
            [7.0, 9.0, 3.0],
            [2.0, 10.0, 2.0],
            [0.5, 10.0, 4.0],
        ];
        let cubic = Curve::Nurbs(Arc::new(
            NurbsCurve::new(k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let revolved = Procedural::new(
            Revolution::new(&cubic, ext(0.0, 1.0), Point3::ORIGIN, Vec3::Z)
                .unwrap_or_else(|e| panic!("{e}")),
        );
        let flat = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0])
                    .unwrap_or_else(|e| panic!("{e}")),
                vec![
                    [10.0, 0.0, 0.0],
                    [10.0, 4.0, 0.0],
                    [7.0, 9.0, 0.0],
                    [2.0, 10.0, 0.0],
                    [0.0, 10.0, 0.0],
                ],
                None,
            )
            .unwrap_or_else(|e| panic!("{e}")),
        ));
        let drafted = Procedural::new(
            DraftWall::new(
                &flat,
                ext(0.0, 1.0),
                Vec3::Z,
                0.2,
                ext(0.0, 3.0),
                res.approx(),
            )
            .unwrap_or_else(|e| panic!("{e}")),
        );
        let dirs = [Vec3::X, Vec3::Z, Vec3::new(0.3, -0.5, 0.8)];
        let swept = [coil, twisted].map(Procedural::new);
        for p in swept.into_iter().chain([revolved, drafted]) {
            let p = p.unwrap_or_else(|e| panic!("{e}"));
            let bound = p.bound();
            let e = p.net().domain();
            let s: Surface = p.into();
            let (u0, v0, u1, v1) = (e.min().x, e.min().y, e.max().x, e.max().y);
            for d in dirs {
                along_holds(&s, d, e);
                along_holds(&s, d, uv(u0, v0, 0.5 * (u0 + u1), 0.5 * (v0 + v1)));
                let (hu, hv) = (1e-6 * (u1 - u0), 1e-6 * (v1 - v0));
                let (mu, mv) = (0.37 * u0 + 0.63 * u1, 0.41 * v0 + 0.59 * v1);
                let (w, spread) = along_holds(&s, d, uv(mu, mv, mu + hu, mv + hv));
                assert!(
                    w <= 1.01 * spread + 1e-12,
                    "{w} against the spread {spread} (net bound {bound}) along {d:?}"
                );
            }
        }
    }

    /// PF5769: a fitted net holds a screw sweep only to its bound (micrometres), however
    /// small the box; the definition's interval form holds it to its rounding. A box at a
    /// point of a twisted notch wall (a hexagon's side swept 20 up with 60 degrees of twist)
    /// is that point to about 1e-9, where the net's widened box alone is twice the bound.
    #[test]
    fn a_screw_walls_box_at_a_point_is_the_point() {
        use crate::{Screw, Sweep};
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_num::units::Resolution;
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap_or_else(|| panic!("range"));
        let res = Resolution::new(mm(1e-3)).unwrap_or_else(|| panic!("res"));
        let side = Curve::Line(
            Line::through(
                Point3::new(0.0, 9.0, 0.0),
                Point3::new(27f64.sqrt(), 12.0, 0.0),
            )
            .unwrap_or_else(|e| panic!("{e}")),
        );
        let third = core::f64::consts::FRAC_PI_3;
        let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 120.0, ext(0.0, third), None, res)
            .unwrap_or_else(|e| panic!("{e}"));
        let wall = Procedural::new(
            Sweep::new(&side, ext(0.0, 6.0), screw).unwrap_or_else(|e| panic!("{e}")),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let e = wall.net().domain();
        let (_, pad) = wall.net_over(&e).unwrap_or_else(|| panic!("net"));
        assert!(pad > 0.0, "the net is a fit");
        let s: Surface = wall.into();
        for (a, b) in [(0.37, 0.41), (0.5, 0.5), (0.01, 0.93)] {
            let u = e.min().x + a * (e.max().x - e.min().x);
            let v = e.min().y + b * (e.max().y - e.min().y);
            let at = holds(&s, uv(u, v, u, v));
            let p = s.point(Point2::new(u, v));
            assert!(at.contains_point(p, 0.0), "{p:?} outside {at:?}");
            let d = at.size();
            assert!(
                d.x.max(d.y).max(d.z) <= 1e-9,
                "{d:?} at ({u}, {v}), net pad {pad}"
            );
        }
    }

    #[test]
    fn a_full_turn_of_a_cylinder_is_tight() {
        let c: Surface = Cylinder::new(frame(), mm(1.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let period = 2.0 * core::f64::consts::PI;
        let b = holds(&c, uv(0.0, 0.0, period, 1.0));
        // The exact box of a unit circle's turn, one unit high along the axis, is the
        // circle's extent per side plus the height's share; quarters of quarter arcs keep the
        // interval form within 25% of each side of the exact one.
        let f = frame();
        let z = f.z();
        let exact = |zc: f64| 2.0 * (1.0 - zc * zc).max(0.0).sqrt() + zc.abs();
        let size = b.size();
        for (got, zc) in [(size.x, z.x), (size.y, z.y), (size.z, z.z)] {
            assert!(got <= 1.25 * exact(zc), "{got} against {}", exact(zc));
        }
        // Many turns give the box of one (up to the breaks' own rounding).
        let many = holds(&c, uv(-50.0 * period, 0.0, 50.0 * period, 1.0));
        assert!(many.size().x <= 1.0001 * size.x, "{many:?} against {b:?}");
        assert!(c.box_over(uv(0.0, 0.0, 1e4 * period, 1.0)).is_none());
    }

    #[test]
    fn nurbs_boxes_hold_the_surface() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let n: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let whole = holds(&n, uv(0.0, 0.0, 1.0, 1.0));
        holds(&n, uv(0.1, 0.2, 0.3, 0.9));
        holds(&n, uv(0.25, 0.25, 0.25, 0.25));
        // Past the domain the end pieces continue; no control hull bounds them.
        holds(&n, uv(-0.2, 0.9, 0.1, 1.3));
        // The torus's own box is exact (tight cos and sin on the arcs); the NURBS one's is the
        // quarter arcs' control hull, up to 12 percent wider on this torus.
        let a = holds(&Surface::from(t), uv(0.0, 0.0, 1.0, 1.0));
        assert!(
            a.size().x <= whole.size().x && whole.size().x <= 1.12 * a.size().x,
            "{whole:?} against {a:?}"
        );
    }

    /// The knots, control points and weights of a near-cusp loft side: rows along u (the arc:
    /// ends, then its apex), each along v (the leave's cubic).
    fn far_apart_net() -> ([KnotVector; 2], Vec<[f64; 3]>, Vec<f64>) {
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let pts = vec![
            [-10.0, -10.0, 0.0],
            [-13.6776, -13.6776, 0.0739],
            [-3.5840, -3.5840, 19.9512],
            [-3.5355, -3.5355, 20.0],
            [0.0, -0.0754, 0.0],
            [0.0, -0.1208, 0.0667],
            [0.0, -7.0862, 19.9201],
            [0.0, -7.0711, 20.0],
            [10.0, -10.0, 0.0],
            [13.6776, -13.6776, 0.0739],
            [3.5840, -3.5840, 19.9512],
            [3.5355, -3.5355, 20.0],
        ];
        let w = vec![
            1.0, 87.1616, 87.1616, 1.0, 0.7098, 61.8643, 61.6334, 0.71, 1.0, 87.1616, 87.1616, 1.0,
        ];
        let kv = [
            knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        ];
        (kv, pts, w)
    }

    /// A rational Bezier patch whose weights differ by over a hundred (the side of a loft
    /// leaving a near-cusp corner, PF6345: arcs across, weights 0.71 to 87 along) is boxed:
    /// the interval form cannot prove its weight function positive over the patch, but the
    /// control points acting on it bound it (the convex-hull property).
    /// The box is finite, holds dense samples and lies in the control points' box.
    #[test]
    fn a_patch_with_weights_far_apart_is_boxed_by_its_net() {
        use scx_nurbs_surface::Net;
        let ([ku, kv], pts, w) = far_apart_net();
        let n = NurbsSurface::new(
            ku,
            kv,
            Net::new(3, 4, pts.clone()).unwrap_or_else(|e| panic!("{e}")),
            Some(Net::new(3, 4, w).unwrap_or_else(|e| panic!("{e}"))),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let whole = [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)];
        assert!(
            matches!(
                n.partials_over_piece::<0>([2, 3], whole, About::Middle),
                Err(NurbsSurfaceError::Enclosure(
                    EnclosureCause::WeightsNotPositive { .. }
                ))
            ),
            "the form proves this patch: the case no longer needs the net"
        );
        let s: Surface = Arc::new(n).into();
        let net = Extent3d::hull(pts.iter().map(|p| Point3::new(p[0], p[1], p[2])))
            .unwrap_or_else(|| panic!("net box"));
        for e in [
            uv(0.0, 0.0, 1.0, 1.0),
            uv(0.0, 0.0, 0.5, 0.1),
            uv(0.3, 0.2, 0.9, 0.95),
        ] {
            let b = holds(&s, e);
            assert!(
                b.min().x.is_finite() && b.max().z.is_finite(),
                "{b:?} over {e:?}"
            );
            assert!(b.is_contained_by(&net, 1e-12), "{b:?} past {net:?}");
        }
    }

    /// A box taken from a rational net holds the surface's own corner, the quotient of its
    /// stored homogeneous point and weight, exactly: that quotient may round to a control
    /// point inside it. The corner is the net's greatest x, and each constructor is given one
    /// whose rounded quotient falls short. No slack: `a / w <= hi` as `a <= hi w`, both exact.
    #[test]
    fn a_rational_nets_box_holds_its_corner_exactly() {
        use scx_num::eft::two_prod;
        use scx_nurbs_surface::Net;
        fn net<T: Clone>(x: Vec<T>) -> Net<T> {
            Net::new(3, 4, x).unwrap_or_else(|e| panic!("{e}"))
        }
        let ([ku, kv], mut pts, mut w) = far_apart_net();
        (pts[0][0], w[0]) = (15.1, 0.71);
        let mut weighted: Vec<[f64; 3]> =
            pts.iter().zip(&w).map(|(p, w)| p.map(|x| x * w)).collect();
        weighted[0][0] = 10.721000000000002;
        let made = NurbsSurface::new(ku.clone(), kv.clone(), net(pts), Some(net(w.clone())))
            .unwrap_or_else(|e| panic!("{e}"));
        let homogeneous = NurbsSurface::from_homogeneous(ku, kv, net(weighted), net(w))
            .unwrap_or_else(|e| panic!("{e}"));
        for n in [made, homogeneous] {
            let whole = [Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)];
            assert!(patch(&n, [2, 3], whole, BISECT).is_none(), "the net alone");
            let corner = |x: Option<f64>| x.unwrap_or_else(|| panic!("a corner"));
            let a = corner(n.weighted_points().and_then(|p| p.get(0, 0)).map(|p| p[0]));
            let w = corner(n.weights().and_then(|w| w.get(0, 0)).copied());
            let inside = |hi: f64| {
                let (p, e) = two_prod(hi, w);
                a - p <= e
            };
            let rounded = corner(n.points().get(0, 0).map(|p| p[0]));
            assert!(!inside(rounded), "the control point holds the corner");
            for e in [uv(0.0, 0.0, 1.0, 1.0), uv(0.0, 0.0, 0.0, 0.0)] {
                let b = nurbs(&n, e, BISECT).unwrap_or_else(|| panic!("no box over {e:?}"));
                assert!(inside(b.max().x), "{b:?} misses {a} / {w}");
            }
        }
    }

    /// A NURBS torus's pieces are its knot-span patches, each holding its own part of the
    /// surface and inside the whole box; their union is the whole box, and every piece is far
    /// smaller than it. An analytic kind is one piece, its box.
    #[test]
    fn piece_boxes_are_the_knot_span_patches() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let n: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let all = uv(0.0, 0.0, 1.0, 1.0);
        let whole = holds(&n, all);
        let Surface::Nurbs(net) = &n else {
            panic!("a NURBS surface")
        };
        let spans = |axis| {
            let k = net.knot_vector(axis).knots();
            k.windows(2).filter(|w| w[1] > w[0]).count()
        };
        let pieces = n.piece_boxes(all).unwrap_or_else(|| panic!("pieces"));
        assert_eq!(pieces.len(), spans(ParamAxis::U) * spans(ParamAxis::V));
        assert!(pieces.len() > 1, "{}", pieces.len());
        let mut union: Option<Extent3d> = None;
        for b in &pieces {
            assert!(b.is_contained_by(&whole, 1e-12), "{b:?} past {whole:?}");
            assert!(b.size().length() < 0.75 * whole.size().length(), "{b:?}");
            union = Some(union.map_or(*b, |u| u.union(*b)));
        }
        let union = union.unwrap_or_else(|| panic!("no piece"));
        assert!(
            whole.is_contained_by(&union, 1e-12),
            "{union:?} against {whole:?}"
        );
        let s = Surface::from(t);
        assert_eq!(s.piece_boxes(all), s.box_over(all).map(|b| vec![b]));
    }

    /// The partial across lies in the partial of `along` on a rational net, holds the partial
    /// at points of the box, and is that partial bit for bit on any other surface.
    #[test]
    fn a_partial_across_lies_in_the_partial_along() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let net = |s: &Torus| -> Surface {
            Arc::new(
                s.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                    .unwrap_or_else(|e| panic!("{e}")),
            )
            .into()
        };
        let read = |s: &Surface, across, b| {
            s.partial_across(across, b)
                .unwrap_or_else(|| panic!("no partial"))
        };
        for (s, rational) in [(net(&t), true), (Surface::from(t), false)] {
            for b in [uv(0.0, 0.0, 1.0, 1.0), uv(0.1, 0.2, 0.9, 0.3)] {
                for across in [ParamAxis::U, ParamAxis::V] {
                    let got = read(&s, across, b).to_array();
                    let form = s.along_form(b).unwrap_or_else(|| panic!("no form"));
                    for (k, g) in got.into_iter().enumerate() {
                        let d = Vec3::from(core::array::from_fn(|e| f64::from(u8::from(e == k))));
                        let a = form.along(d).unwrap_or_else(|| panic!("no range"));
                        let a = if across == ParamAxis::U { a.du } else { a.dv };
                        if rational {
                            assert!(a.lo <= g.lo && g.hi <= a.hi, "{g:?} past {a:?}");
                        } else {
                            assert_eq!(g, a);
                        }
                    }
                    for i in 0..=8 {
                        for j in 0..=8 {
                            let at = |lo: f64, hi: f64, k: i32| lo + (hi - lo) * f64::from(k) / 8.0;
                            let (x, y) = (at(b.min().x, b.max().x, i), at(b.min().y, b.max().y, j));
                            let p = read(&s, across, uv(x, y, x, y)).to_array();
                            for (p, g) in p.into_iter().zip(got) {
                                assert!(p.lo <= g.hi && g.lo <= p.hi, "{p:?} off {g:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A quarter tube of radius 0.01 along `z`, `spans` knot spans long.
    fn long_round(spans: usize) -> NurbsSurface<3> {
        use scx_nurbs_surface::Net;
        let (r, h) = (0.01, core::f64::consts::FRAC_1_SQRT_2);
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(|k| k as f64));
        knots.push(spans as f64);
        let points = (0..=spans)
            .flat_map(|k| [[r, 0.0], [r, r], [0.0, r]].map(|[x, y]| [x, y, k as f64]))
            .collect();
        let weights = (0..=spans).flat_map(|_| [1.0, h, 1.0]).collect();
        let net = |v| Net::new(spans + 1, 3, v).unwrap_or_else(|e| panic!("{e}"));
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap_or_else(|e| panic!("{e}")),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
                .unwrap_or_else(|e| panic!("{e}")),
            Net::new(spans + 1, 3, points).unwrap_or_else(|e| panic!("{e}")),
            Some(net(weights)),
        )
        .unwrap_or_else(|e| panic!("{e}"))
    }

    /// A read over at most `LESS_PARTS` parts of a net takes the partials less the travel; one
    /// over a part more reads as it always did, to the bit, however dense the net.
    #[test]
    fn the_partials_less_the_travel_are_taken_over_a_few_parts() {
        let s: Surface = Arc::new(long_round(1000)).into();
        let most = LESS_PARTS as f64;
        let wide = |x: Ivl| x.hi - x.lo;
        for (from, spans, taken) in [
            (3.0, 1.0, true),
            (3.0, most, true),
            (3.0, most + 0.5, false),
            (0.0, 1000.0, false),
        ] {
            let b = uv(from, 0.0, from + spans, 0.25);
            let less = s
                .partial_across(ParamAxis::V, b)
                .unwrap_or_else(|| panic!("no partial"));
            let form = s.along_form(b).unwrap_or_else(|| panic!("no form"));
            let own = Vec3::from(
                [Vec3::X, Vec3::Y, Vec3::Z]
                    .map(|d| form.along(d).unwrap_or_else(|| panic!("no range")).dv),
            );
            let normal = s
                .normal_less_travel_over(b)
                .unwrap_or_else(|| panic!("no normal"));
            let whole = s.normal_over(b).unwrap_or_else(|| panic!("no normal"));
            if taken {
                assert!(
                    20.0 * wide(less.z) < wide(own.z),
                    "{spans}: {less:?} {own:?}"
                );
                assert!(
                    wide(normal.x) < wide(whole.x),
                    "{spans}: {normal:?} {whole:?}"
                );
            } else {
                assert_eq!((less, normal), (own, whole), "{spans} spans");
            }
        }
    }

    /// The count of the spans a range lies over is `knot_parts`', a run of equal knots one cut,
    /// and stops one past the most asked for.
    #[test]
    fn the_spans_a_range_lies_over_are_its_knot_parts() {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let k = KnotVector::new(2, knots).unwrap_or_else(|e| panic!("{e}"));
        let at = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 3.5, 4.0];
        for (i, &lo) in at.iter().enumerate() {
            for &hi in at.iter().skip(i) {
                let parts = knot_parts(&k, lo, hi)
                    .unwrap_or_else(|| panic!("no parts"))
                    .len();
                for most in 0..5 {
                    assert_eq!(
                        spans_over(&k, lo, hi, most),
                        parts.min(most + 1),
                        "{lo}..{hi}"
                    );
                }
            }
        }
    }

    /// Every sampled `dir . S` (with the evaluation's own rounding as slack) lies in the
    /// range; a flat NURBS piece seen along its normal is far narrower than its box.
    #[test]
    fn ranges_along_a_direction_hold_the_surface() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let nurbs: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let dirs = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(-2.0, 0.25, 0.1),
        ];
        let kinds = [
            (Surface::from(t), uv(0.2, 0.1, 5.0, 4.0)),
            (nurbs, uv(0.1, 0.2, 0.9, 0.7)),
            (
                Surface::from(
                    Sphere::new(frame(), mm(2.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}")),
                ),
                uv(0.3, -0.4, 2.0, 0.9),
            ),
        ];
        for (s, e) in &kinds {
            for d in dirs {
                let r = s.range_along(d, *e).unwrap_or_else(|| panic!("no range"));
                let n = 30;
                for i in 0..=n {
                    for j in 0..=n {
                        let f = |a: f64, b: f64, k: usize| a + (b - a) * (k as f64 / n as f64);
                        let p = s.point(Point2::new(
                            f(e.min().x, e.max().x, i),
                            f(e.min().y, e.max().y, j),
                        ));
                        let x = d.x * p.x + d.y * p.y + d.z * p.z;
                        assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{x} outside {r:?}");
                    }
                }
            }
        }
    }

    /// A box's form gives the bits of [`Surface::along`] along any direction (row PF1763):
    /// a NURBS surface's over two knot spans and within one (one part, kept by value), and
    /// an analytic kind's.
    #[test]
    fn a_form_along_gives_the_bits_of_along() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let rational: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let pts = (0..5)
            .flat_map(|i| {
                let x = f64::from(i);
                [[x, 0.0, 1.0 + 0.1 * x], [x, x, 1.0 + x * x]]
            })
            .collect();
        let net = Net::new(5, 2, pts).unwrap_or_else(|e| panic!("{e}"));
        let spans: Surface = Arc::new(
            NurbsSurface::new(
                knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
                knots(1, &[0.0, 0.0, 1.0, 1.0]),
                net,
                None,
            )
            .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let dirs = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(-2.0, 0.25, 0.1),
        ];
        let cases = [
            (&rational, uv(0.1, 0.2, 0.9, 0.7), None),
            (&rational, uv(0.11, 0.21, 0.12, 0.22), None),
            (&spans, uv(0.1, 0.2, 0.9, 0.7), Some(false)),
            (&spans, uv(0.1, 0.2, 0.4, 0.7), Some(true)),
        ];
        for (s, e, one) in cases {
            let form = s.along_form(e).unwrap_or_else(|| panic!("no form"));
            // as many patches as parts, the weights being near one another, and none past a limit
            let k = form.parts();
            assert_eq!(s.along_patches(e, k), Some(k), "{e:?}");
            assert_eq!(s.along_patches(e, k - 1), None, "{e:?}");
            assert_eq!(s.along_form_uncut(e).map(|f| f.parts()), Some(k), "{e:?}");
            if let Some(one) = one {
                assert_eq!(form.single().is_some(), one, "{e:?}");
            }
            for d in dirs {
                assert_eq!(form.along(d), s.along(d, e));
                assert_eq!(form.range_along(d), s.range_along(d, e));
                if let Some(part) = form.single() {
                    assert_eq!(Some(part.along(d)), s.along(d, e));
                }
            }
        }
        let e = uv(0.2, 0.1, 5.0, 4.0);
        let analytic = Surface::from(t);
        let form = analytic.along_form(e).unwrap_or_else(|| panic!("no form"));
        assert!(form.single().is_none());
        assert_eq!(analytic.along_patches(e, 1), Some(1));
        for d in dirs {
            assert_eq!(form.along(d), analytic.along(d, e));
        }
    }

    /// Row `PF10878` (review 1360C): a patch whose weights are not proved positive whole is cut in
    /// two again and again by a form and by a reading along a direction, and never by an uncut form,
    /// whose work is then the patches counted before it: a net asked itself, a surface read from the
    /// net fitted to it, and an offset read from its base's.
    #[test]
    fn an_uncut_form_cuts_no_patch_where_its_weights_vary() {
        use crate::Offset;
        use crate::procedural::{Extrusion, WholeBox};
        use scx_curve::Curve;
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::Net;
        let cuts = |read: &dyn Fn() -> bool| {
            let watch = |w| core::mem::replace(&mut *WATCH.lock().unwrap(), w);
            watch(Some((std::thread::current().id(), 0)));
            let read = read();
            (read, watch(None).unwrap().1)
        };
        let quadratic = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // (i, j, 1) at the weights 50, 1, 1 along u: ten cuts a patch, which is eleven parts
        let weighted = |n: usize| {
            let mut k: Vec<f64> = (0..=n).map(|j| j as f64).collect();
            k.insert(0, 0.0);
            k.push(n as f64);
            let at = (0..3).flat_map(|i| (0..=n).map(move |j| (i, j)));
            let points = at
                .clone()
                .map(|(i, j)| [f64::from(i), j as f64, 1.0])
                .collect();
            let weights = at.map(|(i, _)| if i == 0 { 50.0 } else { 1.0 }).collect();
            NurbsSurface::new(
                quadratic(),
                KnotVector::new(1, k).unwrap(),
                Net::new(3, n + 1, points).unwrap(),
                Some(Net::new(3, n + 1, weights).unwrap()),
            )
            .unwrap()
        };
        for n in [93, 94] {
            let s = Surface::from(Arc::new(weighted(n)));
            let whole = uv(0.0, 0.0, 1.0, n as f64);
            assert_eq!(s.along_patches(whole, 1024), Some(n));
            let parts = s.along_form(whole).unwrap().parts();
            assert_eq!(parts, 11 * n);
            assert_eq!(cuts(&|| s.along_form(whole).is_some()), (true, 10 * n));
            assert_eq!(cuts(&|| s.along_form_uncut(whole).is_some()), (false, 0));
        }
        let up = Vec3::new(0.3, -0.5, 0.8);
        let read = |s: &Surface, over: Extent2d| {
            assert!(matches!(
                s.along_form_uncut(over),
                Some(AlongForm::Kind(..))
            ));
            let (_, cut) = cuts(&|| s.along(up, over).is_some());
            assert!(cut > 0, "the reading cuts its patches: {s:?}");
            let form = s.along_form_uncut(over).unwrap();
            assert_eq!(cuts(&|| form.along(up).is_some()).1, 0, "{s:?}");
        };
        // along the net fitted to it: the generator carries the weights, or the net asked itself
        let bent = NurbsCurve::new(
            quadratic(),
            vec![[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [2.0, 0.0, 1.0]],
            Some(vec![50.0, 1.0, 1.0]),
        )
        .unwrap();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let wall = Extrusion::new(&Curve::Nurbs(bent.into()), unit, Vec3::Y, unit).unwrap();
        let wall = Surface::from(Procedural::new(wall).unwrap());
        let one = uv(0.0, 0.0, 1.0, 1.0);
        read(&wall, one);
        assert_eq!(wall.along_patches(one, 1), Some(1));
        // from its base: a sampled fit's net states no bound to widen its own range by
        let base = Surface::from(Arc::new(weighted(4)));
        let over = uv(0.0, 0.0, 1.0, 4.0);
        let moved = Offset::regular_on(
            base,
            mm(1.0),
            over,
            (over, &WholeBox),
            (0.25, scx_num::Proofs::Sample),
            &mut Budget::new(50_000_000),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        let moved = Procedural::new(moved).unwrap();
        assert!(moved.pad_is_estimate());
        let own = patches_over(moved.net(), over, 1024).unwrap();
        let moved = Surface::from(moved);
        read(&moved, over);
        // the base's patches are counted with the fit's
        assert_eq!(moved.along_patches(over, own + 4), Some(own + 4));
        assert_eq!(moved.along_patches(over, own + 3), None);
        let held = moved.along_form_uncut(over).and_then(|f| f.along(Vec3::Z));
        assert!(held.is_some_and(|a| a.range.is_finite()), "{held:?}");
    }

    /// Row `PF10878` (review 1361V): a definition whose reading the patches in a box do not bound
    /// has no count, however narrow the box and wide the limit, nor has an offset on it: a path of
    /// many legs, a chain of maps, a map of a mapped surface. One map alone counts its base, and a
    /// drafted wall its generator's spans in the box.
    #[test]
    fn a_definition_the_patches_do_not_bound_has_no_count() {
        use crate::frames::{Path, Piece};
        use crate::procedural::WholeBox;
        use crate::{MapChain, Offset, PathMotion, Sweep, Twist};
        use scx_curve::{Curve, Line};
        use scx_num::budget::Stop;
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::{KnotVector, NurbsCurve};
        let res = scx_num::units::Resolution::default();
        let (unit, wide) = (Extent1d::new(0.0, 1.0).unwrap(), uv(0.0, 0.0, 1.0, 1.0));
        let made = |d: Definition| Surface::from(Procedural::new(d).unwrap());
        let none = |s: &Surface, over: Extent2d| {
            assert_eq!(s.along_patches(over, usize::MAX), None, "{s:?}");
        };
        let legs: Vec<Piece> = (0..64)
            .map(f64::from)
            .map(|x| Piece::Line {
                from: Point3::new(x, 0.0, 0.0),
                to: Point3::new(x + 1.0, 0.0, 0.0),
            })
            .collect();
        let m = PathMotion::new(Path::new(&legs, res).unwrap(), 0.0, 1.0, res).unwrap();
        let g = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Y).unwrap());
        let long = made(Sweep::new(&g, unit, m).unwrap().into());
        none(&long, uv(10.2, 0.2, 10.3, 0.3));
        let twist = |pitch: f64| VolumeMap::Twist(Twist::new(Frame::WORLD, mm(pitch)).unwrap());
        let carried = |s: &Surface, by: VolumeMap| {
            let (budget, stop) = (&mut Budget::new(50_000_000), &Stop::new());
            made(
                InVolume::new(s.clone(), by, wide, 1e-3, budget, stop)
                    .unwrap()
                    .into(),
            )
        };
        let plane = Surface::from(Plane::new(Frame::WORLD));
        let once = carried(&plane, twist(1e6));
        let own = once.along_patches(wide, 1024).unwrap();
        assert_eq!(once.along_patches(wide, own), Some(own));
        assert_eq!(once.along_patches(wide, own - 1), None);
        let there_and_back: Vec<_> = (0..64).flat_map(|_| [twist(1e6), twist(-1e6)]).collect();
        let chained = carried(&plane, VolumeMap::Chain(MapChain::new(there_and_back)));
        let narrow = uv(0.2, 0.2, 0.3, 0.3);
        none(&chained, narrow);
        none(&carried(&once, twist(1e6)), narrow);
        let moved = Offset::regular_on(
            chained,
            mm(1.0),
            wide,
            (wide, &WholeBox),
            (1e-3, scx_num::Proofs::Sample),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        );
        none(&made(moved.unwrap().into()), narrow);
        // four spans of a nearly straight curve, leaning as it rises
        let knots = vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0];
        let points = (0..6).map(f64::from).map(|x| [x, 0.01 * x * x, 0.0]);
        let g = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points.collect(), None);
        let g = Curve::Nurbs(g.unwrap().into());
        let leaning = DraftWall::new(&g, unit, Vec3::Z, 0.1, unit, mm(1e-3)).unwrap();
        let leaning = Procedural::new(leaning).unwrap();
        for (over, spans) in [(wide, 4), (uv(0.3, 0.0, 0.6, 1.0), 2), (narrow, 2)] {
            let fitted = patches_over(leaning.net(), over, 1024).unwrap();
            let s = Surface::from(leaning.clone());
            assert_eq!(
                s.along_patches(over, 1024),
                Some(fitted + spans),
                "{over:?}"
            );
        }
    }

    /// The kept whole spans give the bits of [`Surface::along`] over every box, asked first
    /// and asked again from what is kept (row PF3162): a dense net's halved cells, boxes cut
    /// across its knots and along them, a rational net within one span, an analytic kind.
    #[test]
    fn kept_spans_give_the_bits_of_along() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let (nu, nv) = (7u32, 6u32);
        let pts = (0..nu)
            .flat_map(|i| {
                (0..nv).map(move |j| {
                    let (x, y) = (f64::from(i), f64::from(j));
                    [x, y, 0.3 * x * y - 0.1 * y * y + 0.05 * x]
                })
            })
            .collect();
        let dense: Surface = Arc::new(
            NurbsSurface::new(
                knots(2, &[0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0]),
                knots(3, &[0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]),
                Net::new(nu as usize, nv as usize, pts).unwrap_or_else(|e| panic!("{e}")),
                None,
            )
            .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let rational: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let analytic = Surface::from(t);
        let dirs = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(-2.0, 0.25, 0.1),
        ];
        // The unit box halved four times either way, then boxes off the knots.
        let mut boxes = vec![uv(0.0, 0.0, 1.0, 1.0)];
        for k in 0..4u32 {
            let n = 1u32 << k;
            let w = 1.0 / f64::from(n);
            for i in 0..n {
                for j in 0..n {
                    let (a, b) = (f64::from(i) * w, f64::from(j) * w);
                    boxes.push(uv(a, b, a + w, b + w));
                }
            }
        }
        boxes.extend([
            uv(0.1, 0.05, 0.9, 0.95),
            uv(0.2, 0.3, 0.6, 0.7),
            uv(0.25, 0.0, 0.25, 1.0),
            uv(0.41, 0.31, 0.43, 0.33),
        ]);
        for s in [&dense, &rational, &analytic] {
            // One keeper for every direction, as a face is kept across its pairs.
            let mut kept = AlongKept::over_halves(s);
            for d in dirs {
                for _ in 0..2 {
                    for &e in &boxes {
                        assert_eq!(kept.along(d, e), s.along(d, e), "{e:?} along {d:?}");
                    }
                }
            }
            // The plain one lets them go at each new box.
            let mut plain = AlongKept::new(s);
            for &e in &boxes {
                for d in dirs {
                    let held = plain.cuts.parts.len();
                    assert_eq!(plain.along(d, e), s.along(d, e), "{e:?} along {d:?}");
                    let same = d == dirs[0] || plain.cuts.parts.len() == held;
                    assert!(same, "{e:?} along {d:?}");
                }
            }
            // One box along every direction, as a proof's cell is asked: its cut parts are kept,
            // and those of the boxes before it until there are too many.
            let mut last = kept.cuts.parts.len();
            for &e in &boxes {
                for d in dirs {
                    assert_eq!(kept.along(d, e), s.along(d, e), "{e:?} along {d:?}");
                }
                if let Surface::Nurbs(_) = s {
                    let cut = &kept.cuts.parts;
                    let of = [e.min().x, e.min().y, e.max().x, e.max().y].map(f64::to_bits);
                    assert_eq!(kept.cuts.of, Some(of), "{e:?}");
                    assert!(cut.len() >= last || last > MOST_CUT_PARTS, "{e:?}");
                    last = cut.len();
                    // Off every knot line of both nets: each part at the box's side is a cut one.
                    if e == uv(0.1, 0.05, 0.9, 0.95) {
                        assert!(!cut.is_empty(), "{e:?}");
                    }
                }
            }
        }
    }

    /// Cut parts are let go once more than `MOST_CUT_PARTS` are held, and what was let go is
    /// answered the same when it is asked again.
    #[test]
    fn cut_spans_are_let_go_when_there_are_too_many() {
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let net: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let up = Vec3::new(0.3, -0.5, 0.8);
        let mut kept = AlongKept::over_halves(&net);
        let (mut most, mut let_go) = (0, 0);
        for _ in 0..2 {
            for (i, j) in (0..40u32).flat_map(|i| (0..40u32).map(move |j| (i, j))) {
                let (a, b) = (0.02 * f64::from(i) + 0.01, 0.02 * f64::from(j) + 0.01);
                let e = uv(a, b, a + 0.007, b + 0.007);
                let before = kept.cuts.parts.len();
                assert_eq!(kept.along(up, e), net.along(up, e), "{e:?}");
                let now = kept.cuts.parts.len();
                if now < before {
                    assert!(before > MOST_CUT_PARTS, "{before}");
                    let_go += 1;
                }
                most = most.max(now);
            }
        }
        // a box cuts four parts at most here
        assert!(most <= MOST_CUT_PARTS + 4, "{most}");
        assert!(let_go >= 2, "{let_go}");
    }

    /// `jet1_over_unless` with a test that never fails is `jet1_over`, bit for bit, and with
    /// a test that holds of every wider enclosure it gives up exactly where the whole hull
    /// fails it: a dense net, a rational one, a periodic analytic kind, boxes over many knot
    /// spans, within one, on a knot line and past a period.
    #[test]
    fn jet1_over_unless_is_jet1_over_or_gives_up_where_it_fails() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let (nu, nv) = (9u32, 6u32);
        let pts = (0..nu)
            .flat_map(|i| {
                (0..nv).map(move |j| {
                    let (x, y) = (f64::from(i), f64::from(j));
                    [x, y + 0.2 * x * x, 0.3 * x * y - 0.1 * y * y + 0.05 * x]
                })
            })
            .collect();
        let dense: Surface = Arc::new(
            NurbsSurface::new(
                knots(
                    2,
                    &[0.0, 0.0, 0.0, 0.1, 0.25, 0.4, 0.5, 0.6, 0.8, 1.0, 1.0, 1.0],
                ),
                knots(3, &[0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]),
                Net::new(nu as usize, nv as usize, pts).unwrap_or_else(|e| panic!("{e}")),
                None,
            )
            .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let t =
            Torus::new(frame(), mm(3.0), mm(1.0), Sense::Forward).unwrap_or_else(|e| panic!("{e}"));
        let rational: Surface = Arc::new(
            t.to_nurbs(&uv(0.0, 0.0, 1.0, 1.0))
                .unwrap_or_else(|e| panic!("{e}")),
        )
        .into();
        let analytic = Surface::from(t);
        let bits = |j: Option<Jet1>| {
            j.map(|j| {
                [j.p, j.su, j.sv]
                    .iter()
                    .flat_map(|v| [v.x, v.y, v.z])
                    .flat_map(|i| [i.lo.to_bits(), i.hi.to_bits()])
                    .collect::<Vec<_>>()
            })
        };
        let boxes = [
            uv(0.0, 0.0, 1.0, 1.0),
            uv(0.05, 0.1, 0.95, 0.9),
            uv(0.12, 0.31, 0.2, 0.4),
            uv(0.25, 0.0, 0.25, 1.0),
            uv(0.0, 0.0, 0.5, 0.3),
            uv(-0.5, 0.2, 7.0, 0.9),
        ];
        for s in [&dense, &rational, &analytic] {
            for &e in &boxes {
                let whole = s.jet1_over(e);
                assert_eq!(bits(s.jet1_over_unless(e, |_| false)), bits(whole), "{e:?}");
                // Wider than a threshold in S_u's x: wider enclosures are wider still.
                for w in [0.1, 1.0, 5.0, 30.0] {
                    let fails = |j: &Jet1| j.su.x.hi - j.su.x.lo > w;
                    let want = whole.filter(|j| !fails(j));
                    assert_eq!(bits(s.jet1_over_unless(e, fails)), bits(want), "{e:?} {w}");
                }
            }
        }
    }

    /// The order the parts are read in is every part once, the ends first.
    #[test]
    fn spread_reads_every_index_once_ends_first() {
        for m in 0..40 {
            let mut got = spread(m);
            if m > 1 {
                assert_eq!(&got[..2], &[0, m - 1]);
            }
            got.sort_unstable();
            assert_eq!(got, (0..m).collect::<Vec<_>>());
        }
    }

    /// At a knot as often as the degree one row of control points alone carries the surface:
    /// a collapsed side's hull is its one point, not the patch beside it.
    #[test]
    fn a_hull_at_a_full_knot_is_its_own_rows() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots =
            |p: usize, k: &[f64]| KnotVector::new(p, k.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let ku = knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        let pts = (0..5)
            .flat_map(|i| {
                let x = f64::from(i);
                [[x, 0.0, 1.0], [x, x, 1.0 + x * x]]
            })
            .collect();
        let net = Net::new(5, 2, pts).unwrap_or_else(|e| panic!("{e}"));
        let n = NurbsSurface::new(ku, knots(1, &[0.0, 0.0, 1.0, 1.0]), net, None)
            .unwrap_or_else(|e| panic!("{e}"));
        let hull = |a: f64, b: f64| {
            let h = control_hull(&n, uv(a, 0.0, b, 1.0)).unwrap_or_else(|| panic!("no hull"));
            (h.min().x, h.max().x)
        };
        for (u, row) in [(0.0, 0.0), (0.5, 2.0), (1.0, 4.0)] {
            assert_eq!(hull(u, u), (row, row));
        }
        assert_eq!(hull(0.25, 0.25), (0.0, 2.0));
        assert_eq!(hull(0.0, 0.25), (0.0, 2.0));
        assert_eq!(hull(0.25, 0.75), (0.0, 4.0));
    }

    /// A net of 10 x 10 patches (z = sin u sin v sampled into a bicubic's control points):
    /// over all of it (past `MAX_PATCHES`) `net_range_along` is the control hull's range (to an
    /// ulp),
    /// read without a patch's partials; over a few patches it is the patches' range met
    /// with the hull. Both hold every sampled value (PF1689).
    #[test]
    fn a_nets_range_past_the_patch_cap_is_its_control_hull() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let n_pts = 13usize;
        let mut k = vec![0.0; 4];
        k.extend((1..10).map(f64::from));
        k.extend([10.0; 4]);
        let kv = KnotVector::new(3, k).unwrap_or_else(|e| panic!("{e}"));
        let pts = (0..n_pts)
            .flat_map(|i| {
                (0..n_pts).map(move |j| {
                    let (x, y) = (f64::from(i as u32), f64::from(j as u32));
                    [
                        x,
                        y,
                        scx_num::fmath::sin(0.5 * x) * scx_num::fmath::sin(0.5 * y),
                    ]
                })
            })
            .collect();
        let net = Net::new(n_pts, n_pts, pts).unwrap_or_else(|e| panic!("{e}"));
        let n = NurbsSurface::new(kv.clone(), kv, net, None).unwrap_or_else(|e| panic!("{e}"));
        let sf: Surface = Arc::new(n.clone()).into();
        let d = [Ivl::from(0.0), Ivl::from(0.0), Ivl::from(1.0)];
        let all = uv(0.0, 0.0, 10.0, 10.0);
        let r = net_range_along(&n, d, all, BISECT).unwrap_or_else(|| panic!("range"));
        let h = control_hull(&n, all).unwrap_or_else(|| panic!("hull"));
        // The hull's range, rounded outward by the products with `d`.
        let (zl, zh) = (h.min().z, h.max().z);
        assert!(
            r.lo <= zl && zl - r.lo < 1e-15 && zh <= r.hi && r.hi - zh < 1e-15,
            "{r:?} against {zl} {zh}"
        );
        for b in [all, uv(2.0, 3.0, 4.5, 5.0)] {
            let r = net_range_along(&n, d, b, BISECT).unwrap_or_else(|| panic!("range"));
            let (lo, hi) = (b.min(), b.max());
            for i in 0..=20 {
                for j in 0..=20 {
                    let (s, t) = (f64::from(i) / 20.0, f64::from(j) / 20.0);
                    let p = sf.point(Point2::new(
                        lo.x + s * (hi.x - lo.x),
                        lo.y + t * (hi.y - lo.y),
                    ));
                    assert!(
                        r.lo <= p.z + 1e-12 && p.z <= r.hi + 1e-12,
                        "{p:?} outside {r:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_flat_piece_along_its_normal_has_second_order_width() {
        // A bilinear patch z = 0.01 u v over [0, 1]^2 as a NURBS surface.
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let pts = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.01],
            ],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let n: Surface =
            Arc::new(NurbsSurface::new(k.clone(), k, pts, None).unwrap_or_else(|e| panic!("{e}")))
                .into();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let r = n
            .range_along(z, uv(0.0, 0.0, 1.0, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(r.lo <= 0.0 && r.hi >= 0.01 && r.hi - r.lo < 0.02, "{r:?}");
    }

    /// A sphere's boxes are the exact extrema of the kind where they are closed form: an
    /// octant is `[0, r]` on each axis, the whole sphere `[-r, r]`, to rounding, and the
    /// range along an axis of the frame is its own extent.
    #[test]
    fn a_spheres_extrema_are_exact() {
        let r = 1.5;
        let axes = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"));
        let s: Surface = Sphere::new(axes, mm(r), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-13;
        // The whole sphere.
        let b = holds(&s, uv(0.0, 0.0, 1.0, 1.0));
        for (lo, hi) in [
            (b.min().x, b.max().x),
            (b.min().y, b.max().y),
            (b.min().z, b.max().z),
        ] {
            assert!(close(lo, -r) && close(hi, r), "{b:?}");
        }
        // The octant over the first quarter turn and the northern half.
        let b = holds(&s, uv(0.0, 0.5, 0.25, 1.0));
        assert!(close(b.min().x, 0.0) && close(b.max().x, r), "{b:?}");
        assert!(close(b.min().y, 0.0) && close(b.max().y, r), "{b:?}");
        assert!(close(b.min().z, 0.0) && close(b.max().z, r), "{b:?}");
        // The range along z over the whole sphere, and along x over the octant.
        let z = s
            .range_along(Vec3::new(0.0, 0.0, 1.0), uv(0.0, 0.0, 1.0, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(close(z.lo, -r) && close(z.hi, r), "{z:?}");
        let x = s
            .range_along(Vec3::new(1.0, 0.0, 0.0), uv(0.0, 0.5, 0.25, 1.0))
            .unwrap_or_else(|| panic!("range"));
        assert!(close(x.lo, 0.0) && close(x.hi, r), "{x:?}");
    }

    /// A cylinder's and a torus's boxes along their own frame's axes are tight too: a quarter
    /// turn of a cylinder of radius `r` and height `h` is `[0, r] x [0, r] x [0, h]`.
    #[test]
    fn a_cylinder_quarter_is_exact() {
        let axes = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"));
        let c: Surface = Cylinder::new(axes, mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let period = 2.0 * core::f64::consts::PI * 2.0;
        let b = holds(&c, uv(0.0, 0.0, period / 4.0, 5.0));
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12;
        assert!(close(b.min().x, 1.0) && close(b.max().x, 3.0), "{b:?}");
        assert!(close(b.min().y, -2.0) && close(b.max().y, 0.0), "{b:?}");
        assert!(close(b.min().z, 3.0) && close(b.max().z, 8.0), "{b:?}");
    }

    /// A cylinder's formula changes at its quarter arcs round `u` and nowhere in `v`; a
    /// sphere's at its quarter arcs in `u` and its half turn in `v`; a plane's nowhere. Only
    /// the breaks strictly inside the range are named.
    #[test]
    fn piece_breaks_are_the_arc_breaks_inside_the_range() {
        use core::f64::consts::PI;
        let f = Frame::WORLD;
        let r = 18.0;
        let cyl: Surface = Cylinder::new(f, mm(r), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let q = PI * r / 2.0;
        let got = cyl
            .piece_breaks(ParamAxis::U, -2.0 * q, 2.0 * q)
            .unwrap_or_default();
        let want = [-q, 0.0, q];
        assert_eq!(got.len(), want.len(), "{got:?}");
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() <= 1e-12 * r, "{got:?}");
        }
        assert_eq!(cyl.piece_breaks(ParamAxis::U, 0.0, q), Some(Vec::new()));
        assert_eq!(cyl.piece_breaks(ParamAxis::V, -5.0, 20.0), Some(Vec::new()));
        assert_eq!(cyl.piece_breaks(ParamAxis::U, f64::NAN, 1.0), None);
        let plane: Surface = Plane::new(f).into();
        assert_eq!(
            plane.piece_breaks(ParamAxis::U, -9.0, 9.0),
            Some(Vec::new())
        );
        let sphere: Surface = Sphere::new(f, mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"))
            .into();
        let u = sphere
            .piece_breaks(ParamAxis::U, 0.1, 0.9)
            .unwrap_or_default();
        assert_eq!(u.len(), 3, "{u:?}");
    }

    /// One expansion's partials over a part and its point at the part's middle are the two
    /// enclosures asked one by one ([`whole_and_middle`]), bit for bit, errors as theirs: on a
    /// polynomial and a rational net (weights far apart, so some boxes' weights are not
    /// proved positive), over parts within a span, across the domain's ends, one point wide
    /// along one side or both, and not finite.
    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn a_part_and_its_middle_from_one_expansion_are_the_two_enclosures_bit_for_bit() {
        use scx_base::hash::Rng;
        use scx_nurbs_surface::Net;
        let mut rng = Rng::new(0x5e7_000b);
        let ku = vec![
            0.0, 0.0, 0.0, 0.0, 0.7, 1.1, 1.1, 2.3, 2.9, 3.6, 4.0, 4.0, 4.0, 4.0,
        ];
        let kv = vec![-1.0, -1.0, -1.0, -0.4, 0.25, 0.25, 0.9, 1.5, 2.0, 2.0, 2.0];
        let ku = KnotVector::new(3, ku).unwrap_or_else(|e| panic!("{e}"));
        let kv = KnotVector::new(2, kv).unwrap_or_else(|e| panic!("{e}"));
        let (nu, nv) = (ku.point_count(), kv.point_count());
        let bits = |r: &Result<Vec<Ivl>, NurbsSurfaceError>| match r {
            Ok(x) => format!(
                "{:?}",
                x.iter()
                    .map(|i| [i.lo.to_bits(), i.hi.to_bits()])
                    .collect::<Vec<_>>()
            ),
            Err(e) => format!("{e:?}"),
        };
        let (mut checked, mut refused) = (0, 0);
        for rational in [false, true] {
            let points = (0..nu * nv)
                .map(|k| {
                    let (i, j) = ((k / nv) as f64, (k % nv) as f64);
                    [
                        i + 0.3 * rng.next_signed_unit(),
                        j + 0.3 * rng.next_signed_unit(),
                        rng.next_signed_unit(),
                    ]
                })
                .collect();
            let weights = rational.then(|| {
                let w = (0..nu * nv)
                    .map(|k| {
                        if k % 3 == 0 {
                            0.02
                        } else {
                            0.5 + 4.0 * rng.next_f64()
                        }
                    })
                    .collect();
                Net::new(nu, nv, w).unwrap_or_else(|e| panic!("{e}"))
            });
            let net = Net::new(nu, nv, points).unwrap_or_else(|e| panic!("{e}"));
            let n = NurbsSurface::new(ku.clone(), kv.clone(), net, weights)
                .unwrap_or_else(|e| panic!("{e}"));
            let mut boxes: Vec<[Ivl; 2]> = Vec::new();
            for _ in 0..40 {
                let a = -0.3 + 4.6 * rng.next_f64();
                let b = a + 1.5 * rng.next_f64();
                let c = -1.3 + 3.6 * rng.next_f64();
                let d = c + 1.2 * rng.next_f64();
                boxes.push([Ivl::new(a, b), Ivl::new(c, d)]);
                boxes.push([Ivl::from(a), Ivl::new(c, d)]);
                boxes.push([Ivl::new(a, b), Ivl::from(d)]);
                boxes.push([Ivl::from(b), Ivl::from(c)]);
            }
            boxes.push([Ivl::new(0.0, f64::INFINITY), Ivl::new(0.0, 1.0)]);
            for uv in boxes {
                let su = ku
                    .span(uv[0].lo.clamp(0.0, 4.0), Approach::Above)
                    .unwrap_or(3);
                let sv = kv
                    .span(uv[1].lo.clamp(-1.0, 2.0), Approach::Above)
                    .unwrap_or(2);
                for span in [[su, sv], [3, 2], [0, 2]] {
                    let both = whole_and_middle(&n, span, uv);
                    let middle = [Ivl::from(uv[0].mid()), Ivl::from(uv[1].mid())];
                    let one = n.partials_over_piece::<1>(span, uv, About::Middle);
                    let two = n.partials_over_piece::<0>(span, middle, About::Middle);
                    let flat = |j: &SurfaceJet<[Ivl; 3], 1>| -> Vec<Ivl> {
                        [(0, 0), (1, 0), (0, 1)]
                            .iter()
                            .flat_map(|&(a, b)| j.get(a, b).unwrap_or([Ivl::whole(); 3]))
                            .collect()
                    };
                    let apart = match (&one, &two) {
                        (Ok(j), Ok(m)) => Ok([flat(j), m.point().to_vec()].concat()),
                        (Err(e), Err(m)) if !is_unproved(e) && is_unproved(m) => Err(*m),
                        (Err(e), _) | (_, Err(e)) => Err(*e),
                    };
                    assert_eq!(
                        bits(
                            &both
                                .as_ref()
                                .map(|(j, m)| [flat(j), m.to_vec()].concat())
                                .map_err(Clone::clone)
                        ),
                        bits(&apart),
                        "{uv:?} {span:?}"
                    );
                    checked += 1;
                    refused += usize::from(both.is_err());
                }
            }
        }
        assert_eq!(checked, 2 * 3 * 161);
        assert!(refused > 0, "some boxes refused");
    }

    /// What a box reads under a definition is counted with it: the generator, the stations, the
    /// base of an offset and what that is made of in turn. An analytic kind holds none of it.
    #[test]
    fn a_box_s_work_counts_what_the_definition_reads() {
        use crate::{Extrusion, Offset, Screw, Sweep};
        use scx_curve::Curve;
        use scx_num::budget::Stop;
        use scx_num::extent1d::Extent1d;
        use scx_nurbs::NurbsCurve;
        let ext = |a, b| Extent1d::new(a, b).unwrap();
        let made = |d: Definition| Surface::Procedural(Arc::new(Procedural::new(d).unwrap()));
        let net = |s: &Surface| match s {
            Surface::Procedural(p) => numbers(p.net()),
            _ => 0,
        };
        let line = |spans: u32| {
            let at = |k: u32| f64::from(k) / f64::from(spans);
            let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
            let points = (0..=spans).map(|k| [2.0 + at(k), 0.0, 0.0]).collect();
            let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(c))
        };
        let uv = Extent2d::from_bounds(0.25, 0.25, 0.75, 0.75).unwrap();
        let mut last = [0; 3];
        for spans in [4, 40] {
            // knots and points
            let held = 2 * spans as usize + 4;
            let g = line(spans);
            let flat = Extrusion::new(&g, ext(0.0, 1.0), Vec3::Y, ext(0.0, 1.0)).unwrap();
            let flat = made(flat.into());
            assert!(flat.box_work(uv) >= net(&flat) + held);
            let screw = Screw::new(
                Point3::ORIGIN,
                Vec3::Z,
                3.0,
                ext(0.0, 1.0),
                None,
                scx_num::units::Resolution::DEFAULT,
            )
            .unwrap();
            let coil = made(Sweep::new(&g, ext(0.0, 1.0), screw).unwrap().into());
            assert!(coil.box_work(uv) >= net(&coil) + held);
            let (mut budget, go) = (Budget::unlimited(), Stop::new());
            let off = Offset::new(flat.clone(), mm(0.5), uv, 1e-6, &mut budget, &go).unwrap();
            let off = made(Definition::Offset(off));
            assert!(off.box_work(uv) >= net(&off) + held);
            // Past its net the base's own box is read too.
            let past = Extent2d::from_bounds(0.1, 0.25, 0.75, 0.75).unwrap();
            assert!(off.box_work(past) >= 2 * flat.box_work(past) + held);
            let now = [&flat, &coil, &off].map(|s| s.box_work(uv));
            // 72 more knots and points, each read at least once.
            let grown = now.iter().zip(last).all(|(n, l)| *n >= l + 72);
            assert!(spans == 4 || grown, "{last:?} {now:?}");
            last = now;
        }
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ball = Surface::Sphere(Sphere::new(frame, mm(1.0), Sense::Forward).unwrap());
        assert_eq!(ball.box_work(uv), 0);
    }

    /// Every map of a chain is applied at each evaluation: a chain's members count, a chain among
    /// them with its own, and what lies under an in-volume surface or an offset of one.
    #[test]
    fn a_box_s_work_counts_every_map_of_a_chain() {
        use crate::{Bend, InVolume, MapChain, Offset, Twist, VolumeMap};
        use scx_num::budget::Stop;
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let twist = VolumeMap::Twist(Twist::new(world, mm(1e6)).unwrap());
        let chain = |m: Vec<VolumeMap>| VolumeMap::Chain(MapChain::new(m));
        let plain = chain(vec![twist.clone(); 40]);
        let nested = chain(vec![chain(vec![plain.clone(); 3]), twist.clone()]);
        let bend = VolumeMap::Bend(Bend::new(world, mm(1.0)).unwrap());
        assert_eq!(
            [&twist, &bend, &chain(vec![])].map(VolumeMap::steps),
            [1; 3]
        );
        assert_eq!([&plain, &nested].map(VolumeMap::steps), [41, 3 * 41 + 3]);
        assert_eq!(nested.inverted().steps(), nested.steps());

        // A plane across the twists' axis, leaning, so that they bend it.
        let lean = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0), Vec3::X).unwrap();
        let flat = Surface::Plane(Plane::new(lean));
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let made = |d: Definition| Surface::Procedural(Arc::new(Procedural::new(d).unwrap()));
        let under = |base: &Surface, map: &VolumeMap| {
            let (mut budget, go) = (Budget::unlimited(), Stop::new());
            let v = InVolume::new(base.clone(), map.clone(), uv, 1e-3, &mut budget, &go);
            made(Definition::InVolume(v.unwrap()))
        };
        // What one evaluation is charged, the net's own part taken off.
        let each = |s: &Surface| {
            let Surface::Procedural(p) = s else { return 0 };
            assert!(p.bound() > 0.0);
            let evals = PER_ARC * PER_ARC;
            assert_eq!((s.box_work(uv) - numbers(p.net())) % evals, 0);
            (s.box_work(uv) - numbers(p.net())) / evals
        };
        assert_eq!(each(&under(&flat, &twist)), 1 + 1);
        assert_eq!(each(&under(&flat, &plain)), 1 + 41);
        let deep = under(&flat, &nested);
        assert_eq!(each(&deep), 1 + 126);
        assert_eq!(each(&under(&deep, &plain)), 1 + 126 + 41);
        let (mut budget, go) = (Budget::unlimited(), Stop::new());
        let off = Offset::new(deep, mm(0.1), uv, 1e-3, &mut budget, &go).unwrap();
        let off = made(Definition::Offset(off));
        assert_eq!(each(&off), 1 + 126);
        // Placed, the count stays.
        let turn = scx_num::math::Affine::translation(Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(each(&off.transformed(&turn).unwrap().0), 1 + 126);
    }

    /// A box past the fit is priced without going to the bases, however many lie under one
    /// another: a refusal, a grant one short or a stop there has visited none of them. Only the
    /// box itself does.
    #[test]
    fn a_box_past_the_fit_is_priced_without_a_visit_to_the_bases() {
        use crate::procedural::base::visits;
        use crate::{Extrusion, InVolume, Offset, Twist, VolumeMap};
        use scx_curve::{Curve, Line};
        use scx_num::budget::Stop;
        use scx_num::domain::ParamDomain;
        use scx_num::extent1d::Extent1d;
        const LEVELS: usize = 40;
        const EVALS: usize = PER_ARC * PER_ARC;
        let ext = |a, b| Extent1d::new(a, b).unwrap();
        let made = |d: Definition| Surface::Procedural(Arc::new(Procedural::new(d).unwrap()));
        let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let twist = VolumeMap::Twist(Twist::new(world, mm(1e6)).unwrap());
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let up = Vec3::new(0.0, 1.0, 1.0);
        let wall = Extrusion::new(&line, ext(0.0, 3.0), up, ext(0.0, 2.0)).unwrap();
        let fit = Extent2d::from_bounds(0.5, 0.5, 1.0, 1.0).unwrap();
        let mut s = made(wall.into());
        let _built = visits::take();
        for _ in 0..LEVELS {
            let (mut budget, go) = (Budget::unlimited(), Stop::new());
            let v = InVolume::new(s, twist.clone(), fit, 1e-3, &mut budget, &go).unwrap();
            s = made(Definition::InVolume(v));
            // Its own base alone, however deep.
            assert_eq!(visits::take()[0], 1);
        }
        let (mut budget, go) = (Budget::unlimited(), Stop::new());
        let off = Offset::new(s.clone(), mm(0.1), fit, 1e-3, &mut budget, &go).unwrap();
        let off = made(Definition::Offset(off));

        let past = Extent2d::from_bounds(0.25, 0.25, 1.25, 1.25).unwrap();
        // The bases' lists, and the wall's line.
        let each = LEVELS + 1;
        // Past an offset's net its base's box and normal are read as well.
        for (s, price) in [(&s, EVALS * each), (&off, EVALS * each * 3)] {
            let _before = visits::take();
            assert_eq!(s.box_work(past), price);
            let (mut short, stop) = (Budget::new(price as u64 - 1), Stop::new());
            assert!(short.charge(s.box_work(past) as u64).is_err());
            stop.set();
            assert!(s.box_work(past) == price && stop.is_set());
            assert_eq!(visits::take(), [0, 0]);
            assert!(s.box_over(past).is_some());
            let [domains, points] = visits::take();
            assert!(domains == 0 && points >= EVALS * LEVELS, "{points}");
        }

        // The domain kept is the surface's own way round.
        let both = |s: &Surface| {
            let d = s.domain();
            [d.u, d.v]
        };
        let to =
            |u: (f64, f64), v: (f64, f64)| [u, v].map(|(a, b)| ParamDomain::Bounded(ext(a, b)));
        for s in [&s, &off] {
            assert_eq!(both(s), to((0.0, 3.0), (0.0, 2.0)));
            let (u, _) = s.reversed(ParamAxis::U);
            assert_eq!(both(&u), to((-3.0, 0.0), (0.0, 2.0)));
            let (uv, _) = u.reversed(ParamAxis::V);
            assert_eq!(both(&uv), to((-3.0, 0.0), (-2.0, 0.0)));
            let turn = scx_num::math::Affine::translation(Vec3::new(1.0, 2.0, 3.0));
            assert_eq!(both(&uv.transformed(&turn).unwrap().0), both(&uv));
            let (back, _) = uv.reversed(ParamAxis::U);
            assert_eq!(both(&back), to((0.0, 3.0), (-2.0, 0.0)));
        }
    }
}
