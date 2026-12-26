// Written for solidcorex. Apache-2.0.
//! What a branch traced on moved surfaces says of the surfaces as stored (row `PF7605`).
//!
//! The local frame moves a net by its stored numerators, and a side written as one point as
//! that point ([`super::local::Local::asked`]). The net traced, `S'`, then stands off the exact
//! image `S` of the stored one: `S = S' + d` at the same uv, `d = (sum w N e) / (sum w N)` with the
//! net's own weights and each `|e|` at most the stated `off`. At `x = 2^36` that is `7.6e-6`, far
//! past what the trace itself rounds, so no bound of the trace holds of `S` until `off` is in it:
//!
//! - a pcurve's residual, the 3D curve's distance from a surface and a span's from the walls
//!   ([`CurveBound::ToSurfaces`], [`Certificate::walls`]) read the surface at one uv, so they
//!   grow by `off` (the larger side's where the bound is of both);
//! - what the caller's stated gaps prove ([`Certificate::definitions`]) has `off` in the gaps
//!   it was proved with ([`super::moved`]), and is left alone here, or dropped where a pcurve
//!   leaves its net's domain;
//! - a crossing's distance ([`CurveBound::ToIntersection`]) moves by the inverse of the pair's
//!   Jacobian times both displacements: without limit as the surfaces turn tangent, where the
//!   crossing may be gone. It is proved again ([`reached`]) or not claimed: a branch with a span
//!   that has no proof (at a tangent node, at a pole, along a graze) claims its distance from
//!   both surfaces alone and stays a branch along which they cross
//!   ([`super::traced::Branch::contact`]), as a branch through a crossing strip does (PF3776).
//!
//! # The proof
//!
//! As the march's Krawczyk test (`march::certify`), on the finished curve and on any kind of
//! surface: at a parameter `t`, the unknowns are the four uv offsets `x` from the pcurves' points
//! and `F(x)` is `S_A - S_B` and the mean point's height over the plane through `C(t)`, whose
//! normal is the span's chord. `|F(0)|` is at most the residuals, `off` in them. `J` encloses
//! the first partials of `S'` widened by those of `d`, so of `S` and of every surface between.
//! Where `Y F(0) + (I - Y J) X` lies strictly inside `X`, each of them has one crossing in `X`,
//! and its offset `e` holds `e <= |Y| |F(0)| + |I - Y J| e`. So the crossing of `S` lies within the
//! residual plus `|J| e` of `C(t)`. That is a bound of its own: it is not the trace's `d` with a shift
//! added, as `d` was proved on the plane of the trace's own span, which a halved span's or a
//! compacted curve's is not. The larger of the two is stated.
//!
//! It holds given the residuals the certificate states of the pcurves ([`Certificate::on_surface`]):
//! where the trace proved them it is a proof, and where the march's sampled arm read them
//! ([`Certificate::read`]) it is as good as that reading, whose proof stays owed under the arm's
//! own tag. Nothing here proves a residual again.
//!
//! A span the test does not close on is halved, and each half's residuals are proved again over
//! it by the certified gap search: the certificate's hold over the whole branch, and beside a
//! pole, where a surface turns over in microns, that is far more than the span is off.
//!
//! A stretch that closes at no size (past a pole the curve all but meets) is bound by the proved
//! span beside it: a crossing lies within that span's bound of their common point, and every point
//! of the stretch within the stretch's own reach of it, as the march bounds a span by a node. Only
//! where that reach is within the bound the trace itself states; a longer one leaves the crossing
//! not claimed.
//!
//! # Past the domain
//!
//! `|d| <= off` holds inside the net's domain, where the basis is positive. Along a direction
//! with a period a net repeats past its domain, so a box there is read where it repeats
//! ([`Moved::firsts`]) and nothing is past it. Along any other a pcurve may be
//! continued past it on the end piece, and there the bound is larger ([`Moved::over`]): what is
//! added to a residual is the bound over the pcurve's own image, `off` itself where that lies in the domain.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::ParamAxis;
use scx_surface::patch::{Jet1, Patch};
use scx_surface::{Aim, GapError, Surface, pcurve_edge_gap};

use super::march::{inv4, jacobian, radius, reach};
use super::net::up;
use super::traced::{Branch, Certificate, CurveBound, OnSurface, Reading, Traced, WallSpans};
use crate::error::SsiError;

/// A span the test does not close on is halved at most this often: its boxes shrink with it,
/// what is left at a node or a pole does not close at any size.
const HALVINGS: u32 = 8;

/// The boxes a span's test is asked on, each grown to twice what the last one gave: an offset the
/// surfaces hold tightly by itself still turns with one they hold loosely (along a graze), and
/// its side must have room for that.
const BOXES: u32 = 5;

/// `t`, traced on `s`, as it holds of the surfaces `off` away from them at the same uv (module
/// docs). The same bits where neither is moved.
///
/// perf: a Krawczyk test a span of every crossing branch, four surface jets each, on up to
/// [`BOXES`] boxes; where a span does not close it is halved, up to [`HALVINGS`] times, with a gap search a half
/// and side. Only for a pair one of whose nets has a side kept a point and is moved.
///
/// # Errors
///
/// [`SsiError::Budget`] or [`SsiError::Stopped`]: the caller's cut.
pub(super) fn restated(
    mut t: Traced,
    s: [&Surface; 2],
    off: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    if off == [0.0; 2] {
        return Ok(t);
    }
    let [sa, sb] = s;
    let [oa, ob] = off;
    let moved = [Moved::of(sa, oa), Moved::of(sb, ob)];
    for b in &mut t.branches {
        let by = match b.certificate.curve {
            CurveBound::ToIntersection(d) => reached(b, d.mm(), &moved, budget, stop)?,
            // A side the surfaces cross along claims no distance from the crossing, here or
            // before: the proof says only that the stored ones cross along it too.
            CurveBound::ToSurfaces(d) if b.certificate.stretch.is_some() => {
                reached(b, d.mm(), &moved, budget, stop)?
            }
            CurveBound::ToSurfaces(_) => None,
        };
        let dom = b.curve.domain();
        let [pa, pb] = &b.pcurves;
        let [ma, mb] = &moved;
        let along = [(pa, ma), (pb, mb)].map(|(p, m)| m.along(p, [dom.min(), dom.max()]));
        b.certificate = carried(&b.certificate, off, along, by);
    }
    Ok(t)
}

/// The accuracies a pair is asked at where its surfaces stand `off` from their stored places:
/// both displacements in each, as the coincidence is the larger accuracy and a pair of pieces is
/// dropped as apart by more than it. The same bits where neither is moved; `None` where one
/// is no accuracy.
pub(super) fn accuracies(acc: [Accuracy; 2], off: [f64; 2]) -> Option<[Accuracy; 2]> {
    if off == [0.0; 2] {
        return Some(acc);
    }
    let [oa, ob] = off;
    let both = round_up(oa + ob);
    let mut wide = acc;
    for acc in &mut wide {
        *acc = Accuracy::new(Length::from_mm(round_up(acc.length().mm() + both)))?;
    }
    Some(wide)
}

/// `c` with the displacements in each bound, `along` what they come to over the branch's own
/// pcurves (`off` in the nets' domains), a crossing's distance at least `to`, or its claim
/// withheld where there is none.
fn carried(c: &Certificate, off: [f64; 2], along: [f64; 2], to: Option<f64>) -> Certificate {
    let [oa, ob] = along;
    let either = oa.max(ob);
    let grow = |l: Length, by: f64| Length::from_mm(up(l.mm() + by));
    let least = |l: Length, to: f64| l.max(Length::from_mm(to));
    let crossing = matches!(c.curve, CurveBound::ToIntersection(_));
    let curve = match (c.curve, to) {
        (CurveBound::ToIntersection(d), Some(to)) => CurveBound::ToIntersection(least(d, to)),
        // The crossing the claim was of lies on both surfaces traced.
        (CurveBound::ToIntersection(d) | CurveBound::ToSurfaces(d), _) => {
            CurveBound::ToSurfaces(grow(d, either))
        }
    };
    let walls = c
        .walls
        .as_ref()
        .map(|w| w.iter().map(|&(p, d)| (p, up(d + either))).collect());
    let [a, b] = c.on_surface;
    let on = |o: OnSurface, by: f64| match o {
        // A chart's inverse is exact of the surface it was read on alone.
        OnSurface::Exact if by == 0.0 => o,
        OnSurface::Exact => OnSurface::Within(Length::from_mm(by)),
        OnSurface::Within(l) => OnSurface::Within(grow(l, by)),
    };
    Certificate {
        curve,
        on_surface: [on(a, oa), on(b, ob)],
        away: c.away.and_then(|a| to.map(|to| a.map(|l| least(l, to)))),
        // Proved with `off` in the gaps, which is what a displacement comes to inside the domain.
        definitions: (along == off).then(|| c.definitions.clone()).flatten(),
        // The surfaces cross along the branch though its distance from the crossing is not
        // claimed: no span is named.
        displaced: to.is_none() && (crossing || c.walls.is_some()),
        at_cut: c.at_cut,
        stretch: c.stretch,
        walls: walls.or_else(|| (crossing && to.is_none()).then(|| WallSpans::from(Vec::new()))),
        read: c.read.map(|r| {
            let [ra, rb] = r.on_surface;
            Reading {
                curve: to.map_or_else(|| grow(r.curve, either), |to| least(r.curve, to)),
                on_surface: [grow(ra, oa), grow(rb, ob)],
            }
        }),
    }
}

/// How far at most a crossing of the surfaces as stored lies from `b`'s curve (module
/// docs), `d` the branch's own bound; `None` where a span has no proof.
fn reached(
    b: &Branch,
    d: f64,
    moved: &[Moved<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SsiError> {
    let on = b.certificate.on_surface.map(|o| match o {
        OnSurface::Within(l) => l.mm(),
        OnSurface::Exact => d,
    });
    let dom = b.curve.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let mut ts: Vec<f64> = b.curve.knots().to_vec();
    for p in &b.pcurves {
        if let Curve2::Nurbs(n) = p {
            ts.extend_from_slice(n.knots());
        }
    }
    ts.retain(|t| (lo..=hi).contains(t));
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let mut spans: Vec<([f64; 2], u32, [f64; 2])> = ts
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(([*a, *b], 0, on)),
            _ => None,
        })
        .collect();
    let curve = Curve::Nurbs(b.curve.clone());
    let scale = b
        .curve
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let mut worst = 0.0_f64;
    // The stretches with no proof, from the last: a span next to the one before it runs on from it.
    let mut open: Vec<[f64; 2]> = Vec::new();
    while let Some(([t0, t1], depth, on)) = spans.pop() {
        stop.check()?;
        budget.charge(1)?;
        if let Some(by) = over([t0, t1], (&curve, &b.pcurves), moved, on, budget)? {
            worst = worst.max(by);
            continue;
        }
        let mid = 0.5 * (t0 + t1);
        if depth == HALVINGS || !(t0 < mid && mid < t1) {
            let run = match open.last_mut() {
                Some(run) if run[0] == t1 => {
                    run[0] = t0;
                    *run
                }
                _ => {
                    open.push([t0, t1]);
                    [t0, t1]
                }
            };
            // No span further on shortens it.
            if from_ends(&curve, run, [lo, hi]).is_none_or(|r| r > d) && run[0] > lo {
                return Ok(None);
            }
            continue;
        }
        for half in [[t0, mid], [mid, t1]] {
            let mut on = on;
            for ((on, p), m) in on.iter_mut().zip(&b.pcurves).zip(moved) {
                *on = residual_over(m.s, p, &curve, half, (*on, scale), budget, stop);
            }
            spans.push((half, depth + 1, on));
        }
    }
    let mut to = worst;
    for run in open {
        match from_ends(&curve, run, [lo, hi]) {
            Some(r) if r <= d => to = to.max(up(worst + r)),
            _ => return Ok(None),
        }
    }
    Ok(to.is_finite().then_some(to))
}

/// How far at most the curve over `run` goes from its nearer end inside `dom`, where a proved span
/// ends; `None` where neither end is. Both the run and its end are enclosed, and the length is the
/// upper end of theirs.
fn from_ends(curve: &Curve, run: [f64; 2], dom: [f64; 2]) -> Option<f64> {
    let [t0, t1] = run;
    let e = curve.enclose_over(t0, t1);
    let from = |t: f64| {
        let p = curve.enclose_over(t, t);
        Vec3::new(e.x - p.x, e.y - p.y, e.z - p.z).norm().hi
    };
    [(t0, t0 > dom[0]), (t1, t1 < dom[1])]
        .into_iter()
        .filter(|&(_, inside)| inside)
        .map(|(t, _)| from(t))
        .reduce(f64::min)
}

/// The residual of the pcurve `p` over the parameters `[t0, t1]`, at most the `on` that holds of
/// it over more. A search that ends early gives what it proved.
fn residual_over(
    s: &Surface,
    p: &Curve2,
    curve: &Curve,
    [t0, t1]: [f64; 2],
    (on, scale): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> f64 {
    let Some(over) = Extent1d::new(t0, t1).filter(|_| on > 0.0) else {
        return on;
    };
    let aim = Aim::near_at(on / 16.0, scale);
    match pcurve_edge_gap(s, p, curve, &over, aim, budget, stop) {
        Ok(g) | Err(GapError::Undecided { reached: g, .. }) => on.min(g.upper()),
        Err(_) => on,
    }
}

/// [`reached`] over the parameters `[t0, t1]`: `None` where the test does not close on it.
fn over(
    [t0, t1]: [f64; 2],
    (curve, [pa, pb]): (&Curve, &[Curve2; 2]),
    [ma, mb]: &[Moved<'_>; 2],
    on: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, SsiError> {
    // Across the chord; across the tangent where the chord is too short to have a direction.
    let Some(nrm) = (curve.point(t1) - curve.point(t0))
        .normalized()
        .or_else(|| {
            let [d] = curve.jet::<1>(0.5 * (t0 + t1), Approach::Above).d;
            d.normalized()
        })
        .map(Vec3::from)
    else {
        return Ok(None);
    };
    let [xa, xb] = [pa, pb].map(|p| {
        let e = p.enclose_over(t0, t1);
        [e.x, e.y]
    });
    let (Some(ja), Some(jb)) = (ma.firsts(xa, budget)?, mb.firsts(xb, budget)?) else {
        return Ok(None);
    };
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let Some(y) = inv4(&jacobian(
        [mid(ja.su), mid(ja.sv), -mid(jb.su), -mid(jb.sv)],
        nrm,
    )) else {
        return Ok(None);
    };
    // The box is not known before the displacement over it is: the displacement over the pcurves'
    // own, doubled, is held against the box's below.
    let [oa, ob] = [ma, mb].map(|m| 2.0 * m.off);
    let image = |f: f64| {
        y.map(|[r0, r1, r2, r3]| {
            let len = up(up(r0 * r0 + r1 * r1 + r2 * r2).sqrt());
            up(up(len * f) + up(r3.abs() * up(0.5 * f)))
        })
    };
    let [ra, rb] = on;
    let z = image(up(up(ra + oa) + up(rb + ob)));
    let mut r = radius(z, [xa, xb]);
    for _ in 0..BOXES {
        let [r0, r1, r2, r3] = r;
        let widen = |[u, v]: [Ivl; 2], ru: f64, rv: f64| {
            [
                Ivl::checked(u.lo - ru, u.hi + ru),
                Ivl::checked(v.lo - rv, v.hi + rv),
            ]
        };
        let (wa, wb) = (widen(xa, r0, r1), widen(xb, r2, r3));
        let (Some(da), Some(db)) = (ma.over(wa), mb.over(wb)) else {
            return Ok(None);
        };
        if !(da.at <= oa && db.at <= ob) {
            return Ok(None);
        }
        let (Some(ja), Some(jb)) = (ma.firsts(wa, budget)?, mb.firsts(wb, budget)?) else {
            return Ok(None);
        };
        let (ja, jb) = (da.partials(&ja), db.partials(&jb));
        let neg = |v: Vec3<Ivl>| v.map(|x| Ivl::new(-x.hi, -x.lo));
        let n3 = nrm.map(Ivl::from);
        let half = |v: Vec3<Ivl>| Ivl::from(0.5) * n3.dot(v);
        let jc = [ja.su, ja.sv, neg(jb.su), neg(jb.sv)];
        let rows: [[Ivl; 4]; 4] = [
            jc.map(|v| v.x),
            jc.map(|v| v.y),
            jc.map(|v| v.z),
            [half(ja.su), half(ja.sv), half(jb.su), half(jb.sv)],
        ];
        // `rho`: how much of the box `|I - Y J|` keeps. `of`: how much of it the residual takes.
        let mut inside = true;
        let moved = image(up(up(ra + da.at) + up(rb + db.at)));
        let (mut rho, mut of, mut room) = (0.0_f64, 0.0_f64, [0.0_f64; 4]);
        for (i, (((yi, ri), zi), mi)) in y.iter().zip(&r).zip(&z).zip(&moved).enumerate() {
            let mut kept = 0.0;
            for (j, rj) in r.iter().enumerate() {
                let mut c = Ivl::from(if i == j { 1.0 } else { 0.0 });
                for (yl, row) in yi.iter().zip(&rows) {
                    let Some(jl) = row.get(j) else {
                        return Ok(None);
                    };
                    c = c - Ivl::from(*yl) * *jl;
                }
                kept = up(kept + up(c.mag() * rj));
            }
            if let Some(x) = room.get_mut(i) {
                *x = up(2.0 * up(zi + kept)).max(*ri);
            }
            rho = rho.max(up(kept / ri));
            of = of.max(up(mi / ri));
            inside &= up(zi + kept) < *ri;
        }
        // Not strictly inside, or not a number: no proof on this box.
        if !inside {
            r = room;
            if r.iter().all(|x| x.is_finite()) {
                continue;
            }
            return Ok(None);
        }
        let left = (1.0 - rho).next_down();
        if left.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        let of = up(of / left);
        let [e0, e1, e2, e3] = r.map(|r| up(of * r));
        // Both sides' ways from the curve to the crossing hold; the shorter is taken.
        let by = up(up(ra + da.at) + reach(ja.su, ja.sv, e0, e1))
            .min(up(up(rb + db.at) + reach(jb.su, jb.sv, e2, e3)));
        return Ok(by.is_finite().then_some(by));
    }
    Ok(None)
}

/// How far the displacement `d` of a surface goes over a uv box, and how fast (module docs).
#[derive(Clone, Copy, Debug)]
struct Displaced {
    /// `|d|`.
    at: f64,
    /// `|d_u|` and `|d_v|`.
    rate: [f64; 2],
}

impl Displaced {
    /// The first partials `j` of the surface traced, held for every surface up to `d` away.
    fn partials(&self, j: &Jet1) -> Jet1 {
        let [du, dv] = self.rate;
        let by = |v: Vec3<Ivl>, d: f64| {
            v.map(|x| Ivl::new((x.lo - d).next_down(), (x.hi + d).next_up()))
        };
        Jet1 {
            p: by(j.p, self.at),
            su: by(j.su, du),
            sv: by(j.sv, dv),
        }
    }
}

/// A surface traced and how far each of its control points, or its frame's origin, stands
/// off the stored one's. What its bound reads of a net's whole tables is read once.
#[derive(Clone, Copy, Debug)]
struct Moved<'a> {
    s: &'a Surface,
    off: f64,
    /// Of a net, moved or not: its seams are read by it either way.
    net: Option<Spread>,
}

/// What [`Moved::over`] reads of a net.
#[derive(Clone, Copy, Debug)]
struct Spread {
    /// The least weight and the most.
    weights: [f64; 2],
    /// Along u, then v.
    axes: [Axis; 2],
}

/// One direction of a net's basis.
#[derive(Clone, Copy, Debug)]
struct Axis {
    domain: [f64; 2],
    degree: usize,
    /// The narrowest piece's width.
    narrowest: f64,
    /// Whether the net repeats past the domain.
    repeats: bool,
}

impl<'a> Moved<'a> {
    fn of(s: &'a Surface, off: f64) -> Self {
        let net = match s {
            Surface::Nurbs(n) => {
                let weights = n.weights().map_or([1.0; 2], |w| {
                    w.points()
                        .iter()
                        .fold([f64::INFINITY, 0.0], |[a, b], &w| [w.min(a), w.max(b)])
                });
                let axis = |a: ParamAxis| Axis::of(n.knot_vector(a), n.period(a).is_some());
                Some(Spread {
                    weights,
                    axes: [axis(ParamAxis::U), axis(ParamAxis::V)],
                })
            }
            _ => None,
        };
        Self { s, off, net }
    }

    /// The most the displacement comes to along the pcurve `p` over `[t0, t1]`: `off` itself where
    /// the net's domain holds the hull of its control points, and so its image (an enclosure of the
    /// image rounds out past a side the pcurve ends on); infinite where nothing bounds it. A
    /// rational curve's control points are what its stored numerators stand for, divided outward: the points
    /// it was written from may be a rounding off them.
    fn along(&self, p: &Curve2, [t0, t1]: [f64; 2]) -> f64 {
        let Some(Spread { axes: [u, v], .. }) = self.net else {
            return self.off;
        };
        if self.off == 0.0 {
            return 0.0;
        }
        if let Curve2::Nurbs(n) = p
            && n.domain().min() <= t0
            && t1 <= n.domain().max()
            && match (n.weights(), n.weighted_points()) {
                (Some(w), Some(h)) => w.iter().zip(h).all(|(&w, h)| {
                    let [x, y] = h.map(|h| Ivl::from(h) / Ivl::from(w));
                    w > 0.0 && u.holds(x) && v.holds(y)
                }),
                (None, None) => {
                    let at = |&[x, y]: &[f64; 2]| u.holds(Ivl::from(x)) && v.holds(Ivl::from(y));
                    n.points().iter().all(at)
                }
                _ => false,
            }
        {
            return self.off;
        }
        let e = p.enclose_over(t0, t1);
        self.over([e.x, e.y]).map_or(f64::INFINITY, |d| d.at)
    }

    /// The surface's first partials over the box `uv`, read where the net repeats along a
    /// direction with a period (its patches continue the end piece there, which is not the net).
    fn firsts(&self, [u, v]: [Ivl; 2], budget: &mut Budget) -> Result<Option<Jet1>, SsiError> {
        let one =
            |u: Ivl, v: Ivl, budget: &mut Budget| Patch::jet1_over_pieces(self.s, u, v, budget);
        let Some(Spread { axes: [au, av], .. }) = self.net else {
            return Ok(one(u, v, budget)?);
        };
        let mut hull: Option<Jet1> = None;
        for u in au.home(u) {
            for v in av.home(v) {
                let Some(j) = one(u, v, budget)? else {
                    return Ok(None);
                };
                hull = Some(hull.map_or(j, |h| h.hull(&j)));
            }
        }
        Ok(hull)
    }

    /// The displacement over the box `uv`; `None` where the weight is not proved positive on it.
    ///
    /// Of a net, on one piece in its Bézier form: `d = (sum w B e) / (sum w B)`, the weights
    /// between the net's least and most. Inside the piece `|d| <= off`. A box past the domain
    /// reads the end piece continued: `eps` of its width past it in one direction, the
    /// degree-`p` basis sums to at most `(1 + 2 eps)^p` in magnitude and to 1 in value, so a
    /// part `neg` of it is negative, the weight is at least `w_min - (w_max - w_min) neg`, and
    /// `|d| <= off (1 + 2 w_max neg / W)`. The derivative of the basis sums to at most `2 p / h`
    /// times that of the degree below, `h` the piece's width, so
    /// `|d_u| <= (2 p_u / h_u) w_max sum (off + |d|) / W`. An analytic kind's displacement is its
    /// frame origin's, the same everywhere.
    fn over(&self, [u, v]: [Ivl; 2]) -> Option<Displaced> {
        let off = self.off;
        if off == 0.0 {
            return Some(Displaced {
                at: 0.0,
                rate: [0.0; 2],
            });
        }
        let Some(Spread {
            weights: [least, most],
            axes: [au, av],
        }) = self.net
        else {
            return Some(Displaced {
                at: off,
                rate: [0.0; 2],
            });
        };
        let ((sum_u, rate_u), (sum_v, rate_v)) = (au.over(u)?, av.over(v)?);
        let sum = up(sum_u * sum_v);
        let neg = up(0.5 * (sum - 1.0).max(0.0));
        // `up(0)` is past 0: a box in the domain has no negative part at all.
        let neg = if sum_u == 1.0 && sum_v == 1.0 {
            0.0
        } else {
            neg
        };
        let weight = (least - up(up(most - least) * neg)) * (1.0 - 4.0 * f64::EPSILON);
        if weight.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let at = if neg == 0.0 {
            off
        } else {
            up(off * up(1.0 + up(2.0 * most * neg / weight)))
        };
        let rate = [rate_u, rate_v].map(|r| up(up(r * up(most * sum) / weight) * up(off + at)));
        Some(Displaced { at, rate })
    }
}

impl Axis {
    fn of(kv: &KnotVector, repeats: bool) -> Self {
        let d = kv.domain();
        let narrowest = kv
            .knots()
            .windows(2)
            .filter_map(|w| match w {
                [a, b] if a < b && *a >= d.min() && *b <= d.max() => Some(b - a),
                _ => None,
            })
            .fold(f64::INFINITY, f64::min);
        Self {
            domain: [d.min(), d.max()],
            degree: kv.degree(),
            narrowest,
            repeats,
        }
    }

    fn holds(&self, t: Ivl) -> bool {
        let [lo, hi] = self.domain;
        self.repeats || (lo <= t.lo && t.hi <= hi)
    }

    /// The parts of the domain `t` is read on: itself, or where the net repeats the parts a
    /// whole number of periods brings it to, one either side of the domain's end where it spans it.
    fn home(&self, t: Ivl) -> Vec<Ivl> {
        let [lo, hi] = self.domain;
        if !self.repeats || (lo <= t.lo && t.hi <= hi) {
            return vec![t];
        }
        let period = Ivl::from(hi) - Ivl::from(lo);
        let turns = ((t.lo - lo) / period.mid()).floor();
        let at = t - Ivl::from(turns) * period;
        if !(at.is_finite() && at.hi - at.lo < period.lo) {
            return vec![Ivl::new(lo, hi)];
        }
        // `at` starts in the domain but for the rounding of the move.
        let mut parts = Vec::with_capacity(3);
        for k in [-1.0, 0.0, 1.0] {
            let p = at + Ivl::from(k) * period;
            let (l, h) = (p.lo.max(lo), p.hi.min(hi));
            if l <= h {
                parts.push(Ivl::new(l, h));
            }
        }
        parts
    }

    /// Over `t`, on any piece or the end pieces continued: the most the basis sums to in
    /// magnitude, and `2 p / h` for the narrowest piece.
    fn over(&self, t: Ivl) -> Option<(f64, f64)> {
        let [lo, hi] = self.domain;
        let past = if self.repeats {
            0.0
        } else {
            (lo - t.lo).max(t.hi - hi).max(0.0)
        };
        #[allow(clippy::cast_precision_loss)]
        let p = self.degree as f64;
        let sum = if past == 0.0 {
            1.0
        } else {
            let one = up(1.0 + up(2.0 * round_up(past) / self.narrowest));
            (0..self.degree).fold(1.0, |m, _| up(m * one))
        };
        let rate = up(2.0 * p / self.narrowest);
        (self.narrowest.is_finite() && sum.is_finite() && rate.is_finite()).then_some((sum, rate))
    }
}

#[cfg(test)]
mod tests {
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::NurbsCurve;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::traced::{Ends, Withheld};
    use super::*;

    /// A strip of degree 1 along u with weights `w` and 2 on its two sides, and the same strip
    /// with its control points `off` away along z, the two ways that part them the most.
    fn strips(w: f64, off: [f64; 2]) -> [Surface; 2] {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        [[0.0; 2], off].map(|[a, b]| {
            let points = vec![[0.0, 0.0, a], [0.0, 1.0, a], [1.0, 0.0, b], [1.0, 1.0, b]];
            let points = Net::new(2, 2, points).unwrap();
            let weights = Net::new(2, 2, vec![w, w, 2.0, 2.0]).unwrap();
            NurbsSurface::new(kv(), kv(), points, Some(weights))
                .unwrap()
                .into()
        })
    }

    /// A pcurve inside the net's domain, and one that ends on its side, take the displacement
    /// itself. One continued past it takes more, and that holds what the surfaces stand apart
    /// there, which the displacement alone does not.
    #[test]
    fn a_pcurve_past_the_domain_takes_the_displacement_of_its_own_image() {
        let off = 1e-3;
        let [s, stored] = strips(1.0, [off, -off]);
        let m = Moved::of(&s, off);
        let along = |u0: f64, u1: f64| {
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[u0, 0.5], [u1, 0.5]];
            let n = Curve2::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(kv, points, None).unwrap(),
            ));
            let l = Line2::new(Point2::new(u0, 0.5), Vec2::new(u1 - u0, 0.0)).unwrap();
            [n, Curve2::Line(l)].map(|p| m.along(&p, [0.0, 1.0]))
        };
        assert_eq!(along(0.25, 0.75), [off; 2]);
        assert_eq!(along(0.0, 1.0)[0], off);
        for past in [1.01, 1.1, 1.25] {
            let apart = {
                let q = Point2::new(past, 0.5);
                (s.point(q) - stored.point(q)).length()
            };
            assert!(apart > off, "{past}: {apart}");
            for by in along(0.5, past) {
                assert!(by >= apart && by < 4.0 * apart, "{past}: {by} {apart}");
            }
        }
        // a direction with a period has no end: the seam's far side, and a box across it
        let wrapped = Axis {
            domain: [0.0, 1.0],
            degree: 2,
            narrowest: 0.25,
            repeats: true,
        };
        assert_eq!(wrapped.over(Ivl::new(-0.1, 0.1)).unwrap().0, 1.0);
        let near = |got: Vec<Ivl>, want: &[[f64; 2]]| {
            assert_eq!(got.len(), want.len(), "{got:?}");
            for (g, [l, h]) in got.iter().zip(want) {
                assert!(
                    (g.lo - l).abs() < 1e-14 && (g.hi - h).abs() < 1e-14,
                    "{got:?}"
                );
            }
        };
        near(wrapped.home(Ivl::new(0.2, 0.3)), &[[0.2, 0.3]]);
        near(wrapped.home(Ivl::new(-0.3, -0.2)), &[[0.7, 0.8]]);
        near(wrapped.home(Ivl::new(-0.1, 0.1)), &[[0.0, 0.1], [0.9, 1.0]]);
        near(wrapped.home(Ivl::new(0.9, 1.1)), &[[0.0, 0.1], [0.9, 1.0]]);
        near(wrapped.home(Ivl::new(-0.6, 0.6)), &[[0.0, 1.0]]);
        // the weight runs out before u = 2
        assert_eq!(along(0.5, -1.5)[0], f64::INFINITY);
    }

    /// A stretch reaches from its nearer end that a proved span meets: not from the curve's own
    /// ends, and from none where it is the whole curve.
    #[test]
    fn a_stretch_with_no_proof_is_bound_from_the_proved_span_beside_it() {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.0]).unwrap();
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 2.0, 0.0]];
        let c = Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(kv, points, None).unwrap(),
        ));
        let r = |run: [f64; 2]| from_ends(&c, run, [0.0, 3.0]);
        for (run, want) in [([0.0, 0.5], 0.5), ([2.5, 3.0], 0.5), ([1.25, 2.0], 0.75)] {
            let got = r(run).unwrap();
            assert!(got >= want && got < want + 1e-12, "{run:?}: {got}");
        }
        assert_eq!(r([0.0, 3.0]), None);
    }

    /// A rational pcurve written from points on the net's side, whose first numerator rounds down: the
    /// curve as stored runs past the side, and the bound holds what the surfaces stand apart there.
    #[test]
    fn a_rational_pcurve_is_held_by_its_stored_numerators() {
        let (off, delta) = (1e-3, 1.0 / 16_384.0);
        let far = 274_877_906_944.0 + delta;
        let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
        let net = NurbsSurface::new(
            kv(far, far + 1.0),
            kv(0.0, 1.0),
            Net::new(2, 2, points).unwrap(),
            Some(Net::new(2, 2, vec![1.0, 1.0, 2.0, 2.0]).unwrap()),
        );
        let s: Surface = net.unwrap().into();
        let weights = Some(vec![1.375, 1.0]);
        let p = NurbsCurve::new(kv(0.0, 1.0), vec![[far, 0.0], [far, 1.0]], weights).unwrap();
        // `11/8 far` less its last `3/8 delta`
        let stored = p.weighted_points().unwrap()[0][0];
        assert_eq!(stored, 1.375 * 274_877_906_944.0 + delta);
        // halfway the weight is `19/16`, and the strip's own there is `1 - e`
        let e = 3.0 * delta / 19.0;
        let apart = off * (1.0 + 3.0 * e) / (1.0 - e);
        let by = Moved::of(&s, off).along(&Curve2::Nurbs(std::sync::Arc::new(p)), [0.0, 1.0]);
        assert!(by >= apart && by < 2.0 * off, "{by} {apart}");
    }

    /// A wall along z on a closed outline that turns at its seam from `(1, -1/8)` to `(1, 1/8)`, its
    /// period recorded.
    fn turning_at_its_seam() -> Surface {
        let outline = [
            [0.0, 0.0],
            [1.0, 0.125],
            [0.0, 2.0],
            [-1.0, 0.125],
            [0.0, 0.0],
        ];
        let points = outline
            .iter()
            .flat_map(|&[x, y]| [-1.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
            .into()
    }

    /// The partials over a box across the seam hold those on both its sides, whether the net was moved
    /// off its place or not: past the domain the net repeats, it does not run on.
    #[test]
    fn a_box_across_a_seam_holds_the_partials_of_both_sides() {
        let s = turning_at_its_seam();
        let v = Ivl::new(0.4, 0.6);
        for off in [0.0, 1e-6] {
            let m = Moved::of(&s, off);
            for u in [Ivl::new(3.9, 4.1), Ivl::new(-0.1, 0.1), Ivl::new(7.9, 8.1)] {
                let j = m.firsts([u, v], &mut Budget::unlimited()).unwrap().unwrap();
                for side in [Ivl::new(3.9, 4.0), Ivl::new(0.0, 0.1)] {
                    let mut budget = Budget::unlimited();
                    let one = Patch::jet1_over_pieces(&s, side, v, &mut budget);
                    let one = one.unwrap().unwrap();
                    let h = j.hull(&one);
                    for (h, j) in [(h.p, j.p), (h.su, j.su), (h.sv, j.sv)] {
                        for (h, j) in [(h.x, j.x), (h.y, j.y), (h.z, j.z)] {
                            assert!(h.lo == j.lo && h.hi == j.hi, "{off} {u:?} {side:?}");
                        }
                    }
                }
                assert!(j.su.y.lo <= -0.125 && j.su.y.hi >= 0.125, "{off} {u:?}");
            }
        }
    }

    /// A pair with one net kept a point and moved, the other one a net with a seam that did not
    /// move: the branch across the seam is proved again, either way round.
    #[test]
    fn a_branch_across_an_unmoved_nets_seam_is_restated() {
        let d = Length::from_mm(1e-9);
        let off = 1e-6;
        let wall = turning_at_its_seam();
        let one = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [-2.0, -2.0, 0.0],
            [-2.0, 2.0, 0.0],
            [2.0, -2.0, 0.0],
            [2.0, 2.0, 0.0],
        ];
        let flat = NurbsSurface::new(one(), one(), Net::new(2, 2, points).unwrap(), None);
        let flat: Surface = flat.unwrap().into();
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let at = [[-0.5, 0.0625], [0.0, 0.0], [0.5, 0.0625]];
        let curve = NurbsCurve::new(kv(), at.map(|[x, y]| [x, y, 0.0]).to_vec(), None).unwrap();
        let on_flat = at.map(|[x, y]| [0.25 * x + 0.5, 0.25 * y + 0.5]).to_vec();
        let on_flat = NurbsCurve::new(kv(), on_flat, None).unwrap();
        let on_flat = Curve2::Nurbs(std::sync::Arc::new(on_flat));
        let line = Line2::new(Point2::new(3.5, 0.5), Vec2::new(1.0, 0.0)).unwrap();
        let sides = [(&flat, on_flat, off), (&wall, Curve2::Line(line), 0.0)];
        for order in [[0, 1], [1, 0]] {
            let [a, b] = order.map(|k| &sides[k]);
            let t = Traced {
                branches: vec![Branch {
                    curve: std::sync::Arc::new(curve.clone()),
                    pcurves: [a.1.clone(), b.1.clone()],
                    ends: Ends::Closed,
                    certificate: Certificate {
                        curve: CurveBound::ToIntersection(d),
                        on_surface: [OnSurface::Within(d); 2],
                        away: None,
                        definitions: None,
                        walls: None,
                        read: None,
                        displaced: false,
                        at_cut: false,
                        stretch: None,
                    },
                }],
                ..Traced::default()
            };
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let t = restated(t, [a.0, b.0], [a.2, b.2], budget, &stop).unwrap();
            let c = &t.branches[0].certificate;
            let CurveBound::ToIntersection(to) = c.curve else {
                panic!("{order:?}: {c:?}");
            };
            assert!(to.mm() >= off && to.mm() < 1e-5, "{order:?}: {to:?}");
            for (o, by) in c.on_surface.iter().zip([a.2, b.2]) {
                let OnSurface::Within(l) = o else {
                    panic!("{order:?}: {o:?}");
                };
                assert!(
                    l.mm() >= by + 1e-9 && l.mm() < by + 1.1e-9,
                    "{order:?}: {o:?}"
                );
            }
        }
    }

    /// What a branch of each kind says once its surfaces are known to stand off: a crossing with no
    /// proof and one through a strip that their stored places are why, a touch that it is a touch.
    #[test]
    fn a_displaced_branch_says_why_it_states_no_crossing() {
        let d = Length::from_mm(1e-7);
        let point = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [1.0, 0.0, 0.0]],
            None,
        );
        let uv = || Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let curve = std::sync::Arc::new(point.unwrap());
        let strip = || Some(WallSpans::from(Vec::new()));
        for (bound, walls, to, before, after) in [
            (CurveBound::ToIntersection(d), None, Some(1e-6), None, None),
            (
                CurveBound::ToIntersection(d),
                None,
                None,
                None,
                Some(Withheld::Displaced),
            ),
            (
                CurveBound::ToSurfaces(d),
                strip(),
                None,
                Some(Withheld::Strip),
                Some(Withheld::Displaced),
            ),
            (CurveBound::ToSurfaces(d), None, None, None, None),
        ] {
            let mut b = Branch {
                curve: curve.clone(),
                pcurves: [uv(), uv()],
                ends: Ends::Closed,
                certificate: Certificate {
                    curve: bound,
                    on_surface: [OnSurface::Within(d); 2],
                    away: None,
                    definitions: None,
                    walls,
                    read: None,
                    displaced: false,
                    at_cut: false,
                    stretch: None,
                },
            };
            let contact = b.contact();
            assert_eq!(b.withheld(), before);
            b.certificate = carried(&b.certificate, [1e-6; 2], [1e-6; 2], to);
            assert_eq!(b.withheld(), after);
            assert_eq!(b.contact(), contact);
        }
    }
}
