// Written for solidcorex. Apache-2.0.
//! The strip of a support from the root to the toe, proved on its face over the bead's spans
//! (none: the whole joint), for a joint between faces (the pin's `FootBlend::strip_off_face`,
//! `strip_cover`, `StripCover` and `strip_not_proved`, #15130): the toes at the check
//! stations are read at those stations only, and an edge of the face may cross the strip
//! between them (a hole or a pocket under the bead).
//!
//! The band is the points `P` of the station planes `(P − e(t))·e′(t) = 0`, `t` over the
//! spans, less [`strip_margin`] (`η`, along the joint) from each span's ends (none on a
//! ring, the whole of a closed joint, nor where two spans meet across its seam), and
//! `|P − e(t)|` from `η` to `z − η`: the strip less a margin of the bead's fit at the root,
//! at the toe and at the ends, where the face may end (its own edge on the root, its side at
//! a square end) or the toe lie on its boundary. Two parts:
//!
//! - one point of each span's band is on the face: the foot at half the leg at the span's
//!   middle;
//! - no edge of the face's boundary (a seam, used twice by the face, is not its boundary; a
//!   collapsed edge neither) has a point in the band: each edge's span and each of the
//!   joint's pieces between its breaks are paired, and each pair cleared in intervals, else
//!   the longer of the two halved. A pair is cleared where every point of the edge's piece
//!   is farther than `z − η` (the band's far side) from the joint's piece, or in no station plane of it (`(c −
//!   e)·e′` keeps its sign), or the joint's piece is in an end's margin; else where the
//!   station's parameter `t*(τ)` of each point `c(τ)` of the edge's piece is the only root in
//!   the joint's piece (interval Newton on `g = (c − e)·e′`, `g_t = (c − e)·e″ − |e′|²` of
//!   one sign, its image inside the piece) and, by the mean value form about the piece's
//!   middle, `w = c(τ) − e(t*(τ))` with `w′ = c′ − e′ (c′·e′)/(|e′|² − w·e″)`, the point is
//!   nearer the root than `η`, farther than `z − η`, or (a plane support, whose strip is the
//!   ray along the side) on the side away from the face's, `w·s (n × e′) < 0`, or (a curved
//!   support) outside every box of the strip's enclosure over the stations `t*` reaches, the
//!   edge's points widened by the edge's and the face's accuracies ([`StripCover`]); or `t*`
//!   is in an end's margin. A pair is off where a point of the edge's piece is proved in the
//!   band.
//!
//! The band's points on the strip are one connected piece (one point at each `t` and
//! distance, [`Joint::prove_chain`]), on the face's surface: with no boundary in it and one
//! point on the face, all of it is on the face. On a curved support whose strip is not
//! enclosed (a piece's chain not proved, or the cover past [`STRIP_COVER_PIECES`]), an edge
//! of the face in the band but off the strip is not cleared: conservative.
//!
//! Differences from the pin: the curves are enclosed natively
//! ([`scx_curve::Curve::enclose_derivs_over`], not about the edge piece's middle, which
//! changes the rounding only); a support the proof cannot enclose (a procedural surface)
//! has no cover, so the pin's `StripCover::widen` (a procedural blend's net's bound) has no
//! use here: the stations a cover is asked over are widened by the edge's pad alone
//! ([`StripRoots::widened`]). The first test clears a pair whose points are all farther than
//! `z − η` from the joint's piece, not the pin's `z` (row PF1845): either bound proves the
//! pair out of the band, and with the pin's an edge at exactly the leg (a toe on the face's
//! edge, a web as high as the leg tried) is never cleared where an edge piece's stations
//! touch a joint piece's end: the two are halved in step, the stations' image never fits the
//! widened piece, and the pair is halved down to rounding, the strip left not proved.

use scx_brep::op::Cx;
use scx_brep::{EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{LegLaw, PROOF_HALVINGS, Toe};
use crate::error::{BeadDefect, BeadError, BeadUnsupported};
use crate::foot::{FIT, Joint, Support, breaks, normal_at};

/// The most pairs of a boundary edge's piece and a piece of the joint
/// [`Joint::strip_off_face`] looks at for one face before it stops, the strip not proved
/// (the pin's `STRIP_PAIRS`): far past what a face's edges take, halved from their spans.
const STRIP_PAIRS: usize = 1 << 18;

/// The most stations and pieces [`Joint::strip_cover`] makes and proves for one strip before
/// it gives up enclosing it (the pin's `STRIP_COVER_PIECES`); the strip is then not enclosed
/// and no pair is cleared by it.
const STRIP_COVER_PIECES: usize = 1 << 14;

/// The margin of the strip's proof (the pin's `strip_margin`): the bead's fit ([`FIT`]), or
/// an eighth of the leg where that is less (so the band is never empty).
pub(in crate::foot) fn strip_margin(z: f64) -> f64 {
    FIT.min(0.125 * z)
}

/// The least `|v|` over an enclosure `v` (each component's least magnitude), rounded down by
/// four ulps (the pin's `ivl_least`).
fn ivl_least(v: Vec3<Ivl>) -> f64 {
    let m = [v.x.mig(), v.y.mig(), v.z.mig()];
    m.iter().map(|c| c * c).sum::<f64>().sqrt() * (1.0 - 4.0 * f64::EPSILON)
}

/// `[a, b]` cut at `curve`'s breaks inside it ([`breaks`]): the pieces the proof starts from.
fn pieces(curve: &Curve, a: f64, b: f64) -> Vec<[f64; 2]> {
    breaks(curve, a, b)
        .windows(2)
        .filter_map(|w| match *w {
            [p, q] if q > p => Some([p, q]),
            _ => None,
        })
        .collect()
}

/// The strip of a support over the whole joint, enclosed (the pin's `StripCover`): boxes of
/// space, each with the piece of the joint it holds the strip's points over (`[t0, t1]`),
/// from the chains from the root to the toe ([`Joint::prove_chain`]); together they hold
/// every point of the strip at every station, from the root (the points nearer it than the
/// chain's first box, in a ball about the joint) to the toe.
#[derive(Debug, Default)]
pub(in crate::foot) struct StripCover {
    pub(super) boxes: Vec<([f64; 2], Vec3<Ivl>)>,
    /// Where asked for, the boxes as [`Joint::branch_clear`] reads them, from the distance
    /// `near` from the root to the toe.
    pub(in crate::foot) rays: Option<Vec<Ray>>,
    /// Where the chain starts: of the points nearer the root than this no more is proved, so
    /// no ray stands for them.
    pub(in crate::foot) near: f64,
    /// How often each of the chain's steps up the leg is cut in two before it is tried.
    pub(super) halved: usize,
}

/// One of a [`StripCover`]'s boxes about the joint's point in the station's plane.
#[derive(Debug, Clone, Copy)]
pub(in crate::foot) struct Ray {
    /// The points' distances from the root.
    pub(in crate::foot) rho: [f64; 2],
    /// The points less the joint's.
    pub(in crate::foot) w: Vec3<Ivl>,
    /// The section's direction there, away from the root along the face: the support's side
    /// times `n × e′`, `n = S_u × S_v`, not a unit vector.
    pub(in crate::foot) out: Vec3<Ivl>,
    /// The curvature there of the section by the station's plane (not the surface's normal
    /// curvature along it, which is smaller by the sine between the two normals), positive
    /// where it bends towards `n`.
    pub(in crate::foot) bend: Ivl,
}

impl Ray {
    /// The box of `sup`'s parameters `at`, whose points are `w` from the joint's at the
    /// distances `rho`, `d` the joint's derivative over the piece. With `n × d = a S_u + b
    /// S_v`, `a = -S_v·d` and `b = S_u·d`, the second derivatives at `(a, b)` along `n` are
    /// `f`, and the section's own normal in the plane is `n`'s part square to `d`: its
    /// curvature is `f |d| / |n × d|³`.
    pub(super) fn over(
        sup: &Support<'_>,
        at: [Ivl; 2],
        rho: [f64; 2],
        w: Vec3<Ivl>,
        d: Vec3<Ivl>,
    ) -> Option<Self> {
        let [u, v] = at;
        let j = super::jet2(sup, u, v)?;
        let n = j.su.cross(j.sv);
        let out = n.cross(d);
        let (a, b) = (j.sv.dot(d) * Ivl::from(-1.0), j.su.dot(d));
        let form =
            a * a * j.suu.dot(n) + Ivl::from(2.0) * a * b * j.suv.dot(n) + b * b * j.svv.dot(n);
        Some(Self {
            rho,
            w,
            out: out * Ivl::from(sup.side),
            bend: form * d.dot(d).sqrt() / (out.dot(out) * out.dot(out).sqrt()),
        })
    }
}

impl StripCover {
    /// An empty cover that asks for the rays, each step up the leg cut in two `halved` times.
    pub(in crate::foot) fn with_rays(halved: usize) -> Self {
        Self {
            rays: Some(Vec::new()),
            halved,
            ..Self::default()
        }
    }

    /// The least curvature of the section where it bends away from the side `towards` (a sign)
    /// of the support's normal, or not at all, in every ray (not nearer the root than
    /// [`Self::near`]), and turns by less than half a
    /// turn in all: every ray's direction within a right angle of one direction. `None` where
    /// that is not shown.
    pub(in crate::foot) fn bends_away(&self, towards: f64) -> Option<f64> {
        let rays = self.rays.as_ref()?;
        let (first, last) = (rays.first()?, rays.last()?);
        let one = |v: Vec3<Ivl>| {
            let v = Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
            v.normalized().map(scx_num::vector3d::UnitVec3::as_vec)
        };
        let middle = one(first.out)? + one(last.out)?;
        let middle = Vec3::new(
            Ivl::from(middle.x),
            Ivl::from(middle.y),
            Ivl::from(middle.z),
        );
        rays.iter().try_fold(f64::INFINITY, |least, ray| {
            let away = ray.bend * Ivl::from(-towards);
            let onward = ray.out.dot(middle).lo > 0.0;
            (onward && away.lo >= 0.0).then(|| least.min(away.lo))
        })
    }

    /// Whether points `p`, each within `pad` of an edge's curve (the edge's and the face's
    /// accuracies), lie outside every box over the stations `ts`, the points taken that far
    /// farther about them. Not where no box is over `ts`: a gap clears nothing. One box over
    /// `ts` is enough to ask, because the boxes cover the whole joint. Not for a pad that is
    /// not finite and non-negative.
    fn clears(&self, p: Vec3<Ivl>, ts: Ivl, pad: f64) -> bool {
        if !(pad.is_finite() && pad >= 0.0) {
            return false;
        }
        let grow = Ivl::new(-pad, pad);
        let p = Vec3::new(p.x + grow, p.y + grow, p.z + grow);
        let apart = |a: Ivl, b: Ivl| a.hi < b.lo || b.hi < a.lo;
        let mut over = false;
        for (_, b) in self
            .boxes
            .iter()
            .filter(|([t0, t1], _)| *t0 <= ts.hi && ts.lo <= *t1)
        {
            over = true;
            if !(apart(b.x, p.x) || apart(b.y, p.y) || apart(b.z, p.z)) {
                return false;
            }
        }
        over
    }
}

/// The stations of an edge's piece's points in [`Joint::strip_off_face`] (the pin's
/// `StripRoots`): `ts` holds each point's one root of `g = (c − e)·e′` in the joint's piece
/// `piece`, where `g_t` lies in `gt` (one sign) and `|e′|` is at most `speed`.
#[derive(Debug, Clone, Copy)]
struct StripRoots {
    ts: Ivl,
    piece: [f64; 2],
    gt: Ivl,
    speed: f64,
}

impl StripRoots {
    /// The stations in the piece of the points within `pad` of the edge's (the pin's
    /// `StripRoots::widened`): `g` moves by at most `pad |e′|` with the point, and `|g|`
    /// grows at least `|g_t|` per unit of `t` away from the roots, so no root lies farther
    /// than `pad |e′| / |g_t|` from `ts`, rounded outward, within the piece. `None` where
    /// that bound is not finite.
    fn widened(self, pad: f64) -> Option<Ivl> {
        let shift = pad * self.speed / self.gt.mig() * (1.0 + 8.0 * f64::EPSILON);
        if !(shift.is_finite() && shift >= 0.0) {
            return None;
        }
        let t = self.ts + Ivl::new(-shift, shift);
        let [a, b] = self.piece;
        Some(Ivl::new(t.lo.max(a), t.hi.min(b)))
    }
}

/// What [`Joint::strip_off_face`] proved of a support's strip (the pin's `Strip`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(in crate::foot) enum Strip {
    /// On the face over the spans.
    Held,
    /// Off the face: the point found (a point of the face's boundary proved in the strip,
    /// or the strip's anchor off the face).
    Off(Point3),
    /// Not proved either way within [`STRIP_PAIRS`] pairs or down to rounding: the point of
    /// the face's boundary where the proof stopped.
    Unproved(Point3),
}

/// Which loops of a support's face (and of the faces its toe runs on onto past a split)
/// [`Joint::strip_off_face`] proves the strip clear of (the pin's `Rims`, #29090).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::foot) enum Rims {
    /// Every loop but the faces' holes ([`crate::onward::hole_loops`]): the bead is built
    /// over a hole under its toe.
    NotHoles,
    /// The faces' holes only: whether a toe's strip lies over one ([`Joint::strips_over_holes`]).
    /// The strip's own point on the face decides nothing then.
    HolesOnly,
}

/// What one pair of an edge's piece and a joint's piece came to (the pin's `StripPair`).
enum StripPair {
    /// No point of the edge's piece is in the strip's band from the joint's piece.
    Clear,
    /// A point of the edge's piece is proved in the band: the face's boundary crosses it.
    Off,
    /// Neither, yet: halve.
    Split,
}

/// What a support's pairs read, the same for every pair: the leg, the margin, the spans'
/// ends' margin in the joint's parameter (none on a ring, nor at the seam where two spans
/// meet across it), a plane support's side, and the strip's cover (made the first time a
/// pair needs it).
struct Band {
    i: usize,
    z: f64,
    eta: f64,
    margin: f64,
    /// The span is the whole of a closed joint: no ends.
    ring: bool,
    /// The spans meet across a closed joint's seam: no end at the joint's start and end
    /// ([`Joint::meets_across_seam`]), the joint's range `lo`, `hi` and the gap they are
    /// matched to.
    seam: Option<[f64; 3]>,
    across: Option<Vec3<Ivl>>,
    /// Whether the cover was asked for yet, and what it came to.
    asked: bool,
    cover: Option<StripCover>,
}

impl Band {
    /// The margins at span `[a, b]`'s start and end (the pin's `margins`): none on a ring,
    /// none at an end on the seam the spans meet across.
    fn margins(&self, [a, b]: [f64; 2]) -> [f64; 2] {
        if self.ring {
            return [0.0; 2];
        }
        let on = |x: f64, at: f64, gap: f64| (x - at).abs() <= gap;
        match self.seam {
            Some([lo, hi, gap]) => [
                if on(a, lo, gap) { 0.0 } else { self.margin },
                if on(b, hi, gap) { 0.0 } else { self.margin },
            ],
            None => [self.margin; 2],
        }
    }

    /// Whether `t` is in an end's margin of `span`.
    fn in_margin(&self, t: Ivl, span: [f64; 2]) -> bool {
        let [ms, me] = self.margins(span);
        (ms > 0.0 && t.hi <= span[0] + ms) || (me > 0.0 && t.lo >= span[1] - me)
    }

    /// Whether `t` is clear of both of `span`'s ends' margins.
    fn inside(&self, t: Ivl, span: [f64; 2]) -> bool {
        let [ms, me] = self.margins(span);
        (ms <= 0.0 || t.lo > span[0] + ms) && (me <= 0.0 || t.hi < span[1] - me)
    }
}

impl Joint<'_> {
    /// Whether the strip of support `i` at its leg, from the root to the toe over the spans
    /// `within` (the joint's parameters; none: the whole joint), lies on its face:
    /// [`Strip::Held`] where it is **proved** to, [`Strip::Off`] at a point where it is proved
    /// not to, [`Strip::Unproved`] where the proof stopped (past [`STRIP_PAIRS`] pairs, or a
    /// piece halved down to rounding). The module docs give the proof. `rims` says which
    /// loops of the faces are proved clear of the strip: all but their holes (a bead is built
    /// over a hole under its toe, #29090), or only the holes ([`Rims::HolesOnly`], where the
    /// strip's own point decides nothing).
    ///
    /// # Errors
    ///
    /// Budget and stop; a defect for a support or face the joint does not have.
    pub(in crate::foot) fn strip_off_face(
        &self,
        i: usize,
        within: &[[f64; 2]],
        rims: Rims,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Strip, BeadError> {
        let missing = || BeadError::Defect(BeadDefect::Station);
        let sup = self.supports.get(i).ok_or_else(missing)?;
        let face = sup.body.face(sup.face).ok_or_else(missing)?;
        let zone = cx.doc.resolution().zone().mm();
        let z = sup.leg;
        let eta = strip_margin(z);
        let (lo, hi) = (self.lo, self.hi);
        let whole = [[lo, hi]];
        let spans: &[[f64; 2]] = if within.is_empty() { &whole } else { within };
        // one point of each span's band on the face: the foot at half the leg at its middle
        let mut root_uv = None;
        for &[a, b] in spans {
            let mid = 0.5 * (a + b);
            let Some((root, tangent)) = self.root_at(mid) else {
                return Ok(Strip::Unproved(self.curve.point(mid)));
            };
            match self.foot(i, root, tangent, 0.5 * z, None, budget, cx)? {
                Ok((p, uv, r)) => {
                    // over the holes' rims only, the strip's own point decides nothing
                    if rims == Rims::NotHoles && Self::toe_off_any(sup, uv, p, budget, cx)? {
                        return Ok(Strip::Off(p));
                    }
                    root_uv = root_uv.or(Some(r));
                }
                Err(_) => return Ok(Strip::Off(root)),
            }
        }
        let Some(root_uv) = root_uv else {
            return Err(BeadError::Defect(BeadDefect::Station));
        };
        // a plane support's side, `s (n × e′)` as `n` times the side: its strip is the ray
        // along it
        let across = match sup.surface {
            Surface::Plane(_) => normal_at(sup.surface, root_uv).map(|n| {
                let n = n * sup.side;
                Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z))
            }),
            _ => None,
        };
        // each span's pieces, with the span
        let joint_pieces: Vec<([f64; 2], [f64; 2])> = spans
            .iter()
            .flat_map(|&[a, b]| {
                pieces(self.curve, a, b)
                    .into_iter()
                    .map(move |p| (p, [a, b]))
            })
            .collect();
        // the spans' ends' margins, in the joint's parameter: `η` over the joint's top speed
        let [d] = self.curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
        let speed = d.norm().hi;
        let margin = if speed.is_finite() && speed > 0.0 {
            eta / speed
        } else {
            0.0
        };
        let ring = spans.len() == 1 && spans.first().is_some_and(|&s| self.is_ring(s));
        let seam = self
            .meets_across_seam(spans)
            .then_some([lo, hi, self.gap()]);
        // the boundary edges of the face and of the faces it runs on onto past a split
        // ([`Joint::onward_of`], #27211), each with how many uses it has in their loops: an
        // edge between two of them has two, as a seam has, and is inside the strip's face.
        // Each face's holes ([`Joint::holes_of`], #29090) are left out, or are all that is
        // read ([`Rims`])
        let onward = Self::onward_of(sup, budget, cx)?;
        let own = Self::holes_of(sup, budget, cx)?;
        let faces: Vec<_> = core::iter::once((face, own))
            .chain(
                onward
                    .iter()
                    .filter_map(|(g, holes)| Some((sup.body.face(*g)?, holes.as_slice()))),
            )
            .collect();
        let mut edges: Vec<(EdgeId, usize)> = Vec::new();
        let read = |l: &scx_brep::Loop<'_>, holes: &[usize]| {
            holes.contains(&l.index()) == (rims == Rims::HolesOnly)
        };
        for u in faces.iter().flat_map(|(f, holes)| {
            f.loops()
                .filter(move |l| read(l, holes))
                .flat_map(scx_brep::Loop::uses)
        }) {
            let e = u.edge().id();
            match edges.iter_mut().find(|(f, _)| *f == e) {
                Some((_, uses)) => *uses += 1,
                None => edges.push((e, 1)),
            }
        }
        let face_pad = faces
            .iter()
            .map(|(f, _)| f.accuracy().map_or(zone, |a| a.length().mm().max(zone)))
            .fold(zone, f64::max);
        let mut band = Band {
            i,
            z,
            eta,
            margin,
            ring,
            seam,
            across,
            asked: false,
            cover: None,
        };
        let mut pairs = 0_usize;
        for (e, uses) in edges {
            // a seam: the face on both sides of it
            if uses > 1 {
                continue;
            }
            let Some(edge) = sup.body.edge(e) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // the edge is on the face's surface only to the edge's and the face's accuracies:
            // its points are taken that far about its curve against the strip's enclosure
            let pad = edge
                .accuracy()
                .map_or(zone, |a| a.acc.length().mm().max(zone))
                + face_pad;
            for span in pieces(curve, interval.min(), interval.max()) {
                // this edge span's pairs with the joint's pieces, only within what is left of
                // the pairs: an edge and a joint of many spans would otherwise take their
                // product in memory first
                let [a, b] = span;
                if joint_pieces.len() > STRIP_PAIRS.saturating_sub(pairs) {
                    return Ok(Strip::Unproved(curve.point(0.5 * (a + b))));
                }
                let mut work: Vec<([f64; 2], [f64; 2], [f64; 2])> = joint_pieces
                    .iter()
                    .map(|&(jp, whole)| (span, jp, whole))
                    .collect();
                while let Some((ep, jp, whole)) = work.pop() {
                    cx.stop.check()?;
                    pairs += 1;
                    let [ua, ub] = ep;
                    let [ta, tb] = jp;
                    let here = curve.point(0.5 * (ua + ub));
                    if pairs > STRIP_PAIRS {
                        return Ok(Strip::Unproved(here));
                    }
                    match self.strip_pair(&mut band, curve, pad, ep, jp, whole, budget, cx)? {
                        StripPair::Clear => {}
                        StripPair::Off => return Ok(Strip::Off(here)),
                        StripPair::Split => {
                            // the longer piece halved, each piece's size by the polygon through
                            // its ends and middle (a closed piece's chord is nothing); pieces
                            // down to rounding are not proved
                            let size = |c: &Curve, a: f64, b: f64| {
                                let (p, m, q) = (c.point(a), c.point(0.5 * (a + b)), c.point(b));
                                p.distance(m) + m.distance(q)
                            };
                            let tiny =
                                |a: f64, b: f64| b - a <= 1e-12 * (1.0 + a.abs().max(b.abs()));
                            if size(curve, ua, ub) >= size(self.curve, ta, tb) {
                                if tiny(ua, ub) {
                                    return Ok(Strip::Unproved(here));
                                }
                                let m = 0.5 * (ua + ub);
                                work.push(([ua, m], jp, whole));
                                work.push(([m, ub], jp, whole));
                            } else {
                                if tiny(ta, tb) {
                                    return Ok(Strip::Unproved(here));
                                }
                                let m = 0.5 * (ta + tb);
                                work.push((ep, [ta, m], whole));
                                work.push((ep, [m, tb], whole));
                            }
                        }
                    }
                }
            }
        }
        Ok(Strip::Held)
    }

    /// One pair of the edge `curve`'s piece `ep` and the joint's piece `jp` of the span
    /// `span` (the pin's `pair` in `strip_off_face`; the module docs say when it is cleared
    /// or off).
    #[allow(clippy::too_many_arguments)]
    fn strip_pair(
        &self,
        band: &mut Band,
        curve: &Curve,
        pad: f64,
        ep: [f64; 2],
        jp: [f64; 2],
        span: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<StripPair, BeadError> {
        let [ta, tb] = jp;
        let [ua, ub] = ep;
        let (z, eta) = (band.z, band.eta);
        let um = 0.5 * (ua + ub);
        let over = curve.enclose_derivs_over::<1>(Ivl::new(ua, ub));
        let along = self.curve.enclose_derivs_over::<1>(Ivl::new(ta, tb));
        let (c, [c1]) = (over.point.to_vec(), over.d);
        let (j, [d]) = (along.point.to_vec(), along.d);
        let w = c - j;
        // farther than the band's far side `z − η` (not the pin's `z`, PF1845: module docs)
        if ivl_least(w) > z - eta || w.norm().hi < eta || band.in_margin(Ivl::new(ta, tb), span) {
            return Ok(StripPair::Clear);
        }
        let g = w.dot(d);
        if g.lo > 0.0 || g.hi < 0.0 {
            return Ok(StripPair::Clear);
        }
        let one_sign = |x: Ivl| x.lo > 0.0 || x.hi < 0.0;
        // interval Newton on g in t about the joint's piece's middle, for every τ: on the
        // piece, then on it widened by half on each side (within the span: a station outside
        // it is not in its band), for a root next to the piece's end; the roots in the wider
        // piece hold those in it
        let width = tb - ta;
        let wide = [
            (ta - 0.5 * width).max(span[0]),
            (tb + 0.5 * width).min(span[1]),
        ];
        let mut found = None;
        // the roots in the piece where the image did not fit inside it
        let mut roots = None;
        for [sa, sb] in [jp, wide] {
            let over_t = self.curve.enclose_derivs_over::<2>(Ivl::new(sa, sb));
            let (js, [ds, dds]) = (over_t.point.to_vec(), over_t.d);
            let gt = (c - js).dot(dds) - ds.dot(ds);
            if !one_sign(gt) {
                continue;
            }
            let sm = 0.5 * (sa + sb);
            let at = self.curve.enclose_derivs_over::<1>(Ivl::from(sm));
            let (jm, [dm]) = (at.point.to_vec(), at.d);
            let n = Ivl::from(sm) - (c - jm).dot(dm) / gt;
            let ts = Ivl::new(n.lo.max(sa), n.hi.min(sb));
            // no root in the piece, or all of them in an end's margin
            if ts.lo > ts.hi || ts.lo.is_nan() || ts.hi.is_nan() || band.in_margin(ts, span) {
                return Ok(StripPair::Clear);
            }
            roots = Some(StripRoots {
                ts,
                piece: [sa, sb],
                gt,
                speed: ds.norm().hi,
            });
            // a root for every τ of the piece, the only one: the image inside it
            if n.lo > sa && n.hi < sb {
                found = Some((sm, gt, jm, dm, ts));
                break;
            }
        }
        let Some((tm, gt, jm, dm, ts)) = found else {
            // where the roots are not proved one per point (a root at the piece's end, as at
            // a closed joint's seam), the edge's points may still lie outside the strip's
            // enclosure over every station they can have
            if band.across.is_none()
                && let Some(roots) = roots
                && self.outside_strip(band, c, roots, pad, budget, cx)?
            {
                return Ok(StripPair::Clear);
            }
            return Ok(StripPair::Split);
        };
        // at the roots: w about the edge's piece's middle, its rate along the edge
        let cm = curve.enclose_derivs_over::<0>(Ivl::from(um)).point.to_vec();
        let nm = Ivl::from(tm) - (cm - jm).dot(dm) / gt;
        let tsm = Ivl::new(nm.lo.max(ts.lo), nm.hi.min(ts.hi));
        // (every point of the piece has its root in `ts`, the middle's too: empty only past
        // rounding, halved as any pair not decided)
        if tsm.lo > tsm.hi || tsm.lo.is_nan() || tsm.hi.is_nan() {
            return Ok(StripPair::Split);
        }
        let jr = self.curve.enclose_derivs_over::<0>(tsm).point.to_vec();
        let at_roots = self.curve.enclose_derivs_over::<2>(ts);
        let (js, [ds, dds]) = (at_roots.point.to_vec(), at_roots.d);
        let gts = (c - js).dot(dds) - ds.dot(ds);
        if !one_sign(gts) {
            return Ok(StripPair::Split);
        }
        let rate = c1.dot(ds) / (Ivl::from(0.0) - gts);
        let wc = (cm - jr) + (c1 - ds * rate) * (Ivl::new(ua, ub) - Ivl::from(um));
        let (least, most) = (ivl_least(wc), wc.norm().hi);
        if most < eta || least > z - eta {
            return Ok(StripPair::Clear);
        }
        let sigma = band.across.map(|n| wc.dot(n.cross(ds)));
        if sigma.is_some_and(|s| s.hi < 0.0) {
            return Ok(StripPair::Clear);
        }
        // a curved support: the edge's points outside the strip's enclosure at their
        // stations are not on it (on the other side of the root, or another sheet)
        if band.across.is_none()
            && let Some(roots) = roots
            && self.outside_strip(band, c, roots, pad, budget, cx)?
        {
            return Ok(StripPair::Clear);
        }
        let inside = band.inside(ts, span);
        if least > eta && most < z - eta && inside && sigma.is_none_or(|s| s.lo > 0.0) {
            return Ok(StripPair::Off);
        }
        Ok(StripPair::Split)
    }

    /// Whether the edge's points `p`, each within `pad` of the edge's curve, lie outside the
    /// strip's enclosure over every station they can have ([`StripCover::clears`] over
    /// `roots` widened by the pad, [`StripRoots::widened`]), the cover made the first time
    /// it is asked ([`Joint::strip_cover`]).
    fn outside_strip(
        &self,
        band: &mut Band,
        p: Vec3<Ivl>,
        roots: StripRoots,
        pad: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        if !band.asked {
            band.asked = true;
            band.cover = self.strip_cover(band.i, budget, cx)?;
        }
        let Some(ts) = roots.widened(pad) else {
            return Ok(false);
        };
        Ok(band.cover.as_ref().is_some_and(|c| c.clears(p, ts, pad)))
    }

    /// Support `i`'s strip at its leg over the whole joint, enclosed ([`StripCover`]; the
    /// pin's `strip_cover`): its toes at the check stations over the whole joint, the pieces
    /// between them as [`Joint::side_work`] cuts them, and over each piece the foot proved
    /// ([`Joint::prove_piece`]) and the chain from the root to it ([`Joint::prove_chain`]),
    /// its boxes kept, a piece not proved halved at most [`PROOF_HALVINGS`] times. `None`
    /// where the leg is not positive and finite, a toe is not made, a piece stays unproved,
    /// or the stations and pieces pass [`STRIP_COVER_PIECES`]: the strip is then not enclosed
    /// (and no point is cleared by it).
    ///
    /// # Errors
    ///
    /// Budget and stop.
    fn strip_cover(
        &self,
        i: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<StripCover>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(None);
        };
        let z = sup.leg;
        if !(z.is_finite() && z > 0.0) {
            return Ok(None);
        }
        let mut solved: Vec<Toe> = Vec::new();
        for t in self.check_stations(&[[self.lo, self.hi]]) {
            match self.side_toe(i, t, z, solved.last(), budget, cx)? {
                Ok(s) => solved.push(s),
                Err(_) => return Ok(None),
            }
        }
        let law = LegLaw::whole(self.legs());
        let Ok((work, stations)) = self.side_work(i, law, &solved, budget, cx)? else {
            return Ok(None);
        };
        // the cover's pieces are each stretch's cut (the pin's `strip_cover` cuts its own):
        // a stretch the side's proof tries whole ([`super::LONG_PIECE`]) is cut here
        let mut cut = Vec::with_capacity(work.len());
        for (a, b, depth) in work.into_iter().rev() {
            if depth != super::LONG_PIECE {
                cut.push((a, b, depth));
                continue;
            }
            let Ok(pieces) = self.cut_stretch(i, law, a, b, budget, cx)? else {
                return Ok(None);
            };
            cut.extend(pieces);
        }
        cut.reverse();
        let mut work = cut;
        let mut made = stations + work.len();
        if made > STRIP_COVER_PIECES {
            return Ok(None);
        }
        let mut cover = StripCover::default();
        while let Some((a, b, depth)) = work.pop() {
            cx.stop.check()?;
            made += 1;
            if made > STRIP_COVER_PIECES {
                return Ok(None);
            }
            let chained = match self.prove_piece(i, &a, &b, Ivl::from(z)) {
                Some(path) => self
                    .prove_chain(i, &a, &b, z, &path, Some(&mut cover), budget, cx)?
                    .is_some(),
                None => false,
            };
            if chained {
                continue;
            }
            if depth >= PROOF_HALVINGS {
                return Ok(None);
            }
            let m = 0.5 * (a.t + b.t);
            let Ok(mid) = self.side_toe(i, m, z, Some(&a), budget, cx)? else {
                return Ok(None);
            };
            work.push((mid, b, depth + 1));
            work.push((a, mid, depth + 1));
        }
        Ok(Some(cover))
    }

    /// The refusal of support `i`'s strip as not proved at `at` (the pin's
    /// `strip_not_proved`, `WeldGap::StripNotProved`).
    pub(in crate::foot) fn strip_not_proved(&self, i: usize, at: Point3) -> BeadError {
        let face = self.supports.get(i).map(|s| s.face);
        match face {
            Some(face) => BeadError::Unsupported(BeadUnsupported::StripNotProved { face, at }),
            None => BeadError::Defect(BeadDefect::Station),
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_num::interval::Ivl;
    use scx_num::vector3d::Vec3;

    use super::{Band, StripCover, StripRoots};

    /// A band with margin 0.1 on a joint over `[0, 1]`.
    fn band(ring: bool, seam: bool) -> Band {
        Band {
            i: 0,
            z: 1.0,
            eta: 0.01,
            margin: 0.1,
            ring,
            seam: seam.then_some([0.0, 1.0, 1e-12]),
            across: None,
            asked: false,
            cover: None,
        }
    }

    /// The spans' ends' margins (the pin's `margins` in `strip_off_face`): each span's own
    /// at both ends on an open joint; none on a ring; none at the joint's start and end where
    /// two spans meet across a closed joint's seam, the margins between them kept.
    #[test]
    fn a_span_s_margins_are_at_its_own_ends_less_a_ring_s_and_the_seam_s() {
        let open = band(false, false);
        let span = [0.2, 0.6];
        assert_eq!(open.margins(span), [0.1, 0.1]);
        // stations of [0.2, 0.6] all within an end's margin are in it; reaching past it, not
        assert!(open.in_margin(Ivl::new(0.22, 0.29), span));
        assert!(!open.in_margin(Ivl::new(0.22, 0.31), span));
        assert!(open.in_margin(Ivl::new(0.51, 0.58), span));
        assert!(open.inside(Ivl::new(0.31, 0.49), span));
        assert!(!open.inside(Ivl::new(0.25, 0.31), span));
        let ring = band(true, false);
        assert_eq!(ring.margins([0.0, 1.0]), [0.0, 0.0]);
        assert!(!ring.in_margin(Ivl::new(0.0, 0.01), [0.0, 1.0]));
        assert!(ring.inside(Ivl::new(0.0, 0.01), [0.0, 1.0]));
        let seam = band(false, true);
        assert_eq!(seam.margins([0.0, 0.3]), [0.0, 0.1]);
        assert_eq!(seam.margins([0.6, 1.0]), [0.1, 0.0]);
        assert!(!seam.in_margin(Ivl::new(0.95, 1.0), [0.6, 1.0]));
        assert!(seam.in_margin(Ivl::new(0.6, 0.65), [0.6, 1.0]));
    }

    /// Pin `a_point_within_the_pad_of_the_next_station_s_box_is_not_cleared`: the stations a
    /// strip's enclosure is asked over are the point's own widened by as far as the pad moves
    /// them ([`StripRoots::widened`]). Two boxes along x over the stations 0 to 1 and 1 to 2,
    /// a gap between them; the joint `e(t) = (t, 0, 0)` (`g = x − t`, `g_t = −1`, `|e′| = 1`);
    /// the point at x = 0.9995, its station 0.9995, the pad 0.001: within the pad of the
    /// second box only. Asked over its own station alone it would be cleared.
    #[test]
    fn a_point_within_the_pad_of_the_next_stations_box_is_not_cleared() {
        let span = |x0: f64, x1: f64| {
            Vec3::new(Ivl::new(x0, x1), Ivl::new(-1.0, 1.0), Ivl::new(-1.0, 1.0))
        };
        let cover = StripCover {
            boxes: vec![([0.0, 1.0], span(0.0, 0.998)), ([1.0, 2.0], span(1.0, 2.0))],
            ..StripCover::default()
        };
        let p = Vec3::new(Ivl::from(0.9995), Ivl::from(0.0), Ivl::from(0.0));
        let roots = StripRoots {
            ts: Ivl::from(0.9995),
            piece: [0.0, 2.0],
            gt: Ivl::from(-1.0),
            speed: 1.0,
        };
        let own = Ivl::from(0.9995);
        assert!(cover.clears(p, own, 0.0), "off both boxes with no pad");
        assert!(
            cover.clears(p, own, 1e-3),
            "its own station's box alone is not within the pad"
        );
        let widened = roots.widened(1e-3).unwrap_or_else(|| panic!("not finite"));
        assert!(widened.hi >= 1.0005, "{widened:?}");
        assert!(widened.lo <= 0.9985 && widened.lo >= 0.0, "{widened:?}");
        assert!(
            !cover.clears(p, widened, 1e-3),
            "cleared within the pad of the next station's box"
        );
        // held to the piece, and no bound where g_t may be zero
        let at_end = StripRoots {
            piece: [0.0, 1.0],
            ..roots
        };
        assert!(at_end.widened(1e-3).is_some_and(|t| t.hi == 1.0));
        let flat = StripRoots {
            gt: Ivl::new(-1.0, 1.0),
            ..roots
        };
        assert!(flat.widened(1e-3).is_none());
    }
}
