// Written for solidcorex. Apache-2.0.
//! Two sections of one face lying within coincidence of each other (`PF3976`): where a face
//! of one operand cuts two faces of the other that lie within coincidence of each other
//! along a stretch, its two sections there are one edge (Brett's sub-resolution ruling,
//! 12-10, clause (a): entities within `max(res, acc1, acc2)` coincide; coordinator 12-14:
//! an exact touch, no warning).
//!
//! The case: a rod lying on a cone's ruling, united with it (their touch is the four-fin
//! edge along the ruling), then cut by a box whose face stands `d` off the ruling, keeping
//! the side away from it. The box's face meets the cone's wall in a hyperbola and the rod's
//! wall in a line beside it; the walls part as `1.9 x^2 / 2` off the ruling, so the two
//! sections stand under `1e-6` apart at `d = 1e-3`, `3.8e-6` at `2e-3`. Kept apart, the
//! sliver of the box's face between them is dropped (it lies outside both), and the cone's
//! part and the rod's part are two shells within the tolerance of each other with no
//! shared topology (`ShellsTouch`). Folded, the one edge bounds the cone's wall, the rod's
//! wall and the box face's two caps, an edge of four fins as the parts' sole link, as the
//! union's ruling edge was.
//!
//! The shorter section is kept whole; the longer is cut where the kept one's ends stand
//! beside it (at its foot of each, the kept end's vertex), and its piece between is folded
//! into the kept one ([`Build::fold`]) where every point of it is proved within the two
//! edges' coincidence of the kept one ([`super::doubled::near`]). The kept edge records the
//! measured bound (clause (d)), at least what it recorded before. The fold is made only
//! where the radial readers will put the two walls about the one edge in the order the
//! sections stood in on the face, on every side of it the selection keeps
//! ([`Build::walls_in_order`]): otherwise the sectors about the edge disagree with the cells
//! either side, and the two sections are left as they were. Where the walls' directions turn
//! through each other along the kept section (`PF3996`), it is cut where they turn
//! ([`Build::turn`]) and each part is folded, so no part's directions cross along it. That
//! order is read at three points of the kept section, a sampled decision (the site
//! `WallsOrder`, Owed 212): the
//! folds are made under `Proofs::Sample` only and marked decided; under Prove and Defer the
//! sections stay apart ([`Build::paired`]).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::radial_tie::{CURVATURE_SLACK, Leave, lens_tied};
use scx_brep::{EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, Origin, VertexId, VertexRecord};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Licence, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::Contact;
use scx_surface::Surface;

use super::doubled::near;
use super::{Build, draft_defect, record_gap, unbounded};
use crate::classify::material_back;
use crate::contact::Refusal;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::{Side, recorded, surface_foot};
use crate::mouth::Pinch;

/// Two faces leaving an edge closer than this, in radians, leave it in one direction: the
/// radial readers' own (`scx_brep`'s radial order).
const TIED: f64 = 1e-9;

/// A section's edge, with the face of the other operand it cuts besides the one it is
/// listed under, and its two faces as stage 4 gives them (`a`'s, then `b`'s).
#[derive(Clone, Copy, Debug)]
struct Listed {
    edge: EdgeId,
    on: (Side, FaceId),
    other: (Side, FaceId),
    faces: [FaceId; 2],
}

/// How the two walls leave the folded edge at a point of it ([`Build::walls_in_order`]):
/// the signed angle from the kept section's wall to the other's, and whether the selection
/// keeps the walls on the side where they close toward each other.
#[derive(Clone, Copy, Debug)]
struct Leaving {
    angle: f64,
    kept: bool,
    /// The walls' spread there: directions closer than it are tied.
    spread: f64,
}

impl Leaving {
    /// The angle's sign, `0` where the directions are tied.
    fn signed(self) -> f64 {
        if self.angle.abs() <= self.spread {
            0.0
        } else {
            self.angle.signum()
        }
    }
}

/// Where the longer section is cut for one of the kept one's ends: at its own end (the
/// two share that vertex), or at a parameter inside it.
#[derive(Clone, Copy, Debug)]
enum Cut {
    End,
    At(f64),
}

impl Build<'_> {
    /// Folds each section into another of the same face that it lies within coincidence
    /// of (module docs), where the walls' order is read (the decision site `WallsOrder`,
    /// Owed 212): under `Proofs::Sample` at three points of the kept section
    /// ([`sampled::paired`]), the folded edges recorded `Basis::Decided` (and warned); under
    /// Prove and Defer no fold is made, the sections left as the stages before left them,
    /// since the order is not proved over the whole edge.
    ///
    /// # Errors
    ///
    /// The budget's, the stop's, or a defect of the draft or a curve's search.
    pub(super) fn paired(
        &mut self,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let proofs = self.proofs;
        let mut decided = None;
        let folded = proofs
            .fork_decision(
                DecisionSite::WallsOrder,
                &mut (&mut *budget, stop),
                (&mut *self, ff, pinch),
                |_, _| Ok(Vec::new()),
                |run, li, (b, ff, pinch)| sampled::paired(li, b, ff, pinch, run),
            )
            .map_err(Refusal::into_inner)?
            .settle_with(|m| decided = Some(m.site().basis()));
        if let Some(basis) = decided
            && !folded.is_empty()
        {
            self.decided.push((basis, folded));
        }
        Ok(())
    }

    /// [`Build::paired`]'s sampled arm: each fold made, its kept edge in the list returned.
    // perf: added work (PF3976): per face cut by two or more transversal sections of the
    // other operand's different faces, for each pair, the feet of the shorter's two ends on
    // the longer (a closed form for a line or conic, a budgeted search on a NURBS curve);
    // only a pair whose both feet stand within the coincidence runs the nearness proof.
    // Under Sample only (`WallsOrder`): up to +6.6M instructions on a cut beside a rod's
    // touch with a cone, 0.62x the pin's op there (88 "PF3945 + PF3976 as built").
    fn paired_read(
        &mut self,
        licence: &Licence<'_>,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<EdgeId>, BooleanError> {
        let mut on: BTreeMap<(Side, FaceId), Vec<Listed>> = BTreeMap::new();
        for (s, &edge) in ff.sections.iter().zip(&self.sections) {
            if s.contact == Contact::Tangent || self.folded.binary_search(&edge).is_ok() {
                continue;
            }
            let [fa, fb] = s.faces;
            on.entry((Side::A, fa)).or_default().push(Listed {
                edge,
                on: (Side::A, fa),
                other: (Side::B, fb),
                faces: s.faces,
            });
            on.entry((Side::B, fb)).or_default().push(Listed {
                edge,
                on: (Side::B, fb),
                other: (Side::A, fa),
                faces: s.faces,
            });
        }
        let mut done: Vec<EdgeId> = Vec::new();
        let mut folded = Vec::new();
        for list in on.values().filter(|l| l.len() > 1) {
            for (i, x) in list.iter().enumerate() {
                for y in list.iter().skip(i + 1) {
                    if x.other == y.other || done.contains(&x.edge) || done.contains(&y.edge) {
                        continue;
                    }
                    for (keep, long) in [(x, y), (y, x)] {
                        stop.check()?;
                        if let Some(pieces) = self.pair(licence, keep, long, pinch, budget, stop)? {
                            done.extend([keep.edge, long.edge]);
                            folded.extend(pieces);
                            break;
                        }
                    }
                }
            }
        }
        Ok(folded)
    }

    /// Folds the piece of `long` beside `keep` into `keep` where `keep`'s two ends stand
    /// within coincidence of `long` (at a shared vertex or a foot inside it) and the piece
    /// between is proved within coincidence of `keep`; the kept pieces folded into, `None`
    /// where it did not fold.
    fn pair(
        &mut self,
        licence: &Licence<'_>,
        keep: &Listed,
        long: &Listed,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<EdgeId>>, BooleanError> {
        let (Some(kg), Some(lg)) = (self.geometry(keep.edge), self.geometry(long.edge)) else {
            return Ok(None);
        };
        let (
            EdgeShape::Curve {
                curve: kc,
                interval: kt,
            },
            EdgeShape::Curve {
                curve: lc,
                interval: lt,
            },
        ) = (&kg.shape, &lg.shape)
        else {
            return Ok(None);
        };
        let (kends, lends) = (kg.ends, lg.ends);
        if kends[0] == kends[1] || lends[0] == lends[1] {
            return Ok(None);
        }
        let (kc, kt, lc, lt) = (kc.clone(), *kt, lc.clone(), *lt);
        let (ka, la) = (
            recorded(kg.accuracy.as_deref()),
            recorded(lg.accuracy.as_deref()),
        );
        let reach = self.ops.coincidence(ka, la);
        // Both of the kept one's ends within the reach of the longer's box, before any search.
        let bx = lc.enclose_tight_over(lt.min(), lt.max());
        let boxed = |p: Point3| {
            [(p.x, bx.x), (p.y, bx.y), (p.z, bx.z)]
                .iter()
                .all(|&(c, i)| c >= i.lo - reach && c <= i.hi + reach)
        };
        if !(boxed(kc.point(kt.min())) && boxed(kc.point(kt.max()))) {
            return Ok(None);
        }
        let mut cuts = [Cut::End; 2];
        for (cut, (v, t)) in cuts
            .iter_mut()
            .zip(kends.into_iter().zip([kt.min(), kt.max()]))
        {
            if lends.contains(&v) {
                continue;
            }
            let p = kc.point(t);
            let foot = match lc
                .invert_within(p, Some(&lt), budget, stop)
                .map_err(|e| curve_error(e, long))?
            {
                Inversion::Inside(f) => f,
                Inversion::Outside(_) => return Ok(None),
            };
            if !(foot.distance <= reach && foot.at > lt.min() && foot.at < lt.max()) {
                return Ok(None);
            }
            *cut = Cut::At(foot.at);
        }
        let place = |c: Cut, v: VertexId| match c {
            Cut::At(t) => Some(t),
            Cut::End if v == lends[0] => Some(lt.min()),
            Cut::End if v == lends[1] => Some(lt.max()),
            Cut::End => None,
        };
        let (Some(t0), Some(t1)) = (place(cuts[0], kends[0]), place(cuts[1], kends[1])) else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(t0.min(t1), t0.max(t1)) else {
            return Ok(None);
        };
        if over.length() <= 0.0 {
            return Ok(None);
        }
        let d = near(&kc, kt, &lc, over, reach, &[], reach, budget, stop)
            .map_err(|e| curve_error(e, long))?;
        let Some(d) = d else {
            return Ok(None);
        };
        let had = ka.map_or(0.0, |a| a.length().mm());
        let rho = d.max(had).max(self.ops.a.resolution().zone().mm());
        // The walls' order read where the draft's radial order reads it, the edge's middle,
        // and at its two ends: the directions they leave in keep one side of each other
        // there (the finish's check reads them crossing along the edge as `RadialOrder`).
        // Sampled (`WallsOrder`, the licence's): nothing is proved between the three.
        let read = |b: &Self, s: f64, budget: &mut Budget| {
            b.walls_in_order(
                licence, keep, long, &kc, s, &lc, over, rho, pinch, budget, stop,
            )
        };
        let mut leaving = Vec::with_capacity(3);
        for at in [kt.min(), kt.mid(), kt.max()] {
            let Some(l) = read(self, at, budget)? else {
                return Ok(None);
            };
            leaving.push((at, l));
        }
        // Where the walls' directions turn through each other along the edge (their angle's
        // sign differs between the samples) and the selection keeps the walls of a closing
        // side, one edge would have its directions cross along it: the finish's check reads
        // that as `RadialOrder` where the middle's directions agree with the bends (PF3996,
        // a turned rod's cut through the cone's ends at w 3e-3, d 2e-3). The kept section is
        // cut beside where the angle passes zero ([`Build::turn`]), so each part's walls keep
        // one side of each other by their directions, or by their bends where they part by a
        // lens under the reach (the same order over both parts); each part is folded.
        // The readings whose directions are not tied, in the kept section's order.
        let untied: Vec<(f64, Leaving)> = leaving
            .iter()
            .copied()
            .filter(|(_, l)| l.signed() != 0.0)
            .collect();
        let turned = untied
            .windows(2)
            .any(|w| matches!(w, [(_, x), (_, y)] if x.signed() != y.signed()));
        let mut splits = Vec::new();
        if turned && leaving.iter().any(|(_, l)| l.kept) {
            for w in untied.windows(2) {
                let [(a, x), (b, y)] = *w else { continue };
                if x.signed() == y.signed() {
                    continue;
                }
                let Some(z) = self.turn(&read, (a, x), (b, y), budget, stop)? else {
                    return Ok(None);
                };
                splits.push(z);
            }
            // Each part read at its middle as at its ends: one side all along it.
            let mut ends = vec![kt.min()];
            ends.extend(&splits);
            ends.push(kt.max());
            for w in ends.windows(2) {
                let [a, b] = *w else { continue };
                let sign = leaving
                    .iter()
                    .filter(|(at, _)| *at >= a && *at <= b)
                    .map(|(_, l)| l.signed())
                    .find(|&g| g != 0.0);
                let Some(m) = read(self, 0.5 * (a + b), budget)? else {
                    return Ok(None);
                };
                if sign.is_some_and(|g| g * m.signed() < 0.0) {
                    return Ok(None);
                }
            }
        }
        // Each split's place on the kept section, its foot on the longer and its vertex,
        // in the kept one's order; the feet must run along the longer one way.
        let mut inner = Vec::with_capacity(splits.len());
        for &z in &splits {
            let p = kc.point(z);
            let foot = match lc
                .invert_within(p, Some(&over), budget, stop)
                .map_err(|e| curve_error(e, long))?
            {
                Inversion::Inside(f) => f,
                Inversion::Outside(_) => return Ok(None),
            };
            if !(foot.distance <= reach && foot.at > over.min() && foot.at < over.max()) {
                return Ok(None);
            }
            inner.push((z, foot));
        }
        let rising = t0 <= t1;
        let monotone = inner.windows(2).all(|w| match w {
            [x, y] => (x.1.at < y.1.at) == rising,
            _ => true,
        });
        if !monotone {
            return Ok(None);
        }
        // The kept section cut at each split, at a new vertex (its gap to the longer's
        // foot recorded where it is past rounding, as stage 4's meeting points are).
        let mut pieces = vec![keep.edge];
        let mut verts = Vec::with_capacity(inner.len());
        for &(z, foot) in &inner {
            let p = kc.point(z);
            let mut rec = VertexRecord::new(p);
            let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
            if foot.distance > gamma(64) * size {
                rec.accuracy = Some(
                    Recorded::measured(Length::from_mm(foot.distance))
                        .map(Arc::new)
                        .ok_or_else(unbounded)?,
                );
            }
            let v = self.draft.add_vertex(rec).map_err(draft_defect)?;
            let last = *pieces
                .last()
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            pieces.push(self.cut_section(keep, last, z, v)?);
            verts.push(v);
        }
        // The longer section cut where the kept one's ends and splits stand beside it, from
        // its start; its pieces between, in the kept one's order.
        let mut marks: Vec<(Cut, VertexId)> = Vec::with_capacity(inner.len() + 2);
        marks.push((cuts[0], kends[0]));
        marks.extend(
            inner
                .iter()
                .zip(&verts)
                .map(|(&(_, f), &v)| (Cut::At(f.at), v)),
        );
        marks.push((cuts[1], kends[1]));
        if !rising {
            marks.reverse();
        }
        let mut cur = long.edge;
        let mut beside = Vec::with_capacity(pieces.len());
        let last = marks.len() - 1;
        for (i, &(c, v)) in marks.iter().enumerate() {
            match c {
                Cut::At(t) => {
                    let next = self.cut_section(long, cur, t, v)?;
                    if i > 0 {
                        beside.push(cur);
                    }
                    cur = next;
                }
                Cut::End if i == last => beside.push(cur),
                Cut::End => {}
            }
        }
        if !rising {
            beside.reverse();
        }
        for (&piece, &kept) in beside.iter().zip(&pieces) {
            self.fold(piece, kept)?;
            record_gap(&mut self.draft, kept, d.max(had))?;
        }
        Ok(Some(pieces))
    }

    /// Where to cut the kept section between `a` and `b`, at whose readings the walls'
    /// angle has opposite signs, the walls opening on the kept side at one (`kept` false:
    /// their directions order them as their bends do) and closing at the other: on the
    /// opening side of the angle's zero, where the angle is past the walls' spread by at
    /// most the spread, found by halving. There the finish's check, which certifies the
    /// opening part's directions over its whole interval and reads the closing part's by
    /// its bends at its middle (the lens rule), finds the opening part's angle clear of
    /// zero or tied at its end ([`scx_check`]'s end tie), never crossing zero inside it,
    /// though its own reading of the angle (by the folded edge's pcurves) moves from this
    /// one's (at the longer's foot) by a little. `None` where neither or both ends open, a
    /// reading between is not taken ([`Build::walls_in_order`]'s `None`), or the halving
    /// stops moving first.
    // perf: added work (PF3996), only where the walls turn through each other along a
    // section pair that folds (under Sample only): one walls reading per halving, five on
    // the turned rod's cut, and one at each part's middle; +2.5M instructions on its far
    // side (+8.8%; 88 "PF3996 as built").
    fn turn(
        &self,
        read: &impl Fn(&Self, f64, &mut Budget) -> Result<Option<Leaving>, BooleanError>,
        (a, x): (f64, Leaving),
        (b, y): (f64, Leaving),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        // `o` the opening end, `c` the closing one.
        let ((mut o, open), mut c) = match (x.kept, y.kept) {
            (false, true) => ((a, x), b),
            (true, false) => ((b, y), a),
            _ => return Ok(None),
        };
        let sign = open.signed();
        loop {
            stop.check()?;
            let m = 0.5 * (o + c);
            if !(m > o.min(c) && m < o.max(c)) {
                return Ok(None);
            }
            let Some(l) = read(self, m, budget)? else {
                return Ok(None);
            };
            let past = l.angle * sign - l.spread;
            if past > l.spread {
                o = m;
            } else if past >= 0.0 {
                return Ok(Some(m));
            } else {
                c = m;
            }
        }
    }

    /// The signed angle between the two walls' directions off the folded edge at `s` where
    /// every radial reader ([`scx_brep::Draft::radial_order`], the finish's check) puts the
    /// two walls the sections cut, leaving the folded edge at the kept one's middle
    /// `s` (the longer's wall at its foot there), in the order the sections stand in on the
    /// face, on each side of the face where the selection keeps them.
    ///
    /// Past the face the walls close toward each other on one side (toward the union's
    /// touch) and open on the other. Where they open, their directions order them as the
    /// sections stand. Where they close, their bends do, and their directions give the order
    /// past the walls' crossing: a fold read by it leaves the sectors about the folded edge
    /// against the cells either side of them (`Defect(Build)` at the pinch, a turned rod's
    /// cut at `w 3e-3`, `d 2e-3` on the touch's side: the walls leave `5.7e-3` apart).
    /// There the readers order by bend only where the directions lie within their spread or
    /// part by a lens under `rho` ([`scx_brep::radial_tie::lens_tied`]); the fold is made
    /// where they do, or where the selection keeps no wall on that side (`pinch`; with no
    /// selection, every side counts); `None` where it is not.
    #[allow(clippy::too_many_arguments)]
    fn walls_in_order(
        &self,
        _: &Licence<'_>,
        keep: &Listed,
        long: &Listed,
        kc: &Curve,
        s: f64,
        lc: &Curve,
        over: Extent1d,
        rho: f64,
        pinch: Option<Pinch>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Leaving>, BooleanError> {
        let Some(t) = kc.tangent_dir(s, Approach::Above) else {
            return Ok(None);
        };
        let t = t.as_vec();
        let p = kc.point(s);
        let q = match lc
            .invert_within(p, Some(&over), budget, stop)
            .map_err(|e| curve_error(e, long))?
        {
            Inversion::Inside(f) | Inversion::Outside(f) => lc.point(f.at),
        };
        // Each wall's direction off the edge and its bend along it, and the face's outward
        // normal at the kept one's middle.
        let mut leaves = Vec::with_capacity(2);
        for (listed, at) in [(keep, p), (long, q)] {
            let Some((n, surface, uv)) = self.normal_at(listed.other, at, budget, stop)? else {
                return Ok(None);
            };
            let Some(u) = n.cross(t).normalized() else {
                return Ok(None);
            };
            let Some(bend) = surface.normal_curvature(uv, [Approach::Above; 2], u.as_vec()) else {
                return Ok(None);
            };
            leaves.push((u.as_vec(), bend.along, bend.largest, surface.quadric_tan()));
        }
        let [(uk, bk, kk, qk), (ul, bl, kl, ql)] = leaves[..] else {
            return Ok(None);
        };
        let Some((nf, _, _)) = self.normal_at(keep.on, p, budget, stop)? else {
            return Ok(None);
        };
        let (side, f) = keep.on;
        let out = if material_back(self.ops.of(side), f)? {
            nf
        } else {
            -nf
        };
        // The side of the face `uk` leaves to; the longer's wall (and its bend's sign)
        // turned to it.
        let (ul, bl) = if uk.dot(ul) < 0.0 {
            (-ul, -bl)
        } else {
            (ul, bl)
        };
        let angle = atan2(uk.cross(ul).dot(t), uk.dot(ul));
        let gap = angle.abs();
        let spread = TIED + 2.0 * (kk + kl) * rho;
        let k = kk.max(kl).max(bk.abs()).max(bl.abs());
        let slack = 4.0 * (kk * kk + kl * kl) * rho + CURVATURE_SLACK * k;
        if (bk - bl).abs() <= slack {
            return Ok(None);
        }
        // The side where the bends order the walls against their directions: they close.
        let closing_here = angle * (bl - bk) < 0.0;
        let inside = (uk.dot(out) < 0.0) == closing_here;
        let kept = pinch.is_none_or(|c| c.keeps_walls(keep.other.0, inside));
        let leave = |bend, kmax, quadric| Leave {
            bend,
            kmax,
            quadric,
        };
        let (x, y) = (leave(bk, kk, qk), leave(bl, kl, ql));
        // an estimated lens is this decision's too: `WallsOrder` owes the readers' tie
        let tied = gap <= spread || lens_tied(gap + spread, [x, y], rho).is_some();
        Ok((tied || !kept).then_some(Leaving {
            angle,
            kept,
            spread,
        }))
    }

    /// The unit normal of `face` of `side` at its foot of `at`, its surface and the foot's
    /// uv; `None` where the surface has no normal there.
    fn normal_at(
        &self,
        (side, f): (Side, FaceId),
        at: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Vec3, &Surface, Point2)>, BooleanError> {
        let Some(face) = self.ops.of(side).face(f) else {
            return Ok(None);
        };
        let (uv, _, _) = surface_foot(face, side, at, budget, stop)?;
        let surface = face.surface();
        Ok(surface
            .normal(uv, [Approach::Above; 2])
            .map(|n| (n.as_vec(), surface, uv)))
    }

    /// Cuts the section `edge` (a piece of `long`'s) at its parameter `t` at the vertex `v`:
    /// `edge` runs to `v`, and the new edge returned from `v` to its old end, a cut of the
    /// same two faces with the same record and pcurves.
    fn cut_section(
        &mut self,
        long: &Listed,
        edge: EdgeId,
        t: f64,
        v: VertexId,
    ) -> Result<EdgeId, BooleanError> {
        let g = self
            .draft
            .edge_mut(edge)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let EdgeShape::Curve { curve, interval } = &mut g.shape else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        let (Some(first), Some(second)) = (
            Extent1d::new(interval.min(), t),
            Extent1d::new(t, interval.max()),
        ) else {
            return Err(BooleanError::Defect(BooleanDefect::Draft));
        };
        let curve = curve.clone();
        *interval = first;
        let end = g.ends[1];
        g.ends[1] = v;
        let accuracy = g.accuracy.clone();
        let mut piece = EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: second,
            },
            [v, end],
        );
        piece.accuracy = accuracy;
        let e = self.draft.add_edge(piece).map_err(draft_defect)?;
        let [fa, fb] = long.faces;
        self.draft
            .derive(e, Origin::Face(fa))
            .map_err(draft_defect)?;
        if self.ops.b.face(fb).is_some() {
            self.draft
                .derive(e, Origin::Operand(Side::B.operand(), Entity::Face(fb)))
                .map_err(draft_defect)?;
        }
        self.made.push(e);
        self.cuts.push(e);
        for key in [(Side::A, fa), (Side::B, fb)] {
            if let Some(c) = self.cut.get_mut(&key) {
                c.push(e);
            }
            if let Some(gs) = self.given.get_mut(&key) {
                let mut more = Vec::new();
                for g in gs.iter_mut().filter(|g| g.edge == edge) {
                    let mut x = g.clone();
                    g.interval = first;
                    x.edge = e;
                    x.interval = second;
                    more.push(x);
                }
                gs.extend(more);
            }
        }
        Ok(e)
    }
}

/// A search's budget running out is the Boolean's, a stop its cancel; anything else a
/// refusal at the section's curve search.
fn curve_error(e: CurveError, at: &Listed) -> BooleanError {
    match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
        _ => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: Side::A.operand(),
            at: Entity::Face(at.faces[0]),
            site: NurbsSite::CurveSearch,
        }),
    }
}

/// The sampled arm of the decision site `WallsOrder` (row PF3976).
mod sampled {
    use scx_brep::EdgeId;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};

    use super::super::Build;
    use crate::contact::Refusal;
    use crate::faceface::FaceFace;
    use crate::mouth::Pinch;

    /// The folds [`Build::paired`] makes under `Proofs::Sample`: the walls' order read at
    /// the kept section's middle and two ends (the pin has no fold; Owed `WallsOrder`, proof
    /// owed: the walls' leaving order holds over the whole edge). Each kept edge folded into.
    pub(super) fn paired(
        licence: &Licence<'_>,
        b: &mut Build<'_>,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        run: &mut (&mut Budget, &Stop),
    ) -> Result<Unproved<Vec<EdgeId>>, Refusal> {
        b.paired_read(licence, ff, pinch, run.0, run.1)
            .map(|folded| licence.unproved(folded))
            .map_err(Refusal::of)
    }
}
