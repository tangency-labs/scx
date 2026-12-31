// Written for solidcorex. Apache-2.0.
//! A face on a closed surface whose loops wind round it more than twice, split into one face
//! per band (the pin's `split_multi_band` and `loop_across_range`, #25900). Some writers give
//! both lands of a grooved shaft as one cylinder face with four full-turn circle loops: each
//! pair of rims bounds a band of its own, and the face is those bands. Each winding loop is
//! measured across its winding (`v` for loops round `u`, `u` for loops round `v`), the loops are
//! sorted by that range and paired, each rim the face lies above with the next rim it lies
//! below, into bands (on a surface closed across too, a torus, round the period; on one that is
//! not, an end loop with the face beyond it is a cap round a pole there). Each other loop (a
//! window, a loop through a pole) and each point bound goes with the one band whose range holds
//! it strictly. Overlapping, unpaired, mis-ordered or ambiguous layouts keep the face as read
//! (the seam pass then refuses it, as before).
//!
//! Differs from the pin: a loop's range is its pcurves' exact extent where a use has a closed
//! form ([`Curve2::extent_over`]), where the pin projects 16 samples of each use; a use with no
//! closed form gives the extent of the polyline through its feet, which the seam the band then
//! gets owes ([`Owed::SeamWinding`](scx_num::cert::Owed::SeamWinding), as every seam placed from
//! such a use does).

use scx_brep::VertexId;
use scx_num::domain::ParamDomain;
use scx_num::units::Length;
use scx_surface::{Pole, Surface};

use super::super::walls::heights;
use super::super::{Assembler, EdgeIn, FaceIn, Result, reversed};
use super::{Lifted, Work, co};
use crate::import::{BuildError, Note};
use crate::places::Made;

/// Most pairs of edges [`Assembler::rims_apart`] looks at (the pin's `MAX_APART_PAIRS`).
const MAX_APART_PAIRS: usize = 10_000;

/// A winding loop: its index in the face's loops, the side of it the face lies on across the
/// winding (`1` towards greater, `-1` towards less) and its range across.
struct Rim {
    li: usize,
    side: i8,
    lo: f64,
    hi: f64,
}

/// One band (or cap) of the face: its winding loops, its range across (infinite on the side of
/// a pole cap), and its other loops and points.
struct Band {
    winding: Vec<usize>,
    lo: f64,
    hi: f64,
    other: Vec<usize>,
    points: Vec<VertexId>,
}

impl Assembler<'_> {
    /// Face `fi`, whose `winding` loops (by index in its loops, lifted as `lifted` about the
    /// surface's natural normal) wind round its surface more than twice, split into one face
    /// per band, the first band kept as face `fi` and the others added after the last face, each
    /// with the face's key, shell, surface and side; with a [`Note::BandsSplit`]. `false`,
    /// with nothing changed, where the loops make no such layout (module notes).
    pub(super) fn split_bands(
        &mut self,
        fi: usize,
        lifted: &[Lifted],
        winding: &[usize],
        points: &[VertexId],
        work: &mut Work<'_>,
    ) -> bool {
        let Some(bands) = self.bands(fi, lifted, winding, points, work) else {
            return false;
        };
        let Some(f) = self.faces.get(fi) else {
            return false;
        };
        let pieces: Vec<FaceIn> = bands
            .iter()
            .map(|b| FaceIn {
                entity: f.entity,
                of: (f.of.0, Made::Piece),
                shell: f.shell,
                surface: f.surface.clone(),
                natural: f.natural,
                marked: false,
                loops: b
                    .winding
                    .iter()
                    .chain(&b.other)
                    .filter_map(|&li| f.loops.get(li).cloned())
                    .collect(),
                points: b.points.clone(),
                given: f.given.clone(),
                id: None,
            })
            .collect();
        let (entity, count) = (f.entity, pieces.len());
        let mut pieces = pieces.into_iter();
        if let (Some(first), Some(slot)) = (pieces.next(), self.faces.get_mut(fi)) {
            *slot = first;
        }
        self.faces.extend(pieces);
        self.notes.push(Note::BandsSplit {
            face: entity,
            bands: count,
        });
        true
    }

    /// The bands of face `fi` (module notes), or `None` where its loops make none.
    fn bands(
        &self,
        fi: usize,
        lifted: &[Lifted],
        winding: &[usize],
        points: &[VertexId],
        work: &mut Work<'_>,
    ) -> Option<Vec<Band>> {
        let f = self.faces.get(fi)?;
        let surface = &f.surface;
        let domain = surface.domain();
        // Every winding loop winds round the same parameter `d`, and the face is measured
        // across it.
        let d = match lifted.get(*winding.first()?)?.turns {
            [_, 0] => 0,
            [0, _] => 1,
            _ => return None,
        };
        let across = 1 - d;
        let per = if across == 0 {
            domain.u.period()
        } else {
            domain.v.period()
        };
        let poles = super::poles(surface);
        let mut rims = Vec::with_capacity(winding.len());
        for &li in winding {
            let l = lifted.get(li)?;
            let [tu, tv] = l.turns;
            let (turn, other) = if d == 0 { (tu, tv) } else { (tv, tu) };
            if turn == 0 || other != 0 {
                return None;
            }
            // The face lies to the left of its loops in (u, v): above a loop running +u, and
            // on the side of lower u of a loop running +v.
            let side = if (turn > 0) == (d == 0) { 1 } else { -1 };
            let [lo, hi] = self.across_range(l, across, per)?;
            rims.push(Rim { li, side, lo, hi });
        }
        rims.sort_by(|a, b| {
            a.lo.total_cmp(&b.lo)
                .then(a.hi.total_cmp(&b.hi))
                .then(a.li.cmp(&b.li))
        });
        if rims.windows(2).any(|w| matches!(w, [a, b] if a.hi >= b.lo)) {
            return None;
        }
        let mut bands: Vec<Band> = Vec::new();
        let band = |winding: Vec<usize>, lo: f64, hi: f64| Band {
            winding,
            lo,
            hi,
            other: Vec::new(),
            points: Vec::new(),
        };
        // The pole at each end across, where the surface closes there.
        let [pole_lo, pole_hi] = pole_ends(&poles, &rims, across, per);
        if let Some(per) = per {
            let (Some(first), Some(last)) = (rims.first(), rims.last()) else {
                return None;
            };
            if rims.len() < 4 || rims.len() % 2 != 0 || last.hi >= first.lo + per {
                return None;
            }
            // Each rim the face lies above starts a band its next rim ends; the last rim's
            // next is the first, a period on.
            for (a, b) in rims.iter().zip(rims.iter().cycle().skip(1)) {
                if a.side != -b.side {
                    return None;
                }
                if a.side == 1 {
                    let hi = if b.lo < a.lo { b.hi + per } else { b.hi };
                    bands.push(band(vec![a.li, b.li], a.lo, hi));
                }
            }
        } else {
            let mut i = 0;
            if let Some(first) = rims.first()
                && first.side == -1
            {
                pole_lo?;
                bands.push(band(vec![first.li], f64::NEG_INFINITY, first.hi));
                i = 1;
            }
            while let Some(a) = rims.get(i) {
                if a.side != 1 {
                    return None;
                }
                if let Some(b) = rims.get(i + 1) {
                    if b.side != -1 {
                        return None;
                    }
                    bands.push(band(vec![a.li, b.li], a.lo, b.hi));
                    i += 2;
                } else {
                    pole_hi?;
                    bands.push(band(vec![a.li], a.lo, f64::INFINITY));
                    i += 1;
                }
            }
        }
        if bands.len() < 2 {
            return None;
        }
        // The one band whose range holds `[lo, hi]` strictly.
        let holding = |bands: &[Band], lo: f64, hi: f64| -> Option<usize> {
            let mut found = None;
            for (bi, b) in bands.iter().enumerate() {
                let inside =
                    (b.lo < lo && hi < b.hi) || per.is_some_and(|p| b.lo < lo + p && hi + p < b.hi);
                if inside {
                    if found.is_some() {
                        return None;
                    }
                    found = Some(bi);
                }
            }
            found
        };
        for (li, l) in lifted.iter().enumerate() {
            if winding.contains(&li) {
                continue;
            }
            let [lo, hi] = self.across_range(l, across, per)?;
            let bi = holding(&bands, lo, hi)?;
            bands.get_mut(bi)?.other.push(li);
        }
        let reach = self.allowance();
        for &v in points {
            let p = self.point_of(v)?;
            // A point at a pole goes with the cap round it.
            let bi = if pole_lo.is_some_and(|q| (p - q.point).length() <= reach) {
                bands.iter().position(|b| b.lo == f64::NEG_INFINITY)?
            } else if pole_hi.is_some_and(|q| (p - q.point).length() <= reach) {
                bands.iter().position(|b| b.hi == f64::INFINITY)?
            } else {
                let at = surface
                    .invert(p, None, None, work.budget, work.stop)
                    .ok()?
                    .into_foot()
                    .at;
                let c = co(at, across);
                let c = per.map_or(c, |p| c.rem_euclid(p));
                holding(&bands, c, c)?
            };
            bands.get_mut(bi)?.points.push(v);
        }
        Some(bands)
    }

    /// Face `fi` whose two `winding` loops (by index in its loops, lifted as `lifted`) both wind
    /// round its surface the same way, with the rim that has the face beyond it turned to run
    /// the other way, where the two are apart across the winding ([`Self::rims_in_order`]): a
    /// band the writer gave a rim of backwards (the pin's `cone_band_rims` and `band_rims`,
    /// #26380 and #36157). On a surface that closes in the winding alone, two rims that nowhere
    /// meet have one region between them, so nothing else is meant. With a [`Note::RimTurned`];
    /// `false`, with nothing changed, otherwise.
    ///
    /// # Errors
    ///
    /// Those of [`Self::rims_apart`].
    pub(super) fn turn_band_rim(
        &mut self,
        fi: usize,
        lifted: &[Lifted],
        winding: &[usize],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let &[a, b] = winding else {
            return Ok(false);
        };
        let sides = [a, b].map(|k| lifted.get(k).and_then(round_once));
        let [Some((across, side)), Some(other)] = sides else {
            return Ok(false);
        };
        if (across, side) != other {
            return Ok(false);
        }
        let Some([lower, upper]) = self.rims_in_order(fi, lifted, [a, b], across, work)? else {
            return Ok(false);
        };
        // Lifted about the natural normal: the band is on the inner side of each rim.
        let turn = if side > 0 { upper } else { lower };
        let Some(f) = self.faces.get_mut(fi) else {
            return Ok(false);
        };
        let entity = f.entity;
        let Some(l) = f.loops.get_mut(turn) else {
            return Ok(false);
        };
        *l = reversed(l);
        self.notes.push(Note::RimTurned { face: entity });
        Ok(true)
    }

    /// Whether the two `winding` loops of face `fi` each have the other on the side the face is
    /// on, so that both run the right way round the band between them.
    ///
    /// # Errors
    ///
    /// Those of [`Self::rims_apart`].
    pub(super) fn rims_face_each_other(
        &self,
        fi: usize,
        lifted: &[Lifted],
        winding: &[usize],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let &[a, b] = winding else {
            return Ok(false);
        };
        let sides = [a, b].map(|k| lifted.get(k).and_then(round_once));
        let [Some((across, side)), Some((also, other))] = sides else {
            return Ok(false);
        };
        if across != also || side == other {
            return Ok(false);
        }
        let first = if side > 0 { a } else { b };
        let order = self.rims_in_order(fi, lifted, [a, b], across, work)?;
        Ok(order.is_some_and(|[lower, _]| lower == first))
    }

    /// The two loops `ab` of face `fi`, each once round its surface, the lower one across the
    /// winding (coordinate `across`) first. `None` where they are not proved apart, or the
    /// surface closes across too ([`Self::closes_across`]), as a torus does: two rims then leave
    /// two regions, not one.
    ///
    /// On a cylinder, a cone or a sphere the rims are ordered by their heights along the axis the
    /// way `v` runs, against the frame's z on a reversed one, each edge's whole curve widened by
    /// the allowance. On a revolution or a spline surface they are ordered by
    /// [`Self::across_range`], which may read an edge at samples: there no edge of one rim may
    /// come within twice the allowance of the other rim, proved on the curves
    /// ([`Self::rims_apart`]).
    fn rims_in_order(
        &self,
        fi: usize,
        lifted: &[Lifted],
        [a, b]: [usize; 2],
        across: usize,
        work: &mut Work<'_>,
    ) -> Result<Option<[usize; 2]>> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(None);
        };
        // `v` runs along the frame's z times the sense.
        let axis = match &f.surface {
            Surface::Cylinder(c) => Some((c.frame(), c.sense())),
            Surface::Cone(c) => Some((c.frame(), c.sense())),
            Surface::Sphere(s) => Some((s.frame(), s.sense())),
            _ => None,
        };
        if axis.is_none() && self.closes_across(&f.surface, across) {
            return Ok(None);
        }
        let reach = self.allowance();
        let range = |li: usize| -> Option<[f64; 2]> {
            let Some((frame, sense)) = axis else {
                return self.across_range(lifted.get(li)?, across, None);
            };
            let (o, n) = (frame.origin(), *frame.z() * sense.sign());
            let mut range = [f64::INFINITY, f64::NEG_INFINITY];
            for &(e, _) in f.loops.get(li)? {
                let edge = self.edge_in(e)?;
                let [lo, hi] = heights(&edge.curve, edge.interval, o, n)?;
                range = [range[0].min(lo - reach), range[1].max(hi + reach)];
            }
            range.iter().all(|h| h.is_finite()).then_some(range)
        };
        let (Some(ra), Some(rb)) = (range(a), range(b)) else {
            return Ok(None);
        };
        let order = if ra[1] < rb[0] {
            [a, b]
        } else if rb[1] < ra[0] {
            [b, a]
        } else {
            return Ok(None);
        };
        if axis.is_none() && !self.rims_apart(fi, [a, b], work)? {
            return Ok(None);
        }
        Ok(Some(order))
    }

    /// Whether `surface` may be closed in direction `across`: it has a period there, or its two
    /// ends are one point somewhere, as those of a revolved closed spline are, whose domain has
    /// no period.
    pub(super) fn closes_across(&self, surface: &Surface, across: usize) -> bool {
        let domain = surface.domain();
        let (along, over) = if across == 0 {
            (domain.v, domain.u)
        } else {
            (domain.u, domain.v)
        };
        let ends = match over {
            ParamDomain::Periodic { .. } => return true,
            ParamDomain::Bounded(ends) => ends,
            _ => return false,
        };
        let at = match along {
            ParamDomain::Periodic { base, .. } => base,
            ParamDomain::Bounded(e) => e.min(),
            _ => 0.0,
        };
        let point = |t: f64| {
            let uv = if across == 0 { [t, at] } else { [at, t] };
            surface.point(uv.into())
        };
        // Not a number is no proof that they are apart.
        let apart = point(ends.min()).distance(point(ends.max()));
        apart.is_nan() || apart <= self.allowance()
    }

    /// Whether every edge of one of the two loops `ab` of face `fi` is proved to keep twice the
    /// allowance from every edge of the other ([`Curve::proved_apart`](scx_curve::Curve::proved_apart),
    /// on enclosing hulls); `false` too for more than [`MAX_APART_PAIRS`] pairs.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] where the budget does not reach for the pairs, and
    /// [`BuildError::Cancelled`] where the stop is set: neither says anything of the rims.
    fn rims_apart(&self, fi: usize, ab: [usize; 2], work: &mut Work<'_>) -> Result<bool> {
        let edges = |li: usize| -> Option<Vec<&EdgeIn>> {
            let l = self.faces.get(fi)?.loops.get(li)?;
            l.iter().map(|&(e, _)| self.edge_in(e)).collect()
        };
        let [Some(a), Some(b)] = ab.map(edges) else {
            return Ok(false);
        };
        let pairs = a.len().saturating_mul(b.len());
        if pairs > MAX_APART_PAIRS {
            return Ok(false);
        }
        work.charge(pairs)?;
        let gap = Length::from_mm(2.0 * self.allowance());
        for p in &a {
            for q in &b {
                let apart = p
                    .curve
                    .proved_apart(p.interval, &q.curve, q.interval, gap, work.stop)
                    .map_err(|_| BuildError::Cancelled)?;
                if !apart {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The range of lifted loop `l` across its surface's winding (coordinate `across`, of
    /// period `per` where the surface closes that way): each use's pcurve's extent over its
    /// interval, shifted into the loop's chain. On a periodic `across` the range is moved by
    /// whole periods to start in `[0, per)`, and a loop reaching a period or more has none.
    pub(super) fn across_range(
        &self,
        l: &Lifted,
        across: usize,
        per: Option<f64>,
    ) -> Option<[f64; 2]> {
        let tol = self.doc.resolution().zone().mm();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in &l.uses {
            let (Some(&a), Some(&b)) = (u.ts.first(), u.ts.last()) else {
                return None;
            };
            let e = u.pc.extent_over(a.min(b), a.max(b), tol)?;
            let shift = if across == 0 { u.shift.x } else { u.shift.y };
            lo = lo.min(co(e.min(), across) + shift);
            hi = hi.max(co(e.max(), across) + shift);
        }
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return None;
        }
        match per {
            Some(p) if hi - lo >= p => None,
            Some(p) => {
                let start = lo.rem_euclid(p);
                Some([start, start + (hi - lo)])
            }
            None => Some([lo, hi]),
        }
    }
}

/// The direction across the winding of a loop that goes once round its surface, and which side
/// of it the loop has on its left: `1` towards greater. Left of a loop running `+u` is `+v`;
/// left of one running `+v` is `-u`.
const fn round_once(l: &Lifted) -> Option<(usize, i64)> {
    match l.turns {
        [t @ (1 | -1), 0] => Some((1, t)),
        [0, t @ (1 | -1)] => Some((0, -t)),
        _ => None,
    }
}

/// The surface's poles beyond the rims at the low and high end across its winding (a pole's
/// `v`; the poles [`super::poles`] names close the surface across `u`'s winding). None where
/// the surface closes across, or for a winding round `v`.
fn pole_ends<'p>(
    poles: &'p [Pole],
    rims: &[Rim],
    across: usize,
    per: Option<f64>,
) -> [Option<&'p Pole>; 2] {
    let (Some(first), Some(last)) = (rims.first(), rims.last()) else {
        return [None, None];
    };
    if per.is_some() || across != 1 {
        return [None, None];
    }
    [
        poles.iter().find(|q| q.v < first.lo),
        poles.iter().find(|q| q.v > last.hi),
    ]
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_PI_4, PI, TAU};
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::{Circle, Curve, Ellipse, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

    use super::super::super::{Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec};
    use super::super::Work;
    use crate::import::{BuildError, Note};
    use crate::{ShellRole, SolidOrSheet, Uncertainty};

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    fn assembler(doc: &Document) -> Assembler<'_> {
        let shell = ShellSpec {
            entity: 1,
            role: ShellRole::Outer,
            reversed: false,
        };
        Assembler::new(
            doc,
            SolidOrSheet::Sheet,
            Uncertainty::Stated(1e-6),
            crate::ProvedTo::Document,
            vec![shell],
            None,
        )
    }

    fn circle(z: f64, r: f64) -> Curve {
        let frame = Frame::from_axes(Point3::new(0.0, 0.0, z), X, Z).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Edge `key` on `curve` from `start` to `end`, used the curve's way or against it.
    fn edge(
        asm: &mut Assembler<'_>,
        key: u64,
        curve: Curve,
        [start, end]: [Corner; 2],
        forward: bool,
    ) -> (scx_brep::EdgeId, Sense) {
        let spec = EdgeSpec {
            entity: key,
            curve_entity: key + 1000,
            curve,
            start,
            end,
            same_sense: true,
        };
        let (e, s) = asm
            .add_edge(spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        (e, if forward { s } else { s.reversed() })
    }

    /// A full-turn circle of radius `r` at height `z` about the z axis, as one loop running
    /// the circle's way (`up`) or against it.
    fn ring(asm: &mut Assembler<'_>, key: u64, z: f64, r: f64, up: bool) -> BoundSpec {
        let v = asm.add_vertex(key, Point3::new(r, 0.0, z)).unwrap();
        let use_ = edge(asm, key, circle(z, r), [v, v], up);
        BoundSpec {
            uses: vec![use_],
            outer: false,
            pcurves: Vec::new(),
        }
    }

    fn face(asm: &mut Assembler<'_>, surface: Surface, bounds: Vec<BoundSpec>) {
        asm.add_face(FaceSpec {
            entity: 7,
            shell: 0,
            surface,
            natural: true,
            bounds,
            points: Vec::new(),
        });
    }

    fn cylinder(r: f64) -> Surface {
        let frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn split(asm: &Assembler<'_>) -> Vec<usize> {
        asm.notes
            .iter()
            .filter_map(|n| match n {
                Note::BandsSplit { bands, .. } => Some(*bands),
                _ => None,
            })
            .collect()
    }

    /// Three bands of one cylinder face, the middle one with a window: three faces, the window
    /// with the middle band (the pin's
    /// `a_three_band_cylinder_with_inner_window_assigns_window_to_its_band`).
    #[test]
    fn a_three_band_cylinder_with_inner_window_assigns_window_to_its_band() {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let r = 10.0;
        let mut bounds: Vec<BoundSpec> = [0.0, 4.0, 6.0, 10.0, 12.0, 16.0]
            .into_iter()
            .enumerate()
            .map(|(i, z)| ring(&mut asm, 10 * (i as u64 + 1), z, r, i % 2 == 0))
            .collect();
        // A window on the middle band (z 7..9, angle 0.5..1 rad), clockwise about the outward
        // normal.
        let (t0, t1, z0, z1) = (0.5_f64, 1.0_f64, 7.0, 9.0);
        let pt = |t: f64, z: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), z);
        let v00 = asm.add_vertex(100, pt(t0, z0)).unwrap();
        let v10 = asm.add_vertex(101, pt(t1, z0)).unwrap();
        let v11 = asm.add_vertex(102, pt(t1, z1)).unwrap();
        let v01 = asm.add_vertex(103, pt(t0, z1)).unwrap();
        let line = |a: Point3, b: Point3| Curve::Line(Line::through(a, b).unwrap());
        let bottom = edge(&mut asm, 110, circle(z0, r), [v00, v10], false);
        let top = edge(&mut asm, 111, circle(z1, r), [v01, v11], true);
        let low = edge(
            &mut asm,
            112,
            line(pt(t0, z0), pt(t0, z1)),
            [v00, v01],
            true,
        );
        let high = edge(
            &mut asm,
            113,
            line(pt(t1, z0), pt(t1, z1)),
            [v10, v11],
            false,
        );
        // (t0, z0) up to (t0, z1), along to (t1, z1), down to (t1, z0), back to (t0, z0).
        bounds.push(BoundSpec {
            uses: vec![low, top, high, bottom],
            outer: false,
            pcurves: Vec::new(),
        });
        face(&mut asm, cylinder(r), bounds);
        asm.seams(&mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(split(&asm), [3]);
        let loops: Vec<usize> = asm.faces.iter().map(|f| f.loops.len()).collect();
        assert_eq!(loops, [1, 2, 1], "the window goes with the middle band");
    }

    /// A torus face of two bands round its axis, one across `v = 0`: two faces (the pin's
    /// `a_torus_with_two_bands_in_one_face_splits_across_periodic_v`).
    #[test]
    fn a_torus_with_two_bands_in_one_face_splits_across_periodic_v() {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let (major, minor) = (10.0, 3.0);
        let frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
        let torus = Torus::new(
            frame,
            Length::from_mm(major),
            Length::from_mm(minor),
            Sense::Forward,
        )
        .unwrap();
        // Band 0 is v in [-pi/4, pi/4], across v = 0; band 1 is [3 pi/4, 5 pi/4].
        let bounds = [-1.0, 1.0, 3.0, 5.0]
            .into_iter()
            .enumerate()
            .map(|(i, k)| {
                let v = k * FRAC_PI_4;
                let (r, z) = (major + minor * fmath::cos(v), minor * fmath::sin(v));
                ring(&mut asm, 10 * (i as u64 + 1), z, r, i % 2 == 0)
            })
            .collect();
        face(&mut asm, Surface::Torus(torus), bounds);
        asm.seams(&mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(split(&asm), [2]);
        assert_eq!(asm.faces.len(), 2);
    }

    /// A cone face of an apex cap and a band (the pin's
    /// `a_grooved_cone_with_apex_cap_and_band_in_one_face_splits_and_closes`, its cone face):
    /// two faces, the apex's point bound with the cap, which the seam pass closes through it.
    #[test]
    fn a_cone_face_of_an_apex_cap_and_a_band_splits_at_the_groove() {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        // A 45 degree cone opening along +z, its apex at the origin: radius z at height z.
        let frame = Frame::from_axes(Point3::new(0.0, 0.0, 4.0), X, Z).unwrap();
        let cone = Cone::new(frame, Length::from_mm(4.0), FRAC_PI_4, Sense::Forward).unwrap();
        let apex = asm.add_vertex(5, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let bounds = [(4.0, false), (6.0, true), (10.0, false)]
            .into_iter()
            .enumerate()
            .map(|(i, (z, up))| ring(&mut asm, 10 * (i as u64 + 1), z, z, up))
            .collect();
        asm.add_face(FaceSpec {
            entity: 7,
            shell: 0,
            surface: Surface::Cone(cone),
            natural: true,
            bounds,
            points: vec![apex.id()],
        });
        asm.seams(&mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(split(&asm), [2]);
        // The cap's seam took the apex into the loop it added (a band with the point would
        // have waited on it).
        assert_eq!(asm.faces.len(), 2);
        assert!(asm.faces.iter().all(|f| f.points.is_empty()));
    }

    /// A cone band whose two rims run the same way round its axis, the upper a rational
    /// spline (the exact form of its circle): the upper rim is turned and the band seamed into
    /// one loop (the pin's `a_cone_band_with_a_rational_spline_rim_repairs_winding`).
    #[test]
    fn a_cone_band_with_a_rational_spline_rim_repairs_winding() {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let lower = ring(&mut asm, 10, 0.0, 3.0, true);
        let form = circle(2.0, 5.0)
            .nurbs_form(Extent1d::new(0.0, TAU).unwrap())
            .unwrap();
        let v = asm.add_vertex(20, Point3::new(5.0, 0.0, 2.0)).unwrap();
        let upper = edge(&mut asm, 20, Curve::Nurbs(form.curve), [v, v], true);
        let frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
        let cone = Cone::new(frame, Length::from_mm(3.0), FRAC_PI_4, Sense::Forward).unwrap();
        let upper = BoundSpec {
            uses: vec![upper],
            outer: false,
            pcurves: Vec::new(),
        };
        face(&mut asm, Surface::Cone(cone), vec![lower, upper]);
        asm.seams(&mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(asm.notes, [Note::RimTurned { face: 7 }]);
        assert_eq!(asm.faces.len(), 1);
        assert_eq!(asm.faces.first().map(|f| f.loops.len()), Some(1));
    }

    /// The rim turned is the one with the face beyond it whichever way the surface's `v` runs: a
    /// cylinder, a cone and a ball about +z and about -z, the natural normal outward and, on a
    /// reversed one (a mirror's image), inward. The band lies between z = -3 and z = 3, so its
    /// upper rim runs against +z about an outward normal, and its lower rim with it.
    #[test]
    fn the_rim_with_the_face_beyond_it_is_turned_on_a_reversed_surface_too() {
        let mm = Length::from_mm;
        for axis in [1.0, -1.0] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z * axis).unwrap();
                // The cone's radius grows along +z.
                let half = FRAC_PI_4 * axis * sense.sign();
                for (what, wall, radii) in [
                    (
                        "cylinder",
                        Surface::Cylinder(Cylinder::new(frame, mm(4.0), sense).unwrap()),
                        [4.0, 4.0],
                    ),
                    (
                        "cone",
                        Surface::Cone(Cone::new(frame, mm(5.0), half, sense).unwrap()),
                        [2.0, 8.0],
                    ),
                    (
                        "ball",
                        Surface::Sphere(Sphere::new(frame, mm(5.0), sense).unwrap()),
                        [4.0, 4.0],
                    ),
                ] {
                    for up in [true, false] {
                        let what = format!("{what} about {axis} z, {sense:?}, rims {up}");
                        let doc = Document::default();
                        let mut asm = assembler(&doc);
                        let rims = vec![
                            ring(&mut asm, 10, -3.0, radii[0], up),
                            ring(&mut asm, 20, 3.0, radii[1], up),
                        ];
                        face(&mut asm, wall.clone(), rims);
                        asm.seams(&mut Budget::unlimited(), &Stop::new())
                            .unwrap_or_else(|e| panic!("{what}: {e}"));
                        assert_eq!(asm.notes, [Note::RimTurned { face: 7 }], "{what}");
                        let [f] = asm.faces.as_slice() else {
                            panic!("{what}: {} faces", asm.faces.len())
                        };
                        let runs = |key: u64| {
                            let along = f.loops.iter().flatten().find_map(|&(e, s)| {
                                (asm.edge_in(e)?.entity == key).then_some(s == Sense::Forward)
                            });
                            along.unwrap()
                        };
                        let outward = sense == Sense::Forward;
                        assert_eq!([runs(10), runs(20)], [outward, !outward], "{what}");
                    }
                }
            }
        }
    }

    /// A budget too small for the pairs of edges, or a stop, says nothing of the rims: it is the
    /// error it is, not two rims that meet.
    #[test]
    fn a_budget_that_ends_among_the_rims_is_an_error() {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let rims = vec![
            ring(&mut asm, 10, 0.0, 3.0, true),
            ring(&mut asm, 20, 2.0, 3.0, true),
        ];
        face(&mut asm, cylinder(3.0), rims);
        let apart = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            asm.rims_apart(0, [0, 1], &mut Work::new(&mut budget, stop))
        };
        assert!(matches!(apart(1, &Stop::new()), Ok(true)));
        let short = apart(0, &Stop::new());
        assert!(matches!(short, Err(BuildError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = apart(1, &stop);
        assert!(matches!(stopped, Err(BuildError::Cancelled)), "{stopped:?}");
    }

    /// Two rims winding alike bound the one band between them, and the one with the face beyond
    /// it is turned, only where they are apart and no third rim winds (the pin's
    /// `two_rims_winding_alike_that_meet_or_have_a_third_are_refused`, #36157). On a cylinder and
    /// on an elliptic one written as a spline (semi-axes 3 and 2), above a rim at z = 0:
    /// - a rim in the plane z = 1 - x/3, which touches the first at (3, 0, 0). Its vertex is a
    ///   32nd of a turn on from there, so samples of its turn lie either side of the touch;
    /// - a rim half the allowance above the first;
    /// - a rim at z = 2 with a third one between them.
    #[test]
    fn two_rims_winding_alike_are_one_band_only_apart_and_alone() {
        const HALF: f64 = core::f64::consts::FRAC_1_SQRT_2;
        let around = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let turn = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let net = around.map(|(x, y)| [0.0, 2.0].map(|z| [3.0 * x, 2.0 * y, z]));
        let weights = (0..18).map(|k| if (k / 2) % 2 == 1 { HALF } else { 1.0 });
        let oval = NurbsSurface::new(
            KnotVector::new(2, turn.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, net.concat()).unwrap(),
            Some(Net::new(9, 2, weights.collect()).unwrap()),
        )
        .unwrap()
        .with_periods();
        // A rim's height, its rise towards -x over the semi-axis 3, and where its vertex is.
        let level = |z: f64| (z, 0.0, 0.0);
        let touching = (1.0, 1.0, PI / 16.0);
        let half = 0.5 * assembler(&Document::default()).allowance();
        for (wall, y) in [(cylinder(3.0), 3.0), (Surface::Nurbs(Arc::new(oval)), 2.0)] {
            for forward in [true, false] {
                let read = |rims: &[(f64, f64, f64)]| {
                    let doc = Document::default();
                    let mut asm = assembler(&doc);
                    let mut bounds = Vec::new();
                    for (i, &(z, rise, start)) in rims.iter().enumerate() {
                        let key = 10 * (i as u64 + 1);
                        let (s, c) = (fmath::sin(start), fmath::cos(start));
                        let at = Point3::new(3.0 * c, y * s, z - rise * c);
                        let v = asm.add_vertex(key, at).unwrap();
                        let long = Vec3::new(3.0, 0.0, -rise);
                        let frame =
                            Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(rise, 0.0, 3.0), long);
                        let [a, b] = [long.length(), y].map(Length::from_mm);
                        let rim = if a == b {
                            circle(z, y)
                        } else {
                            Curve::Ellipse(
                                Ellipse::new(frame.unwrap(), a, b, Sense::Forward).unwrap(),
                            )
                        };
                        bounds.push(BoundSpec {
                            uses: vec![edge(&mut asm, key, rim, [v, v], forward)],
                            outer: false,
                            pcurves: Vec::new(),
                        });
                    }
                    face(&mut asm, wall.clone(), bounds);
                    let done = asm.seams(&mut Budget::unlimited(), &Stop::new());
                    (done.is_ok(), asm.notes)
                };
                assert_eq!(
                    read(&[level(0.0), level(2.0)]),
                    (true, vec![Note::RimTurned { face: 7 }]),
                    "apart, semi-axis {y}, forward {forward}"
                );
                for (what, rims) in [
                    ("touching", vec![level(0.0), touching]),
                    ("within the allowance", vec![level(0.0), level(half)]),
                    ("a third", vec![level(0.0), level(2.0), level(1.0)]),
                ] {
                    assert_eq!(
                        read(&rims),
                        (false, vec![]),
                        "{what}, semi-axis {y}, forward {forward}"
                    );
                }
            }
        }
    }

    /// Overlapping, unpaired, mis-ordered or ambiguous layouts keep the face as read, and the
    /// seam pass refuses it (the pin's `invalid_multi_band_loop_layouts_are_refused`; its
    /// slanted-ellipse overlap is not ported here).
    #[test]
    fn invalid_multi_band_loop_layouts_are_refused() {
        let layouts: [&[(f64, bool)]; 5] = [
            // Unpaired, on a cylinder with no pole above.
            &[(0.0, true), (4.0, false), (6.0, true)],
            // Mis-ordered.
            &[(0.0, true), (4.0, true), (6.0, false), (10.0, false)],
            // A cap below on a cylinder, which has no pole.
            &[(0.0, false), (4.0, true), (6.0, false), (10.0, true)],
            // Two of one side on one circle.
            &[(0.0, true), (0.0, true)],
            // Coincident rims.
            &[(0.0, true), (4.0, false), (4.0, true), (10.0, false)],
        ];
        for spec in layouts {
            let doc = Document::default();
            let mut asm = assembler(&doc);
            let bounds = spec
                .iter()
                .enumerate()
                .map(|(i, &(z, up))| ring(&mut asm, 10 * (i as u64 + 1), z, 10.0, up))
                .collect();
            face(&mut asm, cylinder(10.0), bounds);
            let got = asm.seams(&mut Budget::unlimited(), &Stop::new());
            assert!(got.is_err(), "{spec:?}: {:?}", asm.notes);
            assert!(split(&asm).is_empty(), "{spec:?}");
            assert_eq!(asm.faces.len(), 1, "{spec:?}");
        }
    }
}
