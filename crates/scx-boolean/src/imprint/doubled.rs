// Written for solidcorex. Apache-2.0.
//! A section doubled by a lying piece (`PF2794`): an operand edge lying on the other
//! operand's face over a stretch beside one of that face's sections, the two joining the
//! same two draft vertices and within coincidence of each other over their whole length, are
//! one edge (Brett's sub-resolution ruling, 12-10, clause (a): entities within
//! `max(res, acc1, acc2)` coincide). Kept apart they bound a two-edge loop of no area on the
//! face and on the operand edge's own face beside it, whose turn no certified area shows
//! (`LoopSense`).
//!
//! The case: a right- and a left-handed thread groove united and cut from a shaft whose end
//! lies where their root edges cross. The union's vertex at the crossing lies `1.37e-6` below
//! the shaft's end; the root helix rises `0.057` a unit there, so a `2.4e-5` stretch of it
//! lies on the end plane beside the plane's section of the root cylinder, both ending at the
//! vertex and where the helix meets the plane.
//!
//! The operand's piece is kept: it already bounds the operand's faces, and the section is
//! dropped from every face it cuts. The kept edge records the measured bound of how far the
//! section stood from it (clause (d)), at least what it recorded before. It stands for the
//! section from then on: a crossing of the face with the operand's faces, so it seeds no
//! class (a lying piece seeds none) and is not kept as a contact along the face (no slit,
//! `BO31b`): where the face's own trace drops it as a cut that dangles, the face passes
//! beside it, which is where the section's surfaces part (clause (b): no edge of four fins).

use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_curve::circle_gap::distance_range;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;

use super::{Build, record_gap};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::FaceFace;
use crate::geom::recorded;

impl Build<'_> {
    /// Folds each section into the lying piece it doubles (module docs). A section is folded
    /// where it cuts the face the piece lies on and a face of the piece's own edge, joins the
    /// piece's two draft vertices, and every point of it is proved within the two edges'
    /// coincidence of the piece ([`apart`]).
    // perf: added work (PF2794): per lying piece inside a face, one scan of that face's cut
    // list for a section with the piece's two ends; only such a pair reads the curves' hulls.
    pub(super) fn doubled(&mut self, ff: &FaceFace) -> Result<(), BooleanError> {
        for l in &ff.lying {
            if l.along.is_some() {
                continue;
            }
            let (_, p) = self.piece_at(l.side, l.edge, l.t.mid())?;
            let mut ends = p.ends;
            ends.sort_unstable();
            if ends[0] == ends[1] {
                continue;
            }
            let Some(own) = self.ops.of(l.side).edge(l.edge) else {
                continue;
            };
            let beside: Vec<_> = own.fins().map(|x| (l.side, x.face)).collect();
            let on = (l.side.other(), l.face);
            let found = self.cut.get(&on).into_iter().flatten().find_map(|&s| {
                // A crossing section only: a tangent one is a contact along its line, which
                // the build keeps as a slit (`BO31b`).
                let i = self.sections.iter().position(|&x| x == s)?;
                if s == p.edge || ff.sections.get(i)?.contact == Contact::Tangent {
                    return None;
                }
                let g = self.geometry(s)?;
                let mut se = g.ends;
                se.sort_unstable();
                let cuts_own = beside
                    .iter()
                    .any(|k| self.cut.get(k).is_some_and(|c| c.contains(&s)));
                (se == ends && cuts_own).then_some(s)
            });
            let Some(s) = found else { continue };
            let (Some(kg), Some(sg)) = (self.geometry(p.edge), self.geometry(s)) else {
                continue;
            };
            let (
                EdgeShape::Curve {
                    curve: kc,
                    interval: kt,
                },
                EdgeShape::Curve {
                    curve: sc,
                    interval: st,
                },
            ) = (&kg.shape, &sg.shape)
            else {
                continue;
            };
            let (ka, sa) = (
                recorded(kg.accuracy.as_deref()),
                recorded(sg.accuracy.as_deref()),
            );
            let reach = self.ops.coincidence(ka, sa);
            let Some(d) = apart(kc, *kt, sc, *st) else {
                continue;
            };
            // `apart` gives a finite bound or none.
            if d > reach {
                continue;
            }
            let had = ka.map_or(0.0, |a| a.length().mm());
            self.draft
                .merge_edge(s, p.edge)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            record_gap(&mut self.draft, p.edge, d.max(had))?;
            for c in self.cut.values_mut() {
                for e in c.iter_mut().filter(|e| **e == s) {
                    *e = p.edge;
                }
                c.sort_unstable();
                c.dedup();
            }
            self.cuts.retain(|&e| e != s);
            // The sections stay in step with stage 4's: the folded one is the piece's edge now.
            for e in self.sections.iter_mut().filter(|e| **e == s) {
                *e = p.edge;
            }
            if let Err(at) = self.folded.binary_search(&p.edge) {
                self.folded.insert(at, p.edge);
            }
            self.made.retain(|&e| e != s);
            for g in self.given.values_mut() {
                g.retain(|x| x.edge != s);
            }
        }
        Ok(())
    }
}

/// A bound on how far any point of `other` over `to` lies from `keep` over `tk`, two curves
/// joining the same two points, on `keep`'s chord frame: a point of `other` whose place along
/// the chord lies between `keep`'s ends has a point of `keep` at the same place (the curve
/// passes every place between its ends), the two at most their distances off the chord
/// apart; past that range, add how far past. The distances are exact for a line, a circle
/// and an ellipse ([`distance_range`]) and read from the hull of a NURBS piece's control
/// points otherwise (which holds the piece). `None` where the chord has no length or a curve
/// no hull.
pub(super) fn apart(keep: &Curve, tk: Extent1d, other: &Curve, to: Extent1d) -> Option<f64> {
    let o = keep.point(tk.min());
    let (len, u) = (keep.point(tk.max()) - o).length_and_unit()?;
    let [_, y, z] = u.as_vec().make_unit_ortho_vectors(None).ok()?;
    let along = u.as_vec();
    let across = [y.as_vec(), z.as_vec()];
    let (_, kx) = spread(keep, tk, o, along, across)?;
    let (oa, ox) = spread(other, to, o, along, across)?;
    let past = (-oa.0).max(oa.1 - len).max(0.0);
    let x = kx + ox;
    let d = (x * x + past * past).sqrt();
    d.is_finite().then_some(d)
}

/// The range of `curve` over `t` along `along` from `o`, and a bound on how far it stands
/// off that line (the two `across` ranges' largest sizes, combined).
fn spread(
    curve: &Curve,
    t: Extent1d,
    o: Point3,
    along: Vec3,
    across: [Vec3; 2],
) -> Option<((f64, f64), f64)> {
    let off = |(lo, hi): (f64, f64)| -> f64 { lo.abs().max(hi.abs()) };
    let ranges = if let Some(a) = distance_range(curve, t, o, along) {
        [
            a,
            distance_range(curve, t, o, across[0])?,
            distance_range(curve, t, o, across[1])?,
        ]
    } else {
        // The hull's points, each within `rounding` of the exact one per coordinate.
        let (points, rounding) = curve.hull_points(t.min(), t.max())?;
        let grow = rounding * 3.0_f64.sqrt();
        let range = |n: Vec3| {
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let d = (*q - o).dot(n);
                    (lo.min(d), hi.max(d))
                });
            (lo - grow, hi + grow)
        };
        [range(along), range(across[0]), range(across[1])]
    };
    let [a, h1, h2] = ranges;
    let (h1, h2) = (off(h1), off(h2));
    let r = (h1 * h1 + h2 * h2).sqrt();
    (a.0.is_finite() && a.1.is_finite() && r.is_finite()).then_some((a, r))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;

    use super::apart;

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::Line(Line::through(a, b).unwrap())
    }

    /// Two lines between nearly the same points: the bound is how far the other stands off
    /// the kept one's line, across and past its ends.
    #[test]
    fn two_lines_apart_by_their_ends() {
        let keep = line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let tk = Extent1d::new(0.0, 1.0).unwrap();
        let other = line(Point3::new(0.0, 0.0, 1e-6), Point3::new(1.0, 0.0, 0.0));
        let to = Extent1d::new(0.0, 1.0).unwrap();
        let d = apart(&keep, tk, &other, to).unwrap();
        assert!((d - 1e-6).abs() < 1e-12, "{d}");
        // Past the kept one's end by 2e-6.
        let other = line(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0 + 2e-6, 0.0, 0.0),
        );
        let d = apart(&keep, tk, &other, to).unwrap();
        assert!((d - 2e-6).abs() < 1e-12, "{d}");
    }

    /// A chord with no length gives no bound.
    #[test]
    fn a_closed_chord_has_no_bound() {
        let keep = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
        let t = Extent1d::new(0.5, 0.5).unwrap();
        assert!(apart(&keep, t, &keep, t).is_none());
    }
}
