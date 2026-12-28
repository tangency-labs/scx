// Written for solidcorex. Apache-2.0.
//! How far the edges an imprint makes end from their vertices (`PF3406`, `PF7510`, `PF7514`).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Draft, EdgeId, EdgeShape, VertexId};
use scx_num::cert::Recorded;
use scx_num::interval::Ivl;
use scx_num::units::Length;

use super::unbounded;
use crate::error::{BooleanDefect, BooleanError};

/// What the made edges ending at one vertex ask of its record.
#[derive(Debug, Clone, Copy, PartialEq)]
struct EndsOff {
    /// The farthest one ends from it, rounded up.
    farthest: f64,
    /// Whether one ends past what finish allows.
    removes: bool,
}

/// What `r` states, in mm; `zone` where it states nothing.
fn stated(r: Option<&Recorded>, zone: f64) -> f64 {
    r.and_then(Recorded::stated)
        .map_or(zone, |acc| acc.length().mm())
}

/// Each vertex an edge of `made` ends off, past what the vertex states. Every end is read
/// against the record the vertex had before any of them widened it, so the answer does not
/// depend on the order of `made`.
///
/// An end's distance is enclosed from the vertex, so its width is the roundings of the distance
/// itself (and, for a NURBS curve, a parabola or a hyperbola, of the coordinates), and it counts
/// where all of the enclosure is past the record. An excess no wider than the enclosure is
/// left unsaid.
fn ends_off(
    draft: &Draft,
    made: &[EdgeId],
    zone: f64,
) -> Result<BTreeMap<VertexId, EndsOff>, BooleanError> {
    let mut out: BTreeMap<VertexId, EndsOff> = BTreeMap::new();
    for &e in made {
        let Some(view) = draft.edge(e) else {
            continue;
        };
        let g = view.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            continue;
        };
        let re = stated(g.accuracy.as_deref(), zone).max(zone);
        for (v, t) in g.ends.iter().zip([interval.min(), interval.max()]) {
            let Some(vv) = draft.vertex(*v) else {
                continue;
            };
            let rv = stated(vv.accuracy(), zone);
            let gap = curve.point(t).distance(vv.point());
            // perf: an enclosure of every end. The plain distance rules none out: far from the
            // origin the curve's point is rounded there before the vertex is taken from it, and
            // may read within the record where the end is past it.
            let off = curve.point_about(Ivl::from(t), vv.point()).norm();
            if !off.is_finite() {
                return Err(unbounded());
            }
            if off.lo <= rv {
                continue;
            }
            let removes = off.lo > re + rv.max(zone);
            let at = out.entry(*v).or_insert(EndsOff {
                farthest: 0.0,
                removes: false,
            });
            at.farthest = at.farthest.max(off.hi).max(gap);
            at.removes |= removes;
        }
    }
    Ok(out)
}

/// Widens each vertex an edge of `made` ends off to the farthest such end ([`ends_off`]), and
/// gives those with an end past what finish allows, each once with its widened record.
pub(super) fn widen(
    draft: &mut Draft,
    made: &[EdgeId],
    zone: f64,
) -> Result<Vec<(VertexId, f64)>, BooleanError> {
    let mut reached = Vec::new();
    for (v, off) in ends_off(draft, made, zone)? {
        let rec = draft
            .vertex_mut(v)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        scx_brep::op::rewrite(
            &mut rec.accuracy,
            Some(
                Recorded::measured(Length::from_mm(off.farthest))
                    .map(Arc::new)
                    .ok_or_else(unbounded)?,
            ),
        );
        if off.removes {
            reached.push((v, off.farthest));
        }
    }
    Ok(reached)
}

#[cfg(test)]
mod tests {
    use scx_brep::{EdgeGeom, VertexRecord};
    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    const Z: f64 = 1e-5;

    /// A 1 mm edge along x whose curve starts `gap` above `v` in z and ends on its own vertex.
    fn edge_off(draft: &mut Draft, v: VertexId, gap: f64) -> EdgeId {
        let p = draft.vertex(v).unwrap().point();
        let from = Point3::new(p.x, p.y, p.z + gap);
        let line = Curve::Line(Line::new(from, Vec3::X).unwrap());
        let end = draft
            .add_vertex(VertexRecord::new(line.point(1.0)))
            .unwrap();
        let shape = EdgeShape::Curve {
            curve: line,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        draft.add_edge(EdgeGeom::new(shape, [v, end])).unwrap()
    }

    fn states(draft: &Draft, v: VertexId) -> Option<f64> {
        let r = draft.vertex(v).unwrap().accuracy()?;
        Some(r.stated().unwrap().length().mm())
    }

    /// Two edges end 1.5 and 2.25 resolutions off a vertex with no record. The second is past
    /// what finish allows (two resolutions) whichever is read first: one region removed, at the
    /// farther end. Judged by a vertex the first had already widened, it was not.
    #[test]
    fn an_end_is_judged_by_the_record_its_vertex_had_in_both_orders() {
        for gaps in [[1.5 * Z, 2.25 * Z], [2.25 * Z, 1.5 * Z]] {
            let mut draft = Draft::new();
            let v = draft
                .add_vertex(VertexRecord::new(Point3::new(3.0, 4.0, 0.0)))
                .unwrap();
            let made = gaps.map(|gap| edge_off(&mut draft, v, gap));
            let reached = widen(&mut draft, &made, Z).unwrap();
            let [(w, far)] = reached[..] else {
                panic!("{gaps:?}: {reached:?}")
            };
            assert_eq!(w, v, "{gaps:?}");
            assert!((far - 2.25 * Z).abs() < 1e-18, "{gaps:?}: {far:e}");
            assert_eq!(states(&draft, v), Some(far), "{gaps:?}");
        }
    }

    /// The same two ends below what finish allows widen the vertex and remove nothing.
    #[test]
    fn ends_finish_allows_widen_and_remove_nothing_in_both_orders() {
        for gaps in [
            [1.5 * Z, 1.75 * Z],
            [1.75 * Z, 1.5 * Z],
            [1.75 * Z, 0.5 * Z],
        ] {
            let mut draft = Draft::new();
            let v = draft
                .add_vertex(VertexRecord::new(Point3::new(3.0, 4.0, 0.0)))
                .unwrap();
            let made = gaps.map(|gap| edge_off(&mut draft, v, gap));
            assert_eq!(widen(&mut draft, &made, Z).unwrap(), [], "{gaps:?}");
            let far = states(&draft, v).unwrap();
            assert!((far - 1.75 * Z).abs() < 1e-18, "{gaps:?}: {far:e}");
        }
    }

    /// An edge closed on one vertex, its curve's two ends 1.5 and 2.25 resolutions off it: a
    /// circle arc that stops short of its start, run both ways.
    #[test]
    fn a_closed_edge_s_two_ends_are_judged_by_one_record() {
        // A unit circle in the xy plane about the origin, the vertex on the x axis outside it by
        // 1.5 Z: the end at angle a stands sqrt((1.5 Z)^2 + a^2) off to first order.
        let circle = Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        let short = (2.25_f64 * 2.25 - 1.5 * 1.5).sqrt() * Z;
        let tau = core::f64::consts::TAU;
        for (lo, hi) in [(0.0, tau - short), (short, tau)] {
            let mut draft = Draft::new();
            let v = draft
                .add_vertex(VertexRecord::new(Point3::new(1.0 + 1.5 * Z, 0.0, 0.0)))
                .unwrap();
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(lo, hi).unwrap(),
            };
            let e = draft.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
            let reached = widen(&mut draft, &[e], Z).unwrap();
            let [(w, far)] = reached[..] else {
                panic!("from {lo}: {reached:?}")
            };
            assert_eq!(w, v);
            // The arc's sagitta moves the distance by less than short^2.
            assert!((far - 2.25 * Z).abs() < 1e-9, "from {lo}: {far:e}");
            assert_eq!(states(&draft, v), Some(far));
        }
    }

    /// 2^31 mm out, `gamma(64)` of a coordinate is 1.5 resolutions. The edge stands off along z,
    /// whose coordinates are small, so an excess of a twentieth of a resolution is still said.
    #[test]
    fn an_excess_far_from_the_origin_is_said() {
        let far_out = 2_147_483_648.0_f64;
        let mut draft = Draft::new();
        let at = |z| VertexRecord::new(Point3::new(far_out, far_out, z));
        let v = draft.add_vertex(at(0.0)).unwrap();
        let w = draft.add_vertex(at(8.0)).unwrap();
        let made = [
            edge_off(&mut draft, v, 1.05 * Z),
            edge_off(&mut draft, w, 0.95 * Z),
        ];
        assert_eq!(widen(&mut draft, &made, Z).unwrap(), []);
        let said = states(&draft, v).unwrap();
        assert!((said - 1.05 * Z).abs() < 1e-18, "{said:e}");
        assert_eq!(states(&draft, w), None);
    }

    /// 2^31 mm out, a line's point is rounded to `2^-21` before the vertex is taken from it: an
    /// end 1.0037e-5 off its vertex reads 9.81e-6, within the resolution. It is said there as in
    /// the same place at the origin, and is no removal.
    #[test]
    fn an_end_past_its_vertex_is_said_where_its_rounded_point_is_not() {
        let t = 20.49 / 2_097_152.0;
        let exact = (t * t + 2.3e-6 * 2.3e-6_f64).sqrt();
        for (x, reads_within) in [(2_147_483_664.0, true), (0.0, false)] {
            let mut draft = Draft::new();
            let at = Point3::new(x, 0.0, 0.0);
            let v = draft.add_vertex(VertexRecord::new(at)).unwrap();
            let line = Curve::Line(Line::new(Point3::new(x, 2.3e-6, 0.0), Vec3::X).unwrap());
            assert_eq!(line.point(t).distance(at) <= Z, reads_within, "{x}");
            let end = VertexRecord::new(line.point(1.0));
            let end = draft.add_vertex(end).unwrap();
            let shape = EdgeShape::Curve {
                curve: line,
                interval: Extent1d::new(t, 1.0).unwrap(),
            };
            let e = draft.add_edge(EdgeGeom::new(shape, [v, end])).unwrap();
            assert_eq!(widen(&mut draft, &[e], Z).unwrap(), [], "{x}");
            let said = states(&draft, v).unwrap();
            assert!((said - exact).abs() < 1e-18, "{x}: {said:e}");
            assert_eq!(states(&draft, end), None, "{x}");
        }
    }
}
