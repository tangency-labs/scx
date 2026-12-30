// Written for solidcorex. Apache-2.0.
//! Replace every spine with two trims. Reuse the same IDs on subsequent edits.
use super::{Rails, U};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin, UseGeom,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::{extent1d::Extent1d, frame::Sense, vector2d::Point2, vector3d::Point3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use std::sync::Arc;
type R<T> = Result<T, String>;
use scx_brep::VertexId;
#[derive(Clone, Debug)]
pub struct Layout {
    source: Arc<Rim>,
    pairs: Vec<([VertexId; 2], [EdgeId; 2])>,
    seam: EdgeId,
    pub(super) sheet: FaceId,
}
fn corner(
    d: &mut scx_brep::Draft,
    prev: Option<VertexId>,
    point: Point3,
    origin: Origin,
) -> R<VertexId> {
    if let Some(id) = prev {
        *d.vertex_mut(id).ok_or("absent corner")? = VertexRecord::new(point);
        return Ok(id);
    }
    let v = d
        .add_vertex(VertexRecord::new(point))
        .map_err(|e| format!("{e:?}"))?;
    d.derive(v, origin).map_err(|e| format!("{e:?}"))?;
    Ok(v)
}
fn boundary(
    d: &mut scx_brep::Draft,
    prev: Option<EdgeId>,
    record: EdgeGeom,
    origin: Origin,
) -> R<EdgeId> {
    if let Some(id) = prev {
        let e = d.edge_mut(id).ok_or("absent rail")?;
        if e.ends != record.ends {
            return Err("rail mismatch".into());
        }
        *e = record;
        return Ok(id);
    }
    let id = d.add_edge(record).map_err(|e| format!("{e:?}"))?;
    d.derive(id, origin).map_err(|e| format!("{e:?}"))?;
    Ok(id)
}

fn interval(a: f64, b: f64) -> R<Extent1d> {
    if !(a < b && a.is_finite() && b.is_finite()) {
        return Err("empty or non-finite interval".into());
    }
    Extent1d::new(a, b).ok_or_else(|| "interval".into())
}
fn geom(curve: Curve2, span: Extent1d) -> UseGeom {
    UseGeom::Pcurve {
        curve,
        interval: span,
    }
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<Curve2> {
    Ok(Curve2::Line(
        Line2::through(Point2::from_array(a), Point2::from_array(b))
            .map_err(|e| format!("{e:?}"))?,
    ))
}
fn rail_piece(
    d: &mut scx_brep::Draft,
    face: FaceId,
    old: EdgeId,
    prior: Option<EdgeId>,
    address: (usize, usize),
    ends: [VertexId; 2],
    span: Extent1d,
    curve: Curve,
    pcurve: Curve2,
) -> R<EdgeId> {
    let id = boundary(
        d,
        prior,
        EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: span,
            },
            ends,
        ),
        Origin::Face(face),
    )?;
    if let Some(old) = prior {
        // A second drag keeps the same id and sense. Mutating the trim
        // alone cannot add or remove a fin and needs no adjacency diff.
        let slot = d
            .face_mut(face)
            .and_then(|r| r.loops.get_mut(address.0))
            .and_then(|r| r.uses.get_mut(address.1))
            .ok_or("lost support")?;
        if slot.edge != old || id != old {
            return Err("unexpected rail id".into());
        }
        slot.geom = geom(pcurve, span);
        return Ok(id);
    }
    let count = d
        .edit_face(face, |f| {
            let mut count = 0;
            for lp in &mut f.loops {
                for u in &mut lp.uses {
                    if u.edge == old {
                        *u = EdgeUse::new(id, u.sense, geom(pcurve.clone(), span));
                        count += 1;
                    }
                }
            }
            count
        })
        .ok_or("absent support")?;
    if count != 1 {
        return Err("ambiguous support".into());
    }
    Ok(id)
}
#[derive(Debug)]
struct Junction {
    vertex: VertexId,
    seam: EdgeId,
    line: Line2,
    at_start: bool,
}
#[derive(Debug)]
struct Rim {
    cap: FaceId,
    walls: Vec<FaceId>,
    addresses: Vec<((usize, usize), (usize, usize))>,
    joints: Vec<Junction>,
}
impl Rim {
    fn read(b: &Brep, ordered: &[(EdgeId, f64)]) -> R<Self> {
        let n = ordered.len();
        let mut joints = Vec::with_capacity(n);
        let mut walls = Vec::with_capacity(n);
        let mut at = Vec::with_capacity(n);
        let mut seen = std::collections::BTreeSet::new();
        let mut cap = None;

        for (i, &(e, _)) in ordered.iter().enumerate() {
            let edge = b.edge(e).ok_or("absent edge")?;
            let next = b
                .edge(ordered.get((i + 1) % n).ok_or("missing next edge")?.0)
                .ok_or("next")?;
            if !seen.insert(e) || edge.ends()[1] != next.ends()[0] || edge.fins().len() != 2 {
                return Err("chain not oriented".into());
            }
            let plane = edge
                .uses()
                .find(|u| matches!(u.face().surface(), Surface::Plane(_)))
                .ok_or("missing cap")?;
            let side = edge
                .uses()
                .find(|u| matches!(u.face().surface(), Surface::Nurbs(_)))
                .ok_or("missing wall")?;
            if plane.sense() != Sense::Forward || cap.is_some_and(|id| id != plane.face().id()) {
                return Err("different or reversed caps".into());
            }
            cap = Some(plane.face().id());
            if plane.lp().len() != n || plane.lp().index() != 0 || plane.face().loops().len() != 1 {
                return Err("cap is not simple".into());
            }
            let mut expected = side.face().record().sides;
            if side.sense() == Sense::Forward {
                expected.swap(0, 1);
            }
            if expected != plane.face().record().sides {
                return Err("sides mismatch".into());
            }
            walls.push(side.face().id());
            at.push((
                (side.lp().index(), side.position()),
                (plane.lp().index(), plane.position()),
            ));
            let old = edge.start().id();
            let incoming = ordered
                .get((i + n - 1) % n)
                .ok_or("missing previous edge")?
                .0;
            let mut remaining = edge
                .start()
                .edges()
                .filter(|s| s.id() != e && s.id() != incoming);
            let long = remaining.next().ok_or("no remaining edge")?;
            if remaining.next().is_some() || long.fins().len() != 2 {
                return Err("multiple side edges".into());
            }
            let use_on_wall = long
                .uses_on(|f| f.id() == side.face().id())
                .next()
                .ok_or("missing seam on support")?;
            let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } = use_on_wall.geom()
            else {
                return Err("nonlinear seam".into());
            };

            joints.push(Junction {
                vertex: old,
                seam: long.id(),
                line: *l,
                at_start: long.ends()[0] == old,
            });
        }
        Ok(Self {
            cap: cap.ok_or("missing cap")?,
            walls,
            addresses: at,
            joints,
        })
    }
}

pub(super) fn insert(
    b: &Brep,
    d: &mut scx_brep::Draft,
    ordered: &[(EdgeId, f64)],
    end: f64,
    r: &Rails,
    prior: Option<&Layout>,
) -> R<Layout> {
    let n = ordered.len();
    if n < 2 {
        return Err("no chain".into());
    }
    if !r.bounds.clean(b.resolution().zone().mm())
        || ordered.first().ok_or("empty rim")?.1 != 0.
        || end != 1.
        || r.net.period(U) != Some(end)
    {
        return Err("invalid closed band".into());
    }

    let source = match prior {
        Some(layout) => layout.source.clone(),
        None => Arc::new(Rim::read(b, ordered)?),
    };
    let tol = b.resolution().zone().mm();
    let cap = source.cap;
    let previous = |i: usize| {
        prior
            .map(|p| p.pairs.get(i).ok_or("incomplete layout"))
            .transpose()
    };
    let at = &source.addresses;
    let walls = &source.walls;
    let mut corners = Vec::with_capacity(n);
    let mut pairs = Vec::with_capacity(n);
    for (i, &(_, t)) in ordered.iter().enumerate() {
        let Junction {
            vertex: old,
            seam,
            line: l,
            at_start,
        } = *source.joints.get(i).ok_or("missing seam")?;
        let long = b.edge(seam).ok_or("lost original seam")?;
        let uv = r
            .wall
            .support
            .point(t, Approach::Above)
            .map_err(|e| format!("{e:?}"))?;
        let cut = if l.direction().x == 0. && l.direction().y != 0. && l.origin().x == uv[0] {
            (uv[1] - l.origin().y) / l.direction().y
        } else if l.direction().y == 0. && l.direction().x != 0. && l.origin().y == uv[1] {
            (uv[0] - l.origin().x) / l.direction().x
        } else {
            return Err("rail misses parametric seam".into());
        };
        let EdgeShape::Curve {
            curve,
            interval: span,
        } = long.shape()
        else {
            return Err("collapsed".into());
        };
        if !(span.min() < cut && cut < span.max()) {
            return Err("outside retained seam".into());
        }
        let at = curve.point(cut);
        let p = r
            .wall
            .space
            .point(t, Approach::Above)
            .map_err(|e| format!("{e:?}"))?;
        let gap = (at - Point3::from_array(p)).length();
        if !gap.is_finite() || gap > tol {
            return Err("seam misses rail".into());
        }
        let v = corner(d, previous(i)?.map(|p| p.0[0]), at, Origin::Edge(long.id()))?;
        let cap_point = r
            .plane
            .space
            .point(t, Approach::Above)
            .map_err(|e| format!("{e:?}"))?;
        let p = corner(
            d,
            previous(i)?.map(|p| p.0[1]),
            Point3::from_array(cap_point),
            Origin::Face(cap),
        )?;
        let l = d.edge_mut(long.id()).ok_or("missing seam")?;
        let EdgeShape::Curve {
            curve: present,
            interval: retained,
        } = &l.shape
        else {
            return Err("missing untrimmed curve".into());
        };
        if present != curve {
            return Err("support changed".into());
        }
        let shorter = if at_start {
            interval(cut, retained.max())?
        } else {
            interval(retained.min(), cut)?
        };
        if at_start {
            l.ends[0] = v;
        } else {
            l.ends[1] = v;
        }
        l.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: shorter,
        };
        for u in long.uses() {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return Err("point seam".into());
            };
            let slot = d
                .face_mut(u.face().id())
                .ok_or("wall")?
                .loops
                .get_mut(u.lp().index())
                .ok_or("loop")?
                .uses
                .get_mut(u.position())
                .ok_or("use")?;
            if slot.edge != long.id() {
                return Err("edge remapped".into());
            }
            slot.geom = geom(curve.clone(), shorter);
        }
        corners.push((old, v, p));
    }
    let mut wall = Vec::with_capacity(2 * n + 2);
    let mut plane = Vec::with_capacity(n);
    let mut cap_updates = Vec::with_capacity(n);
    let wc = Curve::Nurbs(Arc::clone(&r.wall.space));
    let wp = Curve2::Nurbs(Arc::clone(&r.wall.support));
    let pc = Curve::Nurbs(Arc::clone(&r.plane.space));
    let pp = Curve2::Nurbs(Arc::clone(&r.plane.support));
    let low = line([0., 0.], [1., 0.])?;
    let high = line([0., 1.], [1., 1.])?;
    for (i, &(e, t)) in ordered.iter().enumerate() {
        let span = interval(t, ordered.get(i + 1).map_or(end, |x| x.1))?;
        let (_, a, b) = *corners.get(i).ok_or("missing corner")?;
        let (_, c, z) = *corners.get((i + 1) % n).ok_or("missing next corner")?;
        let w = rail_piece(
            d,
            *walls.get(i).ok_or("missing wall")?,
            e,
            previous(i)?.map(|p| p.1[0]),
            at.get(i).ok_or("missing address")?.0,
            [a, c],
            span,
            wc.clone(),
            wp.clone(),
        )?;
        let p = boundary(
            d,
            previous(i)?.map(|q| q.1[1]),
            EdgeGeom::new(
                EdgeShape::Curve {
                    curve: pc.clone(),
                    interval: span,
                },
                [b, z],
            ),
            Origin::Face(cap),
        )?;
        let original = previous(i)?.map_or(e, |q| q.1[1]);
        if prior.is_some() && p != original {
            return Err("unexpected cap id".into());
        }
        cap_updates.push((at.get(i).ok_or("missing address")?.1, original, p, span));
        pairs.push(([a, b], [w, p]));
        wall.push(EdgeUse::new(w, Sense::Forward, geom(low.clone(), span)));
        plane.push(EdgeUse::new(p, Sense::Reversed, geom(high.clone(), span)));
    }
    // The full cap is one edit. Diffing all of its fins per rail would
    // be quadratic in the number of segments.
    let patch = |rec: &mut FaceRecord| -> R<()> {
        for ((lp, k), old, id, span) in cap_updates {
            let u = rec
                .loops
                .get_mut(lp)
                .and_then(|l| l.uses.get_mut(k))
                .ok_or("invalid cap address")?;
            if u.edge != old || u.sense != Sense::Forward {
                return Err("cap remapped".into());
            }
            *u = EdgeUse::new(id, u.sense, geom(pp.clone(), span));
        }
        Ok(())
    };
    if prior.is_some() {
        patch(d.face_mut(cap).ok_or("missing cap")?)?;
    } else {
        d.edit_face(cap, patch).ok_or("missing cap")??;
    }
    let start = ordered.first().ok_or("empty rim")?.1;
    let section = r.net.iso(U, start).map_err(|e| format!("{e:?}"))?;
    let range = section.domain();
    let (old, a, p) = *corners.first().ok_or("missing first corner")?;
    let seam = boundary(
        d,
        prior.map(|p| p.seam),
        EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(section)),
                interval: range,
            },
            [a, p],
        ),
        Origin::Vertex(old),
    )?;
    wall.push(EdgeUse::new(
        seam,
        Sense::Forward,
        geom(line([end, 0.], [end, 1.])?, range),
    ));
    wall.extend(plane.into_iter().rev());
    wall.push(EdgeUse::new(
        seam,
        Sense::Reversed,
        geom(line([start, 0.], [start, 1.])?, range),
    ));
    let record = FaceRecord::new(
        Surface::Nurbs(Arc::clone(&r.net)),
        b.face(cap).ok_or("cap")?.record().sides,
        vec![LoopRecord::new(wall)],
    );
    let sheet = if let Some(prev) = prior {
        let slot = d.face_mut(prev.sheet).ok_or("missing band")?;
        if slot.loops != record.loops || slot.sides != record.sides {
            return Err("strip topology changed".into());
        }
        slot.surface = record.surface;
        prev.sheet
    } else {
        let f = d.add_face(record).map_err(|e| format!("{e:?}"))?;
        for &(e, _) in ordered {
            d.derive(f, Origin::Edge(e)).map_err(|e| format!("{e:?}"))?;
            d.remove_edge(e).ok_or("missing spine")?;
        }
        for (v, _, _) in corners {
            d.remove_vertex(v).ok_or("old corner")?;
        }
        f
    };
    Ok(Layout {
        source,
        pairs,
        seam,
        sheet,
    })
}
