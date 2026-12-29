// Written for solidcorex. Apache-2.0.
//! Assemble contiguous strips in their original chart without successively
//! changing the basis of an already merged surface.
use super::{
    Brep, EdgeId, EdgeShape, FaceId, FaceRecord, Ivl, KnotVector, Net, ParamAxis, Strip, Surface,
    U, V, basis, continuation, coordinate, station, transfer,
};
use scx_nurbs_surface::CompatibleSurfaces;
use std::collections::{BTreeMap, BTreeSet};

fn strip(body: &Brep, id: FaceId, axis: ParamAxis) -> Option<&Strip> {
    let Surface::Nurbs(n) = body.face(id)?.surface() else {
        return None;
    };
    (basis::eligible(n)
        && n.degree(axis) >= 2
        && n.knot_vector(axis).point_count() == n.degree(axis) + 1)
        .then_some(n)
}

type Run = BTreeMap<FaceId, FaceRecord>;

// Share the alignment work between independent runs on either side of
// a discontinuity. A run can be consumed only once, by its first visitor.
#[derive(Default)]
pub(in super::super) struct Runs {
    visited: BTreeSet<FaceId>,
    member: BTreeMap<FaceId, usize>,
    groups: Vec<Option<Run>>,
}

impl Runs {
    pub(in super::super) fn take<I: Iterator<Item = (FaceId, EdgeId)>>(
        &mut self,
        body: &Brep,
        root: FaceId,
        axis: ParamAxis,
        next: impl Fn(FaceId) -> I,
    ) -> Option<Run> {
        if !self.visited.contains(&root) {
            for group in collect(body, root, axis, next, &mut self.visited)? {
                self.member
                    .extend(group.keys().map(|&f| (f, self.groups.len())));
                self.groups.push(Some(group));
            }
        }
        self.groups.get_mut(*self.member.get(&root)?)?.take()
    }
}

// Discover a component only through authorized boundary cuts, never by
// spatial proximity. Require one common transverse domain and one
// unbranched interval partition.
fn collect<I: Iterator<Item = (FaceId, EdgeId)>>(
    body: &Brep,
    root: FaceId,
    axis: ParamAxis,
    next: impl Fn(FaceId) -> I,
    visited: &mut BTreeSet<FaceId>,
) -> Option<Vec<Run>> {
    let first = strip(body, root, axis)?;
    let v = first.knot_vector(axis.opposite()).ends();
    let mut ids = Vec::new();
    let mut edges = BTreeMap::new();
    let mut todo = vec![root];
    visited.insert(root);
    while let Some(id) = todo.pop() {
        let f = body.face(id)?.record();
        let (p, q) = strip(body, id, axis)?.knot_vector(axis).ends();
        ids.push((id, p));
        for (b, e) in next(id) {
            let Some(net) = strip(body, b, axis) else {
                continue;
            };
            let g = body.face(b)?.record();
            if g.sides != f.sides || net.knot_vector(axis.opposite()).ends() != v {
                continue;
            }
            let (r, s) = net.knot_vector(axis).ends();
            let at = if q == r {
                q
            } else if p == s {
                p
            } else {
                continue;
            };
            if station(f, e, axis) != Some(at) || station(g, e, axis) != Some(at) {
                continue;
            }
            edges.insert((id, b), e);
            if visited.insert(b) {
                todo.push(b);
            }
        }
    }
    if ids.len() < 2 {
        return None;
    }
    ids.sort_by(|a, b| a.1.total_cmp(&b.1));
    let original = ids
        .iter()
        .map(|&(id, _)| {
            let n = strip(body, id, axis)?;
            Some(if axis == U { n.clone() } else { n.swapped() })
        })
        .collect::<Option<Vec<_>>>()?;
    let zone = body.resolution().zone().mm();
    let degree = original.iter().map(|n| n.degree(U)).max()?;
    let aligned = CompatibleSurfaces::from_surfaces(V, &original)
        .ok()?
        .into_surfaces();
    let nets = aligned
        .into_iter()
        .zip(&original)
        .map(|(new, old)| basis::raised(basis::change(old, V, new, zone)?, degree, zone))
        .collect::<Option<Vec<_>>>()?;
    let joins = |i: usize| -> Option<()> {
        let (first, _) = *ids.get(i)?;
        let (second, at) = *ids.get(i + 1)?;
        let e = *edges.get(&(first, second))?;
        let (a, b) = (original.get(i)?, original.get(i + 1)?);
        if a.knot_vector(U).ends().1 != at {
            return None;
        }
        let EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(curve),
            ..
        } = body.edge(e)?.shape()
        else {
            return None;
        };
        basis::edge_image(curve, b, at).or_else(|| basis::edge_image(curve, a, at))?;
        verify(nets.get(i)?, nets.get(i + 1)?, zone)
    };
    let mut groups = Vec::new();
    let mut start = 0;
    for end in 1..=ids.len() {
        if end < ids.len() && joins(end - 1).is_some() {
            continue;
        }
        if end - start >= 2
            && let Some(run) = transport(body, axis, ids.get(start..end)?, nets.get(start..end)?)
        {
            groups.push(run);
        }
        start = end;
    }
    Some(groups)
}

fn transport(body: &Brep, axis: ParamAxis, ids: &[(FaceId, f64)], nets: &[Strip]) -> Option<Run> {
    let net = assemble(nets)?;
    let target = Surface::Nurbs(if axis == U { net } else { net.swapped() }.into());
    ids.iter()
        .copied()
        .map(|(id, _)| {
            Some((
                id,
                transfer(body, body.face(id)?.record(), &target, [0.; 2])?,
            ))
        })
        .collect()
}

// Include BOTH original boundary rows in the subdivision proof. They
// may have been rounded through different sequences of knot insertions.
// The interval hull covers either choice in the assembled surface.
fn verify(a: &Strip, b: &Strip, zone: f64) -> Option<()> {
    let d = a.degree(U);
    let mut weight = f64::INFINITY;
    let mut span = 0_f64;
    let mut lines = Vec::new();
    let origin = *a.points().get(0, 0)?;
    for j in 0..a.points().ncols() {
        let mut line = Vec::new();
        for n in [a, b] {
            for i in 0..=d {
                let (p, w) = coordinate(n, i, j)?;
                weight = weight.min(w);
                let mut h = [Ivl::from(w); 4];
                for ((v, x), o) in h.iter_mut().zip(p).zip(origin) {
                    *v = continuation::centred(x, o, w);
                    span = span.max(v.mag() / w);
                }
                if i == 0 && !line.is_empty() {
                    let last: &mut [Ivl; 4] = line.last_mut()?;
                    for (v, x) in last.iter_mut().zip(h) {
                        *v = v.hull(x);
                    }
                } else {
                    line.push(h);
                }
            }
        }
        lines.push(line);
    }
    let (lo, at) = a.knot_vector(U).ends();
    let hi = b.knot_vector(U).ends().1;
    continuation::subdivision::proves(&lines, d, (at - lo) / (hi - lo), weight, span, zone)
}

fn assemble(strips: &[Strip]) -> Option<Strip> {
    let first = strips.first()?;
    let d = first.degree(U);
    let mut knots = first.knots(U).to_vec();
    let mut sides = *first.side_origins();
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, n) in strips.iter().enumerate() {
        if i != 0 {
            knots.pop()?;
            knots.extend_from_slice(n.knots(U).get(d + 1..)?);
            let [_, end, lo, hi] = *n.side_origins();
            sides[1] = end;
            sides[2] = sides[2].joined(lo);
            sides[3] = sides[3].joined(hi);
        }
        for u in 0..d + usize::from(i + 1 == strips.len()) {
            for v in 0..n.points().ncols() {
                let (p, w) = coordinate(n, u, v)?;
                points.push(p);
                weights.push(w);
            }
        }
    }
    let u = KnotVector::new(d, knots).ok()?;
    let v = first.knot_vector(V).clone();
    let shape = (u.point_count(), v.point_count());
    let points = Net::new(shape.0, shape.1, points).ok()?;
    if first.is_rational() {
        Strip::remade_homogeneous(
            u,
            v,
            points,
            Net::new(shape.0, shape.1, weights).ok()?,
            sides,
        )
    } else {
        Strip::remade(u, v, points, None, sides)
    }
    .ok()
}
