// Written for solidcorex. Apache-2.0.
//! A smooth body of closed-form faces offset whole (row `PT16`, research 88 "PT16 as built"):
//! every face of the body asked at one distance, every face a plane, cylinder, cone, sphere or
//! torus, and every edge one where its two faces share a tangent plane (a rounded box: its
//! rounds and corner balls tangent to its sides). The offset of such a body is the offset of
//! one smooth closed surface, so it keeps the body's topology: each face goes on its offset
//! surface ([`crate::offset_surface`]'s closed form), its pcurves under the offset's
//! [`UvMap`](scx_surface::UvMap), each edge on the offset of its curve and each vertex moved
//! along the shared normal. This is the extension of the revolutions' carry (`CO22`,
//! `crate::revolved`) to bodies whose faces are not about one axis, and the shape the pin's
//! general executive gives such a body (its edges and vertices kept, the rounds' radii less
//! the distance).
//!
//! **The edges.** An edge's offset is its points moved by `w(t) = d n(t)`, `n` the shared unit
//! normal, read from one of its faces. A line whose `w` is one vector is that line moved by
//! it; a circle whose `w` is `a z + b ρ(t)` (`z` its axis, `ρ(t)` the way out from its
//! centre) with `a` and `b` constant is the circle of radius `R + b` about the centre moved by
//! `a z`. Both keep the edge's parameter. Any other edge, or one whose offset does not lie on
//! both its faces' new surfaces at [`SAMPLES`] points to the zone, is not carried, and the
//! body falls through to the face-by-face join unchanged. That two far parts of the offset do
//! not meet is the executive's gate.
//!
//! **Tangent edges on nets** (row `PF81`). The same carry, edge by edge, serves the
//! face-by-face join where a net meets a face at a tangent edge (a shelled spline prism's
//! cavity sides): the faces' offsets touch along the moved edge, so their section has no
//! transverse branch to trace. [`moved_edges`] gives the join those edges' moved lines and
//! circles, checked on both new surfaces at `SAMPLES` points, and the replacement takes
//! them as given instead of intersecting. Two closed-form faces whose offsets are one surface
//! (the coplanar walls of a swept or extruded body's runs, row `PF1431`) touch all over and have
//! no section either: their edge is carried the same way, as the pin's `EdgeuseOffset` mates
//! every tangent sector and leaves the pair out of the merge's intersections.
//!
//! **Near-tangent spline edges on nets** (row `PF2212`, the pin's tangent sector). A spline
//! edge between a face on a plane, cylinder or sphere and a face on a net whose normals there
//! agree only within the pin's tangent-sector angle ([`TANGENT_SECTOR`], half a degree), not
//! to the zone (a `patch_loop` G2 fill is tangent to its rounds to about 0.05 degrees), is
//! carried too, as the pin's `EdgeuseOffset` extends every tangent sector rather than meeting
//! it: the edge moved along the quadric's normal ([`moved_on_quadric`], exact on its offset).
//! It then lies off the net's offset by about `|d|` times the angle; that gap is proved
//! ([`scx_surface::pcurve_edge_gap`] of the net face's own pcurve, which the net shares,
//! against the moved curve; [`scx_surface::curve_surface_gap`] on the quadric's side) and
//! recorded as the edge's accuracy, `Certified` ([`Claim::CurveOnSurfaces`]). The carry is
//! refused past the pin's own limit, `|d|` times the chord of the tangent-sector angle plus
//! the edge's old accuracy. The margins read the same stations ([`near_tangent`]): such a side
//! of the net needs no room (`crate::margin`).
//!
//! **Cost.** A body with an asked face missing, two distances or a face of another kind is
//! turned down on one pass over its faces. Otherwise each face's closed-form offset (O(1)) and,
//! per edge, `SAMPLES` points on its faces: a box's first sharp edge turns it down.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, Surface, UvMap, curve_surface_gap, pcurve_edge_gap};

use crate::error::OffsetError;
use crate::faces::offsets_by;
use crate::surface::offset_over;

/// Points read along each edge to check it on its faces' new surfaces.
const SAMPLES: usize = 9;

/// The angle within which the pin takes an edge's two faces as a tangent sector, radians:
/// the fork's half a degree (`OffsetGeometryCreation::default_tangency_tol_radians`,
/// tangency-labs/smlib@2e1bb8c), row `PF2212`.
pub(crate) const TANGENT_SECTOR: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// Whether two faces' moves `wa` and `wb` at one station of their edge (each its distance
/// times its outward unit normal) are a near-tangent carry (module docs, row `PF2212`): the
/// same distance, to `tol`, along normals within [`TANGENT_SECTOR`] of each other. Moves
/// alike to `tol` are one too. The margins and [`moved_edges`] read the same test.
pub(crate) fn near_tangent(wa: Vec3, wb: Vec3, tol: f64) -> bool {
    let (la, lb) = (wa.length(), wb.length());
    let chord = 2.0 * scx_num::fmath::sin(0.5 * TANGENT_SECTOR);
    (wa - wb).length() <= tol || ((la - lb).abs() <= tol && (wa - wb).length() <= chord * la)
}

/// Whether the edge `curve` between faces on `a` and `b` is one a near-tangent carry may take
/// (module docs): a spline, one face on a plane, cylinder or sphere ([`moved_on_quadric`]'s
/// kinds) and the other on a net.
pub(crate) fn near_tangent_kinds(curve: &Curve, a: &Surface, b: &Surface) -> bool {
    let quadric = |s: &Surface| {
        matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        )
    };
    let net = |s: &Surface| matches!(s, Surface::Nurbs(_));
    matches!(curve, Curve::Nurbs(_))
        && curve.as_line().is_none()
        && ((quadric(a) && net(b)) || (net(a) && quadric(b)))
}

/// The carried body: the body with every face offset, what changed, and the work charged.
pub(crate) struct Carried {
    pub body: Brep,
    pub changes: Changes,
    pub work: u64,
}

/// `body` offset whole by the one distance of `asks` (module docs); `None` where it is not
/// such a body, or an edge is not carried.
///
/// # Errors
///
/// [`OffsetError::Stopped`].
pub(crate) fn carry(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Carried>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    if asks.len() != body.faces().len()
        || asks.iter().any(|&(_, a)| a != d)
        || body.faces().any(|f| {
            !matches!(
                f.surface(),
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            )
        })
    {
        return Ok(None);
    }
    let aim = body.resolution().approx().mm();
    let tol = body.resolution().zone().mm();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let Ok(made) = offsets_by(body, asks, stop, |face, along| {
        offset_over(
            face.surface(),
            along,
            || face.uv_extent(),
            aim,
            &mut budget,
            stop,
        )
    }) else {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        return Ok(None);
    };
    // Each face's new surface, its uv map and its distance along its natural normal.
    let new: BTreeMap<FaceId, (Surface, UvMap, f64)> = made
        .into_iter()
        .map(|(f, _, along, o)| (f, (o.surface, o.map, along.mm())))
        .collect();
    let mut edges: BTreeMap<EdgeId, EdgeShape> = BTreeMap::new();
    let mut ends: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let uses: Vec<_> = edge.uses().collect();
        let Some(first) = uses.first() else {
            return Ok(None);
        };
        let Some((_, _, along)) = new.get(&first.face().id()) else {
            return Ok(None);
        };
        let UseGeom::Pcurve { curve: pc, .. } = first.geom() else {
            return Ok(None);
        };
        let old = first.face().surface();
        // the move of the edge's point at `t`
        let w = |t: f64| -> Option<Vec3> {
            Some(old.normal(pc.point(t), [Approach::Above; 2])?.as_vec() * *along)
        };
        let ts = samples(*interval);
        let Some(moved) = moved_curve(curve, &ts, &w, tol) else {
            return Ok(None);
        };
        for u in &uses {
            let (UseGeom::Pcurve { curve: pc, .. }, Some((s, map, _))) =
                (u.geom(), new.get(&u.face().id()))
            else {
                return Ok(None);
            };
            if ts
                .iter()
                .any(|&t| (s.point(map.apply(pc.point(t))) - moved.point(t)).length() > tol)
            {
                return Ok(None);
            }
        }
        if !put(
            &mut ends,
            edge.start().id(),
            moved.point(interval.min()),
            tol,
        ) || !put(&mut ends, edge.end().id(), moved.point(interval.max()), tol)
        {
            return Ok(None);
        }
        edges.insert(
            edge.id(),
            EdgeShape::Curve {
                curve: moved,
                interval: *interval,
            },
        );
    }
    let mut edit = body.edit();
    for (f, (s, map, _)) in new {
        let Some(rec) = edit.face_mut(f) else {
            return Ok(None);
        };
        rec.surface = s;
        for lp in &mut rec.loops {
            for u in &mut lp.uses {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    return Ok(None);
                };
                let Some(mapped) = mapped(curve, &map) else {
                    return Ok(None);
                };
                u.geom = UseGeom::Pcurve {
                    curve: mapped,
                    interval: *interval,
                };
            }
        }
    }
    for (e, shape) in edges {
        let Some(rec) = edit.edge_mut(e) else {
            return Ok(None);
        };
        rec.shape = shape;
    }
    for (v, p) in ends {
        let Some(rec) = edit.vertex_mut(v) else {
            return Ok(None);
        };
        rec.point = p;
    }
    let Ok((made, changes)) = edit.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(Carried {
        body: made,
        changes,
        work: budget.used(),
    }))
}

/// The new curves of `body`'s edges on a net that are their old ones moved along a face's
/// normal, for the join to take as given, and the records of those whose gap from a face is
/// past the zone. Each is a line or circle ([`moved_curve`]) that lies on both faces' new
/// surfaces at [`SAMPLES`] points, to the zone, or a spline carried near-tangent (module docs,
/// row `PF2212`, [`carried_near_tangent`]) with its proved gap recorded. Two kinds are:
///
/// - **A tangent edge** (row `PF81`): both faces are moved, one of them on a surface with no
///   closed form (a net), and their moves `w(t) = along n(t)` agree at those points to the
///   zone. The pin extends such an edge (its tangent sector) rather than intersecting its
///   faces' offsets, which touch along it.
/// - **A square edge** (row `PF773`): one face is on a net and the other's new surface holds
///   the edge moved along the net face's normal, as a flat through a ball's centre does. The
///   section of the two is that curve, read without a trace, which a net's pole stops.
///
/// `alongs` is each moved face's distance along its natural normal. An end at a pole is not
/// read for `w` (the normal there is the net's rounding), only for where the curve lies. Any
/// other edge is left to the replacement's section.
pub(crate) fn moved_edges(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    new: &BTreeMap<FaceId, &Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>) {
    let tol = body.resolution().zone().mm();
    let mut records = BTreeMap::new();
    let analytic = |s: &Surface| {
        matches!(
            s,
            Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
        )
    };
    let mut given = BTreeMap::new();
    // The images taken so far of each closed curve between two faces: the source curve, its
    // faces, and its image (one closed rim cut into several edges, #24625).
    let mut rims: Vec<(Curve, [FaceId; 2], Curve)> = Vec::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        // A loft stores a straight ruling as a net's column: it is read as the line it is.
        let line = curve.as_line().map(Curve::Line);
        let curve = line.as_ref().unwrap_or(curve);
        let closed = matches!(curve, Curve::Line(_) | Curve::Circle(_));
        if !closed && !matches!(curve, Curve::Nurbs(_)) {
            continue;
        }
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        let (sa, sb) = (
            new.get(&fa).copied().unwrap_or(oa),
            new.get(&fb).copied().unwrap_or(ob),
        );
        // Two closed-form faces meet by their closed form, unless their new surfaces are one
        // surface (coplanar walls of a swept or extruded body moved alike, row `PF1431`):
        // they touch all over and have no section, so their edge is carried as the pin's
        // tangent sectors are (`EdgeuseOffset`, `relates_mated_offsets`).
        if fa == fb || (analytic(sa) && analytic(sb) && !one_surface(body, fa, fb, sa, sb)) {
            continue;
        }
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let move_of = |s: &Surface, p: &Curve2, d: f64, t: f64| -> Option<Vec3> {
            Some(s.normal(p.point(t), [Approach::Above; 2])?.as_vec() * d)
        };
        let ts = samples(*interval);
        let mut inner = ts.as_slice();
        let [va, vb] = edge.ends();
        if at_pole(body, va) {
            inner = inner.get(1..).unwrap_or_default();
        }
        if at_pole(body, vb) {
            inner = inner.split_last().map_or(inner, |(_, rest)| rest);
        }
        let (da, db) = (alongs.get(&fa), alongs.get(&fb));
        let wa = da.map(|&d| move |t: f64| move_of(oa, pa, d, t));
        let wb = db.map(|&d| move |t: f64| move_of(ob, pb, d, t));
        let alike = match (&wa, &wb) {
            (Some(wa), Some(wb)) => inner.iter().all(|&t| match (wa(t), wb(t)) {
                (Some(a), Some(b)) => (a - b).length() <= tol,
                _ => false,
            }),
            _ => false,
        };
        let on = |c: &Curve, s: &Surface, budget: &mut Budget| {
            ts.iter().all(|&t| {
                s.invert(c.point(t), None, None, budget, stop)
                    .is_ok_and(|i| i.foot().distance <= tol)
            })
        };
        let moved = if !closed {
            // A spline edge (row `PF971`): only a tangent one, on a plane, cylinder or sphere.
            if alike {
                let image = |w: &dyn Fn(f64) -> Option<Vec3>, s: &Surface| {
                    moved_on_quadric(curve, s, inner, w, tol)
                };
                wa.as_ref()
                    .and_then(|w| image(w, oa))
                    .or_else(|| wb.as_ref().and_then(|w| image(w, ob)))
                    .filter(|c| on(c, sa, budget) && on(c, sb, budget))
            } else if let (Some(wa), Some(wb)) = (&wa, &wb) {
                // Near-tangent, on a quadric and a net (row `PF2212`): carried with its
                // proved gap recorded.
                let carried = carried_near_tangent(
                    (curve, *interval, edge.accuracy()),
                    inner,
                    [
                        (oa, pa, wa as &dyn Fn(f64) -> Option<Vec3>, sa),
                        (ob, pb, wb as &dyn Fn(f64) -> Option<Vec3>, sb),
                    ],
                    tol,
                    budget,
                    stop,
                );
                carried.map(|(c, record)| {
                    records.insert(edge.id(), record);
                    c
                })
            } else {
                None
            }
        } else if alike {
            wa.and_then(|w| moved_curve(curve, inner, &w, tol))
                .filter(|c| on(c, sa, budget) && on(c, sb, budget))
        } else {
            // The other face's surface first: it turns most edges down, and a closed form's
            // foot is cheap.
            let a = wa
                .filter(|_| !analytic(sa))
                .and_then(|w| moved_curve(curve, inner, &w, tol))
                .filter(|c| on(c, sb, budget) && on(c, sa, budget));
            a.or_else(|| {
                wb.filter(|_| !analytic(sb))
                    .and_then(|w| moved_curve(curve, inner, &w, tol))
                    .filter(|c| on(c, sa, budget) && on(c, sb, budget))
            })
        };
        // One closed rim cut into several edges between the same two faces is one curve, as
        // the pin moves an edge's whole closed curve (`whole_of`, #24625): each piece's image
        // is read at its own first sample, so two pieces' images differ by roundings (a NURBS
        // column's rim circles moved to radii 3.200000000000001 and 3.2000000000000015), and
        // the replacement then reads the vertex between them as a crossing of two curves,
        // which has none. A piece whose image lies within the zone of an earlier piece's at
        // every sample takes that image.
        // perf: one point of each image per sample, against the earlier pieces of one source
        // curve between the same two faces only.
        if let Some(c) = moved {
            let pair = if fa <= fb { [fa, fb] } else { [fb, fa] };
            let same = rims
                .iter()
                .find(|(src, faces, image)| {
                    *faces == pair
                        && src == curve
                        && ts
                            .iter()
                            .all(|&t| image.point(t).distance(c.point(t)) <= tol)
                })
                .map(|(_, _, image)| image.clone());
            let c = same.unwrap_or_else(|| {
                if closed {
                    rims.push((curve.clone(), pair, c.clone()));
                }
                c
            });
            given.insert(edge.id(), c);
        }
    }
    (given, records)
}

/// The images of the ends of the near-tangent carried edges (row `PF2212`,
/// [`carried_near_tangent`]) that [`vertex_images`] does not give: each end of a carried edge
/// goes to that edge's moved end, where every carried edge there agrees on it to the zone and
/// it lies on every face's new surface there (`new`, else the face's own) to the zone or the
/// carried edges' recorded gap. Such an end is where a quadric meets a net nearly tangent: an
/// edge of the quadric's crossing the net's offset there meets it at next to no angle, and
/// the crossing slides along that edge by the offset's fit error over the angle (0.05 mm off
/// the moved end at a 1.25 shell under a G2 corner fill), while the moved end is exact.
///
/// **Cost.** Per end of a carried edge, one point of its moved curve and one foot on each
/// face's new surface at that vertex; only carried edges are read.
pub(crate) fn carried_end_images(
    body: &Brep,
    carried: (&BTreeMap<EdgeId, Curve>, &BTreeMap<EdgeId, Arc<Recorded>>),
    new: &BTreeMap<FaceId, &Surface>,
    images: &mut BTreeMap<VertexId, Point3>,
    budget: &mut Budget,
    stop: &Stop,
) {
    let (given, records) = carried;
    let tol = body.resolution().zone().mm();
    let mut ends: BTreeMap<VertexId, (Point3, f64)> = BTreeMap::new();
    let mut split: Vec<VertexId> = Vec::new();
    for (&e, record) in records {
        let (Some(curve), Some(edge)) = (given.get(&e), body.edge(e)) else {
            continue;
        };
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            continue;
        };
        let gap = record.acc.length().mm();
        let [va, vb] = edge.ends();
        for (v, t) in [(va, interval.min()), (vb, interval.max())] {
            if images.contains_key(&v) {
                continue;
            }
            let p = curve.point(t);
            match ends.get_mut(&v) {
                None => {
                    ends.insert(v, (p, gap));
                }
                Some((q, g)) if (*q - p).length() <= tol => *g = g.max(gap),
                Some(_) => split.push(v),
            }
        }
    }
    for (v, (p, gap)) in ends {
        if split.contains(&v) {
            continue;
        }
        let Some(vx) = body.vertex(v) else { continue };
        let mut faces: Vec<FaceId> = Vec::new();
        for edge in vx.edges() {
            for u in edge.uses() {
                if !faces.contains(&u.face().id()) {
                    faces.push(u.face().id());
                }
            }
        }
        let on_all = faces.iter().all(|&f| {
            let Some(face) = body.face(f) else {
                return false;
            };
            let s = new.get(&f).copied().unwrap_or_else(|| face.surface());
            s.invert(p, None, None, budget, stop)
                .is_ok_and(|i| i.foot().distance <= tol.max(gap))
        });
        if on_all {
            images.insert(v, p);
        }
    }
}

/// One face of an edge for [`carried_near_tangent`]: its old surface, its use's pcurve, its
/// move at the edge's parameter and its new surface.
type Side<'a> = (
    &'a Surface,
    &'a Curve2,
    &'a dyn Fn(f64) -> Option<Vec3>,
    &'a Surface,
);

/// The near-tangent carry of a spline edge between a face on a plane, cylinder or sphere and
/// a face on a net (module docs, row `PF2212`): where every station of `inner` reads the two
/// moves as [`near_tangent`], the edge moved along the quadric's normal
/// ([`moved_on_quadric`]), with its record: the larger of its proved gaps from the quadric's
/// new surface ([`curve_surface_gap`]) and from the net, against the net face's own pcurve,
/// which the net shares ([`pcurve_edge_gap`]), each to the zone. `None` for any other edge, or
/// where a gap is not proved or is past the pin's limit: `|d|` times the chord of
/// [`TANGENT_SECTOR`] plus the edge's old accuracy (`old`, the zone where it has none).
///
/// **Cost.** The stations' moves (already read), one affine map of the curve, and two gap
/// searches to the zone over the edge (a closed-form surface's and a net's).
fn carried_near_tangent(
    (curve, interval, old): (&Curve, Extent1d, Option<&Recorded>),
    inner: &[f64],
    [a, b]: [Side<'_>; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Curve, Arc<Recorded>)> {
    if !near_tangent_kinds(curve, a.0, b.0) {
        return None;
    }
    let ok = inner.iter().all(|&t| match (a.2(t), b.2(t)) {
        (Some(x), Some(y)) => near_tangent(x, y, tol),
        _ => false,
    });
    if !ok {
        return None;
    }
    let ((q_old, _, w, q_new), (_, p_net, _, net)) = if matches!(a.0, Surface::Nurbs(_)) {
        (b, a)
    } else {
        (a, b)
    };
    if !matches!(net, Surface::Nurbs(_)) {
        return None;
    }
    let image = moved_on_quadric(curve, q_old, inner, w, tol)?;
    let aim = Aim::Width(tol);
    let on_quadric = curve_surface_gap(&image, &interval, q_new, aim, budget, stop).ok()?;
    let on_net = pcurve_edge_gap(net, p_net, &image, &interval, aim, budget, stop).ok()?;
    let bound = on_quadric.upper().max(on_net.upper());
    let d = w(*inner.first()?)?.length();
    let chord = 2.0 * scx_num::fmath::sin(0.5 * TANGENT_SECTOR);
    let was = old.map_or(tol, |r| r.acc.length().mm().max(tol));
    // a bound not proved (NaN) is past it
    if bound
        .partial_cmp(&(d * chord + was))
        .is_none_or(core::cmp::Ordering::is_gt)
    {
        return None;
    }
    let length = Length::from_mm(bound);
    let record = Recorded {
        acc: Accuracy::new(length)?,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: length,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    Some((image, Arc::new(record)))
}

/// Whether the faces `fa` and `fb` of `body` go on one surface: `sa` and `sb` are the same point
/// set over the two faces' boxes (only the same record without boxes).
fn one_surface(body: &Brep, fa: FaceId, fb: FaceId, sa: &Surface, sb: &Surface) -> bool {
    let bbox = |f: FaceId| body.face(f).and_then(scx_brep::Face::bounding_box);
    bbox(fa).zip(bbox(fb)).map(|(x, y)| x.union(y)).map_or_else(
        || sa == sb,
        |o| scx_surface::same_surface(sa, sb, &o, body.resolution()),
    )
}

/// The images of `body`'s smooth vertices under an offset moving each face of `alongs` by its
/// distance along its natural normal, for the join to place them at (row `PF6`, the pin's
/// `smooth_vertex` in `offset_geometry_creation.rs`): a vertex with edges, none of them a
/// lamina, between two faces or more, every one of them moved by a distance other than zero
/// (no face the offset leaves where it is, such as a shell's opening), and every face's own
/// image of it, `V + d n(V)` with that face's normal at its use's end, within the zone of the
/// first face's. Every face there then has one tangent plane (images apart by less than the
/// zone at a distance `d` are tangent to within `zone / |d|`, tighter than the pin's
/// tangent-sector angle), so every face's offset passes through that image, and an offset
/// edge's end found by crossing a neighbour's offset there would be a grazing one, as wide as
/// the square root of the zone along the curve (3e-5 mm at a 1.5 mm wall on a 2 mm round,
/// #23017). A vertex at a pole is not read (its normal is the surface's rounding there).
///
/// **Cost.** Per vertex of a moved face, one normal per use at it; a vertex with a face not
/// moved stops at that face.
pub(crate) fn vertex_images(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
) -> BTreeMap<VertexId, Point3> {
    let tol = body.resolution().zone().mm();
    let mut out = BTreeMap::new();
    'vertices: for vx in body.vertices() {
        let v = vx.id();
        let old = vx.point();
        let mut first: Option<Point3> = None;
        let mut faces: Vec<FaceId> = Vec::new();
        let mut any = false;
        for edge in vx.edges() {
            any = true;
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                continue 'vertices;
            };
            if edge.fins().len() < 2 {
                continue 'vertices;
            }
            let ts: Vec<f64> = [
                (edge.start().id(), interval.min()),
                (edge.end().id(), interval.max()),
            ]
            .into_iter()
            .filter(|&(w, _)| w == v)
            .map(|(_, t)| t)
            .collect();
            for u in edge.uses() {
                let f = u.face();
                let Some(&d) = alongs.get(&f.id()).filter(|d| **d != 0.0) else {
                    continue 'vertices;
                };
                let UseGeom::Pcurve { curve, .. } = u.geom() else {
                    continue 'vertices;
                };
                for &t in &ts {
                    let Some(n) = f.surface().normal(curve.point(t), [Approach::Above; 2]) else {
                        continue 'vertices;
                    };
                    let image = old + n.as_vec() * d;
                    match first {
                        None => first = Some(image),
                        Some(p) if (p - image).length() > tol => continue 'vertices,
                        Some(_) => {}
                    }
                }
                if !faces.contains(&f.id()) {
                    faces.push(f.id());
                }
            }
        }
        if let (true, Some(p), [_, _, ..]) = (any, first, faces.as_slice()) {
            out.insert(v, p);
        }
    }
    out
}

/// A spline edge on a plane, cylinder or sphere `s`, moved by `w` along that surface's normal
/// (row `PF971`, module docs): such a move is affine (a translation, a scaling square to the
/// axis about it, a scaling about the centre), read from `w` at the first of `ts`, so the
/// moved edge is the edge with its control points mapped, exact and at the edge's own
/// parameter; checked against `w` at `ts` to `tol`. `None` on any other surface.
fn moved_on_quadric(
    curve: &Curve,
    s: &Surface,
    ts: &[f64],
    w: &dyn Fn(f64) -> Option<Vec3>,
    tol: f64,
) -> Option<Curve> {
    let &t0 = ts.first()?;
    let (p0, w0) = (curve.point(t0), w(t0)?);
    // the ratio of a radius `r` moved by `w0` along `out`, the way from the axis or centre
    let ratio = |r: f64, out: Vec3| {
        let ratio = (r + w0.dot(out) / out.length()) / r;
        (ratio > 0.0 && ratio.is_finite()).then_some(ratio)
    };
    let map = match s {
        Surface::Plane(_) => Affine::translation(w0),
        Surface::Cylinder(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let q = p0 - o;
            let k = ratio(c.radius().mm(), q - z * q.dot(z))?;
            let column = |e: Vec3| e * k + z * ((1.0 - k) * e.dot(z));
            let [x, y, zz] = [
                column(Vec3::new(1.0, 0.0, 0.0)),
                column(Vec3::new(0.0, 1.0, 0.0)),
                column(Vec3::new(0.0, 0.0, 1.0)),
            ];
            let shift = o.to_vec() - (x * o.x + y * o.y + zz * o.z);
            Affine::from_axes(x, y, zz, shift.to_point())
        }
        Surface::Sphere(b) => {
            let c = b.frame().origin();
            Affine::uniform_scaling(c, ratio(b.radius().mm(), p0 - c)?).ok()?
        }
        _ => return None,
    };
    let (image, _) = curve.transformed(&map).ok()?;
    ts.iter()
        .all(|&t| w(t).is_some_and(|wt| (image.point(t) - (curve.point(t) + wt)).length() <= tol))
        .then_some(image)
}

/// Whether a face of `body` has a pole at `v`.
fn at_pole(body: &Brep, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|v| {
        v.edges()
            .any(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
    })
}

/// [`SAMPLES`] parameters evenly over `ivl`, both ends included.
fn samples(ivl: Extent1d) -> Vec<f64> {
    (0..SAMPLES)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let s = k as f64 / (SAMPLES - 1) as f64;
            ivl.min() + s * (ivl.max() - ivl.min())
        })
        .collect()
}

/// `curve` moved by `w` (module docs): a line moved by one vector, or a circle whose move is
/// one rise along its axis and one growth of its radius; checked at `ts` to `tol`.
fn moved_curve(
    curve: &Curve,
    ts: &[f64],
    w: &dyn Fn(f64) -> Option<Vec3>,
    tol: f64,
) -> Option<Curve> {
    match curve {
        Curve::Line(l) => {
            let w0 = w(*ts.first()?)?;
            for &t in ts {
                if (w(t)? - w0).length() > tol {
                    return None;
                }
            }
            Line::new(l.origin() + w0, l.direction())
                .ok()
                .map(Curve::Line)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let r = c.radius().mm();
            let parts = |t: f64| -> Option<(f64, f64)> {
                let rho = (c.point(t) - o) * (1.0 / r);
                let wt = w(t)?;
                Some((wt.dot(z), wt.dot(rho)))
            };
            let (a, b) = parts(*ts.first()?)?;
            for &t in ts {
                let (at, bt) = parts(t)?;
                if (at - a).abs() > tol || (bt - b).abs() > tol {
                    return None;
                }
            }
            let frame = Frame::from_axes(o + z * a, f.x().as_vec(), z).ok()?;
            Circle::new(frame, Length::from_mm(r + b), c.sense())
                .ok()
                .map(Curve::Circle)
        }
        _ => None,
    }
}

/// A pcurve under the offset's uv map, where the image keeps its kind and parameter: any
/// pcurve under the identity, a line under any map, and an angle line under a scaling of its
/// height alone or of its angle with the angle's period (a cylinder's `u`), as
/// `scx_brep`'s transform maps them.
pub(crate) fn mapped(curve: &Curve2, map: &UvMap) -> Option<Curve2> {
    if *map == UvMap::IDENTITY {
        return Some(curve.clone());
    }
    let [[p, q], [r, s]] = map.matrix();
    match curve {
        Curve2::Line(l) => {
            let d = l.direction();
            Line2::new(
                map.apply(l.origin()),
                Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
            )
            .ok()
            .map(Curve2::Line)
        }
        Curve2::AngleLine(l) if q == 0.0 && r == 0.0 && map.offset() == [0.0, 0.0] => {
            let (scale, other) = match l.axis() {
                AngleAxis::U => (p, s),
                AngleAxis::V => (s, p),
            };
            let arcs = l.arcs();
            let arcs = if scale == 1.0 {
                arcs
            } else if arcs.is_turn() {
                Arcs::try_turn(scale * arcs.length()).ok()?
            } else {
                return None;
            };
            AngleLine2::new(
                arcs,
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other(),
                other * l.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        _ => None,
    }
}

/// Records `p` as vertex `v`'s new point, or checks it against the one recorded.
fn put(ends: &mut BTreeMap<VertexId, Point3>, v: VertexId, p: Point3, tol: f64) -> bool {
    if let Some(q) = ends.get(&v) {
        return (*q - p).length() <= tol;
    }
    ends.insert(v, p);
    true
}
