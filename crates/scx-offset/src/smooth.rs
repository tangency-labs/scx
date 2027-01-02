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
//! `a z`. Both keep the edge's parameter. Any other edge (issue #1252: a ring cut by a plane beside
//! its axis) keeps its pcurves: its image is fitted to the new surface at the pcurve within the
//! approximation tolerance, proved within the resolution on both faces and recorded so
//! (`crate::spline_rim::kept_image`). An edge with no such image, or whose offset does not lie on
//! both its faces' new surfaces at [`SAMPLES`] points to the zone, is not carried, and the body
//! falls through to the face-by-face join unchanged. That two far parts of the offset do not meet
//! is the executive's gate.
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

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Cert, Claim, Method, Proofs, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, Surface, UvMap, curve_surface_gap, pcurve_edge_gap};

use crate::error::OffsetError;
use crate::faces::offsets_by;
use crate::spline_rim::{CarriedEdge, Kept, kept_image};
use crate::surface::offset_over;

/// Points read along each edge to check it on its faces' new surfaces.
const SAMPLES: usize = 9;

/// The angle within which the pin takes an edge's two faces as a tangent sector, radians:
/// the fork's half a degree (`OffsetGeometryCreation::default_tangency_tol_radians`,
/// tangency-labs/smlib@2e1bb8c), row `PF2212`.
pub(crate) const TANGENT_SECTOR: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// How far apart two images of a point moved by `by` may be, and be one: `tol`, and no more than
/// normals within [`TANGENT_SECTOR`] of each other part them. A move of the resolution or less puts a
/// corner's own images within the resolution of each other, whatever the angle there (row `PF11450`).
fn one_image(by: f64, tol: f64) -> f64 {
    let chord = 2.0 * scx_num::fmath::sin(0.5 * TANGENT_SECTOR);
    if by > 0.0 { tol.min(chord * by) } else { tol }
}

/// Whether two faces' moves `wa` and `wb` at one station of their edge (each its distance
/// times its outward unit normal) are a near-tangent carry (module docs, row `PF2212`): the
/// same distance, to `tol`, along normals within [`TANGENT_SECTOR`] of each other. Moves
/// alike to `tol` are one too. The margins and [`moved_edges`] read the same test. It answers
/// alike for both orders of the two: the shorter move measures the angle.
pub(crate) fn near_tangent(wa: Vec3, wb: Vec3, tol: f64) -> bool {
    let (la, lb) = (wa.length(), wb.length());
    let chord = 2.0 * scx_num::fmath::sin(0.5 * TANGENT_SECTOR);
    (wa - wb).length() <= tol
        || ((la - lb).abs() <= tol && (wa - wb).length() <= chord * la.min(lb))
}

/// Whether two faces asked the distances `by` along their natural normals move by one distance.
pub(crate) fn one_distance([a, b]: [f64; 2]) -> bool {
    a.abs().total_cmp(&b.abs()).is_eq()
}

/// Whether two faces asked one distance `by` ([`one_distance`]) move by it, `wa` and `wb`, along
/// normals within [`TANGENT_SECTOR`] of each other, however far they move (row `PF12044`).
/// Two distances are never such a pair.
pub(crate) fn same_sector(wa: Vec3, wb: Vec3, by: [f64; 2]) -> bool {
    let chord = 2.0 * scx_num::fmath::sin(0.5 * TANGENT_SECTOR);
    one_distance(by) && (wa - wb).length() <= chord * by[0].abs()
}

/// Whether the edge `curve` between faces on `a` and `b` is a spline between two nets (row
/// `PF5741`): at a tangent sector ([`near_tangent`]) the margins give a station of it no room
/// where its signed reach lies on the face, and room where its offsets part
/// (`crate::margin`). The section still meets it; nothing carries it.
pub(crate) fn tangent_sector_nets(curve: &Curve, a: &Surface, b: &Surface) -> bool {
    matches!(curve, Curve::Nurbs(_))
        && curve.as_line().is_none()
        && matches!(a, Surface::Nurbs(_))
        && matches!(b, Surface::Nurbs(_))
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
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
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
        || body.faces().any(|f| !f.surface().is_analytic())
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
        cx.scratch.note_unreported(budget.used());
        if budget.used() > budget.limit() {
            return Err(OffsetError::Exhausted);
        }
        return Ok(None);
    };
    // Each face's new surface, its uv map and its distance along its natural normal.
    let new: BTreeMap<FaceId, (Surface, UvMap, f64)> = made
        .into_iter()
        .map(|(f, _, along, o)| (f, (o.surface, o.map, along.mm())))
        .collect();
    let mut edges: BTreeMap<EdgeId, CarriedEdge> = BTreeMap::new();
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
        let mut on: Vec<Kept<'_>> = Vec::with_capacity(uses.len());
        for u in &uses {
            let (UseGeom::Pcurve { curve: pc, .. }, Some((s, map, _))) =
                (u.geom(), new.get(&u.face().id()))
            else {
                return Ok(None);
            };
            let Some(pc) = map.carried(pc) else {
                return Ok(None);
            };
            on.push((s, pc));
        }
        let (moved, held) = if let Some(moved) = moved_curve(curve, &ts, &w, tol) {
            (moved, edge.geometry().accuracy.clone())
        } else {
            let made = kept_image(&on, *interval, (aim, tol), (&mut budget, stop));
            let Ok(Some(made)) = made else {
                cx.scratch.note_unreported(budget.used());
                return made.map(|_| None);
            };
            (made.curve, made.bound)
        };
        for (s, pc) in &on {
            if ts
                .iter()
                .any(|&t| (s.point(pc.point(t)) - moved.point(t)).length() > tol)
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
        let shape = EdgeShape::Curve {
            curve: moved,
            interval: *interval,
        };
        edges.insert(edge.id(), CarriedEdge { shape, held });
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
                let Some(mapped) = map.carried(curve) else {
                    return Ok(None);
                };
                u.geom = UseGeom::Pcurve {
                    curve: mapped,
                    interval: *interval,
                };
            }
        }
    }
    for (e, carried) in edges {
        let Some(rec) = edit.edge_mut(e) else {
            return Ok(None);
        };
        carried.put(rec);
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

/// The faces whose new surface is a net on the `uv` of their own, read as a revolution, that is
/// their offset at every `uv` of it to its fit's bound; with each what that bound owes where the
/// fit was deferred (row `PF7043`).
pub(crate) type SameUv = BTreeMap<FaceId, Option<Basis>>;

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
/// A meridian two pieces of one revolution share (row `PF7043`) is carried by a proof over
/// all of it, always recorded ([`moved_meridian`]); its samples only turn an edge away.
///
/// `alongs` is each moved face's distance along its natural normal; `same_uv` the faces whose
/// new surface is their own offset at the same `uv`. An end at a pole is not
/// read for `w` (the normal there is the net's rounding), only for where the curve lies. Any
/// other edge is left to the replacement's section.
pub(crate) fn moved_edges(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    (new, same_uv): (&BTreeMap<FaceId, &Surface>, &SameUv),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> (BTreeMap<EdgeId, Curve>, BTreeMap<EdgeId, Arc<Recorded>>) {
    let tol = body.resolution().zone().mm();
    let mut records = BTreeMap::new();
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
        // tangent sectors are (`EdgeuseOffset`, `relates_mated_offsets`). A torus beside
        // another closed form at a tangent edge (a round's corner on its straight run: a
        // circle's arcs offset to their torus, row `PF4546`) touches it along the moved edge,
        // the tubes' shared meridian, a section with no transverse branch: carried the same
        // way where the two faces' moves agree (row `PF4570`), decided below from the faces'
        // normals along the edge; any other pair is met.
        let closed_pair =
            sa.is_analytic() && sb.is_analytic() && !one_surface(body, fa, fb, sa, sb);
        let torus = matches!(sa, Surface::Torus(_)) || matches!(sb, Surface::Torus(_));
        if fa == fb || (closed_pair && !torus) {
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
        if closed_pair && !alike {
            continue;
        }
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
                // A rational arc between two faces of one round's net (a meridian the round
                // was split along): the arc grown about its centre (row `PF4565`).
                let held = |c: Option<Curve>, budget: &mut Budget| {
                    c.filter(|c| on(c, sa, budget) && on(c, sb, budget))
                };
                held(wa.as_ref().and_then(|w| image(w, oa)), budget)
                    .or_else(|| held(wb.as_ref().and_then(|w| image(w, ob)), budget))
                    .or_else(|| {
                        let arc = wa
                            .as_ref()
                            .and_then(|w| moved_arc(curve, *interval, inner, w, tol));
                        held(arc, budget)
                    })
                    // A meridian two pieces of one revolution share (row `PF7043`).
                    .or_else(|| {
                        let side = |f: FaceId, old, new, p| {
                            let owed = *same_uv.get(&f)?;
                            MovedRow::new(old, new, p, owed)
                        };
                        let rows = [side(fa, oa, sa, pa)?, side(fb, ob, sb, pb)?];
                        let (c, record) = moved_meridian(&rows, proofs, tol, budget, stop)?;
                        records.insert(edge.id(), record);
                        Some(c)
                    })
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
                .filter(|_| !sa.is_analytic())
                .and_then(|w| moved_curve(curve, inner, &w, tol))
                .filter(|c| on(c, sb, budget) && on(c, sa, budget));
            a.or_else(|| {
                wb.filter(|_| !sb.is_analytic())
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

/// The edges of `body` that [`moved_edges`] may give, read from the source faces and their
/// moves alone, before any face's offset is made (row PF5792): a line or circle between two
/// faces (moved along a face's normal where the new surfaces hold it), and a spline edge whose
/// faces' moves agree at every station or that is near-tangent between a quadric and a net (row
/// `PF2212`). A superset: [`moved_edges`] gives only those its new surfaces hold. The join
/// decides the creases on these edges, and those touching them, after the fits, as before
/// (their ends may go to their images, [`carried_end_images`]).
pub(crate) fn carried_candidates(body: &Brep, alongs: &BTreeMap<FaceId, f64>) -> BTreeSet<EdgeId> {
    let tol = body.resolution().zone().mm();
    let mut out = BTreeSet::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let line = curve.as_line().map(Curve::Line);
        let curve = line.as_ref().unwrap_or(curve);
        if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
            out.insert(edge.id());
            continue;
        }
        if !matches!(curve, Curve::Nurbs(_)) {
            continue;
        }
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let (Some(&da), Some(&db)) = (alongs.get(&fa), alongs.get(&fb)) else {
            continue;
        };
        if fa == fb {
            continue;
        }
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        let ts = samples(*interval);
        let mut inner = ts.as_slice();
        let [va, vb] = edge.ends();
        if at_pole(body, va) {
            inner = inner.get(1..).unwrap_or_default();
        }
        if at_pole(body, vb) {
            inner = inner.split_last().map_or(inner, |(_, rest)| rest);
        }
        let moves = |t: f64| -> Option<(Vec3, Vec3)> {
            let a = oa.normal(pa.point(t), [Approach::Above; 2])?.as_vec() * da;
            let b = ob.normal(pb.point(t), [Approach::Above; 2])?.as_vec() * db;
            Some((a, b))
        };
        let all = |k: &dyn Fn(Vec3, Vec3) -> bool| {
            inner
                .iter()
                .all(|&t| moves(t).is_some_and(|(a, b)| k(a, b)))
        };
        let alike = all(&|a, b| (a - b).length() <= tol);
        let near = near_tangent_kinds(curve, oa, ob) && all(&|a, b| near_tangent(a, b, tol));
        if alike || near {
            out.insert(edge.id());
        }
    }
    out
}

/// The carried edges [`carried_end_images`] reads: the curves given, the records of the
/// near-tangent ones, and the lines and circles [`moved_edges`] carries.
pub(crate) type CarriedEdges<'a> = (
    &'a BTreeMap<EdgeId, Curve>,
    &'a BTreeMap<EdgeId, Arc<Recorded>>,
    &'a BTreeSet<EdgeId>,
);

/// The point of `curve` at `t` where its domain holds `t` exactly, `None` past either end by however
/// little. A net's row cut to what two nets share ([`moved_meridian`]) may end short of the edge.
/// How far short in the parameter says nothing of how far in space, so an end missed by the
/// rounding of the knots' map ([`on_knots`]) is missed like any other.
fn held_point(curve: &Curve, t: f64) -> Option<Point3> {
    curve.domain().holds(t).then(|| curve.point(t))
}

/// The images of the ends of the carried edges that [`vertex_images`] does not give: the
/// near-tangent ones recorded (row `PF2212`, [`carried_near_tangent`]) and the lines and
/// circles [`moved_edges`] carries (`moved`, gap 0). Each end of a carried edge
/// that its moved curve's domain holds ([`held_point`]) goes to that edge's moved end, where every carried edge there agrees on it to the zone and
/// it lies on every face's new surface there (`new`, else the face's own) as near as one image does
/// ([`one_image`]), or to the carried edges' recorded gap. Such an end is where a quadric meets a net nearly tangent: an
/// edge of the quadric's crossing the net's offset there meets it at next to no angle, and
/// the crossing slides along that edge by the offset's fit error over the angle (0.05 mm off
/// the moved end at a 1.25 shell under a G2 corner fill), while the moved end is exact. So too
/// a moved circle between a cone and a torus's net, creased by 2.7e-5 rad (row PF5531: a
/// turned cup's bulge shelled 2 inward, its torus a net as it parts past its tube's other
/// end): the crossing slid 2.9e-4 mm off the circle, and the cone's loop did not close.
///
/// An edge between two pieces of one curved face has no such angle, and places no end that an edge
/// between two faces that stay comes to as well (issue #3608: the line of a closed gap between two
/// bosses, under a dome in two pieces): the dome moved along its normals takes the piece's end off that
/// line, and the line's own crossing with the dome is the corner.
///
/// **Cost.** Per end of a carried edge, one point of its moved curve and one foot on each
/// face's new surface at that vertex; only carried edges are read, and where one runs between two pieces
/// of one face, the edges at its ends.
pub(crate) fn carried_end_images(
    body: &Brep,
    carried: CarriedEdges<'_>,
    new: &BTreeMap<FaceId, &Surface>,
    images: &mut BTreeMap<VertexId, Point3>,
    budget: &mut Budget,
    stop: &Stop,
) {
    let (given, records, moved) = carried;
    let tol = body.resolution().zone().mm();
    let mut ends: BTreeMap<VertexId, (Point3, f64)> = BTreeMap::new();
    let mut split: Vec<VertexId> = Vec::new();
    for (&e, curve) in given {
        let record = records.get(&e);
        if record.is_none() && !moved.contains(&e) {
            continue;
        }
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            continue;
        };
        let gap = record.map_or(0.0, |r| r.acc.length().mm());
        let pieces = in_one_curved(edge);
        let [va, vb] = edge.ends();
        for (v, t) in [(va, interval.min()), (vb, interval.max())] {
            if images.contains_key(&v) {
                continue;
            }
            if pieces && let Some(vx) = body.vertex(v) {
                let mut held = false;
                for e in vx.edges() {
                    // spent or stopped: what comes next says so
                    if stop.check().is_err() || budget.charge(1).is_err() {
                        return;
                    }
                    held |= stays(e, new);
                }
                if held {
                    split.push(v);
                    continue;
                }
            }
            // an end the image does not hold goes to no image: the ordinary meet places it
            let Some(p) = held_point(curve, t) else {
                split.push(v);
                continue;
            };
            match ends.get_mut(&v) {
                None => {
                    ends.insert(v, (p, gap));
                }
                Some((q, g)) if (*q - p).length() <= tol => *g = g.max(gap),
                Some(_) => split.push(v),
            }
        }
    }
    ends.retain(|v, _| !split.contains(v));
    place_ends(body, ends, new, images, budget, stop);
}

/// Each vertex of `ends` goes to its point there, where that lies on every face's new surface at the
/// vertex (`new`, else the face's own) as near as one image does ([`one_image`]), or to the gap
/// given with it. One with an image already keeps it.
pub(crate) fn place_ends(
    body: &Brep,
    ends: BTreeMap<VertexId, (Point3, f64)>,
    new: &BTreeMap<FaceId, &Surface>,
    images: &mut BTreeMap<VertexId, Point3>,
    budget: &mut Budget,
    stop: &Stop,
) {
    let tol = body.resolution().zone().mm();
    for (v, (p, gap)) in ends {
        if images.contains_key(&v) {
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
        let near = one_image((p - vx.point()).length(), tol).max(gap);
        let on_all = faces.iter().all(|&f| {
            let Some(face) = body.face(f) else {
                return false;
            };
            let s = new.get(&f).copied().unwrap_or_else(|| face.surface());
            s.invert(p, None, None, budget, stop)
                .is_ok_and(|i| i.foot().distance <= near)
        });
        if on_all {
            images.insert(v, p);
        }
    }
}

/// Whether `edge` runs between two pieces of one curved face in closed form.
fn in_one_curved(edge: scx_brep::Edge<'_>) -> bool {
    let faces: Vec<_> = edge.uses().map(scx_brep::Use::face).collect();
    let [a, b] = faces.as_slice() else {
        return false;
    };
    let s = a.surface();
    let curved = s.is_analytic() && !matches!(s, Surface::Plane(_));
    a.id() != b.id() && curved && s == b.surface()
}

/// Whether every face of `edge` stays where it is, none of them in `new`.
fn stays(edge: scx_brep::Edge<'_>, new: &BTreeMap<FaceId, &Surface>) -> bool {
    edge.fins().all(|f| !new.contains_key(&f.face))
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
pub(crate) fn one_surface(body: &Brep, fa: FaceId, fb: FaceId, sa: &Surface, sb: &Surface) -> bool {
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
/// image of it, `V + d n(V)` with that face's normal at its use's end, as near the first face's as one
/// image is ([`one_image`]: the zone, but for a move of 1e-3 or less). Every face there then has one tangent plane (images apart by less than the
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
                        Some(p) if (p - image).length() > one_image(d.abs(), tol) => {
                            continue 'vertices;
                        }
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

/// `curve`, a rational arc of degree 2 over `interval` (proved within `tol` of a circle,
/// [`Curve::as_arc`]), moved by `w` (module docs) where `w` is one rise `a` along the circle's
/// axis and one growth `b` of its radius at every point of `ts` to `tol`: the circle of radius
/// `R + b` about the centre moved by `a` along the axis (row `PF4565`, the meridian a round was
/// split along, where the two pieces' offsets are one surface and have no section). It is
/// given as the circle, not the arc's NURBS, so it runs on past the arc's ends to the moved
/// faces it meets there (an outward offset's flank lies past the old end); the replacement
/// meets a given curve's interval at its new ends. Each moved point is checked on it.
///
/// **Cost.** One arc proof over the edge, `ts` moves and points.
fn moved_arc(
    curve: &Curve,
    interval: Extent1d,
    ts: &[f64],
    w: &dyn Fn(f64) -> Option<Vec3>,
    tol: f64,
) -> Option<Curve> {
    let (circle, _) = curve.as_arc(interval, tol)?;
    let f = circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let r = circle.radius().mm();
    let parts = |t: f64| -> Option<(f64, f64)> {
        let rho = (curve.point(t) - o) * (1.0 / r);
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
    let centre = o + z * a;
    let frame = Frame::from_axes(centre, f.x().as_vec(), z).ok()?;
    let image = Circle::new(frame, Length::from_mm(r + b), circle.sense()).ok()?;
    ts.iter()
        .all(|&t| {
            w(t).is_some_and(|wt| {
                let q = curve.point(t) + wt - centre;
                let h = q.dot(z);
                h.abs() <= tol && ((q - z * h).length() - (r + b)).abs() <= tol
            })
        })
        .then_some(Curve::Circle(image))
}

/// One face's side of an edge along a meridian of its revolution (row `PF7043`): the net the
/// face goes on, its own offset at the same `uv` ([`SameUv`]), and the edge's pcurve there, a line
/// along the meridians at one turn.
struct MovedRow<'a> {
    new: &'a Surface,
    pcurve: &'a Curve2,
    /// The net's row at the pcurve's turn, on the edge's parameter, over all of the net.
    row: NurbsCurve<3>,
    /// What the net's fit owes, where it was deferred.
    owed: Option<Basis>,
}

impl<'a> MovedRow<'a> {
    /// The side of a face on `old` going on `new` whose pcurve is `pcurve`. `None` where `old` is
    /// not a net read as a revolution, or `pcurve` no line whose turn is exactly one value.
    fn new(
        old: &Surface,
        new: &'a Surface,
        pcurve: &'a Curve2,
        owed: Option<Basis>,
    ) -> Option<Self> {
        let (Surface::Nurbs(old), Surface::Nurbs(net)) = (old, new) else {
            return None;
        };
        let turning = scx_surface::net_revolution(old)?.turn;
        let line = pcurve.as_line()?;
        let (from, rate) = (line.point(0.0), line.direction());
        // the pcurve is `(turn, start + rate t)`
        let (turn, across, start, rate) = match turning {
            ParamAxis::U => (from.x, rate.x, from.y, rate.y),
            ParamAxis::V => (from.y, rate.y, from.x, rate.x),
        };
        if across != 0.0 || rate == 0.0 {
            return None;
        }
        let row = net.iso(turning, turn).ok()?;
        let (row, start, rate) = if rate < 0.0 {
            (row.reversed(), -start, -rate)
        } else {
            (row, start, rate)
        };
        let row = if rate == 1.0 && start == 0.0 {
            row
        } else {
            on_knots(&row, |k| (k - start) / rate)?
        };
        Some(Self {
            new,
            pcurve,
            row,
            owed,
        })
    }
}

/// `c` on its knots mapped by `to` (increasing), its stored points kept: a rational curve's
/// homogeneous ones, which its points and weights give only to rounding.
fn on_knots(c: &NurbsCurve<3>, to: impl Fn(f64) -> f64) -> Option<NurbsCurve<3>> {
    let knots = KnotVector::new(c.degree(), c.knots().iter().map(|&k| to(k)).collect()).ok()?;
    match (c.weighted_points(), c.weights()) {
        (Some(p), Some(w)) => NurbsCurve::from_homogeneous(knots, p.to_vec(), w.to_vec()),
        _ => NurbsCurve::new(knots, c.points().to_vec(), None),
    }
    .ok()
}

/// The image of an edge that two pieces of one revolution share, both of them
/// moved, with its record (row `PF7043`): a net's own row at the edge's turn. Each side's net is
/// its face's offset at the same `uv` and its pcurve a line along the meridians, so at every
/// parameter the net's point there is the edge's own point moved, to the net's bound and the
/// edge's accuracy. The two moved alike, they are one surface along the edge: they touch and have
/// no section, and the pin carries it (`EdgeuseOffset`, a tangent sector).
///
/// Each side's row is tried on both sides, over all the two rows share (the pieces may be
/// continued by different margins), where the replacement finds its new ends: its gap from each
/// net's point on that side's pcurve is bounded at every parameter ([`pcurve_edge_gap`]), the
/// row's rounding and its knots' included. The image ends there, so no edge on it leaves what is
/// bounded. The first within `tol` of both is the image,
/// that bound recorded; the record is deferred where a net's fit is, and none is given where
/// `proofs` does not take it. `None` leaves the edge to the faces' section.
///
/// **Cost.** Up to four gaps of a curve from a net's row, in closed form where the row is on the
/// net's own knots.
fn moved_meridian(
    sides: &[MovedRow<'_>; 2],
    proofs: Proofs,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Curve, Arc<Recorded>)> {
    let owed = sides.iter().find_map(|s| s.owed);
    if owed.is_some_and(|b| !proofs.accepts(BoundSite::FitWithin, &b)) {
        return None;
    }
    let [a, b] = sides.each_ref().map(|s| s.row.domain());
    let over = Extent1d::new(a.min().max(b.min()), a.max().min(b.max()))?;
    // the bound recorded is past the gap by at most this
    let aim = Aim::Width(tol / 64.0);
    sides.iter().find_map(|from| {
        let image = Curve::Nurbs(Arc::new(from.row.trimmed(over).ok()?));
        let mut bound = 0.0_f64;
        for on in sides {
            let gap = pcurve_edge_gap(on.new, on.pcurve, &image, &over, aim, budget, stop).ok()?;
            bound = bound.max(gap.upper());
        }
        if bound > tol {
            return None;
        }
        let length = Length::from_mm(bound);
        let basis = owed.unwrap_or(Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: length,
            method: Method::Interval,
            reads: Reads::NONE,
        }));
        let acc = Accuracy::new(length)?;
        Some((image, Arc::new(Recorded { acc, basis })))
    })
}

/// Whether a face of `body` has a pole at `v`.
fn at_pole(body: &Brep, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|v| {
        v.edges()
            .any(|e| matches!(e.geometry().shape, EdgeShape::Collapsed))
    })
}

/// [`SAMPLES`] parameters evenly over `ivl`, both ends included.
pub(crate) fn samples(ivl: Extent1d) -> Vec<f64> {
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

/// Records `p` as vertex `v`'s new point, or checks it against the one recorded.
fn put(ends: &mut BTreeMap<VertexId, Point3>, v: VertexId, p: Point3, tol: f64) -> bool {
    if let Some(q) = ends.get(&v) {
        return (*q - p).length() <= tol;
    }
    ends.insert(v, p);
    true
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The tube of radius `r` about z over the heights `[lo, hi]` as a net, its turn along `u`
    /// over `[0, 1]`, its height along `v`, its radius `bump` more at one control point: a smooth
    /// wave of the cubic generator, nought outside `(0.76, 0.84)`.
    fn tube(r: f64, [lo, hi]: [f64; 2], bump: f64) -> Surface {
        let ring = [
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
        let mut tall = vec![lo; 4];
        tall.extend([0.76, 0.78, 0.80, 0.82, 0.84]);
        tall.extend([hi; 4]);
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (i, (x, y)) in ring.iter().enumerate() {
            for j in 0..9 {
                // the control heights of `z = v`
                let z = (tall[j + 1] + tall[j + 2] + tall[j + 3]) / 3.0;
                let r = if j == 4 { r + bump } else { r };
                points.push([r * x, r * y, z]);
                weights.push(if i % 2 == 0 { 1.0 } else { 0.5_f64.sqrt() });
            }
        }
        let turn = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let net = NurbsSurface::new(
            KnotVector::new(2, turn).unwrap(),
            KnotVector::new(3, tall).unwrap(),
            Net::new(9, 9, points).unwrap(),
            Some(Net::new(9, 9, weights).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    const ALL: [f64; 2] = [0.0, 3.0];
    const ZONE: f64 = 1e-6;

    /// The pcurve `(turn + off t, from + rate t)`.
    fn along(from: f64, rate: f64, off: f64) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(0.3, from), Vec2::new(off, rate)).unwrap())
    }

    /// The image of the edge under `p`, two faces on the tube of radius 2 going on `new`.
    fn image(
        new: [&Surface; 2],
        p: &Curve2,
        owed: [Option<Basis>; 2],
        proofs: Proofs,
    ) -> Option<(Curve, Arc<Recorded>)> {
        let old = tube(2.0, ALL, 0.0);
        let sides = [
            MovedRow::new(&old, new[0], p, owed[0])?,
            MovedRow::new(&old, new[1], p, owed[1])?,
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        moved_meridian(&sides, proofs, ZONE, &mut budget, &stop)
    }

    /// The image is on the edge's own parameter whichever way and however fast the edge runs
    /// along the meridian; an edge that turns, however little, has none.
    #[test]
    fn a_meridians_image_runs_as_its_edge_does() {
        let new = tube(2.5, ALL, 0.0);
        for (from, rate) in [(0.0, 1.0), (0.5, 1.5), (3.0, -1.0), (2.75, -2.0)] {
            let of = |off| {
                image(
                    [&new, &new],
                    &along(from, rate, off),
                    [None; 2],
                    Proofs::Prove,
                )
            };
            let (got, record) = of(0.0).unwrap();
            for t in [0.25, 0.3, 0.77, 1.25] {
                let want = new.point(Point2::new(0.3, from + rate * t));
                assert!(got.point(t).distance(want) < 1e-12, "{from} {rate} at {t}");
            }
            assert!(record.acc.length().mm() <= ZONE);
            assert!(matches!(record.basis, Basis::Certified(_)));
            assert!(of(1e-12).is_none(), "{from} {rate}");
        }
    }

    /// Two nets that agree at every station of the edge and part by 0.001 between two of them
    /// have no image, whichever side the wave is on and whichever comes first; a wave under the
    /// zone is recorded.
    #[test]
    fn a_wave_between_the_stations_is_seen() {
        let (plain, p) = (tube(2.5, ALL, 0.0), along(0.0, 1.0, 0.0));
        let of = |a: &Surface, b: &Surface| image([a, b], &p, [None; 2], Proofs::Prove);
        let peak = |waved: &Surface| {
            let at = |s: &Surface, v: f64| s.point(Point2::new(0.3, v));
            for t in samples(Extent1d::new(0.0, 3.0).unwrap()) {
                assert!(at(waved, t).distance(at(&plain, t)) < 1e-12, "station {t}");
            }
            at(waved, 0.8).distance(at(&plain, 0.8))
        };
        let waved = tube(2.5, ALL, 0.0015);
        assert!((peak(&waved) - 0.001).abs() < 1e-5);
        assert!(of(&waved, &plain).is_none());
        assert!(of(&plain, &waved).is_none());
        // the same wave on both is one surface again
        assert!(of(&waved, &waved).is_some());
        let slight = tube(2.5, ALL, 3e-7);
        for (a, b) in [(&slight, &plain), (&plain, &slight)] {
            let bound = of(a, b).unwrap().1.acc.length().mm();
            assert!(peak(&slight) <= bound && bound <= ZONE, "{bound}");
        }
    }

    /// Faces moved by unlike distances have no image; nets continued by unlike margins have one
    /// over what they share.
    #[test]
    fn a_meridians_image_is_what_both_nets_hold() {
        let p = along(0.0, 1.0, 0.0);
        let of = |a: &Surface, b: &Surface| image([a, b], &p, [None; 2], Proofs::Prove);
        let near = tube(2.5, ALL, 0.0);
        let far = tube(2.501, ALL, 0.0);
        assert!(of(&near, &far).is_none() && of(&far, &near).is_none());
        let longer = tube(2.5, [-0.5, 2.75], 0.0);
        for (a, b) in [(&near, &longer), (&longer, &near)] {
            let (Curve::Nurbs(c), _) = of(a, b).unwrap() else {
                panic!()
            };
            assert_eq!((c.domain().min(), c.domain().max()), (0.0, 2.75));
        }
    }

    /// A fit that owes its proof, on either face, makes the record owe it, and Prove takes none.
    #[test]
    fn a_deferred_fit_defers_the_images_record() {
        let (new, p) = (tube(2.5, ALL, 0.0), along(0.0, 1.0, 0.0));
        let basis = Basis::Deferred {
            owed: scx_num::cert::Owed::FitWithin,
        };
        for owed in [[Some(basis), None], [None, Some(basis)]] {
            assert!(image([&new, &new], &p, owed, Proofs::Prove).is_none());
            let (_, record) = image([&new, &new], &p, owed, Proofs::Sample).unwrap();
            assert_eq!(record.basis, basis);
        }
    }

    /// An edge's end past what its image holds is placed by no image: the shared range of two nets
    /// ends short of it, the edge running either way along the meridian and at any rate. An end the
    /// image holds keeps its image.
    #[test]
    fn an_end_the_image_does_not_hold_has_no_image() {
        let (whole, short) = (tube(2.5, ALL, 0.0), tube(2.5, [-0.5, 2.75], 0.0));
        for (from, rate) in [
            (0.0, 1.0),
            (0.0, 1.5),
            (3.0, -1.0),
            (3.0, -2.0),
            (3.0, -0.7),
        ] {
            let p = along(from, rate, 0.0);
            for nets in [[&whole, &short], [&short, &whole]] {
                let (got, _) = image(nets, &p, [None; 2], Proofs::Prove).unwrap();
                // the edge's parameter at the height `v`
                let at = |v: f64| (v - from) / rate;
                assert!(held_point(&got, at(3.0)).is_none(), "{from} {rate}");
                assert!(held_point(&got, at(2.8)).is_none(), "{from} {rate}");
                for v in [0.0, 2.75] {
                    let q = held_point(&got, at(v)).unwrap();
                    let want = whole.point(Point2::new(0.3, v));
                    assert!(q.distance(want) < 1e-12, "{from} {rate} at {v}");
                }
            }
        }
    }

    /// A straight image that ends 2^-13 short of the edge gives no point there, wherever the
    /// parameter's origin lies and whichever end is short. At 2^36 that is 8 steps of the parameter
    /// and still 1.2e-4 mm of the row. Every number here is exact.
    #[test]
    fn a_short_image_is_short_at_any_origin() {
        let cut = 1.0 / 8192.0;
        for a in [0.0, 68_719_476_736.0] {
            let row = |t0: f64, z0: f64, t1: f64, z1: f64| {
                let knots = KnotVector::new(1, vec![t0, t0, t1, t1]).unwrap();
                let points = vec![[0.0, 0.0, z0], [0.0, 0.0, z1]];
                Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
            };
            // the edge runs over `[a, a + 1]`, up the row and then down it
            let up = row(a, 0.0, a + 1.0 - cut, 1.0 - cut);
            let down = row(a + cut, 1.0 - cut, a + 1.0, 0.0);
            let z = |c: &Curve, t: f64| held_point(c, t).map(|p| p.z);
            assert_eq!([z(&up, a), z(&up, a + 1.0)], [Some(0.0), None], "{a}");
            assert_eq!([z(&down, a), z(&down, a + 1.0)], [None, Some(0.0)], "{a}");
            assert_eq!(z(&up, a + 1.0 - cut), Some(1.0 - cut), "{a}");
            assert_eq!(z(&down, a + cut), Some(1.0 - cut), "{a}");
            // one step past the end is past it
            assert_eq!(z(&up, (a + 1.0 - cut).next_up()), None, "{a}");
            assert_eq!(z(&down, (a + cut).next_down()), None, "{a}");
        }
    }

    /// A vertex where one carried edge's image falls short is placed by no other carried edge's
    /// image either, whichever of the two is read first.
    #[test]
    fn a_short_image_keeps_other_images_off_its_vertex() {
        use scx_brep::op::PlainCx;
        let doc = scx_brep::Document::default();
        let one = Length::from_mm(1.0);
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        let body = scx_make::block(&f, [one; 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let v = body.vertices().next().unwrap();
        let pair: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).take(2).collect();
        assert_eq!(pair.len(), 2);
        let cut = 1.0 / 8192.0;
        // the edge's own row, `short` of it cut off at `v`
        let row = |e: EdgeId, short: f64| {
            let edge = body.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!()
            };
            let (mut a, mut b) = (interval.min(), interval.max());
            if edge.ends()[0] == v.id() {
                a += short;
            } else {
                b -= short;
            }
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let points = [a, b].map(|t| curve.point(t)).map(|p| [p.x, p.y, p.z]);
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
            ))
        };
        for (shorts, held) in [
            ([0.0, 0.0], true),
            ([cut, 0.0], false),
            ([0.0, cut], false),
            ([cut, cut], false),
        ] {
            let given: BTreeMap<_, _> = pair
                .iter()
                .zip(shorts)
                .map(|(&e, s)| (e, row(e, s)))
                .collect();
            let (records, moved) = (BTreeMap::new(), pair.iter().copied().collect());
            let mut images = BTreeMap::new();
            carried_end_images(
                &body,
                (&given, &records, &moved),
                &BTreeMap::new(),
                &mut images,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(images.contains_key(&v.id()), held, "{shorts:?}");
            // the far ends keep their images
            assert_eq!(images.len(), 2 + usize::from(held), "{shorts:?}");
        }
    }

    /// The same on a body: a block's edge whose given image is cut short of one end, or of the
    /// other, or runs the whole way.
    #[test]
    fn a_short_image_places_only_the_end_it_holds() {
        use scx_brep::op::PlainCx;
        let doc = scx_brep::Document::default();
        let one = Length::from_mm(1.0);
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        let body = scx_make::block(&f, [one; 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let edge = body.edges().next().unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!()
        };
        let ends = edge.ends();
        let (lo, hi) = (interval.min(), interval.max());
        let cut = 0.1 * (hi - lo);
        for (a, b, held) in [
            (lo, hi, [true, true]),
            (lo + cut, hi, [false, true]),
            (lo, hi - cut, [true, false]),
        ] {
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let points = [a, b].map(|t| curve.point(t)).map(|p| [p.x, p.y, p.z]);
            let row = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            let given = BTreeMap::from([(edge.id(), Curve::Nurbs(Arc::new(row)))]);
            let (records, moved) = (BTreeMap::new(), BTreeSet::from([edge.id()]));
            let mut images = BTreeMap::new();
            carried_end_images(
                &body,
                (&given, &records, &moved),
                &BTreeMap::new(),
                &mut images,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(ends.map(|v| images.contains_key(&v)), held, "{a} {b}");
        }
    }
}
