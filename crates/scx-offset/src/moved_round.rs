// Written for solidcorex. Apache-2.0.
//! A round that moves with both its supports and has no closed form (row `PF742`): a stored
//! blend of a chord's width or of a conic section, whose supports both move by its own
//! distance. The moved round is the round's points moved along its normals. It is no blend of
//! the moved supports at a recorded size, so it is not made again; it stays tangent to them
//! along its moved rails, so the body keeps its topology.
//!
//! **A coaxial round.** A ball rolled round the common axis of its supports is its section turned
//! about that axis (a ring, horn or spindle torus), and moved it is the moved section turned about
//! the same axis. Such a round goes on that net, a few exact rational spans whatever its size,
//! at the same `uv` ([`crate::surface::revolved_round`], row `PF10176`): proved within its
//! rounding, so it owes nothing of its own. Decided from the round's definition; one the move
//! takes past its axis is fitted as below, where the fold is read. Every other round is fitted to
//! an aim in mm, so its net, and all that reads it, still grows with its size.
//!
//! **The net.** The round's own net can hold a hundred thousand points (a pipe's branch), and a
//! certified offset of it does not finish. The moved round is fitted instead from its points
//! ([`approximate_sampled`]), a tenth of the zone from them: the face goes on that net. The fit
//! is judged at points of its own, [`PLACES`] of every span each way, which are none of the
//! fit's, and refused where one is farther than the aim ([`NetWhy::Apart`]). It is never given
//! a looser aim. What stands on it is recorded as sampled ([`Owed::MovedRound`]).
//!
//! **Too tight.** At the same points the round's larger principal curvature toward the move is
//! read within the face, off the round's net, whose points and normals are the ones moved (the
//! pin reads its base's net too, `sheets::least_wall_at`; row `PF8713`): a move past its radius
//! folds the round, refused as a fold ([`OffsetSurfaceError::Collapses`]), as the pin's
//! `certified_offset` refuses it. Where the net's reading is as near folding as an estimate of
//! how far the net bends from the round ([`Surface::drawn_curvatures`]), the round's own
//! definition is read there instead ([`bend_toward`]).
//!
//! **The rails.** The net touches the moved supports along its first and last rows, so there is
//! no section to trace there: those rows are the moved edges, given to the replacement, which
//! holds them to both faces.
//!
//! **The joins.** Two pieces of one round, over a division of a wall, end on one section. Their nets run
//! smoothly on into each other there, so there is no section to trace either: the moved edge is the
//! nets' column ([`joins`]). So does a round where it runs on along a stretch of its walls' own round
//! and the torus or cylinder beside it is the same ball's (row `PF13824`).
//!
//! **The mitres.** The edge between a moved round and the round beside it, at a corner that
//! moves as one point, is not met on the net but solved on the moved round itself
//! ([`MovedRound::exact`], `crate::stations::mitre`, row PF9011).
//!
//! **The record.** Every edge of the moved round is recorded as sampled ([`recorded`]). A rail
//! stands at what the fit achieved there, measured: its largest distance from both its faces,
//! read at points of every piece of the rail (`rail_gap`), and never less than the fit's aim
//! (row PF2850); a gap past the aim is recorded as it is. The proof owed is that gap enclosed
//! (as `scx_surface::pcurve_edge_gap` encloses it), after the net's distance from the moved
//! round. Any other edge of the round stands within the zone. An edge that runs smoothly into the
//! face beside it, decided at samples ([`joins`]), is recorded as a rail is, on every piece of it in
//! the result ([`pieces`]), whether or not a face beside it is such a round.
//!
//! **Cost.** The fit's samples and four points of each of its spans, each one evaluation of the
//! round; then five points of each piece of each rail on each of its two faces. Nothing is read
//! of a body without such a round.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, EntityChanges, Face, FaceId, Use, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{
    ApproximateError, OffsetError as SurfaceOffsetError, ProceduralError, Surface, SurfaceAim,
    SurfaceFnF64, approximate_sampled,
};

use crate::error::{
    NetWhy, OffsetDefect, OffsetError, OffsetSurfaceError, OffsetUnsupported, Part,
};
use crate::margin::{extension_margin, outward_sign};
use crate::stations::pay;
use crate::surface::{clamped, implicit};

/// The fit's aim in approximation tolerances: a tenth of the zone.
const AIM: f64 = 0.2;

/// Where each span of the net is judged, each way: Gauss's two places, between the evenly
/// spaced ones the fit measures itself at.
const PLACES: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];

/// How near its two ends are on a line that closes on itself, in mm: the resolution's zone.
const CLOSED: f64 = 1.0e-5;

/// The slack of an image that keeps a parameter as it was made ([`kept`]).
const EXACT: f64 = 1.0e-9;

/// How far, of its radius, a net's line may stand from an arc of one radius and still read as a
/// round's ([`on_arcs`]): a stored round's net is fitted to 5e-6.
const ARCS: f64 = 1.0e-4;

/// The slack of a traced one: a round's end traced across a torus wanders by the trace's own gap. Only a
/// first look, since the line taken for it is measured in space ([`runs_into`]).
const NEARLY: f64 = 1.0e-3;

/// The net's degree each way.
const DEGREE: usize = 3;

/// A round moved along its normals.
#[derive(Debug, Clone)]
pub(crate) struct MovedRound {
    /// The net the face goes on.
    pub net: Surface,
    /// Whether the net is the moved round to its rounding, proved, and not a fit judged at points.
    pub proved: bool,
    /// The round's rails on it.
    pub rails: BTreeMap<EdgeId, Curve>,
    /// The round's own surface moved along its normals, read from its definition
    /// ([`implicit`]): what the net was fitted to.
    pub exact: Surface,
    /// The part of the round the net was fitted over: the face's box and its margin.
    pub over: Extent2d,
}

/// The round `face` lies on, moved by `along` its natural normal (module docs), over the face's
/// box grown by its extension margin as far as the round goes; `Err` inside for a net not within
/// the aim.
///
/// # Errors
///
/// [`OffsetSurfaceError::Collapses`] for a fold, [`OffsetSurfaceError::NoBox`],
/// [`OffsetSurfaceError::Stopped`], and the fit's own refusals.
pub(crate) fn moved_round(
    face: Face<'_>,
    along: Length,
    distances: &BTreeMap<FaceId, f64>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<MovedRound, NetWhy>, OffsetSurfaceError> {
    let round = face.surface();
    let d = along.mm();
    let over = face
        .uv_box()
        .and_then(|b| {
            let margin = extension_margin(face, distances).unwrap_or(0.0);
            clamped(scx_surface::grown_by(round, b, margin), round)
        })
        .ok_or(OffsetSurfaceError::NoBox)?;
    if let Some(net) = crate::surface::revolved_round(round, d, AIM * aim, budget, stop)? {
        let over = net.domain();
        return Ok(Ok(MovedRound {
            rails: rails(face, &net),
            net: Surface::Nurbs(net),
            proved: true,
            exact: implicit(round, along, over)?,
            over,
        }));
    }
    let moved = Moved { round, d, over };
    let aim = SurfaceAim {
        within: AIM * aim,
        degrees: (DEGREE, DEGREE),
    };
    let fit = approximate_sampled(&moved, &aim, budget, stop).map_err(|e| match e {
        ApproximateError::Stopped(_) => OffsetSurfaceError::Stopped,
        e => OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(ProceduralError::Fit(e))),
    })?;
    // the points that judge it, and the round's curvature there
    let face_box = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    for cell in &fit.cells {
        stop.check().map_err(|_| OffsetSurfaceError::Stopped)?;
        let (u, v) = (cell.uv.x_interval(), cell.uv.y_interval());
        for (a, b) in PLACES.iter().flat_map(|&a| PLACES.map(|b| (a, b))) {
            let at = Point2::new(lerp(u, a), lerp(v, b));
            // a move of one over the curvature toward it folds the round
            if face_box.contains_point(at, 0.0)
                && let Some(k) = bend_toward(round, at, d)
                && k * d.abs() >= 1.0
            {
                return Err(OffsetSurfaceError::Collapses {
                    part: Part::Fold { at },
                    radius: 1.0 / k - d.abs(),
                    at: d.signum() / k,
                });
            }
            let [x, y, z] = moved.eval(at.x, at.y);
            let off = fit
                .surface
                .point(at.to_array(), [Approach::Above; 2])
                .map_or(f64::INFINITY, |q| {
                    (Vec3::from(q) - Vec3::new(x, y, z)).length()
                });
            // a point that is not finite is not within the aim
            if off.is_nan() || off > aim.within {
                return Ok(Err(NetWhy::Apart));
            }
        }
    }
    // a round that closes on itself repeats where its net does too
    let net = fit.surface.with_periods();
    let rails = rails(face, &net);
    Ok(Ok(MovedRound {
        net: Surface::Nurbs(Arc::new(net)),
        rails,
        proved: false,
        exact: implicit(round, along, over)?,
        over,
    }))
}

/// The larger principal curvature of `round` at `at` toward a move by `d`, read off its net on
/// either side of a knot there (its bend may jump at one). Where a move by `d` folds the net or
/// not within the estimate of how far the net bends from the round, the round's definition says:
/// the ball is solved there.
fn bend_toward(round: &Surface, at: Point2, d: f64) -> Option<f64> {
    let toward = |[k1, k2]: [f64; 2]| if d > 0.0 { k1 } else { -k2 };
    let mut most: Option<f64> = None;
    for side in [Approach::Above, Approach::Below] {
        let drawn = round.drawn_curvatures(at, [side; 2]);
        let k = match drawn.map(|(k, off)| (toward(k), off)) {
            Some((k, off)) if (k - 1.0 / d.abs()).abs() > off => Some(k),
            _ => round.principal_curvatures(at, [side; 2]).map(toward),
        };
        if let Some(k) = k {
            most = Some(most.map_or(k, |m| m.max(k)));
        }
    }
    most
}

/// The pairs of faces of `body` that `keep` takes, a round moved in place with its supports
/// (this module, told by `Owed::MovedRound` on the edge's record) and the face
/// across one of its edges, which a look at points finds clear of each other but along that
/// edge ([`stands_clear`]), each the lower id first (row `PF8713`).
/// A pair with an edge the look does not settle is left out.
pub(crate) fn beside_moved(
    body: &Brep,
    keep: impl Fn(FaceId, FaceId) -> bool,
) -> BTreeSet<(FaceId, FaceId)> {
    let mut clear = BTreeSet::new();
    let mut open = BTreeSet::new();
    for edge in body.edges() {
        let moved = edge.accuracy().is_some_and(|r| {
            matches!(
                r.basis.lead(),
                Basis::Sampled {
                    owed: Owed::MovedRound
                }
            )
        });
        let mut faces = edge.fins().filter_map(|fin| body.face(fin.face));
        let (true, Some(f), Some(g), None) = (moved, faces.next(), faces.next(), faces.next())
        else {
            continue;
        };
        let pair = (f.id().min(g.id()), f.id().max(g.id()));
        if pair.0 == pair.1 || !keep(pair.0, pair.1) {
            continue;
        }
        // one of the two is the round, on a net; the other on a closed form
        let looks = |f, g| stands_clear(body, f, g, edge.id());
        if looks(f, g) || looks(g, f) {
            clear.insert(pair);
        } else {
            open.insert(pair);
        }
    }
    &clear - &open
}

/// Whether a look at points finds the round `f` clear of the face `g` across `edge`, both faces
/// of `body` and `f` moved in place with its supports: the decision `Owed::MovedRoundBeside`
/// (row `PF8713`) reads. `g` lies on a plane, cylinder, cone, sphere or torus; the two outward
/// normals agree at the middle of `edge`; and every point looked at stands off the whole of `g`'s
/// surface by more than the edge's accuracy (never under the net's distance from the moved round:
/// [`recorded`]), all on the side where `f`'s other edges reach farthest. The points are those of
/// `f`'s net at [`PLACES`] of every span the whole face reaches ([`Face::uv_whole`]), on both
/// sides of a closed net's cut and past an open end, and five of each other edge of `f`, but the
/// ends of `edge` itself. What runs past an open end by no more than the edge's accuracy
/// ([`run_on`]) is within it of the net's end, and has no points of its own. A net all on the far
/// side crosses nothing, but its own edges are not there: it is no clear round either. A point
/// within that accuracy of the surface, as where the round's ball touches it past the edge, must
/// stand strictly past the end of `g` itself ([`End`]).
///
/// Where `f` runs smoothly on over another of its edges into `g` again, or into another piece of
/// `g`'s surface (a torus cut by its own seam), it touches that surface there as it does along
/// `edge` (row `PF13824`): the points of that edge are on it, to its accuracy. The two leave such
/// edges slowly, slowest at a corner, so a place of that net within the accuracy of the surface is
/// the contact still where every place from it to an end of the net is.
///
/// Where `f` comes back over `g` nowhere ([`all_past`]), a point strictly past `g`'s end may also
/// stand on the far side of `g`'s surface carried on, by no more than its distance past the end:
/// none of `g` is there. So a corner's small edge, 0.01 past the end, may dip under the cylinder
/// carried on; a round bent up past its neighbour is still not clear. Where `f` may come back over
/// `g`, any point on the far side sends the pair to the full question, wherever it stands. The
/// points looked at prove nothing between them of `f`'s height.
pub(crate) fn stands_clear(body: &Brep, f: Face<'_>, g: Face<'_>, edge: EdgeId) -> bool {
    let (Surface::Nurbs(net), Some(e)) = (f.surface(), body.edge(edge)) else {
        return false;
    };
    let (Some(record), Some(whole)) = (e.accuracy(), f.uv_whole()) else {
        return false;
    };
    let by = record.acc.length().mm();
    // the outward normals at the edge's middle
    let outward = |face: Face<'_>, edge: EdgeId| {
        let u = face.uses().find(|u| u.edge().id() == edge)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let at = curve.point(interval.mid());
        let n = face.surface().normal(at, [Approach::Above; 2])?;
        Some(n.as_vec() * outward_sign(face))
    };
    let (Some(nf), Some(ng)) = (outward(f, edge), outward(g, edge)) else {
        return false;
    };
    if nf.dot(ng).is_nan() || nf.dot(ng) <= 0.0 {
        return false;
    }
    let end = End::of(g, e, ng, by, body.resolution().zone().mm());
    let into = end.as_ref().map_or(Vec3::ZERO, |end| end.into);
    let Some((inner, run_on)) = run_on(net, &whole, into) else {
        return false;
    };
    let over = if run_on.far <= by { inner } else { whole };
    let all_past = end
        .as_ref()
        .is_some_and(|end| all_past(net, &inner, run_on, end));
    // the other edges where `f` runs smoothly on into `g`'s own surface: into `g` again, or into
    // a piece of it beside `g`
    let onto: BTreeSet<EdgeId> = f
        .uses()
        // a spline has no height to look at, so none is compared
        .filter(|u| u.edge().id() != edge && !matches!(g.surface(), Surface::Nurbs(_)))
        .filter(|u| {
            let id = u.edge().id();
            let across = u.edge().fins().find(|fin| fin.face != f.id());
            let on = across.and_then(|fin| body.face(fin.face));
            on.filter(|on| on.id() == g.id() || crate::smooth::one_surface(body, on.id(), g.id(), on.surface(), g.surface()))
                .and_then(|on| Some(outward(f, id)?.dot(outward(on, id)?)))
                .is_some_and(|d| d > 0.0)
        })
        .map(|u| u.edge().id())
        .collect();
    let met: BTreeSet<VertexId> = (onto.iter().filter_map(|&id| body.edge(id)))
        .chain([e])
        .flat_map(Edge::ends)
        .collect();
    // the other edges' points, each with its edge's accuracy, whether it is on one of these edges
    // or an end of `edge`, and how high it stands
    let mut read: Vec<(Point3, f64, bool, f64)> = Vec::new();
    for u in f.uses().filter(|u| u.edge().id() != edge) {
        let other = u.edge();
        let EdgeShape::Curve { curve, interval } = other.shape() else {
            continue;
        };
        let on = onto.contains(&other.id());
        let shared = other.ends().map(|v| on || met.contains(&v));
        let zone = body.resolution().zone().mm();
        let off = other.accuracy().map_or(zone, |r| r.acc.length().mm());
        for (at, shared) in [
            (0.0, shared[0]),
            (0.25, on),
            (0.5, on),
            (0.75, on),
            (1.0, shared[1]),
        ] {
            let p = curve.point(lerp(*interval, at));
            let Some(h) = height(g.surface(), p) else {
                return false;
            };
            read.push((p, off, shared, h));
        }
    }
    let side = read
        .iter()
        .fold(0.0_f64, |m, r| if r.3.abs() > m.abs() { r.3 } else { m });
    if side.abs() <= by {
        return false;
    }
    // `off` is how far `p` may stand from where it was read
    let clear = |p: Point3, off: f64, h: f64| {
        let h = h * side.signum();
        let past = end
            .as_ref()
            .map_or(f64::NEG_INFINITY, |end| end.past(p) - off);
        h > by || (past > 0.0 && (h >= -by || (all_past && h >= -past)))
    };
    let edges_clear = read.iter().all(|&(p, off, shared, h)| {
        if shared {
            h.abs() <= by.max(off)
        } else {
            clear(p, off, h)
        }
    });
    if !edges_clear {
        return false;
    }
    let places = |axis: ParamAxis, x: Extent1d| -> Option<Vec<f64>> {
        let mut lines = vec![x.min()];
        lines.extend(net.knot_lines(axis, x.min(), x.max())?.map(|l| l.at));
        lines.push(x.max());
        let spans = lines.iter().zip(lines.iter().skip(1));
        Some(
            spans
                .flat_map(|(a, b)| PLACES.map(|p| a + (b - a) * p))
                .collect(),
        )
    };
    let (Some(us), Some(vs)) = (
        places(ParamAxis::U, over.x_interval()),
        places(ParamAxis::V, over.y_interval()),
    ) else {
        return false;
    };
    let heights: Option<Vec<Vec<f64>>> = (us.iter())
        .map(|&u| {
            let at = |&v: &f64| height(g.surface(), f.surface().point(Point2::new(u, v)));
            vs.iter().map(at).collect()
        })
        .collect();
    let Some(heights) = heights else {
        return false;
    };
    // within the accuracy of `g`'s surface, and so at every place from there to an end of the net
    let height_at = |i: usize, j: usize| heights.get(i).and_then(|row| row.get(j)).copied();
    let touches = |i: usize, j: usize| height_at(i, j).is_some_and(|h| h.abs() <= by);
    let runs_out = |i: usize, j: usize| {
        (0..=i).all(|k| touches(k, j))
            || (i..us.len()).all(|k| touches(k, j))
            || (0..=j).all(|k| touches(i, k))
            || (j..vs.len()).all(|k| touches(i, k))
    };
    us.iter().enumerate().all(|(i, &u)| {
        vs.iter().enumerate().all(|(j, &v)| {
            let p = f.surface().point(Point2::new(u, v));
            height_at(i, j).is_some_and(|h| clear(p, 0.0, h))
                || (!onto.is_empty() && runs_out(i, j))
        })
    })
}

/// Where a face ends at one of its edges: a plane with all of the face, its edges' tolerances
/// with it, on one side.
struct End {
    /// A point of the plane at the edge's middle, square to the face there.
    o: Point3,
    /// That plane's normal, into the face.
    into: Vec3,
    /// How far past that plane counts as past the face: the face's own farthest reach past it,
    /// and the shared edge's accuracy more.
    reach: f64,
    /// The shared edge's accuracy.
    by: f64,
}

impl End {
    /// Where `g`, whose outward normal at the middle of `edge` is `out`, ends at `edge`; `by` is
    /// the edge's accuracy and `zone` that of an edge with none recorded. `None` where `g` stands
    /// on both sides of the plane by more than `by`. Read off the hulls of `g`'s edges
    /// ([`Curve::hull_points`]), so of all of each edge, and only on a surface where they tell of the inside too: a plane,
    /// and a cylinder whose axis runs mostly through the plane, along whose lines the way into `g`
    /// only grows. A cap of a sphere past its great circle has its rim on one side and itself on
    /// both: `None`, as for every other surface.
    fn of(g: Face<'_>, edge: Edge<'_>, out: Vec3, by: f64, zone: f64) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let o = curve.point(interval.mid());
        let along = curve.tangent_dir(interval.mid(), Approach::Above)?.as_vec();
        let into = out.cross(along);
        let into = into * (1.0 / into.length());
        let told = match g.surface() {
            Surface::Plane(_) => true,
            Surface::Cylinder(c) => c.frame().z().as_vec().dot(into).abs() > 0.5,
            _ => false,
        };
        if !told {
            return None;
        }
        // how far `g`'s edges reach into it and out past the plane, with their tolerances and
        // without
        let (mut read_in, mut read_out) = (0.0_f64, 0.0_f64);
        let (mut reach_in, mut reach_out) = (0.0_f64, 0.0_f64);
        for u in g.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let within = edge.accuracy().map_or(zone, |r| r.acc.length().mm());
            let (hull, off) = curve.hull_points(interval.min(), interval.max())?;
            let off = Ivl::new(-off, off);
            for p in hull {
                let x = along_from(o, into, [p.x, p.y, p.z].map(|c| Ivl::from(c) + off));
                read_in = read_in.max(x.hi);
                read_out = read_out.max(-x.lo);
                reach_in = reach_in.max(x.hi + within);
                reach_out = reach_out.max(within - x.lo);
            }
        }
        let (into, reach) = if read_out <= by && read_in > by {
            (into, reach_out)
        } else if read_in <= by && read_out > by {
            (into * -1.0, reach_in)
        } else {
            return None;
        };
        let reach = reach + by;
        Some(Self { o, into, reach, by })
    }

    /// How far `p` stands past the face's reach: not positive where it does not.
    fn past(&self, p: Point3) -> f64 {
        -(p - self.o).dot(self.into) - self.reach
    }
}

/// How far `p` stands along `dir` from `o`, enclosed.
fn along_from(o: Point3, dir: Vec3, [x, y, z]: [Ivl; 3]) -> Ivl {
    let from = |c: Ivl, o: f64, d: f64| (c - Ivl::from(o)) * Ivl::from(d);
    from(x, o.x, dir.x) + from(y, o.y, dir.y) + from(z, o.z, dir.z)
}

/// How far a net runs on past its open ends over a box in uv, from its point on the end nearest in
/// uv: at most, and at most along the direction asked.
#[derive(Clone, Copy)]
pub(crate) struct RunOn {
    pub(crate) far: f64,
    pub(crate) along: f64,
}

/// The part of `over` inside the open ends of `net`, and how far the net runs on past them over
/// the rest, by its end pieces continued, `along` the direction `dir`. Each piece of the rest, a
/// span long, is enclosed: a point of it is the point across the end moved by the net's partials
/// over the piece ([`NurbsSurface::partials_over_continued`]) times its way past. Along a
/// direction with a period the pieces are the net's own, whichever copy `over` is on. `None`
/// where nothing of `over` is inside, a piece is not enclosed, or a period, rounded, does not
/// end on the net's last knot ([`NurbsSurface::period_meets_knots`]).
pub(crate) fn run_on(
    net: &NurbsSurface<3>,
    over: &Extent2d,
    dir: Vec3,
) -> Option<(Extent2d, RunOn)> {
    // the pieces of one axis, each with its way past an end, and the range inside the ends
    type Pieces = (Vec<(Ivl, Ivl)>, [f64; 2]);
    let pieces = |axis: ParamAxis, x: Extent1d| -> Option<Pieces> {
        let (lo, hi) = (x.min(), x.max());
        let d = net.knot_vector(axis).domain();
        let repeats = net.period(axis).is_some();
        if !net.period_meets_knots(axis) {
            return None;
        }
        let (a, b) = if repeats {
            (lo, hi)
        } else {
            (lo.max(d.min()), hi.min(d.max()))
        };
        if a.is_nan() || b.is_nan() || a > b {
            return None;
        }
        // a range on another copy is read where the net's own knots are, on both sides of the
        // cut where it passes one: the end pieces are continued past those knots alone
        let mut out = Vec::new();
        for (a, b) in (net.parts_read(axis, Ivl::new(a, b))?.iter()).map(|t| (t.lo, t.hi)) {
            if repeats && !(d.min() <= a && b <= d.max()) {
                return None;
            }
            let mut lines = vec![a];
            lines.extend(net.knot_lines(axis, a, b)?.map(|l| l.at));
            lines.push(b);
            out.extend(
                lines
                    .iter()
                    .zip(lines.iter().skip(1))
                    .map(|(&s, &t)| (Ivl::new(s, t), Ivl::from(0.0))),
            );
        }
        if lo < a {
            out.push((Ivl::new(lo, a), Ivl::new(lo, a) - Ivl::from(a)));
        }
        if hi > b {
            out.push((Ivl::new(b, hi), Ivl::new(b, hi) - Ivl::from(b)));
        }
        Some((out, [a, b]))
    };
    let (us, [u0, u1]) = pieces(ParamAxis::U, over.x_interval())?;
    let (vs, [v0, v1]) = pieces(ParamAxis::V, over.y_interval())?;
    let mut most = RunOn {
        far: 0.0,
        along: 0.0,
    };
    for &(u, du) in &us {
        for &(v, dv) in &vs {
            if du.mag() == 0.0 && dv.mag() == 0.0 {
                continue;
            }
            let jet = net
                .partials_over_continued::<1>([u, v], 0, About::Middle)
                .ok()?;
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let [x, y, z] = [0, 1, 2].map(|k: usize| {
                let part = |s: [Ivl; 3]| {
                    s.get(k)
                        .copied()
                        .unwrap_or(Ivl::new(f64::NEG_INFINITY, f64::INFINITY))
                };
                part(su) * du + part(sv) * dv
            });
            let far = (x * x + y * y + z * z).mag().sqrt() * (1.0 + 4.0 * f64::EPSILON);
            let along = along_from(Point3::new(0.0, 0.0, 0.0), dir, [x, y, z]).hi;
            if !(far.is_finite() && along.is_finite()) {
                return None;
            }
            most.far = most.far.max(far);
            most.along = most.along.max(along);
        }
    }
    Some((Extent2d::from_bounds(u0, v0, u1, v1)?, most))
}

/// Whether a round on `net` comes back over the face that ends at `end` nowhere, but for the
/// shared edge's accuracy. `inner` is the whole face's box in uv inside the net's open ends. The
/// net is asked over every knot rectangle that meets it, closed, so with no gap between two of
/// them: each lies in the hull of its control points, enclosed from the net as it is evaluated
/// ([`NurbsSurface::visit_hulls_over`]: its stored numerators over its weights, not the points it
/// was given). What the face has past an open end stands farther along by [`run_on`] at most.
/// Where the sum is on the face's side of the plane nowhere by more than that accuracy, no point
/// of the round is: between two points looked at too, and inside as on the rim.
fn all_past(net: &NurbsSurface<3>, inner: &Extent2d, run_on: RunOn, end: &End) -> bool {
    let past = |hull: &Hull| {
        hull.points()
            .iter()
            .all(|&p| {
                let x = along_from(end.o, end.into, p) + Ivl::from(run_on.along);
                x.hi <= end.by
            })
            .then_some(())
    };
    net.visit_hulls_over(inner, past).is_some()
}

/// How far `p` stands off the whole of `s`, signed by the side: a plane, cylinder, cone, sphere or
/// ring torus; `None` for any other surface.
fn height(s: &Surface, p: Point3) -> Option<f64> {
    // `p` from the axis and along it
    let about = |frame: &Frame| {
        let (v, z) = (p - frame.origin(), frame.z().as_vec());
        let along = v.dot(z);
        ((v - z * along).length(), along)
    };
    match s {
        Surface::Plane(k) => Some((p - k.frame().origin()).dot(k.frame().z().as_vec())),
        Surface::Cylinder(k) => Some(about(k.frame()).0 - k.radius().mm()),
        Surface::Sphere(k) => Some((p - k.frame().origin()).length() - k.radius().mm()),
        Surface::Cone(k) => {
            let (off, along) = about(k.frame());
            let slope = k.slope();
            let r = k.radius().mm() + slope * along;
            // past the apex the cone is its other nappe
            Some((off - r.abs()) / scx_num::fmath::hypot(slope, 1.0))
        }
        Surface::Torus(k) if k.major().mm() > k.minor().mm() => {
            let (off, along) = about(k.frame());
            Some(scx_num::fmath::hypot(off - k.major().mm(), along) - k.minor().mm())
        }
        _ => None,
    }
}

/// The rails of `face` on its new net: each edge it meets another face along whose image runs
/// along the round (one `v` throughout) is the net's row there.
fn rails(face: Face<'_>, net: &NurbsSurface<3>) -> BTreeMap<EdgeId, Curve> {
    let mut out = BTreeMap::new();
    for u in face.uses() {
        let edge = u.edge();
        if edge.fins().all(|f| f.face == face.id()) {
            continue;
        }
        if let Some((ParamAxis::V, _, row)) = own_line(&u, net, EXACT) {
            out.insert(edge.id(), row);
        }
    }
    out
}

/// The edges along a constant parameter of a face that moves onto a net, where there is no section of
/// the two moved faces to trace, each with the net's row or column it moves onto.
///
/// - **Two pieces of one round** over a division of a wall (issue 2829), both in `rounds`. The ball
///   stands at one place for both, so the moved edge is a column of either net.
/// - **A face the net runs smoothly into** ([`runs_into`], row `PF13824`): a torus the round's own
///   ball rolled on, or beside a round written as a net the wall it is tangent to. The two touch
///   along the moved edge, and nothing crosses there.
///
/// The second is decided at samples, so those edges are named apart ([`Joined::sampled`]): each owes
/// its proof whatever the two faces owe. The edges of `given` are left alone but for the rounds' own. `new` is each moved face's new
/// surface, `alongs` how far it moves along its natural normal.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn joins(
    body: &Brep,
    (is_round, arcs): (impl Fn(FaceId) -> bool, impl Fn(Face<'_>) -> bool),
    given: &BTreeMap<EdgeId, Curve>,
    (new, alongs): (&BTreeMap<FaceId, &Surface>, &BTreeMap<FaceId, f64>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Joined, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut out = BTreeMap::new();
    let mut sampled = BTreeSet::new();
    // the edges one round ends on so far, each with its column of that round's net
    let mut ends: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    let mut arced: BTreeSet<FaceId> = BTreeSet::new();
    for face in new.keys().filter_map(|&f| body.face(f)) {
        pay(budget, stop)?;
        if arcs(face) {
            arced.insert(face.id());
        }
    }
    for (&f, &net) in new {
        let (Some(face), Surface::Nurbs(net)) = (body.face(f), net) else {
            continue;
        };
        let round = is_round(f);
        if !round && !matches!(face.surface(), Surface::Nurbs(_)) {
            continue;
        }
        for u in face.uses() {
            pay(budget, stop)?;
            let edge = u.edge();
            if out.contains_key(&edge.id()) || (!round && given.contains_key(&edge.id())) {
                continue;
            }
            let mut across = edge.uses().filter(|n| n.face().id() != f);
            let (Some(other), None) = (across.next(), across.next()) else {
                continue;
            };
            // one of the two is a round's: two walls of a spline form that meet smoothly are traced
            // as they were
            let beside = [f, other.face().id()];
            if !beside.iter().any(|f| is_round(*f) || arced.contains(f)) {
                continue;
            }
            let both = round && is_round(other.face().id());
            let slack = if both { EXACT } else { NEARLY };
            let (axis, at, line) = match own_line(&u, net, slack) {
                // a round's rows are its rails, given with it ([`rails`])
                Some((ParamAxis::V, ..)) if round => continue,
                Some(own) => own,
                None => continue,
            };
            if both {
                match ends.remove(&edge.id()) {
                    Some(column) => out.insert(edge.id(), column),
                    None => ends.insert(edge.id(), line),
                };
            } else if runs_into(
                [&u, &other],
                (net, axis, at),
                (new, alongs, zone),
                budget,
                stop,
            )? {
                out.insert(edge.id(), line);
                sampled.insert(edge.id());
            }
        }
    }
    Ok(Joined {
        lines: out,
        sampled,
    })
}

/// What [`joins`] gives.
#[derive(Debug, Default)]
pub(crate) struct Joined {
    /// Each edge's line on its net.
    pub(crate) lines: BTreeMap<EdgeId, Curve>,
    /// The edges among them that [`runs_into`] decided, at samples.
    pub(crate) sampled: BTreeSet<EdgeId>,
}

/// The edges of a result that `edges` of its source went to, by `changes`: each itself where it is
/// still there, and every piece of it where it was cut.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn pieces(
    edges: &BTreeSet<EdgeId>,
    changes: &EntityChanges<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, OffsetError> {
    let mut out = BTreeSet::new();
    if edges.is_empty() {
        return Ok(out);
    }
    let kept = changes.kept_index(|n| (0..n).try_for_each(|_| pay(budget, stop)))?;
    for &e in edges {
        pay(budget, stop)?;
        for piece in kept.of(e) {
            pay(budget, stop)?;
            out.insert(piece);
        }
    }
    Ok(out)
}

/// Where the ends of `lines` stand, each a net's own row or column given for its edge ([`rails`],
/// [`joins`]): the net's point at the end's own place along it, or where the line crosses a seam
/// that ends there ([`on_seam`]). Left out are an edge whose line is no
/// net's own and a vertex two lines do not agree on to the zone.
///
/// The faces beside such a line are tangent along it, so an edge that ends on it (a cylinder's own
/// seam) meets the net at next to no angle: a crossing sought there slides along that edge, 2e-4
/// for a net within 1e-8, and the loop closes past itself where the next vertex stands near.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn line_ends(
    body: &Brep,
    lines: &BTreeMap<EdgeId, Curve>,
    new: &BTreeMap<FaceId, &Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Point3>, OffsetError> {
    let zone = body.resolution().zone().mm();
    let mut out: BTreeMap<VertexId, Point3> = BTreeMap::new();
    let mut apart: BTreeSet<VertexId> = BTreeSet::new();
    for (&e, line) in lines {
        let Some(edge) = body.edge(e) else { continue };
        for u in edge.uses() {
            pay(budget, stop)?;
            let (Some(on @ Surface::Nurbs(net)), UseGeom::Pcurve { curve, interval }) =
                (new.get(&u.face().id()), u.geom())
            else {
                continue;
            };
            let Some((axis, at, own)) = own_line(&u, net, NEARLY) else {
                continue;
            };
            if own != *line {
                continue;
            }
            for (v, t) in edge
                .ends()
                .into_iter()
                .zip([interval.min(), interval.max()])
            {
                let p = curve.point(t);
                let along = match axis {
                    ParamAxis::U => p.y,
                    ParamAxis::V => p.x,
                };
                let place = |x: f64| {
                    on.point(match axis {
                        ParamAxis::U => Point2::new(at, x),
                        ParamAxis::V => Point2::new(x, at),
                    })
                };
                let p = match seam_at(body, v, new, u.face().id()) {
                    Some(seam) => on_seam(place, along, &seam, budget, stop)?,
                    None => place(along),
                };
                if out.insert(v, p).is_some_and(|q| q.distance(p) > zone) {
                    apart.insert(v);
                }
            }
            break;
        }
    }
    out.retain(|v, _| !apart.contains(v));
    Ok(out)
}

/// A closed face's own seam that ends at a vertex: the face's new surface, and the parameter round
/// it the seam keeps, with the period.
struct Seam<'a> {
    on: &'a Surface,
    at: f64,
    period: f64,
}

/// The seam of a face other than `f`, closed in `u`, that ends at `v`; `None` with none or two.
fn seam_at<'a>(
    body: &Brep,
    v: VertexId,
    new: &BTreeMap<FaceId, &'a Surface>,
    f: FaceId,
) -> Option<Seam<'a>> {
    let mut found = None;
    for edge in body.vertex(v)?.edges() {
        let uses: Vec<Use<'_>> = edge.uses().collect();
        let [a, b] = uses.as_slice() else { continue };
        let g = a.face().id();
        if g != b.face().id() || g == f {
            continue;
        }
        let Some((ParamAxis::U, at)) = kept(a, EXACT) else {
            continue;
        };
        let on = *new.get(&g)?;
        let Some(period) = on.domain().u.period() else {
            continue;
        };
        if found.replace(Seam { on, at, period }).is_some() {
            return None;
        }
    }
    found
}

/// The place of the line `place` nearest its parameter `x` where it crosses `seam`, found by the
/// secant: the end of an edge recorded a little beside the seam would carry that past it, and the
/// face's loop would go round more than once. `place(x)` where the steps do not settle.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn on_seam(
    place: impl Fn(f64) -> Point3,
    x: f64,
    seam: &Seam<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, OffsetError> {
    /// The first step, of the line's parameter and the farthest from `x`, and the most steps.
    const STEP: f64 = 1e-4;
    const STEPS: usize = 6;
    let start = place(x);
    let mut off = |x: f64| -> Result<Option<f64>, OffsetError> {
        pay(budget, stop)?;
        let foot = crate::stations::inverted(seam.on.invert(place(x), None, None, budget, stop))?;
        Ok(foot.map(|i| {
            let d = i.foot().at.x - seam.at;
            d - seam.period * (d / seam.period).round()
        }))
    };
    let (mut a, mut b) = (x, x + STEP);
    let (Some(mut fa), Some(mut fb)) = (off(a)?, off(b)?) else {
        return Ok(start);
    };
    for _ in 0..STEPS {
        if fa == fb {
            break;
        }
        let c = b - fb * (b - a) / (fb - fa);
        if !c.is_finite() || (c - x).abs() > STEP {
            break;
        }
        let Some(fc) = off(c)? else { break };
        (a, fa, b, fb) = (b, fb, c, fc);
        if fc.abs() <= EXACT {
            return Ok(place(c));
        }
    }
    Ok(start)
}

/// The parameter the image of `u` keeps at every sample of the edge, to `slack` of its way in the
/// other, and its value half-way: `U` for a column. The ends and the middle do not tell: the foot of
/// a round on a pipe stands at one height there and dips between them. `None` for an edge of no
/// length too.
fn kept(u: &Use<'_>, slack: f64) -> Option<(ParamAxis, f64)> {
    let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
        (u.edge().shape(), u.geom())
    else {
        return None;
    };
    let at: Vec<Point2> = (crate::smooth::samples(*interval).into_iter())
        .map(|t| curve.point(t))
        .collect();
    let (first, last) = (at.first()?, at.last()?);
    let middle = curve.point(interval.mid());
    let one = |of: fn(&Point2) -> f64, run: f64| {
        run != 0.0 && (at.iter()).all(|p| (of(p) - of(&middle)).abs() <= slack * run.abs())
    };
    if one(|p| p.x, last.y - first.y) {
        Some((ParamAxis::U, middle.x))
    } else if one(|p| p.y, last.x - first.x) {
        Some((ParamAxis::V, middle.y))
    } else {
        None
    }
}

/// The moved edge of `u` as the row or column of `net` its image keeps to `slack` ([`kept`]), run the
/// way the edge runs, with what it keeps; `None` where it keeps neither or the net has no such line.
///
/// A line that closes on itself and holds more than the edge (the foot of a round on a pipe whose
/// own seam cuts it, row `PF13824`) is cut half-way between the edge's ends and the line's on each
/// side: its two ends are one place, and a vertex there would be found at either.
fn own_line(u: &Use<'_>, net: &NurbsSurface<3>, slack: f64) -> Option<(ParamAxis, f64, Curve)> {
    let (axis, at) = kept(u, slack)?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let [from, to] = [interval.min(), interval.max()].map(|t| {
        let p = curve.point(t);
        match axis {
            ParamAxis::U => p.y,
            ParamAxis::V => p.x,
        }
    });
    let mut line = Curve::Nurbs(Arc::new(net.iso(axis, at).ok()?));
    if let ParamDomain::Bounded(over) = line.domain() {
        let (lo, hi) = (from.min(to), from.max(to));
        let cut = Extent1d::new(0.5 * (over.min() + lo), 0.5 * (hi + over.max()))?;
        let closed = line.point(over.min()).distance(line.point(over.max())) <= CLOSED;
        if closed
            && cut != over
            && over.contains_value(cut.min(), 0.0)
            && over.contains_value(cut.max(), 0.0)
        {
            line = line.restrict(cut).ok()?;
        }
    }
    Some((axis, at, if to < from { line.reversed() } else { line }))
}

/// Whether `f` lies on a net whose lines one way read as arcs of one radius all along it, to one part
/// in [`ARCS`], as those of a round's spline copy do, and a cylinder's and a torus's. Read at five
/// points of each of five lines: it only says which edges are asked ([`runs_into`] decides each).
pub(crate) fn on_arcs(f: Face<'_>) -> bool {
    let Surface::Nurbs(net) = f.surface() else {
        return false;
    };
    let d = net.domain();
    let ways: [fn([f64; 2]) -> [f64; 2]; 2] = [|[a, b]| [a, b], |[a, b]| [b, a]];
    ways.into_iter().any(|way| {
        let point = |a: f64, b: f64| {
            let [x, y] = way([a, b]);
            f.surface().point(Point2::new(
                lerp(d.x_interval(), x),
                lerp(d.y_interval(), y),
            ))
        };
        let mut first: Option<f64> = None;
        [0.1, 0.3, 0.5, 0.7, 0.9].into_iter().all(|a| {
            // the arc through three points, and two more on it
            let [p, q, r] = [0.1, 0.4, 0.8].map(|b| point(a, b));
            let (pq, pr) = (q - p, r - p);
            let n = pq.cross(pr);
            let nn = n.dot(n);
            if nn <= 1.0e-12 * pq.dot(pq) * pr.dot(pr) {
                return false;
            }
            let to = (n.cross(pq) * pr.dot(pr) + pr.cross(n) * pq.dot(pq)) * (0.5 / nn);
            let (centre, radius) = (p + to, to.length());
            let one = *first.get_or_insert(radius);
            (radius - one).abs() <= ARCS * one
                && [0.25, 0.65]
                    .into_iter()
                    .all(|b| ((point(a, b) - centre).length() - radius).abs() <= ARCS * radius)
        })
    })
}

/// Whether the moved face on `net` runs smoothly into the one across its edge (`u` its own use)
/// along the net's line `kept` of `axis`: at each sample of the edge the two faces' moves agree to the
/// zone, the line's point there is the edge's point so moved, and it lies on the other face's new
/// surface, each to the zone.
///
/// The faces are tangent along such an edge, so their offsets touch along it and have no section
/// ([`crate::smooth::moved_edges`] has the same rule for a line, an arc, and a spline on a closed
/// form). Nothing is said of the edge between its samples: a round's edge is recorded as sampled
/// ([`recorded`]), and the replacement holds every edge it is given to both its faces.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn runs_into(
    [u, other]: [&Use<'_>; 2],
    (net, axis, kept): (&NurbsSurface<3>, ParamAxis, f64),
    (new, alongs, zone): (&BTreeMap<FaceId, &Surface>, &BTreeMap<FaceId, f64>, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let (f, g) = (u.face(), other.face());
    let (
        Some(onto),
        Some(&df),
        Some(&dg),
        UseGeom::Pcurve {
            curve: on,
            interval,
        },
        UseGeom::Pcurve { curve: beside, .. },
    ) = (
        new.get(&g.id()),
        alongs.get(&f.id()),
        alongs.get(&g.id()),
        u.geom(),
        other.geom(),
    )
    else {
        return Ok(false);
    };
    for t in crate::smooth::samples(*interval) {
        pay(budget, stop)?;
        let at = on.point(t);
        let normal = |s: &Surface, at: Point2| s.normal(at, [Approach::Above; 2]);
        let (Some(a), Some(b)) = (
            normal(f.surface(), at),
            normal(g.surface(), beside.point(t)),
        ) else {
            return Ok(false);
        };
        let by = a.as_vec() * df;
        if (by - b.as_vec() * dg).length() > zone {
            return Ok(false);
        }
        let on_line = match axis {
            ParamAxis::U => [kept, at.y],
            ParamAxis::V => [at.x, kept],
        };
        let Ok(p) = net.point(on_line, [Approach::Above; 2]) else {
            return Ok(false);
        };
        let p = Point3::ORIGIN + Vec3::from(p);
        if p.distance(f.surface().point(at) + by) > zone {
            return Ok(false);
        }
        let foot = crate::stations::inverted(onto.invert(p, None, None, budget, stop))?;
        if foot.is_none_or(|i| i.foot().distance > zone) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `body` with the edges of `rounds`, and those of `joined`, recorded as sampled (module docs, "The
/// record"). `joined` are the edges [`runs_into`] decided, as they stand in `body` ([`pieces`]): they
/// owe the same where neither face beside them is one of `rounds`, as between two nets of a spline
/// copy. A rail (`rails`: a row of the net given as the moved edge) or a joined edge is recorded at
/// the larger of its measured gap ([`rail_gap`]) and the fit's aim, `AIM * aim`: the fit's achieved
/// distance, never the aim alone, and the measured gap where it is past the aim. Any other edge of a
/// round stands within the zone, as an edge with no record does. Each keeps a larger
/// accuracy it has.
///
/// # Errors
///
/// [`NetWhy::Apart`] (inside [`OffsetError::Unsupported`]) for a rail whose gap is not
/// finite, [`OffsetError::Stopped`], [`OffsetError::Exhausted`], and the finish's defects.
pub(crate) fn recorded(
    body: &Brep,
    rounds: &[FaceId],
    (rails, joined): (&BTreeSet<EdgeId>, &BTreeSet<EdgeId>),
    aim: f64,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, OffsetError> {
    let stop = cx.stop;
    let Some(within) = Accuracy::new(body.resolution().zone()) else {
        return Ok(body.clone());
    };
    // the edges to record, each with the face a gap that is not finite is told of
    let mut owing: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
    for face in rounds.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            pay(budget, stop)?;
            owing.entry(u.edge().id()).or_insert_with(|| face.id());
        }
    }
    for edge in joined.iter().filter_map(|&e| body.edge(e)) {
        pay(budget, stop)?;
        if let Some(fin) = edge.fins().next() {
            owing.entry(edge.id()).or_insert(fin.face);
        }
    }
    let mut draft = body.edit();
    for (id, face) in owing {
        let Some(edge) = body.edge(id) else { continue };
        let floor = if rails.contains(&id) || joined.contains(&id) {
            let gap = rail_gap(edge, budget, stop)?;
            if !gap.is_finite() {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                    face,
                    why: NetWhy::Apart,
                }));
            }
            Accuracy::new(Length::from_mm(gap.max(AIM * aim))).unwrap_or(within)
        } else {
            within
        };
        if let Some(g) = draft.edge_mut(id) {
            let acc = g
                .accuracy
                .as_deref()
                .map_or(floor, |r| if r.acc > floor { r.acc } else { floor });
            scx_brep::op::rewrite(
                &mut g.accuracy,
                Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: Owed::MovedRound,
                    },
                })),
            );
        }
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The largest distance, read at points, between `edge`'s curve and each of its faces through
/// its pcurve there, `|S(p(t)) - C(t)|` (a pcurve shares its edge's parameter): at the ends,
/// the middle and [`PLACES`] of every piece between the curve's and the pcurves' knots inside
/// the edge's interval. Infinite where a point is not finite or a use is not a pcurve. A unit is
/// paid for each knot and each piece before it is read.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn rail_gap(edge: Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<f64, OffsetError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(f64::INFINITY);
    };
    let (lo, hi) = (interval.min(), interval.max());
    let inside = |k: &[f64], budget: &mut Budget| -> Result<Vec<f64>, OffsetError> {
        let mut out = Vec::new();
        for &t in k {
            pay(budget, stop)?;
            if t > lo && t < hi {
                out.push(t);
            }
        }
        Ok(out)
    };
    let mut breaks = vec![lo, hi];
    if let Curve::Nurbs(n) = curve {
        breaks.extend(inside(n.knots(), budget)?);
    }
    let mut pcurves = Vec::new();
    for u in edge.uses() {
        let UseGeom::Pcurve { curve: p, .. } = u.geom() else {
            return Ok(f64::INFINITY);
        };
        if let Curve2::Nurbs(n) = p {
            breaks.extend(inside(n.knots(), budget)?);
        }
        pcurves.push((u.face().surface(), p));
    }
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut most = 0.0_f64;
    for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
        pay(budget, stop)?;
        let at = [0.0, 0.5, 1.0]
            .into_iter()
            .chain(PLACES)
            .map(|f| a + (b - a) * f);
        for t in at {
            let c = curve.point(t);
            for (s, p) in &pcurves {
                let off = (s.point(p.point(t)) - c).length();
                // a point that is not finite is not within any accuracy
                if off.is_nan() {
                    return Ok(f64::INFINITY);
                }
                most = most.max(off);
            }
        }
    }
    Ok(most)
}

/// The round's points moved by `d` along its unit normals, over a box of its domain.
struct Moved<'a> {
    round: &'a Surface,
    d: f64,
    over: Extent2d,
}

impl SurfaceFnF64<3> for Moved<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn eval(&self, u: f64, v: f64) -> [f64; 3] {
        // the far sides are approached from inside
        let end = self.over.max();
        let side = |x: f64, end: f64| {
            if x >= end {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let uv = Point2::new(u, v);
        let sides = [side(u, end.x), side(v, end.y)];
        let Some(n) = self.round.normal(uv, sides) else {
            return [f64::NAN; 3];
        };
        let p = self.round.point(uv) + n.as_vec() * self.d;
        [p.x, p.y, p.z]
    }
}

/// `e` at the fraction `f` of it.
fn lerp(e: Extent1d, f: f64) -> f64 {
    e.min() + (e.max() - e.min()) * f
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;

    /// The allowance on the shared edge.
    const B: f64 = 1.0e-5;

    /// A unit cube with its top at `z = 0`, whose side at `y = 0` is drawn instead on the net
    /// `(x, y(v), z(v))`, `v` from 0 at the top's edge to 1 at the bottom's, `y` and `z` cubics
    /// given by their control values. The bottom leans to where that side now ends. The edge the
    /// side shares with the top is recorded as a moved round's within [`B`]. With it that side,
    /// the top and the edge.
    fn cube_with(y: [f64; 4], z: [f64; 4]) -> (Brep, FaceId, FaceId, EdgeId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = Frame::WORLD.offset(-1.0).unwrap();
        let cube = scx_make::block(&at, [Length::from_mm(1.0); 3], &mut plain.cx(&doc))
            .unwrap()
            .body;
        let side = |is: &dyn Fn(Point3, Point3) -> bool| {
            cube.faces()
                .find(|f| f.bounding_box().is_some_and(|b| is(b.min(), b.max())))
                .unwrap()
        };
        let f = side(&|_, b| b.y < 0.5);
        let (g, bottom) = (side(&|a, _| a.z > -0.5), side(&|_, b| b.z < -0.5));
        // a point of the flat side, taken to the net's control point for it
        let drawn = |p: Point3| {
            let k = [0.0, 1.0, 2.0, 3.0]
                .iter()
                .position(|k| (k + 3.0 * p.z).abs() < 0.1)
                .unwrap();
            Point3::new(p.x, y[k], z[k])
        };
        let knots = |degree: usize, x: Extent1d| {
            let ends = [vec![x.min(); degree + 1], vec![x.max(); degree + 1]];
            KnotVector::new(degree, ends.concat()).unwrap()
        };
        let over = f.uv_box().unwrap();
        let (us, vs) = (over.x_interval(), over.y_interval());
        let mut points = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                let uv = Point2::new(lerp(us, f64::from(i) / 3.0), lerp(vs, f64::from(j) / 3.0));
                let p = drawn(f.surface().point(uv));
                points.push([p.x, p.y, p.z]);
            }
        }
        let points = Net::new(4, 4, points).unwrap();
        let net = NurbsSurface::new(knots(3, us), knots(3, vs), points, None).unwrap();
        let shared = f
            .uses()
            .map(|u| u.edge().id())
            .find(|&e| g.uses().any(|u| u.edge().id() == e))
            .unwrap();
        let ends: BTreeSet<_> = f.uses().flat_map(|u| u.edge().ends()).collect();
        // every edge's control points: the side's own run with the net, the others follow the
        // ends that moved
        let rows: BTreeMap<EdgeId, (Extent1d, Vec<Point3>)> = cube
            .edges()
            .map(|edge| {
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    panic!("a cube's edge has a curve");
                };
                let at = |k: f64| curve.point(lerp(*interval, k));
                let points = if f.uses().any(|u| u.edge().id() == edge.id()) {
                    [0.0, 1.0, 2.0, 3.0].map(|k| drawn(at(k / 3.0))).to_vec()
                } else {
                    let [a, b] = edge.ends().map(|v| ends.contains(&v));
                    let to = |moved: bool, p: Point3| if moved { drawn(p) } else { p };
                    vec![to(a, at(0.0)), to(b, at(1.0))]
                };
                (edge.id(), (*interval, points))
            })
            .collect();
        let mut draft = cube.edit();
        for (&id, (over, row)) in &rows {
            let points = row.iter().map(|p| [p.x, p.y, p.z]).collect();
            let curve = NurbsCurve::new(knots(row.len() - 1, *over), points, None).unwrap();
            let e = draft.edge_mut(id).unwrap();
            e.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(curve)),
                interval: *over,
            };
            if id == shared {
                e.accuracy = Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(B)).unwrap(),
                    basis: Basis::Sampled {
                        owed: Owed::MovedRound,
                    },
                }));
            }
        }
        for v in ends {
            let v = draft.vertex_mut(v).unwrap();
            v.point = drawn(v.point);
        }
        for face in cube.faces().filter(|h| h.id() != f.id()) {
            let Surface::Plane(plane) = face.surface() else {
                panic!("a cube's face is a plane");
            };
            let mut frame = *plane.frame();
            if face.id() == bottom.id() {
                // square to `x` and to the way from where the side ends to the back, `(1, -1)`
                let back = Vec3::new(0.0, 1.0 - y[3], -1.0 - z[3]);
                let n = Vec3::new(1.0, 0.0, 0.0).cross(back);
                let n = n * n.dot(frame.z().as_vec()).signum();
                let o = Point3::new(0.0, 1.0, -1.0);
                frame = Frame::new(o, n, frame.x().as_vec()).unwrap();
            }
            draft
                .edit_face(face.id(), |r| {
                    for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        let (over, row) = &rows[&u.edge];
                        let points = row
                            .iter()
                            .map(|&p| frame.to_local(p))
                            .map(|p| [p.x, p.y])
                            .collect();
                        let image =
                            NurbsCurve::new(knots(row.len() - 1, *over), points, None).unwrap();
                        u.geom = UseGeom::Pcurve {
                            curve: Curve2::Nurbs(Arc::new(image)),
                            interval: *over,
                        };
                    }
                    r.surface = Surface::Plane(scx_surface::Plane::new(frame));
                })
                .unwrap();
        }
        draft
            .edit_face(f.id(), |r| r.surface = Surface::Nurbs(Arc::new(net)))
            .unwrap();
        (draft.finish(&doc).unwrap().0, f.id(), g.id(), shared)
    }

    /// The points of `f`'s one span the look reads.
    fn seen(f: Face<'_>) -> Vec<Point3> {
        let over = f.uv_box().unwrap();
        let (us, vs) = (over.x_interval(), over.y_interval());
        PLACES
            .iter()
            .flat_map(|&a| PLACES.map(|b| Point2::new(lerp(us, a), lerp(vs, b))))
            .map(|at| f.surface().point(at))
            .collect()
    }

    /// Row `PF8713`, t2's patch (review 1285E), for a crossing the look must not pass: the net
    /// `(u, v (v - 0.23), 60 B v^2 (v - 0.55))` beside the top of a cube. Its points at
    /// [`PLACES`] stand 8.9 B over the top, or within `B` of it and past the top's end. But it
    /// starts down, comes back over the top at `v = 0.23` and rises through it at `v = 0.55`. A
    /// quarter along its side edges it stands 1.125 B under the top, and that sends the pair to
    /// the full question.
    #[test]
    fn an_edge_on_the_far_side_sends_a_crossing_patch_to_the_full_question() {
        let y = [0.0, -0.23 / 3.0, (1.0 - 0.46) / 3.0, 0.77];
        let (body, f, g, edge) = cube_with(y, [0.0, 0.0, -11.0 * B, 27.0 * B]);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        for p in seen(f) {
            assert!(p.z > 8.0 * B || (p.z.abs() < B && p.y < -B), "{p:?}");
        }
        assert!(!stands_clear(&body, f, g, edge));
        assert!(beside_moved(&body, |_, _| true).is_empty());
    }

    /// Row `PF8713`: the same net, but rising from the start, `60 B v^2 (v + 0.1)`. Its first
    /// points stand 0.83 B over the top, within the allowance, and are passed only for standing
    /// past the top's end; the rest stand clear over it.
    #[test]
    fn a_round_near_its_neighbour_s_surface_past_its_end_is_clear() {
        let y = [0.0, -0.23 / 3.0, (1.0 - 0.46) / 3.0, 0.77];
        let (body, f, g, edge) = cube_with(y, [0.0, 0.0, 2.0 * B, 66.0 * B]);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        assert!(stands_clear(&body, f, g, edge));
        assert!(seen(f).iter().any(|p| p.z < B && p.y < -B));
    }

    /// Row `PF8713`: a net that leaves the top at its end and never comes back over it, dipping
    /// 3.1 B under the top carried on on its way: nothing of it can touch the top. The corners of a
    /// rounded box dip so past the end of the rounds beside them.
    #[test]
    fn a_round_wholly_past_its_neighbour_s_end_may_dip_under_its_surface() {
        let z = [0.0, 0.0, -100.0 / 3.0 * B, 100.0 * B];
        let (body, f, g, edge) = cube_with([0.0, -0.1, -0.3, -0.7], z);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        assert!(stands_clear(&body, f, g, edge));
    }

    /// Row `PF8713`, t2's second patch (review 1286S): `(u, v (v - 0.3), 120 B v^2 (v - 0.4))`. Its
    /// low readings all stand past the top's end and the others clear over it, but it comes back
    /// over the top at `v = 0.3`, 1.08 B under it, and rises through it at `v = 0.4`.
    #[test]
    fn a_crossing_patch_whose_low_points_are_all_past_the_end_is_asked_in_full() {
        let y = [0.0, -0.1, 0.4 / 3.0, 0.7];
        let (body, f, g, edge) = cube_with(y, [0.0, 0.0, -16.0 * B, 72.0 * B]);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        for p in seen(f) {
            assert!(p.z > B || p.y < -B, "{p:?}");
        }
        assert!(!stands_clear(&body, f, g, edge));
    }

    /// Row `PF8713`, t2's third patch (review 1291A): a net that comes back over the top at
    /// `t = 0.977`, still under it, and rises through it at `t = 0.987`. The whole net is not
    /// clear. Cut at `t = 0.97` with the face's trims left as they are, the face runs on past the
    /// net's open end by its end piece, and crosses the top there all the same.
    #[test]
    fn a_crossing_past_the_net_s_open_end_is_asked_in_full() {
        let y = [
            0.0,
            -4.0 * 0.977 * 0.997 / 3.0,
            (4.0 * 1.974 - 8.0 * 0.977 * 0.997) / 3.0,
            -4.0 * 0.023 * 0.003,
        ];
        let (body, f, g, edge) = cube_with(y, [0.0, 0.0, -98.7 * B / 3.0, 1.3 * B]);
        let clear = |b: &Brep| stands_clear(b, b.face(f).unwrap(), b.face(g).unwrap(), edge);
        assert!(!clear(&body));

        let whole = body.face(f).unwrap().surface();
        let Surface::Nurbs(net) = whole else {
            panic!("the side is a net");
        };
        // `t` runs from the top's edge, one end of the net along one axis
        let far = |uv: Point2| whole.point(uv).y.abs() + whole.point(uv).z.abs() > 1.0e-9;
        let d = net.domain();
        let top_is_last = !far(Point2::new(d.x_min(), d.y_max()));
        assert!(top_is_last || !far(Point2::new(d.x_min(), d.y_min())));
        let v = d.y_interval();
        let at = |t: f64| lerp(v, if top_is_last { 1.0 - t } else { t });
        let (low, high) = net.split(ParamAxis::V, at(0.97)).unwrap();
        let cut = if top_is_last { high } else { low };
        let cut = Surface::Nurbs(Arc::new(cut));
        let crossing = cut.point(Point2::new(d.mid().x, at(0.987)));
        assert!(
            crossing.z.abs() < 1.0e-12 && crossing.y > 30.0 * B,
            "{crossing:?}"
        );
        let doc = Document::default();
        let mut draft = body.edit();
        draft
            .edit_face(f, |r| {
                r.surface = cut;
                for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge != edge {
                        u.bound = Some(Arc::new(Recorded {
                            acc: Accuracy::new(Length::from_mm(0.05)).unwrap(),
                            basis: Basis::Measured,
                        }));
                    }
                }
            })
            .unwrap();
        let body = draft.finish(&doc).unwrap().0;
        assert!(!clear(&body));
        assert!(beside_moved(&body, |_, _| true).is_empty());
    }

    /// Row `PF8713`, review 1291A: a net that never comes back over the top, and a point of it
    /// 0.8 B over the top's surface but not yet past its end by more than the allowance: it is
    /// within both, so the pair is asked.
    #[test]
    fn a_point_near_both_the_surface_and_the_end_is_asked_in_full() {
        let y = [0.0, -2.5 * B, -5.0 * B, -7.5 * B];
        let (body, f, g, edge) = cube_with(y, [0.0, 0.0, 6.0 * B, 18.0 * B]);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        assert!(!stands_clear(&body, f, g, edge));
    }

    /// Row `PF8713`: a net is asked as it is evaluated. With weights of a few bits a control point
    /// given 0.99 B over the face, within the accuracy, is stored at 1.9 B, and there the net runs.
    #[test]
    fn a_round_is_held_past_the_end_by_the_net_it_is_evaluated_on() {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let y = 0.99 * B;
        let points = vec![[0.0, y, 0.0], [0.0, y, 1.0], [1.0, y, 0.0], [1.0, y, 1.0]];
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let end = End {
            o: Point3::new(0.0, 0.0, 0.0),
            into: Vec3::new(0.0, 1.0, 0.0),
            reach: 0.0,
            by: B,
        };
        let net = |w: Option<f64>| {
            let w = w.map(|w| Net::new(2, 2, vec![w; 4]).unwrap());
            let points = Net::new(2, 2, points.clone()).unwrap();
            NurbsSurface::new(line(), line(), points, w).unwrap()
        };
        let past = |net: &NurbsSurface<3>| {
            let (inner, run_on) = run_on(net, &over, end.into).unwrap();
            assert!(run_on.far == 0.0 && inner == over);
            all_past(net, &inner, run_on, &end)
        };
        assert!(past(&net(None)));
        let few = net(Some(f64::from_bits(52_000)));
        assert!(few.points().points().iter().all(|p| p[1] <= B));
        assert!(!past(&few));
    }

    /// A net through the closed `rows` of `(x, y, k)` on the knots `ring`, from `(x, y, 0)` at 0 to
    /// `(x, y, k)` at 1 along its other axis; `swapped` puts the closed axis second.
    fn closed_net(ring: &KnotVector, rows: &[(f64, f64, f64)], swapped: bool) -> NurbsSurface<3> {
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |&(x, y, k): &(f64, f64, f64), up: bool| [x, y, if up { k } else { 0.0 }];
        let n = rows.len();
        let net = if swapped {
            let points = [false, true]
                .into_iter()
                .flat_map(|up| rows.iter().map(move |r| at(r, up)));
            let points = Net::new(2, n, points.collect()).unwrap();
            NurbsSurface::new(line, ring.clone(), points, None)
        } else {
            let points = rows.iter().flat_map(|r| [at(r, false), at(r, true)]);
            let points = Net::new(n, 2, points.collect()).unwrap();
            NurbsSurface::new(ring.clone(), line, points, None)
        };
        net.unwrap().with_periods()
    }

    /// Row `PF8713`, review 1294W: a net closed along one axis, its height over `z = 0` growing
    /// along the other at 100 a unit on the line 1 of the first and at 1 on the lines 0, 2 and 3.
    /// Run on to 1.01 past its open end at 1 it stands 101 high, over the end at 100.5. A box a
    /// period away, or over the cut, reads the same pieces as the box at home, whichever way the
    /// net's axes lie.
    #[test]
    fn a_net_is_run_on_past_its_open_end_on_the_pieces_across_its_cut_too() {
        let ring = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let rows = [
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 100.0),
            (1.0, 1.0, 1.0),
            (0.0, 1.0, 1.0),
            (0.0, 0.0, 1.0),
        ];
        let end = End {
            o: Point3::new(0.0, 0.0, 100.5),
            into: Vec3::Z,
            reach: 0.0,
            by: B,
        };
        for swapped in [false, true] {
            let net = closed_net(&ring, &rows, swapped);
            let axis = if swapped { ParamAxis::V } else { ParamAxis::U };
            assert_eq!(net.period(axis), Some(4.0));
            let read = |lo: f64, hi: f64| {
                let over = if swapped {
                    Extent2d::from_bounds(0.0, lo, 1.01, hi)
                } else {
                    Extent2d::from_bounds(lo, 0.0, hi, 1.01)
                };
                let (inner, on) = run_on(&net, &over.unwrap(), end.into).unwrap();
                (on.along, all_past(&net, &inner, on, &end))
            };
            // each box, and the net's steepest over it times the 0.01 it runs on
            for (lo, hi, along) in [
                (0.0, 1.0, 1.0),
                (4.0, 5.0, 1.0),
                (-4.0, -3.0, 1.0),
                (3.5, 5.0, 1.0),
                (-0.5, 1.0, 1.0),
                (3.5, 4.5, 0.505),
                (0.5, 5.5, 1.0),
            ] {
                let (got, past) = read(lo, hi);
                assert!(
                    along <= got && got < along + 1.0e-9,
                    "{swapped} [{lo}, {hi}]: {got}"
                );
                assert!(!past || along < 0.51, "{swapped} [{lo}, {hi}]");
            }
            // clear of the steep line on every copy, the net does stay past the end
            for (lo, hi) in [(2.0, 3.0), (6.0, 7.0), (3.0, 4.0)] {
                assert!(read(lo, hi).1, "{swapped} [{lo}, {hi}]");
            }
        }
    }

    /// A net is read a rounding off the exact copy of a parameter: seven periods out, on the steep
    /// line between two others a few roundings away, which the exact copy lies past. The steep
    /// line is asked.
    #[test]
    fn a_net_run_on_is_asked_where_it_is_read() {
        let (t, steep) = (20.83771586844583, 0.30438253511249397_f64);
        let beside = [-4.0, 4.0].map(|k| steep + k * (steep.next_up() - steep));
        let ring = KnotVector::new(
            1,
            vec![
                -1.0 / 3.0,
                -1.0 / 3.0,
                beside[0],
                steep,
                beside[1],
                2.6,
                2.6,
            ],
        );
        let rows = [
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, 100.0),
            (0.0, 1.0, 1.0),
            (0.0, 0.0, 1.0),
        ];
        let net = closed_net(&ring.unwrap(), &rows, false);
        assert!(net.period_meets_knots(ParamAxis::U));
        assert_eq!(net.home(ParamAxis::U, t, Approach::Above).0, steep);
        let over = Extent2d::from_bounds(t, 0.0, t, 1.01).unwrap();
        let (_, on) = run_on(&net, &over, Vec3::Z).unwrap();
        assert!(1.0 <= on.along && on.along < 1.0 + 1e-9, "{}", on.along);
    }

    /// A range that comes to the cut from one side, or only rounds onto it, is read at the knots'
    /// other end too, where this net's row is 1.0001 high and not 1: run on as far again past its
    /// open end it goes 1.0001 on.
    #[test]
    fn a_net_run_on_up_to_its_cut_is_asked_at_both_ends_of_it() {
        let m = 1.0e6;
        let ring = KnotVector::new(1, vec![-1.0, -1.0, -0.75, -0.5, -0.375, 0.0, 0.0]).unwrap();
        let rows = [
            (m, 0.0, 1.0001),
            (m + 10.0, 0.0, 1.0),
            (m + 10.0, 1.0, 1.0),
            (m, 1.0, 1.0),
            (m, 0.0, 1.0),
        ];
        for swapped in [false, true] {
            let net = closed_net(&ring, &rows, swapped);
            for (to, along) in [
                (1.0, 1.0001),
                (1.0_f64.next_down(), 1.0001),
                (1.0_f64.next_down().next_down(), 1.0),
            ] {
                let over = if swapped {
                    Extent2d::from_bounds(0.0, 0.75, 2.0, to)
                } else {
                    Extent2d::from_bounds(0.75, 0.0, to, 2.0)
                };
                let (_, on) = run_on(&net, &over.unwrap(), Vec3::Z).unwrap();
                assert!(
                    along <= on.along && on.along < along + 1e-9,
                    "{swapped} {to:e}: {}",
                    on.along
                );
            }
        }
    }

    /// Row `PF8713`, review 1296D: a closed net from `-2^40` to `2^-14`, whose period rounds to
    /// `2^40` and so ends at 0, short of its last four spans. In them it stands 100 high at its
    /// open end and 101 at 1.01, over the end at 100.5: neither what runs on past the open end nor
    /// the hulls inside it are read by that period.
    #[test]
    fn a_net_whose_period_misses_its_last_knot_is_asked_in_full() {
        let (b, h) = (1_099_511_627_776.0_f64, 1.0 / 65536.0);
        let knots = [-b, -b, -0.5 * b, 0.0, h, 2.0 * h, 3.0 * h, 4.0 * h, 4.0 * h];
        let ring = KnotVector::new(1, knots.to_vec()).unwrap();
        let rows = [
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (2.0, 1.0, 1.0),
            (2.0, 2.0, 1.0),
            (1.0, 3.0, 100.0),
            (0.0, 2.0, 1.0),
            (0.0, 0.0, 1.0),
        ];
        let end = End {
            o: Point3::new(0.0, 0.0, 100.5),
            into: Vec3::Z,
            reach: 0.0,
            by: B,
        };
        for swapped in [false, true] {
            let net = closed_net(&ring, &rows, swapped);
            let axis = if swapped { ParamAxis::V } else { ParamAxis::U };
            assert_eq!(net.period(axis), Some(b));
            let high = if swapped {
                [1.01, 2.0 * h]
            } else {
                [2.0 * h, 1.01]
            };
            let p = net.point_over(high.map(Ivl::from), [Approach::Above; 2]);
            assert!((p[2].mid() - 101.0).abs() < 1.0e-9, "{:?}", p[2]);
            for lo in [-b, -0.5 * b] {
                let over = |past: f64| {
                    if swapped {
                        Extent2d::from_bounds(0.0, lo, past, 4.0 * h).unwrap()
                    } else {
                        Extent2d::from_bounds(lo, 0.0, 4.0 * h, past).unwrap()
                    }
                };
                assert!(run_on(&net, &over(1.01), end.into).is_none());
                // the hulls inside are read up to the last knot: the one at 100 is over the end once moved
                let on = |along: f64| RunOn { far: along, along };
                assert!(all_past(&net, &over(1.0), on(0.4), &end));
                assert!(!all_past(&net, &over(1.0), on(0.6), &end));
            }
        }
    }

    /// Row `PF8713`: every point looked at of this net stands past the top's end, or over the
    /// top by more than `B`; but between the quarter and the middle of its side edges it comes
    /// back over the end, `y = -4 v (v - 0.3) (v - 0.45)`, there 3 B under the top. It is not past
    /// the end as a whole, and its quarter points on the far side send the pair to the full
    /// question.
    #[test]
    fn a_round_that_comes_back_over_its_neighbour_between_two_points_is_asked_in_full() {
        let z = [0.0, 0.0, -20.0 * B, 40.0 * B];
        let (body, f, g, edge) = cube_with([0.0, -0.18, 0.64, -1.54], z);
        let (f, g) = (body.face(f).unwrap(), body.face(g).unwrap());
        let row = |v: f64| {
            (
                -4.0 * v * (v - 0.3) * (v - 0.45),
                100.0 * B * v * v * (v - 0.6),
            )
        };
        for v in [0.25, 0.5, 0.75, 1.0] {
            assert!(row(v).0 < -B, "{v}");
        }
        assert!(row(0.25).1 < -B && row(0.37).0 > B && row(0.37).1 < -B);
        for p in seen(f) {
            assert!(p.y < -B, "{p:?}");
        }
        assert!(!stands_clear(&body, f, g, edge));
    }

    /// Row `PF8713`: a cylinder ends at its arc, across which its axis runs. At its straight edge
    /// every edge of it may stand on one side while the wall itself bulges past them: no end is
    /// told there.
    #[test]
    fn a_cylinder_ends_at_its_arc_and_at_no_straight_edge() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let cube = scx_make::block(&Frame::WORLD, [Length::from_mm(4.0); 3], cx)
            .unwrap()
            .body;
        let upright = cube
            .edges()
            .find(|e| {
                e.bounding_box()
                    .is_some_and(|b| b.max().z - b.min().z > 3.0)
            })
            .unwrap()
            .id();
        let ask = scx_blend::BlendAsk {
            edges: vec![upright],
            size: scx_blend::Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let body = scx_blend::blend(&cube, &[ask], cx).unwrap().done.body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let (mut arcs, mut lines) = (0, 0);
        for u in wall.uses() {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c, .. }) =
                (u.geom(), u.edge().shape())
            else {
                panic!("a round's edge has a curve and an image");
            };
            let at = curve.point(interval.mid());
            let n = wall.surface().normal(at, [Approach::Above; 2]).unwrap();
            let end = End::of(wall, u.edge(), n.as_vec(), B, B);
            if matches!(c, Curve::Line(_)) {
                assert!(end.is_none());
                lines += 1;
            } else {
                assert!(end.is_some());
                arcs += 1;
            }
        }
        assert_eq!((arcs, lines), (2, 2));
    }

    /// A block as a spline copy, and its faces' surfaces.
    fn copied() -> Brep {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let sides = [3.0, 2.0, 1.0].map(Length::from_mm);
        let block = scx_make::block(&Frame::WORLD, sides, &mut plain.cx(&doc)).unwrap();
        scx_bodyq::nurbs_twin(&block.body, &[]).unwrap().body
    }

    /// The lines [`joins`] gives for `b`, every face kept on its surface and said to move by `by`.
    fn lines(b: &Brep, by: f64, budget: &mut Budget, stop: &Stop) -> Result<Joined, OffsetError> {
        let new = b.faces().map(|f| (f.id(), f.surface())).collect();
        let alongs = b.faces().map(|f| (f.id(), by)).collect();
        joins(
            b,
            (|_| false, |_| true),
            &BTreeMap::new(),
            (&new, &alongs),
            budget,
            stop,
        )
    }

    #[test]
    fn a_net_s_own_line_runs_as_its_edge_does() {
        let b = copied();
        let made = lines(&b, 0.0, &mut Budget::unlimited(), &Stop::new()).unwrap();
        // each was decided at samples, and is told so
        assert!(made.sampled.iter().eq(made.lines.keys()));
        let made = made.lines;
        assert_eq!(made.len(), b.edges().count());
        for e in b.edges() {
            let line = &made[&e.id()];
            let ParamDomain::Bounded(over) = line.domain() else {
                panic!("{:?} has no ends", e.id());
            };
            let [from, to] = e.ends().map(|v| b.vertex(v).unwrap().point());
            assert!(line.point(over.min()).distance(from) < 1.0e-12);
            assert!(line.point(over.max()).distance(to) < 1.0e-12);
        }
    }

    #[test]
    fn a_net_s_own_line_is_no_edge_where_the_faces_move_apart() {
        let made = lines(&copied(), 0.1, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(made.lines.is_empty() && made.sampled.is_empty(), "{made:?}");
    }

    #[test]
    fn a_net_s_own_lines_keep_to_their_balance_and_stop() {
        let b = copied();
        let mut whole = Budget::unlimited();
        lines(&b, 0.0, &mut whole, &Stop::new()).unwrap();
        let used = whole.used();
        assert!(used >= b.edges().count() as u64);
        lines(&b, 0.0, &mut Budget::new(used), &Stop::new()).unwrap();
        let short = lines(&b, 0.0, &mut Budget::new(used - 1), &Stop::new());
        assert!(matches!(short, Err(OffsetError::Exhausted)), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = lines(&b, 0.0, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
    }

    /// An edge that was cut is every piece of it, one still there is itself, and one that is gone is
    /// nothing.
    #[test]
    fn the_edges_of_a_join_are_followed_to_every_piece_of_them() {
        let b = copied();
        let ids: Vec<EdgeId> = b.edges().map(Edge::id).collect();
        let mut changes = EntityChanges::default();
        changes.split.push(scx_brep::Split {
            from: ids[0],
            pieces: vec![ids[0], ids[5]],
        });
        changes.removed.push(ids[2]);
        let asked = BTreeSet::from([ids[0], ids[1], ids[2]]);
        let mut whole = Budget::unlimited();
        let got = pieces(&asked, &changes, &mut whole, &Stop::new()).unwrap();
        assert_eq!(got, BTreeSet::from([ids[0], ids[1], ids[5]]));
        let used = whole.used();
        let under = |n: u64| pieces(&asked, &changes, &mut Budget::new(n), &Stop::new());
        assert_eq!(under(used).unwrap(), got);
        assert!(matches!(under(used - 1), Err(OffsetError::Exhausted)));
        let stop = Stop::new();
        stop.set();
        let stopped = pieces(&asked, &changes, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// The edges decided at samples owe their proof with no round beside them, each at least at the
    /// fit's aim and never under what it stood at; no other edge does.
    #[test]
    fn an_edge_decided_at_samples_owes_its_proof_with_no_round_beside_it() {
        let b = copied();
        let ids: Vec<EdgeId> = b.edges().map(Edge::id).collect();
        let doc = Document::default();
        let wide = Accuracy::new(Length::from_mm(3.0e-5)).unwrap();
        let mut draft = b.edit();
        draft.edge_mut(ids[1]).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: wide,
            basis: Basis::Measured,
        }));
        let (b, _) = draft.finish(&doc).unwrap();
        let joined = BTreeSet::from([ids[0], ids[1]]);
        let aim = 1.0e-5;
        let run = |budget: &mut Budget, stop: &Stop| {
            let none = BTreeSet::new();
            let mut plain = PlainCx::new();
            let cx = plain.cx_stopping(&doc, stop);
            recorded(&b, &[], (&none, &joined), aim, &cx, budget)
        };
        let mut whole = Budget::unlimited();
        let made = run(&mut whole, &Stop::new()).unwrap();
        for e in made.edges() {
            let owes = e.accuracy().filter(|r| {
                r.basis.lead()
                    == Basis::Sampled {
                        owed: Owed::MovedRound,
                    }
            });
            assert_eq!(owes.is_some(), joined.contains(&e.id()), "{:?}", e.id());
            if let Some(r) = owes {
                let least = if e.id() == ids[1] {
                    wide
                } else {
                    Accuracy::new(Length::from_mm(AIM * aim)).unwrap()
                };
                assert_eq!(r.acc, least, "{:?}", e.id());
            }
        }
        let used = whole.used();
        assert!(run(&mut Budget::new(used), &Stop::new()).is_ok());
        let short = run(&mut Budget::new(used - 1), &Stop::new());
        assert!(matches!(short, Err(OffsetError::Exhausted)));
        let stop = Stop::new();
        stop.set();
        let stopped = run(&mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }
}
