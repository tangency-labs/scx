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
//! **In pieces.** Where a round just reaches across a wall to its far side one of its rails borders two
//! faces, which end at one point of it, and where it runs over several walls it is several faces, each
//! going smoothly on into the next. There a fit's error is enough for the round to cross what lies past
//! that point or that edge (issue 907). On walls with closed forms the moved round is the ball of the
//! moved radius on the moved walls, at the same `uv`: the face moves on that round's net, proved within
//! the aim ([`rolled_again`]), and then goes on the round itself ([`restated`]).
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
//! **The mitres.** The edge between a moved round and the round beside it, at a corner that
//! moves as one point, is not met on the net but solved on the moved round itself
//! ([`MovedRound::exact`], `crate::stations::mitre`, row PF9011).
//!
//! **The record.** Every edge of the moved round is recorded as sampled ([`recorded`]). A rail
//! stands at what the fit achieved there, measured: its largest distance from both its faces,
//! read at points of every piece of the rail (`rail_gap`), and never less than the fit's aim
//! (row PF2850); a gap past the aim is recorded as it is. The proof owed is that gap enclosed
//! (as `scx_surface::pcurve_edge_gap` encloses it), after the net's distance from the moved
//! round. Any other edge of the round stands within the zone.
//!
//! **Cost.** The fit's samples and four points of each of its spans, each one evaluation of the
//! round; then five points of each piece of each rail on each of its two faces. Nothing is read
//! of a body without such a round.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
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
    ApproximateError, Definition, OffsetError as SurfaceOffsetError, Procedural, ProceduralError,
    Surface, SurfaceAim, SurfaceFnF64, approximate_sampled,
};

use crate::error::{
    NetWhy, OffsetDefect, OffsetError, OffsetSurfaceError, OffsetUnsupported, Part,
};
use crate::margin::{extension_margin, outward_sign};
use crate::surface::{clamped, implicit};

/// The fit's aim in approximation tolerances: a tenth of the zone.
const AIM: f64 = 0.2;

/// Where each span of the net is judged, each way: Gauss's two places, between the evenly
/// spaced ones the fit measures itself at.
const PLACES: [f64; 2] = [0.211_324_865_405_187_1, 0.788_675_134_594_812_9];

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
    /// The round `net` is the net of, where the face goes back on it ([`restated`]).
    pub round: Option<Arc<Procedural>>,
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
            clamped(scx_surface::grown_by(round, b, margin), &round.domain())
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
            round: None,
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
            if face_box.contains_point(at, 0.0) {
                unfolded(round, at, d)?;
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
        round: None,
    }))
}

/// Refuses a move by `d` that folds the round at `at`: one of one over its curvature toward the move,
/// or more.
fn unfolded(round: &Surface, at: Point2, d: f64) -> Result<(), OffsetSurfaceError> {
    match bend_toward(round, at, d) {
        Some(k) if k * d.abs() >= 1.0 => Err(OffsetSurfaceError::Collapses {
            part: Part::Fold { at },
            radius: 1.0 / k - d.abs(),
            at: d.signum() / k,
        }),
        _ => Ok(()),
    }
}

/// The rounds among the faces of `asks` that a fit may not do for (module docs, "In pieces"): one with
/// two faces or more along one side, and one that goes on into another stored round of `asks`.
pub(crate) fn in_pieces(body: &Brep, asks: &[(FaceId, Length)]) -> BTreeSet<FaceId> {
    let rounds: BTreeSet<FaceId> = (asks.iter().map(|&(f, _)| f))
        .filter(|&f| {
            body.face(f).is_some_and(|face| match face.surface() {
                Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
                _ => false,
            })
        })
        .collect();
    let goes_on = |face: Face<'_>| {
        (face.uses().flat_map(|u| u.edge().fins()))
            .any(|n| n.face != face.id() && rounds.contains(&n.face))
    };
    (rounds.iter().copied())
        .filter(|&f| (body.face(f)).is_some_and(|face| wall_in_pieces(face) || goes_on(face)))
        .collect()
}

/// The round `face`, one of [`in_pieces`], moved by `along` its natural normal as the ball of the moved
/// radius on its moved walls. `None` where a wall has no closed form or its net is not proved within
/// `aim`: the round then takes the fit of any other ([`moved_round`]).
///
/// # Errors
///
/// As [`moved_round`].
pub(crate) fn rolled_again(
    face: Face<'_>,
    along: Length,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<MovedRound>, OffsetSurfaceError> {
    let (round, d) = (face.surface(), along.mm());
    let made = crate::surface::round_on_moved_walls(round, d, (AIM * aim, aim), budget, stop)?;
    let Some(made) = made else {
        return Ok(None);
    };
    let net = made.net();
    let face_box = face.uv_box().ok_or(OffsetSurfaceError::NoBox)?;
    for ends in net.knot_vector(ParamAxis::U).knots().windows(2) {
        stop.check().map_err(|_| OffsetSurfaceError::Stopped)?;
        let &[lo, hi] = ends else { continue };
        for (a, b) in PLACES.iter().flat_map(|&a| PLACES.map(|b| (a, b))) {
            let at = Point2::new(lo + a * (hi - lo), lerp(face_box.y_interval(), b));
            if hi > lo && face_box.contains_point(at, 0.0) {
                unfolded(round, at, d)?;
            }
        }
    }
    Ok(Some(MovedRound {
        rails: rails(face, net),
        net: Surface::Nurbs(Arc::clone(made.shared_net())),
        proved: true,
        exact: Surface::Procedural(Arc::clone(&made)),
        over: net.domain(),
        round: Some(made),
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
/// ([`run_on`]) is within it of the net's end, and has no points of its own. A net all on the far side crosses nothing, but its own
/// edges are not there: it is no clear round either. A point within that accuracy of the surface,
/// as where the round's ball touches it past the edge, must stand strictly past the end of `g`
/// itself ([`End`]).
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
    let outward = |face: Face<'_>| {
        let u = face.uses().find(|u| u.edge().id() == edge)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let at = curve.point(interval.mid());
        let n = face.surface().normal(at, [Approach::Above; 2])?;
        Some(n.as_vec() * outward_sign(face))
    };
    let (Some(nf), Some(ng)) = (outward(f), outward(g)) else {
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
    // the other edges' points, each with its edge's accuracy, whether it is an end of `edge`, and
    // how high it stands
    let mut read: Vec<(Point3, f64, bool, f64)> = Vec::new();
    for u in f.uses().filter(|u| u.edge().id() != edge) {
        let other = u.edge();
        let EdgeShape::Curve { curve, interval } = other.shape() else {
            continue;
        };
        let shared = other.ends().map(|v| e.ends().contains(&v));
        let zone = body.resolution().zone().mm();
        let off = other.accuracy().map_or(zone, |r| r.acc.length().mm());
        for (at, shared) in [
            (0.0, shared[0]),
            (0.25, false),
            (0.5, false),
            (0.75, false),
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
            h.abs() <= by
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
    us.iter().all(|&u| {
        vs.iter().all(|&v| {
            let p = f.surface().point(Point2::new(u, v));
            height(g.surface(), p).is_some_and(|h| clear(p, 0.0, h))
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
        let home = net.param_domain(axis).wrapped(a, b);
        let mut out = Vec::new();
        for (a, b) in home.unwrap_or_else(|| vec![(a, b)]) {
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

/// The rails of `face` on its new net: each edge along the round ([`along`]) is the net's row there.
fn rails(face: Face<'_>, net: &NurbsSurface<3>) -> BTreeMap<EdgeId, Curve> {
    along(face)
        .filter_map(|(edge, v)| {
            let row = net.iso(ParamAxis::V, v).ok()?;
            Some((edge.id(), Curve::Nurbs(Arc::new(row))))
        })
        .collect()
}

/// The edges `face` meets another face along whose image runs along the round (one `v` throughout),
/// each with that `v`.
fn along(face: Face<'_>) -> impl Iterator<Item = (Edge<'_>, f64)> {
    face.uses().filter_map(move |u| {
        let edge = u.edge();
        let (EdgeShape::Curve { .. }, UseGeom::Pcurve { curve, interval }) =
            (edge.shape(), u.geom())
        else {
            return None;
        };
        let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let slack = 1.0e-9 * (b.x - a.x).abs();
        let runs = (a.y - m.y).abs() <= slack && (b.y - m.y).abs() <= slack;
        (runs && edge.fins().any(|f| f.face != face.id())).then_some((edge, m.y))
    })
}

/// Whether two faces or more lie along one side of the round `face`.
fn wall_in_pieces(face: Face<'_>) -> bool {
    let Some(middle) = face.uv_box().map(|b| b.y_interval().mid()) else {
        return false;
    };
    let mut sides = [BTreeSet::new(), BTreeSet::new()];
    for (edge, v) in along(face) {
        let [low, high] = &mut sides;
        let side = if v < middle { low } else { high };
        side.extend(edge.fins().map(|f| f.face).filter(|&f| f != face.id()));
    }
    sides.iter().any(|s| s.len() > 1)
}

/// `body` with each of `rounds` on the round its net is the net of, at the same `uv`: the replacement
/// moves faces onto nets. A face whose net it has changed since stays on that.
///
/// # Errors
///
/// The finish's defects.
pub(crate) fn restated(
    body: &Brep,
    rounds: &[(FaceId, Arc<Procedural>)],
    cx: &Cx<'_>,
) -> Result<Brep, OffsetError> {
    let mut draft = body.edit();
    for (id, round) in rounds {
        if let Some(face) = body.face(*id)
            && matches!(face.surface(), Surface::Nurbs(n) if Arc::ptr_eq(n, round.shared_net()))
            && let Some(record) = draft.face_mut(*id)
        {
            record.surface = Surface::Procedural(Arc::clone(round));
        }
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// `body` with the edges of `rounds` recorded as sampled (module docs, "The record"). A rail
/// (`rails`: a row of the net given as the moved edge) is recorded at the larger of its
/// measured gap ([`rail_gap`]) and the fit's aim, `AIM * aim`: the fit's achieved distance,
/// never the aim alone, and the measured gap where it is past the aim. Any other edge of a
/// round stands within the zone, as an edge with no record does. Either keeps a larger
/// accuracy it has.
///
/// # Errors
///
/// [`NetWhy::Apart`] (inside [`OffsetError::Unsupported`]) for a rail whose gap is not
/// finite, and the finish's defects.
pub(crate) fn recorded(
    body: &Brep,
    rounds: &[FaceId],
    rails: &BTreeSet<EdgeId>,
    aim: f64,
    cx: &Cx<'_>,
) -> Result<Brep, OffsetError> {
    let Some(within) = Accuracy::new(body.resolution().zone()) else {
        return Ok(body.clone());
    };
    let mut draft = body.edit();
    for face in rounds.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            let edge = u.edge();
            let floor = if rails.contains(&edge.id()) {
                let gap = rail_gap(edge);
                if !gap.is_finite() {
                    return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                        face: face.id(),
                        why: NetWhy::Apart,
                    }));
                }
                Accuracy::new(Length::from_mm(gap.max(AIM * aim))).unwrap_or(within)
            } else {
                within
            };
            if let Some(g) = draft.edge_mut(edge.id()) {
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
    }
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))
}

/// The largest distance, read at points, between `edge`'s curve and each of its faces through
/// its pcurve there, `|S(p(t)) - C(t)|` (a pcurve shares its edge's parameter): at the ends,
/// the middle and [`PLACES`] of every piece between the curve's and the pcurves' knots inside
/// the edge's interval. Infinite where a point is not finite or a use is not a pcurve.
fn rail_gap(edge: Edge<'_>) -> f64 {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let inside = |k: &[f64]| {
        k.iter()
            .copied()
            .filter(|&t| t > lo && t < hi)
            .collect::<Vec<_>>()
    };
    let mut breaks = vec![lo, hi];
    if let Curve::Nurbs(n) = curve {
        breaks.extend(inside(n.knots()));
    }
    let mut pcurves = Vec::new();
    for u in edge.uses() {
        let UseGeom::Pcurve { curve: p, .. } = u.geom() else {
            return f64::INFINITY;
        };
        if let Curve2::Nurbs(n) = p {
            breaks.extend(inside(n.knots()));
        }
        pcurves.push((u.face().surface(), p));
    }
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut most = 0.0_f64;
    for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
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
                    return f64::INFINITY;
                }
                most = most.max(off);
            }
        }
    }
    most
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
}
