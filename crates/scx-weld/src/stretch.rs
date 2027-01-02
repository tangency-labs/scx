// Written for solidcorex. Apache-2.0.
// Ports the pin's `stretches_on` (`solidcore-blend/src/blend/weld_bead.rs`, #27265).
//! The stretches of an edge that lie on another part's face: where a web longer than the
//! plate it stands on meets the plate, and where it stands across an opening
//! ([`crate::joints_found_between`]).
//!
//! The edge is cut where it meets the face's boundary, its holes and the faces it runs on
//! onto past a split included ([`cuts_on`]): a line in a planar face's plane in closed form
//! ([`crate::room`]), any other edge by the meetings of the two curves
//! ([`Curve::meetings`]). Between two cuts the edge comes near no boundary, so a piece that
//! stays on the face's surface lies on the face as a whole or off it as a whole, however
//! short it is, and is read once ([`Cuts::sides`]): at its own middle against the face's
//! loops, and where it runs along a trim by the side of the trim the face lies on. Nothing
//! looks for an opening at stations or a step beside the edge.
//!
//! A piece that is no joint may still lie on the face over a part of it where the edge
//! leaves the surface itself; that is looked for only where the edge is not proved to lie in
//! the face's plane or off it, as the pin reads every edge: at 65 evenly spaced stations, an
//! end placed by 48 halvings and pulled back by the margin.
//!
//! The stretches are owed [`Owed::JointStretchSampled`] unless the edge is proved to lie in
//! the face's plane and its meetings with the boundary are proved to be all of them.

use scx_bodyq::face_contains;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UvSide};
use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{BeadDefect, BeadError, BeadUnsupported};
use crate::foot::{dropped, normal_at};
use crate::onward::of_bodyq;
use crate::room::{Crossings, Strip, crossings};

/// Stations a piece is read at on the sampled route (the pin's `STRETCH_STATIONS`, 64
/// steps).
const STRETCH_STATIONS: u32 = 64;

/// Halvings that place a sampled stretch's end between a station on the face and one off
/// it (the pin's `STRETCH_HALVINGS`): the end to `2^-48` of a station's step.
const STRETCH_HALVINGS: u32 = 48;

/// A stretch of an edge on another face: its parameter interval, and whether its start and
/// its end are where that face ends (not the edge's own ends).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stretch {
    pub interval: Extent1d,
    pub ends: [bool; 2],
}

/// The stretches [`stretches_on`] found, in order along the edge, the margin a stretch's
/// end may lie inside the face by, whether the edge is closed (its stretches then follow one
/// another round it), and the proof owed where they are not proved.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Stretches {
    pub runs: Vec<Stretch>,
    pub margin: f64,
    pub ring: bool,
    pub owed: Option<Owed>,
}

/// Two cuts nearer than this share of the zone are one: an opening exactly the zone wide is
/// one, whatever its ends' rounding (at a coordinate of 1e4, 2e-12 of the 1e-5).
pub(crate) const ONE_CUT: f64 = 1.0 - 1e-6;

/// How an edge lies to a face's surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lie {
    /// In the face's plane, within the zone all along: proved.
    In,
    /// No stretch of it lies in the face's plane: proved.
    Off,
    /// Not decided here.
    Open,
}

/// How far inside a face a stretch's end may lie: twice the resolution's zone (the pin's
/// twice the zone tolerance).
pub(crate) fn margin(body: &Brep) -> f64 {
    2.0 * body.resolution().zone().mm()
}

/// Whether `curve` over `[a, b]` is a piece shorter than `limit`, read at its ends and its
/// middle (a closed curve's two ends are one point, its middle is not).
pub(crate) fn shorter(curve: &Curve, a: f64, b: f64, limit: f64) -> bool {
    let p = curve.point(a);
    p.distance(curve.point(b)) < limit && p.distance(curve.point(0.5 * (a + b))) < limit
}

/// The stretches of `curve` over `interval` (an edge's) that are joints on the faces `rims`
/// of `body` (the face asked, then those it runs on onto), as the module docs say. `meets`
/// says whether a piece is a joint. Two joints with no piece between them that is none are
/// one stretch; one over the whole edge has the edge's interval. A stretch no longer than
/// four margins is none, unless it is the whole edge. On a closed edge whose curve is
/// periodic a stretch runs on across the seam, its interval past the curve's period; on one
/// whose curve is not, the two stretches beside the seam stay two.
///
/// # Errors
///
/// [`BeadError::Exhausted`] and [`BeadError::Stopped`]; those of [`cuts_on`] and `meets`; a
/// defect where a point of the edge cannot be classified on the face.
pub(crate) fn stretches_on(
    body: &Brep,
    rims: &[FaceId],
    curve: &Curve,
    interval: Extent1d,
    mut meets: impl FnMut(Extent1d, &Cuts, &mut Budget) -> Result<bool, BeadError>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stretches, BeadError> {
    let zone = body.resolution().zone().mm();
    let margin = margin(body);
    let (lo, hi) = (interval.min(), interval.max());
    let ring = curve.point(lo).distance(curve.point(hi)) <= zone;
    let none = Stretches {
        runs: Vec::new(),
        margin,
        ring,
        owed: None,
    };
    let faces = faces_of(body, rims, budget)?;
    let Some(&first) = faces.first() else {
        return Ok(none);
    };
    // an edge whose enclosure lies apart from every face's box has no point on them: none,
    // certified, without a station read
    let edge_box = box_over(curve, interval);
    let apart = |f: &Face<'_>| {
        f.bounding_box()
            .zip(edge_box)
            .is_some_and(|(f, c)| c.are_disjoint(&f, zone))
    };
    if faces.iter().all(apart) {
        return Ok(none);
    }
    let lie = lie_of(first, curve, interval, body);
    if lie == Lie::Off {
        return Ok(none);
    }
    let cuts = cuts_on(body, rims, curve, interval, budget, cx)?;
    let mut runs: Vec<Stretch> = Vec::new();
    for pair in cuts.at.windows(2) {
        let &[a, b] = pair else { continue };
        cx.stop.check().map_err(|_| BeadError::Stopped)?;
        budget.charge(1)?;
        let Some(piece) = Extent1d::new(a, b) else {
            continue;
        };
        if meets(piece, &cuts, budget)? {
            match runs.last_mut() {
                Some(last) if last.interval.max() == a => {
                    if let Some(longer) = Extent1d::new(last.interval.min(), b) {
                        last.interval = longer;
                    }
                }
                _ => runs.push(Stretch {
                    interval: piece,
                    ends: [false; 2],
                }),
            }
            continue;
        }
        if lie == Lie::In || shorter(curve, a, b, 4.0 * margin) {
            continue;
        }
        for &rim in rims {
            for part in sampled(body, rim, curve, piece, margin, budget, cx)? {
                // the run-out of a crossing at a small angle: past the cut the edge leaves the
                // face's rim by less than the zone for a while. The rim is an edge of the other
                // part, and says itself where it lies on this edge's face
                let mut run_out = false;
                for (end, cut, inner) in [(part.min(), a, a > lo), (part.max(), b, b < hi)] {
                    run_out = run_out
                        || (end == cut
                            && inner
                            && cuts.beside_rim(body, curve, [cut, part.mid()], budget, cx)?);
                }
                if run_out {
                    continue;
                }
                if part != piece && meets(part, &cuts, budget)? {
                    runs.push(Stretch {
                        interval: part,
                        ends: [false; 2],
                    });
                }
            }
        }
    }
    let whole = |s: &Stretch| s.interval == interval;
    if !runs.iter().any(whole) {
        join_at_seam(&mut runs, curve, interval, ring);
        runs.retain(|s| !shorter(curve, s.interval.min(), s.interval.max(), 4.0 * margin));
    }
    for s in &mut runs {
        // past the period's end a stretch ends at a cut, as the one that starts there does
        s.ends = [s.interval.min() > lo, s.interval.max() != hi];
    }
    let proved = runs.is_empty() || (lie == Lie::In && cuts.proved);
    Ok(Stretches {
        owed: (!proved).then_some(Owed::JointStretchSampled),
        runs,
        margin,
        ring,
    })
}

/// Makes one of the stretches that start and end a closed edge (`ring`) where its curve is
/// periodic and goes round once over `interval`: from the last one's start to the first
/// one's end a period on.
fn join_at_seam(runs: &mut Vec<Stretch>, curve: &Curve, interval: Extent1d, ring: bool) {
    let ParamDomain::Periodic { period, .. } = curve.domain() else {
        return;
    };
    let once = (interval.max() - interval.min() - period).abs() <= 1e-12 * (1.0 + period);
    let (Some(first), Some(last)) = (runs.first().copied(), runs.last().copied()) else {
        return;
    };
    let beside = first.interval.min() == interval.min() && last.interval.max() == interval.max();
    if !(ring && once && beside && runs.len() > 1) {
        return;
    }
    if let Some(over) = Extent1d::new(last.interval.min(), first.interval.max() + period) {
        runs.remove(0);
        if let Some(last) = runs.last_mut() {
            last.interval = over;
        }
    }
}

/// The faces `rims` of `body`.
fn faces_of<'b>(
    body: &'b Brep,
    rims: &[FaceId],
    budget: &mut Budget,
) -> Result<Vec<Face<'b>>, BeadError> {
    rims.iter()
        .map(|&f| {
            budget.charge(1)?;
            body.face(f).ok_or(BeadError::Defect(BeadDefect::Station))
        })
        .collect()
}

/// The box of `curve` over `interval`, from its enclosure; `None` where that is not finite.
fn box_over(curve: &Curve, interval: Extent1d) -> Option<Extent3d> {
    let e = curve.enclose_over(interval.min(), interval.max());
    Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
}

/// How `curve` over `interval` lies to `face`'s plane ([`Lie`]): a line's height over it is
/// affine along the line, a circle's and an ellipse's is `k + a cos t + b sin t`. Open for
/// any other curve and on any other surface.
fn lie_of(face: Face<'_>, curve: &Curve, interval: Extent1d, body: &Brep) -> Lie {
    let Surface::Plane(plane) = face.surface() else {
        return Lie::Open;
    };
    let res = body.resolution();
    let zone = res.zone().mm();
    let normal = plane.frame().z().as_vec();
    let height = |p: Point3| (p - plane.frame().origin()).dot(normal);
    let turn = |centre: Point3, x: Vec3, y: Vec3| {
        let (k, swing) = (
            height(centre).abs(),
            fmath::hypot(x.dot(normal), y.dot(normal)),
        );
        if k + swing <= zone {
            Lie::In
        } else if k - swing > zone {
            Lie::Off
        } else {
            Lie::Open
        }
    };
    match curve {
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            return turn(f.origin(), f.x().as_vec() * r, f.y().as_vec() * r);
        }
        Curve::Ellipse(e) => {
            let f = e.frame();
            return turn(
                f.origin(),
                f.x().as_vec() * e.semi_x().mm(),
                f.y().as_vec() * e.semi_y().mm(),
            );
        }
        _ => {}
    }
    let Some((start, _)) = curve.line_within(interval, res.approx().mm()) else {
        return Lie::Open;
    };
    let end = curve.point(interval.max());
    let len = (end - start).length();
    let [d0, d1] = [start, end].map(height);
    if d0.abs() <= zone && d1.abs() <= zone {
        return Lie::In;
    }
    // the line lies within the zone of the plane over `|d0 + (d1 - d0) s / len| <= zone`
    let rise = (d1 - d0) / len;
    let near = if rise == 0.0 {
        0.0
    } else {
        let [a, b] = [(-zone - d0) / rise, (zone - d0) / rise];
        (a.max(b).min(len) - a.min(b).max(0.0)).max(0.0)
    };
    // a line crossing the plane, or lying off it, has no stretch on the face longer than
    // four margins
    if near <= 4.0 * margin(body) {
        Lie::Off
    } else {
        Lie::Open
    }
}

/// A use of a trim that may run along a curve ([`Cuts::sides`]), and the curve's parameters
/// that hold all of the length it does so over.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Rim {
    face: FaceId,
    edge: EdgeId,
    sense: Sense,
    over: [f64; 2],
}

/// Where an edge meets the boundary of some faces ([`cuts_on`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Cuts {
    /// The parameters in order, the edge's own two ends first and last. Two neighbours are
    /// no nearer than the zone.
    pub at: Vec<f64>,
    /// Whether these are proved to be all of them.
    pub proved: bool,
    /// The faces.
    faces: Vec<FaceId>,
    /// The trims that may run along the edge, by where that starts.
    rims: Vec<Rim>,
    /// For each of `rims` the furthest that it and those before it go.
    far: Vec<f64>,
    /// The trims that meet the edge at a single parameter, each with that.
    points: Vec<Rim>,
}

/// A trim beside a piece of a curve: how far it lies to the left of the curve (negative: to
/// the right), and whether its face lies on its left, as the curve runs.
#[derive(Debug, Clone, Copy)]
struct Beside {
    off: f64,
    left: bool,
}

impl Cuts {
    fn new(at: Vec<f64>, proved: bool, faces: Vec<FaceId>, mut rims: Vec<Rim>) -> Self {
        rims.sort_by(|a, b| a.over[0].total_cmp(&b.over[0]));
        let mut most = f64::NEG_INFINITY;
        let far = rims
            .iter()
            .map(|r| {
                most = most.max(r.over[1]);
                most
            })
            .collect();
        Self {
            at,
            proved,
            faces,
            rims,
            far,
            points: Vec::new(),
        }
    }

    /// The cuts of an edge on the faces it is a trim of: none, and `edge` itself along all of
    /// it, for each of its uses in `faces` (its own face and those that runs on onto).
    /// A trim of the same face beside the edge nearer than the zone is not looked for.
    pub(crate) fn of_own(edge: Edge<'_>, interval: Extent1d, faces: &[FaceId]) -> Self {
        let over = [interval.min(), interval.max()];
        let rims = edge
            .fins()
            .filter(|fin| faces.contains(&fin.face))
            .map(|fin| Rim {
                face: fin.face,
                edge: edge.id(),
                sense: fin.sense,
                over,
            })
            .collect();
        Self::new(over.to_vec(), true, faces.to_vec(), rims)
    }

    /// Whether the faces lie on the left and on the right of `curve` over `[a, b]`, a piece
    /// between two cuts or a part of one: immediately beside it, left as the first face's
    /// natural normal sees the curve run (`n × e`).
    ///
    /// Where trims run along the piece, each nearer than the zone to its two ends and its
    /// middle, it lies on them: the outermost of them on a hand tells which side of it its face
    /// is on, whatever lies further out, so a wall, a gap or a strip beside the piece counts
    /// from exactly the zone on. Otherwise no boundary comes between the piece and what is
    /// beside it, and both hands are what its middle is: on a face where that is inside its
    /// loops. An opening's side told by a face that cannot place a point against its loops
    /// counts as the face.
    ///
    /// # Errors
    ///
    /// [`BeadError::Exhausted`], one unit for each trim looked at and the reads' own, and
    /// [`BeadError::Stopped`]; a defect for a face whose region cannot be read.
    pub(crate) fn sides(
        &self,
        body: &Brep,
        curve: &Curve,
        [a, b]: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<[bool; 2], BeadError> {
        let m = curve.point(0.5 * (a + b));
        let len = curve.point(a).distance(m) + m.distance(curve.point(b));
        let zone = body.resolution().zone().mm();
        // an end is a cut, placed to the zone: read that much inside it, or a quarter of a
        // short piece
        let inset = (b - a) * (zone / len).min(0.25);
        let at = [a + inset, b - inset, 0.5 * (a + b)];
        let beside = self.trims_at(body, curve, &at, budget, cx)?;
        if beside.is_empty() {
            let on = self.holds(body, m, budget, cx)?;
            return Ok([on; 2]);
        }
        // trims within a thousandth of the zone of each other are one (two uses of one edge)
        let one = 1e-3 * zone;
        let outermost = |hand: f64| {
            let most = beside
                .iter()
                .map(|r| hand * r.off)
                .fold(f64::NEG_INFINITY, f64::max);
            beside
                .iter()
                .any(|r| hand * r.off >= most - one && r.left == (hand > 0.0))
        };
        Ok([outermost(1.0), outermost(-1.0)])
    }

    /// Whether a trim of the first face that meets `curve` at the cut `cut` is still nearer
    /// than the zone to it at `t`.
    ///
    /// # Errors
    ///
    /// As [`Self::sides`].
    fn beside_rim(
        &self,
        body: &Brep,
        curve: &Curve,
        [cut, t]: [f64; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let zone = body.resolution().zone().mm();
        for rim in self.rims.iter().chain(&self.points) {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            let nearest = cut.max(rim.over[0]).min(rim.over[1]);
            if Some(&rim.face) == self.faces.first()
                && shorter(curve, nearest, cut, zone)
                && self.along(rim, body, curve, &[t], budget, cx)?.is_some()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The trims nearer than the zone to `curve` at each of `at`, read at the last of them.
    fn trims_at(
        &self,
        body: &Brep,
        curve: &Curve,
        at: &[f64],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Beside>, BeadError> {
        let Some(&middle) = at.last() else {
            return Ok(Vec::new());
        };
        let mut beside: Vec<Beside> = Vec::new();
        let upto = self.rims.partition_point(|r| r.over[0] <= middle);
        for (rim, far) in self.rims.iter().zip(&self.far).take(upto).rev() {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            if *far < middle {
                break;
            }
            if rim.over[1] >= middle {
                beside.extend(self.along(rim, body, curve, at, budget, cx)?);
            }
        }
        Ok(beside)
    }

    /// `rim` beside `curve` at the last of `at`, where it lies nearer than the zone to the curve
    /// at every one of them, as the faces' surface has it.
    fn along(
        &self,
        rim: &Rim,
        body: &Brep,
        curve: &Curve,
        at: &[f64],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Beside>, BeadError> {
        let missing = || BeadError::Defect(BeadDefect::Station);
        let (Some(edge), Some(face), Some(first)) = (
            body.edge(rim.edge),
            body.face(rim.face),
            self.faces.first().and_then(|&f| body.face(f)),
        ) else {
            return Err(missing());
        };
        let EdgeShape::Curve {
            curve: trim,
            interval: over,
        } = edge.shape()
        else {
            return Ok(None);
        };
        let zone = body.resolution().zone().mm();
        let mut read = None;
        for &t in at {
            budget.charge(1)?;
            let (at, tangent) = direction(curve, t).ok_or_else(missing)?;
            let foot = match trim.invert_within(at, Some(over), budget, cx.stop) {
                Ok(Inversion::Inside(foot)) => foot,
                Ok(Inversion::Outside(_)) => return Ok(None),
                Err(e) => return Err(of_curve(&e)),
            };
            let Some(n) = normal_near(first.surface(), at, budget, cx)? else {
                return Ok(None);
            };
            let d = foot.point - at;
            if (d - n * d.dot(n)).length() >= ONE_CUT * zone {
                return Ok(None);
            }
            read = Some((foot, n.cross(tangent), d));
        }
        let Some((foot, left, d)) = read else {
            return Ok(None);
        };
        // a use has its face on its left, as that face's own natural normal sees it
        let Some((_, way)) = direction(trim, foot.at) else {
            return Ok(None);
        };
        let Some(own) = normal_near(face.surface(), foot.point, budget, cx)? else {
            return Ok(None);
        };
        let into = own.cross(way) * rim.sense.sign();
        Ok(Some(Beside {
            off: d.dot(left),
            left: into.dot(left) > 0.0,
        }))
    }

    /// Whether `p`, a point of the faces' surface, is inside the loops of one of the faces. A
    /// point outside them is off the face however near an edge it is.
    fn holds(
        &self,
        body: &Brep,
        p: Point3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let shifts = |d: &ParamDomain| match d {
            ParamDomain::Periodic { period, .. } => vec![0.0, -*period, *period],
            _ => vec![0.0],
        };
        for &id in &self.faces {
            let face = body
                .face(id)
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
            let Some(uv) = dropped(face.surface(), p, None, budget, cx)? else {
                continue;
            };
            let domain = face.surface().domain();
            for du in shifts(&domain.u) {
                for dv in shifts(&domain.v) {
                    let at = Point2::new(uv.x + du, uv.y + dv);
                    let mut pay = |units: u64| -> Result<(), BeadError> {
                        cx.stop.check().map_err(|_| BeadError::Stopped)?;
                        budget.charge(units)?;
                        Ok(())
                    };
                    pay(1)?;
                    if face.contains_uv_by(at, &mut pay)? != Some(UvSide::Outside) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }
}

/// The point and the unit tangent of `curve` at `t`.
fn direction(curve: &Curve, t: f64) -> Option<(Point3, Vec3)> {
    let j = curve.jet::<1>(t, Approach::Above);
    let [d] = j.d;
    Some((j.point, d.normalized()?.as_vec()))
}

/// The unit natural normal of `surface` at the foot of `p`.
fn normal_near(
    surface: &Surface,
    p: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, BeadError> {
    Ok(dropped(surface, p, None, budget, cx)?.and_then(|uv| normal_at(surface, uv)))
}

/// A curve's refusal: the budget's and the stop as themselves.
fn of_curve(e: &CurveError) -> BeadError {
    match e {
        CurveError::Exhausted(x) => BeadError::Exhausted(*x),
        CurveError::Stopped => BeadError::Stopped,
        _ => BeadError::Defect(BeadDefect::Station),
    }
}

/// Where `curve` over `interval` meets the boundary of the faces `rims` of `body`, every
/// loop of theirs: each crossing and touch, and both ends of a run along a trim. A line in a
/// planar face's plane is read in closed form ([`crossings`]), anything else by
/// [`Curve::meetings`] with each trim, within twice the zone and the trim's own accuracy (the
/// edge may lie a zone off the face, the trim its accuracy). A trim that is `curve` itself
/// over all of `interval` cuts it nowhere.
///
/// # Errors
///
/// [`BeadError::Exhausted`], one unit for each trim and the meetings' own, and
/// [`BeadError::Stopped`], polled before each; [`BeadUnsupported::TrimKind`] for a trim whose meetings cannot be
/// read.
pub(crate) fn cuts_on(
    body: &Brep,
    rims: &[FaceId],
    curve: &Curve,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cuts, BeadError> {
    let zone = body.resolution().zone().mm();
    let one = ONE_CUT * zone;
    let (lo, hi) = (interval.min(), interval.max());
    let mut at = Vec::new();
    let mut near: Vec<Rim> = Vec::new();
    let mut points: Vec<Rim> = Vec::new();
    let mut proved = true;
    let edge_box = box_over(curve, interval);
    for face in faces_of(body, rims, budget)? {
        cx.stop.check().map_err(|_| BeadError::Stopped)?;
        // what every look at the face's loops ([`Cuts::holds`]) starts with, paid once
        face.read_region_within(budget, cx.stop)
            .map_err(|e| of_curve(&e))?;
        if let Some(found) = line_cuts(face, curve, interval, body, budget, cx)? {
            at.extend(found.at);
            near.extend(found.near.into_iter().map(|(edge, sense, over)| Rim {
                face: face.id(),
                edge,
                sense,
                over,
            }));
            continue;
        }
        for u in face.uses() {
            cx.stop.check().map_err(|_| BeadError::Stopped)?;
            budget.charge(1)?;
            let edge = u.edge();
            let EdgeShape::Curve {
                curve: trim,
                interval: over,
            } = edge.shape()
            else {
                continue;
            };
            let along = |over: [f64; 2]| Rim {
                face: face.id(),
                edge: edge.id(),
                sense: u.sense(),
                over,
            };
            if trim == curve && over.min() <= lo && over.max() >= hi {
                near.push(along([lo, hi]));
                continue;
            }
            let own = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
            let reach = 2.0 * zone + own;
            let apart = box_over(trim, *over)
                .zip(edge_box)
                .is_some_and(|(t, c)| c.are_disjoint(&t, reach));
            if apart {
                continue;
            }
            let met = curve
                .meetings(interval, trim, *over, reach, budget, cx.stop)
                .map_err(|e| match e {
                    CurveError::Exhausted(x) => BeadError::Exhausted(x),
                    CurveError::Stopped => BeadError::Stopped,
                    _ => BeadError::Unsupported(BeadUnsupported::TrimKind {
                        face: face.id(),
                        edge: edge.id(),
                    }),
                })?;
            proved &= met.proved;
            for m in met.meets {
                match m {
                    Meeting::Point { t: [t, _], .. } => {
                        at.push(t);
                        points.push(along([t, t]));
                    }
                    Meeting::Overlap { over: [o, _], .. } => {
                        at.extend([o.min(), o.max()]);
                        near.push(along([o.min(), o.max()]));
                    }
                }
            }
        }
    }
    budget.charge(at.len() as u64)?;
    at.retain(|&t| t > lo && t < hi && !shorter(curve, lo, t, one) && !shorter(curve, t, hi, one));
    at.sort_by(f64::total_cmp);
    at.dedup_by(|b, a| shorter(curve, *a, *b, one));
    at.insert(0, lo);
    at.push(hi);
    Ok(Cuts {
        points,
        ..Cuts::new(at, proved, rims.to_vec(), near)
    })
}

/// [`cuts_on`] in closed form for a line in the plane of a planar `face`, or `None` for
/// another edge or face, or a trim with no closed form and no hull. All in the line's
/// parameter.
fn line_cuts(
    face: Face<'_>,
    curve: &Curve,
    interval: Extent1d,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Crossings>, BeadError> {
    let res = body.resolution();
    let (zone, approx) = (res.zone().mm(), res.approx().mm());
    let Surface::Plane(plane) = face.surface() else {
        return Ok(None);
    };
    let Some((start, _)) = curve.line_within(interval, approx) else {
        return Ok(None);
    };
    if lie_of(face, curve, interval, body) != Lie::In {
        return Ok(None);
    }
    let Some((len, along)) = (curve.point(interval.max()) - start).length_and_unit() else {
        return Ok(None);
    };
    let along = along.as_vec();
    let strip = Strip {
        start,
        along,
        into: plane.frame().z().as_vec().cross(along),
        len,
        zone,
        slack: 0.0,
        approx,
    };
    // the line's parameter at `s` along it: a line's (and a line-proved NURBS's) parameter
    // is affine in the distance from its start
    let param = |s: f64| interval.min() + (interval.max() - interval.min()) * (s / len);
    Ok(
        crossings(face, &strip, budget, cx.stop)?.map(|found| Crossings {
            at: found.at.into_iter().map(param).collect(),
            near: found
                .near
                .into_iter()
                .map(|(edge, sense, over)| (edge, sense, over.map(param)))
                .collect(),
        }),
    )
}

/// The pin's sampled route (the module docs), over one piece: the runs of [`STRETCH_STATIONS`]` + 1`
/// stations on the face, each end placed by [`STRETCH_HALVINGS`] halvings, then pulled
/// back towards its run by `margin`.
// perf: 65 classifications and up to 96 more per stretch, as the pin reads them.
fn sampled(
    body: &Brep,
    face: FaceId,
    curve: &Curve,
    interval: Extent1d,
    margin: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Extent1d>, BeadError> {
    let on = |t: f64, budget: &mut Budget| -> Result<bool, BeadError> {
        face_contains(body, face, curve.point(t), budget, cx.stop).map_err(of_bodyq)
    };
    let mut stations = Vec::new();
    for i in 0..=STRETCH_STATIONS {
        cx.stop.check()?;
        let t = interval.min()
            + (interval.max() - interval.min()) * (f64::from(i) / f64::from(STRETCH_STATIONS));
        stations.push((t, on(t, budget)?));
    }
    // the end between `off` (a parameter off the face) and `inside` (one on it), on the face
    let end = |mut off: f64, mut inside: f64, budget: &mut Budget| -> Result<f64, BeadError> {
        for _ in 0..STRETCH_HALVINGS {
            let mid = 0.5 * (off + inside);
            if on(mid, budget)? {
                inside = mid;
            } else {
                off = mid;
            }
        }
        Ok(inside)
    };
    let inward = |at: f64, toward: f64| -> f64 {
        let gap = curve.point(at).distance(curve.point(toward));
        if gap > 2.0 * margin {
            at + (toward - at) * (margin / gap)
        } else {
            at
        }
    };
    let mut runs = Vec::new();
    // the runs of stations on the face: (the station before, the first, the last)
    let mut run: Option<(Option<f64>, f64, f64)> = None;
    let mut before = None;
    for &(t, inside) in stations.iter().chain([&(f64::NAN, false)]) {
        match (inside, run) {
            (true, None) => run = Some((before, t, t)),
            (true, Some((b, first, _))) => run = Some((b, first, t)),
            (false, Some((b, first, last))) => {
                run = None;
                let lo = match b {
                    Some(off) => inward(end(off, first, budget)?, last),
                    None => interval.min(),
                };
                let hi = if t.is_nan() {
                    interval.max()
                } else {
                    inward(end(t, last, budget)?, first)
                };
                let long = curve.point(lo).distance(curve.point(hi)) > 4.0 * margin;
                if let (true, Some(interval)) = (hi > lo && long, Extent1d::new(lo, hi)) {
                    runs.push(interval);
                }
            }
            (false, None) => {}
        }
        before = Some(t);
    }
    Ok(runs)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Circle, Line};
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};

    use super::*;

    /// A plate 100 square and 10 thick from the origin, and its bottom face (z = 0).
    fn plate(doc: Document) -> (Brep, FaceId) {
        let p = Point2::new;
        let r = [p(0.0, 0.0), p(100.0, 0.0), p(100.0, 100.0), p(0.0, 100.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, Length::from_mm(10.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let face = made.faces.start;
        (made.body, face)
    }

    /// The closed-form route: a line in the plate's plane from y = -20 to y = 120 lies on the
    /// bottom face over y in `[0, 100]`, its parameter `[20/140, 120/140]` exact to rounding,
    /// both ends where the face ends; owed nothing.
    #[test]
    fn a_line_in_a_planar_face_is_clipped_in_closed_form() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let line =
            Line::through(Point3::new(50.0, -20.0, 0.0), Point3::new(50.0, 120.0, 0.0)).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Line(line),
            Extent1d::new(0.0, 1.0).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Line(line), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, None);
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        assert!((s.interval.min() - 20.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert!((s.interval.max() - 120.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert_eq!(s.ends, [true, true]);
    }

    /// Whether the middle of a piece lies on the face.
    fn on_face(
        body: &Brep,
        face: FaceId,
        curve: &Curve,
        piece: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let middle = curve.point(0.5 * (piece.min() + piece.max()));
        face_contains(body, face, middle, budget, cx.stop).map_err(of_bodyq)
    }

    /// A half circle of radius 30 about (50, -10, 0) in the plate's plane lies on the bottom
    /// face where `sin t >= 1/3`: cut at `asin(1/3)` and `π - asin(1/3)`, where it crosses the
    /// plate's side, proved (the pin reads it at stations).
    #[test]
    fn an_arc_in_a_planar_face_is_cut_where_it_crosses_the_rim() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let frame = Frame::new(Point3::new(50.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(30.0), Sense::Forward).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Circle(circle),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Circle(circle), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, None);
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        let t0 = fmath::asin(1.0 / 3.0);
        let t1 = core::f64::consts::PI - t0;
        assert!((s.interval.min() - t0).abs() <= 1e-9, "{s:?}");
        assert!((s.interval.max() - t1).abs() <= 1e-9, "{s:?}");
        assert_eq!(s.ends, [true, true]);
    }

    /// A half circle of radius 30 leaning off the plate's plane by 1e-6 (its height is
    /// `3e-5 sin t`) leaves the face between its ends without meeting a rim: what lies on the
    /// face is found at stations, and owes the proof.
    #[test]
    fn an_arc_that_leaves_the_plane_is_read_at_stations() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let up = Vec3::new(0.0, -1e-6, 1.0);
        let frame = Frame::new(Point3::new(50.0, 40.0, 0.0), up, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(30.0), Sense::Forward).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            &[face],
            &Curve::Circle(circle),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            |piece, _, budget| on_face(&body, face, &Curve::Circle(circle), piece, budget, &cx),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        // within the zone of the plane where `3e-5 sin t <= 1e-5`, at both ends
        assert_eq!(got.owed, Some(Owed::JointStretchSampled));
        let t0 = fmath::asin(1.0 / 3.0);
        let [a, b] = &got.runs[..] else {
            panic!("{got:?}")
        };
        assert!((a.interval.max() - t0).abs() <= 1e-3, "{a:?}");
        assert!(
            (b.interval.min() - core::f64::consts::PI + t0).abs() <= 1e-3,
            "{b:?}"
        );
        assert_eq!((a.ends, b.ends), ([false, true], [true, false]));
    }
}
