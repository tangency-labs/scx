// Written for solidcorex. Apache-2.0.
//! The concave round between a wall and a pointed pin (#1103). On a post the axes intersect at
//! right angles. At angle t about the pin the ball centre has axial and radial
//! coordinates x and q. It touches the post when x² + q² sin²(t) = (R+r)².
//! The pin's offset changes from cone to rim at (h-r sin b, a+r cos b), with b
//! the cone's half angle. Substitution gives all changes of contact directly.
//! Trace each run on its own support, sharing the section at each change. The
//! untouched parts of the cone are the lunes between its rail and the rim.
//! On a plane the roll can go further, onto the shaft. Its rail then cuts the
//! shaft too. Both imprints use the original surfaces, including their seams.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_boolean::{BooleanError, Cut, Imprinted, imprint_curves};
use scx_brep::op::{Cx, Done, Event, Report, carried, settle};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{StitchError, Want};
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{PcurveAim, PcurveFit, PcurveFitError, Surface, fit_pcurve};

use crate::groove_net::{Contact, RimNet, Rolling, Track, Wall};
use crate::insert::use_bound;
use crate::past_opening::faces_of;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_sheet};
use crate::{
    BlendAsk, BlendOptions, Blended, EdgeRoll, InsertError, MadeBlend, MadeFace, Overflow, RollWhy,
};

/// How much of the goal for a net the round's own may stand off.
const NET_SHARE: f64 = 0.1;

enum Path {
    Post { track: Track, change: f64 },
    Plane(Wall),
}

struct Pin {
    origin: Point3,
    path: Path,
    shaft: FaceId,
    edge: EdgeId,
    ring: Vec<EdgeId>,
    cone: FaceId,
    post: FaceId,
    rim: EdgeId,
    circle: Circle,
}

/// The edge, the cone, the post and the size of an ask that may be such a pin's, read off
/// the first pick alone.
fn walls(body: &Brep, ask: &BlendAsk) -> Option<(EdgeId, [FaceId; 2], f64)> {
    let crate::Size::Radius(radius) = ask.size else {
        return None;
    };
    let r = radius.mm();
    if ask.section != Section::Circle || !(r > 0.0 && r.is_finite()) {
        return None;
    }
    let edge = *ask.edges.first()?;
    let pair = faces_of(body, edge);
    let &[f, g] = pair.as_slice() else {
        return None;
    };
    let (cone, post) = if matches!(body.face(f)?.surface(), Surface::Cone(_)) {
        (f, g)
    } else {
        (g, f)
    };
    (matches!(body.face(cone)?.surface(), Surface::Cone(_))
        && matches!(
            body.face(post)?.surface(),
            Surface::Cylinder(_) | Surface::Plane(_)
        ))
    .then_some((edge, [cone, post], r))
}

/// Only a whole junction of two outward walls and a whole rim. A pick can name the pieces
/// into which the two faces' seams cut the junction. What else the body holds is not asked
/// here: a rail that leaves the post's face or meets another loop on it closes no sheet, and
/// [`crate::room`] asks the round against every other face.
///
/// # Errors
///
/// A spent budget or a stop: every edge of the cone is charged before it is read.
fn pin(
    body: &Brep,
    ask: &BlendAsk,
    (edge, [cone, post], r): (EdgeId, [FaceId; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Pin>, InsertError> {
    let Some(edges) = rims(body, ask, [cone, post], budget, stop)? else {
        return Ok(None);
    };
    Ok(measured(body, (edge, [cone, post], r), edges))
}

/// The junction's pieces and the cone's rim, with the face beyond it.
type Rims = (Vec<EdgeId>, EdgeId, FaceId);

/// [`Rims`], where the picks are of the junction and lead all round it.
fn rims(
    body: &Brep,
    ask: &BlendAsk,
    [cone, post]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rims>, InsertError> {
    let Some(face) = body.face(cone) else {
        return Ok(None);
    };
    let mut ring = BTreeSet::new();
    let mut rim = None;
    for e in face.uses().map(scx_brep::Use::edge) {
        stop.check()?;
        budget.charge(1)?;
        let beyond = e.fins().map(|fin| fin.face).find(|f| *f != cone);
        match beyond {
            None => {}
            Some(f) if f == post => {
                ring.insert(e.id());
            }
            Some(f) if rim.is_none() => rim = Some((e.id(), f)),
            Some(_) => return Ok(None),
        }
    }
    let Some((rim, shaft)) = rim else {
        return Ok(None);
    };
    let mut picked = BTreeSet::new();
    for (i, e) in ask.edges.iter().enumerate() {
        if i.is_multiple_of(128) {
            stop.check()?;
        }
        budget.charge(1)?;
        if !ring.contains(e) || !picked.insert(*e) {
            return Ok(None);
        }
    }
    let mut open = ask.edges.clone();
    while let Some(e) = open.pop() {
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            stop.check()?;
            budget.charge(1)?;
            if let Some(next) = crate::seam_continuation(body, e, v).ok().flatten()
                && ring.contains(&next)
                && picked.insert(next)
            {
                open.push(next);
            }
        }
    }
    Ok((picked == ring).then(|| (ring.into_iter().collect(), rim, shaft)))
}

/// The cone and shaft must be one outward, coaxial pin with a complete rim.
/// Only the cylindrical post requires square, intersecting axes.
fn measured(
    body: &Brep,
    (edge, [cone, post], r): (EdgeId, [FaceId; 2], f64),
    (ring, rim, shaft): Rims,
) -> Option<Pin> {
    let Surface::Cone(tip) = body.face(cone)?.surface() else {
        return None;
    };
    let wall = body.face(post)?.surface();
    let Surface::Cylinder(pin) = body.face(shaft)?.surface() else {
        return None;
    };
    let outside = |f, sense| {
        crate::chain::solid_on(body, f, Side::Back) == (sense == Sense::Forward)
            && crate::chain::solid_on(body, f, Side::Front) != (sense == Sense::Forward)
    };
    if !outside(cone, tip.sense()) || !outside(shaft, pin.sense()) {
        return None;
    }

    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = body.edge(rim)?.shape()
    else {
        return None;
    };
    let end = c.frame().origin();
    let x = Vec3::from(tip.frame().z()) * tip.slope_along_z().signum();
    if let Surface::Plane(plane) = wall {
        let outward = crate::chain::solid_on(body, post, Side::Back);
        if outward == crate::chain::solid_on(body, post, Side::Front) {
            return None;
        }
        let zone = body.resolution().zone().mm();
        let n = Vec3::from(plane.frame().z());
        // Square to the pin as every closed form about its axis reads it: then exactly so, or
        // the rounding of a turned body would lean it.
        let square = crate::meridian::coaxial(body.face(post)?.surface(), end, x, zone);
        let own = if outward { n } else { -n };
        let normal = if square { x * own.dot(x).signum() } else { own };
        let k = normal.dot(x);
        let skew = x.cross(normal);
        // along the axis where the wall is square to it, however far off its origin lies
        let gap =
            (end - plane.frame().origin()).dot(own) / if square { own.dot(normal) } else { 1.0 };
        let a = c.radius().mm();
        let apex = tip.pole().point;
        let height = (end - apex).dot(x);
        // the places are stored about the document's origin, and rounded there
        let far = (end - Point3::ORIGIN).length();
        let tol = (a + height + gap + far) * 256.0 * f64::EPSILON;
        let half = tip.half_angle().abs();
        let (sin, cos) = fmath::sin_cos(half);
        // The plane cuts the cone all round. The complete rim is outside it,
        // and the plane offset crosses the pin offset strictly monotonically
        // in each meridian (including along the arc between the two lines).
        if !(k > 0.0
            && k * cos > skew.length() * sin
            && gap - a * skew.length() > zone
            && height * k - gap > zone
            && tol < zone * 0.001
            && (end - apex).cross(x).length() <= tol
            && (end - pin.frame().origin()).cross(x).length() <= tol
            && Vec3::from(pin.frame().z()).cross(x).length() * a <= tol
            && Vec3::from(c.frame().z()).cross(x).length() * a <= tol
            && (pin.radius().mm() - a).abs() <= tol
            && (height * tip.slope().abs() - a).abs() <= tol
            && (interval.length() - TAU).abs() * a <= tol)
        {
            return None;
        }
        let start = if square {
            // The ordinary circular construction owns the cone and the rim, up to where the
            // ball's direction there comes as close to the shaft's normal as it tells apart.
            if r * (1.0 + 1e-8) < gap {
                return None;
            }
            Vec3::from(c.frame().x())
        } else {
            x.cross(skew).normalized()?.as_vec()
        };
        let frame = Frame::new(end, -x, start)?;
        let circle = Circle::new(frame, c.radius(), Sense::Forward).ok()?;
        let track = Wall {
            axes: [x, frame.y().as_vec(), frame.x().as_vec()],
            normal,
            gap,
            a,
            half,
            r,
            contact: Contact::Rim,
            res: zone,
        };
        // Leave an ordinary round to the usual plan: all of it on the cone, or past the rim by
        // less than the resolution.
        if track.past_rim() < zone {
            return None;
        }
        return Some(Pin {
            origin: end,
            path: Path::Plane(track),
            shaft,
            edge,
            ring,
            cone,
            post,
            rim,
            circle,
        });
    }
    let Surface::Cylinder(wall) = wall else {
        return None;
    };
    if !outside(post, wall.sense()) {
        return None;
    }
    let z = Vec3::from(wall.frame().z());
    let y = z.cross(x);
    let base = wall.frame().origin();
    let origin = base + z * (end - base).dot(z);
    let h = (end - origin).dot(x);
    let a = c.radius().mm();
    let post_r = wall.radius().mm();
    let zone = body.resolution().zone().mm();
    let half = tip.half_angle().abs();
    let apex = tip.pole().point;
    let d = (apex - origin).dot(x);
    // These are equalities of the input surfaces, to rounding only. In particular
    // a tilted pin or a pin offset to one side needs a different trace.
    let tol = (a + h + post_r) * 256.0 * f64::EPSILON;
    let on_axis = |p: Point3| (p - origin).cross(x).length() <= tol;
    if !(tol < zone * 0.001
        && x.dot(z).abs() * h <= tol
        && on_axis(end)
        && on_axis(apex)
        && on_axis(pin.frame().origin())
        && Vec3::from(pin.frame().z()).cross(x).length() * a <= tol
        && Vec3::from(c.frame().z()).cross(x).length() * a <= tol
        && (pin.radius().mm() - a).abs() <= tol
        && ((h - d) * tip.slope().abs() - a).abs() <= tol
        && (interval.max() - interval.min() - TAU).abs() * a <= tol
        && d > zone
        && d < post_r - zone
        && a < post_r
        && post_r + r < h - zone)
    {
        return None;
    }
    let (sin, cos) = fmath::sin_cos(half);
    let xc = h - r * sin;
    let qc = a + r * cos;
    let p = post_r + r;
    if p <= xc + zone {
        return None;
    }
    let s = (p - xc) * (p + xc) / (qc * qc);
    let change = fmath::asin(s.min(1.0).sqrt());
    let circle = Circle::new(Frame::new(end, -x, z)?, c.radius(), Sense::Forward).ok()?;
    let track = Track {
        axes: [x, y, z],
        post: post_r,
        h,
        a,
        half,
        r,
        rim: true,
    };
    Some(Pin {
        origin,
        path: Path::Post { track, change },
        shaft,
        edge,
        ring,
        cone,
        post,
        rim,
        circle,
    })
}

impl Pin {
    fn refused(&self) -> InsertError {
        InsertError::Unrolled {
            overflow: Box::new(Overflow::Off {
                chain: 0,
                edge: self.edge,
                face: self.cone,
            }),
            why: RollWhy::NotExact,
        }
    }

    /// The top and bottom sections are shared even when the whole rim is reached.
    fn runs(
        &self,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<(Contact, RimNet)>, InsertError> {
        let mut out = Vec::new();
        let within = cx.doc.resolution().net_goal().mm() * NET_SHARE;
        let (track, change) = match self.path {
            Path::Plane(wall) => {
                for (contact, lo, hi) in wall.runs() {
                    let run = Extent1d::new(lo, hi).ok_or_else(|| self.refused())?;
                    let net = Wall { contact, ..wall }
                        .net(self.origin, run, within, budget, cx.stop)?
                        .ok_or_else(|| self.refused())?;
                    out.push((contact, net));
                }
                if out.is_empty() {
                    return Err(self.refused());
                }
                return Ok(out);
            }
            Path::Post { track, change } => (track, change),
        };
        for start in [0.0, PI] {
            let end = start + PI;
            let cuts = if change >= PI * 0.5 {
                vec![start, end]
            } else {
                vec![start, start + change, end - change, end]
            };
            for (i, pair) in cuts.windows(2).enumerate() {
                let rim = i != 1;
                let &[lo, hi] = pair else {
                    return Err(self.refused());
                };
                let run = Extent1d::new(lo, hi).ok_or_else(|| self.refused())?;
                let net = Track { rim, ..track }
                    .net(self.origin, run, within, budget, cx.stop)?
                    .ok_or_else(|| self.refused())?;
                out.push((if rim { Contact::Rim } else { Contact::Cone }, net));
            }
        }
        Ok(out)
    }
}

/// Three sides per run: the section it starts on, the post rail and the
/// contact on the pin. A run still on the cone has its rim arc as well.
#[derive(Default)]
struct Band {
    vertices: Vec<Point3>,
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    rolls: Vec<Option<MadeBlend>>,
    cuts: Vec<Cut>,
    shaft_cuts: Vec<Cut>,
}

impl Band {
    fn edge(&mut self, curve: Curve, over: Extent1d, ends: [usize; 2]) -> usize {
        let i = self.edges.len();
        self.edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy: None,
        });
        i
    }
}

impl Pin {
    fn fit(
        &self,
        curve: &Curve,
        on: &Surface,
        run: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<PcurveFit, InsertError> {
        let res = cx.doc.resolution();
        fit_pcurve(
            curve,
            on,
            run,
            PcurveAim::within(res.approx().mm()),
            res,
            budget,
            cx.stop,
        )
        .map_err(|e| match e {
            PcurveFitError::Exhausted(x) => InsertError::Exhausted(x),
            PcurveFitError::Stopped => InsertError::Stopped,
            _ => self.refused(),
        })
    }

    fn band(&self, body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Band, InsertError> {
        let bad = || self.refused();
        let original = |id| match body.edge(id).ok_or_else(bad)?.shape() {
            EdgeShape::Curve { curve, .. } => Ok(curve.clone()),
            EdgeShape::Collapsed => Err(bad()),
        };
        let face = |id| body.face(id).map(scx_brep::Face::surface).ok_or_else(bad);
        let support = |id, rail| {
            let side = if crate::chain::solid_on(body, id, Side::Back) {
                Side::Front
            } else {
                Side::Back
            };
            Ok::<_, InsertError>(Support::new(Arc::new(face(id)?.clone()), side, rail))
        };
        let mut band = Band::default();
        let runs = self.runs(budget, cx)?;
        for (i, (contact, net)) in runs.iter().enumerate() {
            let rib = Curve::Nurbs(net.ends[0].clone());
            let over = net.ends[0].domain();
            band.vertices.extend([
                rib.point(over.min()),
                if *contact == Contact::Shaft {
                    rib.point(over.max())
                } else {
                    self.circle.point(net.rail.domain().min())
                },
            ]);
            band.edge(rib, over, [2 * i, 2 * i + 1]);
        }
        let size = Size::Constant(Length::from_mm(match self.path {
            Path::Post { track, .. } => track.r,
            Path::Plane(wall) => wall.r,
        }));
        for (i, (contact, net)) in runs.iter().enumerate() {
            let j = (i + 1) % runs.len();
            let run = net.rail.domain();
            let rail = Curve::Nurbs(net.rail.clone());
            let post = support(
                self.post,
                self.fit(&rail, face(self.post)?, run, budget, cx)?.curve(),
            )?;
            band.cuts.push(Cut::over(rail.clone(), run));
            let low = band.edge(rail, run, [2 * i, 2 * j]);
            let ends = [2 * i + 1, 2 * j + 1];
            let spine = original(self.edge)?;
            let (high, roll) = if *contact == Contact::Shaft {
                let crest = Curve::Nurbs(net.crest.clone());
                let fit = self.fit(&crest, face(self.shaft)?, run, budget, cx)?;
                let shaft = support(self.shaft, fit.curve())?;
                band.shaft_cuts.push(Cut::over(crest.clone(), run));
                let high = band.edge(crest, run, ends);
                let blend = Blend::new([post, shaft], spine, size.clone(), Section::Circle)
                    .map_err(|_| bad())?;
                (high, MadeBlend::Rolled(blend))
            } else if *contact == Contact::Rim {
                let arc = band.edge(Curve::Circle(self.circle), run, ends);
                (
                    arc,
                    MadeBlend::OnEdge(EdgeRoll {
                        support: post,
                        rim: self.rim,
                        rim_curve: original(self.rim)?,
                        spine,
                        size: size.clone(),
                        section: Section::Circle,
                        round: None,
                    }),
                )
            } else {
                let arc = band.edge(Curve::Circle(self.circle), run, ends);
                let cone = face(self.cone)?;
                let crest = Curve::Nurbs(net.crest.clone());
                let fit = self.fit(&crest, cone, run, budget, cx)?;
                let bound = match &fit {
                    PcurveFit::Fitted(f) => use_bound(Some(f.bound)),
                    PcurveFit::Exact(pc) => {
                        crate::insert::form_bound(cone, pc, &crest, run, cx.doc.resolution())
                    }
                }
                .map_err(|_| bad())?;
                let high = band.edge(crest, run, ends);
                band.faces.push(RegionFace {
                    surface: cone.clone(),
                    uses: vec![
                        RegionUse {
                            edge: high,
                            sense: Sense::Forward,
                            pcurve: Some(fit.curve()),
                            bound,
                        },
                        RegionUse {
                            edge: arc,
                            sense: Sense::Reversed,
                            pcurve: None,
                            bound: None,
                        },
                    ],
                });
                band.rolls.push(None);
                let pin = support(self.cone, fit.curve())?;
                let blend = Blend::new([post, pin], spine, size.clone(), Section::Circle)
                    .map_err(|_| bad())?;
                (high, MadeBlend::Rolled(blend))
            };
            // At a rim contact the exact circle and the crest use the same
            // angle. At a shared section the two nets enclose the same arc.
            let line = |edge, sense, p, d, gap| {
                let pc = Line2::new(p, d).map_err(|_| bad())?;
                let bound = use_bound(Some(gap)).map_err(|_| bad())?;
                Ok::<_, InsertError>(RegionUse {
                    edge,
                    sense,
                    pcurve: Some(Curve2::Line(pc)),
                    bound,
                })
            };
            let next = &runs.get(j).ok_or_else(bad)?.1;
            band.faces.push(RegionFace {
                surface: Surface::Nurbs(net.surface.clone()),
                uses: vec![
                    line(low, Sense::Forward, Point2::ORIGIN, Vec2::X, 0.0)?,
                    line(
                        j,
                        Sense::Forward,
                        Point2::new(run.max(), 0.0),
                        Vec2::Y,
                        net.gap + next.gap,
                    )?,
                    line(
                        high,
                        Sense::Reversed,
                        Point2::new(0.0, 1.0),
                        Vec2::X,
                        if *contact == Contact::Rim {
                            net.gap
                        } else {
                            0.0
                        },
                    )?,
                    line(
                        i,
                        Sense::Reversed,
                        Point2::new(run.min(), 0.0),
                        Vec2::Y,
                        0.0,
                    )?,
                ],
            });
            band.rolls.push(Some(roll));
        }
        Ok(band)
    }

    fn imprint(
        &self,
        body: &Brep,
        on: FaceId,
        cuts: &[Cut],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Imprinted, InsertError> {
        let before = budget.used();
        let cut = cx
            .metered(budget, |cx| imprint_curves(body, on, cuts, cx))
            .map_err(|e| match e {
                BooleanError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                BooleanError::Cancelled => InsertError::Stopped,
                _ => self.refused(),
            })?;
        budget.charge(cut.done.report.work.saturating_sub(budget.used() - before))?;
        Ok(cut)
    }

    /// The shaft rail runs all round or from the rim back to it. In either
    /// case there must be two sides. A partial cut across the cylinder's seam
    /// can leave the strip by the rim in separate faces, one on each lip.
    fn shaft_strip(
        &self,
        cut: &Imprinted,
        wall: Wall,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FaceId>, InsertError> {
        let bad = || self.refused();
        let mut sides = Sets::default();
        let mut beside = BTreeMap::new();
        for region in &cut.regions {
            stop.check()?;
            budget.charge(1)?;
            let face = cut.done.body.face(region.face).ok_or_else(bad)?;
            for u in face.uses() {
                stop.check()?;
                budget.charge(1)?;
                // An old edge used twice by this one shaft was a seam. The
                // imprint keeps its id on one piece and derives the others
                // from the edge. A new rail derives from the face instead.
                let edge = u.edge().id();
                let from = cut.done.changes.edges.origins(edge);
                if from.is_none_or(|o| matches!(o.as_slice(), [Origin::Edge(_)]))
                    && let Some(other) = beside.insert(edge, region.face)
                {
                    sides.join(other, region.face);
                }
            }
        }

        let (mut strip, mut rest) = (None, None);
        let mut gone = Vec::new();
        for region in &cut.regions {
            stop.check()?;
            budget.charge(1)?;
            // At a shaft foot P the ball centre P + r radial lies on
            // the offset plane. Only the side towards the rim is removed.
            // The rail stands off the exact foot by the net's gap, so a place
            // farther than that from the offset plane is on a side for certain.
            let v = region.inside - self.origin;
            let axis = wall.axes[0];
            let radial = (v - axis * v.dot(axis)).normalized().ok_or_else(bad)?;
            let off = wall.gap + (v + radial.as_vec() * wall.r).dot(wall.normal) - wall.r;
            let rail = cut.done.body.resolution().net_goal().mm() * NET_SHARE;
            if !off.is_finite() || off.abs() <= 2.0 * rail {
                return Err(bad());
            }
            let side = if off < 0.0 {
                gone.push(region.face);
                &mut strip
            } else {
                &mut rest
            };
            let root = sides.root(region.face);
            if side.replace(root).is_some_and(|other| other != root) {
                return Err(bad());
            }
        }
        if strip.is_none() || rest.is_none() || strip == rest {
            return Err(bad());
        }
        Ok(gone)
    }

    fn build(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        let mark = cx.scratch.owed_mark();
        let band = self.band(body, budget, cx)?;
        let bad = || self.refused();
        let (sheet, ids) =
            open_sheet(&band.vertices, band.edges, band.faces, *cx.doc).map_err(|_| bad())?;
        let mut imprint = self.imprint(body, self.post, &band.cuts, budget, cx)?.done;
        let mut gone = vec![self.cone];
        if !band.shaft_cuts.is_empty() {
            let Path::Plane(wall) = self.path else {
                return Err(bad());
            };
            let cut = self.imprint(&imprint.body, self.shaft, &band.shaft_cuts, budget, cx)?;
            gone.extend(self.shaft_strip(&cut, wall, budget, cx.stop)?);
            pay_pass(&cut.done.body, budget, cx.stop)?;
            imprint = imprint.then(cut.done);
        }
        // The annulus between the two loops is precisely the part touching
        // the old junction, also when a seam cuts it into two pieces.
        for &e in &self.ring {
            cx.stop.check()?;
            let beside = faces_of(&imprint.body, e);
            budget.charge(1 + beside.len() as u64)?;
            gone.extend(beside);
        }
        gone.sort_unstable();
        gone.dedup();
        // the faces taken off, and a copy of the rest
        cx.trace.event(Event::Phase("cone_post.copy"));
        let size = pay_pass(&imprint.body, budget, cx.stop)?;
        budget.charge(size)?;
        let open = imprint
            .body
            .without_faces(&gone, cx.doc)
            .map_err(|_| bad())?;
        let before = budget.used();
        let done = cx
            .metered(budget, |cx| {
                scx_stitch::stitch(&[&open, &sheet], Want::Solid, cx)
            })
            .map_err(|e| match e {
                StitchError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                StitchError::Cancelled => InsertError::Stopped,
                _ => bad(),
            })?
            .done;
        budget.charge(done.report.work.saturating_sub(budget.used() - before))?;
        let mut stitched = done.changes;
        let mut made = Vec::new();
        let mut origins = BTreeMap::new();
        // The faces of the result by the piece of the sheet each came from.
        let mut now: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for (i, (face, from)) in stitched.faces.created.iter().enumerate() {
            if i.is_multiple_of(128) {
                cx.stop.check()?;
            }
            budget.charge(1 + from.as_slice().len() as u64)?;
            for o in from {
                if let Origin::Operand(op, Entity::Face(piece)) = *o
                    && op == Operand::from_raw(1)
                {
                    now.entry(piece).or_default().push(*face);
                }
            }
        }
        for (id, roll) in ids.into_iter().zip(band.rolls) {
            let Some(blend) = roll else {
                origins.insert(id, Origin::Face(self.cone));
                continue;
            };
            let Some(&[face]) = now.get(&id).map(Vec::as_slice) else {
                return Err(bad());
            };
            origins.insert(id, Origin::Edge(self.edge));
            made.push(MadeFace {
                wedge: None,
                face,
                edge: self.edge,
                chain: 0,
                ask: 0,
                blend,
            });
        }
        let mut out = done.body;
        // What went is read off the body before and after, and the two histories are joined.
        cx.trace.event(Event::Phase("cone_post.history"));
        let after = pay_pass(&out, budget, cx.stop)?;
        budget.charge(size + after)?;
        crate::crease_sheet::sewn_changes(
            &mut stitched,
            |f| origins.get(&f).copied(),
            &imprint.body,
            &out,
        );
        // what the imprint said of the post's faces stands, on the faces they are now
        let told = carried(&imprint.report.warnings, None, &stitched, &out);
        let changes = imprint.changes.then(stitched, &out, |o| o);
        crate::room::room(&out, &changes, &made, &[], budget, cx)?;
        let mut warnings = settle(&mut out, cx.scratch, mark);
        warnings.extend(told);
        warnings.extend(done.report.warnings);
        warnings.sort();
        warnings.dedup();
        let report = Report::new(warnings, Vec::new(), done.report.raised, budget.used());
        Ok(Blended::new(
            Done::new(out, changes, report),
            made,
            Vec::new(),
        ))
    }
}

/// What one pass over all of `body` costs, charged as it is counted: one unit for each region,
/// shell, face, vertex and edge it ever had, as a pass steps over a deleted one's empty slot too,
/// and one for each side of an edge. The stop is polled every 128 edges, deleted ones among them.
/// The sum, for the passes after it, which poll nothing themselves.
fn pay_pass(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<u64, InsertError> {
    let before = budget.used();
    stop.check()?;
    let slots = body.region_slots() + body.shell_slots() + body.face_slots() + body.vertex_slots();
    budget.charge(slots as u64)?;
    for (i, slot) in (0_u32..).take(body.edge_slots()).enumerate() {
        if i.is_multiple_of(128) {
            stop.check()?;
        }
        let sides = body
            .edge(EdgeId::from_raw(slot))
            .map_or(0, |e| e.fins().count());
        budget.charge(1 + sides as u64)?;
    }
    Ok(budget.used() - before)
}

/// What [`round`] made of an ask.
pub(crate) enum Taken {
    Built(Box<Blended>),
    /// It is no pin on a post. The units that took to read, which the caller goes on without.
    Declined(u64),
}

pub(crate) fn round(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Taken, InsertError> {
    let [ask] = asks else {
        return Ok(Taken::Declined(0));
    };
    // A pick spanning a seam reaches this route after the outer-edge and
    // wall-foot passes. It still asks to keep the rim of this one chain.
    if !matches!(
        opts.edge_overflow,
        crate::EdgeOverflow::KeepEdges
            | crate::EdgeOverflow::KeepGrooveRim
            | crate::EdgeOverflow::FeetDecided
    ) || opts.fit != scx_surface::blend::NetFit::Exact
        || !opts.setbacks.is_empty()
        || !opts.edge_turns.is_empty()
        || opts.turn != crate::TurnChoice::default()
    {
        return Ok(Taken::Declined(0));
    }
    let Some(found) = walls(body, ask) else {
        return Ok(Taken::Declined(0));
    };
    let start = cx.scratch.charged();
    let mut budget = cx.budget();
    let pin = pin(body, ask, found, &mut budget, cx.stop);
    let built = match pin {
        Ok(Some(pin)) => pin.build(body, &mut budget, cx),
        Ok(None) => return Ok(Taken::Declined(budget.used())),
        Err(e) => Err(e),
    };
    let noted = cx.scratch.charged().saturating_sub(start);
    let own = budget.used().saturating_sub(noted);
    if built.is_ok() {
        cx.scratch.note_charged(own);
    } else {
        cx.scratch.note_unreported(own);
    }
    built.map(|made| Taken::Built(Box::new(made)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Scratch, Settings, Trace};

    /// The passes over the body that began.
    #[derive(Default)]
    struct Begun(std::sync::Mutex<Vec<&'static str>>);

    impl Trace for Begun {
        fn event(&self, event: Event) {
            if let Event::Phase(name) = event
                && name.starts_with("cone_post.")
            {
                self.0.lock().unwrap().push(name);
            }
        }
    }

    /// The post and pin of #1103, and the circle where they meet.
    fn pinned() -> (Brep, BlendAsk) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(9.0, 0.0, 25.0), Vec3::X, Vec3::Y).unwrap();
        let rod = scx_make::cylinder(&at, mm(5.0), mm(20.0), &mut plain.cx(&doc))
            .unwrap()
            .body;
        let ask = |edges, size| BlendAsk {
            edges,
            size,
            section: Section::Circle,
        };
        let end = rod
            .edges()
            .find(|e| [e.start(), e.end()].iter().all(|v| v.point().x < 9.5))
            .unwrap()
            .id();
        let mut point = ask(
            vec![end],
            crate::Size::Chamfer(crate::Chamfer::Equal(mm(5.0))),
        );
        point.section = Section::Chord;
        let pin = crate::blend(&rod, &[point], &mut plain.cx(&doc))
            .unwrap()
            .done
            .body;
        let post = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(50.0), &mut plain.cx(&doc))
            .unwrap()
            .body;
        let body = scx_boolean::boolean(
            &post,
            &pin,
            scx_boolean::BooleanOp::Union,
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body;
        let cone = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap();
        let ring = cone
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                e.fins().any(|f| {
                    matches!(body.face(f.face).unwrap().surface(), Surface::Cylinder(c)
                    if (c.radius().mm() - 10.0).abs() < 1e-9)
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        (body, ask(ring, crate::Size::Radius(mm(3.0))))
    }

    /// A grant that ends inside the copy of the body or in the writing of its history is told as
    /// spent there: no later pass begins.
    #[test]
    fn a_grant_may_end_in_the_copy_or_in_the_history() {
        let (body, ask) = pinned();
        let asks = [ask];
        let opts = BlendOptions::default();
        let run = |grant: u64| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(grant);
            let (mut scratch, stop, begun) = (Scratch::new(), Stop::new(), Begun::default());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &begun);
            let got = round(&body, &asks, &opts, &mut cx);
            (got, begun.0.into_inner().unwrap(), scratch.charged())
        };
        let (got, begun, whole) = run(u64::MAX / 4);
        assert!(matches!(got, Ok(Taken::Built(_))));
        assert_eq!(begun, ["cone_post.copy", "cone_post.history"]);
        for k in 1..=2 {
            // the least grant with which pass `k` begins
            let (mut low, mut high) = (0, whole);
            while high - low > 1 {
                let middle = low.midpoint(high);
                if run(middle).1.len() < k {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            for into in [0, 1, 20] {
                let (got, begun, _) = run(high + into);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{k}, {into}");
                assert_eq!(begun.len(), k, "{k}, {into}: {begun:?}");
            }
        }
    }

    /// Every grant under the whole is told as spent, wherever it ends: in the traces, the imprint,
    /// a share of one edge in the stitch, the room. None of them says that the ball does not roll.
    #[test]
    fn every_short_grant_is_told_as_spent() {
        let (body, ask) = pinned();
        let asks = [ask];
        let run = |grant: u64| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(grant);
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
            round(&body, &asks, &BlendOptions::default(), &mut cx)
        };
        let Ok(Taken::Built(made)) = run(u64::MAX / 4) else {
            panic!("no round")
        };
        let whole = made.done.report.work;
        // finely up to a tenth, where the stitch's shares end, then by sixteenths
        let low = (0..100).map(|i| whole * i / 1000);
        let high = (2..16).map(|i| whole * i / 16);
        for grant in low.chain(high) {
            let got = run(grant);
            let told = matches!(got, Err(InsertError::Exhausted(_)));
            assert!(told, "{grant} of {whole}: {:?}", got.err());
        }
    }

    /// One pass costs what the body holds, every shorter grant is told, and so is a stop.
    #[test]
    fn a_pass_is_paid_and_polled() {
        let (body, ask) = pinned();
        let stop = Stop::new();
        let size = pay_pass(&body, &mut Budget::unlimited(), &stop).unwrap();
        let fins: usize = body.edges().map(|e| e.fins().count()).sum();
        let slots = [
            body.region_slots(),
            body.shell_slots(),
            body.face_slots(),
            body.edge_slots(),
            body.vertex_slots(),
        ];
        let held = slots.iter().sum::<usize>() + fins;
        assert_eq!(size, held as u64);
        for grant in 0..size {
            let got = pay_pass(&body, &mut Budget::new(grant), &stop);
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
        }
        stop.set();
        let got = pay_pass(&body, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)));
        let found = walls(&body, &ask).unwrap();
        let got = pin(&body, &ask, found, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)));
    }

    /// A body that comes after many deleted ones: the empty slots a pass steps over are paid for
    /// like the rest, one by one, and the round after them is the same.
    #[test]
    fn deleted_slots_are_paid_for() {
        use scx_brep::EntityKind::{Edge, Face, Region, Shell, Vertex};

        let (body, ask) = pinned();
        let doc = Document::default();
        let stop = Stop::new();
        let after = |n: u32| {
            let mut draft = scx_brep::Draft::new();
            for kind in [Region, Shell, Face, Edge, Vertex] {
                draft.skip(kind, n).unwrap();
            }
            let to = draft.append(&body).unwrap();
            let body = draft.finish(&doc).unwrap().0;
            let mut ask = ask.clone();
            for e in &mut ask.edges {
                *e = to.edge(*e).unwrap();
            }
            (body, [ask])
        };
        let passes = [0, 20_000, 40_000].map(|n| {
            let mut budget = Budget::unlimited();
            pay_pass(&after(n).0, &mut budget, &stop).unwrap()
        });
        assert_eq!(passes[1] - passes[0], 5 * 20_000);
        assert_eq!(passes[2] - passes[1], 5 * 20_000);
        // a grant that ends among the empty slots of the edges is spent there to the last unit
        let (body, _) = after(20_000);
        let mut budget = Budget::new(4 * 20_000 + 10_000);
        let got = pay_pass(&body, &mut budget, &stop);
        assert!(matches!(got, Err(InsertError::Exhausted(_))));
        assert!(budget.used() >= budget.limit(), "{}", budget.used());
        let work = [0, 20_000, 40_000].map(|n| {
            let (body, asks) = after(n);
            let mut plain = PlainCx::new();
            let got = round(&body, &asks, &BlendOptions::default(), &mut plain.cx(&doc));
            let Ok(Taken::Built(made)) = got else {
                panic!("{n}: no round")
            };
            assert_eq!(made.done.body.faces().len(), 13, "{n}");
            made.done.report.work
        });
        let (one, two) = (work[1] - work[0], work[2] - work[1]);
        assert!(one >= 2 * 5 * 20_000, "{work:?}");
        assert!(two <= one + one / 10, "{work:?}");
    }
}
