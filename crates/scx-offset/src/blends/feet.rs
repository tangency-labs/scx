// Written for solidcorex. Apache-2.0.
//! Which faces are the foot blend of a boss: read before a round that cannot come off is left
//! behind ([`Feet::is_tip`], row PF10346), and off a result that may leave a foot hanging
//! ([`super::hanging`], row PF10364).
//!
//! **A rail by where it runs.** [`scx_local::blend::identify`] reads a contact by the kind of its
//! curve: a line of a cylinder, a circle of a torus. The same rail held as an ellipse of equal
//! radii, as a net's arc or within a record is none to it, and the face no blend. Here a rail is an
//! edge not shown to leave its place in the round's section ([`runs_along`]), whatever holds it.
//! That is asked at a few places along it with the rounding enclosed, so no rail is missed; more
//! edges than the rails can pass. The normals across settle only the veto by sharpness.
//!
//! **Work.** One balance pays for a decision, over all its faces; each face is told once and its
//! edges indexed once.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Use};
use scx_local::blend::{NotAFillet, Recognised};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::Surface;

use super::{Carried, PIN_TANGENCY_DEG, identified, normal_at_middle, rail_normal};
use crate::error::OffsetError;
use crate::margin::outward_sign;

/// The uses of a face by their edges, one an edge (of a seam's two, the first).
pub(super) type Rims<'b> = BTreeMap<EdgeId, Use<'b>>;

/// A unit of work: a poll and a charge.
///
/// # Errors
///
/// Stopped or exhausted.
pub(super) fn pay((budget, stop): (&mut Budget, &Stop)) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// The edges of `f` with its use of each: a unit an edge.
///
/// # Errors
///
/// [`pay`]'s.
pub(super) fn rims<'b>(
    body: &'b Brep,
    f: FaceId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Rims<'b>, OffsetError> {
    let mut out = Rims::new();
    for u in body.face(f).into_iter().flat_map(Face::uses) {
        pay((&mut *budget, stop))?;
        out.entry(u.edge().id()).or_insert(u);
    }
    Ok(out)
}

/// The faces across the edges of `f`, each once: a unit an edge and one for each face that meets there.
///
/// # Errors
///
/// [`pay`]'s.
pub(super) fn beside(
    body: &Brep,
    f: FaceId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let mut out = BTreeSet::new();
    for u in body.face(f).into_iter().flat_map(Face::uses) {
        pay((&mut *budget, stop))?;
        for n in u.edge().fins() {
            pay((&mut *budget, stop))?;
            if n.face != f {
                out.insert(n.face);
            }
        }
    }
    Ok(out)
}

/// Whether `edge` can be a contact of the blend `round`, whatever curve holds it: nothing shows that
/// it leaves its place in the round's section, a ruling of a cylinder, a parallel of a torus or a
/// cone (a chamfer's side), by more than `zone` and what its record states. Read at nine places,
/// each to exclude it, never to prove it one: an edge in doubt, far out or not read, can be a rail.
/// Any edge of a net or a procedural face can, whose section is not told from its form.
pub(super) fn runs_along(round: &Surface, edge: Edge<'_>, zone: f64) -> bool {
    let record = edge.accuracy().and_then(Recorded::stated);
    let record = record.map_or(0.0, |a| a.length().mm());
    !leaves_place(round, edge.shape(), zone + record)
}

/// Whether the curve of `shape`, true to `within`, is shown to leave its place in the section of
/// `round` ([`runs_along`]): two points of it lie farther apart there than two points within
/// `within` of one place can, the rounding of the curve's points and of the projection enclosed. No
/// section, or no curve, is no rail.
fn leaves_place(round: &Surface, shape: &EdgeShape, within: f64) -> bool {
    const PARTS: u32 = 8;
    let EdgeShape::Curve { curve, interval } = shape else {
        return true;
    };
    let (frame, ruled) = match round {
        Surface::Cylinder(s) => (s.frame(), true),
        Surface::Torus(s) => (s.frame(), false),
        Surface::Cone(s) => (s.frame(), false),
        Surface::Nurbs(_) | Surface::Procedural(_) => return false,
        _ => return true,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec());
    // (a unit vector's part, to its rounding)
    let axis = [z.x, z.y, z.z].map(|c| Ivl::new(c - f64::EPSILON, c + f64::EPSILON));
    // how far along the axis `d` runs, and what is left of it across
    let parted = |d: [Ivl; 3]| {
        let ([x, y, w], [ax, ay, aw]) = (d, axis);
        let high = x * ax + y * ay + w * aw;
        (high, [x - high * ax, y - high * ay, w - high * aw])
    };
    let length = |[x, y, w]: [Ivl; 3]| (x.square() + y.square() + w.square()).sqrt();
    let at = |i: u32| {
        let t = interval.min() + interval.length() * (f64::from(i) / f64::from(PARTS));
        let t = t.min(interval.max());
        // (from the frame's origin, so the rounding is that of the distance from it)
        let p = curve.point_about(Ivl::new(t, t), o);
        [p.x, p.y, p.z]
    };
    let from = |p: [Ivl; 3], q: [Ivl; 3]| {
        let ([a, b, c], [x, y, w]) = (p, q);
        [a - x, b - y, c - w]
    };
    let radius = |p: [Ivl; 3]| length(parted(p).1);
    let first = at(0);
    let near = radius(first);
    let allowed = Ivl::new(2.0, 2.0) * Ivl::new(within, within);
    (1..=PARTS).any(|i| {
        let p = at(i);
        let (high, across) = parted(from(p, first));
        let apart = if ruled {
            length(across)
        } else {
            length([radius(p) - near, high, Ivl::new(0.0, 0.0)])
        };
        // (what is not finite shows nothing)
        apart.is_finite() && apart.lo > allowed.hi
    })
}

/// Whether the face `g` has the shape of a foot, from its kind, its side and the faces beside it
/// alone: a round with the material outside its ball, or a cone from a plane to the wall of a
/// cylinder that stands out (a chamfer). A bore's wall, hollow too, has it; a bore's rim, rounded
/// or countersunk, has not.
///
/// # Errors
///
/// Exhausted or stopped in the walk round a cone ([`beside`]).
pub(super) fn is_foot_shape(
    body: &Brep,
    g: FaceId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(g) else {
        return Ok(false);
    };
    let out = outward_sign(face);
    Ok(match face.surface() {
        Surface::Cylinder(s) => s.sense().sign() * out < 0.0,
        Surface::Torus(s) => s.sense().sign() * out < 0.0,
        Surface::Cone(cone) => round_a_wall(body, (g, cone.frame()), 1.0, (budget, stop))?,
        // (which side of a fitted or stored round is hollow is not read)
        Surface::Nurbs(_) | Surface::Procedural(_) => true,
        _ => false,
    })
}

/// Whether the face `g` has the shape of the blend at a hole's mouth: a round with the material inside its
/// ball, or a cone, from a plane to the wall of a cylinder about its axis that goes in.
///
/// # Errors
///
/// Exhausted or stopped in the walk round it ([`beside`]).
pub(super) fn is_mouth_shape(
    body: &Brep,
    g: FaceId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let Some(face) = body.face(g) else {
        return Ok(false);
    };
    let axis = match face.surface() {
        Surface::Torus(s) if s.sense().sign() * outward_sign(face) > 0.0 => s.frame(),
        Surface::Cone(s) => s.frame(),
        _ => return Ok(false),
    };
    round_a_wall(body, (g, axis), -1.0, (budget, stop))
}

/// Whether a plane stands beside the face `g` about `axis`, and the wall of a cylinder about that axis which
/// stands out (`side` 1, a post's) or goes in (-1, a hole's).
fn round_a_wall(
    body: &Brep,
    (g, axis): (FaceId, &Frame),
    side: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let (mut wall, mut flat) = (false, false);
    for n in beside(body, g, (budget, stop))? {
        let Some(n) = body.face(n) else { continue };
        match n.surface() {
            // coaxial with it: the wall it goes round, not a corner beside it
            Surface::Cylinder(s) => {
                wall |= s.sense().sign() * outward_sign(n) * side > 0.0
                    && coaxial(axis, s.frame(), s.radius());
            }
            Surface::Plane(_) => flat = true,
            _ => {}
        }
    }
    Ok(wall && flat)
}

/// Whether the z axes of `a` and `b` can be one line, to the tangency angle at the radius `r`: how
/// far `b`'s origin is from `a`'s axis is enclosed, with the rounding of the stored direction, so
/// frames far apart along one axis are not told apart, and what is in doubt is one axis.
fn coaxial(a: &Frame, b: &Frame, r: Length) -> bool {
    let (z, w) = (a.z().as_vec(), b.z().as_vec());
    if z.cross(w).length() > scx_local::TANGENT_ANGLE {
        return false;
    }
    let (o, p) = (a.origin(), b.origin());
    // (a unit vector's part, to its rounding)
    let near = |c: f64| Ivl::new(c - f64::EPSILON, c + f64::EPSILON);
    let [x, y, z] = [z.x, z.y, z.z].map(near);
    let d = [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(p, o)| Ivl::difference(p, o));
    let [dx, dy, dz] = d;
    let least = |c: Ivl| {
        let m = c.mig();
        m * m
    };
    let off = least(y * dz - z * dy) + least(z * dx - x * dz) + least(x * dy - y * dx);
    let axis = (x * x + y * y + z * z).hi;
    let within = scx_local::TANGENT_ANGLE * r.mm();
    // (the last factor covers the rounding of the sums and products here)
    off <= within * within * axis * (1.0 + 16.0 * f64::EPSILON)
}

/// One decision's reading of the feet of `body` (module docs).
pub(super) struct Feet<'b> {
    body: &'b Brep,
    /// What the decision has left, the readings of `scx_local` paid from it too.
    balance: Budget,
    /// The units paid here, which nothing else has noted in the scratch.
    own: u64,
    told: BTreeMap<FaceId, bool>,
    indexed: BTreeMap<FaceId, Rims<'b>>,
    /// Sets the stop at this unit of `own`.
    #[cfg(test)]
    halt_at: Option<u64>,
}

impl<'b> Feet<'b> {
    pub(super) const fn new(body: &'b Brep, balance: Budget) -> Self {
        Self {
            body,
            balance,
            own: 0,
            told: BTreeMap::new(),
            indexed: BTreeMap::new(),
            #[cfg(test)]
            halt_at: None,
        }
    }

    /// Notes in the scratch what was paid here since the last note: a decision asks it on every
    /// way out.
    pub(super) fn note(&mut self, cx: &mut Cx<'_>) {
        cx.scratch.note_charged(std::mem::take(&mut self.own));
    }

    /// `walk` on the balance, its units kept to be noted.
    fn paid<T>(
        &mut self,
        stop: &Stop,
        walk: impl FnOnce(&'b Brep, (&mut Budget, &Stop)) -> Result<T, OffsetError>,
    ) -> Result<T, OffsetError> {
        #[cfg(test)]
        if self.halt_at.is_some_and(|n| self.own >= n) {
            stop.set();
        }
        let before = self.balance.used();
        let made = walk(self.body, (&mut self.balance, stop));
        self.own += self.balance.used() - before;
        made
    }

    /// The use of `edge` by the face `f`, from the index of its edges.
    fn use_of(
        &mut self,
        f: FaceId,
        edge: EdgeId,
        stop: &Stop,
    ) -> Result<Option<Use<'b>>, OffsetError> {
        if !self.indexed.contains_key(&f) {
            let made = self.paid(stop, |body, pay| rims(body, f, pay))?;
            self.indexed.insert(f, made);
        }
        Ok(self.indexed.get(&f).and_then(|r| r.get(&edge)).copied())
    }

    /// Whether the followed round `c`, which could not be taken off, is a lug's tip, that a side
    /// moved in may cut, and not the round of a plate's corner (the pin's `met_corner` and
    /// `foot_at_end`, #41009, row `PF10346`). A corner's faces meet at a right angle or a wider one,
    /// to the pin's 2 degrees; so is one, however narrow, that ends on the foot blend of a boss run
    /// over it.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] where a reading was cut short, and a
    /// defect of one.
    ///
    /// **Cost.** Two rail normals, and one reading of the chain for each curved face the round ends on.
    pub(super) fn is_tip(&mut self, c: &Carried, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
        let normals = c.supports.map(|s| rail_normal(self.body, c.face, s, cx));
        if let Some(e) = normals
            .iter()
            .find_map(|n| n.as_ref().err().filter(|e| e.spent()))
        {
            return Err(e.clone());
        }
        // (what cannot be read is no tip shown to be one: the first refusal stands)
        let [Ok(n1), Ok(n2)] = normals else {
            return Ok(false);
        };
        if n1.dot(n2) >= -fmath::sin(PIN_TANGENCY_DEG.to_radians()) {
            return Ok(false);
        }
        let ends = self.paid(cx.stop, |body, pay| beside(body, c.face, pay))?;
        for g in ends.into_iter().filter(|g| !c.supports.contains(g)) {
            if self.is_foot(g, cx)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the face `g`, which a round ends on, is a blend round a boss's foot
    /// ([`is_foot_shape`]), or a hollow face that cannot be told from one ([`Self::may_be_blend`]).
    pub(super) fn is_foot(&mut self, g: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
        if let Some(&told) = self.told.get(&g) {
            return Ok(told);
        }
        let shaped = self.paid(cx.stop, |body, pay| is_foot_shape(body, g, pay))?;
        // (a cone's shape says it all)
        let cone = matches!(self.body.face(g).map(Face::surface), Some(Surface::Cone(_)));
        let told = shaped && (cone || self.reads_as_blend(g, cx)?);
        self.told.insert(g, told);
        Ok(told)
    }

    /// Whether the hollow face `g` is a blend, or cannot be told from one: no such face is a sign
    /// that the round ending on it may be left behind. A reading cut short by the balance or by its
    /// own limit reads as undecided, and is no answer about the body: it is `Exhausted`.
    fn reads_as_blend(&mut self, g: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
        let before = cx.scratch.overruns();
        let body = self.body;
        let read = cx.metered(&mut self.balance, |cx| identified(body, g, cx));
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let short = cx.scratch.overruns() > before || self.balance.used() > self.balance.limit();
        match read {
            Err(e) if e.spent() => Err(e),
            _ if short => Err(OffsetError::Exhausted),
            Ok(read) => self.may_be_blend(g, &read, cx.stop),
            Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => Ok(true),
            Err(e) => Err(e),
        }
    }

    /// Whether `read` of the face `g` leaves it open that `g` is a blend: it is one, or a tangency
    /// of its chain (its own, or of a join farther on) or its stored net is undecided. "None" is
    /// also said of a net that is not read, beside a net where the proof found no bound, and of a
    /// rail held as another curve than the reader knows; there it counts only with every edge that
    /// can be such a rail seen to be [`sharp`](Self::sharp).
    fn may_be_blend<T>(
        &mut self,
        g: FaceId,
        read: &Recognised<T>,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let why = match read {
            Recognised::Found(_)
            | Recognised::NotRecognised {
                why: NotAFillet::TangencyUndecided { .. } | NotAFillet::Unproven { .. },
            } => return Ok(true),
            Recognised::NotRecognised { why } => why,
        };
        let body = self.body;
        let Some(face) = body.face(g) else {
            return Ok(false);
        };
        let net = |f: FaceId| {
            let surface = body.face(f).map(Face::surface);
            matches!(surface, Some(Surface::Nurbs(_) | Surface::Procedural(_)))
        };
        let zone = body.resolution().zone().mm();
        let whole = net(g);
        if !whole && !matches!(why, NotAFillet::NotTangent { .. } | NotAFillet::NoRails) {
            return Ok(false);
        }
        for u in face.uses() {
            self.paid(stop, |_, budget| pay(budget))?;
            let e = u.edge();
            let open = whole
                || match why {
                    NotAFillet::NotTangent { edge } => {
                        e.id() == *edge && e.fins().any(|n| net(n.face))
                    }
                    _ => runs_along(face.surface(), e, zone),
                };
            if open && !self.sharp(face, u, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `face` and the face across its use `rail` are seen to meet at an angle at the middle
    /// of the edge, twice the 5 degrees a net's rail is proved within: a blend is tangent all along
    /// its rails, so one place is enough. An edge without another face is no rail either; one that
    /// cannot be read, on either side, is not seen.
    fn sharp(&mut self, face: Face<'b>, rail: Use<'b>, stop: &Stop) -> Result<bool, OffsetError> {
        const SHARP_DEG: f64 = 10.0;
        let e = rail.edge();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            return Ok(true);
        }
        let mut across = e.fins().map(|n| n.face).filter(|&f| f != face.id());
        let Some(other) = across.next() else {
            return Ok(true);
        };
        if across.any(|f| f != other) {
            return Ok(false);
        }
        let Some(n) = normal_at_middle(face, rail) else {
            return Ok(false);
        };
        let back = self.use_of(other, e.id(), stop)?;
        let m = self
            .body
            .face(other)
            .zip(back)
            .and_then(|(f, u)| normal_at_middle(f, u));
        Ok(m.is_some_and(|m| n.cross(m).length() > fmath::sin(SHARP_DEG.to_radians())))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_blend::{BlendAsk, Size as AskSize};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::extent1d::Extent1d;
    use scx_surface::blend::Section;

    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    /// [`Feet::reads_as_blend`] by a decision of its own.
    fn told(body: &Brep, g: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
        Feet::new(body, cx.settings.budget()).reads_as_blend(g, cx)
    }

    /// [`Feet::may_be_blend`] by a decision of its own.
    fn open(
        body: &Brep,
        g: FaceId,
        read: &Recognised<()>,
        cx: &Cx<'_>,
    ) -> Result<bool, OffsetError> {
        Feet::new(body, cx.settings.budget()).may_be_blend(g, read, cx.stop)
    }

    /// A plate with a boss, its foot rounded, and that round.
    fn boss(cx: &mut Cx<'_>) -> (Brep, FaceId) {
        let mm = Length::from_mm;
        let at = |x, z| Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&at(0.0, 0.0), [mm(30.0), mm(30.0), mm(8.0)], cx).unwrap();
        let post = scx_make::cylinder(&at(15.0, 7.0), mm(5.0), mm(7.0), cx).unwrap();
        let body = boolean(&plate.body, &post.body, BooleanOp::Union, cx).unwrap();
        let foot = body
            .body
            .edges()
            .find(|e| {
                e.bounding_box().is_some_and(|b| {
                    b.min().z > 7.9 && b.min().x > 5.0 && b.max().x < 25.0 && b.max().z < 8.1
                })
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![foot],
            size: AskSize::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let body = scx_blend::blend(&body.body, &[ask], cx).unwrap().done.body;
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap()
            .id();
        (body, round)
    }

    /// The faces of `body` on a plane with edges at `z` alone.
    fn flat(body: &Brep, z: f64) -> FaceId {
        body.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.bounding_box()
                        .is_some_and(|b| (b.min().z - z).abs().max((b.max().z - z).abs()) < 0.1)
            })
            .unwrap()
            .id()
    }

    /// The edge between the faces `f` and `g`.
    fn between(body: &Brep, f: FaceId, g: FaceId) -> EdgeId {
        body.edges()
            .find(|e| [f, g].iter().all(|x| e.fins().any(|n| n.face == *x)))
            .unwrap()
            .id()
    }

    /// `body` with the net of its face `f` on knots whose first is one lower: the same surface,
    /// no longer clamped.
    fn unclamped(body: &Brep, f: FaceId, doc: Document) -> Brep {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{NurbsSurface, ParamAxis};
        let mut draft = body.edit();
        let rec = draft.face_mut(f).unwrap();
        let Surface::Nurbs(net) = &rec.surface else {
            panic!("no net");
        };
        let lower = |axis| {
            let kv = net.knot_vector(axis);
            let mut knots = kv.knots().to_vec();
            *knots.first_mut().unwrap() -= 1.0;
            KnotVector::new(kv.degree(), knots).unwrap()
        };
        let moved: NurbsSurface<3> = NurbsSurface::new(
            lower(ParamAxis::U),
            lower(ParamAxis::V),
            net.points().clone(),
            net.weights().cloned(),
        )
        .unwrap();
        assert!(!moved.knot_vector(ParamAxis::U).is_clamped());
        rec.surface = Surface::Nurbs(std::sync::Arc::new(moved));
        draft.finish(&doc).unwrap().0
    }

    /// A post and its foot's cone on one leaning axis are one, however far one frame has slid along
    /// it (2^30, where the rounding of the projection was more than the radius allows), also with the
    /// direction one rounding off; an axis beside it is another, near and far.
    #[test]
    fn a_post_is_told_wherever_its_frame_stands_on_the_axis() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let frame = |at: [f64; 3], s: f64| {
            let z = Vec3::new(s, s, 0.0);
            Frame::new(Point3::new(at[0], at[1], at[2]), z, Vec3::Z).unwrap()
        };
        let r = Length::from_mm(5.0);
        let far = f64::from(1 << 30);
        for s in [s, s.next_down(), s.next_up()] {
            let cone = frame([0.0; 3], s);
            for h in [0.0, 1.0, far, -far] {
                assert!(coaxial(&cone, &frame([h, h, 0.0], s), r), "{h}");
                for off in [0.001, 1.0, 5.0] {
                    assert!(!coaxial(&cone, &frame([h, h, off], s), r), "{h} {off}");
                    let across = frame([h + off, h - off, 0.0], s);
                    assert!(!coaxial(&cone, &across, r), "{h} {off}");
                }
            }
        }
        // near by, just over the tangency at the radius
        let cone = frame([0.0; 3], s);
        assert!(!coaxial(&cone, &frame([1.0, 1.0, 1e-7], s), r));
    }

    /// A foot is not told to be none by a net that is not read (its knots not clamped) nor by a rail
    /// beside a net that is not proved tangent, held as a net and beside one. A tangency left
    /// undecided, the face's own or a join's farther along, is no proof either. An edge that is
    /// sharp is, beside a net and beside a plane; and a net all of whose edges are sharp is no foot.
    #[test]
    fn an_unread_foot_is_not_a_proved_non_foot() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, foot) = boss(cx);
        assert!(told(&body, foot, cx).unwrap());
        // the foot a net, clamped as made and not
        let net = scx_bodyq::nurbs_twin_of(&body, &[foot]).unwrap().body;
        assert!(told(&net, foot, cx).unwrap());
        let loose = unclamped(&net, foot, doc);
        assert!(matches!(
            identified(&loose, foot, cx).unwrap(),
            Recognised::NotRecognised {
                why: NotAFillet::NoRails
            }
        ));
        assert!(told(&loose, foot, cx).unwrap());
        // the plate a net: the foot's rail on it, not proved, and its rim
        let top = flat(&body, 8.0);
        let side = body
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.max().x < 0.1))
            .unwrap()
            .id();
        let (rail, rim) = (between(&body, foot, top), between(&body, side, top));
        let beside = scx_bodyq::nurbs_twin_of(&body, &[top]).unwrap().body;
        let not = |why| Recognised::<()>::NotRecognised { why };
        let sharp_at = |edge| not(NotAFillet::NotTangent { edge });
        assert!(open(&beside, foot, &sharp_at(rail), cx).unwrap());
        assert!(!open(&beside, side, &sharp_at(rim), cx).unwrap());
        // between closed forms the proof is one
        assert!(!open(&body, side, &sharp_at(rim), cx).unwrap());
        assert!(!open(&body, foot, &sharp_at(rail), cx).unwrap());
        // the side a net: sharp all round
        let flat_net = scx_bodyq::nurbs_twin_of(&body, &[side]).unwrap().body;
        assert!(!told(&flat_net, side, cx).unwrap());
        for (read, want) in [
            (Recognised::Found(()), true),
            (not(NotAFillet::TangencyUndecided { edge: rail }), true),
            (
                not(NotAFillet::Unproven {
                    bound: f64::INFINITY,
                }),
                true,
            ),
            // (it has rails, and runs on tangent across them)
            (not(NotAFillet::NoRails), true),
            (not(NotAFillet::RailsOffTwoSides), false),
            (not(NotAFillet::Kind), false),
        ] {
            assert_eq!(open(&body, foot, &read, cx).unwrap(), want);
        }
    }

    /// A boss's foot round read on budgets from one unit up: a foot, or a spent budget, and
    /// never "no foot", which a tangency cut short gave.
    #[test]
    fn a_foot_read_on_a_short_budget_is_never_no_foot() {
        let (doc, stop) = (Document::default(), Stop::new());
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, round) = boss(cx);
        assert!(told(&body, round, cx).unwrap());
        let (mut spent, mut limit) = (0, 1);
        loop {
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match told(&body, round, cx) {
                Ok(true) => break,
                Err(OffsetError::Exhausted) => spent += 1,
                other => panic!("{limit}: {other:?}"),
            }
            limit += limit / 16 + 1;
        }
        assert!(spent > 0);
        let halt = Stop::new();
        halt.set();
        let (settings, mut scratch) = (Settings::new(), Scratch::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &halt, &NoTrace);
        assert!(told(&body, round, cx).is_err_and(|e| e.spent()));
    }

    /// A net side sharp all round, its rim in many pieces, is told no foot at a cost in step with the
    /// pieces: five units a piece at most. On any less than it needs it is `Exhausted`, on none too,
    /// and a stop part way along the rim is a stop. What was paid is noted in the scratch, and a
    /// second question about the face costs nothing.
    #[test]
    fn a_split_rim_is_read_once_on_the_balance() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, _) = boss(cx);
        let side = body
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.max().x < 0.1))
            .unwrap()
            .id();
        let rim = between(&body, side, flat(&body, 8.0));
        let net = scx_bodyq::nurbs_twin_of(&body, &[side]).unwrap().body;
        for parts in [64_u32, 512, 2048] {
            let mut draft = net.edit();
            let over = match net.edge(rim).unwrap().shape() {
                EdgeShape::Curve { interval, .. } => *interval,
                EdgeShape::Collapsed => panic!("a rim"),
            };
            for i in (1..parts).rev() {
                let t = over.min() + over.length() * f64::from(i) / f64::from(parts);
                draft.split_edge(rim, t).unwrap();
            }
            let split = draft.finish(&doc).unwrap().0;
            assert!(split.face(side).unwrap().uses().count() >= parts as usize);
            let split = unclamped(&split, side, doc);
            let ask = |limit: u64, halt_at: Option<u64>| {
                let settings = Settings::new().with_budget(limit);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut feet = Feet::new(&split, cx.settings.budget());
                feet.halt_at = halt_at;
                let first = feet.is_foot(side, cx);
                feet.note(cx);
                let paid = cx.scratch.charged();
                assert_eq!(feet.balance.used().min(limit), paid.min(limit));
                if first.is_ok() {
                    assert_eq!(feet.is_foot(side, cx), first);
                    feet.note(cx);
                    assert_eq!(cx.scratch.charged(), paid);
                }
                (first, paid)
            };
            let (whole, paid) = ask(u64::MAX, None);
            assert_eq!(whole, Ok(false));
            assert!(
                paid >= u64::from(parts) && paid <= 5 * u64::from(parts),
                "{parts}: {paid}"
            );
            assert_eq!(ask(paid, None), (Ok(false), paid));
            for limit in [0, 1, u64::from(parts) / 2, paid - 1] {
                assert_eq!(ask(limit, None).0, Err(OffsetError::Exhausted), "{limit}");
            }
            for at in [1, u64::from(parts) / 2, paid - 1] {
                let (told, spent) = ask(u64::MAX, Some(at));
                assert_eq!(told, Err(OffsetError::Stopped), "{at}");
                assert!(spent < paid);
            }
        }
    }

    /// A contact is one whatever holds it: a circle, an ellipse of equal radii, each
    /// whole, in part and run back, a net's arc, and a curve that wanders within its record. A meridian, an
    /// ellipse that is one, a tilted circle and a wandering curve with no record are none.
    #[test]
    fn a_rail_is_told_by_where_it_runs() {
        use scx_curve::{Circle, Curve, Ellipse, Line};
        use scx_num::frame::Sense;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (body, foot) = boss(cx);
        let torus = body.face(foot).unwrap().surface().clone();
        let zone = body.resolution().zone().mm();
        let mm = Length::from_mm;
        let at = |z: f64, n: Vec3, x: Vec3| Frame::new(Point3::new(15.0, 15.0, z), n, x).unwrap();
        let ellipse = |f: Frame, a: f64, b: f64| {
            Curve::Ellipse(Ellipse::new(f, mm(a), mm(b), Sense::Forward).unwrap())
        };
        let circle =
            |f: Frame, r: f64| Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap());
        let level = at(8.0, Vec3::Z, Vec3::X);
        let runs = |surface: &Surface, curve: Curve, (a, b): (f64, f64), record: Option<f64>| {
            let interval = Extent1d::new(a, b).unwrap();
            let shape = EdgeShape::Curve { curve, interval };
            !leaves_place(surface, &shape, zone + record.unwrap_or(0.0))
        };
        let turn = std::f64::consts::TAU;
        for curve in [
            circle(level, 6.0),
            ellipse(level, 6.0, 6.0),
            circle(level, 6.0).reversed(),
            ellipse(level, 6.0, 6.0).reversed(),
            ellipse(at(8.0, -Vec3::Z, Vec3::Y), 6.0, 6.0),
        ] {
            for over in [(0.0, turn), (0.3, 0.4), (-2.0, -0.5)] {
                assert!(runs(&torus, curve.clone(), over, None), "{curve:?}");
            }
        }
        // the same rail as a net's arc
        let foot_face = body.face(foot).unwrap();
        assert!(foot_face.uses().any(|u| runs_along(&torus, u.edge(), zone)));
        let part = Extent1d::new(0.2, 1.5).unwrap();
        let arc = circle(level, 6.0).nurbs_over(part).unwrap();
        assert!(runs(&torus, Curve::Nurbs(arc.into()), (0.2, 1.5), None));
        let wide = ellipse(level, 6.0, 6.01);
        assert!(!runs(&torus, wide.clone(), (0.0, turn), None));
        assert!(runs(&torus, wide, (0.0, turn), Some(0.01)));
        let tilted = at(8.0, Vec3::new(0.0, 0.01, 1.0), Vec3::X);
        let meridian = at(8.0, Vec3::Y, Vec3::X);
        for f in [tilted, meridian] {
            assert!(!runs(&torus, circle(f, 6.0), (0.0, turn), None));
            assert!(!runs(&torus, ellipse(f, 6.0, 6.0), (0.0, turn), None));
        }
        let post = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .surface()
            .clone();
        let up = |z: Vec3| Curve::Line(Line::new(Point3::new(20.0, 15.0, 9.0), z).unwrap());
        assert!(runs(&post, up(Vec3::Z), (0.0, 3.0), None));
        assert!(runs(&post, up(-Vec3::Z), (0.0, 3.0), None));
        assert!(!runs(
            &post,
            up(Vec3::new(0.0, 0.01, 1.0)),
            (0.0, 3.0),
            None
        ));
        assert!(!runs(&post, circle(level, 5.0), (0.0, turn), None));
    }

    /// Far out a point of a curve is rounded by more than the zone, and that shows nothing: a
    /// circle, an ellipse of equal radii and a ruling stay rails of a torus, a cone and a cylinder at
    /// 2^38, where the rounded points of the first two lie 3.7e-5 off. A curve that does wander is
    /// still excluded there, and one with no finite place is not.
    #[test]
    fn a_rail_far_out_is_not_missed() {
        use scx_curve::{Circle, Curve, Ellipse, Line};
        use scx_num::frame::Sense;
        use scx_surface::{Cone, Cylinder, Torus};
        let mm = Length::from_mm;
        for q in [1.0, 1_073_741_824.0, 274_877_906_944.0] {
            let at = |z: f64, n: Vec3| Frame::new(Point3::new(q, q, z), n, Vec3::X).unwrap();
            let torus = Torus::new(at(9.0, Vec3::Z), mm(6.0), mm(1.0), Sense::Forward).unwrap();
            let cone = Cone::new(at(8.0, Vec3::Z), mm(6.0), 0.75, Sense::Forward).unwrap();
            let post = Cylinder::new(at(9.0, Vec3::Z), mm(5.0), Sense::Forward).unwrap();
            let runs = |surface: &Surface, curve: Curve, (a, b): (f64, f64)| {
                let interval = Extent1d::new(a, b).unwrap();
                !leaves_place(surface, &EdgeShape::Curve { curve, interval }, 1e-5)
            };
            let circle = |f: Frame| Curve::Circle(Circle::new(f, mm(6.0), Sense::Forward).unwrap());
            let ellipse = |b: f64| {
                let f = at(8.0, Vec3::Z);
                Curve::Ellipse(Ellipse::new(f, mm(6.0), mm(b), Sense::Forward).unwrap())
            };
            let turn = (0.0, std::f64::consts::TAU);
            for round in [Surface::Torus(torus), Surface::Cone(cone)] {
                assert!(runs(&round, circle(at(8.0, Vec3::Z)), turn), "{q}");
                assert!(runs(&round, ellipse(6.0), turn), "{q}");
                assert!(!runs(&round, ellipse(6.01), turn), "{q}");
                let tilted = at(8.0, Vec3::new(0.0, 0.01, 1.0));
                assert!(!runs(&round, circle(tilted), turn), "{q}");
            }
            let post = Surface::Cylinder(post);
            let up =
                |z: Vec3| Curve::Line(Line::new(Point3::new(q + 3.0, q + 4.0, 9.0), z).unwrap());
            assert!(runs(&post, up(Vec3::Z), (0.0, 30.0)), "{q}");
            assert!(
                !runs(&post, up(Vec3::new(0.0, 0.01, 1.0)), (0.0, 30.0)),
                "{q}"
            );
            assert!(runs(&post, up(Vec3::X), (0.0, f64::MAX)), "{q}");
        }
    }
}
