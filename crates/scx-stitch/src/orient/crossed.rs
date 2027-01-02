// Written for solidcorex. Apache-2.0.
//! Whether the faces of a filled space cross each other (row PF6547). The sheets come as
//! separate bodies and only their rims are joined, so nothing says that two sheets on one solid
//! do not run through each other, nor that a sheet does not run into the solid it stands on: a
//! cube with a hood on its top and one from its bottom through the first would be one solid
//! counting the overlap twice, and a hood whose roof has a well down through the cube's top would
//! take the well's end out of the cube.
//!
//! So the faces are asked as they stand before the fill, those it removes among them: the
//! solid's face under a hood is what tells that the hood stays outside the solid.
//!
//! Faces of one connected set share edges, where their distance is nought, so
//! [`skin`](super::skin) cannot answer for all of them. The pairs are asked of
//! [`scx_check::faces_cross_pairs`], the full check's own test, which takes out what two faces
//! share. It proves in every mode; a pair it cannot settle leaves the space unfilled too.
//!
//! That test passes over faces that meet only on the boundary of one, and a sheet can enter the
//! solid just there: down through the edges round a face printed on the cube's top. So of a
//! sheet's face and a solid's of one set that share no edge it is asked as well whether they
//! touch where no vertex they share holds it ([`scx_check::faces_touch_pairs`], the check's test
//! of shells apart).
//!
//! Two faces that lie on each other cross by that test, and bodies made to stand against each other
//! touch. So what is found is asked again of the solids the filling would leave
//! ([`standing`](super::standing)): a crossing that is none there is passed over.
//!
//! **Closed sets.** Sheets that close on their own come as loosely ([`Build::kept_apart`]): two
//! closed sets through each other would be two solids that count the overlap twice. Their faces
//! are asked the same way, but bodies may stand against each other, and there the check finds
//! faces that cross too, two that lie on each other. What tells the two is whether the insides
//! overlap, each set taken as a solid of its own ([`scx_bodyq::contact`]). Two that overlap are
//! one in the other or through each other, and through each other is told by a face of one that
//! goes through a face of the other, or by a point on the wrong side, a vertex or one inside a face
//! that meets the other's. Two faces that lie on each other are known by the closed forms of their
//! surfaces, a net's among them ([`Met::on_one_surface`]); where that is not told, two that don't
//! stand at an angle where they meet are refused as not settled. Where nothing of that is found and the search settles nothing, two curved
//! bodies that touch, the sets are taken as they were given ([`Lies::open`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{
    BodyqError, ContactError, Interiors, PointClass, classify_point, contact, face_uv,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, Face, FaceId, RegionId, VertexId};
use scx_check::{CheckError, Finding, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;
use scx_surface::{Aim, CREASE, Short, Surface, SurfaceError, recognize, same_surface};

use super::loose::side_of;
use super::standing::Lumps;
use super::{Plan, Unit, is_sheet, lost, not_solid, paid_box, pay, pay_face, poles, unit_alone};
use crate::error::{NestingPending, SolidFault, StitchError, StitchUnsupported};
use crate::stitch::Build;

impl Build<'_> {
    // perf: the full check's crossing test on each pair of faces whose boxes meet, one of them
    // of a filled set, before the result is given, and whether a sheet's face touches a solid's
    // (row PF6547)
    /// Why the spaces of `body` may not be filled: two faces cross, or are not proved not to.
    /// `body` is the trial body, with every face the filling would remove, and `sets` are the
    /// faces of the connected sets with a space to fill. A pair is asked where one of the two is
    /// of `sets`, but for two faces one solid came with, which the stitch did not bring
    /// together. Faces that lie on each other over an area cross; in a line or a point they only
    /// touch, which is not settled between a sheet and a solid of `sets` where no edge or vertex
    /// they share holds it. Neither is a fault where `lumps` prove that the one only stands against
    /// the other.
    pub(super) fn crossed(
        &self,
        body: &Brep,
        sets: &BTreeSet<FaceId>,
        lumps: &mut Lumps<'_>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<StitchError>, StitchError> {
        let mut pairs = [BTreeSet::new(), BTreeSet::new()];
        for &a in sets {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = f.bounding_box().ok_or_else(|| self.face_query(a))?;
            let sheet = is_sheet(&self.draft, a)?;
            let own = (!sheet).then(|| self.name_face(a).0);
            for b in body.faces_meeting(bx).map(Face::id) {
                budget.charge(1)?;
                if a == b {
                    continue;
                }
                let other = is_sheet(&self.draft, b)?;
                if own.is_some_and(|own| own == self.name_face(b).0) && !other {
                    continue;
                }
                let [cross, touch] = &mut pairs;
                let asked = if sheet != other && sets.contains(&b) {
                    touch
                } else {
                    cross
                };
                asked.insert((a.min(b), a.max(b)));
            }
        }
        let [cross, touch] = pairs.map(|p| p.into_iter().collect::<Vec<_>>());
        let zone = cx.doc.resolution().zone();
        let mut met = answers(
            scx_check::faces_cross_pairs(body, &cross, budget, cx.stop),
            zone,
            budget.limit(),
        )?;
        let touch = scx_check::faces_touch_pairs(body, &touch, budget, cx.stop);
        met.extend(answers(touch, zone, budget.limit())?);
        // a crossing first, then what touches, then what is not settled
        met.sort_by_key(|m| (m.how, m.a, m.b));
        for m in &met {
            if lumps.stand_apart(m.a, m.b, cx, budget)? || lumps.ends_on(m, budget, cx.stop)? {
                continue;
            }
            // the sheet's face of the two, for the solid's stood before it
            let at = if is_sheet(&self.draft, m.a)? {
                m.a
            } else {
                m.b
            };
            return Ok(Some(self.at_fault(at, m.how)));
        }
        Ok(None)
    }

    /// The face `f` where two cross, or where it is not settled that they do not.
    pub(super) fn at_fault(&self, f: FaceId, how: How) -> StitchError {
        let (operand, face) = self.name_face(f);
        let at = Entity::Face(face);
        if how == How::Cross {
            return not_solid(operand, at, SolidFault::Crossing);
        }
        StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            at,
            why: NestingPending::Touching,
        })
    }

    // perf: the full check's crossing test on each pair of faces of two closed sets whose boxes
    // meet, before the result is given; and where one pair meets, one contact search of the two
    // sets (issue 1059)
    /// How the `units` that meet lie against each other, lesser first. `body` is the trial body the
    /// units are of, `plan` tells their sides, and `boxes` hold them.
    ///
    /// Two sets whose faces meet nowhere are in neither list: which lies in which is still to be
    /// told, by one point of each.
    ///
    /// # Errors
    ///
    /// [`SolidFault::Crossing`] where two run through each other, and
    /// [`NestingPending::Touching`] where two faces are not proved not to cross.
    pub(super) fn kept_apart(
        &self,
        body: &Brep,
        (units, boxes): (&[Unit], &[Extent3d]),
        plan: &Plan,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Lies, StitchError> {
        let mut lies = Lies::default();
        // Only the faces of sets whose boxes meet are looked at.
        let mut near: BTreeSet<usize> = BTreeSet::new();
        for (i, j) in BoxTree::new(boxes).self_pairs(0.0) {
            pay(1, budget, cx.stop)?;
            near.extend([i, j]);
        }
        let mut of: BTreeMap<FaceId, usize> = BTreeMap::new();
        for &k in &near {
            let u = units.get(k).ok_or_else(lost)?;
            pay(u.faces.len(), budget, cx.stop)?;
            of.extend(u.faces.iter().map(|&(f, _)| (f, k)));
        }
        // The first question of the faces that meet a box reads the boxes of the whole body.
        let mut read = FaceBoxes::default();
        if !of.is_empty() {
            for f in body.faces() {
                read.of(f, budget, cx.stop)?;
            }
        }
        let mut pairs = Vec::new();
        for (&a, &i) in &of {
            let f = body.face(a).ok_or_else(lost)?;
            let bx = read.of(f, budget, cx.stop)?;
            let bx = bx.ok_or_else(|| self.face_query(a))?;
            for b in body.faces_meeting(bx).map(Face::id) {
                budget.charge(1)?;
                if a < b && of.get(&b).is_some_and(|&j| i != j) {
                    pairs.push((a, b));
                }
            }
        }
        // Each two sets that meet, by the faces that do.
        let mut sets: BTreeMap<(usize, usize), Vec<Met>> = BTreeMap::new();
        let zone = cx.doc.resolution().zone();
        let touch = scx_check::faces_touch_pairs(body, &pairs, budget, cx.stop);
        for m in answers(touch, zone, budget.limit())? {
            let [Some(&i), Some(&j)] = [m.a, m.b].map(|f| of.get(&f)) else {
                return Err(lost());
            };
            sets.entry((i.min(j), i.max(j))).or_default().push(m);
        }
        // The last set each is asked with: its copy goes there, so that no more are held than meet
        // sets still to ask.
        let mut last: BTreeMap<usize, usize> = BTreeMap::new();
        for (at, &(i, j)) in sets.keys().enumerate() {
            pay(1, budget, cx.stop)?;
            last.extend([(i, at), (j, at)]);
        }
        let mut alone: BTreeMap<usize, (Brep, RegionId)> = BTreeMap::new();
        for (at, (&(i, j), met)) in sets.iter().enumerate() {
            cx.stop.check()?;
            for k in [i, j] {
                if let Entry::Vacant(at) = alone.entry(k) {
                    let doc = *cx.doc;
                    at.insert(unit_alone(body, units, k, plan, doc, budget, cx.stop)?);
                }
            }
            let (Some(one), Some(other)) = (alone.get(&i), alone.get(&j)) else {
                return Err(lost());
            };
            let Insides { clear, told } = insides(&one.0, &other.0, zone, budget, cx.stop)?;
            if clear {
                // which lies in which is still to be told
            } else if told == Interiors::Disjoint {
                lies.apart.insert((i, j));
            } else if self.one_in_other(
                body,
                units,
                [(i, one), (j, other)],
                (met, told, &mut read),
                cx,
                budget,
            )? {
                pay(met.len(), budget, cx.stop)?;
                lies.nested.insert((i, j), at_touch(met)?);
            } else {
                pay(met.len(), budget, cx.stop)?;
                lies.open.insert((i, j), at_touch(met)?);
            }
            for k in [i, j] {
                if last.get(&k) == Some(&at) {
                    alone.remove(&k);
                }
            }
        }
        Ok(lies)
    }

    /// Whether, of two sets that meet and are not proved to stand apart, the insides overlap, so that
    /// one has to be in the other; else nothing tells. `met` are their faces that meet, `told` what
    /// the search found of their insides.
    ///
    /// # Errors
    ///
    /// As [`Build::kept_apart`].
    fn one_in_other(
        &self,
        body: &Brep,
        units: &[Unit],
        [(i, one), (j, other)]: [(usize, &(Brep, RegionId)); 2],
        (met, told, read): (&[Met], Interiors, &mut FaceBoxes),
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, StitchError> {
        // A face that lies on the other's, from inside, is one surface with it; any other that goes
        // into both goes through. Where it is not told whether two are one surface, they go through
        // each other if they stand at an angle where they meet; if not, that is not settled.
        let mut through = None;
        let mut open = None;
        for m in met {
            pay(1, budget, cx.stop)?;
            if m.how == How::Touch || (through.is_some() && open.is_some()) {
                continue;
            }
            let known = match (m.how, m.on_one_surface(body, read, budget, cx.stop)?) {
                (_, Some(true)) => continue,
                (How::Cross, Some(false)) => &mut through,
                (How::Cross, None) if m.lean(body, budget, cx.stop)? => &mut through,
                _ => &mut open,
            };
            known.get_or_insert(m);
        }
        let mut overlap = told == Interiors::Overlap;
        // Through each other along edges alone, no two faces cross. A set with a point in the other
        // and one past it goes through it, and so do two that each have a point in the other; and
        // where the insides overlap, two that each have a point past the other.
        if through.is_none() {
            let (Some(u), Some(v)) = (units.get(i), units.get(j)) else {
                return Err(lost());
            };
            let at = |of: &Unit| -> BTreeSet<FaceId> {
                let own = |f: &FaceId| of.faces.binary_search_by_key(f, |s| s.0).is_ok();
                met.iter().flat_map(|m| [m.a, m.b]).filter(own).collect()
            };
            pay(met.len(), budget, cx.stop)?;
            let [u_in, u_past] = sides(other, body, (u, &at(u)), budget, cx.stop)?;
            let [v_in, v_past] = sides(one, body, (v, &at(v)), budget, cx.stop)?;
            overlap |= u_in || v_in;
            if (u_in && (u_past || v_in)) || (v_in && v_past) || (overlap && u_past && v_past) {
                through = met.first();
            }
        }
        if let Some(m) = through {
            return Err(self.at_fault(m.a, How::Cross));
        }
        if let Some(m) = open {
            return Err(self.at_fault(m.a, How::Open));
        }
        Ok(overlap)
    }
}

/// The two faces that tell where the sets of `met` touch: two that lie on each other before two that
/// touch in a line or a point.
fn at_touch(met: &[Met]) -> Result<[FaceId; 2], StitchError> {
    let m = met.iter().min_by_key(|m| (m.how, m.a, m.b));
    m.map(|m| [m.a, m.b]).ok_or_else(lost)
}

/// How the closed sets that meet lie against each other, each two with the lesser first.
#[derive(Default)]
pub(super) struct Lies {
    /// Proved to stand against each other at most, neither in the other.
    pub(super) apart: BTreeSet<(usize, usize)>,
    /// Their insides overlap and nothing shows them to run through each other: one has to be in the
    /// other. With two faces where they touch.
    pub(super) nested: BTreeMap<(usize, usize), [FaceId; 2]>,
    /// Neither: they touch, and nothing found of either is in the other. With two faces where they
    /// touch.
    pub(super) open: BTreeMap<(usize, usize), [FaceId; 2]>,
}

impl Lies {
    /// Two faces where the sets `i` and `j` touch, unless they are proved to stand apart or their
    /// faces are clear of each other.
    pub(super) fn touch(&self, i: usize, j: usize) -> Option<[FaceId; 2]> {
        let two = (i.min(j), i.max(j));
        self.nested
            .get(&two)
            .or_else(|| self.open.get(&two))
            .copied()
    }
}

/// How two solids lie against each other.
pub(super) struct Insides {
    /// Whether their faces are proved clear of each other. That says nothing of the insides: one
    /// solid may lie in the other.
    pub(super) clear: bool,
    /// Whether the insides overlap.
    pub(super) told: Interiors,
}

/// How `a` and `b` lie against each other; [`Interiors::Undecided`] too where the search ends
/// without an answer.
pub(super) fn insides(
    a: &Brep,
    b: &Brep,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Insides, StitchError> {
    let short = |e: &ContactError| match *e {
        ContactError::Short {
            why: Short::Stopped,
            ..
        }
        | ContactError::Query(BodyqError::Cancelled) => Some(StitchError::Cancelled),
        ContactError::Short {
            why: Short::Exhausted(x),
            ..
        } => Some(StitchError::Exhausted { limit: x.limit }),
        ContactError::Query(BodyqError::Exhausted { limit }) => {
            Some(StitchError::Exhausted { limit })
        }
        _ => None,
    };
    match contact(a, b, Aim::near(zone.mm()), budget, stop) {
        Ok(c) => Ok(Insides {
            clear: c.closest.gap.exceeds(zone.mm()) == Some(true),
            told: c.interiors,
        }),
        Err(e) => short(&e).map_or(
            Ok(Insides {
                clear: false,
                told: Interiors::Undecided,
            }),
            Err,
        ),
    }
}

/// Whether a point of `u` is proved in the solid `alone`, and whether one is proved past it: of its
/// vertices, and one inside each of its faces `at` that meet the other's. A round set has few
/// vertices, and may have them all on one side of a solid it goes through. One on the solid's faces,
/// or not told, says neither.
fn sides(
    (alone, region): &(Brep, RegionId),
    body: &Brep,
    (u, at): (&Unit, &BTreeSet<FaceId>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 2], StitchError> {
    let [mut within, mut past] = [false; 2];
    let mut tell = |side: Result<Option<bool>, BodyqError>| match side {
        Ok(Some(is)) => {
            within |= is;
            past |= !is;
            Ok(within && past)
        }
        Err(BodyqError::Exhausted { limit }) => Err(StitchError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(StitchError::Cancelled),
        Ok(None) | Err(_) => Ok(false),
    };
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    for &(f, _) in &u.faces {
        for use_ in body.face(f).ok_or_else(lost)?.uses() {
            for v in use_.edge().ends() {
                pay(1, budget, stop)?;
                if seen.insert(v) && tell(side_of(alone, *region, body, v, budget, stop))? {
                    return Ok([true; 2]);
                }
            }
        }
    }
    for &f in at {
        let face = body.face(f).ok_or_else(lost)?;
        // the scan reads the outline at every line of its grid
        pay_face(face.record(), budget, stop)?;
        let Some(p) = face.inner_point() else {
            continue;
        };
        let side = match classify_point(alone, p, budget, stop) {
            Ok(PointClass::In(r)) => Ok(Some(r == *region)),
            Ok(_) => Ok(None),
            Err(e) => Err(e),
        };
        if tell(side)? {
            return Ok([true; 2]);
        }
    }
    Ok([within, past])
}

/// A surface with a closed form, and how far from it the face's own may lie.
type Plain = (Surface, Length);

/// The boxes of a body's faces, each paid for and read once: a face's box is grown by the records of
/// its whole outline, which is read again whenever it is asked. With them the closed forms the nets
/// of its faces are.
#[derive(Default)]
pub(super) struct FaceBoxes {
    boxes: BTreeMap<FaceId, Option<Extent3d>>,
    plain: BTreeMap<FaceId, Option<Plain>>,
}

impl FaceBoxes {
    /// The box of `f`, always of one body.
    pub(super) fn of(
        &mut self,
        f: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent3d>, StitchError> {
        pay(1, budget, stop)?;
        if let Some(&bx) = self.boxes.get(&f.id()) {
            return Ok(bx);
        }
        let bx = paid_box(f, budget, stop)?;
        self.boxes.insert(f.id(), bx);
        Ok(bx)
    }

    // perf: each net of a pair that meets is read for its closed form once (issue 3991)
    /// The closed form of `f`'s surface where the face lies: its own, or the one its net is proved to
    /// lie within the zone of. `None` where there is none.
    fn plain(
        &mut self,
        body: &Brep,
        f: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Plain>, StitchError> {
        pay(1, budget, stop)?;
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            return Ok(Some((f.surface().clone(), Length::ZERO)));
        }
        if let Some(known) = self.plain.get(&f.id()) {
            return Ok(known.clone());
        }
        pay_face(f.record(), budget, stop)?;
        let within = Accuracy::new(body.resolution().zone());
        let read = match f.uv_box().zip(within) {
            Some((uv, within)) => match recognize(f.surface(), &uv, within, budget, stop) {
                Ok(r) => r.map(|r| (r.surface, r.deviation)),
                Err(SurfaceError::Exhausted(x)) => {
                    return Err(StitchError::Exhausted { limit: x.limit });
                }
                Err(SurfaceError::Stopped) => return Err(StitchError::Cancelled),
                Err(_) => None,
            },
            None => None,
        };
        self.plain.insert(f.id(), read.clone());
        Ok(read)
    }
}

/// How two faces meet.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum How {
    /// Into both, or on each other.
    Cross,
    /// On the boundary of one, or in a tangent curve or a point.
    Touch,
    /// Not settled.
    Open,
}

/// Two faces that meet, the lower first, and the allowance they were asked to.
pub(super) struct Met {
    pub(super) a: FaceId,
    pub(super) b: FaceId,
    pub(super) how: How,
    pub(super) allowed: Length,
    /// A point of the crossing.
    at: Option<Point3>,
}

impl Met {
    /// Whether the two lie on one surface where both are, within the allowance, by the closed forms
    /// their surfaces have; the same whichever is `a`. `None` where that is not told: a net or a
    /// swept surface that has none, or two that differ by about as much as they are known to.
    pub(super) fn on_one_surface(
        &self,
        body: &Brep,
        read: &mut FaceBoxes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, StitchError> {
        let [Some(a), Some(b)] = [self.a, self.b].map(|f| body.face(f)) else {
            return Err(lost());
        };
        let [at, bt] = [read.of(a, budget, stop)?, read.of(b, budget, stop)?];
        let (Some(at), Some(bt)) = (at, bt) else {
            return Err(lost());
        };
        // two nets are compared point by point
        pay(poles(a.surface()).min(poles(b.surface())), budget, stop)?;
        if a.surface() == b.surface() {
            return Ok(Some(true));
        }
        let [Some((one, da)), Some((other, db))] = [
            read.plain(body, a, budget, stop)?,
            read.plain(body, b, budget, stop)?,
        ] else {
            return Ok(None);
        };
        let over = at.intersect(bt).unwrap_or(at);
        let same = |mm: f64| {
            Resolution::new(Length::from_mm(mm)).map(|within| {
                same_surface(&one, &other, &over, within)
                    || same_surface(&other, &one, &over, within)
            })
        };
        let (allowed, off) = (self.allowed.mm(), da.mm() + db.mm());
        // two swept records may be one surface written in two ways
        let swept = [&one, &other]
            .iter()
            .any(|s| matches!(s, Surface::Procedural(_)));
        Ok(match (same(allowed - off), same(allowed + off)) {
            (Some(true), _) => Some(true),
            (_, Some(false)) if !swept => Some(false),
            _ => None,
        })
    }

    /// Whether the surfaces of two that cross stand at an angle ([`CREASE`]) at the point of the
    /// crossing that was found; not where one has no foot or no normal there.
    fn lean(&self, body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, StitchError> {
        let Some(p) = self.at else {
            return Ok(false);
        };
        let mut normals = [None; 2];
        for (n, f) in normals.iter_mut().zip([self.a, self.b]) {
            let face = body.face(f).ok_or_else(lost)?;
            pay_face(face.record(), budget, stop)?;
            *n = match face_uv(body, f, p, budget, stop) {
                Ok(uv) => face.surface().normal(uv.uv, [Approach::Above; 2]),
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(StitchError::Exhausted { limit });
                }
                Err(BodyqError::Cancelled) => return Err(StitchError::Cancelled),
                Err(_) => None,
            };
        }
        let [Some(n), Some(m)] = normals.map(|n| n.map(UnitVec3::as_vec)) else {
            return Ok(false);
        };
        Ok(n.cross(m).length() > CREASE)
    }
}

/// What the pairs' tests answer, the found first: `zone` is the allowance of what they leave open.
/// Where no two cross and a pair was left open for want of budget, the budget's `limit` ran out.
fn answers(
    answer: Result<(Vec<Finding>, Vec<Undecided>), CheckError>,
    zone: Length,
    limit: u64,
) -> Result<Vec<Met>, StitchError> {
    let (found, open) = answer.map_err(|e| match e {
        CheckError::Exhausted { limit } => StitchError::Exhausted { limit },
        CheckError::Cancelled => StitchError::Cancelled,
        _ => lost(),
    })?;
    let crossed = found
        .iter()
        .any(|f| matches!(f, Finding::FacesCross { .. }));
    if !crossed && open.iter().any(Undecided::ran_short) {
        return Err(StitchError::Exhausted { limit });
    }
    let found = found.iter().map(|f| match *f {
        Finding::FacesCross {
            a,
            b,
            allowed,
            witness,
            ..
        } => Some((a, b, How::Cross, allowed, Some(witness))),
        Finding::ShellsTouch { a, b, allowed, .. } => Some((a, b, How::Touch, allowed, None)),
        _ => None,
    });
    let open = open.iter().map(|u| match *u {
        Undecided::FacesCross { a, b, .. }
        | Undecided::SsiRefused { a, b, .. }
        | Undecided::FacesTangent { a, b, .. }
        | Undecided::ShellsTouch { a, b, .. } => Some((a, b, How::Open, zone, None)),
        _ => None,
    });
    found
        .chain(open)
        .map(|m| {
            // the pairs' tests leave nothing else
            let (a, b, how, allowed, at) = m.ok_or_else(lost)?;
            Ok(Met {
                a,
                b,
                how,
                allowed,
                at,
            })
        })
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_bodyq::nurbs_twin;
    use scx_brep::{Document, compound};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made::block;

    use super::*;

    /// Two blocks that touch along a wall are apart, one in the other is not though their faces are
    /// clear, and a search that ends for lack of work says that and nothing of the two.
    #[test]
    fn a_search_cut_short_is_no_answer() {
        let doc = Document::default();
        let zone = doc.resolution().zone();
        let made = |o: [f64; 3], size: f64| {
            let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
            block(&f, [Length::from_mm(size); 3], &doc).unwrap().body
        };
        let big = made([0.0; 3], 10.0);
        for (o, clear, told) in [
            ([10.0, 3.0, 4.0], false, Interiors::Disjoint),
            ([3.0; 3], true, Interiors::Overlap),
            ([20.0, 3.0, 4.0], true, Interiors::Disjoint),
        ] {
            let small = made(o, 3.0);
            for [a, b] in [[&big, &small], [&small, &big]] {
                let ask = |limit: u64| {
                    let mut budget = Budget::new(limit);
                    let got = insides(a, b, zone, &mut budget, &Stop::new());
                    (got, budget.used())
                };
                let (got, work) = ask(u64::MAX);
                let got = got.unwrap();
                assert_eq!((got.clear, got.told), (clear, told), "{o:?}");
                for limit in 0..work {
                    let got = ask(limit).0;
                    assert!(
                        matches!(got, Err(StitchError::Exhausted { limit: l }) if l == limit),
                        "{o:?}, {limit} of {work}"
                    );
                }
            }
        }
    }

    /// Of two blocks of nets that touch the planes of the nets are paid for before they are read, and a
    /// stop is seen among them.
    #[test]
    fn a_search_of_nets_cut_short_is_no_answer() {
        let doc = Document::default();
        let zone = doc.resolution().zone();
        let [big, small] = [([0.0; 3], 10.0), ([3.0, 3.0, 10.0], 3.0)].map(|(o, size)| {
            let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
            let made = block(&f, [Length::from_mm(size); 3], &doc).unwrap().body;
            nurbs_twin(&made, &[]).unwrap().body
        });
        for [a, b] in [[&big, &small], [&small, &big]] {
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = insides(a, b, zone, &mut budget, stop);
                (got, budget.used())
            };
            let (got, work) = ask(u64::MAX, &Stop::new());
            assert_eq!(got.unwrap().told, Interiors::Disjoint);
            assert!(ask(work, &Stop::new()).0.is_ok());
            // the planes are read last
            for limit in [0, work / 2].into_iter().chain(work - 60..work) {
                let got = ask(limit, &Stop::new()).0;
                assert!(matches!(got, Err(StitchError::Exhausted { limit: l }) if l == limit));
            }
            let stop = Stop::new();
            stop.set();
            let got = ask(u64::MAX, &stop).0;
            assert!(matches!(got, Err(StitchError::Cancelled)));
        }
    }

    /// Whether two faces lie on one surface is told of nets as of planes, the same from both sides,
    /// and is paid for before it is read: a unit short, with nothing, and stopped, it says so.
    #[test]
    fn one_surface_is_told_of_nets_and_paid_for() {
        let doc = Document::default();
        let made = |z: f64, h: f64| {
            let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let size = [10.0, 10.0, h].map(Length::from_mm);
            block(&f, size, &doc).unwrap().body
        };
        let zone = doc.resolution().zone();
        for (off, want) in [
            (0.0, Some(true)),
            (0.5, Some(true)),
            (3.0, Some(false)),
            (-3.0, Some(false)),
        ] {
            let both = [made(0.0, 10.0), made(10.0 + off * zone.mm(), 5.0)];
            let nets = both.each_ref().map(|b| nurbs_twin(b, &[]).unwrap().body);
            for bodies in [&both, &nets] {
                let bodies: Vec<&Brep> = bodies.iter().collect();
                let body = compound(&bodies, &doc).unwrap().0;
                // the top of the lower and the bottom of the upper
                let at = |z: f64| {
                    let flat = |f: &Face<'_>| {
                        let b = f.bounding_box().unwrap();
                        (b.min().z - z).abs() < 0.1 && (b.max().z - z).abs() < 0.1
                    };
                    body.faces().filter(flat).map(Face::id).collect::<Vec<_>>()
                };
                let [f, g] = at(10.0)[..] else {
                    panic!("two faces at the height the boxes meet at")
                };
                for (a, b) in [(f, g), (g, f)] {
                    let met = Met {
                        a,
                        b,
                        how: How::Cross,
                        allowed: zone,
                        at: None,
                    };
                    let ask = |limit: u64, stopped: bool| {
                        let (mut budget, stop) = (Budget::new(limit), Stop::new());
                        if stopped {
                            stop.set();
                        }
                        let mut read = FaceBoxes::default();
                        let got = met.on_one_surface(&body, &mut read, &mut budget, &stop);
                        (got, budget.used())
                    };
                    let (got, work) = ask(u64::MAX, false);
                    assert_eq!(got.unwrap(), want, "{off}");
                    assert_eq!(ask(work, false).0.unwrap(), want, "{off}");
                    for limit in [0, work / 2, work - 1] {
                        assert!(matches!(
                            ask(limit, false).0,
                            Err(StitchError::Exhausted { .. })
                        ));
                    }
                    assert!(matches!(ask(u64::MAX, true).0, Err(StitchError::Cancelled)));
                }
            }
        }
    }
}
