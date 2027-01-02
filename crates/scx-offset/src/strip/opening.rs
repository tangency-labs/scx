// Written for solidcorex. Apache-2.0.
//! A flat strip between an open face and a wall, which the wall's inset runs backwards (the pin's
//! `eliminated_strip::beside_opening`, solidcraft#37821, pin #37840; row `PF8954`).
//!
//! **The event.** A plane strip P has a reflex edge with a face N2 left open, which stays where it
//! is, and a convex edge with a wall N1. In the section across it, `L` wide, `n`, `n1` and `n2` the
//! outward normals, the width of P' from N1' to N2 is, where the three planes run along one direction,
//! `L - d (n.n2 / |n x n2| + |n x n1| / (1 + n.n1))`. Planes that part by up to the zone are read
//! section by section ([`Lines`], [`closing`]). Below zero P' runs backwards: it meets the open
//! plane past N1', and the cavity made with it cuts into the wall of N1 there, thinner than asked.
//!
//! **What is made.** P is left out and N1' ends on N2, where that line is on the open face
//! ([`Station::meets_open`]). Where it is not, no wall of that thickness ends the cavity there and the
//! shell is refused, naming the strip and the largest wall
//! ([`OffsetError::FaceCloses`]). Where the cavity stops before N1' anyway
//! ([`Station::stops_before`]) P' is no part of it and nothing is said.
//!
//! **A lip.** The width says where P' first closes, not that nothing else can stand there. Where N1'
//! does not cross N2 anywhere between P' and the far end of the cavity along N2, the two keep one
//! order over all of the section: N2 bounds the cavity there, and P' runs from it back to N1' as
//! the lip's top, turned over. That shell is whole and is left alone ([`Station::stays_beside`]). It is
//! read from the finite section, not from the angle between N1 and N2: the two may be parallel, or
//! cross far past the body on either side. The wall N1 is thinner than asked beside that lip. The shell
//! makes it whole up to P afterwards ([`crate::ledge`]), and says where one is thinner all the same ([`thin_lips`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Mm, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin;
use scx_num::interval::Ivl;
use scx_num::predicates::orient3d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{TANGENT_ANGLE, neighbour, one_sided, rails};
use crate::between::read as pay;
use crate::error::OffsetError;
use crate::extinct::{Halfspace, plane_of};

/// The strips of `body` beside the open faces `opened` that an inward wall `d` leaves out (module
/// docs), each with where it closes: the refusal where the body does not close without it.
///
/// # Errors
///
/// [`OffsetError::FaceCloses`]; [`OffsetError::Stopped`], asked at every face.
pub(crate) fn eliminated(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    d: f64,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Closes>, OffsetError> {
    let mut out = BTreeMap::new();
    if opened.is_empty() {
        return Ok(out);
    }
    let read = Read::new(body, opened, d);
    for &p in &read.moved {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        match read.strip(p) {
            Some(Beside::Mated(closes)) => {
                out.insert(p, closes);
            }
            Some(Beside::Closes(closes)) => return Err(closes.refusal(p)),
            None => {}
        }
    }
    Ok(out)
}

/// Where a strip's inset closes: its neighbours, and the largest wall that leaves the strip a width,
/// `deep / rate` of its [`Lines`] at the end where that is less (`0.25 / (1 + s)` for a lip 0.25 wide under an opening of slope `s`). That is the
/// strip's own limit: another face of the body may stop a shell at a thinner wall, and past it, where the
/// topology has changed, a thicker one may stand.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Closes {
    beside: [FaceId; 2],
    largest: f64,
    /// The line where the planes of the two neighbours meet, a point of it and the outward normals
    /// of the two: the body's edge there once the strip is deleted. `None` where they are parallel.
    meet: Option<(Point3, [Vec3; 2])>,
}

impl Closes {
    /// The shell refused for the strip `face`.
    pub(crate) const fn refusal(self, face: FaceId) -> OffsetError {
        OffsetError::FaceCloses {
            face,
            beside: self.beside,
            largest: Length::from_mm(self.largest),
        }
    }
}

/// The error `e` of the deletion of `strips` from the cavity's source (with other faces where
/// `others`), as the shell's: where it is that a gap does not close, and the gap is that of one
/// strip alone, no shell of this wall is made there and the refusal is that strip's. Every other error is
/// returned as it is: a stop, work run out, a defect, a gap of another face, and one that may
/// be any of several strips'.
pub(crate) fn of_deletion(
    e: LocalError,
    body: &Brep,
    strips: &BTreeMap<FaceId, Closes>,
    others: bool,
) -> OffsetError {
    let LocalError::Refused(LocalRefusal::Delete(why)) = &e else {
        return OffsetError::Local(e);
    };
    let one = match why {
        // the gap's own faces are named
        DeleteRefusal::GapDoesNotClose { faces, .. } => match faces.as_slice() {
            [f] => strips.get_key_value(f),
            _ => None,
        },
        // the face in the way is named, not the gap: it is the only strip's, or that of the
        // only one whose patch is not known to keep clear of that face
        DeleteRefusal::PatchIntersectsFace { face } | DeleteRefusal::PatchEnclosesFace { face }
            if !others =>
        {
            let mut those = strips
                .iter()
                .filter(|(f, c)| strips.len() == 1 || !clear_of(body, **f, c, *face));
            those.next().filter(|_| those.next().is_none())
        }
        _ => None,
    };
    match one {
        Some((&strip, closes)) => closes.refusal(strip),
        None => OffsetError::Local(e),
    }
}

/// Whether all of the patch that closes the gap of `strip` lies inside the plane face `struck`,
/// clear of it. The patch lies between the strip and the line where its neighbours meet, so it does where the
/// strip's vertices and the whole of that line do. A line that the plane is tilted along leaves it
/// somewhere, however far inside one point of it is, so nothing is known unless the three stored
/// normals are coplanar exactly. The rounded normals of a turned body may not be.
fn clear_of(body: &Brep, strip: FaceId, closes: &Closes, struck: FaceId) -> bool {
    let (Some(plane), Some((at, [n1, n2])), Some(face)) =
        (plane_of(body, struck), closes.meet, body.face(strip))
    else {
        return false;
    };
    let tol = body.resolution().zone().mm();
    let inside = |q: Point3| plane.outward.dot(q - plane.origin) < -tol;
    let [a, b, c] = [plane.outward, n1, n2].map(Vec3::to_point);
    orient3d(a, b, c, Point3::ORIGIN).is_eq()
        && inside(at)
        && face.uses().all(|u| inside(u.start().point()))
}

/// The lips of `body` beside the open faces `opened` where its shell `made`, `d` thick, has a wall
/// thinner than asked, each said ([`WarningKind::ThinBesideOpening`]).
///
/// The cavity ends on the open plane carried down past the lip's top P to P', from the edge of P and N2 to
/// the line of P' and N2. The wall N1 is as thick there as those two lines are deep inside N1, the
/// lesser of the two since the plane between them is flat. It is thinner than `d` where the inset of N1
/// does not end on the opening within the cavity, whatever the lean, where the opening leans over
/// a lip that is itself thinner, and square to a chamfer between P and the side, whose own inset
/// is gone. Which shape was built is read from `made`, not from the rule that made it: the
/// line of P' and N2 is on its boundary where the lip was kept, and in its material where the wall was carried
/// up to the opening. Where another wall ends the cavity short of that line, it still ends on the open plane before
/// it, and the wall is read there ([`Read::short_of_low`]). Within a zone of the lean at which the inset of N1 meets the opening just at the
/// cavity's far end, either may stand; each is said or not as it was built.
///
/// The walls `whole`, each by its strip and its side, are known to be all there and are not read.
///
/// A net is read where the shell read it as its plane (the `body` given here); one it did not read
/// names no lip. The shell of such a lip is refused then.
///
/// The strip's edges and the third plane may part by a zone over their length ([`Lines`]). The figures are
/// those of the end where the wall is thinnest. Where no search tells whether the lip is in
/// `made`, the plan speaks for it ([`Read::strip`]), and the thickness is left open. That is for a search that can't
/// tell: one that `budget` ends is no answer, and every look at a face is paid out of it.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`], asked at every face.
pub(crate) fn thin_lips(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    whole: &BTreeSet<[FaceId; 2]>,
    d: f64,
    made: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Warning>, OffsetError> {
    let mut said = Vec::new();
    if opened.is_empty() {
        return Ok(said);
    }
    pay(budget, body.faces().len(), stop)?;
    let read = Read::new(body, opened, d);
    // one list for all the lips of the shell
    let mut on = Flats {
        faces: None,
        budget,
    };
    // perf: one more pass over the faces of an open shell; the closest points only at a thin lip, one
    // of the shell made (three where its cavity does not come to the first) and one or two of the wall; up to eight more
    // for each flat of the shell in the open plane there
    for &p in &read.moved {
        pay(on.budget, 1, stop)?;
        for section in read.sections(p) {
            if whole.contains(&[p, section.wall]) {
                continue;
            }
            if let Some((thinnest, largest)) = read.thin(p, &section, made, &mut on, stop)? {
                said.push(Warning {
                    entity: Entity::Face(p),
                    kind: WarningKind::ThinBesideOpening {
                        thinnest: thinnest.map(Mm::new),
                        largest: Mm::new(largest),
                    },
                });
            }
        }
    }
    Ok(said)
}

/// What the inset makes of a strip that it runs backwards.
enum Beside {
    /// The wall beside it ends on the open face, where the body closes without the strip.
    Mated(Closes),
    /// No such shape.
    Closes(Closes),
}

/// What one section across a strip says of it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// Its inset has a width, or is a lip's top turned over: nothing is left out.
    Stands,
    /// The cavity stops before the wall's inset.
    Stops,
    /// The wall's inset ends on the open face.
    Mated,
    /// It ends nowhere on it.
    Closes,
}

/// The planes of a strip beside an opening, and the length its two edges take up together.
///
/// The three planes run along one direction to the zone only, so a line of two of them moves against
/// the third along the strip. It is linear in the station, so what holds at both ends holds all the way.
/// Nothing is read past those edges: how far the planes part grows with the way there, and a reading
/// at the point nearest the origin would depend on where the body stands.
#[derive(Clone, Copy)]
struct Lines {
    /// P, N1 and N2.
    planes: [Halfspace; 3],
    /// A point near the line of P and N2, from which stations are counted.
    from: Point3,
    /// The unit direction of that line.
    along: Vec3,
    /// The stations of the first and the last end of the strip's two edges.
    ends: [f64; 2],
    /// How fast the strip's edge with the open plane comes up to the inset of N1: the depth between
    /// them at any station is `deep` less `rate` times the wall. 0 where the strip never closes, or
    /// where the stored normals do not show that it does ([`closing`]).
    rate: f64,
}

impl Lines {
    /// The strip of `planes` (P, N1 and N2), its edge with N1 between the points `wall` and that
    /// with N2 between `open`. `None` where the planes part by more than the zone over that
    /// length, and unless N1's edge is outside N2 (a reflex corner there) and N2's inside
    /// N1 (a convex one) at both ends.
    fn read(
        planes: [Halfspace; 3],
        wall: [Point3; 2],
        open: [Point3; 2],
        tol: f64,
    ) -> Option<Self> {
        let [strip, n1, n2] = planes;
        let parallel = sin(TANGENT_ANGLE);
        let s1 = strip.outward.cross(n1.outward).length();
        let along = strip.outward.cross(n2.outward);
        let s2 = along.length();
        let c1 = strip.outward.dot(n1.outward);
        if s1 <= parallel || s2 <= parallel || 1.0 + c1 <= parallel {
            return None;
        }
        let along = along * (1.0 / s2);
        let [from, _] = open;
        let ends = [wall, open]
            .into_iter()
            .flatten()
            .map(|q| along.dot(q - from))
            .fold([0.0_f64; 2], |[lo, hi], t| [lo.min(t), hi.max(t)]);
        let lines = Self {
            planes,
            from,
            along,
            ends,
            rate: closing(planes),
        };
        let part = strip.outward.dot(n1.outward.cross(n2.outward)).abs();
        if part * lines.long() > tol * s1.min(s2) {
            return None;
        }
        ends.iter()
            .all(|&t| {
                let reflex = lines.meet(t, (strip, 0.0), (n1, 0.0));
                reflex.is_some_and(|x| n2.outward.dot(x - n2.origin) > tol)
                    && lines.deep(t).is_some_and(|deep| deep > tol)
            })
            .then_some(lines)
    }

    fn long(&self) -> f64 {
        let [lo, hi] = self.ends;
        hi - lo
    }

    /// Whether a plane of normal `n` runs along the strip, to the zone over its length.
    fn runs(&self, n: Vec3, tol: f64) -> bool {
        n.dot(self.along).abs() * self.long() <= tol
    }

    /// Where the insets of two planes, each with its distance, meet in the section at the station
    /// `t`. `None` where they are parallel in it.
    fn meet(&self, t: f64, (a, da): (Halfspace, f64), (b, db): (Halfspace, f64)) -> Option<Point3> {
        let line = a.outward.cross(b.outward);
        let det = line.dot(self.along);
        let ha = -da - a.outward.dot(self.from - a.origin);
        let hb = -db - b.outward.dot(self.from - b.origin);
        let to = b.outward.cross(self.along) * ha + self.along.cross(a.outward) * hb + line * t;
        (det != 0.0).then(|| self.from + to * (1.0 / det))
    }

    /// The point of the strip's edge with the open plane at `t`, the strip moved in by `d`.
    fn rail(&self, t: f64, d: f64) -> Option<Point3> {
        let [strip, _, n2] = self.planes;
        self.meet(t, (strip, d), (n2, 0.0))
    }

    /// How deep that edge lies inside N1 at `t`.
    fn deep(&self, t: f64) -> Option<f64> {
        let [_, n1, _] = self.planes;
        Some(-n1.outward.dot(self.rail(t, 0.0)? - n1.origin))
    }

    /// The largest wall that leaves the strip a width at `t`, given a `rate` over zero.
    fn closes(&self, t: f64) -> Option<f64> {
        Some(self.deep(t)? / self.rate)
    }
}

/// [`Lines::rate`] of the planes P, N1 and N2, in the section square to `w = P x N2`; 0 where its sign
/// is not shown.
///
/// The edge of P and N2 moves by `v` for each unit of the wall: `v.p = -1`, `v.n2 = 0` and `v.w = 0`,
/// so `v = -p + (w x p) (p.n2) / |w|^2`. N1's inset is a unit deeper for each, so with `u = p x n1` the
/// rate is `1 + n1.v = (1 - n1.p) + (p.n2) (u.w) / |w|^2`. It takes the part of `u` along the strip,
/// not its length: on a short strip the zone lets the two differ.
///
/// The two terms may all but cancel, and `u.w` may be far less than the rounding of `u` and `w` where the
/// faces are steep, so the rate times `|w|^2` is enclosed from the stored normals. Their lengths are not
/// quite 1. That of N2 drops out, and those of P and N1 stand in one factor, `size`, of the whole.
/// `1 - n1.p` is `|u|^2 / (1 + n1.p)` too, which is the closer of the two up to a right angle. The upper
/// end is given: no rounding here makes the rate too small. The strip's depth and its division by the rate
/// are ordinary floating point, and 0 says only that no closing is shown.
fn closing([strip, n1, n2]: [Halfspace; 3]) -> f64 {
    let [p, n1, n2] = [strip, n1, n2].map(|h| h.outward.map(Ivl::from));
    let square = |v: Vec3<Ivl>| v.x.square() + v.y.square() + v.z.square();
    let (u, w) = (p.cross(n1), p.cross(n2));
    let (c, across) = (p.dot(n1), square(w));
    let size = (square(p) * square(n1)).sqrt();
    let sinks = if c.mid() < 0.0 {
        size - c
    } else {
        square(u) / (size + c)
    };
    let rate = sinks * across + p.dot(n2) * u.dot(w);
    if rate.is_positive() {
        (rate / (across * size)).hi
    } else {
        0.0
    }
}

/// A strip beside an opening, in the section across it (module docs).
#[derive(Clone, Copy)]
struct Section {
    /// The face of N1.
    wall: FaceId,
    /// The open face, of N2.
    open: FaceId,
    lines: Lines,
}

/// The flat faces of a shell with their planes, listed once asked for, and the shell's balance, which every look
/// is paid from.
struct Flats<'b> {
    faces: Option<Vec<(FaceId, Halfspace)>>,
    budget: &'b mut Budget,
}

/// The open plane carried down from the lip.
struct Down {
    /// The unit way down.
    way: Vec3,
    /// How far down it the lip's top goes, moved in by the wall.
    reach: f64,
    /// That way along the wall's face.
    along: Vec3,
}

/// A wall thinner than asked beside a lip, at one station.
struct Thin {
    thinnest: f64,
    largest: f64,
    /// Where the lip's top moved in meets the open plane.
    low: Point3,
    /// The place on the wall's face where it is thinnest.
    foot: Point3,
}

struct Read<'a> {
    body: &'a Brep,
    opened: &'a BTreeSet<FaceId>,
    moved: BTreeSet<FaceId>,
    d: f64,
    tol: f64,
}

impl<'a> Read<'a> {
    fn new(body: &'a Brep, opened: &'a BTreeSet<FaceId>, d: f64) -> Self {
        Self {
            body,
            opened,
            d,
            tol: body.resolution().zone().mm(),
            moved: body
                .faces()
                .map(scx_brep::Face::id)
                .filter(|f| !opened.contains(f))
                .collect(),
        }
    }

    /// The thinnest the wall of `section`, of the strip `p`, is in the shell `made`, and the largest wall
    /// that leaves it whole, where it is thinner than asked ([`thin_lips`]). The thickness is `None` where
    /// its place is not known to be over the wall's own face, so that it is no thickness of that wall.
    fn thin(
        &self,
        p: FaceId,
        section: &Section,
        made: &Brep,
        on: &mut Flats<'_>,
        stop: &Stop,
    ) -> Result<Option<(Option<f64>, f64)>, OffsetError> {
        let lines = &section.lines;
        let [_, n1, _] = lines.planes;
        let [first, last] = lines.ends;
        let mid = f64::midpoint(first, last);
        let (Some(rail), Some(low)) = (lines.rail(mid, 0.0), lines.rail(mid, self.d)) else {
            return Ok(None);
        };
        // the opening's line down from the rail, the same way and as far at every station, and how far
        // each point of it is down it
        let down = low - rail;
        let reach = down.length();
        if reach <= self.tol {
            return Ok(None);
        }
        let down = down * (1.0 / reach);
        // the wall square to its face is told over that face alone: the stretch of the line whose feet
        // are on it, from `top` to `bottom`
        let along = down - n1.outward * down.dot(n1.outward);
        let slope = along.dot(along);
        if slope <= self.tol {
            return Ok(None);
        }
        let Some(wall) = self.body.face(section.wall) else {
            return Ok(None);
        };
        pay(on.budget, wall.uses().count(), stop)?;
        let Ok(range) = scx_bodyq::face_range_along(wall, along) else {
            return Ok(None);
        };
        let figures = |t: f64| {
            let (rail, deep) = (lines.rail(t, 0.0)?, lines.deep(t)?);
            let from = (rail - Point3::ORIGIN).dot(along);
            let top = ((range.lo - from) / slope).max(0.0);
            let bottom = (range.hi - from) / slope;
            let thick = |at: f64| deep - at * down.dot(n1.outward);
            let ends = [top, bottom.min(reach)];
            let at = if thick(ends[0]) <= thick(ends[1]) {
                ends[0]
            } else {
                ends[1]
            };
            let thinnest = thick(at);
            if ends[0] > ends[1] || !(thinnest > self.tol && thinnest < self.d - self.tol) {
                return None;
            }
            // a wall is whole while its P' ends above `top`, or while the wall is as thick at both ends
            // of the stretch: at the lower one until the strip closes, or as it is at the face's end
            let share = reach / self.d;
            let mut largest = thick(top).max(top / share);
            if lines.rate > 0.0 {
                let closes = lines.closes(t)?;
                largest = largest.min(if share * closes <= bottom {
                    closes
                } else {
                    thick(bottom).max(bottom / share)
                });
            }
            Some(Thin {
                thinnest,
                largest,
                low: rail + down * reach,
                foot: rail + down * at + n1.outward * thinnest,
            })
        };
        let all: Vec<Thin> = [mid, first, last].into_iter().filter_map(figures).collect();
        let Some(least) = all.iter().min_by(|a, b| a.thinnest.total_cmp(&b.thinnest)) else {
            return Ok(None);
        };
        let largest = all.iter().map(|x| x.largest).fold(f64::INFINITY, f64::min);
        if on.faces.is_none() {
            pay(on.budget, made.faces().len(), stop)?;
        }
        let flats = on.faces.get_or_insert_with(|| {
            let flat = |f: scx_brep::Face<'_>| Some((f.id(), plane_of(made, f.id())?));
            made.faces().filter_map(flat).collect()
        });
        // the middle first: an end may lie in the material of a wall across the strip
        let mut kept = Some(false);
        for x in &all {
            pay(on.budget, flats.len(), stop)?;
            // no other flat along the strip comes that near; one across it does at an end of the strip,
            // whether the lip was kept or not
            let by: Vec<FaceId> = flats
                .iter()
                .filter(|(_, h)| {
                    lines.runs(h.outward, self.tol)
                        && h.outward.dot(x.low - h.origin).abs() <= self.tol
                })
                .map(|&(f, _)| f)
                .collect();
            if by.is_empty() {
                continue;
            }
            match self.reaches(made, &by, x.low, on.budget, stop)? {
                Some(true) => {
                    kept = Some(true);
                    break;
                }
                Some(false) => {}
                None => kept = None,
            }
        }
        match kept {
            Some(true) => {}
            Some(false) => {
                let down = Down {
                    way: down,
                    reach,
                    along,
                };
                return self.short_of_low(section, &down, range, largest, made, on, stop);
            }
            // not told: left out where the plan left it out, else it stands
            None => return Ok(self.strip(p).is_none().then_some((None, largest))),
        }
        // the thin end, or the middle, no more than a zone thicker, where that end is past the face
        let mut over = false;
        for x in [Some(least), all.first()].into_iter().flatten() {
            over = self.reaches(self.body, &[section.wall], x.foot, on.budget, stop)? == Some(true);
            if over {
                break;
            }
        }
        Ok(Some((over.then_some(least.thinnest), largest)))
    }

    /// [`Self::thin`] where the cavity of `made` ends on the open plane carried down under the wall, but another wall ends it before it
    /// comes to where the lip's top moved in meets that plane: how thin the wall is over what there is of it.
    ///
    /// What is looked for is a flat of `made` in the open plane, turned to the opening, over the strip: no flat of the body's own that
    /// lies so, as the underside of an overhang.
    #[allow(clippy::too_many_arguments)]
    fn short_of_low(
        &self,
        section: &Section,
        down: &Down,
        range: Ivl,
        largest: f64,
        made: &Brep,
        on: &mut Flats<'_>,
        stop: &Stop,
    ) -> Result<Option<(Option<f64>, f64)>, OffsetError> {
        let lines = &section.lines;
        let [_, n1, n2] = lines.planes;
        let [first, last] = lines.ends;
        let slope = down.along.dot(down.along);
        let Some(rail) = lines.rail(f64::midpoint(first, last), 0.0) else {
            return Ok(None);
        };
        let in_open = |h: &Halfspace| {
            h.outward.dot(n2.outward) < 0.0
                && lines.runs(h.outward, self.tol)
                && h.outward.dot(rail - h.origin).abs() <= self.tol
                && h.outward.dot(rail + down.way * down.reach - h.origin).abs() <= self.tol
        };
        pay(on.budget, on.faces.as_ref().map_or(0, Vec::len), stop)?;
        let ends_there: Vec<FaceId> = (on.faces.iter().flatten())
            .filter(|(_, h)| in_open(h))
            .map(|&(f, _)| f)
            .collect();
        if ends_there.is_empty() {
            return Ok(None);
        }
        pay(on.budget, self.body.faces().len(), stop)?;
        let own: Vec<FaceId> = (self.body.faces())
            .map(scx_brep::Face::id)
            .filter(|&f| plane_of(self.body, f).is_some_and(|h| in_open(&h)))
            .collect();
        // down from the rail and along the strip
        let origin = |way: Vec3| (rail - Point3::ORIGIN).dot(way);
        let mid = f64::midpoint(first, last);
        for f in ends_there {
            let Some(flat) = made.face(f) else {
                continue;
            };
            pay(on.budget, 2 * flat.uses().count(), stop)?;
            let over = |way: Vec3| {
                let r = scx_bodyq::face_range_along(flat, way).ok()?;
                Some([r.lo - origin(way), r.hi - origin(way)])
            };
            let (Some(deep), Some(long)) = (over(down.way), over(lines.along)) else {
                continue;
            };
            let deep = [deep[0].max(0.0), deep[1].min(down.reach)];
            let long = [long[0].max(first - mid), long[1].min(last - mid)];
            if deep[1] - deep[0] <= self.tol || long[1] - long[0] <= self.tol {
                continue;
            }
            let at = |t: f64, s: f64| rail + lines.along * t + down.way * s;
            let (t, s) = (
                f64::midpoint(long[0], long[1]),
                f64::midpoint(deep[0], deep[1]),
            );
            let near = scx_bodyq::closest_to_point(made, &[f], &[], at(t, s), on.budget, stop);
            pay(on.budget, 0, stop)?;
            let Ok(Some(near)) = near else {
                continue;
            };
            let near = near.point;
            let [t, s] = [lines.along, down.way].map(|way| way.dot(near - rail));
            if s <= self.tol
                || s > down.reach
                || t < first - mid
                || t > last - mid
                || !own.is_empty()
                    && self.reaches(self.body, &own, near, on.budget, stop)? != Some(false)
            {
                continue;
            }
            // the wall square to its face, over that face alone
            let Some(depth) = lines.deep(mid + t) else {
                continue;
            };
            let thick = |s: f64| depth - s * down.way.dot(n1.outward);
            let from = (at(t, 0.0) - Point3::ORIGIN).dot(down.along);
            let span = [
                ((range.lo - from) / slope).max(deep[0]),
                ((range.hi - from) / slope).min(deep[1]),
            ];
            let mut least: Option<f64> = None;
            for s in [span[0], span[1], s] {
                if s < span[0] || s > span[1] || least.is_some_and(|l| l <= thick(s)) {
                    continue;
                }
                let foot = at(t, s) + n1.outward * thick(s);
                if self.reaches(made, &[f], at(t, s), on.budget, stop)? == Some(true)
                    && self.reaches(self.body, &[section.wall], foot, on.budget, stop)?
                        == Some(true)
                {
                    least = Some(thick(s));
                }
            }
            if let Some(least) = least.filter(|&l| l > self.tol && l < self.d - self.tol) {
                return Ok(Some((Some(least), largest)));
            }
        }
        Ok(None)
    }

    /// Whether `p` lies on one of `faces`, to the zone; `None` where that is not told. A spent `budget` is an error.
    fn reaches(
        &self,
        body: &Brep,
        faces: &[FaceId],
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, OffsetError> {
        let near = scx_bodyq::closest_to_point(body, faces, &[], p, budget, stop);
        pay(budget, 0, stop)?;
        Ok(near.ok().flatten().map(|n| n.distance.mm() <= self.tol))
    }

    /// The four edges round face `f` of one loop, in order.
    fn four(&self, f: FaceId) -> Option<[EdgeId; 4]> {
        let face = self.body.face(f)?;
        let mut loops = face.loops();
        let (lp, None) = (loops.next()?, loops.next()) else {
            return None;
        };
        let edges: Vec<EdgeId> = lp.uses().map(|u| u.edge().id()).collect();
        edges.try_into().ok()
    }

    fn end(&self, e: EdgeId) -> Option<Point3> {
        Some(self.body.edge(e)?.start().point())
    }

    /// The plane strips `p` is read as: a convex edge with a wall that moves, across from a reflex one
    /// with an open face, the three planes along one direction.
    fn sections(&self, p: FaceId) -> Vec<Section> {
        let mut found = Vec::new();
        if !one_sided(self.body, p) {
            return found;
        }
        let (Some(strip), Some([e0, e1, e2, e3])) = (plane_of(self.body, p), self.four(p)) else {
            return found;
        };
        for (ea, eb) in [(e0, e2), (e2, e0), (e1, e3), (e3, e1)] {
            let (Some(f1), Some(f2)) = (neighbour(self.body, p, ea), neighbour(self.body, p, eb))
            else {
                continue;
            };
            if f1 == f2 || self.opened.contains(&f1) || !self.opened.contains(&f2) {
                continue;
            }
            let (Some(n1), Some(n2)) = (plane_of(self.body, f1), plane_of(self.body, f2)) else {
                continue;
            };
            let (Some(wall), Some(open)) = (self.ends(ea), self.ends(eb)) else {
                continue;
            };
            if let Some(lines) = Lines::read([strip, n1, n2], wall, open, self.tol) {
                found.push(Section {
                    wall: f1,
                    open: f2,
                    lines,
                });
            }
        }
        found
    }

    fn ends(&self, e: EdgeId) -> Option<[Point3; 2]> {
        let e = self.body.edge(e)?;
        Some([e.start().point(), e.end().point()])
    }

    /// What the inset makes of `p`; `None` where it is offset as any other face, as where a test
    /// falls one way at one end of the strip and the other way at the other.
    fn strip(&self, p: FaceId) -> Option<Beside> {
        for section in self.sections(p) {
            let Section {
                wall: f1,
                open: f2,
                lines,
            } = section;
            let ([_, n1, n2], [first, last]) = (lines.planes, lines.ends);
            if lines.rate <= 0.0 {
                continue;
            }
            let [a, b] = [first, last].map(|t| Station::says(self, p, &section, t));
            // where N1 closes too the strip meets another face: nothing is said here
            if a != b
                || a.0 == Verdict::Stands
                || rails(self.body, f1, self.d, self.tol, &self.moved).is_some()
            {
                continue;
            }
            if a.0 == Verdict::Stops {
                return None;
            }
            let closes = Closes {
                beside: [f1, f2],
                largest: lines.closes(first)?.min(lines.closes(last)?),
                meet: lines
                    .meet(first, (n1, 0.0), (n2, 0.0))
                    .map(|at| (at, [n1.outward, n2.outward])),
            };
            return Some(if a.0 == Verdict::Mated {
                Beside::Mated(closes)
            } else {
                Beside::Closes(closes)
            });
        }
        None
    }

    fn inset(&self, f: FaceId) -> f64 {
        if self.opened.contains(&f) {
            0.0
        } else {
            self.d
        }
    }

    /// The face of the four-edged `f` across from its neighbour `from`: the edges of `f` along
    /// `from` and along that face, and the face.
    fn across(&self, f: FaceId, from: FaceId) -> Option<(EdgeId, EdgeId, FaceId)> {
        let e = self.four(f)?;
        let at = e
            .iter()
            .position(|&e| neighbour(self.body, f, e) == Some(from))?;
        let far = *e.get((at + 2) % 4)?;
        Some((*e.get(at)?, far, neighbour(self.body, f, far)?))
    }
}

/// The section across the strip `p` at one station.
struct Station<'a> {
    read: &'a Read<'a>,
    p: FaceId,
    section: &'a Section,
    t: f64,
    /// Every answer that hangs on where the section is, in order. Each is a linear test, so where two
    /// stations agree on them all, so does every one between.
    asked: Vec<bool>,
}

impl<'a> Station<'a> {
    fn says(read: &'a Read<'a>, p: FaceId, section: &'a Section, t: f64) -> (Verdict, Vec<bool>) {
        let mut at = Self {
            read,
            p,
            section,
            t,
            asked: Vec::new(),
        };
        let verdict = at.verdict();
        (verdict, at.asked)
    }

    fn ask(&mut self, answer: bool) -> bool {
        self.asked.push(answer);
        answer
    }

    /// Where the inset by `inset` of the plane `n` meets the open plane.
    fn on_open(&self, n: Halfspace, inset: f64) -> Option<Point3> {
        let [_, _, n2] = self.section.lines.planes;
        self.section.lines.meet(self.t, (n, inset), (n2, 0.0))
    }

    fn verdict(&mut self) -> Verdict {
        let (d, tol, lines) = (self.read.d, self.read.tol, self.section.lines);
        let [strip, n1, _] = lines.planes;
        let (Some(far), Some(low)) = (
            lines.meet(self.t, (strip, d), (n1, d)),
            lines.rail(self.t, d),
        ) else {
            return Verdict::Stands;
        };
        // P' runs backwards
        let across = n1.outward - strip.outward * strip.outward.dot(n1.outward);
        if !self.ask(across.dot(far - low) < -tol * across.length()) || self.stays_beside(low) {
            Verdict::Stands
        } else if self.stops_before() == Some(true) {
            Verdict::Stops
        } else if self.meets_open() == Some(true) {
            Verdict::Mated
        } else {
            Verdict::Closes
        }
    }

    /// Whether the inset of N1 stays on the wall's side of the open plane N2 over all of the
    /// cavity's section along it, from the inset of the strip, which meets it at `low`, to the far
    /// end, so that the strip's inset is a lip's top turned over (module docs). False where that is not
    /// shown, and where the strip's inset meets the open plane past the wall N1 itself: the opening
    /// would run through that wall.
    fn stays_beside(&mut self, low: Point3) -> bool {
        let read = self.read;
        let [strip, n1, n2] = self.section.lines.planes;
        if !self.ask(n1.outward.dot(low - n1.origin) < -read.tol) {
            return false;
        }
        // parallel planes do not cross at all
        let Some(x) = self.on_open(n1, read.d) else {
            return true;
        };
        // deeper than the strip's inset: before the section starts
        if self.ask(strip.outward.dot(x - low) < 0.0) {
            return true;
        }
        // along the open face, away from the strip
        let up = strip.outward - n2.outward * strip.outward.dot(n2.outward);
        let Some(face) = read.body.face(self.section.open) else {
            return false;
        };
        // past every point of the open face
        let past = scx_bodyq::face_range_along(face, up)
            .is_ok_and(|on| (x - Point3::ORIGIN).dot(up) > on.hi);
        if self.ask(past) {
            return true;
        }
        // or in the wall of every side that ends the cavity there
        let mut ended = false;
        for u in face.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            let Some(g) = neighbour(read.body, self.section.open, u.edge().id()) else {
                return false;
            };
            if g == self.p {
                continue;
            }
            let Some(side) = plane_of(read.body, g) else {
                return false;
            };
            if !self.section.lines.runs(side.outward, read.tol) || side.outward.dot(up) <= 0.0 {
                continue;
            }
            if !self.within(side, g, x) {
                return false;
            }
            ended = true;
        }
        ended
    }

    /// Whether `x` is no farther inside `f`, of plane `s`, than its wall.
    fn within(&mut self, s: Halfspace, f: FaceId, x: Point3) -> bool {
        self.ask(s.outward.dot(x - s.origin) >= -self.read.inset(f) - self.read.tol)
    }

    /// Whether the cavity stops before the inset of N1: the face `q` across the wall from the strip
    /// leaves none of it.
    ///
    /// The inset of N1 starts at `z`, where it meets the open plane, and runs towards `q`. None of
    /// it is left where `z` is within the wall of `q` and, where `q` turns a reflex corner into the
    /// face `r` beyond, within the wall of `r` too. A round between N1 and a flat `q`, out of the
    /// material, only takes from the cavity, so the flat speaks for it. The opening must remain: the
    /// inset of `q` or of `r` meets the open plane on the open face. `None` where it is not told.
    fn stops_before(&mut self) -> Option<bool> {
        let read = self.read;
        let (f1, [_, n1, _]) = (self.section.wall, self.section.lines.planes);
        let z = self.on_open(n1, read.d)?;
        let (_, _, mut q) = read.across(f1, self.p)?;
        let mut from = f1;
        if plane_of(read.body, q).is_none() {
            let (_, to, flat) = read.across(q, f1)?;
            // the flat leaves the round short of the wall: a corner of the material taken off
            if n1.outward.dot(read.end(to)? - n1.origin) >= -read.tol {
                return None;
            }
            (from, q) = (q, flat);
        }
        let side = plane_of(read.body, q)?;
        if !self.within(side, q, z) {
            return Some(false);
        }
        let (near, far, r) = read.across(q, from)?;
        let beyond = plane_of(read.body, r);
        if let Some(beyond) = beyond {
            let reflex = beyond.outward.dot(read.end(near)? - beyond.origin) > read.tol;
            if reflex && !self.within(beyond, r, z) {
                return Some(false);
            }
        } else if n1.outward.dot(read.end(far)? - n1.origin) > read.tol - read.d {
            // a round that reaches past the inset of N1 bounds the cavity there itself
            return None;
        }
        for (s, g) in [(Some(side), q), (beyond, r)] {
            if let Some(x) = s.and_then(|s| self.on_open(s, read.inset(g)))
                && self.inside_sides(x) == Some(true)
            {
                return Some(true);
            }
        }
        Some(false)
    }

    /// Whether the line where the inset of N1 meets the open plane is on the open face.
    fn meets_open(&mut self) -> Option<bool> {
        let (read, lines) = (self.read, &self.section.lines);
        let [_, n1, _] = lines.planes;
        if !self.ask(read.d - lines.deep(self.t)? >= -read.tol) {
            return Some(false);
        }
        let x = self.on_open(n1, read.d)?;
        self.inside_sides(x)
    }

    /// Whether `x`, on the open face carried past the strip, lies farther than the wall
    /// inside each wall beside that face that runs along the strip.
    fn inside_sides(&mut self, x: Point3) -> Option<bool> {
        let (read, open) = (self.read, self.section.open);
        let face = read.body.face(open)?;
        let mut loops = face.loops();
        let (lp, None) = (loops.next()?, loops.next()) else {
            return None;
        };
        let mut bounded = false;
        for u in lp.uses() {
            let g = neighbour(read.body, open, u.edge().id())?;
            if g == self.p {
                continue;
            }
            let side = plane_of(read.body, g)?;
            // an end of the section, not a side of it
            if !self.section.lines.runs(side.outward, read.tol) {
                continue;
            }
            if read.opened.contains(&g) || self.within(side, g, x) {
                return Some(false);
            }
            bounded = true;
        }
        Some(bounded)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_local::{LocalDefect, NoClosure};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// A lip 0.25 wide beside the wall x = 0, its opening leaning by 0.01 and by 2^-22 along the strip,
    /// 20 long from `z`: half the zone over that length. Its readings are those of its own ends
    /// wherever it stands, and a part that widens more than the zone is no strip.
    #[test]
    fn a_strip_is_read_at_its_own_ends_wherever_it_stands() {
        let (s, zone, d) = (0.01, 1e-5, 0.4);
        let taper = 1.0 / 4_194_304.0;
        let read = |z: f64, taper: f64, wall: [f64; 2]| {
            let flat = |origin, n: Vec3| Halfspace {
                origin,
                outward: n * (1.0 / n.length()),
            };
            let planes = [
                flat(Point3::new(0.1, 2.4, z + 3.0), Vec3::Y),
                flat(Point3::new(0.0, 1.0, z + 7.0), -Vec3::X),
                flat(Point3::new(0.25, 2.4, z), Vec3::new(-1.0, s, taper)),
            ];
            let on = |x: f64, t: f64| Point3::new(x, 2.4, z + t);
            let open = [on(0.25, 0.0), on(0.25 + 20.0 * taper, 20.0)];
            Lines::read(planes, wall.map(|t| on(0.0, t)), open, zone)
        };
        for z in [0.0, 1_048_576.0, -262_144.0] {
            let lines = read(z, taper, [20.0, 0.0]).unwrap();
            let [first, last] = lines.ends;
            // the line of the strip and the opening runs up or down
            let up = lines.along.z > 0.0;
            let (thin, wide) = if up { (first, last) } else { (last, first) };
            for (t, deep) in [(thin, 0.25), (wide, 0.25 + 20.0 * taper)] {
                let got = lines.deep(t).unwrap();
                assert!((got - deep).abs() < 1e-9, "{z}: {got} for {deep}");
                let low = lines.rail(t, d).unwrap();
                assert!((low.x - (deep - s * d)).abs() < 1e-9, "{z}: {low:?}");
                let closes = lines.closes(t).unwrap();
                assert!((closes - deep / (1.0 + s)).abs() < 1e-9, "{z}: {closes}");
                // the inset wall meets the opening 15 off, where the taper counts a hundredfold
                let [_, n1, n2] = lines.planes;
                let x = lines.meet(t, (n1, d), (n2, 0.0)).unwrap();
                let y = 2.4 + (d - deep) / s;
                assert!((x.y - y).abs() < 1e-7, "{z}: {x:?} for {y}");
            }
            // three zones over its length, and half a zone over an edge with the wall six times as long
            assert!(read(z, 6.0 * taper, [20.0, 0.0]).is_none());
            assert!(read(z, taper, [0.0, 120.0]).is_none());
        }
    }

    /// A stop set before the scans of the body's faces ends each of them.
    #[test]
    fn a_stop_ends_the_scans_of_the_faces() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let body = scx_make::block(&at, size, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let opened = body.faces().take(1).map(scx_brep::Face::id).collect();
        let stop = Stop::new();
        let holes =
            |stop: &Stop| super::super::short::holes_that_come_back_out(&body, 1.0, 1e-5, stop);
        assert!(eliminated(&body, &opened, 1.0, &stop).unwrap().is_empty());
        assert!(holes(&stop).unwrap().is_empty());
        stop.set();
        assert!(matches!(
            eliminated(&body, &opened, 1.0, &stop),
            Err(OffsetError::Stopped)
        ));
        assert!(holes(&stop).is_err());
    }

    /// A strip 0.0002 long, short enough for the wall x = 0.04 z to run across it by 0.04, beside an opening
    /// that leans by 0.2: at the largest wall that is told the inset strip has just no width, in the
    /// closed form and by the two edges' own places, whichever way the strip runs. One whose edge
    /// keeps its distance from the wall's inset never closes.
    #[test]
    fn a_short_strip_closes_where_its_insets_edges_meet() {
        let long = 0.0002;
        // mirrored, the line of the strip and the opening runs the other way
        let read = |m: f64, c: f64, s: f64, back: bool| {
            let flat = |x: f64, n: [f64; 3]| {
                let n = Vec3::new(n[0], n[1], n[2]);
                Halfspace {
                    origin: Point3::new(x, 0.0, 0.0),
                    outward: n * (1.0 / n.length()),
                }
            };
            let planes = [
                flat(0.0, [0.0, 1.0, 0.0]),
                flat(0.0, [-m, 0.0, c]),
                flat(m * 0.25, [-m, s, 0.0]),
            ];
            let mut wall = [0.0, long].map(|z| Point3::new(m * c * z, 0.0, z));
            let mut open = [0.0, long].map(|z| Point3::new(m * 0.25, 0.0, z));
            if back {
                wall.reverse();
                open.reverse();
            }
            Lines::read(planes, wall, open, 1e-5).unwrap()
        };
        for (m, c) in [
            (1.0, 0.04),
            (1.0, -0.04),
            (-1.0, 0.04),
            (-1.0, -0.04),
            (1.0, 0.0),
        ] {
            for (s, back) in [(0.2, false), (0.2, true), (0.0, false), (-0.2, true)] {
                let name = format!("{m} {c} {s} {back}");
                let lines = read(m, c, s, back);
                let [strip, n1, _] = lines.planes;
                for t in lines.ends {
                    let z = lines.rail(t, 0.0).unwrap().z;
                    let want = (0.25 - c * z) / (s + (1.0 + c * c).sqrt());
                    let got = lines.closes(t).unwrap();
                    assert!((got - want).abs() < 1e-14, "{name}: {got} for {want}");
                    let low = lines.rail(t, got).unwrap();
                    let far = lines.meet(t, (strip, got), (n1, got)).unwrap();
                    assert!((far - low).length() < 1e-14, "{name}: {far:?} {low:?}");
                }
            }
        }
        assert_eq!(
            read(1.0, 0.0, -1.0, false).rate.to_bits(),
            0.0_f64.to_bits()
        );
        assert_eq!(
            read(1.0, 0.0, -1.5, false).rate.to_bits(),
            0.0_f64.to_bits()
        );
    }

    /// A wall that all but faces away from the strip, and an opening as steep the other way: the two terms of
    /// the closing rate are near 2 and -2 and leave 5e-5 or less. The largest wall is still where the
    /// inset strip's edges meet, and a rate whose sign is that of a few 1e-9 is told right.
    #[test]
    fn a_strip_between_steep_faces_closes_by_the_sign_of_what_is_left() {
        let read = |u: f64, s: f64| {
            let flat = |x: f64, n: [f64; 2]| {
                let n = Vec3::new(n[0], n[1], 0.0);
                Halfspace {
                    origin: Point3::new(x, 0.0, 0.0),
                    outward: n * (1.0 / n.length()),
                }
            };
            let planes = [
                flat(0.0, [0.0, 1.0]),
                flat(0.0, [-u, -1.0]),
                flat(0.25, [-1.0, s]),
            ];
            let edge = |x: f64| [0.0, 1.0].map(|z| Point3::new(x, 0.0, z));
            Lines::read(planes, edge(0.0), edge(0.25), 1e-5).unwrap()
        };
        let lines = read(0.00015, -13333.0);
        let [strip, n1, _] = lines.planes;
        for t in lines.ends {
            // 0.25 - s d = d (1 + sqrt(1 + u^2)) / u
            let got = lines.closes(t).unwrap();
            assert!((got - 0.749_831_287_959).abs() < 1e-9, "{got}");
            let low = lines.rail(t, got).unwrap();
            let far = lines.meet(t, (strip, got), (n1, got)).unwrap();
            assert!((far - low).length() < 1e-5, "{far:?} {low:?}");
        }
        // the rate is 8.75e-9, and -1.6e-9
        let rate = read(0.00015, -13333.33335).rate;
        assert!((rate - 8.75e-9).abs() < 1e-11, "{rate}");
        let rate = read(0.00018, -11111.11121).rate;
        assert_eq!(rate.to_bits(), 0.0_f64.to_bits(), "{rate}");
    }

    /// Both faces are steep, and N1 leans almost square to the way N2 does. The rate is -1.36e-15 by the
    /// stored normals: what is left of `u.w` is less than the rounding of its factors, and the strip is
    /// short enough to be read. It is not told to close. With N1 leaning the way N2 does not it closes
    /// at the rate worked out to 60 digits, for normals that are no unit vectors either.
    #[test]
    fn a_strip_whose_steep_faces_run_across_each_other_does_not_close() {
        let at = |origin, n: [f64; 3]| Halfspace {
            origin,
            outward: Vec3::new(n[0], n[1], n[2]),
        };
        let far = Point3::new(160.0, -120.0, 0.0);
        let read = |x: f64, y: f64| {
            let planes = [
                at(Point3::ORIGIN, [0.6, 0.8, 0.0]),
                at(Point3::ORIGIN, [x, y, 0.005_002_937_388_607_847]),
                at(
                    far,
                    [-0.603_994_841_049_146_1, -0.796_988_225_751_181_8, 0.0],
                ),
            ];
            let u = planes[0].outward.cross(planes[1].outward);
            let wall = [Point3::ORIGIN, Point3::ORIGIN + u * (0.0002 / u.z)];
            Lines::read(planes, wall, [far, far + Vec3::Z * 0.0002], 1e-5)
        };
        let lines = read(0.599_992_441_049_145, 0.799_990_025_751_180_3).unwrap();
        assert_eq!(lines.rate.to_bits(), 0.0_f64.to_bits(), "{}", lines.rate);
        let steep = closing([
            lines.planes[0],
            at(Point3::ORIGIN, [0.616, 0.788, 0.0]),
            lines.planes[2],
        ]);
        assert!((steep - 3.997_002_098_645).abs() < 1e-10, "{steep}");
    }

    /// A lip that stands is said with its thickness, one that was left out is not said, and both only by a look that was paid
    /// for in full: with one unit less, or none, there is no answer.
    #[test]
    fn a_lip_is_said_only_by_a_look_paid_in_full() {
        for (s, stands) in [(0.05, true), (0.2, false)] {
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let corners = [
                [0.0, 0.0],
                [3.0, 0.0],
                [3.0, 5.0],
                [0.25 + 2.6 * s, 5.0],
                [0.25, 2.4],
                [0.0, 2.4],
            ]
            .map(|[x, y]| Point2::new(x, y));
            let sides = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect();
            let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
            let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let long = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
            let body = scx_make::extrude(&region, &at, long, &mut plain.cx(&doc))
                .unwrap()
                .body;
            let flat = |is: &dyn Fn(Vec3, Point3) -> bool| {
                let all = |f: &scx_brep::Face<'_>| {
                    plane_of(&body, f.id())
                        .is_some_and(|h| f.uses().all(|u| is(h.outward, u.start().point())))
                };
                body.faces().find(all).unwrap().id()
            };
            let open = flat(&|n, p| n.x < -0.9 && p.x > 0.2);
            let lip = flat(&|n, p| n.y > 0.9 && p.y < 2.5);
            let wall = Length::from_mm(-0.4);
            // before the wall over the lip is made whole
            let made = crate::shell::hollowed_once_or_twice(
                &body,
                &[open],
                None,
                (wall, crate::Join::Extend),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body;
            let opened = BTreeSet::from([open]);
            let look = |limit: u64| {
                let budget = &mut Budget::new(limit);
                let said = thin_lips(
                    &body,
                    &opened,
                    &BTreeSet::new(),
                    0.4,
                    &made,
                    budget,
                    &Stop::new(),
                );
                (said, budget.used())
            };
            let (_, whole) = look(u64::MAX);
            let (said, used) = look(whole);
            assert_eq!(used, whole);
            let said = said.unwrap();
            assert_eq!(said.len(), usize::from(stands), "{s}: {said:?}");
            for w in said {
                let WarningKind::ThinBesideOpening { thinnest, largest } = w.kind else {
                    panic!("{w:?}");
                };
                assert_eq!(w.entity, Entity::Face(lip));
                let [thinnest, largest] = [thinnest.unwrap(), largest].map(Mm::mm);
                assert!((largest - 0.25 / (1.0 + s)).abs() < 1e-9, "{largest}");
                assert!((thinnest - (0.25 - 0.4 * s)).abs() < 1e-9, "{thinnest}");
            }
            for limit in 0..whole {
                let (said, _) = look(limit);
                assert!(matches!(said, Err(OffsetError::Exhausted)), "{s} {limit}");
            }
        }
    }

    /// Only a gap known to be one strip's is told as that strip's; every other error stays.
    #[test]
    fn a_deletions_error_is_a_strips_only_where_the_gap_is_its_own() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let body = scx_make::block(&at, size, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let facing = |n: Vec3| {
            let is = |f: &FaceId| plane_of(&body, *f).unwrap().outward.dot(n) > 0.5;
            body.faces().map(scx_brep::Face::id).find(is).unwrap()
        };
        let (top, side, end, low) = (
            facing(Vec3::Z),
            facing(Vec3::X),
            facing(Vec3::Y),
            facing(-Vec3::Z),
        );
        let closes = |z: f64, largest: f64| Closes {
            beside: [side, end],
            largest,
            meet: Some((Point3::new(5.0, 5.0, z), [Vec3::Z, Vec3::X])),
        };
        let one = BTreeMap::from([(top, closes(4.0, 0.2))]);
        // the neighbours of `side` meet below the body, those of `top` in it
        let two = BTreeMap::from([(top, closes(4.0, 0.2)), (side, closes(-1.0, 0.3))]);
        let both = BTreeMap::from([(top, closes(-2.0, 0.2)), (side, closes(-1.0, 0.3))]);
        let named = |e: &LocalError, strips: &BTreeMap<FaceId, Closes>, others| match of_deletion(
            e.clone(),
            &body,
            strips,
            others,
        ) {
            OffsetError::FaceCloses { face, .. } => Some(face),
            OffsetError::Local(same) => {
                assert_eq!(&same, e);
                None
            }
            other => panic!("{other:?}"),
        };
        let gap = |faces: Vec<FaceId>| {
            LocalError::from(DeleteRefusal::GapDoesNotClose {
                faces,
                why: NoClosure::NoMeet,
            })
        };
        let struck = LocalError::from(DeleteRefusal::PatchIntersectsFace { face: low });
        assert_eq!(named(&struck, &one, false), Some(top));
        assert_eq!(named(&struck, &two, false), Some(side));
        assert_eq!(named(&gap(vec![side]), &two, true), Some(side));
        // the plane struck is tilted along the line of `top`, which leaves it farther on
        // however little: 16 epsilon is 2^-48
        for tilt in [0.06, 16.0 * f64::EPSILON] {
            let mut tilted = two.clone();
            tilted.get_mut(&top).unwrap().meet = Some((
                Point3::new(5.0, 5.0, 4.0),
                [Vec3::new(0.0, -tilt, 1.0), Vec3::X],
            ));
            assert_eq!(named(&struck, &tilted, false), None);
            assert_eq!(named(&gap(vec![side]), &tilted, false), Some(side));
        }
        // which of two, or another face's
        assert_eq!(named(&struck, &both, false), None);
        assert_eq!(named(&struck, &one, true), None);
        assert_eq!(named(&gap(vec![top, side]), &two, false), None);
        assert_eq!(named(&gap(vec![end]), &one, true), None);
        let edge = body.edges().next().unwrap().id();
        for e in [
            LocalError::Stopped,
            LocalError::SeamProofExhausted(edge),
            LocalError::RailProjectionExhausted(top),
            LocalError::Defect(LocalDefect::NoBox),
            LocalError::Refused(LocalRefusal::NoFaces),
        ] {
            assert_eq!(named(&e, &one, false), None);
        }
    }
}
