// Written for solidcorex. Apache-2.0.
//! What only stands against a filled space (issue 1059). A space is filled where every other set
//! of faces is proved clear of it and no two faces brought together cross; but bodies are made to
//! stand against each other, and there the faces are not clear, and two that lie on each other
//! count as crossing. Both questions are asked again here of what the filling would leave:
//!
//! - **Of another solid** ([`Lumps::stand_apart`]): each connected set is taken as the solid it
//!   would be, the filled one with its spaces, and the two only touch where their insides are
//!   proved not to overlap ([`scx_bodyq::contact`]). What stands apart so is not in the space
//!   either, and none of its faces goes through one of the filled set's.
//! - **Of the solid's own face** ([`Lumps::ends_on`]): a sheet may end on a face the filling takes
//!   out, the floor of a hood's well flat on the cube under the hood. That face parts nothing any
//!   more, so a sheet that keeps to its open side is the skin of one solid there. It has to be a
//!   plane, with the sheet's face proved nowhere behind it.
//!
//! Two faces that both stay and lie on each other in one solid, one hood's roof on the lower side
//! of another's, are neither: that solid would have no room between two of its faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{Interiors, face_range_along, round_range_along};
use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, EdgeShape, Face, FaceId, FaceSide, Finished, RegionId, ShellId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::crossed::{FaceBoxes, How, Met, insides};
use super::fill::{is_sheet, is_solid, region_of};
use super::{Plan, Unit, ask_box, ask_face, ask_read, lost, pay, pay_face, unit_alone};
use crate::error::StitchError;
use crate::stitch::Build;

/// The connected sets of faces as the solids the filling would leave.
pub(super) struct Lumps<'a> {
    /// The trial body, its ids the draft's, with every face the filling removes.
    body: &'a Brep,
    /// The build, with the stitched draft.
    build: &'a Build<'a>,
    /// The draft with its spaces filled.
    made: &'a Draft,
    /// The faces the filling removes.
    gone: BTreeSet<FaceId>,
    /// Each face's connected set, by [`union_find`].
    set: Vec<usize>,
    /// The faces of each set that stay, ascending; empty until a set is asked for.
    staying: BTreeMap<usize, Vec<FaceId>>,
    /// Each set's solid once it is asked; `None` where it is none.
    solids: BTreeMap<usize, Option<Lump>>,
    /// Whether two sets, the lesser first, are proved to stand apart.
    apart: BTreeMap<(usize, usize), bool>,
    /// The boxes of the trial body's faces.
    boxes: FaceBoxes,
    /// The lowest each sheet's face reaches, by the direction's bits ([`lowest`]): the faces a
    /// filling takes out under one sheet mostly look one way.
    lows: BTreeMap<(FaceId, [u64; 3]), Option<f64>>,
}

impl<'a> Lumps<'a> {
    pub(super) fn new(
        body: &'a Brep,
        (build, made): (&'a Build<'a>, &'a Draft),
        gone: &[FaceId],
        set: Vec<usize>,
    ) -> Self {
        Self {
            body,
            build,
            made,
            gone: gone.iter().copied().collect(),
            set,
            staying: BTreeMap::new(),
            solids: BTreeMap::new(),
            apart: BTreeMap::new(),
            boxes: FaceBoxes::default(),
            lows: BTreeMap::new(),
        }
    }

    /// Whether the sets `a` and `b` are of are two, each a solid, whose insides are proved not to
    /// overlap.
    // perf: one contact search for each two sets that meet (issue 1059)
    pub(super) fn stand_apart(
        &mut self,
        a: FaceId,
        b: FaceId,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, StitchError> {
        pay(1, budget, cx.stop)?;
        let [i, j] = [a, b].map(|f| union_find::root(&mut self.set, f.index()));
        let pair = (i.min(j), i.max(j));
        if i == j {
            return Ok(false);
        }
        if let Some(&told) = self.apart.get(&pair) {
            return Ok(told);
        }
        let zone = cx.doc.resolution().zone();
        for k in [i, j] {
            if !self.solids.contains_key(&k) {
                let solid = match self.solid(k, cx, budget)? {
                    Some(b) => Some(Lump::of(b, zone, &mut |n| pay(n, budget, cx.stop))?),
                    None => None,
                };
                self.solids.insert(k, solid);
            }
        }
        let told = match [i, j].map(|k| self.solids.get(&k).and_then(Option::as_ref)) {
            // Faces clear of each other are not enough: one solid may lie in the other.
            [Some(a), Some(b)] if known_near(a, b, &mut |n| pay(n, budget, cx.stop))? => {
                insides(&a.body, &b.body, zone, budget, cx.stop)?.told == Interiors::Disjoint
            }
            _ => false,
        };
        self.apart.insert(pair, told);
        Ok(told)
    }

    /// The set `k` as a solid of its own: a solid by its outer skin, and sheets that close as the
    /// solid they are made later. `None` where a sheet stays open, joined to a solid or not, or the
    /// skin is a void's: material about it would have no end.
    fn solid(
        &mut self,
        k: usize,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<Brep>, StitchError> {
        let (mut skin, mut sheets) = (Vec::new(), Vec::new());
        if self.staying.is_empty() {
            for f in self.body.faces().map(Face::id) {
                pay(1, budget, cx.stop)?;
                if !self.gone.contains(&f) {
                    let of = union_find::root(&mut self.set, f.index());
                    self.staying.entry(of).or_default().push(f);
                }
            }
        }
        for f in self.staying.remove(&k).unwrap_or_default() {
            pay(1, budget, cx.stop)?;
            let mut solid = [false; 2];
            for (solid, side) in solid.iter_mut().zip(FaceSide::BOTH) {
                let region = region_of(self.made, (f, side))?;
                *solid = is_solid(self.made, region)?;
                if !*solid && region != RegionId::OUTSIDE {
                    return Ok(None);
                }
            }
            match solid {
                [true, true] => {}
                [false, false] => {
                    // its outline is walked to find its neighbours
                    pay_face(
                        self.body.face(f).ok_or_else(lost)?.record(),
                        budget,
                        cx.stop,
                    )?;
                    sheets.push(f);
                }
                [front, _] => skin.push((f, front)),
            }
        }
        // Parity does not say which side of a sheet is its inside.
        let sides: &[bool] = if sheets.is_empty() {
            &[false]
        } else {
            &[false, true]
        };
        let units = if sheets.is_empty() {
            vec![Unit {
                // read by no caller: the unit is copied by its faces
                shell: ShellId::from_raw(0),
                faces: skin,
            }]
        } else if skin.is_empty() {
            match self.build.units(sheets.into_iter(), &[], budget, cx.stop) {
                Ok(units) => units,
                // open, or it cannot be oriented
                Err(StitchError::Refused(_) | StitchError::Unsupported(_)) => return Ok(None),
                Err(e) => return Err(e),
            }
        } else {
            return Ok(None);
        };
        let mut plan = Plan::trivial(1);
        for &flipped in sides {
            plan.flipped = vec![flipped];
            match unit_alone(self.body, &units, 0, &plan, *cx.doc, budget, cx.stop) {
                Ok((solid, _)) => return Ok(Some(solid)),
                // inside out, or not one closed shell
                Err(StitchError::Defect(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(None)
    }

    /// Whether, of two faces that meet, one is a sheet's that only ends on the other, a plane
    /// face of the solid that the filling takes out.
    pub(super) fn ends_on(
        &mut self,
        m: &Met,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        let (sheet, taken) = match [m.a, m.b].map(|f| self.gone.contains(&f)) {
            [false, true] => (m.a, m.b),
            [true, false] => (m.b, m.a),
            _ => return Ok(false),
        };
        if !is_sheet(&self.build.draft, sheet)? {
            return Ok(false);
        }
        let face = |f| self.body.face(f).ok_or_else(lost);
        let Surface::Plane(plane) = face(taken)?.surface() else {
            return Ok(false);
        };
        let front = region_of(&self.build.draft, (taken, FaceSide::Front))?;
        let up: Vec3 = plane.frame().z().into();
        let out = if is_solid(&self.build.draft, front)? {
            -up
        } else {
            up
        };
        let level = out.dot(plane.frame().origin().to_vec());
        pay(1, budget, stop)?;
        let key = (sheet, [out.x, out.y, out.z].map(f64::to_bits));
        let low = if let Some(&low) = self.lows.get(&key) {
            low
        } else {
            let zone = self.body.resolution().zone().mm();
            let low = lowest(face(sheet)?, out, zone, &mut |n| pay(n, budget, stop))?;
            self.lows.insert(key, low);
            low
        };
        if low.is_none_or(|z| z < level - m.allowed.mm()) {
            return Ok(false);
        }
        if m.on_one_surface(self.body, &mut self.boxes, budget, stop)? != Some(true) {
            // all of it on the open side, it goes through nothing
            return Ok(m.how != How::Cross);
        }
        // Flat on the face taken out, it is skin only with the material toward that face.
        let Surface::Plane(plane) = face(sheet)?.surface() else {
            return Ok(false);
        };
        let toward = if out.dot(plane.frame().z().into()) > 0.0 {
            FaceSide::Back
        } else {
            FaceSide::Front
        };
        is_solid(self.made, region_of(self.made, (sheet, toward))?)
    }
}

/// What asks for the work of a walk before it is done.
type Ask<'a> = dyn FnMut(usize) -> Result<(), StitchError> + 'a;

/// A set as the solid it would be, and what of it is asked for every other set it meets, read once.
struct Lump {
    body: Brep,
    /// The box of all its faces; `None` where one has none.
    bx: Option<Extent3d>,
    /// The boxes of the faces known less well than the zone.
    loose: Vec<Extent3d>,
}

impl Lump {
    fn of(body: Brep, zone: Length, ask: &mut Ask<'_>) -> Result<Self, StitchError> {
        let (bx, loose) = Self::read(&body, zone, ask)?;
        Ok(Self { body, bx, loose })
    }

    /// The box of the faces of `body`, and those of its faces with a record on their rims wider
    /// than `zone`. Each face's box, and each walk of its rim, is asked for before it is read.
    fn read(
        body: &Brep,
        zone: Length,
        ask: &mut Ask<'_>,
    ) -> Result<(Option<Extent3d>, Vec<Extent3d>), StitchError> {
        let (mut all, mut loose) = (None, Vec::new());
        for f in body.faces() {
            let Some(own) = ask_box(f, ask)? else {
                return Ok((None, Vec::new()));
            };
            all = Some(all.map_or(own, |b: Extent3d| b.union(own)));
            ask_face(f.record(), ask)?;
            if f.rim_accuracy().is_some_and(|r| r.length() > zone) {
                loose.push(own);
            }
        }
        Ok((all, loose))
    }
}

/// Whether what `a` and `b` have near each other is known to the zone. A face, an edge or a corner
/// known less well may reach into the other, whatever its curves and surfaces say.
fn known_near(a: &Lump, b: &Lump, ask: &mut Ask<'_>) -> Result<bool, StitchError> {
    for (x, y) in [(a, b), (b, a)] {
        let Some(bx) = y.bx else {
            return Ok(false);
        };
        for f in &x.loose {
            ask(1)?;
            if f.intersect(bx).is_some() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A bound below `d . p` over every point `p` of `face`, `d` a unit, by what its records allow past
/// the zone: of a flat face with straight edges by its corners, for it lies between them, else by
/// its surface. `None` where there is none. Its outline is walked for the corners or the box, and again
/// for its records; both, and what its surface holds, are asked for first.
fn lowest(
    face: Face<'_, Finished>,
    d: Vec3,
    zone: f64,
    ask: &mut Ask<'_>,
) -> Result<Option<f64>, StitchError> {
    ask_face(face.record(), ask)?;
    ask_face(face.record(), ask)?;
    let flat = matches!(face.surface(), Surface::Plane(_));
    let mut corners: Option<f64> = None;
    for use_ in face.uses() {
        let edge = use_.edge();
        if !flat
            || !matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        {
            corners = None;
            break;
        }
        for v in [edge.start(), edge.end()] {
            let at = d.dot(v.point().to_vec());
            corners = Some(corners.map_or(at, |c| c.min(at)));
        }
    }
    let low = if let Some(z) = corners {
        z
    } else {
        if !ask_read(face, ask)? {
            return Ok(None);
        }
        let Ok(range) = face_range_along(face, d) else {
            return Ok(None);
        };
        round_range_along(face, d).map_or(range.lo, |r| range.lo.max(r.lo))
    };
    let loose = face.rim_accuracy().map_or(0.0, |a| a.length().mm() - zone);
    Ok(Some(low - loose.max(0.0)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::Accuracy;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::block;

    use super::*;

    /// The edges the split one is cut into are one more.
    const CUTS: [usize; 3] = [64, 2048, 8192];

    fn cube(o: [f64; 3], size: f64) -> Brep {
        let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
        let size = [Length::from_mm(size); 3];
        block(&f, size, &Document::default()).unwrap().body
    }

    /// A 10 cube, one edge of it cut at `n` places, the last corner made there known to `last` mm;
    /// nothing of it read yet.
    fn cut(n: usize, last: Option<f64>) -> Brep {
        let b = cube([0.0; 3], 10.0);
        let e = b.edges().next().unwrap();
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            panic!("a block's edge")
        };
        let at = |k: usize| interval.min() + interval.length() * k as f64 / (n + 1) as f64;
        let at: Vec<f64> = (1..=n).map(at).collect();
        let mut d = b.edit();
        let made = d.split_edge_at(e.id(), &at).unwrap();
        if let Some(mm) = last {
            let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
            let basis = Basis::Measured;
            let v = made.last().unwrap().0;
            d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded { acc, basis }));
        }
        d.finish(&Document::default()).unwrap().0
    }

    /// Whether the table of the body's boxes is made.
    fn table_made(b: &Brep) -> bool {
        format!("{b:?}").contains("boxes: true")
    }

    /// Runs `f` with all it asks, then a unit short, with nothing, and with the stop set at charges
    /// from the first to the last; what it asked in all.
    fn paid<T>(f: impl Fn(&mut Ask<'_>) -> Result<T, StitchError>) -> u64 {
        let run = |limit: u64, halt: usize| {
            let (mut budget, stop, mut asked) = (Budget::new(limit), Stop::new(), 0);
            let got = f(&mut |n| {
                asked += 1;
                if asked == halt {
                    stop.set();
                }
                pay(n, &mut budget, &stop)
            });
            (got, budget.used(), asked)
        };
        let (got, work, charges) = run(u64::MAX, 0);
        assert!(got.is_ok() && work > 0);
        assert!(run(work, 0).0.is_ok());
        for limit in [0, work / 2, work - 1] {
            assert!(matches!(
                run(limit, 0).0,
                Err(StitchError::Exhausted { .. })
            ));
        }
        for halt in [1, charges.div_ceil(2), charges] {
            let (got, _, asked) = run(u64::MAX, halt);
            assert!(matches!(got, Err(StitchError::Cancelled)));
            assert_eq!(asked, halt);
        }
        work
    }

    fn uses(b: &Brep) -> u64 {
        b.faces().map(|f| f.uses().count() as u64).sum()
    }

    /// What is kept of a solid is paid for by its outline, however little budget is left, and with
    /// none left nothing of it is read.
    #[test]
    fn a_long_outline_is_paid_for_before_the_solid_is_read() {
        let zone = Document::default().resolution().zone();
        for n in CUTS {
            let b = cut(n, None);
            assert!(!table_made(&b));
            let unread = |b: &Brep| b.faces().all(|f| !f.uv_box_is_read());
            let was = unread(&b);
            let mut none = Budget::new(0);
            let got = Lump::read(&b, zone, &mut |n| pay(n, &mut none, &Stop::new()));
            assert!(matches!(got, Err(StitchError::Exhausted { .. })));
            assert_eq!((unread(&b), table_made(&b)), (was, false));
            let work = paid(|ask| Lump::read(&b, zone, ask));
            assert!(work >= 2 * uses(&b), "{n}: {work}");
            assert!(!table_made(&b));
        }
    }

    /// A corner known to a tenth is near the last of ten partners only. Each partner costs the faces
    /// with such a corner, two, not the outline again.
    #[test]
    fn a_late_partner_near_a_loose_corner_is_found_and_paid_for() {
        let zone = Document::default().resolution().zone();
        let kept = |b| Lump::of(b, zone, &mut |_| Ok(())).unwrap();
        for n in CUTS {
            let one = kept(cut(n, Some(0.1)));
            assert_eq!(one.loose.len(), 2);
            let at = one.loose.iter().copied().reduce(Extent3d::union).unwrap();
            // the first nine past the far corner of its box
            let far = |k: i32| cube([at.max().x + f64::from(k), 0.0, 0.0], 0.5);
            let near = cube([at.min().x, at.min().y, at.min().z], 0.5);
            for k in 1..10 {
                let other = kept(far(k));
                assert!(known_near(&one, &other, &mut |_| Ok(())).unwrap());
                assert_eq!(paid(|ask| known_near(&one, &other, ask)), 2);
                assert_eq!(paid(|ask| known_near(&other, &one, ask)), 2);
            }
            let other = kept(near);
            assert!(!known_near(&one, &other, &mut |_| Ok(())).unwrap());
            assert!(!known_near(&other, &one, &mut |_| Ok(())).unwrap());
        }
    }

    /// How low a face reaches is paid for by its outline, for the corners or the box and for the
    /// records, before either is read.
    #[test]
    fn the_lowest_of_a_long_outline_is_paid_for() {
        let zone = Document::default().resolution().zone().mm();
        for n in CUTS {
            let b = cut(n, None);
            let long = |f: &Face<'_>| f.uses().count() > n;
            let f = b.faces().find(long).unwrap();
            let work = paid(|ask| lowest(f, Vec3::Z, zone, ask));
            assert!(work > 2 * n as u64, "{n}: {work}");
            assert!(!table_made(&b));
        }
    }
}
