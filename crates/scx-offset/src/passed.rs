// Written for solidcorex. Apache-2.0.
//! Features a draft passes whole (the pin's #18252: `offset_faces::passed_features`,
//! `neighbours`, `outward_normal` and `offset_executive::reach::beyond_surface`).
//!
//! A notch through the rim of a side drafted to lean in past it lies wholly in what the draft
//! takes away: the right body is the draft made without it. Its corner with the side has no
//! image (the new surface and the notch's wall share no point there), which the replacement
//! refuses ([`scx_local::DraftRefusal::MissesWall`]). [`passed_features`] finds such features:
//! faces that stay, joined through their edges, one of them sharing an edge with a drafted
//! face, every one of them past that face's new surface on the side away from the material,
//! proved over its box by [`beyond_surface`] (in scx-local, shared with the draft's covered
//! recesses). A face of a surface the proof does not cover (a
//! net, a torus), or a feature only partly past the surface, is not taken.
//!
//! A feature is taken only where it is cut into the material (pin #33990, solidcraft#33729,
//! `cut_into`): no edge it shares with the moved face is concave beyond the pin's tangency,
//! 2 degrees, on the moved face's side. A boss standing on a side that leans in also lies
//! past the side's new surface, but its edges with the side are concave: it is material the
//! draft keeps, and the replacement runs the side on to it. A smooth edge tells neither: the
//! feature stays where its face there runs out past the side as it was ([`runs_out`]), as the
//! round of a step's floor does (row `PF8493`: read as cut in, the round and the floor beyond
//! it took the whole of the step with them). [`cut_into`] says how each such edge reads, and
//! what the answer owes.

use std::collections::BTreeMap;

use scx_bodyq::{BodyqError, ConvexAlong, RadialSector, convex_along, radial_sector};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{beyond_surface, outward_normal};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::run_out::{RunsOut, runs_out};

/// The faces of `body` that share an edge with face `f` (not `f`), the pin's `neighbours`.
fn neighbours(body: &Brep, f: FaceId) -> Vec<FaceId> {
    let mut out = Vec::new();
    if let Some(face) = body.face(f) {
        for u in face.uses() {
            for fin in u.edge().fins() {
                if fin.face != f && !out.contains(&fin.face) {
                    out.push(fin.face);
                }
            }
        }
    }
    out
}

/// Whether every vertex of the planar face `f`, all of whose edges are lines, is proved
/// beyond the planar `surface` on `outward`'s side (pin #33473, solidcraft#33411). The face
/// lies in the convex hull of its vertices and the half-space is convex, so a vertex-by-vertex
/// proof (each a point box through [`beyond_surface`], with its rounding) holds for the whole
/// face, where the face's box can reach back past the plane: a chamfer slanted across it.
fn planar_face_beyond_plane(
    body: &Brep,
    f: FaceId,
    surface: &Surface,
    at: Vec3,
    outward: Vec3,
    tolerance: f64,
) -> bool {
    if !matches!(surface, Surface::Plane(_)) {
        return false;
    }
    let Some(face) = body.face(f) else {
        return false;
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return false;
    }
    let mut any = false;
    for u in face.uses() {
        any = true;
        let e = u.edge();
        if !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return false;
        }
    }
    any && face.uses().all(|u| {
        Extent3d::from_point(u.start().point())
            .is_some_and(|b| beyond_surface(surface, at, outward, &b, tolerance))
    })
}

/// How a feature reads at the moved face ([`cut_into`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CutIn {
    /// Every edge between the moved face and the feature proved convex along its length, or
    /// tangent (within the pin's 2 degrees) with its face there proved to stay behind the
    /// moved one ([`RunsOut::No`]): cut in, owing nothing.
    Proved,
    /// Cut in as the pin reads it, not proved: an edge's proof did not decide and the pin's
    /// radial-sector read there was made. `sampled`: a read found no sample concave (a
    /// result taking the feature off owes [`Owed::SectorSampled`]); `failed`: a read failed
    /// as the pin's fails (no radial partner, a normal established to have no value), which the
    /// pin takes as passed (a result taking the feature off owes [`Owed::PinRetry`]).
    ///
    /// [`Owed::SectorSampled`]: scx_num::cert::Owed::SectorSampled
    /// [`Owed::PinRetry`]: scx_num::cert::Owed::PinRetry
    Read {
        /// A sector read found every sample convex or tangent.
        sampled: bool,
        /// A sector read failed as the pin's fails.
        failed: bool,
        /// A face smooth with the moved one, seen nowhere past its surface as it stands and
        /// not proved to stay behind it ([`RunsOut::Unseen`]; a result taking the feature off
        /// owes [`Owed::CutInSampled`](scx_num::cert::Owed::CutInSampled)).
        unseen: bool,
    },
    /// An edge proved or read concave beyond 2 degrees (the feature stands out of the face),
    /// an edge neither proved nor read (what only scx cannot read: the feature stays), or no
    /// edge between them: not cut in, the feature stays.
    Stands,
}

/// How one edge between the moved face and a feature reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EdgeRead {
    /// Proved convex along all of it.
    Cut,
    /// Proved tangent along all of it: cut in unless its face runs out ([`runs_out`]).
    Smooth,
    /// Not proved; the pin's sector read found no sample concave.
    Sampled,
    /// Not proved; the pin's sector read failed as the pin's fails, which it takes as cut in.
    Failed,
    /// Concave beyond the tangency somewhere, or not read where the pin reads it.
    Stands,
}

/// The edge's whole-length proof ([`convex_along`]) read as the pin's predicate (concave
/// beyond 2 degrees anywhere keeps the feature), or `None` where it does not decide and the
/// pin's sector read is made instead: undecided, a face bounding no material, or a read the
/// proof refuses (an edge of one face or of more than two, a face with no normal field).
///
/// Two ruled differences from the pin's five samples: a smooth tangent edge (`Tangent`)
/// counts as cut in, as the pin's (its dots are zero, under `sin 2°`), but where the face
/// across it runs out past the moved face ([`runs_out`]); a concave piece the
/// proof finds anywhere (`Concave`, `Mixed`) keeps the feature, also where it is narrow
/// enough to fall between the pin's samples (scx keeps material it has proved concave).
///
/// # Errors
///
/// The proof's [`BodyqError::Cancelled`], [`BodyqError::Exhausted`] and
/// [`BodyqError::Defect`]: a spent budget or a stop never takes a feature off.
fn proof_read(proof: Result<ConvexAlong, BodyqError>) -> Result<Option<EdgeRead>, BodyqError> {
    match proof {
        Ok(ConvexAlong::Convex) => Ok(Some(EdgeRead::Cut)),
        Ok(ConvexAlong::Tangent) => Ok(Some(EdgeRead::Smooth)),
        Ok(ConvexAlong::Concave | ConvexAlong::Mixed { .. }) => Ok(Some(EdgeRead::Stands)),
        Ok(_) | Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The pin's radial-sector read ([`radial_sector`], `convex_on_moved`: five interior points
/// within 2 degrees, the moved face's use and its radial partner, at an edge of more than two
/// faces too) as an edge's answer:
/// - no sample concave: [`EdgeRead::Sampled`], cut in as the pin reads it;
/// - a sample concave: [`EdgeRead::Stands`];
/// - the pin's own failures, established: no radial partner, a normal proved to have no
///   value (its enclosure the zero vector), an edge with no curve: [`EdgeRead::Failed`],
///   which the pin takes as passed (`cut_into`'s doc);
/// - what only scx cannot read, where the pin may read an answer: a face bounding material
///   on both sides or neither (its use outside the material not told), a sample not
///   resolved (a normal not enclosed, enclosures too wide to decide, a vanishing tangent),
///   a normal the reading refuses: [`EdgeRead::Stands`], the feature kept, never taken off
///   on uncertainty (t2 1221zzPD).
///
/// # Errors
///
/// The read's [`BodyqError::Cancelled`], [`BodyqError::Exhausted`] or
/// [`BodyqError::Defect`].
fn sector_read(read: Result<RadialSector, BodyqError>) -> Result<EdgeRead, BodyqError> {
    match read {
        Ok(RadialSector::Convex) => Ok(EdgeRead::Sampled),
        Ok(RadialSector::NoPartner | RadialSector::NoValue { .. }) => Ok(EdgeRead::Failed),
        Ok(_) | Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => Ok(EdgeRead::Stands),
        Err(e) => Err(e),
    }
}

/// The pin's sample count for the sector read (`convex_on_moved`).
const SECTOR_SAMPLES: u32 = 5;

/// Whether `feature` is cut into the material at the moved face `moved` (the pin's
/// `cut_into` and `edges_cut_in`, #33990): each edge between `moved` and a face of
/// `feature` read by its whole-length proof ([`proof_read`]), or where that does not decide
/// by the pin's sector read ([`sector_read`]); at least one such edge. Every edge is read: a
/// concave one keeps the feature also where another's read failed before it (the pin, which
/// stops at its first failure, takes that feature off: scx keeps material it has read
/// concave).
///
/// # Errors
///
/// [`BodyqError::Cancelled`] for `stop`, [`BodyqError::Exhausted`] where `budget` runs out
/// (part-way through a feature too, at each proof piece and each sector sample),
/// [`BodyqError::Defect`]: none of them takes a feature off.
fn cut_into(
    body: &Brep,
    moved: FaceId,
    feature: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CutIn, BodyqError> {
    let Some(face) = body.face(moved) else {
        return Ok(CutIn::Stands);
    };
    let tangent = crate::blends::PIN_TANGENCY_DEG.to_radians();
    let (mut met, mut sampled, mut failed, mut unseen) = (false, false, false, false);
    for u in face.uses() {
        let e = u.edge();
        if !e.fins().any(|fin| feature.contains(&fin.face)) {
            continue;
        }
        let proved = proof_read(convex_along(body, e.id(), tangent, budget, stop))?;
        let read = match proved {
            Some(read) => read,
            None => sector_read(radial_sector(
                body,
                e.id(),
                moved,
                SECTOR_SAMPLES,
                tangent,
                budget,
                stop,
            ))?,
        };
        // An edge proved convex settles its own side; a smooth one, and one read at samples
        // (which take smooth for convex), only with the way its face goes on.
        // perf: that face enclosed against the moved face's old surface, a unit a piece.
        if matches!(read, EdgeRead::Smooth | EdgeRead::Sampled) {
            for n in e.fins().filter(|n| feature.contains(&n.face)) {
                match runs_out(body, moved, n.face, budget, stop)? {
                    RunsOut::No => {}
                    RunsOut::Yes => return Ok(CutIn::Stands),
                    RunsOut::Unseen => unseen = true,
                }
            }
        }
        match read {
            EdgeRead::Cut | EdgeRead::Smooth => {}
            EdgeRead::Sampled => sampled = true,
            EdgeRead::Failed => failed = true,
            EdgeRead::Stands => return Ok(CutIn::Stands),
        }
        met = true;
    }
    Ok(match (met, sampled || failed || unseen) {
        (false, _) => CutIn::Stands,
        (true, false) => CutIn::Proved,
        (true, true) => CutIn::Read {
            sampled,
            failed,
            unseen,
        },
    })
}

/// The features the move of each face onto its surface in `moved` passes whole (module
/// docs), the faces of `excluded` (the blends that follow) never among them; in the order
/// found, each feature's faces from the one beside the moved face outward (the pin's
/// `passed_features`), each with how it read at the moved face ([`CutIn::Proved`] or
/// [`CutIn::Read`]).
///
/// # Errors
///
/// As [`cut_into`]: a stop, a spent `budget` or a defect, never a feature taken on them.
pub(crate) fn passed_features(
    body: &Brep,
    moved: &[(FaceId, Surface)],
    excluded: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Vec<FaceId>, CutIn)>, BodyqError> {
    let tolerance = body.resolution().zone().mm();
    let mut found: Vec<(Vec<FaceId>, CutIn)> = Vec::new();
    for (m, surface) in moved {
        let Some((at, outward)) = outward_normal(body, *m) else {
            continue;
        };
        // Each face's proof is made when the walk from the moved face's neighbours reaches
        // it, once: the features are the pin's, which proves every face of the body first.
        let mut proved: BTreeMap<FaceId, bool> = BTreeMap::new();
        let mut beyond = |f: FaceId, found: &[(Vec<FaceId>, CutIn)]| -> bool {
            if moved.iter().any(|(g, _)| *g == f)
                || excluded.contains(&f)
                || found.iter().any(|(c, _)| c.contains(&f))
            {
                return false;
            }
            // perf: one box proof per face beside a drafted face (and per face joined to one
            // past it), on every draft through scx-offset (PF1748).
            *proved.entry(f).or_insert_with(|| {
                body.face(f)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_some_and(|b| beyond_surface(surface, at, outward, &b, tolerance))
                    || planar_face_beyond_plane(body, f, surface, at, outward, tolerance)
            })
        };
        let beside = neighbours(body, *m);
        // joined through their edges, from those beside the moved face
        let mut seen: Vec<FaceId> = Vec::new();
        for start in body.faces().map(scx_brep::Face::id) {
            if !beside.contains(&start) || seen.contains(&start) || !beyond(start, &found) {
                continue;
            }
            let mut feature = vec![start];
            seen.push(start);
            let mut next = 0;
            while let Some(&f) = feature.get(next) {
                next += 1;
                for g in neighbours(body, f) {
                    if !seen.contains(&g) && beyond(g, &found) {
                        seen.push(g);
                        feature.push(g);
                    }
                }
            }
            // perf: one convexity proof per edge between the moved face and a feature past
            // its new surface, charged to `budget`, and where one does not decide the pin's
            // five-sample sector read, one unit a sample (pin #33990).
            match cut_into(body, *m, &feature, budget, stop)? {
                CutIn::Stands => {}
                read => found.push((feature, read)),
            }
        }
    }
    Ok(found)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_bodyq::{BodyqRefusal, BodyqUnsupported};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeId, Entity};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// `a` joined with or cut by `b`.
    fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let d = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&d)).unwrap().body
    }

    /// The block `[0, 20] x [0, 20] x [0, 10]`.
    fn block() -> Brep {
        let d = Document::default();
        scx_make::block(
            &Frame::WORLD,
            [20.0, 20.0, 10.0].map(mm),
            &mut PlainCx::new().cx(&d),
        )
        .unwrap()
        .body
    }

    /// The faces of `b` whose boxes lie in `[lo, hi]`.
    fn faces_in(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
        b.faces()
            .filter(|f| {
                f.bounding_box().is_some_and(|x| {
                    let (a, z) = (x.min(), x.max());
                    a.x >= lo[0] - 1e-3
                        && a.y >= lo[1] - 1e-3
                        && a.z >= lo[2] - 1e-3
                        && z.x <= hi[0] + 1e-3
                        && z.y <= hi[1] + 1e-3
                        && z.z <= hi[2] + 1e-3
                })
            })
            .map(scx_brep::Face::id)
            .collect()
    }

    /// The side `x = 20` of `b`.
    fn side(b: &Brep) -> FaceId {
        let got = faces_in(b, [20.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
        assert_eq!(got.len(), 1, "{got:?}");
        got[0]
    }

    /// The block with a boss r 4 standing on its side `x = 20` out to `x = 23` about
    /// `(y, z) = (10, 5)`, and the boss's faces (its wall and end).
    fn bossed() -> (Brep, Vec<FaceId>) {
        let d = Document::default();
        let axis = Frame::new(Point3::new(20.0, 10.0, 5.0), Vec3::X, Vec3::Y).unwrap();
        let boss = scx_make::cylinder(&axis, mm(4.0), mm(3.0), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let body = boolean_of(&block(), &boss, BooleanOp::Union);
        let feature = faces_in(&body, [20.0, 6.0, 1.0], [23.0, 14.0, 9.0])
            .into_iter()
            .filter(|&f| f != side(&body))
            .collect::<Vec<_>>();
        assert_eq!(feature.len(), 2, "{feature:?}");
        (body, feature)
    }

    /// The block with a slot `[18, 20] x [8, 12]` cut into its side `x = 20` from `z = 2` up
    /// through the top, and the slot's four faces: three edges (lines between planes) with
    /// the side.
    fn slotted() -> (Brep, Vec<FaceId>) {
        let d = Document::default();
        let at = Frame::new(Point3::new(18.0, 8.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        let slot = scx_make::block(&at, [4.0, 4.0, 9.0].map(mm), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let body = boolean_of(&block(), &slot, BooleanOp::Subtract);
        let feature = faces_in(&body, [18.0, 8.0, 2.0], [20.0, 12.0, 10.0]);
        assert_eq!(feature.len(), 4, "{feature:?}");
        (body, feature)
    }

    fn read(body: &Brep, feature: &[FaceId], budget: &mut Budget) -> Result<CutIn, BodyqError> {
        cut_into(body, side(body), feature, budget, &Stop::new())
    }

    /// The pin's success branch, proved: a slot's walls meet the side convex; a boss's wall
    /// meets it concave, and stays.
    #[test]
    fn a_slot_is_cut_in_and_a_boss_stands() {
        let (slotted, slot) = slotted();
        assert_eq!(
            read(&slotted, &slot, &mut Budget::unlimited()),
            Ok(CutIn::Proved)
        );
        let (bossed, boss) = bossed();
        assert_eq!(
            read(&bossed, &boss, &mut Budget::unlimited()),
            Ok(CutIn::Stands)
        );
    }

    /// A wall r 10 about the origin that runs smoothly into one r 3 inside it: the edge is
    /// tangent, no point read of the small wall is past the large one, and two cylinders are
    /// not enclosed against each other. The feature is cut in, and not called proved.
    #[test]
    fn a_smooth_wall_not_enclosed_is_cut_in_unproved() {
        use scx_num::fmath::{cos, sin};
        use scx_num::frame::Sense;
        use scx_num::vector2d::Point2;
        use scx_planar::{Region, Segment};
        let d = Document::default();
        let on = |c: Point2, r: f64, deg: f64| {
            let a = deg.to_radians();
            Point2::new(c.x + r * cos(a), c.y + r * sin(a))
        };
        let (big, small) = (Point2::new(0., 0.), on(Point2::new(0., 0.), 7., 30.));
        let (from, joint, to) = (on(big, 10., -60.), on(big, 10., 30.), on(small, 3., 120.));
        let outline = vec![
            Segment::arc(big, from, joint, Sense::Forward),
            Segment::arc(small, joint, to, Sense::Forward),
            Segment::line(to, from),
        ];
        let region = Region::new(outline, vec![], d.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.), mm(5.));
        let made =
            scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&d)).unwrap();
        let wall = |r: f64| {
            made.body
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9)
                })
                .unwrap()
                .id()
        };
        let got = cut_into(
            &made.body,
            wall(10.),
            &[wall(3.)],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let unproved = CutIn::Read {
            sampled: false,
            failed: false,
            unseen: true,
        };
        assert_eq!(got, Ok(unproved));
    }

    /// A budget spent, before the first edge or part-way through a feature, and a stop, end
    /// the read: never a feature taken off on them (t2 1221zzNP: a zero budget read the
    /// boss's concave joint as passed).
    #[test]
    fn a_spent_budget_or_a_stop_takes_nothing_off() {
        let (bossed, boss) = bossed();
        assert!(matches!(
            read(&bossed, &boss, &mut Budget::new(0)),
            Err(BodyqError::Exhausted { .. })
        ));
        let (slotted, slot) = slotted();
        // a line between two planes is one unit: the first edge reads, the next runs out
        assert!(matches!(
            read(&slotted, &slot, &mut Budget::new(1)),
            Err(BodyqError::Exhausted { .. })
        ));
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            cut_into(
                &bossed,
                side(&bossed),
                &boss,
                &mut Budget::unlimited(),
                &stop
            ),
            Err(BodyqError::Cancelled)
        );
    }

    /// The proof's answers as the pin's predicate: tangent is smooth (the pin's dots are
    /// zero, and it takes that as cut in); a concave piece anywhere keeps the feature; what does not decide goes to
    /// the sector read; a stop, a spent budget or a defect goes up.
    #[test]
    fn the_proof_reads_as_the_pin_s_predicate() {
        let ok = |c| proof_read(Ok(c));
        assert_eq!(ok(ConvexAlong::Convex), Ok(Some(EdgeRead::Cut)));
        assert_eq!(ok(ConvexAlong::Tangent), Ok(Some(EdgeRead::Smooth)));
        assert_eq!(ok(ConvexAlong::Concave), Ok(Some(EdgeRead::Stands)));
        let mixed = ConvexAlong::Mixed {
            convex: 0.0,
            concave: 1.0,
        };
        assert_eq!(ok(mixed), Ok(Some(EdgeRead::Stands)));
        assert_eq!(ok(ConvexAlong::Undecided { at: 0.5 }), Ok(None));
        let more = BodyqError::Unsupported(BodyqUnsupported::NonManifold {
            at: Entity::Edge(EdgeId::from_raw(0)),
        });
        assert_eq!(proof_read(Err(more)), Ok(None));
        let one = BodyqError::Refused(BodyqRefusal::Tolerance);
        assert_eq!(proof_read(Err(one)), Ok(None));
        assert_eq!(
            proof_read(Err(BodyqError::Cancelled)),
            Err(BodyqError::Cancelled)
        );
    }

    /// The pin's sector read as an edge's answer: no sample concave is cut in, sampled; a
    /// concave sample keeps the feature; the pin's own failures (no radial partner, a value
    /// missing at a sample) are cut in as the pin takes them; what only scx cannot read (no
    /// material side told, a sample not resolved, a normal the reading refuses) keeps the
    /// feature; a stop, a spent budget or a defect goes up.
    #[test]
    fn the_sector_read_maps_the_pin_s_branches() {
        let ok = |r| sector_read(Ok(r));
        assert_eq!(ok(RadialSector::Convex), Ok(EdgeRead::Sampled));
        assert_eq!(ok(RadialSector::Concave { at: 0.5 }), Ok(EdgeRead::Stands));
        assert_eq!(ok(RadialSector::NoPartner), Ok(EdgeRead::Failed));
        assert_eq!(ok(RadialSector::NoValue { at: 0.5 }), Ok(EdgeRead::Failed));
        let face = FaceId::from_raw(0);
        assert_eq!(ok(RadialSector::NoMaterial { face }), Ok(EdgeRead::Stands));
        assert_eq!(
            ok(RadialSector::Unresolved { at: 0.5 }),
            Ok(EdgeRead::Stands)
        );
        let refused = BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        });
        assert_eq!(sector_read(Err(refused)), Ok(EdgeRead::Stands));
        let more = BodyqError::Unsupported(BodyqUnsupported::NonManifold {
            at: Entity::Edge(EdgeId::from_raw(0)),
        });
        assert_eq!(sector_read(Err(more)), Ok(EdgeRead::Stands));
        for e in [BodyqError::Cancelled, BodyqError::Exhausted { limit: 0 }] {
            assert_eq!(sector_read(Err(e)), Err(e));
        }
    }

    /// A readable edge of four faces: the block `[0, 20] x [0, 20] x [0, 10]` joined along its
    /// edge `x = y = 20` to the block `[20, 40] x [20, 40] x [0, 10]`. The proof refuses an
    /// edge of more than two faces; the pin's radial read takes the side `x = 20`'s use and
    /// its partner across the outside, the other block's wall `y = 20`, and finds the corner
    /// between them concave (their normals out of the material lean into each other's face):
    /// the other block stands. The fin next to it the other way, its own block's wall `y = 20`
    /// (`x <= 20`, across the material), would read convex.
    #[test]
    fn an_edge_of_four_faces_reads_its_partner_across_the_outside() {
        let d = Document::default();
        let at = Frame::new(Point3::new(20.0, 20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let other = scx_make::block(&at, [20.0, 20.0, 10.0].map(mm), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let body = boolean_of(&block(), &other, BooleanOp::Union);
        let side = side(&body);
        let pinch: Vec<_> = body
            .edges()
            .filter(|e| e.fins().len() == 4)
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(pinch.len(), 1, "{pinch:?}");
        let wall = faces_in(&body, [20.0, 20.0, 0.0], [40.0, 20.0, 10.0]);
        assert_eq!(wall.len(), 1, "{wall:?}");
        let mut budget = Budget::unlimited();
        let tangent = crate::blends::PIN_TANGENCY_DEG.to_radians();
        assert!(matches!(
            radial_sector(&body, pinch[0], side, 5, tangent, &mut budget, &Stop::new()),
            Ok(RadialSector::Concave { .. })
        ));
        assert_eq!(budget.used(), 1);
        assert_eq!(
            read(&body, &wall, &mut Budget::unlimited()),
            Ok(CutIn::Stands)
        );
    }
}
