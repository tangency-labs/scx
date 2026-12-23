// Written for solidcorex. Apache-2.0.
//! What the face an emboss is put on leaves of a profile (PF6541, PF6657; ruling D105).
//!
//! The slab an emboss cuts its pieces from ends where the wall does, at its openings and its ends, and
//! a side of the slab is labelled with the wall's edges it stands along ([`Labels`]). Each face of a piece
//! is followed back through the Booleans: one that comes from such a side is where the profile was cut
//! off, by the faces across those of the edges the cut runs along ([`rims`]). A piece in several parts keeps those that stand on the wall
//! ([`landed`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqDefect, BodyqError, ContactError, PointClass, classify_point, faces_contact};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Carry, Changes, EdgeId, Face, FaceId, FaceSide, PartError, RegionId, carry};
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket, Short};

use super::footprint::Unread;
use super::rims::{self, Rims};
use super::{EmbossCause, Miss, Missed};

/// What a face of a step's body comes from. Where one lies on another it is the first of the two, so
/// a side of the profile flush with the wall's end is the profile's own.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum From {
    /// A side of a profile's prism.
    Sketch,
    /// The wall the profiles are put on, where the slab starts.
    Wall,
    /// The slab's other end: the wall's offset by the depth.
    Cap,
    /// Faces of the body across the wall's edges: the slab's side along these.
    Beside(BTreeSet<EdgeId>),
}

/// What each face of a body comes from.
pub(super) type Labels = BTreeMap<FaceId, From>;

struct Origins;

impl Carry<From> for Origins {
    fn split(&self, from: &From) -> Option<From> {
        Some(from.clone())
    }

    /// A face made of several. Where a side of the profile runs flush with the wall's end and steps
    /// out past it, the face there is made of the side and of the cut: it is a cut. One made of
    /// several cuts is along the edges of them all.
    fn merge(&self, values: &[&From]) -> Option<From> {
        if values.contains(&&From::Wall) {
            return Some(From::Wall);
        }
        let mut cuts = values.iter().filter_map(|v| match v {
            From::Beside(edges) => Some(edges),
            _ => None,
        });
        if let Some(first) = cuts.next() {
            let all = first.iter().chain(cuts.flatten()).copied();
            return Some(From::Beside(all.collect()));
        }
        values.iter().min().map(|v| (*v).clone())
    }

    fn coincident(&self, onto: Option<&From>, from: &From) -> Option<From> {
        Some(match (onto, from) {
            (Some(From::Beside(a)), From::Beside(b)) => From::Beside(a.union(b).copied().collect()),
            (Some(onto), _) => onto.min(from).clone(),
            (None, _) => from.clone(),
        })
    }

    fn offset(&self, from: &From) -> Option<From> {
        Some(from.clone())
    }
}

/// The labels of a step's result: `own` the edited body's, `with` the other operands' in order.
pub(super) fn traced(changes: &Changes, own: &Labels, with: &[&Labels]) -> Labels {
    let operands: Vec<&Labels> = core::iter::once(own).chain(with.iter().copied()).collect();
    carry(&changes.faces, own, &operands, &Origins)
}

/// The faces of `body` that cut `piece` off, each with a point of the cut it makes. `rims` are the edges of
/// `body` the slab's sides are labelled with.
///
/// # Errors
///
/// How a cut lies to those edges is not read: the work ran out or was stopped, a query failed, or a
/// stretch of it is not told to be along one of them.
pub(super) fn clips(
    (piece, faces): (&Brep, &Labels),
    (body, rims): (&Brep, &Rims),
    tol: f64,
    cx: &Cx<'_>,
) -> Result<BTreeMap<FaceId, Point3>, Unread> {
    let mut out = BTreeMap::new();
    for f in piece.faces() {
        if let Some(From::Beside(edges)) = faces.get(&f.id()) {
            for (by, at) in rims::cutters(f, edges, rims, body, tol, cx)? {
                out.entry(by).or_insert(at);
            }
        }
    }
    Ok(out)
}

/// The parts of `piece`, a prism met with the slab, that stand on the wall over an area, with their
/// labels; `None` where no part does. The slab starts at the wall, so such a part has a patch of the
/// slab's own start for a face. A prism that leans on the face can pass an opening's far side above
/// or below the face alone, and that part adds or removes nothing of the letter's.
///
/// # Errors
///
/// The parts are not told apart from the rest ([`Brep::part`]).
pub(super) fn landed(
    piece: Brep,
    mut faces: Labels,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Labels)>, PartError> {
    let kept: BTreeSet<RegionId> = piece
        .faces()
        .filter(|f| faces.get(&f.id()) == Some(&From::Wall))
        .flat_map(solids)
        .collect();
    if kept.is_empty() {
        return Ok(None);
    }
    if piece.lumps().all(|r| kept.contains(&r)) {
        return Ok(Some((piece, faces)));
    }
    let kept: Vec<RegionId> = kept.into_iter().collect();
    // Faces keep their ids in it.
    let (part, _) = piece.part(&kept, cx.doc)?;
    faces.retain(|&f, _| part.face(f).is_some());
    Ok(Some((part, faces)))
}

/// The solids a face bounds.
pub(super) fn solids(f: Face<'_>) -> impl Iterator<Item = RegionId> {
    [FaceSide::Front, FaceSide::Back]
        .map(|s| f.shell(s).region())
        .into_iter()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
}

/// Why and where a profile whose prism is `prism` has none of the `wall` of `body` under it.
///
/// # Errors
///
/// [`EmbossCause::Interrupted`] where the search ran out of work or was stopped,
/// [`EmbossCause::Unsettled`] where what it found does not say on which side of `tol` the gap is, both
/// with the nearest point it reached; [`EmbossCause::Fit`] for a prism or a wall it does not take.
pub(super) fn missed(
    profile: usize,
    prism: &Brep,
    body: &Brep,
    wall: &[FaceId],
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Missed, EmbossCause> {
    let sides: Vec<FaceId> = prism.faces().map(Face::id).collect();
    let near = Aim::Width(tol);
    let found = match faces_contact(prism, &sides, body, wall, near, &mut cx.budget(), cx.stop) {
        Ok(found) => found,
        Err(ContactError::Short { reached, why }) => {
            let at = reached.witness.map(|w| w.a.point);
            let why = match why {
                Short::Exhausted(e) => e.into(),
                Short::Stopped => BodyqError::Cancelled,
                // The parts left are too small to cut: the bracket stands as it is.
                Short::Precision => return placed(profile, at, reached.gap, tol),
                _ => {
                    let face = wall.first().copied().unwrap_or(FaceId::from_raw(0));
                    BodyqError::Defect(BodyqDefect::Surface { face })
                }
            };
            return Err(EmbossCause::Interrupted { profile, at, why });
        }
        Err(ContactError::Query(e)) => return Err(EmbossCause::Fit(e)),
    };
    let at = found.witness.map(|w| w.a.point);
    placed(profile, at, found.gap, tol)
}

/// A miss by what is proved of the gap between the profile and the wall, `at` the nearest point found.
fn placed(
    profile: usize,
    at: Option<Point3>,
    gap: Bracket,
    tol: f64,
) -> Result<Missed, EmbossCause> {
    let why = match gap.exceeds(tol) {
        Some(true) => Miss::Off,
        Some(false) => Miss::Sliver,
        None => return Err(EmbossCause::Unsettled { profile, at }),
    };
    Ok(Missed { profile, at, why })
}

/// Where the profiles' pieces joined to or cut from the body touch it, or one another, along a line
/// alone: an edge of more than two faces.
pub(super) fn contact<C>(done: &Done<C>) -> Option<Point3> {
    done.body
        .edges()
        .filter(|e| e.fins().len() > 2)
        .find_map(rims::middle)
}

/// Whether `at` is in `piece` or on it.
pub(super) fn holds(
    piece: &Brep,
    at: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, BodyqError> {
    let of = classify_point(piece, at, budget, cx.stop)?;
    Ok(of != PointClass::In(piece.outside().id()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    const TOL: f64 = 1e-5;

    fn part(foot: Point3, axis: Vec3, r: f64, doc: Document) -> Brep {
        let on = Frame::new(foot, axis, Vec3::Z.cross(axis) + Vec3::X * axis.z).unwrap();
        let (r, l) = (Length::from_mm(r), Length::from_mm(4.0));
        scx_make::cylinder(&on, r, l, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A rod of radius 1 along z and one of radius 0.5 across it, `gap` clear of it, and the first's wall.
    fn rods(gap: f64, doc: Document) -> (Brep, Brep, Vec<FaceId>) {
        let wall = part(Point3::new(0.0, 0.0, -2.0), Vec3::Z, 1.0, doc);
        let prism = part(Point3::new(1.5 + gap, -2.0, 0.0), Vec3::Y, 0.5, doc);
        let face = wall
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap()
            .id();
        (prism, wall, vec![face])
    }

    #[test]
    fn a_miss_is_called_by_both_ends_of_the_gap() {
        let at = Some(Point3::new(1.0, 2.0, 3.0));
        let of = |lo: f64, hi: f64| placed(4, at, Bracket::new(lo * TOL, hi * TOL).unwrap(), TOL);
        let missed = |why| {
            Ok(Missed {
                profile: 4,
                at,
                why,
            })
        };
        assert_eq!(of(1.01, 1.9), missed(Miss::Off));
        assert_eq!(of(0.6, 1.0), missed(Miss::Sliver));
        let unsettled = Err(EmbossCause::Unsettled { profile: 4, at });
        for (lo, hi) in [(0.6, 1.3), (0.0, f64::INFINITY), (1.0, 1.2)] {
            assert_eq!(of(lo, hi), unsettled, "{lo} {hi}");
        }
    }

    /// Two crossed rods at gaps about the resolution: what is said of each is true, and one that is not
    /// told is unsettled, with a point by the gap.
    #[test]
    fn a_gap_about_the_resolution_is_told_truly_or_not_at_all() {
        let doc = Document::default();
        for times in [0.0, 0.3, 0.6, 0.9, 1.0, 1.1, 1.5, 1.9, 2.5, 100.0] {
            let (prism, wall, faces) = rods(times * TOL, doc);
            let got = missed(1, &prism, &wall, &faces, TOL, &PlainCx::new().cx(&doc));
            let at = match got {
                Ok(Missed { at, why, .. }) => {
                    let right = if times > 1.0 { Miss::Off } else { Miss::Sliver };
                    assert_eq!(why, right, "{times}");
                    at
                }
                Err(EmbossCause::Unsettled { profile: 1, at }) => {
                    assert!((0.0..=2.0).contains(&times), "{times}");
                    at
                }
                Err(e) => panic!("{times}: {e:?}"),
            };
            let off = at.unwrap() - Point3::new(1.0 + times * TOL, 0.0, 0.0);
            assert!(off.length() < 0.02, "{times}: {off:?}");
        }
    }

    #[test]
    fn an_interrupted_search_is_no_miss() {
        let doc = Document::default();
        let (prism, wall, faces) = rods(1.0, doc);
        let stop = Stop::new();
        stop.set();
        let got = missed(
            2,
            &prism,
            &wall,
            &faces,
            TOL,
            &PlainCx::new().cx_stopping(&doc, &stop),
        );
        let Err(EmbossCause::Interrupted {
            profile: 2, why, ..
        }) = got
        else {
            panic!("{got:?}");
        };
        assert_eq!(why, BodyqError::Cancelled);
        let mut reached = 0;
        for limit in [0, 1, 4, 16, 64, 256] {
            let got = missed(
                2,
                &prism,
                &wall,
                &faces,
                TOL,
                &PlainCx::with_budget(limit).cx(&doc),
            );
            match got {
                Err(EmbossCause::Interrupted {
                    profile: 2,
                    at,
                    why,
                }) => {
                    assert_eq!(why, BodyqError::Exhausted { limit });
                    reached += usize::from(at.is_some());
                }
                Ok(Missed { why: Miss::Off, .. }) => assert!(limit > 4),
                got => panic!("{limit}: {got:?}"),
            }
        }
        assert!(reached > 0);
    }
}
