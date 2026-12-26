// Written for solidcorex. Apache-2.0.
//! PF6815: which pieces of two nets are matched by their rims, and that a film is proved
//! against the partner's trimmed piece, not its surface ([`crate::film`]). The pieces are the
//! tops of slabs whose tops are nets; the Boolean is `scx-make`'s `tests/refit_wall_notch.rs`.

use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, FaceId};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

use crate::film::{apart, rim, stand_apart};
use crate::{BooleanError, BooleanOp, boolean};

fn rectangle(x: [f64; 2], y: [f64; 2]) -> Vec<Segment> {
    let p = [(x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1])];
    let at = |i: usize| Point2::new(p[i % 4].0, p[i % 4].1);
    (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect()
}

/// The slab `width` by 1 with the rectangular `holes`, its top a net at height `z`, with the
/// top's id.
fn slab(width: f64, z: f64, holes: Vec<Vec<Segment>>) -> (Brep, FaceId) {
    let doc = Document::default();
    let outer = rectangle([0.0, width], [0.0, 1.0]);
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(z - 1.0), Length::from_mm(z));
    let body = extrude(&region, &frame, span, &doc).unwrap().body;
    let top = body
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| u.start().point().z == z)
        })
        .unwrap()
        .id();
    (nurbs_twin_of(&body, &[top]).unwrap().body, top)
}

fn film(a: &(Draft, FaceId), b: &(Draft, FaceId)) -> Result<Option<f64>, BooleanError> {
    let pieces = [a, b].map(|(d, f)| (d.face(*f).unwrap(), *f));
    let covers = apart(pieces, 1e-5, &mut Budget::unlimited(), &Stop::new())?;
    Ok(covers.map(|c| c.bound()))
}

fn drafted((body, top): (Brep, FaceId)) -> (Draft, FaceId) {
    (body.edit(), top)
}

#[test]
fn a_film_is_proved_up_to_the_resolution() {
    let base = drafted(slab(1.0, 1.0, vec![]));
    let under = film(&base, &drafted(slab(1.0, 1.0 + 9.9e-6, vec![]))).unwrap();
    assert!((9.899e-6..=1e-5).contains(&under.unwrap()), "{under:?}");
    let over = film(&base, &drafted(slab(1.0, 1.0 + 1.01e-5, vec![]))).unwrap();
    assert_eq!(over, None);
}

/// Two equal planes, a small hole in one: every point of each is on the other's plane, and only
/// the trim tells that over the hole there is no partner.
#[test]
fn a_hole_the_partner_lacks_is_no_film_and_no_match() {
    let hole = rectangle([0.4, 0.41], [0.7, 0.71]);
    let whole = drafted(slab(1.0, 1.0, vec![]));
    let holed = drafted(slab(1.0, 1.0, vec![hole]));
    assert_eq!(film(&whole, &holed).unwrap(), None);
    assert_eq!(film(&holed, &whole).unwrap(), None);
    let rims = [&whole, &holed].map(|(d, f)| rim(d.face(*f).unwrap(), false).unwrap());
    assert_eq!(rims.each_ref().map(Vec::len), [1, 2]);
}

/// The same hole in both, square to the parameters or slanted: a film in truth, but a rim away
/// from the piece's outer sides asks for more boxes than a cover has. None is claimed and no
/// box is read.
#[test]
fn a_hole_both_have_is_declined_before_a_box_is_read() {
    let slanted = || {
        let p = [(0.5, 0.4), (0.6, 0.5), (0.5, 0.6), (0.4, 0.5)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect()
    };
    for hole in [rectangle([0.4, 0.5], [0.6, 0.7]), slanted()] {
        let [a, b] = [1.0, 1.0 + 1e-6].map(|z| drafted(slab(1.0, z, vec![hole.clone()])));

        let pieces = [&a, &b].map(|(d, f)| (d.face(*f).unwrap(), *f));
        let mut budget = Budget::unlimited();
        assert_eq!(
            apart(pieces, 1e-5, &mut budget, &Stop::new())
                .unwrap()
                .map(|c| c.bound()),
            None
        );
        assert_eq!(budget.used(), 0);
    }
}

#[test]
fn an_overhang_on_the_same_plane_is_no_film() {
    let short = drafted(slab(1.0, 1.0, vec![]));
    let long = drafted(slab(1.0 + 1e-3, 1.0, vec![]));
    assert_eq!(film(&short, &long).unwrap(), None);
    assert_eq!(film(&long, &short).unwrap(), None);
}

/// A rim read from the other side runs backwards with every edge turned over, so a piece is
/// never matched with what lies past its own rim.
#[test]
fn a_rim_tells_its_piece_from_the_other_side_of_its_edges() {
    let (d, f) = drafted(slab(1.0, 1.0, vec![]));
    let face = d.face(f).unwrap();
    let (own, turned) = (rim(face, false).unwrap(), rim(face, true).unwrap());
    assert_ne!(own, turned);
    let mut back = own[0].clone();
    back.reverse();
    let first = back
        .iter()
        .enumerate()
        .min_by_key(|(_, (e, _))| *e)
        .unwrap()
        .0;
    back.rotate_left(first);
    let back: Vec<_> = back.into_iter().map(|(e, s)| (e, !s)).collect();
    assert_eq!(turned, vec![back]);
}

/// A closed wall uses its seam twice: its rim does not tell its piece alone.
#[test]
fn a_closed_wall_is_not_matched_by_its_rim() {
    let doc = Document::default();
    let rod = cylinder(
        &Frame::WORLD,
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let wall = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let twin = nurbs_twin_of(&rod, &[wall]).unwrap().body.edit();
    assert_eq!(rim(twin.face(wall).unwrap(), false), None);
}

/// A block 10 by 4 and 5 high under an arc `rise` high over its top, with the arc's face, a net.
fn arched(rise: f64) -> (Brep, FaceId) {
    let doc = Document::default();
    let at = Point2::new;
    // The circle through the arc's two ends and its crown.
    let r = (25.0 + rise * rise) / (2.0 * rise);
    let segs = vec![
        Segment::line(at(0.0, 5.0), at(0.0, 0.0)),
        Segment::line(at(0.0, 0.0), at(10.0, 0.0)),
        Segment::line(at(10.0, 0.0), at(10.0, 5.0)),
        Segment::arc(
            at(5.0, 5.0 + rise - r),
            at(10.0, 5.0),
            at(0.0, 5.0),
            scx_num::frame::Sense::Forward,
        ),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    let body = extrude(&region, &Frame::WORLD, span, &doc).unwrap().body;
    let arch = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    (nurbs_twin_of(&body, &[arch]).unwrap().body, arch)
}

/// PF8353: a proved bound is no film. Two arched walls that touch along both rims and part by
/// 5e-6 between them stand apart; a wall and its own copy do not, though a bound is proved.
#[test]
fn walls_stand_apart_inside_though_their_rims_touch() {
    let base = arched(1.0);
    for (rise, open) in [(1.0, false), (1.0 + 5e-6, true)] {
        let other = arched(rise);
        let whole = [&base, &other].map(|(b, f)| b.face(*f).unwrap());
        let drafts = [&base, &other].map(|(b, f)| (b.edit(), *f));
        let pieces = drafts.each_ref().map(|(d, f)| d.face(*f).unwrap());
        let bound = film(&drafts[0], &drafts[1]).unwrap();
        assert!(bound.is_some(), "{rise}: no bound");
        let read = stand_apart(pieces, whole, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(read.unwrap(), open, "{rise}");
    }
}

/// The block 1 by 1 from z = `low` to 1 with its top a net, parted at x = 0.6 or whole, with the
/// first top's id.
fn topped(parted: bool, low: f64) -> (Brep, FaceId) {
    topped_on(&[[0.0, low], [1.0, low]], parted)
}

/// [`topped`] on a section that goes round `foot`, from the block's left side to its right.
fn topped_on(foot: &[[f64; 2]], parted: bool) -> (Brep, FaceId) {
    let doc = Document::default();
    let at = Point2::new;
    let mut ring: Vec<_> = foot.iter().map(|p| at(p[0], p[1])).collect();
    ring.push(at(1.0, 1.0));
    if parted {
        ring.push(at(0.6, 1.0));
    }
    ring.push(at(0.0, 1.0));
    let ends = ring.iter().zip(ring.iter().cycle().skip(1));
    let segs = ends.map(|(&p, &q)| Segment::line(p, q)).collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // The section's y is up: the block runs along -y of the world.
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let body = extrude(&region, &frame, span, &doc).unwrap().body;
    let tops: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - 1.0).abs() < 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 1 + usize::from(parted));
    (nurbs_twin_of(&body, &tops).unwrap().body, tops[0])
}

/// The whole block with a bump `high` on its top, strictly inside (0.30, 0.40) of each of the
/// top's ways: one control point of a cubic net on five more knots, which only this net has.
fn bumped(high: f64) -> (Brep, FaceId) {
    let (body, top) = topped(false, 0.0);
    let Surface::Nurbs(net) = body.face(top).unwrap().surface() else {
        panic!("a net")
    };
    let mut fine = net.as_ref().clone();
    // The control point 4 each way: its function's five knots are the ones put in.
    for axis in [ParamAxis::U, ParamAxis::V] {
        fine = fine.elevate(axis, 3 - fine.degree(axis)).unwrap();
        let (lo, hi) = (fine.knots(axis)[0], *fine.knots(axis).last().unwrap());
        for part in [0.30, 0.325, 0.35, 0.375, 0.40] {
            fine = fine.insert_knot(axis, lo + (hi - lo) * part, 1).unwrap();
        }
    }
    // Its largest value is 2/3 each way.
    let mut points = fine.points().clone();
    points.row_mut(4).unwrap()[4][2] += high * 9.0 / 4.0;
    let fine = fine.with_points(points).unwrap();
    let mut draft = body.edit();
    draft
        .restate_surface(top, Surface::Nurbs(fine.into()), 0.0)
        .unwrap();
    (draft.finish(&Document::default()).unwrap().0, top)
}

/// PF8353: a bump of one net between the points the other is read at. From the net that has it
/// it is read, from the other it is not: the read is a sample, and what it does not see the
/// result owes ([`a_bump_no_point_reads_is_owed_by_the_result`]).
#[test]
fn a_bump_between_the_points_is_read_from_its_own_net_only() {
    let (flat, bump) = (topped(false, 0.0), bumped(2e-6));
    for (pair, open) in [([&flat, &bump], false), ([&bump, &flat], true)] {
        let whole = pair.map(|(b, f)| b.face(*f).unwrap());
        let drafts = pair.map(|(b, f)| (b.edit(), *f));
        let bound = film(&drafts[0], &drafts[1]).unwrap().unwrap();
        assert!((2e-6..1e-5).contains(&bound), "{bound}");
        let pieces = drafts.each_ref().map(|(d, f)| d.face(*f).unwrap());
        let read = stand_apart(pieces, whole, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(read.unwrap(), open);
    }
}

/// PF8353: the bump's block less the flat one and the other way round, the bump standing over
/// the flat top or sunk under it, and the flat top parted (an edge of it is asked inside the
/// other's top) or whole (points alone are). Each leaves an empty body, and none is silent: what
/// may have gone is recorded with its bound, or the body owes the proof that nothing did.
#[test]
fn a_bump_no_point_reads_is_owed_by_the_result() {
    let owe = Basis::Sampled {
        owed: Owed::FilmReadApart,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (parted, high) in [(true, 2e-6), (true, -2e-6), (false, 2e-6), (false, -2e-6)] {
            let ((flat, _), (bump, _)) = (topped(parted, 0.0), bumped(high));
            for (way, a, b) in [("flat first", &flat, &bump), ("bump first", &bump, &flat)] {
                let tag = format!("{proofs:?}, parted {parted}, {high}, {way}");
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let d = boolean(a, b, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                assert_eq!(d.body.faces().count(), 0, "{tag}");
                let owed = d.body.noted().contains(&owe);
                let bound: f64 = d.body.removed().iter().map(|r| r.bound).sum();
                // The bump's volume: a cubic basis function's mean, a quarter, each way.
                let bumps = 2e-6 * 9.0 / 4.0 * (0.1 / 4.0) * (0.1 / 4.0);
                assert!(owed || bound >= bumps, "{tag}: silent, bound {bound}");
                let m = mass(
                    &d.body,
                    &MassSpec::new(RelAccuracy::new(1e-9).unwrap()),
                    &mut scratch,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                assert_eq!(m.removed_owed, owed.then_some(Owed::FilmReadApart), "{tag}");
            }
        }
    }
}

/// PF8353: a block that runs 1 deeper than the other, less the one with a dent 2e-6 deep in its
/// top: the lower slab is left, and the cap that stood in the dent is not. The slab keeps a face
/// of the cap's kind, so nothing is refused; what went at the top is recorded or owed all the same.
#[test]
fn a_cap_left_out_beside_a_kept_slab_is_owed_too() {
    let owe = Basis::Sampled {
        owed: Owed::FilmReadApart,
    };
    let ((deep, _), (dented, _)) = (topped(false, -1.0), bumped(-2e-6));
    let cap = 2e-6 * 9.0 / 4.0 * (0.1 / 4.0) * (0.1 / 4.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let d = boolean(&deep, &dented, BooleanOp::Subtract, &mut cx).unwrap();
        let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
        let m = mass(
            &d.body,
            &spec,
            &mut scratch,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        assert!((m.volume - 1.0).abs() < 1e-6, "{proofs:?}: {}", m.volume);
        let owed = d.body.noted().contains(&owe);
        let bound: f64 = d.body.removed().iter().map(|r| r.bound).sum();
        assert!(owed || bound >= cap, "{proofs:?}: silent, bound {bound}");
        assert_eq!(
            m.removed_owed,
            owed.then_some(Owed::FilmReadApart),
            "{proofs:?}"
        );
    }
}

/// PF8353 with PF7598, one cut with a net and a mouth: the dent of
/// [`a_cap_left_out_beside_a_kept_slab_is_owed_too`], whose cap is in no record, and a rod's hole half
/// the resolution over the slab's bottom, between ends that lean, whose mouth is recorded by an
/// estimate. The body notes both debts and the record its own. The mass names the cap's, a volume it
/// has no figure for, before the estimate's, and so once the body is edited, saved and reloaded.
#[test]
fn a_dent_and_a_leaning_mouth_each_keep_their_debt() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    // The block of `topped` down to z = 0, and under it a foot whose ends lean out.
    let (deep, _) = topped_on(&[[0.0, 0.0], [-0.5, -1.0], [1.5, -1.0], [1.0, 0.0]], false);
    let (dented, _) = bumped(-2e-6);
    let r = 0.2;
    let over = -1.0 + r + 0.5 * doc.resolution().zone().mm();
    let axis = Frame::new(Point3::new(-2.0, -0.5, over), Vec3::X, Vec3::Y).unwrap();
    let rod = cylinder(&axis, mm(r), mm(5.0), &doc).unwrap();
    let [film, read] = [Owed::FilmLocal, Owed::FilmReadApart].map(|owed| Basis::Sampled { owed });
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut run = |a: &Brep, b: &Brep, op| {
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean(a, b, op, &mut cx).unwrap().body
        };
        let tool = run(&dented, &rod.body, BooleanOp::Union);
        assert!(tool.removed().is_empty());
        let cut = run(&deep, &tool, BooleanOp::Subtract);
        let saved = scx_record::encode(&cut).unwrap();
        let back = scx_record::decode(&saved, &doc, scx_record::Limits::default()).unwrap();
        let edited = back.edit().finish(&doc).unwrap().0;
        for body in [&cut, &back, &edited] {
            let debts: Vec<_> = body.removed().iter().map(|r| r.owed).collect();
            assert_eq!(debts, [Some(Owed::FilmLocal)], "{proofs:?}");
            assert_eq!(body.removed(), cut.removed(), "{proofs:?}");
            for note in [film, read] {
                assert!(body.noted().contains(&note), "{proofs:?}: {note:?}");
            }
            let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let m = mass(body, &spec, &mut scratch, &mut Budget::unlimited(), &stop).unwrap();
            assert_eq!(m.removed_owed, Some(Owed::FilmReadApart), "{proofs:?}");
        }
    }
}
