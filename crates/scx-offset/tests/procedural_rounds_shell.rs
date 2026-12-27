// Written for solidcorex. Apache-2.0.
//! Shells of bodies whose round lies on a spline wall (rows `PF4434`, `PF4435`, `PF8990`): the
//! round's stored support is not the record its wall lies on, being the wall's net run on past
//! its ends (the prism) or the revolution whose net the offset reads (the turned body). The
//! round moves in place with its walls (`crate::blends`, `on_support`).
//!
//! **Truth.** No kernel is in it. Every level section of the prism is its profile, moved in by
//! the wall and, at depth `h` under the top, by `r - sqrt(r^2 - (r - h)^2)` more on the cubic
//! side, the moved cubic running on straight past its ends; the volumes integrate its area
//! (Gauss, 40 points a piece). The turned body's integrate `pi rho^2` along its meridian, the
//! moved spline and the ball's arc (the same). The bodies unshelled: 2550.246945700 and
//! 5866.3479953.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, KindWhy, OffsetError, OffsetUnsupported, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_settings(Settings::new().with_proofs(proofs), f)
}

fn with_settings<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The prism: 20 wide, its back the cubic (20, 10), (15, 16), (5, 16), (0, 10), 10 high.
fn prism() -> Brep {
    let doc = Document::default();
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(15.0, 16.0),
            c2: p(5.0, 16.0),
            end: p(0.0, 10.0),
        },
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
    })
    .unwrap()
    .body
}

/// The turned body: the natural cubic spline (chord-length parameters) through (10, 0),
/// (12, 7), (7, 14), (8, 20) about the axis, between z 0 and 20.
fn turned() -> Brep {
    let doc = Document::default();
    let through = [p(10.0, 0.0), p(12.0, 7.0), p(7.0, 14.0), p(8.0, 20.0)];
    let fit = scx_planar::spline::fit_beziers(&through, scx_planar::spline::Closure::Open).unwrap();
    let mut outline = vec![Segment::line(p(0.0, 0.0), p(10.0, 0.0))];
    outline.extend(
        fit.iter()
            .map(|&[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end }),
    );
    outline.push(Segment::line(p(8.0, 20.0), p(0.0, 20.0)));
    outline.push(Segment::line(p(0.0, 20.0), p(0.0, 0.0)));
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::revolve(&region, &frame, Turn::Full, cx)
    })
    .unwrap()
    .body
}

/// The edges in the plane z = `z` that `pick` keeps (by whether they are straight).
fn level(b: &Brep, z: f64, pick: impl Fn(bool) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .iter()
                    .all(|&t| (curve.point(t).z - z).abs() < 1e-9)
                    && pick(straight(curve, interval.min(), interval.max()))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Whether the curve's middle lies on the chord of its ends.
fn straight(c: &scx_curve::Curve, a: f64, b: f64) -> bool {
    let (s, m, e) = (c.point(a), c.point(0.5 * (a + b)), c.point(b));
    (e - s).length() > 1e-6 && (m - s).cross(e - s).length() < 1e-9
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, section: Section, proofs: Proofs) -> Brep {
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// `b` with every face on a spline net.
fn twin(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The face in the plane z = 0.
fn bottom(b: &Brep) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.uses()
                .flat_map(|u| u.edge().geometry().ends)
                .all(|v| b.vertex(v).unwrap().point().z.abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// Shells `b` by `wall` (positive outward) and holds the result to `want` within `tol`, `faces`
/// faces and a clean Full check.
fn shells_to(
    b: &Brep,
    open: bool,
    wall: f64,
    proofs: Proofs,
    (want, tol): (f64, f64),
    faces: usize,
) {
    let open: Vec<FaceId> = open.then(|| bottom(b)).into_iter().collect();
    let made = with_cx(proofs, |cx| shell(b, &open, mm(wall), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("wall {wall} {proofs:?}: {e:?}"))
        .body;
    let v = vol(&made);
    assert!(
        (v - want).abs() <= tol,
        "wall {wall} {proofs:?}: {v} for {want}"
    );
    assert_eq!(made.faces().len(), faces, "wall {wall} {proofs:?}");
    let report = with_cx(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "wall {wall} {proofs:?}");
    assert!(
        report.is_clean() && report.undecided.is_empty(),
        "wall {wall} {proofs:?}: {:?} {:?}",
        report.list,
        report.undecided
    );
}

/// The zone, 1e-5 (the bodies' resolution), over the moved round's area, at most 160 mm2: what
/// the volume may be off where every point of the round is within the zone.
const ROUND: f64 = 1.6e-3;

/// `PF4434`: the cubic's top edge rounded 4, the round run on past both ends of the cubic wall.
/// The pin gives 958.4223002, 1653.0034887, 1262.0572829 and 1348.7709170. Rolled again on the
/// moved walls the round gave 958.6138, 1653.0143 and a refusal.
#[test]
fn a_spline_prism_rounded_4_shells_with_its_round_moved_in_place() {
    for proofs in MODES {
        for sharp in [prism(), twin(&prism())] {
            let b = rounded(
                &sharp,
                level(&sharp, 10.0, |s| !s),
                4.0,
                Section::Circle,
                proofs,
            );
            for (open, wall, want, faces) in [
                (false, -1.0, 958.422_163_4, 14),
                (false, -2.0, 1_653.003_418_0, 14),
                (false, 1.0, 1_262.057_492_6, 14),
                (true, -2.0, 1_348.770_838_4, 13),
            ] {
                shells_to(&b, open, wall, proofs, (want, ROUND), faces);
            }
        }
    }
}

/// `PF4435`: the same with the three straight top edges rounded 1 after. The walls 2 pass those
/// rounds, so the void is the r 4 body's: 1653.0034180 less what the three rounds take off the
/// outside, 2550.2469457 less the rounded body's own volume.
#[test]
fn a_spline_prism_rounded_4_and_1_shells() {
    let sharp = prism();
    for proofs in MODES {
        let one = rounded(
            &sharp,
            level(&sharp, 10.0, |s| !s),
            4.0,
            Section::Circle,
            proofs,
        );
        let b = rounded(
            &one,
            level(&one, 10.0, |s| s)
                .into_iter()
                .filter(|&e| outer(&one, e))
                .collect(),
            1.0,
            Section::Circle,
            proofs,
        );
        let want = 1_653.003_418_0 - (2_550.246_945_7 - vol(&b));
        shells_to(&b, false, -2.0, proofs, (want, ROUND), 17);
    }
}

/// Whether the edge lies between the top and a wall square to it.
fn outer(b: &Brep, e: EdgeId) -> bool {
    b.edge(e)
        .unwrap()
        .fins()
        .all(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Plane(_)))
}

/// `PF8990`: a spline turned about an axis, its top rim rounded 1.5, wall 1. The wall is read on
/// its net while the round keeps the revolution. The pin gives 1620.5050095.
#[test]
fn a_turned_spline_with_its_rim_rounded_shells() {
    let sharp = turned();
    for proofs in MODES {
        let b = rounded(
            &sharp,
            level(&sharp, 20.0, |_| true),
            1.5,
            Section::Circle,
            proofs,
        );
        shells_to(&b, false, -1.0, proofs, (1_620.504_973_1, ROUND), 12);
        // past the round's 1.5: the cavity's rim is sharp
        shells_to(&b, false, -2.0, proofs, (2_937.442_804_1, ROUND), 11);
    }
}

/// `b` moved by `a`.
fn placed(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    draft.transform(a, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The round is told by the wall it was matched on, wherever the body stands: a rounded body
/// moved, turned, mirrored or scaled after (row `PF8767`) shells as it did in place, its round moved with its walls
/// ([`Owed::MovedRound`]) and not rolled again, which gave 958.6138 on the prism.
#[test]
fn a_rounded_prism_placed_shells_as_in_place() {
    let sharp = prism();
    let rim = level(&sharp, 10.0, |s| !s);
    as_in_place(&sharp, &rim, 4.0, (958.422_163_4, 14));
}

/// The same for the turned spline's rim.
#[test]
fn a_rounded_turned_spline_placed_shells_as_in_place() {
    let sharp = turned();
    let rim = level(&sharp, 20.0, |_| true);
    as_in_place(&sharp, &rim, 1.5, (1_620.504_973_1, 12));
}

fn as_in_place(sharp: &Brep, rim: &[EdgeId], r: f64, (want, faces): (f64, usize)) {
    let maps = [
        (
            "moved",
            Affine::translation(Vec3::new(32.0, 64.0, 128.0)),
            1.0,
        ),
        (
            "turned",
            Affine::rotation(Point3::new(3.0, -7.0, 11.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap(),
            1.0,
        ),
        (
            "mirrored",
            Affine::reflection(Point3::new(3.0, -7.0, 11.0), Vec3::new(1.0, 2.0, 3.0)).unwrap(),
            1.0,
        ),
        (
            "doubled",
            Affine::uniform_scaling(Point3::new(3.0, -7.0, 11.0), 2.0).unwrap(),
            2.0,
        ),
    ];
    for proofs in MODES {
        let b = rounded(sharp, rim.to_vec(), r, Section::Circle, proofs);
        for (how, map, k) in &maps {
            let b = placed(&b, map);
            let made = with_cx(proofs, |cx| shell(&b, &[], mm(-k), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{how} {proofs:?}: {e}"))
                .body;
            let v = vol(&made);
            let want = want * k * k * k;
            // the zone is the document's, so the bound grows with the round's area alone
            assert!(
                (v - want).abs() <= ROUND * k * k,
                "{how} {proofs:?}: {v} for {want}"
            );
            assert_eq!(made.faces().len(), faces, "{how} {proofs:?}");
            assert!(
                scx_brep::op::sampled_warnings(&made).iter().any(|w| {
                    let owed = Owed::MovedRound;
                    w.kind == WarningKind::Sampled { owed }
                }),
                "{how} {proofs:?}: the round was not moved"
            );
            // the shell opens no question of its own: a turned wall drawn twice the size is past
            // what its net is proved to, so its own body's pairs stay undecided, under Prove alone
            let full =
                |b: &Brep| with_cx(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
            let (before, report) = (full(&b), full(&made));
            assert!(
                report.list.is_empty()
                    && report
                        .undecided
                        .iter()
                        .all(|u| before.undecided.contains(u))
                    && ((*how == "doubled" && proofs == Proofs::Prove)
                        || before.undecided.is_empty()),
                "{how} {proofs:?}: {:?} {:?}, before {:?}",
                report.list,
                report.undecided,
                before.undecided
            );
        }
    }
}

/// With geometry promotion off the prism on spline nets, rounded and shelled, keeps its round
/// moved with its walls and takes no face for a plane.
#[test]
fn a_net_prism_shells_with_promotion_off() {
    let sharp = twin(&prism());
    for proofs in MODES {
        let off = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let ask = BlendAsk {
            edges: level(&sharp, 10.0, |s| !s),
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        };
        let b = with_settings(off, |cx| blend(&sharp, &[ask], cx)).unwrap();
        let made = with_settings(off, |cx| {
            shell(&b.done.body, &[], mm(-1.0), Join::Extend, cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
        .body;
        let v = vol(&made);
        assert!((v - 958.422_163_4).abs() <= ROUND, "{proofs:?}: {v}");
        assert!(
            made.faces()
                .all(|f| !matches!(f.surface(), Surface::Plane(_))),
            "{proofs:?}"
        );
        let report = with_settings(off, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        assert!(
            report.is_clean() && report.undecided.is_empty(),
            "{proofs:?}: {:?} {:?}",
            report.list,
            report.undecided
        );
    }
}

/// The moved round meets each moved wall where the offset of both puts their old rail: every
/// point of the void's round lies the wall's thickness from the old round, measured at the
/// ball: the old rail's points moved by the wall's normal lie on the void.
#[test]
fn the_moved_round_and_its_walls_meet_on_the_moved_rail() {
    let sharp = prism();
    let b = rounded(
        &sharp,
        level(&sharp, 10.0, |s| !s),
        4.0,
        Section::Circle,
        Proofs::Prove,
    );
    let round = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(q) if matches!(q.definition(), Definition::Blend(_))))
        .unwrap();
    let made = with_cx(Proofs::Prove, |cx| {
        shell(&b, &[], mm(-2.0), Join::Extend, cx)
    })
    .unwrap()
    .body;
    let mut read = 0;
    for u in round.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        for i in 1..8 {
            let at = curve
                .point(interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0);
            // on the top's rail the normal is +z; the moved point lies on the void's top edge
            if (at.z - 10.0).abs() > 1e-9 || at.x < 3.0 || at.x > 17.0 {
                continue;
            }
            let moved = Point3::new(at.x, at.y, 8.0);
            let gap = made
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => Some(
                        (0..=4000)
                            .map(|k| {
                                let t = interval.min()
                                    + (interval.max() - interval.min()) * f64::from(k) / 4000.0;
                                (curve.point(t) - moved).length()
                            })
                            .fold(f64::INFINITY, f64::min),
                    ),
                    EdgeShape::Collapsed => None,
                })
                .fold(f64::INFINITY, f64::min);
            // 4000 steps of an edge at most 25 long: within 25 / 8000 of a step, square to it 0
            assert!(
                gap < 25.0 / 8000.0,
                "{at:?} moved is {gap} from the void's edges"
            );
            read += 1;
        }
    }
    assert!(read >= 4, "{read}");
}

/// A curvature-continuous round is refused by what it is, with its face and what to do.
#[test]
fn a_curvature_round_is_refused_by_name() {
    let doc = Document::default();
    let sides = [mm(20.0), mm(10.0), mm(10.0)];
    let block = scx_make::block(
        &Frame::WORLD,
        sides,
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let g2 = Section::Smooth {
        order: scx_surface::blend::SmoothOrder::G2,
        fullness: scx_surface::blend::Fullness::EqualArea,
    };
    let b = rounded(
        &block,
        level(&block, 10.0, |_| true),
        1.5,
        g2,
        Proofs::Sample,
    );
    let e = with_cx(Proofs::Sample, |cx| {
        shell(&b, &[], mm(-1.0), Join::Extend, cx)
    })
    .unwrap_err();
    let OffsetError::Unsupported(OffsetUnsupported::Kind { face, why }) = &e else {
        panic!("{e:?}");
    };
    assert_eq!(*why, KindWhy::SmoothRound);
    assert!(matches!(
        b.face(*face).unwrap().surface(),
        Surface::Procedural(_)
    ));
    let OffsetError::Unsupported(u) = &e else {
        unreachable!()
    };
    let text = u.to_string();
    assert!(
        text.contains("curvature-continuous round") && text.contains("circular"),
        "{text}"
    );
    assert!(!text.contains("procedural"), "{text}");
}
