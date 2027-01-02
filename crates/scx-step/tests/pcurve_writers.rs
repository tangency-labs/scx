// Written for solidcorex. Apache-2.0.
//! Which writers leave an edge use off its edge without a bound? (PF818, #2391)
//! STEP's tests can build all six bodies without adding a dependency.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Fin, FinishCause, GeometryCause, UseGeom};
use scx_check::{Scope, Undecided, check};
use scx_curve::{Curve, Curve2};
use scx_local::{DomeShape, Profile, dome};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Path, PathFrame, Piece, Screw, ScrewAxis, Shape, block, screw, sweep};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_step::{ReadOptions, import};
use scx_surface::{
    Aim, Bracket, GapError, pcurve_edge_gap, pcurve_trim_seen_gap, standing_rounding,
};

#[derive(Default, Debug)]
struct Survey {
    unmarked: usize,
    sampled_mm: f64,
    upper_mm: f64,
    marked: usize,
    marked_sampled_mm: f64,
    // A fin distinguishes the two uses of a seam in the same face.
    missing: Vec<(EdgeId, Fin, Bracket)>,
    undecided: Vec<(EdgeId, Fin, Bracket)>,
}

/// Compare at the same parameter, even for a reversed use. Sample the ends and the
/// interiors of knot spans, then ask about the whole interval even if the samples
/// saw nothing. Point uses have no pcurve. The screen is the lifting samples'
/// rounding, independent of the body's resolution.
fn survey(body: &Brep) -> Survey {
    let mut out = Survey::default();
    for face in body.faces() {
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = u.geom()
            else {
                continue;
            };
            let edge = u.edge();
            // A pole can have a whole uv segment. Its target is the constant vertex.
            let pole;
            let curve = match edge.shape() {
                EdgeShape::Curve { curve, .. } => curve,
                EdgeShape::Collapsed => {
                    let p = edge.start().point();
                    let (a, b) = (interval.min(), interval.max());
                    let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
                    pole = Curve::Nurbs(
                        NurbsCurve::new(knots, vec![[p.x, p.y, p.z]; 2], None)
                            .unwrap()
                            .into(),
                    );
                    &pole
                }
            };
            let gap = pcurve_trim_seen_gap(face.surface(), pc, curve, interval)
                .unwrap_or_else(|| panic!("unreadable {:?} {:?}", edge.id(), u.fin()))
                .mm();
            if u.bound().is_some() {
                out.marked += 1;
                out.marked_sampled_mm = out.marked_sampled_mm.max(gap);
                continue;
            }
            out.unmarked += 1;
            out.sampled_mm = out.sampled_mm.max(gap);
            let rounding = standing_rounding(curve, face.surface(), *interval);
            // Where a sample already suggests a gap, also narrow its size to
            // at most 1e-10 mm for the report if the budget permits. Only the bracket decides the question.
            let (aim, limit) = if gap > rounding {
                (Aim::Width(1e-10_f64.min(0.5 * (gap - rounding))), 10_000)
            } else {
                (Aim::Against(rounding), 1024)
            };
            let bracket = match pcurve_edge_gap(
                face.surface(),
                pc,
                curve,
                interval,
                aim,
                &mut Budget::new(limit),
                &Stop::new(),
            ) {
                Ok(b) | Err(GapError::Undecided { reached: b, .. }) => b,
                Err(e) => panic!("{:?} {:?}: {e:?}", edge.id(), u.fin()),
            };
            out.upper_mm = out.upper_mm.max(bracket.upper());
            let found = (edge.id(), u.fin(), bracket);
            match bracket.exceeds(rounding) {
                Some(true) => out.missing.push(found),
                None => out.undecided.push(found),
                Some(false) => {}
            }
        }
    }
    out
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

#[test]
fn pcurves_by_writer() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = level(0.0);
    let mm = Length::from_mm;
    let polygon = |points: &[[f64; 2]]| {
        let segments = points
            .windows(2)
            .map(|p| Segment::line(p[0].into(), p[1].into()))
            .collect();
        Region::new(segments, vec![], doc.resolution()).unwrap()
    };
    // A vertex on the screw axis takes AxisRun::path rather than a net row.
    let region = polygon(&[[0.0, 0.0], [4.0, -1.0], [4.0, 1.0], [0.0, 0.0]]);
    let motion = Screw {
        pitch: 3.0,
        turns: 1.0,
        law: vec![],
    };
    let thread = screw(&region, &at, ScrewAxis::of(&at), &motion, cx).unwrap();

    let stock = block(&at, [6.0, 4.0, 2.0].map(mm), cx).unwrap();
    let ask = BlendAsk {
        edges: vec![stock.body.edges().next().unwrap().id()],
        size: Size::Radius(mm(0.5)),
        section: scx_surface::blend::Section::Circle,
    };
    let round = blend(&stock.body, &[ask], cx).unwrap();

    let square = polygon(&[
        [-5.0, -5.0],
        [5.0, -5.0],
        [5.0, 5.0],
        [-5.0, 5.0],
        [-5.0, -5.0],
    ]);
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 40.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: core::f64::consts::FRAC_PI_4,
        end_scale: 1.5,
        ..Shape::PLAIN
    });
    let twisted = sweep(&square, &at, &path, &frame, cx).unwrap();

    let circle = |r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let sections =
        [(0.0, 2.0), (3.0, 3.0), (6.0, 2.0)].map(|(z, r)| Section::new(level(z), circle(r)));
    let barrel = loft(&sections, &Loft::new(LoftRules::as_saved()), cx).unwrap();

    let lid = dome(
        &stock.body,
        stock.faces.top,
        mm(1.0),
        DomeShape::Outward(Profile::Elliptical),
        cx,
    )
    .unwrap();

    let file = scx_p21::parse(include_str!("data/cylinder_rim_off_its_wall.step")).unwrap();
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let read = import(&file.exchange, &opts, cx).unwrap();
    assert!(read.unbuilt.is_empty());
    assert_eq!(read.built.len(), 1);
    for (name, body, undecided) in [
        ("thread", &thread.body, 4),
        ("blend", &round.done.body, 1),
        ("sweep", &twisted.body, 0),
        ("loft", &barrel.body, 0),
        ("lid", &lid.body, 8),
        ("STEP", &read.built[0].body, 1),
    ] {
        let s = survey(body);
        eprintln!("{name}: {s:?}");
        assert!(s.unmarked > 0);
        assert!(s.missing.len() <= 2, "{s:?}");
        // No more undecided uses in all than the report counts.
        assert!(s.undecided.len() <= undecided, "{name}: {s:?}");
        let on_axis = |id: EdgeId| {
            let e = body.edge(id).unwrap();
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| p.x == 0.0 && p.z == 0.0)
        };
        // Allow the two uses on the axis to be fixed independently. Any other
        // confirmed miss needs an entry in the report.
        for &(id, _, _) in &s.missing {
            assert!(name == "thread" && on_axis(id), "{s:?}");
        }
        // A miss there that turned undecided is not fixed, whatever else was settled.
        for &(id, _, _) in &s.undecided {
            assert!(name != "thread" || !on_axis(id), "{s:?}");
        }
    }
}

/// Replace just one pcurve on a 6 x 4 x 2 block. Its endpoints stay put. At parameter
/// t its lift is |4 h t (1 - t)| mm from the original, with peak |h| at the midpoint.
fn bowed(h: f64, marked: bool) -> Result<Brep, FinishCause> {
    let doc = Document::default();
    let b = block(
        &level(0.0),
        [6.0, 4.0, 2.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut draft = b.edit();
    let face = b.faces().next().unwrap();
    let u = &mut draft.face_mut(face.id()).unwrap().loops[0].uses[0];
    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
        panic!("block side")
    };
    let (a, b) = (interval.min(), interval.max());
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let points = vec![[0.0, 4.0], [2.0 * h, 2.0], [0.0, 0.0]];
    *curve = Curve2::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
    if marked {
        u.bound = Some(
            Recorded {
                acc: Accuracy::new(Length::from_mm(h.abs())).unwrap(),
                basis: Basis::Measured,
            }
            .into(),
        );
    }
    draft.finish(&doc).map(|p| p.0).map_err(|e| e.cause)
}

fn measured(body: &Brep) -> Mass {
    let f = check(
        body,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    mass(
        body,
        &MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn the_measure_closes_the_strip_only_with_a_bound() {
    for h in [2e-6, 9.9e-6] {
        let bare = bowed(h, false).unwrap();
        let marked = bowed(h, true).unwrap();
        let s = survey(&bare);
        let [(edge, fin, gap)] = s.missing.as_slice() else {
            panic!("{s:?}")
        };
        let face = bare.faces().next().unwrap();
        let u = face.loops().next().unwrap().uses().next().unwrap();
        assert_eq!((*edge, *fin), (u.edge().id(), u.fin()));
        assert!(gap.lower() <= h && h <= gap.upper());
        assert!((s.sampled_mm - h).abs() < 1e-14);
        assert!(s.undecided.is_empty());
        let recorded = survey(&marked);
        assert!(recorded.missing.is_empty() && recorded.undecided.is_empty());
        assert_eq!(recorded.marked, 1);
        assert!((recorded.marked_sampled_mm - h).abs() < 1e-14);
        let lost = measured(&bare);
        let closed = measured(&marked);
        // Integrate the bow over the 4 mm side. The block's half-height is 1 mm.
        let strip = 8.0 * h / 3.0;
        assert!((closed.area - 88.0).abs() < 1e-11);
        assert!((closed.volume - 48.0).abs() < 1e-11);
        assert!((closed.area - lost.area - strip).abs() < 1e-11);
        assert!((closed.volume - lost.volume - strip).abs() < 1e-11);
    }
}

#[test]
fn finish_refuses_a_bow_past_the_allowance_in_either_direction() {
    for h in [-0.001, -1.01e-5, 1.01e-5] {
        assert!(matches!(bowed(h, false),
            Err(FinishCause::Geometry(GeometryCause::PcurveOffEdge {gap, allowed, ..}))
                if gap.mm() > allowed.mm()));
    }
}

#[test]
fn an_unresolved_gap_is_not_a_clean_check() {
    // Just inside the allowance. The current proof stops with a bracket across it.
    let body = bowed(9.999e-6, false).unwrap();
    let f = check(
        &body,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert!(f.list.is_empty(), "{:?}", f.list);
    assert!(
        matches!(f.undecided.as_slice(), [Undecided::PcurveOffEdge { gap, allowed, .. }]
        if gap.lower() < allowed.mm() && allowed.mm() < gap.upper())
    );
    assert!(!f.is_clean());
    assert!(!f.is_proved());
}
