// Written for solidcorex. Apache-2.0.
//! The pin's cut-bar chamfers (`issue_2905_spline_chamfer.rs`): a 40 x 6 bar rounded 1 along
//! its long edges, its end cut square or slanted, the end's eight-edge rim chamfered. On one
//! distance the chain builds whatever the slant or width (the pin's
//! `a_chamfer_on_a_cut_rounded_bar_keeps_its_setbacks`, `..._stays_constant_offset`): 18 faces
//! square, 20 slanted at width 0.2 where two arc links are split at their joints (row
//! PF6113). The top
//! run 0.4 and the rest 0.2 is refused, typed, at the join of the unequal chamfers: the pin
//! names `JoinOffsetsDiffer` with no fit (its geometry check), scx a setback join of unequal
//! sizes (`ViaSetback`, `Join(Unequal)`, `UnequalSizes`), before any surface is made.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::redundant_closure_for_method_calls
)]

use scx_blend::{BlendAsk, Chamfer, CornerEvent, InsertError, JoinKind, SetbackWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const SLANT: f64 = (22.266243 - 17.733757) / 60.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}
/// The volume to 1e-9 (relative).
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's cut bar: a 40 x 6 bar rounded 1 along its four long edges, 40 long along y,
/// its end cut by the plane y = 20 + slope x.
fn cut_bar(slope: f64) -> Brep {
    let doc = Document::default();
    let profile = vec![
        Segment::line(q(-19.0, 0.0), q(19.0, 0.0)),
        Segment::arc(q(19.0, 1.0), q(19.0, 0.0), q(20.0, 1.0), Sense::Forward),
        Segment::line(q(20.0, 1.0), q(20.0, 5.0)),
        Segment::arc(q(19.0, 5.0), q(20.0, 5.0), q(19.0, 6.0), Sense::Forward),
        Segment::line(q(19.0, 6.0), q(-19.0, 6.0)),
        Segment::arc(q(-19.0, 5.0), q(-19.0, 6.0), q(-20.0, 5.0), Sense::Forward),
        Segment::line(q(-20.0, 5.0), q(-20.0, 1.0)),
        Segment::arc(q(-19.0, 1.0), q(-20.0, 1.0), q(-19.0, 0.0), Sense::Forward),
    ];
    // local (x, z), extruded from y = 40 down to y = 0
    let frame = Frame::new(
        Point3::new(0.0, 40.0, 0.0),
        -Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], doc.resolution()).unwrap();
    let bar = made::extrude(&region, &frame, Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body;
    let c = [
        q(-30.0, -5.0),
        q(30.0, -5.0),
        q(30.0, 20.0 + 30.0 * slope),
        q(-30.0, 20.0 - 30.0 * slope),
    ];
    let cut = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(cut, vec![], doc.resolution()).unwrap();
    let cutter = made::extrude(&region, &Frame::WORLD, Span::new(mm(-5.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&bar, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The end rim's eight edges, in the slanted plane.
fn end_rim(b: &Brep, slope: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .into_iter()
                    .all(|t| {
                        let p = curve.point(t);
                        (p.y - 20.0 - slope * p.x).abs() < 1e-9
                    })
            }
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect()
}

fn chamfer(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// The rim chamfered on one distance: a Full-clean solid of `faces` faces, `ribs` of its
/// edges ribs the chamfer turns across, less than the bar.
fn builds_on_one_distance(slope: f64, width: f64, faces: usize, ribs: usize) {
    let body = cut_bar(slope);
    let before = vol(&body);
    assert!(
        (before - 20.0 * (236.0 + core::f64::consts::PI)).abs() < 1e-6,
        "{before}"
    );
    let rim = end_rim(&body, slope);
    assert_eq!(rim.len(), 8);
    let out = with_cx(|cx| blend(&body, &[chamfer(rim, width)], cx))
        .unwrap_or_else(|e| panic!("slope {slope}, width {width}: {e:?}"))
        .done
        .body;
    let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Import)).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
    assert_eq!(out.faces().count(), faces, "slope {slope}, width {width}");
    // the ribs: the edges between two new faces the surface turns across (the links' joins
    // at the setbacks are tangent, as is a representation joint), each turning over 0.01
    // degrees (row PF6113, t2 1221zzOZ)
    let old: Vec<_> = body.faces().map(|f| f.id()).collect();
    let mut turned = 0;
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let fs: Vec<_> = e.fins().map(|f| f.face).collect();
        if fs.len() != 2 || fs.iter().any(|f| old.contains(f)) {
            continue;
        }
        let mut most = 0.0_f64;
        for i in 1..8 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
            let n: Vec<Vec3> = fs
                .iter()
                .map(|f| {
                    scx_bodyq::face_normal_at(&out, *f, p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap()
                })
                .collect();
            most = most.max(n[0].angle_between(n[1]).unwrap().to_degrees());
        }
        assert!(most < 1e-5 || most > 0.01, "{:?}: {most}", e.id());
        if most > 0.01 {
            turned += 1;
        }
    }
    assert_eq!(turned, ribs, "slope {slope}, width {width}");
    let full = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(full.is_clean(), "slope {slope}, width {width}: {full:?}");
    assert!(vol(&out) < before);
    // At relative accuracy 1e-12 the volume answers too, within its stated error of the
    // 1e-9 value's (PF1154: the rounded side face was `StepControl`).
    let fine = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let got = vol(&out);
    assert!(
        (fine.value - got).abs() <= fine.error + 1e-9 * got,
        "{fine:?} {got}"
    );
}

#[test]
fn a_chamfer_on_a_cut_rounded_bar_keeps_its_setbacks() {
    // Row PF6113 (ruling D59, t2 1221zzNF design A, 1221zzOZ): on the slant four links'
    // faces end at their setback corners 0.012 to 0.015 past the rim's tangent vertices,
    // each foot apart from its rail's corner. Two of them (the arcs' at x = -19) turn across
    // their joint's section, 0.0336 degrees at width 0.2 (over the tolerance across its
    // 0.283), and are split there: 20 faces, the pin 18. The lines' two at x = 19 meet with
    // one normal (3.5e-8 degrees), representation joints, and at width 0.0123 the arcs' turn
    // is within the tolerance across its section: nothing splits. Square, the corners are
    // the vertices' sections.
    for (slope, width, faces, ribs) in [
        (0.0, 0.2, 18, 0),
        (SLANT, 0.2, 20, 2),
        (SLANT, 0.0123, 18, 0),
    ] {
        builds_on_one_distance(slope, width, faces, ribs);
    }
}

#[test]
fn a_near_square_cut_bar_chamfer_stays_constant_offset() {
    builds_on_one_distance(1.0e-11, 0.2, 18, 0);
}

#[test]
fn a_cut_bar_chamfer_with_mismatched_setbacks_is_refused_at_the_join() {
    let body = cut_bar(SLANT);
    let rim = end_rim(&body, SLANT);
    let top = rim
        .iter()
        .copied()
        .find(|&e| match body.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - Point3::new(0.0, 20.0, 6.0)).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let rest: Vec<EdgeId> = rim.iter().copied().filter(|&e| e != top).collect();
    let per_edge: Vec<BlendAsk> = std::iter::once(chamfer(vec![top], 0.4))
        .chain(rest.iter().map(|&e| chamfer(vec![e], 0.2)))
        .collect();
    for asks in [
        vec![chamfer(vec![top], 0.4), chamfer(rest.clone(), 0.2)],
        per_edge,
    ] {
        match with_cx(|cx| blend(&body, &asks, cx)) {
            Err(InsertError::ViaSetback {
                event: CornerEvent::Join(JoinKind::Unequal),
                why: SetbackWhy::UnequalSizes,
                ..
            }) => {}
            other => panic!("{:?}", other.map(|d| d.done.body.faces().count())),
        }
    }
}
