// Written for solidcorex. Apache-2.0.
//! Blends carried on past their edges' ends (the pin's `blend_running_out`, SolidCraft
//! #12316 and #22821): a chamfer or round on a straight edge between two planes, refused
//! where the edge ends on a curved face, is built as the part less (or, on a concave edge,
//! with) the prism of the blend's section run on along the edge's line until it leaves the
//! part.
//!
//! The truth of each case is that prism taken whole: the part less (or with) the section's
//! prism along the edge's whole line, through the curved face at its end, made with one
//! Boolean apart from the blend.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, SurfaceExtension, blend, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn with_promotion_disabled<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The edge passing nearest `q`, by points along each edge's curve.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best: Option<(f64, EdgeId)> = None;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (a, b) = (interval.min(), interval.max());
        for i in 0..=64 {
            let d = (curve.point(a + (b - a) * f64::from(i) / 64.0) - q).length();
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, e.id()));
            }
        }
    }
    best.unwrap().1
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Chamfer,
    Round,
}

/// `body` with `kind` of size `d` on `edges` together, checked a valid solid.
fn blended(body: &Brep, edges: Vec<EdgeId>, kind: Kind, d: f64) -> Brep {
    blended_in(body, edges, kind, d, SurfaceExtension::default())
}

fn blended_in(
    body: &Brep,
    edges: Vec<EdgeId>,
    kind: Kind,
    d: f64,
    surface_extension: SurfaceExtension,
) -> Brep {
    let ask = ask(edges, kind, d);
    with_cx(|cx| {
        let opts = BlendOptions {
            surface_extension,
            ..BlendOptions::default()
        };
        let out = blend_with(body, &[ask], &opts, cx)
            .unwrap_or_else(|e| panic!("{kind:?} {d}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{kind:?} {d}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
        out
    })
}

fn ask(edges: Vec<EdgeId>, kind: Kind, d: f64) -> BlendAsk {
    match kind {
        Kind::Chamfer => BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        },
        Kind::Round => BlendAsk {
            edges,
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        },
    }
}

fn boolean_of(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx).unwrap().body)
}

/// The section of `kind` of size `d` at a corner at the origin of the (u, v) plane between
/// the faces v = 0 and u = 0, the part in u, v >= 0, run 1 past the faces into the part.
fn section(kind: Kind, d: f64) -> Vec<Segment> {
    let q = Point2::new;
    let mut s = vec![
        Segment::line(q(-1.0, -1.0), q(d, -1.0)),
        Segment::line(q(d, -1.0), q(d, 0.0)),
    ];
    match kind {
        Kind::Chamfer => s.push(Segment::line(q(d, 0.0), q(0.0, d))),
        Kind::Round => s.push(Segment::arc(q(d, d), q(d, 0.0), q(0.0, d), Sense::Reversed)),
    }
    s.extend([
        Segment::line(q(0.0, d), q(-1.0, d)),
        Segment::line(q(-1.0, d), q(-1.0, -1.0)),
    ]);
    s
}

/// The prism of [`section`] in `frame`'s (x, y) plane over `span` along its z.
fn prism(frame: &Frame, kind: Kind, d: f64, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(section(kind, d), vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(span[0]), mm(span[1])), &doc)
        .unwrap()
        .body
}

/// A block 60 x 25 x 40 at (-30, 0, 0) less a groove of radius 10 about z through the
/// origin, its top arc and both upright edges given `groove` of size `g`. The top front
/// edges either side of the groove lie on one line, y = 0, z = 40.
fn groove(kind: Kind, g: f64) -> Brep {
    let doc = Document::default();
    let at = Frame::new(
        p(-30.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let b = made::block(&at.unwrap(), [mm(60.0), mm(25.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let at = Frame::new(
        p(0.0, 0.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = made::cylinder(&at.unwrap(), mm(10.0), mm(42.0), &doc)
        .unwrap()
        .body;
    let mut b = boolean_of(&b, &c, BooleanOp::Subtract);
    for q in [p(0.0, 10.0, 40.0), p(-10.0, 0.0, 20.0), p(10.0, 0.0, 20.0)] {
        let e = edge_near(&b, q);
        b = blended(&b, vec![e], kind, g);
    }
    b
}

/// The groove's two top front edges blended together (SolidCraft #12316): the blend is
/// refused at the groove, where the edges end on its curved blends, and both are carried on
/// past it as one prism. They build what blending them one after the other builds, and what
/// taking the section's prism along the whole line y = 0, z = 40 off the grooved block
/// leaves. Main refused all of these.
#[test]
fn collinear_blends_either_side_of_a_groove_run_out_together() {
    // the prisms' frame: its x along y and its y down z (the corner at y = 0, z = 40, the
    // part at y >= 0, z <= 40), its z along -x through the whole block
    let line = Frame::new(
        p(31.0, 0.0, 40.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    for (groove_kind, g, kind, d) in [
        (Kind::Chamfer, 0.5, Kind::Chamfer, 0.5),
        (Kind::Chamfer, 2.0, Kind::Chamfer, 2.0),
        (Kind::Chamfer, 0.5, Kind::Round, 1.0),
        (Kind::Chamfer, 2.0, Kind::Round, 5.0),
    ] {
        let grooved = groove(groove_kind, g);
        let ends = [p(-20.0, 0.0, 40.0), p(20.0, 0.0, 40.0)];
        let both = blended(
            &grooved,
            ends.map(|q| edge_near(&grooved, q)).to_vec(),
            kind,
            d,
        );
        let mut in_turn = grooved.clone();
        for q in ends {
            let e = edge_near(&in_turn, q);
            in_turn = blended(&in_turn, vec![e], kind, d);
        }
        let truth = mass(&boolean_of(
            &grooved,
            &prism(&line, kind, d, [0.0, 62.0]),
            BooleanOp::Subtract,
        ));
        let (v, w) = (mass(&both), mass(&in_turn));
        let case = format!("groove {groove_kind:?} {g}, {kind:?} {d}");
        assert!(rel(v, w) < 1e-9, "{case}: together {v}, in turn {w}");
        assert!(rel(v, truth) < 1e-9, "{case}: {v} against {truth}");
        assert!(v < mass(&grooved), "{case}");
    }
}

/// An L of legs 40 and width 20, 30 high, less a cylinder of radius `r` along x about
/// (y, z) = `axis`: its inner upright edge at (20, 20) runs from the flat bottom up to the
/// cylinder's face.
fn cut_l(r: f64, axis: [f64; 2]) -> (Brep, Brep) {
    let doc = Document::default();
    let q = Point2::new;
    let l = [
        q(0.0, 0.0),
        q(40.0, 0.0),
        q(40.0, 20.0),
        q(20.0, 20.0),
        q(20.0, 40.0),
        q(0.0, 40.0),
    ];
    let sides: Vec<_> = (0..l.len())
        .map(|i| Segment::line(l[i], l[(i + 1) % l.len()]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let l = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), &doc)
        .unwrap()
        .body;
    let at = Frame::new(
        p(-1.0, axis[0], axis[1]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let c = made::cylinder(&at.unwrap(), mm(r), mm(42.0), &doc)
        .unwrap()
        .body;
    (boolean_of(&l, &c, BooleanOp::Subtract), c)
}

/// The L's inner upright edge blended where it ends on the cylinder's face as a cove, or
/// just within it, and the blend is refused there (SolidCraft #22821): the fill is carried
/// on along the edge, backed by the faces either side moved out to it, up to the cylinder's
/// face run on. It builds what the L with the section's prism along the whole edge, less the
/// cylinder, holds.
#[test]
fn a_concave_blend_ending_on_a_curved_face_is_filled_up_to_it() {
    let corner = Frame::new(
        p(20.0, 20.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (r, axis, kind, d) in [
        // the cylinder is tangent there to the plane square to the edge: no ledge for a fill
        // (row PF7308)
        (10.0, [20.0, 38.0], Kind::Chamfer, 3.0),
        (10.0, [20.0, 38.0], Kind::Round, 3.0),
        (10.0, [20.0, 38.0], Kind::Chamfer, 6.0),
        (5.0, [18.0, 30.0], Kind::Chamfer, 3.0),
        (5.0, [18.0, 30.0], Kind::Chamfer, 6.0),
        (5.0, [18.0, 30.0], Kind::Round, 6.0),
    ] {
        let (part, cylinder) = cut_l(r, axis);
        let e = edge_near(&part, p(20.0, 20.0, 10.0));
        let whole = boolean_of(
            &part,
            &prism(&corner, kind, d, [0.0, 30.0]),
            BooleanOp::Union,
        );
        let truth = mass(&boolean_of(&whole, &cylinder, BooleanOp::Subtract));
        // the part, 28 of the section and the section's width under the cylinder's height
        // 10 - sqrt(100 - t^2), integrated apart from this kernel
        let closed = match (r > 9.0, kind, d < 4.0) {
            (true, Kind::Chamfer, true) => Some(35_635.837_287_024),
            (true, Kind::Round, true) => Some(35_563.650_722_178),
            _ => None,
        };
        for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
            let v = mass(&blended_in(&part, vec![e], kind, d, law));
            let case = format!("cylinder {r} at {axis:?}, {kind:?} {d}, {law:?}");
            assert!(rel(v, truth) < 1e-9, "{case}: {v} against {truth}");
            assert!(v > mass(&part), "{case}");
            if let Some(w) = closed {
                assert!((v - w).abs() < 1e-6, "{case}: {v} against {w}");
            }
        }
    }
}

/// How fast [`spline_topped_l`]'s top rises.
const SAG: f64 = 0.004;

/// The L with its top one C1 spline face along x: flat at z = 28 over y >= 20, rising as
/// `28 + SAG (y - 20)^2` over y < 20.
fn spline_topped_l() -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let rise = 28.0 + SAG * 400.0;
    // the parabola's middle control is on its tangent at (20, 28), at half the way
    let sides = vec![
        Segment::line(q(0.0, 0.0), q(40.0, 0.0)),
        Segment::line(q(40.0, 0.0), q(40.0, 28.0)),
        Segment::line(q(40.0, 28.0), q(20.0, 28.0)),
        Segment::parabola(q(20.0, 28.0), q(10.0, 28.0), q(0.0, rise)),
        Segment::line(q(0.0, rise), q(0.0, 0.0)),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let along = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let span = scx_make::Span::new(mm(0.0), mm(40.0));
    let b = with_cx(|cx| {
        scx_make::extrude(&region, &along.unwrap(), span, cx)
            .unwrap()
            .body
    });
    let at = Frame::new(
        p(20.0, 20.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let notch = made::block(&at.unwrap(), [mm(21.0), mm(21.0), mm(32.0)], &doc)
        .unwrap()
        .body;
    let b = boolean_of(&b, &notch, BooleanOp::Subtract);
    // both top faces on one net: quadratic in y with a single knot at y = 20, so C1 there
    let u = KnotVector::new(1, vec![0.0, 0.0, 40.0, 40.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 20.0, 40.0, 40.0, 40.0]).unwrap();
    let column = |x: f64| {
        [
            [x, 0.0, rise],
            [x, 10.0, 28.0],
            [x, 30.0, 28.0],
            [x, 40.0, 28.0],
        ]
    };
    let net = Net::new(2, 4, [column(0.0), column(40.0)].concat()).unwrap();
    let top = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
    let tops: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| u.edge().start().point().z > 27.0 && u.edge().end().point().z > 27.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2, "{tops:?}");
    let mut draft = b.edit();
    for f in &tops {
        draft.face_mut(*f).unwrap().surface = top.clone();
    }
    draft.merge_faces(&BTreeSet::new(), &doc).unwrap();
    for f in b.faces() {
        // the top face merged away is not live
        if draft.face_mut(f.id()).is_some() {
            draft
                .write_pcurves_fitting(
                    f.id(),
                    &doc,
                    Proofs::Prove,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
        }
    }
    draft.finish(&doc).unwrap().0
}

/// The L's inner upright edge filled up to a spline end that is flat over the fill and bends
/// away only on the other side of the junction (row PF7308): the end face itself is the
/// flat end there, and the fill is 28 high.
#[test]
fn a_fill_ends_on_a_spline_face_that_bends_away_across_its_junction() {
    let part = spline_topped_l();
    let base = 40.0 * (28.0 * 20.0 + SAG * 8000.0 / 3.0) + 20.0 * 20.0 * 28.0;
    let v = mass(&part);
    assert!((v - base).abs() < 1e-6, "the part: {v} against {base}");
    for (kind, d, area) in [
        (Kind::Chamfer, 3.0, 4.5),
        (Kind::Round, 3.0, 9.0 * (1.0 - core::f64::consts::FRAC_PI_4)),
    ] {
        let e = edge_near(&part, p(20.0, 20.0, 10.0));
        let v = mass(&blended(&part, vec![e], kind, d));
        let want = base + 28.0 * area;
        assert!((v - want).abs() < 1e-6, "{kind:?} {d}: {v} against {want}");
    }
}

/// A blend built by the run-out, the pin's retry after the blend's refusal (RD47), is recorded
/// owing `Owed::PinRetry`: the made faces' edges carry it, and the report warns of it. The
/// L's cove chamfer 6 ending on the radius 5 cylinder
/// ([`a_concave_blend_ending_on_a_curved_face_is_filled_up_to_it`]) is refused there and
/// carried on. (The radius 10 cylinder's was the case here until a rail leaving on the end
/// face's own corner ended there, `plan::end_face_corner`: it now builds at once, to the same
/// truth.) (The groove's top front edges were the case here until
/// the groove's chamfers were measured along the cylinder, pin #25592: they now build at once,
/// as the pin's do, `the_groove_s_top_front_edges_build_at_once_as_the_pin_s`.)
#[test]
fn a_run_out_records_the_pin_retry_that_built_it() {
    use scx_brep::op::WarningKind;
    use scx_num::cert::Owed;
    let (grooved, _) = cut_l(5.0, [18.0, 30.0]);
    let ask = BlendAsk {
        edges: vec![edge_near(&grooved, p(20.0, 20.0, 10.0))],
        size: Size::Chamfer(Chamfer::Equal(mm(6.0))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend(&grooved, &[ask], cx).unwrap().done);
    let retried = |k: &WarningKind| {
        *k == WarningKind::Sampled {
            owed: Owed::PinRetry,
        }
    };
    assert!(
        done.report.warnings.iter().any(|w| retried(&w.kind)),
        "{:?}",
        done.report.warnings
    );
    assert!(
        done.body
            .edges()
            .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry))
    );
    // the input carries nothing
    assert!(
        grooved
            .edges()
            .all(|e| e.accuracy().and_then(|r| r.basis.owed()).is_none())
    );
}

/// The grooved block's top front edges chamfered 0.5 together, the groove's arc and uprights
/// chamfered 0.5 first: they build at once, without the run-out, and to the grooved block less
/// the chamfer's prism along the whole line y = 0, z = 40. The pin builds the same part at
/// once too, 53698.09498216724 (pin ba1011fe0d with all its fixes, the same calls): its
/// uprights' chamfers measure 0.5 round the groove's cylinder as the chord, scx along it
/// (ruling D59, row `PF5783`; docs/12 `chamfer-section-chord-setback`), so it takes a little
/// more: about `2 x 40` times the uprights' sections' difference, 0.0010.
#[test]
fn the_groove_s_top_front_edges_build_at_once_as_the_pin_s() {
    use scx_brep::op::WarningKind;
    let grooved = groove(Kind::Chamfer, 0.5);
    let ends = [p(-20.0, 0.0, 40.0), p(20.0, 0.0, 40.0)];
    let ask = BlendAsk {
        edges: ends.map(|q| edge_near(&grooved, q)).to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend(&grooved, &[ask], cx).unwrap().done);
    assert!(
        !done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::Sampled { .. })),
        "{:?}",
        done.report.warnings
    );
    let line = Frame::new(
        p(31.0, 0.0, 40.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let truth = mass(&boolean_of(
        &grooved,
        &prism(&line, Kind::Chamfer, 0.5, [0.0, 62.0]),
        BooleanOp::Subtract,
    ));
    let v = mass(&done.body);
    assert!(rel(v, truth) < 1e-9, "{v} against {truth}");
    let pin = 53_698.094_982_167_24;
    assert!(v > pin, "{v}: the pin's chord setbacks take more, {pin}");
}

/// `b` with each face whose plane passes through `p` with normal `n` (either way) rewritten
/// as the NURBS image of its plane over its uv box.
fn as_nurbs(b: &Brep, p: Point3, n: Vec3) -> Brep {
    let ids: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(q) => {
                let m: Vec3 = q.frame().z().into();
                m.cross(n).length() < 1e-12 && (p - q.frame().origin()).dot(m).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert!(!ids.is_empty());
    let mut draft = b.clone().into_draft();
    for f in ids {
        let face = b.face(f).unwrap();
        let over = face.uv_box().unwrap();
        let over =
            Extent2d::from_bounds(over.x_min(), over.y_min(), over.x_max(), over.y_max()).unwrap();
        let image = face.surface().to_nurbs(&over).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row `PF1926` (the pin's `straight_wedge` and `run_out::fits` read a face planar within
/// the tolerance as its plane, `carried_face::plane_normal`): the groove's front faces, and
/// either face of the L's inner edge, rewritten as the NURBS images of their planes, carry on
/// as the planes do, to the same volume. Main refused all of these (`Unrolled`).
#[test]
fn faces_written_as_nurbs_planes_carry_on_as_their_planes() {
    let grooved = groove(Kind::Chamfer, 0.5);
    let ends = [p(-20.0, 0.0, 40.0), p(20.0, 0.0, 40.0)];
    let front = as_nurbs(&grooved, p(0.0, 0.0, 20.0), Vec3::new(0.0, 1.0, 0.0));
    for (kind, d) in [(Kind::Chamfer, 0.5), (Kind::Round, 1.0)] {
        let edges = |b: &Brep| ends.map(|q| edge_near(b, q)).to_vec();
        let (v, w) = (
            mass(&blended(&front, edges(&front), kind, d)),
            mass(&blended(&grooved, edges(&grooved), kind, d)),
        );
        assert!(rel(v, w) < 1e-9, "front {kind:?} {d}: {v} against {w}");
    }
    let (part, _) = cut_l(5.0, [18.0, 30.0]);
    let at = p(20.0, 20.0, 10.0);
    let want = mass(&blended(
        &part,
        vec![edge_near(&part, at)],
        Kind::Chamfer,
        3.0,
    ));
    for (q, n) in [
        (p(20.0, 30.0, 10.0), Vec3::new(1.0, 0.0, 0.0)),
        (p(30.0, 20.0, 10.0), Vec3::new(0.0, 1.0, 0.0)),
    ] {
        let body = as_nurbs(&part, q, n);
        let v = mass(&blended(
            &body,
            vec![edge_near(&body, at)],
            Kind::Chamfer,
            3.0,
        ));
        assert!(rel(v, want) < 1e-9, "L {n:?}: {v} against {want}");
    }
}

/// Row `PF1926`, its rest: with the groove's top written as the NURBS image of its plane, the
/// top front edges are blended to the grooved block less the blend's prism along the whole line
/// y = 0, z = 40, as with the plane top. The top's edge on the groove's chamfer is an arc,
/// proved to stay on the plane the top is put on (row `PF7233`); before it was traced again and
/// the blend refused. The pin still refuses this top (`TooLarge` at the edges' middle, a probe on
/// pin 303f928276 with the top, or the front, as a degree-1 spline) and builds the plane one.
#[test]
fn a_groove_top_written_as_a_nurbs_plane_blends_as_the_plane() {
    let grooved = groove(Kind::Chamfer, 0.5);
    let ends = [p(-20.0, 0.0, 40.0), p(20.0, 0.0, 40.0)];
    let top = as_nurbs(&grooved, p(0.0, 0.0, 40.0), Vec3::new(0.0, 0.0, 1.0));
    let line = Frame::new(
        p(31.0, 0.0, 40.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    for (kind, d) in [(Kind::Chamfer, 0.5), (Kind::Round, 1.0)] {
        let truth_body = boolean_of(
            &grooved,
            &prism(&line, kind, d, [0.0, 62.0]),
            BooleanOp::Subtract,
        );
        let truth = mass(&truth_body);
        let edges = ends.map(|q| edge_near(&top, q)).to_vec();
        let out = blended(&top, edges.clone(), kind, d);
        let v = mass(&out);
        assert!(rel(v, truth) < 1e-9, "{kind:?} {d}: {v} against {truth}");
        beside_the_kept_arcs(&grooved, &out, &truth_body, &format!("{kind:?} {d}"));
        // with geometry promotion disabled the top is no plane: nothing is put on one, and the
        // blend is refused as it was
        let refused = with_promotion_disabled(|cx| blend(&top, &[ask(edges, kind, d)], cx));
        let e = refused.map(|_| ()).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Unsupported,
            "{kind:?} {d}: {e:?}"
        );
    }
}

/// The arcs of the groove's chamfer on the top (z = 40), which the blend keeps: each is there in
/// `out` on the circle it was on in `grooved`, between the plane top and the same wall, and the
/// part within 1 of it is `truth`'s.
fn beside_the_kept_arcs(grooved: &Brep, out: &Brep, truth: &Brep, what: &str) {
    let arcs = |b: &Brep| -> Vec<(scx_curve::Circle, Point3, bool)> {
        b.edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    interval,
                } => {
                    let q = scx_curve::Curve::Circle(*c).point(interval.mid());
                    let plane = e
                        .fins()
                        .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Plane(_)));
                    Some((*c, q, plane))
                }
                _ => None,
            })
            .filter(|(c, q, _)| {
                (q.z - 40.0).abs() < 1e-9 && (c.frame().origin().z - 40.0).abs() < 1e-9
            })
            .collect()
    };
    let (was, now) = (arcs(grooved), arcs(out));
    assert!(!was.is_empty(), "{what}: no arc on the top");
    for (c, _, _) in &was {
        let kept = now.iter().find(|(k, _, _)| {
            (k.frame().origin() - c.frame().origin()).length() < 1e-9
                && (k.radius().mm() - c.radius().mm()).abs() < 1e-9
        });
        let Some((_, q, plane)) = kept else {
            panic!("{what}: the arc {c:?} is gone: {now:?}");
        };
        assert!(*plane, "{what}: the top beside the arc is no plane");
        let about = made::block(
            &Frame::new(p(q.x - 1.0, q.y - 1.0, 39.0), Vec3::Z, Vec3::X).unwrap(),
            [mm(2.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let near = |b: &Brep| mass(&boolean_of(b, &about, BooleanOp::Intersect));
        let (v, t) = (near(out), near(truth));
        assert!(
            t > 0.1 && (v - t).abs() < 1e-9,
            "{what}: {v} against {t} beside {q:?}"
        );
    }
}

/// The grooved block before its groove is blended: the block less the cylinder.
fn bare_groove() -> Brep {
    let doc = Document::default();
    let at = Frame::new(
        p(-30.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let b = made::block(&at.unwrap(), [mm(60.0), mm(25.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let at = Frame::new(
        p(0.0, 0.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = made::cylinder(&at.unwrap(), mm(10.0), mm(42.0), &doc)
        .unwrap()
        .body;
    boolean_of(&b, &c, BooleanOp::Subtract)
}

/// The groove's top arc and both upright edges chamfered in one call (SolidCraft #12316, the
/// pin's `chamfered_groove`, case pt-14c7066313c679aa; row `PF1297`). At each top corner the
/// arc's chamfer, a cone, and the upright's, a plane, both on the groove's cylinder, turn
/// across the front top edge, which they reach apart (the plane chamfer's distance on the
/// cylinder is measured round its circle, pin #25592; along it, ruling D59, row `PF5783`):
/// the cone runs on to the front face and is cut by it on a
/// generator, and the plane chamfer stops on the cone. Each chamfer takes what it takes alone,
/// so the part is the groove less the three chamfers' cuts together, made by Booleans of the
/// single chamfers' cuts apart from the corner, and the counts are 11 faces, 25 edges and 16
/// vertices. The pin builds the same faces for the same part and call (at ba1011fe0d, all its
/// fixes) with its uprights' setbacks on the cylinder the chord (docs/12
/// `chamfer-section-chord-setback`), taking a little more: 53702.9915152869 and
/// 53501.119846381.
#[test]
fn the_groove_s_arc_and_upright_edges_chamfered_together_turn_at_the_top_corners() {
    for (d, pin) in [(0.5, 53_702.991_515_286_9), (2.0, 53_501.119_846_381)] {
        let bare = bare_groove();
        let edges: Vec<EdgeId> = [p(0.0, 10.0, 40.0), p(-10.0, 0.0, 20.0), p(10.0, 0.0, 20.0)]
            .into_iter()
            .map(|q| edge_near(&bare, q))
            .collect();
        let both = blended(&bare, edges.clone(), Kind::Chamfer, d);
        let v = mass(&both);
        assert!(
            v > pin,
            "d {d}: {v}: the pin's chord setbacks take more, {pin}"
        );
        assert_eq!(
            (
                both.faces().len(),
                both.edges().len(),
                both.vertices().len()
            ),
            (11, 25, 16),
            "d {d}"
        );
        // the mitre is the cone and the plane's closed-form section, the cut the cone's
        // generator: nothing sampled
        let owed = scx_brep::op::sampled_warnings(&both);
        assert!(owed.is_empty(), "d {d}: {owed:?}");
        // truth apart from the corner: each chamfer's cut alone (the groove less what the
        // chamfer leaves), the three together less the arc's cut shared with each upright's
        let cut = |e: EdgeId| {
            boolean_of(
                &bare,
                &blended(&bare, vec![e], Kind::Chamfer, d),
                BooleanOp::Subtract,
            )
        };
        let [arc, left, right] = [edges[0], edges[1], edges[2]].map(cut);
        let shared = |x: &Brep| mass(&boolean_of(&arc, x, BooleanOp::Intersect));
        let truth = mass(&bare) - (mass(&arc) + mass(&left) + mass(&right))
            + shared(&left)
            + shared(&right);
        assert!(rel(v, truth) < 1e-9, "d {d}: {v} against {truth}");
    }
}
