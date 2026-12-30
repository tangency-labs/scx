// Written for solidcorex. Apache-2.0.
//! A flat on a round bar drafted past the bar's far rim (the pin's #30655, SolidCraft #3639): a
//! cylinder R 20.5 x 36 less everything past y = 11, its flat drafted about its chord on the top
//! cap (neutral plane z = 36, pull +z). Past `atan((20.5 - 11) / 36)` = 14.78 degrees the new
//! plane leaves the cylinder before the bottom cap, and the strip of wall between the old flat
//! and the new plane comes back (`scx_local`'s `draft::rim`).
//!
//! **Truth.** The pin's reference volumes integrate the disc clipped by
//! `y <= 11 + (36 - z) tan(angle)` over the height, split where the plane is tangent to the
//! cylinder; a bore of radius 2 through the bar takes `144 pi` more.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::draft_faces;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full))
        .unwrap()
        .class
}

/// `b` less the block from `(-30, y, -5)` 60 x 20 x 50: everything past y = `y`.
fn cut_at(b: &Brep, y: f64) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(-30.0, y, -5.0), Vec3::Z, Vec3::X).unwrap();
    let cut = scx_make::block(&f, [60.0, 20.0, 50.0].map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(b, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The cylinder of radius `r` x 36 on z = 0 less everything past y = `flat`, with a bore of
/// radius 2 along z through `(0, y)` where `bore` is `Some(y)`.
fn d_bar(r: f64, flat: f64, bore: Option<f64>) -> Brep {
    let doc = Document::default();
    let c = scx_make::cylinder(&Frame::WORLD, mm(r), mm(36.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = cut_at(&c, flat);
    match bore {
        Some(y) => bored(&b, y, [-2.0, 40.0]),
        None => b,
    }
}

/// `b` less a cylinder of radius 2 along z through `(0, y)` from z `at[0]` for `at[1]`.
fn bored(b: &Brep, y: f64, at: [f64; 2]) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(0.0, y, at[0]), Vec3::Z, Vec3::X).unwrap();
    let hole = scx_make::cylinder(&f, mm(2.0), mm(at[1]), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(b, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The plane face on y = `y`.
fn flat_at(b: &Brep, y: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().cross(Vec3::Y).length() < 1e-12
                    && (p.frame().origin().y - y).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The one edge through `p` (to 0.05, at a thousand points of each edge).
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=1000).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 1000.0;
                (curve.point(t) - p).length() < 0.05
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [one] = found.as_slice() else {
        panic!("edges at {p:?}: {found:?}");
    };
    *one
}

/// Checks that `images` are the whole top arc of a bar of radius `r` with its flat at y =
/// `flat_y` drafted `degrees` about the top chord: circular pieces on z = 36 from one end of
/// the chord to the other. Short of the lower rim (`atan((r - flat_y) / 36)`) the wall is open
/// and the arc one edge. Past it the drafted flat leaves the bottom rim whole, the wall closes
/// round it and its seam runs from that rim up to the top's boundary: it ends on a free ruling
/// of the wall (row `PF5460`), not on the drafted flat's curve (one smooth edge) or at a
/// corner of the chord, and parts the arc in two there.
fn top_arc_pieces(b: &Brep, images: &[EdgeId], r: f64, flat_y: f64, degrees: f64, what: &str) {
    let closed = degrees.to_radians() > fmath::atan((r - flat_y) / 36.0);
    assert_eq!(
        images.len(),
        if closed { 2 } else { 1 },
        "{what}: {images:?}"
    );
    let x0 = (r * r - flat_y * flat_y).sqrt();
    let mut ends = Vec::new();
    for &e in images {
        let edge = b.edge(e).unwrap();
        assert!(
            matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ),
            "{what}: {e:?} not an arc"
        );
        for v in edge.ends() {
            let q = b.vertex(v).unwrap().point();
            assert!(
                (q.z - 36.0).abs() < 1e-9 && (fmath::hypot(q.x, q.y) - r).abs() < 1e-9,
                "{what}: {q:?}"
            );
            ends.push((v, q));
        }
    }
    let shared: Vec<_> = ends
        .iter()
        .filter(|(v, _)| ends.iter().filter(|(w, _)| w == v).count() == 2)
        .collect();
    if closed {
        assert_eq!(shared.len(), 2, "{what}: the pieces meet at one vertex");
        // the two pieces and the seam
        assert_eq!(
            b.edges()
                .filter(|e| e.ends().contains(&shared[0].0))
                .count(),
            3,
            "{what}"
        );
    }
    for chord_end in [
        Point3::new(x0, flat_y, 36.0),
        Point3::new(-x0, flat_y, 36.0),
    ] {
        assert_eq!(
            ends.iter()
                .filter(|(_, q)| (*q - chord_end).length() < 1e-9)
                .count(),
            1,
            "{what}: {chord_end:?}"
        );
    }
}

/// The flat `flat` of `b` drafted `degrees` about its trace on z = `neutral`, pulled along
/// `pull`.
fn drafted(
    b: &Brep,
    flat: FaceId,
    degrees: f64,
    neutral: f64,
    pull: UnitVec3,
) -> Result<scx_brep::op::Done<scx_local::Drafted>, scx_offset::OffsetError> {
    let plane = Plane::new(Frame::new(Point3::new(0.0, 0.0, neutral), Vec3::Z, Vec3::X).unwrap());
    with_cx(|cx| {
        draft_faces(
            b,
            &[flat],
            &plane,
            pull,
            scx_local::DraftAngle::FromPull(degrees * DEG),
            cx,
        )
    })
}

/// After the pin's `a_cylinder_flat_drafts_past_the_lower_rim`: each angle from just short of
/// the rim to 20 degrees, with and without a bore through the bar at y = -6. Each is one solid
/// of the closed-form volume, its flat drafted (one face of the result comes from it) and the
/// bore kept. A bore through the flat (at y = 10.2, reaching y = 12.2) is not the route's: the
/// draft is refused.
#[test]
fn a_cylinder_flat_drafts_past_the_lower_rim() {
    for (degrees, plain) in [
        (14.78, 44_113.655_202),
        (14.7826, 44_114.283_430),
        (14.7829, 44_114.355_904),
        (14.79, 44_116.070_287),
        (15.0, 44_166.059_856),
        (18.0, 44_755.735_525),
        (20.0, 45_053.297_035),
    ] {
        for bore in [None, Some(-6.0)] {
            let what = format!("{degrees} degrees, bore {bore:?}");
            let b = d_bar(20.5, 11.0, bore);
            let flat = flat_at(&b, 11.0);
            let bore_face = bore.map(|_| {
                b.faces()
                    .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 3.0))
                    .unwrap()
                    .id()
            });
            let done = drafted(&b, flat, degrees, 36.0, UnitVec3::Z)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(class(&done.body), Class::Solid, "{what}");
            let want = plain - bore.map_or(0.0, |_| 144.0 * PI);
            let got = vol(&done.body);
            assert!((got - want).abs() < 1e-3, "{what}: {got} vs {want}");
            assert_eq!(done.changes.faces.kept(flat).len(), 1, "{what}");
            if let Some(g) = bore_face {
                assert_eq!(done.changes.faces.kept(g).len(), 1, "{what}");
            }
        }
    }
    let breakout = d_bar(20.5, 11.0, Some(10.2));
    let flat = flat_at(&breakout, 11.0);
    assert!(drafted(&breakout, flat, 20.0, 36.0, UnitVec3::Z).is_err());
}

/// After the pin's `both_40_mm_cylinder_flats_draft_past_the_lower_rim`: R 20 bars flatted at
/// y = 11.5 and 13, drafted 20 degrees.
#[test]
fn both_40_mm_cylinder_flats_draft_past_the_lower_rim() {
    for (flat_y, want) in [(11.5, 43_378.508_967), (13.0, 44_083.693_718)] {
        let b = d_bar(20.0, flat_y, None);
        let done = drafted(&b, flat_at(&b, flat_y), 20.0, 36.0, UnitVec3::Z).unwrap();
        assert_eq!(class(&done.body), Class::Solid, "flat at {flat_y}");
        let got = vol(&done.body);
        assert!(
            (got - want).abs() < 1e-3,
            "flat at {flat_y}: {got} vs {want}"
        );
    }
}

/// After the pin's `a_drafted_cylinder_flat_keeps_the_top_edge_for_a_later_fillet`: the old top
/// chord (through (0, 11, 36)) and the top arc (through (12.3, -16.4, 36)) stay at the neutral
/// plane, and a later fillet saved on either finds it whole through the draft's lineage and
/// rounds it 0.25 (each piece of the arc also named and rounded on its own, to the same round):
/// the chord is the one image of its old edge; the arc's images are its two pieces, parted
/// where the wall's seam now ends past the lower rim ([`top_arc_pieces`]), one through
/// (12.3, -16.4, 36).
#[test]
fn a_drafted_cylinder_flat_keeps_the_top_edge_for_a_later_fillet() {
    for degrees in [14.78, 14.79, 20.0] {
        let b = d_bar(20.5, 11.0, None);
        let flat = flat_at(&b, 11.0);
        let rim = [
            ("top chord", Point3::new(0.0, 11.0, 36.0)),
            ("top arc", Point3::new(12.3, -16.4, 36.0)),
        ];
        let before = rim.map(|(_, p)| edge_at(&b, p));
        let done = drafted(&b, flat, degrees, 36.0, UnitVec3::Z).unwrap();
        for ((label, p), input) in rim.into_iter().zip(before) {
            let what = format!("{degrees} degrees, {label}");
            let output = done.changes.edges.kept(input);
            assert!(output.contains(&edge_at(&done.body, p)), "{what}");
            if label == "top arc" {
                top_arc_pieces(&done.body, &output, 20.5, 11.0, degrees, &what);
            } else {
                assert_eq!(output.len(), 1, "{what}");
            }
            let round = |edges: Vec<EdgeId>| {
                let ask = BlendAsk {
                    edges,
                    size: AskSize::Radius(mm(0.25)),
                    section: Section::Circle,
                };
                let r = with_cx(|cx| blend(&done.body, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                vol(&r.done.body)
            };
            // the saved whole-edge round (every image), and each piece on its own: named by a
            // pick at its middle, it alone, and rounded from there it runs on across the seam's
            // vertex: the same round
            let whole = round(output.clone());
            for &piece in &output {
                let EdgeShape::Curve { curve, interval } = done.body.edge(piece).unwrap().shape()
                else {
                    panic!("{what}: {piece:?}");
                };
                let mid = curve.point(0.5 * (interval.min() + interval.max()));
                assert_eq!(edge_at(&done.body, mid), piece, "{what}");
                let alone = round(vec![piece]);
                assert!(
                    (whole - alone).abs() < 1e-9 * whole,
                    "{what}: {piece:?} {whole} vs {alone}"
                );
            }
            let picked = round(vec![edge_at(&done.body, p)]);
            assert!(
                (whole - picked).abs() < 1e-9 * whole,
                "{what}: {whole} vs {picked}"
            );
        }
    }
}

/// After the pin's `a_cylinder_flat_can_draft_past_the_upper_rim`: the hinge on the bottom cap
/// (neutral z = 0, pull -z), the same volume by symmetry.
#[test]
fn a_cylinder_flat_can_draft_past_the_upper_rim() {
    let b = d_bar(20.5, 11.0, None);
    let done = drafted(&b, flat_at(&b, 11.0), 20.0, 0.0, -UnitVec3::Z).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let got = vol(&done.body);
    assert!((got - 45_053.297_035).abs() < 1e-3, "{got}");
}

/// After the pin's `a_double_d_shaft_keeps_its_opposite_flat_when_drafted`: flats at y = 11 and
/// y = -11; the first drafted 5 degrees (short of the rim, not the route) grows the bar and
/// keeps the other.
#[test]
fn a_double_d_shaft_keeps_its_opposite_flat_when_drafted() {
    let doc = Document::default();
    let one = d_bar(20.5, 11.0, None);
    let f = Frame::new(Point3::new(-30.0, -30.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let cut = scx_make::block(&f, [60.0, 19.0, 50.0].map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&one, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (flat, opposite) = (flat_at(&b, 11.0), flat_at(&b, -11.0));
    let done = drafted(&b, flat, 5.0, 36.0, UnitVec3::Z).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert!(vol(&done.body) > vol(&b));
    assert_eq!(done.changes.faces.kept(opposite), vec![opposite]);
}

/// The D of a circle R 20.5 and its chord at y = 11, extruded 36 along z.
fn extruded_d() -> Brep {
    let x0 = (20.5_f64 * 20.5 - 11.0 * 11.0).sqrt();
    let (a, b) = (Point2::new(x0, 11.0), Point2::new(-x0, 11.0));
    let segments = vec![
        Segment::line(a, b),
        Segment::arc(Point2::new(0.0, 0.0), b, a, Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(36.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// After the pin's `extruded_d_drafts_past_the_lower_rim`: the D sketch extruded (its wall one
/// face, its seam where the arc starts), drafted 20 degrees, keeps its top chord and arc.
#[test]
fn extruded_d_drafts_past_the_lower_rim() {
    let b = extruded_d();
    let flat = flat_at(&b, 11.0);
    let rim = [Point3::new(0.0, 11.0, 36.0), Point3::new(12.3, -16.4, 36.0)];
    let before = rim.map(|p| edge_at(&b, p));
    let done = drafted(&b, flat, 20.0, 36.0, UnitVec3::Z).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let got = vol(&done.body);
    assert!((got - 45_053.297_035).abs() < 1e-3, "{got}");
    assert_eq!(done.changes.faces.kept(flat).len(), 1);
    for (p, input) in rim.into_iter().zip(before) {
        assert_eq!(
            done.changes.edges.kept(input),
            vec![edge_at(&done.body, p)],
            "{p:?}"
        );
    }
}

/// After the pin's `extruded_d_with_bore_reports_opening_and_rolls_back`: the extruded D with a
/// bore R 2 through (0, -6). The pin refuses it (its defeature does not close the opening);
/// here the flat is deleted with the bore kept, and the draft builds the closed form less the
/// bore.
#[test]
fn extruded_d_with_bore_drafts_past_the_lower_rim() {
    let b = bored(&extruded_d(), -6.0, [-1.0, 38.0]);
    let done = drafted(&b, flat_at(&b, 11.0), 20.0, 36.0, UnitVec3::Z).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let want = 45_053.297_035 - 144.0 * PI;
    let got = vol(&done.body);
    assert!((got - want).abs() < 1e-3, "{got} vs {want}");
}

/// The cylinder of radius `r` x 36 on z = 0, its frame's `x` (where its seam starts) at
/// `seam` radians about z, less everything past y = `flat`.
fn framed_d_bar(r: f64, flat: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
    let c = scx_make::cylinder(&f, mm(r), mm(36.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    cut_at(&c, flat)
}

/// After the pin's `app_framed_cylinder_flat_drafts_past_the_lower_rim`: the pin's four bars
/// with the cylinder's seam started where the app starts it (0.6131 radians, just inside the
/// part the flat takes off), along the flat's normal (+y, the middle of that part), and at
/// 0 and 270 degrees. Each drafts to the closed-form volume with its flat and top chord kept,
/// its top arc kept as the two pieces the wall's seam parts it into ([`top_arc_pieces`]), and
/// no corner at the chord's ends carries the seam: each end of the top chord has three edges,
/// so the top arc (both pieces), the old chord and every edge of the cut round 1 mm (the
/// four-edge corner a seam left at a chord end refused those rounds, `ViaSetback`).
#[test]
fn a_cylinder_flat_drafts_past_the_lower_rim_wherever_its_seam_starts() {
    for (k, seam) in [0.6131, 90.0 * DEG, 0.0, 270.0 * DEG]
        .into_iter()
        .enumerate()
    {
        for (r, flat_y, degrees, want) in [
            (20.5, 11.0, 15.0, 44_166.059_856),
            (20.5, 11.0, 20.0, 45_053.297_035),
            (20.0, 11.5, 20.0, 43_378.508_967),
            (20.0, 13.0, 20.0, 44_083.693_718),
        ] {
            let what = format!("seam {seam}, R {r}, flat {flat_y}, {degrees} degrees");
            let b = framed_d_bar(r, flat_y, seam);
            let flat = flat_at(&b, flat_y);
            let top = [Point3::new(0.0, flat_y, 36.0), Point3::new(0.0, -r, 36.0)];
            let before = top.map(|p| edge_at(&b, p));
            let [chord_in, arc_in] = before;
            let done = drafted(&b, flat, degrees, 36.0, UnitVec3::Z)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(class(&done.body), Class::Solid, "{what}");
            let got = vol(&done.body);
            assert!((got - want).abs() < 1e-3, "{what}: {got} vs {want}");
            let [new] = done.changes.faces.kept(flat)[..] else {
                panic!("{what}: the flat's images");
            };
            let chord = edge_at(&done.body, top[0]);
            assert_eq!(
                done.changes.edges.kept(chord_in),
                vec![chord],
                "{what}: the chord"
            );
            let arc = done.changes.edges.kept(arc_in);
            top_arc_pieces(&done.body, &arc, r, flat_y, degrees, &what);
            let ends = done.body.edge(chord).unwrap().ends();
            for v in ends {
                let n = done.body.edges().filter(|e| e.ends().contains(&v)).count();
                assert_eq!(n, 3, "{what}: edges at a chord end");
            }
            // The rounds on the first two framings, the R 20.5 bars.
            if k > 1 || r < 20.5 {
                continue;
            }
            let mut round = vec![vec![chord], arc];
            round.extend(
                done.body
                    .face(new)
                    .unwrap()
                    .uses()
                    .map(scx_brep::Use::edge)
                    .filter(|e| {
                        e.fins().any(|fin| {
                            matches!(
                                done.body.face(fin.face).map(scx_brep::Face::surface),
                                Some(Surface::Cylinder(_))
                            )
                        })
                    })
                    .map(|e| vec![e.id()]),
            );
            for e in round {
                let ask = BlendAsk {
                    edges: e.clone(),
                    size: AskSize::Radius(mm(1.0)),
                    section: Section::Circle,
                };
                let rounded = with_cx(|cx| blend(&done.body, &[ask], cx))
                    .unwrap_or_else(|er| panic!("{what}: round {e:?}: {er:?}"));
                assert_eq!(class(&rounded.done.body), Class::Solid, "{what}: {e:?}");
            }
        }
    }
}
