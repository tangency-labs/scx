// Written for solidcorex. Apache-2.0.
//! Row `PF5212` (hell.sc Chamfer4, the peer's ask e): an equal 5 chamfer round the `-y` rim
//! of an elliptic hole through a wall that is a disc (r 24.2) joined G1 to a bar by concave
//! arcs (r 21): the rim crosses the disc/arc seams (B+, B-), where the wall's curvature jumps,
//! and on the arc the chamfer's outer foot runs over the arc/flat seam onto the bar's flat
//! side and back (C+, C-), though the rim stays on the arc. The rim is G1 everywhere.
//!
//! Truth (Brett's ruling D59, each foot 5 along its face's section in the rim's normal plane),
//! derived independently in `coord/notes/pf5145-truth`: removed 955.912465 (`hell_truth.py`
//! at 48/96 stations; 955.9134 at 24/64), so 107512.020890 chamfered. Smoothness
//! (`seam_turn.py`): at B the slot wall's rail turns 0.030 deg and the face creases
//! 0.020 deg at the slot rail, up to 0.394 deg in the section's middle (`B_CREASE`; the
//! law's section planes turn with the rim's curvature, which jumps there); at
//! C both rails and the face are smooth (under 0.002 deg, the differences' own noise). The
//! pin (and scx before the along law) builds pieces turning 1.07 and 13.66 deg and creasing
//! 1.41 and 9.75 deg there (docs/12 `chamfer-across-g1-seam-creased`).

//! The caps are the blend's faces, made along the edge they end (SolidCraft names faces by
//! that history).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn full_clean(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
}

// PF2646 -------------------------------------------------------------------

const R: f64 = 24.207_436_873_820_41;
const W: f64 = 9.690_418_405_122;
const RF: f64 = 21.0;
const X_END: f64 = -62.825_262_008_612_23;

/// Extrude1 and Fillet1: a disc of radius `R` and a bar `|y| <= W` out to `x = -62.8`, the bar's
/// sides joined to the disc by arcs of radius `RF`, `0 <= z <= 44`.
fn disc_bar() -> Brep {
    let doc = Document::default();
    let cy = W + RF;
    let cx = -((R + RF) * (R + RF) - cy * cy).sqrt();
    let k = R / (R + RF);
    let (t1, t2) = (at(cx * k, -cy * k), at(cx * k, cy * k));
    let segs = vec![
        Segment::arc(at(0.0, 0.0), t1, t2, Sense::Forward),
        Segment::arc(at(cx, cy), t2, at(cx, W), Sense::Reversed),
        Segment::line(at(cx, W), at(X_END, W)),
        Segment::line(at(X_END, W), at(X_END, -W)),
        Segment::line(at(X_END, -W), at(cx, -W)),
        Segment::arc(at(cx, -cy), at(cx, -W), t1, Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(44.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

const EA: f64 = 12.8;
const EB: f64 = 5.216_713_687_266_656;

/// Extrude3: the elliptic hole along y, centre `(x, z) = (-16, 18.8)`, its wall one face with
/// its seam at `x = -3.2`.
fn holed() -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, -32.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // local (u, v) is world (u, -v)
    let c = at(-16.0, -18.8);
    let (p, q) = (at(-16.0 + EA, -18.8), at(-16.0 - EA, -18.8));
    let segs = vec![
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [p, q], Sense::Forward),
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [q, p], Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let tool = extrude_joined(
        &region,
        &[vec![true, true]],
        &frame,
        Span::new(mm(0.0), mm(64.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&disc_bar(), &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The hole's rim on the `-y` side.
fn rim_minus_y(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let (u, w) = ((p.x + 16.0) / EA, (p.z - 18.8) / EB);
                p.y < -1.0 && (u * u + w * w - 1.0).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn tangent(b: &Brep, e: EdgeId, at_start: bool) -> (Point3, Vec3) {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("no curve")
    };
    let h = interval.length() * 1e-6;
    let (t0, t1) = if at_start {
        (interval.min(), interval.min() + h)
    } else {
        (interval.max() - h, interval.max())
    };
    let (p0, p1) = (curve.point(t0), curve.point(t1));
    let p = if at_start { p0 } else { p1 };
    (p, (p1 - p0) * (1.0 / (p1 - p0).length()))
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    a.angle_between(b).unwrap().to_degrees()
}

/// The along law's truth: 955.912465 removed from the holed body's 108467.933354976
/// (`hell_truth.py 5 along 48 96`), good to about 1e-3 (24/64 reads 955.9134): the bound
/// below is twice that.
const TRUTH_CHAMFERED: f64 = 107_512.020_890;

/// The largest turn asserted where two chamfer faces meet, or two of their rails on one face:
/// the along law's own turn at B (0.030 deg on the slot wall's rail, 0.020 deg across the
/// face, `seam_turn.py`) with room for the faces' fits, far under the creased pieces' 1.07 to
/// 13.66 deg.
const SMOOTH_DEG: f64 = 0.1;

/// The outer foot at each joint B (the rim over the disc/arc seam, `seam_turn.py`'s station at
/// B+ and its mirror in `z = 18.8`), where the face of the arc's link, run on past its joint,
/// is split by the joint's section (row PF6113, t2 1221zzNF).
const B_OUTER_FOOT: [[f64; 3]; 2] = [
    [-17.906_3, -16.292_5, 28.962_6],
    [-17.906_3, -16.292_5, 8.637_4],
];

/// The turn of the law's surface across its section at B, at nine points from the outer foot
/// to the slot wall's (degrees): the ruled face's crease `seam_turn.py` reads at the slot
/// rail (0.020), read the same way along the section (`(1 - s)` of the outer rail's one-sided
/// tangents and `s` of the slot rail's, h 1e-5). The section turns most in its middle: the
/// rails' speeds step there in different ratios.
const B_CREASE: [f64; 9] = [
    0.000_5, 0.161_5, 0.282_5, 0.360_7, 0.394_1, 0.380_2, 0.315_8, 0.197_2, 0.020_0,
];

/// Where two rails meet on one face: the five of the pieces' rails, and each rib's two feet
/// (row PF6113). At the slot wall's seam the wall's rails meet, and the disc's rail runs on: the two
/// links there are one face (row PF6007).
const JOINTS: usize = 9;

/// The chamfer across the wall's G1 seams is smooth there: its faces meet G1 and its rails on
/// each face run on without a turn, at B (the rim over the disc/arc seam) and C (its outer foot
/// over the arc/flat seam and back); the volume is the along law's.
#[test]
fn a_chamfer_across_g1_seams_with_a_curvature_jump_is_smooth_and_holds_the_along_volume() {
    let body = holed();
    let rim = rim_minus_y(&body);
    assert_eq!(rim.len(), 3);
    let ask = BlendAsk {
        edges: rim,
        size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    let b = &done.done.body;
    full_clean(b);
    let got = vol(b);
    assert!(
        (got - TRUTH_CHAMFERED).abs() <= 2e-3,
        "{got} vs {TRUTH_CHAMFERED}"
    );
    let made: std::collections::BTreeSet<_> =
        done.made.iter().map(scx_blend::MadeFace::face).collect();
    // the faces meet G1 along every edge between two chamfer faces, but the rib at each joint
    // B, which turns as the law's surface does
    let (mut seams, mut ribs) = (0, 0);
    for e in b.edges() {
        let fs: Vec<_> = e.fins().map(|f| f.face).collect();
        if fs.iter().filter(|f| made.contains(f)).count() != 2 {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (a, z) = (curve.point(interval.min()), curve.point(interval.max()));
        let outer = |q: Point3| {
            B_OUTER_FOOT
                .iter()
                .any(|&[x, y, z]| (q - Point3::new(x, y, z)).length() < 1e-3)
        };
        let rib = match (outer(a), outer(z)) {
            (true, false) => Some(false),
            (false, true) => Some(true),
            _ => None,
        };
        for i in 0..=8 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
            let n: Vec<_> = fs
                .iter()
                .map(|f| {
                    scx_bodyq::face_normal_at(b, *f, p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap()
                })
                .collect();
            let crease = angle(n[0], n[1]);
            match rib {
                Some(back) => {
                    let want = B_CREASE[if back { 8 - i } else { i } as usize];
                    assert!(
                        (crease - want).abs() <= 0.005,
                        "{:?} at {p:?}: {crease} deg against {want}",
                        e.id()
                    );
                }
                None => assert!(crease <= SMOOTH_DEG, "{:?} at {p:?}: {crease} deg", e.id()),
            }
        }
        seams += 1;
        ribs += usize::from(rib.is_some());
    }
    // none at the slot wall's seam, which splits no blend (row PF6007)
    assert_eq!((seams, ribs), (6, 2));
    // the rails on each face run on without a turn where two of them meet
    let rails: Vec<_> = b
        .edges()
        .filter(|e| e.fins().filter(|f| made.contains(&f.face)).count() == 1)
        .map(scx_brep::Edge::id)
        .collect();
    let other = |e: EdgeId| {
        b.edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|f| !made.contains(f))
            .unwrap()
    };
    let mut joints = 0;
    for (i, &a) in rails.iter().enumerate() {
        for &c in rails.iter().skip(i + 1) {
            if other(a) != other(c) {
                continue;
            }
            let (ea, ec) = (b.edge(a).unwrap(), b.edge(c).unwrap());
            for (sa, va) in [(true, ea.start().id()), (false, ea.end().id())] {
                for (sc, vc) in [(true, ec.start().id()), (false, ec.end().id())] {
                    if va != vc {
                        continue;
                    }
                    // each direction leaving the vertex
                    let ((p, ta), (_, tc)) = (tangent(b, a, sa), tangent(b, c, sc));
                    let ta = if sa { ta } else { ta * -1.0 };
                    let tc = if sc { tc } else { tc * -1.0 };
                    let turn = 180.0 - angle(ta, tc);
                    assert!(turn <= SMOOTH_DEG, "{a:?}/{c:?} at {p:?}: {turn} deg");
                    joints += 1;
                }
            }
        }
    }
    assert_eq!(joints, JOINTS);
}
