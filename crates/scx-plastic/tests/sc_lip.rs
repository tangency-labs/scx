// Written for solidcorex. Apache-2.0.
//! SolidCraft's lip tests of batch B11 (row PF3018) as scx library tests: a shelled body built
//! as SolidCraft's script builds it (box, fillet, shell), then [`raise_band`] for a lip and the
//! [`rim_band`] footprint cut down for a groove, judged by closed forms of the band's area.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, closest_to_point, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_plastic::{Lip, Rim, raise_band, rim_band};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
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
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// SolidCraft's `solid.box` from `corner`.
fn block(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        p3(corner),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        scx_make::block(&f, [mm(size[0]), mm(size[1]), mm(size[2])], cx)
            .unwrap()
            .body
    })
}

/// The face a SolidCraft pick at `q` names: the nearest, within 1e-6.
fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let fs: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near = closest_to_point(b, &fs, &[], p3(q), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "no face at {q:?}");
    match near.member {
        Entity::Face(f) => f,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// The edge a SolidCraft pick at `q` names: the straight edge through it.
fn line_edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = p3(q);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (a, z) = (curve.point(interval.min()), curve.point(interval.max()));
                let (d, t) = (z - a, q - a);
                let s = t.dot(d) / d.dot(d);
                (0.0..=1.0).contains(&s) && (t - d * s).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// SolidCraft's `solid.shell`, open at the face at `open`, `t` inside.
fn shelled(b: &Brep, open: [f64; 3], t: f64) -> Brep {
    let f = face_at(b, open);
    with_cx(|cx| shell(b, &[f], mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

fn lipped(b: &Brep, at: [f64; 3], width: f64, height: f64, rim: Rim) -> Brep {
    let lip = Lip {
        at: p3(at),
        width,
        height,
        rim,
    };
    with_cx(|cx| raise_band(b, &lip, cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .body
        .body()
        .clone()
}

/// SolidCraft's groove: the band's footprint ([`rim_band`], carried 1 past the rim into the
/// cavity) cut `depth` down from the rim.
fn grooved(b: &Brep, at: [f64; 3], width: f64, depth: f64) -> Brep {
    let doc = Document::default();
    let band = rim_band(b, p3(at), width, 1.0, Rim::Inner, &doc).unwrap();
    let cutter = with_cx(|cx| {
        extrude(
            &band.region,
            &band.plane,
            Span::new(mm(-depth), mm(0.0)),
            cx,
        )
        .unwrap()
        .body
    });
    with_cx(|cx| boolean(b, &cutter, BooleanOp::Subtract, cx).unwrap().body)
}

/// SolidCraft `engine/src/tests.rs::lip_on_a_rim_in_line_with_another_face`: an 80 x 50 x 30
/// box shelled 2 open at the top, a 20 x 10 x 1 notch cut under its floor whose wall lies in
/// the plane y = 25 through the pick. The pick names the rim, the face the point lies on, not
/// the first face whose plane runs through it: the band inside the rim, 1 wide and 2 high,
/// `(78 x 48 - 76 x 46) x 2`.
#[test]
fn lip_on_a_rim_in_line_with_another_face() {
    let b = shelled(
        &block([0.0; 3], [80.0, 50.0, 30.0]),
        [40.0, 25.0, 30.0],
        2.0,
    );
    let notch = block([30.0, 25.0, 0.0], [20.0, 10.0, 1.0]);
    let b = with_cx(|cx| boolean(&b, &notch, BooleanOp::Subtract, cx).unwrap().body);
    let v0 = vol(&b);
    let l = lipped(&b, [1.0, 25.0, 30.0], 1.0, 2.0, Rim::Inner);
    sound("lip", &l);
    let added = vol(&l) - v0;
    assert!((added - 496.0).abs() < 1e-9 * 496.0, "{added}");
}

/// The area of a `w x h` rectangle with its corners rounded `r`.
fn ar(w: f64, h: f64, r: f64) -> f64 {
    w * h - (4.0 - PI) * r * r
}

/// SolidCraft `engine/src/tests/robustness.rs::lip_on_a_rounded_shelled_rim` (#29): an
/// 80 x 60 x 30 box, its vertical edges rounded 6, shelled 2 open at the top. A lip 1 wide
/// and 1.5 high inside the rim adds the band between the 76 x 56 cavity rounded 4 and the
/// 78 x 58 rounded 5; an outside lip the band between 80 x 60 rounded 6 and 78 x 58 rounded 5;
/// a groove removes the inside band 1.5 deep. (The lip's walls continue the shell's walls,
/// which a Boolean join could not do.)
#[test]
fn lip_on_a_rounded_shelled_rim() {
    let b = block([-40.0, -30.0, 0.0], [80.0, 60.0, 30.0]);
    let picks: Vec<EdgeId> = [
        [40.0, 30.0, 15.0],
        [-40.0, 30.0, 15.0],
        [-40.0, -30.0, 15.0],
        [40.0, -30.0, 15.0],
    ]
    .iter()
    .map(|&q| line_edge_at(&b, q))
    .collect();
    let angles = ChainAngles {
        join: 2f64.to_radians(),
        smooth: 0.5f64.to_radians(),
        stop_where_creases_close: true,
    };
    let edges = tangent_edge_chain(
        &b,
        &picks,
        &[],
        angles,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges;
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(6.0)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
    let b = shelled(&b, [0.0, 0.0, 30.0], 2.0);
    let v0 = vol(&b);
    let inside = ar(78.0, 58.0, 5.0) - ar(76.0, 56.0, 4.0);
    let outside = ar(80.0, 60.0, 6.0) - ar(78.0, 58.0, 5.0);
    let at = [0.0, 29.0, 30.0];
    for (what, got, want) in [
        (
            "inside",
            vol(&lipped(&b, at, 1.0, 1.5, Rim::Inner)),
            v0 + inside * 1.5,
        ),
        (
            "outside",
            vol(&lipped(&b, at, 1.0, 1.5, Rim::Outer)),
            v0 + outside * 1.5,
        ),
        ("groove", vol(&grooved(&b, at, 1.0, 1.5)), v0 - inside * 1.5),
    ] {
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} vs {want}");
    }
    sound("groove", &grooved(&b, at, 1.0, 1.5));
}
