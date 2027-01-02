// Written for solidcorex. Apache-2.0.
//! A chamfer or round along a side edge of a sweep scaled on its way, stored (row PF7718).
//! Turned on its way, the walls beside the edge are path sweeps, and the blend's face keeps them
//! as its supports, run on past the path's ends; their record states that range, so the body is
//! written, read back to the bit and written again the same.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Definition, Motion, Surface};

/// The height swept, and the scale at its end.
const HEIGHT: f64 = 10.0;
const SCALE: f64 = 0.5;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `outline` swept straight up `HEIGHT`, turned by `twist` degrees and scaled to `SCALE`.
fn swept(outline: Vec<Segment>, twist: f64) -> Brep {
    let doc = Document::default();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, HEIGHT),
        }],
        doc.resolution(),
    )
    .unwrap();
    sweep(
        &Region::new(outline, Vec::new(), doc.resolution()).unwrap(),
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        &path,
        &PathFrame::Shaped(Shape {
            twist: twist.to_radians(),
            end_scale: SCALE,
            ..Shape::PLAIN
        }),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The 10 x 4 rectangle about the origin.
fn rectangle() -> Vec<Segment> {
    let c = [(-5.0, -2.0), (5.0, -2.0), (5.0, 2.0), (-5.0, 2.0)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// The side edge that starts at `at`: the one through where the sweep takes it half way up.
fn side(b: &Brep, at: Point2, twist: f64) -> EdgeId {
    let (s, c) = fmath::sin_cos((0.5 * twist).to_radians());
    let k = 0.5 * (1.0 + SCALE);
    let q = Point3::new(
        k * (c * at.x - s * at.y),
        k * (s * at.x + c * at.y),
        0.5 * HEIGHT,
    );
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                (curve.point(t) - q).length() < 5e-3
            })
        })
        .map(scx_brep::Edge::id)
        .unwrap()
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

/// `b` is a solid the `Full` check finds nothing wrong with; `clean` where it also leaves
/// nothing undecided (under Prove a turned wall beside a blend leaves pairs the check cannot settle).
fn sound(b: &Brep, clean: bool, proofs: Proofs, what: &str) {
    let r = with_cx(proofs, |cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty(), "{what}: {r:?}");
    assert!(!clean || r.is_clean(), "{what}: {r:?}");
}

/// `b` with `edges` chamfered (equal setbacks) or rounded by `size`.
fn blended(b: &Brep, edges: Vec<EdgeId>, chamfer: bool, size: f64, proofs: Proofs) -> Brep {
    let mm = Length::from_mm(size);
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm)), Section::Chord)
    } else {
        (Size::Radius(mm), Section::Circle)
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    with_cx(proofs, |cx| {
        blend_with(b, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    })
}

/// How many supports of `b`'s blend faces are path sweeps run on past their path's ends.
fn run_on(b: &Brep) -> usize {
    let on = |s: &Surface| {
        matches!(s, Surface::Procedural(p)
            if matches!(p.definition(), Definition::Sweep(s)
                if matches!(s.motion(), Motion::Path(m) if !m.on_path())))
    };
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => Some(b.base().blend().supports().clone()),
                _ => None,
            },
            _ => None,
        })
        .flatten()
        .filter(|s| on(s.surface()))
        .count()
}

/// `b` reads back from its record, binary and text, with the same surfaces to the bit, and
/// writes the same record again. The body read.
fn stores(b: &Brep, what: &str) -> Brep {
    let doc = Document::default();
    let bytes = scx_record::encode(b).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let back = scx_record::decode(&bytes, &doc, scx_record::Limits::DEFAULT)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_eq!(scx_record::encode(&back).unwrap(), bytes, "{what}");
    for (f, g) in b.faces().zip(back.faces()) {
        assert_eq!(f.surface(), g.surface(), "{what}");
    }
    let text = scx_record::write_text(b).unwrap();
    let again = scx_record::read_text(&text, &doc, scx_record::Limits::DEFAULT).unwrap();
    assert_eq!(scx_record::encode(&again).unwrap(), bytes, "{what}: text");
    back
}

/// A 10 x 4 rectangle swept 10 up, scaled to a half, one side edge chamfered or rounded by
/// 0.5, straight and turned by 60 degrees, under both proof modes: it stores.
///
/// Untwisted, the walls are planes in shape: the frustum is `10 (40 + 20 + 10) / 3`, and the
/// edge, from `(5, 2, 0)` to `(2.5, 1, 10)`, loses the section square to it over its whole
/// length (its ends lie in parallel planes). With the walls' normals `(1, 0, 1/4)` and
/// `(0, 1, 1/10)`, the angle inside the solid has the cosine `q = -(n . m)`: a chamfer takes
/// `d^2 sin / 2`, a round `r^2 (cot(a / 2) - (pi - a) / 2)`.
#[test]
fn a_scaled_sweep_with_a_blended_side_edge_stores() {
    let corner = Point2::new(5.0, 2.0);
    let d = 0.5;
    let a = fmath::acos(-0.025 / (1.0625_f64 * 1.01).sqrt());
    let length = (2.5_f64 * 2.5 + 1.0 + 100.0).sqrt();
    for twist in [0.0, 60.0] {
        let plain = swept(rectangle(), twist);
        let whole = HEIGHT * 70.0 / 3.0;
        assert!((vol(&plain) - whole).abs() < 1e-4, "{}", vol(&plain));
        stores(&plain, "the sweep alone");
        let edge = side(&plain, corner, twist);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for chamfer in [true, false] {
                let what = format!("twist {twist}, chamfer {chamfer}, {proofs:?}");
                let b = blended(&plain, vec![edge], chamfer, d, proofs);
                assert_eq!(b.faces().count(), 7, "{what}");
                // Untwisted, the supports are the walls' planes, which have no end to run past.
                assert_eq!(run_on(&b) > 0, twist != 0.0, "{what}: supports that run on");
                let took = whole - vol(&b);
                if twist == 0.0 {
                    let section = if chamfer {
                        0.5 * d * d * fmath::sin(a)
                    } else {
                        d * d * (1.0 / fmath::tan(0.5 * a) - 0.5 * (PI - a))
                    };
                    let want = section * length;
                    assert!((took - want).abs() < 1e-4, "{what}: {took} for {want}");
                }
                sound(
                    &stores(&b, &what),
                    twist == 0.0 || proofs == Proofs::Sample,
                    proofs,
                    &what,
                );
            }
        }
    }
}

/// Two slots crossed at the middle, swept 10 up, turned by 60 degrees and scaled to a half,
/// their four inner side edges chamfered by 1: the chamfers' supports run on at both
/// ends, and the body stores. The sweep alone is its outline's area times `10 (1 + 1/2 +
/// 1/4) / 3`; the chamfers fill the inner corners, so they add.
#[test]
fn crossed_slots_with_their_inner_side_edges_chamfered_store() {
    let (w, h) = (1.99997, 2.0);
    let q = Point2::new;
    let line = Segment::line;
    let arc = |c, a, b| Segment::arc(c, a, b, Sense::Forward);
    let outline = vec![
        line(q(w, -7.5), q(w, -h)),
        line(q(w, -h), q(5.0, -h)),
        arc(q(5.0, 0.0), q(5.0, -h), q(5.0, h)),
        line(q(5.0, h), q(w, h)),
        line(q(w, h), q(w, 7.5)),
        arc(q(0.0, 7.5), q(w, 7.5), q(-w, 7.5)),
        line(q(-w, 7.5), q(-w, h)),
        line(q(-w, h), q(-5.0, h)),
        arc(q(-5.0, 0.0), q(-5.0, h), q(-5.0, -h)),
        line(q(-5.0, -h), q(-w, -h)),
        line(q(-w, -h), q(-w, -7.5)),
        arc(q(0.0, -7.5), q(-w, -7.5), q(w, -7.5)),
    ];
    let area = 30.0 * w + PI * w * w + 20.0 * h + PI * h * h - 4.0 * w * h;
    let whole = area * HEIGHT * 1.75 / 3.0;
    let plain = swept(outline, 60.0);
    assert!((vol(&plain) - whole).abs() < 1e-3, "{}", vol(&plain));
    let edges: Vec<EdgeId> = [(w, h), (-w, h), (-w, -h), (w, -h)]
        .iter()
        .map(|&(x, y)| side(&plain, q(x, y), 60.0))
        .collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = blended(&plain, edges.clone(), true, 1.0, proofs);
        assert_eq!(b.faces().count(), 18, "{proofs:?}");
        assert!(run_on(&b) > 0, "{proofs:?}: no support runs on");
        assert!(vol(&b) > whole, "{proofs:?}: {}", vol(&b));
        let clean = proofs == Proofs::Sample;
        sound(&stores(&b, "crossed slots"), clean, proofs, "crossed slots");
    }
}
