// Written for solidcorex. Apache-2.0.
//! A smooth round scaled, then saved: a box of 40 x 30 x 20 mm with one curvature round of 4 mm. The
//! round's end on a plane is a rational curve in the plane's coordinates. Its points and its homogeneous
//! points scaled each on its own round apart unless the factor is a power of two, and a record stores
//! one of the two: up to 0.6.0 the save was refused.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::Limits;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The box with its edge along x at y = 30, z = 20 rounded by 4.
fn rounded(fullness: Fullness) -> Brep {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [40.0, 30.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    let q = Point3::new(20.0, 30.0, 20.0);
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    };
    let ask = BlendAsk {
        edges: vec![body.edges().find(on).unwrap().id()],
        size: Size::Radius(mm(4.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness,
        },
    };
    blend(&body, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

fn mapped(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    draft.transform(a, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The volume of `b`, a solid by the full check.
fn volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let share = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, share, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `b` written and read in both encodings, each number as it was.
fn saved_again(b: &Brep, what: &str) -> [Brep; 2] {
    let doc = Document::default();
    let bytes = scx_record::encode(b).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let read = scx_record::decode(&bytes, &doc, Limits::default()).unwrap();
    assert!(scx_record::encode(&read).unwrap() == bytes, "{what}");
    let text = scx_record::write_text(b).unwrap();
    let back = scx_record::read_text(&text, &doc, Limits::default()).unwrap();
    assert_eq!(scx_record::write_text(&back).unwrap(), text, "{what}");
    assert_eq!(scx_record::write_text(&read).unwrap(), text, "{what}");
    // the record stores every coordinate, so equal numbers are equal records; and the geometry itself
    for back in [&read, &back] {
        for (was, is) in b.faces().zip(back.faces()) {
            assert_eq!(was.surface(), is.surface(), "{what}");
        }
        for (was, is) in b.edges().zip(back.edges()) {
            assert_eq!(was.shape(), is.shape(), "{what}");
        }
    }
    [read, back]
}

#[test]
fn a_box_with_a_smooth_round_saves_at_any_scale() {
    // the check and the volume are of the body read back: slow, so of the second kind for two factors
    for (fullness, measured) in [(Fullness::EqualArea, 8), (Fullness::Unimodal, 2)] {
        let body = rounded(fullness);
        let was = volume(&body);
        saved_again(&body, "as made");
        for (i, k) in [0.75, 25.4, 0.3, 1.2, 1.1, 3.0, 0.5, 2.0]
            .into_iter()
            .enumerate()
        {
            let what = format!("{fullness:?} by {k}");
            let by = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), k).unwrap();
            let scaled = mapped(&body, &by);
            let [read, _] = saved_again(&scaled, &what);
            if i < measured {
                let (v, want) = (volume(&read), k * k * k * was);
                assert!((v - want).abs() < 1e-8 * want, "{what}: {v} for {want}");
            }
        }
    }
}

/// Mirrored, turned by an angle no axis is on, or moved far off and back, before the scale; and scaled
/// twice, there and back.
#[test]
fn a_moved_smooth_round_saves_at_any_scale() {
    let body = rounded(Fullness::EqualArea);
    let was = volume(&body);
    let o = Point3::new(1.75, -0.5, 2.0);
    let turn = Affine::rotation(o, Vec3::new(1.0, 2.0, -3.0), 0.6131).unwrap();
    let mirror = Affine::reflection(o, Vec3::new(1.0, 2.0, -3.0)).unwrap();
    let away = Affine::translation(Vec3::new(1234.5, -987.6, 321.7));
    for (how, first) in [("turned", turn), ("mirrored", mirror), ("moved", away)] {
        let moved = mapped(&body, &first);
        for k in [0.75, 25.4] {
            let what = format!("{how}, by {k}");
            let by = Affine::uniform_scaling(o, k).unwrap();
            let scaled = mapped(&moved, &by);
            let [read, _] = saved_again(&scaled, &what);
            let v = volume(&read);
            let want = k * k * k * was;
            assert!((v - want).abs() < 1e-7 * want, "{what}: {v} for {want}");
            let home = Affine::uniform_scaling(o, 1.0 / k).unwrap();
            let [read, _] = saved_again(&mapped(&read, &home), &what);
            let v = volume(&read);
            assert!(
                (v - was).abs() < 1e-7 * was,
                "{what} and back: {v} for {was}"
            );
        }
    }
}
