// Written for solidcorex. Apache-2.0.
//! Smooth rounds saved by scx 0.5.0 (record format 38), beside a face that bends towards the ball: a
//! bar of radius 10 and height 14 cut flat at x = 4, its long edge at y > 0 rounded by 3. Such a
//! section stood outside the bar (issue #3382). New ones are held in, and a saved one stays what it
//! was: read, checked, mirrored, scaled and saved again.
//!
//! The files are 0.5.0's own, written by its source (54e2907924), and stay as they are.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_record::Limits;
use scx_surface::blend::{
    Blend, Fullness, SavedFullness, Section, SectionMemo, Side, Size as DefSize, SmoothOrder,
    StationCache, Support,
};
use scx_surface::{Cylinder, Definition, Plane, Surface};
use scx_testkit::bodies::made;

const TALL: f64 = 14.0;

/// What the round of 3 took from each millimetre of the bar in 0.5.0, equal area.
const TOOK: f64 = 0.818_780_474_065_4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn smooth(fullness: Fullness) -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness,
    }
}

fn bar() -> Brep {
    let doc = Document::default();
    let bar = made::cylinder(&Frame::WORLD, mm(10.0), mm(TALL), &doc)
        .unwrap()
        .body;
    let corner = Frame::new(Point3::new(-20.0, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&corner, [24.0, 40.0, 20.0].map(mm), &doc)
        .unwrap()
        .body;
    let cut = &mut PlainCx::new();
    boolean(&bar, &keep, BooleanOp::Intersect, &mut cut.cx(&doc))
        .unwrap()
        .body
}

/// The bar rounded now.
fn fresh(fullness: Fullness) -> Brep {
    let body = bar();
    let q = Point3::new(4.0, 84.0_f64.sqrt(), 0.5 * TALL);
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    };
    let ask = BlendAsk {
        edges: vec![body.edges().find(on).unwrap().id()],
        size: Size::Radius(mm(3.0)),
        section: smooth(fullness),
    };
    let doc = Document::default();
    blend(&body, &[ask], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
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

/// The section of the one round of `b`.
fn section_of(b: &Brep) -> Section {
    let mut all = b.faces().filter_map(|f| match f.surface() {
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => Some(b.base().blend().section()),
            _ => None,
        },
        _ => None,
    });
    let one = all.next().expect("the round");
    assert!(all.next().is_none());
    one
}

fn from_text(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// `b` written and read, in both encodings.
fn saved_again(b: &Brep) -> [Brep; 2] {
    let bytes = scx_record::encode(b).unwrap();
    let read = scx_record::decode(&bytes, &Document::default(), Limits::default()).unwrap();
    assert!(scx_record::encode(&read).unwrap() == bytes);
    let text = scx_record::write_text(b).unwrap();
    let back = from_text(&text);
    assert_eq!(scx_record::write_text(&back).unwrap(), text);
    [read, back]
}

/// 0.5.0's bodies open with the sections and the volume they had, pass the full check, and are saved
/// again as the same record under this version's header. A round made now has the new section.
#[test]
fn a_round_saved_by_0_5_0_stays_what_it_was() {
    let text = include_str!("data/smooth_v38_equal_area.txt");
    let bytes = include_bytes!("data/smooth_v38_equal_area.bin");
    assert!(text.starts_with("SCXB 38 "));
    assert_eq!(bytes.get(4..6), Some(&38_u16.to_le_bytes()[..]));
    let old = smooth(Fullness::Saved(SavedFullness::EqualArea));
    let whole = volume(&bar());
    let was = whole - TOOK * TALL;
    let read = scx_record::decode(bytes, &Document::default(), Limits::default()).unwrap();
    for b in [from_text(text), read] {
        assert_eq!(section_of(&b), old);
        let v = volume(&b);
        assert!((v - was).abs() < 1e-5, "{v} for {was}");
        let now = format!("SCXB {} ", scx_record::FORMAT_VERSION);
        assert_eq!(
            scx_record::write_text(&b).unwrap(),
            text.replacen("SCXB 38 ", &now, 1)
        );
        let mut head = bytes.to_vec();
        head.splice(4..6, scx_record::FORMAT_VERSION.to_le_bytes());
        assert!(scx_record::encode(&b).unwrap() == head);
    }
    let unimodal = from_text(include_str!("data/smooth_v38_unimodal.txt"));
    assert_eq!(
        section_of(&unimodal),
        smooth(Fullness::Saved(SavedFullness::Unimodal))
    );
    volume(&unimodal);

    let new = fresh(Fullness::EqualArea);
    let v = volume(&new);
    assert!(v < was - 0.1, "{v} beside {was}");
    for b in [&new].into_iter().chain(&saved_again(&new)) {
        assert_eq!(section_of(b), smooth(Fullness::EqualArea));
        assert!((volume(b) - v).abs() < 1e-9 * v);
    }
}

/// The bar rounded by both new sections, as the first version of format 40 wrote it: each record reads with
/// its section and the volume a round made now has, and is written again as it was. The files stay as they
/// are: every later version reads them (`scx_record`'s docs).
#[test]
fn a_round_saved_in_format_40_has_the_new_section() {
    let files: [(Fullness, &[u8], &str); 2] = [
        (
            Fullness::EqualArea,
            include_bytes!("data/smooth_v40_equal_area.bin"),
            include_str!("data/smooth_v40_equal_area.txt"),
        ),
        (
            Fullness::Unimodal,
            include_bytes!("data/smooth_v40_unimodal.bin"),
            include_str!("data/smooth_v40_unimodal.txt"),
        ),
    ];
    let head = format!("SCXB {} ", scx_record::FORMAT_VERSION);
    for (fullness, bytes, text) in files {
        assert_eq!(bytes.get(4..6), Some(&40_u16.to_le_bytes()[..]));
        let want = volume(&fresh(fullness));
        let read = scx_record::decode(bytes, &Document::default(), Limits::default()).unwrap();
        for b in [from_text(text), read] {
            assert_eq!(section_of(&b), smooth(fullness));
            let v = volume(&b);
            assert!((v - want).abs() < 1e-9 * want, "{v} for {want}");
            let mut now = bytes.to_vec();
            now.splice(4..6, scx_record::FORMAT_VERSION.to_le_bytes());
            assert!(scx_record::encode(&b).unwrap() == now);
            assert_eq!(
                scx_record::write_text(&b).unwrap(),
                text.replacen("SCXB 40 ", &head, 1)
            );
        }
    }
}

/// A saved round mirrored, or scaled to twice its size, keeps its section, also when it is saved after.
#[test]
fn a_saved_round_mirrored_or_scaled_stays_what_it_was() {
    let doc = Document::default();
    let old = from_text(include_str!("data/smooth_v38_equal_area.txt"));
    let was = volume(&old);
    let mirror = Affine::reflection(Point3::new(1.0, 0.0, 0.0), Vec3::X).unwrap();
    let twice = Affine::uniform_scaling(Point3::new(1.0, 2.0, 3.0), 2.0).unwrap();
    for (map, share) in [(mirror, 1.0), (twice, 8.0)] {
        let mut draft = old.edit();
        draft.transform(&map, &doc).unwrap();
        let moved = draft.finish(&doc).unwrap().0;
        for b in [&moved].into_iter().chain(&saved_again(&moved)) {
            assert_eq!(section_of(b), section_of(&old));
            let v = volume(b);
            assert!(
                (v - share * was).abs() < 1e-8 * v,
                "{v} for {share} of {was}"
            );
        }
    }
}

/// The definition alone: the flat x = 4 and the bar's wall, a ball of 3, half way along the section at
/// z = 2. The two rules lie an eighth of a millimetre apart there, and are two blends. Between two
/// planes they are one.
#[test]
fn the_two_rules_are_two_sections_beside_a_bend_and_one_between_planes() {
    let line = |o: Point2| Curve2::Line(Line2::new(o, Vec2::new(0.0, 1.0)).unwrap());
    let high = 84.0_f64.sqrt();
    let flat = |z: Vec3, x: Vec3| {
        Surface::Plane(Plane::new(
            Frame::new(Point3::new(4.0, 0.0, 0.0), z, x).unwrap(),
        ))
    };
    let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap());
    let side =
        |s: Surface, at: f64| Support::new(Arc::new(s), Side::Back, line(Point2::new(at, 0.0)));
    let made = |second: Support, fullness| {
        let spine = Line::new(Point3::new(4.0, high, 0.0), Vec3::Z).unwrap();
        let first = side(flat(Vec3::X, Vec3::Y), high);
        let size = DefSize::Constant(mm(3.0));
        Blend::new([first, second], Curve::Line(spine), size, smooth(fullness)).unwrap()
    };
    let round = |fullness| made(side(wall.clone(), atan2(high, 4.0)), fullness);
    let middle = |blend: &Blend| {
        let station = blend.station_in(2.0, &mut StationCache::new()).unwrap();
        let section = blend.section_at(&station, &mut SectionMemo::new()).unwrap();
        let [x, y, z] = section.curve().point(0.5, Approach::Above).unwrap();
        Point3::new(x, y, z)
    };
    let saved = Fullness::Saved(SavedFullness::EqualArea);
    for (fullness, x, y) in [
        (saved, 3.461_677_580, 8.780_522_609),
        (Fullness::EqualArea, 3.336_746_472, 8.757_321_112),
    ] {
        let got = middle(&round(fullness));
        let off = (got - Point3::new(x, y, 2.0)).length();
        assert!(off < 2e-9, "{fullness:?}: {got:?}");
    }
    assert_ne!(round(saved), round(Fullness::EqualArea));

    let square = |fullness| {
        let high = Frame::new(Point3::new(0.0, high, 0.0), Vec3::Y, Vec3::X).unwrap();
        // its second direction runs down z
        let rail = Line2::new(Point2::new(4.0, 0.0), Vec2::new(0.0, -1.0)).unwrap();
        let top = Support::new(
            Arc::new(Surface::Plane(Plane::new(high))),
            Side::Back,
            Curve2::Line(rail),
        );
        made(top, fullness)
    };
    let [old, new] = [saved, Fullness::EqualArea].map(square);
    assert!(old == new && middle(&old) == middle(&new));
    assert_ne!(old.section(), new.section());
}
