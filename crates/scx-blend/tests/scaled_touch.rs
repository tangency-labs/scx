// Written for solidcorex. Apache-2.0.
//! Holes, hollows and posts that just touch a side face, scaled: as made, and after the part was
//! turned, mirrored, moved far out or scaled before. Up to 0.6.0 two things refused it. The gap at
//! the touch is the whole of what the edge records, and the image's passed the scaled record by its
//! last digits (row PF12855); and an arc's curve on the touched face, once the part had been moved,
//! was made again from an arc that leaves the plane, which has no closed form (row PF12856).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::BooleanOp::{self, Subtract, Union};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::Limits;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body
}

/// Upright at `at`, its seam `turn` radians from x.
fn upright(at: [f64; 3], turn: f64) -> Frame {
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, seam).unwrap()
}

fn rod(at: Frame, r: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&at, mm(r), mm(h), &doc).unwrap().body
}

fn ball(at: Frame, r: f64) -> Brep {
    made::sphere(&at, mm(r), &Document::default()).unwrap().body
}

fn cone(at: Frame, r: [f64; 2], h: f64) -> Brep {
    let doc = Document::default();
    made::cone(&at, r.map(mm), mm(h), &doc).unwrap().body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The parts and their volumes, by hand but for the sliver of 1e-5 mm that goes at the touch.
fn parts() -> Vec<(&'static str, Brep, f64)> {
    let big = block([40.0, 30.0, 20.0]);
    let part = block([20.0, 30.0, 22.5]);
    let plate = block([20.0, 30.0, 10.0]);
    let whole = 20.0 * 30.0 * 22.5;
    let round = PI * 2.5 * 2.5;
    let cut = |b: &Brep, t: Brep| join(b, &t, Subtract);
    let at = [5.0, 2.5, 10.0];
    // one straight line of the cone's wall lies in the side face
    let (s, c) = fmath::sin_cos(fmath::atan(3.0 / 15.0));
    let foot = Point3::new(5.0, 2.0 * c, 5.0 - 2.0 * s);
    let leaning = Frame::new(foot, Vec3::new(0.0, s, c), Vec3::X).unwrap();
    let through = |r: f64| rod(upright([20.0, r, -1.0], 0.0), r, 22.0);
    let blind = |turn: f64| cut(&part, rod(upright(at, turn), 2.5, 12.5));
    let holed = whole - round * 12.5;
    vec![
        ("through 5", cut(&big, through(5.0)), 24_000.0 - PI * 500.0),
        (
            "through 2.5",
            cut(&big, through(2.5)),
            24_000.0 - round * 20.0,
        ),
        ("blind", blind(0.0), holed),
        ("blind, seam aside", blind(0.6131), holed),
        ("blind, seam at the touch", blind(-FRAC_PI_2), holed),
        (
            "cavity",
            cut(&part, rod(upright(at, 0.0), 2.5, 10.0)),
            whole - round * 10.0,
        ),
        (
            "cavity at two sides",
            cut(&part, rod(upright([2.5, 2.5, 10.0], 0.0), 2.5, 10.0)),
            whole - round * 10.0,
        ),
        (
            "ball",
            cut(&part, ball(upright(at, 0.0), 2.5)),
            whole - round * 2.5 * 4.0 / 3.0,
        ),
        (
            "cone",
            cut(&part, cone(leaning, [2.0, 5.0], 15.0)),
            whole - PI * 15.0 * (4.0 + 10.0 + 25.0) / 3.0,
        ),
        (
            "post",
            join(&plate, &rod(upright(at, 0.0), 2.5, 12.5), Union),
            6000.0 + round * 12.5,
        ),
        (
            "post beside",
            join(
                &part,
                &rod(upright([5.0, -2.5, 10.0], 0.0), 2.5, 10.0),
                Union,
            ),
            whole + round * 10.0,
        ),
    ]
}

fn mapped(b: &Brep, a: &Affine, what: &str) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    draft
        .transform(a, &doc)
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let done = draft.finish(&doc);
    done.unwrap_or_else(|e| panic!("{what}: {}", e.cause)).0
}

/// The volume of `b`, a solid by the full check, as it is read back from its record.
fn volume(b: &Brep, what: &str) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let bytes = scx_record::encode(b).unwrap();
    let b = scx_record::decode(&bytes, &doc, Limits::default()).unwrap();
    assert!(scx_record::encode(&b).unwrap() == bytes, "{what}");
    let report = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    let share = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(&b, share, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_part_whose_hole_touches_a_side_scales_wherever_it_stands() {
    let o = Point3::new(1.75, -0.5, 2.0);
    let axis = Vec3::new(1.0, 2.0, -3.0);
    let by = |k: f64| Affine::uniform_scaling(o, k).unwrap();
    let turn = Affine::rotation(o, axis, 0.6131).unwrap();
    let mirror = Affine::reflection(o, axis).unwrap();
    let far = Affine::translation(Vec3::new(1e4, 0.0, 0.0));
    for (part, body, by_hand) in parts() {
        let was = volume(&body, part);
        assert!((was - by_hand).abs() < 2e-5, "{part}: {was} for {by_hand}");
        for (place, maps, size) in [
            ("as made", vec![], 1.0),
            ("turned", vec![turn], 1.0),
            ("mirrored", vec![mirror], 1.0),
            ("turned, far out", vec![turn, far], 1.0),
            ("by 25.4, turned", vec![by(25.4), turn], 25.4),
            ("by 1.2, far out", vec![by(1.2), far], 1.2),
        ] {
            let what = format!("{part}, {place}");
            let start = maps.iter().fold(body.clone(), |b, a| mapped(&b, a, &what));
            for k in [1.0 / 25.4, 0.5, 0.75, 1.2, 2.0, 25.4] {
                let what = format!("{what}, by {k}");
                let v = volume(&mapped(&start, &by(k), &what), &what);
                let want = fmath::powi(size * k, 3) * was;
                assert!((v - want).abs() < 1e-8 * want, "{what}: {v} for {want}");
            }
        }
    }
}
