// Written for solidcorex. Apache-2.0.
//! #3728: a loft through five circles draws in towards both of its ends, so its side, run on straight
//! past an end as a shell's walls are, narrows to a point 10 beyond it. The run-on was made longer than
//! the walls need. From a wall of 1.5 on it reached that point, where the side has no normal, and the
//! shell was refused `ContinuationUndefined`, though the walls meet well short of it.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, WallLimit, shell};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::relations;

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The loft through circles of radius 10, 20, 10, 20 and 10 at heights -10, 0, 10, 20 and 30.
///
/// Its sections lie equally far apart, by their control points as by points on them, so a loft made
/// before and a new one are the same.
fn waisted(rules: LoftRules) -> Brep {
    let sections: Vec<Section> = [
        (-10.0, 10.0),
        (0.0, 20.0),
        (10.0, 10.0),
        (20.0, 20.0),
        (30.0, 10.0),
    ]
    .into_iter()
    .map(|(z, r)| {
        let level = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(level, vec![circle]).with_joins(vec![false])
    })
    .collect();
    let made = with_cx(Proofs::Sample, |cx| loft(&sections, &Loft::new(rules), cx));
    let b = made.unwrap().body;
    assert!((vol(&b) - 36_981.033_522).abs() < 1e-5, "loft {}", vol(&b));
    b
}

/// The end cap of `b` at the height `z`.
fn cap(b: &Brep, z: f64) -> Vec<FaceId> {
    let at =
        |s: &Surface| matches!(s, Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9);
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| at(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 1, "caps at {z}");
    caps
}

const TOP: f64 = 30.0;
const BOTTOM: f64 = -10.0;

/// The loft with its cap at `open` taken out and walls of `t`, inward above zero and outward below it:
/// a solid that the Full check leaves nothing open of, `by_hand` in volume to `within`, with a rim of the
/// radius `rim` round the opening beside the loft's own of 10.
///
/// `by_hand` is worked out from the five circles alone, with nothing of scx's. The side is the cubic
/// spline through them with its knot at the middle circle, turned about the axis: at `v` from 0 to 1 it
/// has the height `40 v - 10` and the radius `10 + 160 v - 640 v² + 640 v³`, less `1280 (v - ½)³` past
/// the middle. The wall's other side is that curve moved by `t` along its normals, run on straight past
/// its ends at their slope of 4 across to 1 along. The cavity, or outward the whole body, is `π r²`
/// over the height by Gauss's rule (8000 pieces of 5 points) and a cone's frustum for each run-on, from
/// the closed cap's plane moved by `t` to the open one's. The wall is that against the loft. Inward the rim
/// lies on the run-on, at `10 - t √17`: the end's own radius, less the wall across the slope. Outward the
/// moved curve itself passes the open cap's plane before its end.
fn shelled(b: &Brep, open: f64, t: f64, proofs: Proofs, [by_hand, within, rim]: [f64; 3]) {
    let caps = cap(b, open);
    let made = with_cx(proofs, |cx| {
        shell(b, &caps, Length::from_mm(-t), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("t {t}: {e:?}"))
    .body;
    let found = with_cx(proofs, |cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty(), "t {t}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "t {t}: {:?}", found.undecided);
    let v = vol(&made);
    assert!((v - by_hand).abs() < within, "t {t}: {v} by hand {by_hand}");
    is_thick(&made, t);
    let rims: Vec<f64> = made
        .edges()
        .map(|e| e.start().point())
        .filter(|p| (p.z - open).abs() < 1e-6)
        .map(|p| hypot(p.x, p.y))
        .collect();
    let is_rim = |r: f64| rims.iter().any(|x| (x - r).abs() < 1e-4);
    assert!(is_rim(rim) && is_rim(10.0), "t {t}: {rims:?} by hand {rim}");
}

/// The side's outline at `v`: its radius and its height.
fn outline(v: f64) -> [f64; 2] {
    let past = (v - 0.5).max(0.0);
    let r = 10.0 + v * (160.0 + v * (-640.0 + v * 640.0)) - 1280.0 * past * past * past;
    [r, 40.0 * v - 10.0]
}

/// How far the point of radius `r` at the height `z` lies from the side's outline, and whether an end of it is
/// nearest.
fn off_outline(r: f64, z: f64) -> (f64, bool) {
    let off = |v: f64| {
        let [a, b] = outline(v);
        hypot(r - a, z - b)
    };
    let n = 2000_u32;
    let at = |i: u32| f64::from(i) / f64::from(n);
    let near = (0..=n)
        .min_by(|&a, &b| off(at(a)).total_cmp(&off(at(b))))
        .unwrap();
    let (mut lo, mut hi) = (at(near.saturating_sub(1)), at((near + 1).min(n)));
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if off(a) < off(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    (off(lo), lo < 1e-9 || lo > 1.0 - 1e-9)
}

/// The wall of `made` is `t` thick, measured from points all over its moved side to the outline.
fn is_thick(made: &Brep, t: f64) {
    let mut read = 0;
    for f in made.faces() {
        if matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        let b = f.uv_box().unwrap();
        let (lo, size) = (b.min(), b.max() - b.min());
        for (i, j) in (0..5).flat_map(|i| (0..=40).map(move |j| (i, j))) {
            let (u, v) = (f64::from(i) / 5.0, f64::from(j) / 40.0);
            let p = f
                .surface()
                .point(Point2::new(lo.x + u * size.x, lo.y + v * size.y));
            let (off, end) = off_outline(hypot(p.x, p.y), p.z);
            // the loft's own side, or a place on the straight run-on
            if off < 1e-3 || end {
                continue;
            }
            read += 1;
            assert!((off - t.abs()).abs() < 2e-4, "t {t}: {off} thick at {p:?}");
        }
    }
    assert!(read > 100, "t {t}: {read} places read");
}

/// The loft moved by `map` takes the wall `t` as it does where it was drawn.
fn takes_the_same_wall(map: &relations::Map, t: f64, by_hand: f64) {
    let b = waisted(LoftRules::as_saved());
    let top = cap(&b, TOP);
    let moved = relations::moved(&b, map).unwrap();
    let made = with_cx(Proofs::Sample, |cx| {
        shell(&moved, &top, Length::from_mm(-t), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("t {t}: {e:?}"))
    .body;
    let found = with_cx(Proofs::Sample, |cx| {
        scx_check::check(&made, cx, Scope::Full)
    })
    .unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty() && found.undecided.is_empty());
    let v = vol(&made);
    assert!((v - by_hand).abs() < 5e-3, "t {t}: {v} by hand {by_hand}");
}

/// Outward the turned part was refused, as its run-on went on to a thousandth short of the tip.
#[test]
fn a_turned_part_takes_the_same_wall() {
    takes_the_same_wall(&relations::turned(), -1.5, 10_969.763_270);
}

/// A million off as well.
#[test]
fn a_part_far_off_takes_the_same_wall() {
    takes_the_same_wall(&relations::far(), -2.42, 18_209.044_093);
}

#[test]
fn open_at_the_top_1_5_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        1.5,
        Proofs::Sample,
        [9_878.695_040, 5e-3, 3.815_342],
    );
}

#[test]
fn open_at_the_top_2_thick() {
    let b = waisted(LoftRules::for_new_loft());
    shelled(
        &b,
        TOP,
        2.0,
        Proofs::Sample,
        [12_887.494_378, 5e-3, 1.753_789],
    );
}

/// The opening is 0.044 wide. The wall lies up to 0.0001 off here, as the fit of a wall in a tight
/// bend may, on 5,000 mm².
#[test]
fn open_at_the_top_2_42_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        2.42,
        Proofs::Sample,
        [15_291.868_892, 5e-2, 0.022_084],
    );
}

/// The other end, the loft being the same upside down.
#[test]
fn open_at_the_bottom_2_42_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        BOTTOM,
        2.42,
        Proofs::Sample,
        [15_291.868_892, 5e-2, 0.022_084],
    );
}

/// Outward the side is run on as far, and was refused as well.
#[test]
fn outward_1_5_thick() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        -1.5,
        Proofs::Sample,
        [10_969.763_270, 5e-3, 15.385_399],
    );
}

#[test]
#[ignore = "slow tier: about 100 s; cargo test -p scx-offset -- --ignored"]
fn open_at_the_top_proved() {
    let b = waisted(LoftRules::as_saved());
    shelled(
        &b,
        TOP,
        1.5,
        Proofs::Prove,
        [9_878.695_040, 5e-3, 3.815_342],
    );
    shelled(
        &b,
        TOP,
        2.42,
        Proofs::Prove,
        [15_291.868_892, 5e-3, 0.022_084],
    );
}

/// Just past the radius the side bends with, the fold check of the turned part ends at its cap undecided.
/// The wall is refused from the bend as read then, and not after a fit that runs to its cap twice.
#[test]
fn a_wall_just_past_the_bend_is_refused_before_its_fit() {
    let b = waisted(LoftRules::as_saved());
    let top = cap(&b, TOP);
    let turned = relations::moved(&b, &relations::turned()).unwrap();
    let d = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(150_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = shell(
        &turned,
        &top,
        Length::from_mm(-2.4465),
        Join::Extend,
        &mut cx,
    );
    let made = made.map(|made| vol(&made.body));
    assert!(
        matches!(made, Err(OffsetError::ContinuationUndefined { .. })),
        "{made:?}"
    );
}

/// Past 2.42536 the walls meet below the open top, and that is no wall round an opening: refused as before,
/// for the run-on that has no more to give, and not closed over there. From 2.44643 on the wall folds in the
/// side's own bend.
#[test]
fn a_wall_that_closes_the_opening_or_folds_is_refused() {
    let b = waisted(LoftRules::as_saved());
    let top = cap(&b, TOP);
    let walled = |t: f64| {
        with_cx(Proofs::Sample, |cx| {
            shell(&b, &top, Length::from_mm(-t), Join::Extend, cx)
        })
    };
    for t in [2.43, 2.446] {
        let made = walled(t).map(|made| vol(&made.body));
        assert!(
            matches!(made, Err(OffsetError::ContinuationUndefined { .. })),
            "t {t}: {made:?}"
        );
    }
    let folds = walled(2.4465).map(|made| vol(&made.body));
    let Err(OffsetError::WallTooThin { room, limit, .. }) = folds else {
        panic!("{folds:?}");
    };
    assert_eq!(limit, WallLimit::Fold);
    assert!((room.mm() - 2.446_428).abs() < 1e-6, "{room:?}");
}
