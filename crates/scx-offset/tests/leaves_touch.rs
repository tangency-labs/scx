// Written for solidcorex. Apache-2.0.
//! A block with a slanting bar through its end wall, whose floor is moved until the bar's lowest corner
//! touches the floor's edge, and then on or back by the resolution (row `PF11531`). The corner and the
//! edge are one vertex there, and part again. The volumes are worked out by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};

const WIDE: f64 = 20.0;
/// The bar's section, and how far it stands out of the wall.
const BAR: [f64; 2] = [7.0, 3.0];
const OUT: f64 = 4.0;
/// The bar's lowest corner, over the block's floor.
const LOW: f64 = 1.0;
const ZONE: f64 = 1e-5;
const HOME: [f64; 3] = [0.0; 3];
const FAR: [f64; 3] = [1e5, -3.5e4, 1.1e5];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(at: Point3, x: Vec3, z: Vec3, size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(at, z, x).unwrap();
    scx_make::block(&at, size.map(Length::from_mm), cx)
        .unwrap()
        .body
}

/// The block at `at`, its bar rising `slope` radians from `low` over the floor.
fn body(at: [f64; 3], slope: f64, low: f64, cx: &mut Cx<'_>) -> Brep {
    let o = Point3::new(at[0], at[1], at[2]);
    let (sin, cos) = (scx_num::fmath::sin(slope), scx_num::fmath::cos(slope));
    let along = Vec3::new(cos, 0.0, sin);
    let up = Vec3::new(-sin, 0.0, cos);
    let base = block(o, Vec3::X, Vec3::Z, [WIDE; 3], cx);
    let foot = o + Vec3::new(9.0, 9.0, low);
    let bar = block(foot, along, up, [BAR[0], WIDE + OUT - 9.0, BAR[1]], cx);
    boolean(&base, &bar, BooleanOp::Union, cx).unwrap().body
}

/// The face that looks down lowest in the block, its floor.
fn floor(body: &Brep) -> FaceId {
    let down = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(_, n)| (n + Vec3::Z).length() < 1e-9)
    };
    let mut all = body.faces().filter(down);
    let face = all.next().unwrap().id();
    assert!(all.next().is_none());
    face
}

/// The faces, edges and vertices of `body` after its floor went up to each of `heights`, measured from the
/// bar's corner in resolutions.
fn walked(at: [f64; 3], slope: f64, heights: &[f64], proofs: Proofs) -> [usize; 3] {
    let name = format!("{at:?} {slope} {heights:?} {proofs:?}");
    with_cx(proofs, |cx| {
        let mut b = body(at, slope, LOW, cx);
        let mut was = -LOW;
        for &h in heights {
            let by = Length::from_mm(was - h * ZONE);
            let asks = [(floor(&b), by)];
            b = offset_faces(&b, &asks, Join::Extend, cx)
                .unwrap_or_else(|e| panic!("{name} at {h}: {e:?}"))
                .body
                .clone();
            was = h * ZONE;
            let found = scx_check::check(&b, cx, Scope::Full).unwrap();
            assert!(found.is_clean(), "{name} at {h}: {found:?}");
            let right = WIDE * WIDE * (WIDE - LOW - was) + BAR[0] * BAR[1] * OUT;
            let made = volume(
                &b,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let off = (made.unwrap().value - right).abs();
            assert!(off < 1e-3, "{name} at {h}: volume off by {off}");
        }
        [b.faces().len(), b.edges().len(), b.vertices().len()]
    })
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// From half the resolution under the corner on by one, to half of it past the corner. Near the origin the
/// full check leaves such a body undecided: its gap is the resolution to the last digit.
#[test]
fn the_floor_goes_past_the_corner_it_was_taken_to() {
    for proofs in MODES {
        for slope in [0.03, 0.2] {
            assert_eq!(walked(FAR, slope, &[-0.5, 0.5], proofs), [12, 28, 18]);
        }
    }
}

/// To the corner, and back by the resolution, which is a gap that stays: no edge of the touch is left.
#[test]
fn the_floor_goes_back_from_the_corner_it_touched() {
    for proofs in MODES {
        for (at, slope) in [(HOME, 0.03), (HOME, 0.2), (FAR, 0.03), (FAR, 0.2)] {
            assert_eq!(walked(at, slope, &[-1.0, 0.0, -1.0], proofs), [11, 24, 16]);
        }
    }
}

/// On from the corner itself by the resolution, near and far.
#[test]
fn the_floor_goes_on_from_the_corner_by_the_resolution() {
    for proofs in MODES {
        for at in [HOME, FAR] {
            walked(at, 0.2, &[0.0, 1.0], proofs);
        }
    }
}

/// The floor moved at once to the resolution under the corner: read in the wall's own coordinates that gap
/// is the resolution up to the last digits. A thousandth shorter it is no gap, and the move is refused.
#[test]
fn the_floor_goes_to_the_resolution_under_the_corner_and_no_nearer() {
    let low = 0.5;
    for proofs in MODES {
        for slope in [0.2, 0.8] {
            let moved = |gap: f64| {
                with_cx(proofs, |cx| {
                    let b = body(HOME, slope, low, cx);
                    let by = Motion::Offset(Length::from_mm(gap - low));
                    let made = direct::move_faces(&b, &[floor(&b)], by, cx)
                        .ok()?
                        .body
                        .clone();
                    let found = scx_check::check(&made, cx, Scope::Full).unwrap();
                    assert!(found.is_clean(), "{slope} {gap:e}: {found:?}");
                    Some([
                        made.faces().len(),
                        made.edges().len(),
                        made.vertices().len(),
                    ])
                })
            };
            assert_eq!(moved(ZONE), Some([11, 24, 16]), "{slope}");
            assert_eq!(moved(ZONE * 0.999), None, "{slope}");
        }
    }
}

/// The turned part of [`walked_turned`]: its place, and the way of each of its own axes.
fn turned() -> (Point3, [Vec3; 3]) {
    use scx_num::fmath::{cos, sin};
    let ([sa, sb, sc], [ca, cb, cc]) = ([0.7, -0.4, 1.1].map(sin), [0.7, -0.4, 1.1].map(cos));
    let x = Vec3::new(ca * cb, sa * cb, -sb);
    let y = Vec3::new(ca * sb * sc - sa * cc, sa * sb * sc + ca * cc, cb * sc);
    (Point3::new(3.0, -7.0, 2.0), [x, y, x.cross(y)])
}

/// The one face of `body` that looks along `way`.
fn facing(body: &Brep, way: Vec3) -> FaceId {
    let mut all = body.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(_, n)| (n - way).length() < 1e-9)
    });
    let face = all.next().unwrap().id();
    assert!(all.next().is_none());
    face
}

/// A turned block of 200 with a bar of 70 by 30 through both its end walls, that rises 1.2 radians. Its
/// floor goes to a tenth of the resolution under the bar's lowest corners, alone or with a side wall in
/// the order `with_side` says, and then on by each of `steps`, in resolutions. After each step the
/// volume is right, and each corner of three faces is on all of them. The edges after the last.
fn walked_turned(with_side: Option<bool>, steps: &[f64], proofs: Proofs) -> usize {
    const WIDE: f64 = 200.0;
    let (low, slope) = (10.0, 1.2);
    let (o, [x, y, z]) = turned();
    let (sin, cos) = (scx_num::fmath::sin(slope), scx_num::fmath::cos(slope));
    let (along, up) = (x * cos + z * sin, z * cos - x * sin);
    with_cx(proofs, |cx| {
        let base = block(o, x, z, [WIDE; 3], cx);
        let foot = o + x * 90.0 + y * -40.0 + z * low;
        let bar = block(foot, along, up, [70.0, 280.0, 30.0], cx);
        let mut b = boolean(&base, &bar, BooleanOp::Union, cx).unwrap().body;
        let mut height = low - 0.1 * ZONE;
        let wide = WIDE - with_side.map_or(0.0, |_| height);
        let ask = |f, by: f64| (f, Length::from_mm(-by));
        let mut asks = vec![ask(facing(&b, -z), height)];
        if let Some(first) = with_side {
            asks.insert(usize::from(!first), ask(facing(&b, x), height));
        }
        b = (offset_faces(&b, &asks, Join::Extend, cx).unwrap().body).clone();
        for &step in steps {
            let name = format!("{with_side:?} {steps:?} at {step} {proofs:?}");
            let asks = [ask(facing(&b, -z), step * ZONE)];
            b = offset_faces(&b, &asks, Join::Extend, cx)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .body
                .clone();
            height += step * ZONE;
            let found = scx_check::check(&b, cx, Scope::Full).unwrap();
            assert!(found.is_clean(), "{name}: {found:?}");
            let right = wide * WIDE * (WIDE - height) + 80.0 * 70.0 * 30.0;
            let made = volume(
                &b,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let off = (made.unwrap().value - right).abs();
            assert!(off < 1e-6, "{name}: volume off by {off:e}");
            for v in b.vertices().filter(|v| v.edges().count() == 3) {
                for f in v.edges().flat_map(|e| e.fins().map(|f| f.face)) {
                    let (at, n) = b.face(f).unwrap().outward_flat().unwrap();
                    let off = (v.point() - at).dot(n).abs();
                    assert!(off < 1e-10, "{name}: a corner {off:e} off its face");
                }
            }
        }
        b.edges().len()
    })
}

/// Off by a tenth of the resolution, the one vertex of corner and edge is off the bar's own planes. Taken
/// back by the resolution they part, and the bar's corner is put on its planes again: left where the
/// touch had it, the volume was 0.0084 short.
#[test]
fn a_corner_that_parts_goes_back_on_its_own_planes() {
    for proofs in MODES {
        for with_side in [None, Some(true), Some(false)] {
            for back in [0.9, 0.999] {
                assert_eq!(walked_turned(with_side, &[-back, back], proofs), 38);
            }
            for back in [1.0, 1.001, 3.0] {
                assert_eq!(walked_turned(with_side, &[-back], proofs), 36, "{back}");
            }
            assert_eq!(walked_turned(with_side, &[1.0, -1.0], proofs), 38);
        }
    }
}

/// A block of 10, turned and far out, with a bar through both end walls that falls 0.8 radians, its floor
/// and a side moved in at once until the floor stands the resolution under the bar's lowest corners. The
/// floor's own step keeps that gap, so corner and floor stay two (D190): the floor's side is one edge, in
/// both modes, and the floor goes back by less than the resolution and by it. It took the space the faces
/// sweep, whose Boolean made corner and edge one: 38 edges, and no way back. A hair nearer, within the
/// rounding of the places, it is so with the side first too.
#[test]
fn a_gap_of_the_resolution_under_a_leaning_bar_stays() {
    let (slope, size) = (-0.8, 10.0);
    let o = Point3::new(1e5, -3.5e4, 1.1e5);
    let (_, [x, y, z]) = turned();
    let (sin, cos) = (scx_num::fmath::sin(slope), scx_num::fmath::cos(slope));
    let (along, up) = (x * cos + z * sin, z * cos - x * sin);
    for proofs in MODES {
        with_cx(proofs, |cx| {
            let base = block(o, x, z, [size; 3], cx);
            let foot = o + x * 5.5 + y * -2.0 + z * (0.5 - 3.5 * sin);
            let bar = block(foot, along, up, [3.5, 14.0, 1.5], cx);
            let b = boolean(&base, &bar, BooleanOp::Union, cx).unwrap().body;
            let moved = |b: &Brep, faces: &[FaceId], by: f64, cx: &mut Cx<'_>| {
                let by = Motion::Offset(Length::from_mm(-by));
                direct::move_faces(b, faces, by, cx).map(|m| m.body.clone())
            };
            let holds = |b: &Brep, wide: f64, floor: f64, name: &str, cx: &mut Cx<'_>| {
                let found = scx_check::check(b, cx, Scope::Full).unwrap();
                assert!(found.is_clean(), "{name}: {found:?}");
                let right = wide * size * (size - floor) + 4.0 * 3.5 * 1.5;
                let made = volume(
                    b,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let off = (made.unwrap().value - right).abs();
                assert!(off < 1e-7, "{name}: volume off by {off:e}");
                assert_eq!(b.edges().len(), 36, "{name}");
                // The block's floor has its four sides, none of them split at the bar.
                let sides = b.face(facing(b, -z)).unwrap().uses().count();
                assert_eq!(sides, 4, "{name}");
                assert!(b.vertices().all(|v| v.edges().count() == 3), "{name}");
            };
            for (gap, orders) in [(1.0, &[true][..]), (0.99999, &[true, false])] {
                for &floor_first in orders {
                    let deep = 0.5 - gap * ZONE;
                    let mut faces = [facing(&b, -z), facing(&b, x)];
                    if !floor_first {
                        faces.reverse();
                    }
                    let name = format!("{proofs:?} {gap} floor first {floor_first}");
                    let first =
                        moved(&b, &faces, deep, cx).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    holds(&first, size - deep, deep, &name, cx);
                    for back in [0.9, 1.0] {
                        let name = format!("{name}, back {back}");
                        let made = moved(&first, &[facing(&first, -z)], -back * ZONE, cx)
                            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                        holds(&made, size - deep, deep - back * ZONE, &name, cx);
                    }
                }
            }
        });
    }
}
