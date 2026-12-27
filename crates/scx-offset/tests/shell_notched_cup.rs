// Written for solidcorex. Apache-2.0.
//! Shells of a cup with a notch in its rim beside the wall's seam (row `PF9303`, the cup of the
//! pin's #38484). The inset moves the notch's corner past the seam, so the seam's end goes on
//! from the rim to the notch's floor, or back to the rim where a shell outward shrinks the
//! notch. Every volume is worked out here from discs and a rounded bottom.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::{Affine, Point3, Vec3};
use scx_offset::{Join, shell};

use crate::sc_b11::{cut, extrude_in, face_at, fillet, frame, mm, polygon, vol, with_cx};

/// Where the cup's seam stands, in radians.
const SEAM: f64 = 0.6131;

/// A notch in the rim, its axis on the wall: its angle off the seam in degrees, its radius and
/// its depth.
type Notch = (f64, f64, f64);

/// The area two discs share, radii `big` and `r`, their centres `d` apart.
fn discs_overlap(big: f64, r: f64, d: f64) -> f64 {
    let a = r * r * fmath::acos((d * d + r * r - big * big) / (2.0 * d * r));
    let b = big * big * fmath::acos((d * d + big * big - r * r) / (2.0 * d * big));
    let c = ((-d + r + big) * (d + r - big) * (d - r + big) * (d + r + big)).sqrt();
    a + b - 0.5 * c
}

/// The cup r 10 x 50 with its walls moved in by `t`: the open top stays, the bottom round of 1.5
/// keeps its centre while it is thicker than the wall, and the notches grow.
fn solid(notches: &[Notch], t: f64) -> f64 {
    let (big, s) = (10.0 - t, (1.5 - t).max(0.0));
    let off_the_rim = 2.0 * PI * ((big - s) * (1.0 - PI / 4.0) * s * s + s * s * s / 6.0);
    let cut: f64 = notches
        .iter()
        .map(|&(_, r, deep)| (deep + t) * discs_overlap(big, r + t, 10.0))
        .sum();
    PI * big * big * (50.0 - t) - off_the_rim - cut
}

fn turned_cylinder(at: [f64; 3], r: f64, h: f64) -> Brep {
    let x = [fmath::cos(SEAM), fmath::sin(SEAM), 0.0];
    let f = frame(at, [0.0, 0.0, 1.0], x);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// The cylinder r 10 x 50, its seam's curve running up, or `down`.
fn whole(down: bool) -> Brep {
    if !down {
        return turned_cylinder([0.0; 3], 10.0, 50.0);
    }
    let x = [fmath::cos(SEAM), fmath::sin(SEAM), 0.0];
    let f = frame([0.0, 0.0, 50.0], [0.0, 0.0, -1.0], x);
    with_cx(|cx| scx_make::cylinder(&f, mm(10.0), mm(50.0), cx).unwrap().body)
}

fn cup(notches: &[Notch], down: bool) -> Brep {
    let whole = whole(down);
    let notched = notches.iter().fold(whole, |b, &(at, r, deep)| {
        let a = SEAM + at.to_radians();
        let foot = [10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 50.0 - deep];
        cut(&b, &turned_cylinder(foot, r, deep))
    });
    fillet(&notched, &[[-6.0, -8.0, 0.0]], 1.5)
}

/// The degrees between the axis of a notch of radius `r` and its corners on the rim, the walls
/// moved in by `t`.
fn corner(r: f64, t: f64) -> f64 {
    let (big, r) = (10.0 - t, r + t);
    fmath::acos((100.0 + big * big - r * r) / (20.0 * big)).to_degrees()
}

/// Shells each notched cup, its seam running up and down.
fn all_hold(cases: &[(Vec<Notch>, f64)]) {
    let mut bodies = Vec::new();
    for (notches, t) in cases {
        let want = (solid(notches, 0.0) - solid(notches, *t)).abs();
        for down in [false, true] {
            let case = format!("{notches:?} down {down}");
            bodies.push((case, cup(notches, down), *t, want));
        }
    }
    hold(&bodies, false);
}

/// Shells each body by its wall, open at the top, as it lies and turned in space, in both proof
/// modes with geometry promotion on and off: a clean solid of the volume given, built on the
/// first try, or on the one with the seam turned (`Owed::PinRetry`) where `retried`.
fn hold(bodies: &[(String, Brep, f64, f64)], retried: bool) {
    let axis = Vec3::new(1.0, 2.0, 0.5) * (1.0 / 5.25_f64.sqrt());
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.7).unwrap();
    let mut misses = Vec::new();
    for (name, b, t, want) in bodies {
        let open = face_at(b, [0.0, 0.0, 50.0]);
        let turned = with_cx(|cx| {
            let mut d = b.edit();
            d.transform(&turn, cx.doc).unwrap();
            d.finish(cx.doc).unwrap().0
        });
        for (how, b) in [("upright", b), ("turned", &turned)] {
            for (proofs, off) in [
                (Proofs::Prove, false),
                (Proofs::Prove, true),
                (Proofs::Sample, false),
                (Proofs::Sample, true),
            ] {
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(off);
                let (doc, stop) = (Document::default(), Stop::new());
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let case = format!("{name} wall {t} {how} {proofs:?} {off}");
                let made = match shell(b, &[open], mm(-*t), Join::Extend, &mut cx) {
                    Ok(d) => d.body,
                    Err(e) => {
                        misses.push(format!("{case}: {e:?}"));
                        continue;
                    }
                };
                let turned = made
                    .edges()
                    .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry));
                if turned != retried {
                    misses.push(format!("{case}: seam turned {turned}"));
                }
                let got = vol(&made);
                let r = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
                if (got - want).abs() > 1e-9 * want || !r.is_clean() || r.class != Class::Solid {
                    misses.push(format!("{case}: {got} for {want}, {r:?}"));
                }
            }
        }
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}

/// The four walls asked: the notch at 25 and at 45 degrees, the seam at 35.13, walls 1 and 1.3.
/// The pin's figures are 3224.729870 and 4113.977160.
#[test]
fn a_notch_grown_past_the_seam_takes_the_seams_end_to_its_floor() {
    let cases: Vec<_> = [25.0_f64, 45.0]
        .into_iter()
        .flat_map(|deg| [1.0, 1.3].map(|t| (vec![(deg - SEAM.to_degrees(), 1.2, 10.0)], t)))
        .collect();
    assert!((solid(&cases[0].0, 0.0) - solid(&cases[0].0, 1.0) - 3224.729870).abs() < 1e-6);
    assert!((solid(&cases[1].0, 0.0) - solid(&cases[1].0, 1.3) - 4113.977160).abs() < 1e-6);
    all_hold(&cases);
}

/// The seam at the notch's corner before the move, and after it.
#[test]
fn a_seam_at_a_notchs_corner_leaves_it_or_meets_it() {
    let cases: Vec<_> = [corner(1.2, 0.0), corner(1.2, 1.0)]
        .into_iter()
        .flat_map(|at| [at, -at])
        .map(|at| (vec![(at, 1.2, 10.0)], 1.0))
        .collect();
    all_hold(&cases);
}

/// A shell outward shrinks the notch: a seam that ended on its floor, or at its corner, ends on
/// the rim.
#[test]
fn a_notch_shrunk_past_the_seam_gives_its_end_back_to_the_rim() {
    let between = 0.5 * (corner(1.2, 0.0) + corner(1.2, -0.3));
    let cases: Vec<_> = [between, -between, corner(1.2, 0.0)]
        .into_iter()
        .map(|at| (vec![(at, 1.2, 10.0)], -0.3))
        .collect();
    all_hold(&cases);
}

/// A shell outward that brings the notch's corner onto the seam, from either side: the stretch of
/// floor between them closes to nothing, and the seam ends at the corner.
#[test]
fn a_notch_shrunk_onto_the_seam_ends_it_at_the_corner() {
    let at = corner(1.2, -0.2);
    all_hold(&[
        (vec![(at, 1.2, 10.0)], -0.2),
        (vec![(-at, 1.2, 10.0)], -0.2),
    ]);
}

/// Another notch across the rim, and one close by on the seam's other side.
#[test]
fn a_second_notch_leaves_the_seams_end_to_the_first() {
    let at = 0.5 * (corner(1.2, 0.0) + corner(1.2, 1.0));
    all_hold(&[
        (vec![(at, 1.2, 10.0), (at + 180.0, 1.2, 20.0)], 1.0),
        (vec![(at, 1.2, 10.0), (at - 27.0, 1.2, 20.0)], 1.0),
    ]);
}

/// The cylinder with a slot cut in from the rim to 6 from its axis, 4 across from the seam's
/// plane: its near side stands `near[0]` from that plane from z 35 to 38, `near[1]` to 44 and
/// `near[2]` to the rim. Where the middle stands back from the others, a tongue of the wall
/// reaches in between them.
fn slotted(near: [f64; 3], down: bool) -> Brep {
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    let [a, b, c] = near;
    let mut outline = vec![[a, 35.0], [4.0, 35.0], [4.0, 52.0], [c, 52.0]];
    if near != [a; 3] {
        outline.extend([[c, 44.0], [b, 44.0], [b, 38.0], [a, 38.0]]);
    }
    cut(
        &whole(down),
        &extrude_in(&f, polygon(&outline), Vec::new(), 6.0, 12.0),
    )
}

/// The volume of [`slotted`] with every wall and the bottom moved in by `t`.
fn slotted_volume(near: [f64; 3], t: f64) -> f64 {
    let big = 10.0 - t;
    // the disc's area beyond 6 - t from its axis, from `a` to 4 + t across
    let beyond = |a: f64| {
        let f = |y: f64| 0.5 * (y * (big * big - y * y).sqrt() + big * big * fmath::asin(y / big));
        f(4.0 + t) - f(a - t) - (6.0 - t) * (4.0 + t - (a - t))
    };
    let [a, b, c] = near;
    let high = if near == [a; 3] {
        [0.0, 0.0, 15.0 + t]
    } else {
        [3.0 + 2.0 * t, 6.0 - 2.0 * t, 6.0 + t]
    };
    PI * big * big * (50.0 - t) - high[0] * beyond(a) - high[1] * beyond(b) - high[2] * beyond(c)
}

fn slots_hold(nears: &[[f64; 3]], retried: bool) {
    let mut bodies = Vec::new();
    for &near in nears {
        let want = slotted_volume(near, 0.0) - slotted_volume(near, 1.0);
        for down in [false, true] {
            bodies.push((
                format!("slot {near:?} down {down}"),
                slotted(near, down),
                1.0,
                want,
            ));
        }
    }
    hold(&bodies, retried);
}

/// A slot's straight side that the wall brings onto the seam lies along it from the floor to
/// the rim: the seam ends at the floor's corner. One a tongue parts, the seam clear of the
/// lower stretch, is met once, at the floor of the upper. One whose floor the seam crosses first
/// ends it there, though the line goes on through the tongue (row `PF9743`).
#[test]
fn a_slots_side_along_the_seam_ends_it_at_the_floor() {
    slots_hold(&[[1.0; 3], [1.5, 2.0, 0.5], [0.5, 2.0, 0.5]], false);
}

/// The seam meets the slot's outline at a corner, runs along its side, and meets it again across
/// the tongue: a crossing there, or a second stretch along the seam. It does not end at the
/// first corner: the seam's end is not moved on, and the try with the seam turned builds it.
#[test]
fn a_slot_met_again_beyond_a_corner_is_not_cut_short() {
    slots_hold(&[[1.0, 2.0, 0.5], [1.0, 2.0, 1.0]], true);
}

/// A slot cut in from the rim to 6 from the axis as [`slotted`], its outline across the seam's
/// plane any four corners `(across, z)`, or mirrored in that plane.
fn quarried(corners: [[f64; 2]; 4], mirrored: bool, down: bool) -> Brep {
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    let mut outline = corners.to_vec();
    if mirrored {
        outline = outline.iter().rev().map(|&[y, z]| [-y, z]).collect();
    }
    cut(
        &whole(down),
        &extrude_in(&f, polygon(&outline), Vec::new(), 6.0, 12.0),
    )
}

/// The volume of [`quarried`] with every wall and the bottom moved in by `t`: the slot's sides
/// moved out along their normals, its height summed over the disc beyond 6 - t (Simpson's rule).
fn quarried_volume(corners: [[f64; 2]; 4], t: f64) -> f64 {
    let big = 10.0 - t;
    PI * big * big * (50.0 - t) - quarried_away(corners, t, 50.0)
}

/// What the slot of [`quarried_volume`] takes away up to the height `top`.
fn quarried_away(corners: [[f64; 2]; 4], t: f64, top: f64) -> f64 {
    let big = 10.0 - t;
    // near side, floor and far side as lines `n . p = d`, outward normals, moved by `t`
    let line = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
        let long = fmath::hypot(c - a, d - b);
        let (nx, ny) = ((d - b) / long, (a - c) / long);
        (nx, ny, nx * a + ny * b + t)
    };
    let [low, far, up, near] = corners;
    let (floor, right, left) = (line(low, far), line(far, up), line(near, low));
    let across = |l: (f64, f64, f64), z: f64| (l.2 - l.1 * z) / l.0;
    let height = |y: f64| {
        let bottom = (floor.2 - floor.0 * y) / floor.1;
        // the near side leans: where it stands over the slot it bounds the height from above or below
        let (mut lo, mut hi) = (bottom, top);
        if left.1.abs() > 1e-12 {
            let z = (left.2 - left.0 * y) / left.1;
            if left.1 > 0.0 {
                hi = hi.min(z);
            } else {
                lo = lo.max(z);
            }
        }
        (hi - lo).max(0.0)
    };
    let corner = {
        let det = left.0 * floor.1 - floor.0 * left.1;
        (left.2 * floor.1 - floor.2 * left.1) / det
    };
    let mut stops = [corner, across(left, top), across(right, 40.0)];
    stops.sort_by(f64::total_cmp);
    let mut cut = 0.0;
    for w in stops.windows(2) {
        let (m, h) = (400, (w[1] - w[0]) / 400.0);
        for i in 0..=m {
            let y = w[0] + h * f64::from(i);
            let k = if i == 0 || i == m {
                1.0
            } else {
                2.0 + 2.0 * f64::from(i % 2)
            };
            cut += k * h / 3.0 * ((big * big - y * y).sqrt() - (6.0 - t)) * height(y);
        }
    }
    cut
}

/// A slot whose floor slants, whose near side leans, or whose near side stands on the seam, and
/// each mirrored: whether the rim's corner passes the seam, the floor's, or both.
#[test]
fn a_slot_of_any_shape_takes_the_seams_end_where_it_goes() {
    let mut bodies = Vec::new();
    for (name, corners) in [
        (
            "floor falls",
            [[0.5, 35.0], [4.0, 32.0], [4.0, 52.0], [0.5, 52.0]],
        ),
        (
            "floor rises",
            [[0.5, 35.0], [4.0, 38.0], [4.0, 52.0], [0.5, 52.0]],
        ),
        (
            "on the seam",
            [[0.0, 35.0], [4.0, 38.0], [4.0, 52.0], [0.0, 52.0]],
        ),
        (
            "rim alone",
            [[2.5, 35.0], [4.0, 35.0], [4.0, 52.0], [0.3, 52.0]],
        ),
        (
            "floor alone",
            [[0.5, 35.0], [4.0, 36.0], [4.0, 52.0], [2.5, 52.0]],
        ),
    ] {
        let want = quarried_volume(corners, 0.0) - quarried_volume(corners, 1.0);
        for mirrored in [false, true] {
            for down in [false, true] {
                let b = quarried(corners, mirrored, down);
                let (got, whole) = (vol(&b), quarried_volume(corners, 0.0));
                assert!((got - whole).abs() < 1e-6, "{name}: {got} for {whole}");
                bodies.push((
                    format!("{name} mirrored {mirrored} down {down}"),
                    b,
                    1.0,
                    want,
                ));
            }
        }
    }
    hold(&bodies, false);
}

/// The cylinder with a slot cut in from the rim to 6 from its axis, its outline across the seam's
/// plane made of a disc of radius `r` about (1.5, 30), a box from it up to 44, whose near side
/// stands 1.5 from that plane, and a wider one from 40 to the rim, whose near side stands 0.5
/// from it.
fn nosed(r: f64, down: bool) -> Brep {
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    let slab = |[a, low, high]: [f64; 3]| {
        let outline = polygon(&[[a, low], [4.0, low], [4.0, high], [a, high]]);
        extrude_in(&f, outline, Vec::new(), 6.0, 12.0)
    };
    let foot = [6.0 * cos - 1.5 * sin, 6.0 * sin + 1.5 * cos, 30.0];
    let about = frame(foot, [cos, sin, 0.0], [0.0, 0.0, 1.0]);
    let nose = with_cx(|cx| scx_make::cylinder(&about, mm(r), mm(6.0), cx).unwrap().body);
    let b = cut(&whole(down), &slab([0.5, 40.0, 52.0]));
    cut(&cut(&b, &slab([1.5, 30.0, 44.0])), &nose)
}

/// The volume of [`nosed`] with every wall and the bottom moved in by `t`: the slot's height at
/// each place across, summed over the disc beyond 6 - t (Simpson's rule).
fn nosed_volume(r: f64, t: f64) -> f64 {
    let (big, r) = (10.0 - t, r + t);
    let deep = |y: f64| (big * big - y * y).sqrt() - (6.0 - t);
    let sum = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let (m, h) = (2000, (b - a) / 2000.0);
        let k = |i: i32| match i {
            0 | 2000 => 1.0,
            _ => 2.0 + 2.0 * f64::from(i % 2),
        };
        (0..=m)
            .map(|i| k(i) * h / 3.0 * f(a + h * f64::from(i)))
            .sum::<f64>()
    };
    // the disc's half height at `y`, and where the box's floor cuts the disc
    let half = |y: f64| (r * r - (y - 1.5) * (y - 1.5)).max(0.0).sqrt();
    let far = 1.5 + (r * r - t * t).sqrt();
    // the disc before the box's near side, about its axis: y = 1.5 - r cos a
    let nose = sum(0.0, fmath::acos(t / r), &|a| {
        let y = 1.5 - r * fmath::cos(a);
        2.0 * half(y) * deep(y) * r * fmath::sin(a)
    });
    let under = sum(1.5 - t, far, &|y| (half(y) - t) * deep(y));
    let boxes = sum(1.5 - t, 4.0 + t, &|y| (20.0 + t) * deep(y));
    let wide = sum(0.5 - t, 1.5 - t, &|y| (10.0 + t) * deep(y));
    PI * big * big * (50.0 - t) - nose - under - boxes - wide
}

/// The moved nose of a slot reaches `d` past the seam's line, whose next meeting is the wide
/// part's floor at 39. Past it by 0.3 the line crosses the nose first, and the seam ends there.
/// Where it only touches the nose, misses it by 5e-6 or crosses it by as much, the touch stands
/// for two crossings up to 0.0039 either side of it: the seam's end is not moved on, neither to
/// the touch nor to the floor beyond it, and the try with the seam turned builds the shell.
#[test]
fn a_nose_that_touches_the_seam_does_not_end_it() {
    for (reach, retried) in [(&[0.3][..], false), (&[0.0, -5e-6, 5e-6][..], true)] {
        let mut bodies = Vec::new();
        for &d in reach {
            let r = 0.5 + d;
            let want = nosed_volume(r, 0.0) - nosed_volume(r, 1.0);
            for down in [false, true] {
                let b = nosed(r, down);
                let (got, whole) = (vol(&b), nosed_volume(r, 0.0));
                assert!((got - whole).abs() < 1e-5, "nose {d}: {got} for {whole}");
                bodies.push((format!("nose {d:e} down {down}"), b, 1.0, want));
            }
        }
        hold(&bodies, retried);
    }
}

/// Below a slot whose floor the seam would end at, a window through the wall that the move brings
/// across the seam: the seam meets the window's lip first, another boundary of the wall. It is
/// not ended at the floor beyond, and the try with the seam turned builds the shell. A window
/// that stays clear of the seam leaves the slot its end.
#[test]
fn a_window_below_the_slot_keeps_the_seam_from_its_floor() {
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    for (near, retried) in [(0.5, true), (1.5, false)] {
        // the window is as deep and wide as the slot, 3 high
        let beyond = |big: f64, t: f64| {
            let g =
                |y: f64| 0.5 * (y * (big * big - y * y).sqrt() + big * big * fmath::asin(y / big));
            g(4.0 + t) - g(near - t) - (6.0 - t) * (4.0 - near + 2.0 * t)
        };
        let window = |t: f64| (3.0 + 2.0 * t) * beyond(10.0 - t, t);
        let volume = |t: f64| slotted_volume([0.5; 3], t) - window(t);
        let mut bodies = Vec::new();
        for down in [false, true] {
            let outline = polygon(&[[near, 15.0], [4.0, 15.0], [4.0, 18.0], [near, 18.0]]);
            let b = cut(
                &slotted([0.5; 3], down),
                &extrude_in(&f, outline, Vec::new(), 6.0, 12.0),
            );
            assert!((vol(&b) - volume(0.0)).abs() < 1e-6);
            let want = volume(0.0) - volume(1.0);
            bodies.push((format!("window {near} down {down}"), b, 1.0, want));
        }
        hold(&bodies, retried);
    }
}

/// A slot at either end of the wall, each with its floor's corner alone brought past the seam:
/// both ends of the one seam are asked for. Which goes first is not decided: the seam is left as
/// it is, and the try with the seam turned builds the shell.
#[test]
fn a_seam_passed_at_both_its_ends_is_left_alone() {
    let above = [[0.5, 35.0], [4.0, 36.0], [4.0, 52.0], [2.5, 52.0]];
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    let outline: Vec<_> = above.iter().rev().map(|&[y, z]| [y, 50.0 - z]).collect();
    let volume = |t: f64| quarried_volume(above, t) - quarried_away(above, t, 50.0 - t);
    let mut bodies = Vec::new();
    for down in [false, true] {
        let below = extrude_in(&f, polygon(&outline), Vec::new(), 6.0, 12.0);
        let b = cut(&quarried(above, false, down), &below);
        assert!((vol(&b) - volume(0.0)).abs() < 1e-6);
        let want = volume(0.0) - volume(1.0);
        bodies.push((format!("both ends down {down}"), b, 1.0, want));
    }
    hold(&bodies, true);
}

/// The shell of a cylinder with a slot and a window beside its seam, on every short budget tried
/// and on a set stop: the spent budget or the stop comes back, never a shell or a refusal built
/// on what was left unread of the window.
#[test]
fn a_short_budget_beside_the_window_is_the_answer() {
    let (sin, cos) = (fmath::sin(SEAM), fmath::cos(SEAM));
    let f = frame([0.0; 3], [cos, sin, 0.0], [-sin, cos, 0.0]);
    let outline = polygon(&[[1.5, 15.0], [4.0, 15.0], [4.0, 18.0], [1.5, 18.0]]);
    let window = extrude_in(&f, outline, Vec::new(), 6.0, 12.0);
    let b = cut(&slotted([0.5; 3], false), &window);
    let open = face_at(&b, [0.0, 0.0, 50.0]);
    let doc = Document::default();
    let mut whole = PlainCx::new();
    shell(&b, &[open], mm(-1.0), Join::Extend, &mut whole.cx(&doc)).unwrap();
    let used = whole.charged();
    assert!(used > 200, "{used}");
    for i in 0..200 {
        let limit = used * i / 200;
        let mut short = PlainCx::with_budget(limit);
        let got = shell(&b, &[open], mm(-1.0), Join::Extend, &mut short.cx(&doc));
        let kind = got.map(|_| ()).map_err(|e| e.kind());
        assert_eq!(kind, Err(ErrorKind::Exhausted), "{limit} of {used}");
    }
    let (settings, stop) = (Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = shell(&b, &[open], mm(-1.0), Join::Extend, &mut cx);
    assert_eq!(
        got.map(|_| ()).map_err(|e| e.kind()),
        Err(ErrorKind::Cancelled)
    );
}
