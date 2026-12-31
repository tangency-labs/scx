// Written for solidcorex. Apache-2.0.
//! Issue 2833. A blend whose edge ends at the tip of a gap: a round nose touches the wall the
//! edge runs along, so the gap between the two closes to nothing there. The nose can't cut the
//! blend, which ends on a flat section square to the edge.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    blend, block, chamfer, close, cut, edges_at, faces, fillet, frame, full_clean, mm, p3, shells,
    sides_ask, union, vol, with_cx,
};

/// The height of every body here.
const H: f64 = 8.0;

/// Where a disc's seam lies, in degrees from the direction `x`: at the tip (180), beside it and
/// far from it.
const SEAMS: [f64; 6] = [0.0, 90.0, 150.0, 179.0, 180.0, -179.0];

/// An upright disc of radius `r` about `(x, y)` with its seam at `turn` degrees.
fn disc(at: [f64; 2], r: f64, turn: f64) -> Brep {
    post(at, r, turn, [0.0, H])
}

/// [`disc`] from the height `low` to `high`.
fn post([x, y]: [f64; 2], r: f64, turn: f64, [low, high]: [f64; 2]) -> Brep {
    let a = turn.to_radians();
    let at = frame(
        p3(x, y, low),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    );
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(high - low), cx))
        .unwrap()
        .body
}

/// An L with a block of side `r` in its inside corner, on which a nose of radius `r` stands. The
/// nose touches the wall `x = 20` along the line `(20, 20 + r)`, where the wall's top edge from
/// `(20, 60)` ends.
fn nose(r: f64, turn: f64) -> Brep {
    nose_off(r, turn, 0.0)
}

/// [`nose`], the nose moved by `off` from the wall.
fn nose_off(r: f64, turn: f64, off: f64) -> Brep {
    on_block(r, &disc([20.0 + r + off, 20.0 + r], r, turn))
}

/// The L with a block of side `r` in its inside corner, and `nose`.
fn on_block(r: f64, nose: &Brep) -> Brep {
    let l = union(
        &block([0.0, 0.0, 0.0], [60.0, 20.0, H]),
        &block([0.0, 0.0, 0.0], [20.0, 60.0, H]),
    );
    let filled = union(&l, &block([20.0, 20.0, 0.0], [20.0 + r, 20.0 + r, H]));
    union(&filled, nose)
}

/// The volume of [`nose`]: the L, the block and the three quarters of the nose outside it.
fn nose_volume(r: f64) -> f64 {
    H * (2000.0 + r * r * (1.0 + 0.75 * PI))
}

/// The area a chamfer of `d` takes off a square edge.
fn flat(d: f64) -> f64 {
    d * d / 2.0
}

/// The area a round of `r` takes off a square edge.
fn round(r: f64) -> f64 {
    r * r * (1.0 - PI / 4.0)
}

/// `made` is a clean body of volume `want`, and it has two faces more than `before`: the blend and its end.
fn right(made: &Brep, before: &Brep, want: f64, what: &str) {
    full_clean(made, what);
    assert_eq!(shells(made), 1, "{what}");
    assert_eq!(faces(made), faces(before) + 2, "{what}");
    close(vol(made), want, 1e-9, what);
}

#[test]
fn a_blend_ends_flat_where_a_nose_touches_its_wall() {
    let r = 6.0;
    let length = 40.0 - r;
    for turn in SEAMS {
        let b = nose(r, turn);
        close(vol(&b), nose_volume(r), 1e-10, "the body");
        // the wall's edge at the top and at the bottom
        for z in [H, 0.0] {
            let at = [p3(20.0, 43.0, z)];
            for d in [0.1, 1.0, 3.0, 5.0] {
                let what = format!("seam {turn}, z {z}, size {d}");
                let want = nose_volume(r) - length * flat(d);
                right(&chamfer(&b, &at, d).unwrap(), &b, want, &what);
                let want = nose_volume(r) - length * round(d);
                right(&fillet(&b, &at, d).unwrap(), &b, want, &what);
            }
        }
    }
}

#[test]
fn a_blend_ends_flat_beside_a_small_and_a_large_nose() {
    for r in [1.0, 2.5, 12.0, 25.0] {
        let b = nose(r, 30.0);
        let at = [p3(20.0, 57.0, H)];
        let what = format!("nose {r}");
        let want = nose_volume(r) - (40.0 - r) * flat(1.0);
        right(&chamfer(&b, &at, 1.0).unwrap(), &b, want, &what);
        let want = nose_volume(r) - (40.0 - r) * round(1.0);
        right(&fillet(&b, &at, 1.0).unwrap(), &b, want, &what);
    }
}

/// [`right`] for a part whose coordinates are rounded: at `touch`, where the blend's lower corner stands on
/// the nose, the check may not tell whether the two faces that meet in that corner cross beside it.
fn right_but_for_the_touch(made: &Brep, before: &Brep, want: f64, touch: Point3, what: &str) {
    let found = with_cx(|cx| scx_check::check(made, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {found:?}");
    assert_eq!(found.class, scx_check::Class::Solid, "{what}");
    for u in &found.undecided {
        let scx_check::Undecided::SsiRefused { a, b, .. } = u else {
            panic!("{what}: {u:?}")
        };
        for &f in [a, b] {
            let mut corners = made.face(f).unwrap().uses().map(|u| u.start().point());
            assert!(
                corners.any(|p| (p - touch).length() < 1e-4),
                "{what}: {u:?}"
            );
        }
    }
    assert_eq!(shells(made), 1, "{what}");
    assert_eq!(faces(made), faces(before) + 2, "{what}");
    close(vol(made), want, 1e-9, what);
}

/// The same part turned about a slanted axis and moved away from the origin, where every coordinate is
/// rounded: the two still touch.
#[test]
fn a_blend_ends_flat_where_a_turned_and_moved_nose_touches_its_wall() {
    let r = 6.0;
    let b = nose(r, 30.0);
    for (axis, angle, by) in [
        (
            Vec3::new(0.0, 0.0, 1.0),
            0.3,
            Vec3::new(300.0, -200.0, 50.0),
        ),
        (
            Vec3::new(1.0, 2.0, 2.0),
            1.1,
            Vec3::new(-400.0, 90.0, 210.0),
        ),
        (
            Vec3::new(-2.0, 1.0, 0.5),
            2.7,
            Vec3::new(37.0, 511.0, -90.0),
        ),
    ] {
        let turn = Affine::rotation(p3(0.0, 0.0, 0.0), axis, angle).unwrap();
        let a = Affine::translation(by) * turn;
        let b = crate::sc::b5::moved(&b, &a);
        let at = [a.apply(p3(20.0, 43.0, H))];
        for d in [0.5, 3.0] {
            let what = format!("turned {angle} about {axis:?}, size {d}");
            let touch = a.apply(p3(20.0, 20.0 + r, H - d));
            let want = nose_volume(r) - (40.0 - r) * flat(d);
            let made = chamfer(&b, &at, d).unwrap();
            right_but_for_the_touch(&made, &b, want, touch, &what);
            let want = nose_volume(r) - (40.0 - r) * round(d);
            let made = fillet(&b, &at, d).unwrap();
            right_but_for_the_touch(&made, &b, want, touch, &what);
        }
    }
}

/// A chamfer of two lengths, each along its own face, takes off a triangle of those legs.
#[test]
fn a_chamfer_of_two_lengths_ends_flat_where_a_nose_touches_its_wall() {
    let r = 6.0;
    let b = nose(r, 30.0);
    let edge = edges_at(&b, &[p3(20.0, 43.0, H)]);
    let [e] = edge[..] else { unreachable!() };
    let along: Vec<_> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
    assert_eq!(along.len(), 2);
    for face in along {
        for [first, second] in [[1.0, 2.0], [2.5, 0.5], [0.1, 4.0]] {
            let made = blend(&b, &[sides_ask(edge.clone(), first, second, face)]).unwrap();
            let want = nose_volume(r) - (40.0 - r) * first * second / 2.0;
            let what = format!("{first} along {face:?}, {second} along the other");
            right(&made, &b, want, &what);
        }
    }
}

/// A nose set a hair off its wall or into it: at the resolution and past it the wall's edge ends
/// beside a slot, or where the two cross. The blend is refused by name there, or right and clean.
#[test]
fn a_blend_beside_a_nose_a_hair_off_its_wall_is_right_or_refused() {
    let r = 6.0;
    for off in [
        1e-3, 3e-5, 4e-6, 1e-6, 1e-9, 1e-11, 1e-12, -1e-12, -1e-11, -1e-9, -1e-6, -4e-6, -3e-5,
        -1e-3,
    ] {
        let b = nose_off(r, 0.0, off);
        let at = [p3(20.0, 43.0, H)];
        // the edge ends within this of the tip
        let short = (4.0 * r * off.abs().max(1e-5)).sqrt();
        for (what, made, area) in [
            ("chamfer", chamfer(&b, &at, 1.0), flat(1.0)),
            ("round", fillet(&b, &at, 1.0), round(1.0)),
        ] {
            let Ok(made) = made else { continue };
            let what = format!("nose off by {off}, {what}");
            full_clean(&made, &what);
            let want = vol(&b) - (40.0 - r) * area;
            close(vol(&made), want, short * area / want, &what);
        }
    }
}

/// The nose's seam nearer the tip than 0.02 is where the wall's edge ends, beside the touch and not
/// at it. The blend is refused by name there, or right and clean.
#[test]
fn a_blend_ending_at_a_seam_a_hair_from_the_tip_is_right_or_refused() {
    let r = 6.0;
    for turn in [179.9, 179.95, 179.999, -179.95, -179.9] {
        let b = nose(r, turn);
        let at = [p3(20.0, 43.0, H)];
        for (what, made, area) in [
            ("chamfer", chamfer(&b, &at, 1.0), flat(1.0)),
            ("round", fillet(&b, &at, 1.0), round(1.0)),
        ] {
            let Ok(made) = made else { continue };
            let what = format!("seam {turn}, {what}");
            full_clean(&made, &what);
            let want = nose_volume(r) - (40.0 - r) * area;
            close(vol(&made), want, 0.02 * area / want, &what);
        }
    }
}

#[test]
fn a_blend_ends_flat_at_a_nose_stored_as_a_spline() {
    let r = 6.0;
    for turn in [0.0, 150.0, 180.0] {
        let b = nurbs_twin(&nose(r, turn), &[]).unwrap().body;
        let at = [p3(20.0, 43.0, H)];
        let what = format!("spline, seam {turn}");
        let want = nose_volume(r) - (40.0 - r) * flat(1.0);
        right(&chamfer(&b, &at, 1.0).unwrap(), &b, want, &what);
        let want = nose_volume(r) - (40.0 - r) * round(1.0);
        right(&fillet(&b, &at, 1.0).unwrap(), &b, want, &what);
    }
}

/// Two discs of radius 20 and `r` that touch at `(20, 0)`, the gap on the side of negative `y`
/// filled by a block, and a quarter of the large disc cut away. The large one's rim runs half way
/// round, from the tip to the cut's side `y = 0`, which is square to it.
fn discs(r: f64, turns: [f64; 2]) -> Brep {
    let large = cut(
        &disc([0.0, 0.0], 20.0, turns[0]),
        &block([-30.0, -30.0, -1.0], [0.0, 0.0, H + 1.0]),
    );
    let both = union(&large, &disc([20.0 + r, 0.0], r, turns[1]));
    union(&both, &block([0.0, -r, 0.0], [20.0 + r, 0.0, H]))
}

#[test]
fn a_blend_on_a_rim_ends_flat_where_another_disc_touches_it() {
    let r: f64 = 6.0;
    // the block holds a quarter of the small disc, and of the large one the strip `-r < y < 0`
    let strip = (r * (400.0 - r * r).sqrt() + 400.0 * fmath::asin(r / 20.0)) / 2.0;
    let body = H * (0.75 * PI * 400.0 + r * (20.0 + r) - strip + 0.75 * PI * r * r);
    // by Pappus: the area, times the way its centre goes
    let way = |inside: f64| PI * (20.0 - inside);
    let at: [Point3; 1] = [p3(0.0, 20.0, H)];
    for turns in [[0.0, 0.0], [0.0, 180.0], [137.0, 180.0], [-45.0, 45.0]] {
        let b = discs(r, turns);
        close(vol(&b), body, 1e-10, "the body");
        for d in [0.5, 1.0, 3.0] {
            let what = format!("seams {turns:?}, size {d}");
            let want = body - flat(d) * way(d / 3.0);
            right(&chamfer(&b, &at, d).unwrap(), &b, want, &what);
            let centre = d * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
            let want = body - round(d) * way(centre);
            right(&fillet(&b, &at, d).unwrap(), &b, want, &what);
        }
    }
}

/// A nose set about a fifth of the resolution off its wall, by the gap as it is estimated, touches it, and one as far into it does for a
/// chamfer: the blend ends flat there as at the tip itself. A round beside a nose set in is refused.
#[test]
fn a_blend_ends_flat_where_a_nose_stands_a_hair_from_its_wall() {
    for r in [1.0, 6.0, 25.0] {
        for off in [1e-10, 1e-9, 1e-6, 1.9e-6] {
            for off in [off, -off] {
                let b = nose_off(r, 0.0, off);
                let at = [p3(20.0, 57.0, H)];
                // the edge starts where the two cross, within this of the tip
                let short = (2.0 * r * f64::abs(off)).sqrt() + 1e-5;
                for (what, made, area) in [
                    ("chamfer", chamfer(&b, &at, 0.5), flat(0.5)),
                    ("round", fillet(&b, &at, 0.5), round(0.5)),
                ] {
                    let what = format!("nose {r} off by {off}, {what}");
                    if off < 0.0 && area != flat(0.5) {
                        assert!(made.is_err(), "{what}");
                        continue;
                    }
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    full_clean(&made, &what);
                    let want = vol(&b) - (40.0 - r) * area;
                    close(vol(&made), want, short * area / want + 1e-12, &what);
                }
            }
        }
    }
}

/// An edge between two such tips, and two walls whose edges end at one nose.
#[test]
fn a_blend_ends_flat_at_both_ends_and_at_both_walls_of_a_nose() {
    let r = 6.0;
    let b = nose(r, 30.0);
    let both = [p3(20.0, 43.0, H), p3(43.0, 20.0, H)];
    let far = union(&b, &block([0.0, 60.0, 0.0], [60.0, 80.0, H]));
    let far = union(&far, &block([20.0, 54.0, 0.0], [26.0, 60.0, H]));
    let slot = union(&far, &disc([26.0, 54.0], r, 200.0));
    for d in [0.5, 5.0] {
        for (what, b, at, length, new) in [
            ("both walls", &b, &both[..], 68.0, 4),
            ("both ends", &slot, &[p3(20.0, 40.0, H)][..], 28.0, 3),
        ] {
            for (made, area) in [(chamfer(b, at, d), flat(d)), (fillet(b, at, d), round(d))] {
                let made = made.unwrap();
                full_clean(&made, what);
                assert_eq!(faces(&made), faces(b) + new, "{what}");
                close(vol(&made), vol(b) - length * area, 1e-9, what);
            }
        }
    }
}

/// Issue 2976, by its volumes: a post of 7. The blend ends on the same section beside a post higher than
/// the plate.
#[test]
fn a_blend_ends_flat_beside_a_post_as_high_as_the_plate_or_higher() {
    let r = 7.0;
    for turn in SEAMS {
        for high in [H, H + 0.001, 12.0] {
            let b = on_block(r, &post([27.0, 27.0], r, turn, [0.0, high]));
            let at = [p3(20.0, 43.0, H)];
            let stands = (high - H) * PI * r * r;
            for (what, made, area, said) in [
                ("chamfer", chamfer(&b, &at, 1.5), flat(1.5), 17_278.503_2),
                ("round", fillet(&b, &at, 1.5), round(1.5), 17_299.694_1),
            ] {
                let want = nose_volume(r) - 33.0 * area;
                close(want, said, 1e-8, "the issue's volume");
                let what = format!("seam {turn}, up to {high}, {what}");
                right(&made.unwrap(), &b, want + stands, &what);
            }
        }
    }
}

/// Row `PF12089`: a pocket of the same outline, and one whose round end goes deeper. The edge between the
/// floor and the wall is filled up to the line where the round end touches the wall. The stock's own
/// wedge ends there, so no face stands in the fill's way.
#[test]
fn a_fill_ends_flat_where_a_pockets_round_end_touches_its_wall() {
    let r = 7.0;
    let stock = block([-5.0, -5.0, -5.0], [65.0, 65.0, H]);
    for turn in SEAMS {
        for low in [0.0, -3.0] {
            let b = cut(&stock, &on_block(r, &post([27.0, 27.0], r, turn, [low, H])));
            let at = [p3(20.0, 43.0, 0.0)];
            for d in [0.1, 1.5, 4.0] {
                let what = format!("seam {turn}, down to {low}, size {d}");
                let want = vol(&b) + 33.0 * flat(d);
                right(&chamfer(&b, &at, d).unwrap(), &b, want, &what);
                let want = vol(&b) + 33.0 * round(d);
                right(&fillet(&b, &at, d).unwrap(), &b, want, &what);
            }
        }
    }
}

/// A pocket's round end a hair off the wall or past it: right and clean, or refused by name.
#[test]
fn a_fill_beside_a_round_end_a_hair_off_the_wall_is_right_or_refused() {
    let r = 7.0;
    let stock = block([-5.0, -5.0, -5.0], [65.0, 65.0, H]);
    for off in [
        1e-3, 3e-5, 4e-6, 1e-6, 1e-9, 1e-11, -1e-11, -1e-9, -1e-6, -4e-6, -3e-5, -1e-3, -0.1,
    ] {
        let b = cut(&stock, &nose_off(r, 0.0, off));
        let at = [p3(20.0, 43.0, 0.0)];
        // the edge ends within this of the tip
        let short = (4.0 * r * f64::abs(off).max(1e-5)).sqrt();
        for (what, made, area) in [
            ("chamfer", chamfer(&b, &at, 1.0), flat(1.0)),
            ("round", fillet(&b, &at, 1.0), round(1.0)),
        ] {
            let Ok(made) = made else { continue };
            let what = format!("round end off by {off}, {what}");
            full_clean(&made, &what);
            let want = vol(&b) + 33.0 * area;
            close(vol(&made), want, short * area / want, &what);
        }
    }
}
