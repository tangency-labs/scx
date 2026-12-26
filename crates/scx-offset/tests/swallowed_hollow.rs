// Written for solidcorex. Apache-2.0.
//! A hollow or a separate lump that a moved face passes whole goes with the space the face
//! swept (row PF7269). It crosses no face, so the full check called the body clean while its
//! volume was taken off twice. Each case by `scx_local::move_faces` and by the direct edit,
//! against a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

type V = [f64; 3];
const X: V = [1.0, 0.0, 0.0];
const Y: V = [0.0, 1.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn v3(a: V) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}
fn along(o: V, z: V) -> Frame {
    let x = if z[0].abs() > 0.5 { Y } else { X };
    Frame::new(Point3::new(o[0], o[1], o[2]), v3(z), v3(x)).unwrap()
}
fn block(lo: V, hi: V) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    scx_make::block(
        &along(lo, Z),
        size,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn cyl(o: V, z: V, r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &along(o, z),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn ball(o: V, r: f64) -> Brep {
    ball_on(o, Z, r)
}
/// A ball with its poles, its only vertices, along `axis`.
fn ball_on(o: V, axis: V, r: f64) -> Brep {
    scx_make::sphere(
        &along(o, axis),
        mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    boolean(a, b, o, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}
fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}
fn add(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}
/// Plane faces with a point whose normal is along `n` and which lie at `at` along it.
fn flat(b: &Brep, n: V, at: f64, near: V) -> FaceId {
    let hit = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let o = p.frame().origin();
                z.cross(v3(n)).length() < 1e-9 && (v3([o.x, o.y, o.z]).dot(v3(n)) - at).abs() < 1e-9
            }
            _ => false,
        })
        .min_by(|a, b| {
            let d = |f: &scx_brep::Face<'_>| {
                let c = f.bounding_box().unwrap();
                let (mut s, mut k) = (Vec3::ZERO, 0.0);
                for p in c.corners() {
                    s += v3([p.x, p.y, p.z]);
                    k += 1.0;
                }
                (s * (1.0 / k) - v3(near)).length()
            };
            d(a).total_cmp(&d(b))
        });
    hit.unwrap().id()
}
fn round(b: &Brep, r: f64, near: V) -> FaceId {
    let hit: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let o = c.frame().origin();
                let d = v3([o.x, o.y, o.z]) - v3(near);
                (c.radius().mm() - r).abs() < 1e-9
                    && d.cross(c.frame().z().as_vec()).length() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(hit.len(), 1);
    hit[0]
}

/// `faces` of `b` moved `by`, by both routes: volume `want`, `count` faces, the full check clean.
#[track_caller]
fn moved(b: &Brep, faces: &[FaceId], by: Motion, want: f64, count: usize) {
    let doc = Document::default();
    let local = scx_local::move_faces(b, faces, by, &mut PlainCx::new().cx(&doc)).unwrap();
    let direct =
        scx_offset::direct::move_faces(b, faces, by, &mut PlainCx::new().cx(&doc)).unwrap();
    for (route, d) in [("local", local), ("direct", direct)] {
        let v = vol(&d.body);
        assert!(
            (v - want).abs() < 1e-8 * want,
            "{route}: {v} against {want}"
        );
        assert_eq!(d.body.faces().len(), count, "{route}");
        let full = scx_check::check(
            &d.body,
            &mut PlainCx::new().cx(&doc),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(full.is_clean(), "{route}: {full:?}");
        // The faces taken along are named as removed, once; a moved one made anew has its successor.
        let faces = &d.changes.faces;
        let gone = faces
            .removed
            .iter()
            .filter(|&&f| {
                !faces.created.iter().any(|(_, from)| {
                    from.iter()
                        .any(|o| matches!(o, scx_brep::Origin::Face(g) if *g == f))
                })
            })
            .count();
        assert_eq!(gone, b.faces().len() - count, "{route}: {:?}", d.changes);
    }
}

fn by(a: V) -> Motion {
    Motion::Translate(v3(a))
}

fn plate() -> Brep {
    block([0.0; 3], [60.0, 50.0, 20.0])
}

/// The plate with a hole of radius 5 through it at (20, 25) and a ball-shaped hollow of radius
/// 1.5 beside it: the hole grown to 12, and the hole moved 8, take the hollow in.
#[test]
fn a_hollow_a_holes_wall_passes_is_gone() {
    let b = cut(&plate(), &cyl([20.0, 25.0, -1.0], Z, 5.0, 30.0));
    let b = cut(&b, &ball([20.0, 33.0, 10.0], 1.5));
    let wall = [round(&b, 5.0, [20.0, 25.0, 0.0])];
    let hole = |r: f64| 60000.0 - PI * r * r * 20.0;
    moved(&b, &wall, Motion::Offset(mm(-7.0)), hole(12.0), 7);
    moved(&b, &wall, by([0.0, 8.0, 0.0]), hole(5.0), 7);
    // Short of it, and away from it, the hollow is where it was.
    let left = 4.5 * PI;
    moved(&b, &wall, Motion::Offset(mm(-1.0)), hole(6.0) - left, 8);
    moved(&b, &wall, by([0.0, -8.0, 0.0]), hole(5.0) - left, 8);
}

/// A hollow with a loose ball in it: both go.
#[test]
fn a_hollow_and_the_lump_in_it_go_together() {
    let b = cut(&plate(), &cyl([20.0, 25.0, -1.0], Z, 5.0, 30.0));
    let b = cut(&b, &ball([20.0, 33.0, 10.0], 1.5));
    let b = add(&b, &ball([20.0, 33.0, 10.0], 0.5));
    let wall = [round(&b, 5.0, [20.0, 25.0, 0.0])];
    moved(
        &b,
        &wall,
        Motion::Offset(mm(-7.0)),
        60000.0 - PI * 2880.0,
        7,
    );
}

/// A pocket's floor and one wall moved past a hollow in the corner between them.
#[test]
fn a_hollow_a_floor_and_a_wall_pass_together_is_gone() {
    let b = cut(&plate(), &block([17.0, 20.0, 5.0], [31.0, 30.0, 30.0]));
    let b = cut(&b, &ball([33.0, 25.0, 3.0], 0.8));
    let picks = [
        flat(&b, Z, 5.0, [24.0, 25.0, 5.0]),
        flat(&b, X, 31.0, [31.0, 25.0, 12.0]),
    ];
    moved(
        &b,
        &picks,
        by([5.0, 0.0, -4.0]),
        60000.0 - 19.0 * 10.0 * 19.0,
        11,
    );
}

/// A ball of radius 20 cut flat at z 12, the flat moved down to z 2 past a hollow.
#[test]
fn a_hollow_a_flat_on_a_ball_passes_is_gone() {
    let b = cut(
        &ball([0.0; 3], 20.0),
        &block([-30.0, -30.0, 12.0], [30.0, 30.0, 40.0]),
    );
    let b = cut(&b, &ball([0.0, 0.0, 5.0], 2.0));
    let flat = [flat(&b, Z, 12.0, [0.0, 0.0, 12.0])];
    let under = |z: f64| PI * (400.0 * (z + 20.0) - (z * z * z + 8000.0) / 3.0);
    moved(&b, &flat, by([0.0, 0.0, -10.0]), under(2.0), 2);
    moved(
        &b,
        &flat,
        by([0.0, 0.0, -2.0]),
        under(10.0) - PI * 32.0 / 3.0,
        3,
    );
}

/// The other way round: a boss grown over a loose lump beside it takes the lump in.
#[test]
fn a_lump_a_boss_grows_over_is_one_with_it() {
    let slab = block([0.0; 3], [60.0, 50.0, 10.0]);
    let b = add(&slab, &cyl([20.0, 25.0, 5.0], Z, 5.0, 15.0));
    let b = add(&b, &ball([20.0, 33.0, 15.0], 1.5));
    let wall = [round(&b, 5.0, [20.0, 25.0, 0.0])];
    let boss = |r: f64| 30000.0 + PI * r * r * 10.0;
    moved(&b, &wall, Motion::Offset(mm(7.0)), boss(12.0), 8);
    moved(&b, &wall, Motion::Offset(mm(1.0)), boss(6.0) + 4.5 * PI, 9);
}

/// A hollow the wall cuts into is opened, by both routes, as by the Boolean of the two holes.
#[test]
fn a_hollow_the_wall_cuts_into_is_opened() {
    let b = cut(&plate(), &cyl([20.0, 25.0, -1.0], Z, 5.0, 30.0));
    let hollow = ball([20.0, 33.0, 10.0], 1.5);
    let b = cut(&b, &hollow);
    let wall = [round(&b, 5.0, [20.0, 25.0, 0.0])];
    let truth = cut(
        &cut(&plate(), &cyl([20.0, 25.0, -1.0], Z, 8.0, 30.0)),
        &hollow,
    );
    let count = truth.faces().len();
    let grown = Motion::Offset(mm(-3.0));
    cut_by("grown", &b, &wall, grown, vol(&truth), 1e-3, &[count]);
}

/// A cavity's roof raised in a ball, whose one face's box holds every edit in it: the skin
/// stays, whatever else is asked (t2 on PF7269).
#[test]
fn a_cavitys_roof_moves_inside_a_ball() {
    let b = cut(&ball([0.0; 3], 30.0), &block([-5.0; 3], [5.0; 3]));
    let roof = [flat(&b, Z, 5.0, [0.0, 0.0, 5.0])];
    moved(&b, &roof, by([0.0, 0.0, 1.0]), 36000.0 * PI - 1100.0, 7);
    // The same in a loose ball in a hollow: both skins stay.
    let b = cut(&block([-30.0; 3], [30.0; 3]), &block([-20.0; 3], [20.0; 3]));
    let b = add(&b, &cut(&ball([0.0; 3], 15.0), &block([-5.0; 3], [5.0; 3])));
    let roof = [flat(&b, Z, 5.0, [0.0, 0.0, 5.0])];
    let want = 216_000.0 - 64000.0 + 4500.0 * PI - 1100.0;
    moved(&b, &roof, by([0.0, 0.0, 1.0]), want, 19);
}

/// The cavity's roof raised towards a hollow over it, in a ball and in a block, the hollow's
/// poles along each of three axes. Short of it the hollow stays; over it, or stopped where it
/// kisses the hollow's top, all of it is in the space passed and it is gone, whichever of its
/// points is the one touched. Where the roof cuts it, what is over the roof
/// stays.
#[test]
fn a_hollow_goes_once_the_roof_is_over_all_of_it() {
    let skins = [
        (ball([0.0; 3], 30.0), 36000.0 * PI, 1),
        (block([-30.0; 3], [30.0; 3]), 216_000.0, 6),
    ];
    for (skin, whole, faces) in skins {
        for axis in [Z, X, [0.6, 0.0, 0.8]] {
            let hollow = ball_on([0.0, 0.0, 9.0], axis, 1.5);
            let b = cut(&cut(&skin, &block([-5.0; 3], [5.0; 3])), &hollow);
            let roof = [flat(&b, Z, 5.0, [0.0, 0.0, 5.0])];
            let up = |h: f64| by([0.0, 0.0, h]);
            let left = |h: f64| whole - 1000.0 - 100.0 * h;
            moved(&b, &roof, up(1.0), left(1.0) - 4.5 * PI, faces + 7);
            moved(&b, &roof, up(5.5), left(5.5), faces + 6);
            moved(&b, &roof, up(8.0), left(8.0), faces + 6);
            for h in [4.0, 5.49] {
                let s = h - 2.5;
                let above = 4.5 * PI - PI * s * s * (1.5 - s / 3.0);
                let name = format!("{h} {axis:?}");
                cut_by(&name, &b, &roof, up(h), left(h) - above, 1e-7, &[faces + 7]);
            }
        }
    }
}

/// `faces` of `b` moved `by`, by both routes: volume `want` within `near`, `count` faces, and no
/// finding of the full check that `b` does not have (two balls that touch are pinched there).
#[track_caller]
fn cut_by(
    name: &str,
    b: &Brep,
    faces: &[FaceId],
    by: Motion,
    want: f64,
    near: f64,
    count: &[usize],
) {
    let doc = Document::default();
    let found = |b: &Brep| {
        let f = scx_check::check(b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(f.undecided.is_empty(), "{name}: {f:?}");
        f.list
    };
    let pinched = found(b).len();
    let local = scx_local::move_faces(b, faces, by, &mut PlainCx::new().cx(&doc)).unwrap();
    let direct =
        scx_offset::direct::move_faces(b, faces, by, &mut PlainCx::new().cx(&doc)).unwrap();
    for (route, d) in [("local", local), ("direct", direct)] {
        let v = vol(&d.body);
        assert!(
            (v - want).abs() < near,
            "{name} {route}: {v} against {want}"
        );
        let n = d.body.faces().len();
        assert!(count.contains(&n), "{name} {route}: {n} of {count:?}");
        let list = found(&d.body);
        assert!(
            list.len() <= pinched
                && list
                    .iter()
                    .all(|f| matches!(f, scx_check::Finding::VertexNotManifold { .. })),
            "{name} {route}: {list:?}"
        );
    }
}

/// What is left of a lump above a height.
type Above<'a> = &'a dyn Fn(f64) -> f64;

/// Two solids of one lump, or hollow, that meet along a rim or at a point, united in both
/// orders, and one ball: the roof raised to the place they meet, a few 1e-6 beside it, and well
/// to either side. The part the roof does not reach stays, whichever vertex comes first (t2 on
/// PF7269: 1050 or 1086 at the ridge, for 1050 + 4.75 pi).
#[test]
fn a_roof_stopped_where_two_parts_of_a_lump_or_a_hollow_meet() {
    let doc = Document::default();
    let slab = block([-5., -5., 0.], [5.; 3]);
    let skin = cut(&block([-30.; 3], [30.; 3]), &slab);
    let rod = cyl([0., 0., 7.5], Z, 1.5, 3.);
    let tip = scx_make::cone(
        &along([0., 0., 10.5], Z),
        [mm(1.5), mm(1.)],
        mm(3.),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (low, high) = (ball([0., 0., 9.], 1.5), ball([0., 0., 12.], 1.5));
    // What is left of each above the height `t`.
    let ridge = |t: f64| {
        let r = 1.5 - (t.clamp(10.5, 13.5) - 10.5) / 6.;
        PI * 2.25 * (10.5 - t.clamp(7.5, 10.5)) + 2. * PI * (r * r * r - 1.)
    };
    let cap = |t: f64, c: f64| {
        let s = (t - c + 1.5).clamp(0., 3.);
        4.5 * PI - PI * s * s * (1.5 - s / 3.)
    };
    let pair = |t: f64| cap(t, 9.) + cap(t, 12.);
    let one = |t: f64| cap(t, 9.);
    // The faces on the roof's side once it is short of, in the first part, and in the second.
    let cases: [(&str, Brep, Above<'_>, [usize; 3]); 5] = [
        ("ridge", add(&rod, &tip), &ridge, [4, 3, 2]),
        ("ridge turned", add(&tip, &rod), &ridge, [4, 3, 2]),
        ("pair", add(&low, &high), &pair, [2, 2, 1]),
        ("pair turned", add(&high, &low), &pair, [2, 2, 1]),
        ("one", low.clone(), &one, [1, 1, 0]),
    ];
    for (name, lump, above, faces) in cases {
        for (b, whole, more, sign) in [
            (add(&slab, &lump), 0., 6, 1.),
            (cut(&skin, &lump), 216_000., 12, -1.),
        ] {
            let roof = [flat(&b, Z, 5., [0., 0., 5.])];
            let at = |h: f64, n: &[usize]| {
                let want = whole + sign * (100. * (5. + h) + above(5. + h));
                let name = format!("{name} {whole} {h}");
                let n: Vec<usize> = n.iter().map(|n| more + n).collect();
                // What is thinner than the resolution may go with the part it is on.
                cut_by(
                    &name,
                    &b,
                    &roof,
                    by([0., 0., h]),
                    want,
                    2e-9 + 1e-14 * want,
                    &n,
                );
            };
            at(1., &faces[..1]);
            for h in [4., 5.4] {
                at(h, &faces[1..2]);
            }
            for d in [-5e-6, -3e-6, -1e-6, 0., 1e-6, 3e-6, 5e-6] {
                // Short of the point two hollows meet at by less than the resolution, the neck
                // between them is under the resolution: the cut keeps its two rims, or
                // opens it and names it, by the order the two were united in.
                let neck = [faces[2], faces[2] + 2];
                let n = if d < 0. && name.starts_with("pair") {
                    2
                } else {
                    1
                };
                at(5.5 + d, &neck[..n]);
            }
            for h in [5.6, 7.] {
                at(h, &faces[2..]);
            }
            at(9., &[0]);
        }
    }
}

/// A block's top moved down through a hollow with a loose ball in it: through the hollow's roof,
/// into the ball, half way through it, past it and past the hollow. The ball is material the cut
/// takes, though it lies in air.
#[test]
fn a_top_cuts_through_a_hollow_and_the_lump_in_it() {
    let b = cut(
        &block([-10., -10., 0.], [10., 10., 20.]),
        &block([-4., -4., 6.], [4., 4., 14.]),
    );
    let b = add(&b, &ball([0., 0., 10.], 2.));
    let top = [flat(&b, Z, 20., [0., 0., 20.])];
    for (t, faces) in [
        (16., 13),
        (13., 12),
        (11., 13),
        (10., 13),
        (9., 13),
        (7., 11),
        (4., 6),
    ] {
        let s = (t - 8.0_f64).clamp(0., 4.);
        let left = 400. * t - 64. * (t - 6.0_f64).clamp(0., 8.) + PI * s * s * (2. - s / 3.);
        cut_by(
            &format!("{t}"),
            &b,
            &top,
            by([0., 0., t - 20.]),
            left,
            1e-8,
            &[faces],
        );
    }
}

/// One hollow cut by the roof, one near it and not reached, one far off: only the cut one is
/// made anew. Every other face, edge and vertex keeps its id and its geometry.
#[test]
fn what_the_edit_does_not_cut_keeps_its_ids() {
    let b = cut(&block([-30.; 3], [30.; 3]), &block([-5.; 3], [5.; 3]));
    let hollows = [
        ball([2., 0., 9.], 1.5),
        ball([-3., 0., 11.5], 1.),
        ball([20., 20., 20.], 2.),
    ];
    let b = hollows.iter().fold(b, |b, h| cut(&b, h));
    let roof = flat(&b, Z, 5., [0., 0., 5.]);
    let on = |x: &Brep, f: FaceId, r: f64| matches!(x.face(f).unwrap().surface(), Surface::Sphere(s) if (s.radius().mm() - r).abs() < 1e-9);
    let doc = Document::default();
    let up = by([0., 0., 5.]);
    let local = scx_local::move_faces(&b, &[roof], up, &mut PlainCx::new().cx(&doc)).unwrap();
    let direct =
        scx_offset::direct::move_faces(&b, &[roof], up, &mut PlainCx::new().cx(&doc)).unwrap();
    let below = PI * 2.5 * 2.5 * (1.5 - 2.5 / 3.);
    let want = 216_000. - 1500. - (4.5 * PI - below) - 4. / 3. * PI - 32. / 3. * PI;
    for d in [local.body, direct.body] {
        assert!((vol(&d) - want).abs() < 1e-8 * want, "{} {want}", vol(&d));
        for f in b.faces().filter(|f| f.id() != roof) {
            let now = d.face(f.id());
            if on(&b, f.id(), 1.5) {
                continue;
            }
            let now = now.unwrap();
            assert_eq!(now.surface(), f.surface());
            assert_eq!(now.uses().count(), f.uses().count());
            if on(&b, f.id(), 1.) || on(&b, f.id(), 2.) {
                let ids = |f: scx_brep::Face<'_>| -> Vec<_> {
                    f.uses()
                        .map(|u| (u.edge().id(), u.start().id(), u.start().point()))
                        .collect()
                };
                assert_eq!(ids(now), ids(f));
            }
        }
        // The roof is the picked face still.
        let z = d.face(roof).map(|f| f.surface().clone());
        assert!(matches!(z, Some(Surface::Plane(p)) if (p.frame().origin().z - 10.).abs() < 1e-9));
    }
}

/// t2 1226E: a roof that cuts a hollow a millimetre clear of the ball in it. The ball is put
/// back with the hollow and may be made anew: each of its faces, edges and vertices still leads
/// to exactly one of the result by the changes, on the same place, and no two to the same.
#[test]
fn a_lump_in_the_clear_in_a_cut_hollow_is_followed_by_the_changes() {
    let b = cut(
        &block([-10., -10., 0.], [10., 10., 20.]),
        &block([-4., -4., 6.], [4., 4., 14.]),
    );
    let b = add(&b, &ball([0., 0., 10.], 2.));
    let top = [flat(&b, Z, 20., [0., 0., 20.])];
    let doc = Document::default();
    let down = by([0., 0., -7.]);
    let local = scx_local::move_faces(&b, &top, down, &mut PlainCx::new().cx(&doc)).unwrap();
    let direct =
        scx_offset::direct::move_faces(&b, &top, down, &mut PlainCx::new().cx(&doc)).unwrap();
    let round = |x: &Brep| -> Vec<FaceId> {
        let on = x
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)));
        on.map(scx_brep::Face::id).collect()
    };
    for (route, body, changes) in [
        ("local", local.body, local.changes),
        ("direct", direct.body, direct.changes),
    ] {
        let was = round(&b);
        assert!(!was.is_empty());
        let mut is = Vec::new();
        let (mut edges, mut vertices) = (BTreeMap::new(), BTreeMap::new());
        for &f in &was {
            let to = changes.faces.kept(f);
            assert_eq!(to.len(), 1, "{route}: {f:?} to {to:?}");
            let (a, z) = (b.face(f).unwrap(), body.face(to[0]).unwrap());
            assert_eq!(a.surface(), z.surface(), "{route}");
            assert_eq!(a.uses().count(), z.uses().count(), "{route}");
            is.push(to[0]);
            let ring = |f: scx_brep::Face<'_>| -> BTreeSet<_> {
                f.uses().map(|u| u.edge().id()).collect()
            };
            let to: BTreeSet<_> = ring(a)
                .into_iter()
                .map(|e| {
                    let to = changes.edges.kept(e);
                    assert_eq!(to.len(), 1, "{route}: {e:?} to {to:?}");
                    edges.insert(e, to[0]);
                    to[0]
                })
                .collect();
            assert_eq!(to, ring(z), "{route}");
            for v in a.uses().flat_map(|u| [u.start(), u.end()]) {
                let to = changes.vertices.kept(v.id());
                assert_eq!(to.len(), 1, "{route}: {:?} to {to:?}", v.id());
                let at = body.vertex(to[0]).unwrap().point();
                assert!((at - v.point()).length() < 1e-9, "{route}: {at:?}");
                vertices.insert(v.id(), to[0]);
            }
        }
        is.sort_unstable();
        assert_eq!(is, round(&body), "{route}");
        let one_each = |n: usize, all: usize| assert_eq!(n, all, "{route}");
        one_each(edges.values().collect::<BTreeSet<_>>().len(), edges.len());
        one_each(
            vertices.values().collect::<BTreeSet<_>>().len(),
            vertices.len(),
        );
    }
}

/// t2 1228R: `offset_faces` sweeps with the same Boolean and has no pass that takes hollows out
/// after it, so its sweep counts them: a roof lowered over a ball of 2 centred 5 under it, short
/// of it, to its middle and past all of it.
#[test]
fn a_hollow_an_offset_roof_passes_is_gone() {
    let hollow = 32.0 / 3.0 * PI;
    for x in [0.0, 1.0] {
        let b = cut(
            &block([-10.0, -10.0, 0.0], [10.0, 10.0, 20.0]),
            &ball([x, 0.0, 15.0], 2.0),
        );
        let roof = flat(&b, Z, 20.0, [0.0, 0.0, 20.0]);
        for (by, want, count) in [
            (-1.0, 7600.0 - hollow, 7),
            (-5.0, 6000.0 - 0.5 * hollow, 7),
            (-10.0, 4000.0, 6),
        ] {
            let doc = Document::default();
            let done = scx_offset::offset_faces(
                &b,
                &[(roof, mm(by))],
                scx_offset::Join::Extend,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            let v = vol(&done.body);
            assert!((v - want).abs() < 1e-8 * want, "{x} {by}: {v} for {want}");
            assert_eq!(done.body.faces().len(), count, "{x} {by}");
            let full = scx_check::check(
                &done.body,
                &mut PlainCx::new().cx(&doc),
                scx_check::Scope::Full,
            )
            .unwrap();
            assert!(full.is_clean(), "{x} {by}: {full:?}");
        }
    }
}
