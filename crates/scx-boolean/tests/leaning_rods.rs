// Written for solidcorex. Apache-2.0.
//! PF11532: two leaning rods that meet at a rim, a hair deep in each other. The rim cuts the lens between them
//! open, and the lens is thinner than the resolution. A join keeps it as the walls' crossing and makes one
//! solid; a cut and a common part leave it out. Wherever the seams lie. Where no rim cuts the lens it is one touch for all three.
//!
//! Volumes are closed forms: the lens is at most `pi d^2 (r1 r2)^(1/2) / sin(tilt)`, under 1e-6 mm3 here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Finding, Scope, Undecided};
use scx_curve::{ShapeTest, bounded_radius_tol};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::cylinder;

const POST: [f64; 2] = [20.0, 40.0];
const ROD: [f64; 2] = [4.0, 30.0];

/// An upright post and a rod leaning by `tilt` degrees along its wall, `deep` into it where they touch:
/// half way up the post and `along` the rod from its foot. `seams`: the angle of each from the touch.
fn bodies(tilt: f64, deep: f64, along: f64, seams: [f64; 2]) -> [Brep; 2] {
    bodies_of([POST, ROD], tilt, deep, along, seams)
}

/// [`bodies`] of another size: `[radius, height]` of the post, then of the rod.
fn bodies_of(
    [post, rod]: [[f64; 2]; 2],
    tilt: f64,
    deep: f64,
    along: f64,
    seams: [f64; 2],
) -> [Brep; 2] {
    let (s, c) = tilt.to_radians().sin_cos();
    let made = |o: Point3, z: Vec3, x: Vec3, [r, h]: [f64; 2]| {
        let f = Frame::new(o, z, x).unwrap();
        let (r, h) = (Length::from_mm(r), Length::from_mm(h));
        cylinder(&f, r, h, &Document::default()).unwrap().body
    };
    let [(sa, ca), (sb, cb)] = seams.map(f64::sin_cos);
    let foot = Point3::new(
        post[0] + rod[0] - deep,
        s * along,
        0.5 * post[1] - c * along,
    );
    [
        made(Point3::ORIGIN, Vec3::Z, Vec3::new(ca, sa, 0.0), post),
        made(
            foot,
            Vec3::new(0.0, -s, c),
            Vec3::new(-cb, -sb * c, -sb * s),
            rod,
        ),
    ]
}

/// `a op b`: its volume, its solids, the warnings asked for, and what the full check finds.
fn made(
    pair: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> (f64, usize, Vec<WarningKind>, Vec<Finding>) {
    let (_, v, solids, said, (found, _)) = whole(pair, op, proofs, tag);
    (v, solids, said, found)
}

/// [`made`], with the body before and what the check leaves undecided after.
#[allow(clippy::type_complexity)]
fn whole(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> (
    Brep,
    f64,
    usize,
    Vec<WarningKind>,
    (Vec<Finding>, Vec<Undecided>),
) {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let said = done.report.warnings.iter().map(|w| w.kind).collect();
    if done.body.faces().count() == 0 {
        return (done.body, 0.0, 0, said, Default::default());
    }
    let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let v = scx_mass::volume(
        &done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let solids = done.body.regions().filter(|r| r.is_solid()).count();
    let v = v.unwrap().value;
    (done.body, v, solids, said, (found.list, found.undecided))
}

/// Its faces, edges and vertices.
fn counts(body: &Brep) -> [usize; 3] {
    [
        body.faces().count(),
        body.edges().count(),
        body.vertices().count(),
    ]
}

/// Half way up both, where no rim cuts the lens: 5e-6 deep is a touch as 1e-7 is, though the rods lean by a
/// degree only and the lens is some 70 times as long as wide. The join is two solids that share the point.
#[test]
fn a_long_lens_under_the_resolution_is_one_touch() {
    let whole = [POST, ROD].map(|[r, h]| PI * r * r * h);
    let [post, rod] = &bodies(1.0, 5e-6, 0.5 * ROD[1], [1.6, 1.6]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (v, solids, said, found) = made([post, rod], BooleanOp::Union, proofs, "join");
        assert!((v - whole[0] - whole[1]).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (2, 0), "{found:?}");
        let pinched = |k: &WarningKind| matches!(k, WarningKind::Pinched { .. });
        assert!(said.iter().any(pinched), "{said:?}");
        for (pair, whole) in [([post, rod], whole[0]), ([rod, post], whole[1])] {
            let (v, solids, _, found) = made(pair, BooleanOp::Subtract, proofs, "cut");
            assert!((v - whole).abs() < 2e-6, "{v} for {whole}");
            assert_eq!((solids, found.len()), (1, 0), "{found:?}");
        }
        let (v, solids, said, _) = made([post, rod], BooleanOp::Intersect, proofs, "common");
        assert_eq!((v, solids), (0.0, 0), "common");
        let gone = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
        assert!(said.iter().any(gone), "{said:?}");
    }
}

/// The same rods as deep as the resolution to the bit: the lens stays, and they are one solid. 1e-8 mm less deep
/// they are two that touch.
#[test]
fn a_lens_as_deep_as_the_resolution_stays() {
    let whole: f64 = [POST, ROD].map(|[r, h]| PI * r * r * h).iter().sum();
    for tilt in [1.0, 30.0] {
        for (deep, is) in [(1e-5, 1), (9.99e-6, 2)] {
            let [post, rod] = &bodies(tilt, deep, 0.5 * ROD[1], [1.6, 1.6]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{tilt} deg, {deep:e} deep, {proofs:?}");
                let (v, solids, _, found) = made([post, rod], BooleanOp::Union, proofs, &tag);
                assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
                assert_eq!((solids, found.len()), (is, 0), "{tag}: {found:?}");
            }
        }
    }
}

/// The radius the section of two walls of radii `r`, leaning by `tilt` and `deep` in each other, turns by at
/// the place nearest `p`, and that place: the exact cylinders', with no traced curve in it. `p` is moved onto
/// both walls by Newton's method; the curvature there is `|t x t'| / |t|^3` with `t = grad f x grad g` and
/// `t'` its derivative along itself.
fn turn([ra, rb]: [f64; 2], tilt: f64, deep: f64, mut p: Point3) -> (f64, Point3) {
    let (s, c) = tilt.to_radians().sin_cos();
    let mid = Point3::new(ra + rb - deep, 0.0, 0.5 * POST[1]);
    let axis = [Vec3::Z, Vec3::new(0.0, -s, c)];
    let off = |p: Point3, k: usize| {
        let v = p - [Point3::ORIGIN, mid][k];
        v - axis[k] * v.dot(axis[k])
    };
    for _ in 0..20 {
        let [f, g] = [0, 1].map(|k| off(p, k));
        let miss = [f.dot(f) - ra * ra, g.dot(g) - rb * rb].map(|x| 0.5 * x);
        let (ff, fg, gg) = (f.dot(f), f.dot(g), g.dot(g));
        let det = ff * gg - fg * fg;
        p = p
            - f * ((miss[0] * gg - miss[1] * fg) / det)
            - g * ((miss[1] * ff - miss[0] * fg) / det);
    }
    let (f, g) = (off(p, 0), off(p, 1));
    let t = f.cross(g);
    let flat = |k: usize| t - axis[k] * t.dot(axis[k]);
    let bend = flat(0).cross(g) + f.cross(flat(1));
    (t.length().powi(3) / t.cross(bend).length(), p)
}

/// The least of [`turn`] about the lens's far tip, up the rod, and where. The section is an ellipse near the
/// touch, `y^2 / 2 ra + (c y + s z)^2 / 2 rb = deep`, whose places [`turn`] moves onto the walls.
fn tip([ra, rb]: [f64; 2], tilt: f64, deep: f64) -> (f64, Point3) {
    let (s, c) = tilt.to_radians().sin_cos();
    // The longer axis of the ellipse is `z = (cot 2x)`'s: `M` halved over its two eigenvectors.
    let (yy, yz, zz) = (
        0.5 / ra + 0.5 * c * c / rb,
        0.5 * c * s / rb,
        0.5 * s * s / rb,
    );
    let turned = 0.5 * (2.0 * yz).atan2(yy - zz);
    let (short, long) = ([turned.cos(), turned.sin()], [turned.sin(), -turned.cos()]);
    let size = |[y, z]: [f64; 2]| (deep / (yy * y * y + 2.0 * yz * y * z + zz * z * z)).sqrt();
    let (b, a) = (size(short), size(long));
    let touch = Point3::new(ra - deep, 0.0, 0.5 * POST[1]);
    (-500..=500)
        .map(|i| {
            let x = f64::from(i) * 1e-3;
            let (u, v) = (b * x.sin(), -a * x.cos());
            let (y, z) = (short[0] * u + long[0] * v, short[1] * u + long[1] * v);
            turn([ra, rb], tilt, deep, touch + Vec3::new(0.0, y, z))
        })
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .unwrap()
}

/// The one finding a join of two rods of radii `r` leaning by `tilt`, a degree or less, may have: at a tip of
/// their lens, where the exact walls' section turns by a radius under the check's tolerance too, a
/// ten-thousandth of the edge's size. The lens is 0.08 mm long and more, and the place within 1e-4 mm of the
/// tip: a traced curve on both walls to 1e-5 may run ahead along itself by more than that.
fn turns_as_it_must(
    body: &Brep,
    found: &[Finding],
    r: [f64; 2],
    (tilt, deep): (f64, f64),
    tag: &str,
) {
    let [
        Finding::CurveShape {
            edge,
            test: ShapeTest::Radius,
            at,
        },
    ] = found
    else {
        panic!("{tag}: {found:?}");
    };
    let edge = body.edge(*edge).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{tag}: no curve");
    };
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..=1000 {
        let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
        let q = curve.point(t);
        for (k, x) in [q.x, q.y, q.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
        }
    }
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length();
    let tol = bounded_radius_tol(size, interval.length());
    let (radius, far) = tip(r, tilt, deep);
    // The other tip is the far one turned by a half about the touch, the walls being so too.
    let near = Point3::new(far.x, -far.y, POST[1] - far.z);
    let place = curve.point(*at);
    let off = place.distance(far).min(place.distance(near));
    assert!(off < 1e-4, "{tag}: {off:e} from the tip");
    assert!(radius < tol, "{tag}: {radius:e} against {tol:e}");
}

/// What the check may leave open of such a join: whether the two rods' walls, of radii `r`, cross beside
/// their section, once and of no other faces.
fn open_between_the_walls(body: &Brep, open: &[Undecided], r: [f64; 2], tag: &str) {
    assert!(open.len() <= 1, "{tag}: {open:?}");
    for u in open {
        let Undecided::FacesCross { a, b, .. } = u else {
            panic!("{tag}: {u:?}");
        };
        let mut walls = [*a, *b].map(|f| match body.face(f).unwrap().surface() {
            Surface::Cylinder(k) => k.radius().mm(),
            s => panic!("{tag}: {s:?}"),
        });
        walls.sort_by(|x, y| y.total_cmp(x));
        assert_eq!(walls, r, "{tag}");
    }
}

/// The reported pair as reported: one solid, whole, with the one finding the exact walls have and the one
/// question open, between the walls, in either order.
#[test]
fn the_reported_join_has_one_true_finding_and_one_question_open() {
    let whole: f64 = [POST, ROD].map(|[r, h]| PI * r * r * h).iter().sum();
    let [post, rod] = &bodies(1.0, 1e-7, 0.0, [0.0, 0.0]);
    for (pair, tag) in [([post, rod], "post first"), ([rod, post], "rod first")] {
        let (body, v, solids, _, (found, open)) =
            self::whole(pair, BooleanOp::Union, Proofs::Prove, tag);
        assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
        assert_eq!((solids, open.len()), (1, 1), "{tag}: {open:?}");
        turns_as_it_must(&body, &found, [20.0, 4.0], (1.0, 1e-7), tag);
        open_between_the_walls(&body, &open, [20.0, 4.0], tag);
    }
}

/// Rods of other sizes and leans, a finding of each held to its own walls' section.
#[test]
fn joins_of_other_rods_turn_where_their_own_walls_do() {
    for (r, tilt, deep) in [
        ([5.0, 5.0], 1.0, 1e-7),
        ([5.0, 5.0], 1.0, 5e-6),
        ([12.5, 12.5], 1.0, 1e-7),
        ([20.0, 4.0], 0.1, 1e-7),
        ([5.0, 5.0], 0.1, 1e-6),
    ] {
        let size = [[r[0], 40.0], [r[1], 30.0]];
        let whole: f64 = size.map(|[r, h]| PI * r * r * h).iter().sum();
        for seams in [[0.0, 0.0], [0.0, 1.6]] {
            let [post, rod] = &bodies_of(size, tilt, deep, 0.0, seams);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{r:?}, {tilt} deg, {deep:e} deep, {seams:?} {proofs:?}");
                let (body, v, solids, _, (found, open)) =
                    self::whole([post, rod], BooleanOp::Union, proofs, &tag);
                assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
                assert_eq!(solids, 1, "{tag}");
                if !found.is_empty() {
                    turns_as_it_must(&body, &found, r, (tilt, deep), &tag);
                }
                open_between_the_walls(&body, &open, r, &tag);
            }
        }
    }
}

/// The rod or the post as a net: a net that is a cylinder is read as one for the section's ends as for the
/// seam they lie beside. Read for the seam alone, the join of the first four, the post's seam 5e-4 beside
/// the touch, was two solids with two vertices 2.9e-3 apart.
#[test]
fn a_rod_that_is_a_net_is_joined_as_the_cylinder_is() {
    let whole = PI * 25.0 * (40.0 + 30.0);
    let size = [[5.0, 40.0], [5.0, 30.0]];
    for (tilt, deep) in [(1.0, 5e-6), (1.0, 1e-5), (30.0, 5e-6), (30.0, 1e-5)] {
        for (seams, nets) in [
            ([5e-4, 1.6], [false, false]),
            ([5e-4, 1.6], [false, true]),
            ([5e-4, 1.6], [true, false]),
            ([0.0, 1.6], [true, false]),
        ] {
            let mut pair = bodies_of(size, tilt, deep, 0.0, seams);
            for (body, net) in pair.iter_mut().zip(nets) {
                if net {
                    *body = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
                }
            }
            let [post, rod] = &pair;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (k, pair) in [[post, rod], [rod, post]].into_iter().enumerate() {
                    let tag = format!(
                        "{tilt} deg, {deep:e} deep, {seams:?}, nets {nets:?}, {k} {proofs:?}"
                    );
                    let (body, v, solids, _, (found, open)) =
                        self::whole(pair, BooleanOp::Union, proofs, &tag);
                    assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
                    assert_eq!(solids, 1, "{tag}: {found:?}");
                    // The four that were two solids have nothing found and nothing open.
                    if nets == [false, true] {
                        assert_eq!(counts(&body), [6, 13, 9], "{tag}");
                        assert!(
                            found.is_empty() && open.is_empty(),
                            "{tag}: {found:?} {open:?}"
                        );
                    }
                    if tilt == 1.0 && !found.is_empty() {
                        turns_as_it_must(&body, &found, [5.0, 5.0], (tilt, deep), &tag);
                    } else {
                        assert!(found.is_empty(), "{tag}: {found:?}");
                    }
                }
            }
        }
    }
}

/// Both rods as nets, exactly as deep as the resolution, the post's seam beside the touch: the section turns by
/// 6.2e-5 mm at the lens's tips, more than the check asks for, and so does the curve traced. Its points stood up
/// to 8.5e-7 mm off the section there, 1e-5 mm apart, and it turned by less. Open is only whether the seams cut at
/// the resolution's depth lie on the other wall.
#[test]
fn a_section_of_two_nets_turns_as_the_walls_do() {
    let whole = PI * 25.0 * (40.0 + 30.0);
    let size = [[5.0, 40.0], [5.0, 30.0]];
    let (radius, _) = tip([5.0, 5.0], 1.0, 1e-5);
    assert!((radius / 6.171e-5 - 1.0).abs() < 1e-3, "{radius:e}");
    for seams in [[5e-4, 0.0], [5e-4, 1.6]] {
        let [post, rod] = &bodies_of(size, 1.0, 1e-5, 0.0, seams)
            .map(|b| scx_bodyq::nurbs_twin(&b, &[]).unwrap().body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (k, pair) in [[post, rod], [rod, post]].into_iter().enumerate() {
                let tag = format!("{seams:?}, {k} {proofs:?}");
                let (body, v, solids, _, (found, open)) =
                    self::whole(pair, BooleanOp::Union, proofs, &tag);
                assert!((v - whole).abs() < 2e-6, "{tag}: {v}");
                assert_eq!((solids, counts(&body)), (1, [6, 13, 9]), "{tag}");
                assert!(found.is_empty(), "{tag}: {found:?}");
                let on_edge = |u: &Undecided| matches!(u, Undecided::EdgeOffFace { .. });
                assert!(open.iter().all(on_edge), "{tag}: {open:?}");
            }
        }
    }
}

/// The walls' section at the far tip of the reported pair's lens has a radius of 5.3e-6 mm: the ellipse's, its short
/// half squared over its long half, and the exact walls'.
#[test]
fn the_reported_lens_turns_by_five_nanometres() {
    let (radius, p) = tip([20.0, 4.0], 1.0, 1e-7);
    assert!((radius / 5.3e-6 - 1.0).abs() < 0.02, "{radius:e}");
    assert!((p.z - 20.0 - 0.1256).abs() < 1e-3, "{p:?}");
}

/// The reported pair and its neighbours, refused before with the post's seam on the touch. Joined, the rods are
/// one solid: the rod's foot is cut where it goes into the post and where it comes out, and the post's seam where
/// the walls' section crosses it. Each less the other is whole, and they have nothing in common, said as removed.
#[test]
fn rods_a_hair_deep_at_a_rim_are_joined_there_and_cut_whole() {
    let whole = [POST, ROD].map(|[r, h]| PI * r * r * h);
    for (tilt, deep, along) in [
        (1.0, 1e-7, 0.0),
        (1.0, 5e-6, 0.0),
        (30.0, 1e-7, 0.0),
        (30.0, 5e-6, 0.0),
        (1.0, 1e-7, ROD[1]),
    ] {
        for seams in [[0.0, 0.0], [0.0, 1.6], [1.6, 0.0], [1.6, 1.6]] {
            let [post, rod] = &bodies(tilt, deep, along, seams);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{tilt} deg, {deep:e} deep, {along} along, {seams:?} {proofs:?}");
                for pair in [[post, rod], [rod, post]] {
                    let (body, v, solids, said, (found, open)) =
                        self::whole(pair, BooleanOp::Union, proofs, &tag);
                    assert!((v - whole[0] - whole[1]).abs() < 2e-6, "{tag}: {v}");
                    assert_eq!(solids, 1, "{tag}");
                    let lost = |k: &WarningKind| {
                        matches!(
                            k,
                            WarningKind::Pinched { .. } | WarningKind::FeatureRemoved { .. }
                        )
                    };
                    assert!(!said.iter().any(lost), "{tag}: {said:?}");
                    if !found.is_empty() && tilt == 1.0 {
                        turns_as_it_must(&body, &found, [20.0, 4.0], (tilt, deep), &tag);
                    } else {
                        assert!(found.is_empty(), "{tag}: {found:?}");
                    }
                    // Undecided there too, with the post's seam in the lens: whether the walls cross beside it.
                    assert!(open.is_empty() || tilt == 1.0, "{tag}: {open:?}");
                    open_between_the_walls(&body, &open, [20.0, 4.0], &tag);
                    let (v, solids, said, _) = made(pair, BooleanOp::Intersect, proofs, &tag);
                    assert_eq!((v, solids), (0.0, 0), "{tag}: common");
                    let gone = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
                    assert!(said.iter().any(gone), "{tag}: {said:?}");
                }
                for (pair, whole) in [([post, rod], whole[0]), ([rod, post], whole[1])] {
                    let (v, solids, _, found) = made(pair, BooleanOp::Subtract, proofs, &tag);
                    assert!((v - whole).abs() < 2e-6, "{tag}: {v} for {whole}");
                    assert_eq!((solids, found.len()), (1, 0), "{tag}: {found:?}");
                }
            }
        }
    }
}

/// The post's seam beside the touch, still over the lens: the lens's middle along the seam lies past the rod's
/// foot, where neither wall is, and the seam is cut all the same.
#[test]
fn a_seam_beside_the_touch_is_cut_where_the_section_crosses_it() {
    let whole = 2.0 * PI * 25.0 * 40.0;
    let same = [5.0, 40.0];
    let [post, rod] = &bodies_of([same, same], 30.0, 5e-6, 0.0, [5e-4, 1.6]);
    for pair in [[post, rod], [rod, post]] {
        let (v, solids, _, found) = made(pair, BooleanOp::Union, Proofs::Prove, "beside");
        assert!((v - whole).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (1, 0), "{found:?}");
    }
}

/// A lens exactly as deep as the resolution stays: the rods are one solid, its walls cross along the lens's
/// edge, and the rod's rim is cut where it goes into the post and where it comes out.
#[test]
fn rods_as_deep_as_the_resolution_are_one() {
    let whole: f64 = [POST, ROD].map(|[r, h]| PI * r * r * h).iter().sum();
    let [post, rod] = &bodies(1.0, 1e-5, 0.0, [1.6, 1.6]);
    for pair in [[post, rod], [rod, post]] {
        let (v, solids, _, found) = made(pair, BooleanOp::Union, Proofs::Prove, "1e-5");
        assert!((v - whole).abs() < 2e-6, "{v}");
        assert_eq!((solids, found.len()), (1, 0), "{found:?}");
    }
}
