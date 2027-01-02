// Written for solidcorex. Apache-2.0.
//! The faces at a post's corner deleted where the post stands on a flat that ends near it, or has a
//! hole there (#4654). Where the sharp corner reaches past the flat's outline or over a hole, it hangs
//! over: the body has a small flat underside there, and the same volume as if the flat went on. What
//! the corner adds is worked out by hand.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, SQRT_2};

use crate::common::{doc, mm, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Changes, EdgeShape, Face, FaceId};
use scx_check::Scope;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_as_step, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The post's sides, its height and the radius of its upright rounds.
const X: f64 = 53.0;
const Y: f64 = 37.0;
const Z: f64 = 20.0;
const R: f64 = 6.0;
/// What one round leaves out of its corner, in the section.
const CORNER: f64 = (1.0 - PI / 4.0) * R * R;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn here() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

/// Turned about no axis of the world, and away from its origin.
fn turned() -> Frame {
    let (z, x) = (Vec3::new(0.3, -0.5, 0.8), Vec3::new(0.7, 0.6, 0.1));
    Frame::new(Point3::new(310.0, -95.0, 40.0), z, x).unwrap()
}

fn extruded(sides: Vec<Segment>, z: [f64; 2], at: &Frame) -> Brep {
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(z[0]), mm(z[1]));
    scx_make::extrude(&region, at, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn poly(pts: &[[f64; 2]], z: [f64; 2], at: &Frame) -> Brep {
    let p = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
    let sides = (0..pts.len()).map(|i| Segment::line(p(i), p(i + 1)));
    extruded(sides.collect(), z, at)
}

/// The post's outline grown by `out` on all sides, its corners rounded by `r` (sharp at 0).
fn slab(out: f64, r: f64, z: [f64; 2], at: &Frame) -> Brep {
    let p = Point2::new;
    let ([x0, x1], [y0, y1]) = ([-out, X + out], [-out, Y + out]);
    // Each corner with the way to the next one and the way back to the last.
    let corners = [
        (p(x0, y0), p(1.0, 0.0), p(0.0, 1.0)),
        (p(x1, y0), p(0.0, 1.0), p(-1.0, 0.0)),
        (p(x1, y1), p(-1.0, 0.0), p(0.0, -1.0)),
        (p(x0, y1), p(0.0, -1.0), p(1.0, 0.0)),
    ];
    let along = |c: Point2, d: Point2| p(c.x + r * d.x, c.y + r * d.y);
    let mut sides = Vec::new();
    for i in 0..4 {
        let ((c, on, back), (n, _, n_back)) = (corners[i], corners[(i + 1) % 4]);
        if r > 0.0 {
            let middle = along(along(c, on), back);
            let (from, to) = (along(c, back), along(c, on));
            sides.push(Segment::arc(middle, from, to, Sense::Forward));
        }
        sides.push(Segment::line(along(c, on), along(n, n_back)));
    }
    extruded(sides, z, at)
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The post with a band 3 high round its middle that stands out by `out`, its corners rounded by `r`.
fn banded(out: f64, r: f64, at: &Frame) -> Brep {
    let post = slab(0.0, R, [0.0, Z], at);
    both(&post, &slab(out, r, [8.5, 11.5], at), BooleanOp::Union)
}

fn height(p: Point3, at: &Frame) -> f64 {
    (p - at.origin()).dot(at.z().as_vec())
}

/// The post's rounds that reach the height `z`: its top or its foot.
fn rounds(b: &Brep, z: f64, at: &Frame) -> Vec<FaceId> {
    b.faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9),
        )
        .filter(|f| {
            f.uses()
                .any(|u| (height(u.start().point(), at) - z).abs() < 1e-7)
        })
        .map(Face::id)
        .collect()
}

fn del(b: &Brep, gone: &[FaceId]) -> Result<Brep, LocalError> {
    with_cx(|cx| delete_faces(b, gone, cx)).map(|d| d.body)
}

/// The deletion gives a body of `want` mm3 that passes the full check, with `under` faces that the
/// body had not.
fn holds(b: &Brep, gone: &[FaceId], want: f64, under: usize, why: &str) {
    let made = del(b, gone).unwrap_or_else(|e| panic!("{why}: {e:?}"));
    let faces = b.faces().len() - gone.len() + under;
    assert_eq!(made.faces().len(), faces, "{why}");
    let got = vol(&made);
    assert!((got - want).abs() <= 1e-9 * want, "{why}: {got} for {want}");
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{why}: {found:?}");
}

/// The faces a banded post gains where `n` corners hang over: an underside each, and where all four of
/// one side do, the band's flat there is cut into four strips, one along each wall.
const fn hanging(n: usize) -> usize {
    n + 3 * (n / 4)
}

/// The deletion is refused and names a flat face at one of the heights `z`.
fn past_outline(b: &Brep, gone: &[FaceId], z: &[f64], at: &Frame, why: &str) {
    match del(b, gone) {
        Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PastOutline { face }))) => {
            let on = |z: &f64| {
                let near = |p| (height(p, at) - z).abs() < 1e-6;
                b.face(face)
                    .unwrap()
                    .uses()
                    .all(|u| near(u.start().point()))
            };
            assert!(z.iter().any(on), "{why}: names {face:?}");
        }
        Err(e) => panic!("{why}: {e:?}"),
        Ok(made) => panic!("{why}: a body of {}", vol(&made)),
    }
}

/// The issue's three bands, and bands the sharp corners do fit on: corners rounded wide enough out, or
/// sharp. One round, those above, those above and below, in either order.
#[test]
fn a_posts_sharp_corner_hangs_over_the_bands_rounded_one() {
    for at in [here(), turned()] {
        for (out, r) in [
            (0.01, 0.0),
            (0.5, 6.5),
            (0.5, 2.0),
            (1.5, 0.0),
            (1.5, 7.5),
            (2.0, 8.0),
            (2.4, 8.4),
            (2.5, 8.5),
            (3.0, 9.0),
        ] {
            // The corner's distance from the middle of the band's round, against its radius.
            let fits = (r - out) * SQRT_2 <= r;
            let b = banded(out, r, &at);
            let (up, down) = (rounds(&b, Z, &at), rounds(&b, 0.0, &at));
            assert_eq!((up.len(), down.len()), (4, 4));
            let all = [up.clone(), down].concat();
            let back: Vec<FaceId> = all.iter().rev().copied().collect();
            for gone in [&up[..1], &up[..], &all[..], &back[..]] {
                let why = format!("out {out} r {r} of {}", gone.len());
                let want = vol(&b) + gone.len() as f64 * CORNER * 8.5;
                let under = if fits { 0 } else { hanging(gone.len()) };
                holds(&b, gone, want, under, &why);
            }
        }
    }
}

/// A corner 0.0001 inside the band's outline stands on it, one 0.0001 past it hangs over.
#[test]
fn a_corner_just_inside_or_just_past_the_outline() {
    for (off, fits) in [(1e-4, true), (-1e-4, false)] {
        let out = R * (SQRT_2 - 1.0) + off;
        let b = banded(out, R + out, &here());
        let up = rounds(&b, Z, &here());
        let under = if fits { 0 } else { hanging(4) };
        holds(&b, &up, vol(&b) + 4.0 * CORNER * 8.5, under, "near");
    }
}

/// A spline copy of any of the faces gets the answer of the body itself.
#[test]
fn spline_copies_get_the_same_answer() {
    for (out, fits) in [(1.5, false), (3.0, true)] {
        let b = banded(out, R + out, &here());
        let up = rounds(&b, Z, &here());
        let want = vol(&b) + 4.0 * CORNER * 8.5;
        let of = |keep: &dyn Fn(&Surface) -> bool| -> Vec<FaceId> {
            b.faces()
                .filter(|f| keep(f.surface()))
                .map(Face::id)
                .collect()
        };
        for (what, faces) in [
            ("flats", of(&|s| matches!(s, Surface::Plane(_)))),
            ("curved", of(&|s| matches!(s, Surface::Cylinder(_)))),
            ("picks", up.clone()),
            ("all", of(&|_| true)),
        ] {
            let twin = nurbs_twin_of(&b, &faces).unwrap().body;
            let why = format!("{what} out {out}");
            holds(&twin, &up, want, if fits { 0 } else { hanging(4) }, &why);
        }
    }
}

/// A hole in the plate between a post's round and its sharp corner, whole or in part under the
/// corner, is covered as far as the corner goes; one clear of the corner stays open.
#[test]
fn the_sharp_corner_covers_a_hole_under_it() {
    let at = here();
    let plate = poly(
        &[[-20.0, -20.0], [70.0, -20.0], [70.0, 60.0], [-20.0, 60.0]],
        [0.0, 10.0],
        &at,
    );
    for (x, r, clear) in [(0.9, 0.5, false), (0.2, 0.5, false), (-1.0, 0.5, true)] {
        for floor in [-1.0, 6.0] {
            let foot = Frame::new(Point3::new(x, x, floor), Vec3::Z, Vec3::X).unwrap();
            let drill = scx_make::cylinder(&foot, mm(r), mm(12.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body;
            let drilled = both(&plate, &drill, BooleanOp::Subtract);
            let b = both(&drilled, &slab(0.0, R, [9.0, Z], &at), BooleanOp::Union);
            let up = rounds(&b, Z, &at);
            let why = format!("hole at {x} from {floor}");
            let under = usize::from(!clear);
            holds(&b, &up, vol(&b) + 4.0 * CORNER * 10.0, under, &why);
        }
    }
}

/// A chamfer of the post and the end of a wedge (its sides meet 20 out) have four straight edges, which
/// the hanging corner is not built for: refused where the flat ends first, the flat named.
#[test]
fn a_chamfer_and_a_wedges_end_run_on_as_far_as_the_flat() {
    let at = here();
    let c = 4.0;
    let outline = [[c, 0.0], [X, 0.0], [X, Y], [0.0, Y], [0.0, c]];
    for (r, fits) in [(0.0, true), (3.0, true), (8.0, false)] {
        let post = poly(&outline, [0.0, Z], &at);
        let b = both(&post, &slab(1.0, r, [8.5, 11.5], &at), BooleanOp::Union);
        let off = |p: Point3| (p.x + p.y - c).abs() < 1e-9;
        let chamfer: Vec<FaceId> = (b.faces())
            .filter(|f| f.uses().all(|u| off(u.start().point())))
            .filter(|f| f.uses().any(|u| (u.start().point().z - Z).abs() < 1e-9))
            .map(Face::id)
            .collect();
        assert_eq!(chamfer.len(), 1);
        if fits {
            holds(&b, &chamfer, vol(&b) + 0.5 * c * c * 8.5, 0, "chamfer");
        } else {
            past_outline(&b, &chamfer, &[11.5], &at, "chamfer");
        }
    }
    for (end, fits) in [(12.0, false), (19.0, false), (21.0, true), (30.0, true)] {
        let plate = [[-10.0, -10.0], [end, -10.0], [end, 20.0], [-10.0, 20.0]];
        let wedge = [[0.0, 0.0], [10.0, 2.5], [10.0, 7.5], [0.0, 10.0]];
        let plate = poly(&plate, [0.0, 10.0], &at);
        let b = both(&plate, &poly(&wedge, [9.0, 20.0], &at), BooleanOp::Union);
        let tip: Vec<FaceId> = (b.faces())
            .filter(|f| f.uses().all(|u| (u.start().point().x - 10.0).abs() < 1e-9))
            .map(Face::id)
            .collect();
        assert_eq!(tip.len(), 1);
        if fits {
            holds(&b, &tip, vol(&b) + 250.0, 0, "wedge");
        } else {
            past_outline(&b, &tip, &[10.0], &at, "wedge");
        }
    }
}

/// A flat on a round post of radius 10 comes off where the plate holds the whole circle; past the
/// plate's side, or touching it, it is refused.
#[test]
fn a_round_post_gets_its_side_back_as_far_as_the_plate() {
    let at = here();
    for flat in [7.0, 3.0] {
        for (side, fits) in [(7.5, false), (9.99, false), (10.0, false), (10.5, true)] {
            let plate = [[-20.0, -20.0], [side, -20.0], [side, 20.0], [-20.0, 20.0]];
            let plate = poly(&plate, [0.0, 10.0], &at);
            let foot = Frame::new(Point3::new(0.0, 0.0, 9.0), Vec3::Z, Vec3::X).unwrap();
            let post =
                scx_make::cylinder(&foot, mm(10.0), mm(11.0), &mut PlainCx::new().cx(&doc()))
                    .unwrap()
                    .body;
            let off = [[flat, -15.0], [15.0, -15.0], [15.0, 15.0], [flat, 15.0]];
            let post = both(&post, &poly(&off, [5.0, 25.0], &at), BooleanOp::Subtract);
            let b = both(&plate, &post, BooleanOp::Union);
            let pick: Vec<FaceId> = (b.faces())
                .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().x.abs() > 0.9))
                .filter(|f| f.uses().all(|u| (u.start().point().x - flat).abs() < 1e-9))
                .map(Face::id)
                .collect();
            assert_eq!(pick.len(), 1);
            if fits {
                let half = (flat / 10.0).acos();
                let gone = 100.0 * half - flat * 10.0 * half.sin();
                holds(&b, &pick, vol(&b) + gone * 10.0, 0, "flat");
            } else {
                past_outline(&b, &pick, &[10.0], &at, "flat");
            }
        }
    }
}

/// The round of a post's corner and the small one inside a rib beside it, which is material and is taken
/// away, in either order. Clear of the corner both go. A rib that stands where the post's sharp corner
/// comes is in the way of the corner, and the two are refused.
#[test]
fn a_round_inside_a_rib_goes_with_the_corner_beside_it() {
    for at in [here(), turned()] {
        let plate = slab(1.5, 7.5, [0.0, 10.0], &at);
        let post = slab(0.0, R, [9.0, Z], &at);
        // An L whose arms run out over the plate's edge, its inside corner at (q, q) rounded by 0.25.
        for (q, inside) in [(0.9, true), (-0.5, false)] {
            let (o, r) = (q + 0.4, 0.25);
            let p = Point2::new;
            let sides = vec![
                Segment::line(p(-4.0, q), p(q - r, q)),
                Segment::arc(p(q - r, q - r), p(q - r, q), p(q, q - r), Sense::Reversed),
                Segment::line(p(q, q - r), p(q, -4.0)),
                Segment::line(p(q, -4.0), p(o, -4.0)),
                Segment::line(p(o, -4.0), p(o, o)),
                Segment::line(p(o, o), p(-4.0, o)),
                Segment::line(p(-4.0, o), p(-4.0, q)),
            ];
            let rib = extruded(sides, [9.0, Z], &at);
            let b = both(
                &both(&plate, &post, BooleanOp::Union),
                &rib,
                BooleanOp::Union,
            );
            let round = |f: &FaceId, r: f64| matches!(b.face(*f).unwrap().surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
            let fillet = b.faces().map(Face::id).find(|f| round(f, r)).unwrap();
            let of = |f: &FaceId| {
                let middle = b.face(*f).unwrap().bounding_box().unwrap().mid();
                (middle - at.origin()).length()
            };
            let up = rounds(&b, Z, &at);
            let corner = (up.iter().copied())
                .min_by(|x, y| of(x).total_cmp(&of(y)))
                .unwrap();
            let why = format!("rib at {q}");
            // the rib's own round fills its inside corner, which is material: taking it off is a cut
            // (clear of the corner it lies past the plate, down to the rib's own foot)
            let cut = (1.0 - PI / 4.0) * r * r * if inside { 10.0 } else { 11.0 };
            for gone in [[corner, fillet], [fillet, corner]] {
                let made = del(&b, &gone);
                if inside {
                    let refused = matches!(
                        made,
                        Err(LocalError::Refused(LocalRefusal::Delete(
                            DeleteRefusal::PatchIntersectsFace { .. }
                        )))
                    );
                    assert!(refused, "{why}: {made:?}");
                } else {
                    let want = vol(&b) + CORNER * 10.0 - cut;
                    let made = made.unwrap_or_else(|e| panic!("{why}: {e:?}"));
                    assert!(
                        (vol(&made) - want).abs() < 1e-8 * want,
                        "{why}: {} {want}",
                        vol(&made)
                    );
                }
            }
        }
    }
}

/// Every flat face after the corners were closed by wedges one after the other is told to come from one
/// face, in whose plane it lies: a wall's from that wall, an underside from the band's top it lies level with.
#[test]
fn what_the_wedges_add_to_a_flat_is_that_flat() {
    let b = banded(1.5, 7.5, &here());
    let up = rounds(&b, Z, &here());
    let made = with_cx(|cx| delete_faces(&b, &up, cx)).unwrap();
    let plane = |f: &Face<'_>| match f.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    };
    for f in made.body.faces() {
        let Some((at, n)) = plane(&f) else { continue };
        let from: Vec<Face<'_>> = (b.faces())
            .filter(|g| made.changes.faces.kept(g.id()).contains(&f.id()))
            .collect();
        let level = from
            .iter()
            .filter_map(plane)
            .all(|(was, z)| z.cross(n).length() < 1e-9 && (at - was).dot(z).abs() < 1e-9);
        let middle = f.bounding_box().unwrap().mid();
        assert!(from.len() == 1 && level, "{middle:?}: {}", from.len());
    }
}

/// A deletion that is a step of another operation leaves the band unread, and the reading owed says so:
/// the corner past the outline is refused by the band's own face, one that fits is not. It is paid for, and
/// a grant one short of it, or a stop, is told as such.
#[test]
fn a_step_leaves_the_band_to_be_read_on_the_finished_body() {
    let none = Changes::default();
    for (out, r, fits) in [(1.5, 7.5, false), (3.0, 9.0, true)] {
        let b = banded(out, r, &here());
        let up = rounds(&b, Z, &here());
        for gone in [&up[..1], &up[..]] {
            let (done, left) = with_cx(|cx| delete_as_step(&b, gone, cx)).unwrap();
            let run = |limit: u64| {
                let mut own = PlainCx::with_budget(limit);
                let told = left.hold(&done.body, &none, &mut own.cx(&doc()));
                (told, own.charged())
            };
            let (told, full) = run(u64::MAX);
            match told {
                Ok(()) => assert!(fits, "{out}"),
                Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PastOutline {
                    face,
                }))) => {
                    assert!(!fits, "{out}");
                    let band = b.face(face).unwrap();
                    let on = |p: Point3| (p.z - 11.5).abs() < 1e-9;
                    assert!(band.uses().all(|u| on(u.start().point())), "{face:?}");
                }
                Err(e) => panic!("{out}: {e:?}"),
            }
            assert!(full > 0);
            assert_eq!(run(full).0.is_ok(), fits);
            for limit in 0..full {
                let e = run(limit).0.unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e:?}");
            }
        }
    }
}

/// On a plate too long for the plane's own reading the crossing is still found: the post's corner past the
/// plate's cut corner is refused, one that stays on the plate is built.
#[test]
fn a_plate_too_long_to_read_in_its_plane_is_still_read() {
    let far = -2.4e9;
    let post = [
        [-20.0, 1.0],
        [-9.0, 1.0],
        [-1.0, 9.0],
        [-1.0, 15.0],
        [-20.0, 15.0],
    ];
    for (cut, fits) in [(4.0, false), (1.0, true)] {
        let plate = [
            [far, 0.0],
            [-cut, 0.0],
            [0.0, cut],
            [0.0, 20.0],
            [far, 20.0],
        ];
        let plate = prism(&plate, [0.0, 10.0]);
        let b = both(&plate, &prism(&post, [9.0, 20.0]), BooleanOp::Union);
        let off = |p: Point3| (p.y - p.x - 10.0).abs() < 1e-6;
        let chamfer: Vec<FaceId> = (b.faces())
            .filter(|f| f.uses().all(|u| off(u.start().point())))
            .map(Face::id)
            .collect();
        assert_eq!(chamfer.len(), 1);
        if fits {
            let made = del(&b, &chamfer).unwrap();
            assert_eq!(made.faces().len(), b.faces().len() - 1);
        } else {
            past_outline(&b, &chamfer, &[10.0], &here(), "long plate");
        }
    }
}

/// The banded post as a hollow in a block, where every face is turned about: the corners hang over in the
/// hollow as they do on the post.
#[test]
fn the_rounds_of_a_hollow_hang_over_alike() {
    for at in [here(), turned()] {
        let block = slab(5.0, 0.0, [-5.0, Z + 5.0], &at);
        let b = both(&block, &banded(1.5, 7.5, &at), BooleanOp::Subtract);
        let up = rounds(&b, Z, &at);
        assert_eq!(up.len(), 4);
        for n in [1, 4] {
            let want = vol(&b) - CORNER * 8.5 * n as f64;
            holds(&b, &up[..n], want, hanging(n), "hollow");
        }
    }
}

/// All the work, the wedge's own included, is asked of the grant: with any less than it takes the deletion
/// says that it ran out, and a stop ends it.
#[test]
fn a_short_grant_or_a_stop_ends_a_corner_that_hangs_over() {
    let b = banded(1.5, 7.5, &here());
    let gone = &rounds(&b, Z, &here())[..1];
    let run = |limit: u64| {
        let mut budget = Budget::new(limit);
        let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, gone, cx)));
        (out, budget.used())
    };
    let (made, full) = run(u64::MAX);
    assert!(made.is_ok(), "{made:?}");
    for limit in (0..full).step_by(3).chain([full - 1]) {
        let e = run(limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
    }
    let (doc, settings) = (doc(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = delete_faces(&b, gone, &mut cx).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e}");
}

/// A prism over `outline`, built face by face, so that an outline that touches itself stays as it is.
fn prism(outline: &[[f64; 2]], [lo, hi]: [f64; 2]) -> Brep {
    let n = outline.len();
    let at = |z: f64| outline.iter().map(move |p| Point3::new(p[0], p[1], z));
    let points: Vec<Point3> = at(lo).chain(at(hi)).collect();
    let mut loops = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
    loops.extend((0..n).map(|i| {
        let j = (i + 1) % n;
        vec![i, j, n + j, n + i]
    }));
    with_cx(|cx| scx_make::polyhedron(&points, &loops, cx))
        .unwrap()
        .body
}

/// How many of the plate's four arcs on its top, 10 up, run unbroken past the post's sharp corner, where
/// each has its middle.
fn whole_arcs(b: &Brep, at: &Frame) -> usize {
    let corners = [[0.0, 0.0], [X, 0.0], [X, Y], [0.0, Y]];
    let corners = corners.map(|[x, y]| at.to_world(Point3::new(x, y, 10.0)));
    let past = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let middle = curve.point(interval.mid());
        corners.iter().any(|c| c.distance(middle) < 1e-3)
    };
    b.edges().filter(past).count()
}

/// A corner that comes to stand on the band's arc: the arc's middle is the corner by hand. The wedge gives
/// the arc a vertex there, so that the body says that they touch; all four cut the band's top in four. The
/// plain closure leaves the arc whole, and a step that ends so is refused. Within the resolution of the arc,
/// on either side, the answer is that of the corner on it.
#[test]
fn a_corner_on_the_bands_arc_gets_a_vertex_there() {
    for at in [here(), turned()] {
        for clear in [0.0, 1e-9, -1e-9, 1e-6, -1e-6, 9.999e-6] {
            let r = 2.0 + SQRT_2 - clear / (SQRT_2 - 1.0);
            let plate = slab(1.0, r, [0.0, 10.0], &at);
            let b = both(&plate, &slab(0.0, R, [9.0, Z], &at), BooleanOp::Union);
            let up = rounds(&b, Z, &at);
            assert_eq!(up.len(), 4);
            let back: Vec<FaceId> = up.iter().rev().copied().collect();
            for (gone, cut) in [(&up[..1], 0), (&up[3..], 0), (&up[..], 3), (&back[..], 3)] {
                let why = format!("{clear} of {}", gone.len());
                let want = vol(&b) + gone.len() as f64 * CORNER * 10.0;
                holds(&b, gone, want, cut, &why);
                let made = del(&b, gone).unwrap();
                let whole = (whole_arcs(&b, &at), whole_arcs(&made, &at));
                assert_eq!(whole, (4, 4 - gone.len()), "{why}");
                let (step, left) = with_cx(|cx| delete_as_step(&b, gone, cx)).unwrap();
                let told = with_cx(|cx| left.hold(&step.body, &Changes::default(), cx));
                let past = |e: &LocalError| {
                    matches!(
                        e,
                        LocalError::Refused(LocalRefusal::Delete(
                            DeleteRefusal::PastOutline { .. }
                        ))
                    )
                };
                assert!(told.as_ref().is_err_and(past), "{why}: {told:?}");
            }
        }
    }
}

/// The same proved as sampled, and paid for: any less than the whole grant is told as spent, by the deletion
/// that makes the vertex and by the reading a step owes.
#[test]
fn a_corner_on_the_arc_is_read_on_the_grant_in_both_modes() {
    let at = here();
    let plate = slab(1.0, 2.0 + SQRT_2, [0.0, 10.0], &at);
    let b = both(&plate, &slab(0.0, R, [9.0, Z], &at), BooleanOp::Union);
    let gone = &rounds(&b, Z, &at)[..1];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let run = |limit: u64, act: &dyn Fn(&mut Cx<'_>) -> Result<Brep, LocalError>| {
            let (doc, stop) = (doc(), Stop::new());
            let mut scratch = Scratch::new();
            let mut budget = Budget::new(limit);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = cx.metered(&mut budget, |cx| act(cx));
            (out, budget.used())
        };
        let (step, left) = with_cx(|cx| delete_as_step(&b, gone, cx)).unwrap();
        let hold = |cx: &mut Cx<'_>| {
            left.hold(&step.body, &Changes::default(), cx)
                .map(|()| b.clone())
        };
        let (made, full) = run(u64::MAX, &|cx| delete_faces(&b, gone, cx).map(|d| d.body));
        let (made, want) = (made.unwrap(), vol(&b) + CORNER * 10.0);
        assert!((vol(&made) - want).abs() < 1e-9 * want, "{proofs:?}");
        assert_eq!(whole_arcs(&made, &at), 3, "{proofs:?}");
        for limit in (0..full).step_by(7).chain([full - 1]) {
            let short = run(limit, &|cx| delete_faces(&b, gone, cx).map(|d| d.body));
            let e = short.0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
        }
        let (told, full) = run(u64::MAX, &hold);
        assert_eq!(told.unwrap_err().kind(), ErrorKind::Refused);
        for limit in 0..full {
            let e = run(limit, &hold).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
        }
    }
}

/// Two bevels side by side whose corner comes to stand on the arc have no wedge each: refused, in either
/// order. A resolution inside the arc they are built.
#[test]
fn two_bevels_to_a_corner_on_the_arc_are_refused() {
    let at = here();
    let (x, y) = (50.0, 34.0);
    let outline = [
        [0.0, 6.0],
        [2.0, 2.0],
        [6.0, 0.0],
        [x, 0.0],
        [x, y],
        [0.0, y],
    ];
    let post = poly(&outline, [9.0, Z], &at);
    for (clear, fits) in [(1e-5, true), (1e-6, false), (0.0, false), (-1e-4, false)] {
        let r = 2.0 + SQRT_2 - clear / (SQRT_2 - 1.0);
        let b = both(&slab(1.0, r, [0.0, 10.0], &at), &post, BooleanOp::Union);
        let slanted = |f: &Face<'_>| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z();
            n.x.abs().min(n.y.abs()) > 0.1
        };
        let mut bevels: Vec<FaceId> = b.faces().filter(slanted).map(Face::id).collect();
        assert_eq!(bevels.len(), 2);
        for _ in 0..2 {
            if fits {
                holds(&b, &bevels, vol(&b) + 120.0, 0, "bevels");
            } else {
                past_outline(&b, &bevels, &[10.0], &at, "bevels");
            }
            bevels.reverse();
        }
    }
}

/// A flat that touched itself before, an arm's tip on the bar below it with no vertex on the bar, is not
/// laid to a deletion that leaves the tip alone. One more tip run down to the bar is.
#[test]
fn a_touch_the_body_came_with_is_not_laid_to_the_deletion() {
    let first = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
    ];
    let second = [[12.5, 20.0], [14.5, 12.0], [15.5, 12.0], [17.5, 20.0]];
    let rest = [
        [20.0, 20.0],
        [25.0, 10.0],
        [30.0, 20.0],
        [30.0, 26.0],
        [26.0, 30.0],
        [24.0, 30.0],
        [27.9, 25.0],
        [20.0, 30.0],
        [0.0, 30.0],
    ];
    let b = prism(&[&first[..], &second, &rest].concat(), [0.0, 10.0]);
    let between = |on: &dyn Fn(Point3) -> bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| f.uses().all(|u| on(u.start().point())))
            .map(Face::id)
            .collect()
    };
    let bevel = between(&|p| (p.x + p.y - 56.0).abs() < 1e-9);
    let tip = between(&|p| (p.y - 12.0).abs() < 1e-9);
    assert_eq!((bevel.len(), tip.len()), (1, 1));
    let step = |gone: &[FaceId]| {
        with_cx(|cx| {
            let (done, left) = delete_as_step(&b, gone, cx)?;
            left.hold(&done.body, &Changes::default(), cx)
        })
    };
    let made = del(&b, &bevel).unwrap();
    assert!((vol(&made) - vol(&b) - 80.0).abs() < 1e-6);
    step(&bevel).unwrap();
    past_outline(&b, &tip, &[0.0, 10.0], &here(), "tip");
    assert_eq!(step(&tip).unwrap_err().kind(), ErrorKind::Refused);
}
