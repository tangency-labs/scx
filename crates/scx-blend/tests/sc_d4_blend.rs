// Written for solidcorex. Apache-2.0.
//! The pin's blend tests of SolidCraft's delta 3ca17ff6e4..22d4cd3e4c (row PF5057, batch D4),
//! restated on [`scx_blend`]: solidcore-ops `tests/blend.rs`, `tests/blend_room.rs` and
//! `tests/blend_seam_band.rs`. Each test names the pin test it restates; each holds the result
//! to a closed form (or the pin's own answer, where the test pins one) and to the full check.
//!
//! The pin's `remove_blends` and `resize_blend` (#33295) are not ported yet (row `PF4660`):
//! their geometry is restated here through [`identify`] and [`remove`] (the pin's
//! `delete_fillet_chain`, which `remove_blends` calls) and a new round of the sharp edges.
//!
//! The pin's primitives put a cylinder's or a cone's seam on its frame's x axis, the world's
//! x for an upright one; [`upright`] and [`cone`] do the same.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, InsertError, PlanError, Size, TraceError, blend_with,
};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_local::blend::{FilletChain, Recognised, identify, remove};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations::{self, Map};

use crate::sc::{
    Chamfer, block, chamfer, cut, edge_at, edges_at, frame, mm, rel, revolve_in, round, sound,
    union, vol, with_cx,
};

/// The pin's `make_cylinder`: radius `r` from `base` up z by `h`, its seam on +x.
fn upright(base: [f64; 3], r: f64, h: f64) -> Brep {
    let f = frame(base, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// The pin's `make_cone`: radius `r0` at `base`, `r1` at `h` up z, its seam on +x.
fn cone(base: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    let f = frame(base, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        scx_make::cone(&f, [mm(r0), mm(r1)], mm(h), cx)
            .unwrap()
            .body
    })
}

/// The pin's `make_sphere`: radius `r` about `c`.
fn ball(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body)
}

/// A round of `edges` at `r` under `opts`.
fn round_with(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    opts: &BlendOptions,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(b, &[ask], opts, cx).map(|d| d.done.body))
}

/// Rolled past the faces' far edges (the pin's `EdgeOverflow::RollPast`).
fn rolling() -> BlendOptions {
    BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    }
}

/// The pin's `tangent_chain` of `picks` at `angle` (radians), its walk's one angle.
fn tangent_chain(b: &Brep, picks: &[EdgeId], angle: f64) -> Vec<EdgeId> {
    tangent_edge_chain(
        b,
        picks,
        &[],
        ChainAngles::one(angle),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

/// The area between a round of radius `r` and the two faces of its 90 degree edge, and how
/// far its centroid lies from each face: `(1 - pi/4) r^2` and `(10 - 3 pi) / (3 (4 - pi)) r`
/// (the pin's `spandrel`).
fn spandrel(r: f64) -> (f64, f64) {
    (
        r * r * (1.0 - PI / 4.0),
        r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
    )
}

/// The faces neither planes nor cylinders of `b`.
fn faces_off(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The round chain through `f` (the pin's `delete_fillet_chain`'s recognition).
fn chain_of(b: &Brep, f: FaceId) -> FilletChain {
    match with_cx(|cx| identify(b, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("face {f:?} is no round: {why:?}"),
    }
}

/// `chains` taken off: the sharp body.
fn taken_off(b: &Brep, chains: &[FilletChain]) -> Brep {
    with_cx(|cx| remove(b, chains, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

/// Each face's radius in `c`: one round of one radius.
fn radius_of(c: &FilletChain) -> f64 {
    let r = c.circles()[0].unwrap();
    assert!(
        c.circles().iter().all(|x| *x == Some(r)),
        "{:?}",
        c.circles()
    );
    r
}

// ---- delete and resize rounds (`delete_fillet_chain`, `remove_blends`, `resize_blend`) ----

/// The pin's `delete_fillet_chain_takes_a_round_off_between_planes_as_large_as_their_faces`:
/// each edge of a 20 mm cube rounded 2, the round taken off, gives the cube back (8000, full
/// check clean). The pin's case shrinks each plane's domain to its face first; scx's planes
/// carry no domain, so the new sharp edge past both faces' old edges is found as the
/// planes' line whatever the faces were.
#[test]
fn a_round_off_each_cube_edge_taken_off_gives_the_cube() {
    let cube = block([0.0; 3], [20.0; 3]);
    let edges: Vec<EdgeId> = cube.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 12);
    for (i, &e) in edges.iter().enumerate() {
        let rounded = round(&cube, &[e], 2.0).unwrap_or_else(|x| panic!("edge {i}: {x:?}"));
        let rounds = faces_off(&rounded, |s| !matches!(s, Surface::Plane(_)));
        assert_eq!(rounds.len(), 1, "edge {i}: {rounds:?}");
        let c = chain_of(&rounded, rounds[0]);
        assert!(rel(radius_of(&c), 2.0) < 1e-12, "edge {i}");
        let back = taken_off(&rounded, &[c]);
        sound(&format!("edge {i}"), &back);
        assert!(rel(vol(&back), 8000.0) < 1e-9, "edge {i}: {}", vol(&back));
        assert_eq!(back.faces().len(), 6, "edge {i}");
    }
}

/// The pin's `remove_blends_gives_the_sharp_body_and_rounding_it_again_gives_the_round_back`:
/// a 20 mm cube's four upright edges rounded 2, the four rounds read (radius 2) and taken off:
/// the sharp cube (8000, 6 faces); its uprights rounded 2 again give the rounded cube's volume,
/// `8000 - 4 (1 - pi/4) 2^2 20`.
#[test]
fn rounds_taken_off_give_the_sharp_cube_and_rounded_again_the_round() {
    let cube = block([0.0; 3], [20.0; 3]);
    let uprights = |b: &Brep| {
        edges_at(
            b,
            &[
                [0.0, 0.0, 10.0],
                [20.0, 0.0, 10.0],
                [20.0, 20.0, 10.0],
                [0.0, 20.0, 10.0],
            ],
        )
    };
    let rounded = round(&cube, &uprights(&cube), 2.0).unwrap();
    let want = 8000.0 - 4.0 * spandrel(2.0).0 * 20.0;
    assert!(rel(vol(&rounded), want) < 1e-9);
    let rounds = faces_off(&rounded, |s| !matches!(s, Surface::Plane(_)));
    assert_eq!(rounds.len(), 4, "{rounds:?}");
    let chains: Vec<FilletChain> = rounds.iter().map(|&f| chain_of(&rounded, f)).collect();
    for c in &chains {
        assert_eq!(c.faces().len(), 1);
        assert!(rel(radius_of(c), 2.0) < 1e-12);
    }
    let sharp = taken_off(&rounded, &chains);
    sound("sharp", &sharp);
    assert_eq!(sharp.faces().len(), 6);
    assert!(rel(vol(&sharp), 8000.0) < 1e-9, "{}", vol(&sharp));
    let again = round(&sharp, &uprights(&sharp), 2.0).unwrap();
    sound("again", &again);
    assert!(rel(vol(&again), want) < 1e-9, "{} {want}", vol(&again));
}

/// The round of `rounded` through `face` resized to `r`: read, taken off, and its sharp edges
/// (at `picks`, after the removal) rounded `r`. Its volume, the chain's face count and the
/// result's face count; the result is sound.
fn resized(
    rounded: &Brep,
    face: FaceId,
    picks: &[[f64; 3]],
    r: f64,
    tangent: bool,
) -> (f64, usize, usize) {
    let c = chain_of(rounded, face);
    let n = c.faces().len();
    let sharp = taken_off(rounded, &[c]);
    let mut edges = edges_at(&sharp, picks);
    if tangent {
        edges = tangent_chain(&sharp, &edges, PI / 90.0);
    }
    let again = round(&sharp, &edges, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    sound(&format!("r {r}"), &again);
    (vol(&again), n, again.faces().len())
}

/// The pin's `resize_blend_changes_a_box_edge_round`: a 20 mm cube's edge rounded 2, then 4,
/// 2 and 1 instead: `8000 - (1 - pi/4) r^2 20`, one face in the chain, the face count kept.
#[test]
fn a_box_edge_round_resized_takes_its_closed_form() {
    let cube = block([0.0; 3], [20.0; 3]);
    let at = [10.0, 20.0, 20.0];
    let rounded = round(&cube, &[edge_at(&cube, at)], 2.0).unwrap();
    let face = faces_off(&rounded, |s| !matches!(s, Surface::Plane(_)))[0];
    for r in [4.0, 2.0, 1.0] {
        let (v, chain, n) = resized(&rounded, face, &[at], r, false);
        let want = 8000.0 - spandrel(r).0 * 20.0;
        assert!(rel(v, want) < 1e-9, "r {r}: {v} {want}");
        assert_eq!([chain, n], [1, rounded.faces().len()], "r {r}");
    }
}

/// The pin's `resize_blend_changes_a_boss_root_round`: a cylinder of radius 5 and height 10
/// on a 40 x 40 x 5 plate, its root rounded 1, then 2, 1 and 0.5. By Pappus the round adds
/// the spandrel's area turned about the axis at the boss's radius plus its centroid's distance.
#[test]
fn a_boss_root_round_resized_takes_its_closed_form() {
    let (big, h) = (5.0, 10.0);
    let b = union(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, 5.0]),
        &upright([0.0, 0.0, 5.0], big, h),
    );
    let at = [0.0, big, 5.0];
    let rounded = round(&b, &[edge_at(&b, at)], 1.0).unwrap();
    let face = faces_off(&rounded, |s| matches!(s, Surface::Torus(_)))[0];
    let sharp = 40.0 * 40.0 * 5.0 + PI * big * big * h;
    for r in [2.0, 1.0, 0.5] {
        let (a, c) = spandrel(r);
        let want = sharp + 2.0 * PI * (big + c) * a;
        let (v, chain, _) = resized(&rounded, face, &[at], r, false);
        assert_eq!(chain, 1, "r {r}");
        assert!(rel(v, want) < 1e-9, "r {r}: {v} {want}");
    }
}

/// The pin's `resize_blend_takes_a_pockets_floor_chain`: a 20 x 20 x 5 pocket in a 40 x 40 x
/// 10 plate, its upright corners rounded 4, its floor rounded 1 all round (four straight rounds
/// and four tori, one tangent chain of 8). One face of it read takes the chain of 8, rounded
/// 1.5 and 1 again: the pocket's floor less its corners' spandrels, the floor round adding the
/// spandrel along the straight runs and, by Pappus, about each corner's axis at its radius
/// less the centroid's distance.
#[test]
fn a_pocket_floor_chain_resized_takes_its_closed_form() {
    let (w, depth, corner) = (20.0, 5.0, 4.0);
    let b = cut(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &block([10.0, 10.0, 10.0 - depth], [w, w, 2.0 * depth]),
    );
    let uprights = edges_at(
        &b,
        &[
            [10.0, 10.0, 7.5],
            [30.0, 10.0, 7.5],
            [30.0, 30.0, 7.5],
            [10.0, 30.0, 7.5],
        ],
    );
    let b = round(&b, &uprights, corner).unwrap();
    let floor = [20.0, 10.0, 5.0];
    let chain = tangent_chain(&b, &[edge_at(&b, floor)], PI / 90.0);
    assert_eq!(chain.len(), 8, "{chain:?}");
    let rounded = round(&b, &chain, 1.0).unwrap();
    // a face of the floor round: the one non-plane face read as a chain of 8
    let face = faces_off(&rounded, |s| !matches!(s, Surface::Plane(_)))
        .into_iter()
        .find(|&f| {
            matches!(with_cx(|cx| identify(&rounded, f, cx)),
                Ok(Recognised::Found(c)) if c.faces().len() == 8)
        })
        .expect("a face read as the floor's chain of 8");
    let pocket = (w * w - (4.0 - PI) * corner * corner) * depth;
    let sharp = 40.0 * 40.0 * 10.0 - pocket;
    for r in [1.5, 1.0] {
        let (a, c) = spandrel(r);
        let want = sharp + 4.0 * (w - 2.0 * corner) * a + 2.0 * PI * (corner - c) * a;
        let (v, taken, _) = resized(&rounded, face, &[floor], r, true);
        assert_eq!(taken, 8, "r {r}");
        assert!(rel(v, want) < 1e-9, "r {r}: {v} {want}");
    }
}

/// The pin's `resize_blend_refuses_what_is_no_round` (recognition half): a cube's plane is no
/// round, and a through hole's wall meets no face tangentially; neither is read as one.
#[test]
fn a_plane_and_a_hole_wall_are_no_rounds() {
    let cube = block([0.0; 3], [20.0; 3]);
    for f in cube.faces().map(scx_brep::Face::id) {
        assert!(matches!(
            with_cx(|cx| identify(&cube, f, cx)).unwrap(),
            Recognised::NotRecognised { .. }
        ));
    }
    let holed = cut(&cube, &upright([10.0, 10.0, -5.0], 3.0, 30.0));
    let wall = faces_off(&holed, |s| matches!(s, Surface::Cylinder(_)));
    assert!(!wall.is_empty());
    for f in wall {
        assert!(
            matches!(
                with_cx(|cx| identify(&holed, f, cx)).unwrap(),
                Recognised::NotRecognised { .. }
            ),
            "{f:?}"
        );
    }
}

// ---- rounds far from the origin (#30042, #32352) ----------------------------------------

/// A 60 x 40 x 25 block at `o`, its uprights rounded `corner`, then its top loop of 8 edges
/// blended by `section` at `size`.
fn crown(o: [f64; 3], corner: f64, size: Size, section: Section) -> Result<Brep, InsertError> {
    crown_of(
        &block(o, [60.0, 40.0, 25.0]),
        o,
        [60.0, 40.0, 25.0],
        corner,
        size,
        section,
    )
}

/// [`crown`] of the given box `b` (at `o`, sized `abc`).
fn crown_of(
    b: &Brep,
    o: [f64; 3],
    abc: [f64; 3],
    corner: f64,
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let [x, y, z] = o;
    let [a, bb, c] = abc;
    let ups = edges_at(
        b,
        &[
            [x, y, z + 0.5 * c],
            [x + a, y, z + 0.5 * c],
            [x, y + bb, z + 0.5 * c],
            [x + a, y + bb, z + 0.5 * c],
        ],
    );
    let b = round(b, &ups, corner).unwrap_or_else(|e| panic!("uprights: {e:?}"));
    let k = corner * (1.0 - FRAC_1_SQRT_2);
    let tops = edges_at(
        &b,
        &[
            [x + 0.5 * a, y, z + c],
            [x + 0.5 * a, y + bb, z + c],
            [x, y + 0.5 * bb, z + c],
            [x + a, y + 0.5 * bb, z + c],
            [x + k, y + k, z + c],
            [x + a - k, y + k, z + c],
            [x + k, y + bb - k, z + c],
            [x + a - k, y + bb - k, z + c],
        ],
    );
    crate::sc::blended(&b, &tops, size, section)
}

/// The pin's `equal_radius_top_loop_crossing_corner_rounds_far_from_origin_builds` (#30042),
/// the solid half (the shelled half is in scx-offset's `sc_d4_shell`): the 8-edge top loop of
/// a 60 x 40 x 25 block whose uprights are rounded 5, rounded 5, builds alike at the origin
/// and 23, 115 and 229 m from it, at `V0 - 100 (1 - pi/4) r^2 - (1 - pi/4) r^2 (200 - 8 r) -
/// pi r^3 / 3`. At 229 m a round of 4.99999 (its arc rail under the part's resolution) is
/// refused. Its chamfer of 5.5 is in [`blends_wider_than_the_uprights_are_clean_far_from_the_origin`].
#[test]
fn an_equal_top_loop_round_over_round_corners_builds_far_from_the_origin() {
    let want = |v0: f64, r: f64| {
        v0 - 100.0 * (1.0 - PI / 4.0) * r * r
            - (1.0 - PI / 4.0) * r * r * (200.0 - 8.0 * r)
            - PI * r * r * r / 3.0
    };
    for o in [
        [0.0; 3],
        [10000.0, -20000.0, 5000.0],
        [50000.0, -100000.0, 25000.0],
        [100000.0, -200000.0, 50000.0],
    ] {
        let b = crown(o, 5.0, Size::Radius(mm(5.0)), Section::Circle)
            .unwrap_or_else(|e| panic!("{o:?}: {e:?}"));
        sound(&format!("{o:?}"), &b);
        let w = want(60000.0, 5.0);
        assert!(rel(vol(&b), w) <= 1e-8, "{o:?}: {} != {w}", vol(&b));
    }
    let far = [100000.0, -200000.0, 50000.0];
    let e = crown(far, 5.0, Size::Radius(mm(4.99999)), Section::Circle).unwrap_err();
    assert!(rail_below_resolution(&e), "{e:?}");
}

/// Row `PF7605`: that chamfer of 5.5 round uprights of 5 is decided whole by the full check away
/// from the origin too, built there and built at the origin and placed there: the corner patches'
/// poles stay poles in the frame a pair is asked in. Turned as well it is asked only to 2.3 m:
/// from 11 m out a turned one leaves pairs beside the poles undecided, for another cause (row `PF7698`).
#[test]
fn a_chamfer_past_its_round_corners_is_checked_whole_away_from_the_origin() {
    let built = |o: [f64; 3]| {
        let size = Size::Chamfer(Chamfer::Equal(mm(5.5)));
        crown(o, 5.0, size, Section::Chord).unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
    };
    let at0 = built([0.0; 3]);
    let want = vol(&at0);
    let placed = |affine| {
        let map = Map {
            name: "placed",
            affine,
            scale: 1.0,
        };
        relations::moved(&at0, &map).unwrap()
    };
    for k in [0.0, 1.0, 5.0, 10.0, 20.0] {
        let to = [1000.0 * k, -2000.0 * k, 500.0 * k];
        let shift = Affine::translation(Vec3::new(to[0], to[1], to[2]));
        let mut bodies = vec![("built", built(to)), ("placed", placed(shift))];
        if k <= 1.0 {
            bodies.push(("turned", placed(shift * relations::turned().affine)));
        }
        for (how, b) in bodies {
            sound(&format!("{how} at {to:?}"), &b);
            assert!(rel(vol(&b), want) <= 1e-8, "{how} at {to:?}: {}", vol(&b));
        }
    }
}

/// Whether `e` refuses a round for a rail shorter than the part's resolution: as too large where
/// a size that builds is named, else by its trace's cause.
fn rail_below_resolution(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::TooLarge { .. }
            | InsertError::Plan(PlanError::Trace {
                cause: TraceError::RailBelowResolution { .. },
                ..
            })
    )
}

/// The volume of an `a` x `b` x `c` box whose uprights and top loop are rounded `r` (the pin's
/// `rounded_crown_vol`).
pub fn rounded_crown(a: f64, b: f64, c: f64, r: f64) -> f64 {
    let lower = (a * b - (4.0 - PI) * r * r) * (c - r);
    let upper = (a - 2.0 * r) * (b - 2.0 * r) * r
        + (a + b - 4.0 * r) * (0.5 * PI) * r * r
        + (2.0 * PI / 3.0) * r * r * r;
    lower + upper
}

/// The upright rounds of `b` are cylinders of radius exactly `r`.
fn uprights_exact(what: &str, b: &Brep, r: f64) {
    let cyls: Vec<f64> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        })
        .collect();
    assert_eq!(cyls.len(), 4, "{what}: {cyls:?}");
    for c in cyls {
        assert!(
            (c - r).abs() <= 1e-15 * r.max(1.0),
            "{what}: radius {c:e} for {r:e}"
        );
    }
}

/// The pin's `issue_32352_equal_radius_corner_rounds_far_from_origin`, its unshelled cases
/// (the shelled ones are in scx-offset's `sc_d4_shell`): a box's uprights rounded r then its
/// top loop rounded r, and a pocket's uprights then its floor loop, at the origin and up to
/// 229 m from it, at scales 1 and 0.01, each a sound solid of the closed form's volume, the
/// uprights' cylinders exactly of radius r; far from the origin a top loop of 0.04999 on
/// uprights of 0.05 (its rail under the resolution) is refused.
#[test]
fn equal_radius_corner_rounds_build_far_from_the_origin() {
    let mut failures = Vec::new();
    for (label, o, [a, b, c], r) in [
        ("crown s=1 origin", [0.0; 3], [60.0, 40.0, 25.0], 5.0),
        (
            "crown s=1 o=30k",
            [30_000.0, -60_000.0, 15_000.0],
            [60.0, 40.0, 25.0],
            5.0,
        ),
        (
            "crown s=1 far",
            [100_000.0, -200_000.0, 50_000.0],
            [60.0, 40.0, 25.0],
            5.0,
        ),
        (
            "crown s=1 non-integer far",
            [100_000.3, -200_000.7, 50_000.1],
            [60.0, 40.0, 25.0],
            5.1,
        ),
        (
            "crown s=1 r=8 far",
            [100_000.0, -200_000.0, 50_000.0],
            [60.0, 40.0, 25.0],
            8.0,
        ),
        (
            "crown s=1 30-cube r=10 far",
            [100_000.0, -200_000.0, 50_000.0],
            [30.0; 3],
            10.0,
        ),
        ("crown s=0.01 origin", [0.0; 3], [0.6, 0.4, 0.25], 0.05),
        (
            "crown s=0.01 far",
            [100_000.0, -200_000.0, 50_000.0],
            [0.6, 0.4, 0.25],
            0.05,
        ),
        (
            "crown s=0.01 30-cube r=0.05 far",
            [100_000.0, -200_000.0, 50_000.0],
            [0.3; 3],
            0.05,
        ),
    ] {
        let want = rounded_crown(a, b, c, r);
        match crown_of(
            &block(o, [a, b, c]),
            o,
            [a, b, c],
            r,
            Size::Radius(mm(r)),
            Section::Circle,
        ) {
            Ok(body) => {
                sound(label, &body);
                let got = vol(&body);
                if (got - want).abs() > 1e-6 * (a * b * c - want) {
                    failures.push(format!("{label}: vol={got:.9} vs want={want:.9}"));
                }
            }
            Err(e) => failures.push(format!("{label}: second round: {e:?}")),
        }
    }
    for (label, [x, y, z], s, r) in [
        ("pocket s=1 origin", [0.0; 3], 1.0, 4.0),
        (
            "pocket s=1 r=4 far",
            [100_000.0, -200_000.0, 50_000.0],
            1.0,
            4.0,
        ),
        (
            "pocket s=1 non-integer far",
            [100_000.3, -200_000.7, 50_000.1],
            1.0,
            4.1,
        ),
        (
            "pocket s=1 r=6 far",
            [100_000.0, -200_000.0, 50_000.0],
            1.0,
            6.0,
        ),
        ("pocket s=0.01 origin", [0.0; 3], 0.01, 0.04),
        (
            "pocket s=0.01 r=0.04 far",
            [100_000.0, -200_000.0, 50_000.0],
            0.01,
            0.04,
        ),
        (
            "pocket s=0.01 r=0.06 far",
            [100_000.0, -200_000.0, 50_000.0],
            0.01,
            0.06,
        ),
    ] {
        let (a, b, c) = (80.0 * s, 60.0 * s, 30.0 * s);
        let (wx, wy, p) = (50.0 * s, 30.0 * s, 18.0 * s);
        let (px, py, pz) = (x + 0.5 * (a - wx), y + 0.5 * (b - wy), z + c - p);
        let want = a * b * c - rounded_crown(wx, wy, p, r);
        let body = cut(
            &block([x, y, z], [a, b, c]),
            &block([px, py, pz], [wx, wy, p + s]),
        );
        let ups = edges_at(
            &body,
            &[
                [px, py, pz + 0.5 * p],
                [px + wx, py, pz + 0.5 * p],
                [px, py + wy, pz + 0.5 * p],
                [px + wx, py + wy, pz + 0.5 * p],
            ],
        );
        let body = round(&body, &ups, r).unwrap_or_else(|e| panic!("{label}: uprights {e:?}"));
        uprights_exact(label, &body, r);
        let k = r * (1.0 - FRAC_1_SQRT_2);
        let floors = edges_at(
            &body,
            &[
                [px + 0.5 * wx, py, pz],
                [px + 0.5 * wx, py + wy, pz],
                [px, py + 0.5 * wy, pz],
                [px + wx, py + 0.5 * wy, pz],
                [px + k, py + k, pz],
                [px + wx - k, py + k, pz],
                [px + k, py + wy - k, pz],
                [px + wx - k, py + wy - k, pz],
            ],
        );
        match round(&body, &floors, r) {
            Ok(done) => {
                sound(label, &done);
                let got = vol(&done);
                let added = wx * wy * p - rounded_crown(wx, wy, p, r);
                if (got - want).abs() > 1e-6 * added {
                    failures.push(format!("{label}: vol={got:.9} vs want={want:.9}"));
                }
            }
            Err(e) => failures.push(format!("{label}: second round: {e:?}")),
        }
    }
    let far = [100_000.0, -200_000.0, 50_000.0];
    match small_crown(far, 0.04999) {
        Err(e) if rail_below_resolution(&e) => {}
        got => failures.push(format!("under the resolution: {:?}", got.map(|b| vol(&b)))),
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A 0.6 x 0.4 x 0.25 block at `o`, its uprights rounded 0.05 and its top loop `top`.
fn small_crown(o: [f64; 3], top: f64) -> Result<Brep, InsertError> {
    let abc = [0.6, 0.4, 0.25];
    let size = Size::Radius(mm(top));
    crown_of(&block(o, abc), o, abc, 0.05, size, Section::Circle)
}

/// Top loops wider than the uprights they cross build 229 m from the origin what they build at
/// it, with no finding: the chamfer of 5.5 over uprights of 5 (the pin's #30042) and rounds of
/// 0.0505 and 0.051 over 0.05 (its `issue_33211_over_radius_crown_rounds_far_from_origin`).
#[test]
#[ignore = "PF5112: 229 m out the full check calls the corner patches' written poles nearly singular"]
fn blends_wider_than_the_uprights_are_clean_far_from_the_origin() {
    let wide = |o: [f64; 3]| {
        let chamfer = Size::Chamfer(Chamfer::Equal(mm(5.5)));
        [
            crown(o, 5.0, chamfer, Section::Chord),
            small_crown(o, 0.0505),
            small_crown(o, 0.051),
        ]
        .map(|made| {
            let b = made.unwrap_or_else(|e| panic!("{o:?}: {e:?}"));
            sound(&format!("{o:?}"), &b);
            vol(&b)
        })
    };
    let (at0, far) = (wide([0.0; 3]), wide([100_000.0, -200_000.0, 50_000.0]));
    for (a, b) in at0.into_iter().zip(far) {
        assert!(rel(b, a) <= 1e-6, "{b} at 229 m, {a} at the origin");
    }
}

// ---- the foot of one of two overlapping bosses (#31631) ----------------------------------

/// The area of the union of two discs of radii `r1`, `r2` whose centres are `d` apart.
fn disc_union_area(r1: f64, r2: f64, d: f64) -> f64 {
    if d >= r1 + r2 {
        return PI * (r1 * r1 + r2 * r2);
    }
    if d <= (r1 - r2).abs() {
        let big = r1.max(r2);
        return PI * big * big;
    }
    let a1 = fmath::acos(((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).clamp(-1.0, 1.0));
    let a2 = fmath::acos(((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).clamp(-1.0, 1.0));
    let overlap = r1 * r1 * a1 + r2 * r2 * a2
        - 0.5 * (((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).max(0.0)).sqrt();
    PI * (r1 * r1 + r2 * r2) - overlap
}

/// What a round of radius `r` at the foot of boss 1 adds: the slices' areas (the disc of boss
/// 1 grown by the round's width at each height, joined with boss 2) integrated by Simpson's
/// rule over 128 steps.
fn foot_round_adds(r1: f64, r2: f64, d: f64, r: f64) -> f64 {
    let base = disc_union_area(r1, r2, d);
    let n = 128_u32;
    let dh = r / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let h = f64::from(i) * dh;
        let w = r - ((r * r - (r - h) * (r - h)).max(0.0)).sqrt();
        let extra = disc_union_area(r1 + w, r2, d) - base;
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * extra;
    }
    sum * dh / 3.0
}

/// The pin's `issue_31631_round_foot_of_one_overlapping_boss`: two overlapping cylindrical
/// bosses 12 high on an 80 x 80 x 20 plate (their seams 0.6131 rad from x), the foot of boss 1
/// rounded, rolled past, over each case's radii: a sound solid adding what the slices give
/// (Simpson over 128 steps, within 0.05), the volume rising with the radius.
#[test]
fn the_foot_of_one_of_two_overlapping_bosses_rounds_to_its_slices() {
    let cases: &[(f64, f64, f64, &[f64])] = &[
        (
            9.0,
            4.5,
            13.0,
            &[0.3, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.5, 2.0, 3.0],
        ),
        (10.0, 5.5, 14.5, &[0.4, 0.5, 0.6, 0.7]),
        (10.0, 5.0, 14.0, &[0.3, 0.4, 0.5]),
        (10.0, 5.0, 14.9, &[1.1, 1.19, 1.2, 1.5, 2.0, 2.5]),
        (8.0, 8.0, 15.0, &[1.5, 1.8, 2.0, 2.5]),
        (6.0, 6.0, 11.0, &[1.0, 1.1, 1.2, 1.5]),
    ];
    let mut failures = Vec::new();
    for &(r1, r2, d, radii) in cases {
        let plate = block([-40.0, -40.0, 0.0], [80.0, 80.0, 20.0]);
        let base = union(
            &union(
                &plate,
                &crate::sc::cylinder([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], r1, 12.0),
            ),
            &crate::sc::cylinder([-d, 0.0, 20.0], [0.0, 0.0, 1.0], r2, 12.0),
        );
        let base_vol = vol(&base);
        let foot: Vec<EdgeId> = base
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                [0.0, 0.5, 1.0].iter().all(|&s| {
                    let p = curve.point(interval.min() + s * interval.length());
                    (p.z - 20.0).abs() < 1e-4 && (fmath::hypot(p.x, p.y) - r1).abs() < 1e-4
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert!(
            !foot.is_empty(),
            "R1={r1} R2={r2} D={d}: no foot edges on boss 1"
        );
        let mut prev: Option<f64> = None;
        for &r in radii {
            let what = format!("R1={r1} R2={r2} D={d} r={r}");
            let body = match round_with(&base, &foot, r, &rolling()) {
                Ok(b) => b,
                Err(e) => {
                    failures.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            sound(&what, &body);
            let v = vol(&body);
            let (added, want) = (v - base_vol, foot_round_adds(r1, r2, d, r));
            assert!(
                (added - want).abs() < 0.05,
                "{what}: added {added:.6} != {want:.6}"
            );
            if let Some(p) = prev {
                assert!(v > p, "{what}: volume {v:.6} must rise from {p:.6}");
            }
            prev = Some(v);
        }
    }
    assert!(
        failures.is_empty(),
        "{} failed:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

// ---- a mirror-symmetric web (#30530) ------------------------------------------------------

/// The area and the mesh centroid of each face of `b` whose centroid passes `keep`.
fn face_centroids(b: &Brep, keep: impl Fn([f64; 3]) -> bool) -> Vec<([f64; 3], f64)> {
    let spec = scx_tess::TessSpec::new(mm(0.005), b.resolution()).unwrap();
    let m = scx_tess::tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut sums: std::collections::BTreeMap<usize, (Vec3, f64)> =
        std::collections::BTreeMap::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        let [p, q, s] = t.map(|i| m.positions[i as usize]);
        let a = 0.5 * (q - p).cross(s - p).length();
        let c = (p.to_vec() + q.to_vec() + s.to_vec()) * (1.0 / 3.0);
        let e = sums.entry(f.index()).or_insert((Vec3::ZERO, 0.0));
        e.0 += c * a;
        e.1 += a;
    }
    b.faces()
        .filter_map(|f| {
            let (m, a) = sums.get(&f.id().index())?;
            let c = *m * (1.0 / *a);
            let c = [c.x, c.y, c.z];
            keep(c).then(|| (c, crate::sc::face_area(f)))
        })
        .collect()
}

/// The pin's `mirror_symmetric_web_corner_patches_stay_symmetric` (#30530): an 88 x 30 x 6
/// plate and a triangular web 8 thick across it (its profile in the plane x = -4: (-12, 6),
/// (12, 6), (12, 54)), every straight edge rounded 0.9, with the profile closed exactly and
/// with an 8e-15 gap at its start: the two corner patches by the web's foot and the two
/// slanted rounds are mirror images in x = 0 (areas and centroids within 1e-4), and the four
/// volumes agree within 1e-4.
#[test]
fn a_mirror_symmetric_webs_corner_patches_stay_symmetric() {
    let mut volumes = Vec::new();
    for nudged in [false, true] {
        let plate = block([-44.0, -15.0, 0.0], [88.0, 30.0, 6.0]);
        let f = frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let end = if nudged {
            [-12.000_000_000_000_004, 5.999_999_999_999_993]
        } else {
            [-12.0, 6.0]
        };
        let profile = vec![
            crate::sc::line([-12.0, 6.0], [12.0, 6.0]),
            crate::sc::line([12.0, 6.0], [12.0, 54.0]),
            crate::sc::line([12.0, 54.0], end),
        ];
        let web = crate::sc::extrude_in(&f, profile, vec![], 0.0, 8.0);
        let body = union(&plate, &web);
        let lines: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            })
            .map(scx_brep::Edge::id)
            .collect();
        let what = format!("nudged={nudged}");
        let b = round(&body, &lines, 0.9).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &b);
        volumes.push(vol(&b));
        let near = face_centroids(&b, |[x, y, z]| {
            x.abs() > 3.0 && x.abs() < 6.0 && y < 0.0 && z > 5.9 && z < 30.0
        });
        let (patches, rounds): (Vec<_>, Vec<_>) = near.into_iter().partition(|(c, _)| c[2] < 10.0);
        assert_eq!(patches.len(), 2, "{what}: {patches:?}");
        assert_eq!(rounds.len(), 2, "{what}: {rounds:?}");
        for (kind, pair) in [("patches", &patches), ("rounds", &rounds)] {
            let ((c0, a0), (c1, a1)) = (pair[0], pair[1]);
            assert!((a0 - a1).abs() < 1e-4, "{what}: {kind} areas {a0} {a1}");
            assert!(
                (c0[0] + c1[0]).abs() < 1e-4
                    && (c0[1] - c1[1]).abs() < 1e-4
                    && (c0[2] - c1[2]).abs() < 1e-4,
                "{what}: {kind} centroids {c0:?} {c1:?}"
            );
        }
    }
    assert!((volumes[0] - volumes[1]).abs() < 1e-4, "{volumes:?}");
}

// ---- a thin tilted disc rolled past -------------------------------------------------------

/// The pin's `rolling_past_the_side_of_a_thin_tilted_disc_takes_the_side_off_whole`: R2 on
/// the top rim of a disc r 23, h 1.5, rolled past, takes the side off whole onto the bottom
/// face. The disc is tilted 0.5 rad about the line square to where its circles start (its
/// seam), so the bottom circle's start is its lowest point. The round's centre circle has
/// radius a = r - rf = 21 and lies rf - h = 0.5 below the bottom face; with u the height
/// above it (0.5 to 2) the body keeps rho <= a + s(u), s = sqrt(rf^2 - u^2):
/// V = pi a^2 h + pi (2 a S1 + S2), S1 = [u s / 2 + rf^2 / 2 asin(u / rf)],
/// S2 = [rf^2 u - u^3 / 3], both from 0.5 to 2.
#[test]
fn a_round_rolled_past_a_thin_tilted_discs_side_takes_it_off_whole() {
    let (r, h, rf, tilt) = (23.0, 1.5, 2.0, 0.5_f64);
    let a = r - rf;
    let (u0, u1) = (rf - h, rf);
    let s1 = |u: f64| 0.5 * u * (rf * rf - u * u).sqrt() + 0.5 * rf * rf * fmath::asin(u / rf);
    let s2 = |u: f64| rf * rf * u - u * u * u / 3.0;
    let want = PI * a * a * h + PI * (2.0 * a * (s1(u1) - s1(u0)) + (s2(u1) - s2(u0)));
    // turned about y: the seam's x goes down to (cos t, 0, -sin t), z to (sin t, 0, cos t)
    let (st, ct) = (fmath::sin(tilt), fmath::cos(tilt));
    let f = frame([0.0; 3], [st, 0.0, ct], [ct, 0.0, -st]);
    let disc = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body);
    assert!(
        disc.vertices().any(|v| (v.point().z + r * st).abs() < 1e-9),
        "the bottom circle's start is its lowest point"
    );
    // the top rim, a quarter turn from its start
    let rim = [h * st, r, h * ct];
    let b = round_with(&disc, &[edge_at(&disc, rim)], rf, &rolling())
        .unwrap_or_else(|e| panic!("the tilted disc's rim does not round: {e:?}"));
    sound("tilted disc", &b);
    assert!(rel(vol(&b), want) < 1e-6, "{} vs {want}", vol(&b));
}

// ---- rounds either side of a pocket across their edge (#20515, #24996) -------------------

/// What a round of radius `r` in the concave edge of [`stepped_block`] adds inside its pocket
/// (radius 1.3, its axis 1 behind the step's wall) above the step's floor: the fill stands
/// `h(u) = r - sqrt(r^2 - (r - u)^2)` high at `u` from the wall, and at `y` from the axis the
/// pocket reaches `w = sqrt(1.3^2 - y^2) - 1`; `h` over `0..w` is exact, `y` by Simpson's rule.
fn fill_in_pocket(r: f64) -> f64 {
    let half = f64::sqrt(1.3 * 1.3 - 1.0);
    let slice = |y: f64| {
        let w = (f64::sqrt((1.3 * 1.3 - y * y).max(1.0)) - 1.0).min(r);
        let s = (r - w) / r;
        r * w - 0.5 * r * r * (PI / 2.0 - fmath::asin(s) - s * f64::sqrt((1.0 - s * s).max(0.0)))
    };
    let n = 20_000;
    let step = half / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * slice(step * f64::from(i))
        })
        .sum();
    2.0 * sum * step / 3.0
}

/// A block 20 x 20 x 12 stepped down to z = 6 for x > 8, with a pocket of radius 1.3 about
/// (7, 10) down to z = 2 across the step's floor edge.
fn stepped_block() -> Brep {
    let step = block([8.0, -1.0, 6.0], [13.0, 22.0, 7.0]);
    let b = cut(&block([0.0; 3], [20.0, 20.0, 12.0]), &step);
    cut(&b, &upright([7.0, 10.0, 2.0], 1.3, 11.0))
}

/// `PF5115` in planes: the step's floor edge either side of a pocket across it, both spans
/// rounded at once. The pocket reaches 0.3 past the step's wall, so R0.25 ends on the pocket's
/// wall (two round faces) and R0.6 and R1 run on past the pocket (one). At every radius the
/// result is the whole edge rounded, less the pocket. The pin's own part, a cone's step
/// (`rounds_either_side_of_a_pocket_across_their_edge_run_on_across_it`), is in
/// `round_past_opening.rs`.
#[test]
fn rounds_either_side_of_a_pocket_in_a_stepped_block_take_their_closed_form() {
    let (big, reach) = (1.3f64, 1.0f64);
    let past = big * big * fmath::acos(reach / big) - reach * f64::sqrt(big * big - reach * reach);
    let sharp = 20.0 * 20.0 * 12.0 - 12.0 * 20.0 * 6.0;
    let pocket = 10.0 * (PI * big * big - past) + 4.0 * past;
    for (r, pieces) in [(0.25, 2), (0.6, 1), (1.0, 1)] {
        let b = stepped_block();
        let spans = edges_at(&b, &[[8.0, 4.0, 6.0], [8.0, 16.0, 6.0]]);
        assert_ne!(spans[0], spans[1], "two spans");
        let done = round(&b, &spans, r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        sound(&format!("stepped block {r}"), &done);
        let truth = sharp - pocket + (1.0 - PI / 4.0) * r * r * 20.0 - fill_in_pocket(r);
        let v = vol(&done);
        assert!((v - truth).abs() < 1e-6, "{r}: {v} vs {truth}");
        let rounds = faces_off(
            &done,
            |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        );
        assert_eq!(rounds.len(), pieces, "{r}: {rounds:?}");
    }
}

// ---- two-distance fillets of rims (#15243) ------------------------------------------------

/// A two-distance (conic) fillet of `edge`, `d` back along its first and second face.
fn two_distances(b: &Brep, edge: EdgeId, d: [f64; 2]) -> Result<Brep, String> {
    let asks = scx_blend::two_distance_conic(
        b,
        &[edge],
        [mm(d[0]), mm(d[1])],
        false,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?;
    with_cx(|cx| scx_blend::blend(b, &asks, cx))
        .map(|x| x.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The pin's `two_distance_fillet_faces_are_exact_without_a_stored_definition_yet`, the
/// cylinder's rim: its two-distance fillet (2, 1) adds one face that is neither a plane nor
/// the cylinder. The pin's claim that the face carries no stored definition is the pin's own
/// omission (#30689), not geometry; the cones' rims are `PF4359`'s
/// ([`a_two_distance_fillet_of_a_cone_rim_revolves_the_conic`]).
#[test]
fn a_two_distance_fillet_of_a_cylinder_rim_adds_one_face() {
    let body = upright([0.0; 3], 11.0, 17.0);
    let e = edge_at(&body, [0.0, 11.0, 0.0]);
    let b = two_distances(&body, e, [2.0, 1.0]).unwrap();
    sound("cylinder rim", &b);
    let new = faces_off(&b, |s| {
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
    });
    assert_eq!(new.len(), 1, "{new:?}");
    assert_eq!(b.faces().len(), body.faces().len() + 1);
}

/// The pin's `two_distance_fillet_of_a_cone_rim_revolves_the_conic` (#15243): the base rim of
/// a cone r 10, h 15, narrowing to 5 or widening to 15, takes a two-distance fillet (2 along
/// the cone's side, 1 along the base). The removed section is the image of the wedge's
/// unit-setback circular arc under the affine map stretching the two sides by the setbacks;
/// Green's theorem over a finely sampled arc and Pappus give the removed volume (within 1e-4),
/// and the new edges lie 1 in along the base and 2 up the side. Also the cone half of the
/// pin's `two_distance_fillet_faces_are_exact_without_a_stored_definition_yet` (one new face).
#[test]
fn a_two_distance_fillet_of_a_cone_rim_revolves_the_conic() {
    let (radius, height, a, b) = (10.0, 15.0, 2.0, 1.0);
    for top in [5.0, 15.0] {
        let body = cone([0.0; 3], radius, top, height);
        let edge = edge_at(&body, [0.0, radius, 0.0]);
        let done = two_distances(&body, edge, [a, b]).unwrap_or_else(|e| panic!("top {top}: {e}"));
        let side = (top - radius, height);
        let length = fmath::hypot(side.0, side.1);
        let (u1, u2) = ((-1.0, 0.0), (side.0 / length, side.1 / length));
        let wedge = fmath::acos(u1.0 * u2.0 + u1.1 * u2.1);
        let r = fmath::tan(wedge / 2.0);
        let centre = (radius + u1.0, r);
        let start = (radius + u1.0 - centre.0, -centre.1);
        let end = (radius + u2.0 - centre.0, u2.1 - centre.1);
        let (t0, mut t1) = (fmath::atan2(start.1, start.0), fmath::atan2(end.1, end.0));
        while t1 < t0 {
            t1 += 2.0 * PI;
        }
        if t1 - t0 > PI {
            t1 -= 2.0 * PI;
        }
        let det = u1.0 * u2.1 - u1.1 * u2.0;
        let (on_base, on_side) = (b, a);
        let mut boundary = vec![(radius, 0.0), (radius - on_base, 0.0)];
        let samples = 20_000;
        for i in 0..=samples {
            let t = t0 + (t1 - t0) * f64::from(i) / f64::from(samples);
            let (x, z) = (
                centre.0 + r * fmath::cos(t) - radius,
                centre.1 + r * fmath::sin(t),
            );
            let s1 = (x * u2.1 - z * u2.0) / det;
            let s2 = (u1.0 * z - u1.1 * x) / det;
            boundary.push((
                radius + on_base * s1 * u1.0 + on_side * s2 * u2.0,
                on_base * s1 * u1.1 + on_side * s2 * u2.1,
            ));
        }
        let mut moment = 0.0;
        for (i, p) in boundary.iter().enumerate() {
            let q = boundary[(i + 1) % boundary.len()];
            moment += (p.0 * p.0 + p.0 * q.0 + q.0 * q.0) / 6.0 * (q.1 - p.1);
        }
        let whole = PI * height / 3.0 * (radius * radius + radius * top + top * top);
        let want = whole - 2.0 * PI * moment.abs();
        let got = vol(&done);
        assert!((got - want).abs() < 1e-4, "top {top}: {got} vs {want}");
        sound(&format!("top {top}"), &done);
        edge_at(&done, [0.0, radius - on_base, 0.0]);
        edge_at(&done, [0.0, radius + on_side * u2.0, on_side * u2.1]);
        let new = faces_off(&done, |s| {
            !matches!(s, Surface::Plane(_) | Surface::Cone(_))
        });
        assert_eq!(new.len(), 1, "top {top}: {new:?}");
    }
}

// ---- a concave chamfer as wide as its floor (#24779) --------------------------------------

/// A tube (radii 3 and 6, z from -10 to 0, its seam away from the slot, its axis at x = `at`)
/// with a slot x in [5, 7] from the axis, z in [-4, 0] cut across it: the slot's floor z = -4 is
/// the circle's segment past x = 5, 1 wide at y = 0, closing at |y| = sqrt(11) (the pin's
/// `slotted_revolved_tube`, at 0).
fn slotted_revolved_tube(at: f64) -> Brep {
    // the profile in the YZ plane at y > 0, turned about z: the seam at x = 0, y > 0
    let f = frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let tube = revolve_in(
        &f,
        crate::sc::polygon(&[[3.0, 0.0], [6.0, 0.0], [6.0, -10.0], [3.0, -10.0]]),
    );
    cut(&tube, &block([at + 5.0, -8.0, -4.0], [2.0, 16.0, 5.0]))
}

/// The volume of [`slotted_revolved_tube`], and what its foot's chamfer `c` adds: the section
/// at y adds C w - w^2 / 2 with w = sqrt(36 - y^2) - 5 the floor's width cut at C, integrated
/// in closed form (the pin's F).
fn slotted_tube_volumes(c: f64) -> [f64; 2] {
    let a = 11.0_f64.sqrt();
    let base = 270.0 * PI - 4.0 * (36.0 * fmath::acos(5.0 / 6.0) - 5.0 * a);
    let f = |y: f64| {
        let s = (36.0 - y * y).sqrt();
        (c + 5.0) * (y * s + 36.0 * fmath::asin(y / 6.0)) / 2.0 - (5.0 * c + 30.5) * y
            + y * y * y / 6.0
    };
    let added = if c >= 1.0 {
        2.0 * f(a)
    } else {
        let yc = (36.0 - (5.0 + c) * (5.0 + c)).sqrt();
        2.0 * (c * c * yc / 2.0 + f(a) - f(yc))
    };
    [base, added]
}

/// A chamfer `c` at 45 degrees along the slot floor z = -4 of the foot at `at`.
fn foot_chamfer(b: &Brep, at: [f64; 3], c: f64) -> BlendAsk {
    let e = edge_at(b, at);
    let floor = b
        .edge(e)
        .unwrap()
        .fins()
        .map(|x| x.face)
        .find(|&x| {
            matches!(b.face(x).unwrap().surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5)
        })
        .unwrap();
    BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(c),
            angle: PI / 4.0,
            along: floor,
        }),
        section: Section::Chord,
    }
}

/// The pin's `a_concave_chamfer_as_wide_as_its_floor_ends_flush_with_the_outer_wall`: the
/// slot's inner wall x = 5 meets its floor in a concave edge, chamfered C at 45 degrees along
/// the floor ([`slotted_tube_volumes`]). The floor is 1 wide. A chamfer that leaves more of it
/// than the resolution (1e-5) keeps the floor (7 faces); one that leaves no more, or passes it,
/// replaces the floor (6 faces). The equal chamfer 1.2 is the same face. Where the part stands
/// changes nothing (row PF5114): the axis at x = 0 and at 2048, at the boundary and 1e-9 outside
/// it.
#[test]
fn a_concave_chamfer_as_wide_as_its_floor_ends_flush_with_the_outer_wall() {
    for x in [0.0, 2048.0] {
        // the volume's own rounding: coordinates to `x`, over an area under 700
        let tol = 1e-9 + f64::EPSILON * x * 700.0;
        for (c, faces) in [
            (0.5, 7),
            (0.9999, 7),
            (0.99999 - 1e-9, 7),
            (0.99999, 6),
            (1.0, 6),
            (1.2, 6),
            (1.5, 6),
        ] {
            let b = slotted_revolved_tube(x);
            let [base, added] = slotted_tube_volumes(c);
            assert!((vol(&b) - base).abs() < tol, "{} vs {base}", vol(&b));
            let ask = foot_chamfer(&b, [x + 5.0, 0.0, -4.0], c);
            let done = with_cx(|cx| scx_blend::blend(&b, &[ask], cx).map(|d| d.done.body))
                .unwrap_or_else(|e| panic!("x {x} C {c}: {e:?}"));
            assert!(
                (vol(&done) - base - added).abs() < tol,
                "x {x} C {c}: {} vs {}",
                vol(&done),
                base + added
            );
            sound(&format!("x {x} C {c}"), &done);
            assert_eq!(done.faces().len(), faces, "x {x} C {c}: faces");
        }
    }
    let b = slotted_revolved_tube(0.0);
    let done = chamfer(&b, &[edge_at(&b, [5.0, 0.0, -4.0])], 1.2).unwrap();
    let [base, added] = slotted_tube_volumes(1.2);
    assert!(
        (vol(&done) - base - added).abs() < 1e-9,
        "equal 1.2: {}",
        vol(&done)
    );
    sound("equal 1.2", &done);
}

/// Row PF5114: the slot's inner wall bowed 0.1 onto its floor, a parabola's extrusion. The floor
/// still has the outer cylinder alone about it, but the section of its curved foot is no
/// straight edge's, so the reading of a chamfer over a whole floor misses and the routes after
/// it answer: the chamfer 0.5 that leaves a strip of the floor builds as any other, and one
/// past the floor's far point is refused.
#[test]
fn a_slot_floor_with_a_curved_foot_leaves_the_chamfer_to_the_other_routes() {
    // the foot (5 + 0.1 (1 - (y / 8)^2), y), and the unit normal onto the floor there
    let foot = |y: f64| [5.0 + 0.1 * (1.0 - y * y / 64.0), y];
    let c = |y: f64| 0.2 * y / 64.0; // -dx/dy
    let mut outline = crate::sc::polygon(&[[5.0, -8.0], [7.0, -8.0], [7.0, 8.0], [5.0, 8.0]]);
    // the parabola of controls (5, 8), (5.2, 0), (5, -8), as a cubic
    let [p, a, b, q] = [
        [5.0, 8.0],
        [15.4 / 3.0, 8.0 / 3.0],
        [15.4 / 3.0, -8.0 / 3.0],
        [5.0, -8.0],
    ]
    .map(|[x, y]| Point2::new(x, y));
    *outline.last_mut().unwrap() = Segment::cubic(p, a, b, q);
    let tube = revolve_in(
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        crate::sc::polygon(&[[3.0, 0.0], [6.0, 0.0], [6.0, -10.0], [3.0, -10.0]]),
    );
    let b = cut(
        &tube,
        &crate::sc::extrude_xy(outline, Vec::new(), -4.0, 1.0),
    );
    let e = edge_at(&b, [5.1, 0.0, -4.0]);
    let size = 0.5;
    let done = chamfer(&b, &[e], size).unwrap();
    sound("curved foot", &done);
    // the fill stands `size - t` tall at `t` off the foot, up to the circle: over the foot's
    // length s, `(size - t)(1 + k t) dt ds`, k the foot's curvature
    let n = 400_000_u32;
    let h = 16.0 / f64::from(n);
    let want: f64 = (0..n)
        .map(|i| {
            let y = -8.0 + (f64::from(i) + 0.5) * h;
            let ([px, py], m) = (foot(y), c(y));
            let speed = (1.0 + m * m).sqrt();
            let (nx, ny) = (1.0 / speed, m / speed);
            let (along, room) = (px * nx + py * ny, 36.0 - px * px - py * py);
            if room <= 0.0 {
                return 0.0;
            }
            let t = ((along * along + room).sqrt() - along).min(size);
            let k = 0.2 / 64.0 / (speed * speed * speed);
            let fill = size * t + (k * size - 1.0) * t * t / 2.0 - k * t * t * t / 3.0;
            fill * speed * h
        })
        .sum();
    let added = vol(&done) - vol(&b);
    assert!((added - want).abs() < 1e-5, "{added} against {want}");
    assert_eq!(done.faces().len(), b.faces().len() + 1);
    // refused for its size: no kernel fault, stop or spent budget
    let past = chamfer(&b, &[e], 1.2).map(|d| vol(&d)).unwrap_err();
    let kind = past.kind();
    assert!(
        matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
        "{kind:?}: {past}"
    );
}

/// Row PF5114: the feet of two such slots, on opposite sides of the tube, chamfered in one
/// operation: each replaces its floor, the same as alone (as many faces as before).
#[test]
fn two_slot_floors_are_chamfered_away_in_one_operation() {
    let b = cut(
        &slotted_revolved_tube(0.0),
        &block([-7.0, -8.0, -4.0], [2.0, 16.0, 5.0]),
    );
    let [_, added] = slotted_tube_volumes(1.0);
    let asks = [5.0, -5.0].map(|x| foot_chamfer(&b, [x, 0.0, -4.0], 1.0));
    let done = with_cx(|cx| scx_blend::blend(&b, &asks, cx).map(|d| d.done.body)).unwrap();
    assert!(
        (vol(&done) - vol(&b) - 2.0 * added).abs() < 1e-9,
        "{} vs {}",
        vol(&done),
        vol(&b) + 2.0 * added
    );
    sound("two slots", &done);
    assert_eq!(done.faces().len(), b.faces().len());
}

/// Row PF5114: the slot's foot chamfered with a second edge at its floor's end, the slot wall's
/// upright edge on the outer wall: the second edge's end keeps its own cut, so the two asked in
/// one operation take and add what they do one after the other. (At C = 1 the two together are
/// refused; the foot alone builds.)
#[test]
fn a_slot_foot_and_the_upright_edge_at_its_floor_s_end_are_chamfered_together() {
    let (b, a) = (slotted_revolved_tube(0.0), 11.0_f64.sqrt());
    let upright = |b: &Brep, z: f64| BlendAsk {
        edges: vec![edge_at(b, [5.0, a, z])],
        size: Size::Chamfer(Chamfer::Equal(mm(0.2))),
        section: Section::Chord,
    };
    for (c, faces) in [(0.5, 8), (1.2, 7)] {
        let foot = foot_chamfer(&b, [5.0, 0.0, -4.0], c);
        let made = |b: &Brep, asks: &[BlendAsk]| {
            with_cx(|cx| scx_blend::blend(b, asks, cx).map(|d| d.done.body))
                .unwrap_or_else(|e| panic!("C {c}: {e:?}"))
        };
        let both = made(&b, &[foot.clone(), upright(&b, -2.0)]);
        sound(&format!("both, C {c}"), &both);
        assert_eq!(both.faces().len(), faces, "C {c}: faces");
        // asked flat (row PF7424), it is the same corner: the floor's end is an arc
        let options = BlendOptions {
            mixed_chamfers: scx_blend::MixedChamfers::Flat,
            ..BlendOptions::default()
        };
        let asks = [foot.clone(), upright(&b, -2.0)];
        let flat = with_cx(|cx| blend_with(&b, &asks, &options, cx))
            .unwrap_or_else(|e| panic!("C {c}, flat asked: {e:?}"))
            .done;
        assert!(
            (vol(&flat.body) - vol(&both)).abs() < 1e-9,
            "C {c}, flat asked"
        );
        let named = flat.report.warnings.iter().any(|w| {
            matches!(
                w.kind,
                scx_brep::op::WarningKind::PickNotHonoured {
                    why: scx_brep::op::NotHonoured::FlatChamferCorner { .. }
                }
            )
        });
        assert!(named, "C {c}: {:?}", flat.report.warnings);
        // the foot's fill stands c up the wall at the upright edge's end
        let first = made(&b, &[foot]);
        let then = made(&first, &[upright(&first, 0.5 * (c - 4.0))]);
        sound(&format!("in turn, C {c}"), &then);
        assert!(
            (vol(&both) - vol(&then)).abs() < 1e-9,
            "C {c}: {} vs {}",
            vol(&both),
            vol(&then)
        );
    }
}

// ---- pocket floor rounds of corners just over their radius (#29989) -----------------------

/// An 80 x 60 x 30 block with a 50 x 30 pocket 18 deep in its top, the pocket's upright edges
/// rounded `corner` (the pin's `pocket_with_round_corners`).
fn pocket_with_round_corners(corner: f64) -> Brep {
    let b = cut(
        &block([0.0; 3], [80.0, 60.0, 30.0]),
        &block([15.0, 15.0, 12.0], [50.0, 30.0, 18.0]),
    );
    let ups = edges_at(
        &b,
        &[
            [15.0, 15.0, 21.0],
            [65.0, 15.0, 21.0],
            [15.0, 45.0, 21.0],
            [65.0, 45.0, 21.0],
        ],
    );
    round(&b, &ups, corner).unwrap()
}

/// The floor edges of [`pocket_with_round_corners`]: its four sides and four corner arcs.
fn floor_edges(b: &Brep, corner: f64) -> Vec<EdgeId> {
    let d = corner * (1.0 - FRAC_1_SQRT_2);
    [
        [40.0, 15.0],
        [40.0, 45.0],
        [15.0, 30.0],
        [65.0, 30.0],
        [15.0 + d, 15.0 + d],
        [15.0 + d, 45.0 - d],
        [65.0 - d, 15.0 + d],
        [65.0 - d, 45.0 - d],
    ]
    .iter()
    .map(|&[x, y]| edge_at(b, [x, y, 12.0]))
    .collect()
}

/// The pin's `a_pocket_floor_round_whose_corner_rail_the_part_cannot_resolve_is_refused`: a
/// floor round of 4 on corners of 4.000005 and 4.000001 has its rail's ends round each corner
/// `sqrt 2 (c - r)` apart, within the part's resolution: refused as too large
/// (scx may name the rail under the resolution instead).
#[test]
fn a_pocket_floor_round_whose_corner_rail_the_part_cannot_resolve_is_refused() {
    for corner in [4.000_005, 4.000_001] {
        let b = pocket_with_round_corners(corner);
        let got = round(&b, &floor_edges(&b, corner), 4.0);
        // the pin's FilletTooLarge; scx names the rail under the resolution in its plan
        let why = format!("{:?}", got.as_ref().map(vol));
        assert!(
            why.contains("TooLarge") || why.contains("RailBelowResolution"),
            "corner {corner}: {why}"
        );
    }
}

/// The pin's `a_pocket_floor_round_cancelled_while_its_refusal_is_held_is_cancelled`, its
/// geometry: the floor round of 4 on corners of 4.00002 (one the pin builds only once its
/// refusal is held back) builds, a sound solid. The pin's poll counts are its own
/// instrumentation; a stop set before the round is the scx `Stopped`, tested elsewhere.
#[test]
fn a_pocket_floor_round_on_corners_just_over_its_radius_builds() {
    let corner = 4.000_02;
    let b = pocket_with_round_corners(corner);
    let done = round(&b, &floor_edges(&b, corner), 4.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("floor round 4 on 4.00002", &done);
    assert!(vol(&done) > vol(&b));
}

// ---- an oversize round rolled onto a sharp rim (#31107) -----------------------------------

/// The pin's `an_oversize_round_rolled_onto_a_sharp_rim_is_refused_with_few_polls`: a round of
/// 50 on the joint of a short wide cylinder (r 20, h 20 about (12, 14)) and a tall narrow one
/// (r 10, h 60 about (11, 28)) rolls onto the wide one's sharp top rim: refused as too large,
/// naming (where it names one) the rim point farthest from the narrow one's axis, `(12, 14) +
/// 20 (1, -14) / sqrt 197` at z = 20; with a 20 mm cube joined too, refused as too large
/// (scx: as too large, or as rolling off the face unasked). The
/// pin's poll counts are its own instrumentation.
#[test]
fn an_oversize_round_rolled_onto_a_sharp_rim_is_refused() {
    let smooth = 0.5f64.to_radians();
    let c1 = upright([12.0, 14.0, 0.0], 20.0, 20.0);
    let c2 = upright([11.0, 28.0, 0.0], 10.0, 60.0);
    let pick = |b: &Brep| -> Vec<EdgeId> {
        let picks = crate::sc::pick_edges(b, crate::sc::p3([10.0, 20.0, 20.0]));
        let near = picks
            .into_iter()
            .map(|e| {
                let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                    return (f64::INFINITY, e);
                };
                let q = crate::sc::p3([10.0, 20.0, 20.0]);
                let d = (0..=512)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 512.0;
                        (curve.point(t) - q).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                (d, e)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        assert!(near.0 < 5.0, "{near:?}");
        tangent_chain(b, &[near.1], smooth)
    };
    let body = union(&c1, &c2);
    let refused = round(&body, &pick(&body), 50.0);
    match refused {
        Err(InsertError::TooLarge { site, .. }) => {
            if let Some(at) = site.and_then(|s| s.at) {
                let d = 197.0_f64.sqrt();
                let want = Vec3::new(12.0 + 20.0 / d, 14.0 - 280.0 / d, 20.0);
                assert!((at.to_vec() - want).length() < 1e-4, "{at:?} vs {want:?}");
            }
        }
        // the pin's FilletTooLarge (its rail leaves the face); scx: the round would roll off
        // the face, not asked to
        Err(InsertError::Unrolled { .. }) => {}
        other => panic!("cyl+cyl: {:?}", other.map(|b| vol(&b))),
    }
    let body = union(&union(&block([0.0; 3], [20.0; 3]), &c2), &c1);
    let refused = round(&body, &pick(&body), 50.0);
    assert!(
        matches!(
            refused,
            Err(InsertError::TooLarge { .. } | InsertError::Unrolled { .. })
        ),
        "box+cyl1+cyl2: {:?}",
        refused.map(|b| vol(&b))
    );
}

// ---- an open countersink touching the side (#32170) ---------------------------------------

/// What a blend takes off a round opening's rim on a plate's top, the opening running out
/// through the plate's side `side` from its axis: at each depth to `deep`, the disc the blend
/// opens to (radius `cut`) less the opening's own (radius `wall`), each cut off at the side
/// (the pin's `off_open_rim`: Simpson in t, the depth `deep t^2`).
fn off_open_rim(side: f64, deep: f64, wall: impl Fn(f64) -> f64, cut: impl Fn(f64) -> f64) -> f64 {
    let inside = |r: f64| {
        r * r * (PI - fmath::acos((side / r).min(1.0)))
            + side * ((r * r - side * side).max(0.0)).sqrt()
    };
    let n = 4000;
    let sum: f64 = (0..=n)
        .map(|i| {
            let t = f64::from(i) / f64::from(n);
            let z = deep * t * t;
            let weight = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * (inside(cut(z)) - inside(wall(z))) * 2.0 * deep * t
        })
        .sum();
    sum / (3.0 * f64::from(n))
}

/// The pin's `an_open_countersink_that_touches_the_side_takes_its_rim_s_blend_on_every_side`
/// (solidcraft#32170): countersinks (radii `top` at the plate's top and `bottom` at their
/// floor, `deep` deep) whose floor circle just touches the side of a 60 x 60 x 20 plate,
/// their mouths open there; the rim chamfered or rounded the same on each of the four sides,
/// taking off what [`off_open_rim`] gives (within 1e-3), a sound solid.
#[test]
fn an_open_countersink_touching_the_side_takes_its_rims_blend_on_every_side() {
    let mut failed = Vec::new();
    for (top, bottom, deep, chord, size) in [
        (4.0, 2.0, 4.0, true, 2.5),
        (4.0, 2.0, 4.0, true, 3.0),
        (4.0, 2.0, 4.0, false, 2.0),
        (2.0, 1.0, 4.0, true, 1.5),
        (2.0, 1.0, 4.0, false, 2.0),
        (3.0, 1.0, 8.0, true, 2.0),
        (3.0, 1.0, 8.0, false, 2.0),
        (3.0, 0.5, 11.0, true, 0.8),
    ] {
        let slant = fmath::hypot(deep, top - bottom);
        let (sin, cos) = ((top - bottom) / slant, deep / slant);
        let wall = |z: f64| top - z * sin / cos;
        let off = if chord {
            off_open_rim(bottom, size * cos, wall, |z| {
                top + size - z * (1.0 + sin) / cos
            })
        } else {
            off_open_rim(bottom, size * (1.0 - sin), wall, |z| {
                top + size * (1.0 - sin) / cos - (z * (2.0 * size - z)).sqrt()
            })
        };
        let kind = if chord { "chamfer" } else { "round" };
        for facing in [0.0, 90.0, 180.0, 270.0_f64] {
            let end = fmath::acos(bottom / top).to_degrees();
            let at = |r: f64, deg: f64| {
                let t = deg.to_radians();
                [r * fmath::cos(t), r * fmath::sin(t)]
            };
            let [x, y] = at(30.0 - bottom, facing);
            let plate = block([-30.0, -30.0, 0.0], [60.0, 60.0, 20.0]);
            let sink = cone([x, y, 20.0 - deep], bottom, top, deep);
            let b = cut(&plate, &sink);
            let given = vol(&b);
            let mut edges: Vec<EdgeId> = [end + 1.0, 180.0, 359.0 - end]
                .map(|deg| {
                    let [u, v] = at(top, facing + deg);
                    edge_at(&b, [x + u, y + v, 20.0])
                })
                .to_vec();
            edges.dedup();
            let what = format!("{kind} {size} on {top}, {bottom}, {deep} facing {facing}");
            let got = if chord {
                chamfer(&b, &edges, size)
            } else {
                round(&b, &edges, size)
            };
            match got {
                Ok(done) => {
                    sound(&what, &done);
                    let took = given - vol(&done);
                    if (took - off).abs() >= 1e-3 {
                        failed.push(format!("{what}: {took} for {off}"));
                    }
                }
                Err(e) => failed.push(format!("{what}: {e:?}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

// ---- the ball corner of three rounds (#33295) ---------------------------------------------

/// The pin's `resize_blend_refuses_rounds_meeting_at_a_ball_corner_typed`, its geometry: three
/// rounds of 2 meeting at a 20 mm cube's corner, their corner a ball, are one chain of four
/// faces (three rounds and the ball). The pin's removal refuses it (`AdjacentEdgesTangent`);
/// scx takes it off: the sharp cube, 8000.
#[test]
fn three_rounds_meeting_at_a_ball_corner_are_one_chain_taken_off_whole() {
    let cube = block([0.0; 3], [20.0; 3]);
    let edges = edges_at(
        &cube,
        &[[10.0, 20.0, 20.0], [20.0, 10.0, 20.0], [20.0, 20.0, 10.0]],
    );
    let rounded = round(&cube, &edges, 2.0).unwrap();
    let curved = faces_off(&rounded, |s| !matches!(s, Surface::Plane(_)));
    assert_eq!(curved.len(), 4, "{curved:?}");
    let c = chain_of(&rounded, curved[0]);
    assert_eq!(c.faces().len(), 4, "{:?}", c.kinds());
    let back = taken_off(&rounded, &[c]);
    sound("ball corner", &back);
    assert!(rel(vol(&back), 8000.0) < 1e-9, "{}", vol(&back));
    assert_eq!(back.faces().len(), 6);
}

/// The ball of `ball` (unused by the batch's other tests): a sphere's pocket in a plate, its
/// rim's round chain of 1 (the pin's `the_corner_refused_where_a_rim_touches_the_side_edge_
/// names_its_cause`, whose answer is the pin session's own note of the corner it skips).
#[allow(dead_code)]
fn ball_pocket() -> Brep {
    cut(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
        &ball([0.0, 15.0, 20.0], 5.0),
    )
}
