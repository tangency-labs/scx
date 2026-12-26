// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel round tests on blocks, posts, pipes and pockets
//! (`crates/kernel-solidcore/src/tests.rs`, row PF3018) as scx library tests, each against its
//! closed form. Each test names its SolidCraft test. SolidCraft's fillet searches
//! (`fillet_max`, `fillet_max_each`) are the app's: here the kernel's part of them, a too-large
//! round refused naming the size that fits and that size building.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::{Brep, EdgeId};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::{
    area, block, chamfer, cut, cylinder, edges_at, extrude_xy, polygon, refused, rel, round,
    round_chain, sound, union, vol,
};

/// The faces of `b` by kind: planes, cylinders, spheres, others.
fn kinds(b: &Brep) -> [usize; 4] {
    let mut k = [0; 4];
    for f in b.faces() {
        match f.surface() {
            Surface::Plane(_) => k[0] += 1,
            Surface::Cylinder(_) => k[1] += 1,
            Surface::Sphere(_) => k[2] += 1,
            _ => k[3] += 1,
        }
    }
    k
}

/// The size a too-large refusal names.
fn fits(e: &InsertError) -> f64 {
    match e {
        InsertError::TooLarge { fits, .. } => *fits,
        other => panic!("not refused as too large: {other:?}"),
    }
}

fn all_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

/// `tests.rs::fillets_on_several_edges_and_angles`: two opposite upright edges of a
/// 40 x 30 x 20 block at R4 take `2 (16 - 4 pi) 20`; a top edge at R2 takes `(4 - pi) 40`; a
/// 60 degree edge of a triangular prism takes `r² cot(φ/2) - r² (π - φ)/2` along it; two
/// edges meeting at a corner take between their sums less and with the overlap; the concave
/// foot of a post adds `(1 - π/4)` along its 10.
#[test]
fn fillets_on_several_edges_and_angles() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let f = round(
        &b,
        &edges_at(&b, &[[0.0, 0.0, 10.0], [40.0, 30.0, 10.0]]),
        4.0,
    )
    .unwrap();
    let corner = 16.0 - PI * 4.0;
    assert!(
        rel(vol(&f), 24000.0 - 2.0 * corner * 20.0) < 1e-9,
        "{}",
        vol(&f)
    );
    let top = round(&b, &edges_at(&b, &[[20.0, 0.0, 20.0]]), 2.0).unwrap();
    assert!(
        rel(vol(&top), 24000.0 - (4.0 - PI) * 40.0) < 1e-9,
        "{}",
        vol(&top)
    );
    // a triangular prism: 60 degree edges
    let p = extrude_xy(
        polygon(&[[0.0, 0.0], [30.0, 0.0], [15.0, 15.0 * 3f64.sqrt()]]),
        vec![],
        0.0,
        10.0,
    );
    let r = 2.0;
    let fp = round(&p, &edges_at(&p, &[[0.0, 0.0, 5.0]]), r).unwrap();
    sound("prism", &fp);
    let phi = PI / 3.0;
    let removed = r * r / fmath::tan(phi / 2.0) - r * r * (PI - phi) / 2.0;
    assert!(
        rel(vol(&fp), vol(&p) - removed * 10.0) < 1e-9,
        "{}",
        vol(&fp)
    );
    // two edges meeting at a corner: their rounds meet in a mitre
    let two = round(
        &b,
        &edges_at(&b, &[[0.0, 0.0, 10.0], [0.0, 15.0, 20.0]]),
        2.0,
    )
    .unwrap();
    sound("two edges", &two);
    let off = 24000.0 - vol(&two);
    let a = 4.0 * (1.0 - PI / 4.0);
    assert!(off > a * (20.0 + 30.0 - 2.0) && off < a * 50.0, "{off}");
    // the concave foot of a post on the block: the round adds material
    let u = union(&b, &block([10.0, 10.0, 15.0], [10.0, 10.0, 15.0]));
    let f = round(&u, &edges_at(&u, &[[15.0, 10.0, 20.0]]), 1.0).unwrap();
    sound("post foot", &f);
    let added = vol(&f) - vol(&u);
    assert!(rel(added, (1.0 - PI / 4.0) * 10.0) < 1e-9, "{added}");
}

/// `tests.rs::fillet_ends_in_an_end_face_at_an_angle` (#215): a prism on the trapezoid
/// (0,0) (40,0) (far,20) (0,20), 10 high; R2 on the top edge along y = 0, which ends square at
/// x = 0 and at an angle in the face to (far, 20). The removed section `(1 - π/4) r²` runs
/// along `40 + (far - 40) c / 20`, its centroid `c = r (10 - 3π) / (3 (4 - π))` from the edge.
#[test]
fn fillet_ends_in_an_end_face_at_an_angle() {
    let r: f64 = 2.0;
    let (section, c) = (
        (1.0 - PI / 4.0) * r * r,
        r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
    );
    for far in [30.0, 50.0] {
        let b = extrude_xy(
            polygon(&[[0.0, 0.0], [40.0, 0.0], [far, 20.0], [0.0, 20.0]]),
            vec![],
            0.0,
            10.0,
        );
        let f = round(&b, &edges_at(&b, &[[20.0, 0.0, 10.0]]), r).unwrap();
        sound("trapezoid", &f);
        let want = vol(&b) - section * (40.0 + (far - 40.0) * c / 20.0);
        assert!(
            rel(vol(&f), want) < 1e-9,
            "far {far}: {} vs {want}",
            vol(&f)
        );
    }
}

/// `tests.rs::fillet_ending_across_two_faces` (#215): a 100 x 50 x 20 plate's top outline
/// chamfered 5, then the mitre where two chamfers meet at a corner rounded R2: the round ends
/// across both side faces. The removed material by definition (inside the plate, on the
/// corner's side of both lines where the round touches the chamfers, outside the round's
/// cylinder), sampled at 4 million pseudo-random points, is about 1.89 mm³ (standard error
/// about 0.02).
#[test]
fn fillet_ending_across_two_faces() {
    let (r, k) = (2.0, 5.0);
    let b = block([0.0; 3], [100.0, 50.0, 20.0]);
    let outline = edges_at(
        &b,
        &[
            [50.0, 0.0, 20.0],
            [100.0, 25.0, 20.0],
            [50.0, 50.0, 20.0],
            [0.0, 25.0, 20.0],
        ],
    );
    let c = chamfer(&b, &outline, k).unwrap();
    let f = round(&c, &edges_at(&c, &[[k / 2.0, k / 2.0, 20.0 - k / 2.0]]), r).unwrap();
    sound("mitre round", &f);
    let unit = |v: Vec3| v * (1.0 / v.length());
    let d = unit(Vec3::new(1.0, 1.0, 1.0));
    let (n1, n2) = (
        unit(Vec3::new(0.0, -1.0, 1.0)),
        unit(Vec3::new(-1.0, 0.0, 1.0)),
    );
    // in each chamfer, square to the mitre and away from the other chamfer
    let into = |n: Vec3, other: Vec3| {
        let t = unit(n.cross(d));
        if t.dot(other) < 0.0 { t } else { t * -1.0 }
    };
    let (t1, t2) = (into(n1, n2), into(n2, n1));
    let phi = fmath::acos(-n1.dot(n2));
    let s = r / fmath::tan(phi / 2.0);
    let corner = Vec3::new(0.0, 0.0, 20.0 - k);
    let axis_at = corner + t1 * s - n1 * r;
    let removed_at = |q: Vec3| {
        let u = q - axis_at;
        q.z - q.x <= 15.0
            && q.z - q.y <= 15.0
            && (q - corner).dot(t1) < s
            && (q - corner).dot(t2) < s
            && (u - d * u.dot(d)).length() > r
    };
    let (lo, span) = (Vec3::new(0.0, 0.0, 20.0 - k - 2.0 * r), k + 2.0 * r);
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let samples = 4_000_000;
    let hits = (0..samples)
        .filter(|_| {
            let q = Vec3::new(next(), next(), next());
            removed_at(lo + q * span)
        })
        .count();
    let removed = span * span * span * hits as f64 / f64::from(samples);
    let lost = vol(&c) - vol(&f);
    assert!((lost - removed).abs() < 0.07, "{lost} vs {removed}");
}

/// The 14 x 6 x 10 bar from (14, 0, 0) and its four upright edges.
fn bar() -> (Brep, Vec<EdgeId>) {
    let b = block([14.0, 0.0, 0.0], [14.0, 6.0, 10.0]);
    let e = edges_at(
        &b,
        &[
            [14.0, 0.0, 5.0],
            [28.0, 0.0, 5.0],
            [14.0, 6.0, 5.0],
            [28.0, 6.0, 5.0],
        ],
    );
    (b, e)
}

/// `tests.rs::fillet_consuming_a_side_face_makes_a_full_round` (#199): R3 on the four
/// upright edges of a 14 x 6 x 10 bar uses up both 6 mm end faces: `840 - (4 - π) 9 * 10`, 8
/// faces, in either order. One end only takes half that. A 6 x 6 post rounded R3 on all four
/// is the cylinder `9π * 10`. Past 3 the rounds on each end cross. SolidCraft and the pin
/// refused them as too large; rule B (row `PF3326`, the owner's ruling 12-14, re-truthed on
/// purpose, docs/12 `equal-crossing-rounds-built-a-and-b`) builds each end's two rounds'
/// `A ∩ B`, a pointed arch with a crease along the end's middle (8 faces, Full-clean; at 3.001
/// within 0.06 mm³ of the full round). This was also
/// `tests.rs::fillet_max_finds_the_largest_radius_that_works`'s kernel part (3.5 refused as too
/// large, 3 builds the full round); that search over sizes, the app's, no longer finds a
/// refusal past 3.
#[test]
fn fillet_consuming_a_side_face_makes_a_full_round() {
    let (b, mids) = bar();
    let full = 840.0 - (4.0 - PI) * 9.0 * 10.0;
    for order in [mids.clone(), mids.iter().rev().copied().collect()] {
        let f = round(&b, &order, 3.0).unwrap();
        sound("full round", &f);
        assert!(rel(vol(&f), full) < 1e-9, "{} vs {full}", vol(&f));
        // top, bottom, the two long sides and four quarter rounds; the end faces are gone
        assert_eq!(f.faces().count(), 8);
    }
    let f = round(&b, &[mids[1], mids[3]], 3.0).unwrap();
    sound("one end", &f);
    assert!(
        rel(vol(&f), 840.0 - (4.0 - PI) * 9.0 * 5.0) < 1e-9,
        "{}",
        vol(&f)
    );
    let post = block([0.0; 3], [6.0, 6.0, 10.0]);
    let corners = edges_at(
        &post,
        &[
            [0.0, 0.0, 5.0],
            [6.0, 0.0, 5.0],
            [6.0, 6.0, 5.0],
            [0.0, 6.0, 5.0],
        ],
    );
    let c = round(&post, &corners, 3.0).unwrap();
    sound("post", &c);
    assert!(rel(vol(&c), PI * 9.0 * 10.0) < 1e-9, "{}", vol(&c));
    for r in [3.0 + 1e-3, 3.5] {
        let f = round(&b, &mids, r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        sound("past the full round", &f);
        assert_eq!(f.faces().count(), 8, "{r}");
        let want = 840.0 - 2.0 * 10.0 * crate::x::crossing_corners(r, 6.0);
        assert!(rel(vol(&f), want) < 1e-9, "{r}: {} vs {want}", vol(&f));
    }
}

/// `tests.rs::reduced_rounds_of_a_thin_tube_start_from_the_size_the_refusal_names` (T-5606):
/// rounds of both bottom rims of a tube with 1 mm walls (radii 4 and 5) meet at the wall's
/// middle at 0.5, so R1 on both is refused naming 0.5, which builds; 0.501 is refused. (The
/// search that starts from the named size is the app's.)
#[test]
fn reduced_rounds_of_a_thin_tube_start_from_the_size_the_refusal_names() {
    let outer = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let bore = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 4.0, 12.0);
    let tube = cut(&outer, &bore);
    let rims = edges_at(&tube, &[[5.0, 0.0, 0.0], [4.0, 0.0, 0.0]]);
    let named = fits(&refused(round(&tube, &rims, 1.0)));
    assert!((named - 0.5).abs() < 1e-9, "{named}");
    let b = round(&tube, &rims, named).unwrap_or_else(|e| panic!("{e:?}"));
    sound("thin tube at 0.5", &b);
    // the two quarter rounds' sections, each r²(1 - π/4), round their circles by Pappus
    let r = 0.5;
    let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let section = r * r * (1.0 - PI / 4.0);
    let want = vol(&tube) - section * 2.0 * PI * ((5.0 - c) + (4.0 + c));
    assert!(rel(vol(&b), want) < 1e-6, "{} vs {want}", vol(&b));
    let e = refused(round(&tube, &rims, 0.501));
    assert!(matches!(e, InsertError::TooLarge { .. }), "{e:?}");
}

/// `tests.rs::fillet_max_each_reduces_only_where_the_radius_does_not_fit`: a 2 mm fin on a
/// 40 x 30 x 20 block; R4 on the fin's top edge runs over its 2 mm top past the far edge (a
/// cliff) and builds as if the top went on, with R4 on a block corner far from it. The fin
/// loses `2 * 4` less the quarter disc about (17, 26) inside it (x >= 19) along 30, the corner
/// `(1 - π/4) 16` along 20. (Each edge's own largest radius is the app's search.)
#[test]
fn fillet_max_each_reduces_only_where_the_radius_does_not_fit() {
    let (blk, fin) = (40.0 * 30.0 * 20.0, 2.0 * 30.0 * 10.0);
    let body = union(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &block([19.0, 0.0, 20.0], [2.0, 30.0, 10.0]),
    );
    let edges = edges_at(&body, &[[21.0, 15.0, 30.0], [40.0, 0.0, 10.0]]);
    let both = round(&body, &edges, 4.0).unwrap();
    sound("fin and corner", &both);
    let disc = |a: f64| 0.5 * (a * (16.0 - a * a).max(0.0).sqrt() + 16.0 * fmath::asin(a / 4.0));
    let fin_section = 2.0 * 4.0 - (disc(4.0) - disc(2.0));
    let removed = fin_section * 30.0 + (1.0 - PI / 4.0) * 16.0 * 20.0;
    assert!(
        rel(vol(&both), blk + fin - removed) < 1e-6,
        "{}",
        vol(&both)
    );
}

/// `tests.rs::concave_fillet`: an L of an 80 x 50 x 8 base and a wall 8 thick, 50 high; R5 in
/// the inside corner adds `(25 - 25π/4) 80` and one cylinder.
#[test]
fn concave_fillet() {
    let l = union(
        &block([0.0; 3], [80.0, 50.0, 8.0]),
        &block([0.0, 42.0, 0.0], [80.0, 8.0, 50.0]),
    );
    let f = round(&l, &edges_at(&l, &[[40.0, 42.0, 8.0]]), 5.0).unwrap();
    sound("L", &f);
    let want = vol(&l) + (25.0 - 25.0 * PI / 4.0) * 80.0;
    assert!(rel(vol(&f), want) < 1e-9, "{} vs {want}", vol(&f));
    assert_eq!(kinds(&f)[1], 1);
}

/// `tests.rs::pocket_floor_loop_fillet`: a 50 x 30 x 8 pocket in an 80 x 60 x 20 block, its
/// four upright corners rounded R5 (each adding `25 (1 - π/4)` along 8), then its floor
/// outline R2: the section `4 (1 - π/4)` along the straight `2 (40 + 20)` and, by Pappus,
/// a quarter turn round each R5 corner at the section's centroid radius.
#[test]
fn pocket_floor_loop_fillet() {
    let b = block([0.0; 3], [80.0, 60.0, 20.0]);
    let p = block([15.0, 15.0, 12.0], [50.0, 30.0, 13.0]);
    let pocketed = cut(&b, &p);
    let cur = round(
        &pocketed,
        &edges_at(
            &pocketed,
            &[
                [65.0, 15.0, 16.0],
                [15.0, 15.0, 16.0],
                [65.0, 45.0, 16.0],
                [15.0, 45.0, 16.0],
            ],
        ),
        5.0,
    )
    .unwrap();
    let v1 = vol(&cur);
    let want1 = 80.0 * 60.0 * 20.0 - 50.0 * 30.0 * 8.0 + 4.0 * 25.0 * (1.0 - PI / 4.0) * 8.0;
    assert!(rel(v1, want1) < 1e-9, "{v1} vs {want1}");
    let d = 5.0 - 5.0 / 2f64.sqrt();
    let mut pts: Vec<[f64; 3]> = [(40.0, 15.0), (65.0, 30.0), (40.0, 45.0), (15.0, 30.0)]
        .iter()
        .map(|&(x, y)| [x, y, 12.0])
        .collect();
    pts.extend(
        [
            (15.0 + d, 15.0 + d),
            (65.0 - d, 15.0 + d),
            (65.0 - d, 45.0 - d),
            (15.0 + d, 45.0 - d),
        ]
        .iter()
        .map(|&(x, y)| [x, y, 12.0]),
    );
    let f = round(&cur, &edges_at(&cur, &pts), 2.0).unwrap();
    sound("pocket floor", &f);
    let a = 4.0 * (1.0 - PI / 4.0);
    let centroid = 5.0 - 2.0 * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = v1 + a * 2.0 * (40.0 + 20.0) + 4.0 * a * (PI / 2.0) * centroid;
    assert!(rel(vol(&f), want) < 1e-6, "{} vs {want}", vol(&f));
}

/// The 40 x 30 x 20 box shrunk by `r` and grown by a ball of radius `r` (Steiner): its volume
/// and area.
fn steiner(r: f64) -> (f64, f64) {
    let (a, b, c) = (40.0 - 2.0 * r, 30.0 - 2.0 * r, 20.0 - 2.0 * r);
    let v = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let s = 2.0 * (a * b + b * c + a * c) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r;
    (v, s)
}

/// `tests.rs::round_every_edge_of_a_box`: all twelve edges of a 40 x 30 x 20 box at R3 make
/// the inner box grown by a ball (Steiner's volume): 26 faces, 48 edges, 24 vertices.
#[test]
fn round_every_edge_of_a_box() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let f = round(&b, &all_edges(&b), 3.0).unwrap();
    sound("every edge", &f);
    let (v, s) = steiner(3.0);
    assert!(rel(vol(&f), v) < 1e-9, "{} vs {v}", vol(&f));
    assert!(rel(area(&f), s) < 1e-9, "{} vs {s}", area(&f));
    assert_eq!(
        (f.faces().count(), f.edges().count(), f.vertices().count()),
        (26, 48, 24)
    );
}

/// `tests.rs::rounded_corners_rounded_again_make_spheres`: the upright edges first, then the
/// top and bottom loops (each one pick with its tangent chain) at the same R2: the corners
/// become sphere octants, as if every edge were rounded at once (Steiner's volume and area).
#[test]
fn rounded_corners_rounded_again_make_spheres() {
    let (a, b, c, r) = (40.0, 30.0, 20.0, 2.0);
    let bx = block([0.0; 3], [a, b, c]);
    let up = edges_at(
        &bx,
        &[
            [0.0, 0.0, c / 2.0],
            [a, 0.0, c / 2.0],
            [a, b, c / 2.0],
            [0.0, b, c / 2.0],
        ],
    );
    let f = round(&bx, &up, r).unwrap();
    let f = round_chain(&f, &[[a / 2.0, 0.0, c]], r).unwrap();
    let f = round_chain(&f, &[[a / 2.0, 0.0, 0.0]], r).unwrap();
    sound("rounded again", &f);
    let (v, s) = steiner(r);
    assert!(rel(vol(&f), v) < 1e-9, "volume {} vs {v}", vol(&f));
    assert!(rel(area(&f), s) < 1e-9, "area {} vs {s}", area(&f));
}

/// `tests.rs::every_edge_of_an_l_block`: an L (60 x 40, legs 8 wide) 20 thick with all 18
/// edges R2: the inner upright edge is concave (its corners tori), the others convex (sphere
/// corners). Its area by pieces: walls, caps, quarter cylinders, ten sphere octants and two
/// torus quarters (Pappus). 38 faces, 74 edges, 38 vertices.
#[test]
fn every_edge_of_an_l_block() {
    let l = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [60.0, 0.0],
            [60.0, 8.0],
            [8.0, 8.0],
            [8.0, 40.0],
            [0.0, 40.0],
        ]),
        vec![],
        0.0,
        20.0,
    );
    let f = round(&l, &all_edges(&l), 2.0).unwrap();
    sound("L block", &f);
    let walls = 16.0 * (56.0 + 4.0 + 48.0 + 28.0 + 4.0 + 36.0);
    let caps = 2.0 * (56.0 * 4.0 + 4.0 * 32.0 + 16.0 - 4.0 * PI);
    let vertical = 6.0 * PI * 16.0;
    let horizontal = 2.0 * PI * (56.0 + 4.0 + 48.0 + 28.0 + 4.0 + 36.0);
    let spheres = 10.0 * 2.0 * PI;
    let tori = 2.0 * PI * (4.0 - 4.0 / PI) * PI / 2.0;
    let want = walls + caps + vertical + horizontal + spheres + tori;
    assert!(rel(area(&f), want) < 1e-9, "area {} vs {want}", area(&f));
    assert_eq!(
        (f.faces().count(), f.edges().count(), f.vertices().count()),
        (38, 74, 38)
    );
}

/// `tests.rs::fillet_where_a_branch_pipe_meets_a_main_pipe`: a branch (radius 10) on a main
/// pipe (radius 15), the saddle between them rounded R3: it adds less than a right-angled
/// corner's `r² (1 - π/4)` round the ≈ 65 mm saddle (the pipes meet at obtuse angles) but
/// over a third of it; six faces.
#[test]
fn fillet_where_a_branch_pipe_meets_a_main_pipe() {
    let main = cylinder([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], 15.0, 80.0);
    let branch = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 35.0);
    let tee = union(&main, &branch);
    let f = round(&tee, &edges_at(&tee, &[[0.0, 10.0, 125f64.sqrt()]]), 3.0).unwrap();
    sound("tee", &f);
    let bare = 9.0 * (1.0 - PI / 4.0) * 65.0;
    let added = vol(&f) - vol(&tee);
    assert!(
        added > 0.35 * bare && added < bare,
        "added {added} (bare {bare})"
    );
    assert_eq!(f.faces().count(), 6);
}

/// `tests.rs::fillet_two_edges_meeting_at_a_corner`: two top edges of a box meeting at a
/// corner (the upright edge there sharp) at R3 take between their sums less a corner and
/// their sums; a third edge takes more.
#[test]
fn fillet_two_edges_meeting_at_a_corner() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let f = round(
        &b,
        &edges_at(&b, &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0]]),
        3.0,
    )
    .unwrap();
    sound("two edges", &f);
    let off = 24000.0 - vol(&f);
    let a = 9.0 * (1.0 - PI / 4.0);
    let (lo, hi) = (a * (40.0 + 30.0) - a * 3.0, a * (40.0 + 30.0));
    assert!(off > lo && off < hi, "removed {off} in ({lo}, {hi})");
    let f3 = round(
        &b,
        &edges_at(
            &b,
            &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [20.0, 30.0, 20.0]],
        ),
        3.0,
    )
    .unwrap();
    sound("three edges", &f3);
    assert!(vol(&f3) < vol(&f));
}

/// `tests.rs::fillet_three_edges_at_a_corner`: the three edges at one corner of a box at R3:
/// each loses `r² (1 - π/4)` along its length; the corner, the cube `r³` less the ball's
/// octant, counted three times, is removed once. Six planes, three cylinders and the
/// octant's sphere.
#[test]
fn fillet_three_edges_at_a_corner() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let r = 3.0;
    let f = round(
        &b,
        &edges_at(
            &b,
            &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0], [0.0, 0.0, 10.0]],
        ),
        r,
    )
    .unwrap();
    sound("corner", &f);
    let a = r * r * (1.0 - PI / 4.0);
    let want = a * (40.0 + 30.0 + 20.0) - 3.0 * a * r + (r * r * r - PI * r * r * r / 6.0);
    assert!(
        rel(24000.0 - vol(&f), want) < 1e-9,
        "{} vs {want}",
        24000.0 - vol(&f)
    );
    assert_eq!(kinds(&f), [6, 3, 1, 0]);
}

/// `tests.rs::circle_loop_fillets_and_chamfers`: a boss of radius 10 on a plate: R3 at its
/// foot adds the section `r² (1 - π/4)` round the circle through its centroid; a 1 mm chamfer
/// at its top takes the triangle `½` round the circle `10 - 1/3`.
#[test]
fn circle_loop_fillets_and_chamfers() {
    let plate = block([-30.0, -30.0, 0.0], [60.0, 60.0, 8.0]);
    let boss = cylinder([0.0, 0.0, 8.0], [0.0, 0.0, 1.0], 10.0, 15.0);
    let b = union(&plate, &boss);
    let f = round(&b, &edges_at(&b, &[[-10.0, 0.0, 8.0]]), 3.0).unwrap();
    sound("boss foot", &f);
    let c = 3.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let added = 9.0 * (1.0 - PI / 4.0) * 2.0 * PI * (10.0 + c);
    assert!(
        rel(vol(&f) - vol(&b), added) < 1e-9,
        "{} {added}",
        vol(&f) - vol(&b)
    );
    let ch = chamfer(&f, &edges_at(&f, &[[-10.0, 0.0, 23.0]]), 1.0).unwrap();
    sound("boss top", &ch);
    let removed = 0.5 * 2.0 * PI * (10.0 - 1.0 / 3.0);
    assert!(
        rel(vol(&f) - vol(&ch), removed) < 1e-9,
        "{} {removed}",
        vol(&f) - vol(&ch)
    );
}

/// The top faces of `b`: the plane faces at z = 25 (nothing faces down there).
fn top_faces(b: &Brep) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let o = Point2::new(0.0, 0.0);
                let n = p.normal(o);
                n.z.abs() > 1.0 - 1e-12 && (p.point(o).z - 25.0).abs() < 1e-9
            }
            _ => false,
        })
        .count()
}

/// The 100 x 50 x 25 case hollowed 2 thick (open at the top) and the corner boss of radius 5
/// standing in it to the rim, touching both outside walls' planes.
fn case_and_corner_boss() -> (Brep, Brep) {
    let case = cut(
        &block([-50.0, -25.0, 0.0], [100.0, 50.0, 25.0]),
        &block([-48.0, -23.0, 2.0], [96.0, 46.0, 24.0]),
    );
    let boss = cylinder([-45.0, 20.0, 2.0], [0.0, 0.0, 1.0], 5.0, 23.0);
    (case, boss)
}

/// `tests.rs::corner_boss_on_stepped_case_has_one_exact_top_face`: a 100 x 50 x 25 case
/// hollowed 2 thick (open at the top) with a corner boss of radius 5 standing in it to the
/// rim: union, intersection and cut keep `u + i = a + b` and `c + i = a`; the boss and both
/// walls share one top face, and rounding the outside corner R5 keeps it one.
#[test]
fn corner_boss_on_stepped_case_has_one_exact_top_face() {
    let (case, boss) = case_and_corner_boss();
    let joined = union(&case, &boss);
    let common = crate::sc::common(&case, &boss);
    let cutted = cut(&case, &boss);
    let (a, b, u, i, c) = (
        vol(&case),
        vol(&boss),
        vol(&joined),
        vol(&common),
        vol(&cutted),
    );
    assert!(rel(u + i, a + b) < 1e-9, "{u} + {i} vs {a} + {b}");
    assert!(rel(c + i, a) < 1e-9, "{c} + {i} vs {a}");
    // the cut's full check is `corner_boss_cut_from_the_stepped_case_is_sound` (PF3051)
    for (what, body) in [("joined", &joined), ("common", &common)] {
        sound(what, body);
    }
    let top = joined.bounding_box().unwrap().max().z;
    // the box is the body's, loose by up to its resolution; the one top face is exact
    assert!(
        (top - 25.0).abs() < 1e-4,
        "the boss must not be nudged above the rim: {top}"
    );
    assert_eq!(
        top_faces(&joined),
        1,
        "the boss and both walls share one top face"
    );
    let rounded = round(&joined, &edges_at(&joined, &[[-50.0, 25.0, 12.5]]), 5.0).unwrap();
    sound("rounded", &rounded);
    assert_eq!(
        top_faces(&rounded),
        1,
        "rounding the outside corner keeps the merged top"
    );
}

/// The cut of `corner_boss_on_stepped_case_has_one_exact_top_face` under the full check: the
/// boss's side touches the case's outside walls along two lines, and three edges of the cut
/// come out at the check's allowance from their faces, undecided.
#[test]
#[ignore = "PF3051: the case less its corner boss is undecided under the full check (edges at the allowance off their faces)"]
fn corner_boss_cut_from_the_stepped_case_is_sound() {
    let (case, boss) = case_and_corner_boss();
    sound("cut", &cut(&case, &boss));
}

/// Row PF8798: all twelve edges of a cube of 20 and of a 20 x 20 x 30 block rounded by nearly 10,
/// square and turned: Steiner's volume, and the room check and the full check do no more work the
/// nearer the size is to 10 (the corner balls' centres come within `20 - 2 r`).
#[test]
fn rounds_of_nearly_half_the_width_take_no_more_work_the_nearer_they_are() {
    let turned = crate::sc::frame([3.0, -7.0, 11.0], [1.0, 2.0, 3.0], [3.0, 0.0, -1.0]);
    let square = crate::sc::frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (frame, h) in [(&square, 20.0), (&turned, 20.0), (&square, 30.0)] {
        let size = [20.0, 20.0, h].map(crate::sc::mm);
        let b = crate::sc::with_cx(|cx| scx_make::block(frame, size, cx).unwrap().body);
        let ask = |r: f64| scx_blend::BlendAsk {
            edges: all_edges(&b),
            size: scx_blend::Size::Radius(crate::sc::mm(r)),
            section: scx_surface::blend::Section::Circle,
        };
        let work = [9.0, 9.9, 9.99, 9.999, 9.9999].map(|r| {
            let (f, made) = crate::sc::with_cx(|cx| {
                let f = scx_blend::blend(&b, &[ask(r)], cx).unwrap().done.body;
                (f, cx.scratch.charged())
            });
            let (report, checked) = crate::sc::with_cx(|cx| {
                let report = scx_check::check(&f, cx, scx_check::Scope::Full).unwrap();
                (report, cx.scratch.charged())
            });
            assert!(report.is_clean(), "{r}: {report:?}");
            // the block shrunk by `r` all round, `p` and `q` its sides, grown by a ball of `r`
            let (p, q) = (20.0 - 2.0 * r, h - 2.0 * r);
            let v = p * p * q
                + 2.0 * r * (p * p + 2.0 * p * q)
                + PI * r * r * (2.0 * p + q)
                + 4.0 / 3.0 * PI * r * r * r;
            assert!(rel(vol(&f), v) < 1e-9, "{r}: {} vs {v}", vol(&f));
            made + checked
        });
        assert!(work.iter().all(|w| *w <= 2 * work[0]), "{h}: {work:?}");
    }
}
