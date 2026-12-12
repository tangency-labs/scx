// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/tests.rs` shell tests (batch B12), as scx library calls,
//! each held to its closed form.

use core::f64::consts::PI;
use scx_num::fmath;

use scx_brep::Brep;
use scx_make::Turn;
use scx_make::loft::{Loft, Section};
use scx_planar::{Region, Segment, Sense};

use super::{
    at, block, centroid, cut, cylinder, fillet, frame, near, p2, polygon, reach_box, rel, shelled,
    solid_shells, sound, union, vol, with_cx,
};

/// `a_block_shelled_closed_keeps_a_cavity_of_two_hundredths`: a 60 x 40 x 25 block shelled
/// closed with a wall of 12.49 keeps a sealed cavity 35.02 x 15.02 x 0.02, a void shell of its
/// own: 60000 - 35.02 15.02 0.02 = 59989.479992. A wall of 12.5, half the height, closes the
/// cavity: refused. (The refusal's words are the app's.)
#[test]
fn a_block_shelled_closed_keeps_a_cavity_of_two_hundredths() {
    let b = block([0.0; 3], [60.0, 40.0, 25.0]);
    let s = shelled(&b, &[], 12.49).unwrap_or_else(|e| panic!("{e:?}"));
    let want = 60000.0 - 35.02 * 15.02 * 0.02;
    assert!((vol(&s) - want).abs() < 1e-6, "{} vs {want}", vol(&s));
    assert_eq!(solid_shells(&s), 2);
    sound("thin cavity", &s);
    let e = shelled(&b, &[], 12.5);
    assert!(e.is_err(), "{:?}", e.map(|r| vol(&r)));
}

/// `fillet_all_outer_edges_of_hollow_block_far_from_origin_keeps_cavity`: a 0.6 x 0.4 x 0.25
/// block shelled closed by 0.03 (2 shells, 12 faces), its 12 outer edges then rounded 0.05:
/// the rounded block, 0.6 0.4 0.25 - (4 - pi) 0.05^2 (0.5 + 0.3 + 0.15) - (8 - 4 pi / 3)
/// 0.05^3, less the cavity 0.54 0.34 0.19, in 2 shells of 32 faces, at the origin and far from
/// it. (SolidCraft's two overflow settings are its own blend's; scx has one.)
#[test]
fn fillet_all_outer_edges_of_hollow_block_far_from_origin_keeps_cavity() {
    let (r, wall) = (0.05f64, 0.03f64);
    let (lx, ly, lz) = (0.6f64, 0.4f64, 0.25f64);
    let outer = lx * ly * lz
        - (4.0 - PI) * r * r * ((lx - 2.0 * r) + (ly - 2.0 * r) + (lz - 2.0 * r))
        - (8.0 - 4.0 * PI / 3.0) * r * r * r;
    let cavity = (lx - 2.0 * wall) * (ly - 2.0 * wall) * (lz - 2.0 * wall);
    for (name, c) in [
        ("origin", [0.0; 3]),
        ("far", [100_000.0, -200_000.0, 50_000.0]),
    ] {
        let b = block(c, [lx, ly, lz]);
        let s = shelled(&b, &[], wall).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!((solid_shells(&s), s.faces().len()), (2, 12), "{name} shell");
        let p = |x: f64, y: f64, z: f64| [c[0] + x, c[1] + y, c[2] + z];
        let edges = [
            p(0.5 * lx, 0.0, 0.0),
            p(0.5 * lx, 0.0, lz),
            p(0.5 * lx, ly, 0.0),
            p(0.5 * lx, ly, lz),
            p(0.0, 0.5 * ly, 0.0),
            p(0.0, 0.5 * ly, lz),
            p(lx, 0.5 * ly, 0.0),
            p(lx, 0.5 * ly, lz),
            p(0.0, 0.0, 0.5 * lz),
            p(0.0, ly, 0.5 * lz),
            p(lx, 0.0, 0.5 * lz),
            p(lx, ly, 0.5 * lz),
        ];
        let f = fillet(&s, &edges, r);
        assert_eq!(
            (solid_shells(&f), f.faces().len()),
            (2, 32),
            "{name} rounded"
        );
        near(name, vol(&f), outer - cavity, 1e-9);
        sound(name, &f);
    }
}

/// `shell_non_convex`: an L of a 60 x 40 x 10 base and a 20 x 40 x 40 tower, shelled 2 open at
/// the tower's top: 48000 less the L shrunk by 2, open upward, 56 36 6 + 16 36 32.
#[test]
fn shell_non_convex() {
    let l = union(
        &block([0.0; 3], [60.0, 40.0, 10.0]),
        &block([0.0; 3], [20.0, 40.0, 40.0]),
    );
    let s = shelled(&l, &[[10.0, 20.0, 40.0]], 2.0).unwrap();
    let outer = 60.0 * 40.0 * 10.0 + 20.0 * 40.0 * 30.0;
    let cavity = 56.0 * 36.0 * 6.0 + 16.0 * 36.0 * 32.0;
    near("open L", vol(&s), outer - cavity, 1e-9);
    sound("open L", &s);
}

/// The section of the rectangle from `(x0, y0)` to `(x1, y1)` at height `z`.
fn rect_at(z: f64, x0: f64, y0: f64, x1: f64, y1: f64) -> Section {
    Section::new(
        at([0.0, 0.0, z]),
        polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
    )
}

/// `shell_of_a_basin_past_its_rim_keeps_the_rim_solid`: a 100 x 60 x 30 slab with a tapered
/// pocket (60 x 46 at the top, 4 from the front, 40 x 20 at its floor 20 down) shelled from
/// below by t. The cavity is the slab shrunk by t (open at z = 0) less the pocket grown by t,
/// each sloped side moved out along its normal; past t of about 2.70 the front side's offset
/// passes the front wall's below the 4 mm rim, and the rim stays solid. The volume is a cubic
/// in z integrated by hand (SolidCraft's closed form, its values checked to 1e-12 here).
#[test]
fn shell_of_a_basin_past_its_rim_keeps_the_rim_solid() {
    let slab = block([0.0; 3], [100.0, 60.0, 30.0]);
    let pocket = with_cx(|cx| {
        scx_make::loft::loft(
            &[
                rect_at(30.0, 20.0, 4.0, 80.0, 50.0),
                rect_at(10.0, 30.0, 20.0, 70.0, 40.0),
            ],
            &Loft::new(),
            cx,
        )
        .unwrap()
        .body
    });
    let basin = cut(&slab, &pocket);
    let (r5, r164) = (5f64.sqrt(), 1.64f64.sqrt());
    let integral = |c: [f64; 3], lo: f64, hi: f64| {
        c[0] * (hi - lo)
            + c[1] * (hi * hi - lo * lo) / 2.0
            + c[2] * (fmath::powi(hi, 3) - fmath::powi(lo, 3)) / 3.0
    };
    let product = |w0: f64, h0: f64, h1: f64| [w0 * h0, w0 * h1 + h0, h1];
    let grown = |t: f64| {
        let (lo, hi, w0) = (10.0 - t, 30.0 - t, 30.0 + r5 * t);
        let full = product(w0, 7.0 + t * (r5 / 2.0 + r164), 1.3);
        let z0 = ((28.0 - r164 * t - t) / 0.8).clamp(lo, hi);
        integral(full, lo, z0) + integral(product(w0, 35.0 + (r5 / 2.0 - 1.0) * t, 0.5), z0, hi)
    };
    let volume = |t: f64| {
        100.0 * 60.0 * 30.0 - grown(0.0) - (100.0 - 2.0 * t) * (60.0 - 2.0 * t) * (30.0 - t)
            + grown(t)
    };
    near("basin", vol(&basin), 180_000.0 - grown(0.0), 1e-9);
    for (t, want) in [
        (1.0, 17_105.624_041_5),
        (4.0, 63_560.249_228_4),
        (6.0, 90_113.920_210_1),
    ] {
        assert!(
            rel(volume(t), want) < 1e-12,
            "the closed form at {t}: {}",
            volume(t)
        );
        let s = shelled(&basin, &[[50.0, 30.0, 0.0]], t).unwrap_or_else(|e| panic!("t {t}: {e:?}"));
        near(&format!("t {t}"), vol(&s), want, 1e-9);
        sound(&format!("t {t}"), &s);
        let c = centroid(&s);
        let (lo, hi) = reach_box(&s);
        assert!((0..3).all(|k| c[k] > lo[k] && c[k] < hi[k]), "{c:?}");
        assert!((c[0] - 50.0).abs() < 1e-6, "{c:?}");
    }
}

/// `shell_of_a_disc_rounded_smaller_than_the_wall`: an r 15, 5 thick disc with one circular
/// edge rounded 1.5, shelled by 1.6 and 2 open at either end: moved in by the wall the round
/// collapses to a sharp edge, so the cavity is the plain cylinder (15 - t)^2 pi (5 - t). The
/// round takes a corner of area r^2 (1 - pi/4) whose centroid is r (10 - 3 pi) / (3 (4 - pi))
/// in from the rim, swept round the axis (Pappus).
#[test]
fn shell_of_a_disc_rounded_smaller_than_the_wall() {
    let (rd, h, r) = (15.0, 5.0, 1.5);
    let disc = cylinder([0.0, 0.0, -h], [0.0, 0.0, 1.0], rd, h);
    let corner =
        r * r * (1.0 - PI / 4.0) * 2.0 * PI * (rd - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)));
    let (top, bottom) = ([0.0; 3], [0.0, 0.0, -h]);
    for (edge_z, open) in [(-h, top), (-h, bottom), (0.0, bottom)] {
        let rounded = fillet(&disc, &[[0.0, rd, edge_z]], r);
        let v0 = PI * rd * rd * h - corner;
        near("rounded disc", vol(&rounded), v0, 1e-9);
        for t in [1.6, 2.0] {
            let what = format!("round at z {edge_z}, t {t}");
            let s = shelled(&rounded, &[open], t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &s);
            near(
                &what,
                vol(&s),
                v0 - PI * fmath::powi(rd - t, 2) * (h - t),
                1e-9,
            );
        }
    }
}

/// `shell_with_cylindrical_faces`: a 100 x 60 x 30 box with its vertical edges rounded 6, shelled
/// 2 open at the top: (6000 - (4 - pi) 36) 30 - (96 56 - (4 - pi) 16) 28. A 60 square plate 10
/// thick with an r 12 boss to z = 30, shelled 2 open underneath: the cavity follows the boss,
/// 3600 10 + 144 pi 20 - (56 56 8 + 100 pi 20).
#[test]
fn shell_with_cylindrical_faces() {
    let b = block([0.0; 3], [100.0, 60.0, 30.0]);
    let r = fillet(
        &b,
        &[
            [0.0, 0.0, 15.0],
            [100.0, 0.0, 15.0],
            [100.0, 60.0, 15.0],
            [0.0, 60.0, 15.0],
        ],
        6.0,
    );
    let s = shelled(&r, &[[50.0, 30.0, 30.0]], 2.0).unwrap();
    let outer = (100.0 * 60.0 - (4.0 - PI) * 36.0) * 30.0;
    let cavity = (96.0 * 56.0 - (4.0 - PI) * 16.0) * 28.0;
    near("rounded box", vol(&s), outer - cavity, 1e-9);
    sound("rounded box", &s);
    let plate = block([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]);
    let boss = cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 12.0, 25.0);
    let pb = union(&plate, &boss);
    let s = shelled(&pb, &[[0.0, 0.0, 0.0]], 2.0).unwrap();
    let outer = 3600.0 * 10.0 + PI * 144.0 * 20.0;
    let cavity = 56.0 * 56.0 * 8.0 + PI * 100.0 * 20.0;
    near("plate with boss", vol(&s), outer - cavity, 1e-9);
    sound("plate with boss", &s);
}

/// The region of `segs` in the world's XZ plane (x along x, y along z) turned a whole turn
/// about z.
fn revolved(segs: Vec<Segment>) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    })
}

/// `shell_with_spherical_and_conical_faces`: a cylinder r 10, 20 high capped by a hemisphere (a
/// dome), shelled 1 open at the bottom: pi 100 20 + 2/3 pi 1000 - (pi 81 20 + 2/3 pi 729). A
/// cone frustum (radius 10 at z = 0, 5 at z = 10) shelled 1 open at its wide base: the side
/// moves in by sqrt 1.25 across (its normal leans 1/2 in 1 off level) and the top down by 1,
/// so the cavity is the frustum of radii 10 - sqrt 1.25 at z = 0 tapering by 1/2 per unit up
/// to z = 9. (SolidCraft only bounds this one between a tenth and six tenths of the frustum.)
#[test]
fn shell_with_spherical_and_conical_faces() {
    let dome = revolved(vec![
        Segment::line(p2(0.0, 0.0), p2(10.0, 0.0)),
        Segment::line(p2(10.0, 0.0), p2(10.0, 20.0)),
        Segment::arc(p2(0.0, 20.0), p2(10.0, 20.0), p2(0.0, 30.0), Sense::Forward),
        Segment::line(p2(0.0, 30.0), p2(0.0, 0.0)),
    ]);
    let s = shelled(&dome, &[[0.0, 0.0, 0.0]], 1.0).unwrap();
    let outer = PI * 100.0 * 20.0 + 2.0 / 3.0 * PI * 1000.0;
    let inner = PI * 81.0 * 20.0 + 2.0 / 3.0 * PI * 729.0;
    near("dome", vol(&s), outer - inner, 1e-9);
    sound("dome", &s);
    let frustum = revolved(polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [5.0, 10.0],
        [0.0, 10.0],
    ]));
    let v0 = PI * 10.0 / 3.0 * (100.0 + 50.0 + 25.0);
    near("frustum", vol(&frustum), v0, 1e-12);
    let s = shelled(&frustum, &[[0.0, 0.0, 0.0]], 1.0).unwrap();
    let (a, h) = (10.0 - 1.25f64.sqrt(), 9.0);
    let b = a - h / 2.0;
    let cavity = PI * h / 3.0 * (a * a + a * b + b * b);
    near("open frustum", vol(&s), v0 - cavity, 1e-9);
    sound("open frustum", &s);
}
