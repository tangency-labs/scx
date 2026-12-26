// Written for solidcorex. Apache-2.0.
//! Rows `PF9472`, `PF9473`: blends of exactly half the width of the face between them, and a hair
//! to either side of it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{edges_at, mm, vol};

/// Where a body stands: its frame's origin and axes.
#[derive(Clone, Copy)]
struct Place {
    at: [f64; 3],
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Place {
    fn new(at: [f64; 3], turn: f64, tilt: f64) -> Self {
        let ((s, c), (t, u)) = (fmath::sin_cos(turn), fmath::sin_cos(tilt));
        Self {
            at,
            x: Vec3::new(c, s, 0.0),
            y: Vec3::new(-s * u, c * u, t),
            z: Vec3::new(s * t, -c * t, u),
        }
    }

    fn put(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let v = self.x * x + self.y * y + self.z * z;
        [self.at[0] + v.x, self.at[1] + v.y, self.at[2] + v.z]
    }
}

/// The places looked at.
fn places() -> [(&'static str, Place); 3] {
    [
        ("plain", Place::new([0.0; 3], 0.0, 0.0)),
        ("tilted", Place::new([0.0; 3], 0.5, 0.3)),
        (
            "far tilted",
            Place::new([4096.0, -8192.1, 1000.3], 0.5, 0.3),
        ),
    ]
}

/// The prism of `ring` in (y, z) (counter-clockwise seen from +x) over x 0 to `long`, at `p`.
fn prism(ring: &[[f64; 2]], long: f64, p: &Place) -> Brep {
    let n = ring.len();
    let corners: Vec<Point3> = [0.0, long]
        .iter()
        .flat_map(|&x| {
            ring.iter().map(move |&[y, z]| {
                let [x, y, z] = p.put([x, y, z]);
                Point3::new(x, y, z)
            })
        })
        .collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
    crate::sc::with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// The settings a blend runs under: the proofs, and whether NURBS faces are read as the planes
/// they are.
#[derive(Clone, Copy, Debug)]
struct Under(Proofs, bool);

/// `asks` (each a list of picks, one call each) of `size` on `b`.
fn blends(b: &Brep, calls: &[Vec<EdgeId>], size: &Size, u: Under) -> Result<Made, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(u.0)
        .with_geometry_promotion_disabled(!u.1);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let (mut body, mut named) = (b.clone(), 0);
    for edges in calls {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: size.clone(),
            section,
        };
        let made = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)?;
        named += edges
            .iter()
            .filter(|e| made.made.iter().any(|m| m.edge() == **e))
            .count();
        body = made.done.body;
    }
    Ok(Made { body, named })
}

struct Made {
    body: Brep,
    /// The edges asked that a made face names.
    named: usize,
}

/// `calls` on `b` leave a clean body of `faces` faces with `want` taken off to `within`, every
/// asked edge named.
fn takes(
    case: &str,
    b: &Brep,
    calls: &[Vec<EdgeId>],
    size: &Size,
    u: Under,
    (want, within, faces): (f64, f64, usize),
) {
    let m = blends(b, calls, size, u).unwrap_or_else(|e| panic!("{case} {u:?}: {e}"));
    let off = vol(b) - vol(&m.body);
    assert!(
        (off - want).abs() < within,
        "{case} {u:?}: {off} for {want}"
    );
    assert_eq!(m.body.faces().count(), faces, "{case} {u:?}");
    let asked: usize = calls.iter().map(Vec::len).sum();
    assert_eq!(m.named, asked, "{case} {u:?}");
    crate::sc::sound(case, &m.body);
}

fn twin(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

const UNDER: [Under; 2] = [Under(Proofs::Prove, true), Under(Proofs::Sample, true)];

/// The area two equal chamfers of `d` take off the top of a section 10 wide whose walls lean out by
/// the slopes `l` and `r` (tangent of the lean), by clipping the polygon.
fn taken(d: f64, lean: [f64; 2]) -> f64 {
    let ring = section(lean);
    let mut left = ring.clone();
    for (k, a) in lean.into_iter().enumerate() {
        // the rails: d in along the top, d down along the wall
        let h = fmath::hypot(1.0, a);
        let (q, top) = if k == 0 {
            ([-a * d / h, -d / h], [d, 0.0])
        } else {
            ([10.0 + a * d / h, -d / h], [10.0 - d, 0.0])
        };
        let side = |p: [f64; 2]| {
            let s = (top[0] - q[0]) * (p[1] - q[1]) - (top[1] - q[1]) * (p[0] - q[0]);
            if k == 0 { -s } else { s }
        };
        let mut out = vec![];
        for i in 0..left.len() {
            let (p, n) = (left[i], left[(i + 1) % left.len()]);
            let (a, b) = (side(p), side(n));
            if a >= 0.0 {
                out.push(p);
            }
            if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
                let t = a / (a - b);
                out.push([p[0] + t * (n[0] - p[0]), p[1] + t * (n[1] - p[1])]);
            }
        }
        left = out;
    }
    shoelace(&ring) - shoelace(&left)
}

fn shoelace(p: &[[f64; 2]]) -> f64 {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            0.5 * (a[0] * b[1] - a[1] * b[0])
        })
        .sum()
}

/// The section in (y, z): 10 wide at the top, 20 high, its walls leaning out by the slopes.
fn section([l, r]: [f64; 2]) -> Vec<[f64; 2]> {
    vec![
        [-20.0 * l, -20.0],
        [10.0 + 20.0 * r, -20.0],
        [10.0, 0.0],
        [0.0, 0.0],
    ]
}

/// A box 10 wide, and one with a wall or both leaning out 20 degrees, both long edges of its top
/// chamfered by about half its width in one call: past 5 the two planes cross in a ridge under the
/// old top, by a hair as by much. Between about 5.000005 and 5.000013 each contact line stands one to
/// two resolutions from the other's, and the second cut was refused (row `PF9472`), with walls that
/// lean unlike for the order of the cuts too. The picks are given in both orders: cuts of one slope
/// keep the order asked.
#[test]
fn two_chamfers_a_hair_past_half_the_width_meet_in_a_ridge() {
    let a = fmath::tan(20f64.to_radians());
    let hairs = (0..6).map(|k| 5.000_005 + 1.7e-6 * f64::from(k));
    let sizes: Vec<f64> = [4.999_999_5, 5.0, 5.000_01, 5.01, 5.5, 7.0]
        .into_iter()
        .chain(hairs)
        .collect();
    let bodies = [
        ("box", [0.0; 2]),
        ("one", [a, 0.0]),
        ("other", [0.0, a]),
        ("both", [a, a]),
        ("in and out", [a, -a / 2.0]),
    ];
    for (name, lean) in bodies {
        for (at, p) in places() {
            let b = prism(&section(lean), 10.0, &p);
            let tops = edges_at(&b, &[p.put([5.0, 0.0, 0.0]), p.put([5.0, 10.0, 0.0])]);
            let turned: Vec<EdgeId> = tops.iter().rev().copied().collect();
            assert_ne!(tops, turned);
            for &d in &sizes {
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                let want = (10.0 * taken(d, lean), 1e-6, 7);
                for (order, picks) in [("as listed", &tops), ("reversed", &turned)] {
                    for u in UNDER {
                        let case = format!("{name} {at} {d} {order}");
                        takes(&case, &b, core::slice::from_ref(picks), &size, u, want);
                    }
                }
            }
        }
    }
}

/// The same two chamfers picked in two calls: the second is wider than what is left of the top.
/// (Sizes from about 5.000006 to 5.000013 are refused there, a fault of its own.)
#[test]
fn two_chamfers_in_two_calls_meet_in_the_same_ridge() {
    let a = fmath::tan(20f64.to_radians());
    for lean in [[0.0; 2], [a, 0.0], [a, a]] {
        for (at, p) in places() {
            let b = prism(&section(lean), 10.0, &p);
            let tops = edges_at(&b, &[p.put([5.0, 0.0, 0.0]), p.put([5.0, 10.0, 0.0])]);
            let calls: Vec<Vec<EdgeId>> = tops.iter().map(|e| vec![*e]).collect();
            for d in [5.0, 5.000_1, 6.0] {
                for u in UNDER {
                    let case = format!("{lean:?} {at} {d}");
                    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                    let want = (10.0 * taken(d, lean), 1e-5, 7);
                    takes(&case, &b, &calls, &size, u, want);
                }
            }
        }
    }
}

/// The figures of [`taken`] on paper: two triangles of `d^2 / 2` less, past 5, the triangle they
/// share, `(d - 5)^2` between upright walls; between walls leaning out 20 degrees each triangle is
/// `d^2 cos 20 / 2`.
#[test]
fn what_two_chamfers_take_is_the_two_triangles_less_what_they_share() {
    let a = fmath::tan(20f64.to_radians());
    let c = fmath::cos(20f64.to_radians());
    for d in [4.5_f64, 5.0, 5.000_01, 6.0] {
        let shared = (d - 5.0).max(0.0);
        assert!((taken(d, [0.0; 2]) - (d * d - shared * shared)).abs() < 1e-12);
    }
    assert!((taken(5.0, [a, a]) - 25.0 * c).abs() < 1e-12);
    assert!((taken(5.0, [a, 0.0]) - 12.5 * (1.0 + c)).abs() < 1e-12);
}

/// The four long edges of a square bar at half its width and a hair past it: rounds leave the rod,
/// chamfers the square on its corners, each past the half without the slivers the planes share.
#[test]
fn a_square_bar_s_long_edges_at_half_its_width_leave_a_rod_or_a_square() {
    let round = 4.0 - core::f64::consts::PI;
    let z = 30.0;
    for (at, p) in places() {
        let b = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0, z], [0.0, z]], 20.0, &p);
        let long = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]
            .map(|[x, y]| p.put([x, y, z / 2.0]));
        let long = edges_at(&b, &long);
        for d in [9.999_999, 10.0, 10.000_001, 10.000_01, 10.001] {
            let past: f64 = d - 10.0;
            let shared = 4.0 * past.max(0.0) * past.max(0.0);
            for u in UNDER {
                let case = format!("{z} {at} {d}");
                let size = Size::Chamfer(Chamfer::Equal(mm(d)));
                let want = ((2.0 * d * d - shared) * z, 1e-5, 6);
                takes(&case, &b, core::slice::from_ref(&long), &size, u, want);
                if d <= 10.0 {
                    let size = Size::Radius(mm(d));
                    let want = (round * d * d * z, 1e-6, 6);
                    takes(&case, &b, core::slice::from_ref(&long), &size, u, want);
                }
            }
        }
    }
}

/// Every edge of a cube and of a square bar at half the width: rounds leave the ball and the
/// capsule, chamfers the rhombic dodecahedron (a quarter of the cube, twelve faces) and the same
/// drawn out by 10 of the square on its corners.
/// Each edge asked names a face: an application takes a blend that names none for one that did
/// nothing (row `PF9473`).
#[test]
fn every_edge_at_half_the_width_leaves_the_ball_or_the_dodecahedron() {
    use core::f64::consts::PI;
    for (z, long) in [(20.0, 0.0), (30.0, 10.0)] {
        for (at, p) in places() {
            let b = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0, z], [0.0, z]], 20.0, &p);
            let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
            let ball = 4000.0 / 3.0 * PI + 100.0 * PI * long;
            for u in UNDER {
                let case = format!("{z} {at}");
                let faces = if long > 0.0 { 3 } else { 1 };
                let want = (400.0 * z - ball, 1e-6, faces);
                takes(
                    &case,
                    &b,
                    core::slice::from_ref(&all),
                    &Size::Radius(mm(10.0)),
                    u,
                    want,
                );
                let size = Size::Chamfer(Chamfer::Equal(mm(10.0)));
                let want = (400.0 * z - 2000.0 - 200.0 * long, 1e-6, 12);
                takes(&case, &b, core::slice::from_ref(&all), &size, u, want);
            }
        }
        // the same body on nets that are not read as planes: exact ones, as those of a tilted body
        // are not to the last digit (refused there)
        let p = Place::new([0.0; 3], 0.0, 0.0);
        let b = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0, z], [0.0, z]], 20.0, &p);
        let ball = 4000.0 / 3.0 * PI + 100.0 * PI * long;
        let net = twin(&b);
        let all: Vec<EdgeId> = net.edges().map(scx_brep::Edge::id).collect();
        let u = Under(Proofs::Prove, false);
        let want = (400.0 * z - ball, 1e-6, if long > 0.0 { 3 } else { 1 });
        takes("nets", &net, &[all], &Size::Radius(mm(10.0)), u, want);
    }
}

/// The size a larger round is refused naming builds: 10 on the cube of 20, for 10.001 and 12.
#[test]
fn a_cube_s_round_past_half_its_side_names_the_ball_s() {
    let p = Place::new([0.0; 3], 0.0, 0.0);
    let b = prism(
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]],
        20.0,
        &p,
    );
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let ball = 8000.0 - 4000.0 / 3.0 * core::f64::consts::PI;
    for u in UNDER {
        for r in [10.001, 12.0] {
            let Err(e) = blends(&b, core::slice::from_ref(&all), &Size::Radius(mm(r)), u) else {
                panic!("{r} built");
            };
            let InsertError::TooLarge { fits, .. } = e else {
                panic!("{r}: {e:?}");
            };
            assert!((fits - 10.0).abs() < 1e-9, "{r}: {fits}");
            let size = Size::Radius(mm(fits));
            takes(
                "named",
                &b,
                core::slice::from_ref(&all),
                &size,
                u,
                (ball, 1e-6, 1),
            );
        }
    }
}
