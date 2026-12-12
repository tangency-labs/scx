// Written for solidcorex. Apache-2.0.
//! SolidCraft's boolean property tests (`crates/kernel-solidcore/tests/boolean_props.rs`,
//! PF3018 batch B10) and the shrunk cases they found, restated over scx's boolean. SolidCraft
//! drew its inputs with proptest; here each property runs over a fixed sample of the same grid
//! (a seeded generator, so a failure names its case), and each shrunk case keeps its inputs.
//! Every result must be sound under the full check (SolidCraft's `validity()`), and where the
//! answer has a closed form (boxes' overlaps, contact along a line, a half disc) it is held to
//! it as well as to SolidCraft's invariants (inclusion-exclusion, scale invariance).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::Brep;

use crate::sc::b10::{box_solid, cylinder, rel, shells, sound, sphere, try_run, vol};

/// SolidCraft's relative volume tolerance for its invariants (`fuzz::boolean_case`'s 0.2 %).
const REL: f64 = 2e-3;

const OPS: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract];

#[derive(Clone, Copy, Debug)]
enum Prim {
    Box {
        at: [f64; 3],
        size: [f64; 3],
    },
    Cyl {
        at: [f64; 3],
        axis: usize,
        r: f64,
        h: f64,
    },
    Sph {
        at: [f64; 3],
        r: f64,
    },
}

impl Prim {
    fn body(self) -> Brep {
        match self {
            Self::Box { at, size } => {
                box_solid(at, [at[0] + size[0], at[1] + size[1], at[2] + size[2]])
            }
            Self::Cyl { at, axis, r, h } => {
                let mut d = [0.0; 3];
                d[axis] = 1.0;
                cylinder(at, d, r, h)
            }
            Self::Sph { at, r } => sphere(at, r),
        }
    }

    fn scaled(self, k: f64) -> Self {
        match self {
            Self::Box { at, size } => Self::Box {
                at: at.map(|x| x * k),
                size: size.map(|x| x * k),
            },
            Self::Cyl { at, axis, r, h } => Self::Cyl {
                at: at.map(|x| x * k),
                axis,
                r: r * k,
                h: h * k,
            },
            Self::Sph { at, r } => Self::Sph {
                at: at.map(|x| x * k),
                r: r * k,
            },
        }
    }
}

/// The volume of `op` on `a` and `b` (none left is 0), the result sound.
fn run(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> f64 {
    run_checked(a, b, op, what, true)
}

/// [`run`], the result's soundness asked only where `checked`.
fn run_checked(a: &Brep, b: &Brep, op: BooleanOp, what: &str, checked: bool) -> f64 {
    try_run(a, b, op).map_or(0.0, |body| {
        if checked {
            sound(&format!("{what}: {op:?}"), &body);
        }
        vol(&body)
    })
}

fn close(x: f64, y: f64, scale: f64) -> bool {
    (x - y).abs() <= REL * scale.max(1e-9)
}

/// Inclusion-exclusion: `V(A u B) + V(A n B) = V(A) + V(B)` and `V(A - B) = V(A) - V(A n B)`.
/// Returns the three volumes (union, intersect, cut).
fn identity(a: Prim, b: Prim) -> [f64; 3] {
    identity_checked(a, b, true)
}

/// [`identity`], the results' soundness asked only where `checked`.
fn identity_checked(a: Prim, b: Prim, checked: bool) -> [f64; 3] {
    let what = format!("{a:?} with {b:?}");
    let (ba, bb) = (a.body(), b.body());
    let (va, vb) = (vol(&ba), vol(&bb));
    let [vu, vi, vc] = OPS.map(|op| run_checked(&ba, &bb, op, &what, checked));
    assert!(
        close(vu + vi, va + vb, va + vb),
        "{what}: union + intersect {} vs A + B {}",
        vu + vi,
        va + vb
    );
    assert!(
        close(vc, va - vi, va + vb),
        "{what}: cut {vc} vs A - I {}",
        va - vi
    );
    [vu, vi, vc]
}

/// Every operation on `a` and `b` scaled by `k` is the one at scale 1, times `k^3`.
fn scale(a: Prim, b: Prim, k: f64) {
    scale_checked(a, b, k, true);
}

/// [`scale`], the results' soundness asked only where `checked`.
fn scale_checked(a: Prim, b: Prim, k: f64, checked: bool) {
    let what = format!("{a:?} with {b:?} at scale {k}");
    let (ba, bb) = (a.body(), b.body());
    let (ka, kb) = (a.scaled(k).body(), b.scaled(k).body());
    let s = vol(&ba) + vol(&bb);
    for op in OPS {
        let one = run_checked(&ba, &bb, op, &what, checked);
        let big = run_checked(&ka, &kb, op, &what, checked) / (k * k * k);
        assert!(
            close(one, big, s),
            "{what}: {op:?} at scale 1 {one}, scaled {big}"
        );
    }
}

/// A seeded generator of grid coordinates (SolidCraft's `grid()`: multiples of 2.5 from 0 to
/// 30) and sizes (`grid_size()`: 5 to 30).
struct Grid(u64);

impl Grid {
    fn next(&mut self, n: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) % n
    }

    #[allow(clippy::cast_precision_loss)]
    fn coord(&mut self) -> f64 {
        self.next(13) as f64 * 2.5
    }

    #[allow(clippy::cast_precision_loss)]
    fn size(&mut self) -> f64 {
        (2 + self.next(11)) as f64 * 2.5
    }
}

/// SolidCraft's `box_box_exact`: two boxes on the grid (coincident faces, shared edges and
/// corners come up often) against their closed-form overlap: the intersect is the overlap,
/// the cut the first less it, the union both less it (boxes touching along an edge or at a
/// corner only are the two solids touching there).
#[test]
fn box_box_exact() {
    let mut g = Grid(0xB10);
    for case in 0..48 {
        let (a, sa) = ([0; 3].map(|_| g.coord()), [0; 3].map(|_| g.size()));
        let (b, sb) = ([0; 3].map(|_| g.coord()), [0; 3].map(|_| g.size()));
        let overlap: f64 = (0..3)
            .map(|i| ((a[i] + sa[i]).min(b[i] + sb[i]) - a[i].max(b[i])).max(0.0))
            .product();
        let what = format!("case {case}: {a:?} {sa:?}, {b:?} {sb:?}");
        let (ba, bb) = (
            Prim::Box { at: a, size: sa }.body(),
            Prim::Box { at: b, size: sb }.body(),
        );
        let (va, vb) = (sa.iter().product::<f64>(), sb.iter().product::<f64>());
        let s = va + vb;
        let tight = |x: f64, y: f64| (x - y).abs() <= 1e-9 * s;
        let vi = run(&ba, &bb, BooleanOp::Intersect, &what);
        assert!(tight(vi, overlap), "{what}: intersect {vi} vs {overlap}");
        let vc = run(&ba, &bb, BooleanOp::Subtract, &what);
        assert!(
            tight(vc, va - overlap),
            "{what}: cut {vc} vs {}",
            va - overlap
        );
        let vu = run(&ba, &bb, BooleanOp::Union, &what);
        assert!(
            tight(vu, s - overlap),
            "{what}: union {vu} vs {}",
            s - overlap
        );
    }
}

/// SolidCraft's `face_touching_boxes_fuse`: a boss on the grid standing on a 30 x 30 x 5
/// plate fuses with it into the sum of the two (the most common join in real parts).
#[test]
fn face_touching_boxes_fuse() {
    let mut g = Grid(0xF05E);
    let plate = Prim::Box {
        at: [0.0; 3],
        size: [30.0, 30.0, 5.0],
    }
    .body();
    for case in 0..32 {
        let (x, y) = (g.coord().min(27.5), g.coord().min(27.5));
        let size = [g.size(), g.size(), g.size()];
        let what = format!("case {case}: boss at ({x}, {y}) of {size:?}");
        let boss = Prim::Box {
            at: [x, y, 5.0],
            size,
        }
        .body();
        let want = 4500.0 + size.iter().product::<f64>();
        let vu = run(&plate, &boss, BooleanOp::Union, &what);
        assert!(rel(vu, want) < 1e-12, "{what}: {vu} vs {want}");
    }
}

/// SolidCraft's `edge_only_box_contact_is_scale_invariant`: boxes meeting along the edge
/// y = 30, z = 20 only, at scales 0.05, 1 and 40 either way round; they share no volume.
#[test]
fn edge_only_box_contact_is_scale_invariant() {
    let a = Prim::Box {
        at: [0.0, 15.0, 7.5],
        size: [7.5, 15.0, 12.5],
    };
    let b = Prim::Box {
        at: [0.0, 30.0, 20.0],
        size: [5.0; 3],
    };
    let [vu, vi, vc] = identity(a, b);
    assert!(vi == 0.0 && rel(vu, 1406.25 + 125.0) < 1e-12 && rel(vc, 1406.25) < 1e-12);
    for k in [0.05, 1.0, 40.0] {
        scale(a, b, k);
        scale(b, a, k);
    }
}

/// SolidCraft's `cylinder_resting_on_a_box_edge_is_scale_invariant`: a cylinder lying along a
/// box's top edge, tangent there to the box's top face, at scales up to 1000 either way
/// round (SolidCraft's kernel once took the faces a step off the edge for parallel, then for
/// one surface). They touch along a line only: no common volume.
#[test]
fn cylinder_resting_on_a_box_edge_is_scale_invariant() {
    let a = Prim::Cyl {
        at: [0.0, 2.5, 15.0],
        axis: 1,
        r: 7.5,
        h: 25.0,
    };
    let b = Prim::Box {
        at: [0.0; 3],
        size: [5.0, 5.0, 7.5],
    };
    let va = PI * 7.5 * 7.5 * 25.0;
    let [vu, vi, vc] = identity(a, b);
    assert!(
        vi == 0.0 && rel(vu, va + 187.5) < 1e-9 && rel(vc, va) < 1e-9,
        "{vu} {vi} {vc}"
    );
    for k in [0.05, 1.0, 40.0, 100.0, 1000.0] {
        scale(a, b, k);
        scale(b, a, k);
    }
}

/// The two cylinders of SolidCraft's `cylinders_touching_along_a_line_are_scale_invariant`:
/// side by side, touching along the line x = 7.5, z = 0.
fn touching_cylinders() -> (Prim, Prim) {
    let cyl = |x: f64, y: f64| Prim::Cyl {
        at: [x, y, 0.0],
        axis: 1,
        r: 7.5,
        h: 25.0,
    };
    (cyl(0.0, 0.0), cyl(15.0, 2.5))
}

/// SolidCraft's `cylinders_touching_along_a_line_are_scale_invariant`, its volumes: two
/// cylinders side by side touching along a line, at 100x and 1000x either way round
/// (SolidCraft's kernel once took their faces for one surface there). No common volume; the
/// results' soundness is [`cylinders_touching_along_a_line_are_sound`].
#[test]
fn cylinders_touching_along_a_line_are_scale_invariant() {
    let (a, b) = touching_cylinders();
    let v = PI * 7.5 * 7.5 * 25.0;
    let [vu, vi, vc] = identity_checked(a, b, false);
    assert!(
        vi == 0.0 && rel(vu, 2.0 * v) < 1e-9 && rel(vc, v) < 1e-9,
        "{vu} {vi} {vc}"
    );
    for k in [100.0, 1000.0] {
        scale_checked(a, b, k, false);
        scale_checked(b, a, k, false);
    }
}

/// The strict half of SolidCraft's `cylinders_touching_along_a_line_are_scale_invariant`: each
/// result sound under the full check. The touch line ends inside both walls (the cylinders are
/// offset 2.5 along their axes, the seams off the line), so the union slits each wall along
/// it (PF3056): two solids sharing one edge of four fins, as boxes touching along an edge
/// share theirs ([`edge_only_box_contact_is_scale_invariant`]), at every scale and either way
/// round.
#[test]
fn cylinders_touching_along_a_line_are_sound() {
    let (a, b) = touching_cylinders();
    let v = 2.0 * PI * 7.5 * 7.5 * 25.0;
    for k in [1.0, 100.0, 1000.0] {
        for (x, y) in [(a, b), (b, a)] {
            // the volumes against scale 1's (inclusion-exclusion is the test above's)
            if k > 1.0 {
                scale_checked(x, y, k, false);
            }
            let (kx, ky) = (x.scaled(k).body(), y.scaled(k).body());
            let what = format!("{x:?} with {y:?} at scale {k}");
            for op in [BooleanOp::Intersect, BooleanOp::Subtract] {
                run(&kx, &ky, op, &what);
            }
            let u = try_run(&kx, &ky, BooleanOp::Union).unwrap();
            sound(&what, &u);
            let fours = u.edges().filter(|e| e.fins().len() == 4).count();
            assert_eq!((shells(&u), fours), (2, 1), "{what}");
            assert!(rel(vol(&u), v * k * k * k) < 1e-9, "{what}: {}", vol(&u));
        }
    }
}

/// `f` over `[a, b]` by Simpson's rule on `n` panels (`n` even).
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// SolidCraft's `generic_box_cylinder_intersect`: a box and an upright cylinder in general
/// position whose common part is a sliver 0.5 thick (SolidCraft's kernel once refused it as
/// an implausible volume). Inclusion-exclusion, and the common part the box's rectangle within
/// the disc (integrated across x) times their common height.
#[test]
fn generic_box_cylinder_intersect() {
    let (at, size) = (
        [
            11.483_767_761_089_219,
            4.801_612_107_504_224,
            3.631_347_646_761_178_7,
        ],
        [4.789_088_988_834_864, 3.0, 10.419_335_961_063_835],
    );
    let (c, r, h) = (
        [
            29.248_063_273_287_9,
            8.368_328_946_148_5,
            6.947_922_225_984_966,
        ],
        13.502_884_497_756_853,
        19.719_218_725_477_496,
    );
    let [_, vi, _] = identity(
        Prim::Box { at, size },
        Prim::Cyl {
            at: c,
            axis: 2,
            r,
            h,
        },
    );
    let (y0, y1) = (at[1], at[1] + size[1]);
    let chord = |x: f64| {
        let w = (r * r - (x - c[0]) * (x - c[0])).max(0.0).sqrt();
        ((c[1] + w).min(y1) - (c[1] - w).max(y0)).max(0.0)
    };
    // the disc's edge enters the box's x range: integrate from where it does
    let x_in = c[0] - r;
    let (x0, x1) = (at[0].max(x_in), at[0] + size[0]);
    let area = simpson(chord, x0, x1, 200_000);
    let z = (at[2] + size[2]).min(c[2] + h) - at[2].max(c[2]);
    let want = area * z;
    assert!(rel(vi, want) < 1e-6, "{vi} vs {want}");
}

/// SolidCraft's `grid_sphere_box_union_is_sound` (#1648): a ball touching a box's bottom edge,
/// so the union has a face pinched to a point there.
#[test]
fn grid_sphere_box_union_is_sound() {
    identity(
        Prim::Sph {
            at: [2.5, 15.0, 27.5],
            r: 12.5,
        },
        Prim::Box {
            at: [0.0, 0.0, 17.5],
            size: [5.0, 7.5, 5.0],
        },
    );
}

/// SolidCraft's `grid_small_sphere_thin_box_union_is_sound`: a small ball on top of a thin box,
/// a patch of it out past the box's side by less than SolidCraft's tolerance.
#[test]
fn grid_small_sphere_thin_box_union_is_sound() {
    identity(
        Prim::Sph {
            at: [20.0, 10.0, 27.5],
            r: 3.75,
        },
        Prim::Box {
            at: [15.0, 0.0, 22.5],
            size: [7.5, 20.0, 5.0],
        },
    );
}

/// SolidCraft's `half_cylinder_intersection_scales_with_the_solid`: a box takes half a
/// cylinder's disc across 10 of its height: the overlap `pi 2.5^2 10 / 2`, at scale 1 and
/// after a scale that makes the radius 0.125.
#[test]
fn half_cylinder_intersection_scales_with_the_solid() {
    let overlap = PI * 2.5 * 2.5 * 10.0 / 2.0;
    let cyl = PI * 2.5 * 2.5 * 17.5;
    let bx = 12.5 * 5.0 * 10.0;
    for k in [1.0, 0.05] {
        let a = Prim::Cyl {
            at: [12.5, 5.0, 5.0],
            axis: 2,
            r: 2.5,
            h: 17.5,
        }
        .scaled(k)
        .body();
        let b = Prim::Box {
            at: [10.0, 5.0, 7.5],
            size: [12.5, 5.0, 10.0],
        }
        .scaled(k)
        .body();
        for (op, want) in [
            (BooleanOp::Union, cyl + bx - overlap),
            (BooleanOp::Intersect, overlap),
            (BooleanOp::Subtract, cyl - overlap),
        ] {
            let got = try_run(&a, &b, op).unwrap_or_else(|| panic!("{op:?} at scale {k} is empty"));
            sound(&format!("{op:?} at scale {k}"), &got);
            let v = vol(&got) / (k * k * k);
            assert!(rel(v, want) < 1e-9, "{op:?} at scale {k}: {v} vs {want}");
        }
    }
}
