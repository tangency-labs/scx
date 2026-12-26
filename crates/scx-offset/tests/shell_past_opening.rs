// Written for solidcorex. Apache-2.0.
//! An inset shell open on a plane the body passes through, where an edge's inset passes that
//! plane (the pin's solidcore#3454, `past_opening`; SolidCraft's `fuzz_seed_158_shell`, row
//! PF4621): the box 27.5 x 57.5 x 10 less a cylinder r 5 along x about (y, z) = (0, -2.5)
//! from x = 25, a tower 7.5 x 22.5 x 25 on top, and a cylinder r 3.75 along y about
//! (x, z) = (27.5, -2.5) for y in [0, 17.5], shelled open at its bottom (z = 0).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Axis, Point3, Vec3};
use scx_offset::{Join, shell};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A cylinder framed as SolidCraft frames one on an axis along x (`along_y` false) or y: the
/// seam turned 0.6131 from the frame's x (+y for x, -x for y) towards z.
fn lying(base: [f64; 3], r: f64, h: f64, along_y: bool) -> Brep {
    let (ex, n) = if along_y {
        (Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
    } else {
        (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
    };
    let ey = Vec3::new(0.0, 0.0, 1.0);
    let (s, k) = (scx_num::fmath::sin(0.6131), scx_num::fmath::cos(0.6131));
    let frame = Frame::new(Point3::new(base[0], base[1], base[2]), n, ex * k + ey * s).unwrap();
    scx_make::cylinder(
        &frame,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn part() -> (Brep, FaceId) {
    let b = block([0.0; 3], [27.5, 57.5, 10.0]);
    let b = op(
        &b,
        &lying([25.0, 0.0, -2.5], 5.0, 17.5, false),
        BooleanOp::Subtract,
    );
    let b = op(
        &b,
        &block([12.5, 25.0, 0.0], [7.5, 22.5, 25.0]),
        BooleanOp::Union,
    );
    let b = op(
        &b,
        &lying([27.5, 0.0, -2.5], 3.75, 17.5, true),
        BooleanOp::Union,
    );
    let bottom = b
        .faces()
        .find(|f| {
            let bx = f.bounding_box().unwrap();
            bx.min_at(Axis::Z).abs() < 1e-3 && bx.max_at(Axis::Z).abs() < 1e-3
        })
        .unwrap()
        .id();
    (b, bottom)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cavity of [`part`] shelled `t` inward open at its bottom, by the mitred construction:
/// each piece's faces move `t` into the material, so the cavity is ((box inset, from the open
/// plane z = 0) u (tower inset)) less the cut cylinder grown to r 5 + t from x = 25 - t, u the
/// join cylinder shrunk to r 3.75 - t for y in [t, 17.5 - t] (the pin's
/// `crossed_cylinders_cavity`). It lies inside the body.
fn cavity(t: f64) -> Brep {
    let inside = block([t, t, 0.0], [27.5 - 2.0 * t, 57.5 - 2.0 * t, 10.0 - t]);
    let tower = block(
        [12.5 + t, 25.0 + t, 1.0],
        [7.5 - 2.0 * t, 22.5 - 2.0 * t, 24.0 - t],
    );
    let q = op(&inside, &tower, BooleanOp::Union);
    let q = op(
        &q,
        &lying([25.0 - t, 0.0, -2.5], 5.0 + t, 20.0, false),
        BooleanOp::Subtract,
    );
    op(
        &q,
        &lying([27.5, t, -2.5], 3.75 - t, 17.5 - 2.0 * t, true),
        BooleanOp::Union,
    )
}

/// Past a wall of 1/8 the offset of the edge between the notch's end wall and the join
/// cylinder, x = 25 - t, z = -2.5 + sqrt((3.75 - t)^2 - (2.5 + t)^2), passes below the open
/// plane z = 0: an offset of the whole body changes topology there and was refused. The body
/// is cut at the plane, each side's cavity made apart (the side below has its insets ended
/// on the plane, the pin's `opening_cuts_again`) and the two united. Each wall from 0.05 to
/// 0.62 (where the two insets stop meeting; the pin builds the same range) shells to a
/// Full-clean solid whose volume is the body's less the mitred cavity's, in one shell.
#[test]
fn crossed_cylinders_shell_past_the_wall_where_their_edge_dips_below_the_open_face() {
    let (body, bottom) = part();
    for t in [0.05, 0.1, 0.124, 0.126, 0.2, 0.3, 0.375, 0.5, 0.62] {
        let expected = vol(&body) - vol(&cavity(t));
        let done = with_cx(|cx| shell(&body, &[bottom], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {t}: {e}"));
        let class = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "wall {t}");
        let v = vol(&done.body);
        assert!(
            (v - expected).abs() <= 1e-9 * expected,
            "wall {t}: {v} against {expected}"
        );
        // one shell bounds the material: the outer wall and the cavity's meet along the
        // opening's rim, so the faces form one connected sheet (scx's `shells` also counts
        // the outside region's side of it, so the body has two in all)
        let solid: usize = done
            .body
            .regions()
            .filter(|r| r.is_solid())
            .map(|r| r.shells().count())
            .sum();
        assert_eq!(solid, 1, "wall {t}");
    }
}

/// The same part turned about x by the angle of 3-4-5: a boss crosses the notch's mouth, and the
/// cavity in it lies in the notch's grown cylinder, a wall off the notch's own face, so nothing is
/// missing there and the shell is the same.
#[test]
fn crossed_cylinders_shell_the_same_when_turned() {
    let (body, bottom) = part();
    let doc = Document::with_resolution(body.resolution());
    let turn = scx_num::math::Affine::from_axes(
        Vec3::X,
        Vec3::new(0.0, 0.8, -0.6),
        Vec3::new(0.0, 0.6, 0.8),
        Point3::ORIGIN,
    );
    let mut d = body.edit();
    d.transform(&turn, &doc).unwrap();
    let turned = d.finish(&doc).map(|(b, _)| b).unwrap();
    // between 0.126 and 0.5 the turned part is refused before this is asked (a loop crossing itself)
    for t in [0.05, 0.1, 0.124, 0.62] {
        let expected = vol(&body) - vol(&cavity(t));
        let done = with_cx(|cx| shell(&turned, &[bottom], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {t}: {e}"));
        let v = vol(&done.body);
        assert!(
            (v - expected).abs() <= 1e-9 * expected,
            "wall {t}: {v} against {expected}"
        );
    }
}
