// Written for solidcorex. Apache-2.0.
//! The offset, shell and local scenarios of the pin move of research 80 `PM1-8c-d` (row
//! PF119), each against its closed form:
//!
//! - #25306 (#9347): a plate's spline wall (one cubic Bezier bump, extruded, leaning in
//!   over its neighbours) moved along its normal, out and in.
//! - #25417 (solidcraft#25355): a block's bottom moved past two pins that touch exactly.
//! - #25205 (solidcraft#25011): a turned square pad shelled closed at a wall of exactly half
//!   its width, wherever it stands.
//! - #25243 (solidcraft#25015): a slab with a turned pad overhanging its edge, shelled, split
//!   or not.
//! - #25614 (solidcraft#24852): a plate with one rounded end shelled open at a flat side,
//!   past the wall at which the arc's inset still reaches the opening.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, move_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::{acos, asin, atan2, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn frame(o: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [1.0, 0.0, 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn extruded(outer: Vec<Segment>, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &up([0.0; 3]),
        Span::new(mm(0.0), mm(height)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The plane face through `p` square to `n`.
fn plane_face(b: &Brep, p: [f64; 3], n: [f64; 3]) -> Option<FaceId> {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
}

/// The 32-point Gauss-Legendre rule on `[a, b]` of `f`, in 16 pieces.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 32;
    let mut nodes = [(0.0, 0.0); N / 2];
    for (i, node) in nodes.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let mut x = cos(PI * (i as f64 + 0.75) / (N as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                #[allow(clippy::cast_precision_loss)]
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            #[allow(clippy::cast_precision_loss)]
            let n = N as f64;
            dp = n * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        *node = (x, 2.0 / ((1.0 - x * x) * dp * dp));
    }
    let pieces = 16;
    let h = (b - a) / f64::from(pieces);
    let mut sum = 0.0;
    for j in 0..pieces {
        let (lo, hi) = (a + h * f64::from(j), a + h * f64::from(j + 1));
        let (half, mid) = (0.5 * (hi - lo), 0.5 * (hi + lo));
        for &(x, w) in &nodes {
            sum += w * half * (f(mid + half * x) + f(mid - half * x));
        }
    }
    sum
}

// ------------------------------------------------------------------- #25306

/// The bump's control points: the cubic Bezier on (-10, 0), (-5, 10), (5, 10), (10, 0). Its
/// tangent turns from (1, 2) to (1, -2), within an open half turn, so it is one segment and
/// its wall one face; it leans in from the side y = 0 at both ends.
const BUMP: [[f64; 2]; 4] = [[-10.0, 0.0], [-5.0, 10.0], [5.0, 10.0], [10.0, 0.0]];

/// A 60 x 20 plate 5 thick (x from -30 to 30, y from -20 to 0) with the bump [`BUMP`] on its
/// side y = 0, its wall one NURBS face (an extruded cubic).
fn plate_with_a_bezier_bump() -> Brep {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    extruded(
        vec![
            Segment::line(p([10.0, 0.0]), p([30.0, 0.0])),
            Segment::line(p([30.0, 0.0]), p([30.0, -20.0])),
            Segment::line(p([30.0, -20.0]), p([-30.0, -20.0])),
            Segment::line(p([-30.0, -20.0]), p([-30.0, 0.0])),
            Segment::line(p([-30.0, 0.0]), p([-10.0, 0.0])),
            Segment::Cubic {
                start: p(BUMP[0]),
                c1: p(BUMP[1]),
                c2: p(BUMP[2]),
                end: p(BUMP[3]),
            },
        ],
        5.0,
    )
}

/// The bump's parallel at `d` (outward: up) at `t`, as `(y, dx/dt)`: `O = B + d N`, `N` the
/// unit normal `B'` turned a quarter turn counter-clockwise, and `O' = B' (1 - d k)`, `k` the
/// signed curvature `(B' x B'') / |B'|^3`. The cubic's own polynomial at every `t`, inside
/// `[0, 1]` or past it: the continuation of a one-span NURBS face by its end pieces.
fn bump_parallel(d: f64, t: f64) -> (f64, f64, f64) {
    let [p0, p1, p2, p3] = BUMP;
    let s = 1.0 - t;
    let leg = |a: [f64; 2], b: [f64; 2]| [b[0] - a[0], b[1] - a[1]];
    let (l0, l1, l2) = (leg(p0, p1), leg(p1, p2), leg(p2, p3));
    let b = |i: usize| {
        s * s * s * p0[i] + 3.0 * s * s * t * p1[i] + 3.0 * s * t * t * p2[i] + t * t * t * p3[i]
    };
    let b1 = |i: usize| 3.0 * (s * s * l0[i] + 2.0 * s * t * l1[i] + t * t * l2[i]);
    let b2 = |i: usize| 6.0 * (s * (l1[i] - l0[i]) + t * (l2[i] - l1[i]));
    let (x1, y1, x2, y2) = (b1(0), b1(1), b2(0), b2(1));
    let speed = hypot(x1, y1);
    let k = (x1 * y2 - y1 * x2) / (speed * speed * speed);
    (
        b(1) + d * x1 / speed,
        x1 * (1.0 - d * k),
        b(0) - d * y1 / speed,
    )
}

/// #25306 (#9347): the bump's wall moved along its normal by `d`, out (up) and in, below its
/// least radius of curvature (about 8.4, at its middle). The parallel meets the side y = 0
/// inside the bump's span or on its continuation past an end, at the `t` where its height
/// is 0 (bisection from the middle; the bump is its own mirror image in x = 0, so the other
/// meeting is at `1 - t`). The section is the plate, 1200, and the integral of `y dx` along
/// the parallel between the two (Green). The net is fitted within the document's
/// approximation tolerance of the parallel, over a wall of at most 60 x 5.
#[test]
fn a_spline_wall_leaning_in_moves_onto_its_parallel() {
    let h = 5.0;
    let b = plate_with_a_bezier_bump();
    let under = |d: f64| {
        let (mut low, mut high) = (-0.25, 0.5);
        assert!(bump_parallel(d, low).0 < 0.0 && bump_parallel(d, high).0 > 0.0);
        for _ in 0..80 {
            let mid = 0.5 * (low + high);
            if bump_parallel(d, mid).0 < 0.0 {
                low = mid;
            } else {
                high = mid;
            }
        }
        integral(high, 1.0 - high, |t| {
            let (y, dx, _) = bump_parallel(d, t);
            y * dx
        })
    };
    assert!(
        rel(vol(&b), h * (1200.0 + under(0.0))) < 1e-9,
        "{}",
        vol(&b)
    );
    let wall = bump(&b);
    assert_eq!(wall.len(), 1);
    let slack = Document::default().resolution().approx().mm() * 60.0 * h;
    let mut fails = Vec::new();
    for d in [0.5, 2.0, -0.5, -2.0] {
        let want = h * (1200.0 + under(d));
        match with_cx(|cx| move_faces(&b, &wall, Motion::Offset(mm(d)), cx)) {
            Err(e) => fails.push(format!("moved {d}: {e:?}")),
            Ok(done) => {
                let got = vol(&done.body);
                if class(&done.body) != Class::Solid || (got - want).abs() > slack + 1e-9 * want {
                    fails.push(format!("moved {d}: {got} vs {want} within {slack}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The bump's faces: those not on a plane.
fn bump(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The bump plate shelled to a closed cavity 0.5 inside under `proofs`: a body offset whole,
/// whose bump wall's offset is a net (row PF3762: the route a net is sampled on under
/// `Proofs::Defer`, as the pin's shell samples its sheets with "Certify geometry" off).
fn shelled_bump(b: &Brep, proofs: Proofs) -> (Brep, Settings) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = shell(b, &[], mm(-0.5), Join::Extend, &mut cx).unwrap().body;
    (body, settings)
}

/// PF2852: the bump's wall offset in a shell under `Proofs::Defer` goes on the pin's sampled
/// fit of its offset (row PF2827, `Owed::OffsetFit`), and the net is the face itself, so no
/// record of its surface carries the fit's distance; the deferral is noted on the face and
/// settled on one of its edges, where `op::deferred` lists it. Under Prove the same shell
/// lists nothing, and the deferred body's volume is within the same slack of the proved one's.
/// (Moved from `offset_faces` to a shell by row PF3762: the local offset fits its nets
/// certified under every proofs mode, as the pin's never samples one.)
#[test]
fn a_deferred_offset_net_is_listed_by_op_deferred() {
    let h = 5.0;
    let b = plate_with_a_bezier_bump();
    let (proved, _) = shelled_bump(&b, Proofs::Prove);
    assert!(scx_brep::op::deferred(&proved).is_empty());
    let (deferred, _) = shelled_bump(&b, Proofs::Defer);
    let owed: Vec<Owed> = scx_brep::op::deferred(&deferred)
        .into_iter()
        .map(|(_, o)| o)
        .collect();
    assert!(owed.contains(&Owed::OffsetFit), "{owed:?}");
    assert_eq!(class(&deferred), Class::Solid);
    let slack = Document::default().resolution().approx().mm() * 60.0 * h;
    assert!(
        (vol(&deferred) - vol(&proved)).abs() <= 2.0 * slack,
        "{} vs {}",
        vol(&deferred),
        vol(&proved)
    );
}

/// Row PF3762: the bump's wall offset by `offset_faces` (the pin's local offset, which never
/// samples a net) is fitted certified under `Proofs::Defer` and `Proofs::Sample` as under
/// Prove: no `Owed::OffsetFit` deferred, the same volume.
#[test]
fn a_local_offset_fits_its_net_certified_under_every_proofs_mode() {
    let b = plate_with_a_bezier_bump();
    let wall = bump(&b);
    let run = |proofs: Proofs| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks: Vec<(FaceId, Length)> = wall.iter().map(|&f| (f, mm(0.5))).collect();
        offset_faces(&b, &asks, Join::Extend, &mut cx).unwrap().body
    };
    let proved = run(Proofs::Prove);
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let body = run(proofs);
        let listed = scx_brep::op::deferred(&body);
        assert!(
            !listed.iter().any(|&(_, o)| o == Owed::OffsetFit),
            "{proofs:?}: {listed:?}"
        );
        // the same net, so the same volume up to the sum's rounding (the faces' order sets
        // the order the volume adds them in: 2 ulp apart in the pin's extrude order)
        let (v, w) = (vol(&body), vol(&proved));
        assert!((v - w).abs() <= 1e-14 * w, "{proofs:?}: {v} {w} {listed:?}");
        assert_eq!(
            [body.faces().len(), body.edges().len()],
            [proved.faces().len(), proved.edges().len()],
            "{proofs:?}"
        );
    }
}

/// PF3341: a check of the deferred shell's own result under `Proofs::Defer` lists the
/// deferral `op::deferred` finds (`Owed::OffsetFit`, on a free edge of the bump's wall) in
/// `Findings::unchecked`, so the body is not proved; no question of the check runs that proof
/// (the net is the face). Under Prove the same shell lists nothing and Defer builds Prove's
/// topology. (Moved from `offset_faces` to a shell by row PF3762.)
#[test]
fn a_deferred_offset_net_is_listed_unchecked_by_a_defer_check() {
    let b = plate_with_a_bezier_bump();
    let run = |proofs: Proofs| {
        let (done, settings) = shelled_bump(&b, proofs);
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        let earlier = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
        let feature =
            scx_check::check_edit(&done, &b, Some(&earlier), &mut cx, Scope::Feature).unwrap();
        (done, full, feature)
    };
    let (proved, full, feature) = run(Proofs::Prove);
    assert!(full.unchecked.is_empty() && feature.unchecked.is_empty());
    let (deferred, full, feature) = run(Proofs::Defer);
    let listed = scx_brep::op::deferred(&deferred);
    assert!(
        listed.iter().any(|&(_, o)| o == Owed::OffsetFit),
        "{listed:?}"
    );
    for f in [&full, &feature] {
        assert!(
            f.unchecked
                .iter()
                .any(|&(e, o)| o == Owed::OffsetFit && listed.contains(&(e, o))),
            "{:?} vs {listed:?}",
            f.unchecked
        );
        assert!(!f.is_proved());
    }
    assert_eq!(
        [
            deferred.faces().len(),
            deferred.edges().len(),
            deferred.vertices().count()
        ],
        [
            proved.faces().len(),
            proved.edges().len(),
            proved.vertices().count()
        ]
    );
}

// ------------------------------------------------------------------- #25417

/// The block `[-2, 2]^2 x [0, 1]` with two pins r 0.07 down to z -0.14 about (1.5, -+y).
fn block_with_two_pins(y: f64) -> Result<Brep, String> {
    let doc = Document::default();
    let pin = |cy: f64| {
        scx_make::cylinder(
            &up([1.5, cy, -0.14]),
            mm(0.07),
            mm(0.14),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let b = op(
        &block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
        &pin(-y),
        BooleanOp::Union,
    )?;
    op(&b, &pin(y), BooleanOp::Union)
}

/// #25417 (solidcraft#25355): the pins touch exactly (y 0.07) along the line x 1.5, y 0; the
/// bottom moved out 0.07 leaves `16 (1 + d) + (0.14 - d) 2 pi r^2`, and moved in 0.05 the
/// same with d = -0.05.
#[test]
fn a_bottom_moves_past_two_pins_that_touch() {
    let b = block_with_two_pins(0.07).unwrap();
    let section = 2.0 * PI * 0.0049;
    assert!(rel(vol(&b), 16.0 + 0.14 * section) < 1e-9);
    let bottom = plane_face(&b, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    let mut fails = Vec::new();
    for d in [0.07, -0.05] {
        match with_cx(|cx| move_faces(&b, &[bottom], Motion::Offset(mm(d)), cx)) {
            Err(e) => fails.push(format!("d {d}: {e:?}")),
            Ok(done) => {
                let want = 16.0 * (1.0 + d) + (0.14 - d) * section;
                let got = vol(&done.body);
                if class(&done.body) != Class::Solid || rel(got, want) > 1e-9 {
                    fails.push(format!("d {d}: {got} vs {want}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #25205

/// A `side` cube on `z` turned by `angle` radians about the vertical through `(cx, cy)`.
fn turned_cube(cx: f64, cy: f64, z: f64, side: f64, angle: f64) -> Brep {
    let (c, s) = (cos(angle), sin(angle));
    let h = side / 2.0;
    // the corner (-h, -h) turned about the centre
    let o = [cx - h * c + h * s, cy - h * s - h * c, z];
    scx_make::block(
        &frame(o, [c, s, 0.0]),
        [mm(side); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// #25205 (solidcraft#25011): the 60 x 40 x 25 block with a 4.8 cube on top, turned by
/// `angle` degrees about its centre at x = `at`, shelled closed at 2.4, half the cube's
/// width: the cube holds no cavity wherever it stands, so the cavity is the block's alone,
/// 55.2 x 35.2 x 20.2, and the shell `60110.592 - 39249.408`.
#[test]
fn a_turned_square_pad_at_half_its_width_stays_solid_wherever_it_stands() {
    let want = 60_110.592 - 55.2 * 35.2 * 20.2;
    let mut cases: Vec<(f64, f64)> = [0.0, 1.0, 2.0, 3.0, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0]
        .into_iter()
        .map(|at| (at, 45.0))
        .collect();
    cases.extend(
        [10.0, 30.0, 60.0, 90.0]
            .into_iter()
            .map(|angle| (0.0, angle)),
    );
    let mut fails = Vec::new();
    for (at, angle) in cases {
        let case = format!("cube at x = {at} turned {angle}");
        let body = match op(
            &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &turned_cube(at, 0.0, 25.0, 4.8, angle * PI / 180.0),
            BooleanOp::Union,
        ) {
            Ok(b) => b,
            Err(e) => {
                fails.push(format!("{case}: input: {e}"));
                continue;
            }
        };
        match with_cx(|cx| shell(&body, &[], mm(-2.4), Join::Extend, cx)) {
            Err(e) => fails.push(format!("{case}: {e:?}")),
            Ok(done) => {
                let got = vol(&done.body);
                if class(&done.body) != Class::Solid || rel(got, want) > 1e-8 {
                    fails.push(format!("{case}: {got} vs {want}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #25243

/// #25243 (solidcraft#25015): a 0.48 cube on a 1000 x 200 plate turned 45 degrees about its
/// vertical axis, its +X corner 0.00001 past the plate's +X edge, shelled closed at 0.24,
/// half the cube's width. The plate is 0.5 thick (z 0.5 to 1), built so or cut from a plate
/// 1 thick by the half space above z = 0.5 (the issue's split part). The cube holds no
/// cavity at that wall, and the void is the slab inset by the wall, 999.52 x 199.52 x 0.02,
/// so the shell is `100000.110592 - 3988.484608` (the corner past the edge adds about 5e-11).
#[test]
#[ignore = "Open: scx-boolean cannot build the input (the pad's union with the slab, as PM1-4c's #23122); research 80 PM1-8c-d"]
fn a_slab_with_a_turned_pad_overhanging_its_edge_shells_split_or_not() {
    let pivot = 499.660_598_745_030_4;
    let pad = turned_cube(pivot, 0.0, 1.0, 0.48, PI / 4.0);
    let want = 100_000.110_592 - 999.52 * 199.52 * 0.02;
    let mut fails = Vec::new();
    let unsplit = op(
        &block([-500.0, -100.0, 0.5], [1000.0, 200.0, 0.5]),
        &pad,
        BooleanOp::Union,
    );
    let split = op(
        &block([-500.0, -100.0, 0.0], [1000.0, 200.0, 1.0]),
        &pad,
        BooleanOp::Union,
    )
    .and_then(|whole| {
        op(
            &whole,
            &block([-600.0, -200.0, 0.5], [1200.0, 400.0, 2.0]),
            BooleanOp::Intersect,
        )
    });
    for (name, part) in [("split", split), ("unsplit", unsplit)] {
        let part = match part {
            Ok(p) => p,
            Err(e) => {
                fails.push(format!("{name}: input: {e}"));
                continue;
            }
        };
        match with_cx(|cx| shell(&part, &[], mm(-0.24), Join::Extend, cx)) {
            Err(e) => fails.push(format!("{name}: {e:?}")),
            Ok(done) => {
                let got = vol(&done.body);
                if class(&done.body) != Class::Solid || rel(got, want) > 1e-8 {
                    fails.push(format!("{name}: {got} vs {want}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #25614

/// The plate `[0, 45] x [0, 25]`, 27.5 tall, closed at x = 0 by the arc about (c, 12.5) of
/// radius r through (0, 0), (-10, 12.5) and (0, 25).
const C: f64 = 2.8125;
const R: f64 = 12.8125;

fn round_ended_plate() -> Brep {
    let p = Point2::new;
    extruded(
        vec![
            Segment::line(p(0.0, 0.0), p(45.0, 0.0)),
            Segment::line(p(45.0, 0.0), p(45.0, 25.0)),
            Segment::line(p(45.0, 25.0), p(0.0, 25.0)),
            Segment::arc(p(C, 12.5), p(0.0, 25.0), p(0.0, 0.0), Sense::Forward),
        ],
        27.5,
    )
}

/// #25614 (solidcraft#24852, the PM1-8a known-failing #25245 case): the plate shelled `t`
/// inward, open at y = 0 or at y = 25. Below `r - 12.5` the arc's inset reaches the opening
/// and the cavity is bounded by it; past that the inset circle stops short of the opening and
/// the wall rounds about the edge where the arc meets the opening, a circle of radius `t`
/// about it, which meets the inset circle on the line from the arc's centre through the edge
/// (at height `12.5 t / r`).
#[test]
fn a_round_ended_plate_shells_past_its_opening_mitre() {
    let theta = atan2(12.5, C);
    assert!(theta > 0.0);
    // the integral of sqrt(a^2 - s^2) from 0 to y
    let integral = |a: f64, y: f64| (y * (a * a - y * y).sqrt() + a * a * asin(y / a)) / 2.0;
    let section = 45.0 * 25.0 + R * R * acos(C / R) - C * (R * R - C * C).sqrt();
    let body = round_ended_plate();
    assert!(rel(vol(&body), 27.5 * section) < 1e-9, "{}", vol(&body));
    let mut fails = Vec::new();
    for opening in [0.0_f64, 25.0] {
        let open = plane_face(&body, [10.0, opening, 1.0], [0.0, 1.0, 0.0]).unwrap();
        for t in [0.2, 0.375, 0.75, 1.5, 3.0] {
            let case = format!("opening {opening}, wall {t}");
            let inner_r = R - t;
            let cavity = if t < R - 12.5 {
                (25.0 - t) * (45.0 - t - C) + integral(inner_r, 12.5 - t) - integral(inner_r, -12.5)
            } else {
                let join_y = 12.5 * t / R;
                (45.0 - t) * join_y - integral(t, join_y)
                    + (25.0 - t - join_y) * (45.0 - t - C)
                    + integral(inner_r, 12.5 - t)
                    - integral(inner_r, join_y - 12.5)
            };
            let want = 27.5 * section - (27.5 - 2.0 * t) * cavity;
            match with_cx(|cx| shell(&body, &[open], mm(-t), Join::Extend, cx)) {
                Err(e) => fails.push(format!("{case}: {e:?}")),
                Ok(done) => {
                    let got = vol(&done.body);
                    if class(&done.body) != Class::Solid || rel(got, want) > 1e-8 {
                        fails.push(format!("{case}: {got} vs {want}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}
