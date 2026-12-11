// Written for solidcorex. Apache-2.0.
//! The deferred blend regression scenarios of the pin move to solidcore 3f041184c1 (research
//! 80 `PM1-3a` table b, `PM1-3ac as built`), each against a closed form where the pin gives
//! one:
//!
//! - #23000 (solidcraft#21940): the whole rim of a sphere centred on a plate's face, the
//!   sphere first turned about an axis in the face so its seam ends at a pole inside the
//!   round's band. The round adds (nub) or takes off (socket) the ring's closed form.
//! - #19092: a notch chamfered 10 and its corner chord-rounded 6, then four edges rounded 2
//!   where they meet the chord round's cylinder and the chamfer.
//! - #23064 (solidcraft#22796): a notched block with a blind hole, the top's outer loop
//!   rounded 2.8 past the notch's short edges and into the hole at once.
//! - #22979 (solidcraft#22092): a slot's end arc and its straight chamfered together, wider
//!   than the slot is half-wide.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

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

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn blended(case: &str, b: &Brep, edges: Vec<EdgeId>, size: &Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size: size.clone(),
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines and arcs, sampled evenly in length), `p` not at either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

// ------------------------------------------------------------------- #23000

/// The sphere of radius `r` about the origin, its pole axis `z` and seam side `x`, on a plate
/// `5 r` square and `r` thick on the positive side of the plane y = 0; a nub (`Union`) or a
/// socket (`Subtract`).
fn turned_sphere_on_plate(r: f64, z: [f64; 3], x: [f64; 3], op_: BooleanOp) -> Brep {
    let w = 5.0 * r;
    let plate = block([-w / 2.0, 0.0, -w / 2.0], [w, r, w]);
    let ball = scx_make::sphere(
        &frame([0.0; 3], z, x),
        mm(r),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    op(&plate, &ball, op_)
}

/// The ring a round of radius `f` fills (or takes off) where a ball of radius `r` meets a
/// plane through its centre: between the plane, the ball and the torus whose tube touches
/// both (research 80 PM1-2c, the pin's `sphere_on_plane_round`).
fn ring(r: f64, f: f64) -> f64 {
    let rho = ((r + f) * (r + f) - f * f).sqrt();
    let zt = f * r / (r + f);
    let circle = |t: f64| t / 2.0 * (f * f - t * t).sqrt() + f * f / 2.0 * fmath::asin(t / f);
    PI * (2.0 * r * f * zt + f * zt * zt - 2.0 * rho * (circle(zt - f) - circle(-f)))
}

/// The edges whose points all lie on the circle of radius `r` about the origin in the plane
/// y = 0, within `tol`, and the turn they cover together over a whole turn.
fn rim(b: &Brep, r: f64, tol: f64) -> (Vec<EdgeId>, f64) {
    let mut out = Vec::new();
    let mut total = 0.0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = 512;
        let pts: Vec<Point3> = (0..=n)
            .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
            .collect();
        if !pts
            .iter()
            .all(|p| p.y.abs() < tol && (fmath::hypot(p.x, p.z) - r).abs() < tol)
        {
            continue;
        }
        let mut turn = 0.0;
        for pair in pts.windows(2) {
            let mut d = fmath::atan2(pair[1].z, pair[1].x) - fmath::atan2(pair[0].z, pair[0].x);
            if d > PI {
                d -= TAU;
            } else if d < -PI {
                d += TAU;
            }
            turn += d;
        }
        total += turn.abs() / TAU;
        out.push(e.id());
    }
    (out, total)
}

/// Rounds the whole rim of the turned sphere by `f` and holds the volume to the ring. Below
/// 2e-5 rad the Boolean keeps the ball's own great circle as the rim, a few resolutions off
/// the plane, so the rim is found within 1e-4 there; above it the seam, as near the plane,
/// would be taken for the rim within 1e-4.
fn rounds_turned_rim(case: &str, z: [f64; 3], x: [f64; 3], op_: BooleanOp) {
    let (r, f) = (0.975, 0.3);
    let b = turned_sphere_on_plate(r, z, x, op_);
    let tol = if z[1].abs() < 2e-5 { 1e-4 } else { 1e-9 };
    let (edges, total) = rim(&b, r, tol);
    assert!(
        (total - 1.0).abs() < 1e-9,
        "{case}: the rim {edges:?} covers {total} of a turn"
    );
    let before = vol(&b);
    let got = blended(case, &b, edges, &Size::Radius(mm(f)), Section::Circle);
    assert_eq!(class(&got), Class::Solid, "{case}");
    let sign = if op_ == BooleanOp::Union { 1.0 } else { -1.0 };
    let after = volume(
        &got,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{case}: the volume: {e:?}"))
    .value;
    let (changed, want) = (after - before, sign * ring(r, f));
    assert!(
        (changed - want).abs() <= 1e-9 * before + 1e-12,
        "{case}: the volume changed by {changed}, not {want}"
    );
}

/// The turns of #21940's part the pin builds, from 1e-5 rad to about where the pole meets the
/// contact line; scx builds the last two.
const TURNS: [f64; 10] = [1e-5, 3e-5, 5e-4, 1e-3, 1e-2, 0.1, 0.2, 0.23, 0.245, 0.3];

/// Rounds the rim of the ball turned by each of `turns` about x, both ways, nub and socket.
fn rounds_turned_rims(turns: &[f64]) {
    for &t in turns {
        for t in [t, -t] {
            let (s, c) = fmath::sin_cos(t);
            for op_ in [BooleanOp::Union, BooleanOp::Subtract] {
                let case = format!("turned {t} rad about x, {op_:?}");
                rounds_turned_rim(&case, [0.0, s, c], [1.0, 0.0, 0.0], op_);
            }
        }
    }
}

/// #23000: the sphere turned about x (its pole to `(0, r sin t, r cos t)`) far enough that
/// its seam's pole is clear of the round, either way, nub and socket: every round builds a
/// sound solid of the ring's volume.
#[test]
fn a_round_on_a_turned_spheres_rim_builds() {
    rounds_turned_rims(&TURNS[8..]);
}

/// #23000: the smaller turns, the seam ending at a pole inside the round: the seam goes with
/// the round's band, and so do the pole's edge and vertex (row `PF1`, the pin's
/// `seams_short_of_rails`).
#[test]
fn a_round_on_a_spheres_rim_turned_its_seam_into_the_round_builds() {
    rounds_turned_rims(&TURNS[1..8]);
}

/// #23000: the smallest turn, where the Boolean keeps the ball's great circle through both
/// poles as the rim.
#[test]
fn a_round_on_a_spheres_rim_turned_a_little_builds() {
    rounds_turned_rims(&TURNS[..1]);
}

/// #23000 (row `PF1100`): a quarter about z first, the socket. The ball's seam runs over the
/// top from the rim, touches the plate's top at a point outside the round, and ends at a pole
/// inside it; the rail crosses both seam pieces. The wall at the touch is thinner than the
/// resolution and is opened (PF2787): a mouth that cuts the seam there, its piece from the
/// mouth to the pole read through by the round (PF2896). What is left of the sphere does not
/// wrap, so the pieces in the band, the pole and its edge go (the pin keeps the touch as a
/// point and the seam as a side edge: the same solid within the mouth's bound).
#[test]
fn a_round_on_a_spheres_rim_turned_a_quarter_about_z_builds() {
    let (r, f) = (0.975, 0.3);
    for t in [1e-2, 0.1] {
        let (s, c) = fmath::sin_cos(t);
        let case = format!("a quarter about z, then {t} rad about x, socket");
        rounds_turned_rim(&case, [0.0, s, c], [0.0, c, -s], BooleanOp::Subtract);
        let b = turned_sphere_on_plate(r, [0.0, s, c], [0.0, c, -s], BooleanOp::Subtract);
        let (edges, _) = rim(&b, r, 1e-9);
        let got = blended(&case, &b, edges, &Size::Radius(mm(f)), Section::Circle);
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(full.list.is_empty(), "{case}: {:?}", full.list);
    }
}

/// Row PF2896: the socket of [`a_round_on_a_spheres_rim_turned_a_quarter_about_z_builds`]
/// in a plate a hair thicker than the ball (0.975 on 0.974, so no touch), drilled through
/// its top by a hole of radius 0.05 along y, at x = 0 and z = `dz`. The ball's seam runs over
/// the top in the plane x = 0, so the hole cuts it in two: one piece from the rim to the
/// hole, the other from the hole to the pole inside the round's band. The rim's round still
/// takes off the ring: the hole is far from the band. The pin (ba1011fe0d, its `ops::blend`,
/// the sphere turned so its pole is the same) builds each, a manifold solid taking off the
/// ring's volume.
#[test]
fn a_round_on_a_spheres_rim_whose_seam_a_hole_cuts_builds() {
    let (h, r, f) = (0.975, 0.974, 0.3);
    for (t, dz) in [1e-2, 0.1, 0.2]
        .into_iter()
        .flat_map(|t| [0.0, -0.3, 0.3].map(|dz| (t, dz)))
    {
        let (s, c) = fmath::sin_cos(t);
        let case = format!("a quarter about z, then {t} rad about x, socket, drilled at z {dz}");
        let w = 5.0 * h;
        let plate = block([-w / 2.0, 0.0, -w / 2.0], [w, h, w]);
        let ball = scx_make::sphere(
            &frame([0.0; 3], [0.0, s, c], [0.0, c, -s]),
            mm(r),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let drill = scx_make::cylinder(
            &frame([0.0, 0.5, dz], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(0.05),
            mm(1.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let b = op(
            &op(&plate, &ball, BooleanOp::Subtract),
            &drill,
            BooleanOp::Subtract,
        );
        let (edges, total) = rim(&b, r, 1e-9);
        assert!((total - 1.0).abs() < 1e-9, "{case}: the rim covers {total}");
        let before = vol(&b);
        let got = blended(&case, &b, edges, &Size::Radius(mm(f)), Section::Circle);
        assert_eq!(class(&got), Class::Solid, "{case}");
        let full = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
        assert!(full.list.is_empty(), "{case}: {:?}", full.list);
        let (changed, want) = (vol(&got) - before, -ring(r, f));
        assert!(
            (changed - want).abs() <= 1e-9 * before + 1e-12,
            "{case}: the volume changed by {changed}, not {want}"
        );
    }
}

// ------------------------------------------------------------------- #19092

/// #19092: the stock `[-10, 10]² x [0, 20]` less the notch `[0, 10]³`, the bottom edge at
/// y = 10 chamfered 10 (the plane y = z) and the notch's vertical edge rounded with a chord
/// of 6 (`R = 6 / √2`); then the four edges where the chamfer meets the stock's right
/// side and the chord round, and the floor's two edges beside the round, rounded 2. The
/// pin's truth is a bound: the change is the rounds' slivers, `(1 - π/4) 4 · 12` at most.
/// The corner where the floor's round meets the chord round's seam into the notch wall is
/// the pin's support change (row `PF2`): a torus about the chord round's axis (minor radius
/// 2, major `R ± 2`) and a sphere of radius 2, as the pin's test reads them back.
#[test]
fn rounds_meet_a_chord_round_at_a_chamfered_notch() {
    notch_rounds(2.0);
}

/// [`rounds_meet_a_chord_round_at_a_chamfered_notch`] with rounds of 1 and 2.5: the support
/// change's torus and sphere at other radii (row `PF2`).
#[test]
fn the_notch_rounds_meet_the_chord_round_at_other_radii() {
    for size in [1.0, 2.5] {
        notch_rounds(size);
    }
}

/// The pin's (303f928276) faces, edges, vertices and volume after the rounds of `size`, by
/// its `ops::blend` with the SolidCraft fixes (a probe of the pin's test). Row PF1030: the
/// round `B_Y` (on the floor and the chord round's cylinder) is one face at its far corner,
/// where it meets the x = 0 wall's round and the chord round, as the pin's.
fn pin_notch_rounds(size: f64) -> ([usize; 3], f64) {
    match size {
        1.0 => ([17, 39, 24], 6530.842537040572),
        2.0 => ([17, 39, 24], 6518.431583696008),
        2.5 => ([17, 39, 24], 6509.169657477827),
        _ => unreachable!("no pin probe at {size}"),
    }
}

fn notch_rounds(size: f64) {
    let stock = block([-10.0, -10.0, 0.0], [20.0, 20.0, 20.0]);
    let notch = block([0.0; 3], [10.0; 3]);
    let b = op(&stock, &notch, BooleanOp::Subtract);
    let e = edge_at(&b, [-5.0, 10.0, 0.0]);
    let b = blended(
        "the chamfer",
        &b,
        vec![e],
        &Size::Chamfer(Chamfer::Equal(mm(10.0))),
        Section::Chord,
    );
    let e = edge_at(&b, [0.0, 0.0, 5.0]);
    let b = blended(
        "the chord round",
        &b,
        vec![e],
        &Size::ChordWidth(mm(6.0)),
        Section::Circle,
    );
    let r = 6.0 / core::f64::consts::SQRT_2;
    let edges = vec![
        edge_at(&b, [0.0, (10.0 + r) / 2.0, (10.0 + r) / 2.0]),
        edge_at(&b, [r - 3.0, r - 3.0, r - 3.0]),
        edge_at(&b, [(10.0 + r) / 2.0, 0.0, 0.0]),
        edge_at(&b, [(-10.0 + r) / 2.0, 0.0, 0.0]),
    ];
    let before = vol(&b);
    let faces = b.faces().len();
    let got = blended(
        "the 2 mm rounds",
        &b,
        edges,
        &Size::Radius(mm(size)),
        Section::Circle,
    );
    assert_eq!(class(&got), Class::Solid);
    assert!(got.faces().len() >= faces + 6, "{faces} faces before");
    let (counts, pin) = pin_notch_rounds(size);
    let built = [got.faces().len(), got.edges().len(), got.vertices().len()];
    assert_eq!(
        built, counts,
        "{size}: faces, edges, vertices against the pin's"
    );
    let v = vol(&got);
    assert!(
        (v - pin).abs() < 1e-7,
        "{size}: volume {v}, the pin's {pin}"
    );
    let change = (vol(&got) - before).abs();
    assert!(
        change > 1e-3 && change < (1.0 - PI / 4.0) * size * size * 4.0 * 12.0,
        "{change}"
    );
    let (mut tori, mut balls) = (0, 0);
    for f in got.faces() {
        match f.surface() {
            scx_surface::Surface::Torus(t) if (t.minor().mm() - size).abs() < 1e-9 => {
                let major = t.major().mm();
                assert!(
                    [r - size, r + size]
                        .iter()
                        .any(|m| (major - m).abs() < 1e-9),
                    "a support torus of major radius {major}"
                );
                tori += 1;
            }
            scx_surface::Surface::Sphere(s) if (s.radius().mm() - size).abs() < 1e-9 => balls += 1,
            _ => {}
        }
    }
    assert!(tori >= 1, "no support torus");
    assert!(balls >= 1, "no sphere");
}

// ------------------------------------------------------------------- #23064

/// #23064: the block `[-30, 30] x [-20, 20] x [0, 25]` less a blind hole of radius 2, 10
/// deep, at (-26, 0), and the notch `[-2.4, 2.4] x [17.6, 22.4] x [12.5, 25]`; the top's
/// outer loop rounded 2.8 past the notch's short edges and into the hole. The volume is the
/// mitred notched block's less the hole, plus the part of the hole the -x round already
/// takes off (the pin's Simpson integral of a smooth integrand).
#[test]
fn a_round_past_a_short_notch_edge_and_into_a_hole_builds() {
    let r: f64 = 2.8;
    let mitred =
        59856.0 - 204.8 * r * r * (1.0 - PI / 4.0) + 8.0 * r * r * r * (5.0 / 6.0 - PI / 4.0);
    let taken = |x: f64| {
        let c = 4.0 - (x + 26.0) * (x + 26.0);
        let s = r * r - (x + 30.0 - r) * (x + 30.0 - r);
        2.0 * c.max(0.0).sqrt() * (r - s.max(0.0).sqrt())
    };
    let (a, z, n) = (-28.0, -30.0 + r, 20_000_u32);
    let h = (z - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * taken(a + h * f64::from(i))
        })
        .sum();
    let want = mitred - 40.0 * PI + sum * h / 3.0;
    let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let hole = cylinder([-26.0, 0.0, 15.0], 2.0, 10.0);
    let notch = block([-2.4, 17.6, 12.5], [4.8, 4.8, 12.5]);
    let b = op(
        &op(&base, &hole, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    );
    let edges = [
        [0.0, -20.0, 25.0],
        [30.0, 0.0, 25.0],
        [-30.0, 0.0, 25.0],
        [-15.0, 20.0, 25.0],
        [15.0, 20.0, 25.0],
        [0.0, 17.6, 25.0],
        [-2.4, 18.8, 25.0],
        [2.4, 18.8, 25.0],
    ]
    .map(|p| edge_at(&b, p))
    .to_vec();
    let got = blended("the loop", &b, edges, &Size::Radius(mm(r)), Section::Circle);
    assert_eq!(class(&got), Class::Solid);
    let v = vol(&got);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}

// ------------------------------------------------------------------- #22979

/// The plate `[-10, 10]² x [0, 10]` less a through slot 1.8 wide: a run 8 long from y = 0
/// and a half-cylinder end of radius 0.9 at y = 8.
fn slotted_plate() -> Brep {
    let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let run = block([-0.9, 0.0, 0.0], [1.8, 8.0, 12.0]);
    let end = cylinder([0.0, 8.0, 0.0], 0.9, 12.0);
    op(
        &plate,
        &op(&run, &end, BooleanOp::Union),
        BooleanOp::Subtract,
    )
}

/// Chamfers `pick` of the slot's top rim (its straight, its end arc) by `d`: a sound solid,
/// smaller than before; the straight alone takes off `8 d² / 2`.
fn chamfers_the_slot(pick: &[usize], d: f64) {
    let b = slotted_plate();
    let before = vol(&b);
    let plain = 4000.0 - (1.8 * 8.0 + PI * 0.81 / 2.0) * 10.0;
    assert!((before - plain).abs() <= 1e-9 * plain);
    let rim = [edge_at(&b, [0.9, 4.0, 10.0]), edge_at(&b, [0.0, 8.9, 10.0])];
    let case = format!("{pick:?} at {d}");
    let edges = pick.iter().map(|&i| rim[i]).collect();
    let got = blended(
        &case,
        &b,
        edges,
        &Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    );
    assert_eq!(class(&got), Class::Solid, "{case}");
    let after = vol(&got);
    assert!(after < before, "{case}: nothing removed");
    if pick.len() == 1 {
        let want = before - 0.5 * d * d * 8.0;
        assert!(
            (after - want).abs() <= 1e-9 * want,
            "{case}: {after} vs {want}"
        );
    }
}

/// #22979: the slot's end arc and its straight chamfered together at 0.5 and at 1 (wider
/// than the slot's half-width).
#[test]
fn a_chamfer_wider_than_half_the_slot_builds_on_the_arc_and_its_straight() {
    chamfers_the_slot(&[0, 1], 0.5);
    chamfers_the_slot(&[0, 1], 1.0);
}

/// #22979: the straight alone, its chamfer ending where the rim runs on smoothly into the
/// arc.
#[test]
fn a_chamfer_on_the_slots_straight_alone_builds() {
    chamfers_the_slot(&[0], 1.0);
}
