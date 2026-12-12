// Written for solidcorex. Apache-2.0.
//! A 10 x 10 x 3 block, its top-front edge and the upright at its front-left corner rounded
//! (row `PF1151`). Past 3 the top round runs off the front face across the floor (a cliff),
//! and the upright, 3 long, is shorter than its round: the mitre between the two rounds, the
//! plane `x + z = 3` through which their cylinders cross, meets the floor inside the
//! upright's section, so the upright's region is the wedge between the floor and the mitre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::knife_tip_loop::gauss_legendre;

/// The block's height, and its side.
const H: f64 = 3.0;
const L: f64 = 10.0;

/// The 50 x 50 x 20 block's height and side (row `PF2782`).
const H20: f64 = 20.0;
const L50: f64 = 50.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(l: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [l, l, h].map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// The 10 x 10 x 3 block with its top-front edge and its front-left upright rounded at `r`:
/// its volume, the body checked clean.
fn rounded(r: f64) -> f64 {
    rounded_on(L, H, H, r)
}

/// The `l` x `l` x `h` block with its front edge at height `z` (its top or its floor) and its
/// front-left upright rounded at `r` in one ask: its volume, the body checked Full-clean.
fn rounded_on(l: f64, h: f64, z: f64, r: f64) -> f64 {
    volume_of(&round_on(l, h, z, r, Pick::Both))
}

/// Which of the two edges an ask picks.
#[derive(Clone, Copy)]
enum Pick {
    /// The front edge alone.
    Front,
    /// Both, in one ask.
    Both,
}

fn volume_of(out: &Brep) -> f64 {
    volume(
        out,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The `l` x `l` x `h` block with its front edge at height `z` (and, by `pick`, its front-left
/// upright) rounded at `r` in one ask: the body, checked Full-clean.
fn round_on(l: f64, h: f64, z: f64, r: f64, pick: Pick) -> Brep {
    let body = block(l, h);
    let mut edges = vec![edge_at(&body, Point3::new(0.5 * l, 0.0, z))];
    if let Pick::Both = pick {
        edges.push(edge_at(&body, Point3::new(0.0, 0.0, 0.5 * h)));
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend(&body, &asks, &mut cx).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let out = &done.done.body;
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out.clone()
}

/// The body's faces by kind: planes, cylinders of radius `r` along the front edge (x) and
/// along the upright (z); any other face fails.
fn kinds(body: &Brep, r: f64) -> [usize; 3] {
    let mut n = [0; 3];
    for f in body.faces() {
        let slot = match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9 => {
                let z = Vec3::from(c.frame().z());
                if (z.x.abs() - 1.0).abs() < 1e-12 {
                    1
                } else if (z.z.abs() - 1.0).abs() < 1e-12 {
                    2
                } else {
                    panic!("r {r}: a cylinder along {z:?}")
                }
            }
            other => panic!("r {r}: a face on {other:?}"),
        };
        if let Some(k) = n.get_mut(slot) {
            *k += 1;
        }
    }
    n
}

/// `f` over `[a, b]` by composite Gauss-Legendre.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let nodes = gauss_legendre(24);
    let panels = 64;
    let step = (b - a) / f64::from(panels);
    (0..panels)
        .map(|k| {
            let mid = a + step * (f64::from(k) + 0.5);
            nodes
                .iter()
                .map(|&(u, w)| 0.5 * step * w * f(mid + 0.5 * step * u))
                .sum::<f64>()
        })
        .sum()
}

/// The block rounded at `r` by another route: what each round takes away, cut at the mitre
/// `x + z = H` (the two cylinders' crossing, `(x - r)^2 = (z - H + r)^2`). At `(x, z)` on the
/// front face the top round takes `y1(z) = r - sqrt(r^2 - (z - H + r)^2)` deep on the mitre's
/// far side, the upright `y2(x) = r - sqrt(r^2 - (x - r)^2)` on its near side. The top
/// round's depth is integrated over `z` in closed form (`f`); over `x` the substitution
/// `x = r (1 - cos t)` takes both square roots' ends smooth.
fn mitred(r: f64) -> f64 {
    mitred_on(L, H, r)
}

/// [`mitred`] on the `l` x `l` x `h` block; the floor's front edge with the upright is the
/// same body mirrored top to bottom.
fn mitred_on(l: f64, h: f64, r: f64) -> f64 {
    use core::f64::consts::FRAC_PI_2;
    let f = |u: f64| {
        let u = u.clamp(-r, r);
        r * u - 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r))
    };
    // the top round's depth from `z0` up to the top
    let top = |z0: f64| f(r) - f(z0.max(h - r) - (h - r));
    let upright = |x: f64| {
        if x <= r {
            r - (r * r - (x - r) * (x - r)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    // the area taken at `x`: the upright below the mitre, the top round above it
    let taken = |x: f64| {
        let c = (h - x).clamp(0.0, h);
        upright(x) * c + top(c)
    };
    let in_t = |t: f64| taken(r * (1.0 - fmath::cos(t))) * r * fmath::sin(t);
    let mut gone = if h < r {
        let th = fmath::acos(1.0 - h / r);
        integral(in_t, 0.0, th) + integral(in_t, th, FRAC_PI_2)
    } else {
        integral(in_t, 0.0, FRAC_PI_2) + integral(taken, r, h)
    };
    gone += integral(taken, r.max(h), l);
    l * l * h - gone
}

/// Below 3 the front face keeps a strip under the top round and the two rounds meet at a
/// mitre that ends on it: the pin builds these, 289.607667 and 278.875763, and the other
/// route agrees.
#[test]
fn a_top_round_and_an_upright_short_of_the_floor_mitre_as_the_pin_does() {
    for (r, pin) in [(2.0, 289.607_667), (2.9, 278.875_763)] {
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - pin).abs() < 1e-6, "r {r}: {v} != pin {pin}");
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
}

/// Past 3 the top round takes the whole front face and the mitre meets the floor inside the
/// upright's round. Before `PF1151` the upright's region was refused as too short for its two
/// cuts; it is the wedge between them, and the block's volume is the other route's. The pin
/// drops the upright there (its front face is gone once the top round is made, so the blend
/// reports it removed whole) and builds the top round alone: 273.770982 at 3.5, 3.8 more than
/// the mitred round, where the mitre runs on from the 277.48 it gives at 3.
#[test]
fn an_upright_shorter_than_its_round_mitres_into_the_top_round_past_the_floor() {
    for r in [3.5, 4.0, 5.0] {
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
}

/// Row `PF2782` (the owner's pick-warnings ruling, 12-12): at `r` = the block's height the
/// top round's rail on the front face is the floor's front edge, and the mitre meets the floor
/// on the upright's rail there, which has no length below it. Both picks are honoured: the
/// body is the two single rounds' `A ∩ B`, 277.480084 (the pin refuses, its code 1001, and so
/// did scx, `CornerSolve`/`Trim`), and the other route's.
#[test]
fn a_top_round_as_wide_as_the_front_face_mitres_with_the_upright() {
    let (v, truth) = (rounded(H), mitred(H));
    assert!(
        (v - 277.480_084).abs() < 1e-6,
        "r 3: {v} != A ∩ B 277.480084"
    );
    assert!((v - truth).abs() < 1e-6, "r 3: {v} != {truth}");
}

/// Row `PF2782`: the 50 x 50 x 20 block's floor front edge and its front-left upright, both
/// rounded at 20, the block's height: `A ∩ B` of the single rounds, 44758.111294, and the
/// other route's (the floor's edge is the top's mirrored). The upright's pick is honoured,
/// not swallowed (the owner, 12-12): the body is the floor round's alone less the upright's
/// round, 45707.963268 less 949.85, and the left side carries a round face along the
/// upright, as at R19.9 and R21 either side of the cliff, with the same faces.
#[test]
fn a_floor_round_as_high_as_the_block_mitres_with_the_upright() {
    let both = round_on(L50, H20, 0.0, H20, Pick::Both);
    let (v, truth) = (volume_of(&both), mitred_on(L50, H20, H20));
    assert!(
        (v - 44_758.111_294).abs() < 1e-5,
        "R20: {v} != A ∩ B 44758.111294"
    );
    assert!((v - truth).abs() < 1e-6 * truth, "R20: {v} != {truth}");
    let alone = volume_of(&round_on(L50, H20, 0.0, H20, Pick::Front));
    assert!(
        (alone - 45_707.963_268).abs() < 1e-5,
        "R20 front alone: {alone}"
    );
    assert!(v < alone - 900.0, "R20: {v}, the front round alone {alone}");
    let at = kinds(&both, H20);
    assert_eq!(at[1], 1, "R20: one round along the front edge: {at:?}");
    assert_eq!(at[2], 1, "R20: one round along the upright: {at:?}");
    for r in [19.9, 21.0] {
        let k = kinds(&round_on(L50, H20, 0.0, r, Pick::Both), r);
        assert_eq!(k[1..], at[1..], "R{r} rounds {k:?}, R20's {at:?}");
    }
}

/// Row `PF2782`: the joint round is continuous through `r` = the height: within the zone
/// short of it (the rail resting on the floor's edge, read off the face) and just past it
/// (the round off the front face, row `PF1151`) each builds the other route's body.
#[test]
fn the_mitre_is_continuous_through_the_height() {
    for d in [-1e-6, -1e-9, 1e-9, 1e-6] {
        let r = H + d;
        let (v, truth) = (rounded(r), mitred(r));
        assert!((v - truth).abs() < 1e-6, "r 3{d:+e}: {v} != {truth}");
        let r = H20 + d;
        let (v, truth) = (rounded_on(L50, H20, 0.0, r), mitred_on(L50, H20, r));
        assert!(
            (v - truth).abs() < 1e-6 * truth,
            "R20{d:+e}: {v} != {truth}"
        );
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and its left face's top
/// edge at 5, two asks in one call (row `PF3151`): the body checked Full-clean, or the
/// refusal.
fn front_and_left_top(r: f64) -> Result<Brep, scx_blend::InsertError> {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.0, 0.5 * L50, H20), 5.0),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)?.done.body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    Ok(out)
}

/// [`front_and_left_top`]'s body by another route, for `r` from 15 to 20: the block less the
/// floor round's section along the block, less the top round's along it, plus what both take
/// (the top round's section at height `z` reaches `5 - sqrt(25 - (z - 15)^2)` in from the
/// left, the floor round `r - sqrt(r^2 - (z - r)^2)` in from the front below `r`).
fn front_and_left_top_by_parts(r: f64) -> f64 {
    let corner = |s: f64| s * s * (1.0 - core::f64::consts::FRAC_PI_4);
    let top = |z: f64| 5.0 - (25.0 - (z - 15.0) * (z - 15.0)).max(0.0).sqrt();
    let floor = |z: f64| {
        if z < r {
            r - (r * r - (z - r) * (z - r)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    let both = integral(|z| top(z) * floor(z), 15.0, r.min(H20));
    L50 * L50 * H20 - L50 * corner(r) - L50 * corner(5.0) + both
}

/// Row `PF3151`: the floor round at the block's height uses up the front face, on which the
/// left top edge's round ends. Main built a body with a vertex 5 wide there (the round's end
/// was cut by the front face's plane, which the floor round takes whole); now within the zone
/// of 20 the floor round is read off the face, as past 20, and the two build their single
/// rounds' `A ∩ B`, continuous through 20 (45439.997400 at 20; the pin refuses there,
/// `NotSolid`, and builds 45000.862785 at 21, as scx does).
#[test]
fn a_floor_round_as_high_as_the_block_meets_the_left_top_round_as_both_alone() {
    for (r, pin) in [
        (H20 - 1e-6, None),
        (H20, None),
        (21.0, Some(45_000.862_785)),
    ] {
        let v = volume_of(&front_and_left_top(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        if r <= H20 {
            let truth = front_and_left_top_by_parts(r);
            assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
        }
        if let Some(pin) = pin {
            assert!((v - pin).abs() < 1e-6, "r {r}: {v} != the pin's {pin}");
        }
    }
    let at = volume_of(&front_and_left_top(H20).unwrap());
    assert!((at - 45_439.997_400).abs() < 1e-6, "R20: {at}");
    let past = volume_of(&front_and_left_top(H20 + 1e-6).unwrap());
    assert!((past - at).abs() < 1e-3, "R20+1e-6: {past}, R20 {at}");
}

/// Row `PF3151`: short of the zone the front face keeps a strip under the floor round's rail
/// narrower than the top round's end, which the end crosses: refused by name (`Trim`), as the
/// pin refuses it (`TrimLeaks`), never built with a vertex as wide as the gap (main, from 2
/// zones to 1 short of 20). Owed: the strip's corner itself (row suggested in 88).
#[test]
fn a_floor_round_just_short_of_the_height_refuses_the_left_top_round_by_name() {
    for r in [19.9, H20 - 1e-4, H20 - 2e-5, H20 - 1.5e-5] {
        match front_and_left_top(r) {
            Err(scx_blend::InsertError::Trim { .. }) => {}
            other => panic!("r {r}: {:?}", other.map(|b| b.faces().count())),
        }
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and, at 5 each, the
/// floor's left edge and (with `upright`) the front-left upright, one ask each, in one call
/// (rows `PF3152`, `PF3176`): the body checked Full-clean.
fn floor_corner(r: f64, upright: bool) -> Brep {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut asks = vec![
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.0, 0.5 * L50, 0.0), 5.0),
    ];
    if upright {
        asks.push(ask(Point3::new(0.0, 0.0, 0.5 * H20), 5.0));
    }
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// [`floor_corner`]'s body without the upright, for `r` past the height, by another route: the
/// block less the floor round's section (clipped by the top) along the block, less the left
/// floor round's, plus what both take (the left round's section at height `z` below 5 reaches
/// `5 - sqrt(25 - (z - 5)^2)` in from the left, the floor round's
/// `r - sqrt(r^2 - (z - r)^2)` in from the front).
fn floor_corner_by_parts(r: f64) -> f64 {
    let left = |z: f64| 5.0 - (25.0 - (z - 5.0) * (z - 5.0)).max(0.0).sqrt();
    let floor = |z: f64| r - (r * r - (z - r) * (z - r)).max(0.0).sqrt();
    // both sections end in a square root at the floor: `z = u^2` takes it smooth
    let smooth = |f: &dyn Fn(f64) -> f64, b: f64| integral(|u| 2.0 * u * f(u * u), 0.0, b.sqrt());
    let front = smooth(&floor, H20);
    let side = 25.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    let both = smooth(&|z| left(z) * floor(z), 5.0);
    L50 * L50 * H20 - L50 * front - L50 * side + both
}

/// Row `PF3176`: at `r = 25`, five times the left floor round, the left round's rail on the
/// left face stops where the trace's reach ends, on the floor round's arc there, (0, 10, 5),
/// and the arc's circle runs through (0, 40, 5), where the run-out scan starts: main took that
/// one by the sign of a rounding and built a Full-clean body 71.2 too large, from about 1e-13
/// either side of 25. Now the rail ends where it stopped, continuous with 25 +- 1e-6 and equal
/// to the integral (43165.883404 at 25, the pin's too). With the upright, the three-edge corner
/// keeps its single rounds' `A ∩ B ∩ C` (43153.844851 at 25), as either side.
#[test]
fn a_floor_round_five_times_the_left_floor_round_ends_it_on_its_arc() {
    for r in [25.0 - 1e-6, 25.0 - 1e-13, 25.0, 25.0 + 1e-14, 25.0 + 1e-6] {
        let v = volume_of(&floor_corner(r, false));
        let truth = floor_corner_by_parts(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
    }
    let at = volume_of(&floor_corner(25.0, false));
    assert!((at - 43_165.883_404).abs() < 1e-6, "R25: {at} != the pin's");
    for (r, abc) in [(25.0 - 1e-13, 43_153.844_851), (25.0, 43_153.844_851)] {
        let v = volume_of(&floor_corner(r, true));
        assert!((v - abc).abs() < 1e-5, "r {r} three edges: {v} != {abc}");
    }
}

/// Row `PF3177`: a zone or two short of the height, the floor round leaves the front face a
/// strip whose short side, the upright round's rail, collapses to one point while the
/// upright's round keeps a piece as narrow beside it: main left the front face a loop of one
/// edge of no area (`LoopOrientation` at check, from 2e-5 to 1e-5 short of 20). Refused by
/// name (`Consumed`), as the pin refuses the band (`NoRoom`, 1e-4 short of 20 to 1e-5 past);
/// either side builds its single rounds' `A ∩ B ∩ C` where it did. Owed: the band's corner.
#[test]
fn a_floor_round_a_zone_short_of_the_height_refuses_the_corner_by_name() {
    let three = |r: f64| {
        let body = block(L50, H20);
        let ask = |at: Point3, r: f64| BlendAsk {
            edges: vec![edge_at(&body, at)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = [
            ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
            ask(Point3::new(0.0, 0.5 * L50, 0.0), 5.0),
            ask(Point3::new(0.0, 0.0, 0.5 * H20), 5.0),
        ];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&body, &asks, &mut cx).map(|d| d.done.body)
    };
    for r in [H20 - 2e-5, H20 - 1.5e-5, H20 - 1.2e-5] {
        match three(r) {
            Err(scx_blend::InsertError::Consumed { .. }) => {}
            other => panic!("r {r}: {:?}", other.map(|b| b.faces().count())),
        }
    }
    for (r, v) in [(H20 - 3e-5, 45_387.888_858), (H20 - 1e-5, 45_483.584_254)] {
        let got = volume_of(&floor_corner(r, true));
        assert!((got - v).abs() < 1e-5, "r {r}: {got} != {v}");
    }
}

/// The 50 x 50 x 20 block with its floor's front edge rounded at `r` and its top front edge at
/// 5, two asks in one call (row `PF3185`): the body checked Full-clean, or the refusal.
fn front_and_top_front(r: f64) -> Result<Brep, scx_blend::InsertError> {
    let body = block(L50, H20);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(0.5 * L50, 0.0, H20), 5.0),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)?.done.body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    Ok(out)
}

/// [`front_and_top_front`]'s body one round after the other, in closed form, for `r` within a
/// little of the height: the floor round first (section `r^2 (1 - pi/4)`), then the top round
/// on the edge it leaves between the top and the floor round's cylinder (or the strip of the
/// front face above it). Its ball (radius 5, centre 5 under the top) lies `r - 5` from the
/// cylinder's axis, so it touches the cylinder, not the strip; the section it takes is bounded
/// by the top, the strip, the cylinder's arc and the ball's arc, its area by Green's theorem
/// (`(y dz - z dy) / 2` round the boundary, exact on lines and arcs).
fn front_then_top_front(r: f64) -> f64 {
    let seg = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |c: (f64, f64), s: f64, a: f64, b: f64| {
        0.5 * (s * s * (b - a)
            + s * (c.0 * (fmath::sin(b) - fmath::sin(a)) - c.1 * (fmath::cos(b) - fmath::cos(a))))
    };
    let axis = (r, r);
    let ball = (
        r - ((r - 5.0) * (r - 5.0) - (15.0 - r) * (15.0 - r)).sqrt(),
        15.0,
    );
    let q = (ball.0, H20);
    // the ball's foot on the cylinder, on the ray from the axis through its centre
    let k = r / (r - 5.0);
    let t = (
        axis.0 + (ball.0 - axis.0) * k,
        axis.1 + (ball.1 - axis.1) * k,
    );
    let at = |c: (f64, f64), p: (f64, f64)| fmath::atan2(p.1 - c.1, p.0 - c.0);
    let to_pi = |a: f64| {
        if a < 0.0 {
            a + core::f64::consts::TAU
        } else {
            a
        }
    };
    let mut area = 0.0;
    let start = if r < H20 {
        // the strip of the front face above the cylinder
        area += seg(q, (0.0, H20)) + seg((0.0, H20), (0.0, r));
        (0.0, r)
    } else {
        let y0 = r - (r * r - (r - H20) * (r - H20)).sqrt();
        area += seg(q, (y0, H20));
        (y0, H20)
    };
    area += arc(axis, r, to_pi(at(axis, start)), to_pi(at(axis, t)));
    area += arc(ball, 5.0, to_pi(at(ball, t)), at(ball, q));
    let front = r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    L50 * L50 * H20 - L50 * front - L50 * area.abs()
}

/// Row `PF3185`: the floor round at the block's height uses up the front face, whose top edge
/// is asked too. Main refused it (`BandsCross`) at 20 and 20 - 1e-6, where 20 + 1e-6 builds
/// the two one after the other; the pin refuses all three (`NoRoom`) and builds the same body
/// one after the other (45271.506899 at 20). Now within the zone of 20 the floor round is read
/// off the face, as past 20, and the floor round goes first: the body one round after the
/// other, continuous through 20.
#[test]
fn a_floor_round_as_high_as_the_block_with_the_top_front_round_goes_first() {
    for (r, pin) in [
        (H20 - 1e-6, 45_271.507_375),
        (H20, 45_271.506_899),
        (H20 + 1e-6, 45_271.506_423),
    ] {
        let v = volume_of(&front_and_top_front(r).unwrap_or_else(|e| panic!("r {r}: {e:?}")));
        let truth = front_then_top_front(r);
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} != {truth}");
        assert!(
            (v - pin).abs() < 1e-6,
            "r {r}: {v} != the pin's one after the other {pin}"
        );
    }
}

/// The 50 x 50 x 20 block less a notch 10 x 10 along its top left (its front face L-shaped,
/// the reflex vertex at (10, 0, 10)), its floor's front edge rounded at `r` and the notch's
/// inner edge at 2, two asks in one call (row `PF3187`): the body checked Full-clean.
fn notched_front_and_inner(r: f64) -> Brep {
    let body = notched(10.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(10.0, 0.5 * L50, 10.0), 2.0),
    ];
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    out
}

/// Row `PF3187`: on the notched block the floor round leaves the front face where the face
/// drops to the notch's floor, and the notch's inner edge, concave, is asked too: the crease
/// trim that ends the floor round takes rounds of one bend only, so main refused it
/// (`Unrolled`, `Concave`) short of 20, and the pin refuses it too (`TooLarge`, 9.99). Now the
/// floor round goes first and the inner round rounds what it leaves: the body the two build
/// one after the other, in either order, in scx and in the pin (40876.227422 at 19.9),
/// continuous with 20 (40835.571087, built before as the two one after the other).
#[test]
fn a_floor_round_leaving_a_notched_front_goes_before_the_notch_round() {
    for (r, pin) in [
        (19.9, 40_876.227_422),
        (H20 - 1e-6, 40_835.571_494),
        (H20, 40_835.571_087),
    ] {
        let v = volume_of(&notched_front_and_inner(r));
        assert!(
            (v - pin).abs() < 1e-6,
            "r {r}: {v} != the pin's one after the other {pin}"
        );
    }
}

/// The 50 x 50 x 20 block less a notch `x < 10, z > nz` through the depth: its front face
/// L-shaped, the tall part's top front edge running `x` 10..50 at the height.
fn notched(nz: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(-1.0, -1.0, nz),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let notch = made::block(&frame, [11.0, 52.0, H20 + 1.0 - nz].map(mm), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(
        &block(L50, H20),
        &notch,
        scx_boolean::BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap()
    .body
}

/// [`notched`]'s block with its floor front edge rounded at `r` and the tall part's top front
/// edge at `t` (row `PF3185`'s stepped front), two asks in one call: the body checked
/// Full-clean.
fn notched_rounds(nz: f64, r: f64, t: f64) -> Brep {
    let body = notched(nz);
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(0.5 * L50, 0.0, 0.0), r),
        ask(Point3::new(30.0, 0.0, H20), t),
    ];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx)
        .unwrap_or_else(|e| panic!("nz {nz} r {r} t {t}: {e:?}"))
        .done
        .body;
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.list.is_empty(),
        "nz {nz} r {r} t {t}: {:?}",
        found.list
    );
    out
}

/// Row `PF3185`'s narrowing (review r20-review-1): on the notched block the front face is
/// L-shaped and, at the height, used up, and the tall part's top front edge, its own far
/// edge, is asked; but that edge runs over only part of the rail (`x` 10..50), so the face
/// keeps the rest beside it and is not read as off. The joint ask builds the two single
/// rounds' `A ∩ B` (by scx Boolean, equal to 1e-11), as before `PF3185`, where reading it off
/// refused `PastSideEdge` (fits 4.0 / 6.67) or built the one-after-the-other body. The pin
/// refuses these joint asks (`NoRoom`), and one after the other too.
#[test]
fn a_stepped_front_upper_edge_with_the_floor_round_at_the_height_builds_a_and_b() {
    for (nz, t, r, a_and_b) in [
        (10.0, 3.0, H20 - 1e-6, 40_722.181_793),
        (10.0, 3.0, H20, 40_722.181_390),
        (10.0, 5.0, H20 - 1e-6, 40_598.815_065),
        (10.0, 5.0, H20, 40_598.814_668),
        (10.0, 8.0, H20 - 1e-6, 40_310.347_450),
        (10.0, 8.0, H20, 40_310.347_065),
        (15.0, 3.0, H20 - 1e-6, 43_145.921_335),
        (15.0, 3.0, H20, 43_145.920_917),
        (15.0, 5.0, H20 - 1e-6, 43_022.554_607),
        (15.0, 5.0, H20, 43_022.554_195),
        (15.0, 8.0, H20 - 1e-6, 42_734.086_993),
        (15.0, 8.0, H20, 42_734.086_592),
    ] {
        let v = volume_of(&notched_rounds(nz, r, t));
        assert!(
            (v - a_and_b).abs() < 1e-6,
            "nz {nz} t {t} r {r}: {v} != A and B {a_and_b}"
        );
    }
}
