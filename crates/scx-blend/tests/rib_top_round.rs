// Written for solidcorex. Apache-2.0.
//! A rib's top round past its rounded feet (pin #23834, #24295): the rib's sides run on
//! tangentially into its feet's fillets, and a round on its top front edge wide enough to
//! reach them ends on their rims and takes off their slivers. Against the closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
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

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn blended(case: &str, b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines), `p` not at either end.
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

/// #23834's part: a base 40 x 30 x 3, a wall 2 thick and 17 tall from x = 18 to 20, and a rib
/// 3.5 x 1.2 standing out from the wall's face to x = 14.5, from z = 3 up to its top at z = 15.
/// The two edges where the rib meets the wall are rounded r 1.25 first (concave: each round
/// adds a fillet beside the rib). The part and the rib's top front edge.
fn rib_on_wall_with_rounded_feet() -> (Brep, EdgeId) {
    let base = block([-20.0, -15.0, 0.0], [40.0, 30.0, 3.0]);
    let wall = block([18.0, -15.0, 3.0], [2.0, 30.0, 17.0]);
    let rib = block([14.5, -0.6, 3.0], [3.5, 1.2, 12.0]);
    let b = with_cx(|cx| boolean(&base, &wall, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&b, &rib, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let feet = vec![
        edge_at(&b, [18.0, 0.6, 9.0]),
        edge_at(&b, [18.0, -0.6, 9.0]),
    ];
    let b = blended("feet", &b, feet, Size::Radius(mm(1.25)), Section::Circle);
    let top = edge_at(&b, [14.5, 0.0, 15.0]);
    (b, top)
}

/// The rib's top front edge rounded each `r` after its feet are rounded 1.25, against the
/// closed form. The rib's sides (y = +-0.6) run on tangentially into the feet's fillets at
/// x = 16.75. Up to r = 2.25 the round's rail on the top (x = 14.5 + r) stays short of that;
/// past it the rail ends on the fillets' rims and the round takes off the slivers of the
/// fillets above its surface.
///
/// The removed volume in closed form: the rib's own part is the round's section
/// r^2 (1 - pi/4) along the rib's width 1.2; each fillet's sliver over x in [16.75, 14.5 + r]
/// is the fillet's width there, w(x) = 1.25 - sqrt(1.25^2 - (x - 16.75)^2), times the round's
/// depth below the top, h(x) = r - sqrt(r^2 - (x - 14.5 - r)^2), integrated by Simpson's rule
/// on 20 000 intervals (w and h smooth there, the rule's error under 1e-15).
fn rounds_the_ribs_top(radii: &[f64]) {
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let n = 20_000;
        let h = (b - a) / f64::from(n);
        let mut s = f(a) + f(b);
        for i in 1..n {
            s += if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h);
        }
        s * h / 3.0
    };
    let (b, top) = rib_on_wall_with_rounded_feet();
    let before = vol(&b);
    for &r in radii {
        let case = format!("r {r}");
        let made = blended(&case, &b, vec![top], Size::Radius(mm(r)), Section::Circle);
        assert_eq!(class(&made), Class::Solid, "{case}");
        let (start, rail) = (16.75, 14.5 + r);
        let slivers = if rail > start {
            2.0 * simpson(
                &|x: f64| {
                    let w = 1.25 - (1.25 * 1.25 - fmath::powi(x - start, 2)).max(0.0).sqrt();
                    let h = r - (r * r - fmath::powi(x - rail, 2)).max(0.0).sqrt();
                    w * h
                },
                start,
                rail,
            )
        } else {
            0.0
        };
        let removed = 1.2 * r * r * (1.0 - core::f64::consts::FRAC_PI_4) + slivers;
        let took = before - vol(&made);
        assert!(
            (took - removed).abs() <= 1e-9 * removed,
            "{case}: removed {took} against {removed}"
        );
    }
}

/// Pin `a_rib_s_top_round_past_its_rounded_feet_takes_off_their_slivers` (#23834), its radius
/// short of the fillets: the round ends on the rib's sides, the rib's section only.
#[test]
fn a_ribs_top_round_short_of_its_rounded_feet_takes_the_ribs_section() {
    rounds_the_ribs_top(&[2.2]);
}

/// Pin `a_rib_s_top_round_past_its_rounded_feet_takes_off_their_slivers` (#23834), its radii
/// past the fillets' starts. The rib's side runs on tangentially into its foot's fillet past
/// the top's edge, so the rail ends on the fillet's rim and the round is cut by the fillet and
/// the side in turn (row `PF1863`, `crate::turned_back::end_face_runs_on`), taking off the
/// slivers.
#[test]
fn a_ribs_top_round_past_its_rounded_feet_takes_off_their_slivers() {
    rounds_the_ribs_top(&[2.3, 2.5, 3.0]);
}

/// Row `PF7133`: the rib's top front edge chamfered `r` past the fillets' starts runs on as the
/// round does. The rib's side and its foot's fillet are one smooth wall, so the bevel's cut
/// follows it: the rib's triangle, `r^2 / 2` along the rib's width 1.2, and of each fillet the
/// sliver over the bevel, `w(x) = 1.25 - sqrt(1.25^2 - (x - 16.75)^2)` wide and `14.5 + r - x`
/// deep. The pin, asked through solidcore-ops at 6fc7c8262c, removes the same at all four sizes
/// (2.904, 3.174000417, 3.750261470 and 5.421938805). Asked by its distance (`carry_on.rs`) and by
/// its section's radius alike. At 2.2 the bevel stops short
/// of the fillets.
#[test]
fn a_ribs_top_chamfer_past_its_rounded_feet_takes_off_their_slivers() {
    let (b, top) = rib_on_wall_with_rounded_feet();
    let before = vol(&b);
    for r in [2.2, 2.3, 2.5, 3.0] {
        let case = format!("chamfer r {r}");
        // the sliver's integral over `u = x - 16.75` in 0..s, in closed form
        let s = (r - 2.25f64).max(0.0);
        let q = (1.25 * 1.25 - s * s).sqrt();
        let turn = fmath::asin(s / 1.25);
        let sliver = 0.625 * s * s - s * 0.5 * (s * q + 1.25 * 1.25 * turn)
            + (fmath::powi(1.25, 3) - q * q * q) / 3.0;
        let removed = 0.6 * r * r + 2.0 * sliver;
        for size in [
            Size::Chamfer(scx_blend::Chamfer::Equal(mm(r))),
            Size::Radius(mm(r)),
        ] {
            let made = blended(&case, &b, vec![top], size.clone(), Section::Chord);
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            assert!(report.is_clean() && report.class == Class::Solid, "{case}");
            let took = before - vol(&made);
            assert!(
                (took - removed).abs() <= 1e-9 * removed,
                "{case} {size:?}: removed {took} against {removed}"
            );
        }
    }
}
