// Written for solidcorex. Apache-2.0.
//! A shell through smooth vertices (the pin's #23070): a 130 x 170 rectangle extruded 50
//! with an inward draft of atan(1/5) (the walls leaning in 10 over the 50), its four slanted
//! edges rounded 36 and its top loop 10, shelled 1 inward open at the bottom. At each top
//! corner the R10 round's rail meets the tangent edge between a wall and an R36 round: a
//! vertex where every edge is a tangent sector, so every face's offset passes through the
//! vertex's one image `V + d n(V)`.
//!
//! **Truth.** The pin case's analytic volume (`shell/report-shell-drafted-box-r36-corners-
//! r10-loop-1mm`, its method: the body and its cavity as Minkowski sums of the drafted box's
//! inner prism with balls, sections integrated in closed form below z = 40 and by 64-point
//! Gauss-Legendre above): the part 903166.6532 mm3, the shell 39362.0305 mm3, converged to about 5e-9 relative. Faces: the body's
//! 18 less the bottom, their 17 inner copies and the bottom's rim, 35.
//!
//! **Open.** The part itself does not build yet: the top loop's R10 round refuses at
//! `Finish(Geometry(UseEndOffVertex))` at a top corner, as #23017's does (research 80
//! `PM1-3ac as built`), so the shell is never reached.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, shell};
use scx_surface::Surface;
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

/// The edges whose curve's points at a few parameters all satisfy `on`.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(case: &str, b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The drafted box, its slanted edges rounded 36 and its top loop 10.
fn part() -> Brep {
    let corners: Vec<Point3> = [(0.0, 0.0), (50.0, 10.0)]
        .iter()
        .flat_map(|&(z, d)| {
            [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
                .map(|(sx, sy)| Point3::new(sx * (65.0 - d), sy * (85.0 - d), z))
        })
        .collect();
    let rings = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let frustum = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let slanted: Vec<EdgeId> = frustum
        .edges()
        .filter(|e| (e.start().point().z - e.end().point().z).abs() > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(slanted.len(), 4);
    let b = rounded("the slanted edges", &frustum, slanted, 36.0);
    let top = edges(&b, |p| (p.z - 50.0).abs() < 1e-9);
    assert_eq!(top.len(), 8);
    rounded("the top loop", &b, top, 10.0)
}

#[test]
fn a_drafted_box_with_r36_corners_and_an_r10_loop_shells_1mm() {
    let b = part();
    assert_eq!(b.faces().len(), 18);
    // The pin's V(K), the part before the shell.
    let k = vol(&b);
    assert!((k - 903_166.653_2).abs() <= 1e-9 * 903_166.653_2, "{k}");
    let bottom = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12 && s.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let got = with_cx(|cx| shell(&b, &[bottom], mm(-1.0), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("the shell: {e:?}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(got.faces().len(), 35);
    let v = vol(&got);
    assert!((v - 39_362.030_5).abs() <= 1e-6 * 39_362.030_5, "{v}");
}

/// The shell under `Scope::Full` (rows PF2436, PF2437). The inner corner patches meet their
/// walls and the top at smooth joints recorded at the zone, which is the allowance, so no
/// band was proved through their recorded accuracies, and the eight wall-to-patch pairs
/// were left Unresolved at the top corners. Their images, measured to the room the band
/// leaves (scx-check `band` module doc, "Measured edges"), now band them, and the corner
/// balls at the smooth vertices read those bounds. Left open: the top face against each
/// corner patch, Unresolved beside the smooth vertex at z = 49 just past its ball.
#[test]
fn the_shell_checks_full_with_four_top_corner_pairs_open() {
    use scx_check::Undecided;
    use scx_ssi::SsiError;
    let b = part();
    let bottom = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12 && s.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let got = with_cx(|cx| shell(&b, &[bottom], mm(-1.0), Join::Extend, cx))
        .unwrap()
        .body;
    let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(found.undecided.len(), 4, "{:?}", found.undecided);
    for u in &found.undecided {
        let Undecided::SsiRefused {
            a,
            cause: SsiError::Unresolved { at, .. },
            ..
        } = u
        else {
            panic!("{u:?}")
        };
        let top = got.face(*a).unwrap();
        assert!(matches!(top.surface(), Surface::Plane(_)), "{u:?}");
        assert!((at.z - 49.0).abs() < 1e-6, "{u:?}");
    }
}
