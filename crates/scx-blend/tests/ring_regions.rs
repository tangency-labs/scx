// Written for solidcorex. Apache-2.0.
//! A cube cut round by a ball, the ring each face's round takes off it cut away by a Boolean
//! (row PF6453): neighbouring rings are equal tori that touch where their rails
//! cross. Volumes by quadrature of the body, apart from the kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const A: f64 = 10.0;
const B: f64 = 30.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

/// The box from `lo` to `hi`.
fn span(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    block(&f, [0, 1, 2].map(|i| mm(hi[i] - lo[i])), cx)
        .unwrap()
        .body
}

/// The ball of radius `r` about `c`.
fn ball(r: f64, c: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
    sphere(&f, mm(r), cx).unwrap().body
}

/// The ring a round of `s` takes off the ball `b` cut flat by face `i` of the cube
/// (+z, +x, +y, -z, -x, -y).
fn ring(b: &Brep, i: usize, s: f64, cx: &mut Cx<'_>) -> Brep {
    let axis = [2, 0, 1][i % 3];
    let (mut lo, mut hi) = ([-B; 3], [B; 3]);
    if i < 3 {
        hi[axis] = A;
    } else {
        lo[axis] = -A;
    }
    let half = span(lo, hi, cx);
    let cap = boolean(b, &half, BooleanOp::Intersect, cx).unwrap().body;
    let edges = cap
        .edges()
        .filter(|e| {
            let f: Vec<_> = e.fins().map(|f| f.face).collect();
            f.len() == 2 && f[0] != f[1]
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(s)),
        section: Section::Circle,
    };
    let rounded = blend_with(&cap, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body;
    boolean(&cap, &rounded, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The cube cut by the ball less its first `n` rings.
fn cut(r: f64, c: [f64; 3], s: f64, n: usize, p: Proofs) -> Result<Brep, (usize, BooleanError)> {
    with_cx(p, |cx| {
        let b = ball(r, c, cx);
        let cube = span([-A; 3], [A; 3], cx);
        let mut out = boolean(&cube, &b, BooleanOp::Intersect, cx).unwrap().body;
        for i in 0..n {
            let w = ring(&b, i, s, cx);
            out = boolean(&out, &w, BooleanOp::Subtract, cx)
                .map_err(|e| (i, e))?
                .body;
        }
        Ok(out)
    })
}

/// The cut builds at `want`, the exact volume, with a face for each of the cube's six, one for
/// what is left of the ball between each eight and one a round, and checks clean.
fn case(r: f64, c: [f64; 3], s: f64, want: f64, modes: &[Proofs]) {
    for &proofs in modes {
        let b =
            cut(r, c, s, 6, proofs).unwrap_or_else(|(i, e)| panic!("{proofs:?} ring {i}: {e:?}"));
        let v = vol(&b);
        assert!(
            (v - want).abs() < 1e-8 * want,
            "{proofs:?}: {v:.9}, exactly {want:.9}"
        );
        let report = with_cx(Proofs::Prove, |cx| check(&b, cx, Scope::Full)).unwrap();
        assert_eq!(report.class, Class::Solid, "{proofs:?}: {:?}", report.list);
        assert!(report.list.is_empty(), "{proofs:?}: {:?}", report.list);
    }
}

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The rings no pair of which is refused under either mode (row PF6453).
#[test]
fn rings_of_a_ball_past_the_edges_are_cut_under_both_modes() {
    for (s, want) in [
        (0.2, 7737.40728),
        (0.3, 7737.04994),
        (0.5, 7735.88468),
        (0.75, 7733.57059),
        (1.5, 7720.73241),
    ] {
        case(14.2, [0.0; 3], s, want, &BOTH);
    }
}

#[test]
fn rings_of_a_ball_short_of_the_edges_are_cut_under_both_modes() {
    for (s, want) in [(0.4, 7672.60498), (0.6, 7671.0003), (1.0, 7665.84674)] {
        case(14.0, [0.0; 3], s, want, &BOTH);
    }
}

/// Under Prove these are still refused, by name.
#[test]
fn the_smallest_rings_are_cut_under_sample() {
    for (s, want) in [(0.05, 7737.67121), (0.1, 7737.61873)] {
        case(14.2, [0.0; 3], s, want, &[Proofs::Sample]);
    }
}

/// Under Sample this one is still refused, by name.
#[test]
fn a_wide_ring_is_cut_under_prove() {
    case(14.2, [0.0; 3], 6.0, 7420.85937, &[Proofs::Prove]);
}
