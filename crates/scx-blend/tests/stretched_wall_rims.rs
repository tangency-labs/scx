// Written for solidcorex. Apache-2.0.
//! The closed edges of a round post and bore whose body is stretched unevenly (row `PF12844`,
//! #1658): the wall is then one net whose two end rows are the same to rounding alone, points
//! and weights, and the rail of a round or a chamfer runs on across its seam wherever that
//! stands.
//!
//! The section is an ellipse (a circle for an even stretch), and what a blend adds or takes is in
//! closed form: with the setback `x` out from the edge, a line `x` off a smooth closed convex
//! curve of length `L` is `L + 2 pi x` long, so the volume is `L` times the section's area and
//! `2 pi` times its first moment about the edge. Inside the curve the sign of the second turns.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{SEAM_ANGLE, block, cut, frame, mm, sound, union, vol, with_cx};

/// The closed edge a case blends.
#[derive(Clone, Copy, Debug, PartialEq)]
enum At {
    /// A post's foot on its plate.
    Foot,
    /// The post's top rim.
    Rim,
    /// A bore's mouth in the plate's top.
    Mouth,
}

/// A 40 x 40 x 10 plate with a post of radius 5 to z = 25, or a bore of radius 5 through it; the
/// wall's seam at `seam` from x.
fn plain(at: At, seam: f64) -> Brep {
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
    let x = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let base = if at == At::Mouth { -5.0 } else { 5.0 };
    let f = frame([0.0, 0.0, base], [0.0, 0.0, 1.0], x);
    let tool = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(20.0), cx).unwrap().body);
    if at == At::Mouth {
        cut(&plate, &tool)
    } else {
        union(&plate, &tool)
    }
}

fn mapped(b: &Brep, maps: &[Affine]) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    for a in maps {
        d.transform(a, &doc).unwrap();
    }
    d.finish(&doc).unwrap().0
}

fn stretch(x: f64, y: f64, z: f64) -> Affine {
    let v = Vec3::new;
    Affine::from_axes(
        v(x, 0.0, 0.0),
        v(0.0, y, 0.0),
        v(0.0, 0.0, z),
        Point3::ORIGIN,
    )
}

/// The closed edge `at` names, found on the body before it is moved: ids stay under a map.
fn edge(b: &Brep, at: At) -> EdgeId {
    let z = if at == At::Rim { 25.0 } else { 10.0 };
    let got: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.start().id() == e.end().id() && (e.start().point().z - z).abs() < 1e-7)
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(got.len(), 1, "{at:?}");
    got[0]
}

fn wall(b: &Brep, e: EdgeId) -> FaceId {
    let on = |f: &scx_brep::Face<'_>| f.uses().any(|u| u.record().edge == e);
    b.faces()
        .find(|f| on(f) && matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id()
}

fn blended(b: &Brep, e: EdgeId, size: Size, proofs: Proofs) -> Result<Brep, InsertError> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let edges = vec![e];
    blend(
        b,
        &[BlendAsk {
            edges,
            size,
            section,
        }],
        &mut cx,
    )
    .map(|d| d.done.body)
}

/// The length of the ellipse of semi-axes `a` and `b`: the midpoint rule on a periodic function.
fn around(a: f64, b: f64) -> f64 {
    let n = 4096_u32;
    let ds = |i: u32| {
        let t = 2.0 * PI * (f64::from(i) + 0.5) / f64::from(n);
        fmath::hypot(a * fmath::sin(t), b * fmath::cos(t))
    };
    (0..n).map(ds).sum::<f64>() * 2.0 * PI / f64::from(n)
}

/// What a round of radius `d` (`e` unused) or a chamfer `d` out along the plane and `e` along the
/// wall changes the volume by, and the most a body whose blend is within the zone (1e-6) of the
/// true one may be off by: the zone over the blend's area.
fn change(at: At, [a, b]: [f64; 2], round: bool, [d, e]: [f64; 2]) -> (f64, f64) {
    let long = around(a, b);
    let side = if at == At::Rim { -1.0 } else { 1.0 };
    let (area, moment, width) = if round {
        let first = d * d * d * (5.0 / 6.0 - PI / 4.0);
        (d * d * (1.0 - PI / 4.0), first, d * FRAC_PI_2)
    } else {
        (0.5 * d * e, d * d * e / 6.0, fmath::hypot(d, e))
    };
    let by = long * area + side * 2.0 * PI * moment;
    let zone = 1e-6 * width * (long + if at == At::Rim { 0.0 } else { 2.0 * PI * d });
    (if at == At::Foot { by } else { -by }, zone)
}

/// `case` blended in both modes is sound, one face richer, and changes its volume as it should.
fn holds(case: &str, b: &Brep, e: EdgeId, size: &Size, (want, zone): (f64, f64)) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let after = blended(b, e, size.clone(), proofs)
            .unwrap_or_else(|x| panic!("{case} {proofs:?}: {x}"));
        sound(case, &after);
        assert_eq!(after.faces().count(), b.faces().count() + 1, "{case}");
        let off = vol(&after) - vol(b) - want;
        assert!(off.abs() <= zone, "{case} {proofs:?}: {off:e} off {want}");
    }
}

fn equal(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// Foot, rim and mouth, rounded and chamfered 1, for the reported stretches: refused
/// `trace_at_seam` at every size.
#[test]
fn a_stretched_post_s_and_bore_s_closed_edges_are_blended() {
    for at in [At::Foot, At::Rim, At::Mouth] {
        for [kx, ky] in [[0.8, 1.2], [1.2, 1.2], [1.01, 1.0], [5.0, 1.0]] {
            let b = mapped(&plain(at, 0.0), &[stretch(kx, ky, 1.0)]);
            let (e, axes) = (edge(&b, at), [5.0 * kx, 5.0 * ky]);
            // the tightest bend of the 25 x 5 ellipse is 1: a rim's inner offset of 1 ends there
            let d = if at == At::Rim && kx > 4.0 { 0.5 } else { 1.0 };
            let case = format!("{at:?} {kx} {ky}");
            holds(
                &case,
                &b,
                e,
                &Size::Radius(mm(d)),
                change(at, axes, true, [d, d]),
            );
            holds(&case, &b, e, &equal(d), change(at, axes, false, [d, d]));
        }
    }
}

/// The seam stays where it is and the answer does not turn on where that is.
#[test]
fn a_stretched_post_s_foot_is_rounded_wherever_its_seam_stands() {
    let quarter = FRAC_PI_2;
    for seam in [
        0.5 * quarter,
        quarter,
        2.0 * quarter,
        SEAM_ANGLE,
        1.226,
        1.9,
    ] {
        let b = mapped(&plain(At::Foot, seam), &[stretch(0.8, 1.2, 1.0)]);
        let want = change(At::Foot, [4.0, 6.0], true, [1.0, 1.0]);
        let e = edge(&b, At::Foot);
        holds(&format!("seam {seam}"), &b, e, &Size::Radius(mm(1.0)), want);
    }
}

/// Small and large: 0.05, and 2.6 of the 2.67 the ellipse's tightest bend leaves a rim.
#[test]
fn a_stretched_post_s_edges_are_rounded_small_and_near_the_limit() {
    for (at, r) in [
        (At::Foot, 0.05),
        (At::Rim, 0.05),
        (At::Rim, 2.6),
        (At::Mouth, 4.0),
    ] {
        let b = mapped(&plain(at, 0.0), &[stretch(0.8, 1.2, 1.0)]);
        let want = change(at, [4.0, 6.0], true, [r, r]);
        holds(
            &format!("{at:?} {r}"),
            &b,
            edge(&b, at),
            &Size::Radius(mm(r)),
            want,
        );
    }
}

/// Two distances, either face named first.
#[test]
fn a_stretched_post_s_foot_is_chamfered_by_two_distances() {
    let b = mapped(&plain(At::Foot, 0.0), &[stretch(0.8, 1.2, 1.0)]);
    let e = edge(&b, At::Foot);
    let side = wall(&b, e);
    let flat = (b.faces())
        .find(|f| f.id() != side && f.uses().any(|u| u.record().edge == e))
        .unwrap()
        .id();
    let want = change(At::Foot, [4.0, 6.0], false, [2.0, 0.5]);
    for (along, first, second) in [(flat, 2.0, 0.5), (side, 0.5, 2.0)] {
        let (first, second) = (mm(first), mm(second));
        let size = Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        });
        holds(&format!("along {along:?}"), &b, e, &size, want);
    }
}

/// Turned, moved off, and 100 times as large or as small.
#[test]
fn a_stretched_post_s_foot_is_rounded_turned_moved_and_scaled() {
    let foot = plain(At::Foot, SEAM_ANGLE);
    let e = edge(&foot, At::Foot);
    let lean = Affine::rotation(Point3::new(3.0, -2.0, 1.0), Vec3::new(1.0, 2.0, 2.0), 0.7);
    let far = Affine::translation(Vec3::new(1000.0, -700.0, 300.0));
    for (case, k, place) in [
        ("turned", 1.0, lean.unwrap()),
        ("moved", 1.0, far),
        ("large", 100.0, stretch(100.0, 100.0, 100.0)),
        ("small", 0.01, stretch(0.01, 0.01, 0.01)),
    ] {
        let b = mapped(&foot, &[stretch(0.8, 1.2, 1.0), place]);
        let want = change(At::Foot, [4.0 * k, 6.0 * k], true, [k, k]);
        holds(case, &b, e, &Size::Radius(mm(k)), want);
    }
}

/// A round larger than the rim's tightest bend leaves room for is refused, not built wrong.
#[test]
fn a_round_past_a_stretched_rim_s_tightest_bend_is_refused() {
    let b = mapped(&plain(At::Rim, 0.0), &[stretch(0.8, 1.2, 1.0)]);
    let e = edge(&b, At::Rim);
    for size in [Size::Radius(mm(4.0)), equal(4.0)] {
        if let Ok(after) = blended(&b, e, size, Proofs::Sample) {
            panic!("built, volume {}", vol(&after));
        }
    }
}

/// Issue #1658's block with an upright ring in its top, the body stretched: the ring's wall is a
/// net that closes both ways, and the rail crosses its seam. Both closed edges rounded in one, the
/// answer is one whether the ring's seam lies under the block or beside the edges.
#[test]
fn a_stretched_ring_s_edges_on_a_block_are_rounded() {
    // the pin's volumes, less the body's: 45502.644146 - 45496.170342, 31770.427669 - 31764.598930
    for ([kx, ky, kz], want) in [([1.0, 1.25, 1.1], 6.473804), ([0.8, 1.2, 1.0], 5.828739)] {
        let mut got = Vec::new();
        for turn in [0.0, 0.7] {
            let x = [fmath::cos(turn), 0.0, fmath::sin(turn)];
            let f = frame([0.0, 0.0, 16.0], [0.0, 1.0, 0.0], x);
            let ring = with_cx(|cx| scx_make::torus(&f, mm(9.0), mm(3.5), cx).unwrap().body);
            let whole = union(&block([-25.0, -20.0, 0.0], [50.0, 40.0, 16.0]), &ring);
            let b = mapped(&whole, &[stretch(kx, ky, kz)]);
            let edges: Vec<EdgeId> = b
                .edges()
                .filter(|e| {
                    let p = e.start().point();
                    e.start().id() == e.end().id()
                        && (p.z - 16.0 * kz).abs() < 1e-6
                        && p.x.abs() < 14.0 * kx
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(edges.len(), 2);
            let after = crate::sc::round(&b, &edges, 0.75).unwrap();
            sound(&format!("ring {kx} {ky} {kz} {turn}"), &after);
            got.push(vol(&after) - vol(&b));
        }
        assert!((got[0] - got[1]).abs() < 1e-5, "{got:?}");
        // the zone over the two rounds: each edge over 20 long, the band over 1.1 wide
        assert!(
            (got[0] - want).abs() < 1e-6 * 2.0 * 20.0 * 1.1,
            "{got:?} vs {want}"
        );
    }
}
