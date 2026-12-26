// Written for solidcorex. Apache-2.0.
//! Pin #29384 (chamfer: a chamfer as wide as a thin wall no longer deletes a part joined on top
//! of it), the pin's own case (T-5609 of SolidCraft's `kernel-solidcore` tests).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{InsertError, RollWhy};
use scx_brep::Brep;

use crate::probe3_support::{at, block, chamfer, cut, edge_at, inside, mm, union, vol, with_cx};

fn cylinder(base: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| {
        scx_make::cylinder(&at(base), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

/// A thin tube (walls 4 to 5, 10 high) with a bar joined across its top: the bar rests on the
/// rim.
fn tube_with_a_bar_on_top() -> Brep {
    let tube = cut(
        &cylinder([0.0; 3], 5.0, 10.0),
        &cylinder([0.0, 0.0, -1.0], 4.0, 12.0),
    );
    union(&tube, &block([-4.3, -2.4, 10.0], [8.6, 1.6, 4.0]))
}

/// #29384, the pin's `chamfer_never_removes_a_joined_bar` (SolidCraft's
/// `crates/kernel-solidcore/src/tests.rs`, T-5609): a chamfer of the tube's outer top rim
/// (the edge through (0, 5, 10)) narrower than the wall builds with the bar joined on the rim
/// kept; one as wide as the wall (or wider) stops on the bar's walls carried down by default
/// (row PF5612), and cut under the bar's feet leaves the bar touching the tube along a line
/// and is refused naming why, never built with the bar taken away. (A chamfer is built as if the
/// bar's walls went on below the rim, ruling d7 kept by D69 A, row PF5564: the bar's feet would
/// be left on no top. Row PF5377 had built the chamfer of 1 cut off by the bar's ends.)
///
/// The pin asserts for d in 0.5 and 0.99: the body's top is still z = 14, the point
/// (0, -1.6, 12) in the bar is inside, and the volume is below the body's and above it less the
/// triangle d^2/2 round the rim (`0.5 d^2 2 pi 5`); for d in 1.0 and 1.2 an error saying "would
/// take off part of the body beyond its sheet" (scx's: `RollWhy::Loose`, `RollWhy::Blocked`).
#[test]
fn probe3_chamfer_never_removes_a_joined_bar() {
    let body = tube_with_a_bar_on_top();
    let before = vol(&body);
    let rim = edge_at(&body, [0.0, 5.0, 10.0]);
    for d in [0.5, 0.99] {
        let b = chamfer(&body, &[rim], d).unwrap_or_else(|e| panic!("{d}: {e}"));
        let top = b.vertices().map(|v| v.point().z).fold(f64::MIN, f64::max);
        assert!((top - 14.0).abs() < 1e-6, "{d}: the bar is gone: top {top}");
        assert!(inside(&b, [0.0, -1.6, 12.0]), "{d}: the bar is gone");
        let most = 0.5 * d * d * 2.0 * std::f64::consts::PI * 5.0;
        let v = vol(&b);
        assert!(v < before && v > before - most, "{d}: {v} of {before}");
    }
    // as wide as the wall or wider: by default stopped on the bar's walls carried on down (row
    // PF5612, Brett D69), the bar kept on its column; t2's 1218zz91 volumes, the tube's
    // section `int (rho - 5 + d) rho` over the annulus max(4, 5 - d)..5 outside the bar's
    // footprint
    for (d, want) in [(1.0, 323.822_259_653), (1.2, 318.595_604_049)] {
        let b = crate::sc::chamfer(&body, &[rim], d).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        crate::sc::sound(&format!("joined bar {d}"), &b);
        assert!(inside(&b, [0.0, -1.6, 12.0]), "{d}: the bar is gone");
        let v = vol(&b);
        assert!(
            (v - want).abs() < 1e-8 * want,
            "{d}: volume {v} against {want}"
        );
    }
    // cut under the bar's feet: refused for the bar (review 1218zz35: the reason is checked, not
    // any error). As wide as the wall the chamfer leaves the bar on a line of the tube alone, so it is
    // loose; wider, its boundary crosses the bar's underside. Both named the bar's top until row PF9205,
    // which the chamfer does not reach
    match crate::sc::chamfer_cut_under(&body, &[rim], 1.0) {
        Err(InsertError::Unrolled {
            why: RollWhy::Loose { edge },
            ..
        }) if edge == rim => {}
        other => panic!("1: {other:?}, the bar is left loose"),
    }
    match crate::sc::chamfer_cut_under(&body, &[rim], 1.2) {
        Err(InsertError::Unrolled {
            why: RollWhy::Blocked { face },
            ..
        }) => {
            let below = body.face(face).unwrap().surface().clone();
            assert!(
                matches!(&below, scx_surface::Surface::Plane(p)
                    if (p.frame().origin().z - 10.0).abs() < 1e-9),
                "1.2: {below:?}"
            );
        }
        other => panic!("1.2: {other:?}, the pin refuses it as blocked by the bar"),
    }
}
