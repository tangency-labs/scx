// Written for solidcorex. Apache-2.0.
//! Rows PF4955 (unclear-probe-1, slice 1) and PF4972: the pin's own case of #30942
//! (solidcraft chamfer beside a cone wall): a flat wall's top-edge chamfer ends on an earlier
//! concave chamfer between that wall and a hollow cone, up to chamfer 1. The new chamfer's
//! rib at that end runs past the earlier chamfer's section, whose face is continued across
//! its foot, as the pin extends its end face. The test sits with the shell tests only for
//! their block helpers.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, EdgeId};
use scx_surface::blend::Section;

use crate::sc_b11::{at, block, cut, edge_at, mm, sound, vol, with_cx};

fn chamfered(b: &Brep, e: EdgeId, d: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The pin's `cone_notch`: a notch in a 28 x 28 x 12 block between a flat wall (y = 0) and a
/// hollow cone wall (about the z line through (18, 0), radius 18 at the top face, half-angle 15
/// degrees, so tan = 2 - sqrt 3), the concave edge between the walls chamfered 1.
fn cone_notch() -> Brep {
    let tan = 2.0 - 3.0_f64.sqrt();
    let base = block([-14.0, -14.0, -12.0], [28.0, 28.0, 12.0]);
    let cone = with_cx(|cx| {
        scx_make::cone(
            &at([18.0, 0.0, -20.0]),
            [mm(18.0 + 20.0 * tan), mm(18.0 - 15.0 * tan)],
            mm(35.0),
            cx,
        )
        .unwrap()
        .body
    });
    let half = block([-60.0, 0.0, -40.0], [120.0, 60.0, 60.0]);
    let notch = with_cx(|cx| {
        boolean(&cone, &half, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    let b = cut(&base, &notch);
    let concave = edge_at(&b, [-5.0 * tan, 0.0, -5.0]);
    chamfered(&b, concave, 1.0).unwrap_or_else(|e| panic!("the notch's concave chamfer: {e}"))
}

/// Pin `a_flat_wall_s_top_chamfer_ends_on_the_concave_chamfer_beside_a_cone` (#30942): the
/// flat wall's top edge chamfered `d` (0.1, 0.25, 0.5 and, new with the PR, 1) ends on the
/// concave chamfer's face, continued along its straight rows. The prism it takes has the
/// section d^2 / 2 and runs from that face to the block's side at x = 14, so its mean length
/// is 12.9 - d to 13 + d; one face is added; the full check finds nothing.
///
/// The length is derived apart from both kernels: the concave chamfer holds 1 along the wall
/// and 1 round the cone at every station of the walls' edge (rulings D59, D70 = B), so its face
/// is ruled by the chords between those feet, and the prism's length is `14 - x` averaged over
/// its section, `x` where the chord, run on past its foot on the wall, stands at that point (12
/// x 12 Gauss points). The pin keeps the concave chamfer's offsets of one station: 12.911571,
/// 12.876088, 12.816946 and 12.698649 (pin 22d4cd3e4c).
#[test]
fn a_flat_wall_s_top_chamfer_ends_on_the_concave_chamfer_beside_a_cone() {
    let mut misses = Vec::new();
    let truths = [12.940_059, 12.903_061, 12.841_397, 12.718_062];
    for (d, truth) in [0.1, 0.25, 0.5, 1.0].into_iter().zip(truths) {
        let b = cone_notch();
        let (before, faces) = (vol(&b), b.faces().count());
        let e = edge_at(&b, [6.0, 0.0, 0.0]);
        let made = match chamfered(&b, e, d) {
            Ok(m) => m,
            Err(e) => {
                misses.push(format!("{d}: {e}"));
                continue;
            }
        };
        let length = (before - vol(&made)) / (0.5 * d * d);
        assert!((12.9 - d..=13.0 + d).contains(&length), "{d}: {length}");
        assert!(
            (length - truth).abs() <= 1e-5,
            "{d}: {length} against {truth}"
        );
        assert_eq!(made.faces().count(), faces + 1, "{d}");
        sound(&format!("{d}"), &made);
    }
    assert!(misses.is_empty(), "{}", misses.join("\n"));
}
