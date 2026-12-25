// Written for solidcorex. Apache-2.0.
//! A cone cut by a slanted plane that also crosses its base (row `PF6829`): radius 20 at
//! `z = 0`, narrowing 20 degrees, everything above `z = 3 - 0.3 y` taken off. The cut meets the
//! wall in an arc of an ellipse and the base in a straight edge along `y = 10`, 34.6 long and
//! sharp (16.7 degrees of material), so the two picked together are one closed selection with
//! two corners. Each edge rounded alone built in both modes; the two together were refused under
//! Sample at some sizes (0.5, 1, 1.5, 2) and built at the sizes beside them.
//!
//! The rounds' volumes are integrals apart from any kernel: each round takes the material past
//! its ball, over the normal planes of the ball's centre curve (the ellipse where the wall and
//! the cut, each moved in by `r`, meet, and the line at `r` from the base and the cut), the two
//! joined where they overlap at the corners.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{chain, cut, edges_at, extrude_in, frame, mm, polygon, sound, vol, with_cx};

/// The body's volume: the disc's area under the cut, integrated over its height.
const BODY: f64 = 3_557.263_436_724;

/// The wall's edge at its highest place, `x = 0`, `y < 0`, and the straight edge's middle.
fn picks() -> [[f64; 3]; 2] {
    let tan = fmath::tan(20f64.to_radians());
    let y = -(20.0 - 3.0 * tan) / (1.0 + 0.3 * tan);
    [[0.0, y, 3.0 - 0.3 * y], [0.0, 10.0, 0.0]]
}

fn body() -> Brep {
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = 20.0 - 25.0 * fmath::tan(20f64.to_radians());
    let cone = with_cx(|cx| {
        scx_make::cone(&up, [mm(20.0), mm(top)], mm(25.0), cx)
            .unwrap()
            .body
    });
    // the outline in (y, z), run along x
    let along = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let above = polygon(&[[-40.0, 15.0], [40.0, -9.0], [40.0, 60.0], [-40.0, 60.0]]);
    cut(&cone, &extrude_in(&along, above, vec![], 0.0, 80.0))
}

fn edges(b: &Brep, at: &[[f64; 3]]) -> Vec<EdgeId> {
    chain(b, &edges_at(b, at))
}

fn blended(
    b: &Brep,
    edges: &[EdgeId],
    (size, section): (Size, Section),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

fn ball(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn flat(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

/// Both edges rounded, at the sizes Sample refused and beside them, in both modes.
#[test]
fn both_edges_round_to_the_integral() {
    let b = body();
    assert!((vol(&b) - BODY).abs() < 1e-6, "{}", vol(&b));
    let both = edges(&b, &picks());
    for proofs in [Proofs::Sample, Proofs::Prove] {
        // the integral has settled to 3e-6; Sample's rails stand up to 2e-5 of volume off
        for (r, truth) in [
            (0.1, 3_555.275_539_5),
            (0.25, 3_544.661_584_8),
            (0.5, 3_505.833_816_1),
            (1.0, 3_345.594_859_2),
        ] {
            let out = blended(&b, &both, ball(r), proofs).unwrap();
            sound(&format!("{proofs:?} r {r}"), &out);
            let v = vol(&out);
            assert!((v - truth).abs() < 5e-5, "{proofs:?} r {r}: {v}");
        }
        for r in [0.49, 0.51, 1.5, 2.0, 2.5, 3.63] {
            let out = blended(&b, &both, ball(r), proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} r {r}: {e:?}"));
            sound(&format!("{proofs:?} r {r}"), &out);
        }
    }
}

/// The base is used up where the ball touches base, cut and wall at once, at
/// `r = 30 / (cot(a / 2) + cot(35))`, `a` the straight edge's angle: 3.640. Nothing is built past
/// it.
#[test]
fn a_round_past_the_base_is_refused() {
    let b = body();
    let both = edges(&b, &picks());
    let half = 0.5 * fmath::atan(0.3);
    let most = 30.0 / (1.0 / fmath::tan(half) + 1.0 / fmath::tan(35f64.to_radians()));
    assert!((most - 3.640).abs() < 5e-4, "{most}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        assert!(blended(&b, &both, ball(most + 0.01), proofs).is_err());
    }
}

/// The chamfers fit until the arc's foot reaches the base at the wall's highest place: the wall
/// is `(3 - 0.3 y) / cos 20` = 8.635 long there. Volumes with the distance held, as below, each
/// integral settled to 5e-4. Away from that place the wall is shorter, so close under the limit the
/// foot's rail crosses the base's rim twice near it, and that is refused by name (at 0.04 under it
/// and nearer). Built before with one ball over the whole arc: 1614.1473 at 0.01 under it, where
/// 1444.7220 is left.
#[test]
fn chamfers_build_to_the_walls_length() {
    let b = body();
    let both = edges(&b, &picks());
    let most = picks()[0][2] / fmath::cos(20f64.to_radians());
    assert!((most - 8.635).abs() < 5e-4, "{most}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        // the last two: the integral's own error, and the fitted faces' area (under 700) times
        // their accuracy
        for (d, truth, off) in [
            (4.0, 2_973.510_1, 1e-3),
            (8.0, 1_662.740_4, 1e-3),
            (most - 0.2, 1_510.234_1, 5e-4 + 3.5e-3),
            (most - 0.06, 1_461.867_6, 5e-4 + 3.5e-3),
        ] {
            let out = blended(&b, &both, flat(d), proofs).unwrap();
            sound(&format!("{proofs:?} d {d}"), &out);
            let v = vol(&out);
            assert!((v - truth).abs() < off, "{proofs:?} d {d}: {v}");
        }
        let near = blended(&b, &both, flat(most - 0.01), proofs);
        assert!(
            matches!(near, Err(InsertError::LeavesFace { .. })),
            "{proofs:?}: {near:?}"
        );
        assert!(blended(&b, &both, flat(most + 0.01), proofs).is_err());
    }
}

/// Both edges chamfered: the two chamfers meet at the corners, the deeper cut by the other's
/// side face.
///
/// `held` is the volume with `d` held at every station (row `PF1992`), an integral apart from any
/// kernel: the straight edge's chamfer takes a half space off, and the arc's takes, in the plane
/// square to it at every point of the ellipse run on past the base, what lies past the chord of
/// its two feet, `d` along the cut and `d` along the wall's section, less what that half space
/// or the base has already. `one_ball` is the chord of one ball's volume, the angle read at the
/// edge's middle (`x = 0`, `y < 0`; docs/12 `equal-chamfer-distance-held-at-one-station`): not
/// this chamfer. The pin (54472e42f5) has 3548.960813 at 0.5: it reads `d` on each piece it has
/// the arc in, so the same solid turned about the cone's axis gives it 3546.662025 or
/// 3547.899176.
#[test]
fn both_edges_chamfer() {
    let b = body();
    let both = edges(&b, &picks());
    for (d, one_ball, held) in [
        (0.25, 3_555.220_7, 3_554.615_88),
        (0.5, 3_549.127_1, 3_546.769_12),
        (1.0, 3_525.002_0, 3_516.055_44),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = blended(&b, &both, flat(d), proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} d {d}: {e:?}"));
            sound(&format!("{proofs:?} d {d}"), &out);
            let v = vol(&out);
            assert!(
                (v - held).abs() < 2e-4,
                "{proofs:?} d {d}: {v}, held {held}, one ball {one_ball}"
            );
        }
    }
}
