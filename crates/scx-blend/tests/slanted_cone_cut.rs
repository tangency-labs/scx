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
/// integral settled to 1e-6; the fitted faces stand up to 2e-4 of volume off. Away from that place the
/// wall is shorter, so close under the limit the foot's rail ends on the base's rim on either side of
/// it. From 0.04 under it the fitted rail ends past the rim by up to 3e-6 and comes in over it 1e-4 on:
/// that is where it ends, no way out of the base (row `PF11330`; refused before). With one ball over
/// the whole arc it was 1614.1473 at 0.01 under the limit.
#[test]
fn chamfers_build_to_the_walls_length() {
    let b = body();
    let both = edges(&b, &picks());
    let most = picks()[0][2] / fmath::cos(20f64.to_radians());
    assert!((most - 8.635).abs() < 5e-4, "{most}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (d, truth) in [
            (4.0, 2_973.510_084),
            (8.0, 1_662.740_340),
            (most - 0.2, 1_510.231_468),
            (most - 0.06, 1_461.864_825),
            (most - 0.04, 1_454.997_414),
            (most - 0.02, 1_448.142_088),
            (most - 0.01, 1_444.719_202),
            (most - 0.001, 1_441.641_481),
        ] {
            let out = blended(&b, &both, flat(d), proofs).unwrap();
            sound(&format!("{proofs:?} d {d}"), &out);
            let v = vol(&out);
            assert!(
                (v - truth).abs() < 2.5e-4,
                "{proofs:?} d {d}: {v}, off by {:e}",
                v - truth
            );
        }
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

/// The cone cut by `z = 12 - t y`, clear of its base, its wall's seam at `seam` degrees, and the
/// slanted rim. The cut's lowest place on the wall is over `y > 0`, at 90 degrees.
fn clear_of_the_base(t: f64, seam: f64) -> (Brep, [f64; 3]) {
    let (sin, cos) = fmath::sin_cos(seam.to_radians());
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    let tan = fmath::tan(20f64.to_radians());
    let cone = with_cx(|cx| {
        scx_make::cone(&up, [mm(20.0), mm(20.0 - 25.0 * tan)], mm(25.0), cx)
            .unwrap()
            .body
    });
    let along = frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let above = polygon(&[
        [-40.0, 12.0 + 40.0 * t],
        [40.0, 12.0 - 40.0 * t],
        [40.0, 60.0],
        [-40.0, 60.0],
    ]);
    let y = -(20.0 - 12.0 * tan) / (1.0 + t * tan);
    let body = cut(&cone, &extrude_in(&along, above, vec![], 0.0, 80.0));
    (body, [0.0, y, 12.0 - t * y])
}

/// `at` rounded by `r` in both modes, sound and with the volume `truth`: an integral apart from
/// any kernel, the wedge past the ball over the normal planes of the ball's centre curve, cut off
/// at the base. Settled to 1e-6; the round's net may stand 5e-5 of volume off. The import check:
/// the full one leaves two nets that meet along a tangent line undecided.
fn rounds_past_the_base(b: &Brep, at: [f64; 3], (r, truth): (f64, f64), what: &str) {
    let rim = edges(b, &[at]);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{what}, {proofs:?}, r {r}");
        let out = blended(b, &rim, ball(r), proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Import).unwrap());
        assert!(
            report.list.is_empty() && report.class == scx_check::Class::Solid,
            "{what}: {report:?}"
        );
        let v = vol(&out);
        assert!((v - truth).abs() < 5e-5, "{what}: {v}");
    }
}

/// Row `PF8924`: the rim comes down to 0.5 over the base's and its round runs past that one, so
/// the base cuts it off between two places where the cut is tangent to the base's rim (at 84.85
/// and 95.15 degrees for `r` 2). The wall's seam splits both rims: opposite the cut (270), square
/// to it, between the two places and beside each, the body is the same. At 20 degrees the coordinates'
/// last bits open a second crossing 1.4e-5 from the cut's end (row `PF11063`).
#[test]
fn a_round_past_the_base_s_rim_builds_wherever_the_seam_is() {
    for seam in [270.0, 180.0, 20.0, 85.0, 90.0, 95.0, 95.2] {
        let (b, at) = clear_of_the_base(0.575, seam);
        rounds_past_the_base(&b, at, (2.0, 11_211.688_680), &format!("seam {seam}"));
    }
}

/// Row `PF8923`: the same with every face an exact net. The round's run crosses the wall's seam
/// on the net, and its trace owes a proof there; so does its own net.
#[test]
fn a_round_past_the_base_s_rim_builds_on_nets() {
    for seam in [0.0, 95.0] {
        let (b, at) = clear_of_the_base(0.575, seam);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap();
        assert!(twin.kept.is_empty(), "{:?}", twin.kept);
        for size in [(2.0, 11_211.688_680), (3.0, 11_148.419_025)] {
            rounds_past_the_base(&twin.body, at, size, &format!("nets, seam {seam}"));
        }
    }
}
