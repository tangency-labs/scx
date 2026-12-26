// Written for solidcorex. Apache-2.0.
//! The rim of a drafted tray chamfered, then the chamfer's edge on the wall rounded (row
//! `PF8642`): 100 x 70 x 10, its four sides leaning out 5 degrees, its upright corners rounded
//! 10, the bottom rim chamfered 3 and that chamfer's upper edge rounded.
//!
//! The chamfer's edge turns by a slight kink where a straight side meets a corner: before each
//! such join the ball of one link has rolled onto the other's face, and the other's ball onto
//! the first's, so the two rolled-on pieces meet there on the same two faces.
//!
//! Truth, kernel-free: the fluxes through the walls, the chamfer (its two feet 3 from the edge
//! at every section) and the ball's sections, on a grid along the rim, extrapolated from 120 and
//! 240 stations a corner: 69225.7755 before the round, and [`TAKEN`] off it by each round. The
//! pin's 69230.84890 at 1 stands on its chamfer's one-station law (69236.6372 before it).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{chain, common, edge_at, edges_at, extrude_in, frame, mm, polygon, sound, vol};

/// The tray with its rim chamfered (module docs).
const CHAMFERED: f64 = 69_225.775_5;

/// What each radius takes off it.
const TAKEN: [(f64, f64, Proofs); 2] = [
    (1.0, 5.789_8, Proofs::Sample),
    (2.0, 23.139_8, Proofs::Prove),
];

/// `edges` blended by `size`.
fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let what = format!("{size:?} {proofs:?}");
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    blend(b, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body
}

/// The tray, its corners rounded and its rim chamfered.
fn tray() -> Brep {
    let t = fmath::tan(5f64.to_radians());
    let side = |h: f64| {
        polygon(&[
            [-h, 0.0],
            [h, 0.0],
            [h + 10.0 * t, 10.0],
            [-h - 10.0 * t, 10.0],
        ])
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let yz = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let b = common(
        &extrude_in(&xz, side(50.0), Vec::new(), -60.0, 60.0),
        &extrude_in(&yz, side(35.0), Vec::new(), -80.0, 80.0),
    );
    let up = 5.0 * t;
    let ups = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
        .map(|[x, y]| [x * (50.0 + up), y * (35.0 + up), 5.0]);
    let ups = edges_at(&b, &ups);
    let b = blended(
        &b,
        ups,
        Size::Radius(mm(10.0)),
        Section::Circle,
        Proofs::Sample,
    );
    let rim = chain(&b, &[edge_at(&b, [0.0, -35.0, 0.0])]);
    let size = Size::Chamfer(Chamfer::Equal(mm(3.0)));
    blended(&b, rim, size, Section::Chord, Proofs::Sample)
}

/// 1 sampled, 2 with proofs (sampled, 2 is refused along a knot line of the chamfer's net). The
/// integral is good to about 1e-3.
#[test]
fn a_drafted_trays_chamfered_rim_is_rounded() {
    let b = tray();
    assert!((vol(&b) - CHAMFERED).abs() < 3e-3, "chamfer: {}", vol(&b));
    let (s, c) = (fmath::sin(5f64.to_radians()), fmath::cos(5f64.to_radians()));
    let rim = chain(&b, &[edge_at(&b, [0.0, -35.0 - 3.0 * s, 3.0 * c])]);
    assert_eq!(rim.len(), 8);
    for (r, taken, proofs) in TAKEN {
        let case = format!("r {r} {proofs:?}");
        let size = Size::Radius(mm(r));
        let out = blended(&b, rim.clone(), size, Section::Circle, proofs);
        let got = vol(&b) - vol(&out);
        assert!((got - taken).abs() < 3e-3, "{case}: {got} for {taken}");
        sound(&case, &out);
    }
}
