// Written for solidcorex. Apache-2.0.
//! A round trimmed at the far edge of its face, where part of the body stands on that face just past
//! the rail (row `PF7386`). A block 20 x 30 x 20 has a ledge at z 10 along its front. Over half of it a
//! wall stands behind the ledge, `up` back; over the other the ledge ends in a drop, `down` back. The
//! ledge's front edge is rounded by 5: past the drop, or resting on it, the round is trimmed there.
//!
//! What a round takes off lies between the two faces it rolls on, so the wall is not touched. The
//! region taken away for a round on a net (a G2 or G3 section) stood a twentieth of the round's size
//! out over the ledge past its rail, and cut a notch 0.177 deep into the foot of a wall nearer than
//! that: 0.156 mm3 along 10 mm. It leans back from the rail now. (A side flat on the ledge refused
//! drops nearer the rail than about 0.1, where the round is less than the resolution under it.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::sc::{block, cut, edge_at, extrude_xy, mm, polygon};

/// The block, its ledge `up` deep at x 0 and `up_to` at x 10, where the wall stands, and `down` deep at
/// x 10 and `down_to` at x 20, where it drops to z 5.
fn ledge([up, up_to]: [f64; 2], [down, down_to]: [f64; 2]) -> Brep {
    let past = |a: f64, b: f64| b + (b - a) / 10.0;
    let b = block([0.0; 3], [20.0, 30.0, 20.0]);
    let front = [
        [-1.0, -1.0],
        [10.0, -1.0],
        [10.0, up_to],
        [-1.0, past(up_to, up)],
    ];
    let b = cut(&b, &extrude_xy(polygon(&front), vec![], 10.0, 30.0));
    let rest = [[10.0, -1.0], [21.0, -1.0], [21.0, 31.0], [10.0, 31.0]];
    let b = cut(&b, &extrude_xy(polygon(&rest), vec![], 10.0, 30.0));
    let drop = [
        [10.0, down],
        [21.0, past(down, down_to)],
        [21.0, 31.0],
        [10.0, 31.0],
    ];
    cut(&b, &extrude_xy(polygon(&drop), vec![], 5.0, 30.0))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-11).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the round of 5 takes off per mm where it runs whole. A section of either kind has the
/// circle's area.
const TAKEN: f64 = 25.0 * (1.0 - PI / 4.0);

/// The wall 1.5e-5 to 4 past the rail, and the drop on the rail or before it, down to where the round
/// comes out under the ledge by less than the resolution. Nothing is found, the wall stands whole
/// (12 faces, and three more for each notch), and the round takes off its whole section by the wall,
/// and past the drop that less what the drop had taken: `(5 - y)^3 / 30` and higher terms for a
/// circle, less for the flatter sections, so between none and `(5 - y)^3 / 28` of it.
#[test]
fn a_wall_behind_the_rail_keeps_its_foot() {
    let smooth = |order| Section::Smooth {
        order,
        fullness: Fullness::EqualArea,
    };
    let mut cases = vec![
        ([5.01, 5.15], [5.0, 5.0]),
        ([5.0 + 1.5e-5, 5.0 + 1e-5], [5.0 + 1e-5, 5.0 + 5e-6]),
        ([5.0 + 1.5e-5, 5.0 + 8.5e-6], [5.0 + 8.5e-6, 5.0 + 2e-6]),
    ];
    for up in [5.1, 9.0] {
        for down in [4.5, 4.9, 4.97, 4.999] {
            cases.push(([up; 2], [down; 2]));
        }
    }
    for (up, down) in cases {
        let b = ledge(up, down);
        for section in [
            Section::Circle,
            smooth(SmoothOrder::G2),
            smooth(SmoothOrder::G3),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{up:?} {down:?} {section:?} {proofs:?}");
                let doc = Document::with_resolution(b.resolution());
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![edge_at(&b, [7.0, 0.0, 10.0])],
                    size: Size::Radius(mm(5.0)),
                    section,
                };
                let out = blend(&b, &[ask], &mut cx)
                    .unwrap_or_else(|x| panic!("{what}: {x}"))
                    .done
                    .body;
                let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                assert_eq!(found.class, Class::Solid, "{what}");
                assert_eq!(out.faces().count(), 12, "{what}");
                let less = 20.0 * TAKEN - (vol(&b) - vol(&out));
                let gone = (5.0 - down[0]).max(0.0);
                let most = 10.0 * gone * gone * gone / 28.0;
                assert!(
                    less > -1e-6 && less < most + 1e-6,
                    "{what}: {less:e} {most:e}"
                );
            }
        }
    }
}
