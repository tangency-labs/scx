// Written for solidcorex. Apache-2.0.
//! Row PF9100: a cube of side 20 cut by a ball of radius 13 about `(x, 3, 0)`, its arcs rounded
//! 1.5, `x` just past 3. Beside the cube edge at `(10, 10)` two rounds then end a little apart,
//! 0.206 of `x - 3`: one vertex up to four tolerances (2e-5), a short edge between two past it.
//! The body's NURBS twin gives the same as its planes and spheres.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::arcs_used_up::{arcs, capped};

/// `body`'s arcs rounded 1.5: its faces, edges and vertices, and its volume. Clean at Full.
fn rounded(body: &Brep, asks: &[BlendAsk], proofs: Proofs, label: &str) -> ([usize; 3], f64) {
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = scx_blend::blend_with(body, asks, &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{label}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
    assert!(report.list.is_empty(), "{label}: {report:?}");
    let made = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    let least = RelAccuracy::new(1e-11).unwrap();
    let v = volume(
        &out,
        least,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    (made, v.unwrap().value)
}

/// At 3.00008 the two ends are one vertex, 8.2e-6 from each: past the ends of both the round's
/// parameters at once, which the finish read as 1.5e-5, the two overshoots summed. At 3.0001
/// they are 2.06e-5 apart and the short edge stays; the nets' own bounds made one vertex of them.
/// The volumes are the pin's to 1e-9 on the planes and spheres.
#[test]
fn a_twins_rounds_end_apart_where_the_planes_rounds_do() {
    for (x, counts, pin) in [
        (3.00008, [17, 43, 28], 6122.864344134),
        (3.0001, [17, 45, 30], 6122.857962017),
    ] {
        let body = capped(13.0, [x, 3.0, 0.0]);
        let size = Length::from_mm(1.5);
        let asks: Vec<_> = arcs(&body)
            .into_iter()
            .map(|(e, ..)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(size),
                section: Section::Circle,
            })
            .collect();
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let (made, v) = rounded(&body, &asks, Proofs::Prove, &format!("x {x}"));
        assert_eq!(made, counts, "x {x}");
        assert!((v - pin).abs() <= 1e-8, "x {x}: {v}, the pin {pin}");
        // a sampled round stands within the tolerance, 5e-6, of the ball's: over the rounds,
        // under 200 mm2, 1e-3 at most
        for (proofs, allowed) in [(Proofs::Sample, 1e-3), (Proofs::Prove, 1e-7)] {
            let label = format!("the twin at x {x}, {proofs:?}");
            let (made, v) = rounded(&twin, &asks, proofs, &label);
            assert_eq!(made, counts, "{label}");
            assert!((v - pin).abs() <= allowed, "{label}: {v}, the pin {pin}");
        }
    }
}
