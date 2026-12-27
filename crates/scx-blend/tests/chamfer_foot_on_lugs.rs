// Written for solidcorex. Apache-2.0.
//! A blend of a bore's rim whose foot lies on the top edges of lugs in that bore (row `PF9076`,
//! the pin's #37926): the foot is a whole circle and a lug's edge an arc of it, so the circle is
//! cut where the arc ends and the two are one edge there, between the blend and the lug. A lug
//! clear of the bore's seam is an inner loop of the bore, one across it part of the outer loop.
//!
//! **Truth.** The blend takes the same as with no lug, which only touches it: by Pappus
//! `2 pi (30 + d / 3) d^2 / 2` for the chamfer, and for the round of radius `r` its section
//! `(1 - pi / 4) r^2` about the centroid `r (10 - 3 pi) / (12 - 3 pi)` out from the corner.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin_of;
use scx_brep::pcurve::shifted;
use scx_brep::{Brep, Document, FaceId, UseGeom};
use scx_num::fmath;
use scx_surface::Surface;

use crate::sc::{
    self, chain, common, cut, edge_at, extrude_xy, frame, polygon, rel, sound, union, vol, with_cx,
};

/// A tube of radii 30 and 40, 40 high, its seams at `seam` degrees, with `n` lugs 20 degrees wide
/// from `from` degrees in its bore, their tops meeting the bore 2 under its rim.
fn lugged(n: u32, from: f64, seam: f64) -> Brep {
    let on = |t: f64| {
        let (s, c) = fmath::sin_cos(t.to_radians());
        [60.0 * c, 60.0 * s]
    };
    let [x, y] = on(seam);
    let round = |z: f64, r: f64, h: f64| {
        let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [x / 60.0, y / 60.0, 0.0]);
        with_cx(|cx| scx_make::cylinder(&f, sc::mm(r), sc::mm(h), cx))
            .unwrap()
            .body
    };
    let ring = sc::revolve_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [28.0, 36.5],
            [28.0, 33.0],
            [30.0, 31.0],
            [33.0, 31.0],
            [33.0, 38.0],
            [30.0, 38.0],
        ]),
    );
    let mut b = cut(&round(0.0, 40.0, 40.0), &round(-1.0, 30.0, 42.0));
    for i in 0..n {
        let a = from + 360.0 / f64::from(n) * f64::from(i);
        let part = extrude_xy(
            polygon(&[[0.0, 0.0], on(a), on(a + 20.0)]),
            vec![],
            -1.0,
            50.0,
        );
        b = union(&b, &common(&ring, &part));
    }
    b
}

/// What the round of radius 2 takes (module docs).
fn round_of_2() -> f64 {
    let out = 2.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    2.0 * PI * (30.0 + out) * (4.0 - PI)
}

#[test]
fn a_rim_s_blend_that_just_touches_the_lugs_in_the_bore_builds() {
    // across the seam, clear of it, from it, and three at once
    for (n, from) in [(1, 25.0), (1, 100.0), (1, 35.0), (3, 100.0)] {
        let b = lugged(n, from, 35.0);
        let rim = chain(&b, &[edge_at(&b, [-30.0, 0.0, 40.0])]);
        let faces = b.faces().count();
        let built = |what: &str, made: Brep, want: f64| {
            let case = format!("{n} from {from}: {what}");
            sound(&case, &made);
            let took = vol(&b) - vol(&made);
            assert!(rel(took, want) < 1e-9, "{case}: took {took}, not {want}");
            assert_eq!(made.faces().count(), faces + 1, "{case}");
        };
        for d in [1.9, 1.99, 2.0] {
            let want = PI * (30.0 + d / 3.0) * d * d;
            built(
                &format!("chamfer {d}"),
                sc::chamfer(&b, &rim, d).unwrap(),
                want,
            );
        }
        built("round 2", sc::round(&b, &rim, 2.0).unwrap(), round_of_2());
        // past the tops it would run into the lugs
        for d in [2.01, 2.1] {
            assert!(sc::chamfer(&b, &rim, d).is_err(), "{n} from {from}: {d}");
        }
    }
}

/// The bore's face.
fn bore(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 31.0))
        .unwrap()
        .id()
}

/// `b` with the lug's loop of the bore written `turns` whole turns round from where it was.
fn turned(b: &Brep, turns: f64) -> Brep {
    let face = bore(b);
    let mut d = b.edit();
    d.edit_face(face, |rec| {
        let domain = rec.surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        for u in rec.loops.iter_mut().skip(1).flat_map(|l| &mut l.uses) {
            if let UseGeom::Pcurve { curve, .. } = &mut u.geom {
                *curve = shifted(curve, [turns, 0.0], periods).unwrap();
            }
        }
    })
    .unwrap();
    d.finish(&Document::default()).unwrap().0
}

#[test]
fn the_lug_s_loop_joins_the_rim_s_wherever_the_bore_s_seam_is() {
    // the lug runs from 100 to 120 degrees: the seam through it, just beside it, and opposite
    for seam in [110.0, 99.5, 120.5, 290.0] {
        let b = lugged(1, 100.0, seam);
        let loops = b.face(bore(&b)).unwrap().record().loops.len();
        assert_eq!(loops, if seam == 110.0 { 1 } else { 2 }, "{seam}");
        let mut bodies = vec![
            ("analytic", b.clone(), 1e-9),
            ("net", nurbs_twin_of(&b, &[bore(&b)]).unwrap().body, 1e-6),
        ];
        if loops == 2 {
            // the same face, its inner loop on another turn than its outer one
            bodies.push(("a turn on", turned(&b, 1.0), 1e-9));
            bodies.push(("two turns back", turned(&b, -2.0), 1e-9));
        }
        for (kind, b, within) in bodies {
            let rim = chain(&b, &[edge_at(&b, [-30.0, 0.0, 40.0])]);
            let made = [
                (
                    "chamfer",
                    sc::chamfer(&b, &rim, 2.0),
                    PI * (30.0 + 2.0 / 3.0) * 4.0,
                ),
                ("round", sc::round(&b, &rim, 2.0), round_of_2()),
            ];
            for (what, made, want) in made {
                let case = format!("seam {seam}, {kind}, {what}");
                let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made);
                let took = vol(&b) - vol(&made);
                assert!(rel(took, want) < within, "{case}: took {took}, not {want}");
            }
        }
    }
}
