// Written for solidcorex. Apache-2.0.
//! Issue 4648: a block of 100 x 80 x 20 with a curvature-continuous round and a round over its end, moved
//! and turned, and a pad that stands on the top over the corner where the two rounds meet. The edge between
//! the rounds touches the plane of the pad's underside from the corner on: for some 1e-4 mm it is no farther
//! off it than the rounding of the numbers, and the last digits of the plane say where in that stretch the
//! nearest place is found. Found away from the corner, the touch cut the edge into a slit there, and the pad
//! was refused. Flat faces on planes and on splines have other last digits, so each place is asked with both.
//!
//! Expected values: the pad stands on the plane of the top, so it adds its own volume, 20 x 20 x 5.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use crate::sc::b3::{block, chain, edges_at, faces, g2_ask, p3, round_ask, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The rounded block and the pad, its low corner at `at`, both turned by 17 degrees about x and then z.
fn block_and_pad(at: [f64; 3], big: f64, small: f64) -> [Brep; 2] {
    let on = |x: f64, y: f64, z: f64| [at[0] + x, at[1] + y, at[2] + z];
    let point = |x: f64, y: f64, z: f64| p3(at[0] + x, at[1] + y, at[2] + z);
    let round = |b: &Brep, ask: BlendAsk| {
        with_proofs(Proofs::Prove, |cx| {
            blend_with(b, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    };
    let b = block(at, on(100.0, 80.0, 20.0));
    let b = round(&b, g2_ask(edges_at(&b, &[point(50.0, 80.0, 20.0)]), big));
    let b = round(&b, round_ask(chain(&b, &[point(0.0, 32.0, 20.0)]), small));
    assert_eq!(faces(&b), 10);
    let (s, c) = scx_num::fmath::sin_cos(17.0_f64.to_radians());
    let by = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s * c, c * c, s),
        Vec3::new(s * s, -s * c, c),
        p3(0.0, 0.0, 0.0),
    );
    [b, block(on(0.0, 60.0, 20.0), on(20.0, 80.0, 25.0))].map(|body| {
        let doc = Document::default();
        let mut draft = body.into_draft();
        draft.transform(&by, &doc).unwrap();
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    })
}

/// `body` with every flat face written as an exact spline surface over its own box.
fn on_splines(body: Brep) -> Brep {
    let nets: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(net)))
        })
        .collect();
    let mut draft = body.into_draft();
    for (id, net) in nets {
        draft.face_mut(id).unwrap().surface = net;
    }
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// The pad joined to the block, both orders, with `proofs`: the volume by hand, nothing found.
fn joins([b, pad]: &[Brep; 2], proofs: Proofs, what: &str) {
    let want = vol(b) + 2000.0;
    for (x, y) in [(b, pad), (pad, b)] {
        let made = with_proofs(proofs, |cx| boolean(x, y, BooleanOp::Union, cx));
        let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
        let found = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
        assert_eq!(found.class, scx_check::Class::Solid, "{what}");
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        let got = vol(&made);
        assert!((got - want).abs() < 1e-6, "{what}: {got}, by hand {want}");
    }
}

#[test]
fn a_pad_over_the_corner_wherever_the_touch_is_found() {
    for (big, small, at) in [
        (5.0, 2.0, [0.0; 3]),
        (5.0, 2.0, [0.0, 100.0, 0.0]),
        (5.0, 2.0, [100.0; 3]),
        (5.0, 2.0, [-1000.0, 0.0, 0.0]),
        (12.0, 5.0, [100.0, 0.0, 0.0]),
    ] {
        let what = format!("{big} and {small} at {at:?}");
        let bodies = block_and_pad(at, big, small);
        joins(&bodies, Proofs::Prove, &format!("{what}, planes"));
        let nets = bodies.map(on_splines);
        joins(&nets, Proofs::Prove, &format!("{what}, splines"));
        joins(&nets, Proofs::Sample, &format!("{what}, splines, sampled"));
    }
}
