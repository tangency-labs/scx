// Written for solidcorex. Apache-2.0.
//! A round of a wall's foot that ends on the wall of a bore through the foot (row PF9039). The
//! round's cylinder and the bore's meet in one closed curve, and two arcs of it join the ends
//! of the round's rails. The end was cut on the wrong one, out over a rail and round the
//! bore's far side, wherever the curve happened to close within the right one, which the
//! seam of the bore's wall moves: a body 0.4 mm3 short whose faces cross.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Undecided, Why};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, edge_at, frame, mm, sound, union, vol, with_cx};

/// The two pieces of the foot.
const PICKS: [[f64; 3]; 2] = [[14.7, 15.0, 20.0], [45.3, 15.0, 20.0]];

/// A step 60 x 30 x 20 with a wall 20 high from y = 15 back, its foot parted at x = 30 by a
/// bore of radius 1 rising `lean` degrees into the wall, its axis `off` out from the foot at the
/// shelf's height, its wall's seam `seam` round from x.
fn bored_foot(lean: f64, off: f64, seam: f64) -> Brep {
    let step = union(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([0.0, 15.0, 0.0], [60.0, 15.0, 40.0]),
    );
    let [s, sin] = [lean.to_radians(), seam].map(fmath::sin);
    let [c, cos] = [lean.to_radians(), seam].map(fmath::cos);
    let from = [30.0, 15.0 + off - 60.0 * c, 20.0 - 60.0 * s];
    let f = frame(from, [0.0, c, s], [cos, -sin * s, sin * c]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(1.0), mm(160.0), cx).unwrap().body);
    cut(&step, &bore)
}

fn blended(
    body: &Brep,
    at: &[[f64; 3]],
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    asked(body, at, |edges| round_ask(edges, size), proofs)
}

fn asked(
    body: &Brep,
    at: &[[f64; 3]],
    ask: impl Fn(Vec<EdgeId>) -> BlendAsk,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = at.iter().map(|p| edge_at(body, *p)).collect();
    scx_blend::blend_with(
        body,
        &[ask(edges)],
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// Both pieces of the foot rounded, and each alone, where the end's curve closes on the
/// round's own arc of it. Expected: the integral over the round's section of 60 less the
/// bore's chord there, which the two pieces share evenly.
#[test]
fn a_foots_round_ends_on_the_bore_the_short_way_wherever_its_seam_lies() {
    let both = (&PICKS[..], 1.0);
    let each = [both, (&PICKS[..1], 0.5), (&PICKS[1..], 0.5)];
    let mut wrong = Vec::new();
    for (lean, off, size, seam, picked, expected) in [
        (45.0, 0.3, 1.0, 0.0, &each[..], 12.516_837),
        (45.0, 0.3, 1.0, -0.7, &each[..1], 12.516_837),
        (37.0, 0.45, 0.85, 3.1, &each[..1], 9.044_323),
    ] {
        let body = bored_foot(lean, off, seam);
        let whole = vol(&body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for &(at, share) in picked {
                let case = format!("{proofs:?} lean {lean} seam {seam}, {} picked", at.len());
                let done =
                    blended(&body, at, size, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let gave = vol(&done.done.body) - whole;
                if (gave - share * expected).abs() > 1e-5 {
                    wrong.push(format!("{case}: gave {gave}, not {}", share * expected));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The bore's own seam where the foot parts it in two and the blend fills the corner over both
/// its feet (rows PF9222, PF9223). The seam's line, `sin(seam)` up the bore's section, runs
/// between the feet under the blend, or out of a round's hollow and back in. Under it the seam
/// is one edge, so the body has the faces, edges and vertices of the same blend with the seam
/// below the foot, which nothing parts; crossed twice, the end is three edges and the seam two.
/// Expected volumes: the integral over the blend's section of 60 less the bore's chord there.
#[test]
fn a_blend_that_covers_both_feet_of_a_bores_seam_builds_whole_or_in_three() {
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    let mut wrong = Vec::new();
    for (lean, off, round, size, seam, twice, expected) in [
        (45.0, 0.3, true, 0.5, 0.4, false, 3.119_587),
        (45.0, 0.3, false, 0.5, 0.4, false, 7.277_666),
        (45.0, 0.3, true, 0.85, 2.5, true, 9.033_494),
        (45.0, 0.3, false, 1.0, 2.5, false, 29.306_666),
        (30.0, 0.2, false, 1.0, 2.5, false, 29.198_220),
    ] {
        let ask = |edges| {
            if round {
                round_ask(edges, size)
            } else {
                chamfer_ask(edges, size)
            }
        };
        let body = bored_foot(lean, off, seam);
        let clear = bored_foot(lean, off, -0.7);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{proofs:?} lean {lean} seam {seam} round {round} size {size}");
            let done = match asked(&body, &PICKS, ask, proofs) {
                Ok(done) => done.done.body,
                Err(e) => {
                    wrong.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            sound(&case, &done);
            let gave = vol(&done) - vol(&body);
            if (gave - expected).abs() > 1e-5 {
                wrong.push(format!("{case}: gave {gave}, not {expected}"));
            }
            let plain = asked(&clear, &PICKS, ask, proofs).unwrap().done.body;
            let [f, e, v] = counts(&plain);
            let more = usize::from(twice);
            if counts(&done) != [f, e + 3 * more, v + 2 * more] {
                wrong.push(format!(
                    "{case}: {:?} beside {:?}",
                    counts(&done),
                    [f, e, v]
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same on nets: the bore's wall is a net bounded by its seam, whose end corner stands a
/// rounding past the net's own range. Asked there, the bore's end read as outside the wall and
/// the blend as having used the wall up. The check may leave the bore's wall beside the shelf
/// undecided ([`sound_but_bore_on_shelf`]).
#[test]
fn a_blend_over_both_feet_of_a_bores_seam_builds_on_nets() {
    let body = bored_foot(45.0, 0.2, 0.338_784);
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let done = asked(&net, &PICKS, |e| chamfer_ask(e, 0.3), Proofs::Sample).unwrap();
    sound_but_bore_on_shelf(&body, &done.done.body);
    let gave = vol(&done.done.body) - vol(&net);
    assert!((gave - 2.613_802).abs() < 1e-5, "gave {gave}");
}

/// The body is one solid under the full check, with no finding. One pair of faces may be left
/// undecided and no other: the bore's net and the flat shelf it opens in, along the edge they
/// share, where the search meets its own limit (row `PF10169`). The bore is the one face whose
/// edges all lie on the bore of `source`, the body before its nets.
fn sound_but_bore_on_shelf(source: &Brep, out: &Brep) {
    let budget = &mut Budget::unlimited();
    let mut walls = source
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let wall = walls.next().unwrap().surface();
    assert!(walls.next().is_none(), "one bore");
    let one = |holds: &mut dyn FnMut(Point3) -> bool| {
        let mut found = out.faces().filter(|f| {
            matches!(f.surface(), Surface::Nurbs(_))
                && f.uses().all(|u| {
                    let e = u.edge();
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    (0..=4).all(|k| {
                        let t = interval.min() + interval.length() * f64::from(k) / 4.0;
                        holds(curve.point(t))
                    })
                })
        });
        let face = found.next().unwrap();
        assert!(found.next().is_none(), "one such face");
        face
    };
    let bore = one(&mut |p| {
        let foot = wall.invert(p, None, None, budget, &Stop::new()).unwrap();
        foot.foot().distance < 2e-5
    });
    let shelf = one(&mut |p| (p.z - 20.0).abs() < 2e-5);
    let of_bore: Vec<_> = bore.uses().map(|u| u.edge().id()).collect();
    assert!(shelf.uses().any(|u| of_bore.contains(&u.edge().id())));
    let report = with_cx(|cx| scx_check::check(out, cx, scx_check::Scope::Full).unwrap());
    let known = match report.undecided.as_slice() {
        [] => true,
        [
            Undecided::FacesCross {
                a,
                b,
                why: Why::Ceiling,
                ..
            },
        ] => [*a, *b] == [bore.id(), shelf.id()] || [*b, *a] == [bore.id(), shelf.id()],
        _ => false,
    };
    assert!(
        report.list.is_empty() && report.class == Class::Solid && known,
        "nets: {report:?}"
    );
}
