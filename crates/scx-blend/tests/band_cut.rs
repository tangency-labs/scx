// Written for solidcorex. Apache-2.0.
//! A convex round or chamfer that would take all of the part between its rails somewhere
//! along its edge, cutting the part in pieces, is refused before the build as too large,
//! naming the largest size that keeps the part whole (row `PF1258`, the pin's
//! `refuse_blends_cutting_the_part`). One wider than its face that leaves part of a bridge
//! builds.
//!
//! The pin's tests (`wr696_band_cuts.rs`) are ported here: the bridged block, a 20 x 4 x 10
//! block with a slot 4 wide (x 8 to 12) cut through it from below to 1 under its top, two
//! pillars joined by a bridge 1 thick, its top front edge (y = 0, z = 10) blended.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, Size, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&upright(lo), size.map(mm), &doc).unwrap().body
}

/// The bridged block (module doc).
fn bridged_block() -> Brep {
    let doc = Document::default();
    let block = boxed([0.0; 3], [20.0, 4.0, 10.0]);
    let slot = boxed([8.0, -1.0, -1.0], [4.0, 6.0, 10.0]);
    boolean(
        &block,
        &slot,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge nearest `p`, within 0.1.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 480.0;
                (curve.point(t) - p).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {p:?}: {d}");
    e
}

/// The bridged block's top front edge blended: a round of radius `r`, or a chamfer set back
/// `r` (`chord`), rolling past the top's back edge (row `PF3892`, [`EdgeOverflow::RollPast`],
/// as before the pin's #30567: the band check's cases).
fn blended(r: f64, chord: bool) -> Result<(Brep, Brep), InsertError> {
    blended_under(r, chord, Proofs::Prove, EdgeOverflow::RollPast)
}

/// [`blended`] under `proofs`, the round keeping or rolling past the top's back edge as
/// `overflow` says.
fn blended_under(
    r: f64,
    chord: bool,
    proofs: Proofs,
    overflow: EdgeOverflow,
) -> Result<(Brep, Brep), InsertError> {
    let b = bridged_block();
    let e = edge_at(&b, Point3::new(2.0, 0.0, 10.0));
    let (size, section) = if chord {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    };
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let out = blend_with(&b, &[ask], &opts, &mut cx)?.done.body;
    Ok((b, out))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The fit of a refusal as too large.
fn fit(r: f64, chord: bool) -> f64 {
    match blended(r, chord) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        other => panic!("{r} {chord}: {:?}", other.map(|(_, b)| vol(&b))),
    }
}

/// Rolling past, rounded r9 the round takes all of the bridge: refused naming where
/// `d(r) = r - sqrt(2 r - 1) = 4`, `r = 5 + 2 sqrt 2`, less the fit margin (a thousand edge
/// tolerances). The pin's fit is 7.8184271464117412, within 1e-8 of the closed form's (32
/// sections, 40 bisections).
#[test]
fn rolling_past_a_round_through_a_bridge_is_refused_naming_the_radius_that_keeps_it_whole() {
    let got = fit(9.0, false);
    let closed = 5.0 + 2.0 * 2.0_f64.sqrt();
    assert!(
        got < closed && got > closed - 0.011,
        "{got} vs closed form {closed}"
    );
}

/// The pin's `a_round_past_the_top_keeps_the_bridge_s_back_edge` and its r6 (row `PF3892`):
/// by default the round keeps the top's back edge, the ball tangent to the front and through
/// `(4, 10)`, its centre `(r, 10 - xc)`, `xc = sqrt(r² - (r - 4)²)`; it takes the section above
/// that arc, `r xc - ∫₀^xc sqrt(r² - u²) du`, over the 16 of full section and its part
/// between z = 9 and 10 over the 4 of bridge, so the bridge keeps its back. One solid, the
/// closed form to 1e-9.
#[test]
fn a_round_past_the_top_keeps_the_bridge_s_back_edge() {
    for r in [9.0_f64, 6.0] {
        let (_, out) = blended_under(r, false, Proofs::Prove, EdgeOverflow::KeepEdges)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let q = |u: f64| (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r)) / 2.0;
        let xc = (r * r - (r - 4.0) * (r - 4.0)).sqrt();
        let u0 = xc - 1.0;
        let want = 656.0 - 16.0 * (r * xc - q(xc)) - 4.0 * (r * (xc - u0) - (q(xc) - q(u0)));
        let v = vol(&out);
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} vs {want}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let class = scx_check::check(&out, &mut cx, scx_check::Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, scx_check::Class::Solid, "r {r}");
    }
}

/// Chamfered 6 the plane takes all of the bridge: refused naming the setback 5 at which it
/// reaches the bridge's underside, less the fit margin (the pin's 4.9900000000036382).
#[test]
fn a_chamfer_through_a_bridge_is_refused_naming_the_setback_that_keeps_it_whole() {
    let got = fit(6.0, true);
    assert!(got < 5.0 && got > 4.989, "{got} vs closed form 5");
}

/// Chamfered 4.5, past the 4 deep top (a chamfer past a rim builds): the plane
/// `y + (10 - z) = 4.5` takes the triangle of legs 4.5 less its 0.5 past the back, 10, off
/// the full section, and `Int_0^1 min(4.5 - t, 4) dt = 3.875` off the bridge's:
/// `656 - 160 - 15.5 = 480.5` (the pin's `a_chamfer_past_the_rim_over_the_opening_keeps_the_bridge`).
#[test]
fn a_chamfer_past_the_rim_over_the_opening_keeps_the_bridge() {
    match blended(4.5, true) {
        Ok((_, out)) => {
            let v = vol(&out);
            assert!(
                (v - 480.5).abs() <= 1e-7 * 480.5,
                "{v} vs closed form 480.5"
            );
        }
        // not built by scx yet (a chamfer past its rim); never as cutting the part
        Err(e) => assert!(!matches!(e, InsertError::TooLarge { .. }), "{e:?}"),
    }
}

/// A chamfer that keeps the bridge (set back 0.5, well inside the top) builds: the band
/// judgement never refuses a blend that keeps material at every section.
#[test]
fn a_small_chamfer_over_the_bridge_builds() {
    let (b, out) = blended(0.5, true).unwrap();
    let removed = vol(&b) - vol(&out);
    assert!((removed - 0.125 * 20.0).abs() <= 1e-7, "{removed}");
}

/// Row `PF3746`: the band check's sections are read at the decision site
/// `BandSectionSolve`, under `Proofs::Sample` by the pin's section solve (the result marked
/// decided there), under Prove and Defer by the trace's stations (unmarked). Every
/// mode refuses the round through the bridge naming the same fit to the closed form's
/// margin, and builds the small round over it.
#[test]
fn the_band_sections_are_sampled_decisions_under_sample_only() {
    let closed = 5.0 + 2.0 * 2.0_f64.sqrt();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        match blended_under(9.0, false, proofs, EdgeOverflow::RollPast) {
            Err(InsertError::TooLarge { fits, .. }) => assert!(
                fits < closed && fits > closed - 0.011,
                "{proofs:?}: {fits} vs closed form {closed}"
            ),
            other => panic!("{proofs:?}: {:?}", other.map(|(_, b)| vol(&b))),
        }
        let (b, out) = blended_under(0.5, false, proofs, EdgeOverflow::RollPast).unwrap();
        let removed = vol(&b) - vol(&out);
        let want = (1.0 - 0.25 * core::f64::consts::PI) * 0.25 * 20.0;
        assert!(
            (removed - want).abs() <= 1e-7,
            "{proofs:?}: {removed} vs {want}"
        );
        let marked = scx_brep::op::decided(&out)
            .iter()
            .any(|&(_, o)| o == Owed::BandSectionSolve);
        assert_eq!(marked, proofs == Proofs::Sample, "{proofs:?}");
    }
}

/// Row `PF3746` (slice 2): a cylinder of radius 5 whose top rim is rounded 5, the ball as wide
/// as the top (the corpus's `5236-fillet-cylinder-end-with-its-own-radius`). The trace finds no
/// ball of the band at the rim's middle, nor at any of its stations: the ball stands still on
/// the top's centre. The Prove arm skips every station and owes nothing; the sampled arm,
/// which builds the edge's blend from the middle or else the station nearest it that has a
/// ball, must judge what the Prove arm judges and owe the same: in every mode the round
/// builds the same body and no section is owed (`BandCutSections`); only Sample carries the
/// `BandSectionSolve` mark. Before, Sample owed `BandCutSections` here.
#[test]
fn an_edge_with_no_ball_at_its_middle_is_judged_alike_in_every_mode() {
    let doc = Document::default();
    let b = made::cylinder(&upright([0.0; 3]), mm(5.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let e = edge_at(&b, Point3::new(5.0, 0.0, 20.0));
    let mut volumes = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(5.0)),
            section: Section::Circle,
        };
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&b, &[ask], &mut cx).unwrap().done.body;
        let owes = scx_brep::op::sampled_warnings(&out).iter().any(|w| {
            w.kind
                == scx_brep::op::WarningKind::Sampled {
                    owed: Owed::BandCutSections,
                }
        });
        assert!(!owes, "{proofs:?}: a section owed");
        let marked = scx_brep::op::decided(&out)
            .iter()
            .any(|&(_, o)| o == Owed::BandSectionSolve);
        assert_eq!(marked, proofs == Proofs::Sample, "{proofs:?}");
        volumes.push(vol(&out));
    }
    assert!(
        volumes
            .iter()
            .all(|v| (v - volumes[0]).abs() <= 1e-9 * volumes[0]),
        "{volumes:?}"
    );
}

/// A ball of radius 25 cut to the slab `|x| <= 1`, with a slot through it from `z` 5 to 24 over
/// `|y| <= 6`: a bridge 2 wide and at most 1 deep is left over the slot, the sphere's pole at
/// `(0, 0, 25)` in the middle of its top. The sphere's seam lies toward `seam`.
fn bridged_ball(seam: Vec3) -> Brep {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let mut cx = cx.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
    let ball = scx_make::sphere(&frame, mm(25.0), &mut cx).unwrap().body;
    let slab = boxed([-1.0, -30.0, -30.0], [2.0, 60.0, 60.0]);
    let slot = boxed([-2.0, -6.0, 5.0], [4.0, 12.0, 19.0]);
    let disc = boolean(&ball, &slab, BooleanOp::Intersect, &mut cx).unwrap();
    boolean(&disc.body, &slot, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// Row `PF7787`: a band that does cut the part beside a sphere's pole is still found, on the
/// exact sphere and on its net, though a section whose foot lies past the pole is not judged.
/// The rim of [`bridged_ball`] at `x = 1` rounded: the ball's foot on the sphere stands across
/// the pole from the rim. In the middle section (`y = 0`) its centre is `(1 - r, 0, c)`,
/// `c^2 = (25 - r)^2 - (r - 1)^2`, and the bridge keeps material while its corner `(-1, 24)` lies
/// in the ball, `(r - 2)^2 + (24 - c)^2 < r^2`: up to 4.41, and a little less toward the bridge's
/// ends, where it is thinner. So 5 takes the whole bridge and 3 leaves some all along it. No size
/// is compared: none of this body's rounds past its back builds, so the refusal names none.
#[test]
fn a_band_that_cuts_beside_a_sphere_s_pole_is_found_on_its_net_too() {
    for seam in [Vec3::X, Vec3::Y] {
        let ball = bridged_ball(seam);
        let net = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (body, off) in [(&ball, false), (&net, false), (&net, true)] {
                let too_large = |r: f64| {
                    let rim = body.edges().filter(|e| match e.shape() {
                        EdgeShape::Curve { curve, interval } => {
                            let p = curve.point(interval.mid());
                            (p.x - 1.0).abs() < 1e-6 && (p.to_vec().length() - 25.0).abs() < 1e-6
                        }
                        EdgeShape::Collapsed => false,
                    });
                    let ask = BlendAsk {
                        edges: rim.map(scx_brep::Edge::id).collect(),
                        size: Size::Radius(mm(r)),
                        section: Section::Circle,
                    };
                    let doc = Document::default();
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let opts = BlendOptions {
                        edge_overflow: EdgeOverflow::RollPast,
                        ..BlendOptions::default()
                    };
                    let done = blend_with(body, &[ask], &opts, &mut cx);
                    matches!(done, Err(InsertError::TooLarge { .. }))
                };
                let at = format!("seam {seam:?} {proofs:?} off {off}");
                assert!(too_large(5.0), "{at}: the cut at 5 is not found");
                assert!(!too_large(3.0), "{at}: 3 cuts nothing");
            }
        }
    }
}

/// A spherical pocket reaches the top at radius 1.4. The right edge of
/// the stock is 0.3 farther out. Moving the sphere's seam changes neither
/// the material under the pocket nor the way around it on the left.
fn pocket(left: f64, bottom: f64, seam: Vec3) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let block = boxed([-left, -8.0, bottom], [left + 1.7, 16.0, 4.8 - bottom]);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
    let ball = scx_make::sphere(&frame, mm(5.0), &mut cx).unwrap().body;
    boolean(&block, &ball, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

fn open_pocket(body: &Brep, size: f64, proofs: Proofs) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(body, Point3::new(1.4, 0.0, 4.8))],
        size: Size::Chamfer(Chamfer::Equal(mm(size))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &[ask], &BlendOptions::default(), &mut cx)
}

#[test]
fn an_opened_rim_keeps_material_around_or_below_the_pocket() {
    // Section integral: subtract the disk clipped to [-left, 1.7] at
    // each z. Its radius is sqrt(25 - z^2) up to z = 5 cos(a), then
    // linear from 5 sin(a) to 1.9 at z = 4.8, a = asin(1.4/5) + 0.5/5.
    // On the thin slab the seam can disappear from the bottom circle.
    // Its two adjacent arcs become one without the cut reaching the base.
    for (left, bottom, expected) in [
        (8.0, -8.0, 1596.614414754),
        (1.7, -8.0, 439.829700253),
        (8.0, 4.5, 43.065476408),
    ] {
        for seam in [Vec3::X, Vec3::Y] {
            let body = pocket(left, bottom, seam);
            for mode in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
                let built = open_pocket(&body, 0.5, mode).unwrap();
                let out = &built.done.body;
                assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1);
                assert!((vol(out) - expected).abs() < 1e-7);
                let mut plain = PlainCx::new();
                scx_check::contract(
                    out,
                    &mut plain.cx(&Document::default()),
                    scx_check::Contacts::Manifold,
                )
                .unwrap();
                for f in body.faces() {
                    let images = built.done.changes.faces.kept(f.id());
                    assert!(images.iter().any(|&id| out.face(id).is_some()));
                }
            }
        }
    }
}

#[test]
fn an_opened_rim_without_either_bridge_keeps_the_refusal_and_fit() {
    let body = pocket(1.7, 4.5, Vec3::new(-1.0, 1.0, 0.0));
    for mode in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let Err(InsertError::TooLarge { fits, .. }) = open_pocket(&body, 0.5, mode) else {
            panic!("the chamfer cuts through both sides of the thin slab under {mode:?}");
        };
        // The sampling modes can name different fits. Each must still build
        // below the width that severs the second bridge.
        assert!(fits > 0.0 && fits < 0.31561394159416917, "{fits}");
        let kept = open_pocket(&body, fits, mode).unwrap();
        assert_eq!(kept.done.body.regions().filter(|r| r.is_solid()).count(), 1);
    }
}

#[test]
fn the_rail_can_pass_a_wall_but_cannot_leave_a_point_contact() {
    let body = pocket(8.0, -8.0, Vec3::X);
    // Arc length on the ball where its contact circle has radius 1.7:
    // 5 (asin(1.7/5) - asin(1.4/5)). Neither side is singular.
    let at = 0.31561394159416917;
    for size in [at - 0.0001, at + 0.0001] {
        let out = open_pocket(&body, size, Proofs::Prove).unwrap();
        assert!(scx_check::pinched(&out.done.body).is_empty());
    }
    assert!(matches!(
        open_pocket(&body, at, Proofs::Prove),
        Err(InsertError::RimPinch { .. })
    ));
}
