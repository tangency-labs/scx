// Written for solidcorex. Apache-2.0.
//! The pin's #32757 tests (`blend_seam_band.rs` and `issue_32240_tests.rs`): a blend of one
//! round form's rim at a plate's top, where a second form beside it cuts the rim, against
//! its closed form. The pin refused some of these because of where the neighbouring rim is
//! split: by its seam, or at the plain start of a closed intersection curve, which the pin's
//! Boolean leaves as a vertex. scx's Boolean leaves no plain start vertex. Where a ball's own
//! seam cuts off a short piece of the rim, scx turns the seam into the widest gap the face's
//! features leave (`seam_pieces::off_short_pieces`, the far side of the rim, as the pin's
//! `ball_turned_mid_chain` turns it). A side edge's seam split at an end of the chain is
//! joined where the blend reaches its far end, by distance rather than by the side edge's
//! length (the pin's `reaches`, solidcraft#32239).
//!
//! The volumes are the pin's closed forms: the rings a blend takes off (or adds) at each depth,
//! less the part inside the other form, summed by Simpson's rule at depths that grow with the
//! square, as a round leaves the plate's top tangentially. The pin's tolerance on them is 1e-3
//! mm3.
//!
//! A ball pocket's rim chamfered 3, where the chamfer's foot on the ball passes behind the
//! bore, builds as the pin's #32020 meeting ends (row `PF4802`): each end's foot rail runs out
//! short of the ball's edge on the bore, and the two ends meet on one section where that edge
//! comes nearest them, with no cap.
//!
//! The cases scx still refuses where the pin builds them are left out, under their rows.
//! `PF4803`: a rod's end rounded by the rod's radius (`Trace StandsStill`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The plate's top.
const TOP: f64 = 20.0;

/// The pin's tolerance on the closed forms, mm3.
const NEAR: f64 = 1e-3;

/// The pin's cylinder seam in `issue_32240_tests` (its `SEAM_ANGLE`), radians from +X.
const PIN_SEAM: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// [`with_cx`] under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A frame at `o`, its z up and its x (a primitive's seam) `seam` radians from +X.
fn frame(o: [f64; 3], seam: f64) -> Frame {
    let (s, c) = fmath::sin_cos(seam);
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The 60 x 60 x 20 plate under the forms.
fn plate() -> Brep {
    with_cx(|cx| {
        scx_make::block(
            &frame([-30.0, -30.0, 0.0], 0.0),
            [60.0, 60.0, TOP].map(mm),
            cx,
        )
    })
    .unwrap()
    .body
}

/// A cylinder about +Z from `base`, its seam `seam` radians from +X.
fn upright(base: [f64; 3], radius: f64, height: f64, seam: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&frame(base, seam), mm(radius), mm(height), cx))
        .unwrap()
        .body
}

/// A ball about `centre`, its seam through +X, its poles on Z.
fn ball(centre: [f64; 3], radius: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&frame(centre, 0.0), mm(radius), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The edges on the circle of `radius` about the Z axis at the plate's top: the rim's pieces.
fn rim(b: &Brep, radius: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                let p = curve.point(t);
                (fmath::hypot(p.x, p.y) - radius).abs() < 1e-6 && (p.z - TOP).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Blend {
    Chamfer(f64),
    Round(f64),
}

/// `blend` on `edges` of `b` under `proofs`: the volume of the result, which with `checked`
/// checks without a finding under `Proofs::Prove` (a full check costs several blends, so one
/// body a group is checked).
fn blended(
    b: &Brep,
    edges: Vec<EdgeId>,
    blend: Blend,
    proofs: Proofs,
    checked: bool,
) -> Result<f64, String> {
    let (size, section) = match blend {
        Blend::Chamfer(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Blend::Round(d) => (Size::Radius(mm(d)), Section::Circle),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let out = under(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .map_err(|e| format!("{e:?}"))?
    .done
    .body;
    if checked {
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        if let Some(f) = report.list.first() {
            return Err(format!("{f:?}"));
        }
    }
    Ok(vol(&out))
}

/// The area two discs of radius `a` and `b` share, their centres `d` apart.
fn shared(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let half = |r: f64, s: f64| fmath::acos((d * d + r * r - s * s) / (2.0 * d * r));
    let (u, v) = (half(a, b), half(b, a));
    a * a * u + b * b * v - d * a * fmath::sin(u)
}

/// What a blend takes off the plate (round a pocket or bore) or puts on it (round a boss or
/// ball) along the rim of a round form at the plate's top where another, its axis `apart`
/// from the first's, cuts the rim: at each depth `z` to `deep`, the disc the blend opens to
/// (radius `cut`) less the form's own (radius `wall`), both without the other form's disc
/// (radius `other`). Simpson's rule in `s`, the depth `deep s^2`.
fn along_cut_rim(
    apart: f64,
    deep: f64,
    wall: impl Fn(f64) -> f64,
    cut: impl Fn(f64) -> f64,
    other: impl Fn(f64) -> f64,
) -> f64 {
    let free = |r: f64, z: f64| PI * r * r - shared(r, other(z), apart);
    let n = 4000;
    let sum: f64 = (0..=n)
        .map(|i| {
            let s = f64::from(i) / f64::from(n);
            let z = deep * s * s;
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * (free(cut(z), z) - free(wall(z), z)) * 2.0 * deep * s
        })
        .sum();
    sum / (3.0 * f64::from(n))
}

/// The blend's depth below the top and its radius at depth `z`, for `blend` on the rim of a
/// ball (pocket or joined) of radius `r`: a chamfer's foot lies `d` from the rim along the
/// ball (its arc, ruling D59, row `PF5783`: a turn of `d / r` where the pin takes the chord),
/// a round touches the ball on the line of their centres.
fn on_ball(r: f64, blend: Blend) -> (f64, Box<dyn Fn(f64) -> f64>) {
    match blend {
        Blend::Chamfer(d) => {
            let (sin, cos) = fmath::sin_cos(d / r);
            (
                r * sin,
                Box::new(move |z| r + d - (r + d - r * cos) * z / (r * sin)),
            )
        }
        Blend::Round(d) => {
            let centre = (r * (r + 2.0 * d)).sqrt();
            (
                d * r / (r + d),
                Box::new(move |z| centre - (z * (2.0 * d - z)).sqrt()),
            )
        }
    }
}

/// The same for the rim of an upright cylinder of radius `r` (a bore or a boss).
fn on_upright(r: f64, blend: Blend) -> (f64, Box<dyn Fn(f64) -> f64>) {
    match blend {
        Blend::Chamfer(d) => (d, Box::new(move |z| r + d - z)),
        Blend::Round(d) => (d, Box::new(move |z| r + d - (z * (2.0 * d - z)).sqrt())),
    }
}

/// Each case's name, volume and closed form within [`NEAR`], or the list of those that are not.
fn all_near(got: Vec<(String, Result<f64, String>, f64)>) {
    let failed: Vec<String> = got
        .into_iter()
        .filter(|(_, v, want)| !matches!(v, Ok(v) if (v - want).abs() < NEAR))
        .map(|(what, v, want)| format!("{what}: {v:?} for {want}"))
        .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A ball r 5 cut out of the plate's top at the origin, a bore r 8, 10 deep, at `(x, y)`
/// (its seam the pin's 35 degrees), and `blends` on the ball's rim: the volume taken off and
/// its closed form.
fn pocket_cases(at: &[[f64; 2]], blends: &[Blend]) -> Vec<(String, Result<f64, String>, f64)> {
    let (r, bore) = (5.0_f64, 8.0);
    let mut got = Vec::new();
    for (i, &[x, y]) in at.iter().enumerate() {
        let part = op(
            &op(&plate(), &ball([0.0, 0.0, TOP], r), BooleanOp::Subtract),
            &upright([x, y, 10.0], bore, 11.0, 35f64.to_radians()),
            BooleanOp::Subtract,
        );
        let before = vol(&part);
        let edges = rim(&part, r);
        for (j, &blend) in blends.iter().enumerate() {
            let (deep, cut) = on_ball(r, blend);
            let want = along_cut_rim(
                fmath::hypot(x, y),
                deep,
                |z| (r * r - z * z).sqrt(),
                cut,
                |_| bore,
            );
            let checked = i == 0 && j == 0;
            let v =
                blended(&part, edges.clone(), blend, Proofs::Prove, checked).map(|a| before - a);
            got.push((format!("bore at {x}, {y}, {blend:?}"), v, want));
        }
    }
    got
}

/// The pin's `a_ball_pockets_rim_cut_just_past_its_split_point_blends` (solidcraft#32241): a
/// ball pocket's rim cut by a bore just past the ball's seam, the piece left there shorter
/// than the blend reaches. The chamfer 3 that closes behind the bore at four of the five
/// places is its own test (`PF4802`, below).
#[test]
fn a_ball_pockets_rim_cut_just_past_its_split_point_blends() {
    let mut got = pocket_cases(
        &[
            [10.0, 7.0],
            [10.0, -7.0],
            [-7.0, 10.0],
            [-10.0, 7.0],
            [10.0, 6.4],
        ],
        &[Blend::Chamfer(2.0), Blend::Round(2.0)],
    );
    // here the bore cuts the chamfer's foot too
    got.extend(pocket_cases(&[[10.0, 6.4]], &[Blend::Chamfer(3.0)]));
    all_near(got);
}

/// The rest of the pin's test (row `PF4802`): a chamfer 3 whose foot on the ball passes
/// behind the bore (its foot circle, radius `5 cos(0.6)` = 4.13, inside the bore's
/// nearest point, 4.21 from the axis), the chain's two ends meeting there on one section
/// (the pin's #32020); the first body is checked.
#[test]
fn a_ball_pockets_rim_chamfer_closing_behind_the_bore_blends() {
    all_near(pocket_cases(
        &[[10.0, 7.0], [10.0, -7.0], [-7.0, 10.0], [-10.0, 7.0]],
        &[Blend::Chamfer(3.0)],
    ));
}

/// The pin's #32020 kernel cases `32020-chamfer-ball-pocket-ends-meet-at-side-x-plus` and
/// `-beside-seam` (row `PF4831`): a half-ball pocket R 5 on a plate's top, its centre 4 inside
/// the plate's side, so the pocket is open there, and its rim chamfered 3.8. The chamfer's foot
/// on the ball (radius `5 cos(0.76)` = 3.62 < 4, its foot 3.8 round the ball: ruling D59)
/// passes inside the ball's edge on the
/// side, and the chain's two ends meet on one section where that edge comes nearest. The ball's
/// seam splits that edge at its low point (the side square to the seam) or 0.007 beside it (the
/// side turned 0.1 degrees either way, so the seam crosses one end's rail or the other's): the
/// ends walk the edge across the seam's vertex (the pin's `side_edge_pieces`), the edge's
/// pieces and the vertex go, and the seam re-ends on the chamfer's foot. The volume is the
/// case's closed form (the chamfer's cone less the ball, each depth's disc cut by the side,
/// integrated over the depth), 10388.1324315 (the pin's chord setback gives 10386.4278707:
/// docs/12 `chamfer-section-chord-setback`). Every body is checked in full.
///
/// The chamfer is held (row PF1992), so it is built as its net (row `PF5146`), its crests
/// capped on the net's own sections (ruled 1221zzOP (a)), and the two ends meet on one
/// section turned once about the axis. The volume is held to the exact cone's 1e-6 wherever
/// the body does not owe [`Owed::HeldRevolutionFit`]: the net fitted through the held
/// stations leaves it 8.16e-5 over (the same at every seam and in both modes), the fit owed
/// until the held revolution's net is exact (row PF6261). Prove's body notes it; Sample's
/// net carries the trace's decisions instead and is Prove's net, its volume Prove's to 1e-9.
#[test]
fn a_ball_pockets_chamfer_ends_meet_across_the_balls_seam_at_an_open_side() {
    let want = 10_388.132_431_5;
    for turn in [0.0, 0.1_f64.to_radians(), -0.1_f64.to_radians()] {
        // the plate [-26, 4] x [-15, 15] x [-12, 0], turned about the ball's axis
        let (s, c) = fmath::sin_cos(turn);
        let corner = [-26.0 * c + 15.0 * s, -26.0 * s - 15.0 * c, -12.0];
        let plate =
            with_cx(|cx| scx_make::block(&frame(corner, turn), [30.0, 30.0, 12.0].map(mm), cx))
                .unwrap()
                .body;
        let ball = with_cx(|cx| scx_make::sphere(&frame([0.0; 3], 0.0), mm(5.0), cx))
            .unwrap()
            .body;
        let part = op(&plate, &ball, BooleanOp::Subtract);
        let rim: Vec<EdgeId> = part
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=8).all(|i| {
                    let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                    (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-6 && p.z.abs() < 1e-6
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert!(!rim.is_empty());
        // Prove's volume and whether its body owes the held revolution's fit
        let mut proved: Option<(f64, bool)> = None;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: rim.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(3.8))),
                section: Section::Chord,
            };
            let out = under(proofs, |cx| {
                blend_with(&part, &[ask], &BlendOptions::default(), cx)
            })
            .unwrap_or_else(|e| panic!("turn {turn} {proofs:?}: {e:?}"))
            .done
            .body;
            let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            assert!(
                report.list.is_empty(),
                "turn {turn} {proofs:?}: {:?}",
                report.list.first()
            );
            let owes = out
                .noted()
                .iter()
                .any(|b| b.owed() == Some(Owed::HeldRevolutionFit));
            let got = vol(&out);
            match (proofs, proved) {
                // under Sample the trace's decisions mark the net instead (a re-run under
                // Prove rebuilds it): its body is Prove's, the same net
                (Proofs::Sample, Some((v, true))) => {
                    assert!(
                        (got - v).abs() < 1e-9,
                        "turn {turn}: Sample {got} against Prove {v}"
                    );
                }
                _ if owes => {}
                _ => assert!(
                    (got - want).abs() < 1e-6,
                    "turn {turn} {proofs:?}: {got} against {want}, noted {:?}",
                    out.noted()
                ),
            }
            if proofs == Proofs::Prove {
                proved = Some((got, owes));
            }
        }
    }
}

/// The pin's `a_rim_cut_by_a_smaller_cylinder_blends_past_its_seam` (solidcraft#32239): the
/// rim of a bore or a boss cut by a smaller one, blended just past the smaller one's seam, by
/// less than the smaller one's rim is long up to it.
#[test]
fn a_rim_cut_by_a_smaller_cylinder_blends_past_its_seam() {
    let seam = 35f64.to_radians();
    let mut got = Vec::new();
    for (how, chamfer, large, small, apart, sizes) in [
        (BooleanOp::Subtract, true, 9.0, 4.0, 8.0, [1.81, 2.0, 2.31]),
        (BooleanOp::Union, false, 8.0, 3.0, 6.0, [0.64, 0.8, 1.0]),
    ] {
        let (z, h) = if chamfer { (10.0, 11.0) } else { (TOP, 10.0) };
        for (i, [x, y]) in [[apart, 0.0], [0.0, apart], [-apart, 0.0], [0.0, -apart]]
            .into_iter()
            .enumerate()
        {
            let part = op(
                &op(&plate(), &upright([0.0, 0.0, z], large, h, seam), how),
                &upright([x, y, z], small, h, seam),
                how,
            );
            let before = vol(&part);
            let edges = rim(&part, large);
            for (j, size) in sizes.into_iter().enumerate() {
                // this round's foot just touches the smaller boss's: refused by the pin too
                // (solidcraft#33231), left out as the pin leaves it
                if size == 1.0 && y < 0.0 {
                    continue;
                }
                let blend = if chamfer {
                    Blend::Chamfer(size)
                } else {
                    Blend::Round(size)
                };
                let (deep, cut) = on_upright(large, blend);
                let want = along_cut_rim(apart, deep, |_| large, cut, |_| small);
                let checked = i == 0 && j == 0;
                let v = blended(&part, edges.clone(), blend, Proofs::Prove, checked)
                    .map(|a| if chamfer { before - a } else { a - before });
                got.push((format!("{small} at {x}, {y}, {blend:?}"), v, want));
            }
        }
    }
    all_near(got);
}

/// What stands in or on the plate's top at a place, by its radius there
/// (`issue_32240_tests`).
#[derive(Clone, Copy, Debug)]
enum Form {
    /// A hole 10 deep.
    Bore(f64),
    /// A cylinder 10 high.
    Boss(f64),
    /// A ball centred in the top, cut away.
    Pocket(f64),
    /// The same ball, joined.
    Ball(f64),
}

impl Form {
    fn radius(self) -> f64 {
        match self {
            Self::Bore(r) | Self::Boss(r) | Self::Pocket(r) | Self::Ball(r) => r,
        }
    }

    /// Its radius at depth (a boss: height) `z` from the plate's top.
    fn radius_at(self, z: f64) -> f64 {
        match self {
            Self::Bore(r) | Self::Boss(r) => r,
            Self::Pocket(r) | Self::Ball(r) => (r * r - z * z).sqrt(),
        }
    }

    /// `part` with this form at `(x, y)` (a cylinder's seam the pin's).
    fn put(self, part: &Brep, x: f64, y: f64) -> Brep {
        let (tool, how) = match self {
            Self::Bore(r) => (
                upright([x, y, TOP - 10.0], r, 11.0, PIN_SEAM),
                BooleanOp::Subtract,
            ),
            Self::Boss(r) => (upright([x, y, TOP], r, 10.0, PIN_SEAM), BooleanOp::Union),
            Self::Pocket(r) => (ball([x, y, TOP], r), BooleanOp::Subtract),
            Self::Ball(r) => (ball([x, y, TOP], r), BooleanOp::Union),
        };
        op(part, &tool, how)
    }

    /// A rim cut into the plate: a blend takes off; at the foot of what stands on it, it adds.
    fn cut_in(self) -> bool {
        matches!(self, Self::Bore(_) | Self::Pocket(_))
    }
}

/// `blends` on the rim of `form` at the origin where `beside` stands at each of `centres`:
/// each case, its volume taken off or added, and its closed form.
///
/// The blends run under `Proofs::Sample`, the mode the app runs and the pin's route: the cuts
/// of a chamfer by the ball's face are traced, and the trace's sampled arm takes its spans as
/// the pin does (`Owed::MarchCert`). Under `Proofs::Prove` two of the bore cases (a pocket r 3
/// at -6, -1, r 6 at -5, -2) prove that trace at about 60 times the sampled arm's cost, which
/// is the Prove arm's own row (`PF4815`, from `PF4813`); the seam rules these tests port are
/// decided before the trace, the same in every mode. The checked body is still checked under
/// `Proofs::Prove`.
fn beside_cases(
    form: Form,
    beside: Form,
    centres: &[[f64; 2]],
    blends: &[Blend],
) -> Vec<(String, Result<f64, String>, f64)> {
    let r = form.radius();
    let mut got = Vec::new();
    for (i, &[x, y]) in centres.iter().enumerate() {
        let apart = fmath::hypot(x, y);
        let part = beside.put(&form.put(&plate(), 0.0, 0.0), x, y);
        let before = vol(&part);
        let edges = rim(&part, r);
        for (j, &blend) in blends.iter().enumerate() {
            let (deep, cut) = match form {
                Form::Bore(_) | Form::Boss(_) => on_upright(r, blend),
                Form::Pocket(_) | Form::Ball(_) => on_ball(r, blend),
            };
            let want = along_cut_rim(
                apart,
                deep,
                |z| form.radius_at(z),
                cut,
                |z| beside.radius_at(z),
            );
            let checked = i == 0 && j == 0;
            let v = blended(&part, edges.clone(), blend, Proofs::Sample, checked).map(|a| {
                if form.cut_in() {
                    before - a
                } else {
                    a - before
                }
            });
            got.push((
                format!("{form:?}, {beside:?} at {x}, {y}, {blend:?}"),
                v,
                want,
            ));
        }
    }
    got
}

/// The pin's `a_rim_cut_by_a_ball_blends_past_the_points_the_balls_rim_is_split_at` (#32240),
/// its bore beside a ball pocket: the sizes and places of the issue's tables the pin refused
/// before #32757.
#[test]
fn a_bores_rim_cut_by_a_ball_pocket_blends_past_its_split_points() {
    use Blend::{Chamfer, Round};
    use Form::{Bore, Pocket};
    let mut got = beside_cases(
        Bore(8.0),
        Pocket(6.0),
        &[[5.0, 2.0], [-5.0, 2.0]],
        &[
            Chamfer(1.44),
            Chamfer(2.0),
            Chamfer(3.0),
            Round(1.44),
            Round(2.0),
        ],
    );
    got.extend(beside_cases(
        Bore(9.0),
        Pocket(8.0),
        &[[-4.0, 1.0], [4.0, 1.0]],
        &[Chamfer(2.0)],
    ));
    got.extend(beside_cases(
        Bore(8.0),
        Pocket(7.0),
        &[[8.0, -5.0], [-8.0, -5.0]],
        &[Chamfer(2.0)],
    ));
    got.extend(beside_cases(
        Bore(6.0),
        Pocket(3.0),
        &[[6.0, -1.0], [-6.0, -1.0], [6.0, 1.0]],
        &[Chamfer(2.0)],
    ));
    got.extend(beside_cases(
        Bore(5.0),
        Pocket(6.0),
        &[[-5.0, -2.0], [5.0, -2.0]],
        &[Chamfer(2.0)],
    ));
    got.extend(beside_cases(
        Bore(8.0),
        Pocket(9.0),
        &[[-8.0, -5.0], [8.0, -5.0]],
        &[Chamfer(2.0)],
    ));
    all_near(got);
}

/// The same test's other forms (#32240): a pocket's, a boss's and a bore's rim beside a ball
/// pocket or a joined ball.
#[test]
fn other_rims_cut_by_a_ball_blend_past_its_split_points() {
    use Blend::Chamfer;
    use Form::{Ball, Bore, Boss, Pocket};
    let twin = [[5.0, 2.0], [-5.0, 2.0]];
    let mut got = beside_cases(Pocket(8.0), Pocket(6.0), &twin, &[Chamfer(2.0)]);
    got.extend(beside_cases(Boss(8.0), Pocket(6.0), &twin, &[Chamfer(2.0)]));
    got.extend(beside_cases(Bore(8.0), Ball(6.0), &twin, &[Chamfer(2.0)]));
    got.extend(beside_cases(
        Pocket(5.0),
        Pocket(3.0),
        &[[5.0, -2.8], [-5.0, -2.8]],
        &[Chamfer(0.2), Chamfer(1.0), Chamfer(2.0)],
    ));
    all_near(got);
}

/// A box from `lo` to `hi`.
fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&frame(lo, 0.0), [0, 1, 2].map(|i| mm(hi[i] - lo[i])), cx))
        .unwrap()
        .body
}

/// The edges of `b` whose every sampled point `keep` takes.
fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                keep(
                    curve.point(
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0,
                    ),
                )
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The pin's `a_rod_tongues_end_rounds_to_a_quarter_ball_from_each_of_its_faces` (#26082, the
/// guard #32757 keeps): a square tongue rounded to a rod as thick as it is long, its end
/// rounded by the rod's radius: half a ball. Row PF4803: the ball's rail on the rod lies on
/// the rod's far arcs, which the blend rides, and the ring of no width between is removed.
/// The pin splits the half ball in four, a quarter from each rod face. scx first takes out the
/// rod's four seams (one cylinder: `own_splits`, the pin's `without_splits_at_picks`) and keeps
/// one as the tube's own seam. The end's four quarter arcs lie on one circle written as two
/// records an ulp apart (corner minus radius, corner plus radius): row PF4836 keeps all four
/// apart (`own_splits::circles_held`), so the ball comes in the pin's four quarters whatever
/// the primitives' order. Before it the equal pairs alone were joined, and the count followed
/// the order (nine on main before PF4812, eight after it, row PF4827).
#[test]
fn a_rod_tongues_end_rounds_to_a_quarter_ball_from_each_of_its_faces() {
    let r = 0.85;
    let part = op(
        &bx([16.5, 5.55, 0.0], [21.1, 11.95, 3.0]),
        &bx([17.95, 4.7, 0.9], [19.65, 5.55, 2.6]),
        BooleanOp::Union,
    );
    let corners = [[19.65, 2.6], [17.95, 2.6], [17.95, 0.9], [19.65, 0.9]];
    let sides = edges_where(&part, |p| {
        p.y > 4.7 - 1e-9
            && p.y < 5.55 + 1e-9
            && corners
                .iter()
                .any(|&[x, z]| (p.x - x).abs() < 1e-9 && (p.z - z).abs() < 1e-9)
    });
    assert_eq!(sides.len(), 4);
    let round = |b: &Brep, edges| {
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
            .unwrap_or_else(|e| panic!("{e:?}"))
            .done
            .body
    };
    let rod = round(&part, sides);
    let end = edges_where(&rod, |p| (p.y - 4.7).abs() < 1e-9);
    let b = round(&rod, end);
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list.first());
    let (v, want) = (vol(&b), 4.6 * 6.4 * 3.0 + 2.0 / 3.0 * PI * r * r * r);
    assert!((v - want).abs() < 1e-6, "{v} for {want}");
    // the flat end and the rod's faces are gone: the box's six and the ball's four quarters
    assert_eq!((rod.faces().len(), b.faces().len()), (11, 10));
}

/// Row PF4836: the same rod built from its primitives in other orders (the union's operands
/// swapped, the blocks made from their far corners, the asked edges in reverse) ends in the
/// same four quarters: the joins do not rest on which arc came with which circle record.
#[test]
fn a_rod_tongues_quarter_ball_does_not_follow_the_primitives_order() {
    let r = 0.85;
    let far = |lo: [f64; 3], hi: [f64; 3]| {
        let f = Frame::new(
            Point3::new(hi[0], hi[1], lo[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::block(&f, [0, 1, 2].map(|i| mm(hi[i] - lo[i])), cx))
            .unwrap()
            .body
    };
    let (tab, tongue) = ([16.5, 5.55, 0.0], [21.1, 11.95, 3.0]);
    let (lo, hi) = ([17.95, 4.7, 0.9], [19.65, 5.55, 2.6]);
    let corners = [[19.65, 2.6], [17.95, 2.6], [17.95, 0.9], [19.65, 0.9]];
    for (swap, turn, reverse) in [
        (true, false, false),
        (false, true, false),
        (true, true, true),
    ] {
        let (a, b) = if turn {
            (far(tab, tongue), far(lo, hi))
        } else {
            (bx(tab, tongue), bx(lo, hi))
        };
        let part = if swap {
            op(&b, &a, BooleanOp::Union)
        } else {
            op(&a, &b, BooleanOp::Union)
        };
        let mut sides = edges_where(&part, |p| {
            p.y > 4.7 - 1e-9
                && p.y < 5.55 + 1e-9
                && corners
                    .iter()
                    .any(|&[x, z]| (p.x - x).abs() < 1e-9 && (p.z - z).abs() < 1e-9)
        });
        let round = |b: &Brep, mut edges: Vec<EdgeId>| {
            if reverse {
                edges.reverse();
            }
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
                .unwrap_or_else(|e| panic!("{e:?}"))
                .done
                .body
        };
        sides.sort_unstable();
        let rod = round(&part, sides);
        let end = edges_where(&rod, |p| (p.y - 4.7).abs() < 1e-9);
        let b = round(&rod, end);
        let case = format!("swap {swap}, turn {turn}, reverse {reverse}");
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{case}: {:?}", report.list.first());
        let (v, want) = (vol(&b), 4.6 * 6.4 * 3.0 + 2.0 / 3.0 * PI * r * r * r);
        assert!((v - want).abs() < 1e-6, "{case}: {v} for {want}");
        assert_eq!((rod.faces().len(), b.faces().len()), (11, 10), "{case}");
    }
}
