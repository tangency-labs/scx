// Written for solidcorex. Apache-2.0.
//! Row `PF8832`: the end of a bar whose walls lean in from it, its edges rounded together with
//! curvature-continuous sections. The rounds' mitre at an upright runs out past both rounds'
//! ends on the bar's sides before it turns in to the end face, and each round's net stopped at
//! its ends: under Prove the volume failed (`IntegrandNotFinite`), under Sample it was read off
//! the net and up to 6e-5 mm3 short.
//!
//! **Truth**, from no kernel, worked out apart from this file: at the height `h` over the end
//! both rounds stand one distance `x(h)` inside the end's outline, so the bar's section there
//! is the outline, a disc's segment, moved in by `x`, its area `A(x)` closed
//! form; the walls stand at `x = h tan(lean)`. The rounded bar has
//! `∫ A(h tan(lean)) dh - ∫ (A(h tan(lean)) - A(x)) dh`, `x` and `h` the G2 section's between the
//! two faces, of the weight at which it takes off a circle's area.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Undecided;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_taper::{Span, Taper, extrude};

use crate::sc::{edges_at, mm, vol, with_cx};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// The outline `segs` drawn up by `height`, its walls leaning in by `lean` degrees.
fn bar(segs: Vec<Segment>, height: f64, lean: f64) -> Brep {
    let doc = Document::default();
    extrude(
        &Region::new(segs, vec![], doc.resolution()).unwrap(),
        &Frame::WORLD,
        Span::new(mm(0.0), mm(height)),
        Taper::new(lean.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The two edges at the foot of `body` rounded `r` in one ask: a solid of `faces` faces and the
/// volume `want`. Under Sample each round may stand off by a part of the approximation
/// tolerance (1e-5) over its face, some 60 mm2 per unit of `r`.
#[track_caller]
fn rounds(body: &Brep, r: f64, prove: bool, faces: usize, want: f64) {
    let c = 10.0 * fmath::cos(67.5_f64.to_radians());
    let picks = [[10.0, 0.0, 0.0], [c, 0.0, 0.0]];
    // the certified nets take half a minute a bar: proved on one
    let modes = [(Proofs::Sample, 6e-5 * r), (Proofs::Prove, 1e-7)];
    for (proofs, within) in modes.into_iter().take(if prove { 2 } else { 1 }) {
        let doc = Document::with_resolution(body.resolution());
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let asks = [BlendAsk {
            edges: edges_at(body, &picks),
            size: Size::Radius(mm(r)),
            section: G2,
        }];
        let got = blend_with(
            body,
            &asks,
            &BlendOptions::default(),
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        )
        .unwrap_or_else(|e| panic!("r {r} {proofs:?}: {e:?}"))
        .done
        .body;
        let report = with_cx(|cx| scx_check::check(&got, cx, scx_check::Scope::Full).unwrap());
        // (the touch of two smooth rounds where their rails cross may stay undecided)
        assert!(
            report.class == scx_check::Class::Solid && report.list.is_empty(),
            "r {r} {proofs:?}: {report:?}"
        );
        if proofs == Proofs::Prove {
            touches_alone(&got, &report);
        }
        assert_eq!(got.faces().count(), faces, "r {r} {proofs:?}");
        let v = vol(&got);
        assert!(
            (v - want).abs() < within,
            "r {r} {proofs:?}: {v}, want {want}"
        );
    }
}

/// The crossings the Full check may leave open on the rounded bar, each once: the two rounds
/// where their rails cross on the end, and the arc's wall and its round beside the upright,
/// tangent there.
#[track_caller]
fn touches_alone(got: &Brep, report: &scx_check::Findings) {
    let wall = |f: FaceId| matches!(got.face(f).unwrap().surface(), Surface::Cone(_));
    let round = |f: FaceId| matches!(got.face(f).unwrap().surface(), Surface::Procedural(_));
    let arc_s = |f: FaceId| {
        let beside = |u: scx_brep::Use<'_>| u.edge().uses().any(|o| wall(o.face().id()));
        round(f) && got.face(f).unwrap().uses().any(beside)
    };
    let (mut rounds, mut tangent) = (0, 0);
    for u in &report.undecided {
        match u {
            Undecided::SsiRefused { a, b, .. } if round(*a) && round(*b) => rounds += 1,
            Undecided::SsiRefused { a, b, .. }
                if (wall(*a) && arc_s(*b)) || (wall(*b) && arc_s(*a)) =>
            {
                tangent += 1;
            }
            _ => panic!("{u:?}"),
        }
    }
    assert!(rounds <= 1 && tangent <= 1, "{:?}", report.undecided);
}

/// A disc's segment, its arc 135 degrees of radius 10. The bar 20 tall whose walls lean in 10
/// degrees ends in a ridge at 17.5, where its arc's wall and its flat one meet.
#[test]
fn a_d_bar_s_end_rounds_where_its_walls_lean_in() {
    let half = 67.5_f64.to_radians();
    let (c, s) = (10.0 * fmath::cos(half), 10.0 * fmath::sin(half));
    let (a, b) = (Point2::new(c, -s), Point2::new(c, s));
    for (lean, r, want) in [
        (5.0, 1.0, 992.031_760_070),
        (5.0, 2.0, 963.206_503_927),
        (5.0, 0.5, 999.782_139_296),
        (2.0, 1.0, 1_359.938_052_805),
        (10.0, 1.0, 552.354_231_925),
        (-5.0, 1.0, 2_460.256_933_611),
    ] {
        let segs = vec![
            Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let body = bar(segs, 20.0, lean);
        let faces = body.faces().count() + 2;
        rounds(&body, r, (lean, r) == (5.0, 1.0), faces, want);
    }
}
