// Written for solidcorex. Apache-2.0.
//! A round of radius 1 along a ridge about 2 m long with one tight bend (PF11933). The ridge bends
//! tighter than the ball's centre stands from it, so the round is traced on the ball's centres, which
//! are run on past each end until both rails have left the body. That run is about 5 mm, and a step on
//! so long an edge about 8 mm: no step was taken, and the round was refused for running out at the end.
//! From about 1000 times the radius on every such edge was; half as long it was built.
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::FRAC_PI_6;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, extrude_joined};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Two walls 30 degrees either side of upright, meeting in the ridge `y = 0`, `z = f(x)`, from
/// `x = -arm` to `arm`: `f` falls 0.3 a millimetre either way from a bend 0.9 wide, and a hundredth of
/// the arm more at its end, so that each arm stays a cubic and the ridge is one curve.
fn ridge(arm: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let (s, b) = (0.3, 0.45);
    let (sin, cos) = (fmath::sin(FRAC_PI_6), fmath::cos(FRAC_PI_6));
    let p = |x: f64, z: f64| Point2::new(x, -z * sin);
    let on = |x: f64| p(x, -s * x.abs());
    let part = |k: f64| b + (arm - b) * k / 3.0;
    let (low, tip) = (-(s * arm + 0.01 * arm + 20.0), -s * arm - 0.01 * arm);
    let region = Region::new(
        vec![
            Segment::Cubic {
                start: p(arm, tip),
                c1: on(part(2.0)),
                c2: on(part(1.0)),
                end: on(b),
            },
            Segment::Cubic {
                start: on(b),
                c1: p(b / 3.0, -s * b / 3.0),
                c2: p(-b / 3.0, -s * b / 3.0),
                end: on(-b),
            },
            Segment::Cubic {
                start: on(-b),
                c1: on(-part(1.0)),
                c2: on(-part(2.0)),
                end: p(-arm, tip),
            },
            Segment::line(p(-arm, tip), p(-arm, low)),
            Segment::line(p(-arm, low), p(arm, low)),
            Segment::line(p(arm, low), p(arm, tip)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let joins = [vec![false, true, true, false, false, false]];
    let walls = [-cos, cos].map(|z| {
        let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, sin, z), Vec3::X).unwrap();
        let span = Span::new(mm(3.0 * low), mm(-3.0 * low));
        extrude_joined(&region, &joins, &f, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    });
    let [a, c] = &walls;
    let body = boolean(a, c, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            q.y.abs() < 1e-3 && q.z > -1.0
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(top.len(), 1);
    let id = *top.first().unwrap();
    (body, id)
}

/// The volume each round takes off is an integral outside the kernel: over the ridge's length and the
/// round's width, the walls' height over the highest of the balls there.
#[test]
fn a_round_on_a_ridge_a_thousand_radii_long_runs_out_at_its_ends() {
    for (arm, taken) in [(400.0, 525.382_415_4), (1000.0, 1_313.428_513_4)] {
        let (body, id) = ridge(arm);
        let was = volume(&body);
        // under proof a rail beside a knot line of the walls refuses both
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![id],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let round = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{arm}: {e:?}"))
            .done
            .body;
        let full = scx_check::check(&round, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{arm}: {:?} open {:?}",
            full.list,
            full.undecided
        );
        // the round is fitted within 1e-6 of its balls; it is under 2.3 wide
        let within = 1e-6 * 2.3 * 2.2 * arm;
        let off = was - volume(&round) - taken;
        assert!(off.abs() <= within, "{arm}: {off:e}");
    }
}
