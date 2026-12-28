// Written for solidcorex. Apache-2.0.
//! A tilted cylinder cut by planes into several walls, one wall then made thinner or moved, and a
//! round on that wall's rim deleted with its end faces (row PF10402). The tip of a round's flat
//! end lies in the plane through the cylinder's axis, so the two places where the end could close
//! are equally far from it. The far one gave a crossed body, 1 to 14 mm3 short.
#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_surface::{Surface, blend::Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(lo: [f64; 3], hi: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::from(lo), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    scx_make::block(&at, size, cx).unwrap().body
}

/// A cylinder about `middle`, leaning by `lean` towards -x.
fn drum(middle: Point3, lean: f64, [r, h]: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(lean);
    let z = Vec3::new(-s, 0., c);
    let at = Frame::new(middle - z * (0.5 * h), z, Vec3::new(c, 0., s)).unwrap();
    scx_make::cylinder(&at, mm(r), mm(h), cx).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (scx_brep::op::Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// One cylinder, the edit of the wall beside the rounded arc, and the volume without the round.
struct Case {
    /// Cut by a block on every side, or by two planes.
    in_block: bool,
    lean: f64,
    /// The round's radius.
    r: f64,
    /// The wall moved by -0.2 along x, or made thinner by 0.2.
    shift: bool,
    want: f64,
}

#[test]
fn a_round_on_a_wall_of_its_own_radius_or_axis_gives_the_rim_back() {
    let case = |in_block, lean, r, shift, want| Case {
        in_block,
        lean,
        r,
        shift,
        want,
    };
    for k in [
        case(false, -0.02, 0.8, false, 2702.29400),
        case(false, -0.04, 0.5, false, 2701.97708),
        case(false, -0.04, 0.8, false, 2701.97708),
        case(true, -0.02, 0.8, false, 5785.92665),
        case(true, -0.05, 0.8, false, 5780.95103),
        case(true, 0.04, 0.8, false, 5676.55536),
        case(true, 0.05, 0.8, false, 5675.32374),
        case(true, 0.04, 0.8, true, 5847.76449),
        case(true, 0.05, 0.8, true, 5846.07315),
    ] {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let whole = if k.in_block {
            let round = drum(Point3::new(0.5, 2., 0.4), k.lean, [10.6, 17.], cx);
            let block = block([-10., -11.875, -9.5], [10., 11.875, 9.5], cx);
            boolean(&block, &round, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        } else {
            let round = drum(Point3::ORIGIN, k.lean, [8., 14.], cx);
            let side = block([7.3, -30., -30.], [30., 30., 30.], cx);
            let back = block([-30., 7.2, -30.], [30., 30., 30.], cx);
            let cut = boolean(&round, &side, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            boolean(&cut, &back, BooleanOp::Subtract, cx).unwrap().body
        };
        let index = if k.lean > 0. { 4 } else { 0 };
        let rim = whole.edges().nth(index).unwrap();
        let wall = rim
            .fins()
            .map(|f| f.face)
            .find(|&f| matches!(whole.face(f).unwrap().surface(), Surface::Cylinder(_)))
            .unwrap();
        let sharp = if k.shift {
            direct::move_faces(&whole, &[wall], Motion::Translate(Vec3::X * -0.2), cx)
                .unwrap()
                .body
        } else {
            offset_faces(&whole, &[(wall, mm(-0.2))], Join::Extend, cx)
                .unwrap()
                .body
        };
        assert!((vol(&sharp) - k.want).abs() < 1e-5, "{}", vol(&sharp));
        let ask = BlendAsk {
            edges: vec![sharp.edges().nth(index).unwrap().id()],
            size: Size::Radius(mm(k.r)),
            section: Section::Circle,
        };
        let rounded = blend(&sharp, &[ask], cx).unwrap().done.body;
        let mut added: Vec<FaceId> = rounded
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| sharp.face(*f).is_none())
            .collect();
        for _ in 0..2 {
            added.reverse();
            let healed = delete_faces(&rounded, &added, cx).unwrap().body;
            let report = scx_check::check(&healed, cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Solid,
                "{report:?}"
            );
            assert_eq!(healed.edges().len(), sharp.edges().len());
            assert_eq!(healed.vertices().len(), sharp.vertices().len());
            assert!((vol(&healed) - k.want).abs() < 1e-5, "{}", vol(&healed));
        }
    }
}
