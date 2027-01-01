// Written for solidcorex. Apache-2.0.
//! #3575: the mouth of a blind hole through the side of a lobed post. Its one vertex
//! moves with the hole's seam. The round takes the same volume at every turn.
//!
//! Independent volumes by flux of (x, 0, 0). The floor at x = 0, caps and bore wall
//! give zero. On the wall W = (X, Y) with outward unit normal N, integrate X dY dz
//! up to contact. At angle a from +z towards +y the ball centre C has xy = W - r N,
//! y = y0 + (5 + r) sin(a), z = 18 + (5 + r) cos(a). The round runs from the bore
//! to the wall on P = C + r unit((1-t)(0, -sin(a), -cos(a)) + t N), 0 <= t <= 1.
//! Add the integral of P.x times the x component of `P_a` cross `P_t`. Gauss quadrature
//! split at the wall knots with 24 and 40 points agrees to the digits below.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    Region, Segment,
    spline::{Closure, fit_beziers},
};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[derive(Debug, Clone, Copy)]
enum Wall {
    Lobed,
    Opposite,
    Round,
    Cylinder,
}

fn post(wall: Wall, cx: &mut Cx<'_>) -> Brep {
    if matches!(wall, Wall::Cylinder) {
        return scx_make::cylinder(&Frame::WORLD, mm(16.), mm(36.), cx)
            .unwrap()
            .body;
    }
    let shift = if matches!(wall, Wall::Opposite) {
        18
    } else {
        0
    };
    let amp = if matches!(wall, Wall::Round) { 0. } else { 2. };
    let pts: Vec<_> = (0..=36)
        .map(|k| {
            let a = f64::from((k + shift) % 36 * 10).to_radians();
            let r = 16. + amp * fmath::cos(3. * a);
            Point2::new(r * fmath::cos(a), r * fmath::sin(a))
        })
        .collect();
    let segs: Vec<_> = fit_beziers(&pts, Closure::Closed)
        .unwrap()
        .iter()
        .map(|[a, b, c, d]| Segment::cubic(*a, *b, *c, *d))
        .collect();
    let joins = vec![vec![true; segs.len()]];
    let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(36.));
    scx_make::extrude_joined(&region, &joins, &Frame::WORLD, span, cx)
        .unwrap()
        .body
}

fn drill(wall: Wall, y: f64, angle: f64, cx: &mut Cx<'_>) -> Brep {
    let post = post(wall, cx);
    let a = angle.to_radians();
    let frame = Frame::new(
        Point3::new(0., y, 18.),
        Vec3::X,
        Vec3::new(0., fmath::sin(a), fmath::cos(a)),
    )
    .unwrap();
    let cutter = scx_make::cylinder(&frame, mm(5.), mm(32.), cx)
        .unwrap()
        .body;
    boolean(&post, &cutter, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

// Keep the cut identical in the two calls. Only the round is under test.
fn check(wall: Wall, y: f64, r: f64, angle: i32, expected: f64) {
    let doc = Document::default();
    let body = drill(wall, y, f64::from(angle), &mut PlainCx::new().cx(&doc));
    let bore = |s: &Surface| matches!(s, Surface::Cylinder(c) if c.radius().mm() < 10.0);
    let edges: Vec<_> = body
        .edges()
        .filter(|e| {
            e.uses().any(|u| bore(u.face().surface()))
                && e.uses().any(|u| {
                    let s = u.face().surface();
                    !bore(s) && !matches!(s, Surface::Plane(_))
                })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let what = format!("{wall:?} y {y} r {r} seam {angle}");
    if y > 5.0 {
        let [id] = edges.as_slice() else {
            panic!("{what}: expected one edge, got {edges:?}");
        };
        let [start, end] = body.edge(*id).unwrap().ends();
        assert_eq!(start, end, "{what}");
    }
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let what = format!("{what} {proofs:?}");
        let got = blend(&body, core::slice::from_ref(&ask), cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let rounded = &got.done.body;
        let v = volume(
            rounded,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        let found = scx_check::check(rounded, cx, Scope::Full).unwrap();
        println!(
            "{what}: {v:.11}, {} edges, {} rounds, {:?}, {} faults, {} unchecked, {:?}",
            ask.edges.len(),
            got.made.len(),
            found.class,
            found.list.len(),
            found.unchecked.len(),
            found.undecided
        );
        assert!(
            (v - expected).abs() <= 1e-9 * expected,
            "{what}: {v} vs {expected}"
        );
        assert!(
            found.class == Class::Solid && found.list.is_empty() && !found.ran_short(),
            "{what}: {found:?}"
        );
        if !found.undecided.is_empty() {
            // #1462: at a tangent contact Full can leave one box smaller than
            // the zone between the spline wall and the new round.
            let [
                Undecided::SsiRefused {
                    a,
                    b,
                    cause: SsiError::Unresolved { size, .. },
                },
            ] = found.undecided[..]
            else {
                panic!("{what}: {found:?}");
            };
            let pair = [a, b];
            let wall_face = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .unwrap()
                .id();
            assert!(
                matches!(wall, Wall::Lobed)
                    && y < 7.0
                    && size.mm() < doc.resolution().zone().mm()
                    && pair.contains(&wall_face)
                    && got.made.iter().any(|f| pair.contains(&f.face())),
                "{what}: {found:?}"
            );
        }
    }
}

// Keep each turn separate so the long full checks can run independently.
macro_rules! mouth {
    ($name:ident, $wall:ident, $y:expr, $r:expr, $angle:expr, $volume:expr) => {
        #[test]
        fn $name() {
            check(Wall::$wall, $y, $r, $angle, $volume);
        }
    };
}

const V: f64 = 27_979.944_198_32;
mouth!(seam_0, Lobed, 7.0, 1.7, 0, V);
mouth!(seam_15, Lobed, 7.0, 1.7, 15, V);
mouth!(seam_30, Lobed, 7.0, 1.7, 30, V);
mouth!(seam_45, Lobed, 7.0, 1.7, 45, V);
mouth!(seam_90, Lobed, 7.0, 1.7, 90, V);
mouth!(seam_135, Lobed, 7.0, 1.7, 135, V);
mouth!(seam_150, Lobed, 7.0, 1.7, 150, V);
mouth!(seam_165, Lobed, 7.0, 1.7, 165, V);
mouth!(seam_180, Lobed, 7.0, 1.7, 180, V);
mouth!(seam_210, Lobed, 7.0, 1.7, 210, V);
mouth!(seam_270, Lobed, 7.0, 1.7, 270, V);
mouth!(seam_330, Lobed, 7.0, 1.7, 330, V);

mouth!(at_5_5_seam_45, Lobed, 5.5, 1.7, 45, 27_870.436_249_10);
mouth!(at_5_5_seam_135, Lobed, 5.5, 1.7, 135, 27_870.436_249_10);
mouth!(at_6_seam_45, Lobed, 6.0, 1.7, 45, 27_903.776_586_64);
mouth!(at_6_seam_135, Lobed, 6.0, 1.7, 135, 27_903.776_586_64);
mouth!(at_6_5_seam_45, Lobed, 6.5, 1.7, 45, 27_940.464_220_90);
mouth!(at_6_5_seam_135, Lobed, 6.5, 1.7, 135, 27_940.464_220_90);
// The rail crosses the same wall knot twice. One step to a spine knot
// lengthens past the second crossing, once in each march direction.
mouth!(joint_210, Lobed, 6.5, 1.7, 210, 27_940.464_220_90);
mouth!(joint_330, Lobed, 6.5, 1.7, 330, 27_940.464_220_90);

mouth!(radius_0_3, Lobed, 7.0, 0.3, 45, 28_054.073_548_66);
mouth!(radius_1, Lobed, 7.0, 1.0, 45, 28_030.848_391_54);
mouth!(radius_1_4, Lobed, 7.0, 1.4, 45, 28_005.646_963_56);
mouth!(opposite_wall_seam, Opposite, 7.0, 1.7, 45, V);
mouth!(circular_spline, Round, 7.0, 1.7, 45, 27_775.420_535_57);
mouth!(cylinder, Cylinder, 7.0, 1.7, 45, 27_775.494_060_50);
