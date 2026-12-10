// Written for solidcorex. Apache-2.0.
//! A plane tangent to a torus face's rim circle (row PF2606, the pin's #28050 boss foot round
//! at `r = 2`, scx-blend `boss_past_rim`): the block's side `y = 0` against the round's torus,
//! centre `(36, 4.5, 22)`, axis `z`, major `4.5`, minor `2`, the face its lower inner quarter
//! from the rim circle `z = 20` (radius `4.5`) to the boss. The side is tangent to that circle
//! at `(36, 0, 20)`. The plane cuts the tube in a curve whose points lie at radius at least
//! `4.5` from the axis, outside the face but for that one point, where it touches the face's
//! rim (and the side face's top edge, `z = 20`). The boxes and tolerances are the crease's ask.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, Torus};

use super::super::{Traced, intersect};
use crate::SsiError;

/// The ask as the round's crease makes it, with the torus's seam towards `seam` (`+x` or
/// `-x`) and its box's low `v` side as the face's enclosure rounds it.
fn ask(seam: f64, v0: f64) -> Result<Traced, SsiError> {
    let frame =
        |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap_or_else(|| panic!("frame"));
    let side = Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )));
    let torus = Torus::new(
        frame(
            Point3::new(36.0, 4.5, 22.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(seam, 0.0, 0.0),
        ),
        Length::from_mm(4.5),
        Length::from_mm(2.0),
        Sense::Reversed,
    )
    .unwrap_or_else(|e| panic!("torus: {e:?}"));
    let round = Surface::Torus(torus);
    let ae = Extent2d::from_bounds(
        -2.000_000_000_000_000_4e-300,
        -2.000_000_000_000_000_4e-300,
        40.000_000_000_000_014,
        20.000_000_000_000_007,
    );
    let be = Extent2d::from_bounds(0.0, v0, 1.0, 0.500_000_000_000_000_8);
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let acc = Accuracy::new(Length::from_mm(0.0)).unwrap_or_else(|| panic!("accuracy"));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap_or_else(|| panic!("resolution"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &side,
        &ae,
        &round,
        &be,
        [acc, acc],
        res,
        Length::from_mm(5e-6),
        &mut budget,
        &stop,
    )
}

/// The side meets the face only at the rim point `(36, 0, 20)`: no branch and no node, one
/// touch there; either way round the torus's seam.
#[test]
fn a_plane_tangent_to_a_torus_face_s_rim_circle_touches_it_at_one_point() {
    let at = Point3::new(36.0, 0.0, 20.0);
    for (seam, v0) in [
        (1.0, 0.249_999_999_999_984_15),
        (-1.0, 0.249_999_999_999_983_6),
    ] {
        let t = ask(seam, v0).unwrap_or_else(|e| panic!("seam {seam}: refused: {e:?}"));
        assert!(
            t.branches.is_empty() && t.nodes.is_empty(),
            "seam {seam}: {t:?}"
        );
        let [touch] = &t.touches[..] else {
            panic!("seam {seam}: {t:?}")
        };
        assert!(touch.point.distance(at) <= 1e-5, "seam {seam}: {touch:?}");
    }
}
