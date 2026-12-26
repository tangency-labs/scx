// Written for solidcorex. Apache-2.0.
//! Sheets stitched onto the edges a solid's faces already share (row PF6547): the pin's
//! `solidcore-ops/src/stitch.rs` tests of its second pass (`close_onto_shared_edges`,
//! `remove_faces`), and the cases where the sheets close nothing or may not close.
//!
//! | the pin's test | here |
//! |---|---|
//! | `a_cap_on_a_cube_s_top_edges_closes_into_one_box` | [`a_cap_on_a_cubes_top_edges_closes_into_one_box`] |
//! | `a_partition_the_body_came_with_survives_the_stitch` | [`a_partition_the_body_came_with_survives_the_stitch`] |
//! | `a_lid_on_a_pocket_s_rim_fills_the_pocket` | [`a_lid_on_a_pockets_rim_fills_the_pocket`] |
//! | `edges_of_three_faces_the_body_came_with_do_not_refuse_the_stitch` | `scx-stitch` `tests/sew.rs` `a_cap_beside_a_partition_leaves_it` |
//! | `a_material_side_lost_is_an_opened_solid_whatever_the_counts` | not ported: a join never opens a solid here, a sheet in its material is `RegionsMeet` |

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, Entity, Operand, RegionId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{
    NestingPending, SolidFault, StitchError, StitchRefusal, StitchUnsupported, Stitched, Want,
    stitch, stitch_within,
};

fn doc() -> Document {
    Document::default()
}

/// Where a case stands: its origin and axes.
#[derive(Clone, Copy)]
struct At {
    o: Vec3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl At {
    fn new(o: [f64; 3], z: Vec3, x: Vec3) -> Self {
        let f = Frame::new(Point3::from_array(o), z, x).unwrap();
        Self {
            o: Vec3::new(o[0], o[1], o[2]),
            x: f.x().into(),
            y: f.y().into(),
            z: f.z().into(),
        }
    }

    /// The case as it is written, at an angle, and at an angle 1000 mm out.
    fn all() -> [Self; 3] {
        let (z, x) = (Vec3::new(0.3, -0.5, 0.8), Vec3::new(0.7, 0.6, 0.1));
        [
            Self::new([0.0; 3], Vec3::Z, Vec3::X),
            Self::new([0.0; 3], z, x),
            Self::new([600.0, -640.0, 480.0], z, x),
        ]
    }

    fn dir(&self, d: [f64; 3]) -> Vec3 {
        self.x * d[0] + self.y * d[1] + self.z * d[2]
    }

    fn frame(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let p = self.o + self.dir(o);
        Frame::new(Point3::new(p.x, p.y, p.z), self.dir(z), self.dir(x)).unwrap()
    }

    fn block(&self, lo: [f64; 3], size: [f64; 3]) -> Brep {
        let f = self.frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::block(
            &f,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    }

    /// The rectangle from `o`, `du` along `u` and `dv` along `v`, a sheet.
    fn rect(&self, o: [f64; 3], (u, du): ([f64; 3], f64), (v, dv): ([f64; 3], f64)) -> Brep {
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let c = [[0.0, 0.0], [du, 0.0], [du, dv], [0.0, dv]].map(Point2::from);
        let ring = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        let r = Region::new(ring, vec![], doc().resolution()).unwrap();
        scx_make::sheet(&[r], &self.frame(o, n, u), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    }

    /// The four walls and the top of the box from `lo` of `size`, five sheets, open below.
    fn hood(&self, lo: [f64; 3], size: [f64; 3]) -> Vec<Brep> {
        let (x, y, up) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let ([a, b, c], [dx, dy, dz]) = (lo, size);
        vec![
            self.rect([a, b, c], (x, dx), (up, dz)),
            self.rect([a, b + dy, c], (x, dx), (up, dz)),
            self.rect([a, b, c], (y, dy), (up, dz)),
            self.rect([a + dx, b, c], (y, dy), (up, dz)),
            self.rect([a, b, c + dz], (x, dx), (y, dy)),
        ]
    }

    /// The hood of `[0, 10]^2 x [z, z + 5]`.
    fn cap(&self, z: f64) -> Vec<Brep> {
        self.hood([0.0, 0.0, z], [10.0, 10.0, 5.0])
    }

    fn cube(&self) -> Brep {
        self.block([0.0; 3], [10.0; 3])
    }
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn sewn(sheets: &[&Brep], want: Want) -> Result<Stitched, StitchError> {
    stitch(sheets, want, &mut PlainCx::new().cx(&doc()))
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

/// `b` checks (Full) as a solid with nothing found, of volume `want` and these faces, edges and
/// vertices.
#[track_caller]
fn is_solid(b: &Brep, want: f64, counts: [usize; 3]) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
    let v = vol(b);
    assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        counts
    );
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn refs<'a>(solid: &'a Brep, sheets: &'a [Brep]) -> Vec<&'a Brep> {
    core::iter::once(solid).chain(sheets).collect()
}

/// The pin's cap: its rim lies on the cube's top edges, the space under it closes, and the
/// cube's top goes: a 10 x 10 x 15 box, its walls in two faces each. In either order, at an
/// angle and far out, under both proofs.
#[test]
fn a_cap_on_a_cubes_top_edges_closes_into_one_box() {
    for at in At::all() {
        let (cube, cap) = (at.cube(), at.cap(10.0));
        let first = refs(&cube, &cap);
        let mut last = first.clone();
        last.reverse();
        for sheets in [&first, &last] {
            for want in [Want::Solid, Want::Closed] {
                let s = sewn(sheets, want).unwrap();
                is_solid(&s.done.body, 1500.0, [10, 20, 12]);
                assert_eq!(solids(&s.done.body), 1);
                assert_eq!(s.report.inside.len(), 1);
            }
        }
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let s = stitch(&first, Want::Solid, &mut cx).unwrap();
        is_solid(&s.done.body, 1500.0, [10, 20, 12]);
    }
}

/// The pin's inner cube: `[3, 7]^3` a second solid inside the first, its six faces between the
/// two. The cap goes on, the top goes, the six stay.
#[test]
fn a_partition_the_body_came_with_survives_the_stitch() {
    let at = At::all()[0];
    let hollow = cut(&at.cube(), &at.block([3.0; 3], [4.0; 3]));
    let hole = hollow
        .regions()
        .find(|r| !r.is_outside() && !r.is_solid())
        .unwrap()
        .id();
    let mut d = hollow.edit();
    d.region_mut(hole).unwrap().solid = true;
    let two = d.finish(&doc()).unwrap().0;
    let cap = at.cap(10.0);
    let b = sewn(&refs(&two, &cap), Want::Solid).unwrap().done.body;
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        [16, 32, 20]
    );
    assert!((vol(&b) - 1500.0).abs() < 1e-6, "{}", vol(&b));
    assert_eq!(solids(&b), 2);
    // the inner cube's faces have material on both sides, which the check names for each of
    // their two shells, before the stitch and after it; nothing else is found
    for b in [&two, &b] {
        let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(found.undecided.is_empty(), "{found:?}");
        assert_eq!(found.list.len(), 2, "{found:?}");
        assert!(
            found
                .list
                .iter()
                .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
            "{found:?}"
        );
    }
}

/// The pin's lid on a blind pocket's rim (the cube less `[3, 7]^2 x [5, 10]`, 920): the pocket
/// becomes material, its walls and floor go with their edges and vertices, the lid is part of
/// the top: 1000.
#[test]
fn a_lid_on_a_pockets_rim_fills_the_pocket() {
    for at in At::all() {
        let holed = cut(&at.cube(), &at.block([3.0, 3.0, 5.0], [4.0, 4.0, 6.0]));
        let lid = at.rect(
            [3.0, 3.0, 10.0],
            ([1.0, 0.0, 0.0], 4.0),
            ([0.0, 1.0, 0.0], 4.0),
        );
        for sheets in [[&holed, &lid], [&lid, &holed]] {
            let s = sewn(&sheets, Want::Solid).unwrap();
            is_solid(&s.done.body, 1000.0, [7, 16, 12]);
            assert_eq!(s.report.inside.len(), 5);
        }
    }
}

/// A lid on each end of a square hole through the cube: the hole's walls go, and the solid's
/// two rims are filled: 1000, no edge left inside.
#[test]
fn lids_on_both_ends_of_a_hole_fill_it() {
    let at = At::all()[1];
    let holed = cut(&at.cube(), &at.block([3.0, 3.0, -1.0], [4.0, 4.0, 12.0]));
    let lid = |z| {
        at.rect(
            [3.0, 3.0, z],
            ([1.0, 0.0, 0.0], 4.0),
            ([0.0, 1.0, 0.0], 4.0),
        )
    };
    let lids = [lid(0.0), lid(10.0)];
    let b = sewn(&refs(&holed, &lids), Want::Solid).unwrap().done.body;
    is_solid(&b, 1000.0, [8, 20, 16]);
    // one lid closes nothing: the hole stays open at its other end
    let one = sewn(&[&holed, &lids[0]], Want::Closed).unwrap();
    assert!(one.report.inside.is_empty());
    assert!((vol(&one.done.body) - 840.0).abs() < 1e-9 * 840.0);
}

/// A ramp up a step: its foot on the low top's far edge, its head on the step's edge, a side
/// sheet at each end. The step's riser and the low top both go, the edge between them too.
/// At 22 degrees, and at half a degree, where the ramp stays close to the step's side from the corner.
#[test]
fn a_ramp_up_a_step_takes_the_riser_and_the_tread() {
    let at = At::all()[0];
    for h in [2.0f64, 0.05] {
        ramp_up(&at, h);
    }
}

/// The ramp up a step of `h`.
fn ramp_up(at: &At, h: f64) {
    let halves = [
        at.block([0.0; 3], [5.0, 10.0, 10.0]),
        at.block([5.0, 0.0, 0.0], [5.0, 10.0, 10.0 - h]),
    ];
    let step = boolean(
        &halves[0],
        &halves[1],
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    // a roof from the high edge at x = 5, z = 10 down to the low far edge, with its two sides
    let w = 5.0f64;
    let slope = (h * h + w * w).sqrt();
    let roof = at.rect(
        [5.0, 0.0, 10.0],
        ([w / slope, 0.0, -h / slope], slope),
        ([0.0, 1.0, 0.0], 10.0),
    );
    let side = |y: f64| {
        let ring = [[0.0, 0.0], [w, 0.0], [0.0, h]].map(Point2::from);
        let ring = (0..3)
            .map(|i| Segment::line(ring[i], ring[(i + 1) % 3]))
            .collect();
        let r = Region::new(ring, vec![], doc().resolution()).unwrap();
        let f = at.frame([5.0, y, 10.0 - h], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let sheets = [roof, side(0.0), side(10.0)];
    let s = sewn(&refs(&step, &sheets), Want::Solid).unwrap();
    // the step's wall and its low top go: 500, the low half and the wedge
    assert_eq!(s.report.inside.len(), 2);
    let b = &s.done.body;
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean() && found.class == Class::Solid, "{found:?}");
    let want = 500.0 + 50.0 * (10.0 - h) + 25.0 * h;
    assert!((vol(b) - want).abs() < 1e-7, "{} vs {want}", vol(b));
}

/// The cap's front wall in two sheets, each edge on part of the cube's: the cube's edge is cut
/// where they meet, and the space closes. With one of the two missing it does not.
#[test]
fn sheets_on_part_of_an_edge_each_close_it_together() {
    let at = At::all()[1];
    let cube = at.cube();
    let mut cap = at.cap(10.0);
    cap.remove(0);
    let part = |x0: f64, w: f64| {
        at.rect(
            [x0, 0.0, 10.0],
            ([1.0, 0.0, 0.0], w),
            ([0.0, 0.0, 1.0], 5.0),
        )
    };
    cap.push(part(0.0, 4.0));
    let open = sewn(&refs(&cube, &cap), Want::Closed).unwrap();
    assert!(open.report.inside.is_empty());
    assert!((vol(&open.done.body) - 1000.0).abs() < 1e-7);
    refused_open(&sewn(&refs(&cube, &cap), Want::Solid));
    cap.push(part(4.0, 6.0));
    let s = sewn(&refs(&cube, &cap), Want::Solid).unwrap();
    is_solid(&s.done.body, 1500.0, [11, 23, 14]);
}

#[track_caller]
fn refused_open(got: &Result<Stitched, StitchError>) {
    assert!(
        matches!(
            got,
            Err(StitchError::Refused(StitchRefusal::NotSolid {
                at: Entity::Edge(_),
                why: SolidFault::Open,
                ..
            }))
        ),
        "{got:?}"
    );
}

/// A sheet that closes nothing: a flap past the end of an edge it lies along in part, and the
/// cap without its top. Refused by the edge left open for a solid, else left joined beside the
/// cube, which keeps its volume and its six faces.
#[test]
fn a_sheet_that_closes_nothing_is_refused_and_leaves_the_solid() {
    let at = At::all()[0];
    let cube = at.cube();
    let flap = vec![at.rect(
        [10.0, 5.0, 10.0],
        ([0.0, 1.0, 0.0], 10.0),
        ([1.0, 0.0, 0.0], 3.0),
    )];
    let mut walls = at.cap(10.0);
    walls.pop();
    for sheets in [flap, walls] {
        refused_open(&sewn(&refs(&cube, &sheets), Want::Solid));
        let s = sewn(&refs(&cube, &sheets), Want::Closed).unwrap();
        let b = &s.done.body;
        assert_eq!(b.faces().len(), 6 + sheets.len());
        assert_eq!(solids(b), 1);
        assert!((vol(b) - 1000.0).abs() < 1e-7);
        assert!(s.report.inside.is_empty());
    }
    // a solid and no sheet to join to it
    assert!(matches!(
        sewn(&[&cube], Want::Solid),
        Err(StitchError::Unsupported(
            StitchUnsupported::SolidOperand { .. }
        ))
    ));
}

/// The cap stands 1e-4 off the cube: beyond coincidence, so it is left open; within a gap that
/// holds it, it closes; within one that does not, it is left open again. Nothing is padded.
#[test]
fn a_cap_off_the_cube_closes_only_within_a_gap_that_holds_it() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0 + 1e-4));
    let sheets = refs(&cube, &cap);
    refused_open(&sewn(&sheets, Want::Solid));
    let within = |gap: f64, want| {
        stitch_within(
            &sheets,
            Length::from_mm(gap),
            want,
            &mut PlainCx::new().cx(&doc()),
        )
    };
    refused_open(&within(0.99e-4, Want::Solid));
    let b = within(1.01e-4, Want::Solid).unwrap().done.body;
    assert_eq!((b.faces().len(), solids(&b)), (10, 1));
    // the rim is moved by up to the gap: at most the gap over the top's 100
    assert!((vol(&b) - 1500.01).abs() < 0.0101, "{}", vol(&b));
    let left = within(0.99e-4, Want::Closed).unwrap();
    assert!((vol(&left.done.body) - 1000.0).abs() < 1e-7);
}

/// A small cube stands free in the space the cap closes: made material, the space would bury
/// it, so the solid is refused by name, and the cap is left joined beside the cube otherwise.
/// Outside the cap the small cube is a solid of its own.
#[test]
fn a_body_in_the_closed_space_is_not_buried() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let small = at.block([4.0, 4.0, 12.0], [1.0; 3]);
    let mut sheets = refs(&cube, &cap);
    sheets.push(&small);
    let got = sewn(&sheets, Want::Solid);
    assert!(
        matches!(
            got,
            Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                why: NestingPending::Buried,
                ..
            }))
        ),
        "{got:?}"
    );
    let left = sewn(&sheets, Want::Closed).unwrap();
    assert!(left.report.inside.is_empty());
    assert!((vol(&left.done.body) - 1001.0).abs() < 1e-7);
    let beside = at.block([20.0, 4.0, 12.0], [1.0; 3]);
    sheets.pop();
    sheets.push(&beside);
    let b = sewn(&sheets, Want::Solid).unwrap().done.body;
    is_solid(&b, 1501.0, [16, 32, 20]);
    assert_eq!(solids(&b), 2);
}

#[track_caller]
fn refused_buried(got: &Result<Stitched, StitchError>) {
    assert!(
        matches!(
            got,
            Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                why: NestingPending::Buried,
                ..
            }))
        ),
        "{got:?}"
    );
}

/// The small cube has a hood of its own, so there are two spaces to fill. One in the other, the
/// outer would bury the inner's solid and count its material twice: refused for a solid, both
/// hoods left joined and unfilled otherwise. Apart, both fill: 1500 and 2.
#[test]
fn two_closed_spaces_fill_only_where_neither_holds_the_other() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    for (x, nested) in [(4.0, true), (20.0, false)] {
        let small = at.block([x, 4.0, 12.0], [1.0; 3]);
        let hood = at.hood([x, 4.0, 13.0], [1.0; 3]);
        let mut first = refs(&cube, &cap);
        first.extend(refs(&small, &hood));
        let mut inner_first = refs(&small, &hood);
        inner_first.extend(refs(&cube, &cap));
        let mut last = first.clone();
        last.reverse();
        for sheets in [&first, &inner_first, &last] {
            if nested {
                refused_buried(&sewn(sheets, Want::Solid));
                let s = sewn(sheets, Want::Closed).unwrap();
                assert!(s.report.inside.is_empty());
                assert_eq!(s.done.body.faces().len(), 22);
                assert!((vol(&s.done.body) - 1001.0).abs() < 1e-7);
                continue;
            }
            for want in [Want::Solid, Want::Closed] {
                let s = sewn(sheets, want).unwrap();
                is_solid(&s.done.body, 1502.0, [20, 40, 24]);
                assert_eq!(solids(&s.done.body), 2);
                assert_eq!(s.report.inside.len(), 2);
            }
        }
    }
}

/// A cylinder of radius and height 1 in the space, `g` off its wall at `x = 0`, its axes turned
/// so that its box is loose and reaches past the space's: it is in the space all the same.
/// Beside the far wall, where its box reaches into the space's, it is a solid of its own.
#[test]
fn a_cylinder_whose_box_reaches_past_the_space_is_not_buried() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let cylinder = |x: f64| {
        let f = at.frame([x, 5.0, 12.0], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]);
        let one = Length::from_mm(1.0);
        scx_make::cylinder(&f, one, one, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    for g in [0.2, 0.01, 0.0005] {
        let inner = cylinder(1.0 + g);
        let mut sheets = refs(&cube, &cap);
        sheets.push(&inner);
        for _ in 0..2 {
            sheets.reverse();
            refused_buried(&sewn(&sheets, Want::Solid));
            let left = sewn(&sheets, Want::Closed).unwrap();
            assert!(left.report.inside.is_empty());
            let want = 1000.0 + core::f64::consts::PI;
            assert!((vol(&left.done.body) - want).abs() < 1e-7);
        }
        let beside = cylinder(11.0 + g);
        let mut sheets = refs(&cube, &cap);
        sheets.push(&beside);
        let b = sewn(&sheets, Want::Solid).unwrap().done.body;
        is_solid(&b, 1500.0 + core::f64::consts::PI, [13, 23, 14]);
        assert_eq!(solids(&b), 2);
    }
}

/// The same cylinder as a sheet in six sheets that close to a cube, no solid among them: its box
/// reaches past the cube's, and it is a cavity all the same, 1000 less pi.
#[test]
fn a_cylinder_sheet_whose_box_reaches_past_the_cube_is_a_cavity() {
    let at = At::all()[0];
    let mut six = at.hood([0.0; 3], [10.0; 3]);
    six.push(at.rect([0.0; 3], ([1.0, 0.0, 0.0], 10.0), ([0.0, 1.0, 0.0], 10.0)));
    for g in [3.0, 0.2, 0.01, 0.0005] {
        let f = at.frame([1.0 + g, 5.0, 5.0], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]);
        let one = Length::from_mm(1.0);
        let solid = scx_make::cylinder(&f, one, one, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let within = solid.regions().find(|r| r.is_solid()).unwrap().id();
        let mut d = solid.edit();
        d.region_mut(within).unwrap().solid = false;
        let sheet = d.finish(&doc()).unwrap().0;
        let mut sheets = refs(&sheet, &six);
        for _ in 0..2 {
            sheets.reverse();
            let b = sewn(&sheets, Want::Solid).unwrap().done.body;
            is_solid(&b, 1000.0 - core::f64::consts::PI, [9, 15, 10]);
            assert_eq!(solids(&b), 1);
        }
    }
}

/// Six sheets that close on their own beside the cube and its cap have no open edge, and no
/// material on either side: no part of a solid, so refused by a face of theirs. Otherwise the
/// cap's space fills and they are left the sheet they are. In the space, they are buried.
#[test]
fn a_closed_sheet_joined_to_no_solid_is_no_solid() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let shell = |x: f64| {
        let mut six = at.hood([x, 4.0, 13.0], [1.0; 3]);
        six.push(at.rect(
            [x, 4.0, 13.0],
            ([1.0, 0.0, 0.0], 1.0),
            ([0.0, 1.0, 0.0], 1.0),
        ));
        six
    };
    let six = shell(20.0);
    let mut sheets = refs(&cube, &cap);
    sheets.extend(&six);
    for _ in 0..2 {
        sheets.reverse();
        let got = sewn(&sheets, Want::Solid);
        assert!(
            matches!(
                got,
                Err(StitchError::Refused(StitchRefusal::NotSolid {
                    at: Entity::Face(_),
                    why: SolidFault::Sheet,
                    ..
                }))
            ),
            "{got:?}"
        );
        let s = sewn(&sheets, Want::Closed).unwrap();
        assert_eq!(s.report.inside.len(), 1);
        assert_eq!(s.done.body.faces().len(), 16);
        assert_eq!(solids(&s.done.body), 1);
        assert!((vol(&s.done.body) - 1500.0).abs() < 1e-7);
    }
    let six = shell(4.0);
    let mut sheets = refs(&cube, &cap);
    sheets.extend(&six);
    refused_buried(&sewn(&sheets, Want::Solid));
}

/// A flange on the cap's rim: two sheets' edges lie on one edge of the cube, so neither is
/// joined, and nothing is filled.
#[test]
fn a_sheet_that_runs_on_from_the_closed_space_is_refused() {
    let at = At::all()[0];
    let cube = at.cube();
    let mut cap = at.cap(10.0);
    cap.push(at.rect(
        [10.0, 0.0, 10.0],
        ([0.0, 1.0, 0.0], 10.0),
        ([1.0, 0.0, 0.0], 3.0),
    ));
    // two sheets' edges on one edge of the cube: neither is chosen
    let got = sewn(&refs(&cube, &cap), Want::Solid);
    assert!(got.is_err(), "{:?}", got.map(|s| s.report));
    let left = sewn(&refs(&cube, &cap), Want::Closed).unwrap();
    assert!(left.report.inside.is_empty());
    assert!((vol(&left.done.body) - 1000.0).abs() < 1e-7);
}

/// The cap's wall at `x = 10` and a second sheet from its foot, one sheet of two faces before
/// the cube is there, so their one edge joins the cube's. Outside, the second sheet is a flange
/// that would leave the edge three faces, two of them the solid's own: refused as the pin
/// refuses it. Inside, it is a fin that would stand in the material: refused by its open edge.
/// Otherwise the cap is left joined beside the cube.
#[test]
fn a_second_sheet_from_the_rim_is_refused_outside_and_inside_the_space() {
    let at = At::all()[0];
    let cube = at.cube();
    let r = core::f64::consts::FRAC_1_SQRT_2;
    for (along, why) in [
        ([1.0, 0.0, 0.0], SolidFault::Spine),
        ([-r, 0.0, r], SolidFault::Open),
    ] {
        let second = at.rect([10.0, 0.0, 10.0], ([0.0, 1.0, 0.0], 10.0), (along, 3.0));
        let mut cap = at.cap(10.0);
        let wall = cap.remove(3);
        cap.push(sewn(&[&wall, &second], Want::Sheets).unwrap().done.body);
        let got = sewn(&refs(&cube, &cap), Want::Solid);
        assert!(
            matches!(
                got,
                Err(StitchError::Refused(StitchRefusal::NotSolid { why: w, .. })) if w == why
            ),
            "{why:?}: {got:?}"
        );
        let left = sewn(&refs(&cube, &cap), Want::Closed).unwrap();
        assert!(left.report.inside.is_empty());
        assert_eq!(left.done.body.faces().len(), 12);
        assert!((vol(&left.done.body) - 1000.0).abs() < 1e-7);
        // with a free body to place against the space, which the fin does not bound
        let free = at.block([2.0, 4.0, 11.0], [1.0; 3]);
        let mut sheets = refs(&cube, &cap);
        sheets.push(&free);
        refused_buried(&sewn(&sheets, Want::Solid));
    }
}

fn recorded(mm: f64) -> std::sync::Arc<Recorded> {
    std::sync::Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// `cube` with a lone vertex or a wire of its own beside it.
fn with_loose(cube: &Brep, add: impl FnOnce(&mut Draft, &mut ShellRecord)) -> Brep {
    let mut d = cube.edit();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    add(&mut d, &mut shell);
    d.add_shell(shell).unwrap();
    d.finish(&doc()).unwrap().0
}

impl At {
    fn point(&self, p: [f64; 3]) -> Point3 {
        let p = self.o + self.dir(p);
        Point3::new(p.x, p.y, p.z)
    }

    fn with_vertex(&self, p: [f64; 3], accuracy: Option<f64>) -> Brep {
        with_loose(&self.cube(), |d, shell| {
            let mut v = VertexRecord::new(self.point(p));
            v.accuracy = accuracy.map(recorded);
            shell.lone_vertices.push(d.add_vertex(v).unwrap());
        })
    }

    /// A straight wire from `a` to `b`.
    fn with_wire(&self, a: [f64; 3], b: [f64; 3]) -> Brep {
        let (a, b) = (self.point(a), self.point(b));
        self.with_curve(
            Curve::Line(Line::through(a, b).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
            [a, b],
        )
    }

    /// Half a circle of radius `r` about `c`, in the plane across y, from `-x` over the top to
    /// `+x`.
    fn with_arc(&self, c: [f64; 3], r: f64) -> Brep {
        let f = self.frame(c, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let ends = [[c[0] + r, c[1], c[2]], [c[0] - r, c[1], c[2]]].map(|p| self.point(p));
        self.with_curve(
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap()),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            ends,
        )
    }

    fn with_curve(&self, curve: Curve, interval: Extent1d, ends: [Point3; 2]) -> Brep {
        with_loose(&self.cube(), |d, shell| {
            let ends = ends.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
            let e = d
                .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap();
            shell.wires.push(e);
        })
    }
}

/// `solid` has a loose piece: with the cap of `at` it is no solid; joined, its space fills only
/// where the piece is `clear` of it, and the piece stays in the outside either way.
#[track_caller]
fn loose_beside_the_cap(at: &At, solid: &Brep, clear: bool) {
    let cap = at.cap(10.0);
    let mut sheets = refs(solid, &cap);
    for _ in 0..2 {
        sheets.reverse();
        let got = sewn(&sheets, Want::Solid);
        assert!(
            matches!(
                got,
                Err(StitchError::Refused(StitchRefusal::NotSolid {
                    why: SolidFault::Wire | SolidFault::LoneVertex,
                    ..
                }))
            ),
            "{got:?}"
        );
        let s = sewn(&sheets, Want::Closed).unwrap();
        let b = &s.done.body;
        assert_eq!(s.report.inside.len(), usize::from(clear));
        assert_eq!(b.faces().len(), if clear { 10 } else { 11 });
        let want = if clear { 1500.0 } else { 1000.0 };
        assert!((vol(b) - want).abs() < 1e-9 * want, "{} vs {want}", vol(b));
        let loose: Vec<RegionId> = b
            .shells()
            .map(scx_brep::Shell::record)
            .filter(|r| !r.lone_vertices.is_empty() || !r.wires.is_empty())
            .map(|r| r.region)
            .collect();
        assert_eq!(loose, [RegionId::OUTSIDE]);
    }
}

/// A lone vertex of the outside in the space the cap closes would stand in the material while
/// its region says outside (t2's probe), so the space stays unfilled; one on its wall too.
/// Beside the space, over it, and past a wall's plane, it fills.
#[test]
fn a_lone_vertex_in_the_closed_space_leaves_it_unfilled() {
    for at in At::all() {
        for (p, clear) in [
            ([4.0, 4.0, 12.0], false),
            ([0.01, 9.99, 14.99], false),
            ([10.0, 4.0, 12.0], false),
            ([10.01, 4.0, 12.0], true),
            ([4.0, 4.0, 15.01], true),
            ([20.0, 4.0, 12.0], true),
        ] {
            loose_beside_the_cap(&at, &at.with_vertex(p, None), clear);
        }
    }
}

/// A point 0.01 outside the wall, known to 0.1, may be in the space: it is no proof that it is
/// not. Known to 0.001 it is.
#[test]
fn a_lone_vertex_known_too_loosely_to_be_outside_leaves_the_space_unfilled() {
    for at in At::all() {
        for (accuracy, clear) in [(0.1, false), (0.001, true)] {
            let solid = at.with_vertex([10.01, 4.0, 12.0], Some(accuracy));
            loose_beside_the_cap(&at, &solid, clear);
        }
    }
}

/// A wire in the space, straight or an arc, leaves it unfilled; so does one that ends on a wall.
#[test]
fn a_wire_in_the_closed_space_leaves_it_unfilled() {
    for at in At::all() {
        let inside = at.with_wire([4.0, 4.0, 12.0], [6.0, 5.0, 13.0]);
        loose_beside_the_cap(&at, &inside, false);
        loose_beside_the_cap(&at, &at.with_arc([5.0, 5.0, 11.0], 3.0), false);
        let on = at.with_wire([10.0, 4.0, 12.0], [15.0, 4.0, 12.0]);
        loose_beside_the_cap(&at, &on, false);
    }
}

/// A wire with both ends outside runs through the space, by two walls: its ends prove nothing
/// of its middle. Straight, and an arc whose feet stand beside the walls.
#[test]
fn a_wire_across_the_closed_space_leaves_it_unfilled() {
    for at in At::all() {
        let line = at.with_wire([-5.0, 4.0, 12.0], [15.0, 6.0, 13.0]);
        loose_beside_the_cap(&at, &line, false);
        loose_beside_the_cap(&at, &at.with_arc([5.0, 5.0, 8.5], 5.5), false);
    }
}

/// Wires beside the space: 0.01 along a wall and over the top, past a corner where the boxes
/// meet, far off, and arcs over it, one round both its top corners. It fills.
#[test]
fn a_wire_clear_of_the_closed_space_lets_it_fill() {
    for at in At::all() {
        for (a, b) in [
            ([-5.0, -0.01, 12.0], [15.0, -0.01, 12.0]),
            ([-5.0, 4.0, 15.01], [15.0, 6.0, 15.01]),
            ([9.0, -2.0, 12.0], [12.0, 1.5, 12.0]),
            ([20.0, 4.0, 12.0], [22.0, 4.0, 12.0]),
        ] {
            loose_beside_the_cap(&at, &at.with_wire(a, b), true);
        }
        loose_beside_the_cap(&at, &at.with_arc([5.0, 5.0, 17.0], 3.0), true);
        loose_beside_the_cap(&at, &at.with_arc([5.0, 5.0, 10.5], 7.0), true);
    }
}

/// A wire's vertices have records of their own, and may stand off its curve's ends. This one
/// runs up to 0.01 off the wall. Its last vertex there, known to 0.1, may be in the space, and
/// so may one 0.01 past the wall, which the curve's box does not reach; known to 0.001 it is
/// outside. The same with the wire turned round.
#[test]
fn a_wires_end_known_too_loosely_to_be_outside_leaves_the_space_unfilled() {
    for at in At::all() {
        let (far, near) = ([12.0, 4.0, 12.0], [10.01, 4.0, 12.0]);
        for (vertex, accuracy, clear) in [
            ([9.99, 4.0, 12.0], 0.1, false),
            (near, 0.1, false),
            (near, 0.001, true),
        ] {
            for turned in [false, true] {
                let curve = if turned { [near, far] } else { [far, near] };
                let [a, b] = curve.map(|p| at.point(p));
                let solid = with_loose(&at.cube(), |d, shell| {
                    let mut last = VertexRecord::new(at.point(vertex));
                    last.accuracy = Some(recorded(accuracy));
                    let last = d.add_vertex(last).unwrap();
                    let first = d.add_vertex(VertexRecord::new(at.point(far))).unwrap();
                    let shape = EdgeShape::Curve {
                        curve: Curve::Line(Line::through(a, b).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    };
                    let ends = if turned { [last, first] } else { [first, last] };
                    shell
                        .wires
                        .push(d.add_edge(EdgeGeom::new(shape, ends)).unwrap());
                });
                loose_beside_the_cap(&at, &solid, clear);
            }
        }
    }
}

/// `free` beside the cube and its cap: the space fills only where `free` is `clear` of it, and
/// is refused by a face of `free` otherwise.
#[track_caller]
fn free_beside_the_cap(at: &At, free: &Brep, solid: bool, clear: bool) {
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let own = if solid { vol(free) } else { 0.0 };
    let mut sheets = refs(&cube, &cap);
    sheets.push(free);
    for _ in 0..2 {
        sheets.reverse();
        let s = sewn(&sheets, Want::Closed).unwrap();
        assert_eq!(s.report.inside.len(), usize::from(clear));
        let want = own + if clear { 1500.0 } else { 1000.0 };
        let got = vol(&s.done.body);
        assert!((got - want).abs() < 1e-9 * want, "{got} vs {want}");
        // a free sheet is no part of a solid, wherever it lies
        if !solid {
            continue;
        }
        let got = sewn(&sheets, Want::Solid);
        if clear {
            assert_eq!(solids(&got.unwrap().done.body), 2);
            continue;
        }
        let Err(StitchError::Unsupported(StitchUnsupported::Nesting {
            operand,
            why: NestingPending::Touching,
            ..
        })) = got
        else {
            panic!("{got:?}")
        };
        assert!(core::ptr::eq(sheets[operand.index()], free));
    }
}

/// A free sheet runs through the space by two walls, every corner outside (t2's probe): no
/// corner says that its middle is in the material (row PF7604). Beside a wall, over the top and
/// round a corner it is clear.
#[test]
fn a_free_sheet_through_the_closed_space_leaves_it_unfilled() {
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    for at in At::all() {
        for (free, clear) in [
            (at.rect([-1.0, 3.0, 12.0], (x, 12.0), (y, 3.0)), false),
            (at.rect([-1.0, 3.0, 15.01], (x, 12.0), (y, 3.0)), true),
            (at.rect([-1.0, -0.01, 11.0], (x, 12.0), (z, 3.0)), true),
            // laid on the wall it may touch, it is not proved clear
            (at.rect([10.0, 3.0, 11.0], (y, 3.0), (z, 3.0)), false),
        ] {
            free_beside_the_cap(&at, &free, false, clear);
        }
    }
}

/// The same of a solid: a bar and a rod through the space, with no corner in it, and both
/// beside it, the rod's box reaching into the space's where the axes are turned.
#[test]
fn a_free_solid_through_the_closed_space_leaves_it_unfilled() {
    for at in At::all() {
        let rod = |y: f64| {
            let f = at.frame([-1.0, y, 12.0], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]);
            let (r, h) = (Length::from_mm(1.0), Length::from_mm(12.0));
            scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body
        };
        let bar = |y: f64| at.block([-1.0, y, 12.0], [12.0, 1.0, 1.0]);
        for (free, clear) in [
            (bar(4.0), false),
            (bar(-1.01), true),
            (rod(4.0), false),
            (rod(-1.01), true),
        ] {
            free_beside_the_cap(&at, &free, true, clear);
        }
    }
}

/// A free sheet stands 0.5 outside the space's wall. With one corner known only to 1.2 the
/// sheet may reach into the space, so it stays unfilled, as beside a lone vertex or a wire's
/// end known no better; known to 0.01 it fills.
#[test]
fn a_free_sheet_with_a_corner_known_too_loosely_leaves_the_space_unfilled() {
    for at in At::all() {
        let b = at.rect(
            [10.5, 3.0, 11.0],
            ([0.0, 1.0, 0.0], 3.0),
            ([0.0, 0.0, 1.0], 3.0),
        );
        for (accuracy, clear) in [(1.2, false), (0.01, true)] {
            let mut d = b.edit();
            let v = b.vertices().next().unwrap().id();
            d.vertex_mut(v).unwrap().accuracy = Some(recorded(accuracy));
            let free = d.finish(&doc()).unwrap().0;
            free_beside_the_cap(&at, &free, false, clear);
        }
    }
}

/// Sheets alone: a closed cube of 3 stands 0.5 in from the wall of a closed cube of 10. Its
/// first corner, known to 1.2, is no witness of where it lies; the next one says it is a cavity.
#[test]
fn a_corner_known_too_loosely_is_no_witness_for_its_sheet() {
    let at = At::all()[1];
    let mut six = at.hood([0.0; 3], [10.0; 3]);
    six.push(at.rect([0.0; 3], ([1.0, 0.0, 0.0], 10.0), ([0.0, 1.0, 0.0], 10.0)));
    let small = at.block([0.5, 3.5, 3.5], [3.0; 3]);
    let within = small.regions().find(|r| r.is_solid()).unwrap().id();
    let first = small.vertices().next().unwrap().id();
    let mut d = small.edit();
    d.region_mut(within).unwrap().solid = false;
    d.vertex_mut(first).unwrap().accuracy = Some(recorded(1.2));
    let sheet = d.finish(&doc()).unwrap().0;
    let mut sheets = refs(&sheet, &six);
    for _ in 0..2 {
        sheets.reverse();
        let b = sewn(&sheets, Want::Solid).unwrap().done.body;
        assert!((vol(&b) - 973.0).abs() < 1e-7);
        assert_eq!(solids(&b), 1);
    }
}

/// The block from `lo` of `size` as a sheet closed on itself, no material in it, with a lone
/// vertex at `p` on a shell of its own in that void.
fn void_box(at: &At, lo: [f64; 3], size: [f64; 3], p: [f64; 3]) -> Brep {
    let b = at.block(lo, size);
    let within = b.regions().find(|r| r.is_solid()).unwrap().id();
    let mut d = b.edit();
    d.region_mut(within).unwrap().solid = false;
    let v = d.add_vertex(VertexRecord::new(at.point(p))).unwrap();
    let mut shell = ShellRecord::new(within);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    d.finish(&doc()).unwrap().0
}

/// The region of the one lone vertex of `b`, the vertex, and how many faces have that region on
/// one side and the outside on the other.
fn lone_owner(b: &Brep) -> (RegionId, VertexId, usize) {
    let lone: Vec<_> = b
        .shells()
        .map(scx_brep::Shell::record)
        .flat_map(|r| r.lone_vertices.iter().map(|&v| (r.region, v)))
        .collect();
    let [(region, v)] = lone[..] else {
        panic!("{lone:?}")
    };
    let walls = b.faces().filter(|f| {
        let mut sides = f
            .record()
            .sides
            .map(|s| b.shell(s).unwrap().record().region);
        sides.sort_unstable();
        sides == [RegionId::OUTSIDE, region]
    });
    (region, v, walls.count())
}

/// A closed box sheet, a lone vertex on a shell of its own in its void, beside or about the cube
/// and its cap (t2's body). The box is joined to nothing, so whatever the space does the box
/// parts its void from the outside and the vertex is the void's. Beside the cube, or about it
/// with the vertex clear of the space, the space fills; with the vertex in the space or on its
/// wall it does not, though the vertex's region is not the outside.
#[test]
fn a_vertex_in_another_void_keeps_its_region_and_the_space_from_filling_over_it() {
    let about = ([-20.0; 3], [50.0; 3]);
    for at in At::all() {
        for ((lo, size), p, clear) in [
            (([100.0; 3], [10.0; 3]), [104.0, 104.0, 104.0], true),
            (about, [4.0, 4.0, 12.0], false),
            (about, [10.0, 4.0, 12.0], false),
            (about, [10.01, 4.0, 12.0], true),
            (about, [4.0, 4.0, 20.0], true),
        ] {
            let free = void_box(&at, lo, size, p);
            assert_eq!(lone_owner(&free).2, 6);
            let (cube, cap) = (at.cube(), at.cap(10.0));
            let mut sheets = refs(&cube, &cap);
            sheets.push(&free);
            for _ in 0..2 {
                sheets.reverse();
                let s = sewn(&sheets, Want::Closed).unwrap();
                let b = &s.done.body;
                assert_eq!(s.report.inside.len(), usize::from(clear), "{p:?}");
                let want = if clear { 1500.0 } else { 1000.0 };
                assert!((vol(b) - want).abs() < 1e-9 * want, "{} vs {want}", vol(b));
                let (region, v, walls) = lone_owner(b);
                assert_ne!(region, RegionId::OUTSIDE);
                assert!(!b.region(region).unwrap().is_solid());
                assert_eq!(walls, 6);
                assert_eq!(b.regions().count(), 3);
                let off = b.vertex(v).unwrap().point() - at.point(p);
                assert!(off.length() < 1e-9);
            }
        }
    }
}

/// Faces that look into no part of the outside are looked for too: the wall of a hollow block's
/// cavity about the cube, through the space or clear of it.
#[test]
fn a_cavitys_wall_through_the_closed_space_leaves_it_unfilled() {
    for at in At::all() {
        let outer = at.block([-20.0; 3], [50.0; 3]);
        for (top, clear) in [(12.0, false), (15.01, true)] {
            let free = cut(&outer, &at.block([-5.0; 3], [20.0, 20.0, top + 5.0]));
            free_beside_the_cap(&at, &free, true, clear);
        }
    }
}

/// The sheet on the flat polygon through the points `c`.
fn polygon(at: &At, c: &[[f64; 3]]) -> Brep {
    let p: Vec<Point3> = c.iter().map(|&q| at.point(q)).collect();
    let n = (1..p.len() - 1).fold(Vec3::new(0.0, 0.0, 0.0), |s, i| {
        s + (p[i] - p[0]).cross(p[i + 1] - p[0])
    });
    let f = Frame::new(p[0], n, p[1] - p[0]).unwrap();
    let (x, y): (Vec3, Vec3) = (f.x().into(), f.y().into());
    let q: Vec<Point2> = p
        .iter()
        .map(|&q| Point2::new((q - p[0]).dot(x), (q - p[0]).dot(y)))
        .collect();
    let ring = (0..q.len())
        .map(|i| Segment::line(q[i], q[(i + 1) % q.len()]))
        .collect();
    let r = Region::new(ring, vec![], doc().resolution()).unwrap();
    scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Two hoods on the cube, sheets, and the volume they hold: one on its top, 2 high, up to
/// `[2, 12] x [2, 8]`, of `(10 * 10 + 10 * 6) / 2 * 2 = 160` (its width in `x` is 10 throughout);
/// one from its bottom, 5 down, round past `x = 17` and up to `z = 14`, back over the first to
/// `x = 5` with its lower side at `z = over`. No edge of one lies on the other's.
fn two_hoods(at: &At, over: f64) -> (Vec<Brep>, f64) {
    let foot = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let top = [[2.0, 2.0], [12.0, 2.0], [12.0, 8.0], [2.0, 8.0]];
    let up = |p: [f64; 2], z: f64| [p[0], p[1], z];
    let mut out: Vec<Brep> = (0..4)
        .map(|i| {
            let k = (i + 1) % 4;
            let wall = [
                up(foot[i], 10.0),
                up(foot[k], 10.0),
                up(top[k], 12.0),
                up(top[i], 12.0),
            ];
            polygon(at, &wall)
        })
        .collect();
    out.push(polygon(at, &top.map(|p| up(p, 12.0))));
    // the second's profile in x and z, its last side on the cube's bottom
    let round = [
        [0.0, 0.0],
        [0.0, -5.0],
        [20.0, -5.0],
        [20.0, 14.0],
        [5.0, 14.0],
        [5.0, over],
        [17.0, over],
        [17.0, 0.0],
        [10.0, 0.0],
    ];
    for y in [0.0, 10.0] {
        out.push(polygon(at, &round.map(|p| [p[0], y, p[1]])));
    }
    for w in round.windows(2) {
        let (a, b) = (w[0], w[1]);
        let side = [
            [a[0], 0.0, a[1]],
            [b[0], 0.0, b[1]],
            [b[0], 10.0, b[1]],
            [a[0], 10.0, a[1]],
        ];
        out.push(polygon(at, &side));
    }
    // under the cube and out to x = 20, up beside it, and back over
    let second = 10.0 * (20.0 * 5.0 + 3.0 * 14.0 + 12.0 * (14.0 - over));
    (out, 160.0 + second)
}

fn sewn_under(sheets: &[&Brep], want: Want, proofs: Proofs) -> Result<Stitched, StitchError> {
    let settings = Settings::new().with_proofs(proofs);
    let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    stitch(
        sheets,
        want,
        &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace),
    )
}

#[track_caller]
fn refused_crossing(got: &Result<Stitched, StitchError>) {
    assert!(
        matches!(
            got,
            Err(StitchError::Refused(StitchRefusal::NotSolid {
                at: Entity::Face(_),
                why: SolidFault::Crossing,
                ..
            }))
        ),
        "{got:?}"
    );
}

/// Two hoods of one cube are one connected set of faces with it. Clear of each other, both fill; the
/// second through the first would give one solid that counts the overlap twice, and lying on it one
/// with no room between two of its faces: refused, and left unfilled where a solid is not asked for.
#[test]
fn two_hoods_of_one_solid_fill_only_where_they_do_not_cross() {
    for at in At::all() {
        let cube = at.cube();
        for (name, over, crosses) in [
            ("clear", 13.0, false),
            ("just clear", 12.01, false),
            ("on it", 12.0, true),
            ("just through it", 11.99, true),
            ("through it", 11.0, true),
        ] {
            let (hoods, held) = two_hoods(&at, over);
            let first = refs(&cube, &hoods);
            let mut last = first.clone();
            last.reverse();
            for sheets in [&first, &last] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let solid = sewn_under(sheets, Want::Solid, proofs);
                    let closed = sewn_under(sheets, Want::Closed, proofs).unwrap();
                    if crosses {
                        refused_crossing(&solid);
                        assert!(closed.report.inside.is_empty(), "{name}");
                        let v = vol(&closed.done.body);
                        assert!((v - 1000.0).abs() < 1e-7, "{name}: {v}");
                        continue;
                    }
                    for s in [solid.unwrap(), closed] {
                        let b = &s.done.body;
                        // the cube's four sides, and the hoods' 5 and 2 + 8 faces
                        is_solid(b, 1000.0 + held, [19, 43, 26]);
                        assert_eq!(solids(b), 1, "{name}");
                        assert_eq!(s.report.inside.len(), 2, "{name}");
                    }
                }
            }
        }
    }
}

/// A free block through the cube's bottom, far from the space over its top, crosses a body the fill
/// would make: refused. Clear of the cube it is a solid of its own.
#[test]
fn a_free_solid_through_the_filled_solid_away_from_the_space_is_refused() {
    for at in At::all() {
        let (cube, cap) = (at.cube(), at.cap(10.0));
        for (z, crosses) in [(-3.0, true), (-6.0, false)] {
            let free = at.block([3.0, 3.0, z], [4.0, 4.0, 5.0]);
            let mut first = refs(&cube, &cap);
            first.push(&free);
            let mut last = first.clone();
            last.reverse();
            for sheets in [&first, &last] {
                let got = sewn(sheets, Want::Solid);
                if crosses {
                    refused_crossing(&got);
                    let s = sewn(sheets, Want::Closed).unwrap();
                    assert!(s.report.inside.is_empty());
                } else {
                    is_solid(&got.unwrap().done.body, 1580.0, [16, 32, 20]);
                }
            }
        }
    }
}

/// The hood on the cube's top with a well of 2 x 2 in its roof, from `z = 15` down to a floor at
/// `floor`. The hood holds 500 less the well's `4 * (15 - floor)`.
fn hood_with_a_well(at: &At, floor: f64) -> Vec<Brep> {
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let mut out = at.cap(10.0);
    out.pop();
    out.push(ringed(at, 15.0));
    out.extend(at.hood([4.0, 4.0, floor], [2.0, 2.0, 15.0 - floor]));
    out.pop();
    out.push(at.rect([4.0, 4.0, floor], (x, 2.0), (y, 2.0)));
    out
}

/// The square `[0, 10]^2` at `z` with the square `[4, 6]^2` out of it, a sheet.
fn ringed(at: &At, z: f64) -> Brep {
    let square = |lo: f64, hi: f64| {
        let c = [[lo, lo], [hi, lo], [hi, hi], [lo, hi]].map(Point2::from);
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let r = Region::new(
        square(0.0, 10.0),
        vec![square(4.0, 6.0)],
        doc().resolution(),
    )
    .unwrap();
    let f = at.frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `solid` with `sheets`, in both orders and both modes: refused for a solid with a sheet's face
/// named, for the cause `why` tells, and left at `solid`'s volume of 1000 with nothing taken out
/// where a solid is not asked for.
#[track_caller]
fn refused_and_left(solid: &Brep, sheets: &[Brep], why: impl Fn(&StitchError) -> Option<Operand>) {
    let first = refs(solid, sheets);
    let mut last = first.clone();
    last.reverse();
    for (sheets, the_solid) in [(&first, 0), (&last, first.len() - 1)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let e = sewn_under(sheets, Want::Solid, proofs).unwrap_err();
            let named = why(&e).unwrap_or_else(|| panic!("{e:?}"));
            assert_ne!(named.index(), the_solid, "{e:?}");
            let left = sewn_under(sheets, Want::Closed, proofs).unwrap();
            assert!(left.report.inside.is_empty());
            let v = vol(&left.done.body);
            assert!((v - 1000.0).abs() < 1e-7, "{v}");
        }
    }
}

/// `solid` of 1000 with the hood `sheets`, whose well ends clear of it or on its edges at `floor`:
/// one solid, `inside` faces taken out.
#[track_caller]
fn fills_round_the_well(solid: &Brep, sheets: &[Brep], floor: f64, inside: usize) {
    let first = refs(solid, sheets);
    let mut last = first.clone();
    last.reverse();
    for sheets in [&first, &last] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for want in [Want::Solid, Want::Closed] {
                let s = sewn_under(sheets, want, proofs).unwrap();
                // the cube's five faces, the hood's four and its roof, the well's five
                is_solid(&s.done.body, 1500.0 - 4.0 * (15.0 - floor), [15, 32, 20]);
                assert_eq!(s.report.inside.len(), inside);
            }
        }
    }
}

/// A hood's well that goes on through the top of the cube it stands on crosses only that top, the
/// face the fill would take out: filled, it would leave 1476 and so take 4 out of the cube, where
/// a fill only adds (`bug:sheet-crossing-its-solid-stitched-valid`). Clear of the top it fills.
#[test]
fn a_hoods_well_into_its_own_cube_is_refused() {
    for at in At::all() {
        let cube = at.cube();
        // through it, just through it, and its floor flat on it (1480 as a union, not built)
        for floor in [9.0, 9.99, 10.0] {
            refused_and_left(&cube, &hood_with_a_well(&at, floor), |e| match e {
                StitchError::Refused(StitchRefusal::NotSolid {
                    operand,
                    at: Entity::Face(_),
                    why: SolidFault::Crossing,
                }) => Some(*operand),
                _ => None,
            });
        }
        for floor in [10.01, 11.0] {
            fills_round_the_well(&cube, &hood_with_a_well(&at, floor), floor, 1);
        }
    }
}

/// The same with the well's mouth printed on the cube's top, a square face of its own: the well's
/// walls go through the edges round it, so they meet the two faces of the top only on their
/// boundaries, and none crosses another. Taken into the cube all the same, and not filled. Clear
/// of the top, or standing on those edges, it fills.
#[test]
fn a_hoods_well_through_edges_printed_on_the_cube_is_not_filled() {
    for at in At::all() {
        let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // the cube's walls and bottom, and its top in two faces
        let mut skin = at.hood([0.0; 3], [10.0; 3]);
        skin.pop();
        skin.push(at.rect([0.0; 3], (x, 10.0), (y, 10.0)));
        skin.push(ringed(&at, 10.0));
        skin.push(at.rect([4.0, 4.0, 10.0], (x, 2.0), (y, 2.0)));
        let skin: Vec<&Brep> = skin.iter().collect();
        let cube = sewn(&skin, Want::Solid).unwrap().done.body;
        is_solid(&cube, 1000.0, [7, 16, 12]);
        for floor in [9.0, 9.99] {
            refused_and_left(&cube, &hood_with_a_well(&at, floor), |e| match e {
                StitchError::Unsupported(StitchUnsupported::Nesting {
                    operand,
                    at: Entity::Face(_),
                    why: NestingPending::Touching,
                }) => Some(*operand),
                _ => None,
            });
        }
        fills_round_the_well(&cube, &hood_with_a_well(&at, 11.0), 11.0, 2);
        // its walls standing on the edges, no floor of its own: they join there, and only the
        // face round the mouth goes
        let mut standing = hood_with_a_well(&at, 10.0);
        standing.pop();
        fills_round_the_well(&cube, &standing, 10.0, 1);
    }
}
