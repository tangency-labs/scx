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

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, Entity, Operand, RegionId, ShellRecord, VertexId,
    VertexRecord, Voids,
};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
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

    /// The six faces of the box from `lo` of `size`, a sheet each.
    fn six(&self, lo: [f64; 3], size: [f64; 3]) -> Vec<Brep> {
        let mut six = self.hood(lo, size);
        six.push(self.rect(lo, ([1.0, 0.0, 0.0], size[0]), ([0.0, 1.0, 0.0], size[1])));
        six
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

/// #2386: at exactly 2^-13 mm the two ends used to join without their edge.
/// Turning the sheets rounds the gap, sometimes in opposite directions at
/// the two ends. Either result is sound there if the whole side agrees.
#[test]
fn a_sheet_edge_and_both_ends_join_at_the_gap_limit() {
    let gap: f64 = 1.0 / 8192.0;
    let u = ([1.0, 0.0, 0.0], 2.0);
    let v = ([0.0, 1.0, 0.0], 1.0);
    let [world, turned, far] = At::all();
    let tilted = At::new([0.0; 3], Vec3::new(1.0, 2.0, 3.0), Vec3::X);
    let apart = (8, 8, 8);
    let joined = (7, 6, 6);
    let check = |at: At, tolerance: f64, reverse: bool, exact: bool| {
        let a = at.rect([0.0; 3], u, v);
        let b = at.rect([2.0 + gap, 0.0, 0.0], u, v);
        let sheets = if reverse { [&b, &a] } else { [&a, &b] };
        let d = doc();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&d);
        let stitched =
            stitch_within(&sheets, Length::from_mm(tolerance), Want::Sheets, cx).unwrap();
        let body = &stitched.done.body;
        let found = scx_check::check(body, cx, Scope::Full).unwrap();
        let case = format!("{:?}, {:?}, {tolerance} mm, reversed {reverse}", at.o, at.z);
        assert!(found.is_proved(), "{case}: {found:?}");
        assert_eq!(body.faces().len(), 2, "{case}");
        let counts = (
            body.edges().len(),
            scx_stitch::open_edges(body).len(),
            body.vertices().len(),
        );
        assert!(counts == apart || counts == joined, "{case}: {counts:?}");
        let report = &stitched.report;
        let joins = usize::from(counts == joined);
        assert_eq!(report.joined.len(), joins, "{case}");
        assert_eq!(report.identified.len(), 2 * joins, "{case}");
        if exact && counts == joined {
            // The reported upper bound must equal the gap at equality.
            let bound = report.joined[0].gap.mm();
            assert!((gap..=tolerance).contains(&bound), "{case}: {bound}");
        }
        counts
    };
    for (at, exact) in [
        (world, true),
        (turned, false),
        (far, false),
        (tilted, false),
    ] {
        let rows = [0.0001220703124, gap, 0.0001220703126];
        for tolerance in rows.into_iter().chain(exact.then_some(gap.next_down())) {
            let counts = check(at, tolerance, false, exact);
            assert_eq!(check(at, tolerance, true, exact), counts);
            if exact || tolerance != gap {
                assert_eq!(counts, if tolerance < gap { apart } else { joined });
            }
        }
    }
}

/// Two sheets whose facing sides have a vertex half way, 1e-4 apart within 1e-4: rounding puts
/// each of the three pairs of vertices on its own side of the limit. The middle one is the end of
/// both edges, and stays one vertex where either joins (#2386): no sheet hangs on by a point.
#[test]
fn a_vertex_between_two_sides_at_the_gap_limit_joins_with_either() {
    let gap = 1e-4;
    let sheet = |at: &At, o: [f64; 3], c: &[[f64; 2]]| {
        let c: Vec<Point2> = c.iter().map(|&p| Point2::from(p)).collect();
        let ring = (0..c.len())
            .map(|i| Segment::line(c[i], c[(i + 1) % c.len()]))
            .collect();
        let r = Region::new(ring, vec![], doc().resolution()).unwrap();
        let f = at.frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let mut parts = 0;
    for k in 0..12 {
        let t = 0.37 * f64::from(k);
        let at = At::new(
            [7.3 * t, -3.1 * t, 11.9 * t],
            Vec3::new(sin(t), 0.4 * cos(t), 1.0 + 0.1 * t),
            Vec3::new(1.0, 0.2 * t, -0.3 * t),
        );
        let a = [[0.0, 0.0], [2.0, 0.0], [2.0, 0.5], [2.0, 1.0], [0.0, 1.0]];
        let b = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0], [0.0, 0.5]];
        let a = sheet(&at, [0.0; 3], &a);
        let b = sheet(&at, [2.0 + gap, 0.0, 0.0], &b);
        for sheets in [[&a, &b], [&b, &a]] {
            let d = doc();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&d);
            let done = stitch_within(&sheets, Length::from_mm(gap), Want::Sheets, cx).unwrap();
            let found = scx_check::check(&done.done.body, cx, Scope::Full).unwrap();
            assert!(found.is_proved(), "placement {k}: {found:?}");
            let (sides, ends) = (done.report.joined.len(), done.report.identified.len());
            assert_eq!(
                ends,
                if sides == 0 { 0 } else { sides + 1 },
                "placement {k}"
            );
            parts += usize::from(sides == 1);
        }
    }
    assert!(parts > 0, "no placement joins one side of the two");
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

/// Six sheets that close on their own beside the cube and its cap are a solid of their own, as
/// they are with no solid beside them (row PF11389), and the cap's space fills too: 1500 and 1.
/// In the cap's space they are buried: refused for a solid; else the cap is left unfilled and
/// they are a solid all the same.
#[test]
fn a_closed_sheet_joined_to_no_solid_is_a_solid_of_its_own() {
    let at = At::all()[0];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    for (x, inside) in [(20.0, false), (4.0, true)] {
        let six = at.six([x, 4.0, 13.0], [1.0; 3]);
        let mut sheets = refs(&cube, &cap);
        sheets.extend(&six);
        for _ in 0..2 {
            sheets.reverse();
            if inside {
                refused_buried(&sewn(&sheets, Want::Solid));
                let s = sewn(&sheets, Want::Closed).unwrap();
                assert!(s.report.inside.is_empty());
                assert_eq!(solids(&s.done.body), 2);
                assert!((vol(&s.done.body) - 1001.0).abs() < 1e-7);
                continue;
            }
            for want in [Want::Solid, Want::Closed] {
                let s = sewn(&sheets, want).unwrap();
                assert_eq!(s.report.inside.len(), 1);
                is_solid(&s.done.body, 1501.0, [16, 32, 20]);
                assert_eq!(solids(&s.done.body), 2);
            }
        }
    }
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

/// `solid` of 1000 with the hood `sheets`, whose well ends clear of it, flat on it or on its edges at
/// `floor`: one solid, `inside` faces taken out.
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
/// a fill only adds (`bug:sheet-crossing-its-solid-stitched-valid`). Clear of the top it fills, and
/// with its floor flat on it, which the fill takes out (issue 1059).
#[test]
fn a_hoods_well_into_its_own_cube_is_refused() {
    for at in At::all() {
        let cube = at.cube();
        for floor in [9.0, 9.99] {
            refused_and_left(&cube, &hood_with_a_well(&at, floor), |e| match e {
                StitchError::Refused(StitchRefusal::NotSolid {
                    operand,
                    at: Entity::Face(_),
                    why: SolidFault::Crossing,
                }) => Some(*operand),
                _ => None,
            });
        }
        for floor in [10.0, 10.01, 11.0] {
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

/// The solid `solid` stitched with `loose`, in both orders, both proofs and for both wants: checked
/// clean, of volume `want` in `n` solids, nothing left out.
#[track_caller]
fn fills_beside(solid: &[&Brep], loose: &[Brep], right: (f64, usize)) {
    fills(solid, loose, right, true);
}

/// [`fills_beside`]; not `clean`: the check has its findings where the two touch, those it has of
/// two solids that do.
#[track_caller]
fn fills(solid: &[&Brep], loose: &[Brep], (want, n): (f64, usize), clean: bool) {
    let mut sheets: Vec<&Brep> = solid.iter().copied().chain(loose).collect();
    let faces: usize = sheets.iter().map(|s| s.faces().len()).sum();
    for _ in 0..2 {
        sheets.reverse();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for how in [Want::Solid, Want::Closed] {
                let s = sewn_under(&sheets, how, proofs).unwrap();
                let b = &s.done.body;
                let found =
                    scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
                assert!(
                    found.is_clean() == clean && found.class == Class::Solid,
                    "{found:?}"
                );
                let v = vol(b);
                assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");
                assert_eq!((b.faces().len(), solids(b)), (faces, n));
                assert!(s.report.inside.is_empty());
            }
        }
    }
}

/// Six loose faces that close beside a block are a solid as they are without it (row PF11389):
/// beside it, standing on it (the check finds they touch, as for two solids), in its void, two of
/// them at once, one in the other (a cavity).
#[test]
fn loose_faces_that_close_beside_a_solid_are_filled() {
    for at in At::all() {
        let block = at.block([0.0; 3], [24.0, 18.0, 9.0]);
        let hollow = cut(
            &at.block([0.0; 3], [24.0, 18.0, 16.0]),
            &at.block([2.0; 3], [20.0, 14.0, 12.0]),
        );
        let cube = |x: f64, y: f64, z: f64, s: f64| at.six([x, y, z], [s; 3]);
        fills_beside(&[&block], &cube(31.0, 5.0, 5.0, 3.0), (3888.0 + 27.0, 2));
        fills(
            &[&block],
            &cube(9.0, 5.0, 9.0, 3.0),
            (3888.0 + 27.0, 2),
            false,
        );
        let walls = 6912.0 - 3360.0;
        fills_beside(&[&hollow], &cube(9.0, 5.0, 5.0, 3.0), (walls + 27.0, 2));
        fills(
            &[&hollow],
            &cube(9.0, 5.0, 2.0, 3.0),
            (walls + 27.0, 2),
            false,
        );
        let mut two = cube(9.0, 5.0, 5.0, 3.0);
        two.extend(cube(31.0, 5.0, 5.0, 4.0));
        fills_beside(&[&hollow], &two, (walls + 27.0 + 64.0, 3));
        let mut nested = cube(31.0, 0.0, 0.0, 8.0);
        nested.extend(cube(33.0, 2.0, 2.0, 3.0));
        fills_beside(&[&block], &nested, (3888.0 + 512.0 - 27.0, 2));
    }
}

/// A cube in the block's void is material in that void: its outer side is the void's.
#[test]
fn loose_faces_in_a_void_lie_in_that_void() {
    let at = At::all()[1];
    let hollow = cut(&at.cube(), &at.block([1.0; 3], [8.0; 3]));
    let six = at.six([3.0; 3], [2.0; 3]);
    let mut sheets = refs(&hollow, &six);
    for _ in 0..2 {
        sheets.reverse();
        let b = sewn(&sheets, Want::Closed).unwrap().done.body;
        let voids: Vec<_> = b
            .regions()
            .filter(|r| !r.is_solid() && !r.is_outside())
            .collect();
        assert_eq!(voids.len(), 1);
        assert_eq!(voids[0].shells().count(), 2);
    }
}

/// A loose rod set a hair or more into the block's top overlaps it. The stitch keeps both, as it
/// does two solids, and leaves the overlap to the check.
#[test]
fn a_loose_rod_set_into_a_solid_is_kept_whole() {
    let at = At::all()[0];
    let block = at.block([0.0; 3], [24.0, 18.0, 9.0]);
    for deep in [1e-4, 0.5] {
        let f = at.frame([12.0, 9.0, 9.0 - deep], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let mm = Length::from_mm;
        let rod = scx_make::cylinder(&f, mm(3.0), mm(12.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        // the rod with no material in it: a closed sheet
        let mut d = rod.edit();
        let within = rod.regions().find(|r| r.is_solid()).unwrap().id();
        d.region_mut(within).unwrap().solid = false;
        let sheet = d.finish(&doc()).unwrap().0;
        for sheets in [[&block, &sheet], [&sheet, &block]] {
            for want in [Want::Solid, Want::Closed] {
                let b = sewn(&sheets, want).unwrap().done.body;
                assert_eq!(solids(&b), 2);
                let right = 3888.0 + 108.0 * core::f64::consts::PI;
                assert!((vol(&b) - right).abs() < 1e-7);
            }
        }
    }
}

/// Loose faces that close in the block's material, about the block, or about an open sheet: filled,
/// one would lie in the other's material. Refused by name for both wants. Two boxes about the
/// block, one in the other, are a wall with the block in its cavity.
#[test]
fn loose_faces_that_would_bury_or_be_buried_are_refused() {
    let at = At::all()[0];
    let block = at.block([0.0; 3], [24.0, 18.0, 9.0]);
    let round = |by: f64| at.six([-by; 3], [24.0 + 2.0 * by, 18.0 + 2.0 * by, 9.0 + 2.0 * by]);
    let mut flap = at.six([31.0, 0.0, 0.0], [6.0; 3]);
    flap.push(at.rect(
        [32.0, 1.0, 3.0],
        ([1.0, 0.0, 0.0], 2.0),
        ([0.0, 1.0, 0.0], 2.0),
    ));
    for loose in [at.six([8.0, 5.0, 2.0], [4.0; 3]), round(2.0), flap] {
        let mut sheets = refs(&block, &loose);
        for _ in 0..2 {
            sheets.reverse();
            refused_buried(&sewn(&sheets, Want::Closed));
            assert!(sewn(&sheets, Want::Solid).is_err());
        }
    }
    let mut wall = round(2.0);
    wall.extend(round(3.0));
    let right = 3888.0 + 30.0 * 24.0 * 15.0 - 28.0 * 22.0 * 13.0;
    fills_beside(&[&block], &wall, (right, 2));
}

/// What does not close stays the sheets it is, whatever else is filled: five faces of a cube, and
/// an open sheet beside a cube that closes. [`Want::Sheets`] fills nothing.
#[test]
fn loose_faces_that_do_not_close_beside_a_solid_stay_sheets() {
    let at = At::all()[0];
    let block = at.block([0.0; 3], [24.0, 18.0, 9.0]);
    let six = at.six([31.0, 5.0, 5.0], [3.0; 3]);
    let right = |sheets: &[Brep], want: Want, volume: f64, n: usize| {
        let mut all = refs(&block, sheets);
        for _ in 0..2 {
            all.reverse();
            let b = sewn(&all, want).unwrap().done.body;
            assert_eq!((solids(&b), b.faces().len()), (n, 6 + sheets.len()));
            assert!((vol(&b) - volume).abs() < 1e-7);
        }
    };
    right(&six[..5], Want::Closed, 3888.0, 1);
    right(&six, Want::Sheets, 3888.0, 1);
    let mut more = six;
    more.push(at.rect(
        [40.0, 5.0, 5.0],
        ([1.0, 0.0, 0.0], 2.0),
        ([0.0, 1.0, 0.0], 2.0),
    ));
    right(&more, Want::Closed, 3915.0, 2);
    refused_open(&sewn(&refs(&block, &more), Want::Solid));
}

/// Bodies in one operand.
fn one_body(bodies: &[&Brep]) -> Brep {
    scx_stitch::gather(bodies, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The case of [`loose_faces_that_close_beside_a_solid_are_filled`] with one of the six faces, or
/// all of them, in one body with the block: what closes is read by itself, not by its operand. In
/// the block's material it is buried all the same, by the block and not by its own sheet beside it.
#[test]
fn a_loose_face_that_came_with_the_solid_closes_too() {
    for at in At::all() {
        let block = at.block([0.0; 3], [30.0, 20.0, 10.0]);
        let hollow = cut(
            &at.block([0.0; 3], [30.0, 20.0, 20.0]),
            &at.block([2.0; 3], [26.0, 16.0, 16.0]),
        );
        for (solid, lo, right) in [
            (&block, [40.0, 5.0, 5.0], 6064.0),
            (&hollow, [12.0, 5.0, 5.0], 5408.0),
        ] {
            let six = at.six(lo, [4.0; 3]);
            for with in [1, 3] {
                let mut mixed = vec![solid];
                mixed.extend(&six[..with]);
                fills_beside(&[&one_body(&mixed)], &six[with..], (right, 2));
            }
        }
        let six = at.six([10.0, 5.0, 2.0], [4.0; 3]);
        let mixed = one_body(&[&block, &six[0]]);
        let mut sheets = refs(&mixed, &six[1..]);
        for _ in 0..2 {
            sheets.reverse();
            for want in [Want::Solid, Want::Closed] {
                refused_buried(&sewn(&sheets, want));
            }
        }
    }
}

/// A sheet that was closed as it came, in one body with material, was given so: it stays the sheet
/// it is while loose faces beside it are filled. Given as an operand of its own it is filled.
#[test]
fn a_sheet_given_closed_with_material_stays_one() {
    let at = At::all()[0];
    let block = at.block([0.0; 3], [30.0, 20.0, 10.0]);
    let shut = {
        let six = at.six([40.0, 5.0, 5.0], [4.0; 3]);
        sewn(&six.iter().collect::<Vec<_>>(), Want::Sheets)
            .unwrap()
            .done
            .body
    };
    let loose = at.six([50.0, 5.0, 5.0], [3.0; 3]);
    let mixed = one_body(&[&block, &shut]);
    let mut sheets = refs(&mixed, &loose);
    for _ in 0..2 {
        sheets.reverse();
        let b = sewn(&sheets, Want::Closed).unwrap().done.body;
        assert_eq!((solids(&b), b.faces().len()), (2, 18));
        assert!((vol(&b) - 6027.0).abs() < 1e-7);
    }
    fills_beside(&[&block, &shut], &loose, (6091.0, 3));
}

/// `solid` with a lone vertex, or a straight wire for two points.
fn with_piece(at: &At, solid: &Brep, p: &[[f64; 3]]) -> Brep {
    with_loose(solid, |d, shell| {
        let ends: Vec<Point3> = p.iter().map(|&p| at.point(p)).collect();
        let v: Vec<VertexId> = ends
            .iter()
            .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
            .collect();
        let &[a, b] = v.as_slice() else {
            shell.lone_vertices.extend(v);
            return;
        };
        let curve = Curve::Line(Line::through(ends[0], ends[1]).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        shell
            .wires
            .push(d.add_edge(EdgeGeom::new(shape, [a, b])).unwrap());
    })
}

/// A lone vertex or a wire's two ends, whether it is in the cavity, and why it is refused.
type LoosePiece<'a> = (&'a [[f64; 3]], bool, Option<NestingPending>);

/// A lone vertex or a short wire beside a cube of 10 with a cube of 4 in its middle, all given as
/// loose faces: in the cavity it stands in the cavity's region, outside it stays in the outside;
/// in the wall it is buried; on a face of either cube, or through one, it is not decided.
#[test]
fn a_loose_piece_is_told_by_the_cavity_it_is_in() {
    let why = |got: Result<Stitched, StitchError>| match got {
        Err(StitchError::Unsupported(StitchUnsupported::Nesting { why, at, .. })) => {
            assert!(matches!(at, Entity::Vertex(_) | Entity::Edge(_)), "{at:?}");
            why
        }
        other => panic!("{other:?}"),
    };
    for at in At::all() {
        let far = at.block([-40.0, 0.0, 0.0], [10.0; 3]);
        let mut loose = at.six([0.0; 3], [10.0; 3]);
        loose.extend(at.six([3.0; 3], [4.0; 3]));
        let cases: [LoosePiece<'_>; 9] = [
            (&[[5.0, 5.0, 5.0]], true, None),
            (&[[4.0, 5.0, 5.0], [6.0, 5.5, 5.0]], true, None),
            (&[[20.0, 5.0, 5.0]], false, None),
            (&[[20.0, 5.0, 5.0], [22.0, 5.0, 5.0]], false, None),
            (&[[1.5, 5.0, 5.0]], false, Some(NestingPending::Buried)),
            (
                &[[1.0, 5.0, 5.0], [2.0, 5.0, 5.0]],
                false,
                Some(NestingPending::Buried),
            ),
            (&[[3.0, 5.0, 5.0]], false, Some(NestingPending::Touching)),
            (
                &[[5.0, 5.0, 5.0], [1.5, 5.0, 5.0]],
                false,
                Some(NestingPending::Touching),
            ),
            // both ends in the wall, through the cavity
            (
                &[[1.5, 5.0, 5.0], [8.5, 5.0, 5.0]],
                false,
                Some(NestingPending::Touching),
            ),
        ];
        for (p, inside, refused) in cases {
            let solid = with_piece(&at, &far, p);
            let mut sheets = refs(&solid, &loose);
            for _ in 0..2 {
                sheets.reverse();
                let got = sewn(&sheets, Want::Closed);
                if let Some(right) = refused {
                    assert_eq!(why(got), right, "{p:?}");
                    continue;
                }
                let b = got.unwrap().done.body;
                assert!((vol(&b) - 1936.0).abs() < 1e-7, "{p:?}: {}", vol(&b));
                let own: Vec<RegionId> = b
                    .shells()
                    .map(scx_brep::Shell::record)
                    .filter(|r| !r.lone_vertices.is_empty() || !r.wires.is_empty())
                    .map(|r| r.region)
                    .collect();
                let [region] = own[..] else { panic!("{own:?}") };
                assert!(!b.region(region).unwrap().is_solid());
                assert_eq!(region != RegionId::OUTSIDE, inside, "{p:?}");
                // the cavity's: six faces have it on a side
                let walls = b.faces().filter(|f| {
                    let on = |s| b.shell(s).unwrap().record().region == region;
                    f.record().sides.into_iter().any(on)
                });
                assert_eq!(walls.count() == 6, inside);
                let found =
                    scx_check::check(&b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
                let misplaced =
                    |f: &scx_check::Finding| matches!(f, scx_check::Finding::ShellMisplaced { .. });
                assert!(!found.list.iter().any(misplaced), "{found:?}");
            }
        }
        // two at once, each to its own place
        let solid = with_piece(
            &at,
            &with_piece(&at, &far, &[[5.0; 3]]),
            &[[20.0, 5.0, 5.0]],
        );
        let b = sewn(&refs(&solid, &loose), Want::Closed).unwrap().done.body;
        let own = b
            .shells()
            .map(scx_brep::Shell::record)
            .filter(|r| !r.lone_vertices.is_empty());
        let mut out: Vec<bool> = own.map(|r| r.region == RegionId::OUTSIDE).collect();
        out.sort_unstable();
        assert_eq!(out, [false, true]);
    }
}

/// The cylinder of radius `r` about (5, 5) from `z[0]` to `z[1]`, its seam at 45 degrees, where
/// its box is loosest; a closed sheet for `solid` false.
fn drum(at: &At, r: f64, z: [f64; 2], solid: bool) -> Brep {
    let f = at.frame([5.0, 5.0, z[0]], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]);
    let (r, h) = (Length::from_mm(r), Length::from_mm(z[1] - z[0]));
    let b = scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    if solid {
        return b;
    }
    let within = b.regions().find(|r| r.is_solid()).unwrap().id();
    let mut d = b.edit();
    d.region_mut(within).unwrap().solid = false;
    d.finish(&doc()).unwrap().0
}

/// The diagonal of the box about the faces of `bodies`.
fn diagonal(bodies: &[&Brep]) -> f64 {
    let all = bodies
        .iter()
        .flat_map(|b| b.faces().map(|f| f.bounding_box().unwrap()))
        .reduce(scx_num::extent3d::Extent3d::union)
        .unwrap();
    all.min().distance(all.max())
}

/// The faces with a side in `region`, which is no material.
fn walls(b: &Brep, region: RegionId) -> usize {
    assert!(!b.region(region).unwrap().is_solid());
    let on = |s| b.shell(s).unwrap().record().region == region;
    b.faces()
        .filter(|f| f.record().sides.into_iter().any(on))
        .count()
}

/// The region of the one lone vertex of `b`.
fn region_of_vertex(b: &Brep) -> RegionId {
    let own: Vec<RegionId> = b
        .shells()
        .map(scx_brep::Shell::record)
        .filter(|r| !r.lone_vertices.is_empty())
        .map(|r| r.region)
        .collect();
    let [region] = own[..] else { panic!("{own:?}") };
    region
}

/// The inmost cavity has the point, not the one with the least box: a cylinder close in a cube of
/// 10, whose box is the larger one of the two. The point is in the cavity its three faces bound.
#[test]
fn a_point_is_in_the_inmost_cavity_whatever_the_boxes() {
    use core::f64::consts::PI;
    for (i, at) in At::all().into_iter().enumerate() {
        let far = at.block([-40.0, 0.0, 0.0], [10.0; 3]);
        let six = at.six([0.0; 3], [10.0; 3]);
        let inner = drum(&at, 4.999, [0.001, 9.999], false);
        if i == 0 {
            let (cube, cylinder) = (
                diagonal(&six.iter().collect::<Vec<_>>()),
                diagonal(&[&inner]),
            );
            assert!(cylinder > cube + 1.0, "{cylinder} {cube}");
        }
        let solid = with_piece(&at, &far, &[[5.0; 3]]);
        let mut sheets = refs(&solid, &six);
        sheets.push(&inner);
        for _ in 0..2 {
            sheets.reverse();
            let b = sewn(&sheets, Want::Closed).unwrap().done.body;
            let right = 2000.0 - PI * 4.999 * 4.999 * 9.998;
            assert!((vol(&b) - right).abs() < 1e-7, "{}", vol(&b));
            assert_eq!(walls(&b, region_of_vertex(&b)), 3);
        }
    }
}

/// The same with cavities of different voids: a cube of 20 with a cavity of 10, a given hollow
/// cylinder in that, and in its void a cylinder with a cavity, the point in the last. No nesting
/// is read between the two pairs, for they lie in different regions.
#[test]
fn a_point_is_in_the_inmost_cavity_of_units_in_different_voids() {
    use core::f64::consts::PI;
    for (i, at) in At::all().into_iter().enumerate() {
        let far = with_piece(&at, &at.block([-40.0, 0.0, 0.0], [10.0; 3]), &[[5.0; 3]]);
        let given = cut(
            &drum(&at, 4.9, [0.1, 9.9], true),
            &drum(&at, 4.8, [0.2, 9.8], true),
        );
        let (shell, last) = (
            drum(&at, 4.7, [0.3, 9.7], false),
            drum(&at, 4.6, [0.4, 9.6], false),
        );
        let cavity = at.six([0.0; 3], [10.0; 3]);
        let mut loose = at.six([-5.0; 3], [20.0; 3]);
        if i == 0 {
            assert!(diagonal(&[&last]) > diagonal(&cavity.iter().collect::<Vec<_>>()) + 1.0);
        }
        loose.extend(cavity);
        let mut sheets = refs(&far, &loose);
        sheets.extend([&given, &shell, &last]);
        for _ in 0..2 {
            sheets.reverse();
            let b = sewn(&sheets, Want::Closed).unwrap().done.body;
            let tin = |r: f64, h: f64| PI * r * r * h;
            let right = 1000.0 + 8000.0 - 1000.0 + tin(4.9, 9.8) - tin(4.8, 9.6) + tin(4.7, 9.4)
                - tin(4.6, 9.2);
            assert!((vol(&b) - right).abs() < 1e-6, "{} {right}", vol(&b));
            assert_eq!(walls(&b, region_of_vertex(&b)), 3);
        }
    }
}

/// A loose cube in the void of a given hollow cylinder that stands in the void of a given cube:
/// it lies in the cylinder's void, though the cube's has the smaller box.
#[test]
fn loose_faces_lie_in_the_inmost_void_whatever_the_boxes() {
    use core::f64::consts::PI;
    for (i, at) in At::all().into_iter().enumerate() {
        let hole = at.block([0.0; 3], [10.0; 3]);
        let outer = cut(&at.block([-5.0; 3], [20.0; 3]), &hole);
        let within = drum(&at, 4.8, [0.2, 9.8], true);
        let inner = cut(&drum(&at, 4.9, [0.1, 9.9], true), &within);
        if i == 0 {
            assert!(diagonal(&[&within]) > diagonal(&[&hole]) + 1.0);
        }
        let six = at.six([4.0; 3], [2.0; 3]);
        let mut sheets = refs(&outer, &six);
        sheets.push(&inner);
        for _ in 0..2 {
            sheets.reverse();
            let b = sewn(&sheets, Want::Closed).unwrap().done.body;
            let right = 7000.0 + PI * (4.9 * 4.9 * 9.8 - 4.8 * 4.8 * 9.6) + 8.0;
            assert!((vol(&b) - right).abs() < 1e-7, "{}", vol(&b));
            // the solid of six faces of area 4, and the region on their other side
            let small: Vec<_> = b
                .faces()
                .filter(|f| {
                    let bx = f.surface_box().unwrap();
                    bx.min().distance(bx.max()) < 4.0
                })
                .collect();
            assert_eq!(small.len(), 6);
            for f in small {
                let regions = f
                    .record()
                    .sides
                    .map(|s| b.shell(s).unwrap().record().region);
                let void = regions
                    .into_iter()
                    .find(|&r| !b.region(r).unwrap().is_solid());
                // the void's own three walls and the cube's six
                assert_eq!(walls(&b, void.unwrap()), 9);
            }
        }
    }
}

fn sewn_on(sheets: &[&Brep], want: Want, limit: u64, stop: &Stop) -> Result<Stitched, StitchError> {
    let settings = Settings::new().with_budget(limit);
    let (d, mut scratch) = (doc(), Scratch::new());
    stitch(
        sheets,
        want,
        &mut Cx::new(&d, &settings, &mut scratch, stop, &NoTrace),
    )
}

/// The search for sets that close is paid for where nothing closes: beside a block, a strip of 60
/// faces costs more under [`Want::Closed`] by its faces, edges and fins, and the more the longer.
/// Every short grant is out of budget, a set stop is a stop.
#[test]
fn the_search_for_closed_sets_is_paid_for() {
    let at = At::all()[0];
    let block = at.block([0.0; 3], [10.0; 3]);
    let strip = |n: u32| -> Vec<Brep> {
        (0..n)
            .map(|i| {
                at.rect(
                    [20.0 + f64::from(i), 0.0, 0.0],
                    ([1.0, 0.0, 0.0], 1.0),
                    ([0.0, 1.0, 0.0], 1.0),
                )
            })
            .collect()
    };
    let work = |n: u32, want: Want| {
        let s = strip(n);
        let got = sewn_on(&refs(&block, &s), want, u64::MAX, &Stop::new()).unwrap();
        assert_eq!(solids(&got.done.body), 1);
        got.done.report.work
    };
    let extra = [15, 60].map(|n| work(n, Want::Closed) - work(n, Want::Sheets));
    assert!(
        extra[0] >= 15 * 8 && extra[1] >= extra[0] + 45 * 8,
        "{extra:?}"
    );
    let s = strip(60);
    let sheets = refs(&block, &s);
    let mut limit = work(60, Want::Closed);
    assert!(sewn_on(&sheets, Want::Closed, limit, &Stop::new()).is_ok());
    while limit > 0 {
        limit = (limit - 1) * 9 / 10;
        let got = sewn_on(&sheets, Want::Closed, limit, &Stop::new());
        assert!(matches!(got, Err(StitchError::Exhausted { .. })), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    let got = sewn_on(&sheets, Want::Closed, u64::MAX, &stop);
    assert!(matches!(got, Err(StitchError::Cancelled)));
}

/// Twelve hollow blocks, the loose cube in the void of the last one asked: it is found, and every
/// grant short of what that took is out of budget.
#[test]
fn a_late_place_is_found_and_paid_for() {
    let at = At::all()[0];
    let hollows: Vec<Brep> = (0..12)
        .map(|i| {
            let x = 40.0 * f64::from(i);
            cut(
                &at.block([x, 0.0, 0.0], [20.0; 3]),
                &at.block([x + 2.0, 2.0, 2.0], [16.0; 3]),
            )
        })
        .collect();
    let six = at.six([448.0, 8.0, 8.0], [4.0; 3]);
    let sheets: Vec<&Brep> = hollows.iter().chain(&six).collect();
    let got = sewn_on(&sheets, Want::Closed, u64::MAX, &Stop::new()).unwrap();
    let b = &got.done.body;
    assert_eq!(solids(b), 13);
    let right = 12.0 * (8000.0 - 4096.0) + 64.0;
    assert!((vol(b) - right).abs() < 1e-6, "{}", vol(b));
    let mut limit = got.done.report.work;
    assert!(sewn_on(&sheets, Want::Closed, limit, &Stop::new()).is_ok());
    while limit > 0 {
        limit = (limit - 1) * 9 / 10;
        let got = sewn_on(&sheets, Want::Closed, limit, &Stop::new());
        assert!(matches!(got, Err(StitchError::Exhausted { .. })), "{limit}");
    }
}

/// `body` with no material in it: its skins, closed sheets.
fn emptied(body: &Brep) -> Brep {
    let within: Vec<RegionId> = body
        .regions()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut d = body.edit();
    for r in within {
        d.region_mut(r).unwrap().solid = false;
    }
    d.finish(&doc()).unwrap().0
}

/// A rod of radius `r` along z from `foot`, its seam toward `x`.
fn rod(at: &At, foot: [f64; 3], r: f64, height: f64, x: [f64; 3]) -> Brep {
    let f = at.frame(foot, [0.0, 0.0, 1.0], x);
    let (r, h) = (Length::from_mm(r), Length::from_mm(height));
    scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The six sides of the cube, `[4, 6]^2` printed on its top, and on its bottom too with `both`.
fn printed(at: &At, both: bool) -> Vec<Brep> {
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let mut out = at.hood([0.0; 3], [10.0; 3]);
    out.pop();
    for z in [0.0, 10.0] {
        if z > 0.0 || both {
            out.push(ringed(at, z));
            out.push(at.rect([4.0, 4.0, z], (x, 2.0), (y, 2.0)));
        } else {
            out.push(at.rect([0.0; 3], (x, 10.0), (y, 10.0)));
        }
    }
    out
}

/// `sheets` stitched in both orders, both modes and for both wants.
#[track_caller]
fn each_way(sheets: &[Brep], mut told: impl FnMut(Result<Stitched, StitchError>)) {
    let mut sheets: Vec<&Brep> = sheets.iter().collect();
    for _ in 0..2 {
        sheets.reverse();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for want in [Want::Solid, Want::Closed] {
                told(sewn_under(&sheets, want, proofs));
            }
        }
    }
}

/// Two sets of loose faces that each close, one through the other: two solids would count the
/// overlap twice (issue 1059). Refused, a corner in the other or none, by a hair or by half, and
/// where no two faces cross, a post or a bar down through edges printed on the cube. A solid far
/// beside them, or a third set, changes nothing.
#[test]
fn closed_sheets_through_each_other_are_refused() {
    for at in At::all() {
        let cube = || at.six([0.0; 3], [10.0; 3]);
        let with = |mut a: Vec<Brep>, b: Vec<Brep>| {
            a.extend(b);
            a
        };
        let mut far = with(cube(), at.six([5.0, 2.0, 2.0], [10.0, 6.0, 6.0]));
        far.push(at.block([40.0, 0.0, 0.0], [5.0; 3]));
        for sheets in [
            with(cube(), at.six([5.0, 2.0, 2.0], [10.0, 6.0, 6.0])),
            with(cube(), at.six([9.99, 2.0, 2.0], [10.0, 6.0, 6.0])),
            with(cube(), at.six([-1.0, 2.0, 2.0], [12.0, 6.0, 6.0])),
            // their tops flush: two of the faces lie on each other, their material on one side
            with(cube(), at.six([5.0, 2.0, 4.0], [10.0, 6.0, 6.0])),
            with(
                printed(&at, false),
                at.six([4.0, 4.0, 5.0], [2.0, 2.0, 10.0]),
            ),
            with(
                printed(&at, true),
                at.six([4.0, 4.0, -5.0], [2.0, 2.0, 20.0]),
            ),
            // the third in the cube, a cavity were it not for the second
            with(
                with(cube(), at.six([5.0, 2.0, 2.0], [10.0, 6.0, 6.0])),
                at.six([1.0; 3], [1.0; 3]),
            ),
            far,
        ] {
            each_way(&sheets, |got| refused_crossing(&got));
        }
    }
}

/// The same of round faces, the rod's seam on three sides: through the cube, sunk into its top by
/// half a millimetre, and into a rod beside it.
#[test]
fn closed_round_sheets_through_each_other_are_refused() {
    let at = At::all()[1];
    let cube = emptied(&at.cube());
    for x in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-0.6, 0.8, 0.0]] {
        let rod = |foot: [f64; 3], h: f64| emptied(&rod(&at, foot, 2.0, h, x));
        for pair in [
            [cube.clone(), rod([5.0, 5.0, -1.0], 12.0)],
            [cube.clone(), rod([5.0, 5.0, 9.5], 9.0)],
            [rod([0.0; 3], 9.0), rod([3.9, 0.0, 1.0], 9.0)],
        ] {
            each_way(&pair, |got| refused_crossing(&got));
        }
    }
}

/// Two closed sets that stand against each other are two solids, and one that stands against the
/// other's wall from inside is a cavity: the check finds that they touch, as it does of two solids
/// that do, but nothing is counted twice.
#[test]
fn closed_sheets_that_only_touch_are_solids_of_their_own() {
    let pi = core::f64::consts::PI;
    for at in At::all() {
        let cube = at.six([0.0; 3], [10.0; 3]);
        for (lo, size, right, n) in [
            ([10.0, 2.0, 2.0], [10.0, 6.0, 6.0], 1360.0, 2),
            ([10.0, -2.0, 2.0], [10.0, 14.0, 6.0], 1840.0, 2),
            ([4.0, 2.0, 2.0], [6.0, 6.0, 6.0], 784.0, 1),
        ] {
            let mut sheets = cube.clone();
            sheets.extend(at.six(lo, size));
            each_way(&sheets, |got| {
                let b = got.unwrap().done.body;
                assert_eq!((b.faces().len(), solids(&b)), (12, n));
                assert!((vol(&b) - right).abs() < 1e-6, "{} vs {right}", vol(&b));
            });
        }
        for x in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-0.6, 0.8, 0.0]] {
            let rod = |foot: [f64; 3], h: f64| emptied(&rod(&at, foot, 2.0, h, x));
            for (pair, right) in [
                // along a line, and one on the other's top
                ([rod([0.0; 3], 9.0), rod([4.0, 0.0, 1.0], 9.0)], 72.0 * pi),
                (
                    [emptied(&at.cube()), rod([5.0, 5.0, 10.0], 9.0)],
                    1000.0 + 36.0 * pi,
                ),
            ] {
                each_way(&pair, |got| {
                    let b = got.unwrap().done.body;
                    assert_eq!(solids(&b), 2);
                    assert!((vol(&b) - right).abs() < 1e-6, "{} vs {right}", vol(&b));
                });
            }
        }
    }
}

/// The cap with a round well of radius 2 from its roof down to `floor`, its seams toward `x`: the
/// walls, the roof with its hole, and the well with its floor in one sheet.
fn hood_with_a_round_well(at: &At, floor: f64, x: [f64; 3]) -> Vec<Brep> {
    let mut out = at.cap(10.0);
    out.pop();
    let c = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]].map(Point2::from);
    let square = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let (centre, seam) = (Point2::new(5.0, 5.0), Point2::new(5.0 + x[0], 5.0 + x[1]));
    let hole = Segment::circle_seamed_at(centre, 2.0, seam, Sense::Forward).unwrap();
    let r = Region::new(square, vec![vec![hole]], doc().resolution()).unwrap();
    let f = at.frame([0.0, 0.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let roof = scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc())).unwrap();
    out.push(roof.body);
    let well = rod(at, [5.0, 5.0, floor], 2.0, 15.0 - floor, x);
    let (top, up) = (at.point([0.0, 0.0, 15.0]), at.dir([0.0, 0.0, 1.0]));
    let mouth = |f: &scx_brep::Face<'_>| {
        f.uses()
            .all(|u| (u.edge().start().point() - top).dot(up).abs() < 1e-6)
    };
    let mouth = well.faces().find(mouth).unwrap().id();
    let mut d = emptied(&well).edit();
    d.remove_faces(
        &[mouth].into(),
        &BTreeSet::new(),
        &BTreeSet::new(),
        Voids::Joined,
    )
    .unwrap();
    out.push(d.finish(&doc()).unwrap().0);
    out
}

/// The cap with a square funnel from `[3, 7]^2` in its roof down to `[4, 6]^2` at `floor`.
fn hood_with_a_funnel(at: &At, floor: f64) -> Vec<Brep> {
    let mut out = at.cap(10.0);
    out.pop();
    let square = |lo: f64, hi: f64| [[lo, lo], [hi, lo], [hi, hi], [lo, hi]];
    let ring = |lo: f64, hi: f64| {
        let c = square(lo, hi).map(Point2::from);
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let r = Region::new(ring(0.0, 10.0), vec![ring(3.0, 7.0)], doc().resolution()).unwrap();
    let f = at.frame([0.0, 0.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let roof = scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc())).unwrap();
    out.push(roof.body);
    let mouth = square(3.0, 7.0).map(|[x, y]| [x, y, 15.0]);
    let foot = square(4.0, 6.0).map(|[x, y]| [x, y, floor]);
    for i in 0..4 {
        let k = (i + 1) % 4;
        // drawn from a slanted edge: its rectangle there reaches below its foot
        out.push(polygon(at, &[mouth[k], foot[k], foot[i], mouth[i]]));
    }
    out.push(polygon(at, &foot));
    out
}

/// [`a_hoods_well_into_its_own_cube_is_refused`] of a well with round walls, its seams on three
/// sides, and of one with slanted walls: filled flat on the cube, not a hair into it.
#[test]
fn a_round_or_slanted_well_flat_on_its_cube_fills() {
    let pi = core::f64::consts::PI;
    let crossing = |e: &StitchError| match e {
        StitchError::Refused(StitchRefusal::NotSolid {
            operand,
            at: Entity::Face(_),
            why: SolidFault::Crossing,
        }) => Some(*operand),
        _ => None,
    };
    for at in At::all() {
        let cube = at.cube();
        let fills = |hood: &[Brep], out: f64, counts: [usize; 3]| {
            let mut sheets = refs(&cube, hood);
            for _ in 0..2 {
                sheets.reverse();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for want in [Want::Solid, Want::Closed] {
                        let s = sewn_under(&sheets, want, proofs).unwrap();
                        is_solid(&s.done.body, 1500.0 - out, counts);
                        assert_eq!(s.report.inside.len(), 1);
                    }
                }
            }
        };
        for x in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-0.6, 0.8, 0.0]] {
            refused_and_left(&cube, &hood_with_a_round_well(&at, 9.99, x), crossing);
            for floor in [10.0, 10.01] {
                let hood = hood_with_a_round_well(&at, floor, x);
                fills(&hood, 4.0 * pi * (15.0 - floor), [12, 23, 14]);
            }
        }
        refused_and_left(&cube, &hood_with_a_funnel(&at, 9.99), crossing);
        for floor in [10.0, 10.01] {
            // a frustum of 16 over 4
            let out = (15.0 - floor) * (16.0 + 8.0 + 4.0) / 3.0;
            fills(&hood_with_a_funnel(&at, floor), out, [15, 32, 20]);
        }
    }
}

/// `sheets` with a space to fill beside a body that stands against them, in both orders, both modes
/// and for both wants: `n` solids of `want` in all, one face taken out.
#[track_caller]
fn filled_beside(sheets: &[&Brep], want: f64, n: usize) {
    let mut sheets = sheets.to_vec();
    for _ in 0..2 {
        sheets.reverse();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for how in [Want::Solid, Want::Closed] {
                let s = sewn_under(&sheets, how, proofs).unwrap();
                let v = vol(&s.done.body);
                assert!((v - want).abs() < 1e-6, "{v} vs {want}");
                assert_eq!((solids(&s.done.body), s.report.inside.len()), (n, 1));
            }
        }
    }
}

/// A body that only stands against a filled cube stays beside it (issue 1059): flat on the hood, on
/// the cube, on both and past them, or on the roof; a rod standing on the roof or lying against the
/// wall, its seam on it or away. So do six loose faces that close, and a hood with a well in it. The
/// check finds that the two touch, as it does of two solids that do.
#[test]
fn a_body_against_the_filled_space_stays_beside_it() {
    let pi = core::f64::consts::PI;
    for at in At::all() {
        let (cube, cap) = (at.cube(), at.cap(10.0));
        let beside = |hood: &[Brep], bodies: &[Brep], want: f64| {
            let mut sheets = refs(&cube, hood);
            sheets.extend(bodies);
            filled_beside(&sheets, want, 2);
        };
        for (lo, size) in [
            ([10.0, 3.0, 11.0], [3.0; 3]),
            ([10.0, 3.0, 4.0], [3.0; 3]),
            ([10.0, 3.0, 8.0], [4.0; 3]),
            ([10.0, -3.0, 5.0], [3.0, 16.0, 16.0]),
            ([3.0, 3.0, 15.0], [3.0; 3]),
            // clear of it, as before
            ([12.0, 3.0, 11.0], [3.0; 3]),
        ] {
            let own = size[0] * size[1] * size[2];
            beside(&cap, &[at.block(lo, size)], 1500.0 + own);
        }
        beside(&cap, &at.six([10.0, 3.0, 11.0], [3.0; 3]), 1527.0);
        let small = at.block([10.0, 3.0, 11.0], [3.0; 3]);
        beside(&hood_with_a_well(&at, 10.0), &[small], 1507.0);
        for x in [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.6, 0.8, 0.0]] {
            let standing = rod(&at, [5.0, 5.0, 15.0], 2.0, 3.0, x);
            beside(&cap, &[standing], 1500.0 + 12.0 * pi);
            let leaning = rod(&at, [12.0, 5.0, 8.0], 2.0, 6.0, x);
            beside(&cap, &[leaning], 1500.0 + 24.0 * pi);
        }
    }
}

/// A body a hair into the hood's wall, one flat on that wall from inside, and six loose faces
/// through it: none only stands against the space, and it stays unfilled.
#[test]
fn a_body_into_the_wall_of_the_space_leaves_it_unfilled() {
    for at in At::all() {
        let (cube, cap) = (at.cube(), at.cap(10.0));
        for bodies in [
            vec![at.block([9.99, 3.0, 11.0], [3.0; 3])],
            vec![at.block([7.0, 3.0, 11.0], [3.0; 3])],
            at.six([9.0, 3.0, 11.0], [3.0; 3]),
        ] {
            let mut sheets = refs(&cube, &cap);
            sheets.extend(&bodies);
            for _ in 0..2 {
                sheets.reverse();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let got = sewn_under(&sheets, Want::Solid, proofs);
                    assert!(
                        matches!(
                            got,
                            Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                                why: NestingPending::Touching,
                                ..
                            }))
                        ),
                        "{got:?}"
                    );
                    let s = sewn_under(&sheets, Want::Closed, proofs).unwrap();
                    assert!(s.report.inside.is_empty());
                    assert!((vol(&s.done.body) - 1027.0).abs() < 1e-6);
                }
            }
        }
    }
}

/// A block in the space the cap closes, its top from half a resolution to a thousand under the roof:
/// filled, the space would hold the block's 48 twice. It stays unfilled wherever the block comes in
/// the list, also where the faces are clear of each other but nearer than the room their records
/// ask for (one to eight resolutions).
#[test]
fn a_block_just_under_the_roof_leaves_the_space_unfilled() {
    let zone = doc().resolution().zone().mm();
    for at in At::all() {
        let (cube, cap) = (at.cube(), at.cap(10.0));
        for gap in [0.5, 1.0, 1.5, 3.0, 5.0, 7.0, 9.0, 1000.0] {
            let high = 3.0 - gap * zone;
            let block = at.block([3.0, 3.0, 12.0], [4.0, 4.0, high]);
            let mut sheets = refs(&cube, &cap);
            sheets.push(&block);
            for _ in 0..2 {
                sheets.reverse();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let got = sewn_under(&sheets, Want::Solid, proofs);
                    assert!(
                        matches!(
                            got,
                            Err(StitchError::Unsupported(StitchUnsupported::Nesting { .. }))
                        ),
                        "{gap}: {got:?}"
                    );
                    let s = sewn_under(&sheets, Want::Closed, proofs).unwrap();
                    assert!(s.report.inside.is_empty(), "{gap}");
                    let v = vol(&s.done.body);
                    assert!((v - 1000.0 - 16.0 * high).abs() < 1e-6, "{gap}: {v}");
                }
            }
        }
    }
}

/// The six sides of the cube, a circle of radius `r` printed round the middle of its top.
fn round_printed(at: &At, r: f64) -> Vec<Brep> {
    let mut out = at.six([0.0; 3], [10.0; 3]);
    // the top: the last of the hood's five, before the bottom
    out.remove(4);
    out.extend(ends_printed(at, 10.0, r));
    out
}

/// The cube's end at `z` in two sheets, a disc of radius `r` in its middle and the rest round it.
fn ends_printed(at: &At, z: f64, r: f64) -> Vec<Brep> {
    let c = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]].map(Point2::from);
    let square = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let (centre, seam) = (Point2::new(5.0, 5.0), Point2::new(5.0, 6.0));
    let ring = || vec![Segment::circle_seamed_at(centre, r, seam, Sense::Forward).unwrap()];
    let f = at.frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    [(square, vec![ring()]), (ring(), vec![])]
        .into_iter()
        .map(|(outer, holes)| {
            let r = Region::new(outer, holes, doc().resolution()).unwrap();
            let sheet = scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()));
            sheet.unwrap().body
        })
        .collect()
}

/// A loose ball through a circle printed on the loose cube, its poles upright, level and between:
/// no two faces go through each other, and where the poles are level no vertex of either is in the
/// other. Only the printed disc tells that the two overlap.
#[test]
fn a_closed_ball_through_a_printed_circle_is_refused() {
    for at in At::all() {
        // the centre's height over the top, and the radius
        for (h, r) in [(1.0, 3.0), (-1.0, 3.0), (2.0, 2.5), (0.02, 2.0)] {
            let cube = round_printed(&at, f64::sqrt(r * r - h * h));
            for (z, x) in [
                ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                ([0.8, 0.0, 0.6], [0.0, 1.0, 0.0]),
            ] {
                let f = at.frame([5.0, 5.0, 10.0 + h], z, x);
                let ball = scx_make::sphere(&f, Length::from_mm(r), &mut PlainCx::new().cx(&doc()));
                let mut sheets = cube.clone();
                sheets.push(emptied(&ball.unwrap().body));
                each_way(&sheets, |got| refused_crossing(&got));
            }
        }
    }
}

/// A loose ball in a loose block with a socket of its size, and a ball that lies on a loose cube:
/// two solids each. Whether the insides overlap is settled for the second, not for the first, which
/// says so (row PF12319).
#[test]
fn a_ball_in_its_own_socket_owes_the_proof_that_it_only_touches() {
    let pi = core::f64::consts::PI;
    for at in At::all() {
        // the socket's seam and the ball's on different sides, or the two would be joined there
        let ball = |z: f64, x: [f64; 3]| {
            let f = at.frame([5.0, 5.0, z], [0.0, 0.0, 1.0], x);
            let made = scx_make::sphere(&f, Length::from_mm(3.0), &mut PlainCx::new().cx(&doc()));
            made.unwrap().body
        };
        let cap = pi * 4.0 * (9.0 - 2.0) / 3.0;
        for (block, ball, want, owes) in [
            (
                cut(&at.cube(), &ball(11.0, [1.0, 0.0, 0.0])),
                ball(11.0, [0.0, 1.0, 0.0]),
                1000.0 - cap,
                true,
            ),
            (at.cube(), ball(13.0, [1.0, 0.0, 0.0]), 1000.0, false),
        ] {
            each_way(&[emptied(&block), emptied(&ball)], |got| {
                let got = got.unwrap().done;
                assert_eq!(solids(&got.body), 2);
                let (v, want) = (vol(&got.body), want + 36.0 * pi);
                assert!((v - want).abs() < 1e-6, "{v} vs {want}");
                let owed = Basis::Sampled {
                    owed: Owed::SetsTouch,
                };
                assert_eq!(got.body.noted().contains(&owed), owes);
            });
        }
    }
}

/// A search that runs out of budget says so, of two faces or of two insides, and is not taken for one
/// that settles nothing, which would name the body beside the space: a rod on the roof of a filled
/// hood, on every 400th of what the whole takes.
#[test]
fn a_search_of_the_insides_out_of_budget_is_not_a_touch() {
    let at = At::all()[1];
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let standing = rod(&at, [5.0, 5.0, 15.0], 2.0, 3.0, [1.0, 0.0, 0.0]);
    let mut sheets = refs(&cube, &cap);
    sheets.push(&standing);
    let whole = sewn_on(&sheets, Want::Solid, u64::MAX, &Stop::new()).unwrap();
    let work = whole.done.report.work;
    for k in 0..400 {
        let got = sewn_on(&sheets, Want::Solid, work * k / 400, &Stop::new());
        assert!(
            matches!(got, Err(StitchError::Exhausted { .. })),
            "{k}: {got:?}"
        );
    }
}

/// `body` in a mirror at an angle.
fn mirrored(body: &Brep) -> Brep {
    let a = Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 2.0)).unwrap();
    let mut d = body.edit();
    d.transform(&a, &doc()).unwrap();
    d.finish(&doc()).unwrap().0
}

/// A loose cone down through circles printed on both ends of the loose cube, its point past the lower
/// one, as made and in a mirror: 55.7 of it is in the cube. A mirrored cone's heights run against its
/// frame, and read along the frame they put its point above the cube, so that the search called the
/// two apart.
#[test]
fn a_mirrored_cones_point_through_the_cube_is_not_called_apart() {
    for at in At::all() {
        let mut sheets = at.six([0.0; 3], [10.0; 3]);
        sheets.truncate(4);
        for (z, r) in [(0.0, 0.2), (10.0, 2.2)] {
            sheets.extend(ends_printed(&at, z, r));
        }
        let (r, h) = ([3.0, 0.0].map(Length::from_mm), Length::from_mm(15.0));
        let f = at.frame([5.0, 5.0, 14.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let cone = scx_make::cone(&f, r, h, &mut PlainCx::new().cx(&doc()));
        let cone = cone.unwrap().body;
        let cube = sewn(&sheets.iter().collect::<Vec<_>>(), Want::Solid);
        let cube = cube.unwrap().done.body;
        for [a, b] in [
            [cube.clone(), cone.clone()],
            [mirrored(&cube), mirrored(&cone)],
        ] {
            let (aim, stop) = (scx_surface::Aim::near(1e-5), Stop::new());
            let met = scx_bodyq::contact(&a, &b, aim, &mut Budget::new(50_000_000), &stop);
            assert_ne!(met.unwrap().interiors, scx_bodyq::Interiors::Disjoint);
            each_way(&[emptied(&a), emptied(&b)], |got| refused_crossing(&got));
        }
    }
}

/// A mirrored rod keeps its frame and runs the other way along it: standing on the roof of a filled
/// hood, mirrored with it, it stays beside the solid; from the roof down into the filled space it is
/// refused, where its frame's own way would have it above the roof.
#[test]
fn a_mirrored_rod_on_the_roof_stays_and_one_through_it_does_not() {
    let pi = core::f64::consts::PI;
    for at in At::all() {
        let (cube, cap) = (mirrored(&at.cube()), at.cap(10.0));
        let cap: Vec<Brep> = cap.iter().map(mirrored).collect();
        for (up, stands) in [(1.0, true), (-1.0, false)] {
            let f = at.frame([5.0, 5.0, 15.0], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
            let (r, h) = (Length::from_mm(2.0), Length::from_mm(3.0));
            let rod = scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc()));
            let rod = mirrored(&rod.unwrap().body);
            let mut sheets = refs(&cube, &cap);
            sheets.push(&rod);
            if stands {
                filled_beside(&sheets, 1500.0 + 12.0 * pi, 2);
            } else {
                assert!(sewn(&sheets, Want::Solid).is_err());
            }
        }
    }
}

/// A solid in the space under a hood, half a hundredth from its wall, its corners known to a
/// hundredth: they do not say that it is clear of the wall, but it is in the space all the same, and
/// the space stays unfilled. Outside the wall it may reach into the space, and does not only stand
/// against it.
#[test]
fn a_solid_with_loose_corners_by_the_wall_leaves_the_space_unfilled() {
    for at in At::all() {
        for x in [6.995, 10.005] {
            let b = at.block([x, 3.0, 11.0], [3.0; 3]);
            let mut d = b.edit();
            for v in b.vertices() {
                d.vertex_mut(v.id()).unwrap().accuracy = Some(recorded(0.01));
            }
            free_beside_the_cap(&at, &d.finish(&doc()).unwrap().0, true, false);
        }
    }
}

/// A block three resolutions under the roof of the space, first in the list, last, and between the
/// hood's sheets and the cube: the space stays unfilled.
#[test]
fn a_block_under_the_roof_is_found_wherever_it_is_given() {
    let at = At::all()[1];
    let zone = doc().resolution().zone().mm();
    let (cube, cap) = (at.cube(), at.cap(10.0));
    let block = at.block([3.0, 3.0, 12.0], [4.0, 4.0, 3.0 - 3.0 * zone]);
    let others = refs(&cube, &cap);
    for turn in 0..others.len() {
        for place in 0..=others.len() {
            let mut sheets = others.clone();
            sheets.rotate_left(turn);
            sheets.insert(place, &block);
            let got = sewn(&sheets, Want::Solid);
            let Err(StitchError::Unsupported(StitchUnsupported::Nesting { operand, .. })) = got
            else {
                panic!("{turn}, {place}: {got:?}")
            };
            assert_eq!(operand.index(), place);
        }
    }
}

/// Two closed sets that touch and two that cross, on every budget from none up to what they take: out
/// of budget is said as such, and so is a stop.
#[test]
fn the_comparison_of_closed_sets_is_paid_for() {
    let at = At::all()[1];
    for (x, crosses) in [(10.0, false), (5.0, true)] {
        let mut sheets = at.six([0.0; 3], [10.0; 3]);
        sheets.extend(at.six([x, 2.0, 2.0], [10.0, 6.0, 6.0]));
        let sheets: Vec<&Brep> = sheets.iter().collect();
        let mut enough = 1;
        while matches!(
            sewn_on(&sheets, Want::Solid, enough, &Stop::new()),
            Err(StitchError::Exhausted { .. })
        ) {
            enough *= 2;
            assert!(enough < 1 << 30);
        }
        let got = sewn_on(&sheets, Want::Solid, enough, &Stop::new());
        if crosses {
            refused_crossing(&got);
        } else {
            assert_eq!(solids(&got.unwrap().done.body), 2);
        }
        for k in 0..64 {
            let got = sewn_on(&sheets, Want::Solid, enough / 128 * k, &Stop::new());
            assert!(
                matches!(got, Err(StitchError::Exhausted { .. })),
                "{k}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = sewn_on(&sheets, Want::Solid, enough, &stop);
        assert!(matches!(got, Err(StitchError::Cancelled)), "{got:?}");
    }
}

/// A smooth loop of four cubics about the middle of a 20 square from the `first` of them on, all moved
/// by `dx`: the same loop wherever it starts, on another record.
fn wavy(first: usize, dx: f64) -> Vec<Segment> {
    let q = [
        [15.0, 10.0],
        [15.5, 13.0],
        [12.0, 14.0],
        [10.0, 14.5],
        [8.0, 15.0],
        [5.0, 13.0],
        [4.5, 10.0],
        [4.0, 7.0],
        [8.0, 6.5],
        [10.0, 5.5],
        [12.0, 4.5],
        [14.5, 7.0],
    ]
    .map(|[x, y]| Point2::new(x + dx, y));
    (first..first + 4)
        .map(|k| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|i| q[(3 * k + i) % 12]);
            Segment::cubic(a, b, c, d)
        })
        .collect()
}

/// A peg with a free-form wall, loose in a loose plate with a hole of its own profile, the two walls on
/// records of their own: whether they cross is not settled, and it says that and not that they do,
/// whichever comes first. Moved a hundredth to one side, or through a plate with no hole, it crosses
/// (issue 3991).
#[test]
fn a_free_form_peg_in_its_own_hole_is_not_called_a_crossing() {
    let corners =
        [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]].map(|[x, y]| Point2::new(x, y));
    let square = || -> Vec<Segment> {
        (0..4)
            .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
            .collect()
    };
    let made = |outer: Vec<Segment>, holes: Vec<Vec<Segment>>, z: [f64; 2]| {
        // one wall on one curve all round, with one seam
        let run = |l: &[Segment]| vec![matches!(l[0], Segment::Cubic { .. }); l.len()];
        let joins: Vec<Vec<bool>> = core::iter::once(&outer)
            .chain(&holes)
            .map(|l| run(l))
            .collect();
        let region = Region::new(outer, holes, doc().resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let body = scx_make::extrude_joined(
            &region,
            &joins,
            &frame,
            span,
            &mut PlainCx::new().cx(&doc()),
        );
        body.unwrap().body
    };
    let holed = made(square(), vec![wavy(0, 0.0)], [0.0, 8.0]);
    let full = made(square(), Vec::new(), [0.0, 8.0]);
    let peg = |first, dx| made(wavy(first, dx), Vec::new(), [-2.0, 11.0]);
    each_way(&[emptied(&holed), emptied(&peg(1, 0.0))], |got| {
        assert!(
            matches!(
                got,
                Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                    why: NestingPending::Touching,
                    ..
                }))
            ),
            "{got:?}"
        );
    });
    for (plate, peg) in [(&holed, peg(1, 0.01)), (&full, peg(1, 0.0))] {
        each_way(&[emptied(plate), emptied(&peg)], |got| {
            refused_crossing(&got);
        });
    }
}
