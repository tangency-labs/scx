// Written for solidcorex. Apache-2.0.
//! #940. Synthetic patches on either side of x + y = 3 mm. Check the written net
//! separately from the reader's approximation.

use std::collections::BTreeSet;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_p21::protocol::{Ap242Edition as Edition, Protocol, of_exchange};
use scx_p21::{Exchange, Param, parse};
use scx_step::tessellated::{CubicMesh, CubicOrder, TessellatedError, cubic_mesh};
use scx_step::write::{CubicCause, File, WriteError, write_cubic_face};

use crate::fixture::{near, read_file};

const PATCHES: [[u32; 10]; 2] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
    [3, 2, 1, 0, 10, 11, 12, 13, 14, 15],
];
const AROUND: [usize; 10] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
// Neither its own inverse nor a permutation that fixes the centre.
const SLOTS: [usize; 10] = [6, 1, 8, 2, 0, 9, 3, 7, 5, 4];

fn points(h: f64) -> [Point3; 16] {
    [
        [3., 0., 0.],
        [2., 1., 0.],
        [1., 2., 0.],
        [0., 3., 0.],
        [0., 2., 0.],
        [0., 1., 0.],
        [0., 0., 0.],
        [1., 0., 0.],
        [2., 0., 0.],
        [1., 1., h],
        [3., 1., 0.],
        [3., 2., 0.],
        [3., 3., 0.],
        [2., 3., 0.],
        [1., 3., 0.],
        [2., 2., -0.45],
    ]
    .map(Point3::from_array)
}

fn write(
    points: &[Point3],
    patches: &[[u32; 10]],
    slots: [usize; 10],
    edition: Edition,
) -> Result<(File, u64), WriteError> {
    write_cubic_face(
        "A's patch",
        points,
        patches,
        CubicOrder::new(slots).unwrap(),
        edition,
        &PlainCx::new().cx(&Document::default()),
    )
}

fn one(ex: &Exchange, name: &str) -> u64 {
    let mut ids = ex
        .instances()
        .filter(|(_, e)| e.name() == name)
        .map(|(id, _)| id);
    let id = ids.next().unwrap();
    assert!(ids.next().is_none(), "{name}");
    id
}

// Check the serialized rows before asking the cubic reader to interpret them.
fn written(
    points: &[Point3],
    patches: &[[u32; 10]],
    slots: [usize; 10],
    edition: Edition,
) -> CubicMesh {
    let (file, id) = write(points, patches, slots, edition).unwrap();
    let ex = parse(&file.text).unwrap().exchange;
    assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
    assert_eq!(one(&ex, "CUBIC_BEZIER_TRIANGULATED_FACE"), id);
    let face = ex.get(id).unwrap().params();
    assert_eq!(face.len(), 6);
    assert_eq!(face[0].as_str(), Some("A's patch"));
    let coords = one(&ex, "COORDINATES_LIST");
    assert_eq!(face[1], Param::Ref(coords));
    assert_eq!(face[2], Param::Int(points.len() as i64));
    assert_eq!(face[3], Param::List(vec![]));
    assert_eq!(face[4], Param::Unset);
    let list = ex.get(coords).unwrap().params();
    assert_eq!(list[1], face[2]);
    let xyz = list[2].as_list().unwrap();
    assert_eq!(xyz.len(), points.len());
    for (p, want) in xyz.iter().zip(points) {
        assert_eq!(p.as_list().unwrap(), want.to_array().map(Param::Real));
    }
    let rows = face[5].as_list().unwrap();
    assert_eq!(rows.len(), patches.len());
    for (row, want) in rows.iter().zip(patches) {
        let row = row.as_list().unwrap();
        assert_eq!(row.len(), 10);
        for (&slot, &point) in slots.iter().zip(want) {
            assert_eq!(row[slot], Param::Int(i64::from(point) + 1));
        }
    }
    let order = CubicOrder::new(slots).unwrap();
    cubic_mesh(
        &ex,
        id,
        1.,
        order,
        Length::from_mm(0.01),
        &Document::default(),
    )
    .unwrap()
}

// Identify places on the dyadic grid despite roundoff in Bézier evaluation.
// Adjacent grid lines are at least 3 / 1024 mm apart.
fn at(value: f64, target: f64) -> bool {
    (value - target).abs() < 1e-12
}

// Count directed segments from the triangles on each side, using the actual
// vertex IDs. Even two coincident copies of the common edge must fail.
fn boundaries(got: &CubicMesh, sign: f64, curved: bool) {
    let mesh = &got.mesh;
    let [mut left, mut right] = [BTreeSet::new(), BTreeSet::new()];
    let mut outside = [0; 4];
    for t in mesh.triangles() {
        let [a, b, c] = t.map(|i| mesh.positions()[i.index()]);
        assert!(sign * (b - a).cross(c - a).z > 0.);
        let first = a.x + a.y + b.x + b.y + c.x + c.y < 9.;
        let [i, j, k] = t.map(|i| i.index());
        for (u, v) in [(i, j), (j, k), (k, i)] {
            let (p, q) = (mesh.positions()[u], mesh.positions()[v]);
            if at(p.x + p.y, 3.) && at(q.x + q.y, 3.) {
                if first {
                    assert!(sign * (q.y - p.y) > 0.);
                    assert!(left.insert((u, v)));
                } else {
                    assert!(sign * (q.y - p.y) < 0.);
                    assert!(right.insert((v, u)));
                }
                let t = p.y / 3.;
                let z = if curved {
                    3. * t * (1. - t) * (0.2 * (1. - t) - 0.1 * t)
                } else {
                    0.
                };
                near(p.z, z, 1e-14);
            }
            for (edge, (on, delta)) in [
                (p.x == 0. && q.x == 0., p.y - q.y),
                (p.y == 0. && q.y == 0., q.x - p.x),
                (at(p.x, 3.) && at(q.x, 3.), q.y - p.y),
                (at(p.y, 3.) && at(q.y, 3.), p.x - q.x),
            ]
            .into_iter()
            .enumerate()
            {
                if on {
                    assert!(sign * delta > 0.);
                    assert_eq!((p.z, q.z), (0., 0.));
                    outside[edge] += 1;
                }
            }
        }
    }
    let n = left.len();
    assert!(n > 1);
    assert_eq!(left, right);
    assert_eq!(outside, [n; 4]);
    assert_eq!(mesh.triangles().len(), 2 * n * n);
    assert_eq!(mesh.positions().len(), (n + 1) * (n + 1));
}

// With only the centre pole raised to h, z = 6huvw. The dyadic grid
// contains the barycentre as a triangle centroid for either patch.
fn centres(got: &CubicMesh, first: f64) {
    let bound = got.deviation.mm();
    assert!(bound > 0. && bound <= 0.01);
    let mut seen = [false; 2];
    for t in got.mesh.triangles() {
        let [a, b, c] = t.map(|i| got.mesh.positions()[i.index()]);
        for (k, (sum, z)) in [(3., first), (6., -0.1)].into_iter().enumerate() {
            if at(a.x + b.x + c.x, sum) && at(a.y + b.y + c.y, sum) {
                near((a.z + b.z + c.z) / 3., z, bound);
                seen[k] = true;
            }
        }
    }
    assert_eq!(seen, [true; 2]);
}

#[test]
fn the_two_centres_and_oriented_edges_survive_the_edit_and_permutation_in_each_edition() {
    for edition in [Edition::Second, Edition::Third, Edition::Fourth] {
        let mut net = points(0.9);
        let before = written(&net, &PATCHES, AROUND, edition);
        centres(&before, 0.2);
        boundaries(&before, 1., false);
        net[9].z = 1.8;
        let edited = written(&net, &PATCHES, AROUND, edition);
        centres(&edited, 0.4);
        let permuted = written(&net, &PATCHES, SLOTS, edition);
        assert_eq!(permuted, edited);
        boundaries(&permuted, 1., false);

        // Renumber the shared list as well. A change of point numbers alone
        // must preserve even the weld on the common edge.
        let mut shifted = net;
        shifted.rotate_right(5);
        let rows = PATCHES.map(|row| row.map(|i| (i + 5) % 16));
        assert_eq!(written(&shifted, &rows, SLOTS, edition), edited);

        // Exchange the first two barycentric parameters of both patches.
        let reversed = PATCHES
            .map(|[a, ab, ba, b, bc, cb, c, ca, ac, h]| [b, ba, ab, a, ac, ca, c, cb, bc, h]);
        let back = written(&net, &reversed, SLOTS, edition);
        centres(&back, 0.4);
        boundaries(&back, -1., false);
    }
}

#[test]
fn a_curved_common_edge_keeps_both_inner_poles_when_the_rows_start_at_different_corners() {
    let mut net = points(0.9);
    net[1].z = 0.2;
    net[2].z = -0.1;
    let mut turned = PATCHES;
    turned[0][..9].rotate_left(3);
    turned[1][..9].rotate_left(6);
    let got = written(&net, &turned, SLOTS, Edition::Fourth);
    boundaries(&got, 1., true);
}

#[test]
fn the_part_has_only_the_curved_face_and_the_regular_import_still_needs_an_order() {
    let (file, id) = write(&points(0.9), &PATCHES[..1], SLOTS, Edition::Second).unwrap();
    let ex = parse(&file.text).unwrap().exchange;
    let rep = one(&ex, "TESSELLATED_SHAPE_REPRESENTATION");
    let shape = one(&ex, "SHAPE_DEFINITION_REPRESENTATION");
    let args = ex.get(rep).unwrap().params();
    assert_eq!(args[1], Param::List(vec![Param::Ref(id)]));
    assert_eq!(ex.get(shape).unwrap().params()[1], Param::Ref(rep));
    assert_eq!(
        ex.get(shape).unwrap().params()[0],
        Param::Ref(one(&ex, "PRODUCT_DEFINITION_SHAPE"))
    );
    let context = ex.get(args[2].as_ref_id().unwrap()).unwrap();
    assert!(context.has("GLOBAL_UNIT_ASSIGNED_CONTEXT"));
    let row = &ex.get(id).unwrap().params()[5];
    let expected = [5, 2, 4, 7, 10, 9, 1, 8, 3, 6].map(Param::Int);
    assert_eq!(row, &Param::List(vec![Param::List(expected.into())]));
    assert!(!ex.instances().any(|(_, e)| matches!(
        e.name(),
        "TRIANGULATED_FACE" | "TESSELLATED_SOLID" | "TESSELLATED_SHELL" | "ADVANCED_FACE"
    )));
    let imp = read_file(&file.text);
    assert!(imp.built.is_empty());
    assert_eq!(imp.meshes.len(), 1);
    assert_eq!(imp.meshes[0].entity, id);
    assert_eq!(imp.read.meshes[0].mm, Ok(1.));
    assert_eq!(imp.read.meshes[0].representation, rep);
    assert!(
        matches!(imp.meshes[0].mesh, Err(TessellatedError::Unsupported{entity,..}) if entity == id)
    );
}

#[test]
fn the_first_edition_and_a_bad_index_in_the_second_patch_refuse_the_whole_file() {
    let net = points(0.9);
    let old = write(&net, &PATCHES, SLOTS, Edition::First).unwrap_err();
    assert_eq!(old, WriteError::Cubic(CubicCause::Edition));
    assert_eq!(old.kind(), ErrorKind::Unsupported);
    for (pole, index) in [(0, 16), (9, u32::MAX)] {
        let mut bad = PATCHES;
        bad[1][pole] = index;
        let err = write(&net, &bad, SLOTS, Edition::Third).unwrap_err();
        assert_eq!(
            err,
            WriteError::Cubic(CubicCause::Index {
                patch: 1,
                pole,
                index
            })
        );
        assert_eq!(err.kind(), ErrorKind::Refused);
    }
}

#[test]
fn the_writer_checks_the_entire_coordinate_list_and_honours_a_stop() {
    let net = points(0.9);
    for (pts, rows) in [(&net[..], &[][..]), (&[][..], &PATCHES[..])] {
        assert_eq!(
            write(pts, rows, AROUND, Edition::Fourth).unwrap_err(),
            WriteError::Cubic(CubicCause::Empty)
        );
    }
    for value in [f64::NAN, f64::INFINITY, -1e9, 1e9] {
        let mut bad = net;
        bad[15].z = value;
        assert_eq!(
            write(&bad, &PATCHES[..1], AROUND, Edition::Fourth).unwrap_err(),
            WriteError::Cubic(CubicCause::Coordinate { point: 15 })
        );
    }
    let stop = Stop::new();
    stop.set();
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = plain.cx_stopping(&doc, &stop);
    let result = write_cubic_face(
        "Net",
        &net,
        &PATCHES,
        CubicOrder::new(AROUND).unwrap(),
        Edition::Fourth,
        &cx,
    );
    assert_eq!(result.unwrap_err(), WriteError::Cancelled);
}

/// The mesh of a net does not know where the file kept its poles.
#[test]
fn every_slot_order_reads_back_the_same_in_each_edition() {
    let net = points(0.9);
    let want = written(&net, &PATCHES, AROUND, Edition::Second);
    for edition in [Edition::Second, Edition::Third, Edition::Fourth] {
        for shift in 0..10 {
            let mut slots = SLOTS;
            slots.rotate_left(shift);
            for _ in 0..2 {
                assert_eq!(written(&net, &PATCHES, slots, edition), want, "{slots:?}");
                slots.reverse();
            }
        }
    }
}

fn refusal(points: &[Point3], patches: &[[u32; 10]]) -> CubicCause {
    match write(points, patches, SLOTS, Edition::Third).unwrap_err() {
        WriteError::Cubic(cause) => {
            assert_eq!(cause.kind(), ErrorKind::Refused);
            cause
        }
        other => panic!("{other:?}"),
    }
}

/// `row` with its first two corners exchanged: the same patch from the other side.
fn over([a, ab, ba, b, bc, cb, c, ca, ac, h]: [u32; 10]) -> [u32; 10] {
    [b, ba, ab, a, ac, ca, c, cb, bc, h]
}

#[test]
fn patches_that_run_a_side_the_same_way_are_refused() {
    let net = points(0.9);
    let [first, second] = PATCHES;
    let same = |patch, side, other| CubicCause::SameDirection { patch, side, other };
    // The neighbour faces the other way.
    assert_eq!(refusal(&net, &[first, over(second)]), same(1, 0, 0));
    // The same patch again, also from another corner.
    assert_eq!(refusal(&net, &[first, second, first]), same(2, 0, 0));
    let mut turned = first;
    turned[..9].rotate_left(3);
    assert_eq!(refusal(&net, &[first, turned]), same(1, 0, 0));
    // A third patch at the shared side, under it.
    let mut three = net.to_vec();
    three.extend(
        points(0.9)[10..]
            .iter()
            .map(|p| Point3::new(p.x, p.y, p.z - 1.)),
    );
    let third = second.map(|i| if i < 10 { i } else { i + 6 });
    assert_eq!(refusal(&three, &[first, second, third]), same(2, 0, 1));
    // The same places by other numbers, with a zero of the other sign.
    let mut twins = net.to_vec();
    twins.extend(net.map(|p| Point3::new(p.x, p.y, if p.z == 0. { -0. } else { p.z })));
    let apart = [first, second.map(|i| i + 16)];
    written(&twins, &apart, SLOTS, Edition::Third);
    assert_eq!(refusal(&twins, &[first, over(apart[1])]), same(1, 0, 0));
}

#[test]
fn patches_that_meet_along_two_sides_are_refused_and_a_folded_one_is_written() {
    let mut net = points(0.9).to_vec();
    net.push(Point3::new(1., 1., -0.9));
    let two = |patch, other| CubicCause::TwoSides { patch, other };
    // The patch turned over, and a pillow: the same border with another centre. The reader finds
    // the triangles at the corners back to back.
    let mut under = over(PATCHES[0]);
    assert_eq!(refusal(&net, &[PATCHES[0], under]), two(1, 0));
    under[9] = 16;
    assert_eq!(refusal(&net, &[PATCHES[0], under]), two(1, 0));
    // Its last side goes back over its first.
    let joined = [0, 1, 2, 3, 4, 4, 3, 2, 1, 9];
    assert_eq!(refusal(&net, &[joined]), two(0, 0));
    // One side that goes out and comes back is no such thing.
    let folded = [0, 1, 1, 0, 4, 5, 6, 7, 8, 9];
    let got = written(&net, &[folded], SLOTS, Edition::Fourth);
    assert!(got.deviation.mm() <= 0.01);
}

#[test]
fn a_side_drawn_to_a_point_is_refused_and_a_pole_named_twice_is_written() {
    let net = points(0.9);
    let side = |from: usize| {
        let mut row = PATCHES[1];
        for k in 1..4 {
            row[(from + k) % 9] = row[from];
        }
        row
    };
    for (k, from) in [0, 3, 6].into_iter().enumerate() {
        assert_eq!(
            refusal(&net, &[PATCHES[0], side(from)]),
            CubicCause::Collapsed { patch: 1, side: k }
        );
    }
    // Four numbers for one place.
    let mut drawn = net;
    for k in 4..7 {
        drawn[k] = drawn[3];
    }
    assert_eq!(
        refusal(&drawn, &PATCHES[..1]),
        CubicCause::Collapsed { patch: 0, side: 1 }
    );
    let mut doubled = PATCHES[0];
    doubled[5] = doubled[4];
    let got = written(&net, &[doubled], SLOTS, Edition::Third);
    assert!(got.deviation.mm() <= 0.01);
}

/// The reader counts three corners for a patch before it welds them.
#[test]
fn more_patches_than_the_reader_takes_are_refused() {
    let rows = vec![PATCHES[0]; scx_step::tessellated::MAX_VERTICES / 3 + 1];
    let err = write(&points(0.9), &rows, AROUND, Edition::Third).unwrap_err();
    let many = CubicCause::TooMany(scx_step::tessellated::Counted::Triangles);
    assert_eq!(err, WriteError::Cubic(many));
    assert_eq!(err.kind(), ErrorKind::Exhausted);
}
