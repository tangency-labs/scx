// Written for solidcorex.
//! A mesh beside a body this crate wrote. The writer has no tessellated form, so the mesh is
//! added to the written file, in a representation of its own related to the body's as the same
//! shape, as other systems give a part both exactly and as a mesh.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::Import;
use scx_step::write::{Body, WriteOptions, write_bodies};

use crate::fixture::*;

/// The entity ids of `data` moved up by `by`.
fn moved_up(data: &str, by: u64) -> String {
    let mut parts = data.split('#');
    let mut t = parts.next().unwrap().to_owned();
    for part in parts {
        let end = part.find(|c: char| !c.is_ascii_digit()).unwrap();
        let id: u64 = part[..end].parse().unwrap();
        t += &format!("#{}{}", id + by, &part[end..]);
    }
    t
}

fn body_volume(got: &Import) -> f64 {
    let plain = &mut PlainCx::new();
    let doc = Document::default();
    let cx = &mut plain.cx(&doc);
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    assert_eq!((got.built.len(), got.unbuilt.len()), (1, 0));
    mass(
        &got.built[0].body,
        &spec,
        cx.scratch,
        &mut cx.budget(),
        cx.stop,
    )
    .unwrap()
    .volume
}

#[test]
fn a_written_body_reads_the_same_with_its_mesh_beside_it() {
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        Vec3::new(1., 0., 0.),
    )
    .unwrap();
    let size = [1., 2., 3.].map(Length::from_mm);
    let body = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let text = write_bodies(
        "part",
        &[Body::new("Box", &body)],
        &WriteOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .into_parts()
    .0
    .text;

    // What is written has no mesh, and nothing says it has.
    let alone = read_file(&text);
    assert!(alone.meshes.is_empty() && alone.read.products.meshes.is_empty());
    near(body_volume(&alone), 6., 1e-9);

    let ex = parse(&text).unwrap().exchange;
    let solid = alone.read.bodies[0].entity;
    let shape = alone.read.bodies[0].representation.unwrap();
    let context = ex.get(shape).unwrap().params()[2].as_ref_id().unwrap();
    let up = ex.instances().map(|(id, _)| id).max().unwrap();
    let mesh = moved_up(&box_of_faces(|_| [0.; 3]), up).replace("),$);", &format!("),#{solid});"))
        + &format!(
            "#{}=TESSELLATED_SHAPE_REPRESENTATION('',(#{}),#{context});\
             #{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{shape},#{});",
            up + 90,
            up + 10,
            up + 91,
            up + 90
        );
    let end = text.rfind("ENDSEC;").unwrap();
    let both = read_file(&format!("{}{mesh}\n{}", &text[..end], &text[end..]));

    // The body is as without the mesh: the same entity, number, place and volume.
    let entities = |i: &Import| i.read.bodies.iter().map(|b| b.entity).collect::<Vec<_>>();
    assert_eq!(entities(&both), entities(&alone));
    assert_eq!(both.read.products.placed, alone.read.products.placed);
    assert_eq!(both.read.report.warnings, alone.read.report.warnings);
    near(body_volume(&both), 6., 1e-9);

    // The mesh stands for it, in the same place.
    let [got] = &both.meshes[..] else {
        panic!("{:?}", both.meshes)
    };
    assert_eq!((got.entity, got.link), (up + 10, Some(solid)));
    let m = got.mesh.as_ref().unwrap();
    assert_eq!(m.closed, Ok(()));
    near(volume(m), 6., 1e-9);
    let (body, mesh) = (&both.read.products.placed, &both.read.products.meshes);
    assert_eq!((body.len(), mesh.len()), (1, 1));
    assert_eq!(
        (mesh[0].instance, mesh[0].world),
        (body[0].instance, body[0].world)
    );
}
