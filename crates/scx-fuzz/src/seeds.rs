// Written for solidcorex. Apache-2.0.
//! The files a run starts from: test files of `scx-step` already in the repository, and one file
//! scx writes itself.

use std::path::Path;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::pmi::{
    AffectedPlane, Allowed, AngleSide, Applies, Bound, Cell, Compartment, Datum, DatumModifier,
    DatumRef, Dimension, DimensionModifier, Format, Formats, General, Item, Limit, Limits,
    Location, Material, Measured, Note, NoteOn, On, PerUnit, Pmi, Principle, Projection, Qualifier,
    Range, Record, Runout, RunoutReference, Size, Standard, Tolerance, ToleranceKind,
    ToleranceModifier, Unit, Zone, ZoneDirection, ZoneWithDatum,
};
use scx_step::write::{Body, Part, WriteOptions, write};

/// The files, under `crates/scx-step/tests/data/`. Each is this project's own: SolidCraft's
/// people or tools wrote it by hand, from formulas or with the kernel (the `NOTICE` beside them,
/// or the test that reads it, says which). `curve_warnings_block.step` is not here, as its part comes from another
/// project's data set, nor are the two files over [`MAX_INPUT`](crate::mutate::MAX_INPUT).
pub const FILES: &[&str] = &[
    "b19_cr_edgetol_0001.step",
    "b19_cylinders_offset_by_a_strip.step",
    "b19_net_steps_back_within_tolerance.step",
    "b19_swept_tube_last_wall.step",
    "b19_torus_patch_and_rest.step",
    "b19_torus_patch_and_rest_revolved.step",
    "b19_tube_windows_covering_every_angle.step",
    "bent_strip_micrometre_cuts.step",
    "block_bore_rim_edge_without_curve.step",
    "block_edge_off_its_face.step",
    "cone_band_rims_same_winding.step",
    "cone_band_split_rim_same_winding.step",
    "cylinder_placed.step",
    "cylinder_rim_off_its_wall.step",
    "cylinder_rim_two_edges_at_spline_seam.step",
    "cylinder_spline_rims.step",
    "grooved_shaft_one_cylinder_face.step",
    "grooved_shaft_without_outer_bound.step",
    "hole_round_revolved.step",
    "rounded_disc_cut_vertices_off.step",
    "spindle_pin_end_in_halves.step",
    "spline_tube_top_vertex_off_seam.step",
    "stepped_block_lens.step",
    "stepped_block_plain.step",
    "stepped_block_wide_lens.step",
    "synthetic-step/cr_mix_0054.step",
    "synthetic-step/cr_mix_0076.step",
    "synthetic-step/cr_plate_0012.step",
    "synthetic-step/cr_plate_0014.step",
    "synthetic-step/cr_shaft_0000.step",
    "synthetic-step/cr_shaft_0002.step",
    "synthetic-step/cr_spline_block_0020.step",
    "synthetic-step/cr_spline_block_0022.step",
    "synthetic-step/cr_washer_0006.step",
    "synthetic-step/cr_washer_0008.step",
    "thread_crest_band.step",
    "tiny_knot_span_block.step",
    "tiny_rounds_coarse_tolerance.step",
    "torus_ring_flat_one_loop.step",
    "tube_fitted_edge_seam_vertex.step",
    "tube_patch_shorter_than_its_face.step",
    "washer.step",
];

/// The text of each of [`FILES`].
///
/// # Errors
///
/// The file that cannot be read.
pub fn files() -> Result<Vec<String>, String> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../scx-step/tests/data");
    FILES
        .iter()
        .map(|name| {
            let path = dir.join(name);
            std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))
        })
        .collect()
}

/// A block with product data as scx writes it: no test file in the repository holds any. The
/// data covers what the reader tells apart (datums on a face and an edge, sizes, distances, an
/// angle, deviations and a fit, and tolerances with and without datums); its values mean nothing.
///
/// # Errors
///
/// What the block or its writing was refused for.
pub fn product_data() -> Result<String, String> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("no frame")?;
    let size = [40.0, 30.0, 10.0].map(Length::from_mm);
    let made = scx_make::block(&frame, size, &mut cx).map_err(|e| format!("{e:?}"))?;
    let block = made.body;
    let on = |item| On { body: 0, item };
    let faces: Vec<On> = block.faces().map(|f| on(Item::Face(f.id()))).collect();
    let edges: Vec<On> = block.edges().map(|e| on(Item::Edge(e.id()))).collect();
    let corners: Vec<On> = block.vertices().map(|v| on(Item::Vertex(v.id()))).collect();
    let of = |v: &[On], i: usize| v.get(i).cloned().into_iter().collect::<Vec<On>>();
    let datum = |letters: &str, items| Datum {
        letters: letters.to_owned(),
        items,
    };
    let distance = |location, from, to| Measured::Distance { location, from, to };
    let dimension = |measured, value, limits, qualifier, datum: Option<&str>| Dimension {
        limits,
        qualifier,
        datum: datum.map(str::to_owned),
        ..Dimension::new(measured, value)
    };
    let inches = Some(Format {
        unit: Some(Unit::Inch),
        ..Format::new(1, 3)
    });
    let limit = |value| {
        Some(Limit {
            value,
            format: inches,
        })
    };
    let to = |letters: &str, material: Option<Material>| {
        Compartment::from(DatumRef {
            modifiers: material.into_iter().map(DatumModifier::from).collect(),
            ..DatumRef::new(letters)
        })
    };
    let tolerance = |kind, zone, material: Option<Material>, datums, items| Tolerance {
        name: "F".to_owned(),
        zone,
        modifiers: material.into_iter().map(ToleranceModifier::from).collect(),
        datums,
        ..Tolerance::new(kind, 0.1, items)
    };
    let all_over = || {
        let kind = ToleranceKind::SurfaceProfile;
        tolerance(kind, Zone::Width, None, vec![to("A", None)], Vec::new())
    };
    let pmi = Pmi {
        standard: Some(Standard::Asme2009),
        targets: Vec::new(),
        on_targets: Vec::new(),
        datums: vec![datum("A", of(&faces, 0)), datum("B", of(&edges, 0))],
        dimensions: vec![
            dimension(
                Measured::Size {
                    size: Size::Diameter,
                    items: of(&faces, 1),
                },
                10.0,
                None,
                None,
                Some("C"),
            ),
            dimension(
                distance(Location::Linear, of(&faces, 2), of(&faces, 3)),
                30.0,
                Some(Limits::Fit {
                    deviation: "h".to_owned(),
                    grade: "7".to_owned(),
                }),
                None,
                None,
            ),
            dimension(
                distance(Location::Linear, of(&edges, 1), of(&corners, 0)),
                10.0,
                Some(Limits::Deviations {
                    upper: 0.1,
                    lower: -0.05,
                }),
                None,
                None,
            ),
            dimension(
                Measured::Angle {
                    from: of(&faces, 0),
                    to: of(&faces, 2),
                },
                1.5,
                None,
                Some(Qualifier::Theoretical),
                None,
            ),
            // What a dimension says beside those: its path, its range, its formats, its words.
            Dimension {
                path: of(&edges, 2),
                bound: Some(Bound::Average),
                limits: Some(Limits::Deviations {
                    upper: 0.254,
                    lower: -0.254,
                }),
                range: Some(Range {
                    lower: limit(25.146),
                    upper: limit(25.654),
                }),
                formats: Formats {
                    value: inches,
                    upper: inches,
                    lower: inches,
                },
                principle: Some(Principle::Envelope),
                qualifier: Some(Qualifier::Auxiliary),
                modifiers: vec![
                    DimensionModifier::Statistical,
                    DimensionModifier::Other("as built".to_owned()),
                ],
                ..Dimension::new(
                    Measured::Size {
                        size: Size::CurveLength,
                        items: of(&edges, 3),
                    },
                    25.4,
                )
            },
            Dimension::new(
                Measured::Size {
                    size: Size::Angle(AngleSide::Small),
                    items: of(&faces, 4),
                },
                0.5,
            ),
        ],
        tolerances: vec![
            tolerance(
                ToleranceKind::Flatness,
                Zone::Width,
                None,
                Vec::new(),
                of(&faces, 0),
            ),
            tolerance(
                ToleranceKind::Position,
                Zone::Diameter,
                Some(Material::Maximum),
                vec![to("A", None), to("B", Some(Material::Least))],
                of(&faces, 1),
            ),
            // What a tolerance says beside those: its zone, its unit, its shift and its elements.
            Tolerance {
                zone: Zone::NonUniform,
                non_uniform: true,
                projected: vec![Projection {
                    length_mm: 5.0,
                    offset_mm: Some(-1.5),
                    from: of(&faces, 2),
                }],
                zone_with_datum: Some(ZoneWithDatum {
                    direction: ZoneDirection::OrientedAngular(0.5),
                    datums: vec![to("B", None)],
                }),
                runout: vec![Runout {
                    angle_rad: 0.25,
                    reference: Some(RunoutReference {
                        name: "from".to_owned(),
                        description: None,
                        relating: of(&faces, 3),
                        related: of(&faces, 4),
                    }),
                }],
                affected_planes: vec![AffectedPlane::Plane(frame)],
                modifiers: vec![ToleranceModifier::EachRadialElement],
                per_unit: Some(PerUnit::Rectangle(5.0, 6.0)),
                unequal_mm: Some(0.02),
                element_sizes: vec![2, 1],
                ..Tolerance::new(
                    ToleranceKind::SurfaceProfile,
                    0.2,
                    faces.iter().take(3).cloned().collect(),
                )
            },
        ],
        notes: vec![
            Note::new("SRFMRR\\w\\w\\w0.8 / Ra 1.6", NoteOn::Part),
            Note::new("WLDFNN\\w\\w\\w\u{25fa}", NoteOn::Items(of(&faces, 1))),
            Note::new("2X\nDEBURR", NoteOn::Record(Record::Tolerance(0))),
        ],
        general: vec![General {
            cells: vec![Cell {
                class: "m".to_owned(),
                of: Applies::Decimals(2),
                limits: Some(Allowed::Length {
                    lower: -0.1,
                    upper: 0.1,
                }),
                text: "of a cell".to_owned(),
            }],
            ..General::new("ISO 2768-1", "m")
        }],
        overall: vec![all_over()],
        unspecified: vec![all_over()],
        surfaces: Vec::new(),
    };
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Block", &block)],
        children: Vec::new(),
        pmi,
        ..Part::default()
    };
    let opts = WriteOptions::default().without_validation();
    let made = write(&[part], 0, &opts, &mut cx).map_err(|e| format!("{e:?}"))?;
    Ok(made.into_parts().0.text)
}

/// Every seed: [`files`] and [`product_data`].
///
/// # Errors
///
/// Theirs.
pub fn all() -> Result<Vec<String>, String> {
    let mut v = files()?;
    v.push(product_data()?);
    Ok(v)
}
