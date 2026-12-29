// Written for solidcorex. Apache-2.0.
//! Sweeps on output (issue 705). Start from what the import hands the caller.

use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_p21::part42::geom::Swept;
use scx_step::write::{
    Child, FileNames, Omitted, Part, Sweep, SweepCause, WriteError, plan, write, write_files,
};

use crate::export;

use super::*;

fn supplied(text: &str) -> (Brep, Sweep) {
    let ex = exchange(text);
    let mut got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let built = got.built.remove(0);
    let source = *built.source_solid.unwrap();
    let sweep = Sweep {
        source,
        exchange: ex.into(),
        context: got.read.bodies[0].context,
    };
    (built.body, sweep)
}

/// One construction with its own face. No copy of the input's representation
/// or second body. Compare the whole boundary as well as independent formulas.
fn round_trip(text: &str, kind: &str, volume: f64, area: f64, centre: [f64; 3]) -> Solid {
    let (body, sweep) = supplied(text);
    let opts = WriteOptions::default().with_sweep(0, 0, sweep);
    let out = run(|cx| write_bodies("part", &[Body::new(NAME, &body)], &opts, cx)).unwrap();
    assert!(out.omitted.is_empty(), "{:?}", out.omitted);
    assert!(out.faces[0][0].is_empty());
    let file = out.into_parts().0;
    let ex = exchange(&file.text);
    let count = |k| ex.instances().filter(|(_, e)| e.name() == k).count();
    assert_eq!(count("CSG_SHAPE_REPRESENTATION"), 1);
    assert_eq!(count(kind), 1);
    assert_eq!(count("ADVANCED_FACE"), 1);
    for other in [
        "MANIFOLD_SOLID_BREP",
        "SHELL_BASED_SURFACE_MODEL",
        "CSG_SOLID",
        EXTRUDED,
        REVOLVED,
    ] {
        assert_eq!(count(other), 0);
    }
    let got = read(&file.text);
    assert!(got.unbuilt.is_empty() && got.read.skipped.is_empty());
    let [built] = &got.built[..] else {
        panic!("expected one sweep")
    };
    assert_eq!(built.name, NAME);
    assert!(built.body.same_content(&body));
    let m = measure(&built.body);
    near(m.volume, volume, volume, "volume");
    near(m.area, area, area, "area");
    near(
        m.centroid().unwrap().distance(Point3::from_array(centre)),
        0.,
        100.,
        "centre",
    );
    built.source_solid.as_ref().unwrap().solid
}

#[test]
fn the_trimmed_outline_and_its_round_hole_become_one_swept_face() {
    // The lines extend beyond the rectangle. Only their trims bound the area.
    let mut d = Draft::new(PLAIN);
    let corners = [[0., 0.], [10., 0.], [10., 20.], [0., 20.]];
    let sides = [0, 1, 2, 3].map(|i| (d.side(corners[i], corners[(i + 1) % 4]), true));
    let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
    let circle = d.circle([5., 10.], 3.);
    let hole = d.boundary("BOUNDARY_CURVE", &[(circle, false)]);
    let area = d.area(&[hole, outer]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, area, UP, 30.);
    let plate = 200. - 9. * PI;
    let solid = round_trip(
        &part(Unit::Mm, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        30. * plate,
        2. * plate + 30. * (60. + 6. * PI),
        [5., 10., 15.],
    );
    assert!(matches!(
        solid,
        Solid::Extruded {
            swept: Swept::Face(_),
            depth: 30.,
            ..
        }
    ));
}

#[test]
fn a_placed_face_in_inches_keeps_its_position_and_depth_in_millimetres() {
    let place = Place {
        at: [3., -2., 4.],
        z: [1., 0., 0.],
        x: [0., 1., 0.],
    };
    let mut d = Draft::new(place);
    let corners = [[0., 0.], [1., 0.], [1., 2.], [0., 2.]].map(|p| d.point(p));
    let outline = d.add(&format!("POLY_LOOP('',({}))", Draft::refs(&corners)));
    let face = d.face("FACE_SURFACE", &[outline]);
    let records = place.records() + &d.extruded("EXTRUDED_FACE_SOLID", face, UP, 3.);
    let inch = Unit::Inch.mm();
    let solid = round_trip(
        &part(Unit::Inch, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        6. * inch * inch * inch,
        22. * inch * inch,
        [4.5 * inch, -1.5 * inch, 5. * inch],
    );
    let Solid::Extruded {
        depth, direction, ..
    } = solid
    else {
        panic!("extrusion")
    };
    near(depth, 3. * inch, inch, "depth");
    assert_eq!(direction, place.z);
}

#[test]
fn the_depth_of_an_oblique_extrusion_is_along_its_direction() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(0., [10., 20.]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, of, leaning(), 30.);
    let height = 30. * sin(60.0f64.to_radians());
    // The pair of 20 mm sides sweep rectangles. The other pair lean with the path.
    round_trip(
        &part(Unit::Mm, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        200. * height,
        1600. + 20. * height,
        [12.5, 10., height / 2.],
    );
}

#[test]
fn a_full_turn_has_no_end_caps() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(5., [5., 20.]);
    let records = PLAIN.records() + &d.revolved(REVOLVED, of, Y, TAU);
    round_trip(
        &part(Unit::Mm, "#40", &records),
        "REVOLVED_FACE_SOLID",
        1500. * PI,
        750. * PI,
        [0., 10., 0.],
    );
}

#[test]
fn a_quarter_turn_in_degrees_keeps_the_axis_and_both_caps() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(5., [5., 20.]);
    let records = PLAIN.records() + &d.revolved(REVOLVED, of, Y, 90.);
    let text = degrees(&part(Unit::Mm, "#40", &records), "0.017453292519943295");
    // A quarter of a tube with radii 5 and 10, plus the two 5 by 20 caps.
    let offset = (1000. - 125.) / 3. / (75. * PI / 4.);
    let solid = round_trip(
        &text,
        "REVOLVED_FACE_SOLID",
        375. * PI,
        187.5 * PI + 200.,
        [offset, 10., -offset],
    );
    let Solid::Revolved {
        angle,
        swept: Swept::Face(_),
        ..
    } = solid
    else {
        panic!("revolution")
    };
    near(angle, FRAC_PI_2, PI, "angle");
}

fn box_sweep() -> (Brep, Sweep) {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(0., [10., 20.]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, of, UP, 30.);
    supplied(&part(Unit::Mm, "#40", &records))
}

#[test]
fn a_move_a_missing_profile_or_a_named_face_keeps_the_ordinary_file() {
    let (body, sweep) = box_sweep();
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&Affine::translation(Vec3::new(50., 0., 0.)), &doc)
        .unwrap();
    let moved = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut lost = sweep.clone();
    lost.exchange = Exchange::default().into();
    let named = WriteOptions::default().naming_faces(body.faces().take(1).map(|f| FaceName {
        part: 0,
        body: 0,
        face: f.id(),
        name: "datum face".to_owned(),
    }));
    for (b, request, plain, cause) in [
        (
            &moved,
            sweep.clone(),
            WriteOptions::default(),
            SweepCause::Mismatch,
        ),
        (&body, lost, WriteOptions::default(), SweepCause::Unverified),
        (&body, sweep, named, SweepCause::BoundaryNeeded),
    ] {
        let parts = [Part {
            bodies: vec![Body::new(NAME, b)],
            ..Part::default()
        }];
        let ordinary = run(|cx| write(&parts, 0, &plain, cx))
            .unwrap()
            .into_parts()
            .0
            .text;
        assert!(ordinary.contains("MANIFOLD_SOLID_BREP"));
        let opts = plain.with_sweep(0, 0, request);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.omitted, out.omitted);
        assert_eq!(out.omitted, [(0, Omitted::Sweep { body: 0, cause })]);
        assert_eq!(out.into_parts().0.text, ordinary);
    }
}

#[test]
fn two_occurrences_share_one_sweep_in_the_part_and_in_its_own_file() {
    let turned = Frame::new(Point3::new(50., 0., 0.), Vec3::Z, Vec3::Y).unwrap();
    let (body, sweep) = box_sweep();
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD), Child::new(1, turned)],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new(NAME, &body)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().with_sweep(1, 0, sweep.clone());
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(out.omitted.is_empty());
    let got = read(&out.into_parts().0.text);
    let [built] = &got.built[..] else {
        panic!("one sweep for both placements")
    };
    assert!(built.body.same_content(&body));
    let centre = measure(&built.body).centroid().unwrap();
    let mut placed: Vec<_> = got
        .read
        .products
        .placements_of(built.entity)
        .map(|p| p.world.placed().unwrap().apply(centre))
        .collect();
    placed.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(placed.len(), 2);
    assert!(placed[0].distance(Point3::new(5., 10., 15.)) < 1e-9);
    assert!(placed[1].distance(Point3::new(40., 5., 15.)) < 1e-9);

    // In the separate file the part is zero. Its missing body is still reported.
    let opts = opts.with_sweep(1, 1, sweep);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(files.structure.omitted.is_empty());
    let file = files.parts.into_iter().next().unwrap().written;
    assert_eq!(
        file.omitted,
        [(
            0,
            Omitted::Sweep {
                body: 1,
                cause: SweepCause::NotABody
            }
        )]
    );
    let got = read(&file.into_parts().0.text);
    assert_eq!(got.built.len(), 1);
    assert!(got.built[0].body.same_content(&body));
}

/// Asked for as a sweep, the one body of `got`, the import of `ex`, is written as one and read the
/// same to the bit, with nothing corrected; or its faces go out as without the request, and why is
/// said.
pub(in super::super) fn never_another_body(ex: &Exchange, got: &Import, what: &str) {
    let b = &got.built[0];
    let sweep = Sweep {
        source: *b.source_solid.as_deref().unwrap(),
        exchange: ex.clone().into(),
        context: got.read.bodies[0].context,
    };
    let bodies = [Body::new(NAME, &b.body)];
    let to = |o: &WriteOptions| run(|cx| write_bodies("part", &bodies, o, cx)).unwrap();
    let out = to(&WriteOptions::default().with_sweep(0, 0, sweep));
    let left = out.omitted.clone();
    let text = out.into_parts().0.text;
    if left.is_empty() {
        let back = read(&text);
        let [is] = &back.built[..] else {
            panic!("{what}: {} bodies", back.built.len());
        };
        assert!(is.body.same_content(&b.body), "{what}");
        assert_eq!(
            (&is.notes[..], &is.raised[..]),
            (&[][..], &[][..]),
            "{what}"
        );
    } else {
        let [(0, Omitted::Sweep { body: 0, cause })] = left[..] else {
            panic!("{what}: {left:?}");
        };
        let known = matches!(cause, SweepCause::Mismatch | SweepCause::Unverified);
        assert!(known, "{what}: {cause:?}");
        assert_eq!(
            text,
            to(&WriteOptions::default()).into_parts().0.text,
            "{what}"
        );
    }
}

/// 360 degrees of a file whose degree is rounded is read as the whole turn. It is written as that,
/// not as the angle a hair beside it, which another reader could take for a slit or an overlap.
#[test]
fn a_whole_turn_of_a_rounded_degree_is_written_whole() {
    for degree in ["0.017453292519943295", "0.01745329252", "0.0174533"] {
        let mut d = Draft::new(PLAIN);
        let of = d.rectangle(5., [5., 20.]);
        let records = PLAIN.records() + &d.revolved(REVOLVED, of, Y, 360.);
        let solid = round_trip(
            &degrees(&part(Unit::Mm, "#40", &records), degree),
            "REVOLVED_FACE_SOLID",
            1500. * PI,
            750. * PI,
            [0., 10., 0.],
        );
        let Solid::Revolved { angle, written, .. } = solid else {
            panic!("revolution")
        };
        assert_eq!((angle, written), (TAU, TAU), "{degree}");
    }
}

fn left(cause: SweepCause) -> Omitted {
    Omitted::Sweep { body: 0, cause }
}

#[test]
fn a_scaled_a_mirrored_a_nudged_and_a_looser_body_keep_their_faces() {
    let (body, sweep) = box_sweep();
    let ask = |o: WriteOptions| o.with_sweep(0, 0, sweep.clone());
    export::changed_bodies(&body, &ask, &left(SweepCause::Mismatch));
}

#[test]
fn what_stands_on_the_boundary_of_a_sweep_keeps_it() {
    let (body, sweep) = box_sweep();
    let ask = |o: WriteOptions| o.with_sweep(0, 0, sweep.clone());
    export::boundary_kept(&body, &ask, &left(SweepCause::BoundaryNeeded));
}

#[test]
fn the_looks_the_material_and_the_measures_of_a_sweep_come_back() {
    let (body, sweep) = box_sweep();
    let ask = |o: WriteOptions| o.with_sweep(0, 0, sweep.clone());
    export::looks_and_measures(&body, &ask, "EXTRUDED_FACE_SOLID");
}

/// The construction of another body, from a file with the same entity numbers: one of the same
/// volume, area and height, one deeper by a hair, one the other way up, and one that is no sweep.
/// Each time the body that is there is written.
#[test]
fn the_sweep_of_another_body_is_not_written_for_this_one() {
    let (body, _) = box_sweep();
    let of = |[w, h]: [f64; 2], d, depth| {
        let mut draft = Draft::new(PLAIN);
        let of = draft.rectangle(0., [w, h]);
        let records = PLAIN.records() + &draft.extruded(EXTRUDED, of, d, depth);
        supplied(&part(Unit::Mm, "#40", &records)).1
    };
    let block = PLAIN.records() + "#40=BLOCK('',#30,10.,20.,30.);";
    let to = |o: &WriteOptions| {
        run(|cx| write_bodies("part", &[Body::new(NAME, &body)], o, cx)).unwrap()
    };
    let ordinary = to(&WriteOptions::default()).into_parts().0.text;
    for (other, cause) in [
        (of([20., 10.], UP, 30.), SweepCause::Mismatch),
        (of([10., 20.], UP, 30. + 1e-12), SweepCause::Mismatch),
        (of([10., 20.], [0., 0., -1.], 30.), SweepCause::Mismatch),
        (
            supplied(&part(Unit::Mm, "#40", &block)).1,
            SweepCause::NotSweep,
        ),
    ] {
        let out = to(&WriteOptions::default().with_sweep(0, 0, other));
        assert_eq!(out.omitted, [(0, left(cause))]);
        assert_eq!(out.into_parts().0.text, ordinary);
    }
}

/// Two bodies of one sweep stay two, a third that is not asked for keeps its faces, and where the
/// maps of the options name a body twice the primitive is taken and the sweep said.
#[test]
fn equal_sweeps_stay_two_bodies_beside_an_ordinary_one() {
    let (body, sweep) = box_sweep();
    let bodies = ["one", "two", "three"].map(|name| Body::new(name, &body));
    let mut opts = WriteOptions::default()
        .with_sweep(0, 0, sweep.clone())
        .with_sweep(0, 1, sweep.clone());
    let to = |o: &WriteOptions| run(|cx| write_bodies("part", &bodies, o, cx)).unwrap();
    let kinds = |text: &str| {
        let (ex, got) = (exchange(text), read(text));
        let mut out = Vec::new();
        for b in &got.built {
            let kind = ex.get(b.entity).unwrap().name();
            // The faces of an ordinary body are numbered as the file lists them.
            let is = kind != "EXTRUDED_FACE_SOLID" || b.body.same_content(&body);
            assert!(is, "{}", b.name);
            near(measure(&b.body).volume, 6000., 6000., &b.name);
            out.push((b.name.clone(), kind.to_owned()));
        }
        out.sort();
        out
    };
    let rows = |rows: [(&str, &str); 3]| rows.map(|(a, b)| (a.to_owned(), b.to_owned()));
    let out = to(&opts);
    assert_eq!(out.omitted, []);
    let want = [
        ("one", "EXTRUDED_FACE_SOLID"),
        ("three", "MANIFOLD_SOLID_BREP"),
        ("two", "EXTRUDED_FACE_SOLID"),
    ];
    assert_eq!(kinds(&out.into_parts().0.text), rows(want));

    // A primitive that is none: the body is not written by the sweep unasked.
    opts.primitives.insert((0, 0), sweep.source.solid);
    let out = to(&opts);
    let [(0, a), (0, b)] = &out.omitted[..] else {
        panic!("{:?}", out.omitted)
    };
    assert_eq!(*a, left(SweepCause::PrimitiveRequested));
    assert!(matches!(b, Omitted::Primitive { body: 0, .. }), "{b:?}");
    let want = [
        ("one", "MANIFOLD_SOLID_BREP"),
        ("three", "MANIFOLD_SOLID_BREP"),
        ("two", "EXTRUDED_FACE_SOLID"),
    ];
    assert_eq!(kinds(&out.into_parts().0.text), rows(want));
}

/// A trial on too little ends where that is spent: the ordinary file, to the byte, and why.
#[test]
fn a_spent_trial_keeps_the_ordinary_file() {
    let (body, sweep) = box_sweep();
    let doc = Document::default();
    let out = |limit: u64, opts: &WriteOptions| {
        let (stop, mut scratch) = (Stop::new(), Scratch::default());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        write_bodies("part", &[Body::new(NAME, &body)], opts, &mut cx).unwrap()
    };
    let plain = WriteOptions::default().without_validation();
    let opts = plain.clone().with_sweep(0, 0, sweep);
    let cause = SweepCause::Unverified;
    let mut enough = false;
    for limit in 0..400 {
        let got = out(limit, &opts);
        if got.omitted.is_empty() {
            enough = true;
            continue;
        }
        assert!(!enough, "{limit}: less was enough");
        assert_eq!(got.omitted, [(0, Omitted::Sweep { body: 0, cause })]);
        let ordinary = out(limit, &plain).into_parts().0.text;
        assert_eq!(got.into_parts().0.text, ordinary, "{limit}");
    }
    assert!(enough && !out(0, &opts).omitted.is_empty());
}

#[test]
fn a_stop_ends_the_trial_of_a_sweep() {
    let (body, sweep) = box_sweep();
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default()
        .without_validation()
        .with_sweep(0, 0, sweep);
    let got = write_bodies("part", &[Body::new(NAME, &body)], &opts, &mut cx);
    assert!(matches!(got, Err(WriteError::Cancelled)), "{got:?}");
}
