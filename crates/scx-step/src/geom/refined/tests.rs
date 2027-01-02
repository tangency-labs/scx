// Written for solidcorex. Apache-2.0.
//! Synthetic AP242 E2–E4 controls for #939. The strip's area alone cannot detect
//! a lost denominator. Compare parameters first, then test the resulting solid.

use std::fmt::Write as _;
use std::sync::Arc;

use super::*;
use crate::{
    BuildError, Note, ReadOptions, import,
    write::{Body, WriteOptions, write_bodies},
};
use scx_bodyq::{PointClass, classify_point};
use scx_brep::{
    Brep, Document, RegionId,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_p21::part42::geom::Surface;
use scx_p21::{parse, protocol::Ap242Edition, units::Units};

const HATS: &str = "
#901=LOCAL_B_SPLINE('',1,(1,2),(2,1));
#902=LOCAL_B_SPLINE('',1,(1,2,3),(1,1,1));
#903=LOCAL_B_SPLINE('',1,(2,3),(1,2));
#904=LOCAL_B_SPLINE('',1,(1,3),(2,1));
#905=LOCAL_B_SPLINE('',1,(1,3),(1,2));";

// Only the bottom row has the middle u hat: the line ends at v = 1/2.
// Its homogeneous centre is the mean of (0,0,0,1) and (20,0,0,2).
fn patch(scale: f64, z: f64) -> String {
    let (kind, centre, weights) = if scale == 0.0 {
        ("", 5.0, String::new())
    } else {
        let (s, m, t) = (scale, 1.5 * scale, 2.0 * scale);
        (
            "RATIONAL_",
            20.0 / 3.0,
            format!(",({s:.1},{m:.1},{t:.1},{s:.1},{t:.1},{s:.1},{t:.1})"),
        )
    };
    format!(
        "{HATS}
#910=CARTESIAN_POINT('',(0.,0.,{z:.1}));
#911=CARTESIAN_POINT('',({centre:.17},0.,{z:.1}));
#912=CARTESIAN_POINT('',(10.,0.,{z:.1}));
#913=CARTESIAN_POINT('',(0.,4.,{z:.1}));
#914=CARTESIAN_POINT('',(10.,4.,{z:.1}));
#915=CARTESIAN_POINT('',(0.,8.,{z:.1}));
#916=CARTESIAN_POINT('',(10.,8.,{z:.1}));
#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',
(#901,#902,#903,#904,#905,#904,#905),(#901,#901,#901,#902,#902,#903,#903),
(0.,0.5,1.),(0.,0.5,1.),(#910,#911,#912,#913,#914,#915,#916),
(1.,1.,1.,1.,1.,1.,1.),.INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)){weights});"
    )
}

fn file(data: &str, edition: u8) -> Exchange {
    parse(&format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');
FILE_NAME('test','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {edition} 1 4 }}'));
ENDSEC;DATA;{data}
ENDSEC;END-ISO-10303-21;"
    ))
    .unwrap()
    .exchange
}

/// The surface `surface` of the face `face` and what is lost of it.
fn on_face(
    ex: &Exchange,
    reader: &mut Reader<'_>,
    face: u64,
    surface: u64,
    rec: &mut Recognize<'_>,
) -> std::result::Result<(Arc<Surface>, Option<Note>), BuildError> {
    let (read, given) = Locals::default().on_face(ex, reader, face, surface, rec)?;
    Ok((read, given.note))
}

fn read(ex: &Exchange, tol: f64) -> std::result::Result<NurbsSurface<3>, BuildError> {
    let mut reader = Reader::new(ex, Units::default());
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(tol)).unwrap(),
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::unlimited(),
        stop: &Stop::new(),
    };
    let (s, loss) = on_face(ex, &mut reader, 42, 920, &mut rec)?;
    assert!(matches!(loss, Some(Note::LocalRefinementLost {
            face: 42, surface: 920, grid: [3, 3], moved
        }) if moved <= tol));
    let Surface::BSpline(b) = &*s else {
        panic!("expected a net before recognition")
    };
    Ok(super::super::nurbs(b).unwrap())
}

/// The common grid of the functions `ids` along an axis with `knots`.
fn grid(ex: &Exchange, ids: &[u64], knots: &[f64], domain: [f64; 2]) -> Result<Grid> {
    let reals = |x: &[f64]| x.iter().copied().map(Param::Real).collect::<Vec<_>>();
    let functions: Vec<_> = ids.iter().map(|id| ex.get(*id).unwrap()).collect();
    let mut axis = Axis::new(&reals(knots), &Param::List(reals(&domain)), functions[0])?;
    for f in functions {
        axis.include(f)?;
    }
    axis.grid()
}

/// `count` knots from 0 to 1, as a file has them.
fn even(count: usize) -> String {
    let last = (count - 1) as f64;
    let knots = (0..count).map(|i| format!("{:?}", i as f64 / last));
    format!("({})", knots.collect::<Vec<_>>().join(","))
}

fn at(n: &NurbsSurface<3>, u: f64, v: f64) -> P3 {
    n.point([u, v], [Approach::Above; 2]).unwrap()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{a} vs {b}");
}

#[test]
fn same_parameters_as_an_ordinary_rational_surface_before_recognition() {
    let plain = "#930=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#910,#915),(#912,#916)),
.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)
GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(2.,2.)))
REPRESENTATION_ITEM('') SURFACE());";
    for edition in [3, 4, 7] {
        for scale in [1.0, 3.0] {
            let ex = file(&format!("{}{plain}", patch(scale, 0.0)), edition);
            let expanded = read(&ex, 1e-7).unwrap();
            let ordinary = Reader::new(&ex, Units::default()).surface(930).unwrap();
            let Surface::BSpline(b) = &*ordinary else {
                panic!()
            };
            let reference = super::super::nurbs(b).unwrap();
            for u in [0.0, 0.125, 1.0 / 3.0, 0.5, 0.75, 1.0] {
                for v in [0.0, 0.25, 0.5, 0.875, 1.0] {
                    let p = at(&expanded, u, v);
                    for (a, b) in p.into_iter().zip(at(&reference, u, v)) {
                        close(a, b);
                    }
                    close(p[0], 20.0 * u / (1.0 + u));
                    close(p[1], 8.0 * v);
                    close(p[2], 0.0);
                }
            }
        }
    }
}

#[test]
fn an_affine_patch_and_the_surviving_terms_of_a_truncated_corner() {
    let affine = read(&file(&patch(0.0, 0.0), 3), 0.0).unwrap();
    // Truncate (1-u)(1-v) by removing its lower-left fine hat. Keep
    // both half terms and the quarter term. Lift only the new fine point.
    let data = format!(
        "{HATS}
#910=CARTESIAN_POINT('',(0.,0.,2.));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#912=CARTESIAN_POINT('',(10.,0.,0.));
#913=CARTESIAN_POINT('',(0.,8.,0.));
#914=CARTESIAN_POINT('',(10.,8.,0.));
#920=LOCALLY_REFINED_SPLINE_SURFACE('',(#901,#901,#902,#902,#905,#904,#905),
(#901,#902,#901,#902,#904,#905,#905),(0.,0.5,1.),(0.,0.5,1.),
(#910,#911,#911,#911,#912,#913,#914),(1.,0.5,0.5,0.25,1.,1.,1.),
.NOT_TESTED.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)));"
    );
    let truncated = read(&file(&data, 7), 0.0).unwrap();
    for u in [0.0, 0.25, 0.5, 0.75, 1.0] {
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let [x, y, z] = at(&affine, u, v);
            close(x, 10.0 * u);
            close(y, 8.0 * v);
            close(z, 0.0);
            let p = at(&truncated, u, v);
            close(p[0], x);
            close(p[1], y);
            close(
                p[2],
                2.0 * (1.0 - 2.0 * u).max(0.0) * (1.0 - 2.0 * v).max(0.0),
            );
        }
    }
    close(at(&affine, 1.0, 0.0)[0] * at(&affine, 0.0, 1.0)[1], 80.0);
}

#[test]
fn malformed_support_weights_partition_rounding_and_grid_limits() {
    let p = patch(1.0, 0.0);
    for (bad, cause) in [
        (p.replace("(1,2,3)", "(1,2,4)"), Fault::Support),
        (p.replace("(1,2),(2,1)", "(1,2),(2,2)"), Fault::Support),
        (p.replace("1.0,1.5,2.0", "1.0,0.0,2.0"), Fault::Weight),
        (
            p.replace("(1.,1.,1.,1.,1.,1.,1.)", "(1.,1.,1.,0.5,1.,1.,1.)"),
            Fault::Scaling,
        ),
        (
            p.replace(".LR_B_SPLINE.", ".TORN_B_SPLINE."),
            Fault::Unsupported,
        ),
        (
            p.replace("((0.,1.),(0.,1.))", "((0.,2.),(0.,1.))"),
            Fault::Support,
        ),
    ] {
        assert!(
            matches!(read(&file(&bad, 3), 1e-7), Err(BuildError::LocalSpline {
                face: 42, surface: 920, entity_name: RATIONAL, cause: c, ..
            }) if c == cause),
            "{bad}"
        );
    }
    assert!(matches!(
        read(&file(&p, 3), 0.0),
        Err(BuildError::LocalSpline {
            cause: Fault::Rounding,
            ..
        })
    ));
    assert_eq!(work([64, 64], 16), Ok(65_536));
    assert_eq!(work([64, 65], 4), Err(Fault::Size));
    assert_eq!(work([64, 64], 17), Err(Fault::Size));
    assert_eq!(work([usize::MAX, 2], 4), Err(Fault::Size));
    assert_eq!(work([2, 2], usize::MAX), Err(Fault::Size));
}

#[test]
fn size_work_and_stop_are_checked_before_expansion() {
    // The oversized input also has invalid knots. Refuse its size before
    // building either axis, even if a zero-length axis conceals the product.
    let p = patch(1.0, 0.0);
    let many = format!("({}1.)", "0.,".repeat(64));
    let large = file(&p.replace("(0.,0.5,1.)", &many), 3);
    assert!(matches!(
        read(&large, 1e-7),
        Err(BuildError::LocalSpline {
            cause: Fault::Size,
            ..
        })
    ));
    assert_eq!(work([usize::MAX, 0], 4), Err(Fault::Support));
    let ex = file(&p, 3);
    let mut reader = Reader::new(&ex, Units::default());
    let stop = Stop::new();
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        kind: crate::geom::KIND,
        rims: Vec::new(),
        ends: crate::geom::Ends::EACH,
        hull: None,
        budget: &mut Budget::new(62),
        stop: &stop,
    };
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Exhausted(_))
    ));
    assert_eq!(rec.budget.used(), 63);
    stop.set();
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Cancelled)
    ));
    assert_eq!(rec.budget.used(), 63);
}

#[test]
fn a_free_local_surface_is_not_silently_consumed() {
    let patch = patch(1.0, 0.0);
    let ex = file(&patch, 3);
    let warnings = crate::unused::warnings(&ex, &crate::unused::Taken::default());
    assert!(matches!(&warnings[..], [crate::ImportWarning::Unused {
            what, count: 1, first: 920
        }] if what == "surfaces"));
}

/// The same four control points in both orders of the component records.
/// Only the local component carries the form, even for the rational subtype.
fn complex_patch(rational: bool, bounded_first: bool) -> String {
    let mut parts = vec![
        "BOUNDED_SURFACE()",
        "GEOMETRIC_REPRESENTATION_ITEM()",
        "LOCALLY_REFINED_SPLINE_SURFACE((#901,#902,#901,#902),(#901,#901,#902,#902),
         (0.,1.),(0.,1.),(#910,#911,#912,#913),(1.,1.,1.,1.),
         .INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)))",
    ];
    if rational {
        parts.push("RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE((1.,2.,1.,2.))");
    }
    if !bounded_first {
        parts.reverse();
    }
    format!(
        "#901=LOCAL_B_SPLINE('',1,(1,2),(2,1));
#902=LOCAL_B_SPLINE('',1,(1,2),(1,2));
#910=CARTESIAN_POINT('',(0.,0.,0.));
#911=CARTESIAN_POINT('',(10.,0.,0.));
#912=CARTESIAN_POINT('',(0.,8.,0.));
#913=CARTESIAN_POINT('',(10.,8.,0.));
#920=({} REPRESENTATION_ITEM('') SURFACE());",
        parts.join(" ")
    )
}

#[test]
fn a_free_complex_local_surface_is_counted_once_in_either_order() {
    for rational in [false, true] {
        for bounded_first in [true, false] {
            let ex = file(&complex_patch(rational, bounded_first), 3);
            let kind = if rational { RATIONAL } else { LOCAL };
            let first = if bounded_first {
                "BOUNDED_SURFACE"
            } else {
                kind
            };
            assert_eq!(ex.get(920).unwrap().name(), first);
            assert_eq!(
                crate::unused::warnings(&ex, &crate::unused::Taken::default()),
                [crate::ImportWarning::Unused {
                    what: "surfaces".into(),
                    count: 1,
                    first: 920,
                }]
            );
        }
    }
}

/// Another component could say something else about the surface. None is passed over.
#[test]
fn every_component_of_a_complex_patch_is_looked_at() {
    for (rational, first) in [(false, true), (false, false), (true, true), (true, false)] {
        let data = complex_patch(rational, first);
        let name = if rational { RATIONAL } else { LOCAL };
        let mut bad = vec![
            ("SURFACE());", "SURFACE() PLANE(#910));", Fault::Unsupported),
            (
                "SURFACE());",
                "B_SPLINE_SURFACE(1,1,((#910,#912),(#911,#913)),.U.,.F.,.F.,.F.) SURFACE());",
                Fault::Unsupported,
            ),
            (
                "REPRESENTATION_ITEM('')",
                "REPRESENTATION_ITEM()",
                Fault::Support,
            ),
            ("BOUNDED_SURFACE()", "BOUNDED_SURFACE(1)", Fault::Support),
            ("((0.,1.),(0.,1.)))", "((0.,1.),(0.,1.)),$)", Fault::Support),
        ];
        if rational {
            bad.push(("((1.,2.,1.,2.))", "((1.,2.,1.,2.),$)", Fault::Support));
            bad.push(("((1.,2.,1.,2.))", "((1.,2.,1.))", Fault::Support));
        }
        for (from, to, why) in bad {
            assert!(data.contains(from), "{from}");
            let ex = file(&data.replace(from, to), 3);
            assert!(
                matches!(read(&ex, 1e-7), Err(BuildError::LocalSpline {
                    face: 42, surface: 920, entity_name, form, cause
                }) if entity_name == name && form == "LR_B_SPLINE" && cause == why),
                "{to}"
            );
        }
    }
}

#[test]
fn a_complex_local_face_is_read_with_its_edition_warning_in_either_order() {
    use crate::ImportWarning::{LocalSplineInFirstEdition, Unused};

    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([10.0, 0.0, 0.0], [1.0, 0.0]),
        ([10.0, 8.0, 0.0], [1.0, 1.0]),
        ([0.0, 8.0, 0.0], [0.0, 1.0]),
    ];
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for rational in [false, true] {
        for bounded_first in [true, false] {
            let data = sheet(&complex_patch(rational, bounded_first), &corners, false);
            for edition in [1, 3] {
                let ex = file(&data, edition);
                let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
                let warnings = &got.read.report.warnings;
                let mut local = warnings
                    .iter()
                    .filter(|w| matches!(w, LocalSplineInFirstEdition { .. }));
                let expected = LocalSplineInFirstEdition {
                    face: 12,
                    surface: 920,
                };
                assert_eq!(local.next(), (edition == 1).then_some(&expected));
                assert_eq!(local.next(), None);
                assert!(
                    !warnings
                        .iter()
                        .any(|w| matches!(w, Unused { what, .. } if what == "surfaces"))
                );
                assert_eq!(got.unbuilt, []);
                let [is] = &got.built[..] else { panic!() };
                close(area_and_findings(is).0, 80.0);
                let lost = Note::LocalRefinementLost {
                    face: 12,
                    surface: 920,
                    grid: [2, 2],
                    moved: 0.0,
                };
                assert_eq!(is.notes.iter().filter(|n| **n == lost).count(), 1);
            }
        }
    }
}

fn probes(body: &Brep, weighted: bool) {
    for (x, expected) in [(6.0, weighted), (4.0, !weighted)] {
        let p = Point3::new(x, 4.0, 1.0);
        let class = classify_point(body, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            matches!(class, PointClass::In(id) if (id != RegionId::OUTSIDE) == expected),
            "{p:?}: {class:?}"
        );
    }
    let volume = scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    close(volume.value, 40.0);
}

// Derive the actual trim from the converted parameters, not the expected x values.
// Use the writer for the topology and replace the top plane with our synthetic patch.
#[test]
fn the_two_strips_have_equal_volume_but_opposite_probes_even_after_exchange() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().in_edition(Ap242Edition::Second);
    // The patch itself, the same trimmed to the strip, and 1 mm above it.
    let around = [
        "",
        "RECTANGULAR_TRIMMED_SURFACE('',#9990,0.3333333333333333,0.5,0.,1.,.T.,.T.)",
        "OFFSET_SURFACE('',#9990,1.,.F.)",
    ];
    for (scale, around) in [0.0, 1.0, 3.0]
        .into_iter()
        .flat_map(|scale| around.map(|a| (scale, a)))
    {
        let weighted = scale != 0.0;
        let n = read(&file(&patch(scale, 0.0), 3), 1e-7).unwrap();
        let a = at(&n, 1.0 / 3.0, 0.0)[0];
        let b = at(&n, 0.5, 1.0)[0];
        close(a, if weighted { 5.0 } else { 10.0 / 3.0 });
        close(b, if weighted { 20.0 / 3.0 } else { 5.0 });
        close((b - a) * 8.0, 40.0 / 3.0);
        if weighted {
            close((a + b) / 2.0, 35.0 / 6.0);
        }
        let frame = Frame::new(Point3::new(a, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let solid =
            scx_make::block(&frame, [b - a, 8.0, 3.0].map(Length::from_mm), &mut cx).unwrap();
        let other = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx).unwrap();
        let bodies = [
            Body::new("strip", &solid.body),
            Body::new("neighbour", &other.body),
        ];
        let w = write_bodies("test", &bodies, &opts, &mut cx).unwrap();
        let face = w.faces[0][0]
            .iter()
            .find(|(id, _)| *id == solid.faces.top)
            .unwrap()
            .1;
        let text = w.into_parts().0.text;
        let original = parse(&text).unwrap().exchange;
        let top = original.get(face).unwrap().params()[2].as_ref_id().unwrap();
        assert!(original.get(top).unwrap().has("PLANE"));
        let line = text
            .lines()
            .find(|l| l.trim_start().starts_with(&format!("#{top}=")))
            .unwrap();
        let (patched, local) = if around.is_empty() {
            let local = patch(scale, 3.0).replace("#920=", &format!("#{top}="));
            (top, local)
        } else {
            let z = if around.starts_with("OFFSET") {
                2.0
            } else {
                3.0
            };
            let local = patch(scale, z).replace("#920=", "#9990=");
            (9990, format!("{local}\n#{top}={around};"))
        };
        let input = text.replace(line, &local);
        let exchange = parse(&input).unwrap().exchange;
        let got = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
        let e1 = input.replace("10303 442 3 1 4", "10303 442 1 1 4");
        let first = crate::read(&parse(&e1).unwrap().exchange, &ReadOptions::default()).unwrap();
        assert!(
            first
                .report
                .warnings
                .contains(&crate::ImportWarning::LocalSplineInFirstEdition {
                    face,
                    surface: patched
                })
        );
        assert!(!got.read.report.warnings.iter().any(|w| matches!(
            w,
            crate::ImportWarning::LocalSplineInFirstEdition { .. }
                | crate::ImportWarning::Unused { .. }
        )));
        assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
        assert_eq!(got.built.len(), 2);
        let strip = got
            .built
            .iter()
            .find(|s| {
                s.notes.iter().any(|note| {
                    matches!(note, Note::LocalRefinementLost {
                        face: f, surface, grid: [3, 3], ..
                    } if *f == face && *surface == patched)
                })
            })
            .unwrap();
        assert!(
            strip
                .notes
                .iter()
                .any(|note| matches!(note, Note::Recognized { face: f, .. } if *f == face))
        );
        probes(&strip.body, weighted);
        let exported =
            write_bodies("result", &[Body::new("strip", &strip.body)], &opts, &mut cx).unwrap();
        let again = parse(&exported.into_parts().0.text).unwrap().exchange;
        let reread = import(&again, &ReadOptions::default(), &mut cx).unwrap();
        assert!(reread.unbuilt.is_empty());
        assert_eq!(reread.built.len(), 1);
        probes(&reread.built[0].body, weighted);

        let bad = input.replace(".LR_B_SPLINE.", ".TORN_B_SPLINE.");
        let refused = import(
            &parse(&bad).unwrap().exchange,
            &ReadOptions::default(),
            &mut cx,
        )
        .unwrap();
        assert_eq!(refused.built.len(), 1);
        assert_eq!(refused.unbuilt.len(), 1);
        let why = &refused.unbuilt[0].why;
        assert!(
            matches!(why, BuildError::LocalSpline {
                face: f, surface, form, cause: Fault::Unsupported, ..
            } if *f == face && *surface == patched && form == "TORN_B_SPLINE"),
            "{why}"
        );
        let msg = why.to_string();
        assert!(msg.contains(&format!("face #{face}")) && msg.contains("TORN_B_SPLINE"));
        assert!(msg.contains(if weighted { RATIONAL } else { LOCAL }));
        if scale == 1.0 {
            let options = ReadOptions {
                surfaces_of_refused: true,
                ..ReadOptions::default()
            };
            let partial = import(&parse(&bad).unwrap().exchange, &options, &mut cx).unwrap();
            let sheet = partial.built.iter().find(|b| b.surfaces.is_some()).unwrap();
            assert_eq!(sheet.body.faces().len(), 5);
            let dropped = &sheet.surfaces.as_ref().unwrap().left_out;
            assert_eq!(dropped.len(), 1);
            assert_eq!(dropped[0].entity, face);
            assert_eq!(&dropped[0].why, why);
        }
    }
}

/// A hat over `[a, b, c]` and its slope, from the definition.
fn hat_at([a, b, c]: [f64; 3], x: f64) -> [f64; 2] {
    if x > a && x < b {
        [(x - a) / (b - a), 1.0 / (b - a)]
    } else if x >= b && x < c {
        [(c - x) / (c - b), -1.0 / (c - b)]
    } else {
        [0.0, 0.0]
    }
}

/// Between the knots, on an uneven grid with lines that end inside, the expanded surface has
/// the point and both slopes the file's own functions give, summed here from their definition.
/// Each row of the net has knots of its own along u.
#[test]
fn points_and_slopes_between_uneven_knots_are_the_files_own() {
    for rational in [false, true] {
        // The weights on the grid must be whole doubles, so the rational patch has even ratios.
        let (us, vs, rows): ([f64; 4], [f64; 3], [&[usize]; 3]) = if rational {
            (
                [0.0, 0.25, 0.5, 1.5],
                [0.0, 0.5, 2.0],
                [&[0, 1, 2, 3], &[0, 2, 3], &[0, 3]],
            )
        } else {
            (
                [0.0, 0.3, 0.45, 1.2],
                [0.0, 0.7, 1.1],
                [&[0, 1, 2, 3], &[0, 2, 3], &[0, 1, 3]],
            )
        };
        let ends = |k: &[f64], ids: &[usize], i: usize| {
            [i.saturating_sub(1), i, (i + 1).min(ids.len() - 1)].map(|j| k[ids[j]])
        };
        // The record of the hat `i` of the knots `ids`; the file counts from one.
        let hat = |id: usize, ids: &[usize], i: usize| {
            let (list, mult) = if i == 0 {
                (format!("{},{}", ids[0] + 1, ids[1] + 1), "2,1")
            } else if i + 1 == ids.len() {
                (format!("{},{}", ids[i - 1] + 1, ids[i] + 1), "1,2")
            } else {
                let [a, b, c] = [ids[i - 1], ids[i], ids[i + 1]].map(|k| k + 1);
                (format!("{a},{b},{c}"), "1,1,1")
            };
            format!("#{id}=LOCAL_B_SPLINE('',1,({list}),({mult}));\n")
        };
        let mut data: String = (0..3).map(|j| hat(700 + j, &[0, 1, 2], j)).collect();
        let mut terms = Vec::new();
        let mut lists: [Vec<String>; 5] = Default::default();
        for (j, row) in rows.iter().enumerate() {
            for i in 0..row.len() {
                let k = terms.len();
                let x = k as f64;
                let p = [
                    1.7 * x - 3.0,
                    0.4 * x * x - 5.1 * j as f64,
                    (7.0 * x) % 5.0 - 2.3,
                ];
                let w = match (rational, j) {
                    (false, _) => 1.0,
                    // One weight on the row whose hats divide unevenly.
                    (true, 2) => 3.0,
                    (true, _) => 1.0 + (k % 3) as f64,
                };
                data += &hat(800 + k, row, i);
                writeln!(
                    data,
                    "#{}=CARTESIAN_POINT('',({:?},{:?},{:?}));",
                    900 + k,
                    p[0],
                    p[1],
                    p[2]
                )
                .unwrap();
                let texts = [
                    format!("#{}", 800 + k),
                    format!("#{}", 700 + j),
                    format!("#{}", 900 + k),
                    "1.".to_owned(),
                    format!("{w:?}"),
                ];
                for (to, text) in lists.iter_mut().zip(texts) {
                    to.push(text);
                }
                terms.push((ends(&us, row, i), ends(&vs, &[0, 1, 2], j), p, w));
            }
        }
        let [hu, hv, points, ones, weights] = lists.map(|l| l.join(","));
        let real = |k: &[f64]| {
            let k: Vec<String> = k.iter().map(|x| format!("{x:?}")).collect();
            k.join(",")
        };
        let (kind, weights) = if rational {
            ("RATIONAL_", format!(",({weights})"))
        } else {
            ("", String::new())
        };
        write!(
            data,
            "#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',({hu}),({hv}),({}),({}),({points}),
({ones}),.INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,(({:?},{:?}),({:?},{:?})){weights});",
            real(&us),
            real(&vs),
            us[0],
            us[3],
            vs[0],
            vs[2]
        )
        .unwrap();
        let ex = file(&data, 3);
        let mut reader = Reader::new(&ex, Units::default());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let (s, note) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
        assert!(matches!(
            note,
            Some(Note::LocalRefinementLost { grid: [4, 3], .. })
        ));
        let Surface::BSpline(b) = &*s else { panic!() };
        let n = super::super::nurbs(b).unwrap();
        for i in 0..23 {
            for j in 0..17 {
                let u = us[3] * (f64::from(i) + 0.37) / 23.0;
                let v = vs[2] * (f64::from(j) + 0.41) / 17.0;
                // Numerator and denominator, then their slopes along u and along v.
                let mut sums = [[0.0; 4]; 3];
                for &(a, b, p, w) in &terms {
                    let ([f, df], [g, dg]) = (hat_at(a, u), hat_at(b, v));
                    for (sum, c) in sums.iter_mut().zip([f * g, df * g, f * dg]) {
                        for (to, x) in sum.iter_mut().zip([p[0], p[1], p[2], 1.0]) {
                            *to += c * w * x;
                        }
                    }
                }
                let [x, xu, xv] = sums;
                let jet = n.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
                let got = [(0, 0), (1, 0), (0, 1)].map(|(i, j)| jet.get(i, j).unwrap());
                for d in 0..3 {
                    let at = x[d] / x[3];
                    let want = [at, (xu[d] - at * xu[3]) / x[3], (xv[d] - at * xv[3]) / x[3]];
                    for (got, want) in got.iter().zip(want) {
                        assert!(
                            (got[d] - want).abs() < 1e-11,
                            "{rational} ({u}, {v}) {d}: {} vs {want}",
                            got[d]
                        );
                    }
                }
            }
        }
    }
}

/// A sheet of the one face `#12` on the surface `#920` with the loop `#14`, both to be written.
const SHEET: &str = "#1=APPLICATION_CONTEXT('');
#2=PRODUCT_CONTEXT('',#1,'mechanical');
#3=PRODUCT('p','p','',(#2));
#4=PRODUCT_DEFINITION_FORMATION('','',#3);
#5=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#6=PRODUCT_DEFINITION('','',#4,#5);
#7=PRODUCT_DEFINITION_SHAPE('','',#6);
#8=SHAPE_DEFINITION_REPRESENTATION(#7,#9);
#9=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#10),#20);
#10=SHELL_BASED_SURFACE_MODEL('',(#11));
#11=OPEN_SHELL('',(#12));
#12=ADVANCED_FACE('',(#13),#920,.T.);
#13=FACE_OUTER_BOUND('',#14,.T.);
#20=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#24))
GLOBAL_UNIT_ASSIGNED_CONTEXT((#21,#22,#23)) REPRESENTATION_CONTEXT('',''));
#21=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#22=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#23=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#24=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#21,'distance_accuracy_value','');
#25=(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT()
REPRESENTATION_CONTEXT('',''));
";

/// One face on the surface `#920`, bounded by straight sides through `corners`, each a point
/// and its parameters. With `pcurves` each side is a `SURFACE_CURVE` with its line in the
/// face's parameters too, as many systems write it.
fn sheet(surface: &str, corners: &[([f64; 3], [f64; 2])], pcurves: bool) -> String {
    let n = corners.len();
    let mut data = String::from(SHEET);
    let len = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut used = Vec::new();
    for (k, &(p, uv)) in corners.iter().enumerate() {
        let (q, to) = corners[(k + 1) % n];
        let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
        let e = [to[0] - uv[0], to[1] - uv[1]];
        let (l, m) = (len(&d), len(&e));
        // The records of a side: #x0 its start, #x1 the vertex, and so on.
        let id = |i: usize| 100 + 20 * k + i;
        let next = 100 + 20 * ((k + 1) % n) + 1;
        let on = if pcurves { id(8) } else { id(4) };
        used.push(format!("#{}", id(7)));
        let mut add = |i: usize, text: String| writeln!(data, "#{}={text};", id(i)).unwrap();
        add(
            0,
            format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", p[0], p[1], p[2]),
        );
        add(1, format!("VERTEX_POINT('',#{})", id(0)));
        let [x, y, z] = d.map(|x| x / l);
        add(2, format!("DIRECTION('',({x:?},{y:?},{z:?}))"));
        add(3, format!("VECTOR('',#{},1.)", id(2)));
        add(4, format!("LINE('',#{},#{})", id(0), id(3)));
        add(6, format!("EDGE_CURVE('',#{},#{next},#{on},.T.)", id(1)));
        add(7, format!("ORIENTED_EDGE('',*,*,#{},.T.)", id(6)));
        if pcurves {
            add(
                8,
                format!("SURFACE_CURVE('',#{},(#{}),.CURVE_3D.)", id(4), id(9)),
            );
            add(9, format!("PCURVE('',#920,#{})", id(10)));
            add(
                10,
                format!("DEFINITIONAL_REPRESENTATION('',(#{}),#25)", id(11)),
            );
            add(11, format!("LINE('',#{},#{})", id(12), id(13)));
            add(12, format!("CARTESIAN_POINT('',({:?},{:?}))", uv[0], uv[1]));
            add(13, format!("VECTOR('',#{},{:?})", id(14), m / l));
            add(14, format!("DIRECTION('',({:?},{:?}))", e[0] / m, e[1] / m));
        }
    }
    data + &format!("#14=EDGE_LOOP('',({}));\n{surface}", used.join(","))
}

/// The area of the one body in `data` and what its check found, or why it is not built.
fn area_of(data: &str) -> std::result::Result<(f64, String), String> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = import(&file(data, 3), &ReadOptions::default(), &mut cx).unwrap();
    if let Some(left) = got.unbuilt.first() {
        return Err(left.why.to_string());
    }
    let [built] = &got.built[..] else {
        panic!("{:?}", got.read.report.warnings)
    };
    Ok(area_and_findings(built))
}

fn area_and_findings(built: &crate::Built) -> (f64, String) {
    let found = &built.findings;
    let found = if found.is_clean() {
        String::new()
    } else {
        format!("{:?} {:?}", found.list, found.undecided)
    };
    let area = scx_mass::area(
        &built.body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (area.unwrap().value, found)
}

/// A patch that is no plane: the corner at (10, 8) stands 3 mm up, so z = 3uv. The local patch,
/// the ordinary spline and the integral agree, also with the sides' lines in the parameters.
#[test]
fn a_twisted_local_patch_is_the_face_of_the_ordinary_one() {
    let flat = patch(0.0, 0.0);
    let lifted = flat
        .replace("(10.,4.,0.0)", "(10.,4.,1.5)")
        .replace("(10.,8.,0.0)", "(10.,8.,3.)");
    assert!(lifted.contains("(10.,4.,1.5)") && lifted.contains("(10.,8.,3.)"));
    let points = &lifted[..lifted.find("#920=").unwrap()];
    let plain = format!(
        "{points}#920=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#910,#915),(#912,#916)),
.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);"
    );
    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([10.0, 0.0, 0.0], [1.0, 0.0]),
        ([10.0, 8.0, 3.0], [1.0, 1.0]),
        ([0.0, 8.0, 0.0], [0.0, 1.0]),
    ];
    // Su x Sv = (-24 v, -30 u, 80), its length by the midpoint rule.
    let steps = 400;
    let at = |k: i32| (f64::from(k) + 0.5) / f64::from(steps);
    let mut want = 0.0;
    for i in 0..steps {
        for j in 0..steps {
            let (u, v) = (at(i), at(j));
            want += (576.0 * v * v + 900.0 * u * u + 6400.0).sqrt();
        }
    }
    want /= f64::from(steps * steps);
    for pcurves in [false, true] {
        let (ordinary, found) = area_of(&sheet(&plain, &corners, pcurves)).unwrap();
        assert_eq!(found, "");
        let local = area_of(&sheet(&lifted, &corners, pcurves));
        assert!((ordinary - want).abs() < 1e-4, "{ordinary} vs {want}");
        let (local, found) = local.unwrap_or_else(|why| panic!("pcurves {pcurves}: {why}"));
        assert_eq!(found, "");
        assert!((local - ordinary).abs() < 1e-8, "{local} vs {ordinary}");
    }
}

/// A patch with a crease that ends inside it: the middle of the bottom side stands 2 mm up.
/// The import builds the same face from it as from the same net written as an ordinary spline,
/// and its check reports the crease of both.
#[test]
fn a_creased_local_patch_is_treated_as_the_ordinary_net() {
    let flat = patch(0.0, 0.0);
    let line = flat.lines().find(|l| l.starts_with("#911=")).unwrap();
    let local = flat.replace(line, "#911=CARTESIAN_POINT('',(5.,0.,2.));");
    let points = &local[..local.find("#920=").unwrap()];
    let plain = format!(
        "{points}#917=CARTESIAN_POINT('',(5.,4.,0.));
#918=CARTESIAN_POINT('',(5.,8.,0.));
#920=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#910,#913,#915),(#911,#917,#918),(#912,#914,#916)),
.UNSPECIFIED.,.F.,.F.,.F.,(2,1,2),(2,1,2),(0.,0.5,1.),(0.,0.5,1.),.UNSPECIFIED.);"
    );
    let corners = [
        ([0.0, 0.0, 0.0], [0.0, 0.0]),
        ([5.0, 0.0, 2.0], [0.5, 0.0]),
        ([10.0, 0.0, 0.0], [1.0, 0.0]),
        ([10.0, 8.0, 0.0], [1.0, 1.0]),
        ([0.0, 8.0, 0.0], [0.0, 1.0]),
    ];
    let (ordinary, crease) = area_of(&sheet(&plain, &corners, false)).unwrap();
    let (local, found) = area_of(&sheet(&local, &corners, false)).unwrap();
    assert!((local - ordinary).abs() < 1e-8, "{local} vs {ordinary}");
    assert!(crease.contains("Crease"), "{crease}");
    assert_eq!(found, crease);
}

mod closed;
mod cubic;
mod curves;
mod degrees;
mod nested;
mod quadratic;
