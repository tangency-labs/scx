// Written for solidcorex. Apache-2.0.
//! A no-splice area on the second of two otherwise identical plies (issue 936).

use scx_p21::P21Error;
use scx_p21::error::EntityCause;
use scx_p21::part42::geom::Curve;
use scx_step::ImportWarning;
use scx_step::composite::{Composites, Instruction, InstructionKind, UnreadKind};

use super::file::File;

struct Case {
    file: File,
    p: u64,
    q: u64,
    uses_q: u64,
    target: u64,
    area: u64,
    shape: u64,
    aspect: u64,
    property: u64,
    location: u64,
    outline: u64,
    frame: u64,
}

fn sample(complex: bool) -> Case {
    let mut f = File::new();
    let (formation, part) = f.product("plate", "ply_laminate");
    let table = f.definition("PLY_LAMINATE_TABLE", "table", "", formation);
    f.made_from(part, table);
    let basis = f.cartesian(table, 0.0);
    let (_, tape) = f.product("tape", "filament_assembly");
    let (_, p) = f.product("same", "ply");
    let (_, q) = f.product("same", "ply");
    let mut previous = table;
    let mut layer = |d| {
        let seq = f.definition("PLY_LAMINATE_SEQUENCE_DEFINITION", "", "", formation);
        f.uses(previous, seq);
        previous = seq;
        let usage = f.uses(seq, d);
        f.made_from(d, tape);
        f.thickness(d, 0.125, 1);
        f.angle(d, 45.0, basis);
        let sheet = f.sheet([10.0, 5.0], 0.0);
        let rep = f.laid(sheet);
        f.aspect(d, "laid ply shape", rep);
        (usage, rep)
    };
    layer(p);
    let (uses_q, target) = layer(q);
    let area = if complex {
        f.add(format!("(AREA_BASED_LLAI()LIMITED_LENGTH_AREA_INDICATOR()NO_SPLICE_AREA()PRODUCT_DEFINITION('a',$,#{formation},#7))"))
    } else {
        f.definition("NO_SPLICE_AREA", "a", "", formation)
    };
    let shape = f.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{area})"));
    f.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{shape},#{target})"
    ));
    let aspect = f.add(format!("SHAPE_ASPECT('','',#{shape},.T.)"));
    let property = f.add(format!("PROPERTY_DEFINITION('','',#{aspect})"));
    let [a, b, c, d] = [[2., 1.], [6., 1.], [6., 4.], [2., 4.]].map(|[x, y]| f.point([x, y, 0.]));
    let outline = f.add(format!("POLYLINE('',(#{a},#{b},#{c},#{d},#{a}))"));
    let origin = f.point([80., 0., 0.]);
    let frame = f.add(format!("AXIS2_PLACEMENT_3D('',#{origin},$,$)"));
    let location = f.add(format!("SHAPE_REPRESENTATION('',(#{frame},#{outline}),#4)"));
    f.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{property},#{location})"
    ));
    Case {
        file: f,
        p,
        q,
        uses_q,
        target,
        area,
        shape,
        aspect,
        property,
        location,
        outline,
        frame,
    }
}

fn remove(f: &mut File, id: u64) {
    let prefix = format!("#{id}=");
    f.text = f
        .text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with(&prefix))
        .collect();
}

fn areas(c: &Composites) -> Vec<&Instruction> {
    let all = c.instructions.iter();
    all.filter(|i| i.kind == InstructionKind::NoSpliceArea)
        .collect()
}

fn missing(c: &Composites, id: u64, what: UnreadKind) -> bool {
    c.unread.iter().any(|u| u.entity == id && u.what == what)
}

#[test]
fn the_areas_own_outline_and_frame_and_the_exact_ply() {
    for complex in [false, true] {
        let f = sample(complex);
        let c = f.file.composites();
        assert_eq!(c.tables[0].thickness, Some(0.25));
        assert_eq!(areas(&c).len(), 1);
        let a = areas(&c)[0];
        assert_eq!(a.entity, f.area);
        assert_eq!(a.targets, [f.target]);
        assert_eq!(a.definitions, [f.q]);
        assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
        assert_eq!(a.locations[0].representation, f.location);
        assert_eq!(a.locations[0].items, [f.frame, f.outline]);
        let (id, frame) = a.frame.unwrap();
        assert_eq!(id, f.frame);
        assert_eq!(frame.origin, [80., 0., 0.]);
        let outline = a.outline.as_ref().unwrap();
        assert_eq!(outline.entity, f.outline);
        let Curve::Polyline(points) = outline.segments[0].curve.as_ref() else {
            panic!()
        };
        assert_eq!(points[0], [2., 1., 0.]);
        assert_eq!(points[2], [6., 4., 0.]);
        let twice: f64 = points
            .windows(2)
            .map(|p| p[0][0] * p[1][1] - p[1][0] * p[0][1])
            .sum();
        assert_eq!(twice, 24.);
        assert!(!c.unread.iter().any(|u| u.entity == f.area));
    }
}

#[test]
fn each_broken_link_is_reported_without_losing_the_other_two_or_the_ids() {
    for mask in 1..8 {
        let mut f = sample(false);
        let (ply, outline, frame) = (mask & 1 != 0, mask & 2 != 0, mask & 4 != 0);
        if ply {
            remove(&mut f.file, f.uses_q);
            remove(&mut f.file, f.q);
        }
        if outline {
            remove(&mut f.file, f.outline);
        }
        if frame {
            remove(&mut f.file, f.frame);
        }
        let c = f.file.composites();
        assert!(c.plies.iter().any(|p| p.definition == f.p));
        let a = areas(&c)[0];
        assert_eq!(a.definitions, [f.q]);
        assert_eq!(a.locations[0].items, [f.frame, f.outline]);
        assert_eq!(a.ply.is_none(), ply);
        assert_eq!(a.outline.is_none(), outline);
        assert_eq!(a.frame.is_none(), frame);
        assert_eq!(missing(&c, f.area, UnreadKind::InstructionPly), ply);
        assert_eq!(missing(&c, f.area, UnreadKind::InstructionOutline), outline);
        assert_eq!(missing(&c, f.area, UnreadKind::InstructionFrame), frame);
    }
}

#[test]
fn shared_geometry_stays_ambiguous_even_if_one_definition_is_gone() {
    let mut f = sample(true);
    f.file.aspect(f.p, "laid ply shape", f.target);
    for remove_q in [false, true] {
        if remove_q {
            remove(&mut f.file, f.uses_q);
            remove(&mut f.file, f.q);
        }
        let c = f.file.composites();
        let a = areas(&c)[0];
        assert_eq!(a.definitions, [f.p, f.q]);
        assert!(a.ply.is_none());
        assert!(missing(&c, f.area, UnreadKind::InstructionPly));
        assert!(a.outline.is_some() && a.frame.is_some());
    }
}

#[test]
fn a_general_property_and_a_product_relationship_do_not_select_a_ply() {
    let mut f = sample(false);
    f.file.text = f.file.text.replace(
        &format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{},#{})",
            f.shape, f.target
        ),
        &format!(
            "PROPERTY_DEFINITION_REPRESENTATION(#{},#{})",
            f.shape, f.target
        ),
    );
    f.file.add(format!(
        "PRODUCT_DEFINITION_RELATIONSHIP('','ply',$,#{},#{})",
        f.area, f.p
    ));
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert!(a.targets.is_empty() && a.definitions.is_empty());
    assert!(a.ply.is_none());
    assert!(missing(&c, f.area, UnreadKind::InstructionPly));
    assert!(a.outline.is_some() && a.frame.is_some());
}

#[test]
fn an_empty_shape_does_not_separate_the_target_from_the_location() {
    let mut f = sample(false);
    let other = f
        .file
        .add(format!("PRODUCT_DEFINITION_SHAPE('','',#{})", f.area));
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert_eq!(a.outline.as_ref().unwrap().entity, f.outline);
    assert_eq!(a.frame.unwrap().0, f.frame);
    assert!(!c.unread.iter().any(|u| u.entity == f.area));

    // Move just the target to the other shape. The two shapes cannot be combined.
    let link = |shape| format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{})", f.target);
    f.file.text = f.file.text.replace(&link(f.shape), &link(other));
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert_eq!(a.locations[0].items, [f.frame, f.outline]);
    assert!(a.outline.is_none() && a.frame.is_none());
    assert!(missing(&c, f.area, UnreadKind::InstructionOutline));
    assert!(missing(&c, f.area, UnreadKind::InstructionFrame));
}

#[test]
fn repeated_links_to_one_target_still_identify_the_ply() {
    let mut f = sample(true);
    f.file.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{},#{})",
        f.shape, f.target
    ));
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.targets, [f.target]);
    assert_eq!(a.definitions, [f.q]);
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert!(!c.unread.iter().any(|u| u.entity == f.area));

    // Two distinct targets stay distinct even when both belong to Q.
    let sheet = f.file.sheet([10., 5.], 0.);
    let other = f.file.laid(sheet);
    f.file.aspect(f.q, "laid ply shape", other);
    f.file.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{},#{other})",
        f.shape
    ));
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.targets, [f.target, other]);
    assert_eq!(a.definitions, [f.q]);
    assert!(a.ply.is_none());
    assert!(missing(&c, f.area, UnreadKind::InstructionPly));
    assert!(a.outline.is_some() && a.frame.is_some());
}

#[test]
fn repeated_links_to_the_same_location_keep_the_outline_and_frame() {
    let mut f = sample(false);
    // Repeat the link directly and through another property of the same aspect.
    let other = f
        .file
        .add(format!("PROPERTY_DEFINITION('','',#{})", f.aspect));
    for property in [f.property, other] {
        f.file.add(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{property},#{})",
            f.location
        ));
    }
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.locations.len(), 1);
    assert_eq!(a.locations[0].aspect, f.aspect);
    assert_eq!(a.locations[0].representation, f.location);
    assert_eq!(a.locations[0].items, [f.frame, f.outline]);
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert_eq!(a.outline.as_ref().unwrap().entity, f.outline);
    assert_eq!(a.frame.unwrap().0, f.frame);
    assert!(!c.unread.iter().any(|u| u.entity == f.area));

    // Even the same target on a second shape makes the location ambiguous.
    f.file.shape(f.area, f.target);
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.targets, [f.target]);
    assert_eq!(a.locations.len(), 1);
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert!(a.outline.is_none() && a.frame.is_none());
}

#[test]
fn changing_either_end_of_a_location_link_makes_it_ambiguous() {
    for new_aspect in [false, true] {
        let mut f = sample(true);
        let (aspect, property, rep) = if new_aspect {
            let aspect = f.file.add(format!("SHAPE_ASPECT('','',#{},.T.)", f.shape));
            let property = f.file.add(format!("PROPERTY_DEFINITION('','',#{aspect})"));
            (aspect, property, f.location)
        } else {
            let rep = f.file.add(format!(
                "SHAPE_REPRESENTATION('',(#{},#{}),#4)",
                f.frame, f.outline
            ));
            (f.aspect, f.property, rep)
        };
        f.file.add(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{property},#{rep})"
        ));
        // Repeat the first link after the second one.
        f.file.add(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{},#{})",
            f.property, f.location
        ));
        let c = f.file.composites();
        let a = areas(&c)[0];
        let links: Vec<_> = a
            .locations
            .iter()
            .map(|l| (l.aspect, l.representation))
            .collect();
        assert_eq!(links, [(f.aspect, f.location), (aspect, rep)]);
        assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
        assert!(a.outline.is_none() && a.frame.is_none());
        assert!(missing(&c, f.area, UnreadKind::InstructionOutline));
        assert!(missing(&c, f.area, UnreadKind::InstructionFrame));
    }
}

#[test]
fn a_missing_extra_item_is_reported_even_when_all_three_roles_read() {
    let mut f = sample(false);
    f.file.text = f.file.text.replace(
        &format!("(#{},#{})", f.frame, f.outline),
        &format!("(#{},#999999,#{})", f.frame, f.outline),
    );
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.locations[0].items, [f.frame, 999_999, f.outline]);
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert_eq!(a.outline.as_ref().unwrap().entity, f.outline);
    assert_eq!(a.frame.unwrap().0, f.frame);
    assert!(!c.unread.iter().any(|u| u.entity == f.area));
    let why = UnreadKind::Malformed(Box::new(P21Error::entity(999_999, EntityCause::Missing)));
    assert!(missing(&c, 999_999, why.clone()));

    // Two aspects leave the location ambiguous, but the missing item is still known.
    f.file.aspect(f.area, "", f.location);
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.locations.len(), 2);
    assert!(a.outline.is_none() && a.frame.is_none());
    assert!(missing(&c, 999_999, why));
    assert_eq!(c.unread.iter().filter(|u| u.entity == 999_999).count(), 1);
}

#[test]
fn a_second_frame_leaves_the_curve_and_ply_alone() {
    let mut f = sample(false);
    let point = f.file.point([0., 0., 0.]);
    let other = f.file.add(format!("AXIS2_PLACEMENT_3D('',#{point},$,$)"));
    f.file.text = f.file.text.replace(
        &format!("(#{},#{})", f.frame, f.outline),
        &format!("(#{},#{other},#{})", f.outline, f.frame),
    );
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.locations[0].items, [f.outline, other, f.frame]);
    assert_eq!(a.outline.as_ref().unwrap().entity, f.outline);
    assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
    assert!(a.frame.is_none());
    assert!(missing(&c, f.area, UnreadKind::InstructionFrame));
}

#[test]
fn broken_representation_links_keep_their_ids() {
    let mut f = sample(true);
    remove(&mut f.file, f.target);
    remove(&mut f.file, f.location);
    let c = f.file.composites();
    let a = areas(&c)[0];
    assert_eq!(a.targets, [f.target]);
    assert_eq!(a.definitions, [f.q]);
    assert_eq!(a.locations[0].representation, f.location);
    assert!(a.locations[0].items.is_empty());
    assert!(a.ply.is_none() && a.frame.is_none() && a.outline.is_none());
    for id in [f.target, f.location] {
        let why = UnreadKind::Malformed(Box::new(P21Error::entity(id, EntityCause::Missing)));
        assert!(missing(&c, id, why));
        assert_eq!(c.unread.iter().filter(|u| u.entity == id).count(), 1);
    }
}

#[test]
fn an_orphan_area_keeps_its_broken_target_and_has_no_spatial_frame_from_the_context() {
    let mut f = File::new();
    let (formation, _) = f.product("area", "");
    let id = f.definition("NO_SPLICE_AREA", "a", "", formation);
    f.shape(id, 999999);
    let c = f.composites();
    let a = areas(&c)[0];
    assert_eq!(a.targets, [999999]);
    assert!(a.locations.is_empty());
    let why = UnreadKind::Malformed(Box::new(P21Error::entity(999_999, EntityCause::Missing)));
    assert!(missing(&c, 999_999, why));
    assert!(missing(&c, id, UnreadKind::InstructionPly));
    assert!(missing(&c, id, UnreadKind::InstructionOutline));
    assert!(missing(&c, id, UnreadKind::InstructionFrame));
}

/// Another instruction for the same ply gives the ply's shape as its own, as the area does.
#[test]
fn another_instruction_for_the_ply_is_no_second_ply() {
    for complex in [false, true] {
        let mut f = sample(complex);
        let (formation, _) = f.file.product("rules", "");
        let overlap = f.file.definition("OVERLAP_SPLICE_AREA", "b", "", formation);
        let point = f.file.add(format!(
            "(LIMITED_LENGTH_AREA_INDICATOR()POINT_BASED_LLAI()PRODUCT_DEFINITION('c',$,#{formation},#7)STRATEGY_POINT())"
        ));
        let second = f.file.definition("NO_SPLICE_AREA", "d", "", formation);
        for id in [overlap, point, second] {
            f.file.shape(id, f.target);
        }
        let c = f.file.composites();
        assert_eq!(areas(&c).len(), 2);
        for a in areas(&c) {
            assert_eq!(a.definitions, [f.q]);
            assert_eq!(c.plies[a.ply.unwrap()].definition, f.q);
        }
        // A definition of any other kind may be a ply, so it stays in the way.
        let other = f.file.definition("PRODUCT_DEFINITION", "e", "", formation);
        f.file.shape(other, f.target);
        let c = f.file.composites();
        assert_eq!(areas(&c)[0].definitions, [f.q, other]);
        assert!(areas(&c).iter().all(|a| a.ply.is_none()));
    }
}

/// An import has no areas to give. It names them, whether it follows the laminate's table or not.
#[test]
fn an_import_names_the_area_as_unread() {
    for complex in [false, true] {
        for table in [true, false] {
            let mut f = sample(complex);
            if !table {
                f.file.text = f
                    .file
                    .text
                    .replace("PLY_LAMINATE_TABLE", "PLY_LAMINATE_DEFINITION");
            }
            let warnings = f.file.imported().report.warnings;
            let layers = |w: &ImportWarning| matches!(w, ImportWarning::PliesNotParts { .. });
            assert_eq!(warnings.iter().any(layers), table);
            let areas: Vec<_> = warnings
                .iter()
                .filter_map(|w| match w {
                    ImportWarning::Unused { what, count, first } if what.contains("ply areas") => {
                        Some((*count, *first))
                    }
                    _ => None,
                })
                .collect();
            assert_eq!(areas, [(1, f.area)], "{warnings:?}");
        }
    }
}
