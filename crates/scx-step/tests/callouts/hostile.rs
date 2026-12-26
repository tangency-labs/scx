// Written for solidcorex. Apache-2.0.
//! Files made to be costly or broken: each reads within the budgets and says what it left out.

use std::fmt::Write as _;

use super::*;
use scx_step::callouts::{MAX_ENTRIES, MAX_TRIANGLES};

/// A polyline of `n` points named by `m` curve sets, each a callout: `n · m` points from
/// `n + m` entities.
fn shared(n: usize, m: usize) -> Exchange {
    let points: Vec<String> = (0..n).map(|_| "#104".to_owned()).collect();
    let mut s = format!(
        "#104=CARTESIAN_POINT('',(0.,0.,0.));\n#105=POLYLINE('',({}));\n",
        points.join(",")
    );
    let mut shown = Vec::new();
    for k in 0..m {
        let id = 1000 + 3 * k;
        shown.push(format!("#{id}"));
        write!(
            s,
            "#{id}=DRAUGHTING_CALLOUT('c',(#{}));\n#{}=ANNOTATION_CURVE_OCCURRENCE('c',(),#{});\n\
             #{}=GEOMETRIC_CURVE_SET('note',(#105));\n",
            id + 1,
            id + 1,
            id + 2,
            id + 2
        )
        .unwrap();
    }
    writeln!(s, "#100=DRAUGHTING_MODEL('',({}),#5);", shown.join(",")).unwrap();
    file(AP242, MM, &s)
}

/// One long polyline drawn by many callouts stops at the budget of points, and the callouts
/// past it are listed.
#[test]
fn a_polyline_drawn_again_and_again_stops_at_the_budget() {
    let (n, m) = (100_000, 60);
    let r = read(&shared(n, m), &ReadOptions::default());
    let points: usize = r
        .callouts
        .iter()
        .flat_map(|c| &c.drawings)
        .flat_map(|d| d.paths.iter().flatten())
        .map(|s| match s {
            Stroke::Line(l) => l.len(),
            Stroke::Arc(_) => 1,
        })
        .sum();
    assert_eq!(points, POINTS);
    assert_eq!(r.callouts.len(), m);
    assert_eq!(r.skipped.len(), m - POINTS / n);
    assert!(r.skipped.iter().all(|s| s.why == Skip::TooMuch));
}

/// Composite curves that name one another, forty wide and seven deep, or in a
/// ring, end at the depth or the budget.
#[test]
fn composite_curves_of_composite_curves_end() {
    // A ring of one.
    let (p, r) = paths(
        "#130",
        "#130=COMPOSITE_CURVE('',(#131),.F.);\n#131=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#130);\n",
    );
    assert!(p.is_empty());
    assert_eq!(why(&r), [(130, &Skip::Curve("COMPOSITE_CURVE".into()))]);
    // Each level names the next 40 times: 40^7 strokes were it all followed.
    let mut s = "#121=POLYLINE('',(#117,#115));\n".to_owned();
    for level in 0..7 {
        let (curve, segment) = (200 + 10 * level, 201 + 10 * level);
        let next = if level == 6 { 121 } else { curve + 10 };
        let list = vec![format!("#{segment}"); 40].join(",");
        write!(
            s,
            "#{curve}=COMPOSITE_CURVE('',({list}),.F.);\n\
             #{segment}=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{next});\n"
        )
        .unwrap();
    }
    let (p, r) = paths("#200", &s);
    assert!(p.is_empty());
    assert_eq!(why(&r), [(200, &Skip::TooMuch)]);
}

/// Callouts past the 10,000th are listed, and those before them read.
#[test]
fn callouts_past_the_limit_are_listed() {
    let n = MAX_CALLOUTS + 3;
    let r = read(&shared(2, n), &ReadOptions::default());
    assert_eq!(r.callouts.len(), 10_000);
    assert!(r.callouts.iter().all(|c| c.drawings.len() == 1));
    let past: Vec<_> = (MAX_CALLOUTS..n)
        .map(|k| (1000 + 3 * k as u64, &Skip::TooMuch))
        .collect();
    assert_eq!(why(&r), past);
}

/// A callout whose line names a point its list does not have is one entry, and the callouts
/// before and after it read whole.
#[test]
fn a_callout_naming_a_point_outside_the_list_leaves_the_others() {
    let mut s = "#100=DRAUGHTING_MODEL('',(#110,#120,#130),#5);\n\
        #101=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(3.,4.,0.)));\n"
        .to_owned();
    for (id, strip) in [(110, "1,2,3"), (120, "1,2,4"), (130, "3,2")] {
        writeln!(
            s,
            "#{id}=DRAUGHTING_CALLOUT('c{id}',(#{}));\n#{}=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#{});\n\
             #{}=TESSELLATED_GEOMETRIC_SET('note',(#{}));\n#{}=TESSELLATED_CURVE_SET('',#101,(({strip})));",
            id + 1, id + 1, id + 2, id + 2, id + 3, id + 3
        )
        .unwrap();
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    assert_eq!(why(&r), [(123, &Skip::Broken)]);
    let lengths: Vec<f64> = r
        .callouts
        .iter()
        .map(|c| c.drawings.iter().map(Drawing::length).sum())
        .collect();
    assert_eq!(lengths, [7.0, 0.0, 4.0]);
}

/// A strip and a triangle that name a point the list does not have, a list that says more points
/// than it gives, and a set that holds itself: each is listed, and what is right is read.
#[test]
fn tessellated_sets_with_wrong_indices_are_listed() {
    let text = |set: &str, more: &str| {
        format!(
            "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
             #102=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#103);\n#103=TESSELLATED_GEOMETRIC_SET('note',({set}));\n\
             #110=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)));\n\
             #111=TESSELLATED_CURVE_SET('',#110,((1,2)));\n{more}"
        )
    };
    for more in [
        "#112=TESSELLATED_CURVE_SET('',#110,((1,2),(3,4)));\n",
        "#112=TESSELLATED_CURVE_SET('',#110,((1,0)));\n",
        "#112=TESSELLATED_CURVE_SET('',#110,((1)));\n",
        "#112=TESSELLATED_CURVE_SET('',#111,((1,2)));\n",
        "#112=TESSELLATED_CURVE_SET('',#113,((1,2)));\n#113=COORDINATES_LIST('',900000000,((0.,0.,0.)));\n",
        "#112=COMPLEX_TRIANGULATED_SURFACE_SET('',#110,3,(),(),((1,2,4)),());\n",
        "#112=COMPLEX_TRIANGULATED_SURFACE_SET('',#110,900000000,(),(),((1,2,3)),());\n",
        "#112=TRIANGULATED_SURFACE_SET('',#110,3,(),(1,2,9),((1,2,3)));\n",
    ] {
        let r = read(
            &file(AP242, MM, &text("#111,#112", more)),
            &ReadOptions::default(),
        );
        assert_eq!(why(&r), [(112, &Skip::Broken)], "{more}");
        let d = &r.callouts[0].drawings[0];
        assert!((d.length() - 3.0).abs() < 1e-15 && d.triangles.triangles.is_empty());
    }
    let r = read(
        &file(AP242, MM, &text("#103,#111", "")),
        &ReadOptions::default(),
    );
    assert_eq!(why(&r), [(103, &Skip::TooMuch)]);
}

/// A chain of composite aspects as long as a file cares to write, linked at many places, and an
/// aspect with very many faces: the depth costs no stack, the number no more than itself, and
/// what the links repeat stops at the budget.
#[test]
fn long_chains_and_long_lists_of_aspects_end() {
    let link = "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102));\n\
         #102=ANNOTATION_CURVE_OCCURRENCE('c',(),#103);\n#103=POLYLINE('',(#104,#104));\n\
         #104=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #105=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#1000,#100,#101);\n";
    let n = 200_000;
    let mut s = link.to_owned();
    for k in 0..n {
        let id = 1000 + 2 * k;
        writeln!(s, "#{id}=COMPOSITE_SHAPE_ASPECT('',$,#13,.T.);").unwrap();
        writeln!(
            s,
            "#{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{id},#{});",
            id + 1,
            id + 2
        )
        .unwrap();
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    assert_eq!(r.callouts[0].shape, Some(13));
    assert_eq!(why(&r), [(1000, &Skip::NoItems)]);
    // 40 links to the first 40 aspects of the chain: five are followed within the budget.
    for k in 1..40 {
        let id = 1_000_000 + k;
        let of = 1000 + 2 * k;
        writeln!(
            s,
            "#{id}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{of},#100,#101);"
        )
        .unwrap();
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    let out = r.skipped.iter().filter(|s| s.why == Skip::TooMuch).count();
    assert_eq!((r.skipped.len(), out), (40, 40 - MAX_ITEMS / n));
    // One aspect of `n` faces, each named twice.
    let mut s = link.to_owned();
    s.push_str("#1000=SHAPE_ASPECT('',$,#13,.T.);\n");
    for k in 0..n {
        let id = 2000 + 3 * k;
        writeln!(s, "#{id}=ADVANCED_FACE('',(),$,.T.);").unwrap();
        for usage in [id + 1, id + 2] {
            writeln!(
                s,
                "#{usage}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#1000,#20,#{id});"
            )
            .unwrap();
        }
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    assert!(r.skipped.is_empty());
    assert_eq!(r.aspects[&1000].len(), n);
}

/// Every reference and number of a small file, one after another, replaced by something wrong:
/// nothing panics, and a callout that is there still reads or is listed.
#[test]
fn a_file_with_one_value_wrong_reads_what_is_right() {
    let good = "#100=DRAUGHTING_MODEL('',(#101,#150),#5);\n#101=DRAUGHTING_CALLOUT('c',(#102,#140));\n\
        #102=ANNOTATION_CURVE_OCCURRENCE('c',(#120),#103);\n#103=GEOMETRIC_CURVE_SET('note',(#104,#107,#130));\n\
        #104=POLYLINE('',(#105,#106));\n#105=CARTESIAN_POINT('',(0.,0.,0.));\n#106=CARTESIAN_POINT('',(4.,0.,0.));\n\
        #107=TRIMMED_CURVE('',#108,(#105),(PARAMETER_VALUE(1.)),.T.,.CARTESIAN.);\n#108=CIRCLE('',#109,3.);\n\
        #109=AXIS2_PLACEMENT_3D('',#106,#110,#111);\n#110=DIRECTION('',(0.,0.,1.));\n#111=DIRECTION('',(1.,0.,0.));\n\
        #120=PRESENTATION_STYLE_ASSIGNMENT((#121));\n#121=CURVE_STYLE('',$,POSITIVE_LENGTH_MEASURE(0.1),#122);\n\
        #122=COLOUR_RGB('',1.,0.,0.);\n#130=COMPOSITE_CURVE('',(#131),.F.);\n\
        #131=COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#107);\n\
        #140=ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE('c',(),#141,.GPS_DATA.,2.,(#142));\n\
        #141=GEOMETRIC_SET('note',(#109,#143));\n#142=ANNOTATION_TO_MODEL_LEADER_LINE('',(#144,#145));\n\
        #143=PLANAR_BOX('',2.,3.,#109);\n#144=APLL_POINT('',(0.,0.,0.),.NONE.);\n\
        #145=APLL_POINT_WITH_SURFACE('',(0.,0.,1.),.DOT.,#21);\n\
        #150=ANNOTATION_PLANE('',(),#151,(#101));\n#151=PLANE('',#109);\n\
        #160=DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER('','',#161,#100,#101,#140);\n\
        #161=SHAPE_ASPECT('',$,#13,.T.);\n#162=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#161,#20,#21);\n\
        #163=DRAUGHTING_CALLOUT_RELATIONSHIP('','',#101,#101);\n";
    let whole = read(&file(AP242, MM, good), &ReadOptions::default());
    assert!(whole.skipped.is_empty(), "{:?}", whole.skipped);
    // Where a value starts and ends: after `(` or `,`, to the next `(`, `)` or `,`.
    let bytes = good.as_bytes();
    let mut spans = Vec::new();
    for (k, _) in good.match_indices(['(', ',']) {
        let from = k + 1;
        let to = (from..bytes.len())
            .find(|j| matches!(bytes[*j], b'(' | b')' | b','))
            .unwrap();
        if to > from {
            spans.push((from, to));
        }
    }
    let mut unread = 0;
    for (from, to) in &spans {
        for wrong in [
            "$", "*", "#999", "#101", "#5", "-1.", "1.E300", "0", "'x'", ".X.", "()", "(#101)",
        ] {
            let text = format!("{}{wrong}{}", &good[..*from], &good[*to..]);
            // What is not a file any more (a typed value's name replaced) is the parser's to
            // refuse.
            let whole = format!(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
                 FILE_SCHEMA(('{AP242}'));\nENDSEC;\nDATA;\n{text}ENDSEC;\nEND-ISO-10303-21;\n"
            );
            if scx_p21::parse(&whole).is_err() {
                continue;
            }
            let r = read(&file(AP242, MM, &text), &ReadOptions::default());
            assert_eq!(r.callouts.len(), 1, "{wrong} for {}", &good[*from..*to]);
            for d in &r.callouts[0].drawings {
                assert!(d.length().is_finite());
            }
            unread += usize::from(!r.skipped.is_empty());
        }
    }
    // Most values matter: a wrong one is seen.
    assert!(unread > spans.len() * 4, "{unread} of {}", spans.len());
}

/// The file of `m` callouts, each one occurrence `kind` of the item #50 (`more` after it), and
/// `entities`.
fn all_of_one(m: usize, kind: &str, more: &str, entities: &str) -> Exchange {
    let mut s = entities.to_owned();
    let mut shown = Vec::new();
    for k in 0..m {
        let id = 1000 + 2 * k;
        shown.push(format!("#{id}"));
        writeln!(
            s,
            "#{id}=DRAUGHTING_CALLOUT('c{k}',(#{}));\n#{}={kind}('c{k}',(),#50{more});",
            id + 1,
            id + 1
        )
        .unwrap();
    }
    writeln!(s, "#100=DRAUGHTING_MODEL('',({}),#5);", shown.join(",")).unwrap();
    file(AP242, MM, &s)
}

/// A list many callouts share is counted before it is walked, for each of them, whatever comes of
/// its entries: curves, points and leader lines that are not there, strips too short, triangles
/// that are none. What is listed stays within the budgets, and every callout is there.
#[test]
fn long_lists_named_again_and_again_stop_at_the_budget() {
    let (n, m) = (100_000, 60);
    let many = |one: &str| vec![one; n].join(",");
    let read = |ex: &Exchange| {
        let r = read(ex, &ReadOptions::default());
        assert_eq!(r.callouts.len(), m);
        let over = r.skipped.iter().filter(|s| s.why == Skip::TooMuch).count();
        (r.skipped.len() - over, over)
    };
    let fits = MAX_ENTRIES / n;
    let set = format!("#50=GEOMETRIC_CURVE_SET('',({}));\n", many("#999"));
    let ex = all_of_one(m, "ANNOTATION_CURVE_OCCURRENCE", "", &set);
    let (broken, over) = read(&ex);
    // The one entity that is missing is listed once.
    assert_eq!(broken, 1);
    assert!(over >= m - fits);
    let set = format!("#50=GEOMETRIC_SET('',({}));\n", many("#999"));
    let placed = "ANNOTATION_PLACEHOLDER_OCCURRENCE";
    let (broken, over) = read(&all_of_one(m, placed, ",.GPS_DATA.,1.", &set));
    assert!(broken <= MAX_ENTRIES + m && over >= m - fits);
    let points = "#51=COORDINATES_LIST('',3,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.)));\n";
    let drawn = "TESSELLATED_ANNOTATION_OCCURRENCE";
    let strips = format!(
        "#50=TESSELLATED_GEOMETRIC_SET('',(#52));\n{points}#52=TESSELLATED_CURVE_SET('',#51,({},(1)));\n",
        many("(0001,0002)")
    );
    let (broken, over) = read(&all_of_one(m, drawn, "", &strips));
    assert!(broken <= fits && over >= m - fits, "{broken} {over}");
    // No area: nothing is read, and each is counted.
    for list in [
        "TRIANGULATED_SURFACE_SET('',#51,3,(),(),({}))",
        "COMPLEX_TRIANGULATED_SURFACE_SET('',#51,3,(),(),({}),())",
    ] {
        let flat = format!(
            "#50=TESSELLATED_GEOMETRIC_SET('',(#52));\n{points}#52={};\n",
            list.replace("{}", &many("(0001,0001,0002)"))
        );
        let (broken, over) = read(&all_of_one(m, drawn, "", &flat));
        assert_eq!((broken, over), (0, m - MAX_TRIANGLES / n));
    }
}

/// Planes, callouts and models that all name one another: the models listed stay within the
/// budget, and the callouts past it are read without theirs and listed.
#[test]
fn a_plane_of_many_callouts_in_many_models_stops_at_the_budget() {
    let n = 3000;
    let mut s = String::new();
    let ids: Vec<String> = (0..n).map(|k| format!("#{}", 1000 + k)).collect();
    for id in &ids {
        writeln!(s, "{id}=DRAUGHTING_CALLOUT('c',());").unwrap();
    }
    writeln!(s, "#50=ANNOTATION_PLANE('',(),#51,({}));", ids.join(",")).unwrap();
    for k in 0..n {
        writeln!(s, "#{}=DRAUGHTING_MODEL('',(#50),#5);", 10_000 + k).unwrap();
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    assert_eq!(r.callouts.len(), n);
    let models: usize = r.callouts.iter().map(|c| c.models.len()).sum();
    let whole = r.callouts.iter().filter(|c| c.models.len() == n).count();
    assert!(models <= MAX_ENTRIES && models == whole * n && whole > MAX_ENTRIES / n - 3);
    let over = r.skipped.iter().filter(|s| s.why == Skip::TooMuch).count();
    assert_eq!(over, n - whole);
}

/// Datum features that all leave their faces to one datum: each face is counted for each.
#[test]
fn a_datum_of_many_features_stops_at_the_budget() {
    let (n, m) = (20_000, 100);
    let mut s = "#100=DRAUGHTING_MODEL('',(#101),#5);\n#101=DRAUGHTING_CALLOUT('c',());\n\
        #50=DATUM('',$,#13,.F.,'A');\n"
        .to_owned();
    for k in 0..n {
        let id = 100_000 + 2 * k;
        writeln!(
            s,
            "#{id}=ADVANCED_FACE('',(),$,.T.);\n\
             #{}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,#20,#{id});",
            id + 1
        )
        .unwrap();
    }
    for k in 0..m {
        let id = 1000 + 3 * k;
        writeln!(
            s,
            "#{id}=DATUM_FEATURE('',$,#13,.T.);\n#{}=SHAPE_ASPECT_RELATIONSHIP('',$,#{id},#50);\n\
             #{}=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#{id},#100,#101);",
            id + 1,
            id + 2
        )
        .unwrap();
    }
    let r = read(&file(AP242, MM, &s), &ReadOptions::default());
    let read = r.aspects.values().filter(|a| a.len() == n).count();
    let over = r.skipped.iter().filter(|s| s.why == Skip::TooMuch).count();
    assert_eq!((read, over), (MAX_ITEMS / (n + 1), m - MAX_ITEMS / (n + 1)));
}
