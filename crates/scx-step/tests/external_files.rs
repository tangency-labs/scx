// Written for solidcorex (issue #430).
//! The external files of a part, on small synthetic files written after the CAx-IF recommended
//! practices for external references (3.1, sections 5.2, 6.1 and 6.2): the two ways a document
//! is given to a part, where its name is looked for, managed documents, names that lead out of
//! the folder, and files built to ask for very many.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_p21::parse;
use scx_step::external::{ExternalFile, Location, MAX_EXTERNAL_FILES, Mark, named};
use scx_step::{ImportWarning, Imported, ReadOptions, read};

fn read_data(data: &str) -> Imported {
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
         FILE_NAME('t','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
         #8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n\
         #9=APPLICATION_CONTEXT('');\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    let parsed = parse(&text).unwrap_or_else(|e| panic!("{}\n{text}", e.one_line()));
    read(&parsed.exchange, &ReadOptions::default()).unwrap()
}

/// Product `#k`, its version `#k+1` and its definition `#k+2`.
fn part(k: u64) -> String {
    format!(
        "#{k}=PRODUCT('p{k}','part {k}','',());\n\
         #{}=PRODUCT_DEFINITION_FORMATION('','',#{k});\n\
         #{}=PRODUCT_DEFINITION('design','',#{},#8);\n",
        k + 1,
        k + 2,
        k + 1
    )
}

/// The file `#k` named `name` in `folder`.
fn file(k: u64, name: &str, folder: &str) -> String {
    format!(
        "#{k}=DOCUMENT_FILE('id of {k}','',$,#{},'',$);\n#{}=DOCUMENT_TYPE('geometry');\n\
         #{}=APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT('{name}',#{},#{},(#{k}));\n\
         #{}=IDENTIFICATION_ROLE('external document id and location',$);\n\
         #{}=EXTERNAL_SOURCE(IDENTIFIER('{folder}'));\n",
        k + 1,
        k + 1,
        k + 2,
        k + 3,
        k + 4,
        k + 3,
        k + 4
    )
}

fn files(i: &Imported, definition: u64) -> &[ExternalFile] {
    &i.products
        .parts
        .iter()
        .find(|p| p.definition == definition)
        .unwrap()
        .external_files
}

fn left_out(i: &Imported) -> bool {
    i.report
        .warnings
        .iter()
        .any(|w| matches!(w, ImportWarning::ExternalFilesLeftOut { .. }))
}

/// The practices' section 6.1, with a format property and the statement that the file is the
/// shape. The file is given in both of the ways files are given, and listed once.
#[test]
fn a_part_lists_the_file_that_defines_it() {
    let i = read_data(&format!(
        "{}{}{}\
         #20=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #21=PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('d','',#20,#8,(#40));\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#21));\n\
         #61=PROPERTY_DEFINITION('external definition',$,#40);\n\
         #62=PROPERTY_DEFINITION('document property','',#40);\n\
         #63=PROPERTY_DEFINITION_REPRESENTATION(#62,#64);\n\
         #64=REPRESENTATION('document format',(#65),#9);\n\
         #65=DESCRIPTIVE_REPRESENTATION_ITEM('data format','STEP AP242');\n\
         #66=APPLIED_IDENTIFICATION_ASSIGNMENT('7',#67,(#40));\n\
         #67=IDENTIFICATION_ROLE('owner',$);\n\
         #68=APPLIED_IDENTIFICATION_ASSIGNMENT('B',#69,(#40));\n\
         #69=IDENTIFICATION_ROLE('version',$);\n",
        part(10),
        part(30),
        file(40, "part1.stp", "./part_dir/"),
    ));
    assert_eq!(
        files(&i, 21),
        [ExternalFile {
            document: 40,
            id: "id of 40".into(),
            version: "B".into(),
            name: "part1.stp".into(),
            folder: "./part_dir/".into(),
            kind: "geometry".into(),
            format: "STEP AP242".into(),
            defines_shape: true,
        }]
    );
    assert_eq!(
        files(&i, 21)[0].location(),
        Location::Below("./part_dir/part1.stp".into())
    );
    // The other part, and the product's other definition, have none.
    assert!(files(&i, 32).is_empty());
    assert!(files(&i, 12).is_empty());
    assert!(!left_out(&i));
}

/// A document given to a product version or to a product is all its definitions'.
#[test]
fn a_document_of_a_product_or_its_version_is_its_definitions() {
    let i = read_data(&format!(
        "{}{}{}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#11,#20));\n\
         #61=CC_DESIGN_SPECIFICATION_REFERENCE(#50,'',(#12));\n",
        part(10),
        part(20),
        file(40, "a.stp", ""),
        file(50, "b.stp", ""),
    ));
    let names = |d| -> Vec<_> { files(&i, d).iter().map(|f| f.name.clone()).collect() };
    assert_eq!(names(12), ["a.stp", "b.stp"]);
    assert_eq!(names(22), ["a.stp"]);
}

/// Section 5.2.3.1: the assigned id, else the source's text, else the document's own id.
#[test]
fn a_file_name_is_looked_for_where_the_practices_say() {
    let i = read_data(&format!(
        "{}{}{}#50=DOCUMENT_FILE('c.stp','',$,#51,'',$);\n#51=DOCUMENT_TYPE('drawing');\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n\
         #61=APPLIED_DOCUMENT_REFERENCE(#45,'',(#12));\n\
         #62=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12));\n",
        part(10),
        file(40, "a.stp", "x"),
        file(45, "", "y/b.stp"),
    ));
    let at: Vec<_> = files(&i, 12)
        .iter()
        .map(|f| f.location().text().to_owned())
        .collect();
    assert_eq!(at, ["x/a.stp", "y/b.stp", "c.stp"]);
    assert_eq!(files(&i, 12)[2].kind, "drawing");
    assert!(!files(&i, 12)[2].defines_shape);
}

/// Section 6.2: the reference is to a managed document, whose version's definition lists the
/// file. The practices' example writes the reference's ends the other way round.
#[test]
fn a_managed_documents_files_are_the_parts() {
    // The equivalence may name the document's product, its version or its definition.
    for (reference, is) in [
        ("(#50,'equivalence',(#12))", 31),
        ("(#12,'equivalence',(#50))", 31),
        ("(#50,'equivalence',(#12))", 30),
        ("(#50,'equivalence',(#12))", 62),
    ] {
        let i = read_data(&format!(
            "{}{}{}#50=DOCUMENT('','','',#41);\n\
             #60=APPLIED_DOCUMENT_REFERENCE{reference};\n\
             #61=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#50,#{is});\n\
             #62=PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('d','',#31,#8,(#40));\n",
            part(10),
            part(30),
            file(40, "part2.stp", ""),
        ));
        assert_eq!(files(&i, 12).len(), 1, "{reference} {is}");
        assert_eq!(files(&i, 12)[0].name, "part2.stp");
        // The document's own product is not a part the file defines.
        assert!(files(&i, 62).is_empty(), "{is}");
        // The managed document is read for its file, so it is not among what is unused.
        let unused = |w: &&ImportWarning| matches!(w, ImportWarning::Unused { what, .. } if what == "documents");
        assert_eq!(i.report.warnings.iter().find(unused), None, "{is}");
    }
}

/// A printout, a title and a reference to nothing are no files.
#[test]
fn what_is_no_file_is_not_listed() {
    let i = read_data(&format!(
        "{}{}#46=DOCUMENT_REPRESENTATION_TYPE('physical',#40);\n\
         #50=DOCUMENT('ISO 2768','','',#41);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n\
         #61=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12));\n\
         #62=APPLIED_DOCUMENT_REFERENCE(#99,'',(#12,#98));\n\
         #63=APPLIED_DOCUMENT_REFERENCE($,'',$);\n\
         #64=APPLIED_DOCUMENT_REFERENCE();\n",
        part(10),
        file(40, "cabinet 3", ""),
    ));
    assert!(files(&i, 12).is_empty());
}

/// A name that leads out of the folder comes back as it is written, and marked.
#[test]
fn a_name_that_leaves_the_folder_is_marked_text() {
    let i = read_data(&format!(
        "{}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n",
        part(10),
        file(40, "../../x.stp", ""),
    ));
    assert_eq!(files(&i, 12)[0].name, "../../x.stp");
    assert_eq!(
        files(&i, 12)[0].location(),
        Location::Marked {
            text: "../../x.stp".into(),
            why: Mark::Climbs,
        }
    );
}

#[test]
fn every_way_out_of_the_folder_is_marked() {
    let at = |folder: &str, name: &str| ExternalFile {
        document: 1,
        id: String::new(),
        version: String::new(),
        name: name.into(),
        folder: folder.into(),
        kind: String::new(),
        format: String::new(),
        defines_shape: false,
    };
    for (folder, name, why) in [
        ("", "", Mark::Unnamed),
        ("parts/", " ", Mark::Unnamed),
        ("", ".", Mark::Unnamed),
        ("", "parts/", Mark::Unnamed),
        ("parts", "./", Mark::Unnamed),
        ("", "parts\\. ", Mark::Unnamed),
        ("", "parts%2f", Mark::Unnamed),
        ("", "..", Mark::Climbs),
        ("..", "x.stp", Mark::Climbs),
        ("a/../../", "x.stp", Mark::Climbs),
        ("", "a\\..\\..\\x.stp", Mark::Climbs),
        ("", ".. /x.stp", Mark::Climbs),
        ("", "%2E%2e/x.stp", Mark::Climbs),
        ("", "..%2fx.stp", Mark::Climbs),
        ("", "/etc/x.stp", Mark::Absolute),
        // Joined as paths, the folder is dropped and the root stays.
        ("parts", "/etc/x.stp", Mark::Absolute),
        ("", "\\\\server\\share\\x.stp", Mark::Absolute),
        ("", "C:\\x.stp", Mark::Absolute),
        ("parts", "c:x.stp", Mark::Absolute),
        ("~", "x.stp", Mark::Absolute),
        ("", "~/x.stp", Mark::Absolute),
        ("", "~alice/x.stp", Mark::Absolute),
        ("~alice", "x.stp", Mark::Absolute),
        ("", "https://example.com/x.stp", Mark::Address),
        ("file:", "x.stp", Mark::Address),
        ("", "NUL.stp", Mark::Device),
        ("", "con", Mark::Device),
        ("parts", "COM1.step", Mark::Device),
        ("", "parts/lpt9 .x.stp", Mark::Device),
        ("", "com\u{b2}.stp", Mark::Device),
        ("", "CONIN$", Mark::Device),
        ("aux", "x.stp", Mark::Device),
        ("", "%4eUL.stp", Mark::Device),
        ("", "COM%C2%B2.stp", Mark::Device),
        ("parts", "lpt%c2%b9", Mark::Device),
        ("", "a/%E3%80%80/..%E3%80%80/x.stp", Mark::Climbs),
        ("", "a%C2%85b.stp", Mark::Odd),
        ("", "a\nb.stp", Mark::Odd),
        ("", "a b:c.stp", Mark::Odd),
    ] {
        let l = at(folder, name).location();
        assert_eq!(l.mark(), Some(why), "{folder:?} {name:?}");
        assert!(l.text().contains(name), "{folder:?} {name:?}");
    }
    for (folder, name, text) in [
        ("", "x.stp", "x.stp"),
        ("parts", "x.stp", "parts/x.stp"),
        ("parts\\", "x.stp", "parts\\x.stp"),
        ("./parts/", "x..y.stp", "./parts/x..y.stp"),
        ("parts", "x~1.stp", "parts/x~1.stp"),
        ("", "null.stp", "null.stp"),
        ("", "COM10.stp", "COM10.stp"),
        ("", "x.nul.stp", "x.nul.stp"),
        ("", "comb.stp", "comb.stp"),
        ("console", "100%.stp", "console/100%.stp"),
        // Escapes that are no text stay as they are, and none is taken for another's part.
        ("", "COM%C2.stp", "COM%C2.stp"),
        ("", "COM%B2%C2.stp", "COM%B2%C2.stp"),
        ("", "COM%C2x%B2.stp", "COM%C2x%B2.stp"),
        ("", "Gr%C3%B6%C3%9Fe%2.stp", "Gr%C3%B6%C3%9Fe%2.stp"),
        ("", "Größe 5.stp", "Größe 5.stp"),
    ] {
        assert_eq!(at(folder, name).location(), Location::Below(text.into()));
    }
}

/// `n` documents given to `n` parts by one list each are `n * n` files from `2 n` records.
#[test]
fn a_small_file_that_asks_for_very_many_is_cut_and_says_so() {
    let n: u64 = 400;
    assert!((n * n) as usize > MAX_EXTERNAL_FILES);
    let parts: String = (0..n).map(|k| part(1_000 + 10 * k)).collect();
    let items: Vec<_> = (0..n).map(|k| format!("#{}", 1_002 + 10 * k)).collect();
    let items = items.join(",");
    let docs: String = (0..n)
        .map(|k| {
            let d = 10_000 + 10 * k;
            format!(
                "#{d}=DOCUMENT_FILE('f{k}','',$,$,'',$);\n\
                 #{}=APPLIED_DOCUMENT_REFERENCE(#{d},'',({items}));\n",
                d + 1
            )
        })
        .collect();
    let i = read_data(&format!("{parts}{docs}"));
    let given: usize = i
        .products
        .parts
        .iter()
        .map(|p| p.external_files.len())
        .sum();
    assert_eq!(given, MAX_EXTERNAL_FILES);
    assert!(left_out(&i));
}

/// One long name shared by many parts is not copied for each without end.
#[test]
fn a_long_name_shared_by_many_parts_is_cut_and_says_so() {
    let n: u64 = 64;
    let name = "n".repeat(1 << 20);
    let parts: String = (0..n).map(|k| part(1_000 + 10 * k)).collect();
    let items: Vec<_> = (0..n).map(|k| format!("#{}", 1_002 + 10 * k)).collect();
    let i = read_data(&format!(
        "{parts}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',({}));\n",
        file(40, &name, ""),
        items.join(",")
    ));
    let bytes: usize = i
        .products
        .parts
        .iter()
        .flat_map(|p| &p.external_files)
        .map(|f| f.name.len())
        .sum();
    assert!(bytes > 0 && bytes <= scx_step::external::MAX_EXTERNAL_TEXT);
    assert!(left_out(&i));
}

/// A managed document whose list of files is long and names none is not gone through again for
/// each reference to it: 30,000 references to 100,000 entries would be 3e9 steps, and seconds.
#[test]
fn a_long_list_that_names_no_file_is_read_once() {
    let unset = "$,".repeat(100_000);
    let references: String = (0..30_000)
        .map(|k| format!("#{}=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12));\n", 1_000 + k))
        .collect();
    let i = read_data(&format!(
        "{}{}{}#50=DOCUMENT('','','',#41);\n\
         #61=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#50,#31);\n\
         #62=PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('d','',#31,#8,({unset}#40));\n\
         {references}",
        part(10),
        part(30),
        file(40, "part2.stp", ""),
    ));
    assert_eq!(files(&i, 12).len(), 1);
}

/// Only an identification that says where the file is names it: not its number in a data
/// management system, whichever of the two comes first.
#[test]
fn an_identification_in_another_role_is_no_file_name() {
    let numbered = |k: u64, role: &str| {
        format!(
            "#{k}=APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT('PDM-4711',#{},#{},(#40));\n\
             #{}={role};\n#{}=EXTERNAL_SOURCE(IDENTIFIER('PDM'));\n",
            k + 1,
            k + 2,
            k + 1,
            k + 2
        )
    };
    let reference = "#90=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n";
    let located = file(40, "real.stp", "parts/");
    let at = |data: String| {
        let i = read_data(&format!("{}{data}{reference}", part(10)));
        files(&i, 12)[0].location().text().to_owned()
    };
    for k in [30, 60] {
        for role in [
            "IDENTIFICATION_ROLE('PDM number',$)",
            "CARTESIAN_POINT('',$)",
        ] {
            assert_eq!(
                at(numbered(k, role) + &located),
                "parts/real.stp",
                "{k} {role}"
            );
        }
    }
    // With no location, the document's own id is the name.
    let bare = "#40=DOCUMENT_FILE('own.stp','',$,$,'',$);\n";
    let number = numbered(30, "IDENTIFICATION_ROLE('PDM number',$)");
    assert_eq!(at(number + bare), "own.stp");
    // An identification with no role is taken, and so are the practices' other roles.
    for role in ["", "URL", "exernal document id and location"] {
        let role = format!("IDENTIFICATION_ROLE('{role}',$)");
        assert_eq!(at(numbered(30, &role) + bare), "PDM/PDM-4711");
    }
}

/// Files are listed in entity order of the records that give them, whatever their form.
#[test]
fn files_come_in_the_order_of_the_records_that_give_them() {
    let listed = |k: u64| {
        format!(
            "#20=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
             #{k}=PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('d','',#20,#8,(#40));\n"
        )
    };
    for (list, first, last) in [
        (25, "listed.stp", "given.stp"),
        (70, "given.stp", "listed.stp"),
    ] {
        // Written last to first: the entity ids count, not the lines.
        let i = read_data(&format!(
            "#60=APPLIED_DOCUMENT_REFERENCE(#50,'',(#{list}));\n{}{}{}{}",
            listed(list),
            file(40, "listed.stp", ""),
            file(50, "given.stp", ""),
            part(10),
        ));
        let names: Vec<_> = files(&i, list).iter().map(|f| &f.name).collect();
        assert_eq!(names, [first, last]);
    }
}

/// The same records written as complex instances, each record with its own attributes only.
#[test]
fn complex_instances_are_read_as_simple_ones() {
    let i = read_data(&format!(
        "{}#40=(DOCUMENT('id of 40','','',#41)DOCUMENT_FILE());\n\
         #41=DOCUMENT_TYPE('geometry');\n\
         #42=(APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT((#40))\
         EXTERNAL_IDENTIFICATION_ASSIGNMENT(#44)IDENTIFICATION_ASSIGNMENT('a.stp',#43));\n\
         #43=IDENTIFICATION_ROLE('external document id and location',$);\n\
         #44=EXTERNAL_SOURCE(IDENTIFIER('parts/'));\n\
         #60=(APPLIED_DOCUMENT_REFERENCE((#12))DOCUMENT_REFERENCE(#40,''));\n\
         #61=(APPLIED_IDENTIFICATION_ASSIGNMENT((#40))IDENTIFICATION_ASSIGNMENT('B',#62));\n\
         #62=IDENTIFICATION_ROLE('version',$);\n\
         #63=PROPERTY_DEFINITION('document property','',#40);\n\
         #64=PROPERTY_DEFINITION_REPRESENTATION(#63,#65);\n\
         #65=REPRESENTATION('document format',(#66),#9);\n\
         #66=(DESCRIPTIVE_REPRESENTATION_ITEM('STEP AP242')REPRESENTATION_ITEM('data format'));\n",
        part(10),
    ));
    let [f] = files(&i, 12) else {
        panic!("{:?}", files(&i, 12))
    };
    assert_eq!(f.location(), Location::Below("parts/a.stp".into()));
    assert_eq!(f.kind, "geometry");
    assert_eq!((f.version.as_str(), f.format.as_str()), ("B", "STEP AP242"));
    // A managed document, its equivalence and its version complex; the reference is to the
    // part's own version, a complex instance too, or the other way round.
    for reference in ["(#50,'',(#21))", "(#21,'',(#50))", "(#20,'',(#50))"] {
        let i = read_data(&format!(
            "{}{}#20=PRODUCT('p','p','',());\n\
             #21=(AAA_VERSION()PRODUCT_DEFINITION_FORMATION('','',#20));\n\
             #22=PRODUCT_DEFINITION('design','',#21,#8);\n\
             #31=PRODUCT_DEFINITION_FORMATION('','',#30);\n#30=PRODUCT('d','d','',());\n\
             #50=DOCUMENT('','','',#41);\n#60=APPLIED_DOCUMENT_REFERENCE{reference};\n\
             #61=(DOCUMENT_PRODUCT_ASSOCIATION('equivalence','',#50,#31)\
             DOCUMENT_PRODUCT_EQUIVALENCE());\n\
             #62=PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('d','',#31,#8,(#40));\n",
            part(10),
            file(40, "b.stp", ""),
        ));
        assert_eq!(files(&i, 22).len(), 1, "{reference}");
        assert!(files(&i, 62).is_empty(), "{reference}");
    }
}

/// A document two parts share defines the shape of the one whose shape it is tied to; tied to
/// none, it is both parts'.
#[test]
fn a_shared_document_defines_the_shape_it_is_tied_to() {
    let shape = |k: u64, definition: u64| {
        format!(
            "#{k}=PRODUCT_DEFINITION_SHAPE('','',#{definition});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{k},#{});\n\
             #{}=SHAPE_REPRESENTATION('',(),#9);\n",
            k + 1,
            k + 2,
            k + 2
        )
    };
    let flags = |tie: &str, shape: &dyn Fn(u64, u64) -> String| {
        let i = read_data(&format!(
            "{}{}{}{}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12,#22));\n\
             #61=PROPERTY_DEFINITION('external definition',$,#40);\n{tie}",
            part(10),
            part(20),
            file(40, "a.stp", ""),
            shape(70, 12),
            shape(80, 22),
        ));
        [12, 22].map(|d| files(&i, d)[0].defines_shape)
    };
    assert_eq!(flags("", &shape), [true, true]);
    // The shape of a part through a plain property, through a property of its shape, and as
    // complex instances.
    let plain = |k, d| shape(k, d).replace("PRODUCT_DEFINITION_SHAPE", "PROPERTY_DEFINITION");
    let of_shape = |k: u64, d: u64| {
        format!(
            "#{}=PRODUCT_DEFINITION_SHAPE('','',#{d});\n{}",
            k + 3,
            plain(k, k + 3)
        )
    };
    let complex = |k: u64, d: u64| {
        format!(
            "#{k}=(PRODUCT_DEFINITION_SHAPE()PROPERTY_DEFINITION('','',#{d}));\n\
             #{}=(PROPERTY_DEFINITION_REPRESENTATION(#{k},#{})SHAPE_DEFINITION_REPRESENTATION());\n\
             #{}=SHAPE_REPRESENTATION('',(),#9);\n",
            k + 1,
            k + 2,
            k + 2
        )
    };
    let forms: [&dyn Fn(u64, u64) -> String; 4] = [&shape, &plain, &of_shape, &complex];
    for (kind, shape) in ["PROPERTY", "SHAPE"]
        .into_iter()
        .flat_map(|kind| forms.map(|form| (kind, form)))
    {
        let tie = |rep| format!("#62={kind}_DEFINITION_REPRESENTATION(#61,#{rep});\n");
        assert_eq!(flags(&tie(72), shape), [true, false]);
        assert_eq!(flags(&tie(82), shape), [false, true]);
        assert_eq!(flags(&tie(99), shape), [true, true]);
    }
}

/// The issue's first case: two uses of `bolt.stp` and one of `plate.stp` are two files, the
/// bolt's with two users. A second part that names the bolt's file, through a document of its
/// own, is one more user of the same entry.
#[test]
fn a_file_is_named_once_with_its_users() {
    let used = |k: u64, child: u64| {
        format!("#{k}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u{k}','','',#12,#{child},$);\n")
    };
    let given =
        |k: u64, d: u64, to: &str| format!("#{k}=APPLIED_DOCUMENT_REFERENCE(#{d},'',({to}));\n");
    let assembly = [
        part(10),
        part(20),
        part(30),
        file(40, "bolt.stp", ""),
        file(50, "plate.stp", ""),
        used(71, 22),
        used(72, 22),
        used(73, 32),
        given(61, 40, "#22"),
        given(62, 50, "#32"),
    ]
    .concat();
    let users = |i: &Imported| -> Vec<_> {
        named(&i.products)
            .into_iter()
            .map(|n| (n.file.name.clone(), n.parts, n.uses))
            .collect()
    };
    assert_eq!(
        users(&read_data(&assembly)),
        [
            ("bolt.stp".to_owned(), vec![1], 2),
            ("plate.stp".to_owned(), vec![2], 1)
        ]
    );
    let more = [
        file(80, "bolt.stp", ""),
        given(63, 80, "#32"),
        given(64, 80, "#22"),
    ]
    .concat();
    assert_eq!(
        users(&read_data(&(assembly + &more))),
        [
            ("bolt.stp".to_owned(), vec![1, 2], 3),
            ("plate.stp".to_owned(), vec![2], 1)
        ]
    );
}

/// A long blank text that many identifications share, as their role or as their source, is looked
/// at once: 20,000 looks at 256 KiB would be 5e9 characters, and seconds.
#[test]
fn a_long_text_shared_by_many_records_is_read_once() {
    let blank = " ".repeat(1 << 18);
    let assigned = |kind: &str, name: &str, rest: &str| -> String {
        (0..20_000)
            .map(|k| format!("#{}={kind}('{name}',#51,{rest}(#99));\n", 1_000 + k))
            .collect()
    };
    for (role, source, many) in [
        (
            &*blank,
            "",
            assigned("APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT", "x", "#52,"),
        ),
        (
            &*blank,
            "",
            assigned("APPLIED_IDENTIFICATION_ASSIGNMENT", "x", ""),
        ),
        (
            "",
            &*blank,
            assigned("APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT", "", "#52,"),
        ),
    ] {
        let i = read_data(&format!(
            "{}{}#51=IDENTIFICATION_ROLE('{role}',$);\n#52=EXTERNAL_SOURCE('{source}');\n\
             #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n{many}",
            part(10),
            file(40, "a.stp", ""),
        ));
        assert_eq!(files(&i, 12)[0].name, "a.stp");
    }
}

/// A file is not given with a flag the limit kept from being decided: it is left out and said.
#[test]
fn a_file_whose_shape_is_not_decided_within_the_limit_is_left_out() {
    // `looks` references to a document that is no file take a step each. The document defines two shapes, #72 of
    // the other part and #82 of this one, which has a third.
    let after = |looks: usize| {
        let nothing = vec!["#12"; looks].join(",");
        let tied: String = (0..3)
            .map(|k| {
                let (rep, of) = (72 + 10 * k, [22, 12, 12][k]);
                let tie = if k < 2 {
                    format!(
                        "#{}=PROPERTY_DEFINITION_REPRESENTATION(#61,#{rep});\n",
                        62 + k
                    )
                } else {
                    String::new()
                };
                format!(
                    "#{}=PRODUCT_DEFINITION_SHAPE('','',#{of});\n\
                     #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{rep});\n\
                     #{rep}=SHAPE_REPRESENTATION('',(),#9);\n{tie}",
                    rep - 2,
                    rep - 1,
                    rep - 2
                )
            })
            .collect();
        read_data(&format!(
            "{}{}{}{tied}#57=DOCUMENT('a title','','',$);\n\
             #58=APPLIED_DOCUMENT_REFERENCE(#57,'',({nothing}));\n\
             #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n\
             #61=PROPERTY_DEFINITION('external definition',$,#40);\n",
            part(10),
            part(20),
            file(40, "a.stp", ""),
        ))
    };
    // One step for the file and one for the shape that is not this part's.
    let i = after(MAX_EXTERNAL_FILES - 2);
    assert!(files(&i, 12)[0].defines_shape && !left_out(&i));
    let i = after(MAX_EXTERNAL_FILES - 1);
    assert!(files(&i, 12).is_empty() && left_out(&i));
}

/// A document tied to very many shapes, this part's last, costs one look for a part of one shape.
#[test]
fn a_part_of_one_shape_is_found_among_very_many() {
    let n = MAX_EXTERNAL_FILES as u64 + 10;
    let others: String = (0..n)
        .map(|k| {
            let at = 1_000 + 3 * k;
            format!(
                "#{at}=REPRESENTATION('',(),#9);\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#61,#{at});\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#70,#{at});\n",
                at + 1,
                at + 2
            )
        })
        .collect();
    let i = read_data(&format!(
        "{}{}{}{others}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n\
         #61=PROPERTY_DEFINITION('external definition',$,#40);\n\
         #70=PRODUCT_DEFINITION_SHAPE('','',#22);\n\
         #80=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #900001=PROPERTY_DEFINITION_REPRESENTATION(#61,#900003);\n\
         #900002=SHAPE_DEFINITION_REPRESENTATION(#80,#900003);\n\
         #900003=SHAPE_REPRESENTATION('',(),#9);\n",
        part(10),
        part(20),
        file(40, "a.stp", ""),
    ));
    assert!(files(&i, 12)[0].defines_shape && !left_out(&i));
}

/// Two parts, #12 with the shape #72 and #22 with the shape #82, and a document given to both that
/// is tied to `tie`: whose shape it defines, with the records `more`.
fn tied(tie: u64, more: &str) -> [bool; 2] {
    let shape = |k: u64, definition: u64| {
        format!(
            "#{k}=PRODUCT_DEFINITION_SHAPE('','',#{definition});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{k},#{});\n\
             #{}=SHAPE_REPRESENTATION('',(),#9);\n",
            k + 1,
            k + 2,
            k + 2
        )
    };
    let i = read_data(&format!(
        "{}{}{}{}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12,#22));\n\
         #61=PROPERTY_DEFINITION('external definition',$,#40);\n\
         #62=PROPERTY_DEFINITION_REPRESENTATION(#61,#{tie});\n{more}",
        part(10),
        part(20),
        file(40, "a.stp", ""),
        shape(70, 12),
        shape(80, 22),
    ));
    [12, 22].map(|d| files(&i, d)[0].defines_shape)
}

/// A part's mass, or a validation property of its shape, has a representation that is no shape:
/// a document tied to it is tied to no part's shape.
#[test]
fn an_ordinary_propertys_representation_is_no_shape() {
    for (property, link, first) in [
        (
            "PROPERTY_DEFINITION('mass','',#12)",
            "PROPERTY",
            [true, true],
        ),
        (
            "PROPERTY_DEFINITION('volume','',#70)",
            "PROPERTY",
            [true, true],
        ),
        ("PROPERTY_DEFINITION('','',#12)", "SHAPE", [true, false]),
        (
            "PRODUCT_DEFINITION_SHAPE('','',#12)",
            "PROPERTY",
            [true, false],
        ),
    ] {
        let more = format!(
            "#90={property};\n#91={link}_DEFINITION_REPRESENTATION(#90,#92);\n\
             #92=REPRESENTATION('',(),#9);\n"
        );
        assert_eq!(tied(92, &more), first, "{property} {link}");
    }
}

/// Representations joined by plain relationships are one shape, as they are for the bodies; one
/// joined with a transformation is another shape, placed.
#[test]
fn a_representation_joined_to_a_parts_shape_is_that_shape() {
    let joined = "#90=SHAPE_REPRESENTATION('',(),#9);\n#91=SHAPE_REPRESENTATION('',(),#9);\n\
                  #92=SHAPE_REPRESENTATION_RELATIONSHIP('','',#72,#90);\n";
    let next = "#93=SHAPE_REPRESENTATION_RELATIONSHIP('','',#91,#90);\n";
    assert_eq!(tied(90, joined), [true, false]);
    assert_eq!(tied(91, &format!("{joined}{next}")), [true, false]);
    assert_eq!(tied(91, joined), [true, true]);
    let placed = "#93=(REPRESENTATION_RELATIONSHIP('','',#91,#90)\
                  REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#94)\
                  SHAPE_REPRESENTATION_RELATIONSHIP());\n\
                  #94=ITEM_DEFINED_TRANSFORMATION('','',#95,#95);\n\
                  #95=AXIS2_PLACEMENT_3D('',#96,$,$);\n#96=CARTESIAN_POINT('',(0.,0.,0.));\n";
    assert_eq!(tied(91, &format!("{joined}{placed}")), [true, true]);
}

/// A managed document may get its files by references too, to its definition, its version or its
/// product: they are the part's all the same, in the order of the records.
#[test]
fn a_managed_document_given_its_files_by_reference() {
    let names =
        |i: &Imported, d| -> Vec<_> { files(i, d).iter().map(|f| f.name.clone()).collect() };
    for to in [32, 31, 30] {
        for is in [32, 31, 30] {
            let i = read_data(&format!(
                "{}{}{}{}#50=DOCUMENT('','','',#41);\n\
                 #60=APPLIED_DOCUMENT_REFERENCE(#50,'equivalence',(#12));\n\
                 #61=DOCUMENT_PRODUCT_EQUIVALENCE('equivalence','',#50,#{is});\n\
                 #62=APPLIED_DOCUMENT_REFERENCE(#40,'',(#{to}));\n\
                 #63=APPLIED_DOCUMENT_REFERENCE(#45,'',(#32));\n",
                part(10),
                part(30),
                file(40, "first.stp", ""),
                file(45, "second.stp", ""),
            ));
            // With the version the document, a file of its product is one of its definition's.
            assert_eq!(names(&i, 12), ["first.stp", "second.stp"], "{to} {is}");
            assert!(names(&i, 32).is_empty(), "{to} {is}");
        }
    }
}

/// Very many references to a document's product, each of very many definitions, are gone through
/// within the limit.
#[test]
fn references_to_a_documents_many_definitions_are_bounded() {
    let n: u64 = 60_000;
    let definitions: String = (0..n)
        .map(|k| format!("#{}=PRODUCT_DEFINITION('d','',#31,#8);\n", 100_000 + k))
        .collect();
    let references: String = (0..n)
        .map(|k| {
            format!(
                "#{}=APPLIED_DOCUMENT_REFERENCE(#40,'',(#30));\n",
                200_000 + k
            )
        })
        .collect();
    let i = read_data(&format!(
        "{}{}{}#50=DOCUMENT('','','',#41);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12));\n\
         #61=DOCUMENT_PRODUCT_EQUIVALENCE('','',#50,#30);\n{definitions}{references}",
        part(10),
        part(30),
        file(40, "a.stp", ""),
    ));
    assert_eq!(files(&i, 12).len(), 1);
    assert!(left_out(&i));
}

/// The files of a managed document of several definitions, versions or equivalences are in the
/// order of the records that give them, whichever of its entities each is given to.
#[test]
fn a_managed_documents_files_are_in_order_across_its_definitions() {
    // The document's product #30 has the version #31 with #32 and #33, and the version #35 with
    // #36; a second product #90 is the same document.
    let data = |equivalences: &str| {
        let given: String = [
            (70, 53, 33),
            (71, 52, 36),
            (72, 51, 32),
            (73, 50, 31),
            (74, 54, 92),
        ]
        .iter()
        .map(|(k, d, to)| format!("#{k}=APPLIED_DOCUMENT_REFERENCE(#{d},'',(#{to}));\n"))
        .collect();
        let files: String = (50..55)
            .map(|k| format!("#{k}=DOCUMENT_FILE('f{k}','',$,$,'',$);\n"))
            .collect();
        let i = read_data(&format!(
            "{}{}{}#33=PRODUCT_DEFINITION('e','',#31,#8);\n\
             #35=PRODUCT_DEFINITION_FORMATION('2','',#30);\n\
             #36=PRODUCT_DEFINITION('f','',#35,#8);\n#45=DOCUMENT('','','',$);\n\
             #60=APPLIED_DOCUMENT_REFERENCE(#45,'',(#12));\n{equivalences}{files}{given}",
            part(10),
            part(30),
            part(90),
        ));
        files_named(&i, 12)
    };
    let is = |k: u64, what: u64| format!("#{k}=DOCUMENT_PRODUCT_EQUIVALENCE('','',#45,#{what});\n");
    assert_eq!(data(&is(61, 30)), ["f53", "f52", "f51", "f50"]);
    assert_eq!(data(&is(61, 31)), ["f53", "f51", "f50"]);
    assert_eq!(
        data(&(is(61, 90) + &is(62, 32) + &is(63, 36) + &is(64, 33))),
        ["f53", "f52", "f51", "f50", "f54"]
    );
}

/// Managed documents may name each other, or themselves, as their files. A document's files are
/// followed one level down, so such a ring ends, and the part has each file once.
#[test]
fn managed_documents_in_a_ring_end() {
    let i = read_data(&format!(
        "{}{}{}#50=DOCUMENT_FILE('a','',$,$,'',$);\n#51=DOCUMENT_FILE('b','',$,$,'',$);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12,#22,#32));\n\
         #61=APPLIED_DOCUMENT_REFERENCE(#51,'',(#22));\n\
         #62=DOCUMENT_PRODUCT_EQUIVALENCE('','',#50,#21);\n\
         #63=DOCUMENT_PRODUCT_EQUIVALENCE('','',#51,#31);\n",
        part(10),
        part(20),
        part(30),
    ));
    assert_eq!(files_named(&i, 12), ["a", "b"]);
    assert!(files(&i, 22).is_empty() && files(&i, 32).is_empty());
    assert!(!left_out(&i));
}

fn files_named(i: &Imported, definition: u64) -> Vec<String> {
    files(i, definition)
        .iter()
        .map(|f| f.name.clone())
        .collect()
}

/// Where the limit cuts a managed document's files, the first ones are kept, not those of its
/// first definition.
#[test]
fn the_limit_keeps_a_managed_documents_first_files() {
    let n = MAX_EXTERNAL_FILES as u64;
    // The second definition is given `early` first; the first one more than the limit after it.
    let late: String = (0..n)
        .map(|k| format!("#{}=APPLIED_DOCUMENT_REFERENCE(#50,'',(#32));\n", 1_000 + k))
        .collect();
    let i = read_data(&format!(
        "{}{}#33=PRODUCT_DEFINITION('e','',#31,#8);\n#45=DOCUMENT('','','',$);\n\
         #50=DOCUMENT_FILE('late','',$,$,'',$);\n#51=DOCUMENT_FILE('early','',$,$,'',$);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#45,'',(#12));\n\
         #61=DOCUMENT_PRODUCT_EQUIVALENCE('','',#45,#30);\n\
         #70=APPLIED_DOCUMENT_REFERENCE(#51,'',(#33));\n{late}",
        part(10),
        part(30),
    ));
    assert_eq!(files_named(&i, 12), ["early", "late"]);
    assert!(left_out(&i));
}

/// A managed document needs no definition: its files may be given to its version or its product,
/// and the equivalence may name either.
#[test]
fn a_managed_document_without_a_definition_has_its_files() {
    for version in [
        "PRODUCT_DEFINITION_FORMATION('1','',#30)",
        "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('1','',#30,.MADE.)",
        "(PRODUCT_DEFINITION_FORMATION('1','',#30)\
         PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE(.MADE.))",
    ] {
        for (is, to) in [(30, 30), (30, 31), (31, 30), (31, 31)] {
            let i = read_data(&format!(
                "{}#30=PRODUCT('d','d','',());\n#31={version};\n#45=DOCUMENT('','','',$);\n\
                 #50=DOCUMENT_FILE('a','',$,$,'',$);\n\
                 #60=APPLIED_DOCUMENT_REFERENCE(#45,'',(#12));\n\
                 #61=DOCUMENT_PRODUCT_EQUIVALENCE('','',#45,#{is});\n\
                 #62=APPLIED_DOCUMENT_REFERENCE(#50,'',(#{to}));\n",
                part(10),
            ));
            assert_eq!(files_named(&i, 12), ["a"], "{version} {is} {to}");
        }
    }
}

/// What a document is told of through a subtype's record, simple or complex, is read as through
/// the record itself.
#[test]
fn subtypes_of_the_records_about_documents_are_read() {
    // The statement that the document is #72's definition, as the subtype for shapes.
    let shape = |k: u64, definition: u64, name: &str| {
        format!(
            "#{k}=PRODUCT_DEFINITION_SHAPE('{name}','',#{definition});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{k},#{});\n\
             #{}=SHAPE_REPRESENTATION('',(),#9);\n",
            k + 1,
            k + 2,
            k + 2
        )
    };
    for property in [
        "PROPERTY_DEFINITION('external definition',$,#40)",
        "PRODUCT_DEFINITION_SHAPE('external definition',$,#40)",
        "(PRODUCT_DEFINITION_SHAPE()PROPERTY_DEFINITION('external definition',$,#40))",
    ] {
        // A part's own shape stays its shape under that name, too.
        for name in ["", "external definition"] {
            let i = read_data(&format!(
                "{}{}{}{}{}#60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12,#22));\n#61={property};\n\
                 #62=PROPERTY_DEFINITION_REPRESENTATION(#61,#72);\n",
                part(10),
                part(20),
                file(40, "a.stp", ""),
                shape(70, 12, name),
                shape(80, 22, name),
            ));
            let flags = [12, 22].map(|d| files(&i, d)[0].defines_shape);
            assert_eq!(flags, [true, false], "{property} {name}");
        }
    }
    // A located document with a class, and a source that is a known one.
    for document in [
        "DOCUMENT_WITH_CLASS('d','','',#41,'secret')",
        "(DOCUMENT('d','','',#41)DOCUMENT_WITH_CLASS('secret'))",
    ] {
        for source in [
            "KNOWN_SOURCE(IDENTIFIER('parts/'),'archive')",
            "(EXTERNAL_SOURCE(IDENTIFIER('parts/'))KNOWN_SOURCE()PRE_DEFINED_ITEM('archive'))",
        ] {
            let i = read_data(&format!(
                "{}#40={document};\n#41=DOCUMENT_TYPE('geometry');\n#44={source};\n\
                 #42=APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT('a.stp',$,#44,(#40));\n\
                 #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#12));\n",
                part(10),
            ));
            let [f] = files(&i, 12) else {
                panic!("{document} {source}")
            };
            assert_eq!(f.location().text(), "parts/a.stp", "{document} {source}");
            assert_eq!((f.id.as_str(), f.kind.as_str()), ("d", "geometry"));
        }
    }
}

/// Each link is read only between the kinds of entity it is for (the table of the module): the
/// same records with another end say nothing about documents.
#[test]
fn a_link_with_an_end_of_another_kind_says_nothing_of_documents() {
    // A part's own shape is linked through a property that has the name documents use.
    for property in [
        "PROPERTY_DEFINITION('external definition','',#94)",
        "PRODUCT_DEFINITION_SHAPE('external definition','',#94)",
        "PROPERTY_DEFINITION('document property','',#94)",
        "PROPERTY_DEFINITION('external definition','',#12)",
        "PROPERTY_DEFINITION('document property','',#12)",
    ] {
        let more = format!(
            "#90={property};\n#91=SHAPE_DEFINITION_REPRESENTATION(#90,#92);\n\
             #92=SHAPE_REPRESENTATION('',(),#9);\n#94=PRODUCT_DEFINITION_SHAPE('','',#12);\n"
        );
        assert_eq!(tied(92, &more), [true, false], "{property}");
    }
    // The way to the part is over its shape, not over another property of it.
    let more = "#90=PROPERTY_DEFINITION('','',#94);\n#91=SHAPE_DEFINITION_REPRESENTATION(#90,#92);\n\
                #92=SHAPE_REPRESENTATION('',(),#9);\n#94=PROPERTY_DEFINITION('mass','',#12);\n";
    assert_eq!(tied(92, more), [true, true]);
    // A document is no product, though a definition may name it as its version.
    let i = read_data(&format!(
        "{}#50=PRODUCT_DEFINITION('d','',#51,#8);\n#51=DOCUMENT('t','','',$);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#51));\n",
        file(40, "a.stp", ""),
    ));
    assert!(files(&i, 50).is_empty());
    // An equivalence of something that is no document makes no document of the part.
    for other in ["#70", "#10", "#9", "#999"] {
        let more = format!("#90=DOCUMENT_PRODUCT_EQUIVALENCE('','',{other},#11);\n");
        assert_eq!(tied(72, &more), [true, false], "{other}");
    }
    // The shape of a managed document's own product is no part's.
    let more = "#90=DOCUMENT('','','',$);\n#91=DOCUMENT_PRODUCT_EQUIVALENCE('','',#90,#93);\n\
                #92=PRODUCT('d','d','',());\n#93=PRODUCT_DEFINITION_FORMATION('','',#92);\n\
                #94=PRODUCT_DEFINITION('design','',#93,#8);\n\
                #95=PRODUCT_DEFINITION_SHAPE('','',#94);\n\
                #96=SHAPE_DEFINITION_REPRESENTATION(#95,#97);\n\
                #97=SHAPE_REPRESENTATION('',(),#9);\n";
    assert_eq!(tied(97, more), [true, true]);
    // Of a reference's two ends, one is the document; with none or both it gives nothing.
    for (ends, count) in [
        ("#40,'',(#12)", 1),
        ("#12,'',(#40)", 1),
        ("#11,'',(#40)", 1),
        ("#40,'',(#40)", 0),
        ("#12,'',(#22)", 0),
        ("#70,'',(#12)", 0),
    ] {
        let i = read_data(&format!(
            "{}{}{}#70=PRODUCT_DEFINITION_SHAPE('','',#22);\n\
             #60=APPLIED_DOCUMENT_REFERENCE({ends});\n",
            part(10),
            part(20),
            file(40, "a.stp", ""),
        ));
        let given: usize = i
            .products
            .parts
            .iter()
            .map(|p| p.external_files.len())
            .sum();
        assert_eq!(given, count, "{ends}");
    }
}

/// An equivalence is with a product, a version or a definition. With anything else it says nothing:
/// what is given to that is not the part's.
#[test]
fn an_equivalence_with_what_is_no_product_gives_no_files() {
    for (other, count) in [
        ("PRODUCT_DEFINITION_SHAPE('','',#22)", 0),
        ("SHAPE_REPRESENTATION('',(),#9)", 0),
        ("DOCUMENT('t','','',$)", 0),
        ("APPLICATION_CONTEXT('')", 0),
        ("PRODUCT('d','d','',())", 1),
        ("PRODUCT_DEFINITION_FORMATION('','',#20)", 1),
        ("(PRODUCT_DEFINITION_FORMATION('','',#20)X_VERSION())", 1),
        (
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',#20,.MADE.)",
            1,
        ),
        ("PRODUCT_DEFINITION('design','',#21,#8)", 1),
        (
            "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS('','',#21,#8,())",
            1,
        ),
    ] {
        let i = read_data(&format!(
            "{}{}{}#50=DOCUMENT('','','',$);\n#70={other};\n\
             #60=APPLIED_DOCUMENT_REFERENCE(#50,'',(#12));\n\
             #61=DOCUMENT_PRODUCT_EQUIVALENCE('','',#50,#70);\n\
             #62=APPLIED_DOCUMENT_REFERENCE(#40,'',(#70));\n",
            part(10),
            part(20),
            file(40, "a.stp", ""),
        ));
        assert_eq!(files(&i, 12).len(), count, "{other}");
    }
    // What a definition names as its version, or a version as its product, is one only if it
    // is of that kind.
    for (version, product) in [
        ("SHAPE_REPRESENTATION('',(),#53)", "PRODUCT('d','d','',())"),
        (
            "PRODUCT_DEFINITION_FORMATION('','',#53)",
            "APPLICATION_CONTEXT('')",
        ),
    ] {
        let i = read_data(&format!(
            "{}#51=PRODUCT_DEFINITION('d','',#52,#8);\n#52={version};\n#53={product};\n\
             #60=APPLIED_DOCUMENT_REFERENCE(#40,'',(#53));\n",
            file(40, "a.stp", ""),
        ));
        assert!(files(&i, 51).is_empty(), "{version} {product}");
    }
}

/// A shape is a representation: a link to anything else ties a document to no shape.
#[test]
fn a_shape_is_a_representation() {
    for (other, flags) in [
        ("SHAPE_REPRESENTATION('',(),#9)", [true, false]),
        (
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(),#9)",
            [true, false],
        ),
        ("APPLICATION_CONTEXT('')", [true, true]),
        // Subtypes whose names do not end as a representation's, simple and complex.
        (
            "SHAPE_REPRESENTATION_WITH_PARAMETERS('',(),#9)",
            [true, false],
        ),
        (
            "(REPRESENTATION('',(),#9)SHAPE_REPRESENTATION()SHAPE_REPRESENTATION_WITH_PARAMETERS())",
            [true, false],
        ),
        (
            "TESSELLATED_SHAPE_REPRESENTATION_WITH_ACCURACY_PARAMETERS('',(),#9,())",
            [true, false],
        ),
        // One of them without a list of items is none.
        (
            "SHAPE_REPRESENTATION_WITH_PARAMETERS('',$,#9)",
            [true, true],
        ),
        // Links to a representation, whose names end as a representation's.
        ("SHAPE_DEFINITION_REPRESENTATION(#70,#72)", [true, true]),
        ("PROPERTY_DEFINITION_REPRESENTATION(#70,#72)", [true, true]),
        (
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#70,#72)",
            [true, true],
        ),
        ("MATERIAL_PROPERTY_REPRESENTATION(#70,#72,#9)", [true, true]),
        (
            "(PROPERTY_DEFINITION_REPRESENTATION(#70,#72)SHAPE_DEFINITION_REPRESENTATION())",
            [true, true],
        ),
    ] {
        let more = format!(
            "#90=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
             #91=SHAPE_DEFINITION_REPRESENTATION(#90,#92);\n#92={other};\n"
        );
        assert_eq!(tied(92, &more), flags, "{other}");
    }
}

/// An entity is not looked for through every DATA section for each entry that names it: 20,000
/// sections and 60,000 entries would be over 1e9 looks, and seconds.
#[test]
fn many_data_sections_are_searched_once() {
    let items = vec!["#12"; 60_000].join(",");
    let empty = "DATA('s',('S'));\nENDSEC;\n".repeat(20_000);
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
         FILE_NAME('t','',(''),(''),'','','');FILE_SCHEMA(('S'));ENDSEC;\n{empty}\
         DATA('last',('S'));\n#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n\
         #9=APPLICATION_CONTEXT('');\n{}{}{}#50=DOCUMENT('','','',$);\n\
         #60=APPLIED_DOCUMENT_REFERENCE(#40,'',({items}));\n\
         #61=DOCUMENT_PRODUCT_EQUIVALENCE('','',#50,#31);\nENDSEC;\nEND-ISO-10303-21;\n",
        part(10),
        part(30),
        file(40, "a.stp", ""),
    );
    let parsed = parse(&text).unwrap_or_else(|e| panic!("{}", e.one_line()));
    assert_eq!(parsed.exchange.sections.len(), 20_001);
    let i = read(&parsed.exchange, &ReadOptions::default()).unwrap();
    assert_eq!(files(&i, 12).len(), 1);
}
