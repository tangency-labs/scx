// Written for solidcorex.
//! Part 21 entity links, with all exchanges supplied in memory.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_p21::links::{
    Anchor, Finding, MAX_HOPS, Problem, Reference, Resolver, anchors, references,
};
use scx_p21::{Exchange, Param, parse, write};

fn exchange(sections: &str) -> Exchange {
    parse(&format!(
        "ISO-10303-21;HEADER;ENDSEC;{sections}END-ISO-10303-21;"
    ))
    .unwrap()
    .exchange
}

fn reopen(ex: &Exchange) -> Exchange {
    let back = parse(&write(ex).unwrap()).unwrap().exchange;
    assert_eq!(&back, ex);
    back
}

#[test]
fn the_point_is_in_the_named_document_after_writing_and_reading_both() {
    for (name, id) in [("part.stp", 42), ("part.stp", 107), ("renamed.stp", 42)] {
        let caller = reopen(&exchange(&format!(
            "REFERENCE;#91=<{name}#tip>;ENDSEC;DATA;#42=CARTESIAN_POINT('',(0.,0.,0.));ENDSEC;"
        )));
        let part = reopen(&exchange(&format!(
            "ANCHOR;<tip>=#{id};ENDSEC;DATA;#1=A(#{id});ENDSEC;\
             DATA;#{id}=CARTESIAN_POINT('tool''s tip',(2.,3.,5.));ENDSEC;"
        )));
        assert_eq!(
            anchors(&part).collect::<Vec<_>>(),
            [Anchor {
                name: "tip",
                id: Some(id)
            }]
        );
        assert_eq!(
            references(&caller).collect::<Vec<_>>(),
            [Reference {
                id: 91,
                document: name,
                fragment: Some("tip"),
            }]
        );
        let docs = [("root", &caller), (name, &part)];
        for order in [docs, [docs[1], docs[0]]] {
            let resolver = Resolver::new(BTreeMap::from(order));
            let hit = resolver.resolve("root", 91).unwrap();
            assert_eq!((hit.document, hit.id), (name, id));
            assert!(std::ptr::eq(hit.instance, part.get(id).unwrap()));
            assert_eq!(hit.instance.name(), "CARTESIAN_POINT");
            assert_eq!(hit.instance.params()[0].as_str(), Some("tool's tip"));
            assert_eq!(
                hit.instance.params()[1].as_list().unwrap(),
                [Param::Real(2.), Param::Real(3.), Param::Real(5.)]
            );
        }
    }
}

#[test]
fn a_url_is_only_a_document_key() {
    let caller = exchange(
        "REFERENCE;#91=<https://example.invalid/part.stp#tip>;ENDSEC;\
                           DATA;#42=A();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("root", &caller)]));
    assert_eq!(
        resolver.resolve("root", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "root",
            id: 91,
            problem: Problem::MissingDocument("https://example.invalid/part.stp"),
        }
    );
}

#[test]
fn an_absent_anchor_and_a_repeated_name_are_different() {
    let caller = exchange("REFERENCE;#91=<part#tip>;#92=<part#other>;ENDSEC;DATA;ENDSEC;");
    for (items, problem) in [
        ("<Tip>=#42;", Problem::MissingAnchor("tip")),
        ("<tip>=#42;<tip>=#1;", Problem::RepeatedAnchor("tip")),
        ("<tip>=#1;<tip>=#42;", Problem::RepeatedAnchor("tip")),
        ("<tip>=#42;<tip>=#42;", Problem::RepeatedAnchor("tip")),
        ("<tip>=(#42,#1);", Problem::NotEntity("tip")),
        (
            "<tip>='it''s a string; <tip>=#42;';",
            Problem::NotEntity("tip"),
        ),
    ] {
        let part = exchange(&format!(
            "ANCHOR;{items}<other>=#1;ENDSEC;DATA;#1=A();#42=B();ENDSEC;"
        ));
        let resolver = Resolver::new(BTreeMap::from([("root", &caller), ("part", &part)]));
        let bad = resolver.resolve("root", 91).unwrap_err();
        assert_eq!(bad.source, 91);
        assert_eq!(bad.problem, problem, "{items}");
        assert_eq!(resolver.resolve("root", 92).unwrap().id, 1);
    }
}

#[test]
fn an_anchor_can_export_another_reference_but_never_a_foreign_data_id() {
    let a = exchange("REFERENCE;#91=<b#tip>;ENDSEC;DATA;#42=A();ENDSEC;");
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<c#end>;ENDSEC;DATA;ENDSEC;");
    let c = exchange("ANCHOR;<end>=#42;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b), ("c", &c)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "c",
            id: 42,
            problem: Problem::MissingInstance,
        }
    );
    let c = exchange("ANCHOR;<end>=#42;ENDSEC;DATA;#42=C();ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b), ("c", &c)]));
    let hit = resolver.resolve("a", 91).unwrap();
    assert_eq!((hit.document, hit.id, hit.instance.name()), ("c", 42, "C"));
}

#[test]
fn a_cycle_needs_the_same_document_and_id() {
    let a = exchange("ANCHOR;<back>=#91;ENDSEC;REFERENCE;#91=<b#tip>;ENDSEC;DATA;ENDSEC;");
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<a#back>;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "a",
            id: 91,
            problem: Problem::Cycle,
        }
    );
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<#next>;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "b",
            id: 91,
            problem: Problem::MissingAnchor("next"),
        }
    );
}

#[test]
fn comments_and_quoted_text_are_not_declarations() {
    let ex = exchange(
        "ANCHOR;/* <real>=#4; */ <str>='it''s; <real>=#3;';\
                       <real> /* ; */ = #2; ENDSEC;\
                       REFERENCE; /* #1=<#str>; */ #1 /* gap */ = <#real>;\
                       #4=<a;b#real>;ENDSEC;DATA;#2=A();ENDSEC;",
    );
    assert_eq!(anchors(&ex).count(), 2);
    assert_eq!(references(&ex).last().unwrap().document, "a;b");
    let resolver = Resolver::new(BTreeMap::from([("a;b", &ex)]));
    for id in [1, 4] {
        assert_eq!(resolver.resolve("a;b", id).unwrap().id, 2);
    }
}

#[test]
fn ambiguous_ids_and_dangling_targets_do_not_bind() {
    let ex = exchange(
        "ANCHOR;<x>=#5;ENDSEC;REFERENCE;#1=<#x>;#1=<#y>;#2=<#x>;\
                       #3=<#x>;#4=<file>;ENDSEC;DATA;#2=A();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    for id in [1, 2] {
        assert_eq!(
            resolver.resolve("file", id).unwrap_err().problem,
            Problem::RepeatedId
        );
    }
    assert_eq!(
        resolver.resolve("file", 3).unwrap_err(),
        Finding {
            source: 3,
            document: "file",
            id: 5,
            problem: Problem::MissingInstance,
        }
    );
    assert_eq!(
        resolver.resolve("file", 4).unwrap_err().problem,
        Problem::MissingFragment
    );
}

#[test]
fn a_chain_can_use_the_last_hop_but_no_more() {
    use std::fmt::Write;
    let mut names = String::new();
    let mut links = String::new();
    for i in 1..=MAX_HOPS + 1 {
        writeln!(names, "<a{i}>=#{};", i + 1).unwrap();
        writeln!(links, "#{i}=<#a{i}>;").unwrap();
    }
    let ex = exchange(&format!(
        "ANCHOR;{names}ENDSEC;REFERENCE;{links}ENDSEC;DATA;#{}=A();ENDSEC;",
        MAX_HOPS + 2
    ));
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    assert_eq!(resolver.resolve("file", 2).unwrap().id, MAX_HOPS as u64 + 2);
    assert_eq!(
        resolver.resolve("file", 1).unwrap_err().problem,
        Problem::TooDeep
    );
}

#[test]
fn a_tag_after_an_anchors_item_does_not_change_what_it_names() {
    let caller = exchange("REFERENCE;#91=<part#tip>;ENDSEC;DATA;ENDSEC;");
    for (item, id) in [
        ("#42{unit:'mm'}", Some(42)),
        (
            "#42 {a:'}; <x>=#1;'} /* } */ {b:(#1,<c#d>)} {c:\"0F\"}",
            Some(42),
        ),
        // Only the braces of a tag are looked at: this is no check of the syntax.
        ("#42{}", Some(42)),
        ("#42{junk}", Some(42)),
        // Not a whole tag, or something beside one.
        ("#42 {a:#1", None),
        ("#42 }", None),
        ("#42 {a:#1} #1", None),
        ("#42 #1 {a:#1}", None),
        ("#42 {a:{b:#1}}", None),
        ("{a:#1} #42", None),
        ("(#42) {a:#42}", None),
        ("$ {a:#42}", None),
    ] {
        let part = exchange(&format!(
            "ANCHOR;<tip>={item};<next>=#1;ENDSEC;DATA;#1=A();#42=B();ENDSEC;"
        ));
        let read: Vec<_> = anchors(&part).map(|a| (a.name, a.id)).collect();
        assert_eq!(read, [("tip", id), ("next", Some(1))], "{item}");
        let resolver = Resolver::new(BTreeMap::from([("root", &caller), ("part", &part)]));
        assert_eq!(
            resolver.resolve("root", 91).map(|t| t.id).ok(),
            id,
            "{item}"
        );
    }
}

#[test]
fn a_chain_of_64_references_binds_and_one_of_65_does_not() {
    for (hops, last) in [
        (63, Ok(64)),
        (64, Ok(65)),
        (65, Err(Problem::TooDeep)),
        (20_000, Err(Problem::TooDeep)),
    ] {
        let names: Vec<_> = (1..=hops).map(|i| format!("<a{i}>=#{};", i + 1)).collect();
        let links: Vec<_> = (1..=hops).map(|i| format!("#{i}=<#a{i}>;")).collect();
        let ex = exchange(&format!(
            "ANCHOR;{}ENDSEC;REFERENCE;{}ENDSEC;DATA;#{}=A();ENDSEC;",
            names.concat(),
            links.concat(),
            hops + 1
        ));
        let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
        let got = resolver.resolve("file", 1);
        assert_eq!(got.map(|t| t.id).map_err(|f| f.problem), last, "{hops}");
    }
}

#[test]
fn a_cycle_of_one_two_or_three_references_ends_where_it_began() {
    // In one file.
    let ex = exchange(
        "ANCHOR;<one>=#1;<two>=#2;<three>=#3;ENDSEC;\
         REFERENCE;#1=<#one>;#2=<#three>;#3=<file#two>;#4=<#one>;ENDSEC;DATA;ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    // #4 leads into the cycle of #1 without being part of it.
    for (source, id) in [(1, 1), (2, 2), (3, 3), (4, 1)] {
        assert_eq!(
            resolver.resolve("file", source).unwrap_err(),
            Finding {
                source,
                document: "file",
                id,
                problem: Problem::Cycle,
            }
        );
    }
    // Over three files, with one id in all of them.
    let [a, b, c] = ["b", "c", "a"].map(|next| {
        exchange(&format!(
            "ANCHOR;<x>=#7;ENDSEC;REFERENCE;#7=<{next}#x>;ENDSEC;DATA;ENDSEC;"
        ))
    });
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b), ("c", &c)]));
    for document in ["a", "b", "c"] {
        let bad = resolver.resolve(document, 7).unwrap_err();
        assert_eq!((bad.document, bad.id), (document, 7));
        assert_eq!(bad.problem, Problem::Cycle);
    }
}

#[test]
fn names_that_differ_in_case_or_spelling_are_different_names() {
    let part = exchange(
        "ANCHOR;<a b>=#1;<a%20b>=#2;<A%20B>=#3;<a%2520b>=#4;<\\X\\61 b>=#5;<>=#6;ENDSEC;\
         DATA;#1=A();#2=A();#3=A();#4=A();#5=A();#6=A();ENDSEC;",
    );
    let caller = exchange(
        "REFERENCE;#1=<p#a b>;#2=<p#a%20b>;#3=<p#A%20B>;#4=<p#a%2520b>;#5=<p#\\X\\61 b>;\
         #6=<p#>;#7=<p>;#8=<P#a b>;#9=<./p#a b>;#10=<>;ENDSEC;DATA;ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("root", &caller), ("p", &part)]));
    for id in 1..=5 {
        assert_eq!(resolver.resolve("root", id).unwrap().id, id);
    }
    for (id, problem) in [
        (6, Problem::MissingFragment),
        (7, Problem::MissingFragment),
        (8, Problem::MissingDocument("P")),
        (9, Problem::MissingDocument("./p")),
        (10, Problem::MissingFragment),
    ] {
        assert_eq!(resolver.resolve("root", id).unwrap_err().problem, problem);
    }
}

#[test]
fn an_id_two_data_sections_define_is_the_instance_the_exchange_gives() {
    let ex = exchange(
        "ANCHOR;<x>=#5;ENDSEC;REFERENCE;#1=<#x>;ENDSEC;\
         DATA;#5=FIRST();ENDSEC;DATA;#5=SECOND();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    let hit = resolver.resolve("file", 1).unwrap();
    assert!(std::ptr::eq(hit.instance, ex.get(5).unwrap()));
    assert_eq!(hit.instance.name(), "FIRST");
}

#[test]
fn the_sections_are_written_back_byte_for_byte() {
    let anchor = "\r\n /* <no>=#9; */ <tip> = #42 {a:'it''s; '} ;\t<Tip>=(#42,$);;\n";
    let reference = "\n#91\n=<p.stp#tip>;@7=<p.stp#v>;#0092=<>;\n";
    let ex = exchange(&format!(
        "ANCHOR;{anchor}ENDSEC;REFERENCE;{reference}ENDSEC;DATA;#42=A();ENDSEC;"
    ));
    assert_eq!(anchors(&ex).count(), 2);
    assert_eq!(references(&ex).map(|r| r.id).collect::<Vec<_>>(), [91, 92]);
    assert_eq!(ex.anchor.as_deref(), Some(anchor));
    assert_eq!(ex.reference.as_deref(), Some(reference));
    let text = write(&ex).unwrap();
    assert!(text.contains(anchor) && text.contains(reference));
    reopen(&ex);
}

#[test]
fn an_entry_that_is_no_assignment_is_left_out() {
    // The second #1 and the third have no resource, so #1 is not repeated.
    let ex = exchange(
        "ANCHOR;<x>=#5;<y>;<z>#5;ENDSEC;REFERENCE;#1=<#x>;#1=7;#1;#=<#x>;ENDSEC;\
         DATA;#5=A();ENDSEC;",
    );
    assert_eq!(anchors(&ex).count(), 1);
    assert_eq!(references(&ex).count(), 1);
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    assert_eq!(resolver.resolve("file", 1).unwrap().id, 5);
}

#[test]
fn one_exchange_under_two_keys_answers_under_the_key_it_was_asked_by() {
    let part = exchange(
        "ANCHOR;<tip>=#1;<end>=#2;ENDSEC;REFERENCE;#1=<#end>;#7=<b#tip>;#8=<#loop>;ENDSEC;\
         DATA;#2=A();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("a", &part), ("b", &part)]));
    for (key, id, document) in [("a", 1, "a"), ("b", 1, "b"), ("a", 7, "b"), ("b", 7, "b")] {
        let hit = resolver.resolve(key, id).unwrap();
        assert_eq!((hit.document, hit.id), (document, 2), "{key} {id}");
    }
    let bad = resolver.resolve("b", 8).unwrap_err();
    assert_eq!(
        (bad.document, bad.problem),
        ("b", Problem::MissingAnchor("loop"))
    );
}

#[test]
fn the_names_of_a_document_are_listed_once_and_in_order() {
    let ex = Exchange {
        reference: Some("#9=<a#x>;#3=<b#y>;#9=<a#x>;#5=<#z>;@4=<a#v>;".to_owned()),
        ..Exchange::default()
    };
    let root = Resolver::new(BTreeMap::from([("f", &ex)])).into_root("f");
    let root = root.unwrap();
    assert_eq!(root.ids().collect::<Vec<_>>(), [3, 5, 9]);
    let bad = root.resolve(9).unwrap_err();
    assert_eq!((bad.document, bad.problem), ("f", Problem::RepeatedId));
}

/// What an instance names is looked up in its own exchange, whichever way led there, and followed
/// on through that exchange's references.
#[test]
fn what_a_target_names_is_looked_up_beside_it() {
    let caller = exchange(
        "ANCHOR;<own>=#3;ENDSEC;REFERENCE;#91=<part.stp#place>;ENDSEC;DATA;#1=X();#3=OWN();ENDSEC;",
    );
    let part = exchange(
        "ANCHOR;<place>=#42;<loop>=#5;ENDSEC;\
         REFERENCE;#3=<root.stp#own>;#4=<third.stp#p>;#5=<#loop>;ENDSEC;\
         DATA;#1=POINT();#42=PLACE(#1,#2,#3,#4,#5);ENDSEC;",
    );
    let files = || BTreeMap::from([("root.stp", &caller), ("part.stp", &part)]);
    let root = Resolver::new(files()).into_root("root.stp").unwrap();
    let place = root.find(91).unwrap();
    let named = |id| place.resolve(id).map(|found| found.target());
    for (id, name, document, there) in [(1, "POINT", "part.stp", 1), (3, "OWN", "root.stp", 3)] {
        let hit = named(id).unwrap();
        assert_eq!(hit.instance.name(), name);
        assert_eq!((hit.document, hit.id), (document, there));
    }
    for (id, problem) in [
        (2, Problem::MissingInstance),
        (4, Problem::MissingDocument("third.stp")),
        (5, Problem::Cycle),
    ] {
        let bad = named(id).unwrap_err();
        assert_eq!((bad.source, bad.document, bad.id), (id, "part.stp", id));
        assert_eq!(bad.problem, problem);
    }
}

/// Two deliveries whose files have the same names, one string or two, and the same root: what an entity
/// of one names is in that one, whatever the other has under the number.
#[test]
fn what_an_entity_names_is_in_the_delivery_it_was_found_in() {
    let caller = exchange("REFERENCE;#91=<part.stp#p>;ENDSEC;DATA;#1=ROOT();ENDSEC;");
    let part = |own: &str| {
        exchange(&format!(
            "ANCHOR;<p>=#42;<q>=#1;ENDSEC;REFERENCE;#2=<part.stp#q>;ENDSEC;\
             DATA;#1={own}();#42=PLACE(#1,#2);ENDSEC;"
        ))
    };
    let (left, right) = (part("LEFT"), part("RIGHT"));
    let (name, copy) = (String::from("part.stp"), String::from("part.stp"));
    let root = |name, part| {
        let files = BTreeMap::from([("root.stp", &caller), (name, part)]);
        Resolver::new(files).into_root("root.stp").unwrap()
    };
    for other in [&name, &copy] {
        let roots = [root(name.as_str(), &left), root(other.as_str(), &right)];
        let [a, b] = roots.each_ref().map(|r| r.find(91).unwrap());
        for id in [1, 2] {
            for (found, want) in [(a, "LEFT"), (b, "RIGHT"), (a, "LEFT")] {
                let hit = found.resolve(id).unwrap().target();
                assert_eq!((hit.instance.name(), hit.id), (want, 1));
            }
        }
    }
}

/// Each lookup has its own [`MAX_HOPS`], also one that goes on from the end of a long chain.
#[test]
fn a_lookup_from_a_target_starts_counting_again() {
    let chain = |from: u64, to: u64| -> (String, String) {
        let last = MAX_HOPS as u64;
        let anchor = (1..=last).map(|k| {
            let id = if k == last { to } else { from + k };
            format!("<a{}>=#{id};", from + k)
        });
        let link = (0..last).map(|k| format!("#{}=<#a{}>;", from + k, from + k + 1));
        (anchor.collect(), link.collect())
    };
    let ((a, b), (c, d)) = (chain(1000, 1), chain(2000, 2));
    let ex = exchange(&format!(
        "ANCHOR;{a}{c}ENDSEC;REFERENCE;{b}{d}ENDSEC;DATA;#1=PLACE(#2000);#2=POINT();ENDSEC;"
    ));
    let root = Resolver::new(BTreeMap::from([("f", &ex)])).into_root("f");
    let root = root.unwrap();
    let place = root.find(1000).unwrap();
    assert_eq!(place.target().id, 1);
    assert_eq!(place.resolve(2000).unwrap().target().id, 2);
}
