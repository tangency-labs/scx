// Written for solidcorex. Apache-2.0.
//! What the reader takes in and what it refuses, one document per rule of XML 1.0 (§) and
//! Namespaces in XML (NS §), its limits, and damaged documents.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_base::hash::Rng;

use super::*;

/// The events in short: `<name key=value`, with `*` for QIF's namespace, `>`, and texts joined.
fn events(text: &str, most_nodes: usize) -> Result<Vec<String>, ReadError> {
    let mut reader = Reader::new(text, most_nodes);
    let mut out: Vec<String> = Vec::new();
    while let Some(event) = reader.next_event()? {
        match event {
            Event::Start(e) => {
                let mut s = format!("<{}{}", if e.ours { "*" } else { "" }, e.name);
                for (name, value) in &e.given {
                    s += &format!(" {name}={value}");
                }
                out.push(s);
            }
            Event::End => out.push(">".to_owned()),
            Event::Text(t) => match out.last_mut() {
                Some(last) if last.starts_with('"') => last.push_str(&t),
                _ => out.push(format!("\"{t}")),
            },
        }
    }
    Ok(out)
}

fn read(text: &str) -> Vec<String> {
    events(text, MAX_NODES).unwrap_or_else(|e| panic!("{text:?}: {e}"))
}

/// The line, column and cause `text` is refused with.
fn refused(text: &str) -> (usize, usize, XmlFault) {
    fault_of(events(text, MAX_NODES).map(|e| e.join(" ")), text)
}

fn fault_of<T: std::fmt::Debug>(r: Result<T, ReadError>, what: &str) -> (usize, usize, XmlFault) {
    match r {
        Err(ReadError::Xml { at, fault }) => (at.line, at.column, fault),
        other => panic!("{what:?}: {other:?}"),
    }
}

#[test]
fn text_values_and_references() {
    assert_eq!(
        read(r#"<a b="1 &lt; 2">x&#x2300;</a>"#),
        ["<a b=1 < 2", "\"x⌀", ">"]
    );
    assert_eq!(
        read("<a b='&lt;&gt;&amp;&apos;&quot;'>&lt;&gt;&amp;&apos;&quot;</a>"),
        ["<a b=<>&'\"", "\"<>&'\"", ">"]
    );
    // §4.4.2: what a reference gives is not read again.
    assert_eq!(read("<a>&#38;lt;&amp;#65;</a>")[1], "\"&lt;&#65;");
    assert_eq!(
        read("<a>1<!-- one -->.<![CDATA[5 <&]]>&#33;<b/><?p?>2</a>"),
        ["<a", "\"1.5 <&!", "<b", ">", "\"2", ">"]
    );
    // §2.11 and §3.3.3: line ends.
    assert_eq!(
        read("<a>1\r\n2\r3\n4<![CDATA[\r\n]]>&#13;</a>")[1],
        "\"1\n2\n3\n4\n\r"
    );
    assert_eq!(
        read("<a b=' x\r\ny\rz\n\t&#10;&#9;&#13; '/>")[0],
        "<a b= x y z  \n\t\r "
    );
    assert_eq!(read("<a>]]&gt;]] ></a>")[1], "\"]]>]] >");
}

#[test]
fn namespaces_hold_inside_their_element() {
    let q = NAMESPACE;
    assert_eq!(
        read(&format!(
            "<q:a xmlns:q='{q}'><q:b xmlns:q='u' q:x='1' y='2'><q:c/></q:b><q:d/><e/></q:a>"
        )),
        ["<*a", "<b y=2", "<c", ">", ">", "<*d", ">", "<e", ">", ">"]
    );
    assert_eq!(
        read(&format!(
            "<a xmlns='{q}'><b xmlns=''/><c xml:lang='de'/></a>"
        )),
        ["<*a", "<b", ">", "<*c", ">", ">"]
    );
}

/// A namespace is the value of its declaration, however that is spelled.
#[test]
fn a_namespace_is_its_value_and_not_its_spelling() {
    let spelled = [
        NAMESPACE.replace('3', "&#51;"),
        NAMESPACE.replace('3', "&#x33;"),
        NAMESPACE.replace('q', "&#113;"),
    ];
    for n in &spelled {
        assert_ne!(n, NAMESPACE);
        assert_eq!(
            read(&format!("<q:a xmlns:q='{n}'><b xmlns=\"{n}\"/><c/></q:a>")),
            ["<*a", "<*b", ">", "<c", ">", ">"]
        );
        // One attribute under two prefixes, whose namespaces are one.
        let twice = format!("<a xmlns:p='{NAMESPACE}' xmlns:q='{n}' p:x='1' q:x='2'/>");
        assert!(matches!(refused(&twice).2, XmlFault::Syntax(_)));
    }
    // Another one stays another, and what a reference gives is not read again.
    for n in [
        NAMESPACE.replace('3', "&#50;"),
        NAMESPACE.replace('3', "&amp;#51;"),
    ] {
        assert_eq!(read(&format!("<a xmlns='{n}'/>")), ["<a", ">"]);
    }
}

#[test]
fn a_declaration_has_its_parts_in_order() {
    for good in [
        "<?xml version='1.0'?>",
        "<?xml version=\"1.0\" ?>",
        "<?xml\tversion = '1.1'\r\n encoding= \"utf-8\"\n?>",
        "<?xml version='1.0' standalone='no'?>",
        "<?xml version='1.0' encoding='UTF-8' standalone=\"yes\" ?>",
    ] {
        assert_eq!(read(&format!("{good}<a/>")), ["<a", ">"], "{good}");
    }
    for bad in [
        "<?xml?>",
        "<?xml ?>",
        "<?xml standalone='yes'?>",
        "<?xml version='1.0' standalone='maybe'?>",
        "<?xml version='1.0' standalone='YES'?>",
        "<?xml version='1.0' standalone=''?>",
        "<?xml version='1.0' encoding='UTF-8' broken?>",
        "<?xml version='1.0' other='1'?>",
        "<?xml version='1.0' version='1.0'?>",
        "<?xml version='1.0' standalone='yes' encoding='UTF-8'?>",
        "<?xml encoding='UTF-8' version='1.0'?>",
        "<?xml version='1.0'encoding='UTF-8'?>",
        "<?xml version='1.0' encoding='UTF-8'standalone='yes'?>",
        "<?xml version=1.0?>",
        "<?xml version='1.0\"?>",
        "<?xml version='1.0' encoding?>",
    ] {
        let (line, column, fault) = refused(&format!("{bad}<a/>"));
        assert!(matches!(fault, XmlFault::Syntax(_)), "{bad}: {fault}");
        assert_eq!((line, column), (1, 1), "{bad}");
    }
}

#[test]
fn a_document_that_is_no_xml_is_refused_at_its_place() {
    for (text, line, column) in [
        ("<a>&#;</a>", 1, 4),
        ("<a>&#xG;</a>", 1, 4),
        ("<a>&#65 ;</a>", 1, 4),
        ("<a>&#X41;</a>", 1, 4),
        ("<a>&#xD800;</a>", 1, 4),
        ("<a>&#x110000;</a>", 1, 4),
        ("<a>&#99999999999;</a>", 1, 4),
        ("<a>&#0;</a>", 1, 4),
        ("<a>&#x1;</a>", 1, 4),
        ("<a>&#xFFFE;</a>", 1, 4),
        ("<a b='&#1;'/>", 1, 1),
        ("<a>& b</a>", 1, 4),
        ("<a>&lt</a>", 1, 4),
        ("<a>\n x]]></a>", 1, 4),
        ("<a>x\u{1}</a>", 1, 4),
        ("<a><![CDATA[\u{FFFF}]]></a>", 1, 4),
        ("<a b='\u{B}'/>", 1, 1),
        ("<a><!--\u{0}--></a>", 1, 4),
        ("<a>\n  <b></a>", 2, 6),
        ("<p:a xmlns:p='u' xmlns:q='u'></q:a>", 1, 30),
        ("<a b='1' b='2'/>", 1, 1),
        ("<a b='<'/>", 1, 1),
        ("<a b=1/>", 1, 1),
        ("<a b/>", 1, 1),
        ("<a b='1'c='2'/>", 1, 1),
        ("<a / >", 1, 1),
        ("<a></a b='1'>", 1, 4),
        ("< a/>", 1, 1),
        ("<1/>", 1, 1),
        ("<a><!ELEMENT b ANY></a>", 1, 4),
        ("<:a/>", 1, 1),
        ("<a:/>", 1, 1),
        ("<a:b:c xmlns:a='u'/>", 1, 1),
        ("<a:1 xmlns:a='u'/>", 1, 1),
        ("<a\u{D7}/>", 1, 1),
        ("<a><!-- a -- b --></a>", 1, 4),
        ("<a><!-- a ---></a>", 1, 4),
        (" <?xml version='1.0'?><a/>", 1, 2),
        ("<a><?XML x?></a>", 1, 4),
        ("<a><?p:q:r x?></a>", 1, 4),
        ("<?xml encoding='UTF-8'?><a/>", 1, 1),
        ("<?xml version='2.0'?><a/>", 1, 1),
        ("<?xml version='1.'?><a/>", 1, 1),
        ("x<a/>", 1, 1),
        ("<a/>x", 1, 5),
        ("<a/>\n<b/>", 2, 1),
        ("<a></a></a>", 1, 8),
        ("<a/>&#32;", 1, 5),
        ("<![CDATA[x]]><a/>", 1, 1),
        ("<p:a/>", 1, 1),
        ("<a\n p:b='1'/>", 1, 1),
        ("<a><p:b xmlns:p='u'/><p:c/></a>", 1, 22),
        ("<xmlns:a/>", 1, 1),
        ("<a xmlns:p=''/>", 1, 1),
        ("<a xmlns:p='u' xmlns:p='v'/>", 1, 1),
        ("<a xmlns='u' xmlns='u'/>", 1, 1),
        ("<a xmlns:p='u' xmlns:q='u' p:x='1' x='2' q:x='3'/>", 1, 1),
        ("<a xmlns:xml='u'/>", 1, 1),
        ("<a xmlns:xmlns='u'/>", 1, 1),
        ("<a xmlns:p='http://www.w3.org/XML/1998/namespace'/>", 1, 1),
        ("<a xmlns:p='http://www.w3.org/2000/xmlns/'/>", 1, 1),
        ("<a xmlns:p='http://www.w3.org/2000/xmlns&#47;'/>", 1, 1),
        (
            "<a xmlns='http://www.w3.org/XML/1998/namespac&#101;'/>",
            1,
            1,
        ),
    ] {
        let (l, c, fault) = refused(text);
        assert!(matches!(fault, XmlFault::Syntax(_)), "{text:?}: {fault}");
        assert_eq!((l, c), (line, column), "{text:?}: {fault}");
    }
}

#[test]
fn a_document_that_ends_too_early_is_refused() {
    for text in [
        "",
        " <!-- x -->\n",
        "<a><b></b>",
        "<a",
        "<a><!-- ",
        "<a><![CDATA[x]]",
        "<a>x",
    ] {
        assert_eq!(refused(text).2, XmlFault::End, "{text:?}");
    }
}

/// Without a document type there are no entities but the five: none that grows, none that
/// names a file.
#[test]
fn a_document_type_and_its_entities_are_refused() {
    let mut text = String::from("<?xml version=\"1.0\"?>\n  <!DOCTYPE a [\n<!ENTITY e0 \"lol\">\n");
    for i in 1..10 {
        let inner = format!("&e{};", i - 1).repeat(10);
        text += &format!("<!ENTITY e{i} \"{inner}\">\n");
    }
    text += "]>\n<a>&e9;</a>";
    assert_eq!(refused(&text), (2, 3, XmlFault::DocumentType));
    for (text, column) in [
        ("<!DOCTYPE a SYSTEM 'file:///etc/passwd'><a/>", 1),
        ("<!DOCTYPE a><a/>", 1),
        ("<a><!DOCTYPE a></a>", 4),
        ("<a/><!DOCTYPE a>", 5),
    ] {
        assert_eq!(refused(text), (1, column, XmlFault::DocumentType), "{text}");
    }
    let entity = |name: &str| XmlFault::Entity(name.to_owned());
    assert_eq!(refused("<a>&nbsp;</a>"), (1, 4, entity("nbsp")));
    assert_eq!(refused("<a b='&x;'/>"), (1, 1, entity("x")));
    // The message holds the beginning of a long name only.
    let long = "e".repeat(1000);
    assert_eq!(refused(&format!("<a>&{long};</a>")).2, entity(&long[..64]));
}

/// A document's own text in an error does not break its line.
#[test]
fn an_error_prints_a_documents_text_on_one_line() {
    let version = format!("<QIFDocument xmlns='{NAMESPACE}' versionQIF='4&#13;&#10;0'/>");
    for text in [
        version.as_str(),
        "<?xml version='1.0' encoding='a\r\nb'?><a/>",
        "<a b='&x\r\ny;'/>",
    ] {
        let e = crate::read::results(text.as_bytes(), &crate::read::ReadOptions::default())
            .unwrap_err();
        let line = e.one_line().to_string();
        assert!(line.contains(r"\r\n"), "{line}");
        assert!(!line.contains(char::is_control), "{line}");
    }
}

fn nested(depth: usize) -> String {
    "<a>\n".repeat(depth) + &"</a>".repeat(depth)
}

#[test]
fn each_limit_holds_exactly() {
    let limit = XmlFault::Limit;
    read(&nested(MAX_DEPTH));
    let deep = limit(XmlLimit::Depth);
    assert_eq!(
        refused(&nested(MAX_DEPTH + 1)),
        (MAX_DEPTH + 1, 1, deep.clone())
    );
    // Far beyond it, and never closed.
    assert_eq!(refused(&"<a>".repeat(1_000_000)).2, deep);

    let attributes = |n: usize| {
        let given: String = (0..n).map(|k| format!(" a{k}='1'")).collect();
        format!("<a{given}/>")
    };
    read(&attributes(MAX_ATTRIBUTES));
    let many = limit(XmlLimit::Attributes);
    assert_eq!(refused(&attributes(MAX_ATTRIBUTES + 1)).2, many);
    assert_eq!(refused(&attributes(200_000)).2, many);
    let bound: String = (0..200_000).map(|k| format!(" xmlns:a{k}='u'")).collect();
    assert_eq!(refused(&format!("<a{bound}/>")).2, many);

    let name = "n".repeat(MAX_NAME);
    let long = limit(XmlLimit::Name);
    for (before, after) in [
        ("<", "/>"),
        ("<a ", "='1'/>"),
        ("<a><?", "?></a>"),
        ("<a xmlns='", "'/>"),
        ("<a xmlns:p='", "' p:b='1'/>"),
    ] {
        read(&format!("{before}{name}{after}"));
        assert_eq!(
            refused(&format!("{before}{name}n{after}")).2,
            long,
            "{before}"
        );
    }
    assert_eq!(refused(&format!("<a>&{name}n;</a>")).2, long);

    // The element, its attribute, the text, the comment, the instruction and the element.
    let text = "<a b='1'>x<!--y--><?z?><c/></a>";
    assert!(events(text, 6).is_ok());
    let nodes = limit(XmlLimit::Nodes);
    for (most, column) in [(5, 24), (1, 1), (0, 1)] {
        assert_eq!(
            fault_of(events(text, most), text),
            (1, column, nodes.clone())
        );
    }

    assert!(decode(b"<a/>", 4).is_ok());
    let large = limit(XmlLimit::Bytes);
    assert_eq!(fault_of(decode(b"<a/>", 3), "bytes"), (1, 1, large));
}

#[test]
fn what_is_skipped_is_checked() {
    let mut reader = Reader::new("<a><b><b/>x<c/></b><d/></a>", MAX_NODES);
    reader.next_event().unwrap();
    reader.next_event().unwrap();
    reader.skip_element().unwrap();
    assert!(matches!(reader.next_event(), Ok(Some(Event::Start(e))) if e.name == "d"));
    let mut reader = Reader::new("<a><b></c></a>", MAX_NODES);
    reader.next_event().unwrap();
    assert!(reader.skip_element().is_err());
}

fn utf16(text: &str, unit: fn(u16) -> [u8; 2]) -> Vec<u8> {
    text.encode_utf16().flat_map(unit).collect()
}

#[test]
fn encodings() {
    let body = "<a é='⌀'>\n😀</a>";
    let expected = ["<a é=⌀", "\"\n😀", ">"];
    for declared in ["", "<?xml version='1.0' encoding='UTF-16'?>"] {
        for unit in [u16::to_le_bytes, u16::to_be_bytes] {
            for mark in ["\u{FEFF}", ""] {
                let bytes = utf16(&format!("{mark}{declared}{body}"), unit);
                assert_eq!(read(&decode(&bytes, MAX_BYTES).unwrap()), expected);
            }
        }
    }
    for text in [
        body.to_owned(),
        format!("\u{FEFF}{body}"),
        format!("\u{FEFF}<?xml version='1.0' encoding='utf-8'?>{body}"),
    ] {
        let decoded = decode(text.as_bytes(), MAX_BYTES).unwrap();
        assert!(matches!(decoded, Cow::Borrowed(_)));
        assert_eq!(read(&decoded), expected);
    }
    for (bytes, line, column) in [
        (&b"<a>\n\xC3\xA9\xFF</a>"[..], 2, 2),
        (b"<a>\xC0\xBC", 1, 4),
        (b"<a>\xED\xA0\x80", 1, 4),
        (b"<a>\xE2\x8C", 1, 4),
        (b"\xFF\xFE<\0a\0>\0\0\xD8<\0", 1, 4),
        (b"\xFE\xFF\0<\0a\0/\0>\0", 1, 5),
    ] {
        let (l, c, fault) = fault_of(decode(bytes, MAX_BYTES), "bytes");
        assert!(matches!(fault, XmlFault::Syntax(_)));
        assert_eq!((l, c), (line, column), "{bytes:?}");
    }
    let encoding = |name: &str| XmlFault::Encoding(name.to_owned());
    for bytes in [
        &b"\0\0\xFE\xFF"[..],
        b"\xFF\xFE\0\0",
        b"\0\0\0<",
        b"<\0\0\0",
    ] {
        assert_eq!(
            fault_of(decode(bytes, MAX_BYTES), "bytes").2,
            encoding("UTF-32")
        );
    }
    let latin = "<?xml version='1.0' encoding='ISO-8859-1'?><a/>";
    assert_eq!(refused(latin), (1, 1, encoding("ISO-8859-1")));
}

/// A document with every kind of node, in each encoding.
fn samples() -> [Vec<u8>; 3] {
    let text = format!(
        "<?xml version='1.0' encoding='UTF-8'?>\n<!-- é --><q:a xmlns:q='{NAMESPACE}' b='1 &lt; 2'>\
         x&#x2300;<![CDATA[<&]]><c xmlns='u' q:d='&amp;'/>\r\n<?p q?></q:a>"
    );
    let wide = format!("\u{FEFF}{}", text.replace("UTF-8", "UTF-16"));
    [
        text.into_bytes(),
        utf16(&wide, u16::to_le_bytes),
        utf16(&wide, u16::to_be_bytes),
    ]
}

fn whole(bytes: &[u8]) -> Result<usize, ReadError> {
    let text = decode(bytes, MAX_BYTES)?;
    // UTF-16 takes at most three bytes for two.
    assert!(text.len() <= bytes.len() / 2 * 3 + 1);
    let events = events(&text, MAX_NODES)?;
    // Every event is a piece of the document, so nothing grows; `*`, `=` and quotes are ours.
    assert!(events.iter().map(String::len).sum::<usize>() <= text.len() * 2 + 2);
    Ok(events.len())
}

#[test]
fn every_prefix_is_refused() {
    for bytes in samples() {
        whole(&bytes).unwrap();
        for cut in 0..bytes.len() {
            assert!(whole(&bytes[..cut]).is_err(), "cut at {cut}");
        }
    }
}

#[test]
fn every_flipped_bit_gives_events_or_an_error() {
    for bytes in samples() {
        let (mut good, mut bad) = (0, 0);
        for bit in 0..bytes.len() * 8 {
            let mut damaged = bytes.clone();
            damaged[bit / 8] ^= 1 << (bit % 8);
            match whole(&damaged) {
                Ok(_) => good += 1,
                Err(_) => bad += 1,
            }
        }
        // Text may change unseen; markup may not.
        assert!(good > 0 && bad > 0);
    }
}

#[test]
fn random_markup_gives_events_or_an_error() {
    const PIECES: &[&str] = &[
        "<",
        ">",
        "/",
        "</",
        "/>",
        "<a",
        "<a>",
        "</a>",
        "<p:a",
        "a",
        ":",
        "=",
        "'",
        "\"",
        " ",
        "xmlns",
        "xmlns:p",
        "='u'",
        " b='1'",
        "&",
        "&#",
        "&#x",
        ";",
        "&lt;",
        "&#65;",
        "<!--",
        "-->",
        "--",
        "<![CDATA[",
        "]]>",
        "<!",
        "<!DOCTYPE",
        "<?",
        "?>",
        "<?xml version='1.0'",
        "\r",
        "\n",
        "é",
        "😀",
        "\0",
        "\u{FEFF}",
        "\u{FFFE}",
    ];
    let mut rng = Rng::new(431);
    let mut below = |n: usize| (rng.next_u64() % n as u64) as usize;
    let mut good = 0;
    for _ in 0..50_000 {
        // Most inside a root element, so that the reader comes to them.
        let inside = below(4) > 0;
        let mut text = String::from(if inside { "<a>" } else { "" });
        for _ in 0..below(12) {
            text += PIECES[below(PIECES.len())];
        }
        text += if inside { "</a>" } else { "" };
        good += usize::from(whole(text.as_bytes()).is_ok());
    }
    assert!(good > 100, "{good} documents read");
    for _ in 0..20_000 {
        let bytes: Vec<u8> = (0..below(24)).map(|_| below(256) as u8).collect();
        assert!(whole(&bytes).is_err(), "{bytes:?}");
    }
}
