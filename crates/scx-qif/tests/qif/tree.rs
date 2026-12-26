// Written for solidcorex. Apache-2.0.
//! A document as a tree, read with quick-xml and nothing of `scx-qif`.

use std::collections::{BTreeMap, BTreeSet};

use quick_xml::XmlVersion;
use quick_xml::events::Event;
use quick_xml::name::ResolveResult;
use quick_xml::reader::NsReader;
use scx_qif::NAMESPACE;

#[derive(Clone, Debug, Default)]
pub struct Node {
    pub name: String,
    pub attributes: BTreeMap<String, String>,
    pub text: String,
    pub children: Vec<Node>,
}

impl Node {
    pub fn read(text: &str) -> Node {
        let mut reader = NsReader::from_str(text);
        reader.config_mut().expand_empty_elements = true;
        let mut open = vec![Node::default()];
        loop {
            let (namespace, event) = reader.read_resolved_event().unwrap();
            match event {
                Event::Start(e) => {
                    let ResolveResult::Bound(namespace) = namespace else {
                        panic!("{namespace:?}")
                    };
                    assert_eq!(namespace.into_inner(), NAMESPACE);
                    let attributes = e.attributes().map(Result::unwrap);
                    open.push(Node {
                        name: e.local_name().into_inner().to_owned(),
                        attributes: attributes
                            .filter(|a| a.key.as_namespace_binding().is_none())
                            .map(|a| {
                                let value = a.normalized_value(XmlVersion::Explicit1_0).unwrap();
                                (a.key.into_inner().to_owned(), value.into_owned())
                            })
                            .collect(),
                        ..Node::default()
                    });
                }
                Event::Text(t) => {
                    let t = t.xml10_content();
                    if !t.trim().is_empty() {
                        open.last_mut().unwrap().text.push_str(&t);
                    }
                }
                Event::GeneralRef(r) => {
                    let c = r.resolve_char_ref().unwrap().unwrap_or_else(|| {
                        let named = quick_xml::escape::resolve_xml_entity(&r).unwrap();
                        named.chars().next().unwrap()
                    });
                    open.last_mut().unwrap().text.push(c);
                }
                Event::End(_) => {
                    let done = open.pop().unwrap();
                    open.last_mut().unwrap().children.push(done);
                }
                Event::Eof => break,
                _ => {}
            }
        }
        open.remove(0).children.remove(0)
    }

    /// The first element at `path`, names joined with `/`.
    pub fn find(&self, path: &str) -> Option<&Node> {
        path.split('/')
            .try_fold(self, |n, name| n.children.iter().find(|c| c.name == name))
    }

    pub fn at(&self, path: &str) -> &Node {
        self.find(path)
            .unwrap_or_else(|| panic!("no {path} in {}", self.name))
    }

    pub fn given(&self, name: &str) -> Option<&str> {
        self.attributes.get(name).map(String::as_str)
    }

    pub fn id(&self) -> u32 {
        self.given("id").unwrap().parse().unwrap()
    }

    pub fn numbers(&self) -> Vec<f64> {
        numbers(&self.text)
    }

    pub fn number(&self) -> f64 {
        self.text.parse().unwrap()
    }

    pub fn point(&self) -> [f64; 3] {
        self.numbers().try_into().unwrap()
    }

    /// The element and everything in it.
    pub fn all(&self) -> Vec<&Node> {
        let mut out = vec![self];
        let mut k = 0;
        while k < out.len() {
            out.extend(out[k].children.iter());
            k += 1;
        }
        out
    }

    pub fn named(&self, name: &str) -> Vec<&Node> {
        self.all().into_iter().filter(|n| n.name == name).collect()
    }

    /// The numbers a list such as `FaceIds` names.
    pub fn ids(&self) -> Vec<u32> {
        self.children
            .iter()
            .map(|i| {
                assert_eq!(i.name, "Id");
                i.text.parse().unwrap()
            })
            .collect()
    }
}

pub fn numbers(text: &str) -> Vec<f64> {
    text.split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect()
}

/// The elements and attributes of the geometry that hold a length or a place.
pub const LENGTHS: [&str; 20] = [
    "XYZ",
    "StartPoint",
    "EndPoint",
    "Radius",
    "A",
    "B",
    "Center",
    "CPs",
    "Origin",
    "Diameter",
    "Length",
    "AxisPoint",
    "DiameterBottom",
    "DiameterTop",
    "DiameterMinor",
    "DiameterMajor",
    "Location",
    "domainU",
    "domainV",
    "tolerance",
];

/// Those of the requirements that the geometry does not have.
const REQUIRED: [&str; 12] = [
    "TargetValue",
    "MaxValue",
    "MinValue",
    "ToleranceValue",
    "LargeEndDistance",
    "SmallEndDistance",
    "MinorDiameter",
    "MajorDiameter",
    "CenterPoint",
    "Point",
    "Width",
    "CornerPoint",
];

/// `inch` says what `mm` says: every length over 25.4, and everything else, the numbers of the
/// elements too, to the letter. That is a direction, an angle, a parameter, a weight, a count or
/// a reference. The names of the lengths come to `seen`.
pub fn same_in_inches(mm: &Node, inch: &Node, seen: &mut BTreeSet<String>) {
    compare(mm, inch, false, seen);
}

/// The values of an angle's characteristic, in `angle`, are no lengths.
fn compare(mm: &Node, inch: &Node, angle: bool, seen: &mut BTreeSet<String>) {
    let angle = angle || mm.name.starts_with("Angle");
    let mut same = |what: &str, a: &str, b: &str| {
        let length = LENGTHS.contains(&what) || REQUIRED.contains(&what);
        if angle || !length || a.is_empty() {
            assert_eq!(a, b, "{what}");
            return;
        }
        let (a, b) = (numbers(a), numbers(b));
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(&b) {
            // How far outward a limit may have been moved: some spacings of the nominal value,
            // which is under 50 mm here.
            let out = match what {
                "MaxValue" => b * 25.4 - a,
                "MinValue" => a - b * 25.4,
                "ToleranceValue" => (b * 25.4 - a) * 50.0,
                _ => 0.0,
            };
            let near = (a - b * 25.4).abs() <= 4e-16 * a.abs();
            assert!(near || (out > 0.0 && out < 1e-13), "{what} {a} {b}");
        }
        seen.insert(what.to_owned());
    };
    assert_eq!(mm.name, inch.name);
    if mm.name == "LinearUnit" {
        return;
    }
    assert_eq!(mm.attributes.len(), inch.attributes.len());
    for (k, v) in &mm.attributes {
        same(k, v, &inch.attributes[k]);
    }
    same(&mm.name, &mm.text, &inch.text);
    assert_eq!(mm.children.len(), inch.children.len());
    for (a, b) in mm.children.iter().zip(&inch.children) {
        compare(a, b, angle, seen);
    }
}
