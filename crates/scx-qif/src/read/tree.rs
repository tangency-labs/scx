// Written for solidcorex. Apache-2.0.
//! The elements of a document, those a reader asks for, as a flat list.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use super::Limits;
use super::error::{Malformed, Position, ReadError};
use super::xml::{Event, Reader, SPACES};
use crate::uuid::Uuid;

/// The most elements a reader keeps of one document unless its caller says otherwise
/// ([`Limits::elements`]). The largest of the DMSC's sample models,
/// 3 MB, has under a hundred thousand.
pub const MAX_ELEMENTS: usize = 1 << 22;

/// The most steps a reader takes to follow what a document refers to, unless its caller says
/// otherwise ([`Limits::work`]). Many references may name
/// one large element, so that work is not bounded by the document's size.
pub const MAX_WORK: usize = 1 << 26;

/// A text up to this long costs no step beside its element's, a longer one a step for each byte.
const SHORT: usize = 64;

/// The steps taken so far, and the elements looked at.
#[derive(Debug)]
pub(crate) struct Work {
    steps: usize,
    most: usize,
    seen: BTreeSet<usize>,
}

impl Work {
    /// None yet, of `most`.
    pub const fn new(most: usize) -> Self {
        Self {
            steps: 0,
            most,
            seen: BTreeSet::new(),
        }
    }

    /// Counts `n` more steps; `None` beyond the most, and from then on.
    pub fn spend(&mut self, n: usize) -> Option<()> {
        self.steps = self.steps.saturating_add(n);
        (self.steps <= self.most).then_some(())
    }

    /// Counts looking through `e`: everything a reader may do with what is in it, however often
    /// something refers to it. The first look is one step for each child, since each element has
    /// only one. Every other one is all there is in the element: its elements and long texts.
    pub fn visit(&mut self, e: At<'_, '_>) -> Option<()> {
        // Counted when the document was read, so that a refused look costs nothing.
        self.spend(0)?;
        let first = self.seen.insert(e.index);
        self.spend(
            e.node()
                .map_or(1, |n| if first { 1 + n.children } else { n.weight }),
        )
    }
}

struct Node<'a> {
    name: &'a str,
    /// Its attributes. Their values are kept without white space round them, so
    /// that no look at them has to pass over it again, but where it is data
    /// (`keep_attribute_spaces`).
    given: Vec<(String, String)>,
    text: Cow<'a, str>,
    /// Where it starts, in bytes.
    at: usize,
    /// The first child and the next sibling, by index; 0, the root's, for none.
    first: usize,
    next: usize,
    /// How many children it has.
    children: usize,
    /// The steps of a look at all there is in it.
    weight: usize,
    /// Whether it holds an element, kept or not.
    holds: bool,
    /// Whether only what XML calls white space goes from its text and its attributes.
    exact: bool,
    /// Whether more than that went from its number, which the schemas then call none.
    loose: bool,
}

impl Node<'_> {
    /// What is white space here, in a document where that is `blank`.
    const fn blank(&self, blank: fn(char) -> bool) -> fn(char) -> bool {
        if self.exact && !self.holds {
            xml_space
        } else {
            blank
        }
    }
}

/// The steps of a look at `text`.
const fn long(text: &str) -> usize {
    if text.len() > SHORT { text.len() } else { 0 }
}

/// `text` without the `blank` characters round it.
fn trimmed(text: Cow<'_, str>, blank: fn(char) -> bool) -> Cow<'_, str> {
    match text {
        Cow::Borrowed(t) => Cow::Borrowed(t.trim_matches(blank)),
        Cow::Owned(t) if t.trim_matches(blank).len() == t.len() => Cow::Owned(t),
        Cow::Owned(t) => Cow::Owned(t.trim_matches(blank).to_owned()),
    }
}

/// Whether `c` is white space to XML, whose schemas take no other from round a token: a
/// no-break space is data.
pub(super) fn xml_space(c: char) -> bool {
    SPACES.contains(&c)
}

/// A document's elements in document order, the root first.
pub(crate) struct Tree<'a> {
    text: &'a str,
    nodes: Vec<Node<'a>>,
}

/// What makes a document wrong and where, as an offset. Finding the line and column is a look
/// through all the text before, so it is done once, for the error a reader returns
/// ([`Tree::place`]), and never for one that is dropped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Wrong {
    at: usize,
    what: Malformed,
}

/// An element of a [`Tree`].
#[derive(Clone, Copy)]
pub(crate) struct At<'t, 'a> {
    tree: &'t Tree<'a>,
    index: usize,
}

impl<'a> Tree<'a> {
    /// The elements of `text` that `keep` wants, asked with the names of an element's parent
    /// and its own; the root is asked for as a child of `""`. What is not wanted is passed over
    /// with everything in it, and so is any element of another namespace.
    ///
    /// # Errors
    ///
    /// [`ReadError::NotQif`] for another root, [`ReadError::Version`] for a version other than
    /// 3, [`Malformed::Mixed`] for text beside elements, which no element of QIF's has and which
    /// would make another number of `1<a/>2`, and what the XML is refused for.
    pub fn read(
        text: &'a str,
        limits: &Limits,
        keep: impl FnMut(&str, &str) -> bool,
    ) -> Result<Self, ReadError> {
        Self::read_with(text, limits, char::is_whitespace, keep)
    }

    /// [`Tree::read`], with `blank` for what is white space round a text and between elements.
    pub fn read_with(
        text: &'a str,
        limits: &Limits,
        blank: fn(char) -> bool,
        keep: impl FnMut(&str, &str) -> bool,
    ) -> Result<Self, ReadError> {
        Self::read_exact(text, limits, blank, |_, _| false, keep)
    }

    /// [`Tree::read_with`], but for the elements that `exact` names, asked as `keep` is, only
    /// what XML calls white space goes from round their attributes and, where they hold no
    /// element, their text.
    pub fn read_exact(
        text: &'a str,
        limits: &Limits,
        blank: fn(char) -> bool,
        exact: impl Fn(&str, &str) -> bool,
        mut keep: impl FnMut(&str, &str) -> bool,
    ) -> Result<Self, ReadError> {
        let mut reader = Reader::new(text, limits.nodes);
        let mut nodes: Vec<Node<'a>> = Vec::new();
        // The open elements, each with its last child.
        let mut open: Vec<(usize, usize)> = Vec::new();
        // The text since the last tag, in whose pieces blank ones count.
        let mut run: Cow<'a, str> = Cow::Borrowed("");
        while let Some(event) = reader.next_event()? {
            let e = match event {
                Event::Text(t) => {
                    if run.is_empty() {
                        run = t;
                    } else {
                        run.to_mut().push_str(&t);
                    }
                    continue;
                }
                Event::Start(e) => Some(e),
                Event::End => None,
            };
            let run = std::mem::take(&mut run);
            if !run.is_empty()
                && let Some(n) = open.last().and_then(|o| nodes.get_mut(o.0))
                && (keep_spaces(n) || !run.trim_matches(n.blank(blank)).is_empty())
            {
                if n.text.is_empty() {
                    n.text = run;
                } else {
                    n.text.to_mut().push_str(&run);
                }
            }
            let Some(e) = e else {
                let Some((done, _)) = open.pop() else {
                    continue;
                };
                let mut weight = 0;
                if let Some(n) = nodes.get_mut(done) {
                    if n.holds || !keep_spaces(n) {
                        n.text = trimmed(std::mem::take(&mut n.text), n.blank(blank));
                    }
                    if n.holds && !n.text.is_empty() {
                        return Err(ReadError::Malformed {
                            at: Position::of(reader.text(), n.at),
                            what: Malformed::Mixed,
                        });
                    }
                    n.weight = n.weight.saturating_add(long(&n.text));
                    weight = n.weight;
                }
                if let Some(p) = open.last().and_then(|o| nodes.get_mut(o.0)) {
                    p.weight = p.weight.saturating_add(weight);
                }
                continue;
            };
            let name = e.name;
            if let Some(p) = open.last().and_then(|o| nodes.get_mut(o.0)) {
                p.holds = true;
            }
            let parent = open.last().and_then(|o| nodes.get(o.0));
            match parent {
                None => {
                    if !e.ours || name != "QIFDocument" {
                        return Err(ReadError::NotQif);
                    }
                    let version_of = e.given.iter().find(|(n, _)| n == "versionQIF");
                    version(version_of.map(|(_, v)| v.as_str()))?;
                }
                Some(p) if !e.ours || !keep(p.name, name) => {
                    reader.skip_element()?;
                    continue;
                }
                Some(_) => {}
            }
            let exact = parent.is_some_and(|p| exact(p.name, name));
            if nodes.len() >= limits.elements {
                return Err(ReadError::TooManyElements);
            }
            let index = nodes.len();
            if let Some((parent, last)) = open.last_mut() {
                let (from, after) = if *last == 0 {
                    (*parent, false)
                } else {
                    (*last, true)
                };
                if let Some(n) = nodes.get_mut(from) {
                    *(if after { &mut n.next } else { &mut n.first }) = index;
                }
                *last = index;
                if let Some(p) = nodes.get_mut(*parent) {
                    p.children += 1;
                }
            }
            let mut given = e.given;
            let blank = if exact { xml_space } else { blank };
            let mut loose = false;
            for (n, v) in &mut given {
                let bare = v.trim_matches(blank);
                if !keep_attribute_spaces(name, n) && bare.len() != v.len() {
                    loose |= n == "id" && v.trim_matches(xml_space).len() != bare.len();
                    *v = bare.to_owned();
                }
            }
            let weight = 1 + given.iter().map(|(_, v)| long(v)).sum::<usize>();
            nodes.push(Node {
                name,
                given,
                text: Cow::Borrowed(""),
                at: e.at,
                first: 0,
                next: 0,
                children: 0,
                weight,
                holds: false,
                exact,
                loose,
            });
            open.push((index, 0));
        }
        if nodes.is_empty() {
            return Err(ReadError::NotQif);
        }
        Ok(Self {
            text: reader.text(),
            nodes,
        })
    }

    /// The checked source, without its byte order mark.
    pub(super) const fn text(&self) -> &'a str {
        self.text
    }

    /// The elements that [`Tree::read_exact`] was told to read exactly.
    pub fn exact(&self) -> impl Iterator<Item = At<'_, 'a>> {
        let nodes = self.nodes.iter().enumerate();
        nodes
            .filter(|(_, n)| n.exact)
            .map(|(index, _)| At { tree: self, index })
    }

    pub const fn root(&self) -> At<'_, 'a> {
        At {
            tree: self,
            index: 0,
        }
    }

    /// The error `w` is, with its place in the text.
    pub fn place(&self, w: Wrong) -> ReadError {
        ReadError::Malformed {
            at: Position::of(self.text, w.at),
            what: w.what,
        }
    }

    /// Every element with a number, by it.
    pub fn by_id(&self) -> Result<BTreeMap<u32, At<'_, 'a>>, Wrong> {
        self.by_id_but(&[])
    }

    /// [`Tree::by_id`] without what the root's children named in `aside` hold: a wrong or a
    /// repeated number there refuses nothing.
    pub fn by_id_but(&self, aside: &[&str]) -> Result<BTreeMap<u32, At<'_, 'a>>, Wrong> {
        let mut out = BTreeMap::new();
        // The elements are in document order, so each section is one run of them.
        let sections = self.root().children().flat_map(|section| {
            let next = section.node().map_or(0, |n| n.next);
            let end = if next == 0 { self.nodes.len() } else { next };
            let kept = !aside.contains(&section.name());
            (section.index..end).filter(move |_| kept)
        });
        for index in std::iter::once(0).chain(sections) {
            let at = At { tree: self, index };
            if at.given("id").is_some() && out.insert(at.id()?, at).is_some() {
                return Err(at.wrong(Malformed::RepeatedId));
            }
        }
        Ok(out)
    }
}

/// The elements whose white space is data. A report number is an xs:string, and so are the
/// four a plan can hold (QIF 3.0 `PlanType` and every type it leads to). The fixed plan token
/// applies to an empty element, whereas a run of spaces alone is no token. Where one holds
/// elements, as the outer of two `TextInstruction`, the space between them is none of these.
/// The results reader marks device and master fields exact so that the strings among them survive
/// as written, without changing how a measured part's serial number is read. A device's `Name`
/// is an xs:token and none of these.
fn keep_spaces(node: &Node<'_>) -> bool {
    matches!(
        node.name,
        "ReportNumber"
            | "OtherStatsEvalStatus"
            | "ReferencedQIFPlan"
            | "TextInstruction"
            | "OtherMeasureActionGroupFunction"
            | "OtherFileSpec"
            | "Description"
    ) || (node.exact && matches!(node.name, "Manufacturer" | "ModelNumber" | "SerialNumber"))
}

/// The attributes that are an xs:string: the names of a user's own attributes and the value of
/// one that is text (`AttributeBaseType`, `AttributeUserType` and `AttributeStrType`).
fn keep_attribute_spaces(element: &str, name: &str) -> bool {
    match name {
        "name" | "nameUserAttribute" => element.starts_with("Attribute"),
        "value" => element == "AttributeStr",
        _ => false,
    }
}

/// `versionQIF`: any 3 is read by the schemas of 3.0, whose elements later ones keep.
fn version(v: Option<&str>) -> Result<(), ReadError> {
    match v.map(str::trim) {
        Some(v) if v == "3" || v.starts_with("3.") => Ok(()),
        v => Err(ReadError::Version(v.unwrap_or_default().to_owned())),
    }
}

impl<'t, 'a> At<'t, 'a> {
    fn node(self) -> Option<&'t Node<'a>> {
        self.tree.nodes.get(self.index)
    }

    /// Start of the opening tag in the checked source.
    pub(super) fn offset(self) -> usize {
        self.node().map_or(0, |n| n.at)
    }

    pub fn name(self) -> &'t str {
        self.node().map_or("", |n| n.name)
    }

    /// Its own text, trimmed except where white space matters (see `keep_spaces`).
    pub fn text(self) -> &'t str {
        self.node().map_or("", |n| &n.text)
    }

    /// Whether it holds an element, even one the reader passed over.
    pub fn has_children(self) -> bool {
        self.node().is_some_and(|n| n.holds)
    }

    /// The unqualified attributes, with the same values as `given`.
    pub(super) fn attributes(self) -> &'t [(String, String)] {
        self.node().map_or(&[], |n| n.given.as_slice())
    }

    pub fn given(self, name: &str) -> Option<&'t str> {
        self.node()?
            .given
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v.as_str())
    }

    pub fn children(self) -> impl Iterator<Item = At<'t, 'a>> {
        let tree = self.tree;
        let mut next = self.node().map_or(0, |n| n.first);
        std::iter::from_fn(move || {
            let index = next;
            if index == 0 {
                return None;
            }
            next = tree.nodes.get(index).map_or(0, |n| n.next);
            Some(At { tree, index })
        })
    }

    pub fn child(self, name: &str) -> Option<At<'t, 'a>> {
        self.children().find(|c| c.name() == name)
    }

    /// Its child of this name, which a document may hold once: which of two it means, it does not
    /// say.
    pub fn only(self, name: &'static str) -> Result<Option<At<'t, 'a>>, Wrong> {
        let mut all = self.children().filter(|c| c.name() == name);
        let first = all.next();
        match all.next() {
            Some(second) => Err(second.wrong(Malformed::Repeated(name))),
            None => Ok(first),
        }
    }

    /// That it is wrong: `what`.
    pub fn wrong(self, what: Malformed) -> Wrong {
        Wrong {
            at: self.node().map_or(0, |n| n.at),
            what,
        }
    }

    /// Its number (`QIFIdType`), if it has one.
    pub fn number(self) -> Option<u32> {
        self.given("id").and_then(id)
    }

    /// [`At::number`] if only what XML calls white space stands round it, as a link asks.
    pub(super) fn exact_number(self) -> Option<u32> {
        self.number()
            .filter(|_| self.node().is_some_and(|n| !n.loose))
    }

    /// Its number, which it must have.
    pub fn id(self) -> Result<u32, Wrong> {
        self.number().ok_or_else(|| self.wrong(Malformed::Id))
    }

    /// The identifier it holds.
    pub fn uuid(self) -> Result<Uuid, Wrong> {
        Uuid::new(self.text()).map_err(|_| self.wrong(Malformed::Uuid))
    }
}

/// The number `text` writes as an id (`[1-9][0-9]*`, 32 bits).
pub(crate) fn id(text: &str) -> Option<u32> {
    // No longer than the greatest: what is not a number need not be looked through.
    let plain =
        text.len() <= 10 && text.bytes().all(|c| c.is_ascii_digit()) && !text.starts_with('0');
    if plain { text.parse().ok() } else { None }
}

/// The number `text` writes, finite. The schemas have `xs:decimal` or `xs:double`; neither
/// `INF` nor `NaN` is a measure.
pub(crate) fn number(text: &str) -> Option<f64> {
    let plain = text
        .bytes()
        .all(|c| c.is_ascii_digit() || matches!(c, b'+' | b'-' | b'.' | b'e' | b'E'));
    if !plain {
        return None;
    }
    text.parse().ok().filter(|x: &f64| x.is_finite())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::NAMESPACE;

    const TEXT: &str = r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3"
        versionQIF="3.0.0"><Results><b id="1"/><x:b xmlns:x="urn:x"><b/></x:b></Results><Plan><b/></Plan></QIFDocument>"#;

    /// Kept elements are counted, and no more are kept than allowed; what is passed over or of
    /// another namespace is not.
    #[test]
    fn elements_are_kept_up_to_the_limit() {
        let keep = |_: &str, name: &str| name != "Plan";
        let within = |elements| Limits {
            elements,
            ..Limits::default()
        };
        let tree = Tree::read(TEXT, &within(3), keep).unwrap();
        let results = tree.root().child("Results").unwrap();
        assert_eq!(results.children().count(), 1);
        assert!(tree.root().child("Plan").is_none());
        assert_eq!(
            Tree::read(TEXT, &within(2), keep).map(|_| ()),
            Err(ReadError::TooManyElements)
        );
    }

    /// References that name one large element again and again come to an end.
    #[test]
    fn the_work_of_a_document_is_bounded() {
        let mut work = Work::new(MAX_WORK);
        // The root, its two children: three steps, then none.
        assert_eq!(work.spend(MAX_WORK - 3), Some(()));
        let tree = Tree::read(TEXT, &Limits::default(), |_, _| true).unwrap();
        assert_eq!(work.visit(tree.root()), Some(()));
        assert_eq!(work.visit(tree.root()), None);
        assert_eq!(work.spend(0), None);
        assert_eq!(work.spend(usize::MAX), None);
    }

    /// Another look at an element costs what there is in it, long texts byte for byte. White space
    /// round a text is gone when the document is read.
    #[test]
    fn a_second_look_costs_all_there_is_in_an_element() {
        let (blank, long) = (" ".repeat(1000), "7".repeat(1000));
        let text = format!(
            "<QIFDocument xmlns=\"{NAMESPACE}\" versionQIF=\"3\"><A><B a=\"{long}\">{blank}1 \
             2<!-- -->{blank}</B><C><D>{long}</D></C></A></QIFDocument>"
        );
        let tree = Tree::read(&text, &Limits::default(), |_, _| true).unwrap();
        let a = tree.root().child("A").unwrap();
        assert_eq!(a.child("B").unwrap().text(), "1 2");
        let kept: usize = tree.nodes.iter().map(|n| n.text.len()).sum();
        assert_eq!(kept, 1003);
        let mut work = Work::new(MAX_WORK);
        work.visit(a).unwrap();
        assert_eq!(work.steps, 3);
        work.visit(a).unwrap();
        // A, B, C and D, and the two long texts.
        assert_eq!(work.steps, 3 + 4 + 2000);
    }

    /// Text beside an element is refused, whether the element is kept or not, and so is a second
    /// element where one is meant.
    #[test]
    fn what_a_document_says_twice_is_not_chosen_from() {
        let read = |inner: &str| {
            let text = format!(
                "<QIFDocument xmlns=\"{NAMESPACE}\" versionQIF=\"3\">{inner}</QIFDocument>"
            );
            Tree::read(&text, &Limits::default(), |_, name| name != "Plan").and_then(|t| {
                t.root()
                    .only("A")
                    .map(|a| a.is_some())
                    .map_err(|w| t.place(w))
            })
        };
        let what = |r| match r {
            Err(ReadError::Malformed { what, .. }) => what,
            r => panic!("{r:?}"),
        };
        assert_eq!(read("<A>12</A>"), Ok(true));
        assert_eq!(read("<A>1<!-- -->2</A><B/>"), Ok(true));
        for mixed in [
            "<A>1<B/>2</A>",
            "<A>1<Plan/></A>",
            "<A><x xmlns=\"\"/>2</A>",
        ] {
            assert_eq!(what(read(mixed)), Malformed::Mixed, "{mixed}");
        }
        assert_eq!(what(read("<A/><B/><A/>")), Malformed::Repeated("A"));
    }

    /// An error is an offset until a reader returns it.
    #[test]
    fn an_error_has_its_place_only_when_it_is_returned() {
        let text = TEXT.replace("id=\"1\"", "id=\"x\"");
        let tree = Tree::read(&text, &Limits::default(), |_, _| true).unwrap();
        let b = tree.root().child("Results").unwrap().child("b").unwrap();
        let w = b.id().unwrap_err();
        assert_eq!(w.at, text.find("<b id").unwrap());
        assert_eq!(b.number(), None);
        let place = |line, column| ReadError::Malformed {
            at: Position { line, column },
            what: Malformed::Id,
        };
        assert_eq!(tree.place(w), place(2, 37));
    }

    #[test]
    fn numbers_and_ids_are_only_what_the_schemas_allow() {
        assert_eq!(number("-1.5e3"), Some(-1500.0));
        assert_eq!(number("+.5"), Some(0.5));
        for bad in [
            "", "NaN", "INF", "inf", "infinity", "1,5", "1e999", "0x1", "1 2",
        ] {
            assert_eq!(number(bad), None, "{bad}");
        }
        assert_eq!(id("4294967295"), Some(u32::MAX));
        for bad in ["", "0", "01", "+1", "-1", "4294967296", "1.0"] {
            assert_eq!(id(bad), None, "{bad}");
        }
    }
}
