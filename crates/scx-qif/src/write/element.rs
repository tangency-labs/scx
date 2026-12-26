// Written for solidcorex. Apache-2.0.
//! An element as data: what the requirements are made of before they are written.

use super::geometry::V3;

/// What an element holds beside its children.
#[derive(Clone, Debug)]
pub(super) enum Text {
    /// The text itself.
    Plain(String),
    /// A length in mm, written in the document's unit.
    Length(f64),
    /// A place in mm, written in the document's unit.
    Point(V3),
}

/// An element with its attributes and its text or its children.
#[derive(Clone, Debug)]
pub(super) struct El {
    pub name: String,
    pub given: Vec<(&'static str, String)>,
    pub text: Text,
    pub children: Vec<El>,
}

impl El {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            given: Vec::new(),
            text: Text::Plain(String::new()),
            children: Vec::new(),
        }
    }

    /// An element that holds only `text`.
    pub fn leaf(name: impl Into<String>, text: impl Into<String>) -> Self {
        Self {
            text: Text::Plain(text.into()),
            ..Self::new(name)
        }
    }

    /// An element that holds a length.
    pub fn length(name: impl Into<String>, mm: f64) -> Self {
        Self {
            text: Text::Length(mm),
            ..Self::new(name)
        }
    }

    /// An element that holds a place.
    pub fn point(name: impl Into<String>, mm: V3) -> Self {
        Self {
            text: Text::Point(mm),
            ..Self::new(name)
        }
    }

    pub fn with(mut self, name: &'static str, value: impl Into<String>) -> Self {
        self.given.push((name, value.into()));
        self
    }

    pub fn id(self, id: u32) -> Self {
        self.with("id", id.to_string())
    }

    pub fn child(mut self, c: Self) -> Self {
        self.children.push(c);
        self
    }

    pub fn maybe(self, c: Option<Self>) -> Self {
        match c {
            Some(c) => self.child(c),
            None => self,
        }
    }

    pub fn all(mut self, c: impl IntoIterator<Item = Self>) -> Self {
        self.children.extend(c);
        self
    }

    /// Whether every length and place in it is finite.
    pub fn is_finite(&self) -> bool {
        let own = match &self.text {
            Text::Plain(_) => true,
            Text::Length(x) => x.is_finite(),
            Text::Point(p) => p.iter().all(|x| x.is_finite()),
        };
        own && self.children.iter().all(Self::is_finite)
    }

    /// The list `name` of `children` with their count, `None` where there are none.
    pub fn list(name: &str, children: Vec<Self>) -> Option<Self> {
        (!children.is_empty()).then(|| {
            Self::new(name)
                .with("n", children.len().to_string())
                .all(children)
        })
    }

    /// The list `name` of references to `ids`, `None` where there are none.
    pub fn ids(name: &str, ids: &[u32]) -> Option<Self> {
        Self::list(name, ids.iter().map(|i| Self::number("Id", *i)).collect())
    }

    /// The element `name` that holds the number of another.
    pub fn number(name: &str, id: u32) -> Self {
        Self::leaf(name, id.to_string())
    }
}
