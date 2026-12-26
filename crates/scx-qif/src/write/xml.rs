// Written for solidcorex. Apache-2.0.
//! The document's text, written with quick-xml.
//!
//! quick-xml puts tags and indentation together. It does not refuse a character no document may
//! hold, and writes an element without content as a start and an end tag: both are done here.

use std::borrow::Cow;

use quick_xml::events::attributes::Attribute;
use quick_xml::events::{BytesDecl, BytesEnd, BytesStart, BytesText, Event};
use quick_xml::name::QName;

use crate::error::QifError;

type R = Result<(), QifError>;

/// Writes one document as UTF-8, each element on a line of its own, two spaces deeper than its
/// parent. The text depends on the calls alone.
pub(super) struct Writer {
    out: quick_xml::Writer<Vec<u8>>,
    /// The start tag still taking attributes.
    tag: Option<BytesStart<'static>>,
    /// The names of the elements that are open, whose start tags are written.
    open: Vec<String>,
}

impl Writer {
    pub fn new() -> Result<Self, QifError> {
        let mut out = Self {
            out: quick_xml::Writer::new_with_indent(Vec::new(), ' ', 2),
            tag: None,
            open: Vec::new(),
        };
        out.event(Event::Decl(BytesDecl::new("1.0", Some("UTF-8"), None)))?;
        Ok(out)
    }

    fn event(&mut self, e: Event<'_>) -> R {
        // Into memory, which does not fail; quick-xml's writer takes any `Write`.
        self.out.write_event(e).map_err(|_| QifError::Unfinished)
    }

    /// Writes the start tag that was taking attributes, if there is one.
    fn complete(&mut self) -> R {
        if let Some(tag) = self.tag.take() {
            self.open.push(tag.name().as_ref().to_owned());
            self.event(Event::Start(tag))?;
        }
        Ok(())
    }

    pub fn start(&mut self, name: &str) -> R {
        self.complete()?;
        self.tag = Some(BytesStart::new(name.to_owned()));
        Ok(())
    }

    /// Gives the element just opened an attribute.
    pub fn attribute(&mut self, name: &str, value: &str) -> R {
        let value = escaped(value, true)?;
        let tag = self.tag.as_mut().ok_or(QifError::Unfinished)?;
        tag.push_attribute(Attribute {
            key: QName(name),
            value,
        });
        Ok(())
    }

    /// Writes text into the innermost open element.
    pub fn text(&mut self, text: &str) -> R {
        let text = escaped(text, false)?;
        if text.is_empty() {
            return Ok(());
        }
        self.complete()?;
        self.event(Event::Text(BytesText::from_escaped(text)))
    }

    /// Closes the innermost open element. One with nothing in it is written `<a/>`.
    pub fn end(&mut self) -> R {
        if let Some(tag) = self.tag.take() {
            return self.event(Event::Empty(tag));
        }
        let name = self.open.pop().ok_or(QifError::Unfinished)?;
        self.event(Event::End(BytesEnd::new(name)))
    }

    /// Writes an element that holds only `text`.
    pub fn leaf(&mut self, name: &str, text: &str) -> R {
        self.start(name)?;
        self.text(text)?;
        self.end()
    }

    /// The document, ended with a line feed.
    pub fn finish(self) -> Result<String, QifError> {
        if self.tag.is_some() || !self.open.is_empty() {
            return Err(QifError::Unfinished);
        }
        let mut text =
            String::from_utf8(self.out.into_inner()).map_err(|_| QifError::Unfinished)?;
        text.push('\n');
        Ok(text)
    }
}

/// Whether XML 1.0 lets a document hold `c`, as itself or as a reference (§2.2).
pub(crate) const fn is_character(c: char) -> bool {
    matches!(c, '\t' | '\n' | '\r' | ' '..='\u{FFFD}' | '\u{10000}'..)
}

/// `text` as it is written so that it reads back as it is: a carriage return would come back as
/// a line feed (§2.11), and in an attribute's value a tab or line feed as a space (§3.3.3).
///
/// # Errors
///
/// [`QifError::Text`] for a character no document may hold.
fn escaped(text: &str, value: bool) -> Result<Cow<'_, str>, QifError> {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            // Always, so that no `]]>` comes about in text (§2.4).
            '>' => out.push_str("&gt;"),
            '\r' => out.push_str("&#13;"),
            '"' if value => out.push_str("&quot;"),
            '\t' if value => out.push_str("&#9;"),
            '\n' if value => out.push_str("&#10;"),
            c if is_character(c) => out.push(c),
            c => return Err(QifError::Text { character: c }),
        }
    }
    Ok(Cow::Owned(out))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn text_and_values_read_back_as_they_were() {
        let odd = "a<b>&\"'\t\n\r]]>é⌀";
        let mut w = Writer::new().unwrap();
        w.start("a").unwrap();
        w.attribute("b", odd).unwrap();
        w.leaf("c", odd).unwrap();
        w.leaf("d", "").unwrap();
        w.end().unwrap();
        let text = w.finish().unwrap();
        assert_eq!(
            text,
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
             <a b=\"a&lt;b&gt;&amp;&quot;'&#9;&#10;&#13;]]&gt;é⌀\">\n  \
             <c>a&lt;b&gt;&amp;\"'\t\n&#13;]]&gt;é⌀</c>\n  <d/>\n</a>\n"
        );
    }

    #[test]
    fn a_character_no_document_may_hold_is_refused() {
        for c in ['\0', '\u{1}', '\u{b}', '\u{1f}', '\u{FFFE}', '\u{FFFF}'] {
            let mut w = Writer::new().unwrap();
            w.start("a").unwrap();
            let e = Err(QifError::Text { character: c });
            assert_eq!(w.attribute("b", &c.to_string()), e);
            assert_eq!(w.text(&c.to_string()), e);
        }
        assert!(is_character('\u{10FFFF}') && is_character('\u{85}'));
    }

    #[test]
    fn an_open_document_is_not_finished() {
        let mut w = Writer::new().unwrap();
        assert_eq!(w.end(), Err(QifError::Unfinished));
        assert_eq!(w.attribute("a", ""), Err(QifError::Unfinished));
        w.start("a").unwrap();
        assert_eq!(w.finish(), Err(QifError::Unfinished));
    }
}
