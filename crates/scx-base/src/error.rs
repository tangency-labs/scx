// Written for solidcorex. Apache-2.0.
//! Shared error vocabulary for solidcorex: the five error kinds ([`ErrorKind`]) and the
//! source-chain formatter ([`chain`]).
//!
//! Every crate defines its own error type, and every error maps to one of these five kinds
//! (`docs/01-architecture.md` §5, research 62 §1.1). Each error's `Display` formats its own
//! frame only; [`chain`] walks `std::error::Error::source` to format the full chain.

use core::fmt;

/// What the caller can do about an error (01 §5, research 62 §1.1). Every error of every
/// crate has one; it is read from the cause, never stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ErrorKind {
    /// The input is invalid, or cannot hold as asked. The caller changes the input.
    Refused,
    /// The input is valid, and the method cannot finish it.
    Unsupported,
    /// A limit the caller or the machine sets ran out: work, allocation, depth, count or
    /// memory. The caller gives more, or stops.
    Exhausted,
    /// The caller stopped the operation.
    Cancelled,
    /// The kernel's own fault: a bug.
    Defect,
}

impl ErrorKind {
    /// The kind's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Refused => "refused",
            Self::Unsupported => "unsupported",
            Self::Exhausted => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect => "defect",
        }
    }
}

impl fmt::Display for ErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The error and its sources, one frame each, joined by ": " (research 62 §2.4). Each
/// `Display` prints its own frame only; this prints the chain a report shows.
///
/// ```
/// use core::fmt;
/// use scx_base::error::chain;
///
/// #[derive(Debug)]
/// struct Frame {
///     msg: &'static str,
///     source: Option<Box<Frame>>,
/// }
///
/// impl fmt::Display for Frame {
///     fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
///         f.write_str(self.msg)
///     }
/// }
///
/// impl std::error::Error for Frame {
///     fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
///         self.source.as_deref().map(|e| e as &(dyn std::error::Error + 'static))
///     }
/// }
///
/// let inner = Frame { msg: "inner: failed", source: None };
/// let outer = Frame { msg: "outer: callee failed", source: Some(Box::new(inner)) };
/// assert_eq!(chain(&outer).to_string(), "outer: callee failed: inner: failed");
/// ```
#[must_use]
pub fn chain<'a>(e: &'a (dyn std::error::Error + 'static)) -> impl fmt::Display + 'a {
    Chain(e)
}

struct Chain<'a>(&'a (dyn std::error::Error + 'static));

impl fmt::Display for Chain<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)?;
        let mut next = self.0.source();
        while let Some(e) = next {
            write!(f, ": {e}")?;
            next = e.source();
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use core::fmt;
    use std::collections::HashSet;

    use super::{ErrorKind, chain};

    #[derive(Debug)]
    struct TestErr {
        msg: &'static str,
        source: Option<Box<TestErr>>,
    }

    impl TestErr {
        fn leaf(msg: &'static str) -> Self {
            Self { msg, source: None }
        }

        fn wrap(msg: &'static str, source: Self) -> Self {
            Self {
                msg,
                source: Some(Box::new(source)),
            }
        }
    }

    impl fmt::Display for TestErr {
        fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str(self.msg)
        }
    }

    impl std::error::Error for TestErr {
        fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
            self.source
                .as_deref()
                .map(|e| e as &(dyn std::error::Error + 'static))
        }
    }

    #[test]
    fn error_kind_names_and_display_match() {
        let all = [
            (ErrorKind::Refused, "refused"),
            (ErrorKind::Unsupported, "unsupported"),
            (ErrorKind::Exhausted, "exhausted"),
            (ErrorKind::Cancelled, "cancelled"),
            (ErrorKind::Defect, "defect"),
        ];
        let mut unique = HashSet::new();
        for (kind, expected) in all {
            assert_eq!(kind.name(), expected);
            assert_eq!(kind.to_string(), expected);
            assert!(unique.insert(kind));
        }
        assert_eq!(unique.len(), 5);
    }

    #[test]
    fn chain_formats_single_and_nested_errors() {
        let leaf = TestErr::leaf("inner");
        assert_eq!(chain(&leaf).to_string(), "inner");

        let mid = TestErr::wrap("middle", leaf);
        assert_eq!(chain(&mid).to_string(), "middle: inner");

        let top = TestErr::wrap("outer", mid);
        assert_eq!(chain(&top).to_string(), "outer: middle: inner");
    }
}
