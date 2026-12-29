// Written for solidcorex. Apache-2.0.
//! The validation properties of the recommended practices, and which of them a property is: the one
//! question every reader of one asks.

use scx_p21::exchange::Param;

use super::{NAME, assembly, attributes, meshes, pmi};
use crate::composite;

/// The name of each kind.
const KINDS: [&str; 6] = [
    NAME,
    assembly::NAME,
    meshes::NAME,
    attributes::NAME,
    pmi::NAME,
    composite::validation::NAME,
];

/// The kind a property with the parameters `p` is of, by the name of it: the one its own name says,
/// or its description where the name says none. Some writers name each property for what it checks
/// and say in the description that it is a check (`volume of #4613`, NIST `stc_09`). Case and the
/// spaces about either do not count, nor in the composite kind an underscore for a space, as its
/// practice writes some names. Whoever may ask of one property many times keeps the answer: the
/// texts can be long.
pub(crate) fn kind(p: &[Param]) -> Option<&'static str> {
    p.iter().take(2).find_map(|said| {
        let said = said.as_str()?.trim();
        KINDS.into_iter().find(|k| {
            said.eq_ignore_ascii_case(k) || (*k == composite::validation::NAME && spaced(said, k))
        })
    })
}

/// Whether `said` is `name` but for case and its underscores, which are spaces there.
fn spaced(said: &str, name: &str) -> bool {
    let plain = |b: u8| {
        if b == b'_' {
            b' '
        } else {
            b.to_ascii_lowercase()
        }
    };
    said.len() == name.len() && said.bytes().map(plain).eq(name.bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(name: &str, description: &str) -> Option<&'static str> {
        let said = |s: &str| Param::Str(s.into());
        kind(&[said(name), said(description), Param::Ref(1)])
    }

    /// Each kind by the name, by the description, and by the name where both say one.
    #[test]
    fn the_name_decides_and_then_the_description() {
        for a in KINDS {
            assert_eq!(of(a, ""), Some(a));
            assert_eq!(of("volume of #20", a), Some(a));
            assert_eq!(of("", &format!("  {} ", a.to_uppercase())), Some(a));
            for b in KINDS {
                assert_eq!(of(a, b), Some(a), "{b}");
            }
        }
    }

    /// A text with more or less than the kind's is of none, and so is what is no text or not there.
    /// Only the first two parameters are asked.
    #[test]
    fn nothing_else_is_a_kind() {
        for a in KINDS {
            assert_eq!(of("volume", &format!("a {a}")), None);
            assert_eq!(of(&format!("{a} 1"), &a[1..]), None);
            let said = Param::Str(a.into());
            assert_eq!(kind(&[Param::Unset, said.clone()]), Some(a));
            assert_eq!(kind(core::slice::from_ref(&said)), Some(a));
            assert_eq!(kind(&[Param::Unset, Param::Unset, said.clone()]), None);
            assert_eq!(kind(&[Param::List(vec![said])]), None);
        }
        assert_eq!(of("", ""), None);
        // Only the composite practice writes underscores.
        let named = |s: &str| of(&s.replace(' ', "_").to_uppercase(), "");
        for a in KINDS {
            let is = (a == composite::validation::NAME).then_some(a);
            assert_eq!(named(a), is);
        }
        assert_eq!(kind(&[]), None);
    }
}
