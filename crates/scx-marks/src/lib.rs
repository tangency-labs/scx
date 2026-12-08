// Written for solidcorex. Apache-2.0.
//! Markers the sampled-tier ledger (`cargo xtask sampled-ledger`) reads from the source.
//!
//! Each is an attribute that gives back the item it marks unchanged but for a check that the
//! kind it names exists, so it costs nothing at run time. Their meaning is kept by the ledger's
//! lints, which parse the source.

use proc_macro::{Delimiter, Group, Ident, Punct, Spacing, Span, TokenStream, TokenTree};

/// Marks a function with no certified path: every answer it gives is the pin's sampled
/// method, owing the kind named (`#[proof_owed(Owed::CreaseStations)]`), and built through
/// `Owing::sampled` or `sampled(..)` (scx-num `cert`).
///
/// The ledger lists the function's sites of that kind as **always** sampled. Its lint (P2)
/// holds the function to the mark: it builds no proof and no exact answer (`Owing::exact`,
/// `Owing::of`, `Proved`), and gives the kind it names. When a proof lands, the mark comes off
/// with the `Owing` return type, and the compiler points at every caller that was paying.
///
/// The attribute adds `const _: ::scx_num::cert::Owed = ::scx_num::cert::Owed::<Kind>;` at the
/// head of the body, so a misspelt kind fails the build; the function is otherwise unchanged.
#[proc_macro_attribute]
pub fn proof_owed(attr: TokenStream, item: TokenStream) -> TokenStream {
    let kind = match kind_of(attr) {
        Ok(k) => k,
        Err(msg) => return error(msg),
    };
    let mut tokens: Vec<TokenTree> = item.into_iter().collect();
    let Some(TokenTree::Group(body)) = tokens.pop() else {
        return error("#[proof_owed] marks a function with a body");
    };
    if body.delimiter() != Delimiter::Brace {
        return error("#[proof_owed] marks a function with a body");
    }
    let mut inner: Vec<TokenTree> = check(kind).into_iter().collect();
    inner.extend(body.stream());
    let mut group = Group::new(Delimiter::Brace, inner.into_iter().collect());
    group.set_span(body.span());
    tokens.push(TokenTree::Group(group));
    tokens.into_iter().collect()
}

/// The kind of `Owed::<Kind>`, the only form the ledger reads.
fn kind_of(attr: TokenStream) -> Result<Ident, &'static str> {
    let t: Vec<TokenTree> = attr.into_iter().collect();
    match t.as_slice() {
        [
            TokenTree::Ident(owed),
            TokenTree::Punct(a),
            TokenTree::Punct(b),
            TokenTree::Ident(kind),
        ] if owed.to_string() == "Owed" && a.as_char() == ':' && b.as_char() == ':' => {
            Ok(kind.clone())
        }
        _ => Err("#[proof_owed] names one kind as `Owed::<Kind>`"),
    }
}

/// `const _: ::scx_num::cert::Owed = ::scx_num::cert::Owed::<kind>;`
fn check(kind: Ident) -> TokenStream {
    let path = |out: &mut Vec<TokenTree>| {
        for seg in ["scx_num", "cert", "Owed"] {
            out.push(Punct::new(':', Spacing::Joint).into());
            out.push(Punct::new(':', Spacing::Alone).into());
            out.push(Ident::new(seg, Span::call_site()).into());
        }
    };
    let mut out: Vec<TokenTree> = vec![
        Ident::new("const", Span::call_site()).into(),
        Ident::new("_", Span::call_site()).into(),
        Punct::new(':', Spacing::Alone).into(),
    ];
    path(&mut out);
    out.push(Punct::new('=', Spacing::Alone).into());
    path(&mut out);
    out.push(Punct::new(':', Spacing::Joint).into());
    out.push(Punct::new(':', Spacing::Alone).into());
    out.push(kind.into());
    out.push(Punct::new(';', Spacing::Alone).into());
    out.into_iter().collect()
}

/// `compile_error!(msg);`
fn error(msg: &str) -> TokenStream {
    let lit = proc_macro::Literal::string(msg);
    let body: TokenStream = [TokenTree::Literal(lit)].into_iter().collect();
    [
        TokenTree::Ident(Ident::new("compile_error", Span::call_site())),
        Punct::new('!', Spacing::Alone).into(),
        Group::new(Delimiter::Parenthesis, body).into(),
        Punct::new(';', Spacing::Alone).into(),
    ]
    .into_iter()
    .collect()
}
