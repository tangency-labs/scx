// Written for solidcorex. Apache-2.0.
//! QIF 3.0 documents (issue 434). Every body and document here is made by these tests; no file
//! of another program is used. With `SCX_QIF_OUT` set to a folder the documents are also left
//! there, to be checked against the published schemas (see the crate's documentation), which are not in
//! the repository.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

mod bodies;
mod covers;
mod measure;
mod model;
mod named;
mod read;
mod readback;
mod requirements;
mod results;
mod tree;
