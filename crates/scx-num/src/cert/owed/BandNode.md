Where the field path of `scx_ssi` reads a proved saddle square on its field made again about
the square (`Cell::about` in `general/zeros.rs`, rows PF2043 and PF2415) and that remade field
lies within its exact band everywhere (row PF2450): the band, `L (shift + delta)` with the
piece's gradient bound `L` and form shift and the larger of the piece net's and the remade
net's `delta` (`Bounds::exact_over` in `general/field.rs`), is how far the exact surfaces'
field may be from the computed one. Inside it the exact field may be zero anywhere in the
square, so the saddle, the graph and the crossings read from the remade field are the net's,
not the exact surfaces'. At a tangent crossing node (Viviani's, 26766's offset extension)
the field always lies inside the band there. The answer keeps what the remade field gives,
as the pin's march reads its node from samples (`compute_singularity_point`), and is
Sampled. Owed: the exact surfaces' branch count at the node, for example a certified
enclosure of the node with the exact second-order (Hessian) sign of the separation there,
so the crossing's branches are proved, not read from the net's field.
