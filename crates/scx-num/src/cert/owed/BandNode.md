Where the field path of `scx_ssi` reads a proved saddle square on its field made again about
the square (`Cell::about` in `general/zeros.rs`, rows PF2043 and PF2415) and that remade field
lies within its exact band everywhere (row PF2450): the band, `L (shift + delta)` with the
piece's gradient bound `L` and form shift and the larger of the piece net's and the remade
net's `delta` (`Bounds::exact_over` in `general/field.rs`), is how far the exact surfaces'
field may be from the computed one. Inside it the exact field may be zero anywhere in the
square, so the saddle, the graph and the crossings read from the remade field are the net's,
not the exact surfaces'. Where a common tangency of the two surfaces is proved with an
indefinite relative curvature and a reach that holds the square's box (`touch_end`: Krawczyk's test on the tangency
system, the relative second fundamental form's determinant proved negative over its box), two
branches cross there: nothing is owed, unless a tangent floor joins the answer, which reads
the node's arms otherwise. Elsewhere (a tangent floor ending at the node; a tangency the test
cannot isolate) the
answer keeps what the remade field gives, as the pin's march reads its node from samples
(`compute_singularity_point`), and is Sampled. Owed: the exact surfaces' branch count at such
a node.

Also where two faces on spindle tori cross at a saddle of the difference of their forms
(`node_arms` and `spindle_branch` in `general/field.rs`, rows PF7135 and PF7136). The saddle is
found by Newton, and half the width of the neck between the two branches there,
`sqrt(2 |g| / k)` with `g` the difference at the saddle and `k` its curvature across the neck, is
read from evaluated values. At most a quarter of the coincidence, the two are written through the
one point and the node is given the four arms its saddle's directions give it. Where the
difference at both saddles of two parts about one centre is within what the parts' recorded
distances from their definitions could make it, the form is first moved by the linear function that
puts both nodes on it (`Difference::with_nodes`), and its margins count the move. Owed: that the
saddle is there and is the only one by it, and an enclosure of the neck's width, so that the
branches of the exact surfaces come within the coincidence of the node; and that the parts'
definitions, not only the values at the two saddles, allow the move.

And where an edge along one spindle's meridian is read against the other face on that same form
(`SpindlePair::meridian_crossings` under `Proofs::Sample`, taken in `scx_boolean`'s `contact.rs`),
the answer that the edge does not cross the face included, whether or not a node or a branch of the
two is in either face. Owed: that the surfaces cross along the edge where the form does and nowhere
else.
