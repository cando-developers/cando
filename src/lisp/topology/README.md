# topology

## Fragment declarations (parser foundation)

`parse-training-context` accepts an optional `:fragment` declaration:

```lisp
(topology:parse-training-context
 '(topology:training-context
   :name "PRO seed"
   :context ((pro :as current))
   :fragment (:coordinate-system :internal
              :build ((:atom (current :CG :HG1 :HG2))))))
```

An explicit declaration requires `:coordinate-system` and a nonempty `:build`
list. Selectors are `(:atom (label :NAME ...))`, `(:atom :NAME)`, or
`(:ring reference)`. Ring markers and anchors name exactly one atom. Bare
atom keywords require a unique declared label named `CURRENT`; they do not
default to the focus node. Explicit labels use symbol identity, like existing
shape-key selectors.

`:external` is accepted as an alias for `:cartesian`; the parsed coordinate
system is normalized to `:cartesian`.

Cartesian declarations also require `:anchors (:origin reference :x reference
:xy reference)`, identifying three distinct atoms. Internal-coordinate
declarations omit `:anchors`. Parsed references share the context's declaration
nodes, including after serialization. Foldamers can specialize
`parse-training-fragment (foldamer expression nodes)`.

`training-context-fragment` returns NIL when the declaration is absent. This
preserves the existing all-focus-atoms/internal-coordinate convention.

Run the parser and serialization checks with
`(asdf:test-system "topology/training-context-tests")`.

### Internal-coordinate subsets

`build-internal-context-fragment` resolves explicit `:atom` selectors against
assembled context residues and builds only those joints. Without `:fragment`,
it selects all joints of the focus residue. Selector order is not build order:
the builder derives order from instantiated joint dependencies, including
complex-joint input-stub references. It does not create a new joint tree.

```lisp
(topology:build-internal-context-fragment
 context assembler focus-monomer internals coordinates
 :available-joints already-built)
```

`internals` must already contain the assembler's internal-coordinate values.
`already-built` is an EQ hash table whose true entries identify joints with
valid external coordinates; omit it for the initial seed. The function returns
the coordinate vector and a new availability table for the next fragment.
Missing references, dependency cycles, and attempts to rebuild owned atoms
signal errors. Failed builds leave the caller's coordinates and availability
table unchanged. Successful builds copy back only the selected atoms.

The dependency API `internal-fragment-joint-dependencies` is generic. Ordinary
bonded joints, jump joints, and complex bonded root-seed joints are supported;
cached anchored/stub frames require further implementation and are rejected.
Run `(asdf:test-system "topology/fragment-joint-tests")` for subset-build tests
using real C++ joints.

### Deferred adjusted branches

Fragment rotamers also have a separate `fragment-shape-cache`; this is not the
legacy `backbone-shape-key-cache`. Passing `:foldamer` to fragment capture invokes
`make-fragment-shape-cache`. The real training hook supplies it; low-level callers
may omit it when they only need geometry.

The foldamer implementation records selected Cartesian rings in CP-driver atom
order, using context-relative atom identities rather than transient atom indexes.
Spiroligomer PRE4 internal fragments record the incoming nitrogen–CGC–CG–NG
dihedral (the nitrogen's name may differ between linkers). Parameters, bins, a
schema version, and `fragment-binning-policy` are stored and preserved by gathering.
Gathering rejects mixed policies. `foldamer::verify-fragment-shape-cache` checks
policy compatibility and remeasures saved identities against rebuilt geometry.
Sidechain selection still uses the legacy caches; connecting these new physical
components to sidechain lookup is separate, unfinished integration work.

`internal-adjust-from-externals` implements the new planar and tetrahedral
hydrogen-pair calculations using supplied, completed reference coordinates.
It updates target internals without rebuilding the tree or modifying the supplied
external array. Existing `internal-adjust` callers retain their compatibility
path, which reconstructs coordinates before calling the same calculation.

`split-deferred-adjustment-joints` partitions a selected joint set into early
atoms and complete adjusted branches. Descendants are deferred with their root:
SAR's CM must be adjusted before its three methyl hydrogens are built. An early
atom depending on a deferred atom is an error.

After the early fragments and adjustment references have been built, call
`build-deferred-adjustment-branches` with initialized new-style adjustments,
populated internals, coordinates, and an EQ `:available-joints` table. It orders
branches by reference availability, adjusts each target from completed geometry,
and builds the target and descendants using single-joint updates. Both arrays
remain unchanged on failure; successful calls return coordinates and a new
availability table. Overlapping ownership and missing/cyclic references are errors.

Planar declarations may specify fixed target internals, for example
`(:planar :references (CG (:plug :-dkp)) :internal (:distance 1.47d0 :angle 120d0))`.
Distances are in angstroms and angles in degrees. With no override, the measured
bond length is retained and the direction is opposite the reference-bond bisector.
A declared angle replaces the resulting parent/grandparent bond angle while
retaining the planar dihedral. These options apply to the target, not descendants.

The mixed-fragment coordinator invokes this late pass; the legacy assembler is
unchanged. Spiroligomer synthesis declarations now use new-style adjustments;
other legacy topology declarations remain supported by their old path. Tests compare both
adjustment calculation paths and exercise a CM branch with three hydrogen children:
`(asdf:test-system "topology/deferred-adjustment-tests")`.

### Cartesian selection and placement

`resolve-cartesian-context-fragment` takes a training context, assembler, and
focus monomer. It resolves `:atom` and `:ring` selectors against the assembled
chemistry, including rings crossing residue boundaries. Ring markers must be
heavy atoms identifying exactly one perceived ring. The generic
`fragment-rings-containing-atom` permits foldamer-specific selection policy.

Selected rings gain directly bonded terminal atoms only within the same
residue; expansion is not recursive and does not pull in sidechain monomers.
All selected ring atoms must belong to declared context nodes. Anchors are
excluded from ownership. Only the origin anchor may itself belong to a selected
ring: orientation-only anchors cannot be held fixed while also preserving that
ring under arbitrary anchor-triangle dimensions.

The transient resolved fragment holds joints, anchors, selected chemical rings,
and context-relative atom references. Built atoms are ordered by declaration
node order and atom name, not molecule indexes or selector order.

`extract-cartesian-fragment-values` records packed XYZ triples in the anchor-local
frame. `place-cartesian-fragment` places those values in the current anchor frame:

```lisp
(let* ((fragment (topology:resolve-cartesian-context-fragment
                  context assembler focus-monomer))
       (values (topology:extract-cartesian-fragment-values fragment training-coordinates)))
  (topology:place-cartesian-fragment fragment values coordinates
                                    :available-joints already-built))
```

The availability and transactional-write rules match the internal subset API.
Placement requires three already-built anchors, rejects degenerate frames and
owned targets, and updates only selected coordinates. The normalized frame
allows different source/destination anchor lengths and angles. Packed values
must match the resolved atom-reference order; database storage and compatibility
validation are not yet implemented. Run
`(asdf:test-system "topology/fragment-cartesian-tests")` for chemical selection
and rigid-placement regressions.

### Mixed-fragment coordinator

`update-fragment-externals` accepts an explicit list of `fragment-build-step`
objects. Use `make-context-fragment-build-step` to resolve a context, focus
monomer, and packed coordinate values into a step. Internal values follow the
resolved joint dependency order; Cartesian values follow the resolved atom-reference
order. Database lookup is not performed by this API.

```lisp
(topology:update-fragment-externals
 assembler steps internals coordinates
 :adjustments initialized-new-style-adjustments
 :available-joints previously-built-joints)
```

The coordinator loads internal triples, defers complete adjusted branches, and
builds early fragments in reference-dependency order regardless of input order.
Cartesian fragments are rigidly placed. Once early geometry is available, their
internals are extracted without rebuilding the unadjusted Cartesian geometry.
The late pass then adjusts targets from completed geometry and builds their
descendants. Cartesian-owned adjustment targets are temporarily placed so their
original internals can be measured, but cannot supply anchors or early build
references before adjustment. Deferred internal branches remain unbuilt until
the late pass.

Both coordinate arrays are updated only after the entire plan succeeds. The
returned availability table includes all completed joints; the caller's table
is not modified. Overlapping ownership, missing references, cycles, and an early
fragment depending on a deferred atom are errors. The scope is the supplied plan,
not a check that every atom in the assembler has an owner.

Callers must supply all applicable initialized new-style adjustments explicitly.
Legacy internal/external adjustments are not discovered or invoked. Integration
with ordinary `update-externals`, legacy declaration
migration, incremental rebuilds, and ligand transforms remains pending.
Run `(asdf:test-system "topology/fragment-builder-tests")` for the mixed pipeline
and whole-plan rollback tests.

### Fragment rotamer catalogues and selection

`rotamer` now stores geometry in `coordinate-values`. The old `internals-values`
accessor and initarg remain aliases for legacy code, not a second array. New
`internal-fragment-rotamer` and `cartesian-fragment-rotamer` subclasses distinguish
representations. The old training class `fragment-internals` retains its legacy
geometry and now carries an optional paired fragment definition and conformation.
New Cartesian records do not use its separate `coordinates` slot. Existing
saved-data migration is not provided.

`rotamers-conformers-database` has a separate `context-to-fragment-rotamers` map alongside
the legacy `context-to-rotamers` map. Each `fragment-rotamers` catalogue stores its
training context, representation, built-atom identities, and ordered anchor
identities. An identity consists of a plug path from the context focus plus an
atom name. Neither training molecule indexes nor live joints are stored.

```lisp
(let ((catalogue (topology:make-fragment-rotamer-catalogue
                   context context-symbol assembler focus-monomer)))
  (topology:record-fragment-conformation catalogue assembler focus-monomer internals coords)
  (setf (gethash context-symbol (topology:context-to-fragment-rotamers database)) catalogue))
```

Recording copies coordinates into catalogue order and returns the new index.
Cartesian values are anchor-local XYZ triples. Internal values come from the
supplied assembler internals. Callers must provide mutually consistent training
geometry. The foldamer trainer attaches a capture immediately before appending
each accepted legacy record. Copies and cache upgrades preserve this immutable
capture, including its trainer index and energy, through checkpoint serialization.

The Spiroligomer backbone gather task builds the separate fragment map from the
selected clustered records, using their probabilities and current free energies.
Changing a `conformers-database` into a `rotamers-database` preserves this map.
All-legacy input produces no fragment catalogue; mixing captured and uncaptured
records is rejected. Use fresh training output to populate the new catalogue.
Physical-fragment shape-key cache population remains pending; legacy ring caches
are not automatically copied into the new representation.

`update-selected-fragment-externals` accepts selection triples
`(focus-monomer context-symbol fragment-index)`, resolves their catalogues, maps
values to assembled joints by identity, and invokes the coordinator. It takes
the same `:adjustments` and `:available-joints` keywords. Missing identities,
changed anchors, representation mismatches, and invalid indexes are errors.

Fragment indexes are independent of legacy rotamer indexes. Existing
`oligomer-shape` selections and optimized-geometry sentinel indexes are not
implicitly reused. Integration with those selection producers remains pending;
the new catalogue currently follows the existing clustering selections. Run
`(asdf:test-system "topology/fragment-rotamer-tests")` for capture, selection,
order remapping, paired training captures, database conversion, independent legacy
storage, and both serialization-reader tests.

## Rotamer lookup

Resolve a monomer's selected rotamer through the oligomer-shape:

```lisp
(topology:lookup-rotamer oligomer-shape monomer)
(topology:lookup-rotamer oligomer-shape monomer rotamer-index)
```

Ordinary indexes address the monomer-context's catalogue vector directly.
`topology:+optimized-rotamer-index+` (`#xffffffff`, the final unsigned 32-bit
index) selects an ordinary `topology:rotamer` stored in the shape's
`optimized-rotamers` hash table. A missing embedded rotamer or an invalid
catalogue index signals an error.

`topology:oligomer-shape-from-coordinates` captures the final coordinates in a
private copy of a shape. Its rotamer-shapes initially select the embedded
geometry. Fixed residue-shapes retain their stored Cartesian positions.
`catalogue-shape-keys` preserves the inherited sidechain classification, so
`topology:catalogue-shape-key` can resolve allowed catalogue indexes even when
backbone selections use optimized geometry. A saved `nil` key is valid.

Captured shapes permit catalogue sidechains and the embedded optimized
sidechain, with the optimized choice last in each allowed-index vector.
Their permissible backbones contain only the optimized choice, supporting
fixed-backbone sampling. Copying a shape copies its mutable selections and
optional maps; the optimized rotamers and shared catalogue remain immutable.
Serialization stores only the embedded geometry and inherited keys. Ordinary
shapes omit these optional slots and older serialized shapes load with `nil`.
