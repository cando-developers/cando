# Comparing Cando SMIRNOFF assignments with OpenFF

This optional ASDF system reads a single, fully parameterized molecule.
It does not retype the molecule or change the production force field.
Use a fresh export path. No Cando rebuild is necessary.

## Export in Cando

Load the ASD explicitly if it is outside the ASDF search path.

```lisp
(asdf:load-asd (truename "~/Development/cando/extensions/cando/src/lisp/force-field-validation/force-field-validation.asd"))
(asdf:load-system "force-field-validation")
(ff-validation:export-parameters molecule energy-function #P"/tmp/one.json")
(ff-validation:matching-rules molecule :angles (list ng cg cd))
```

The last expression takes atom objects, in tagged order. It returns matching
bonded rules in precedence order, last wins. Use :bonds, :angles,
:propertorsions or :impropertorsions. For a cached assignment this is a
fresh matcher replay. The numerical bonded terms always come from the
assembled energy function, even if the cached values disagree with the replay.
The vdW ID comes from the assigned atom type. Its radius and epsilon come
from that type's SMIRNOFF record. The pair check reads the actual Cando
Lennard-Jones coefficients.

In a Spiroligomers session with the model, trainer inputs and charges loaded,
load the optional adapter *after* the ASD registration above.

```lisp
(asdf:load-system "spiros/force-field-validation")
(length (spiros:trainer-force-field-contexts))
(spiros:export-trainer-force-field :ETHYL_-SIDE_PRA4RS_-DKP_PRE4RS #P"/tmp/ethyl.json")
(spiros:export-trainer-force-field :ETHYL_-SIDE_PRA4RS_-DKP_PRE4RS
                                  #P"/tmp/fresh.json" :uncached t)
(spiros:export-all-trainer-force-fields #P"/tmp/examples/"
  :contexts '(:PRA4RS_-DKP_PRE4RS :PRO4RR_-DKP_PROS))
```

Omitting :contexts exports every registered context. The default path uses
the trainer's normal parameter cache, including cache misses. The uncached
option uses the foldamer's real training force field for that assembly only.

## Compare in Python

Use the pinned environment because Interchange's torsion collection APIs
are version dependent. Run inside python/ with the official Sage 2.3.0 and
project additions files installed under ~/common-lisp/tlt/open-force-field/data/smirnoff/
or specify --ff-dir. Use --stock for a separate comparison against Sage alone.

```sh
micromamba create -f environment.yml
micromamba activate ff-validation
python -m unittest test_compare
python compare.py /tmp/ethyl.json --out report --explain Angles:26,25,36
python compare.py /tmp/examples/*.json --out examples
```

Use a separate report directory for each run. Identities use zero-based
indices with residue numbers, residue names and atom names. For --explain
use SMIRKS tag order, with the center second for impropers. The JSON report
retains all actual ordered tuples and the matched rule histories for that site.

Exit 0 means the checked items agree, 1 means discrepancies or unavailable
pair data, and 2 means at least one input failed. A graph import error never
counts as a successful comparison. Read errors.txt for failed inputs.
summary.csv counts sites and terms separately. interactions.csv shows
individual assignments. by-rule.csv groups disagreements by rule.
charge-differences.csv lists discrepancies between topology and ionization.
pairs.csv lists raw pair mismatches and whether a kcal conversion accounts
for them. JSON includes input force field hashes, versions, and checks omitted.

## Interpretation

* The exporter writes schema 1 JSON with a trainer name, charge source and
  typed records. ATOM stores index, residue number, residue and atom names,
  element, ionization, atomic charge, stereo type, configuration, then x/y/z
  in angstroms. Undefined coordinates are null. EDGE stores explicit bonds.
  Generic exports use ionization. The Spiroligomer wrapper uses the integer
  charges in trainer topology definitions. It rejects fractional charges.
  --strict-ionization forces use of the unaltered ionization values. No
  protonation, hydrogen generation or coordinate-based repairs are performed.
* The reference uses ForceField.label_molecules and OpenFF Interchange's
  proper and improper collections. It checks the graph after import. It
  preserves Cando stereo annotations for inspection, without reconstructing
  stereo for matching. Use with the specified non-stereospecific rules.
* Bonds and angles store (length or angle, k). Lengths are in angstroms,
  angles and phases in degrees. Force constants use kcal/mol per squared
  angstrom or radian, with the SMIRNOFF 1/2 prefactor. Linear bends
  explicitly report the distinct functional form. Torsions store
  (periodicity, phase, effective k/idivf in kcal/mol). Improper sites use
  the unique center by connectivity plus sorted neighbors. Only full reversal
  is treated as equivalent when comparing ordered dihedral terms.
  vdW stores (Rmin/2 in angstroms, epsilon in kcal/mol). Numerical tolerances
  are 2e-6 relative or absolute and 0.0002 degrees circular for phases.
* Explicit Pair and Pair14 entries store A and C for A/r^12 - C/r^6.
  The checker verifies 1-2 and 1-3 exclusions, 1-4 pair membership and
  coefficients, and longer-range terms present in the export. The ordinary
  neighbor list may be empty before coordinates are generated. The
  conversion-only flag tests the observed ratio 4.184/4.1868, preserving
  the raw difference.
* Constraints are listed for OpenFF only. Electrostatic scaling, charge
  generation, energy and gradient equivalence are outside this assignment
  test. Different improper term counts or atom orders alone do not establish
  a fixed ratio of energies or forces.
