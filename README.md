# Computational supplement for Local maxima of the rank-two Rankin invariant in dimension four

[Paper on arXiv](https://arxiv.org/abs/2611.38482) · [Archived supplement v1.0.0 on Zenodo](https://doi.org/10.5281/zenodo.24617095)

The programs, witnesses and reproduction commands cover the eight-plane enumeration, the finite rank-four classification and the two determinant searches in D₅. The [computation guide](computation-guide.md) describes the algorithms and intermediate counts from the earlier enumeration. [Worked examples](worked-examples.json) include all ten signed assignments for the surviving configuration.

## Verify the delivered files

From the extracted supplement directory, run the following in a POSIX shell. The first command checks every listed file. Python 3.14.2 on macOS arm64 was used for the recorded runs. NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0 and mpmath 1.3.0 are pinned in the frozen requirements. Dependency installation requires those packages locally or access to a package index.

```sh
shasum -a 256 -c SHA256SUMS
ref="$PWD"
scratch="$(mktemp -d)"
src="$ref/source"
python3.14 -m venv "$scratch/venv"
py="$scratch/venv/bin/python"
"$py" -m pip install -r "$src/rankfour-classification/requirements.txt"
```

### Reproduce Algorithm A.1

Run the following from the extracted supplement directory. The checker constructs the 35 binary lines and their exterior coordinates from scratch. It prunes a family when it first contains an independent incident triple or four pairwise transverse lines. A coordinate cycle and an elementary addition generate the orbit action: conjugation gives additions around the cycle and commutators give the other ordered pairs.

```sh
"$py" -I -B check_eight.py > "$scratch/eights.json"
cmp eights.json "$scratch/eights.json"
```

The 27,720 remaining eight-sets have five orbits, ordered by lexicographically least representative. Coordinates are encoded with the 12 coordinate in the least significant bit, followed by 13, 14, 23, 24 and 34. Lexicographic edge order fixes a forest; every remaining sign is tried. Among 768 assignments, eight pass the signed three- and four-column relations. The receipt records forest edges, free edges, and each retained sign sequence. Representatives 1 and 4 give quartet spectra of trace norm six. Representatives 2 and 3 give the two pairings of Lemma A.3 up to sign changes and reversal. Representative 5 has no surviving assignment. Quartet indices are zero-based. The checker also verifies both transverse-quartet spectra, the annihilator and minor for the rank-five grid eight, and the rank-six minor for the seven.

### Check the supplied witnesses

```sh
"$py" -B verify_bindings.py rankfour --receipt "$scratch/bindings.json"
cmp bindings.json "$scratch/bindings.json"
"$py" -B check_quartets.py rankfour --receipt "$scratch/quartets.json"
cmp quartets.json "$scratch/quartets.json"
"$py" -B test_bindings.py rankfour
"$py" -B examples.py rankfour > "$scratch/examples.json"
cmp worked-examples.json "$scratch/examples.json"
```

The terminal checker reads the enumerated sets and their transports, binds each reference key to its pairing, coordinate lattice and projective directions, then reruns the exact final metric consumers on the supplied witnesses. Numerical proposal generation is unnecessary for this path. The checker also follows the 29,199 index-one orbit nodes through their rooted integral exchanges and verifies every one of the 7,470 index-two assignments. The terminal census consists of 469 large and 36 compressed small references. The frozen r11 replay also includes the earlier 682-certificate computation for comparison.

### Regenerate from frozen source

Use a fresh scratch directory and the setup above. The three commands below take their inputs from the source directory. The numerical routines propose exclusion or metric witnesses. The verifier accepts a mathematical conclusion only after checking its exact identities, inequalities and coverage. The limited least-marking catalogue supplies reference cases; the unrestricted 25-chart cover and verified transports establish their sufficiency.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$py" -I -B "$src/rankfour-classification/computation/uniform/run.py" --output "$scratch/rankfour"
cxx="${CXX:-g++}"
"$py" -I -S -B "$src/d5-index/run.py" --compiler "$cxx" --output "$scratch/d5-max"
"$py" -I -S -B "$src/d5-index/equality/run.py" --compiler "$cxx" --output "$scratch/d5-equality"
"$py" -B "$ref/compare.py" "$scratch/rankfour" "$scratch/d5-max" "$scratch/d5-equality"
"$py" -B "$ref/verify_bindings.py" "$scratch/rankfour" --receipt "$scratch/new-bindings.json"
cmp "$ref/bindings.json" "$scratch/new-bindings.json"
```

Use GCC or Clang with C++17 standard-library headers and `__builtin_ctzll` support. Set `CXX` to the compiler's executable path before assigning `cxx` (e.g. `export CXX="$(command -v g++-15)"`). Both recorded searches used GCC 15.1.0. Apple Clang with its matching SDK also ran the equality search after `export CPLUS_INCLUDE_PATH="$(xcrun --show-sdk-path)/usr/include/c++/v1"`. Leave Python assertions enabled. On the recorded machine the rank-four run took 282.9 seconds, including 135.9 seconds for the original 35 stages and 32.2 seconds for the unrestricted enumeration. The two D₅ runners took 8.2 and 13.2 seconds including compilation. These times exclude dependency installation.

## From the cover to the conclusion

The manuscript applies the tests in this order. Strict gaps exclude 430 of 505 bound references. Of the remaining 75, twenty have four directions whose pairing has trace norm six. Rankin equality excludes these twenty. The original metric witnesses exclude another 54 and leave (656,10,117), the ten directions of A₄. The raw metric categories below precede the quartet test and remain useful for replaying r11.

For every reference, `quartets.json` lists its key, exact feasible upper value and first decisive test in the paper. Each of the twenty equality records also identifies four zero-based rows in the reconstructed reference and their characteristic polynomial in descending degree. The checker isolates its real roots with rational intervals and counts multiplicities. For the other 485 keys the feasible upper value is strictly below 3/2, which excludes threshold equality for every diagonal weighting. The source verifier checks the feasibility certificates. Lemma A.3 derives the second-pairing contradiction directly in the manuscript using the exterior minimum and the arithmetic–geometric mean inequality.

| Location in this package | Schema and check |
| --- | --- |
| `rankfour/reference-results/selected_eight/` | The historical r11 binary census has 35 points and 282,100 star-free eights in 36 orbits. Lexicographically ordered orbit and zero-based signing index key the signed matrices. Of 55,552 normalized signings, 5,314 pass congruences, 2,120 short relations and 688 inertia. The files `nuclear-certificates.json` and `weighted-certificates.json` exclude disjoint sets of 644 and 38 keys. The remaining six keys have orbits 7, 11 and 36. |
| `rankfour/global_bounds.json`, `global_equality.json`, `work/run24/` | The initial 181 keys partition into 25 without admissible glue, 129 strict exclusions, two equality-forcing cases, and 25 surviving charts. A chart JSON.GZ stores its pairing, indexed directions and sets by layer. The summary records completeness, counts, hashes and the terminal empty layers. It gives 234,337 marked records of basis index one and 7,470 of index two. |
| `rankfour/work/` | Fixed-map files, integral exchange witnesses and the transport outputs take the 29,199 fixed-basis orbits at index one to the reference catalogue, and the 7,470 index-two records to 85 representatives. Small charts 659, 662, 691 have 64, 12, 12 cases before compression. |
| `bindings.json`, `rankfour/uniform_reference.json`, `rankfour/small_gaps.json` | Each terminal key is (chart, size, zero-based representative). The binding digest encodes integer pairing Q, half-glue class of K and canonically signed, sorted doubled directions of S. The exact checker joins those data to the arguments used in the terminal metric test. The 469 large keys partition into 408 strict gaps, 50 omitted or shorter nulls, six unequal selected norms, three failures of perfection, one failure of positive balance and one local maximum. The 36 small keys give 22 strict gaps and 14 omitted or shorter nulls. Small gap rows imply size ten. |
| `rankfour/reference-results/classification/` | Complete exact witnesses for the reference metrics, lower and upper bounds, saturating supports and integer coordinate identifications. The checker reads these named JSON files directly. |
| `d5-max/`, `d5-equality/` | `witness.json` supplies the determinant-64 selection. `masks.txt` lists 21,312 labeled selections. `representatives.json` gives 18 orbits (five of size 1,920, twelve of size 960, one of size 192). The independent anchored search gives 5,328, with the same orbit histogram. The maximum search visits 5,925,544 prefixes and tests 14,120 complete determinants. The equality search visits 66,796,680 prefixes and 1,227,712 leaves. |

### Three exact calculations

* **Trace exclusion in the historical r11 search.** In `worked-examples.json`, `trace` gives orbit 3, signing 0, its signed pairing Q and symmetric integral numerator S. At denominator 1,000,000 all eight leading principal minors of each of dI−S and dI+S are positive. Thus S/d is a contraction. Its trace pairing with Q is 12,031,862/1,000,000, strictly above the admissible bound 12.
* **Singular covariance.** For key (656,10,6) the four zero-based support rows 1,3,7,8 carry weight 1/4 each. Writing Y for these rows and E=YᵀY/4, the recorded rational H satisfies HEH=QEQ/2. E has rank four. Both H−Q/√2 and H+Q/√2 are positive semidefinite of rank four. The factorized lower and upper bounds meet at √2. The four support rows have H-norm squared one, while each of the six other selected rows has H-norm squared 7/8. The strict selected-norm test therefore excludes this key. The stored H and all ten directions allow each multiplication to be repeated.
* **Survivor.** For (656,10,117), `survivor` gives the unimodular matrix U and every selected chart row x with Ux in standard exterior coordinates. Each mapped row is a signed wedge of two edges of the four-dimensional simplex with vertices 0,e₁,…,e₄, indexed 0 through 4. The triangle field lists vertex indices in ascending order. The sign compares Ux with (vⱼ−vᵢ)∧(vₖ−vᵢ). All ten triangles occur exactly once. U has determinant −1. The example checker tests both UᵀJU=Q and UᵀC₂(I+11ᵀ)U=3H for the area-one exterior metric H.

### Comparison and rejection evidence

A second clean r11 replay agreed on all chart-layer counts and hashes, signed trace exclusion keys, terminal outcome keys, the integral survivor identification, the D₅ maximum witness, every equality mask and all orbit representatives. `compare.py` repeats that mathematical comparison for a fresh run. The exact verifiers also accept the regenerated certificates; floating-point proposals and timings can vary across platforms.

The rank-four wrapper rejects six corrupted witnesses, four invalid denominators and an incomplete case ledger. Its coverage suite rejects global or local partial covers, omitted or missing charts, a corrupt layer and disabled assertions. The duality suite tests malformed PSD factors, signs, lattice membership and normalization. See `rankfour/work/rejection-results.json` and `duality-tests.json`. The two D₅ suites record rejected summary, witness and mask mutations in `d5-max/tests.json` and `d5-equality/negative-tests.json`. The supplemental binding tests exercise transposed direction rows, swapped transport labels, changed pairing or lattice, switched representatives, duplicate/missing keys and a same-size key substitution. Validation receipts retain step results and timings; machine-specific command paths were removed. The tested commands above are relative to the extracted package.
