# Equality cases in the D5 index-four bound

This source-only computation classifies all selections attaining the D5
minimum-bivector index bound, not only the nested construction used to attain it.
From the `d5-index` package root:

```sh
python3 -I -S -B equality/run.py --output /new/path/d5-equality-results
```

Python 3.9+ standard library and a C++17 compiler **with its standard C++ library
headers** are required. Use `--compiler /path/to/g++` to select another compiler.
The independent implementation uses the C++ standard library. On systems with an
incomplete clang C++ installation, install/configure that toolchain or select a
working GCC compiler; the simpler sharp-bound search's C headers alone do not
suffice for this second implementation.

The output directory must be new and outside the source package. The runner
copies source only, compiles both programs afresh, enumerates all maximizers,
classifies them, checks each orbit representative by independent cofactor
expansion, performs an independently authored anchored enumeration, and tests
malformed-input rejection. No saved masks, representative table, binary or
success receipt is consumed.

The successful status is `complete_equality_census_and_orbit_classification_passed`.
It certifies 21,312 labeled ten-element sets, split into 18 isometry orbits:
five of size 1,920, twelve of size 960 and one of size 192. Exactly three orbits
contain a full D4 seed; these account for 3,840 sets, leaving 17,472 unseeded sets.
The three six-row seeds are equivalent and have determinant 16 (exterior index 2).
The displayed doubled-edge construction is orbit 4 of size 960. The pentagon
support example is orbit 18 of size 192 and has no D4 seed.

`representatives.json` is generated in the output directory and lists every
representative, its orbit/stabilizer sizes, omitted seed coordinates and support
multiplicities. Triples and their three edges are lexicographically ordered;
the four line signs are `(1,-1,-1)`, `(1,-1,1)`, `(1,1,-1)`, `(1,1,1)`.
Rows are numbered from zero. These conventions agree with the manuscript table.

## Coverage and independent checks

`all.cpp` visits all increasing ten-subsets of the forty signed-triangle lines.
It retains a prefix whenever its projected Hadamard bound can still reach
64 squared, including equality. It emits precisely the masks with squared
Gram determinant 4,096; direct row determinants independently check leaf values.
The recurrence, integer divisibility and overflow proof are in `../PROOF.md`.
No row-zero anchoring is used by this primary traversal.

`classify.py` explicitly applies all 1,920 effective signed coordinate
permutations, including the wedge sign when an ordered edge reverses. It takes
the least remaining mask, removes its entire orbit, and checks orbit-stabilizer
sizes and closure in the enumerated set. It computes the seed criterion rather
than reading it from a saved table. Every representative is also independently
checked by recursive determinant expansion using `../verify.py`.

`independent.cpp` is a separately authored implementation: it fixes the first
line, finds 5,328 equality sets containing it, and traverses their images under
generators. Transitivity on the forty lines and ten incidences per selection give
5,328 times 40/10 = 21,312. Its orbit histogram must agree with the primary one.
The research version omitted the exterior sign on a reversed edge in its
permutation action. This portable copy corrects that action, and the corrected
program was independently recompiled and rerun. The anchored count did not
involve that action; the corrected orbit calculation gives the stated histogram.
The original research file remains preserved separately.

The manuscript proves that every isometrically embedded D4 in D5 is a coordinate
hyperplane root lattice. Its 24 roots force this: a hyperplane with z zero normal
coordinates and nonzero absolute-value multiplicities m_j contains
2z(z-1)+sum m_j(m_j-1) roots; z<=3 allows fewer than 24. Thus six selected triangles
avoiding one coordinate are exactly the full-seed criterion. Computation uses
this proved reduction, not an assumption that all embeddings are coordinate.

Negative tests reject incomplete or duplicate masks, invalid cardinality,
out-of-range or malformed values and disabled Python assertions. Both C++
implementations retain exact-divisibility checks; the independent build refuses
`NDEBUG`. A failed or interrupted run is not accepted. Exact computation plus
these mathematical coverage arguments is not proof-assistant verification.
