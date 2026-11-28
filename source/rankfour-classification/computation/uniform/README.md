# Uniform finite cover and exact metric certificates

This directory implements the manuscript's uniform coverage and certificate
arguments. From the release root, with the dependencies in `requirements.txt`:

```sh
python -I -B computation/uniform/run.py --output /new/path/rankfour-results
```

The output directory must not already exist and must lie outside the release.
The runner works from any current directory when given an absolute script path.
It rejects `-O`, regenerates every input from source and writes all temporary
work beneath the new output directory. It reads no saved expected output,
certificate or success receipt. A resource limit or incomplete chart causes a
failure, never a successful partial proof.

## Mathematical contract

1. **Reference generation.** The existing `computation/run.py` regenerates its
   nine selected-eight and twenty-six classification stages using
   `--without-expected`. Its numerical routines propose witnesses, which are
   checked exactly. The historical conditional cover supplies reference
   proposals; its least-key completeness argument is not a premise of the new
   coverage proof.
2. **Uniform enumeration.** `uniform_cover.py` starts from the globally allowed
   basis charts and uses pairing, actual-lattice index, globally allowed
   sub-basis and selected-eight tests. Hereditary subset extension continues to
   an empty layer. It generates all 24 index-one charts and the index-two
   triangle chart, with 241,807 retained full-set records.
3. **Total transport.** `transport_cover.py` first rejects missing charts,
   incomplete layers and mismatched payloads. It then maps all 234,337
   index-one records (29,199 fixed-basis orbits) to proposed certificate keys
   using checked integral basis exchanges and signed symmetries.
   `triangle_transport.py` separately maps all 7,470 index-two records while
   checking the glue lattice. Pairing is preserved up to sign. Every selected
   set is mapped as a whole, not merely a subset.
4. **One lower-certificate rule.** `certificate_core.py` checks real positive
   semidefinite rank-one factors, lattice-null witnesses, exact coefficient
   normalization and the matrix identity establishing the lower bound.
   `global_bounds.py` checks 129 global basis exclusions;
   `global_equality.py` checks the two D4-forcing equality charts by exact slack
   kernels. Neither global argument assumes eutaxy of a partial basis.
5. **Metric outcomes.** `uniform_reference.py` checks all large strict-gap and
   reference cases, and the small reference representatives. `small_gaps.py`
   checks the remaining small-chart gap cases with the same lower rule.
   Equality identifies a reference metric only under the manuscript's
   spanning, complete-minimum-set and positive-eutaxy hypotheses. Complete
   shortest-shell and tangent tests then give the stated outcomes.
6. **Geometric finite checks.** `verify_type11.py` checks the type-11 integral
   reconstruction identities against the fresh signed census;
   `verify_relaxation.py` is an ancillary negative control: it verifies a
   feasible relaxed-metric counterexample with determinant 16/9. This research
   diagnostic explains a limitation of a discarded relaxation and is not a
   premise of the classification proof.
   `signed_redundancy.py` regenerates the signed census and asserts that every
   one of the 5,314 congruence survivors passes the former energy filter. Thus
   deleting that redundant filter from the written argument does not remove a
   needed exclusion. The new signed results are compared with the fresh
   generator's complete orbit records.
7. **Failure tests.** `test_duality.py` checks valid singular/full-rank
   factorizations and rejects malformed, complex and unresolved-sign data.
   `test_coverage_rejection.py` corrupts fresh outputs to ensure partial or
   omitted charts, incomplete layers, missing payloads and altered counts are
   rejected. The earlier certificate-rejection tests also run.

A successful top-level result is
`complete_source_regeneration_uniform_cover_and_exact_acceptance_passed` in
`validation.json`. That receipt includes executed commands, times and source
hashes. Its 469-entry *reference metric* ledger is not the enlarged cover:
the total transports connect the two. It contains 468 exclusions and one
A4-or-dual identification, with no unresolved entry. D4, integral
reconstruction and converse optimality retain their separate mathematical
roles in the paper.

The runner is a finite exact component of the proof. It does not replace the
written proof that the candidate domain covers all lattices, the soundness of
its certificates, or the geometric identification. No proof-assistant
verification or complete general-purpose SDP solver is claimed. Failure to
find or check a witness is unresolved, never an exclusion.

The `test_*` and raw converter scripts are intended to run on the fresh working
copy assembled by `run.py`; the supported public command is the runner above.
The 600-second enumeration budget is a failure guard, not a theorem bound or a
promised runtime. Reported benchmarks exclude dependency installation.
