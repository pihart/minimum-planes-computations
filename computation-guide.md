# Computational guide

The earlier exhaustive enumeration provides an independent comparison with the eight-plane enumeration in Algorithm A.1.

## Run the three searches

Start in the `source/` directory. Use Python 3.14.2 for the tested rank-four environment, a C++17 compiler with its standard library headers for the two D₅ searches, and new output directories outside the extracted tree. Set `scratch_dir` to an existing absolute directory for the environment and results.

~~~sh
python3.14 -m venv "$scratch_dir/venv"
"$scratch_dir/venv/bin/python" -m pip install --no-cache-dir -r rankfour-classification/requirements.txt
"$scratch_dir/venv/bin/python" -I -B rankfour-classification/computation/uniform/run.py --output "$scratch_dir/rankfour-results"
"$scratch_dir/venv/bin/python" -I -B rankfour-classification/computation/tests/test_rejection.py --results "$scratch_dir/rankfour-results/reference-results"
python3 -I -S -B d5-index/run.py --output "$scratch_dir/d5-results"
python3 -I -S -B d5-index/equality/run.py --output "$scratch_dir/d5-equality"
~~~

Keep Python assertions enabled. Either D₅ command accepts `--compiler /path/to/g++`. The rank-four runner regenerates 35 stages without stored expected outputs. It checks the uniform 25-chart cover, whole-set integral transports, selected-eight identities and common metric bounds. Its output contains validation records, source hashes and generation-plus-verification timings. Rejection tests exercise corrupt witnesses and incomplete coverage.

## Rank-four computations

All module names below are relative to `rankfour-classification/computation/`. The implementation writes `B` for the wedge pairing matrix and `q` for the quadratic value. The original stages are listed in `stages.json`.

| Mathematical check | Modules |
| --- | --- |
| Binary orbit cover, signings and exact trace bounds | `selected_eight/check_binary_quadric.py`, `selected_eight/signed_scan.py`, `selected_eight/nuclear_certificates.py`, `selected_eight/weighted_scan.py`, `selected_eight/weighted_certificates.py` |
| Selected-eight identities, reconstruction and sharp examples | `selected_eight/check_four_circuit.py`, `selected_eight/check_type7.py`, `uniform/verify_type11.py`, `selected_eight/check_type36.py`, `selected_eight/check_d4.py` |
| Six-basis charts and global exclusions | `classification/six_basis_check.py`, `uniform/global_bounds.py`, `uniform/global_equality.py` |
| Full-set coverage and integral transports | `uniform/uniform_cover.py`, `uniform/transport_cover.py`, `uniform/triangle_transport.py` |
| Metric bounds and reference tests | `uniform/certificate_core.py`, `uniform/uniform_reference.py`, `uniform/small_gaps.py` |
| Integral survivor identification and exterior algebra | `classification/config_656_a4_identification.py`, `classification/narain_transport_check.py` |

For the earlier exhaustive orbit enumeration, encode exterior coordinates (12,13,14,23,24,34) by bits 0 through 5. Sort entries and subsets lexicographically. The 282,100 star-free eight-subsets split into 36 orbits under the exterior action of GL(4,2).

| Pairing in the earlier enumeration | Surviving orbit | Representative | Diagonal of T relating its matrices Q and −TQT |
| --- | --- | --- | --- |
| First pairing, four nonzero pairings among a,b,c,d,e | 7 | (1,2,3,16,17,30,32,62) | (1,1,1,−1,−1,−1,−1,−1) |
| Second pairing, four difference relations | 11 | (1,2,3,16,17,32,34,48) | (1,1,1,−1,−1,−1,−1,−1) |
| Remaining pairing, Q₊ = XJ₀Xᵀ | 36 | (1,2,16,30,36,42,56,59) | (1,1,−1,−1,−1,−1,−1,−1) |

Of 55,552 forest-normalized signings, 5,314 pass the congruence test, 2,120 the short-relation test and 688 the inertia test. The last group splits disjointly into 644 trace exclusions with identity weights, 38 further weighted exclusions and six survivors.

The complete-set search records every retained size from ten onward. Summing the retained layers in the generated `work/run24/uniform-cover-results.json` gives the following 241,807 marked records.

| Basis index | 10 planes | 11 | 12 | 13 | 14 | 15 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 83,494 | 98,557 | 46,776 | 5,510 | 0 | 0 | 234,337 |
| 2 | 1,710 | 2,520 | 2,112 | 936 | 180 | 12 | 7,470 |

The 29,199 fixed-basis orbits at index one are transported to the large-chart representatives and to the smaller reference charts 659, 662 and 691. The small charts supply 64, 12 and 12 configurations, respectively. Further integral maps take the 64 configurations of chart 659 to twelve reference classes. At index two, block symmetries and glue-preserving exchanges transport all records to 85 representatives. The reference metric ledger contains the 384 large index-one cases and these 85 index-two cases. It has 468 exclusions and one survivor. Separate tests exclude the small-chart cases.

To inspect the integral matrix identifying the surviving configuration, open `rankfour-results/reference-results/classification/config-656-a4-identification-output.json` under the scratch directory. The field `chart_to_standard_exterior` gives the matrix U, and `triangle_assignment` lists the signed triangle rows assigned to the six basis columns of U. The ten signed minimum directions are listed in `survivor.directions` in `worked-examples.json` at the supplement root.

## D₅ determinants and equality orbits

Number the forty unoriented rows from zero by lexicographic coordinate triple (i,j,k), then by the last two entries of the row (1,s,t) on (ij,ik,jk) in the order (−,−), (−,+), (+,−), (+,+). For a prefix of length k with Gram determinant p, every completed squared determinant is at most p·3^(10−k). The maximum search can discard a prefix that cannot improve the incumbent by 16, the exterior covolume. The equality search retains every prefix that can attain 64, including those whose squared bound equals 64².

For the maximum search, initialize p=1 and g to the full Gram matrix. Subsequently g_ab is p times the inner product of the residual rows after projection off the prefix. Appending row i gives q=g_ii. Discard a dependent prefix when q=0. Otherwise replace g_ab by (qg_ab−g_ia g_ib)/p and p by q. The Schur complement identifies the entries with bordered Gram minors, so the division is exact. Cauchy–Schwarz and Hadamard bound the minors by 3¹⁰ in absolute value and the intermediate differences by 2·3²⁰, within signed 64-bit range. Separate fraction-free elimination evaluates the complete determinant on the original rows.

The maximum search visits 5,925,544 prefixes and evaluates 14,120 complete determinants. Independent cofactor expansion checks a maximizing witness. The equality search removes successive orbits of the least remaining selection under all 1,920 effective signed permutations. Reordering wedge indices contributes its sign; orient the resulting row by making its first coefficient positive. There are five orbits of size 1,920, twelve of size 960 and one of size 192. An independent anchored search finds 5,328 maximizers through one line. By transitivity and incidence counting this gives 5,328·40/10 = 21,312 selections. A separate generator-based traversal recovers the same orbit sizes.
