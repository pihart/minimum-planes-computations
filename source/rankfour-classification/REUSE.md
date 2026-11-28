# Provenance and reuse status

## Research implementation and mathematical sources

The Python programs are the research implementation accompanying this proof.
This curated edition reorganizes the accepted source-generation pipeline,
extracts two small algebraic identity checks into named Python modules, and
provides a portable runner and rejection tests. It retains the enumeration and
exact acceptance mathematics. No historical classification table is imported
as input. Earlier releases recorded expected results produced by this implementation.
This source-only edition omits them and never reads them during reproduction.
The uniform-proof extension regenerates a larger cover, checks integral
transports to proposed metric references, and accepts the references through
one exact lower-certificate rule. The original source generator remains as a
proposal mechanism; its conditional coverage argument is not reused.

The paper attributes the general Rankin bound and local-maximality criterion
and distinguishes them from the finite computations and reconstruction proofs.
Mathematical citation is not a software license grant. No third-party research
paper text, third-party solver source, or third-party dataset is vendored here.
The dependency libraries below are installed separately.

## Installed dependencies

The pinned dependencies are in `requirements.txt`. Their upstream notices and
licenses remain with their installed distributions; consult those actual
notices for the version used, including licenses of bundled components.

| Dependency | License metadata inspected for the pinned distribution | Upstream |
|---|---|---|
| Python 3.14.2 | Python Software Foundation license and associated notices; interpreter installed separately | https://www.python.org/ |
| NumPy 2.5.5 | `BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0` license expression | https://numpy.org/ |
| SciPy 1.18.1 | BSD-style redistribution license, plus bundled-component notices in the installed distribution | https://scipy.org/ |
| SymPy 1.14.0 | BSD metadata; consult the distribution's LICENSE and notices | https://www.sympy.org/ |
| mpmath 1.3.0 | BSD metadata; consult the distribution's LICENSE and notices | https://mpmath.org/ |

No dependency's license is asserted to license this project's original source.
If later packaging vendors dependencies, binaries, or other authors' code,
that change requires a new component-level provenance and notice review.
