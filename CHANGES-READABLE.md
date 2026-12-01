# Readable revision record

The overview and results table lead with the distinction between local and global stability. The headline statements stay in the main text. Appendix A gives the setting, normalization, domain and compactness; Appendix B contains the supporting statements, proofs and infinite-tail certificate estimates; Appendix C contains the exact rational cutoff limits. The byline uses `davisrens@gmail.com`; the affiliation is unchanged, with a submission-confirmation comment in the source.

## Review fixes

1. The Overview and Table 1 identify $T_*$ as the supremum of temperatures in $[T_1,T_2]$ with negative infimum over $\mathcal A_Z$. $T_*$ is not in that set; the text does not infer a full interval of negativity to its left.
2. The Overview explains the fold. Table 1 identifies the finite-support witness $S_0$, the identity $I$, and the spin difference norm. The threshold discussion identifies the Einstein kernel coefficient $K_k$ before using its sum.
3. Figure 1 credits the theorem and counterexample in `paper/main.tex` and the drawing script. The certified interval map is unchanged.
4. The Introduction identifies the zero-Coulomb companion as a preprint (DOI `10.5281/zenodo.24326099`); the certificate discussion counts 64 sites per folded half, or 128 on the full chain.
5. The README states the high-temperature hypothesis for both forms and every $T\ge T_2$. The erratum specifies the fixed index cutoff and single strictly positive gap.
6. BUILD distinguishes the historical replay pins from the manifest that verifies HEAD. No historical pin was changed.

## Figures and sources

| Figure | Sources and scope |
| :-- | :-- |
| `figures/readable-schematic.{pdf,png}` | Mirror-sector theorem and certified unrestricted example in `paper/main.tex`. Schematic, not a phase diagram. |
| `figures/readable-evidence.{pdf,png}` | `certificates/certify_deeper.json`: three certified upper bounds on the energy, rounded upward to four decimals. No interpolation or measurements. |
| `figures/certified-intervals.pdf` | Existing certified grid, byte-identical to `origin/main`: `07a92d4a4255d548ede166837e99048c42c6daf6e6d81ebeafb938906c32ba41`. |

`figures/generate_readable_figures.py` produces the first two figures in both formats. The existing interval map, certificate data and replay pins are unchanged.

## Statement corrections

Relative to the author source, only **Last-boundary discontinuity** changes. The proof uses continuity of finite-support energies and joint lower semicontinuity at the boundary, for which it holds the Matsubara-index cutoff fixed. It also invokes the separation lemma, which requires a single strictly positive gap over the entire interval. Neither a semidefinite lower bound nor a crossing of an absolute frequency cutoff supplies the same argument. The certified example meets both conditions; its bounds are unchanged. The six review fixes do not alter any theorem-like statement.

Old opening, verbatim:

```tex
Suppose $0<T_1<T_2$, a finite-support witness has $E_{T_1}(S_0)<0$, $2Q_u(T)\ge\kappa I$ throughout $[T_1,T_2]$, and $Q_u,G$ are PSD for every $T\ge T_2$. Set
```

New opening, verbatim:

```tex
For a fixed Matsubara-index cutoff $N_c$, suppose $0<T_1<T_2$, a finite-support witness has $E_{T_1}(S_0)<0$, $2Q_u(T)\ge\kappa I$ throughout $[T_1,T_2]$ for some $\kappa>0$, and $Q_u,G$ are PSD for every $T\ge T_2$. Set
```

No other theorem-like statement changes. The sufficient-interval proof now makes its right-continuity step explicit: with the strict frequency cutoff, the integer window at the crossing agrees with the window immediately to its right. No additional hypothesis is needed for that corollary. The odd-sector and energy-decomposition statements use the original positive kernel and weighted domain; the mirror and full-class statements retain their respective PSD conditions. The separation lemma already stated the positive-gap requirement.

## Verbatim check

The software supplement's `origin/main` (`e9f144b4877c2215d3df3cb532ac62f498752370`) has no manuscript source or manuscript PDF. The baseline is the corresponding author source from `C:/dev/wt/sci-mustar/science/papers/mustar-finite-window/main.tex`, SHA-256 `08098ab80e320a19a744165bd7610d34785ed8664559cb16c06649e5163ade7e`. Its build report records 14 pages. The following compares statement bytes directly, stricter than a whitespace-normalized diff, except for the recorded opening. It also compares the complete disclosure and declarations block.

```sh
baseline=C:/dev/wt/sci-mustar/science/papers/mustar-finite-window/main.tex
python - "$baseline" paper/main.tex CHANGES-READABLE.md <<'PY'
from collections import Counter
from pathlib import Path
import re
import sys

base, revised, record = (Path(name).read_bytes() for name in sys.argv[1:])
old, new = re.findall(rb'```tex\r?\n([^\r\n]+)\r?\n```', record)
assert base.count(old) == revised.count(new) == 1
assert old not in revised and new not in base
pattern = rb'\\begin\{(theorem|lemma|proposition|corollary|conjecture)\}(.*?)\\end\{\1\}'
statements = lambda source: Counter(re.findall(pattern, source, re.S))
assert statements(base.replace(old, new, 1)) == statements(revised)
print('7 baseline statements, 7 revised; 6 byte-identical, 1 documented correction; no other differences')
start = rb'\section{Disclosure}'
end = rb"The author's contribution and substantive AI use are stated in Section~\ref{sec:llm}."
block = lambda source: source.split(start, 1)[1].split(end, 1)[0]
assert end in base and end in revised and block(base) == block(revised)
print('Disclosure and declarations byte-identical')
PY
```

Output:

```text
7 baseline statements, 7 revised; 6 byte-identical, 1 documented correction; no other differences
Disclosure and declarations byte-identical
```

All seven theorem-like environments match the reviewed revision (`98cce78`) byte-for-byte. The README's AI-use text also matches `origin/main` byte-for-byte.

## Build and checks

The author baseline was 14 pages; the reviewed and final revisions are both 16 pages. The tracked `paper/main.pdf` is 204674 bytes, SHA-256 `476e650ed17f43b03a257f4a71ac3b61a53f2227418d542286452acbf7af5530`. The build used Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795046400`. All 16 pages were rendered at 2× and inspected. Certificate replay, the independent numerical verifier, and Lean were not rerun; the plots use existing certified data. See [BUILD.md](BUILD.md) for the clean-archive recipe and byte comparison.
