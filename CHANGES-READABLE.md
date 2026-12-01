# Readable revision record

The overview and results table lead with the distinction between local and global stability. The headline statements stay in the main text. Appendix A gives the setting, normalization, domain and compactness; Appendix B contains the supporting statements, proofs and infinite-tail certificate estimates; Appendix C contains the exact rational cutoff limits. The byline uses `davisrens@gmail.com`; the affiliation is unchanged, with a submission-confirmation comment in the source.

## Figures and sources

| Figure | Sources and scope |
| :-- | :-- |
| `figures/readable-schematic.{pdf,png}` | Mirror-sector theorem and certified unrestricted example in the report. Schematic, not a phase diagram. |
| `figures/readable-evidence.{pdf,png}` | `certificates/certify_deeper.json`: three certified upper bounds on the energy, rounded upward to four decimals. No interpolation or measurements. |
| `figures/certified-intervals.pdf` | Existing certified grid, byte-identical to `origin/main`: `07a92d4a4255d548ede166837e99048c42c6daf6e6d81ebeafb938906c32ba41`. |

`figures/generate_readable_figures.py` produces the first two figures in both formats. The existing interval map, certificate data and replay pins are unchanged.

## Statement corrections

Only **Last-boundary discontinuity** changes. The proof uses continuity of finite-support energies and joint lower semicontinuity at the boundary, for which it holds the Matsubara-index cutoff fixed. It also invokes the separation lemma, which requires a single strictly positive gap over the entire interval. Neither a semidefinite lower bound nor a crossing of an absolute frequency cutoff supplies the same argument. The certified example meets both conditions; its bounds are unchanged.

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

## Build and checks

The manuscript grew from 14 to 16 pages. The tracked `paper/main.pdf` is 202170 bytes, SHA-256 `25a8e1b82f5bea57ed7373af4d099837a996bcac25ed54c326f7daa67f85eb85`. It was built from a clean Git archive with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795046400`. All 16 rendered pages were inspected. Certificate computations and Lean were not rerun; the plots use existing certified data. See [BUILD.md](BUILD.md) for the clean-archive recipe.
