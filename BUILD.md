# Build the manuscript

Build with Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795046400` (19 November 2026, 00:00 UTC). The three vector figures are checked in. No certificate replay or Python package is needed to compile the paper.

The tracked `paper/main.pdf` is 16 pages, 202170 bytes, SHA-256 `25a8e1b82f5bea57ed7373af4d099837a996bcac25ed54c326f7daa67f85eb85`.

From a Git and Tectonic shell at the repository root, using empty archive and output directories:

```sh
set -eu
export SOURCE_DATE_EPOCH=1795046400
mkdir -p _readable/archive _readable/archive-build
git archive --format=tar --output=_readable/source.tar HEAD
tar -xf _readable/source.tar -C _readable/archive
(
  cd _readable/archive
  sha256sum -c MANIFEST.sha256
  cd paper
  tectonic -X compile main.tex --keep-logs --outdir ../../archive-build
)
cmp _readable/archive/paper/main.pdf _readable/archive-build/main.pdf
sha256sum _readable/archive-build/main.pdf
```

On Windows use the native Git for Windows `sha256sum.exe` to check the manifest if the shell's checksum wrapper mishandles CRLF files. The Tectonic executable can be substituted for `tectonic` by its absolute path. `MANIFEST.sha256` covers every tracked file except itself. `certificates/SHA256SUMS.txt` remains the separate replay pin set.

The figure generator uses the checked-in proof statements and witness bounds. To regenerate only the two reader-facing figures, run `python figures/generate_readable_figures.py` with Matplotlib 3.11.2, `MPLBACKEND=Agg` and the same epoch. See [README.md](README.md) for the separate certificate replay and interval-map commands.
