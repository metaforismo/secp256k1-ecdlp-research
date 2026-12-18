# Paper build

LaTeX research note: *Bit-Verified Identities on secp256k1 --- Theorems A--K, an
Eight-Avenue Falsification Ledger, and the 11.33 bits/dim Proxy-Tax Threshold*.

`main.tex` is the entry point; it `\input`s `sections/00`--`09` and uses
`refs.bib` for the bibliography.

## Build

Requires [Tectonic](https://tectonic-typesetting.github.io/) (only).

```
tectonic main.tex
```

or

```
make
```

This produces `main.pdf`. Tectonic fetches the needed TeX packages and runs the
bibliography passes automatically, so no separate BibTeX step is required.

## Clean

```
make clean
```

removes `main.pdf` and the auxiliary files (including the `.tectonic` cache).

## Notes

- Theorem environments are named after the research-log labels
  (`thmF`, `thmG`, `thmH`, `thmI`, `thmJ`, `thmK`, `corGG`, `obs`, `remarkx`)
  and are defined in `main.tex`.
- The paper is a faithful consolidation of the December 2026 research log archived
  at `../docs/source/Attacco-ECDLP-Subesponenziale.pdf`; third-party results are
  quoted as reported and are not verified here.
