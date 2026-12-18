# Contributing

Thanks for your interest. This repository is a reproducibility-oriented research
artifact. Contributions are welcome, in particular:

- **Corrections.** If any identity, number, or claim in the paper or the
  verification suite disagrees with the archived research log
  (`docs/source/Attacco-ECDLP-Subesponenziale.pdf`) or with a re-run of the
  tests, please open an issue with the exact claim, the expected value, and the
  observed value.
- **Reproduction reports.** If you can (or cannot) reproduce the recorded
  outputs on your platform, an issue with `python -m pytest -q` output and
  `python -m ecdlp_lab.report` output is very useful.
- **Formalization.** The `formal/` Lean package is intentionally small. Extending
  it to further identities from the suite is welcome; no `sorry`, no new axioms.
- **Documentation.** Clarifications of the mathematics in the paper are welcome,
  provided they stay faithful to the source log's claims and its stated
  evidence level (exact / numerical / quoted third-party).

## Development workflow

1. Fork and create a topic branch.
2. Run the verification suite before and after your change:

   ```bash
   make reproduce        # venv + pytest + report
   make paper            # if you touch paper/
   make lean             # if you touch formal/
   ```

3. Keep changes minimal and focused; do not "improve" the mathematics of the
   recorded algorithms without an accompanying note explaining why the recorded
   value remains reproduced or changes.
4. Do not commit generated artifacts other than `paper/main.pdf` and
   `results/report.txt`.
5. Open a pull request describing the change and the commands you ran.

## Scope and integrity rules

- This repository documents (in)feasibility analysis. Nothing here is, or should
  be presented as, a practical attack on any deployed curve.
- The paper must never overstate the evidence: exact identities, numerical
  findings, and quoted third-party results (Zhang, Chai-Fan, Sanso/EF, Kiltz)
  are kept clearly distinguished, exactly as in the source log.

## License

By contributing, you agree that your contributions are licensed under the MIT
License for code (see `LICENSE`) and CC BY 4.0 for the paper text
(see `paper/LICENSE`), as applicable.
