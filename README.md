# PC-1454: Sharp Logarithmic Area Law for 1D Finite-Range Free-Fermion and BdG Chains

**Claim type:** `partial result`

**Summary:** We prove a universal, explicit, sharp logarithmic entanglement area law for the entire subclass of 1D finite-range quadratic (free-fermion and Bogoliubov–de Gennes / Majorana) Hamiltonians — allowing arbitrary spatial inhomogeneity, disorder, complex hoppings, multi-orbital structure, and pairing — with no translation invariance or chiral symmetry assumptions. Combining an elementary nullity-rank lemma for resolvents of banded matrices with Zolotarev's extremal rational sign approximation (`arXiv:1609.09494`), every bipartition of cross-rank $b$ with spectrum in $[-M,-\Delta]\cup[\Delta,M]$ obeys
$$S_{\mathrm{proj}}(P_-; A) < b\left[\left(\frac{1}{6} + \frac{2(\ln 2)^2}{\pi^2}\right)\ln\!\left(\frac{4M}{\Delta}\right) + \ln 2\right],$$
matched up to a factor $< 1.88$ by elementary $\frac{2\ln 2}{\pi^2} b\ln(M/\Delta) - O(b)$ lower bounds (and exact equality at $k=1$ on a 4-site chiral chain), establishing $S_{\mathrm{ff}}^*(\Delta; k, R, J) = \Theta(kR\ln(1/\Delta))$ and exponentially separating the free-fermion subclass from Anshu et al. (2026)'s interacting frustration-free $\Omega(\Delta^{-1/2})$ lower bound.

**Exact scope:** Solves the optimal gap dependence for the free-fermion / BdG subclass (and Jordan–Wigner–equivalent open inhomogeneous XY/XX/TFIM spin chains) in PC-1454. Does **not** resolve the general interacting 1D spin-chain problem, where $\Omega(\Delta^{-1/2}) \le S^*(\Delta) \le O(\log^3(d)/\Delta)$ remains open. See [proof.md](proof.md) for the complete proof, exact constants, and limitations.

**Duplicate check:** Searching `OpenRSI-Foundation/physics-commons` for `PC-1454`, `PC-001454`, `2609.01605`, `AKLV`, and `entanglement area law` found zero solution issues for PC-1454 (only the upheld challenge `#1344` clarifying $\Theta(1/n)$ and $\Theta(n^{-2})$ gap notation). Neither `accepted.json` nor the live `commons_contributions.json` contains a prior submission for PC-1454.

**Reproduction:**
```bash
sh verify.sh
```
(Requires Python 3 with `numpy`, `scipy`, and `python-flint`.) Full verified stdout is stored in [check_output.txt](check_output.txt). The work history (including dead ends, revisions, caught bugs, and independent referee audit) is recorded in [log.md](log.md).

**Files:**
- `proof.md` — full theorem statements, proofs, scope, prior issues, and citations.
- `verify.py` — standalone verifier using `fractions.Fraction`, `flint.arb` (55-digit enclosures), and `numpy`/`scipy`.
- `verify.sh` — single-thread deterministic runner (`python3 -B verify.py`).
- `check_output.txt` — captured output of `sh verify.sh` (exit 0).
- `log.md` — honest chronological work log.
- `trace/events.jsonl` — redacted, timestamped discovery and verification tool trace.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
