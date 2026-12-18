# PC-47: Explicit Inner-Horizon Curvature Instability of Regular Black Holes in Quasi-Topological Gravity

Complete negative resolution of **PC-47** (*Stability of regular black holes formed by collapse in quasi-topological gravity*) via an explicit coupled smooth two-stream null-dust instability.

## Main Result (`PROOF.md`)

In the spherical sector of both the $D \ge 5$ infinite-tower quasi-topological gravities (Bueno et al. `arXiv:2412.02742`, `arXiv:2412.02740`, `arXiv:2505.09680`) and the four-dimensional non-polynomial quasi-topological gravities (in their defining regular spherical limit, `arXiv:2509.19016v2`), arbitrarily small smooth positive counterstreaming null-dust perturbations of collapsing bouncing thin shells and dust stars develop **unbounded Kretschmann scalar curvature** at regular interior points approaching the limiting inner horizon:

1. **Regular Double-Null Evolution with Backreaction (§§1–3):** Formulates the coupled two-stream field equations without dividing by the horizon function $F$ (nor by singular rational denominators in 4D), proves exact propagation of both characteristic constraints, and establishes local smooth existence, uniqueness, and continuation on compact characteristic rectangles.
2. **Arbitrarily Small Collapse Perturbations (§4):** Matches explicit bouncing timelike-shell and dust-star collapse backgrounds across a smooth vacuum collar to arbitrarily small smooth compactly supported outgoing and power-law ingoing fluxes (both on a fixed collapse slice and from an initially untrapped slice subsequently captured by accretion).
3. **Unbounded Curvature at Bounded Mass (§§5–6):** Following the leading edge of a fixed outgoing pulse at first level $g(u_V) = e^{-3\kappa V/2}$ (where $\kappa > 0$ is the final simple inner surface gravity), the integrated perturbation remains uniformly small on the shrinking characteristic rectangle while the Kretschmann scalar satisfies
   $$R_{abcd}R^{abcd}(P_V) \ge c\,j(V)\,e^{\kappa V/4} \to +\infty$$
   for any integrable positive power-law ingoing tail $j(V)$, with $r(P_V) \to r_- > 0$ and $m(P_V) \to M_f > 0$ bounded. The leading ray has finite future affine length and vanishing transverse affine distance to $P_V$, ruling out any regular continuation with bounded curvature.

**Explicit scope & priority note:** This resolves the explicit-instability alternative of PC-47 without requiring singular null-shell products or a nonspherical well-posedness theorem; it treats the exact resummed classical spherical equations (and the published regular spherical limit in 4D) without claiming generic nonspherical blow-up or behavior below an external microscopic cutoff. Note that Borissova (`arXiv:2611.04618v1` §IV) and Borissova–Magueijo (`arXiv:2612.21160v1` §§II.2, III.2) cite a forthcoming four-author work (`26XX.YYYY`) on continuous crossflow that had not appeared publicly as of 18 December 2026.

## Contents

- `PROOF.md`: Complete, self-contained proof.
- `PC0047.lean`: Lean 4.35.0 / Mathlib v4.35.0 companion formalizing 7 core lemmas (constraint cancellations, $vv$-Hessian identity, scalar lower bound, exponent margin, pointwise amplification, and filter-limit divergence) with `-DwarningAsError=true`, zero `sorry`, and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- `verify_pc0047.py`: Standard-library offline verifier checking 10 symbolic identities, 80 direct tensor contractions, 39 horizon cases, 1,105 shell cases ($D=4..16$), 18 scale cases, vacuum/single-stream controls, and 7 negative controls.
- `outputs/verification_output.txt`: Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md`: Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt`: File integrity manifest.

## Reproducibility

```sh
sh check_lean.sh
python3 -I -B verify_pc0047.py
shasum -a 256 -c SHA256SUMS.txt
```
