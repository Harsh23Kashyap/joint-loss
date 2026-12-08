# Correlated-loss robustness protocol

## Question fixed before evaluation

Can matching each atom’s loss rate conceal errors in joint loss and post-reset observables? Does a sector-aware independent surrogate reduce marginal errors without resolving the missing joint information?

The baseline is the correlated two-atom loss channel of PPVM arXiv:2610.18225v1, equations 19 and 30–35. The full 20-page paper, every figure, both appendices, relevant pinned loss/reset implementation, configuration/data/trace code, tests, complete license and usage guide were read before sealing. No local evaluation outcomes have been examined. Source repository: QuEraComputing/ppvm at 6ced520869f2c80cf9053602e39b40409d331f42. No source edits or upstream communication are part of this study.

## Authored finite cohort

Use all triples in the Cartesian grid p_LL∈{0,1/25,1/5}, p_LQ∈{0,1/50,1/10}, p_LN∈{0,1/10,1/2}. Add independent-channel calibration triples (r²,r(1−r),r), r∈{0,1/10,1/2,1}, and remove exact rational duplicates. All probabilities must satisfy p_LL≥0, p_LQ≥0, p_LL+2p_LQ≤1 and 0≤p_LN≤1.

Initial two-qutrit states: |00>, |01>, |11>, |++>, (|00>+|11>)/sqrt(2), (|01>+|10>)/sqrt(2), |+i,0>, |L,0>, |0,L>, |L,L>. Here |+>=(|0>+|1>)/sqrt(2), |+i>=(|0>+i|1>)/sqrt(2). There are no coherences between computational and loss sectors, matching the paper’s modeling assumption. Include 1, 2 and 4 repeated loss events. Cross these with three reset schedules: none, after every event, and after the final event only. Duplicate operation sequences at depth 1 are retained as separately labeled schedule contexts, not independent samples.

Freeze rational inputs, operation lists, ordering, source identity and protocol hash before the scorer or native adapter executes. No seed is used. This is an exhaustive authored finite domain; it is not a workload frequency estimate or a hardware-calibrated dataset.

## Compared channels

1. **Correlated reference:** two-qutrit Kraus channel from Appendix A, 13 Kraus operators, applied forward to the 9×9 density matrix. p_LQ is per named single-loss event; the total exactly-one-loss rate is 2p_LQ. Reset maps lost population to |0> while preserving the computational block.
2. **Uniform independent control:** the tensor product of single-qutrit symmetric loss channels at rate r=p_LL+p_LQ. This matches each atom’s one-event marginal loss when both atoms are initially present, but uses that rate even if one partner is already lost.
3. **Sector-aware independent surrogate (robustness extension):** project onto the four pre-event presence sectors. In the both-present sector use independent loss at r=p_LL+p_LQ; in either one-present sector use the source p_LN for the survivor; both-lost stays lost. Then sum sector outputs. This preserves the source assumption of no coherence across loss sectors. It is an authored surrogate for this experiment, not an upstream feature or a proposed new quantum algorithm.

All methods use identical initial states, event counts and reset schedules. The sector-aware surrogate receives the same source parameters, not fitted outcomes. It can correct partner-context errors but does not contain the source’s both-present loss correlation. No approximation is used within the correlated reference calculation itself.

## Endpoints and interpretation

Save every stage before and after resets, all nine state populations, four presence-sector probabilities, both per-atom loss probabilities, and all 25 expectation values in the {I,X,Y,Z,L}⊗2 operator basis. The paper’s I=diag(1,1,0); the full qutrit identity is I+L. Keep this distinction visible. Include unconditional pre-reset joint loss and the final reset-sensitive ZZ/XX expectations. Max absolute errors across stages and the 25 observables are the primary accuracy endpoints for each surrogate versus the correlated reference. Report lower/tie/higher paired counts with absolute tolerance 1e−11, exact denominators, and retained counterexamples. No wall-clock speedup hypothesis is tested.

A positive marginal result requires a smaller worst marginal error for sector-aware than uniform independent. A residual joint or observable error despite matching marginals demonstrates that marginal calibration does not identify the correlated channel. A higher surrogate error is a valid negative finding and must remain in results. Do not infer any natural prevalence or real-device fidelity from counts. Report no confidence interval for this deterministic finite domain.

## Independent and native validation

- Implement the correlated reference using dense NumPy Kraus matrix multiplication, preserving complex coherences within computational sectors.
- Independently reconstruct channels with rational block/partial-trace updates and rational complex arithmetic; compare every retained population, observable and endpoint, without importing scorer helpers.
- Execute the actual pinned PPVM PauliSum loss/reset API through an original Rust adapter, applying operations in reverse Heisenberg order and disabling truncation. Compare all 25 reference observables for every case to the dense forward calculation. This validates the bounded loss/reset subsystem, not PPVM’s VM, tableau backend, large circuits or benchmarks.
- Check trace preservation, Hermiticity, nonnegative populations and unit total presence probability, plus independent-family agreement. Include zero/full loss, one-partner-lost, Bell-state reset, invalid parameters and planted output corruptions. Use separate hand cases; do not select the cohort based on them.
- Preserve first failures, commands, environment, source hashes and raw outputs. Reproduce saved calculations with a clean bounded rerun without replacing original outputs. Floating-point same-environment byte replay and cross-environment numerical agreement are distinct.

Stop after all sealed cases and planned validation. Any amendment after observing outcomes must be retained and labeled; no tuning on evaluation cases. Website case selection is post-hoc navigation, not a new primary endpoint.

## Limits

Two qutrits, authored states, loss and reset only. No simulated processor, adaptive decoding, real atom hardware, gate-dependent calibration, leakage or coherence between loss sectors. The marginal-matched surrogate is deliberately a reduced noise model. Native PPVM execution is scoped to loss/reset APIs at the pinned commit, not a full reproduction of the paper. Source-reported 1,435-qubit or GPU timings are not local results. Contact availability during Fall 2026 leave remains unconfirmed; no outreach is authorized.
