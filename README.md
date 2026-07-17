# Energy-Aware UL Cell-Free Massive MIMO over O-RAN (split 7.2)

MATLAB simulator for an uplink cell-free massive MIMO system mapped onto
the O-RAN architecture with an intra-PHY split-7.2 fronthaul. For each
spectral efficiency target, the simulator jointly optimises:

- the **O-RU activation and (UE, O-RU) association** (binary cluster
  mask) under a per-DU fronthaul activation cap, and
- the **per-UE transmit power** that meets the SINR target with minimum
  energy.

The objective is an end-to-end power surrogate built on a
**node-attributed power model** (all values in Watts): low-PHY
(filtering + FFT) is executed and charged at the O-RUs, while high-PHY
(channel estimation, per-O-RU LP-MMSE combining, LSFD) is charged to a
pool of cloud GPPs whose cardinality is dimensioned as
`ceil(cloud GOPS / per-GPP capacity)`. Static radio-site, ONU, OLT and
infrastructure power complete the model (see `paperParams.m` /
`computePowerModel.m`; coefficients follow Demir et al.,
arXiv:2301.06166, Table I, and the references therein).

A per-UE cardinality cut is added when the SINR linear system is
infeasible at the current cluster sizes, so the MILP is incrementally
tightened until either a feasible power allocation is found or the
maximum cut budget is exhausted.

The proposed scheme also includes a **Stage-3 repair fallback**: if the
capped cut loop cannot reach feasibility, the ILP is re-solved once with
the per-DU cap relaxed (cuts kept), the cap is re-imposed post-hoc, and
power feasibility is re-checked — so the proposed scheme is never worse
than a transport-agnostic clip.

Three baselines are included for comparison (`runBaselines.m`, `mode`
argument):

- **`'greedy'`** — fronthaul-aware greedy top-M: each UE takes its M
  strongest O-RUs respecting the per-DU cap greedily, without ILP or cuts;
- **`'greedyPrune'`** — the greedy baseline followed by the *same*
  energy-descent prune as the proposed scheme; it isolates the prune's
  energy contribution from that of the ILP/directed cuts;
- **`'noFH'`** — radio-centric naive baseline: each UE takes its M
  strongest O-RUs *ignoring* the cap, which is then repaired post-hoc
  (per-DU, keep the highest-utility O-RUs), quantifying the price of
  transport-unaware clustering.

Baselines are only informative where the per-DU cap actually binds
(densified, heavily loaded `L=36, K=16`); at `L=16, Wmax=7` the cap is
structurally slack (`L/W=4 <= 7`) and all schemes coincide.

## Requirements

- MATLAB R2021a or newer.
- **Optimization Toolbox** (for `intlinprog`).
- ~2-4 GB of RAM per (setup, SE) run; bigger topologies need more.

## Running / reproducing the paper

From the repo root in MATLAB:

```matlab
runSims
```

`runSims.m` is the top-level entry point and contains the **full
simulation matrix of the paper** in five independent blocks:

1. main configurations (`L ∈ {16,36}`, `K ∈ {4,8,12,16}`, `Wmax = 7`);
2. `Wmax` sweep 2..9 for the densified, heavily loaded `(L,K) = (36,16)`;
3. baselines (greedy / pruned greedy / radio-centric) where the cap binds;
4. densification exploration (`L=36, Wmax=8`; `L=48, Wmax=7`);
5. optimality-gap certification on a small instance (`L=8, K=4, Wmax=1`):
   `bruteForceGap.m` enumerates all cap-feasible associations, sorts them
   by ascending power (which depends only on the activation and link
   counts) and Stage-2-tests only the candidates cheaper than the
   proposed solution — the first feasible one is the global optimum.

Runs are resumable: existing `(setup, SE)` result files are skipped, so
blocks can be interrupted and re-launched freely. Signatures:

```matlab
runULCellFreeSINRaware(RUDURatio, nbUEs, Wmax [, nbSetups, nbRealizations])
runBaselines(RUDURatio, nbUEs, Wmax, mode [, nbSetups, nbRealizations])
```

For a quick sanity run, pass small Monte-Carlo dimensions, e.g.
`runULCellFreeSINRaware(9, 16, 7, 10, 10)`.

Each `(setup, SE)` result is persisted to disk under
`Results_k<K>_l<L>_Wmax<W>[_greedy|_noFH|_greedyPrune]/CF_ORAN_split72_setup<XX>_SE<Y>.mat`.

After all runs complete, regenerate every paper figure (PDFs in `Figs/`)
and the feasibility-vs-`Wmax` table (CSV) with:

```matlab
plotPaperResults
```

## Repository structure

```
.
├── runSims.m                       Entry point (full paper run matrix)
├── runULCellFreeSINRaware.m        Main loop (two-stage + repair fallback)
├── runBaselines.m                  Greedy / radio-centric baselines
├── bruteForceGap.m                 Optimality-gap certification (L=8, K=4)
├── paperParams.m                   Central OFDM/GOPS/power constants (W)
├── computePowerModel.m             Node-attributed end-to-end power model
├── plotPaperResults.m              Results aggregation + paper figures
├── buildBaseMILP.m                 Base MILP constraints
├── generateChannels.m              Rayleigh + MMSE channel estimation
├── generateRUDUPositions.m         RU/DU planar deployment
├── localScatteringR.m              Local-scattering correlation matrix
├── spectralCoefficients.m          UL statistical coefficients (m_kj, n_k, F_k)
├── spectralEfficiencies.m          Per-UE UL SE under LSFD
├── dB2Pow.m                        dB -> linear power helper
├── objectiveSumBeta.m              Sum-of-beta cost vector
├── plotRateSurfaces3D.m            Cell-free vs cellular 3D rate surfaces
│
├── Grids/                          Reusable random-topology fixtures
├── LICENSE                         GPLv3 (see "License" below)
└── README.md
```

The `Results_*/` and `Figs/` directories are produced by simulation runs
and are intentionally gitignored.

## Citing

If you use this code in academic work, please cite the corresponding
publication and the underlying massive-MIMO methodology textbook:

```
Marco Silva, José Santos, Marilia Curado, Chan-Tong Lam, and
  Benjamin K. Ng. *SCENE: Serving cluster formation in cell-free
  dynamic environments.* Internet of Things, 36:101873, 2026.
  ISSN 2542-6605.
  [DOI: 10.1016/j.iot.2026.101873](https://doi.org/10.1016/j.iot.2026.101873)
```

The `localScatteringR` routine is taken (with its original docstring
and attribution) from the companion code of that book, distributed
under GPLv2.

## Related publications

This simulator has supported, and continues to support, the following
publications and supervision activities.

### Journal papers

For the journal publications, contributions as main author included the
conception of the research ideas, analysis of the state of the art,
methodological design, experimental evaluation, and manuscript
preparation.

- Marco Silva, José Santos, and Marilia Curado. *The path towards
  virtualized wireless communications: A survey and research
  challenges.* Journal of Network and Systems Management, 32(1):12,
  Nov 2023. ISSN 1573-7705.
  [DOI: 10.1007/s10922-023-09788-3](https://doi.org/10.1007/s10922-023-09788-3)
- Marco Silva, José Santos, and Marilia Curado. *Dynamic resource
  allocation for cell-free massive MIMO networks with critical services
  support.* IEEE Internet of Things Journal, 12(15):32072–32085, 2025.
  [DOI: 10.1109/JIOT.2025.3575519](https://doi.org/10.1109/JIOT.2025.3575519)
- Marco Silva, José Santos, Marilia Curado, Chan-Tong Lam, and
  Benjamin K. Ng. *SCENE: Serving cluster formation in cell-free
  dynamic environments.* Internet of Things, 36:101873, 2026.
  ISSN 2542-6605.
  [DOI: 10.1016/j.iot.2026.101873](https://doi.org/10.1016/j.iot.2026.101873)
- Marco Silva, José Santos, and Marilia Curado. *Fronthaul- and
  Compute-Aware Orchestration for Cell-Free Massive MIMO in O-RAN.*
  Under submission, 2026.

### Conference papers

For the conference publications, in addition to the conception and
positioning of the research contributions, the work involved the
implementation of experimental prototypes, data collection, and result
analysis.

- Marco Silva, João Pedro Fonseca, David Perez Abreu, Paulo Martins,
  Paulo Duarte, Raul Barbosa, Bruno Mendes, João Silva, Adriano Goes,
  Marco Araújo, Bruno Sousa, Marilia Curado, and José Santos. *O-RAN
  and RIC compliant solutions for next generation networks.* In IEEE
  INFOCOM 2023 - IEEE Conference on Computer Communications Workshops,
  pages 1–7, 2023.
  [DOI: 10.1109/INFOCOMWKSHPS57453.2023.10225994](https://doi.org/10.1109/INFOCOMWKSHPS57453.2023.10225994)

### Co-advised MSc thesis

Supervision activities involved the definition of the research scope,
guidance on system design and experimental methodology, and support in
the analysis and interpretation of the obtained results.

- *Mosaic5G Implementation for O-RAN Supported Cell-Free
  Architectures.* Master's thesis at the Department of Informatics
  Engineering (DEI), University of Coimbra, conducted by Francisco
  Gouveia under the supervision of Prof. Marco Silva and
  Prof. Dr. David Abreu.

### Cooperation papers

Collaborative works that emerged from joint research activities carried
out in parallel with the core thesis development, contributing to
hands-on platform experimentation and platform-level integration.

- Noé Godinho, Paulo Duarte, Paulo Martins, David Abreu, Raul Barbosa,
  Bruno Mendes, João Fonseca, Marco Silva, Marco Araújo, João Silva,
  Karima Velasquez, Bruno Sousa, Marilia Curado, and Adriano Goes.
  *Oreos: Demonstrating E2E orchestration in 5G networks with
  open-source components.* In IEEE INFOCOM 2023 - IEEE Conference on
  Computer Communications Workshops, pages 1–2, 2023.
  [DOI: 10.1109/INFOCOMWKSHPS57453.2023.10226044](https://doi.org/10.1109/INFOCOMWKSHPS57453.2023.10226044)
- Francisco Gouveia, Marco Silva, and David Abreu. *Unlocking E2E
  Cell-Free Emulation: A Practical Mosaic5G Testbed for O-RAN.*
  IEEE/IFIP Network Operations and Management Symposium (NOMS), 2026.
  Accepted for publication (camera-ready phase).

### Invited workshop talk

The invited talk addressed recent advances in programmable radio access
networks, with emphasis on O-RAN-enabled architectures, service-aware
orchestration, and experimental insights towards Beyond-5G and 6G
systems.

- *Emerging Architectures for Next-Generation Networks and Services.*
  Workshop 5G: Innovation, Implementation and Use Cases, October 30,
  2025, Escola Superior de Tecnologia e Gestão de Viseu.

## Authors

Marco Silva (CISUC, University of Coimbra)

## License

This project is released under the **GNU General Public License v3.0**.
See the [LICENSE](LICENSE) file for the full text. The choice of GPLv3
is dictated by the GPLv2 license of `localScatteringR.m` from the
Massive MIMO Networks book; GPLv3 is upward-compatible with GPLv2.
