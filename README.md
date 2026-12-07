# Optimal Gain Scheduling for Interconnected Dynamic Systems with Switching Costs

[한국어 README](README.ko.md) · [Course research report (Korean PDF)](paper/research_report_ko_public.pdf)

**Junhee Kim | Mechanical Engineering, Sungkyunkwan University (SKKU) | December 2026**

Individual AI-assisted research project submitted as the final assignment (research paper, Option B) for the AI-based Engineering Research Methodology course. The research question originated from the author's interest in the cost of changing controller gains and interactions between physical plants. AI supported the mathematical model, experiment design, implementation, analysis and documentation; see Appendix A of the submitted report for the original disclosure.

## Research question

When local PD gains can be changed at discrete times, how do switching penalties and physical coupling affect the optimal finite-horizon schedule? Does minimizing a composite objective improve every individual KPI?

## Model and experiment

Two mass–spring–damper plants are connected by a spring and damper. Each controller uses only its own position and velocity: $u_i=-K_{p,i}q_i-K_{d,i}v_i$. The centralized offline scheduler selects a pair of gains every second; the local feedback structure is unchanged.

$$J(s;\alpha,\lambda)=\Delta t\sum_k(x_k^TQx_k+u_k^TRu_k)+x_T^TQ_fx_T+\lambda N_{sw}(s).$$

| Setting | Value |
|---|---|
| Horizon / integration interval | 5 s / 0.025 s |
| Gain candidates (Kp, Kd) | (1, 0.8), (5, 2), (14, 4) |
| Candidate schedules | 9^5 = 59,049 per condition |
| Coupling | α = 0, 0.25, 0.5, 1, 2, 4; kc = 2α, cc = 0.5α |
| Switching penalty | λ = 0, 0.025, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2 |
| Disturbances | alternating, simultaneous, asymmetric |
| Evaluation | 162 conditions × 4 strategies = 648 KPI rows |

The augmented affine dynamics are propagated with matrix exponentials. Precomputed interval transition and quadratic-cost matrices enable exhaustive enumeration. The switching count includes changes from the initial medium/medium gain pair. All strategies are evaluated with the same actual coupling and penalty.

- **Fixed:** best constant gain pair.
- **Ignore cost:** actual coupled model, zero penalty in planning.
- **Independent:** uncoupled model in planning, actual penalty.
- **Joint:** coupled model and actual penalty in planning.

## Results

Representative condition: alternating disturbance, α = 2, λ = 0.2.

| Strategy | Total J | Changes | Position RMS (m) | Input squared integral (N²·s) |
|---|---:|---:|---:|---:|
| Fixed | 8.7998 | 2 | 0.1650 | 47.1377 |
| Ignore cost | 8.5789 | 7 | 0.1843 | 32.8031 |
| Independent | 8.2350 | 4 | 0.1845 | 34.7168 |
| Joint | 7.8806 | 2 | 0.1741 | 37.6179 |

Joint scheduling reduces total cost by 8.14% relative to Ignore cost and 4.30% relative to Independent. Changes decrease from seven to two, but input squared integral increases by about 14.68% relative to Ignore cost. Across 162 conditions, Joint strictly improves over Independent in 86 cases, with a mean relative improvement of 5.29% across all conditions. These are synthetic objective values, not monetary or measured energy savings.

![Position trajectories](figures/position_trajectories.png)

![Switching count](figures/switch_count.png)

![Cost versus switching count](figures/cost_switch_tradeoff.png)

![Coupling sensitivity](figures/coupling_sensitivity.png)

![Joint gain schedule](figures/gain_schedule.png)

## Reproduce

Use Python 3 with NumPy, SciPy and Matplotlib. From the repository root:

```bash
python -m pip install -r requirements.txt
python experiment.py
python -m unittest discover -s tests -v
python additional_checks.py
```

`experiment.py` regenerates all 648 KPI rows, representative trajectories, and five figures. The five tests check path count and uniqueness, coupling cancellation, direct versus compressed cost, stored sweep invariants, and zero equilibrium. `additional_checks.py` repeats integration-step sensitivity and fixed-mode eigenvalue checks.

## Repository contents and provenance

- `paper/`: submitted Korean report, with student ID removed for public sharing; otherwise retained.
- `experiment.py`: **reimplementation from the report**, not the original submission source file.
- `results/`: newly computed CSVs, verification log and JSON checks from this reimplementation.
- `figures/`: regenerated plots, not extracted original plot files.
- `tests/`: newly written verification tests.

The original code, raw CSVs and logs referenced in Appendix A were not supplied with the PDF. This package reproduces the representative KPI table to the reported rounding, 86 strict improvements, 5.29% mean improvement, and the reported step-size sensitivity. It does not claim byte-for-byte identity with the original artifacts. Reference details are reproduced from the submitted report, not independently re-verified for this package.

## Limitations

Known future disturbances, simplified virtual plants, finite discrete gain sets, offline optimization, and designer-selected weights. No real-time adaptation, physical experiments, sensor noise, saturation, delay or switching transient model. Stable individual fixed modes do not prove stability under arbitrary switching. The optimum is restricted to the enumerated discrete candidates. A lower total cost does not imply simultaneous improvement in every KPI. Input squared integral is not mechanical work.

## References

1. Rugh & Shamma, *Research on gain scheduling*, Automatica (2000), [DOI](https://doi.org/10.1016/S0005-1098(00)00058-3).
2. Gao & Li, *Linear-quadratic switching control with switching cost*, Automatica (2012), [DOI](https://doi.org/10.1016/j.automatica.2012.03.006).
3. Xu et al., *Optimal switching signal design with a cost on switching action* (2020), [DOI](https://doi.org/10.3934/jimo.2019068).
4. Liberzon, *Switching in Systems and Control* (2003), [DOI](https://doi.org/10.1007/978-1-4612-0017-8).
