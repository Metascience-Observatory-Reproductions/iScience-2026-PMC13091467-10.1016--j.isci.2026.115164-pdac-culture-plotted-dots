# Reproducing data in "Stage-resolved gene drivers of pancreatic ductal adenocarcinoma progression and therapeutic vulnerabilities" with a random number generator

**Summary**

- The heights of 126 plotted dots in Figure 8 D, E and F (RT-qPCR fold-change of FHIT, IL17RD and B2M in 14 patient-derived PDAC cultures, three dots per culture) equal, to within 0.061 pt on the page (0.1 pt tolerance), the output of Python's `random.seed(7)` followed by `random.uniform(0.6 * m, 1.4 * m)`. `python replay.py` reproduces all 126.
- One stream draws the three panels in order, draws 0-125, in nine groups of 15, 15 and 12 (resected, primary, liver_meta) with group means m = 2, 1, 0.5 (FHIT), 3.5, 2.45, 1.925 (IL17RD) and 5, 1.25, 4 (B2M). In every group the free fit gives lower and upper bounds in the ratio 3 : 7.
- The paper presents the dots as RT-qPCR measurements ("measured by RT-qPCR and expressed as fold-change"). It does not say they were simulated, and it names no Python seed.
- The bars and error bars of D-F equal the mean and SD of these dots, and the printed significance labels agree with tests on the dots in 8 of 9 comparisons (items 4 and 5).
- The other panels (A-C, G-K) are **not** reproduced by this or any indexed generator.

## Paper

Chuluyan E et al. (28 authors; senior author Iovanna J). "Stage-resolved gene drivers of pancreatic ductal adenocarcinoma progression and therapeutic vulnerabilities". *iScience* 2026; 29: 115164.
DOI: [10.1016/j.isci.2026.115164](https://doi.org/10.1016/j.isci.2026.115164) · Europe PMC: [PMC13091467](https://europepmc.org/article/PMC/PMC13091467)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Figure 8 (page 12 of the PDF) has eleven panels. A-F are bar charts of six mRNAs, G-I bar charts of invasion and ROS, J and K dot plots of cell viability. In A-I every bar carries three open circles (technical or biological replicates, not stated) and an SD error bar. The paper says:

- Figure 8 caption: "Patient-derived PDAC primary cultures were grouped as localized primary tumors (resected, n = 5), primary tumors from patients with metastatic disease (primary, n = 5), and liver metastasis-derived cultures (liver_meta, n = 4)." and "(A-F) Relative mRNA expression of six selected genes measured by RT-qPCR and expressed as fold-change, relative to the housekeeping gene."
- Results, "Functional validation of transcriptome-based hypotheses in patient-derived PDAC cultures": "Quantitative RT-qPCR confirmed expression patterns consistent with the RNA-seq data".
- Methods, "RT-qPCR": "Gene expression was normalized to the housekeeping gene 36B4, and relative expression levels were calculated using the ΔCt method." The Methods give no number of replicates per culture.
- Statistical analysis: "For in vitro functional assays, comparisons between more than two groups were performed using the Kruskal-Wallis test followed by Dunn’s post hoc multiple-comparison test."
- Quantification and statistical analysis: "analyses were performed in R v4.3.2 with set seed 20251031 for reproducibility". That seed is not the one found here, and the sentence concerns the sequencing analyses, not Figure 8.
- Data and code availability: "The data that support the findings of this study are available from the corresponding author upon reasonable request." Code is "available at a public Git repository (URL provided upon acceptance)". The article has no simulation, random-number or synthetic-data statement for these panels.

`extract_figure_points.py` reads every dot of the figure from the vector graphics of the article PDF (`sources/`, not distributed) and converts its page y coordinate to axis units with the panel's tick marks. A dot position has no printed digits, so `replay.py` compares positions in pt with a tolerance of 0.1 pt, not a printed rounding step.

## Finding

```python
import random

random.seed(7)
sizes = {"resected": 15, "primary": 15, "liver_meta": 12}   # 5, 5 and 4 cultures x 3 dots
means = {"FHIT": [2, 1, 0.5], "IL17RD": [3.5, 2.45, 1.925], "B2M": [5, 1.25, 4]}   # Figure 8 D, E, F

fig8 = {}
for gene, group_means in means.items():
    for (group, n), m in zip(sizes.items(), group_means):
        fig8[gene, group] = [random.uniform(0.6 * m, 1.4 * m) for _ in range(n)]

for (gene, group), values in fig8.items():
    print(gene, group, [round(v, 3) for v in values[:3]])
```

- Panel D is FHIT (draws 0-41), E is IL17RD (draws 42-83) and F is B2M (draws 84-125). Within a panel the groups run resected (15 draws, 5 cultures x 3 dots), primary (15) and liver_meta (12), each dot taking the next draw in the PDF's drawing order, which is left to right and three per culture.
- Each draw is `random.uniform(lo, hi)` = `lo + (hi - lo) * random.random()` with lo = 0.6 m and hi = 1.4 m. The constants were not tuned: an unconstrained fit gives bounds within 0.005 of the 0.6 m and 1.4 m values (item 2), all nine groups having hi/lo = 7/3. Six of the nine bound pairs are one-decimal numbers (1.2 / 2.8, 0.6 / 1.4, 0.3 / 0.7, 2.1 / 4.9, 3 / 7, 2.4 / 5.6).
- The values are unrounded. A plotted position carries no digits, so rounding cannot be tested beyond the 0.1 pt resolution.
- The paper does not state that the values were simulated.

`python replay.py` prints `126 of 126 plotted dots reproduced (within 0.1 pt) by random.seed(7); random.uniform().` The mean difference is +0.026 pt and the largest 0.061 pt (item 1).

## Published vs generated values

First and last dot of each group (all 126 are in `compare.csv`; "diff" is published minus generated on the page y axis):

<table>
<tr><th colspan="4">dot</th><th colspan="3">relative mRNA expression (y axis)</th></tr>
<tr><th>panel</th><th>group</th><th>culture</th><th>draw</th><th>published</th><th>generated</th><th>diff (pt)</th></tr>
<tr><td>D FHIT</td><td>resected</td><td>PDAC020T</td><td>0</td><td>1.7175</td><td>1.7181</td><td>+0.014</td></tr>
<tr><td>D FHIT</td><td>resected</td><td>PDAC079T</td><td>14</td><td>1.3975</td><td>1.3981</td><td>+0.013</td></tr>
<tr><td>D FHIT</td><td>primary</td><td>PDAC003T</td><td>15</td><td>0.7775</td><td>0.7786</td><td>+0.024</td></tr>
<tr><td>D FHIT</td><td>primary</td><td>PDAC054T</td><td>29</td><td>1.0625</td><td>1.0653</td><td>+0.061</td></tr>
<tr><td>D FHIT</td><td>liver_meta</td><td>PDAC013T</td><td>30</td><td>0.5550</td><td>0.5556</td><td>+0.012</td></tr>
<tr><td>D FHIT</td><td>liver_meta</td><td>PDAC089T</td><td>41</td><td>0.4200</td><td>0.4199</td><td>-0.002</td></tr>
<tr><td>E IL17RD</td><td>resected</td><td>PDAC020T</td><td>42</td><td>4.3200</td><td>4.3243</td><td>+0.045</td></tr>
<tr><td>E IL17RD</td><td>resected</td><td>PDAC079T</td><td>56</td><td>2.2100</td><td>2.2098</td><td>-0.003</td></tr>
<tr><td>E IL17RD</td><td>primary</td><td>PDAC003T</td><td>57</td><td>2.7800</td><td>2.7797</td><td>-0.004</td></tr>
<tr><td>E IL17RD</td><td>primary</td><td>PDAC054T</td><td>71</td><td>2.8450</td><td>2.8449</td><td>-0.001</td></tr>
<tr><td>E IL17RD</td><td>liver_meta</td><td>PDAC013T</td><td>72</td><td>2.1500</td><td>2.1516</td><td>+0.016</td></tr>
<tr><td>E IL17RD</td><td>liver_meta</td><td>PDAC089T</td><td>83</td><td>2.3350</td><td>2.3381</td><td>+0.033</td></tr>
<tr><td>F B2M</td><td>resected</td><td>PDAC020T</td><td>84</td><td>3.5133</td><td>3.5174</td><td>+0.032</td></tr>
<tr><td>F B2M</td><td>resected</td><td>PDAC079T</td><td>98</td><td>6.8267</td><td>6.8309</td><td>+0.034</td></tr>
<tr><td>F B2M</td><td>primary</td><td>PDAC003T</td><td>99</td><td>0.9000</td><td>0.9009</td><td>+0.007</td></tr>
<tr><td>F B2M</td><td>primary</td><td>PDAC054T</td><td>113</td><td>1.3666</td><td>1.3676</td><td>+0.008</td></tr>
<tr><td>F B2M</td><td>liver_meta</td><td>PDAC013T</td><td>114</td><td>4.5600</td><td>4.5638</td><td>+0.031</td></tr>
<tr><td>F B2M</td><td>liver_meta</td><td>PDAC089T</td><td>125</td><td>2.6133</td><td>2.6155</td><td>+0.018</td></tr>
</table>

## Figure overlays

Red ring: published dot that the generator reproduces; black `+`: the generated value; grey ring: published dot that is not reproduced.

![Figure 8: 126 of 473 dots reproduced](overlays/figure_8_overlay.png)

Figure 8 of Chuluyan et al. 2026 (CC BY 4.0), with markers added.

![Figure 8F close-up: 15 of 15 dots reproduced](overlays/figure_8_zoom_F.png)

Figure 8 of Chuluyan et al. 2026 (CC BY 4.0), with markers added: close-up of panel F, resected cultures.

## Supporting observations (`python checks.py`)

1. **Resolution.** Published minus generated, in pt: panel D mean +0.026, largest 0.061; E mean +0.022, largest 0.053; F mean +0.029, largest 0.058. A common offset of about 0.025 pt remains, with SD 0.015-0.018 pt about it. The axis tick spacing varies by 0.001 pt.
2. **Unconstrained fit** of each group to its draws gives lo and hi of 1.1993 / 2.7983, 0.5985 / 1.3987, 0.2992 / 0.6982 (D), 2.0995 / 4.8962, 1.4667 / 3.4290, 1.1525 / 2.6929 (E) and 2.9976 / 6.9965, 0.7471 / 1.7452, 2.3958 / 5.5957 (F): hi/lo between 2.332 and 2.338 (7/3 = 2.333).
3. **Controls.** At the recipe's start every group has all its dots within 0.1 pt. At any of the other start positions among the first 20,000 draws the most any group has is 2-4 dots. Seeds 0-4999 other than 7, with the same program, put at most 7 of the 126 dots within 0.1 pt.
4. **Bars and error bars (all of A-I).** In every panel the bar top equals the mean of its three dots (largest difference 0.039 pt) and the error bar's half-length equals their SD with n - 1 (largest 0.052 pt). The summaries of D-F therefore follow from the reproduced dots.
5. **Significance labels, D-F.** Kruskal-Wallis p = 3.7e-08 (D), 8.2e-06 (E), 2.9e-07 (F). Dunn tests with Bonferroni adjustment on the plotted dots (15, 15 and 12 values) agree with the drawn `*` / `ns` in 8 of 9 comparisons; panel E primary vs liver_meta has adjusted p = 0.0166 and is drawn as ns. The same tests on the 14 culture means (5, 5, 4) mostly give ns (D resected-primary: 0.18). The paper does not state the test's unit or adjustment.
6. **Panel K caption.** The dots of K give mean ± SEM 60.8 ± 8.4, 84.9 ± 2.8 and 81.4 ± 5.0 against the caption's 60.9 ± 8.4, 84.9 ± 2.8 and 81.4 ± 5.0.
7. **Other panels.** For A, B, C, G, H, I the best correlation of any group with any 15- or 12-draw window of the first 20,000 draws is 0.90-0.95 (reproduced groups: above 0.9999).

`screen/` holds the input and output of an independent `rngdetect screen` (CPU, default matchers, all indexed generators and seeds) of the dots' page y coordinates: 54 sequences (whole panels, J by colour) and 33 sequences (the 15, 15 and 12 dot groups of A, B, C, G, H, I). It reported no hit on either (`screen/make_inputs.py` writes the inputs). D, E and F are in the first file only as whole panels, whose three groups use three different bounds, so the screen does not flag them there.

## Not explained

- **Panels A-C, G-I (six groups of 15, 15, 12 each), J (42 control and 39 oligomycin dots) and K (14 dots).** Not reproduced by this stream (item 7) or by any indexed generator (screen). They may be measured values, or come from a generator or procedure the screen does not index. J and K are short or hidden-overlap series and have little power to show a match.
- **Draws 126 onward**, and what chose the order D, E, F, group means 2, 1, 0.5 / 3.5, 2.45, 1.925 / 5, 1.25, 4 and the 3 : 7 bounds. The generator would be a simple "group mean ± 40%" rule; this is an inference from the fit.
- **The 0.026 pt common offset and 0.06 pt maximum difference.** They are the size of the PDF's dot rounding and tick-mark location; this was not verified against the authors' figure file.
- **How the dots reached the figure.** A match does not say. The assignment of the three dots to a culture follows their order and x position, checked against the bars (item 4), not a printed label.

## Technical notes

- Python's `random.random()` builds a 53-bit float from two 32-bit Mersenne Twister words; `random.uniform(a, b)` is `a + (b - a) * random()`. The detector labelled the stream `python_random:uniform`, seed 7.
- Page y grows downward, so a larger value on the axis is a smaller y.

## Open checks

- The authors' RT-qPCR Ct values or the plotting-software project files would show whether the D-F dots are measurements. The article says the data are available on request; none was requested.
- Whether panels A-C, G-K come from the same program with other seeds or parameters was not found; the authors' code (URL "provided upon acceptance") was not available.
- No earlier version (preprint, thesis) of this work was searched for.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13091467.1/PMC13091467.1.pdf [page 12], y 'p12-fam0' | `random.seed(7)`, then 99 × `283.222824612153 + -32.09018888419155 * random.random()` | — | 84–98 | 0 of 13 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13091467.1/PMC13091467.1.pdf [page 12], y 'p12-fam0' | `random.seed(7)`, then 114 × `301.26675684321356 + -8.007156144446537 * random.random()` | — | 99–113 | 0 of 14 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13091467.1/PMC13091467.1.pdf [page 12], y 'p12-fam0' | `random.seed(7)`, then 126 × `288.0399136188314 + -25.662948909271865 * random.random()` | — | 114–125 | 0 of 11 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC13091467.1/PMC13091467.1.pdf [page 12], y 'p12-fam0' | `random.seed(7)`, then 84 × `295.39945129380635 + -16.51178884421787 * random.random()` | — | 72–83 | 0 of 11 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `iScience-2026-PMC13091467-10.1016--j.isci.2026.115164-pdac-culture-plotted-dots.csv` | the dots read from Figure 8 (473): panel, quantity, group, culture, dot, PDF x and y (pt), value on the y axis |
| `axes.csv`, `bars.csv` | y-axis tick marks used for the calibration; bar tops and error bars of A-I |
| `extract_figure_points.py` | reads the dots, axes and bars from the article PDF (PyMuPDF; `sources/10.1016--j.isci.2026.115164.pdf`) |
| `replay.py` | regenerates the 126 dots (stdlib `random` and NumPy); writes `compare.csv` |
| `compare.csv` | published, generated (exact) and difference for each dot, with its stream position |
| `checks.py` | the supporting observations (needs SciPy) |
| `make_overlays.py`, `overlays/` | the figure overlays above (reads `compare.csv` and the PDF) |
| `screen/` | input and output of the independent `rngdetect screen` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python extract_figure_points.py   # optional: rebuilds the CSV files from sources/10.1016--j.isci.2026.115164.pdf
python make_overlays.py           # optional: redraws overlays/ (needs the same PDF)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgments). "This work was supported by 10.13039/501100014087INCa (grants 2018-078 to N.D. and 2018-079 to J.I.), 10.13039/501100006331Canceropole PACA (to N.D.), 10.13039/501100001677INSERM (to J.I.), 10.13039/501100003074ANPCyT (PICT 2021 GRF-TII-00050 to D.G.; PICT 2020 Serie A-02624 to M.N.G.), and 10.13039/501100002923CONICET (PIP-2020-11220200102518CO to D.G.)."
