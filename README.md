# Strong nutrient booms suppress multistability in microbial competition for essential nutrients

Code and data for all figures of the paper by Sergei Maslov (University of Illinois Urbana-Champaign).

Microbial species compete for a pair of essential nutrients (a carbon and a nitrogen source). In a chemostat the same medium can have several alternative stable communities. The code measures how many media keep them when nutrients are supplied by serial dilution instead, as a function of the dilution factor `D` and of the richness of the medium `C/k0`.

## Install

Python 3.10 or newer and a C compiler (`cc`, `gcc` or `clang`).

    pip install -r requirements.txt
    python tests/test_quick.py        # about one minute; compiles the C code on first use

## Draw the figures

The data of all figures are in `data/`, so every figure can be drawn without running a simulation:

    python figures/fig1.py            # writes figures/output/fig1.pdf and .png

| Figure | Script | Data | Computed by | Time on two cores |
|---|---|---|---|---|
| 1 | `fig1.py` | `fig1_landscapes.json`, `fig1_map.json` | `compute/fig1_data.py` | 20 min |
| 2 | `fig2.py` | `share_of_media.json`, `two_species_map.json` | `compute/share_of_media.py` on `compute/cells_figure2.txt`, `compute/two_species_map.py` | about 500 CPU hours; 30 min |
| 3 | `fig3.py` | `state_maps.json`, `limit_accuracy.json` | `compute/state_maps.py`, `compute/limit_accuracy.py` | 10 min; 2 h |
| S1 | `figS1_critical_D.py` | none (formula) | | |
| S2 | `figS2_calibration.py` | `calibration_K2.json`, `calibration_K3.json` | `compute/calibration.py` | 15 min |
| S3 | `figS3_two_species_checks.py` | `two_species_checks.json` | `compute/two_species_checks.py` | 5 min |
| S4a | `figS4_growth_cycles.py` | none (computed in the script) | | |
| S5 | `figS5_lags.py` | `lags.json` | `compute/share_of_media.py` on `compute/cells_lags.txt`, then `compute/lags_summary.py` | about 100 CPU hours |
| S6 | `figS6_random_events.py` | `random_events.json` | `compute/random_events.py` | 25 min |

Panels b and c of Figure S4 are drawn in LaTeX in the source of the paper.

## What is where

- `boombust/community.py`: communities of any number of species. Random pools, media and inocula; integration to a steady state in a chemostat or under serial dilution; the count of stable states of one random medium (`count_sample`); the exact list of stable states of specialists in a chemostat (`exact_chemostat`).
- `boombust/two_species.py`: the condition for invasion, the critical dilution factor and the effective dilution factor of irregular booms and busts (formulas of the paper); the share of media with founder control for random pairs of species, computed from growth exponents without simulating the competition.
- `boombust/extreme_limit.py`: the limit of rich media and strong dilution. The one-pass rule that gives the community of a medium, the list of all possible communities, the medium for a chosen community, exact growth cycles.
- `boombust/example_pair.py`: the two species of Figure 1.
- `boombust/csrc/`: the C code behind these modules, compiled automatically.
- `compute/`: scripts that produce the files in `data/`. `figures/`: one script per figure.

A random medium is identified by the kind of pool (`gen`, `spec` or `two`), `K` and a sample number, which fix the species, the medium and the inocula. For example, the stable states of generalists with `K = 3` at `D = 10`, `C = 300 k0`, sample 31:

    from boombust import community as cm
    cm.count_sample("gen", 3, 10, 300.0, 31)      # [sample, number of stable states, starts that did not settle]

To count again the media of one point of Figure 2, put its line from `compute/cells_figure2.txt` (kind, K, D, C/k0, lags, number of media) into a file of its own:

    echo "gen 3 10 300 none 500" > one_cell.txt
    python compute/share_of_media.py one_cell.txt one_cell.json

Media whose communities keep changing (oscillations, chaos) are not counted as multistable.
