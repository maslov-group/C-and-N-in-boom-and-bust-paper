# Nutrient booms and busts suppress alternative stable states in microbial communities competing for essential nutrients

Code and data for all figures of the paper by Sergei Maslov (University of Illinois Urbana-Champaign).

Microbial species compete for a pair of essential nutrients (a carbon and a nitrogen source). In a chemostat the same medium can have several alternative stable communities. The code measures how many media keep them when nutrients are supplied by serial dilution instead, as a function of the strength of the busts, `ln D` (`D`: dilution factor), and of the booms, `C/k0` (`C`: nutrient concentration of the medium, `k0`: median half-saturation constant). It also treats irregular environments, in which booms and busts of random strength strike in random order.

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
| 2 | `fig2.py` | `real_species.json` | `compute/real_species.py` on `data/real_species_traits.json` | 10 min |
| 3 | `fig3.py` | `share_of_media.json`, `two_species_map.json` | `compute/share_of_media.py` on `compute/cells_figure3.txt`, `compute/two_species_map.py` | about 700 CPU hours; 30 min |
| 4 | `fig4.py` | `state_maps.json`, `limit_accuracy.json` | `compute/state_maps.py`, `compute/limit_accuracy.py` | 10 min; 2 h |
| 5 | `fig5.py` | `irregular_two_species.json`, `irregular_communities.json`, `share_of_media.json` | `compute/irregular_two_species.py`, `compute/irregular_communities.py` | 15 min; 24 CPU hours |
| S1 | `figS1_critical_D.py` | none (formula) | | |
| S2 | `figS2_calibration.py` | `calibration_K2.json`, `calibration_K3.json` | `compute/calibration.py` | 15 min |
| S3 | `figS3_two_species_checks.py` | `two_species_checks.json` | `compute/two_species_checks.py` | 5 min |
| S4a | `figS4_growth_cycles.py` | none (computed in the script) | | |
| S5 | `figS5_lags.py` | `lags.json` | `compute/share_of_media.py` on `compute/cells_lags.txt`, then `compute/lags_summary.py` | about 100 CPU hours |
| S6 | `figS6_lags_random_and_real.py` | `lags_random_and_real.json` | `compute/lags_random_and_real.py` | 40 min |
| S7 | `figS7_oscillations.py` | `oscillations.json` | `compute/oscillations.py` | about 70 CPU hours |

Panels b and c of Figure S4 are drawn in LaTeX in the source of the paper. The numbers for generalists that use only some of the sources (table in SI S3) are in `partial_diets.json`, from `compute/partial_diets.py` (45 min).

## What is where

- `boombust/community.py`: communities of any number of species. Random pools, media and inocula; integration to a steady state in a chemostat or under serial dilution; the count of stable states of one random medium (`count_sample`); the exact list of stable states of specialists in a chemostat (`exact_chemostat`).
- `boombust/two_species.py`: the condition for invasion, the critical and the effective dilution factor (formulas of the paper); the share of media with founder control for random pairs of species, computed from growth exponents without simulating the competition.
- `boombust/extreme_limit.py`: the limit of rich media and strong dilution. The one-pass rule that gives the community of a medium, the list of all possible communities, the medium for a chosen community, exact growth cycles.
- `boombust/real_species.py`: pairs of real phytoplankton species that compete for phosphate and nitrate, with and without lags. The traits in `data/real_species_traits.json` are derived from table T1-2 of Edwards, Klausmeier and Litchman, Ecology 96:2311 (2015), https://doi.org/10.1890/14-2252.1.
- `boombust/irregular.py`: irregular booms and busts. The random events, the regular dilution that acts like them (`equivalent`: `D_eff` of Eq. 7), the share of media with founder control for pairs of species, and the count of stable states of a community in a sequence that repeats.
- `boombust/lags.py`: two species whose lags grow in proportion to the time starved, exact for any dilution factor down to the chemostat.
- `boombust/oscillations.py`: communities that do not settle. Tells oscillations from slow drift (SI S8).
- `boombust/example_pair.py`: the two species of Figure 1.
- `boombust/csrc/`: the C code behind these modules, compiled automatically.
- `compute/`: scripts that produce the files in `data/`. `figures/`: one script per figure.

A random medium is identified by the kind of pool (`gen`, `spec` or `two`), `K` and a sample number, which fix the species, the medium and the inocula. For example, the stable states of generalists with `K = 3` at `D = 10`, `C = 300 k0`, sample 31:

    from boombust import community as cm
    cm.count_sample("gen", 3, 10, 300.0, 31)      # [sample, number of stable states, starts that did not settle]

To count again the media of one point of Figure 3, put its line from `compute/cells_figure3.txt` (kind, K, D, C/k0, lags, number of media) into a file of its own:

    echo "gen 3 10 300 none 500" > one_cell.txt
    python compute/share_of_media.py one_cell.txt one_cell.json

Communities that do not settle (oscillations, slow drift) are set aside in this count; `compute/oscillations.py` counts them, and `compute/unsettled.py` follows the slowly drifting ones 50 times longer (`data/unsettled.json`).
