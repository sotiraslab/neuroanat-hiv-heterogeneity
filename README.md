<!-- cmd-shift-v opens markdown preview> -->

This repository contains the code required to replicate the results from the following publication:

> **Machine learning reveals three distinct neuroanatomical subtypes in HIV-related cognitive impairment**
>
> Audrey S. Chun, Sarah A. Cooley, Gordon Z. An, June Roman, Beau M. Ances, Aristeidis Sotiras

![](img/fig1.png)

## Code Installation

1. Install the [(mini)conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html) or [mamba](https://mamba.readthedocs.io/en/stable/installation/mamba-installation.html) Python environment manager.
2. Open a terminal and navigate to an empty working directory where you will download the code and data. Clone the GitHub repository and enter it:

```
cd [path_to_empty_working_directory]
git clone https://github.com/sotiraslab/neuroanat-hiv-heterogeneity.git
cd neuroanat-hiv-heterogeneity
```

3. Initialize the conda environment for the repository:

```
conda create -n neuro-hiv-env -c conda-forge python=3.13 pip poppler
conda activate neuro-hiv-env
pip install -r requirements.txt
```

## Data

All data are de-identified. Participants are labelled `sub-001`, `sub-002`, ... in random order, and visit dates are replaced by the number of days since each participant's first visit. The same labels are used in every file.

| File                           | Description                                                                                                                                                                                                                 |
| ------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `data/data_longitudinal.csv` | One row per participant visit (`study_id`, `session_id`, `days_since_first_visit`, demographics, cognition, clinical and imaging measures). Brain volumes are already divided by estimated total intracranial volume. |
| `data/dti/{fa,md,ad,rd}.csv` | Tract-wise DTI measures, linked by `session_id`                                                                                                                                                                           |
| `data/hydra_hiv_output/`     | HYDRA cluster assignments and Adjusted Rand Index values                                                                                                                                                                    |

The cross-sectional data (first visit per participant) are derived with `get_x_sectional` in `src/functions.py`.

## Reproducing clustering results with HYDRA

This section provides detailed instructions for reproducing clustering analyses using HYDRA (Heterogeneity Through Discriminative Analysis) via the MLNI (Machine Learning for NeuroImaging) package.

### Package Installation

Clone the MLNI repository (complete documentation is available at https://anbai106.github.io/mlni/).

```bash
git clone https://github.com/anbai106/mlni.git
```

### Data Preparation

Use `scripts/hiv_hydra_input.ipynb` to format the input data according to MLNI specifications. Two TSV files will be created:

#### 1. Feature TSV (`feature_tsv`)

Contains unique participant identifiers, session information, diagnosis, and region of interest (ROI) features. Encode diagnosis labels as  - `-1` for controls and - `1` for patients. For example:

```
participant_id    session_id    diagnosis    ROI1     ROI2     ...
sub0001           ses-M00       -1           432.1    596.9
sub0002           ses-M00        1           398.2    601.3
sub0003           ses-M00       -1           412.0    567.3
sub0004           ses-M00       -1           487.4    600.1
sub0005           ses-M00        1           346.5    529.5
```

#### 2. Covariate TSV (`covariate_tsv`)

Contains participant identifiers, session information, diagnosis, and covariates. For categorical variables such as sex and race, encode as numerical values (e.g. `sex` → `0` for Male, `1` for Female). For example:

```
participant_id    session_id    diagnosis    age    sex    race
sub0001           ses-M00       -1           25     0      7
sub0002           ses-M00        1           40     1      8
sub0003           ses-M00       -1           17     1      7
sub0004           ses-M00       -1           62     0      8
sub0005           ses-M00        1           34     1      7
```

#### Clustering execution

Edit the `mlni/hydra_script.py` file to specify:

- Input TSV file paths (`feature_tsv` and `covariate_tsv`)
- Desired output directory path
- Then run `python3 mlni/hydra_script.py`.

#### Selecting optimal clustering solution

1. After running HYDRA, open `adjusted_rand_index.tsv` (contains Adjusted Rand Index (ARI) values for different clustering solutions). Identify the clustering solution with the highest ARI value.
2. Locate the corresponding `assignment_x` column in `clustering_assignment.tsv`
3. Use these cluster assignments and corresponding participant IDs to merge back into the original data for further analysis.

## Reproducing tables and figures

Navigate to `main.ipynb` and run the cells in order. The output directories for each table or figure are found in the parent folder `results`, as follows:

### Main text

| Title    | Description                                                                                                  | Folder                                                     |
| -------- | ------------------------------------------------------------------------------------------------------------ | ---------------------------------------------------------- |
| Table 1  | Demographic and clinical characteristics of participants                                                     | `tables/table_1_pwoh_vs_pwh.csv`                         |
| Table 2  | Demographic, neuropsychological, clinical, and immunological characteristics of PWH neuroanatomical subtypes | `tables/table_2_pwh_subtypes.csv`                        |
| Figure 1 | Pairwise cortical and subcortical gray matter volume differences between PWH subtypes                        | `figures/sMRI/cross_sectional/control_comparisons_ggseg` |
| Figure 2 | Pairwise differences between PWH neuroanatomical subtypes in white matter microstructure                     | `figures/DTI/pairwise_comparisons_ggseg`                 |

### Supplement

| Title     | Description                                                                                                   | Folder                                                              |
| --------- | ------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------- |
| Table S1  | Demographics of PWoH and PWH subtypes for the subset of participants with diffusion tensor imaging (DTI) data | `tables/table_s1_dti_demographics.csv`                            |
| Table S2  | Description of longitudinal data of participants                                                              | `tables/table_2_pwh_subtypes.csv`                                 |
| Figure S2 | HYDRA identifies three neuroanatomical subtypes                                                               | `figures/supplementary/ari_plot.png`                              |
| Table S3  | Differences in demographics and cognition of PWoH compared to subtypes within PWH                             | `tables/table_s3_pwoh_vs_pwh_subtypes.csv`                        |
| Table S4  | Longitudinal neuropsychological control comparisons of the subtypes                                           | `tables/table_s4_longitudinal_cognition_control_comparisons.csv`  |
| Table S5  | Pairwise longitudinal neuropsychological comparisons of the subtypes                                          | `tables/table_s5_longitudinal_cognition_pairwise_comparisons.csv` |
| Table S6  | Subtype differences in resting state functional connectivity from fMRI                                        | `tables/table_s6_rsfMRI.csv`                                      |
| Figure S3 | Group differences in cortical and subcortical gray matter volume                                              | `figures/sMRI/cross_sectional/control_comparisons_ggseg`          |
| Figure S4 | Control and pairwise differences for cortical thickness                                                       | `figures/cortical_thickness`                                      |
| Figure S5 | Longitudinal volume differences (p-values)                                                                    | `figures/sMRI/longitudinal/pairwise_comparisons_ggseg`            |
| Figure S6 | Beta coefficients of subtypes for diffusion tensor imaging (DTI)                                              | `figures/DTI/radar_plots`                                         |

-->
