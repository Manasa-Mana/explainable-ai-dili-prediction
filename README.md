# Explainable machine learning for drug-induced liver injury concern

**Manasa Maddipatla** · Independent biomedical AI portfolio project · December 2026

## Motivation and research question

Drug-induced liver injury (DILI) is an important drug safety problem. The goal of this project is to investigate whether chemical structure-derived molecular descriptors can differentiate drugs annotated as **most DILI concern** and **no DILI concern** in the FDA DILIrank 2.0 dataset. Rather than building a clinical predictor, this project examines what simple models learn, whether predictions transfer to held-out molecular frameworks, and where they fail.

The project connects medicinal chemistry, computational drug design and interpretable machine learning. It uses real annotated drugs, not synthetic outcomes.

## Main results

| Validation strategy | Logistic regression ROC-AUC | Random forest ROC-AUC |
|---|---:|---:|
| Random 80:20 holdout | 0.663 | 0.624 |
| Scaffold-group holdout | 0.711 | 0.604 |
| Random five-fold CV (mean ± SD) | 0.705 ± 0.109 | 0.713 ± 0.049 |
| Scaffold five-fold CV (mean ± SD) | 0.689 ± 0.036 | 0.703 ± 0.054 |

All results above are from the original Colab experiment; fold SD is descriptive variability, not a confidence interval. The majority-class dummy classifier has ROC-AUC 0.500 under all schemes. Scaffold CV logistic regression had 0.794 mean sensitivity and 0.640 mean balanced accuracy; the corresponding random forest results were 0.738 and 0.610. Random forest has slightly greater mean scaffold CV ROC-AUC, but no formal test of superiority was performed. The models show modest discriminatory signal rather than validated clinical utility.

![Recorded five-fold cross-validation: mean ROC-AUC with fold standard deviations](figures/11_cross_validation_auc.png)

## Data and curation

The [FDA DILIrank 2.0 reference dataset][fda] contains 1,336 drug records. The initial classification task retains only the two extreme label groups; 1 denotes vMost-DILI-concern and 0 denotes vNo-DILI-concern. The less-concern and ambiguous categories are excluded. This is an extreme-label binary classification problem, not prediction of individual patient outcomes or liver injury incidence.

| Stage | Records |
|---|---:|
| FDA source dataset | 1,336 |
| Binary label selection | 631 |
| PubChem structure retrieval | 556 |
| Remove two unsupported erythropoietin records | 554 |
| Initial chemical screening | 500 |
| Single-component baseline | 294 |
| Final modelling dataset | 277 |

The FDA source binary subset contains 414 class-0 and 217 class-1 drugs. Final counts are 127 class-0 and 150 class-1 drugs, corresponding to retention of 30.68% and 69.12%, respectively. **This differential retention materially limits generalisation.** No resampling was done to balance the dataset.

The original retrieval used the [PubChem PUG REST API][pubchem] and matched drug names to CIDs, SMILES, InChIKeys and molecular formulas. The retained cache contains successful, missing and ambiguous responses. Successful retrieval does not establish correct drug identity; two clearly unsuitable erythropoietin records were removed. Other unverified matches may remain.

RDKit molecular cleanup, fragment-parent selection and uncharging were followed by molecular weight, chemical element, duplicate and manual eligibility screening. The upper standardised weight cutoff of 1,000 Da is an operational study criterion, not a universal definition of small molecules. The conservative exclusion of raw multicomponent structures also removes some valid salt formulations. Subsequent exclusions removed identified complex or unsuitable substances and certain isotope-labelled records. The precise decisions are recorded in the notebook and [data dictionary](data/README.md).

## Methods

1. Calculate 12 RDKit physicochemical and structural descriptors from standardised SMILES.
2. Compare a majority-class dummy classifier, standardised logistic regression and random forest (200 trees); seed 42.
3. Evaluate random stratified holdout and scaffold group holdout. The original random test contained 15 molecules from seven shared scaffold groups; the scaffold split had zero shared groups (224 train / 53 test).
4. Assess stability with five random stratified folds and five stratified scaffold-group folds, with group separation asserted in each fold. Bemis–Murcko scaffolds were generated without chirality; all 20 acyclic compounds were placed in a single group. Equal scaffold grouping does not eliminate all chemical similarity.
5. Use logistic regression coefficients, ROC-AUC permutation importance (30 repeats) and linear SHAP attributions for model interpretation.
6. Illustrate misclassification using local explanations of two false negatives and two false positives. Test a training-correlation-based feature reduction from 12 to 8 descriptors.

Only computed molecular descriptors enter the model. FDA labels, severity descriptors, label sections, compound names and identifiers are not predictors. StandardScaler is fitted within the logistic regression pipeline, including each validation fold.

## Explainability and errors

FractionCSP3 (fraction of carbon atoms with sp3 hybridisation) and LogP (estimated octanol-water partition coefficient) had the largest absolute standardised logistic coefficients and global SHAP attributions. Higher FractionCSP3 corresponded to lower model scores and higher LogP to higher scores in this model. The associated effects are conditional on the fitted model, the sampled population and correlated inputs; they do not establish biological causation.

![Recorded global SHAP importance for scaffold holdout](figures/14_shap_bar.png)

The scaffold-trained logistic global SHAP analysis used the default background subsample of 100 of 224 training rows. Local SHAP explanations instead use the original random-split model and all 221 of its training rows. SHAP values are additive log-odds contributions, not percentage changes in actual DILI risk. Their additive reconstruction reproduced the original model probabilities to numerical precision.

| Selected misclassification | FDA class | Predicted class | Model probability of class 1 |
|---|---:|---:|---:|
| Orlistat | 1 | 0 | 0.247 |
| Cytarabine | 1 | 0 | 0.326 |
| Lusutrombopag | 0 | 1 | 0.772 |
| Dalfampridine | 0 | 1 | 0.770 |

![Recorded Orlistat local SHAP waterfall](figures/16_shap_orlistat.png)

These four selected cases are illustrations, not representative cases or evidence of mechanisms. The model scores are not calibrated estimates of clinical risk.

Removing four highly correlated descriptors (HBA, HeavyAtomCount, LabuteASA and MolMR) changed scaffold-holdout ROC-AUC from 0.711 to 0.701 (logistic regression) and 0.604 to 0.632 (random forest). Because the same scaffold holdout was already examined, this is exploratory sensitivity analysis, not independent proof of improvement.

## Reproduce the workflow

### Option A — quick baseline check from the frozen molecular descriptor dataset

From the extracted repository root, with Python available:

```bash
python -m pip install pandas numpy scikit-learn
python scripts/reproduce_models.py
```

This runs the baseline holdouts and cross-validation using the saved descriptors and scaffold assignments. It checks molecule counts and class/group separation, writes outputs to `reproduced/models/`, and reports numerical differences from the saved results. It does not recalculate RDKit descriptors or explainability. For comparable numbers, use the recorded versions in `requirements.txt`; library versions may change results.

### Option B — full chemical curation and ML notebook

The archived software table reports Python 3.13.18 and the versions in `requirements.txt` (as recorded by the original Colab run). Exact installation of that environment has not been independently verified. Create a compatible virtual environment, install the requirements and Jupyter, and open the portable notebook from the repository root:

```bash
python -m pip install -r requirements.txt
python -m pip install jupyterlab
jupyter lab notebooks/DILI_Prediction_Explainable_AI.ipynb
```

The notebook uses the frozen 631-row retrieval snapshot by default, so no re-querying of PubChem is needed. It reconstructs downstream curation and descriptors and writes outputs to `reproduced/`. The original FDA spreadsheet is not bundled: download it from the [official FDA page][fda] and place it at `data/Drug Induced Liver Injury Rank (DILIrank 2.0) Dataset  FDA.xlsx` if you want to recheck the four original label categories and source data quality. The recorded counts are used if it is absent. Set `USE_LIVE_RETRIEVAL = True` only if deliberately making new queries with the workbook present. New queries and different dependency versions may change the retained dataset.

**Original experiment:** [DILI_Original_Colab_Experiment.ipynb](notebooks/DILI_Original_Colab_Experiment.ipynb) contains the historical Colab code and saved outputs (except transient widget/download outputs); view it for the original execution record. The [portable notebook](notebooks/DILI_Prediction_Explainable_AI.ipynb) has cleared outputs to distinguish new execution from old results. It is a static adaptation, not a verified complete rerun.

### Independent baseline verification

During repository preparation, the lightweight baseline script was run from the saved descriptor snapshot using scikit-learn 1.8.0 rather than the original 1.6.1. Both holdout metric tables matched within eight decimal places. Random CV AUC matched to three decimals; scaffold CV AUC differed (logistic regression 0.677, random forest 0.705), illustrating the importance of dependency versions. Full RDKit/SHAP rerunning remains unverified. See [verification/README.md](verification/README.md) for the independent rerun and its outputs.

## Repository contents

| Location | Contents |
|---|---|
| `notebooks/` | Original Colab experiment and portable rerun notebook |
| `data/` | Frozen retrieval, chemical QC and modelling CSVs; data dictionary |
| `results/` | The original metrics, predictions, attribution tables, attrition, versions and SHA-256 manifest |
| `verification/` | Separate baseline rerun under a different installed dependency version |
| `figures/` | Original experimental plots extracted from the saved notebook |
| `scripts/reproduce_models.py` | Lightweight baseline rerun from the frozen descriptors |
| `references.md` | Source and method references |
| `requirements.txt` | Original experiment's pinned package versions and unpinned supplementary dependencies |

## Limitations and responsible use

- This is a retrospective, small, chemically selected sample of extreme concern labels. Differential retrieval and exclusion can bias learning and evaluation.
- Name-to-structure lookup and automated molecular standardisation do not guarantee chemical identity. Independent compound-wise validation and an auditable reason for each rejection are needed before drawing stronger scientific conclusions.
- Basic 2D features omit exposure, administered dose, reactive metabolites, transporters, pharmacology, patient susceptibility and other important factors.
- Correlated descriptors complicate attribution; coefficients, permutation importance and SHAP are complementary but not independent evidence of a causal relationship.
- Internal, single-seed validation only. Scaffold grouping avoids exact scaffold overlap but not all related chemistry. The entire data set was examined descriptively before modelling; holdouts are not pristine external tests.
- Neither discrimination nor probability calibration was established on a truly independent dataset. The results are not appropriate for diagnosing, treating or screening patients, or for making drug-safety decisions.

**Future research:** verify molecular identities against independent sources, refine the eligibility log, evaluate sensitivity to the selection rules and expand descriptors to include molecular fingerprints and exposure/metabolism evidence. A chemically distinct external set and prespecified evaluation should be used for confirmation.

## Attribution and data sharing

FDA DILIrank 2.0 and PubChem are the source resources, not data collected by the project author. The included CSVs retain source identifiers and are archived snapshots of this experiment. The source data and third-party tools have their own terms. Check the [PubChem data-download policy][data_policy] and applicable data-contributor terms before public redistribution; the raw FDA workbook is available from its source. No project-wide licence has been assigned on the author's behalf. If rights cannot be confirmed, publish code, documentation and aggregate results only and keep source-derived record-level files private. Review the archived notebook's record-level outputs too before sharing. See [references.md](references.md).

**Suggested citation:** Maddipatla, M. (2026). *Explainable machine learning for drug-induced liver injury concern: an exploratory DILIrank 2.0 study*. Independent computational portfolio project. Not peer reviewed.

[fda]: https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-20-dataset
[pubchem]: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest-tutorial
[data_policy]: https://pubchem.ncbi.nlm.nih.gov/docs/downloads
