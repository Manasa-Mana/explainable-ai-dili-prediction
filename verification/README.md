# Independent baseline rerun during repository packaging

The saved 277-row descriptor/scaffold table was used to execute the baseline reproduction script in a separate environment. Python 3.12.16, pandas 2.2.3, NumPy 2.3.5 and scikit-learn 1.8.0 were available (original scikit-learn version: 1.6.1).

- Both random holdout and scaffold holdout: maximum absolute difference across reported metrics rounded to eight decimal places = 0.00000000.
- Random CV ROC-AUC means reproduced to three decimals: Dummy 0.500, logistic regression 0.705 and random forest 0.713.
- Scaffold CV ROC-AUC means: Dummy 0.500, logistic regression 0.677 ± 0.096 and random forest 0.705 ± 0.083. The original results were 0.500, 0.689 ± 0.036 and 0.703 ± 0.054, respectively.
- Maximum absolute difference over all CV summary metrics, including standard deviations: 0.06035783.

Different package versions can affect group fold assignments and model fits. This rerun used the saved scaffold assignments and verified zero shared scaffold groups in each group fold. It did not regenerate chemical structures, descriptors, permutation importance or SHAP because the corresponding packages were unavailable. The full adapted notebook was syntax-checked but was not run end to end. The CSVs in this directory are the separate rerun results, not replacements for the original experiment.
