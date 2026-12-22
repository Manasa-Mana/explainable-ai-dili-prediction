# Data provenance and dictionary

These six CSV files are unchanged exports from the author's original experiment. The raw FDA Excel workbook is intentionally not included; download it from the official source linked in the root README. The retrieval snapshot is dated December 2026 from the exported experiment, not a live PubChem query.

| File | Number of records | Purpose |
|---|---:|---|
| DILI_Molecular_Structures.csv | 631 | Original binary label subset and PubChem retrieval outcomes |
| DILI_Molecular_Quality_Control.csv | 554 | Retrieved structures after two erroneous protein representations were removed; QC flags |
| DILI_Candidate_Dataset.csv | 500 | Initial chemical eligibility screen |
| DILI_Baseline_Molecular_Descriptors.csv | 294 | Provisional single-component set with descriptors |
| DILI_Final_Molecular_Descriptors.csv | 277 | Final descriptor set |
| DILI_Final_Dataset_With_Scaffolds.csv | 277 | Final descriptor set plus Bemis–Murcko group labels; model script input |

The labels are drug-level FDA concern categories: 0 = vNo-DILI-concern, 1 = vMost-DILI-concern. A drug in class 0 is not proven safe for all patients. Missing constituents of failed retrieval rows are expected and are not imputed.

**Identifiers and QC fields:** LTKBID (FDA record identifier), CompoundName, CID (PubChem compound identifier), SMILES (retrieved structure), InChIKey, Formula, Status, Valid_SMILES, Multiple_Fragments, Raw_MolWt, Fragment_Weights, Large_Fragments (fragment count above 100 Da), Standardised_SMILES, Standardised_MolWt, MolWt_Difference, Manual_Exclusion, Other_Elements, Weight_Exclusion, Additional_Exclusion, Unexpected_Elements. Some list-valued fields are stored as text in the archival CSV. The original QC log is incomplete for the final manually excluded compounds: the specific final name and isotope-pattern criteria are documented in the notebook rather than a complete independently adjudicated exclusion-reason table.

| Predictor | Description |
|---|---|
| MolWt | RDKit molecular weight, Da |
| LogP | RDKit estimated octanol-water partition coefficient |
| TPSA | Topological polar surface area, Å² |
| HBD | Hydrogen-bond donor count |
| HBA | Hydrogen-bond acceptor count |
| RotatableBonds | Number of rotatable bonds (RDKit default) |
| AromaticRings | Aromatic ring count |
| RingCount | Total ring count |
| HeavyAtomCount | Non-hydrogen atom count |
| FractionCSP3 | Fraction of carbon atoms with sp3 hybridisation |
| LabuteASA | Approximate accessible surface-area descriptor |
| MolMR | Estimated molar refractivity |

Scaffold is a group identifier derived from the Bemis–Murcko framework without chirality. Acyclic molecules share the group `Acyclic`. Scaffold and compound identifiers are never used as predictive features.

For source terms and restrictions, see the root README. Confirm redistribution rights before publishing record-level data.
