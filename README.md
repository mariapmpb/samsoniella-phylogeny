# Samsoniella Phylogenetic Pipeline

Automated pipeline for multigene phylogenetic analysis of the genus *Samsoniella* (Cordycipitaceae, Hypocreales), replicating and extending the methodology of Wang et al. (2024).



## Overview

This pipeline automates the full phylogenetic workflow from sequence retrieval to tree visualization, integrating Maximum Likelihood (RAxML-NG) and Bayesian Inference (MrBayes) across five gene regions: SSU, LSU, TEF, RPB1, RPB2.

```
Accession numbers (.txt)
   
Sequence fetch (NCBI Entrez)
       
Alignment (MAFFT)
       
Model selection (ModelTest-NG)
        
Concatenation + Partitions
     
ML Inference (RAxML-NG)
        
Bayesian Inference (MrBayes)
        
Tree visualization (Toytree)
```


## Dependencies


Python ≥ 3.9v 
pandas 
MAFFT 7.505  Multiple sequence alignment 
ModelTest-NG 0.1.7  Evolutionary model selection 
RAxML-NG  1.2.2  Maximum Likelihood inference 
MrBayes  3.2.7  Bayesian inference 
seqmagick FASTA -> NEXUS conversion 
toytree 3.0.0 Tree visualization 
toyplot PDF rendering 

---

## Usage

All steps are run via `samsoniella_ass01.py` using subcommands:

### 1. Fetch sequences from NCBI
```bash
python3 samsoniella_ass01.py fetch accessions.txt
```
Reads accession numbers from `accessions.txt` (organized by gene header) and downloads sequences from GenBank via Entrez E-fetch, saving one FASTA file per gene.

**Format of `accessions.txt`:**
```
SSU
KC519368
MF416572
...
LSU
KC519370
...
```

---

### 2. Align sequences with MAFFT
```bash
# Align a single file
python3 samsoniella_ass01.py align SSU.fasta

# Align all five genes at once
python3 samsoniella_ass01.py align_all
```
Outputs `*_aligned.fasta` files. Move these to the `aligned_fasta/` folder before proceeding.

---

### 3. Select best evolutionary model (ModelTest-NG)
```bash
python3 samsoniella_ass01.py model_test
```
Runs ModelTest-NG on each aligned FASTA and extracts the best model per gene according to the **BIC criterion**. Prints a summary:
```
SSU:  TIM2+G4
LSU:  GTR+G4
TEF:  TrN+I+G4
RPB1: HKY+G4
RPB2: GTR+I+G4
```

---

### 4. Concatenate alignments and generate partitions
```bash
python3 samsoniella_ass01.py concat DataSet_Samsoniella.xlsx
```
- Parses the accession table from the Excel file
- Applies corrections to known data errors:
  - **MT642603** (RPB1, strain A19502): removed duplicate — first occurrence absent from FASTA, second occurrence retained
  - **EU369086** (RPB2, strain NHJ6709): removed — sequence absent from RPB2 FASTA
- Builds the concatenated supermatrix (`concat.fasta`) with `N` gaps for missing sequences
- Generates `partitions.txt` with gene coordinate ranges

---

### 5. Generate partitions file with best models (for RAxML-NG)
```bash
python3 samsoniella_ass01.py make_partitions_bestmodel
```
Combines gene coordinates from `partitions.txt` with best models from ModelTest-NG, producing `partitions_models.txt`:
```
TIM2+G4, SSU = 1-1047
GTR+G4, LSU = 1048-1896
...
```

---

### 6. Run RAxML-NG (Maximum Likelihood)
```bash
python3 samsoniella_ass01.py raxml aligned_fasta/concat.fasta
```
Runs RAxML-NG with 1000 bootstrap replicates (`--bs-trees 1000`), FBP and TBE metrics, fixed seed (2), using the partitioned model file. Outputs tree files to `aligned_fasta/`.

---

### 7. Normalize RAxML support tree
```bash
python3 samsoniella_ass01.py clean_support aligned_fasta/concat.raxml.support
```
Normalizes taxon names in the RAxML support tree (replaces `.`, `-`, and spaces with `_`) to ensure compatibility with the MrBayes NEXUS file.

---

### 8. Convert to NEXUS and run MrBayes
```bash
python3 samsoniella_ass01.py mrbayes aligned_fasta/concat.fasta
```
- Cleans FASTA headers (replaces non-alphanumeric characters with `_`)
- Converts to NEXUS format via seqmagick
- Appends a MrBayes block with:
  - Outgroup: `HUA772_Akanthomyces_aculeatus`
  - 5 gene partitions with `charset`
  - MCMC: 2,000,000 generations, sampling every 100, 4 chains
- Runs MrBayes non-interactively

---

### 9. Build and export the final tree
```bash
python3 samsoniella_ass01.py tree \
  aligned_fasta/concat_clean.raxml.support \
  aligned_fasta/concat_clean.nex.con.tre
```
- Loads RAxML ML topology as the base tree
- Extracts Bayesian Posterior Probabilities (BPP) from the MrBayes `.con.tre` file
- Maps combined support values at nodes in the format **BS/BPP**
- Displays only nodes with **BS ≥ 75%**
- Roots the tree on *Akanthomyces aculeatus* (HUA772 + HUA186145)
- Exports the final tree as a timestamped PDF

---

## Data Corrections

Two errors in the source data (Wang et al., 2024) were corrected programmatically before concatenation:

 Accession  Gene  Strain  Action 
------------
 MT642603  RPB1  A19502  Removed (duplicate; absent from FASTA) 
 EU369086  RPB2  NHJ6709  Removed (absent from RPB2 FASTA) 

---

## Reference

Wang T, Li J, Chang X, Li Z, Hywel-Jones NL, Huang B, Chen M (2024). Morphology and multigene phylogeny reveal three new species of *Samsoniella* (Cordycipitaceae, Hypocreales) from spiders in China. *MycoKeys* 101: 329–346. https://doi.org/10.3897/mycokeys.101.111882
