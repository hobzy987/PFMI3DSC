# Pfmi3Dsc
Pfmi3Dsc: Protein functional mutation Identification by 3D Structure Comparison of protein Families
Selective pressures that trigger cancer formation and progression, shape the mutational landscape of somatic mutations in cancer. Given the limits within which cells are regulated, a growing tumor has access to only a finite number of pathways that it can alter. As a result, tumors arising from different cells of origin often harbor identical genetic alterations. Recent expansive sequencing efforts have identified recurrent hotspot mutated residues in individual genes. Here, we introduce Pfmi3Dsc, a novel statistical method developed based on the hypothesis that, functional mutations in a recurrently aberrant gene family can guide the identification of mutated residues in the family’s individual genes, with potential functional relevance. Pfmi3Dsc combines 3D structural alignment of related proteins with recurrence data for their mutated residues, to calculate the probability of randomness of the proposed mutation. The application of this approach to the RAS and RHO protein families returned known mutational hotspots as well as previously unrecognized mutated residues with potentially altering effect on protein stability and function. These mutations were located in, or in proximity to, active domains and domains related to protein-protein interactions.




run main.py file to start processing the results.

The software outputs an HTML file with aligned residues and probabilities after receiving a UniProt Protein ACCID as input.
 the file getmutation_allstudies_cbioportal.ipynb extracts all mutations from cbioportal and stores them in a single file 

## Current version

The current version of this project is the Nextflow pipeline at https://github.com/hobzy987/PFMI3DSC-Nextflow. This repository holds the earlier Python scripts.

## Install

1. Install Python 3 and the Python packages:

   ```
   pip install -r requirements.txt
   ```

   No package versions are pinned, because the versions originally used were not recorded.

2. Install [Foldseek](https://github.com/steineggerlab/foldseek). The code calls the command `foldseek` after adding `./foldseek/bin/` (relative to the folder you run from) to `PATH`, so either place the binary at `foldseek/bin/foldseek` inside this repository or make sure `foldseek` is already on your `PATH`.

Notes:

- Foldseek is started through a Unix shell command (`export PATH=...`), so the scripts are written for Linux or macOS.
- An internet connection is needed: the structures of the family members are downloaded from the AlphaFold Protein Structure Database on every run.

## Example run

Run from the repository folder, so that `final_database.csv` is found:

```
python main.py
enter a UniProt ACCID : P01112
```

`P01112` is the UniProt accession of human HRAS, a member of the Ras family in `final_database.csv`.

The run creates the working folders `pdb_files/` (downloaded structures; emptied at the start of every run) and `m8/` (Foldseek alignments), and Foldseek uses `tmpFolder/`. The results are written to the current folder:

- `<ACCID>.html`: the alignment table with scores and probabilities, and the selected residues
- `reu_complete_<ACCID>.csv`: the known mutated positions, the known hotspots and the predicted positions of the input protein

## Files

- `main.py`: entry point; asks for a UniProt accession and runs the analysis
- `fun_file.py`: all functions. It also contains functions that `main.py` does not call; some of them need further tools or input files that are not part of this repository
- `final_database.csv`: protein families with their gene names, UniProt accessions, mutated positions and hotspot positions
- `getmutation_allstudies_cbioportal.ipynb`: Google Colab notebook that downloads mutations from cBioPortal into one CSV file
- `requirements.txt`: Python packages
