# The microbiome is more than the bacteriome: a call for conceptual change

This repository contains the data, prompts, annotations and R scripts underlying the analyses presented in the manuscript:

**The microbiome is more than the bacteriome: a call for conceptual change**

**Authors:** Guillaume Méric, Paula Rodriguez, Christina Kaiser, Christian Diener, Matthias Horn, Andreas Richter, Alexander Mahnert, Christine Moissl-Eichinger.

## Study overview

To assess the persistence of bacteria-centric approaches in microbiome research, we analysed original research articles indexed in PubMed between 2015 and 2025 and published in four leading journals:

- *Nature Microbiology*
- *Cell Host & Microbe*
- *The ISME Journal*
- *Microbiome*

We identified **4,336 records** containing the terms "microbiome", "microbiota" or "metagenom*" in their title or abstract.

Publication metadata, abstracts and keywords were classified using an AI-assisted approach to identify:

- **Microbial components investigated:** Bacteria, Archaea, microbial eukaryotes and viruses/phages.
- **Ecosystems studied.**
- **Sequencing approaches:** 16S/18S rRNA gene amplicon sequencing, ITS amplicon sequencing and shotgun metagenomics.

AI-assisted classifications were manually checked and curated. Records with unclear annotations, non-original research articles and editorials were excluded from the final analysis. Only the sequencing approaches listed above were considered; other methodological approaches were not included.

## Repository contents

The repository files are organised as follows:

| File | Description |
|---|---|
| `01_prompt_Pubmed` | Prompt used to retrieve the PubMed records. |
| `02_prompt_AcademicAI` | Prompt used for AI-assisted classification of publication metadata. |
| `03_original_PubMedOutput` | Original output retrieved from PubMed. |
| `04_AcademicAI_annotation` | AI-generated annotations of publication metadata. |
| `05_bibliography_cleaned_curation` | Final manually curated bibliography, following exclusion of records with unclear annotations, non-original research and editorials. |
| `06_bibliography_cleaned_curation` | Input dataset used for the R-based analysis. |
| `07_script_microbiome_is_not_bacteriome` | R script used to perform the analyses and generate the figures. |

## AI-assisted classification

The AI-assisted annotation was performed using **Academic AI (GPT-5.6 Terra)**. The prompt used for classification is provided in `02_AI_classification_prompt`.

AI-generated annotations were treated as an initial classification rather than final results. All classifications were subsequently manually reviewed and curated before statistical analysis.

## Reproducibility

The curated bibliography (`05_Manually_curated_bibliography`) and the corresponding R input file (`06_R_input`) provide the basis for the analyses presented in the manuscript.

The R script (`07_R_analysis_script`) documents the analytical workflow and figure generation.

The original PubMed output and AI-generated annotations are included to provide transparency regarding the data retrieval and classification process.

## Citation

If you use these data or analyses, please cite the original manuscript:

Méric G, Rodriguez P, Kaiser C, Diener C, Horn M, Richter A, Mahnert A, Moissl-Eichinger C. *The microbiome is more than the bacteriome: a call for conceptual change.*

[Add DOI or publication link upon publication.]

## Contact

For questions regarding the dataset, classification strategy or analysis, please contact the corresponding authors.
