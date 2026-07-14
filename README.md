# PYK2 Cadherin/Keratin RNA-seq Analysis

Analysis of bulk RNA-seq data from the HGS2 murine ovarian cancer cell
model, identifying cadherin (*Cdh*), protocadherin (*Pcdh*), keratin
(*Krt*), and EMT-marker genes whose expression depends on PYK2 kinase
activity.

## Model system

Four genotypes, n = 3 biological replicates each:

| Group   | Description                                          |
|---------|-------------------------------------------------------|
| HGS2    | Parental cell line                                     |
| M38WT   | PYK2-KO cells re-expressing wild-type PYK2             |
| M38KO   | PYK2 knockout                                          |
| M38457  | PYK2-KO cells re-expressing kinase-dead PYK2 (K457A)   |

## Data source

Gene-level FPKM expression matrix and pairwise DESeq2 differential
expression tables from a Novogene bulk RNA-seq delivery.

## Requirements

See `requirements.txt`. Tested with:

- Python 3.11.15
- pandas 2.3.3
- numpy 2.4.6
- seaborn 0.13.2
- matplotlib 3.11.0

## Usage

1. Update `BASE_DIR` in `pyk2_cdh_krt_analysis.py` to point to your
   unzipped Novogene result folder.
2. Run:

```bash
python pyk2_cdh_krt_analysis.py
```

Outputs (Excel tables, heatmaps, bar plots) are written to
`pyk2_cdh_krt_outputs/`.

## Outputs

- `ALL_Cdh_Pcdh_Krt_genes_full_expression.xlsx` — full expression +
  significance table for every Cdh/Pcdh/Krt family gene detected.
- `Down_in_KO_only_REPLICATES.xlsx` / `Down_in_KO_only_COMBINED_averaged.xlsx`
  — genes significantly reduced in PYK2-KO (replicate-level and
  genotype-averaged).
- `Down_in_KO_heatmap_REPLICATES.png/.pdf` — heatmap, all 12 samples.
- `Down_in_KO_heatmap_COMBINED.png/.pdf` — heatmap, averaged by genotype.
- `Cdh1_Krt8_Krt19_WTvsKO_barplot.png/.pdf` — targeted bar plots with
  unpaired t-test statistics.

## Notes

- Upstream alignment/quantification/differential-expression pipeline
  details to be added.
- Sign convention: `log2FoldChange` is from the WT-vs-KO comparison, so
  positive values indicate higher expression in WT (i.e., reduced in KO).
