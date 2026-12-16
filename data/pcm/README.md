# PCM evidence

[Download the English TSV (gzip, 6.13 MiB)](https://raw.githubusercontent.com/zhiran-gif/mix-junction-linux/main/data/pcm/pcm_evidence.tsv.gz) · 477,723 rows · 9 columns · 47.94 MiB uncompressed

This table brings together published observations used in a retrospective study of proteasomal cleavage matrices (PCM). The data are separate from the Linux program. The table includes sites where no cleavage was observed, so its row counts differ from the counts used to build individual matrices.

| Source | Rows | What a row represents |
| --- | ---: | --- |
| Constitutive proteasome | 853 | A substrate bond. Digestion products support cleavage at 257 bonds. |
| Immunoproteasome | 910 | A substrate bond. Digestion products support cleavage at 257 bonds. |
| ipMSDB | 475,390 | An eluted HLA-I ligand C-terminus, grouped by protein accession and position. |
| NCI | 51 | A positive CD8+ T cell epitope from the original calibration set. |
| PRIME 2.0 | 516 | A mapped C-terminal boundary of an immunogenic peptide. |
| PRIME (early calibration) | 3 | Three additional records from the earlier calibration set. Their reference mappings did not meet the later criteria. |

The two digestion datasets include 1,249 bonds labelled `Cleavage not observed`. Their true cleavage status remains unknown. The ipMSDB records support presentation, and the NCI and PRIME records support T cell recognition. Neither measurement identifies the enzyme that generated the peptide.

The earlier PRIME set contained 338 peptides. Of these, 335 were already represented in the later PRIME set. The table preserves records across sources, including 14 NCI peptides also found in PRIME. Several records can describe the same biological site.

## Open on Linux

From the repository root, preview the first ten records and the header.

```bash
gzip -dc data/pcm/pcm_evidence.tsv.gz | head -n 11 | column -t -s $'\t'
```

To keep a plain TSV beside the compressed file, run `gzip -dk data/pcm/pcm_evidence.tsv.gz`.

## Columns

| Column | Meaning |
| --- | --- |
| `record_id` | Row number within this export. |
| `data_source` | Experimental source or dataset. |
| `reference_doi` | DOI of the experiment or published compilation. |
| `assay_type` | Measurement used to support the record. |
| `result` | Observed result for that assay. |
| `source_protein_or_gene` | Substrate name, source protein or gene. |
| `protein_accession` | Protein identifier, including the isoform where available. Blank when unspecified. |
| `experimental_peptides` | Observed products or peptides. A blank cell indicates that no digestion product supported a cut at that bond. |
| `boundary_position_1based` | Residue immediately before the bond, counted from 1 in the experimental substrate for digests. For other sources this is the peptide C-terminal position in the source protein. |

Multiple DOIs or peptides within one cell are separated by ` / `. The file uses UTF-8, tab-separated fields and LF line endings. Missing fields are empty.

## Sources

- The digestion records cite their experimental publications in each row. [Dönnes and Kohlbacher (2005)](https://doi.org/10.1110/ps.051352405) describe the original PCM.
- [Müller et al. (2023)](https://doi.org/10.1016/j.immuni.2023.09.002) provide the [ipMSDB export](https://figshare.com/s/4f551e68e44d9cbf9ccd) and [NCI epitope annotations](https://figshare.com/s/147e67dde683fb769908).
- [Schmidt et al. (2021), Table S1](https://doi.org/10.1016/j.xcrm.2021.100194) and [Gfeller et al. (2023), Table S4](https://doi.org/10.1016/j.cels.2022.12.002) provide the PRIME data.

Please cite the original sources and check their terms of reuse. The repository's MIT license covers the software. It does not grant additional rights to third-party data.

## File integrity

SHA-256 of `pcm_evidence.tsv.gz`

```text
5d7b8bf0c3fd6451af07abc7aabe0d1455f36979d9132b9798fc2de4fd593a6d
```

SHA-256 of `pcm_evidence.tsv`

```text
5ed4b2034d58b82633c8e05e65350d347374cf9d0d76c8e213823bb2176e5226
```
