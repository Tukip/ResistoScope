# ResistoScope

Comparative analysis of [RGI](https://github.com/arpcard/rgi) / CARD results: group samples
by metadata, build presence/absence matrices, compare prevalence, test differences in R and
report on subsets such as mosquito-associated samples.

ResistoScope does not run RGI. Run `rgi main` yourself, then give ResistoScope the results.

## Install

Needs Python 3.10 or newer. Statistics also need [R](https://www.r-project.org/) (base R only,
no extra packages), with `Rscript` on your PATH.

From this folder:

```bash
pip install .
```

For the exact tested versions: `pip install -r requirements.txt && pip install --no-deps .`

## Quick start

The files in `example/` are synthetic. They are not real results.

```bash
resistoscope compare --rgi example/rgi_results.tsv --metadata example/metadata.csv \
    --cluster-col cluster --rgi-version demo --card-version demo --out results
resistoscope stats --results results
resistoscope report --results results --subset mosquito
```

For your own data, give the real versions:

```bash
rgi main --version              # --rgi-version
rgi database --version --all    # --card-version (add --local for a local database)
```

## Input

**RGI table** (`--rgi`): one tab-delimited file holding the `rgi main` `.txt` output of all
samples, plus a column with the sample ID (`sample_id`, `Genoma`, `Genome`, `Sample`,
`Accession`, or any name given with `--sample-col`). If you have one `.txt` file per sample,
this combines them and uses each file name as the ID:

```bash
awk 'BEGIN{FS=OFS="\t"} FNR==1{id=FILENAME; sub(/.*\//,"",id); sub(/\.txt$/,"",id);
     if(NR==1) print "sample_id",$0; next} {print id,$0}' rgi_output/*.txt > rgi_results.tsv
```

Use RGI's original files. A spreadsheet can silently damage decimals (`91.09` becomes `9109`);
ResistoScope stops if identities are above 100 or not numeric.

**Metadata** (`--metadata`): CSV, TSV, XLSX or XLS with a sample ID column and, ideally,
isolation source and host columns. Use `--metadata-id-col`, `--source-col` and `--host-col`
if the names are not detected.

**Sample IDs** can be anything, and must be equal in both files. If the names only share a
part, extract it with a regular expression applied to both:

```bash
--id-regex 'GC[AF]_\d+\.\d+'    # GCF_000227485.1_ASM22748v1_genomic -> GCF_000227485.1
```

## Groups

The default groups are Environmental and Non-environmental. To change them:

```bash
resistoscope init               # copies groups.yaml and subsets.yaml to resistoscope_config/
resistoscope compare ... --groups resistoscope_config/groups.yaml
```

Use any names and any number of groups (two or more). The file explains the format. Two
comparisons are made: `strict` uses only the isolation source; `expanded` also uses the host
when the source gives no group. Unmatched samples are `Unknown`, are not compared, and are
listed in `tables/unassigned_samples.csv` for review.

## Filters

| Option | Default | Keeps hits |
|---|---|---|
| `--cutoffs` | `Perfect Strict` | with these RGI cut-offs (`Loose` must be requested) |
| `--min-identity` | off | with `Best_Identities` at or above the value |
| `--min-coverage` | off | with `Percentage Length of Reference Sequence` at or above the value |

Filters and the number of hits each one removed are saved in `run_info.json`. Filtering never
removes a sample from the denominator.

## Statistics

`resistoscope stats` runs `resistoscope/r/compare_groups.R`: for each pair of groups,
Fisher's exact test, odds ratio with 95% CI, and Benjamini-Hochberg correction across all
tests of one comparison and feature type. Pairs with a group smaller than `--min-group-size`
(default 10, a rule of thumb) are skipped and listed.

With `--cluster-col` (strain clusters from MLST, ANI or similar, which you supply), the tests
are repeated with one sample per cluster and group.

You can also run the script directly:
`Rscript resistoscope/r/compare_groups.R results 10 0.05`

## Subset reports

`resistoscope report --subset mosquito` selects samples whose source or host mentions a
mosquito or a mosquito genus, and writes a descriptive summary (no statistical tests). Add
your own subsets to a copy of `subsets.yaml` and pass it with `--subsets`.

## Output

The `--out` folder is **replaced on every run**, including `stats/` and `reports/`. Use a
different folder to keep a run. ResistoScope only deletes folders it created.

| File | Content |
|---|---|
| `tables/samples.csv` | one row per sample: metadata, groups, hit and determinant counts |
| `tables/*_matrix.csv` | presence/absence: determinant, gene family, drug class, mechanism |
| `tables/prevalence.csv` | prevalence by comparison, feature and group (long format) |
| `tables/shared_unique.csv` | which groups each feature occurs in |
| `tables/group_sizes.csv` | samples per group |
| `tables/identity_audit.csv` | identity range of each determinant |
| `tables/hits_filtered.csv` | the RGI rows that passed the filters |
| `tables/unassigned_samples.csv` | samples without a group |
| `tables/metadata_without_rgi_rows.csv` | metadata samples absent from the RGI table |
| `ResistoScope_results.xlsx` | the main tables in one workbook (not the hit rows) |
| `run_info.json` | versions, filters, counts and input file checksums |

In R, read the tables with `read.csv(..., check.names = FALSE)` to keep names such as `tet(45)`.

## Limitations

- The sample list comes from the RGI table. A sample with no rows there is not counted in any
  denominator, even if it truly has no determinants. This can raise prevalence values.
- A detected determinant is not proof of phenotypic resistance, especially at low identity.
- Related strains are not independent samples. Without `--cluster-col`, tests ignore this.
- Groups come from keyword rules. Review them for each new dataset. The default lists of
  exact descriptions were reviewed on a *Bacillus subtilis* calibration set.

## Tests

```bash
pip install -r requirements-dev.txt && pip install --no-deps . && pytest
```

## Citation and license

If you use ResistoScope, cite RGI and CARD: Alcock *et al.* 2023, *Nucleic Acids Research*
51:D690–D699. CARD and RGI have their own terms of use. ResistoScope's code is under the
MIT license (see `LICENSE`).
