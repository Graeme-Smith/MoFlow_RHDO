# NIPD Data Generator (Prototype)

Prototype CLI utilities for building a local cache of 1000 Genomes Project (1kGP) high-coverage phased variant slices and assembling non-invasive prenatal testing (NIPT/NIPD) simulations.

The tooling embraces the following constraints:

- Derive parental haplotypes directly from the 3,202-sample 1kGP Illumina 30× phased panel described in Byrska-Bishop _et al._, *Cell* 2022 (PMID: 36055201).
- Limit the supported genomic targets to the current clinical genes of interest: `FGFR2`, `CYP21A2`, `FGFR3`, `CFTR`, `DYSTROPHIN`, `GCK`, `RB1`, and `SMN1`.
- Cache per-gene BCF slices locally (`data/gene_panels/<BUILD>/<GENE>/<GENE>.bcf`) and refresh them only when new targets appear or when a `--no-cache` flag forces regeneration.
- Provide Typer- and Rich-powered CLI commands that discover available populations (1000G key groups), download chromosome-level panel VCFs, filter by BED-defined intervals, and scaffold future NIPD simulation commands.

> **Note**  
> This repository currently ships CLI scaffolding and bcftools-backed utilities; the biological modeling layers (recombination, NIPD mixture generation, QC) are forthcoming.

## Installation

Install the package in editable mode:

```bash
pip install -e .
```

This installs the package and its dependencies (`typer`, `rich`) and makes the CLI available.

## Prerequisites

- Python ≥3.10
- [`bcftools`](http://www.htslib.org/doc/bcftools.html) available on `PATH` for region/sample filtering and BCF creation.
- BED files describing the gene intervals of interest for each reference build.
- Network access to the 1kGP high-coverage VCFs (hosted via IGSR/EBI/AWS). Each chromosome is exposed as a multi-sample VCF + `.tbi` index.

The repository includes Ensembl-based BED files at `config/bedfiles/grch37_ensembl_genes_94.bed` and `config/bedfiles/grch38_ensembl_genes_94.bed`. These files are automatically selected based on the `--build` option (GRCh37, GRCh38, or T2T-CHM13). The BED format is: chromosome (numeric), start (0-based), end (1-based), Ensembl ID, gene symbol. CLI commands auto-select the appropriate BED file unless you override `--bed-file`.

## CLI Overview

The primary entry point is `nipd-data-generator` (after installation) or `python -m nipd_data_generator.cli`. Key commands:

- `list-key-groups` – Pretty-print the supported 1000G super-populations and sub-populations (AFR, AMR, EUR, etc.).
- `list_genes` – Show the curated gene list with human-readable descriptions.
- `download-all-panels` – **High-level command** to automatically download and cache all required chromosome VCFs based on genes in the BED file. This command:
  - Auto-selects the appropriate BED file based on `--build` (GRCh37/GRCh38)
  - Analyzes the BED file to determine which chromosomes are needed
  - Downloads all required chromosome VCFs from the 1kGP FTP server
  - Filters and caches per-gene BCF slices automatically
  - Example: `nipd-data-generator download-all-panels --build GRCh38`
- `download-gene-panel` – Download a specific chromosome VCF, parse the supplied BED intervals, and build/update the local per-gene BCF cache. The BED file is auto-selected based on `--build` unless overridden. Example:

  ```bash
  nipd-data-generator download-gene-panel \
      "https://.../1kGP_high_coverage_Illumina.chr7.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" \
      --output data/raw/chr7.vcf.gz \
      --chrom chr7 \
      --build GRCh38
  ```

- `extract-panel-variants` – Extract variants from cached BCFs, filter by key group and sex, select paternal/maternal samples, and create trio VCFs with recombination modeling.
- `assemble-nipd-vcf` – Generate NIPD mixture VCFs from trio VCFs with configurable fetal fraction, sequencing noise, mean depth parameters, and optional noise profiles (JSON/TOML).
- `recombination-info` – Display information about the recombination model and data sources.

Run `nipd-data-generator --help` (or `python -m nipd_data_generator.cli --help`) for a full command list (the root help text cites Byrska-Bishop et al. as the data source).

## Workflow

1. **Download & cache**: Use `download-all-panels` to automatically download and cache all required chromosome VCFs based on your BED file. Alternatively, use `download-gene-panel` per chromosome. The commands download once, slice into BCFs for the genes present on each chromosome, and write them under `data/gene_panels/<BUILD>/<GENE>/`.
2. **Discover populations**: `list-key-groups` surfaces the 1000G key groups (super-populations + specific cohorts) so you can pick parental backgrounds consistent with the clinical scenario.
3. **Extract variants**: `extract-panel-variants` (to be expanded) will pull cached BCF slices for the requested genes, already limited to chosen populations and sex if desired.
4. **Assemble NIPD VCFs**: `assemble-nipd-vcf` (to be expanded) will mix maternal/paternal haplotypes, simulate fetal fractions, and introduce configurable noise to mimic sequencing artifacts.

## Recombination Modeling

The tool models recombination when creating child haplotypes from parental sequences:

- **Recombination data source**: Currently uses an average genome-wide rate of ~1 cM per Mb (0.01 Morgan per Mb), based on empirical observations from HapMap and 1000 Genomes Project. This is a simplified uniform model; chromosome-specific rates vary (e.g., chr1 ~0.9 cM/Mb, chrX ~0.5 cM/Mb, chr19 ~1.5 cM/Mb).
- **Model**: Crossover events follow a Poisson distribution with mean equal to the genetic length (in Morgans) of the region of interest. For small gene regions, this often results in zero crossovers.
- **Force recombination**: Use the `--force-recombination` flag in `extract-panel-variants` to ensure at least one crossover event occurs in the ROI.
- **Simulation metadata**: All VCFs include a `.simulation_metadata.txt` file documenting all simulation parameters (recombination info, NIPD parameters, crossover positions, etc.) in one consolidated file.

Future enhancements will support loading chromosome-specific rates from genetic map files (e.g., HapMap, deCODE, or HapMap2 recombination maps) and sampling crossovers in genetic space rather than just physical space.

## NIPD Mixture Modeling

The `assemble-nipd-vcf` command creates simulated NIPD (non-invasive prenatal diagnosis) mixture VCFs representing maternal plasma with fetal DNA:

- **Fetal fraction mixing**: Allele fractions are calculated as `(1-FF) × maternal_fraction + FF × fetal_fraction`, where FF is the specified fetal fraction.
- **Depth modeling**: Total read depth is sampled from a configurable distribution (default: Poisson) centered at the specified mean depth (default 150×). Supports Poisson and negative binomial distributions.
- **Noise modeling**: Allele fractions are perturbed using a beta distribution to simulate sequencing noise and biological variation. The noise level parameter controls the variance.
- **Noise profiles**: Optional JSON/TOML files can specify gene- or assay-specific parameters:
  - Depth distributions (Poisson, negative binomial)
  - Allele bias factors
  - Error rates
  - Mean depth and noise level overrides
  - See `config/noise_profile.example.json` for the profile structure
- **Metadata**: Each NIPD mixture VCF includes a `.simulation_metadata.txt` file documenting all simulation parameters (fetal fraction, noise level, mean depth, model type, profile usage).

Example with noise profile:
```bash
python -m nipd_data_generator.cli assemble-nipd-vcf \
    --genes CFTR \
    --ff 0.1 \
    --noise 0.01 \
    --noise-profile config/noise_profile.json
```

The current implementation extracts maternal and child genotypes from trio VCFs and calculates expected mixed allele fractions. Full VCF rewriting with updated AD/DP/PL fields requires pysam or similar libraries and is planned for future enhancement.

## Configuration & Caching

- **BED-driven intervals**: The loader accepts standard 0-based BED files with an optional gene name (4th column). Coordinates are converted to bcftools-friendly `chr:start-end` strings.
- **Caching rules**: Existing BCF slices are reused by default; pass `--no-cache` to rebuild a gene's cache (e.g., after BED updates or reference build changes).
- **Reference builds**: The CLI currently exposes `GRCh37`, `GRCh38`, and `T2T-CHM13`. Ensure the downloaded VCF corresponds to the declared build to avoid coordinate mismatches.

## Development Notes

- The project enforces type annotations, PEP 257 docstrings, and Ruff-compatible style across `src/nipd_data_generator`.
- Tests (coming soon) will live under `tests/`, use pytest, and include type annotations plus TYPE_CHECKING hooks for common pytest fixtures as mandated by project guidelines.
- Future milestones include:
  - Wiring `extract-panel-variants` and `assemble-nipd-vcf` to the `panel_utils` helpers.
  - Implementing recombination modeling and NIPD mixture synthesis atop the cached BCFs.
  - Integrating configuration management (environment-driven paths, logging, metadata tracking).

## Citation

If you use the cached data, cite the upstream 1kGP release:

- Byrska-Bishop *et al.*, “High coverage whole genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios,” *Cell* 2022. PMID: 36055201.

---

_This repository is a work in progress aimed at rapidly prototyping NIPD data simulation tooling for NHS translational workflows._ 

