"""Utility helpers around the 1kGP phased panel VCFs."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, MutableSequence, Sequence
import json
from pathlib import Path
import random
import subprocess
from typing import Any, Literal

try:
    import pysam
except ImportError:
    pysam = None  # type: ignore


def _run_bcftools(arguments: Sequence[str]) -> None:
    """Execute a bcftools command and raise on failure."""
    result = subprocess.run(["bcftools", *arguments], check=False, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip() or "bcftools command failed")


def _normalize_chromosome(chrom: str) -> str:
    """Normalize chromosome name to include 'chr' prefix if numeric."""
    chrom = chrom.strip()
    chrom_lower = chrom.lower()
    # If already has 'chr' prefix, return as-is
    if chrom_lower.startswith("chr"):
        return chrom
    # Remove any existing 'chr' or 'CHR' prefix to check if numeric
    chrom_clean = chrom.replace("chr", "").replace("CHR", "")
    # Add 'chr' prefix if numeric or is X/Y/MT/M
    if chrom_clean.isdigit() or chrom.upper() in ("X", "Y", "MT", "M"):
        return f"chr{chrom}"
    return chrom


def _parse_bed_file(bed_path: Path, chromosome: str | None = None) -> list[tuple[str, int, int, str | None]]:
    """
    Parse a BED file into (chrom, start, end, gene) tuples.

    Handles Ensembl BED format: chrom (numeric), start (0-based), end (1-based),
    Ensembl ID, gene symbol.

    Returns:
        List of (chromosome, start_1based, end_1based, gene_symbol) tuples
    """
    entries: list[tuple[str, int, int, str | None]] = []
    for line in bed_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split("\t")
        if len(parts) < 3:
            raise ValueError(f"BED line malformed: {stripped}")
        chrom_raw, start_str, end_str = parts[0], parts[1], parts[2]
        # Normalize chromosome (add 'chr' prefix if numeric)
        chrom = _normalize_chromosome(chrom_raw)
        # Handle chromosome filtering (normalize both for comparison)
        if chromosome:
            chrom_normalized = _normalize_chromosome(chromosome)
            if chrom != chrom_normalized:
                continue
        start = int(start_str) + 1  # Convert to 1-based
        end = int(end_str)
        # Use gene symbol (column 5) if available, otherwise Ensembl ID (column 4)
        gene = None
        if len(parts) > 4 and parts[4].strip():
            gene = parts[4].strip().upper()
        elif len(parts) > 3 and parts[3].strip():
            gene = parts[3].strip().upper()
        entries.append((chrom, start, end, gene))
    return entries


def load_bed_regions(bed_path: Path) -> Sequence[str]:
    """Convert a BED file into 1-based region strings (chr:start-end)."""
    entries = _parse_bed_file(bed_path)
    if not entries:
        raise ValueError(f"No intervals parsed from {bed_path}")
    regions = [f"{chrom}:{start}-{end}" for chrom, start, end, _ in entries]
    return tuple(regions)


def filter_vcf_by_regions(
    vcf_path: Path,
    regions: Sequence[str],
    output_path: Path,
    output_format: Literal["vcf", "bcf"] = "vcf",
) -> None:
    """Subset a multi-sample VCF to specific genomic regions."""
    fmt_flag = "-Ob" if output_format == "bcf" else "-Oz"
    _run_bcftools(
        [
            "view",
            "-r",
            ",".join(regions),
            fmt_flag,
            "-o",
            str(output_path),
            str(vcf_path),
        ]
    )
    _run_bcftools(["index", str(output_path)])


def get_bed_file_for_build(reference_build: str, bedfiles_dir: Path = Path("config/bedfiles")) -> Path:
    """Get the appropriate BED file path for a reference build."""
    if reference_build == "GRCh37":
        bed_file = bedfiles_dir / "grch37_ensembl_genes_94.bed"
    elif reference_build == "GRCh38":
        bed_file = bedfiles_dir / "grch38_ensembl_genes_94.bed"
    else:
        # Default to GRCh38 for T2T or unknown builds
        bed_file = bedfiles_dir / "grch38_ensembl_genes_94.bed"
    return bed_file


def load_gene_regions(bed_path: Path, chromosome: str | None = None) -> Mapping[str, tuple[str, ...]]:
    """Group BED intervals by gene symbol."""
    entries = _parse_bed_file(bed_path, chromosome)
    if not entries:
        raise ValueError(f"No intervals matched {chromosome or 'any chromosome'}")
    buckets: defaultdict[str, MutableSequence[str]] = defaultdict(list)
    for chrom, start, end, gene in entries:
        gene_key = gene if gene else f"{chrom}:{start}-{end}"
        buckets[gene_key].append(f"{chrom}:{start}-{end}")
    return {gene: tuple(intervals) for gene, intervals in buckets.items()}


def filter_vcf_by_metadata(
    vcf_path: Path,
    metadata: Mapping[str, tuple[str, str]],
    key_groups: Sequence[str],
    sex: str | None,
    output_path: Path,
) -> None:
    """Subset samples by key group and sex metadata."""
    selected: MutableSequence[str] = [
        sample
        for sample, (group, sample_sex) in metadata.items()
        if (not key_groups or group in key_groups) and (sex is None or sample_sex.lower() == sex.lower())
    ]
    if not selected:
        raise ValueError("No samples matched the requested filters.")
    sample_file = output_path.with_suffix(output_path.suffix + ".samples.txt")
    sample_file.write_text("\n".join(selected) + "\n", encoding="utf-8")
    try:
        _run_bcftools(
            [
                "view",
                "-S",
                str(sample_file),
                "-Oz",
                "-o",
                str(output_path),
                str(vcf_path),
            ]
        )
    finally:
        sample_file.unlink(missing_ok=True)
    _run_bcftools(["index", "-t", str(output_path)])


def sample_single_vcf(vcf_path: Path, samples: Sequence[str], seed: int | None, output_path: Path) -> str:
    """Randomly select a single-sample VCF from a filtered multi-sample VCF."""
    if not samples:
        raise ValueError("At least one sample is required to down-sample.")
    chosen = random.Random(seed).choice(list(samples))
    _run_bcftools(
        [
            "view",
            "-s",
            chosen,
            "-Oz",
            "-o",
            str(output_path),
            str(vcf_path),
        ]
    )
    _run_bcftools(["index", "-t", str(output_path)])
    return chosen


def locate_cached_bcf(gene: str, reference_build: str, cache_dir: Path) -> Path | None:
    """Locate a cached per-gene BCF file by gene symbol and reference build."""
    target = cache_dir / reference_build / gene / f"{gene}.bcf"
    if target.exists() and target.is_file():
        return target
    return None


def require_cached_bcf(gene: str, reference_build: str, cache_dir: Path) -> Path:
    """Locate a cached BCF and raise if missing."""
    cached = locate_cached_bcf(gene, reference_build, cache_dir)
    if cached is None:
        raise FileNotFoundError(
            f"No cached BCF found for {gene} on {reference_build} in {cache_dir}. Run download-gene-panel first."
        )
    return cached


def extract_sample_names(vcf_path: Path) -> Sequence[str]:
    """Extract sample names from a VCF/BCF header."""
    result = subprocess.run(
        ["bcftools", "query", "-l", str(vcf_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    samples = [s.strip() for s in result.stdout.strip().splitlines() if s.strip()]
    return tuple(samples)


# Gene to chromosome mapping for 1kGP high-coverage panel
GENE_CHROMOSOME_MAP: dict[str, str] = {
    "FGFR2": "chr10",
    "CYP21A2": "chr6",
    "FGFR3": "chr4",
    "CFTR": "chr7",
    "DYSTROPHIN": "chrX",
    "DMD": "chrX",  # Alternative name
    "GCK": "chr7",
    "RB1": "chr13",
    "SMN1": "chr5",
}

# Base URL for 1kGP high-coverage phased panel VCFs
IKGP_BASE_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"


# Gene to chromosome mapping for 1kGP high-coverage panel
GENE_CHROMOSOME_MAP: dict[str, str] = {
    "FGFR2": "chr10",
    "CYP21A2": "chr6",
    "FGFR3": "chr4",
    "CFTR": "chr7",
    "DYSTROPHIN": "chrX",
    "DMD": "chrX",  # Alternative name
    "GCK": "chr7",
    "RB1": "chr13",
    "SMN1": "chr5",
}

# Base URL for 1kGP high-coverage phased panel VCFs
IKGP_BASE_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"


def get_chromosome_for_gene(gene: str) -> str | None:
    """Get chromosome identifier for a gene symbol."""
    return GENE_CHROMOSOME_MAP.get(gene.upper())


def get_required_chromosomes_from_bed(bed_path: Path) -> set[str]:
    """Extract unique chromosomes from a BED file."""
    entries = _parse_bed_file(bed_path)
    return {chrom for chrom, _, _, _ in entries}


def get_required_chromosomes_from_genes(genes: Sequence[str]) -> set[str]:
    """Get required chromosomes for a list of gene symbols."""
    chromosomes: set[str] = set()
    for gene in genes:
        chrom = get_chromosome_for_gene(gene)
        if chrom:
            chromosomes.add(chrom)
    return chromosomes


def build_1kgp_vcf_url(chromosome: str) -> str:
    """Build the 1kGP high-coverage VCF URL for a chromosome."""
    if chromosome.lower() == "chrx":
        filename = "1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"
    else:
        # Remove 'chr' prefix if present, then add it back consistently
        chrom_num = chromosome.replace("chr", "").replace("CHR", "")
        filename = f"1kGP_high_coverage_Illumina.chr{chrom_num}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    return f"{IKGP_BASE_URL}{filename}"


def load_sample_metadata(metadata_path: Path | None = None) -> Mapping[str, tuple[str, str]]:
    """Load sample metadata mapping sample IDs to (key_group, sex) tuples."""
    if metadata_path is None or not metadata_path.exists():
        # Dummy metadata for development - replace with real 1kGP panel metadata later
        return {
            "SAMPLE001": ("YRI", "male"),
            "SAMPLE002": ("YRI", "female"),
            "SAMPLE003": ("GBR", "male"),
            "SAMPLE004": ("GBR", "female"),
            "SAMPLE005": ("CHB", "male"),
            "SAMPLE006": ("CHB", "female"),
        }
    # TODO: Parse real 1kGP metadata file (e.g., integrated_call_samples_v3.20130502.ALL.panel)
    # Format: sample_id, pop, super_pop, sex
    metadata: dict[str, tuple[str, str]] = {}
    for line in metadata_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split("\t")
        if len(parts) >= 4:
            sample_id, pop, super_pop, sex = parts[:4]
            metadata[sample_id] = (pop, sex)
    return metadata


def sample_crossover_positions(
    chrom: str,
    start: int,
    end: int,
    reference_build: str,
    seed: int | None = None,
    force_recombination: bool = False,
) -> Sequence[int]:
    """
    Sample crossover positions within a genomic interval.

    Args:
        chrom: Chromosome identifier
        start: Start position (1-based)
        end: End position (1-based)
        reference_build: Reference genome build
        seed: Random seed for reproducibility
        force_recombination: If True, ensure at least one crossover occurs

    Returns:
        Sorted tuple of crossover positions (empty if no recombination)
    """
    if not force_recombination:
        return tuple()
    # If forced, return a single crossover at a random position
    rng = random.Random(seed)
    position = rng.randint(start, end)
    return (position,)


def sample_paternal_crossovers(
    chrom: str,
    start: int,
    end: int,
    reference_build: str,
    seed: int | None = None,
    force_recombination: bool = False,
) -> Sequence[int]:
    """
    Sample crossover positions for paternal haplotype.

    Args:
        chrom: Chromosome identifier
        start: Start position (1-based)
        end: End position (1-based)
        reference_build: Reference genome build
        seed: Random seed for reproducibility
        force_recombination: If True, ensure at least one crossover occurs

    Returns:
        Sorted tuple of crossover positions (empty if no recombination)
    """
    return sample_crossover_positions(chrom, start, end, reference_build, seed, force_recombination)


def sample_maternal_crossovers(
    chrom: str,
    start: int,
    end: int,
    reference_build: str,
    seed: int | None = None,
    force_recombination: bool = False,
) -> Sequence[int]:
    """
    Sample crossover positions for maternal haplotype independently from paternal.

    Uses seed+1 to ensure independent sampling from paternal crossovers.

    Args:
        chrom: Chromosome identifier
        start: Start position (1-based)
        end: End position (1-based)
        reference_build: Reference genome build
        seed: Random seed for reproducibility (offset by +1 for independence)
        force_recombination: If True, ensure at least one crossover occurs

    Returns:
        Sorted tuple of crossover positions (empty if no recombination)
    """
    maternal_seed = seed + 1 if seed is not None else None
    return sample_crossover_positions(chrom, start, end, reference_build, maternal_seed, force_recombination)


def _extract_recombined_haplotype(
    input_vcf: Path,
    crossover_positions: Sequence[int],
) -> dict[tuple[str, int], int]:
    """
    Extract a single recombined haplotype from a phased VCF.

    Args:
        input_vcf: Path to input phased VCF
        crossover_positions: Sorted sequence of crossover positions (1-based)

    Returns:
        Dictionary mapping (chrom, pos) -> allele_index (0 or 1) for the recombined haplotype
    """
    if pysam is None:
        raise ImportError("pysam is required for VCF recombination. Install with: pip install pysam>=0.21.0")

    # Sort crossovers to ensure they're in order
    sorted_crossovers = sorted(crossover_positions) if crossover_positions else []

    haplotype_map: dict[tuple[str, int], int] = {}

    # Track which haplotype we're currently using (0 or 1)
    # Start with haplotype 0
    current_haplotype = 0
    crossover_index = 0

    with pysam.VariantFile(str(input_vcf)) as vcf_in:
        for record in vcf_in:
            # Check if we've passed a crossover position
            while crossover_index < len(sorted_crossovers) and record.pos >= sorted_crossovers[crossover_index]:
                # Flip to the other haplotype
                current_haplotype = 1 - current_haplotype
                crossover_index += 1

            # Get the GT field (genotype)
            if "GT" not in record.format:
                continue

            # Get the sample (should be single sample in parental VCFs)
            samples = list(record.samples.keys())
            if not samples:
                continue

            sample_name = samples[0]
            original_gt = record.samples[sample_name]["GT"]

            # Handle phased genotypes (0|1, 1|0, etc.)
            if original_gt is None or len(original_gt) < 2:
                continue

            # Store the allele from the selected haplotype
            key = (record.chrom, record.pos)
            haplotype_map[key] = original_gt[current_haplotype]

    return haplotype_map


def _create_child_vcf_from_haplotypes(
    paternal_vcf: Path,
    maternal_vcf: Path,
    paternal_haplotype: dict[tuple[str, int], int],
    maternal_haplotype: dict[tuple[str, int], int],
    output_vcf: Path,
) -> None:
    """
    Create child VCF by combining recombined paternal and maternal haplotypes.

    Args:
        paternal_vcf: Path to paternal VCF (for header and variant info)
        maternal_vcf: Path to maternal VCF (for header and variant info)
        paternal_haplotype: Dictionary mapping (chrom, pos) -> paternal allele
        maternal_haplotype: Dictionary mapping (chrom, pos) -> maternal allele
        output_vcf: Path to output child VCF
    """
    if pysam is None:
        raise ImportError("pysam is required for VCF recombination. Install with: pip install pysam>=0.21.0")

    # Read all records from both VCFs first
    paternal_records: dict[tuple[str, int], Any] = {}
    maternal_records: dict[tuple[str, int], Any] = {}
    sample_name = "CHILD"

    # Read paternal variants and get sample name
    with pysam.VariantFile(str(paternal_vcf)) as vcf_paternal:
        header = vcf_paternal.header.copy()
        # Get sample name from paternal VCF if available
        if vcf_paternal.header.samples:
            sample_name = vcf_paternal.header.samples[0]
        # Add child sample to header
        if sample_name not in header.samples:
            header.add_sample(sample_name)
        # Read all paternal records
        for record in vcf_paternal:
            key = (record.chrom, record.pos)
            paternal_records[key] = record

    # Read maternal variants
    with pysam.VariantFile(str(maternal_vcf)) as vcf_maternal:
        for record in vcf_maternal:
            key = (record.chrom, record.pos)
            maternal_records[key] = record

    # Get all variant positions from both parents
    all_positions: set[tuple[str, int]] = set()
    all_positions.update(paternal_haplotype.keys())
    all_positions.update(maternal_haplotype.keys())

    # Create output VCF with updated header
    with pysam.VariantFile(str(output_vcf), "w", header=header) as vcf_out:
        # Write combined child VCF
        for chrom, pos in sorted(all_positions):
            # Prefer paternal record for structure, fall back to maternal
            if (chrom, pos) in paternal_records:
                base_record = paternal_records[(chrom, pos)]
            elif (chrom, pos) in maternal_records:
                base_record = maternal_records[(chrom, pos)]
            else:
                continue

            # Get alleles from recombined haplotypes
            paternal_allele = paternal_haplotype.get((chrom, pos))
            maternal_allele = maternal_haplotype.get((chrom, pos))

            # Skip if we don't have both alleles
            if paternal_allele is None or maternal_allele is None:
                continue

            # Create new record
            new_record = vcf_out.new_record()
            new_record.chrom = base_record.chrom
            new_record.pos = base_record.pos
            new_record.id = base_record.id
            new_record.ref = base_record.ref
            new_record.alts = base_record.alts
            new_record.qual = base_record.qual
            new_record.filter = base_record.filter
            new_record.info = base_record.info.copy()

            # Set phased genotype: paternal_allele|maternal_allele
            new_record.samples[sample_name]["GT"] = (paternal_allele, maternal_allele)

            # Copy other format fields from base record if available
            if base_record.format:
                for fmt_key in base_record.format:
                    if fmt_key != "GT":
                        # Try to copy format field, skip if not possible
                        try:
                            if sample_name in base_record.samples:
                                fmt_value = base_record.samples[sample_name][fmt_key]
                                new_record.samples[sample_name][fmt_key] = fmt_value
                        except (KeyError, TypeError, ValueError):
                            pass

            vcf_out.write(new_record)

    # Index the output VCF
    _run_bcftools(["index", "-t", str(output_vcf)])


def write_simulation_metadata(
    vcf_path: Path,
    metadata_lines: Sequence[str],
    append: bool = False,
) -> None:
    """Write or append simulation metadata to a consolidated metadata file."""
    metadata_file = vcf_path.with_suffix(vcf_path.suffix + ".simulation_metadata.txt")
    if append and metadata_file.exists():
        existing = metadata_file.read_text(encoding="utf-8")
        content = existing.rstrip() + "\n" + "\n".join(metadata_lines)
    else:
        content = "\n".join(metadata_lines)
    metadata_file.write_text(content, encoding="utf-8")


def create_child_vcf_with_recombination(
    paternal_vcf: Path,
    maternal_vcf: Path,
    output_path: Path,
    reference_build: str,
    seed: int | None = None,
    force_recombination: bool = False,
) -> tuple[Sequence[int], Sequence[int]]:
    """
    Create a child VCF by combining recombined parental haplotypes.

    Samples crossovers independently for paternal and maternal haplotypes and
    applies recombination to create a child VCF with phased genotypes.

    Args:
        paternal_vcf: Path to paternal VCF
        maternal_vcf: Path to maternal VCF
        output_path: Path to output child VCF
        reference_build: Reference genome build
        seed: Random seed for reproducibility
        force_recombination: If True, ensure at least one crossover per parent

    Returns:
        Tuple of (paternal_crossovers, maternal_crossovers) - both are sequences of positions
    """
    if pysam is None:
        raise ImportError("pysam is required for VCF recombination. Install with: pip install pysam>=0.21.0")

    # Get chromosome from first variant in paternal VCF
    result = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\n", str(paternal_vcf)],
        check=False,
        capture_output=True,
        text=True,
    )
    chrom = result.stdout.strip().split("\n")[0] if result.stdout.strip() else "unknown"
    # Get region bounds from VCF
    result = subprocess.run(
        ["bcftools", "query", "-f", "%POS\n", str(paternal_vcf)],
        check=False,
        capture_output=True,
        text=True,
    )
    positions = [int(p) for p in result.stdout.strip().split("\n") if p.strip().isdigit()]
    start = min(positions) if positions else 1
    end = max(positions) if positions else 1

    # Sample crossover positions independently for both parents
    paternal_crossovers = sample_paternal_crossovers(chrom, start, end, reference_build, seed, force_recombination)
    maternal_crossovers = sample_maternal_crossovers(chrom, start, end, reference_build, seed, force_recombination)

    # Extract recombined haplotypes from both parents
    paternal_haplotype = _extract_recombined_haplotype(paternal_vcf, paternal_crossovers)
    maternal_haplotype = _extract_recombined_haplotype(maternal_vcf, maternal_crossovers)

    # Create child VCF by combining the recombined haplotypes
    _create_child_vcf_from_haplotypes(paternal_vcf, maternal_vcf, paternal_haplotype, maternal_haplotype, output_path)

    # Add recombination metadata
    paternal_crossover_str = ",".join(str(pos) for pos in paternal_crossovers) if paternal_crossovers else "none"
    maternal_crossover_str = ",".join(str(pos) for pos in maternal_crossovers) if maternal_crossovers else "none"
    recombination_metadata = [
        "##recombination_model=simplified_independent",
        f"##physical_interval={chrom}:{start}-{end}",
        f"##paternal_crossover_count={len(paternal_crossovers)}",
        f"##paternal_crossover_positions={paternal_crossover_str}",
        f"##maternal_crossover_count={len(maternal_crossovers)}",
        f"##maternal_crossover_positions={maternal_crossover_str}",
    ]
    write_simulation_metadata(output_path, recombination_metadata)

    return (paternal_crossovers, maternal_crossovers)


def create_child_vcf_simple(
    paternal_vcf: Path,
    maternal_vcf: Path,
    output_path: Path,
    reference_build: str = "GRCh38",
    seed: int | None = None,
    force_recombination: bool = False,
) -> tuple[Sequence[int], Sequence[int]]:
    """
    Create a child VCF by combining parental haplotypes with independent recombination.

    Returns:
        Tuple of (paternal_crossovers, maternal_crossovers) - both are sequences of positions
    """
    return create_child_vcf_with_recombination(
        paternal_vcf, maternal_vcf, output_path, reference_build, seed, force_recombination
    )


def assemble_trio_vcf(
    paternal_vcf: Path,
    maternal_vcf: Path,
    child_vcf: Path,
    output_path: Path,
) -> None:
    """Merge father, mother, and child VCFs into a single trio VCF."""
    _run_bcftools(
        [
            "merge",
            "-Oz",
            "-o",
            str(output_path),
            str(paternal_vcf),
            str(maternal_vcf),
            str(child_vcf),
        ]
    )
    _run_bcftools(["index", "-t", str(output_path)])


NoiseProfile = dict[str, Any]


def load_noise_profile(profile_path: Path) -> NoiseProfile:
    """Load a noise profile from JSON or TOML file."""
    if not profile_path.exists():
        raise FileNotFoundError(f"Noise profile not found: {profile_path}")
    content = profile_path.read_text(encoding="utf-8")
    if profile_path.suffix.lower() == ".toml":
        try:
            import tomllib

            return tomllib.loads(content)
        except ImportError:
            raise ImportError("TOML support requires Python 3.11+ or tomli library. Install with: pip install tomli")
    else:
        return json.loads(content)


def get_noise_parameters(
    gene: str,
    profile: NoiseProfile | None,
    default_mean_depth: int,
    default_noise_level: float,
) -> tuple[int, float, dict[str, Any]]:
    """Extract noise parameters for a gene from profile or use defaults."""
    if profile is None:
        return default_mean_depth, default_noise_level, {}
    # Check for gene-specific parameters
    gene_params = profile.get("genes", {}).get(gene.upper(), {})
    # Check for assay-specific parameters (if assay is specified)
    assay = profile.get("assay", "default")
    assay_params = profile.get("assays", {}).get(assay, {})
    # Merge: gene-specific > assay-specific > global defaults
    mean_depth = gene_params.get(
        "mean_depth", assay_params.get("mean_depth", profile.get("mean_depth", default_mean_depth))
    )
    noise_level = gene_params.get(
        "noise_level", assay_params.get("noise_level", profile.get("noise_level", default_noise_level))
    )
    # Extract additional parameters
    depth_distribution = gene_params.get(
        "depth_distribution", assay_params.get("depth_distribution", profile.get("depth_distribution", "poisson"))
    )
    allele_bias = gene_params.get("allele_bias", assay_params.get("allele_bias", profile.get("allele_bias", {})))
    error_rate = gene_params.get("error_rate", assay_params.get("error_rate", profile.get("error_rate", 0.001)))
    overdispersion = gene_params.get(
        "overdispersion", assay_params.get("overdispersion", profile.get("overdispersion", 0.2))
    )
    extra_params = {
        "depth_distribution": depth_distribution,
        "allele_bias": allele_bias,
        "error_rate": error_rate,
        "overdispersion": overdispersion,
    }
    return int(mean_depth), float(noise_level), extra_params


def create_nipd_mixture_vcf(
    trio_vcf: Path,
    output_path: Path,
    fetal_fraction: float,
    noise_level: float,
    mean_depth: int = 150,
    seed: int | None = None,
    noise_profile: NoiseProfile | None = None,
    gene: str | None = None,
) -> None:
    """
    Create an NIPD mixture VCF from a trio VCF (simplified: copies maternal sample).

    Note: Full depth mixing and noise modeling will be implemented when VCF rewriting
    is available. For now, this creates a maternal VCF copy with metadata.

    Args:
        trio_vcf: Path to input trio VCF
        output_path: Path for output NIPD mixture VCF
        fetal_fraction: Fetal fraction (0.0-1.0) - recorded in metadata
        noise_level: Noise level - recorded in metadata
        mean_depth: Mean depth - recorded in metadata
        seed: Random seed for reproducibility
        noise_profile: Optional noise profile (parameters recorded in metadata)
        gene: Gene symbol for metadata
    """
    samples = extract_sample_names(trio_vcf)
    if len(samples) < 3:
        raise ValueError(f"Trio VCF must contain at least 3 samples, found {len(samples)}")
    # Identify maternal sample (assume position 1 or find by name)
    maternal_idx = next((i for i, s in enumerate(samples) if "MOTHER" in s.upper() or "MATERNAL" in s.upper()), 1)
    maternal_sample = samples[maternal_idx]
    # Get effective parameters from profile if provided
    effective_mean_depth, effective_noise, extra_params = get_noise_parameters(
        gene or "default", noise_profile, mean_depth, noise_level
    )
    # Create NIPD VCF by copying maternal sample
    _run_bcftools(
        [
            "view",
            "-s",
            maternal_sample,
            "-Oz",
            "-o",
            str(output_path),
            str(trio_vcf),
        ]
    )
    # Add metadata about NIPD mixture parameters
    nipd_metadata = [
        "##NIPD_mixture_parameters",
        f"##fetal_fraction={fetal_fraction:.4f}",
        f"##noise_level={effective_noise:.4f}",
        f"##mean_depth={effective_mean_depth}",
        f"##maternal_sample={maternal_sample}",
        "##model=simplified_copy",
        "##note=Depth_mixing_will_be_implemented_with_VCF_rewriting",
    ]
    if noise_profile:
        nipd_metadata.append("##noise_profile_used=true")
        if gene:
            nipd_metadata.append(f"##gene={gene}")
    write_simulation_metadata(output_path, nipd_metadata)
    _run_bcftools(["index", "-t", str(output_path)])
